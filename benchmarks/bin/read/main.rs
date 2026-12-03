//! Reading every record of a FASTA into memory.
//!
//! ```text
//! read bespoke    <path>   a parallel reader written for this one job
//! read framed     <path>   the same job, written on a Framed builder over a
//!                          mapped file
//! read framed-read <path>  the same job, with the builder and the caller both
//!                          reading the file in blocks
//! read check      <path>   run both of those, failing unless they agree
//! read needletail <path>   needletail, keeping every record
//! read open       <path>   Fasta::open
//! ```
//!
//! `bespoke` and `framed` build the same thing: every record's residues in one
//! buffer with [`DELIM`] between records and [`SENTINEL`] after the last, where
//! each record starts in it, and each record's name. They take their thread
//! count from `RAYON_NUM_THREADS`.
//!
//! `needletail` and `open` each end with the name and the residues of each
//! record in memory, in the library's own layout.

use std::fs::File;
use std::io::Write;
use std::os::unix::fs::FileExt;
use std::path::Path;
use std::process::ExitCode;

use libsail::collection::Indexable;
use libsail::format::Format;
use libsail::index::Framed;
use libsail::seq::fasta::Fasta;
use rayon::prelude::*;

mod bespoke;

const DELIM: u8 = b'%';
const SENTINEL: u8 = b'$';

/// Groups of records for each thread in the copy of [`framed`], so that a
/// thread with short records can take work from one with long ones.
const GROUPS_PER_THREAD: usize = 16;

/// Bytes of the file that [`framed_read`] reads at a time.
const BLOCK: usize = 1 << 20;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

/// What the bespoke reader builds: every record's residues in one buffer with
/// [`DELIM`] between records, where each record starts in it, and each
/// record's name.
#[derive(PartialEq)]
struct SequenceFileData {
    seq: Vec<u8>,
    start_positions: Vec<usize>,
    sequence_names: Vec<String>,
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [sub, path] = args.as_slice() else {
        eprintln!("usage: read <bespoke|framed|framed-read|check|needletail|open> <path>");
        return ExitCode::FAILURE;
    };

    let path = Path::new(path);

    let records = match sub.as_str() {
        "bespoke" => bespoke(path).map(|d| d.start_positions.len()),
        "framed" => framed(path).map(|d| d.start_positions.len()),
        "framed-read" => framed_read(path).map(|d| d.start_positions.len()),
        "check" => check(path),
        "needletail" => needletail(path),
        "open" => open(path),
        other => {
            eprintln!("unknown subcommand {other:?}");
            return ExitCode::FAILURE;
        }
    };

    match records {
        Ok(records) => {
            // observed from outside the process, so the
            // optimiser cannot skip the work
            let _ = writeln!(std::io::stdout().lock(), "records={records}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("{sub} {}: {e}", path.display());
            ExitCode::FAILURE
        }
    }
}

fn bespoke(path: &Path) -> Result<SequenceFileData> {
    bespoke::read_fasta(path, DELIM, bespoke::CHUNK_LEN)?
        .ok_or_else(|| "the bespoke reader declined the file".into())
}

/// Run every builder, and fail unless each built what the bespoke reader
/// built.
fn check(path: &Path) -> Result<usize> {
    let want = bespoke(path)?;

    // one result at a time beside the reference's, since
    // each holds the whole text
    for (name, build) in [
        ("framed", framed as fn(&Path) -> Result<SequenceFileData>),
        ("framed-read", framed_read),
    ] {
        let got = build(path)?;
        let part = if got.seq != want.seq {
            "text"
        } else if got.start_positions != want.start_positions {
            "record starts"
        } else if got.sequence_names != want.sequence_names {
            "names"
        } else {
            continue;
        };

        return Err(format!("{name} and bespoke differ in their {part}").into());
    }

    Ok(want.start_positions.len())
}

/// Build what [`bespoke`] builds, with libsail finding, measuring and naming
/// the records in one pass.
//
// libsail's length leaves out every ASCII whitespace byte,
// and copy_residues leaves out only line endings. the two
// agree on a file with no other whitespace in its sequence,
// which is every file the bespoke reader is run on here
fn framed(path: &Path) -> Result<SequenceFileData> {
    let threads = rayon::current_num_threads();

    // SAFETY: nothing writes to the fixture while a
    //         benchmark runs
    let framed = unsafe {
        Framed::builder(path, Format::Fasta)
            .threads(threads)
            .names()
            .lengths()
            .map()
    }?;
    let index = framed.index();
    let lens = index.lengths().expect("the builder was asked for lengths");
    let record = |n: usize| {
        framed
            .record(n)
            .expect("a mapped record is a slice")
            .expect("n is below len")
    };

    let sequence_names: Vec<String> = (0..framed.len())
        .into_par_iter()
        .map(|n| match index.name(n) {
            Ok(Some(name)) if !name.is_empty() => String::from_utf8_lossy(&name).into_owned(),
            // the bespoke reader's name for a record without one
            _ => (n + 2).to_string(),
        })
        .collect();

    let mut start_positions = Vec::with_capacity(lens.len());
    let mut total = 0;
    for len in lens {
        start_positions.push(total);
        total += *len as usize + 1;
    }

    // cut the buffer into one part for each group of
    // records, not one for each record. the tasks then
    // write the delimiters, so no thread touches the whole
    // buffer alone
    let mut seq = vec![0u8; total];
    let group = framed.len().div_ceil(threads * GROUPS_PER_THREAD).max(1);
    let mut parts = Vec::new();
    let mut rest = seq.as_mut_slice();
    for first in (0..framed.len()).step_by(group) {
        let end = (first + group).min(framed.len());
        let len = start_positions.get(end).copied().unwrap_or(total) - start_positions[first];
        let (part, tail) = rest.split_at_mut(len);
        parts.push((first..end, part));
        rest = tail;
    }

    let last = framed.len().saturating_sub(1);
    parts.into_par_iter().for_each(|(records, part)| {
        let base = start_positions[records.start];

        for n in records {
            let at = start_positions[n] - base;
            let len = lens[n] as usize;
            copy_residues(residues(&record(n)), &mut part[at..at + len]);
            part[at + len] = if n == last { SENTINEL } else { DELIM };
        }
    });

    Ok(SequenceFileData {
        seq,
        start_positions,
        sequence_names,
    })
}

/// Build what [`bespoke`] builds without mapping the file. libsail finds,
/// measures and names the records, and this reads the file again in blocks to
/// copy the residues.
fn framed_read(path: &Path) -> Result<SequenceFileData> {
    let threads = rayon::current_num_threads();

    let framed = Framed::builder(path, Format::Fasta)
        .threads(threads)
        .names()
        .lengths()
        .open()?;
    let index = framed.index();
    let offsets = index.offsets().expect("a built index is in memory");
    let lens = index.lengths().expect("the builder was asked for lengths");

    let sequence_names: Vec<String> = (0..framed.len())
        .into_par_iter()
        .map(|n| match index.name(n) {
            Ok(Some(name)) if !name.is_empty() => String::from_utf8_lossy(&name).into_owned(),
            // the bespoke reader's name for a record without one
            _ => (n + 2).to_string(),
        })
        .collect();

    let mut start_positions = Vec::with_capacity(lens.len());
    let mut total = 0;
    for len in lens {
        start_positions.push(total);
        total += *len as usize + 1;
    }

    // as in framed: one part of the buffer for each group of
    // records
    let mut seq = vec![0u8; total];
    let group = framed.len().div_ceil(threads * GROUPS_PER_THREAD).max(1);
    let mut parts = Vec::new();
    let mut rest = seq.as_mut_slice();
    for first in (0..framed.len()).step_by(group) {
        let end = (first + group).min(framed.len());
        let len = start_positions.get(end).copied().unwrap_or(total) - start_positions[first];
        let (part, tail) = rest.split_at_mut(len);
        parts.push((first..end, part));
        rest = tail;
    }

    let file = File::open(path)?;
    let last = framed.len().saturating_sub(1);
    parts.into_par_iter().try_for_each_init(
        || vec![0u8; BLOCK],
        |buf, (records, part)| -> std::io::Result<()> {
            let base = start_positions[records.start];
            let final_record = offsets[records.end - 1];
            let group_end = final_record.start + final_record.n_bytes as u64;

            // the bytes of the file that buf holds
            let mut held = 0..0u64;

            for n in records {
                let o = offsets[n];
                let (start, end) = (o.start, o.start + o.n_bytes as u64);
                let at = start_positions[n] - base;
                let len = lens[n] as usize;
                let out = &mut part[at..at + len];

                if o.n_bytes <= BLOCK {
                    // one read brings in this record and as
                    // many of the ones after it as fit
                    if end > held.end {
                        let fill = (group_end - start).min(BLOCK as u64) as usize;
                        file.read_exact_at(&mut buf[..fill], start)?;
                        held = start..start + fill as u64;
                    }

                    let record = &buf[(start - held.start) as usize..][..o.n_bytes];
                    copy_residues(residues(record), out);
                } else {
                    // a record longer than a block is read
                    // and copied a block at a time
                    let mut written = 0;
                    let mut in_header = true;
                    let mut from = start;
                    while from < end {
                        let fill = (end - from).min(BLOCK as u64) as usize;
                        file.read_exact_at(&mut buf[..fill], from)?;

                        let mut bytes = &buf[..fill];
                        if in_header {
                            bytes = residues(bytes);
                            in_header = !buf[..fill].contains(&b'\n');
                        }
                        written += copy_residues(bytes, &mut out[written..]);
                        from += fill as u64;
                    }
                    held = 0..0;
                }

                part[at + len] = if n == last { SENTINEL } else { DELIM };
            }

            Ok(())
        },
    )?;

    Ok(SequenceFileData {
        seq,
        start_positions,
        sequence_names,
    })
}

/// Read every record with needletail, copying its residues into one buffer and
/// keeping its header line.
fn needletail(path: &Path) -> Result<usize> {
    let len = std::fs::metadata(path)?.len() as usize;
    let mut reader = needletail::parse_fastx_file(path)?;

    let mut seq = Vec::with_capacity(len);
    let mut names = Vec::new();

    while let Some(record) = reader.next() {
        let record = record?;
        seq.extend_from_slice(&record.seq());
        names.push(record.id().to_vec());
    }

    Ok(names.len())
}

fn open(path: &Path) -> Result<usize> {
    Ok(Fasta::open(path)?.len())
}

// ---

/// A record's bytes after its header line.
fn residues(record: &[u8]) -> &[u8] {
    match memchr::memchr(b'\n', record) {
        Some(i) => &record[i + 1..],
        None => &[],
    }
}

/// Copy the residues of `bytes` to the front of `out`, and return how many
/// there were.
fn copy_residues(bytes: &[u8], out: &mut [u8]) -> usize {
    let mut at = 0;
    let mut from = 0;
    for end in memchr::memchr2_iter(b'\n', b'\r', bytes) {
        let run = &bytes[from..end];
        out[at..at + run.len()].copy_from_slice(run);
        at += run.len();
        from = end + 1;
    }
    let run = &bytes[from..];
    out[at..at + run.len()].copy_from_slice(run);

    at + run.len()
}
