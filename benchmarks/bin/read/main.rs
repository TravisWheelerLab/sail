//! Reading every record of a FASTA into memory.
//!
//! ```text
//! read bespoke    <path>   a parallel reader written for this one job
//! read framed     <path>   the same job, written on Framed::map_threaded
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

use std::io::Write;
use std::path::Path;
use std::process::ExitCode;

use libsail::collection::Indexable;
use libsail::format::Format;
use libsail::index::Framed;
use libsail::seq::fasta::{Fasta, name_of};
use rayon::prelude::*;

mod bespoke;

const DELIM: u8 = b'%';
const SENTINEL: u8 = b'$';

/// Groups of records for each thread in the copy of [`framed`], so that a
/// thread with short records can take work from one with long ones.
const GROUPS_PER_THREAD: usize = 16;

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
        eprintln!("usage: read <bespoke|framed|check|needletail|open> <path>");
        return ExitCode::FAILURE;
    };

    let path = Path::new(path);

    let records = match sub.as_str() {
        "bespoke" => bespoke(path).map(|d| d.start_positions.len()),
        "framed" => framed(path).map(|d| d.start_positions.len()),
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

/// Run both builders, and fail unless they built the same thing.
fn check(path: &Path) -> Result<usize> {
    let want = bespoke(path)?;
    let got = framed(path)?;

    let part = if got.seq != want.seq {
        "text"
    } else if got.start_positions != want.start_positions {
        "record starts"
    } else if got.sequence_names != want.sequence_names {
        "names"
    } else {
        return Ok(want.start_positions.len());
    };

    Err(format!("framed and bespoke differ in their {part}").into())
}

/// Build what [`bespoke`] builds, with libsail finding the records.
fn framed(path: &Path) -> Result<SequenceFileData> {
    let threads = rayon::current_num_threads();

    // SAFETY: nothing writes to the fixture while a
    //         benchmark runs
    let framed = unsafe { Framed::map_threaded(path, Format::Fasta, threads) }?;
    let record = |n: usize| {
        framed
            .record(n)
            .expect("a mapped record is a slice")
            .expect("n is below len")
    };

    // one pass for the length and the name, so the header
    // is read while the record is in the cache
    let (lens, sequence_names): (Vec<usize>, Vec<String>) = (0..framed.len())
        .into_par_iter()
        .map(|n| {
            let record = record(n);

            (count_residues(residues(&record)), name(&record, n))
        })
        .unzip();

    let mut start_positions = Vec::with_capacity(lens.len());
    let mut total = 0;
    for len in &lens {
        start_positions.push(total);
        total += len + 1;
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
            copy_residues(residues(&record(n)), &mut part[at..at + lens[n]]);
            part[at + lens[n]] = if n == last { SENTINEL } else { DELIM };
        }
    });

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

/// The residues in `bytes`: every byte that is not `\n` or `\r`.
fn count_residues(bytes: &[u8]) -> usize {
    // a u8 count per 255 bytes cannot overflow, and the
    // fold over it vectorises where a usize count does not
    bytes
        .chunks(255)
        .map(|c| {
            c.iter()
                .fold(0u8, |n, &b| n + u8::from(b != b'\n' && b != b'\r')) as usize
        })
        .sum()
}

/// Copy the residues of `bytes` to the front of `out`.
fn copy_residues(bytes: &[u8], out: &mut [u8]) {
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
}

/// The `n`th record's name, as the bespoke reader names it.
fn name(record: &[u8], n: usize) -> String {
    match name_of(record) {
        Some(name) if !name.is_empty() => String::from_utf8_lossy(name).into_owned(),
        // the bespoke reader's name for a record without one
        _ => (n + 2).to_string(),
    }
}
