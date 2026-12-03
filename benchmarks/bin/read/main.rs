//! Reading every record of a FASTA into memory.
//!
//! ```text
//! read bespoke    <path>   a parallel reader written for this one job
//! read framed     <path>   the same job, written on libsail over a mapped file
//! read framed-read <path>  the same job, written on libsail over positioned
//!                          reads of a block at a time
//! read framed-load <path>  the same job, written on libsail over the whole
//!                          file read into memory
//! read check      <path>   run all three of those, failing unless they agree
//!                          with bespoke
//! read needletail <path>   needletail, keeping every record
//! read open       <path>   Fasta::open
//! ```
//!
//! `bespoke`, `framed`, `framed-read` and `framed-load` build the same thing: every record's
//! residues in one buffer with [`DELIM`] between records and [`SENTINEL`] after
//! the last, where each record starts in it, and each record's name. They take
//! their thread count from `RAYON_NUM_THREADS`. With `READ_HUGE_PAGES` set,
//! they ask the kernel to back that buffer with huge pages.
//!
//! `needletail` and `open` each end with the name and the residues of each
//! record in memory, in the library's own layout.

use std::io::Write;
use std::path::Path;
use std::process::ExitCode;

use libsail::collection::Indexable;
use libsail::format::Format;
use libsail::index::{Framed, Piece};
use libsail::seq::fasta::Fasta;
use rayon::prelude::*;

mod bespoke;

const DELIM: u8 = b'%';
const SENTINEL: u8 = b'$';

/// Groups of records for each thread in the copy.
//
// more than one, so that a thread with short records can
// take work from a thread with long ones
const GROUPS_PER_THREAD: usize = 16;

pub(crate) type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

/// What the bespoke reader builds: one buffer of residues, where each record
/// starts in it, and each record's name.
#[derive(PartialEq)]
struct SequenceFileData {
    seq: Vec<u8>,
    start_positions: Vec<usize>,
    sequence_names: Vec<String>,
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [sub, path] = args.as_slice() else {
        eprintln!(
            "usage: read <bespoke|framed|framed-read|framed-load|check|needletail|open> <path>"
        );
        return ExitCode::FAILURE;
    };

    let path = Path::new(path);

    let records = match sub.as_str() {
        "bespoke" => {
            bespoke::read_fasta(path, DELIM, bespoke::CHUNK_LEN).map(|d| d.start_positions.len())
        }
        "framed" => framed(path).map(|d| d.start_positions.len()),
        "framed-read" => framed_read(path).map(|d| d.start_positions.len()),
        "framed-load" => framed_load(path).map(|d| d.start_positions.len()),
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

/// Run every builder, and fail unless each built what the bespoke reader
/// built.
fn check(path: &Path) -> Result<usize> {
    let want = bespoke::read_fasta(path, DELIM, bespoke::CHUNK_LEN)?;

    // one result at a time beside the reference's, since
    // each holds the whole text
    for (name, build) in [
        ("framed", framed as fn(&Path) -> Result<SequenceFileData>),
        ("framed-read", framed_read),
        ("framed-load", framed_load),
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

/// Build what [`bespoke::read_fasta`] builds over a mapped file.
fn framed(path: &Path) -> Result<SequenceFileData> {
    // SAFETY: nothing writes to the fixture while a
    //         benchmark runs
    let framed = unsafe {
        Framed::builder(path, Format::Fasta)
            .threads(rayon::current_num_threads())
            .names()
            .lengths()
            .map()
    }?;

    let threads = rayon::current_num_threads();
    let index = framed.index();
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

    let mut seq = vec![0u8; total];
    if std::env::var_os("READ_HUGE_PAGES").is_some() {
        // madvise takes a page-aligned start, and the
        // allocator only promises the alignment of a u8
        const PAGE: usize = 4096;
        let start = (seq.as_ptr() as usize).next_multiple_of(PAGE);
        let end = (seq.as_ptr() as usize + total) & !(PAGE - 1);
        if end > start {
            // SAFETY: the range lies inside the allocation, and
            //         MADV_HUGEPAGE changes how its pages are
            //         backed, not what they hold
            let rc = unsafe {
                libc::madvise(start as *mut libc::c_void, end - start, libc::MADV_HUGEPAGE)
            };
            assert_eq!(rc, 0, "madvise: {}", std::io::Error::last_os_error());
        }
    }

    // cut the buffer into one part for each group of
    // records, not one for each record. the tasks then
    // write the delimiters, so no thread touches the whole
    // buffer alone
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

    // copy the residues of `bytes` to the front of `out`,
    // and return how many there were
    let copy_residues = |bytes: &[u8], out: &mut [u8]| {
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
    };

    let last = framed.len().saturating_sub(1);
    parts.into_par_iter().try_for_each(|(records, part)| {
        let base = start_positions[records.start];
        let end_of = |n: usize| if n == last { SENTINEL } else { DELIM };

        let mut reader = framed.block_reader(records);
        let mut written = 0;
        let mut in_header = true;

        while let Some(piece) = reader.next_piece()? {
            match piece {
                Piece::Whole { record: n, bytes } => {
                    let at = start_positions[n] - base;
                    let len = lens[n] as usize;
                    let residues = match memchr::memchr(b'\n', bytes) {
                        Some(i) => &bytes[i + 1..],
                        None => &[],
                    };

                    // libsail's length leaves out every ASCII
                    // whitespace byte, and copy_residues only
                    // line endings. the two agree on a file
                    // with no other whitespace in its
                    // sequence, as the fixtures are
                    copy_residues(residues, &mut part[at..at + len]);
                    part[at + len] = end_of(n);
                }
                Piece::Part {
                    record: n,
                    at,
                    last,
                    bytes,
                } => {
                    // a new long record begins
                    if at == 0 {
                        written = 0;
                        in_header = true;
                    }

                    let slot = start_positions[n] - base;
                    let body = if in_header {
                        match memchr::memchr(b'\n', bytes) {
                            Some(i) => &bytes[i + 1..],
                            None => &[],
                        }
                    } else {
                        bytes
                    };
                    in_header &= !bytes.contains(&b'\n');
                    written += copy_residues(body, &mut part[slot + written..]);

                    if last {
                        part[slot + written] = end_of(n);
                    }
                }
            }
        }

        Ok::<_, libsail::Error>(())
    })?;

    Ok(SequenceFileData {
        seq,
        start_positions,
        sequence_names,
    })
}

/// Build what [`bespoke::read_fasta`] builds without mapping the file.
fn framed_read(path: &Path) -> Result<SequenceFileData> {
    let framed = Framed::builder(path, Format::Fasta)
        .threads(rayon::current_num_threads())
        .names()
        .lengths()
        .open()?;

    let threads = rayon::current_num_threads();
    let index = framed.index();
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

    let mut seq = vec![0u8; total];
    if std::env::var_os("READ_HUGE_PAGES").is_some() {
        // madvise takes a page-aligned start, and the
        // allocator only promises the alignment of a u8
        const PAGE: usize = 4096;
        let start = (seq.as_ptr() as usize).next_multiple_of(PAGE);
        let end = (seq.as_ptr() as usize + total) & !(PAGE - 1);
        if end > start {
            // SAFETY: the range lies inside the allocation, and
            //         MADV_HUGEPAGE changes how its pages are
            //         backed, not what they hold
            let rc = unsafe {
                libc::madvise(start as *mut libc::c_void, end - start, libc::MADV_HUGEPAGE)
            };
            assert_eq!(rc, 0, "madvise: {}", std::io::Error::last_os_error());
        }
    }

    // cut the buffer into one part for each group of
    // records, not one for each record. the tasks then
    // write the delimiters, so no thread touches the whole
    // buffer alone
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

    // copy the residues of `bytes` to the front of `out`,
    // and return how many there were
    let copy_residues = |bytes: &[u8], out: &mut [u8]| {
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
    };

    let last = framed.len().saturating_sub(1);
    parts.into_par_iter().try_for_each(|(records, part)| {
        let base = start_positions[records.start];
        let end_of = |n: usize| if n == last { SENTINEL } else { DELIM };

        let mut reader = framed.block_reader(records);
        let mut written = 0;
        let mut in_header = true;

        while let Some(piece) = reader.next_piece()? {
            match piece {
                Piece::Whole { record: n, bytes } => {
                    let at = start_positions[n] - base;
                    let len = lens[n] as usize;
                    let residues = match memchr::memchr(b'\n', bytes) {
                        Some(i) => &bytes[i + 1..],
                        None => &[],
                    };

                    // libsail's length leaves out every ASCII
                    // whitespace byte, and copy_residues only
                    // line endings. the two agree on a file
                    // with no other whitespace in its
                    // sequence, as the fixtures are
                    copy_residues(residues, &mut part[at..at + len]);
                    part[at + len] = end_of(n);
                }
                Piece::Part {
                    record: n,
                    at,
                    last,
                    bytes,
                } => {
                    // a new long record begins
                    if at == 0 {
                        written = 0;
                        in_header = true;
                    }

                    let slot = start_positions[n] - base;
                    let body = if in_header {
                        match memchr::memchr(b'\n', bytes) {
                            Some(i) => &bytes[i + 1..],
                            None => &[],
                        }
                    } else {
                        bytes
                    };
                    in_header &= !bytes.contains(&b'\n');
                    written += copy_residues(body, &mut part[slot + written..]);

                    if last {
                        part[slot + written] = end_of(n);
                    }
                }
            }
        }

        Ok::<_, libsail::Error>(())
    })?;

    Ok(SequenceFileData {
        seq,
        start_positions,
        sequence_names,
    })
}

/// Build what [`bespoke::read_fasta`] builds over the whole file read into
/// memory.
fn framed_load(path: &Path) -> Result<SequenceFileData> {
    let framed = Framed::builder(path, Format::Fasta)
        .threads(rayon::current_num_threads())
        .names()
        .lengths()
        .load()?;

    let threads = rayon::current_num_threads();
    let index = framed.index();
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

    let mut seq = vec![0u8; total];
    if std::env::var_os("READ_HUGE_PAGES").is_some() {
        // madvise takes a page-aligned start, and the
        // allocator only promises the alignment of a u8
        const PAGE: usize = 4096;
        let start = (seq.as_ptr() as usize).next_multiple_of(PAGE);
        let end = (seq.as_ptr() as usize + total) & !(PAGE - 1);
        if end > start {
            // SAFETY: the range lies inside the allocation, and
            //         MADV_HUGEPAGE changes how its pages are
            //         backed, not what they hold
            let rc = unsafe {
                libc::madvise(start as *mut libc::c_void, end - start, libc::MADV_HUGEPAGE)
            };
            assert_eq!(rc, 0, "madvise: {}", std::io::Error::last_os_error());
        }
    }

    // cut the buffer into one part for each group of
    // records, not one for each record. the tasks then
    // write the delimiters, so no thread touches the whole
    // buffer alone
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

    // copy the residues of `bytes` to the front of `out`,
    // and return how many there were
    let copy_residues = |bytes: &[u8], out: &mut [u8]| {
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
    };

    let last = framed.len().saturating_sub(1);
    parts.into_par_iter().try_for_each(|(records, part)| {
        let base = start_positions[records.start];
        let end_of = |n: usize| if n == last { SENTINEL } else { DELIM };

        let mut reader = framed.block_reader(records);
        let mut written = 0;
        let mut in_header = true;

        while let Some(piece) = reader.next_piece()? {
            match piece {
                Piece::Whole { record: n, bytes } => {
                    let at = start_positions[n] - base;
                    let len = lens[n] as usize;
                    let residues = match memchr::memchr(b'\n', bytes) {
                        Some(i) => &bytes[i + 1..],
                        None => &[],
                    };

                    // libsail's length leaves out every ASCII
                    // whitespace byte, and copy_residues only
                    // line endings. the two agree on a file
                    // with no other whitespace in its
                    // sequence, as the fixtures are
                    copy_residues(residues, &mut part[at..at + len]);
                    part[at + len] = end_of(n);
                }
                Piece::Part {
                    record: n,
                    at,
                    last,
                    bytes,
                } => {
                    // a new long record begins
                    if at == 0 {
                        written = 0;
                        in_header = true;
                    }

                    let slot = start_positions[n] - base;
                    let body = if in_header {
                        match memchr::memchr(b'\n', bytes) {
                            Some(i) => &bytes[i + 1..],
                            None => &[],
                        }
                    } else {
                        bytes
                    };
                    in_header &= !bytes.contains(&b'\n');
                    written += copy_residues(body, &mut part[slot + written..]);

                    if last {
                        part[slot + written] = end_of(n);
                    }
                }
            }
        }

        Ok::<_, libsail::Error>(())
    })?;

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
