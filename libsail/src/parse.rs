//! Turning bytes back into records.

#[cfg(any(unix, windows))]
use std::fs::File;
#[cfg(any(unix, windows))]
use std::path::Path;

use crate::Record;
#[cfg(any(unix, windows))]
use crate::error::Error;
use crate::error::Result;
#[cfg(any(unix, windows))]
use crate::format::Format;
#[cfg(any(unix, windows))]
use crate::index::{CHUNK, Offset, file_offsets_for};

/// A trait to read one record of a format out of the bytes it occupies.
pub trait Parse {
    type Record: Record;

    /// The record held in `bytes`.
    //
    // no receiver, so a disk-backed Indexable::get -- which
    // takes &self -- can call it without a RefCell or a
    // Mutex
    //
    // an error rather than an Option: across millions of
    // records, knowing that one failed is not enough to
    // act on
    fn parse(bytes: &[u8]) -> Result<Self::Record>;
}

/// Parse every record of the file at `path` on `threads` threads, in file
/// order.
///
/// # Errors
///
/// A `threads` of 0 is an error. So is a record that fails to parse, and the
/// earliest such record in the file is the one reported.
#[cfg(any(unix, windows))]
pub(crate) fn file_threaded<P>(
    path: &Path,
    format: Format,
    threads: usize,
) -> Result<Vec<P::Record>>
where
    P: Parse,
    P::Record: Send,
{
    crate::threads::check(threads)?;

    let file = File::open(path)?;
    let offsets = file_offsets_for(&file, format, threads)?;
    let Some(last) = offsets.last() else {
        return Ok(Vec::new());
    };
    let end = last.start + last.n_bytes as u64;
    let jobs = threads.min(offsets.len());

    // one run of records per job, cut where the bytes
    // divide evenly, so each job reads one stretch of
    // the file front to back
    let cut = |n: usize| {
        let at = end / jobs as u64 * n as u64;

        offsets.partition_point(|o| o.start < at)
    };

    let parts = crate::threads::run(jobs, threads, |n| {
        let last_run = n + 1 == jobs;
        let run = cut(n)..if last_run { offsets.len() } else { cut(n + 1) };

        parse_run::<P>(&file, &offsets, run)
    })?;

    let mut records = Vec::with_capacity(offsets.len());
    for part in parts {
        records.extend(part);
    }

    Ok(records)
}

/// Parse the records of `file` that `offsets[run]` addresses, in order.
#[cfg(any(unix, windows))]
fn parse_run<P: Parse>(
    file: &File,
    offsets: &[Offset],
    run: std::ops::Range<usize>,
) -> Result<Vec<P::Record>> {
    let Some(last) = offsets[run.clone()].last() else {
        return Ok(Vec::new());
    };
    let run_end = last.start + last.n_bytes as u64;

    // buf holds the file from buf_start on, and is refilled
    // from the start of the first record that runs past it
    let mut buf = Vec::new();
    let mut buf_start = 0u64;
    let mut records = Vec::with_capacity(run.len());

    for i in run {
        let o = offsets[i];
        let record_end = o.start + o.n_bytes as u64;

        if record_end > buf_start + buf.len() as u64 {
            let len = (o.n_bytes as u64).max(CHUNK as u64).min(run_end - o.start);
            buf.resize(len as usize, 0);
            crate::pread::read_exact_at(file, &mut buf, o.start)?;
            buf_start = o.start;
        }

        let at = (o.start - buf_start) as usize;
        records.push(
            P::parse(&buf[at..at + o.n_bytes])
                .map_err(|e| Error::parse(format!("record {i} at byte {}: {e}", o.start)))?,
        );
    }

    Ok(records)
}
