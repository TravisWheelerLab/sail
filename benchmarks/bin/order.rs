//! Reading a random sample scattered against reading it forward.
//!
//! ```text
//! order reference <path>   IndexedFasta, sample(100_000), sum the lengths
//! order run       <path>   IndexedFasta, sample_in_order(100_000), sum the lengths
//! ```
//!
//! Same collection, same backend, same count, same seed: the only difference is
//! the order the `pread`s go out in. `sample` addresses the file through a
//! permutation, so consecutive reads land independently across it;
//! `sample_in_order` names its positions ascending, so the kernel's readahead
//! has something to read ahead into.
//!
//! **note: the driver's eviction is not enough on its own here.
//!         `IndexedFasta::open` scans the whole file to build the offset
//!         table, which pulls the gigabyte straight back into the page cache,
//!         and both variants then read it warm and time the same. So this
//!         evicts again itself, after the index is built and before the first
//!         sampled read. Both variants pay the same scan and the same
//!         eviction, so the difference between them is the read order alone.

use std::fs::File;
use std::io::Write;
use std::os::fd::AsRawFd;
use std::path::Path;
use std::process::ExitCode;

use libsail::collection::{Indexable, Iterable};
use libsail::seq::fasta::IndexedFasta;

/// Records drawn, the same count the `sample` benchmark uses so the two boards
/// can be read against each other.
const SAMPLE: usize = 100_000;

/// The seed both variants draw under, so they read the same records and only
/// the order differs.
const SEED: u64 = 0x5A11;

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [sub, path] = args.as_slice() else {
        eprintln!("usage: order <reference|run> <path>");
        return ExitCode::FAILURE;
    };

    let path = Path::new(path);

    let residues = match sub.as_str() {
        "reference" => scattered(path),
        "run" => forward(path),
        other => Err(format!("unknown subcommand {other:?}").into()),
    };
    let line = residues.map(|n| format!("residues={n}"));

    match line {
        Ok(line) => {
            // observed from outside the process, so the
            // optimiser cannot skip the work
            let _ = writeln!(std::io::stdout().lock(), "{line}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("{sub} {}: {e}", path.display());
            ExitCode::FAILURE
        }
    }
}

/// Total residues over a draw read in the permutation's order.
fn scattered(path: &Path) -> Result<u64, Box<dyn std::error::Error>> {
    let c = IndexedFasta::open(path)?;

    // between building the index and reading through it:
    // what is being timed is the reads. dropping the file's
    // pages makes the reads that follow reach the disk
    let file = File::open(path)?;

    // SAFETY: the fd is open for the length of the call, and
    //         posix_fadvise reads no memory through it --
    //         0, 0 names the whole file
    let rc = unsafe { libc::posix_fadvise(file.as_raw_fd(), 0, 0, libc::POSIX_FADV_DONTNEED) };
    drop(file);

    if rc != 0 {
        return Err(format!("posix_fadvise failed with {rc}").into());
    }

    // both combinators panic when asked for more than there
    // is, and a panic mid-measurement is the worse diagnostic
    let total = c.len();

    if total < SAMPLE {
        return Err(format!("{total} records, need {SAMPLE} to sample").into());
    }

    // sample only chose positions, so every pread happens in
    // this sum
    let residues: u64 = c.sample(SAMPLE, SEED).iter().map(|r| r.len() as u64).sum();

    // a draw that read nothing would otherwise land in the
    // table as a very fast run
    if residues < SAMPLE as u64 {
        return Err(format!("{SAMPLE} of {total} records summed to {residues} residues").into());
    }

    Ok(residues)
}

/// Total residues over the same draw read in the file's order.
fn forward(path: &Path) -> Result<u64, Box<dyn std::error::Error>> {
    let c = IndexedFasta::open(path)?;

    // between building the index and reading through it:
    // what is being timed is the reads. dropping the file's
    // pages makes the reads that follow reach the disk
    let file = File::open(path)?;

    // SAFETY: the fd is open for the length of the call, and
    //         posix_fadvise reads no memory through it --
    //         0, 0 names the whole file
    let rc = unsafe { libc::posix_fadvise(file.as_raw_fd(), 0, 0, libc::POSIX_FADV_DONTNEED) };
    drop(file);

    if rc != 0 {
        return Err(format!("posix_fadvise failed with {rc}").into());
    }

    // both combinators panic when asked for more than there
    // is, and a panic mid-measurement is the worse diagnostic
    let total = c.len();

    if total < SAMPLE {
        return Err(format!("{total} records, need {SAMPLE} to sample").into());
    }

    let residues: u64 = c
        .sample_in_order(SAMPLE, SEED)
        .map(|r| r.len() as u64)
        .sum();

    // a draw that read nothing would otherwise land in the
    // table as a very fast run
    if residues < SAMPLE as u64 {
        return Err(format!("{SAMPLE} of {total} records summed to {residues} residues").into());
    }

    Ok(residues)
}
