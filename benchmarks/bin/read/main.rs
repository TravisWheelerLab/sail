//! Reading every record of a FASTA into memory, libsail against two other
//! readers.
//!
//! ```text
//! read bespoke       <path>   a parallel reader written for this one job
//! read open-threaded <path>   Fasta::open_threaded
//! read needletail    <path>   needletail, keeping every record
//! read open          <path>   Fasta::open
//! ```
//!
//! Every implementation ends with the name and the residues of each record in
//! memory, in its own layout. The bespoke reader and the needletail loop each
//! put all the residues in one buffer. libsail makes one record for each
//! sequence.
//!
//! `bespoke` takes its thread count from `RAYON_NUM_THREADS` through rayon, and
//! `open-threaded` reads the same variable.

use std::io::Write;
use std::path::Path;
use std::process::ExitCode;

use libsail::collection::Indexable;
use libsail::seq::fasta::Fasta;

mod bespoke;

const DELIM: u8 = b'%';
const SENTINEL: u8 = b'$';

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

/// What the bespoke reader builds: every record's residues in one buffer with
/// [`DELIM`] between records, where each record starts in it, and each
/// record's name.
struct SequenceFileData {
    seq: Vec<u8>,
    start_positions: Vec<usize>,
    sequence_names: Vec<String>,
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [sub, path] = args.as_slice() else {
        eprintln!("usage: read <bespoke|open-threaded|needletail|open> <path>");
        return ExitCode::FAILURE;
    };

    let path = Path::new(path);

    let records = match sub.as_str() {
        "bespoke" => bespoke(path),
        "open-threaded" => open_threaded(path),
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

fn bespoke(path: &Path) -> Result<usize> {
    let data = bespoke::read_fasta(path, DELIM, bespoke::CHUNK_LEN)?
        .ok_or("the bespoke reader declined the file")?;

    // every part of the result is held to here, as the
    // other implementations hold theirs
    let SequenceFileData {
        seq,
        start_positions,
        sequence_names,
    } = &data;
    assert_eq!(start_positions.len(), sequence_names.len());
    assert_eq!(seq.last(), Some(&SENTINEL));

    Ok(start_positions.len())
}

fn open_threaded(path: &Path) -> Result<usize> {
    let threads: usize = std::env::var("RAYON_NUM_THREADS")
        .map_err(|_| "open-threaded needs RAYON_NUM_THREADS")?
        .parse()?;

    Ok(Fasta::open_threaded(path, threads)?.len())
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
