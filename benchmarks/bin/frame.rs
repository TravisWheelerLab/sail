//! Framing a FASTA on several threads, against framing it on one.
//!
//! ```text
//! frame reference <path>   Framed::open, on one thread
//! frame run       <path>   FramedBuilder::open, on several threads
//! ```
//!
//! `run` takes its thread count from `RAYON_NUM_THREADS`, which is the
//! variable the harness sets for every implementation. Nothing here uses
//! rayon.

use std::io::Write;
use std::path::Path;
use std::process::ExitCode;

use libsail::format::Format;
use libsail::index::Framed;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [sub, path] = args.as_slice() else {
        eprintln!("usage: frame <reference|run> <path>");
        return ExitCode::FAILURE;
    };

    let path = Path::new(path);

    let records = match sub.as_str() {
        "reference" => open(path),
        "run" => builder_open(path),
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

fn open(path: &Path) -> Result<usize> {
    Ok(Framed::open(path, Format::Fasta)?.len())
}

fn builder_open(path: &Path) -> Result<usize> {
    let threads: usize = std::env::var("RAYON_NUM_THREADS")
        .map_err(|_| "run needs RAYON_NUM_THREADS")?
        .parse()?;

    Ok(Framed::builder(path, Format::Fasta)
        .threads(threads)
        .open()?
        .len())
}
