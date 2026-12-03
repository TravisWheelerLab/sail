//! libsail's own choices, each measured against the alternative it was chosen
//! over.
//!
//! Every benchmark here is two implementations of one piece of work, a
//! reference and a candidate. A number here means something only against the
//! reference, which is why it is listed first and the ratio is against it. Each
//! entry says what kind of thing its reference is and what the candidate does
//! that the reference does not.
//!
//! The binaries doing the work live in `bin/`, each taking `<variant> <path>`. They print one `key=value` line so the optimiser cannot
//! throw the work away; nothing reads it.

use std::path::Path;

use anyhow::bail;
use michi::{Cmd, PipelineBuilder, Step, Table};

use crate::board::{Board, Group};
use crate::{Fixture, Opts, describe, ensure_fixture, ensure_long, evict, reset};

// ---

/// One implementation of the benchmark's work.
struct Row {
    /// The row label.
    name: &'static str,

    /// The subcommand of the benchmark's binary.
    sub: &'static str,

    threads: Threads,
}

/// How many threads an implementation runs on.
#[derive(Clone, Copy, PartialEq)]
enum Threads {
    One,

    /// As many as `--threads` gives.
    Many,
}

/// What kind of thing the reference is.
enum Against {
    /// Less work than the candidate, done the same way. `built` says what
    /// the floor does and what way that is.
    Floor { built: &'static str },

    /// Another choice inside libsail.
    Libsail,

    /// Another library. `built` says how its implementation was made.
    Competitor { built: &'static str },

    /// Code written for this one piece of work, with no library's
    /// generality. `built` says what it does.
    Bespoke { built: &'static str },
}

/// One input of a benchmark.
struct Case {
    input: Input,

    /// The most the candidate's time may be on this input, as a multiple of
    /// the reference's. The run fails above it. `None` for a benchmark with
    /// a threaded implementation, which has no check yet.
    //
    // tuned to catch a regression: a little above the
    // larger of the warm and the cold ratio, measured when
    // the benchmark was last tuned
    limit: Option<f64>,
}

/// One comparison: a reference and the candidate measured against it.
struct Bench {
    /// The row group.
    name: &'static str,

    /// The binary under `bin/` that runs it.
    bin: &'static str,

    /// Whether its binary has a `check` subcommand, run before the timed runs,
    /// which fails unless both implementations give the same answer.
    check: bool,

    /// What both implementations do.
    same_work: &'static str,

    reference: Row,
    candidate: Row,
    against: Against,

    /// What the candidate does that the reference does not.
    mechanism: &'static str,

    /// The inputs it runs on.
    cases: &'static [Case],
}

impl Bench {
    fn rows(&self) -> [&Row; 2] {
        [&self.reference, &self.candidate]
    }

    /// Whether either implementation runs on `--threads` threads.
    fn threaded(&self) -> bool {
        self.rows().iter().any(|r| r.threads == Threads::Many)
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Input {
    /// `bench.fa`, records of a few hundred residues.
    Short,

    /// `long.fa`, 32 records of 32 MiB.
    Long,
}

impl Input {
    /// The name the board prints beside this input's rows.
    fn label(self) -> &'static str {
        match self {
            Input::Short => "short",
            Input::Long => "long",
        }
    }

    fn path(self, fixture: &Fixture) -> &Path {
        match self {
            Input::Short => &fixture.fasta,
            Input::Long => &fixture.long,
        }
    }
}

fn benches() -> Vec<Bench> {
    vec![
        Bench {
            name: "index",
            bin: "index",
            check: false,
            same_work: "Each implementation reads the file once and searches all of it.",
            reference: Row {
                name: "memchr floor",
                sub: "reference",
                threads: Threads::One,
            },
            candidate: Row {
                name: "build_index",
                sub: "run",
                threads: Threads::One,
            },
            against: Against::Floor {
                built: "The floor counts each newline with memchr. It uses one thread and the \
                        same 1 MiB reads. The floor does a different search from build_index. \
                        We chose it because the file has more newlines than delimiters.",
            },
            mechanism: "build_index finds each newline that comes before a delimiter. It keeps the offset of each one.",
            cases: &[Case {
                input: Input::Short,
                limit: Some(2.0),
            }],
        },
        Bench {
            name: "sample",
            bin: "sample",
            check: false,
            same_work: "Each implementation reads 100,000 records and adds their lengths.",
            reference: Row {
                name: "in memory",
                sub: "reference",
                threads: Threads::One,
            },
            candidate: Row {
                name: "on disk",
                sub: "run",
                threads: Threads::One,
            },
            against: Against::Libsail,
            mechanism: "IndexedFasta parses only the records in the sample. Fasta parses all the records before the first read.",
            cases: &[Case {
                input: Input::Short,
                limit: Some(0.27),
            }],
        },
        Bench {
            name: "order",
            bin: "order",
            check: false,
            same_work: "Each implementation reads 100,000 records from an indexed file of 1 GiB.",
            reference: Row {
                name: "scattered",
                sub: "reference",
                threads: Threads::One,
            },
            candidate: Row {
                name: "in order",
                sub: "run",
                threads: Threads::One,
            },
            against: Against::Libsail,
            mechanism: "sample_in_order reads its records in file order. sample reads its records in the order of the draw.",
            cases: &[Case {
                input: Input::Short,
                limit: Some(0.07),
            }],
        },
        Bench {
            name: "mmap",
            bin: "mmap",
            check: false,
            same_work: "Each implementation reads 1,000,000 records from an indexed file.",
            reference: Row {
                name: "pread",
                sub: "reference",
                threads: Threads::One,
            },
            candidate: Row {
                name: "mmap",
                sub: "run",
                threads: Threads::One,
            },
            against: Against::Libsail,
            mechanism: "With a mapped file, libsail takes each record as a slice of the map. With positioned reads, libsail copies each record into a new buffer.",
            cases: &[Case {
                input: Input::Short,
                limit: Some(0.95),
            }],
        },
        Bench {
            name: "threaded-framing",
            bin: "frame",
            check: false,
            same_work: "Each implementation finds the start and the length of each record.",
            reference: Row {
                name: "Framed::open",
                sub: "reference",
                threads: Threads::One,
            },
            candidate: Row {
                name: "Framed::open_threaded",
                sub: "run",
                threads: Threads::Many,
            },
            against: Against::Libsail,
            mechanism: "Framed::open_threaded divides the file into one range for each thread. The threads scan their ranges at the same time.",
            cases: &[
                Case {
                    input: Input::Short,
                    limit: None,
                },
                Case {
                    input: Input::Long,
                    limit: None,
                },
            ],
        },
        Bench {
            name: "threaded-parsing",
            bin: "open",
            check: false,
            same_work: "Each implementation parses all the records of the file into memory.",
            reference: Row {
                name: "Fasta::open",
                sub: "reference",
                threads: Threads::One,
            },
            candidate: Row {
                name: "Fasta::open_threaded",
                sub: "run",
                threads: Threads::Many,
            },
            against: Against::Libsail,
            mechanism: "Fasta::open_threaded gives each thread one group of records. The threads parse their groups at the same time. Fasta::open reads the full file into memory before it parses. Fasta::open_threaded reads each group when it parses the group.",
            cases: &[
                Case {
                    input: Input::Short,
                    limit: None,
                },
                Case {
                    input: Input::Long,
                    limit: None,
                },
            ],
        },
        Bench {
            name: "read-against-bespoke",
            bin: "read",
            check: true,
            same_work: "Each implementation puts the residues of all the records in one \
                        buffer. Each implementation also keeps the start and the name of each \
                        record.",
            reference: Row {
                name: "bespoke reader",
                sub: "bespoke",
                threads: Threads::Many,
            },
            candidate: Row {
                name: "bespoke on Framed",
                sub: "framed-read",
                threads: Threads::Many,
            },
            against: Against::Bespoke {
                built: "The reference is a parallel reader written for one purpose. It finds \
                        the records itself. It reads the file in blocks of 1 MiB on many \
                        threads.",
            },
            mechanism: "libsail finds each record with a Framed builder. In the same pass \
                        libsail records the name and the sequence length of each record. Then \
                        the candidate copies the residues from a block reader. The candidate \
                        does not map the file.",
            cases: &[
                Case {
                    input: Input::Short,
                    limit: None,
                },
                Case {
                    input: Input::Long,
                    limit: None,
                },
            ],
        },
        Bench {
            name: "block-reader-against-map",
            bin: "read",
            check: true,
            same_work: "Each implementation puts the residues of all the records in one \
                        buffer. Each implementation also keeps the start and the name of each \
                        record.",
            reference: Row {
                name: "Framed, mapped",
                sub: "framed",
                threads: Threads::Many,
            },
            candidate: Row {
                name: "Framed, block reader",
                sub: "framed-read",
                threads: Threads::Many,
            },
            against: Against::Libsail,
            mechanism: "The candidate reads the file with positioned reads of 1 MiB. The \
                        reference maps the file. The two run the same code on libsail.",
            cases: &[
                Case {
                    input: Input::Short,
                    limit: None,
                },
                Case {
                    input: Input::Long,
                    limit: None,
                },
            ],
        },
        Bench {
            name: "load-against-open",
            bin: "read",
            check: true,
            same_work: "Each implementation puts the residues of all the records in one \
                        buffer. Each implementation also keeps the start and the name of each \
                        record.",
            reference: Row {
                name: "FramedBuilder::open",
                sub: "framed-read",
                threads: Threads::Many,
            },
            candidate: Row {
                name: "FramedBuilder::load",
                sub: "framed-load",
                threads: Threads::Many,
            },
            against: Against::Libsail,
            mechanism: "FramedBuilder::load reads the whole file into memory during the scan. \
                        The block reader then takes each record from that memory without a \
                        read of the file.",
            cases: &[
                Case {
                    input: Input::Short,
                    limit: None,
                },
                Case {
                    input: Input::Long,
                    limit: None,
                },
            ],
        },
        Bench {
            name: "read-against-needletail",
            bin: "read",
            check: false,
            same_work: "Each implementation puts the name and the residues of each record in memory.",
            reference: Row {
                name: "needletail",
                sub: "needletail",
                threads: Threads::One,
            },
            candidate: Row {
                name: "Fasta::open",
                sub: "open",
                threads: Threads::One,
            },
            against: Against::Competitor {
                built: "The reference is needletail. We know of no other Rust crate that \
                        reads FASTA at a speed near the speed of libsail. needletail gives \
                        one record at a time. The benchmark copies the residues of each \
                        record into one buffer and keeps each header line.",
            },
            mechanism: "Fasta::open reads the full file into memory. Then it parses each record.",
            cases: &[
                Case {
                    input: Input::Short,
                    limit: Some(2.0),
                },
                Case {
                    input: Input::Long,
                    limit: Some(0.88),
                },
            ],
        },
    ]
}

// --- the run

pub(crate) fn run(which: Option<&str>, o: &Opts) -> anyhow::Result<()> {
    let all = benches();
    let chosen: Vec<&Bench> = match which {
        None => all.iter().collect(),
        Some(name) => {
            let found: Vec<&Bench> = all.iter().filter(|b| b.name == name).collect();
            if found.is_empty() {
                let known: Vec<&str> = all.iter().map(|b| b.name).collect();
                bail!(
                    "no benchmark called {name:?}; there is {}",
                    known.join(", ")
                )
            }

            found
        }
    };

    if let Some(bench) = chosen.iter().find(|b| b.threaded())
        && o.threads.is_none()
    {
        bail!("{} runs in parallel, so it needs --threads", bench.name)
    }

    let out = o.out();
    let fixture = Fixture::at(&out)?;
    ensure_fixture(&fixture, &out, o)?;

    let uses = |input: Input| {
        chosen
            .iter()
            .any(|b| b.cases.iter().any(|c| c.input == input))
    };

    let long = uses(Input::Long);
    if long {
        ensure_long(&fixture, &out, o)?;
    }

    let mut header = Vec::new();
    for input in [Input::Short, Input::Long] {
        if uses(input) {
            header.push(describe(input.path(&fixture))?);
        }
    }

    let mut how = format!(
        "min of {} - {}",
        o.repeat,
        if o.warm { "warm" } else { "cold" }
    );
    if let Some(n) = o.threads
        && chosen.iter().any(|b| b.threaded())
    {
        how = format!("{how} - {n} threads");
    }
    header.push(how);

    let plan: Vec<Group> = chosen
        .iter()
        .map(|b| Group {
            name: b.name,
            caption: caption(b, o.threads),
            rows: b.rows().iter().map(|r| r.name).collect(),
            cases: b.cases.iter().map(|c| (c.input.label(), c.limit)).collect(),
        })
        .collect();

    let board = Board::new(&plan, header, "base", o.repeat);
    let painter = board.start();

    let ran = chosen.iter().try_for_each(|bench| {
        bench
            .cases
            .iter()
            .try_for_each(|case| one(bench, case.input, &fixture, &board, o))
    });

    // the thread lets go of stdout before anything else
    // writes to it, including the error that stopped the run
    painter.stop();
    ran?;

    let missed = board.finish();
    if !missed.is_empty() {
        bail!("{}", missed.join("\n"))
    }

    Ok(())
}

/// The sections printed under a benchmark's numbers.
fn caption(bench: &Bench, threads: Option<usize>) -> Vec<(&'static str, String)> {
    let against = match bench.against {
        Against::Floor { .. } => "a floor",
        Against::Libsail => "libsail",
        Against::Competitor { .. } => "a competitor",
        Against::Bespoke { .. } => "bespoke code",
    };
    let count = |row: &Row| match (row.threads, threads) {
        (Threads::Many, Some(n)) => n,
        _ => 1,
    };

    let mut sections = vec![
        ("work", bench.same_work.to_string()),
        ("against", against.to_string()),
        (
            "threads",
            format!(
                "{} against {}",
                count(&bench.candidate),
                count(&bench.reference)
            ),
        ),
        ("mechanism", bench.mechanism.to_string()),
    ];
    if let Against::Floor { built } | Against::Competitor { built } | Against::Bespoke { built } =
        bench.against
    {
        sections.push(("reference", built.to_string()));
    }

    sections
}

fn one(
    bench: &Bench,
    input: Input,
    fixture: &Fixture,
    board: &Board,
    o: &Opts,
) -> anyhow::Result<()> {
    let out = o.out();
    let fasta = input.path(fixture);

    let mut pipeline = PipelineBuilder::new()
        .stderr_dir(out.join("stderr"))
        .step(Step::serial([crate::build(&[bench.bin, "evict"])]).name("build"));

    if bench.check {
        let many = bench.threaded().then_some(Threads::Many);
        let check = threaded(
            many.unwrap_or(Threads::One),
            Cmd::new(crate::binary(bench.bin)),
            o,
        )
        .name("check")
        .sub("check")
        .path(fasta);
        pipeline = pipeline.step(Step::serial([check]).name("check"));
    }

    pipeline = pipeline.step(dry_run(bench, fasta, o));

    for row in bench.rows() {
        pipeline = pipeline.step(Step::serial(runs(bench, row, input, fasta, o)).name(row.name));
    }

    pipeline
        .sink(Table::new(out.join(format!(
            "api-{}-{}.tbl",
            bench.name,
            input.label()
        ))))
        .sink(board.clone())
        .build()?
        .run()?;

    Ok(())
}

/// One unrecorded run of each implementation, so a measured one is never the first to
/// load the binary and never the first to fail.
//
// the page cache was what this warmed until eviction took
// that over, and eviction runs before every measured run
// rather than once at the top
fn dry_run(bench: &Bench, fasta: &Path, o: &Opts) -> Step {
    let mut cmds = Vec::new();
    for row in bench.rows() {
        cmds.push(reset(fasta));
        cmds.push(cmd(bench, row, fasta, o).name(format!("dry {}", row.name)));
    }

    Step::serial(cmds).name("dry run")
}

/// `repeat` runs of one implementation, each from a clean slate.
fn runs(bench: &Bench, row: &Row, input: Input, fasta: &Path, o: &Opts) -> Vec<Cmd> {
    let mut cmds = Vec::new();

    for i in 1..=o.repeat {
        // an index the run before it left behind would
        // otherwise be there to be found, which is a
        // different measurement
        cmds.push(reset(fasta));

        // after reset and immediately before the command,
        // so nothing between the two pulls the file back in
        if !o.warm {
            cmds.push(evict(fasta));
        }

        cmds.push(
            cmd(bench, row, fasta, o)
                .name(format!("{}#{i}", row.sub))
                .field("op", bench.name)
                .field("input", input.label())
                .field("bench", row.name),
        );
    }

    cmds
}

fn cmd(bench: &Bench, row: &Row, fasta: &Path, o: &Opts) -> Cmd {
    threaded(row.threads, Cmd::new(crate::binary(bench.bin)), o)
        .sub(row.sub)
        .path(fasta)
}

/// `cmd` with its thread count set: `--threads` for [`Threads::Many`], and 1
/// otherwise.
fn threaded(threads: Threads, cmd: Cmd, o: &Opts) -> Cmd {
    match (threads, o.threads) {
        (Threads::Many, Some(n)) => cmd.env("RAYON_NUM_THREADS", n),
        _ => cmd.env("RAYON_NUM_THREADS", 1),
    }
}
