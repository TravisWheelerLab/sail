//! The comparison, drawn as it fills.
//!
//! Every row a run will produce is printed once, empty, and each is rewritten
//! in place as its measurements land. A pipeline's own progress is not shown:
//! what a reader wants from a benchmark is the numbers, and a list of the
//! commands that produced them is the table's job.
//!
//! Falls back to one line per finished row where stdout is not a terminal, so
//! piping the run to a file still leaves something to read.

use std::io::{IsTerminal, Write};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

use michi::{Item, Sink, Step};

use crate::ms;

// --- colour

const RESET: &str = "\x1b[0m";
const BOLD: &str = "\x1b[1m";
const DIM: &str = "\x1b[2m";
const GREEN: &str = "\x1b[32m";
const YELLOW: &str = "\x1b[33m";
const RED: &str = "\x1b[31m";
const CYAN: &str = "\x1b[36m";
const MAGENTA: &str = "\x1b[35m";

/// One frame per tick of the painter, so something moves even while a four
/// second run is in flight.
const SPINNER: [char; 10] = ['⠋', '⠙', '⠹', '⠸', '⠼', '⠴', '⠦', '⠧', '⠇', '⠏'];

/// How often the board repaints itself between events.
const TICK: Duration = Duration::from_millis(80);

/// Columns the table takes, its two-space indent included.
//
// the sum of the widths in the heading's format string in
// paint, which every row matches. the header is wrapped to
// it so that nothing above the table is wider than it
const TABLE_WIDTH: usize = 73;

/// The width of a caption section's label, with the space after it.
const LABEL_WIDTH: usize = 11;

/// The columns a caption's text starts at: three spaces and the section's
/// label.
const CAPTION_INDENT: usize = 3 + LABEL_WIDTH;

/// The width of the column that names a group's input.
const CASE_WIDTH: usize = 7;

/// The width of the column that names a row.
const TOOL_WIDTH: usize = 21;

/// One colour per row of a group, so a row is recognisable before it is read.
//
// by position rather than by name: under `cli` every
// operation lists sail, then seqkit, then an esl-* miniapp,
// so this gives each tool the same colour throughout without
// the board having to know any of their names
fn colour_at(n: usize) -> &'static str {
    match n {
        0 => CYAN,
        1 => MAGENTA,
        _ => YELLOW,
    }
}

// --- the rows

/// One tool's row under one operation.
struct Row {
    op: &'static str,

    /// The input this row ran on, or `""` for a group with one input.
    case: &'static str,
    tool: &'static str,

    /// Every wall time reported so far, one per repeat.
    walls: Vec<f64>,
    sys_s: f64,
    max_rss_kb: i64,
}

impl Row {
    fn stats(&self) -> Option<(f64, f64)> {
        let best = self.walls.iter().copied().fold(f64::INFINITY, f64::min);
        if !best.is_finite() {
            return None;
        }

        let n = self.walls.len();
        let mean = self.walls.iter().sum::<f64>() / n as f64;
        let stddev = if n < 2 {
            0.0
        } else {
            (self.walls.iter().map(|w| (w - mean).powi(2)).sum::<f64>() / (n - 1) as f64).sqrt()
        };

        Some((best, stddev))
    }
}

/// One group of rows, as the caller plans it.
pub(crate) struct Group {
    pub(crate) name: &'static str,

    /// The sections printed under the board for this group, each a label
    /// and its text.
    pub(crate) caption: Vec<(&'static str, String)>,

    /// The row labels, with the one every ratio is against first.
    pub(crate) rows: Vec<&'static str>,

    /// The inputs the rows run on, each a label and a limit. The limit is the
    /// most the last row's time may be, as a multiple of the first row's. A
    /// group with one input gives it the label `""`.
    pub(crate) cases: Vec<(&'static str, Option<f64>)>,
}

/// What is printed under the board for one group.
struct Claim {
    op: &'static str,
    caption: Vec<(&'static str, String)>,
    cases: Vec<(&'static str, Option<f64>)>,
}

/// What the pipeline is doing right now, for the line under the board.
struct Running {
    label: String,
    line: String,
    since: Instant,
}

struct State {
    rows: Vec<Row>,

    /// What the ratio column is against, for its heading.
    subject: &'static str,

    /// The command in flight, redrawn every tick so its clock runs.
    running: Option<Running>,

    /// When the whole run started, for the total on the status line.
    started: Instant,

    /// Why each operation's tools are doing the same work, printed under the
    /// board because a reader who cannot check the claim cannot read the rows.
    claims: Vec<Claim>,
    repeat: usize,
    header: Vec<String>,
    tty: bool,

    /// Screen rows the last paint took, which the next one moves back over.
    painted: usize,
}

/// The board, shared with the pipeline that fills it.
#[derive(Clone)]
pub(crate) struct Board(Arc<Mutex<State>>);

/// The repainting thread, stopped when the run ends.
pub(crate) struct Painter {
    stop: Arc<AtomicBool>,
    handle: Option<thread::JoinHandle<()>>,
}

impl Painter {
    /// Stop repainting and wait for the thread to let go of stdout.
    pub(crate) fn stop(mut self) {
        self.stop.store(true, Ordering::Relaxed);
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
    }
}

impl Board {
    /// A row per tool per operation, in the order they will run.
    pub(crate) fn new(
        plan: &[Group],
        header: Vec<String>,
        subject: &'static str,
        repeat: usize,
    ) -> Board {
        let mut rows = Vec::new();
        let claims = plan
            .iter()
            .map(|group| Claim {
                op: group.name,
                caption: group.caption.clone(),
                cases: group.cases.clone(),
            })
            .collect();

        for group in plan {
            for (case, _) in &group.cases {
                for tool in &group.rows {
                    rows.push(Row {
                        op: group.name,
                        case,
                        tool,
                        walls: Vec::new(),
                        sys_s: 0.0,
                        max_rss_kb: 0,
                    });
                }
            }
        }

        Board(Arc::new(Mutex::new(State {
            rows,
            subject,
            running: None,
            started: Instant::now(),
            claims,
            repeat,
            // one column short, for the space paint puts
            // in front of each line
            header: header
                .iter()
                .flat_map(|line| wrap(line, TABLE_WIDTH - 1))
                .collect(),
            tty: std::io::stdout().is_terminal(),
            painted: 0,
        })))
    }

    /// Draw the empty board and keep it moving.
    //
    // a thread rather than a repaint per event: the events
    // are seconds apart, and a clock that only ticks when
    // something finishes is not a clock
    pub(crate) fn start(&self) -> Painter {
        let mut state = self.0.lock().unwrap();

        if !state.tty {
            for line in &state.header {
                println!("{line}");
            }

            return Painter {
                stop: Arc::new(AtomicBool::new(true)),
                handle: None,
            };
        }

        state.started = Instant::now();
        paint(&mut state);
        drop(state);

        let stop = Arc::new(AtomicBool::new(false));
        let shared = self.0.clone();
        let flag = stop.clone();

        let handle = thread::spawn(move || {
            while !flag.load(Ordering::Relaxed) {
                thread::sleep(TICK);

                if let Ok(mut state) = shared.lock() {
                    paint(&mut state);
                }
            }
        });

        Painter {
            stop,
            handle: Some(handle),
        }
    }

    /// Leave the finished board in the scrollback, with what each row rests
    /// on. Returns one line for each group that went over its limit.
    pub(crate) fn finish(&self) -> Vec<String> {
        let mut state = self.0.lock().unwrap();
        state.running = None;

        if state.tty {
            paint(&mut state);
        }

        let mut missed = Vec::new();
        let say = |line: String| println!("{}", if state.tty { line } else { plain(&line) });

        println!();
        for claim in &state.claims {
            say(format!(" {BOLD}{}{RESET}", claim.op));

            for (label, text) in &claim.caption {
                // a section's label goes on its first line only
                let mut label = *label;

                for part in wrap(text, TABLE_WIDTH - CAPTION_INDENT) {
                    say(format!("   {label:<LABEL_WIDTH$}{DIM}{part}{RESET}"));

                    label = "";
                }
            }

            let mut label = "limit";
            for (case, limit) in &claim.cases {
                let (Some(limit), Some(ratio)) = (*limit, last_ratio(&state, claim.op, case))
                else {
                    continue;
                };

                let on = if case.is_empty() {
                    String::new()
                } else {
                    format!(" on {case}")
                };
                let (colour, verdict) = if ratio <= limit {
                    (GREEN, "met")
                } else {
                    missed.push(format!(
                        "{}{on} took {ratio:.2}x its reference, and its limit is {limit:.2}x",
                        claim.op
                    ));

                    (RED, "missed")
                };
                say(format!(
                    "   {label:<LABEL_WIDTH$}{colour}{limit:.2}x{on}, {verdict} at {ratio:.2}x{RESET}"
                ));

                label = "";
            }
            println!();
        }

        missed
    }
}

impl Sink for Board {
    fn item_start(&mut self, _step: &Step, _at: usize, item: Item<'_>) -> anyhow::Result<()> {
        let mut state = self.0.lock().unwrap();

        state.running = Some(Running {
            label: item.label(),
            line: item.line().unwrap_or_default(),
            since: Instant::now(),
        });

        Ok(())
    }

    fn item_done(&mut self, _step: &Step, _at: usize, item: Item<'_>) -> anyhow::Result<()> {
        // the build and the warmup carry no bench field,
        // which is what keeps them off the board
        let (Some(op), Some(bench)) = (item.fields().get("op"), item.fields().get("bench")) else {
            return Ok(());
        };
        let case = item.fields().get("input").map_or("", |case| case.as_str());
        let Some(t) = item.status().timing() else {
            return Ok(());
        };

        let mut state = self.0.lock().unwrap();

        let repeat = state.repeat;
        let Some(row) = state
            .rows
            .iter_mut()
            .find(|r| r.op == op && r.case == case && r.tool == bench)
        else {
            return Ok(());
        };

        // the fastest run's kernel time, kept with it: two
        // numbers from two different runs describe nothing
        if row.walls.iter().copied().fold(f64::INFINITY, f64::min) > t.wall_s {
            row.sys_s = t.sys_s.unwrap_or(0.0);
        }
        row.walls.push(t.wall_s);
        row.max_rss_kb = row.max_rss_kb.max(t.max_rss_kb.unwrap_or(0));

        let full = row.walls.len() == repeat;
        let (op, case, tool) = (row.op, row.case, row.tool);

        if state.tty {
            paint(&mut state);
        } else if full {
            // the group's name, above the first of its rows
            let first = state.rows.iter().find(|r| r.op == op);
            if first.is_some_and(|r| r.case == case && r.tool == tool) {
                println!(" {op}");
            }
            println!("{}", plain(&line_for(&state, op, case, tool)));
        }

        Ok(())
    }
}

// --- drawing

/// The first row of `op` on `case`, which every ratio in the group is
/// against.
//
// first rather than fastest: the question a group answers is
// what the others cost relative to the one being measured,
// and that is the one written down first
fn subject_of(state: &State, op: &str, case: &str) -> Option<f64> {
    state
        .rows
        .iter()
        .find(|r| r.op == op && r.case == case)
        .and_then(|r| r.stats().map(|(w, _)| w))
}

/// The best time of the last row of `op` on `case` over the best time of the
/// first.
fn last_ratio(state: &State, op: &str, case: &str) -> Option<f64> {
    let last = state.rows.iter().rfind(|r| r.op == op && r.case == case)?;

    Some(last.stats()?.0 / subject_of(state, op, case)?)
}

/// Where `tool` sits among the rows of `op` on `case`.
fn place_of(state: &State, op: &str, case: &str, tool: &str) -> usize {
    state
        .rows
        .iter()
        .filter(|r| r.op == op && r.case == case)
        .position(|r| r.tool == tool)
        .unwrap_or(0)
}

fn line_for(state: &State, op: &str, case: &str, tool: &str) -> String {
    let row = state
        .rows
        .iter()
        .find(|r| r.op == op && r.case == case && r.tool == tool)
        .expect("a row that was just written");

    let place = place_of(state, op, case, tool);
    let subject = place == 0;

    // the input's name goes on the first of its rows only
    let label = if subject { case } else { "" };

    let colour = colour_at(place);
    let weight = if subject { BOLD } else { "" };

    let Some((wall, stddev)) = row.stats() else {
        return format!("  {DIM}{label:<CASE_WIDTH$} {tool:<TOOL_WIDTH$}       —{RESET}");
    };

    // still running: a spinner rather than a bar, so a row
    // that is working looks like the status line does
    if row.walls.len() < state.repeat {
        let frame = SPINNER
            [(state.started.elapsed().as_secs_f64() / TICK.as_secs_f64()) as usize % SPINNER.len()];

        return format!(
            "  {label:<CASE_WIDTH$} {weight}{colour}{tool:<TOOL_WIDTH$}{RESET} {colour}{frame}{RESET} \
             {DIM}{}/{}{RESET}",
            row.walls.len(),
            state.repeat,
        );
    }

    let ratio = subject_of(state, op, case).map(|s| wall / s);

    let ratio_text = match ratio {
        Some(r) if (r - 1.0).abs() < 0.005 => format!("{DIM}1.00x{RESET}"),
        Some(r) if r > 1.0 => format!("{RED}{r:.2}x{RESET}"),
        Some(r) => format!("{GREEN}{r:.2}x{RESET}"),
        None => "—".to_string(),
    };

    format!(
        "  {label:<CASE_WIDTH$} {weight}{colour}{tool:<TOOL_WIDTH$} {:>11} {DIM}{:>9}{RESET}{weight}{colour} {:>10}{RESET} {:>8}",
        ms(wall),
        ms(stddev),
        // ru_maxrss is KiB on linux, so this is MiB and
        // says so: the difference reaches 5% by a gigabyte
        format!("{:.1} MiB", row.max_rss_kb as f64 / 1024.0),
        ratio_text,
    )
}

/// Rewrite the whole board in place.
//
// the cursor goes back over the rows the last paint took
// and clears from there to the end of the screen, because a
// shorter line would otherwise leave the tail of a longer
// one behind
fn paint(state: &mut State) {
    let mut out = std::io::stdout().lock();

    if state.painted > 0 {
        let _ = write!(out, "\x1b[{}A\x1b[J", state.painted);
    }

    let mut lines: Vec<String> = state
        .header
        .iter()
        .map(|line| format!(" {DIM}{line}{RESET}"))
        .collect();
    lines.extend([
        String::new(),
        format!(
            "  {BOLD}{:<CASE_WIDTH$} {:<TOOL_WIDTH$} {:>11} {:>9} {:>10} {:>8}{RESET}",
            "input",
            "tool",
            "wall",
            "±",
            "rss",
            format!("vs {}", state.subject)
        ),
        format!("  {DIM}{}{RESET}", "─".repeat(TABLE_WIDTH - 2)),
    ]);

    let ops: Vec<&str> = {
        let mut seen = Vec::new();
        for r in &state.rows {
            if !seen.contains(&r.op) {
                seen.push(r.op);
            }
        }
        seen
    };

    for (n, op) in ops.iter().enumerate() {
        // a rule between groups, so the eye reads one
        // operation's tools together rather than a column
        if n > 0 {
            lines.push(format!("  {DIM}{}{RESET}", "┄".repeat(TABLE_WIDTH - 2)));
        }
        lines.push(format!(" {BOLD}{op}{RESET}"));

        for (case, tool) in state
            .rows
            .iter()
            .filter(|r| r.op == *op)
            .map(|r| (r.case, r.tool))
            .collect::<Vec<_>>()
        {
            lines.push(line_for(state, op, case, tool));
        }
    }

    lines.push(String::new());
    lines.extend(status(state));

    for line in &lines {
        let _ = writeln!(out, "{line}");
    }
    let _ = out.flush();

    // the width is read on every paint, so a resize between
    // two paints is counted at the new width
    let width = columns();
    state.painted = lines.iter().map(|line| rows(line, width)).sum();
}

/// `text` broken at spaces into lines of at most `width` characters, with a
/// word longer than `width` cut where it reaches it.
fn wrap(text: &str, width: usize) -> Vec<String> {
    let mut lines = Vec::new();
    let mut line = String::new();

    for word in text.split(' ') {
        let chars: Vec<char> = word.chars().collect();
        for piece in chars.chunks(width) {
            let len = line.chars().count();
            if len > 0 && len + 1 + piece.len() > width {
                lines.push(std::mem::take(&mut line));
            }
            if !line.is_empty() {
                line.push(' ');
            }
            line.extend(piece);
        }
    }
    lines.push(line);

    lines
}

/// The screen rows `line` takes once a terminal `width` columns wide wraps it.
fn rows(line: &str, width: usize) -> usize {
    plain(line).chars().count().div_ceil(width).max(1)
}

/// The width of the terminal on stdout, or 80 where it reports none.
fn columns() -> usize {
    let mut size = libc::winsize {
        ws_row: 0,
        ws_col: 0,
        ws_xpixel: 0,
        ws_ypixel: 0,
    };

    // SAFETY: TIOCGWINSZ writes one winsize through the
    //         pointer, which points at a live local
    let rc = unsafe { libc::ioctl(libc::STDOUT_FILENO, libc::TIOCGWINSZ, &mut size) };

    if rc == 0 && size.ws_col > 0 {
        size.ws_col as usize
    } else {
        80
    }
}

/// The line under the board: what is running, how long it has been, and how
/// far through the whole run this is.
//
// the command itself rather than a step name, because what
// is worth watching is which tool is on the clock right now
fn status(state: &State) -> Vec<String> {
    let done = state.rows.iter().map(|r| r.walls.len()).sum::<usize>();
    let want = state.rows.len() * state.repeat;
    let total = state.started.elapsed().as_secs_f64();

    let counter = format!("  {DIM}{done}/{want} runs · {total:.1}s{RESET}");

    let Some(running) = &state.running else {
        return vec![counter];
    };

    let frame = SPINNER[(total / TICK.as_secs_f64()) as usize % SPINNER.len()];
    let held = running.since.elapsed().as_secs_f64();

    let shown = short(&running.line);

    vec![
        format!(
            "  {MAGENTA}{frame}{RESET} {BOLD}{:<14}{RESET}{DIM}{held:>5.1}s{RESET}  {CYAN}{shown}{RESET}",
            running.label,
        ),
        counter,
    ]
}

/// A command as something worth watching go past: no redirects, and every path
/// down to its last segment.
//
// the line michi records is meant to be pasteable, so it
// carries absolute paths and both redirects. that is the
// right thing for the table and the wrong thing for a line
// that changes ten times a second
fn short(line: &str) -> String {
    let body = line
        .split(" > ")
        .next()
        .unwrap_or(line)
        .split(" 2> ")
        .next()
        .unwrap_or(line);

    let words: Vec<String> = body
        .split_whitespace()
        .map(|word| match word.rsplit_once('/') {
            Some((_, last)) if !last.is_empty() => last.to_string(),
            _ => word.to_string(),
        })
        .collect();

    let shown = words.join(" ");
    let width = 76;

    if shown.chars().count() > width {
        format!("{}…", shown.chars().take(width).collect::<String>())
    } else {
        shown
    }
}

/// A line with its colour taken back out, for a run that is not going to a
/// terminal.
//
// stripped after formatting rather than never added:
// padding is applied to the values, so the columns line up
// either way and there is one code path to read
fn plain(line: &str) -> String {
    let mut out = String::with_capacity(line.len());
    let mut chars = line.chars();

    while let Some(c) = chars.next() {
        if c != '\x1b' {
            out.push(c);
            continue;
        }

        // an escape runs to the letter that ends it
        for c in chars.by_ref() {
            if c.is_ascii_alphabetic() {
                break;
            }
        }
    }

    out
}
