//! A parallel reader for uncompressed FASTA files.
//!
//! The file is cut into chunks of a fixed number of bytes, wherever the
//! cuts fall. A first pass over the chunks finds the records and counts
//! their sequence bytes, which gives the place of every chunk in the
//! text. A second pass copies the sequence bytes there. Both passes run
//! one task per chunk, so a record of any length is read in parallel.

use crate::{SENTINEL as SENTINEL_CHARACTER, SequenceFileData};
use memchr::{memchr, memchr_iter};
use rayon::prelude::*;
use std::os::unix::fs::FileExt;
use std::{fs::File, io, mem, path::Path};

/// The bytes of the file one task reads.
pub(crate) const CHUNK_LEN: usize = 1 << 20;

/// A part of a chunk.
enum Piece<'a> {
    /// The rest of a line that starts in an earlier chunk, without its
    /// newline: sequence or header, which only the chunks before tell.
    Head(&'a [u8]),

    /// A sequence line, or as much of it as is in the chunk, without its
    /// newline.
    Sequence(&'a [u8]),

    /// A header line, which starts at `start` in the chunk and whose
    /// newline is at `end` if that is in the chunk.
    Header { start: usize, end: Option<usize> },
}

/// Visit the pieces of the chunk `buf` in order. `at_line_start` is
/// whether the chunk starts a line. Returns whether the chunk ends inside
/// a header line, or `None` if no line starts in it.
//
// A line that starts with `>` starts a record and any other line is
// sequence, as needletail has it, so a `>` elsewhere is sequence.
fn walk<'a>(
    buf: &'a [u8],
    at_line_start: bool,
    mut visit: impl FnMut(Piece<'a>) -> io::Result<()>,
) -> io::Result<Option<bool>> {
    let mut pos = 0;
    if !at_line_start {
        let newline = memchr(b'\n', buf);
        visit(Piece::Head(&buf[..newline.unwrap_or(buf.len())]))?;
        match newline {
            Some(newline) => pos = newline + 1,
            None => return Ok(None),
        }
    }
    let mut ends_in_header = None;
    while pos < buf.len() {
        let newline = memchr(b'\n', &buf[pos..]).map(|i| pos + i);
        if buf[pos] == b'>' {
            visit(Piece::Header {
                start: pos,
                end: newline,
            })?;
            ends_in_header = Some(newline.is_none());
        } else {
            visit(Piece::Sequence(&buf[pos..newline.unwrap_or(buf.len())]))?;
            ends_in_header = Some(false);
        }
        pos = newline.map_or(buf.len(), |newline| newline + 1);
    }
    Ok(ends_in_header)
}

/// A record whose header starts in a chunk.
struct Record {
    /// The first word of the header, if it has one.
    name: Option<String>,

    /// The sequence bytes of the record in the chunk.
    len: usize,

    /// The offset in the file of the newline that ends the header, or the
    /// length of the file if there is none.
    header_end: u64,
}

/// What the first pass finds in a chunk.
struct ChunkScan {
    /// The bytes of the chunk's `Piece::Head` that the text would take.
    head: usize,

    /// The sequence bytes on the lines that start in the chunk before
    /// its first record, which belong to the last record before it.
    carry: usize,

    records: Vec<Record>,

    /// The result of `walk`.
    ends_in_header: Option<bool>,
}

/// Where the second pass writes a chunk.
struct ChunkPlan {
    /// The offset in the text of the chunk's first byte there.
    text_start: usize,

    /// Whether the chunk starts inside a header line.
    in_header: bool,
}

/// Fill `buf` with the chunk of `file` at `start` and the byte before it,
/// if there is one. Returns whether the chunk starts a line and the
/// offset of the chunk in `buf`.
fn read_chunk(
    file: &File,
    file_len: u64,
    chunk_len: usize,
    start: u64,
    buf: &mut Vec<u8>,
) -> io::Result<(bool, usize)> {
    let before = usize::from(start > 0);
    let len = (file_len - start).min(chunk_len as u64) as usize;
    buf.resize(before + len, 0);
    read_exact_at(file, buf, start - before as u64)?;
    Ok((before == 0 || buf[0] == b'\n', before))
}

/// The bytes of a header from `offset` in `file` up to its newline or the
/// end of the file.
fn read_header_rest(file: &File, file_len: u64, mut offset: u64) -> io::Result<Vec<u8>> {
    let mut rest = vec![];
    let mut block = [0u8; 4096];
    while offset < file_len {
        let block = &mut block[..(file_len - offset).min(4096) as usize];
        read_exact_at(file, block, offset)?;
        if let Some(newline) = memchr(b'\n', block) {
            rest.extend_from_slice(&block[..newline]);
            break;
        }
        rest.extend_from_slice(block);
        offset += block.len() as u64;
    }
    Ok(rest)
}

/// The number of bytes of `bytes` that go into the text. `any_cr` is
/// whether the chunk has a carriage return at all.
fn text_len(bytes: &[u8], any_cr: bool) -> usize {
    if any_cr {
        bytes.len() - memchr_iter(b'\r', bytes).count()
    } else {
        bytes.len()
    }
}

/// The first pass over the chunk `buf`, which is at `start` in `file`.
fn scan_chunk(
    file: &File,
    file_len: u64,
    start: u64,
    buf: &[u8],
    at_line_start: bool,
) -> io::Result<ChunkScan> {
    let any_cr = memchr(b'\r', buf).is_some();
    let mut head = 0;
    let mut carry = 0;
    let mut records: Vec<Record> = vec![];
    let ends_in_header = walk(buf, at_line_start, |piece| {
        match piece {
            Piece::Head(bytes) => head = text_len(bytes, any_cr),
            Piece::Sequence(bytes) => match records.last_mut() {
                Some(record) => record.len += text_len(bytes, any_cr),
                None => carry += text_len(bytes, any_cr),
            },
            Piece::Header { start: at, end } => {
                let chunk_end = start + buf.len() as u64;
                let rest;
                let (id, header_end) = match end {
                    Some(end) => (&buf[at + 1..end], start + end as u64),
                    None => {
                        let tail = read_header_rest(file, file_len, chunk_end)?;
                        let header_end = chunk_end + tail.len() as u64;
                        rest = [&buf[at + 1..], &tail].concat();
                        (rest.as_slice(), header_end)
                    }
                };
                // needletail takes one carriage return off the header,
                // and the name is the ID up to its first whitespace
                let id = id.strip_suffix(b"\r").unwrap_or(id);
                let name = String::from_utf8_lossy(id)
                    .split_whitespace()
                    .next()
                    .map(|v| v.to_string());
                records.push(Record {
                    name,
                    len: 0,
                    header_end,
                });
            }
        }
        Ok(())
    })?;
    Ok(ChunkScan {
        head,
        carry,
        records,
        ends_in_header,
    })
}

/// Copy `bytes` without its carriage returns to the front of `out`, and
/// cut that front off `out`.
fn put(out: &mut &mut [u8], bytes: &[u8], any_cr: bool) -> io::Result<()> {
    let len = text_len(bytes, any_cr);
    let (front, rest) = mem::take(out)
        .split_at_mut_checked(len)
        .ok_or_else(changed)?;
    if len == bytes.len() {
        front.copy_from_slice(bytes);
    } else {
        let kept = bytes.iter().filter(|&&b| b != b'\r');
        for (to, &b) in front.iter_mut().zip(kept) {
            *to = b;
        }
    }
    *out = rest;
    Ok(())
}

/// The error for a file that the second pass finds different from what
/// the first pass found.
fn changed() -> io::Error {
    io::Error::other("the input changed while it was read")
}

/// The second pass over the chunk `buf`, which is at `start` in the file:
/// write its sequence bytes and delimiters to `out`, which they fill.
fn copy_chunk(
    start: u64,
    buf: &[u8],
    at_line_start: bool,
    plan: &ChunkPlan,
    delimiter: u8,
    mut out: &mut [u8],
) -> io::Result<()> {
    let any_cr = memchr(b'\r', buf).is_some();
    walk(buf, at_line_start, |piece| match piece {
        Piece::Head(_) if plan.in_header => Ok(()),
        Piece::Head(bytes) | Piece::Sequence(bytes) => put(&mut out, bytes, any_cr),
        // the delimiter goes before every record but the first
        Piece::Header { start: 0, .. } if start == 0 => Ok(()),
        Piece::Header { .. } => put(&mut out, &[delimiter], false),
    })?;
    if out.is_empty() {
        Ok(())
    } else {
        Err(changed())
    }
}

/// Read the sequences in the uncompressed FASTA file at `path`, joined by
/// `delimiter`, with one task per `chunk_len` bytes of the file.
///
/// Returns `None` for anything else: a compressed file, a FASTQ file, an
/// input that is not a regular file, or a file needletail would reject.
/// The caller then reads the file with needletail, which is where the
/// errors come from. The result is the same as needletail's.
pub(crate) fn read_fasta(
    path: &Path,
    delimiter: u8,
    chunk_len: usize,
) -> io::Result<Option<SequenceFileData>> {
    let file = File::open(path)?;
    let metadata = file.metadata()?;
    let file_len = metadata.len();
    if !metadata.is_file() || file_len < 2 {
        return Ok(None);
    }
    // no compressed format starts with this byte
    let mut first = [0u8];
    read_exact_at(&file, &mut first, 0)?;
    if first[0] != b'>' {
        return Ok(None);
    }

    let chunk_starts: Vec<u64> = (0..file_len).step_by(chunk_len).collect();
    let scans = chunk_starts
        .par_iter()
        .map_init(Vec::new, |buf, &start| {
            let (at_line_start, chunk) = read_chunk(&file, file_len, chunk_len, start, buf)?;
            scan_chunk(&file, file_len, start, &buf[chunk..], at_line_start)
        })
        .collect::<io::Result<Vec<_>>>()?;

    // place the records and the chunks in the text
    let mut plans = Vec::with_capacity(scans.len());
    let mut start_positions = vec![];
    let mut sequence_names: Vec<String> = vec![];
    let mut text_len = 0;
    let mut in_header = false;
    let mut last_header_end = file_len;
    for scan in scans {
        plans.push(ChunkPlan {
            text_start: text_len,
            in_header,
        });
        text_len += scan.carry + if in_header { 0 } else { scan.head };
        for record in scan.records {
            if !sequence_names.is_empty() {
                text_len += 1;
            }
            start_positions.push(text_len);
            // the serial reader's name for a record without one
            let name = record
                .name
                .unwrap_or_else(|| (sequence_names.len() + 2).to_string());
            sequence_names.push(name);
            text_len += record.len;
            last_header_end = record.header_end;
        }
        in_header = scan.ends_in_header.unwrap_or(in_header);
    }
    // needletail rejects a last record with nothing after its header
    if last_header_end + 1 >= file_len {
        return Ok(None);
    }

    // The allocator gets a zeroed text of more than a few megabytes from
    // the system as fresh pages and does not write to them (glibc does
    // this; other allocators were not checked). The tasks below are then
    // the first to touch the pages, and the system places each page on
    // the memory node of the thread that touches it.
    let mut seq = crate::zeroed(text_len + 1);
    seq[text_len] = SENTINEL_CHARACTER;
    let mut outs = Vec::with_capacity(plans.len());
    let mut rest = &mut seq[..text_len];
    for pair in plans.windows(2) {
        let (out, after) = rest.split_at_mut(pair[1].text_start - pair[0].text_start);
        outs.push(out);
        rest = after;
    }
    outs.push(rest);
    (chunk_starts.par_iter().zip(&plans).zip(outs)).try_for_each_init(
        Vec::new,
        |buf, ((&start, plan), out)| {
            let (at_line_start, chunk) = read_chunk(&file, file_len, chunk_len, start, buf)?;
            copy_chunk(start, &buf[chunk..], at_line_start, plan, delimiter, out)
        },
    )?;

    Ok(Some(SequenceFileData {
        seq,
        start_positions,
        sequence_names,
    }))
}

fn read_exact_at(file: &File, buf: &mut [u8], offset: u64) -> io::Result<()> {
    file.read_exact_at(buf, offset)
}
