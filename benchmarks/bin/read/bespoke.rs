//! A parallel reader for uncompressed FASTA files.
//!
//! The file is cut into chunks of a fixed number of bytes, wherever the
//! cuts fall. A first pass over the chunks finds the records and counts
//! their sequence bytes, which gives the place of every chunk in the
//! text. A second pass copies the sequence bytes there. Both passes run
//! one task per chunk, so a record of any length is read in parallel.
//! The result is the same as needletail's.

use crate::{Result, SENTINEL as SENTINEL_CHARACTER, SequenceFileData};
use memchr::{memchr, memchr_iter};
use rayon::prelude::*;
use std::os::unix::fs::FileExt;
use std::{fs::File, io, mem, path::Path};

/// The bytes of the file one task reads.
pub(crate) const CHUNK_LEN: usize = 1 << 20;

/// The error for a file the reader does not take.
const DECLINED: &str = "the bespoke reader declined the file";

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
    /// The bytes that the text would take of the rest of a line that starts
    /// in an earlier chunk.
    head: usize,

    /// The sequence bytes on the lines that start in the chunk before
    /// its first record, which belong to the last record before it.
    carry: usize,

    records: Vec<Record>,

    /// Whether the chunk ends inside a header line, or `None` if no line
    /// starts in it.
    ends_in_header: Option<bool>,
}

/// Where the second pass writes a chunk.
struct ChunkPlan {
    /// The offset in the text of the chunk's first byte there.
    text_start: usize,

    /// Whether the chunk starts inside a header line.
    in_header: bool,
}

/// Read the sequences in the uncompressed FASTA file at `path`, joined by
/// `delimiter`, with one task per `chunk_len` bytes of the file.
///
/// # Errors
///
/// Fails for a compressed file, a FASTQ file, an input that is not a
/// regular file, or a file needletail would reject.
pub(crate) fn read_fasta(path: &Path, delimiter: u8, chunk_len: usize) -> Result<SequenceFileData> {
    let file = File::open(path)?;
    let metadata = file.metadata()?;
    let file_len = metadata.len();
    if !metadata.is_file() || file_len < 2 {
        return Err(DECLINED.into());
    }
    // no compressed format starts with this byte
    let mut first = [0u8];
    file.read_exact_at(&mut first, 0)?;
    if first[0] != b'>' {
        return Err(DECLINED.into());
    }

    // fill `buf` with the chunk of the file at `start` and
    // the byte before it, if there is one. returns whether
    // the chunk starts a line and the offset of the chunk
    // in `buf`
    let read_chunk = |start: u64, buf: &mut Vec<u8>| -> io::Result<(bool, usize)> {
        let before = usize::from(start > 0);
        let len = (file_len - start).min(chunk_len as u64) as usize;
        buf.resize(before + len, 0);
        file.read_exact_at(buf, start - before as u64)?;
        Ok((before == 0 || buf[0] == b'\n', before))
    };

    // the number of bytes of `bytes` that go into the text.
    // `any_cr` is whether the chunk has a carriage return
    // at all
    let text_len_of = |bytes: &[u8], any_cr: bool| {
        if any_cr {
            bytes.len() - memchr_iter(b'\r', bytes).count()
        } else {
            bytes.len()
        }
    };

    // the error for a file that the second pass finds
    // different from what the first pass found
    let changed = || io::Error::other("the input changed while it was read");

    // both passes walk the lines of a chunk the same way.
    // a line that starts with `>` starts a record and any
    // other line is sequence, as needletail has it. so a
    // `>` elsewhere in a line is sequence. a chunk
    // that does not start a line begins with the rest of a
    // line from an earlier chunk. only the chunks before
    // tell whether that line is sequence or header
    let chunk_starts: Vec<u64> = (0..file_len).step_by(chunk_len).collect();
    let scans = chunk_starts
        .par_iter()
        .map_init(Vec::new, |buf, &start| {
            let (at_line_start, chunk) = read_chunk(start, buf)?;
            let buf = &buf[chunk..];

            let any_cr = memchr(b'\r', buf).is_some();
            let mut head = 0;
            let mut carry = 0;
            let mut records: Vec<Record> = vec![];
            let mut ends_in_header = None;
            let mut pos = 0;
            if !at_line_start {
                let newline = memchr(b'\n', buf);
                head = text_len_of(&buf[..newline.unwrap_or(buf.len())], any_cr);
                pos = newline.map_or(buf.len(), |newline| newline + 1);
            }
            while pos < buf.len() {
                let newline = memchr(b'\n', &buf[pos..]).map(|i| pos + i);
                if buf[pos] == b'>' {
                    let chunk_end = start + buf.len() as u64;
                    let rest;
                    let (id, header_end) = match newline {
                        Some(end) => (&buf[pos + 1..end], start + end as u64),
                        None => {
                            // the header up to its newline or the
                            // end of the file
                            let mut tail = vec![];
                            let mut block = [0u8; 4096];
                            let mut offset = chunk_end;
                            while offset < file_len {
                                let block = &mut block[..(file_len - offset).min(4096) as usize];
                                file.read_exact_at(block, offset)?;
                                if let Some(newline) = memchr(b'\n', block) {
                                    tail.extend_from_slice(&block[..newline]);
                                    break;
                                }
                                tail.extend_from_slice(block);
                                offset += block.len() as u64;
                            }
                            let header_end = chunk_end + tail.len() as u64;
                            rest = [&buf[pos + 1..], &tail].concat();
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
                    ends_in_header = Some(newline.is_none());
                } else {
                    let bytes = &buf[pos..newline.unwrap_or(buf.len())];
                    match records.last_mut() {
                        Some(record) => record.len += text_len_of(bytes, any_cr),
                        None => carry += text_len_of(bytes, any_cr),
                    }
                    ends_in_header = Some(false);
                }
                pos = newline.map_or(buf.len(), |newline| newline + 1);
            }
            Ok(ChunkScan {
                head,
                carry,
                records,
                ends_in_header,
            })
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
        return Err(DECLINED.into());
    }

    // The allocator gets a zeroed text of more than a few megabytes from
    // the system as fresh pages and does not write to them (glibc does
    // this; other allocators were not checked). The tasks below are then
    // the first to touch the pages, and the system places each page on
    // the memory node of the thread that touches it.
    let mut seq = vec![0u8; text_len + 1];
    if std::env::var_os("READ_HUGE_PAGES").is_some() {
        // madvise takes a page-aligned start, and the
        // allocator only promises the alignment of a u8
        const PAGE: usize = 4096;
        let start = (seq.as_ptr() as usize).next_multiple_of(PAGE);
        let end = (seq.as_ptr() as usize + text_len + 1) & !(PAGE - 1);
        if end > start {
            // SAFETY: the range lies inside the allocation, and
            //         MADV_HUGEPAGE changes how its pages are
            //         backed, not what they hold
            let rc = unsafe {
                libc::madvise(start as *mut libc::c_void, end - start, libc::MADV_HUGEPAGE)
            };
            assert_eq!(rc, 0, "madvise: {}", io::Error::last_os_error());
        }
    }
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
        |buf, ((&start, plan), mut out)| {
            let (at_line_start, chunk) = read_chunk(start, buf)?;
            let buf = &buf[chunk..];

            let any_cr = memchr(b'\r', buf).is_some();

            // copy `bytes` without its carriage returns to the
            // front of `out`, and cut that front off `out`
            let mut put = |bytes: &[u8], any_cr: bool| -> io::Result<()> {
                let len = text_len_of(bytes, any_cr);
                let (front, rest) = mem::take(&mut out)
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
                out = rest;
                Ok(())
            };

            let mut pos = 0;
            if !at_line_start {
                let newline = memchr(b'\n', buf);
                if !plan.in_header {
                    put(&buf[..newline.unwrap_or(buf.len())], any_cr)?;
                }
                pos = newline.map_or(buf.len(), |newline| newline + 1);
            }
            while pos < buf.len() {
                let newline = memchr(b'\n', &buf[pos..]).map(|i| pos + i);
                if buf[pos] != b'>' {
                    put(&buf[pos..newline.unwrap_or(buf.len())], any_cr)?;
                } else if pos != 0 || start != 0 {
                    // the delimiter goes before every record but the first
                    put(&[delimiter], false)?;
                }
                pos = newline.map_or(buf.len(), |newline| newline + 1);
            }
            if out.is_empty() {
                Ok(())
            } else {
                Err(changed())
            }
        },
    )?;

    Ok(SequenceFileData {
        seq,
        start_positions,
        sequence_names,
    })
}
