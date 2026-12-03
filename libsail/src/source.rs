//! Where an indexed collection's bytes come from.
//!
//! [`FileSource`] reads each range when asked; `MmapSource`, with the `mmap`
//! feature, has the file mapped and hands back a slice of it; [`MemSource`]
//! holds the whole file in memory and hands back a slice of that. Which one a
//! collection holds is a type parameter, so a caller picks the trade and pays
//! for nothing else.

use std::borrow::Cow;
use std::fs::File;
use std::io;
use std::path::Path;

/// Bytes addressable at an offset, without a cursor.
pub trait Source {
    /// The `len` bytes at `start`.
    //
    // **note: `&self`, not `&mut self`. Indexable::get takes
    //         &self, so a Read or Seek bound would put a
    //         RefCell or a Mutex behind every disk-backed
    //         collection -- the whole reason pread.rs
    //         exists. see src/pread.rs
    //
    // Cow, not a caller-supplied buffer: a mapped source
    // borrows and copies nothing, which is most of what it
    // is for. filling &mut [u8] would throw that away
    fn range(&self, start: u64, len: usize) -> io::Result<Cow<'_, [u8]>>;

    /// The `len` bytes at `start` as a slice, for a source that holds its
    /// bytes in memory. `None` for one that has to read them.
    fn slice(&self, start: u64, len: usize) -> Option<&[u8]> {
        let _ = (start, len);

        None
    }

    /// Fill `buf` with the bytes at `start`.
    fn read_at(&self, start: u64, buf: &mut [u8]) -> io::Result<()> {
        let bytes = self.range(start, buf.len())?;
        if bytes.len() < buf.len() {
            return Err(short());
        }
        buf.copy_from_slice(&bytes);

        Ok(())
    }
}

// ---

/// A file each range is read from when asked. Costs a syscall and an allocation
/// per range, and keeps only the handle resident.
pub struct FileSource {
    file: File,
}

impl FileSource {
    pub fn open(path: impl AsRef<Path>) -> io::Result<Self> {
        Ok(FileSource {
            file: File::open(path)?,
        })
    }

    /// The handle, so a collection can index before asking for a range.
    pub fn file(&self) -> &File {
        &self.file
    }
}

impl Source for FileSource {
    fn range(&self, start: u64, len: usize) -> io::Result<Cow<'_, [u8]>> {
        let mut buf = vec![0u8; len];
        crate::pread::read_exact_at(&self.file, &mut buf, start)?;

        Ok(Cow::Owned(buf))
    }

    fn read_at(&self, start: u64, buf: &mut [u8]) -> io::Result<()> {
        crate::pread::read_exact_at(&self.file, buf, start)
    }
}

// ---

/// A file mapped into memory, so a range is a slice of it. About 1.66x faster
/// per range than [`FileSource`], at the cost of resident pages.
///
/// # Safety
///
/// Constructing one is unsafe; see [`open`](Self::open).
#[cfg(feature = "mmap")]
pub struct MmapSource {
    // the resident cost is page granularity and not bytes: a
    // 400 byte record costs a whole page, so 100,000 records
    // drawn at random over a 1 GiB file leave ~78% of it
    // resident. those pages are clean and reclaimable, and a
    // FileSource puts the same file in the page cache
    // without being billed for it -- the process is billed
    // here. measured by benchmarks/bin/mmap.rs
    map: memmap2::Mmap,
}

#[cfg(feature = "mmap")]
impl MmapSource {
    /// Map the file at `path`.
    ///
    /// # Safety
    ///
    /// The file must not be modified or truncated by anything, this process
    /// included, while the source is alive. A truncation under an open map
    /// raises `SIGBUS`, which aborts the process rather than returning an
    /// [`Error`](crate::Error) a caller could handle.
    pub unsafe fn open(path: impl AsRef<Path>) -> io::Result<Self> {
        let file = File::open(path)?;

        // SAFETY: nothing may modify or truncate the file
        //         while the map is alive. that is this
        //         function's own unsafe contract, which is
        //         the only place a caller can honour it
        let map = unsafe { memmap2::Mmap::map(&file)? };

        Ok(MmapSource { map })
    }

    /// The mapped bytes, so a collection can index before asking for a range.
    pub fn bytes(&self) -> &[u8] {
        &self.map
    }
}

#[cfg(feature = "mmap")]
impl Source for MmapSource {
    fn range(&self, start: u64, len: usize) -> io::Result<Cow<'_, [u8]>> {
        // a checked slice, so a map shorter than its offsets
        // fails the way a short file does rather than
        // panicking. only a truncation *after* mapping is
        // the SIGBUS that open's contract covers
        slice_of(&self.map, start, len)
            .map(Cow::Borrowed)
            .ok_or_else(short)
    }

    fn slice(&self, start: u64, len: usize) -> Option<&[u8]> {
        slice_of(&self.map, start, len)
    }
}

// ---

/// A whole file read into memory, so a range is a slice of it. Holds memory
/// equal to the file's size, which the kernel cannot reclaim.
pub struct MemSource {
    bytes: Vec<u8>,
}

impl MemSource {
    pub(crate) fn new(bytes: Vec<u8>) -> Self {
        MemSource { bytes }
    }

    /// The file's bytes.
    pub fn bytes(&self) -> &[u8] {
        &self.bytes
    }
}

impl Source for MemSource {
    fn range(&self, start: u64, len: usize) -> io::Result<Cow<'_, [u8]>> {
        slice_of(&self.bytes, start, len)
            .map(Cow::Borrowed)
            .ok_or_else(short)
    }

    fn slice(&self, start: u64, len: usize) -> Option<&[u8]> {
        slice_of(&self.bytes, start, len)
    }
}

/// The `len` bytes of `bytes` at `start`, or `None` past the end.
fn slice_of(bytes: &[u8], start: u64, len: usize) -> Option<&[u8]> {
    let start = usize::try_from(start).ok()?;

    bytes.get(start..start.checked_add(len)?)
}

/// The error a range past the end reports.
fn short() -> io::Error {
    // std's own wording for a read_exact that ran out, which
    // pread.rs's Windows arm reproduces too: tests match on
    // the string, and a source failing differently would
    // read as a different bug
    io::Error::new(io::ErrorKind::UnexpectedEof, "failed to fill whole buffer")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A source whose `range` returns one byte fewer than asked.
    struct ShortSource;

    impl Source for ShortSource {
        fn range(&self, _: u64, len: usize) -> io::Result<Cow<'_, [u8]>> {
            Ok(Cow::Owned(vec![0; len.saturating_sub(1)]))
        }
    }

    #[test]
    fn read_at_over_a_range_that_returns_short_is_an_unexpected_eof() {
        let mut buf = [0u8; 4];
        let err = ShortSource.read_at(0, &mut buf).unwrap_err();

        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
    }
}
