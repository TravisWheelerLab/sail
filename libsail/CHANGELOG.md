# Changelog

All notable changes to libsail are recorded here.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
Versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html), with
cargo's reading of it below 1.0: the **minor** is the breaking axis, so 0.2 to
0.3 is a breaking release and 0.2.0 to 0.2.1 is not.

## [Unreleased]

## [0.5.0] - 2026-12-03

`libsail` frames, counts and parses a file on several threads. A `Framed`
builder records each record's name and length in the same pass.
`Framed::block_reader` hands out the records of a plain file a block at a time.
No change breaks the API of 0.4.4. The minor moves to mark the size of the
change.

### Added

- `Framed::builder` returns a `FramedBuilder`, with one method for each thing a
  scan can do beside framing. `threads` sets the thread count, `names` records
  every record's name, and `lengths` records every record's length. `open`
  reads the file and `map` maps it. On any thread count, the builder finds the
  offsets that `Framed::open` finds.
- `index::count_threaded` counts the records of a file on several threads.
- `Fasta::open_threaded`, `Stockholm::open_threaded` and `Hmm::open_threaded`
  read and parse a file on several threads. One thread parses each record, so a
  record much longer than the rest is not shared.
- Each of these takes a thread count, and a count of 0 is an error. `libsail`
  runs scoped `std` threads for the length of the call and gains no dependency.
- `Index::lengths`, `Index::length` and `Index::has_lengths` read the lengths a
  builder recorded. `Index::write` does not save them.
- `seq::len_of` reads a record's length from its raw bytes: the residues of a
  FASTA record, the columns of a Stockholm alignment, and the model length of a
  profile. `stockholm::len_of` is new, beside `fasta::len_of` and
  `p7hmm::leng_of`.
- `Framed::block_reader` returns a `BlockReader` over a range of records. It
  reads a plain file a block at a time, 1 MiB unless `block_size` says
  otherwise, and hands out each record as a `Piece`. A record no longer than a
  block is `Piece::Whole`. A longer one comes as `Piece::Part`s. Over a mapped
  file every record is whole and nothing is copied.
- `Source::slice` and `Source::read_at`, each with a default body.
- `MemSource` is a `Source` that holds a whole file as one `Vec<u8>`.
  `MemSource::range` returns a slice of the `Vec`. It needs no `unsafe` and no
  feature.
- `FramedBuilder::load` reads the file into a `MemSource` and frames it in the
  same pass. Each thread scans the bytes it has just read. `load` builds the
  same index as `open`.

### Changed

- A named index sorts its names the first time `Index::position` or
  `Index::write` needs the order, not when the names are recorded. Sorting
  2.66 M names took 152 ms on one thread. `Index::build_named`,
  `Index::name_with` and `Framed::name_index` return sooner by that much, and
  the first lookup by name pays it.

## [0.4.4] - 2026-11-23

`Framed::open` builds an index from a cold file about twice as fast on storage
that is slow with small reads. The API is unchanged.

### Changed

- `build_index`, and with it `Framed::open`, reads 1 MiB at a time. It used to
  read 64 KiB. `lines::line_index` reads 1 MiB at a time too, and a new
  `index::Reader` starts with a 1 MiB buffer. On a server with ext4 over an
  enterprise NVMe drive, `Framed::open` on a cold 19.5 GB file took 6.5 s,
  down from 12.8 s.

## [0.4.3] - 2026-11-19

Reading FASTA through `index::Reader` and `FastaParser::parse` takes about half
as long as it did. `rewrap`, `StockholmParser::parse` and `HmmParser::parse` are
faster too. The API is unchanged.

### Changed

- `FastaParser::parse` copies a record's residues a line at a time. It used to
  test every byte for whitespace. Reading a 1 GiB FASTA file through
  `index::Reader` and `parse` now takes 0.37 s at 60 residues a line, down from
  0.83 s. With each record on one line it takes 0.26 s, down from 0.59 s.
- `index::Reader` builds its delimiter search once. It used to build one for
  every record. Framing 2.8 million protein records takes 0.18 s, down from
  0.22 s.
- A FASTA `index::Reader` holds one record in its buffer, not two, and no longer
  moves the previous record before each read. After an `advance` that fails,
  `record()` returns an empty record. It used to return the previous record.
- `seq::fasta::rewrap` finds the line breaks in a record with `memchr`. It used
  to test every byte for whitespace. Rewrapping 1 GiB of DNA at 60 columns
  takes 0.28 s, down from 0.34 s. With each record on one line it takes 0.17 s,
  down from 0.36 s.
- `StockholmParser::parse` and `seq::stockholm::name_of` split an alignment into
  lines with `memchr`. Parsing 20,000 alignments in 295 MB takes 0.25 s, down
  from 0.33 s.
- `HmmParser::parse` builds the text of an error only when a score fails to
  parse. It used to build one for every match emission. Parsing 6,000 profiles
  in 184 MB takes 0.53 s, down from 0.68 s.

## [0.4.2] - 2026-10-14

`Framed::name_index`, `Index::build_named` and `Index::name_with` sort names
about three times faster on a file that is not in name order. A named index
takes less memory.

### Changed

- `Framed::name_index`, `Index::build_named` and `Index::name_with` sort a
  file's names about three times faster when the file is not in name order. On
  2.4 million FASTA records, `name_index` took 0.26 s where it took 0.94 s.
- An index in memory spends 8 bytes on each record's name location, where it
  spent 24. `Index::build_named` no longer holds a separate copy of every name
  while it reads. Its peak memory on the same file fell from 274 MB to 150 MB.
- Naming an index, or reading one from its file, refuses more than 2^46 bytes
  (64 TiB) of names. 0.4.1 set no limit.

## [0.4.1] - 2026-10-13

A streaming `Reader` reports the index of the record it holds and can advance
to a numbered one. `Readers` numbers the records of several files as one run.
A caller drawing a sample over a stream no longer writes its own counting and
position loops.

### Added

- `index::Framed<S>`, a file and the offset of every record in it, with no
  parser attached. `open(path, format)` scans, `detect(path)` reads the format
  from the first bytes, `with_index(path, index)` takes it from the index, and
  `map(path, format)` maps the file instead of reading it. `record(n)` hands
  back one record's framed bytes and `name_index` names them, so a caller with
  a parser of its own reads a file the way the disk-backed collections do.
- `index::count(bytes, format)`, the number of records in a stream, by one pass
  over it.
- `Reader::position()` and `Reader::advance_to(n)`. `position()` is the index of
  the record `record()` returns, and `None` before the first `advance`. An
  advance that returns `false` leaves the last record current, so
  `position() + 1` is then the record count. `advance_to(n)` advances until
  record `n` is current, and panics if record `n` is already behind the reader.
  `lines::Rows` gains the same two methods, counting rows.
- `index::Readers`, which reads several files as one run of records with one
  `position()`. Each file gets its own `Reader`, so a file without a final
  newline cannot swallow the first record of the next file as `Read::chain`
  does. `count()` keeps one count per file. Once it has run, `advance_to(n)`
  skips every file that ends before record `n` without opening it.

### Changed

- `Reader::record()` and `Rows::row()` still return the last record after
  `advance` returns `false`. On Stockholm and HMM, `Reader::record()` used to
  return bytes that the final refill had already moved.
- `IndexedFasta`, `IndexedStockholm` and `IndexedHmm` each hold a `Framed<S>`
  and forward `index`, `name_index` and `record` to it, where each used to
  carry its own copy of the source and the index. No signature moved.

## [0.4.0] - 2026-09-16

`permute` and `sample` compute their permutation from a seed instead of storing
one, which drops the `rand` dependency and makes a draw cost the same at any
length. The order records are read in is unchanged, and still the
permutation's. Allocation is the whole of the saving; the reads are as scattered
as they were.

### Added

- `select::Selection`, `m` of `0..n` drawn uniformly at random, ascending, in
  constant memory. Vitter's Method D while the gaps are long and Algorithm A
  once they are short, picking between them on the alpha crossover he reports.
  Reads nothing, so the choice is testable with no file behind it, and a caller
  crossing the gap between two selected records decides for itself whether to
  scan it or seek it.
- `Indexable::sample_in_order(m, seed)`, `m` records drawn uniformly at random
  and yielded in the order the collection holds them. A file-backed collection
  pays `m` ascending reads where `sample` pays `m` scattered ones, which is what
  decides the cost on a file too large to cache. Returns an iterator rather than
  a collection and allocates nothing, so it is additive: `sample` and `permute`
  are unchanged and the two are not interchangeable.
- `collection::Drawn<I>`, what `permute` and `sample` now return. Holds a
  `feisty::Permutation` over `0..len()` and a count of how many of its positions
  to keep. Allocates nothing per record. `permute_with` over 2.4 billion
  records built a 19.6 GB vector of indices before reading anything; `Drawn`
  builds a key.

### Changed

- `Indexable::permute(seed)` and `Indexable::sample(m, seed)` replace
  `permute`, `permute_with`, `sample` and `sample_with`. Both return
  `Drawn<Self>` where the old four returned `View<Self>`, and both take a `u64`
  where the `_with` pair took an `R: Rng`, so a draw reproduces from its
  recorded seed alone rather than from every prior use of a generator.
- A seed is required: the unseeded `permute()` and `sample(n)` are gone. With
  one variant of each combinator there is no `_with` suffix left to
  disambiguate.
- `sample(m, seed)` keeps the first `m` positions of `permute(seed)`, so two
  draws from one collection under one seed nest — the smaller is a subset of the
  larger. Two draws through `rand` were unrelated.
- A draw is now one of the 2^64 permutations a `u64` can key, where shuffling
  through a `ChaCha`-backed generator could reach far more of them. `sail`
  already funnelled `--seed` through `seed_from_u64`, so it never had more than
  2^64 either.

### Removed

- The `rand` dependency, and with it seven crates from every downstream build.
  `feisty` has none of its own. What a seed reproduces is now fixed by feisty
  rather than by `rand`'s version: `DEFAULT_ROUNDS` and the round function for
  `permute` and `sample`, and `splitmix64` for `sample_in_order`, which is the
  generator keying the other two. One seed therefore means one thing across all
  three. Needs feisty 0.1.1, where `splitmix64` became public.

## [0.3.0] - 2026-09-16

Records hold their text as bytes, an index can leave its offsets on disk, and a
hit table can be walked one row at a time.

### Added

- `lines::Rows<R: Read>`, one table row at a time out of a stream and into a
  reused buffer. Frames a file exactly as `line_index` does, which a test
  asserts over every hit-table fixture at five chunk sizes.
- `tbl::fields<const K>(row, want)`, K columns borrowed from a row in one pass,
  stopping at the highest column asked for.
- `Indexable::split_weighted(k, weight)`, `k` parts of near-equal weight beside
  `split`'s `k` parts of near-equal length. Longest-processing-time, and
  deterministic for a given input.
- `seq::p7hmm::leng_of`, a model's `LENG` read off its bytes without parsing it.
- `Index::open`, which reads an index file's header and leaves the offsets and
  names in it, answering `offset(n)` in one `pread` and `name(n)` in two.
- `Index::read`, `Index::write`, and module-level `index::path_for`,
  `index::is_current` and `index::count_in`.
- `StockholmRecord::id_str` and `HmmHeader::name_str`, for a caller that wants
  text and will take the `Result`.
- `StockholmRecord::gr_get(name, feature)`, which reads a `#=GR` annotation
  without building the key it is stored under.

### Changed

- Records hold bytes. `StockholmRecord`'s `gf`, `gs`, `gc`, `gr` and
  `names`, and `HmmHeader`'s `version`, `name`, `acc`, `desc`, `date`, `com`
  and `extra`, are `Vec<u8>` where they were `String`. FASTA already worked this
  way; the other two were stricter than either specification requires.
  A non-UTF-8 byte in an annotation no longer fails the record, which is what
  kept Pfam's SEED alignments from parsing at all. Numbers and enums still read
  as text and fail as the field they are.
- `Index::offset(n)` returns `Result<Option<Offset>>` where it returned
  `Option<&Offset>`, and `Index::offsets()` returns `Option<&[Offset]>`, `Some`
  only where there is a slice to lend.
- `Index::name(n)` returns `Result<Option<Cow<'_, [u8]>>>` and
  `Index::position(name)` returns `Result<Option<usize>>`.
- `StockholmRecord::get`, `id`, `gf_first`, `gf_all`, `ss_cons` and `row` take
  and answer in `&[u8]`.
- `Offset` derives `Copy`.

### Removed

- `Index::load`, `Index::load_from`, `Index::save` and `Index::save_as`,
  replaced by `read`/`open`/`write` plus `index::path_for`. Reading an index no
  longer needs the data file: `read` and `open` take one path, the index, and
  only `write` takes two, because the stamp it records is a fact about the data.
- `Index` no longer derives `Clone` or `PartialEq`. An index may hold an open
  file, and `std::fs::File` implements neither.

## [0.2.0] - 2026-09-16

The hit tables gained per-format row types, and every format gained a way to be
read one record at a time.

### Added

- `format::Format`, `format::detect` and `format::detect_path`.
- `index::Index`, an offset table with an optional name layer that saves and
  loads itself beside the file it describes.
- `index::Reader<R: Read>`, one record's framed bytes at a time.
- `seq::name_of` and the per-format `name_of` scans, `seq::fasta::len_of` and
  `seq::fasta::rewrap`.
- `record(n)` on the indexed collections, for a record's framed bytes.
- Per-format hit-table rows carrying every column: `tbl::blast::BlastRow`,
  `tbl::nail::NailRow`, `tbl::hmmer::HmmerRow` and `HmmerDomRow`, with the
  `tbl::WriteRow` trait and the `*Rows` aliases.

### Changed

- `tbl::Table` and `tbl::IndexedTable` take a `P: Parse` where they took a
  `C: HitColumns`, so `try_get` yields `P::Record`.
- `HitColumns::N_FIELDS` became `N_COLUMNS`.
- `collection::Indexed<I>` became `View<I>` and `IndexedIter` became `Iter`,
  which changes the return type of every combinator.

### Removed

- `tbl::Span`. `Hit`'s `query_span` and `target_span` became four
  `Option<usize>` fields.

## [0.1.0] - 2026-09-07

First release: FASTA, Stockholm, HMMER3 p7hmm and the BLAST, HMMER and nail hit
tables, with the `collection`, `parse` and `source` layers behind them.

[Unreleased]: https://github.com/TravisWheelerLab/sail/compare/libsail-v0.5.0...HEAD
[0.5.0]: https://github.com/TravisWheelerLab/sail/compare/libsail-v0.4.4...libsail-v0.5.0
[0.4.4]: https://github.com/TravisWheelerLab/sail/compare/libsail-v0.4.3...libsail-v0.4.4
[0.4.3]: https://github.com/TravisWheelerLab/sail/compare/libsail-v0.4.2...libsail-v0.4.3
[0.4.2]: https://github.com/TravisWheelerLab/sail/compare/libsail-v0.4.1...libsail-v0.4.2
[0.4.1]: https://github.com/TravisWheelerLab/sail/compare/libsail-v0.4.0...libsail-v0.4.1
[0.4.0]: https://github.com/TravisWheelerLab/sail/compare/libsail-v0.3.0...libsail-v0.4.0
[0.3.0]: https://github.com/TravisWheelerLab/sail/compare/libsail-v0.2.0...libsail-v0.3.0
[0.2.0]: https://github.com/TravisWheelerLab/sail/compare/libsail-v0.1.0...libsail-v0.2.0
[0.1.0]: https://github.com/TravisWheelerLab/sail/releases/tag/libsail-v0.1.0
