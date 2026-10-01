# Changelog

All notable changes to this crate are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); the crate follows
semantic versioning. On-disk format versions are tracked separately in
`CACHE_FILE.md`.

## [Unreleased]

Nothing yet.

## [0.3.0] - 2026-10-01

Breaking release: both on-disk formats and the public API changed. Existing
`kira-organelle.bin` files (formats 1.0 and 1.1) and `expr.bin` files
(version 1) remain readable, but should be regenerated to gain checksums,
metadata and statistics.

Migration from 0.2.x: replace field access on `SharedCacheMmap` /
`ExprBinMmap` with the accessor methods, call `.to_vec()` where owned
`Vec<String>` name lists are needed, and add `..Default::default()` to
`SharedCacheWriteInput` literals.

### Added

- `kira-organelle.bin` format 1.1: mandatory payload checksum `data_crc64`
  (CRC-64/ECMA-182 over everything after the header).
- `kira-organelle.bin` format 1.2: optional block table with
  `FeatureIds` (unique stable IDs), `FeatureTypes` (10x feature type),
  `Provenance` (producer, sample, species, genome build, chemistry,
  raw/filtered state, source file hashes), always-written and verified
  `CellLibsize` / `GeneTotals` / `GeneNCells` statistics, and named `Layer`
  blocks (`u32` or `f32`, parallel to `row_idx`, e.g. `spliced`,
  `unspliced`, `ambient_corrected`).
- `expr.bin` version 2: transform descriptor (kind, log base, scale factor,
  pseudocount), optional gene and sample name tables, header and payload
  checksums, finite-value guarantee; `ExprBinWriteInput`,
  `write_expr_bin_with_metadata`, `ExprTransform` presets.
- Atomic writes for both formats (temporary sibling + fsync + rename).
- `read_shared_cache_header` / `SharedCacheHeader`: header-only access;
  `validate_dimensions` now uses it.
- `SharedCacheOpenOptions` / `mmap_shared_cache_with`: access-pattern hint
  and validation depth (`STRICT`, `TRUSTED`).
- `StringTableView`: zero-copy, validated string tables.
- `Crc64Ecma` streaming hasher (slicing-by-8).
- Golden-byte determinism tests, Miri-run unit tests for the unsafe
  helpers, fuzz targets, CI workflow, this changelog.

### Changed

- Minor format versions are additive: readers accept any `1.x` file and
  skip unknown block kinds (`unknown_block_kinds()`).
- Canonical section layout is enforced on read; overlapping, reordered or
  gapped sections are rejected.
- Explicit zeros in `values_u32` and duplicate barcodes are rejected on
  write and read.
- Empty matrices (`nnz == 0`, `n_cells == 0`) round-trip.
- `u64` header fields are converted to `usize` with overflow checks.
- README examples are compiled as doctests; every public item is documented.
- Cargo categories corrected (library, not a CLI).

### Removed / breaking

- `SharedCacheMmap` and `ExprBinMmap` fields are private; use the accessor
  methods (`n_genes()`, `genes()`, `values()`, ...).
- `genes()`, `barcodes()`, `feature_ids()`, `feature_types()`,
  `gene_names()`, `sample_names()` return `StringTableView` instead of
  `&[String]` (`.to_vec()` for owned strings).
- `SharedCacheWriteInput` gained optional fields; construct it with
  `..Default::default()`.

## [0.2.1] - 2025

- Fewer comments in code; no functional change.

## [0.2.0] - 2025

- Public API consolidation and README.

## [0.1.x] - 2025

- Initial release: `kira-organelle.bin` (CSC, header CRC) and `expr.bin`
  (dense `f32`) readers and writers.
