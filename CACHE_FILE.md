# Kira Shared Cache File Specification (`kira-organelle.bin`)

## 1. Scope

This document defines the shared, read-only, memory-mappable intermediate file format used by the Kira organelle pipeline.

- Filename: `kira-organelle.bin` or `<PREFIX>.kira-organelle.bin`
- Producer: `kira-organelle` (pipeline orchestrator mode)
- Consumers: downstream Kira tools

Goals:

1. Avoid repeated parsing of `matrix.mtx`, `features.tsv`, `barcodes.tsv`.
2. Provide a single deterministic uncompressed binary optimized for mmap and sequential CSC scans.
3. Keep the format simple for independent reader implementations.

## 2. Compatibility

- Endianness: little-endian for all numeric fields
- Float storage: none in v1 (raw counts only)
- Versioning: `version_major.version_minor`, current format version is **1.1**
- Section alignment: 64 bytes

Readers MUST reject unsupported major versions and any minor version newer
than the one they implement. Minor versions are additive:

| Version | Change |
| --- | --- |
| 1.0 | initial layout; `data_crc64` is 0 and the payload is not checksummed |
| 1.1 | `data_crc64` is mandatory and verified on read (see §4) |

A 1.1 reader accepts 1.0 files as legacy input without payload verification;
writers MUST emit 1.1.

### Atomic writes

Writers MUST produce the file in a temporary sibling in the same directory,
`fsync` it, and atomically `rename` it onto the final name. Consumers of a
shared cache must never observe a partially written file.

## 3. Layout

The file is composed of:

1. Fixed-size header
2. Gene symbol string table
3. Barcode string table
4. CSC arrays:
   - `col_ptr` (`u64[n_cells + 1]`)
   - `row_idx` (`u32[nnz]`)
   - `values_u32` (`u32[nnz]`)

   Canonical CSC invariants (validated by writer and reader):
   - `col_ptr[0] == 0`, `col_ptr` is non-decreasing, `col_ptr[n_cells] == nnz`
   - `row_idx` is strictly increasing inside each column (no duplicates)
   - every `row_idx < n_genes`
   - every `values_u32 >= 1`: explicit zeros are forbidden, so `nnz` per
     column equals the number of detected genes in that cell
5. Optional blocks (reserved, zero in v1)

All header offsets are absolute from file start.

The section placement is normative. Each section starts at the end of the
previous section rounded up to the next multiple of 64 bytes, in the order
listed above, starting from `header_size`; `file_bytes` equals the end of
`values_u32`. Padding bytes are zero. Readers MUST recompute this layout from
`n_cells`, `nnz`, `genes_table_bytes` and `barcodes_table_bytes` and reject a
file whose header offsets differ (overlapping, reordered or gapped sections).

A zero-length section (for example `row_idx` and `values_u32` when
`nnz == 0`) is still assigned an aligned offset, which may coincide with
`file_bytes`; readers MUST accept it.

## 4. Header (v1, 256 bytes)

Conceptual C layout:

```c
struct OrganelleHeaderV1 {
  u8  magic[4];          // "KORG"
  u16 version_major;     // 1
  u16 version_minor;     // 1 (0 = legacy, no payload checksum)
  u32 endian_tag;        // 0x12345678 (LE)
  u32 header_size;       // 256

  u64 n_genes;
  u64 n_cells;
  u64 nnz;

  u64 genes_table_offset;
  u64 genes_table_bytes;
  u64 barcodes_table_offset;
  u64 barcodes_table_bytes;

  u64 col_ptr_offset;
  u64 row_idx_offset;
  u64 values_u32_offset;

  u64 n_blocks;          // 0 in v1
  u64 blocks_offset;     // 0 in v1

  u64 file_bytes;
  u64 header_crc64;      // CRC-64/ECMA-182 of the 256-byte header with this field zeroed
  u64 data_crc64;        // CRC-64/ECMA-182 of bytes [header_size, file_bytes) incl. padding

  u8  reserved[256 - ...]; // zero
};
```

### Checksums

Both checksums use CRC-64/ECMA-182: polynomial `0x42F0E1EBA9EA3693`, initial
value 0, no input/output reflection, no final XOR; the check value of the
ASCII string `123456789` is `0x6C40DF5F0B497347`.

- `header_crc64` covers the 256-byte header with bytes `[120, 128)` set to
  zero. It is computed after `data_crc64` has been filled in.
- `data_crc64` covers every byte from `header_size` to `file_bytes`, i.e. all
  sections in canonical order together with their zero padding. Readers of
  format 1.1 MUST verify it before trusting any section; a mismatch indicates a
  torn write or on-disk corruption and the file MUST be rejected.
