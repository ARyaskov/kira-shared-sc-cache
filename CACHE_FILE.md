# Kira Shared Cache File Specification (`kira-organelle.bin`, `expr.bin`)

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
- Versioning: `version_major.version_minor`, current format version is **1.2**
- Section alignment: 64 bytes

Readers MUST reject an unsupported major version. Minor versions are
additive: a newer minor only adds optional block kinds, so a reader MUST
accept any minor version of a major it implements and skip block kinds it
does not know (reporting them to the caller). Semantic changes to existing
sections require a new major version.

| Version | Change |
| --- | --- |
| 1.0 | initial layout; `data_crc64` is 0 and the payload is not checksummed |
| 1.1 | `data_crc64` is mandatory and verified on read (see §4) |
| 1.2 | optional block table after `values_u32` (see §5) |

A 1.2 reader accepts 1.0 files as legacy input without payload verification,
1.1 files without blocks, and 1.x files with unknown blocks skipped; writers
MUST emit the newest minor they implement.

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

   String table invariants:
   - barcodes MUST be unique (they are the per-cell join key)
   - gene names are display names and MAY repeat (10x references contain
     duplicated symbols); use the `FeatureIds` block for unique keys
5. Block table and block payloads (format 1.2+, may be absent; see §5)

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

## 3a. String tables

Gene names, barcodes and several blocks use one encoding:

```c
struct StringTable {
  u32 count;
  u32 offsets[count + 1];   // byte offsets into blob; offsets[0] == 0,
                            // non-decreasing, offsets[count] == blob length
  u8  blob[];               // concatenated UTF-8, no separators, no NULs required
};
```

Entry `i` is `blob[offsets[i] .. offsets[i + 1]]`; empty strings are legal.
The whole blob MUST be valid UTF-8 and every offset MUST fall on a character
boundary, so a reader can serve entries without copying. `table_bytes` in
the header (or `bytes` in a block entry) is exactly `4 + 4 * (count + 1) +
blob length`.

## 4. Header (v1, 256 bytes)

Conceptual C layout:

```c
struct OrganelleHeaderV1 {
  u8  magic[4];          // "KORG"
  u16 version_major;     // 1
  u16 version_minor;     // 2 (0 = legacy, no payload checksum)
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

  u64 n_blocks;          // number of block table entries (0 = no table)
  u64 blocks_offset;     // absolute offset of the block table, 0 iff n_blocks == 0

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

## 5. Optional blocks (format 1.2+)

Blocks carry metadata that the base layout cannot express. They are optional
for producers; a reader MUST treat an absent block as "not recorded", never as
a default value.

### 5.1 Block table

When `n_blocks > 0`, `blocks_offset` is the end of `values_u32` rounded up to
64 bytes and the table holds `n_blocks` entries of 64 bytes each:

```c
struct BlockEntry {
  u32 kind;        // BlockKind, see 5.2
  u32 flags;       // kind-specific, 0 unless stated otherwise
  u64 offset;      // absolute payload offset, 64-byte aligned
  u64 bytes;       // payload length
  u8  name[32];    // UTF-8, NUL padded; empty unless the kind is named
  u64 reserved;    // 0
};
```

Payloads follow the table in table order, each starting at the previous
end rounded up to 64 bytes; `file_bytes` is the end of the last payload. The
reader recomputes these offsets from `bytes` and rejects any deviation, as for
the base sections. `data_crc64` covers the table and every payload.

Entries MUST be sorted by ascending `kind`; a kind MAY appear at most once,
except `Layer`, whose entries MUST be sorted by strictly ascending `name`.
Readers MUST skip unknown kinds (they belong to a newer minor version) after
verifying their placement and checksum like any other block; unknown kinds
MAY repeat only with strictly ascending `name`, like `Layer`.

### 5.2 Block kinds

| kind | name | payload | semantics |
| --- | --- | --- | --- |
| 1 | `FeatureIds` | string table, `n_genes` entries | stable feature identifiers (Ensembl gene IDs for 10x references); MUST be unique |
| 2 | `FeatureTypes` | string table, `n_genes` entries | 10x `feature_type` per row, e.g. `Gene Expression`, `Antibody Capture`, `CRISPR Guide Capture` |
| 3 | `Provenance` | string table, `2k` entries | `key, value` pairs, keys strictly ascending and unique |
| 4 | `CellLibsize` | `u64[n_cells]` | sum of `values_u32` per column over all rows |
| 5 | `GeneTotals` | `u64[n_genes]` | sum of `values_u32` per row |
| 6 | `GeneNCells` | `u32[n_genes]` | number of cells with a non-zero count per row |
| 7 | `Layer` | `u32[nnz]` or `f32[nnz]` | named layer parallel to `row_idx`; `flags` = 1 for `u32`, 2 for `f32`; `name` required |

Blocks 4-6 are written by every conforming producer and verified by the
reader against the CSC arrays, so all consumers share identical per-cell and
per-gene totals without rescanning `nnz` entries. The number of detected
features per cell is `col_ptr[c + 1] - col_ptr[c]` and is not stored. When
`FeatureTypes` is present the totals still span all rows; consumers that need
per-modality library sizes can call `modality_stats` on a content-validated
view. Missing feature types do not establish that every row is RNA.

`genes` in the base layout remains the display name (typically the symbol).
Symbols are not unique and mitochondrial prefixes are species-specific
(`MT-` for human, `mt-` for mouse), so consumers SHOULD join on `FeatureIds`
and pick gene sets by `Provenance.species`. When `FeatureTypes` is present,
consumers MUST restrict per-cell totals and QC fractions to the feature type
they analyse instead of summing across modalities.

### 5.3 Provenance keys

| key | value |
| --- | --- |
| `producer` | tool name, e.g. `kira-organelle` |
| `producer_version` | tool version |
| `sample_id` | sample / library identifier (e.g. GEO GSM) |
| `species` | e.g. `Homo sapiens`, `Mus musculus` |
| `genome_build` | reference / annotation, e.g. `GRCh38-2020-A` |
| `chemistry` | e.g. `10x 3' v3`, `10x 5' v2`, `snRNA-seq` |
| `matrix_state` | `raw` (all droplets) or `filtered` (called cells); absent = unknown |
| `source.<i>.name` | source file name, `i` contiguous from 0 |
| `source.<i>.bytes` | source file size, decimal |
| `source.<i>.crc64` | CRC-64/ECMA-182 of the source file, 16 lowercase hex digits |

Other keys are producer-defined and MUST NOT start with `source.` or collide
with the keys above.

### 5.4 Layers

A `Layer` block stores one value per structural non-zero of the main matrix,
in the same order as `row_idx`, so it shares `col_ptr`/`row_idx` and needs no
index arrays of its own. Unlike `values_u32`, a layer MAY contain zeros: the
layer's own sparsity pattern is a subset of the main pattern. `f32` layers
MUST be finite (no NaN, no infinities).

Well-known names:

| name | dtype | meaning |
| --- | --- | --- |
| `spliced` | `u32` | spliced UMIs (RNA velocity / nuclear-fraction QC) |
| `unspliced` | `u32` | unspliced (intronic) UMIs |
| `ambiguous` | `u32` | UMIs that cannot be assigned |
| `ambient_corrected` | `f32` | counts after ambient-RNA correction (e.g. SoupX, CellBender) |

Only require `spliced + unspliced + ambiguous == values_u32` when the
producer defines a partition of the same raw matrix. Use
`layers::validate_layer_profile` for this opt-in check. Independent CSC
layers can be aligned with `CscLayer::align_to` after matching both axes.
A nonzero outside the base support is unrepresentable in 1.2 and must not
be silently discarded. Named layers require 1 to 32 UTF-8 bytes without NUL.

## 6. `expr.bin` (dense expression cache)

`expr.bin` stores a dense, row-major `genes x samples` `f32` matrix that a
pipeline has already prepared (per-sample, per-cluster or per-cell
aggregates) in version **2**. Version **3** stores exact integer counts
(see §6.3). Version 1 files are read as legacy.

### 6.1 Header v2 (128 bytes)

```c
struct ExprHeaderV2 {
  u8  magic[8];             // "KIRAMTX\0"
  u32 version;              // 2
  u32 genes;                // rows
  u32 samples;              // columns
  u32 flags;                // low byte = mode: 0 unknown, 1 sample, 2 cluster, 3 cell; bit 8 = row IDs
  u32 transform_kind;       // 0 unknown, 1 raw counts, 2 size-factor normalized, 3 log normalized, 4 scaled, 5 estimates
  u32 log_base;             // 0 none, 1 natural, 2 log2, 10 log10
  f32 scale_factor;         // target column sum (1e4 = CP10K, 1e6 = CPM); 0 = unspecified / n.a.
  f32 pseudocount;          // added before the log (1 for log1p); 0 = n.a.
  u64 values_offset;        // 128
  u64 values_bytes;         // genes * samples * 4
  u64 gene_names_offset;    // 0 if absent
  u64 gene_names_bytes;     // 0 if absent
  u64 sample_names_offset;  // 0 if absent
  u64 sample_names_bytes;   // 0 if absent
  u64 file_bytes;
  u64 data_crc64;           // CRC-64/ECMA-182 of [128, file_bytes)
  u64 header_crc64;         // CRC-64/ECMA-182 of the header with this field zeroed
  u64 feature_ids_offset;   // 0 without flag bit 8
  u64 feature_ids_bytes;    // 0 without flag bit 8
};
```

Layout is canonical: `values` start at 128; `gene_names` (string table,
`genes` entries) and `sample_names` (string table, `samples` entries, unique)
follow in that order, then the optional unique feature IDs, each present table starting at the previous end
rounded up to 64 bytes; `file_bytes` is the end of the last section. Readers
recompute the layout and reject deviations. Strict readers verify both checksums
and the value domain. Trusted mode checks the header and structure only.
It is intended for previously verified immutable snapshots.

Transform descriptor consistency rules (validated on write and read):

| kind | scale_factor | pseudocount | log_base |
| --- | --- | --- | --- |
| unknown, raw counts, estimates, scaled | 0 | 0 | none |
| size-factor normalized | >= 0 | 0 | none |
| log normalized | >= 0 | >= 0 | natural / log2 / log10 |

Consumers MUST NOT apply a second normalization or log transform to a matrix
whose descriptor says it is already normalized, and MUST NOT compare values
across files whose descriptors differ.

Writers replace the file atomically (temporary sibling + rename), as for
`kira-organelle.bin`.

### 6.2 Legacy version 1

```c
struct ExprHeaderV1 {
  u8  magic[8];   // "KIRAMTX\0"
  u32 version;    // 1
  u32 genes;
  u32 samples;
  u32 flags;      // low byte = mode
};
```

Values follow immediately at offset 24. No checksum, no transform descriptor
(reported as unknown), no names.

## Reproducible sources

A source record requires all three fields, including explicit size and CRC
for an empty file. Use canonical decimal indices and sizes without leading
zeros. A source name must contain a non-whitespace character.

Use the optional provenance keys `count_method`, `count_unit`,
`annotation_release`, `kref_assembly_id`, `kref_annotation_id` and
`filter_parameters` for the counting protocol, units, release, reference
identities and exact filters. Preserve unfamiliar metadata on transfer.

### 6.3 Count semantics

See [Dense expression counts](EXPR_COUNTS.md) for the exact integer variant,
the estimated-count descriptor and validation rules. Version 1 inputs with
non-finite values are rejected. For Scanpy use an explicit target sum of
10,000 followed by natural log1p to match the LOG1P_CP10K preset.
