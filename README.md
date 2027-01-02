# kira-shared-sc-cache

`kira-shared-sc-cache` is a Rust library for sharing expression data between
single-cell analysis tools. Write sparse counts or prepared dense expression
values once, then validate and memory-map them in later QC and analysis steps.

## Install

Add the library from [crates.io](https://crates.io/crates/kira-shared-sc-cache) in your Rust project.

```sh
cargo add kira-shared-sc-cache
```

This release reads and writes only KORG v1 (1.0) and dense expression v1.
Rebuild any existing caches from source data, even if their version fields
also say v1. The KORG block table and 128-byte expression header are required.

`kira-shared-sc-cache` is the single source of truth for reading/writing two pipeline cache formats:

- `kira-organelle.bin` (shared CSC cache with genes/barcodes + sparse arrays)
- `expr.bin` (prepared expression SoA cache)

This crate is intended for reuse across Kira tools (`kira-organelle`, `kira-mitoqc`, `kira-riboqc`, `kira-nuclearqc`, `kira-proteoqc`, `kira-secretion`, `kira-spliceqc`, `kira-autolys`, etc.) to avoid duplicated cache code.

## Highlights

- Deterministic binary layout and strict validation.
- Memory-mapped readers for fast startup and low overhead; gene and barcode tables are
  zero-copy views (no per-entry allocation), with optional header-only and trusted opens.
- Header and payload integrity checks (CRC-64/ECMA-182) for both formats.
- Feature identity (Ensembl IDs, feature types), provenance, verified per-cell/per-gene
  statistics and named layers (spliced/unspliced, ambient-corrected) in `kira-organelle.bin`.
- Transform descriptor and axis names in `expr.bin`.
- Atomic writes (temporary sibling file + rename) for both formats: consumers never see a torn cache.
- Unified cache naming helper for prefixed and non-prefixed datasets.
- Stable Rust API (edition 2024, Rust 1.95+).

## Public API

```rust
use kira_shared_sc_cache::{
    // naming
    resolve_shared_cache_filename,

    // kira-organelle.bin
    SharedCacheWriteInput,
    Provenance, MatrixState, SourceFile, BlockKind,
    Layer, LayerInput, LayerValues, LayerMeta, LayerDtype,
    write_shared_cache,
    mmap_shared_cache,
    mmap_shared_cache_with, SharedCacheOpenOptions, AccessPattern,
    read_shared_cache_header, SharedCacheHeader,
    read_shared_cache_owned,
    validate_dimensions,

    // expr.bin
    ExprCacheMode,
    ExprTransform, ExprTransformKind, LogBase,
    ExprBinWriteInput,
    write_expr_bin,
    write_expr_bin_with_mode,
    write_expr_bin_with_metadata,
    mmap_expr_bin,
};
```

## `kira-organelle.bin`

### Write

```rust
use std::path::Path;
use kira_shared_sc_cache::{SharedCacheWriteInput, write_shared_cache};

fn write_cache(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let genes = vec!["MT-ND1".to_string(), "ATP5F1A".to_string()];
    let barcodes = vec!["CELL_A".to_string(), "CELL_B".to_string()];

    // CSC: 2 genes x 2 cells
    // col_ptr len = n_cells + 1
    let col_ptr = vec![0_u64, 1, 2];
    let row_idx = vec![0_u32, 1_u32];
    let values = vec![12_u32, 5_u32];

    let input = SharedCacheWriteInput {
        genes: &genes,
        barcodes: &barcodes,
        col_ptr: &col_ptr,
        row_idx: &row_idx,
        values_u32: &values,
        ..Default::default()
    };

    write_shared_cache(path, &input)?;
    Ok(())
}
```

### Write with feature identity and provenance

Gene symbols are neither unique nor species-neutral, and 10x matrices may mix
RNA with antibody or CRISPR features. Record stable IDs, feature types and
the provenance of the matrix so downstream QC can pick the right thresholds:

```rust
use std::path::Path;
use kira_shared_sc_cache::{
    MatrixState, Provenance, SharedCacheWriteInput, SourceFile, write_shared_cache,
};

fn write_cache_with_metadata(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let genes = vec!["MT-ND1".to_string(), "CD3E".to_string()];
    let feature_ids = vec!["ENSG00000198888".to_string(), "ENSG00000198851".to_string()];
    let feature_types = vec!["Gene Expression".to_string(), "Antibody Capture".to_string()];
    let barcodes = vec!["CELL_A".to_string(), "CELL_B".to_string()];
    let col_ptr = vec![0_u64, 1, 2];
    let row_idx = vec![0_u32, 1_u32];
    let values = vec![12_u32, 5_u32];

    let provenance = Provenance {
        producer: Some("kira-organelle".into()),
        producer_version: Some(env!("CARGO_PKG_VERSION").into()),
        sample_id: Some("GSM123".into()),
        species: Some("Homo sapiens".into()),
        genome_build: Some("GRCh38-2020-A".into()),
        chemistry: Some("10x 3' v3".into()),
        matrix_state: MatrixState::Filtered,
        sources: vec![SourceFile { name: "matrix.mtx.gz".into(), bytes: 1234, crc64: 0xabcd }],
        ..Default::default()
    };

    write_shared_cache(path, &SharedCacheWriteInput {
        genes: &genes,
        barcodes: &barcodes,
        col_ptr: &col_ptr,
        row_idx: &row_idx,
        values_u32: &values,
        feature_ids: Some(&feature_ids),
        feature_types: Some(&feature_types),
        provenance: Some(&provenance),
        ..Default::default()
    })?;
    Ok(())
}
```

### Write with layers

Layers share the sparsity pattern of the main matrix: one value per
structural non-zero, in `row_idx` order. Zeros are allowed inside a layer.
Use `u32` for UMI layers (`spliced`, `unspliced`, `ambiguous`) and `f32` for
ambient-corrected counts.

```rust
use std::path::Path;
use kira_shared_sc_cache::{Layer, LayerInput, SharedCacheWriteInput, write_shared_cache};

fn write_cache_with_layers(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let genes = vec!["MT-ND1".to_string(), "ATP5F1A".to_string()];
    let barcodes = vec!["CELL_A".to_string(), "CELL_B".to_string()];
    let col_ptr = vec![0_u64, 1, 2];
    let row_idx = vec![0_u32, 1_u32];
    let values = vec![12_u32, 5_u32];
    let spliced = vec![10_u32, 5_u32];
    let unspliced = vec![2_u32, 0_u32];

    write_shared_cache(path, &SharedCacheWriteInput {
        genes: &genes,
        barcodes: &barcodes,
        col_ptr: &col_ptr,
        row_idx: &row_idx,
        values_u32: &values,
        layers: &[
            Layer { name: "spliced", values: LayerInput::U32(&spliced) },
            Layer { name: "unspliced", values: LayerInput::U32(&unspliced) },
        ],
        ..Default::default()
    })?;
    Ok(())
}
```

### Read a private snapshot

```rust
use std::path::Path;
use kira_shared_sc_cache::read_shared_cache_snapshot;

fn read_cache(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let cache = read_shared_cache_snapshot(path)?;

    let n_genes = cache.n_genes();
    let n_cells = cache.n_cells();
    // String tables are zero-copy views: index, iterate, or `.to_vec()`.
    let genes = cache.genes();
    let barcodes = cache.barcodes();
    let first_gene: &str = &genes[0];
    let owned_barcodes: Vec<String> = barcodes.to_vec();
    let col_ptr = cache.col_ptr();
    let row_idx = cache.row_idx();
    let values = cache.values_u32();

    // Optional blocks (None when the producer did not record them).
    let feature_ids = cache.feature_ids();
    let feature_types = cache.feature_types();
    let provenance = cache.provenance();

    // Mandatory summary statistics, verified during strict opens.
    let libsize = cache.cell_libsize();
    let gene_totals = cache.gene_totals();
    let gene_n_cells = cache.gene_n_cells();
    let detected_in_first_cell = cache.cell_n_detected(0);

    // Layers (empty when none were written).
    for meta in cache.layers() {
        let _ = (&meta.name, meta.dtype);
    }
    if let Some(kira_shared_sc_cache::LayerValues::U32(unspliced)) = cache.layer("unspliced") {
        let _ = unspliced;
    }

    let _ = (n_genes, n_cells, genes, barcodes, col_ptr, row_idx, values);
    let _ = (first_gene, owned_barcodes, feature_ids, feature_types, provenance);
    let _ = (libsize, gene_totals, gene_n_cells, detected_in_first_cell);
    Ok(())
}
```

### Read (owned)

Use `read_shared_cache_owned` when you need owned vectors detached from mmap lifetime.

### Open options

`mmap_shared_cache` verifies everything: header CRC, canonical layout,
payload CRC, CSC invariants, barcode uniqueness, statistics blocks and
layers. Large files can overlap checksum verification with content validation on a second thread. When a tool has just written
the cache, or validated it earlier in the same run, it can skip the semantic
checks; structural bounds checks that keep the zero-copy views memory-safe
always run.

```rust
use std::path::Path;
use kira_shared_sc_cache::{AccessPattern, SharedCacheOpenOptions, mmap_shared_cache_with};

/// # Safety
/// No process may edit or truncate the backing file during this call.
unsafe fn open_fast(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let options = SharedCacheOpenOptions {
        access: AccessPattern::Random, // madvise hint after validation
        ..SharedCacheOpenOptions::TRUSTED         // no payload CRC, no CSC scan
    };
    // SAFETY: The view stays within this call and the caller protects the file.
    let cache = unsafe { mmap_shared_cache_with(path, &options)? };
    let _ = cache.nnz();
    Ok(())
}
```

`read_shared_cache_header` / `validate_dimensions` read only the 256-byte
header and are the right tools for a quick existence or dimension check.

## `expr.bin`

Dense row-major `genes x samples` `f32` matrix (format v1). The file records
which transformation produced the values, so a consumer can refuse to
log-normalize twice or to mix CPM with CP10K. For integer pseudobulk use
[the exact u64 API](EXPR_COUNTS.md) (the same v1 header with bit 9 set). A caller with stable row
IDs can use `expr_bin::write_expr_bin_with_ids` even for repeated symbols.

### Write

```rust
use std::path::Path;
use kira_shared_sc_cache::{
    ExprBinWriteInput, ExprCacheMode, ExprTransform, write_expr_bin_with_metadata,
};

fn write_expr(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let gene_names = vec!["MT-ND1".to_string(), "ATP5F1A".to_string()];
    let sample_names = vec!["S1".to_string(), "S2".to_string(), "S3".to_string()];
    let values = vec![
        0.1_f32, 0.2, 0.3,  // gene 0 over samples
        1.1_f32, 1.2, 1.3,  // gene 1 over samples
    ];

    write_expr_bin_with_metadata(path, &ExprBinWriteInput {
        genes: 2,
        samples: 3,
        values: &values,
        mode: ExprCacheMode::Sample,
        transform: ExprTransform::LOG1P_CP10K, // ln(1 + 1e4 * count / column_sum)
        gene_names: Some(&gene_names),
        sample_names: Some(&sample_names),
    })?;
    Ok(())
}
```

`write_expr_bin` and `write_expr_bin_with_mode` are kept for callers without
metadata; they record the transform as unknown.

The dense reader also supports `expr_bin::mmap_expr_bin_with` with
`ExprOpenMode::Trusted` for previously verified immutable files. Strict
validation remains the default. Check `validation_status()` on the mapping.

### Read

```rust
use std::path::Path;
use kira_shared_sc_cache::{ExprTransformKind, read_expr_bin_snapshot};

fn read_expr(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let expr = read_expr_bin_snapshot(path)?;

    let genes = expr.genes();
    let samples = expr.samples();
    let mode = expr.mode();
    let first = expr.get(0, 0);

    // Refuse to normalize twice.
    if expr.transform().kind == ExprTransformKind::LogNormalized {
        // values are already log-normalized
    }
    let names = (expr.gene_names(), expr.sample_names()); // None for unnamed axes

    let _ = (genes, samples, mode, first, names, expr.values());
    Ok(())
}
```

## Naming helper

Use `resolve_shared_cache_filename` to construct cache file names consistently:

- no prefix: `kira-organelle.bin`
- with prefix `GSM123`: `GSM123.kira-organelle.bin`

```rust
use kira_shared_sc_cache::resolve_shared_cache_filename;

assert_eq!(resolve_shared_cache_filename(None), "kira-organelle.bin");
assert_eq!(
    resolve_shared_cache_filename(Some("GSM123")),
    "GSM123.kira-organelle.bin"
);
```

## Error handling

- `SharedCacheError` for `kira-organelle.bin`
- `ExprBinError` for `expr.bin`

Both errors include path-aware context for I/O and format validation failures.

## Binary format spec

Detailed format contract is documented in:

- [`CACHE_FILE.md`](./CACHE_FILE.md)

## Validation targets

`cargo test --test mutation` exercises this checkout. It generates sparse
and dense inputs, mutates serialized fields and checks failed replacements.
Run `python3 scripts/fuzz_checkout.py` for a bounded local seed smoke test,
or use `--seconds 60` with nightly and cargo-fuzz for instrumented fuzzing.
The script stages the fuzz workspace with a temporary Cargo override and
verifies the resolved library source against this checkout. Both targets
start with current v1 files, including empty matrices, exact counts and
invalid inputs with recomputed checksums.

### Upgrading pipeline readers

See the [compatibility checks](scripts/compat/README.md) for locked registry builds
and integration tests against three downstream command-line tools.


### Scientific validation

The [10x comparison](scripts/VALIDATION.md) checks sparse count matrices,
axis identity, RNA-specific library sizes, H5AD exchange and log-normalized
expression. When copying a cache, use `read_shared_cache_owned_full` to
retain feature IDs, feature types, provenance and layers. The original
`read_shared_cache_owned` projects only the base matrix.

## License

MIT

### Choosing byte storage

All file-backed `mmap_*` constructors are unsafe, including strict opens.
Call them only when the backing file is protected against in-place changes
throughout the mapping lifetime. For arbitrary paths, migrate to the safe
`read_*_snapshot` APIs. This API change leaves both v1 layouts unchanged.

Use file mappings only if the file remains immutable for the lifetime of
the view and every borrow. Atomic replacement is safe. In-place writes or
truncation by any process violate this requirement, including after a
successful strict open. For files controlled by other tools use
`read_shared_cache_snapshot`, `read_expr_bin_snapshot` or
`expr_bin::read_typed_expr_snapshot`. These readers validate a private
aligned copy. Both owned KORG readers also use this path, so peak memory
during conversion includes the snapshot and the detached vectors.
