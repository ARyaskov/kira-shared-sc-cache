# kira-shared-sc-cache

Shared deterministic binary cache for Kira single-cell pipelines.

`kira-shared-sc-cache` is the single source of truth for reading/writing two pipeline cache formats:

- `kira-organelle.bin` (shared CSC cache with genes/barcodes + sparse arrays)
- `expr.bin` (prepared expression SoA cache)

This crate is intended for reuse across Kira tools (`kira-organelle`, `kira-mitoqc`, `kira-riboqc`, `kira-nuclearqc`, `kira-proteoqc`, `kira-secretion`, `kira-spliceqc`, `kira-autolys`, etc.) to avoid duplicated cache code.

## Highlights

- Deterministic binary layout and strict validation.
- Memory-mapped readers for fast startup and low overhead.
- Header and payload integrity checks (CRC-64/ECMA-182) for `kira-organelle.bin`.
- Atomic writes (temporary sibling file + rename): consumers never see a torn cache.
- Unified cache naming helper for prefixed and non-prefixed datasets.
- Stable Rust API (edition 2024, Rust 1.95+).

## Install

```bash
cargo install kira-shared-sc-cache
```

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
    read_shared_cache_owned,
    validate_dimensions,

    // expr.bin
    ExprCacheMode,
    write_expr_bin,
    write_expr_bin_with_mode,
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

### Read (mmap)

```rust
use std::path::Path;
use kira_shared_sc_cache::mmap_shared_cache;

fn read_cache(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let cache = mmap_shared_cache(path)?;

    let n_genes = cache.n_genes();
    let n_cells = cache.n_cells();
    let genes = cache.genes();
    let barcodes = cache.barcodes();
    let col_ptr = cache.col_ptr();
    let row_idx = cache.row_idx();
    let values = cache.values_u32();

    // Optional blocks (None when the producer did not record them).
    let feature_ids = cache.feature_ids();
    let feature_types = cache.feature_types();
    let provenance = cache.provenance();

    // Summary statistics, verified against the matrix on open
    // (None for files written before format 1.2).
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
    let _ = (feature_ids, feature_types, provenance);
    let _ = (libsize, gene_totals, gene_n_cells, detected_in_first_cell);
    Ok(())
}
```

### Read (owned)

Use `read_shared_cache_owned` when you need owned vectors detached from mmap lifetime.

## `expr.bin`

### Write

```rust
use std::path::Path;
use kira_shared_sc_cache::{write_expr_bin_with_mode, ExprCacheMode};

fn write_expr(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let genes = 2;
    let samples = 3;
    let values = vec![
        0.1_f32, 0.2, 0.3,  // gene 0 over samples
        1.1_f32, 1.2, 1.3,  // gene 1 over samples
    ];

    write_expr_bin_with_mode(path, genes, samples, &values, ExprCacheMode::Sample)?;
    Ok(())
}
```

### Read

```rust
use std::path::Path;
use kira_shared_sc_cache::mmap_expr_bin;

fn read_expr(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let expr = mmap_expr_bin(path)?;

    let genes = expr.genes;
    let samples = expr.samples;
    let mode = expr.mode;
    let first = expr.get(0, 0);

    let _ = (genes, samples, mode, first, expr.values());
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

## License

MIT
