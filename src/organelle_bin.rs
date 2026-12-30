//! `kira-organelle.bin`: shared CSC count-matrix cache (see CACHE_FILE.md).

use std::borrow::Cow;
use std::collections::HashSet;
use std::fs::File;
use std::io::BufWriter;
use std::ops::Range;
use std::path::{Path, PathBuf};

use memmap2::Mmap;
use thiserror::Error;

use crate::atomic::replace_atomically;
use crate::blocks::{
    BLOCK_ENTRY_SIZE, BlockEntry, BlockKind, Layer, LayerDtype, LayerInput, LayerMeta, LayerValues,
    Provenance,
};
use crate::bytes::{
    ALIGNMENT, ZERO_PAD, aligned_end, check_range, le_bytes, read_u16, read_u32, read_u64,
    section_slice, to_usize, write_at, write_u16, write_u32, write_u64,
};
use crate::crc64::{Crc64Ecma, crc64_ecma};
use crate::string_table::{StringTableView, encode_string_table, parse_string_table};

const HEADER_SIZE: usize = 256;
const MAGIC: &[u8; 4] = b"KORG";
const VERSION_MAJOR: u16 = 1;
/// Format minor version written by this crate.
///
/// - 1.0: base layout, no payload checksum (read as legacy)
/// - 1.1: mandatory `data_crc64`
/// - 1.2: optional block table (feature identity, provenance, ...)
const VERSION_MINOR: u16 = 2;
const ENDIAN_TAG: u32 = 0x1234_5678;

const WRITE_BUF: usize = 1 << 20;

/// Errors of the `kira-organelle.bin` reader and writer.
#[derive(Debug, Error)]
pub enum SharedCacheError {
    /// The operating system refused a read, write, map or rename.
    #[error("I/O error in {path:?}: {source}")]
    Io {
        /// Cache path the operation targeted.
        path: PathBuf,
        /// Underlying OS error.
        source: std::io::Error,
    },
    /// The file (or the input to be written) violates the format contract.
    #[error("cache format error in {path:?}: {message}")]
    Format {
        /// Cache path the operation targeted.
        path: PathBuf,
        /// What was violated.
        message: String,
    },
}

/// Memory-mapped, validated view of a `kira-organelle.bin` file.
///
/// All fields are private: the zero-copy accessors below build slices from
/// byte ranges that were validated once in [`mmap_shared_cache`], so the
/// invariants cannot be broken after construction.
#[derive(Debug)]
pub struct SharedCacheMmap {
    validation: ValidationStatus,
    mmap: Mmap,
    n_genes: usize,
    n_cells: usize,
    nnz: usize,
    genes_table: Range<usize>,
    barcodes_table: Range<usize>,
    data_crc64: Option<u64>,
    version_minor: u16,
    unknown_block_kinds: Vec<u32>,
    col_ptr_range: Range<usize>,
    row_idx_range: Range<usize>,
    values_u32_range: Range<usize>,
    feature_ids_table: Option<Range<usize>>,
    feature_types_table: Option<Range<usize>>,
    provenance: Option<Provenance>,
    cell_libsize_range: Option<Range<usize>>,
    gene_totals_range: Option<Range<usize>>,
    gene_n_cells_range: Option<Range<usize>>,
    layers: Vec<(LayerMeta, Range<usize>)>,
}

/// Checks actually completed on this mapping. Legacy files have no payload checksum.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ValidationStatus {
    /// The stored payload checksum was present and matched.
    pub checksum_verified: bool,
    /// The CSC data, identity constraints and available statistics were checked.
    pub content_verified: bool,
}
impl SharedCacheMmap {
    /// Query the validation evidence for this file, independent of its format version.
    pub fn validation_status(&self) -> ValidationStatus {
        self.validation
    }
    /// Number of genes (matrix rows).
    pub fn n_genes(&self) -> usize {
        self.n_genes
    }

    /// Number of cells (matrix columns).
    pub fn n_cells(&self) -> usize {
        self.n_cells
    }

    /// Number of structural non-zeros.
    pub fn nnz(&self) -> usize {
        self.nnz
    }

    /// Gene display names, one per row. Zero-copy view into the mapping;
    /// call `.to_vec()` for owned strings.
    pub fn genes(&self) -> StringTableView<'_> {
        StringTableView::from_validated(&self.mmap[self.genes_table.clone()])
    }

    /// Cell barcodes, one per column, unique. Zero-copy view.
    pub fn barcodes(&self) -> StringTableView<'_> {
        StringTableView::from_validated(&self.mmap[self.barcodes_table.clone()])
    }

    /// Stable feature identifiers (e.g. Ensembl gene IDs), one per row and
    /// unique. `None` when the producer did not record them.
    pub fn feature_ids(&self) -> Option<StringTableView<'_>> {
        self.feature_ids_table
            .as_ref()
            .map(|r| StringTableView::from_validated(&self.mmap[r.clone()]))
    }

    /// 10x `feature_type` per row (e.g. `Gene Expression`,
    /// `Antibody Capture`). `None` when not recorded; consumers should then
    /// treat every row as a gene.
    pub fn feature_types(&self) -> Option<StringTableView<'_>> {
        self.feature_types_table
            .as_ref()
            .map(|r| StringTableView::from_validated(&self.mmap[r.clone()]))
    }

    /// Provenance recorded by the producer, if any.
    pub fn provenance(&self) -> Option<&Provenance> {
        self.provenance.as_ref()
    }

    /// Number of detected features (structural non-zeros) in `cell`.
    ///
    /// Always available: derived from `col_ptr`. Panics if `cell >= n_cells`.
    pub fn cell_n_detected(&self, cell: usize) -> usize {
        let col_ptr = self.col_ptr();
        (col_ptr[cell + 1] - col_ptr[cell]) as usize
    }

    /// Library size (sum of counts over all rows) per cell, if recorded.
    /// Only verified when `validation_status().content_verified` is true.
    pub fn cell_libsize(&self) -> Option<&[u64]> {
        // SAFETY: see `col_ptr`; block payloads are 64-byte aligned.
        self.cell_libsize_range
            .as_ref()
            .map(|r| unsafe { section_slice::<u64>(&self.mmap, r) })
    }

    /// Total counts per gene, if recorded. Check `validation_status()` before use.
    pub fn gene_totals(&self) -> Option<&[u64]> {
        // SAFETY: see `cell_libsize`.
        self.gene_totals_range
            .as_ref()
            .map(|r| unsafe { section_slice::<u64>(&self.mmap, r) })
    }

    /// Number of cells expressing each gene, if recorded. Check `validation_status()`.
    pub fn gene_n_cells(&self) -> Option<&[u32]> {
        // SAFETY: see `cell_libsize`.
        self.gene_n_cells_range
            .as_ref()
            .map(|r| unsafe { section_slice::<u32>(&self.mmap, r) })
    }

    /// Stored layers, sorted by name.
    pub fn layers(&self) -> impl ExactSizeIterator<Item = &LayerMeta> {
        self.layers.iter().map(|(meta, _)| meta)
    }

    /// Values of the layer called `name`, parallel to `row_idx`.
    pub fn layer(&self, name: &str) -> Option<LayerValues<'_>> {
        let idx = self
            .layers
            .binary_search_by(|(meta, _)| meta.name.as_str().cmp(name))
            .ok()?;
        let (meta, r) = &self.layers[idx];
        // SAFETY: see `cell_libsize`; the payload length was checked to be
        // nnz * element_size on open.
        Some(match meta.dtype {
            LayerDtype::U32 => LayerValues::U32(unsafe { section_slice::<u32>(&self.mmap, r) }),
            LayerDtype::F32 => LayerValues::F32(unsafe { section_slice::<f32>(&self.mmap, r) }),
        })
    }

    /// Recorded payload CRC. Check `validation_status()` for verification. `None` for legacy format 1.0 files, which carry no payload
    /// checksum.
    pub fn data_crc64(&self) -> Option<u64> {
        self.data_crc64
    }

    /// On-disk format version `(major, minor)`.
    pub fn format_version(&self) -> (u16, u16) {
        (VERSION_MAJOR, self.version_minor)
    }

    /// Kinds of blocks present in the file that this crate version does not
    /// understand (written by a newer minor version). They were skipped;
    /// upgrade the crate to use them. Empty in the common case.
    pub fn unknown_block_kinds(&self) -> &[u32] {
        &self.unknown_block_kinds
    }

    /// CSC column pointers, `n_cells + 1` entries.
    pub fn col_ptr(&self) -> &[u64] {
        // SAFETY: the range was bounds-checked against the mapping and starts
        // on a 64-byte boundary (canonical layout), so it is in bounds and
        // u64-aligned; private fields keep the invariant after construction.
        unsafe { section_slice::<u64>(&self.mmap, &self.col_ptr_range) }
    }

    /// CSC row indices, `nnz` entries.
    pub fn row_idx(&self) -> &[u32] {
        // SAFETY: see `col_ptr`.
        unsafe { section_slice::<u32>(&self.mmap, &self.row_idx_range) }
    }

    /// Raw UMI counts, `nnz` entries, parallel to `row_idx`.
    pub fn values_u32(&self) -> &[u32] {
        // SAFETY: see `col_ptr`.
        unsafe { section_slice::<u32>(&self.mmap, &self.values_u32_range) }
    }
}

/// Owned copy of the base matrix, detached from the mapping.
///
/// Optional blocks are not copied; open the file with
/// [`mmap_shared_cache`] to read them.
#[derive(Debug, Clone)]
pub struct SharedCacheOwned {
    /// Path the data was read from.
    pub path: PathBuf,
    /// Number of genes (rows).
    pub n_genes: u64,
    /// Number of cells (columns).
    pub n_cells: u64,
    /// Number of structural non-zeros.
    pub nnz: u64,
    /// Gene display names, one per row.
    pub genes: Vec<String>,
    /// Cell barcodes, one per column.
    pub barcodes: Vec<String>,
    /// CSC column pointers, `n_cells + 1` entries.
    pub col_ptr: Vec<u64>,
    /// CSC row indices, `nnz` entries.
    pub row_idx: Vec<u32>,
    /// Raw counts, `nnz` entries, parallel to `row_idx`.
    pub values_u32: Vec<u32>,
}

/// Input for [`write_shared_cache`]. Optional metadata defaults to absent, so
/// callers can use `..Default::default()`.
#[derive(Debug, Default)]
pub struct SharedCacheWriteInput<'a> {
    /// Gene symbols (or the best available display name), one per row.
    pub genes: &'a [String],
    /// Cell barcodes, one per column, unique.
    pub barcodes: &'a [String],
    /// CSC column pointers, `n_cells + 1` entries, `col_ptr[0] == 0`.
    pub col_ptr: &'a [u64],
    /// CSC row indices, strictly increasing inside each column.
    pub row_idx: &'a [u32],
    /// Raw counts, parallel to `row_idx`, every entry `>= 1`.
    pub values_u32: &'a [u32],
    /// Stable feature identifiers, one per row, unique (block `FeatureIds`).
    pub feature_ids: Option<&'a [String]>,
    /// 10x `feature_type` per row (block `FeatureTypes`).
    pub feature_types: Option<&'a [String]>,
    /// Producer / sample provenance (block `Provenance`).
    pub provenance: Option<&'a Provenance>,
    /// Additional layers sharing the sparsity pattern (blocks `Layer`);
    /// names must be unique, at most 32 bytes.
    pub layers: &'a [Layer<'a>],
}

/// Validated fixed-size header of a `kira-organelle.bin` file.
///
/// Obtained with [`read_shared_cache_header`] without mapping or scanning
/// the payload: only the 256-byte header is read and its CRC checked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SharedCacheHeader {
    /// Format major version (always 1 for files this crate accepts).
    pub version_major: u16,
    /// Format minor version as written by the producer.
    pub version_minor: u16,
    /// Number of genes (rows).
    pub n_genes: u64,
    /// Number of cells (columns).
    pub n_cells: u64,
    /// Number of structural non-zeros.
    pub nnz: u64,
    /// Number of optional blocks (0 for formats before 1.2).
    pub n_blocks: u64,
    /// Total file size recorded in the header (equal to the actual size).
    pub file_bytes: u64,
    /// Payload checksum recorded in the header; `None` for format 1.0.
    /// Not verified here, see [`mmap_shared_cache`].
    pub data_crc64: Option<u64>,
}

/// Read and validate only the header (magic, version, header CRC, file
/// size). Cheap: no mmap, no payload checksum, no CSC scan.
pub fn read_shared_cache_header(path: &Path) -> Result<SharedCacheHeader, SharedCacheError> {
    use std::io::Read;
    let io = |source| SharedCacheError::Io {
        path: path.to_path_buf(),
        source,
    };
    let mut file = File::open(path).map_err(io)?;
    let metadata = file.metadata().map_err(io)?;
    if metadata.len() < HEADER_SIZE as u64 {
        return Err(format_error(path, "file too small"));
    }
    let mut header = [0u8; HEADER_SIZE];
    file.read_exact(&mut header).map_err(io)?;
    parse_header(path, &header, file_len(path, metadata.len())?)
}

/// `(n_genes, n_cells)` from the validated header; header-only, see
/// [`read_shared_cache_header`].
pub fn validate_dimensions(path: &Path) -> Result<(u64, u64), SharedCacheError> {
    let header = read_shared_cache_header(path)?;
    Ok((header.n_genes, header.n_cells))
}

/// Open with [`mmap_shared_cache`] and copy the base matrix into owned
/// vectors.
pub fn read_shared_cache_owned(path: &Path) -> Result<SharedCacheOwned, SharedCacheError> {
    Ok(mmap_shared_cache(path)?.copy_base(path))
}
impl SharedCacheMmap {
    pub(crate) fn copy_base(&self, path: &Path) -> SharedCacheOwned {
        let col_ptr = self.col_ptr().to_vec();
        let row_idx = self.row_idx().to_vec();
        let values_u32 = self.values_u32().to_vec();
        SharedCacheOwned {
            path: path.to_path_buf(),
            n_genes: self.n_genes as u64,
            n_cells: self.n_cells as u64,
            nnz: self.nnz as u64,
            genes: self.genes().to_vec(),
            barcodes: self.barcodes().to_vec(),
            col_ptr,
            row_idx,
            values_u32,
        }
    }
}

/// Expected access pattern of the mapping after validation, forwarded to
/// `madvise` on unix.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AccessPattern {
    /// No hint (default): suits mixed per-cell scans and random lookups.
    #[default]
    Normal,
    /// Whole-file linear scans: aggressive read-ahead.
    Sequential,
    /// Scattered lookups: no read-ahead.
    Random,
}

/// How much of the file to check when opening it.
///
/// The default verifies everything. Both switches only skip work that
/// establishes *semantic* trust (checksum, CSC invariants, block contents);
/// the header CRC, the canonical layout and every bounds check that keeps
/// the zero-copy accessors memory-safe always run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SharedCacheOpenOptions {
    /// `madvise` hint applied once validation has finished.
    pub access: AccessPattern,
    /// Verify `data_crc64` over the whole payload (formats 1.1+).
    pub verify_checksum: bool,
    /// Scan the CSC arrays (monotone `col_ptr`, sorted in-bounds `row_idx`,
    /// no explicit zeros), check barcode / feature-ID uniqueness, compare
    /// the statistics blocks with the matrix and check layer finiteness.
    pub validate_content: bool,
}

impl Default for SharedCacheOpenOptions {
    fn default() -> Self {
        Self::STRICT
    }
}

impl SharedCacheOpenOptions {
    /// Everything verified (the default).
    pub const STRICT: Self = Self {
        access: AccessPattern::Normal,
        verify_checksum: true,
        validate_content: true,
    };

    /// Structural checks only. Use for a file this process wrote or fully
    /// validated earlier in the same pipeline run; `data_crc64()` then
    /// reports the recorded, unverified value.
    pub const TRUSTED: Self = Self {
        access: AccessPattern::Normal,
        verify_checksum: false,
        validate_content: false,
    };
}

/// Open with [`SharedCacheOpenOptions::STRICT`].
pub fn mmap_shared_cache(path: &Path) -> Result<SharedCacheMmap, SharedCacheError> {
    mmap_shared_cache_with(path, &SharedCacheOpenOptions::STRICT)
}

/// Map and validate a cache according to `options`.
///
/// Always performed: header CRC, canonical section and block layout,
/// bounds and string-table structure. Subject to `options`: payload
/// checksum, CSC scan, uniqueness, statistics and layer checks.
pub fn mmap_shared_cache_with(
    path: &Path,
    options: &SharedCacheOpenOptions,
) -> Result<SharedCacheMmap, SharedCacheError> {
    let io = |source| SharedCacheError::Io {
        path: path.to_path_buf(),
        source,
    };
    let file = File::open(path).map_err(io)?;
    let metadata = file.metadata().map_err(io)?;
    if metadata.len() < HEADER_SIZE as u64 {
        return Err(format_error(path, "file too small"));
    }

    // SAFETY: the mapping is read-only; the file is expected not to be
    // modified concurrently (writers replace it atomically via rename).
    let mmap = unsafe { Mmap::map(&file).map_err(io)? };
    #[cfg(unix)]
    if options.verify_checksum || options.validate_content {
        // Both validation passes traverse data sequentially.
        let _ = mmap.advise(memmap2::Advice::Sequential);
    }

    let header = &mmap[..HEADER_SIZE];
    let parsed = parse_header(path, header, file_len(path, metadata.len())?)?;

    let field = |offset: usize, what: &str| -> Result<usize, SharedCacheError> {
        to_usize(read_u64(header, offset), what).map_err(|m| format_error(path, &m))
    };
    let n_genes = field(16, "n_genes")?;
    let n_cells = field(24, "n_cells")?;
    let nnz = field(32, "nnz")?;

    let genes_table_offset = field(40, "genes_table_offset")?;
    let genes_table_bytes = field(48, "genes_table_bytes")?;
    let barcodes_table_offset = field(56, "barcodes_table_offset")?;
    let barcodes_table_bytes = field(64, "barcodes_table_bytes")?;
    let col_ptr_offset = field(72, "col_ptr_offset")?;
    let row_idx_offset = field(80, "row_idx_offset")?;
    let values_u32_offset = field(88, "values_u32_offset")?;

    let n_blocks = field(96, "n_blocks")?;
    let blocks_offset = field(104, "blocks_offset")?;

    // The block table sits right after values_u32; its entries are needed to
    // finish the layout, so validate it before anything else past the header.
    let base = canonical_layout(
        path,
        n_cells,
        nnz,
        genes_table_bytes,
        barcodes_table_bytes,
        &[],
    )?;
    let mut entries: Vec<BlockEntry> = Vec::new();
    if n_blocks > 0 {
        let expected_table_offset = aligned_end(base.values_u32_offset, base.values_u32_bytes)
            .ok_or_else(|| format_error(path, "section layout overflows usize"))?;
        if blocks_offset != expected_table_offset {
            return Err(format_error(
                path,
                &format!(
                    "blocks_offset {blocks_offset} violates canonical layout (expected {expected_table_offset})"
                ),
            ));
        }
        let table_bytes = n_blocks
            .checked_mul(BLOCK_ENTRY_SIZE)
            .ok_or_else(|| format_error(path, "block table size overflows usize"))?;
        let table_range = range(path, &mmap, blocks_offset, table_bytes, "block table")?;
        entries
            .try_reserve_exact(n_blocks)
            .map_err(|_| format_error(path, "cannot reserve block table"))?;
        for entry in mmap[table_range].as_chunks::<BLOCK_ENTRY_SIZE>().0 {
            entries.push(BlockEntry::decode(entry).map_err(|m| format_error(path, &m))?);
        }
    }
    let block_sizes = entries
        .iter()
        .map(|e| to_usize(e.bytes, "block size").map_err(|m| format_error(path, &m)))
        .collect::<Result<Vec<usize>, _>>()?;
    let layout = canonical_layout(
        path,
        n_cells,
        nnz,
        genes_table_bytes,
        barcodes_table_bytes,
        &block_sizes,
    )?;

    let declared = [
        ("genes_table", genes_table_offset, layout.genes_table_offset),
        (
            "barcodes_table",
            barcodes_table_offset,
            layout.barcodes_table_offset,
        ),
        ("col_ptr", col_ptr_offset, layout.col_ptr_offset),
        ("row_idx", row_idx_offset, layout.row_idx_offset),
        ("values_u32", values_u32_offset, layout.values_u32_offset),
    ];
    for (name, actual, expected) in declared {
        if actual != expected {
            return Err(format_error(
                path,
                &format!("{name} offset {actual} violates canonical layout (expected {expected})"),
            ));
        }
    }
    for (i, (entry, expected)) in entries.iter().zip(&layout.blocks).enumerate() {
        if entry.offset != expected.start as u64 {
            return Err(format_error(
                path,
                &format!(
                    "block {i} offset {} violates canonical layout (expected {})",
                    entry.offset, expected.start
                ),
            ));
        }
    }
    if layout.file_bytes != mmap.len() {
        return Err(format_error(
            path,
            "file_bytes does not match canonical section layout",
        ));
    }

    // Format 1.1+ carries a payload checksum; 1.0 files are accepted as
    // legacy without one (validate_header requires data_crc64 == 0 there).
    let data_crc64 = parsed.data_crc64;
    let (genes_table, barcodes_table, col_ptr_range, row_idx_range, values_u32_range, blocks) =
        crate::crc64::checked_payload(
            &mmap[HEADER_SIZE..],
            data_crc64.filter(|_| options.verify_checksum),
            options.validate_content,
            || format_error(path, "data_crc64 mismatch"),
            || {
                let genes_table = validate_table(
                    path,
                    &mmap,
                    layout.genes_table_offset,
                    genes_table_bytes,
                    Some(n_genes),
                    "genes",
                )?;
                let barcodes_table = validate_table(
                    path,
                    &mmap,
                    layout.barcodes_table_offset,
                    barcodes_table_bytes,
                    Some(n_cells),
                    "barcodes",
                )?;
                if options.validate_content {
                    let barcodes = StringTableView::from_validated(&mmap[barcodes_table.clone()]);
                    validate_unique(path, barcodes.iter(), "barcodes")?;
                }

                let col_ptr_range = range(
                    path,
                    &mmap,
                    layout.col_ptr_offset,
                    layout.col_ptr_bytes,
                    "col_ptr",
                )?;
                let row_idx_range = range(
                    path,
                    &mmap,
                    layout.row_idx_offset,
                    layout.row_idx_bytes,
                    "row_idx",
                )?;
                let values_u32_range = range(
                    path,
                    &mmap,
                    layout.values_u32_offset,
                    layout.values_u32_bytes,
                    "values_u32",
                )?;

                // SAFETY: ranges are in bounds, 64-byte aligned (canonical layout) and
                // sized as exact multiples of the element width.
                let col_ptr = unsafe { section_slice::<u64>(&mmap, &col_ptr_range) };
                let row_idx = unsafe { section_slice::<u32>(&mmap, &row_idx_range) };
                let values_u32 = unsafe { section_slice::<u32>(&mmap, &values_u32_range) };
                let stats = if options.validate_content {
                    let needs_stats = entries.iter().any(|e| {
                        matches!(
                            BlockKind::from_u32(e.kind),
                            Some(
                                BlockKind::CellLibsize
                                    | BlockKind::GeneTotals
                                    | BlockKind::GeneNCells
                            )
                        )
                    });
                    Some(if needs_stats {
                        scan_csc::<true>(path, col_ptr, row_idx, values_u32, n_genes, nnz)?
                    } else {
                        scan_csc::<false>(path, col_ptr, row_idx, values_u32, n_genes, nnz)?
                    })
                } else {
                    None
                };

                let blocks = decode_blocks(
                    path,
                    &mmap,
                    &entries,
                    &layout.blocks,
                    (n_genes, n_cells),
                    nnz,
                    stats.as_ref(),
                )?;

                Ok((
                    genes_table,
                    barcodes_table,
                    col_ptr_range,
                    row_idx_range,
                    values_u32_range,
                    blocks,
                ))
            },
        )?;
    #[cfg(unix)]
    {
        let advice = match options.access {
            AccessPattern::Normal => memmap2::Advice::Normal,
            AccessPattern::Sequential => memmap2::Advice::Sequential,
            AccessPattern::Random => memmap2::Advice::Random,
        };
        let _ = mmap.advise(advice);
    }

    Ok(SharedCacheMmap {
        validation: ValidationStatus {
            checksum_verified: data_crc64.is_some() && options.verify_checksum,
            content_verified: options.validate_content,
        },
        mmap,
        n_genes,
        n_cells,
        nnz,
        genes_table,
        barcodes_table,
        data_crc64,
        version_minor: parsed.version_minor,
        unknown_block_kinds: blocks.unknown_block_kinds,
        col_ptr_range,
        row_idx_range,
        values_u32_range,
        feature_ids_table: blocks.feature_ids_table,
        feature_types_table: blocks.feature_types_table,
        provenance: blocks.provenance,
        cell_libsize_range: blocks.cell_libsize_range,
        gene_totals_range: blocks.gene_totals_range,
        gene_n_cells_range: blocks.gene_n_cells_range,
        layers: blocks.layers,
    })
}

/// Decoded optional blocks.
#[derive(Default)]
struct DecodedBlocks {
    feature_ids_table: Option<Range<usize>>,
    feature_types_table: Option<Range<usize>>,
    provenance: Option<Provenance>,
    cell_libsize_range: Option<Range<usize>>,
    gene_totals_range: Option<Range<usize>>,
    gene_n_cells_range: Option<Range<usize>>,
    layers: Vec<(LayerMeta, Range<usize>)>,
    unknown_block_kinds: Vec<u32>,
}

/// Validate the block table and decode every block.
///
/// Entries must be sorted by ascending kind; a kind may appear once, except
/// `Layer`, whose entries are sorted by strictly ascending name.
fn decode_blocks(
    path: &Path,
    mmap: &Mmap,
    entries: &[BlockEntry],
    ranges: &[Range<usize>],
    (n_genes, n_cells): (usize, usize),
    nnz: usize,
    stats: Option<&CscStats>,
) -> Result<DecodedBlocks, SharedCacheError> {
    let mut out = DecodedBlocks::default();
    let mut prev: Option<(u32, &str)> = None;
    for (entry, r) in entries.iter().zip(ranges) {
        let kind = BlockKind::from_u32(entry.kind);
        if let Some((prev_kind, prev_name)) = prev {
            // Equal kinds are only legal for multi-instance kinds (Layer,
            // and by extension kinds this reader does not know), ordered by
            // strictly ascending name.
            let multi_instance = matches!(kind, Some(BlockKind::Layer) | None);
            let ordered = match entry.kind.cmp(&prev_kind) {
                std::cmp::Ordering::Greater => true,
                std::cmp::Ordering::Equal => multi_instance && entry.name.as_str() > prev_name,
                std::cmp::Ordering::Less => false,
            };
            if !ordered {
                return Err(format_error(
                    path,
                    "block table must be sorted by ascending kind (and layer name) without duplicates",
                ));
            }
        }
        prev = Some((entry.kind, entry.name.as_str()));

        // A kind added by a newer minor version: layout and checksum already
        // covered it, its meaning is unknown, so skip it and report it.
        let Some(kind) = kind else {
            out.unknown_block_kinds.push(entry.kind);
            continue;
        };

        let payload = &mmap[r.clone()];
        let table = |expected: Option<usize>, name: &str| {
            parse_string_table(payload, expected, name).map_err(|m| format_error(path, &m))
        };
        let expect_plain = |name: &str| -> Result<(), SharedCacheError> {
            if entry.flags != 0 || !entry.name.is_empty() {
                return Err(format_error(
                    path,
                    &format!("{name} block must have flags=0 and an empty name"),
                ));
            }
            Ok(())
        };
        match kind {
            BlockKind::FeatureIds => {
                expect_plain("FeatureIds")?;
                let ids = StringTableView::validate(payload, Some(n_genes), "feature_ids")
                    .map_err(|m| format_error(path, &m))?;
                if stats.is_some() {
                    validate_unique(path, ids.iter(), "feature_ids")?;
                }
                out.feature_ids_table = Some(r.clone());
            }
            BlockKind::FeatureTypes => {
                expect_plain("FeatureTypes")?;
                StringTableView::validate(payload, Some(n_genes), "feature_types")
                    .map_err(|m| format_error(path, &m))?;
                out.feature_types_table = Some(r.clone());
            }
            BlockKind::Provenance => {
                expect_plain("Provenance")?;
                let pairs = table(None, "provenance")?;
                out.provenance =
                    Some(Provenance::from_pairs(&pairs).map_err(|m| format_error(path, &m))?);
            }
            BlockKind::CellLibsize => {
                expect_plain("CellLibsize")?;
                // SAFETY: block payloads are 64-byte aligned and in bounds.
                let stored = unsafe { stats_slice::<u64>(path, mmap, r, n_cells, "CellLibsize")? };
                if stats.is_some_and(|s| stored != s.cell_libsize.as_slice()) {
                    return Err(format_error(
                        path,
                        "CellLibsize block disagrees with the matrix",
                    ));
                }
                out.cell_libsize_range = Some(r.clone());
            }
            BlockKind::GeneTotals => {
                expect_plain("GeneTotals")?;
                // SAFETY: see CellLibsize.
                let stored = unsafe { stats_slice::<u64>(path, mmap, r, n_genes, "GeneTotals")? };
                if stats.is_some_and(|s| stored != s.gene_totals.as_slice()) {
                    return Err(format_error(
                        path,
                        "GeneTotals block disagrees with the matrix",
                    ));
                }
                out.gene_totals_range = Some(r.clone());
            }
            BlockKind::GeneNCells => {
                expect_plain("GeneNCells")?;
                // SAFETY: see CellLibsize.
                let stored = unsafe { stats_slice::<u32>(path, mmap, r, n_genes, "GeneNCells")? };
                if stats.is_some_and(|s| stored != s.gene_n_cells.as_slice()) {
                    return Err(format_error(
                        path,
                        "GeneNCells block disagrees with the matrix",
                    ));
                }
                out.gene_n_cells_range = Some(r.clone());
            }
            BlockKind::Layer => {
                crate::blocks::validate_layer_name(&entry.name)
                    .map_err(|m| format_error(path, &m))?;
                let dtype = LayerDtype::from_flags(entry.flags).ok_or_else(|| {
                    format_error(path, &format!("unknown layer dtype flags {}", entry.flags))
                })?;
                if r.len() != nnz * dtype.element_size() {
                    return Err(format_error(
                        path,
                        &format!("layer {:?} must hold nnz values", entry.name),
                    ));
                }
                if dtype == LayerDtype::F32 && stats.is_some() {
                    // SAFETY: see CellLibsize.
                    let values = unsafe { section_slice::<f32>(mmap, r) };
                    validate_finite(path, values, &entry.name)?;
                }
                out.layers.push((
                    LayerMeta {
                        name: entry.name.clone(),
                        dtype,
                    },
                    r.clone(),
                ));
            }
        }
    }
    Ok(out)
}

/// Real-valued layers must not carry NaN or infinities: they would poison
/// every downstream sum silently.
fn validate_finite(path: &Path, values: &[f32], layer: &str) -> Result<(), SharedCacheError> {
    if values.iter().any(|v| !v.is_finite()) {
        return Err(format_error(
            path,
            &format!("layer {layer:?} contains non-finite values"),
        ));
    }
    Ok(())
}

/// View a numeric block payload; its length must be a whole number of `T`.
///
/// # Safety
///
/// `r` must be a validated, 64-byte aligned payload range inside `mmap`.
unsafe fn stats_slice<'a, T: crate::bytes::LeBytes>(
    path: &Path,
    mmap: &'a Mmap,
    r: &Range<usize>,
    count: usize,
    name: &str,
) -> Result<&'a [T], SharedCacheError> {
    if count.checked_mul(std::mem::size_of::<T>()) != Some(r.len()) {
        return Err(format_error(
            path,
            &format!("{name} block length disagrees with the axis size"),
        ));
    }
    // SAFETY: forwarded from the caller contract.
    Ok(unsafe { section_slice::<T>(mmap, r) })
}

/// Identifiers used as join keys (barcodes, feature IDs) must be unique.
/// Gene symbols are display names and are deliberately not checked.
fn validate_unique<'a>(
    path: &Path,
    values: impl ExactSizeIterator<Item = &'a str>,
    field: &str,
) -> Result<(), SharedCacheError> {
    let mut seen: HashSet<&str> = HashSet::with_capacity(values.len());
    for v in values {
        if v.trim().is_empty() {
            return Err(format_error(path, &format!("{field} contains a blank key")));
        }
        if !seen.insert(v) {
            return Err(format_error(
                path,
                &format!("{field} must be unique: duplicate {v:?}"),
            ));
        }
    }
    Ok(())
}

/// A block ready to be written: table entry fields plus its payload.
struct PendingBlock<'a> {
    kind: BlockKind,
    flags: u32,
    name: &'a str,
    payload: Cow<'a, [u8]>,
}

/// Assemble the optional blocks in canonical (ascending kind) order.
fn build_blocks<'a>(
    path: &Path,
    input: &SharedCacheWriteInput<'a>,
    stats: &'a CscStats,
) -> Result<Vec<PendingBlock<'a>>, SharedCacheError> {
    let n_genes = input.genes.len();
    let mut blocks = Vec::new();

    if let Some(ids) = input.feature_ids {
        if ids.len() != n_genes {
            return Err(format_error(path, "feature_ids length must equal n_genes"));
        }
        validate_unique(path, ids.iter().map(String::as_str), "feature_ids")?;
        blocks.push(PendingBlock {
            kind: BlockKind::FeatureIds,
            flags: 0,
            name: "",
            payload: Cow::Owned(encode_string_table(ids).map_err(|m| format_error(path, &m))?),
        });
    }
    if let Some(types) = input.feature_types {
        if types.len() != n_genes {
            return Err(format_error(
                path,
                "feature_types length must equal n_genes",
            ));
        }
        blocks.push(PendingBlock {
            kind: BlockKind::FeatureTypes,
            flags: 0,
            name: "",
            payload: Cow::Owned(encode_string_table(types).map_err(|m| format_error(path, &m))?),
        });
    }
    if let Some(prov) = input.provenance {
        let pairs = prov.to_pairs().map_err(|m| format_error(path, &m))?;
        blocks.push(PendingBlock {
            kind: BlockKind::Provenance,
            flags: 0,
            name: "",
            payload: Cow::Owned(encode_string_table(&pairs).map_err(|m| format_error(path, &m))?),
        });
    }

    blocks.push(PendingBlock {
        kind: BlockKind::CellLibsize,
        flags: 0,
        name: "",
        payload: Cow::Borrowed(le_bytes(&stats.cell_libsize)),
    });
    blocks.push(PendingBlock {
        kind: BlockKind::GeneTotals,
        flags: 0,
        name: "",
        payload: Cow::Borrowed(le_bytes(&stats.gene_totals)),
    });
    blocks.push(PendingBlock {
        kind: BlockKind::GeneNCells,
        flags: 0,
        name: "",
        payload: Cow::Borrowed(le_bytes(&stats.gene_n_cells)),
    });

    let nnz = input.values_u32.len();
    let mut layers: Vec<&Layer<'a>> = input.layers.iter().collect();
    layers.sort_by(|a, b| a.name.cmp(b.name));
    for pair in layers.windows(2) {
        if pair[0].name == pair[1].name {
            return Err(format_error(
                path,
                &format!("duplicate layer name {:?}", pair[0].name),
            ));
        }
    }
    for layer in layers {
        crate::blocks::validate_layer_name(layer.name).map_err(|m| format_error(path, &m))?;
        let (flags, payload): (u32, &'a [u8]) = match layer.values {
            LayerInput::U32(v) => (LayerDtype::U32 as u32, le_bytes(v)),
            LayerInput::F32(v) => {
                validate_finite(path, v, layer.name)?;
                (LayerDtype::F32 as u32, le_bytes(v))
            }
        };
        if payload.len() != nnz * 4 {
            return Err(format_error(
                path,
                &format!("layer {:?} must hold nnz values", layer.name),
            ));
        }
        blocks.push(PendingBlock {
            kind: BlockKind::Layer,
            flags,
            name: layer.name,
            payload: Cow::Borrowed(payload),
        });
    }

    Ok(blocks)
}

/// Validate `input` and write it atomically to `path` in the newest format
/// version (temporary sibling file, fsync, rename).
///
/// The summary-statistics blocks are always written; feature identity,
/// provenance and layers only when supplied.
pub fn write_shared_cache(
    path: &Path,
    input: &SharedCacheWriteInput<'_>,
) -> Result<(), SharedCacheError> {
    let n_genes = input.genes.len();
    let n_cells = input.barcodes.len();
    if input.col_ptr.len() != n_cells + 1 {
        return Err(format_error(path, "col_ptr length must be n_cells + 1"));
    }
    if input.row_idx.len() != input.values_u32.len() {
        return Err(format_error(path, "row_idx and values_u32 length mismatch"));
    }

    let nnz = input.values_u32.len();
    let stats = scan_csc::<true>(
        path,
        input.col_ptr,
        input.row_idx,
        input.values_u32,
        n_genes,
        nnz,
    )?;

    validate_unique(path, input.barcodes.iter().map(String::as_str), "barcodes")?;
    let genes_table = encode_string_table(input.genes).map_err(|m| format_error(path, &m))?;
    let barcodes_table = encode_string_table(input.barcodes).map_err(|m| format_error(path, &m))?;

    let blocks = build_blocks(path, input, &stats)?;
    let block_sizes: Vec<usize> = blocks.iter().map(|b| b.payload.len()).collect();
    let layout = canonical_layout(
        path,
        n_cells,
        nnz,
        genes_table.len(),
        barcodes_table.len(),
        &block_sizes,
    )?;

    replace_atomically(
        path,
        |tmp| {
            write_cache_file(
                tmp,
                path,
                input,
                &genes_table,
                &barcodes_table,
                &blocks,
                &layout,
            )
        },
        |source| SharedCacheError::Io {
            path: path.to_path_buf(),
            source,
        },
    )
}

/// Serialize the cache into the reserved file; `path` is only used for error context.
///
/// Sections are written in canonical order while a running CRC covers every
/// payload byte, including the zero padding between sections, so the header
/// (written last) carries the checksum of exactly `header_size..file_bytes`.
fn write_cache_file(
    file: File,
    path: &Path,
    input: &SharedCacheWriteInput<'_>,
    genes_table: &[u8],
    barcodes_table: &[u8],
    blocks: &[PendingBlock<'_>],
    layout: &SectionLayout,
) -> Result<(), SharedCacheError> {
    let io = |source| SharedCacheError::Io {
        path: path.to_path_buf(),
        source,
    };

    file.set_len(layout.file_bytes as u64).map_err(io)?;
    let mut writer = BufWriter::with_capacity(WRITE_BUF, file);
    let mut hasher = Crc64Ecma::new();

    let mut block_table = Vec::with_capacity(blocks.len() * BLOCK_ENTRY_SIZE);
    for (b, r) in blocks.iter().zip(&layout.blocks) {
        let entry = BlockEntry {
            kind: b.kind as u32,
            flags: b.flags,
            offset: r.start as u64,
            bytes: b.payload.len() as u64,
            name: b.name.to_string(),
        };
        block_table.extend_from_slice(&entry.encode());
    }

    let mut cursor = HEADER_SIZE;
    let mut sections: Vec<(usize, &[u8])> = vec![
        (layout.genes_table_offset, genes_table),
        (layout.barcodes_table_offset, barcodes_table),
        (layout.col_ptr_offset, le_bytes(input.col_ptr)),
        (layout.row_idx_offset, le_bytes(input.row_idx)),
        (layout.values_u32_offset, le_bytes(input.values_u32)),
    ];
    if !blocks.is_empty() {
        sections.push((layout.blocks_table_offset, &block_table));
        for (b, r) in blocks.iter().zip(&layout.blocks) {
            sections.push((r.start, &b.payload));
        }
    }
    for (offset, bytes) in sections {
        debug_assert!(offset >= cursor && offset - cursor < ALIGNMENT);
        hasher.update(&ZERO_PAD[..offset - cursor]);
        hasher.update(bytes);
        write_at(&mut writer, offset, bytes).map_err(io)?;
        cursor = offset + bytes.len();
    }
    debug_assert_eq!(cursor, layout.file_bytes);
    let data_crc64 = hasher.finalize();

    let mut header = [0u8; HEADER_SIZE];
    header[0..4].copy_from_slice(MAGIC);
    write_u16(&mut header, 4, VERSION_MAJOR);
    write_u16(&mut header, 6, VERSION_MINOR);
    write_u32(&mut header, 8, ENDIAN_TAG);
    write_u32(&mut header, 12, HEADER_SIZE as u32);
    write_u64(&mut header, 16, input.genes.len() as u64);
    write_u64(&mut header, 24, input.barcodes.len() as u64);
    write_u64(&mut header, 32, input.values_u32.len() as u64);
    write_u64(&mut header, 40, layout.genes_table_offset as u64);
    write_u64(&mut header, 48, genes_table.len() as u64);
    write_u64(&mut header, 56, layout.barcodes_table_offset as u64);
    write_u64(&mut header, 64, barcodes_table.len() as u64);
    write_u64(&mut header, 72, layout.col_ptr_offset as u64);
    write_u64(&mut header, 80, layout.row_idx_offset as u64);
    write_u64(&mut header, 88, layout.values_u32_offset as u64);
    write_u64(&mut header, 96, blocks.len() as u64);
    write_u64(&mut header, 104, layout.blocks_table_offset as u64);
    write_u64(&mut header, 112, layout.file_bytes as u64);
    write_u64(&mut header, 128, data_crc64);
    let header_crc64 = crc64_ecma(&header);
    write_u64(&mut header, 120, header_crc64);
    write_at(&mut writer, 0, &header).map_err(io)?;

    let file = writer.into_inner().map_err(|err| io(err.into_error()))?;
    file.sync_all().map_err(io)
}

fn parse_header(
    path: &Path,
    header: &[u8],
    file_len: usize,
) -> Result<SharedCacheHeader, SharedCacheError> {
    if &header[0..4] != MAGIC {
        return Err(format_error(path, "invalid magic"));
    }

    if read_u16(header, 4) != VERSION_MAJOR {
        return Err(format_error(path, "unsupported major version"));
    }
    // Minor versions are additive (CACHE_FILE.md §2): a newer minor only
    // adds optional blocks, which the reader skips, so it is accepted.
    let version_minor = read_u16(header, 6);
    if read_u32(header, 8) != ENDIAN_TAG {
        return Err(format_error(path, "invalid endian tag"));
    }
    if read_u32(header, 12) as usize != HEADER_SIZE {
        return Err(format_error(path, "unsupported header size"));
    }

    let file_bytes =
        to_usize(read_u64(header, 112), "file_bytes").map_err(|m| format_error(path, &m))?;
    if file_bytes != file_len {
        return Err(format_error(path, "file_bytes mismatch"));
    }

    let n_blocks = read_u64(header, 96);
    let blocks_offset = read_u64(header, 104);
    if version_minor < 2 && (n_blocks != 0 || blocks_offset != 0) {
        return Err(format_error(
            path,
            "format 1.0/1.1 requires n_blocks=0 and blocks_offset=0",
        ));
    }
    if (n_blocks == 0) != (blocks_offset == 0) {
        return Err(format_error(
            path,
            "n_blocks and blocks_offset must be both zero or both non-zero",
        ));
    }
    if version_minor == 0 && read_u64(header, 128) != 0 {
        return Err(format_error(path, "v1.0 requires data_crc64=0"));
    }

    // Verify header_crc64 with that field zeroed.
    let expected_crc = read_u64(header, 120);
    let mut crc_header = [0u8; HEADER_SIZE];
    crc_header.copy_from_slice(header);
    crc_header[120..128].fill(0);
    if crc64_ecma(&crc_header) != expected_crc {
        return Err(format_error(path, "header_crc64 mismatch"));
    }

    // Section placement is verified against the canonical layout by the caller.
    Ok(SharedCacheHeader {
        version_major: VERSION_MAJOR,
        version_minor,
        n_genes: read_u64(header, 16),
        n_cells: read_u64(header, 24),
        nnz: read_u64(header, 32),
        n_blocks,
        file_bytes: file_bytes as u64,
        data_crc64: (version_minor >= 1).then(|| read_u64(header, 128)),
    })
}

/// Absolute byte offsets of every section, derived from section sizes alone.
///
/// The layout is normative (see CACHE_FILE.md §3): writer and reader share
/// this function, so overlapping, reordered or padded-out sections are
/// rejected on read. A zero-length trailing section may start at `file_bytes`.
struct SectionLayout {
    genes_table_offset: usize,
    barcodes_table_offset: usize,
    col_ptr_offset: usize,
    col_ptr_bytes: usize,
    row_idx_offset: usize,
    row_idx_bytes: usize,
    values_u32_offset: usize,
    values_u32_bytes: usize,
    /// Offset of the block table, 0 when there are no blocks.
    blocks_table_offset: usize,
    /// Payload range of every block, in table order.
    blocks: Vec<Range<usize>>,
    file_bytes: usize,
}

fn canonical_layout(
    path: &Path,
    n_cells: usize,
    nnz: usize,
    genes_table_bytes: usize,
    barcodes_table_bytes: usize,
    block_sizes: &[usize],
) -> Result<SectionLayout, SharedCacheError> {
    let overflow = || format_error(path, "section layout overflows usize");
    let next = |offset: usize, len: usize| aligned_end(offset, len).ok_or_else(overflow);

    let col_ptr_bytes = n_cells
        .checked_add(1)
        .and_then(|n| n.checked_mul(8))
        .ok_or_else(overflow)?;
    let row_idx_bytes = nnz.checked_mul(4).ok_or_else(overflow)?;
    let values_u32_bytes = row_idx_bytes;

    let genes_table_offset = next(0, HEADER_SIZE)?;
    let barcodes_table_offset = next(genes_table_offset, genes_table_bytes)?;
    let col_ptr_offset = next(barcodes_table_offset, barcodes_table_bytes)?;
    let row_idx_offset = next(col_ptr_offset, col_ptr_bytes)?;
    let values_u32_offset = next(row_idx_offset, row_idx_bytes)?;
    let mut file_bytes = values_u32_offset
        .checked_add(values_u32_bytes)
        .ok_or_else(overflow)?;

    let mut blocks_table_offset = 0;
    let mut blocks = Vec::with_capacity(block_sizes.len());
    if !block_sizes.is_empty() {
        blocks_table_offset = next(values_u32_offset, values_u32_bytes)?;
        let table_bytes = block_sizes
            .len()
            .checked_mul(BLOCK_ENTRY_SIZE)
            .ok_or_else(overflow)?;
        let mut cursor = (blocks_table_offset, table_bytes);
        for &size in block_sizes {
            let start = next(cursor.0, cursor.1)?;
            let end = start.checked_add(size).ok_or_else(overflow)?;
            blocks.push(start..end);
            cursor = (start, size);
        }
        file_bytes = cursor.0.checked_add(cursor.1).ok_or_else(overflow)?;
    }

    Ok(SectionLayout {
        genes_table_offset,
        barcodes_table_offset,
        col_ptr_offset,
        col_ptr_bytes,
        row_idx_offset,
        row_idx_bytes,
        values_u32_offset,
        values_u32_bytes,
        blocks_table_offset,
        blocks,
        file_bytes,
    })
}

/// Per-cell and per-gene sums derived from one pass over the CSC arrays.
struct CscStats {
    cell_libsize: Vec<u64>,
    gene_totals: Vec<u64>,
    gene_n_cells: Vec<u32>,
}

/// Validate the canonical CSC invariants and accumulate the summary
/// statistics in the same pass.
///
/// Canonical CSC stores only structural non-zeros: an explicit zero would
/// inflate per-cell "detected genes" derived from `col_ptr` deltas.
fn scan_csc<const STATS: bool>(
    path: &Path,
    col_ptr: &[u64],
    row_idx: &[u32],
    values_u32: &[u32],
    n_genes: usize,
    nnz: usize,
) -> Result<CscStats, SharedCacheError> {
    if col_ptr.is_empty() {
        return Err(format_error(path, "col_ptr must not be empty"));
    }
    if col_ptr[0] != 0 {
        return Err(format_error(path, "col_ptr[0] must be 0"));
    }
    if *col_ptr.last().unwrap_or(&0) != nnz as u64 {
        return Err(format_error(path, "col_ptr[n_cells] must equal nnz"));
    }
    if row_idx.len() != nnz || values_u32.len() != nnz {
        return Err(format_error(
            path,
            "row_idx and values_u32 must have nnz entries",
        ));
    }

    let n_cells = col_ptr.len() - 1;
    let mut stats = CscStats {
        cell_libsize: Vec::with_capacity(if STATS { n_cells } else { 0 }),
        gene_totals: vec![0u64; if STATS { n_genes } else { 0 }],
        gene_n_cells: vec![0u32; if STATS { n_genes } else { 0 }],
    };

    for obs in 0..n_cells {
        if col_ptr[obs] > col_ptr[obs + 1] {
            return Err(format_error(path, "col_ptr must be monotonic"));
        }
        // col_ptr is monotone and ends at nnz (checked above), so both
        // entries fit in usize once `end <= nnz` holds.
        if col_ptr[obs + 1] > nnz as u64 {
            return Err(format_error(path, "col_ptr entry exceeds nnz"));
        }
        let start = col_ptr[obs] as usize;
        let end = col_ptr[obs + 1] as usize;

        let mut prev: Option<u32> = None;
        let mut libsize = 0u64;
        for (&row, &value) in row_idx[start..end].iter().zip(&values_u32[start..end]) {
            if row as usize >= n_genes {
                return Err(format_error(path, "row_idx out of bounds"));
            }
            if let Some(last) = prev
                && row <= last
            {
                return Err(format_error(
                    path,
                    "row_idx must be strictly increasing inside each column",
                ));
            }
            if value == 0 {
                return Err(format_error(
                    path,
                    "values_u32 must not contain explicit zeros",
                ));
            }
            prev = Some(row);
            if STATS {
                libsize += u64::from(value);
                stats.gene_totals[row as usize] += u64::from(value);
                stats.gene_n_cells[row as usize] += 1;
            }
        }
        if STATS {
            stats.cell_libsize.push(libsize);
        }
    }

    Ok(stats)
}

/// Bounds-check and validate a string table once; returns its byte range so
/// zero-copy views can be rebuilt from it later.
fn validate_table(
    path: &Path,
    bytes: &[u8],
    offset: usize,
    table_bytes: usize,
    expected_count: Option<usize>,
    field_name: &str,
) -> Result<Range<usize>, SharedCacheError> {
    let r = range(path, bytes, offset, table_bytes, field_name)?;
    StringTableView::validate(&bytes[r.clone()], expected_count, field_name)
        .map_err(|m| format_error(path, &m))?;
    Ok(r)
}

fn range(
    path: &Path,
    bytes: &[u8],
    offset: usize,
    len: usize,
    field_name: &str,
) -> Result<Range<usize>, SharedCacheError> {
    check_range(bytes, offset, len, field_name).map_err(|m| format_error(path, &m))
}

pub(crate) fn format_error(path: &Path, message: &str) -> SharedCacheError {
    SharedCacheError::Format {
        path: path.to_path_buf(),
        message: message.to_string(),
    }
}

/// File length as `usize`, failing on hosts that cannot address it.
fn file_len(path: &Path, len: u64) -> Result<usize, SharedCacheError> {
    to_usize(len, "file length").map_err(|m| format_error(path, &m))
}

#[cfg(test)]
mod allocation_tests {
    use super::*;
    #[test]
    fn legacy_scan_checks_entries_without_allocating_totals() {
        let stats = scan_csc::<false>(Path::new("matrix"), &[0, 1], &[0], &[1], 50_000, 1).unwrap();
        assert_eq!(
            stats.cell_libsize.capacity()
                + stats.gene_totals.capacity()
                + stats.gene_n_cells.capacity(),
            0
        );
        assert!(scan_csc::<false>(Path::new("matrix"), &[0, 1], &[0], &[0], 1, 1).is_err());
    }
}
