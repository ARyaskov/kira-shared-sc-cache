//! `kira-organelle.bin`: shared CSC count-matrix cache (see CACHE_FILE.md).

mod layout;
mod reader;
mod statistics;
mod writer;

use layout::{SectionLayout, canonical_layout, parse_header};
pub use reader::{mmap_shared_cache, mmap_shared_cache_with};
use statistics::{CscStats, scan_csc};
pub use writer::write_shared_cache;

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
    /// A statistics block has a different size from its declared axis.
    #[error(
        "{block} block length disagrees with the axis size in {path:?}: {bytes} bytes for {entries} entries"
    )]
    StatisticsLength {
        /// Source file.
        path: PathBuf,
        /// Statistics block name.
        block: &'static str,
        /// Declared axis size.
        entries: usize,
        /// Stored payload size.
        bytes: usize,
    },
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
    name: &'static str,
) -> Result<&'a [T], SharedCacheError> {
    if count.checked_mul(std::mem::size_of::<T>()) != Some(r.len()) {
        return Err(SharedCacheError::StatisticsLength {
            path: path.to_path_buf(),
            block: name,
            entries: count,
            bytes: r.len(),
        });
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
