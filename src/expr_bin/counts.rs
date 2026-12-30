//! Exact, nonnegative integer expression matrices for observed and pseudobulk counts.

use std::path::Path;

use super::{
    DenseInput, DenseValues, ExprBinError, ExprBinMmap, ExprCacheMode, ExprTransform,
    StringTableView, ValueType, open_dense, read_dense_snapshot, section_slice, write_dense,
};

/// Input for [`write_expr_counts`].
#[derive(Debug, Clone, Copy, Default)]
pub struct ExprCountsWriteInput<'a> {
    /// Number of rows.
    pub genes: usize,
    /// Number of columns.
    pub samples: usize,
    /// Observed counts in row-major order, with one entry per gene and sample pair.
    pub values: &'a [u64],
    /// Whether columns are samples, cells or clusters.
    pub mode: ExprCacheMode,
    /// Optional row labels. These may include repeated display symbols.
    pub gene_names: Option<&'a [String]>,
    /// Optional unique column labels.
    pub sample_names: Option<&'a [String]>,
}

/// Validated integer expression backed by a file mapping or a snapshot.
///
/// Mapped views require an immutable backing file. See [`mmap_expr_counts`]
/// and [`read_expr_counts_snapshot`].
#[derive(Debug)]
pub struct ExprCountsMmap {
    // Internal metadata and byte ranges are shared with float expression files.
    // The float accessor is never used with this mapping.
    pub(super) inner: ExprBinMmap,
}

impl ExprCountsMmap {
    /// Checks completed by the reader.
    pub fn validation_status(&self) -> crate::organelle_bin::ValidationStatus {
        self.inner.validation_status()
    }
    /// Stable row identifiers when present.
    pub fn feature_ids(&self) -> Option<StringTableView<'_>> {
        self.inner.feature_ids()
    }

    /// Number of rows (genes).
    pub fn genes(&self) -> usize {
        self.inner.genes()
    }

    /// Number of columns (samples, cells or clusters).
    pub fn samples(&self) -> usize {
        self.inner.samples()
    }

    /// What a column represents.
    pub fn mode(&self) -> ExprCacheMode {
        self.inner.mode()
    }

    /// Optional row labels.
    pub fn gene_names(&self) -> Option<StringTableView<'_>> {
        self.inner.gene_names()
    }

    /// Optional column labels.
    pub fn sample_names(&self) -> Option<StringTableView<'_>> {
        self.inner.sample_names()
    }

    /// Borrow the exact integer values in row-major order.
    pub fn values(&self) -> &[u64] {
        // SAFETY: The integer reader validates the range inside the mapping
        // and requires 8 bytes per value beginning at the aligned offset 128.
        unsafe { section_slice::<u64>(&self.inner.mmap, &self.inner.values_range) }
    }

    /// The count at the specified gene and sample, or `None` outside the matrix.
    pub fn get(&self, gene: usize, sample: usize) -> Option<u64> {
        if gene >= self.genes() || sample >= self.samples() {
            return None;
        }
        self.values().get(gene * self.samples() + sample).copied()
    }
}

/// Atomically write a version 1 expression cache with little-endian `u64` counts.
pub fn write_expr_counts(
    path: &Path,
    input: &ExprCountsWriteInput<'_>,
) -> Result<(), ExprBinError> {
    write_expr_counts_with_ids(path, input, None)
}
/// Write integer counts with an optional independent stable row axis.
pub fn write_expr_counts_with_ids(
    path: &Path,
    input: &ExprCountsWriteInput<'_>,
    feature_ids: Option<&[String]>,
) -> Result<(), ExprBinError> {
    write_dense(
        path,
        DenseInput {
            feature_ids,
            genes: input.genes,
            samples: input.samples,
            values: DenseValues::Counts(input.values),
            mode: input.mode,
            transform: ExprTransform::RAW_COUNTS,
            gene_names: input.gene_names,
            sample_names: input.sample_names,
        },
    )
}

/// Map and fully validate an exact integer expression file.
///
/// # Safety
///
/// The caller must prevent in-place changes (including truncation) by any
/// process from opening the file until all views and borrows are dropped.
/// Atomic replacement is allowed. If this cannot be guaranteed, use
/// [`read_expr_counts_snapshot`]. Validation does not enforce immutability.
///
/// ```compile_fail,E0133
/// use kira_shared_sc_cache::expr_bin::counts::mmap_expr_counts;
/// let _ = mmap_expr_counts(std::path::Path::new("input.bin"));
/// ```
pub unsafe fn mmap_expr_counts(path: &Path) -> Result<ExprCountsMmap, ExprBinError> {
    // SAFETY: The caller guarantees immutability for the entire mapping.
    unsafe { mmap_expr_counts_with(path, super::ExprOpenMode::Strict) }
}
/// Map exact counts with the selected validation policy.
///
/// # Safety
///
/// The caller must prevent in-place changes (including truncation) by any
/// process from opening the file until all views and borrows are dropped.
/// Atomic replacement is allowed. If this cannot be guaranteed, use
/// [`read_expr_counts_snapshot`]. Validation does not enforce immutability.
pub unsafe fn mmap_expr_counts_with(
    path: &Path,
    policy: super::ExprOpenMode,
) -> Result<ExprCountsMmap, ExprBinError> {
    Ok(ExprCountsMmap {
        // SAFETY: The caller guarantees immutability for the entire mapping.
        inner: unsafe { open_dense(path, Some(ValueType::U64), policy) }?.1,
    })
}

/// Read and strictly validate exact integer counts in a private snapshot.
///
/// Later changes to the source do not affect the returned view.
pub fn read_expr_counts_snapshot(path: &Path) -> Result<ExprCountsMmap, ExprBinError> {
    Ok(ExprCountsMmap {
        inner: read_dense_snapshot(path, Some(ValueType::U64))?.1,
    })
}
