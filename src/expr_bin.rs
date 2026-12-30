//! `expr.bin`: dense row-major `genes x samples` matrix with `f32` values or
//! exact `u64` counts, a transform descriptor and optional axis names.
//! See CACHE_FILE.md §6.

mod dispatch;
pub use dispatch::{
    TypedExprMmap, mmap_typed_expr, mmap_typed_expr_with, read_typed_expr_snapshot,
};

mod layout;
mod normalization;
mod reader;
mod transform;
mod writer;

use layout::{Layout, canonical_layout};
pub use normalization::NormalizationError;
pub use reader::{ExprOpenMode, mmap_expr_bin, mmap_expr_bin_with, read_expr_bin_snapshot};
use reader::{open_dense, read_dense_snapshot};
pub use transform::{ExprCacheMode, ExprTransform, ExprTransformKind, LogBase};
use writer::{DenseInput, DenseValues, write_dense};
pub use writer::{
    write_expr_bin, write_expr_bin_with_ids, write_expr_bin_with_metadata, write_expr_bin_with_mode,
};

use std::fs::File;
use std::io::BufWriter;
use std::ops::Range;
use std::path::{Path, PathBuf};

use memmap2::Mmap;
use thiserror::Error;

use crate::atomic::replace_atomically;
use crate::backing::CacheBytes;
use crate::bytes::{
    ALIGNMENT, ZERO_PAD, check_range, le_bytes, read_f32, read_u32, read_u64, section_slice,
    to_usize, write_at, write_f32, write_u32, write_u64,
};
use crate::crc64::{Crc64Ecma, crc64_ecma};
use crate::string_table::{StringTableView, encode_string_table};

pub mod counts;

const MAGIC: &[u8; 8] = b"KIRAMTX\0";
/// Format version written by this crate.
const VERSION: u32 = 1;
/// Header padded to two section boundaries.
const HEADER_LEN: usize = 128;
const HAS_IDS: u32 = 1 << 8;
const U64_COUNTS: u32 = 1 << 9;
const MODE_MASK: u32 = 0xFF;

const WRITE_BUF: usize = 1 << 20;

#[derive(Clone, Copy, PartialEq, Eq)]
enum ValueType {
    F32,
    U64,
}

impl ValueType {
    fn width(self) -> usize {
        match self {
            Self::F32 => 4,
            Self::U64 => 8,
        }
    }

    fn flag(self) -> u32 {
        match self {
            Self::F32 => 0,
            Self::U64 => U64_COUNTS,
        }
    }
}

/// Errors of the `expr.bin` reader and writer.
#[derive(Debug, Error)]
pub enum ExprBinError {
    /// The operating system refused a read, write, map or rename.
    #[error("I/O error reading {path:?}: {source}")]
    Io {
        /// Cache path the operation targeted.
        path: PathBuf,
        /// Underlying OS error.
        source: std::io::Error,
    },
    /// The file does not start with the `expr.bin` magic.
    #[error("invalid expr magic in {path:?}")]
    InvalidMagic {
        /// Cache path.
        path: PathBuf,
    },
    /// The file declares a version this crate cannot read.
    #[error("unsupported expr version {version} in {path:?}")]
    UnsupportedVersion {
        /// Cache path.
        path: PathBuf,
        /// Version found in the header.
        version: u32,
    },
    /// The file is shorter than its header.
    #[error("truncated expr cache {path:?}")]
    Truncated {
        /// Cache path.
        path: PathBuf,
    },
    /// Dimensions and byte counts disagree (on write: `values.len()` is not
    /// `genes * samples`; on read: the file size does not match the header).
    #[error("size mismatch in {path:?}: expected {expected} bytes, got {actual}")]
    SizeMismatch {
        /// Cache path.
        path: PathBuf,
        /// Size implied by the dimensions.
        expected: usize,
        /// Size actually present.
        actual: usize,
    },
    /// Any other violation of the format contract.
    #[error("expr cache format error in {path:?}: {message}")]
    Format {
        /// Cache path.
        path: PathBuf,
        /// What was violated.
        message: String,
    },
}

fn format_error(path: &Path, message: impl Into<String>) -> ExprBinError {
    ExprBinError::Format {
        path: path.to_path_buf(),
        message: message.into(),
    }
}

/// Input for [`write_expr_bin_with_metadata`].
#[derive(Debug, Clone, Copy, Default)]
pub struct ExprBinWriteInput<'a> {
    /// Number of rows.
    pub genes: usize,
    /// Number of columns.
    pub samples: usize,
    /// Row-major `genes x samples`, every value finite.
    pub values: &'a [f32],
    /// What a column represents.
    pub mode: ExprCacheMode,
    /// How the values were derived from counts.
    pub transform: ExprTransform,
    /// One name per row (gene). Optional.
    pub gene_names: Option<&'a [String]>,
    /// One name per column (sample / cluster / cell). Optional; must be
    /// unique when present.
    pub sample_names: Option<&'a [String]>,
}

/// Validated floating-point expression backed by a file mapping or a snapshot.
///
/// Mapped views require an immutable backing file. See [`mmap_expr_bin`] and
/// [`read_expr_bin_snapshot`].
#[derive(Debug)]
pub struct ExprBinMmap {
    validation: crate::organelle_bin::ValidationStatus,
    mmap: CacheBytes,
    genes: usize,
    samples: usize,
    mode: ExprCacheMode,
    transform: ExprTransform,
    values_range: Range<usize>,
    gene_names_table: Option<Range<usize>>,
    sample_names_table: Option<Range<usize>>,
    feature_ids_table: Option<Range<usize>>,
    data_crc64: u64,
}

impl ExprBinMmap {
    /// Checks completed by this mapping.
    pub fn validation_status(&self) -> crate::organelle_bin::ValidationStatus {
        self.validation
    }
    /// Stable identifiers, independent of possibly repeated display names.
    pub fn feature_ids(&self) -> Option<StringTableView<'_>> {
        self.feature_ids_table
            .as_ref()
            .map(|r| StringTableView::from_validated(&self.mmap[r.clone()]))
    }

    /// On-disk format version.
    pub fn version(&self) -> u32 {
        VERSION
    }

    /// Number of rows.
    pub fn genes(&self) -> usize {
        self.genes
    }

    /// Number of columns.
    pub fn samples(&self) -> usize {
        self.samples
    }

    /// What a column represents.
    pub fn mode(&self) -> ExprCacheMode {
        self.mode
    }

    /// Descriptor for the transformation recorded by the producer.
    pub fn transform(&self) -> ExprTransform {
        self.transform
    }

    /// Row names, if recorded. Zero-copy view; `.to_vec()` for owned strings.
    pub fn gene_names(&self) -> Option<StringTableView<'_>> {
        self.gene_names_table
            .as_ref()
            .map(|r| StringTableView::from_validated(&self.mmap[r.clone()]))
    }

    /// Column names, if recorded, unique. Zero-copy view.
    pub fn sample_names(&self) -> Option<StringTableView<'_>> {
        self.sample_names_table
            .as_ref()
            .map(|r| StringTableView::from_validated(&self.mmap[r.clone()]))
    }

    /// Recorded payload checksum. This format always records one.
    /// Consult `validation_status()` for verification.
    pub fn data_crc64(&self) -> Option<u64> {
        Some(self.data_crc64)
    }

    /// The dense row-major buffer, `genes * samples` entries.
    pub fn values(&self) -> &[f32] {
        // SAFETY: the range was validated on open, starts on a 4-byte
        // boundary at offset 128 and is genes * samples * 4 bytes long.
        unsafe { section_slice::<f32>(&self.mmap, &self.values_range) }
    }

    /// Value at (`gene`, `sample`). Panics when out of range.
    #[inline]
    pub fn get(&self, gene: usize, sample: usize) -> f32 {
        assert!(
            gene < self.genes && sample < self.samples,
            "index out of range"
        );
        self.values()[gene * self.samples + sample]
    }
}

fn validate_values(
    path: &Path,
    values: &[f32],
    transform: ExprTransform,
) -> Result<(), ExprBinError> {
    const MAX_EXACT_COUNT: f32 = 16_777_216.0;
    let (valid, message) = match transform.kind {
        ExprTransformKind::RawCounts => (
            values
                .iter()
                .all(|v| (0.0..=MAX_EXACT_COUNT).contains(v) && v.fract() == 0.0),
            "raw counts must be finite nonnegative integers up to 2^24; use the u64 count format for larger counts",
        ),
        ExprTransformKind::EstimatedCounts => (
            values.iter().all(|&v| v.is_finite() && v >= 0.0),
            "count estimates must be finite and nonnegative",
        ),
        ExprTransformKind::SizeFactorNormalized => {
            let max = if transform.scale_factor > 0.0 {
                transform.scale_factor.next_up()
            } else {
                f32::INFINITY
            };
            (
                values
                    .iter()
                    .all(|&v| v.is_finite() && v >= 0.0 && v <= max),
                "size-factor normalized value outside the declared transform range",
            )
        }
        ExprTransformKind::LogNormalized => {
            let (min, max) = transform.log_bounds().map_err(|m| format_error(path, m))?;
            (
                values
                    .iter()
                    .all(|&v| v.is_finite() && v >= min && v <= max),
                "log-normalized value outside the declared transform range",
            )
        }
        _ => return validate_finite(path, values),
    };
    if valid {
        Ok(())
    } else {
        Err(format_error(path, message))
    }
}

/// Expression values must be finite: NaN or infinities would silently
/// poison every downstream aggregate.
fn validate_finite(path: &Path, values: &[f32]) -> Result<(), ExprBinError> {
    if values.iter().any(|v| !v.is_finite()) {
        return Err(format_error(path, "values must be finite"));
    }
    Ok(())
}

/// Column names are join keys and must be unique.
fn validate_unique<'a>(
    path: &Path,
    names: impl ExactSizeIterator<Item = &'a str>,
) -> Result<(), ExprBinError> {
    let mut seen = std::collections::HashSet::with_capacity(names.len());
    for n in names {
        if n.trim().is_empty() {
            return Err(format_error(path, "blank expression axis key"));
        }
        if !seen.insert(n) {
            return Err(format_error(
                path,
                format!("axis keys must be unique: duplicate {n:?}"),
            ));
        }
    }
    Ok(())
}
