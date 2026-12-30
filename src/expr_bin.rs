//! `expr.bin`: dense `genes x samples` `f32` matrix with a transform
//! descriptor and optional axis names. See CACHE_FILE.md §6.

use std::fs::File;
use std::io::BufWriter;
use std::ops::Range;
use std::path::{Path, PathBuf};

use memmap2::Mmap;
use thiserror::Error;

use crate::atomic::replace_atomically;
use crate::bytes::{
    ALIGNMENT, ZERO_PAD, check_range, le_bytes, read_f32, read_u32, read_u64, section_slice,
    to_usize, write_at, write_f32, write_u32, write_u64,
};
use crate::crc64::{Crc64Ecma, crc64_ecma};
use crate::string_table::{StringTableView, encode_string_table};

pub mod counts;

const MAGIC: &[u8; 8] = b"KIRAMTX\0";
/// Format version written by this crate.
const VERSION: u32 = 2;
/// Legacy header: magic, version, genes, samples, flags.
const HEADER_LEN_V1: usize = 24;
/// Current header, padded to two section boundaries.
const HEADER_LEN_V2: usize = 128;
const HAS_IDS: u32 = 1 << 8;
const MODE_MASK: u32 = 0xFF;

const WRITE_BUF: usize = 1 << 20;

/// What one column (sample) of the matrix represents.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Default)]
pub enum ExprCacheMode {
    /// Not recorded.
    #[default]
    Unknown,
    /// One column per sample / library (pseudo-bulk).
    Sample,
    /// One column per cluster.
    Cluster,
    /// One column per cell.
    Cell,
}

impl ExprCacheMode {
    fn to_flags(self) -> u32 {
        match self {
            Self::Unknown => 0,
            Self::Sample => 1,
            Self::Cluster => 2,
            Self::Cell => 3,
        }
    }

    fn from_flags(flags: u32) -> Option<Self> {
        match flags & MODE_MASK {
            0 => Some(Self::Unknown),
            1 => Some(Self::Sample),
            2 => Some(Self::Cluster),
            3 => Some(Self::Cell),
            _ => None,
        }
    }
}

/// Family of transformation applied to the stored values.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Default)]
#[repr(u32)]
pub enum ExprTransformKind {
    /// Not recorded (legacy files, or producer did not say).
    #[default]
    Unknown = 0,
    /// Nonnegative observed integer counts, possibly summed over cells.
    RawCounts = 1,
    /// Counts divided by a per-column size factor and multiplied by
    /// `scale_factor` (e.g. CPM, CP10K); no log.
    SizeFactorNormalized = 2,
    /// `log_base(x_normalized + pseudocount)` with `x_normalized` as above
    /// (e.g. `ln(1 + CP10K)`).
    LogNormalized = 3,
    /// Centered / scaled values (e.g. per-gene z-scores); not comparable
    /// across files.
    Scaled = 4,
    /// Nonnegative untransformed abundance estimates, including fractional values.
    EstimatedCounts = 5,
}

impl ExprTransformKind {
    fn from_u32(v: u32) -> Option<Self> {
        match v {
            0 => Some(Self::Unknown),
            1 => Some(Self::RawCounts),
            2 => Some(Self::SizeFactorNormalized),
            3 => Some(Self::LogNormalized),
            4 => Some(Self::Scaled),
            5 => Some(Self::EstimatedCounts),
            _ => None,
        }
    }
}

/// Logarithm base of a [`ExprTransformKind::LogNormalized`] transform.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Default)]
#[repr(u32)]
pub enum LogBase {
    /// No logarithm applied.
    #[default]
    None = 0,
    /// Natural logarithm (`ln`).
    Natural = 1,
    /// Base-2 logarithm.
    Log2 = 2,
    /// Base-10 logarithm.
    Log10 = 10,
}

impl LogBase {
    fn from_u32(v: u32) -> Option<Self> {
        match v {
            0 => Some(Self::None),
            1 => Some(Self::Natural),
            2 => Some(Self::Log2),
            10 => Some(Self::Log10),
            _ => None,
        }
    }
}

/// Full description of how the stored values were derived from counts.
///
/// Recording it lets a consumer refuse to log-normalize twice or to compare
/// CPM with CP10K values, two silent errors that corrupt downstream scores.
#[derive(Debug, Copy, Clone, PartialEq, Default)]
pub struct ExprTransform {
    /// Transformation family.
    pub kind: ExprTransformKind,
    /// Target column sum after size-factor normalization (1e4 for CP10K,
    /// 1e6 for CPM). `0` means "size factors without a fixed target" or
    /// not applicable.
    pub scale_factor: f32,
    /// Constant added before the logarithm (`1` for `log1p`).
    pub pseudocount: f32,
    /// Logarithm base; `None` unless `kind` is `LogNormalized`.
    pub log_base: LogBase,
}

impl ExprTransform {
    /// Transform not recorded (what legacy files report).
    pub const UNKNOWN: Self = Self {
        kind: ExprTransformKind::Unknown,
        scale_factor: 0.0,
        pseudocount: 0.0,
        log_base: LogBase::None,
    };

    /// Untransformed counts. Use the integer format in [`counts`]
    /// when aggregating counts that may exceed the exact integer range of `f32`.
    pub const RAW_COUNTS: Self = Self {
        kind: ExprTransformKind::RawCounts,
        scale_factor: 0.0,
        pseudocount: 0.0,
        log_base: LogBase::None,
    };

    /// Natural log of one plus counts scaled to 10,000 per column.
    /// This is Seurat's default LogNormalize. For Scanpy, select
    /// `target_sum=1e4` explicitly before applying `log1p`.
    pub const LOG1P_CP10K: Self = Self {
        kind: ExprTransformKind::LogNormalized,
        scale_factor: 1e4,
        pseudocount: 1.0,
        log_base: LogBase::Natural,
    };

    /// `ln(1 + 1e6 * count / column_sum)`.
    pub const LOG1P_CPM: Self = Self {
        kind: ExprTransformKind::LogNormalized,
        scale_factor: 1e6,
        pseudocount: 1.0,
        log_base: LogBase::Natural,
    };

    /// Nonnegative untransformed count estimates, including fractional values.
    pub const ESTIMATED_COUNTS: Self = Self {
        kind: ExprTransformKind::EstimatedCounts,
        ..Self::UNKNOWN
    };

    /// Internal consistency of the descriptor.
    fn validate(&self) -> Result<(), String> {
        let finite_non_negative = |v: f32, what: &str| {
            if !v.is_finite() || v < 0.0 {
                Err(format!("transform {what} must be finite and non-negative"))
            } else {
                Ok(())
            }
        };
        finite_non_negative(self.scale_factor, "scale_factor")?;
        finite_non_negative(self.pseudocount, "pseudocount")?;
        let no_log = self.log_base == LogBase::None && self.pseudocount == 0.0;
        match self.kind {
            ExprTransformKind::Unknown
            | ExprTransformKind::RawCounts
            | ExprTransformKind::EstimatedCounts
            | ExprTransformKind::Scaled => {
                if self.scale_factor != 0.0 || !no_log {
                    return Err(format!(
                        "transform kind {:?} takes no scale_factor, pseudocount or log_base",
                        self.kind
                    ));
                }
            }
            ExprTransformKind::SizeFactorNormalized => {
                if !no_log {
                    return Err("SizeFactorNormalized takes no pseudocount or log_base".to_string());
                }
            }
            ExprTransformKind::LogNormalized => {
                if self.log_base == LogBase::None {
                    return Err("LogNormalized requires a log_base".to_string());
                }
            }
        }
        Ok(())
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

/// Memory-mapped, validated view of an `expr.bin` file.
#[derive(Debug)]
pub struct ExprBinMmap {
    validation: crate::organelle_bin::ValidationStatus,
    mmap: Mmap,
    version: u32,
    genes: usize,
    samples: usize,
    mode: ExprCacheMode,
    transform: ExprTransform,
    values_range: Range<usize>,
    gene_names_table: Option<Range<usize>>,
    sample_names_table: Option<Range<usize>>,
    feature_ids_table: Option<Range<usize>>,
    data_crc64: Option<u64>,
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

    /// On-disk format version (1 = legacy, 2 = current).
    pub fn version(&self) -> u32 {
        self.version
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

    /// Transform descriptor; `ExprTransform::UNKNOWN` for legacy files.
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

    /// Recorded payload checksum. Consult `validation_status()` for verification; `None` for legacy version 1 files.
    pub fn data_crc64(&self) -> Option<u64> {
        self.data_crc64
    }

    /// The dense row-major buffer, `genes * samples` entries.
    pub fn values(&self) -> &[f32] {
        // SAFETY: the range was validated on open, starts on a 4-byte
        // boundary (24 for v1, 128 for v2) and is genes * samples * 4 long.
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

/// Write a matrix with unknown mode and transform; see
/// [`write_expr_bin_with_metadata`].
pub fn write_expr_bin(
    path: &Path,
    genes: usize,
    samples: usize,
    values: &[f32],
) -> Result<(), ExprBinError> {
    write_expr_bin_with_mode(path, genes, samples, values, ExprCacheMode::Unknown)
}

/// Write a matrix with the given mode and an unknown transform; see
/// [`write_expr_bin_with_metadata`].
pub fn write_expr_bin_with_mode(
    path: &Path,
    genes: usize,
    samples: usize,
    values: &[f32],
    mode: ExprCacheMode,
) -> Result<(), ExprBinError> {
    write_expr_bin_with_metadata(
        path,
        &ExprBinWriteInput {
            genes,
            samples,
            values,
            mode,
            ..Default::default()
        },
    )
}

/// Canonical placement of the v2 sections.
struct Layout {
    values_bytes: usize,
    gene_names_offset: usize,
    sample_names_offset: usize,
    feature_ids_offset: usize,
    file_bytes: usize,
}

fn canonical_layout(
    path: &Path,
    values_len: usize,
    value_width: usize,
    gene_names_bytes: Option<usize>,
    sample_names_bytes: Option<usize>,
    feature_ids_bytes: Option<usize>,
) -> Result<Layout, ExprBinError> {
    let overflow = || format_error(path, "section layout overflows usize");
    let values_bytes = values_len.checked_mul(value_width).ok_or_else(overflow)?;
    let mut end = HEADER_LEN_V2
        .checked_add(values_bytes)
        .ok_or_else(overflow)?;
    let mut place = |bytes: Option<usize>| -> Result<usize, ExprBinError> {
        match bytes {
            None => Ok(0),
            Some(len) => {
                let offset = end
                    .checked_next_multiple_of(ALIGNMENT)
                    .ok_or_else(overflow)?;
                end = offset.checked_add(len).ok_or_else(overflow)?;
                Ok(offset)
            }
        }
    };
    let gene_names_offset = place(gene_names_bytes)?;
    let sample_names_offset = place(sample_names_bytes)?;
    let feature_ids_offset = place(feature_ids_bytes)?;
    Ok(Layout {
        feature_ids_offset,
        values_bytes,
        gene_names_offset,
        sample_names_offset,
        file_bytes: end,
    })
}

/// Validate `input` and write it atomically to `path` as format version 2.
pub fn write_expr_bin_with_metadata(
    path: &Path,
    input: &ExprBinWriteInput<'_>,
) -> Result<(), ExprBinError> {
    write_expr_bin_with_ids(path, input, None)
}
/// Write expression values with an optional independent stable row axis.
pub fn write_expr_bin_with_ids(
    path: &Path,
    input: &ExprBinWriteInput<'_>,
    feature_ids: Option<&[String]>,
) -> Result<(), ExprBinError> {
    validate_values(path, input.values, input.transform.kind)?;
    write_dense(
        path,
        DenseInput {
            feature_ids,
            genes: input.genes,
            samples: input.samples,
            values: DenseValues::Float(input.values),
            mode: input.mode,
            transform: input.transform,
            gene_names: input.gene_names,
            sample_names: input.sample_names,
        },
    )
}

#[derive(Clone, Copy)]
enum DenseValues<'a> {
    Float(&'a [f32]),
    Counts(&'a [u64]),
}

impl<'a> DenseValues<'a> {
    fn len(self) -> usize {
        match self {
            Self::Float(values) => values.len(),
            Self::Counts(values) => values.len(),
        }
    }

    fn version(self) -> u32 {
        match self {
            Self::Float(_) => VERSION,
            Self::Counts(_) => counts::VERSION,
        }
    }

    fn bytes(self) -> &'a [u8] {
        match self {
            Self::Float(values) => le_bytes(values),
            Self::Counts(values) => le_bytes(values),
        }
    }
}

struct DenseInput<'a> {
    feature_ids: Option<&'a [String]>,
    genes: usize,
    samples: usize,
    values: DenseValues<'a>,
    mode: ExprCacheMode,
    transform: ExprTransform,
    gene_names: Option<&'a [String]>,
    sample_names: Option<&'a [String]>,
}

fn value_width(version: u32) -> usize {
    if version == counts::VERSION { 8 } else { 4 }
}

fn write_dense(path: &Path, input: DenseInput<'_>) -> Result<(), ExprBinError> {
    let expected_values_len =
        input
            .genes
            .checked_mul(input.samples)
            .ok_or_else(|| ExprBinError::SizeMismatch {
                path: path.to_path_buf(),
                expected: usize::MAX,
                actual: input.values.len(),
            })?;
    if input.values.len() != expected_values_len {
        return Err(ExprBinError::SizeMismatch {
            path: path.to_path_buf(),
            expected: expected_values_len,
            actual: input.values.len(),
        });
    }
    let genes = u32::try_from(input.genes)
        .map_err(|_| format_error(path, "genes exceeds the u32 range of the header"))?;
    let samples = u32::try_from(input.samples)
        .map_err(|_| format_error(path, "samples exceeds the u32 range of the header"))?;
    input
        .transform
        .validate()
        .map_err(|m| format_error(path, m))?;

    let ids = input
        .feature_ids
        .map(|names| {
            if names.len() != input.genes {
                return Err(format_error(path, "feature ID count does not match genes"));
            }
            validate_unique(path, names.iter().map(String::as_str))?;
            encode_string_table(names).map_err(|e| format_error(path, e))
        })
        .transpose()?;
    let gene_names = match input.gene_names {
        Some(names) => {
            if names.len() != input.genes {
                return Err(format_error(path, "gene_names length must equal genes"));
            }
            Some(encode_string_table(names).map_err(|m| format_error(path, m))?)
        }
        None => None,
    };
    let sample_names = match input.sample_names {
        Some(names) => {
            if names.len() != input.samples {
                return Err(format_error(path, "sample_names length must equal samples"));
            }
            validate_unique(path, names.iter().map(String::as_str))?;
            Some(encode_string_table(names).map_err(|m| format_error(path, m))?)
        }
        None => None,
    };
    let layout = canonical_layout(
        path,
        input.values.len(),
        value_width(input.values.version()),
        gene_names.as_ref().map(Vec::len),
        sample_names.as_ref().map(Vec::len),
        ids.as_ref().map(Vec::len),
    )?;

    replace_atomically(
        path,
        |tmp| {
            write_file(
                tmp,
                path,
                &input,
                genes,
                samples,
                gene_names.as_deref(),
                sample_names.as_deref(),
                ids.as_deref(),
                &layout,
            )
        },
        |source| ExprBinError::Io {
            path: path.to_path_buf(),
            source,
        },
    )
}

#[allow(clippy::too_many_arguments)]
fn write_file(
    file: File,
    path: &Path,
    input: &DenseInput<'_>,
    genes: u32,
    samples: u32,
    gene_names: Option<&[u8]>,
    sample_names: Option<&[u8]>,
    ids: Option<&[u8]>,
    layout: &Layout,
) -> Result<(), ExprBinError> {
    let io = |source| ExprBinError::Io {
        path: path.to_path_buf(),
        source,
    };
    file.set_len(layout.file_bytes as u64).map_err(io)?;
    let mut writer = BufWriter::with_capacity(WRITE_BUF, file);
    let mut hasher = Crc64Ecma::new();

    let mut sections: Vec<(usize, &[u8])> = vec![(HEADER_LEN_V2, input.values.bytes())];
    if let Some(table) = gene_names {
        sections.push((layout.gene_names_offset, table));
    }
    if let Some(table) = sample_names {
        sections.push((layout.sample_names_offset, table));
    }
    if let Some(table) = ids {
        sections.push((layout.feature_ids_offset, table));
    }
    let mut cursor = HEADER_LEN_V2;
    for (offset, bytes) in sections {
        debug_assert!(offset >= cursor && offset - cursor < ALIGNMENT);
        hasher.update(&ZERO_PAD[..offset - cursor]);
        hasher.update(bytes);
        write_at(&mut writer, offset, bytes).map_err(io)?;
        cursor = offset + bytes.len();
    }
    debug_assert_eq!(cursor, layout.file_bytes);
    let data_crc64 = hasher.finalize();

    let mut header = [0u8; HEADER_LEN_V2];
    header[..8].copy_from_slice(MAGIC);
    write_u32(&mut header, 8, input.values.version());
    write_u32(&mut header, 12, genes);
    write_u32(&mut header, 16, samples);
    write_u32(
        &mut header,
        20,
        input.mode.to_flags() | if ids.is_some() { HAS_IDS } else { 0 },
    );
    if let Some(table) = ids {
        write_u64(&mut header, 112, layout.feature_ids_offset as u64);
        write_u64(&mut header, 120, table.len() as u64);
    }
    write_u32(&mut header, 24, input.transform.kind as u32);
    write_u32(&mut header, 28, input.transform.log_base as u32);
    write_f32(&mut header, 32, input.transform.scale_factor);
    write_f32(&mut header, 36, input.transform.pseudocount);
    write_u64(&mut header, 40, HEADER_LEN_V2 as u64);
    write_u64(&mut header, 48, layout.values_bytes as u64);
    write_u64(&mut header, 56, layout.gene_names_offset as u64);
    write_u64(&mut header, 64, gene_names.map_or(0, |t| t.len()) as u64);
    write_u64(&mut header, 72, layout.sample_names_offset as u64);
    write_u64(&mut header, 80, sample_names.map_or(0, |t| t.len()) as u64);
    write_u64(&mut header, 88, layout.file_bytes as u64);
    write_u64(&mut header, 96, data_crc64);
    let header_crc64 = crc64_ecma(&header);
    write_u64(&mut header, 104, header_crc64);
    write_at(&mut writer, 0, &header).map_err(io)?;

    let file = writer.into_inner().map_err(|err| io(err.into_error()))?;
    file.sync_all().map_err(io)
}

/// Map and fully validate an `expr.bin` file (version 1 or 2).
pub fn mmap_expr_bin(path: &Path) -> Result<ExprBinMmap, ExprBinError> {
    mmap_expr_bin_with(path, ExprOpenMode::Strict)
}
/// Policy for modern expression files. Legacy files always receive full validation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ExprOpenMode {
    /// Verify all values, identities and the payload checksum.
    #[default]
    Strict,
    /// Check structure and header only. Use only with immutable, previously verified input.
    Trusted,
}
/// Map with an explicit validation policy. Keep the underlying file immutable.
pub fn mmap_expr_bin_with(path: &Path, policy: ExprOpenMode) -> Result<ExprBinMmap, ExprBinError> {
    let mmap = map_dense_file(path)?;
    match read_u32(&mmap, 8) {
        1 => open_v1(path, mmap),
        VERSION => open_modern(path, mmap, VERSION, policy),
        version => Err(ExprBinError::UnsupportedVersion {
            path: path.to_path_buf(),
            version,
        }),
    }
}

fn map_dense_file(path: &Path) -> Result<Mmap, ExprBinError> {
    let io = |source| ExprBinError::Io {
        path: path.to_path_buf(),
        source,
    };
    let file = File::open(path).map_err(io)?;
    let metadata = file.metadata().map_err(io)?;
    if metadata.len() < HEADER_LEN_V1 as u64 {
        return Err(ExprBinError::Truncated {
            path: path.to_path_buf(),
        });
    }

    // SAFETY: read-only mapping; producers replace the file atomically.
    let mmap = unsafe { Mmap::map(&file).map_err(io)? };
    #[cfg(unix)]
    {
        let _ = mmap.advise(memmap2::Advice::Sequential);
    }

    if &mmap[..8] != MAGIC {
        return Err(ExprBinError::InvalidMagic {
            path: path.to_path_buf(),
        });
    }
    Ok(mmap)
}

/// Legacy layout: 24-byte header followed directly by the values; no
/// checksum, no transform, no names.
fn open_v1(path: &Path, mmap: Mmap) -> Result<ExprBinMmap, ExprBinError> {
    let header = &mmap[..HEADER_LEN_V1];
    let genes = read_u32(header, 12) as usize;
    let samples = read_u32(header, 16) as usize;
    let flags = read_u32(header, 20);
    let mode = ExprCacheMode::from_flags(flags).unwrap_or(ExprCacheMode::Unknown);

    let values_len = genes
        .checked_mul(samples)
        .ok_or_else(|| ExprBinError::SizeMismatch {
            path: path.to_path_buf(),
            expected: usize::MAX,
            actual: mmap.len(),
        })?;
    let expected_bytes = values_len
        .checked_mul(4)
        .and_then(|size| HEADER_LEN_V1.checked_add(size))
        .ok_or_else(|| format_error(path, "legacy expression layout overflows usize"))?;
    if expected_bytes != mmap.len() {
        return Err(ExprBinError::SizeMismatch {
            path: path.to_path_buf(),
            expected: expected_bytes,
            actual: mmap.len(),
        });
    }

    // SAFETY: the legacy header is aligned and the exact element count was checked.
    let values = unsafe { section_slice::<f32>(&mmap, &(HEADER_LEN_V1..expected_bytes)) };
    validate_finite(path, values)?;
    Ok(ExprBinMmap {
        mmap,
        version: 1,
        validation: crate::organelle_bin::ValidationStatus {
            checksum_verified: false,
            content_verified: true,
        },
        genes,
        samples,
        mode,
        transform: ExprTransform::UNKNOWN,
        values_range: HEADER_LEN_V1..expected_bytes,
        gene_names_table: None,
        sample_names_table: None,
        feature_ids_table: None,
        data_crc64: None,
    })
}

fn open_modern(
    path: &Path,
    mmap: Mmap,
    version: u32,
    policy: ExprOpenMode,
) -> Result<ExprBinMmap, ExprBinError> {
    if mmap.len() < HEADER_LEN_V2 {
        return Err(ExprBinError::Truncated {
            path: path.to_path_buf(),
        });
    }
    let header = &mmap[..HEADER_LEN_V2];

    let expected_header_crc = read_u64(header, 104);
    let mut signed = [0u8; HEADER_LEN_V2];
    signed.copy_from_slice(header);
    signed[104..112].fill(0);
    if crc64_ecma(&signed) != expected_header_crc {
        return Err(format_error(path, "header_crc64 mismatch"));
    }
    if read_u32(header, 20) & HAS_IDS == 0 && header[112..].iter().any(|&b| b != 0) {
        return Err(format_error(path, "reserved header bytes must be zero"));
    }

    let genes = read_u32(header, 12) as usize;
    let samples = read_u32(header, 16) as usize;
    let flags = read_u32(header, 20);
    if flags & !(MODE_MASK | HAS_IDS) != 0 {
        return Err(format_error(path, "unknown flag bits set"));
    }
    let mode = ExprCacheMode::from_flags(flags)
        .ok_or_else(|| format_error(path, "unknown expression cache mode"))?;
    let transform = ExprTransform {
        kind: ExprTransformKind::from_u32(read_u32(header, 24))
            .ok_or_else(|| format_error(path, "unknown transform kind"))?,
        log_base: LogBase::from_u32(read_u32(header, 28))
            .ok_or_else(|| format_error(path, "unknown log base"))?,
        scale_factor: read_f32(header, 32),
        pseudocount: read_f32(header, 36),
    };
    transform.validate().map_err(|m| format_error(path, m))?;
    if version == counts::VERSION && transform != ExprTransform::RAW_COUNTS {
        return Err(format_error(
            path,
            "integer expression files require raw counts",
        ));
    }

    let field = |offset: usize, what: &str| -> Result<usize, ExprBinError> {
        to_usize(read_u64(header, offset), what).map_err(|m| format_error(path, m))
    };
    let values_offset = field(40, "values_offset")?;
    let values_bytes = field(48, "values_bytes")?;
    let gene_names_offset = field(56, "gene_names_offset")?;
    let gene_names_bytes = field(64, "gene_names_bytes")?;
    let sample_names_offset = field(72, "sample_names_offset")?;
    let sample_names_bytes = field(80, "sample_names_bytes")?;
    let ids_offset = field(112, "feature_ids_offset")?;
    let ids_bytes = field(120, "feature_ids_bytes")?;
    if (flags & HAS_IDS != 0) != (ids_bytes != 0) {
        return Err(format_error(path, "feature ID flag and size disagree"));
    }
    let file_bytes = field(88, "file_bytes")?;

    let values_len = genes
        .checked_mul(samples)
        .ok_or_else(|| format_error(path, "genes * samples overflows usize"))?;
    let layout = canonical_layout(
        path,
        values_len,
        value_width(version),
        (gene_names_bytes != 0).then_some(gene_names_bytes),
        (sample_names_bytes != 0).then_some(sample_names_bytes),
        (ids_bytes != 0).then_some(ids_bytes),
    )?;
    let declared = [
        ("feature_ids", ids_offset, layout.feature_ids_offset),
        ("values", values_offset, HEADER_LEN_V2),
        ("gene_names", gene_names_offset, layout.gene_names_offset),
        (
            "sample_names",
            sample_names_offset,
            layout.sample_names_offset,
        ),
    ];
    for (name, actual, expected) in declared {
        if actual != expected {
            return Err(format_error(
                path,
                format!("{name} offset {actual} violates canonical layout (expected {expected})"),
            ));
        }
    }
    if values_bytes != layout.values_bytes {
        return Err(format_error(
            path,
            "values_bytes does not match genes * samples",
        ));
    }
    if file_bytes != layout.file_bytes || file_bytes != mmap.len() {
        return Err(ExprBinError::SizeMismatch {
            path: path.to_path_buf(),
            expected: layout.file_bytes,
            actual: mmap.len(),
        });
    }

    let expected_data_crc = read_u64(header, 96);
    let strict = policy == ExprOpenMode::Strict;
    let values_range = check_range(&mmap, HEADER_LEN_V2, values_bytes, "values")
        .map_err(|m| format_error(path, m))?;
    crate::crc64::checked_payload(
        &mmap[HEADER_LEN_V2..],
        strict.then_some(expected_data_crc),
        version == VERSION,
        || format_error(path, "data_crc64 mismatch"),
        || {
            if strict && version == VERSION {
                // SAFETY: aligned offset and exact float byte count checked above.
                let values = unsafe { section_slice::<f32>(&mmap, &values_range) };
                validate_values(path, values, transform.kind)?;
            }
            Ok(())
        },
    )?;
    let table = |offset: usize, bytes: usize, count: usize, name: &str| {
        if bytes == 0 {
            return Ok(None);
        }
        let r = check_range(&mmap, offset, bytes, name).map_err(|m| format_error(path, m))?;
        StringTableView::validate(&mmap[r.clone()], Some(count), name)
            .map_err(|m| format_error(path, m))?;
        Ok(Some(r))
    };
    let feature_ids_table = table(ids_offset, ids_bytes, genes, "feature_ids")?;
    if strict && let Some(r) = &feature_ids_table {
        validate_unique(
            path,
            StringTableView::from_validated(&mmap[r.clone()]).iter(),
        )?;
    }
    let gene_names_table = table(gene_names_offset, gene_names_bytes, genes, "gene_names")?;
    let sample_names_table = table(
        sample_names_offset,
        sample_names_bytes,
        samples,
        "sample_names",
    )?;
    if strict && let Some(r) = &sample_names_table {
        let names = StringTableView::from_validated(&mmap[r.clone()]);
        validate_unique(path, names.iter())?;
    }

    Ok(ExprBinMmap {
        mmap,
        version,
        genes,
        samples,
        mode,
        transform,
        values_range,
        gene_names_table,
        feature_ids_table,
        sample_names_table,
        data_crc64: Some(expected_data_crc),
        validation: crate::organelle_bin::ValidationStatus {
            checksum_verified: strict,
            content_verified: strict,
        },
    })
}

fn validate_values(
    path: &Path,
    values: &[f32],
    kind: ExprTransformKind,
) -> Result<(), ExprBinError> {
    const MAX_EXACT_COUNT: f32 = 16_777_216.0;
    let (valid, message) = match kind {
        ExprTransformKind::RawCounts => (
            values
                .iter()
                .all(|v| (0.0..=MAX_EXACT_COUNT).contains(v) && v.fract() == 0.0),
            "raw counts must be finite nonnegative integers up to 2^24; use the u64 count format for larger counts",
        ),
        ExprTransformKind::EstimatedCounts | ExprTransformKind::SizeFactorNormalized => (
            values.iter().all(|v| v.is_finite() && *v >= 0.0),
            "count estimates and size-factor normalized values must be finite and nonnegative",
        ),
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
