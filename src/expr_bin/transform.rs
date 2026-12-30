use super::MODE_MASK;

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
    pub(super) fn to_flags(self) -> u32 {
        match self {
            Self::Unknown => 0,
            Self::Sample => 1,
            Self::Cluster => 2,
            Self::Cell => 3,
        }
    }

    pub(super) fn from_flags(flags: u32) -> Option<Self> {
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
    /// The producer did not record a transform.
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
    pub(super) fn from_u32(v: u32) -> Option<Self> {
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
    pub(super) fn from_u32(v: u32) -> Option<Self> {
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
    /// Transform not recorded.
    pub const UNKNOWN: Self = Self {
        kind: ExprTransformKind::Unknown,
        scale_factor: 0.0,
        pseudocount: 0.0,
        log_base: LogBase::None,
    };

    /// Untransformed counts. Use the integer format in [`super::counts`]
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

    // A positive scale denotes a fixed target column sum. Compute bounds
    // once per matrix, allowing one f32 step for rounded logarithms.
    pub(super) fn log_bounds(self) -> Result<(f32, f32), &'static str> {
        let log: fn(f64) -> f64 = match self.log_base {
            LogBase::Natural => f64::ln,
            LogBase::Log2 => f64::log2,
            LogBase::Log10 => f64::log10,
            LogBase::None => return Err("LogNormalized requires a log_base"),
        };
        let p = f64::from(self.pseudocount);
        let min = if p == 0.0 {
            f32::NEG_INFINITY
        } else if p == 1.0 {
            0.0
        } else {
            (log(p) as f32).next_down()
        };
        let max = if self.scale_factor == 0.0 {
            f32::INFINITY
        } else {
            (log(p + f64::from(self.scale_factor)) as f32).next_up()
        };
        Ok((min, max))
    }

    /// Internal consistency of the descriptor.
    pub(super) fn validate(&self) -> Result<(), String> {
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
