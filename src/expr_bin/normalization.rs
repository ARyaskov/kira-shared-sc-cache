//! Optional column-level validation of declared normalization targets.

use super::{ExprBinMmap, ExprTransform, ExprTransformKind, LogBase};
use thiserror::Error;

/// Failure to verify the fixed normalization target of an expression matrix.
#[derive(Debug, Error)]
pub enum NormalizationError {
    /// A trusted view has not checked the value domain.
    #[error("column validation requires a content-verified expression view")]
    Unverified,
    /// The descriptor has no fixed normalization target.
    #[error("the expression transform does not declare a fixed normalization target")]
    NoFixedTarget,
    /// The sum of a column exceeds the declared target after rounding allowances.
    #[error("normalized column {column} exceeds target {target}: lower bound {lower_sum}")]
    ColumnExceedsTarget {
        /// Zero-based column index in the stored sample order.
        column: usize,
        /// Declared normalization target.
        target: f64,
        /// Conservative lower bound on the sum in linear units.
        lower_sum: f64,
    },
}

impl ExprBinMmap {
    /// Check that each column is compatible with a fixed normalization target.
    ///
    /// Undo logarithms and subtract the pseudocount before summing. Values
    /// are allowed one downward `f32` step before conversion so ordinary
    /// rounding of stored values does not cause a rejection. Empty libraries
    /// and subsets of features may sum to less than the target.
    ///
    /// This opt-in scan requires a content-verified view and a positive fixed
    /// target. It checks the total of stored features and cannot establish
    /// which features the producer used to compute the original denominator.
    pub fn validate_normalized_columns(&self) -> Result<(), NormalizationError> {
        if !self.validation_status().content_verified {
            return Err(NormalizationError::Unverified);
        }
        let transform = self.transform();
        if transform.scale_factor <= 0.0 {
            return Err(NormalizationError::NoFixedTarget);
        }
        let target = f64::from(transform.scale_factor);
        let lower_bound = match transform.kind {
            ExprTransformKind::SizeFactorNormalized => LowerBound::Linear,
            ExprTransformKind::LogNormalized => LowerBound::logarithmic(transform),
            _ => return Err(NormalizationError::NoFixedTarget),
        };
        // The empty-axis representation can declare many columns without
        // occupying payload bytes. Avoid any per-column allocation here.
        if self.values().is_empty() {
            return Ok(());
        }

        let mut sums = vec![(0.0, 0.0); self.samples()];
        for row in self.values().chunks_exact(self.samples()) {
            for ((sum, compensation), &value) in sums.iter_mut().zip(row) {
                // Compensated f64 accumulation controls the numerical error
                // when very small and large normalized values are mixed.
                let term = lower_bound.linear_value(value) - *compensation;
                let next = *sum + term;
                *compensation = (next - *sum) - term;
                *sum = next;
            }
        }
        // Account for f64 error in the inverse transform and accumulation.
        let limit = target * (1.0 + 8.0 * f64::EPSILON);
        for (column, (lower_sum, _)) in sums.into_iter().enumerate() {
            if lower_sum > limit {
                return Err(NormalizationError::ColumnExceedsTarget {
                    column,
                    target,
                    lower_sum,
                });
            }
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
enum LowerBound {
    Linear,
    Log {
        ln_base: f64,
        pseudocount: f64,
        ln_pseudocount: f64,
    },
}

impl LowerBound {
    fn logarithmic(transform: ExprTransform) -> Self {
        let ln_base = match transform.log_base {
            LogBase::Natural => 1.0,
            LogBase::Log2 => std::f64::consts::LN_2,
            LogBase::Log10 => std::f64::consts::LN_10,
            LogBase::None => unreachable!("content-verified logarithmic transform has a base"),
        };
        let pseudocount = f64::from(transform.pseudocount);
        Self::Log {
            ln_base,
            pseudocount,
            ln_pseudocount: pseudocount.ln(),
        }
    }

    fn linear_value(self, stored: f32) -> f64 {
        let lower = f64::from(stored.next_down());
        let value = match self {
            Self::Linear => lower,
            Self::Log {
                ln_base,
                pseudocount: 0.0,
                ..
            } => (lower * ln_base).exp(),
            Self::Log {
                ln_base,
                pseudocount,
                ln_pseudocount,
            } => pseudocount * (lower * ln_base - ln_pseudocount).exp_m1(),
        };
        value.max(0.0)
    }
}
