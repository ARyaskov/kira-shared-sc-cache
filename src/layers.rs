//! Scientific validation of named layers and conversion from independent CSC.
//!
//! KORG 1.2 stores layers on the base matrix's sparse support. A layer from
//! an external format can instead have its own coordinates. Use [`CscLayer`]
//! to hold its own CSC arrays, then project with [`CscLayer::align_to`] when
//! both axes have been aligned and every nonzero fits. If projection fails,
//! the independent arrays remain available to a format that supports them,
//! such as AnnData. KORG 1.2 cannot serialize those extra coordinates.
//!
//! Use [`validate_layer_profile`] when reporting or exporting named RNA
//! velocity or ambient-corrected layers. A partition check is appropriate
//! only for layers produced by a quantifier that defines them as disjoint
//! components of the same count matrix.

use crate::{Layer, LayerInput, LayerValues, SharedCacheMmap};

const VELOCITY_LAYERS: [&str; 3] = ["spliced", "unspliced", "ambiguous"];

/// Select whether RNA velocity layers must partition the raw counts.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum VelocityPolicy {
    /// Check data types of reserved layers without assuming a shared quantifier.
    #[default]
    ValidateTypes,
    /// Also require all three velocity layers and check their sum against raw counts.
    ///
    /// Use this only when the producer defines these categories as a partition
    /// of the same raw counts, with the same cells and features.
    RequireRawCountPartition,
}

/// Invalid scientific layer data or a failed conversion to shared CSC support.
#[derive(Debug, PartialEq, Eq, thiserror::Error)]
pub enum LayerError {
    /// The reserved name requires a different element type.
    #[error("layer {name:?} requires {expected} values")]
    Dtype {
        /// Reserved layer name.
        name: String,
        /// Required element type.
        expected: &'static str,
    },
    /// A floating-point value is invalid for the layer.
    #[error("layer {name:?} has an invalid value at position {position}")]
    InvalidValue {
        /// Affected layer name.
        name: String,
        /// Offset in the layer's values array.
        position: usize,
    },
    /// A requested partition check requires a layer that is absent.
    #[error("velocity partition requires the {0:?} layer")]
    MissingVelocityLayer(&'static str),
    /// The layer sum does not match the raw value at a shared CSC position.
    #[error("velocity sum {actual} differs from raw count {expected} at CSC position {position}")]
    VelocityMismatch {
        /// Position in the raw counts array.
        position: usize,
        /// Raw count.
        expected: u32,
        /// Exact sum of the three velocity counts.
        actual: u64,
    },
    /// The supplied array dimensions or sparse indices are invalid.
    #[error("invalid CSC structure: {0}")]
    InvalidCsc(&'static str),
    /// The supplied layer name is invalid.
    #[error("layer name must be 1 to 32 UTF-8 bytes without NUL")]
    InvalidName,
    /// Layer and main matrix dimensions differ.
    #[error("layer shape {layer:?} differs from main matrix shape {main:?}")]
    ShapeMismatch {
        /// Layer shape as (features, cells).
        layer: (usize, usize),
        /// Main matrix shape as (features, cells).
        main: (usize, usize),
    },
    /// A nonzero layer coordinate cannot be encoded on the main CSC support.
    #[error("layer {name:?} contains a nonzero outside the main CSC support at ({row}, {column})")]
    OutsideSupport {
        /// Affected layer name.
        name: String,
        /// Feature index, zero based.
        row: u32,
        /// Cell index, zero based.
        column: usize,
    },
}

/// Check the scientific types and value domains of reserved layers.
///
/// Custom names remain available for tool-specific quantities. By default
/// the absence of a reserved layer is permitted. A partition check opts
/// into an additional interpretation that depends on producer provenance.
pub fn validate_layer_profile(
    cache: &SharedCacheMmap,
    policy: VelocityPolicy,
) -> Result<(), LayerError> {
    let velocity = VELOCITY_LAYERS.map(|name| cache.layer(name));
    let mut partition = [&[][..]; 3];
    for (i, (name, layer)) in VELOCITY_LAYERS.into_iter().zip(velocity).enumerate() {
        match layer {
            Some(LayerValues::U32(values)) => partition[i] = values,
            Some(LayerValues::F32(values)) => {
                validate_values(name, LayerInput::F32(values))?;
            }
            None if policy == VelocityPolicy::RequireRawCountPartition => {
                return Err(LayerError::MissingVelocityLayer(name));
            }
            None => {}
        }
    }
    if let Some(values) = cache.layer("ambient_corrected") {
        let values = match values {
            LayerValues::U32(v) => LayerInput::U32(v),
            LayerValues::F32(v) => LayerInput::F32(v),
        };
        validate_values("ambient_corrected", values)?;
    }

    if policy == VelocityPolicy::RequireRawCountPartition {
        let [spliced, unspliced, ambiguous] = partition;
        for (position, (((&expected, &s), &u), &a)) in cache
            .values_u32()
            .iter()
            .zip(spliced)
            .zip(unspliced)
            .zip(ambiguous)
            .enumerate()
        {
            let actual = u64::from(s) + u64::from(u) + u64::from(a);
            if actual != u64::from(expected) {
                return Err(LayerError::VelocityMismatch {
                    position,
                    expected,
                    actual,
                });
            }
        }
    }
    Ok(())
}

fn validate_values(name: &str, values: LayerInput<'_>) -> Result<(), LayerError> {
    let dtype_error = |expected| LayerError::Dtype {
        name: name.into(),
        expected,
    };
    match values {
        LayerInput::F32(_) if VELOCITY_LAYERS.contains(&name) => Err(dtype_error("u32")),
        LayerInput::U32(_) if name == "ambient_corrected" => Err(dtype_error("f32")),
        LayerInput::F32(values) => {
            if let Some(position) = values.iter().position(|value| {
                !value.is_finite() || (name == "ambient_corrected" && *value < 0.0)
            }) {
                return Err(LayerError::InvalidValue {
                    name: name.into(),
                    position,
                });
            }
            Ok(())
        }
        LayerInput::U32(_) => Ok(()),
    }
}

/// A borrowed layer on its own CSC support, including nonzeros absent from the base.
///
/// The axes are features by cells. The caller must first align both axis labels
/// with the target matrix. Shape alone cannot establish identity or order.
#[derive(Debug, Clone, Copy)]
pub struct CscLayer<'a> {
    name: &'a str,
    shape: (usize, usize),
    col_ptr: &'a [u64],
    row_idx: &'a [u32],
    values: LayerInput<'a>,
}

impl<'a> CscLayer<'a> {
    /// Validate and retain a layer's coordinates and typed values without copying.
    ///
    /// Explicit zero values are accepted. Row indices must increase strictly
    /// within each column, so the meaning of duplicate coordinates is explicit.
    pub fn new(
        name: &'a str,
        shape: (usize, usize),
        col_ptr: &'a [u64],
        row_idx: &'a [u32],
        values: LayerInput<'a>,
    ) -> Result<Self, LayerError> {
        if name.is_empty() || name.len() > 32 || name.contains('\0') {
            return Err(LayerError::InvalidName);
        }
        let len = match values {
            LayerInput::U32(v) => v.len(),
            LayerInput::F32(v) => v.len(),
        };
        if row_idx.len() != len {
            return Err(LayerError::InvalidCsc("row and value lengths differ"));
        }
        validate_csc(shape, col_ptr, row_idx)?;
        validate_values(name, values)?;
        Ok(Self {
            name,
            shape,
            col_ptr,
            row_idx,
            values,
        })
    }

    /// Name of the layer.
    pub fn name(&self) -> &'a str {
        self.name
    }

    /// Dimensions as (features, cells).
    pub fn shape(&self) -> (usize, usize) {
        self.shape
    }

    /// Offsets of column boundaries into the layer's own index and value arrays.
    pub fn col_ptr(&self) -> &'a [u64] {
        self.col_ptr
    }

    /// Feature indices on the layer's own support.
    pub fn row_idx(&self) -> &'a [u32] {
        self.row_idx
    }

    /// Values in CSC order on the layer's own support.
    pub fn values(&self) -> LayerInput<'a> {
        self.values
    }

    /// Expand this layer onto the base matrix's support, inserting zeros as needed.
    ///
    /// If a nonzero lies outside the base support, the error reports its
    /// coordinate and the original independent layer remains usable.
    pub fn align_to(&self, base: &SharedCacheMmap) -> Result<AlignedLayer<'a>, LayerError> {
        let shape = (base.n_genes(), base.n_cells());
        if self.shape != shape {
            return Err(LayerError::ShapeMismatch {
                layer: self.shape,
                main: shape,
            });
        }
        // This also covers readers that opened the base in trusted mode.
        validate_csc(shape, base.col_ptr(), base.row_idx())?;
        let values = match self.values {
            LayerInput::U32(values) => AlignedValues::U32(self.align_values(base, values)?),
            LayerInput::F32(values) => AlignedValues::F32(self.align_values(base, values)?),
        };
        Ok(AlignedLayer {
            name: self.name,
            values,
        })
    }

    fn align_values<T: Copy + Default + PartialEq>(
        &self,
        base: &SharedCacheMmap,
        values: &[T],
    ) -> Result<Vec<T>, LayerError> {
        let rows = base.row_idx();
        let mut aligned = vec![T::default(); rows.len()];
        for (column, (source, target)) in self
            .col_ptr
            .windows(2)
            .zip(base.col_ptr().windows(2))
            .enumerate()
        {
            // Both boundary arrays were checked against their index lengths.
            let start = source[0] as usize;
            let end = source[1] as usize;
            let mut cursor = target[0] as usize;
            let target_end = target[1] as usize;
            for (&row, &value) in self.row_idx[start..end].iter().zip(&values[start..end]) {
                if value == T::default() {
                    continue;
                }
                while cursor < target_end && rows[cursor] < row {
                    cursor += 1;
                }
                if cursor == target_end || rows[cursor] != row {
                    return Err(LayerError::OutsideSupport {
                        name: self.name.into(),
                        row,
                        column,
                    });
                }
                aligned[cursor] = value;
            }
        }
        Ok(aligned)
    }
}

/// Owned layer values aligned to one base matrix's CSC support.
#[derive(Debug)]
pub struct AlignedLayer<'a> {
    name: &'a str,
    values: AlignedValues,
}

#[derive(Debug)]
enum AlignedValues {
    U32(Vec<u32>),
    F32(Vec<f32>),
}

impl AlignedLayer<'_> {
    /// Borrow a layer suitable for the writer of the same base matrix.
    pub fn as_layer(&self) -> Layer<'_> {
        let values = match &self.values {
            AlignedValues::U32(values) => LayerInput::U32(values),
            AlignedValues::F32(values) => LayerInput::F32(values),
        };
        Layer {
            name: self.name,
            values,
        }
    }
}

fn validate_csc(
    (features, cells): (usize, usize),
    col_ptr: &[u64],
    row_idx: &[u32],
) -> Result<(), LayerError> {
    if cells.checked_add(1) != Some(col_ptr.len())
        || col_ptr.first() != Some(&0)
        || col_ptr.last() != Some(&(row_idx.len() as u64))
    {
        return Err(LayerError::InvalidCsc(
            "column pointers do not match shape or indices",
        ));
    }
    for column in col_ptr.windows(2) {
        let start = column[0];
        let end = column[1];
        if start > end || end > row_idx.len() as u64 {
            return Err(LayerError::InvalidCsc("invalid column boundaries"));
        }
        let rows = &row_idx[start as usize..end as usize];
        if rows.last().is_some_and(|&last| last as usize >= features)
            || rows.windows(2).any(|pair| pair[0] >= pair[1])
        {
            return Err(LayerError::InvalidCsc(
                "row indices must be in bounds and strictly sorted",
            ));
        }
    }
    Ok(())
}
