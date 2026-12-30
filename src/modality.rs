//! Modality-specific summaries. Counts are meaningful only within a declared assay.
use crate::SharedCacheMmap;
use thiserror::Error;

/// A query could not establish the identity or validity of its features.
#[derive(Debug, Error, PartialEq, Eq)]
pub enum ModalityError {
    /// A trusted mapping has not been semantically validated.
    #[error("modality statistics require content validation")]
    Unverified,
    /// A missing annotation must not be interpreted as RNA.
    #[error("feature types were not recorded")]
    MissingTypes,
    /// No rows have this exact feature type.
    #[error("feature type not present: {0}")]
    Unknown(String),
    /// The requested cell does not exist.
    #[error("cell out of bounds")]
    InvalidCell,
}

/// Per-column statistics restricted to one feature type.
#[derive(Debug, PartialEq, Eq)]
pub struct ModalityStats {
    /// Total counts by cell.
    pub libsize: Vec<u64>,
    /// Number of nonzero features by cell.
    pub detected: Vec<u32>,
}
impl SharedCacheMmap {
    /// Return zero-based indices in stored order. Matching is case-sensitive.
    pub fn feature_indices_for(&self, kind: &str) -> Result<Vec<usize>, ModalityError> {
        let types = self.feature_types().ok_or(ModalityError::MissingTypes)?;
        let rows: Vec<_> = types
            .iter()
            .enumerate()
            .filter_map(|(i, t)| (t == kind).then_some(i))
            .collect();
        if rows.is_empty() || kind.trim().is_empty() {
            return Err(ModalityError::Unknown(kind.to_owned()));
        }
        Ok(rows)
    }

    /// Compute both summaries in a single pass. Reuse this object for repeated cell queries.
    pub fn modality_stats(&self, kind: &str) -> Result<ModalityStats, ModalityError> {
        if !self.validation_status().content_verified {
            return Err(ModalityError::Unverified);
        }
        let mut selected = vec![false; self.n_genes()];
        for i in self.feature_indices_for(kind)? {
            selected[i] = true;
        }
        let mut libsize = vec![0u64; self.n_cells()];
        let mut detected = vec![0u32; self.n_cells()];
        let rows = self.row_idx();
        let values = self.values_u32();
        for (cell, w) in self.col_ptr().windows(2).enumerate() {
            for k in w[0] as usize..w[1] as usize {
                if selected[rows[k] as usize] {
                    libsize[cell] += u64::from(values[k]);
                    detected[cell] += 1;
                }
            }
        }
        Ok(ModalityStats { libsize, detected })
    }

    /// Library sizes for one modality, in barcode order.
    pub fn cell_libsize_for(&self, kind: &str) -> Result<Vec<u64>, ModalityError> {
        Ok(self.modality_stats(kind)?.libsize)
    }

    /// Count detections in just one column. Use modality_stats for a complete matrix.
    pub fn cell_n_detected_for(&self, cell: usize, kind: &str) -> Result<usize, ModalityError> {
        if cell >= self.n_cells() {
            return Err(ModalityError::InvalidCell);
        }
        if !self.validation_status().content_verified {
            return Err(ModalityError::Unverified);
        }
        let types = self.feature_types().ok_or(ModalityError::MissingTypes)?;
        if kind.trim().is_empty() || !types.iter().any(|t| t == kind) {
            return Err(ModalityError::Unknown(kind.to_owned()));
        }
        let ptr = self.col_ptr();
        Ok(self.row_idx()[ptr[cell] as usize..ptr[cell + 1] as usize]
            .iter()
            .filter(|&&row| &types[row as usize] == kind)
            .count())
    }
}
