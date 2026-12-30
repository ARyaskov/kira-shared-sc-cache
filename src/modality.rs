//! Modality-specific summaries. Counts are meaningful only within a declared assay.
use crate::SharedCacheMmap;
use std::collections::HashMap;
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

    /// Resolve the assay once for repeated queries. The index belongs to this
    /// validated snapshot and uses one u32 per feature plus distinct labels.
    pub fn modality(&self, kind: &str) -> Result<Modality<'_>, ModalityError> {
        if !self.validation_status().content_verified {
            return Err(ModalityError::Unverified);
        }
        let types = self.feature_types().ok_or(ModalityError::MissingTypes)?;
        let index = self.assays.get_or_init(|| AssayIndex::new(types));
        let code = *index
            .codes
            .get(kind)
            .ok_or_else(|| ModalityError::Unknown(kind.into()))?;
        Ok(Modality {
            cache: self,
            rows: &index.rows,
            code,
        })
    }

    /// Compute both summaries in a single pass through the CSC arrays.
    pub fn modality_stats(&self, kind: &str) -> Result<ModalityStats, ModalityError> {
        Ok(self.modality(kind)?.stats())
    }

    /// Library sizes for one modality, in barcode order.
    pub fn cell_libsize_for(&self, kind: &str) -> Result<Vec<u64>, ModalityError> {
        let assay = self.modality(kind)?;
        Ok((0..self.n_cells())
            .map(|cell| assay.totals(cell).0)
            .collect())
    }

    /// Count detections in one column. Use modality_stats for all columns.
    pub fn cell_n_detected_for(&self, cell: usize, kind: &str) -> Result<usize, ModalityError> {
        if cell >= self.n_cells() {
            return Err(ModalityError::InvalidCell);
        }
        self.modality(kind)?.cell_n_detected(cell)
    }
}

/// Intern repeated assay labels once, independently of row order.
#[derive(Debug)]
pub(crate) struct AssayIndex {
    codes: HashMap<String, u32>,
    rows: Vec<u32>,
}
impl AssayIndex {
    fn new(types: crate::StringTableView<'_>) -> Self {
        let mut codes = HashMap::new();
        let mut rows = Vec::with_capacity(types.len());
        for label in types.iter() {
            let id = match codes.get(label) {
                Some(&id) => id,
                None => {
                    // String table counts are bounded by u32 on disk.
                    let id = codes.len() as u32;
                    codes.insert(label.to_owned(), id);
                    id
                }
            };
            rows.push(id);
        }
        Self { codes, rows }
    }
}

/// Prepared assay restricted to the feature order of one immutable matrix.
#[derive(Debug, Clone, Copy)]
pub struct Modality<'a> {
    cache: &'a SharedCacheMmap,
    rows: &'a [u32],
    code: u32,
}
impl Modality<'_> {
    #[inline]
    fn positions(&self, cell: usize) -> std::ops::Range<usize> {
        let ptr = self.cache.col_ptr();
        ptr[cell] as usize..ptr[cell + 1] as usize
    }
    fn totals(&self, cell: usize) -> (u64, u32) {
        let rows = self.cache.row_idx();
        let counts = self.cache.values_u32();
        let (mut total, mut detected) = (0, 0);
        for k in self.positions(cell) {
            if self.rows[rows[k] as usize] == self.code {
                total += u64::from(counts[k]);
                detected += 1;
            }
        }
        (total, detected)
    }
    /// Library size for one zero-based cell index.
    pub fn cell_libsize(&self, cell: usize) -> Result<u64, ModalityError> {
        if cell >= self.cache.n_cells() {
            return Err(ModalityError::InvalidCell);
        }
        Ok(self.totals(cell).0)
    }
    /// Number of detected features, scanning only this column's row indices.
    pub fn cell_n_detected(&self, cell: usize) -> Result<usize, ModalityError> {
        if cell >= self.cache.n_cells() {
            return Err(ModalityError::InvalidCell);
        }
        Ok(self.cache.row_idx()[self.positions(cell)]
            .iter()
            .filter(|&&row| self.rows[row as usize] == self.code)
            .count())
    }
    /// All cells, in barcode order, including cells without a matching count.
    pub fn stats(&self) -> ModalityStats {
        let (libsize, detected) = (0..self.cache.n_cells())
            .map(|cell| self.totals(cell))
            .unzip();
        ModalityStats { libsize, detected }
    }
}
