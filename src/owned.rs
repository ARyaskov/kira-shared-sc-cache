//! Lossless transfers of known KORG metadata, with an explicit projection for base-only callers.
use crate::organelle_bin::format_error;
use crate::{
    Layer, LayerInput, LayerValues, Provenance, SharedCacheError, SharedCacheMmap,
    SharedCacheOwned, SharedCacheWriteInput, read_shared_cache_snapshot, write_shared_cache,
};
use std::path::Path;

/// A detached layer in the exact order of the base matrix.
#[derive(Debug, Clone, PartialEq)]
pub enum OwnedLayer {
    /// Integral layer values.
    U32(Vec<u32>),
    /// Finite floating-point values.
    F32(Vec<f32>),
}

/// A complete editable matrix. Derived statistics are recomputed at write time.
#[derive(Debug, Clone)]
pub struct SharedCacheOwnedFull {
    /// Original axes and matrix.
    pub base: SharedCacheOwned,
    /// Stable row identifiers.
    pub feature_ids: Option<Vec<String>>,
    /// Assay names in row order.
    pub feature_types: Option<Vec<String>>,
    /// Upstream metadata, including user-defined keys.
    pub provenance: Option<Provenance>,
    /// Named layers in canonical order.
    pub layers: Vec<(String, OwnedLayer)>,
}
impl SharedCacheMmap {
    /// Detach a content-validated matrix. Refuse a lossy downgrade of future blocks.
    pub fn to_owned_full(&self, path: &Path) -> Result<SharedCacheOwnedFull, SharedCacheError> {
        if !self.validation_status().content_verified {
            return Err(format_error(
                path,
                "full export requires content validation",
            ));
        }
        if !self.unknown_block_kinds().is_empty() {
            return Err(format_error(
                path,
                "full export would discard unknown blocks",
            ));
        }
        Ok(SharedCacheOwnedFull {
            base: self.copy_base(path),
            feature_ids: self.feature_ids().map(|v| v.to_vec()),
            feature_types: self.feature_types().map(|v| v.to_vec()),
            provenance: self.provenance().cloned(),
            layers: self
                .layers()
                .map(|meta| {
                    let data = match self.layer(&meta.name).expect("validated layer index") {
                        LayerValues::U32(v) => OwnedLayer::U32(v.to_vec()),
                        LayerValues::F32(v) => OwnedLayer::F32(v.to_vec()),
                    };
                    (meta.name.clone(), data)
                })
                .collect(),
        })
    }
}
/// Read and detach all known blocks through [`read_shared_cache_snapshot`].
pub fn read_shared_cache_owned_full(path: &Path) -> Result<SharedCacheOwnedFull, SharedCacheError> {
    read_shared_cache_snapshot(path)?.to_owned_full(path)
}
impl SharedCacheOwnedFull {
    /// Validate the edited matrix and atomically publish it.
    pub fn write(&self, path: &Path) -> Result<(), SharedCacheError> {
        let b = &self.base;
        if b.n_genes != b.genes.len() as u64
            || b.n_cells != b.barcodes.len() as u64
            || b.nnz != b.row_idx.len() as u64
        {
            return Err(format_error(
                path,
                "owned dimensions disagree with the matrix",
            ));
        }
        let layers: Vec<_> = self
            .layers
            .iter()
            .map(|(name, v)| Layer {
                name,
                values: match v {
                    OwnedLayer::U32(x) => LayerInput::U32(x),
                    OwnedLayer::F32(x) => LayerInput::F32(x),
                },
            })
            .collect();
        write_shared_cache(
            path,
            &SharedCacheWriteInput {
                genes: &b.genes,
                barcodes: &b.barcodes,
                col_ptr: &b.col_ptr,
                row_idx: &b.row_idx,
                values_u32: &b.values_u32,
                feature_ids: self.feature_ids.as_deref(),
                feature_types: self.feature_types.as_deref(),
                provenance: self.provenance.as_ref(),
                layers: &layers,
            },
        )
    }
}
