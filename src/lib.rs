#![doc = include_str!("../README.md")]
#![warn(missing_docs)]
#![deny(unsafe_op_in_unsafe_fn)]

pub(crate) mod atomic;
mod backing;
pub mod blocks;
pub(crate) mod bytes;
pub mod crc64;
pub mod expr_bin;
pub mod naming;
pub mod organelle_bin;
pub mod string_table;
mod timing;
pub use timing::WriteTimings;

pub use blocks::{
    BlockKind, Layer, LayerDtype, LayerInput, LayerMeta, LayerValues, MatrixState, Provenance,
    SourceFile,
};
pub use crc64::{Crc64Ecma, crc64_ecma};
pub use expr_bin::{
    ExprBinError, ExprBinMmap, ExprBinWriteInput, ExprCacheMode, ExprTransform, ExprTransformKind,
    LogBase, mmap_expr_bin, read_expr_bin_snapshot, write_expr_bin, write_expr_bin_with_metadata,
    write_expr_bin_with_mode,
};
pub use naming::{SHARED_CACHE_BASENAME, resolve_shared_cache_filename};
pub use organelle_bin::{
    AccessPattern, SharedCacheError, SharedCacheHeader, SharedCacheMmap, SharedCacheOpenOptions,
    SharedCacheOwned, SharedCacheWriteInput, mmap_shared_cache, mmap_shared_cache_with,
    read_shared_cache_header, read_shared_cache_owned, read_shared_cache_snapshot,
    validate_dimensions, write_shared_cache, write_shared_cache_timed,
    write_shared_cache_with_profile,
};
pub use string_table::StringTableView;
pub mod layers;
pub mod modality;
pub mod owned;
pub use owned::{OwnedLayer, SharedCacheOwnedFull, read_shared_cache_owned_full};
