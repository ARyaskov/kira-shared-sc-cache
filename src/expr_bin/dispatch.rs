use super::{
    ExprBinError, ExprBinMmap, ExprOpenMode, ValueType, counts::ExprCountsMmap, open_dense,
};
use std::path::Path;

/// A validated expression mapping whose value type was selected from the header.
#[derive(Debug)]
pub enum TypedExprMmap {
    /// Floating-point expression values and their transform metadata.
    F32(ExprBinMmap),
    /// Exact integer raw counts.
    U64(ExprCountsMmap),
}

/// Open an immutable expression cache and dispatch on its stored type in one mapping.
pub fn mmap_typed_expr(path: &Path) -> Result<TypedExprMmap, ExprBinError> {
    mmap_typed_expr_with(path, ExprOpenMode::Strict)
}

/// Open an immutable expression cache with the selected validation policy.
///
/// The header decides the result variant, even for an empty matrix.
pub fn mmap_typed_expr_with(
    path: &Path,
    policy: ExprOpenMode,
) -> Result<TypedExprMmap, ExprBinError> {
    let (value_type, mapping) = open_dense(path, None, policy)?;
    Ok(match value_type {
        ValueType::F32 => TypedExprMmap::F32(mapping),
        ValueType::U64 => TypedExprMmap::U64(ExprCountsMmap { inner: mapping }),
    })
}
