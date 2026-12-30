use super::{
    ExprBinError, ExprBinMmap, ExprOpenMode, ValueType, counts::ExprCountsMmap, open_dense,
    read_dense_snapshot,
};
use std::path::Path;

/// A validated expression view whose value type was selected from the header.
#[derive(Debug)]
pub enum TypedExprMmap {
    /// Floating-point expression values and their transform metadata.
    F32(ExprBinMmap),
    /// Exact integer raw counts.
    U64(ExprCountsMmap),
}

/// Open an immutable expression cache and dispatch on its stored type in one mapping.
///
/// # Safety
///
/// The caller must prevent in-place changes (including truncation) by any
/// process from opening the file until all views and borrows are dropped.
/// Atomic replacement is allowed. If this cannot be guaranteed, use
/// [`read_typed_expr_snapshot`]. Validation does not enforce immutability.
///
/// ```compile_fail,E0133
/// use kira_shared_sc_cache::expr_bin::mmap_typed_expr;
/// let _ = mmap_typed_expr(std::path::Path::new("input.bin"));
/// ```
pub unsafe fn mmap_typed_expr(path: &Path) -> Result<TypedExprMmap, ExprBinError> {
    // SAFETY: The caller guarantees immutability for the entire mapping.
    unsafe { mmap_typed_expr_with(path, ExprOpenMode::Strict) }
}

/// Open an immutable expression cache with the selected validation policy.
///
/// # Safety
///
/// The caller must prevent in-place changes (including truncation) by any
/// process from opening the file until all views and borrows are dropped.
/// Atomic replacement is allowed. If this cannot be guaranteed, use
/// [`read_typed_expr_snapshot`]. Validation does not enforce immutability.
pub unsafe fn mmap_typed_expr_with(
    path: &Path,
    policy: ExprOpenMode,
) -> Result<TypedExprMmap, ExprBinError> {
    // SAFETY: The caller guarantees immutability for the entire mapping.
    unsafe { open_dense(path, None, policy) }.map(wrap)
}

/// Read and strictly validate a private snapshot with the header's value type.
///
/// No file mapping is held. Later changes to the source leave the view intact.
pub fn read_typed_expr_snapshot(path: &Path) -> Result<TypedExprMmap, ExprBinError> {
    read_dense_snapshot(path, None).map(wrap)
}

fn wrap((value_type, mapping): (ValueType, ExprBinMmap)) -> TypedExprMmap {
    match value_type {
        ValueType::F32 => TypedExprMmap::F32(mapping),
        ValueType::U64 => TypedExprMmap::U64(ExprCountsMmap { inner: mapping }),
    }
}
