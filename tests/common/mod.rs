//! Shared test helpers: self-cleaning temporary paths.
#![allow(dead_code)]

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

static COUNTER: AtomicU64 = AtomicU64::new(0);

/// A path inside the OS temp directory that is removed (file or directory)
/// when dropped, so failing tests do not leave artefacts behind.
pub struct TempPath(PathBuf);

impl TempPath {
    fn unique(prefix: &str, label: &str, suffix: &str) -> Self {
        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let n = COUNTER.fetch_add(1, Ordering::Relaxed);
        Self(std::env::temp_dir().join(format!(
            "{prefix}_{label}_{}_{ts}_{n}{suffix}",
            std::process::id()
        )))
    }

    /// A fresh file path (the file is not created).
    pub fn file(prefix: &str, label: &str) -> Self {
        Self::unique(prefix, label, ".bin")
    }

    /// A fresh, created, empty directory.
    pub fn dir(prefix: &str, label: &str) -> Self {
        let p = Self::unique(prefix, label, "");
        std::fs::create_dir_all(&p.0).unwrap();
        p
    }

    pub fn join(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl std::ops::Deref for TempPath {
    type Target = Path;

    fn deref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<Path> for TempPath {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

impl Drop for TempPath {
    fn drop(&mut self) {
        if self.0.is_dir() {
            let _ = std::fs::remove_dir_all(&self.0);
        } else {
            let _ = std::fs::remove_file(&self.0);
        }
    }
}

// These test-only adapters are exclusive to private fixtures. Tests finish
// every in-place edit before mapping and use atomic replacement for live views.
use kira_shared_sc_cache::{
    ExprBinError, ExprBinMmap, SharedCacheError, SharedCacheMmap, SharedCacheOpenOptions,
    expr_bin::{ExprOpenMode, TypedExprMmap, counts::ExprCountsMmap},
};

pub fn mmap_shared_cache(path: &Path) -> Result<SharedCacheMmap, SharedCacheError> {
    // SAFETY: Only immutable test fixtures are passed to this adapter.
    unsafe { kira_shared_sc_cache::mmap_shared_cache(path) }
}

pub fn mmap_shared_cache_with(
    path: &Path,
    policy: &SharedCacheOpenOptions,
) -> Result<SharedCacheMmap, SharedCacheError> {
    // SAFETY: Only immutable test fixtures are passed to this adapter.
    unsafe { kira_shared_sc_cache::mmap_shared_cache_with(path, policy) }
}

pub fn mmap_expr_bin(path: &Path) -> Result<ExprBinMmap, ExprBinError> {
    // SAFETY: Only immutable test fixtures are passed to this adapter.
    unsafe { kira_shared_sc_cache::expr_bin::mmap_expr_bin(path) }
}

pub fn mmap_expr_bin_with(path: &Path, policy: ExprOpenMode) -> Result<ExprBinMmap, ExprBinError> {
    // SAFETY: Only immutable test fixtures are passed to this adapter.
    unsafe { kira_shared_sc_cache::expr_bin::mmap_expr_bin_with(path, policy) }
}

pub fn mmap_expr_counts(path: &Path) -> Result<ExprCountsMmap, ExprBinError> {
    // SAFETY: Only immutable test fixtures are passed to this adapter.
    unsafe { kira_shared_sc_cache::expr_bin::counts::mmap_expr_counts(path) }
}

pub fn mmap_expr_counts_with(
    path: &Path,
    policy: ExprOpenMode,
) -> Result<ExprCountsMmap, ExprBinError> {
    // SAFETY: Only immutable test fixtures are passed to this adapter.
    unsafe { kira_shared_sc_cache::expr_bin::counts::mmap_expr_counts_with(path, policy) }
}

pub fn mmap_typed_expr(path: &Path) -> Result<TypedExprMmap, ExprBinError> {
    // SAFETY: Only immutable test fixtures are passed to this adapter.
    unsafe { kira_shared_sc_cache::expr_bin::mmap_typed_expr(path) }
}

pub fn mmap_typed_expr_with(
    path: &Path,
    policy: ExprOpenMode,
) -> Result<TypedExprMmap, ExprBinError> {
    // SAFETY: Only immutable test fixtures are passed to this adapter.
    unsafe { kira_shared_sc_cache::expr_bin::mmap_typed_expr_with(path, policy) }
}
