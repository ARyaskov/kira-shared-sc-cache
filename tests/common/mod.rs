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
