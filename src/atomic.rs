//! Atomic file replacement: write a temporary sibling, fsync, rename.

use std::fs::File;
use std::path::{Path, PathBuf};

/// Temporary file next to `path` so that the final `rename` stays on one
/// filesystem and is atomic. `None` when `path` has no file name.
pub(crate) fn temp_sibling_path(path: &Path) -> Option<PathBuf> {
    let name = path.file_name()?;
    let mut tmp_name = std::ffi::OsString::from(".");
    tmp_name.push(name);
    tmp_name.push(format!(".tmp.{}", std::process::id()));
    Some(path.with_file_name(tmp_name))
}

/// Run `write` against a temporary sibling of `path`, then rename it onto
/// `path`. The temporary file is removed on any failure; on success the
/// parent directory is fsynced (unix) so the new entry is durable.
pub(crate) fn replace_atomically<E>(
    path: &Path,
    tmp_path: &Path,
    write: impl FnOnce(&Path) -> Result<(), E>,
    io_error: impl Fn(std::io::Error) -> E,
) -> Result<(), E> {
    let result = write(tmp_path).and_then(|()| std::fs::rename(tmp_path, path).map_err(&io_error));
    if result.is_err() {
        let _ = std::fs::remove_file(tmp_path);
        return result;
    }
    sync_parent_dir(path);
    Ok(())
}

/// Best-effort durability of the directory entry created by `rename`.
fn sync_parent_dir(path: &Path) {
    #[cfg(unix)]
    if let Some(parent) = path.parent()
        && let Ok(dir) = File::open(if parent.as_os_str().is_empty() {
            Path::new(".")
        } else {
            parent
        })
    {
        let _ = dir.sync_all();
    }
    #[cfg(not(unix))]
    let _ = path;
}
