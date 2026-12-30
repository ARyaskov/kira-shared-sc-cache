//! Write to an exclusively created sibling. Only the final rename is visible to readers.
use crate::timing::Phase;
use std::fs::File;
use std::io::{Error, ErrorKind};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

struct Pending(PathBuf);
impl Drop for Pending {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

fn reserve(path: &Path) -> std::io::Result<(Pending, File)> {
    static NEXT: AtomicU64 = AtomicU64::new(0);
    if path.file_name().is_none() {
        return Err(Error::new(
            ErrorKind::InvalidInput,
            "missing cache file name",
        ));
    }
    for _ in 0..128 {
        let tmp = path.with_file_name(format!(
            ".kira-cache-{}-{}.tmp",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        if tmp == path {
            continue;
        }
        match File::create_new(&tmp) {
            Ok(file) => return Ok((Pending(tmp), file)),
            Err(e) if e.kind() == ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
    Err(Error::new(
        ErrorKind::AlreadyExists,
        "temporary cache names exhausted",
    ))
}

/// The serializer flushes and syncs its handle before returning. A directory
/// sync error is reported after publication and does not roll back the rename.
pub(crate) fn replace_atomically<E>(
    path: &Path,
    write: impl FnOnce(File) -> Result<(), E>,
    io_error: impl Fn(Error) -> E,
) -> Result<(), E> {
    replace_observed(path, |file, _| write(file), io_error, &mut |_| {})
}

pub(crate) fn replace_observed<E, F: FnMut(Phase)>(
    path: &Path,
    write: impl FnOnce(File, &mut F) -> Result<(), E>,
    io_error: impl Fn(Error) -> E,
    finish: &mut F,
) -> Result<(), E> {
    let (tmp, file) = reserve(path).map_err(&io_error)?;
    finish(Phase::FileIo);
    write(file, finish)?;
    std::fs::rename(&tmp.0, path).map_err(&io_error)?;
    finish(Phase::Publish);
    #[cfg(unix)]
    {
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        File::open(parent)
            .and_then(|dir| dir.sync_all())
            .map_err(io_error)?;
    }
    #[cfg(unix)]
    finish(Phase::DirectorySync);
    Ok(())
}
