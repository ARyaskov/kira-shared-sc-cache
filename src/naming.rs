//! Cache file naming shared by every Kira tool.

/// Base file name of the shared count-matrix cache.
pub const SHARED_CACHE_BASENAME: &str = "kira-organelle.bin";

/// Cache file name for a dataset: `kira-organelle.bin`, or
/// `<prefix>.kira-organelle.bin` when a non-empty prefix (e.g. a GEO sample
/// accession) is given.
pub fn resolve_shared_cache_filename(prefix: Option<&str>) -> String {
    match prefix {
        Some(p) if !p.is_empty() => format!("{p}.{SHARED_CACHE_BASENAME}"),
        _ => SHARED_CACHE_BASENAME.to_string(),
    }
}
