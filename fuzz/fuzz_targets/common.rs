//! Shared helper: the readers take paths, so every input is materialised as
//! a temporary file (on tmpfs where available).

use std::path::PathBuf;

/// Write `data` to a unique temporary file; removed on drop.
pub struct Input(PathBuf);

impl Input {
    pub fn new(data: &[u8]) -> Self {
        static COUNTER: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let n = COUNTER.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let dir = if std::path::Path::new("/dev/shm").is_dir() {
            PathBuf::from("/dev/shm")
        } else {
            std::env::temp_dir()
        };
        let path = dir.join(format!("kira_fuzz_{}_{n}.bin", std::process::id()));
        use std::io::Write;
        let mut file = std::fs::File::create_new(&path).expect("create fuzz input");
        file.write_all(data).expect("write fuzz input");
        Self(path)
    }

    pub fn path(&self) -> &std::path::Path {
        &self.0
    }
}

impl Drop for Input {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}
