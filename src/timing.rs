//! Per-write wall time. The regular writer uses a no-op callback with no clock reads.

use std::time::{Duration, Instant};

/// Non-overlapping phases of one successful KORG write.
///
/// These are wall times, including scheduling and filesystem delays. Buffered
/// writes may defer their physical cost until file or directory synchronization.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct WriteTimings {
    /// Shape and CSC checks, totals and detection counts in a single scan.
    pub csc: Duration,
    /// Axis checks, string tables, blocks, layer checks and section layout.
    pub metadata: Duration,
    /// Temporary file creation, sizing, buffered seeks, writes and flushes.
    pub file_io: Duration,
    /// Block table and header encoding.
    pub encoding: Duration,
    /// Payload and header checksums, including virtual padding.
    pub crc: Duration,
    /// Synchronization of the completed file.
    pub file_sync: Duration,
    /// File close and atomic replacement.
    pub publish: Duration,
    /// Parent directory synchronization on Unix, zero elsewhere.
    pub directory_sync: Duration,
    /// Remaining cleanup after publication.
    pub cleanup: Duration,
}

impl WriteTimings {
    /// Elapsed time from the start of validation through final cleanup.
    pub fn total(&self) -> Duration {
        self.csc
            + self.metadata
            + self.file_io
            + self.encoding
            + self.crc
            + self.file_sync
            + self.publish
            + self.directory_sync
            + self.cleanup
    }
}

pub(crate) enum Phase {
    Csc,
    Metadata,
    FileIo,
    Encoding,
    Crc,
    FileSync,
    Publish,
    #[cfg(unix)]
    DirectorySync,
    Cleanup,
}

pub(crate) fn measure<E>(
    write: impl FnOnce(&mut dyn FnMut(Phase)) -> Result<(), E>,
) -> Result<WriteTimings, E> {
    let mut result = WriteTimings::default();
    let mut previous = Instant::now();
    let mut finish = |phase| {
        let now = Instant::now();
        let counter = match phase {
            Phase::Csc => &mut result.csc,
            Phase::Metadata => &mut result.metadata,
            Phase::FileIo => &mut result.file_io,
            Phase::Encoding => &mut result.encoding,
            Phase::Crc => &mut result.crc,
            Phase::FileSync => &mut result.file_sync,
            Phase::Publish => &mut result.publish,
            #[cfg(unix)]
            Phase::DirectorySync => &mut result.directory_sync,
            Phase::Cleanup => &mut result.cleanup,
        };
        *counter += now.duration_since(previous);
        previous = now;
    };
    write(&mut finish)?;
    finish(Phase::Cleanup);
    Ok(result)
}
