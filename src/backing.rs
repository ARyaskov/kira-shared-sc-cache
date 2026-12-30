//! Byte storage shared by the mapped and snapshot decoders.

use std::fs::File;
use std::io::{self, Read};
use std::ops::Deref;

use memmap2::Mmap;

use crate::bytes::le_bytes;

#[derive(Debug)]
pub(crate) enum CacheBytes {
    Mapped(Mmap),
    Snapshot(Snapshot),
}

impl CacheBytes {
    pub(crate) fn read_snapshot(file: &mut File, len: usize) -> io::Result<Self> {
        let word_count = len.div_ceil(size_of::<u64>());
        let mut words = Vec::<u64>::new();
        words
            .try_reserve_exact(word_count)
            .map_err(io::Error::other)?;
        words.resize(word_count, 0);
        // SAFETY: All words are initialized. The projection spans the same
        // allocation, admits all bit patterns, and holds an exclusive borrow.
        let bytes = unsafe { std::slice::from_raw_parts_mut(words.as_mut_ptr().cast::<u8>(), len) };
        file.read_exact(bytes)?;
        let mut extra = [0u8];
        match file.read_exact(&mut extra) {
            Ok(()) => Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "cache grew while reading its snapshot",
            )),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => {
                Ok(Self::Snapshot(Snapshot { words, len }))
            }
            Err(e) => Err(e),
        }
    }
}

impl Deref for CacheBytes {
    type Target = [u8];

    fn deref(&self) -> &Self::Target {
        match self {
            Self::Mapped(bytes) => bytes,
            Self::Snapshot(snapshot) => &le_bytes(&snapshot.words)[..snapshot.len],
        }
    }
}

/// Private storage aligned for the cache's u64, u32 and f32 sections.
pub(crate) struct Snapshot {
    words: Vec<u64>,
    len: usize,
}

impl std::fmt::Debug for Snapshot {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Snapshot")
            .field("len", &self.len)
            .finish_non_exhaustive()
    }
}
