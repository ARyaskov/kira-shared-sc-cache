//! CRC-64/ECMA-182 used for header and payload checksums.
//!
//! The hot path uses slicing-by-8 (eight 256-entry tables, 16 KiB) and
//! processes 8 bytes per step; the tail falls back to byte-at-a-time.

const CRC64_ECMA_POLY: u64 = 0x42F0_E1EB_A9EA_3693;

static CRC_TABLES: std::sync::OnceLock<Box<[[u64; 256]; 8]>> = std::sync::OnceLock::new();

fn crc_tables() -> &'static [[u64; 256]; 8] {
    CRC_TABLES.get_or_init(|| {
        let mut tables = Box::new([[0u64; 256]; 8]);
        for (byte, entry) in tables[0].iter_mut().enumerate() {
            let mut crc = (byte as u64) << 56;
            for _ in 0..8 {
                if crc & 0x8000_0000_0000_0000 != 0 {
                    crc = (crc << 1) ^ CRC64_ECMA_POLY;
                } else {
                    crc <<= 1;
                }
            }
            *entry = crc;
        }
        // tables[k][b] is the contribution of byte b when k more bytes follow.
        for k in 1..8 {
            for byte in 0..256usize {
                let prev = tables[k - 1][byte];
                tables[k][byte] = (prev << 8) ^ tables[0][(prev >> 56) as usize];
            }
        }
        tables
    })
}

/// Streaming CRC-64/ECMA-182 hasher: poly=0x42F0_E1EB_A9EA_3693, init=0,
/// no reflection, no XOR-out. Check value for `"123456789"` is
/// `0x6c40df5f0b497347`.
#[derive(Debug, Clone)]
pub struct Crc64Ecma {
    crc: u64,
}

impl Default for Crc64Ecma {
    fn default() -> Self {
        Self::new()
    }
}

impl Crc64Ecma {
    /// Start a new checksum (initial value 0).
    pub fn new() -> Self {
        Self { crc: 0 }
    }

    /// Feed `bytes`; may be called any number of times.
    pub fn update(&mut self, bytes: &[u8]) {
        let t = crc_tables();
        let mut crc = self.crc;
        let (chunks, tail) = bytes.as_chunks::<8>();
        for chunk in chunks {
            crc ^= u64::from_be_bytes(*chunk);
            crc = t[7][(crc >> 56) as usize]
                ^ t[6][(crc >> 48) as u8 as usize]
                ^ t[5][(crc >> 40) as u8 as usize]
                ^ t[4][(crc >> 32) as u8 as usize]
                ^ t[3][(crc >> 24) as u8 as usize]
                ^ t[2][(crc >> 16) as u8 as usize]
                ^ t[1][(crc >> 8) as u8 as usize]
                ^ t[0][crc as u8 as usize];
        }
        for &b in tail {
            let idx = ((crc >> 56) as u8) ^ b;
            crc = (crc << 8) ^ t[0][idx as usize];
        }
        self.crc = crc;
    }

    /// Checksum of everything fed so far (no final XOR).
    pub fn finalize(&self) -> u64 {
        self.crc
    }
}

/// One-shot CRC-64/ECMA-182 of `bytes`; see [`Crc64Ecma`].
pub fn crc64_ecma(bytes: &[u8]) -> u64 {
    let mut hasher = Crc64Ecma::new();
    hasher.update(bytes);
    hasher.finalize()
}

/// Overlap the independent checksum and content scans on large mappings.
/// Return checksum failure first, as in the sequential path.
pub(crate) fn checked_payload<T, E>(
    bytes: &[u8],
    expected: Option<u64>,
    parallel: bool,
    mismatch: impl FnOnce() -> E,
    validate: impl FnOnce() -> Result<T, E>,
) -> Result<T, E> {
    let Some(expected) = expected else {
        return validate();
    };
    let checksum = || crc64_ecma(bytes) == expected;
    if !parallel
        || bytes.len() < 8 * 1024 * 1024
        || std::thread::available_parallelism().map_or(true, |n| n.get() < 2)
    {
        if !checksum() {
            return Err(mismatch());
        }
        return validate();
    }
    std::thread::scope(|scope| {
        let worker = std::thread::Builder::new()
            .name("cache-crc".into())
            .spawn_scoped(scope, checksum);
        let result = validate();
        let ok = match worker {
            Ok(worker) => worker
                .join()
                .unwrap_or_else(|e| std::panic::resume_unwind(e)),
            Err(_) => checksum(),
        };
        if ok { result } else { Err(mismatch()) }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bitwise_crc64_ecma(bytes: &[u8]) -> u64 {
        let mut crc = 0u64;
        for &byte in bytes {
            crc ^= (byte as u64) << 56;
            for _ in 0..8 {
                if (crc & 0x8000_0000_0000_0000) != 0 {
                    crc = (crc << 1) ^ CRC64_ECMA_POLY;
                } else {
                    crc <<= 1;
                }
            }
        }
        crc
    }

    #[test]
    fn crc64_check_value() {
        assert_eq!(crc64_ecma(b"123456789"), 0x6c40_df5f_0b49_7347);
    }

    #[test]
    fn crc64_sliced_matches_bitwise_for_all_small_lengths() {
        // Deterministic pseudo-random bytes; every length 0..=100 exercises
        // every tail size and several full 8-byte chunks.
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let data: Vec<u8> = (0..100)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                state as u8
            })
            .collect();
        for len in 0..=data.len() {
            assert_eq!(
                crc64_ecma(&data[..len]),
                bitwise_crc64_ecma(&data[..len]),
                "len={len}"
            );
        }
        assert_eq!(crc64_ecma(&[0u8; 256]), bitwise_crc64_ecma(&[0u8; 256]));
    }

    #[test]
    fn crc64_streaming_matches_one_shot_at_every_split() {
        let data: Vec<u8> = (0..1000u32).map(|i| (i * 7 % 251) as u8).collect();
        let expected = crc64_ecma(&data);
        for split in [0, 1, 7, 8, 9, 37, 500, 999, 1000] {
            let mut hasher = Crc64Ecma::new();
            hasher.update(&data[..split]);
            hasher.update(&data[split..]);
            assert_eq!(hasher.finalize(), expected, "split={split}");
        }
    }
}
