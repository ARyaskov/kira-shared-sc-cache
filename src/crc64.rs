//! CRC-64/ECMA-182 used for header and payload checksums.

const CRC64_ECMA_POLY: u64 = 0x42F0_E1EB_A9EA_3693;

static CRC_TABLE: std::sync::OnceLock<[u64; 256]> = std::sync::OnceLock::new();

fn crc_table() -> &'static [u64; 256] {
    CRC_TABLE.get_or_init(|| {
        let mut table = [0u64; 256];
        let mut byte = 0usize;
        while byte < 256 {
            let mut crc = (byte as u64) << 56;
            let mut bit = 0;
            while bit < 8 {
                if crc & 0x8000_0000_0000_0000 != 0 {
                    crc = (crc << 1) ^ CRC64_ECMA_POLY;
                } else {
                    crc <<= 1;
                }
                bit += 1;
            }
            table[byte] = crc;
            byte += 1;
        }
        table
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
    pub fn new() -> Self {
        Self { crc: 0 }
    }

    pub fn update(&mut self, bytes: &[u8]) {
        let table = crc_table();
        let mut crc = self.crc;
        for &b in bytes {
            let idx = ((crc >> 56) as u8) ^ b;
            crc = (crc << 8) ^ table[idx as usize];
        }
        self.crc = crc;
    }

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
    fn crc64_table_matches_bitwise() {
        let samples: &[&[u8]] = &[
            b"",
            b"x",
            b"123456789",
            b"The quick brown fox jumps over the lazy dog",
            &[0u8; 256],
        ];
        for s in samples {
            assert_eq!(crc64_ecma(s), bitwise_crc64_ecma(s), "input={s:?}");
        }
    }

    #[test]
    fn crc64_streaming_matches_one_shot() {
        let data: Vec<u8> = (0..1000u32).map(|i| (i * 7 % 251) as u8).collect();
        let mut hasher = Crc64Ecma::new();
        for chunk in data.chunks(37) {
            hasher.update(chunk);
        }
        assert_eq!(hasher.finalize(), crc64_ecma(&data));
    }
}
