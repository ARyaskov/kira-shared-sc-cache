//! Optional blocks of the `kira-organelle.bin` format (1.2+).
//!
//! A block table of fixed 64-byte entries follows `values_u32`; block
//! payloads follow the table in table order, each on a 64-byte boundary.
//! See CACHE_FILE.md §5.

use std::collections::BTreeMap;

use crate::bytes::{read_u32, read_u64, write_u32, write_u64};

/// Size of one block table entry in bytes.
pub(crate) const BLOCK_ENTRY_SIZE: usize = 64;
/// Maximum UTF-8 length of a block name.
pub(crate) const BLOCK_NAME_MAX: usize = 32;

/// Kinds of optional blocks. The numeric value is stored on disk.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u32)]
pub enum BlockKind {
    /// String table, `n_genes` entries: stable feature identifiers
    /// (e.g. Ensembl gene IDs), unique.
    FeatureIds = 1,
    /// String table, `n_genes` entries: 10x `feature_type` per row
    /// (e.g. `Gene Expression`, `Antibody Capture`).
    FeatureTypes = 2,
    /// String table of `2k` entries holding sorted `key, value` pairs; see
    /// [`Provenance`].
    Provenance = 3,
    /// `u64[n_cells]`: sum of `values_u32` per column (library size over all
    /// rows). Verified against the matrix on read.
    CellLibsize = 4,
    /// `u64[n_genes]`: sum of `values_u32` per row. Verified on read.
    GeneTotals = 5,
    /// `u32[n_genes]`: number of cells with a non-zero count per row.
    /// Verified on read.
    GeneNCells = 6,
    /// Named layer sharing the sparsity pattern of the main matrix:
    /// `nnz` values parallel to `row_idx`, `u32` or `f32` per `flags`.
    /// Several layer blocks may follow each other, sorted by name.
    Layer = 7,
}

impl BlockKind {
    pub(crate) fn from_u32(v: u32) -> Option<Self> {
        match v {
            1 => Some(Self::FeatureIds),
            2 => Some(Self::FeatureTypes),
            3 => Some(Self::Provenance),
            4 => Some(Self::CellLibsize),
            5 => Some(Self::GeneTotals),
            6 => Some(Self::GeneNCells),
            7 => Some(Self::Layer),
            _ => None,
        }
    }
}

/// Element type of a [`BlockKind::Layer`] payload, stored in `flags`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u32)]
pub enum LayerDtype {
    /// Integer counts (e.g. spliced / unspliced UMIs).
    U32 = 1,
    /// Real-valued counts (e.g. ambient-corrected), finite.
    F32 = 2,
}

impl LayerDtype {
    pub(crate) fn from_flags(flags: u32) -> Option<Self> {
        match flags {
            1 => Some(Self::U32),
            2 => Some(Self::F32),
            _ => None,
        }
    }

    pub(crate) fn element_size(self) -> usize {
        match self {
            Self::U32 => 4,
            Self::F32 => 4,
        }
    }
}

/// Layer values to write; length must equal `nnz` of the main matrix. Zeros
/// are allowed (the layer may be sparser than the main matrix).
#[derive(Debug, Clone, Copy)]
pub enum LayerInput<'a> {
    /// Integer counts.
    U32(&'a [u32]),
    /// Real-valued counts, every entry finite.
    F32(&'a [f32]),
}

/// A named layer to write alongside the main matrix.
///
/// Well-known names: `spliced`, `unspliced`, `ambiguous` (RNA velocity
/// layers, `u32`) and `ambient_corrected` (`f32`).
#[derive(Debug, Clone, Copy)]
pub struct Layer<'a> {
    /// Layer name, 1..=32 bytes of UTF-8, unique within the file.
    pub name: &'a str,
    /// One value per structural non-zero, in `row_idx` order.
    pub values: LayerInput<'a>,
}

/// Name and element type of a stored layer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LayerMeta {
    /// Layer name.
    pub name: String,
    /// Element type of the stored values.
    pub dtype: LayerDtype,
}

/// Zero-copy view of a stored layer.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LayerValues<'a> {
    /// Integer counts.
    U32(&'a [u32]),
    /// Real-valued counts.
    F32(&'a [f32]),
}

/// One decoded block table entry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct BlockEntry {
    pub kind: u32,
    pub flags: u32,
    pub offset: u64,
    pub bytes: u64,
    pub name: String,
}

pub(crate) fn validate_layer_name(name: &str) -> Result<(), String> {
    if name.is_empty() || name.len() > BLOCK_NAME_MAX || name.contains('\0') {
        return Err("layer name must contain 1 to 32 UTF-8 bytes without NUL".into());
    }
    Ok(())
}

impl BlockEntry {
    pub(crate) fn encode(&self) -> [u8; BLOCK_ENTRY_SIZE] {
        debug_assert!(self.name.len() <= BLOCK_NAME_MAX);
        let mut out = [0u8; BLOCK_ENTRY_SIZE];
        write_u32(&mut out, 0, self.kind);
        write_u32(&mut out, 4, self.flags);
        write_u64(&mut out, 8, self.offset);
        write_u64(&mut out, 16, self.bytes);
        out[24..24 + self.name.len()].copy_from_slice(self.name.as_bytes());
        // bytes 56..64 reserved, zero
        out
    }

    pub(crate) fn decode(entry: &[u8]) -> Result<Self, String> {
        debug_assert_eq!(entry.len(), BLOCK_ENTRY_SIZE);
        if read_u64(entry, 56) != 0 {
            return Err("block entry reserved field must be zero".to_string());
        }
        let raw_name = &entry[24..56];
        let name_len = raw_name
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(BLOCK_NAME_MAX);
        if raw_name[name_len..].iter().any(|&b| b != 0) {
            return Err("block name must be NUL padded".to_string());
        }
        let name = std::str::from_utf8(&raw_name[..name_len])
            .map_err(|_| "block name is not valid UTF-8".to_string())?
            .to_string();
        Ok(Self {
            kind: read_u32(entry, 0),
            flags: read_u32(entry, 4),
            offset: read_u64(entry, 8),
            bytes: read_u64(entry, 16),
            name,
        })
    }
}

/// Whether the count matrix still contains all droplets or only called cells.
///
/// QC thresholds differ between the two (e.g. EmptyDrops-style cell calling
/// precedes mitochondrial filtering), so consumers must know which one they
/// read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MatrixState {
    /// Not recorded.
    #[default]
    Unknown,
    /// All barcodes, including empty droplets (`raw_feature_bc_matrix`).
    Raw,
    /// Cell-called barcodes only (`filtered_feature_bc_matrix`).
    Filtered,
}

/// A source file the cache was derived from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SourceFile {
    /// File name (no directory component required).
    pub name: String,
    /// Size in bytes.
    pub bytes: u64,
    /// CRC-64/ECMA-182 of the file contents.
    pub crc64: u64,
}

/// Provenance of the cached matrix.
///
/// Stored as sorted `key, value` string pairs in the [`BlockKind::Provenance`]
/// block. Known keys are `producer`, `producer_version`, `sample_id`,
/// `species`, `genome_build`, `chemistry`, `matrix_state`
/// (`raw` | `filtered`) and `source.<i>.{name,bytes,crc64}`; anything else is
/// kept verbatim in `extra`.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Provenance {
    /// Tool that produced the cache, e.g. `kira-organelle`.
    pub producer: Option<String>,
    /// Version of the producing tool.
    pub producer_version: Option<String>,
    /// Sample / library identifier, e.g. a GEO GSM accession.
    pub sample_id: Option<String>,
    /// Species, e.g. `Homo sapiens`; decides mitochondrial gene prefixes.
    pub species: Option<String>,
    /// Reference build / annotation, e.g. `GRCh38-2020-A`.
    pub genome_build: Option<String>,
    /// Library chemistry, e.g. `10x 3' v3`, `10x 5' v2`, `snRNA-seq`.
    pub chemistry: Option<String>,
    /// Raw (all droplets) or filtered (called cells).
    pub matrix_state: MatrixState,
    /// Files the matrix was built from, in producer order.
    pub sources: Vec<SourceFile>,
    /// Producer-defined keys; must not collide with the reserved keys.
    pub extra: BTreeMap<String, String>,
}

const KEY_PRODUCER: &str = "producer";
const KEY_PRODUCER_VERSION: &str = "producer_version";
const KEY_SAMPLE_ID: &str = "sample_id";
const KEY_SPECIES: &str = "species";
const KEY_GENOME_BUILD: &str = "genome_build";
const KEY_CHEMISTRY: &str = "chemistry";
const KEY_MATRIX_STATE: &str = "matrix_state";
const SOURCE_PREFIX: &str = "source.";
const KNOWN_KEYS: [&str; 7] = [
    KEY_PRODUCER,
    KEY_PRODUCER_VERSION,
    KEY_SAMPLE_ID,
    KEY_SPECIES,
    KEY_GENOME_BUILD,
    KEY_CHEMISTRY,
    KEY_MATRIX_STATE,
];

#[derive(Default)]
struct SourceFields {
    name: Option<String>,
    bytes: Option<u64>,
    crc64: Option<u64>,
}

impl Provenance {
    /// Recommended keys in `extra` for reproducible upstream counting and filtering.
    pub const ANALYSIS_KEYS: [&'static str; 6] = [
        "count_method",
        "count_unit",
        "annotation_release",
        "kref_assembly_id",
        "kref_annotation_id",
        "filter_parameters",
    ];

    /// Flatten into sorted, unique `key, value` pairs.
    pub(crate) fn to_pairs(&self) -> Result<Vec<String>, String> {
        let mut map: BTreeMap<String, String> = BTreeMap::new();
        let mut put = |k: &str, v: Option<&String>| {
            if let Some(v) = v {
                map.insert(k.to_string(), v.clone());
            }
        };
        put(KEY_PRODUCER, self.producer.as_ref());
        put(KEY_PRODUCER_VERSION, self.producer_version.as_ref());
        put(KEY_SAMPLE_ID, self.sample_id.as_ref());
        put(KEY_SPECIES, self.species.as_ref());
        put(KEY_GENOME_BUILD, self.genome_build.as_ref());
        put(KEY_CHEMISTRY, self.chemistry.as_ref());
        match self.matrix_state {
            MatrixState::Unknown => {}
            MatrixState::Raw => {
                map.insert(KEY_MATRIX_STATE.to_string(), "raw".to_string());
            }
            MatrixState::Filtered => {
                map.insert(KEY_MATRIX_STATE.to_string(), "filtered".to_string());
            }
        }
        for (i, src) in self.sources.iter().enumerate() {
            if src.name.trim().is_empty() {
                return Err("source name must not be empty".into());
            }
            map.insert(format!("{SOURCE_PREFIX}{i}.name"), src.name.clone());
            map.insert(format!("{SOURCE_PREFIX}{i}.bytes"), src.bytes.to_string());
            map.insert(
                format!("{SOURCE_PREFIX}{i}.crc64"),
                format!("{:016x}", src.crc64),
            );
        }
        for (k, v) in &self.extra {
            if k.is_empty() {
                return Err("provenance extra key must not be empty".to_string());
            }
            if KNOWN_KEYS.contains(&k.as_str()) || k.starts_with(SOURCE_PREFIX) {
                return Err(format!(
                    "provenance extra key {k:?} collides with a reserved key"
                ));
            }
            map.insert(k.clone(), v.clone());
        }
        Ok(map.into_iter().flat_map(|(k, v)| [k, v]).collect())
    }

    /// Rebuild from `key, value` pairs; keys must be strictly ascending.
    pub(crate) fn from_pairs(pairs: &[String]) -> Result<Self, String> {
        if !pairs.len().is_multiple_of(2) {
            return Err("provenance table must hold key/value pairs".to_string());
        }
        let mut out = Self::default();
        let mut sources: BTreeMap<usize, SourceFields> = BTreeMap::new();
        let mut prev_key: Option<&str> = None;
        for [key, value] in pairs.as_chunks::<2>().0 {
            let (key, value) = (key.as_str(), value.as_str());
            if key.is_empty() {
                return Err("provenance key must not be empty".to_string());
            }
            if let Some(prev) = prev_key
                && key <= prev
            {
                return Err("provenance keys must be strictly ascending".to_string());
            }
            prev_key = Some(key);

            match key {
                KEY_PRODUCER => out.producer = Some(value.to_string()),
                KEY_PRODUCER_VERSION => out.producer_version = Some(value.to_string()),
                KEY_SAMPLE_ID => out.sample_id = Some(value.to_string()),
                KEY_SPECIES => out.species = Some(value.to_string()),
                KEY_GENOME_BUILD => out.genome_build = Some(value.to_string()),
                KEY_CHEMISTRY => out.chemistry = Some(value.to_string()),
                KEY_MATRIX_STATE => {
                    out.matrix_state = match value {
                        "raw" => MatrixState::Raw,
                        "filtered" => MatrixState::Filtered,
                        other => return Err(format!("unknown matrix_state {other:?}")),
                    }
                }
                _ if key.starts_with(SOURCE_PREFIX) => {
                    let rest = &key[SOURCE_PREFIX.len()..];
                    let (idx, field) = rest
                        .split_once('.')
                        .ok_or_else(|| format!("malformed provenance key {key:?}"))?;
                    let number: usize = idx
                        .parse()
                        .map_err(|_| format!("malformed provenance key {key:?}"))?;
                    if idx != number.to_string() {
                        return Err(format!("noncanonical source index {idx:?}"));
                    }
                    let src = sources.entry(number).or_default();
                    match field {
                        "name" if !value.trim().is_empty() => src.name = Some(value.to_owned()),
                        "bytes" => {
                            let n: u64 = value
                                .parse()
                                .map_err(|_| format!("malformed value for {key:?}"))?;
                            if value != n.to_string() {
                                return Err("noncanonical source size".into());
                            }
                            src.bytes = Some(n);
                        }
                        "crc64" => {
                            if value.len() != 16
                                || !value
                                    .bytes()
                                    .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
                            {
                                return Err("expected 16 lowercase hexadecimal digits".into());
                            }
                            src.crc64 = Some(
                                u64::from_str_radix(value, 16).map_err(|_| "invalid checksum")?,
                            );
                        }
                        _ => return Err(format!("unknown provenance source field {key:?}")),
                    }
                }
                _ => {
                    out.extra.insert(key.to_string(), value.to_string());
                }
            }
        }
        for (expected, (idx, src)) in sources.into_iter().enumerate() {
            if idx != expected {
                return Err("provenance source indices must be contiguous from 0".to_string());
            }
            out.sources.push(SourceFile {
                name: src.name.ok_or("missing source name")?,
                bytes: src.bytes.ok_or("missing source size")?,
                crc64: src.crc64.ok_or("missing source checksum")?,
            });
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn block_entry_roundtrip() {
        let e = BlockEntry {
            kind: 3,
            flags: 7,
            offset: 1024,
            bytes: 99,
            name: "spliced".to_string(),
        };
        assert_eq!(BlockEntry::decode(&e.encode()).unwrap(), e);
    }

    #[test]
    fn provenance_roundtrip_and_ordering() {
        let mut p = Provenance {
            producer: Some("kira-organelle".into()),
            producer_version: Some("0.3.0".into()),
            sample_id: Some("GSM123".into()),
            species: Some("Homo sapiens".into()),
            genome_build: Some("GRCh38-2020-A".into()),
            chemistry: Some("10x 3' v3".into()),
            matrix_state: MatrixState::Filtered,
            sources: vec![
                SourceFile {
                    name: "matrix.mtx.gz".into(),
                    bytes: 10,
                    crc64: 0xdead_beef,
                },
                SourceFile {
                    name: "features.tsv.gz".into(),
                    bytes: 20,
                    crc64: 1,
                },
            ],
            extra: BTreeMap::new(),
        };
        p.extra.insert("tissue".into(), "PBMC".into());
        let pairs = p.to_pairs().unwrap();
        let keys: Vec<&String> = pairs.iter().step_by(2).collect();
        assert!(keys.windows(2).all(|w| w[0] < w[1]));
        assert_eq!(Provenance::from_pairs(&pairs).unwrap(), p);
    }

    #[test]
    fn provenance_rejects_reserved_extra_and_unsorted_input() {
        let mut p = Provenance::default();
        p.extra.insert("species".into(), "x".into());
        assert!(p.to_pairs().is_err());
        let unsorted = vec!["b".to_string(), "1".into(), "a".into(), "2".into()];
        assert!(Provenance::from_pairs(&unsorted).is_err());
        let dup = vec!["a".to_string(), "1".into(), "a".into(), "2".into()];
        assert!(Provenance::from_pairs(&dup).is_err());
    }
}

#[cfg(test)]
mod provenance_validation {
    use super::*;
    #[test]
    fn explicit_zero_is_distinct_from_missing() {
        let valid = Provenance {
            sources: vec![SourceFile {
                name: "empty".into(),
                bytes: 0,
                crc64: 0,
            }],
            ..Default::default()
        };
        let pairs = valid.to_pairs().unwrap();
        assert_eq!(Provenance::from_pairs(&pairs).unwrap(), valid);
        for i in [0, 2, 4] {
            let mut v = pairs.clone();
            v.drain(i..i + 2);
            assert!(Provenance::from_pairs(&v).is_err());
        }
        for (i, val) in [
            (0, "source.00.bytes"),
            (1, "00"),
            (3, "ABCD"),
            (3, "000000000000000A"),
            (5, ""),
        ] {
            let mut v = pairs.clone();
            v[i] = val.into();
            assert!(Provenance::from_pairs(&v).is_err());
        }
    }
}
