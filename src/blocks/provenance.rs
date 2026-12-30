use std::collections::BTreeMap;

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
/// Stored as sorted `key, value` string pairs in the [`super::BlockKind::Provenance`]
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
