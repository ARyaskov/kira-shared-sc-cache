//! Round-trip + corruption + validation tests for the shared organelle cache.

use std::fs::{File, OpenOptions};
use std::io::{Seek, SeekFrom, Write};

mod common;
use common::TempPath;

use kira_shared_sc_cache::{
    AccessPattern, Layer, LayerDtype, LayerInput, LayerValues, MatrixState, Provenance,
    SHARED_CACHE_BASENAME, SharedCacheError, SharedCacheOpenOptions, SharedCacheWriteInput,
    SourceFile, crc64_ecma, mmap_shared_cache, mmap_shared_cache_with, read_shared_cache_header,
    read_shared_cache_owned, resolve_shared_cache_filename, validate_dimensions,
    write_shared_cache,
};

const HEADER_SIZE: usize = 256;

/// Recompute data_crc64 and header_crc64 after patching the file in place, so
/// a test exercises a specific validator rather than the checksum.
fn resign(bytes: &mut [u8]) {
    let data_crc = crc64_ecma(&bytes[HEADER_SIZE..]);
    bytes[128..136].copy_from_slice(&data_crc.to_le_bytes());
    bytes[120..128].fill(0);
    let header_crc = crc64_ecma(&bytes[..HEADER_SIZE]);
    bytes[120..128].copy_from_slice(&header_crc.to_le_bytes());
}

/// Turn a freshly written file into its pre-1.2 shape: drop the block table
/// and payloads, zero the block header fields and re-sign.
fn strip_blocks(bytes: &[u8]) -> Vec<u8> {
    let nnz = u64::from_le_bytes(bytes[32..40].try_into().unwrap()) as usize;
    let values_offset = u64::from_le_bytes(bytes[88..96].try_into().unwrap()) as usize;
    let mut out = bytes[..values_offset + nnz * 4].to_vec();
    out[96..104].fill(0);
    out[104..112].fill(0);
    let file_bytes = out.len() as u64;
    out[112..120].copy_from_slice(&file_bytes.to_le_bytes());
    resign(&mut out);
    out
}

fn write_tiny(path: &std::path::Path) {
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    write_shared_cache(
        path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            ..Default::default()
        },
    )
    .expect("write");
}

fn temp_file(label: &str) -> TempPath {
    TempPath::file("kira_shared_org", label)
}

/// `(genes, barcodes, col_ptr, row_idx, values)` of the 3x2 test matrix.
type TinyInput = (Vec<String>, Vec<String>, Vec<u64>, Vec<u32>, Vec<u32>);

fn tiny_input() -> TinyInput {
    let genes = vec!["G1".to_string(), "G2".to_string(), "G3".to_string()];
    let barcodes = vec!["C1".to_string(), "C2".to_string()];
    // CSC for a 3×2 matrix:
    //   [[1, 0],
    //    [2, 4],
    //    [0, 5]]
    let col_ptr: Vec<u64> = vec![0, 2, 4];
    let row_idx: Vec<u32> = vec![0, 1, 1, 2];
    let values: Vec<u32> = vec![1, 2, 4, 5];
    (genes, barcodes, col_ptr, row_idx, values)
}

#[test]
fn roundtrip_mmap() {
    let path = temp_file("rt_mmap");
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            ..Default::default()
        },
    )
    .expect("write");

    let view = mmap_shared_cache(&path).expect("mmap");
    assert_eq!(view.n_genes(), 3);
    assert_eq!(view.n_cells(), 2);
    assert_eq!(view.nnz(), 4);
    assert_eq!(view.genes(), genes);
    assert_eq!(view.barcodes(), barcodes);
    assert_eq!(view.genes().len(), 3);
    assert_eq!(&view.barcodes()[1], "C2");
    assert_eq!(view.genes().iter().collect::<Vec<_>>(), ["G1", "G2", "G3"]);
    assert_eq!(view.col_ptr(), col_ptr.as_slice());
    assert_eq!(view.row_idx(), row_idx.as_slice());
    assert_eq!(view.values_u32(), values.as_slice());
}

#[test]
fn roundtrip_owned() {
    let path = temp_file("rt_owned");
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            ..Default::default()
        },
    )
    .expect("write");

    let owned = read_shared_cache_owned(&path).expect("read_owned");
    assert_eq!(owned.n_genes, 3);
    assert_eq!(owned.n_cells, 2);
    assert_eq!(owned.nnz, 4);
    assert_eq!(owned.col_ptr, col_ptr);
    assert_eq!(owned.row_idx, row_idx);
    assert_eq!(owned.values_u32, values);
    assert_eq!(owned.genes, genes);
    assert_eq!(owned.barcodes, barcodes);
}

#[test]
fn validate_dimensions_returns_expected() {
    let path = temp_file("dims");
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            ..Default::default()
        },
    )
    .expect("write");

    let (n_genes, n_cells) = validate_dimensions(&path).expect("dims");
    assert_eq!((n_genes, n_cells), (3, 2));
}

#[test]
fn rejects_col_ptr_length_mismatch_on_write() {
    let path = temp_file("bad_colptr");
    let res = write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &[],
            barcodes: &["C1".to_string(), "C2".to_string()],
            // Should be n_cells + 1 = 3, providing 2 → error.
            col_ptr: &[0, 0],
            row_idx: &[],
            values_u32: &[],
            ..Default::default()
        },
    );
    assert!(matches!(res, Err(SharedCacheError::Format { .. })));
}

#[test]
fn rejects_unsorted_rows_in_column() {
    let path = temp_file("bad_rows");
    let res = write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &vec!["g".to_string(); 3],
            barcodes: &["c".to_string()],
            col_ptr: &[0, 3],
            // Rows must be strictly increasing inside a column.
            row_idx: &[1, 0, 2],
            values_u32: &[1, 2, 3],
            ..Default::default()
        },
    );
    assert!(matches!(res, Err(SharedCacheError::Format { .. })));
}

#[test]
fn rejects_truncated_file() {
    let path = temp_file("short");
    File::create(&path).unwrap().write_all(&[0u8; 32]).unwrap();
    assert!(mmap_shared_cache(&path).is_err());
}

#[test]
fn rejects_bad_magic() {
    let path = temp_file("magic");
    // Build a header-shaped buffer with the wrong magic.
    let mut buf = vec![0u8; 256];
    buf[0..4].copy_from_slice(b"BADX");
    File::create(&path).unwrap().write_all(&buf).unwrap();
    assert!(mmap_shared_cache(&path).is_err());
}

#[test]
fn rejects_corrupted_header_crc() {
    let path = temp_file("crc");
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            ..Default::default()
        },
    )
    .expect("write");

    // Flip a single header byte (within the n_genes field) — CRC should fail.
    let mut f = OpenOptions::new().write(true).open(&path).unwrap();
    f.seek(SeekFrom::Start(16)).unwrap();
    f.write_all(&[0xFF]).unwrap();
    drop(f);

    let err = mmap_shared_cache(&path).unwrap_err();
    match err {
        SharedCacheError::Format { message, .. } => {
            assert!(message.contains("crc"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
}

#[test]
fn shared_cache_filename_resolution() {
    assert_eq!(resolve_shared_cache_filename(None), SHARED_CACHE_BASENAME);
    assert_eq!(
        resolve_shared_cache_filename(Some("")),
        SHARED_CACHE_BASENAME
    );
    assert_eq!(
        resolve_shared_cache_filename(Some("sample")),
        format!("sample.{SHARED_CACHE_BASENAME}")
    );
}

#[test]
fn crc64_ecma_known_value() {
    // CRC64-ECMA of "123456789" is 0x6c40df5f0b497347
    assert_eq!(crc64_ecma(b"123456789"), 0x6c40df5f0b497347);
}

fn roundtrip(label: &str, genes: &[String], barcodes: &[String], col_ptr: &[u64]) {
    let path = temp_file(label);
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes,
            barcodes,
            col_ptr,
            row_idx: &[],
            values_u32: &[],
            ..Default::default()
        },
    )
    .expect("write");
    let view = mmap_shared_cache(&path).expect("mmap");
    assert_eq!(view.n_genes(), genes.len());
    assert_eq!(view.n_cells(), barcodes.len());
    assert_eq!(view.nnz(), 0);
    assert_eq!(view.col_ptr(), col_ptr);
    assert!(view.row_idx().is_empty());
    assert!(view.values_u32().is_empty());
}

#[test]
fn roundtrip_empty_matrix_with_zero_nnz() {
    let genes = vec!["G1".to_string(), "G2".to_string()];
    let barcodes = vec!["C1".to_string(), "C2".to_string()];
    roundtrip("nnz_zero", &genes, &barcodes, &[0, 0, 0]);
}

#[test]
fn roundtrip_zero_cells() {
    let genes = vec!["G1".to_string()];
    roundtrip("zero_cells", &genes, &[], &[0]);
}

#[test]
fn roundtrip_zero_genes_and_zero_cells() {
    roundtrip("zero_all", &[], &[], &[0]);
}

#[test]
fn rejects_explicit_zero_value_on_write() {
    let path = temp_file("zero_value_w");
    let res = write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &["G1".to_string(), "G2".to_string()],
            barcodes: &["C1".to_string()],
            col_ptr: &[0, 2],
            row_idx: &[0, 1],
            values_u32: &[3, 0],
            ..Default::default()
        },
    );
    match res {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(message.contains("explicit zeros"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
}

#[test]
fn rejects_explicit_zero_value_on_read() {
    let path = temp_file("zero_value_r");
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            ..Default::default()
        },
    )
    .expect("write");

    // Zero the final values_u32 entry and re-sign so the payload checksum
    // passes and only the CSC scan can reject the file.
    let mut bytes = std::fs::read(&path).unwrap();
    let nnz = u64::from_le_bytes(bytes[32..40].try_into().unwrap()) as usize;
    let values_offset = u64::from_le_bytes(bytes[88..96].try_into().unwrap()) as usize;
    let last = values_offset + (nnz - 1) * 4;
    bytes[last..last + 4].fill(0);
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();

    match mmap_shared_cache(&path) {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(message.contains("explicit zeros"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
}

#[test]
fn rejects_overlapping_sections_with_valid_header_crc() {
    let path = temp_file("overlap");
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            ..Default::default()
        },
    )
    .expect("write");

    // Point values_u32 at the row_idx section and re-sign the header, so only
    // the canonical-layout check can catch the overlap.
    let mut bytes = std::fs::read(&path).unwrap();
    let row_idx_offset = u64::from_le_bytes(bytes[80..88].try_into().unwrap());
    bytes[88..96].copy_from_slice(&row_idx_offset.to_le_bytes());
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();

    match mmap_shared_cache(&path) {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(
                message.contains("canonical layout"),
                "unexpected: {message}"
            );
        }
        other => panic!("expected Format error, got {other:?}"),
    }
}

#[test]
fn rejects_corrupted_payload_via_data_crc64() {
    let path = temp_file("data_crc");
    write_tiny(&path);
    let view = mmap_shared_cache(&path).expect("mmap");
    assert!(view.data_crc64().is_some());
    drop(view);

    // Simulate a torn write: the last count becomes garbage while the header
    // (and its CRC) stay intact.
    let len = std::fs::metadata(&path).unwrap().len();
    let mut f = OpenOptions::new().write(true).open(&path).unwrap();
    f.seek(SeekFrom::Start(len - 4)).unwrap();
    f.write_all(&[0xFF; 4]).unwrap();
    drop(f);

    match mmap_shared_cache(&path) {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(message.contains("data_crc64"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
}

#[test]
fn accepts_legacy_format_1_0_without_payload_checksum() {
    let path = temp_file("legacy_1_0");
    write_tiny(&path);

    let mut bytes = strip_blocks(&std::fs::read(&path).unwrap());
    bytes[6..8].copy_from_slice(&0u16.to_le_bytes());
    bytes[128..136].fill(0);
    bytes[120..128].fill(0);
    let header_crc = crc64_ecma(&bytes[..HEADER_SIZE]);
    bytes[120..128].copy_from_slice(&header_crc.to_le_bytes());
    std::fs::write(&path, &bytes).unwrap();

    let view = mmap_shared_cache(&path).expect("legacy 1.0 must still open");
    assert_eq!(view.data_crc64(), None);
    assert_eq!(view.nnz(), 4);
    assert_eq!(view.cell_libsize(), None);
    assert_eq!(view.cell_n_detected(1), 2);
}

#[test]
fn rejects_legacy_format_1_0_with_nonzero_data_crc64() {
    let path = temp_file("legacy_bad");
    write_tiny(&path);

    let mut bytes = strip_blocks(&std::fs::read(&path).unwrap());
    bytes[6..8].copy_from_slice(&0u16.to_le_bytes());
    bytes[120..128].fill(0);
    let header_crc = crc64_ecma(&bytes[..HEADER_SIZE]);
    bytes[120..128].copy_from_slice(&header_crc.to_le_bytes());
    std::fs::write(&path, &bytes).unwrap();

    assert!(matches!(
        mmap_shared_cache(&path),
        Err(SharedCacheError::Format { .. })
    ));
}

#[test]
fn accepts_future_minor_version_and_rejects_other_major() {
    let path = temp_file("future_minor");
    write_tiny(&path);

    let mut bytes = std::fs::read(&path).unwrap();
    bytes[6..8].copy_from_slice(&3u16.to_le_bytes());
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    let view = mmap_shared_cache(&path).expect("minor versions are additive");
    assert_eq!(view.format_version(), (1, 3));
    assert!(view.unknown_block_kinds().is_empty());

    let mut bytes = std::fs::read(&path).unwrap();
    bytes[4..6].copy_from_slice(&2u16.to_le_bytes());
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    match mmap_shared_cache(&path) {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(message.contains("major version"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
}

#[test]
fn write_leaves_no_temp_file_and_replaces_existing_cache() {
    let dir = TempPath::dir("kira_shared_org", "atomic");
    let path = dir.join(SHARED_CACHE_BASENAME);

    // First version: 3x2 with nnz = 4.
    write_tiny(&path);
    // Second version: same path, nnz = 0. The rename must replace the file.
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &["G1".to_string()],
            barcodes: &["C1".to_string()],
            col_ptr: &[0, 0],
            row_idx: &[],
            values_u32: &[],
            ..Default::default()
        },
    )
    .expect("overwrite");

    let entries: Vec<String> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    assert_eq!(
        entries,
        vec![SHARED_CACHE_BASENAME.to_string()],
        "no temp files may remain"
    );
    assert_eq!(mmap_shared_cache(&path).unwrap().nnz(), 0);
}

#[test]
fn write_into_missing_directory_fails_without_side_effects() {
    let dir = TempPath::file("kira_shared_org", "missing_dir");
    let path = dir.join(SHARED_CACHE_BASENAME);
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    let res = write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            ..Default::default()
        },
    );
    assert!(matches!(res, Err(SharedCacheError::Io { .. })));
    assert!(!dir.exists());
}

fn sample_provenance() -> Provenance {
    Provenance {
        producer: Some("kira-organelle".into()),
        producer_version: Some("0.3.0".into()),
        sample_id: Some("GSM123".into()),
        species: Some("Homo sapiens".into()),
        genome_build: Some("GRCh38-2020-A".into()),
        chemistry: Some("10x 3' v3".into()),
        matrix_state: MatrixState::Filtered,
        sources: vec![SourceFile {
            name: "matrix.mtx.gz".into(),
            bytes: 12345,
            crc64: 0x0123_4567_89ab_cdef,
        }],
        extra: [("tissue".to_string(), "PBMC".to_string())]
            .into_iter()
            .collect(),
    }
}

/// Write the tiny matrix with every optional block populated.
fn write_tiny_with_blocks(path: &std::path::Path) -> (Vec<String>, Vec<String>, Provenance) {
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    let ids = vec![
        "ENSG00000198888".to_string(),
        "ENSG00000152234".to_string(),
        "ENSG00000000003".to_string(),
    ];
    let types = vec![
        "Gene Expression".to_string(),
        "Gene Expression".to_string(),
        "Antibody Capture".to_string(),
    ];
    let prov = sample_provenance();
    write_shared_cache(
        path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            feature_ids: Some(&ids),
            feature_types: Some(&types),
            provenance: Some(&prov),
            layers: &[],
        },
    )
    .expect("write");
    (ids, types, prov)
}

fn write_tiny_with_layers(
    path: &std::path::Path,
    layers: &[Layer<'_>],
) -> Result<(), SharedCacheError> {
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    write_shared_cache(
        path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            layers,
            ..Default::default()
        },
    )
}

#[test]
fn roundtrip_feature_identity_and_provenance_blocks() {
    let path = temp_file("blocks_rt");
    let (ids, types, prov) = write_tiny_with_blocks(&path);

    let view = mmap_shared_cache(&path).expect("mmap");
    assert_eq!(view.feature_ids().map(|t| t.to_vec()), Some(ids));
    assert_eq!(view.feature_types().map(|t| t.to_vec()), Some(types));
    assert_eq!(view.provenance(), Some(&prov));
    assert_eq!(view.nnz(), 4);
    assert_eq!(view.values_u32(), &[1, 2, 4, 5]);

    // Header advertises six blocks (3 metadata + 3 stats) and format minor 2.
    let bytes = std::fs::read(&path).unwrap();
    assert_eq!(u16::from_le_bytes(bytes[6..8].try_into().unwrap()), 2);
    assert_eq!(u64::from_le_bytes(bytes[96..104].try_into().unwrap()), 6);
}

#[test]
fn file_without_blocks_reports_absent_metadata() {
    let path = temp_file("no_blocks");
    write_tiny(&path);
    let view = mmap_shared_cache(&path).expect("mmap");
    assert!(view.feature_ids().is_none());
    assert!(view.feature_types().is_none());
    assert_eq!(view.provenance(), None);
    // The summary-statistics blocks are always written.
    let bytes = std::fs::read(&path).unwrap();
    assert_eq!(u64::from_le_bytes(bytes[96..104].try_into().unwrap()), 3);
    assert!(view.cell_libsize().is_some());
}

#[test]
fn accepts_format_1_1_file_without_block_table() {
    let path = temp_file("legacy_1_1");
    write_tiny(&path);
    let mut bytes = strip_blocks(&std::fs::read(&path).unwrap());
    bytes[6..8].copy_from_slice(&1u16.to_le_bytes());
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    let view = mmap_shared_cache(&path).expect("1.1 must still open");
    assert_eq!(view.provenance(), None);
    assert_eq!(view.gene_totals(), None);
}

#[test]
fn rejects_block_table_in_format_1_1_header() {
    let path = temp_file("blocks_in_1_1");
    write_tiny_with_blocks(&path);
    let mut bytes = std::fs::read(&path).unwrap();
    bytes[6..8].copy_from_slice(&1u16.to_le_bytes());
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    match mmap_shared_cache(&path) {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(message.contains("n_blocks"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
}

#[test]
fn rejects_duplicate_feature_ids_on_write() {
    let path = temp_file("dup_ids");
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    let ids = vec!["A".to_string(), "B".to_string(), "A".to_string()];
    let res = write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            feature_ids: Some(&ids),
            ..Default::default()
        },
    );
    match res {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(message.contains("unique"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
    assert!(!path.exists());
}

#[test]
fn rejects_feature_types_length_mismatch_on_write() {
    let path = temp_file("types_len");
    let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
    let types = vec!["Gene Expression".to_string()];
    let res = write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &col_ptr,
            row_idx: &row_idx,
            values_u32: &values,
            feature_types: Some(&types),
            ..Default::default()
        },
    );
    assert!(matches!(res, Err(SharedCacheError::Format { .. })));
}

#[test]
fn rejects_unsorted_or_unknown_block_kinds() {
    let path = temp_file("bad_kinds");
    write_tiny_with_blocks(&path);
    let original = std::fs::read(&path).unwrap();
    let table = u64::from_le_bytes(original[104..112].try_into().unwrap()) as usize;

    // Duplicate kind: first entry (FeatureIds=1) relabelled as FeatureTypes=2.
    let mut bytes = original.clone();
    bytes[table..table + 4].copy_from_slice(&2u32.to_le_bytes());
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    match mmap_shared_cache(&path) {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(message.contains("ascending"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }

    // Unknown kind out of order (first entry): rejected.
    let mut bytes = original.clone();
    bytes[table..table + 4].copy_from_slice(&99u32.to_le_bytes());
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    assert!(mmap_shared_cache(&path).is_err());

    // Unknown kind in order (last entry, GeneNCells=6 relabelled 99): skipped
    // and reported, the rest of the file stays usable.
    let mut bytes = original.clone();
    let last = table + 5 * 64;
    assert_eq!(
        u32::from_le_bytes(bytes[last..last + 4].try_into().unwrap()),
        6
    );
    bytes[last..last + 4].copy_from_slice(&99u32.to_le_bytes());
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    let view = mmap_shared_cache(&path).expect("unknown block kinds are skipped");
    assert_eq!(view.unknown_block_kinds(), &[99]);
    assert_eq!(view.gene_n_cells(), None);
    assert!(view.gene_totals().is_some());
}

#[test]
fn stats_blocks_match_matrix_and_n_detected_is_derived() {
    let path = temp_file("stats");
    write_tiny(&path);
    // tiny_input: [[1, 0], [2, 4], [0, 5]] (genes x cells)
    let view = mmap_shared_cache(&path).expect("mmap");
    assert_eq!(view.cell_libsize(), Some(&[3u64, 9][..]));
    assert_eq!(view.gene_totals(), Some(&[1u64, 6, 5][..]));
    assert_eq!(view.gene_n_cells(), Some(&[1u32, 2, 1][..]));
    assert_eq!(view.cell_n_detected(0), 2);
    assert_eq!(view.cell_n_detected(1), 2);
}

#[test]
fn rejects_stats_block_that_disagrees_with_matrix() {
    let path = temp_file("stats_bad");
    write_tiny(&path);
    let mut bytes = std::fs::read(&path).unwrap();
    let table = u64::from_le_bytes(bytes[104..112].try_into().unwrap()) as usize;
    // First block is CellLibsize (kind 4) since no metadata blocks were given.
    assert_eq!(
        u32::from_le_bytes(bytes[table..table + 4].try_into().unwrap()),
        4
    );
    let payload = u64::from_le_bytes(bytes[table + 8..table + 16].try_into().unwrap()) as usize;
    bytes[payload] ^= 0x01;
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    match mmap_shared_cache(&path) {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(message.contains("disagrees"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
}

#[test]
fn roundtrip_layers_sorted_by_name() {
    let path = temp_file("layers_rt");
    let spliced = [1u32, 1, 3, 2];
    let unspliced = [0u32, 1, 1, 3];
    let corrected = [0.9f32, 1.8, 3.7, 4.9];
    write_tiny_with_layers(
        &path,
        &[
            Layer {
                name: "unspliced",
                values: LayerInput::U32(&unspliced),
            },
            Layer {
                name: "spliced",
                values: LayerInput::U32(&spliced),
            },
            Layer {
                name: "ambient_corrected",
                values: LayerInput::F32(&corrected),
            },
        ],
    )
    .expect("write");

    let view = mmap_shared_cache(&path).expect("mmap");
    let names: Vec<&str> = view.layers().map(|m| m.name.as_str()).collect();
    assert_eq!(names, ["ambient_corrected", "spliced", "unspliced"]);
    assert_eq!(view.layers().next().unwrap().dtype, LayerDtype::F32);
    assert_eq!(view.layer("spliced"), Some(LayerValues::U32(&spliced[..])));
    assert_eq!(
        view.layer("unspliced"),
        Some(LayerValues::U32(&unspliced[..]))
    );
    assert_eq!(
        view.layer("ambient_corrected"),
        Some(LayerValues::F32(&corrected[..]))
    );
    assert_eq!(view.layer("missing"), None);
    // Base matrix and stats are untouched by layers.
    assert_eq!(view.values_u32(), &[1, 2, 4, 5]);
    assert_eq!(view.cell_libsize(), Some(&[3u64, 9][..]));
}

#[test]
fn rejects_invalid_layers_on_write() {
    let path = temp_file("layers_bad");
    let ok = [1u32, 1, 1, 1];
    let short = [1u32, 1];
    let nan = [1.0f32, f32::NAN, 1.0, 1.0];

    let dup = write_tiny_with_layers(
        &path,
        &[
            Layer {
                name: "a",
                values: LayerInput::U32(&ok),
            },
            Layer {
                name: "a",
                values: LayerInput::U32(&ok),
            },
        ],
    );
    assert!(
        matches!(dup, Err(SharedCacheError::Format { .. })),
        "duplicate name"
    );

    let len = write_tiny_with_layers(
        &path,
        &[Layer {
            name: "a",
            values: LayerInput::U32(&short),
        }],
    );
    assert!(
        matches!(len, Err(SharedCacheError::Format { .. })),
        "length"
    );

    let non_finite = write_tiny_with_layers(
        &path,
        &[Layer {
            name: "a",
            values: LayerInput::F32(&nan),
        }],
    );
    assert!(
        matches!(non_finite, Err(SharedCacheError::Format { .. })),
        "NaN"
    );

    let long_name = "x".repeat(33);
    let name = write_tiny_with_layers(
        &path,
        &[Layer {
            name: &long_name,
            values: LayerInput::U32(&ok),
        }],
    );
    assert!(
        matches!(name, Err(SharedCacheError::Format { .. })),
        "name length"
    );

    let empty = write_tiny_with_layers(
        &path,
        &[Layer {
            name: "",
            values: LayerInput::U32(&ok),
        }],
    );
    assert!(
        matches!(empty, Err(SharedCacheError::Format { .. })),
        "empty name"
    );
    assert!(!path.exists());
}

#[test]
fn rejects_non_finite_layer_value_on_read() {
    let path = temp_file("layer_nan_read");
    let corrected = [0.5f32, 1.0, 1.5, 2.0];
    write_tiny_with_layers(
        &path,
        &[Layer {
            name: "ambient_corrected",
            values: LayerInput::F32(&corrected),
        }],
    )
    .expect("write");

    let mut bytes = std::fs::read(&path).unwrap();
    // The layer is the last block: its payload ends at file end.
    let len = bytes.len();
    bytes[len - 4..].copy_from_slice(&f32::INFINITY.to_le_bytes());
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    match mmap_shared_cache(&path) {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(message.contains("non-finite"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
}

#[test]
fn rejects_duplicate_barcodes_on_write_and_read() {
    let path = temp_file("dup_barcodes");
    let genes = vec!["G1".to_string()];
    let barcodes = vec!["C1".to_string(), "C1".to_string()];
    let res = write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &[0, 1, 1],
            row_idx: &[0],
            values_u32: &[7],
            ..Default::default()
        },
    );
    match res {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(
                message.contains("barcodes must be unique"),
                "unexpected: {message}"
            );
        }
        other => panic!("expected Format error, got {other:?}"),
    }

    // Craft the duplicate on disk: barcodes "C1","C2" -> "C1","C1".
    write_tiny(&path);
    let mut bytes = std::fs::read(&path).unwrap();
    let table = u64::from_le_bytes(bytes[56..64].try_into().unwrap()) as usize;
    let table_len = u64::from_le_bytes(bytes[64..72].try_into().unwrap()) as usize;
    let blob = &mut bytes[table + 4 + 3 * 4..table + table_len];
    assert_eq!(blob, b"C1C2");
    blob[3] = b'1';
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();
    match mmap_shared_cache(&path) {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(
                message.contains("barcodes must be unique"),
                "unexpected: {message}"
            );
        }
        other => panic!("expected Format error, got {other:?}"),
    }
}

#[test]
fn duplicate_gene_symbols_are_allowed() {
    let path = temp_file("dup_symbols");
    let genes = vec!["TBCE".to_string(), "TBCE".to_string()];
    let barcodes = vec!["C1".to_string()];
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &[0, 2],
            row_idx: &[0, 1],
            values_u32: &[1, 2],
            ..Default::default()
        },
    )
    .expect("symbols are display names, duplicates are legal");
    assert_eq!(mmap_shared_cache(&path).unwrap().genes(), genes);
}

#[test]
fn header_read_is_header_only() {
    let path = temp_file("header_only");
    write_tiny(&path);
    let header = read_shared_cache_header(&path).expect("header");
    assert_eq!((header.version_major, header.version_minor), (1, 2));
    assert_eq!((header.n_genes, header.n_cells, header.nnz), (3, 2, 4));
    assert_eq!(header.n_blocks, 3);
    assert_eq!(header.file_bytes, std::fs::metadata(&path).unwrap().len());
    assert!(header.data_crc64.is_some());

    // Corrupt the payload: the header-only path still answers, the full
    // open does not.
    let len = std::fs::metadata(&path).unwrap().len();
    let mut f = OpenOptions::new().write(true).open(&path).unwrap();
    f.seek(SeekFrom::Start(len - 4)).unwrap();
    f.write_all(&[0xFF; 4]).unwrap();
    drop(f);
    assert_eq!(validate_dimensions(&path).unwrap(), (3, 2));
    assert!(mmap_shared_cache(&path).is_err());

    // A corrupted header is still rejected.
    let mut f = OpenOptions::new().write(true).open(&path).unwrap();
    f.seek(SeekFrom::Start(16)).unwrap();
    f.write_all(&[0xFF]).unwrap();
    drop(f);
    assert!(read_shared_cache_header(&path).is_err());
}

#[test]
fn trusted_open_skips_semantic_checks_but_keeps_structure() {
    let path = temp_file("trusted");
    write_tiny(&path);

    // Corrupt one count (torn write) without re-signing.
    let mut bytes = std::fs::read(&path).unwrap();
    let nnz = u64::from_le_bytes(bytes[32..40].try_into().unwrap()) as usize;
    let values_offset = u64::from_le_bytes(bytes[88..96].try_into().unwrap()) as usize;
    let last = values_offset + (nnz - 1) * 4;
    bytes[last..last + 4].copy_from_slice(&99u32.to_le_bytes());
    std::fs::write(&path, &bytes).unwrap();

    assert!(mmap_shared_cache(&path).is_err(), "strict must reject");
    let view =
        mmap_shared_cache_with(&path, &SharedCacheOpenOptions::TRUSTED).expect("trusted opens");
    assert_eq!(view.values_u32(), &[1, 2, 4, 99]);
    assert!(view.data_crc64().is_some(), "recorded, unverified");
    assert!(
        view.cell_libsize().is_some(),
        "stats block present, not compared"
    );

    // Checksum on, content scan off: still rejected by the CRC.
    let crc_only = SharedCacheOpenOptions {
        verify_checksum: true,
        validate_content: false,
        ..SharedCacheOpenOptions::TRUSTED
    };
    assert!(mmap_shared_cache_with(&path, &crc_only).is_err());

    // Structural damage is rejected even when trusted: break the canonical layout.
    let mut broken = bytes.clone();
    broken[88..96].copy_from_slice(&(values_offset as u64 + 64).to_le_bytes());
    resign(&mut broken);
    std::fs::write(&path, &broken).unwrap();
    assert!(mmap_shared_cache_with(&path, &SharedCacheOpenOptions::TRUSTED).is_err());
}

#[test]
fn access_patterns_open_successfully() {
    let path = temp_file("access");
    write_tiny(&path);
    for access in [
        AccessPattern::Normal,
        AccessPattern::Sequential,
        AccessPattern::Random,
    ] {
        let options = SharedCacheOpenOptions {
            access,
            ..SharedCacheOpenOptions::STRICT
        };
        let view = mmap_shared_cache_with(&path, &options).expect("open");
        assert_eq!(view.nnz(), 4);
    }
}

/// Golden fingerprint of a fully populated file. The on-disk bytes are a
/// pure function of the input: any change here is a format change and must
/// come with a format version bump and an updated constant.
#[test]
fn golden_bytes_are_deterministic() {
    const GOLDEN_LEN: usize = 1936;
    const GOLDEN_CRC64: u64 = 0x3995_12f4_092c_6dfb;

    let write = |path: &std::path::Path| {
        let (genes, barcodes, col_ptr, row_idx, values) = tiny_input();
        let ids = vec![
            "ENSG1".to_string(),
            "ENSG2".to_string(),
            "ENSG3".to_string(),
        ];
        let types = vec!["Gene Expression".to_string(); 3];
        let prov = sample_provenance();
        let spliced = [1u32, 1, 3, 2];
        let corrected = [0.5f32, 1.5, 3.5, 4.5];
        write_shared_cache(
            path,
            &SharedCacheWriteInput {
                genes: &genes,
                barcodes: &barcodes,
                col_ptr: &col_ptr,
                row_idx: &row_idx,
                values_u32: &values,
                feature_ids: Some(&ids),
                feature_types: Some(&types),
                provenance: Some(&prov),
                layers: &[
                    Layer {
                        name: "spliced",
                        values: LayerInput::U32(&spliced),
                    },
                    Layer {
                        name: "ambient_corrected",
                        values: LayerInput::F32(&corrected),
                    },
                ],
            },
        )
        .expect("write");
        std::fs::read(path).unwrap()
    };
    let a = write(&temp_file("golden_a"));
    let b = write(&temp_file("golden_b"));
    assert_eq!(a, b, "two writes of the same input must be byte-identical");
    assert_eq!(
        (a.len(), crc64_ecma(&a)),
        (GOLDEN_LEN, GOLDEN_CRC64),
        "on-disk bytes changed: len={} crc64={:#018x}",
        a.len(),
        crc64_ecma(&a)
    );
}
