//! Round-trip + corruption + validation tests for the shared organelle cache.

use std::fs::{File, OpenOptions};
use std::io::{Seek, SeekFrom, Write};
use std::path::PathBuf;
use std::time::{SystemTime, UNIX_EPOCH};

use kira_shared_sc_cache::{
    SHARED_CACHE_BASENAME, SharedCacheError, SharedCacheWriteInput, crc64_ecma, mmap_shared_cache,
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
        },
    )
    .expect("write");
}

fn temp_file(label: &str) -> PathBuf {
    let ts = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    std::env::temp_dir().join(format!("kira_shared_org_{label}_{ts}.bin"))
}

fn tiny_input() -> (Vec<String>, Vec<String>, Vec<u64>, Vec<u32>, Vec<u32>) {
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
        },
    )
    .expect("write");

    let view = mmap_shared_cache(&path).expect("mmap");
    assert_eq!(view.n_genes(), 3);
    assert_eq!(view.n_cells(), 2);
    assert_eq!(view.nnz(), 4);
    assert_eq!(view.genes(), genes.as_slice());
    assert_eq!(view.barcodes(), barcodes.as_slice());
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
    let _ = std::fs::remove_file(&path);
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
        },
    )
    .expect("write");

    // values_u32 is the last section: zero its final entry and re-sign so the
    // payload checksum passes and only validate_values can reject the file.
    let mut bytes = std::fs::read(&path).unwrap();
    let len = bytes.len();
    bytes[len - 4..].fill(0);
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();

    match mmap_shared_cache(&path) {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(message.contains("explicit zeros"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
    let _ = std::fs::remove_file(&path);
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
    let _ = std::fs::remove_file(&path);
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
    let _ = std::fs::remove_file(&path);
}

#[test]
fn accepts_legacy_format_1_0_without_payload_checksum() {
    let path = temp_file("legacy_1_0");
    write_tiny(&path);

    let mut bytes = std::fs::read(&path).unwrap();
    bytes[6..8].copy_from_slice(&0u16.to_le_bytes());
    bytes[128..136].fill(0);
    bytes[120..128].fill(0);
    let header_crc = crc64_ecma(&bytes[..HEADER_SIZE]);
    bytes[120..128].copy_from_slice(&header_crc.to_le_bytes());
    std::fs::write(&path, &bytes).unwrap();

    let view = mmap_shared_cache(&path).expect("legacy 1.0 must still open");
    assert_eq!(view.data_crc64(), None);
    assert_eq!(view.nnz(), 4);
    let _ = std::fs::remove_file(&path);
}

#[test]
fn rejects_legacy_format_1_0_with_nonzero_data_crc64() {
    let path = temp_file("legacy_bad");
    write_tiny(&path);

    let mut bytes = std::fs::read(&path).unwrap();
    bytes[6..8].copy_from_slice(&0u16.to_le_bytes());
    bytes[120..128].fill(0);
    let header_crc = crc64_ecma(&bytes[..HEADER_SIZE]);
    bytes[120..128].copy_from_slice(&header_crc.to_le_bytes());
    std::fs::write(&path, &bytes).unwrap();

    assert!(matches!(
        mmap_shared_cache(&path),
        Err(SharedCacheError::Format { .. })
    ));
    let _ = std::fs::remove_file(&path);
}

#[test]
fn rejects_future_minor_version() {
    let path = temp_file("future_minor");
    write_tiny(&path);

    let mut bytes = std::fs::read(&path).unwrap();
    bytes[6..8].copy_from_slice(&2u16.to_le_bytes());
    resign(&mut bytes);
    std::fs::write(&path, &bytes).unwrap();

    match mmap_shared_cache(&path) {
        Err(SharedCacheError::Format { message, .. }) => {
            assert!(message.contains("minor version"), "unexpected: {message}");
        }
        other => panic!("expected Format error, got {other:?}"),
    }
    let _ = std::fs::remove_file(&path);
}

#[test]
fn write_leaves_no_temp_file_and_replaces_existing_cache() {
    let dir = std::env::temp_dir().join(format!(
        "kira_shared_org_atomic_{}",
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    std::fs::create_dir_all(&dir).unwrap();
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
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn write_into_missing_directory_fails_without_side_effects() {
    let dir = std::env::temp_dir().join(format!(
        "kira_shared_org_missing_{}",
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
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
        },
    );
    assert!(matches!(res, Err(SharedCacheError::Io { .. })));
    assert!(!dir.exists());
}
