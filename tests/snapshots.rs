//! The strict snapshot readers share the mmap format checks and own their bytes.

mod common;
use common::{mmap_expr_bin, mmap_shared_cache};

use std::fs;

use common::TempPath;
use kira_shared_sc_cache::expr_bin::{
    TypedExprMmap,
    counts::{ExprCountsWriteInput, read_expr_counts_snapshot, write_expr_counts_with_ids},
    read_typed_expr_snapshot, write_expr_bin_with_ids,
};
use kira_shared_sc_cache::{
    ExprBinWriteInput, ExprCacheMode, ExprTransform, Layer, LayerInput, LayerValues,
    SharedCacheWriteInput, read_expr_bin_snapshot, read_shared_cache_owned,
    read_shared_cache_owned_full, read_shared_cache_snapshot, write_shared_cache,
};

#[test]
fn korg_snapshot_and_owned_results_survive_in_place_truncation() {
    let path = TempPath::file("kira_snapshot", "sparse");
    let ids = ["ENSG-A".to_owned(), "ENSG-B".to_owned()];
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &["DUP".to_owned(), "DUP".to_owned()],
            barcodes: &["cell-1".to_owned(), "cell-2".to_owned()],
            col_ptr: &[0, 1, 3],
            row_idx: &[1, 0, 1],
            values_u32: &[2, 3, 7],
            feature_ids: Some(&ids),
            feature_types: Some(&["Gene Expression".to_owned(), "Antibody Capture".to_owned()]),
            layers: &[Layer {
                name: "ambient_corrected",
                values: LayerInput::F32(&[1.5, 2.25, 7.0]),
            }],
            ..Default::default()
        },
    )
    .unwrap();

    let mapped = mmap_shared_cache(&path).unwrap();
    let snapshot = read_shared_cache_snapshot(&path).unwrap();
    assert_eq!(snapshot.validation_status(), mapped.validation_status());
    assert_eq!(snapshot.data_crc64(), mapped.data_crc64());
    assert_eq!(snapshot.gene_totals(), mapped.gene_totals());
    drop(mapped);

    let base = read_shared_cache_owned(&path).unwrap();
    let full = read_shared_cache_owned_full(&path).unwrap();
    fs::write(&path, b"").unwrap();

    assert_eq!(snapshot.col_ptr(), &[0, 1, 3]);
    assert_eq!(snapshot.row_idx(), &[1, 0, 1]);
    assert_eq!(snapshot.values_u32(), &[2, 3, 7]);
    assert_eq!(snapshot.cell_libsize(), Some(&[2u64, 10][..]));
    assert_eq!(snapshot.feature_ids().unwrap().to_vec(), ids);
    assert_eq!(snapshot.barcodes().to_vec(), ["cell-1", "cell-2"]);
    match snapshot.layer("ambient_corrected").unwrap() {
        LayerValues::F32(values) => assert_eq!(values, &[1.5, 2.25, 7.0]),
        _ => panic!("expected f32 layer"),
    }
    assert_eq!(base.values_u32, vec![2, 3, 7]);
    assert_eq!(full.feature_ids.as_deref(), Some(ids.as_slice()));
    assert!(read_shared_cache_snapshot(&path).is_err());
    assert!(read_shared_cache_owned(&path).is_err());
    assert!(read_shared_cache_owned_full(&path).is_err());
}

#[test]
fn dense_snapshots_preserve_width_metadata_and_exact_values_after_source_changes() {
    let floats = TempPath::file("kira_snapshot", "f32");
    let counts = TempPath::file("kira_snapshot", "u64");
    let genes = ["DUP".to_owned(), "DUP".to_owned()];
    let ids = ["ENSG-A".to_owned(), "ENSG-B".to_owned()];
    let samples = ["s1".to_owned(), "s2".to_owned(), "s3".to_owned()];
    write_expr_bin_with_ids(
        &floats,
        &ExprBinWriteInput {
            genes: 2,
            samples: 3,
            values: &[0.0, 0.5, 1.0, 0.1, 2.0, 3.0],
            mode: ExprCacheMode::Sample,
            transform: ExprTransform::LOG1P_CP10K,
            gene_names: Some(&genes),
            sample_names: Some(&samples),
        },
        Some(&ids),
    )
    .unwrap();
    write_expr_counts_with_ids(
        &counts,
        &ExprCountsWriteInput {
            genes: 2,
            samples: 3,
            values: &[1, 0, 16_777_217, 2, u64::MAX, 3],
            mode: ExprCacheMode::Sample,
            gene_names: Some(&genes),
            sample_names: Some(&samples),
        },
        Some(&ids),
    )
    .unwrap();

    assert!(read_expr_counts_snapshot(&floats).is_err());
    assert!(read_expr_bin_snapshot(&counts).is_err());
    let float_view = read_expr_bin_snapshot(&floats).unwrap();
    let count_view = read_expr_counts_snapshot(&counts).unwrap();
    let TypedExprMmap::U64(typed_count) = read_typed_expr_snapshot(&counts).unwrap() else {
        panic!("expected u64 snapshot");
    };
    let TypedExprMmap::F32(typed_float) = read_typed_expr_snapshot(&floats).unwrap() else {
        panic!("expected f32 snapshot");
    };

    fs::remove_file(&floats).unwrap();
    fs::write(&counts, b"corrupt").unwrap();

    assert!(float_view.validation_status().content_verified);
    assert_eq!(float_view.transform(), ExprTransform::LOG1P_CP10K);
    assert_eq!(float_view.gene_names().unwrap().to_vec(), genes);
    assert_eq!(float_view.feature_ids().unwrap().to_vec(), ids);
    assert_eq!(float_view.sample_names().unwrap().to_vec(), samples);
    assert_eq!(float_view.values(), &[0.0, 0.5, 1.0, 0.1, 2.0, 3.0]);
    assert_eq!(float_view.values(), typed_float.values());
    assert!(count_view.validation_status().checksum_verified);
    assert_eq!(count_view.feature_ids().unwrap().to_vec(), ids);
    assert_eq!(count_view.values(), &[1, 0, 16_777_217, 2, u64::MAX, 3]);
    assert_eq!(count_view.values(), typed_count.values());
    assert!(read_typed_expr_snapshot(&floats).is_err());
    assert!(read_typed_expr_snapshot(&counts).is_err());
}

#[test]
fn snapshots_reject_the_same_corrupt_payload_as_strict_mmap() {
    let sparse = TempPath::file("kira_snapshot", "bad_sparse");
    let dense = TempPath::file("kira_snapshot", "bad_dense");
    write_shared_cache(
        &sparse,
        &SharedCacheWriteInput {
            col_ptr: &[0],
            ..Default::default()
        },
    )
    .unwrap();
    kira_shared_sc_cache::write_expr_bin(&dense, 1, 1, &[2.0]).unwrap();

    let mut sparse_bytes = fs::read(&sparse).unwrap();
    let col_ptr_offset = u64::from_le_bytes(sparse_bytes[72..80].try_into().unwrap()) as usize;
    sparse_bytes[col_ptr_offset] ^= 1;
    fs::write(&sparse, sparse_bytes).unwrap();

    let mut dense_bytes = fs::read(&dense).unwrap();
    dense_bytes[128] ^= 1;
    fs::write(&dense, dense_bytes).unwrap();

    let sparse_error = read_shared_cache_snapshot(&sparse).unwrap_err().to_string();
    assert!(sparse_error.contains("data_crc64 mismatch"));
    assert_eq!(
        sparse_error,
        mmap_shared_cache(&sparse).unwrap_err().to_string()
    );
    let dense_error = read_expr_bin_snapshot(&dense).unwrap_err().to_string();
    assert!(dense_error.contains("data_crc64 mismatch"));
    assert_eq!(dense_error, mmap_expr_bin(&dense).unwrap_err().to_string());
}
