//! Per-assay statistics regression tests.

mod common;
use common::{mmap_shared_cache, mmap_shared_cache_with};
use kira_shared_sc_cache::{modality::*, *};
#[test]
fn mixed_assays_have_distinct_denominators() {
    let path = common::TempPath::file("cache", "mixed");
    let rna = "Gene Expression";
    let types = [
        rna.into(),
        "Antibody Capture".into(),
        "CRISPR Guide Capture".into(),
        rna.into(),
    ];
    let mut input = SharedCacheWriteInput {
        genes: &["MT-A".into(), "CD4".into(), "Guide".into(), "X".into()],
        barcodes: &["01".into(), "02".into()],
        col_ptr: &[0, 4, 5],
        row_idx: &[0, 1, 2, 3, 1],
        values_u32: &[100, 500, 100, 900, 7],
        feature_types: Some(&types),
        ..Default::default()
    };
    write_shared_cache(&path, &input).unwrap();
    let m = mmap_shared_cache(&path).unwrap();
    assert_eq!(m.cell_libsize().unwrap(), [1600, 7]);
    assert_eq!(
        m.modality_stats(rna).unwrap(),
        ModalityStats {
            libsize: vec![1000, 0],
            detected: vec![2, 0]
        }
    );
    assert_eq!(m.cell_n_detected_for(0, rna), Ok(2));
    assert_eq!(m.feature_indices_for(rna).unwrap(), [0, 3]);
    assert!(m.cell_libsize_for("Peaks").is_err());
    assert_eq!(
        mmap_shared_cache_with(&path, &SharedCacheOpenOptions::TRUSTED)
            .unwrap()
            .modality_stats(rna),
        Err(ModalityError::Unverified)
    );
    drop(m);
    input.feature_types = None;
    write_shared_cache(&path, &input).unwrap();
    assert_eq!(
        mmap_shared_cache(&path).unwrap().modality_stats(rna),
        Err(ModalityError::MissingTypes)
    );
}

#[test]
fn reject_blank_types_without_restricting_the_vocabulary() {
    let path = common::TempPath::file("cache", "assays");
    let input = SharedCacheWriteInput {
        genes: &["A".into(), "B".into()],
        barcodes: &["cell".into()],
        col_ptr: &[0, 2],
        row_idx: &[0, 1],
        values_u32: &[5, 7],
        feature_types: Some(&["Gene Expression".into(), "Custom".into()]),
        ..Default::default()
    };
    write_shared_cache(&path, &input).unwrap();
    assert_eq!(
        mmap_shared_cache(&path)
            .unwrap()
            .cell_libsize_for("Custom")
            .unwrap(),
        [7]
    );
    let mut bytes = std::fs::read(&path).unwrap();
    for bad in ["", "  ", "\t"] {
        let malformed = SharedCacheWriteInput {
            feature_types: Some(&["Gene Expression".into(), bad.into()]),
            ..input
        };
        assert!(write_shared_cache(&path, &malformed).is_err());
        assert_eq!(std::fs::read(&path).unwrap(), bytes);
    }
    let i = bytes.windows(6).position(|v| v == b"Custom").unwrap();
    bytes[i..i + 6].fill(b' ');
    let payload = crc64_ecma(&bytes[256..]);
    bytes[128..136].copy_from_slice(&payload.to_le_bytes());
    bytes[120..128].fill(0);
    let header = crc64_ecma(&bytes[..256]);
    bytes[120..128].copy_from_slice(&header.to_le_bytes());
    std::fs::write(&path, bytes).unwrap();
    assert!(
        mmap_shared_cache(&path)
            .unwrap_err()
            .to_string()
            .contains("blank feature type")
    );
}

#[test]
fn prepared_queries_follow_each_snapshot_and_handle_empty_cells() {
    let path = common::TempPath::file("cache", "index");
    let create = |types: &[String]| {
        let input = SharedCacheWriteInput {
            genes: &["A".into(), "B".into(), "C".into()],
            barcodes: &["1".into(), "2".into()],
            col_ptr: &[0, 3, 3],
            row_idx: &[0, 1, 2],
            values_u32: &[11, 13, 17],
            feature_types: Some(types),
            ..Default::default()
        };
        write_shared_cache(&path, &input).unwrap();
        mmap_shared_cache(&path).unwrap()
    };
    let first = create(&["RNA".into(), "RNA".into(), "ADT".into()]);
    let adt = first.modality("ADT").unwrap();
    let second = create(&["ADT".into(), "RNA".into(), "RNA".into()]);
    assert_eq!(adt.cell_libsize(0), Ok(17));
    assert_eq!(second.modality("ADT").unwrap().cell_libsize(0), Ok(11));
    assert_eq!(adt.cell_n_detected(1), Ok(0));
    assert_eq!(
        adt.cell_n_detected(usize::MAX),
        Err(ModalityError::InvalidCell)
    );
    assert_eq!(adt.cell_libsize(2), Err(ModalityError::InvalidCell));
    assert_eq!(first.cell_libsize_for("RNA").unwrap(), [24, 0]);
    assert_eq!(first.cell_n_detected_for(0, "RNA"), Ok(2));
    assert_eq!(first.cell_n_detected_for(0, "ADT"), Ok(1));
    assert_eq!(adt.stats(), first.modality_stats("ADT").unwrap());
}
