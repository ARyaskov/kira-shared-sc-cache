//! Per-assay statistics regression tests.

mod common;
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
