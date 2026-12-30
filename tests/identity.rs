//! Lossless axis transfer regression tests.

mod common;
use common::mmap_expr_bin;
use kira_shared_sc_cache::*;
#[test]
fn repeated_symbols_keep_distinct_ids_and_layers() {
    let path = common::TempPath::file("cache", "ids");
    let names = ["X".into(), "X".into()];
    let ids = ["G1".into(), "G2".into()];
    let input = SharedCacheWriteInput {
        genes: &names,
        barcodes: &["001".into()],
        col_ptr: &[0, 2],
        row_idx: &[0, 1],
        values_u32: &[2, 3],
        feature_ids: Some(&ids),
        feature_types: Some(&["RNA".into(), "ADT".into()]),
        layers: &[Layer {
            name: "s",
            values: LayerInput::U32(&[0, 1]),
        }],
        provenance: Some(&Provenance {
            sample_id: Some("S1".into()),
            ..Default::default()
        }),
    };
    write_shared_cache(&path, &input).unwrap();
    let original = std::fs::read(&path).unwrap();
    let mut full = read_shared_cache_owned_full(&path).unwrap();
    full.write(&path).unwrap();
    assert_eq!(original, std::fs::read(&path).unwrap());
    full.feature_ids.as_mut().unwrap()[0].clear();
    assert!(full.write(&path).is_err());
    let float = ExprBinWriteInput {
        genes: 2,
        samples: 1,
        values: &[1., 2.],
        mode: ExprCacheMode::Cell,
        transform: ExprTransform::RAW_COUNTS,
        gene_names: Some(&names),
        sample_names: None,
    };
    expr_bin::write_expr_bin_with_ids(&path, &float, Some(&ids)).unwrap();
    let m = mmap_expr_bin(&path).unwrap();
    assert_eq!(m.feature_ids().unwrap().to_vec(), ids);
    assert_eq!(m.gene_names().unwrap().to_vec(), names);
}
