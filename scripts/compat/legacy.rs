//! Run from the temporary harness in check_legacy.py.
use std::path::Path;

fn main() {
    let path = Path::new("sparse.bin");
    let genes = ["A".into(), "B".into()];
    let cells = ["X".into(), "Y".into(), "Z".into()];
    let legacy = old::SharedCacheWriteInput {
        genes: &genes,
        barcodes: &cells,
        col_ptr: &[0, 1, 1, 3],
        row_idx: &[1, 0, 1],
        values_u32: &[3, 2, 8],
    };
    old::write_shared_cache(path, &legacy).unwrap();
    let view = current::mmap_shared_cache(path).unwrap();
    assert_eq!(view.genes().to_vec(), genes);
    assert_eq!(view.barcodes().to_vec(), cells);
    assert_eq!(view.values_u32(), legacy.values_u32);
    assert_eq!(view.col_ptr(), legacy.col_ptr);
    assert_eq!(view.row_idx(), legacy.row_idx);
    drop(view);

    for invalid in [
        old::SharedCacheWriteInput {
            values_u32: &[0, 2, 8],
            ..legacy
        },
        old::SharedCacheWriteInput {
            barcodes: &["X".into(), "X".into(), "Z".into()],
            ..legacy
        },
    ] {
        old::write_shared_cache(path, &invalid).unwrap();
        old::mmap_shared_cache(path).unwrap();
        assert!(current::mmap_shared_cache(path).is_err());
    }
    current::write_shared_cache(
        path,
        &current::SharedCacheWriteInput {
            genes: &genes,
            barcodes: &cells,
            col_ptr: legacy.col_ptr,
            row_idx: legacy.row_idx,
            values_u32: legacy.values_u32,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(old::mmap_shared_cache(path).is_err());

    let expr = Path::new("expr.bin");
    let data = [0., 0., 2., 3., 0., 8.];
    old::write_expr_bin(expr, 2, 3, &data).unwrap();
    let view = current::mmap_expr_bin(expr).unwrap();
    assert_eq!((view.genes(), view.samples()), (2, 3));
    assert_eq!(view.values(), data);
    drop(view);
    current::write_expr_bin(expr, 2, 3, &data).unwrap();
    assert!(old::mmap_expr_bin(expr).is_err());
    println!("Legacy compatibility and migration rejection checks passed.");
}
