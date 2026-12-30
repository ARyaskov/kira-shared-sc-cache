//! Generate deterministic, checked seeds with the public writers.
use kira_shared_sc_cache::expr_bin::{
    TypedExprMmap,
    counts::{ExprCountsWriteInput, write_expr_counts},
    read_typed_expr_snapshot,
};
use kira_shared_sc_cache::*;
use std::{fs, path::PathBuf};

fn resign(bytes: &mut [u8], header: usize, data_at: usize, hdr_at: usize) {
    let data = crc64_ecma(&bytes[header..]);
    bytes[data_at..data_at + 8].copy_from_slice(&data.to_le_bytes());
    bytes[hdr_at..hdr_at + 8].fill(0);
    let crc = crc64_ecma(&bytes[..header]);
    bytes[hdr_at..hdr_at + 8].copy_from_slice(&crc.to_le_bytes());
}

fn main() {
    let root = PathBuf::from(std::env::args_os().nth(1).unwrap());
    let sparse = root.join("organelle_read");
    let dense = root.join("expr_read");
    fs::create_dir_all(&sparse).unwrap();
    fs::create_dir_all(&dense).unwrap();
    let path = sparse.join("empty");
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            col_ptr: &[0],
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(read_shared_cache_snapshot(&path).unwrap().nnz(), 0);
    let path = sparse.join("one");
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &["A".into()],
            barcodes: &["c".into()],
            col_ptr: &[0, 1],
            row_idx: &[0],
            values_u32: &[4],
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(
        read_shared_cache_snapshot(&path).unwrap().values_u32(),
        &[4]
    );
    let mut bytes = fs::read(&path).unwrap();
    bytes[136] = 1;
    resign(&mut bytes, 256, 128, 120);
    let bad = sparse.join("reserved");
    fs::write(&bad, bytes).unwrap();
    assert!(read_shared_cache_snapshot(&bad).is_err());

    for n in 0..=1 {
        let path = dense.join(format!("counts-{n}"));
        write_expr_counts(
            &path,
            &ExprCountsWriteInput {
                genes: n,
                samples: n,
                values: &[u64::MAX][..n],
                ..Default::default()
            },
        )
        .unwrap();
        let TypedExprMmap::U64(view) = read_typed_expr_snapshot(&path).unwrap() else {
            panic!("wrong count type")
        };
        assert_eq!(view.values(), &[u64::MAX][..n]);
        let path = dense.join(format!("float-{n}"));
        write_expr_bin_with_metadata(
            &path,
            &ExprBinWriteInput {
                genes: n,
                samples: n,
                values: &[1.0][..n],
                transform: ExprTransform::LOG1P_CP10K,
                mode: ExprCacheMode::Cell,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(matches!(
            read_typed_expr_snapshot(&path),
            Ok(TypedExprMmap::F32(_))
        ));
        if n != 0 {
            let mut bytes = fs::read(&path).unwrap();
            bytes[128..132].copy_from_slice(&(-1.0f32).to_le_bytes());
            resign(&mut bytes, 128, 96, 104);
            let bad = dense.join("negative-log");
            fs::write(&bad, bytes).unwrap();
            assert!(read_typed_expr_snapshot(&bad).is_err());
        }
    }
}
