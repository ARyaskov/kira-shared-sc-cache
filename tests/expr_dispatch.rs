//! Verify automatic dispatch through the same typed reader contract.

mod common;
use common::{mmap_expr_bin, mmap_expr_counts, mmap_typed_expr, mmap_typed_expr_with};

use common::TempPath;
use kira_shared_sc_cache::expr_bin::{
    ExprOpenMode, TypedExprMmap,
    counts::{ExprCountsWriteInput, write_expr_counts},
};
use kira_shared_sc_cache::write_expr_bin;

#[test]
fn automatic_dispatch_keeps_zero_sized_arrays_typed() {
    let path = TempPath::file("typed-expression", "empty.bin");
    write_expr_bin(&path, 0, 3, &[]).unwrap();
    let TypedExprMmap::F32(floats) = mmap_typed_expr(&path).unwrap() else {
        panic!("expected floating-point cache");
    };
    assert_eq!((floats.genes(), floats.samples()), (0, 3));
    assert_eq!(floats.values(), &[]);
    assert!(floats.validation_status().checksum_verified);
    assert!(mmap_expr_counts(&path).is_err());
    drop(floats);

    write_expr_counts(
        &path,
        &ExprCountsWriteInput {
            genes: 0,
            samples: 3,
            ..Default::default()
        },
    )
    .unwrap();
    let TypedExprMmap::U64(counts) = mmap_typed_expr(&path).unwrap() else {
        panic!("expected exact-count cache");
    };
    assert_eq!((counts.genes(), counts.samples()), (0, 3));
    assert_eq!(counts.values(), &[]);
    assert!(counts.validation_status().checksum_verified);
    assert!(mmap_expr_bin(&path).is_err());
}

#[test]
fn automatic_dispatch_validates_the_same_payload_without_coercion() {
    let path = TempPath::file("typed-expression", "counts.bin");
    let expected = [16_777_217, 9_007_199_254_740_993];
    write_expr_counts(
        &path,
        &ExprCountsWriteInput {
            genes: 1,
            samples: 2,
            values: &expected,
            ..Default::default()
        },
    )
    .unwrap();
    let TypedExprMmap::U64(counts) = mmap_typed_expr(&path).unwrap() else {
        panic!("expected exact-count cache");
    };
    assert_eq!(counts.values(), expected);
    drop(counts);

    let mut data = std::fs::read(&path).unwrap();
    data[128] ^= 0x01;
    std::fs::write(&path, data).unwrap();
    assert!(mmap_typed_expr(&path).is_err());
    let TypedExprMmap::U64(counts) = mmap_typed_expr_with(&path, ExprOpenMode::Trusted).unwrap()
    else {
        panic!("trusted policy should preserve the detected type");
    };
    assert!(!counts.validation_status().checksum_verified);
    assert_eq!(counts.values(), &[16_777_216, 9_007_199_254_740_993]);
}
