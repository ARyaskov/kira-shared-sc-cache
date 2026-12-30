//! Strict and trusted reads regression tests.

mod common;
use common::{mmap_expr_bin, mmap_expr_bin_with};
use kira_shared_sc_cache::{expr_bin::ExprOpenMode, *};
#[test]
fn dense_policy_keeps_structural_checks() {
    let path = common::TempPath::file("cache", "policy");
    write_expr_bin(&path, 1, 2, &[1., 2.]).unwrap();
    assert!(
        mmap_expr_bin(&path)
            .unwrap()
            .validation_status()
            .checksum_verified
    );
    let mut data = std::fs::read(&path).unwrap();
    data[128] ^= 1;
    std::fs::write(&path, &data).unwrap();
    assert!(mmap_expr_bin(&path).is_err());
    let open = || mmap_expr_bin_with(&path, ExprOpenMode::Trusted);
    assert!(!open().unwrap().validation_status().content_verified);
    std::fs::write(&path, &data[..129]).unwrap();
    assert!(open().is_err());
}
