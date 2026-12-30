//! A valid checksum is insufficient to establish canonical encoding.
mod common;
use common::TempPath;
use common::{mmap_expr_bin, mmap_shared_cache, mmap_shared_cache_with};
use kira_shared_sc_cache::*;
use std::fs;
fn resign(bytes: &mut [u8], header: usize, data_at: usize, hdr_at: usize) {
    let data = crc64_ecma(&bytes[header..]);
    bytes[data_at..data_at + 8].copy_from_slice(&data.to_le_bytes());
    bytes[hdr_at..hdr_at + 8].fill(0);
    let crc = crc64_ecma(&bytes[..header]);
    bytes[hdr_at..hdr_at + 8].copy_from_slice(&crc.to_le_bytes());
}
#[test]
fn reserved_header_and_padding_have_distinct_cost_policies() {
    let path = TempPath::file("canonical", "korg");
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
    let original = fs::read(&path).unwrap();
    for offset in [136, 255, 319] {
        let mut bytes = original.clone();
        assert_eq!(bytes[offset], 0);
        bytes[offset] = 1;
        resign(&mut bytes, 256, 128, 120);
        fs::write(&path, bytes).unwrap();
        assert!(mmap_shared_cache(&path).is_err());
        assert!(read_shared_cache_snapshot(&path).is_err());
        assert_eq!(
            mmap_shared_cache_with(&path, &SharedCacheOpenOptions::TRUSTED).is_ok(),
            offset >= 256
        );
        assert_eq!(read_shared_cache_header(&path).is_ok(), offset >= 256);
    }
}
#[test]
fn dense_padding_before_optional_table_is_canonical() {
    let path = TempPath::file("canonical", "expr");
    write_expr_bin_with_metadata(
        &path,
        &ExprBinWriteInput {
            genes: 1,
            samples: 1,
            values: &[1.0],
            sample_names: Some(&["s".into()]),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(mmap_expr_bin(&path).is_ok());
    let mut bytes = fs::read(&path).unwrap();
    bytes[132] = 1;
    resign(&mut bytes, 128, 96, 104);
    fs::write(&path, bytes).unwrap();
    assert!(mmap_expr_bin(&path).is_err());
    assert!(read_expr_bin_snapshot(&path).is_err());
}
