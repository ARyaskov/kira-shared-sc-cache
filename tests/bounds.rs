//! Reader bounds and legacy values regression tests.

mod common;
use kira_shared_sc_cache::*;
#[test]
fn invalid_legacy_layout_and_nonfinite_values_fail_cleanly() {
    let path = common::TempPath::file("cache", "legacy");
    for (dim, body) in [(1u32 << 31, vec![]), (1, f32::NAN.to_le_bytes().to_vec())] {
        let mut bytes = b"KIRAMTX\0".to_vec();
        for field in [1, dim, dim, 0] {
            bytes.extend(field.to_le_bytes());
        }
        bytes.extend(body);
        std::fs::write(&path, bytes).unwrap();
        assert!(mmap_expr_bin(&path).is_err());
    }
}
#[test]
fn impossible_block_count_is_rejected_before_reservation() {
    let path = common::TempPath::file("cache", "blocks");
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            col_ptr: &[0],
            ..Default::default()
        },
    )
    .unwrap();
    let mut bytes = std::fs::read(&path).unwrap();
    bytes[96..104].copy_from_slice(&u64::MAX.to_le_bytes());
    bytes[120..128].fill(0);
    let crc = crc64_ecma(&bytes[..256]);
    bytes[120..128].copy_from_slice(&crc.to_le_bytes());
    std::fs::write(&path, bytes).unwrap();
    assert!(mmap_shared_cache(&path).is_err());
}
