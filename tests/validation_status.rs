//! Validation status and block dimensions regression tests.

mod common;
use common::mmap_shared_cache_with;
use kira_shared_sc_cache::*;
#[test]
fn trusted_open_checks_shapes_and_reports_validation() {
    let path = common::TempPath::file("cache", "stats");
    write_shared_cache(
        &path,
        &SharedCacheWriteInput {
            genes: &["A".into(), "B".into()],
            col_ptr: &[0],
            ..Default::default()
        },
    )
    .unwrap();
    let open = |o| mmap_shared_cache_with(&path, &o);
    for o in [
        SharedCacheOpenOptions::STRICT,
        SharedCacheOpenOptions::TRUSTED,
    ] {
        let v = open(o).unwrap().validation_status();
        assert_eq!(v.content_verified, o.validate_content);
        assert_eq!(v.checksum_verified, o.verify_checksum);
    }
    let mut b = std::fs::read(&path).unwrap();
    let table = u64::from_le_bytes(b[104..112].try_into().unwrap()) as usize;
    // Shrink the middle block by one element without moving the following aligned section.
    b[table + 80..table + 88].copy_from_slice(&8u64.to_le_bytes());
    std::fs::write(&path, b).unwrap();
    assert!(matches!(
        open(SharedCacheOpenOptions::TRUSTED),
        Err(SharedCacheError::StatisticsLength {
            block: "GeneTotals",
            entries: 2,
            bytes: 8,
            ..
        })
    ));
}
