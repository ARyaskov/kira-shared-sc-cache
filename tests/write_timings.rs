//! Instrumentation must preserve the byte stream and validation policy.
mod common;

use common::TempPath;
use kira_shared_sc_cache::{
    SharedCacheWriteInput, layers::VelocityPolicy, read_shared_cache_snapshot, write_shared_cache,
    write_shared_cache_timed,
};
use std::{fs, time::Instant};

#[test]
fn timed_and_standard_writers_produce_identical_bytes() {
    let normal = TempPath::file("timing", "normal");
    let measured = TempPath::file("timing", "measured");
    let input = SharedCacheWriteInput {
        genes: &["DUP".into(), "DUP".into()],
        feature_ids: Some(&["ID1".into(), "ID2".into()]),
        barcodes: &["cell".into()],
        col_ptr: &[0, 2],
        row_idx: &[0, 1],
        values_u32: &[4, u32::MAX],
        ..Default::default()
    };
    write_shared_cache(&normal, &input).unwrap();
    let start = Instant::now();
    let times = write_shared_cache_timed(&measured, &input, VelocityPolicy::ValidateTypes).unwrap();
    assert!(times.total() <= start.elapsed());
    assert_eq!(fs::read(&normal).unwrap(), fs::read(&measured).unwrap());
    let stored = read_shared_cache_snapshot(&measured).unwrap();
    assert_eq!(stored.values_u32(), input.values_u32);
}

#[test]
fn profiling_preserves_validation_and_existing_destination() {
    let path = TempPath::file("timing", "existing");
    let input = SharedCacheWriteInput {
        col_ptr: &[0],
        ..Default::default()
    };
    write_shared_cache_timed(&path, &input, VelocityPolicy::ValidateTypes).unwrap();
    let bytes = fs::read(&path).unwrap();
    assert!(
        write_shared_cache_timed(&path, &input, VelocityPolicy::RequireRawCountPartition).is_err()
    );
    assert_eq!(fs::read(&path).unwrap(), bytes);
}
