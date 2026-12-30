//! Concurrent snapshot replacement regression tests.

mod common;
use common::mmap_expr_bin;
use kira_shared_sc_cache::*;
use std::sync::Barrier;
#[test]
fn competing_writers_publish_complete_snapshots() {
    let dir = common::TempPath::dir("cache", "threads");
    let path = dir.join("expr.bin");
    let gate = Barrier::new(6);
    std::thread::scope(|s| {
        for id in 1..=6 {
            let path = &path;
            let gate = &gate;
            s.spawn(move || {
                let data = vec![id as f32; 32768];
                gate.wait();
                write_expr_bin(path, 256, 128, &data).unwrap();
            });
        }
    });
    let mapped = mmap_expr_bin(&path).unwrap();
    assert!(mapped.values().iter().all(|&x| x == mapped.get(0, 0)));
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 1);
}
