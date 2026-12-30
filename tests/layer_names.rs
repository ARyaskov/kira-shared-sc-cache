//! Layer name validation regression tests.

mod common;
use common::mmap_shared_cache;
use kira_shared_sc_cache::*;
#[test]
fn layer_names_round_trip_or_leave_destination_untouched() {
    let path = common::TempPath::file("cache", "names");
    let write = |name: &str| {
        write_shared_cache(
            &path,
            &SharedCacheWriteInput {
                col_ptr: &[0],
                layers: &[Layer {
                    name,
                    values: LayerInput::U32(&[]),
                }],
                ..Default::default()
            },
        )
    };
    let name = "\u{03bb}".repeat(16);
    write(&name).unwrap();
    for invalid in ["a\0b", "a\0", "\0", ""] {
        assert!(write(invalid).is_err());
    }
    assert_eq!(
        mmap_shared_cache(&path)
            .unwrap()
            .layers()
            .next()
            .unwrap()
            .name,
        name
    );
}
