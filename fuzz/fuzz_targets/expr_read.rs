#![no_main]
//! The `expr.bin` reader must never panic on arbitrary bytes.

mod common;

use kira_shared_sc_cache::mmap_expr_bin;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let input = common::Input::new(data);
    if let Ok(view) = mmap_expr_bin(input.path()) {
        let values = view.values();
        assert_eq!(values.len(), view.genes * view.samples);
        if let Some(last) = values.last() {
            assert_eq!(
                view.get(view.genes - 1, view.samples - 1).to_bits(),
                last.to_bits()
            );
        }
    }
});
