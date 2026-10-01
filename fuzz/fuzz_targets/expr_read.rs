#![no_main]
//! The `expr.bin` reader must never panic on arbitrary bytes.

mod common;

use kira_shared_sc_cache::mmap_expr_bin;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let input = common::Input::new(data);
    if let Ok(view) = mmap_expr_bin(input.path()) {
        let _ = view.values().iter().sum::<f32>();
        let _ = view.gene_names().map(|t| t.iter().count());
        let _ = view.sample_names().map(|t| t.iter().count());
        if view.genes() > 0 && view.samples() > 0 {
            let _ = view.get(view.genes() - 1, view.samples() - 1);
        }
    }
});
