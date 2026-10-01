#![no_main]
//! The reader must never panic or misbehave on arbitrary bytes: every
//! outcome is either a validated view or a `SharedCacheError`.

mod common;

use kira_shared_sc_cache::{SharedCacheOpenOptions, mmap_shared_cache_with};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let input = common::Input::new(data);
    for options in [SharedCacheOpenOptions::STRICT, SharedCacheOpenOptions::TRUSTED] {
        if let Ok(view) = mmap_shared_cache_with(input.path(), &options) {
            // Touch every accessor so out-of-bounds views would surface.
            let _ = view.col_ptr().iter().sum::<u64>();
            let _ = view.row_idx().iter().max();
            let _ = view.values_u32().iter().max();
            let _ = view.genes().iter().count();
            let _ = view.barcodes().iter().count();
            let _ = view.feature_ids().map(|t| t.iter().count());
            let _ = view.feature_types().map(|t| t.iter().count());
            let _ = view.provenance().cloned();
            let _ = view.cell_libsize().map(|s| s.iter().sum::<u64>());
            let _ = view.gene_totals().map(|s| s.iter().sum::<u64>());
            let _ = view.gene_n_cells().map(|s| s.iter().sum::<u32>());
            for meta in view.layers() {
                let _ = view.layer(&meta.name);
            }
            for cell in 0..view.n_cells() {
                let _ = view.cell_n_detected(cell);
            }
        }
    }
});
