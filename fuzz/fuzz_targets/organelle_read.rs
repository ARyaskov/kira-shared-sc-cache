#![no_main]
//! The reader must never panic or misbehave on arbitrary bytes: every
//! outcome is either a validated view or a `SharedCacheError`.

mod common;

use kira_shared_sc_cache::{mmap_shared_cache, read_shared_cache_owned};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let input = common::Input::new(data);
    // SAFETY: Each input owns a unique closed file until the view is dropped.
    if let Ok(view) = unsafe { mmap_shared_cache(input.path()) } {
        let owned = read_shared_cache_owned(input.path()).expect("validated cache must load");
        assert_eq!(view.genes().len(), view.n_genes());
        assert_eq!(view.barcodes().len(), view.n_cells());
        assert_eq!(view.col_ptr().len(), view.n_cells() + 1);
        assert_eq!(view.row_idx().len(), view.nnz());
        assert_eq!(view.values_u32().len(), view.nnz());
        assert_eq!(view.genes().to_vec(), owned.genes);
        assert_eq!(view.barcodes().to_vec(), owned.barcodes);
        assert_eq!(view.col_ptr(), owned.col_ptr);
        assert_eq!(view.row_idx(), owned.row_idx);
        assert_eq!(view.values_u32(), owned.values_u32);
    }
});
