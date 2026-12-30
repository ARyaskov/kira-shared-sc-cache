#![no_main]
//! Exercise both value widths through the same strict header dispatch.
mod common;

use kira_shared_sc_cache::expr_bin::{TypedExprMmap, mmap_typed_expr};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let input = common::Input::new(data);
    // SAFETY: Each input owns a unique closed file until the view is dropped.
    match unsafe { mmap_typed_expr(input.path()) } {
        Ok(TypedExprMmap::F32(view)) => {
            assert_eq!(view.values().len(), view.genes() * view.samples());
            if let Some(last) = view.values().last() {
                assert_eq!(
                    view.get(view.genes() - 1, view.samples() - 1).to_bits(),
                    last.to_bits()
                );
            }
        }
        Ok(TypedExprMmap::U64(view)) => {
            assert_eq!(view.values().len(), view.genes() * view.samples());
            if let Some(last) = view.values().last() {
                assert_eq!(view.get(view.genes() - 1, view.samples() - 1), Some(*last));
            }
        }
        Err(_) => {}
    }
});
