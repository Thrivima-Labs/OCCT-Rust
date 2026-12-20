//! Port of `BOPTools_Parallel.hxx` (OCCT 8.0.2), sequential mode.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

/// Sequential runner mirroring `BOPTools_Parallel::Perform` when `RunParallel == false`.
pub struct Parallel;

impl Parallel {
    #[inline]
    pub fn perform<T, F>(_run_parallel: bool, items: &mut [T], mut f: F)
    where
        F: FnMut(&mut T),
    {
        for item in items {
            f(item);
        }
    }

    #[inline]
    pub fn perform_with_context<T, C, F>(
        _run_parallel: bool,
        items: &mut [T],
        ctx: &mut C,
        mut f: F,
    ) where
        F: FnMut(&mut T, &mut C),
    {
        for item in items {
            f(item, ctx);
        }
    }
}
