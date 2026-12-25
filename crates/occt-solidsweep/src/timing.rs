//! Where a sweep spends its time: with `OCCT_SWEEP_TIMING` set, each stage prints the time since
//! the sweep began (on this thread).

use std::cell::Cell;
use std::time::Instant;

thread_local! {
    static START: Cell<Option<Instant>> = const { Cell::new(None) };
}

fn on() -> bool {
    std::env::var_os("OCCT_SWEEP_TIMING").is_some()
}

/// The sweep begins.
pub(crate) fn start() {
    if on() {
        START.with(|s| s.set(Some(Instant::now())));
    }
}

/// A stage ends.
pub(crate) fn mark(what: &str) {
    if on() {
        if let Some(t) = START.with(|s| s.get()) {
            eprintln!(
                "timing: {:>9.3} ms  {what}",
                t.elapsed().as_secs_f64() * 1e3
            );
        }
    }
}
