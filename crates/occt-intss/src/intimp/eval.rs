//! Surface evaluations made by IntImp / IntWalk, counted per thread.
//!
//! Every Value / D1 / D2 that the ported IntImp_Int2S, IntWalk_PWalking (and its private Extrema_GenLocateExtPS
//! helper) make goes through these functions, so a test can compare the number of evaluations with OCCT's (the
//! oracle wraps its surfaces in a counting Adaptor3d_Surface). Equal counts mean the same path through every
//! solver and every step-control branch, not just the same end points.

use crate::adaptor::Surface;
use crate::Result;
use occt_geom::{SurfD1, SurfD2};
use occt_gp::Pnt;
use std::cell::Cell;

thread_local! {
    static COUNT_D0: Cell<u64> = const { Cell::new(0) };
    static COUNT_D1: Cell<u64> = const { Cell::new(0) };
    static COUNT_D2: Cell<u64> = const { Cell::new(0) };
}

/// The counts on this thread since the last reset: [Value/D0, D1, D2].
pub fn counts() -> [u64; 3] {
    [
        COUNT_D0.with(Cell::get),
        COUNT_D1.with(Cell::get),
        COUNT_D2.with(Cell::get),
    ]
}

/// Sets this thread's counts to zero.
pub fn reset_counts() {
    COUNT_D0.with(|c| c.set(0));
    COUNT_D1.with(|c| c.set(0));
    COUNT_D2.with(|c| c.set(0));
}

/// Adaptor3d_HSurfaceTool::Value / Adaptor3d_Surface::Value.
#[inline(always)]
pub fn value(s: &Surface, u: f64, v: f64) -> Result<Pnt> {
    COUNT_D0.with(|c| c.set(c.get() + 1));
    Ok(s.value(u, v)?)
}

/// Adaptor3d_HSurfaceTool::D1 / Adaptor3d_Surface::D1.
#[inline(always)]
pub fn d1(s: &Surface, u: f64, v: f64) -> Result<SurfD1> {
    COUNT_D1.with(|c| c.set(c.get() + 1));
    Ok(s.d1(u, v)?)
}

/// Counts `n` calls of D1 that OCCT makes where their result is known already.
pub fn count_d1(n: u64) {
    COUNT_D1.with(|c| c.set(c.get() + n));
}

/// D1 where only the point is needed: the same point to the last bit, and counted as D1.
#[inline(always)]
pub fn d1_point(s: &Surface, u: f64, v: f64) -> Result<Pnt> {
    COUNT_D1.with(|c| c.set(c.get() + 1));
    Ok(s.d1_point(u, v)?)
}

/// Adaptor3d_Surface::D2.
#[inline(always)]
pub fn d2(s: &Surface, u: f64, v: f64) -> Result<SurfD2> {
    COUNT_D2.with(|c| c.set(c.get() + 1));
    Ok(s.d2(u, v)?)
}
