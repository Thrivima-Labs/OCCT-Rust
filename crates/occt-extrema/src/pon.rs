//! Extrema_POnCurv, Extrema_POnSurf: a parameter (or a (u, v) pair) and the point there.

use occt_gp::Pnt;

/// Extrema_POnCurv
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct POnCurv {
    pub u: f64,
    pub p: Pnt,
}

impl POnCurv {
    #[inline]
    pub fn new(u: f64, p: Pnt) -> POnCurv {
        POnCurv { u, p }
    }
    #[inline]
    pub fn parameter(&self) -> f64 {
        self.u
    }
    #[inline]
    pub fn value(&self) -> Pnt {
        self.p
    }
}

/// Extrema_POnSurf
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct POnSurf {
    pub u: f64,
    pub v: f64,
    pub p: Pnt,
}

impl POnSurf {
    #[inline]
    pub fn new(u: f64, v: f64, p: Pnt) -> POnSurf {
        POnSurf { u, v, p }
    }
    #[inline]
    pub fn parameter(&self) -> (f64, f64) {
        (self.u, self.v)
    }
    #[inline]
    pub fn value(&self) -> Pnt {
        self.p
    }
}
