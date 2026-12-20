//! IntAna2d_IntPoint (IntAna2d_IntPoint.hxx/.lxx/.cxx): an intersection point with its parameter on the first
//! element and, unless the second element is implicit, on the second.

use crate::error::{Error, Result};
use occt_gp::precision::REAL_LAST;
use occt_gp::Pnt2d;

/// IntAna2d_IntPoint
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntPoint {
    u1: f64,
    u2: f64,
    p: Pnt2d,
    implicit: bool,
}

impl Default for IntPoint {
    /// IntAna2d_IntPoint(): everything at RealLast, not implicit.
    fn default() -> Self {
        IntPoint { u1: REAL_LAST, u2: REAL_LAST, p: Pnt2d::new(REAL_LAST, REAL_LAST), implicit: false }
    }
}

impl IntPoint {
    /// IntAna2d_IntPoint(X, Y, U1, U2)
    pub fn new(x: f64, y: f64, u1: f64, u2: f64) -> IntPoint {
        IntPoint { u1, u2, p: Pnt2d::new(x, y), implicit: false }
    }
    /// IntAna2d_IntPoint(X, Y, U1): the second element is implicit.
    pub fn new_implicit(x: f64, y: f64, u1: f64) -> IntPoint {
        IntPoint { u1, u2: REAL_LAST, p: Pnt2d::new(x, y), implicit: true }
    }
    /// SetValue(X, Y, U1, U2)
    #[inline]
    pub fn set_value(&mut self, x: f64, y: f64, u1: f64, u2: f64) {
        *self = IntPoint::new(x, y, u1, u2);
    }
    /// SetValue(X, Y, U1)
    #[inline]
    pub fn set_value_implicit(&mut self, x: f64, y: f64, u1: f64) {
        *self = IntPoint::new_implicit(x, y, u1);
    }
    /// Value()
    #[inline]
    pub fn value(&self) -> &Pnt2d {
        &self.p
    }
    /// SecondIsImplicit()
    #[inline]
    pub fn second_is_implicit(&self) -> bool {
        self.implicit
    }
    /// ParamOnFirst()
    #[inline]
    pub fn param_on_first(&self) -> f64 {
        self.u1
    }
    /// ParamOnSecond(): Standard_DomainError when the second element is implicit.
    #[inline]
    pub fn param_on_second(&self) -> Result<f64> {
        if self.implicit {
            return Err(Error::Domain);
        }
        Ok(self.u2)
    }
}
