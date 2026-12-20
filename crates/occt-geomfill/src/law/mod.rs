//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKGeomAlgo/Law`:
//! `Law.cxx`, `Law_Function.cxx`, `Law_Constant.cxx`, `Law_Linear.cxx`, `Law_S.cxx`,
//! `Law_BSpline.cxx`, `Law_BSplineKnotSplitting.cxx`, `Law_BSpFunc.cxx`,
//! `Law_Interpolate.cxx`, `Law_Interpol.cxx`, `Law_Composite.cxx`.

pub mod bspline;
pub mod funcs;
pub mod interpolate;
pub mod util;

pub use bspline::{LawBSpline, LawBSplineKnotSplitting};
pub use funcs::{LawBSpFunc, LawComposite, LawConstant, LawInterpol, LawLinear, LawS};
pub use interpolate::LawInterpolate;
pub use util::{mix_bnd, mix_bnd_poles, mix_tgt, reparametrize, scale, scale_cub};

use occt_geom::Shape;
use std::sync::Arc;

use crate::Result;

/// Trait mirroring `Law_Function`.
pub trait LawFunction {
    /// `Law_Function::Continuity`.
    fn continuity(&self) -> Result<Shape>;
    /// `Law_Function::NbIntervals`.
    fn nb_intervals(&self, s: Shape) -> Result<i32>;
    /// `Law_Function::Intervals` (fills `t`, which must have length `nb_intervals(s) + 1`).
    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()>;
    /// `Law_Function::Value`.
    fn value(&mut self, x: f64) -> Result<f64>;
    /// `Law_Function::D1` -> `(f, d)`.
    fn d1(&mut self, x: f64) -> Result<(f64, f64)>;
    /// `Law_Function::D2` -> `(f, d, d2)`.
    fn d2(&mut self, x: f64) -> Result<(f64, f64, f64)>;
    /// `Law_Function::Trim`.
    fn trim(&self, pfirst: f64, plast: f64, tol: f64) -> Result<LawFunc>;
    /// `Law_Function::Bounds` -> `(pfirst, plast)`.
    fn bounds(&mut self) -> Result<(f64, f64)>;
}

/// Closed enum of OCCT `Law_Function` concrete classes (`Law_S` and `Law_Interpol`
/// are represented by `LawFunc::BSpFunc`).
#[derive(Clone, Debug)]
pub enum LawFunc {
    Constant(LawConstant),
    Linear(LawLinear),
    BSpFunc(LawBSpFunc),
    Composite(LawComposite),
}

/// Shared handle mirroring `occ::handle<Law_Function>`.
pub type HLawFunction = Arc<LawFunc>;

impl LawFunc {
    pub fn from_constant(c: LawConstant) -> Self {
        LawFunc::Constant(c)
    }
    pub fn from_linear(l: LawLinear) -> Self {
        LawFunc::Linear(l)
    }
    pub fn from_bspfunc(b: LawBSpFunc) -> Self {
        LawFunc::BSpFunc(b)
    }
    pub fn from_composite(c: LawComposite) -> Self {
        LawFunc::Composite(c)
    }
    pub fn as_bspfunc(&self) -> Option<&LawBSpFunc> {
        match self {
            LawFunc::BSpFunc(b) => Some(b),
            _ => None,
        }
    }
    pub fn as_composite_mut(&mut self) -> Option<&mut LawComposite> {
        match self {
            LawFunc::Composite(c) => Some(c),
            _ => None,
        }
    }
}

impl LawFunction for LawFunc {
    fn continuity(&self) -> Result<Shape> {
        match self {
            LawFunc::Constant(l) => l.continuity(),
            LawFunc::Linear(l) => l.continuity(),
            LawFunc::BSpFunc(l) => l.continuity(),
            LawFunc::Composite(l) => l.continuity(),
        }
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        match self {
            LawFunc::Constant(l) => l.nb_intervals(s),
            LawFunc::Linear(l) => l.nb_intervals(s),
            LawFunc::BSpFunc(l) => l.nb_intervals(s),
            LawFunc::Composite(l) => l.nb_intervals(s),
        }
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        match self {
            LawFunc::Constant(l) => l.intervals(t, s),
            LawFunc::Linear(l) => l.intervals(t, s),
            LawFunc::BSpFunc(l) => l.intervals(t, s),
            LawFunc::Composite(l) => l.intervals(t, s),
        }
    }

    fn value(&mut self, x: f64) -> Result<f64> {
        match self {
            LawFunc::Constant(l) => l.value(x),
            LawFunc::Linear(l) => l.value(x),
            LawFunc::BSpFunc(l) => l.value(x),
            LawFunc::Composite(l) => l.value(x),
        }
    }

    fn d1(&mut self, x: f64) -> Result<(f64, f64)> {
        match self {
            LawFunc::Constant(l) => l.d1(x),
            LawFunc::Linear(l) => l.d1(x),
            LawFunc::BSpFunc(l) => l.d1(x),
            LawFunc::Composite(l) => l.d1(x),
        }
    }

    fn d2(&mut self, x: f64) -> Result<(f64, f64, f64)> {
        match self {
            LawFunc::Constant(l) => l.d2(x),
            LawFunc::Linear(l) => l.d2(x),
            LawFunc::BSpFunc(l) => l.d2(x),
            LawFunc::Composite(l) => l.d2(x),
        }
    }

    fn trim(&self, pfirst: f64, plast: f64, tol: f64) -> Result<LawFunc> {
        match self {
            LawFunc::Constant(l) => l.trim(pfirst, plast, tol),
            LawFunc::Linear(l) => l.trim(pfirst, plast, tol),
            LawFunc::BSpFunc(l) => l.trim(pfirst, plast, tol),
            LawFunc::Composite(l) => l.trim(pfirst, plast, tol),
        }
    }

    fn bounds(&mut self) -> Result<(f64, f64)> {
        match self {
            LawFunc::Constant(l) => l.bounds(),
            LawFunc::Linear(l) => l.bounds(),
            LawFunc::BSpFunc(l) => l.bounds(),
            LawFunc::Composite(l) => l.bounds(),
        }
    }
}
