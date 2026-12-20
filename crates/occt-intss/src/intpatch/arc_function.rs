//! Port of IntPatch_ArcFunction.hxx/.lxx/.cxx: the signed distance from a quadric to the image of a domain arc
//! on the other surface, F(t) = Quadric.Distance(S(A(t))), with its derivative, for IntStart_SearchOnBoundaries.
//!
//! OCCT's evaluations cannot fail; the adaptors here return `Result`, so the first error is kept (`take_error`)
//! and the evaluation reports failure. The call counters let tests compare solver paths with OCCT's.

use super::hinter_tool;
use crate::adaptor::{HCurve2d, Surface};
use crate::intsurf::quadric::Quadric;
use crate::{Error, Result};
use occt_gp::{Pnt, Vec3};
use occt_math::function::{Function, FunctionWithDerivative};

/// IntPatch_ArcFunction.
#[derive(Default)]
pub struct ArcFunction<'a> {
    arc: Option<HCurve2d>,
    surf: Option<&'a Surface>,
    quad: Quadric,
    ptsol: Pnt,
    seqpt: Vec<Pnt>,
    err: Option<Error>,
    /// Calls of Value, Derivative and Values.
    pub nb_calls: [u64; 3],
}

impl<'a> ArcFunction<'a> {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn set_quadric(&mut self, q: &Quadric) {
        self.quad = *q;
        self.seqpt.clear();
    }
    /// Set(A)
    pub fn set_arc(&mut self, a: &HCurve2d) {
        self.arc = Some(a.clone());
        self.seqpt.clear();
    }
    /// Set(S)
    pub fn set_surface(&mut self, s: &'a Surface) {
        self.surf = Some(s);
        self.seqpt.clear();
    }
    pub fn quadric(&self) -> &Quadric {
        &self.quad
    }
    pub fn arc(&self) -> Option<&HCurve2d> {
        self.arc.as_ref()
    }
    pub fn surface(&self) -> Option<&'a Surface> {
        self.surf
    }
    /// Valpoint(Index), 1-based.
    pub fn valpoint(&self, index: i32) -> Result<Pnt> {
        if index < 1 {
            return Err(Error::OutOfRange("IntPatch_ArcFunction::Valpoint"));
        }
        self.seqpt.get(index as usize - 1).copied().ok_or(Error::OutOfRange("IntPatch_ArcFunction::Valpoint"))
    }
    pub fn nb_valpoints(&self) -> usize {
        self.seqpt.len()
    }
    pub fn last_computed_point(&self) -> &Pnt {
        &self.ptsol
    }
    /// The first evaluation error since the last call.
    pub fn take_error(&mut self) -> Option<Error> {
        self.err.take()
    }
    /// NbSamples: the largest of the surface's HInterTool U and V counts and the arc's count.
    pub fn nb_samples(&self) -> Result<i32> {
        let s = self.surf.ok_or(Error::Failure("IntPatch_ArcFunction: no surface"))?;
        let a = self.arc.as_ref().ok_or(Error::Failure("IntPatch_ArcFunction: no arc"))?;
        Ok(hinter_tool::nb_samples_u(s, 0., 0.)?
            .max(hinter_tool::nb_samples_v(s, 0., 0.)?)
            .max(hinter_tool::nb_samples_on_arc(a)?))
    }

    fn parts(&self) -> Result<(&HCurve2d, &'a Surface)> {
        Ok((
            self.arc.as_ref().ok_or(Error::Failure("IntPatch_ArcFunction: no arc"))?,
            self.surf.ok_or(Error::Failure("IntPatch_ArcFunction: no surface"))?,
        ))
    }
    pub fn try_value(&mut self, x: f64) -> Result<f64> {
        let (a, s) = self.parts()?;
        let p2d = a.value(x)?;
        self.ptsol = s.d0(p2d.x(), p2d.y())?;
        Ok(self.quad.distance(&self.ptsol))
    }
    fn tangent(&mut self, x: f64) -> Result<Vec3> {
        let (a, s) = self.parts()?;
        let d = a.d1(x)?;
        let sd = s.d1(d.p.x(), d.p.y())?;
        self.ptsol = sd.p;
        let mut v = Vec3::default();
        v.set_linear_form_a2(d.d1.x(), &sd.d1u, d.d1.y(), &sd.d1v);
        Ok(v)
    }
    pub fn try_derivative(&mut self, x: f64) -> Result<f64> {
        let v = self.tangent(x)?;
        Ok(v.dot(&self.quad.gradient(&self.ptsol)))
    }
    pub fn try_values(&mut self, x: f64) -> Result<(f64, f64)> {
        let v1 = self.tangent(x)?;
        let (f, v2) = self.quad.val_and_grad(&self.ptsol);
        Ok((f, v1.dot(&v2)))
    }
    fn keep<T>(&mut self, r: Result<T>) -> Option<T> {
        match r {
            Ok(v) => Some(v),
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e);
                }
                None
            }
        }
    }
}

impl Function for ArcFunction<'_> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        self.nb_calls[0] += 1;
        let r = self.try_value(x);
        match self.keep(r) {
            Some(v) => {
                *f = v;
                true
            }
            None => false,
        }
    }
    /// GetStateNumber: appends the last computed point; returns the new count.
    fn get_state_number(&mut self) -> i32 {
        self.seqpt.push(self.ptsol);
        self.seqpt.len() as i32
    }
}

impl FunctionWithDerivative for ArcFunction<'_> {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        self.nb_calls[1] += 1;
        let r = self.try_derivative(x);
        match self.keep(r) {
            Some(v) => {
                *d = v;
                true
            }
            None => false,
        }
    }
    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        self.nb_calls[2] += 1;
        let r = self.try_values(x);
        match self.keep(r) {
            Some((a, b)) => {
                *f = a;
                *d = b;
                true
            }
            None => false,
        }
    }
}
