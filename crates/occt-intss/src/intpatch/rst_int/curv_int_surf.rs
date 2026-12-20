//! IntPatch_CSFunction (IntPatch_CSFunction.cxx) and IntPatch_CurvIntSurf (IntImp_IntCS.gxx instantiated in
//! IntPatch_CurvIntSurf_0.cxx): the point where a restriction arc of one surface, lifted onto it, meets the other
//! surface, refined by math_FunctionSetRoot from an approximate (u, v, w).

use crate::adaptor::{HCurve2d, Surface};
use crate::intimp::eval;
use crate::{Error, Result};
use occt_gp::{precision, Pnt, Vec3};
use occt_math::{FunctionSet, FunctionSetRoot, FunctionSetWithDerivatives, Matrix, Vector};

/// IntPatch_CSFunction: F(u, v, w) = S1(u, v) - S2(C(w)), with C a curve in the UV space of S2.
pub(crate) struct CSFunction<'a> {
    surface1: &'a Surface,
    curve: &'a HCurve2d,
    surface2: &'a Surface,
    f: f64,
    p: Pnt,
    /// The first evaluation error met inside the solver (OCCT would have thrown out of it).
    err: Option<Error>,
}

impl<'a> CSFunction<'a> {
    /// IntPatch_CSFunction(S1, C, S2)
    pub(crate) fn new(s1: &'a Surface, c: &'a HCurve2d, s2: &'a Surface) -> CSFunction<'a> {
        CSFunction { surface1: s1, curve: c, surface2: s2, f: 0.0, p: Pnt::default(), err: None }
    }
    /// Point(): the middle of the last two evaluated points.
    pub(crate) fn point(&self) -> &Pnt {
        &self.p
    }
    /// Root(): the squared distance at the last evaluation.
    pub(crate) fn root(&self) -> f64 {
        self.f
    }

    fn stash<T, E: Into<Error>>(&mut self, r: std::result::Result<T, E>) -> Option<T> {
        match r {
            Ok(v) => Some(v),
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e.into());
                }
                None
            }
        }
    }

    fn set_values(&mut self, psurf: &Pnt, pcurv: &Pnt, f: &mut Vector) {
        f[1] = psurf.x() - pcurv.x();
        f[2] = psurf.y() - pcurv.y();
        f[3] = psurf.z() - pcurv.z();
        self.f = f[1] * f[1] + f[2] * f[2] + f[3] * f[3];
        self.p = Pnt::from_xyz((psurf.xyz() + pcurv.xyz()).divided(2.0));
    }

    fn jacobian(&mut self, x: &Vector, d: &mut Matrix) -> Option<(Pnt, Pnt)> {
        let r1 = eval::d1(self.surface1, x[1], x[2]);
        let r1 = self.stash(r1)?;
        let c = self.curve.d1(x[3]);
        let c = self.stash(c)?;
        let r2 = eval::d1(self.surface2, c.p.x(), c.p.y());
        let r2 = self.stash(r2)?;
        let mut d1w = Vec3::default();
        d1w.set_linear_form_a2(c.d1.x(), &r2.d1u, c.d1.y(), &r2.d1v);
        d[(1, 1)] = r1.d1u.x();
        d[(1, 2)] = r1.d1v.x();
        d[(1, 3)] = -d1w.x();
        d[(2, 1)] = r1.d1u.y();
        d[(2, 2)] = r1.d1v.y();
        d[(2, 3)] = -d1w.y();
        d[(3, 1)] = r1.d1u.z();
        d[(3, 2)] = r1.d1v.z();
        d[(3, 3)] = -d1w.z();
        Some((r1.p, r2.p))
    }
}

impl FunctionSet for CSFunction<'_> {
    fn nb_variables(&self) -> i32 {
        3
    }
    fn nb_equations(&self) -> i32 {
        3
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let ps = eval::value(self.surface1, x[1], x[2]);
        let Some(psurf) = self.stash(ps) else { return false };
        let p2d = self.curve.value(x[3]);
        let Some(p2d) = self.stash(p2d) else { return false };
        let pc = eval::value(self.surface2, p2d.x(), p2d.y());
        let Some(pcurv) = self.stash(pc) else { return false };
        self.set_values(&psurf, &pcurv, f);
        true
    }
}

impl FunctionSetWithDerivatives for CSFunction<'_> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        self.jacobian(x, d).is_some()
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let Some((psurf, pcurv)) = self.jacobian(x, d) else { return false };
        self.set_values(&psurf, &pcurv, f);
        true
    }
}

/// IntPatch_CurvIntSurf (IntImp_IntCS) built with a start point: the constructor solves at once.
pub(crate) struct CurvIntSurf<'a> {
    done: bool,
    empty: bool,
    function: CSFunction<'a>,
    w: f64,
    u: f64,
    v: f64,
    tol: f64,
}

impl<'a> CurvIntSurf<'a> {
    /// IntImp_IntCS(U, V, W, F, TolTangency, MarginCoef)
    pub(crate) fn new(
        u: f64,
        v: f64,
        w: f64,
        function: CSFunction<'a>,
        tol_tangency: f64,
        margin_coef: f64,
    ) -> Result<CurvIntSurf<'a>> {
        let mut tol = tol_tangency * tol_tangency;
        if tol < precision::square_confusion() {
            tol = precision::square_confusion();
        }
        let mut cs = CurvIntSurf { done: true, empty: true, function, w: 0.0, u: 0.0, v: 0.0, tol };
        let mut rsnld = FunctionSetRoot::new(&cs.function, 100);
        let s = cs.function.surface1;
        let c = cs.function.curve;
        let w0 = c.first_parameter();
        let w1 = c.last_parameter();
        let mut u0 = s.first_u_parameter();
        let mut v0 = s.first_v_parameter();
        let mut u1 = s.last_u_parameter();
        let mut v1 = s.last_v_parameter();
        if margin_coef > 0.0 {
            if !precision::is_infinite(u0) && !precision::is_infinite(u1) {
                let mut marg = (u1 - u0) * margin_coef;
                if u0 > u1 {
                    marg = -marg;
                }
                u0 -= marg;
                u1 += marg;
            }
            if !precision::is_infinite(v0) && !precision::is_infinite(v1) {
                let mut marg = (v1 - v0) * margin_coef;
                if v0 > v1 {
                    marg = -marg;
                }
                v0 -= marg;
                v1 += marg;
            }
        }
        cs.perform(u, v, w, &mut rsnld, u0, u1, v0, v1, w0, w1)?;
        Ok(cs)
    }

    /// Perform(U, V, W, Rsnld, u0, u1, v0, v1, w0, w1) (the .gxx order of the bounds).
    #[allow(clippy::too_many_arguments)]
    fn perform(
        &mut self,
        u: f64,
        v: f64,
        w: f64,
        rsnld: &mut FunctionSetRoot,
        u0: f64,
        u1: f64,
        v0: f64,
        v1: f64,
        w0: f64,
        w1: f64,
    ) -> Result<()> {
        self.done = true;
        let mut uvap = Vector::from_xyz([u, v, w]);
        let born_inf = Vector::from_xyz([u0, v0, w0]);
        let born_sup = Vector::from_xyz([u1, v1, w1]);
        let s = self.function.surface1;
        let c = self.function.curve;
        let tolerance = Vector::from_xyz([
            s.u_resolution(precision::confusion())?,
            s.v_resolution(precision::confusion())?,
            c.resolution(precision::confusion()),
        ]);
        rsnld.set_tolerance(&tolerance);
        let mut autretentative = 0;
        self.done = false;
        loop {
            if autretentative == 1 {
                uvap[3] = w0;
            } else if autretentative == 2 {
                uvap[3] = w1;
            }
            autretentative += 1;
            rsnld.perform_bounded(&mut self.function, &uvap, &born_inf, &born_sup, false);
            if let Some(e) = self.function.err.take() {
                return Err(e);
            }
            if rsnld.is_done() {
                let abs_root = self.function.root().abs();
                if abs_root <= self.tol {
                    uvap = rsnld.root()?.clone();
                    self.u = uvap[1];
                    self.v = uvap[2];
                    self.w = uvap[3];
                    self.empty = false;
                    self.done = true;
                }
            }
            if !(!self.done && autretentative < 3) {
                break;
            }
        }
        Ok(())
    }

    pub(crate) fn is_done(&self) -> bool {
        self.done
    }
    pub(crate) fn is_empty(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("IntImp_IntCS::IsEmpty"));
        }
        Ok(self.empty)
    }
    pub(crate) fn point(&self) -> Result<&Pnt> {
        self.check()?;
        Ok(self.function.point())
    }
    pub(crate) fn parameter_on_surface(&self) -> Result<(f64, f64)> {
        self.check()?;
        Ok((self.u, self.v))
    }
    pub(crate) fn parameter_on_curve(&self) -> Result<f64> {
        self.check()?;
        Ok(self.w)
    }
    fn check(&self) -> Result<()> {
        if !self.done {
            return Err(Error::NotDone("IntImp_IntCS"));
        }
        if self.empty {
            return Err(Error::Domain("IntImp_IntCS"));
        }
        Ok(())
    }
}
