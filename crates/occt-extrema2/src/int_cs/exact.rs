//! The refinement steps of IntCurveSurface_HInter: IntCurveSurface_TheCSFunctionOfHInter (IntImp_ZerCSParFunc),
//! IntCurveSurface_TheExactHInter (IntImp_IntCS) and IntCurveSurface_TheQuadCurvExactHInter with its function
//! (IntCurveSurface_QuadricCurveExactInterUtils.pxx).

use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::{Shape, SurfaceType};
use occt_gp::{precision, Pnt};
use occt_math::function::{Function, FunctionWithDerivative};
use occt_math::{FunctionSet, FunctionSetRoot, FunctionSetWithDerivatives, Matrix, Vector};

use super::all_roots::{FunctionAllRoots, FunctionSample};
use super::quadric::Quadric;
use super::Curve;
use crate::{Error, Result};

fn stash<T, E: Into<Error>>(err: &mut Option<Error>, r: std::result::Result<T, E>) -> Option<T> {
    match r {
        Ok(v) => Some(v),
        Err(e) => {
            if err.is_none() {
                *err = Some(e.into());
            }
            None
        }
    }
}

/// IntCurveSurface_TheCSFunctionOfHInter: F(u, v, w) = S(u, v) - C(w).
pub struct CSFunction<'a, C: Curve + ?Sized> {
    surface: &'a SurfaceAdaptor,
    curve: &'a C,
    p: Pnt,
    f: f64,
    err: Option<Error>,
}

impl<'a, C: Curve + ?Sized> CSFunction<'a, C> {
    pub fn new(surface: &'a SurfaceAdaptor, curve: &'a C) -> Self {
        CSFunction { surface, curve, p: Pnt::new(0.0, 0.0, 0.0), f: 0.0, err: None }
    }
    pub fn point(&self) -> &Pnt {
        &self.p
    }
    pub fn root(&self) -> f64 {
        self.f
    }
    fn set(&mut self, ps: &Pnt, pc: &Pnt, f: &mut Vector) {
        let (f1, f2, f3) = (ps.x() - pc.x(), ps.y() - pc.y(), ps.z() - pc.z());
        f[1] = f1;
        f[2] = f2;
        f[3] = f3;
        self.f = f1 * f1 + f2 * f2 + f3 * f3;
        self.p = Pnt((ps.xyz() + pc.xyz()) * 0.5);
    }
    fn jac(&mut self, x: &Vector, d: &mut Matrix) -> Option<(Pnt, Pnt)> {
        let r = self.surface.d1(x[1], x[2]);
        let s = stash(&mut self.err, r)?;
        let r = self.curve.d1(x[3]);
        let (pc, d1w) = stash(&mut self.err, r)?;
        d[(1, 1)] = s.d1u.x();
        d[(1, 2)] = s.d1v.x();
        d[(1, 3)] = -d1w.x();
        d[(2, 1)] = s.d1u.y();
        d[(2, 2)] = s.d1v.y();
        d[(2, 3)] = -d1w.y();
        d[(3, 1)] = s.d1u.z();
        d[(3, 2)] = s.d1v.z();
        d[(3, 3)] = -d1w.z();
        Some((s.p, pc))
    }
}

impl<C: Curve + ?Sized> FunctionSet for CSFunction<'_, C> {
    fn nb_variables(&self) -> i32 {
        3
    }
    fn nb_equations(&self) -> i32 {
        3
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let r = self.surface.value(x[1], x[2]);
        let Some(ps) = stash(&mut self.err, r) else { return false };
        let r = self.curve.value(x[3]);
        let Some(pc) = stash(&mut self.err, r) else { return false };
        self.set(&ps, &pc, f);
        true
    }
}

impl<C: Curve + ?Sized> FunctionSetWithDerivatives for CSFunction<'_, C> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        self.jac(x, d).is_some()
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let Some((ps, pc)) = self.jac(x, d) else { return false };
        self.set(&ps, &pc, f);
        true
    }
}

/// IntCurveSurface_TheExactHInter built with (F, TolTangency); Perform refines a start point.
pub struct ExactInter<'a, C: Curve + ?Sized> {
    pub function: CSFunction<'a, C>,
    done: bool,
    empty: bool,
    u: f64,
    v: f64,
    w: f64,
    tol: f64,
}

impl<'a, C: Curve + ?Sized> ExactInter<'a, C> {
    pub fn new(function: CSFunction<'a, C>, tol_tangency: f64) -> Self {
        let mut tol = tol_tangency * tol_tangency;
        if tol < precision::square_confusion() {
            tol = precision::square_confusion();
        }
        ExactInter { function, done: true, empty: true, u: 0.0, v: 0.0, w: 0.0, tol }
    }

    /// Perform(U, V, W, Rsnld, u0, u1, v0, v1, w0, w1)
    pub fn perform(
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
        let born_inf = Vector::from_xyz([u0, v0, w0]);
        let born_sup = Vector::from_xyz([u1, v1, w1]);
        let s = self.function.surface;
        let tolerance = Vector::from_xyz([
            s.u_resolution(precision::confusion())?,
            s.v_resolution(precision::confusion())?,
            self.function.curve.resolution(precision::confusion()),
        ]);
        rsnld.set_tolerance(&tolerance);
        self.perform_prepared(u, v, w, rsnld, &born_inf, &born_sup, w0, w1)
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn perform_prepared(
        &mut self,
        u: f64,
        v: f64,
        w: f64,
        rsnld: &mut FunctionSetRoot,
        born_inf: &Vector,
        born_sup: &Vector,
        w0: f64,
        w1: f64,
    ) -> Result<()> {
        let mut uvap = Vector::from_xyz([u, v, w]);
        let mut autre = 0;
        self.done = false;
        loop {
            if autre == 1 {
                uvap[3] = w0;
            } else if autre == 2 {
                uvap[3] = w1;
            }
            autre += 1;
            rsnld.perform_bounded(&mut self.function, &uvap, born_inf, born_sup, false);
            if let Some(e) = self.function.err.take() {
                return Err(e);
            }
            if rsnld.is_done() && self.function.root().abs() <= self.tol {
                let root = rsnld.root()?;
                self.u = root[1];
                self.v = root[2];
                self.w = root[3];
                self.empty = false;
                self.done = true;
            }
            if self.done || autre >= 3 {
                break;
            }
        }
        Ok(())
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_empty(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("IntImp_IntCS::IsEmpty"));
        }
        Ok(self.empty)
    }
    pub fn parameter_on_curve(&self) -> f64 {
        self.w
    }
    pub fn parameter_on_surface(&self) -> (f64, f64) {
        (self.u, self.v)
    }
}

/// IntCurveSurface_TheQuadCurvFuncOfTheQuadCurvExactHInter
struct QuadCurvFunc<'a, C: Curve + ?Sized> {
    q: &'a Quadric,
    c: &'a C,
    err: Option<Error>,
}

impl<C: Curve + ?Sized> Function for QuadCurvFunc<'_, C> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        let r = self.c.value(x);
        let Some(p) = stash(&mut self.err, r) else { return false };
        *f = self.q.distance(&p);
        true
    }
}

impl<C: Curve + ?Sized> FunctionWithDerivative for QuadCurvFunc<'_, C> {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        let r = self.c.d1(x);
        let Some((p, t)) = stash(&mut self.err, r) else { return false };
        *d = t.dot(&self.q.gradient(&p));
        true
    }
    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        let r = self.c.d1(x);
        let Some((p, t)) = stash(&mut self.err, r) else { return false };
        let (v, g) = self.q.val_and_grad(&p);
        *f = v;
        *d = t.dot(&g);
        true
    }
}

/// IntCurveSurface_TheQuadCurvExactHInter(S, C): the roots of the signed distance to a quadric along the curve.
pub struct QuadCurvExact {
    pub nbpnts: i32,
    pub nbintv: i32,
    pub pnts: Vec<f64>,
    pub intv: Vec<f64>,
}

impl QuadCurvExact {
    pub fn new<C: Curve + ?Sized>(s: &SurfaceAdaptor, c: &C) -> Result<QuadCurvExact> {
        let mut me = QuadCurvExact { nbpnts: -1, nbintv: -1, pnts: Vec::new(), intv: Vec::new() };
        let q = match s.get_type()? {
            SurfaceType::Plane => Quadric::from_plane(&s.plane()?),
            SurfaceType::Cylinder => Quadric::from_cylinder(&s.cylinder()?),
            SurfaceType::Cone => Quadric::from_cone(&s.cone()?),
            SurfaceType::Sphere => Quadric::from_sphere(&s.sphere()?),
            _ => return Ok(me),
        };
        let nb = c.nb_intervals(Shape::C1)?;
        let ints = c.intervals(Shape::C1)?;
        let mut ii = 1;
        while ii <= nb {
            let u1 = ints[(ii - 1) as usize];
            let u2 = ints[ii as usize];
            let sample = FunctionSample::new(u1, u2, super::nb_samples(c, u1, u2)?);
            let mut f = QuadCurvFunc { q: &q, c, err: None };
            let roots = FunctionAllRoots::new(&mut f, &sample, 1e-14, 1e-8, 1e-8);
            if let Some(e) = f.err {
                return Err(e);
            }
            if roots.is_done() {
                for i in 1..=roots.nb_points() {
                    me.pnts.push(roots.get_point(i));
                }
                for i in 1..=roots.nb_intervals() {
                    let (a, b) = roots.get_interval(i);
                    me.intv.push(a);
                    me.intv.push(b);
                }
            } else {
                break;
            }
            ii += 1;
        }
        if ii > nb {
            me.nbpnts = me.pnts.len() as i32;
            me.nbintv = (me.intv.len() / 2) as i32;
        }
        Ok(me)
    }
    pub fn is_done(&self) -> bool {
        self.nbpnts != -1
    }
}
