//! Extrema_GenLocateExtPS (Extrema_GenLocateExtPS.cxx) with Extrema_FuncPSDist: the extremum of the distance from
//! a point to a surface near a start (u, v), by the normal-projection criterion (math_FunctionSetRoot on
//! Extrema_FuncPSNorm, falling back to math_NewtonFunctionSetRoot) or the distance criterion (math_BFGS, falling
//! back to math_FRPR), and IsMinDist.

use occt_brepadaptor::SurfaceAdaptor;
use occt_extrema::POnSurf;
use occt_geom::SurfaceType;
use occt_gp::{precision, Pnt, Vec3};
use occt_math::poly::epsilon;
use occt_math::{Bfgs, Frpr, FunctionSetRoot, MultipleVarFunction, MultipleVarFunctionWithGradient, NewtonFunctionSetRoot, Vector};

use crate::func_ps::FuncPSNorm;
use crate::{Error, Result};

/// Extrema_FuncPSDist: the square distance from a point to a surface as a function of (u, v), false outside the
/// surface's bounds.
pub struct FuncPSDist<'a> {
    pub s: &'a SurfaceAdaptor,
    pub p: Pnt,
    pub err: Option<Error>,
}

impl FuncPSDist<'_> {
    fn is_inside(&self, x: &Vector) -> bool {
        x[1] >= self.s.first_u_parameter()
            && x[1] <= self.s.last_u_parameter()
            && x[2] >= self.s.first_v_parameter()
            && x[2] <= self.s.last_v_parameter()
    }
    fn grad(&mut self, x: &Vector, g: &mut Vector) -> bool {
        match self.s.d1(x[1], x[2]) {
            Ok(d) => {
                let p1p2 = Vec3::from_points(&d.p, &self.p);
                g[1] = p1p2.dot(&d.d1u);
                g[2] = p1p2.dot(&d.d1v);
                true
            }
            Err(e) => {
                self.err.get_or_insert(e.into());
                false
            }
        }
    }
    fn val(&mut self, x: &Vector, f: &mut f64) -> bool {
        match self.s.value(x[1], x[2]) {
            Ok(q) => {
                *f = q.square_distance(&self.p);
                true
            }
            Err(e) => {
                self.err.get_or_insert(e.into());
                false
            }
        }
    }
}

impl MultipleVarFunction for FuncPSDist<'_> {
    fn nb_variables(&self) -> i32 {
        2
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        if !self.is_inside(x) {
            return false;
        }
        self.val(x, f)
    }
}

impl MultipleVarFunctionWithGradient for FuncPSDist<'_> {
    fn gradient(&mut self, x: &Vector, g: &mut Vector) -> bool {
        if !self.is_inside(x) {
            return false;
        }
        self.grad(x, g)
    }
    fn values(&mut self, x: &Vector, f: &mut f64, g: &mut Vector) -> bool {
        if !self.is_inside(x) {
            return false;
        }
        self.grad(x, g) && self.val(x, f)
    }
}

/// CorrectTol: larger tolerances for large parameter values.
fn correct_tol(u0: f64, v0: f64, tol: &mut Vector) {
    let tol_ref = precision::p_confusion();
    let eps_ref = epsilon(1.);
    #[allow(clippy::approx_constant)] // OCCT's literal, not LOG10_E
    let tolog10 = 0.43429;
    for (k, x) in [(1, u0), (2, v0)] {
        let eps = epsilon(x);
        if eps > eps_ref {
            let n = (tolog10 * (eps / eps_ref).ln() + 1.) as i32 + 1;
            let mut t = tol_ref;
            for _ in 1..=n {
                t *= 10.;
            }
            tol[k] = tol[k].max(t);
        }
    }
}

/// Extrema_GenLocateExtPS
pub struct GenLocateExtPS<'a> {
    s: &'a SurfaceAdaptor,
    tolu: f64,
    tolv: f64,
    done: bool,
    sq_dist: f64,
    point: POnSurf,
}

impl<'a> GenLocateExtPS<'a> {
    /// Extrema_GenLocateExtPS(S, TolU, TolV)
    pub fn new(s: &'a SurfaceAdaptor, tolu: f64, tolv: f64) -> Self {
        GenLocateExtPS { s, tolu, tolv, done: false, sq_dist: -1.0, point: POnSurf::default() }
    }

    /// Perform(P, U0, V0, isDistanceCriteria)
    pub fn perform(&mut self, p: &Pnt, u0: f64, v0: f64, distance_criteria: bool) -> Result<()> {
        self.done = false;
        let s = self.s;
        let mut tol = Vector::new(1, 2);
        tol[1] = self.tolu;
        tol[2] = self.tolv;
        let mut start = Vector::new(1, 2);
        start[1] = u0;
        start[2] = v0;
        let mut inf = Vector::new(1, 2);
        let mut sup = Vector::new(1, 2);
        inf[1] = s.first_u_parameter();
        inf[2] = s.first_v_parameter();
        sup[1] = s.last_u_parameter();
        sup[2] = s.last_v_parameter();
        if distance_criteria {
            let rel_tol = 1.0e-8;
            let mut f = FuncPSDist { s, p: *p, err: None };
            let mut solver = Bfgs::new(2, rel_tol, 200, 1.0e-12);
            solver.perform(&mut f, &start);
            if let Some(e) = f.err.take() {
                return Err(e);
            }
            let res: Vector;
            if !solver.is_done() {
                let mut s1 = Frpr::new(&f, rel_tol, 200, 1.0e-12);
                s1.perform(&mut f, &start);
                if let Some(e) = f.err.take() {
                    return Err(e);
                }
                if !s1.is_done() {
                    return Ok(());
                }
                res = s1.location()?.clone();
                self.sq_dist = s1.minimum()?;
            } else {
                res = solver.location()?.clone();
                self.sq_dist = solver.minimum()?;
            }
            self.point = POnSurf::new(res[1], res[2], s.value(res[1], res[2])?);
            self.done = true;
        } else {
            let mut f = FuncPSNorm::new(*p, s);
            if s.get_type()? == SurfaceType::BSplineSurface {
                tol[1] = self.tolu;
                tol[2] = self.tolv;
                correct_tol(u0, v0, &mut tol);
            }
            let is_correct_tol =
                (tol[1] - self.tolu).abs() > precision::p_confusion() || (tol[2] - self.tolv).abs() > precision::p_confusion();
            let mut sr = FunctionSetRoot::with_tolerance(&f, &tol, 100);
            sr.perform_bounded(&mut f, &start, &inf, &sup, false);
            if let Some(e) = f.err.take() {
                return Err(e);
            }
            if !sr.is_done() || is_correct_tol {
                if is_correct_tol {
                    tol[1] = self.tolu;
                    tol[2] = self.tolv;
                }
                let mut nsr = NewtonFunctionSetRoot::with_tolerance(&f, &tol, precision::confusion(), 100);
                nsr.perform_bounded(&mut f, &start, &inf, &sup);
                if let Some(e) = f.err.take() {
                    return Err(e);
                }
                if !sr.is_done() && !nsr.is_done() {
                    return Ok(());
                }
            }
            // OCCT reads F.SquareDistance(1) without checking NbExt (out of range when nothing was recorded).
            if f.nb_ext() == 0 {
                return Err(Error::OutOfRange("Extrema_GenLocateExtPS: no solution recorded"));
            }
            self.sq_dist = f.sq_dist[0];
            self.point = f.points[0];
            for i in 1..f.nb_ext() {
                if f.sq_dist[i] < self.sq_dist {
                    self.sq_dist = f.sq_dist[i];
                    self.point = f.points[i];
                }
            }
            self.done = true;
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn square_distance(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GenLocateExtPS::SquareDistance"));
        }
        Ok(self.sq_dist)
    }
    pub fn point(&self) -> Result<POnSurf> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GenLocateExtPS::Point"));
        }
        Ok(self.point)
    }

    /// IsMinDist(P, S, U0, V0): no neighbour at a small parameter step is nearer.
    pub fn is_min_dist(p: &Pnt, s: &SurfaceAdaptor, u0: f64, v0: f64) -> Result<bool> {
        let du = s.u_resolution(10. * precision::confusion())?.max(10. * precision::p_confusion());
        let dv = s.v_resolution(10. * precision::confusion())?.max(10. * precision::p_confusion());
        let p0 = s.value(u0, v0)?;
        let d0 = p.square_distance(&p0);
        for iu in -1..=1 {
            let mut u = u0 + iu as f64 * du;
            if !s.is_u_periodic()? {
                u = u.max(s.first_u_parameter());
                u = u.min(s.last_u_parameter());
            }
            for iv in -1..=1 {
                if iu == 0 && iv == 0 {
                    continue;
                }
                let mut v = v0 + iv as f64 * dv;
                if !s.is_v_periodic()? {
                    v = v.max(s.first_v_parameter());
                    v = v.min(s.last_v_parameter());
                }
                let d = p.square_distance(&s.value(u, v)?);
                if d < d0 {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}
