//! Private helper: Extrema_GenLocateExtPS with the default (normal-projection) criterion and Extrema_FuncPSNorm,
//! as IntWalk_PWalking's SQDistPointSurface calls them (Extrema_GenLocateExtPS(S) with tolerances
//! Precision::PConfusion(), Perform(P, U0, V0)).
//!
//! This is a copy of occt-extrema2's `gen_locate_ext_ps.rs` / `func_ps.rs` (verified there against OCCT), routed
//! through [`crate::intimp::eval`] so evaluations are counted. Follow-up: depend on occt-extrema2 and drop it.

use crate::adaptor::Surface;
use crate::intimp::eval;
use crate::{Error, Result};
use occt_geom::SurfaceType;
use occt_gp::{precision, Pnt, Vec3};
use occt_math::poly::epsilon;
use occt_math::{FunctionSet, FunctionSetRoot, FunctionSetWithDerivatives, Matrix, NewtonFunctionSetRoot, Vector};

/// Extrema_FuncPSNorm on one surface.
struct FuncPSNorm<'a> {
    s: &'a Surface,
    p: Pnt,
    u: f64,
    v: f64,
    ps: Pnt,
    sq_dist: Vec<f64>,
    params: Vec<(f64, f64)>,
    err: Option<Error>,
}

impl<'a> FuncPSNorm<'a> {
    fn new(p: Pnt, s: &'a Surface) -> Self {
        FuncPSNorm { s, p, u: 0.0, v: 0.0, ps: Pnt::default(), sq_dist: Vec::new(), params: Vec::new(), err: None }
    }
}

impl FunctionSet for FuncPSNorm<'_> {
    fn nb_variables(&self) -> i32 {
        2
    }
    fn nb_equations(&self) -> i32 {
        2
    }
    fn value(&mut self, uv: &Vector, f: &mut Vector) -> bool {
        self.u = uv[1];
        self.v = uv[2];
        let d = match eval::d1(self.s, self.u, self.v) {
            Ok(d) => d,
            Err(e) => {
                self.err.get_or_insert(e);
                return false;
            }
        };
        self.ps = d.p;
        let pps = Vec3::from_points(&self.p, &self.ps);
        f[1] = pps.dot(&d.d1u);
        f[2] = pps.dot(&d.d1v);
        true
    }
    fn get_state_number(&mut self) -> i32 {
        let tol2d = precision::p_confusion() * precision::p_confusion();
        for &(au, av) in &self.params {
            if (self.u - au) * (self.u - au) + (self.v - av) * (self.v - av) <= tol2d {
                return 0;
            }
        }
        self.sq_dist.push(self.ps.square_distance(&self.p));
        self.params.push((self.u, self.v));
        0
    }
}

impl FunctionSetWithDerivatives for FuncPSNorm<'_> {
    fn derivatives(&mut self, uv: &Vector, df: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 2);
        self.values(uv, &mut f, df)
    }
    fn values(&mut self, uv: &Vector, f: &mut Vector, df: &mut Matrix) -> bool {
        self.u = uv[1];
        self.v = uv[2];
        let d = match eval::d2(self.s, self.u, self.v) {
            Ok(d) => d,
            Err(e) => {
                self.err.get_or_insert(e);
                return false;
            }
        };
        self.ps = d.p;
        let pps = Vec3::from_points(&self.p, &self.ps);
        df[(1, 1)] = d.d1u.square_magnitude() + pps.dot(&d.d2u);
        df[(1, 2)] = d.d1v.dot(&d.d1u) + pps.dot(&d.d2uv);
        df[(2, 1)] = df[(1, 2)];
        df[(2, 2)] = d.d1v.square_magnitude() + pps.dot(&d.d2v);
        f[1] = pps.dot(&d.d1u);
        f[2] = pps.dot(&d.d1v);
        true
    }
}

/// CorrectTol: larger tolerances for large parameter values.
#[allow(clippy::approx_constant)]
fn correct_tol(u0: f64, v0: f64, tol: &mut Vector) {
    let tol_ref = precision::p_confusion();
    let eps_ref = epsilon(1.);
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

/// Extrema_GenLocateExtPS(S).Perform(P, U0, V0): Some(square distance) when done.
pub(crate) fn locate_sq_distance(s: &Surface, p: &Pnt, u0: f64, v0: f64) -> Result<Option<f64>> {
    let tolu = precision::p_confusion();
    let tolv = precision::p_confusion();
    let mut tol = Vector::new(1, 2);
    tol[1] = tolu;
    tol[2] = tolv;
    let mut start = Vector::new(1, 2);
    start[1] = u0;
    start[2] = v0;
    let mut inf = Vector::new(1, 2);
    let mut sup = Vector::new(1, 2);
    inf[1] = s.first_u_parameter();
    inf[2] = s.first_v_parameter();
    sup[1] = s.last_u_parameter();
    sup[2] = s.last_v_parameter();
    let mut f = FuncPSNorm::new(*p, s);
    if s.get_type()? == SurfaceType::BSplineSurface {
        tol[1] = tolu;
        tol[2] = tolv;
        correct_tol(u0, v0, &mut tol);
    }
    let is_correct_tol = (tol[1] - tolu).abs() > precision::p_confusion() || (tol[2] - tolv).abs() > precision::p_confusion();
    let mut sr = FunctionSetRoot::with_tolerance(&f, &tol, 100);
    sr.perform_bounded(&mut f, &start, &inf, &sup, false);
    if let Some(e) = f.err.take() {
        return Err(e);
    }
    if !sr.is_done() || is_correct_tol {
        if is_correct_tol {
            tol[1] = tolu;
            tol[2] = tolv;
        }
        let mut nsr = NewtonFunctionSetRoot::with_tolerance(&f, &tol, precision::confusion(), 100);
        nsr.perform_bounded(&mut f, &start, &inf, &sup);
        if let Some(e) = f.err.take() {
            return Err(e);
        }
        if !sr.is_done() && !nsr.is_done() {
            return Ok(None);
        }
    }
    // OCCT reads F.SquareDistance(1) without checking NbExt (out of range when nothing was recorded).
    if f.sq_dist.is_empty() {
        return Err(Error::OutOfRange("Extrema_GenLocateExtPS: no solution recorded"));
    }
    let mut sq = f.sq_dist[0];
    for &d in &f.sq_dist[1..] {
        if d < sq {
            sq = d;
        }
    }
    Ok(Some(sq))
}
