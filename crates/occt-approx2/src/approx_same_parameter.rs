//! Approx_SameParameter (TKGeomBase/Approx/Approx_SameParameter.cxx, .hxx): a pcurve reparametrised so that,
//! evaluated on its surface, it has the parameter of the 3D curve.
//!
//! Algorithm (as OCCT): sample both curves (22 samples, more on a C0 pcurve), check the same-parameter state,
//! project the surface points on the 3D curve to build the change of variable, interpolate it by a cubic
//! B-spline, then AdvApprox (Approx_SameParameter_Evaluator) the pcurve composed with it; grow the sample set
//! (IncreaseNbPoles) until the result is within 250 times the reached tolerance, else fall back to the original
//! pcurve or a forced approximation, whichever deviates less (ComputeTolReached).

use crate::adv_approx::{ApproxAFunction, EvaluatorFunction};
use crate::error::{Error, Result};
use crate::extrema_pc::{ext_pc, LocateExtPC};
use crate::geomlib::MakeCurveFromApprox;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_bspl::bsplclib;
use occt_geom::geom2d::{Curve2d, HCurve2d};
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, HCurve, HSurface, Shape};
use occt_gp::{precision, Pnt, Vec3};
use std::sync::Arc;

const NB_SAMPLES: usize = 22;
const MAX_ARRAY_SIZE: usize = 1000;

/// Approx_SameParameter_Evaluator: the pcurve composed with the cubic change of variable.
struct SpEvaluator<'a> {
    flat_knots: &'a [f64],
    poles: &'a [f64],
    hcurve2d: &'a Curve2dAdaptor,
    /// Not in OCCT: evaluation count (the tests compare it with OCCT's through the path it implies).
    calls: usize,
}

impl EvaluatorFunction for SpEvaluator<'_> {
    fn evaluate(&mut self, _dimension: i32, _start_end: [f64; 2], parameter: f64, derivative_request: i32, result: &mut [f64]) -> Result<i32> {
        self.calls += 1;
        let degree = 3;
        let mut eval_result = [0.0; 2];
        bsplclib::eval_extrap(
            parameter,
            false,
            derivative_request,
            [degree, degree],
            degree,
            self.flat_knots,
            1,
            self.poles,
            &mut eval_result[..(derivative_request.clamp(0, 1) + 1) as usize],
        )?;
        if derivative_request == 0 {
            let p = self.hcurve2d.d0(eval_result[0])?;
            result[0] = p.x();
            result[1] = p.y();
        } else if derivative_request == 1 {
            let r = self.hcurve2d.d1(eval_result[0])?;
            let v = r.d1 * eval_result[1];
            result[0] = v.x();
            result[1] = v.y();
        }
        Ok(0)
    }
}

/// ProjectPointOnCurve (static in Approx_SameParameter.cxx): Newton on (P - C(t)).C'(t), clamped to the range.
fn project_point_on_curve(init: f64, a_point: &Pnt, tolerance: f64, num_iteration: i32, curve: &CurveAdaptor) -> Result<(bool, f64)> {
    let mut num_iter = 0;
    let mut not_done = true;
    let mut param = init;
    let mut status = false;
    loop {
        num_iter += 1;
        let r = curve.d2(param)?;
        let vector = Vec3::from_points(&r.p, a_point);
        let func = vector.dot(&r.d1);
        if func.abs() < tolerance * r.d1.magnitude() {
            not_done = false;
            status = true;
        } else {
            let func_derivative = vector.dot(&r.d2) - r.d1.dot(&r.d1);
            let toler = 1.0e-12;
            if func_derivative.abs() > toler {
                param -= func / func_derivative;
            }
            let f = curve.first_parameter();
            param = if param < f { f } else { param };
            let l = curve.last_parameter();
            param = if l < param { l } else { param };
        }
        if !(not_done && num_iter <= num_iteration) {
            break;
        }
    }
    Ok((status, param))
}

#[inline]
fn is_finite_pnt(p: &Pnt) -> bool {
    p.x().is_finite()
        && p.y().is_finite()
        && p.z().is_finite()
        && !precision::is_infinite(p.x())
        && !precision::is_infinite(p.y())
        && !precision::is_infinite(p.z())
}

#[inline]
fn is_finite_pnt2d(p: &occt_gp::Pnt2d) -> bool {
    p.x().is_finite()
        && p.y().is_finite()
        && !precision::is_infinite(p.x())
        && !precision::is_infinite(p.y())
}

#[inline]
fn is_valid_tol(tol: f64) -> bool {
    tol.is_finite() && !precision::is_infinite(tol)
}

/// ComputeTolReached (static): 1.05 * the largest deviation on nbp + 1 samples (including the exact
/// `first` and `last` endpoints), at least Precision::Confusion().
/// An evaluation failure or any non-finite (NaN / Inf / Precision::Infinite) 3D point, 2D UV point,
/// or surface evaluation returns Precision::Infinite() (never silently ignored by `f64::max` / `<`).
pub fn compute_tol_reached(c3d: &CurveAdaptor, cons: &CurveOnSurface, nbp: i32) -> f64 {
    let mut d2 = 0.0f64;
    let first = c3d.first_parameter();
    let last = c3d.last_parameter();
    if nbp <= 0 || !first.is_finite() || !last.is_finite() {
        return precision::infinite();
    }
    let c2d_opt = cons.get_curve();
    for i in 0..=nbp {
        let u = if i == 0 {
            first
        } else if i == nbp {
            last
        } else {
            let t = i as f64 / nbp as f64;
            first * (1.0 - t) + last * t
        };
        if let Some(c2d) = c2d_opt {
            match c2d.value(u) {
                Ok(uv) if is_finite_pnt2d(&uv) => {}
                _ => return precision::infinite(),
            }
        }
        let (pc3d, pcons) = match (c3d.value(u), cons.value(u)) {
            (Ok(a), Ok(b)) => (a, b),
            _ => return precision::infinite(),
        };
        if !is_finite_pnt(&pc3d) || !is_finite_pnt(&pcons) {
            return precision::infinite();
        }
        let s = pc3d.square_distance(&pcons);
        if !s.is_finite() || precision::is_infinite(s) {
            return precision::infinite();
        }
        if d2 < s {
            d2 = s;
        }
    }
    let mult = 1. + 0.05;
    let dev = mult * d2.sqrt();
    if !dev.is_finite() || precision::is_infinite(dev) {
        return precision::infinite();
    }
    let conf = precision::confusion();
    if dev < conf {
        conf
    } else {
        dev
    }
}

/// Check (static): the change of variable stays inside the pcurve's range and is increasing; `tol` receives the
/// sampled deviation (Infinite when out of range).
fn check(flat_knots: &[f64], poles: &[f64], nbp: usize, pc3d: &[f64], c3d: &CurveAdaptor, cons: &CurveOnSurface, tol: &mut f64, oldtol: f64) -> Result<bool> {
    let degree = 3;
    let mut param_first = 3.0 * pc3d[0] - 2.0 * pc3d[nbp - 1];
    let mut param_last = 3.0 * pc3d[nbp - 1] - 2.0 * pc3d[0];
    let first_par = cons.first_parameter();
    let last_par = cons.last_parameter();
    if param_first < first_par {
        param_first = first_par;
    }
    if param_last > last_par {
        param_last = last_par;
    }
    let mut d2 = 0.0;
    let d = *tol;
    let nn = 2 * nbp;
    let unsurnn = 1.0 / nn as f64;
    let mut tprev = param_first;
    for i in 0..=nn {
        let t = unsurnn * i as f64;
        let tc3d = if i == 0 {
            pc3d[0]
        } else if i == nn {
            pc3d[nbp - 1]
        } else {
            pc3d[0] * (1.0 - t) + pc3d[nbp - 1] * t
        };
        let p3 = c3d.value(tc3d)?;
        if !is_finite_pnt(&p3) {
            *tol = precision::infinite();
            return Ok(false);
        }
        let mut tcons = [0.0];
        bsplclib::eval_extrap(tc3d, false, 0, [degree, degree], degree, flat_knots, 1, poles, &mut tcons)?;
        let tcons = tcons[0];
        if !tcons.is_finite() || tcons < tprev || tcons > param_last {
            *tol = precision::infinite();
            return Ok(false);
        }
        tprev = tcons;
        if let Some(c2d) = cons.get_curve() {
            let uv = c2d.value(tcons)?;
            if !is_finite_pnt2d(&uv) {
                *tol = precision::infinite();
                return Ok(false);
            }
        }
        let pc = cons.value(tcons)?;
        if !is_finite_pnt(&pc) {
            *tol = precision::infinite();
            return Ok(false);
        }
        let temp = p3.square_distance(&pc);
        if !temp.is_finite() || precision::is_infinite(temp) {
            *tol = precision::infinite();
            return Ok(false);
        }
        if temp > d2 {
            d2 = temp;
        }
    }
    *tol = d2.sqrt();
    for i in 1..poles.len() {
        if poles[i - 1] > poles[i] {
            return Ok(false);
        }
    }
    Ok(*tol <= d || *tol > 0.8 * oldtol)
}

/// Approx_SameParameter_Data
struct Data {
    cons: CurveOnSurface,
    nb_pnt: usize,
    pc3d: Vec<f64>,
    pc2d: Vec<f64>,
    new_pc3d: Vec<f64>,
    new_pc2d: Vec<f64>,
    c3d_pf: f64,
    c3d_pl: f64,
    c2d_pf: f64,
    c2d_pl: f64,
    tol: f64,
}

impl Data {
    fn swap(&mut self, n: usize) {
        self.nb_pnt = n;
        std::mem::swap(&mut self.pc3d, &mut self.new_pc3d);
        std::mem::swap(&mut self.pc2d, &mut self.new_pc2d);
    }
}

/// Not in OCCT: what the run did, for the tests.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SameParameterTrace {
    /// Sample count after the initial distribution and the same-parameter check.
    pub nb_pnt_initial: usize,
    /// Pole-loop passes (interpolation attempts).
    pub loop_passes: i32,
    /// Number of AdvApprox runs and evaluator calls in total.
    pub approx_runs: i32,
    pub evaluator_calls: usize,
    /// Sample count at the end.
    pub nb_pnt_final: usize,
    /// Which exit: 0 same parameter, 1 bad projections, 2 tangents, 3 interpolation failed, 4 loop success,
    /// 5 fallback kept the original, 6 fallback approximation better, 7 fallback approximation failed,
    /// 8 initial distribution too big.
    pub exit: i32,
}

/// Approx_SameParameter
#[derive(Clone, Debug)]
pub struct SameParameter {
    same_parameter: bool,
    done: bool,
    tol_reached: f64,
    curve2d: Option<HCurve2d>,
    hcurve2d: Curve2dAdaptor,
    c3d: CurveAdaptor,
    surf: SurfaceAdaptor,
    curve_on_surface: Option<CurveOnSurface>,
    delta_min: f64,
    pub trace: SameParameterTrace,
}

fn make_curve(c: &Curve2dAdaptor) -> Result<HCurve2d> {
    match c {
        Curve2dAdaptor::Geom(g) => Ok(occt_geom::adaptor2d::make_curve(g)?),
        Curve2dAdaptor::Line(l) => {
            let line: HCurve2d = Arc::new(Curve2d::Line(occt_geom::geom2d::Line2d::from_lin2d(&l.line())));
            let g = Geom2dAdaptorCurve::with_bounds(&line, l.first_parameter(), l.last_parameter())?;
            Ok(occt_geom::adaptor2d::make_curve(&g)?)
        }
    }
}

impl SameParameter {
    /// Approx_SameParameter(C3D, C2D, S, Tol) with Geom handles.
    pub fn new(c3d: &HCurve, c2d: &HCurve2d, s: &HSurface, tol: f64) -> Result<Self> {
        let h2 = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(c2d)?);
        let c3 = CurveAdaptor::Geom(GeomAdaptorCurve::new(c3d)?);
        let sf = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(s)?);
        Self::with_adaptors(c3, h2, sf, tol)
    }

    /// Approx_SameParameter(C3D, C2D, S, Tol) with adaptors (the Adaptor3d_Curve / Geom2d_Curve and
    /// Adaptor3d_Curve / Adaptor2d_Curve2d forms).
    pub fn with_adaptors(c3d: CurveAdaptor, c2d: Curve2dAdaptor, surf: SurfaceAdaptor, tol: f64) -> Result<Self> {
        let mut sp = SameParameter {
            same_parameter: true,
            done: false,
            tol_reached: 0.0,
            curve2d: None,
            hcurve2d: c2d,
            c3d,
            surf,
            curve_on_surface: None,
            delta_min: precision::p_confusion(),
            trace: SameParameterTrace::default(),
        };
        sp.build(tol)?;
        Ok(sp)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn tol_reached(&self) -> f64 {
        self.tol_reached
    }
    pub fn is_same_parameter(&self) -> bool {
        self.same_parameter
    }
    /// Curve2d(): null (None) when the data already had the same parameter or the run failed early.
    pub fn curve2d(&self) -> Option<&HCurve2d> {
        self.curve2d.as_ref()
    }
    pub fn curve3d(&self) -> &CurveAdaptor {
        &self.c3d
    }
    /// The pcurve adaptor the result refers to (the approximation when one was kept).
    pub fn hcurve2d(&self) -> &Curve2dAdaptor {
        &self.hcurve2d
    }
    pub fn curve_on_surface(&self) -> Option<&CurveOnSurface> {
        self.curve_on_surface.as_ref()
    }

    fn compute_tol(&self, cons: &CurveOnSurface) -> f64 {
        compute_tol_reached(&self.c3d, cons, 2 * NB_SAMPLES as i32)
    }

    fn build(&mut self, tolerance: f64) -> Result<()> {
        let cons = CurveOnSurface::new(self.hcurve2d.clone(), self.surf.clone())?;
        let mut data = Data {
            c2d_pf: cons.first_parameter(),
            c2d_pl: cons.last_parameter(),
            cons,
            nb_pnt: 0,
            pc3d: vec![0.0; MAX_ARRAY_SIZE],
            pc2d: vec![0.0; MAX_ARRAY_SIZE],
            new_pc3d: vec![0.0; MAX_ARRAY_SIZE],
            new_pc2d: vec![0.0; MAX_ARRAY_SIZE],
            c3d_pf: self.c3d.first_parameter(),
            c3d_pl: self.c3d.last_parameter(),
            tol: tolerance,
        };
        if !self.build_initial_distribution(&mut data)? {
            self.same_parameter = false;
            self.done = false;
            self.trace.exit = 8;
            return Ok(());
        }
        let percent_of_bad_proj = 0.3;
        let nb_pnt = data.nb_pnt as i32 - real_to_int(percent_of_bad_proj * data.nb_pnt as f64);
        self.same_parameter = match self.check_same_parameter(&mut data)? {
            Some(sp) => sp,
            None => {
                self.same_parameter = false;
                self.done = false;
                self.tol_reached = precision::infinite();
                self.trace.exit = 1;
                return Ok(());
            }
        };
        self.trace.nb_pnt_initial = data.nb_pnt;
        if self.same_parameter {
            self.tol_reached = self.compute_tol(&data.cons);
            if !is_valid_tol(self.tol_reached) {
                self.same_parameter = false;
                self.done = false;
                self.trace.exit = 1;
                return Ok(());
            }
            self.done = true;
            self.trace.exit = 0;
            return Ok(());
        } else if (data.nb_pnt as i32) < nb_pnt {
            self.tol_reached = self.compute_tol(&data.cons);
            self.curve2d = Some(make_curve(&self.hcurve2d)?);
            self.done = false;
            self.trace.exit = 1;
            return Ok(());
        }

        let tangent = match self.compute_tangents(&data.cons)? {
            Some(t) => t,
            None => {
                self.same_parameter = false;
                self.done = false;
                self.tol_reached = self.compute_tol(&data.cons);
                self.trace.exit = 2;
                return Ok(());
            }
        };

        let mut continuity = self.hcurve2d.continuity()?;
        if continuity > Shape::C1 {
            continuity = Shape::C1;
        }
        let mut besttol2 = data.tol * data.tol;
        let mut tolsov = precision::infinite();
        let mut interpolok;
        let mut has_count_changed = false;
        loop {
            self.trace.loop_passes += 1;
            let num_knots = data.nb_pnt + 7;
            let num_poles = data.nb_pnt + 3;
            let mut poles = vec![0.0; num_poles];
            let mut flat_knots = vec![0.0; num_knots];
            if !interpolate(&data, tangent[0], tangent[1], &mut poles, &mut flat_knots) {
                self.same_parameter = false;
                self.done = false;
                self.tol_reached = self.compute_tol(&data.cons);
                self.trace.exit = 3;
                self.trace.nb_pnt_final = data.nb_pnt;
                return Ok(());
            }
            let mut algtol = besttol2.sqrt();
            interpolok = check(&flat_knots, &poles, data.nb_pnt + 1, &data.pc3d, &self.c3d, &data.cons, &mut algtol, tolsov)?;
            tolsov = algtol;
            if interpolok {
                let besttol = besttol2.sqrt();
                let tol1d = [self.surf.u_resolution(besttol)?, self.surf.v_resolution(besttol)?];
                let hc2 = self.hcurve2d.clone();
                let mut ev = SpEvaluator { flat_knots: &flat_knots, poles: &poles, hcurve2d: &hc2, calls: 0 };
                let approx = ApproxAFunction::new(2, 0, 0, &tol1d, &[], &[], data.c3d_pf, data.c3d_pl, continuity, 11, 1000, &mut ev)?;
                self.trace.approx_runs += 1;
                self.trace.evaluator_calls += ev.calls;
                if approx.is_done() || approx.has_result() {
                    let acs = data.cons.clone();
                    let c2d = MakeCurveFromApprox::new(&approx).curve2d_from_two_1d(1, 2)?;
                    let hc2d: HCurve2d = Arc::new(Curve2d::BSpline(c2d));
                    let ha = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(&hc2d)?);
                    data.cons.load_curve(Some(ha.clone()))?;
                    self.tol_reached = self.compute_tol(&data.cons);
                    let mult = 250.0;
                    if self.tol_reached < mult * besttol {
                        self.curve2d = Some(hc2d);
                        self.hcurve2d = ha;
                        self.done = true;
                        self.trace.exit = 4;
                        break;
                    } else if data.nb_pnt < MAX_ARRAY_SIZE - 1 {
                        interpolok = false;
                        data.cons = acs;
                    } else {
                        break;
                    }
                }
            }
            if !interpolok {
                has_count_changed = self.increase_nb_poles(&poles, &flat_knots, &mut data, &mut besttol2)?;
            }
            if !(!interpolok && has_count_changed) {
                break;
            }
        }
        self.trace.nb_pnt_final = data.nb_pnt;

        if !self.done {
            data.cons.load_curve(Some(self.hcurve2d.clone()))?;
            self.tol_reached = self.compute_tol(&data.cons);
            self.curve2d = Some(make_curve(&self.hcurve2d)?);
            let num_knots = data.nb_pnt + 7;
            let num_poles = data.nb_pnt + 3;
            let mut poles = vec![0.0; num_poles];
            let mut flat_knots = vec![0.0; num_knots];
            // OCCT ignores the result of this interpolation.
            interpolate(&data, tangent[0], tangent[1], &mut poles, &mut flat_knots);
            let besttol = besttol2.sqrt();
            let tol1d = [self.surf.u_resolution(besttol)?, self.surf.v_resolution(besttol)?];
            let hc2 = self.hcurve2d.clone();
            let mut ev = SpEvaluator { flat_knots: &flat_knots, poles: &poles, hcurve2d: &hc2, calls: 0 };
            let approx = ApproxAFunction::new(2, 0, 0, &tol1d, &[], &[], data.c3d_pf, data.c3d_pl, continuity, 11, 40, &mut ev)?;
            self.trace.approx_runs += 1;
            self.trace.evaluator_calls += ev.calls;
            if !approx.is_done() && !approx.has_result() {
                self.done = false;
                self.trace.exit = 7;
                return Ok(());
            }
            let c2d = MakeCurveFromApprox::new(&approx).curve2d_from_two_1d(1, 2)?;
            let hc2d: HCurve2d = Arc::new(Curve2d::BSpline(c2d));
            let ha = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(&hc2d)?);
            data.cons.load_curve(Some(ha.clone()))?;
            let approx_tol = self.compute_tol(&data.cons);
            self.trace.exit = 5;
            if is_valid_tol(approx_tol) && approx_tol < self.tol_reached {
                self.tol_reached = approx_tol;
                self.curve2d = Some(hc2d);
                self.hcurve2d = ha;
                self.trace.exit = 6;
            }
            self.done = is_valid_tol(self.tol_reached);
        }
        self.curve_on_surface = Some(data.cons);
        Ok(())
    }

    fn build_initial_distribution(&self, data: &mut Data) -> Result<bool> {
        let deltacons = (data.c2d_pl - data.c2d_pf) / NB_SAMPLES as f64;
        let deltac3d = (data.c3d_pl - data.c3d_pf) / NB_SAMPLES as f64;
        let mut wcons = data.c2d_pf;
        let mut wc3d = data.c3d_pf;
        for ii in 0..NB_SAMPLES {
            data.pc2d[ii] = wcons;
            data.pc3d[ii] = wc3d;
            wcons += deltacons;
            wc3d += deltac3d;
        }
        data.nb_pnt = NB_SAMPLES;
        data.pc2d[NB_SAMPLES] = data.c2d_pl;
        data.pc3d[NB_SAMPLES] = data.c3d_pl;
        if self.hcurve2d.continuity()? < Shape::C1 && !self.increase_initial_nb_samples(data)? {
            return Ok(false);
        }
        Ok(true)
    }

    fn increase_initial_nb_samples(&self, data: &mut Data) -> Result<bool> {
        let mut nb_int = self.hcurve2d.nb_intervals(Shape::C1)? + 1;
        let c1 = self.hcurve2d.intervals(Shape::C1)?; // aC1Intervals(i) = c1[i - 1]
        let len = c1.len() as i32;
        let iv = |i: i32| c1[(i - 1) as usize];
        let mut inter = 1;
        while inter <= nb_int && iv(inter) <= data.c3d_pf + self.delta_min {
            inter += 1;
        }
        while nb_int > 0 && iv(nb_int) >= data.c3d_pl - self.delta_min {
            nb_int -= 1;
        }
        let mut new_par = vec![data.c3d_pf];
        let mut ii = 1usize;
        while inter <= nb_int || (ii < NB_SAMPLES && inter <= len) {
            if ii > NB_SAMPLES {
                // OCCT reads its uninitialised sample array here (undefined behaviour).
                return Err(Error::Failure("Approx_SameParameter: C1 breaks walk past the samples (undefined in OCCT)"));
            }
            if iv(inter) < data.pc2d[ii] {
                new_par.push(iv(inter));
                if (data.pc2d[ii] - iv(inter)) <= self.delta_min {
                    ii += 1;
                    if ii > NB_SAMPLES {
                        ii = NB_SAMPLES;
                    }
                }
                inter += 1;
            } else {
                if (iv(inter) - data.pc2d[ii]) > self.delta_min {
                    new_par.push(data.pc2d[ii]);
                }
                ii += 1;
            }
        }
        data.nb_pnt = new_par.len();
        if data.nb_pnt > MAX_ARRAY_SIZE - 1 {
            return Ok(false);
        }
        for ii in 1..data.nb_pnt {
            data.pc2d[ii] = new_par[ii];
            data.pc3d[ii] = new_par[ii];
        }
        data.pc3d[data.nb_pnt] = data.c3d_pl;
        data.pc2d[data.nb_pnt] = data.c2d_pl;
        Ok(true)
    }

    /// Returns `Ok(None)` if any sampled 3D point, 2D UV point, or surface evaluation is non-finite (NaN / Inf).
    fn check_same_parameter(&self, data: &mut Data) -> Result<Option<bool>> {
        let tol2 = data.tol * data.tol;
        let mut is_same_param = true;
        let uv_f = self.hcurve2d.value(data.c2d_pf)?;
        let pcons = data.cons.value(data.c2d_pf)?;
        let pc3d = self.c3d.value(data.c3d_pf)?;
        if !is_finite_pnt2d(&uv_f) || !is_finite_pnt(&pcons) || !is_finite_pnt(&pc3d) {
            return Ok(None);
        }
        let mut dist2 = pcons.square_distance(&pc3d);
        if !dist2.is_finite() || precision::is_infinite(dist2) {
            return Ok(None);
        }
        let mut dmax2 = dist2;
        let uv_l = self.hcurve2d.value(data.c2d_pl)?;
        let pcons = data.cons.value(data.c2d_pl)?;
        let pc3d = self.c3d.value(data.c3d_pl)?;
        if !is_finite_pnt2d(&uv_l) || !is_finite_pnt(&pcons) || !is_finite_pnt(&pc3d) {
            return Ok(None);
        }
        dist2 = pcons.square_distance(&pc3d);
        if !dist2.is_finite() || precision::is_infinite(dist2) {
            return Ok(None);
        }
        dmax2 = if dmax2 < dist2 { dist2 } else { dmax2 };

        let mut projector = LocateExtPC::new(&self.c3d, data.c3d_pf, data.c3d_pl, data.tol)?;
        let mut count = 1usize;
        let mut previousp = data.c3d_pf;
        let mut initp = 0.0;
        let mut curp = 0.0;
        let bornesup = data.c3d_pl - self.delta_min;
        let mut is_proj_ok = false;
        for ii in 1..data.nb_pnt {
            let uv = self.hcurve2d.value(data.pc2d[ii])?;
            let pcons = data.cons.value(data.pc2d[ii])?;
            let pc3d = self.c3d.value(data.pc3d[ii])?;
            if !is_finite_pnt2d(&uv) || !is_finite_pnt(&pcons) || !is_finite_pnt(&pc3d) {
                return Ok(None);
            }
            dist2 = pcons.square_distance(&pc3d);
            if !dist2.is_finite() || precision::is_infinite(dist2) {
                return Ok(None);
            }
            let is_use_param = dist2 <= tol2 && data.pc3d[ii] > data.pc3d[count - 1] + self.delta_min;
            if is_use_param {
                if dmax2 < dist2 {
                    dmax2 = dist2;
                }
                data.pc3d[count] = data.pc3d[ii];
                initp = data.pc3d[count];
                previousp = initp;
                data.pc2d[count] = data.pc2d[ii];
                count += 1;
                continue;
            }
            if !is_proj_ok {
                initp = data.pc3d[ii];
            }
            // OCCT: isProjOk = isSameParam = false; (isProjOk is set again just below)
            is_same_param = false;
            projector.perform(&pcons, initp)?;
            if projector.is_done() {
                curp = projector.point()?.parameter();
                is_proj_ok = true;
            } else {
                let (ok, p) = project_point_on_curve(initp, &pcons, data.tol, 30, &self.c3d)?;
                is_proj_ok = ok;
                curp = p;
            }
            is_proj_ok = is_proj_ok && curp > previousp + self.delta_min && curp < bornesup;
            if is_proj_ok {
                data.pc3d[count] = curp;
                initp = curp;
                previousp = curp;
                data.pc2d[count] = data.pc2d[ii];
                count += 1;
                continue;
            }
            let (done, exts) = ext_pc(&pcons, &self.c3d, data.c3d_pf, data.c3d_pl, data.tol)?;
            if !done || exts.is_empty() {
                continue;
            }
            let mut ind_min = 0usize;
            let mut cur_dist_min = precision::REAL_LAST;
            for (i, e) in exts.iter().enumerate() {
                let d = e.1.square_distance(&pcons);
                if d < cur_dist_min {
                    cur_dist_min = d;
                    ind_min = i + 1;
                }
            }
            if ind_min != 0 {
                curp = exts[ind_min - 1].0;
                if curp > previousp + self.delta_min && curp < bornesup {
                    data.pc3d[count] = curp;
                    initp = curp;
                    previousp = curp;
                    data.pc2d[count] = data.pc2d[ii];
                    count += 1;
                    is_proj_ok = true;
                }
            }
        }
        data.nb_pnt = count;
        data.pc2d[count] = data.c2d_pl;
        data.pc3d[count] = data.c3d_pl;
        let _ = (dmax2, curp);
        Ok(Some(is_same_param))
    }

    fn compute_tangents(&self, cons: &CurveOnSurface) -> Result<Option<[f64; 2]>> {
        let small = 1.0e-12;
        let pf = self.c3d.first_parameter();
        let rc = cons.d1(pf)?;
        let r3 = self.c3d.d1(pf)?;
        let m = rc.d1.magnitude();
        let first = if m > small { r3.d1.magnitude() / m } else { return Ok(None) };
        let pl = self.c3d.last_parameter();
        let rc = cons.d1(pl)?;
        let r3 = self.c3d.d1(pl)?;
        let m = rc.d1.magnitude();
        let last = if m > small { r3.d1.magnitude() / m } else { return Ok(None) };
        Ok(Some([first, last]))
    }

    fn increase_nb_poles(&self, poles: &[f64], flat_knots: &[f64], data: &mut Data, best_sq_tol: &mut f64) -> Result<bool> {
        let mut projector = LocateExtPC::new(&self.c3d, self.c3d.first_parameter(), self.c3d.last_parameter(), data.tol)?;
        let mut curp = 0.0;
        let mut projok = false;
        let degree = 3;
        let mut newcount = 0usize;
        let nb = data.nb_pnt;
        for ii in 0..nb {
            data.new_pc2d[newcount] = data.pc2d[ii];
            data.new_pc3d[newcount] = data.pc3d[ii];
            newcount += 1;
            if nb - ii + newcount == MAX_ARRAY_SIZE {
                continue;
            }
            let mut eval_result = [0.0];
            bsplclib::eval_extrap(0.5 * (data.pc3d[ii] + data.pc3d[ii + 1]), false, 0, [degree, degree], 3, flat_knots, 1, poles, &mut eval_result)?;
            let er = eval_result[0];
            if er < data.pc2d[ii] || er > data.pc2d[ii + 1] {
                let ucons = 0.5 * (data.pc2d[ii] + data.pc2d[ii + 1]);
                let uc3d = 0.5 * (data.pc3d[ii] + data.pc3d[ii + 1]);
                let pcons = data.cons.value(ucons)?;
                projector.perform(&pcons, uc3d)?;
                if projector.is_done() {
                    curp = projector.point()?.parameter();
                    let dist_2 = projector.square_distance()?;
                    if dist_2 > *best_sq_tol {
                        *best_sq_tol = dist_2;
                    }
                    projok = true;
                } else {
                    let (ok, p) = project_point_on_curve(uc3d, &pcons, data.tol, 30, &self.c3d)?;
                    projok = ok;
                    curp = p;
                }
                if projok && curp > data.pc3d[ii] + self.delta_min && curp < data.pc3d[ii + 1] - self.delta_min {
                    data.new_pc3d[newcount] = curp;
                    data.new_pc2d[newcount] = ucons;
                    newcount += 1;
                }
            }
        }
        data.new_pc3d[newcount] = data.pc3d[nb];
        data.new_pc2d[newcount] = data.pc2d[nb];
        if nb != newcount && newcount < MAX_ARRAY_SIZE - 1 {
            data.swap(newcount);
            return Ok(true);
        }

        newcount = 0;
        for n in 0..nb {
            data.new_pc3d[newcount] = data.pc3d[n];
            data.new_pc2d[newcount] = data.pc2d[n];
            newcount += 1;
            if nb - n + newcount == MAX_ARRAY_SIZE {
                continue;
            }
            let ucons = 0.5 * (data.pc2d[n] + data.pc2d[n + 1]);
            let uc3d = 0.5 * (data.pc3d[n] + data.pc3d[n + 1]);
            let pcons = data.cons.value(ucons)?;
            projector.perform(&pcons, uc3d)?;
            if projector.is_done() {
                curp = projector.point()?.parameter();
                let dist_2 = projector.square_distance()?;
                if dist_2 > *best_sq_tol {
                    *best_sq_tol = dist_2;
                }
                projok = true;
            } else {
                let (ok, p) = project_point_on_curve(uc3d, &pcons, data.tol, 30, &self.c3d)?;
                projok = ok;
                curp = p;
            }
            if projok && curp > data.pc3d[n] + self.delta_min && curp < data.pc3d[n + 1] - self.delta_min {
                data.new_pc3d[newcount] = curp;
                data.new_pc2d[newcount] = ucons;
                newcount += 1;
            }
        }
        data.new_pc3d[newcount] = data.pc3d[nb];
        data.new_pc2d[newcount] = data.pc2d[nb];
        if nb != newcount {
            data.swap(newcount);
            return Ok(true);
        }
        let _ = (curp, projok);
        Ok(false)
    }
}

/// RealToInt: truncation toward zero (Standard_Real.hxx).
fn real_to_int(v: f64) -> i32 {
    v as i32
}

/// Interpolate (Approx_SameParameter::Interpolate): the cubic change of variable through the samples, with the
/// end tangents. False when BSplCLib::Interpolate reports an inversion problem.
fn interpolate(data: &Data, tang_first: f64, tang_last: f64, poles: &mut [f64], flat_knots: &mut [f64]) -> bool {
    let num_poles = data.nb_pnt + 3;
    let mut contact_order = vec![0i32; num_poles];
    let mut parameters = vec![0.0; num_poles];
    contact_order[1] = 1;
    contact_order[num_poles - 2] = 1;
    for k in 0..4 {
        flat_knots[k] = data.c3d_pf;
        flat_knots[num_poles + k] = data.c3d_pl;
    }
    poles[0] = data.c2d_pf;
    poles[num_poles - 1] = data.c2d_pl;
    poles[1] = tang_first;
    poles[num_poles - 2] = tang_last;
    parameters[0] = data.c3d_pf;
    parameters[1] = data.c3d_pf;
    parameters[num_poles - 2] = data.c3d_pl;
    parameters[num_poles - 1] = data.c3d_pl;
    // OCCT 1-based: for ii = 3..num_poles-2: Poles(ii) = PC2d[ii-2], Parameters(ii) = FlatKnots(ii+2) = PC3d[ii-2]
    for ii in 3..=num_poles - 2 {
        poles[ii - 1] = data.pc2d[ii - 2];
        parameters[ii - 1] = data.pc3d[ii - 2];
        flat_knots[ii + 1] = data.pc3d[ii - 2];
    }
    bsplclib::interpolate(3, flat_knots, &parameters, &contact_order, 1, poles).is_ok()
}

