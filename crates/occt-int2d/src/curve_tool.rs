//! Geom2dInt_Geom2dCurveTool (the curve tool of Geom2dInt_GInter) and Geom2dInt_TheProjPCurOfGInter (the
//! projection of a point on a parametric curve: Extrema_GCurveLocator sampling then Extrema_GenLocateExtPC, a
//! math_FunctionRoot on Extrema_GFuncExtPC), private 2D ports of the Extrema templates.

use crate::error::{Error, Result};
use crate::pconic::ParCurve;
use occt_geom::{CurveType, Geom2dAdaptorCurve, Shape};
use occt_gp::{precision, Pnt2d, Vec2d};
use occt_math::{Function, FunctionRoot, FunctionWithDerivative};

/// RealToInt: truncation clamped to the int range.
#[inline]
fn real_to_int(x: f64) -> i32 {
    if x < i32::MIN as f64 {
        i32::MIN
    } else if x > i32::MAX as f64 {
        i32::MAX
    } else {
        x as i32
    }
}

/// A Geom2dAdaptor_Curve seen through Geom2dInt_Geom2dCurveTool.
#[derive(Clone, Copy)]
pub struct CurveTool<'a>(pub &'a Geom2dAdaptorCurve);

impl CurveTool<'_> {
    #[inline]
    pub fn get_type(&self) -> CurveType {
        self.0.get_type()
    }
    #[inline]
    pub fn first_parameter(&self) -> f64 {
        self.0.first_parameter()
    }
    #[inline]
    pub fn last_parameter(&self) -> f64 {
        self.0.last_parameter()
    }
    /// NbIntervals (GeomAbs_C1).
    pub fn nb_intervals(&self) -> Result<i32> {
        Ok(self.0.nb_intervals(Shape::C1)?)
    }
    /// Intervals (GeomAbs_C1): NbIntervals + 1 parameters.
    pub fn intervals(&self) -> Result<Vec<f64>> {
        Ok(self.0.intervals(Shape::C1)?)
    }
    /// NbSamples(C)
    pub fn nb_samples_all(&self) -> Result<i32> {
        let mut nbs = self.0.nb_samples()?;
        if self.get_type() == CurveType::Circle {
            let min_r = 1.0;
            let r = self.0.circle()?.radius();
            if r > min_r {
                let angl = 0.283079;
                let n = real_to_int((self.last_parameter() - self.first_parameter()) / angl);
                nbs = n.max(nbs);
            }
        }
        Ok(nbs)
    }
    /// NbSamples(C, U0, U1)
    pub fn nb_samples_range(&self, u0: f64, u1: f64) -> Result<i32> {
        let typ = self.get_type();
        let mut nbs = self.0.nb_samples()?;
        if typ == CurveType::BSplineCurve {
            let t = self.last_parameter() - self.first_parameter();
            if t > precision::p_confusion() {
                let mut t1 = u1 - u0;
                if t1 < 0.0 {
                    t1 = -t1;
                }
                nbs = self.0.nb_knots()?;
                nbs *= self.0.degree()?;
                let anb = t1 / t * nbs as f64;
                nbs = anb as i32;
                let min_pnt_nb = (self.0.degree()? + 1).max(4);
                if nbs < min_pnt_nb {
                    nbs = min_pnt_nb;
                }
            }
        } else if typ == CurveType::Circle {
            let min_r = 1.0;
            let r = self.0.circle()?.radius();
            if r > min_r {
                let angl = 0.283079;
                let n = real_to_int((u1 - u0).abs() / angl);
                nbs = n.max(nbs);
            }
        }
        if nbs > 300 {
            nbs = 300;
        }
        Ok(nbs)
    }
}

/// Extrema_GCurveLocator::Locate(P, C, NbU, Umin, Usup): the best of NbU - 1 samples (the last one is never
/// evaluated, as in OCCT).
fn locate(p: &Pnt2d, c: &Geom2dAdaptorCurve, nb_u: i32, umin: f64, usup: f64) -> Result<(f64, Pnt2d)> {
    if nb_u < 2 {
        return Err(Error::OutOfRange("Extrema_GCurveLocator::Locate"));
    }
    let uinf = c.first_parameter();
    let ulast = c.last_parameter();
    let u1 = uinf.min(ulast);
    let u2 = uinf.max(ulast);
    let mut u11 = umin.min(usup);
    let mut u12 = umin.max(usup);
    if u11 < u1 - precision::REAL_EPSILON {
        u11 = u1;
    }
    if u12 > u2 + precision::REAL_EPSILON {
        u12 = u2;
    }
    let mut u = u11;
    let pas_u = (u12 - u) / (nb_u - 1) as f64;
    let mut dist2_min = precision::REAL_LAST;
    let mut u_min = 0.0;
    let mut pnt_min = Pnt2d::default();
    for _ in 1..nb_u {
        let pt = c.value(u)?;
        let d2 = pt.square_distance(p);
        if d2 < dist2_min {
            dist2_min = d2;
            u_min = u;
            pnt_min = pt;
        }
        u += pas_u;
    }
    Ok((u_min, pnt_min))
}

const TOL_FACTOR: f64 = 1.0e-12;
const MIN_TOL: f64 = 1.0e-20;
const MIN_STEP: f64 = 1.0e-7;
const MAX_ORDER: i32 = 3;

/// Extrema_GFuncExtPC on a 2D curve (Geom2dInt_PCLocFOfTheLocateExtPCOfTheProjPCurOfGInter).
struct FuncExtPC2d<'a> {
    p: Pnt2d,
    c: &'a Geom2dAdaptorCurve,
    u: f64,
    pc: Pnt2d,
    d1f: f64,
    sq_dist: Vec<f64>,
    is_min: Vec<bool>,
    point: Vec<f64>,
    tol: f64,
    max_deriv_order: i32,
    uinfium: f64,
    usupremum: f64,
    err: Option<Error>,
}

impl<'a> FuncExtPC2d<'a> {
    /// The default object followed by Initialize(C).
    fn initialized(c: &'a Geom2dAdaptorCurve) -> Result<Self> {
        let mut f = FuncExtPC2d {
            p: Pnt2d::default(),
            c,
            u: 0.0,
            pc: Pnt2d::default(),
            d1f: 0.0,
            sq_dist: Vec::new(),
            is_min: Vec::new(),
            point: Vec::new(),
            tol: MIN_TOL,
            max_deriv_order: 0,
            uinfium: c.first_parameter(),
            usupremum: c.last_parameter(),
            err: None,
        };
        match c.get_type() {
            CurveType::BezierCurve | CurveType::BSplineCurve | CurveType::OffsetCurve | CurveType::OtherCurve => {
                f.max_deriv_order = MAX_ORDER;
                f.tol = f.search_of_tolerance()?;
            }
            _ => {
                f.max_deriv_order = 0;
                f.tol = MIN_TOL;
            }
        }
        Ok(f)
    }

    fn set_point(&mut self, p: Pnt2d) {
        self.p = p;
        self.point.clear();
        self.sq_dist.clear();
        self.is_min.clear();
    }

    fn search_of_tolerance(&self) -> Result<f64> {
        const NPOINT: i32 = 10;
        let step = (self.usupremum - self.uinfium) / NPOINT as f64;
        let mut max = -precision::infinite();
        for num in 0..=NPOINT {
            let mut u = self.uinfium + num as f64 * step;
            if u > self.usupremum {
                u = self.usupremum;
            }
            let vder = self.c.d1(u)?.d1;
            if precision::is_infinite(vder.x()) || precision::is_infinite(vder.y()) {
                continue;
            }
            let vm = vder.magnitude();
            if vm > max {
                max = vm;
            }
        }
        Ok((max * TOL_FACTOR).max(MIN_TOL))
    }

    fn try_value(&mut self, uu: f64, f: &mut f64) -> Result<bool> {
        self.u = uu;
        let r = self.c.d1(self.u)?;
        self.pc = r.p;
        let mut d1c = r.d1;
        if precision::is_infinite(d1c.x()) || precision::is_infinite(d1c.y()) {
            *f = precision::infinite();
            return Ok(false);
        }
        let mut ndu = d1c.magnitude();
        if self.max_deriv_order != 0 && ndu <= self.tol {
            const DIVISION_FACTOR: f64 = 1.0e-3;
            let du = if self.usupremum >= f64::MAX || self.uinfium <= -f64::MAX {
                0.0
            } else {
                self.usupremum - self.uinfium
            };
            let delta = (du * DIVISION_FACTOR).max(MIN_STEP);
            let mut n = 1;
            let mut vv;
            let mut found;
            loop {
                n += 1;
                vv = self.c.dn(self.u, n)?;
                ndu = vv.magnitude();
                found = ndu > self.tol;
                if found || n >= self.max_deriv_order {
                    break;
                }
            }
            if found {
                let u = if self.u - self.uinfium < delta { self.u + delta } else { self.u - delta };
                let p1 = self.c.value(self.u.min(u))?;
                let p2 = self.c.value(self.u.max(u))?;
                let v1 = Vec2d::from_points(&p1, &p2);
                let dir_factor = vv.dot(&v1);
                d1c = if dir_factor < 0.0 { vv.reversed() } else { vv };
            } else {
                let ptemp = Pnt2d::default();
                let (p1, p2, p3, grown);
                if self.u - self.uinfium < 2.0 * delta {
                    p1 = self.c.value(self.u)?;
                    p2 = self.c.value(self.u + delta)?;
                    p3 = self.c.value(self.u + 2.0 * delta)?;
                    grown = true;
                } else {
                    p1 = self.c.value(self.u - 2.0 * delta)?;
                    p2 = self.c.value(self.u - delta)?;
                    p3 = self.c.value(self.u)?;
                    grown = false;
                }
                let v1 = Vec2d::from_points(&ptemp, &p1);
                let v2 = Vec2d::from_points(&ptemp, &p2);
                let v3 = Vec2d::from_points(&ptemp, &p3);
                d1c = if grown {
                    v1.multiplied(-3.0).added(&v2.multiplied(4.0)).subtracted(&v3)
                } else {
                    v1.subtracted(&v2.multiplied(4.0)).added(&v3.multiplied(3.0))
                };
            }
            ndu = d1c.magnitude();
        }
        if ndu <= MIN_TOL {
            return Ok(false);
        }
        let ppc = Vec2d::from_points(&self.p, &self.pc);
        *f = ppc.dot(&d1c) / ndu;
        Ok(true)
    }

    fn try_values(&mut self, uu: f64, f: &mut f64, df: &mut f64) -> Result<bool> {
        let pc_old = self.pc;
        let p_old = self.p;
        if !self.try_value(uu, f)? {
            return Ok(false);
        }
        self.u = uu;
        self.pc = pc_old;
        self.p = p_old;
        let r = self.c.d2(self.u)?;
        self.pc = r.p;
        let (d1c, d2c) = (r.d1, r.d2);
        let ndu = d1c.magnitude();
        if ndu <= self.tol {
            const DIVISION_FACTOR: f64 = 0.01;
            let du = if self.usupremum >= f64::MAX || self.uinfium <= -f64::MAX {
                0.0
            } else {
                self.usupremum - self.uinfium
            };
            let delta = (du * DIVISION_FACTOR).max(MIN_STEP);
            let (mut f1, mut f2, mut f3) = (0.0, 0.0, 0.0);
            if self.u - self.uinfium < 2.0 * delta {
                f1 = *f;
                let u2 = self.u + delta;
                let u3 = self.u + delta * 2.0;
                if !(self.try_value(u2, &mut f2)? && self.try_value(u3, &mut f3)?) {
                    return Ok(false);
                }
                *df = (-3.0 * f1 + 4.0 * f2 - f3) / (2.0 * delta);
            } else {
                f3 = *f;
                let u1 = self.u - delta * 2.0;
                let u2 = self.u - delta;
                if !(self.try_value(u2, &mut f2)? && self.try_value(u1, &mut f1)?) {
                    return Ok(false);
                }
                *df = (f1 - 4.0 * f2 + 3.0 * f3) / (2.0 * delta);
            }
            self.u = uu;
            self.pc = pc_old;
            self.p = p_old;
        } else {
            let ppc = Vec2d::from_points(&self.p, &self.pc);
            *df = ndu + (ppc.dot(&d2c) / ndu) - *f * (d1c.dot(&d2c)) / (ndu * ndu);
        }
        self.d1f = *df;
        Ok(true)
    }

    fn record<T>(&mut self, r: Result<T>, fail: T) -> T {
        match r {
            Ok(v) => v,
            Err(e) => {
                self.err.get_or_insert(e);
                fail
            }
        }
    }
}

impl Function for FuncExtPC2d<'_> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        let r = self.try_value(x, f);
        self.record(r, false)
    }
    fn get_state_number(&mut self) -> i32 {
        self.sq_dist.push(self.pc.square_distance(&self.p));
        let (mut ff, mut dd) = (0.0, 0.0);
        let u = self.u;
        let r = self.try_values(u, &mut ff, &mut dd);
        self.record(r, false);
        self.is_min.push(self.d1f > 0.0);
        self.point.push(self.u);
        0
    }
}

impl FunctionWithDerivative for FuncExtPC2d<'_> {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        let mut f = 0.0;
        self.values(x, &mut f, d)
    }
    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        let r = self.try_values(x, f, d);
        self.record(r, false)
    }
}

/// Geom2dInt_TheProjPCurOfGInter::FindParameter(C, P, LowParameter, HighParameter, Tol)
pub fn proj_find_parameter(c: &Geom2dAdaptorCurve, p: &Pnt2d, low: f64, high: f64) -> Result<f64> {
    let tool = CurveTool(c);
    let nb_pts = tool.nb_samples_all()?;
    let eps_x = 1.0e-10;
    let (defaultparam, _) = locate(p, c, nb_pts, low, high)?;
    // Extrema_GenLocateExtPC(P, C, U0, TolU) on the curve's own range.
    let mut f = FuncExtPC2d::initialized(c)?;
    f.set_point(*p);
    let s = FunctionRoot::new_bounded(&mut f, defaultparam, eps_x, c.first_parameter(), c.last_parameter(), 100);
    if let Some(e) = f.err.take() {
        return Err(e);
    }
    let mut done = s.is_done();
    if done {
        // Point() reads the first recorded solution (an unchecked sequence read in OCCT).
        match f.point.first().copied() {
            Some(uu) => {
                let mut ff = 0.0;
                if f.value(uu, &mut ff) {
                    if ff.abs() >= 1.0e-07 {
                        done = false;
                    }
                } else {
                    done = false;
                }
                if let Some(e) = f.err.take() {
                    return Err(e);
                }
            }
            None => return Err(Error::OutOfRange("Extrema_GenLocateExtPC::Point")),
        }
    }
    if !done || !f.is_min[0] {
        return Ok(defaultparam);
    }
    Ok(f.point[0])
}

impl ParCurve for CurveTool<'_> {
    fn value(&self, u: f64) -> Result<Pnt2d> {
        Ok(self.0.value(u)?)
    }
    fn d1(&self, u: f64) -> Result<(Pnt2d, Vec2d)> {
        let r = self.0.d1(u)?;
        Ok((r.p, r.d1))
    }
    fn d2(&self, u: f64, norm: &mut Vec2d) -> Result<(Pnt2d, Vec2d)> {
        let r = self.0.d2(u)?;
        *norm = r.d2;
        Ok((r.p, r.d1))
    }
    fn eps_x(&self) -> f64 {
        1.0e-10
    }
    fn nb_samples(&self, u0: f64, u1: f64) -> Result<i32> {
        self.nb_samples_range(u0, u1)
    }
    fn find_parameter(&self, p: &Pnt2d, _tol: f64) -> Result<f64> {
        proj_find_parameter(self.0, p, self.first_parameter(), self.last_parameter())
    }
    fn find_parameter_in(&self, p: &Pnt2d, lo: f64, hi: f64, _tol: f64) -> Result<f64> {
        proj_find_parameter(self.0, p, lo, hi)
    }
}
