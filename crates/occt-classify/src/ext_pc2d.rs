//! Extrema_ExtPC2d: extrema of the distance from a 2D point to a 2D curve. Extrema_ExtPC2d.hxx instantiates the
//! same three templates as Extrema_ExtPC on Adaptor2d_Curve2d / Extrema_Curve2dTool:
//! - Extrema_GGExtPC.hxx ([`ExtPC2d`]): dispatch by curve type (closed forms of Extrema_ExtPElC2d for lines and
//!   conics; sampling per knot span for B-splines; per C2 interval for offset/other curves), solution filtering and
//!   the end-point post-processing;
//! - Extrema_GGenExtPC.hxx ([`GenExtPC2d`]): math_FunctionRoots on one interval;
//! - Extrema_GFuncExtPC.hxx ([`FuncExtPC2d`]): F(u) = (C(u) - P) . C'(u) / |C'(u)| with its derivative.
//!
//! The code is occt-extrema's `ext_pc.rs` (the 3D instance) with the 2D types, kept line for line so both follow the
//! same template. Differences of the 2D instance: Extrema_Curve2dTool::IsPeriodic is the adaptor's (3D adds circles
//! and ellipses); Extrema_ExtPElC2d's line and circle cases set IsDone differently (see `extrema2d.rs`).
//!
//! Not ported: Extrema_Curve2dTool::DeflCurvIntervals's GCPnts_TangentialDeflection branch: `Err(NotImplemented)`.
//! Follow-up: move to occt-extrema (it has only the 3D instance).

use occt_geom::{CurveType, Shape};
use occt_gp::{elclib, precision, Pnt2d, Vec2d};
use occt_math::{Function, FunctionRoots, FunctionWithDerivative};

use crate::extrema2d::{Curve2dTool, ExtPElC2d, POnCurv2d};
use crate::{Error, Result};

const TOL_FACTOR: f64 = 1.0e-12;
const MIN_TOL: f64 = 1.0e-20;
const MIN_STEP: f64 = 1.0e-7;
const MAX_ORDER: i32 = 3;

/// RealToInt (Standard_Real.hxx): truncation, clamped to the int range.
#[inline]
pub(crate) fn real_to_int(x: f64) -> i32 {
    if x < i32::MIN as f64 {
        i32::MIN
    } else if x > i32::MAX as f64 {
        i32::MAX
    } else {
        x as i32
    }
}

/// Extrema_GFuncExtPC on a 3D curve.
pub struct FuncExtPC2d<'a, C: Curve2dTool + ?Sized> {
    p: Pnt2d,
    c: &'a C,
    u: f64,
    pc: Pnt2d,
    d1f: f64,
    sq_dist: Vec<f64>,
    is_min: Vec<i32>,
    point: Vec<POnCurv2d>,
    tol: f64,
    max_deriv_order: i32,
    uinfium: f64,
    usupremum: f64,
    /// The first exception an evaluation raised (OCCT would unwind with it).
    err: Option<Error>,
}

impl<'a, C: Curve2dTool + ?Sized> FuncExtPC2d<'a, C> {
    /// Extrema_GFuncExtPC(P, C)
    pub fn new(p: Pnt2d, c: &'a C) -> Result<Self> {
        let mut f = FuncExtPC2d {
            p,
            c,
            u: 0.0,
            pc: Pnt2d::default(),
            d1f: 0.0,
            sq_dist: Vec::new(),
            is_min: Vec::new(),
            point: Vec::new(),
            tol: MIN_TOL,
            max_deriv_order: 0,
            uinfium: 0.0,
            usupremum: 0.0,
            err: None,
        };
        f.initialize(c)?;
        Ok(f)
    }

    /// Initialize(C): clears the solutions, sets the sub-interval to the curve's range and the singularity tolerance.
    pub fn initialize(&mut self, c: &'a C) -> Result<()> {
        self.c = c;
        self.point.clear();
        self.sq_dist.clear();
        self.is_min.clear();
        self.sub_interval_initialize(c.first_parameter(), c.last_parameter());
        match c.get_type() {
            CurveType::BezierCurve | CurveType::BSplineCurve | CurveType::OffsetCurve | CurveType::OtherCurve => {
                self.max_deriv_order = MAX_ORDER;
                self.tol = self.search_of_tolerance()?;
            }
            _ => {
                self.max_deriv_order = 0;
                self.tol = MIN_TOL;
            }
        }
        Ok(())
    }

    /// SetPoint(P): also clears the solutions.
    pub fn set_point(&mut self, p: Pnt2d) {
        self.p = p;
        self.point.clear();
        self.sq_dist.clear();
        self.is_min.clear();
    }

    pub fn sub_interval_initialize(&mut self, ufirst: f64, ulast: f64) {
        self.uinfium = ufirst;
        self.usupremum = ulast;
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
            let (_, vder) = self.c.d1(u)?;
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
        let (pc, mut d1c) = self.c.d1(self.u)?;
        self.pc = pc;
        if precision::is_infinite(d1c.x()) || precision::is_infinite(d1c.y()) {
            *f = precision::infinite();
            return Ok(false);
        }
        let mut ndu = d1c.magnitude();
        if self.max_deriv_order != 0 && ndu <= self.tol {
            // Singular case.
            const DIVISION_FACTOR: f64 = 1.0e-3;
            let du = if self.usupremum >= f64::MAX || self.uinfium <= -f64::MAX {
                0.0
            } else {
                self.usupremum - self.uinfium
            };
            let delta = (du * DIVISION_FACTOR).max(MIN_STEP);
            // Derivative approximated by a Taylor series.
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
                d1c = if dir_factor < 0.0 { -vv } else { vv };
            } else {
                // Derivative approximated by three points.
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
                d1c = if grown { -3.0 * v1 + 4.0 * v2 - v3 } else { v1 - 4.0 * v2 + 3.0 * v3 };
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
        let (pc, d1c, d2c) = self.c.d2(self.u)?;
        self.pc = pc;
        let ndu = d1c.magnitude();
        if ndu <= self.tol {
            // Singular case: derivative approximated by three points.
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
                if self.err.is_none() {
                    self.err = Some(e);
                }
                fail
            }
        }
    }

    pub fn nb_ext(&self) -> i32 {
        self.sq_dist.len() as i32
    }
    pub fn square_distance(&self, n: i32) -> f64 {
        self.sq_dist[n as usize - 1]
    }
    pub fn is_min(&self, n: i32) -> bool {
        self.is_min[n as usize - 1] == 1
    }
    pub fn point(&self, n: i32) -> POnCurv2d {
        self.point[n as usize - 1]
    }
    /// The first evaluation error since the last call (taken).
    pub fn take_error(&mut self) -> Option<Error> {
        self.err.take()
    }
}

impl<C: Curve2dTool + ?Sized> Function for FuncExtPC2d<'_, C> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        let r = self.try_value(x, f);
        self.record(r, false)
    }
    fn get_state_number(&mut self) -> i32 {
        self.sq_dist.push(self.pc.square_distance(&self.p));
        // It is necessary to always compute myD1f.
        let (mut ff, mut dd) = (0.0, 0.0);
        let u = self.u;
        let r = self.try_values(u, &mut ff, &mut dd);
        self.record(r, false);
        self.is_min.push(if self.d1f > 0.0 { 1 } else { 0 });
        self.point.push(POnCurv2d::new(self.u, self.pc));
        0
    }
}

impl<C: Curve2dTool + ?Sized> FunctionWithDerivative for FuncExtPC2d<'_, C> {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        let mut f = 0.0;
        self.values(x, &mut f, d)
    }
    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        let r = self.try_values(x, f, d);
        self.record(r, false)
    }
}

/// Extrema_GGenExtPC: the roots of the extremum function on [Umin, Usup] with math_FunctionRoots.
pub struct GenExtPC2d<'a, C: Curve2dTool + ?Sized> {
    done: bool,
    nbsample: i32,
    umin: f64,
    usup: f64,
    tolu: f64,
    tol_f: f64,
    f: FuncExtPC2d<'a, C>,
}

impl<'a, C: Curve2dTool + ?Sized> GenExtPC2d<'a, C> {
    /// The default-constructed object followed by Initialize(C) (the Extrema_GGExtPC member).
    pub fn with_curve(c: &'a C) -> Result<Self> {
        Ok(GenExtPC2d {
            done: false,
            nbsample: 0,
            umin: 0.0,
            usup: 0.0,
            tolu: 0.0,
            tol_f: 0.0,
            f: FuncExtPC2d::new(Pnt2d::default(), c)?,
        })
    }

    /// Initialize(C)
    pub fn initialize_curve(&mut self, c: &'a C) -> Result<()> {
        self.f.initialize(c)
    }

    /// Initialize(NbU, Umin, Usup, TolU, TolF)
    pub fn initialize(&mut self, nb_u: i32, umin: f64, usup: f64, tolu: f64, tol_f: f64) {
        self.nbsample = nb_u;
        self.tolu = tolu;
        self.tol_f = tol_f;
        self.umin = umin;
        self.usup = usup;
    }

    /// Perform(P)
    pub fn perform(&mut self, p: Pnt2d) -> Result<()> {
        self.f.set_point(p);
        self.f.sub_interval_initialize(self.umin, self.usup);
        self.done = false;
        let s = FunctionRoots::new(&mut self.f, self.umin, self.usup, self.nbsample, self.tolu, self.tol_f, self.tol_f, 0.0);
        if let Some(e) = self.f.take_error() {
            return Err(e);
        }
        if !s.is_done() || s.is_all_null()? {
            return Ok(());
        }
        self.done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GGenExtPC2d::NbExt"));
        }
        Ok(self.f.nb_ext())
    }
    pub fn square_distance(&self, n: i32) -> f64 {
        self.f.square_distance(n)
    }
    pub fn is_min(&self, n: i32) -> bool {
        self.f.is_min(n)
    }
    pub fn point(&self, n: i32) -> POnCurv2d {
        self.f.point(n)
    }
}

/// Extrema_ExtPC (Extrema_GGExtPC on Adaptor3d_Curve).
pub struct ExtPC2d<'a, C: Curve2dTool + ?Sized> {
    c: &'a C,
    pf: Pnt2d,
    pl: Pnt2d,
    ext_pelc: ExtPElC2d,
    point: Vec<POnCurv2d>,
    done: bool,
    dist1: f64,
    dist2: f64,
    ext_pc: Option<GenExtPC2d<'a, C>>,
    ext_pc_curve_init: bool,
    tolu: f64,
    tolf: f64,
    sample: i32,
    intuinf: f64,
    intusup: f64,
    uinf: f64,
    usup: f64,
    ty: CurveType,
    is_min: Vec<bool>,
    sq_dist: Vec<f64>,
}

impl<'a, C: Curve2dTool + ?Sized> ExtPC2d<'a, C> {
    /// Extrema_ExtPC(P, C, TolF = 1e-10): the whole curve range.
    pub fn new(p: &Pnt2d, c: &'a C, tol_f: f64) -> Result<Self> {
        Self::with_range(p, c, c.first_parameter(), c.last_parameter(), tol_f)
    }

    /// Extrema_ExtPC(P, C, Uinf, Usup, TolF = 1e-10)
    pub fn with_range(p: &Pnt2d, c: &'a C, uinf: f64, usup: f64, tol_f: f64) -> Result<Self> {
        let mut e = Self::initialized(c, uinf, usup, tol_f)?;
        e.perform(p)?;
        Ok(e)
    }

    /// The default-constructed object after Initialize(C, Uinf, Usup, TolF).
    pub fn initialized(c: &'a C, uinf: f64, usup: f64, tol_f: f64) -> Result<Self> {
        Ok(ExtPC2d {
            c,
            pf: Pnt2d::default(),
            pl: Pnt2d::default(),
            ext_pelc: ExtPElC2d::new(),
            point: Vec::new(),
            done: false,
            dist1: f64::MAX,
            dist2: f64::MAX,
            ext_pc: None,
            ext_pc_curve_init: false,
            tolu: c.resolution(precision::confusion()),
            tolf: tol_f,
            sample: 17,
            intuinf: uinf,
            intusup: usup,
            uinf,
            usup,
            ty: c.get_type(),
            is_min: Vec::new(),
            sq_dist: Vec::new(),
        })
    }

    /// Initialize(C, Uinf, Usup, TolF)
    pub fn initialize(&mut self, c: &'a C, uinf: f64, usup: f64, tol_f: f64) {
        self.c = c;
        self.intuinf = uinf;
        self.uinf = uinf;
        self.intusup = usup;
        self.usup = usup;
        self.tolf = tol_f;
        self.tolu = c.resolution(precision::confusion());
        self.ty = c.get_type();
        self.done = false;
        self.dist1 = f64::MAX;
        self.dist2 = f64::MAX;
        self.sample = 17;
        self.ext_pc_curve_init = false;
    }

    fn ensure_ext_pc(&mut self) -> Result<()> {
        if self.ext_pc_curve_init && self.ext_pc.is_some() {
            return Ok(());
        }
        match &mut self.ext_pc {
            Some(epc) => epc.initialize_curve(self.c)?,
            None => self.ext_pc = Some(GenExtPC2d::with_curve(self.c)?),
        }
        self.ext_pc_curve_init = true;
        Ok(())
    }

    /// Perform(P)
    pub fn perform(&mut self, p: &Pnt2d) -> Result<()> {
        let p = *p;
        self.sq_dist.clear();
        self.point.clear();
        self.is_min.clear();
        self.sample = 17;
        let t3d = precision::confusion();
        let c = self.c;

        if precision::is_infinite(self.uinf) {
            self.dist1 = f64::MAX;
        } else {
            self.pf = c.value(self.uinf)?;
            self.dist1 = p.square_distance(&self.pf);
        }
        if precision::is_infinite(self.usup) {
            self.dist2 = f64::MAX;
        } else {
            self.pl = c.value(self.usup)?;
            self.dist2 = p.square_distance(&self.pl);
        }

        match self.ty {
            CurveType::Circle => self.ext_pelc.perform_circ(&p, &c.circle()?, t3d, self.uinf, self.usup)?,
            CurveType::Ellipse => self.ext_pelc.perform_elips(&p, &c.ellipse()?, t3d, self.uinf, self.usup)?,
            CurveType::Parabola => self.ext_pelc.perform_parab(&p, &c.parabola()?, t3d, self.uinf, self.usup)?,
            CurveType::Hyperbola => self.ext_pelc.perform_hypr(&p, &c.hyperbola()?, t3d, self.uinf, self.usup)?,
            CurveType::Line => self.ext_pelc.perform_lin(&p, &c.line()?, t3d, self.uinf, self.usup),
            CurveType::BezierCurve => {
                self.intuinf = self.uinf;
                self.intusup = self.usup;
                self.sample = c.bezier()?.nb_poles() * 2;
                self.ensure_ext_pc()?;
                self.interval_perform(&p)?;
                return Ok(());
            }
            CurveType::BSplineCurve => self.perform_bspline(&p)?,
            _ => self.perform_general(&p)?,
        }

        // Postprocessing
        if matches!(self.ty, CurveType::BSplineCurve | CurveType::OffsetCurve | CurveType::OtherCurve) {
            let sc = precision::square_confusion();
            if self.dist1 < sc || self.dist2 < sc {
                let mut first_added = false;
                let mut last_added = false;
                for pt in &self.point {
                    let u = pt.parameter();
                    if (u - self.uinf).abs() < self.tolu {
                        first_added = true;
                    } else if (self.usup - u).abs() < self.tolu {
                        last_added = true;
                    }
                }
                if !first_added && self.dist1 < sc {
                    self.sq_dist.insert(0, self.dist1);
                    self.is_min.insert(0, true);
                    self.point.insert(0, POnCurv2d::new(self.uinf, self.pf));
                }
                if !last_added && self.dist2 < sc {
                    self.sq_dist.push(self.dist2);
                    self.is_min.push(true);
                    self.point.push(POnCurv2d::new(self.usup, self.pl));
                }
                self.done = true;
            }
        } else {
            self.done = self.ext_pelc.is_done();
            if self.done {
                let nb = self.ext_pelc.nb_ext()?;
                let periodic = c.is_periodic()?;
                for i in 1..=nb {
                    let mut pc = self.ext_pelc.point(i)?;
                    let mut u = pc.parameter();
                    if periodic {
                        u = elclib::in_period(u, self.uinf, self.uinf + c.period()?);
                    }
                    if u >= self.uinf - self.tolu && u <= self.usup + self.tolu {
                        pc = POnCurv2d::new(u, self.ext_pelc.point(i)?.value());
                        self.sq_dist.push(self.ext_pelc.square_distance(i)?);
                        self.is_min.push(self.ext_pelc.is_min(i)?);
                        self.point.push(pc);
                    }
                }
            }
        }
        Ok(())
    }

    fn perform_bspline(&mut self, p: &Pnt2d) -> Result<()> {
        let c = self.c;
        let bs = c.bspline()?;
        let first_idx = bs.first_u_knot_index();
        let last_idx = bs.last_u_knot_index();
        let knots = bs.knots();
        let k = |i: i32| knots[i as usize - 1];

        let mut period_jump = 0.0;
        let tol_coeff = (self.usup - self.uinf) * precision::p_confusion();
        if c.is_periodic()? {
            let period = c.period()?;
            let mut shift = ((self.uinf - k(first_idx)) / period) as i32;
            if self.uinf < k(first_idx) - tol_coeff {
                shift -= 1;
            }
            period_jump = period * shift as f64;
        }

        let mut first_used = first_idx;
        let mut last_used = last_idx;
        for idx in first_idx..=last_idx {
            let knot = k(idx) + period_jump;
            if self.uinf >= knot - tol_coeff {
                first_used = idx;
            } else {
                break;
            }
        }
        for idx in (first_idx..=last_idx).rev() {
            let knot = k(idx) + period_jump;
            if self.usup <= knot + tol_coeff {
                last_used = idx;
            } else {
                break;
            }
        }
        if first_used == last_used {
            first_used = first_idx;
            last_used = first_idx + 1;
        }

        self.sample = bs.degree() + 1;

        if self.sample == 2 {
            let mut pmin = Pnt2d::default();
            let mut tmin = 0.0;
            let mut distmin = f64::MAX;
            let mut min1;
            let mut min2 = 0.0;
            self.ensure_ext_pc()?;
            for idx in first_used..last_used {
                let mut af = k(idx) + period_jump;
                let mut al = k(idx + 1) + period_jump;
                if idx == first_used {
                    af = self.uinf;
                } else if idx == last_used - 1 {
                    al = self.usup;
                }
                let p1 = c.value(af)?;
                let p2 = c.value(al)?;
                let base1 = Vec2d::from_points(p, &p1);
                let base2 = Vec2d::from_points(p, &p2);
                let vv = Vec2d::from_points(&p2, &p1);
                let val1 = vv.dot(&base1);
                let val2 = vv.dot(&base2);
                if idx == first_used {
                    min1 = p.square_distance(&p1);
                } else {
                    min1 = min2;
                    if distmin > min1 {
                        distmin = min1;
                        tmin = af;
                        pmin = p1;
                    }
                }
                min2 = p.square_distance(&p2);
                let min_sq = min1.min(min2);
                let min_der = val1.abs().min(val2.abs());
                if !(precision::is_infinite(val1) || precision::is_infinite(val2))
                    && (val1 * val2 <= 0.0
                        || min_sq < 100.0 * precision::square_confusion()
                        || 2.0 * min_der < precision::confusion())
                {
                    self.intuinf = af;
                    self.intusup = al;
                    self.interval_perform(p)?;
                }
            }
            if !precision::is_infinite(distmin) {
                let mut to_add = true;
                for i in 0..self.point.len() {
                    if !to_add {
                        break;
                    }
                    let t = self.point[i].parameter();
                    to_add = distmin < self.sq_dist[i] && (t - tmin).abs() > self.tolu;
                }
                if to_add {
                    self.sq_dist.push(distmin);
                    self.is_min.push(true);
                    self.point.push(POnCurv2d::new(tmin, pmin));
                }
            }
        } else {
            let n = (self.sample * (last_used - first_used) + 1) as usize;
            let mut val = vec![0.0; n];
            let mut param = vec![0.0; n];
            let mut vi = 0usize;
            for idx in first_used..last_used {
                let mut af = k(idx) + period_jump;
                let mut al = k(idx + 1) + period_jump;
                if idx == first_used {
                    af = self.uinf;
                }
                if idx == last_used - 1 {
                    al = self.usup;
                }
                let step = (al - af) / self.sample as f64;
                for pi in 0..self.sample {
                    let cur = af + step * pi as f64;
                    val[vi] = c.value(cur)?.square_distance(p);
                    param[vi] = cur;
                    vi += 1;
                }
            }
            val[vi] = c.value(self.usup)?.square_distance(p);
            param[vi] = self.usup;

            self.ensure_ext_pc()?;

            for idx in 1..n - 1 {
                if val[idx] <= precision::square_confusion() {
                    self.sq_dist.push(val[idx]);
                    self.is_min.push(true);
                    self.point.push(POnCurv2d::new(param[idx], c.value(param[idx])?));
                }
                if (val[idx] >= val[idx + 1] && val[idx] >= val[idx - 1])
                    || (val[idx] <= val[idx + 1] && val[idx] <= val[idx - 1])
                {
                    self.intuinf = param[idx - 1];
                    self.intusup = param[idx + 1];
                    self.interval_perform(p)?;
                }
            }

            if self.dist1 > precision::square_confusion() && !precision::is_positive_infinite(self.dist1) {
                let (p1, v1) = c.d1(param[0])?;
                let (p2, v2) = c.d1(param[1])?;
                let base1 = Vec2d::from_points(p, &p1);
                let base2 = Vec2d::from_points(p, &p2);
                let val1 = v1.dot(&base1);
                let val2 = v2.dot(&base2);
                if !(precision::is_infinite(val1) || precision::is_infinite(val2))
                    && (val1 * val2 <= 0.0
                        || base1.dot(&base2) <= 0.0
                        || 2.0 * val1.abs() < precision::confusion())
                {
                    self.intuinf = param[0];
                    self.intusup = param[1];
                    self.interval_perform(p)?;
                }
            }

            if self.dist2 > precision::square_confusion() && !precision::is_positive_infinite(self.dist2) {
                let (p1, v1) = c.d1(param[n - 2])?;
                let (p2, v2) = c.d1(param[n - 1])?;
                let base1 = Vec2d::from_points(p, &p1);
                let base2 = Vec2d::from_points(p, &p2);
                let val1 = v1.dot(&base1);
                let val2 = v2.dot(&base2);
                if !(precision::is_infinite(val1) || precision::is_infinite(val2))
                    && (val1 * val2 <= 0.0
                        || base1.dot(&base2) <= 0.0
                        || 2.0 * val2.abs() < precision::confusion())
                {
                    self.intuinf = param[n - 2];
                    self.intusup = param[n - 1];
                    self.interval_perform(p)?;
                }
            }
        }
        self.done = true;
        Ok(())
    }

    fn perform_general(&mut self, p: &Pnt2d) -> Result<()> {
        const MAX_SAMPLE: i32 = 17;
        let c = self.c;
        let mut int_ext_done = false;
        let mut n = c.nb_intervals(Shape::C2)?;
        let inter: Vec<f64> = if n > 1 {
            c.intervals(Shape::C2)?
        } else {
            let t = defl_curv_intervals(c)?;
            n = t.len() as i32 - 1;
            t
        };
        self.sample = (self.sample / n).max(MAX_SAMPLE);
        let mut maxint = 0.0;
        for i in 0..n as usize {
            let dt = inter[i + 1] - inter[i];
            if maxint < dt {
                maxint = dt;
            }
        }
        let periodic = c.is_periodic()?;
        let mut s1;
        let mut s2 = 0.0;
        self.ensure_ext_pc()?;
        for i in 1..=n {
            self.intuinf = inter[i as usize - 1];
            self.intusup = inter[i as usize];
            self.sample = real_to_int(MAX_SAMPLE as f64 * (self.intusup - self.intuinf) / maxint).max(3);

            let mut inf_check = self.intuinf;
            let mut sup_check = self.intusup;
            if periodic {
                let period = c.period()?;
                inf_check = elclib::in_period(self.intuinf, self.uinf, self.uinf + period);
                sup_check = self.intusup + (inf_check - self.intuinf);
            }
            let not_valid = self.uinf > sup_check || self.usup < inf_check;
            if not_valid {
                continue;
            }
            if self.uinf >= inf_check {
                inf_check = self.uinf;
            }
            if self.usup <= sup_check {
                sup_check = self.usup;
            }
            if sup_check - inf_check <= self.tolu {
                continue;
            }
            if i != 1 {
                let (pp, v1) = c.d1(self.intuinf)?;
                s1 = Vec2d::from_points(p, &pp).dot(&v1);
                if s1 * s2 < 0.0 {
                    self.sq_dist.push(pp.square_distance(p));
                    self.is_min.push(s1 < 0.0);
                    self.point.push(POnCurv2d::new(self.intuinf, pp));
                }
            }
            if i != n {
                let (pp, v1) = c.d1(self.intusup)?;
                s2 = Vec2d::from_points(p, &pp).dot(&v1);
            }
            self.interval_perform(p)?;
            int_ext_done = int_ext_done || self.done;
        }
        self.done = int_ext_done;
        Ok(())
    }

    fn interval_perform(&mut self, p: &Pnt2d) -> Result<()> {
        self.ensure_ext_pc()?;
        let ext_pc = self.ext_pc.as_mut().expect("initialized");
        ext_pc.initialize(self.sample, self.intuinf, self.intusup, self.tolu, self.tolf);
        ext_pc.perform(*p)?;
        self.done = ext_pc.is_done();
        if self.done {
            let nb = ext_pc.nb_ext()?;
            let periodic = self.c.is_periodic()?;
            let period = if periodic { self.c.period()? } else { 0.0 };
            for i in 1..=nb {
                let pc = ext_pc.point(i);
                let mut u = pc.parameter();
                if periodic {
                    u = elclib::in_period(u, self.uinf, self.uinf + period);
                }
                if u >= self.uinf - self.tolu && u <= self.usup + self.tolu {
                    let (sd, im) = (ext_pc.square_distance(i), ext_pc.is_min(i));
                    let mut dup = false;
                    for pt in &self.point {
                        if (pt.parameter() - u).abs() <= self.tolu {
                            dup = true;
                            break;
                        }
                    }
                    if !dup {
                        self.sq_dist.push(sd);
                        self.is_min.push(im);
                        self.point.push(POnCurv2d::new(u, pc.value()));
                    }
                }
            }
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtPC2d::NbExt"));
        }
        Ok(self.sq_dist.len() as i32)
    }
    fn check(&self, n: i32) -> Result<usize> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtPC2d"));
        }
        Ok(n as usize - 1)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        Ok(self.sq_dist[self.check(n)?])
    }
    pub fn is_min(&self, n: i32) -> Result<bool> {
        Ok(self.is_min[self.check(n)?])
    }
    pub fn point(&self, n: i32) -> Result<POnCurv2d> {
        Ok(self.point[self.check(n)?])
    }
    /// TrimmedSquareDistances: (dist1, dist2, P1, P2).
    pub fn trimmed_square_distances(&self) -> (f64, f64, Pnt2d, Pnt2d) {
        (self.dist1, self.dist2, self.pf, self.pl)
    }
}

/// Extrema_CurveTool::DeflCurvIntervals: adaptively subdivides `c` into parameter intervals
/// whose chordal sag is within `defl` (replacement for GCPnts_TangentialDeflection).
pub fn defl_curv_intervals<C: Curve2dTool + ?Sized>(c: &C) -> Result<Vec<f64>> {
    const EPSD: f64 = 1.0e-3;
    const MAXDEFL: f64 = 1.0e3;
    const MINDEFL: f64 = 1.0e-3;
    let nbpnts = 23;
    let mut l = 0.0;
    let tf = c.first_parameter();
    let tl = c.last_parameter();
    let ap = c.value(tf)?;
    let mut prev = ap;
    for i in 2..=nbpnts {
        let t = (tf * (nbpnts - i) as f64 + (i - 1) as f64 * tl) / (nbpnts - 1) as f64;
        let ap1 = c.value(t)?;
        l += prev.distance(&ap1);
        prev = ap1;
    }
    let dldt = l / (tl - tf);
    if l <= precision::confusion() || dldt < EPSD || (tl - tf) > 10000.0 {
        return Ok(vec![tf, tl]);
    }
    let defl = (0.01 * l / (2.0 * std::f64::consts::PI)).max(MINDEFL);
    if defl > MAXDEFL {
        return Ok(vec![tf, tl]);
    }

    const MAX_DEPTH: usize = 8;
    const MAX_PTS: usize = 256;
    let mut params = vec![tf];

    #[allow(clippy::too_many_arguments)]
    fn subdiv<C: Curve2dTool + ?Sized>(
        c: &C,
        ta: f64,
        pa: Pnt2d,
        tb: f64,
        pb: Pnt2d,
        defl2: f64,
        depth: usize,
        out: &mut Vec<f64>,
    ) -> Result<()> {
        if depth >= MAX_DEPTH || out.len() >= MAX_PTS || (tb - ta).abs() <= 1e-12 {
            out.push(tb);
            return Ok(());
        }
        let tm = 0.5 * (ta + tb);
        let pm = c.value(tm)?;
        let abx = pb.x() - pa.x();
        let aby = pb.y() - pa.y();
        let ab2 = abx * abx + aby * aby;
        let split = if ab2 <= 1e-24 {
            pm.square_distance(&pa) > defl2
        } else {
            let amx = pm.x() - pa.x();
            let amy = pm.y() - pa.y();
            let cross = amx * aby - amy * abx;
            (cross * cross) / ab2 > defl2
        };
        if split {
            subdiv(c, ta, pa, tm, pm, defl2, depth + 1, out)?;
            subdiv(c, tm, pm, tb, pb, defl2, depth + 1, out)?;
        } else {
            out.push(tb);
        }
        Ok(())
    }

    let n_init = 8usize;
    let mut t0 = tf;
    let mut p0 = ap;
    let defl2 = defl * defl;
    for k in 1..=n_init {
        let t1 = if k == n_init { tl } else { tf + (tl - tf) * (k as f64 / n_init as f64) };
        let p1 = c.value(t1)?;
        subdiv(c, t0, p0, t1, p1, defl2, 0, &mut params)?;
        t0 = t1;
        p0 = p1;
    }
    Ok(params)
}
