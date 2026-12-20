//! Port of IntPatch_HInterTool.hxx/.lxx/.cxx: sampling of a surface and of domain arcs for the IntPatch
//! templates (IntStart_SearchInside / SearchOnBoundaries), projection of a 2D point on an arc
//! (Extrema_EPCOfExtPC2d), and the "already known" queries of the arcs, which never know anything.
//!
//! Private helper: `epc2d` is Extrema_GGenExtPC + Extrema_GFuncExtPC on Adaptor2d_Curve2d (Extrema_EPCOfExtPC2d,
//! Extrema_PCFOfEPCOfExtPC2d), copied from occt-classify's `ext_pc2d.rs` (itself line for line with occt-extrema's
//! 3D `ext_pc.rs`) and specialised to `Curve2dAdaptor`. Follow-up: one shared 2D instance in occt-extrema.

use crate::adaptor::hsurface_tool::{nb_u_knots, nb_v_knots};
use crate::adaptor::topol_tool::clamped_bounds;
use crate::adaptor::{HCurve2d, HVertex, Surface};
use crate::{Error, Result};
use occt_geom::{CurveType, SurfaceType};
use occt_gp::Pnt2d;

/// IntPatch_HInterTool: the bounds NbSamplePoints stores for SamplePoint.
#[derive(Clone, Copy, Debug, Default)]
pub struct HInterTool {
    uinf: f64,
    vinf: f64,
    usup: f64,
    vsup: f64,
}

pub fn singular_on_u_min(_s: &Surface) -> bool {
    false
}
pub fn singular_on_u_max(_s: &Surface) -> bool {
    false
}
pub fn singular_on_v_min(_s: &Surface) -> bool {
    false
}
pub fn singular_on_v_max(_s: &Surface) -> bool {
    false
}

/// IntPatch_HInterTool::NbSamplesU(S, u1, u2) (the range is ignored).
pub fn nb_samples_u(s: &Surface, _u1: f64, _u2: f64) -> Result<i32> {
    Ok(match s.get_type()? {
        SurfaceType::Plane => 2,
        SurfaceType::BezierSurface => 3 + s.nb_u_poles()?,
        SurfaceType::BSplineSurface => {
            let mut nbs = nb_u_knots(s)?;
            nbs *= s.u_degree()?;
            if !s.is_u_rational()? {
                nbs *= 2;
            }
            nbs.max(4)
        }
        SurfaceType::Torus => 20,
        _ => 10,
    })
}

/// IntPatch_HInterTool::NbSamplesV(S, v1, v2) (the range is ignored).
pub fn nb_samples_v(s: &Surface, _v1: f64, _v2: f64) -> Result<i32> {
    Ok(match s.get_type()? {
        SurfaceType::Plane => 2,
        SurfaceType::BezierSurface => 3 + s.nb_v_poles()?,
        SurfaceType::BSplineSurface => {
            let mut nbs = nb_v_knots(s)?;
            nbs *= s.v_degree()?;
            if !s.is_v_rational()? {
                nbs *= 2;
            }
            nbs.max(4)
        }
        SurfaceType::Cylinder
        | SurfaceType::Cone
        | SurfaceType::Sphere
        | SurfaceType::Torus
        | SurfaceType::SurfaceOfRevolution
        | SurfaceType::SurfaceOfExtrusion => 15,
        _ => 10,
    })
}

impl HInterTool {
    pub fn new() -> HInterTool {
        HInterTool::default()
    }

    /// NbSamplePoints(S): stores the clamped bounds; (1 + NbSamplesU / 2) * (1 + NbSamplesV / 2).
    pub fn nb_sample_points(&mut self, s: &Surface) -> Result<i32> {
        let (uinf, usup, vinf, vsup) = clamped_bounds(s);
        self.uinf = uinf;
        self.usup = usup;
        self.vinf = vinf;
        self.vsup = vsup;
        Ok((1 + nb_samples_u(s, uinf, usup)? / 2) * (1 + nb_samples_v(s, vinf, vsup)? / 2))
    }

    /// SamplePoint(S, Index) -> (U, V): a slightly perturbed interior grid, or 5 fixed points for small grids.
    pub fn sample_point(&self, s: &Surface, index: i32) -> Result<(f64, f64)> {
        let (uinf, usup, vinf, vsup) = (self.uinf, self.usup, self.vinf, self.vsup);
        let mut nb_int_u = 1 + nb_samples_u(s, uinf, usup)?;
        nb_int_u >>= 1;
        let mut nb_int_v = 1 + nb_samples_v(s, vinf, vsup)?;
        nb_int_v >>= 1;
        if nb_int_u * nb_int_v > 5 {
            let nv = (index - 1) / nb_int_u;
            let nu = (index - 1) - nv * nb_int_u;
            let mut du = (usup - uinf) / ((nb_int_u + 1) as f64);
            let mut dv = (vsup - vinf) / ((nb_int_v + 1) as f64);
            match (nu + nv) & 3 {
                1 => {
                    dv *= 1.001;
                    dv *= 0.999;
                }
                2 => {
                    du *= 1.001;
                    dv *= 1.001;
                }
                3 => du *= 0.999,
                _ => {}
            }
            return Ok((uinf + du * ((nu + 1) as f64), vinf + dv * ((nv + 1) as f64)));
        }
        Ok(match index {
            1 => (0.76 * uinf + 0.24 * usup, 0.74 * vinf + 0.26 * vsup),
            2 => (0.73 * uinf + 0.27 * usup, 0.24 * vinf + 0.76 * vsup),
            3 => (0.25 * uinf + 0.75 * usup, 0.76 * vinf + 0.24 * vsup),
            4 => (0.26 * uinf + 0.74 * usup, 0.25 * vinf + 0.75 * vsup),
            _ => (0.51 * uinf + 0.49 * usup, 0.49 * vinf + 0.51 * vsup),
        })
    }
}

/// HasBeenSeen: always false.
pub fn has_been_seen(_c: &HCurve2d) -> bool {
    false
}

/// NbSamplesOnArc(A): 2 for a line, 10 for a conic, the poles of a Bezier, 2 + knots x degree for a B-spline.
pub fn nb_samples_on_arc(a: &HCurve2d) -> Result<i32> {
    Ok(match a.get_type() {
        CurveType::Line => 2,
        CurveType::Circle | CurveType::Ellipse | CurveType::Hyperbola | CurveType::Parabola => 10,
        CurveType::BezierCurve => a.nb_poles()?,
        CurveType::BSplineCurve => 2 + a.nb_knots()? * a.degree()?,
        _ => 10,
    })
}

/// Bounds(C) -> (first, last)
pub fn bounds(c: &HCurve2d) -> (f64, f64) {
    (c.first_parameter(), c.last_parameter())
}

/// Project(C, P) -> Some((parameter, point)) of the nearest extremum found by Extrema_EPCOfExtPC2d with 20
/// samples, epsX 1e-8 and Tol 1e-5; None when it fails or finds none.
pub fn project(c: &HCurve2d, p: &Pnt2d) -> Result<Option<(f64, Pnt2d)>> {
    let eps_x = 1.0e-8;
    let nbu = 20;
    let tol = 1.0e-5;
    let mut ext = epc2d::GenExtPC2d::new(*p, c, nbu, eps_x, tol)?;
    ext.perform(*p)?;
    if !ext.is_done() {
        return Ok(None);
    }
    let nbext = ext.nb_ext();
    if nbext == 0 {
        return Ok(None);
    }
    let mut indexmin = 1;
    let mut dist2 = ext.square_distance(1);
    for i in 2..=nbext {
        if ext.square_distance(i) < dist2 {
            indexmin = i;
            dist2 = ext.square_distance(i);
        }
    }
    let (u, pt) = ext.point(indexmin);
    Ok(Some((u, pt)))
}

/// Tolerance(V, C): V->Resolution(C).
pub fn tolerance(v: &HVertex, _c: &HCurve2d) -> f64 {
    v.resolution()
}
/// Parameter(V, C): V->Parameter(C).
pub fn parameter(v: &HVertex, c: &HCurve2d) -> Result<f64> {
    v.parameter(c)
}
pub fn nb_points(_c: &HCurve2d) -> i32 {
    0
}
/// Value(C, Index): OutOfRange (an arc knows no points).
pub fn value(_c: &HCurve2d, _index: i32) -> Result<(occt_gp::Pnt, f64, f64)> {
    Err(Error::OutOfRange("IntPatch_HInterTool::Value"))
}
pub fn is_vertex(_c: &HCurve2d, _index: i32) -> bool {
    false
}
pub fn vertex(_c: &HCurve2d, _index: i32) -> Result<crate::adaptor::HVertexHandle> {
    Err(Error::OutOfRange("IntPatch_HInterTool::Vertex"))
}
pub fn nb_segments(_c: &HCurve2d) -> i32 {
    0
}
pub fn has_first_point(_c: &HCurve2d, _index: i32) -> Result<(bool, i32)> {
    Err(Error::OutOfRange("IntPatch_HInterTool::HasFirstPoint"))
}
pub fn has_last_point(_c: &HCurve2d, _index: i32) -> Result<(bool, i32)> {
    Err(Error::OutOfRange("IntPatch_HInterTool::HasLastPoint"))
}
pub fn is_all_solution(_c: &HCurve2d) -> bool {
    false
}

/// Extrema_EPCOfExtPC2d (Extrema_GGenExtPC + Extrema_GFuncExtPC on Adaptor2d_Curve2d). See the module header.
mod epc2d {
    use crate::{Error, Result};
    use occt_brepadaptor::Curve2dAdaptor;
    use occt_geom::CurveType;
    use occt_gp::{precision, Pnt2d, Vec2d};
    use occt_math::function::{Function, FunctionWithDerivative};
    use occt_math::function_roots::FunctionRoots;

    const TOL_FACTOR: f64 = 1.0e-12;
    const MIN_TOL: f64 = 1.0e-20;
    const MIN_STEP: f64 = 1.0e-7;
    const MAX_ORDER: i32 = 3;

    /// Extrema_PCFOfEPCOfExtPC2d.
    struct Func<'a> {
        p: Pnt2d,
        c: &'a Curve2dAdaptor,
        u: f64,
        pc: Pnt2d,
        d1f: f64,
        sq_dist: Vec<f64>,
        point: Vec<(f64, Pnt2d)>,
        tol: f64,
        max_deriv_order: i32,
        uinfium: f64,
        usupremum: f64,
        err: Option<Error>,
    }

    impl<'a> Func<'a> {
        fn new(p: Pnt2d, c: &'a Curve2dAdaptor) -> Result<Self> {
            let mut f = Func {
                p,
                c,
                u: 0.0,
                pc: Pnt2d::default(),
                d1f: 0.0,
                sq_dist: Vec::new(),
                point: Vec::new(),
                tol: MIN_TOL,
                max_deriv_order: 0,
                uinfium: 0.0,
                usupremum: 0.0,
                err: None,
            };
            f.initialize()?;
            Ok(f)
        }
        fn initialize(&mut self) -> Result<()> {
            self.point.clear();
            self.sq_dist.clear();
            self.uinfium = self.c.first_parameter();
            self.usupremum = self.c.last_parameter();
            match self.c.get_type() {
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
            let d = self.c.d1(self.u)?;
            self.pc = d.p;
            let mut d1c = d.d1;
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
                    d1c = if dir_factor < 0.0 { -vv } else { vv };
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
            let d = self.c.d2(self.u)?;
            self.pc = d.p;
            let (d1c, d2c) = (d.d1, d.d2);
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
        fn record(&mut self, r: Result<bool>) -> bool {
            match r {
                Ok(v) => v,
                Err(e) => {
                    if self.err.is_none() {
                        self.err = Some(e);
                    }
                    false
                }
            }
        }
    }

    impl Function for Func<'_> {
        fn value(&mut self, x: f64, f: &mut f64) -> bool {
            let r = self.try_value(x, f);
            self.record(r)
        }
        fn get_state_number(&mut self) -> i32 {
            self.sq_dist.push(self.pc.square_distance(&self.p));
            let (mut ff, mut dd) = (0.0, 0.0);
            let u = self.u;
            let r = self.try_values(u, &mut ff, &mut dd);
            self.record(r);
            self.point.push((self.u, self.pc));
            0
        }
    }

    impl FunctionWithDerivative for Func<'_> {
        fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
            let mut f = 0.0;
            self.values(x, &mut f, d)
        }
        fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
            let r = self.try_values(x, f, d);
            self.record(r)
        }
    }

    /// Extrema_EPCOfExtPC2d(P, C, NbU, TolU, TolF) without the final Perform (call `perform`).
    pub(super) struct GenExtPC2d<'a> {
        done: bool,
        nbsample: i32,
        umin: f64,
        usup: f64,
        tolu: f64,
        tol_f: f64,
        f: Func<'a>,
    }

    impl<'a> GenExtPC2d<'a> {
        pub fn new(p: Pnt2d, c: &'a Curve2dAdaptor, nb_u: i32, tolu: f64, tol_f: f64) -> Result<Self> {
            let mut f = Func::new(p, c)?;
            // Initialize(C, NbU, TolU, TolF) runs myF.Initialize(C) again (no observable effect).
            f.initialize()?;
            Ok(GenExtPC2d {
                done: false,
                nbsample: nb_u,
                umin: c.first_parameter(),
                usup: c.last_parameter(),
                tolu,
                tol_f,
                f,
            })
        }
        pub fn perform(&mut self, p: Pnt2d) -> Result<()> {
            self.f.p = p;
            self.f.point.clear();
            self.f.sq_dist.clear();
            self.f.uinfium = self.umin;
            self.f.usupremum = self.usup;
            self.done = false;
            let s =
                FunctionRoots::new(&mut self.f, self.umin, self.usup, self.nbsample, self.tolu, self.tol_f, self.tol_f, 0.0);
            if let Some(e) = self.f.err.take() {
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
        pub fn nb_ext(&self) -> i32 {
            self.f.sq_dist.len() as i32
        }
        pub fn square_distance(&self, n: i32) -> f64 {
            self.f.sq_dist[n as usize - 1]
        }
        pub fn point(&self, n: i32) -> (f64, Pnt2d) {
            self.f.point[n as usize - 1]
        }
    }
}
