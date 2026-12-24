//! Approx_CurveOnSurface (TKGeomBase/Approx/Approx_CurveOnSurface.cxx, .hxx): B-spline approximations of a
//! curve on a surface (the 3D curve S(C2d(t)), the 2D curve, or both), through AdvApprox; and the isoline fast
//! path (buildC3dOnIsoLine) that extracts the exact iso curve when only the 3D curve is wanted.
//!
//! Also Adaptor3d_HSurfaceTool::IsSurfG1 (Adaptor3d_HSurfaceTool.cxx), which picks the 2D tolerances on C0
//! surfaces.

use crate::adv_approx::{ApproxAFunction, Cutting, DichoCutting, EvaluatorFunction, PrefAndRec};
use crate::error::{Error, Result};
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_bspl::bsplclib;
use occt_convert::conic::ParameterisationType;
use occt_geom::geom2d::BSplineCurve2d;
use occt_geom::surface::{GeomSurface, Surface};
use occt_geom::{BSplineCurve, Curve, CurveType, GeomCurve, Shape, SurfaceType};
use occt_gp::{precision, Dir2d, Pnt, Pnt2d, Vec2d};
use std::sync::Arc;

/// Adaptor3d_HSurfaceTool::IsSurfG1(Surf, AlongU, AngTol)
pub fn is_surf_g1(surf: &SurfaceAdaptor, along_u: bool, ang_tol: f64) -> Result<bool> {
    let uf = surf.first_u_parameter();
    let ul = surf.last_u_parameter();
    let vf = surf.first_v_parameter();
    let vl = surf.last_v_parameter();
    let mut s = surf.clone();
    if s.get_type()? == SurfaceType::OffsetSurface {
        s = s.basis_surface()?;
    }
    let st = s.get_type()?;
    let mut c: Option<CurveAdaptor> = None;
    if st == SurfaceType::SurfaceOfRevolution || st == SurfaceType::SurfaceOfExtrusion {
        c = Some(s.basis_curve()?);
    }
    let mut bc: Option<BSplineCurve> = None;
    if let Some(mut cc) = c {
        if cc.get_type() == CurveType::OffsetCurve {
            let oc = match &cc {
                CurveAdaptor::Geom(g) => g.offset_curve()?.clone(),
                CurveAdaptor::Transformed(t) => t.offset_curve()?,
                _ => return Err(Error::NotImplemented("IsSurfG1: offset basis curve of this adaptor")),
            };
            let basis = oc.basis_curve().clone();
            cc = CurveAdaptor::Geom(occt_geom::GeomAdaptorCurve::new(&basis)?);
        }
        if cc.get_type() == CurveType::BSplineCurve
            && ((along_u && st == SurfaceType::SurfaceOfExtrusion) || (!along_u && st == SurfaceType::SurfaceOfRevolution))
        {
            bc = Some(cc.bspline()?);
        }
    }
    if st == SurfaceType::BSplineSurface {
        let bs = s.bspline()?;
        let iso = if along_u { bs.v_iso((vf + vl) / 2.0)? } else { bs.u_iso((uf + ul) / 2.0)? };
        bc = match iso {
            Curve::BSpline(b) => Some(b),
            _ => None,
        };
    }
    if let Some(b) = bc {
        return Ok(if along_u { b.is_g1(uf, ul, ang_tol)? } else { b.is_g1(vf, vl, ang_tol)? });
    }
    Ok(false)
}

/// Approx_CurveOnSurface_Eval (5 values: the 2D point then the 3D point), Eval3d (3) and Eval2d (2): each
/// re-trims its adaptors when the requested interval changes.
struct CosEval {
    fonct: Option<CurveOnSurface>,
    fonct2d: Option<Curve2dAdaptor>,
    start_end_sav: [f64; 2],
    dim: i32,
    calls: usize,
}

impl EvaluatorFunction for CosEval {
    fn evaluate(&mut self, dimension: i32, start_end: [f64; 2], par: f64, order: i32, result: &mut [f64]) -> Result<i32> {
        self.calls += 1;
        let mut error_code = 0;
        if dimension != self.dim {
            error_code = 1;
        }
        if start_end[0] != self.start_end_sav[0] || start_end[1] != self.start_end_sav[1] {
            if let Some(f) = &self.fonct {
                self.fonct = Some(f.trim(start_end[0], start_end[1], precision::p_confusion())?);
            }
            if let Some(f) = &self.fonct2d {
                self.fonct2d = Some(f.trim(start_end[0], start_end[1], precision::p_confusion())?);
            }
            self.start_end_sav = start_end;
        }
        match self.dim {
            5 => {
                let f = self.fonct.as_ref().expect("3d");
                let f2 = self.fonct2d.as_ref().expect("2d");
                match order {
                    0 => {
                        let p2 = f2.d0(par)?;
                        let p = f.d0(par)?;
                        result[..5].copy_from_slice(&[p2.x(), p2.y(), p.x(), p.y(), p.z()]);
                    }
                    1 => {
                        let r2 = f2.d1(par)?;
                        let r = f.d1(par)?;
                        result[..5].copy_from_slice(&[r2.d1.x(), r2.d1.y(), r.d1.x(), r.d1.y(), r.d1.z()]);
                    }
                    2 => {
                        let r2 = f2.d2(par)?;
                        let r = f.d2(par)?;
                        result[..5].copy_from_slice(&[r2.d2.x(), r2.d2.y(), r.d2.x(), r.d2.y(), r.d2.z()]);
                    }
                    _ => {
                        result[..5].fill(0.);
                        error_code = 3;
                    }
                }
            }
            3 => {
                let f = self.fonct.as_ref().expect("3d");
                match order {
                    0 => {
                        let p = f.value(par)?;
                        result[..3].copy_from_slice(&[p.x(), p.y(), p.z()]);
                    }
                    1 => {
                        let r = f.d1(par)?;
                        result[..3].copy_from_slice(&[r.d1.x(), r.d1.y(), r.d1.z()]);
                    }
                    2 => {
                        let r = f.d2(par)?;
                        result[..3].copy_from_slice(&[r.d2.x(), r.d2.y(), r.d2.z()]);
                    }
                    _ => {
                        result[..3].fill(0.);
                        error_code = 3;
                    }
                }
            }
            _ => {
                let f2 = self.fonct2d.as_ref().expect("2d");
                match order {
                    0 => {
                        let p = f2.value(par)?;
                        result[..2].copy_from_slice(&[p.x(), p.y()]);
                    }
                    1 => {
                        let r = f2.d1(par)?;
                        result[..2].copy_from_slice(&[r.d1.x(), r.d1.y()]);
                    }
                    2 => {
                        let r = f2.d2(par)?;
                        result[..2].copy_from_slice(&[r.d2.x(), r.d2.y()]);
                    }
                    _ => {
                        result[..2].fill(0.);
                        error_code = 3;
                    }
                }
            }
        }
        Ok(error_code)
    }
}

/// Not in OCCT: what the run did, for the tests.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CurveOnSurfaceTrace {
    /// The isoline fast path produced the result.
    pub iso: bool,
    /// 0 dichotomic, 1 PrefAndRec C1/C2, 2 PrefAndRec C2/C3; -1 when no approximation ran.
    pub cut_tool: i32,
    pub evaluator_calls: usize,
    pub nb_perform: i32,
}

/// Approx_CurveOnSurface
#[derive(Clone, Debug)]
pub struct ApproxCurveOnSurface {
    c2d: Curve2dAdaptor,
    surf: SurfaceAdaptor,
    first: f64,
    last: f64,
    tol: f64,
    curve2d: Option<BSplineCurve2d>,
    curve3d: Option<BSplineCurve>,
    is_done: bool,
    has_result: bool,
    error3d: f64,
    error2d_u: f64,
    error2d_v: f64,
    pub trace: CurveOnSurfaceTrace,
}

impl ApproxCurveOnSurface {
    /// Approx_CurveOnSurface(C2D, Surf, First, Last, Tol, S, MaxDegree, MaxSegments, only3d, only2d): the
    /// constructor that runs Perform.
    pub fn new(
        c2d: Curve2dAdaptor,
        surf: SurfaceAdaptor,
        first: f64,
        last: f64,
        tol: f64,
        s: Shape,
        max_degree: i32,
        max_segments: i32,
        only3d: bool,
        only2d: bool,
    ) -> Result<Self> {
        let mut a = Self::init(c2d, surf, first, last, tol);
        a.perform(max_segments, max_degree, s, only3d, only2d)?;
        Ok(a)
    }

    /// Approx_CurveOnSurface(C2D, Surf, First, Last, Tol): no computation until Perform.
    pub fn init(c2d: Curve2dAdaptor, surf: SurfaceAdaptor, first: f64, last: f64, tol: f64) -> Self {
        ApproxCurveOnSurface {
            c2d,
            surf,
            first,
            last,
            tol,
            curve2d: None,
            curve3d: None,
            is_done: false,
            has_result: false,
            error3d: 0.,
            error2d_u: 0.,
            error2d_v: 0.,
            trace: CurveOnSurfaceTrace::default(),
        }
    }

    pub fn is_done(&self) -> bool {
        self.is_done
    }
    pub fn has_result(&self) -> bool {
        self.has_result
    }
    pub fn curve3d(&self) -> Option<&BSplineCurve> {
        self.curve3d.as_ref()
    }
    pub fn curve2d(&self) -> Option<&BSplineCurve2d> {
        self.curve2d.as_ref()
    }
    pub fn max_error_3d(&self) -> f64 {
        self.error3d
    }
    pub fn max_error_2d_u(&self) -> f64 {
        self.error2d_u
    }
    pub fn max_error_2d_v(&self) -> f64 {
        self.error2d_v
    }

    /// Perform(MaxSegments, MaxDegree, Continuity, Only3d, Only2d)
    pub fn perform(&mut self, max_segments: i32, max_degree: i32, continuity: Shape, only3d: bool, only2d: bool) -> Result<()> {
        self.is_done = false;
        self.has_result = false;
        self.error2d_u = 0.;
        self.error2d_v = 0.;
        self.error3d = 0.;
        self.trace = CurveOnSurfaceTrace { cut_tool: -1, ..Default::default() };
        if only3d && only2d {
            return Err(Error::Construction("Approx_CurveOnSurface::Perform"));
        }
        let mut cont = continuity;
        if cont == Shape::G1 {
            cont = Shape::C1;
        } else if cont == Shape::G2 || cont > Shape::C2 {
            cont = Shape::C2;
        }
        let trimmed = self.c2d.trim(self.first, self.last, precision::p_confusion())?;
        if only3d {
            if let Some((is_u, param, fwd)) = is_iso_line(&trimmed)? {
                let built = build_c3d_on_iso_line(&trimmed, &self.surf, self.first, self.last, self.tol, is_u, param, fwd)?;
                // OCCT keeps the iso curve and its error even when it is rejected.
                let ok = match built {
                    Some((c, e)) => {
                        self.curve3d = Some(c);
                        self.error3d = e;
                        e <= self.tol
                    }
                    None => false,
                };
                if ok {
                    self.is_done = true;
                    self.has_result = true;
                    self.trace.iso = true;
                    return Ok(());
                }
            }
        }
        let hcons = CurveOnSurface::new(trimmed.clone(), self.surf.clone())?;
        let (mut num1dss, mut num3dss) = (0, 0);
        let mut one_d_tol = Vec::new();
        let mut three_d_tol = Vec::new();
        let (dim, fonct, fonct2d) = if only3d {
            (3, Some(hcons.clone()), None)
        } else if only2d {
            (2, None, Some(trimmed.clone()))
        } else {
            (5, Some(hcons.clone()), Some(trimmed.clone()))
        };
        let mut ev = CosEval { fonct, fonct2d, start_end_sav: [self.first, self.last], dim, calls: 0 };
        if !only3d {
            num1dss = 2;
            let mut tol_u = self.surf.u_resolution(self.tol)? / 2.;
            let mut tol_v = self.surf.v_resolution(self.tol)? / 2.;
            if self.surf.u_continuity()? == Shape::C0 {
                if !is_surf_g1(&self.surf, true, precision::angular())? {
                    tol_u = cmin(1.0e-3, 1.0e3 * tol_u);
                }
                if !is_surf_g1(&self.surf, true, precision::confusion())? {
                    tol_u = cmin(1.0e-3, 1.0e2 * tol_u);
                }
            }
            if self.surf.v_continuity()? == Shape::C0 {
                if !is_surf_g1(&self.surf, false, precision::angular())? {
                    tol_v = cmin(1.0e-3, 1.0e3 * tol_v);
                }
                if !is_surf_g1(&self.surf, false, precision::confusion())? {
                    tol_v = cmin(1.0e-3, 1.0e2 * tol_v);
                }
            }
            one_d_tol = vec![tol_u, tol_v];
        }
        if !only2d {
            num3dss = 1;
            three_d_tol = vec![self.tol / 2.];
        }
        let cut_tool: Box<dyn Cutting> = if cont <= self.c2d.continuity()? && cont <= self.surf.u_continuity()? && cont <= self.surf.v_continuity()? {
            self.trace.cut_tool = 0;
            Box::new(DichoCutting)
        } else if cont == Shape::C1 {
            self.trace.cut_tool = 1;
            let c1 = hcons.intervals(Shape::C1)?;
            let c2 = hcons.intervals(Shape::C2)?;
            Box::new(PrefAndRec::new(&c1, &c2, 5.)?)
        } else {
            self.trace.cut_tool = 2;
            let c2 = hcons.intervals(Shape::C2)?;
            let c3 = hcons.intervals(Shape::C3)?;
            Box::new(PrefAndRec::new(&c2, &c3, 5.)?)
        };
        let approx = ApproxAFunction::with_cutting(
            num1dss,
            0,
            num3dss,
            &one_d_tol,
            &[],
            &three_d_tol,
            self.first,
            self.last,
            cont,
            max_degree,
            max_segments,
            &mut ev,
            cut_tool.as_ref(),
        )?;
        self.trace.evaluator_calls = ev.calls;
        self.trace.nb_perform = approx.trace.nb_perform;
        self.is_done = approx.is_done();
        self.has_result = approx.has_result();
        if self.has_result {
            let knots = approx.knots().to_vec();
            let mults = approx.multiplicities().to_vec();
            let degree = approx.degree();
            if !only2d {
                let poles = approx.poles(1);
                self.curve3d = Some(BSplineCurve::new(poles, knots.clone(), mults.clone(), degree, false)?);
                self.error3d = approx.max_error(3, 1)?;
            }
            if !only3d {
                let pu = approx.poles1d(1);
                let pv = approx.poles1d(2);
                let poles2d: Vec<Pnt2d> = pu.iter().zip(pv.iter()).map(|(&u, &v)| Pnt2d::new(u, v)).collect();
                self.curve2d = Some(BSplineCurve2d::new(poles2d, knots, mults, degree, false)?);
                self.error2d_u = approx.max_error(1, 1)?;
                self.error2d_v = approx.max_error(1, 2)?;
            }
        }
        Ok(())
    }
}

/// std::min(a, b): b < a ? b : a.
#[inline]
fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}
/// std::max(a, b): a < b ? b : a.
#[inline]
fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// isIsoLine (Approx_CurveOnSurface and GeomLib, identical): a line (or a degree-1 two-pole Bezier / B-spline) parallel to an axis of the UV plane.
/// Some((isU, Param, isForward)).
pub fn is_iso_line(c2d: &Curve2dAdaptor) -> Result<Option<(bool, f64, bool)>> {
    let (loc, dir): (Pnt2d, Dir2d);
    match c2d.get_type() {
        CurveType::Line => {
            let l = c2d.line()?;
            loc = *l.location();
            dir = *l.direction();
        }
        CurveType::BSplineCurve => {
            let b = c2d.bspline()?;
            if b.degree() != 1 || b.nb_poles() != 2 {
                return Ok(None);
            }
            loc = b.pole(1)?;
            let v = Vec2d::from_points(&b.pole(1)?, &b.pole(2)?);
            if v.square_magnitude() < precision::confusion() {
                return Ok(None);
            }
            dir = Dir2d::from_vec(&v)?;
        }
        CurveType::BezierCurve => {
            let b = c2d.bezier()?;
            if b.degree() != 1 || b.nb_poles() != 2 {
                return Ok(None);
            }
            loc = b.pole(1)?;
            let v = Vec2d::from_points(&b.pole(1)?, &b.pole(2)?);
            if v.square_magnitude() < precision::confusion() {
                return Ok(None);
            }
            dir = Dir2d::from_vec(&v)?;
        }
        _ => return Ok(None),
    }
    let dx = occt_gp::gp2d::DX2D;
    let dy = occt_gp::gp2d::DY2D;
    if dir.is_parallel(&dx, precision::angular()) {
        return Ok(Some((false, loc.y(), dir.dot(&dx) > 0.0)));
    } else if dir.is_parallel(&dy, precision::angular()) {
        return Ok(Some((true, loc.x(), dir.dot(&dy) > 0.0)));
    }
    Ok(None)
}

/// buildC3dOnIsoLine (Approx_CurveOnSurface and GeomLib): the exact iso curve as a B-spline reparametrised onto
/// the pcurve's range, with its deviation sampled at 24 points of [first, last]; None on the early refusals.
/// The callers accept it when the deviation is within the tolerance.
#[allow(clippy::too_many_arguments)]
pub fn build_c3d_on_iso_line(
c2d: &Curve2dAdaptor,
surface: &SurfaceAdaptor,
first: f64,
last: f64,
tol: f64,
is_u: bool,
param: f64,
is_forward: bool,
) -> Result<Option<(BSplineCurve, f64)>> {
    let gs = match surface {
        SurfaceAdaptor::Geom(g) => g,
        _ => return Ok(None),
    };
    if surface.get_type()? == SurfaceType::Sphere {
        return Ok(None);
    }
    let mut surf: Arc<Surface> = match gs.surface() {
        Some(s) => s.clone(),
        None => return Ok(None),
    };
    let f2d = c2d.value(c2d.first_parameter())?;
    let l2d = c2d.value(c2d.last_parameter())?;
    let mut is_to_trim = true;
    let (u1, u2, v1, v2) = surf.bounds();
    let c3d: Curve;
    if is_u {
        let mut av1 = cmin(f2d.y(), l2d.y());
        let mut av2 = cmax(f2d.y(), l2d.y());
        if av2 < v1 - tol || av1 > v2 + tol {
            return Ok(None);
        } else if precision::is_infinite(v1) || precision::is_infinite(v2) {
            if (av2 - av1).abs() < precision::p_confusion() {
                return Ok(None);
            }
            surf = Arc::new(Surface::RectangularTrimmed(occt_geom::RectangularTrimmedSurface::new(surf, u1, u2, av1, av2, true, true)?));
            is_to_trim = false;
        } else {
            av1 = cmax(av1, v1);
            av2 = cmin(av2, v2);
            if (av2 - av1).abs() < precision::p_confusion() {
                return Ok(None);
            }
        }
        let iso = crate::offset_iso::u_iso(&surf, param)?;
        c3d = if is_to_trim { Curve::Trimmed(occt_geom::TrimmedCurve::new(Arc::new(iso), av1, av2, true, true)?) } else { iso };
    } else {
        let mut au1 = cmin(f2d.x(), l2d.x());
        let mut au2 = cmax(f2d.x(), l2d.x());
        if au2 < u1 - tol || au1 > u2 + tol {
            return Ok(None);
        } else if precision::is_infinite(u1) || precision::is_infinite(u2) {
            if (au2 - au1).abs() < precision::p_confusion() {
                return Ok(None);
            }
            surf = Arc::new(Surface::RectangularTrimmed(occt_geom::RectangularTrimmedSurface::new(surf, au1, au2, v1, v2, true, true)?));
            is_to_trim = false;
        } else {
            au1 = cmax(au1, u1);
            au2 = cmin(au2, u2);
            if (au2 - au1).abs() < precision::p_confusion() {
                return Ok(None);
            }
        }
        let iso = crate::offset_iso::v_iso(&surf, param)?;
        c3d = if is_to_trim { Curve::Trimmed(occt_geom::TrimmedCurve::new(Arc::new(iso), au1, au2, true, true)?) } else { iso };
    }
    let mut bs = occt_convert::geom_convert::curve_to_bspline_curve(&c3d, ParameterisationType::QuasiAngular)?;
    if !is_forward {
        bs.reverse();
    }
    let mut knots = bs.knots().to_vec();
    bsplclib::reparametrize(c2d.first_parameter(), c2d.last_parameter(), &mut knots);
    bs.set_knots(&knots)?;
    let mut err = 0.0f64;
    let (par_f, par_l) = (first, last);
    let nb_pnt = 23;
    for idx in 0..=nb_pnt {
        let par = par_f + ((par_l - par_f) * idx as f64) / nb_pnt as f64;
        let p2 = c2d.value(par)?;
        let pc3d: Pnt = bs.d0(par)?;
        let pc2d = surface.d0(p2.x(), p2.y())?;
        let d = pc3d.square_distance(&pc2d);
        err = cmax(d, err);
    }
    Ok(Some((bs, err.sqrt())))
}
