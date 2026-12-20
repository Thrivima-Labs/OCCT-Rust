//! ProjLib_CompProjectedCurve / ProjLib_HCompProjectedCurve (ModelingData/TKGeomBase/ProjLib/
//! ProjLib_CompProjectedCurve.cxx) and the Approx_CurveOnSurface runs used by `ProjLib_ProjectedCurve`
//! and `GeomProjLib::Project`.

use std::sync::Arc;

use occt_approx2::adv_approx::{ApproxAFunction, EvaluatorFunction, PrefAndRec};
use occt_approx2::geomlib::tools::fuse_intervals;
use occt_brepadaptor::{CurveAdaptor, CurveOnSurface, Line2dAdaptor, SurfaceAdaptor};
use occt_extrema2::curve::AdCurve;
use occt_extrema2::ext_cs::ExtCS;
use occt_extrema2::ext_ps::ExtPS;
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, HCurve2d, Line2d, TrimmedCurve2d};
use occt_geom::{
    BSplineCurve, Curve, CurveD1, CurveD2, HCurve, Shape, SurfD2, SurfD3, SurfaceType,
};
use occt_gp::{elclib, precision, Ax2d, Dir2d, Lin, Mat2d, Pnt, Pnt2d, Vec2d, Vec3, XY};

use crate::app_cont::{cmax, cmin};
use crate::prj_resolve::PrjResolve;
use crate::{Error, Result};

const FUNC_TOL: f64 = 1.0e-10;

/// The parameter on the basis curve of a surface of revolution of a point on its axis (Extrema_ExtPC, else
/// ElCLib::Parameter on the axis).
pub(crate) fn singular_parameter(s: &SurfaceAdaptor, p: &Pnt, l: &Lin, tol: f64) -> Result<f64> {
    let basis = s.basis_curve()?;
    let ad = AdCurve::new(basis)?;
    let ext = occt_extrema::ext_pc::ExtPC::new(p, &ad, tol)?;
    if ext.is_done() {
        let mut min_dist = f64::MAX;
        let mut v_sing = 0.0;
        for idx in 1..=ext.nb_ext()? {
            if ext.is_min(idx)? && ext.square_distance(idx)? < min_dist {
                min_dist = ext.square_distance(idx)?;
                v_sing = ext.point(idx)?.parameter();
            }
        }
        Ok(v_sing)
    } else {
        Ok(elclib::line_parameter(l.position(), p))
    }
}

/// projectionDerivative (ProjLib_CompProjectedCurve.cxx:148)
fn projection_derivative(
    curve_d1: &Vec3,
    su: &Vec3,
    sv: &Vec3,
    suu: &Vec3,
    svv: &Vec3,
    suv: &Vec3,
    offset: &Vec3,
) -> Option<(f64, Vec2d)> {
    let normal = su.crossed(sv);
    let auu = offset.dot(suu);
    let avv = offset.dot(svv);
    let auv = offset.dot(suv);
    let det = normal.square_magnitude()
        + su.square_magnitude() * avv
        + sv.square_magnitude() * auu
        - 2.0 * su.dot(sv) * auv
        + auu * avv
        - auv * auv;
    if det.abs() < precision::REAL_SMALL {
        return None;
    }
    let curve_u = curve_d1.dot(su);
    let curve_v = curve_d1.dot(sv);
    let adu = curve_d1.crossed(sv).dot(&normal) + avv * curve_u - auv * curve_v;
    let adv = su.crossed(curve_d1).dot(&normal) + auu * curve_v - auv * curve_u;
    Some((det, Vec2d::new(adu / det, adv / det)))
}

/// projectionSecondDerivative (ProjLib_CompProjectedCurve.cxx:180)
fn projection_second_derivative(surf: &SurfD3, curv: &CurveD2) -> Option<(Vec2d, Vec2d)> {
    let offset = Vec3::from_points(&curv.p, &surf.p);
    let (det, d1) = projection_derivative(&curv.d1, &surf.d1u, &surf.d1v, &surf.d2u, &surf.d2v, &surf.d2uv, &offset)?;

    let adu = XY::new(surf.d1u.dot(&surf.d1u) + offset.dot(&surf.d2u), surf.d1u.dot(&surf.d1v) + offset.dot(&surf.d2uv));
    let adv = XY::new(surf.d1v.dot(&surf.d1u) + offset.dot(&surf.d2uv), surf.d1v.dot(&surf.d1v) + offset.dot(&surf.d2v));
    let inv = Mat2d::from_cols(
        XY::new(adv.y() / det, -adu.y() / det),
        XY::new(-adv.x() / det, adu.x() / det),
    );

    let curve_term = Vec2d::new((-curv.d2).dot(&surf.d1u), (-curv.d2).dot(&surf.d1v));
    let mixed_u = Vec2d::new((-curv.d1).dot(&surf.d2u), (-curv.d1).dot(&surf.d2uv));
    let mixed_v = Vec2d::new((-curv.d1).dot(&surf.d2uv), (-curv.d1).dot(&surf.d2v));
    let mixed_term = Vec2d::new(mixed_u.dot(&d1), mixed_v.dot(&d1)) * 2.0;

    let auuv = (surf.d1u * 2.0).dot(&surf.d2uv) + surf.d1v.dot(&surf.d2u) + offset.dot(&surf.d3uuv);
    let auvv = surf.d2v.dot(&surf.d1u) + (surf.d1v * 2.0).dot(&surf.d2uv) + offset.dot(&surf.d3uvv);
    let row_uu = Vec2d::new((surf.d1u * 3.0).dot(&surf.d2u) + offset.dot(&surf.d3u), auuv);
    let row_uv = Vec2d::new(auuv, auvv);
    let row_vv = Vec2d::new(auvv, (surf.d1v * 3.0).dot(&surf.d2v) + offset.dot(&surf.d3v));
    let surf_term = Vec2d::new(
        d1.dot(&Vec2d::new(row_uu.dot(&d1), row_uv.dot(&d1))),
        d1.dot(&Vec2d::new(row_uv.dot(&d1), row_vv.dot(&d1))),
    );
    let sum = curve_term + mixed_term + surf_term;
    let r1 = Vec2d::from_xy(inv.row(1).ok()?);
    let r2 = Vec2d::from_xy(inv.row(2).ok()?);
    let d2 = -Vec2d::new(r1.dot(&sum), r2.dot(&sum));
    Some((d1, d2))
}

fn eval_d1(t: f64, u: f64, v: f64, curve: &CurveAdaptor, surface: &SurfaceAdaptor) -> Result<Vec2d> {
    let sd: SurfD2 = surface.d2(u, v)?;
    let cd: CurveD1 = curve.d1(t)?;
    let offset = Vec3::from_points(&cd.p, &sd.p);
    let (_, d1) = projection_derivative(&cd.d1, &sd.d1u, &sd.d1v, &sd.d2u, &sd.d2v, &sd.d2uv, &offset)
        .ok_or(Error::Construction("ProjLib_CompProjectedCurve: degenerate projection derivative"))?;
    Ok(d1)
}

fn eval_d2(t: f64, u: f64, v: f64, curve: &CurveAdaptor, surface: &SurfaceAdaptor) -> Result<(Vec2d, Vec2d)> {
    let sd = surface.d3(u, v)?;
    let cd = curve.d2(t)?;
    projection_second_derivative(&sd, &cd)
        .ok_or(Error::Construction("ProjLib_CompProjectedCurve: degenerate projection second derivative"))
}

fn eval_d2_curv_on_surf(t: f64, u: f64, v: f64, curve: &CurveAdaptor, surface: &SurfaceAdaptor) -> Result<(Vec3, Vec3)> {
    let sd = surface.d3(u, v)?;
    let cd = curve.d2(t)?;
    let (v12d, v22d) = projection_second_derivative(&sd, &cd)
        .ok_or(Error::Construction("ProjLib_CompProjectedCurve: degenerate projection second derivative"))?;
    let v1 = sd.d1u * v12d.x() + sd.d1v * v12d.y();
    let v2 = (sd.d2u * v12d.x()) * v12d.x()
        + sd.d1u * v22d.x()
        + ((sd.d2uv * 2.0) * v12d.x()) * v12d.y()
        + (sd.d2v * v12d.y()) * v12d.y()
        + sd.d1v * v22d.y();
    Ok((v1, v2))
}

fn exact_bound(
    sol: &mut Pnt,
    not_sol: f64,
    tol: f64,
    tol_u: f64,
    tol_v: f64,
    curve: &CurveAdaptor,
    surface: &SurfaceAdaptor,
) -> Result<bool> {
    let (u0, v0) = (sol.y(), sol.z());
    let (first_u, last_u) = (surface.first_u_parameter(), surface.last_u_parameter());
    let (first_v, last_v) = (surface.first_v_parameter(), surface.last_v_parameter());
    let d2d = eval_d1(sol.x(), u0, v0, curve, surface)?;
    let (ru1, ru2, rv1, rv2) = if d2d.x().abs() < precision::REAL_SMALL {
        (precision::infinite(), precision::infinite(), v0 - first_v, last_v - v0)
    } else if d2d.y().abs() < precision::REAL_SMALL {
        (u0 - first_u, last_u - u0, precision::infinite(), precision::infinite())
    } else {
        let p0 = Pnt2d::new(u0, v0);
        (
            p0.distance(&Pnt2d::new(first_u, v0 + (first_u - u0) * d2d.y() / d2d.x())),
            p0.distance(&Pnt2d::new(last_u, v0 + (last_u - u0) * d2d.y() / d2d.x())),
            p0.distance(&Pnt2d::new(u0 + (first_v - v0) * d2d.x() / d2d.y(), first_v)),
            p0.distance(&Pnt2d::new(u0 + (last_v - v0) * d2d.x() / d2d.y(), last_v)),
        )
    };
    let mut seq = [
        (first_u, ru1, 2i32),
        (last_u, ru2, 2i32),
        (first_v, rv1, 3i32),
        (last_v, rv2, 3i32),
    ];
    for i in 0..3 {
        for j in 0..(3 - i) {
            if seq[j].1 < seq[j + 1].1 {
                seq.swap(j, j + 1);
            }
        }
    }
    let t = sol.x();
    let t1 = cmin(sol.x(), not_sol);
    let t2 = cmax(sol.x(), not_sol);
    let mut list = seq.to_vec();
    while let Some((val, _, fix)) = list.pop() {
        let mut prj = PrjResolve::new(curve, surface, fix)?;
        if fix == 2 {
            prj.perform(t, val, v0, Pnt2d::new(tol, tol_v), Pnt2d::new(t1, first_v), Pnt2d::new(t2, last_v), FUNC_TOL, false)?;
            if !prj.is_done() {
                continue;
            }
            let p_on_s = prj.solution()?;
            *sol = Pnt::new(p_on_s.x(), val, p_on_s.y());
            return Ok(true);
        } else {
            prj.perform(t, u0, val, Pnt2d::new(tol, tol_u), Pnt2d::new(t1, first_u), Pnt2d::new(t2, last_u), FUNC_TOL, false)?;
            if !prj.is_done() {
                continue;
            }
            let p_on_s = prj.solution()?;
            *sol = Pnt::new(p_on_s.x(), p_on_s.y(), val);
            return Ok(true);
        }
    }
    Ok(false)
}

fn dich_exact_bound(
    sol: &mut Pnt,
    not_sol: f64,
    tol: f64,
    tol_u: f64,
    tol_v: f64,
    curve: &CurveAdaptor,
    surface: &SurfaceAdaptor,
) -> Result<()> {
    let (mut u0, mut v0) = (sol.y(), sol.z());
    let mut prj = PrjResolve::new(curve, surface, 1)?;
    let inf = Pnt2d::new(surface.first_u_parameter(), surface.first_v_parameter());
    let sup = Pnt2d::new(surface.last_u_parameter(), surface.last_v_parameter());
    let tol2d = Pnt2d::new(tol_u, tol_v);
    let mut a_not_sol = not_sol;
    while (sol.x() - a_not_sol).abs() > tol {
        let t = (sol.x() + a_not_sol) / 2.0;
        prj.perform(t, u0, v0, tol2d, inf, sup, FUNC_TOL, true)?;
        if prj.is_done() {
            let p = prj.solution()?;
            *sol = Pnt::new(t, p.x(), p.y());
            u0 = sol.y();
            v0 = sol.z();
        } else {
            a_not_sol = t;
        }
    }
    Ok(())
}

fn initial_point(
    point: &Pnt,
    t: f64,
    c: &CurveAdaptor,
    s: &SurfaceAdaptor,
    tol_u: f64,
    tol_v: f64,
    max_dist: f64,
) -> Result<Option<(f64, f64)>> {
    let mut prj = PrjResolve::new(c, s, 1)?;
    let inf = Pnt2d::new(s.first_u_parameter(), s.first_v_parameter());
    let sup = Pnt2d::new(s.last_u_parameter(), s.last_v_parameter());
    let ext = ExtPS::with_bounds(point, s, inf.x(), sup.x(), inf.y(), sup.y(), tol_u, tol_v, ExtFlag::Min, ExtAlgo::Grad)?;
    let max_d2 = if max_dist > 0.0 { max_dist * max_dist } else { -1.0 };
    let mut argmin = 0i32;
    let mut min_d2 = 0.0;
    if ext.is_done() && ext.nb_ext()? > 0 {
        for i in 1..=ext.nb_ext()? {
            let d2 = ext.square_distance(i)?;
            if max_d2 > 0.0 && max_d2 < d2 {
                continue;
            }
            let (pu, pv) = ext.point(i)?.parameter();
            prj.perform(t, pu, pv, Pnt2d::new(tol_u, tol_v), inf, sup, FUNC_TOL, true)?;
            if prj.is_done() && (argmin == 0 || d2 < min_d2) {
                argmin = i;
                min_d2 = d2;
            }
        }
    }
    if argmin == 0 {
        Ok(None)
    } else {
        Ok(Some(ext.point(argmin)?.parameter()))
    }
}

/// ProjLib_CompProjectedCurve.
#[derive(Clone, Debug)]
pub struct CompProjectedCurve {
    surface: SurfaceAdaptor,
    curve: CurveAdaptor,
    nb_curves: i32,
    sequence: Vec<Vec<Pnt>>,
    u_iso: Vec<bool>,
    v_iso: Vec<bool>,
    sngl_pnts: Vec<bool>,
    max_distance: Vec<f64>,
    tol3d: f64,
    continuity: Shape,
    max_degree: i32,
    max_seg: i32,
    proj2d: bool,
    proj3d: bool,
    max_dist: f64,
    tol_u: f64,
    tol_v: f64,
    result_is_point: Vec<bool>,
    result_2d_u_err: Vec<f64>,
    result_2d_v_err: Vec<f64>,
    result_3d_err: Vec<f64>,
    result_3d_point: Vec<Pnt>,
    result_2d_point: Vec<Pnt2d>,
    result_3d_curve: Vec<Option<HCurve>>,
    result_2d_curve: Vec<Option<HCurve2d>>,
}

impl CompProjectedCurve {
    /// ProjLib_CompProjectedCurve(S, C, TolU, TolV)
    pub fn with_tols(s: &SurfaceAdaptor, c: &CurveAdaptor, tol_u: f64, tol_v: f64) -> Result<Self> {
        Self::new(s, c, tol_u, tol_v, -1.0)
    }

    /// ProjLib_CompProjectedCurve(S, C, TolU, TolV, MaxDist)
    pub fn new(s: &SurfaceAdaptor, c: &CurveAdaptor, tol_u: f64, tol_v: f64, max_dist: f64) -> Result<Self> {
        let mut p = Self {
            surface: s.clone(),
            curve: c.clone(),
            nb_curves: 0,
            sequence: Vec::new(),
            u_iso: Vec::new(),
            v_iso: Vec::new(),
            sngl_pnts: Vec::new(),
            max_distance: Vec::new(),
            tol3d: 1.0e-6,
            continuity: Shape::C2,
            max_degree: 14,
            max_seg: 16,
            proj2d: true,
            proj3d: false,
            max_dist,
            tol_u,
            tol_v,
            result_is_point: Vec::new(),
            result_2d_u_err: Vec::new(),
            result_2d_v_err: Vec::new(),
            result_3d_err: Vec::new(),
            result_3d_point: Vec::new(),
            result_2d_point: Vec::new(),
            result_3d_curve: Vec::new(),
            result_2d_curve: Vec::new(),
        };
        p.init()?;
        Ok(p)
    }

    /// ProjLib_CompProjectedCurve(Tol3d, S, C, MaxDist = -1)
    pub fn with_tol3d(tol3d: f64, s: &SurfaceAdaptor, c: &CurveAdaptor, max_dist: f64) -> Result<Self> {
        let tol_u = cmax(precision::p_confusion(), s.u_resolution(tol3d)?);
        let tol_v = cmax(precision::p_confusion(), s.v_resolution(tol3d)?);
        let mut p = Self::new(s, c, tol_u, tol_v, max_dist)?;
        p.tol3d = tol3d;
        Ok(p)
    }

    pub fn set_tol3d(&mut self, tol3d: f64) {
        self.tol3d = tol3d;
    }
    pub fn set_continuity(&mut self, c: Shape) {
        self.continuity = c;
    }
    pub fn set_max_degree(&mut self, d: i32) {
        if d >= 1 {
            self.max_degree = d;
        }
    }
    pub fn set_max_seg(&mut self, n: i32) {
        if n >= 1 {
            self.max_seg = n;
        }
    }
    pub fn set_proj2d(&mut self, b: bool) {
        self.proj2d = b;
    }
    pub fn set_proj3d(&mut self, b: bool) {
        self.proj3d = b;
    }
    pub fn load_surface(&mut self, s: &SurfaceAdaptor) {
        self.surface = s.clone();
    }
    pub fn load_curve(&mut self, c: &CurveAdaptor) {
        self.curve = c.clone();
    }
    pub fn get_surface(&self) -> &SurfaceAdaptor {
        &self.surface
    }
    pub fn get_curve(&self) -> &CurveAdaptor {
        &self.curve
    }
    pub fn get_tolerance(&self) -> (f64, f64) {
        (self.tol_u, self.tol_v)
    }
    pub fn nb_curves(&self) -> i32 {
        self.nb_curves
    }
    pub fn first_parameter(&self) -> f64 {
        self.curve.first_parameter()
    }
    pub fn last_parameter(&self) -> f64 {
        self.curve.last_parameter()
    }

    pub fn bounds(&self, index: i32) -> Result<(f64, f64)> {
        if index < 1 || index > self.nb_curves {
            return Err(Error::NoSuchObject("ProjLib_CompProjectedCurve::Bounds"));
        }
        let s = &self.sequence[(index - 1) as usize];
        Ok((s[0].x(), s[s.len() - 1].x()))
    }

    pub fn is_single_pnt(&self, index: i32) -> Result<(bool, Pnt2d)> {
        if index < 1 || index > self.nb_curves {
            return Err(Error::NoSuchObject("ProjLib_CompProjectedCurve::IsSinglePnt"));
        }
        let p = &self.sequence[(index - 1) as usize][0];
        Ok((self.sngl_pnts[(index - 1) as usize], Pnt2d::new(p.y(), p.z())))
    }

    pub fn is_u_iso(&self, index: i32) -> Result<(bool, f64)> {
        if index < 1 || index > self.nb_curves {
            return Err(Error::NoSuchObject("ProjLib_CompProjectedCurve::IsUIso"));
        }
        Ok((self.u_iso[(index - 1) as usize], self.sequence[(index - 1) as usize][0].y()))
    }

    pub fn is_v_iso(&self, index: i32) -> Result<(bool, f64)> {
        if index < 1 || index > self.nb_curves {
            return Err(Error::NoSuchObject("ProjLib_CompProjectedCurve::IsVIso"));
        }
        Ok((self.v_iso[(index - 1) as usize], self.sequence[(index - 1) as usize][0].z()))
    }

    pub fn max_distance(&self, index: i32) -> Result<f64> {
        if index < 1 || index > self.nb_curves {
            return Err(Error::NoSuchObject("ProjLib_CompProjectedCurve::MaxDistance"));
        }
        Ok(self.max_distance[(index - 1) as usize])
    }

    pub fn result_is_point(&self, index: i32) -> bool {
        self.result_is_point[(index - 1) as usize]
    }
    pub fn get_result_2d_u_approx_error(&self, index: i32) -> f64 {
        self.result_2d_u_err[(index - 1) as usize]
    }
    pub fn get_result_2d_v_approx_error(&self, index: i32) -> f64 {
        self.result_2d_v_err[(index - 1) as usize]
    }
    pub fn get_result_3d_approx_error(&self, index: i32) -> f64 {
        self.result_3d_err[(index - 1) as usize]
    }
    pub fn get_result_2d_c(&self, index: i32) -> Option<&HCurve2d> {
        self.result_2d_curve[(index - 1) as usize].as_ref()
    }
    pub fn get_result_3d_c(&self, index: i32) -> Option<&HCurve> {
        self.result_3d_curve[(index - 1) as usize].as_ref()
    }
    pub fn get_result_2d_p(&self, index: i32) -> Result<Pnt2d> {
        if !self.result_is_point[(index - 1) as usize] {
            return Err(Error::Failure("ProjLib_CompProjectedCurve: result is not a point 2d"));
        }
        Ok(self.result_2d_point[(index - 1) as usize])
    }
    pub fn get_result_3d_p(&self, index: i32) -> Result<Pnt> {
        if !self.result_is_point[(index - 1) as usize] {
            return Err(Error::Failure("ProjLib_CompProjectedCurve: result is not a point 3d"));
        }
        Ok(self.result_3d_point[(index - 1) as usize])
    }

    pub fn get_sequence(&self) -> &[Vec<Pnt>] {
        &self.sequence
    }

    fn update_triple_by_trap_criteria(&self, pt: &mut Pnt) -> Result<()> {
        let mut possible = false;
        let stype = self.surface.get_type()?;
        if stype == SurfaceType::SurfaceOfRevolution {
            let vres = self.surface.v_resolution(precision::confusion())?;
            let max_tol = cmax(precision::p_confusion(), vres);
            if (pt.z() - self.surface.first_v_parameter()).abs() < max_tol
                || (pt.z() - self.surface.last_v_parameter()).abs() < max_tol
            {
                possible = true;
            }
        }
        if stype == SurfaceType::Sphere
            && ((pt.z() - self.surface.first_v_parameter()).abs() < precision::p_confusion()
                || (pt.z() - self.surface.last_v_parameter()).abs() < precision::p_confusion()
                || (pt.y() - self.surface.first_u_parameter()).abs() < precision::p_confusion()
                || (pt.y() - self.surface.last_u_parameter()).abs() < precision::p_confusion())
        {
            possible = true;
        }
        if !possible {
            return Ok(());
        }
        let cp = self.curve.value(pt.x())?;
        if let Some((mut u, mut v)) = initial_point(
            &cp,
            pt.x(),
            &self.curve,
            &self.surface,
            precision::p_confusion(),
            precision::p_confusion(),
            self.max_dist,
        )? {
            if self.surface.is_u_periodic()?
                && ((u - pt.y()).abs() - self.surface.u_period()?).abs() < precision::p_confusion()
            {
                u = pt.y();
            }
            if self.surface.is_v_periodic()?
                && ((v - pt.z()).abs() - self.surface.v_period()?).abs() < precision::p_confusion()
            {
                v = pt.z();
            }
            pt.set_y(u);
            pt.set_z(v);
        }
        Ok(())
    }

    pub fn init(&mut self) -> Result<()> {
        self.sequence.clear();
        self.nb_curves = 0;
        let a_tol_ext = precision::p_confusion();
        let ad = AdCurve::new(self.curve.clone())?;
        let c_ext = ExtCS::new(&ad, &self.surface, a_tol_ext, a_tol_ext)?;
        let n_end = if c_ext.is_done() { c_ext.nb_ext()? } else { 0 };
        if n_end > 0 && self.max_dist > 0.0 && self.surface.get_type()? != SurfaceType::SurfaceOfExtrusion {
            let mut min_val2 = c_ext.square_distance(1)?;
            for i in 2..=n_end {
                let d2 = c_ext.square_distance(i)?;
                if d2 < min_val2 {
                    min_val2 = d2;
                }
            }
            if min_val2 > self.max_dist * self.max_dist {
                return Ok(());
            }
        }

        let first_u = self.curve.first_parameter();
        let last_u = self.curve.last_parameter();
        let global_min_step = 1.0e-4;
        let min_step = 0.01 * (last_u - first_u);
        let max_step = 0.1 * (last_u - first_u);
        let search_step = 10.0 * min_step;
        let mut step = search_step;

        let low = Pnt2d::new(self.surface.first_u_parameter(), self.surface.first_v_parameter());
        let upp = Pnt2d::new(self.surface.last_u_parameter(), self.surface.last_v_parameter());
        let a_tol = Pnt2d::new(self.tol_u, self.tol_v);
        let mut prj = PrjResolve::new(&self.curve, &self.surface, 1)?;

        let mut t = first_u;
        let mut from_last_u = false;
        let mut prev_deb = 0.0;
        let mut same_deb = false;
        let mut triple = Pnt::default();
        let mut prev_triple;
        let is_par = c_ext.is_done() && c_ext.is_parallel()?;

        while t <= last_u {
            let mut new_part = false;
            if t > first_u && (t - prev_deb).abs() <= precision::p_confusion() {
                same_deb = true;
            }
            while t <= last_u && !new_part && !from_last_u && !same_deb {
                prev_deb = t;
                if t == last_u {
                    from_last_u = true;
                }
                let mut found_init = false;
                let mut u = 0.0;
                let mut v = 0.0;
                let mut c_point = Pnt::default();

                if n_end != 0 && !is_par {
                    for i in 1..=n_end {
                        let (p1, p2) = c_ext.points(i)?;
                        let par_t = p1.parameter();
                        let (par_u, par_v) = p2.parameter();
                        prj.perform(par_t, par_u, par_v, a_tol, low, upp, FUNC_TOL, true)?;
                        if prj.is_done()
                            && par_t > cmax(first_u, t - step + precision::p_confusion())
                            && par_t <= t
                        {
                            t = par_t;
                            u = par_u;
                            v = par_v;
                            c_point = p1.value();
                            found_init = true;
                            break;
                        }
                    }
                }
                if !found_init {
                    c_point = self.curve.d0(t)?;
                    if let Some((iu, iv)) =
                        initial_point(&c_point, t, &self.curve, &self.surface, self.tol_u, self.tol_v, self.max_dist)?
                    {
                        u = iu;
                        v = iv;
                        found_init = true;
                    }
                }
                if found_init {
                    let is_up = self.surface.is_u_periodic()?;
                    let is_vp = self.surface.is_v_periodic()?;
                    if (is_up && (upp.x() - low.x() - self.surface.u_period()?).abs() < precision::confusion())
                        || (is_vp && (upp.y() - low.y() - self.surface.v_period()?).abs() < precision::confusion())
                    {
                        if is_up && (u - low.x()).abs() < self.surface.u_resolution(precision::p_confusion())? {
                            if eval_d1(t, u, v, &self.curve, &self.surface)?.x() < 0.0 {
                                u = upp.x();
                            }
                        } else if is_up
                            && (u - upp.x()).abs() < self.surface.u_resolution(precision::p_confusion())?
                            && eval_d1(t, u, v, &self.curve, &self.surface)?.x() > 0.0
                        {
                            u = low.x();
                        }
                        if is_vp && (v - low.y()).abs() < self.surface.v_resolution(precision::p_confusion())? {
                            if eval_d1(t, u, v, &self.curve, &self.surface)?.y() < 0.0 {
                                v = upp.y();
                            }
                        } else if is_vp
                            && (v - upp.y()).abs() <= self.surface.v_resolution(precision::p_confusion())?
                            && eval_d1(t, u, v, &self.curve, &self.surface)?.y() > 0.0
                        {
                            v = low.y();
                        }
                    }

                    if self.max_dist > 0.0 {
                        let p_on_s = self.surface.d0(u, v)?;
                        if c_point.distance(&p_on_s) > self.max_dist {
                            self.sequence.clear();
                            self.nb_curves = 0;
                            return Ok(());
                        }
                    }
                    triple = Pnt::new(t, u, v);
                    if t != first_u {
                        let mut tol = cmin(self.tol_u, self.tol_v);
                        let ad1 = eval_d1(triple.x(), triple.y(), triple.z(), &self.curve, &self.surface)?;
                        tol /= cmax(ad1.x().abs(), ad1.y().abs());
                        if !exact_bound(&mut triple, t - step, tol, self.tol_u, self.tol_v, &self.curve, &self.surface)? {
                            dich_exact_bound(&mut triple, t - step, tol, self.tol_u, self.tol_v, &self.curve, &self.surface)?;
                        }
                    }
                    new_part = true;
                } else {
                    if t == last_u {
                        break;
                    }
                    t += step;
                    if t > last_u {
                        step = step + last_u - t;
                        t = last_u;
                    }
                }
            }
            if !new_part {
                break;
            }

            self.sequence.push(vec![triple]);
            self.nb_curves += 1;
            prev_triple = triple;
            if triple.x() == last_u {
                break;
            }

            let (d1, d2) = eval_d2_curv_on_surf(triple.x(), triple.y(), triple.z(), &self.curve, &self.surface)?;
            let magn_d1 = d1.magnitude();
            let magn_d2 = d2.magnitude();
            let walk_step = if magn_d2 < precision::confusion() {
                max_step
            } else {
                cmin(max_step, cmax(min_step, 0.1 * magn_d1 / magn_d2))
            };
            step = walk_step;
            t = triple.x() + step;
            if t > last_u {
                t = last_u;
            }
            let mut prev_step = step;

            while t <= last_u && new_part {
                let mut u0 = triple.y() + (step / prev_step) * (triple.y() - prev_triple.y());
                let mut v0 = triple.z() + (step / prev_step) * (triple.z() - prev_triple.z());
                u0 = cmin(cmax(u0, low.x()), upp.x());
                v0 = cmin(cmax(v0, low.y()), upp.y());

                prj.perform(t, u0, v0, a_tol, low, upp, FUNC_TOL, true)?;
                if !prj.is_done() {
                    if step <= global_min_step {
                        let mut tol = cmin(self.tol_u, self.tol_v);
                        let d = eval_d1(triple.x(), triple.y(), triple.z(), &self.curve, &self.surface)?;
                        tol /= cmax(d.x().abs(), d.y().abs());
                        if !exact_bound(&mut triple, t, tol, self.tol_u, self.tol_v, &self.curve, &self.surface)? {
                            dich_exact_bound(&mut triple, t, tol, self.tol_u, self.tol_v, &self.curve, &self.surface)?;
                        }
                        let cur_seq = &mut self.sequence[(self.nb_curves - 1) as usize];
                        if (triple.x() - cur_seq[cur_seq.len() - 1].x()) > 1.0e-10 {
                            cur_seq.push(triple);
                        }
                        if (last_u - triple.x()) < tol {
                            t = last_u + 1.0;
                            break;
                        }
                        step = search_step;
                        t = triple.x() + step;
                        if t > (last_u - min_step / 2.0) {
                            step = step + last_u - t;
                            t = last_u;
                        }
                        new_part = false;
                    } else {
                        let save_step = step;
                        step /= 2.0;
                        t = triple.x() + step;
                        if t > (last_u - min_step / 4.0) {
                            step = step + last_u - t;
                            if (step - save_step).abs() <= precision::p_confusion() {
                                step = global_min_step;
                            }
                            t = last_u;
                        }
                    }
                } else {
                    prev_triple = triple;
                    prev_step = step;
                    let p_sol = prj.solution()?;
                    triple = Pnt::new(t, p_sol.x(), p_sol.y());
                    self.update_triple_by_trap_criteria(&mut triple)?;

                    let cur_seq = &mut self.sequence[(self.nb_curves - 1) as usize];
                    if (triple.x() - cur_seq[cur_seq.len() - 1].x()) > 1.0e-10 {
                        cur_seq.push(triple);
                    }
                    if t == last_u {
                        t = last_u + 1.0;
                        break;
                    }
                    let (d1, d2) = eval_d2_curv_on_surf(triple.x(), triple.y(), triple.z(), &self.curve, &self.surface)?;
                    let magn_d1 = d1.magnitude();
                    let magn_d2 = d2.magnitude();
                    let walk_step = if magn_d2 < precision::confusion() {
                        max_step
                    } else {
                        cmin(max_step, cmax(min_step, 0.1 * magn_d1 / magn_d2))
                    };
                    step = walk_step;
                    t += step;
                    if t > (last_u - min_step / 2.0) {
                        step = step + last_u - t;
                        t = last_u;
                    }
                }
            }
        }

        // 1. Remove poor parts (< 2 points).
        self.sequence.retain(|s| s.len() >= 2);
        self.nb_curves = self.sequence.len() as i32;
        if self.nb_curves == 0 {
            return Ok(());
        }

        // 2. Remove common bounds.
        for i in 0..(self.nb_curves as usize - 1) {
            let last_x = self.sequence[i][self.sequence[i].len() - 1].x();
            if last_x >= self.sequence[i + 1][0].x() {
                self.sequence[i + 1][0].set_x(last_x + 1.0e-12);
            }
        }

        // 3. Max distance per part.
        self.max_distance = vec![0.0; self.nb_curves as usize];
        for i in 0..self.nb_curves as usize {
            for triple in &self.sequence[i] {
                let p_on_c = self.curve.d0(triple.x())?;
                let p_on_s = self.surface.d0(triple.y(), triple.z())?;
                let d = p_on_c.distance(&p_on_s);
                if self.max_distance[i] < d {
                    self.max_distance[i] = d;
                }
            }
        }

        // 4. Single-point check.
        self.sngl_pnts = vec![true; self.nb_curves as usize];
        let max_tol = if self.tol_u < self.tol_v { self.tol_v } else { self.tol_u };
        for i in 0..self.nb_curves as usize {
            let n = self.sequence[i].len() as f64;
            let (mut ave_u, mut ave_v) = (0.0, 0.0);
            for p in &self.sequence[i] {
                ave_u += p.y();
                ave_v += p.z();
            }
            ave_u /= n;
            ave_v /= n;
            let pmoy = Pnt2d::new(ave_u, ave_v);
            for p in &self.sequence[i] {
                if Pnt2d::new(p.y(), p.z()).distance(&pmoy) > max_tol {
                    self.sngl_pnts[i] = false;
                    break;
                }
            }
        }

        // 5. Isoparametric check.
        self.u_iso = vec![true; self.nb_curves as usize];
        self.v_iso = vec![true; self.nb_curves as usize];
        for i in 0..self.nb_curves as usize {
            if self.sngl_pnts[i] || self.sequence[i].len() <= 2 {
                self.u_iso[i] = false;
                self.v_iso[i] = false;
                continue;
            }
            let n = self.sequence[i].len() as f64;
            let (mut ave_u, mut ave_v) = (0.0, 0.0);
            for p in &self.sequence[i] {
                ave_u += p.y();
                ave_v += p.z();
            }
            ave_u /= n;
            ave_v /= n;
            for p in &self.sequence[i] {
                if (p.y() - ave_u).abs() > self.tol_u {
                    self.u_iso[i] = false;
                    break;
                }
            }
            for p in &self.sequence[i] {
                if (p.z() - ave_v).abs() > self.tol_v {
                    self.v_iso[i] = false;
                    break;
                }
            }
        }

        Ok(())
    }

    pub fn d0(&self, u: f64) -> Result<Pnt2d> {
        let mut found = None;
        for i in 1..=self.nb_curves {
            let (udeb, ufin) = self.bounds(i)?;
            if u >= udeb && u <= ufin {
                found = Some((i - 1) as usize);
                break;
            }
        }
        let i = found.ok_or(Error::Domain("ProjLib_CompProjectedCurve::D0"))?;
        let seq = &self.sequence[i];
        let mut j = 0usize;
        for k in 0..(seq.len() - 1) {
            if u >= seq[k].x() && u <= seq[k + 1].x() {
                j = k;
                break;
            }
        }

        let (mut u0, mut v0) = if seq.len() < 4 || (u - seq[j].x()).abs() <= precision::p_confusion() {
            (seq[j].y(), seq[j].z())
        } else if (u - seq[j + 1].x()).abs() <= precision::p_confusion() {
            (seq[j + 1].y(), seq[j + 1].z())
        } else {
            if j == 0 {
                j = 1;
            }
            if j > seq.len() - 3 {
                j = seq.len() - 3;
            }
            let (x1, x2, x3, x4) = (seq[j - 1].x(), seq[j].x(), seq[j + 1].x(), seq[j + 2].x());
            let y1 = Vec2d::new(seq[j - 1].y(), seq[j - 1].z());
            let y2 = Vec2d::new(seq[j].y(), seq[j].z());
            let y3 = Vec2d::new(seq[j + 1].y(), seq[j + 1].z());
            let y4 = Vec2d::new(seq[j + 2].y(), seq[j + 2].z());
            let vdiv = |v: Vec2d, s: f64| Vec2d::new(v.x() / s, v.y() / s);
            let i1 = vdiv(y1 - y2, x1 - x2);
            let i2 = vdiv(y2 - y3, x2 - x3);
            let i3 = vdiv(y3 - y4, x3 - x4);
            let i21 = vdiv(i1 - i2, x1 - x3);
            let i22 = vdiv(i2 - i3, x2 - x4);
            let i31 = vdiv(i21 - i22, x1 - x4);
            let res = y1 + (i1 + (i21 + i31 * (u - x3)) * (u - x2)) * (u - x1);
            let u0 = cmin(cmax(res.x(), self.surface.first_u_parameter()), self.surface.last_u_parameter());
            let v0 = cmin(cmax(res.y(), self.surface.first_v_parameter()), self.surface.last_v_parameter());
            (u0, v0)
        };

        let mut prj = PrjResolve::new(&self.curve, &self.surface, 1)?;
        let inf = Pnt2d::new(self.surface.first_u_parameter(), self.surface.first_v_parameter());
        let sup = Pnt2d::new(self.surface.last_u_parameter(), self.surface.last_v_parameter());
        prj.perform(u, u0, v0, Pnt2d::new(self.tol_u, self.tol_v), inf, sup, FUNC_TOL, false)?;
        if prj.is_done() {
            return prj.solution();
        }
        let pt = self.curve.value(u)?;
        let ext = ExtPS::new(&pt, &self.surface, self.tol_u, self.tol_v, ExtFlag::Min, ExtAlgo::Grad)?;
        if ext.is_done() && ext.nb_ext()? > 0 {
            let mut imin = 1i32;
            let mut d2m = ext.square_distance(1)?;
            for k in 2..=ext.nb_ext()? {
                let d2 = ext.square_distance(k)?;
                if d2 < d2m {
                    d2m = d2;
                    imin = k;
                }
            }
            (u0, v0) = ext.point(imin)?.parameter();
        }
        Ok(Pnt2d::new(u0, v0))
    }

    pub fn d1(&self, t: f64) -> Result<(Pnt2d, Vec2d)> {
        let p = self.d0(t)?;
        let v = eval_d1(t, p.x(), p.y(), &self.curve, &self.surface)?;
        Ok((p, v))
    }

    pub fn d2(&self, t: f64) -> Result<(Pnt2d, Vec2d, Vec2d)> {
        let p = self.d0(t)?;
        let (v1, v2) = eval_d2(t, p.x(), p.y(), &self.curve, &self.surface)?;
        Ok((p, v1, v2))
    }

    pub fn build_intervals(&self, s: Shape) -> Result<Vec<f64>> {
        let s_for_s = match s {
            Shape::C0 => Shape::C1,
            Shape::C1 => Shape::C2,
            Shape::C2 => Shape::C3,
            Shape::C3 | Shape::CN => Shape::CN,
            _ => return Err(Error::OutOfRange("ProjLib_CompProjectedCurve::BuildIntervals")),
        };
        let cut_t = self.curve.intervals(s)?;
        let cut_u = self.surface.u_intervals(s_for_s)?;
        let cut_v = self.surface.v_intervals(s_for_s)?;
        let mut b_arr = Vec::with_capacity(2 * self.nb_curves as usize);
        for i in 1..=self.nb_curves {
            let (a, b) = self.bounds(i)?;
            b_arr.push(a);
            b_arr.push(b);
        }
        let c_arr = if cut_t.len() > 2 { Some(&cut_t[1..cut_t.len() - 1]) } else { None };
        let sorted_unique = |mut xs: Vec<f64>| -> Option<Vec<f64>> {
            if xs.is_empty() {
                return None;
            }
            xs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let mut out = vec![xs[0]];
            for &x in &xs[1..] {
                if x - *out.last().unwrap() >= precision::p_confusion() {
                    out.push(x);
                }
            }
            Some(out)
        };

        let mut crossings = Vec::new();
        for &cu in &cut_u[1..cut_u.len() - 1] {
            for seq in &self.sequence {
                for j in 0..(seq.len() - 1) {
                    let ul = seq[j].y();
                    let ur = seq[j + 1].y();
                    if (ul - cu).abs() <= self.tol_u {
                        crossings.push(seq[j].x());
                    } else if (ur - cu).abs() <= self.tol_u {
                        crossings.push(seq[j + 1].x());
                    } else if (ul < cu && cu < ur) || (ur < cu && cu < ul) {
                        let v = (seq[j].z() + seq[j + 1].z()) / 2.0;
                        let mut solver = PrjResolve::new(&self.curve, &self.surface, 2)?;
                        let d = eval_d1(seq[j].x(), seq[j].y(), seq[j].z(), &self.curve, &self.surface)?;
                        let tol = if d.x().abs() < precision::confusion() {
                            self.tol_u
                        } else {
                            cmin(self.tol_u, self.tol_u / d.x().abs())
                        };
                        let (tl, tr) = (seq[j].x(), seq[j + 1].x());
                        solver.perform(
                            (tl + tr) / 2.0,
                            cu,
                            v,
                            Pnt2d::new(tol, self.tol_v),
                            Pnt2d::new(tl, self.surface.first_v_parameter()),
                            Pnt2d::new(tr, self.surface.last_v_parameter()),
                            FUNC_TOL,
                            false,
                        )?;
                        if solver.is_done() {
                            crossings.push(solver.solution()?.x());
                        }
                    }
                }
            }
        }
        let u_arr = sorted_unique(crossings);

        let mut crossings = Vec::new();
        for &cv in &cut_v[1..cut_v.len() - 1] {
            for seq in &self.sequence {
                for j in 0..(seq.len() - 1) {
                    let vl = seq[j].z();
                    let vr = seq[j + 1].z();
                    if (vl - cv).abs() <= self.tol_v {
                        crossings.push(seq[j].x());
                    } else if (vr - cv).abs() <= self.tol_v {
                        crossings.push(seq[j + 1].x());
                    } else if (vl < cv && cv < vr) || (vr < cv && cv < vl) {
                        let u = (seq[j].y() + seq[j + 1].y()) / 2.0;
                        let mut solver = PrjResolve::new(&self.curve, &self.surface, 3)?;
                        let d = eval_d1(seq[j].x(), seq[j].y(), seq[j].z(), &self.curve, &self.surface)?;
                        let tol = if d.y().abs() < precision::confusion() {
                            self.tol_v
                        } else {
                            cmin(self.tol_v, self.tol_v / d.y().abs())
                        };
                        let (tl, tr) = (seq[j].x(), seq[j + 1].x());
                        solver.perform(
                            (tl + tr) / 2.0,
                            u,
                            cv,
                            Pnt2d::new(tol, self.tol_v),
                            Pnt2d::new(tl, self.surface.first_u_parameter()),
                            Pnt2d::new(tr, self.surface.last_u_parameter()),
                            FUNC_TOL,
                            false,
                        )?;
                        if solver.is_done() {
                            crossings.push(solver.solution()?.x());
                        }
                    }
                }
            }
        }
        let v_arr = sorted_unique(crossings);

        if let Some(ca) = c_arr {
            b_arr = fuse_intervals(&b_arr, ca, precision::p_confusion(), false);
        }
        if let Some(ua) = u_arr {
            b_arr = fuse_intervals(&b_arr, &ua, precision::p_confusion(), false);
        }
        if let Some(va) = v_arr {
            b_arr = fuse_intervals(&b_arr, &va, precision::p_confusion(), false);
        }
        Ok(b_arr)
    }

    pub fn perform(&mut self) -> Result<()> {
        if self.nb_curves == 0 {
            return Ok(());
        }
        let n = self.nb_curves as usize;
        let mut approx2d = self.proj2d;
        let approx3d = self.proj3d;
        if self.proj2d {
            self.result_2d_point = vec![Pnt2d::default(); n];
            self.result_2d_curve = vec![None; n];
        }
        if self.proj3d {
            self.result_3d_point = vec![Pnt::default(); n];
            self.result_3d_curve = vec![None; n];
        }
        self.result_is_point = vec![false; n];
        self.result_3d_err = vec![0.0; n];
        self.result_2d_u_err = vec![0.0; n];
        self.result_2d_v_err = vec![0.0; n];

        for k in 1..=self.nb_curves {
            let ki = (k - 1) as usize;
            let (is_sp, p2d) = self.is_single_pnt(k)?;
            if is_sp {
                let p = self.surface.d0(p2d.x(), p2d.y())?;
                if self.proj2d {
                    self.result_2d_point[ki] = p2d;
                }
                if self.proj3d {
                    self.result_3d_point[ki] = p;
                }
                self.result_is_point[ki] = true;
                continue;
            }
            let (mut udeb, mut ufin) = self.bounds(k)?;
            let mut hs = self.surface.clone();
            let mut pcur2d: Option<HCurve2d> = None;
            let mut pcur3d: Option<HCurve> = None;
            let (is_u, u_iso) = self.is_u_iso(k)?;
            let (is_v, v_iso) = self.is_v_iso(k)?;

            if is_u {
                approx2d = false;
                let pdeb = self.d0(udeb)?;
                let pfin = self.d0(ufin)?;
                udeb = pdeb.y();
                ufin = pfin.y();
                let dir = if udeb > ufin {
                    udeb = -udeb;
                    ufin = -ufin;
                    Dir2d::new(0.0, -1.0)?
                } else {
                    Dir2d::new(0.0, 1.0)?
                };
                let l: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(Pnt2d::new(u_iso, 0.0), dir))));
                pcur2d = Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(l, udeb, ufin, true, true)?)));
            } else if is_v {
                approx2d = false;
                let pdeb = self.d0(udeb)?;
                let pfin = self.d0(ufin)?;
                udeb = pdeb.x();
                ufin = pfin.x();
                let dir = if udeb > ufin {
                    udeb = -udeb;
                    ufin = -ufin;
                    Dir2d::new(-1.0, 0.0)?
                } else {
                    Dir2d::new(1.0, 0.0)?
                };
                let l: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(Pnt2d::new(0.0, v_iso), dir))));
                pcur2d = Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(l, udeb, ufin, true, true)?)));
            } else {
                if !self.surface.is_u_periodic()? {
                    let du = 10.0 * self.tol_u;
                    hs = hs.u_trim(self.surface.first_u_parameter() - du, self.surface.last_u_parameter() + du, 0.0)?;
                }
                if !self.surface.is_v_periodic()? {
                    let dv = 10.0 * self.tol_v;
                    hs = hs.v_trim(self.surface.first_v_parameter() - dv, self.surface.last_v_parameter() + dv, 0.0)?;
                }
            }

            if approx2d || approx3d {
                let mut only2d = approx2d;
                let mut only3d = approx3d;
                if approx2d && approx3d {
                    only2d = false;
                    only3d = false;
                }
                let appr = approx_comp_on_surface(
                    self,
                    &hs,
                    udeb,
                    ufin,
                    self.tol3d,
                    self.max_seg,
                    self.max_degree,
                    self.continuity,
                    only3d,
                    only2d,
                )?;
                if approx2d {
                    pcur2d = appr.curve2d.map(|b| Arc::new(Curve2d::BSpline(b)) as HCurve2d);
                    self.result_2d_u_err[ki] = appr.max_error_2d_u;
                    self.result_2d_v_err[ki] = appr.max_error_2d_v;
                }
                if approx3d {
                    pcur3d = appr.curve3d.map(|b| Arc::new(Curve::BSpline(b)) as HCurve);
                    self.result_3d_err[ki] = appr.max_error_3d;
                }
            }
            if self.proj2d {
                self.result_2d_curve[ki] = pcur2d;
            }
            if self.proj3d {
                self.result_3d_curve[ki] = pcur3d;
            }
        }
        Ok(())
    }
}

/// The outputs of Approx_CurveOnSurface.
#[derive(Clone, Debug, Default)]
pub struct ApproxOnSurface {
    pub curve2d: Option<BSplineCurve2d>,
    pub curve3d: Option<BSplineCurve>,
    pub max_error_2d_u: f64,
    pub max_error_2d_v: f64,
    pub max_error_3d: f64,
}

struct CompCosEval<'a> {
    h: &'a CompProjectedCurve,
    s: &'a SurfaceAdaptor,
    first: f64,
    last: f64,
    only3d: bool,
    only2d: bool,
}

impl EvaluatorFunction for CompCosEval<'_> {
    fn evaluate(
        &mut self,
        dimension: i32,
        start_end: [f64; 2],
        par: f64,
        order: i32,
        result: &mut [f64],
    ) -> occt_approx2::Result<i32> {
        let mut ec = 0;
        let expected_dim = if self.only2d { 2 } else if self.only3d { 3 } else { 5 };
        if dimension != expected_dim {
            ec = 1;
        }
        if par < start_end[0] || par > start_end[1] {
            ec = 2;
        }
        let _ = (self.first, self.last);
        if self.only2d {
            match order {
                0 => {
                    let Ok(p) = self.h.d0(par) else { return Ok(3) };
                    result[0] = p.x();
                    result[1] = p.y();
                }
                1 => {
                    let Ok((_, v)) = self.h.d1(par) else { return Ok(3) };
                    result[0] = v.x();
                    result[1] = v.y();
                }
                2 => {
                    let Ok((_, _, v2)) = self.h.d2(par) else { return Ok(3) };
                    result[0] = v2.x();
                    result[1] = v2.y();
                }
                _ => {
                    result[..2].fill(0.0);
                    ec = 3;
                }
            }
        } else {
            match order {
                0 => {
                    let Ok(p2) = self.h.d0(par) else { return Ok(3) };
                    let Ok(p3) = self.s.d0(p2.x(), p2.y()) else { return Ok(3) };
                    if self.only3d {
                        result[..3].copy_from_slice(&[p3.x(), p3.y(), p3.z()]);
                    } else {
                        result[..5].copy_from_slice(&[p2.x(), p2.y(), p3.x(), p3.y(), p3.z()]);
                    }
                }
                1 => {
                    let Ok((p2, v2)) = self.h.d1(par) else { return Ok(3) };
                    let Ok(sd) = self.s.d1(p2.x(), p2.y()) else { return Ok(3) };
                    let v3 = sd.d1u * v2.x() + sd.d1v * v2.y();
                    if self.only3d {
                        result[..3].copy_from_slice(&[v3.x(), v3.y(), v3.z()]);
                    } else {
                        result[..5].copy_from_slice(&[v2.x(), v2.y(), v3.x(), v3.y(), v3.z()]);
                    }
                }
                2 => {
                    let Ok((p2, v1, v2)) = self.h.d2(par) else { return Ok(3) };
                    let Ok(sd) = self.s.d2(p2.x(), p2.y()) else { return Ok(3) };
                    let d2_3d = sd.d2u * (v1.x() * v1.x())
                        + sd.d1u * v2.x()
                        + sd.d2uv * (2.0 * v1.x() * v1.y())
                        + sd.d2v * (v1.y() * v1.y())
                        + sd.d1v * v2.y();
                    if self.only3d {
                        result[..3].copy_from_slice(&[d2_3d.x(), d2_3d.y(), d2_3d.z()]);
                    } else {
                        result[..5].copy_from_slice(&[v2.x(), v2.y(), d2_3d.x(), d2_3d.y(), d2_3d.z()]);
                    }
                }
                _ => {
                    result[..expected_dim as usize].fill(0.0);
                    ec = 3;
                }
            }
        }
        Ok(ec)
    }
}

#[allow(clippy::too_many_arguments)]
fn approx_comp_on_surface(
    h: &CompProjectedCurve,
    s: &SurfaceAdaptor,
    udeb: f64,
    ufin: f64,
    tol: f64,
    max_seg: i32,
    max_deg: i32,
    cont: Shape,
    only3d: bool,
    only2d: bool,
) -> Result<ApproxOnSurface> {
    let mut tol_u = s.u_resolution(tol)?;
    let mut tol_v = s.v_resolution(tol)?;
    if tol_u < 1.0e-12 {
        tol_u = 1.0e-12;
    }
    if tol_v < 1.0e-12 {
        tol_v = 1.0e-12;
    }
    let c2 = h.build_intervals(Shape::C2)?;
    let c3 = h.build_intervals(Shape::C3)?;
    let cut = PrefAndRec::new(&c2, &c3, 5.0)?;
    let mut ev = CompCosEval { h, s, first: udeb, last: ufin, only3d, only2d };
    let (n1, n2, n3, t1, t2, t3): (i32, i32, i32, &[f64], &[f64], &[f64]) = if only2d {
        (2, 0, 0, &[tol_u, tol_v], &[], &[])
    } else if only3d {
        (0, 0, 1, &[], &[], &[tol])
    } else {
        (2, 0, 1, &[tol_u, tol_v], &[], &[tol])
    };
    let approx = ApproxAFunction::with_cutting(n1, n2, n3, t1, t2, t3, udeb, ufin, cont, max_deg, max_seg, &mut ev, &cut)?;
    let mut out = ApproxOnSurface::default();
    if approx.has_result() {
        let knots = approx.knots().to_vec();
        let mults = approx.multiplicities().to_vec();
        let deg = approx.degree();
        if !only3d {
            let px = approx.poles1d(1);
            let py = approx.poles1d(2);
            let p2: Vec<Pnt2d> = px.iter().zip(py.iter()).map(|(&x, &y)| Pnt2d::new(x, y)).collect();
            out.curve2d = Some(BSplineCurve2d::new(p2, knots.clone(), mults.clone(), deg, false)?);
            out.max_error_2d_u = approx.max_error(1, 1)?;
            out.max_error_2d_v = approx.max_error(1, 2)?;
        }
        if !only2d {
            let p3 = approx.poles(1);
            out.curve3d = Some(BSplineCurve::new(p3, knots, mults, deg, false)?);
            out.max_error_3d = approx.max_error(3, 1)?;
        }
    }
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn approx_on_surface(
    h: &CompProjectedCurve,
    _i: i32,
    s: &SurfaceAdaptor,
    udeb: f64,
    ufin: f64,
    tol: f64,
    max_seg: i32,
    max_deg: i32,
    cont: Shape,
) -> Result<ApproxOnSurface> {
    approx_comp_on_surface(h, s, udeb, ufin, tol, max_seg, max_deg, cont, false, true)
}

/// The non-plane branch of GeomProjLib::Project.
pub(crate) fn project_3d(c: &CurveAdaptor, s: &SurfaceAdaptor) -> Result<Option<HCurve>> {
    let mut tol_u = precision::p_confusion();
    let mut tol_v = precision::p_confusion();
    let ures = s.u_resolution(precision::confusion())?;
    let vres = s.v_resolution(precision::confusion())?;
    tol_u = cmax(tol_u, ures);
    tol_v = cmax(tol_v, vres);
    let hproj = CompProjectedCurve::new(s, c, tol_u, tol_v, -1.0)?;
    if hproj.nb_curves() <= 0 {
        return Ok(None);
    }
    let (udeb, ufin) = hproj.bounds(1)?;
    let appr = approx_comp_on_surface(
        &hproj,
        s,
        udeb,
        ufin,
        precision::confusion(),
        16,
        14,
        Shape::C1,
        true,
        false,
    )?;
    Ok(appr.curve3d.map(|b| Arc::new(Curve::BSpline(b)) as HCurve))
}

/// Silence unused import warnings for `Line2dAdaptor` if not needed directly.
#[allow(dead_code)]
fn _unused(_: Option<(&Line2dAdaptor, &CurveOnSurface)>) {}
