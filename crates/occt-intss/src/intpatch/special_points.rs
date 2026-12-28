//! Port of IntPatch_SpecialPoints.hxx/.cxx and IntPatch_SpecPntType.hxx: the points where a walking line crosses
//! the seam of a quadric or passes through the pole of a sphere or the apex of a cone, and the continuation of the
//! line after them.
//!
//! The Extrema_GenLocateExtPS this file calls (normal-projection criterion, default tolerances) is a private copy
//! of occt-extrema2's, which occt-intss does not depend on.

use crate::adaptor::Surface;
use crate::intpatch::point::Point;
use crate::intsurf::util::set_period;
use crate::intsurf::PntOn2S;
use crate::{Error, Result};
use occt_extrema::ExtPS;
use occt_geom::SurfaceType;
use occt_gp::elclib::in_period;
use occt_gp::gp2d::Vec2d;
use occt_gp::precision::{self, REAL_LAST};
use occt_gp::{Cone, Pnt, Trsf, Vec3, XYZ};
use occt_math::poly::epsilon;
use occt_math::{FunctionSet, FunctionSetRoot, FunctionSetWithDerivatives, Matrix, NewtonFunctionSetRoot, Vector};
use std::f64::consts::{FRAC_PI_2, PI};

/// IntPatch_SpecPntType
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpecPntType {
    None,
    SeamU,
    SeamV,
    SeamUV,
    PoleSeamU,
    Pole,
}

// ------------------------------------------------------------------------------------------------------------
// FuncPreciseSeam: the intersection point lying on the seam (U = iso or V = iso) of the quadric.

struct FuncPreciseSeam<'a> {
    q: &'a Surface,
    p: &'a Surface,
    seam_coord_ind: usize,
    iso: f64,
}

impl FuncPreciseSeam<'_> {
    fn quad_uv(&self, x3: f64) -> (f64, f64) {
        let mut uv = [self.iso, self.iso];
        uv[self.seam_coord_ind] = x3;
        (uv[0], uv[1])
    }
}

impl FunctionSet for FuncPreciseSeam<'_> {
    fn nb_variables(&self) -> i32 {
        3
    }
    fn nb_equations(&self) -> i32 {
        3
    }
    // OCCT catches Standard_Failure here and returns false.
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let (ix, iff) = (x.lower(), f.lower());
        let (qu, qv) = self.quad_uv(x[ix + 2]);
        let (Ok(p1), Ok(p2)) = (self.p.value(x[ix], x[ix + 1]), self.q.value(qu, qv)) else {
            return false;
        };
        let d = p1.xyz() - p2.xyz();
        f[iff] = d.x();
        f[iff + 1] = d.y();
        f[iff + 2] = d.z();
        true
    }
}

impl FunctionSetWithDerivatives for FuncPreciseSeam<'_> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let ix = x.lower();
        let (r, c) = (d.lower_row(), d.lower_col());
        let (qu, qv) = self.quad_uv(x[ix + 2]);
        let Ok(d1) = self.p.d1(x[ix], x[ix + 1]) else { return false };
        let Ok(d2) = self.q.d1(qu, qv) else { return false };
        let a = [d1.d1u, d1.d1v];
        let b = [d2.d1u, d2.d1v];
        let s = b[self.seam_coord_ind].reversed();
        for (k, v) in [(0, a[0]), (1, a[1]), (2, s)] {
            d[(r, c + k)] = v.x();
            d[(r + 1, c + k)] = v.y();
            d[(r + 2, c + k)] = v.z();
        }
        true
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        if !self.value(x, f) {
            return false;
        }
        self.derivatives(x, d)
    }
}

// ------------------------------------------------------------------------------------------------------------
// Extrema_GenLocateExtPS(S) (TolU = TolV = Precision::PConfusion()), Perform(P, U0, V0) with the normal criterion.

struct FuncPSNorm<'a> {
    s: &'a Surface,
    p: Pnt,
    u: f64,
    v: f64,
    ps: Pnt,
    sq_dist: Vec<f64>,
    points: Vec<(f64, f64, Pnt)>,
    err: Option<Error>,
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
        let d = match self.s.d1(self.u, self.v) {
            Ok(d) => d,
            Err(e) => {
                self.err.get_or_insert(e.into());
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
        for &(au, av, _) in &self.points {
            if (self.u - au) * (self.u - au) + (self.v - av) * (self.v - av) <= tol2d {
                return 0;
            }
        }
        self.sq_dist.push(self.ps.square_distance(&self.p));
        self.points.push((self.u, self.v, self.ps));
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
        let d = match self.s.d2(self.u, self.v) {
            Ok(d) => d,
            Err(e) => {
                self.err.get_or_insert(e.into());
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

/// Extrema errors in occt-intss terms (it has no Extrema variant).
fn ext_err(e: occt_extrema::Error) -> Error {
    match e {
        occt_extrema::Error::NotDone(m) => Error::NotDone(m),
        occt_extrema::Error::OutOfRange(m) => Error::OutOfRange(m),
        occt_extrema::Error::NotImplemented(m) => Error::NotImplemented(m),
        occt_extrema::Error::Domain(m) => Error::Domain(m),
        occt_extrema::Error::Construction(m) => Error::Construction(m),
        occt_extrema::Error::TypeMismatch(m) => Error::TypeMismatch(m),
        occt_extrema::Error::Gp(e) => Error::Gp(e),
        occt_extrema::Error::Geom(e) => Error::Geom(e),
        occt_extrema::Error::Math(e) => Error::Math(e),
        occt_extrema::Error::NoSuchObject(m) => Error::Failure(m),
    }
}

/// Some((square distance, u, v, point)) when done.
fn gen_locate_ext_ps(s: &Surface, p: &Pnt, u0: f64, v0: f64) -> Result<Option<(f64, f64, f64, Pnt)>> {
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
    let mut f =
        FuncPSNorm { s, p: *p, u: 0.0, v: 0.0, ps: Pnt::default(), sq_dist: Vec::new(), points: Vec::new(), err: None };
    if s.get_type()? == SurfaceType::BSplineSurface {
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
    if f.sq_dist.is_empty() {
        return Err(Error::OutOfRange("Extrema_GenLocateExtPS: no solution recorded"));
    }
    let mut best = 0;
    for i in 1..f.sq_dist.len() {
        if f.sq_dist[i] < f.sq_dist[best] {
            best = i;
        }
    }
    let (u, v, q) = f.points[best];
    Ok(Some((f.sq_dist[best], u, v, q)))
}

// ------------------------------------------------------------------------------------------------------------

/// GetTangent: the tangent with the given (half-angle tangent) parameter.
fn get_tangent(semi_angle: f64, t: f64) -> XYZ {
    let w2 = t * t;
    let cos_un = (1.0 - w2) / (1.0 + w2);
    let sin_un = 2.0 * t / (1.0 + w2);
    let tan_a = semi_angle.tan();
    XYZ::new(tan_a * cos_un, tan_a * sin_un, 1.0)
}

/// IsPointOnSurface: the foot of the projection of `pt` on `surf` and its parameters when within `tol`.
/// Surfaces of extrusion/revolution go through occt-extrema2's Extrema_ExtPS (ExtPExtS / ExtPRevS).
fn is_point_on_surface(surf: &Surface, pt: &Pnt, tol: f64, u: f64, v: f64) -> Result<Option<(Pnt, f64, f64)>> {
    match surf.get_type()? {
        SurfaceType::SurfaceOfExtrusion | SurfaceType::SurfaceOfRevolution => {
            // Extrema_ExtPS dispatches these to Extrema_ExtPExtS / ExtPRevS, ported in occt-extrema2.
            use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
            let e2 = |_e: occt_extrema2::Error| Error::NotImplemented("Extrema_ExtPS (occt-extrema2)");
            let ext = occt_extrema2::ext_ps::ExtPS::new(
                pt,
                surf,
                surf.u_resolution(tol)?,
                surf.v_resolution(tol)?,
                ExtFlag::MinMax,
                ExtAlgo::Grad,
            )
            .map_err(e2)?;
            if !ext.is_done() || ext.nb_ext().map_err(e2)? < 1 {
                return Ok(None);
            }
            let mut idx = 1;
            let mut sq_min = ext.square_distance(idx).map_err(e2)?;
            for i in idx + 1..=ext.nb_ext().map_err(e2)? {
                let d = ext.square_distance(i).map_err(e2)?;
                if d < sq_min {
                    sq_min = d;
                    idx = i;
                }
            }
            if sq_min > tol * tol {
                return Ok(None);
            }
            let ps = ext.point(idx).map_err(e2)?;
            let (pu, pv) = ps.parameter();
            Ok(Some((ps.value(), pu, pv)))
        }
        SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere | SurfaceType::Torus => {
            let Surface::Geom(g) = surf else {
                return Err(Error::NotImplemented("IsPointOnSurface: Extrema_ExtPS on a non-Geom adaptor"));
            };
            let ext = ExtPS::new(pt, g, surf.u_resolution(tol)?, surf.v_resolution(tol)?).map_err(ext_err)?;
            if !ext.is_done() || ext.nb_ext().map_err(ext_err)? < 1 {
                return Ok(None);
            }
            let mut idx = 1;
            let mut sq_min = ext.square_distance(idx).map_err(ext_err)?;
            for i in idx + 1..=ext.nb_ext().map_err(ext_err)? {
                let d = ext.square_distance(i).map_err(ext_err)?;
                if d < sq_min {
                    sq_min = d;
                    idx = i;
                }
            }
            if sq_min > tol * tol {
                return Ok(None);
            }
            let ps = ext.point(idx).map_err(ext_err)?;
            let (pu, pv) = ps.parameter();
            Ok(Some((ps.value(), pu, pv)))
        }
        _ => match gen_locate_ext_ps(surf, pt, u, v)? {
            Some((sq, pu, pv, q)) if sq <= tol * tol => Ok(Some((q, pu, pv))),
            _ => Ok(None),
        },
    }
}

fn mid(a: &Pnt, b: &Pnt) -> Pnt {
    Pnt::from_xyz((a.xyz() + b.xyz()) * 0.5)
}

fn set_ordered(pt: &mut PntOn2S, p: &Pnt, uq: f64, vq: f64, u0: f64, v0: f64, reversed: bool) {
    if reversed {
        pt.set_value(p, u0, v0, uq, vq);
    } else {
        pt.set_value(p, uq, vq, u0, v0);
    }
}

/// AddCrossUVIsoPoint: the point (U = 0, V = 0) of the quadric `q_surf` projected on `p_surf` near `ref_pt`;
/// None when the projection fails or is farther than `tol`.
pub fn add_cross_uv_iso_point(
    q_surf: &Surface,
    p_surf: &Surface,
    ref_pt: &PntOn2S,
    tol: f64,
    reversed: bool,
) -> Result<Option<PntOn2S>> {
    let periods = if reversed { set_period(p_surf, q_surf)? } else { set_period(q_surf, p_surf)? };
    let (u0, v0) = if reversed { ref_pt.parameters_on_s1() } else { ref_pt.parameters_on_s2() };
    let (uquad, vquad) = (0.0, 0.0);
    let pquad = q_surf.d0(uquad, vquad)?;
    let Some((sq, u0, v0, p0)) = gen_locate_ext_ps(p_surf, &pquad, u0, v0)? else {
        return Ok(None);
    };
    if sq > tol * tol {
        return Ok(None);
    }
    let mut added = PntOn2S::new();
    set_ordered(&mut added, &mid(&p0, &pquad), uquad, vquad, u0, v0, reversed);
    adjust_point_and_vertex(ref_pt, &periods, &mut added, None);
    Ok(Some(added))
}

/// AddPointOnUorVIso: the intersection point lying on the isoline U = `iso` (`is_u`) or V = `iso` of `q_surf`,
/// solved with math_FunctionSetRoot from `init` (u, v on `p_surf`, then the free parameter on the quadric).
#[allow(clippy::too_many_arguments)]
pub fn add_point_on_u_or_v_iso(
    q_surf: &Surface,
    p_surf: &Surface,
    ref_pt: &PntOn2S,
    is_u: bool,
    iso: f64,
    toler: &Vector,
    init: &Vector,
    inf: &Vector,
    sup: &Vector,
    reversed: bool,
) -> Result<Option<PntOn2S>> {
    let periods = if reversed { set_period(p_surf, q_surf)? } else { set_period(q_surf, p_surf)? };
    let mut f = FuncPreciseSeam { q: q_surf, p: p_surf, seam_coord_ind: if is_u { 1 } else { 0 }, iso };
    let mut srf = FunctionSetRoot::with_tolerance(&f, toler, 100);
    srf.perform_bounded(&mut f, init, inf, sup, false);
    if !srf.is_done() {
        return Ok(None);
    }
    let roots = srf.root()?;
    let (u0, v0) = (roots[1], roots[2]);
    let uquad = if is_u { 0.0 } else { roots[3] };
    let vquad = if is_u { roots[3] } else { 0.0 };
    let pquad = q_surf.value(uquad, vquad)?;
    let p0 = p_surf.value(u0, v0)?;
    let mut added = PntOn2S::new();
    set_ordered(&mut added, &mid(&p0, &pquad), uquad, vquad, u0, v0, reversed);
    adjust_point_and_vertex(ref_pt, &periods, &mut added, None);
    Ok(Some(added))
}

/// ProcessSphere: U on the sphere at its pole; returns (U, iso chosen). Never fails in OCCT.
pub fn process_sphere(pt_iso: &PntOn2S, du: &Vec3, dv: &Vec3, reversed: bool, vquad: f64) -> (f64, bool) {
    let mut v1 = Vec2d::new(0.0, 0.0);
    if du.z().abs() < precision::p_confusion() && dv.z().abs() < precision::p_confusion() {
        let (uiso, _) = if reversed { pt_iso.parameters_on_s2() } else { pt_iso.parameters_on_s1() };
        return (uiso, true);
    }
    if du.z().abs() > dv.z().abs() {
        let dus_dvs = dv.z() / du.z();
        v1.set_coord(du.x() * dus_dvs - dv.x(), du.y() * dus_dvs - dv.y());
    } else {
        let dvs_dus = du.z() / dv.z();
        v1.set_coord(dv.x() * dvs_dus - du.x(), dv.y() * dvs_dus - du.y());
    }
    // Release OCCT does not check the null vector (No_Exception): Normalize divides by 0.
    let m = v1.magnitude();
    v1 = Vec2d::new(v1.x() / m, v1.y() / m);
    let u = if v1.x().abs() > v1.y().abs() { v1.y().asin().copysign(vquad) } else { v1.x().acos().copysign(vquad) };
    (u, false)
}

/// ProcessCone: U on the cone at its apex from the tangents to the intersection line; `uquad` is kept when no
/// tangent is found and the iso point's U is not used. Returns (U, iso chosen).
pub fn process_cone(pt_iso: &PntOn2S, du: &Vec3, dv: &Vec3, cone: &Cone, reversed: bool, uquad: f64) -> (f64, bool) {
    let mut uquad = uquad;
    let mut iso = false;
    let tg_plane_z = du.crossed(dv).xyz();
    let sq_mod_tg = tg_plane_z.square_modulus();
    if sq_mod_tg < precision::square_confusion() {
        iso = true;
    }
    let mut tg = [XYZ::default(); 2];
    let nb = if !iso { get_tangent_to_int_line_for_cone(cone.semi_angle(), &tg_plane_z.divided(sq_mod_tg.sqrt()), &mut tg) } else { 0 };
    if nb == 0 {
        iso = true;
    } else {
        let period = PI + PI;
        let (uiso, _) = if reversed { pt_iso.parameters_on_s2() } else { pt_iso.parameters_on_s1() };
        let uiso = in_period(uiso, 0.0, period);
        let mut min_delta = REAL_LAST;
        for t in tg.iter().take(nb as usize) {
            let mut vcs = Vec2d::new(t.x(), t.y());
            let sq = vcs.square_magnitude();
            if sq < precision::square_confusion() {
                iso = true;
                break;
            }
            vcs.divide(sq.sqrt());
            let mut uq = if vcs.x().abs() < vcs.y().abs() { vcs.x().abs().acos() } else { vcs.y().abs().asin() };
            if vcs.y() < 0.0 {
                if vcs.x() > 0.0 {
                    uq = -uq;
                } else {
                    uq += PI;
                }
            } else if vcs.x() < 0.0 {
                uq = PI - uq;
            }
            uq = in_period(uq, 0.0, period);
            let mut delta = (uq - uiso).abs();
            if delta > PI {
                delta = period - delta;
            }
            if delta < min_delta {
                min_delta = delta;
                uquad = uq;
            }
        }
    }
    if iso {
        let (uiso, _) = if reversed { pt_iso.parameters_on_s2() } else { pt_iso.parameters_on_s1() };
        return (uiso, true);
    }
    (uquad, false)
}

/// GetTangentToIntLineForCone: the (up to 2) tangents at the apex of the intersection of the cone with the plane
/// of normal `pln_normal` through it; returns their number.
pub fn get_tangent_to_int_line_for_cone(semi_angle: f64, pln_normal: &XYZ, result: &mut [XYZ; 2]) -> i32 {
    let null_tol = epsilon(1.0);
    let tan_a = semi_angle.tan();
    let a = pln_normal.z() / tan_a - pln_normal.x();
    let b = pln_normal.y();
    let c = pln_normal.z() / tan_a + pln_normal.x();
    if a.abs() < null_tol {
        if b.abs() > null_tol {
            result[0] = get_tangent(semi_angle, -c / (b + b));
            return 1;
        }
        return 0;
    }
    let mut discr = pln_normal.z() / occt_libm::sin(semi_angle);
    discr = 1.0 - discr * discr;
    if discr.abs() < null_tol {
        result[0] = get_tangent(semi_angle, -b / a);
        1
    } else if discr > 0.0 {
        let rd = discr.sqrt();
        result[0] = get_tangent(semi_angle, (-b + rd) / a);
        result[1] = get_tangent(semi_angle, (-b - rd) / a);
        2
    } else {
        0
    }
}

/// AddSingularPole: the pole of the sphere or the apex of the cone `q_surf` as an intersection point; `vertex`
/// may be updated. Err(TypeMismatch) for other quadrics (OCCT throws Standard_TypeMismatch).
pub fn add_singular_pole(
    q_surf: &Surface,
    p_surf: &Surface,
    pt_iso: &PntOn2S,
    vertex: &mut Point,
    reversed: bool,
    req_ref_check: bool,
) -> Result<Option<PntOn2S>> {
    let (a, b, c, d) = vertex.parameters();
    let (u0, v0, mut vquad) = if reversed { (a, b, d) } else { (c, d, b) };
    let mut uquad = 0.0;
    let qtype = q_surf.get_type()?;
    if qtype == SurfaceType::Sphere {
        vquad = FRAC_PI_2.copysign(vquad);
    } else if qtype == SurfaceType::Cone {
        let co = q_surf.cone()?;
        vquad = -co.ref_radius() / occt_libm::sin(co.semi_angle());
    } else {
        return Err(Error::TypeMismatch("IntPatch_SpecialPoints::AddSingularPole(), Unsupported quadric with Pole"));
    }
    let pquad = q_surf.d0(uquad, vquad)?;
    let tol = vertex.tolerance();
    if req_ref_check && pquad.square_distance(vertex.value()) >= tol * tol {
        return Ok(None);
    }
    let Some((p0, pu, pv)) = is_point_on_surface(p_surf, &pquad, tol, u0, v0)? else {
        return Ok(None);
    };
    let (u0, v0) = (pu, pv);
    let mut added = PntOn2S::new();
    let pm = mid(&p0, &pquad);
    set_ordered(&mut added, &pm, uquad, vquad, u0, v0, reversed);
    let is_same = added.is_same(vertex.pnt_on_2s(), precision::confusion(), -1.0);
    let d1 = p_surf.d1(u0, v0)?;
    let (mut vdu, mut vdv) = (d1.d1u, d1.d1v);
    let mut tr = Trsf::new();
    let pos = if qtype == SurfaceType::Sphere { *q_surf.sphere()?.position() } else { *q_surf.cone()?.position() };
    tr.set_transformation_to(&pos);
    vdu.transform(&tr);
    vdv.transform(&tr);
    let iso;
    if qtype == SurfaceType::Sphere {
        (uquad, iso) = process_sphere(pt_iso, &vdu, &vdv, reversed, vquad);
    } else {
        (uquad, iso) = process_cone(pt_iso, &vdu, &vdv, &q_surf.cone()?, reversed, uquad);
    }
    set_ordered(&mut added, &pm, uquad, vquad, u0, v0, reversed);
    if is_same {
        vertex.set_pnt_on_2s(&added);
        return Ok(Some(added));
    }
    if !iso {
        let periods = if reversed { set_period(p_surf, q_surf)? } else { set_period(q_surf, p_surf)? };
        let refp = *vertex.pnt_on_2s();
        adjust_point_and_vertex(&refp, &periods, &mut added, None);
    } else {
        vertex.set_pnt_on_2s(&added);
    }
    Ok(Some(added))
}

/// ContinueAfterSpecialPoint: corrects `new_point` (in/out) to continue the line after the special point already
/// added; false when nothing is to be done.
pub fn continue_after_special_point(
    q_surf: &Surface,
    p_surf: &Surface,
    ref_pt: &PntOn2S,
    sp_type: SpecPntType,
    tol2d: f64,
    new_point: &mut PntOn2S,
    reversed: bool,
) -> Result<bool> {
    if sp_type == SpecPntType::None {
        return Ok(false);
    }
    if new_point.is_same(ref_pt, precision::confusion(), tol2d) {
        return Ok(false);
    }
    if sp_type == SpecPntType::Pole && q_surf.get_type()? == SurfaceType::Cone {
        let (a, b, c, d) = new_point.parameters();
        let (u0, v0, uquad, vquad) = if reversed { (a, b, c, d) } else { (c, d, a, b) };
        let d1 = p_surf.d1(u0, v0)?;
        let (mut vdu, mut vdv) = (d1.d1u, d1.d1v);
        let cone = q_surf.cone()?;
        let mut tr = Trsf::new();
        tr.set_transformation_to(cone.position());
        vdu.transform(&tr);
        vdv.transform(&tr);
        let (uq, _) = process_cone(ref_pt, &vdu, &vdv, &cone, reversed, uquad);
        new_point.set_value_uv(!reversed, uq, vquad);
    }
    let period = if sp_type == SpecPntType::Pole { FRAC_PI_2 } else { 2.0 * PI };
    let up = if p_surf.is_u_periodic()? { p_surf.u_period()? } else { 0.0 };
    let uq = if q_surf.is_u_periodic()? { period } else { 0.0 };
    let vp = if p_surf.is_v_periodic()? { p_surf.v_period()? } else { 0.0 };
    let vq = if q_surf.is_v_periodic()? { period } else { 0.0 };
    let periods =
        [if reversed { up } else { uq }, if reversed { vp } else { vq }, if reversed { uq } else { up }, if reversed { vq } else { vp }];
    adjust_point_and_vertex(ref_pt, &periods, new_point, None);
    Ok(true)
}

/// AdjustPointAndVertex: moves the parameters of `new_point` by whole periods to within half a period of
/// `ref_point`'s, and copies them to `vertex`.
pub fn adjust_point_and_vertex(ref_point: &PntOn2S, periods: &[f64; 4], new_point: &mut PntOn2S, vertex: Option<&mut Point>) {
    let (a, b, c, d) = new_point.parameters();
    let mut par = [a, b, c, d];
    for i in 0..4 {
        if periods[i] == 0.0 {
            continue;
        }
        let period = periods[i];
        let half = 0.5 * periods[i];
        let (r0, r1) = if i < 2 { ref_point.parameters_on_s1() } else { ref_point.parameters_on_s2() };
        let rp = if i % 2 == 0 { r0 } else { r1 };
        let mut delta = rp - par[i];
        let incr = period.copysign(delta);
        while delta > half || delta < -half {
            par[i] += incr;
            delta = rp - par[i];
        }
    }
    if let Some(v) = vertex {
        v.set_parameters(par[0], par[1], par[2], par[3]);
    }
    new_point.set_params(par[0], par[1], par[2], par[3]);
}
