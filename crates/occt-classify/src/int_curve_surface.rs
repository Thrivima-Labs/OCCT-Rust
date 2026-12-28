//! IntCurveSurface_HInter::Perform(curve, surface) for a straight line (an unbounded Geom_Line in a
//! GeomAdaptor_Curve) against a face's BRepAdaptor_Surface, the call IntCurvesFace_Intersector makes for analytic
//! and free-form surfaces: IntCurveSurface_Inter.pxx (Perform, PerformBounds, PerformConicSurfLine, AppendIntAna) and
//! IntCurveSurface_InterUtils.pxx (ProcessIntAna, ProcessLinTorus, ComputeAppendPoint, ComputeTransitions,
//! ComputeParamsOnQuadric, DecomposeSurfaceIntervals, ClampUVParameters), with IntCurveSurface_Intersection::Append.
//!
//! Planes, cylinders, spheres, tori and cones (not near-flat ones) are solved with IntAna. Non-analytic surfaces
//! (BSpline, Bezier, Extrusion, Revolution, Offset, Other), near-flat cones, and torus fallback use a UV polyhedron
//! with Möller–Trumbore ray-triangle search and damped 3×3 Newton-Raphson / LM refinement.

use occt_bnd::BndBox;
use occt_geom::{Shape as Cont, SurfaceType};
use occt_gp::{elclib, elslib, precision, Circ, Dir, Lin, Pnt, Vec3};
use occt_intana::{IntConicQuad, IntLinTorus, Quadric};
use std::f64::consts::PI;

use crate::util::{BRepAdaptorSurface, REAL_LAST};
use crate::{Error, Result};

const THE_TOLTANGENCY: f64 = 0.00000001;
const THE_TOLERANCE_ANGULAIRE: f64 = 1.0e-12;
const THE_TOLERANCE: f64 = 0.00000001;

/// The conics the analytic paths take: an unbounded Geom_Line, or a Geom_Circle over [0, 2 PI] (both in a
/// GeomAdaptor_Curve).
#[derive(Clone, Copy, Debug)]
enum Conic<'a> {
    Line(&'a Lin),
    Circle(&'a Circ),
}

impl Conic<'_> {
    fn value(&self, w: f64) -> Pnt {
        match self {
            Conic::Line(l) => elclib::value_lin(w, l),
            Conic::Circle(c) => elclib::circle_value(w, c.position(), c.radius()),
        }
    }

    fn d1(&self, w: f64) -> Vec3 {
        match self {
            Conic::Line(l) => elclib::line_d1(w, l.position()).1,
            Conic::Circle(c) => elclib::circle_d1(w, c.position(), c.radius()).1,
        }
    }
}


/// IntCurveSurface_TransitionOnCurve
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TransitionOnCurve {
    Tangent,
    In,
    Out,
}

/// IntCurveSurface_IntersectionPoint
#[derive(Clone, Copy, Debug)]
pub struct CSPoint {
    pub p: Pnt,
    pub u: f64,
    pub v: f64,
    pub w: f64,
    pub trans: TransitionOnCurve,
}

/// IntCurveSurface_HInter (the line case).
#[derive(Clone, Debug, Default)]
pub struct LineSurfInter {
    pub done: bool,
    pub parallel: bool,
    pub points: Vec<CSPoint>,
}

#[inline]
fn param_equal(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-8
}

impl LineSurfInter {
    /// IntCurveSurface_Intersection::Append(Point): skips a point equal in (u, v, w) and transition to a kept one.
    fn append(&mut self, p: CSPoint) {
        for q in &self.points {
            if param_equal(p.u, q.u) && param_equal(p.v, q.v) && param_equal(p.w, q.w) && p.trans == q.trans {
                return;
            }
        }
        self.points.push(p);
    }

    /// Perform(curve, surface) with the curve an unbounded line.
    pub fn perform(line: &Lin, s: &BRepAdaptorSurface) -> Result<LineSurfInter> {
        let mut me = LineSurfInter { done: true, ..Default::default() };
        // DecomposeSurfaceIntervals: the elementary surfaces have one C2 interval.
        let (mut u1, mut u2, mut v1, mut v2) =
            (s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter());
        // ClampUVParameters (the bounds only feed the polyhedral path).
        const LIM: f64 = 1.0e50;
        if u1 < -LIM {
            u1 = -LIM;
        }
        if u2 > LIM {
            u2 = LIM;
        }
        if v1 < -LIM {
            v1 = -LIM;
        }
        if v2 > LIM {
            v2 = LIM;
        }
        let _ = (u1, u2, v1, v2);
        match s.get_type() {
            SurfaceType::Plane => {
                let ana = IntConicQuad::lin_pln(line, &s.plane()?, THE_TOLERANCE_ANGULAIRE, 0.0, 0.0);
                me.append_int_ana(line, s, &ana)?;
            }
            SurfaceType::Cylinder => {
                let cyl = s.cylinder()?;
                let loc = cyl.location();
                if loc.x().abs().max(loc.y().abs()).max(loc.z().abs()) > 1.0e3 {
                    let shift = Vec3::new(-loc.x(), -loc.y(), -loc.z());
                    let l_loc = line.translated(&shift);
                    let cyl_loc = cyl.translated(&shift);
                    let ana = IntConicQuad::lin_quadric(&l_loc, &Quadric::from_cylinder(&cyl_loc));
                    me.append_int_ana_shifted(line, s, &ana)?;
                } else {
                    let ana = IntConicQuad::lin_quadric(line, &Quadric::from_cylinder(&cyl));
                    me.append_int_ana(line, s, &ana)?;
                }
            }
            SurfaceType::Sphere => {
                let sph = s.sphere()?;
                let loc = sph.location();
                if loc.x().abs().max(loc.y().abs()).max(loc.z().abs()) > 1.0e3 {
                    let shift = Vec3::new(-loc.x(), -loc.y(), -loc.z());
                    let l_loc = line.translated(&shift);
                    let sph_loc = sph.translated(&shift);
                    let ana = IntConicQuad::lin_quadric(&l_loc, &Quadric::from_sphere(&sph_loc));
                    me.append_int_ana_shifted(line, s, &ana)?;
                } else {
                    let ana = IntConicQuad::lin_quadric(line, &Quadric::from_sphere(&sph));
                    me.append_int_ana(line, s, &ana)?;
                }
            }
            SurfaceType::Torus => {
                let it = IntLinTorus::new(line, &s.torus()?);
                if !it.is_done() {
                    let poly = SurfacePolyhedron::build(s)?;
                    return poly.intersect_line(line, s, -REAL_LAST, REAL_LAST);
                }
                let mut pts = Vec::new();
                for i in 1..=it.nb_points()? {
                    let w = it.param_on_line(i)?;
                    let (fi, theta) = it.param_on_torus(i)?;
                    if let Some(p) = compute_append_point(line, w, s, fi, theta)? {
                        pts.push(p);
                    }
                }
                for p in pts {
                    me.append(p);
                }
            }
            SurfaceType::Cone => {
                let correction = 1.0e5 * precision::angular();
                let cn = s.cone()?;
                if cn.semi_angle().abs() < PI / 2.0 - correction {
                    let loc = cn.location();
                    if loc.x().abs().max(loc.y().abs()).max(loc.z().abs()) > 1.0e3 {
                        let shift = Vec3::new(-loc.x(), -loc.y(), -loc.z());
                        let l_loc = line.translated(&shift);
                        let cn_loc = cn.translated(&shift);
                        let ana = IntConicQuad::lin_quadric(&l_loc, &Quadric::from_cone(&cn_loc));
                        me.append_int_ana_shifted(line, s, &ana)?;
                    } else {
                        let ana = IntConicQuad::lin_quadric(line, &Quadric::from_cone(&cn));
                        me.append_int_ana(line, s, &ana)?;
                    }
                } else {
                    let poly = SurfacePolyhedron::build(s)?;
                    return poly.intersect_line(line, s, -REAL_LAST, REAL_LAST);
                }
            }
            _ => {
                let poly = SurfacePolyhedron::build(s)?;
                return poly.intersect_line(line, s, -REAL_LAST, REAL_LAST);
            }
        }
        Ok(me)
    }

    /// Perform(curve, surface) with the curve a Geom_Circle: PerformConicSurfCircle. Planes, cylinders, cones and
    /// spheres go through IntAna_IntConicQuad; OCCT's polygon / polyhedron interference for the other surfaces is
    /// not ported.
    pub fn perform_circle(circ: &Circ, s: &BRepAdaptorSurface) -> Result<LineSurfInter> {
        let mut me = LineSurfInter { done: true, ..Default::default() };
        let c = Conic::Circle(circ);
        let ana = match s.get_type() {
            SurfaceType::Plane => IntConicQuad::circ_pln(circ, &s.plane()?, THE_TOLERANCE_ANGULAIRE, THE_TOLERANCE),
            SurfaceType::Cylinder => IntConicQuad::circ_quadric(circ, &Quadric::from_cylinder(&s.cylinder()?)),
            SurfaceType::Cone => IntConicQuad::circ_quadric(circ, &Quadric::from_cone(&s.cone()?)),
            SurfaceType::Sphere => IntConicQuad::circ_quadric(circ, &Quadric::from_sphere(&s.sphere()?)),
            _ => {
                return Err(Error::NotImplemented(
                    "IntCurveSurface: a circle against a surface other than a plane, cylinder, cone or sphere",
                ))
            }
        };
        me.append_int_ana_conic(c, s, &ana, false)?;
        Ok(me)
    }

    /// AppendIntAna with ProcessIntAna.
    fn append_int_ana(&mut self, line: &Lin, s: &BRepAdaptorSurface, ana: &IntConicQuad) -> Result<()> {
        self.append_int_ana_conic(Conic::Line(line), s, ana, false)
    }

    /// AppendIntAna when `ana` was solved in a translated local frame: reconstruct global 3D points via `line(w)`.
    fn append_int_ana_shifted(&mut self, line: &Lin, s: &BRepAdaptorSurface, ana: &IntConicQuad) -> Result<()> {
        self.append_int_ana_conic(Conic::Line(line), s, ana, true)
    }

    fn append_int_ana_conic(
        &mut self,
        c: Conic<'_>,
        s: &BRepAdaptorSurface,
        ana: &IntConicQuad,
        shifted: bool,
    ) -> Result<()> {
        if !ana.is_done() {
            return Ok(());
        }
        if ana.is_in_quadric()? || ana.is_parallel()? {
            self.parallel = true;
            return Ok(());
        }
        let mut pts = Vec::new();
        for i in 1..=ana.nb_points()? {
            let w = ana.param_on_conic(i)?;
            let p = if shifted { c.value(w) } else { *ana.point(i)? };
            let (u, v) = params_on_quadric(s, &p)?;
            if let Some(pt) = compute_append_point_conic(c, w, s, u, v)? {
                pts.push(pt);
            }
        }
        for p in pts {
            self.append(p);
        }
        Ok(())
    }
}

/// ComputeParamsOnQuadric
fn params_on_quadric(s: &BRepAdaptorSurface, p: &Pnt) -> Result<(f64, f64)> {
    Ok(match s.get_type() {
        SurfaceType::Plane => elslib::parameters_pln(&s.plane()?, p),
        SurfaceType::Cylinder => elslib::parameters_cylinder(&s.cylinder()?, p),
        SurfaceType::Cone => elslib::parameters_cone(&s.cone()?, p),
        SurfaceType::Sphere => elslib::parameters_sphere(&s.sphere()?, p),
        // OCCT leaves u, v uninitialised here; no caller reaches it.
        _ => (0.0, 0.0),
    })
}

/// ComputeAppendPoint for the unbounded line.
fn compute_append_point(line: &Lin, lw: f64, s: &BRepAdaptorSurface, su: f64, sv: f64) -> Result<Option<CSPoint>> {
    compute_append_point_conic(Conic::Line(line), lw, s, su, sv)
}

/// ComputeAppendPoint
fn compute_append_point_conic(
    c: Conic<'_>,
    lw: f64,
    s: &BRepAdaptorSurface,
    su: f64,
    sv: f64,
) -> Result<Option<CSPoint>> {
    let (w0, w1) = match c {
        Conic::Line(_) => (-precision::infinite(), precision::infinite()),
        Conic::Circle(_) => (0.0, 2.0 * PI),
    };
    let u0 = s.first_u_parameter();
    let u1 = s.last_u_parameter();
    let v0 = s.first_v_parameter();
    let v1 = s.last_v_parameter();
    let (mut w, mut u, mut v) = (lw, su, sv);
    if let Conic::Circle(_) = c {
        w = elclib::in_period(w, w0, w0 + 2.0 * PI);
    }
    if (w0 - w) >= THE_TOLTANGENCY || (w - w1) >= THE_TOLTANGENCY {
        return Ok(None);
    }
    let st = s.get_type();
    if s.is_u_periodic() || st == SurfaceType::Cylinder || st == SurfaceType::Cone || st == SurfaceType::Sphere {
        u = elclib::in_period(u, u0, u0 + s.u_period()?);
    }
    if s.is_v_periodic() {
        v = elclib::in_period(v, v0, v0 + s.v_period()?);
    }
    if (u0 - u) >= THE_TOLTANGENCY || (u - u1) >= THE_TOLTANGENCY {
        return Ok(None);
    }
    if (v0 - v) >= THE_TOLTANGENCY || (v - v1) >= THE_TOLTANGENCY {
        return Ok(None);
    }
    let trans = compute_transitions(c, w, s, u, v)?;
    let p = c.value(w);
    Ok(Some(CSPoint { p, u, v, w, trans }))
}

fn scale_direction(v: &mut Vec3) -> bool {
    let scale = v.x().abs().max(v.y().abs()).max(v.z().abs());
    if scale == 0.0 {
        return false;
    }
    *v = Vec3::new(v.x() / scale, v.y() / scale, v.z() / scale);
    true
}

/// ComputeTransitions
fn compute_transitions(c: Conic<'_>, w: f64, s: &BRepAdaptorSurface, u: f64, v: f64) -> Result<TransitionOnCurve> {
    let (_, mut d1u, mut d1v) = s.d1(u, v)?;
    if !scale_direction(&mut d1u) || !scale_direction(&mut d1v) {
        return Ok(TransitionOnCurve::Tangent);
    }
    let mut nsurf = d1u.crossed(&d1v);
    let mut dc = c.d1(w);
    if scale_direction(&mut nsurf) && scale_direction(&mut dc) {
        let dot = nsurf.dot(&dc);
        let sq_tol =
            THE_TOLERANCE_ANGULAIRE * THE_TOLERANCE_ANGULAIRE * nsurf.square_magnitude() * dc.square_magnitude();
        if dot * dot > sq_tol {
            Ok(if dot < 0.0 { TransitionOnCurve::In } else { TransitionOnCurve::Out })
        } else {
            Ok(TransitionOnCurve::Tangent)
        }
    } else {
        Ok(TransitionOnCurve::Tangent)
    }
}

// ------------------------------------------------------------------------------------------ UV Polyhedron + Newton-Raphson

#[derive(Clone, Debug)]
struct BvhNode {
    bbox: [f64; 6],
    /// If `right == 0`, this is a leaf with cell ranges encoded in `i0..i1`, `j0..j1`.
    /// Otherwise `left` and `right` are child node indices in `bvh`.
    left: u32,
    right: u32,
    i0: u16,
    i1: u16,
    j0: u16,
    j1: u16,
}

/// Cached UV-grid polyhedron for non-analytic surfaces (BSpline, Bezier, Extrusion, Revolution, Offset, Other),
/// supporting O(log N) 2D BVH AABB rejection, per-cell local deflection, Möller–Trumbore ray-triangle seeding,
/// and cell-bounded damped 3×3 Newton-Raphson (with 2×2 LM fallback near singular/tangent hits).
#[derive(Clone, Debug)]
pub struct SurfacePolyhedron {
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
    us: Vec<f64>,
    vs: Vec<f64>,
    pts: Vec<Pnt>,
    cell_defl: Vec<f64>,
    bvh: Vec<BvhNode>,
    bbox: [f64; 6],
    defl: f64,
    empty: bool,
}

impl SurfacePolyhedron {
    /// Build a UV polyhedron over the face/surface finite UV domain.
    pub fn build(s: &BRepAdaptorSurface) -> Result<SurfacePolyhedron> {
        let (mut u1, mut u2, mut v1, mut v2) =
            (s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter());
        if precision::is_infinite(u1)
            || precision::is_infinite(u2)
            || precision::is_infinite(v1)
            || precision::is_infinite(v2)
            || u1.abs() >= 1.0e10
            || u2.abs() >= 1.0e10
            || v1.abs() >= 1.0e10
            || v2.abs() >= 1.0e10
        {
            if let Ok((fu1, fu2, fv1, fv2)) = occt_bnd::brep_bnd_lib::uv_bounds(s.face()) {
                if precision::is_infinite(u1) || u1.abs() >= 1.0e10 {
                    u1 = fu1;
                }
                if precision::is_infinite(u2) || u2.abs() >= 1.0e10 {
                    u2 = fu2;
                }
                if precision::is_infinite(v1) || v1.abs() >= 1.0e10 {
                    v1 = fv1;
                }
                if precision::is_infinite(v2) || v2.abs() >= 1.0e10 {
                    v2 = fv2;
                }
            }
        }
        let clamp_fin = |x: f64, fallback: f64| -> f64 {
            if !x.is_finite() || precision::is_infinite(x) || x.abs() >= 1.0e10 {
                fallback
            } else {
                x
            }
        };
        u1 = clamp_fin(u1, -1.0e4);
        u2 = clamp_fin(u2, 1.0e4);
        v1 = clamp_fin(v1, -1.0e4);
        v2 = clamp_fin(v2, 1.0e4);

        if !(u2 > u1 && v2 > v1) {
            return Ok(SurfacePolyhedron {
                u1,
                u2,
                v1,
                v2,
                us: Vec::new(),
                vs: Vec::new(),
                pts: Vec::new(),
                cell_defl: Vec::new(),
                bvh: Vec::new(),
                bbox: [0.0; 6],
                defl: 0.0,
                empty: true,
            });
        }

        let st = s.get_type();
        let surf = s.surface();
        let u_deg = surf.u_degree().unwrap_or(3).max(1) as usize;
        let v_deg = surf.v_degree().unwrap_or(3).max(1) as usize;

        let mut us = match st {
            SurfaceType::SurfaceOfRevolution => {
                let n = (((u2 - u1) / (PI / 8.0)).ceil() as usize).clamp(12, 32);
                uniform_grid(u1, u2, n)
            }
            SurfaceType::SurfaceOfExtrusion => build_axis_grid(u1, u2, surf.u_intervals(Cont::C2).ok(), 3, 20),
            SurfaceType::BSplineSurface | SurfaceType::BezierSurface => {
                build_axis_grid(u1, u2, surf.u_intervals(Cont::CN).ok(), u_deg, 16)
            }
            _ => build_axis_grid(u1, u2, surf.u_intervals(Cont::C2).ok(), 3, 18),
        };
        let mut vs = match st {
            SurfaceType::SurfaceOfExtrusion => uniform_grid(v1, v2, 4),
            SurfaceType::BSplineSurface | SurfaceType::BezierSurface => {
                build_axis_grid(v1, v2, surf.v_intervals(Cont::CN).ok(), v_deg, 16)
            }
            _ => build_axis_grid(v1, v2, surf.v_intervals(Cont::C2).ok(), 3, 16),
        };

        let umid = 0.5 * (u1 + u2);
        let vmid = 0.5 * (v1 + v2);
        let eval_grid = |us: &[f64], vs: &[f64]| -> Result<Vec<Pnt>> {
            let mut pts = Vec::with_capacity(us.len() * vs.len());
            for &u in us {
                for &v in vs {
                    let p = match s.value(u, v) {
                        Ok(p) => p,
                        Err(_) => {
                            let un = u + (umid - u) * 1e-6;
                            let vn = v + (vmid - v) * 1e-6;
                            s.value(un, vn)?
                        }
                    };
                    pts.push(p);
                }
            }
            Ok(pts)
        };

        let mut pts = eval_grid(&us, &vs)?;

        // Adaptively refine U or V if consecutive chord turning angles exceed ~18° (e.g. heavily
        // twisted swept B-spline surfaces with many revolutions along V).
        const MAX_ADAPT_AXIS: usize = 1024;
        const MAX_GRID_PTS: usize = 40_000;
        const COS_TURN_LIMIT: f64 = 0.95; // ~18.2 degrees
        for _ in 0..5 {
            let nu = us.len();
            let nv = vs.len();
            let mut min_cos_u = 1.0f64;
            let mut min_cos_v = 1.0f64;
            for i in 1..nu.saturating_sub(1) {
                for j in 0..nv {
                    let a = pts[(i - 1) * nv + j];
                    let m = pts[i * nv + j];
                    let b = pts[(i + 1) * nv + j];
                    let v0 = Vec3::from_points(&a, &m);
                    let v1 = Vec3::from_points(&m, &b);
                    let n0 = v0.square_magnitude();
                    let n1 = v1.square_magnitude();
                    if n0 > 1e-20 && n1 > 1e-20 {
                        let c = v0.dot(&v1) / (n0 * n1).sqrt();
                        if c < min_cos_u {
                            min_cos_u = c;
                        }
                    }
                }
            }
            for i in 0..nu {
                for j in 1..nv.saturating_sub(1) {
                    let a = pts[i * nv + (j - 1)];
                    let m = pts[i * nv + j];
                    let b = pts[i * nv + (j + 1)];
                    let v0 = Vec3::from_points(&a, &m);
                    let v1 = Vec3::from_points(&m, &b);
                    let n0 = v0.square_magnitude();
                    let n1 = v1.square_magnitude();
                    if n0 > 1e-20 && n1 > 1e-20 {
                        let c = v0.dot(&v1) / (n0 * n1).sqrt();
                        if c < min_cos_v {
                            min_cos_v = c;
                        }
                    }
                }
            }
            let refine_u = min_cos_u < COS_TURN_LIMIT
                && nu < MAX_ADAPT_AXIS
                && (2 * nu - 1) * nv <= MAX_GRID_PTS;
            let refine_v = min_cos_v < COS_TURN_LIMIT
                && nv < MAX_ADAPT_AXIS
                && nu * (2 * nv - 1) <= MAX_GRID_PTS;
            if !refine_u && !refine_v {
                break;
            }
            if refine_u && (!refine_v || min_cos_u <= min_cos_v) {
                us = subdivide_axis(&us, MAX_ADAPT_AXIS);
            } else {
                vs = subdivide_axis(&vs, MAX_ADAPT_AXIS);
            }
            pts = eval_grid(&us, &vs)?;
        }

        let nu = us.len();
        let nv = vs.len();
        let mut xmin = f64::INFINITY;
        let mut ymin = f64::INFINITY;
        let mut zmin = f64::INFINITY;
        let mut xmax = f64::NEG_INFINITY;
        let mut ymax = f64::NEG_INFINITY;
        let mut zmax = f64::NEG_INFINITY;
        for p in &pts {
            xmin = xmin.min(p.x());
            ymin = ymin.min(p.y());
            zmin = zmin.min(p.z());
            xmax = xmax.max(p.x());
            ymax = ymax.max(p.y());
            zmax = zmax.max(p.z());
        }

        // Per-vertex chordal sag from discrete second differences (zero extra surface evaluations).
        let mut v_sag = vec![0.0f64; nu * nv];
        let mut max_sag = 0.0f64;
        for i in 1..nu.saturating_sub(1) {
            for j in 0..nv {
                let a = pts[(i - 1) * nv + j];
                let m = pts[i * nv + j];
                let b = pts[(i + 1) * nv + j];
                let mx = 0.5 * (a.x() + b.x()) - m.x();
                let my = 0.5 * (a.y() + b.y()) - m.y();
                let mz = 0.5 * (a.z() + b.z()) - m.z();
                let sag = 0.5 * (mx * mx + my * my + mz * mz).sqrt();
                let idx = i * nv + j;
                if sag > v_sag[idx] {
                    v_sag[idx] = sag;
                }
                if sag > max_sag {
                    max_sag = sag;
                }
            }
        }
        for i in 0..nu {
            for j in 1..nv.saturating_sub(1) {
                let a = pts[i * nv + (j - 1)];
                let m = pts[i * nv + j];
                let b = pts[i * nv + (j + 1)];
                let mx = 0.5 * (a.x() + b.x()) - m.x();
                let my = 0.5 * (a.y() + b.y()) - m.y();
                let mz = 0.5 * (a.z() + b.z()) - m.z();
                let sag = 0.5 * (mx * mx + my * my + mz * mz).sqrt();
                let idx = i * nv + j;
                if sag > v_sag[idx] {
                    v_sag[idx] = sag;
                }
                if sag > max_sag {
                    max_sag = sag;
                }
            }
        }
        let diag = ((xmax - xmin).powi(2) + (ymax - ymin).powi(2) + (zmax - zmin).powi(2)).sqrt();
        let defl = (max_sag * 1.5).max(1e-4 * diag.max(1.0)).max(1e-4);
        let bbox = [xmin - defl, ymin - defl, zmin - defl, xmax + defl, ymax + defl, zmax + defl];

        let ncu = nu - 1;
        let ncv = nv - 1;
        let mut cell_defl = vec![0.0f64; ncu * ncv];
        let min_defl = (1e-5 * diag.max(1.0)).max(1e-5);
        for i in 0..ncu {
            for j in 0..ncv {
                let s00 = v_sag[i * nv + j];
                let s10 = v_sag[(i + 1) * nv + j];
                let s01 = v_sag[i * nv + j + 1];
                let s11 = v_sag[(i + 1) * nv + j + 1];
                let local_sag = s00.max(s10).max(s01).max(s11);
                let p00 = pts[i * nv + j];
                let p11 = pts[(i + 1) * nv + j + 1];
                let cdiag = p00.distance(&p11);
                cell_defl[i * ncv + j] = (local_sag * 1.5).max(1e-4 * cdiag).max(min_defl);
            }
        }

        let mut bvh = Vec::with_capacity(((ncu * ncv) / 2).max(1) * 2);
        build_bvh(&pts, &cell_defl, nv, ncv, 0, ncu, 0, ncv, &mut bvh);

        Ok(SurfacePolyhedron {
            u1,
            u2,
            v1,
            v2,
            us,
            vs,
            pts,
            cell_defl,
            bvh,
            bbox,
            defl,
            empty: false,
        })
    }

    /// Bounding box of the polyhedron (inflated by deflection), matching OCCT's `Bounding()`.
    pub fn bounding(&self) -> BndBox {
        let mut b = BndBox::default();
        if !self.empty {
            b.update(self.bbox[0], self.bbox[1], self.bbox[2], self.bbox[3], self.bbox[4], self.bbox[5]);
        }
        b
    }

    /// Intersect a line over `[par_min, par_max]` against this polyhedron and refine hits on `s`.
    pub fn intersect_line(
        &self,
        line: &Lin,
        s: &BRepAdaptorSurface,
        par_min: f64,
        par_max: f64,
    ) -> Result<LineSurfInter> {
        let mut me = LineSurfInter { done: true, ..Default::default() };
        if self.empty || self.bvh.is_empty() {
            return Ok(me);
        }

        let o = *line.location();
        let d = *line.direction();
        let dv = Vec3::from_dir(&d);
        let pad = (self.defl * 4.0 + 1.0).max(1.0);
        let t_lo = if par_min <= -1.0e100 { -REAL_LAST } else { par_min - pad };
        let t_hi = if par_max >= 1.0e100 { REAL_LAST } else { par_max + pad };

        if !ray_hits_aabb(&o, &d, &self.bvh[0].bbox, t_lo, t_hi) {
            return Ok(me);
        }

        let nv = self.vs.len();
        let ncv = nv - 1;
        // (u0, v0, w0, cell_du, cell_dv, cell_diag, is_hit)
        let mut seeds: Vec<(f64, f64, f64, f64, f64, f64, bool)> = Vec::new();
        let mut near_parallel = false;

        let mut stack = [0usize; 64];
        let mut sp = 1usize;
        stack[0] = 0;

        while sp > 0 {
            sp -= 1;
            let node = &self.bvh[stack[sp]];
            if node.right != 0 {
                let l = node.left as usize;
                let r = node.right as usize;
                if ray_hits_aabb(&o, &d, &self.bvh[l].bbox, t_lo, t_hi) {
                    stack[sp] = l;
                    sp += 1;
                }
                if ray_hits_aabb(&o, &d, &self.bvh[r].bbox, t_lo, t_hi) {
                    stack[sp] = r;
                    sp += 1;
                }
                continue;
            }

            let i0 = node.i0 as usize;
            let i1 = node.i1 as usize;
            let j0 = node.j0 as usize;
            let j1 = node.j1 as usize;
            for i in i0..i1 {
                let ua = self.us[i];
                let ub = self.us[i + 1];
                let cdu = ub - ua;
                for j in j0..j1 {
                    let p00 = self.pts[i * nv + j];
                    let p10 = self.pts[(i + 1) * nv + j];
                    let p01 = self.pts[i * nv + j + 1];
                    let p11 = self.pts[(i + 1) * nv + j + 1];
                    let cd = self.cell_defl[i * ncv + j];

                    let cbox = [
                        p00.x().min(p10.x()).min(p01.x()).min(p11.x()) - cd,
                        p00.y().min(p10.y()).min(p01.y()).min(p11.y()) - cd,
                        p00.z().min(p10.z()).min(p01.z()).min(p11.z()) - cd,
                        p00.x().max(p10.x()).max(p01.x()).max(p11.x()) + cd,
                        p00.y().max(p10.y()).max(p01.y()).max(p11.y()) + cd,
                        p00.z().max(p10.z()).max(p01.z()).max(p11.z()) + cd,
                    ];
                    if !ray_hits_aabb(&o, &d, &cbox, t_lo, t_hi) {
                        continue;
                    }

                    let va = self.vs[j];
                    let vb = self.vs[j + 1];
                    let cdv = vb - va;
                    let cell_diag = p00.distance(&p11).max(p10.distance(&p01));
                    let mut hit_cell = false;

                    // Tri 1: p00(ua,va), p10(ub,va), p11(ub,vb)
                    if let Some((t, a, b)) = moller_trumbore(&o, &dv, &p00, &p10, &p11, 1e-2, &mut near_parallel) {
                        if t >= t_lo && t <= t_hi {
                            let u0 = (ua + (a + b) * cdu).clamp(ua, ub);
                            let v0 = (va + b * cdv).clamp(va, vb);
                            seeds.push((u0, v0, t, cdu, cdv, cell_diag, true));
                            hit_cell = true;
                        }
                    }
                    // Tri 2: p00(ua,va), p11(ub,vb), p01(ua,vb)
                    if let Some((t, a, b)) = moller_trumbore(&o, &dv, &p00, &p11, &p01, 1e-2, &mut near_parallel) {
                        if t >= t_lo && t <= t_hi {
                            let u0 = (ua + a * cdu).clamp(ua, ub);
                            let v0 = (va + (a + b) * cdv).clamp(va, vb);
                            seeds.push((u0, v0, t, cdu, cdv, cell_diag, true));
                            hit_cell = true;
                        }
                    }
                    // The ray passes the quad without hitting it: the surface bulges out of the quad, so
                    // it may still hit that, or touch it. It is looked for from the quad's point nearest to
                    // the ray. From its middle the way is too far where a cell is long and narrow, such as
                    // along the crest of a thread that a ray enters at a shallow angle.
                    if !hit_cell {
                        let lerp = |a: &Pnt, b: &Pnt, x: f64| Pnt(a.xyz().multiplied(1.0 - x) + b.xyz().multiplied(x));
                        let nearest = |a: &Pnt, b: &Pnt| -> f64 {
                            let across = |v: Vec3| v - dv.multiplied(v.dot(&dv));
                            let (e, r) = (across(Vec3::from_points(a, b)), across(Vec3::from_points(a, &o)));
                            let l2 = e.square_magnitude();
                            if l2 > 1e-24 { (r.dot(&e) / l2).clamp(0.0, 1.0) } else { 0.5 }
                        };
                        let mut x = nearest(&lerp(&p00, &p01, 0.5), &lerp(&p10, &p11, 0.5));
                        let y = nearest(&lerp(&p00, &p10, x), &lerp(&p01, &p11, x));
                        x = nearest(&lerp(&p00, &p01, y), &lerp(&p10, &p11, y));
                        let near = lerp(&lerp(&p00, &p10, x), &lerp(&p01, &p11, x), y);
                        let rel = Vec3::from_points(&o, &near);
                        let w0 = rel.dot(&dv);
                        if w0 >= t_lo && w0 <= t_hi {
                            let perp2 = (rel.square_magnitude() - w0 * w0).max(0.0);
                            let reach = 0.55 * cell_diag + cd;
                            if perp2 <= reach * reach {
                                seeds.push((ua + x * cdu, va + y * cdv, w0, cdu, cdv, cell_diag, false));
                            }
                        }
                    }
                }
            }
        }

        let is_uper = s.is_u_periodic();
        let is_vper = s.is_v_periodic();
        let uper = if is_uper { s.u_period().unwrap_or(0.0) } else { 0.0 };
        let vper = if is_vper { s.v_period().unwrap_or(0.0) } else { 0.0 };
        let su0 = s.first_u_parameter();
        let sv0 = s.first_v_parameter();

        for (u0, v0, w0, cdu, cdv, cell_diag, is_hit) in seeds {
            if let Some((mut u, mut v, w, p)) = refine_line_surface(
                line,
                s,
                self.u1,
                self.u2,
                self.v1,
                self.v2,
                u0,
                v0,
                w0,
                cdu,
                cdv,
                cell_diag,
                is_hit,
            ) {
                if is_uper && uper > 0.0 {
                    u = elclib::in_period(u, su0, su0 + uper);
                }
                if is_vper && vper > 0.0 {
                    v = elclib::in_period(v, sv0, sv0 + vper);
                }
                // Check against surface bounds with tangency tolerance.
                if (self.u1 - u) >= THE_TOLTANGENCY
                    || (u - self.u2) >= THE_TOLTANGENCY
                    || (self.v1 - v) >= THE_TOLTANGENCY
                    || (v - self.v2) >= THE_TOLTANGENCY
                {
                    continue;
                }
                u = u.clamp(self.u1, self.u2);
                v = v.clamp(self.v1, self.v2);

                // Deduplicate hits that converged to the same intersection point.
                let dup = me.points.iter().any(|q| {
                    (q.w - w).abs() < 1e-6 && q.p.square_distance(&p) < 1e-10
                });
                if dup {
                    continue;
                }

                let trans = compute_transitions(Conic::Line(line), w, s, u, v)?;
                me.points.push(CSPoint { p, u, v, w, trans });
            }
        }

        if me.points.is_empty() && near_parallel {
            me.parallel = true;
        }
        Ok(me)
    }
}

fn build_bvh(
    pts: &[Pnt],
    cell_defl: &[f64],
    nv: usize,
    ncv: usize,
    i0: usize,
    i1: usize,
    j0: usize,
    j1: usize,
    nodes: &mut Vec<BvhNode>,
) -> usize {
    let idx = nodes.len();
    let ni = i1 - i0;
    let nj = j1 - j0;
    if ni * nj <= 4 {
        let mut b = [
            f64::INFINITY,
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        let mut max_cd = 0.0f64;
        for i in i0..i1 {
            for j in j0..j1 {
                let cd = cell_defl[i * ncv + j];
                if cd > max_cd {
                    max_cd = cd;
                }
            }
        }
        for i in i0..=i1 {
            for j in j0..=j1 {
                let p = pts[i * nv + j];
                b[0] = b[0].min(p.x());
                b[1] = b[1].min(p.y());
                b[2] = b[2].min(p.z());
                b[3] = b[3].max(p.x());
                b[4] = b[4].max(p.y());
                b[5] = b[5].max(p.z());
            }
        }
        b[0] -= max_cd;
        b[1] -= max_cd;
        b[2] -= max_cd;
        b[3] += max_cd;
        b[4] += max_cd;
        b[5] += max_cd;
        nodes.push(BvhNode {
            bbox: b,
            left: 0,
            right: 0,
            i0: i0 as u16,
            i1: i1 as u16,
            j0: j0 as u16,
            j1: j1 as u16,
        });
        return idx;
    }

    nodes.push(BvhNode {
        bbox: [0.0; 6],
        left: 0,
        right: 0,
        i0: 0,
        i1: 0,
        j0: 0,
        j1: 0,
    });
    let (l, r) = if ni >= nj {
        let mid = i0 + ni / 2;
        let l = build_bvh(pts, cell_defl, nv, ncv, i0, mid, j0, j1, nodes);
        let r = build_bvh(pts, cell_defl, nv, ncv, mid, i1, j0, j1, nodes);
        (l, r)
    } else {
        let mid = j0 + nj / 2;
        let l = build_bvh(pts, cell_defl, nv, ncv, i0, i1, j0, mid, nodes);
        let r = build_bvh(pts, cell_defl, nv, ncv, i0, i1, mid, j1, nodes);
        (l, r)
    };
    let lb = nodes[l].bbox;
    let rb = nodes[r].bbox;
    nodes[idx].bbox = [
        lb[0].min(rb[0]),
        lb[1].min(rb[1]),
        lb[2].min(rb[2]),
        lb[3].max(rb[3]),
        lb[4].max(rb[4]),
        lb[5].max(rb[5]),
    ];
    nodes[idx].left = l as u32;
    nodes[idx].right = r as u32;
    idx
}

fn subdivide_axis(axis: &[f64], max_len: usize) -> Vec<f64> {
    if axis.len() < 2 || axis.len() >= max_len {
        return axis.to_vec();
    }
    let mut out = Vec::with_capacity((2 * axis.len() - 1).min(max_len));
    for w in axis.windows(2) {
        out.push(w[0]);
        out.push(0.5 * (w[0] + w[1]));
    }
    out.push(*axis.last().unwrap());
    out
}

fn uniform_grid(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    let n = n.max(2);
    let mut out = Vec::with_capacity(n + 1);
    for i in 0..=n {
        out.push(if i == n { hi } else { lo + (hi - lo) * (i as f64 / n as f64) });
    }
    out
}

fn build_axis_grid(lo: f64, hi: f64, intervals: Option<Vec<f64>>, deg: usize, default_n: usize) -> Vec<f64> {
    let mut knots = Vec::new();
    knots.push(lo);
    if let Some(iv) = intervals {
        for k in iv {
            if k > lo + 1e-12 && k < hi - 1e-12 {
                knots.push(k);
            }
        }
    }
    knots.push(hi);
    let n_spans = knots.len() - 1;
    let per_span = if n_spans == 1 {
        if deg <= 1 {
            4
        } else {
            (deg * 3 + 6).max(default_n).clamp(12, 28)
        }
    } else if n_spans <= 8 {
        (24 / n_spans).clamp(3, 8)
    } else if n_spans <= 64 {
        2
    } else {
        1
    };
    let mut out = Vec::with_capacity(n_spans * per_span + 1);
    for s in 0..n_spans {
        let a = knots[s];
        let b = knots[s + 1];
        for k in 0..per_span {
            out.push(a + (b - a) * (k as f64 / per_span as f64));
        }
    }
    out.push(hi);
    const MAX_AXIS: usize = 512;
    if out.len() > MAX_AXIS + 1 {
        let step = (out.len() - 1) as f64 / MAX_AXIS as f64;
        let mut sub = Vec::with_capacity(MAX_AXIS + 1);
        for i in 0..=MAX_AXIS {
            let idx = ((i as f64 * step).round() as usize).min(out.len() - 1);
            sub.push(out[idx]);
        }
        sub[0] = lo;
        if let Some(last) = sub.last_mut() {
            *last = hi;
        }
        return sub;
    }
    out
}

#[inline]
fn ray_hits_aabb(o: &Pnt, d: &Dir, b: &[f64; 6], mut tmin: f64, mut tmax: f64) -> bool {
    let oc = [o.x(), o.y(), o.z()];
    let dc = [d.x(), d.y(), d.z()];
    for axis in 0..3 {
        let dir = dc[axis];
        let bmin = b[axis];
        let bmax = b[axis + 3];
        if dir.abs() < 1e-15 {
            if oc[axis] < bmin || oc[axis] > bmax {
                return false;
            }
        } else {
            let inv = 1.0 / dir;
            let mut t1 = (bmin - oc[axis]) * inv;
            let mut t2 = (bmax - oc[axis]) * inv;
            if t1 > t2 {
                std::mem::swap(&mut t1, &mut t2);
            }
            if t1 > tmin {
                tmin = t1;
            }
            if t2 < tmax {
                tmax = t2;
            }
            if tmax < tmin {
                return false;
            }
        }
    }
    true
}

#[inline]
fn moller_trumbore(
    o: &Pnt,
    d: &Vec3,
    v0: &Pnt,
    v1: &Pnt,
    v2: &Pnt,
    eps_bary: f64,
    near_parallel: &mut bool,
) -> Option<(f64, f64, f64)> {
    let e1 = Vec3::from_points(v0, v1);
    let e2 = Vec3::from_points(v0, v2);
    let h = d.crossed(&e2);
    let det = e1.dot(&h);
    let scale = e1.square_magnitude().sqrt() * e2.square_magnitude().sqrt();
    if det.abs() <= 1e-14 * scale.max(1e-14) {
        if scale > 1e-14 {
            let n = e1.crossed(&e2);
            let nlen = n.magnitude();
            if nlen > 1e-14 {
                let dist = Vec3::from_points(v0, o).dot(&n).abs() / nlen;
                if dist < 1e-6 {
                    *near_parallel = true;
                }
            }
        }
        return None;
    }
    let inv_det = 1.0 / det;
    let s = Vec3::from_points(v0, o);
    let a = inv_det * s.dot(&h);
    if a < -eps_bary || a > 1.0 + eps_bary {
        return None;
    }
    let q = s.crossed(&e1);
    let b = inv_det * d.dot(&q);
    if b < -eps_bary || a + b > 1.0 + eps_bary {
        return None;
    }
    let t = inv_det * e2.dot(&q);
    if !t.is_finite() {
        return None;
    }
    Some((t, a, b))
}

/// Damped 3×3 Newton-Raphson solver for `F(u, v, w) = S(u, v) - (O + w * D) = 0`,
/// with a 2×2 damped Levenberg-Marquardt fallback on `P_perp(u, v)` when the 3×3 Jacobian is near-singular
/// (tangent ray, pole, cusp, or pinch).
#[allow(clippy::too_many_arguments)]
fn refine_line_surface(
    line: &Lin,
    s: &BRepAdaptorSurface,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
    u0: f64,
    v0: f64,
    w0: f64,
    cell_du: f64,
    cell_dv: f64,
    cell_diag: f64,
    is_hit: bool,
) -> Option<(f64, f64, f64, Pnt)> {
    let o = *line.location();
    let dv = Vec3::from_dir(line.direction());
    let is_uper = s.is_u_periodic();
    let is_vper = s.is_v_periodic();
    let uper = if is_uper { s.u_period().unwrap_or(0.0) } else { 0.0 };
    let vper = if is_vper { s.v_period().unwrap_or(0.0) } else { 0.0 };

    let pad_u = 0.05 * (u2 - u1);
    let pad_v = 0.05 * (v2 - v1);
    let clamp_u = |mut u: f64| -> f64 {
        if is_uper && uper > 0.0 {
            u = elclib::in_period(u, u1, u1 + uper);
        } else {
            u = u.clamp(u1 - pad_u, u2 + pad_u);
        }
        u
    };
    let clamp_v = |mut v: f64| -> f64 {
        if is_vper && vper > 0.0 {
            v = elclib::in_period(v, v1, v1 + vper);
        } else {
            v = v.clamp(v1 - pad_v, v2 + pad_v);
        }
        v
    };

    let mut u = clamp_u(u0);
    let mut v = clamp_v(v0);
    let _ = w0;

    let (p_surf, mut su, mut sv) = s.d1(u, v).ok()?;
    let mut w = Vec3::from_points(&o, &p_surf).dot(&dv);
    let mut r = Vec3::from_points(&elclib::value_lin(w, line), &p_surf);
    let mut err2 = r.square_magnitude();

    const TARGET_ERR2: f64 = 1e-20; // 1e-10
    const ACCEPT_ERR2: f64 = 1e-14; // 1e-7 (Precision::Confusion)

    let max_du = (1.5 * cell_du).min(0.25 * (u2 - u1)).max(1e-9);
    let max_dv = (1.5 * cell_dv).min(0.25 * (v2 - v1)).max(1e-9);
    let max_iters = if is_hit { 28 } else { 14 };
    let early_err2 = (0.25 * cell_diag).powi(2).max(1e-6);
    let mut lm_lambda = 1e-6;

    for iter in 0..max_iters {
        if err2 <= TARGET_ERR2 {
            break;
        }
        if !is_hit && iter == 6 && err2 > early_err2 {
            break;
        }
        let c0 = dv.crossed(&sv);
        let c1 = su.crossed(&dv);
        let c2 = su.crossed(&sv);
        let det = su.dot(&c0);
        let scale = su.square_magnitude().sqrt() * sv.square_magnitude().sqrt();

        let (du, dv_step, dw) = if det.abs() > 1e-12 * scale.max(1e-12) {
            let inv = -1.0 / det;
            (r.dot(&c0) * inv, r.dot(&c1) * inv, r.dot(&c2) * inv)
        } else {
            // Near-singular (tangent / pole / cusp): damped 2×2 LM step on perpendicular residual.
            let su_p = su - dv.multiplied(su.dot(&dv));
            let sv_p = sv - dv.multiplied(sv.dot(&dv));
            let h00 = su_p.dot(&su_p);
            let h01 = su_p.dot(&sv_p);
            let h11 = sv_p.dot(&sv_p);
            let sc = (h00 + h11).max(1.0);
            let a00 = h00 + lm_lambda * sc;
            let a11 = h11 + lm_lambda * sc;
            let d2 = a00 * a11 - h01 * h01;
            if d2.abs() <= 1e-30 {
                break;
            }
            let g0 = -su_p.dot(&r);
            let g1 = -sv_p.dot(&r);
            let du = (a11 * g0 - h01 * g1) / d2;
            let dv_s = (a00 * g1 - h01 * g0) / d2;
            (du, dv_s, 0.0)
        };

        if !du.is_finite() || !dv_step.is_finite() || !dw.is_finite() {
            break;
        }

        // Clamp step magnitude to avoid jumping across unrelated folds.
        let mut step_scale = 1.0f64;
        if du.abs() > max_du {
            step_scale = step_scale.min(max_du / du.abs());
        }
        if dv_step.abs() > max_dv {
            step_scale = step_scale.min(max_dv / dv_step.abs());
        }

        let mut accepted = false;
        let mut alpha = step_scale;
        let max_bt = if is_hit { 8 } else { 4 };
        for _ in 0..max_bt {
            let un = clamp_u(u + alpha * du);
            let vn = clamp_v(v + alpha * dv_step);
            if let Ok((pn, sun, svn)) = s.d1(un, vn) {
                let wn = Vec3::from_points(&o, &pn).dot(&dv);
                let rn = Vec3::from_points(&elclib::value_lin(wn, line), &pn);
                let nerr2 = rn.square_magnitude();
                if nerr2 < err2 {
                    let converged_step = (un - u).abs() <= 1e-13 * (u2 - u1).max(1.0)
                        && (vn - v).abs() <= 1e-13 * (v2 - v1).max(1.0);
                    u = un;
                    v = vn;
                    w = wn;
                    su = sun;
                    sv = svn;
                    r = rn;
                    err2 = nerr2;
                    lm_lambda = (lm_lambda * 0.25).max(1e-12);
                    accepted = true;
                    if converged_step {
                        break;
                    }
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            lm_lambda *= 10.0;
            if lm_lambda > (if is_hit { 1e8 } else { 1e3 }) {
                break;
            }
        }
    }

    if err2 <= ACCEPT_ERR2 {
        let p_line = elclib::value_lin(w, line);
        Some((u, v, w, p_line))
    } else {
        None
    }
}
