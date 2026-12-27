// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Rolling-ball free-form blend surface & watertight tool solid builder using `occt-blend`
//! (`BlendFuncConstRad`), `occt-approx` (`points_to_bspline_surface`), and `occt-geom`
//! (`BSplineSurface`, `BSplineCurve`).
//!
//! Handles:
//! - `Cylinder`–`Cylinder` 3D saddle intersection curves (closed loops and open curves)
//! - `Plane`–`BSpline`, `Cylinder`–`BSpline`, `Cone`–`BSpline`, `BSpline`–`BSpline` curved edges
//! - Variable-radius fillets on general `Planar`–`Planar` edges (exact rational quadratic × linear
//!   `BSplineSurface` with planar backing faces) and `Plane`–`Cylinder` circular edges.

use std::collections::HashMap;
use std::f64::consts::PI;
use std::sync::Arc;

use occt_approx::bspl_compute_line::ParametrizationType;
use occt_approx::points_to_bspline_surface;
use occt_blend::blend::BlendAppFunction;
use occt_blend::blend_func::BlendFuncConstRad;
use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface, CurveAdaptor, SurfaceAdaptor};
use occt_brepbuilder::{MakeEdge, MakeSolid};
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::geom2d::{BSplineCurve2d, Circle2d, Curve2d, GeomCurve2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Circle, ConicalSurface, Curve, CurveType, CylindricalSurface,
    GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, Line, Plane, SphericalSurface,
    Surface, ToroidalSurface,
};
use occt_gp::{elslib, precision, Ax2, Ax2d, Ax3, Dir, Dir2d, Lin, Pln, Pnt, Pnt2d, Vec3};
use occt_gprop::brep_gprop;
use occt_math::{FunctionSetRoot, Vector};
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_abs::State;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face, shell as to_shell, Iterator as TIterator};
use occt_topo::{
    Builder as BRepBuilder, Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape,
    IndexedMapOfShape, Orientation, Shape, ShapeEnum, Vertex,
};

use crate::chfi3d::closed_skin::{closed_skin, open_skin, Run, Section, Skin};
use crate::chfi3d::solid_builder::{eval_radius_law, RadiusLaw};
use crate::error::{Error, Result};

const TOL: f64 = precision::confusion();

/// Single edge segment in an ordered rolling-ball spine chain.
#[derive(Clone)]
pub(crate) struct RollingBallSegment {
    pub edge: Edge,
    pub f1: Face,
    pub f2: Face,
    pub reversed: bool,
    pub s1_out: f64,
    pub s2_out: f64,
}

/// Sampled rolling-ball cross-section at one spine station.
#[derive(Clone, Debug)]
pub(crate) struct CrossSection {
    /// Spine point `E(t)` (used for junction matching).
    e_pt: Pnt,
    /// Tangent-intersection point in the exact arc plane (used for backing & planar end caps).
    cap_pt: Pnt,
    /// Unit normal of the exact arc plane (aligned with spine tangent).
    nplan: Vec3,
    /// Contact points on `F1` and `F2`.
    p1: Pnt,
    p2: Pnt,
    /// Unit outward normals lying in the arc plane.
    n1_perp: Vec3,
    n2_perp: Vec3,
    /// Circular arc points from `P2` (`j = 0`) to `P1` (`j = K - 1`).
    arc_pts: Vec<Pnt>,
    /// Radius at this station.
    radius: f64,
}

/// Canonicalize a left-handed `Surface::Plane` (`!pl.position().direct()`) into the equivalent
/// right-handed `Plane` with `Z' = -Z`, `X' = X`, `Y' = Y`. The `(u, v)` parameterization
/// `P(u, v) = O + u*X + v*Y` and geometric normal `dS/du × dS/dv` are bit-for-bit identical,
/// so all pcurves and face orientations remain unchanged while `pl.axis().direction()` matches
/// `dS/du × dS/dv`.
fn canonical_right_handed_surface(s_arc: Arc<Surface>) -> Arc<Surface> {
    if let Surface::Plane(pl) = s_arc.as_ref() {
        if !pl.position().direct() {
            if let Ok(ax3) = Ax3::new(
                *pl.location(),
                pl.axis().direction().reversed(),
                *pl.position().x_direction(),
            ) {
                return Arc::new(Surface::Plane(Plane::new(ax3)));
            }
        }
    }
    s_arc
}

/// Compute signed volume of a closed shape.
fn shape_volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0)
}

/// Classify a 3D point against a solid using `SolidClassifier`.
fn classify_pnt(clf: &mut SolidClassifier, p: &Pnt) -> State {
    match clf.perform(p, TOL) {
        Ok(()) => {
            if clf.rejected() {
                State::Unknown
            } else {
                clf.state()
            }
        }
        Err(_) => State::Unknown,
    }
}

/// Project a 3D point onto a surface's `(u, v)` parameters (analytic fast path + 2D Gauss-Newton).
pub(crate) fn project_pnt_on_surface(
    surf: &Surface,
    face_opt: Option<&Face>,
    edge_opt: Option<&Edge>,
    edge_param: Option<f64>,
    p: &Pnt,
) -> Option<(f64, f64)> {
    // 1. Exact pcurve evaluation when available.
    if let (Some(f), Some(e), Some(t)) = (face_opt, edge_opt, edge_param) {
        let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(e, f);
        if let Some(pc) = pc_opt {
            let tt = t.clamp(fp.min(lp), fp.max(lp));
            if let Ok(uv) = occt_geom::geom2d::GeomCurve2d::d0(pc.as_ref(), tt) {
                if let Ok(ps) = surf.d0(uv.x(), uv.y()) {
                    if ps.distance(p) < 1e-2 {
                        return Some((uv.x(), uv.y()));
                    }
                }
            }
        }
    }

    // 2. Analytic inverse for elementary surfaces.
    match surf {
        Surface::Plane(pln) => {
            return Some(elslib::plane_parameters(pln.position(), p));
        }
        Surface::Cylinder(cyl) => {
            return Some(elslib::cylinder_parameters(cyl.position(), cyl.radius(), p));
        }
        Surface::Cone(cone) => {
            return Some(elslib::cone_parameters(
                cone.position(),
                cone.ref_radius(),
                cone.semi_angle(),
                p,
            ));
        }
        Surface::Sphere(sph) => {
            return Some(elslib::sphere_parameters(sph.position(), sph.radius(), p));
        }
        Surface::Torus(tor) => {
            return Some(elslib::torus_parameters(
                tor.position(),
                tor.major_radius(),
                tor.minor_radius(),
                p,
            ));
        }
        Surface::LinearExtrusion(ext) => {
            let basis = ext.basis_curve();
            let dir_v = Vec3::from_dir(ext.direction());
            let u0 = basis.first_parameter();
            let u1 = basis.last_parameter();
            let nu = 64usize;
            let mut best_u = u0;
            let mut best_d2 = f64::INFINITY;
            for i in 0..=nu {
                let u = u0 + (u1 - u0) * (i as f64 / nu as f64);
                if let Ok(q) = basis.d0(u) {
                    let pq = Vec3::from_points(&q, p);
                    let perp = pq.subtracted(&dir_v.scaled(pq.dot(&dir_v)));
                    let d2 = perp.square_magnitude();
                    if d2 < best_d2 {
                        best_d2 = d2;
                        best_u = u;
                    }
                }
            }
            let mut u = best_u;
            let is_per = basis.is_periodic();
            for _ in 0..16 {
                let Ok(d1) = basis.d1(u) else { break };
                let pq = Vec3::from_points(&d1.p, p);
                let r = pq.subtracted(&dir_v.scaled(pq.dot(&dir_v)));
                let t = d1.d1.subtracted(&dir_v.scaled(d1.d1.dot(&dir_v)));
                let denom = t.dot(&t);
                if denom < 1e-18 {
                    break;
                }
                let du = r.dot(&t) / denom;
                u += du;
                if !is_per {
                    u = u.clamp(u0, u1);
                }
                if du.abs() < 1e-12 {
                    break;
                }
            }
            if is_per {
                let span = u1 - u0;
                if span > 1e-9 {
                    while u < u0 {
                        u += span;
                    }
                    while u > u1 {
                        u -= span;
                    }
                }
            }
            if let Ok(q) = basis.d0(u) {
                let v = Vec3::from_points(&q, p).dot(&dir_v);
                return Some((u, v));
            }
        }
        Surface::Revolution(rev) => {
            let basis = rev.basis_curve();
            let o = *rev.location();
            let z = Vec3::from_dir(rev.direction());
            let vp = Vec3::from_points(&o, p);
            let pz = vp.dot(&z);
            let pr_vec = vp.subtracted(&z.scaled(pz));
            let pr = pr_vec.magnitude();

            let (v0, v1) = (basis.first_parameter(), basis.last_parameter());
            let v0 = v0.max(-1e4);
            let v1 = v1.min(1e4);
            let nv = 64usize;
            let mut best_v = v0;
            let mut best_d2 = f64::INFINITY;
            for i in 0..=nv {
                let v = v0 + (v1 - v0) * (i as f64 / nv as f64);
                if let Ok(q) = basis.d0(v) {
                    let vq = Vec3::from_points(&o, &q);
                    let qz = vq.dot(&z);
                    let qr = vq.subtracted(&z.scaled(qz)).magnitude();
                    let d2 = (qr - pr).powi(2) + (qz - pz).powi(2);
                    if d2 < best_d2 {
                        best_d2 = d2;
                        best_v = v;
                    }
                }
            }
            let mut v = best_v;
            let is_per = basis.is_periodic();
            for _ in 0..16 {
                let Ok(d1) = basis.d1(v) else { break };
                let vq = Vec3::from_points(&o, &d1.p);
                let qz = vq.dot(&z);
                let qr_vec = vq.subtracted(&z.scaled(qz));
                let qr = qr_vec.magnitude();
                let dz = d1.d1.dot(&z);
                let dr = if qr > 1e-12 {
                    qr_vec.dot(&d1.d1) / qr
                } else {
                    0.0
                };
                let denom = dr * dr + dz * dz;
                if denom < 1e-18 {
                    break;
                }
                let dv = ((pr - qr) * dr + (pz - qz) * dz) / denom;
                v += dv;
                if !is_per {
                    v = v.clamp(v0, v1);
                }
                if dv.abs() < 1e-12 {
                    break;
                }
            }
            if is_per {
                let span = v1 - v0;
                if span > 1e-9 {
                    while v < v0 {
                        v += span;
                    }
                    while v > v1 {
                        v -= span;
                    }
                }
            }
            if let Ok(q) = basis.d0(v) {
                let vq = Vec3::from_points(&o, &q);
                let qz = vq.dot(&z);
                let qr_vec = vq.subtracted(&z.scaled(qz));
                let qr = qr_vec.magnitude();
                let mut u = if qr > 1e-12 && pr > 1e-12 {
                    let cos_u = qr_vec.dot(&pr_vec) / (qr * pr);
                    let sin_u = z.crossed(&qr_vec).dot(&pr_vec) / (qr * pr);
                    let mut ang = sin_u.atan2(cos_u);
                    if ang < 0.0 {
                        ang += 2.0 * PI;
                    }
                    ang
                } else {
                    0.0
                };
                // Polish (u, v) with 2D Gauss-Newton on `surf`.
                for _ in 0..6 {
                    let Ok(d1) = surf.d1(u, v) else { break };
                    let r = Vec3::from_points(&d1.p, p);
                    if r.magnitude() < 1e-12 {
                        break;
                    }
                    let a11 = d1.d1u.dot(&d1.d1u);
                    let a12 = d1.d1u.dot(&d1.d1v);
                    let a22 = d1.d1v.dot(&d1.d1v);
                    let det = a11 * a22 - a12 * a12;
                    if det.abs() < 1e-18 {
                        break;
                    }
                    let b1 = d1.d1u.dot(&r);
                    let b2 = d1.d1v.dot(&r);
                    let du = (a22 * b1 - a12 * b2) / det;
                    let dv = (a11 * b2 - a12 * b1) / det;
                    u += du;
                    v = if is_per { v + dv } else { (v + dv).clamp(v0, v1) };
                    if du.hypot(dv) < 1e-12 {
                        break;
                    }
                }
                while u < 0.0 {
                    u += 2.0 * PI;
                }
                while u >= 2.0 * PI {
                    u -= 2.0 * PI;
                }
                return Some((u, v));
            }
        }
        _ => {}
    }

    // 3. Coarse grid + Gauss-Newton refinement for general surfaces (BSpline, Extrusion, etc.).
    let (u0, u1, v0, v1) = if let Some(f) = face_opt {
        if let Ok(bas) = BRepAdaptorSurface::new(f, false) {
            (
                bas.first_u_parameter(),
                bas.last_u_parameter(),
                bas.first_v_parameter(),
                bas.last_v_parameter(),
            )
        } else {
            surf.bounds()
        }
    } else {
        surf.bounds()
    };
    let u0 = u0.max(-1e4);
    let u1 = u1.min(1e4);
    let v0 = v0.max(-1e4);
    let v1 = v1.min(1e4);

    let u_per = surface_u_period(surf);
    let v_per = surface_v_period(surf);
    let nu = if matches!(surf, Surface::BSpline(_)) { 48usize } else { 16usize };
    let nv = if matches!(surf, Surface::BSpline(_)) { 24usize } else { 16usize };
    let mut best_uv = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
    let mut best_d2 = f64::INFINITY;
    for iu in 0..=nu {
        let u = u0 + (u1 - u0) * (iu as f64 / nu as f64);
        for iv in 0..=nv {
            let v = v0 + (v1 - v0) * (iv as f64 / nv as f64);
            if let Ok(q) = surf.d0(u, v) {
                let d2 = q.square_distance(p);
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_uv = (u, v);
                }
            }
        }
    }
    let (mut u, mut v) = best_uv;
    for _ in 0..16 {
        let Ok(d1) = surf.d1(u, v) else { break };
        let r = Vec3::from_points(&d1.p, p);
        if r.magnitude() < 1e-10 {
            break;
        }
        let a11 = d1.d1u.dot(&d1.d1u);
        let a12 = d1.d1u.dot(&d1.d1v);
        let a22 = d1.d1v.dot(&d1.d1v);
        let b1 = d1.d1u.dot(&r);
        let b2 = d1.d1v.dot(&r);
        let det = a11 * a22 - a12 * a12;
        if det.abs() < 1e-18 {
            break;
        }
        let du = (a22 * b1 - a12 * b2) / det;
        let dv = (a11 * b2 - a12 * b1) / det;
        u += du;
        if let Some(per) = u_per {
            while u < u0 {
                u += per;
            }
            while u > u1 {
                u -= per;
            }
        } else {
            u = u.clamp(u0, u1);
        }
        v += dv;
        if let Some(per) = v_per {
            while v < v0 {
                v += per;
            }
            while v > v1 {
                v -= per;
            }
        } else {
            v = v.clamp(v0, v1);
        }
        if du.hypot(dv) < 1e-11 {
            break;
        }
    }
    Some((u, v))
}

/// Compute a tangent step `(du, dv)` on `surf` at `(u, v)` approximating `delta_3d`.
fn surface_tangent_step(surf: &Surface, u: f64, v: f64, delta_3d: &Vec3) -> (f64, f64) {
    let Ok(d1) = surf.d1(u, v) else { return (0.0, 0.0) };
    let a11 = d1.d1u.dot(&d1.d1u);
    let a12 = d1.d1u.dot(&d1.d1v);
    let a22 = d1.d1v.dot(&d1.d1v);
    let b1 = d1.d1u.dot(delta_3d);
    let b2 = d1.d1v.dot(delta_3d);
    let det = a11 * a22 - a12 * a12;
    if det.abs() < 1e-18 {
        return (0.0, 0.0);
    }
    ((a22 * b1 - a12 * b2) / det, (a11 * b2 - a12 * b1) / det)
}

/// Determine safe parameter bounds for `FunctionSetRoot` on `surf`.
/// Periodic/elementary unbounded coordinates get wide bounds so continuation never hits a seam wall.
/// Polynomial `BezierSurface` extends smoothly beyond `[0, 1]` when a rolling ball leans past a face edge.
/// A bounded B-spline surface is continued past each bounded side by `reach` (a 3D length, through the
/// surface's parametric resolution, at most half its range): its end spans' polynomials carry on smoothly, as
/// OCCT carries the walk past a face boundary on the extended surface, so a ball whose contact leans past the
/// face where the edge ends still finds its section.
fn solver_surface_bounds(surf: &Surface, reach: f64) -> (f64, f64, f64, f64) {
    if matches!(surf, Surface::Bezier(_)) {
        return (-0.5, 1.5, -0.5, 1.5);
    }
    let (u0, u1, v0, v1) = surf.bounds();
    let (mut ext_u, mut ext_v) = (0.0, 0.0);
    if reach > 0.0 {
        match surf {
            Surface::BSpline(_) => {
                if let Ok(ad) = GeomAdaptorSurface::new(&Arc::new(surf.clone())) {
                    ext_u = ad.u_resolution(reach).min(0.5 * (u1 - u0));
                    ext_v = ad.v_resolution(reach).min(0.5 * (v1 - v0));
                }
            }
            Surface::LinearExtrusion(ext) => match ext.basis_curve().as_ref() {
                Curve::Bezier(_) => ext_u = 0.5 * (u1 - u0),
                Curve::BSpline(_) => {
                    if let Ok(ad) = GeomAdaptorSurface::new(&Arc::new(surf.clone())) {
                        ext_u = ad.u_resolution(reach).min(0.5 * (u1 - u0));
                    }
                }
                _ => {}
            },
            Surface::Revolution(rev) => match rev.basis_curve().as_ref() {
                Curve::Bezier(_) => ext_v = 0.5 * (v1 - v0),
                Curve::BSpline(_) => {
                    if let Ok(ad) = GeomAdaptorSurface::new(&Arc::new(surf.clone())) {
                        ext_v = ad.v_resolution(reach).min(0.5 * (v1 - v0));
                    }
                }
                _ => {}
            },
            _ => {}
        }
    }
    let (inf_u, sup_u) = if surf.is_u_periodic() || u0 < -1e6 || u1 > 1e6 {
        (-1e6, 1e6)
    } else {
        (u0 - ext_u, u1 + ext_u)
    };
    let (inf_v, sup_v) = if surf.is_v_periodic() || v0 < -1e6 || v1 > 1e6 {
        (-1e6, 1e6)
    } else {
        (v0 - ext_v, v1 + ext_v)
    };
    (inf_u, sup_u, inf_v, sup_v)
}

/// Evaluate exact SLERP circular arc points from `P2` to `P1` around `center` with `k_pts` samples.
/// Smoothly handles vanishing tangent arcs (`alpha -> 0`, where the two faces become tangent and
/// the rolling-ball arc pinches to a point).
fn sample_slerp_arc(p2: &Pnt, p1: &Pnt, center: &Pnt, radius: f64, k_pts: usize) -> Result<Vec<Pnt>> {
    if p2.distance(p1) < 1e-9 {
        return Ok(vec![*p2; k_pts]);
    }
    let e0 = Vec3::from_points(center, p2).normalized()?;
    let e1 = Vec3::from_points(center, p1).normalized()?;
    let cos_a = e0.dot(&e1).clamp(-1.0, 1.0);
    let alpha = cos_a.acos();
    if alpha > PI - 1e-6 {
        return Err(Error::Construction("degenerate rolling-ball arc angle"));
    }
    let mut pts = Vec::with_capacity(k_pts);
    if alpha < 1e-4 {
        for j in 0..k_pts {
            let lam = j as f64 / (k_pts - 1) as f64;
            let raw = e0.scaled(1.0 - lam).added(&e1.scaled(lam));
            if let Ok(dir) = raw.normalized() {
                pts.push(center.translated(&dir.scaled(radius)));
            } else {
                pts.push(Pnt::new(
                    p2.x() + lam * (p1.x() - p2.x()),
                    p2.y() + lam * (p1.y() - p2.y()),
                    p2.z() + lam * (p1.z() - p2.z()),
                ));
            }
        }
    } else {
        let sin_a = alpha.sin();
        for j in 0..k_pts {
            let lam = j as f64 / (k_pts - 1) as f64;
            let w0 = ((1.0 - lam) * alpha).sin() / sin_a;
            let w1 = (lam * alpha).sin() / sin_a;
            let dir = e0.scaled(w0).added(&e1.scaled(w1));
            pts.push(center.translated(&dir.scaled(radius)));
        }
    }
    // Pin endpoints exactly.
    pts[0] = *p2;
    pts[k_pts - 1] = *p1;
    Ok(pts)
}

/// Solve a 4×4 linear system `A x = b` via Gaussian elimination with partial pivoting.
fn solve_4x4(mut a: [[f64; 4]; 4], mut b: [f64; 4]) -> Option<[f64; 4]> {
    for col in 0..4 {
        let mut piv = col;
        let mut max_v = a[col][col].abs();
        for row in (col + 1)..4 {
            let v = a[row][col].abs();
            if v > max_v {
                max_v = v;
                piv = row;
            }
        }
        if max_v < 1e-18 {
            return None;
        }
        if piv != col {
            a.swap(col, piv);
            b.swap(col, piv);
        }
        let diag = a[col][col];
        for row in (col + 1)..4 {
            let fac = a[row][col] / diag;
            a[row][col] = 0.0;
            for k in (col + 1)..4 {
                a[row][k] -= fac * a[col][k];
            }
            b[row] -= fac * b[col];
        }
    }
    let mut x = [0.0; 4];
    for i in (0..4).rev() {
        let mut s = b[i];
        for k in (i + 1)..4 {
            s -= a[i][k] * x[k];
        }
        x[i] = s / a[i][i];
    }
    Some(x)
}

/// Solve the exact 3D rolling-ball canal-surface equations at a spine station:
/// - `(0.5*(P1 + P2) - e_pt) · nplan = 0`
/// - `(P1 + c_sign * r * N1_3d) - (P2 + c_sign * r * N2_3d) = 0`
///
/// where `N1_3d`, `N2_3d` are the true 3D unit outward surface normals (not projected onto `nplan`).
///
/// When either surface is a `Sphere` or `Plane`, reduces the 4×4 system to a singularity-free 2×2
/// system on the other surface alone (eliminating sphere north/south pole singularities and acute
/// plane-wall divergence).
#[allow(clippy::too_many_arguments)]
fn solve_true_rolling_ball_station(
    s1: &Surface,
    s2: &Surface,
    s1_out: f64,
    s2_out: f64,
    e_pt: &Pnt,
    nplan: &Vec3,
    c_sign: f64,
    r: f64,
    use_center_plane: bool,
    guess: [f64; 4],
    bounds: ([f64; 4], [f64; 4]),
) -> Option<([f64; 4], Pnt, Pnt, Pnt, Vec3, Vec3)> {
    let (lo, hi) = bounds;

    // Pole-free 2×2 reduced solver when one surface is Sphere or Plane and the other is general.
    enum ReducedKind {
        Sphere {
            center: Pnt,
            radius: f64,
            radial_out: f64,
            r_eff: f64,
            pos: Ax3,
        },
        Plane {
            origin: Pnt,
            n_out: Vec3,
            pos: Ax3,
        },
    }
    let classify_reduced = |s: &Surface, s_out: f64| -> Option<ReducedKind> {
        match s {
            Surface::Sphere(sph) => {
                let d0 = sph.d1(0.0, 0.0).ok()?;
                let rad = Vec3::from_points(sph.location(), &d0.p).normalized().ok()?;
                let geo_sign = if d0.d1u.crossed(&d0.d1v).dot(&rad) >= 0.0 { 1.0 } else { -1.0 };
                let radial_out = geo_sign * s_out;
                let r_eff = sph.radius() + c_sign * radial_out * r;
                if r_eff <= 1e-6 {
                    return None;
                }
                Some(ReducedKind::Sphere {
                    center: *sph.location(),
                    radius: sph.radius(),
                    radial_out,
                    r_eff,
                    pos: *sph.position(),
                })
            }
            Surface::Plane(pln) => {
                let handed = if pln.position().direct() { 1.0 } else { -1.0 };
                let n_out = Vec3::from_dir(pln.position().direction()).scaled(handed * s_out);
                Some(ReducedKind::Plane {
                    origin: *pln.location(),
                    n_out,
                    pos: *pln.position(),
                })
            }
            _ => None,
        }
    };

    let solve_reduced_2x2 = |kind: &ReducedKind,
                             s_other: &Surface,
                             other_out: f64,
                             g_other: [f64; 2],
                             lo_other: [f64; 2],
                             hi_other: [f64; 2]|
     -> Option<([f64; 2], [f64; 2], Pnt, Pnt, Pnt, Vec3, Vec3)> {
        let eval2 = |uv: [f64; 2]| -> Option<([f64; 2], Pnt, Pnt, Pnt, Vec3, Vec3)> {
            let d = s_other.d1(uv[0], uv[1]).ok()?;
            let n_o = d.d1u.crossed(&d.d1v).normalized().ok()?.scaled(other_out);
            let c = d.p.translated(&n_o.scaled(c_sign * r));
            let (p_k, n_k, f1) = match kind {
                ReducedKind::Sphere { center, radius, radial_out, r_eff, .. } => {
                    let v = Vec3::from_points(center, &c);
                    let dist = v.magnitude();
                    if dist < 1e-12 {
                        return None;
                    }
                    let u_dir = v.scaled(1.0 / dist);
                    let pk = center.translated(&u_dir.scaled(*radius));
                    let nk = u_dir.scaled(*radial_out);
                    (pk, nk, dist - *r_eff)
                }
                ReducedKind::Plane { origin, n_out, .. } => {
                    let signed_d = Vec3::from_points(origin, &c).dot(n_out);
                    let pk = c.translated(&n_out.scaled(-signed_d));
                    (pk, *n_out, signed_d - c_sign * r)
                }
            };
            let ref_pt = if use_center_plane {
                c
            } else {
                Pnt::new(
                    0.5 * (p_k.x() + d.p.x()),
                    0.5 * (p_k.y() + d.p.y()),
                    0.5 * (p_k.z() + d.p.z()),
                )
            };
            let f0 = Vec3::from_points(e_pt, &ref_pt).dot(nplan);
            Some(([f0, f1], p_k, d.p, c, n_k, n_o))
        };

        let mut uv = [
            g_other[0].clamp(lo_other[0], hi_other[0]),
            g_other[1].clamp(lo_other[1], hi_other[1]),
        ];
        let tol2 = 1e-12 * r.max(1.0);
        let mut cur = eval2(uv)?;
        let ninf = |f: &[f64; 2]| f[0].abs().max(f[1].abs());
        for _ in 0..30 {
            let err = ninf(&cur.0);
            if err < tol2 {
                break;
            }
            let mut jac = [[0.0; 2]; 2];
            for col in 0..2 {
                let h = 1e-7 * (1.0 + uv[col].abs());
                let mut uvp = uv;
                let mut uvm = uv;
                uvp[col] = (uv[col] + h).min(hi_other[col]);
                uvm[col] = (uv[col] - h).max(lo_other[col]);
                let dh = uvp[col] - uvm[col];
                if dh.abs() < 1e-14 {
                    return None;
                }
                let fp = eval2(uvp)?.0;
                let fm = eval2(uvm)?.0;
                jac[0][col] = (fp[0] - fm[0]) / dh;
                jac[1][col] = (fp[1] - fm[1]) / dh;
            }
            let det = jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0];
            if det.abs() < 1e-18 {
                return None;
            }
            let du = -(jac[1][1] * cur.0[0] - jac[0][1] * cur.0[1]) / det;
            let dv = -(-jac[1][0] * cur.0[0] + jac[0][0] * cur.0[1]) / det;
            let mut alpha = 1.0;
            let mut accepted = false;
            for _ in 0..10 {
                let uvn = [
                    (uv[0] + alpha * du).clamp(lo_other[0], hi_other[0]),
                    (uv[1] + alpha * dv).clamp(lo_other[1], hi_other[1]),
                ];
                if let Some(next) = eval2(uvn) {
                    if ninf(&next.0) < err || alpha < 1e-2 {
                        uv = uvn;
                        cur = next;
                        accepted = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        if ninf(&cur.0) < 1e-7 * r.max(1.0) {
            let cos_n = cur.4.dot(&cur.5).clamp(-1.0, 1.0);
            if cos_n.abs() > 1.0 - 1e-6 {
                return None;
            }
            let uv_k = match kind {
                ReducedKind::Sphere { radius, pos, .. } => {
                    let (u, v) = elslib::sphere_parameters(pos, *radius, &cur.1);
                    [u, v]
                }
                ReducedKind::Plane { pos, .. } => {
                    let (u, v) = elslib::plane_parameters(pos, &cur.1);
                    [u, v]
                }
            };
            Some((uv_k, uv, cur.1, cur.2, cur.3, cur.4, cur.5))
        } else {
            None
        }
    };

    // Prefer reducing Sphere first (eliminates poles), then Plane.
    if matches!(s1, Surface::Sphere(_)) && !matches!(s2, Surface::Sphere(_)) {
        if let Some(kind) = classify_reduced(s1, s1_out) {
            if let Some((uv1, uv2, p1, p2, c, n1, n2)) =
                solve_reduced_2x2(&kind, s2, s2_out, [guess[2], guess[3]], [lo[2], lo[3]], [hi[2], hi[3]])
            {
                return Some(([uv1[0], uv1[1], uv2[0], uv2[1]], p1, p2, c, n1, n2));
            }
        }
    } else if matches!(s2, Surface::Sphere(_)) && !matches!(s1, Surface::Sphere(_)) {
        if let Some(kind) = classify_reduced(s2, s2_out) {
            if let Some((uv2, uv1, p2, p1, c, n2, n1)) =
                solve_reduced_2x2(&kind, s1, s1_out, [guess[0], guess[1]], [lo[0], lo[1]], [hi[0], hi[1]])
            {
                return Some(([uv1[0], uv1[1], uv2[0], uv2[1]], p1, p2, c, n1, n2));
            }
        }
    } else if matches!(s1, Surface::Plane(_)) && !matches!(s2, Surface::Plane(_)) {
        if let Some(kind) = classify_reduced(s1, s1_out) {
            if let Some((uv1, uv2, p1, p2, c, n1, n2)) =
                solve_reduced_2x2(&kind, s2, s2_out, [guess[2], guess[3]], [lo[2], lo[3]], [hi[2], hi[3]])
            {
                return Some(([uv1[0], uv1[1], uv2[0], uv2[1]], p1, p2, c, n1, n2));
            }
        }
    } else if matches!(s2, Surface::Plane(_)) && !matches!(s1, Surface::Plane(_)) {
        if let Some(kind) = classify_reduced(s2, s2_out) {
            if let Some((uv2, uv1, p2, p1, c, n2, n1)) =
                solve_reduced_2x2(&kind, s1, s1_out, [guess[0], guess[1]], [lo[0], lo[1]], [hi[0], hi[1]])
            {
                return Some(([uv1[0], uv1[1], uv2[0], uv2[1]], p1, p2, c, n1, n2));
            }
        }
    }

    let eval = |x: [f64; 4]| -> Option<([f64; 4], Pnt, Pnt, Pnt, Pnt, Vec3, Vec3)> {
        let d1 = s1.d1(x[0], x[1]).ok()?;
        let d2 = s2.d1(x[2], x[3]).ok()?;
        let n1 = d1.d1u.crossed(&d1.d1v).normalized().ok()?.scaled(s1_out);
        let n2 = d2.d1u.crossed(&d2.d1v).normalized().ok()?.scaled(s2_out);
        let c1 = d1.p.translated(&n1.scaled(c_sign * r));
        let c2 = d2.p.translated(&n2.scaled(c_sign * r));
        let ref_pt = if use_center_plane {
            Pnt::new(
                0.5 * (c1.x() + c2.x()),
                0.5 * (c1.y() + c2.y()),
                0.5 * (c1.z() + c2.z()),
            )
        } else {
            Pnt::new(
                0.5 * (d1.p.x() + d2.p.x()),
                0.5 * (d1.p.y() + d2.p.y()),
                0.5 * (d1.p.z() + d2.p.z()),
            )
        };
        let f0 = Vec3::from_points(e_pt, &ref_pt).dot(nplan);
        let dc = Vec3::from_points(&c2, &c1);
        Some(([f0, dc.x(), dc.y(), dc.z()], d1.p, d2.p, c1, c2, n1, n2))
    };

    let mut x = guess;
    for i in 0..4 {
        x[i] = x[i].clamp(lo[i], hi[i]);
    }
    let scale_tol = 1e-12 * r.max(1.0);
    let mut cur = eval(x)?;
    let norm_inf = |f: &[f64; 4]| f.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

    for _ in 0..25 {
        let err = norm_inf(&cur.0);
        if err < scale_tol {
            let center = Pnt::new(
                0.5 * (cur.3.x() + cur.4.x()),
                0.5 * (cur.3.y() + cur.4.y()),
                0.5 * (cur.3.z() + cur.4.z()),
            );
            return Some((x, cur.1, cur.2, center, cur.5, cur.6));
        }

        // Central-difference 4×4 Jacobian.
        let mut jac = [[0.0; 4]; 4];
        for col in 0..4 {
            let h = 1e-7 * (1.0 + x[col].abs());
            let mut xp = x;
            let mut xm = x;
            xp[col] = (x[col] + h).min(hi[col]);
            xm[col] = (x[col] - h).max(lo[col]);
            let dh = xp[col] - xm[col];
            if dh.abs() < 1e-14 {
                return None;
            }
            let fp = eval(xp)?.0;
            let fm = eval(xm)?.0;
            for row in 0..4 {
                jac[row][col] = (fp[row] - fm[row]) / dh;
            }
        }
        let rhs = [-cur.0[0], -cur.0[1], -cur.0[2], -cur.0[3]];
        let dx = solve_4x4(jac, rhs)?;

        // Backtracking line search.
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..10 {
            let mut xn = [0.0; 4];
            for i in 0..4 {
                xn[i] = (x[i] + alpha * dx[i]).clamp(lo[i], hi[i]);
            }
            if let Some(next) = eval(xn) {
                if norm_inf(&next.0) < err || alpha < 1e-2 {
                    x = xn;
                    cur = next;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    if norm_inf(&cur.0) < 1e-7 * r.max(1.0) {
        let center = Pnt::new(
            0.5 * (cur.3.x() + cur.4.x()),
            0.5 * (cur.3.y() + cur.4.y()),
            0.5 * (cur.3.z() + cur.4.z()),
        );
        Some((x, cur.1, cur.2, center, cur.5, cur.6))
    } else {
        None
    }
}

/// Solve rolling-ball cross-sections along an ordered spine chain using the exact 3D rolling-ball
/// canal-surface solver (falling back to `BlendFuncConstRad` if needed).
fn sample_rolling_ball_sections(
    chain: &[RollingBallSegment],
    is_closed: bool,
    is_convex: bool,
    r1: f64,
    r2: f64,
    k_arc_pts: usize,
) -> Result<Vec<CrossSection>> {
    sample_rolling_ball_sections_ext(chain, is_closed, is_convex, r1, r2, k_arc_pts, [None, None], false, None)
        .map(|(sections, _)| sections)
}

fn sample_rolling_ball_sections_for_direct(
    chain: &[RollingBallSegment],
    is_convex: bool,
    r1: f64,
    r2: f64,
    k_arc_pts: usize,
) -> Result<Vec<CrossSection>> {
    sample_rolling_ball_sections_ext(chain, false, is_convex, r1, r2, k_arc_pts, [None, None], true, None)
        .map(|(sections, _)| sections)
}

/// A plane that bounds an open concave blend at one end of its chain: the plane of the face the
/// chain runs into there, `n_out` pointing out of the part (`n_out · (x - pt) <= 0` is kept).
#[derive(Clone, Copy, Debug)]
pub(crate) struct ConcaveEndPlane {
    pub pt: Pnt,
    pub n_out: Vec3,
}

/// [`sample_rolling_ball_sections`], also carrying an open concave blend past the ends of its chain
/// that have an end plane in `ends` (start, end): the balls keep rolling on the two faces, extended,
/// until their whole section lies beyond that plane, so the blend can be cut back to the plane as
/// OCCT's ElSpine runs past the spine and the blend is intersected with the face at the end
/// (ChFi3d_Builder::PerformIntersectionAtEnd). Returns which ends were carried past.
///
/// `at`: the parameters of the stations on each edge of the chain, instead of even ones.
#[allow(clippy::too_many_arguments)]
fn sample_rolling_ball_sections_ext(
    chain: &[RollingBallSegment],
    is_closed: bool,
    is_convex: bool,
    r1: f64,
    r2: f64,
    k_arc_pts: usize,
    ends: [Option<ConcaveEndPlane>; 2],
    extend_both_for_direct: bool,
    at: Option<&[Vec<f64>]>,
) -> Result<(Vec<CrossSection>, [bool; 2])> {
    if chain.is_empty() {
        return Err(Error::NotDone("empty rolling-ball chain"));
    }

    // Build a dense arc-length table per segment so stations are uniformly spaced by physical
    // arc length (eliminating parameter-speed jumps at segment junctions and spline ringing!).
    let mut seg_arc_tables: Vec<(Vec<f64>, Vec<f64>)> = Vec::with_capacity(chain.len());
    let mut seg_lengths = Vec::with_capacity(chain.len());
    let mut total_len = 0.0;
    for seg in chain {
        let (Some(c_arc), _, u0, u1) = brep_tool::curve(&seg.edge) else {
            return Err(Error::Construction("missing 3D curve on rolling-ball edge"));
        };
        let n_tbl = if at.is_some() { 1 } else { 1024usize };
        let mut ts = Vec::with_capacity(n_tbl + 1);
        let mut ss = Vec::with_capacity(n_tbl + 1);
        let mut l = 0.0;
        let t_start = if seg.reversed { u1 } else { u0 };
        let t_end = if seg.reversed { u0 } else { u1 };
        let mut prev = c_arc.d0(t_start)?;
        ts.push(t_start);
        ss.push(0.0);
        for i in 1..=n_tbl {
            let t = t_start + (t_end - t_start) * (i as f64 / n_tbl as f64);
            let cur = c_arc.d0(t)?;
            l += prev.distance(&cur);
            ts.push(t);
            ss.push(l);
            prev = cur;
        }
        seg_arc_tables.push((ts, ss));
        seg_lengths.push(l.max(1e-6));
        total_len += l.max(1e-6);
    }

    let param_at_arc_frac = |table: &(Vec<f64>, Vec<f64>), frac: f64| -> f64 {
        let (ts, ss) = table;
        let total = *ss.last().unwrap_or(&1.0);
        let target = frac.clamp(0.0, 1.0) * total;
        let idx = ss.partition_point(|&s| s < target);
        if idx == 0 {
            return ts[0];
        }
        if idx >= ss.len() {
            return *ts.last().unwrap();
        }
        let s0 = ss[idx - 1];
        let s1 = ss[idx];
        let w = if (s1 - s0).abs() > 1e-15 {
            (target - s0) / (s1 - s0)
        } else {
            0.0
        };
        ts[idx - 1] + w * (ts[idx] - ts[idx - 1])
    };

    // Target station count: even number for clean 2-half split on closed loops.
    let is_variable_rad = (r1 - r2).abs() > 1e-12;
    let target_total: usize = if is_closed {
        if chain.len() >= 2 { 128 } else { 160 }
    } else if is_variable_rad {
        96
    } else {
        48
    };
    let mut seg_counts: Vec<usize> = seg_lengths
        .iter()
        .map(|&l| ((l / total_len) * (target_total as f64)).round().max(8.0) as usize)
        .collect();
    if is_closed {
        let sum: usize = seg_counts.iter().sum();
        if !sum.is_multiple_of(2) {
            seg_counts[0] += 1;
        }
    }

    let mut sections: Vec<CrossSection> = Vec::new();
    let total_steps: usize = seg_counts.iter().sum();
    let mut global_step: usize = 0;
    let c_sign = if is_convex { -1.0 } else { 1.0 };

    for (seg_idx, seg) in chain.iter().enumerate() {
        let (Some(s1_arc), _) = brep_tool::surface(&seg.f1) else {
            return Err(Error::Construction("missing surface on face 1"));
        };
        let (Some(s2_arc), _) = brep_tool::surface(&seg.f2) else {
            return Err(Error::Construction("missing surface on face 2"));
        };
        let (Some(c_arc), _, c_u0, c_u1) = brep_tool::curve(&seg.edge) else {
            return Err(Error::Construction("missing 3D curve on rolling-ball edge"));
        };

        let surf1_ad = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s1_arc)?);
        let surf2_ad = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s2_arc)?);
        let curv_ad = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c_arc, c_u0, c_u1)?);

        let ray1_pos = if is_convex { seg.s1_out > 0.0 } else { seg.s1_out < 0.0 };
        let ray2_pos = if is_convex { seg.s2_out > 0.0 } else { seg.s2_out < 0.0 };
        let choix = match (ray1_pos, ray2_pos) {
            (false, false) => 1,
            (true, false) => 3,
            (true, true) => 5,
            (false, true) => 7,
        };

        let mut func = BlendFuncConstRad::new(surf1_ad, surf2_ad, curv_ad);

        let reach = 4.0 * r1.max(r2);
        let (u1_lo, u1_hi, v1_lo, v1_hi) = solver_surface_bounds(s1_arc.as_ref(), reach);
        let (u2_lo, u2_hi, v2_lo, v2_hi) = solver_surface_bounds(s2_arc.as_ref(), reach);
        let bounds_arr = ([u1_lo, v1_lo, u2_lo, v2_lo], [u1_hi, v1_hi, u2_hi, v2_hi]);
        let mut infb = Vector::new(1, 4);
        let mut supb = Vector::new(1, 4);
        infb[1] = u1_lo;
        supb[1] = u1_hi;
        infb[2] = v1_lo;
        supb[2] = v1_hi;
        infb[3] = u2_lo;
        supb[3] = u2_hi;
        infb[4] = v2_lo;
        supb[4] = v2_hi;

        let mut tol = Vector::new(1, 4);
        for i in 1..=4 {
            tol[i] = 1e-9;
        }

        let n_seg = seg_counts[seg_idx];
        let include_end = !is_closed && seg_idx + 1 == chain.len();
        let i_end = match at {
            Some(at) if at[seg_idx].is_empty() => continue,
            Some(at) => at[seg_idx].len() - 1,
            None if include_end => n_seg,
            None => n_seg - 1,
        };

        let mut prev_sol: Option<Vector> = None;

        for i in 0..=i_end {
            let frac_seg = i as f64 / n_seg as f64;
            let t = match at {
                Some(at) => at[seg_idx][i],
                None => param_at_arc_frac(&seg_arc_tables[seg_idx], frac_seg),
            };
            let frac_global = global_step as f64 / total_steps.max(1) as f64;
            global_step += 1;
            let r_cur = r1 + (r2 - r1) * frac_global;
            if !r_cur.is_finite() || r_cur <= 1e-9 {
                return Err(Error::Domain("rolling-ball radius must be positive"));
            }

            let d1_e = c_arc.d1(t)?;
            let e_pt = d1_e.p;
            let mut nplan = d1_e.d1.normalized()?;
            if seg.reversed {
                nplan = nplan.reversed();
            }

            // Detect exact tangency pinch at a station (e.g. fillet dying out where its two faces
            // touch tangentially: `n1_e · n2_e -> +1`, so the rolling-ball arc collapses to `e_pt`).
            let tangent_pinch_info: Option<(f64, Vec3, Vec3)> = (|| {
                let (u1e, v1e) = project_pnt_on_surface(
                    s1_arc.as_ref(),
                    Some(&seg.f1),
                    Some(&seg.edge),
                    Some(t),
                    &e_pt,
                )?;
                let (u2e, v2e) = project_pnt_on_surface(
                    s2_arc.as_ref(),
                    Some(&seg.f2),
                    Some(&seg.edge),
                    Some(t),
                    &e_pt,
                )?;
                let s1_d1 = s1_arc.d1(u1e, v1e).ok()?;
                let s2_d1 = s2_arc.d1(u2e, v2e).ok()?;
                let n1_e = s1_d1.d1u.crossed(&s1_d1.d1v).normalized().ok()?.scaled(seg.s1_out);
                let n2_e = s2_d1.d1u.crossed(&s2_d1.d1v).normalized().ok()?.scaled(seg.s2_out);
                Some((n1_e.dot(&n2_e), n1_e, n2_e))
            })();
            let is_chain_end = (seg_idx == 0 && i == 0)
                || (!is_closed && seg_idx + 1 == chain.len() && i == i_end);
            if let Some((dot_n, n1_e, n2_e)) = tangent_pinch_info {
                if dot_n > 1.0 - 1e-6 || (is_chain_end && dot_n > 1.0 - 1e-4) {
                    sections.push(CrossSection {
                        e_pt,
                        cap_pt: e_pt,
                        nplan,
                        p1: e_pt,
                        p2: e_pt,
                        n1_perp: n1_e,
                        n2_perp: n2_e,
                        arc_pts: vec![e_pt; k_arc_pts],
                        radius: r_cur,
                    });
                    continue;
                }
            }

            // Build local linearized initial guess at `t` with optional step fraction `frac_step`.
            let local_guess_scaled = |frac_step: f64| -> Result<Vector> {
                let (u1e, v1e) = project_pnt_on_surface(
                    s1_arc.as_ref(),
                    Some(&seg.f1),
                    Some(&seg.edge),
                    Some(t),
                    &e_pt,
                )
                .ok_or(Error::NotDone("failed to project spine point onto face 1"))?;
                let (u2e, v2e) = project_pnt_on_surface(
                    s2_arc.as_ref(),
                    Some(&seg.f2),
                    Some(&seg.edge),
                    Some(t),
                    &e_pt,
                )
                .ok_or(Error::NotDone("failed to project spine point onto face 2"))?;

                if frac_step == 0.0 {
                    let mut x0 = Vector::new(1, 4);
                    x0[1] = u1e.clamp(u1_lo, u1_hi);
                    x0[2] = v1e.clamp(v1_lo, v1_hi);
                    x0[3] = u2e.clamp(u2_lo, u2_hi);
                    x0[4] = v2e.clamp(v2_lo, v2_hi);
                    return Ok(x0);
                }

                let s1_d1 = s1_arc.d1(u1e, v1e)?;
                let s2_d1 = s2_arc.d1(u2e, v2e)?;
                let n1_e = s1_d1.d1u.crossed(&s1_d1.d1v).normalized()?.scaled(seg.s1_out);
                let n2_e = s2_d1.d1u.crossed(&s2_d1.d1v).normalized()?.scaled(seg.s2_out);

                let n1p = n1_e.subtracted(&nplan.scaled(n1_e.dot(&nplan))).normalized()?;
                let n2p = n2_e.subtracted(&nplan.scaled(n2_e.dot(&nplan))).normalized()?;
                let ndot = n1p.dot(&n2p).clamp(-1.0 + 1e-6, 1.0 - 1e-6);
                let theta = PI - ndot.acos();
                let tan_h = (0.5 * theta).tan().max(1e-3);
                let dist = frac_step * (r_cur / tan_h).min(10.0 * r_cur);
                let (w1, w2) = if is_convex {
                    (
                        n2p.reversed().added(&n1p.scaled(ndot)).normalized()?,
                        n1p.reversed().added(&n2p.scaled(ndot)).normalized()?,
                    )
                } else {
                    (
                        n2p.subtracted(&n1p.scaled(ndot)).normalized()?,
                        n1p.subtracted(&n2p.scaled(ndot)).normalized()?,
                    )
                };
                let (du1, dv1) = surface_tangent_step(s1_arc.as_ref(), u1e, v1e, &w1.scaled(dist));
                let (du2, dv2) = surface_tangent_step(s2_arc.as_ref(), u2e, v2e, &w2.scaled(dist));
                let mut x0 = Vector::new(1, 4);
                x0[1] = (u1e + du1).clamp(u1_lo, u1_hi);
                x0[2] = (v1e + dv1).clamp(v1_lo, v1_hi);
                x0[3] = (u2e + du2).clamp(u2_lo, u2_hi);
                x0[4] = (v2e + dv2).clamp(v2_lo, v2_hi);
                Ok(x0)
            };
            let local_guess = || local_guess_scaled(1.0);

            // 1. Try exact 3D rolling-ball canal-surface solver first (exact tangency to both S1 & S2).
            let is_variable_rad = (r1 - r2).abs() > 1e-12;
            let try_3d = |guess: [f64; 4]| {
                solve_true_rolling_ball_station(
                    s1_arc.as_ref(),
                    s2_arc.as_ref(),
                    seg.s1_out,
                    seg.s2_out,
                    &e_pt,
                    &nplan,
                    c_sign,
                    r_cur,
                    is_variable_rad,
                    guess,
                    bounds_arr,
                )
            };
            // Stations of one's own choice can lie far apart, where the last ball leads astray.
            let sol_3d = if let Some(prev) = prev_sol.as_ref().filter(|_| at.is_none()) {
                try_3d([prev[1], prev[2], prev[3], prev[4]])
                    .or_else(|| {
                        let g = local_guess().ok()?;
                        try_3d([g[1], g[2], g[3], g[4]])
                    })
                    .or_else(|| {
                        let g = local_guess_scaled(0.25).ok()?;
                        try_3d([g[1], g[2], g[3], g[4]])
                    })
                    .or_else(|| {
                        let g = local_guess_scaled(0.0).ok()?;
                        try_3d([g[1], g[2], g[3], g[4]])
                    })
            } else {
                local_guess()
                    .ok()
                    .and_then(|g| try_3d([g[1], g[2], g[3], g[4]]))
                    .or_else(|| {
                        let g = local_guess_scaled(0.25).ok()?;
                        try_3d([g[1], g[2], g[3], g[4]])
                    })
                    .or_else(|| {
                        let g = local_guess_scaled(0.0).ok()?;
                        try_3d([g[1], g[2], g[3], g[4]])
                    })
            };

            if let Some((x_sol, p1, p2, center, n1_3d, n2_3d)) = sol_3d {
                let mut sv = Vector::new(1, 4);
                sv[1] = x_sol[0];
                sv[2] = x_sol[1];
                sv[3] = x_sol[2];
                sv[4] = x_sol[3];
                prev_sol = Some(sv);

                let sec = build_true_ball_section(
                    e_pt,
                    nplan,
                    p1,
                    p2,
                    center,
                    n1_3d,
                    n2_3d,
                    c_sign,
                    r_cur,
                    k_arc_pts,
                )?;
                sections.push(sec);
                continue;
            }

            // 2. Fallback to BlendFuncConstRad (spine normal plane).
            func.set(r_cur, choix);
            func.set_param(t);

            let try_solve = |func: &mut BlendFuncConstRad, guess: &Vector| -> Option<Vector> {
                let mut rsnld = FunctionSetRoot::with_tolerance(func, &tol, 60);
                rsnld.perform_bounded(func, guess, &infb, &supb, false);
                if !rsnld.is_done() {
                    return None;
                }
                let sol = rsnld.root().ok()?.clone();
                if func.is_solution(&sol, 1e-4) {
                    Some(sol)
                } else {
                    None
                }
            };

            let sol = if let Some(ref prev) = prev_sol {
                try_solve(&mut func, prev).or_else(|| {
                    let g = local_guess().ok()?;
                    try_solve(&mut func, &g)
                })
            } else {
                let g = local_guess()?;
                try_solve(&mut func, &g)
            };

            let Some(sol) = sol else {
                if is_chain_end {
                    if let Some((dot_n, n1_e, n2_e)) = tangent_pinch_info {
                        if dot_n > 1.0 - 1e-2 {
                            sections.push(CrossSection {
                                e_pt,
                                cap_pt: e_pt,
                                nplan,
                                p1: e_pt,
                                p2: e_pt,
                                n1_perp: n1_e,
                                n2_perp: n2_e,
                                arc_pts: vec![e_pt; k_arc_pts],
                                radius: r_cur,
                            });
                            continue;
                        }
                    }
                }
                return Err(Error::NotDone(
                    "rolling-ball BlendFuncConstRad failed to converge along curved edge",
                ));
            };
            prev_sol = Some(sol.clone());

            let (u1, v1, u2, v2) = (sol[1], sol[2], sol[3], sol[4]);
            let d1_s1 = s1_arc.d1(u1, v1)?;
            let d1_s2 = s2_arc.d1(u2, v2)?;
            let p1 = d1_s1.p;
            let p2 = d1_s2.p;
            let n1_3d = d1_s1.d1u.crossed(&d1_s1.d1v).normalized()?.scaled(seg.s1_out);
            let n2_3d = d1_s2.d1u.crossed(&d1_s2.d1v).normalized()?.scaled(seg.s2_out);
            let n1_perp = n1_3d
                .subtracted(&nplan.scaled(n1_3d.dot(&nplan)))
                .normalized()?;
            let n2_perp = n2_3d
                .subtracted(&nplan.scaled(n2_3d.dot(&nplan)))
                .normalized()?;

            // Exact rolling-ball center from BlendFuncConstRad:
            // Convex: C = P1 - r * n1_perp; Concave: C = P1 + r * n1_perp.
            let c1 = p1.translated(&n1_perp.scaled(c_sign * r_cur));
            let c2 = p2.translated(&n2_perp.scaled(c_sign * r_cur));
            if c1.distance(&c2) > 1e-3 * r_cur.max(1.0) {
                return Err(Error::NotDone("rolling-ball contact center mismatch"));
            }
            let center = Pnt::new(
                0.5 * (c1.x() + c2.x()),
                0.5 * (c1.y() + c2.y()),
                0.5 * (c1.z() + c2.z()),
            );

            let arc_pts = sample_slerp_arc(&p2, &p1, &center, r_cur, k_arc_pts)?;
            sections.push(CrossSection {
                e_pt,
                cap_pt: e_pt,
                nplan,
                p1,
                p2,
                n1_perp,
                n2_perp,
                arc_pts,
                radius: r_cur,
            });
        }
    }

    // For open convex rolling-ball fillets, extend past both endpoints so tilted contact arcs
    // completely clear the trimming end faces of the solid. Open concave ones are carried past the
    // ends that have an end plane, until their sections lie beyond it.
    let mut extended = [false; 2];
    let concave_ext = !is_closed && !is_convex && (ends.iter().any(Option::is_some) || extend_both_for_direct);
    if !is_closed && at.is_none() && (is_convex || concave_ext) && sections.len() >= 2 {
        // Concave extensions keep the stations' spacing, so the skin through them stays even.
        let n_sec = sections.len();
        let spacing = sections[0].e_pt.distance(&sections[n_sec - 1].e_pt) / (n_sec - 1) as f64;
        // `at_start`: the chain's start, carried backwards. A convex blend is carried along the
        // tangent line in its end section's plane; a concave one along the spine's own curve
        // continued past its end, with stations square to it as along the edge, so the stations
        // keep their spacing and the skin through them stays smooth.
        let extend_end = |seg: &RollingBallSegment,
                          anchor_sec: &CrossSection,
                          at_start: bool,
                          r_end: f64,
                          clip: Option<ConcaveEndPlane>|
         -> Option<Vec<CrossSection>> {
            let outward_dir = if at_start { anchor_sec.nplan.reversed() } else { anchor_sec.nplan };
            let (Some(s1_arc), _) = brep_tool::surface(&seg.f1) else { return None };
            let (Some(s2_arc), _) = brep_tool::surface(&seg.f2) else { return None };
            let reach = 4.0 * r_end;
            let (u1_lo, u1_hi, v1_lo, v1_hi) = solver_surface_bounds(s1_arc.as_ref(), reach);
            let (u2_lo, u2_hi, v2_lo, v2_hi) = solver_surface_bounds(s2_arc.as_ref(), reach);
            let bounds_arr = ([u1_lo, v1_lo, u2_lo, v2_lo], [u1_hi, v1_hi, u2_hi, v2_hi]);
            let (u1_0, v1_0) = project_pnt_on_surface(s1_arc.as_ref(), None, None, None, &anchor_sec.p1)?;
            let (u2_0, v2_0) = project_pnt_on_surface(s2_arc.as_ref(), None, None, None, &anchor_sec.p2)?;
            let mut guess = [u1_0, v1_0, u2_0, v2_0];
            let (Some(c_arc), _, c_u0, c_u1) = brep_tool::curve(&seg.edge) else { return None };
            // The spine's end parameter and the sign of a step past it.
            let (t_anchor, t_sign) = match (at_start, seg.reversed) {
                (true, false) => (c_u0, -1.0),
                (true, true) => (c_u1, 1.0),
                (false, false) => (c_u1, 1.0),
                (false, true) => (c_u0, -1.0),
            };
            let (step_len, max_steps) = match clip {
                None => {
                    let h = if (r1 - r2).abs() > 1e-12 {
                        spacing.min(0.3 * r_end).max(1e-3 * r_end)
                    } else {
                        (0.3 * r_end).max(0.05)
                    };
                    (h, ((3.0 * r_end / h).ceil() as usize).clamp(6, 64))
                }
                Some(_) => {
                    let h = spacing.min(0.3 * r_end).max(1e-3 * r_end);
                    (h, ((12.0 * r_end / h).ceil() as usize).clamp(6, 400))
                }
            };
            let r_slope_out = if (r1 - r2).abs() > 1e-12 && total_len > 1e-9 {
                let dr_ds = (r2 - r1) / total_len;
                if at_start { -dr_ds } else { dr_ds }
            } else {
                0.0
            };
            let speed = c_arc.d1(t_anchor).ok()?.d1.magnitude();
            if clip.is_some() && speed < 1e-12 {
                return None;
            }
            let (curv_vec, t_out_unit) = if clip.is_none() && (r1 - r2).abs() > 1e-12 {
                if let Ok(d2a) = c_arc.d2(t_anchor) {
                    let spd = d2a.d1.magnitude();
                    if spd > 1e-12 {
                        let t_hat = d2a.d1.scaled(t_sign / spd);
                        let kv = d2a
                            .d2
                            .subtracted(&t_hat.scaled(d2a.d2.dot(&t_hat)))
                            .scaled(1.0 / (spd * spd));
                        (kv, t_hat)
                    } else {
                        (Vec3::new(0.0, 0.0, 0.0), outward_dir)
                    }
                } else {
                    (Vec3::new(0.0, 0.0, 0.0), outward_dir)
                }
            } else {
                (Vec3::new(0.0, 0.0, 0.0), outward_dir)
            };
            let station = |k: usize| -> Option<(Pnt, Vec3)> {
                if clip.is_none() {
                    let s = step_len * k as f64;
                    let disp = t_out_unit.scaled(s).added(&curv_vec.scaled(0.5 * s * s));
                    let tan_out = t_out_unit.added(&curv_vec.scaled(s)).normalized().ok()?;
                    let n_st = if at_start { tan_out.reversed() } else { tan_out };
                    return Some((anchor_sec.e_pt.translated(&disp), n_st));
                }
                let t = t_anchor + t_sign * step_len * k as f64 / speed;
                let d = c_arc.d1(t).ok()?;
                let mut tan = d.d1.normalized().ok()?;
                if seg.reversed {
                    tan = tan.reversed();
                }
                Some((d.p, tan))
            };
            let target_clear = 0.5 * r_end;
            let mut extra = Vec::new();
            let mut done_at: Option<usize> = None;
            for k in 1..=max_steps + 1 {
                if done_at.is_some_and(|d| k > d + 1) || (done_at.is_none() && k > max_steps) {
                    break;
                }
                let r_k = (r_end + r_slope_out * step_len * k as f64).max(0.05 * r_end);
                let solved = station(k).and_then(|(e_ext, n_station)| {
                    let (x_sol, p1, p2, center, n1_3d, n2_3d) = solve_true_rolling_ball_station(
                        s1_arc.as_ref(),
                        s2_arc.as_ref(),
                        seg.s1_out,
                        seg.s2_out,
                        &e_ext,
                        &n_station,
                        c_sign,
                        r_k,
                        (r1 - r2).abs() > 1e-12,
                        guess,
                        bounds_arr,
                    )?;
                    let sec = build_true_ball_section(
                        e_ext, n_station, p1, p2, center, n1_3d, n2_3d, c_sign, r_k, k_arc_pts,
                    )
                    .ok()?;
                    Some((x_sol, sec))
                });
                let Some((x_sol, sec)) = solved else {
                    // A convex blend keeps the stations it reached.
                    break;
                };
                let (p1, p2) = (sec.p1, sec.p2);
                guess = x_sol;
                let done = match clip {
                    None => {
                        let d1 = Vec3::from_points(&anchor_sec.e_pt, &p1).dot(&outward_dir);
                        let d2 = Vec3::from_points(&anchor_sec.e_pt, &p2).dot(&outward_dir);
                        d1 > target_clear && d2 > target_clear
                    }
                    Some(pl) => {
                        let beyond = |p: &Pnt| Vec3::from_points(&pl.pt, p).dot(&pl.n_out);
                        let clear = 1e-2 * r_end;
                        sec.arc_pts.iter().all(|p| beyond(p) > clear)
                            && beyond(&sec.p1) > clear
                            && beyond(&sec.p2) > clear
                    }
                };
                extra.push(sec);
                if done && done_at.is_none() {
                    if clip.is_none() {
                        return Some(extra);
                    }
                    // One more station past the plane, so the skin is not cut in its last span.
                    done_at = Some(k);
                }
            }
            match (clip, done_at) {
                (None, _) => Some(extra),
                (Some(_), Some(_)) => Some(extra),
                // A concave blend must clear its plane, or it is left as it was.
                (Some(_), None) => None,
            }
        };

        let first_sec = sections[0].clone();
        let last_sec = sections[sections.len() - 1].clone();
        let pinched_start = first_sec.p1.distance(&first_sec.p2) < 1e-4;
        let pinched_end = last_sec.p1.distance(&last_sec.p2) < 1e-4;
        let (clip0, clip1) = if is_convex { (None, None) } else { (ends[0], ends[1]) };
        let want0 = !pinched_start && (is_convex || extend_both_for_direct || clip0.is_some());
        let want1 = !pinched_end && (is_convex || extend_both_for_direct || clip1.is_some());
        let start_ext = if want0 {
            extend_end(&chain[0], &first_sec, true, r1, clip0)
        } else {
            None
        };
        let end_ext = if want1 {
            extend_end(&chain[chain.len() - 1], &last_sec, false, r2, clip1)
        } else {
            None
        };
        if let Some(mut start_ext) = start_ext {
            extended[0] = !is_convex;
            if !start_ext.is_empty() {
                start_ext.reverse();
                start_ext.extend(sections);
                sections = start_ext;
            }
        }
        if let Some(end_ext) = end_ext {
            extended[1] = !is_convex;
            sections.extend(end_ext);
        }
    }

    Ok((sections, extended))
}

#[allow(clippy::too_many_arguments)]
fn build_true_ball_section(
    e_pt: Pnt,
    nplan: Vec3,
    p1: Pnt,
    p2: Pnt,
    center: Pnt,
    n1_3d: Vec3,
    n2_3d: Vec3,
    c_sign: f64,
    r_cur: f64,
    k_arc_pts: usize,
) -> Result<CrossSection> {
    let mut n_arc = n2_3d.crossed(&n1_3d).normalized().unwrap_or(nplan);
    if n_arc.dot(&nplan) < 0.0 {
        n_arc = n_arc.reversed();
    }
    let b_out = n1_3d.added(&n2_3d).normalized().unwrap_or(n1_3d);
    let cos_h = b_out.dot(&n1_3d).max(0.15);
    let cap_pt = center.translated(&b_out.scaled(-c_sign * r_cur / cos_h));
    let arc_pts = sample_slerp_arc(&p2, &p1, &center, r_cur, k_arc_pts)?;
    Ok(CrossSection {
        e_pt,
        cap_pt,
        nplan: n_arc,
        p1,
        p2,
        n1_perp: n1_3d,
        n2_perp: n2_3d,
        arc_pts,
        radius: r_cur,
    })
}

/// Sample rolling-ball cross-sections for a variable-radius `Plane`–`Cylinder` circular edge.
pub(crate) fn sample_var_rad_plane_cyl_sections(
    center: &Pnt,
    z_dir: &Dir,
    x_dir: &Dir,
    y_dir: &Dir,
    radius_cyl: f64,
    u0: f64,
    u1: f64,
    is_full: bool,
    n_p_sign: f64,
    n_r_sign: f64,
    is_convex: bool,
    r1: f64,
    r2: f64,
    k_arc_pts: usize,
) -> Result<Vec<CrossSection>> {
    let x_v = Vec3::from_dir(x_dir);
    let y_v = Vec3::from_dir(y_dir);
    let z_v = Vec3::from_dir(z_dir);

    let n_steps: usize = if is_full { 48 } else { 32 };
    let i_end = if is_full { n_steps - 1 } else { n_steps };
    let mut sections = Vec::with_capacity(i_end + 1);

    let wp_r = if is_convex { -n_r_sign } else { n_r_sign };
    let wc_z = if is_convex { -n_p_sign } else { n_p_sign };
    let c_sign = if is_convex { -1.0 } else { 1.0 };

    for i in 0..=i_end {
        let frac = i as f64 / n_steps as f64;
        let ang = u0 + frac * (u1 - u0);
        let r_cur = if is_full {
            // Smooth periodic cosine blend between r1 (at u=0) and r2 (at u=PI) if full circle.
            0.5 * (r1 + r2) + 0.5 * (r1 - r2) * (2.0 * PI * frac).cos()
        } else {
            r1 + (r2 - r1) * frac
        };
        if !r_cur.is_finite() || r_cur <= 1e-9 {
            return Err(Error::Domain("variable fillet radius must be positive"));
        }
        if radius_cyl + wp_r * r_cur <= 1e-4 {
            return Err(Error::RadiusTooBig("variable fillet radius exceeds cylinder radius"));
        }
        let r_hat = x_v.scaled(ang.cos()).added(&y_v.scaled(ang.sin()));
        let t_hat = x_v.scaled(-ang.sin()).added(&y_v.scaled(ang.cos()));
        let e_pt = center.translated(&r_hat.scaled(radius_cyl));
        let n1_perp = z_v.scaled(n_p_sign); // Plane normal
        let n2_perp = r_hat.scaled(n_r_sign); // Cylinder normal
        let p1 = e_pt.translated(&r_hat.scaled(wp_r * r_cur));
        let p2 = e_pt.translated(&z_v.scaled(wc_z * r_cur));
        let c_arc = p1.translated(&n1_perp.scaled(c_sign * r_cur));
        let arc_pts = sample_slerp_arc(&p2, &p1, &c_arc, r_cur, k_arc_pts)?;
        sections.push(CrossSection {
            e_pt,
            cap_pt: e_pt,
            nplan: t_hat,
            p1,
            p2,
            n1_perp,
            n2_perp,
            arc_pts,
            radius: r_cur,
        });
    }
    Ok(sections)
}

/// Build a ruled `BSplineSurface` connecting two rail `BSplineCurve`s that share identical
/// `(knots, mults, degree)` in U. `v = 0` is `c_bot`, `v = 1` is `c_top`.
fn make_ruled_surface(c_bot: &BSplineCurve, c_top: &BSplineCurve) -> Result<BSplineSurface> {
    let n_u = c_bot.nb_poles();
    if c_top.nb_poles() != n_u {
        return Err(Error::Construction("ruled surface pole count mismatch"));
    }
    let mut poles = Vec::with_capacity((n_u as usize) * 2);
    for i in 1..=n_u {
        poles.push(c_bot.pole(i)?);
        poles.push(c_top.pole(i)?);
    }
    Ok(BSplineSurface::new(
        &poles,
        2,
        c_bot.knots(),
        &[0.0, 1.0],
        c_bot.multiplicities(),
        &[2, 2],
        c_bot.degree(),
        1,
        false,
        false,
    )?)
}

/// Attach a straight-line degree-1 `BSplineCurve2d` pcurve matching the edge's exact `[t1, t2]` range.
fn attach_uv_line_pcurve(
    bb: &BRepBuilder,
    e: &Edge,
    face: &Face,
    uv_start: Pnt2d,
    uv_end: Pnt2d,
) -> Result<()> {
    let (mut t1, mut t2) = brep_tool::range(e);
    if (t2 - t1).abs() < 1e-12 {
        if brep_tool::degenerated(e) {
            t1 = 0.0;
            t2 = 1.0;
        } else {
            return Ok(());
        }
    }
    let pc = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
        vec![uv_start, uv_end],
        vec![t1, t2],
        vec![2, 2],
        1,
        false,
    )?));
    bb.update_edge_pcurve_face(e, Some(pc), face, TOL)?;
    if brep_tool::degenerated(e) {
        bb.range(e, t1, t2, false)?;
    }
    bb.same_parameter(e, true)?;
    bb.same_range(e, true)?;
    Ok(())
}

/// Create a 4-edge rectangular UV face on `surf` covering `[u0, u1] × [v0, v1]`.
///
/// Edge conventions (underlying unoriented ranges):
/// - `e_bot`: `u: u0 -> u1` at `v = v0` (used `Forward` in wire)
/// - `e_right`: `v: v0 -> v1` at `u = u1` (used `Forward` in wire)
/// - `e_top`: `u: u0 -> u1` at `v = v1` (used `Reversed` in wire)
/// - `e_left`: `v: v0 -> v1` at `u = u0` (used `Reversed` in wire)
#[allow(clippy::too_many_arguments)]
fn make_uv_quad_face(
    bb: &BRepBuilder,
    surf: Arc<Surface>,
    e_bot: &Edge,
    e_right: &Edge,
    e_top: &Edge,
    e_left: &Edge,
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
) -> Result<Face> {
    let face = bb.make_face(Some(surf), TOL);
    let wire = bb.make_wire();
    bb.add(&wire, &e_bot.oriented(Orientation::Forward))?;
    bb.add(&wire, &e_right.oriented(Orientation::Forward))?;
    bb.add(&wire, &e_top.oriented(Orientation::Reversed))?;
    bb.add(&wire, &e_left.oriented(Orientation::Reversed))?;
    wire.set_closed(true);
    bb.add(&face, &wire)?;

    attach_uv_line_pcurve(bb, e_bot, &face, Pnt2d::new(u0, v0), Pnt2d::new(u1, v0))?;
    attach_uv_line_pcurve(bb, e_right, &face, Pnt2d::new(u1, v0), Pnt2d::new(u1, v1))?;
    attach_uv_line_pcurve(bb, e_top, &face, Pnt2d::new(u0, v1), Pnt2d::new(u1, v1))?;
    attach_uv_line_pcurve(bb, e_left, &face, Pnt2d::new(u0, v0), Pnt2d::new(u0, v1))?;

    Ok(face)
}

/// Build an edge on `curve` over `[t0, t1]` between existing vertices `v0` and `v1`.
fn make_curve_edge(curve: Arc<Curve>, v0: &Vertex, v1: &Vertex, t0: f64, t1: f64) -> Result<Edge> {
    let bb = BRepBuilder;
    let pv0 = brep_tool::pnt(v0);
    if let Ok(q0) = curve.d0(t0) {
        let d0 = q0.distance(&pv0);
        if d0 > brep_tool::tolerance_vertex(v0) && d0 < 1e-3 {
            let _ = bb.update_vertex(v0, &pv0, d0 * 1.5);
        }
    }
    let pv1 = brep_tool::pnt(v1);
    if let Ok(q1) = curve.d0(t1) {
        let d1 = q1.distance(&pv1);
        if d1 > brep_tool::tolerance_vertex(v1) && d1 < 1e-3 {
            let _ = bb.update_vertex(v1, &pv1, d1 * 1.5);
        }
    }
    Ok(MakeEdge::curve_vertices_params(&curve, v0, v1, t0, t1)?
        .edge()?
        .clone())
}

/// Project a 3D `BSplineCurve` onto a `Plane` as an exact `BSplineCurve2d` (same knots, mults, weights, degree).
fn project_bspline_to_plane_2d(c: &BSplineCurve, pos: &Ax3) -> Result<Arc<Curve2d>> {
    let n = c.nb_poles();
    let mut poles_2d = Vec::with_capacity(n as usize);
    for i in 1..=n {
        let p = c.pole(i)?;
        let (u, v) = elslib::plane_parameters(pos, &p);
        poles_2d.push(Pnt2d::new(u, v));
    }
    let c2d = if c.is_rational() {
        let mut weights = Vec::with_capacity(n as usize);
        for i in 1..=n {
            weights.push(c.weight(i)?);
        }
        BSplineCurve2d::new_rational(
            poles_2d,
            weights,
            c.knots().to_vec(),
            c.multiplicities().to_vec(),
            c.degree(),
            c.is_periodic(),
        )?
    } else {
        BSplineCurve2d::new(
            poles_2d,
            c.knots().to_vec(),
            c.multiplicities().to_vec(),
            c.degree(),
            c.is_periodic(),
        )?
    };
    Ok(Arc::new(Curve2d::BSpline(c2d)))
}

/// Build a planar end-cap face from 5 cyclic cross-section edges `[e0, e1, e2, e3, e4]`,
/// oriented with outward normal `cap_normal` (pointing away from the tool interior).
///
/// The 5 edges are each traversed `Forward` if `forward_loop` is true, or `Reversed` in reverse
/// order if `forward_loop` is false (so the cap matches adjacent strip orientations consistently).
fn make_planar_cap_face(
    bb: &BRepBuilder,
    origin: Pnt,
    cap_normal: Dir,
    edges_fwd: &[Edge; 5],
    use_reversed_loop: bool,
) -> Result<Face> {
    let pln = Pln::from_pnt_dir(origin, cap_normal);
    let pos = *pln.position();

    // Check signed area of the proposed wire in `pos` so the planar face normal matches
    // the wire's CCW winding (BRepCheck requires CCW outer wire on Forward face).
    let sample_loop_area = |pos_check: &Ax3| -> f64 {
        let mut pts = Vec::new();
        for e in edges_fwd {
            let (v0, v1) = top_exp::vertices(e, false);
            let p0 = brep_tool::pnt(&v0);
            let p1 = brep_tool::pnt(&v1);
            let (u0, w0) = elslib::plane_parameters(pos_check, &p0);
            let (u1, w1) = elslib::plane_parameters(pos_check, &p1);
            pts.push((u0, w0, u1, w1));
        }
        let mut area = 0.0;
        for (u0, w0, u1, w1) in pts {
            area += u0 * w1 - u1 * w0;
        }
        if use_reversed_loop { -area } else { area }
    };

    // A plane's (u, v) are along its X and Y: reversing only Z would flip the normal but leave the
    // loop clockwise in (u, v), which BRepCheck reports as BadOrientationOfSubshape. Reverse Y too.
    let final_pos = if sample_loop_area(&pos) >= 0.0 {
        pos
    } else {
        let mut rev = pos;
        rev.y_reverse();
        rev.z_reverse();
        rev
    };

    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(final_pos))));
    let face = bb.make_face(Some(surf), TOL);
    let wire = bb.make_wire();
    if use_reversed_loop {
        for e in edges_fwd.iter().rev() {
            bb.add(&wire, &e.oriented(Orientation::Reversed))?;
        }
    } else {
        for e in edges_fwd {
            bb.add(&wire, &e.oriented(Orientation::Forward))?;
        }
    }
    wire.set_closed(true);
    bb.add(&face, &wire)?;

    // Attach exact 2D pcurves on the planar cap face for all 5 edges.
    for e in edges_fwd {
        let (c_opt, _, t1, t2) = brep_tool::curve(e);
        if let Some(c3) = c_opt {
            match c3.as_ref() {
                Curve::BSpline(bs) => {
                    let pc = project_bspline_to_plane_2d(bs, &final_pos)?;
                    bb.update_edge_pcurve_face(e, Some(pc), &face, TOL)?;
                    bb.same_parameter(e, true)?;
                    bb.same_range(e, true)?;
                }
                _ => {
                    let p0 = c3.d0(t1)?;
                    let p1 = c3.d0(t2)?;
                    let (u0, w0) = elslib::plane_parameters(&final_pos, &p0);
                    let (u1, w1) = elslib::plane_parameters(&final_pos, &p1);
                    attach_uv_line_pcurve(bb, e, &face, Pnt2d::new(u0, w0), Pnt2d::new(u1, w1))?;
                }
            }
        }
    }

    Ok(face)
}

/// Assemble a closed shell into a positive-volume `Solid`.
fn assemble_positive_solid(faces: &[Face]) -> Result<(Shape, bool)> {
    let bb = BRepBuilder;
    let shell = bb.make_shell();
    for f in faces {
        bb.add(shell.as_shape(), f.as_shape())?;
    }
    shell.as_shape().set_closed(true);
    let solid = MakeSolid::from_shells(&[shell])?.solid().clone();
    let vol = shape_volume(solid.as_shape());
    if vol.abs() <= 1e-12 {
        return Err(Error::Construction("degenerate rolling-ball tool solid"));
    }
    if vol < 0.0 {
        // Flip the shell (and preserve positive volume).
        let mut smap = occt_topo::IndexedMapOfShape::new();
        top_exp::map_shapes(solid.as_shape(), ShapeEnum::Shell, &mut smap);
        let sh = to_shell(smap.find_key(1))?;
        let rev_sh = to_shell(&sh.as_shape().reversed())?;
        let rev_sol = MakeSolid::from_shells(&[rev_sh])?.solid().clone();
        Ok((rev_sol.into_shape(), true))
    } else {
        Ok((solid.into_shape(), false))
    }
}

/// Choose a safe backing margin for all sampled rolling-ball cross-sections.
/// For concave fillets, guarantees all backing points `(B1, Bc, B2)` stay strictly `State::In`.
fn choose_safe_margin(
    clf: &mut SolidClassifier,
    sections: &[CrossSection],
    is_convex: bool,
    end_planes: &[ConcaveEndPlane],
) -> f64 {
    // Backing points beyond an end plane are cut away with the tool's ends: they need not be in.
    let beyond = |p: &Pnt| {
        end_planes
            .iter()
            .any(|pl| Vec3::from_points(&pl.pt, p).dot(&pl.n_out) > 0.0)
    };
    let min_r = sections
        .iter()
        .map(|s| s.radius)
        .fold(f64::INFINITY, f64::min);
    let max_m = (min_r * 0.25).clamp(0.02, 0.4);
    if is_convex {
        return max_m;
    }

    let mut d = max_m;
    for _ in 0..10 {
        let mut all_in = true;
        // Check every 2nd section for speed + full coverage.
        for (idx, sec) in sections.iter().enumerate() {
            if idx % 2 != 0 && idx + 1 != sections.len() {
                continue;
            }
            let (b1, bc, b2) = compute_backing_points(sec, false, d);
            let out = |clf: &mut SolidClassifier, p: &Pnt| !beyond(p) && classify_pnt(clf, p) != State::In;
            if out(clf, &b1) || out(clf, &b2) || out(clf, &bc) {
                all_in = false;
                break;
            }
        }
        if all_in {
            return d;
        }
        d *= 0.5;
        if d < 1e-3 {
            break;
        }
    }
    d.max(1e-3)
}

/// Compute the 3 backing points `(B1, Bc, B2)` in the section normal plane for margin `m`.
fn compute_backing_points(sec: &CrossSection, is_convex: bool, m: f64) -> (Pnt, Pnt, Pnt) {
    let s_dir = if is_convex { 1.0 } else { -1.0 };
    let b1 = sec.p1.translated(&sec.n1_perp.scaled(s_dir * m));
    let b2 = sec.p2.translated(&sec.n2_perp.scaled(s_dir * m));

    let ndot = sec.n1_perp.dot(&sec.n2_perp).clamp(-0.9999, 0.9999);
    let theta = PI - ndot.acos();
    let sin_h = (0.5 * theta).sin().max(0.15);
    let b_out = sec
        .n1_perp
        .added(&sec.n2_perp)
        .normalized()
        .unwrap_or(sec.n1_perp);
    let bc = sec.cap_pt.translated(&b_out.scaled(s_dir * m / sin_h));
    (b1, bc, b2)
}

/// Skin sampled rolling-ball cross-sections into a watertight closed `Solid` (using 2 non-periodic
/// halves for closed loops, or 1 open strip + 2 planar end-caps for open curves).
///
/// Returns `(tool_solid, blend_faces)`.
pub(crate) fn skin_sections_to_tool_solid(
    clf: &mut SolidClassifier,
    sections: &[CrossSection],
    is_closed: bool,
    is_convex: bool,
) -> Result<(Shape, Vec<Shape>)> {
    skin_sections_to_tool_solid_to_planes(clf, sections, is_closed, is_convex, &[])
}

/// [`skin_sections_to_tool_solid`] for a tool that will be cut back to `end_planes`.
fn skin_sections_to_tool_solid_to_planes(
    clf: &mut SolidClassifier,
    sections: &[CrossSection],
    is_closed: bool,
    is_convex: bool,
    end_planes: &[ConcaveEndPlane],
) -> Result<(Shape, Vec<Shape>)> {
    if sections.len() < 3 {
        return Err(Error::Construction("too few rolling-ball sections"));
    }
    let margin = choose_safe_margin(clf, sections, is_convex, end_planes);
    skin_sections_with_backing(sections, is_closed, &|sec: &CrossSection| {
        compute_backing_points(sec, is_convex, margin)
    })
}

/// Skin sections into a closed solid: the round through each section's arc, closed by the faces
/// through each section's three `backing` points. Returns `(solid, blend_faces)`.
fn skin_sections_with_backing(
    sections: &[CrossSection],
    is_closed: bool,
    backing: &dyn Fn(&CrossSection) -> (Pnt, Pnt, Pnt),
) -> Result<(Shape, Vec<Shape>)> {
    if sections.len() < 3 {
        return Err(Error::Construction("too few rolling-ball sections"));
    }

    // Build point grids:
    // - `arc_grid[i][j]` for `j in 0..k_arc` (`j=0` is P2, `j=k_arc-1` is P1)
    // - `back_grid[i][0..3]` = [B1, Bc, B2]
    let mut arc_grid: Vec<Vec<[f64; 3]>> = Vec::with_capacity(sections.len());
    let mut back_grid: Vec<Vec<[f64; 3]>> = Vec::with_capacity(sections.len());
    for sec in sections {
        let row_arc: Vec<[f64; 3]> = sec.arc_pts.iter().map(|p| [p.x(), p.y(), p.z()]).collect();
        let (b1, bc, b2) = backing(sec);
        arc_grid.push(row_arc);
        back_grid.push(vec![
            [b1.x(), b1.y(), b1.z()],
            [bc.x(), bc.y(), bc.z()],
            [b2.x(), b2.y(), b2.z()],
        ]);
    }

    // Interpolate with IsoParametric (uniform) parametrization so `blend_full` and `back_full`
    // share IDENTICAL U-knots, U-mults, and U-degree!
    let mut blend_full = points_to_bspline_surface::interpolate(
        &arc_grid,
        ParametrizationType::IsoParametric,
        is_closed,
    )
    .map_err(|e| Error::Message(e.to_string()))?;
    let mut back_full = points_to_bspline_surface::interpolate(
        &back_grid,
        ParametrizationType::IsoParametric,
        is_closed,
    )
    .map_err(|e| Error::Message(e.to_string()))?;

    let bb = BRepBuilder;

    if is_closed {
        // Convert periodic -> clamped non-periodic on [u0, u1], then split into 2 clean non-periodic halves!
        blend_full.set_u_not_periodic();
        back_full.set_u_not_periodic();

        let (u0, u1, v0, v1) = blend_full.bounds();
        let (_, _, bv0, bv1) = back_full.bounds();
        let u_mid = 0.5 * (u0 + u1);
        let bv_mid = 0.5 * (bv0 + bv1);

        let build_half_surfaces = |ua: f64, ub: f64| -> Result<[BSplineSurface; 5]> {
            let mut b_seg = blend_full.clone();
            b_seg.segment(ua, ub, v0, v1, 1e-7, 1e-7)?;
            let mut k_seg = back_full.clone();
            k_seg.segment(ua, ub, bv0, bv1, 1e-7, 1e-7)?;

            let Curve::BSpline(c_p2) = b_seg.v_iso(v0)? else {
                return Err(Error::Construction("expected BSpline v_iso"));
            };
            let Curve::BSpline(c_p1) = b_seg.v_iso(v1)? else {
                return Err(Error::Construction("expected BSpline v_iso"));
            };
            let Curve::BSpline(c_b1) = k_seg.v_iso(bv0)? else {
                return Err(Error::Construction("expected BSpline v_iso"));
            };
            let Curve::BSpline(c_bc) = k_seg.v_iso(bv_mid)? else {
                return Err(Error::Construction("expected BSpline v_iso"));
            };
            let Curve::BSpline(c_b2) = k_seg.v_iso(bv1)? else {
                return Err(Error::Construction("expected BSpline v_iso"));
            };

            let s1 = make_ruled_surface(&c_p1, &c_b1)?;
            let s2 = make_ruled_surface(&c_b1, &c_bc)?;
            let s3 = make_ruled_surface(&c_bc, &c_b2)?;
            let s4 = make_ruled_surface(&c_b2, &c_p2)?;
            Ok([b_seg, s1, s2, s3, s4])
        };

        let surfs_h0 = build_half_surfaces(u0, u_mid)?;
        let surfs_h1 = build_half_surfaces(u_mid, u1)?;

        // 5 vertices at u0 (rail 0..5: P2, P1, B1, Bc, B2) and 5 vertices at u_mid.
        let v_at_u = |s_arr: &[BSplineSurface; 5], u_val: f64| -> Result<[Vertex; 5]> {
            let mut vs = Vec::with_capacity(5);
            for k in 0..5 {
                let (_, _, vk0, _) = s_arr[k].bounds();
                let pt = s_arr[k].d0(u_val, vk0)?;
                vs.push(bb.make_vertex(&pt, TOL));
            }
            Ok(vs.try_into().unwrap())
        };
        let verts_0 = v_at_u(&surfs_h0, u0)?;
        let verts_m = v_at_u(&surfs_h0, u_mid)?;

        // 5 cross-section edges at u0 and 5 at u_mid.
        let make_cross_edges = |s_arr: &[BSplineSurface; 5],
                                u_val: f64,
                                vs: &[Vertex; 5]|
         -> Result<[Edge; 5]> {
            let mut es = Vec::with_capacity(5);
            for k in 0..5 {
                let (_, _, vk0, vk1) = s_arr[k].bounds();
                let c = Arc::new(s_arr[k].u_iso(u_val)?);
                let e = make_curve_edge(c, &vs[k], &vs[(k + 1) % 5], vk0, vk1)?;
                es.push(e);
            }
            Ok(es.try_into().unwrap())
        };
        let cross_0 = make_cross_edges(&surfs_h0, u0, &verts_0)?;
        let cross_m = make_cross_edges(&surfs_h0, u_mid, &verts_m)?;

        // 5 longitudinal rail edges for half 0 (u0 -> u_mid) and 5 for half 1 (u_mid -> u1).
        let make_rail_edges = |s_arr: &[BSplineSurface; 5],
                               ua: f64,
                               ub: f64,
                               va: &[Vertex; 5],
                               vb: &[Vertex; 5]|
         -> Result<[Edge; 5]> {
            let mut es = Vec::with_capacity(5);
            for k in 0..5 {
                let (_, _, vk0, _) = s_arr[k].bounds();
                let c = Arc::new(s_arr[k].v_iso(vk0)?);
                let e = make_curve_edge(c, &va[k], &vb[k], ua, ub)?;
                es.push(e);
            }
            Ok(es.try_into().unwrap())
        };
        let rails_0 = make_rail_edges(&surfs_h0, u0, u_mid, &verts_0, &verts_m)?;
        let rails_1 = make_rail_edges(&surfs_h1, u_mid, u1, &verts_m, &verts_0)?;

        // Build all 10 faces (5 for half 0 + 5 for half 1).
        let mut faces = Vec::with_capacity(10);
        let mut blend_faces = Vec::with_capacity(2);
        for k in 0..5 {
            let (_, _, vk0, vk1) = surfs_h0[k].bounds();
            let f0 = make_uv_quad_face(
                &bb,
                Arc::new(Surface::BSpline(surfs_h0[k].clone())),
                &rails_0[k],
                &cross_m[k],
                &rails_0[(k + 1) % 5],
                &cross_0[k],
                u0,
                u_mid,
                vk0,
                vk1,
            )?;
            let f1 = make_uv_quad_face(
                &bb,
                Arc::new(Surface::BSpline(surfs_h1[k].clone())),
                &rails_1[k],
                &cross_0[k],
                &rails_1[(k + 1) % 5],
                &cross_m[k],
                u_mid,
                u1,
                vk0,
                vk1,
            )?;
            if k == 0 {
                blend_faces.push(f0.as_shape().clone());
                blend_faces.push(f1.as_shape().clone());
            }
            faces.push(f0);
            faces.push(f1);
        }

        let (solid, flipped) = assemble_positive_solid(&faces)?;
        if flipped {
            for bf in &mut blend_faces {
                *bf = bf.reversed();
            }
        }
        Ok((solid, blend_faces))
    } else {
        // Open curve: 5 lateral BSpline faces + 2 planar end-cap faces!
        let (mut u0, mut u1, v0, v1) = blend_full.bounds();
        let (_, _, bv0, bv1) = back_full.bounds();
        let pinched_start = sections.first().is_some_and(|s| s.p1.distance(&s.p2) < 1e-4);
        let pinched_end = sections.last().is_some_and(|s| s.p1.distance(&s.p2) < 1e-4);
        if pinched_start || pinched_end {
            let span = u1 - u0;
            let mut u_lo = u0;
            let mut u_hi = u1;
            if pinched_start {
                for &frac in &[1e-3, 3e-3, 1e-2, 2e-2, 5e-2] {
                    let cand = u0 + frac * span;
                    if let (Ok(pa), Ok(pb)) = (blend_full.d0(cand, v0), blend_full.d0(cand, v1)) {
                        if pa.distance(&pb) >= 1e-3 {
                            u_lo = cand;
                            break;
                        }
                    }
                }
            }
            if pinched_end {
                for &frac in &[1e-3, 3e-3, 1e-2, 2e-2, 5e-2] {
                    let cand = u1 - frac * span;
                    if let (Ok(pa), Ok(pb)) = (blend_full.d0(cand, v0), blend_full.d0(cand, v1)) {
                        if pa.distance(&pb) >= 1e-3 {
                            u_hi = cand;
                            break;
                        }
                    }
                }
            }
            if u_hi > u_lo + 1e-6 && (u_lo > u0 || u_hi < u1) {
                blend_full.segment(u_lo, u_hi, v0, v1, 1e-7, 1e-7)?;
                back_full.segment(u_lo, u_hi, bv0, bv1, 1e-7, 1e-7)?;
                let (nu0, nu1, _, _) = blend_full.bounds();
                u0 = nu0;
                u1 = nu1;
            }
        }
        let bv_mid = 0.5 * (bv0 + bv1);

        let Curve::BSpline(c_p2) = blend_full.v_iso(v0)? else {
            return Err(Error::Construction("expected BSpline v_iso"));
        };
        let Curve::BSpline(c_p1) = blend_full.v_iso(v1)? else {
            return Err(Error::Construction("expected BSpline v_iso"));
        };
        let Curve::BSpline(c_b1) = back_full.v_iso(bv0)? else {
            return Err(Error::Construction("expected BSpline v_iso"));
        };
        let Curve::BSpline(c_bc) = back_full.v_iso(bv_mid)? else {
            return Err(Error::Construction("expected BSpline v_iso"));
        };
        let Curve::BSpline(c_b2) = back_full.v_iso(bv1)? else {
            return Err(Error::Construction("expected BSpline v_iso"));
        };

        let surfs: [BSplineSurface; 5] = [
            blend_full,
            make_ruled_surface(&c_p1, &c_b1)?,
            make_ruled_surface(&c_b1, &c_bc)?,
            make_ruled_surface(&c_bc, &c_b2)?,
            make_ruled_surface(&c_b2, &c_p2)?,
        ];

        let mut v_start_vec = Vec::with_capacity(5);
        let mut v_end_vec = Vec::with_capacity(5);
        for k in 0..5 {
            let (_, _, vk0, _) = surfs[k].bounds();
            v_start_vec.push(bb.make_vertex(&surfs[k].d0(u0, vk0)?, TOL));
            v_end_vec.push(bb.make_vertex(&surfs[k].d0(u1, vk0)?, TOL));
        }
        let v_start: [Vertex; 5] = v_start_vec.try_into().unwrap();
        let v_end: [Vertex; 5] = v_end_vec.try_into().unwrap();

        let mut c_start_vec = Vec::with_capacity(5);
        let mut c_end_vec = Vec::with_capacity(5);
        let mut rails_vec = Vec::with_capacity(5);
        for k in 0..5 {
            let (_, _, vk0, vk1) = surfs[k].bounds();
            let cs = Arc::new(surfs[k].u_iso(u0)?);
            let ce = Arc::new(surfs[k].u_iso(u1)?);
            let cr = Arc::new(surfs[k].v_iso(vk0)?);
            c_start_vec.push(make_curve_edge(cs, &v_start[k], &v_start[(k + 1) % 5], vk0, vk1)?);
            c_end_vec.push(make_curve_edge(ce, &v_end[k], &v_end[(k + 1) % 5], vk0, vk1)?);
            rails_vec.push(make_curve_edge(cr, &v_start[k], &v_end[k], u0, u1)?);
        }
        let cross_start: [Edge; 5] = c_start_vec.try_into().unwrap();
        let cross_end: [Edge; 5] = c_end_vec.try_into().unwrap();
        let rails: [Edge; 5] = rails_vec.try_into().unwrap();

        let mut faces = Vec::with_capacity(7);
        let mut blend_faces = Vec::with_capacity(1);
        for k in 0..5 {
            let (_, _, vk0, vk1) = surfs[k].bounds();
            let f = make_uv_quad_face(
                &bb,
                Arc::new(Surface::BSpline(surfs[k].clone())),
                &rails[k],
                &cross_end[k],
                &rails[(k + 1) % 5],
                &cross_start[k],
                u0,
                u1,
                vk0,
                vk1,
            )?;
            if k == 0 {
                blend_faces.push(f.as_shape().clone());
            }
            faces.push(f);
        }

        // Start cap at u0: lateral strips use `cross_start[k]` as Reversed, so start cap uses
        // them Forward! End cap at u1: lateral strips use `cross_end[k]` as Forward, so end cap
        // uses them Reversed!
        let n_start = Dir::from_vec(sections[0].nplan.reversed())?;
        let n_end = Dir::from_vec(sections[sections.len() - 1].nplan)?;
        let cap_start = make_planar_cap_face(&bb, sections[0].cap_pt, n_start, &cross_start, false)?;
        let cap_end = make_planar_cap_face(
            &bb,
            sections[sections.len() - 1].cap_pt,
            n_end,
            &cross_end,
            true,
        )?;
        // Orient end caps consistently with lateral strips (check signed volume contribution:
        // start cap uses cross_start Forward -> edge orientation opposite to strip's Reversed!).
        // Note: if make_planar_cap_face flipped the plane normal to keep wire CCW, we must check
        // whether the cap's normal agrees with lateral faces — easiest and 100% exact is to check
        // edge orientation agreement: strip k uses cross_start[k] Reversed, so cap_start MUST use
        // cross_start[k] Forward (which it does when face is Forward!).
        let cap_start = fix_cap_face_orientation(cap_start, &cross_start[0], Orientation::Forward);
        let cap_end = fix_cap_face_orientation(cap_end, &cross_end[0], Orientation::Reversed);
        faces.push(cap_start);
        faces.push(cap_end);

        let (solid, flipped) = assemble_positive_solid(&faces)?;
        if flipped {
            for bf in &mut blend_faces {
                *bf = bf.reversed();
            }
        }
        Ok((solid, blend_faces))
    }
}

/// Ensure `cap_face` uses `ref_edge` with `desired_ori` when taking face orientation into account.
fn fix_cap_face_orientation(cap_face: Face, ref_edge: &Edge, desired_ori: Orientation) -> Face {
    let mut ex = occt_topo::Explorer::find(cap_face.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let e = ex.current();
        if e.is_same(ref_edge.as_shape()) {
            let eff_ori = e.orientation();
            if eff_ori != desired_ori {
                return to_face(&cap_face.as_shape().reversed()).unwrap_or(cap_face);
            }
            break;
        }
        ex.next();
    }
    cap_face
}

/// Top-level rolling-ball tool builder for a curved spine chain (`Cylinder`–`Cylinder`,
/// `Plane`–`BSpline`, `Cylinder`–`BSpline`, `BSpline`–`BSpline`, etc.).
pub(crate) fn build_rolling_ball_tool(
    clf: &mut SolidClassifier,
    chain: &[RollingBallSegment],
    is_closed: bool,
    is_convex: bool,
    r1: f64,
    r2: f64,
) -> Result<(Shape, Vec<Shape>)> {
    let k_arc = 9usize;
    let sections = sample_rolling_ball_sections(chain, is_closed, is_convex, r1, r2, k_arc)?;
    skin_sections_to_tool_solid(clf, &sections, is_closed, is_convex)
}

/// [`build_rolling_ball_tool`] for an open concave chain carried past the ends that have an end
/// plane (see [`sample_rolling_ball_sections_ext`]). Returns the tool, its blend faces and which
/// ends were carried past: the caller cuts the tool back to those ends' planes.
#[allow(clippy::too_many_arguments)]
pub(crate) fn build_rolling_ball_tool_to_end_planes(
    clf: &mut SolidClassifier,
    chain: &[RollingBallSegment],
    r1: f64,
    r2: f64,
    ends: [Option<ConcaveEndPlane>; 2],
) -> Result<(Shape, Vec<Shape>, [bool; 2])> {
    let k_arc = 9usize;
    let (sections, extended) = sample_rolling_ball_sections_ext(chain, false, false, r1, r2, k_arc, ends, false, None)?;
    let planes: Vec<ConcaveEndPlane> = (0..2).filter(|&k| extended[k]).filter_map(|k| ends[k]).collect();
    let (tool, blends) = skin_sections_to_tool_solid_to_planes(clf, &sections, false, false, &planes)?;
    Ok((tool, blends, extended))
}

/// Build an exact variable-radius tool solid for a straight `Planar`–`Planar` edge (`r1 != r2`)
/// at ANY dihedral angle `0 < θ < π`, convex OR concave!
///
/// Uses an EXACT rational quadratic × linear `BSplineSurface` (`3 × 2` poles, weights `[1, sin(θ/2), 1]`)
/// for the fillet blend face, 4 exact planar/ruled backing faces, and 2 exact planar end caps.
#[allow(clippy::too_many_arguments)]
/// Middle weight of the rational quadratic `(T2, E, T1)` that is the section, square to a straight
/// edge between two planes, of the envelope of the rolling balls of a radius linear along the edge.
///
/// The balls are OCCT's (`BlendFunc_EvolRad`): radius `r(s) = r0 + slope·s`, centre `r(s)` from both
/// planes in the plane square to the edge at `s`, touching them at `T1`, `T2`. OCCT's surface is the
/// circle through those points in that plane (weight `sin(θ/2)`), which is not tangent to the balls
/// once the radius varies. Their envelope is the right circular cone with its apex on the edge where
/// `r = 0`, its axis the line of centres and `sin α = |dr/dσ|` along it; it touches the planes along the
/// same lines `T1(s)`, `T2(s)`, so its section square to the edge is still a conic tangent to both
/// planes at `T1`, `T2`, and the sections are homothetic from the apex: one weight serves them all.
pub(crate) fn envelope_section_weight(n1: &Vec3, n2: &Vec3, is_convex: bool, slope: f64) -> Result<f64> {
    let ndot = n1.dot(n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
    let half = 0.5 * (PI - ndot.acos());
    let (sin_h, tan_h) = (half.sin(), half.tan());
    if slope.abs() < 1e-12 {
        return Ok(sin_h);
    }
    let (w1, w2) = if is_convex {
        (
            n2.reversed().added(&n1.scaled(ndot)).normalized()?,
            n1.reversed().added(&n2.scaled(ndot)).normalized()?,
        )
    } else {
        (
            n2.subtracted(&n1.scaled(ndot)).normalized()?,
            n1.subtracted(&n2.scaled(ndot)).normalized()?,
        )
    };
    let b_out = n1.added(n2).normalized()?;
    // Centres run from the edge along m: inside the solid for a convex edge, outside for a concave one.
    let m = b_out.scaled(if is_convex { -1.0 } else { 1.0 } / sin_h);
    let u_e = n1.crossed(n2).normalized()?;
    // Section at s = 0 with r = 1; the edge point is the origin.
    let apex = u_e.scaled(-1.0 / slope);
    let axis = u_e.added(&m.scaled(slope));
    let sin_a = slope.abs() / axis.magnitude();
    if sin_a >= 1.0 - 1e-9 {
        return Err(Error::Domain("variable radius grows faster than its balls move: no envelope"));
    }
    let d_hat = axis.normalized()?;
    let cos2 = 1.0 - sin_a * sin_a;
    let t1 = w1.scaled(1.0 / tan_h);
    let t2 = w2.scaled(1.0 / tan_h);
    let mid = t1.added(&t2).scaled(0.5);
    // Shoulder point mid + λ(E − mid) on the cone, E = origin.
    let q0 = mid.subtracted(&apex);
    let d = mid.reversed();
    let (qd, dd) = (q0.dot(&d_hat), d.dot(&d_hat));
    let a = dd * dd - cos2 * d.dot(&d);
    let b = 2.0 * (qd * dd - cos2 * q0.dot(&d));
    let c = qd * qd - cos2 * q0.dot(&q0);
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 || a.abs() < 1e-300 {
        return Err(Error::Construction("rolling-ball envelope section"));
    }
    let sq = disc.sqrt();
    let lam = [(-b - sq) / (2.0 * a), (-b + sq) / (2.0 * a)]
        .into_iter()
        .find(|l| *l > 1e-12 && *l < 1.0 - 1e-12)
        .ok_or(Error::Construction("rolling-ball envelope section"))?;
    Ok(lam / (1.0 - lam))
}

pub(crate) fn build_var_rad_planar_tool(
    p0: &Pnt,
    u_e: &Dir,
    len: f64,
    n1: &Vec3,
    n2: &Vec3,
    is_convex: bool,
    r1: f64,
    r2: f64,
    ext0: f64,
    ext1: f64,
    margin: f64,
    envelope: bool,
) -> Result<(Shape, Option<Shape>)> {
    let ue_v = Vec3::from_dir(u_e);
    let ndot = n1.dot(n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
    let theta = PI - ndot.acos();
    let half = 0.5 * theta;
    let sin_h = half.sin();
    let tan_h = half.tan();
    if sin_h < 1e-6 || tan_h < 1e-6 {
        return Err(Error::Construction("degenerate dihedral angle for variable fillet"));
    }

    let (w1, w2) = if is_convex {
        (
            n2.reversed().added(&n1.scaled(ndot)).normalized()?,
            n1.reversed().added(&n2.scaled(ndot)).normalized()?,
        )
    } else {
        (
            n2.subtracted(&n1.scaled(ndot)).normalized()?,
            n1.subtracted(&n2.scaled(ndot)).normalized()?,
        )
    };
    let b_out = n1.added(n2).normalized()?;

    // Clamp extensions so extrapolated radius stays strictly positive.
    let slope = (r2 - r1) / len;
    let mut e0 = ext0;
    let mut e1 = ext1;
    if slope > 1e-12 && r1 - slope * e0 < 0.25 * r1 {
        e0 = (0.75 * r1 / slope).max(0.0);
    }
    if slope < -1e-12 && r2 + slope * e1 < 0.25 * r2 {
        e1 = (0.75 * r2 / (-slope)).max(0.0);
    }
    let s_a = -e0;
    let s_b = len + e1;
    let l_tot = s_b - s_a;
    let r_a = r1 + slope * s_a;
    let r_b = r1 + slope * s_b;
    if r_a <= 1e-6 || r_b <= 1e-6 {
        return Err(Error::Domain("variable fillet radius must stay positive"));
    }

    let s_dir = if is_convex { 1.0 } else { -1.0 };
    let section_pts = |s: f64, r: f64| -> (Pnt, Pnt, Pnt, Pnt, Pnt, Pnt) {
        let e = p0.translated(&ue_v.scaled(s));
        let t = r / tan_h;
        let t1 = e.translated(&w1.scaled(t));
        let t2 = e.translated(&w2.scaled(t));
        let b1 = t1.translated(&n1.scaled(s_dir * margin));
        let b2 = t2.translated(&n2.scaled(s_dir * margin));
        let bc = e.translated(&b_out.scaled(s_dir * margin / sin_h));
        (e, t2, t1, b1, bc, b2)
    };

    let (ea, t2a, t1a, b1a, bca, b2a) = section_pts(s_a, r_a);
    let (eb, t2b, t1b, b1b, bcb, b2b) = section_pts(s_b, r_b);

    // Exact rational quadratic (V: T2 -> T1 with middle pole E and weight sin(theta/2))
    // × linear (U: s_a -> s_b, range [0, l_tot]) BSplineSurface!
    let blend_poles = vec![
        t2a, ea, t1a, // u = 0
        t2b, eb, t1b, // u = l_tot
    ];
    let w_mid = if envelope {
        envelope_section_weight(n1, n2, is_convex, (r2 - r1) / len)?
    } else {
        sin_h
    };
    let blend_weights = vec![
        1.0, w_mid, 1.0,
        1.0, w_mid, 1.0,
    ];
    let blend_surf = BSplineSurface::new_rational(
        &blend_poles,
        &blend_weights,
        3,
        &[0.0, l_tot],
        &[0.0, 1.0],
        &[2, 2],
        &[3, 3],
        1,
        2,
        false,
        false,
    )?;

    let make_lin_ruled = |p_a0: Pnt, p_b0: Pnt, p_a1: Pnt, p_b1: Pnt| -> Result<BSplineSurface> {
        Ok(BSplineSurface::new(
            &[p_a0, p_a1, p_b0, p_b1],
            2,
            &[0.0, l_tot],
            &[0.0, 1.0],
            &[2, 2],
            &[2, 2],
            1,
            1,
            false,
            false,
        )?)
    };

    // 5 cyclic strips matching rail order [T2, T1, B1, Bc, B2]:
    let surfs: [BSplineSurface; 5] = [
        blend_surf,
        make_lin_ruled(t1a, t1b, b1a, b1b)?,
        make_lin_ruled(b1a, b1b, bca, bcb)?,
        make_lin_ruled(bca, bcb, b2a, b2b)?,
        make_lin_ruled(b2a, b2b, t2a, t2b)?,
    ];

    let bb = BRepBuilder;
    let pts_a = [t2a, t1a, b1a, bca, b2a];
    let pts_b = [t2b, t1b, b1b, bcb, b2b];
    let v_start: [Vertex; 5] = pts_a
        .iter()
        .map(|p| bb.make_vertex(p, TOL))
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    let v_end: [Vertex; 5] = pts_b
        .iter()
        .map(|p| bb.make_vertex(p, TOL))
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();

    let mut c_start_vec = Vec::with_capacity(5);
    let mut c_end_vec = Vec::with_capacity(5);
    let mut rails_vec = Vec::with_capacity(5);
    for k in 0..5 {
        let (_, _, vk0, vk1) = surfs[k].bounds();
        let cs = Arc::new(surfs[k].u_iso(0.0)?);
        let ce = Arc::new(surfs[k].u_iso(l_tot)?);
        let cr = Arc::new(surfs[k].v_iso(vk0)?);
        c_start_vec.push(make_curve_edge(cs, &v_start[k], &v_start[(k + 1) % 5], vk0, vk1)?);
        c_end_vec.push(make_curve_edge(ce, &v_end[k], &v_end[(k + 1) % 5], vk0, vk1)?);
        rails_vec.push(make_curve_edge(cr, &v_start[k], &v_end[k], 0.0, l_tot)?);
    }
    let cross_start: [Edge; 5] = c_start_vec.try_into().unwrap();
    let cross_end: [Edge; 5] = c_end_vec.try_into().unwrap();
    let rails: [Edge; 5] = rails_vec.try_into().unwrap();

    let mut faces = Vec::with_capacity(7);
    let mut blend_face_sh = None;
    for k in 0..5 {
        let (_, _, vk0, vk1) = surfs[k].bounds();
        let f = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(surfs[k].clone())),
            &rails[k],
            &cross_end[k],
            &rails[(k + 1) % 5],
            &cross_start[k],
            0.0,
            l_tot,
            vk0,
            vk1,
        )?;
        if k == 0 {
            blend_face_sh = Some(f.as_shape().clone());
        }
        faces.push(f);
    }

    let cap_start = make_planar_cap_face(&bb, ea, u_e.reversed(), &cross_start, false)?;
    let cap_end = make_planar_cap_face(&bb, eb, *u_e, &cross_end, true)?;
    let cap_start = fix_cap_face_orientation(cap_start, &cross_start[0], Orientation::Forward);
    let cap_end = fix_cap_face_orientation(cap_end, &cross_end[0], Orientation::Reversed);
    faces.push(cap_start);
    faces.push(cap_end);

    let (solid, flipped) = assemble_positive_solid(&faces)?;
    if flipped {
        blend_face_sh = blend_face_sh.map(|bf| bf.reversed());
    }
    Ok((solid, blend_face_sh))
}

/// Smooth cubic-Hermite (`r'(0) = r'(len) = 0`) variable-radius planar-planar fillet tool solid.
/// Uses exact Bernstein control radii `[r1, r1, r2, r2]` at `s = [0, len/3, 2*len/3, len]`
/// (degree 3 in `u`, rational degree 2 circular arc in `v`), guaranteeing exact G1 tangency
/// to both adjacent faces and to constant-radius fillets/spheres at both ends `s = 0` and `s = len`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn build_smooth_var_rad_planar_tool(
    p0: &Pnt,
    u_e: &Dir,
    len: f64,
    n1: &Vec3,
    n2: &Vec3,
    is_convex: bool,
    r1: f64,
    r2: f64,
    margin: f64,
) -> Result<(Shape, Option<Shape>)> {
    let ue_v = Vec3::from_dir(u_e);
    let ndot = n1.dot(n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
    let theta = PI - ndot.acos();
    let half = 0.5 * theta;
    let sin_h = half.sin();
    let tan_h = half.tan();
    if sin_h < 1e-6 || tan_h < 1e-6 {
        return Err(Error::Construction("degenerate dihedral angle for smooth variable fillet"));
    }
    if r1 <= 1e-6 || r2 <= 1e-6 || len <= 1e-6 {
        return Err(Error::Domain("smooth variable fillet radius and length must be positive"));
    }

    let (w1, w2) = if is_convex {
        (
            n2.reversed().added(&n1.scaled(ndot)).normalized()?,
            n1.reversed().added(&n2.scaled(ndot)).normalized()?,
        )
    } else {
        (
            n2.subtracted(&n1.scaled(ndot)).normalized()?,
            n1.subtracted(&n2.scaled(ndot)).normalized()?,
        )
    };
    let b_out = n1.added(n2).normalized()?;
    let s_dir = if is_convex { 1.0 } else { -1.0 };

    let section_pts = |s: f64, r: f64| -> (Pnt, [Pnt; 5]) {
        let e = p0.translated(&ue_v.scaled(s));
        let t = r / tan_h;
        let t1 = e.translated(&w1.scaled(t));
        let t2 = e.translated(&w2.scaled(t));
        let b1 = t1.translated(&n1.scaled(s_dir * margin));
        let b2 = t2.translated(&n2.scaled(s_dir * margin));
        let bc = e.translated(&b_out.scaled(s_dir * margin / sin_h));
        (e, [t2, t1, b1, bc, b2])
    };

    let s_ctrl = [0.0, len / 3.0, 2.0 * len / 3.0, len];
    let r_ctrl = [r1, r1, r2, r2];
    let mut e_ctrl = [Pnt::new(0.0, 0.0, 0.0); 4];
    let mut ring_ctrl = [[Pnt::new(0.0, 0.0, 0.0); 5]; 4];
    for i in 0..4 {
        let (e, ring) = section_pts(s_ctrl[i], r_ctrl[i]);
        e_ctrl[i] = e;
        ring_ctrl[i] = ring;
    }

    let mut blend_poles = Vec::with_capacity(12);
    let mut blend_weights = Vec::with_capacity(12);
    for i in 0..4 {
        blend_poles.push(ring_ctrl[i][0]); // t2
        blend_poles.push(e_ctrl[i]);       // e
        blend_poles.push(ring_ctrl[i][1]); // t1
        blend_weights.push(1.0);
        blend_weights.push(sin_h);
        blend_weights.push(1.0);
    }
    let blend_surf = BSplineSurface::new_rational(
        &blend_poles,
        &blend_weights,
        3,
        &[0.0, len],
        &[0.0, 1.0],
        &[4, 4],
        &[3, 3],
        3,
        2,
        false,
        false,
    )?;

    let make_cubic_strip = |idx_a: usize, idx_b: usize| -> Result<BSplineSurface> {
        let mut poles = Vec::with_capacity(8);
        for i in 0..4 {
            poles.push(ring_ctrl[i][idx_a]);
            poles.push(ring_ctrl[i][idx_b]);
        }
        Ok(BSplineSurface::new(
            &poles,
            2,
            &[0.0, len],
            &[0.0, 1.0],
            &[4, 4],
            &[2, 2],
            3,
            1,
            false,
            false,
        )?)
    };

    let surfs: [BSplineSurface; 5] = [
        blend_surf,
        make_cubic_strip(1, 2)?,
        make_cubic_strip(2, 3)?,
        make_cubic_strip(3, 4)?,
        make_cubic_strip(4, 0)?,
    ];

    let bb = BRepBuilder;
    let v_start: [Vertex; 5] = ring_ctrl[0]
        .iter()
        .map(|p| bb.make_vertex(p, TOL))
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    let v_end: [Vertex; 5] = ring_ctrl[3]
        .iter()
        .map(|p| bb.make_vertex(p, TOL))
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();

    let mut c_start_vec = Vec::with_capacity(5);
    let mut c_end_vec = Vec::with_capacity(5);
    let mut rails_vec = Vec::with_capacity(5);
    for k in 0..5 {
        let (_, _, vk0, vk1) = surfs[k].bounds();
        let cs = Arc::new(surfs[k].u_iso(0.0)?);
        let ce = Arc::new(surfs[k].u_iso(len)?);
        let cr = Arc::new(surfs[k].v_iso(vk0)?);
        c_start_vec.push(make_curve_edge(cs, &v_start[k], &v_start[(k + 1) % 5], vk0, vk1)?);
        c_end_vec.push(make_curve_edge(ce, &v_end[k], &v_end[(k + 1) % 5], vk0, vk1)?);
        rails_vec.push(make_curve_edge(cr, &v_start[k], &v_end[k], 0.0, len)?);
    }
    let cross_start: [Edge; 5] = c_start_vec.try_into().unwrap();
    let cross_end: [Edge; 5] = c_end_vec.try_into().unwrap();
    let rails: [Edge; 5] = rails_vec.try_into().unwrap();

    let mut faces = Vec::with_capacity(7);
    let mut blend_face_sh = None;
    for k in 0..5 {
        let (_, _, vk0, vk1) = surfs[k].bounds();
        let f = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(surfs[k].clone())),
            &rails[k],
            &cross_end[k],
            &rails[(k + 1) % 5],
            &cross_start[k],
            0.0,
            len,
            vk0,
            vk1,
        )?;
        if k == 0 {
            blend_face_sh = Some(f.as_shape().clone());
        }
        faces.push(f);
    }

    let cap_start = make_planar_cap_face(&bb, e_ctrl[0], u_e.reversed(), &cross_start, false)?;
    let cap_end = make_planar_cap_face(&bb, e_ctrl[3], *u_e, &cross_end, true)?;
    let cap_start = fix_cap_face_orientation(cap_start, &cross_start[0], Orientation::Forward);
    let cap_end = fix_cap_face_orientation(cap_end, &cross_end[0], Orientation::Reversed);
    faces.push(cap_start);
    faces.push(cap_end);

    let (solid, flipped) = assemble_positive_solid(&faces)?;
    if flipped {
        blend_face_sh = blend_face_sh.map(|bf| bf.reversed());
    }
    Ok((solid, blend_face_sh))
}

// -----------------------------------------------------------------------------------------------
// Direct Topological B-Rep Reconstruction (OCCT ChFi3d architecture)
// -----------------------------------------------------------------------------------------------

/// Copy existing 2D pcurve(s) (single or closed-seam pair) of `edge` from `old_face` onto `new_face`.
fn copy_edge_pcurves(
    bb: &BRepBuilder,
    edge: &Edge,
    old_face: &Face,
    new_face: &Face,
) -> Result<()> {
    let old_f_fwd = old_face.oriented(Orientation::Forward);
    let tol = brep_tool::tolerance_edge(edge);
    let was_sp = brep_tool::same_parameter(edge);
    let was_sr = brep_tool::same_range(edge);
    if brep_tool::is_closed_on_face(edge, &old_f_fwd) {
        let ef = edge.oriented(Orientation::Forward);
        let er = edge.oriented(Orientation::Reversed);
        let (c1, _, _, _) = brep_tool::curve_on_surface(&ef, &old_f_fwd);
        let (c2, _, _, _) = brep_tool::curve_on_surface(&er, &old_f_fwd);
        if c1.is_some() || c2.is_some() {
            bb.update_edge_pcurves_face(edge, c1, c2, new_face, tol)?;
        }
    } else {
        let (pc, fp, lp, _) = brep_tool::curve_on_surface(edge, &old_f_fwd);
        if let Some(pc) = pc {
            bb.update_edge_pcurve_face(edge, Some(pc), new_face, tol)?;
            if fp <= lp && fp.is_finite() && lp.is_finite() {
                let _ = bb.range(edge, fp, lp, false);
            }
        }
    }
    if was_sp {
        bb.same_parameter(edge, true)?;
        bb.same_range(edge, true)?;
    } else if let ((Some(c3), _, t1, t2), (Some(surf), _)) =
        (brep_tool::curve(edge), brep_tool::surface(new_face))
    {
        let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(edge, new_face);
        if let Some(pc) = pc_opt {
            if (fp - t1).abs() < 1e-7 && (lp - t2).abs() < 1e-7 && t2 > t1 + 1e-12 {
                let mut max_d = 0.0_f64;
                let mut ok = true;
                for k in 0..=8 {
                    let t = t1 + (t2 - t1) * (k as f64 / 8.0);
                    if let (Ok(p3), Ok(uv)) =
                        (c3.d0(t), occt_geom::geom2d::GeomCurve2d::d0(pc.as_ref(), t))
                    {
                        if let Ok(ps) = surf.d0(uv.x(), uv.y()) {
                            max_d = max_d.max(p3.distance(&ps));
                        } else {
                            ok = false;
                            break;
                        }
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok && max_d <= tol.max(1e-5) {
                    bb.same_parameter(edge, true)?;
                    bb.same_range(edge, true)?;
                }
            }
        }
    }
    if was_sr {
        bb.same_range(edge, true)?;
    }
    Ok(())
}

/// Surface U-period if periodic in U (e.g., `2π` for Cylinder/Cone, basis span for periodic Extrusion,
/// or geometrically U-closed clamped BSplineSurface like a NURBS cylinder!).
fn surface_u_period(surf: &Surface) -> Option<f64> {
    match surf {
        Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_)
        | Surface::Revolution(_) => Some(2.0 * PI),
        Surface::LinearExtrusion(ext) if ext.basis_curve().is_periodic() => {
            let b = ext.basis_curve();
            let span = b.last_parameter() - b.first_parameter();
            if span > 1e-9 { Some(span) } else { None }
        }
        Surface::BSpline(bs) => {
            let (u0, u1, v0, v1) = bs.bounds();
            let span = u1 - u0;
            if span <= 1e-9 {
                return None;
            }
            if bs.is_u_periodic() {
                return Some(span);
            }
            // Detect clamped geometrically U-closed BSpline surfaces (e.g., NURBS cylinder where
            // S(u0, v) == S(u1, v) for all v).
            let vm = 0.5 * (v0 + v1);
            if let (Ok(p00), Ok(p10), Ok(p0m), Ok(p1m)) =
                (bs.d0(u0, v0), bs.d0(u1, v0), bs.d0(u0, vm), bs.d0(u1, vm))
            {
                if p00.distance(&p10) < 1e-5 && p0m.distance(&p1m) < 1e-5 {
                    return Some(span);
                }
            }
            None
        }
        _ => None,
    }
}

/// Surface V-period if periodic in V (e.g., `2π` for Torus, or V-closed BSplineSurface).
fn surface_v_period(surf: &Surface) -> Option<f64> {
    match surf {
        Surface::Torus(_) => Some(2.0 * PI),
        Surface::BSpline(bs) => {
            let (u0, u1, v0, v1) = bs.bounds();
            let span = v1 - v0;
            if span <= 1e-9 {
                return None;
            }
            if bs.is_v_periodic() {
                return Some(span);
            }
            let um = 0.5 * (u0 + u1);
            if let (Ok(p00), Ok(p01), Ok(pm0), Ok(pm1)) =
                (bs.d0(u0, v0), bs.d0(u0, v1), bs.d0(um, v0), bs.d0(um, v1))
            {
                if p00.distance(&p01) < 1e-5 && pm0.distance(&pm1) < 1e-5 {
                    return Some(span);
                }
            }
            None
        }
        _ => None,
    }
}

/// How the place on `surf` changes along `c3` at `t`, where it is `uv`.
fn change_on_surface(surf: &Surface, c3: &Curve, t: f64, uv: &Pnt2d) -> Option<Pnt2d> {
    let (d, by) = (surf.d1(uv.x(), uv.y()).ok()?, c3.d1(t).ok()?.d1);
    let (a, b, c) = (d.d1u.dot(&d.d1u), d.d1u.dot(&d.d1v), d.d1v.dot(&d.d1v));
    let det = a * c - b * b;
    // At a pole there is no answer.
    if det <= 1e-8 * a * c || a.min(c) <= 1e-8 * a.max(c) * 1e-4 {
        return None;
    }
    let (p, q) = (d.d1u.dot(&by), d.d1v.dot(&by));
    Some(Pnt2d::new((c * p - b * q) / det, (a * q - b * p) / det))
}

/// Attach an accurate 2D pcurve for `edge` on `face` (underlying surface `surf`), aligning the
/// periodic U-branch to `u_ref_mid` when provided.
pub(crate) fn attach_accurate_pcurve_on_face(
    bb: &BRepBuilder,
    edge: &Edge,
    face: &Face,
    surf: &Surface,
    u_ref_mid: Option<f64>,
) -> Result<()> {
    attach_accurate_pcurve_on_face_uv(bb, edge, face, surf, u_ref_mid, None)
}

/// Attach an accurate 2D pcurve for `edge` on `face` (underlying surface `surf`), aligning both
/// periodic U- and V-branches to `u_ref_mid` / `v_ref_mid` when provided.
pub(crate) fn attach_accurate_pcurve_on_face_uv(
    bb: &BRepBuilder,
    edge: &Edge,
    face: &Face,
    surf: &Surface,
    u_ref_mid: Option<f64>,
    v_ref_mid: Option<f64>,
) -> Result<()> {
    let (Some(c3), _, t1, t2) = brep_tool::curve(edge) else {
        return Ok(());
    };
    if (t2 - t1).abs() < 1e-12 {
        return Ok(());
    }

    // 1. Exact analytic projection onto Plane.
    if let Surface::Plane(pln) = surf {
        let pos = pln.position();
        match c3.as_ref() {
            Curve::BSpline(bs) => {
                let pc = project_bspline_to_plane_2d(bs, pos)?;
                let mut max_dev = TOL;
                for k in 0..=193 {
                    let t = t1 + (t2 - t1) * (k as f64 / 193.0);
                    if let (Ok(p3), Ok(uv)) =
                        (c3.d0(t), occt_geom::geom2d::GeomCurve2d::d0(pc.as_ref(), t))
                    {
                        if let Ok(ps) = surf.d0(uv.x(), uv.y()) {
                            max_dev = max_dev.max(p3.distance(&ps) * 1.5);
                        }
                    }
                }
                bb.update_edge_pcurve_face(edge, Some(pc), face, max_dev)?;
                bb.same_parameter(edge, true)?;
                bb.same_range(edge, true)?;
                return Ok(());
            }
            Curve::Line(_) => {
                let p0 = c3.d0(t1)?;
                let p1 = c3.d0(t2)?;
                let (u0, v0) = elslib::plane_parameters(pos, &p0);
                let (u1, v1) = elslib::plane_parameters(pos, &p1);
                attach_uv_line_pcurve(bb, edge, face, Pnt2d::new(u0, v0), Pnt2d::new(u1, v1))?;
                return Ok(());
            }
            _ => {}
        }
    }

    // 2. General surface: sample 32 points, unwrap continuously, shift to u_ref_mid/v_ref_mid,
    //    and fit a C1 cubic Hermite BSplineCurve2d, with more points where it leaves the edge.
    let u_period = surface_u_period(surf);
    let v_period = surface_v_period(surf);
    let n = 32usize;
    let mut knots = Vec::with_capacity(n);
    let mut pts: Vec<Pnt2d> = Vec::with_capacity(n);

    let proj_global = |p: &Pnt| -> Result<Pnt2d> {
        let (u, v) = project_pnt_on_surface(surf, None, None, None, p)
            .ok_or(Error::Construction("failed to project edge point onto surface"))?;
        Ok(Pnt2d::new(u, v))
    };

    // Warm-started Gauss-Newton projection for general surfaces (prevents branch jumps on
    // non-convex periodic BSpline walls like bean lofts/sweeps).
    let (su0, su1, sv0, sv1) = surf.bounds();
    let proj_near = |p: &Pnt, hint: Option<Pnt2d>| -> Result<Pnt2d> {
        let elementary = matches!(surf, Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_));
        if let (false, Some(h)) = (elementary, hint) {
            let (mut u, mut v) = (h.x(), h.y());
            if let Some(per) = u_period {
                while u < su0 {
                    u += per;
                }
                while u > su1 {
                    u -= per;
                }
            } else {
                u = u.clamp(su0, su1);
            }
            if let Some(per) = v_period {
                while v < sv0 {
                    v += per;
                }
                while v > sv1 {
                    v -= per;
                }
            } else {
                v = v.clamp(sv0, sv1);
            }
            for _ in 0..16 {
                let Ok(d1) = surf.d1(u, v) else { break };
                let r = Vec3::from_points(&d1.p, p);
                if r.magnitude() < 1e-11 {
                    break;
                }
                let a11 = d1.d1u.dot(&d1.d1u);
                let a12 = d1.d1u.dot(&d1.d1v);
                let a22 = d1.d1v.dot(&d1.d1v);
                let det = a11 * a22 - a12 * a12;
                if det.abs() < 1e-18 {
                    break;
                }
                let b1 = d1.d1u.dot(&r);
                let b2 = d1.d1v.dot(&r);
                let du = (a22 * b1 - a12 * b2) / det;
                let dv = (a11 * b2 - a12 * b1) / det;
                u += du;
                if let Some(per) = u_period {
                    while u < su0 {
                        u += per;
                    }
                    while u > su1 {
                        u -= per;
                    }
                } else {
                    u = u.clamp(su0, su1);
                }
                v += dv;
                if let Some(per) = v_period {
                    while v < sv0 {
                        v += per;
                    }
                    while v > sv1 {
                        v -= per;
                    }
                } else {
                    v = v.clamp(sv0, sv1);
                }
                if du.hypot(dv) < 1e-11 {
                    break;
                }
            }
            if let Ok(q) = surf.d0(u, v) {
                if q.distance(p) < 1e-3 {
                    return Ok(Pnt2d::new(u, v));
                }
            }
        }
        proj_global(p)
    };

    for i in 0..n {
        let s = i as f64 / (n - 1) as f64;
        let t = t1 + s * (t2 - t1);
        let mut uv = proj_near(&c3.d0(t)?, pts.last().copied())?;
        // On a Sphere, `u = atan2(y, x)` is indeterminate at the exact poles `v = ±π/2`;
        // take the limiting longitude `u` from just inside the curve domain.
        if matches!(surf, Surface::Sphere(_))
            && (uv.y().abs() - std::f64::consts::FRAC_PI_2).abs() < 1e-4
        {
            let eps_p = ((t2 - t1) * 1e-5).max(1e-7);
            let t_in = if i == 0 {
                (t1 + eps_p).min(t2)
            } else if i + 1 == n {
                (t2 - eps_p).max(t1)
            } else {
                t
            };
            if let Ok(uv_in) = proj_near(&c3.d0(t_in)?, pts.last().copied()) {
                uv = Pnt2d::new(uv_in.x(), uv.y());
            }
        }
        if let Some(prev) = pts.last().copied() {
            let mut u = uv.x();
            let mut v = uv.y();
            if let Some(per) = u_period {
                while u - prev.x() > 0.5 * per {
                    u -= per;
                }
                while u - prev.x() < -0.5 * per {
                    u += per;
                }
            }
            if let Some(per) = v_period {
                while v - prev.y() > 0.5 * per {
                    v -= per;
                }
                while v - prev.y() < -0.5 * per {
                    v += per;
                }
            }
            uv = Pnt2d::new(u, v);
        }
        knots.push(t);
        pts.push(uv);
    }

    // Shift the whole U/V-curve by an integer multiple of period to match reference midpoint.
    if let (Some(per), Some(u_ref)) = (u_period, u_ref_mid) {
        let u_mid = pts[n / 2].x();
        let shift = ((u_ref - u_mid) / per).round() * per;
        if shift.abs() > 1e-9 {
            for uv in &mut pts {
                *uv = Pnt2d::new(uv.x() + shift, uv.y());
            }
        }
    }
    if let (Some(per), Some(v_ref)) = (v_period, v_ref_mid) {
        let v_mid = pts[n / 2].y();
        let shift = ((v_ref - v_mid) / per).round() * per;
        if shift.abs() > 1e-9 {
            for uv in &mut pts {
                *uv = Pnt2d::new(uv.x(), uv.y() + shift);
            }
        }
    }

    // Compute tangents by finite differences (with periodic unwrapping).
    let mut tangs = Vec::with_capacity(n);
    for i in 0..n {
        if let Some(by) = change_on_surface(surf, &c3, knots[i], &pts[i]) {
            tangs.push(by);
            continue;
        }
        let t = knots[i];
        let eps = ((t2 - t1) * 1e-5).max(1e-8);
        let at_sphere_pole = matches!(surf, Surface::Sphere(_))
            && (pts[i].y().abs() - std::f64::consts::FRAC_PI_2).abs() < 1e-4;
        let (tm, tp) = if at_sphere_pole && i == 0 {
            ((t1 + eps).min(t2), (t1 + 2.0 * eps).min(t2))
        } else if at_sphere_pole && i + 1 == n {
            ((t2 - 2.0 * eps).max(t1), (t2 - eps).max(t1))
        } else {
            ((t - eps).max(t1), (t + eps).min(t2))
        };
        let uvm = proj_near(&c3.d0(tm)?, Some(pts[i]))?;
        let uvp = proj_near(&c3.d0(tp)?, Some(pts[i]))?;
        let mut du = uvp.x() - uvm.x();
        if let Some(per) = u_period {
            while du > 0.5 * per {
                du -= per;
            }
            while du < -0.5 * per {
                du += per;
            }
        }
        let mut dv = uvp.y() - uvm.y();
        if let Some(per) = v_period {
            while dv > 0.5 * per {
                dv -= per;
            }
            while dv < -0.5 * per {
                dv += per;
            }
        }
        let dt = tp - tm;
        tangs.push(Pnt2d::new(du / dt, dv / dt));
    }

    // More points where the cubic between two leaves the edge.
    let wrap = |x: f64, near: f64, per: Option<f64>| per.map_or(x, |p| x - ((x - near) / p).round() * p);
    let mut open = vec![true; n - 1];
    while open.iter().any(|&o| o) && knots.len() < 4096 {
        let (mut nk, mut np, mut nt, mut no) = (vec![knots[0]], vec![pts[0]], vec![tangs[0]], vec![]);
        for i in 0..open.len() {
            let h = knots[i + 1] - knots[i];
            if open[i] && h > 1e-7 * (t2 - t1) {
                let on = |f: f64| {
                    let g = 1. - f;
                    let (a, b, c, d) = (g * g * (1. + 2. * f), f * f * (3. - 2. * f), h * f * g * g, -h * f * f * g);
                    let mix = |k: fn(&Pnt2d) -> f64| a * k(&pts[i]) + b * k(&pts[i + 1]) + c * k(&tangs[i]) + d * k(&tangs[i + 1]);
                    Pnt2d::new(mix(Pnt2d::x), mix(Pnt2d::y))
                };
                let mut off = 0.0_f64;
                for f in [0.25, 0.5, 0.75] {
                    let q = on(f);
                    off = off.max(surf.d0(q.x(), q.y())?.distance(&c3.d0(knots[i] + f * h)?));
                }
                if off > 1e-8 {
                    let (t, q) = (knots[i] + 0.5 * h, on(0.5));
                    let uv = proj_near(&c3.d0(t)?, Some(q))?;
                    let uv = Pnt2d::new(wrap(uv.x(), q.x(), u_period), wrap(uv.y(), q.y(), v_period));
                    // An edge that is off the surface itself is followed no better by more points.
                    let better = surf.d0(q.x(), q.y())?.distance(&surf.d0(uv.x(), uv.y())?) > 1e-8;
                    if let Some(by) = change_on_surface(surf, &c3, t, &uv).filter(|_| better) {
                        nk.push(t);
                        np.push(uv);
                        nt.push(by);
                        no.extend([true, true]);
                    } else {
                        no.push(false);
                    }
                } else {
                    no.push(false);
                }
            } else {
                no.push(false);
            }
            nk.push(knots[i + 1]);
            np.push(pts[i + 1]);
            nt.push(tangs[i + 1]);
        }
        (knots, pts, tangs, open) = (nk, np, nt, no);
    }
    let n = knots.len();

    // Cubic Hermite B-spline (exact C1, O(h^4) accuracy).
    let mut h_poles = Vec::with_capacity(2 * n);
    let mut h_mults = Vec::with_capacity(n);
    for i in 0..n {
        let p = pts[i];
        let tg = tangs[i];
        let dt_prev = if i > 0 { knots[i] - knots[i - 1] } else { 0.0 };
        let dt_next = if i + 1 < n { knots[i + 1] - knots[i] } else { 0.0 };
        if i == 0 {
            h_poles.push(p);
            h_poles.push(Pnt2d::new(
                p.x() + tg.x() * dt_next / 3.0,
                p.y() + tg.y() * dt_next / 3.0,
            ));
            h_mults.push(4);
        } else if i == n - 1 {
            h_poles.push(Pnt2d::new(
                p.x() - tg.x() * dt_prev / 3.0,
                p.y() - tg.y() * dt_prev / 3.0,
            ));
            h_poles.push(p);
            h_mults.push(4);
        } else {
            h_poles.push(Pnt2d::new(
                p.x() - tg.x() * dt_prev / 3.0,
                p.y() - tg.y() * dt_prev / 3.0,
            ));
            h_poles.push(Pnt2d::new(
                p.x() + tg.x() * dt_next / 3.0,
                p.y() + tg.y() * dt_next / 3.0,
            ));
            h_mults.push(2);
        }
    }
    let pc = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
        h_poles, knots, h_mults, 3, false,
    )?));
    let mut max_dev = TOL;
    for k in 0..=193 {
        let t = t1 + (t2 - t1) * (k as f64 / 193.0);
        if let (Ok(p3), Ok(uv)) = (c3.d0(t), occt_geom::geom2d::GeomCurve2d::d0(pc.as_ref(), t)) {
            if let Ok(ps) = surf.d0(uv.x(), uv.y()) {
                max_dev = max_dev.max(p3.distance(&ps) * 1.5);
            }
        }
    }
    bb.update_edge_pcurve_face(edge, Some(pc), face, max_dev)?;
    bb.same_parameter(edge, true)?;
    bb.same_range(edge, true)?;
    Ok(())
}

/// Project `p` onto a 3D curve `c3` searching around `[t_lo, t_hi]`.
fn project_pnt_on_curve_extended(c3: &Curve, t_lo: f64, t_hi: f64, p: &Pnt) -> Option<(f64, f64)> {
    let span = t_hi - t_lo;
    if !span.is_finite() || span.abs() < 1e-12 {
        return None;
    }
    let (dom_lo, dom_hi) = (c3.first_parameter(), c3.last_parameter());
    let is_per = c3.is_periodic();
    let pad = 0.15 * span.abs();
    let s_lo = if is_per {
        t_lo - pad
    } else {
        (t_lo - pad).max(dom_lo)
    };
    let s_hi = if is_per {
        t_hi + pad
    } else {
        (t_hi + pad).min(dom_hi)
    };
    let n = 64usize;
    let mut best_t = t_lo;
    let mut best_d2 = f64::INFINITY;
    for i in 0..=n {
        let t = s_lo + (s_hi - s_lo) * (i as f64 / n as f64);
        if let Ok(q) = c3.d0(t) {
            let d2 = q.square_distance(p);
            if d2 < best_d2 {
                best_d2 = d2;
                best_t = t;
            }
        }
    }
    let mut t = best_t;
    for _ in 0..20 {
        let Ok(d1) = c3.d1(t) else { break };
        let r = Vec3::from_points(&d1.p, p);
        let denom = d1.d1.dot(&d1.d1);
        if denom < 1e-18 {
            break;
        }
        let dt = r.dot(&d1.d1) / denom;
        t += dt;
        if !is_per {
            t = t.clamp(dom_lo, dom_hi);
        }
        if dt.abs() < 1e-13 {
            break;
        }
    }
    let q = c3.d0(t).ok()?;
    Some((t, q.distance(p)))
}

/// Retrim an edge (straight line OR curved meridian/seam on `old_face`) to new endpoints
/// `(v0_new, v1_new)` and attach exact pcurve(s) on `new_face`.
fn retrim_line_edge_on_face(
    bb: &BRepBuilder,
    old_edge: &Edge,
    old_face: &Face,
    new_face: &Face,
    v0_new: &Vertex,
    v1_new: &Vertex,
) -> Result<Edge> {
    let p0 = brep_tool::pnt(v0_new);
    let p1 = brep_tool::pnt(v1_new);
    let vec = Vec3::from_points(&p0, &p1);
    let len = vec.magnitude();
    if len < 1e-8 {
        return Err(Error::Construction("trimmed edge collapsed to zero length"));
    }

    let (c_opt, _, old_t0, old_t1) = brep_tool::curve(old_edge);
    let old_f_fwd = old_face.oriented(Orientation::Forward);

    // 1. Curved edge path (e.g., Circle/Ellipse/BSpline meridian seam on Sphere/Torus/Revolution):
    //    keep the exact original 3D curve and trim its parameter domain cleanly!
    if let Some(ref c3) = c_opt {
        if !matches!(c3.as_ref(), Curve::Line(_)) {
            if let (Some((t0_new, d0)), Some((t1_new, d1))) = (
                project_pnt_on_curve_extended(c3.as_ref(), old_t0, old_t1, &p0),
                project_pnt_on_curve_extended(c3.as_ref(), old_t0, old_t1, &p1),
            ) {
                if d0 < 1e-3 && d1 < 1e-3 && t1_new > t0_new + 1e-8 {
                    if d0 > brep_tool::tolerance_vertex(v0_new) {
                        let _ = bb.update_vertex(v0_new, &p0, d0 * 1.5);
                    }
                    if d1 > brep_tool::tolerance_vertex(v1_new) {
                        let _ = bb.update_vertex(v1_new, &p1, d1 * 1.5);
                    }
                    let new_e = MakeEdge::curve_vertices_params(c3, v0_new, v1_new, t0_new, t1_new)?
                        .edge()?
                        .clone();
                    let span_old = old_t1 - old_t0;
                    if brep_tool::is_closed_on_face(old_edge, &old_f_fwd) {
                        let ef = old_edge.oriented(Orientation::Forward);
                        let er = old_edge.oriented(Orientation::Reversed);
                        let (c1_opt, pc1_f, pc1_l, _) = brep_tool::curve_on_surface(&ef, &old_f_fwd);
                        let (c2_opt, pc2_f, pc2_l, _) = brep_tool::curve_on_surface(&er, &old_f_fwd);
                        let adapt_seam_pc =
                            |pc_opt: Option<Arc<Curve2d>>, pc_f: f64, pc_l: f64| -> Result<Option<Arc<Curve2d>>> {
                                let Some(pc) = pc_opt else { return Ok(None) };
                                let same_domain = (pc_f - old_t0).abs() < 1e-5
                                    && (pc_l - old_t1).abs() < 1e-5;
                                // If the pcurve shares c3's parameter domain and covers [t0_new, t1_new],
                                // reuse it directly!
                                if same_domain
                                    && (matches!(pc.as_ref(), Curve2d::Line(_))
                                        || (t0_new >= pc_f - 1e-7 && t1_new <= pc_l + 1e-7))
                                {
                                    return Ok(Some(pc));
                                }
                                // Otherwise map UV endpoints from the pcurve's own domain [pc_f, pc_l]
                                // using exact parameter fraction along c3.
                                let s0 = (t0_new - old_t0) / span_old;
                                let s1 = (t1_new - old_t0) / span_old;
                                let uv_a = pc.d0(pc_f)?;
                                let uv_b = pc.d0(pc_l)?;
                                let n_a = Pnt2d::new(
                                    uv_a.x() + s0 * (uv_b.x() - uv_a.x()),
                                    uv_a.y() + s0 * (uv_b.y() - uv_a.y()),
                                );
                                let n_b = Pnt2d::new(
                                    uv_a.x() + s1 * (uv_b.x() - uv_a.x()),
                                    uv_a.y() + s1 * (uv_b.y() - uv_a.y()),
                                );
                                Ok(Some(Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                                    vec![n_a, n_b],
                                    vec![t0_new, t1_new],
                                    vec![2, 2],
                                    1,
                                    false,
                                )?))))
                            };
                        let nc1 = adapt_seam_pc(c1_opt, pc1_f, pc1_l)?;
                        let nc2 = adapt_seam_pc(c2_opt, pc2_f, pc2_l)?;
                        let tol_e = TOL.max(d0 * 2.0).max(d1 * 2.0);
                        bb.update_edge_pcurves_face(&new_e, nc1, nc2, new_face, tol_e)?;
                        bb.same_parameter(&new_e, true)?;
                        bb.same_range(&new_e, true)?;
                    } else {
                        let (pc_opt, pc_f, pc_l, _) = brep_tool::curve_on_surface(old_edge, &old_f_fwd);
                        if let Some(pc) = pc_opt {
                            let same_domain = (pc_f - old_t0).abs() < 1e-5
                                && (pc_l - old_t1).abs() < 1e-5;
                            if same_domain
                                && (matches!(pc.as_ref(), Curve2d::Line(_))
                                    || (t0_new >= pc_f - 1e-7 && t1_new <= pc_l + 1e-7))
                            {
                                let tol_e = TOL.max(d0 * 2.0).max(d1 * 2.0);
                                bb.update_edge_pcurve_face(&new_e, Some(pc), new_face, tol_e)?;
                                bb.same_parameter(&new_e, true)?;
                                bb.same_range(&new_e, true)?;
                                return Ok(new_e);
                            }
                        }
                        if let (Some(surf), _) = brep_tool::surface(new_face) {
                            attach_accurate_pcurve_on_face(bb, &new_e, new_face, surf.as_ref(), None)?;
                        }
                    }
                    return Ok(new_e);
                }
            }
        }
    }

    // 2. Straight line path: preserve the original 3D line parametrization when available.
    let is_seam = brep_tool::is_closed_on_face(old_edge, &old_f_fwd);
    let mut seam_v_tol = TOL;
    let (new_e, new_t0, new_t1) = if let Some(ref c3) = c_opt {
        if let Curve::Line(l) = c3.as_ref() {
            let t0 = occt_gp::elclib::line_parameter(l.lin().position(), &p0);
            let t1 = occt_gp::elclib::line_parameter(l.lin().position(), &p1);
            let d0 = l.d0(t0).map_or(f64::INFINITY, |q| q.distance(&p0));
            let d1 = l.d0(t1).map_or(f64::INFINITY, |q| q.distance(&p1));
            let line_tol = if is_seam { 1e-3 } else { 1e-7 };
            if d0 < line_tol && d1 < line_tol && t1 > t0 + 1e-8 {
                if d0 > brep_tool::tolerance_vertex(v0_new) {
                    let _ = bb.update_vertex(v0_new, &p0, d0 * 1.5);
                }
                if d1 > brep_tool::tolerance_vertex(v1_new) {
                    let _ = bb.update_vertex(v1_new, &p1, d1 * 1.5);
                }
                seam_v_tol = seam_v_tol.max(d0 * 1.5).max(d1 * 1.5);
                let e = MakeEdge::curve_vertices_params(c3, v0_new, v1_new, t0, t1)?
                    .edge()?
                    .clone();
                (e, t0, t1)
            } else {
                let lin = Lin::from_pnt_dir(p0, Dir::from_vec(vec)?);
                let hc = Arc::new(Curve::Line(Line::from_lin(&lin)));
                let e = MakeEdge::curve_vertices_params(&hc, v0_new, v1_new, 0.0, len)?
                    .edge()?
                    .clone();
                (e, 0.0, len)
            }
        } else {
            let lin = Lin::from_pnt_dir(p0, Dir::from_vec(vec)?);
            let hc = Arc::new(Curve::Line(Line::from_lin(&lin)));
            let e = MakeEdge::curve_vertices_params(&hc, v0_new, v1_new, 0.0, len)?
                .edge()?
                .clone();
            (e, 0.0, len)
        }
    } else {
        let lin = Lin::from_pnt_dir(p0, Dir::from_vec(vec)?);
        let hc = Arc::new(Curve::Line(Line::from_lin(&lin)));
        let e = MakeEdge::curve_vertices_params(&hc, v0_new, v1_new, 0.0, len)?
            .edge()?
            .clone();
        (e, 0.0, len)
    };

    if is_seam {
        // Compute geometric fractions `s0, s1 ∈ [0, 1]` along `old_edge` so this works identically
        // whether `old_edge` is an arc-length `Curve::Line` or a normalized `[0, 1]` degree-1 `BSplineCurve`!
        let (ov_a, ov_b) = top_exp::vertices(old_edge, false);
        let old_p0 = brep_tool::pnt(&ov_a);
        let old_p1 = brep_tool::pnt(&ov_b);
        let old_v = Vec3::from_points(&old_p0, &old_p1);
        let old_len2 = old_v.square_magnitude();
        if old_len2 < 1e-16 {
            return Err(Error::Construction("degenerate seam edge"));
        }
        let s0 = Vec3::from_points(&old_p0, &p0).dot(&old_v) / old_len2;
        let s1 = Vec3::from_points(&old_p0, &p1).dot(&old_v) / old_len2;

        // Shift both existing linear seam pcurves from their own domain `[pc_f, pc_l]` to `[s0, s1]`.
        let ef = old_edge.oriented(Orientation::Forward);
        let er = old_edge.oriented(Orientation::Reversed);
        let (c1_opt, pc1_f, pc1_l, _) = brep_tool::curve_on_surface(&ef, &old_f_fwd);
        let (c2_opt, pc2_f, pc2_l, _) = brep_tool::curve_on_surface(&er, &old_f_fwd);
        let build_shifted_seam =
            |pc_opt: Option<Arc<Curve2d>>, pc_f: f64, pc_l: f64| -> Result<Option<Arc<Curve2d>>> {
                let Some(pc) = pc_opt else { return Ok(None) };
                let uv_a = pc.d0(pc_f)?;
                let uv_b = pc.d0(pc_l)?;
                let n_a = Pnt2d::new(
                    uv_a.x() + s0 * (uv_b.x() - uv_a.x()),
                    uv_a.y() + s0 * (uv_b.y() - uv_a.y()),
                );
                let n_b = Pnt2d::new(
                    uv_a.x() + s1 * (uv_b.x() - uv_a.x()),
                    uv_a.y() + s1 * (uv_b.y() - uv_a.y()),
                );
                Ok(Some(Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                    vec![n_a, n_b],
                    vec![new_t0, new_t1],
                    vec![2, 2],
                    1,
                    false,
                )?))))
            };
        let nc1 = build_shifted_seam(c1_opt, pc1_f, pc1_l)?;
        let nc2 = build_shifted_seam(c2_opt, pc2_f, pc2_l)?;
        // Measure actual max 3D discrepancy between new_e's 3D curve and both seam pcurves.
        let mut max_err = seam_v_tol;
        if let (Some(surf), _) = brep_tool::surface(new_face) {
            if let (Some(c3n), _, cf, cl) = brep_tool::curve(&new_e) {
                for pc_opt in [&nc1, &nc2] {
                    if let Some(pc) = pc_opt {
                        for k in 0..=8 {
                            let tt = cf + (cl - cf) * (k as f64 / 8.0);
                            if let (Ok(p3), Ok(uv)) = (c3n.d0(tt), pc.d0(tt)) {
                                if let Ok(ps) = surf.d0(uv.x(), uv.y()) {
                                    let d = p3.distance(&ps);
                                    if d > max_err {
                                        max_err = d;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        let tol_e = TOL.max(max_err * 1.5);
        bb.update_edge_pcurves_face(&new_e, nc1, nc2, new_face, tol_e)?;
        bb.same_parameter(&new_e, true)?;
        bb.same_range(&new_e, true)?;
    } else if let (Some(surf), _) = brep_tool::surface(new_face) {
        attach_accurate_pcurve_on_face(bb, &new_e, new_face, surf.as_ref(), None)?;
    }
    Ok(new_e)
}

/// Extract the exact accumulated orientation of every face in `solid`.
fn collect_solid_faces_with_ori(solid: &Shape) -> Vec<Face> {
    let mut out = Vec::new();
    let mut ex = Explorer::find(solid, ShapeEnum::Face);
    while ex.more() {
        if let Ok(f) = to_face(ex.current()) {
            out.push(f);
        }
        ex.next();
    }
    out
}

/// Direct topological B-Rep builder for a variable-radius fillet (`r1 != r2`) along a straight
/// `Planar`–`Planar` edge `E` (`p0 -> p1`) meeting planar end faces `F_start` and `F_end`.
///
/// Works for BOTH convex and concave edges at ANY dihedral angle `0 < θ < π`, preserving all
/// unrelated faces and inner hole wires untouched, with exact analytical volume and full
/// `BRepCheck` validity!
#[allow(clippy::too_many_arguments)]
/// The cross-section of a blend built by the direct variable builders.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum BlendSection {
    /// A circular arc tangent to both faces: a fillet, its radius by the builder's law.
    Arc,
    /// A straight line between the two contacts: a chamfer. `on_1` and `on_2` are its distances
    /// from the edge on the first and the second face, at the edge's start and at its end (its
    /// natural first and last vertex), varying linearly between.
    Line { on_1: (f64, f64), on_2: (f64, f64) },
}

/// A wire's edges in the order they chain, each one's oriented end the next one's start.
///
/// The rebuilds below put a blend's bridge edge between two edges that meet at a corner and
/// find them by their neighbours in the list, but a wire need not list its edges in chain order
/// (a prism's side faces list both laterals, then both caps' edges). A wire already in order,
/// or one that does not chain by its vertices (a seam, say), comes back as it was.
fn in_wire_order(edges: Vec<Edge>) -> Vec<Edge> {
    let n = edges.len();
    let ends: Vec<(Vertex, Vertex)> = edges.iter().map(|e| top_exp::vertices(e, true)).collect();
    if (0..n).all(|i| ends[i].1.as_shape().is_same(ends[(i + 1) % n].0.as_shape())) {
        return edges;
    }
    let mut order = vec![0usize];
    let mut used = vec![false; n];
    used[0] = true;
    while order.len() < n {
        let last = &ends[*order.last().unwrap()].1;
        let next = (0..n).filter(|&j| !used[j] && ends[j].0.as_shape().is_same(last.as_shape()));
        let candidates: Vec<usize> = next.collect();
        let [j] = candidates[..] else {
            return edges;
        };
        used[j] = true;
        order.push(j);
    }
    let (first, last) = (&ends[0].0, &ends[order[n - 1]].1);
    if !last.as_shape().is_same(first.as_shape()) {
        return edges;
    }
    order.into_iter().map(|i| edges[i].clone()).collect()
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn apply_var_rad_planar_direct(
    current: &Shape,
    p0: &Pnt,
    p1: &Pnt,
    u_e: &Dir,
    len: f64,
    n1: &Vec3,
    n2: &Vec3,
    is_convex: bool,
    r1: f64,
    r2: f64,
    section: BlendSection,
    envelope: bool,
) -> Result<Option<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)>> {
    let ue_v = Vec3::from_dir(u_e);
    let ndot = n1.dot(n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
    let theta = PI - ndot.acos();
    let half = 0.5 * theta;
    let sin_h = half.sin();
    let tan_h = half.tan();
    if sin_h < 1e-6 || tan_h < 1e-6 {
        return Ok(None);
    }

    let (w1, w2) = if is_convex {
        (
            n2.reversed().added(&n1.scaled(ndot)).normalized()?,
            n1.reversed().added(&n2.scaled(ndot)).normalized()?,
        )
    } else {
        (
            n2.subtracted(&n1.scaled(ndot)).normalized()?,
            n1.subtracted(&n2.scaled(ndot)).normalized()?,
        )
    };

    // 1. Locate the matching straight edge `e_cur` on `current`.
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(current, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let mut em = IndexedMapOfShape::new();
    top_exp::map_shapes(current, ShapeEnum::Edge, &mut em);

    let mut found_edge: Option<(Edge, bool)> = None;
    for i in 1..=em.extent() {
        let Ok(e) = to_edge(em.find_key(i)) else { continue };
        if brep_tool::degenerated(&e) {
            continue;
        }
        let Ok(bac) = BRepAdaptorCurve::new(&e) else { continue };
        if bac.get_type() != CurveType::Line {
            continue;
        }
        let (Ok(qa), Ok(qb)) = (bac.d0(bac.first_parameter()), bac.d0(bac.last_parameter())) else {
            continue;
        };
        if qa.distance(p0) < 1e-4 && qb.distance(p1) < 1e-4 {
            found_edge = Some((e, false));
            break;
        }
        if qa.distance(p1) < 1e-4 && qb.distance(p0) < 1e-4 {
            found_edge = Some((e, true));
            break;
        }
    }
    let Some((e_cur, _)) = found_edge else {
        return Ok(None);
    };

    let solid_faces = collect_solid_faces_with_ori(current);
    let find_oriented_face = |f_raw: &Shape| -> Option<Face> {
        solid_faces
            .iter()
            .find(|sf| sf.as_shape().is_same(f_raw))
            .cloned()
    };

    let eidx = ef.find_index(e_cur.as_shape());
    if eidx == 0 {
        return Ok(None);
    }
    let adj = ef.find_from_index(eidx);
    if adj.len() != 2 || adj[0].is_same(&adj[1]) {
        return Ok(None);
    }
    let (Some(fa), Some(fb)) = (find_oriented_face(&adj[0]), find_oriented_face(&adj[1])) else {
        return Ok(None);
    };

    // Match (fa, fb) to (n1, n2).
    let face_plane_normal = |f: &Face| -> Option<Vec3> {
        let (Some(s), _) = brep_tool::surface(f) else { return None };
        let Surface::Plane(pln) = s.as_ref() else { return None };
        let mut n = Vec3::from_dir(pln.axis().direction());
        if f.as_shape().orientation() == Orientation::Reversed {
            n = n.reversed();
        }
        Some(n)
    };
    let (Some(na), Some(nb)) = (face_plane_normal(&fa), face_plane_normal(&fb)) else {
        return Ok(None);
    };
    let (f1, f2) = if na.dot(n1) + nb.dot(n2) >= na.dot(n2) + nb.dot(n1) {
        (fa, fb)
    } else {
        (fb, fa)
    };

    // 2. Find the 4 adjacent edges meeting p0 and p1 on f1 and f2, plus the 2 planar end faces.
    let find_adj_line_edge_on_face = |f: &Face, corner: &Pnt| -> Option<(Edge, Vertex, bool)> {
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let Ok(e) = to_edge(ex.current()) else {
                ex.next();
                continue;
            };
            if e.as_shape().is_same(e_cur.as_shape()) || brep_tool::degenerated(&e) {
                ex.next();
                continue;
            }
            let Ok(bac) = BRepAdaptorCurve::new(&e) else {
                ex.next();
                continue;
            };
            if bac.get_type() != CurveType::Line {
                ex.next();
                continue;
            }
            let (v0, v1) = top_exp::vertices(&e, false);
            let q0 = brep_tool::pnt(&v0);
            let q1 = brep_tool::pnt(&v1);
            if q0.distance(corner) < 1e-4 {
                return Some((e, v1, true)); // corner is v0 (first vertex of unoriented edge)
            }
            if q1.distance(corner) < 1e-4 {
                return Some((e, v0, false)); // corner is v1 (last vertex of unoriented edge)
            }
            ex.next();
        }
        None
    };

    let (Some((e1_0, v1_0_far, e1_0_c_is_v0)), Some((e1_1, v1_1_far, e1_1_c_is_v0))) = (
        find_adj_line_edge_on_face(&f1, p0),
        find_adj_line_edge_on_face(&f1, p1),
    ) else {
        return Ok(None);
    };
    let (Some((e2_0, v2_0_far, e2_0_c_is_v0)), Some((e2_1, v2_1_far, e2_1_c_is_v0))) = (
        find_adj_line_edge_on_face(&f2, p0),
        find_adj_line_edge_on_face(&f2, p1),
    ) else {
        return Ok(None);
    };

    // Find the unique end face shared by (e1_0, e2_0) and by (e1_1, e2_1).
    let find_other_face_of_edge = |e: &Edge, skip_f: &Face| -> Option<Face> {
        let idx = ef.find_index(e.as_shape());
        if idx == 0 {
            return None;
        }
        for sh in ef.find_from_index(idx) {
            if !sh.is_same(skip_f.as_shape()) {
                return find_oriented_face(sh);
            }
        }
        None
    };
    let (Some(fs_a), Some(fs_b)) = (
        find_other_face_of_edge(&e1_0, &f1),
        find_other_face_of_edge(&e2_0, &f2),
    ) else {
        return Ok(None);
    };
    let (Some(fe_a), Some(fe_b)) = (
        find_other_face_of_edge(&e1_1, &f1),
        find_other_face_of_edge(&e2_1, &f2),
    ) else {
        return Ok(None);
    };
    if !fs_a.as_shape().is_same(fs_b.as_shape()) || !fe_a.as_shape().is_same(fe_b.as_shape()) {
        return Ok(None);
    }
    let f_start = fs_a;
    let f_end = fe_a;
    // Both end faces must be perpendicular planes to u_e.
    let (Some(ns), Some(ne)) = (face_plane_normal(&f_start), face_plane_normal(&f_end)) else {
        return Ok(None);
    };
    if ns.dot(&ue_v).abs() < 1.0 - 1e-3 || ne.dot(&ue_v).abs() < 1.0 - 1e-3 {
        return Ok(None);
    }

    // 3. Compute exact contact points & validate they lie strictly inside e1_0, e2_0, e1_1, e2_1.
    //    A fillet's setback is the same on both faces, r / tan(θ/2); a chamfer's is as given.
    let ((a_0, a_1), (b_0, b_1)) = match section {
        BlendSection::Arc => ((r1 / tan_h, r2 / tan_h), (r1 / tan_h, r2 / tan_h)),
        BlendSection::Line { on_1, on_2 } => (on_1, on_2),
    };
    if [a_0, a_1, b_0, b_1]
        .iter()
        .any(|d| !d.is_finite() || *d <= 0.0)
    {
        return Err(Error::Domain("blend setbacks must be positive"));
    }
    let t1_0 = p0.translated(&w1.scaled(a_0));
    let t2_0 = p0.translated(&w2.scaled(b_0));
    let t1_1 = p1.translated(&w1.scaled(a_1));
    let t2_1 = p1.translated(&w2.scaled(b_1));

    let check_on_seg = |a: &Pnt, b: &Pnt, q: &Pnt| -> bool {
        let ab = Vec3::from_points(a, b);
        let l = ab.magnitude();
        if l < 1e-6 {
            return false;
        }
        let aq = Vec3::from_points(a, q);
        let proj = aq.dot(&ab) / (l * l);
        let perp = aq.subtracted(&ab.scaled(proj)).magnitude();
        perp < 1e-3 && proj > 1e-4 && proj < 1.0 - 1e-4
    };
    if !check_on_seg(p0, &brep_tool::pnt(&v1_0_far), &t1_0)
        || !check_on_seg(p0, &brep_tool::pnt(&v2_0_far), &t2_0)
        || !check_on_seg(p1, &brep_tool::pnt(&v1_1_far), &t1_1)
        || !check_on_seg(p1, &brep_tool::pnt(&v2_1_far), &t2_1)
    {
        return Err(Error::RadiusTooBig(
            "variable fillet setback exceeds adjacent edge length",
        ));
    }

    // 4. Build the exact blend face: a rational quadratic × linear BSplineSurface for a fillet,
    //    the bilinear patch (a hyperbolic paraboloid, a plane when the setbacks keep step) ruled
    //    by the straight sections for a chamfer.
    //    With `envelope` the arc is the section of the balls' envelope (see envelope_section_weight).
    let w_mid = if envelope {
        envelope_section_weight(n1, n2, is_convex, (r2 - r1) / len)?
    } else {
        sin_h
    };
    let blend_surf = match section {
        BlendSection::Arc => BSplineSurface::new_rational(
            &[t2_0, *p0, t1_0, t2_1, *p1, t1_1],
            &[1.0, w_mid, 1.0, 1.0, w_mid, 1.0],
            3,
            &[0.0, len],
            &[0.0, 1.0],
            &[2, 2],
            &[3, 3],
            1,
            2,
            false,
            false,
        )?,
        BlendSection::Line { .. } => BSplineSurface::new(
            &[t2_0, t1_0, t2_1, t1_1],
            2,
            &[0.0, len],
            &[0.0, 1.0],
            &[2, 2],
            &[2, 2],
            1,
            1,
            false,
            false,
        )?,
    };

    let bb = BRepBuilder;
    let vt1_0 = bb.make_vertex(&t1_0, TOL);
    let vt1_1 = bb.make_vertex(&t1_1, TOL);
    let vt2_0 = bb.make_vertex(&t2_0, TOL);
    let vt2_1 = bb.make_vertex(&t2_1, TOL);

    let e_t2 = make_curve_edge(Arc::new(blend_surf.v_iso(0.0)?), &vt2_0, &vt2_1, 0.0, len)?;
    let e_t1 = make_curve_edge(Arc::new(blend_surf.v_iso(1.0)?), &vt1_0, &vt1_1, 0.0, len)?;
    let e_arc_0 = make_curve_edge(Arc::new(blend_surf.u_iso(0.0)?), &vt2_0, &vt1_0, 0.0, 1.0)?;
    let e_arc_1 = make_curve_edge(Arc::new(blend_surf.u_iso(len)?), &vt2_1, &vt1_1, 0.0, 1.0)?;

    // Build 4 trimmed line edges preserving their original unoriented vertex order!
    let make_trimmed_line = |v_far: &Vertex, v_trim: &Vertex, corner_is_v0: bool| -> Result<Edge> {
        let (va, vb) = if corner_is_v0 {
            (v_trim, v_far)
        } else {
            (v_far, v_trim)
        };
        let pa = brep_tool::pnt(va);
        let pb = brep_tool::pnt(vb);
        let v = Vec3::from_points(&pa, &pb);
        let l = v.magnitude();
        let lin = Lin::from_pnt_dir(pa, Dir::from_vec(v)?);
        let hc = Arc::new(Curve::Line(Line::from_lin(&lin)));
        Ok(MakeEdge::curve_vertices_params(&hc, va, vb, 0.0, l)?
            .edge()?
            .clone())
    };
    let e1_0_new = make_trimmed_line(&v1_0_far, &vt1_0, e1_0_c_is_v0)?;
    let e1_1_new = make_trimmed_line(&v1_1_far, &vt1_1, e1_1_c_is_v0)?;
    let e2_0_new = make_trimmed_line(&v2_0_far, &vt2_0, e2_0_c_is_v0)?;
    let e2_1_new = make_trimmed_line(&v2_1_far, &vt2_1, e2_1_c_is_v0)?;

    // 5. Rebuild the 4 modified planar faces (preserving all inner hole wires & original orientations).
    let rebuild_planar_face = |old_f: &Face,
                               replacements: &[(Edge, Edge, bool)],
                               corner_bridge: Option<(&Edge, &Edge, &Edge, &Pnt)>|
     -> Result<Face> {
        let (Some(s_arc), _) = brep_tool::surface(old_f) else {
            return Err(Error::Construction("missing surface on planar face"));
        };
        let s_arc = canonical_right_handed_surface(s_arc);
        let old_ori = old_f.as_shape().orientation();
        let nf = bb.make_face(Some(s_arc.clone()), TOL);

        let mut it_w = TIterator::new(old_f.as_shape(), false, false);
        while it_w.more() {
            let w_child = it_w.value();
            let w_ori = w_child.orientation();
            // Collect wire edges in order.
            let mut old_edges = Vec::new();
            let mut it_e = TIterator::new(w_child, false, false);
            while it_e.more() {
                if let Ok(e) = to_edge(it_e.value()) {
                    old_edges.push(e);
                }
                it_e.next();
            }
            old_edges = in_wire_order(old_edges);

            let mut out_edges: Vec<Edge> = Vec::with_capacity(old_edges.len() + 1);
            for oe in &old_edges {
                if let Some((_, ne, flip)) = replacements
                    .iter()
                    .find(|(k, _, _)| k.as_shape().is_same(oe.as_shape()))
                {
                    let eff_ori = if *flip {
                        oe.as_shape().orientation().reverse()
                    } else {
                        oe.as_shape().orientation()
                    };
                    attach_accurate_pcurve_on_face(&bb, ne, &nf, s_arc.as_ref(), None)?;
                    out_edges.push(ne.oriented(eff_ori));
                } else {
                    copy_edge_pcurves(&bb, oe, old_f, &nf)?;
                    out_edges.push(oe.clone());
                }
            }

            // If this is an end face (`f_start` or `f_end`), insert the arc bridge edge between the
            // two trimmed edges at the corner!
            if let Some((k_a, k_b, e_arc, corner_pt)) = corner_bridge {
                let idx_a = old_edges
                    .iter()
                    .position(|oe| oe.as_shape().is_same(k_a.as_shape()));
                let idx_b = old_edges
                    .iter()
                    .position(|oe| oe.as_shape().is_same(k_b.as_shape()));
                if let (Some(ia), Some(ib)) = (idx_a, idx_b) {
                    let n = out_edges.len();
                    let (va_arc, vb_arc) = top_exp::vertices(e_arc, false);
                    let pa_arc = brep_tool::pnt(&va_arc);
                    let pb_arc = brep_tool::pnt(&vb_arc);
                    let is_arc_pt = |p: &Pnt| p.distance(&pa_arc) < 1e-3 || p.distance(&pb_arc) < 1e-3;

                    // Determine which of (ia, ib) precedes the other in the wire's edge order.
                    let insert_after = if (ia + 1) % n == ib {
                        ia
                    } else if (ib + 1) % n == ia {
                        ib
                    } else {
                        return Err(Error::Construction("end-face corner edges not adjacent in wire"));
                    };
                    let next_idx = (insert_after + 1) % n;
                    let (v_prev_s, v_prev_e) = top_exp::vertices(&out_edges[insert_after], true);
                    let (v_next_s, v_next_e) = top_exp::vertices(&out_edges[next_idx], true);
                    let p_prev_s = brep_tool::pnt(&v_prev_s);
                    let p_prev_e = brep_tool::pnt(&v_prev_e);
                    let p_next_s = brep_tool::pnt(&v_next_s);
                    let p_next_e = brep_tool::pnt(&v_next_e);

                    let (p_from, p_to) = if is_arc_pt(&p_prev_e) && is_arc_pt(&p_next_s) {
                        (p_prev_e, p_next_s)
                    } else if is_arc_pt(&p_prev_s) && is_arc_pt(&p_next_e) {
                        // Wire edges listed in reverse traversal order (e.g. w_ori == Reversed).
                        (p_next_e, p_prev_s)
                    } else {
                        let _ = corner_pt;
                        return Err(Error::Construction("arc endpoint mismatch on end face"));
                    };
                    let arc_ori = if pa_arc.distance(&p_from) < 1e-3 && pb_arc.distance(&p_to) < 1e-3 {
                        Orientation::Forward
                    } else if pb_arc.distance(&p_from) < 1e-3 && pa_arc.distance(&p_to) < 1e-3 {
                        Orientation::Reversed
                    } else {
                        return Err(Error::Construction("arc endpoint mismatch on end face"));
                    };
                    attach_accurate_pcurve_on_face(&bb, e_arc, &nf, s_arc.as_ref(), None)?;
                    out_edges.insert(insert_after + 1, e_arc.oriented(arc_ori));
                }
            }

            let nw = bb.make_wire();
            for e in &out_edges {
                bb.add(&nw, e)?;
            }
            nw.set_closed(true);
            bb.add(&nf, &nw.oriented(w_ori))?;
            it_w.next();
        }
        Ok(nf.oriented(old_ori))
    };

    // Determine whether e_cur runs p0->p1 (same as e_t1/e_t2) or reversed.
    let (v_ec0, _) = top_exp::vertices(&e_cur, false);
    let e_cur_reversed = brep_tool::pnt(&v_ec0).distance(p0) > 1e-4;

    let f1_new = rebuild_planar_face(
        &f1,
        &[
            (e_cur.clone(), e_t1.clone(), e_cur_reversed),
            (e1_0.clone(), e1_0_new.clone(), false),
            (e1_1.clone(), e1_1_new.clone(), false),
        ],
        None,
    )?;
    let f2_new = rebuild_planar_face(
        &f2,
        &[
            (e_cur.clone(), e_t2.clone(), e_cur_reversed),
            (e2_0.clone(), e2_0_new.clone(), false),
            (e2_1.clone(), e2_1_new.clone(), false),
        ],
        None,
    )?;
    let f_start_new = rebuild_planar_face(
        &f_start,
        &[
            (e1_0.clone(), e1_0_new.clone(), false),
            (e2_0.clone(), e2_0_new.clone(), false),
        ],
        Some((&e1_0, &e2_0, &e_arc_0, p0)),
    )?;
    let f_end_new = rebuild_planar_face(
        &f_end,
        &[
            (e1_1.clone(), e1_1_new.clone(), false),
            (e2_1.clone(), e2_1_new.clone(), false),
        ],
        Some((&e1_1, &e2_1, &e_arc_1, p1)),
    )?;

    // 6. Build the blend face and orient it opposite to f1_new along e_t1!
    let f_blend_raw = make_uv_quad_face(
        &bb,
        Arc::new(Surface::BSpline(blend_surf)),
        &e_t2,
        &e_arc_1,
        &e_t1,
        &e_arc_0,
        0.0,
        len,
        0.0,
        1.0,
    )?;
    // Find effective orientation of e_t1 inside f1_new (accounting for f1_new's orientation).
    let mut f1_et1_ori = Orientation::Forward;
    let mut ex_e = Explorer::find(f1_new.as_shape(), ShapeEnum::Edge);
    while ex_e.more() {
        if ex_e.current().is_same(e_t1.as_shape()) {
            f1_et1_ori = ex_e.current().orientation();
            break;
        }
        ex_e.next();
    }
    let f_blend = fix_cap_face_orientation(f_blend_raw, &e_t1, f1_et1_ori.reverse());

    // 7. Assemble final solid: all untouched faces + 4 rebuilt faces + f_blend!
    let mut final_faces = Vec::with_capacity(solid_faces.len() + 1);
    for sf in &solid_faces {
        if sf.as_shape().is_same(f1.as_shape()) {
            final_faces.push(f1_new.clone());
        } else if sf.as_shape().is_same(f2.as_shape()) {
            final_faces.push(f2_new.clone());
        } else if sf.as_shape().is_same(f_start.as_shape()) {
            final_faces.push(f_start_new.clone());
        } else if sf.as_shape().is_same(f_end.as_shape()) {
            final_faces.push(f_end_new.clone());
        } else {
            final_faces.push(sf.clone());
        }
    }
    final_faces.push(f_blend.clone());

    let (solid, flipped) = assemble_positive_solid(&final_faces)?;
    let fb_sh = if flipped {
        f_blend.as_shape().reversed()
    } else {
        f_blend.as_shape().clone()
    };
    let mods = vec![
        (f1.as_shape().clone(), f1_new.as_shape().clone()),
        (f2.as_shape().clone(), f2_new.as_shape().clone()),
        (f_start.as_shape().clone(), f_start_new.as_shape().clone()),
        (f_end.as_shape().clone(), f_end_new.as_shape().clone()),
    ];
    Ok(Some((solid, vec![fb_sh], mods)))
}

/// Solve for `(u, v)` on `surf` lying in the normal plane `(S(u,v) - e_pt) · nplan = 0` at exact
/// straight-line chord distance `dist` from `e_pt` along direction `w_init`.
fn solve_surface_chord_point(
    surf: &Surface,
    u_e: f64,
    v_e: f64,
    e_pt: &Pnt,
    nplan: &Vec3,
    w_init: &Vec3,
    dist: f64,
    extend_bounds: bool,
) -> Result<(Pnt, Vec3)> {
    // Fast exact path for Plane
    if let Surface::Plane(pl) = surf {
        let p = e_pt.translated(&w_init.scaled(dist));
        let handed = if pl.position().direct() { 1.0 } else { -1.0 };
        let n = Vec3::from_dir(pl.position().direction()).scaled(handed);
        return Ok((p, n));
    }

    let (u_lo, u_hi, v_lo, v_hi) = solver_surface_bounds(surf, if extend_bounds { dist * 3.0 } else { 0.0 });
    let (du0, dv0) = surface_tangent_step(surf, u_e, v_e, &w_init.scaled(dist));
    let mut u = (u_e + du0).clamp(u_lo, u_hi);
    let mut v = (v_e + dv0).clamp(v_lo, v_hi);

    if !extend_bounds {
        for _ in 0..25 {
            let d1 = surf.d1(u, v)?;
            let diff = Vec3::from_points(e_pt, &d1.p);
            let f1 = diff.dot(nplan);
            let f2 = diff.square_magnitude() - dist * dist;
            if f1.abs() < 1e-11 && f2.abs() < 1e-10 * dist.max(1.0) && diff.dot(w_init) > 0.0 {
                let n = d1.d1u.crossed(&d1.d1v).normalized()?;
                return Ok((d1.p, n));
            }
            let j11 = d1.d1u.dot(nplan);
            let j12 = d1.d1v.dot(nplan);
            let j21 = 2.0 * diff.dot(&d1.d1u);
            let j22 = 2.0 * diff.dot(&d1.d1v);
            let det = j11 * j22 - j12 * j21;
            if det.abs() < 1e-18 {
                break;
            }
            let du = -(j22 * f1 - j12 * f2) / det;
            let dv = -(-j21 * f1 + j11 * f2) / det;
            u = (u + du).clamp(u_lo, u_hi);
            v = (v + dv).clamp(v_lo, v_hi);
        }
    } else {
        for _ in 0..30 {
            let d1 = surf.d1(u, v)?;
            let diff = Vec3::from_points(e_pt, &d1.p);
            let f1 = diff.dot(nplan);
            let f2 = diff.square_magnitude() - dist * dist;
            if f1.abs() < 1e-11 && f2.abs() < 1e-10 * dist.max(1.0) && diff.dot(w_init) > 0.0 {
                let n = d1.d1u.crossed(&d1.d1v).normalized()?;
                return Ok((d1.p, n));
            }
            let j11 = d1.d1u.dot(nplan);
            let j12 = d1.d1v.dot(nplan);
            let j21 = 2.0 * diff.dot(&d1.d1u);
            let j22 = 2.0 * diff.dot(&d1.d1v);
            let det = j11 * j22 - j12 * j21;
            if det.abs() < 1e-18 {
                break;
            }
            let du = -(j22 * f1 - j12 * f2) / det;
            let dv = -(-j21 * f1 + j11 * f2) / det;
            let err0 = f1.abs() + f2.abs() / dist.max(1.0);
            let mut alpha = 1.0;
            let mut accepted = false;
            for _ in 0..8 {
                let un = (u + alpha * du).clamp(u_lo, u_hi);
                let vn = (v + alpha * dv).clamp(v_lo, v_hi);
                if let Ok(pn) = surf.d0(un, vn) {
                    let dn = Vec3::from_points(e_pt, &pn);
                    let e1 = dn.dot(nplan).abs()
                        + (dn.square_magnitude() - dist * dist).abs() / dist.max(1.0);
                    if e1 < err0 || alpha < 1e-2 {
                        u = un;
                        v = vn;
                        accepted = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !accepted {
                break;
            }
        }
    }

    let d1 = surf.d1(u, v)?;
    let diff = Vec3::from_points(e_pt, &d1.p);
    if diff.dot(nplan).abs() < 1e-5
        && (diff.magnitude() - dist).abs() < 1e-4 * dist.max(1.0)
        && diff.dot(w_init) > 0.0
    {
        let n = d1.d1u.crossed(&d1.d1v).normalized()?;
        Ok((d1.p, n))
    } else {
        Err(Error::NotDone("failed to solve chamfer chord point on curved face"))
    }
}

/// Solve the intersection point `P = S1(u1, v1) = S2(u2, v2)` on the plane `(P - e_ref) · nplan = 0`
/// via 4×4 Newton iteration, used to continue chamfer sections past the endpoints of an open curved edge.
#[allow(clippy::too_many_arguments)]
fn solve_surface_pair_spine_point(
    s1: &Surface,
    s2: &Surface,
    e_ref: &Pnt,
    nplan: &Vec3,
    guess: [f64; 4],
    bounds: ([f64; 4], [f64; 4]),
) -> Option<([f64; 4], Pnt)> {
    let (lo, hi) = bounds;
    let mut x = guess;
    for i in 0..4 {
        x[i] = x[i].clamp(lo[i], hi[i]);
    }
    let eval = |xv: [f64; 4]| -> Option<([f64; 4], Pnt, Vec3, Vec3, Vec3, Vec3)> {
        let d1 = s1.d1(xv[0], xv[1]).ok()?;
        let d2 = s2.d1(xv[2], xv[3]).ok()?;
        let diff = Vec3::from_points(&d2.p, &d1.p);
        let mid = Pnt::new(
            0.5 * (d1.p.x() + d2.p.x()),
            0.5 * (d1.p.y() + d2.p.y()),
            0.5 * (d1.p.z() + d2.p.z()),
        );
        let f0 = Vec3::from_points(e_ref, &mid).dot(nplan);
        Some(([f0, diff.x(), diff.y(), diff.z()], mid, d1.d1u, d1.d1v, d2.d1u, d2.d1v))
    };
    let norm_inf = |f: &[f64; 4]| f.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let mut cur = eval(x)?;
    for _ in 0..20 {
        let err = norm_inf(&cur.0);
        if err < 1e-11 {
            return Some((x, cur.1));
        }
        let (_, _, d1u, d1v, d2u, d2v) = cur;
        let jac = [
            [
                0.5 * d1u.dot(nplan),
                0.5 * d1v.dot(nplan),
                0.5 * d2u.dot(nplan),
                0.5 * d2v.dot(nplan),
            ],
            [d1u.x(), d1v.x(), -d2u.x(), -d2v.x()],
            [d1u.y(), d1v.y(), -d2u.y(), -d2v.y()],
            [d1u.z(), d1v.z(), -d2u.z(), -d2v.z()],
        ];
        let rhs = [-cur.0[0], -cur.0[1], -cur.0[2], -cur.0[3]];
        let dx = solve_4x4(jac, rhs)?;
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..8 {
            let mut xn = [0.0; 4];
            for i in 0..4 {
                xn[i] = (x[i] + alpha * dx[i]).clamp(lo[i], hi[i]);
            }
            if let Some(next) = eval(xn) {
                if norm_inf(&next.0) < err || alpha < 1e-2 {
                    x = xn;
                    cur = next;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    if norm_inf(&cur.0) < 1e-6 {
        Some((x, cur.1))
    } else {
        None
    }
}

/// Sample straight-line ruled chamfer cross-sections along a closed or open free-form edge chain.
fn sample_chamfer_sections_ext(
    chain: &[RollingBallSegment],
    is_closed: bool,
    is_convex: bool,
    d1: f64,
    d2: f64,
    k_pts: usize,
    at: Option<&[Vec<f64>]>,
) -> Result<Vec<CrossSection>> {
    if chain.is_empty() || !d1.is_finite() || !d2.is_finite() || d1 <= 1e-9 || d2 <= 1e-9 {
        return Err(Error::Domain("chamfer distances must be positive"));
    }

    let mut seg_arc_tables: Vec<(Vec<f64>, Vec<f64>)> = Vec::with_capacity(chain.len());
    let mut seg_lens = Vec::with_capacity(chain.len());
    for seg in chain {
        let (Some(c_arc), _, u0, u1) = brep_tool::curve(&seg.edge) else {
            return Err(Error::Construction("missing 3D curve on chamfer edge"));
        };
        let n_tbl = if at.is_some() { 1 } else { 1024usize };
        let mut ts = Vec::with_capacity(n_tbl + 1);
        let mut ss = Vec::with_capacity(n_tbl + 1);
        let mut l = 0.0;
        let t_start = if seg.reversed { u1 } else { u0 };
        let t_end = if seg.reversed { u0 } else { u1 };
        let mut prev = c_arc.d0(t_start)?;
        ts.push(t_start);
        ss.push(0.0);
        for i in 1..=n_tbl {
            let t = t_start + (t_end - t_start) * (i as f64 / n_tbl as f64);
            let p = c_arc.d0(t)?;
            l += prev.distance(&p);
            ts.push(t);
            ss.push(l);
            prev = p;
        }
        seg_arc_tables.push((ts, ss));
        seg_lens.push(l.max(1e-6));
    }
    let param_at_arc_frac = |table: &(Vec<f64>, Vec<f64>), frac: f64| -> f64 {
        let (ts, ss) = table;
        let total = *ss.last().unwrap_or(&1.0);
        let target = frac.clamp(0.0, 1.0) * total;
        let idx = ss.partition_point(|&s| s < target);
        if idx == 0 {
            return ts[0];
        }
        if idx >= ss.len() {
            return *ts.last().unwrap();
        }
        let s0 = ss[idx - 1];
        let s1 = ss[idx];
        let w = if (s1 - s0).abs() > 1e-15 { (target - s0) / (s1 - s0) } else { 0.0 };
        ts[idx - 1] + w * (ts[idx] - ts[idx - 1])
    };

    let total_len: f64 = seg_lens.iter().sum();
    let target_total = if is_closed { 96usize } else { 48usize };
    let mut seg_counts = Vec::with_capacity(chain.len());
    for &sl in &seg_lens {
        let min_n = if is_closed { 24 } else { 12 };
        let n = ((target_total as f64 * (sl / total_len)).round() as usize).max(min_n);
        seg_counts.push(n);
    }
    if is_closed {
        let sum: usize = seg_counts.iter().sum();
        if !sum.is_multiple_of(2) {
            seg_counts[0] += 1;
        }
    }

    let build_section_at = |s1_arc: &Surface,
                            s2_arc: &Surface,
                            s1_out: f64,
                            s2_out: f64,
                            e_pt: Pnt,
                            nplan: Vec3,
                            u1e: f64,
                            v1e: f64,
                            u2e: f64,
                            v2e: f64|
     -> Result<CrossSection> {
        let s1_d1 = s1_arc.d1(u1e, v1e)?;
        let s2_d1 = s2_arc.d1(u2e, v2e)?;
        let n1_e = s1_d1.d1u.crossed(&s1_d1.d1v).normalized()?.scaled(s1_out);
        let n2_e = s2_d1.d1u.crossed(&s2_d1.d1v).normalized()?.scaled(s2_out);

        let n1p = n1_e.subtracted(&nplan.scaled(n1_e.dot(&nplan))).normalized()?;
        let n2p = n2_e.subtracted(&nplan.scaled(n2_e.dot(&nplan))).normalized()?;
        let ndot = n1p.dot(&n2p).clamp(-1.0 + 1e-6, 1.0 - 1e-6);

        let (w1, w2) = if is_convex {
            (
                n2p.reversed().added(&n1p.scaled(ndot)).normalized()?,
                n1p.reversed().added(&n2p.scaled(ndot)).normalized()?,
            )
        } else {
            (
                n2p.subtracted(&n1p.scaled(ndot)).normalized()?,
                n1p.subtracted(&n2p.scaled(ndot)).normalized()?,
            )
        };

        let (p1, n1_raw) = solve_surface_chord_point(s1_arc, u1e, v1e, &e_pt, &nplan, &w1, d1, !is_closed)?;
        let (p2, n2_raw) = solve_surface_chord_point(s2_arc, u2e, v2e, &e_pt, &nplan, &w2, d2, !is_closed)?;

        let n1_3d = n1_raw.scaled(s1_out);
        let n2_3d = n2_raw.scaled(s2_out);
        let n1_perp = n1_3d.subtracted(&nplan.scaled(n1_3d.dot(&nplan))).normalized()?;
        let n2_perp = n2_3d.subtracted(&nplan.scaled(n2_3d.dot(&nplan))).normalized()?;

        let mut line_pts = Vec::with_capacity(k_pts);
        for j in 0..k_pts {
            let s = j as f64 / (k_pts - 1) as f64;
            line_pts.push(Pnt::new(
                p2.x() + s * (p1.x() - p2.x()),
                p2.y() + s * (p1.y() - p2.y()),
                p2.z() + s * (p1.z() - p2.z()),
            ));
        }
        Ok(CrossSection {
            e_pt,
            cap_pt: e_pt,
            nplan,
            p1,
            p2,
            n1_perp,
            n2_perp,
            arc_pts: line_pts,
            radius: 0.5 * (d1 + d2),
        })
    };

    let mut sections = Vec::new();
    let n_chain = chain.len();
    for (seg_idx, seg) in chain.iter().enumerate() {
        let (Some(s1_arc), _) = brep_tool::surface(&seg.f1) else {
            return Err(Error::Construction("missing surface on chamfer face 1"));
        };
        let (Some(s2_arc), _) = brep_tool::surface(&seg.f2) else {
            return Err(Error::Construction("missing surface on chamfer face 2"));
        };
        let (Some(c_arc), _, c_u0, c_u1) = brep_tool::curve(&seg.edge) else {
            return Err(Error::Construction("missing 3D curve on chamfer edge"));
        };

        let n_seg = seg_counts[seg_idx];
        let i_end = match at {
            Some(at) if at[seg_idx].is_empty() => continue,
            Some(at) => at[seg_idx].len() - 1,
            None if !is_closed && seg_idx == n_chain - 1 => n_seg,
            None => n_seg - 1,
        };
        for i in 0..=i_end {
            let frac_seg = i as f64 / n_seg as f64;
            let t = if let Some(at) = at {
                at[seg_idx][i]
            } else if is_closed {
                if seg.reversed {
                    c_u1 - frac_seg * (c_u1 - c_u0)
                } else {
                    c_u0 + frac_seg * (c_u1 - c_u0)
                }
            } else {
                param_at_arc_frac(&seg_arc_tables[seg_idx], frac_seg)
            };
            let d1_e = c_arc.d1(t)?;
            let e_pt = d1_e.p;
            let mut nplan = d1_e.d1.normalized()?;
            if seg.reversed {
                nplan = nplan.reversed();
            }

            let (u1e, v1e) = project_pnt_on_surface(
                s1_arc.as_ref(),
                Some(&seg.f1),
                Some(&seg.edge),
                Some(t),
                &e_pt,
            )
            .ok_or(Error::NotDone("failed to project chamfer spine point onto face 1"))?;
            let (u2e, v2e) = project_pnt_on_surface(
                s2_arc.as_ref(),
                Some(&seg.f2),
                Some(&seg.edge),
                Some(t),
                &e_pt,
            )
            .ok_or(Error::NotDone("failed to project chamfer spine point onto face 2"))?;

            sections.push(build_section_at(
                s1_arc.as_ref(),
                s2_arc.as_ref(),
                seg.s1_out,
                seg.s2_out,
                e_pt,
                nplan,
                u1e,
                v1e,
                u2e,
                v2e,
            )?);
        }
    }

    // For open convex chamfers, extend past both endpoints so tilted contact chords clear the end faces.
    if !is_closed && is_convex && sections.len() >= 2 {
        let d_max = d1.max(d2);
        let extend_end = |seg: &RollingBallSegment,
                          anchor_sec: &CrossSection,
                          at_start: bool|
         -> Option<Vec<CrossSection>> {
            let outward_dir = if at_start { anchor_sec.nplan.reversed() } else { anchor_sec.nplan };
            let (Some(s1_arc), _) = brep_tool::surface(&seg.f1) else { return None };
            let (Some(s2_arc), _) = brep_tool::surface(&seg.f2) else { return None };
            let reach = 4.0 * d_max;
            let (u1_lo, u1_hi, v1_lo, v1_hi) = solver_surface_bounds(s1_arc.as_ref(), reach);
            let (u2_lo, u2_hi, v2_lo, v2_hi) = solver_surface_bounds(s2_arc.as_ref(), reach);
            let bounds_arr = ([u1_lo, v1_lo, u2_lo, v2_lo], [u1_hi, v1_hi, u2_hi, v2_hi]);
            let (u1_0, v1_0) = project_pnt_on_surface(s1_arc.as_ref(), None, None, None, &anchor_sec.e_pt)?;
            let (u2_0, v2_0) = project_pnt_on_surface(s2_arc.as_ref(), None, None, None, &anchor_sec.e_pt)?;
            let mut guess = [u1_0, v1_0, u2_0, v2_0];
            let step_len = (0.3 * d_max).max(0.05);
            let target_clear = 0.5 * d_max;
            let mut extra = Vec::new();
            for k in 1..=6 {
                let e_ref = anchor_sec.e_pt.translated(&outward_dir.scaled(step_len * k as f64));
                let Some((x_sol, e_true)) = solve_surface_pair_spine_point(
                    s1_arc.as_ref(),
                    s2_arc.as_ref(),
                    &e_ref,
                    &anchor_sec.nplan,
                    guess,
                    bounds_arr,
                ) else {
                    break;
                };
                guess = x_sol;
                let Ok(sec) = build_section_at(
                    s1_arc.as_ref(),
                    s2_arc.as_ref(),
                    seg.s1_out,
                    seg.s2_out,
                    e_true,
                    anchor_sec.nplan,
                    x_sol[0],
                    x_sol[1],
                    x_sol[2],
                    x_sol[3],
                ) else {
                    break;
                };
                let c1 = Vec3::from_points(&anchor_sec.e_pt, &sec.p1).dot(&outward_dir);
                let c2 = Vec3::from_points(&anchor_sec.e_pt, &sec.p2).dot(&outward_dir);
                extra.push(sec);
                if c1 > target_clear && c2 > target_clear {
                    break;
                }
            }
            Some(extra)
        };
        let first_sec = sections[0].clone();
        let last_sec = sections[sections.len() - 1].clone();
        if let Some(mut pre) = extend_end(&chain[0], &first_sec, true) {
            pre.reverse();
            pre.extend(sections);
            sections = pre;
        }
        if let Some(post) = extend_end(&chain[chain.len() - 1], &last_sec, false) {
            sections.extend(post);
        }
    }

    Ok(sections)
}

/// Sample straight-line ruled chamfer cross-sections along a closed free-form edge chain.
fn sample_chamfer_sections(
    chain: &[RollingBallSegment],
    is_convex: bool,
    d1: f64,
    d2: f64,
    k_pts: usize,
) -> Result<Vec<CrossSection>> {
    sample_chamfer_sections_ext(chain, true, is_convex, d1, d2, k_pts, None)
}

/// Build a chamfer tool solid for a closed or open curved spine chain (Plane-BSpline,
/// BSpline-BSpline, Cylinder-Sphere, Cylinder-Cylinder, etc.).
pub(crate) fn build_chamfer_tool(
    clf: &mut SolidClassifier,
    chain: &[RollingBallSegment],
    is_closed: bool,
    is_convex: bool,
    d1: f64,
    d2: f64,
) -> Result<(Shape, Vec<Shape>)> {
    let k_pts = 4usize;
    let sections = sample_chamfer_sections_ext(chain, is_closed, is_convex, d1, d2, k_pts, None)?;
    skin_sections_to_tool_solid(clf, &sections, is_closed, is_convex)
}

/// Direct topological B-Rep reconstruction for a closed rolling-ball loop (`Cylinder`–`Cylinder`
/// 3D saddle intersection, `Plane`–`BSpline` / `Plane`–`Extrusion` closed curved wall, or
/// variable-radius full `Plane`–`Cylinder` circular rim).
pub(crate) fn apply_closed_rolling_ball_direct(
    current: &Shape,
    chain: &[RollingBallSegment],
    is_convex: bool,
    r1: f64,
) -> Result<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)> {
    if chain.is_empty() {
        return Err(Error::NotDone("empty closed rolling-ball chain"));
    }
    if chain.len() >= 2 {
        if let Some(res) =
            apply_closed_rim_at_corner_radius_direct(current, chain, is_convex, r1)?
        {
            return Ok(res);
        }
        if let Some(res) =
            apply_closed_extruded_wall_on_surface_direct(current, chain, is_convex, r1)?
        {
            return Ok(res);
        }
    }
    let k_arc = 13usize;
    let sections = sample_rolling_ball_sections(chain, true, is_convex, r1, r1, k_arc)?;
    if chain.len() == 1 && sections.first().is_some_and(|s| s.p1.distance(&s.p2) < 1e-4) {
        let mut open_secs = sections.clone();
        open_secs.push(sections[0].clone());
        if let Ok(Some(res)) = apply_open_same_pair_sections_direct(current, &chain[..1], &open_secs, None) {
            return Ok(res);
        }
    }
    let skin = closed_skin_of(chain, |at| {
        sample_rolling_ball_sections_ext(chain, true, is_convex, r1, r1, 3, [None, None], false, Some(at)).map(|(s, _)| s)
    }, false);
    let skin = match skin {
        Err(e @ Error::RadiusTooBig(_)) => return Err(e),
        skin => skin.ok(),
    };
    apply_closed_sections_direct(current, chain, &sections, skin)
}

fn skin_of(
    chain: &[RollingBallSegment],
    sample: impl Fn(&[Vec<f64>]) -> Result<Vec<CrossSection>>,
    is_chamfer: bool,
    is_closed: bool,
) -> Result<Skin> {
    let curves = chain
        .iter()
        .map(|seg| match brep_tool::curve(&seg.edge) {
            (Some(c), _, a, b) => Ok((c, a, b)),
            _ => Err(Error::Construction("missing 3D curve on an edge of a chain")),
        })
        .collect::<Result<Vec<_>>>()?;
    let speeds: Vec<_> = curves.iter().map(|(c, _, _)| move |t: f64| Ok(c.d1(t)?.d1.magnitude())).collect();
    let sample = &sample;
    let sections: Vec<_> = (0..chain.len())
        .map(|k| {
            move |ts: &[f64]| -> Result<Vec<Section>> {
                let mut at = vec![vec![]; chain.len()];
                at[k] = ts.to_vec();
                sample(&at)?
                    .iter()
                    .map(|s| {
                        let on = |p: &Pnt| [p.x(), p.y(), p.z(), 1.];
                        if is_chamfer {
                            return Ok(vec![on(&s.p2), on(&s.p1)]);
                        }
                        let (m, w) = arc_apex(s)?;
                        Ok(vec![on(&s.p2), [m.x() * w, m.y() * w, m.z() * w, w], on(&s.p1)])
                    })
                    .collect()
            }
        })
        .collect();
    let runs: Vec<Run> = chain
        .iter()
        .enumerate()
        .map(|(k, seg)| {
            let (c, a, b) = &curves[k];
            let (from, to) = if seg.reversed { (*b, *a) } else { (*a, *b) };
            let mut knots = match c.as_ref() {
                Curve::BSpline(s) => s.knots().iter().copied().filter(|&t| t > *a && t < *b).collect(),
                _ => vec![],
            };
            if seg.reversed {
                knots.reverse();
            }
            Run { from, to, knots, speed: &speeds[k], sections: &sections[k] }
        })
        .collect();
    if is_closed {
        closed_skin(&runs, if is_chamfer { 1 } else { 2 }, !is_chamfer)
    } else {
        open_skin(&runs, if is_chamfer { 1 } else { 2 }, !is_chamfer)
    }
}

/// The surface of a blend round the closed `chain` whose sections `sample` gives at parameters on each edge.
fn closed_skin_of(
    chain: &[RollingBallSegment],
    sample: impl Fn(&[Vec<f64>]) -> Result<Vec<CrossSection>>,
    is_chamfer: bool,
) -> Result<Skin> {
    skin_of(chain, sample, is_chamfer, true)
}

/// The surface of a blend along an open `chain`, respecting interior knots of B-spline edges.
fn open_skin_of(
    chain: &[RollingBallSegment],
    sample: impl Fn(&[Vec<f64>]) -> Result<Vec<CrossSection>>,
    is_chamfer: bool,
) -> Result<Skin> {
    skin_of(chain, sample, is_chamfer, false)
}

/// Exact analytic B-Rep reconstruction for a convex closed rim on a planar cap `F_cap` whose
/// side walls alternate between planar walls `W_i` and convex cylindrical corner fillets `C_i`
/// of radius `rho ≈ r` (e.g., `fillets/corner-radius-equals-round` on drafted boxes and tilted
/// floors, where the rolling ball's cap contact collapses to a single vertex at every corner).
///
/// Replaces the rim with exact analytical `Cylinder` strips along each planar wall and exact
/// pole-free `Sphere` patches at each corner, trimming `F_cap` to the sharp offset polygon and
/// each corner cylinder along its exact great-circle equator.
fn apply_closed_rim_at_corner_radius_direct(
    current: &Shape,
    chain: &[RollingBallSegment],
    is_convex: bool,
    r: f64,
) -> Result<Option<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)>> {
    if !is_convex || chain.len() < 4 || !chain.len().is_multiple_of(2) || r <= 1e-6 {
        return Ok(None);
    }

    let all_faces = collect_solid_faces_with_ori(current);
    let find_ori_face = |sh: &Shape| -> Option<Face> {
        all_faces.iter().find(|f| f.as_shape().is_same(sh)).cloned()
    };

    // 1. Identify the single common planar cap face `f_cap` shared by every segment in `chain`.
    let cap_cand = [&chain[0].f1, &chain[0].f2]
        .into_iter()
        .find(|cand| {
            chain.iter().all(|s| {
                s.f1.as_shape().is_same(cand.as_shape())
                    || s.f2.as_shape().is_same(cand.as_shape())
            })
        });
    let Some(f_cap_raw) = cap_cand else {
        return Ok(None);
    };
    let Some(f_cap) = find_ori_face(f_cap_raw.as_shape()) else {
        return Ok(None);
    };
    let (Some(s_cap_arc), loc_cap) = brep_tool::surface(&f_cap) else {
        return Ok(None);
    };
    let s_cap_w = if loc_cap.is_identity() {
        s_cap_arc
    } else {
        Arc::new(s_cap_arc.transformed(loc_cap.transformation())?)
    };
    let Surface::Plane(pln_cap) = s_cap_w.as_ref() else {
        return Ok(None);
    };
    let cap_s_out = if chain[0].f1.as_shape().is_same(f_cap.as_shape()) {
        chain[0].s1_out
    } else {
        chain[0].s2_out
    };
    let cap_handed = if pln_cap.position().direct() { 1.0 } else { -1.0 };
    let n_cap = Vec3::from_dir(pln_cap.position().direction()).scaled(cap_handed * cap_s_out);
    let p_cap_ref = *pln_cap.location();
    let d_cap = n_cap.x() * p_cap_ref.x() + n_cap.y() * p_cap_ref.y() + n_cap.z() * p_cap_ref.z();

    // 2. Extract ordered `(edge, wall_face, wall_s_out, surf_world)` around `f_cap`.
    struct RimEntry {
        edge: Edge,
        face: Face,
        s_out: f64,
        surf: Arc<Surface>,
    }
    let mut entries: Vec<RimEntry> = Vec::with_capacity(chain.len());
    for seg in chain {
        let (wf_raw, ws_out) = if seg.f1.as_shape().is_same(f_cap.as_shape()) {
            (&seg.f2, seg.s2_out)
        } else {
            (&seg.f1, seg.s1_out)
        };
        let Some(wf) = find_ori_face(wf_raw.as_shape()) else {
            return Ok(None);
        };
        let (Some(hs), loc) = brep_tool::surface(&wf) else {
            return Ok(None);
        };
        let hs_w = if loc.is_identity() {
            hs
        } else {
            Arc::new(hs.transformed(loc.transformation())?)
        };
        entries.push(RimEntry {
            edge: seg.edge.clone(),
            face: wf,
            s_out: ws_out,
            surf: hs_w,
        });
    }

    // Rotate so index 0 is a Plane wall, alternating Plane / Cylinder.
    if matches!(entries[0].surf.as_ref(), Surface::Cylinder(_)) {
        entries.rotate_left(1);
    }
    let n = entries.len() / 2;
    for i in 0..n {
        if !matches!(entries[2 * i].surf.as_ref(), Surface::Plane(_))
            || !matches!(entries[2 * i + 1].surf.as_ref(), Surface::Cylinder(_))
        {
            return Ok(None);
        }
    }

    // 3. Verify all planar walls and equal-radius convex corner cylinders, and solve corner centers `O_i`.
    let solve_3x3 = |a: Vec3, da: f64, b: Vec3, db: f64, c: Vec3, dc: f64| -> Option<Pnt> {
        let bc = b.crossed(&c);
        let det = a.dot(&bc);
        if det.abs() < 1e-10 {
            return None;
        }
        let ca = c.crossed(&a);
        let ab = a.crossed(&b);
        let p = bc
            .scaled(da)
            .added(&ca.scaled(db))
            .added(&ab.scaled(dc))
            .scaled(1.0 / det);
        Some(Pnt::new(p.x(), p.y(), p.z()))
    };

    let mut wall_n = Vec::with_capacity(n);
    let mut wall_d = Vec::with_capacity(n);
    for i in 0..n {
        let Surface::Plane(pl) = entries[2 * i].surf.as_ref() else {
            return Ok(None);
        };
        let handed = if pl.position().direct() { 1.0 } else { -1.0 };
        let nw = Vec3::from_dir(pl.position().direction()).scaled(handed * entries[2 * i].s_out);
        if nw.dot(&n_cap).abs() > 1.0 - 1e-4 {
            return Ok(None);
        }
        let pw = *pl.location();
        wall_d.push(nw.x() * pw.x() + nw.y() * pw.y() + nw.z() * pw.z());
        wall_n.push(nw);
    }

    let mut centers = Vec::with_capacity(n);
    for i in 0..n {
        let next = (i + 1) % n;
        let Surface::Cylinder(cyl) = entries[2 * i + 1].surf.as_ref() else {
            return Ok(None);
        };
        // Corner cylinder must be convex and have radius equal to `r` within tolerance.
        let handed = if cyl.position().direct() { 1.0 } else { -1.0 };
        if handed * entries[2 * i + 1].s_out <= 0.0 {
            return Ok(None);
        }
        if (cyl.radius() - r).abs() > 1e-4 * r {
            return Ok(None);
        }
        let Some(oi) = solve_3x3(
            wall_n[i],
            wall_d[i] - r,
            wall_n[next],
            wall_d[next] - r,
            n_cap,
            d_cap - r,
        ) else {
            return Ok(None);
        };
        // Verify `O_i` lies on cylinder `C_i`'s axis.
        let ax_lin = Lin::from_pnt_dir(*cyl.position().location(), *cyl.position().direction());
        if ax_lin.distance(&oi) > 1e-3 * r {
            return Ok(None);
        }
        centers.push(oi);
    }
    for i in 0..n {
        let prev = (i + n - 1) % n;
        if centers[prev].distance(&centers[i]) < 1e-4 {
            return Ok(None);
        }
    }

    // 4. Locate the existing straight seam/tangency edges between `W_i` and `C_i` (`e_wc_a[i]`)
    //    and between `C_i` and `W_{i+1}` (`e_wc_b[i]`), verifying the new vertices lie on them.
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(current, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    let find_shared_line_edge =
        |fa: &Face, fb: &Face, rim_pt: &Pnt| -> Option<(Edge, Vertex, bool)> {
            let mut ex = Explorer::find(fa.as_shape(), ShapeEnum::Edge);
            while ex.more() {
                if let Ok(e) = to_edge(ex.current()) {
                    if !brep_tool::degenerated(&e) {
                        let idx = ef.find_index(e.as_shape());
                        if idx > 0
                            && ef
                                .find_from_index(idx)
                                .iter()
                                .any(|sh| sh.is_same(fb.as_shape()))
                        {
                            let (v0, v1) = top_exp::vertices(&e, false);
                            let p0 = brep_tool::pnt(&v0);
                            let p1 = brep_tool::pnt(&v1);
                            if p0.distance(rim_pt) < 1e-3 {
                                return Some((e, v1, true));
                            }
                            if p1.distance(rim_pt) < 1e-3 {
                                return Some((e, v0, false));
                            }
                        }
                    }
                }
                ex.next();
            }
            None
        };

    // Find old rim vertices where `W_i` meets `C_i` (`q_a[i]`) and `C_i` meets `W_{i+1}` (`q_b[i]`).
    let shared_rim_pt = |ea: &Edge, eb: &Edge| -> Option<Pnt> {
        let (a0, a1) = top_exp::vertices(ea, false);
        let (b0, b1) = top_exp::vertices(eb, false);
        for va in [&a0, &a1] {
            let pa = brep_tool::pnt(va);
            for vb in [&b0, &b1] {
                if pa.distance(&brep_tool::pnt(vb)) < 1e-3 {
                    return Some(pa);
                }
            }
        }
        None
    };

    struct SideEdgeInfo {
        edge: Edge,
        v_far: Vertex,
        rim_is_v0: bool,
    }
    let mut side_a: Vec<SideEdgeInfo> = Vec::with_capacity(n);
    let mut side_b: Vec<SideEdgeInfo> = Vec::with_capacity(n);
    for i in 0..n {
        let next = (i + 1) % n;
        let Some(qa) = shared_rim_pt(&entries[2 * i].edge, &entries[2 * i + 1].edge) else {
            return Ok(None);
        };
        let Some(qb) = shared_rim_pt(&entries[2 * i + 1].edge, &entries[2 * next].edge) else {
            return Ok(None);
        };
        let Some((ea, va_far, ra_v0)) =
            find_shared_line_edge(&entries[2 * i].face, &entries[2 * i + 1].face, &qa)
        else {
            return Ok(None);
        };
        let Some((eb, vb_far, rb_v0)) =
            find_shared_line_edge(&entries[2 * i + 1].face, &entries[2 * next].face, &qb)
        else {
            return Ok(None);
        };
        // Verify new contact vertices lie strictly on the interior of the side edges.
        let p_wa = centers[i].translated(&wall_n[i].scaled(r));
        let p_wb = centers[i].translated(&wall_n[next].scaled(r));
        let on_seg = |p: &Pnt, a: &Pnt, b: &Pnt| -> bool {
            let ab = Vec3::from_points(a, b);
            let len = ab.magnitude();
            if len < 1e-5 {
                return false;
            }
            let ap = Vec3::from_points(a, p);
            let t = ap.dot(&ab) / (len * len);
            let perp = ap.subtracted(&ab.scaled(t)).magnitude();
            t > 1e-5 && t < 1.0 - 1e-5 && perp < 1e-3
        };
        if !on_seg(&p_wa, &qa, &brep_tool::pnt(&va_far))
            || !on_seg(&p_wb, &qb, &brep_tool::pnt(&vb_far))
        {
            return Ok(None);
        }
        side_a.push(SideEdgeInfo { edge: ea, v_far: va_far, rim_is_v0: ra_v0 });
        side_b.push(SideEdgeInfo { edge: eb, v_far: vb_far, rim_is_v0: rb_v0 });
    }

    // 5. Build exact vertices, straight lines, and great-circle arcs.
    let bb = BRepBuilder;
    let mut v_cap = Vec::with_capacity(n);
    let mut v_wa = Vec::with_capacity(n);
    let mut v_wb = Vec::with_capacity(n);
    let mut p_cap_pts = Vec::with_capacity(n);
    let mut p_wa_pts = Vec::with_capacity(n);
    let mut p_wb_pts = Vec::with_capacity(n);
    for i in 0..n {
        let next = (i + 1) % n;
        let pc = centers[i].translated(&n_cap.scaled(r));
        let pwa = centers[i].translated(&wall_n[i].scaled(r));
        let pwb = centers[i].translated(&wall_n[next].scaled(r));
        p_cap_pts.push(pc);
        p_wa_pts.push(pwa);
        p_wb_pts.push(pwb);
        v_cap.push(bb.make_vertex(&pc, TOL));
        v_wa.push(bb.make_vertex(&pwa, TOL));
        v_wb.push(bb.make_vertex(&pwb, TOL));
    }

    let make_line = |va: &Vertex, vb: &Vertex| -> Result<Edge> {
        let pa = brep_tool::pnt(va);
        let pb = brep_tool::pnt(vb);
        let dv = Vec3::from_points(&pa, &pb);
        let len = dv.magnitude();
        let lc = Arc::new(Curve::Line(Line::from_pnt_dir(pa, Dir::from_vec(dv)?)));
        make_curve_edge(lc, va, vb, 0.0, len)
    };
    let make_arc = |center: Pnt, na: Vec3, nb: Vec3, va: &Vertex, vb: &Vertex| -> Result<Edge> {
        let ang = na.dot(&nb).clamp(-1.0, 1.0).acos();
        let ax_n = na.crossed(&nb).normalized()?;
        let ax2 = Ax2::new(center, Dir::from_vec(ax_n)?, Dir::from_vec(na)?)?;
        let cc = Arc::new(Curve::Circle(Circle::new(ax2, r)?));
        make_curve_edge(cc, va, vb, 0.0, ang)
    };

    let mut e_cap = Vec::with_capacity(n);
    let mut e_wall = Vec::with_capacity(n);
    let mut e_arc_wa = Vec::with_capacity(n);
    let mut e_arc_wb = Vec::with_capacity(n);
    let mut e_arc_c = Vec::with_capacity(n);
    let mut e_side_a_new = Vec::with_capacity(n);
    let mut e_side_b_new = Vec::with_capacity(n);

    for i in 0..n {
        let prev = (i + n - 1) % n;
        let next = (i + 1) % n;
        e_cap.push(make_line(&v_cap[prev], &v_cap[i])?);
        e_wall.push(make_line(&v_wb[prev], &v_wa[i])?);
        e_arc_wa.push(make_arc(centers[i], n_cap, wall_n[i], &v_cap[i], &v_wa[i])?);
        e_arc_wb.push(make_arc(centers[i], n_cap, wall_n[next], &v_cap[i], &v_wb[i])?);
        e_arc_c.push(make_arc(centers[i], wall_n[i], wall_n[next], &v_wa[i], &v_wb[i])?);
        e_side_a_new.push(retrim_general_edge(
            &side_a[i].edge,
            &side_a[i].v_far,
            &v_wa[i],
            side_a[i].rim_is_v0,
        )?);
        e_side_b_new.push(retrim_general_edge(
            &side_b[i].edge,
            &side_b[i].v_far,
            &v_wb[i],
            side_b[i].rim_is_v0,
        )?);
    }

    // 6. Rebuild the planar cap face `f_cap_new` (replacing the outer rim loop with `e_cap[0..n]`,
    //    keeping any inner holes untouched).
    let f_cap_new = {
        let s_cap_can = canonical_right_handed_surface(s_cap_w.clone());
        let Surface::Plane(pln_can) = s_cap_can.as_ref() else {
            return Ok(None);
        };
        let pos_can = pln_can.position();
        let n_can = Vec3::from_dir(pos_can.direction());
        let cap_ori = if n_can.dot(&n_cap) >= 0.0 {
            Orientation::Forward
        } else {
            Orientation::Reversed
        };
        let nf = bb.make_face(Some(s_cap_can.clone()), TOL);

        // Compute 2D signed area of `p_cap_pts` in `pos_can` to ensure CCW outer wire on Forward face.
        let uv_pts: Vec<Pnt2d> = p_cap_pts
            .iter()
            .map(|p| {
                let (u, v) = elslib::plane_parameters(pos_can, p);
                Pnt2d::new(u, v)
            })
            .collect();
        let mut sa2 = 0.0;
        for i in 0..n {
            let a = uv_pts[i];
            let b = uv_pts[(i + 1) % n];
            sa2 += a.x() * b.y() - b.x() * a.y();
        }
        let nw = bb.make_wire();
        // `e_cap[i]` runs from `v_cap[i-1]` to `v_cap[i]`, so iterating i=1..=n gives `v_cap[0]->v_cap[1]->...->v_cap[0]`.
        if sa2 >= 0.0 {
            for k in 1..=n {
                let e = &e_cap[k % n];
                attach_accurate_pcurve_on_face(&bb, e, &nf, s_cap_can.as_ref(), None)?;
                bb.add(&nw, &e.oriented(Orientation::Forward))?;
            }
        } else {
            for k in (1..=n).rev() {
                let e = &e_cap[k % n];
                attach_accurate_pcurve_on_face(&bb, e, &nf, s_cap_can.as_ref(), None)?;
                bb.add(&nw, &e.oriented(Orientation::Reversed))?;
            }
        }
        nw.set_closed(true);
        bb.add(&nf, &nw)?;

        // Copy any inner wires from `f_cap`.
        let is_rim_edge = |e: &Edge| {
            entries.iter().any(|en| en.edge.as_shape().is_same(e.as_shape()))
        };
        let mut it_w = TIterator::new(f_cap.as_shape(), false, false);
        while it_w.more() {
            let w_child = it_w.value();
            let mut has_rim = false;
            let mut it_e = TIterator::new(w_child, false, false);
            while it_e.more() {
                if let Ok(e) = to_edge(it_e.value()) {
                    if is_rim_edge(&e) {
                        has_rim = true;
                        break;
                    }
                }
                it_e.next();
            }
            if !has_rim {
                let w_ori = w_child.orientation();
                let hole_w = bb.make_wire();
                let mut it_e2 = TIterator::new(w_child, false, false);
                while it_e2.more() {
                    if let Ok(oe) = to_edge(it_e2.value()) {
                        attach_accurate_pcurve_on_face(&bb, &oe, &nf, s_cap_can.as_ref(), None)?;
                        bb.add(&hole_w, oe.as_shape())?;
                    }
                    it_e2.next();
                }
                hole_w.set_closed(true);
                bb.add(&nf, &hole_w.oriented(w_ori))?;
            }
            it_w.next();
        }
        nf.oriented(cap_ori)
    };

    // 7. Helper to rebuild a side face (planar wall `W_i` or corner cylinder `C_i`) by replacing
    //    its rim edge and retrimming its two adjacent side edges.
    let rebuild_side_face = |old_f: &Face,
                             old_rim: &Edge,
                             new_rim: &Edge,
                             p_rim_start_new: Pnt,
                             p_rim_end_new: Pnt,
                             s1_old: &Edge,
                             s1_new: &Edge,
                             s2_old: &Edge,
                             s2_new: &Edge|
     -> Result<Face> {
        let (Some(hs), loc) = brep_tool::surface(old_f) else {
            return Err(Error::Construction("missing surface on side face"));
        };
        let hs_w = if loc.is_identity() {
            hs
        } else {
            Arc::new(hs.transformed(loc.transformation())?)
        };
        let s_can = canonical_right_handed_surface(hs_w);
        let old_ori = old_f.as_shape().orientation();
        let nf = bb.make_face(Some(s_can.clone()), TOL);

        let u_ref_mid = {
            let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(old_rim, old_f);
            pc_opt.and_then(|pc| pc.d0(0.5 * (fp + lp)).ok().map(|uv| uv.x()))
        };

        let mut it_w = TIterator::new(old_f.as_shape(), false, false);
        while it_w.more() {
            let w_child = it_w.value();
            let w_ori = w_child.orientation();
            let mut old_edges = Vec::new();
            let mut it_e = TIterator::new(w_child, false, false);
            while it_e.more() {
                if let Ok(e) = to_edge(it_e.value()) {
                    old_edges.push(e);
                }
                it_e.next();
            }
            old_edges = in_wire_order(old_edges);
            let nw = bb.make_wire();
            for oe in &old_edges {
                if oe.as_shape().is_same(old_rim.as_shape()) {
                    let (vs, ve) = top_exp::vertices(oe, true);
                    let ps = brep_tool::pnt(&vs);
                    let pe = brep_tool::pnt(&ve);
                    // Determine orientation of `new_rim` matching `oe`'s traversal direction.
                    let d_same = ps.distance(&p_rim_start_new) + pe.distance(&p_rim_end_new);
                    let d_rev = ps.distance(&p_rim_end_new) + pe.distance(&p_rim_start_new);
                    let ori = if d_same <= d_rev {
                        Orientation::Forward
                    } else {
                        Orientation::Reversed
                    };
                    attach_accurate_pcurve_on_face(&bb, new_rim, &nf, s_can.as_ref(), u_ref_mid)?;
                    bb.add(&nw, &new_rim.oriented(ori))?;
                } else if oe.as_shape().is_same(s1_old.as_shape()) {
                    attach_accurate_pcurve_on_face(&bb, s1_new, &nf, s_can.as_ref(), u_ref_mid)?;
                    bb.add(&nw, &s1_new.oriented(oe.as_shape().orientation()))?;
                } else if oe.as_shape().is_same(s2_old.as_shape()) {
                    attach_accurate_pcurve_on_face(&bb, s2_new, &nf, s_can.as_ref(), u_ref_mid)?;
                    bb.add(&nw, &s2_new.oriented(oe.as_shape().orientation()))?;
                } else {
                    if loc.is_identity() && Arc::ptr_eq(&s_can, &brep_tool::surface(old_f).0.unwrap()) {
                        copy_edge_pcurves(&bb, oe, old_f, &nf)?;
                    } else {
                        attach_accurate_pcurve_on_face(&bb, oe, &nf, s_can.as_ref(), u_ref_mid)?;
                    }
                    bb.add(&nw, oe.as_shape())?;
                }
            }
            nw.set_closed(true);
            bb.add(&nf, &nw.oriented(w_ori))?;
            it_w.next();
        }
        Ok(nf.oriented(old_ori))
    };

    let mut f_walls_new = Vec::with_capacity(n);
    let mut f_cyls_new = Vec::with_capacity(n);
    for i in 0..n {
        let prev = (i + n - 1) % n;
        f_walls_new.push(rebuild_side_face(
            &entries[2 * i].face,
            &entries[2 * i].edge,
            &e_wall[i],
            p_wb_pts[prev],
            p_wa_pts[i],
            &side_b[prev].edge,
            &e_side_b_new[prev],
            &side_a[i].edge,
            &e_side_a_new[i],
        )?);
        f_cyls_new.push(rebuild_side_face(
            &entries[2 * i + 1].face,
            &entries[2 * i + 1].edge,
            &e_arc_c[i],
            p_wa_pts[i],
            p_wb_pts[i],
            &side_a[i].edge,
            &e_side_a_new[i],
            &side_b[i].edge,
            &e_side_b_new[i],
        )?);
    }

    // 8. Build exact cylindrical rim blend faces `f_rim_cyl[i]` (one per planar wall `W_i`)
    //    and exact pole-free spherical corner faces `f_sph[i]` (one per corner cylinder `C_i`).
    let mut f_rim_cyls = Vec::with_capacity(n);
    let mut f_sphs = Vec::with_capacity(n);
    for i in 0..n {
        let prev = (i + n - 1) % n;
        let dv = Vec3::from_points(&centers[prev], &centers[i]);
        let len = dv.magnitude();
        let mut ax_dir = dv.scaled(1.0 / len);
        let mut orig = centers[prev];
        let mut flipped_ax = false;
        if ax_dir.crossed(&n_cap).dot(&wall_n[i]) < 0.0 {
            ax_dir = ax_dir.reversed();
            orig = centers[i];
            flipped_ax = true;
        }
        let theta = n_cap.dot(&wall_n[i]).clamp(-1.0, 1.0).acos();
        let cyl_ax3 = Ax3::new(orig, Dir::from_vec(ax_dir)?, Dir::from_vec(n_cap)?)?;
        let hs_cyl = Arc::new(Surface::Cylinder(CylindricalSurface::new(cyl_ax3, r)?));
        let f_cyl = bb.make_face(Some(hs_cyl), TOL);
        let w = bb.make_wire();
        if !flipped_ax {
            // (0,0)->(theta,0): e_arc_wb[prev] (Fwd)
            // (theta,0)->(theta,len): e_wall[i] (Fwd)
            // (theta,len)->(0,len): e_arc_wa[i] (Rev)
            // (0,len)->(0,0): e_cap[i] (Rev)
            attach_uv_line_pcurve(&bb, &e_arc_wb[prev], &f_cyl, Pnt2d::new(0.0, 0.0), Pnt2d::new(theta, 0.0))?;
            attach_uv_line_pcurve(&bb, &e_wall[i], &f_cyl, Pnt2d::new(theta, 0.0), Pnt2d::new(theta, len))?;
            attach_uv_line_pcurve(&bb, &e_arc_wa[i], &f_cyl, Pnt2d::new(0.0, len), Pnt2d::new(theta, len))?;
            attach_uv_line_pcurve(&bb, &e_cap[i], &f_cyl, Pnt2d::new(0.0, 0.0), Pnt2d::new(0.0, len))?;
            bb.add(&w, &e_arc_wb[prev].oriented(Orientation::Forward))?;
            bb.add(&w, &e_wall[i].oriented(Orientation::Forward))?;
            bb.add(&w, &e_arc_wa[i].oriented(Orientation::Reversed))?;
            bb.add(&w, &e_cap[i].oriented(Orientation::Reversed))?;
        } else {
            // orig = centers[i] (v=0), centers[prev] (v=len):
            // (0,0)->(theta,0): e_arc_wa[i] (Fwd)
            // (theta,0)->(theta,len): e_wall[i] (Rev: v_wa[i] -> v_wb[prev])
            // (theta,len)->(0,len): e_arc_wb[prev] (Rev)
            // (0,len)->(0,0): e_cap[i] (Fwd: v_cap[prev] -> v_cap[i])
            attach_uv_line_pcurve(&bb, &e_arc_wa[i], &f_cyl, Pnt2d::new(0.0, 0.0), Pnt2d::new(theta, 0.0))?;
            attach_uv_line_pcurve(&bb, &e_wall[i], &f_cyl, Pnt2d::new(theta, len), Pnt2d::new(theta, 0.0))?;
            attach_uv_line_pcurve(&bb, &e_arc_wb[prev], &f_cyl, Pnt2d::new(0.0, len), Pnt2d::new(theta, len))?;
            attach_uv_line_pcurve(&bb, &e_cap[i], &f_cyl, Pnt2d::new(0.0, len), Pnt2d::new(0.0, 0.0))?;
            bb.add(&w, &e_arc_wa[i].oriented(Orientation::Forward))?;
            bb.add(&w, &e_wall[i].oriented(Orientation::Reversed))?;
            bb.add(&w, &e_arc_wb[prev].oriented(Orientation::Reversed))?;
            bb.add(&w, &e_cap[i].oriented(Orientation::Forward))?;
        }
        w.set_closed(true);
        bb.add(&f_cyl, &w)?;
        f_rim_cyls.push(f_cyl);

        // Pole-free spherical corner patch at `centers[i]`.
        let next = (i + 1) % n;
        let norms = [n_cap, wall_n[i], wall_n[next]];
        let avg_u = norms[0].added(&norms[1]).added(&norms[2]).normalized()?;
        let x_ref = avg_u.reversed();
        let seed = if avg_u.x().abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let b1 = seed.subtracted(&avg_u.scaled(seed.dot(&avg_u))).normalized()?;
        let b2 = avg_u.crossed(&b1);
        let mut best_pole = b1;
        let mut best_lat = f64::INFINITY;
        for step in 0..16 {
            let ang = PI * (step as f64 / 16.0);
            let cand = b1.scaled(ang.cos()).added(&b2.scaled(ang.sin()));
            let ml = norms.iter().map(|nv| nv.dot(&cand).abs()).fold(0.0_f64, f64::max);
            if ml < best_lat {
                best_lat = ml;
                best_pole = cand;
            }
        }
        let sph_ax3 = Ax3::new(centers[i], Dir::from_vec(best_pole)?, Dir::from_vec(x_ref)?)?;
        let hs_sph = Arc::new(Surface::Sphere(SphericalSurface::new(sph_ax3, r)?));
        let x_ax = Vec3::from_dir(sph_ax3.x_direction());
        let y_ax = Vec3::from_dir(sph_ax3.y_direction());
        let z_ax = Vec3::from_dir(sph_ax3.direction());
        let sph_uv = |p: Pnt| -> Pnt2d {
            let d = Vec3::from_points(&centers[i], &p);
            let u = d.dot(&y_ax).atan2(d.dot(&x_ax)).rem_euclid(2.0 * PI);
            let v = (d.dot(&z_ax) / r).clamp(-1.0, 1.0).asin();
            Pnt2d::new(u, v)
        };
        let uv0 = sph_uv(p_cap_pts[i]);
        let uv1 = sph_uv(p_wa_pts[i]);
        let uv2 = sph_uv(p_wb_pts[i]);
        let sa2 = (uv1.x() - uv0.x()) * (uv2.y() - uv0.y())
            - (uv2.x() - uv0.x()) * (uv1.y() - uv0.y());
        let f_sph = bb.make_face(Some(hs_sph.clone()), TOL);
        let ws = bb.make_wire();
        attach_accurate_pcurve_on_face(&bb, &e_arc_wa[i], &f_sph, hs_sph.as_ref(), Some(PI))?;
        attach_accurate_pcurve_on_face(&bb, &e_arc_c[i], &f_sph, hs_sph.as_ref(), Some(PI))?;
        attach_accurate_pcurve_on_face(&bb, &e_arc_wb[i], &f_sph, hs_sph.as_ref(), Some(PI))?;
        if sa2 >= 0.0 {
            bb.add(&ws, &e_arc_wa[i].oriented(Orientation::Forward))?;
            bb.add(&ws, &e_arc_c[i].oriented(Orientation::Forward))?;
            bb.add(&ws, &e_arc_wb[i].oriented(Orientation::Reversed))?;
        } else {
            bb.add(&ws, &e_arc_wb[i].oriented(Orientation::Forward))?;
            bb.add(&ws, &e_arc_c[i].oriented(Orientation::Reversed))?;
            bb.add(&ws, &e_arc_wa[i].oriented(Orientation::Reversed))?;
        }
        ws.set_closed(true);
        bb.add(&f_sph, &ws)?;
        f_sphs.push(f_sph);
    }

    // 9. Assemble final solid and verify BRepCheck validity.
    let mut out_faces = Vec::with_capacity(all_faces.len() + 2 * n);
    let mut mod_pairs = Vec::new();
    for f in &all_faces {
        if f.as_shape().is_same(f_cap.as_shape()) {
            out_faces.push(f_cap_new.clone());
            mod_pairs.push((f_cap.as_shape().clone(), f_cap_new.as_shape().clone()));
        } else if let Some(i) = (0..n).find(|&i| f.as_shape().is_same(entries[2 * i].face.as_shape())) {
            out_faces.push(f_walls_new[i].clone());
            mod_pairs.push((entries[2 * i].face.as_shape().clone(), f_walls_new[i].as_shape().clone()));
        } else if let Some(i) = (0..n).find(|&i| f.as_shape().is_same(entries[2 * i + 1].face.as_shape())) {
            out_faces.push(f_cyls_new[i].clone());
            mod_pairs.push((entries[2 * i + 1].face.as_shape().clone(), f_cyls_new[i].as_shape().clone()));
        } else {
            out_faces.push(f.clone());
        }
    }
    let mut blend_shapes = Vec::with_capacity(2 * n);
    for fc in &f_rim_cyls {
        out_faces.push(fc.clone());
    }
    for fs in &f_sphs {
        out_faces.push(fs.clone());
    }
    let (solid, flipped) = assemble_positive_solid(&out_faces)?;
    for fc in &f_rim_cyls {
        blend_shapes.push(if flipped { fc.as_shape().reversed() } else { fc.as_shape().clone() });
    }
    for fs in &f_sphs {
        blend_shapes.push(if flipped { fs.as_shape().reversed() } else { fs.as_shape().clone() });
    }
    if let Ok(an) = occt_check::Analyzer::new(&solid, true) {
        if !an.is_valid(&solid).unwrap_or(false) {
            return Ok(None);
        }
    }
    Ok(Some((solid, blend_shapes, mod_pairs)))
}

/// Direct topological B-Rep reconstruction for a closed tangent-continuous chain of vertical
/// extruded wall faces (`Plane` + `Cylinder` parallel to a common extrusion axis `Z`) meeting a
/// single spherical base face `F1` (e.g., `fillet/vane-on-a-spherical-crown`).
///
/// Parametrizes the rolling ball directly by wall contact point `P2` across every seam so leaning
/// cross-sections are 100% exact (`C^1`) across `Plane`–`Cylinder` transitions and periodic seams!
fn apply_closed_extruded_wall_on_surface_direct(
    current: &Shape,
    chain: &[RollingBallSegment],
    is_convex: bool,
    r: f64,
) -> Result<Option<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)>> {
    let m = chain.len();
    if m < 2 {
        return Ok(None);
    }
    // All segments must share the same base face F1, which must be a Sphere.
    let f1_ref = &chain[0].f1;
    if !chain.iter().all(|s| s.f1.as_shape().is_same(f1_ref.as_shape())) {
        return Ok(None);
    }
    let (Some(s1_arc), _) = brep_tool::surface(f1_ref) else {
        return Ok(None);
    };
    let Surface::Sphere(sph) = s1_arc.as_ref() else {
        return Ok(None);
    };

    // Determine common vertical extrusion axis Z from the wall faces F2_k.
    let mut z_ax_opt: Option<Vec3> = None;
    let mut plane_normals: Vec<Vec3> = Vec::new();
    for seg in chain {
        let (Some(s2_arc), _) = brep_tool::surface(&seg.f2) else {
            return Ok(None);
        };
        match s2_arc.as_ref() {
            Surface::Cylinder(cyl) => {
                let ax = Vec3::from_dir(cyl.position().direction());
                if let Some(z0) = z_ax_opt {
                    if z0.dot(&ax).abs() < 1.0 - 1e-4 {
                        return Ok(None);
                    }
                } else {
                    z_ax_opt = Some(ax);
                }
            }
            Surface::Plane(pln) => {
                plane_normals.push(Vec3::from_dir(pln.axis().direction()));
            }
            _ => return Ok(None),
        }
    }
    let z_ax = if let Some(z) = z_ax_opt {
        z
    } else {
        let mut found = None;
        'find_z: for i in 0..plane_normals.len() {
            for j in (i + 1)..plane_normals.len() {
                let cr = plane_normals[i].crossed(&plane_normals[j]);
                if cr.magnitude() > 1e-4 {
                    found = cr.normalized().ok();
                    break 'find_z;
                }
            }
        }
        let Some(z) = found else { return Ok(None) };
        z
    };
    // Verify all planar wall faces are parallel to z_ax.
    for n in &plane_normals {
        if n.dot(&z_ax).abs() > 1e-4 {
            return Ok(None);
        }
    }

    // Build orthonormal (x_ax, y_ax, z_ax) centered at sphere origin.
    let sph_orig = *sph.location();
    let sph_r = sph.radius();
    let ref_v = if z_ax.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let x_ax = ref_v.subtracted(&z_ax.scaled(ref_v.dot(&z_ax))).normalized()?;
    let y_ax = z_ax.crossed(&x_ax);

    let to_xy = |p: &Pnt| -> (f64, f64) {
        let v = Vec3::from_points(&sph_orig, p);
        (v.dot(&x_ax), v.dot(&y_ax))
    };
    let z_of = |p: &Pnt| -> f64 { Vec3::from_points(&sph_orig, p).dot(&z_ax) };
    let from_xyz = |x: f64, y: f64, z: f64| -> Pnt {
        sph_orig
            .translated(&x_ax.scaled(x))
            .translated(&y_ax.scaled(y))
            .translated(&z_ax.scaled(z))
    };

    // Determine sphere outward normal radial sign (+1 = convex outer sphere, -1 = inner cavity).
    let bac0 = BRepAdaptorCurve::new(&chain[0].edge)?;
    let t0_mid = 0.5 * (bac0.first_parameter() + bac0.last_parameter());
    let p0_mid = bac0.d0(t0_mid)?;
    let (u1m, v1m) = project_pnt_on_surface(
        s1_arc.as_ref(),
        Some(f1_ref),
        Some(&chain[0].edge),
        Some(t0_mid),
        &p0_mid,
    )
    .ok_or(Error::NotDone("failed to project midpoint onto sphere"))?;
    let d1_sph = s1_arc.d1(u1m, v1m)?;
    let n_sph_out = d1_sph.d1u.crossed(&d1_sph.d1v).normalized()?.scaled(chain[0].s1_out);
    let r_sph_dir = Vec3::from_points(&sph_orig, &p0_mid).normalized()?;
    let sph_out_sign = if n_sph_out.dot(&r_sph_dir) >= 0.0 { 1.0 } else { -1.0 };
    let z_branch = if z_of(&p0_mid) >= 0.0 { 1.0 } else { -1.0 };
    let c_sign = if is_convex { -1.0 } else { 1.0 };
    let r_eff = sph_r + c_sign * sph_out_sign * r;
    if r_eff <= 1e-6 {
        return Err(Error::RadiusTooBig("fillet radius collapses sphere"));
    }

    // Solve exact rolling-ball section for any wall 2D point q2 and outward 2D unit normal n2.
    let eval_station = |q2: (f64, f64), n2_2d: (f64, f64), tan_2d: (f64, f64)| -> Result<CrossSection> {
        let cx = q2.0 + c_sign * r * n2_2d.0;
        let cy = q2.1 + c_sign * r * n2_2d.1;
        let rem2 = r_eff * r_eff - cx * cx - cy * cy;
        if rem2 <= 1e-6 {
            return Err(Error::RadiusTooBig("rolling ball leaves sphere equator"));
        }
        let cz = z_branch * rem2.sqrt();
        let center = from_xyz(cx, cy, cz);
        let u_sph = Vec3::from_points(&sph_orig, &center).normalized()?;
        let p1 = sph_orig.translated(&u_sph.scaled(sph_r));
        let p2 = from_xyz(q2.0, q2.1, cz);
        let n1_3d = u_sph.scaled(sph_out_sign);
        let n2_3d = x_ax.scaled(n2_2d.0).added(&y_ax.scaled(n2_2d.1));
        let nplan = x_ax.scaled(tan_2d.0).added(&y_ax.scaled(tan_2d.1)).normalized()?;
        build_true_ball_section(p2, nplan, p1, p2, center, n1_3d, n2_3d, c_sign, r, 9)
    };

    // Sample each segment along its exact 2D wall footprint and build one clamped rational BSplineSurface.
    let mut blend_surfs: Vec<BSplineSurface> = Vec::with_capacity(m);
    let mut old_junctions: Vec<Pnt> = Vec::with_capacity(m);

    for seg in chain {
        let bac = BRepAdaptorCurve::new(&seg.edge)?;
        let (u0, u1) = (bac.first_parameter(), bac.last_parameter());
        let (t_s, t_e) = if seg.reversed { (u1, u0) } else { (u0, u1) };
        let p_s = bac.d0(t_s)?;
        let p_e = bac.d0(t_e)?;
        let p_m = bac.d0(0.5 * (t_s + t_e))?;
        old_junctions.push(p_s);

        let (Some(s2_arc), _) = brep_tool::surface(&seg.f2) else {
            return Ok(None);
        };
        let a2 = to_xy(&p_s);
        let b2 = to_xy(&p_e);
        let m2 = to_xy(&p_m);

        let mut seg_secs: Vec<CrossSection> = Vec::new();
        match s2_arc.as_ref() {
            Surface::Plane(pln) => {
                let n_raw = Vec3::from_dir(pln.axis().direction()).scaled(seg.s2_out);
                let n2_2d_raw = (n_raw.dot(&x_ax), n_raw.dot(&y_ax));
                let nl = n2_2d_raw.0.hypot(n2_2d_raw.1);
                if nl < 1e-6 {
                    return Ok(None);
                }
                let n2_2d = (n2_2d_raw.0 / nl, n2_2d_raw.1 / nl);
                let dx = b2.0 - a2.0;
                let dy = b2.1 - a2.1;
                let l = dx.hypot(dy);
                if l < 1e-6 {
                    return Ok(None);
                }
                let tan_2d = (dx / l, dy / l);
                let n_spans = 32usize;
                for i in 0..=n_spans {
                    let s = i as f64 / n_spans as f64;
                    let q2 = (a2.0 + s * dx, a2.1 + s * dy);
                    seg_secs.push(eval_station(q2, n2_2d, tan_2d)?);
                }
            }
            Surface::Cylinder(cyl) => {
                let c2 = to_xy(cyl.position().location());
                let r_cyl = cyl.radius();
                let phi_a = (a2.1 - c2.1).atan2(a2.0 - c2.0);
                let phi_m_raw = (m2.1 - c2.1).atan2(m2.0 - c2.0);
                let phi_b_raw = (b2.1 - c2.1).atan2(b2.0 - c2.0);
                // Unwrap phi_b and phi_m so phi_m lies strictly between phi_a and phi_b.
                let mut phi_b = phi_b_raw;
                while phi_b - phi_a > PI {
                    phi_b -= 2.0 * PI;
                }
                while phi_b - phi_a < -PI {
                    phi_b += 2.0 * PI;
                }
                let mut phi_m = phi_m_raw;
                while phi_m - phi_a > PI {
                    phi_m -= 2.0 * PI;
                }
                while phi_m - phi_a < -PI {
                    phi_m += 2.0 * PI;
                }
                if (phi_b - phi_a) * (phi_m - phi_a) < 0.0
                    || (phi_m - phi_a).abs() > (phi_b - phi_a).abs()
                {
                    if phi_b > phi_a {
                        phi_b -= 2.0 * PI;
                    } else {
                        phi_b += 2.0 * PI;
                    }
                }
                // Verify outward radial sign of the cylinder face.
                let (u2m, v2m) = project_pnt_on_surface(
                    s2_arc.as_ref(),
                    Some(&seg.f2),
                    Some(&seg.edge),
                    Some(0.5 * (t_s + t_e)),
                    &p_m,
                )
                .ok_or(Error::NotDone("failed to project midpoint onto cylinder"))?;
                let d2 = s2_arc.d1(u2m, v2m)?;
                let n_cyl_out = d2.d1u.crossed(&d2.d1v).normalized()?.scaled(seg.s2_out);
                let rad_m = x_ax
                    .scaled(m2.0 - c2.0)
                    .added(&y_ax.scaled(m2.1 - c2.1))
                    .normalized()?;
                let rad_sign = if n_cyl_out.dot(&rad_m) >= 0.0 { 1.0 } else { -1.0 };
                let dir_sign = if phi_b >= phi_a { 1.0 } else { -1.0 };
                let n_spans = 24usize;
                for i in 0..=n_spans {
                    let s = i as f64 / n_spans as f64;
                    let phi = phi_a + s * (phi_b - phi_a);
                    let (sp, cp) = phi.sin_cos();
                    let q2 = (c2.0 + r_cyl * cp, c2.1 + r_cyl * sp);
                    let n2_2d = (rad_sign * cp, rad_sign * sp);
                    let tan_2d = (-dir_sign * sp, dir_sign * cp);
                    seg_secs.push(eval_station(q2, n2_2d, tan_2d)?);
                }
            }
            _ => return Ok(None),
        }

        blend_surfs.push(build_clamped_blend_surface(&seg_secs)?);
    }

    // Build shared junction vertices, cross-section arc edges, rail edges, and M blend faces!
    let bb = BRepBuilder;
    let mut vp2s: Vec<Vertex> = Vec::with_capacity(m);
    let mut vp1s: Vec<Vertex> = Vec::with_capacity(m);
    for k in 0..m {
        let (u0, _, v0, v1) = blend_surfs[k].bounds();
        vp2s.push(bb.make_vertex(&blend_surfs[k].d0(u0, v0)?, TOL));
        vp1s.push(bb.make_vertex(&blend_surfs[k].d0(u0, v1)?, TOL));
    }

    let mut e_cross: Vec<Edge> = Vec::with_capacity(m);
    let mut e_p2: Vec<Edge> = Vec::with_capacity(m);
    let mut e_p1: Vec<Edge> = Vec::with_capacity(m);
    for k in 0..m {
        let kn = (k + 1) % m;
        let (u0, u1, v0, v1) = blend_surfs[k].bounds();
        e_cross.push(make_curve_edge(
            Arc::new(blend_surfs[k].u_iso(u0)?),
            &vp2s[k],
            &vp1s[k],
            v0,
            v1,
        )?);
        e_p2.push(make_curve_edge(
            Arc::new(blend_surfs[k].v_iso(v0)?),
            &vp2s[k],
            &vp2s[kn],
            u0,
            u1,
        )?);
        e_p1.push(make_curve_edge(
            Arc::new(blend_surfs[k].v_iso(v1)?),
            &vp1s[k],
            &vp1s[kn],
            u0,
            u1,
        )?);
    }

    let mut f_blends_raw: Vec<Face> = Vec::with_capacity(m);
    for k in 0..m {
        let kn = (k + 1) % m;
        let (u0, u1, v0, v1) = blend_surfs[k].bounds();
        f_blends_raw.push(make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(blend_surfs[k].clone())),
            &e_p2[k],
            &e_cross[kn],
            &e_p1[k],
            &e_cross[k],
            u0,
            u1,
            v0,
            v1,
        )?);
    }

    // Locate oriented F1 and all unique oriented wall faces F2_u in `current`.
    let solid_faces = collect_solid_faces_with_ori(current);
    let f1_old = solid_faces
        .iter()
        .find(|sf| sf.as_shape().is_same(f1_ref.as_shape()))
        .cloned()
        .ok_or(Error::NoSuchObject("F1 sphere face not found in solid"))?;

    let mut unique_f2_olds: Vec<Face> = Vec::new();
    for seg in chain {
        if !unique_f2_olds
            .iter()
            .any(|f| f.as_shape().is_same(seg.f2.as_shape()))
        {
            if let Some(fo) = solid_faces
                .iter()
                .find(|sf| sf.as_shape().is_same(seg.f2.as_shape()))
            {
                unique_f2_olds.push(fo.clone());
            } else {
                return Ok(None);
            }
        }
    }

    // Helper: retrim any curved or straight seam/adjacent edge once (shared across adjacent faces).
    let retrim_edge_3d = |oe: &Edge, nv0: &Vertex, nv1: &Vertex| -> Result<(Edge, f64, f64, f64, f64)> {
        let (Some(c3), loc, old_t0, old_t1) = brep_tool::curve(oe) else {
            return Err(Error::Construction("missing 3D curve on seam/adjacent edge"));
        };
        let c_world = if loc.is_identity() {
            c3
        } else {
            Arc::new(c3.transformed(loc.transformation())?)
        };
        let p0 = brep_tool::pnt(nv0);
        let p1 = brep_tool::pnt(nv1);
        let pad = 0.5 * (old_t1 - old_t0).abs().max(1.0);
        let (t0_new, d0) = project_pnt_on_curve_range(c_world.as_ref(), old_t0 - pad, old_t1 + pad, &p0)
            .ok_or(Error::Construction("failed to project start vertex on edge"))?;
        let (t1_new, d1) = project_pnt_on_curve_range(c_world.as_ref(), old_t0 - pad, old_t1 + pad, &p1)
            .ok_or(Error::Construction("failed to project end vertex on edge"))?;
        if d0 > 1e-2 || d1 > 1e-2 || (t1_new - t0_new).abs() < 1e-8 {
            return Err(Error::Construction("retrimmed seam/adjacent edge projection failed"));
        }
        let te = MakeEdge::curve_vertices_params(&c_world, nv0, nv1, t0_new, t1_new)?
            .edge()?
            .clone();
        Ok((te, old_t0, old_t1, t0_new, t1_new))
    };

    let attach_retrimmed_pcurves = |oe: &Edge,
                                    te: &Edge,
                                    old_t0: f64,
                                    old_t1: f64,
                                    new_t0: f64,
                                    new_t1: f64,
                                    old_f: &Face,
                                    new_f: &Face,
                                    surf: &Surface|
     -> Result<()> {
        let old_f_fwd = old_f.oriented(Orientation::Forward);
        if brep_tool::is_closed_on_face(oe, &old_f_fwd) {
            let ef = oe.oriented(Orientation::Forward);
            let er = oe.oriented(Orientation::Reversed);
            let (c1_opt, fp1, lp1, _) = brep_tool::curve_on_surface(&ef, &old_f_fwd);
            let (c2_opt, fp2, lp2, _) = brep_tool::curve_on_surface(&er, &old_f_fwd);
            let old_span = old_t1 - old_t0;
            let shift_pc = |pc_opt: Option<Arc<Curve2d>>, fp: f64, lp: f64| -> Result<Option<Arc<Curve2d>>> {
                let Some(pc) = pc_opt else { return Ok(None) };
                let s0 = (new_t0 - old_t0) / old_span;
                let s1 = (new_t1 - old_t0) / old_span;
                let uv_a = pc.d0(fp)?;
                let uv_b = pc.d0(lp)?;
                let n_a = Pnt2d::new(
                    uv_a.x() + s0 * (uv_b.x() - uv_a.x()),
                    uv_a.y() + s0 * (uv_b.y() - uv_a.y()),
                );
                let n_b = Pnt2d::new(
                    uv_a.x() + s1 * (uv_b.x() - uv_a.x()),
                    uv_a.y() + s1 * (uv_b.y() - uv_a.y()),
                );
                Ok(Some(Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                    vec![n_a, n_b],
                    vec![new_t0, new_t1],
                    vec![2, 2],
                    1,
                    false,
                )?))))
            };
            let nc1 = shift_pc(c1_opt, fp1, lp1)?;
            let nc2 = shift_pc(c2_opt, fp2, lp2)?;
            bb.update_edge_pcurves_face(te, nc1, nc2, new_f, TOL)?;
            bb.same_parameter(te, true)?;
            bb.same_range(te, true)?;
        } else {
            let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(oe, old_f);
            let u_ref = pc_opt
                .and_then(|pc| pc.d0(0.5 * (fp + lp)).ok())
                .map(|uv| uv.x());
            attach_accurate_pcurve_on_face(&bb, te, new_f, surf, u_ref)?;
        }
        Ok(())
    };

    // Global cache of retrimmed edges so shared vertical edges between F2_u and F2_v stay identical!
    let mut shared_edge_cache: HashMap<usize, (Edge, f64, f64, f64, f64)> = HashMap::new();

    let mut rebuild_side_face = |old_f: &Face, is_f1: bool| -> Result<Face> {
        let (Some(s_arc), _) = brep_tool::surface(old_f) else {
            return Err(Error::Construction("missing surface on side face"));
        };
        let s_arc = canonical_right_handed_surface(s_arc);
        let old_ori = old_f.as_shape().orientation();
        let nf = bb.make_face(Some(s_arc.clone()), TOL);

        let mut edge_repls: Vec<(Edge, Edge, bool)> = Vec::new();
        for k in 0..m {
            let belongs = if is_f1 {
                true
            } else {
                chain[k].f2.as_shape().is_same(old_f.as_shape())
            };
            if !belongs {
                continue;
            }
            let new_e = if is_f1 { &e_p1[k] } else { &e_p2[k] };
            let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(&chain[k].edge, old_f);
            let u_ref = pc_opt
                .and_then(|pc| pc.d0(0.5 * (fp + lp)).ok())
                .map(|uv| uv.x());
            attach_accurate_pcurve_on_face(&bb, new_e, &nf, s_arc.as_ref(), u_ref)?;
            edge_repls.push((chain[k].edge.clone(), new_e.clone(), chain[k].reversed));
        }

        let target_verts = if is_f1 { &vp1s } else { &vp2s };
        let mut pcurve_attached_local: HashMap<usize, bool> = HashMap::new();

        enum WireItem {
            Edge(Edge),
            PoleDegen { pole_v: Vertex, v_pole: f64 },
        }

        let mut it_w = TIterator::new(old_f.as_shape(), false, false);
        while it_w.more() {
            let w_child = it_w.value();
            let w_ori = w_child.orientation();
            let nw = bb.make_wire();
            let mut items: Vec<WireItem> = Vec::new();
            let mut it_e = TIterator::new(w_child, false, false);
            while it_e.more() {
                if let Ok(oe) = to_edge(it_e.value()) {
                    if let Some((_, ne, seg_rev)) = edge_repls
                        .iter()
                        .find(|(k, _, _)| k.as_shape().is_same(oe.as_shape()))
                    {
                        let want_rev =
                            (oe.as_shape().orientation() == Orientation::Reversed) ^ *seg_rev;
                        items.push(WireItem::Edge(ne.oriented(if want_rev {
                            Orientation::Reversed
                        } else {
                            Orientation::Forward
                        })));
                    } else if is_f1 && brep_tool::degenerated(&oe) {
                        let (ov0, _) = top_exp::vertices(&oe, false);
                        let p_pole = brep_tool::pnt(&ov0);
                        if let Some(vp_hit) = target_verts
                            .iter()
                            .find(|v| brep_tool::pnt(v).distance(&p_pole) < 1e-4)
                        {
                            let (pc_opt, fp, _, _) = brep_tool::curve_on_surface(&oe, old_f);
                            let v_pole = pc_opt
                                .and_then(|pc| pc.d0(fp).ok())
                                .map(|uv| uv.y())
                                .unwrap_or(if p_pole.z() >= sph_orig.z() {
                                    std::f64::consts::FRAC_PI_2
                                } else {
                                    -std::f64::consts::FRAC_PI_2
                                });
                            items.push(WireItem::PoleDegen {
                                pole_v: vp_hit.clone(),
                                v_pole,
                            });
                        } else {
                            copy_edge_pcurves(&bb, &oe, old_f, &nf)?;
                            items.push(WireItem::Edge(oe));
                        }
                    } else {
                        let (ov0, ov1) = top_exp::vertices(&oe, false);
                        let p_ov0 = brep_tool::pnt(&ov0);
                        let p_ov1 = brep_tool::pnt(&ov1);
                        let rep0 = old_junctions
                            .iter()
                            .enumerate()
                            .find(|(_, p)| p.distance(&p_ov0) < 1e-3)
                            .map(|(k, _)| target_verts[k].clone());
                        let rep1 = old_junctions
                            .iter()
                            .enumerate()
                            .find(|(_, p)| p.distance(&p_ov1) < 1e-3)
                            .map(|(k, _)| target_verts[k].clone());
                        if rep0.is_some() || rep1.is_some() {
                            let nv0 = rep0.unwrap_or(ov0);
                            let nv1 = rep1.unwrap_or(ov1);
                            // When a blend rail vertex reaches a sphere pole (e.g. off-axis
                            // cylinder whose offset reaches the sphere axis), the short seam
                            // segment from the pole collapses to zero length — omit it cleanly!
                            if brep_tool::pnt(&nv0).distance(&brep_tool::pnt(&nv1)) < 1e-4 {
                                it_e.next();
                                continue;
                            }
                            let key = oe.as_shape().tshape_addr();
                            let (te, ot0, ot1, nt0, nt1) =
                                if let Some(cached) = shared_edge_cache.get(&key) {
                                    cached.clone()
                                } else {
                                    let built = retrim_edge_3d(&oe, &nv0, &nv1)?;
                                    shared_edge_cache.insert(key, built.clone());
                                    built
                                };
                            if let std::collections::hash_map::Entry::Vacant(ent) =
                                pcurve_attached_local.entry(key)
                            {
                                attach_retrimmed_pcurves(
                                    &oe,
                                    &te,
                                    ot0,
                                    ot1,
                                    nt0,
                                    nt1,
                                    old_f,
                                    &nf,
                                    s_arc.as_ref(),
                                )?;
                                ent.insert(true);
                            }
                            items.push(WireItem::Edge(te.oriented(oe.as_shape().orientation())));
                        } else {
                            copy_edge_pcurves(&bb, &oe, old_f, &nf)?;
                            items.push(WireItem::Edge(oe));
                        }
                    }
                }
                it_e.next();
            }

            let n_items = items.len();
            let edge_uv_end = |e: &Edge, at_end: bool| -> Option<Pnt2d> {
                let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(e, &nf);
                let pc = pc_opt?;
                let rev = e.as_shape().orientation() == Orientation::Reversed;
                let t = if at_end != rev { lp } else { fp };
                pc.d0(t).ok()
            };
            for idx in 0..n_items {
                match &items[idx] {
                    WireItem::Edge(e) => {
                        bb.add(&nw, e)?;
                    }
                    WireItem::PoleDegen { pole_v, v_pole } => {
                        let e_before = match &items[(idx + n_items - 1) % n_items] {
                            WireItem::Edge(pe) => Some(pe),
                            _ => None,
                        };
                        let e_after = match &items[(idx + 1) % n_items] {
                            WireItem::Edge(ne) => Some(ne),
                            _ => None,
                        };
                        let p_pole = brep_tool::pnt(pole_v);
                        let mut ua_opt: Option<f64> = None;
                        let mut ub_opt: Option<f64> = None;
                        for cand in [e_before, e_after].into_iter().flatten() {
                            let (vf, vl) = top_exp::vertices(cand, true);
                            if brep_tool::pnt(&vl).distance(&p_pole) < 1e-4 && ua_opt.is_none() {
                                ua_opt = edge_uv_end(cand, true).map(|uv| uv.x());
                            }
                            if brep_tool::pnt(&vf).distance(&p_pole) < 1e-4 && ub_opt.is_none() {
                                ub_opt = edge_uv_end(cand, false).map(|uv| uv.x());
                            }
                        }
                        let (ua, ub) = (ua_opt.unwrap_or(2.0 * PI), ub_opt.unwrap_or(0.0));
                        let span_u = (ub - ua).abs();
                        if span_u > 1e-8 {
                            let de = bb.make_edge(None, TOL);
                            bb.degenerated(&de, true)?;
                            bb.add(&de, &pole_v.oriented(Orientation::Forward))?;
                            bb.add(&de, &pole_v.oriented(Orientation::Reversed))?;
                            let pc2d = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                                vec![Pnt2d::new(ua, *v_pole), Pnt2d::new(ub, *v_pole)],
                                vec![0.0, span_u],
                                vec![2, 2],
                                1,
                                false,
                            )?));
                            bb.update_edge_pcurve_face(&de, Some(pc2d), &nf, TOL)?;
                            bb.range_face(&de, &nf, 0.0, span_u)?;
                            bb.same_parameter(&de, true)?;
                            bb.same_range(&de, true)?;
                            bb.add(&nw, &de)?;
                        }
                    }
                }
            }
            nw.set_closed(true);
            bb.add(&nf, &nw.oriented(w_ori))?;
            it_w.next();
        }
        Ok(nf.oriented(old_ori))
    };

    let f1_new = rebuild_side_face(&f1_old, true)?;
    let mut f2_repls: Vec<(Face, Face)> = Vec::with_capacity(unique_f2_olds.len());
    for f2o in &unique_f2_olds {
        let f2n = rebuild_side_face(f2o, false)?;
        f2_repls.push((f2o.clone(), f2n));
    }

    // Orient all blend faces oppositely to f1_new along e_p1[0].
    let mut eff_p1_on_f1 = Orientation::Forward;
    let mut ex_p1 = Explorer::find(f1_new.as_shape(), ShapeEnum::Edge);
    while ex_p1.more() {
        if ex_p1.current().is_same(e_p1[0].as_shape()) {
            eff_p1_on_f1 = ex_p1.current().orientation();
            break;
        }
        ex_p1.next();
    }
    let blend_ori = if eff_p1_on_f1 == Orientation::Forward {
        Orientation::Forward
    } else {
        Orientation::Reversed
    };
    let f_blends: Vec<Face> = f_blends_raw
        .into_iter()
        .map(|fb| fb.oriented(blend_ori))
        .collect();

    let mut out_faces: Vec<Face> = Vec::with_capacity(solid_faces.len() + m);
    let mut mod_pairs: Vec<(Shape, Shape)> = Vec::new();
    for sf in &solid_faces {
        if sf.as_shape().is_same(f1_old.as_shape()) {
            out_faces.push(f1_new.clone());
            mod_pairs.push((f1_old.as_shape().clone(), f1_new.as_shape().clone()));
        } else if let Some((f2o, f2n)) = f2_repls
            .iter()
            .find(|(o, _)| o.as_shape().is_same(sf.as_shape()))
        {
            out_faces.push(f2n.clone());
            mod_pairs.push((f2o.as_shape().clone(), f2n.as_shape().clone()));
        } else {
            out_faces.push(sf.clone());
        }
    }
    for fb in &f_blends {
        out_faces.push(fb.clone());
    }

    let (solid, flipped) = assemble_positive_solid(&out_faces)?;
    let blend_shapes: Vec<Shape> = f_blends
        .into_iter()
        .map(|fb| {
            if flipped {
                fb.as_shape().reversed()
            } else {
                fb.as_shape().clone()
            }
        })
        .collect();
    Ok(Some((solid, blend_shapes, mod_pairs)))
}

/// Build an exact rational `(deg_u, 2)` `BSplineSurface` from `(P2, M, P1, w)` circular-arc triples.
/// Works smoothly all the way to pinched/degenerate tips (`P2 == M == P1`, `w == 1.0`)!
pub(crate) fn build_exact_arc_triples_surface(triples: &[(Pnt, Pnt, Pnt, f64)]) -> Result<BSplineSurface> {
    let m = triples.len();
    if m < 2 {
        return Err(Error::Construction("too few arc triples for blend surface"));
    }
    if m == 2 {
        let poles = vec![
            triples[0].0, triples[0].1, triples[0].2,
            triples[1].0, triples[1].1, triples[1].2,
        ];
        let weights = vec![
            1.0, triples[0].3, 1.0,
            1.0, triples[1].3, 1.0,
        ];
        return Ok(BSplineSurface::new_rational(
            &poles,
            &weights,
            3,
            &[0.0, 1.0],
            &[0.0, 1.0],
            &[2, 2],
            &[3, 3],
            1,
            2,
            false,
            false,
        )?);
    }
    let n_spans = m - 1;
    let p2s: Vec<Pnt> = triples.iter().map(|t| t.0).collect();
    let p1s: Vec<Pnt> = triples.iter().map(|t| t.2).collect();
    let hmx: Vec<f64> = triples.iter().map(|t| t.3 * t.1.x()).collect();
    let hmy: Vec<f64> = triples.iter().map(|t| t.3 * t.1.y()).collect();
    let hmz: Vec<f64> = triples.iter().map(|t| t.3 * t.1.z()).collect();
    let hmw: Vec<f64> = triples.iter().map(|t| t.3).collect();

    let interp_3d = |pts: &[Pnt]| -> Vec<Pnt> {
        let rx: Vec<f64> = pts.iter().map(|p| p.x()).collect();
        let ry: Vec<f64> = pts.iter().map(|p| p.y()).collect();
        let rz: Vec<f64> = pts.iter().map(|p| p.z()).collect();
        let px = solve_clamped_cubic_bspline_1d(&rx);
        let py = solve_clamped_cubic_bspline_1d(&ry);
        let pz = solve_clamped_cubic_bspline_1d(&rz);
        px.into_iter()
            .zip(py)
            .zip(pz)
            .map(|((x, y), z)| Pnt::new(x, y, z))
            .collect()
    };

    let c0 = interp_3d(&p2s);
    let c2 = interp_3d(&p1s);
    let pmx = solve_clamped_cubic_bspline_1d(&hmx);
    let pmy = solve_clamped_cubic_bspline_1d(&hmy);
    let pmz = solve_clamped_cubic_bspline_1d(&hmz);
    let pmw = solve_clamped_cubic_bspline_1d(&hmw);
    if pmw.iter().any(|&w| w <= 1e-4) {
        return Err(Error::Construction("non-positive rational weight in exact arc surface"));
    }
    let n_u = c0.len();
    let mut poles = Vec::with_capacity(n_u * 3);
    let mut weights = Vec::with_capacity(n_u * 3);
    for i in 0..n_u {
        poles.push(c0[i]);
        weights.push(1.0);
        poles.push(Pnt::new(pmx[i] / pmw[i], pmy[i] / pmw[i], pmz[i] / pmw[i]));
        weights.push(pmw[i]);
        poles.push(c2[i]);
        weights.push(1.0);
    }
    let u_knots: Vec<f64> = (0..=n_spans).map(|i| i as f64).collect();
    let mut u_mults = vec![1i32; n_spans + 1];
    u_mults[0] = 4;
    u_mults[n_spans] = 4;
    Ok(BSplineSurface::new_rational(
        &poles,
        &weights,
        3,
        &u_knots,
        &[0.0, 1.0],
        &u_mults,
        &[3, 3],
        3,
        2,
        false,
        false,
    )?)
}

/// Direct topological B-Rep reconstruction for a concave `Planar`–`Planar` inside crease whose
/// endpoints run tangentially onto two tangent cylindrical rounds that pinch smoothly to zero at
/// top and bottom cap planes (e.g. `fillet/drafted-cross-inside-corners-run-into-its-rounds`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn apply_concave_crease_into_rounds_direct(
    current: &Shape,
    p0: &Pnt,
    p1: &Pnt,
    n1_in: &Vec3,
    n2_in: &Vec3,
    r: f64,
) -> Result<Option<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)>> {
    if !r.is_finite() || r <= 1e-9 {
        return Ok(None);
    }
    let solid_faces = collect_solid_faces_with_ori(current);
    let find_oriented_face = |sh: &Shape| -> Option<Face> {
        solid_faces.iter().find(|f| f.as_shape().is_same(sh)).cloned()
    };

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(current, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    // 1. Find the straight crease edge `e_mid` matching (p0, p1) on `current`.
    let mut em = IndexedMapOfShape::new();
    top_exp::map_shapes(current, ShapeEnum::Edge, &mut em);
    let mut e_mid_opt: Option<(Edge, bool)> = None;
    for i in 1..=em.extent() {
        let Ok(e) = to_edge(em.find_key(i)) else { continue };
        if brep_tool::degenerated(&e) {
            continue;
        }
        let (v0, v1) = top_exp::vertices(&e, false);
        let q0 = brep_tool::pnt(&v0);
        let q1 = brep_tool::pnt(&v1);
        if q0.distance(p0) < 1e-3 && q1.distance(p1) < 1e-3 {
            e_mid_opt = Some((e, false));
            break;
        }
        if q0.distance(p1) < 1e-3 && q1.distance(p0) < 1e-3 {
            e_mid_opt = Some((e, true));
            break;
        }
    }
    let Some((e_mid, _e_mid_rev)) = e_mid_opt else {
        return Ok(None);
    };

    let idx_mid = ef.find_index(e_mid.as_shape());
    if idx_mid == 0 {
        return Ok(None);
    }
    let adj_mid = ef.find_from_index(idx_mid);
    if adj_mid.len() != 2 {
        return Ok(None);
    }
    let Some(fa) = find_oriented_face(&adj_mid[0]) else { return Ok(None) };
    let Some(fb) = find_oriented_face(&adj_mid[1]) else { return Ok(None) };

    let plane_out_normal = |f: &Face| -> Option<Vec3> {
        let (Some(s), _) = brep_tool::surface(f) else { return None };
        let Surface::Plane(pln) = s.as_ref() else { return None };
        let n = Vec3::from_dir(pln.axis().direction());
        Some(if f.as_shape().orientation() == Orientation::Reversed {
            n.reversed()
        } else {
            n
        })
    };
    let (Some(na), Some(nb)) = (plane_out_normal(&fa), plane_out_normal(&fb)) else {
        return Ok(None);
    };
    let (f_w1, f_w2, n1, n2) = if na.dot(n1_in).abs() + nb.dot(n2_in).abs()
        >= na.dot(n2_in).abs() + nb.dot(n1_in).abs()
    {
        let n1 = if na.dot(n1_in) >= 0.0 { na } else { na.reversed() };
        let n2 = if nb.dot(n2_in) >= 0.0 { nb } else { nb.reversed() };
        (fa, fb, n1, n2)
    } else {
        let n1 = if nb.dot(n1_in) >= 0.0 { nb } else { nb.reversed() };
        let n2 = if na.dot(n2_in) >= 0.0 { na } else { na.reversed() };
        (fb, fa, n1, n2)
    };

    // Helper: detect tangent cylinder-cylinder continuation at one endpoint `p_corner` of `e_mid`.
    struct RoundEnd {
        p_corner_1: Pnt,
        p_corner_2: Pnt,
        e_wc_1: Option<Edge>, // tiny W1 ∩ C2 edge when alpha2 > alpha1
        e_wc_2: Option<Edge>, // tiny W2 ∩ C1 edge when alpha1 > alpha2
        e_seam_1: Edge,
        v_seam_1_far: Vertex,
        e_seam_1_c_is_v0: bool,
        e_seam_2: Edge,
        v_seam_2_far: Vertex,
        e_seam_2_c_is_v0: bool,
        f_c1: Face,
        f_c2: Face,
        crease_edges: Vec<Edge>,
        v_tip: Vertex,
        /// Zone 1 (Cylinder-Cylinder): ordered from tip (i=0) to alpha_hi (i=last).
        triples_cyl: Vec<(Pnt, Pnt, Pnt, f64)>,
        /// Optional Zone 2 (Wall-Cylinder transition when `|alpha1 - alpha2| > 1e-4`):
        /// `(wall1_first, triples_trans)` ordered from alpha_hi (i=0) to alpha_lo (i=last).
        trans: Option<(bool, Vec<(Pnt, Pnt, Pnt, f64)>)>,
    }

    let find_adj_edge_skip = |f: &Face, corner: &Pnt, skip_a: &Edge, skip_b: Option<&Edge>| -> Option<(Edge, Vertex, bool)> {
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            if let Ok(e) = to_edge(ex.current()) {
                if !e.as_shape().is_same(skip_a.as_shape())
                    && !skip_b.is_some_and(|sb| e.as_shape().is_same(sb.as_shape()))
                    && !brep_tool::degenerated(&e)
                {
                    let (v0, v1) = top_exp::vertices(&e, false);
                    let q0 = brep_tool::pnt(&v0);
                    let q1 = brep_tool::pnt(&v1);
                    if q0.distance(corner) < 1e-3 {
                        return Some((e, v1, true));
                    }
                    if q1.distance(corner) < 1e-3 {
                        return Some((e, v0, false));
                    }
                }
            }
            ex.next();
        }
        None
    };

    let other_face = |e: &Edge, skip: &Face| -> Option<Face> {
        let idx = ef.find_index(e.as_shape());
        if idx == 0 {
            return None;
        }
        for sh in ef.find_from_index(idx) {
            if !sh.is_same(skip.as_shape()) {
                return find_oriented_face(sh);
            }
        }
        None
    };

    let analyze_end = |p_corner: &Pnt| -> Result<Option<RoundEnd>> {
        let Some((mut e_seam_1, mut v_seam_1_far, mut e_seam_1_c_is_v0)) =
            find_adj_edge_skip(&f_w1, p_corner, &e_mid, None)
        else {
            return Ok(None);
        };
        let Some((mut e_seam_2, mut v_seam_2_far, mut e_seam_2_c_is_v0)) =
            find_adj_edge_skip(&f_w2, p_corner, &e_mid, None)
        else {
            return Ok(None);
        };
        let Some(mut f_c1) = other_face(&e_seam_1, &f_w1) else { return Ok(None) };
        let Some(mut f_c2) = other_face(&e_seam_2, &f_w2) else { return Ok(None) };

        // On tilted cap planes (e.g. 5° rising floor), one wall meets its cylinder before the
        // other wall does, creating a tiny curved transition crease `W1 ∩ C2` (so `f_c1 == f_c2`)!
        let mut p_corner_1 = *p_corner;
        let mut p_corner_2 = *p_corner;
        let mut e_wc_1: Option<Edge> = None;
        let mut e_wc_2: Option<Edge> = None;
        let mut p_cyl_junc = *p_corner;

        if f_c1.as_shape().is_same(f_c2.as_shape()) {
            // Check which of `e_seam_1`, `e_seam_2` is the straight cylinder seam vs the curved W∩C edge!
            let is_line_1 = BRepAdaptorCurve::new(&e_seam_1)
                .is_ok_and(|b| b.get_type() == CurveType::Line);
            let is_line_2 = BRepAdaptorCurve::new(&e_seam_2)
                .is_ok_and(|b| b.get_type() == CurveType::Line);
            if !is_line_1 && is_line_2 {
                // `e_seam_1` is the curved `W1 ∩ C2` edge; step past it on `f_w1` to find true `e_seam_1` & `f_c1`!
                let wc = e_seam_1.clone();
                let next_pt = brep_tool::pnt(&v_seam_1_far);
                let Some((es1, vs1, c1v0)) =
                    find_adj_edge_skip(&f_w1, &next_pt, &e_mid, Some(&wc))
                else {
                    return Ok(None);
                };
                let Some(fc1_real) = other_face(&es1, &f_w1) else { return Ok(None) };
                e_wc_1 = Some(wc);
                p_corner_1 = next_pt;
                p_cyl_junc = next_pt;
                e_seam_1 = es1;
                v_seam_1_far = vs1;
                e_seam_1_c_is_v0 = c1v0;
                f_c1 = fc1_real;
            } else if is_line_1 && !is_line_2 {
                let wc = e_seam_2.clone();
                let next_pt = brep_tool::pnt(&v_seam_2_far);
                let Some((es2, vs2, c2v0)) =
                    find_adj_edge_skip(&f_w2, &next_pt, &e_mid, Some(&wc))
                else {
                    return Ok(None);
                };
                let Some(fc2_real) = other_face(&es2, &f_w2) else { return Ok(None) };
                e_wc_2 = Some(wc);
                p_corner_2 = next_pt;
                p_cyl_junc = next_pt;
                e_seam_2 = es2;
                v_seam_2_far = vs2;
                e_seam_2_c_is_v0 = c2v0;
                f_c2 = fc2_real;
            } else {
                return Ok(None);
            }
        }

        let (Some(s_c1), _) = brep_tool::surface(&f_c1) else { return Ok(None) };
        let (Some(s_c2), _) = brep_tool::surface(&f_c2) else { return Ok(None) };
        let (Surface::Cylinder(cyl1), Surface::Cylinder(cyl2)) = (s_c1.as_ref(), s_c2.as_ref())
        else {
            return Ok(None);
        };
        let r1 = cyl1.radius();
        let r2 = cyl2.radius();
        let p_far_1 = brep_tool::pnt(&v_seam_1_far);
        let p_far_2 = brep_tool::pnt(&v_seam_2_far);
        let d1 = Vec3::from_points(&p_corner_1, &p_far_1).normalized()?;
        let d2 = Vec3::from_points(&p_corner_2, &p_far_2).normalized()?;
        let ax1 = Vec3::from_dir(cyl1.position().direction());
        let ax2 = Vec3::from_dir(cyl2.position().direction());
        if ax1.dot(&d1).abs() < 1.0 - 1e-4 || ax2.dot(&d2).abs() < 1.0 - 1e-4 {
            return Ok(None);
        }
        let o1 = *cyl1.position().location();
        let o2 = *cyl2.position().location();
        let proj_on_line = |o: Pnt, d: Vec3, q: Pnt| -> Pnt {
            let v = Vec3::from_points(&o, &q);
            o.translated(&d.scaled(v.dot(&d)))
        };
        let a1_c = proj_on_line(o1, d1, p_corner_1);
        let a2_c = proj_on_line(o2, d2, p_corner_2);
        let n_c1_at_corner = Vec3::from_points(&a1_c, &p_corner_1).normalized()?;
        let n_c2_at_corner = Vec3::from_points(&a2_c, &p_corner_2).normalized()?;
        if n_c1_at_corner.dot(&n1) < 1.0 - 1e-3 || n_c2_at_corner.dot(&n2) < 1.0 - 1e-3 {
            return Ok(None);
        }

        // Collect all crease edges shared between f_c1 and f_c2 starting from `p_cyl_junc`!
        let mut shared_edges: Vec<Edge> = Vec::new();
        let mut ex_c1 = Explorer::find(f_c1.as_shape(), ShapeEnum::Edge);
        while ex_c1.more() {
            if let Ok(e) = to_edge(ex_c1.current()) {
                if !brep_tool::degenerated(&e) {
                    let idx = ef.find_index(e.as_shape());
                    if idx > 0 {
                        let adj = ef.find_from_index(idx);
                        if adj.iter().any(|s| s.is_same(f_c2.as_shape()))
                            && !shared_edges.iter().any(|x| x.as_shape().is_same(e.as_shape()))
                        {
                            shared_edges.push(e);
                        }
                    }
                }
            }
            ex_c1.next();
        }
        if shared_edges.is_empty() {
            return Ok(None);
        }
        // Walk from p_cyl_junc to v_tip along shared_edges.
        let mut crease_edges = Vec::new();
        let mut used = vec![false; shared_edges.len()];
        let mut cur_pt = p_cyl_junc;
        let mut v_tip_opt: Option<Vertex> = None;
        loop {
            let mut stepped = false;
            for (k, e) in shared_edges.iter().enumerate() {
                if used[k] {
                    continue;
                }
                let (v0, v1) = top_exp::vertices(e, false);
                let q0 = brep_tool::pnt(&v0);
                let q1 = brep_tool::pnt(&v1);
                if q0.distance(&cur_pt) < 1e-3 {
                    used[k] = true;
                    crease_edges.push(e.clone());
                    cur_pt = q1;
                    v_tip_opt = Some(v1);
                    stepped = true;
                    break;
                } else if q1.distance(&cur_pt) < 1e-3 {
                    used[k] = true;
                    crease_edges.push(e.clone());
                    cur_pt = q0;
                    v_tip_opt = Some(v0);
                    stepped = true;
                    break;
                }
            }
            if !stepped {
                break;
            }
        }
        let Some(v_tip) = v_tip_opt else { return Ok(None) };
        let p_tip = brep_tool::pnt(&v_tip);

        // Build horizontal plane normal z_dir pointing toward p_tip!
        let mut z_dir = d2.crossed(&d1).normalized()?;
        if Vec3::from_points(p_corner, &p_tip).dot(&z_dir) < 0.0 {
            z_dir = z_dir.reversed();
        }
        // Verify both cylinder axes lie in the same plane perpendicular to z_dir and find intersection O_ax.
        let z_o1 = Vec3::from_points(&o1, &o2).dot(&z_dir);
        if z_o1.abs() > 1e-3 || (r1 - r2).abs() > 1e-4 {
            return Ok(None);
        }
        // Solve O1 + t1*d1 = O2 + t2*d2 in the plane perpendicular to z_dir.
        let o2_proj = o2.translated(&z_dir.scaled(-z_o1));
        let rhs = Vec3::from_points(&o1, &o2_proj);
        let d1d2 = d1.dot(&d2);
        let denom = 1.0 - d1d2 * d1d2;
        if denom.abs() < 1e-6 {
            return Ok(None);
        }
        let t1 = (rhs.dot(&d1) - d1d2 * rhs.dot(&d2)) / denom;
        let o_ax = o1.translated(&d1.scaled(t1));

        // Verify v_tip is the exact pinch point O_ax + R1 * z_dir!
        if p_tip.distance(&o_ax.translated(&z_dir.scaled(r1))) > 1e-2 {
            return Ok(None);
        }

        // Horizontal outward normals h1, h2 of axes 1 and 2 (pointing into concave corner).
        let h1 = n1.subtracted(&z_dir.scaled(n1.dot(&z_dir))).normalized()?;
        let h2 = n2.subtracted(&z_dir.scaled(n2.dot(&z_dir))).normalized()?;
        let sin_alpha1 = n1.dot(&z_dir).clamp(-0.99, 0.99);
        let sin_alpha2 = n2.dot(&z_dir).clamp(-0.99, 0.99);
        let alpha1 = sin_alpha1.asin();
        let alpha2 = sin_alpha2.asin();
        let alpha_hi = alpha1.max(alpha2);
        let alpha_lo = alpha1.min(alpha2);

        let h12 = h1.dot(&h2);
        let h_denom = 1.0 - h12 * h12;
        if h_denom.abs() < 1e-6 {
            return Ok(None);
        }

        let r_sum = r1 + r;
        let mk_triple = |center: Pnt, p1_pt: Pnt, p2_pt: Pnt| -> (Pnt, Pnt, Pnt, f64) {
            let u1 = Vec3::from_points(&center, &p1_pt).scaled(1.0 / r);
            let u2 = Vec3::from_points(&center, &p2_pt).scaled(1.0 / r);
            let sum_u = u1.added(&u2);
            let sum_sq = sum_u.square_magnitude();
            let w = (0.5 * sum_sq.sqrt()).clamp(0.05, 1.0);
            let m_pt = center.translated(&sum_u.scaled(2.0 * r / sum_sq));
            (p2_pt, m_pt, p1_pt, w)
        };

        // Zone 1 (Cylinder-Cylinder): phi from PI/2 (tip, i=0) down to alpha_hi (i=n_spans).
        let n_spans = 32usize;
        let mut triples_cyl = Vec::with_capacity(n_spans + 1);
        for i in 0..=n_spans {
            let lam = i as f64 / n_spans as f64;
            let phi = 0.5 * PI + lam * (alpha_hi - 0.5 * PI);
            let (sp, cp) = phi.sin_cos();
            let z_c = r_sum * sp;
            let s_h = r_sum * cp;
            let coeff = s_h * (1.0 - h12) / h_denom;
            let v_xy = h1.scaled(coeff).added(&h2.scaled(coeff));
            let center = o_ax.translated(&v_xy).translated(&z_dir.scaled(z_c));
            let a1 = o_ax.translated(&d1.scaled(v_xy.dot(&d1)));
            let a2 = o_ax.translated(&d2.scaled(v_xy.dot(&d2)));
            let p1_pt = a1.translated(&Vec3::from_points(&a1, &center).scaled(r1 / r_sum));
            let p2_pt = a2.translated(&Vec3::from_points(&a2, &center).scaled(r2 / r_sum));
            triples_cyl.push(mk_triple(center, p1_pt, p2_pt));
        }
        triples_cyl[0] = (p_tip, p_tip, p_tip, 1.0);

        // Zone 2 (Wall-Cylinder transition) when tilted cap causes `alpha1 != alpha2`:
        let trans = if (alpha1 - alpha2).abs() > 1e-4 {
            let wall1_first = alpha1 > alpha2;
            let n_tr = 16usize;
            let mut tr = Vec::with_capacity(n_tr + 1);
            let (sa_hi, ca_hi) = alpha_hi.sin_cos();
            for i in 0..=n_tr {
                let lam = i as f64 / n_tr as f64;
                let phi = alpha_hi + lam * (alpha_lo - alpha_hi);
                let (sp, cp) = phi.sin_cos();
                let z_c = r_sum * sp;
                let s_cyl = r_sum * cp;
                let s_wall = (r_sum - z_c * sa_hi) / ca_hi;
                let (s1, s2) = if wall1_first { (s_wall, s_cyl) } else { (s_cyl, s_wall) };
                let c1 = (s1 - h12 * s2) / h_denom;
                let c2 = (s2 - h12 * s1) / h_denom;
                let v_xy = h1.scaled(c1).added(&h2.scaled(c2));
                let center = o_ax.translated(&v_xy).translated(&z_dir.scaled(z_c));
                let (p1_pt, p2_pt) = if wall1_first {
                    let p1_pt = center.translated(&n1.scaled(-r));
                    let a2 = o_ax.translated(&d2.scaled(v_xy.dot(&d2)));
                    let p2_pt = a2.translated(&Vec3::from_points(&a2, &center).scaled(r2 / r_sum));
                    (p1_pt, p2_pt)
                } else {
                    let a1 = o_ax.translated(&d1.scaled(v_xy.dot(&d1)));
                    let p1_pt = a1.translated(&Vec3::from_points(&a1, &center).scaled(r1 / r_sum));
                    let p2_pt = center.translated(&n2.scaled(-r));
                    (p1_pt, p2_pt)
                };
                tr.push(mk_triple(center, p1_pt, p2_pt));
            }
            // Pin Zone 2 start exactly to Zone 1 end!
            tr[0] = *triples_cyl.last().unwrap();
            Some((wall1_first, tr))
        } else {
            None
        };

        Ok(Some(RoundEnd {
            p_corner_1,
            p_corner_2,
            e_wc_1,
            e_wc_2,
            e_seam_1,
            v_seam_1_far,
            e_seam_1_c_is_v0,
            e_seam_2,
            v_seam_2_far,
            e_seam_2_c_is_v0,
            f_c1,
            f_c2,
            crease_edges,
            v_tip,
            triples_cyl,
            trans,
        }))
    };

    let (Some(end_a), Some(end_b)) = (analyze_end(p0)?, analyze_end(p1)?) else {
        return Ok(None);
    };
    if end_a.f_c1.as_shape().is_same(end_b.f_c1.as_shape())
        || end_a.f_c2.as_shape().is_same(end_b.f_c2.as_shape())
    {
        return Ok(None);
    }

    // 2. Build all blend surfaces (3 when alpha1==alpha2 at both ends, up to 5 with Zone 2 transitions!):
    //    Ordered from end_a.v_tip -> end_b.v_tip!
    let bb = BRepBuilder;
    let make_degen = |v: &Vertex, v_lo: f64, v_hi: f64| -> Result<Edge> {
        let e = bb.make_edge(None, TOL);
        bb.add(e.as_shape(), v.oriented(Orientation::Forward).as_shape())?;
        bb.add(e.as_shape(), v.oriented(Orientation::Reversed).as_shape())?;
        bb.degenerated(&e, true)?;
        bb.range(&e, v_lo, v_hi, false)?;
        Ok(e)
    };

    let surf_a = build_exact_arc_triples_surface(&end_a.triples_cyl)?;
    let (ua0, ua1, va0, va1) = surf_a.bounds();
    let e_deg_a = make_degen(&end_a.v_tip, va0, va1)?;

    let a_cyl_end = *end_a.triples_cyl.last().unwrap();
    let v2_a_cyl = bb.make_vertex(&a_cyl_end.0, TOL);
    let v1_a_cyl = bb.make_vertex(&a_cyl_end.2, TOL);
    let e_arc_a_cyl = make_curve_edge(Arc::new(surf_a.u_iso(ua1)?), &v2_a_cyl, &v1_a_cyl, va0, va1)?;
    let e_p2_a_cyl = make_curve_edge(Arc::new(surf_a.v_iso(va0)?), &end_a.v_tip, &v2_a_cyl, ua0, ua1)?;
    let e_p1_a_cyl = make_curve_edge(Arc::new(surf_a.v_iso(va1)?), &end_a.v_tip, &v1_a_cyl, ua0, ua1)?;

    let mut blend_faces_raw: Vec<Face> = Vec::with_capacity(5);
    blend_faces_raw.push(make_uv_quad_face(
        &bb,
        Arc::new(Surface::BSpline(surf_a)),
        &e_p2_a_cyl,
        &e_arc_a_cyl,
        &e_p1_a_cyl,
        &e_deg_a,
        ua0,
        ua1,
        va0,
        va1,
    )?);

    let mut w1_edges: Vec<Edge> = Vec::new();
    let mut w2_edges: Vec<Edge> = Vec::new();
    let mut c1_a_edges: Vec<Edge> = vec![e_p1_a_cyl];
    let mut c2_a_edges: Vec<Edge> = vec![e_p2_a_cyl];

    // Optional Zone 2 transition at end A:
    let (mid_a_triple, v2_mid_a, v1_mid_a, e_arc_mid_a, v1_seam_a, v2_seam_a) =
        if let Some((wall1_first, ref tr_a)) = end_a.trans {
            let surf_ta = build_exact_arc_triples_surface(tr_a)?;
            let (ut0, ut1, vt0, vt1) = surf_ta.bounds();
            let tr_end = *tr_a.last().unwrap();
            let v2_t = bb.make_vertex(&tr_end.0, TOL);
            let v1_t = bb.make_vertex(&tr_end.2, TOL);
            let e_arc_t = make_curve_edge(Arc::new(surf_ta.u_iso(ut1)?), &v2_t, &v1_t, vt0, vt1)?;
            let e_p2_t = make_curve_edge(Arc::new(surf_ta.v_iso(vt0)?), &v2_a_cyl, &v2_t, ut0, ut1)?;
            let e_p1_t = make_curve_edge(Arc::new(surf_ta.v_iso(vt1)?), &v1_a_cyl, &v1_t, ut0, ut1)?;
            blend_faces_raw.push(make_uv_quad_face(
                &bb,
                Arc::new(Surface::BSpline(surf_ta)),
                &e_p2_t,
                &e_arc_t,
                &e_p1_t,
                &e_arc_a_cyl,
                ut0,
                ut1,
                vt0,
                vt1,
            )?);
            if wall1_first {
                w1_edges.push(e_p1_t);
                c2_a_edges.push(e_p2_t);
                (tr_end, v2_t.clone(), v1_t, e_arc_t, v1_a_cyl.clone(), v2_t)
            } else {
                c1_a_edges.push(e_p1_t);
                w2_edges.push(e_p2_t);
                (tr_end, v2_t, v1_t.clone(), e_arc_t, v1_t, v2_a_cyl.clone())
            }
        } else {
            (a_cyl_end, v2_a_cyl.clone(), v1_a_cyl.clone(), e_arc_a_cyl, v1_a_cyl, v2_a_cyl)
        };

    // Optional Zone 2 transition at end B (built in forward order: mid_b -> b_cyl_start -> tip_b):
    let b_cyl_start = *end_b.triples_cyl.last().unwrap();
    let mut triples_b_cyl_fwd = end_b.triples_cyl.clone();
    triples_b_cyl_fwd.reverse();
    let surf_b = build_exact_arc_triples_surface(&triples_b_cyl_fwd)?;
    let (ub0, ub1, vb0, vb1) = surf_b.bounds();
    let e_deg_b = make_degen(&end_b.v_tip, vb0, vb1)?;

    let v2_b_cyl = bb.make_vertex(&b_cyl_start.0, TOL);
    let v1_b_cyl = bb.make_vertex(&b_cyl_start.2, TOL);
    let e_arc_b_cyl = make_curve_edge(Arc::new(surf_b.u_iso(ub0)?), &v2_b_cyl, &v1_b_cyl, vb0, vb1)?;
    let e_p2_b_cyl = make_curve_edge(Arc::new(surf_b.v_iso(vb0)?), &v2_b_cyl, &end_b.v_tip, ub0, ub1)?;
    let e_p1_b_cyl = make_curve_edge(Arc::new(surf_b.v_iso(vb1)?), &v1_b_cyl, &end_b.v_tip, ub0, ub1)?;

    let mut c1_b_edges: Vec<Edge> = Vec::new();
    let mut c2_b_edges: Vec<Edge> = Vec::new();
    let mut w1_tail_edge: Option<Edge> = None;
    let mut w2_tail_edge: Option<Edge> = None;

    let (mid_b_triple, v2_mid_b, v1_mid_b, e_arc_mid_b, v1_seam_b, v2_seam_b, tb_face_opt) =
        if let Some((wall1_first, ref tr_b)) = end_b.trans {
            let mut tr_b_fwd = tr_b.clone();
            tr_b_fwd.reverse(); // alpha_lo (mid_b) -> alpha_hi (b_cyl)
            let surf_tb = build_exact_arc_triples_surface(&tr_b_fwd)?;
            let (ut0, ut1, vt0, vt1) = surf_tb.bounds();
            let tr_start = tr_b_fwd[0];
            let v2_t = bb.make_vertex(&tr_start.0, TOL);
            let v1_t = bb.make_vertex(&tr_start.2, TOL);
            let e_arc_t = make_curve_edge(Arc::new(surf_tb.u_iso(ut0)?), &v2_t, &v1_t, vt0, vt1)?;
            let e_p2_t = make_curve_edge(Arc::new(surf_tb.v_iso(vt0)?), &v2_t, &v2_b_cyl, ut0, ut1)?;
            let e_p1_t = make_curve_edge(Arc::new(surf_tb.v_iso(vt1)?), &v1_t, &v1_b_cyl, ut0, ut1)?;
            let f_tb = make_uv_quad_face(
                &bb,
                Arc::new(Surface::BSpline(surf_tb)),
                &e_p2_t,
                &e_arc_b_cyl,
                &e_p1_t,
                &e_arc_t,
                ut0,
                ut1,
                vt0,
                vt1,
            )?;
            if wall1_first {
                w1_tail_edge = Some(e_p1_t);
                c2_b_edges.push(e_p2_t);
                (tr_start, v2_t.clone(), v1_t, e_arc_t, v1_b_cyl.clone(), v2_t, Some(f_tb))
            } else {
                c1_b_edges.push(e_p1_t);
                w2_tail_edge = Some(e_p2_t);
                (tr_start, v2_t, v1_t.clone(), e_arc_t, v1_t, v2_b_cyl.clone(), Some(f_tb))
            }
        } else {
            (b_cyl_start, v2_b_cyl.clone(), v1_b_cyl.clone(), e_arc_b_cyl.clone(), v1_b_cyl, v2_b_cyl, None)
        };
    c1_b_edges.push(e_p1_b_cyl);
    c2_b_edges.push(e_p2_b_cyl);

    // Middle Wall-Wall exact rational cylinder:
    let surf_mid = build_exact_arc_triples_surface(&[mid_a_triple, mid_b_triple])?;
    let (um0, um1, vm0, vm1) = surf_mid.bounds();
    let e_p2_mid = make_curve_edge(Arc::new(surf_mid.v_iso(vm0)?), &v2_mid_a, &v2_mid_b, um0, um1)?;
    let e_p1_mid = make_curve_edge(Arc::new(surf_mid.v_iso(vm1)?), &v1_mid_a, &v1_mid_b, um0, um1)?;
    w1_edges.push(e_p1_mid.clone());
    w2_edges.push(e_p2_mid);
    if let Some(e) = w1_tail_edge {
        w1_edges.push(e);
    }
    if let Some(e) = w2_tail_edge {
        w2_edges.push(e);
    }

    blend_faces_raw.push(make_uv_quad_face(
        &bb,
        Arc::new(Surface::BSpline(surf_mid)),
        &w2_edges[w2_edges.len() - if end_b.trans.as_ref().is_some_and(|(w1f, _)| !*w1f) { 2 } else { 1 }],
        &e_arc_mid_b,
        &e_p1_mid,
        &e_arc_mid_a,
        um0,
        um1,
        vm0,
        vm1,
    )?);
    if let Some(f_tb) = tb_face_opt {
        blend_faces_raw.push(f_tb);
    }
    blend_faces_raw.push(make_uv_quad_face(
        &bb,
        Arc::new(Surface::BSpline(surf_b)),
        c2_b_edges.last().unwrap(),
        &e_deg_b,
        c1_b_edges.last().unwrap(),
        &e_arc_b_cyl,
        ub0,
        ub1,
        vb0,
        vb1,
    )?);

    // Retrim the 4 seam edges shared between walls and cylinders!
    let e_seam_1a_new = retrim_general_edge(&end_a.e_seam_1, &end_a.v_seam_1_far, &v1_seam_a, end_a.e_seam_1_c_is_v0)?;
    let e_seam_2a_new = retrim_general_edge(&end_a.e_seam_2, &end_a.v_seam_2_far, &v2_seam_a, end_a.e_seam_2_c_is_v0)?;
    let e_seam_1b_new = retrim_general_edge(&end_b.e_seam_1, &end_b.v_seam_1_far, &v1_seam_b, end_b.e_seam_1_c_is_v0)?;
    let e_seam_2b_new = retrim_general_edge(&end_b.e_seam_2, &end_b.v_seam_2_far, &v2_seam_b, end_b.e_seam_2_c_is_v0)?;

    // 4. Rebuild the 2 planar walls and 4 cylindrical rounds!
    let rebuild_face_with_chain = |old_f: &Face,
                                   chain_old: &[Edge],
                                   chain_new: &[Edge],
                                   chain_new_start_old_pt: Pnt,
                                   seam_repls: &[(&Edge, &Edge)]|
     -> Result<Face> {
        let (Some(s_arc), _) = brep_tool::surface(old_f) else {
            return Err(Error::Construction("missing surface on face"));
        };
        let s_arc = canonical_right_handed_surface(s_arc);
        let old_ori = old_f.as_shape().orientation();
        let nf = bb.make_face(Some(s_arc.clone()), TOL);

        let u_ref_seam = seam_repls.first().and_then(|(old_s, _)| {
            let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(old_s, old_f);
            pc_opt?.d0(0.5 * (fp + lp)).ok().map(|uv| uv.x())
        });
        for cn in chain_new {
            attach_accurate_pcurve_on_face(&bb, cn, &nf, s_arc.as_ref(), u_ref_seam)?;
        }

        for &(old_s, new_s) in seam_repls {
            let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(old_s, old_f);
            let u_ref = pc_opt
                .and_then(|pc| pc.d0(0.5 * (fp + lp)).ok())
                .map(|uv| uv.x());
            attach_accurate_pcurve_on_face(&bb, new_s, &nf, s_arc.as_ref(), u_ref)?;
        }

        let is_in_chain = |e: &Edge| {
            chain_old
                .iter()
                .any(|c| c.as_shape().is_same(e.as_shape()))
        };

        let mut it_w = TIterator::new(old_f.as_shape(), false, false);
        while it_w.more() {
            let w_child = it_w.value();
            let w_ori = w_child.orientation();
            let mut old_edges = Vec::new();
            let mut it_e = TIterator::new(w_child, false, false);
            while it_e.more() {
                if let Ok(e) = to_edge(it_e.value()) {
                    old_edges.push(e);
                }
                it_e.next();
            }
            old_edges = in_wire_order(old_edges);

            let mut chain_new_ori = Orientation::Forward;
            for oe in &old_edges {
                if !is_in_chain(oe) {
                    continue;
                }
                let (vs_ori, ve_ori) = top_exp::vertices(oe, true);
                if brep_tool::pnt(&vs_ori).distance(&chain_new_start_old_pt) < 1e-2 {
                    chain_new_ori = Orientation::Forward;
                    break;
                }
                if brep_tool::pnt(&ve_ori).distance(&chain_new_start_old_pt) < 1e-2 {
                    chain_new_ori = Orientation::Reversed;
                    break;
                }
            }

            let nw = bb.make_wire();
            let mut emitted_chain = false;
            for oe in &old_edges {
                if is_in_chain(oe) {
                    if !emitted_chain {
                        if chain_new_ori == Orientation::Forward {
                            for cn in chain_new {
                                bb.add(&nw, &cn.oriented(Orientation::Forward))?;
                            }
                        } else {
                            for cn in chain_new.iter().rev() {
                                bb.add(&nw, &cn.oriented(Orientation::Reversed))?;
                            }
                        }
                        emitted_chain = true;
                    }
                    continue;
                }
                if let Some((_, new_s)) = seam_repls
                    .iter()
                    .find(|(k, _)| k.as_shape().is_same(oe.as_shape()))
                {
                    bb.add(&nw, &new_s.oriented(oe.as_shape().orientation()))?;
                } else {
                    copy_edge_pcurves(&bb, oe, old_f, &nf)?;
                    bb.add(&nw, oe.as_shape())?;
                }
            }
            nw.set_closed(true);
            bb.add(&nf, &nw.oriented(w_ori))?;
            it_w.next();
        }
        Ok(nf.oriented(old_ori))
    };

    let mut w1_old = vec![e_mid.clone()];
    if let Some(ref e) = end_a.e_wc_1 { w1_old.push(e.clone()); }
    if let Some(ref e) = end_b.e_wc_1 { w1_old.push(e.clone()); }
    let mut w2_old = vec![e_mid.clone()];
    if let Some(ref e) = end_a.e_wc_2 { w2_old.push(e.clone()); }
    if let Some(ref e) = end_b.e_wc_2 { w2_old.push(e.clone()); }

    let mut c1_a_old = end_a.crease_edges.clone();
    if let Some(ref e) = end_a.e_wc_2 { c1_a_old.push(e.clone()); }
    let mut c2_a_old = end_a.crease_edges.clone();
    if let Some(ref e) = end_a.e_wc_1 { c2_a_old.push(e.clone()); }
    let mut c1_b_old = end_b.crease_edges.clone();
    if let Some(ref e) = end_b.e_wc_2 { c1_b_old.push(e.clone()); }
    let mut c2_b_old = end_b.crease_edges.clone();
    if let Some(ref e) = end_b.e_wc_1 { c2_b_old.push(e.clone()); }

    let f_w1_new = rebuild_face_with_chain(
        &f_w1,
        &w1_old,
        &w1_edges,
        end_a.p_corner_1,
        &[(&end_a.e_seam_1, &e_seam_1a_new), (&end_b.e_seam_1, &e_seam_1b_new)],
    )?;
    let f_w2_new = rebuild_face_with_chain(
        &f_w2,
        &w2_old,
        &w2_edges,
        end_a.p_corner_2,
        &[(&end_a.e_seam_2, &e_seam_2a_new), (&end_b.e_seam_2, &e_seam_2b_new)],
    )?;
    let p_tip_a = brep_tool::pnt(&end_a.v_tip);
    let f_c1_a_new = rebuild_face_with_chain(
        &end_a.f_c1,
        &c1_a_old,
        &c1_a_edges,
        p_tip_a,
        &[(&end_a.e_seam_1, &e_seam_1a_new)],
    )?;
    let f_c2_a_new = rebuild_face_with_chain(
        &end_a.f_c2,
        &c2_a_old,
        &c2_a_edges,
        p_tip_a,
        &[(&end_a.e_seam_2, &e_seam_2a_new)],
    )?;
    let f_c1_b_new = rebuild_face_with_chain(
        &end_b.f_c1,
        &c1_b_old,
        &c1_b_edges,
        end_b.p_corner_1,
        &[(&end_b.e_seam_1, &e_seam_1b_new)],
    )?;
    let f_c2_b_new = rebuild_face_with_chain(
        &end_b.f_c2,
        &c2_b_old,
        &c2_b_edges,
        end_b.p_corner_2,
        &[(&end_b.e_seam_2, &e_seam_2b_new)],
    )?;

    let mut eff_p1_on_w1 = Orientation::Forward;
    let mut ex_p1 = Explorer::find(f_w1_new.as_shape(), ShapeEnum::Edge);
    while ex_p1.more() {
        if ex_p1.current().is_same(e_p1_mid.as_shape()) {
            eff_p1_on_w1 = ex_p1.current().orientation();
            break;
        }
        ex_p1.next();
    }
    let blend_ori = if eff_p1_on_w1 == Orientation::Forward {
        Orientation::Forward
    } else {
        Orientation::Reversed
    };
    let f_blends: Vec<Face> = blend_faces_raw
        .into_iter()
        .map(|fb| fb.oriented(blend_ori))
        .collect();

    let repl_faces: [(&Face, &Face); 6] = [
        (&f_w1, &f_w1_new),
        (&f_w2, &f_w2_new),
        (&end_a.f_c1, &f_c1_a_new),
        (&end_a.f_c2, &f_c2_a_new),
        (&end_b.f_c1, &f_c1_b_new),
        (&end_b.f_c2, &f_c2_b_new),
    ];
    let mut out_faces = Vec::with_capacity(solid_faces.len() + f_blends.len());
    let mut mod_pairs = Vec::with_capacity(6);
    for sf in &solid_faces {
        if let Some((of, nf)) = repl_faces
            .iter()
            .find(|(of, _)| of.as_shape().is_same(sf.as_shape()))
        {
            out_faces.push((*nf).clone());
            mod_pairs.push((of.as_shape().clone(), nf.as_shape().clone()));
        } else {
            out_faces.push(sf.clone());
        }
    }
    for fb in &f_blends {
        out_faces.push(fb.clone());
    }

    let (solid, flipped) = assemble_positive_solid(&out_faces)?;
    let blends = f_blends
        .into_iter()
        .map(|fb| {
            if flipped {
                fb.as_shape().reversed()
            } else {
                fb.as_shape().clone()
            }
        })
        .collect();
    Ok(Some((solid, blends, mod_pairs)))
}

/// Direct topological B-Rep reconstruction for a closed free-form chamfer loop
/// (e.g. `Plane`–`Extrusion` / `Plane`–`BSpline` elliptic cylinder, elliptic hole, spline boss).
pub(crate) fn apply_closed_chamfer_direct(
    current: &Shape,
    chain: &[RollingBallSegment],
    is_convex: bool,
    d1: f64,
    d2: f64,
) -> Result<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)> {
    if chain.is_empty() {
        return Err(Error::NotDone("empty closed chamfer chain"));
    }
    let k_pts = 4usize;
    let sections = sample_chamfer_sections(chain, is_convex, d1, d2, k_pts)?;
    let skin = closed_skin_of(chain, |at| sample_chamfer_sections_ext(chain, true, is_convex, d1, d2, k_pts, Some(at)), true);
    let skin = match skin {
        Err(e @ Error::RadiusTooBig(_)) => return Err(e),
        skin => skin.ok(),
    };
    apply_closed_sections_direct(current, chain, &sections, skin)
}

/// Direct topological B-Rep reconstruction for a variable-radius fillet (`r1 != r2`) around a
/// full `Plane`–`Cylinder` circular rim (smooth periodic `r(u) = (r1+r2)/2 + (r1-r2)/2 * cos(u)`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn apply_var_rad_plane_cyl_direct(
    current: &Shape,
    center: &Pnt,
    z_dir: &Dir,
    x_dir: &Dir,
    y_dir: &Dir,
    radius_cyl: f64,
    u0: f64,
    u1: f64,
    n_p_sign: f64,
    n_r_sign: f64,
    is_convex: bool,
    r1: f64,
    r2: f64,
) -> Result<Option<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)>> {
    // Locate the matching full circular edge and its Plane (f1) + Cylinder (f2) faces on `current`.
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(current, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let mut em = IndexedMapOfShape::new();
    top_exp::map_shapes(current, ShapeEnum::Edge, &mut em);

    let mut matched_edge: Option<Edge> = None;
    for i in 1..=em.extent() {
        let Ok(e) = to_edge(em.find_key(i)) else { continue };
        if brep_tool::degenerated(&e) {
            continue;
        }
        let Ok(bac) = BRepAdaptorCurve::new(&e) else { continue };
        if bac.get_type() != CurveType::Circle {
            continue;
        }
        let Ok(c) = bac.circle() else { continue };
        if c.location().distance(center) < 1e-3
            && (c.radius() - radius_cyl).abs() < 1e-3
            && c.axis().direction().dot(z_dir).abs() > 1.0 - 1e-3
        {
            matched_edge = Some(e);
            break;
        }
    }
    let Some(cur_edge) = matched_edge else {
        return Ok(None);
    };
    let eidx = ef.find_index(cur_edge.as_shape());
    if eidx == 0 {
        return Ok(None);
    }
    let adj = ef.find_from_index(eidx);
    if adj.len() != 2 || adj[0].is_same(&adj[1]) {
        return Ok(None);
    }
    let fa = to_face(&adj[0])?;
    let fb = to_face(&adj[1])?;
    let ba = BRepAdaptorSurface::new(&fa, false)?;
    let bb_s = BRepAdaptorSurface::new(&fb, false)?;
    let (f_plane, f_cyl) = if ba.get_type() == occt_geom::SurfaceType::Plane
        && bb_s.get_type() == occt_geom::SurfaceType::Cylinder
    {
        (fa, fb)
    } else if ba.get_type() == occt_geom::SurfaceType::Cylinder
        && bb_s.get_type() == occt_geom::SurfaceType::Plane
    {
        (fb, fa)
    } else {
        return Ok(None);
    };

    let sections = sample_var_rad_plane_cyl_sections(
        center, z_dir, x_dir, y_dir, radius_cyl, u0, u1, true, n_p_sign, n_r_sign, is_convex, r1,
        r2, 9,
    )?;
    let seg = RollingBallSegment {
        edge: cur_edge,
        f1: f_plane,
        f2: f_cyl,
        reversed: false,
        s1_out: 1.0,
        s2_out: 1.0,
    };
    let res = apply_closed_sections_direct(current, &[seg], &sections, None)?;
    Ok(Some(res))
}

/// Solve the strictly diagonally dominant `n × n` cyclic tridiagonal system:
///   `(1/6) x_{(i-1) mod n} + (2/3) x_i + (1/6) x_{(i+1) mod n} = rhs[i]`
/// for uniform `C^2` periodic cubic B-spline interpolation using the Sherman-Morrison formula.
fn solve_periodic_cubic_bspline_1d(rhs: &[f64]) -> Vec<f64> {
    let n = rhs.len();
    if n < 3 {
        return rhs.to_vec();
    }
    let a = 1.0 / 6.0;
    let b = 2.0 / 3.0;
    let c = 1.0 / 6.0;
    // Split A = A' + u v^T with gamma = -b so diag[0] = b - gamma = 2b, diag[n-1] = b - a*c/gamma.
    let gamma = -b;
    let mut diag = vec![b; n];
    diag[0] = b - gamma;
    diag[n - 1] = b - (a * c) / gamma;

    // Thomas algorithm for A' z = r
    let thomas = |r: &[f64]| -> Vec<f64> {
        let mut c_prime = vec![0.0; n];
        let mut d_prime = vec![0.0; n];
        c_prime[0] = c / diag[0];
        d_prime[0] = r[0] / diag[0];
        for i in 1..n {
            let denom = diag[i] - a * c_prime[i - 1];
            c_prime[i] = if i + 1 < n { c / denom } else { 0.0 };
            d_prime[i] = (r[i] - a * d_prime[i - 1]) / denom;
        }
        let mut x = vec![0.0; n];
        x[n - 1] = d_prime[n - 1];
        for i in (0..n - 1).rev() {
            x[i] = d_prime[i] - c_prime[i] * x[i + 1];
        }
        x
    };

    let y = thomas(rhs);
    let mut u = vec![0.0; n];
    u[0] = gamma;
    u[n - 1] = c;
    let z = thomas(&u);

    // v = [1, 0, ..., 0, a / gamma]^T
    let v_last = a / gamma;
    let v_dot_y = y[0] + v_last * y[n - 1];
    let v_dot_z = z[0] + v_last * z[n - 1];
    let factor = v_dot_y / (1.0 + v_dot_z);

    let mut x = vec![0.0; n];
    for i in 0..n {
        x[i] = y[i] - factor * z[i];
    }
    // In OCCT's periodic cubic B-spline convention (flat knots [-3,-2,-1,0,1,...,n+3]),
    // S(i) = (1/6)*P_i + (2/3)*P_{i+1} + (1/6)*P_{i+2}, so set P_i = x_{(i-1) mod n}.
    let mut poles = vec![0.0; n];
    for i in 0..n {
        poles[i] = x[(i + n - 1) % n];
    }
    poles
}

/// The middle pole of a section's arc and its weight.
fn arc_apex(sec: &CrossSection) -> Result<(Pnt, f64)> {
    let (p1, p2, top) = (&sec.p1, &sec.p2, &sec.arc_pts[sec.arc_pts.len() / 2]);
    let middle = Pnt::new(0.5 * (p1.x() + p2.x()), 0.5 * (p1.y() + p2.y()), 0.5 * (p1.z() + p2.z()));
    let half_chord = 0.5 * p2.distance(p1);
    let rise = Vec3::from_points(&middle, top);
    let sag = rise.magnitude();
    if sag < 1e-9 || half_chord < 1e-9 {
        return Err(Error::Construction("degenerate circular arc in periodic blend"));
    }
    // With the half angle b of the arc: sag / half chord = tan(b / 2), and the pole is half chord * tan(b)
    // from the chord.
    let t = sag / half_chord;
    let w = (1. - t * t) / (1. + t * t);
    if w <= 0.05 {
        return Err(Error::Construction("arc sweep too close to PI for single quadratic"));
    }
    Ok((middle.translated(&rise.scaled(2. / (1. - t * t))), w))
}

/// Build an exact `C^2` periodic cubic (U) × exact rational quadratic (V) `BSplineSurface`
/// from closed rolling-ball cross-sections (zero seam artifacts, exact circular arcs in V!).
///
/// If sections are straight-line chamfer sections (or arc angle is degenerate), falls back
/// to exact `C^2` periodic cubic (U) × linear (V) non-rational `BSplineSurface`.
fn build_periodic_blend_surface(sections: &[CrossSection], is_chamfer: bool) -> Result<BSplineSurface> {
    let n = sections.len();
    if n < 4 {
        return Err(Error::Construction("too few sections for periodic blend surface"));
    }

    let knots_u: Vec<f64> = (0..=n).map(|i| i as f64).collect();
    let mults_u = vec![1i32; n + 1];

    // Helper: interpolate `n` 3D points into `n` periodic cubic B-spline poles.
    let interp_3d = |pts: &[Pnt]| -> Vec<Pnt> {
        let rx: Vec<f64> = pts.iter().map(|p| p.x()).collect();
        let ry: Vec<f64> = pts.iter().map(|p| p.y()).collect();
        let rz: Vec<f64> = pts.iter().map(|p| p.z()).collect();
        let px = solve_periodic_cubic_bspline_1d(&rx);
        let py = solve_periodic_cubic_bspline_1d(&ry);
        let pz = solve_periodic_cubic_bspline_1d(&rz);
        (0..n).map(|i| Pnt::new(px[i], py[i], pz[i])).collect()
    };

    if is_chamfer {
        let p2s: Vec<Pnt> = sections.iter().map(|s| s.p2).collect();
        let p1s: Vec<Pnt> = sections.iter().map(|s| s.p1).collect();
        let c0 = interp_3d(&p2s);
        let c1 = interp_3d(&p1s);
        let mut poles = Vec::with_capacity(n * 2);
        for i in 0..n {
            poles.push(c0[i]);
            poles.push(c1[i]);
        }
        return Ok(BSplineSurface::new(
            &poles,
            2,
            &knots_u,
            &[0.0, 1.0],
            &mults_u,
            &[2, 2],
            3,
            1,
            true,
            false,
        )?);
    }

    // Exact rational quadratic arc in V: 3 columns [P2, M (weight w = cos(alpha/2)), P1].
    let mut p2s = Vec::with_capacity(n);
    let mut p1s = Vec::with_capacity(n);
    let mut hmx = Vec::with_capacity(n);
    let mut hmy = Vec::with_capacity(n);
    let mut hmz = Vec::with_capacity(n);
    let mut hmw = Vec::with_capacity(n);

    for sec in sections {
        let (m_pt, w) = arc_apex(sec)?;
        p2s.push(sec.p2);
        p1s.push(sec.p1);
        hmx.push(w * m_pt.x());
        hmy.push(w * m_pt.y());
        hmz.push(w * m_pt.z());
        hmw.push(w);
    }

    let c0 = interp_3d(&p2s);
    let c2 = interp_3d(&p1s);
    let pmx = solve_periodic_cubic_bspline_1d(&hmx);
    let pmy = solve_periodic_cubic_bspline_1d(&hmy);
    let pmz = solve_periodic_cubic_bspline_1d(&hmz);
    let pmw = solve_periodic_cubic_bspline_1d(&hmw);

    if pmw.iter().any(|&w| w <= 1e-4) {
        return Err(Error::Construction("non-positive rational weight pole"));
    }

    let mut poles = Vec::with_capacity(n * 3);
    let mut weights = Vec::with_capacity(n * 3);
    for i in 0..n {
        poles.push(c0[i]);
        weights.push(1.0);
        poles.push(Pnt::new(pmx[i] / pmw[i], pmy[i] / pmw[i], pmz[i] / pmw[i]));
        weights.push(pmw[i]);
        poles.push(c2[i]);
        weights.push(1.0);
    }

    Ok(BSplineSurface::new_rational(
        &poles,
        &weights,
        3,
        &knots_u,
        &[0.0, 1.0],
        &mults_u,
        &[3, 3],
        3,
        2,
        true,
        false,
    )?)
}

/// Solve the strictly diagonally dominant tridiagonal system for a uniform-knot clamped `C^2`
/// cubic B-spline interpolating `q[0..=n]` at integer knots `0, 1, ..., n` (`n >= 4`) with
/// explicit end derivatives `d0, dn` wrt knot parameter `u in [0, n]`.
/// Returns `n + 3` poles for `knots = 0..=n`, `mults = [4, 1, ..., 1, 4]`.
fn solve_clamped_cubic_bspline_1d_derivs(q: &[f64], d0: f64, dn: f64) -> Vec<f64> {
    let m = q.len();
    if m < 5 {
        return q.to_vec();
    }
    let n = m - 1; // n >= 4 spans, n + 3 poles P_0 ..= P_{n+2}

    let p0 = q[0];
    let p1 = q[0] + d0 / 3.0;
    let pn1 = q[n] - dn / 3.0;
    let pn2 = q[n];

    // Solve for k = n - 1 interior poles X[0..k] = [P_2, ..., P_n]:
    let k = n - 1;
    let mut sub = vec![1.0 / 6.0; k];
    let mut diag = vec![2.0 / 3.0; k];
    let mut sup = vec![1.0 / 6.0; k];
    let mut rhs = vec![0.0; k];
    sub[0] = 0.0;
    sup[k - 1] = 0.0;
    diag[0] = 7.0 / 12.0;
    diag[k - 1] = 7.0 / 12.0;
    rhs[..k].copy_from_slice(&q[1..(k + 1)]);
    rhs[0] -= 0.25 * p1;
    rhs[k - 1] -= 0.25 * pn1;

    // Thomas algorithm
    let mut cp = vec![0.0; k];
    let mut dp = vec![0.0; k];
    cp[0] = sup[0] / diag[0];
    dp[0] = rhs[0] / diag[0];
    for i in 1..k {
        let denom = diag[i] - sub[i] * cp[i - 1];
        cp[i] = if i + 1 < k { sup[i] / denom } else { 0.0 };
        dp[i] = (rhs[i] - sub[i] * dp[i - 1]) / denom;
    }
    let mut x = vec![0.0; k];
    x[k - 1] = dp[k - 1];
    for i in (0..k - 1).rev() {
        x[i] = dp[i] - cp[i] * x[i + 1];
    }

    let mut poles = Vec::with_capacity(n + 3);
    poles.push(p0);
    poles.push(p1);
    poles.extend(x);
    poles.push(pn1);
    poles.push(pn2);
    poles
}

/// Solve the strictly diagonally dominant tridiagonal system for a uniform-knot clamped `C^2`
/// cubic B-spline interpolating `q[0..=n]` at integer knots `0, 1, ..., n` (`n >= 4`) with
/// 4th-order one-sided end derivatives. Returns `n + 3` poles for `knots = 0..=n`, `mults = [4, 1, ..., 1, 4]`.
fn solve_clamped_cubic_bspline_1d(q: &[f64]) -> Vec<f64> {
    let m = q.len();
    if m < 5 {
        return q.to_vec();
    }
    let n = m - 1;
    let d0 = (-11.0 * q[0] + 18.0 * q[1] - 9.0 * q[2] + 2.0 * q[3]) / 6.0;
    let dn = (11.0 * q[n] - 18.0 * q[n - 1] + 9.0 * q[n - 2] - 2.0 * q[n - 3]) / 6.0;
    solve_clamped_cubic_bspline_1d_derivs(q, d0, dn)
}

/// Direct topological B-Rep reconstruction for an open (`is_full = false`) variable-radius fillet
/// along a partial `Plane`–`Cylinder` circular rim (e.g., `fillet/variable-radius-semicircular-rim`,
/// or a cylinder sector with two planar end faces).
///
/// Builds an EXACT degree `(3, 2)` rational `BSplineSurface` (exact circular arcs of radius `r(φ)`
/// at every angle `φ`) and directly re-trims the top/bottom plane, cylindrical wall, and flat end
/// face(s) cleanly with full `BRepCheck` validity.
#[allow(clippy::too_many_arguments)]
pub(crate) fn apply_var_rad_plane_cyl_open_direct(
    current: &Shape,
    center: &Pnt,
    z_dir: &Dir,
    radius_cyl: f64,
    n_p_sign: f64,
    n_r_sign: f64,
    is_convex: bool,
    r1: f64,
    r2: f64,
    law: &RadiusLaw,
    section: BlendSection,
) -> Result<Option<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)>> {
    // 1. Locate the matching partial circular edge on `current`.
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(current, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let mut em = IndexedMapOfShape::new();
    top_exp::map_shapes(current, ShapeEnum::Edge, &mut em);

    let mut matched_edge: Option<Edge> = None;
    for i in 1..=em.extent() {
        let Ok(e) = to_edge(em.find_key(i)) else { continue };
        if brep_tool::degenerated(&e) {
            continue;
        }
        let Ok(bac) = BRepAdaptorCurve::new(&e) else { continue };
        if bac.get_type() != CurveType::Circle {
            continue;
        }
        let Ok(c) = bac.circle() else { continue };
        if c.location().distance(center) < 1e-3
            && (c.radius() - radius_cyl).abs() < 1e-3
            && c.axis().direction().dot(z_dir).abs() > 1.0 - 1e-3
        {
            matched_edge = Some(e);
            break;
        }
    }
    let Some(e_cur) = matched_edge else {
        return Ok(None);
    };

    let solid_faces = collect_solid_faces_with_ori(current);
    let find_oriented_face = |f_raw: &Shape| -> Option<Face> {
        solid_faces
            .iter()
            .find(|sf| sf.as_shape().is_same(f_raw))
            .cloned()
    };

    let eidx = ef.find_index(e_cur.as_shape());
    if eidx == 0 {
        return Ok(None);
    }
    let adj = ef.find_from_index(eidx);
    if adj.len() != 2 || adj[0].is_same(&adj[1]) {
        return Ok(None);
    }
    let (Some(fa), Some(fb)) = (find_oriented_face(&adj[0]), find_oriented_face(&adj[1])) else {
        return Ok(None);
    };
    let ba = BRepAdaptorSurface::new(&fa, false)?;
    let bb_s = BRepAdaptorSurface::new(&fb, false)?;
    let (f_plane, f_cyl) = if ba.get_type() == occt_geom::SurfaceType::Plane
        && bb_s.get_type() == occt_geom::SurfaceType::Cylinder
    {
        (fa, fb)
    } else if ba.get_type() == occt_geom::SurfaceType::Cylinder
        && bb_s.get_type() == occt_geom::SurfaceType::Plane
    {
        (fb, fa)
    } else {
        return Ok(None);
    };

    // Extract exact circle parameterization of `e_cur` so ang0 -> v_start (r1) and ang1 -> v_end (r2).
    let bac = BRepAdaptorCurve::new(&e_cur)?;
    let gp_circ = bac.circle()?;
    let c_loc = *gp_circ.location();
    let c_x = Vec3::from_dir(gp_circ.x_axis().direction());
    let c_y = Vec3::from_dir(gp_circ.y_axis().direction());
    let c_z_dir = *gp_circ.axis().direction();
    let z_flip = if c_z_dir.dot(z_dir) >= 0.0 { 1.0 } else { -1.0 };
    let z_v = Vec3::from_dir(z_dir);
    let _ = z_flip;

    let ang0 = bac.first_parameter();
    let ang1 = bac.last_parameter();
    let p_start = bac.d0(ang0)?;
    let p_end = bac.d0(ang1)?;
    if p_start.distance(&p_end) < 1e-4 {
        return Ok(None);
    }

    // Verify which endpoint matches `top_exp::vertices(&e_cur, false).0` so `r1` attaches to `v1`.
    let (ev1, _) = top_exp::vertices(&e_cur, false);
    let rev_law = brep_tool::pnt(&ev1).distance(&p_end) < brep_tool::pnt(&ev1).distance(&p_start);

    // Build exact degree (3, 2) rational BSplineSurface (`nv_poles = 3`, weights `[1, sqrt(2)/2, 1]`).
    let wp_r = if is_convex { -n_r_sign } else { n_r_sign };
    let wc_z = if is_convex { -n_p_sign } else { n_p_sign };

    let n_spans = 48usize;
    let m_pts = n_spans + 1;
    let mut p2_pts = Vec::with_capacity(m_pts);
    let mut e_pts = Vec::with_capacity(m_pts);
    let mut p1_pts = Vec::with_capacity(m_pts);

    for i in 0..m_pts {
        let frac = i as f64 / n_spans as f64;
        let ang = ang0 + frac * (ang1 - ang0);
        let u_law = if rev_law { 1.0 - frac } else { frac };
        // The setbacks on the plane (radially) and down the cylinder: a fillet's radius on both,
        // a chamfer's own distances.
        let (d_plane, d_cyl) = match section {
            BlendSection::Arc => {
                let r_cur = eval_radius_law(law, r1, r2, u_law);
                (r_cur, r_cur)
            }
            BlendSection::Line { on_1, on_2 } => (
                on_1.0 + u_law * (on_1.1 - on_1.0),
                on_2.0 + u_law * (on_2.1 - on_2.0),
            ),
        };
        if !d_plane.is_finite() || d_plane <= 0.0 || !d_cyl.is_finite() || d_cyl <= 0.0 {
            return Err(Error::Domain("variable blend setbacks must be positive"));
        }
        if radius_cyl + wp_r * d_plane <= TOL {
            return Err(Error::RadiusTooBig(
                "variable blend setback exceeds cylinder radius",
            ));
        }
        let r_hat = c_x.scaled(ang.cos()).added(&c_y.scaled(ang.sin()));
        let e_pt = c_loc.translated(&r_hat.scaled(radius_cyl));
        let p1 = e_pt.translated(&r_hat.scaled(wp_r * d_plane));
        let p2 = e_pt.translated(&z_v.scaled(wc_z * d_cyl));
        p2_pts.push(p2);
        e_pts.push(e_pt);
        p1_pts.push(p1);
    }

    let interp_col = |pts: &[Pnt]| -> Vec<Pnt> {
        let rx: Vec<f64> = pts.iter().map(|p| p.x()).collect();
        let ry: Vec<f64> = pts.iter().map(|p| p.y()).collect();
        let rz: Vec<f64> = pts.iter().map(|p| p.z()).collect();
        let px = solve_clamped_cubic_bspline_1d(&rx);
        let py = solve_clamped_cubic_bspline_1d(&ry);
        let pz = solve_clamped_cubic_bspline_1d(&rz);
        px.into_iter()
            .zip(py)
            .zip(pz)
            .map(|((x, y), z)| Pnt::new(x, y, z))
            .collect()
    };

    let col_p2 = interp_col(&p2_pts);
    let col_e = interp_col(&e_pts);
    let col_p1 = interp_col(&p1_pts);
    let n_u_poles = col_p2.len();
    let u_knots: Vec<f64> = (0..=n_spans).map(|i| i as f64).collect();
    let mut u_mults = vec![1i32; n_spans + 1];
    u_mults[0] = 4;
    u_mults[n_spans] = 4;
    let blend_surf = match section {
        BlendSection::Arc => {
            let mut poles = Vec::with_capacity(n_u_poles * 3);
            let mut weights = Vec::with_capacity(n_u_poles * 3);
            let w_mid = std::f64::consts::FRAC_1_SQRT_2;
            for i in 0..n_u_poles {
                poles.push(col_p2[i]);
                weights.push(1.0);
                poles.push(col_e[i]);
                weights.push(w_mid);
                poles.push(col_p1[i]);
                weights.push(1.0);
            }
            BSplineSurface::new_rational(
                &poles,
                &weights,
                3,
                &u_knots,
                &[0.0, 1.0],
                &u_mults,
                &[3, 3],
                3,
                2,
                false,
                false,
            )?
        }
        // A chamfer is ruled between its two rails, each ruling straight in its half plane.
        BlendSection::Line { .. } => {
            let mut poles = Vec::with_capacity(n_u_poles * 2);
            for i in 0..n_u_poles {
                poles.push(col_p2[i]);
                poles.push(col_p1[i]);
            }
            BSplineSurface::new(
                &poles,
                2,
                &u_knots,
                &[0.0, 1.0],
                &u_mults,
                &[2, 2],
                3,
                1,
                false,
                false,
            )?
        }
    };

    let u_max = n_spans as f64;
    let p1_0 = p1_pts[0];
    let p1_1 = p1_pts[n_spans];
    let p2_0 = p2_pts[0];
    let p2_1 = p2_pts[n_spans];

    // 2. Find adjacent straight line edges meeting `p_start` and `p_end` on `f_plane` and `f_cyl`.
    let find_adj_line_edge_on_face = |f: &Face, corner: &Pnt| -> Option<(Edge, Vertex, bool)> {
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let Ok(e) = to_edge(ex.current()) else {
                ex.next();
                continue;
            };
            if e.as_shape().is_same(e_cur.as_shape()) || brep_tool::degenerated(&e) {
                ex.next();
                continue;
            }
            let Ok(b) = BRepAdaptorCurve::new(&e) else {
                ex.next();
                continue;
            };
            if b.get_type() != CurveType::Line {
                ex.next();
                continue;
            }
            let (v0, v1) = top_exp::vertices(&e, false);
            let q0 = brep_tool::pnt(&v0);
            let q1 = brep_tool::pnt(&v1);
            if q0.distance(corner) < 1e-4 {
                return Some((e, v1, true));
            }
            if q1.distance(corner) < 1e-4 {
                return Some((e, v0, false));
            }
            ex.next();
        }
        None
    };

    let (Some((ep_0, vp_0_far, ep_0_c_is_v0)), Some((ep_1, vp_1_far, ep_1_c_is_v0))) = (
        find_adj_line_edge_on_face(&f_plane, &p_start),
        find_adj_line_edge_on_face(&f_plane, &p_end),
    ) else {
        return Ok(None);
    };
    let (Some((ec_0, vc_0_far, ec_0_c_is_v0)), Some((ec_1, vc_1_far, ec_1_c_is_v0))) = (
        find_adj_line_edge_on_face(&f_cyl, &p_start),
        find_adj_line_edge_on_face(&f_cyl, &p_end),
    ) else {
        return Ok(None);
    };

    let same_plane_diam = ep_0.as_shape().is_same(ep_1.as_shape());

    // Find end face(s) shared with (ep_0, ec_0) and (ep_1, ec_1).
    let find_other_face_of_edge = |e: &Edge, skip_f: &Face| -> Option<Face> {
        let idx = ef.find_index(e.as_shape());
        if idx == 0 {
            return None;
        }
        for sh in ef.find_from_index(idx) {
            if !sh.is_same(skip_f.as_shape()) {
                return find_oriented_face(sh);
            }
        }
        None
    };
    let (Some(fs_a), Some(fs_b)) = (
        find_other_face_of_edge(&ep_0, &f_plane),
        find_other_face_of_edge(&ec_0, &f_cyl),
    ) else {
        return Ok(None);
    };
    let (Some(fe_a), Some(fe_b)) = (
        find_other_face_of_edge(&ep_1, &f_plane),
        find_other_face_of_edge(&ec_1, &f_cyl),
    ) else {
        return Ok(None);
    };
    if !fs_a.as_shape().is_same(fs_b.as_shape()) || !fe_a.as_shape().is_same(fe_b.as_shape()) {
        return Ok(None);
    }
    let f_start = fs_a;
    let f_end = fe_a;
    let same_end_face = f_start.as_shape().is_same(f_end.as_shape());

    // End face(s) must be planar.
    if BRepAdaptorSurface::new(&f_start, false)?.get_type() != occt_geom::SurfaceType::Plane
        || BRepAdaptorSurface::new(&f_end, false)?.get_type() != occt_geom::SurfaceType::Plane
    {
        return Ok(None);
    }

    // Validate contact points lie strictly on the adjacent straight edges.
    let check_on_seg = |a: &Pnt, b: &Pnt, q: &Pnt| -> bool {
        let ab = Vec3::from_points(a, b);
        let l = ab.magnitude();
        if l < 1e-6 {
            return false;
        }
        let aq = Vec3::from_points(a, q);
        let proj = aq.dot(&ab) / (l * l);
        let perp = aq.subtracted(&ab.scaled(proj)).magnitude();
        perp < 1e-3 && proj > 1e-4 && proj < 1.0 - 1e-4
    };
    if !check_on_seg(&p_start, &brep_tool::pnt(&vc_0_far), &p2_0)
        || !check_on_seg(&p_end, &brep_tool::pnt(&vc_1_far), &p2_1)
    {
        return Err(Error::RadiusTooBig(
            "variable fillet exceeds cylinder height",
        ));
    }
    if same_plane_diam {
        if !check_on_seg(&p_start, &p_end, &p1_0)
            || !check_on_seg(&p_start, &p_end, &p1_1)
            || p1_0.distance(&p_start) + p1_1.distance(&p_end) >= p_start.distance(&p_end) - 1e-4
        {
            return Err(Error::RadiusTooBig(
                "variable fillet radii overlap across semicircle diameter",
            ));
        }
    } else if !check_on_seg(&p_start, &brep_tool::pnt(&vp_0_far), &p1_0)
        || !check_on_seg(&p_end, &brep_tool::pnt(&vp_1_far), &p1_1)
    {
        return Err(Error::RadiusTooBig(
            "variable fillet exceeds planar top radial edge",
        ));
    }

    // 3. Build vertices & curves for the blend face and trimmed edges.
    let bb = BRepBuilder;
    let vp1_0 = bb.make_vertex(&p1_0, TOL);
    let vp1_1 = bb.make_vertex(&p1_1, TOL);
    let vp2_0 = bb.make_vertex(&p2_0, TOL);
    let vp2_1 = bb.make_vertex(&p2_1, TOL);

    let e_p2 = make_curve_edge(Arc::new(blend_surf.v_iso(0.0)?), &vp2_0, &vp2_1, 0.0, u_max)?;
    let e_p1 = make_curve_edge(Arc::new(blend_surf.v_iso(1.0)?), &vp1_0, &vp1_1, 0.0, u_max)?;
    let e_arc_0 = make_curve_edge(Arc::new(blend_surf.u_iso(0.0)?), &vp2_0, &vp1_0, 0.0, 1.0)?;
    let e_arc_1 = make_curve_edge(Arc::new(blend_surf.u_iso(u_max)?), &vp2_1, &vp1_1, 0.0, 1.0)?;

    let make_line_edge = |va: &Vertex, vb: &Vertex| -> Result<Edge> {
        let pa = brep_tool::pnt(va);
        let pb = brep_tool::pnt(vb);
        let v = Vec3::from_points(&pa, &pb);
        let l = v.magnitude();
        if l < 1e-8 {
            return Err(Error::Construction("degenerate trimmed line edge"));
        }
        let lin = Lin::from_pnt_dir(pa, Dir::from_vec(v)?);
        let hc = Arc::new(Curve::Line(Line::from_lin(&lin)));
        Ok(MakeEdge::curve_vertices_params(&hc, va, vb, 0.0, l)?
            .edge()?
            .clone())
    };
    let make_trimmed_line = |v_far: &Vertex, v_trim: &Vertex, corner_is_v0: bool| -> Result<Edge> {
        if corner_is_v0 {
            make_line_edge(v_trim, v_far)
        } else {
            make_line_edge(v_far, v_trim)
        }
    };

    let ec_0_new = make_trimmed_line(&vc_0_far, &vp2_0, ec_0_c_is_v0)?;
    let ec_1_new = make_trimmed_line(&vc_1_far, &vp2_1, ec_1_c_is_v0)?;

    let ep_repls: Vec<(Edge, Edge, bool)> = if same_plane_diam {
        // Single diameter edge connecting p_start and p_end: keep its original vertex direction!
        let e_diam_new = if ep_0_c_is_v0 {
            make_line_edge(&vp1_0, &vp1_1)?
        } else {
            make_line_edge(&vp1_1, &vp1_0)?
        };
        vec![(ep_0.clone(), e_diam_new, false)]
    } else {
        let ep_0_new = make_trimmed_line(&vp_0_far, &vp1_0, ep_0_c_is_v0)?;
        let ep_1_new = make_trimmed_line(&vp_1_far, &vp1_1, ep_1_c_is_v0)?;
        vec![
            (ep_0.clone(), ep_0_new, false),
            (ep_1.clone(), ep_1_new, false),
        ]
    };

    // Helper: rebuild a face replacing edges and optionally inserting 1 or 2 corner bridge arcs.
    let rebuild_face = |old_f: &Face,
                        replacements: &[(Edge, Edge, bool)],
                        bridges: &[(&Edge, &Edge, &Edge)],
                        u_ref_edge: Option<(&Edge, &Edge)>|
     -> Result<Face> {
        let (Some(s_arc), _) = brep_tool::surface(old_f) else {
            return Err(Error::Construction("missing surface on face"));
        };
        let s_arc = canonical_right_handed_surface(s_arc);
        let old_ori = old_f.as_shape().orientation();
        let nf = bb.make_face(Some(s_arc.clone()), TOL);

        let u_ref_mid = u_ref_edge.and_then(|(old_e, _)| {
            let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(old_e, old_f);
            pc_opt?.d0(0.5 * (fp + lp)).ok().map(|uv| uv.x())
        });

        let mut it_w = TIterator::new(old_f.as_shape(), false, false);
        while it_w.more() {
            let w_child = it_w.value();
            let w_ori = w_child.orientation();
            let mut old_edges = Vec::new();
            let mut it_e = TIterator::new(w_child, false, false);
            while it_e.more() {
                if let Ok(e) = to_edge(it_e.value()) {
                    old_edges.push(e);
                }
                it_e.next();
            }
            old_edges = in_wire_order(old_edges);

            let mut out_edges: Vec<(Edge, Option<Edge>)> = Vec::with_capacity(old_edges.len() + 2);
            for oe in &old_edges {
                if let Some((_, ne, flip)) = replacements
                    .iter()
                    .find(|(k, _, _)| k.as_shape().is_same(oe.as_shape()))
                {
                    let eff_ori = if *flip {
                        oe.as_shape().orientation().reverse()
                    } else {
                        oe.as_shape().orientation()
                    };
                    let u_ref = if u_ref_edge.is_some_and(|(_, target)| target.as_shape().is_same(ne.as_shape())) {
                        u_ref_mid
                    } else {
                        None
                    };
                    attach_accurate_pcurve_on_face(&bb, ne, &nf, s_arc.as_ref(), u_ref)?;
                    out_edges.push((ne.oriented(eff_ori), Some(oe.clone())));
                } else {
                    copy_edge_pcurves(&bb, oe, old_f, &nf)?;
                    out_edges.push((oe.clone(), Some(oe.clone())));
                }
            }

            // Insert each bridge arc between its two adjacent edges in the wire.
            for &(k_a, k_b, e_arc) in bridges {
                let idx_a = out_edges
                    .iter()
                    .position(|(_, orig)| orig.as_ref().is_some_and(|o| o.as_shape().is_same(k_a.as_shape())));
                let idx_b = out_edges
                    .iter()
                    .position(|(_, orig)| orig.as_ref().is_some_and(|o| o.as_shape().is_same(k_b.as_shape())));
                if let (Some(ia), Some(ib)) = (idx_a, idx_b) {
                    let n = out_edges.len();
                    let (va_arc, vb_arc) = top_exp::vertices(e_arc, false);
                    let pa_arc = brep_tool::pnt(&va_arc);
                    let pb_arc = brep_tool::pnt(&vb_arc);
                    let is_arc_pt = |p: &Pnt| p.distance(&pa_arc) < 1e-3 || p.distance(&pb_arc) < 1e-3;

                    let insert_after = if (ia + 1) % n == ib {
                        ia
                    } else if (ib + 1) % n == ia {
                        ib
                    } else {
                        return Err(Error::Construction("end-face corner edges not adjacent in wire"));
                    };
                    let next_idx = (insert_after + 1) % n;
                    let (v_prev_s, v_prev_e) = top_exp::vertices(&out_edges[insert_after].0, true);
                    let (v_next_s, v_next_e) = top_exp::vertices(&out_edges[next_idx].0, true);
                    let p_prev_s = brep_tool::pnt(&v_prev_s);
                    let p_prev_e = brep_tool::pnt(&v_prev_e);
                    let p_next_s = brep_tool::pnt(&v_next_s);
                    let p_next_e = brep_tool::pnt(&v_next_e);

                    let (p_from, p_to) = if is_arc_pt(&p_prev_e) && is_arc_pt(&p_next_s) {
                        (p_prev_e, p_next_s)
                    } else if is_arc_pt(&p_prev_s) && is_arc_pt(&p_next_e) {
                        (p_next_e, p_prev_s)
                    } else {
                        return Err(Error::Construction("arc endpoint mismatch on end face"));
                    };
                    let arc_ori = if pa_arc.distance(&p_from) < 1e-3 && pb_arc.distance(&p_to) < 1e-3 {
                        Orientation::Forward
                    } else if pb_arc.distance(&p_from) < 1e-3 && pa_arc.distance(&p_to) < 1e-3 {
                        Orientation::Reversed
                    } else {
                        return Err(Error::Construction("arc endpoint mismatch on end face"));
                    };
                    attach_accurate_pcurve_on_face(&bb, e_arc, &nf, s_arc.as_ref(), None)?;
                    out_edges.insert(insert_after + 1, (e_arc.oriented(arc_ori), None));
                }
            }

            let nw = bb.make_wire();
            for (e, _) in &out_edges {
                bb.add(&nw, e)?;
            }
            nw.set_closed(true);
            bb.add(&nf, &nw.oriented(w_ori))?;
            it_w.next();
        }
        Ok(nf.oriented(old_ori))
    };

    let (v_ec0, _) = top_exp::vertices(&e_cur, false);
    let e_cur_reversed = brep_tool::pnt(&v_ec0).distance(&p_start) > 1e-4;

    let mut plane_repls = vec![(e_cur.clone(), e_p1.clone(), e_cur_reversed)];
    plane_repls.extend(ep_repls.clone());
    let f_plane_new = rebuild_face(&f_plane, &plane_repls, &[], None)?;

    let cyl_repls = vec![
        (e_cur.clone(), e_p2.clone(), e_cur_reversed),
        (ec_0.clone(), ec_0_new.clone(), false),
        (ec_1.clone(), ec_1_new.clone(), false),
    ];
    let f_cyl_new = rebuild_face(&f_cyl, &cyl_repls, &[], Some((&e_cur, &e_p2)))?;

    let mut end_face_replacements: Vec<(Face, Face)> = Vec::new();
    if same_end_face {
        let mut flat_repls = ep_repls.clone();
        flat_repls.push((ec_0.clone(), ec_0_new.clone(), false));
        flat_repls.push((ec_1.clone(), ec_1_new.clone(), false));
        let f_flat_new = rebuild_face(
            &f_start,
            &flat_repls,
            &[(&ep_0, &ec_0, &e_arc_0), (&ep_1, &ec_1, &e_arc_1)],
            None,
        )?;
        end_face_replacements.push((f_start.clone(), f_flat_new));
    } else {
        let s_repls = vec![ep_repls[0].clone(), (ec_0.clone(), ec_0_new.clone(), false)];
        let e_repls = vec![ep_repls[1].clone(), (ec_1.clone(), ec_1_new.clone(), false)];
        let f_start_new = rebuild_face(&f_start, &s_repls, &[(&ep_0, &ec_0, &e_arc_0)], None)?;
        let f_end_new = rebuild_face(&f_end, &e_repls, &[(&ep_1, &ec_1, &e_arc_1)], None)?;
        end_face_replacements.push((f_start.clone(), f_start_new));
        end_face_replacements.push((f_end.clone(), f_end_new));
    }

    // 4. Build the blend face and orient it opposite to f_plane_new along e_p1.
    let f_blend_raw = make_uv_quad_face(
        &bb,
        Arc::new(Surface::BSpline(blend_surf)),
        &e_p2,
        &e_arc_1,
        &e_p1,
        &e_arc_0,
        0.0,
        u_max,
        0.0,
        1.0,
    )?;
    let mut fp_ep1_ori = Orientation::Forward;
    let mut ex_e = Explorer::find(f_plane_new.as_shape(), ShapeEnum::Edge);
    while ex_e.more() {
        if ex_e.current().is_same(e_p1.as_shape()) {
            fp_ep1_ori = ex_e.current().orientation();
            break;
        }
        ex_e.next();
    }
    let f_blend = fix_cap_face_orientation(f_blend_raw, &e_p1, fp_ep1_ori.reverse());

    // 5. Assemble final solid.
    let mut final_faces = Vec::with_capacity(solid_faces.len() + 1);
    for sf in &solid_faces {
        if sf.as_shape().is_same(f_plane.as_shape()) {
            final_faces.push(f_plane_new.clone());
        } else if sf.as_shape().is_same(f_cyl.as_shape()) {
            final_faces.push(f_cyl_new.clone());
        } else if let Some((_, nf)) = end_face_replacements
            .iter()
            .find(|(of, _)| sf.as_shape().is_same(of.as_shape()))
        {
            final_faces.push(nf.clone());
        } else {
            final_faces.push(sf.clone());
        }
    }
    final_faces.push(f_blend.clone());

    let (solid, flipped) = assemble_positive_solid(&final_faces)?;
    let fb_sh = if flipped {
        f_blend.as_shape().reversed()
    } else {
        f_blend.as_shape().clone()
    };
    let mut mods = vec![
        (f_plane.as_shape().clone(), f_plane_new.as_shape().clone()),
        (f_cyl.as_shape().clone(), f_cyl_new.as_shape().clone()),
    ];
    for (of, nf) in &end_face_replacements {
        mods.push((of.as_shape().clone(), nf.as_shape().clone()));
    }
    Ok(Some((solid, vec![fb_sh], mods)))
}

/// Build an open clamped rational `(3, 2)` `BSplineSurface` from rolling-ball cross-sections.
fn build_clamped_blend_surface(sections: &[CrossSection]) -> Result<BSplineSurface> {
    let m = sections.len();
    if m < 5 {
        return Err(Error::Construction("too few sections for clamped blend surface"));
    }
    let n_spans = m - 1;
    let mut p2s = Vec::with_capacity(m);
    let mut p1s = Vec::with_capacity(m);
    let mut hmx = Vec::with_capacity(m);
    let mut hmy = Vec::with_capacity(m);
    let mut hmz = Vec::with_capacity(m);
    let mut hmw = Vec::with_capacity(m);

    for sec in sections {
        let p2 = sec.p2;
        let p1 = sec.p1;
        let k = sec.arc_pts.len();
        let p_mid = sec.arc_pts[k / 2];
        let chord_mid = Pnt::new(
            0.5 * (p2.x() + p1.x()),
            0.5 * (p2.y() + p1.y()),
            0.5 * (p2.z() + p1.z()),
        );
        let half_chord = 0.5 * p2.distance(&p1);
        let sag_vec = Vec3::from_points(&chord_mid, &p_mid);
        let sag = sag_vec.magnitude();
        let (m_pt, w) = if half_chord < 1e-9 || sag < 1e-11 {
            // Pinched/vanishing tangent section or straight-line chamfer chord.
            (chord_mid, 1.0)
        } else {
            let t = sag / half_chord;
            let cos_beta = (1.0 - t * t) / (1.0 + t * t);
            if cos_beta <= 0.05 {
                return Err(Error::Construction("arc sweep too close to PI for single quadratic"));
            }
            let m_dist = 2.0 * sag / (1.0 - t * t);
            let sag_dir = sag_vec.scaled(1.0 / sag);
            (chord_mid.translated(&sag_dir.scaled(m_dist)), cos_beta)
        };

        p2s.push(p2);
        p1s.push(p1);
        hmx.push(w * m_pt.x());
        hmy.push(w * m_pt.y());
        hmz.push(w * m_pt.z());
        hmw.push(w);
    }

    let interp_3d = |pts: &[Pnt]| -> Vec<Pnt> {
        let rx: Vec<f64> = pts.iter().map(|p| p.x()).collect();
        let ry: Vec<f64> = pts.iter().map(|p| p.y()).collect();
        let rz: Vec<f64> = pts.iter().map(|p| p.z()).collect();
        let px = solve_clamped_cubic_bspline_1d(&rx);
        let py = solve_clamped_cubic_bspline_1d(&ry);
        let pz = solve_clamped_cubic_bspline_1d(&rz);
        px.into_iter()
            .zip(py)
            .zip(pz)
            .map(|((x, y), z)| Pnt::new(x, y, z))
            .collect()
    };

    let c0 = interp_3d(&p2s);
    let c2 = interp_3d(&p1s);
    let pmx = solve_clamped_cubic_bspline_1d(&hmx);
    let pmy = solve_clamped_cubic_bspline_1d(&hmy);
    let pmz = solve_clamped_cubic_bspline_1d(&hmz);
    let pmw = solve_clamped_cubic_bspline_1d(&hmw);
    if pmw.iter().any(|&w| w <= 1e-4) {
        return Err(Error::Construction("non-positive rational weight pole in clamped blend"));
    }

    let n_u_poles = c0.len();
    let mut poles = Vec::with_capacity(n_u_poles * 3);
    let mut weights = Vec::with_capacity(n_u_poles * 3);
    for i in 0..n_u_poles {
        poles.push(c0[i]);
        weights.push(1.0);
        poles.push(Pnt::new(pmx[i] / pmw[i], pmy[i] / pmw[i], pmz[i] / pmw[i]));
        weights.push(pmw[i]);
        poles.push(c2[i]);
        weights.push(1.0);
    }

    let u_knots: Vec<f64> = (0..=n_spans).map(|i| i as f64).collect();
    let mut u_mults = vec![1i32; n_spans + 1];
    u_mults[0] = 4;
    u_mults[n_spans] = 4;
    Ok(BSplineSurface::new_rational(
        &poles,
        &weights,
        3,
        &u_knots,
        &[0.0, 1.0],
        &u_mults,
        &[3, 3],
        3,
        2,
        false,
        false,
    )?)
}

/// Project `q` onto 3D curve `c` in `[t0, t1]` via coarse sampling + Gauss-Newton refinement.
fn project_pnt_on_curve_range(c: &Curve, t0: f64, t1: f64, q: &Pnt) -> Option<(f64, f64)> {
    let lo = t0.min(t1);
    let hi = t0.max(t1);
    let n = 64usize;
    let mut best_t = lo;
    let mut best_d2 = f64::INFINITY;
    for i in 0..=n {
        let t = lo + (hi - lo) * (i as f64 / n as f64);
        if let Ok(p) = c.d0(t) {
            let d2 = p.square_distance(q);
            if d2 < best_d2 {
                best_d2 = d2;
                best_t = t;
            }
        }
    }
    let mut t = best_t;
    for _ in 0..16 {
        let Ok(d1) = c.d1(t) else { break };
        let r = Vec3::from_points(&d1.p, q);
        let denom = d1.d1.dot(&d1.d1);
        if denom < 1e-18 {
            break;
        }
        let dt = r.dot(&d1.d1) / denom;
        t = (t + dt).clamp(lo, hi);
        if dt.abs() < 1e-12 {
            break;
        }
    }
    let dist = c.d0(t).ok()?.distance(q);
    Some((t, dist))
}

/// Retrim an arbitrary curved or straight edge `old_e` when one endpoint moves to `v_trim`.
fn retrim_general_edge(
    old_e: &Edge,
    v_far: &Vertex,
    v_trim: &Vertex,
    corner_is_v0: bool,
) -> Result<Edge> {
    let (Some(c3), loc, t0, t1) = brep_tool::curve(old_e) else {
        return Err(Error::Construction("missing 3D curve on adjacent edge"));
    };
    let c_world = if loc.is_identity() {
        c3
    } else {
        Arc::new(c3.transformed(loc.transformation())?)
    };
    let q_trim = brep_tool::pnt(v_trim);
    let Some((t_trim, dist)) = project_pnt_on_curve_range(c_world.as_ref(), t0, t1, &q_trim) else {
        return Err(Error::Construction("failed to project contact point onto adjacent edge"));
    };
    if dist > 1e-3 {
        return Err(Error::Construction("contact point not on adjacent edge"));
    }
    let (va, vb, ta, tb) = if corner_is_v0 {
        (v_trim, v_far, t_trim, t1)
    } else {
        (v_far, v_trim, t0, t_trim)
    };
    if (tb - ta).abs() < 1e-8 {
        return Err(Error::RadiusTooBig("fillet consumes adjacent edge"));
    }
    Ok(MakeEdge::curve_vertices_params(&c_world, va, vb, ta, tb)?
        .edge()?
        .clone())
}

/// Direct topological B-Rep reconstruction for an open single-edge rolling-ball fillet
/// (e.g., `Plane`–`Bezier`, `Plane`–`BSpline`, `Bezier`–`Bezier`) bounded by two planar end faces.
///
/// Trims the exact rolling-ball canal surface against both end planes and directly re-trims the
/// adjacent faces, completely avoiding ill-conditioned tangential BOP intersections.
pub(crate) fn apply_open_rolling_ball_direct(
    current: &Shape,
    segments: &[RollingBallSegment],
    is_convex: bool,
    r1: f64,
    r2: f64,
) -> Result<Option<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)>> {
    if segments.is_empty() {
        return Ok(None);
    }
    if segments.len() >= 2 && (r1 - r2).abs() < 1e-12 {
        if let Some(res) = apply_open_planar_wall_chain_direct(current, segments, is_convex, r1)? {
            return Ok(Some(res));
        }
    }
    let same_face_pair = segments.iter().all(|s| {
        s.f1.as_shape().is_same(segments[0].f1.as_shape())
            && s.f2.as_shape().is_same(segments[0].f2.as_shape())
    });
    if !same_face_pair {
        return Ok(None);
    }
    let sections = sample_rolling_ball_sections_for_direct(segments, is_convex, r1, r2, 9)?;
    let has_spline_knots = (r1 - r2).abs() < 1e-12
        && segments.iter().any(|s| {
            matches!(
                brep_tool::curve(&s.edge).0.as_deref(),
                Some(Curve::BSpline(bs)) if bs.knots().len() > 2
            )
        });
    let exact_open = if has_spline_knots {
        open_skin_of(
            segments,
            |at| {
                sample_rolling_ball_sections_ext(
                    segments,
                    false,
                    is_convex,
                    r1,
                    r1,
                    3,
                    [None, None],
                    false,
                    Some(at),
                )
                .map(|(s, _)| s)
            },
            false,
        )
        .ok()
        .map(|sk| sk.surface)
    } else {
        None
    };
    apply_open_same_pair_sections_direct(current, segments, &sections, exact_open)
}

/// Direct topological B-Rep reconstruction for an open single-edge free-form chamfer
/// bounded by two planar end faces.
pub(crate) fn apply_open_chamfer_direct(
    current: &Shape,
    segments: &[RollingBallSegment],
    is_convex: bool,
    d1: f64,
    d2: f64,
) -> Result<Option<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)>> {
    if segments.len() != 1 {
        return Ok(None);
    }
    let sections = sample_chamfer_sections_ext(segments, false, is_convex, d1, d2, 4, None)?;
    apply_open_same_pair_sections_direct(current, segments, &sections, None)
}

fn apply_open_same_pair_sections_direct(
    current: &Shape,
    segments: &[RollingBallSegment],
    sections: &[CrossSection],
    exact_open: Option<BSplineSurface>,
) -> Result<Option<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)>> {
    let seg_first = &segments[0];
    let seg_last = segments.last().unwrap();
    let e_cur = &seg_first.edge;
    let pinched_start = sections.first().is_some_and(|s| s.p1.distance(&s.p2) < 1e-4);
    let pinched_end = sections.last().is_some_and(|s| s.p1.distance(&s.p2) < 1e-4);

    let all_faces = collect_solid_faces_with_ori(current);
    let find_oriented_face = |sh: &Shape| -> Option<Face> {
        all_faces
            .iter()
            .find(|f| f.as_shape().is_same(sh))
            .cloned()
    };
    let Some(f1) = find_oriented_face(seg_first.f1.as_shape()) else {
        return Ok(None);
    };
    let Some(f2) = find_oriented_face(seg_first.f2.as_shape()) else {
        return Ok(None);
    };

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(current, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    let (v_s0, v_s1) = top_exp::vertices(&seg_first.edge, false);
    let v_start_orig = if seg_first.reversed { v_s1 } else { v_s0 };
    let (v_e0, v_e1) = top_exp::vertices(&seg_last.edge, false);
    let v_end_orig = if seg_last.reversed { v_e0 } else { v_e1 };
    let p_start = brep_tool::pnt(&v_start_orig);
    let p_end = brep_tool::pnt(&v_end_orig);

    let is_spine_edge = |e: &Edge| -> bool {
        segments.iter().any(|s| e.as_shape().is_same(s.edge.as_shape()))
    };

    let find_adj_edge_on_face = |f: &Face, corner: &Pnt| -> Option<(Edge, Vertex, bool)> {
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let Ok(e) = to_edge(ex.current()) else {
                ex.next();
                continue;
            };
            if is_spine_edge(&e) || brep_tool::degenerated(&e) {
                ex.next();
                continue;
            }
            let (v0, v1) = top_exp::vertices(&e, false);
            let q0 = brep_tool::pnt(&v0);
            let q1 = brep_tool::pnt(&v1);
            if q0.distance(corner) < 1e-4 {
                return Some((e, v1, true));
            }
            if q1.distance(corner) < 1e-4 {
                return Some((e, v0, false));
            }
            ex.next();
        }
        None
    };

    let find_other_face_of_edge = |e: &Edge, skip_f: &Face| -> Option<Face> {
        let idx = ef.find_index(e.as_shape());
        if idx == 0 {
            return None;
        }
        for sh in ef.find_from_index(idx) {
            if !sh.is_same(skip_f.as_shape()) {
                return find_oriented_face(sh);
            }
        }
        None
    };

    struct EndFaceInfo {
        face: Face,
        surf: Arc<Surface>,
        e1: Edge,
        v1_far: Vertex,
        e1_c_is_v0: bool,
        e2: Edge,
        v2_far: Vertex,
        e2_c_is_v0: bool,
    }
    let find_end_face = |corner: &Pnt| -> Option<EndFaceInfo> {
        let (e1, v1_far, e1_c_is_v0) = find_adj_edge_on_face(&f1, corner)?;
        let (e2, v2_far, e2_c_is_v0) = find_adj_edge_on_face(&f2, corner)?;
        let fa = find_other_face_of_edge(&e1, &f1)?;
        let fb = find_other_face_of_edge(&e2, &f2)?;
        if !fa.as_shape().is_same(fb.as_shape()) {
            return None;
        }
        let (Some(s_arc), loc) = brep_tool::surface(&fa) else {
            return None;
        };
        let surf = if loc.is_identity() {
            s_arc
        } else {
            Arc::new(s_arc.transformed(loc.transformation()).ok()?)
        };
        Some(EndFaceInfo {
            face: fa,
            surf,
            e1,
            v1_far,
            e1_c_is_v0,
            e2,
            v2_far,
            e2_c_is_v0,
        })
    };

    let start_info = if pinched_start {
        None
    } else {
        let Some(info) = find_end_face(&p_start) else {
            return Ok(None);
        };
        Some(info)
    };
    let end_info = if pinched_end {
        None
    } else {
        let Some(info) = find_end_face(&p_end) else {
            return Ok(None);
        };
        Some(info)
    };
    if let (Some(si), Some(ei)) = (&start_info, &end_info) {
        if si.face.as_shape().is_same(ei.face.as_shape())
            || si.e1.as_shape().is_same(ei.e1.as_shape())
            || si.e2.as_shape().is_same(ei.e2.as_shape())
        {
            return Ok(None);
        }
    }

    // 1. Skin exact extended cross-sections into a clamped rational (3, 2) B-spline surface.
    let b_ext = build_clamped_blend_surface(sections)?;
    let (s_lo, s_hi, _, _) = b_ext.bounds();

    let signed_dist_to_surf = |s_end: &Surface, f_end: &Face, p: &Pnt| -> Option<f64> {
        match s_end {
            Surface::Plane(pln) => {
                let n = Vec3::from_dir(pln.axis().direction());
                Some(Vec3::from_points(pln.location(), p).dot(&n))
            }
            Surface::Cylinder(cyl) => {
                let ax = Lin::from_pnt_dir(*cyl.position().location(), *cyl.position().direction());
                Some(ax.distance(p) - cyl.radius())
            }
            Surface::Sphere(sph) => Some(p.distance(sph.location()) - sph.radius()),
            _ => {
                let (u, v) = project_pnt_on_surface(s_end, Some(f_end), None, None, p)?;
                let d1 = s_end.d1(u, v).ok()?;
                let n = d1.d1u.crossed(&d1.d1v).normalized().ok()?;
                Some(Vec3::from_points(&d1.p, p).dot(&n))
            }
        }
    };

    let solve_end_crossing =
        |v: f64, info: &EndFaceInfo, prefer_start: bool| -> Option<f64> {
            let f = |s: f64| -> Option<f64> {
                let p = b_ext.d0(s, v).ok()?;
                signed_dist_to_surf(info.surf.as_ref(), &info.face, &p)
            };
            let n_scan = 128usize;
            let mut prev_s = s_lo;
            let mut prev_val = f(prev_s)?;
            let mut bracket: Option<(f64, f64)> = None;
            for i in 1..=n_scan {
                let s = s_lo + (s_hi - s_lo) * (i as f64 / n_scan as f64);
                let val = f(s)?;
                if prev_val == 0.0 {
                    return Some(prev_s);
                }
                if prev_val * val <= 0.0 {
                    bracket = Some((prev_s, s));
                    if prefer_start {
                        break;
                    }
                }
                prev_s = s;
                prev_val = val;
            }
            let (mut a, mut b) = bracket?;
            let mut fa = f(a)?;
            for _ in 0..60 {
                let mid = 0.5 * (a + b);
                let fm = f(mid)?;
                if fm.abs() < 1e-13 || (b - a) < 1e-13 {
                    return Some(mid);
                }
                if fa * fm <= 0.0 {
                    b = mid;
                } else {
                    a = mid;
                    fa = fm;
                }
            }
            Some(0.5 * (a + b))
        };

    // 2. Build the trimmed blend surface. When an exact knot-respecting open skin was built and
    //    both of its ends already lie on the end faces, use it directly without re-interpolation.
    //    Otherwise when both ends are pinched (or both s_starts and s_ends are constant across v!),
    //    keep `b_ext`'s EXACT rational (3, 2) cross-sections for 1e-12 G1 normal continuity!
    let exact_open_fits = exact_open.as_ref().is_some_and(|eo| {
        let (eu0, eu1, ev0, ev1) = eo.bounds();
        let end_lies_on = |u_val: f64, info: &Option<EndFaceInfo>| -> bool {
            let Some(ei) = info else { return true };
            (0..=8).all(|j| {
                let v = ev0 + (ev1 - ev0) * (j as f64 / 8.0);
                eo.d0(u_val, v)
                    .ok()
                    .and_then(|p| signed_dist_to_surf(ei.surf.as_ref(), &ei.face, &p))
                    .is_some_and(|d| d.abs() < 1e-6)
            })
        };
        end_lies_on(eu0, &start_info) && end_lies_on(eu1, &end_info)
    });
    let blend_surf = if exact_open_fits {
        exact_open.unwrap()
    } else if start_info.is_none() && end_info.is_none() {
        b_ext
    } else {
        let n_u = 48usize;
        let n_v = 12usize;
        let mut s_starts = Vec::with_capacity(n_v + 1);
        let mut s_ends = Vec::with_capacity(n_v + 1);
        for j in 0..=n_v {
            let v = j as f64 / n_v as f64;
            let ss = match &start_info {
                Some(si) => match solve_end_crossing(v, si, true) {
                    Some(s) => s,
                    None => return Ok(None),
                },
                None => s_lo,
            };
            let se = match &end_info {
                Some(ei) => match solve_end_crossing(v, ei, false) {
                    Some(s) => s,
                    None => return Ok(None),
                },
                None => s_hi,
            };
            if se <= ss + 1e-6 {
                return Ok(None);
            }
            s_starts.push(ss);
            s_ends.push(se);
        }

        let s_start_const = s_starts
            .iter()
            .all(|&s| (s - s_starts[0]).abs() < 1e-6 * (s_hi - s_lo));
        let s_end_const = s_ends
            .iter()
            .all(|&s| (s - s_ends[0]).abs() < 1e-6 * (s_hi - s_lo));
        if s_start_const && s_end_const {
            let mut trimmed = b_ext;
            let (u0b, u1b, v0b, v1b) = trimmed.bounds();
            let sa = s_starts[0].clamp(u0b, u1b);
            let sb = s_ends[0].clamp(u0b, u1b);
            if sa > u0b + 1e-9 || sb < u1b - 1e-9 {
                trimmed.segment(sa, sb, v0b, v1b, 1e-7, 1e-7)?;
            }
            trimmed
        } else {
            let snap_on_edge = |old_e: &Edge, q: Pnt| -> Pnt {
                let (Some(c3), loc, t0, t1) = brep_tool::curve(old_e) else { return q };
                let c_world = if loc.is_identity() {
                    c3
                } else if let Ok(ct) = c3.transformed(loc.transformation()) {
                    Arc::new(ct)
                } else {
                    return q;
                };
                if let Some((t_trim, dist)) = project_pnt_on_curve_range(c_world.as_ref(), t0, t1, &q) {
                    if dist < 1e-3 {
                        if let Ok(ps) = c_world.d0(t_trim) {
                            return ps;
                        }
                    }
                }
                q
            };

            let mut grid: Vec<Vec<[f64; 3]>> = Vec::with_capacity(n_u + 1);
            for i in 0..=n_u {
                let w = i as f64 / n_u as f64;
                let mut row = Vec::with_capacity(n_v + 1);
                for j in 0..=n_v {
                    let v = j as f64 / n_v as f64;
                    let s = (1.0 - w) * s_starts[j] + w * s_ends[j];
                    let p = b_ext.d0(s, v)?;
                    row.push([p.x(), p.y(), p.z()]);
                }
                grid.push(row);
            }
            let pin = |pt: &mut [f64; 3], old_e: &Edge| {
                let s = snap_on_edge(old_e, Pnt::new(pt[0], pt[1], pt[2]));
                *pt = [s.x(), s.y(), s.z()];
            };
            if let Some(si) = &start_info {
                pin(&mut grid[0][0], &si.e2);
                pin(&mut grid[0][n_v], &si.e1);
            } else {
                for j in 0..=n_v {
                    grid[0][j] = [p_start.x(), p_start.y(), p_start.z()];
                }
            }
            if let Some(ei) = &end_info {
                pin(&mut grid[n_u][0], &ei.e2);
                pin(&mut grid[n_u][n_v], &ei.e1);
            } else {
                for j in 0..=n_v {
                    grid[n_u][j] = [p_end.x(), p_end.y(), p_end.z()];
                }
            }

            points_to_bspline_surface::interpolate(
                &grid,
                ParametrizationType::IsoParametric,
                false,
            )
            .map_err(|e| Error::Message(e.to_string()))?
        }
    };
    let (bu0, bu1, bv0, bv1) = blend_surf.bounds();

    let p2_0 = blend_surf.d0(bu0, bv0)?;
    let p2_1 = blend_surf.d0(bu1, bv0)?;
    let p1_0 = blend_surf.d0(bu0, bv1)?;
    let p1_1 = blend_surf.d0(bu1, bv1)?;

    // 3. Build vertices, blend boundary edges (degenerated at pinched ends), and retrimmed adjacent edges.
    let bb = BRepBuilder;
    let make_degen_pinch = |v_pinch: &Vertex| -> Result<Edge> {
        let e = bb.make_edge(None, TOL);
        bb.add(e.as_shape(), &v_pinch.as_shape().oriented(Orientation::Forward))?;
        bb.add(e.as_shape(), &v_pinch.as_shape().oriented(Orientation::Reversed))?;
        bb.degenerated(&e, true)?;
        Ok(e)
    };
    let (vp1_0, vp2_0, e_arc_0) = if start_info.is_some() {
        let v1 = bb.make_vertex(&p1_0, TOL);
        let v2 = bb.make_vertex(&p2_0, TOL);
        let ea = make_curve_edge(Arc::new(blend_surf.u_iso(bu0)?), &v2, &v1, bv0, bv1)?;
        (v1, v2, ea)
    } else {
        let vp = v_start_orig.clone();
        let ea = make_degen_pinch(&vp)?;
        (vp.clone(), vp, ea)
    };
    let (vp1_1, vp2_1, e_arc_1) = if end_info.is_some() {
        let v1 = bb.make_vertex(&p1_1, TOL);
        let v2 = bb.make_vertex(&p2_1, TOL);
        let ea = make_curve_edge(Arc::new(blend_surf.u_iso(bu1)?), &v2, &v1, bv0, bv1)?;
        (v1, v2, ea)
    } else {
        let vp = v_end_orig.clone();
        let ea = make_degen_pinch(&vp)?;
        (vp.clone(), vp, ea)
    };

    let e_p2 = make_curve_edge(Arc::new(blend_surf.v_iso(bv0)?), &vp2_0, &vp2_1, bu0, bu1)?;
    let e_p1 = make_curve_edge(Arc::new(blend_surf.v_iso(bv1)?), &vp1_0, &vp1_1, bu0, bu1)?;

    let start_retrimmed = match &start_info {
        Some(si) => Some((
            retrim_general_edge(&si.e1, &si.v1_far, &vp1_0, si.e1_c_is_v0)?,
            retrim_general_edge(&si.e2, &si.v2_far, &vp2_0, si.e2_c_is_v0)?,
        )),
        None => None,
    };
    let end_retrimmed = match &end_info {
        Some(ei) => Some((
            retrim_general_edge(&ei.e1, &ei.v1_far, &vp1_1, ei.e1_c_is_v0)?,
            retrim_general_edge(&ei.e2, &ei.v2_far, &vp2_1, ei.e2_c_is_v0)?,
        )),
        None => None,
    };

    let rebuild_face = |old_f: &Face,
                        spine_repl: Option<&Edge>,
                        replacements: &[(Edge, Edge, bool)],
                        bridges: &[(&Edge, &Edge, &Edge)],
                        u_ref_edge: Option<(&Edge, &Edge)>|
     -> Result<Face> {
        let (Some(s_arc), _) = brep_tool::surface(old_f) else {
            return Err(Error::Construction("missing surface on face"));
        };
        let s_arc = canonical_right_handed_surface(s_arc);
        let old_ori = old_f.as_shape().orientation();
        let nf = bb.make_face(Some(s_arc.clone()), TOL);

        let u_ref_mid = u_ref_edge.and_then(|(old_e, _)| {
            let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(old_e, old_f);
            pc_opt?.d0(0.5 * (fp + lp)).ok().map(|uv| uv.x())
        });

        let mut it_w = TIterator::new(old_f.as_shape(), false, false);
        while it_w.more() {
            let w_child = it_w.value();
            let w_ori = w_child.orientation();
            let mut old_edges = Vec::new();
            let mut it_e = TIterator::new(w_child, false, false);
            while it_e.more() {
                if let Ok(e) = to_edge(it_e.value()) {
                    old_edges.push(e);
                }
                it_e.next();
            }
            old_edges = in_wire_order(old_edges);
            if spine_repl.is_some() {
                if let Some(first_non) = old_edges.iter().position(|e| !is_spine_edge(e)) {
                    old_edges.rotate_left(first_non);
                }
            }

            let mut out_edges: Vec<(Edge, Option<Edge>)> = Vec::with_capacity(old_edges.len() + 2);
            let mut emitted_spine = false;
            for oe in &old_edges {
                if let Some(ne_spine) = spine_repl {
                    if let Some(seg_m) = segments
                        .iter()
                        .find(|s| s.edge.as_shape().is_same(oe.as_shape()))
                    {
                        if !emitted_spine {
                            emitted_spine = true;
                            let eff_ori = if seg_m.reversed {
                                oe.as_shape().orientation().reverse()
                            } else {
                                oe.as_shape().orientation()
                            };
                            attach_accurate_pcurve_on_face(
                                &bb,
                                ne_spine,
                                &nf,
                                s_arc.as_ref(),
                                u_ref_mid,
                            )?;
                            out_edges.push((ne_spine.oriented(eff_ori), Some(oe.clone())));
                        }
                        continue;
                    }
                }
                if let Some((_, ne, flip)) = replacements
                    .iter()
                    .find(|(k, _, _)| k.as_shape().is_same(oe.as_shape()))
                {
                    let eff_ori = if *flip {
                        oe.as_shape().orientation().reverse()
                    } else {
                        oe.as_shape().orientation()
                    };
                    let u_ref = if u_ref_edge
                        .is_some_and(|(_, target)| target.as_shape().is_same(ne.as_shape()))
                    {
                        u_ref_mid
                    } else {
                        None
                    };
                    attach_accurate_pcurve_on_face(&bb, ne, &nf, s_arc.as_ref(), u_ref)?;
                    out_edges.push((ne.oriented(eff_ori), Some(oe.clone())));
                } else {
                    copy_edge_pcurves(&bb, oe, old_f, &nf)?;
                    out_edges.push((oe.clone(), Some(oe.clone())));
                }
            }

            for &(k_a, k_b, e_arc) in bridges {
                let idx_a = out_edges
                    .iter()
                    .position(|(_, orig)| orig.as_ref().is_some_and(|o| o.as_shape().is_same(k_a.as_shape())));
                let idx_b = out_edges
                    .iter()
                    .position(|(_, orig)| orig.as_ref().is_some_and(|o| o.as_shape().is_same(k_b.as_shape())));
                if let (Some(ia), Some(ib)) = (idx_a, idx_b) {
                    let n = out_edges.len();
                    let (va_arc, vb_arc) = top_exp::vertices(e_arc, false);
                    let pa_arc = brep_tool::pnt(&va_arc);
                    let pb_arc = brep_tool::pnt(&vb_arc);
                    let is_arc_pt = |p: &Pnt| p.distance(&pa_arc) < 1e-3 || p.distance(&pb_arc) < 1e-3;

                    let insert_after = if (ia + 1) % n == ib {
                        ia
                    } else if (ib + 1) % n == ia {
                        ib
                    } else {
                        return Err(Error::Construction("end-face corner edges not adjacent in wire"));
                    };
                    let next_idx = (insert_after + 1) % n;
                    let (v_prev_s, v_prev_e) = top_exp::vertices(&out_edges[insert_after].0, true);
                    let (v_next_s, v_next_e) = top_exp::vertices(&out_edges[next_idx].0, true);
                    let p_prev_s = brep_tool::pnt(&v_prev_s);
                    let p_prev_e = brep_tool::pnt(&v_prev_e);
                    let p_next_s = brep_tool::pnt(&v_next_s);
                    let p_next_e = brep_tool::pnt(&v_next_e);

                    let (p_from, p_to) = if is_arc_pt(&p_prev_e) && is_arc_pt(&p_next_s) {
                        (p_prev_e, p_next_s)
                    } else if is_arc_pt(&p_prev_s) && is_arc_pt(&p_next_e) {
                        (p_next_e, p_prev_s)
                    } else {
                        return Err(Error::Construction("arc endpoint mismatch on end face"));
                    };
                    let arc_ori = if pa_arc.distance(&p_from) < 1e-3 && pb_arc.distance(&p_to) < 1e-3 {
                        Orientation::Forward
                    } else if pb_arc.distance(&p_from) < 1e-3 && pa_arc.distance(&p_to) < 1e-3 {
                        Orientation::Reversed
                    } else {
                        return Err(Error::Construction("arc endpoint mismatch on end face"));
                    };
                    attach_accurate_pcurve_on_face(&bb, e_arc, &nf, s_arc.as_ref(), None)?;
                    out_edges.insert(insert_after + 1, (e_arc.oriented(arc_ori), None));
                }
            }

            let nw = bb.make_wire();
            for (oe, _) in &out_edges {
                bb.add(&nw, oe.as_shape())?;
            }
            nw.set_closed(true);
            bb.add(&nf, &nw.oriented(w_ori))?;
            it_w.next();
        }
        Ok(nf.oriented(old_ori))
    };

    let mut f1_repls = Vec::new();
    let mut f2_repls = Vec::new();
    if let (Some(si), Some((e1_0_new, e2_0_new))) = (&start_info, &start_retrimmed) {
        f1_repls.push((si.e1.clone(), e1_0_new.clone(), false));
        f2_repls.push((si.e2.clone(), e2_0_new.clone(), false));
    }
    if let (Some(ei), Some((e1_1_new, e2_1_new))) = (&end_info, &end_retrimmed) {
        f1_repls.push((ei.e1.clone(), e1_1_new.clone(), false));
        f2_repls.push((ei.e2.clone(), e2_1_new.clone(), false));
    }
    let f1_new = rebuild_face(&f1, Some(&e_p1), &f1_repls, &[], Some((e_cur, &e_p1)))?;
    let f2_new = rebuild_face(&f2, Some(&e_p2), &f2_repls, &[], Some((e_cur, &e_p2)))?;

    let mut extra_face_repls: Vec<(Face, Face)> = Vec::new();
    if let (Some(si), Some((e1_0_new, e2_0_new))) = (&start_info, &start_retrimmed) {
        let f_start_new = rebuild_face(
            &si.face,
            None,
            &[
                (si.e1.clone(), e1_0_new.clone(), false),
                (si.e2.clone(), e2_0_new.clone(), false),
            ],
            &[(&si.e1, &si.e2, &e_arc_0)],
            None,
        )?;
        extra_face_repls.push((si.face.clone(), f_start_new));
    }
    if let (Some(ei), Some((e1_1_new, e2_1_new))) = (&end_info, &end_retrimmed) {
        let f_end_new = rebuild_face(
            &ei.face,
            None,
            &[
                (ei.e1.clone(), e1_1_new.clone(), false),
                (ei.e2.clone(), e2_1_new.clone(), false),
            ],
            &[(&ei.e1, &ei.e2, &e_arc_1)],
            None,
        )?;
        extra_face_repls.push((ei.face.clone(), f_end_new));
    }

    let mut eff_p1_on_f1 = Orientation::Forward;
    let mut ex_p1 = Explorer::find(f1_new.as_shape(), ShapeEnum::Edge);
    while ex_p1.more() {
        if ex_p1.current().is_same(e_p1.as_shape()) {
            eff_p1_on_f1 = ex_p1.current().orientation();
            break;
        }
        ex_p1.next();
    }
    let f_blend_raw = make_uv_quad_face(
        &bb,
        Arc::new(Surface::BSpline(blend_surf)),
        &e_p2,
        &e_arc_1,
        &e_p1,
        &e_arc_0,
        bu0,
        bu1,
        bv0,
        bv1,
    )?;
    let f_blend = if eff_p1_on_f1 == Orientation::Forward {
        f_blend_raw
    } else {
        f_blend_raw.oriented(Orientation::Reversed)
    };

    let mut out_faces = Vec::with_capacity(all_faces.len() + 1);
    let mut mod_pairs = Vec::new();
    for f in &all_faces {
        if f.as_shape().is_same(f1.as_shape()) {
            out_faces.push(f1_new.clone());
            mod_pairs.push((f1.as_shape().clone(), f1_new.as_shape().clone()));
        } else if f.as_shape().is_same(f2.as_shape()) {
            out_faces.push(f2_new.clone());
            mod_pairs.push((f2.as_shape().clone(), f2_new.as_shape().clone()));
        } else if let Some((of, nf)) = extra_face_repls
            .iter()
            .find(|(of, _)| f.as_shape().is_same(of.as_shape()))
        {
            out_faces.push(nf.clone());
            mod_pairs.push((of.as_shape().clone(), nf.as_shape().clone()));
        } else {
            out_faces.push(f.clone());
        }
    }
    out_faces.push(f_blend.clone());

    let (solid, flipped) = assemble_positive_solid(&out_faces)?;
    let fb_sh = if flipped {
        f_blend.as_shape().reversed()
    } else {
        f_blend.as_shape().clone()
    };
    Ok(Some((solid, vec![fb_sh], mod_pairs)))
}

/// Core closed-loop direct B-Rep ribbon builder shared by rolling-ball loops and variable-radius
/// full circular rims.
fn apply_closed_sections_direct(
    current: &Shape,
    chain: &[RollingBallSegment],
    sections: &[CrossSection],
    skin: Option<Skin>,
) -> Result<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)> {
    let is_chamfer = sections.first().is_some_and(|s| s.arc_pts.len() <= 4);

    // Build ONE exact C^2 periodic cubic (U) × rational quadratic/linear (V) BSplineSurface
    // around the closed loop (zero seam ringing!), falling back to points_to_bspline_surface.
    let starts = skin.as_ref().map(|s| s.starts.clone());
    let mut blend_full = match skin.map_or_else(|| build_periodic_blend_surface(sections, is_chamfer), |s| Ok(s.surface)) {
        Ok(s) => s,
        Err(_) => {
            let arc_grid: Vec<Vec<[f64; 3]>> = sections
                .iter()
                .map(|sec| sec.arc_pts.iter().map(|p| [p.x(), p.y(), p.z()]).collect())
                .collect();
            points_to_bspline_surface::interpolate(
                &arc_grid,
                ParametrizationType::IsoParametric,
                true,
            )
            .map_err(|e| Error::Message(e.to_string()))?
        }
    };
    let (u0, u1, v0, v1) = blend_full.bounds();
    let n_total = sections.len();

    // Compute old junction points for vertex matching on seam/adjacent edges.
    let seg_end_pts = |seg: &RollingBallSegment| -> Result<(Pnt, Pnt)> {
        let bac = BRepAdaptorCurve::new(&seg.edge)?;
        let (t_a, t_b) = if seg.reversed {
            (bac.last_parameter(), bac.first_parameter())
        } else {
            (bac.first_parameter(), bac.last_parameter())
        };
        Ok((bac.d0(t_a)?, bac.d0(t_b)?))
    };

    // For a single closed loop (`chain.len() == 1`) on a slanted/twisted closed wall (e.g., loft
    // or sweep_path BSplineSurface), align `u_start` of the periodic blend ribbon so the split
    // vertex `vp2[0]` (or `vp1[0]`) lands EXACTLY on the closed face's seam edge!
    let mut u_start_aligned = u0;
    if chain.len() == 1 && blend_full.is_u_periodic() {
        let seg = &chain[0];
        if let Ok((p_s0, _)) = seg_end_pts(seg) {
            let find_seam_on_face = |f: &Face| -> Option<Edge> {
                let f_fwd = f.oriented(Orientation::Forward);
                let mut ex = Explorer::find(f_fwd.as_shape(), ShapeEnum::Edge);
                while ex.more() {
                    if let Ok(oe) = to_edge(ex.current()) {
                        if !oe.as_shape().is_same(seg.edge.as_shape())
                            && brep_tool::is_closed_on_face(&oe, &f_fwd)
                        {
                            let (va, vb) = top_exp::vertices(&oe, false);
                            if brep_tool::pnt(&va).distance(&p_s0) < 1e-3
                                || brep_tool::pnt(&vb).distance(&p_s0) < 1e-3
                            {
                                return Some(oe);
                            }
                        }
                    }
                    ex.next();
                }
                None
            };
            let seam_target = find_seam_on_face(&seg.f2)
                .map(|e| (e, v0))
                .or_else(|| find_seam_on_face(&seg.f1).map(|e| (e, v1)));
            if let Some((e_seam, v_iso_val)) = seam_target {
                if let (Some(c_seam), _, ts0, ts1) = brep_tool::curve(&e_seam) {
                    if let Ok(c_loop) = blend_full.v_iso(v_iso_val) {
                        let per = u1 - u0;
                        let nu_s = 128usize;
                        let nt_s = 32usize;
                        let mut best_u = u0;
                        let mut best_t = ts0;
                        let mut best_d2 = f64::INFINITY;
                        for iu in 0..nu_s {
                            let u = u0 + per * (iu as f64 / nu_s as f64);
                            let Ok(pl) = c_loop.d0(u) else { continue };
                            for it in 0..=nt_s {
                                let t = ts0 + (ts1 - ts0) * (it as f64 / nt_s as f64);
                                if let Ok(ps) = c_seam.d0(t) {
                                    let d2 = pl.square_distance(&ps);
                                    if d2 < best_d2 {
                                        best_d2 = d2;
                                        best_u = u;
                                        best_t = t;
                                    }
                                }
                            }
                        }
                        // 2D Gauss-Newton to refine exact intersection of `c_loop(u)` and `c_seam(t)`.
                        let t_span = (ts1 - ts0).abs().max(1.0);
                        let t_lo = ts0.min(ts1) - 2.0 * t_span;
                        let t_hi = ts0.max(ts1) + 2.0 * t_span;
                        let (mut u, mut t) = (best_u, best_t);
                        for _ in 0..20 {
                            let (Ok(dl), Ok(ds)) = (c_loop.d1(u), c_seam.d1(t)) else {
                                break;
                            };
                            let r = Vec3::from_points(&ds.p, &dl.p);
                            if r.magnitude() < 1e-12 {
                                break;
                            }
                            let a11 = dl.d1.dot(&dl.d1);
                            let a12 = -dl.d1.dot(&ds.d1);
                            let a22 = ds.d1.dot(&ds.d1);
                            let det = a11 * a22 - a12 * a12;
                            if det.abs() < 1e-18 {
                                break;
                            }
                            let b1 = -dl.d1.dot(&r);
                            let b2 = ds.d1.dot(&r);
                            let du = (a22 * b1 - a12 * b2) / det;
                            let dt = (a11 * b2 - a12 * b1) / det;
                            u += du;
                            while u < u0 {
                                u += per;
                            }
                            while u >= u1 {
                                u -= per;
                            }
                            t = (t + dt).clamp(t_lo, t_hi);
                            if du.hypot(dt) < 1e-12 {
                                break;
                            }
                        }
                        if let (Ok(pl), Ok(ps)) = (c_loop.d0(u), c_seam.d0(t)) {
                            if pl.distance(&ps) < 1e-3 {
                                let mut u_norm = u;
                                while u_norm < u0 {
                                    u_norm += per;
                                }
                                while u_norm >= u1 {
                                    u_norm -= per;
                                }
                                // Only shift if meaningfully off `u0` (avoids unnecessary re-origin).
                                let dist_u0 = (u_norm - u0).abs().min((u1 - u_norm).abs());
                                if dist_u0 > 1e-9 {
                                    u_start_aligned = u_norm;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Split parameter array `u_splits` of length `n_pieces + 1`:
    // - For `chain.len() == 1` (single self-closed edge): 2 halves split at `0.5 * per`.
    // - For `chain.len() >= 2`: `m = chain.len()` pieces split at each segment junction;
    //   when adjacent segments lie on distinct F2 (or F1) faces meeting along a shared seam edge,
    //   refine `u_splits[k]` to the exact intersection of the contact iso-curve with that seam edge
    //   so leaning cross-sections (e.g., sloped rims on 4-conic cylinders) never overhang a quadrant!
    let n_pieces = if chain.len() == 1 { 2 } else { chain.len() };
    let mut u_splits: Vec<f64> = Vec::with_capacity(n_pieces + 1);
    let mut shifted_periodic = chain.len() == 1
        && blend_full.is_u_periodic()
        && (u_start_aligned - u0).abs() > 1e-9;

    if chain.len() == 1 {
        let per = u1 - u0;
        u_splits.push(u_start_aligned);
        u_splits.push(u_start_aligned + 0.5 * per);
        u_splits.push(u_start_aligned + per);
    } else {
        u_splits.push(u0);
        let mut prev_idx = 0usize;
        if let Some(starts) = &starts {
            u_splits.extend(&starts[1..]);
        }
        for seg in chain.iter().skip(if starts.is_some() { n_pieces } else { 1 }) {
            let (p_junc, _) = seg_end_pts(seg)?;
            let mut best_idx = (prev_idx + 1).min(n_total - 1);
            let mut best_d = f64::INFINITY;
            for (i, sec) in sections.iter().enumerate().skip(prev_idx + 1) {
                let d = sec.e_pt.distance(&p_junc);
                if d < best_d {
                    best_d = d;
                    best_idx = i;
                }
            }
            prev_idx = best_idx;
            u_splits.push(u0 + (u1 - u0) * (best_idx as f64 / n_total as f64));
        }
        u_splits.push(u1);

        if blend_full.is_u_periodic() {
            let per = u1 - u0;
            let find_shared_edge_at = |fa: &Face, fb: &Face, p_junc: &Pnt| -> Option<Edge> {
                // Two edges of the rim on one face may part at that face's own seam.
                let one = fa.as_shape().is_same(fb.as_shape());
                let mut ex = Explorer::find(fa.as_shape(), ShapeEnum::Edge);
                while ex.more() {
                    if let Ok(ea) = to_edge(ex.current()) {
                        let (va, vb) = top_exp::vertices(&ea, false);
                        if one && !brep_tool::is_closed_on_face(&ea, fa) {
                            ex.next();
                            continue;
                        }
                        if brep_tool::pnt(&va).distance(p_junc) < 1e-3
                            || brep_tool::pnt(&vb).distance(p_junc) < 1e-3
                        {
                            let mut exb = Explorer::find(fb.as_shape(), ShapeEnum::Edge);
                            while exb.more() {
                                if exb.current().is_same(ea.as_shape()) {
                                    return Some(ea);
                                }
                                exb.next();
                            }
                        }
                    }
                    ex.next();
                }
                None
            };

            let mut refined = u_splits[..n_pieces].to_vec();
            let mut any_shifted = false;
            for k in 0..n_pieces {
                let prev_seg = &chain[(k + n_pieces - 1) % n_pieces];
                let cur_seg = &chain[k];
                let Ok((p_junc, _)) = seg_end_pts(cur_seg) else { continue };
                let seam_target = find_shared_edge_at(&prev_seg.f2, &cur_seg.f2, &p_junc)
                    .map(|e| (e, v0))
                    .or_else(|| {
                        find_shared_edge_at(&prev_seg.f1, &cur_seg.f1, &p_junc).map(|e| (e, v1))
                    });
                let Some((e_seam, v_iso_val)) = seam_target else { continue };
                let (Some(c_seam), _, ts0, ts1) = brep_tool::curve(&e_seam) else { continue };
                let Ok(c_loop) = blend_full.v_iso(v_iso_val) else { continue };

                let u_center = refined[k];
                let half_win = 0.2 * per;
                let nu_s = 48usize;
                let nt_s = 24usize;
                let mut best_u = u_center;
                let mut best_t = ts0;
                let mut best_d2 = f64::INFINITY;
                for iu in 0..=nu_s {
                    let mut u = u_center - half_win + (2.0 * half_win) * (iu as f64 / nu_s as f64);
                    while u < u0 { u += per; }
                    while u >= u1 { u -= per; }
                    let Ok(pl) = c_loop.d0(u) else { continue };
                    for it in 0..=nt_s {
                        let t = ts0 + (ts1 - ts0) * (it as f64 / nt_s as f64);
                        if let Ok(ps) = c_seam.d0(t) {
                            let d2 = pl.square_distance(&ps);
                            if d2 < best_d2 {
                                best_d2 = d2;
                                best_u = u;
                                best_t = t;
                            }
                        }
                    }
                }
                let t_span = (ts1 - ts0).abs().max(1.0);
                let t_lo = ts0.min(ts1) - 2.0 * t_span;
                let t_hi = ts0.max(ts1) + 2.0 * t_span;
                let (mut u, mut t) = (best_u, best_t);
                for _ in 0..20 {
                    let (Ok(dl), Ok(ds)) = (c_loop.d1(u), c_seam.d1(t)) else { break };
                    let r = Vec3::from_points(&ds.p, &dl.p);
                    if r.magnitude() < 1e-12 {
                        break;
                    }
                    let a11 = dl.d1.dot(&dl.d1);
                    let a12 = -dl.d1.dot(&ds.d1);
                    let a22 = ds.d1.dot(&ds.d1);
                    let det = a11 * a22 - a12 * a12;
                    if det.abs() < 1e-18 {
                        break;
                    }
                    let b1 = -dl.d1.dot(&r);
                    let b2 = ds.d1.dot(&r);
                    let du = (a22 * b1 - a12 * b2) / det;
                    let dt = (a11 * b2 - a12 * b1) / det;
                    u += du;
                    while u < u0 { u += per; }
                    while u >= u1 { u -= per; }
                    t = (t + dt).clamp(t_lo, t_hi);
                    if du.hypot(dt) < 1e-12 {
                        break;
                    }
                }
                if let (Ok(pl), Ok(ps)) = (c_loop.d0(u), c_seam.d0(t)) {
                    if pl.distance(&ps) < 1e-3 {
                        // Unwrap `u` nearest to `u_center`.
                        let mut du_wrap = u - u_center;
                        while du_wrap > 0.5 * per { du_wrap -= per; }
                        while du_wrap < -0.5 * per { du_wrap += per; }
                        let u_aligned = u_center + du_wrap;
                        if (u_aligned - u_center).abs() > 1e-6 {
                            refined[k] = u_aligned;
                            any_shifted = true;
                        }
                    }
                }
            }
            if any_shifted {
                // Ensure strictly monotone splits spanning one period [refined[0], refined[0] + per].
                let mut mono = vec![refined[0]];
                for k in 1..n_pieces {
                    let mut uk = refined[k];
                    while uk <= *mono.last().unwrap() {
                        uk += per;
                    }
                    mono.push(uk);
                }
                mono.push(refined[0] + per);
                if mono.windows(2).all(|w| w[1] > w[0] + 1e-5) {
                    u_splits = mono;
                    shifted_periodic = true;
                }
            }
        }
    }

    if !shifted_periodic {
        blend_full.set_u_not_periodic();
    }

    let mut blend_pieces: Vec<BSplineSurface> = Vec::with_capacity(n_pieces);
    let mut piece_u_bounds: Vec<(f64, f64)> = Vec::with_capacity(n_pieces);
    for k in 0..n_pieces {
        let mut piece = blend_full.clone();
        piece.segment(u_splits[k], u_splits[k + 1], v0, v1, 1e-7, 1e-7)?;
        let (pu0, pu1, _, _) = piece.bounds();
        piece_u_bounds.push((pu0, pu1));
        blend_pieces.push(piece);
    }

    let bb = BRepBuilder;
    let mut vp2: Vec<Vertex> = Vec::with_capacity(n_pieces);
    let mut vp1: Vec<Vertex> = Vec::with_capacity(n_pieces);
    for k in 0..n_pieces {
        let (pu0, _) = piece_u_bounds[k];
        vp2.push(bb.make_vertex(&blend_pieces[k].d0(pu0, v0)?, TOL));
        vp1.push(bb.make_vertex(&blend_pieces[k].d0(pu0, v1)?, TOL));
    }

    let mut e_p2: Vec<Edge> = Vec::with_capacity(n_pieces);
    let mut e_p1: Vec<Edge> = Vec::with_capacity(n_pieces);
    let mut e_cross: Vec<Edge> = Vec::with_capacity(n_pieces);
    for k in 0..n_pieces {
        let kn = (k + 1) % n_pieces;
        let (pu0, pu1) = piece_u_bounds[k];
        e_p2.push(make_curve_edge(
            Arc::new(blend_pieces[k].v_iso(v0)?),
            &vp2[k],
            &vp2[kn],
            pu0,
            pu1,
        )?);
        e_p1.push(make_curve_edge(
            Arc::new(blend_pieces[k].v_iso(v1)?),
            &vp1[k],
            &vp1[kn],
            pu0,
            pu1,
        )?);
        e_cross.push(make_curve_edge(
            Arc::new(blend_pieces[k].u_iso(pu0)?),
            &vp2[k],
            &vp1[k],
            v0,
            v1,
        )?);
    }

    let mut f_blends_raw: Vec<Face> = Vec::with_capacity(n_pieces);
    for k in 0..n_pieces {
        let kn = (k + 1) % n_pieces;
        let (pu0, pu1) = piece_u_bounds[k];
        let f_raw = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(blend_pieces[k].clone())),
            &e_p2[k],
            &e_cross[kn],
            &e_p1[k],
            &e_cross[k],
            pu0,
            pu1,
            v0,
            v1,
        )?;
        f_blends_raw.push(f_raw);
    }

    // Locate oriented F1 and F2 face(s) in `current`.
    let solid_faces = collect_solid_faces_with_ori(current);
    let find_solid_face = |f: &Face, label: &'static str| -> Result<Face> {
        solid_faces
            .iter()
            .find(|sf| sf.as_shape().is_same(f.as_shape()))
            .cloned()
            .ok_or(Error::NoSuchObject(label))
    };

    // Build replacement face for `old_f`, replacing `seg_indices` (subset of 0..chain.len()).
    // Uses shared `trimmed_cache` so edges shared across split F1/F2 faces (e.g., 4-quarter conic
    // elliptic drum walls) are retrimmed ONCE and stay topologically identical on both faces!
    let build_replacement_for_face = |old_f: &Face,
                                      seg_indices: &[usize],
                                      e_new_all: &[Edge],
                                      v_new_all: &[Vertex],
                                      trimmed_cache: &mut HashMap<usize, Edge>|
     -> Result<Face> {
        let (Some(s_arc), _) = brep_tool::surface(old_f) else {
            return Err(Error::Construction("missing surface on rolling-ball face"));
        };
        let s_arc = canonical_right_handed_surface(s_arc);
        let old_ori = old_f.as_shape().orientation();
        let nf = bb.make_face(Some(s_arc.clone()), TOL);

        let mut edge_repls: Vec<(Edge, Vec<Edge>, bool)> = Vec::new();
        let mut vert_map: Vec<(Pnt, Vertex)> = Vec::new();

        let pcurve_mid_uv = |oe: &Edge, frac: f64| -> Option<(f64, f64)> {
            let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(oe, old_f);
            let pc = pc_opt?;
            let t = fp + frac * (lp - fp);
            pc.d0(t).ok().map(|uv| (uv.x(), uv.y()))
        };

        if chain.len() == 1 {
            let seg = &chain[0];
            let (p_s0, _) = seg_end_pts(seg)?;
            vert_map.push((p_s0, v_new_all[0].clone()));
            let uv_ref_0 = pcurve_mid_uv(&seg.edge, if seg.reversed { 0.75 } else { 0.25 });
            let uv_ref_1 = pcurve_mid_uv(&seg.edge, if seg.reversed { 0.25 } else { 0.75 });
            attach_accurate_pcurve_on_face_uv(
                &bb,
                &e_new_all[0],
                &nf,
                s_arc.as_ref(),
                uv_ref_0.map(|(u, _)| u),
                uv_ref_0.map(|(_, v)| v),
            )?;
            attach_accurate_pcurve_on_face_uv(
                &bb,
                &e_new_all[1],
                &nf,
                s_arc.as_ref(),
                uv_ref_1.map(|(u, _)| u),
                uv_ref_1.map(|(_, v)| v),
            )?;
            edge_repls.push((
                seg.edge.clone(),
                vec![e_new_all[0].clone(), e_new_all[1].clone()],
                seg.reversed,
            ));
        } else {
            for &si in seg_indices {
                let seg = &chain[si];
                let (p_s, p_e) = seg_end_pts(seg)?;
                let sinext = (si + 1) % n_pieces;
                if !vert_map.iter().any(|(p, _)| p.distance(&p_s) < 1e-4) {
                    vert_map.push((p_s, v_new_all[si].clone()));
                }
                if !vert_map.iter().any(|(p, _)| p.distance(&p_e) < 1e-4) {
                    vert_map.push((p_e, v_new_all[sinext].clone()));
                }
                let e_new = &e_new_all[si];
                let uv_ref = pcurve_mid_uv(&seg.edge, 0.5);
                attach_accurate_pcurve_on_face_uv(
                    &bb,
                    e_new,
                    &nf,
                    s_arc.as_ref(),
                    uv_ref.map(|(u, _)| u),
                    uv_ref.map(|(_, v)| v),
                )?;
                edge_repls.push((seg.edge.clone(), vec![e_new.clone()], seg.reversed));
            }
        }

        let mut it_w = TIterator::new(old_f.as_shape(), false, false);
        while it_w.more() {
            let w_child = it_w.value();
            let w_ori = w_child.orientation();
            let nw = bb.make_wire();

            let mut it_e = TIterator::new(w_child, false, false);
            while it_e.more() {
                if let Ok(oe) = to_edge(it_e.value()) {
                    if let Some((_, new_es, seg_rev)) = edge_repls
                        .iter()
                        .find(|(k, _, _)| k.as_shape().is_same(oe.as_shape()))
                    {
                        let want_rev = (oe.as_shape().orientation() == Orientation::Reversed) ^ *seg_rev;
                        if want_rev {
                            for ne in new_es.iter().rev() {
                                bb.add(&nw, &ne.oriented(Orientation::Reversed))?;
                            }
                        } else {
                            for ne in new_es {
                                bb.add(&nw, &ne.oriented(Orientation::Forward))?;
                            }
                        }
                    } else {
                        // Check if either endpoint of `oe` touches a mapped old loop vertex (seam!).
                        let (ov0, ov1) = top_exp::vertices(&oe, false);
                        let p_ov0 = brep_tool::pnt(&ov0);
                        let p_ov1 = brep_tool::pnt(&ov1);
                        let rep0 = vert_map
                            .iter()
                            .find(|(p, _)| p.distance(&p_ov0) < 1e-3)
                            .map(|(_, v)| v.clone());
                        let rep1 = vert_map
                            .iter()
                            .find(|(p, _)| p.distance(&p_ov1) < 1e-3)
                            .map(|(_, v)| v.clone());
                        if rep0.is_some() || rep1.is_some() {
                            let key = oe.as_shape().tshape_addr();
                            let trimmed = if let Some(cached) = trimmed_cache.get(&key) {
                                let te = cached.clone();
                                if brep_tool::curve_on_surface(&te, &nf).0.is_none() {
                                    let uv_ref = pcurve_mid_uv(&oe, 0.5);
                                    attach_accurate_pcurve_on_face_uv(
                                        &bb,
                                        &te,
                                        &nf,
                                        s_arc.as_ref(),
                                        uv_ref.map(|(u, _)| u),
                                        uv_ref.map(|(_, v)| v),
                                    )?;
                                }
                                te
                            } else {
                                let nv0 = rep0.unwrap_or(ov0);
                                let nv1 = rep1.unwrap_or(ov1);
                                let te = retrim_line_edge_on_face(&bb, &oe, old_f, &nf, &nv0, &nv1)?;
                                trimmed_cache.insert(key, te.clone());
                                te
                            };
                            bb.add(&nw, &trimmed.oriented(oe.as_shape().orientation()))?;
                        } else {
                            copy_edge_pcurves(&bb, &oe, old_f, &nf)?;
                            bb.add(&nw, &oe)?;
                        }
                    }
                }
                it_e.next();
            }
            nw.set_closed(true);
            bb.add(&nf, &nw.oriented(w_ori))?;
            it_w.next();
        }

        Ok(nf.oriented(old_ori))
    };

    let mut replacements: Vec<(Face, Face)> = Vec::new();
    let mut trimmed_cache: HashMap<usize, Edge> = HashMap::new();

    // Group distinct F1 faces and build one replacement face per distinct F1.
    let mut f1_groups: Vec<(Face, Vec<usize>)> = Vec::new();
    for (si, seg) in chain.iter().enumerate() {
        let old_f = find_solid_face(&seg.f1, "F1 not found in solid")?;
        if let Some((_, idxs)) = f1_groups
            .iter_mut()
            .find(|(f, _)| f.as_shape().is_same(old_f.as_shape()))
        {
            idxs.push(si);
        } else {
            f1_groups.push((old_f, vec![si]));
        }
    }
    let mut f1_for_piece: Vec<Option<Face>> = vec![None; n_pieces];
    for (old_f, idxs) in f1_groups {
        let nf = build_replacement_for_face(&old_f, &idxs, &e_p1, &vp1, &mut trimmed_cache)?;
        replacements.push((old_f, nf.clone()));
        if chain.len() == 1 {
            f1_for_piece[0] = Some(nf.clone());
            f1_for_piece[1] = Some(nf);
        } else {
            for si in idxs {
                f1_for_piece[si] = Some(nf.clone());
            }
        }
    }

    // Group distinct F2 faces and build one replacement face per distinct F2.
    let mut f2_groups: Vec<(Face, Vec<usize>)> = Vec::new();
    for (si, seg) in chain.iter().enumerate() {
        let old_f = find_solid_face(&seg.f2, "F2 not found in solid")?;
        if let Some((_, idxs)) = f2_groups
            .iter_mut()
            .find(|(f, _)| f.as_shape().is_same(old_f.as_shape()))
        {
            idxs.push(si);
        } else {
            f2_groups.push((old_f, vec![si]));
        }
    }
    for (old_f, idxs) in f2_groups {
        let nf = build_replacement_for_face(&old_f, &idxs, &e_p2, &vp2, &mut trimmed_cache)?;
        replacements.push((old_f, nf));
    }

    // Orient every blend face consistently opposite to its adjacent F1 along `e_p1[k]`!
    let find_eff_ori = |f: &Face, target_e: &Edge| -> Orientation {
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            if ex.current().is_same(target_e.as_shape()) {
                return ex.current().orientation();
            }
            ex.next();
        }
        Orientation::Forward
    };
    let mut f_blends: Vec<Face> = Vec::with_capacity(n_pieces);
    for (k, f_raw) in f_blends_raw.into_iter().enumerate() {
        let f1_k = f1_for_piece[k]
            .as_ref()
            .ok_or(Error::Construction("missing F1 replacement for blend piece"))?;
        let ori = find_eff_ori(f1_k, &e_p1[k]);
        f_blends.push(fix_cap_face_orientation(f_raw, &e_p1[k], ori.reverse()));
    }

    let mut final_faces = Vec::with_capacity(solid_faces.len() + n_pieces);
    for sf in &solid_faces {
        if let Some((_, nf)) = replacements
            .iter()
            .find(|(of, _)| sf.as_shape().is_same(of.as_shape()))
        {
            final_faces.push(nf.clone());
        } else {
            final_faces.push(sf.clone());
        }
    }
    for fb in &f_blends {
        final_faces.push(fb.clone());
    }

    let (solid, flipped) = assemble_positive_solid(&final_faces)?;
    let mut blends: Vec<Shape> = f_blends.iter().map(|fb| fb.as_shape().clone()).collect();
    if flipped {
        for bf in &mut blends {
            *bf = bf.reversed();
        }
    }
    let mods: Vec<(Shape, Shape)> = replacements
        .into_iter()
        .map(|(of, nf)| (of.as_shape().clone(), nf.as_shape().clone()))
        .collect();
    Ok((solid, blends, mods))
}

/// Exact direct topological B-Rep reconstruction for an OPEN `G^1`-tangent chain of
/// `Plane`–`Plane` and oblique `Plane`–`Cylinder` edges sharing ONE common planar wall `F1`
/// and terminating at planar end cap face(s) (e.g., NIST CTC-02 lug-to-wall R=10 fillets!).
///
/// Uses closed-form analytic rolling-ball cross-sections for both `Plane`–`Plane` and
/// oblique `Plane`–`Cylinder` segments, exact open-end plane intersections, and direct
/// topological B-Rep face rebuilding (handling both single and split coplanar end cap faces).
fn apply_open_planar_wall_chain_direct(
    current: &Shape,
    segments: &[RollingBallSegment],
    is_convex: bool,
    r: f64,
) -> Result<Option<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)>> {
    let m = segments.len();
    if m < 2 || r <= 1e-8 {
        return Ok(None);
    }

    let all_faces = collect_solid_faces_with_ori(current);
    let find_oriented_face = |sh: &Shape| -> Option<Face> {
        all_faces.iter().find(|f| f.as_shape().is_same(sh)).cloned()
    };

    // All segments must share ONE common planar face F1.
    let Some(f1) = find_oriented_face(segments[0].f1.as_shape()) else {
        return Ok(None);
    };
    if !segments.iter().all(|s| s.f1.as_shape().is_same(f1.as_shape())) {
        return Ok(None);
    }
    let (Some(s1_arc), _) = brep_tool::surface(&f1) else {
        return Ok(None);
    };
    let Surface::Plane(pln1) = s1_arc.as_ref() else {
        return Ok(None);
    };
    let o1 = *pln1.location();
    let p1_dir_sign = if pln1.position().direct() { 1.0 } else { -1.0 };
    let n1 = Vec3::from_dir(pln1.axis().direction()).scaled(segments[0].s1_out * p1_dir_sign);

    // Collect distinct oriented side faces F2[0..m], each Plane or Cylinder.
    let mut f2_list: Vec<Face> = Vec::with_capacity(m);
    let mut s2_arcs: Vec<Arc<Surface>> = Vec::with_capacity(m);
    for seg in segments {
        let Some(f2) = find_oriented_face(seg.f2.as_shape()) else {
            return Ok(None);
        };
        if f2.as_shape().is_same(f1.as_shape()) {
            return Ok(None);
        }
        let (Some(s2_arc), _) = brep_tool::surface(&f2) else {
            return Ok(None);
        };
        if !matches!(s2_arc.as_ref(), Surface::Plane(_) | Surface::Cylinder(_)) {
            return Ok(None);
        }
        f2_list.push(f2);
        s2_arcs.push(s2_arc);
    }
    // Open ends must be planar walls for exact closed-form end-cap plane trimming.
    if !matches!(s2_arcs[0].as_ref(), Surface::Plane(_))
        || !matches!(s2_arcs[m - 1].as_ref(), Surface::Plane(_))
    {
        return Ok(None);
    }
    // Check adjacent F2 faces are distinct.
    for k in 0..m - 1 {
        if f2_list[k].as_shape().is_same(f2_list[k + 1].as_shape()) {
            return Ok(None);
        }
    }

    // Extract segment endpoints in chain traversal order.
    let mut seg_starts: Vec<(Vertex, Pnt)> = Vec::with_capacity(m);
    let mut seg_ends: Vec<(Vertex, Pnt)> = Vec::with_capacity(m);
    for seg in segments {
        let (v0, v1) = top_exp::vertices(&seg.edge, false);
        let (vs, ve) = if seg.reversed { (v1, v0) } else { (v0, v1) };
        seg_starts.push((vs.clone(), brep_tool::pnt(&vs)));
        seg_ends.push((ve.clone(), brep_tool::pnt(&ve)));
    }
    for k in 0..m - 1 {
        if seg_ends[k].1.distance(&seg_starts[k + 1].1) > 1e-3 {
            return Ok(None);
        }
    }

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(current, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    let find_other_face_of_edge = |e: &Edge, skip_f: &Face| -> Option<Face> {
        let idx = ef.find_index(e.as_shape());
        if idx == 0 {
            return None;
        }
        for sh in ef.find_from_index(idx) {
            if !sh.is_same(skip_f.as_shape()) {
                return find_oriented_face(sh);
            }
        }
        None
    };

    // Find interior seam edges `e_seam[k]` between `f2[k]` and `f2[k+1]` touching `seg_ends[k]`.
    let mut e_seams: Vec<(Edge, Vertex, bool)> = Vec::with_capacity(m - 1);
    for k in 0..m - 1 {
        let p_j = seg_ends[k].1;
        let mut found = None;
        let mut ex = Explorer::find(f2_list[k].as_shape(), ShapeEnum::Edge);
        while ex.more() {
            if let Ok(e) = to_edge(ex.current()) {
                if !e.as_shape().is_same(segments[k].edge.as_shape()) && !brep_tool::degenerated(&e)
                {
                    if let Some(other) = find_other_face_of_edge(&e, &f2_list[k]) {
                        if other.as_shape().is_same(f2_list[k + 1].as_shape()) {
                            let (v0, v1) = top_exp::vertices(&e, false);
                            let q0 = brep_tool::pnt(&v0);
                            let q1 = brep_tool::pnt(&v1);
                            if q0.distance(&p_j) < 1e-3 {
                                found = Some((e, v1, true));
                                break;
                            }
                            if q1.distance(&p_j) < 1e-3 {
                                found = Some((e, v0, false));
                                break;
                            }
                        }
                    }
                }
            }
            ex.next();
        }
        let Some(seam) = found else {
            return Ok(None);
        };
        e_seams.push(seam);
    }

    // Find open-end adjacent edges on F1 and F2[0] / F2[m-1].
    let find_end_edge_on_face = |f: &Face,
                                 corner: &Pnt,
                                 skip_a: &Edge,
                                 skip_b: Option<&Edge>|
     -> Option<(Edge, Vertex, bool)> {
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            if let Ok(e) = to_edge(ex.current()) {
                let is_skip = e.as_shape().is_same(skip_a.as_shape())
                    || skip_b.is_some_and(|sb| e.as_shape().is_same(sb.as_shape()))
                    || brep_tool::degenerated(&e);
                if !is_skip {
                    let (v0, v1) = top_exp::vertices(&e, false);
                    let q0 = brep_tool::pnt(&v0);
                    let q1 = brep_tool::pnt(&v1);
                    if q0.distance(corner) < 1e-3 {
                        return Some((e, v1, true));
                    }
                    if q1.distance(corner) < 1e-3 {
                        return Some((e, v0, false));
                    }
                }
            }
            ex.next();
        }
        None
    };

    let (v_start_corner, p_start) = seg_starts[0].clone();
    let (v_end_corner, p_end) = seg_ends[m - 1].clone();

    let (Some((e1_0, v1_0_far, e1_0_c_is_v0)), Some((e2_0, v2_0_far, e2_0_c_is_v0))) = (
        find_end_edge_on_face(&f1, &p_start, &segments[0].edge, None),
        find_end_edge_on_face(&f2_list[0], &p_start, &segments[0].edge, Some(&e_seams[0].0)),
    ) else {
        return Ok(None);
    };
    let (Some((e1_1, v1_1_far, e1_1_c_is_v0)), Some((e2_1, v2_1_far, e2_1_c_is_v0))) = (
        find_end_edge_on_face(&f1, &p_end, &segments[m - 1].edge, None),
        find_end_edge_on_face(
            &f2_list[m - 1],
            &p_end,
            &segments[m - 1].edge,
            Some(&e_seams[m - 2].0),
        ),
    ) else {
        return Ok(None);
    };

    let (Some(fs_a), Some(fs_b)) = (
        find_other_face_of_edge(&e1_0, &f1),
        find_other_face_of_edge(&e2_0, &f2_list[0]),
    ) else {
        return Ok(None);
    };
    let (Some(fe_a), Some(fe_b)) = (
        find_other_face_of_edge(&e1_1, &f1),
        find_other_face_of_edge(&e2_1, &f2_list[m - 1]),
    ) else {
        return Ok(None);
    };

    let face_plane_geom = |f: &Face| -> Option<(Pnt, Vec3)> {
        let (Some(s_arc), loc) = brep_tool::surface(f) else {
            return None;
        };
        let Surface::Plane(pln) = s_arc.as_ref() else {
            return None;
        };
        let mut p = *pln;
        if !loc.is_identity() {
            let _ = occt_geom::GeomSurface::transform(&mut p, loc.transformation());
        }
        Some((*p.location(), Vec3::from_dir(p.axis().direction())))
    };

    let (Some((o_start, n_start)), Some((o_sb, n_sb))) =
        (face_plane_geom(&fs_a), face_plane_geom(&fs_b))
    else {
        return Ok(None);
    };
    let (Some((o_end, n_end)), Some((o_eb, n_eb))) =
        (face_plane_geom(&fe_a), face_plane_geom(&fe_b))
    else {
        return Ok(None);
    };
    if n_start.dot(&n_sb).abs() < 1.0 - 1e-4
        || Vec3::from_points(&o_start, &o_sb).dot(&n_start).abs() > 1e-3
    {
        return Ok(None);
    }
    if n_end.dot(&n_eb).abs() < 1.0 - 1e-4
        || Vec3::from_points(&o_end, &o_eb).dot(&n_end).abs() > 1e-3
    {
        return Ok(None);
    }

    let s_ball = if is_convex { -1.0 } else { 1.0 };

    // Exact circular arc point from P2 (v=0) to P1 (v=1) centered at C with radius r.
    let eval_arc = |c: Pnt, n2: Vec3, v: f64| -> Result<Pnt> {
        let u2 = n2.scaled(-s_ball);
        let u1 = n1.scaled(-s_ball);
        let cos_phi = u2.dot(&u1).clamp(-1.0 + 1e-12, 1.0 - 1e-12);
        let phi = cos_phi.acos();
        let u_perp = u1.subtracted(&u2.scaled(cos_phi)).normalized()?;
        let ang = v * phi;
        Ok(c.translated(
            &u2.scaled(r * ang.cos())
                .added(&u_perp.scaled(r * ang.sin())),
        ))
    };

    // Precompute exact geometric descriptors for every segment k = 0..m.
    enum SegGeom {
        Plane {
            n2: Vec3,
            c_base: Pnt,
            l_dir: Vec3,
        },
        Cylinder {
            o_c: Pnt,
            ax_c: Vec3,
            x_c: Vec3,
            y_c: Vec3,
            r_c: f64,
            cyl_out: f64,
            r_off: f64,
            ax_dot_n1: f64,
            th_start: f64,
            th_end: f64,
        },
    }

    let mut seg_geoms: Vec<SegGeom> = Vec::with_capacity(m);
    for k in 0..m {
        match s2_arcs[k].as_ref() {
            Surface::Plane(pln2) => {
                let o2 = *pln2.location();
                let p2_dir_sign = if pln2.position().direct() { 1.0 } else { -1.0 };
                let n2 =
                    Vec3::from_dir(pln2.axis().direction()).scaled(segments[k].s2_out * p2_dir_sign);
                let mut l_dir = n1.crossed(&n2).normalized()?;
                if l_dir.dot(&Vec3::from_points(&seg_starts[k].1, &seg_ends[k].1)) < 0.0 {
                    l_dir = l_dir.reversed();
                }
                let nd = n1.dot(&n2);
                let denom = 1.0 - nd * nd;
                if denom < 1e-8 {
                    return Ok(None);
                }
                let d1_off = n1.x() * o1.x() + n1.y() * o1.y() + n1.z() * o1.z() + s_ball * r;
                let d2_off = n2.x() * o2.x() + n2.y() * o2.y() + n2.z() * o2.z() + s_ball * r;
                let a = (d1_off - nd * d2_off) / denom;
                let b = (d2_off - nd * d1_off) / denom;
                let c0 = Pnt::new(
                    a * n1.x() + b * n2.x(),
                    a * n1.y() + b * n2.y(),
                    a * n1.z() + b * n2.z(),
                );
                // Shift c0 along l_dir to be near seg_starts[k].1 for good conditioning.
                let t_shift = Vec3::from_points(&c0, &seg_starts[k].1).dot(&l_dir);
                let c_base = c0.translated(&l_dir.scaled(t_shift));
                seg_geoms.push(SegGeom::Plane { n2, c_base, l_dir });
            }
            Surface::Cylinder(cyl) => {
                let o_c = *cyl.location();
                let ax_c = Vec3::from_dir(cyl.axis().direction());
                let x_c = Vec3::from_dir(cyl.position().x_direction());
                let y_c = Vec3::from_dir(cyl.position().y_direction());
                let r_c = cyl.radius();
                let cyl_dir_sign = if cyl.position().direct() { 1.0 } else { -1.0 };
                let cyl_out = segments[k].s2_out * cyl_dir_sign;
                let r_off = r_c + s_ball * cyl_out * r;
                let ax_dot_n1 = ax_c.dot(&n1);
                if r_off <= 1e-6 || ax_dot_n1.abs() < 1e-4 {
                    return Ok(None);
                }
                let (th_s, _) = elslib::cylinder_parameters(cyl.position(), r_c, &seg_starts[k].1);
                let bac = BRepAdaptorCurve::new(&segments[k].edge)?;
                let p_mid = bac.d0(0.5 * (bac.first_parameter() + bac.last_parameter()))?;
                let (mut th_m, _) = elslib::cylinder_parameters(cyl.position(), r_c, &p_mid);
                let (mut th_e, _) = elslib::cylinder_parameters(cyl.position(), r_c, &seg_ends[k].1);
                while th_m - th_s > PI {
                    th_m -= 2.0 * PI;
                }
                while th_m - th_s < -PI {
                    th_m += 2.0 * PI;
                }
                while th_e - th_m > PI {
                    th_e -= 2.0 * PI;
                }
                while th_e - th_m < -PI {
                    th_e += 2.0 * PI;
                }
                if (th_e - th_s).abs() < 1e-6 {
                    return Ok(None);
                }
                seg_geoms.push(SegGeom::Cylinder {
                    o_c,
                    ax_c,
                    x_c,
                    y_c,
                    r_c,
                    cyl_out,
                    r_off,
                    ax_dot_n1,
                    th_start: th_s,
                    th_end: th_e,
                });
            }
            _ => return Ok(None),
        }
    }

    let eval_cyl_station = |g: &SegGeom, th: f64| -> (Pnt, Vec3, Pnt, Pnt) {
        let SegGeom::Cylinder {
            o_c,
            ax_c,
            x_c,
            y_c,
            r_c,
            cyl_out,
            r_off,
            ax_dot_n1,
            ..
        } = *g
        else {
            unreachable!();
        };
        let u_rad = x_c.scaled(th.cos()).added(&y_c.scaled(th.sin()));
        let n2 = u_rad.scaled(cyl_out);
        let p_ring = o_c.translated(&u_rad.scaled(r_off));
        let z = (s_ball * r - Vec3::from_points(&o1, &p_ring).dot(&n1)) / ax_dot_n1;
        let c = p_ring.translated(&ax_c.scaled(z));
        let p1 = c.translated(&n1.scaled(-s_ball * r));
        let p2 = o_c
            .translated(&u_rad.scaled(r_c))
            .translated(&ax_c.scaled(z));
        (c, n2, p1, p2)
    };

    // Compute exact ball center `c_junc[k]` at each interior junction k = 0..m-1.
    let mut c_junc: Vec<Pnt> = Vec::with_capacity(m - 1);
    for k in 0..m - 1 {
        let (cj, p2j) = match (&seg_geoms[k], &seg_geoms[k + 1]) {
            (g @ SegGeom::Cylinder { th_end, .. }, _) => {
                let (c, _, _, p2) = eval_cyl_station(g, *th_end);
                (c, p2)
            }
            (_, g @ SegGeom::Cylinder { th_start, .. }) => {
                let (c, _, _, p2) = eval_cyl_station(g, *th_start);
                (c, p2)
            }
            (SegGeom::Plane { n2, c_base, l_dir }, SegGeom::Plane { .. }) => {
                let t = Vec3::from_points(c_base, &seg_ends[k].1).dot(l_dir);
                let c = c_base.translated(&l_dir.scaled(t));
                let p2 = c.translated(&n2.scaled(-s_ball * r));
                (c, p2)
            }
        };
        // Verify P2_junc lies accurately on the shared seam edge e_seams[k]!
        let (Some(sc3), sloc, st0, st1) = brep_tool::curve(&e_seams[k].0) else {
            return Ok(None);
        };
        let sc_world = if sloc.is_identity() {
            sc3
        } else {
            Arc::new(sc3.transformed(sloc.transformation())?)
        };
        let Some((_, dist_seam)) =
            project_pnt_on_curve_range(sc_world.as_ref(), st0, st1, &p2j)
        else {
            return Ok(None);
        };
        if dist_seam > 5e-3 {
            return Ok(None);
        }
        c_junc.push(cj);
    }

    // Build exact BSplineSurface for every segment k = 0..m with shared v_j = j / (n_v - 1)!
    let n_u = 17usize;
    let n_v = 17usize;
    let mut blend_surfs: Vec<BSplineSurface> = Vec::with_capacity(m);
    for k in 0..m {
        let mut grid: Vec<Vec<[f64; 3]>> = vec![vec![[0.0; 3]; n_v]; n_u];
        match &seg_geoms[k] {
            SegGeom::Plane { n2, c_base, l_dir } => {
                let mut t_lo = vec![0.0; n_v];
                let mut t_hi = vec![0.0; n_v];
                for j in 0..n_v {
                    let v = j as f64 / (n_v - 1) as f64;
                    let q0 = eval_arc(*c_base, *n2, v)?;
                    t_lo[j] = if k == 0 {
                        let den = l_dir.dot(&n_start);
                        if den.abs() < 1e-6 {
                            return Ok(None);
                        }
                        -Vec3::from_points(&o_start, &q0).dot(&n_start) / den
                    } else {
                        Vec3::from_points(c_base, &c_junc[k - 1]).dot(l_dir)
                    };
                    t_hi[j] = if k == m - 1 {
                        let den = l_dir.dot(&n_end);
                        if den.abs() < 1e-6 {
                            return Ok(None);
                        }
                        -Vec3::from_points(&o_end, &q0).dot(&n_end) / den
                    } else {
                        Vec3::from_points(c_base, &c_junc[k]).dot(l_dir)
                    };
                    if t_hi[j] <= t_lo[j] + 1e-6 {
                        return Ok(None);
                    }
                }
                for i in 0..n_u {
                    let w = i as f64 / (n_u - 1) as f64;
                    for j in 0..n_v {
                        let v = j as f64 / (n_v - 1) as f64;
                        let t = (1.0 - w) * t_lo[j] + w * t_hi[j];
                        let p = eval_arc(c_base.translated(&l_dir.scaled(t)), *n2, v)?;
                        grid[i][j] = [p.x(), p.y(), p.z()];
                    }
                }
            }
            g @ SegGeom::Cylinder { th_start, th_end, .. } => {
                for i in 0..n_u {
                    let w = i as f64 / (n_u - 1) as f64;
                    let th = th_start + w * (th_end - th_start);
                    let (c, n2, _, _) = eval_cyl_station(g, th);
                    for j in 0..n_v {
                        let v = j as f64 / (n_v - 1) as f64;
                        let p = eval_arc(c, n2, v)?;
                        grid[i][j] = [p.x(), p.y(), p.z()];
                    }
                }
            }
        }
        let bs = points_to_bspline_surface::interpolate(
            &grid,
            ParametrizationType::IsoParametric,
            false,
        )
        .map_err(|e| Error::Message(e.to_string()))?;
        blend_surfs.push(bs);
    }

    // Create vertices along F1 (vp1[0..=m]) and F2 (vp2[0..=m]).
    let bb = BRepBuilder;
    let mut vp1: Vec<Vertex> = Vec::with_capacity(m + 1);
    let mut vp2: Vec<Vertex> = Vec::with_capacity(m + 1);
    for k in 0..=m {
        let (p2, p1) = if k < m {
            let (u0, _, v0, v1) = blend_surfs[k].bounds();
            (blend_surfs[k].d0(u0, v0)?, blend_surfs[k].d0(u0, v1)?)
        } else {
            let (_, u1, v0, v1) = blend_surfs[m - 1].bounds();
            (blend_surfs[m - 1].d0(u1, v0)?, blend_surfs[m - 1].d0(u1, v1)?)
        };
        vp2.push(bb.make_vertex(&p2, TOL));
        vp1.push(bb.make_vertex(&p1, TOL));
    }

    // Build blend boundary edges `e_p2[0..m]`, `e_p1[0..m]`, `e_cross[0..=m]`.
    let mut e_p2: Vec<Edge> = Vec::with_capacity(m);
    let mut e_p1: Vec<Edge> = Vec::with_capacity(m);
    let mut e_cross: Vec<Edge> = Vec::with_capacity(m + 1);
    for k in 0..m {
        let (u0, u1, v0, v1) = blend_surfs[k].bounds();
        e_p2.push(make_curve_edge(
            Arc::new(blend_surfs[k].v_iso(v0)?),
            &vp2[k],
            &vp2[k + 1],
            u0,
            u1,
        )?);
        e_p1.push(make_curve_edge(
            Arc::new(blend_surfs[k].v_iso(v1)?),
            &vp1[k],
            &vp1[k + 1],
            u0,
            u1,
        )?);
        if k == 0 {
            e_cross.push(make_curve_edge(
                Arc::new(blend_surfs[0].u_iso(u0)?),
                &vp2[0],
                &vp1[0],
                v0,
                v1,
            )?);
        }
        e_cross.push(make_curve_edge(
            Arc::new(blend_surfs[k].u_iso(u1)?),
            &vp2[k + 1],
            &vp1[k + 1],
            v0,
            v1,
        )?);
    }

    // Retrim end edges and interior seam edges.
    let e1_0_new = retrim_general_edge(&e1_0, &v1_0_far, &vp1[0], e1_0_c_is_v0)?;
    let e1_1_new = retrim_general_edge(&e1_1, &v1_1_far, &vp1[m], e1_1_c_is_v0)?;
    let e2_0_new = retrim_general_edge(&e2_0, &v2_0_far, &vp2[0], e2_0_c_is_v0)?;
    let e2_1_new = retrim_general_edge(&e2_1, &v2_1_far, &vp2[m], e2_1_c_is_v0)?;

    let mut e_seams_new: Vec<Edge> = Vec::with_capacity(m - 1);
    for k in 0..m - 1 {
        e_seams_new.push(retrim_general_edge(
            &e_seams[k].0,
            &e_seams[k].1,
            &vp2[k + 1],
            e_seams[k].2,
        )?);
    }

    // General face rebuilder supporting 1-to-1 and 1-to-N edge replacements + arc bridges.
    let rebuild_face_multi = |old_f: &Face,
                              repls: &[(Edge, Vec<(Edge, bool)>)],
                              bridges: &[(&Edge, &Edge, &Edge)]|
     -> Result<Face> {
        let (Some(s_arc), _) = brep_tool::surface(old_f) else {
            return Err(Error::Construction("missing surface on face"));
        };
        let s_arc = canonical_right_handed_surface(s_arc);
        let old_ori = old_f.as_shape().orientation();
        let nf = bb.make_face(Some(s_arc.clone()), TOL);

        let pcurve_mid_u = |oe: &Edge| -> Option<f64> {
            let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(oe, old_f);
            pc_opt?.d0(0.5 * (fp + lp)).ok().map(|uv| uv.x())
        };

        let mut it_w = TIterator::new(old_f.as_shape(), false, false);
        while it_w.more() {
            let w_child = it_w.value();
            let w_ori = w_child.orientation();
            let mut old_edges = Vec::new();
            let mut it_e = TIterator::new(w_child, false, false);
            while it_e.more() {
                if let Ok(e) = to_edge(it_e.value()) {
                    old_edges.push(e);
                }
                it_e.next();
            }
            old_edges = in_wire_order(old_edges);

            let mut out_edges: Vec<(Edge, Option<Edge>)> = Vec::with_capacity(old_edges.len() + 4);
            for oe in &old_edges {
                if let Some((_, new_seq)) = repls
                    .iter()
                    .find(|(k, _)| k.as_shape().is_same(oe.as_shape()))
                {
                    let u_ref = pcurve_mid_u(oe);
                    let oe_rev = oe.as_shape().orientation() == Orientation::Reversed;
                    if oe_rev {
                        for (ne, flip) in new_seq.iter().rev() {
                            let eff_ori = if *flip {
                                Orientation::Forward
                            } else {
                                Orientation::Reversed
                            };
                            attach_accurate_pcurve_on_face(&bb, ne, &nf, s_arc.as_ref(), u_ref)?;
                            out_edges.push((ne.oriented(eff_ori), Some(oe.clone())));
                        }
                    } else {
                        for (ne, flip) in new_seq {
                            let eff_ori = if *flip {
                                Orientation::Reversed
                            } else {
                                Orientation::Forward
                            };
                            attach_accurate_pcurve_on_face(&bb, ne, &nf, s_arc.as_ref(), u_ref)?;
                            out_edges.push((ne.oriented(eff_ori), Some(oe.clone())));
                        }
                    }
                } else {
                    copy_edge_pcurves(&bb, oe, old_f, &nf)?;
                    out_edges.push((oe.clone(), Some(oe.clone())));
                }
            }

            for &(k_a, k_b, e_arc) in bridges {
                let idx_a = out_edges.iter().position(|(_, orig)| {
                    orig.as_ref()
                        .is_some_and(|o| o.as_shape().is_same(k_a.as_shape()))
                });
                let idx_b = out_edges.iter().position(|(_, orig)| {
                    orig.as_ref()
                        .is_some_and(|o| o.as_shape().is_same(k_b.as_shape()))
                });
                if let (Some(ia), Some(ib)) = (idx_a, idx_b) {
                    let n = out_edges.len();
                    let (va_arc, vb_arc) = top_exp::vertices(e_arc, false);
                    let pa_arc = brep_tool::pnt(&va_arc);
                    let pb_arc = brep_tool::pnt(&vb_arc);
                    let is_arc_pt =
                        |p: &Pnt| p.distance(&pa_arc) < 1e-3 || p.distance(&pb_arc) < 1e-3;
                    let insert_after = if (ia + 1) % n == ib {
                        ia
                    } else if (ib + 1) % n == ia {
                        ib
                    } else {
                        return Err(Error::Construction(
                            "end-face corner edges not adjacent in wire",
                        ));
                    };
                    let next_idx = (insert_after + 1) % n;
                    let (v_prev_s, v_prev_e) = top_exp::vertices(&out_edges[insert_after].0, true);
                    let (v_next_s, v_next_e) = top_exp::vertices(&out_edges[next_idx].0, true);
                    let p_prev_s = brep_tool::pnt(&v_prev_s);
                    let p_prev_e = brep_tool::pnt(&v_prev_e);
                    let p_next_s = brep_tool::pnt(&v_next_s);
                    let p_next_e = brep_tool::pnt(&v_next_e);
                    let (p_from, p_to) = if is_arc_pt(&p_prev_e) && is_arc_pt(&p_next_s) {
                        (p_prev_e, p_next_s)
                    } else if is_arc_pt(&p_prev_s) && is_arc_pt(&p_next_e) {
                        (p_next_e, p_prev_s)
                    } else {
                        return Err(Error::Construction("arc endpoint mismatch on end face"));
                    };
                    let arc_ori =
                        if pa_arc.distance(&p_from) < 1e-3 && pb_arc.distance(&p_to) < 1e-3 {
                            Orientation::Forward
                        } else if pb_arc.distance(&p_from) < 1e-3 && pa_arc.distance(&p_to) < 1e-3
                        {
                            Orientation::Reversed
                        } else {
                            return Err(Error::Construction("arc endpoint mismatch on end face"));
                        };
                    attach_accurate_pcurve_on_face(&bb, e_arc, &nf, s_arc.as_ref(), None)?;
                    out_edges.insert(insert_after + 1, (e_arc.oriented(arc_ori), None));
                }
            }

            let nw = bb.make_wire();
            for (oe, _) in &out_edges {
                bb.add(&nw, oe.as_shape())?;
            }
            nw.set_closed(true);
            bb.add(&nf, &nw.oriented(w_ori))?;
            it_w.next();
        }
        Ok(nf.oriented(old_ori))
    };

    // 1. Rebuild F1.
    let mut f1_repls: Vec<(Edge, Vec<(Edge, bool)>)> = Vec::with_capacity(m + 2);
    f1_repls.push((e1_0.clone(), vec![(e1_0_new.clone(), false)]));
    f1_repls.push((e1_1.clone(), vec![(e1_1_new.clone(), false)]));
    for k in 0..m {
        f1_repls.push((
            segments[k].edge.clone(),
            vec![(e_p1[k].clone(), segments[k].reversed)],
        ));
    }
    let f1_new = rebuild_face_multi(&f1, &f1_repls, &[])?;

    // 2. Rebuild each F2[k].
    let mut f2_new_list: Vec<Face> = Vec::with_capacity(m);
    for k in 0..m {
        let mut rps: Vec<(Edge, Vec<(Edge, bool)>)> = Vec::with_capacity(3);
        rps.push((
            segments[k].edge.clone(),
            vec![(e_p2[k].clone(), segments[k].reversed)],
        ));
        if k == 0 {
            rps.push((e2_0.clone(), vec![(e2_0_new.clone(), false)]));
        } else {
            rps.push((e_seams[k - 1].0.clone(), vec![(e_seams_new[k - 1].clone(), false)]));
        }
        if k == m - 1 {
            rps.push((e2_1.clone(), vec![(e2_1_new.clone(), false)]));
        } else {
            rps.push((e_seams[k].0.clone(), vec![(e_seams_new[k].clone(), false)]));
        }
        f2_new_list.push(rebuild_face_multi(&f2_list[k], &rps, &[])?);
    }

    // 3. Build the m blend faces, oriented opposite to f1_new along e_p1[k].
    let mut blend_faces: Vec<Face> = Vec::with_capacity(m);
    for k in 0..m {
        let (u0, u1, v0, v1) = blend_surfs[k].bounds();
        let fb_raw = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(blend_surfs[k].clone())),
            &e_p2[k],
            &e_cross[k + 1],
            &e_p1[k],
            &e_cross[k],
            u0,
            u1,
            v0,
            v1,
        )?;
        let mut eff_p1 = Orientation::Forward;
        let mut ex = Explorer::find(f1_new.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            if ex.current().is_same(e_p1[k].as_shape()) {
                eff_p1 = ex.current().orientation();
                break;
            }
            ex.next();
        }
        blend_faces.push(fix_cap_face_orientation(fb_raw, &e_p1[k], eff_p1.reverse()));
    }

    // 4. Accumulate edits for end cap face(s) (supporting both merged and split coplanar caps!).
    struct CapFaceEdit<'a> {
        face: Face,
        repls: Vec<(Edge, Vec<(Edge, bool)>)>,
        bridges: Vec<(&'a Edge, &'a Edge, &'a Edge)>,
    }
    let mut cap_edits: Vec<CapFaceEdit> = Vec::new();
    let mut extra_wedge_faces: Vec<Face> = Vec::new();

    fn get_or_add_cap<'a>(cap_edits: &mut Vec<CapFaceEdit<'a>>, f: &Face) -> usize {
        if let Some(pos) = cap_edits
            .iter()
            .position(|c| c.face.as_shape().is_same(f.as_shape()))
        {
            pos
        } else {
            cap_edits.push(CapFaceEdit {
                face: f.clone(),
                repls: Vec::new(),
                bridges: Vec::new(),
            });
            cap_edits.len() - 1
        }
    }

    let build_wedge_face = |cap_plane_face: &Face,
                            e1_stub: &Edge,
                            e2_stub: &Edge,
                            e_arc: &Edge,
                            blend_f: &Face|
     -> Result<Face> {
        let (Some(s_cap), _) = brep_tool::surface(cap_plane_face) else {
            return Err(Error::Construction("missing surface on cap face"));
        };
        // Find effective orientation of e_arc in blend_f; wedge must traverse e_arc OPPOSITELY!
        let mut eff_arc_in_blend = Orientation::Forward;
        let mut ex = Explorer::find(blend_f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            if ex.current().is_same(e_arc.as_shape()) {
                eff_arc_in_blend = ex.current().orientation();
                break;
            }
            ex.next();
        }
        let want_arc_ori = eff_arc_in_blend.reverse();
        let e_arc_o = e_arc.oriented(want_arc_ori);
        let (va_s, va_e) = top_exp::vertices(&e_arc_o, true);
        let pa_s = brep_tool::pnt(&va_s);
        let pa_e = brep_tool::pnt(&va_e);

        // Order e1_stub and e2_stub to chain pa_e -> corner -> pa_s!
        let mut chain_rem: Vec<Edge> = Vec::with_capacity(2);
        let mut cur_p = pa_e;
        let cands = [e1_stub, e2_stub];
        let mut used_c = [false, false];
        for _ in 0..2 {
            let mut picked = false;
            for (ci, &ce) in cands.iter().enumerate() {
                if used_c[ci] {
                    continue;
                }
                let (v0, v1) = top_exp::vertices(ce, false);
                if brep_tool::pnt(&v0).distance(&cur_p) < 1e-3 {
                    used_c[ci] = true;
                    chain_rem.push(ce.oriented(Orientation::Forward));
                    cur_p = brep_tool::pnt(&v1);
                    picked = true;
                    break;
                } else if brep_tool::pnt(&v1).distance(&cur_p) < 1e-3 {
                    used_c[ci] = true;
                    chain_rem.push(ce.oriented(Orientation::Reversed));
                    cur_p = brep_tool::pnt(&v0);
                    picked = true;
                    break;
                }
            }
            if !picked {
                return Err(Error::Construction("failed to chain cap wedge edges"));
            }
        }
        if cur_p.distance(&pa_s) > 1e-3 {
            return Err(Error::Construction("cap wedge loop did not close"));
        }

        let s_cap = canonical_right_handed_surface(s_cap);
        let nf = bb.make_face(Some(s_cap.clone()), TOL);
        attach_accurate_pcurve_on_face(&bb, e_arc, &nf, s_cap.as_ref(), None)?;
        attach_accurate_pcurve_on_face(&bb, e1_stub, &nf, s_cap.as_ref(), None)?;
        attach_accurate_pcurve_on_face(&bb, e2_stub, &nf, s_cap.as_ref(), None)?;
        let nw = bb.make_wire();
        bb.add(&nw, e_arc_o.as_shape())?;
        for ce in &chain_rem {
            bb.add(&nw, ce.as_shape())?;
        }
        nw.set_closed(true);

        // Ensure outer wire is CCW in `s_cap` UV space (BRepCheck requirement!), while keeping
        // the effective orientation of `e_arc` in the returned face equal to `want_arc_ori`!
        let mut need_flip = false;
        if let Surface::Plane(pln_cap) = s_cap.as_ref() {
            let pos = pln_cap.position();
            let uv_of = |p: &Pnt| {
                let (u, v) = elslib::plane_parameters(pos, p);
                (u, v)
            };
            let mut poly_uv: Vec<(f64, f64)> = Vec::new();
            // Sample e_arc_o (including midpoint) and the 2 stub edges in traversal order.
            let arc_mid = BRepAdaptorCurve::new(&e_arc_o)
                .ok()
                .and_then(|c| c.d0(0.5 * (c.first_parameter() + c.last_parameter())).ok());
            poly_uv.push(uv_of(&pa_s));
            if let Some(pm) = arc_mid {
                poly_uv.push(uv_of(&pm));
            }
            poly_uv.push(uv_of(&pa_e));
            let (_, vc0) = top_exp::vertices(&chain_rem[0], true);
            poly_uv.push(uv_of(&brep_tool::pnt(&vc0)));
            let mut sa2 = 0.0;
            for i in 0..poly_uv.len() {
                let (x0, y0) = poly_uv[i];
                let (x1, y1) = poly_uv[(i + 1) % poly_uv.len()];
                sa2 += x0 * y1 - x1 * y0;
            }
            if sa2 < 0.0 {
                need_flip = true;
            }
        }
        if need_flip {
            bb.add(&nf, &nw.oriented(Orientation::Reversed))?;
            Ok(nf.oriented(Orientation::Reversed))
        } else {
            bb.add(&nf, &nw)?;
            Ok(nf)
        }
    };

    // Start cap end:
    if fs_a.as_shape().is_same(fs_b.as_shape()) {
        let ci = get_or_add_cap(&mut cap_edits, &fs_a);
        cap_edits[ci]
            .repls
            .push((e1_0.clone(), vec![(e1_0_new.clone(), false)]));
        cap_edits[ci]
            .repls
            .push((e2_0.clone(), vec![(e2_0_new.clone(), false)]));
        cap_edits[ci].bridges.push((&e1_0, &e2_0, &e_cross[0]));
    } else {
        let e1_0_stub = retrim_general_edge(&e1_0, &v_start_corner, &vp1[0], !e1_0_c_is_v0)?;
        let e2_0_stub = retrim_general_edge(&e2_0, &v_start_corner, &vp2[0], !e2_0_c_is_v0)?;
        let seq1 = if e1_0_c_is_v0 {
            vec![(e1_0_stub.clone(), false), (e1_0_new.clone(), false)]
        } else {
            vec![(e1_0_new.clone(), false), (e1_0_stub.clone(), false)]
        };
        let seq2 = if e2_0_c_is_v0 {
            vec![(e2_0_stub.clone(), false), (e2_0_new.clone(), false)]
        } else {
            vec![(e2_0_new.clone(), false), (e2_0_stub.clone(), false)]
        };
        let ci_a = get_or_add_cap(&mut cap_edits, &fs_a);
        cap_edits[ci_a].repls.push((e1_0.clone(), seq1));
        let ci_b = get_or_add_cap(&mut cap_edits, &fs_b);
        cap_edits[ci_b].repls.push((e2_0.clone(), seq2));
        extra_wedge_faces.push(build_wedge_face(
            &fs_a,
            &e1_0_stub,
            &e2_0_stub,
            &e_cross[0],
            &blend_faces[0],
        )?);
    }

    // End cap end:
    if fe_a.as_shape().is_same(fe_b.as_shape()) {
        let ci = get_or_add_cap(&mut cap_edits, &fe_a);
        cap_edits[ci]
            .repls
            .push((e1_1.clone(), vec![(e1_1_new.clone(), false)]));
        cap_edits[ci]
            .repls
            .push((e2_1.clone(), vec![(e2_1_new.clone(), false)]));
        cap_edits[ci].bridges.push((&e1_1, &e2_1, &e_cross[m]));
    } else {
        let e1_1_stub = retrim_general_edge(&e1_1, &v_end_corner, &vp1[m], !e1_1_c_is_v0)?;
        let e2_1_stub = retrim_general_edge(&e2_1, &v_end_corner, &vp2[m], !e2_1_c_is_v0)?;
        let seq1 = if e1_1_c_is_v0 {
            vec![(e1_1_stub.clone(), false), (e1_1_new.clone(), false)]
        } else {
            vec![(e1_1_new.clone(), false), (e1_1_stub.clone(), false)]
        };
        let seq2 = if e2_1_c_is_v0 {
            vec![(e2_1_stub.clone(), false), (e2_1_new.clone(), false)]
        } else {
            vec![(e2_1_new.clone(), false), (e2_1_stub.clone(), false)]
        };
        let ci_a = get_or_add_cap(&mut cap_edits, &fe_a);
        cap_edits[ci_a].repls.push((e1_1.clone(), seq1));
        let ci_b = get_or_add_cap(&mut cap_edits, &fe_b);
        cap_edits[ci_b].repls.push((e2_1.clone(), seq2));
        extra_wedge_faces.push(build_wedge_face(
            &fe_a,
            &e1_1_stub,
            &e2_1_stub,
            &e_cross[m],
            &blend_faces[m - 1],
        )?);
    }

    let mut rebuilt_caps: Vec<(Face, Face)> = Vec::with_capacity(cap_edits.len());
    for ce in &cap_edits {
        let nf = rebuild_face_multi(&ce.face, &ce.repls, &ce.bridges)?;
        rebuilt_caps.push((ce.face.clone(), nf));
    }

    // 5. Assemble the updated solid!
    let mut replacements: Vec<(Face, Face)> = Vec::with_capacity(1 + m + rebuilt_caps.len());
    replacements.push((f1.clone(), f1_new));
    for k in 0..m {
        replacements.push((f2_list[k].clone(), f2_new_list[k].clone()));
    }
    for (of, nf) in rebuilt_caps {
        replacements.push((of, nf));
    }

    let mut final_faces: Vec<Face> =
        Vec::with_capacity(all_faces.len() + blend_faces.len() + extra_wedge_faces.len());
    for sf in &all_faces {
        if let Some((_, nf)) = replacements
            .iter()
            .find(|(of, _)| sf.as_shape().is_same(of.as_shape()))
        {
            final_faces.push(nf.clone());
        } else {
            final_faces.push(sf.clone());
        }
    }
    for bf in &blend_faces {
        final_faces.push(bf.clone());
    }
    for wf in &extra_wedge_faces {
        final_faces.push(wf.clone());
    }

    let (solid, flipped) = assemble_positive_solid(&final_faces)?;
    let blends: Vec<Shape> = blend_faces
        .into_iter()
        .map(|bf| {
            if flipped {
                bf.as_shape().reversed()
            } else {
                bf.as_shape().clone()
            }
        })
        .collect();
    let mod_pairs: Vec<(Shape, Shape)> = replacements
        .into_iter()
        .map(|(of, nf)| (of.as_shape().clone(), nf.as_shape().clone()))
        .collect();
    Ok(Some((solid, blends, mod_pairs)))
}

/// One cross-section station for a 3D curved sharp rim-riding (`SurfRst`) fillet tool solid.
///
/// The 4-corner cross-section loop runs:
/// `p_keep ->(circular arc of radius r around center) q_short -> b_e -> b_keep -> p_keep`.
#[derive(Clone, Debug)]
pub(crate) struct RimRideStation {
    pub p_keep: Pnt,
    pub q_short: Pnt,
    pub center: Pnt,
    pub b_keep: Pnt,
    pub b_e: Pnt,
    pub radius: f64,
}

/// Closed-form 3D `SurfRst` rolling-ball station: finds the ball of radius `r` tangent to a plane
/// `(p_ref, n_k)` on its `c_sign * n_k` side AND riding a 3D sharp rim curve at point `q` with
/// unit tangent `t_hat` (so `(C - q) · t_hat == 0` and `|C - q| == r`), picking the branch on
/// the `c_sign * n_wall` side of the wall.
///
/// Returns `(center, p_keep)` where `p_keep` is the contact point on the plane.
pub(crate) fn solve_plane_curve_ball_station(
    p_ref: &Pnt,
    n_k: &Vec3,
    n_wall: &Vec3,
    c_sign: f64,
    r: f64,
    q: &Pnt,
    t_hat: &Vec3,
) -> Option<(Pnt, Pnt)> {
    let a12 = n_k.dot(t_hat);
    let det = 1.0 - a12 * a12;
    if det <= 1e-6 {
        return None;
    }
    let b1 = c_sign * r - Vec3::from_points(p_ref, q).dot(n_k);
    let delta = n_k.subtracted(&t_hat.scaled(a12)).scaled(b1 / det);
    let rad2 = r * r - delta.square_magnitude();
    if rad2 <= 1e-12 * r * r {
        return None;
    }
    let d_hat = n_k.crossed(t_hat).normalized().ok()?;
    let side_sign = if c_sign * d_hat.dot(n_wall) >= 0.0 {
        1.0
    } else {
        -1.0
    };
    let center = q
        .translated(&delta)
        .translated(&d_hat.scaled(side_sign * rad2.sqrt()));
    let p_keep = center.translated(&n_k.scaled(-c_sign * r));
    Some((center, p_keep))
}

/// Build a clamped cubic `BSplineCurve` interpolating `pts[0..m]` (`m >= 5`) at integer knots `0..=m-1`.
fn make_clamped_rail_curve(pts: &[Pnt]) -> Result<BSplineCurve> {
    let m = pts.len();
    if m < 5 {
        return Err(Error::Construction("too few points for clamped rail curve"));
    }
    let n = m - 1;
    let rx: Vec<f64> = pts.iter().map(|p| p.x()).collect();
    let ry: Vec<f64> = pts.iter().map(|p| p.y()).collect();
    let rz: Vec<f64> = pts.iter().map(|p| p.z()).collect();
    let px = solve_clamped_cubic_bspline_1d(&rx);
    let py = solve_clamped_cubic_bspline_1d(&ry);
    let pz = solve_clamped_cubic_bspline_1d(&rz);
    let poles: Vec<Pnt> = px
        .into_iter()
        .zip(py)
        .zip(pz)
        .map(|((x, y), z)| Pnt::new(x, y, z))
        .collect();
    let knots: Vec<f64> = (0..=n).map(|i| i as f64).collect();
    let mut mults = vec![1i32; n + 1];
    mults[0] = 4;
    mults[n] = 4;
    Ok(BSplineCurve::new(poles, knots, mults, 3, false)?)
}

/// Build a planar end-cap face from 4 cyclic cross-section edges `[e0, e1, e2, e3]`.
fn make_planar_cap_face_4(
    bb: &BRepBuilder,
    origin: Pnt,
    cap_normal: Dir,
    edges_fwd: &[Edge; 4],
    use_reversed_loop: bool,
) -> Result<Face> {
    let pln = Pln::from_pnt_dir(origin, cap_normal);
    let pos = *pln.position();

    let sample_loop_area = |pos_check: &Ax3| -> f64 {
        let mut area = 0.0;
        for e in edges_fwd {
            let (v0, v1) = top_exp::vertices(e, false);
            let p0 = brep_tool::pnt(&v0);
            let p1 = brep_tool::pnt(&v1);
            let (u0, w0) = elslib::plane_parameters(pos_check, &p0);
            let (u1, w1) = elslib::plane_parameters(pos_check, &p1);
            area += u0 * w1 - u1 * w0;
        }
        if use_reversed_loop { -area } else { area }
    };

    let final_pos = if sample_loop_area(&pos) >= 0.0 {
        pos
    } else {
        let mut rev = pos;
        rev.y_reverse();
        rev.z_reverse();
        rev
    };

    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(final_pos))));
    let face = bb.make_face(Some(surf), TOL);
    let wire = bb.make_wire();
    if use_reversed_loop {
        for e in edges_fwd.iter().rev() {
            bb.add(&wire, &e.oriented(Orientation::Reversed))?;
        }
    } else {
        for e in edges_fwd {
            bb.add(&wire, &e.oriented(Orientation::Forward))?;
        }
    }
    wire.set_closed(true);
    bb.add(&face, &wire)?;

    for e in edges_fwd {
        let (c_opt, _, t1, t2) = brep_tool::curve(e);
        if let Some(c3) = c_opt {
            match c3.as_ref() {
                Curve::BSpline(bs) => {
                    let pc = project_bspline_to_plane_2d(bs, &final_pos)?;
                    bb.update_edge_pcurve_face(e, Some(pc), &face, TOL)?;
                    bb.same_parameter(e, true)?;
                    bb.same_range(e, true)?;
                }
                _ => {
                    let (v0, v1) = top_exp::vertices(e, false);
                    let (u0, w0) = elslib::plane_parameters(&final_pos, &brep_tool::pnt(&v0));
                    let (u1, w1) = elslib::plane_parameters(&final_pos, &brep_tool::pnt(&v1));
                    let pc = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                        vec![Pnt2d::new(u0, w0), Pnt2d::new(u1, w1)],
                        vec![t1, t2],
                        vec![2, 2],
                        1,
                        false,
                    )?));
                    bb.update_edge_pcurve_face(e, Some(pc), &face, TOL)?;
                    bb.same_parameter(e, true)?;
                    bb.same_range(e, true)?;
                }
            }
        }
    }
    Ok(face)
}

/// Build a single water-tight multi-piece tool solid from contiguous cross-section pieces
/// (e.g., `[plain_left, rim_ride, plain_right]` for open edges, or `[rim_ride_0, plain_0, ...]`
/// for closed axisymmetric rings).
///
/// Adjacent pieces must match at their shared junction station (`pieces[k].last() == pieces[k+1].first()`,
/// and `pieces.last().last() == pieces[0].first()` when `is_closed`).
///
/// Returns `(tool_solid, blend_faces)`.
pub(crate) fn build_curved_rim_riding_tool(
    pieces: &[Vec<RimRideStation>],
    is_closed: bool,
) -> Result<(Shape, Vec<Shape>)> {
    let n_pieces = pieces.len();
    if n_pieces == 0 || pieces.iter().any(|p| p.len() < 5) {
        return Err(Error::Construction("curved rim-riding piece has too few stations"));
    }

    let bb = BRepBuilder;
    let n_junc = if is_closed { n_pieces } else { n_pieces + 1 };

    // Build exact rational (3, 2) blend surface and 3 ruled backing surfaces per piece.
    struct PieceSurfs {
        blend: BSplineSurface,
        bk3: BSplineSurface, // q_short -> b_e
        bk2: BSplineSurface, // b_e -> b_keep
        bk1: BSplineSurface, // b_keep -> p_keep
        u0: f64,
        u1: f64,
    }
    let mut psurfs: Vec<PieceSurfs> = Vec::with_capacity(n_pieces);
    for piece in pieces {
        let mut secs = Vec::with_capacity(piece.len());
        let mut b_keeps = Vec::with_capacity(piece.len());
        let mut b_es = Vec::with_capacity(piece.len());
        for st in piece {
            let arc_pts = sample_slerp_arc(&st.p_keep, &st.q_short, &st.center, st.radius, 9)?;
            secs.push(CrossSection {
                e_pt: st.b_e,
                cap_pt: st.b_e,
                nplan: Vec3::new(0.0, 0.0, 1.0),
                p1: st.q_short,
                p2: st.p_keep,
                n1_perp: Vec3::new(1.0, 0.0, 0.0),
                n2_perp: Vec3::new(0.0, 1.0, 0.0),
                arc_pts,
                radius: st.radius,
            });
            b_keeps.push(st.b_keep);
            b_es.push(st.b_e);
        }
        let blend = build_clamped_blend_surface(&secs)?;
        let (u0, u1, _, _) = blend.bounds();
        let Curve::BSpline(c_pkeep) = blend.v_iso(0.0)? else {
            return Err(Error::Construction("expected BSpline v_iso(0)"));
        };
        let Curve::BSpline(c_qshort) = blend.v_iso(1.0)? else {
            return Err(Error::Construction("expected BSpline v_iso(1)"));
        };
        let c_bkeep = make_clamped_rail_curve(&b_keeps)?;
        let c_be = make_clamped_rail_curve(&b_es)?;

        let bk3 = make_ruled_surface(&c_qshort, &c_be)?;
        let bk2 = make_ruled_surface(&c_be, &c_bkeep)?;
        let bk1 = make_ruled_surface(&c_bkeep, &c_pkeep)?;
        psurfs.push(PieceSurfs { blend, bk3, bk2, bk1, u0, u1 });
    }

    // Shared vertices and cross-section edges at every junction `j in 0..n_junc`.
    let mut v_pk = Vec::with_capacity(n_junc);
    let mut v_qs = Vec::with_capacity(n_junc);
    let mut v_be = Vec::with_capacity(n_junc);
    let mut v_bk = Vec::with_capacity(n_junc);
    let mut e_arc = Vec::with_capacity(n_junc);
    let mut e_q_be = Vec::with_capacity(n_junc);
    let mut e_be_bk = Vec::with_capacity(n_junc);
    let mut e_bk_pk = Vec::with_capacity(n_junc);

    for j in 0..n_junc {
        let (ps, u_at) = if j < n_pieces {
            (&psurfs[j], psurfs[j].u0)
        } else {
            (&psurfs[n_pieces - 1], psurfs[n_pieces - 1].u1)
        };
        let p_pk = ps.blend.d0(u_at, 0.0)?;
        let p_qs = ps.blend.d0(u_at, 1.0)?;
        let p_be = ps.bk3.d0(u_at, 1.0)?;
        let p_bk = ps.bk2.d0(u_at, 1.0)?;
        let vp = bb.make_vertex(&p_pk, TOL);
        let vq = bb.make_vertex(&p_qs, TOL);
        let ve = bb.make_vertex(&p_be, TOL);
        let vb = bb.make_vertex(&p_bk, TOL);

        let ea = make_curve_edge(Arc::new(ps.blend.u_iso(u_at)?), &vp, &vq, 0.0, 1.0)?;
        let eqe = make_curve_edge(Arc::new(ps.bk3.u_iso(u_at)?), &vq, &ve, 0.0, 1.0)?;
        let eeb = make_curve_edge(Arc::new(ps.bk2.u_iso(u_at)?), &ve, &vb, 0.0, 1.0)?;
        let ebp = make_curve_edge(Arc::new(ps.bk1.u_iso(u_at)?), &vb, &vp, 0.0, 1.0)?;

        v_pk.push(vp);
        v_qs.push(vq);
        v_be.push(ve);
        v_bk.push(vb);
        e_arc.push(ea);
        e_q_be.push(eqe);
        e_be_bk.push(eeb);
        e_bk_pk.push(ebp);
    }

    let mut all_faces: Vec<Face> = Vec::with_capacity(4 * n_pieces + 2);
    let mut blend_faces: Vec<Face> = Vec::with_capacity(n_pieces);

    for k in 0..n_pieces {
        let kn = if is_closed { (k + 1) % n_pieces } else { k + 1 };
        let ps = &psurfs[k];
        let e_pk = make_curve_edge(Arc::new(ps.blend.v_iso(0.0)?), &v_pk[k], &v_pk[kn], ps.u0, ps.u1)?;
        let e_qs = make_curve_edge(Arc::new(ps.blend.v_iso(1.0)?), &v_qs[k], &v_qs[kn], ps.u0, ps.u1)?;
        let e_be = make_curve_edge(Arc::new(ps.bk3.v_iso(1.0)?), &v_be[k], &v_be[kn], ps.u0, ps.u1)?;
        let e_bk = make_curve_edge(Arc::new(ps.bk2.v_iso(1.0)?), &v_bk[k], &v_bk[kn], ps.u0, ps.u1)?;

        let f_blend = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(ps.blend.clone())),
            &e_pk,
            &e_arc[kn],
            &e_qs,
            &e_arc[k],
            ps.u0,
            ps.u1,
            0.0,
            1.0,
        )?;
        let f_bk3 = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(ps.bk3.clone())),
            &e_qs,
            &e_q_be[kn],
            &e_be,
            &e_q_be[k],
            ps.u0,
            ps.u1,
            0.0,
            1.0,
        )?;
        let f_bk2 = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(ps.bk2.clone())),
            &e_be,
            &e_be_bk[kn],
            &e_bk,
            &e_be_bk[k],
            ps.u0,
            ps.u1,
            0.0,
            1.0,
        )?;
        let f_bk1 = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(ps.bk1.clone())),
            &e_bk,
            &e_bk_pk[kn],
            &e_pk,
            &e_bk_pk[k],
            ps.u0,
            ps.u1,
            0.0,
            1.0,
        )?;

        blend_faces.push(f_blend.clone());
        all_faces.push(f_blend);
        all_faces.push(f_bk3);
        all_faces.push(f_bk2);
        all_faces.push(f_bk1);
    }

    if !is_closed {
        // Start cap at junction 0 (edges Forward so opposite to e_u0 Reversed on piece 0).
        let p0_pk = brep_tool::pnt(&v_pk[0]);
        let p0_qs = brep_tool::pnt(&v_qs[0]);
        let p0_be = brep_tool::pnt(&v_be[0]);
        let n0_vec = Vec3::from_points(&p0_pk, &p0_qs)
            .crossed(&Vec3::from_points(&p0_pk, &p0_be));
        let n0_dir = Dir::from_vec(n0_vec)?;
        let cap0_raw = make_planar_cap_face_4(
            &bb,
            p0_pk,
            n0_dir,
            &[
                e_arc[0].clone(),
                e_q_be[0].clone(),
                e_be_bk[0].clone(),
                e_bk_pk[0].clone(),
            ],
            false,
        )?;
        let cap0 = fix_cap_face_orientation(cap0_raw, &e_arc[0], Orientation::Forward);
        all_faces.push(cap0);

        // End cap at junction n_pieces (edges Reversed so opposite to e_u1 Forward on last piece).
        let pe_pk = brep_tool::pnt(&v_pk[n_pieces]);
        let pe_qs = brep_tool::pnt(&v_qs[n_pieces]);
        let pe_be = brep_tool::pnt(&v_be[n_pieces]);
        let ne_vec = Vec3::from_points(&pe_pk, &pe_qs)
            .crossed(&Vec3::from_points(&pe_pk, &pe_be));
        let ne_dir = Dir::from_vec(ne_vec)?;
        let cape_raw = make_planar_cap_face_4(
            &bb,
            pe_pk,
            ne_dir,
            &[
                e_arc[n_pieces].clone(),
                e_q_be[n_pieces].clone(),
                e_be_bk[n_pieces].clone(),
                e_bk_pk[n_pieces].clone(),
            ],
            true,
        )?;
        let cape = fix_cap_face_orientation(cape_raw, &e_arc[n_pieces], Orientation::Reversed);
        all_faces.push(cape);
    }

    let (solid, flipped) = assemble_positive_solid(&all_faces)?;
    let bfs: Vec<Shape> = blend_faces
        .into_iter()
        .map(|f| {
            if flipped {
                f.as_shape().reversed()
            } else {
                f.as_shape().clone()
            }
        })
        .collect();
    Ok((solid, bfs))
}

/// Build an oriented UV quad face on `surf` whose wire is strictly CCW in `(u, v)` (`u0 < u1`),
/// while preserving the canonical effective edge orientations in the shell
/// (`e_bot: F, e_right: F, e_top: R, e_left: R`) even when `v1 < v0`.
#[allow(clippy::too_many_arguments)]
fn make_uv_quad_face_oriented(
    bb: &BRepBuilder,
    surf: Arc<Surface>,
    e_bot: &Edge,
    e_right: &Edge,
    e_top: &Edge,
    e_left: &Edge,
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
    pc_left: Option<Arc<Curve2d>>,
    pc_right: Option<Arc<Curve2d>>,
) -> Result<Face> {
    let face = bb.make_face(Some(surf), TOL);
    let wire = bb.make_wire();
    if v1 >= v0 {
        bb.add(&wire, &e_bot.oriented(Orientation::Forward))?;
        bb.add(&wire, &e_right.oriented(Orientation::Forward))?;
        bb.add(&wire, &e_top.oriented(Orientation::Reversed))?;
        bb.add(&wire, &e_left.oriented(Orientation::Reversed))?;
    } else {
        bb.add(&wire, &e_bot.oriented(Orientation::Reversed))?;
        bb.add(&wire, &e_left.oriented(Orientation::Forward))?;
        bb.add(&wire, &e_top.oriented(Orientation::Forward))?;
        bb.add(&wire, &e_right.oriented(Orientation::Reversed))?;
    }
    wire.set_closed(true);
    bb.add(&face, &wire)?;

    attach_uv_line_pcurve(bb, e_bot, &face, Pnt2d::new(u0, v0), Pnt2d::new(u1, v0))?;
    if let Some(pc) = pc_right {
        bb.update_edge_pcurve_face(e_right, Some(pc), &face, TOL)?;
    } else {
        attach_uv_line_pcurve(bb, e_right, &face, Pnt2d::new(u1, v0), Pnt2d::new(u1, v1))?;
    }
    attach_uv_line_pcurve(bb, e_top, &face, Pnt2d::new(u0, v1), Pnt2d::new(u1, v1))?;
    if let Some(pc) = pc_left {
        bb.update_edge_pcurve_face(e_left, Some(pc), &face, TOL)?;
    } else {
        attach_uv_line_pcurve(bb, e_left, &face, Pnt2d::new(u0, v0), Pnt2d::new(u0, v1))?;
    }

    if v1 < v0 {
        Ok(to_face(&face.as_shape().reversed())?)
    } else {
        Ok(face)
    }
}

/// Build the exact 2D pcurve `(phi, v(t))` of a rational-NURBS quarter-circle meridian edge
/// `c_arc` (`t in [0, 1]`) on a `ToroidalSurface` centered at `c_torus` with axis `z_dir`,
/// radial unit vector `r_hat` at azimuth `phi`, major radius `r_maj`, from `v_start` to `v_end`.
fn torus_meridian_pcurve(
    c_arc: &Curve,
    c_torus: &Pnt,
    r_hat: &Vec3,
    z_v: &Vec3,
    r_maj: f64,
    phi: f64,
    v_start: f64,
    v_end: f64,
) -> Result<Arc<Curve2d>> {
    let n = 16usize;
    let mut vs = Vec::with_capacity(n + 1);
    for k in 0..=n {
        let t = k as f64 / n as f64;
        let p = c_arc.d0(t)?;
        let dv = Vec3::from_points(c_torus, &p);
        let dr = dv.dot(r_hat) - r_maj;
        let dz = dv.dot(z_v);
        let mut ang = dz.atan2(dr);
        let target = v_start + (v_end - v_start) * t;
        while ang - target > PI {
            ang -= 2.0 * PI;
        }
        while ang - target < -PI {
            ang += 2.0 * PI;
        }
        vs.push(ang);
    }
    vs[0] = v_start;
    vs[n] = v_end;
    let v_poles = solve_clamped_cubic_bspline_1d(&vs);
    let poles_2d: Vec<Pnt2d> = v_poles.into_iter().map(|vp| Pnt2d::new(phi, vp)).collect();
    let knots: Vec<f64> = (0..=n).map(|k| k as f64 / n as f64).collect();
    let mut mults = vec![1i32; n + 1];
    mults[0] = 4;
    mults[n] = 4;
    let c2d = BSplineCurve2d::new(poles_2d, knots, mults, 3, false)?;
    Ok(Arc::new(Curve2d::BSpline(c2d)))
}

/// Build a closed hybrid axisymmetric rim-riding tool solid combining:
/// - Exact rational `(3, 2)` `BSplineSurface` blend + ruled backing faces on each dipped rim-riding
///   arc `rides[i]` (`phi in [phi_a_i, phi_b_i]`), and
/// - Exact analytic `ToroidalSurface` (blend) + `ConicalSurface` (`bk3`) + `Plane` (`bk2`) +
///   `CylindricalSurface` (`bk1`) on every plain circular gap `[phi_b_i, phi_a_{i+1}]`.
///
/// Using exact analytic surfaces on the plain gaps eliminates BSpline tangency oscillation
/// against the cylindrical wall (`r = radius`) and planar floor (`z = 0`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn build_axisym_hybrid_rim_riding_tool(
    rides: &[Vec<RimRideStation>],
    plain_spans: &[(f64, f64)], // (phi_start, phi_end) in ascending order with phi_end > phi_start
    center: &Pnt,
    z_dir: &Dir,
    x_dir: &Dir,
    y_dir: &Dir,
    r_qs: f64,
    r_keep: f64,
    r_be: f64,
    z_qs: f64,
    z_m: f64,
    z_c: f64,
    r_fil: f64,
    v_pk: f64,
    v_qs: f64,
) -> Result<(Shape, Vec<Shape>)> {
    let n_arcs = rides.len();
    if n_arcs == 0 || plain_spans.len() != n_arcs || rides.iter().any(|p| p.len() < 5) {
        return Err(Error::Construction("invalid axisymmetric hybrid rim-riding inputs"));
    }

    let bb = BRepBuilder;
    let x_v = Vec3::from_dir(x_dir);
    let y_v = Vec3::from_dir(y_dir);
    let z_v = Vec3::from_dir(z_dir);

    // Build BSpline surfaces for every dipped rim-riding piece.
    struct RideSurfs {
        blend: BSplineSurface,
        bk3: BSplineSurface,
        bk2: BSplineSurface,
        bk1: BSplineSurface,
        u0: f64,
        u1: f64,
    }
    let mut rsurfs: Vec<RideSurfs> = Vec::with_capacity(n_arcs);
    for piece in rides {
        let mut secs = Vec::with_capacity(piece.len());
        let mut b_keeps = Vec::with_capacity(piece.len());
        let mut b_es = Vec::with_capacity(piece.len());
        for st in piece {
            let arc_pts = sample_slerp_arc(&st.p_keep, &st.q_short, &st.center, st.radius, 9)?;
            secs.push(CrossSection {
                e_pt: st.b_e,
                cap_pt: st.b_e,
                nplan: Vec3::new(0.0, 0.0, 1.0),
                p1: st.q_short,
                p2: st.p_keep,
                n1_perp: Vec3::new(1.0, 0.0, 0.0),
                n2_perp: Vec3::new(0.0, 1.0, 0.0),
                arc_pts,
                radius: st.radius,
            });
            b_keeps.push(st.b_keep);
            b_es.push(st.b_e);
        }
        let blend = build_clamped_blend_surface(&secs)?;
        let (u0, u1, _, _) = blend.bounds();
        let Curve::BSpline(c_pkeep) = blend.v_iso(0.0)? else {
            return Err(Error::Construction("expected BSpline v_iso(0)"));
        };
        let Curve::BSpline(c_qshort) = blend.v_iso(1.0)? else {
            return Err(Error::Construction("expected BSpline v_iso(1)"));
        };
        let c_bkeep = make_clamped_rail_curve(&b_keeps)?;
        let c_be = make_clamped_rail_curve(&b_es)?;
        let bk3 = make_ruled_surface(&c_qshort, &c_be)?;
        let bk2 = make_ruled_surface(&c_be, &c_bkeep)?;
        let bk1 = make_ruled_surface(&c_bkeep, &c_pkeep)?;
        rsurfs.push(RideSurfs { blend, bk3, bk2, bk1, u0, u1 });
    }

    // Junctions: 2 * n_arcs total.
    // Even junction `2*i`: start of `ride[i]` (and end of `plain[(i + n_arcs - 1) % n_arcs]`).
    // Odd junction `2*i + 1`: end of `ride[i]` (and start of `plain[i]`).
    let n_junc = 2 * n_arcs;
    let mut v_pk_j = Vec::with_capacity(n_junc);
    let mut v_qs_j = Vec::with_capacity(n_junc);
    let mut v_be_j = Vec::with_capacity(n_junc);
    let mut v_bk_j = Vec::with_capacity(n_junc);
    let mut e_arc_j = Vec::with_capacity(n_junc);
    let mut c_arc_j: Vec<Arc<Curve>> = Vec::with_capacity(n_junc);
    let mut e_q_be_j = Vec::with_capacity(n_junc);
    let mut e_be_bk_j = Vec::with_capacity(n_junc);
    let mut e_bk_pk_j = Vec::with_capacity(n_junc);

    for i in 0..n_arcs {
        let rs = &rsurfs[i];
        for &u_at in &[rs.u0, rs.u1] {
            let p_pk = rs.blend.d0(u_at, 0.0)?;
            let p_qs = rs.blend.d0(u_at, 1.0)?;
            let p_be = rs.bk3.d0(u_at, 1.0)?;
            let p_bk = rs.bk2.d0(u_at, 1.0)?;
            let vp = bb.make_vertex(&p_pk, TOL);
            let vq = bb.make_vertex(&p_qs, TOL);
            let ve = bb.make_vertex(&p_be, TOL);
            let vb = bb.make_vertex(&p_bk, TOL);

            let ca = Arc::new(rs.blend.u_iso(u_at)?);
            let ea = make_curve_edge(ca.clone(), &vp, &vq, 0.0, 1.0)?;
            let eqe = make_curve_edge(Arc::new(rs.bk3.u_iso(u_at)?), &vq, &ve, 0.0, 1.0)?;
            let eeb = make_curve_edge(Arc::new(rs.bk2.u_iso(u_at)?), &ve, &vb, 0.0, 1.0)?;
            let ebp = make_curve_edge(Arc::new(rs.bk1.u_iso(u_at)?), &vb, &vp, 0.0, 1.0)?;

            v_pk_j.push(vp);
            v_qs_j.push(vq);
            v_be_j.push(ve);
            v_bk_j.push(vb);
            c_arc_j.push(ca);
            e_arc_j.push(ea);
            e_q_be_j.push(eqe);
            e_be_bk_j.push(eeb);
            e_bk_pk_j.push(ebp);
        }
    }

    // Shared exact analytic surfaces for the plain segments.
    let c_torus = center.translated(&z_v.scaled(z_c));
    let torus_ax3 = Ax3::new(c_torus, *z_dir, *x_dir)?;
    let torus_surf = Arc::new(Surface::Torus(ToroidalSurface::new(torus_ax3, r_keep, r_fil)?));

    let dr_cone = r_be - r_qs;
    let dz_cone = z_m - z_qs;
    let cone_ang = (dr_cone / dz_cone).atan();
    let v_be_cone = dz_cone / cone_ang.cos();
    let cone_ax3 = Ax3::new(center.translated(&z_v.scaled(z_qs)), *z_dir, *x_dir)?;
    let cone_surf = Arc::new(Surface::Cone(ConicalSurface::new(cone_ax3, cone_ang, r_qs)?));

    let plane_zm_ax3 = Ax3::new(center.translated(&z_v.scaled(z_m)), *z_dir, *x_dir)?;
    let plane_zm_surf = Arc::new(Surface::Plane(Plane::new(plane_zm_ax3)));

    let cyl_ax3 = Ax3::new(*center, *z_dir, *x_dir)?;
    let cyl_surf = Arc::new(Surface::Cylinder(CylindricalSurface::new(cyl_ax3, r_keep)?));

    let c3_pk = Arc::new(Curve::Circle(Circle::new(Ax2::new(*center, *z_dir, *x_dir)?, r_keep)?));
    let c3_qs = Arc::new(Curve::Circle(Circle::new(
        Ax2::new(center.translated(&z_v.scaled(z_qs)), *z_dir, *x_dir)?,
        r_qs,
    )?));
    let c3_be = Arc::new(Curve::Circle(Circle::new(
        Ax2::new(center.translated(&z_v.scaled(z_m)), *z_dir, *x_dir)?,
        r_be,
    )?));
    let c3_bk = Arc::new(Curve::Circle(Circle::new(
        Ax2::new(center.translated(&z_v.scaled(z_m)), *z_dir, *x_dir)?,
        r_keep,
    )?));

    let ax2d_o = Ax2d::new(Pnt2d::new(0.0, 0.0), Dir2d::new(1.0, 0.0)?);
    let c2_be = Arc::new(Curve2d::Circle(Circle2d::new(&ax2d_o, r_be, true)?));
    let c2_bk = Arc::new(Curve2d::Circle(Circle2d::new(&ax2d_o, r_keep, true)?));

    let mut all_faces: Vec<Face> = Vec::with_capacity(8 * n_arcs);
    let mut blend_faces: Vec<Face> = Vec::with_capacity(2 * n_arcs);

    for i in 0..n_arcs {
        // 1) Dipped BSpline rim-riding piece `ride[i]` between junction `j0 = 2*i` and `j1 = 2*i + 1`.
        let j0 = 2 * i;
        let j1 = 2 * i + 1;
        let rs = &rsurfs[i];
        let e_pk = make_curve_edge(Arc::new(rs.blend.v_iso(0.0)?), &v_pk_j[j0], &v_pk_j[j1], rs.u0, rs.u1)?;
        let e_qs = make_curve_edge(Arc::new(rs.blend.v_iso(1.0)?), &v_qs_j[j0], &v_qs_j[j1], rs.u0, rs.u1)?;
        let e_be = make_curve_edge(Arc::new(rs.bk3.v_iso(1.0)?), &v_be_j[j0], &v_be_j[j1], rs.u0, rs.u1)?;
        let e_bk = make_curve_edge(Arc::new(rs.bk2.v_iso(1.0)?), &v_bk_j[j0], &v_bk_j[j1], rs.u0, rs.u1)?;

        let f_blend_r = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(rs.blend.clone())),
            &e_pk,
            &e_arc_j[j1],
            &e_qs,
            &e_arc_j[j0],
            rs.u0,
            rs.u1,
            0.0,
            1.0,
        )?;
        let f_bk3_r = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(rs.bk3.clone())),
            &e_qs,
            &e_q_be_j[j1],
            &e_be,
            &e_q_be_j[j0],
            rs.u0,
            rs.u1,
            0.0,
            1.0,
        )?;
        let f_bk2_r = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(rs.bk2.clone())),
            &e_be,
            &e_be_bk_j[j1],
            &e_bk,
            &e_be_bk_j[j0],
            rs.u0,
            rs.u1,
            0.0,
            1.0,
        )?;
        let f_bk1_r = make_uv_quad_face(
            &bb,
            Arc::new(Surface::BSpline(rs.bk1.clone())),
            &e_bk,
            &e_bk_pk_j[j1],
            &e_pk,
            &e_bk_pk_j[j0],
            rs.u0,
            rs.u1,
            0.0,
            1.0,
        )?;

        blend_faces.push(f_blend_r.clone());
        all_faces.push(f_blend_r);
        all_faces.push(f_bk3_r);
        all_faces.push(f_bk2_r);
        all_faces.push(f_bk1_r);

        // 2) Exact analytic plain piece `plain[i]` between junction `ja = 2*i + 1` and `jb = 2*((i+1) % n_arcs)`.
        let ja = 2 * i + 1;
        let jb = 2 * ((i + 1) % n_arcs);
        let (phi0, phi1) = plain_spans[i];

        let e_pk_p = make_curve_edge(c3_pk.clone(), &v_pk_j[ja], &v_pk_j[jb], phi0, phi1)?;
        let e_qs_p = make_curve_edge(c3_qs.clone(), &v_qs_j[ja], &v_qs_j[jb], phi0, phi1)?;
        let e_be_p = make_curve_edge(c3_be.clone(), &v_be_j[ja], &v_be_j[jb], phi0, phi1)?;
        let e_bk_p = make_curve_edge(c3_bk.clone(), &v_bk_j[ja], &v_bk_j[jb], phi0, phi1)?;

        let rh0 = x_v.scaled(phi0.cos()).added(&y_v.scaled(phi0.sin()));
        let rh1 = x_v.scaled(phi1.cos()).added(&y_v.scaled(phi1.sin()));
        let pc_arc_a =
            torus_meridian_pcurve(&c_arc_j[ja], &c_torus, &rh0, &z_v, r_keep, phi0, v_pk, v_qs)?;
        let pc_arc_b =
            torus_meridian_pcurve(&c_arc_j[jb], &c_torus, &rh1, &z_v, r_keep, phi1, v_pk, v_qs)?;

        let f_blend_p = make_uv_quad_face_oriented(
            &bb,
            torus_surf.clone(),
            &e_pk_p,
            &e_arc_j[jb],
            &e_qs_p,
            &e_arc_j[ja],
            phi0,
            phi1,
            v_pk,
            v_qs,
            Some(pc_arc_a),
            Some(pc_arc_b),
        )?;
        let f_bk3_p = make_uv_quad_face_oriented(
            &bb,
            cone_surf.clone(),
            &e_qs_p,
            &e_q_be_j[jb],
            &e_be_p,
            &e_q_be_j[ja],
            phi0,
            phi1,
            0.0,
            v_be_cone,
            None,
            None,
        )?;
        let f_bk1_p = make_uv_quad_face_oriented(
            &bb,
            cyl_surf.clone(),
            &e_bk_p,
            &e_bk_pk_j[jb],
            &e_pk_p,
            &e_bk_pk_j[ja],
            phi0,
            phi1,
            z_m,
            0.0,
            None,
            None,
        )?;

        // Planar annular sector `f_bk2_p` on `z = z_m`.
        let f_bk2_raw = bb.make_face(Some(plane_zm_surf.clone()), TOL);
        let w_bk2 = bb.make_wire();
        if r_keep < r_be {
            bb.add(&w_bk2, &e_be_p.oriented(Orientation::Forward))?;
            bb.add(&w_bk2, &e_be_bk_j[jb].oriented(Orientation::Forward))?;
            bb.add(&w_bk2, &e_bk_p.oriented(Orientation::Reversed))?;
            bb.add(&w_bk2, &e_be_bk_j[ja].oriented(Orientation::Reversed))?;
        } else {
            bb.add(&w_bk2, &e_be_p.oriented(Orientation::Reversed))?;
            bb.add(&w_bk2, &e_be_bk_j[ja].oriented(Orientation::Forward))?;
            bb.add(&w_bk2, &e_bk_p.oriented(Orientation::Forward))?;
            bb.add(&w_bk2, &e_be_bk_j[jb].oriented(Orientation::Reversed))?;
        }
        w_bk2.set_closed(true);
        bb.add(&f_bk2_raw, &w_bk2)?;
        bb.update_edge_pcurve_face(&e_be_p, Some(c2_be.clone()), &f_bk2_raw, TOL)?;
        bb.update_edge_pcurve_face(&e_bk_p, Some(c2_bk.clone()), &f_bk2_raw, TOL)?;
        attach_uv_line_pcurve(
            &bb,
            &e_be_bk_j[ja],
            &f_bk2_raw,
            Pnt2d::new(r_be * phi0.cos(), r_be * phi0.sin()),
            Pnt2d::new(r_keep * phi0.cos(), r_keep * phi0.sin()),
        )?;
        attach_uv_line_pcurve(
            &bb,
            &e_be_bk_j[jb],
            &f_bk2_raw,
            Pnt2d::new(r_be * phi1.cos(), r_be * phi1.sin()),
            Pnt2d::new(r_keep * phi1.cos(), r_keep * phi1.sin()),
        )?;
        let f_bk2_p = if r_keep > r_be {
            to_face(&f_bk2_raw.as_shape().reversed())?
        } else {
            f_bk2_raw
        };

        blend_faces.push(f_blend_p.clone());
        all_faces.push(f_blend_p);
        all_faces.push(f_bk3_p);
        all_faces.push(f_bk2_p);
        all_faces.push(f_bk1_p);
    }

    let (solid, flipped) = assemble_positive_solid(&all_faces)?;
    let bfs: Vec<Shape> = blend_faces
        .into_iter()
        .map(|f| {
            if flipped {
                f.as_shape().reversed()
            } else {
                f.as_shape().clone()
            }
        })
        .collect();
    Ok((solid, bfs))
}
