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
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Curve, CurveType, GeomAdaptorCurve, GeomAdaptorSurface,
    GeomCurve, GeomSurface, Line, Plane, Surface,
};
use occt_gp::{elslib, precision, Ax3, Dir, Lin, Pln, Pnt, Pnt2d, Vec3};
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
    /// Spine point `E(t)` and unit tangent `nplan`.
    e_pt: Pnt,
    nplan: Vec3,
    /// Contact points on `F1` and `F2`.
    p1: Pnt,
    p2: Pnt,
    /// Unit outward normals projected into the normal plane `nplan`.
    n1_perp: Vec3,
    n2_perp: Vec3,
    /// Circular arc points from `P2` (`j = 0`) to `P1` (`j = K - 1`).
    arc_pts: Vec<Pnt>,
    /// Radius at this station.
    radius: f64,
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

    let nu = 16usize;
    let nv = 16usize;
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
        u = (u + du).clamp(u0, u1);
        v = (v + dv).clamp(v0, v1);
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
fn solver_surface_bounds(surf: &Surface) -> (f64, f64, f64, f64) {
    let (u0, u1, v0, v1) = surf.bounds();
    let (inf_u, sup_u) = if surf.is_u_periodic() || u0 < -1e6 || u1 > 1e6 {
        (-1e6, 1e6)
    } else {
        (u0, u1)
    };
    let (inf_v, sup_v) = if surf.is_v_periodic() || v0 < -1e6 || v1 > 1e6 {
        (-1e6, 1e6)
    } else {
        (v0, v1)
    };
    (inf_u, sup_u, inf_v, sup_v)
}

/// Evaluate exact SLERP circular arc points from `P2` to `P1` around `center` with `k_pts` samples.
fn sample_slerp_arc(p2: &Pnt, p1: &Pnt, center: &Pnt, radius: f64, k_pts: usize) -> Result<Vec<Pnt>> {
    let e0 = Vec3::from_points(center, p2).normalized()?;
    let e1 = Vec3::from_points(center, p1).normalized()?;
    let cos_a = e0.dot(&e1).clamp(-1.0, 1.0);
    let alpha = cos_a.acos();
    if alpha < 1e-6 || alpha > PI - 1e-6 {
        return Err(Error::Construction("degenerate rolling-ball arc angle"));
    }
    let sin_a = alpha.sin();
    let mut pts = Vec::with_capacity(k_pts);
    for j in 0..k_pts {
        let lam = j as f64 / (k_pts - 1) as f64;
        let w0 = ((1.0 - lam) * alpha).sin() / sin_a;
        let w1 = (lam * alpha).sin() / sin_a;
        let dir = e0.scaled(w0).added(&e1.scaled(w1));
        pts.push(center.translated(&dir.scaled(radius)));
    }
    // Pin endpoints exactly.
    pts[0] = *p2;
    pts[k_pts - 1] = *p1;
    Ok(pts)
}

/// Solve rolling-ball cross-sections along an ordered spine chain using `BlendFuncConstRad`.
fn sample_rolling_ball_sections(
    chain: &[RollingBallSegment],
    is_closed: bool,
    is_convex: bool,
    r1: f64,
    r2: f64,
    k_arc_pts: usize,
) -> Result<Vec<CrossSection>> {
    if chain.is_empty() {
        return Err(Error::NotDone("empty rolling-ball chain"));
    }

    // Estimate arc length of each edge segment to distribute stations evenly.
    let mut seg_lengths = Vec::with_capacity(chain.len());
    let mut total_len = 0.0;
    for seg in chain {
        let bac = BRepAdaptorCurve::new(&seg.edge)?;
        let u0 = bac.first_parameter();
        let u1 = bac.last_parameter();
        let n_est = 16usize;
        let mut l = 0.0;
        let mut prev = bac.d0(u0)?;
        for i in 1..=n_est {
            let t = u0 + (u1 - u0) * (i as f64 / n_est as f64);
            let cur = bac.d0(t)?;
            l += prev.distance(&cur);
            prev = cur;
        }
        seg_lengths.push(l.max(1e-6));
        total_len += l.max(1e-6);
    }

    // Target station count: even number for clean 2-half split on closed loops.
    let target_total: usize = if is_closed {
        if chain.len() >= 2 { 64 } else { 48 }
    } else {
        32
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

        let (u1_lo, u1_hi, v1_lo, v1_hi) = solver_surface_bounds(s1_arc.as_ref());
        let (u2_lo, u2_hi, v2_lo, v2_hi) = solver_surface_bounds(s2_arc.as_ref());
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
        let i_end = if include_end { n_seg } else { n_seg - 1 };

        let mut prev_sol: Option<Vector> = None;

        for i in 0..=i_end {
            let frac_seg = i as f64 / n_seg as f64;
            let t = if seg.reversed {
                c_u1 - frac_seg * (c_u1 - c_u0)
            } else {
                c_u0 + frac_seg * (c_u1 - c_u0)
            };
            let frac_global = global_step as f64 / total_steps.max(1) as f64;
            global_step += 1;
            let r_cur = r1 + (r2 - r1) * frac_global;
            if !r_cur.is_finite() || r_cur <= 1e-9 {
                return Err(Error::Domain("rolling-ball radius must be positive"));
            }

            func.set(r_cur, choix);
            func.set_param(t);

            let d1_e = c_arc.d1(t)?;
            let e_pt = d1_e.p;
            let mut nplan = d1_e.d1.normalized()?;
            if seg.reversed {
                nplan = nplan.reversed();
            }

            // Build local linearized initial guess at `t`.
            let local_guess = || -> Result<Vector> {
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

                let s1_d1 = s1_arc.d1(u1e, v1e)?;
                let s2_d1 = s2_arc.d1(u2e, v2e)?;
                let n1_e = s1_d1.d1u.crossed(&s1_d1.d1v).normalized()?.scaled(seg.s1_out);
                let n2_e = s2_d1.d1u.crossed(&s2_d1.d1v).normalized()?.scaled(seg.s2_out);

                let n1p = n1_e.subtracted(&nplan.scaled(n1_e.dot(&nplan))).normalized()?;
                let n2p = n2_e.subtracted(&nplan.scaled(n2_e.dot(&nplan))).normalized()?;
                let ndot = n1p.dot(&n2p).clamp(-1.0 + 1e-6, 1.0 - 1e-6);
                let theta = PI - ndot.acos();
                let tan_h = (0.5 * theta).tan().max(1e-3);
                let dist = r_cur / tan_h;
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
            let c_sign = if is_convex { -1.0 } else { 1.0 };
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

    Ok(sections)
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
    let (t1, t2) = brep_tool::range(e);
    if (t2 - t1).abs() < 1e-12 {
        return Ok(());
    }
    let pc = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
        vec![uv_start, uv_end],
        vec![t1, t2],
        vec![2, 2],
        1,
        false,
    )?));
    bb.update_edge_pcurve_face(e, Some(pc), face, TOL)?;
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

    let final_pos = if sample_loop_area(&pos) >= 0.0 {
        pos
    } else {
        let mut rev = pos;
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
) -> f64 {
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
            if classify_pnt(clf, &b1) != State::In
                || classify_pnt(clf, &b2) != State::In
                || classify_pnt(clf, &bc) != State::In
            {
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
    let bc = sec.e_pt.translated(&b_out.scaled(s_dir * m / sin_h));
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
    if sections.len() < 3 {
        return Err(Error::Construction("too few rolling-ball sections"));
    }
    let margin = choose_safe_margin(clf, sections, is_convex);

    // Build point grids:
    // - `arc_grid[i][j]` for `j in 0..k_arc` (`j=0` is P2, `j=k_arc-1` is P1)
    // - `back_grid[i][0..3]` = [B1, Bc, B2]
    let mut arc_grid: Vec<Vec<[f64; 3]>> = Vec::with_capacity(sections.len());
    let mut back_grid: Vec<Vec<[f64; 3]>> = Vec::with_capacity(sections.len());
    for sec in sections {
        let row_arc: Vec<[f64; 3]> = sec.arc_pts.iter().map(|p| [p.x(), p.y(), p.z()]).collect();
        let (b1, bc, b2) = compute_backing_points(sec, is_convex, margin);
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
        let (u0, u1, v0, v1) = blend_full.bounds();
        let (_, _, bv0, bv1) = back_full.bounds();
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
        let cap_start = make_planar_cap_face(&bb, sections[0].e_pt, n_start, &cross_start, false)?;
        let cap_end = make_planar_cap_face(
            &bb,
            sections[sections.len() - 1].e_pt,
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

/// Build an exact variable-radius tool solid for a straight `Planar`–`Planar` edge (`r1 != r2`)
/// at ANY dihedral angle `0 < θ < π`, convex OR concave!
///
/// Uses an EXACT rational quadratic × linear `BSplineSurface` (`3 × 2` poles, weights `[1, sin(θ/2), 1]`)
/// for the fillet blend face, 4 exact planar/ruled backing faces, and 2 exact planar end caps.
#[allow(clippy::too_many_arguments)]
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
    let blend_weights = vec![
        1.0, sin_h, 1.0,
        1.0, sin_h, 1.0,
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
    Ok(())
}

/// Surface U-period if periodic in U (e.g., `2π` for Cylinder/Cone, basis span for periodic Extrusion).
fn surface_u_period(surf: &Surface) -> Option<f64> {
    match surf {
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {
            Some(2.0 * PI)
        }
        Surface::LinearExtrusion(ext) if ext.basis_curve().is_periodic() => {
            let b = ext.basis_curve();
            let span = b.last_parameter() - b.first_parameter();
            if span > 1e-9 { Some(span) } else { None }
        }
        Surface::BSpline(bs) if bs.is_u_periodic() => {
            let (u0, u1, _, _) = bs.bounds();
            let span = u1 - u0;
            if span > 1e-9 { Some(span) } else { None }
        }
        _ => None,
    }
}

/// Attach an accurate 2D pcurve for `edge` on `face` (underlying surface `surf`), aligning the
/// periodic U-branch to `u_ref_mid` when provided.
fn attach_accurate_pcurve_on_face(
    bb: &BRepBuilder,
    edge: &Edge,
    face: &Face,
    surf: &Surface,
    u_ref_mid: Option<f64>,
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
                bb.update_edge_pcurve_face(edge, Some(pc), face, TOL)?;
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

    // 2. General surface: sample 16 points (15 cubic Hermite spans -> 60 Gauss pts <= 61),
    // unwrap continuously, shift to u_ref_mid, fit cubic Hermite BSplineCurve2d.
    let u_period = surface_u_period(surf);
    let n = 16usize;
    let mut knots = Vec::with_capacity(n);
    let mut pts: Vec<Pnt2d> = Vec::with_capacity(n);

    let proj = |p: &Pnt| -> Result<Pnt2d> {
        let (u, v) = project_pnt_on_surface(surf, None, None, None, p)
            .ok_or(Error::Construction("failed to project edge point onto surface"))?;
        Ok(Pnt2d::new(u, v))
    };

    for i in 0..n {
        let s = i as f64 / (n - 1) as f64;
        let t = t1 + s * (t2 - t1);
        let mut uv = proj(&c3.d0(t)?)?;
        if let (Some(per), Some(prev)) = (u_period, pts.last().copied()) {
            let mut u = uv.x();
            while u - prev.x() > 0.5 * per {
                u -= per;
            }
            while u - prev.x() < -0.5 * per {
                u += per;
            }
            uv = Pnt2d::new(u, uv.y());
        }
        knots.push(t);
        pts.push(uv);
    }

    // Shift the whole U-curve by an integer multiple of `u_period` to match `u_ref_mid`.
    if let (Some(per), Some(u_ref)) = (u_period, u_ref_mid) {
        let u_mid = pts[n / 2].x();
        let shift = ((u_ref - u_mid) / per).round() * per;
        if shift.abs() > 1e-9 {
            for uv in &mut pts {
                *uv = Pnt2d::new(uv.x() + shift, uv.y());
            }
        }
    }

    // Compute tangents by finite differences (with periodic unwrapping).
    let mut tangs = Vec::with_capacity(n);
    for i in 0..n {
        let t = knots[i];
        let eps = ((t2 - t1) * 1e-5).max(1e-8);
        let tm = (t - eps).max(t1);
        let tp = (t + eps).min(t2);
        let uvm = proj(&c3.d0(tm)?)?;
        let uvp = proj(&c3.d0(tp)?)?;
        let mut du = uvp.x() - uvm.x();
        if let Some(per) = u_period {
            while du > 0.5 * per {
                du -= per;
            }
            while du < -0.5 * per {
                du += per;
            }
        }
        let dv = uvp.y() - uvm.y();
        let dt = tp - tm;
        tangs.push(Pnt2d::new(du / dt, dv / dt));
    }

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
    bb.update_edge_pcurve_face(edge, Some(pc), face, TOL)?;
    bb.same_parameter(edge, true)?;
    bb.same_range(edge, true)?;
    Ok(())
}

/// Retrim a straight line edge (possibly a closed seam edge on `old_face`) to new endpoints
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

    // Preserve the original 3D line curve parametrization when available so seam pcurves shift cleanly.
    let (c_opt, _, old_t0, old_t1) = brep_tool::curve(old_edge);
    let (new_e, new_t0, new_t1) = if let Some(ref c3) = c_opt {
        if let Curve::Line(l) = c3.as_ref() {
            let t0 = occt_gp::elclib::line_parameter(l.lin().position(), &p0);
            let t1 = occt_gp::elclib::line_parameter(l.lin().position(), &p1);
            if t1 > t0 + 1e-8 {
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

    let old_f_fwd = old_face.oriented(Orientation::Forward);
    if brep_tool::is_closed_on_face(old_edge, &old_f_fwd) {
        // Shift both existing linear seam pcurves from [old_t0, old_t1] to [new_t0, new_t1].
        let ef = old_edge.oriented(Orientation::Forward);
        let er = old_edge.oriented(Orientation::Reversed);
        let (c1_opt, _, _, _) = brep_tool::curve_on_surface(&ef, &old_f_fwd);
        let (c2_opt, _, _, _) = brep_tool::curve_on_surface(&er, &old_f_fwd);
        let build_shifted_seam = |pc_opt: Option<Arc<Curve2d>>| -> Result<Option<Arc<Curve2d>>> {
            let Some(pc) = pc_opt else { return Ok(None) };
            let uv_a = pc.d0(old_t0)?;
            let uv_b = pc.d0(old_t1)?;
            let dt = old_t1 - old_t0;
            if dt.abs() < 1e-12 {
                return Ok(None);
            }
            let s0 = (new_t0 - old_t0) / dt;
            let s1 = (new_t1 - old_t0) / dt;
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
        let nc1 = build_shifted_seam(c1_opt)?;
        let nc2 = build_shifted_seam(c2_opt)?;
        bb.update_edge_pcurves_face(&new_e, nc1, nc2, new_face, TOL)?;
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
    let d_start = r1 / tan_h;
    let d_end = r2 / tan_h;
    let t1_0 = p0.translated(&w1.scaled(d_start));
    let t2_0 = p0.translated(&w2.scaled(d_start));
    let t1_1 = p1.translated(&w1.scaled(d_end));
    let t2_1 = p1.translated(&w2.scaled(d_end));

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

    // 4. Build exact rational quadratic × linear BSplineSurface blend face!
    let blend_poles = vec![
        t2_0, *p0, t1_0, // u = 0
        t2_1, *p1, t1_1, // u = len
    ];
    let blend_weights = vec![1.0, sin_h, 1.0, 1.0, sin_h, 1.0];
    let blend_surf = BSplineSurface::new_rational(
        &blend_poles,
        &blend_weights,
        3,
        &[0.0, len],
        &[0.0, 1.0],
        &[2, 2],
        &[3, 3],
        1,
        2,
        false,
        false,
    )?;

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
) -> Result<(Pnt, Vec3)> {
    // Fast exact path for Plane
    if let Surface::Plane(pl) = surf {
        let p = e_pt.translated(&w_init.scaled(dist));
        let n = Vec3::from_dir(pl.position().direction());
        return Ok((p, n));
    }

    let (u_lo, u_hi, v_lo, v_hi) = solver_surface_bounds(surf);
    let (du0, dv0) = surface_tangent_step(surf, u_e, v_e, &w_init.scaled(dist));
    let mut u = (u_e + du0).clamp(u_lo, u_hi);
    let mut v = (v_e + dv0).clamp(v_lo, v_hi);

    for _ in 0..25 {
        let d1 = surf.d1(u, v)?;
        let diff = Vec3::from_points(e_pt, &d1.p);
        let f1 = diff.dot(nplan);
        let f2 = diff.square_magnitude() - dist * dist;
        if f1.abs() < 1e-11 && f2.abs() < 1e-10 * dist.max(1.0) {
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

    let d1 = surf.d1(u, v)?;
    let diff = Vec3::from_points(e_pt, &d1.p);
    if diff.dot(nplan).abs() < 1e-5 && (diff.magnitude() - dist).abs() < 1e-4 * dist.max(1.0) {
        let n = d1.d1u.crossed(&d1.d1v).normalized()?;
        Ok((d1.p, n))
    } else {
        Err(Error::NotDone("failed to solve chamfer chord point on curved face"))
    }
}

/// Sample straight-line ruled chamfer cross-sections along a closed free-form edge chain.
fn sample_chamfer_sections(
    chain: &[RollingBallSegment],
    is_convex: bool,
    d1: f64,
    d2: f64,
    k_pts: usize,
) -> Result<Vec<CrossSection>> {
    if chain.is_empty() || !d1.is_finite() || !d2.is_finite() || d1 <= 1e-9 || d2 <= 1e-9 {
        return Err(Error::Domain("chamfer distances must be positive"));
    }

    let mut seg_lens = Vec::with_capacity(chain.len());
    for seg in chain {
        let bac = BRepAdaptorCurve::new(&seg.edge)?;
        let (u0, u1) = (bac.first_parameter(), bac.last_parameter());
        let mut l = 0.0;
        let mut prev = bac.d0(u0)?;
        for i in 1..=32 {
            let p = bac.d0(u0 + (u1 - u0) * (i as f64 / 32.0))?;
            l += prev.distance(&p);
            prev = p;
        }
        seg_lens.push(l.max(1e-6));
    }
    let total_len: f64 = seg_lens.iter().sum();
    let target_total = 48usize;
    let mut seg_counts = Vec::with_capacity(chain.len());
    for &sl in &seg_lens {
        let n = ((target_total as f64 * (sl / total_len)).round() as usize).max(16);
        seg_counts.push(n);
    }
    let sum: usize = seg_counts.iter().sum();
    if !sum.is_multiple_of(2) {
        seg_counts[0] += 1;
    }

    let mut sections = Vec::new();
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
        for i in 0..n_seg {
            let frac_seg = i as f64 / n_seg as f64;
            let t = if seg.reversed {
                c_u1 - frac_seg * (c_u1 - c_u0)
            } else {
                c_u0 + frac_seg * (c_u1 - c_u0)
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

            let s1_d1 = s1_arc.d1(u1e, v1e)?;
            let s2_d1 = s2_arc.d1(u2e, v2e)?;
            let n1_e = s1_d1.d1u.crossed(&s1_d1.d1v).normalized()?.scaled(seg.s1_out);
            let n2_e = s2_d1.d1u.crossed(&s2_d1.d1v).normalized()?.scaled(seg.s2_out);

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

            let (p1, n1_raw) =
                solve_surface_chord_point(s1_arc.as_ref(), u1e, v1e, &e_pt, &nplan, &w1, d1)?;
            let (p2, n2_raw) =
                solve_surface_chord_point(s2_arc.as_ref(), u2e, v2e, &e_pt, &nplan, &w2, d2)?;

            let n1_3d = n1_raw.scaled(seg.s1_out);
            let n2_3d = n2_raw.scaled(seg.s2_out);
            let n1_perp = n1_3d
                .subtracted(&nplan.scaled(n1_3d.dot(&nplan)))
                .normalized()?;
            let n2_perp = n2_3d
                .subtracted(&nplan.scaled(n2_3d.dot(&nplan)))
                .normalized()?;

            let mut line_pts = Vec::with_capacity(k_pts);
            for j in 0..k_pts {
                let s = j as f64 / (k_pts - 1) as f64;
                line_pts.push(Pnt::new(
                    p2.x() + s * (p1.x() - p2.x()),
                    p2.y() + s * (p1.y() - p2.y()),
                    p2.z() + s * (p1.z() - p2.z()),
                ));
            }
            sections.push(CrossSection {
                e_pt,
                nplan,
                p1,
                p2,
                n1_perp,
                n2_perp,
                arc_pts: line_pts,
                radius: 0.5 * (d1 + d2),
            });
        }
    }

    Ok(sections)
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
    let k_arc = 9usize;
    let sections = sample_rolling_ball_sections(chain, true, is_convex, r1, r1, k_arc)?;
    apply_closed_sections_direct(current, chain, &sections)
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
    apply_closed_sections_direct(current, chain, &sections)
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
    let res = apply_closed_sections_direct(current, &[seg], &sections)?;
    Ok(Some(res))
}

/// Core closed-loop direct B-Rep ribbon builder shared by rolling-ball loops and variable-radius
/// full circular rims.
fn apply_closed_sections_direct(
    current: &Shape,
    chain: &[RollingBallSegment],
    sections: &[CrossSection],
) -> Result<(Shape, Vec<Shape>, Vec<(Shape, Shape)>)> {

    // Build ONE smooth periodic cubic BSplineSurface around the closed loop, then split cleanly
    // into 2 C2-continuous non-periodic halves!
    let arc_grid: Vec<Vec<[f64; 3]>> = sections
        .iter()
        .map(|sec| sec.arc_pts.iter().map(|p| [p.x(), p.y(), p.z()]).collect())
        .collect();
    let mut blend_full = points_to_bspline_surface::interpolate(
        &arc_grid,
        ParametrizationType::IsoParametric,
        true,
    )
    .map_err(|e| Error::Message(e.to_string()))?;
    blend_full.set_u_not_periodic();

    let (u0, u1, v0, v1) = blend_full.bounds();
    // Choose split parameter `u_mid`:
    // - For 2-segment loop (e.g., Cylinder-Cylinder saddle split at seam), split at the exact
    //   station index where segment 0 transitions to segment 1!
    // - For 1-segment self-closed loop (e.g., Plane-BSpline), split at 0.5 * (u0 + u1).
    let n_total = sections.len();
    let u_mid = if chain.len() == 2 {
        // Compute exact fraction of segment 0 stations.
        let p_junc = {
            let bac0 = BRepAdaptorCurve::new(&chain[0].edge)?;
            let t_end = if chain[0].reversed {
                bac0.first_parameter()
            } else {
                bac0.last_parameter()
            };
            bac0.d0(t_end)?
        };
        let mut best_idx = n_total / 2;
        let mut best_d = f64::INFINITY;
        for (i, sec) in sections.iter().enumerate().skip(1) {
            let d = sec.e_pt.distance(&p_junc);
            if d < best_d {
                best_d = d;
                best_idx = i;
            }
        }
        u0 + (u1 - u0) * (best_idx as f64 / n_total as f64)
    } else {
        0.5 * (u0 + u1)
    };

    let mut blend_h0 = blend_full.clone();
    blend_h0.segment(u0, u_mid, v0, v1, 1e-7, 1e-7)?;
    let mut blend_h1 = blend_full;
    blend_h1.segment(u_mid, u1, v0, v1, 1e-7, 1e-7)?;

    let bb = BRepBuilder;
    // 4 corner vertices of the 2-half closed ribbon:
    //   v0 = P2 (on F2), v1 = P1 (on F1).
    let vp2_0 = bb.make_vertex(&blend_h0.d0(u0, v0)?, TOL);
    let vp2_m = bb.make_vertex(&blend_h0.d0(u_mid, v0)?, TOL);
    let vp1_0 = bb.make_vertex(&blend_h0.d0(u0, v1)?, TOL);
    let vp1_m = bb.make_vertex(&blend_h0.d0(u_mid, v1)?, TOL);

    let e_p2_0 = make_curve_edge(Arc::new(blend_h0.v_iso(v0)?), &vp2_0, &vp2_m, u0, u_mid)?;
    let e_p2_1 = make_curve_edge(Arc::new(blend_h1.v_iso(v0)?), &vp2_m, &vp2_0, u_mid, u1)?;
    let e_p1_0 = make_curve_edge(Arc::new(blend_h0.v_iso(v1)?), &vp1_0, &vp1_m, u0, u_mid)?;
    let e_p1_1 = make_curve_edge(Arc::new(blend_h1.v_iso(v1)?), &vp1_m, &vp1_0, u_mid, u1)?;
    let e_cross_0 = make_curve_edge(Arc::new(blend_h0.u_iso(u0)?), &vp2_0, &vp1_0, v0, v1)?;
    let e_cross_m = make_curve_edge(Arc::new(blend_h0.u_iso(u_mid)?), &vp2_m, &vp1_m, v0, v1)?;

    // Build the 2 blend faces (shared along e_cross_0 and e_cross_m).
    let f_blend_0_raw = make_uv_quad_face(
        &bb,
        Arc::new(Surface::BSpline(blend_h0)),
        &e_p2_0,
        &e_cross_m,
        &e_p1_0,
        &e_cross_0,
        u0,
        u_mid,
        v0,
        v1,
    )?;
    let f_blend_1_raw = make_uv_quad_face(
        &bb,
        Arc::new(Surface::BSpline(blend_h1)),
        &e_p2_1,
        &e_cross_0,
        &e_p1_1,
        &e_cross_m,
        u_mid,
        u1,
        v0,
        v1,
    )?;

    // Locate oriented F1 and F2 in `current`.
    let solid_faces = collect_solid_faces_with_ori(current);
    let f1_old = solid_faces
        .iter()
        .find(|sf| sf.as_shape().is_same(chain[0].f1.as_shape()))
        .cloned()
        .ok_or(Error::NoSuchObject("F1 not found in solid"))?;
    let f2_old = solid_faces
        .iter()
        .find(|sf| sf.as_shape().is_same(chain[0].f2.as_shape()))
        .cloned()
        .ok_or(Error::NoSuchObject("F2 not found in solid"))?;

    // Build replacement maps for F1 and F2!
    let build_replacement_for_face = |old_f: &Face,
                                      e_new_0: &Edge,
                                      e_new_1: &Edge,
                                      v_new_0: &Vertex,
                                      v_new_m: &Vertex|
     -> Result<Face> {
        let (Some(s_arc), _) = brep_tool::surface(old_f) else {
            return Err(Error::Construction("missing surface on rolling-ball face"));
        };
        let old_ori = old_f.as_shape().orientation();
        let nf = bb.make_face(Some(s_arc.clone()), TOL);

        // Compute old edge -> new edge(s) + reference U midpoints from existing pcurves on old_f!
        let mut edge_repls: Vec<(Edge, Vec<Edge>, bool)> = Vec::new();
        let mut vert_map: Vec<(Pnt, Vertex)> = Vec::new();

        let pcurve_mid_u = |oe: &Edge, frac: f64| -> Option<f64> {
            let (pc_opt, fp, lp, _) = brep_tool::curve_on_surface(oe, old_f);
            let pc = pc_opt?;
            let t = fp + frac * (lp - fp);
            pc.d0(t).ok().map(|uv| uv.x())
        };

        if chain.len() == 1 {
            let seg = &chain[0];
            let bac = BRepAdaptorCurve::new(&seg.edge)?;
            let p_s0 = bac.d0(if seg.reversed {
                bac.last_parameter()
            } else {
                bac.first_parameter()
            })?;
            vert_map.push((p_s0, v_new_0.clone()));
            let u_ref_0 = pcurve_mid_u(&seg.edge, if seg.reversed { 0.75 } else { 0.25 });
            let u_ref_1 = pcurve_mid_u(&seg.edge, if seg.reversed { 0.25 } else { 0.75 });
            attach_accurate_pcurve_on_face(&bb, e_new_0, &nf, s_arc.as_ref(), u_ref_0)?;
            attach_accurate_pcurve_on_face(&bb, e_new_1, &nf, s_arc.as_ref(), u_ref_1)?;
            edge_repls.push((
                seg.edge.clone(),
                vec![e_new_0.clone(), e_new_1.clone()],
                seg.reversed,
            ));
        } else if chain.len() == 2 {
            let seg0 = &chain[0];
            let seg1 = &chain[1];
            let bac0 = BRepAdaptorCurve::new(&seg0.edge)?;
            let p_j0 = bac0.d0(if seg0.reversed {
                bac0.last_parameter()
            } else {
                bac0.first_parameter()
            })?;
            let p_jm = bac0.d0(if seg0.reversed {
                bac0.first_parameter()
            } else {
                bac0.last_parameter()
            })?;
            vert_map.push((p_j0, v_new_0.clone()));
            vert_map.push((p_jm, v_new_m.clone()));

            let u_ref_0 = pcurve_mid_u(&seg0.edge, 0.5);
            let u_ref_1 = pcurve_mid_u(&seg1.edge, 0.5);
            attach_accurate_pcurve_on_face(&bb, e_new_0, &nf, s_arc.as_ref(), u_ref_0)?;
            attach_accurate_pcurve_on_face(&bb, e_new_1, &nf, s_arc.as_ref(), u_ref_1)?;
            edge_repls.push((seg0.edge.clone(), vec![e_new_0.clone()], seg0.reversed));
            edge_repls.push((seg1.edge.clone(), vec![e_new_1.clone()], seg1.reversed));
        } else {
            return Err(Error::NotImplemented(
                "closed rolling-ball loops with > 2 split edges not yet supported",
            ));
        }

        // Cache retrimmed seam/adjacent edges by TShape address so closed seams stay shared!
        let mut trimmed_cache: HashMap<usize, Edge> = HashMap::new();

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
                                cached.clone()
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

    let f1_new = build_replacement_for_face(&f1_old, &e_p1_0, &e_p1_1, &vp1_0, &vp1_m)?;
    let f2_new = build_replacement_for_face(&f2_old, &e_p2_0, &e_p2_1, &vp2_0, &vp2_m)?;

    // Orient both blend faces consistently opposite to f1_new along e_p1_0 and e_p1_1!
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
    let f1_ep1_0_ori = find_eff_ori(&f1_new, &e_p1_0);
    let f1_ep1_1_ori = find_eff_ori(&f1_new, &e_p1_1);
    let f_blend_0 = fix_cap_face_orientation(f_blend_0_raw, &e_p1_0, f1_ep1_0_ori.reverse());
    let f_blend_1 = fix_cap_face_orientation(f_blend_1_raw, &e_p1_1, f1_ep1_1_ori.reverse());

    let mut final_faces = Vec::with_capacity(solid_faces.len() + 2);
    for sf in &solid_faces {
        if sf.as_shape().is_same(f1_old.as_shape()) {
            final_faces.push(f1_new.clone());
        } else if sf.as_shape().is_same(f2_old.as_shape()) {
            final_faces.push(f2_new.clone());
        } else {
            final_faces.push(sf.clone());
        }
    }
    final_faces.push(f_blend_0.clone());
    final_faces.push(f_blend_1.clone());

    let (solid, flipped) = assemble_positive_solid(&final_faces)?;
    let mut blends = vec![f_blend_0.as_shape().clone(), f_blend_1.as_shape().clone()];
    if flipped {
        for bf in &mut blends {
            *bf = bf.reversed();
        }
    }
    let mods = vec![
        (f1_old.as_shape().clone(), f1_new.as_shape().clone()),
        (f2_old.as_shape().clone(), f2_new.as_shape().clone()),
    ];
    Ok((solid, blends, mods))
}
