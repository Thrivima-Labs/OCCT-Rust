//! Analytic corner transitions (`TransitionStyle::Right` and `TransitionStyle::Round`)
//! for `BRepFill_Sweep` on piecewise-linear spines with constant sections.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_approx::interpolate::Geom2dApiInterpolate;
use occt_brepadaptor::brep::BRepAdaptorCurve;
use occt_brepadaptor::wire_explorer::WireExplorer;
use occt_brepbuilder::make_edge::MakeEdge;
use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{
    Circle, Curve, CurveType, CylindricalSurface, Ellipse, GeomCurve, HCurve, HSurface, Line,
    Plane, SphericalSurface, Surface,
};
use occt_gp::precision::confusion;
use occt_gp::{Ax2, Ax3, Dir, Dir2d, Mat, Pnt, Pnt2d, Vec2d, Vec3};
use occt_topo::brep::tool;
use occt_topo::top_abs::Orientation;
use occt_topo::top_exp;
use occt_topo::top_loc::Location;
use occt_topo::topods::{Builder, Edge, Face, Shape, Shell, Vertex};

use crate::enums::TransitionStyle;
use crate::location_law::LocationLaw;
use crate::section_law::SectionLaw;
use crate::sweep::ShapeGrid;
use crate::{Error, Result};

/// Spine segment extracted from a straight-line `LocationLaw` edge.
struct StraightSeg {
    p_start: Pnt,
    p_end: Pnt,
    t: Vec3,
    length: f64,
    mat: Mat,
}

/// Plane `(origin, unit_normal)` with `t · normal > 0`.
#[derive(Clone, Copy)]
struct CutPlane {
    origin: Pnt,
    normal: Vec3,
}

/// Extracted local-frame section edge geometry.
enum SecEdgeKind {
    Line {
        q0: Pnt,
        q1: Pnt,
    },
    Circle {
        center: Pnt,
        radius: f64,
        x_dir: Vec3,
        y_dir: Vec3,
        axis_z: Vec3,
        u0: f64,
        u1: f64,
        is_full: bool,
    },
}

fn mat_mul_pnt(m: &Mat, p: &Pnt) -> Vec3 {
    let mut xyz = p.xyz();
    xyz.multiply_mat(m);
    Vec3(xyz)
}

fn mat_mul_vec(m: &Mat, v: &Vec3) -> Vec3 {
    let mut xyz = v.xyz();
    xyz.multiply_mat(m);
    Vec3(xyz)
}

fn project_onto_plane(p: &Pnt, dir: &Vec3, pl: &CutPlane) -> Result<Pnt> {
    let denom = dir.dot(&pl.normal);
    if denom.abs() < 1e-12 {
        return Err(Error::Failure("Corner miter plane parallel to sweep tangent"));
    }
    let diff = Vec3::from_points(&pl.origin, p);
    let s = -diff.dot(&pl.normal) / denom;
    Ok(Pnt(p.xyz() + dir.xyz().multiplied(s)))
}

fn extract_straight_segments(loc: &mut LocationLaw) -> Result<Option<Vec<StraightSeg>>> {
    let nb_path = loc.nb_law();
    if nb_path == 0 {
        return Ok(None);
    }
    let mut segs = Vec::with_capacity(nb_path);
    for ipath in 1..=nb_path {
        let law = loc.law_mut(ipath)?;
        let (f, l) = law.get_domain();
        let Some((m_s, v_s)) = law.d0(f)? else {
            return Ok(None);
        };
        let Some((m_e, v_e)) = law.d0(l)? else {
            return Ok(None);
        };
        let Some((m_mid, v_mid)) = law.d0(0.5 * (f + l))? else {
            return Ok(None);
        };
        let p_start = Pnt(v_s.xyz());
        let p_end = Pnt(v_e.xyz());
        let chord = Vec3::from_points(&p_start, &p_end);
        let length = chord.magnitude();
        if length < 1e-9 {
            return Ok(None);
        }
        let t = Vec3(chord.xyz().divided(length));
        // Verify straightness at midpoint
        let p_mid = Pnt(v_mid.xyz());
        let expected_mid = Pnt((p_start.xyz() + p_end.xyz()).multiplied(0.5));
        if p_mid.distance(&expected_mid) > 1e-6 * length.max(1.0) {
            return Ok(None);
        }
        // Verify constant orientation (no twist along straight segment)
        let diff_m = |a: &Mat, b: &Mat| -> f64 {
            let mut mx = 0.0_f64;
            for r in 1..=3 {
                for c in 1..=3 {
                    mx = mx.max((a.value(r, c).unwrap_or(0.0) - b.value(r, c).unwrap_or(0.0)).abs());
                }
            }
            mx
        };
        if diff_m(&m_s, &m_e) > 1e-6 || diff_m(&m_s, &m_mid) > 1e-6 {
            return Ok(None);
        }
        // Check curve type if available
        if let Some(c) = law.get_curve() {
            if c.get_type() != CurveType::Line {
                // Sample a couple more points to be sure it's straight
                for &frac in &[0.25, 0.75] {
                    let u = f + frac * (l - f);
                    let pt = c.d0(u)?;
                    let ex = Pnt(p_start.xyz() + t.xyz().multiplied(frac * length));
                    if pt.distance(&ex) > 1e-6 * length.max(1.0) {
                        return Ok(None);
                    }
                }
            }
        }
        segs.push(StraightSeg {
            p_start,
            p_end,
            t,
            length,
            mat: m_s,
        });
    }
    Ok(Some(segs))
}

fn extract_section_edges(sec: &mut dyn SectionLaw) -> Result<Option<Vec<SecEdgeKind>>> {
    if !sec.is_constant() || sec.is_vertex() {
        return Ok(None);
    }
    let nb_law = sec.nb_law();
    if nb_law == 0 {
        return Ok(None);
    }
    let w_shape = sec.d0(0.0)?;
    let wire = match occt_topo::topods::wire(&w_shape) {
        Ok(w) => w,
        Err(_) => return Ok(None),
    };
    let mut edges = Vec::with_capacity(nb_law);
    let mut wexp = WireExplorer::new(&wire)?;
    while wexp.more() {
        edges.push(wexp.current().clone());
        let _ = wexp.next();
    }
    if edges.len() != nb_law {
        return Ok(None);
    }
    let mut kinds = Vec::with_capacity(nb_law);
    for e in &edges {
        let rev = e.orientation() == Orientation::Reversed;
        let ac = BRepAdaptorCurve::new(e)?;
        let f = ac.first_parameter();
        let l = ac.last_parameter();
        match ac.get_type() {
            CurveType::Line => {
                let p0 = ac.d0(f)?;
                let p1 = ac.d0(l)?;
                let (q0, q1) = if rev { (p1, p0) } else { (p0, p1) };
                kinds.push(SecEdgeKind::Line { q0, q1 });
            }
            CurveType::Circle => {
                let c = ac.circle()?;
                let center = *c.location();
                let radius = c.radius();
                let mut x_dir = Vec3::from_xyz(c.x_axis().direction().xyz());
                let mut y_dir = Vec3::from_xyz(c.y_axis().direction().xyz());
                let mut axis_z = Vec3::from_xyz(c.axis().direction().xyz());
                let span = (l - f).abs();
                let is_full = (span - TAU).abs() < 1e-7;
                let (u0, u1) = if rev {
                    // Reverse parameterization: negate y_dir and axis_z, negate parameters
                    y_dir = y_dir.reversed();
                    axis_z = axis_z.reversed();
                    (-l, -f)
                } else {
                    (f, l)
                };
                // Normalize x_dir/y_dir to start at u0 = 0 if full circle
                if is_full {
                    let (s0, c0) = occt_libm::sin_cos(u0);
                    let nx = Vec3(x_dir.xyz().multiplied(c0) + y_dir.xyz().multiplied(s0));
                    let ny = Vec3(x_dir.xyz().multiplied(-s0) + y_dir.xyz().multiplied(c0));
                    x_dir = nx;
                    y_dir = ny;
                    kinds.push(SecEdgeKind::Circle {
                        center,
                        radius,
                        x_dir,
                        y_dir,
                        axis_z,
                        u0: 0.0,
                        u1: TAU,
                        is_full: true,
                    });
                } else {
                    kinds.push(SecEdgeKind::Circle {
                        center,
                        radius,
                        x_dir,
                        y_dir,
                        axis_z,
                        u0,
                        u1,
                        is_full: false,
                    });
                }
            }
            _ => return Ok(None),
        }
    }
    Ok(Some(kinds))
}

fn make_line_edge(v1: &Vertex, v2: &Vertex) -> Result<Edge> {
    let p1 = tool::pnt(v1);
    let p2 = tool::pnt(v2);
    let vec = Vec3::from_points(&p1, &p2);
    let len = vec.magnitude();
    if len < 1e-12 {
        return Err(Error::Failure("Degenerate line edge in corner sweep"));
    }
    let dir = Dir::from_vec(vec)?;
    let line: HCurve = Arc::new(Curve::Line(Line::from_pnt_dir(p1, dir)));
    let mk = MakeEdge::curve_vertices_params(&line, v1, v2, 0.0, len)?;
    if !mk.is_done() {
        return Err(Error::Failure("MakeEdge failed for line edge in corner sweep"));
    }
    Ok(mk.edge()?.clone())
}

fn make_2d_line(p1: Pnt2d, p2: Pnt2d, t1: f64, t2: f64) -> Result<HCurve2d> {
    let dt = t2 - t1;
    let dx = p2.x() - p1.x();
    let dy = p2.y() - p1.y();
    let len2d = (dx * dx + dy * dy).sqrt();
    if len2d < 1e-15 || dt.abs() < 1e-15 {
        return Err(Error::Failure("Degenerate 2D line pcurve"));
    }
    // Line2d::value(t) = origin + t * unit_dir.
    // To match parameter t in [t1, t2] with speed len2d/dt, we only use Line2d directly
    // when |len2d / dt - 1.0| < 1e-12; otherwise create a degree-1 BSplineCurve2d with exact domain [t1, t2].
    if ((len2d / dt.abs()) - 1.0).abs() < 1e-11 && dt > 0.0 {
        let dir2d = Dir2d::new(dx, dy)?;
        let origin = Pnt2d::new(p1.x() - t1 * dir2d.x(), p1.y() - t1 * dir2d.y());
        Ok(Arc::new(Curve2d::Line(Line2d::from_pnt_dir(origin, dir2d))))
    } else {
        let bs = occt_geom::geom2d::BSplineCurve2d::new(
            vec![p1, p2],
            vec![t1, t2],
            vec![2, 2],
            1,
            false,
        )?;
        Ok(Arc::new(Curve2d::BSpline(bs)))
    }
}

/// Interpolate a smooth 2D pcurve `(u(t), v(t))` over `t in [t0, t1]` with exact parameter `t`.
fn interpolate_cylinder_pcurve(
    t0: f64,
    t1: f64,
    eval_uv: impl Fn(f64) -> (f64, f64),
    eval_duv: impl Fn(f64) -> (f64, f64),
    n_samples: usize,
) -> Result<HCurve2d> {
    let mut pts = Vec::with_capacity(n_samples);
    let mut params = Vec::with_capacity(n_samples);
    for i in 0..n_samples {
        let frac = i as f64 / (n_samples - 1) as f64;
        let t = t0 + frac * (t1 - t0);
        let (u, v) = eval_uv(t);
        pts.push(Pnt2d::new(u, v));
        params.push(t);
    }
    let (du0, dv0) = eval_duv(t0);
    let (du1, dv1) = eval_duv(t1);
    let mut interp = Geom2dApiInterpolate::with_parameters(&pts, &params, false, 1e-12)?;
    interp.load_ends(&Vec2d::new(du0, dv0), &Vec2d::new(du1, dv1), false)?;
    interp.perform()?;
    if !interp.is_done() {
        return Err(Error::Failure("Geom2dApiInterpolate failed for miter pcurve"));
    }
    Ok(Arc::new(Curve2d::BSpline(interp.curve()?)))
}

/// Build an exact analytic face on a plane from 4 edges `(ve_start, ue_right, ve_end, ue_left)`
/// forming a CCW loop `v00 -> v10 -> v11 -> v01 -> v00`.
fn build_planar_quad_face(
    v00: &Vertex,
    v10: &Vertex,
    v11: &Vertex,
    v01: &Vertex,
    ve_start: &Edge,
    ue_right: &Edge,
    ve_end: &Edge,
    ue_left: &Edge,
    spine_t: &Vec3,
    tol: f64,
) -> Result<Face> {
    let bb = Builder;
    let p00 = tool::pnt(v00);
    let p10 = tool::pnt(v10);
    let p11 = tool::pnt(v11);
    let p01 = tool::pnt(v01);

    let d_sec_raw = Vec3::from_points(&p00, &p10);
    let d_sec_perp = Vec3(d_sec_raw.xyz() - spine_t.xyz().multiplied(d_sec_raw.dot(spine_t)));
    let mag_sec = d_sec_perp.magnitude();
    if mag_sec < 1e-12 {
        return Err(Error::Failure("Degenerate planar face in miter sweep"));
    }
    let x_dir = Vec3(d_sec_perp.xyz().divided(mag_sec));
    let y_dir = *spine_t;
    let z_dir = x_dir.crossed(&y_dir);
    let ax3 = Ax3::new(p00, Dir::from_vec(z_dir)?, Dir::from_vec(x_dir)?)?;
    let surf: HSurface = Arc::new(Surface::Plane(Plane::new(ax3)));
    let id = Location::default();

    let project_2d = |p: &Pnt| -> Pnt2d {
        let d = Vec3::from_points(&p00, p);
        Pnt2d::new(d.dot(&x_dir), d.dot(&y_dir))
    };

    let q00 = project_2d(&p00);
    let q10 = project_2d(&p10);
    let q11 = project_2d(&p11);
    let q01 = project_2d(&p01);

    let attach_line_pc = |e: &Edge, a: Pnt2d, b: Pnt2d| -> Result<()> {
        let (f, l) = tool::range(e);
        let pc = make_2d_line(a, b, f, l)?;
        bb.update_edge_pcurve(e, Some(pc), Some(&surf), &id, tol)?;
        bb.same_parameter(e, true)?;
        bb.same_range(e, true)?;
        Ok(())
    };

    attach_line_pc(ve_start, q00, q10)?;
    attach_line_pc(ue_right, q10, q11)?;
    attach_line_pc(ve_end, q01, q11)?;
    attach_line_pc(ue_left, q00, q01)?;

    let wire = bb.make_wire();
    bb.add(wire.as_shape(), ve_start.oriented(Orientation::Forward).as_shape())?;
    bb.add(wire.as_shape(), ue_right.oriented(Orientation::Forward).as_shape())?;
    bb.add(wire.as_shape(), ve_end.oriented(Orientation::Reversed).as_shape())?;
    bb.add(wire.as_shape(), ue_left.oriented(Orientation::Reversed).as_shape())?;
    wire.as_shape().set_closed(true);

    let face = bb.make_face(Some(surf.clone()), tol);
    bb.add(face.as_shape(), wire.as_shape())?;
    Ok(face)
}

/// Build an exact analytic miter boundary edge (Circle or Ellipse) for a circular section edge
/// intersected by `plane`.
fn build_circular_boundary_edge(
    center_on_seg: &Pnt,
    radius: f64,
    x_cyl: &Vec3,
    _y_cyl: &Vec3,
    t: &Vec3,
    u0: f64,
    u1: f64,
    is_full: bool,
    v_start: &Vertex,
    v_end: &Vertex,
    plane: &CutPlane,
) -> Result<(Edge, f64, f64)> {
    let cos_alpha = t.dot(&plane.normal);
    if cos_alpha <= 1e-9 {
        return Err(Error::Failure("Miter plane nearly parallel to cylinder axis"));
    }
    let c_pl = project_onto_plane(center_on_seg, t, plane)?;

    if (1.0 - cos_alpha).abs() < 1e-10 {
        // Perpendicular plane -> exact Circle!
        let ax2 = Ax2::new(c_pl, Dir::from_vec(*t)?, Dir::from_vec(*x_cyl)?)?;
        let circ: HCurve = Arc::new(Curve::Circle(Circle::new(ax2, radius)?));
        let mk = MakeEdge::curve_vertices_params(&circ, v_start, v_end, u0, u1)?;
        if !mk.is_done() {
            return Err(Error::Failure("MakeEdge failed for circular boundary"));
        }
        Ok((mk.edge()?.clone(), u0, u1))
    } else {
        // Oblique miter plane -> exact Ellipse!
        // Minor axis b_dir perpendicular to both t and plane.normal
        let b_raw = t.crossed(&plane.normal);
        let b_mag = b_raw.magnitude();
        if b_mag < 1e-12 {
            return Err(Error::Failure("Degenerate miter ellipse axis"));
        }
        let b_dir = Vec3(b_raw.xyz().divided(b_mag));
        // Major axis a_dir in miter plane, perpendicular to b_dir
        let a_dir = plane.normal.crossed(&b_dir);
        let a_dir = Vec3(a_dir.xyz().divided(a_dir.magnitude()));
        // Check orientation: ax2(c_pl, normal, a_dir) has y_el = normal x a_dir = b_dir.
        // Since normal . t > 0, CCW around normal IS CCW around t (du_cyl / dpsi = +1)!
        let major_r = radius / cos_alpha;
        let minor_r = radius;
        let ax2 = Ax2::new(c_pl, Dir::from_vec(plane.normal)?, Dir::from_vec(a_dir)?)?;
        let el_geom = Ellipse::new(ax2, major_r, minor_r)?;
        let y_el = Vec3::from_xyz(el_geom.y_axis().direction().xyz());

        // Compute exact ellipse parameter psi0 corresponding to v_start
        let p_vs = tool::pnt(v_start);
        let rel0 = Vec3::from_points(&c_pl, &p_vs);
        let cx0 = rel0.dot(&a_dir) / major_r;
        let sy0 = rel0.dot(&y_el) / minor_r;
        let psi0 = sy0.atan2(cx0);
        let psi1 = if is_full {
            psi0 + TAU
        } else {
            let p_ve = tool::pnt(v_end);
            let rel1 = Vec3::from_points(&c_pl, &p_ve);
            let cx1 = rel1.dot(&a_dir) / major_r;
            let sy1 = rel1.dot(&y_el) / minor_r;
            let mut p1 = sy1.atan2(cx1);
            // Unwrap to match span (u1 - u0)
            while p1 < psi0 - 1e-9 {
                p1 += TAU;
            }
            if (p1 - psi0 - (u1 - u0)).abs() > 0.5 {
                p1 = psi0 + (u1 - u0);
            }
            p1
        };

        let el_curve: HCurve = Arc::new(Curve::Ellipse(el_geom));
        let mk = MakeEdge::curve_vertices_params(&el_curve, v_start, v_end, psi0, psi1)?;
        if !mk.is_done() {
            return Err(Error::Failure("MakeEdge failed for miter ellipse"));
        }
        Ok((mk.edge()?.clone(), psi0, psi1))
    }
}

/// Attach a 2D pcurve of a planar boundary edge (Circle or Ellipse) onto a CylindricalSurface.
fn attach_cylinder_boundary_pcurve(
    edge: &Edge,
    surf: &HSurface,
    c0: &Pnt,
    x_cyl: &Vec3,
    y_cyl: &Vec3,
    t: &Vec3,
    u0: f64,
    u1: f64,
    tol: f64,
) -> Result<()> {
    let bb = Builder;
    let id = Location::default();
    let (c3d_opt, f, l) = tool::curve_transformed(edge)?;
    let c3d = c3d_opt.ok_or(Error::Failure("Missing 3D curve on boundary edge"))?;

    // Check if the boundary curve is a Circle perpendicular to the cylinder axis -> exact 2D Line!
    let p_f = c3d.value(f)?;
    let p_m = c3d.value(0.5 * (f + l))?;
    let p_q = c3d.value(f + 0.25 * (l - f))?;
    let v_f = Vec3::from_points(c0, &p_f).dot(t);
    let v_m = Vec3::from_points(c0, &p_m).dot(t);
    let v_q = Vec3::from_points(c0, &p_q).dot(t);

    if (v_f - v_m).abs() < 1e-10 && (v_f - v_q).abs() < 1e-10 {
        let pc = make_2d_line(Pnt2d::new(u0, v_f), Pnt2d::new(u1, v_f), f, l)?;
        bb.update_edge_pcurve(edge, Some(pc), Some(surf), &id, tol)?;
        bb.same_parameter(edge, true)?;
        bb.same_range(edge, true)?;
        return Ok(());
    }

    // General miter ellipse on cylinder: u(param) is strictly linear from u0 to u1,
    // and v(param) = (c3d(param) - c0) . t is a pure sinusoid!
    let du_dt = (u1 - u0) / (l - f);
    let eval_uv = |param: f64| -> (f64, f64) {
        let p = c3d.value(param).unwrap_or(p_f);
        let rel = Vec3::from_points(c0, &p);
        let u = u0 + (param - f) * du_dt;
        let v = rel.dot(t);
        (u, v)
    };
    let eval_duv = |param: f64| -> (f64, f64) {
        let dv = c3d
            .d1(param)
            .map(|d| d.d1.dot(t))
            .unwrap_or(0.0);
        (du_dt, dv)
    };

    // Sanity check that our linear u(param) matches actual angle on cylinder
    {
        let p_test = c3d.value(f + 0.25 * (l - f))?;
        let rel = Vec3::from_points(c0, &p_test);
        let px = rel.dot(x_cyl);
        let py = rel.dot(y_cyl);
        let u_actual = py.atan2(px);
        let u_pred = u0 + 0.25 * (u1 - u0);
        let mut diff = (u_actual - u_pred) % TAU;
        if diff > PI {
            diff -= TAU;
        } else if diff < -PI {
            diff += TAU;
        }
        if diff.abs() > 1e-5 {
            return Err(Error::Failure("Miter ellipse pcurve orientation mismatch on cylinder"));
        }
    }

    let n_samples = if (u1 - u0).abs() > PI { 129 } else { 65 };
    let pc = interpolate_cylinder_pcurve(f, l, eval_uv, eval_duv, n_samples)?;
    bb.update_edge_pcurve(edge, Some(pc), Some(surf), &id, tol)?;
    bb.same_parameter(edge, true)?;
    bb.same_range(edge, true)?;
    Ok(())
}

/// Build an exact cylindrical face on `Cyl(Ax3(c0, axis_z, x_cyl), radius)` from
/// `(ve_start, ue_right, ve_end, ue_left)` (with `ue_left == ue_right` seam when `is_full`).
#[allow(clippy::too_many_arguments)]
fn build_cylindrical_sweep_face(
    c0: &Pnt,
    radius: f64,
    x_cyl: &Vec3,
    y_cyl: &Vec3,
    t: &Vec3,
    u0: f64,
    u1: f64,
    is_full: bool,
    ve_start: &Edge,
    ue_right: &Edge,
    ve_end: &Edge,
    ue_left: &Edge,
    tol: f64,
) -> Result<Face> {
    let bb = Builder;
    let id = Location::default();
    let ax3 = Ax3::new(*c0, Dir::from_vec(*t)?, Dir::from_vec(*x_cyl)?)?;
    let cyl = CylindricalSurface::new(ax3, radius)?;
    let surf: HSurface = Arc::new(Surface::Cylinder(cyl));

    attach_cylinder_boundary_pcurve(ve_start, &surf, c0, x_cyl, y_cyl, t, u0, u1, tol)?;
    attach_cylinder_boundary_pcurve(ve_end, &surf, c0, x_cyl, y_cyl, t, u0, u1, tol)?;

    if is_full {
        // ue_left and ue_right are the same seam edge at u = u0 (Reversed) and u = u1 (Forward)
        let (vf, vl) = top_exp::vertices(ue_right, false);
        let v_f = Vec3::from_points(c0, &tool::pnt(&vf)).dot(t);
        let v_l = Vec3::from_points(c0, &tool::pnt(&vl)).dot(t);
        let (rf, rl) = tool::range(ue_right);
        let pc_fwd = make_2d_line(Pnt2d::new(u1, v_f), Pnt2d::new(u1, v_l), rf, rl)?;
        let pc_rev = make_2d_line(Pnt2d::new(u0, v_f), Pnt2d::new(u0, v_l), rf, rl)?;
        bb.update_edge_pcurves(ue_right, Some(pc_fwd), Some(pc_rev), Some(&surf), &id, tol)?;
        bb.same_parameter(ue_right, true)?;
        bb.same_range(ue_right, true)?;
    } else {
        let (vf_r, vl_r) = top_exp::vertices(ue_right, false);
        let v_fr = Vec3::from_points(c0, &tool::pnt(&vf_r)).dot(t);
        let v_lr = Vec3::from_points(c0, &tool::pnt(&vl_r)).dot(t);
        let (rfr, rlr) = tool::range(ue_right);
        let pc_r = make_2d_line(Pnt2d::new(u1, v_fr), Pnt2d::new(u1, v_lr), rfr, rlr)?;
        bb.update_edge_pcurve(ue_right, Some(pc_r), Some(&surf), &id, tol)?;
        bb.same_parameter(ue_right, true)?;
        bb.same_range(ue_right, true)?;

        let (vf_l, vl_l) = top_exp::vertices(ue_left, false);
        let v_fl = Vec3::from_points(c0, &tool::pnt(&vf_l)).dot(t);
        let v_ll = Vec3::from_points(c0, &tool::pnt(&vl_l)).dot(t);
        let (rfl, rll) = tool::range(ue_left);
        let pc_l = make_2d_line(Pnt2d::new(u0, v_fl), Pnt2d::new(u0, v_ll), rfl, rll)?;
        bb.update_edge_pcurve(ue_left, Some(pc_l), Some(&surf), &id, tol)?;
        bb.same_parameter(ue_left, true)?;
        bb.same_range(ue_left, true)?;
    }

    let wire = bb.make_wire();
    bb.add(wire.as_shape(), ve_start.oriented(Orientation::Forward).as_shape())?;
    bb.add(wire.as_shape(), ue_right.oriented(Orientation::Forward).as_shape())?;
    bb.add(wire.as_shape(), ve_end.oriented(Orientation::Reversed).as_shape())?;
    bb.add(wire.as_shape(), ue_left.oriented(Orientation::Reversed).as_shape())?;
    wire.as_shape().set_closed(true);

    let face = bb.make_face(Some(surf.clone()), tol);
    bb.add(face.as_shape(), wire.as_shape())?;
    Ok(face)
}

/// Output grids produced by analytic corner sweeps.
pub(crate) struct CornerSweepResult {
    pub shape: Shape,
    pub faces: ShapeGrid,
    pub u_edges: ShapeGrid,
    pub v_edges: ShapeGrid,
    pub tapes: Vec<Shell>,
}

/// Attempt exact analytic `TransitionStyle::Right` (mitered) or `TransitionStyle::Round`
/// sweep for piecewise-linear spines with constant sections.
pub(crate) fn try_build_corner_sweep(
    loc: &mut LocationLaw,
    sec: &mut dyn SectionLaw,
    transition: TransitionStyle,
    tol3d: f64,
) -> Result<Option<CornerSweepResult>> {
    let Some(segs) = extract_straight_segments(loc)? else {
        return Ok(None);
    };
    let Some(sec_edges) = extract_section_edges(sec)? else {
        return Ok(None);
    };

    match transition {
        TransitionStyle::Right => build_mitered_sweep(loc, sec, &segs, &sec_edges, tol3d),
        TransitionStyle::Round => build_round_sweep(loc, sec, &segs, &sec_edges, tol3d),
        TransitionStyle::Modified => Ok(None),
    }
}

/// Exact analytic `TransitionStyle::Right` (mitered corners) for straight-segment spines
/// and planar sections made of Lines and/or Circles.
fn build_mitered_sweep(
    loc: &LocationLaw,
    sec: &dyn SectionLaw,
    segs: &[StraightSeg],
    sec_edges: &[SecEdgeKind],
    tol3d: f64,
) -> Result<Option<CornerSweepResult>> {
    let nb_path = segs.len();
    let nb_law = sec_edges.len();
    let uclose = sec.is_u_closed();
    let is_closed = loc.is_closed();
    let tol = tol3d.max(confusion());

    // 1. Compute exact cut/miter planes at every spine junction j = 0..=nb_path
    let mut planes = Vec::with_capacity(nb_path + 1);
    let make_miter_plane = |v: Pnt, t_in: &Vec3, t_out: &Vec3| -> Result<Option<CutPlane>> {
        let dot = t_in.dot(t_out);
        if dot > 1.0 - 1e-10 {
            Ok(Some(CutPlane {
                origin: v,
                normal: *t_in,
            }))
        } else {
            let sum = Vec3(t_in.xyz() + t_out.xyz());
            let m = sum.magnitude();
            if m < 1e-9 {
                return Ok(None); // 180° foldback cannot be mitered
            }
            Ok(Some(CutPlane {
                origin: v,
                normal: Vec3(sum.xyz().divided(m)),
            }))
        }
    };

    // Start plane j = 0
    if is_closed {
        let Some(pl) = make_miter_plane(segs[0].p_start, &segs[nb_path - 1].t, &segs[0].t)? else {
            return Ok(None);
        };
        planes.push(pl);
    } else {
        planes.push(CutPlane {
            origin: segs[0].p_start,
            normal: segs[0].t,
        });
    }

    // Interior planes j = 1..nb_path
    for j in 1..nb_path {
        let Some(pl) = make_miter_plane(segs[j].p_start, &segs[j - 1].t, &segs[j].t)? else {
            return Ok(None);
        };
        planes.push(pl);
    }

    // End plane j = nb_path
    if is_closed {
        planes.push(planes[0]);
    } else {
        planes.push(CutPlane {
            origin: segs[nb_path - 1].p_end,
            normal: segs[nb_path - 1].t,
        });
    }

    // 2. Collect local section vertices q_local[0..=nb_law]
    let mut q_local = Vec::with_capacity(nb_law + 1);
    for sk in sec_edges {
        let q = match sk {
            SecEdgeKind::Line { q0, .. } => *q0,
            SecEdgeKind::Circle {
                center,
                radius,
                x_dir,
                y_dir,
                u0,
                ..
            } => {
                let (s, c) = occt_libm::sin_cos(*u0);
                Pnt(center.xyz() + x_dir.xyz().multiplied(radius * c) + y_dir.xyz().multiplied(radius * s))
            }
        };
        q_local.push(q);
    }
    let q_end = match sec_edges.last().unwrap() {
        SecEdgeKind::Line { q1, .. } => *q1,
        SecEdgeKind::Circle {
            center,
            radius,
            x_dir,
            y_dir,
            u1,
            ..
        } => {
            let (s, c) = occt_libm::sin_cos(*u1);
            Pnt(center.xyz() + x_dir.xyz().multiplied(radius * c) + y_dir.xyz().multiplied(radius * s))
        }
    };
    q_local.push(q_end);

    // 3. Build shared vertex grid vertices[isec][j] (0-based: isec in 0..=nb_law, j in 0..=nb_path)
    let bb = Builder;
    let mut v_grid: Vec<Vec<Vertex>> = vec![vec![Vertex::default(); nb_path + 1]; nb_law + 1];

    for j in 0..=nb_path {
        if is_closed && j == nb_path {
            for isec in 0..=nb_law {
                v_grid[isec][nb_path] = v_grid[isec][0].clone();
            }
            continue;
        }
        // Use incoming segment (j-1) if j > 0, else segment 0
        let seg_idx = if j == 0 { 0 } else { j - 1 };
        let seg = &segs[seg_idx];
        let base_pt = if j == 0 { seg.p_start } else { seg.p_end };
        for isec in 0..=nb_law {
            if uclose && isec == nb_law {
                v_grid[nb_law][j] = v_grid[0][j].clone();
                continue;
            }
            let p_on_seg = Pnt(base_pt.xyz() + mat_mul_pnt(&seg.mat, &q_local[isec]).xyz());
            let p_miter = project_onto_plane(&p_on_seg, &seg.t, &planes[j])?;

            // Cross-check compatibility with outgoing segment when j is an interior/closed junction
            let out_idx = if j < nb_path {
                Some(j)
            } else if is_closed {
                Some(0)
            } else {
                None
            };
            if let Some(oi) = out_idx {
                if oi != seg_idx {
                    let oseg = &segs[oi];
                    let p_out =
                        Pnt(oseg.p_start.xyz() + mat_mul_pnt(&oseg.mat, &q_local[isec]).xyz());
                    let p_miter_out = project_onto_plane(&p_out, &oseg.t, &planes[j])?;
                    if p_miter.distance(&p_miter_out) > 1e-4 {
                        // Frame twist incompatibility across corner -> cannot use simple planar miter
                        return Ok(None);
                    }
                }
            }
            v_grid[isec][j] = bb.make_vertex(&p_miter, tol);
        }
    }

    // Verify all rails have strictly positive length along their segment tangent (no self-intersecting miter)
    for ipath in 0..nb_path {
        let seg = &segs[ipath];
        for isec in 0..=nb_law {
            let p0 = tool::pnt(&v_grid[isec][ipath]);
            let p1 = tool::pnt(&v_grid[isec][ipath + 1]);
            let dt = Vec3::from_points(&p0, &p1).dot(&seg.t);
            if dt <= 1e-7 {
                return Ok(None);
            }
        }
    }

    // 4. Build shared V-edges (section/miter curves) at every junction j = 0..=nb_path
    let mut v_edges_grid = ShapeGrid::new(nb_law, nb_path + 1);
    for j in 0..=nb_path {
        if is_closed && j == nb_path {
            for isec in 1..=nb_law {
                v_edges_grid.set(isec, nb_path + 1, v_edges_grid.get(isec, 1).clone());
            }
            continue;
        }
        let seg_idx = if j == 0 { 0 } else { j - 1 };
        let seg = &segs[seg_idx];
        let base_pt = if j == 0 { seg.p_start } else { seg.p_end };
        for isec in 0..nb_law {
            let v1 = &v_grid[isec][j];
            let v2 = &v_grid[isec + 1][j];
            let edge = match &sec_edges[isec] {
                SecEdgeKind::Line { .. } => make_line_edge(v1, v2)?,
                SecEdgeKind::Circle {
                    center,
                    radius,
                    x_dir,
                    y_dir,
                    axis_z,
                    u0,
                    u1,
                    is_full,
                } => {
                    let c_world = Pnt(base_pt.xyz() + mat_mul_pnt(&seg.mat, center).xyz());
                    let ax_world = mat_mul_vec(&seg.mat, axis_z);
                    let mut x_w = mat_mul_vec(&seg.mat, x_dir);
                    let mut y_w = mat_mul_vec(&seg.mat, y_dir);
                    x_w = Vec3(x_w.xyz().divided(x_w.magnitude()));
                    y_w = Vec3(y_w.xyz().divided(y_w.magnitude()));
                    let (eu0, eu1) = if ax_world.dot(&seg.t) < 0.0 {
                        // Flip y so cylinder axis aligns with +t
                        y_w = y_w.reversed();
                        (-u1, -u0)
                    } else {
                        (*u0, *u1)
                    };
                    let (e, _, _) = build_circular_boundary_edge(
                        &c_world,
                        *radius,
                        &x_w,
                        &y_w,
                        &seg.t,
                        eu0,
                        eu1,
                        *is_full,
                        v1,
                        v2,
                        &planes[j],
                    )?;
                    e
                }
            };
            v_edges_grid.set(isec + 1, j + 1, edge.into_shape());
        }
    }

    // 5. Build shared U-edges (straight rails along each segment)
    let mut u_edges_grid = ShapeGrid::new(nb_law + 1, nb_path);
    for ipath in 0..nb_path {
        for isec in 0..=nb_law {
            if uclose && isec == nb_law {
                u_edges_grid.set(nb_law + 1, ipath + 1, u_edges_grid.get(1, ipath + 1).clone());
                continue;
            }
            let e = make_line_edge(&v_grid[isec][ipath], &v_grid[isec][ipath + 1])?;
            u_edges_grid.set(isec + 1, ipath + 1, e.into_shape());
        }
    }

    // 6. Build exact analytic faces
    let mut faces_grid = ShapeGrid::new(nb_law, nb_path);
    let shell = bb.make_shell();
    let tapes: Vec<Shell> = (0..nb_law).map(|_| bb.make_shell()).collect();

    for ipath in 0..nb_path {
        let seg = &segs[ipath];
        for isec in 0..nb_law {
            let ve_start = occt_topo::topods::edge(v_edges_grid.get(isec + 1, ipath + 1))?;
            let ve_end = occt_topo::topods::edge(v_edges_grid.get(isec + 1, ipath + 2))?;
            let ue_left = occt_topo::topods::edge(u_edges_grid.get(isec + 1, ipath + 1))?;
            let ue_right = occt_topo::topods::edge(u_edges_grid.get(isec + 2, ipath + 1))?;

            let face = match &sec_edges[isec] {
                SecEdgeKind::Line { .. } => build_planar_quad_face(
                    &v_grid[isec][ipath],
                    &v_grid[isec + 1][ipath],
                    &v_grid[isec + 1][ipath + 1],
                    &v_grid[isec][ipath + 1],
                    &ve_start,
                    &ue_right,
                    &ve_end,
                    &ue_left,
                    &seg.t,
                    tol,
                )?,
                SecEdgeKind::Circle {
                    center,
                    radius,
                    x_dir,
                    y_dir,
                    axis_z,
                    u0,
                    u1,
                    is_full,
                } => {
                    let c0 = Pnt(seg.p_start.xyz() + mat_mul_pnt(&seg.mat, center).xyz());
                    let ax_world = mat_mul_vec(&seg.mat, axis_z);
                    let mut x_w = mat_mul_vec(&seg.mat, x_dir);
                    let mut y_w = mat_mul_vec(&seg.mat, y_dir);
                    x_w = Vec3(x_w.xyz().divided(x_w.magnitude()));
                    y_w = Vec3(y_w.xyz().divided(y_w.magnitude()));
                    let (eu0, eu1, rev_face) = if ax_world.dot(&seg.t) < 0.0 {
                        y_w = y_w.reversed();
                        (-u1, -u0, true)
                    } else {
                        (*u0, *u1, false)
                    };
                    let mut f = build_cylindrical_sweep_face(
                        &c0,
                        *radius,
                        &x_w,
                        &y_w,
                        &seg.t,
                        eu0,
                        eu1,
                        *is_full,
                        &ve_start,
                        &ue_right,
                        &ve_end,
                        &ue_left,
                        tol,
                    )?;
                    if rev_face {
                        f = f.reversed();
                    }
                    f
                }
            };

            let f_shape = face.into_shape();
            bb.add(shell.as_shape(), &f_shape)?;
            bb.add(tapes[isec].as_shape(), &f_shape)?;
            faces_grid.set(isec + 1, ipath + 1, f_shape);
        }
    }

    let shell_shape = shell.into_shape();
    if is_closed && uclose {
        shell_shape.set_closed(true);
    }

    Ok(Some(CornerSweepResult {
        shape: shell_shape,
        faces: faces_grid,
        u_edges: u_edges_grid,
        v_edges: v_edges_grid,
        tapes,
    }))
}

/// Exact analytic `TransitionStyle::Round` sweep for a circular section centered on
/// a straight-segment spine (e.g., `sweep/round-cornered-pipe`).
///
/// At each sharp corner `V_k` between incoming tangent `t_in` and outgoing tangent `t_out`:
/// - Hinge axis `u_k = normalize(t_in x t_out)`, turn angle `theta_k in (0, pi)`.
/// - Outside half of the corner is filled by an exact `SphericalSurface` lune of radius `R`
///   spanning `theta_k` between the flat end semicircles of the two cylinders.
/// - Inside half of the corner trims both cylinders cleanly along their exact intersection
///   half-ellipse in the miter plane `n_miter = normalize(t_in + t_out)`.
fn build_round_sweep(
    loc: &LocationLaw,
    sec: &dyn SectionLaw,
    segs: &[StraightSeg],
    sec_edges: &[SecEdgeKind],
    tol3d: f64,
) -> Result<Option<CornerSweepResult>> {
    // Currently supports single-edge full circle section centered on the spine
    if sec_edges.len() != 1 || !sec.is_u_closed() {
        return Ok(None);
    }
    let SecEdgeKind::Circle {
        center,
        radius,
        is_full: true,
        ..
    } = sec_edges[0]
    else {
        return Ok(None);
    };
    // Center must lie on the spine (distance to local origin <= tol)
    if center.distance(&Pnt::new(0.0, 0.0, 0.0)) > 1e-6 * radius.max(1.0) {
        return Ok(None);
    }

    let nb_path = segs.len();
    let is_closed = loc.is_closed();
    let tol = tol3d.max(confusion());
    let bb = Builder;
    let id = Location::default();

    // Check all corners and compute their hinge axes; require coplanar corners (same hinge +/- u)
    // or at most one corner per segment end so seams stay aligned without extra splits.
    struct CornerInfo {
        u: Vec3,         // hinge axis = normalize(t_in x t_out)
        theta: f64,      // turn angle in (0, pi)
        v_north: Vertex, // V + R * u
        v_south: Vertex, // V - R * u
        e_semi_in: Edge,
        e_semi_out: Edge,
        e_ell_in: Edge,
        sphere_face: Face,
    }

    let build_corner = |v: Pnt, t_in: &Vec3, t_out: &Vec3| -> Result<Option<CornerInfo>> {
        let dot = t_in.dot(t_out).clamp(-1.0, 1.0);
        if dot > 1.0 - 1e-10 {
            return Ok(None); // Smooth G1 junction, not a sharp corner
        }
        let cross = t_in.crossed(t_out);
        let cmag = cross.magnitude();
        if cmag < 1e-9 {
            return Err(Error::Failure("180-degree foldback in round corner sweep"));
        }
        let u = Vec3(cross.xyz().divided(cmag));
        let theta = dot.acos();
        let sum = Vec3(t_in.xyz() + t_out.xyz());
        let smag = sum.magnitude();
        if smag < 1e-9 {
            return Err(Error::Failure("180-degree foldback in round corner sweep"));
        }
        let n_miter = Vec3(sum.xyz().divided(smag));
        let diff = Vec3(t_out.xyz() - t_in.xyz());
        let w_in = Vec3(diff.xyz().divided(diff.magnitude()));
        let out_in = t_in.crossed(&u);

        let p_north = Pnt(v.xyz() + u.xyz().multiplied(radius));
        let p_south = Pnt(v.xyz() - u.xyz().multiplied(radius));
        let v_north = bb.make_vertex(&p_north, tol);
        let v_south = bb.make_vertex(&p_south, tol);

        // Semicircle on incoming end plane: Ax2(V, t_in, +u), parameter [0, pi]
        // psi=0 -> V_north, psi=pi/2 -> V + R*out_in (outside), psi=pi -> V_south
        let c_in: HCurve = Arc::new(Curve::Circle(Circle::new(
            Ax2::new(v, Dir::from_vec(*t_in)?, Dir::from_vec(u)?)?,
            radius,
        )?));
        let mk_in = MakeEdge::curve_vertices_params(&c_in, &v_north, &v_south, 0.0, PI)?;
        let e_semi_in = mk_in.edge()?.clone();

        // Semicircle on outgoing start plane: Ax2(V, t_out, +u), parameter [0, pi]
        let c_out: HCurve = Arc::new(Curve::Circle(Circle::new(
            Ax2::new(v, Dir::from_vec(*t_out)?, Dir::from_vec(u)?)?,
            radius,
        )?));
        let mk_out = MakeEdge::curve_vertices_params(&c_out, &v_north, &v_south, 0.0, PI)?;
        let e_semi_out = mk_out.edge()?.clone();

        // Inside half-ellipse in miter plane: Ax2(V, n_miter, w_in), a = R/cos(theta/2), b = R
        // y_el = n_miter x w_in = +u.
        // Parameter [-pi/2, +pi/2]: -pi/2 -> V_south, 0 -> inside crotch, +pi/2 -> V_north!
        let cos_half = occt_libm::cos(0.5 * theta);
        let major_r = radius / cos_half;
        let minor_r = radius;
        let el: HCurve = Arc::new(Curve::Ellipse(Ellipse::new(
            Ax2::new(v, Dir::from_vec(n_miter)?, Dir::from_vec(w_in)?)?,
            major_r,
            minor_r,
        )?));
        let mk_el = MakeEdge::curve_vertices_params(&el, &v_south, &v_north, -FRAC_PI_2, FRAC_PI_2)?;
        let e_ell_in = mk_el.edge()?.clone();

        // Exact SphericalSurface lune patch: Ax3(V, Z = u, X = out_in)
        // Y = Z x X = u x (t_in x u) = +t_in.
        // u_s in [0, theta], v_s in [-pi/2, +pi/2].
        let sph = SphericalSurface::new(
            Ax3::new(v, Dir::from_vec(u)?, Dir::from_vec(out_in)?)?,
            radius,
        )?;
        let surf_sph: HSurface = Arc::new(Surface::Sphere(sph));

        // Left meridian u_s = 0: e_semi_in (psi in [0, pi]) maps to v_s = pi/2 - psi!
        let pc_left = make_2d_line(
            Pnt2d::new(0.0, FRAC_PI_2),
            Pnt2d::new(0.0, -FRAC_PI_2),
            0.0,
            PI,
        )?;
        bb.update_edge_pcurve(&e_semi_in, Some(pc_left), Some(&surf_sph), &id, tol)?;
        bb.same_parameter(&e_semi_in, true)?;
        bb.same_range(&e_semi_in, true)?;

        // Right meridian u_s = theta: e_semi_out (psi in [0, pi]) maps to v_s = pi/2 - psi!
        let pc_right = make_2d_line(
            Pnt2d::new(theta, FRAC_PI_2),
            Pnt2d::new(theta, -FRAC_PI_2),
            0.0,
            PI,
        )?;
        bb.update_edge_pcurve(&e_semi_out, Some(pc_right), Some(&surf_sph), &id, tol)?;
        bb.same_parameter(&e_semi_out, true)?;
        bb.same_range(&e_semi_out, true)?;

        // Degenerate south pole edge: v_s = -pi/2, u_s in [0, theta]
        let e_south = bb.make_edge(None, tol);
        bb.add(e_south.as_shape(), v_south.oriented(Orientation::Forward).as_shape())?;
        bb.add(e_south.as_shape(), v_south.oriented(Orientation::Reversed).as_shape())?;
        bb.degenerated(&e_south, true)?;
        bb.range(&e_south, 0.0, theta, false)?;
        let pc_south = make_2d_line(
            Pnt2d::new(0.0, -FRAC_PI_2),
            Pnt2d::new(theta, -FRAC_PI_2),
            0.0,
            theta,
        )?;
        bb.update_edge_pcurve(&e_south, Some(pc_south), Some(&surf_sph), &id, tol)?;
        bb.same_parameter(&e_south, true)?;
        bb.same_range(&e_south, true)?;

        // Degenerate north pole edge: v_s = +pi/2, u_s in [0, theta] (used Reversed in CCW loop)
        let e_north = bb.make_edge(None, tol);
        bb.add(e_north.as_shape(), v_north.oriented(Orientation::Forward).as_shape())?;
        bb.add(e_north.as_shape(), v_north.oriented(Orientation::Reversed).as_shape())?;
        bb.degenerated(&e_north, true)?;
        bb.range(&e_north, 0.0, theta, false)?;
        let pc_north = make_2d_line(
            Pnt2d::new(0.0, FRAC_PI_2),
            Pnt2d::new(theta, FRAC_PI_2),
            0.0,
            theta,
        )?;
        bb.update_edge_pcurve(&e_north, Some(pc_north), Some(&surf_sph), &id, tol)?;
        bb.same_parameter(&e_north, true)?;
        bb.same_range(&e_north, true)?;

        // CCW wire on sphere:
        // e_south (FWD: u 0->theta, v=-pi/2) -> e_semi_out (REV: u=theta, v -pi/2->+pi/2)
        // -> e_north (REV: u theta->0, v=+pi/2) -> e_semi_in (FWD: u=0, v +pi/2->-pi/2)
        let wire_sph = bb.make_wire();
        bb.add(wire_sph.as_shape(), e_south.oriented(Orientation::Forward).as_shape())?;
        bb.add(wire_sph.as_shape(), e_semi_out.oriented(Orientation::Reversed).as_shape())?;
        bb.add(wire_sph.as_shape(), e_north.oriented(Orientation::Reversed).as_shape())?;
        bb.add(wire_sph.as_shape(), e_semi_in.oriented(Orientation::Forward).as_shape())?;
        wire_sph.as_shape().set_closed(true);

        let sphere_face = bb.make_face(Some(surf_sph.clone()), tol);
        bb.add(sphere_face.as_shape(), wire_sph.as_shape())?;

        Ok(Some(CornerInfo {
            u,
            theta,
            v_north,
            v_south,
            e_semi_in,
            e_semi_out,
            e_ell_in,
            sphere_face,
        }))
    };

    // Build corners at junctions j = 0..=nb_path
    let mut corners: Vec<Option<CornerInfo>> = Vec::with_capacity(nb_path + 1);
    let mut common_u: Option<Vec3> = None;

    for j in 0..=nb_path {
        let info = if j == 0 {
            if is_closed {
                build_corner(segs[0].p_start, &segs[nb_path - 1].t, &segs[0].t)?
            } else {
                None
            }
        } else if j == nb_path {
            None // If closed, handled via corners[0]
        } else {
            build_corner(segs[j].p_start, &segs[j - 1].t, &segs[j].t)?
        };
        if let Some(ref c) = info {
            if let Some(ref cu) = common_u {
                // Require parallel hinge axis across corners so cylinder seams align directly
                if cu.dot(&c.u).abs() < 1.0 - 1e-7 {
                    return Ok(None);
                }
            } else {
                common_u = Some(c.u);
            }
        }
        corners.push(info);
    }

    let Some(ref_u) = common_u else {
        return Ok(None);
    };

    // Verify no segment is shorter than the inside miter cut
    for ipath in 0..nb_path {
        let mut cut = 0.0;
        if let Some(ref c) = corners[ipath] {
            cut += radius * (0.5 * c.theta).tan();
        }
        let end_idx = if is_closed && ipath + 1 == nb_path {
            0
        } else {
            ipath + 1
        };
        if let Some(ref c) = corners[end_idx] {
            cut += radius * (0.5 * c.theta).tan();
        }
        if cut >= segs[ipath].length - 1e-6 {
            return Ok(None);
        }
    }

    // Build flat boundary circles for non-corner junctions (open ends or G1 junctions)
    let mut flat_circles: Vec<Option<(Vertex, Edge)>> = vec![None; nb_path + 1];
    for j in 0..=nb_path {
        if j == nb_path && is_closed {
            continue;
        }
        if corners[j].is_some() {
            continue;
        }
        let seg = if j == 0 { &segs[0] } else { &segs[j - 1] };
        let center_pt = if j == 0 { seg.p_start } else { seg.p_end };
        let p_seam = Pnt(center_pt.xyz() + ref_u.xyz().multiplied(radius));
        let v_seam = bb.make_vertex(&p_seam, tol);
        let circ: HCurve = Arc::new(Curve::Circle(Circle::new(
            Ax2::new(center_pt, Dir::from_vec(seg.t)?, Dir::from_vec(ref_u)?)?,
            radius,
        )?));
        let mk = MakeEdge::curve_vertices_params(&circ, &v_seam, &v_seam, 0.0, TAU)?;
        flat_circles[j] = Some((v_seam, mk.edge()?.clone()));
    }

    let mut faces_grid = ShapeGrid::new(1, nb_path);
    let mut u_edges_grid = ShapeGrid::new(2, nb_path);
    let mut v_edges_grid = ShapeGrid::new(1, nb_path + 1);
    let shell = bb.make_shell();
    let tape = bb.make_shell();

    // Populate open-end v_edges so PipeShell::make_solid caps them cleanly!
    if !is_closed {
        if let Some((_, ref e_start)) = flat_circles[0] {
            v_edges_grid.set(1, 1, e_start.as_shape().clone());
        }
        if let Some((_, ref e_end)) = flat_circles[nb_path] {
            v_edges_grid.set(1, nb_path + 1, e_end.as_shape().clone());
        }
    }

    // Build each cylindrical segment face
    for ipath in 0..nb_path {
        let seg = &segs[ipath];
        let start_j = ipath;
        let end_j = if is_closed && ipath + 1 == nb_path {
            0
        } else {
            ipath + 1
        };

        // Cylinder surface Ax3(p_start, t, ref_u):
        // u=0 is at +ref_u (v_north when c.u == +ref_u, or v_south when c.u == -ref_u)
        let x_cyl = ref_u;
        let y_cyl = seg.t.crossed(&x_cyl);
        let cyl = CylindricalSurface::new(
            Ax3::new(seg.p_start, Dir::from_vec(seg.t)?, Dir::from_vec(x_cyl)?)?,
            radius,
        )?;
        let surf_cyl: HSurface = Arc::new(Surface::Cylinder(cyl));

        let seam_v_start = if let Some(ref c) = corners[start_j] {
            if c.u.dot(&ref_u) > 0.0 {
                c.v_north.clone()
            } else {
                c.v_south.clone()
            }
        } else {
            flat_circles[start_j].as_ref().unwrap().0.clone()
        };
        let seam_v_end = if let Some(ref c) = corners[end_j] {
            if c.u.dot(&ref_u) > 0.0 {
                c.v_north.clone()
            } else {
                c.v_south.clone()
            }
        } else {
            flat_circles[end_j].as_ref().unwrap().0.clone()
        };

        // Seam edge along u=0 and u=2*pi from v=0 to v=seg.length
        let e_seam = make_line_edge(&seam_v_start, &seam_v_end)?;
        let (rf, rl) = tool::range(&e_seam);
        let pc_fwd = make_2d_line(Pnt2d::new(TAU, 0.0), Pnt2d::new(TAU, seg.length), rf, rl)?;
        let pc_rev = make_2d_line(Pnt2d::new(0.0, 0.0), Pnt2d::new(0.0, seg.length), rf, rl)?;
        bb.update_edge_pcurves(&e_seam, Some(pc_fwd), Some(pc_rev), Some(&surf_cyl), &id, tol)?;
        bb.same_parameter(&e_seam, true)?;
        bb.same_range(&e_seam, true)?;

        u_edges_grid.set(1, ipath + 1, e_seam.as_shape().clone());
        u_edges_grid.set(2, ipath + 1, e_seam.as_shape().clone());

        let wire = bb.make_wire();

        // 1. Start boundary (u: 0 -> 2*pi, FORWARD in CCW loop)
        if let Some(ref c) = corners[start_j] {
            let same_u = c.u.dot(&ref_u) > 0.0;
            if same_u {
                // u in [0, pi]: e_semi_out (FWD, v=0); u in [pi, 2*pi]: e_ell_in (FWD)
                let pc_semi = make_2d_line(Pnt2d::new(0.0, 0.0), Pnt2d::new(PI, 0.0), 0.0, PI)?;
                bb.update_edge_pcurve(&c.e_semi_out, Some(pc_semi), Some(&surf_cyl), &id, tol)?;
                attach_cylinder_boundary_pcurve(
                    &c.e_ell_in,
                    &surf_cyl,
                    &seg.p_start,
                    &x_cyl,
                    &y_cyl,
                    &seg.t,
                    PI,
                    TAU,
                    tol,
                )?;
                bb.add(wire.as_shape(), c.e_semi_out.oriented(Orientation::Forward).as_shape())?;
                bb.add(wire.as_shape(), c.e_ell_in.oriented(Orientation::Forward).as_shape())?;
            } else {
                // c.u == -ref_u: u=0 is v_south, u=pi is v_north
                // u in [0, pi]: e_ell_in (FWD, v_south -> v_north)
                // u in [pi, 2*pi]: e_semi_out (FWD, v_north -> v_south)
                attach_cylinder_boundary_pcurve(
                    &c.e_ell_in,
                    &surf_cyl,
                    &seg.p_start,
                    &x_cyl,
                    &y_cyl,
                    &seg.t,
                    0.0,
                    PI,
                    tol,
                )?;
                let pc_semi = make_2d_line(Pnt2d::new(PI, 0.0), Pnt2d::new(TAU, 0.0), 0.0, PI)?;
                bb.update_edge_pcurve(&c.e_semi_out, Some(pc_semi), Some(&surf_cyl), &id, tol)?;
                bb.add(wire.as_shape(), c.e_ell_in.oriented(Orientation::Forward).as_shape())?;
                bb.add(wire.as_shape(), c.e_semi_out.oriented(Orientation::Forward).as_shape())?;
            }
        } else {
            let (_, ref e_c) = flat_circles[start_j].as_ref().unwrap();
            let pc = make_2d_line(Pnt2d::new(0.0, 0.0), Pnt2d::new(TAU, 0.0), 0.0, TAU)?;
            bb.update_edge_pcurve(e_c, Some(pc), Some(&surf_cyl), &id, tol)?;
            bb.same_parameter(e_c, true)?;
            bb.same_range(e_c, true)?;
            bb.add(wire.as_shape(), e_c.oriented(Orientation::Forward).as_shape())?;
        }

        // 2. Right seam (u = 2*pi, v: 0 -> L, FORWARD)
        bb.add(wire.as_shape(), e_seam.oriented(Orientation::Forward).as_shape())?;

        // 3. End boundary (u: 2*pi -> 0, REVERSED in CCW loop)
        if let Some(ref c) = corners[end_j] {
            let same_u = c.u.dot(&ref_u) > 0.0;
            if same_u {
                // u in [0, pi]: e_semi_in (v = L); u in [pi, 2*pi]: e_ell_in
                // Traversed in reverse: e_ell_in (REV: 2*pi -> pi), then e_semi_in (REV: pi -> 0)
                attach_cylinder_boundary_pcurve(
                    &c.e_ell_in,
                    &surf_cyl,
                    &seg.p_start,
                    &x_cyl,
                    &y_cyl,
                    &seg.t,
                    PI,
                    TAU,
                    tol,
                )?;
                let pc_semi = make_2d_line(
                    Pnt2d::new(0.0, seg.length),
                    Pnt2d::new(PI, seg.length),
                    0.0,
                    PI,
                )?;
                bb.update_edge_pcurve(&c.e_semi_in, Some(pc_semi), Some(&surf_cyl), &id, tol)?;
                bb.add(wire.as_shape(), c.e_ell_in.oriented(Orientation::Reversed).as_shape())?;
                bb.add(wire.as_shape(), c.e_semi_in.oriented(Orientation::Reversed).as_shape())?;
            } else {
                // u in [0, pi]: e_ell_in; u in [pi, 2*pi]: e_semi_in
                // Traversed in reverse: e_semi_in (REV: 2*pi -> pi), then e_ell_in (REV: pi -> 0)
                let pc_semi = make_2d_line(
                    Pnt2d::new(PI, seg.length),
                    Pnt2d::new(TAU, seg.length),
                    0.0,
                    PI,
                )?;
                bb.update_edge_pcurve(&c.e_semi_in, Some(pc_semi), Some(&surf_cyl), &id, tol)?;
                attach_cylinder_boundary_pcurve(
                    &c.e_ell_in,
                    &surf_cyl,
                    &seg.p_start,
                    &x_cyl,
                    &y_cyl,
                    &seg.t,
                    0.0,
                    PI,
                    tol,
                )?;
                bb.add(wire.as_shape(), c.e_semi_in.oriented(Orientation::Reversed).as_shape())?;
                bb.add(wire.as_shape(), c.e_ell_in.oriented(Orientation::Reversed).as_shape())?;
            }
        } else {
            let (_, ref e_c) = flat_circles[end_j].as_ref().unwrap();
            let pc = make_2d_line(
                Pnt2d::new(0.0, seg.length),
                Pnt2d::new(TAU, seg.length),
                0.0,
                TAU,
            )?;
            bb.update_edge_pcurve(e_c, Some(pc), Some(&surf_cyl), &id, tol)?;
            bb.same_parameter(e_c, true)?;
            bb.same_range(e_c, true)?;
            bb.add(wire.as_shape(), e_c.oriented(Orientation::Reversed).as_shape())?;
        }

        // 4. Left seam (u = 0, v: L -> 0, REVERSED)
        bb.add(wire.as_shape(), e_seam.oriented(Orientation::Reversed).as_shape())?;
        wire.as_shape().set_closed(true);

        let face = bb.make_face(Some(surf_cyl.clone()), tol);
        bb.add(face.as_shape(), wire.as_shape())?;
        let f_shape = face.into_shape();
        bb.add(shell.as_shape(), &f_shape)?;
        bb.add(tape.as_shape(), &f_shape)?;
        faces_grid.set(1, ipath + 1, f_shape);
    }

    // Add all spherical corner patches to the shell
    for c in corners.into_iter().flatten() {
        let sf = c.sphere_face.into_shape();
        bb.add(shell.as_shape(), &sf)?;
        bb.add(tape.as_shape(), &sf)?;
    }

    let shell_shape = shell.into_shape();
    if is_closed {
        shell_shape.set_closed(true);
    }

    Ok(Some(CornerSweepResult {
        shape: shell_shape,
        faces: faces_grid,
        u_edges: u_edges_grid,
        v_edges: v_edges_grid,
        tapes: vec![tape],
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::api::MakePipeShell;
    use crate::TransitionMode;
    use occt_brepbuilder::{MakeEdge as BMakeEdge, MakePolygon};
    use occt_brepbuilder2::make_wire::MakeWire;
    use occt_check::analyzer::Analyzer;
    use occt_gprop::{surface_properties, volume_properties};

    fn check_solid(name: &str, shape: &Shape, exp_vol: f64, exp_area: f64) {
        let vol = volume_properties(shape, false, false).expect("volume_properties").mass();
        let area = surface_properties(shape, false).expect("surface_properties").mass();
        println!("{name}: vol={vol:.10} (exp {exp_vol:.10}, err={:.3e}), area={area:.10} (exp {exp_area:.10}, err={:.3e})",
            (vol - exp_vol).abs(), (area - exp_area).abs());
        if let Ok(analyzer) = Analyzer::new(shape, false) {
            assert!(
                analyzer.is_valid(shape).unwrap_or(false),
                "{name}: BRepCheck_Analyzer failed!"
            );
        }
        assert!(
            (vol - exp_vol).abs() <= 1e-4 * exp_vol.max(1.0),
            "{name}: volume mismatch got={vol:.10} expected={exp_vol:.10} (diff={:.3e})",
            (vol - exp_vol).abs()
        );
        assert!(
            (area - exp_area).abs() <= 1e-4 * exp_area.max(1.0),
            "{name}: area mismatch got={area:.10} expected={exp_area:.10} (diff={:.3e})",
            (area - exp_area).abs()
        );
    }

    fn make_circle_wire(ax2: Ax2, r: f64) -> occt_topo::topods::Wire {
        let c: HCurve = Arc::new(Curve::Circle(Circle::new(ax2, r).unwrap()));
        let e = BMakeEdge::curve(&c).unwrap().edge().unwrap().clone();
        MakeWire::from_edges(&[e]).unwrap().wire().unwrap().clone()
    }

    #[test]
    fn test_mitered_elbow() {
        let run = 40.0;
        let h = 5.0;
        let turn = 120.0_f64.to_radians();
        let (sin_turn, cos_turn) = occt_libm::sin_cos(turn);
        let path = MakePolygon::from_points(
            &[
                Pnt::new(0.0, 0.0, 0.0),
                Pnt::new(run, 0.0, 0.0),
                Pnt::new(run + run * cos_turn, run * sin_turn, 0.0),
            ],
            false,
        )
        .unwrap()
        .wire()
        .unwrap()
        .clone();
        let square = MakePolygon::from_points(
            &[
                Pnt::new(0.0, -h, -h),
                Pnt::new(0.0, h, -h),
                Pnt::new(0.0, h, h),
                Pnt::new(0.0, -h, h),
            ],
            true,
        )
        .unwrap()
        .wire()
        .unwrap()
        .clone();

        let mut pipe = MakePipeShell::new(&path);
        pipe.set_mode_binormal(&Dir::new(0.0, 0.0, 1.0).unwrap()).unwrap();
        pipe.set_transition_mode(TransitionMode::Right);
        pipe.add(square.as_shape(), false, false).unwrap();
        pipe.build().unwrap();
        assert!(pipe.is_done());
        assert!(pipe.make_solid().unwrap());
        check_solid("mitered_elbow", pipe.shape(), 8000.0, 3400.0);
    }

    #[test]
    fn test_mitered_picture_frame() {
        let (w, h) = (30.0, 20.0);
        let section_pts = [
            (0.0, 2.0),
            (3.0, 2.0),
            (3.0, 0.0),
            (8.0, 0.0),
            (8.0, 6.0),
            (0.0, 6.0),
        ];
        let path = MakePolygon::from_points(
            &[
                Pnt::new(0.0, -h, 0.0),
                Pnt::new(w, -h, 0.0),
                Pnt::new(w, h, 0.0),
                Pnt::new(-w, h, 0.0),
                Pnt::new(-w, -h, 0.0),
            ],
            true,
        )
        .unwrap()
        .wire()
        .unwrap()
        .clone();
        let sec_pts: Vec<Pnt> = section_pts
            .iter()
            .map(|&(s, z)| Pnt::new(0.0, -h - s, z))
            .collect();
        let section = MakePolygon::from_points(&sec_pts, true).unwrap().wire().unwrap().clone();

        let mut pipe = MakePipeShell::new(&path);
        pipe.set_mode_binormal(&Dir::new(0.0, 0.0, 1.0).unwrap()).unwrap();
        pipe.set_transition_mode(TransitionMode::Right);
        pipe.add(section.as_shape(), false, false).unwrap();
        pipe.build().unwrap();
        assert!(pipe.is_done());
        assert!(pipe.make_solid().unwrap());
        check_solid("mitered_picture_frame", pipe.shape(), 9864.0, 6544.0);
    }

    #[test]
    fn test_mitered_pipe_on_cube_edges() {
        let side = 30.0;
        let r = 2.0;
        let path = MakePolygon::from_points(
            &[
                Pnt::new(0.0, 0.0, 0.0),
                Pnt::new(side, 0.0, 0.0),
                Pnt::new(side, side, 0.0),
                Pnt::new(side, side, side),
            ],
            false,
        )
        .unwrap()
        .wire()
        .unwrap()
        .clone();
        let section = make_circle_wire(
            Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap()),
            r,
        );
        let mut pipe = MakePipeShell::new(&path);
        pipe.set_transition_mode(TransitionMode::Right);
        pipe.add(section.as_shape(), false, false).unwrap();
        pipe.build().unwrap();
        assert!(pipe.is_done());
        assert!(pipe.make_solid().unwrap());
        check_solid("mitered_pipe_on_cube_edges", pipe.shape(), 360.0 * PI, 368.0 * PI);
    }

    #[test]
    fn test_round_cornered_pipe() {
        let run = 30.0;
        let r = 3.0;
        let path = MakePolygon::from_points(
            &[
                Pnt::new(-run, 0.0, 0.0),
                Pnt::new(0.0, 0.0, 0.0),
                Pnt::new(0.0, run, 0.0),
            ],
            false,
        )
        .unwrap()
        .wire()
        .unwrap()
        .clone();
        let section = make_circle_wire(
            Ax2::from_pnt_dir(Pnt::new(-run, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap()),
            r,
        );
        let mut pipe = MakePipeShell::new(&path);
        pipe.set_transition_mode(TransitionMode::Round);
        pipe.add(section.as_shape(), false, false).unwrap();
        pipe.build().unwrap();
        assert!(pipe.is_done());
        assert!(pipe.make_solid().unwrap());
        check_solid("round_cornered_pipe", pipe.shape(), 549.0 * PI - 36.0, 387.0 * PI - 36.0);
    }
}
