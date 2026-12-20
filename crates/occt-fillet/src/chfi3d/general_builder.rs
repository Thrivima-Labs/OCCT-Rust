// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! General analytical solid fillet and chamfer builder using exact swept/revolved
//! tool solids (`occt-prim`) and Boolean operations (`occt-bop`), verified with
//! `occt-classify::brep_class3d::SolidClassifier` and `occt-check::Analyzer`.
//!
//! Handles arbitrary manifold solids (plates with holes, L-brackets, extruded polygons,
//! tubes, stepped shafts, bosses on plates, multi-edge & connected corner chains):
//! - Planar-Planar straight edges (convex & concave, any dihedral angle `0 < θ < π`)
//! - Plane-Cylinder circular edges (convex & concave: outer rims, hole rims, boss bases,
//!   blind-hole bottoms; full circles and partial circular arcs)
//! - Multi-edge sequences with geometric edge rematching & history tracking across BOP steps.

use std::collections::HashSet;
use std::f64::consts::PI;
use std::sync::Arc;

use occt_blend::chfids::ChamfMethod;
use occt_bop::{Cut, Fuse};
use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface};
use occt_check::Analyzer;
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::geom2d::{Circle2d, Curve2d, Line2d};
use occt_geom::{Circle, Curve, CurveType, Line, Plane, Surface, SurfaceType};
use occt_gp::{elslib, precision, Ax1, Ax2, Ax2d, Ax3, Circ, Dir, Dir2d, Lin, Lin2d, Pln, Pnt, Pnt2d, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::prism::MakePrism;
use occt_prim::MakeRevol;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_abs::State;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face, Iterator as TIterator};
use occt_topo::{
    Builder as BRepBuilder, Edge, Face, IndexedDataMapOfShape, IndexedDataMapOfShapeListOfShape,
    IndexedMapOfShape, Location, Orientation, Shape, ShapeEnum, Vertex,
};

use crate::chfi3d::solid_builder::{ChamferEdgeSpec, FilletEdgeSpec, FilletHistory};
use crate::error::{Error, Result};

const TOL: f64 = precision::confusion();

/// Geometric fingerprint of a face so we can identify `ref_face` or adjacent faces
/// across sequential BOP rebuilds.
#[derive(Clone, Debug)]
enum FaceFingerprint {
    Plane { origin: Pnt, normal: Dir },
    Cylinder { origin: Pnt, axis: Dir, radius: f64 },
    Other(usize),
}

impl FaceFingerprint {
    fn from_face(f: &Face) -> Self {
        if let Ok(bas) = BRepAdaptorSurface::new(f, false) {
            match bas.get_type() {
                SurfaceType::Plane => {
                    if let Ok(pln) = bas.plane() {
                        return Self::Plane {
                            origin: *pln.location(),
                            normal: *pln.axis().direction(),
                        };
                    }
                }
                SurfaceType::Cylinder => {
                    if let Ok(cyl) = bas.cylinder() {
                        return Self::Cylinder {
                            origin: *cyl.location(),
                            axis: *cyl.axis().direction(),
                            radius: cyl.radius(),
                        };
                    }
                }
                _ => {}
            }
        }
        Self::Other(f.as_shape().tshape_addr())
    }

    fn matches(&self, other: &FaceFingerprint) -> bool {
        match (self, other) {
            (
                Self::Plane { origin: o1, normal: n1 },
                Self::Plane { origin: o2, normal: n2 },
            ) => {
                if n1.dot(n2).abs() < 1.0 - 1e-4 {
                    return false;
                }
                let d = Vec3::from_points(o1, o2).dot(&Vec3::from_dir(n1)).abs();
                d < 1e-4
            }
            (
                Self::Cylinder { origin: o1, axis: a1, radius: r1 },
                Self::Cylinder { origin: o2, axis: a2, radius: r2 },
            ) => {
                if (r1 - r2).abs() > 1e-4 || a1.dot(a2).abs() < 1.0 - 1e-4 {
                    return false;
                }
                let v = Vec3::from_points(o1, o2);
                let ax = Vec3::from_dir(a1);
                let perp = v.subtracted(&ax.scaled(v.dot(&ax)));
                perp.magnitude() < 1e-4
            }
            (Self::Other(a), Self::Other(b)) => a == b,
            _ => false,
        }
    }
}

/// Normalized fillet or chamfer operation parameters.
#[derive(Clone, Debug)]
enum OpParams {
    Fillet {
        r: f64,
    },
    Chamfer {
        method: ChamfMethod,
        d1: f64,
        d2: f64,
        angle: f64,
        ref_face_fp: Option<FaceFingerprint>,
    },
}

/// Pre-classified edge geometry extracted from the input solid.
#[derive(Clone, Debug)]
enum PreparedGeom {
    /// Straight edge shared by two planar faces.
    PlanarPlanar {
        p0: Pnt,
        p1: Pnt,
        u_e: Dir,
        len: f64,
        /// Verified outward normals of face 1 and face 2.
        n1: Vec3,
        n2: Vec3,
        /// Fingerprints of face 1 and face 2 (to resolve `ref_face`).
        f1_fp: FaceFingerprint,
        f2_fp: FaceFingerprint,
        is_convex: bool,
    },
    /// Circular edge (full circle or arc) shared by a planar face and a cylindrical face.
    PlaneCylinder {
        center: Pnt,
        z_dir: Dir,
        x_dir: Dir,
        y_dir: Dir,
        radius: f64,
        u0: f64,
        u1: f64,
        is_full: bool,
        /// Sign of cylinder outward normal relative to `+r_hat` (`+1.0` for boss/outer wall, `-1.0` for hole).
        n_r_sign: f64,
        /// Sign of plane outward normal relative to `+z_dir` (`+1.0` or `-1.0`).
        n_p_sign: f64,
        plane_fp: FaceFingerprint,
        cyl_fp: FaceFingerprint,
        is_convex: bool,
    },
}

#[derive(Clone, Debug)]
struct PreparedSpec {
    orig_edge: Edge,
    orig_f1: Face,
    orig_f2: Face,
    op: OpParams,
    geom: PreparedGeom,
}

/// Compute signed volume of a closed shape.
fn shape_volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0)
}

/// Unwrap a single-solid Compound returned by `occt_bop` into its Solid.
fn unwrap_single_solid(s: Shape) -> Result<Shape> {
    if s.is_null() {
        return Err(Error::NotDone("boolean operation returned null shape"));
    }
    if s.shape_type() == ShapeEnum::Solid {
        return Ok(s);
    }
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(&s, ShapeEnum::Solid, &mut map);
    if map.extent() == 0 {
        return Err(Error::NotDone("boolean operation produced no solid"));
    }
    if map.extent() == 1 {
        Ok(map.find_key(1).clone())
    } else {
        Ok(s)
    }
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

/// 4-sector probe around `anchor` in the cross-section plane spanned by unit vectors `u_a` and `u_b`.
///
/// Determines with certainty:
/// - `is_convex`: `true` if 1 sector is `In` & 3 are `Out`; `false` if 3 are `In` & 1 is `Out`.
/// - `(n_a, n_b)`: exact outward unit normals (with signs fixed from the probe).
fn classify_4_sectors(
    clf: &mut SolidClassifier,
    anchors: &[Pnt],
    u_a: Vec3,
    u_b: Vec3,
    base_eps: f64,
) -> Option<(bool, Vec3, Vec3)> {
    let sum = u_a.added(&u_b);
    let diff = u_a.subtracted(&u_b);
    if sum.magnitude() < 1e-6 || diff.magnitude() < 1e-6 {
        return None;
    }
    let d_pp = sum.normalized().ok()?;
    let d_mm = d_pp.reversed();
    let d_pm = diff.normalized().ok()?;
    let d_mp = d_pm.reversed();
    let dirs: [(Vec3, i8, i8); 4] = [
        (d_pp, 1, 1),
        (d_mm, -1, -1),
        (d_pm, 1, -1),
        (d_mp, -1, 1),
    ];

    for &anchor in anchors {
        for &scale in &[1.0, 0.25, 0.05, 0.01] {
            let eps = (base_eps * scale).max(1e-5);
            let mut states = [State::Unknown; 4];
            let mut valid = true;
            for (i, (d, _, _)) in dirs.iter().enumerate() {
                let p = anchor.translated(&d.scaled(eps));
                let st = classify_pnt(clf, &p);
                if st != State::In && st != State::Out {
                    valid = false;
                    break;
                }
                states[i] = st;
            }
            if !valid {
                continue;
            }
            let in_count = states.iter().filter(|&&s| s == State::In).count();
            if in_count == 1 {
                // Convex: unique IN sector has x.n_a < 0 and x.n_b < 0.
                let idx = states.iter().position(|&s| s == State::In)?;
                let (_, sa, sb) = dirs[idx];
                let n_a = if sa > 0 { u_a.reversed() } else { u_a };
                let n_b = if sb > 0 { u_b.reversed() } else { u_b };
                return Some((true, n_a, n_b));
            }
            if in_count == 3 {
                // Concave: unique OUT sector has x.n_a > 0 and x.n_b > 0.
                let idx = states.iter().position(|&s| s == State::Out)?;
                let (_, sa, sb) = dirs[idx];
                let n_a = if sa < 0 { u_a.reversed() } else { u_a };
                let n_b = if sb < 0 { u_b.reversed() } else { u_b };
                return Some((false, n_a, n_b));
            }
        }
    }
    None
}

/// Map a 2D `(u, v)` coordinate back to 3D on `(origin, x_dir, y_dir)`.
#[inline]
fn from_2d(origin: &Pnt, x_dir: &Vec3, y_dir: &Vec3, uv: (f64, f64)) -> Pnt {
    origin.translated(&x_dir.scaled(uv.0).added(&y_dir.scaled(uv.1)))
}

#[inline]
fn add2(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 + b.0, a.1 + b.1)
}

#[inline]
fn sub2(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 - b.0, a.1 - b.1)
}

#[inline]
fn scale2(a: (f64, f64), s: f64) -> (f64, f64) {
    (a.0 * s, a.1 * s)
}

#[inline]
fn dot2(a: (f64, f64), b: (f64, f64)) -> f64 {
    a.0 * b.0 + a.1 * b.1
}

#[inline]
fn normalize2(a: (f64, f64)) -> Result<(f64, f64)> {
    let m = a.0.hypot(a.1);
    if m < 1e-12 {
        return Err(Error::Construction("zero 2D vector"));
    }
    Ok((a.0 / m, a.1 / m))
}

/// Signed area of a 2D polygon (positive for CCW).
fn polygon_signed_area(pts: &[(f64, f64)]) -> f64 {
    let mut sum = 0.0;
    let n = pts.len();
    for i in 0..n {
        let j = (i + 1) % n;
        sum += pts[i].0 * pts[j].1 - pts[j].0 * pts[i].1;
    }
    0.5 * sum
}

/// Create a straight line edge between two existing vertices with exact 3D Line curve and 2D pcurve on `face`.
fn make_line_edge_on_plane(
    bb: &BRepBuilder,
    v1: &Vertex,
    v2: &Vertex,
    face: &Face,
    pos: &Ax3,
) -> Result<Edge> {
    let p1 = brep_tool::pnt(v1);
    let p2 = brep_tool::pnt(v2);
    let vec = Vec3::from_points(&p1, &p2);
    let len = vec.magnitude();
    if len < 1e-9 {
        return Err(Error::Construction("degenerate profile line edge"));
    }
    let dir = Dir::from_vec(vec)?;
    let lin = Lin::from_pnt_dir(p1, dir);
    let c3d = Arc::new(Curve::Line(Line::from_lin(&lin)));
    let e = bb.make_edge(Some(c3d), TOL);
    let vf = v1.oriented(Orientation::Forward);
    let vr = v2.oriented(Orientation::Reversed);
    bb.add(&e, &vf)?;
    bb.add(&e, &vr)?;
    bb.update_vertex_on_edge(&vf, 0.0, &e, TOL)?;
    bb.update_vertex_on_edge(&vr, len, &e, TOL)?;
    bb.range(&e, 0.0, len, false)?;

    let (u0, v0) = elslib::plane_parameters(pos, &p1);
    let dx = dir.dot(pos.x_direction());
    let dy = dir.dot(pos.y_direction());
    let d2d = Dir2d::new(dx, dy)?;
    let l2d = Lin2d::new(Pnt2d::new(u0, v0), d2d);
    let c2d = Arc::new(Curve2d::Line(Line2d::from_lin2d(&l2d)));
    bb.update_edge_pcurve_face(&e, Some(c2d), face, TOL)?;
    bb.range(&e, 0.0, len, false)?;
    Ok(e)
}

/// Create a circular arc edge on planar `face` (with frame `pos`) from `v_start` through `mid_uv`
/// to `v_end`, centered at `center_uv` with radius `r`.
///
/// Always builds a positively-oriented (CCW) 3D `Circle` and 2D `Circle2d`, returning the edge
/// oriented `Forward` (if arc goes CCW from `v_start` to `v_end`) or `Reversed` (if CW).
fn make_arc_edge_on_plane(
    bb: &BRepBuilder,
    v_start: &Vertex,
    v_end: &Vertex,
    start_uv: (f64, f64),
    mid_uv: (f64, f64),
    end_uv: (f64, f64),
    center_uv: (f64, f64),
    r: f64,
    face: &Face,
    pos: &Ax3,
) -> Result<Edge> {
    let a_start = (start_uv.1 - center_uv.1).atan2(start_uv.0 - center_uv.0);
    let a_mid = (mid_uv.1 - center_uv.1).atan2(mid_uv.0 - center_uv.0);
    let a_end = (end_uv.1 - center_uv.1).atan2(end_uv.0 - center_uv.0);

    let ccw_mid = (a_mid - a_start).rem_euclid(2.0 * PI);
    let ccw_end = (a_end - a_start).rem_euclid(2.0 * PI);
    let is_ccw = ccw_mid < ccw_end;

    let (va, vb, a0, sweep) = if is_ccw {
        (v_start, v_end, a_start, ccw_end)
    } else {
        (v_end, v_start, a_end, (a_start - a_end).rem_euclid(2.0 * PI))
    };
    if sweep < 1e-7 || sweep > 2.0 * PI - 1e-7 {
        return Err(Error::Construction("degenerate fillet arc sweep"));
    }

    let origin = *pos.location();
    let x_vec = Vec3::from_dir(pos.x_direction());
    let y_vec = Vec3::from_dir(pos.y_direction());
    let z_dir = *pos.direction();

    let center_3d = from_2d(&origin, &x_vec, &y_vec, center_uv);
    let rad_x_3d = Dir::from_vec(x_vec.scaled(a0.cos()).added(&y_vec.scaled(a0.sin())))?;
    let ax2 = Ax2::new(center_3d, z_dir, rad_x_3d)?;
    let circ = Circ::new(ax2, r)?;
    let c3d = Arc::new(Curve::Circle(Circle::from_circ(&circ)));

    let e = bb.make_edge(Some(c3d), TOL);
    let vf = va.oriented(Orientation::Forward);
    let vr = vb.oriented(Orientation::Reversed);
    bb.add(&e, &vf)?;
    bb.add(&e, &vr)?;
    bb.update_vertex_on_edge(&vf, 0.0, &e, TOL)?;
    bb.update_vertex_on_edge(&vr, sweep, &e, TOL)?;
    bb.range(&e, 0.0, sweep, false)?;

    let ax2d = Ax2d::new(Pnt2d::new(center_uv.0, center_uv.1), Dir2d::new(a0.cos(), a0.sin())?);
    let c2d = Arc::new(Curve2d::Circle(Circle2d::new(&ax2d, r, true)?));
    bb.update_edge_pcurve_face(&e, Some(c2d), face, TOL)?;
    bb.range(&e, 0.0, sweep, false)?;

    if is_ccw {
        Ok(e)
    } else {
        Ok(to_edge(&e.as_shape().reversed())?)
    }
}

/// Build the 2D planar tool profile face for a fillet (5-sided arc-bounded loop) or
/// chamfer (3-sided extended-chord triangle) in frame `(origin, x_dir, y_dir)`.
///
/// Returns `(face, blend_edge)` where `blend_edge` is the arc/chamfer edge whose swept/revolved
/// face is the generated fillet/chamfer surface.
fn build_profile_face(
    pos: &Ax3,
    corner_uv: (f64, f64),
    n1_uv: (f64, f64),
    n2_uv: (f64, f64),
    is_convex: bool,
    is_fillet: bool,
    r_or_d1: f64,
    d2: f64,
    margin: f64,
    chord_ext: f64,
) -> Result<(Face, Edge)> {
    let origin = *pos.location();
    let x_vec = Vec3::from_dir(pos.x_direction());
    let y_vec = Vec3::from_dir(pos.y_direction());

    let n1 = normalize2(n1_uv)?;
    let n2 = normalize2(n2_uv)?;
    let ndot = dot2(n1, n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
    let theta = PI - ndot.acos();
    let half = 0.5 * theta;
    let sin_h = half.sin();
    let tan_h = half.tan();
    if sin_h < 1e-6 || tan_h < 1e-6 {
        return Err(Error::Construction("degenerate dihedral angle"));
    }

    // Rays w1 (along F1) and w2 (along F2) pointing away from corner_uv:
    let (w1, w2) = if is_convex {
        (
            normalize2(add2(scale2(n2, -1.0), scale2(n1, ndot)))?,
            normalize2(add2(scale2(n1, -1.0), scale2(n2, ndot)))?,
        )
    } else {
        (
            normalize2(sub2(n2, scale2(n1, ndot)))?,
            normalize2(sub2(n1, scale2(n2, ndot)))?,
        )
    };
    let b_out = normalize2(add2(n1, n2))?;

    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(*pos))));
    let bb = BRepBuilder;
    let face = bb.make_face(Some(surf), TOL);

    if is_fillet {
        let r = r_or_d1;
        let t = r / tan_h;
        let t1 = add2(corner_uv, scale2(w1, t));
        let t2 = add2(corner_uv, scale2(w2, t));
        let (p1, p_corner, p2, c_arc, m_arc) = if is_convex {
            let b_in = scale2(b_out, -1.0);
            let p1 = add2(t1, scale2(n1, margin));
            let p_c = add2(corner_uv, scale2(b_out, margin / sin_h));
            let p2 = add2(t2, scale2(n2, margin));
            let c = add2(corner_uv, scale2(b_in, r / sin_h));
            let m = sub2(c, scale2(b_in, r));
            (p1, p_c, p2, c, m)
        } else {
            let p1 = sub2(t1, scale2(n1, margin));
            let p_c = sub2(corner_uv, scale2(b_out, margin / sin_h));
            let p2 = sub2(t2, scale2(n2, margin));
            let c = add2(corner_uv, scale2(b_out, r / sin_h));
            let m = sub2(c, scale2(b_out, r));
            (p1, p_c, p2, c, m)
        };

        // Ensure CCW loop orientation in (x_dir, y_dir).
        let area = polygon_signed_area(&[t1, p1, p_corner, p2, t2, m_arc]);
        let poly_pts = if area >= 0.0 {
            [t1, p1, p_corner, p2, t2]
        } else {
            [t2, p2, p_corner, p1, t1]
        };

        let verts: Vec<Vertex> = poly_pts
            .iter()
            .map(|&uv| bb.make_vertex(&from_2d(&origin, &x_vec, &y_vec, uv), TOL))
            .collect();

        let w = bb.make_wire();
        for i in 0..4 {
            let e = make_line_edge_on_plane(&bb, &verts[i], &verts[i + 1], &face, pos)?;
            bb.add(&w, &e)?;
        }
        let e_arc = make_arc_edge_on_plane(
            &bb,
            &verts[4],
            &verts[0],
            poly_pts[4],
            m_arc,
            poly_pts[0],
            c_arc,
            r,
            &face,
            pos,
        )?;
        bb.add(&w, &e_arc)?;
        w.set_closed(true);
        bb.add(&face, &w)?;
        occt_prim::builder::update_face(&face);
        Ok((face, e_arc))
    } else {
        // Chamfer: 3-point extended-chord triangle (q1, q_corner, q2).
        let t1 = add2(corner_uv, scale2(w1, r_or_d1));
        let t2 = add2(corner_uv, scale2(w2, d2));
        let chord_dir = normalize2(sub2(t1, t2))?;
        let q1 = add2(t1, scale2(chord_dir, chord_ext));
        let q2 = sub2(t2, scale2(chord_dir, chord_ext));
        let q_corner = if is_convex {
            add2(corner_uv, scale2(b_out, margin / sin_h))
        } else {
            sub2(corner_uv, scale2(b_out, margin / sin_h))
        };

        let area = polygon_signed_area(&[q1, q_corner, q2]);
        let (p0, p1, p2) = if area >= 0.0 {
            (q1, q_corner, q2)
        } else {
            (q2, q_corner, q1)
        };
        let v0 = bb.make_vertex(&from_2d(&origin, &x_vec, &y_vec, p0), TOL);
        let v1 = bb.make_vertex(&from_2d(&origin, &x_vec, &y_vec, p1), TOL);
        let v2 = bb.make_vertex(&from_2d(&origin, &x_vec, &y_vec, p2), TOL);

        let e01 = make_line_edge_on_plane(&bb, &v0, &v1, &face, pos)?;
        let e12 = make_line_edge_on_plane(&bb, &v1, &v2, &face, pos)?;
        let e20 = make_line_edge_on_plane(&bb, &v2, &v0, &face, pos)?;

        let w = bb.make_wire();
        bb.add(&w, &e01)?;
        bb.add(&w, &e12)?;
        bb.add(&w, &e20)?;
        w.set_closed(true);
        bb.add(&face, &w)?;
        occt_prim::builder::update_face(&face);
        Ok((face, e20))
    }
}

/// Resolve chamfer distances `(d_on_f1, d_on_f2)` for a dihedral angle `theta` and optional `ref_face`.
fn resolve_chamfer_dists(
    method: ChamfMethod,
    d1: f64,
    d2: f64,
    angle: f64,
    ref_face_fp: Option<&FaceFingerprint>,
    f1_fp: &FaceFingerprint,
    f2_fp: &FaceFingerprint,
    theta: f64,
) -> Result<(f64, f64)> {
    if !d1.is_finite() || d1 <= 1e-9 {
        return Err(Error::Domain("chamfer distance must be positive"));
    }
    let d_other = match method {
        ChamfMethod::Sym => d1,
        ChamfMethod::TwoDist => {
            if !d2.is_finite() || d2 <= 1e-9 {
                return Err(Error::Domain("chamfer second distance must be positive"));
            }
            d2
        }
        ChamfMethod::DistAngle => {
            if !angle.is_finite() || angle <= 1e-6 || theta + angle >= PI - 1e-6 {
                return Err(Error::Domain("chamfer angle out of range for dihedral angle"));
            }
            d1 * angle.sin() / (theta + angle).sin()
        }
    };
    if let Some(rf) = ref_face_fp {
        if rf.matches(f2_fp) && !rf.matches(f1_fp) {
            return Ok((d_other, d1));
        }
    }
    Ok((d1, d_other))
}

/// Prepare and classify all input edge specifications on the initial solid.
fn prepare_specs(
    input: &Shape,
    raw_specs: Vec<(Edge, OpParams)>,
) -> Result<Vec<PreparedSpec>> {
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let mut clf = SolidClassifier::new(input).map_err(|e| Error::Message(e.to_string()))?;

    let mut seen_edges = HashSet::new();
    let mut prepared = Vec::with_capacity(raw_specs.len());

    for (edge, op) in raw_specs {
        if brep_tool::degenerated(&edge) {
            continue;
        }
        if !seen_edges.insert(edge.as_shape().tshape_addr()) {
            continue;
        }
        let eidx = ef.find_index(edge.as_shape());
        if eidx == 0 {
            return Err(Error::NoSuchObject("edge not found in input solid"));
        }
        let adj = ef.find_from_index(eidx);
        if adj.len() != 2 {
            return Err(Error::NotImplemented(
                "edge does not have exactly two adjacent faces",
            ));
        }
        let f1 = to_face(&adj[0])?;
        let f2 = to_face(&adj[1])?;
        let bas1 = BRepAdaptorSurface::new(&f1, false)?;
        let bas2 = BRepAdaptorSurface::new(&f2, false)?;
        let bac = BRepAdaptorCurve::new(&edge)?;

        let t1 = bas1.get_type();
        let t2 = bas2.get_type();
        let ct = bac.get_type();

        match (ct, t1, t2) {
            (CurveType::Line, SurfaceType::Plane, SurfaceType::Plane) => {
                let u0 = bac.first_parameter();
                let u1 = bac.last_parameter();
                let p0 = bac.d0(u0)?;
                let p1 = bac.d0(u1)?;
                let v_e = Vec3::from_points(&p0, &p1);
                let len = v_e.magnitude();
                if len < 1e-7 {
                    return Err(Error::Construction("zero-length straight edge"));
                }
                let u_e = Dir::from_vec(v_e)?;
                let pln1 = bas1.plane()?;
                let pln2 = bas2.plane()?;
                let mut n1_init = Vec3::from_dir(pln1.axis().direction());
                let mut n2_init = Vec3::from_dir(pln2.axis().direction());
                // Project onto plane perpendicular to u_e for numerical cleanliness.
                let ue_v = Vec3::from_dir(&u_e);
                n1_init = n1_init.subtracted(&ue_v.scaled(n1_init.dot(&ue_v))).normalized()?;
                n2_init = n2_init.subtracted(&ue_v.scaled(n2_init.dot(&ue_v))).normalized()?;
                if n1_init.crossed(&n2_init).magnitude() < 1e-5 {
                    return Err(Error::Construction("tangent or coplanar faces on straight edge"));
                }

                let anchors = [
                    p0.translated(&v_e.scaled(0.5)),
                    p0.translated(&v_e.scaled(0.31)),
                    p0.translated(&v_e.scaled(0.69)),
                ];
                let base_eps = (len * 0.02).clamp(1e-4, 0.05);
                let Some((is_convex, n1, n2)) =
                    classify_4_sectors(&mut clf, &anchors, n1_init, n2_init, base_eps)
                else {
                    return Err(Error::NotDone(
                        "could not classify planar-planar edge concavity",
                    ));
                };

                prepared.push(PreparedSpec {
                    orig_edge: edge,
                    orig_f1: f1.clone(),
                    orig_f2: f2.clone(),
                    op,
                    geom: PreparedGeom::PlanarPlanar {
                        p0,
                        p1,
                        u_e,
                        len,
                        n1,
                        n2,
                        f1_fp: FaceFingerprint::from_face(&f1),
                        f2_fp: FaceFingerprint::from_face(&f2),
                        is_convex,
                    },
                });
            }
            (CurveType::Circle, SurfaceType::Plane, SurfaceType::Cylinder)
            | (CurveType::Circle, SurfaceType::Cylinder, SurfaceType::Plane) => {
                let (pf, cf, p_bas, c_bas) = if t1 == SurfaceType::Plane {
                    (&f1, &f2, &bas1, &bas2)
                } else {
                    (&f2, &f1, &bas2, &bas1)
                };
                let gp_circ = bac.circle()?;
                let pln = p_bas.plane()?;
                let cyl = c_bas.cylinder()?;
                let z_dir = *gp_circ.axis().direction();
                let x_dir = *gp_circ.x_axis().direction();
                let y_dir = *gp_circ.y_axis().direction();
                let center = *gp_circ.location();
                let radius = gp_circ.radius();
                let u0 = bac.first_parameter();
                let u1 = bac.last_parameter();
                let span = (u1 - u0).abs();
                let is_full = (span - 2.0 * PI).abs() < 1e-4;

                // Plane normal must be parallel to cylinder axis (perpendicular intersection).
                if pln.axis().direction().dot(&z_dir).abs() < 1.0 - 1e-3
                    || cyl.axis().direction().dot(&z_dir).abs() < 1.0 - 1e-3
                {
                    return Err(Error::NotImplemented(
                        "non-perpendicular plane-cylinder edge not supported",
                    ));
                }

                // Sample a few points along the circle to classify the meridian 4-sector.
                let sample_params = if is_full {
                    [0.0, 1.13, 2.57, 4.19]
                } else {
                    [
                        u0 + 0.5 * (u1 - u0),
                        u0 + 0.31 * (u1 - u0),
                        u0 + 0.69 * (u1 - u0),
                        u0 + 0.17 * (u1 - u0),
                    ]
                };
                let z_vec = Vec3::from_dir(&z_dir);
                let base_eps = (radius * 0.02).clamp(1e-4, 0.05);
                let mut classified = None;
                for &u_s in &sample_params {
                    let p_s = bac.d0(u_s)?;
                    let r_vec = Vec3::from_points(&center, &p_s);
                    let Ok(r_hat) = r_vec.normalized() else { continue };
                    if let Some((is_convex, n_r, n_p)) =
                        classify_4_sectors(&mut clf, &[p_s], r_hat, z_vec, base_eps)
                    {
                        let n_r_sign = if n_r.dot(&r_hat) >= 0.0 { 1.0 } else { -1.0 };
                        let n_p_sign = if n_p.dot(&z_vec) >= 0.0 { 1.0 } else { -1.0 };
                        classified = Some((is_convex, n_r_sign, n_p_sign));
                        break;
                    }
                }
                let Some((is_convex, n_r_sign, n_p_sign)) = classified else {
                    return Err(Error::NotDone(
                        "could not classify plane-cylinder circular edge concavity",
                    ));
                };

                prepared.push(PreparedSpec {
                    orig_edge: edge,
                    orig_f1: pf.clone(),
                    orig_f2: cf.clone(),
                    op,
                    geom: PreparedGeom::PlaneCylinder {
                        center,
                        z_dir,
                        x_dir,
                        y_dir,
                        radius,
                        u0,
                        u1,
                        is_full,
                        n_r_sign,
                        n_p_sign,
                        plane_fp: FaceFingerprint::from_face(pf),
                        cyl_fp: FaceFingerprint::from_face(cf),
                        is_convex,
                    },
                });
            }
            _ => {
                return Err(Error::NotImplemented(
                    "fillet geometry not yet supported by ChFi3d solid builder",
                ));
            }
        }
    }

    if prepared.is_empty() {
        return Err(Error::NotDone("no valid edges to fillet or chamfer"));
    }
    Ok(prepared)
}

/// Check that a straight edge still exists (possibly shortened) on `solid`.
fn has_matching_line_edge(solid: &Shape, p0: &Pnt, u_e: &Dir, len: f64) -> bool {
    let mut em = IndexedMapOfShape::new();
    top_exp::map_shapes(solid, ShapeEnum::Edge, &mut em);
    let ue_v = Vec3::from_dir(u_e);
    for i in 1..=em.extent() {
        let Ok(e) = to_edge(em.find_key(i)) else { continue };
        if brep_tool::degenerated(&e) {
            continue;
        }
        let Ok(bac) = BRepAdaptorCurve::new(&e) else { continue };
        if bac.get_type() != CurveType::Line {
            continue;
        }
        let (Ok(a), Ok(b)) = (bac.d0(bac.first_parameter()), bac.d0(bac.last_parameter())) else {
            continue;
        };
        let va = Vec3::from_points(p0, &a);
        let vb = Vec3::from_points(p0, &b);
        let ta = va.dot(&ue_v);
        let tb = vb.dot(&ue_v);
        let da = va.subtracted(&ue_v.scaled(ta)).magnitude();
        let db = vb.subtracted(&ue_v.scaled(tb)).magnitude();
        if da < 1e-3 && db < 1e-3 {
            let lo = ta.min(tb).max(0.0);
            let hi = ta.max(tb).min(len);
            if hi - lo > 1e-4 {
                return true;
            }
        }
    }
    false
}

/// Check that a circular edge still exists on `solid`.
fn has_matching_circle_edge(solid: &Shape, center: &Pnt, z_dir: &Dir, radius: f64) -> bool {
    let mut em = IndexedMapOfShape::new();
    top_exp::map_shapes(solid, ShapeEnum::Edge, &mut em);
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
            && (c.radius() - radius).abs() < 1e-3
            && c.axis().direction().dot(z_dir).abs() > 1.0 - 1e-3
        {
            return true;
        }
    }
    false
}

/// Choose a safe end extension along `dir_out` past `end_pnt` for a convex cut prism so it cuts
/// cleanly through open ends without hitting opposite flanges/protrusions or stepped walls.
fn safe_convex_end_extension(
    clf: &mut SolidClassifier,
    end_pnt: &Pnt,
    dir_out: &Vec3,
    b_in: &Vec3,
    setback: f64,
    edge_len: f64,
) -> f64 {
    let tiny = (setback * 0.05).min(edge_len * 0.05).clamp(1e-4, 0.05);
    let probe_near = end_pnt
        .translated(&dir_out.scaled(tiny))
        .translated(&b_in.scaled(tiny));
    if classify_pnt(clf, &probe_near) == State::In {
        // Blind/stepped end: stop flush.
        return 0.0;
    }

    let mut ext = (setback * 0.35).clamp(0.05, 1.0);
    for _ in 0..8 {
        let p_a = end_pnt
            .translated(&dir_out.scaled(ext))
            .translated(&b_in.scaled(tiny));
        let p_b = end_pnt
            .translated(&dir_out.scaled(ext))
            .translated(&b_in.scaled(setback * 0.5));
        let p_mid = end_pnt
            .translated(&dir_out.scaled(ext * 0.5))
            .translated(&b_in.scaled(setback * 0.5));
        if classify_pnt(clf, &p_a) == State::Out
            && classify_pnt(clf, &p_b) == State::Out
            && classify_pnt(clf, &p_mid) == State::Out
        {
            return ext;
        }
        ext *= 0.5;
        if ext < 1e-3 {
            break;
        }
    }
    0.0
}

/// Choose a safe embedding depth `d_embed` for a concave fuse tool so all backing vertices stay
/// strictly inside the solid (never poking through a thin wall or hollow bore).
fn safe_concave_embed(
    clf: &mut SolidClassifier,
    sample_anchors: &[Pnt],
    n1: &Vec3,
    n2: &Vec3,
    w1: &Vec3,
    w2: &Vec3,
    d1: f64,
    d2: f64,
    sin_h: f64,
    max_embed: f64,
) -> f64 {
    let b_out = n1.added(n2).normalized().unwrap_or(*n1);
    let mut d = max_embed;
    for _ in 0..10 {
        let mut all_in = true;
        for &anc in sample_anchors {
            let t1 = anc.translated(&w1.scaled(d1));
            let t2 = anc.translated(&w2.scaled(d2));
            let b1 = t1.translated(&n1.scaled(-d));
            let b2 = t2.translated(&n2.scaled(-d));
            let bc = anc.translated(&b_out.scaled(-d / sin_h));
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

/// Build the analytical tool solid (`Shape`) and its blend face (`Option<Shape>`) for a single step.
fn build_step_tool(
    current_solid: &Shape,
    clf: &mut SolidClassifier,
    spec: &PreparedSpec,
) -> Result<(Shape, Option<Shape>, bool)> {
    match &spec.geom {
        PreparedGeom::PlanarPlanar {
            p0,
            p1,
            u_e,
            len,
            n1,
            n2,
            f1_fp,
            f2_fp,
            is_convex,
        } => {
            if !has_matching_line_edge(current_solid, p0, u_e, *len) {
                return Err(Error::NotDone("edge no longer present on solid"));
            }

            let ndot = n1.dot(n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
            let theta = PI - ndot.acos();
            let half = 0.5 * theta;
            let sin_h = half.sin();
            let tan_h = half.tan();

            let (is_fillet, d1, d2) = match &spec.op {
                OpParams::Fillet { r } => {
                    if !r.is_finite() || *r <= 1e-9 {
                        return Err(Error::Domain("fillet radius must be positive"));
                    }
                    let t = *r / tan_h;
                    (true, t, t)
                }
                OpParams::Chamfer { method, d1, d2, angle, ref_face_fp } => {
                    let (da, db) = resolve_chamfer_dists(
                        *method,
                        *d1,
                        *d2,
                        *angle,
                        ref_face_fp.as_ref(),
                        f1_fp,
                        f2_fp,
                        theta,
                    )?;
                    (false, da, db)
                }
            };

            let (w1, w2) = if *is_convex {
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

            // Validate setback doesn't wildly overshoot the adjacent faces.
            let ue_v = Vec3::from_dir(u_e);
            let anchors = [
                p0.translated(&ue_v.scaled(0.5 * len)),
                p0.translated(&ue_v.scaled(0.25 * len)),
                p0.translated(&ue_v.scaled(0.75 * len)),
            ];
            let tiny_in = (d1.min(d2) * 0.02).clamp(1e-4, 0.02);
            let mut t1_ok = false;
            let mut t2_ok = false;
            for &anc in &anchors {
                let p_t1 = anc.translated(&w1.scaled(d1)).translated(&n1.scaled(-tiny_in));
                let p_t2 = anc.translated(&w2.scaled(d2)).translated(&n2.scaled(-tiny_in));
                if matches!(classify_pnt(clf, &p_t1), State::In | State::On) {
                    t1_ok = true;
                }
                if matches!(classify_pnt(clf, &p_t2), State::In | State::On) {
                    t2_ok = true;
                }
            }
            if !t1_ok || !t2_ok {
                return Err(Error::RadiusTooBig(
                    "fillet/chamfer setback exceeds adjacent face extent",
                ));
            }

            let setback = d1.max(d2);
            let b_out = n1.added(n2).normalized()?;
            let b_in = b_out.reversed();

            let (ext0, ext1) = if *is_convex {
                let e0 = safe_convex_end_extension(clf, p0, &ue_v.reversed(), &b_in, setback, *len);
                let e1 = safe_convex_end_extension(clf, p1, &ue_v, &b_in, setback, *len);
                (e0, e1)
            } else {
                (0.0, 0.0)
            };

            let margin = if *is_convex {
                (d1.min(d2) * 0.25).clamp(1e-2, 0.5) * sin_h
            } else {
                let max_emb = (d1.min(d2) * 0.25).clamp(1e-2, 0.5) * sin_h;
                safe_concave_embed(clf, &anchors, n1, n2, &w1, &w2, d1, d2, sin_h, max_emb)
            };
            let chord_ext = (d1.min(d2) * 0.15).min(margin).max(1e-3);

            // Build orthonormal 2D cross-section frame with plane normal = -u_e.
            let plane_origin = p0.translated(&ue_v.scaled(-ext0));
            let plane_z = u_e.reversed();
            let x_dir = Dir::from_vec(*n1)?;
            let pos = Ax3::new(plane_origin, plane_z, x_dir)?;
            let x_v = Vec3::from_dir(pos.x_direction());
            let y_v = Vec3::from_dir(pos.y_direction());

            let n1_uv = (n1.dot(&x_v), n1.dot(&y_v));
            let n2_uv = (n2.dot(&x_v), n2.dot(&y_v));

            let r_or_d1 = match &spec.op {
                OpParams::Fillet { r } => *r,
                OpParams::Chamfer { .. } => d1,
            };

            let (face, blend_edge) = build_profile_face(
                &pos,
                (0.0, 0.0),
                n1_uv,
                n2_uv,
                *is_convex,
                is_fillet,
                r_or_d1,
                d2,
                margin,
                chord_ext,
            )?;

            let sweep_vec = ue_v.scaled(*len + ext0 + ext1);
            let mut prism = MakePrism::new(face.as_shape(), &sweep_vec, true, true)
                .map_err(|e| Error::Message(e.to_string()))?;
            let mut tool = prism.shape.clone();
            let blend_face = prism
                .generated(blend_edge.as_shape())
                .ok()
                .and_then(|v| v.into_iter().next());

            if shape_volume(&tool) < 0.0 {
                tool = tool.reversed();
            }
            if shape_volume(&tool) <= 1e-12 {
                return Err(Error::Construction("degenerate prism tool solid"));
            }
            Ok((tool, blend_face, *is_convex))
        }

        PreparedGeom::PlaneCylinder {
            center,
            z_dir,
            x_dir,
            y_dir,
            radius,
            u0,
            u1,
            is_full,
            n_r_sign,
            n_p_sign,
            plane_fp,
            cyl_fp,
            is_convex,
        } => {
            if !has_matching_circle_edge(current_solid, center, z_dir, *radius) {
                return Err(Error::NotDone("circular edge no longer present on solid"));
            }

            let theta = PI * 0.5;
            let sin_h = (0.5 * theta).sin();

            // Face 1 = plane (normal n_p), Face 2 = cylinder (normal n_r).
            let (is_fillet, d_p, d_c) = match &spec.op {
                OpParams::Fillet { r } => {
                    if !r.is_finite() || *r <= 1e-9 {
                        return Err(Error::Domain("fillet radius must be positive"));
                    }
                    (true, *r, *r)
                }
                OpParams::Chamfer { method, d1, d2, angle, ref_face_fp } => {
                    let (dp, dc) = resolve_chamfer_dists(
                        *method,
                        *d1,
                        *d2,
                        *angle,
                        ref_face_fp.as_ref(),
                        plane_fp,
                        cyl_fp,
                        theta,
                    )?;
                    (false, dp, dc)
                }
            };

            // Meridian 2D basis: X = +r_hat (radial outward), Y = +z_dir (axial).
            // Outward normals in 2D: n_p = (0, n_p_sign), n_r = (n_r_sign, 0).
            // Rays along faces in 2D:
            //   convex:  w_p = (-n_r_sign, 0), w_c = (0, -n_p_sign)
            //   concave: w_p = (+n_r_sign, 0), w_c = (0, +n_p_sign)
            let wp_r = if *is_convex { -*n_r_sign } else { *n_r_sign };
            let wc_z = if *is_convex { -*n_p_sign } else { *n_p_sign };

            // Check that the fillet/chamfer never crosses the cylinder axis r = 0.
            let r_tp = *radius + wp_r * d_p;
            if r_tp <= 1e-4 {
                return Err(Error::RadiusTooBig(
                    "fillet/chamfer radius exceeds cylinder radius",
                ));
            }
            // For outer convex fillet on a boss/shaft, QuadQuadGeo (Pln-Torus / Cyl-Torus)
            // requires torus minor_r < major_r, i.e., r < R - r => 2r < R.
            // (If r >= R/2 on an outer rim, let it run if BOP supports it, or check radius.)

            // Starting meridian angle: 0 for full circle, or u0 for partial arc.
            let start_angle = if *is_full { 0.0 } else { *u0 };
            let x_v = Vec3::from_dir(x_dir);
            let y_v = Vec3::from_dir(y_dir);
            let z_v = Vec3::from_dir(z_dir);

            let r_hat_at = |ang: f64| -> Vec3 {
                x_v.scaled(ang.cos()).added(&y_v.scaled(ang.sin()))
            };

            // Validate setback doesn't overshoot the planar or cylindrical face extent.
            let sample_angs: Vec<f64> = if *is_full {
                vec![0.0, 0.5 * PI, PI, 1.5 * PI]
            } else {
                vec![
                    u0 + 0.5 * (u1 - u0),
                    u0 + 0.25 * (u1 - u0),
                    u0 + 0.75 * (u1 - u0),
                ]
            };
            let tiny_in = (d_p.min(d_c) * 0.02).clamp(1e-4, 0.02);
            let mut tp_ok = false;
            let mut tc_ok = false;
            let mut anchors_3d = Vec::with_capacity(sample_angs.len());
            for &ang in &sample_angs {
                let rh = r_hat_at(ang);
                let anc = center.translated(&rh.scaled(*radius));
                anchors_3d.push(anc);
                let p_tp = anc
                    .translated(&rh.scaled(wp_r * d_p))
                    .translated(&z_v.scaled(-*n_p_sign * tiny_in));
                let p_tc = anc
                    .translated(&z_v.scaled(wc_z * d_c))
                    .translated(&rh.scaled(-*n_r_sign * tiny_in));
                if matches!(classify_pnt(clf, &p_tp), State::In | State::On) {
                    tp_ok = true;
                }
                if matches!(classify_pnt(clf, &p_tc), State::In | State::On) {
                    tc_ok = true;
                }
            }
            if !tp_ok || !tc_ok {
                return Err(Error::RadiusTooBig(
                    "plane-cylinder fillet/chamfer exceeds face extent",
                ));
            }

            // Compute safe margin staying strictly at r > 0 and (for concave) inside the solid.
            // Radial coordinate of the extended/embedded corner:
            //   convex:  r_corner = R + n_r_sign * margin
            //   concave: r_corner = R - n_r_sign * margin
            let r_shift_sign = if *is_convex { *n_r_sign } else { -*n_r_sign };
            let mut max_margin = (d_p.min(d_c) * 0.25).clamp(1e-2, 0.5);
            if r_shift_sign < 0.0 {
                max_margin = max_margin.min(*radius * 0.4);
            }
            // Also ensure r_tp + r_shift_sign * margin > 0 if applicable.
            let margin = if *is_convex {
                max_margin
            } else {
                // Check concave embedding at all sample meridians.
                let mut d = max_margin;
                for _ in 0..10 {
                    let mut all_in = true;
                    for &ang in &sample_angs {
                        let rh = r_hat_at(ang);
                        let anc = center.translated(&rh.scaled(*radius));
                        let b1 = anc
                            .translated(&rh.scaled(wp_r * d_p))
                            .translated(&z_v.scaled(-*n_p_sign * d));
                        let b2 = anc
                            .translated(&z_v.scaled(wc_z * d_c))
                            .translated(&rh.scaled(-*n_r_sign * d));
                        let bc = anc
                            .translated(&rh.scaled(-*n_r_sign * d))
                            .translated(&z_v.scaled(-*n_p_sign * d));
                        if classify_pnt(clf, &b1) != State::In
                            || classify_pnt(clf, &b2) != State::In
                            || classify_pnt(clf, &bc) != State::In
                        {
                            all_in = false;
                            break;
                        }
                    }
                    if all_in {
                        break;
                    }
                    d *= 0.5;
                    if d < 1e-3 {
                        break;
                    }
                }
                d.max(1e-3)
            };

            let mut chord_ext = (d_p.min(d_c) * 0.15).min(margin).max(1e-3);
            // Clamp chord_ext so Q1, Q2 stay strictly at r > 1e-3 for revolve.
            let chord_len = d_p.hypot(d_c);
            let min_r_endpoint = r_tp.min(*radius);
            if chord_len > 1e-9 {
                let dr_unit = d_p / chord_len;
                if dr_unit > 1e-6 {
                    chord_ext = chord_ext.min((min_r_endpoint * 0.5) / dr_unit);
                }
            }

            // Handle partial arc end extension for convex cuts.
            let (rev_start, rev_angle) = if *is_full {
                (start_angle, 2.0 * PI)
            } else {
                let mut a0 = *u0;
                let mut a1 = *u1;
                if a1 < a0 {
                    std::mem::swap(&mut a0, &mut a1);
                }
                let span = a1 - a0;
                if *is_convex {
                    let da_tiny = (0.02 * d_p / *radius).min(0.05 * span).max(1e-4);
                    let da_ext = (0.25 * d_p / *radius).clamp(1e-3, 0.15);
                    let p_before = center
                        .translated(&r_hat_at(a0 - da_tiny).scaled(*radius + wp_r * d_p * 0.25))
                        .translated(&z_v.scaled(wc_z * d_c * 0.25));
                    if classify_pnt(clf, &p_before) == State::Out {
                        a0 -= da_ext;
                    }
                    let p_after = center
                        .translated(&r_hat_at(a1 + da_tiny).scaled(*radius + wp_r * d_p * 0.25))
                        .translated(&z_v.scaled(wc_z * d_c * 0.25));
                    if classify_pnt(clf, &p_after) == State::Out {
                        a1 += da_ext;
                    }
                }
                (a0, (a1 - a0).min(2.0 * PI))
            };

            // Build meridian plane at `rev_start`:
            // X = r_hat(rev_start), Y = z_dir, Z_normal = r_hat × z_dir = -theta_hat.
            let r_hat_0 = r_hat_at(rev_start);
            let plane_z = Dir::from_vec(r_hat_0.crossed(&z_v))?;
            let plane_x = Dir::from_vec(r_hat_0)?;
            let pos = Ax3::new(*center, plane_z, plane_x)?;

            // Note: in this plane, X = r_hat_0, Y = z_v (check sign of Y!).
            let y_sign = Vec3::from_dir(pos.y_direction()).dot(&z_v);
            let n1_uv = (0.0, *n_p_sign * y_sign);
            let n2_uv = (*n_r_sign, 0.0);

            let r_or_d1 = match &spec.op {
                OpParams::Fillet { r } => *r,
                OpParams::Chamfer { .. } => d_p,
            };

            let (face, blend_edge) = build_profile_face(
                &pos,
                (*radius, 0.0),
                n1_uv,
                n2_uv,
                *is_convex,
                is_fillet,
                r_or_d1,
                d_c,
                margin * sin_h, // build_profile_face divides by sin_h for corner, uses margin directly for P1/P2
                chord_ext,
            )?;

            let ax1 = Ax1::new(*center, *z_dir);
            let revol = if (rev_angle - 2.0 * PI).abs() < 1e-6 {
                MakeRevol::full(face.as_shape(), &ax1, true)
            } else {
                MakeRevol::new(face.as_shape(), &ax1, rev_angle, true)
            }
            .map_err(|e| Error::Message(e.to_string()))?;

            let mut tool = revol.shape().clone();
            let mut blend_face = revol.generated(blend_edge.as_shape()).into_iter().next();

            if !*is_full {
                let (baked_tool, fmap) = bake_non_identity_locations(&tool)?;
                tool = baked_tool;
                if let Some(ref bf) = blend_face {
                    let mut k = bf.clone();
                    k.set_orientation(Orientation::Forward);
                    if let Some(mapped) = fmap.seek(&k) {
                        blend_face = Some(mapped.clone());
                    }
                }
            }

            if shape_volume(&tool) < 0.0 {
                tool = tool.reversed();
            }
            if shape_volume(&tool) <= 1e-12 {
                return Err(Error::Construction("degenerate revolved tool solid"));
            }
            Ok((tool, blend_face, *is_convex))
        }
    }
}

/// Update tracked history faces across a Boolean operation (Cut or Fuse).
fn advance_history_shapes(
    tracked: &mut Vec<Shape>,
    modified_fn: impl Fn(&Shape) -> Vec<Shape>,
    is_deleted_fn: impl Fn(&Shape) -> bool,
) {
    let mut next = Vec::with_capacity(tracked.len());
    for s in tracked.drain(..) {
        if is_deleted_fn(&s) {
            continue;
        }
        let mods = modified_fn(&s);
        if !mods.is_empty() {
            next.extend(mods);
        } else {
            next.push(s);
        }
    }
    *tracked = next;
}

/// Rebuild a solid/shape baking every accumulated `Location` directly into unique
/// identity-location TShapes (vertices, edges, wires, faces, shells, solids).
///
/// This decouples prisms created with `MakePrism(..., copy = false)` whose top and bottom
/// caps share one `TShape` with different `Location` translations, so `occt_bop` always
/// sees distinct identity-location faces and edges.
fn bake_non_identity_locations(s: &Shape) -> Result<(Shape, IndexedDataMapOfShape<Shape>)> {
    let mut has_loc = !s.location().is_identity();
    if !has_loc {
        let mut ex = occt_topo::Explorer::find(s, ShapeEnum::Face);
        while ex.more() {
            if !ex.current().location().is_identity() {
                has_loc = true;
                break;
            }
            ex.next();
        }
    }
    if !has_loc {
        let mut ex = occt_topo::Explorer::find(s, ShapeEnum::Edge);
        while ex.more() {
            if !ex.current().location().is_identity() {
                has_loc = true;
                break;
            }
            ex.next();
        }
    }
    let mut face_map: IndexedDataMapOfShape<Shape> = IndexedDataMapOfShape::new();
    if !has_loc {
        return Ok((s.clone(), face_map));
    }

    let bb = BRepBuilder;
    let mut vert_map: IndexedDataMapOfShape<Vertex> = IndexedDataMapOfShape::new();
    let mut edge_map: IndexedDataMapOfShape<Edge> = IndexedDataMapOfShape::new();

    // Helper: key shape with Forward orientation and accumulated location.
    let key_of = |sh: &Shape, loc: &Location| -> Shape {
        let mut k = sh.located(loc.clone());
        k.set_orientation(Orientation::Forward);
        k
    };

    let rebuild_vertex = |v_sh: &Shape,
                          parent_loc: &Location,
                          vmap: &mut IndexedDataMapOfShape<Vertex>|
     -> Vertex {
        let acc = parent_loc.multiplied(v_sh.location());
        let k = key_of(v_sh, &acc);
        if let Some(nv) = vmap.seek(&k) {
            return nv.clone();
        }
        let v_at = occt_topo::topods::vertex(&k).unwrap();
        let p = brep_tool::pnt(&v_at);
        let tol = brep_tool::tolerance_vertex(&v_at);
        let nv = bb.make_vertex(&p, tol);
        vmap.add(&k, nv.clone());
        nv
    };

    let rebuild_edge = |e_sh: &Shape,
                        parent_loc: &Location,
                        vmap: &mut IndexedDataMapOfShape<Vertex>,
                        emap: &mut IndexedDataMapOfShape<Edge>|
     -> Result<Edge> {
        let acc = parent_loc.multiplied(e_sh.location());
        let k = key_of(e_sh, &acc);
        if let Some(ne) = emap.seek(&k) {
            return Ok(ne.clone());
        }
        let e_at = to_edge(&k)?;
        let tol = brep_tool::tolerance_edge(&e_at);
        let (c_opt, c_loc, first, last) = brep_tool::curve(&e_at);
        let new_c = match c_opt {
            Some(c) => Some(Arc::new(c.transformed(c_loc.transformation())?)),
            None => None,
        };
        let ne = bb.make_edge(new_c, tol);
        if brep_tool::degenerated(&e_at) {
            bb.degenerated(&ne, true)?;
        }
        let _ = bb.same_parameter(&ne, brep_tool::same_parameter(&e_at));
        let _ = bb.same_range(&ne, brep_tool::same_range(&e_at));

        let mut it_v = TIterator::new(e_sh, false, false);
        while it_v.more() {
            let v_child = it_v.value();
            let v_ori = v_child.orientation();
            let nv = rebuild_vertex(v_child, &acc, vmap);
            let nv_ori = nv.oriented(v_ori);
            bb.add(&ne, &nv_ori)?;
            let v_at_in_e = occt_topo::topods::vertex(&v_child.located(acc.multiplied(v_child.location())))?
                .oriented(v_ori);
            if let Ok(par) = brep_tool::parameter(&v_at_in_e, &e_at) {
                let _ = bb.update_vertex_on_edge(&nv_ori, par, &ne, tol);
            }
            it_v.next();
        }
        if first <= last && first.is_finite() && last.is_finite() {
            let _ = bb.range(&ne, first, last, false);
        }
        emap.add(&k, ne.clone());
        Ok(ne)
    };

    let rebuild_face = |f_sh: &Shape,
                        parent_loc: &Location,
                        vmap: &mut IndexedDataMapOfShape<Vertex>,
                        emap: &mut IndexedDataMapOfShape<Edge>,
                        fmap: &mut IndexedDataMapOfShape<Shape>|
     -> Result<Face> {
        let acc = parent_loc.multiplied(f_sh.location());
        let k = key_of(f_sh, &acc);
        if let Some(nf_sh) = fmap.seek(&k) {
            return Ok(to_face(nf_sh)?);
        }
        let f_at = to_face(&k)?;
        let tol = brep_tool::tolerance_face(&f_at);
        let (s_opt, s_loc) = brep_tool::surface(&f_at);
        let new_s = match s_opt {
            Some(s) => Some(Arc::new(s.transformed(s_loc.transformation())?)),
            None => None,
        };
        let nf = bb.make_face(new_s, tol);

        let mut it_w = TIterator::new(f_sh, false, false);
        while it_w.more() {
            let w_child = it_w.value();
            let w_ori = w_child.orientation();
            let w_acc = acc.multiplied(w_child.location());
            let nw = bb.make_wire();
            let mut it_e = TIterator::new(w_child, false, false);
            while it_e.more() {
                let e_child = it_e.value();
                let e_ori = e_child.orientation();
                let ne = rebuild_edge(e_child, &w_acc, vmap, emap)?;

                // Copy pcurve(s) for this edge on this face (unchanged under rigid surface transform).
                let e_at_k = key_of(e_child, &w_acc.multiplied(e_child.location()));
                let e_at = to_edge(&e_at_k)?;
                let e_tol = brep_tool::tolerance_edge(&e_at);
                if brep_tool::is_closed_on_face(&e_at, &f_at) {
                    let ef = e_at.oriented(Orientation::Forward);
                    let er = e_at.oriented(Orientation::Reversed);
                    let (c1, _, _, _) = brep_tool::curve_on_surface(&ef, &f_at);
                    let (c2, _, _, _) = brep_tool::curve_on_surface(&er, &f_at);
                    if c1.is_some() || c2.is_some() {
                        let _ = bb.update_edge_pcurves_face(&ne, c1, c2, &nf, e_tol);
                    }
                } else {
                    let (pc, fp, lp, _) = brep_tool::curve_on_surface(&e_at, &f_at);
                    if let Some(pc) = pc {
                        let _ = bb.update_edge_pcurve_face(&ne, Some(pc), &nf, e_tol);
                        if fp <= lp && fp.is_finite() && lp.is_finite() {
                            let _ = bb.range(&ne, fp, lp, false);
                        }
                    }
                }

                bb.add(&nw, &ne.oriented(e_ori))?;
                it_e.next();
            }
            nw.set_closed(w_child.closed());
            bb.add(&nf, &nw.oriented(w_ori))?;
            it_w.next();
        }
        fmap.add(&k, nf.as_shape().clone());
        Ok(nf)
    };

    let root_loc = s.location().clone();
    let rebuild_shell = |sh_shape: &Shape,
                         parent_loc: &Location,
                         vmap: &mut IndexedDataMapOfShape<Vertex>,
                         emap: &mut IndexedDataMapOfShape<Edge>,
                         fmap: &mut IndexedDataMapOfShape<Shape>|
     -> Result<Shape> {
        let acc = parent_loc.multiplied(sh_shape.location());
        let nsh = bb.make_shell();
        let mut it_f = TIterator::new(sh_shape, false, false);
        while it_f.more() {
            let f_child = it_f.value();
            let f_ori = f_child.orientation();
            let nf = rebuild_face(f_child, &acc, vmap, emap, fmap)?;
            bb.add(&nsh, &nf.oriented(f_ori))?;
            it_f.next();
        }
        nsh.set_closed(sh_shape.closed());
        Ok(nsh.into_shape())
    };

    if s.shape_type() == ShapeEnum::Solid {
        let nsol = bb.make_solid();
        let mut it_sh = TIterator::new(s, false, false);
        while it_sh.more() {
            let sh_child = it_sh.value();
            let sh_ori = sh_child.orientation();
            let nsh = rebuild_shell(sh_child, &root_loc, &mut vert_map, &mut edge_map, &mut face_map)?;
            bb.add(&nsol, &nsh.oriented(sh_ori))?;
            it_sh.next();
        }
        Ok((nsol.into_shape().oriented(s.orientation()), face_map))
    } else {
        Ok((s.clone(), face_map))
    }
}

/// Core sequential analytical solid fillet/chamfer engine.
fn run_general_ops(
    input: &Shape,
    raw_specs: Vec<(Edge, OpParams)>,
) -> Result<(Shape, FilletHistory)> {
    let prepared = prepare_specs(input, raw_specs)?;

    let unwrapped = unwrap_single_solid(input.clone())?;
    let (mut current, baked_faces) = bake_non_identity_locations(&unwrapped)?;
    let mut gen_tracks: Vec<(Shape, Vec<Shape>)> = Vec::new();
    let mut mod_tracks: Vec<(Shape, Vec<Shape>)> = Vec::new();

    // Seed original face tracking for all faces adjacent to selected edges.
    let mut tracked_face_keys = HashSet::new();
    for sp in &prepared {
        for f in [&sp.orig_f1, &sp.orig_f2] {
            if tracked_face_keys.insert(f.as_shape().tshape_addr()) {
                let mut k = f.as_shape().clone();
                k.set_orientation(Orientation::Forward);
                let mapped = baked_faces
                    .seek(&k)
                    .cloned()
                    .unwrap_or_else(|| f.as_shape().clone());
                mod_tracks.push((f.as_shape().clone(), vec![mapped]));
            }
        }
    }

    for sp in &prepared {
        let vol_before = shape_volume(&current);
        let mut clf = SolidClassifier::new(&current).map_err(|e| Error::Message(e.to_string()))?;
        let (tool, blend_face_opt, is_convex) = build_step_tool(&current, &mut clf, sp)?;

        let (next_raw, new_blend_faces) = if is_convex {
            let bop = Cut::new(current.clone(), tool);
            if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
                return Err(Error::NotDone("boolean cut failed during fillet/chamfer"));
            }
            for (_, shapes) in &mut gen_tracks {
                advance_history_shapes(
                    shapes,
                    |s| bop.modified(s).to_vec(),
                    |s| bop.is_deleted(s),
                );
            }
            for (_, shapes) in &mut mod_tracks {
                advance_history_shapes(
                    shapes,
                    |s| bop.modified(s).to_vec(),
                    |s| bop.is_deleted(s),
                );
            }
            let new_blend = match blend_face_opt {
                Some(ref bf) => {
                    let m = bop.modified(bf);
                    if !m.is_empty() {
                        m.to_vec()
                    } else if !bop.is_deleted(bf) {
                        vec![bf.clone()]
                    } else {
                        Vec::new()
                    }
                }
                None => Vec::new(),
            };
            (bop.shape().clone(), new_blend)
        } else {
            let bop = Fuse::new(current.clone(), tool);
            if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
                return Err(Error::NotDone("boolean fuse failed during fillet/chamfer"));
            }
            for (_, shapes) in &mut gen_tracks {
                advance_history_shapes(
                    shapes,
                    |s| bop.modified(s).to_vec(),
                    |s| bop.is_deleted(s),
                );
            }
            for (_, shapes) in &mut mod_tracks {
                advance_history_shapes(
                    shapes,
                    |s| bop.modified(s).to_vec(),
                    |s| bop.is_deleted(s),
                );
            }
            let new_blend = match blend_face_opt {
                Some(ref bf) => {
                    let m = bop.modified(bf);
                    if !m.is_empty() {
                        m.to_vec()
                    } else if !bop.is_deleted(bf) {
                        vec![bf.clone()]
                    } else {
                        Vec::new()
                    }
                }
                None => Vec::new(),
            };
            (bop.shape().clone(), new_blend)
        };

        let next = unwrap_single_solid(next_raw)?;
        let vol_after = shape_volume(&next);
        if !vol_after.is_finite() || vol_after <= 1e-9 {
            return Err(Error::NotDone("fillet/chamfer produced degenerate solid"));
        }
        if is_convex && vol_after >= vol_before - 1e-12 {
            return Err(Error::NotDone("convex fillet/chamfer did not remove material"));
        }
        if !is_convex && vol_after <= vol_before + 1e-12 {
            return Err(Error::NotDone("concave fillet/chamfer did not add material"));
        }

        gen_tracks.push((sp.orig_edge.as_shape().clone(), new_blend_faces));
        current = next;
    }

    // Final validity verification so we never silently return a corrupted solid.
    let valid = Analyzer::new(&current, true)
        .ok()
        .and_then(|a| a.is_valid(&current).ok())
        .unwrap_or(false);
    if !valid {
        return Err(Error::NotDone(
            "general fillet/chamfer failed BRepCheck validity",
        ));
    }

    // Populate FilletHistory with faces that exist in the final solid.
    let mut final_faces = IndexedMapOfShape::new();
    top_exp::map_shapes(&current, ShapeEnum::Face, &mut final_faces);
    let mut hist = FilletHistory::default();

    for (orig_edge, faces) in gen_tracks {
        for f in faces {
            if final_faces.find_index(&f) != 0 {
                hist.record_generated(&orig_edge, f);
            }
        }
    }
    for (orig_face, faces) in mod_tracks {
        for f in faces {
            if final_faces.find_index(&f) != 0 && !f.is_same(&orig_face) {
                hist.record_modified(&orig_face, f);
            }
        }
    }

    Ok((current, hist))
}

/// General analytical fallback for `build_fillet`.
pub(crate) fn build_general_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    let mut raw = Vec::with_capacity(specs.len());
    for sp in specs {
        if sp.variable {
            return Err(Error::NotImplemented(
                "variable-radius fillet on general solid not yet supported",
            ));
        }
        raw.push((sp.edge.clone(), OpParams::Fillet { r: sp.r1 }));
    }
    run_general_ops(input, raw)
}

/// General analytical fallback for `build_chamfer`.
pub(crate) fn build_general_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    let mut raw = Vec::with_capacity(specs.len());
    for sp in specs {
        let ref_face_fp = sp.ref_face.as_ref().map(FaceFingerprint::from_face);
        raw.push((
            sp.edge.clone(),
            OpParams::Chamfer {
                method: sp.method,
                d1: sp.d1,
                d2: sp.d2,
                angle: sp.angle,
                ref_face_fp,
            },
        ));
    }
    run_general_ops(input, raw)
}
