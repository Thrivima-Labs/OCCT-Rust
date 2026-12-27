// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! General analytical & rolling-ball solid fillet and chamfer builder using exact swept/revolved
//! tool solids (`occt-prim`), `occt-sewing`, `occt-blend` (`BlendFuncConstRad`), `BSplineSurface`
//! skinning, and Boolean operations (`occt-bop`), verified with
//! `occt-classify::brep_class3d::SolidClassifier` and `occt-check::Analyzer`.
//!
//! Handles arbitrary manifold solids (plates with holes, L-brackets, extruded polygons,
//! tubes, stepped shafts, bosses on plates, frustums, T-pipes, extruded B-spline walls):
//! - Planar-Planar straight edges (convex & concave, any dihedral angle `0 < θ < π`, constant & variable radius)
//! - Axisymmetric circular edges: `Plane`–`Cylinder`, `Plane`–`Cone`, `Cylinder`–`Cone`, `Cone`–`Cone`
//!   (convex & concave, full circles & partial arcs, fillets & chamfers, variable radius)
//! - Tangent-chain perimeters: mixed straight `Plane`–`Plane` + `Plane`–`Cylinder` circular-arc chains
//!   on a common planar face built as ONE piecewise-analytic closed ring / open ribbon tool solid
//! - Free-form rolling-ball blends: `Cylinder`–`Cylinder` 3D saddle intersections, `Plane`–`BSpline`,
//!   `Cylinder`–`BSpline`, `Cone`–`BSpline`, `BSpline`–`BSpline` via `BlendFuncConstRad` + `BSplineSurface`.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_blend::chfids::ChamfMethod;
use occt_bop::{Common, Cut, Fuse};
use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface};
use occt_brepbuilder::MakeSolid;
use occt_brepbuilder2::modifier::Unplaced;
use occt_check::Analyzer;
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::geom2d::{BezierCurve2d, Circle2d, Curve2d, Line2d};
use occt_geom::{
    BezierCurve, Circle, Curve, CurveType, GeomCurve, GeomSurface, Line, Plane, Surface,
    SurfaceType,
};
use occt_gp::{
    elslib, precision, Ax1, Ax2, Ax2d, Ax3, Circ, Dir, Dir2d, Lin, Lin2d, Pln, Pnt, Pnt2d, Vec3,
};
use occt_gprop::VolumeMemo;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_prim::MakeRevol;
use occt_sewing::Sewing;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_abs::State;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face, shell as to_shell, Iterator as TIterator};
use occt_topo::{
    Builder as BRepBuilder, Edge, Face, IndexedDataMapOfShape, IndexedDataMapOfShapeListOfShape,
    IndexedMapOfShape, Location, Orientation, Shape, ShapeEnum, Vertex,
};

use crate::chfi3d::corner_network;
use crate::chfi3d::rolling_ball::{
    apply_closed_chamfer_direct, apply_closed_rolling_ball_direct,
    apply_concave_crease_into_rounds_direct, apply_open_chamfer_direct,
    apply_open_rolling_ball_direct, apply_var_rad_planar_direct, apply_var_rad_plane_cyl_direct,
    apply_var_rad_plane_cyl_open_direct, build_axisym_hybrid_rim_riding_tool, build_chamfer_tool,
    build_curved_rim_riding_tool, build_rolling_ball_tool, build_rolling_ball_tool_to_end_planes,
    build_smooth_var_rad_planar_tool, build_var_rad_planar_tool, project_pnt_on_surface,
    sample_var_rad_plane_cyl_sections, skin_sections_to_tool_solid,
    solve_plane_curve_ball_station, BlendSection, ConcaveEndPlane, RimRideStation,
    RollingBallSegment,
};
use crate::chfi3d::polyhedron_fillet::merge_coplanar_planar_faces_by;
use crate::chfi3d::solid_builder::{
    ChamferEdgeSpec, ChamferLaw, FilletEdgeSpec, FilletHistory, RadiusLaw,
};
// `SectionShape` is the public non-circular section of `MakeFillet::add_section`; `BlendSection`
// (from rolling_ball) is the straight-or-arc section of the variable-radius tools.
use crate::chfi3d::blend_section::{BlendSection as SectionShape, SectionNet, CornerStyle, VariableSection};
use crate::error::{Error, Result};

const TOL: f64 = precision::confusion();

/// Geometric fingerprint of a face so we can identify `ref_face` or adjacent faces
/// across sequential BOP rebuilds.
#[derive(Clone, Debug)]
enum FaceFingerprint {
    Plane {
        origin: Pnt,
        normal: Dir,
    },
    Cylinder {
        origin: Pnt,
        axis: Dir,
        radius: f64,
    },
    Cone {
        origin: Pnt,
        axis: Dir,
        ref_radius: f64,
        semi_angle: f64,
    },
    Sphere {
        center: Pnt,
        radius: f64,
    },
    Sampled {
        mid: Pnt,
        normal: Dir,
    },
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
                SurfaceType::Cone => {
                    if let Ok(cone) = bas.cone() {
                        return Self::Cone {
                            origin: *cone.location(),
                            axis: *cone.axis().direction(),
                            ref_radius: cone.ref_radius(),
                            semi_angle: cone.semi_angle(),
                        };
                    }
                }
                SurfaceType::Sphere => {
                    if let Ok(sph) = bas.sphere() {
                        return Self::Sphere {
                            center: *sph.location(),
                            radius: sph.radius(),
                        };
                    }
                }
                _ => {
                    let um = 0.5 * (bas.first_u_parameter() + bas.last_u_parameter());
                    let vm = 0.5 * (bas.first_v_parameter() + bas.last_v_parameter());
                    if um.is_finite() && vm.is_finite() {
                        if let Ok(d1) = bas.d1(um, vm) {
                            if let Ok(n) = Dir::from_vec(d1.d1u.crossed(&d1.d1v)) {
                                return Self::Sampled { mid: d1.p, normal: n };
                            }
                        }
                    }
                }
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
            (
                Self::Cone { origin: o1, axis: a1, ref_radius: r1, semi_angle: al1 },
                Self::Cone { origin: o2, axis: a2, ref_radius: r2, semi_angle: al2 },
            ) => {
                let adot = a1.dot(a2);
                if adot.abs() < 1.0 - 1e-4 {
                    return false;
                }
                let v = Vec3::from_points(o2, o1);
                let ax2 = Vec3::from_dir(a2);
                let dz = v.dot(&ax2);
                let perp = v.subtracted(&ax2.scaled(dz));
                if perp.magnitude() > 1e-4 {
                    return false;
                }
                let r2_at_o1 = r2 + dz * al2.tan();
                if (r2_at_o1.abs() - r1.abs()).abs() > 1e-3 {
                    return false;
                }
                let slope2_along_a1 = (if adot >= 0.0 { 1.0 } else { -1.0 })
                    * (if r2_at_o1 >= 0.0 { 1.0 } else { -1.0 })
                    * al2.tan();
                (slope2_along_a1 - al1.tan()).abs() < 1e-3
            }
            (
                Self::Sphere { center: c1, radius: r1 },
                Self::Sphere { center: c2, radius: r2 },
            ) => c1.distance(c2) < 1e-4 && (r1 - r2).abs() < 1e-4,
            (
                Self::Sampled { mid: m1, normal: n1 },
                Self::Sampled { mid: m2, normal: n2 },
            ) => m1.distance(m2) < 1e-3 && n1.dot(n2).abs() > 1.0 - 1e-3,
            (Self::Other(a), Self::Other(b)) => a == b,
            _ => false,
        }
    }
}

/// Normalized fillet or chamfer operation parameters.
#[derive(Clone, Debug)]
enum OpParams {
    Fillet {
        r1: f64,
        r2: f64,
        variable: bool,
        law: RadiusLaw,
        /// A variable radius makes the envelope of its rolling balls, not OCCT's circles square to the spine.
        envelope: bool,
        corner: CornerStyle,
    },
    Chamfer {
        method: ChamfMethod,
        d1: f64,
        d2: f64,
        angle: f64,
        ref_face_fp: Option<FaceFingerprint>,
        /// A non-circular blend section in place of the chamfer's straight one; `d1`/`d2` are then
        /// its setbacks (`ChamfMethod::TwoDist`) and `ref_face_fp` the face of its first contact.
        section: Option<SectionShape>,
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
        /// True when this spec was merged across a narrow swallowed face (virtual corner line).
        swallowed_tiny_face: bool,
    },
    /// Straight edge shared by a `Plane` and a `Cylinder` whose axis is parallel to the edge
    /// (supports arbitrary intersection angles including 0° knife edges, convex & concave,
    /// constant-radius fillets and symmetric/two-distance/distance-angle chamfers).
    PlanarCylinderLine {
        p0: Pnt,
        p1: Pnt,
        u_e: Dir,
        len: f64,
        /// Verified outward unit normal of the planar face.
        n_p: Vec3,
        /// Unit tangent in the plane perpendicular to `u_e`, pointing INTO the planar face from the edge.
        w_p: Vec3,
        /// Cylinder center projected into the cross-section plane through `p0`.
        c_cyl_p0: Pnt,
        r_cyl: f64,
        /// `true` if solid lies INSIDE cylinder (boss/eye); `false` if solid lies OUTSIDE cylinder (groove/hole).
        cyl_is_outer: bool,
        /// Verified outward unit normal of the cylinder face at `p0`.
        n_c_e: Vec3,
        /// Unit tangent of the cylinder face at `p0` pointing INTO the cylinder face.
        w_c: Vec3,
        f_plane_fp: FaceFingerprint,
        f_cyl_fp: FaceFingerprint,
        is_convex: bool,
    },
    /// Coaxial circular edge (full circle or arc) shared by any two of `{Plane, Cylinder, Cone}`.
    AxisymmetricCircle {
        center: Pnt,
        z_dir: Dir,
        x_dir: Dir,
        y_dir: Dir,
        radius: f64,
        u0: f64,
        u1: f64,
        is_full: bool,
        /// Verified outward unit normals of face 1 and face 2 in meridian `(r_hat, z_dir)` 2D coordinates.
        n1_rz: (f64, f64),
        n2_rz: (f64, f64),
        f1_type: SurfaceType,
        f2_type: SurfaceType,
        f1_fp: FaceFingerprint,
        f2_fp: FaceFingerprint,
        is_convex: bool,
    },
    /// General curved edge (`Cylinder`–`Cylinder`, `Plane`–`BSpline`, `Cylinder`–`BSpline`, etc.)
    /// solved via `occt-blend` (`BlendFuncConstRad`) rolling-ball spine evaluation.
    RollingBall {
        p_start: Pnt,
        p_mid: Pnt,
        p_end: Pnt,
        /// Outward unit normals of face 1 and face 2 at `p_mid` (used for rematching after BOP/bake).
        n1_mid_out: Vec3,
        n2_mid_out: Vec3,
        f1_fp: FaceFingerprint,
        f2_fp: FaceFingerprint,
        is_convex: bool,
        is_self_closed: bool,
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

thread_local! {
    /// The face shares of the solids measured while `run_general_ops` runs: each step changes a
    /// few faces of the solid and keeps the rest, which need not be integrated again.
    static VOLUMES: std::cell::RefCell<Option<VolumeMemo>> = const { std::cell::RefCell::new(None) };
}

/// Keeps a `VOLUMES` memo while it lives, unless an outer one already does.
struct VolumesInScope(bool);

impl VolumesInScope {
    fn enter() -> VolumesInScope {
        VOLUMES.with(|m| {
            let mut m = m.borrow_mut();
            let fresh = m.is_none();
            if fresh {
                *m = Some(VolumeMemo::new(occt_gp::gp::ORIGIN));
            }
            VolumesInScope(fresh)
        })
    }
}

impl Drop for VolumesInScope {
    fn drop(&mut self) {
        if self.0 {
            VOLUMES.with(|m| *m.borrow_mut() = None);
        }
    }
}

/// The signed volume of a closed shape, its faces integrated about the origin (`VolumeMemo`):
/// the same number with or without a memo in scope.
fn shape_volume(s: &Shape) -> f64 {
    VOLUMES
        .with(|m| match m.borrow_mut().as_mut() {
            Some(memo) => memo.volume(s),
            None => VolumeMemo::new(occt_gp::gp::ORIGIN).volume(s),
        })
        .unwrap_or(0.0)
}

/// How much larger `after` is than `before`, measured on the faces they do not share.
fn volume_between(before: &Shape, after: &Shape) -> Result<f64> {
    let faces = |s: &Shape| {
        let mut m = IndexedMapOfShape::new();
        top_exp::map_shapes(s, ShapeEnum::Face, &mut m);
        m
    };
    let (old, new) = (faces(before), faces(after));
    let of = |a: &IndexedMapOfShape, b: &IndexedMapOfShape| -> Result<f64> {
        let bb = BRepBuilder;
        let all = bb.make_compound();
        for i in 1..=a.extent() {
            if !b.contains(a.find_key(i)) {
                bb.add(all.as_shape(), a.find_key(i))?;
            }
        }
        // (from the same origin for both: neither compound is located)
        occt_gprop::brep_gprop::volume_properties_full(all.as_shape(), 1e-9, false)
            .map(|v| v.0.mass())
            .map_err(|_| Error::NotDone("a solid's volume could not be measured"))
    };
    Ok(of(&new, &old)? - of(&old, &new)?)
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
/// Compute exact 2D rim-riding fillet tangency on `(F_short, F_keep)` where `F_short` ends at a
/// sharp rim at distance `w_rim` (`0 < w_rim <= d_short`) along `w_short` from `corner_uv`.
/// Returns `(s_keep, t_keep, t_rim, center, mid_arc)` in 2D coordinates.
fn rim_riding_tangency_2d(
    corner_uv: (f64, f64),
    n_keep: (f64, f64),
    w_short: (f64, f64),
    w_keep: (f64, f64),
    is_convex: bool,
    r: f64,
    w_rim: f64,
) -> Result<(f64, (f64, f64), (f64, f64), (f64, f64), (f64, f64))> {
    let t_rim = add2(corner_uv, scale2(w_short, w_rim));
    let v = sub2(t_rim, corner_uv);
    let p_w = dot2(v, w_keep);
    let p_n = dot2(v, n_keep);
    let c_sign = if is_convex { -1.0 } else { 1.0 };
    let dn = c_sign * r - p_n;
    let disc = r * r - dn * dn;
    if disc <= 1e-12 {
        return Err(Error::RadiusTooBig(
            "rim-riding fillet circle does not exist",
        ));
    }
    let s_keep = p_w + disc.sqrt();
    if s_keep <= 1e-6 {
        return Err(Error::RadiusTooBig("degenerate rim-riding setback"));
    }
    let t_keep = add2(corner_uv, scale2(w_keep, s_keep));
    let center = add2(t_keep, scale2(n_keep, c_sign * r));
    let u1 = normalize2(sub2(t_keep, center))?;
    let u2 = normalize2(sub2(t_rim, center))?;
    let bis = normalize2(add2(u1, u2))?;
    let mid_arc = add2(center, scale2(bis, r));
    Ok((s_keep, t_keep, t_rim, center, mid_arc))
}

/// Build the 2D cross-section face for a constant-radius sharp rim-riding fillet (`SurfRst`):
/// tangent to `F_keep` at `t_keep` and passing through the sharp rim `t_rim = corner + w_rim * w_short`.
/// - For concave outer drop-offs (`!is_convex`): 4-vertex + arc loop `[t_keep, b_keep, b_e, t_rim]`
///   so the Fuse tool stays strictly inside the solid behind `t_rim` with zero overhang.
/// - For convex inner rising walls (`is_convex`): 5-vertex + arc loop
///   `[t_keep, b_keep, b_e, b_rim, t_rim]` where `b_rim = t_rim + margin * wall_dir` runs along
///   the rising wall with zero gouge, giving BOP an exact coplanar trim face on the rising wall.
#[allow(clippy::too_many_arguments)]
fn build_rim_riding_profile_face(
    pos: &Ax3,
    corner_uv: (f64, f64),
    n1_uv: (f64, f64),
    n2_uv: (f64, f64),
    is_convex: bool,
    r: f64,
    short_side: usize,
    w_rim: f64,
    wall_dir_uv: Option<(f64, f64)>,
    margin: f64,
) -> Result<(Face, Edge)> {
    let origin = *pos.location();
    let x_vec = Vec3::from_dir(pos.x_direction());
    let y_vec = Vec3::from_dir(pos.y_direction());

    let n1 = normalize2(n1_uv)?;
    let n2 = normalize2(n2_uv)?;
    let ndot = dot2(n1, n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
    let theta = PI - ndot.acos();
    let sin_h = (0.5 * theta).sin();
    if sin_h < 1e-6 {
        return Err(Error::Construction("degenerate dihedral angle"));
    }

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

    let (n_short, n_keep, w_short, w_keep) = if short_side == 1 {
        (n1, n2, w1, w2)
    } else {
        (n2, n1, w2, w1)
    };

    let (_s_keep, t_keep, t_rim, c_arc, m_arc) =
        rim_riding_tangency_2d(corner_uv, n_keep, w_short, w_keep, is_convex, r, w_rim)?;

    let s_m = if is_convex { margin } else { -margin };
    let b_keep = add2(t_keep, scale2(n_keep, s_m));
    let b_e = add2(corner_uv, scale2(b_out, s_m / sin_h));

    let mut poly_pts: Vec<(f64, f64)> = if is_convex {
        let w_dir = wall_dir_uv
            .and_then(|d| normalize2(d).ok())
            .filter(|&d| dot2(d, n_short) > 1e-3)
            .unwrap_or(n_short);
        let b_rim = add2(t_rim, scale2(w_dir, margin));
        vec![t_keep, b_keep, b_e, b_rim, t_rim]
    } else {
        vec![t_keep, b_keep, b_e, t_rim]
    };

    let mut area_pts = poly_pts.clone();
    area_pts.push(m_arc);
    if polygon_signed_area(&area_pts) < 0.0 {
        poly_pts.reverse();
    }

    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(*pos))));
    let bb = BRepBuilder;
    let face = bb.make_face(Some(surf), TOL);
    let verts: Vec<Vertex> = poly_pts
        .iter()
        .map(|&uv| bb.make_vertex(&from_2d(&origin, &x_vec, &y_vec, uv), TOL))
        .collect();

    let n_v = verts.len();
    let w = bb.make_wire();
    for i in 0..(n_v - 1) {
        let e = make_line_edge_on_plane(&bb, &verts[i], &verts[i + 1], &face, pos)?;
        bb.add(&w, &e)?;
    }
    let e_arc = make_arc_edge_on_plane(
        &bb,
        &verts[n_v - 1],
        &verts[0],
        poly_pts[n_v - 1],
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
}

/// Build the 2D cross-section profile face for a constant-radius fillet whose ball rolls over a
/// smooth tangent edge on the short planar face onto an earlier opposite-convexity cylindrical
/// round `(c_prev, r_prev)` parallel to the spine edge.
///
/// The fillet arc of radius `r` centered at `c_ball` runs from `t_keep` (tangent to `F_keep`) to
/// `t_cyl` (externally tangent to the earlier cylinder), with backing `(b_keep, b_corner, b_cyl)`
/// strictly inside the solid (concave) or strictly outside the solid (convex).
#[allow(clippy::too_many_arguments)]
fn build_roll_onto_cyl_profile_face(
    pos: &Ax3,
    corner_uv: (f64, f64),
    n_keep_uv: (f64, f64),
    b_out_uv: (f64, f64),
    sin_h: f64,
    is_convex: bool,
    r: f64,
    t_keep_uv: (f64, f64),
    t_cyl_uv: (f64, f64),
    c_ball_uv: (f64, f64),
    n_cyl_out_uv: (f64, f64),
    margin: f64,
) -> Result<(Face, Edge)> {
    let origin = *pos.location();
    let x_vec = Vec3::from_dir(pos.x_direction());
    let y_vec = Vec3::from_dir(pos.y_direction());

    let n_keep = normalize2(n_keep_uv)?;
    let b_out = normalize2(b_out_uv)?;
    let n_cyl_out = normalize2(n_cyl_out_uv)?;

    let u_k = normalize2(sub2(t_keep_uv, c_ball_uv))?;
    let u_c = normalize2(sub2(t_cyl_uv, c_ball_uv))?;
    let u_mid = normalize2(add2(u_k, u_c))?;
    let m_arc = add2(c_ball_uv, scale2(u_mid, r));

    let s_m = if is_convex { margin } else { -margin };
    let b_keep = add2(t_keep_uv, scale2(n_keep, s_m));
    let b_e = add2(corner_uv, scale2(b_out, s_m / sin_h));
    let b_cyl = add2(t_cyl_uv, scale2(n_cyl_out, s_m));

    let mut poly_pts = vec![t_keep_uv, b_keep, b_e, b_cyl, t_cyl_uv];
    let mut area_pts = poly_pts.clone();
    area_pts.push(m_arc);
    if polygon_signed_area(&area_pts) < 0.0 {
        poly_pts.reverse();
    }

    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(*pos))));
    let bb = BRepBuilder;
    let face = bb.make_face(Some(surf), TOL);
    let verts: Vec<Vertex> = poly_pts
        .iter()
        .map(|&uv| bb.make_vertex(&from_2d(&origin, &x_vec, &y_vec, uv), TOL))
        .collect();

    let n_v = verts.len();
    let w = bb.make_wire();
    for i in 0..(n_v - 1) {
        let e = make_line_edge_on_plane(&bb, &verts[i], &verts[i + 1], &face, pos)?;
        bb.add(&w, &e)?;
    }
    let e_arc = make_arc_edge_on_plane(
        &bb,
        &verts[n_v - 1],
        &verts[0],
        poly_pts[n_v - 1],
        m_arc,
        poly_pts[0],
        c_ball_uv,
        r,
        &face,
        pos,
    )?;
    bb.add(&w, &e_arc)?;
    w.set_closed(true);
    bb.add(&face, &w)?;
    occt_prim::builder::update_face(&face);
    Ok((face, e_arc))
}

/// Result of inspecting a planar face `F_short` for a parallel smooth tangent edge leading onto
/// an earlier cylindrical round within setback distance `d_s`.
enum EarlierCylOnShortFace {
    /// Same convexity as the new round: the new round keeps its radius as if `F_short` ran on
    /// and trims against the earlier cylinder along a crease.
    SameConvexityTrim,
    /// Opposite convexity: the new ball of radius `r` rolls tangentially onto the earlier cylinder
    /// `(c_prev_p0, r_prev)` with exact contact points `t_keep_p0` and `t_cyl_p0` (in the
    /// cross-section plane through `p0`).
    OppositeConvexityRoll {
        short_side: usize,
        s_keep: f64,
        t_keep_p0: Pnt,
        t_cyl_p0: Pnt,
        c_ball_p0: Pnt,
        n_cyl_out: Vec3,
        r_prev: f64,
        /// Longitudinal coordinate `u` along `u_e` from `p0` where the earlier cylinder exists.
        probe_u: f64,
    },
}

/// Detect whether planar face `f_short_fp` ends at a smooth tangent edge parallel to `(p0, u_e)`
/// within `0 < w_tan < d_s` meeting an earlier cylindrical round (either same-convexity trim or
/// opposite-convexity tangent roll-onto).
#[allow(clippy::too_many_arguments)]
fn detect_planar_earlier_cyl_round(
    current_solid: &Shape,
    current_vol: f64,
    clf: &mut SolidClassifier,
    ef_map: &IndexedDataMapOfShape<Vec<Shape>>,
    p0: &Pnt,
    u_e: &Dir,
    len: f64,
    f_short_fp: &FaceFingerprint,
    short_side: usize,
    n_s: &Vec3,
    w_s: &Vec3,
    n_k: &Vec3,
    w_k: &Vec3,
    d_s: f64,
    r: f64,
    is_convex: bool,
) -> Option<EarlierCylOnShortFace> {
    let ue_v = Vec3::from_dir(u_e);
    let c_sign = if is_convex { -1.0 } else { 1.0 };
    let vol_sign = if current_vol >= 0.0 { 1.0 } else { -1.0 };

    let mut ex_f = occt_topo::Explorer::find(current_solid, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(face) = to_face(&f_sh) else { continue };
        if !FaceFingerprint::from_face(&face).matches(f_short_fp) {
            continue;
        }
        let mut ex_e = occt_topo::Explorer::find(&f_sh, ShapeEnum::Edge);
        while ex_e.more() {
            let e_sh = ex_e.current().clone();
            ex_e.next();
            let Ok(edge) = to_edge(&e_sh) else { continue };
            if brep_tool::degenerated(&edge) {
                continue;
            }
            let Ok((Some(c_w), t0, t1)) = brep_tool::curve_transformed(&edge) else {
                continue;
            };
            let (Ok(qa), Ok(qb), Ok(qm)) = (c_w.d0(t0), c_w.d0(t1), c_w.d0(0.5 * (t0 + t1))) else {
                continue;
            };
            let chord = Vec3::from_points(&qa, &qb);
            let clen = chord.magnitude();
            if clen < 1e-4 {
                continue;
            }
            let Ok(cdir) = chord.normalized() else { continue };
            if cdir.dot(&ue_v).abs() < 1.0 - 1e-7 {
                continue;
            }
            // Check longitudinal overlap with `[0, len]`.
            let ua = Vec3::from_points(p0, &qa).dot(&ue_v);
            let ub = Vec3::from_points(p0, &qb).dot(&ue_v);
            let u_lo = ua.min(ub).max(0.0);
            let u_hi = ua.max(ub).min(len);
            if u_hi - u_lo < 1e-3 {
                continue;
            }
            let probe_u = 0.5 * (u_lo + u_hi);
            let v_pm = Vec3::from_points(p0, &qm);
            if v_pm.dot(n_s).abs() > 1e-3 {
                continue;
            }
            let w_tan = v_pm.dot(w_s);
            if w_tan <= 1e-4 || w_tan >= d_s - 1e-4 {
                continue;
            }
            let eidx = ef_map.find_index(&e_sh);
            if eidx == 0 {
                continue;
            }
            for adj_f in ef_map.find_from_index(eidx) {
                if adj_f.is_same(&f_sh) {
                    continue;
                }
                let Ok(nbr_f) = to_face(adj_f) else { continue };
                let (Some(hs), loc) = brep_tool::surface(&nbr_f) else { continue };
                let hs_w = if loc.is_identity() {
                    hs
                } else if let Ok(s) = hs.transformed(loc.transformation()) {
                    Arc::new(s)
                } else {
                    continue;
                };
                let Surface::Cylinder(cyl) = hs_w.as_ref() else { continue };
                let cyl_ax = Vec3::from_dir(cyl.position().direction());
                if cyl_ax.dot(&ue_v).abs() < 1.0 - 1e-3 {
                    continue;
                }
                // Check smooth tangency along `e_tan` (`n_nbr · n_s > 1 - 1e-3`).
                let Some(n_nbr) = face_outward_normal_at_pnt(current_solid, current_vol, adj_f, &qm)
                else {
                    continue;
                };
                if n_nbr.dot(n_s) < 1.0 - 1e-3 {
                    continue;
                }
                let r_prev = cyl.radius();
                let pos = cyl.position();
                let handed = if pos.direct() { 1.0 } else { -1.0 };
                let s_ori = if adj_f.orientation() == Orientation::Reversed { -1.0 } else { 1.0 };
                let prev_is_convex = handed * s_ori * vol_sign > 0.0;

                // Project cylinder axis onto the cross-section plane through `p0`.
                let c_raw = *pos.location();
                let v_pc = Vec3::from_points(p0, &c_raw);
                let c_prev_p0 = p0.translated(&v_pc.subtracted(&ue_v.scaled(v_pc.dot(&ue_v))));

                if prev_is_convex == is_convex {
                    if !is_convex {
                        continue;
                    }
                    // Same convexity (convex new round trimming against convex earlier round):
                    // verify the two circles intersect cleanly.
                    let c_new_p0 = p0
                        .translated(&w_s.scaled(d_s))
                        .translated(&n_s.scaled(-r));
                    let dist = c_new_p0.distance(&c_prev_p0);
                    if dist > (r_prev - r).abs() + 1e-5 && dist < r_prev + r - 1e-5 {
                        return Some(EarlierCylOnShortFace::SameConvexityTrim);
                    }
                    continue;
                }

                // Opposite convexity: solve `||C_ball(s) - C_prev||^2 = (R_prev + r)^2`
                // with `C_ball(s) = p0 + c_sign * r * n_k + s * w_k`.
                let p_base = p0.translated(&n_k.scaled(c_sign * r));
                let v0 = Vec3::from_points(&c_prev_p0, &p_base);
                let r_sum = r_prev + r;
                let b_q = v0.dot(w_k);
                let c_q = v0.dot(&v0) - r_sum * r_sum;
                let disc = b_q * b_q - c_q;
                if disc <= 1e-10 {
                    continue;
                }
                let sq = disc.sqrt();
                let p_tan_p0 = p0.translated(&w_s.scaled(w_tan));
                let mut best: Option<(f64, f64, Pnt, Pnt, Pnt, Vec3)> = None;
                for s_cand in [-b_q + sq, -b_q - sq] {
                    if s_cand <= 1e-5 {
                        continue;
                    }
                    let c_ball_p0 = p_base.translated(&w_k.scaled(s_cand));
                    let v_cp = Vec3::from_points(&c_prev_p0, &c_ball_p0);
                    let d_cp = v_cp.magnitude();
                    if (d_cp - r_sum).abs() > 1e-5 {
                        continue;
                    }
                    let u_cp = v_cp.scaled(1.0 / d_cp);
                    let t_cyl_p0 = c_prev_p0.translated(&u_cp.scaled(r_prev));
                    let t_keep_p0 = p0.translated(&w_k.scaled(s_cand));
                    // Outward solid normal of `F_cyl` at `t_cyl_p0`.
                    let n_cyl_out = if prev_is_convex { u_cp } else { u_cp.reversed() };
                    // Verify `t_keep` lies on `F_keep` and `t_cyl` lies on `F_cyl` at `probe_u`.
                    let shift = ue_v.scaled(probe_u);
                    let tiny_k = (s_cand * 0.02).clamp(1e-4, 0.02);
                    let tiny_c = (r_prev.min(r) * 0.02).clamp(1e-4, 0.02);
                    let tk_in = t_keep_p0.translated(&shift).translated(&n_k.scaled(-tiny_k));
                    let tc_in = t_cyl_p0.translated(&shift).translated(&n_cyl_out.scaled(-tiny_c));
                    let tc_out = t_cyl_p0.translated(&shift).translated(&n_cyl_out.scaled(tiny_c));
                    if !matches!(classify_pnt(clf, &tk_in), State::In | State::On) {
                        continue;
                    }
                    if !matches!(classify_pnt(clf, &tc_in), State::In | State::On) {
                        continue;
                    }
                    if classify_pnt(clf, &tc_out) != State::Out {
                        continue;
                    }
                    let dist_tan = t_cyl_p0.distance(&p_tan_p0);
                    if best.as_ref().is_none_or(|b| dist_tan < b.0) {
                        best = Some((dist_tan, s_cand, t_keep_p0, t_cyl_p0, c_ball_p0, n_cyl_out));
                    }
                }
                if let Some((_, s_keep, t_keep_p0, t_cyl_p0, c_ball_p0, n_cyl_out)) = best {
                    return Some(EarlierCylOnShortFace::OppositeConvexityRoll {
                        short_side,
                        s_keep,
                        t_keep_p0,
                        t_cyl_p0,
                        c_ball_p0,
                        n_cyl_out,
                        r_prev,
                        probe_u,
                    });
                }
            }
        }
    }
    None
}

/// Result of inspecting an axisymmetric face `F_short` for a coaxial smooth tangent circle
/// leading onto an earlier `Torus` or `Sphere` round within setback distance `d_s`.
enum EarlierAxisymRound {
    SameConvexityTrim,
    OppositeConvexityRoll {
        short_side: usize,
        t_keep_rz: (f64, f64),
        t_prev_rz: (f64, f64),
        c_ball_rz: (f64, f64),
        n_prev_out_rz: (f64, f64),
        r_prev: f64,
    },
}

/// Detect whether an axisymmetric face `f_short_fp` ends at a smooth coaxial tangent circle within
/// `0 < w_tan < d_s` meeting an earlier coaxial `Torus` or `Sphere` round (either same-convexity
/// trim or opposite-convexity tangent roll-onto).
#[allow(clippy::too_many_arguments)]
fn detect_axisym_earlier_round(
    current_solid: &Shape,
    current_vol: f64,
    clf: &mut SolidClassifier,
    ef_map: &IndexedDataMapOfShape<Vec<Shape>>,
    center: &Pnt,
    z_dir: &Dir,
    sample_angs: &[f64],
    x_v: &Vec3,
    y_v: &Vec3,
    corner_rz: (f64, f64),
    f_short_fp: &FaceFingerprint,
    short_side: usize,
    n_s_rz: (f64, f64),
    w_s_rz: (f64, f64),
    n_k_rz: (f64, f64),
    w_k_rz: (f64, f64),
    d_s: f64,
    r: f64,
    is_convex: bool,
) -> Option<EarlierAxisymRound> {
    let z_v = Vec3::from_dir(z_dir);
    let vol_sign = if current_vol >= 0.0 { 1.0 } else { -1.0 };
    let c_sign = if is_convex { -1.0 } else { 1.0 };
    let c_new_rz = sub2(add2(corner_rz, scale2(w_s_rz, d_s)), scale2(n_s_rz, r));
    let pnt_rz = |ang: f64, rz: (f64, f64)| -> Pnt {
        let rh = x_v.scaled(ang.cos()).added(&y_v.scaled(ang.sin()));
        center.translated(&rh.scaled(rz.0)).translated(&z_v.scaled(rz.1))
    };

    let mut ex_f = occt_topo::Explorer::find(current_solid, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(face) = to_face(&f_sh) else { continue };
        if !FaceFingerprint::from_face(&face).matches(f_short_fp) {
            continue;
        }
        let mut ex_e = occt_topo::Explorer::find(&f_sh, ShapeEnum::Edge);
        while ex_e.more() {
            let e_sh = ex_e.current().clone();
            ex_e.next();
            let Ok(edge) = to_edge(&e_sh) else { continue };
            if brep_tool::degenerated(&edge) {
                continue;
            }
            let Ok((Some(c_w), t0, t1)) = brep_tool::curve_transformed(&edge) else {
                continue;
            };
            let Ok(qm) = c_w.d0(0.5 * (t0 + t1)) else { continue };
            let v_cq = Vec3::from_points(center, &qm);
            let qz = v_cq.dot(&z_v);
            let q_rad = v_cq.subtracted(&z_v.scaled(qz));
            let qr = q_rad.magnitude();
            let dv_rz = (qr - corner_rz.0, qz - corner_rz.1);
            if dot2(dv_rz, n_s_rz).abs() > 1e-3 {
                continue;
            }
            let w_tan = dot2(dv_rz, w_s_rz);
            if w_tan <= 1e-4 || w_tan >= d_s - 1e-4 {
                continue;
            }
            let eidx = ef_map.find_index(&e_sh);
            if eidx == 0 {
                continue;
            }
            let Ok(rh_q) = q_rad.normalized() else { continue };
            let n_s_3d = rh_q.scaled(n_s_rz.0).added(&z_v.scaled(n_s_rz.1));
            for adj_f in ef_map.find_from_index(eidx) {
                if adj_f.is_same(&f_sh) {
                    continue;
                }
                let Ok(nbr_f) = to_face(adj_f) else { continue };
                let (Some(hs), loc) = brep_tool::surface(&nbr_f) else { continue };
                let hs_w = if loc.is_identity() {
                    hs
                } else if let Ok(s) = hs.transformed(loc.transformation()) {
                    Arc::new(s)
                } else {
                    continue;
                };
                let Some(n_nbr) = face_outward_normal_at_pnt(current_solid, current_vol, adj_f, &qm)
                else {
                    continue;
                };
                if n_nbr.dot(&n_s_3d) < 1.0 - 1e-3 {
                    continue;
                }
                let s_ori = if adj_f.orientation() == Orientation::Reversed { -1.0 } else { 1.0 };
                let (c_prev_rz, r_prev, prev_is_convex) = match hs_w.as_ref() {
                    Surface::Torus(tor) => {
                        let pos = tor.position();
                        if Vec3::from_dir(pos.direction()).dot(&z_v).abs() < 1.0 - 1e-3 {
                            continue;
                        }
                        let handed = if pos.direct() { 1.0 } else { -1.0 };
                        let tz = Vec3::from_points(center, pos.location()).dot(&z_v);
                        ((tor.major_radius(), tz), tor.minor_radius(), handed * s_ori * vol_sign > 0.0)
                    }
                    Surface::Sphere(sph) => {
                        let pos = sph.position();
                        let handed = if pos.direct() { 1.0 } else { -1.0 };
                        let sz = Vec3::from_points(center, pos.location()).dot(&z_v);
                        ((0.0, sz), sph.radius(), handed * s_ori * vol_sign > 0.0)
                    }
                    _ => continue,
                };
                if prev_is_convex == is_convex {
                    if !is_convex {
                        continue;
                    }
                    let dist = ((c_new_rz.0 - c_prev_rz.0).powi(2) + (c_new_rz.1 - c_prev_rz.1).powi(2)).sqrt();
                    if dist > (r_prev - r).abs() + 1e-5 && dist < r_prev + r - 1e-5 {
                        return Some(EarlierAxisymRound::SameConvexityTrim);
                    }
                    continue;
                }

                // Opposite convexity: solve `||C_ball(s) - c_prev_rz||^2 = (r_prev + r)^2`
                // with `C_ball(s) = corner_rz + c_sign * r * n_k_rz + s * w_k_rz`.
                let p_base = add2(corner_rz, scale2(n_k_rz, c_sign * r));
                let v0 = sub2(p_base, c_prev_rz);
                let r_sum = r_prev + r;
                let b_q = dot2(v0, w_k_rz);
                let c_q = dot2(v0, v0) - r_sum * r_sum;
                let disc = b_q * b_q - c_q;
                if disc <= 1e-10 {
                    continue;
                }
                let sq = disc.sqrt();
                let p_tan_rz = add2(corner_rz, scale2(w_s_rz, w_tan));
                let mut best: Option<(f64, (f64, f64), (f64, f64), (f64, f64), (f64, f64))> = None;
                for s_cand in [-b_q + sq, -b_q - sq] {
                    if s_cand <= 1e-5 {
                        continue;
                    }
                    let c_ball_rz = add2(p_base, scale2(w_k_rz, s_cand));
                    let v_cp = sub2(c_ball_rz, c_prev_rz);
                    let d_cp = v_cp.0.hypot(v_cp.1);
                    if (d_cp - r_sum).abs() > 1e-5 {
                        continue;
                    }
                    let u_cp = (v_cp.0 / d_cp, v_cp.1 / d_cp);
                    let t_prev_rz = add2(c_prev_rz, scale2(u_cp, r_prev));
                    let t_keep_rz = add2(corner_rz, scale2(w_k_rz, s_cand));
                    if t_keep_rz.0 <= 1e-4 || t_prev_rz.0 <= 1e-4 {
                        continue;
                    }
                    let n_prev_out_rz = if prev_is_convex { u_cp } else { (-u_cp.0, -u_cp.1) };
                    let tiny_k = (s_cand * 0.02).clamp(1e-4, 0.02);
                    let tiny_c = (r_prev.min(r) * 0.02).clamp(1e-4, 0.02);
                    let ang = sample_angs[0];
                    let tk_in = pnt_rz(ang, sub2(t_keep_rz, scale2(n_k_rz, tiny_k)));
                    let tc_in = pnt_rz(ang, sub2(t_prev_rz, scale2(n_prev_out_rz, tiny_c)));
                    let tc_out = pnt_rz(ang, add2(t_prev_rz, scale2(n_prev_out_rz, tiny_c)));
                    if !matches!(classify_pnt(clf, &tk_in), State::In | State::On) {
                        continue;
                    }
                    if !matches!(classify_pnt(clf, &tc_in), State::In | State::On) {
                        continue;
                    }
                    if classify_pnt(clf, &tc_out) != State::Out {
                        continue;
                    }
                    let d_tan = (t_prev_rz.0 - p_tan_rz.0).hypot(t_prev_rz.1 - p_tan_rz.1);
                    if best.as_ref().is_none_or(|b| d_tan < b.0) {
                        best = Some((d_tan, t_keep_rz, t_prev_rz, c_ball_rz, n_prev_out_rz));
                    }
                }
                if let Some((_, t_keep_rz, t_prev_rz, c_ball_rz, n_prev_out_rz)) = best {
                    return Some(EarlierAxisymRound::OppositeConvexityRoll {
                        short_side,
                        t_keep_rz,
                        t_prev_rz,
                        c_ball_rz,
                        n_prev_out_rz,
                        r_prev,
                    });
                }
            }
        }
    }
    None
}

/// Try to build a 3D tool solid for a constant-radius `PlanarPlanar` fillet whose contact on
/// `F_short` crosses an **oblique** smooth tangent edge onto an earlier opposite-convexity
/// cylindrical round (e.g. `fillet-eave-askew-over-a-rounded-rim`).
///
/// The ball rolls on `(F_keep, F_short)` wherever `w_tan(u) >= d_s`, and rolls tangentially on
/// `(F_keep, F_cyl)` in closed form (`P_off ∩ StationPlane(u) ∩ Cyl_off`) wherever `w_tan(u) < d_s`.
/// Uses `build_curved_rim_riding_tool` + `clip_tool_by_halfspace` to trim cleanly to oblique end walls.
#[allow(clippy::too_many_arguments)]
fn try_build_planar_oblique_cyl_roll_tool(
    current_solid: &Shape,
    current_vol: f64,
    clf: &mut SolidClassifier,
    all_prepared: &[PreparedSpec],
    spec_idx: usize,
    p0: &Pnt,
    p1: &Pnt,
    u_e: &Dir,
    len: f64,
    n1: &Vec3,
    n2: &Vec3,
    w1: &Vec3,
    w2: &Vec3,
    d1: f64,
    d2: f64,
    r: f64,
    f1_fp: &FaceFingerprint,
    f2_fp: &FaceFingerprint,
    is_convex: bool,
) -> Result<Option<(Shape, Vec<Shape>, bool)>> {
    let ue_v = Vec3::from_dir(u_e);
    let ndot = n1.dot(n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
    let theta = PI - ndot.acos();
    let sin_h = (0.5 * theta).sin();
    if sin_h < 1e-6 {
        return Ok(None);
    }
    let b_out = n1.added(n2).normalized()?;
    let c_sign = if is_convex { -1.0 } else { 1.0 };
    let s_m = if is_convex { 1.0 } else { -1.0 };
    let vol_sign = if current_vol >= 0.0 { 1.0 } else { -1.0 };

    let mut ef_map: IndexedDataMapOfShape<Vec<Shape>> = IndexedDataMapOfShape::new();
    top_exp::map_shapes_and_ancestors(current_solid, ShapeEnum::Edge, ShapeEnum::Face, &mut ef_map);

    // Search both F1 and F2 for an oblique straight smooth tangent edge meeting an opposite-convexity Cylinder.
    struct ObliqueHit {
        n_k: Vec3,
        w_k: Vec3,
        w_s: Vec3,
        d_k: f64,
        d_s: f64,
        w_tan_0: f64,
        slope: f64,
        c_cyl: Pnt,
        a_cyl: Vec3,
        r_prev: f64,
        prev_is_convex: bool,
    }
    let mut hit: Option<ObliqueHit> = None;

    'side_loop: for (f_s_fp, n_s, w_s, n_k, w_k, d_s, d_k) in [
        (f1_fp, *n1, *w1, *n2, *w2, d1, d2),
        (f2_fp, *n2, *w2, *n1, *w1, d2, d1),
    ] {
        let mut ex_f = occt_topo::Explorer::find(current_solid, ShapeEnum::Face);
        while ex_f.more() {
            let f_sh = ex_f.current().clone();
            ex_f.next();
            let Ok(face) = to_face(&f_sh) else { continue };
            if !FaceFingerprint::from_face(&face).matches(f_s_fp) {
                continue;
            }
            let mut ex_e = occt_topo::Explorer::find(&f_sh, ShapeEnum::Edge);
            while ex_e.more() {
                let e_sh = ex_e.current().clone();
                ex_e.next();
                let Ok(edge) = to_edge(&e_sh) else { continue };
                if brep_tool::degenerated(&edge) {
                    continue;
                }
                let Ok((Some(c_w), t0, t1)) = brep_tool::curve_transformed(&edge) else {
                    continue;
                };
                let (Ok(qa), Ok(qb), Ok(qm)) = (c_w.d0(t0), c_w.d0(t1), c_w.d0(0.5 * (t0 + t1))) else {
                    continue;
                };
                let chord = Vec3::from_points(&qa, &qb);
                if chord.magnitude() < 1e-4 {
                    continue;
                }
                let Ok(t_hat) = chord.normalized() else { continue };
                // Must be strictly non-parallel (oblique, including slight tilt/lean skew) and lie in plane `f_short`.
                let par = t_hat.dot(&ue_v).abs();
                if par >= 1.0 - 1e-7 || t_hat.dot(&n_s).abs() > 1e-3 {
                    continue;
                }
                if Vec3::from_points(p0, &qm).dot(&n_s).abs() > 1e-3 {
                    continue;
                }
                let Ok(mut m_t) = n_s.crossed(&t_hat).normalized() else { continue };
                if m_t.dot(&w_s) < 0.0 {
                    m_t = m_t.reversed();
                }
                let denom_ws = w_s.dot(&m_t);
                if denom_ws.abs() < 1e-3 {
                    continue;
                }
                let w_tan_0 = Vec3::from_points(p0, &qm).dot(&m_t) / denom_ws;
                let slope = -(ue_v.dot(&m_t)) / denom_ws;
                let w_lo = w_tan_0.min(w_tan_0 + slope * len);
                let w_hi = w_tan_0.max(w_tan_0 + slope * len);
                // Must actually cross into `w_tan < d_s` somewhere along `[0, len]` (and stay positive).
                if w_lo >= d_s - 1e-4 || w_hi <= 1e-4 {
                    continue;
                }
                let eidx = ef_map.find_index(&e_sh);
                if eidx == 0 {
                    continue;
                }
                for adj_f in ef_map.find_from_index(eidx) {
                    if adj_f.is_same(&f_sh) {
                        continue;
                    }
                    let Ok(nbr_f) = to_face(adj_f) else { continue };
                    let (Some(hs), loc) = brep_tool::surface(&nbr_f) else { continue };
                    let hs_w = if loc.is_identity() {
                        hs
                    } else if let Ok(s) = hs.transformed(loc.transformation()) {
                        Arc::new(s)
                    } else {
                        continue;
                    };
                    let Surface::Cylinder(cyl) = hs_w.as_ref() else { continue };
                    let a_cyl = Vec3::from_dir(cyl.position().direction());
                    if a_cyl.dot(&t_hat).abs() < 1.0 - 1e-3 {
                        continue;
                    }
                    let Some(n_nbr) = face_outward_normal_at_pnt(current_solid, current_vol, adj_f, &qm)
                    else {
                        continue;
                    };
                    if n_nbr.dot(&n_s) < 1.0 - 1e-3 {
                        continue;
                    }
                    let pos = cyl.position();
                    let handed = if pos.direct() { 1.0 } else { -1.0 };
                    let s_ori = if adj_f.orientation() == Orientation::Reversed { -1.0 } else { 1.0 };
                    let prev_is_convex = handed * s_ori * vol_sign > 0.0;
                    if prev_is_convex == is_convex {
                        continue;
                    }
                    hit = Some(ObliqueHit {
                        n_k,
                        w_k,
                        w_s,
                        d_k,
                        d_s,
                        w_tan_0,
                        slope,
                        c_cyl: *pos.location(),
                        a_cyl,
                        r_prev: cyl.radius(),
                        prev_is_convex,
                    });
                    break 'side_loop;
                }
            }
        }
    }

    let Some(h) = hit else {
        return Ok(None);
    };

    // Compute end clips (e.g., adjacent oblique/leaning walls at p0 and p1).
    let (clip0, clip1) = if is_convex {
        let c0 = convex_blind_end_clip(
            current_solid, current_vol, all_prepared, spec_idx, p0, &ue_v.reversed(),
            n1, n2, w1, w2, d1, d2, f1_fp, f2_fp,
        );
        let c1 = convex_blind_end_clip(
            current_solid, current_vol, all_prepared, spec_idx, p1, &ue_v,
            n1, n2, w1, w2, d1, d2, f1_fp, f2_fp,
        );
        refuse_rolled_corner(all_prepared, spec_idx, p0, &c0)?;
        refuse_rolled_corner(all_prepared, spec_idx, p1, &c1)?;
        (c0, c1)
    } else {
        let c0 = concave_planar_end_clip(
            current_solid, current_vol, clf, all_prepared, spec_idx, p0, &ue_v.reversed(),
            n1, n2, w1, w2, d1, d2, Some(r), f1_fp, f2_fp,
        );
        let c1 = concave_planar_end_clip(
            current_solid, current_vol, clf, all_prepared, spec_idx, p1, &ue_v,
            n1, n2, w1, w2, d1, d2, Some(r), f1_fp, f2_fp,
        );
        (c0, c1)
    };

    let setback = d1.max(d2);
    let req_ext = |clip: &Option<ConcaveEndClip>, dir_out: &Vec3| -> f64 {
        match clip {
            None => 0.0,
            Some(ConcaveEndClip::Plane { n_out: nc, .. }) => {
                let denom = dir_out.dot(nc);
                if denom <= 0.05 {
                    return 0.0;
                }
                let s1 = -d1 * w1.dot(nc) / denom;
                let s2 = -d2 * w2.dot(nc) / denom;
                let s12 = -(d1 * w1.dot(nc) + d2 * w2.dot(nc)) / denom;
                s1.max(s2).max(s12).max(0.0) + setback.max(1.0) * 1.25
            }
            Some(ConcaveEndClip::Curved { s_max, .. }) => s_max.max(0.0) + setback.max(1.0) * 1.25,
            Some(ConcaveEndClip::BlindExtend { ext }) => *ext,
        }
    };
    let mut ext0 = req_ext(&clip0, &ue_v.reversed());
    let mut ext1 = req_ext(&clip1, &ue_v);
    if is_convex {
        let b_in = b_out.reversed();
        if clip0.is_none() {
            ext0 = safe_convex_end_extension(clf, p0, &ue_v.reversed(), &b_in, setback, len);
        }
        if clip1.is_none() {
            ext1 = safe_convex_end_extension(clf, p1, &ue_v, &b_in, setback, len);
        }
    }

    // Closed-form exact 3D rolling-ball station at longitudinal parameter `u` along `(p0, u_e)`.
    let r_sum = h.r_prev + r;
    let dv = h.w_k.subtracted(&h.a_cyl.scaled(h.w_k.dot(&h.a_cyl)));
    let a_q = dv.dot(&dv);
    if a_q < 1e-8 {
        return Ok(None);
    }

    let solve_at = |u: f64| -> Option<(Pnt, Pnt, Pnt, Pnt)> {
        let e_pt = p0.translated(&ue_v.scaled(u));
        let wt = h.w_tan_0 + h.slope * u;
        if wt >= h.d_s {
            let p_keep = e_pt.translated(&h.w_k.scaled(h.d_k));
            let q_short = e_pt.translated(&h.w_s.scaled(h.d_s));
            let c_ball = p_keep.translated(&h.n_k.scaled(c_sign * r));
            return Some((e_pt, p_keep, q_short, c_ball));
        }
        // Solve `||proj_perp(P_base + s * w_k - c_cyl)||^2 = (r_prev + r)^2`.
        let p_base = e_pt.translated(&h.n_k.scaled(c_sign * r));
        let v_c = Vec3::from_points(&h.c_cyl, &p_base);
        let d0 = v_c.subtracted(&h.a_cyl.scaled(v_c.dot(&h.a_cyl)));
        let b_q = d0.dot(&dv);
        let c_q = d0.dot(&d0) - r_sum * r_sum;
        let disc = b_q * b_q - a_q * c_q;
        if disc <= 1e-10 {
            return None;
        }
        let sq = disc.sqrt();
        // Pick the root continuous with `s = d_k` at `wt = d_s` (closest to `p_tan`).
        let p_tan = e_pt.translated(&h.w_s.scaled(wt));
        let mut best: Option<(f64, Pnt, Pnt, Pnt)> = None;
        for s_cand in [(-b_q + sq) / a_q, (-b_q - sq) / a_q] {
            if s_cand <= -0.5 * r {
                continue;
            }
            let c_ball = p_base.translated(&h.w_k.scaled(s_cand));
            let v_cc = Vec3::from_points(&h.c_cyl, &c_ball);
            let radial = v_cc.subtracted(&h.a_cyl.scaled(v_cc.dot(&h.a_cyl)));
            let rad_len = radial.magnitude();
            if (rad_len - r_sum).abs() > 1e-5 {
                continue;
            }
            let foot = h.c_cyl.translated(&h.a_cyl.scaled(v_cc.dot(&h.a_cyl)));
            let q_cyl = foot.translated(&radial.scaled(h.r_prev / rad_len));
            let p_keep = e_pt.translated(&h.w_k.scaled(s_cand));
            let d_tan = q_cyl.distance(&p_tan);
            if best.as_ref().is_none_or(|b| d_tan < b.0) {
                best = Some((d_tan, p_keep, q_cyl, c_ball));
            }
        }
        let (_, p_keep, q_cyl, c_ball) = best?;
        Some((e_pt, p_keep, q_cyl, c_ball))
    };

    // Verify all interior stations solve cleanly and march extensions past end clip planes
    // so `(p_keep, q_short, e_pt)` at `u_lo`/`u_hi` clear `clip0`/`clip1` completely!
    for frac in [0.05, 0.25, 0.5, 0.75, 0.95] {
        if solve_at(frac * len).is_none() {
            return Ok(None);
        }
    }
    let march_past_clip = |clip: &Option<ConcaveEndClip>, base_u: f64, sign: f64, init_ext: f64| -> f64 {
        let mut ext = init_ext;
        if let Some(ConcaveEndClip::Plane { pt, n_out: nc }) = clip {
            let clear = 0.25 * r.max(0.1);
            let max_ext = init_ext + 4.0 * setback.max(1.0);
            let step = (0.25 * r).clamp(0.05, 0.25);
            let is_past = |u_val: f64| -> bool {
                let Some((e_pt, p_keep, q_short, _)) = solve_at(u_val) else {
                    return false;
                };
                Vec3::from_points(pt, &e_pt).dot(nc) > clear
                    && Vec3::from_points(pt, &p_keep).dot(nc) > clear
                    && Vec3::from_points(pt, &q_short).dot(nc) > clear
            };
            while ext < max_ext && !is_past(base_u + sign * ext) {
                let next_ext = (ext + step).min(max_ext);
                if solve_at(base_u + sign * next_ext).is_none() {
                    break;
                }
                ext = next_ext;
            }
        }
        while ext > 1e-3 && solve_at(base_u + sign * ext).is_none() {
            ext *= 0.5;
        }
        ext
    };
    ext0 = march_past_clip(&clip0, 0.0, -1.0, ext0);
    ext1 = march_past_clip(&clip1, len, 1.0, ext1);
    let u_lo = -ext0;
    let u_hi = len + ext1;

    // Choose safe backing margin `m` verified at interior stations on `[0, len]`.
    let want = if is_convex { State::Out } else { State::In };
    let mut m = (r.min(h.r_prev) * 0.25).clamp(1e-2, 0.35) * sin_h;
    for _ in 0..10 {
        let mut ok = true;
        for frac in [0.15, 0.5, 0.85] {
            let Some((e_pt, p_keep, q_short, _)) = solve_at(frac * len) else {
                ok = false;
                break;
            };
            let b_k = p_keep.translated(&h.n_k.scaled(s_m * m));
            let b_e = e_pt.translated(&b_out.scaled(s_m * m / sin_h));
            let mid_eq = Pnt::new(
                0.5 * (b_e.x() + q_short.x()),
                0.5 * (b_e.y() + q_short.y()),
                0.5 * (b_e.z() + q_short.z()),
            );
            if classify_pnt(clf, &b_k) != want
                || classify_pnt(clf, &b_e) != want
                || classify_pnt(clf, &mid_eq) != want
            {
                ok = false;
                break;
            }
        }
        if ok {
            break;
        }
        m *= 0.5;
        if m < 1e-3 {
            break;
        }
    }
    let m = m.max(1e-3);

    let make_station = |u: f64| -> Option<RimRideStation> {
        let (e_pt, p_keep, q_short, center) = solve_at(u)?;
        let b_keep = p_keep.translated(&h.n_k.scaled(s_m * m));
        let b_e_raw = e_pt.translated(&b_out.scaled(s_m * m / sin_h));
        // Project `b_e` along `u_e` into the exact arc plane `(center, p_keep, q_short)` so every
        // cross-section (and both end caps!) is strictly planar to machine precision!
        let v_pk = Vec3::from_points(&center, &p_keep);
        let v_qs = Vec3::from_points(&center, &q_short);
        let b_e = if let Ok(n_arc) = v_pk.crossed(&v_qs).normalized() {
            let denom = ue_v.dot(&n_arc);
            if denom.abs() > 0.1 {
                let du = Vec3::from_points(&b_e_raw, &center).dot(&n_arc) / denom;
                b_e_raw.translated(&ue_v.scaled(du))
            } else {
                b_e_raw
            }
        } else {
            b_e_raw
        };
        Some(RimRideStation { p_keep, q_short, center, b_keep, b_e, radius: r })
    };

    // Split at exact tangent-edge crossing `u_cross` if it lies inside `(u_lo, u_hi)`.
    let mut splits = vec![u_lo];
    if h.slope.abs() > 1e-9 {
        let u_cross = (h.d_s - h.w_tan_0) / h.slope;
        if u_cross > u_lo + 1e-3 && u_cross < u_hi - 1e-3 {
            splits.push(u_cross);
        }
    }
    splits.push(u_hi);

    let mut pieces: Vec<Vec<RimRideStation>> = Vec::with_capacity(splits.len() - 1);
    for w in splits.windows(2) {
        let (ua, ub) = (w[0], w[1]);
        let u_mid = 0.5 * (ua + ub);
        let is_plain = h.w_tan_0 + h.slope * u_mid >= h.d_s;
        let n_st = if is_plain { 16usize } else { 48usize };
        let mut piece = Vec::with_capacity(n_st + 1);
        for k in 0..=n_st {
            let u = ua + (ub - ua) * (k as f64 / n_st as f64);
            let Some(st) = make_station(u) else {
                return Ok(None);
            };
            piece.push(st);
        }
        pieces.push(piece);
    }

    let (mut tool, mut blend_faces) = build_curved_rim_riding_tool(&pieces, false)?;
    let span = (u_hi - u_lo) + setback * 4.0 + 10.0;
    for clip in [clip0, clip1].into_iter().flatten() {
        match clip {
            ConcaveEndClip::Plane { pt, n_out: nc } => {
                let (t_cl, bf_cl) = clip_tool_by_halfspace(tool, blend_faces, &pt, &nc, span)?;
                tool = t_cl;
                blend_faces = bf_cl;
            }
            ConcaveEndClip::Curved { surf, dir_out, s_max, s_min, uv_box } => {
                let (t_cl, bf_cl) = clip_tool_by_curved_end_surface(
                    tool, blend_faces, &surf, &dir_out, s_max, s_min, uv_box, span,
                )?;
                tool = t_cl;
                blend_faces = bf_cl;
            }
            ConcaveEndClip::BlindExtend { .. } => {}
        }
    }
    if shape_volume(&tool) < 0.0 {
        tool = tool.reversed();
    }
    if shape_volume(&tool) <= 1e-12 {
        return Ok(None);
    }
    let _ = h.prev_is_convex;
    Ok(Some((tool, blend_faces, is_convex)))
}

/// Evaluate the outward unit normal of face `f_sh` in `solid` (with signed volume `current_vol`)
/// at 3D point `p` (lying on `f_sh`).
fn face_outward_normal_at_pnt(
    solid: &Shape,
    current_vol: f64,
    f_sh: &Shape,
    p: &Pnt,
) -> Option<Vec3> {
    let s_vol = if current_vol >= 0.0 { 1.0 } else { -1.0 };
    let mut f_ori = f_sh.orientation();
    let mut ex_f = occt_topo::Explorer::find(solid, ShapeEnum::Face);
    while ex_f.more() {
        if ex_f.current().is_same(f_sh) {
            f_ori = ex_f.current().orientation();
            break;
        }
        ex_f.next();
    }
    let f = to_face(f_sh).ok()?;
    let (Some(surf_raw), loc) = brep_tool::surface(&f) else {
        return None;
    };
    let surf = if loc.is_identity() {
        surf_raw
    } else {
        Arc::new(surf_raw.transformed(loc.transformation()).ok()?)
    };
    let (u, v) = project_pnt_on_surface(surf.as_ref(), Some(&f), None, None, p)?;
    let d1 = surf.d1(u, v).ok()?;
    let ng = d1.d1u.crossed(&d1.d1v).normalized().ok()?;
    let s_face = s_vol * if f_ori == Orientation::Reversed { -1.0 } else { 1.0 };
    Some(ng.scaled(s_face))
}

/// Detect a uniform sharp rim edge on planar face `f_s_fp` parallel to `(p0, u_e, len)` at
/// distance `0 < w_rim <= d_s + 1e-4` along `w_s`:
/// - For concave fillets (`!is_convex`): requires an outer drop-off (`n_nbr · w_s > 1e-4`).
/// - For convex fillets (`is_convex`): requires an inner rising wall (`n_nbr · w_s < -1e-4`).
/// Smooth/tangent edges (`|n_s · n_nbr| >= 1 - 1e-3`) are rejected.
#[allow(clippy::too_many_arguments)]
fn detect_planar_sharp_rim(
    solid: &Shape,
    current_vol: f64,
    ef_map: &IndexedDataMapOfShape<Vec<Shape>>,
    all_prepared: &[PreparedSpec],
    spec_idx: usize,
    p0: &Pnt,
    u_e: &Dir,
    len: f64,
    f_s_fp: &FaceFingerprint,
    n_s: &Vec3,
    w_s: &Vec3,
    d_s: f64,
    is_convex: bool,
) -> Option<(f64, Vec3)> {
    let ue_v = Vec3::from_dir(u_e);
    let mut best: Option<(f64, Vec3)> = None;

    let mut ex_f = occt_topo::Explorer::find(solid, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(f) = to_face(&f_sh) else { continue };
        if !FaceFingerprint::from_face(&f).matches(f_s_fp) {
            continue;
        }
        let mut ex_e = occt_topo::Explorer::find(&f_sh, ShapeEnum::Edge);
        while ex_e.more() {
            let e_sh = ex_e.current().clone();
            ex_e.next();
            let Ok(e) = to_edge(&e_sh) else { continue };
            let (Some(c_raw), loc, u0_e, u1_e) = brep_tool::curve(&e) else {
                continue;
            };
            let c = if loc.is_identity() {
                c_raw
            } else {
                match c_raw.transformed(loc.transformation()) {
                    Ok(ct) => Arc::new(ct),
                    Err(_) => continue,
                }
            };
            let Curve::Line(line) = c.as_ref() else { continue };
            let lin_pos = line.position();
            if lin_pos.direction().dot(u_e).abs() < 1.0 - 1e-4 {
                continue;
            }
            let v_rel = Vec3::from_points(p0, lin_pos.location());
            if v_rel.dot(n_s).abs() > 1e-3 {
                continue;
            }
            let w_cand = v_rel.dot(w_s);
            let w_max = if is_convex { d_s - 1e-4 } else { d_s + 1e-4 };
            if w_cand <= 1e-4 || w_cand > w_max {
                continue;
            }
            let (Ok(pa), Ok(pb)) = (
                occt_geom::GeomCurve::d0(c.as_ref(), u0_e),
                occt_geom::GeomCurve::d0(c.as_ref(), u1_e),
            ) else {
                continue;
            };
            // Never treat another selected fillet/chamfer edge as a fixed sharp rim!
            let is_selected_edge = all_prepared.iter().enumerate().any(|(j, sp)| {
                if j == spec_idx {
                    return false;
                }
                let p_mid_e = Pnt::new(
                    0.5 * (pa.x() + pb.x()),
                    0.5 * (pa.y() + pb.y()),
                    0.5 * (pa.z() + pb.z()),
                );
                match &sp.geom {
                    PreparedGeom::PlanarPlanar { p0: sp0, p1: sp1, u_e: su, .. } => {
                        if su.dot(u_e).abs() < 1.0 - 1e-3 {
                            return false;
                        }
                        let smid = Pnt::new(
                            0.5 * (sp0.x() + sp1.x()),
                            0.5 * (sp0.y() + sp1.y()),
                            0.5 * (sp0.z() + sp1.z()),
                        );
                        let v_d = Vec3::from_points(&smid, &p_mid_e);
                        let su_v = Vec3::from_dir(su);
                        let perp = v_d.subtracted(&su_v.scaled(v_d.dot(&su_v))).magnitude();
                        perp < 1e-3
                    }
                    _ => false,
                }
            });
            if is_selected_edge {
                continue;
            }
            let ta = Vec3::from_points(p0, &pa).dot(&ue_v);
            let tb = Vec3::from_points(p0, &pb).dot(&ue_v);
            let (t_lo, t_hi) = if ta <= tb { (ta, tb) } else { (tb, ta) };
            let t_mid = 0.5 * len;
            if t_lo > t_mid + 1e-3 || t_hi < t_mid - 1e-3 || (t_hi - t_lo) < 0.25 * len {
                continue;
            }
            let Some(adj_faces) = ef_map.seek(&e_sh) else { continue };
            let p_mid = p0.translated(&ue_v.scaled(t_mid)).translated(&w_s.scaled(w_cand));
            let mut found_nbr: Option<Vec3> = None;
            for f_nbr in adj_faces {
                if f_nbr.is_same(&f_sh) {
                    continue;
                }
                let Some(n_nbr) = face_outward_normal_at_pnt(solid, current_vol, f_nbr, &p_mid)
                else {
                    continue;
                };
                if n_s.dot(&n_nbr).abs() >= 1.0 - 1e-3 {
                    continue;
                }
                let d_w = n_nbr.dot(w_s);
                if (!is_convex && d_w > 1e-4) || (is_convex && d_w < -1e-4) {
                    found_nbr = Some(n_nbr);
                    break;
                }
            }
            if let Some(n_nbr) = found_nbr {
                if best.map_or(true, |(b, _)| w_cand < b) {
                    let wall_dir = n_s
                        .subtracted(&n_nbr.scaled(n_s.dot(&n_nbr)))
                        .normalized()
                        .unwrap_or(*n_s);
                    best = Some((w_cand, wall_dir));
                }
            }
        }
    }
    best.map(|(w, wd)| (w.min(d_s), wd))
}

/// Detect a coaxial sharp circular rim edge on axisymmetric face `f_s_fp` at meridian distance
/// `0 < w_rim <= d_s + 1e-4` along `w_s_rz`:
/// - For concave fillets (`!is_convex`): requires an outer drop-off (`n_nbr · w_s > 1e-4`).
/// - For convex fillets (`is_convex`): requires an inner rising wall (`n_nbr · w_s < -1e-4`).
#[allow(clippy::too_many_arguments)]
fn detect_axisym_sharp_rim(
    solid: &Shape,
    current_vol: f64,
    ef_map: &IndexedDataMapOfShape<Vec<Shape>>,
    center: &Pnt,
    z_dir: &Dir,
    r_hat_mid: &Vec3,
    radius: f64,
    f_s_fp: &FaceFingerprint,
    n_s_rz: (f64, f64),
    w_s_rz: (f64, f64),
    d_s: f64,
    is_convex: bool,
) -> Option<f64> {
    let z_v = Vec3::from_dir(z_dir);
    let n_s_3d = r_hat_mid.scaled(n_s_rz.0).added(&z_v.scaled(n_s_rz.1));
    let w_s_3d = r_hat_mid.scaled(w_s_rz.0).added(&z_v.scaled(w_s_rz.1));
    let mut best: Option<f64> = None;

    let mut ex_f = occt_topo::Explorer::find(solid, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(f) = to_face(&f_sh) else { continue };
        if !FaceFingerprint::from_face(&f).matches(f_s_fp) {
            continue;
        }
        let mut ex_e = occt_topo::Explorer::find(&f_sh, ShapeEnum::Edge);
        while ex_e.more() {
            let e_sh = ex_e.current().clone();
            ex_e.next();
            let Ok(e) = to_edge(&e_sh) else { continue };
            let (Some(c_raw), loc, _, _) = brep_tool::curve(&e) else {
                continue;
            };
            let c = if loc.is_identity() {
                c_raw
            } else {
                match c_raw.transformed(loc.transformation()) {
                    Ok(ct) => Arc::new(ct),
                    Err(_) => continue,
                }
            };
            let Curve::Circle(circ) = c.as_ref() else { continue };
            if circ.position().direction().dot(z_dir).abs() < 1.0 - 1e-4 {
                continue;
            }
            let v_cc = Vec3::from_points(center, circ.position().location());
            let z_e = v_cc.dot(&z_v);
            let radial_off = v_cc.subtracted(&z_v.scaled(z_e)).magnitude();
            if radial_off > 1e-3 {
                continue;
            }
            let r_e = circ.radius();
            let dv = (r_e - radius, z_e);
            if dot2(dv, n_s_rz).abs() > 1e-3 {
                continue;
            }
            let w_cand = dot2(dv, w_s_rz);
            if w_cand <= 1e-4 || w_cand > d_s + 1e-4 {
                continue;
            }
            let Some(adj_faces) = ef_map.seek(&e_sh) else { continue };
            let p_mid = center
                .translated(&r_hat_mid.scaled(r_e))
                .translated(&z_v.scaled(z_e));
            let mut valid_rim = false;
            for f_nbr in adj_faces {
                if f_nbr.is_same(&f_sh) {
                    continue;
                }
                let Some(n_nbr) = face_outward_normal_at_pnt(solid, current_vol, f_nbr, &p_mid)
                else {
                    continue;
                };
                if n_s_3d.dot(&n_nbr).abs() >= 1.0 - 1e-3 {
                    continue;
                }
                let d_w = n_nbr.dot(&w_s_3d);
                if (!is_convex && d_w > 1e-4) || (is_convex && d_w < -1e-4) {
                    valid_rim = true;
                    break;
                }
            }
            if valid_rim && best.map_or(true, |b| w_cand < b) {
                best = Some(w_cand);
            }
        }
    }
    best.map(|w| w.min(d_s))
}

/// Extract all dipped sharp-rim sub-curves on wall face `wall_face` where a sharp rim edge
/// (such as a hole mouth or protruding rod root) dips strictly into the fillet setback band
/// `0 < height(q) < d_s` without touching any forbidden endpoint `forbid_end_pts`.
///
/// Each returned arc is sampled densely (`n_samples` points) from entry (`height == d_s`) to
/// exit (`height == d_s`) with exact `(point, unit_tangent)`.
#[allow(clippy::too_many_arguments)]
fn extract_dipped_sharp_rim_arcs<FN, FW, FH>(
    current_solid: &Shape,
    current_vol: f64,
    ef_map: &IndexedDataMapOfShape<Vec<Shape>>,
    wall_face: &Face,
    skip_edges: &[Edge],
    forbid_end_pts: &[Pnt],
    wall_normal_at: FN,
    wall_up_at: FW,
    height_at: FH,
    d_s: f64,
    is_convex: bool,
    n_samples: usize,
) -> Vec<Vec<(Pnt, Vec3)>>
where
    FN: Fn(&Pnt) -> Option<Vec3>,
    FW: Fn(&Pnt) -> Option<Vec3>,
    FH: Fn(&Pnt) -> f64,
{
    struct CandEdge {
        curve: Arc<Curve>,
        t0: f64,
        t1: f64,
        p0: Pnt,
        p1: Pnt,
        is_closed: bool,
    }

    let mut cands: Vec<CandEdge> = Vec::new();
    let mut seen_e = IndexedMapOfShape::new();
    let mut ex_e = occt_topo::Explorer::find(wall_face.as_shape(), ShapeEnum::Edge);
    while ex_e.more() {
        let e_sh = ex_e.current().clone();
        ex_e.next();
        if seen_e.find_index(&e_sh) != 0 {
            continue;
        }
        seen_e.add(&e_sh);
        let Ok(e) = to_edge(&e_sh) else { continue };
        if brep_tool::degenerated(&e) {
            continue;
        }
        if skip_edges.iter().any(|se| se.as_shape().is_same(e.as_shape())) {
            continue;
        }
        let Ok((Some(c_w), t0, t1)) = brep_tool::curve_transformed(&e) else {
            continue;
        };
        let (Ok(p0), Ok(p1)) = (c_w.d0(t0), c_w.d0(t1)) else {
            continue;
        };
        if forbid_end_pts
            .iter()
            .any(|fp| p0.distance(fp) < 1e-3 || p1.distance(fp) < 1e-3)
        {
            continue;
        }
        // Check if any point on this edge dips into `0 < h < d_s - 1e-4`.
        let n_chk = 48usize;
        let mut h_min = f64::INFINITY;
        let mut q_min = p0;
        let mut has_any_below_zero = false;
        for i in 0..=n_chk {
            let t = t0 + (t1 - t0) * (i as f64 / n_chk as f64);
            let Ok(q) = c_w.d0(t) else { continue };
            let h = height_at(&q);
            if h < 1e-4 {
                has_any_below_zero = true;
            }
            if h < h_min {
                h_min = h;
                q_min = q;
            }
        }
        if has_any_below_zero || h_min >= d_s - 1e-4 {
            continue;
        }
        // Verify sharp rim concavity sign against neighbor face across `e`.
        let eidx = ef_map.find_index(e.as_shape());
        if eidx == 0 {
            continue;
        }
        let mut valid_rim = false;
        if let (Some(n_s), Some(w_s)) = (wall_normal_at(&q_min), wall_up_at(&q_min)) {
            for adj_f in ef_map.find_from_index(eidx) {
                if adj_f.is_same(wall_face.as_shape()) {
                    continue;
                }
                let Some(n_nbr) =
                    face_outward_normal_at_pnt(current_solid, current_vol, adj_f, &q_min)
                else {
                    continue;
                };
                if n_s.dot(&n_nbr).abs() >= 1.0 - 1e-3 {
                    continue;
                }
                let d_w = n_nbr.dot(&w_s);
                if (!is_convex && d_w > 1e-4) || (is_convex && d_w < -1e-4) {
                    valid_rim = true;
                    break;
                }
            }
        }
        if valid_rim {
            let is_closed = p0.distance(&p1) < 1e-4;
            cands.push(CandEdge { curve: c_w, t0, t1, p0, p1, is_closed });
        }
    }

    if cands.is_empty() {
        return Vec::new();
    }

    // Group connected candidate edges into ordered chains `(curve, t0, t1, reversed)`.
    let mut used = vec![false; cands.len()];
    let mut chains: Vec<(Vec<(Arc<Curve>, f64, f64, bool)>, bool)> = Vec::new();
    for i in 0..cands.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        if cands[i].is_closed {
            chains.push((vec![(cands[i].curve.clone(), cands[i].t0, cands[i].t1, false)], true));
            continue;
        }
        let mut segs = vec![(cands[i].curve.clone(), cands[i].t0, cands[i].t1, false)];
        let mut head = cands[i].p0;
        let mut tail = cands[i].p1;
        // Extend forward
        loop {
            let mut found = None;
            for j in 0..cands.len() {
                if used[j] || cands[j].is_closed {
                    continue;
                }
                if tail.distance(&cands[j].p0) < 1e-3 {
                    found = Some((j, false, cands[j].p1));
                    break;
                } else if tail.distance(&cands[j].p1) < 1e-3 {
                    found = Some((j, true, cands[j].p0));
                    break;
                }
            }
            if let Some((j, rev, new_tail)) = found {
                used[j] = true;
                segs.push((cands[j].curve.clone(), cands[j].t0, cands[j].t1, rev));
                tail = new_tail;
            } else {
                break;
            }
        }
        // Extend backward
        loop {
            let mut found = None;
            for j in 0..cands.len() {
                if used[j] || cands[j].is_closed {
                    continue;
                }
                if head.distance(&cands[j].p1) < 1e-3 {
                    found = Some((j, false, cands[j].p0));
                    break;
                } else if head.distance(&cands[j].p0) < 1e-3 {
                    found = Some((j, true, cands[j].p1));
                    break;
                }
            }
            if let Some((j, rev, new_head)) = found {
                used[j] = true;
                segs.insert(0, (cands[j].curve.clone(), cands[j].t0, cands[j].t1, rev));
                head = new_head;
            } else {
                break;
            }
        }
        let closed = head.distance(&tail) < 1e-3;
        chains.push((segs, closed));
    }

    let mut out_arcs: Vec<Vec<(Pnt, Vec3)>> = Vec::new();
    for (segs, is_closed) in chains {
        let m = segs.len();
        let eval_u = |u_raw: f64| -> Option<(Pnt, Vec3)> {
            let m_f = m as f64;
            let u = if is_closed {
                u_raw.rem_euclid(m_f)
            } else {
                u_raw.clamp(0.0, m_f)
            };
            let idx = (u.floor() as usize).min(m - 1);
            let frac = (u - idx as f64).clamp(0.0, 1.0);
            let (ref c, t0, t1, rev) = segs[idx];
            let t = if rev {
                t1 + (t0 - t1) * frac
            } else {
                t0 + (t1 - t0) * frac
            };
            let d1 = c.d1(t).ok()?;
            let mut tan = d1.d1.normalized().ok()?;
            if rev {
                tan = tan.reversed();
            }
            Some((d1.p, tan))
        };

        let n_scan = 128 * m;
        // For closed loops, start scan at global height maximum so dipped arcs never wrap!
        let mut u_base = 0.0;
        if is_closed {
            let mut best_h = f64::NEG_INFINITY;
            for k in 0..n_scan {
                let u = (m as f64) * (k as f64 / n_scan as f64);
                if let Some((q, _)) = eval_u(u) {
                    let h = height_at(&q);
                    if h > best_h {
                        best_h = h;
                        u_base = u;
                    }
                }
            }
            if best_h <= d_s {
                // Entire closed rim lies below d_s — skip (not a partial dip).
                continue;
            }
        }

        let eval_shifted = |s: f64| -> Option<(Pnt, Vec3)> { eval_u(u_base + s) };
        let mut hs = Vec::with_capacity(n_scan + 1);
        for k in 0..=n_scan {
            let s = (m as f64) * (k as f64 / n_scan as f64);
            let h = eval_shifted(s).map(|(q, _)| height_at(&q)).unwrap_or(d_s + 1.0);
            hs.push((s, h));
        }

        let refine_crossing = |mut a: f64, mut b: f64| -> f64 {
            let fa = eval_shifted(a).map(|(q, _)| height_at(&q) - d_s).unwrap_or(0.0);
            for _ in 0..55 {
                let mid = 0.5 * (a + b);
                let fm = eval_shifted(mid).map(|(q, _)| height_at(&q) - d_s).unwrap_or(0.0);
                if fm.abs() < 1e-14 || (b - a).abs() < 1e-14 {
                    return mid;
                }
                if fa * fm <= 0.0 {
                    b = mid;
                } else {
                    a = mid;
                }
            }
            0.5 * (a + b)
        };

        let mut k = 0usize;
        while k < n_scan {
            if hs[k].1 >= d_s && hs[k + 1].1 < d_s {
                let s_enter = refine_crossing(hs[k].0, hs[k + 1].0);
                let mut k_end = k + 1;
                while k_end < n_scan && hs[k_end].1 < d_s {
                    k_end += 1;
                }
                if k_end <= n_scan && hs[k_end].1 >= d_s {
                    let s_exit = refine_crossing(hs[k_end - 1].0, hs[k_end].0);
                    if s_exit > s_enter + 1e-5 {
                        // Resample uniformly by 3D arc length so multi-edge arcs (e.g., split
                        // at a cylinder seam) are symmetric and evenly spaced.
                        let n_dense = (n_samples * 8).max(256);
                        let mut dense_s = Vec::with_capacity(n_dense + 1);
                        let mut dense_l = Vec::with_capacity(n_dense + 1);
                        let mut dense_ok = true;
                        let mut prev_q = Pnt::new(0.0, 0.0, 0.0);
                        let mut acc_l = 0.0;
                        for j in 0..=n_dense {
                            let s = s_enter + (s_exit - s_enter) * (j as f64 / n_dense as f64);
                            if let Some((q, _)) = eval_shifted(s) {
                                if j > 0 {
                                    acc_l += prev_q.distance(&q);
                                }
                                prev_q = q;
                                dense_s.push(s);
                                dense_l.push(acc_l);
                            } else {
                                dense_ok = false;
                                break;
                            }
                        }
                        if dense_ok && acc_l > 1e-6 {
                            let mut pts = Vec::with_capacity(n_samples + 1);
                            let mut ok = true;
                            let mut cur = 0usize;
                            for j in 0..=n_samples {
                                let target_l = acc_l * (j as f64 / n_samples as f64);
                                while cur + 1 < n_dense && dense_l[cur + 1] < target_l {
                                    cur += 1;
                                }
                                let seg_l = (dense_l[cur + 1] - dense_l[cur]).max(1e-15);
                                let f = ((target_l - dense_l[cur]) / seg_l).clamp(0.0, 1.0);
                                let s = if j == 0 {
                                    s_enter
                                } else if j == n_samples {
                                    s_exit
                                } else {
                                    dense_s[cur] + (dense_s[cur + 1] - dense_s[cur]) * f
                                };
                                if let Some(qt) = eval_shifted(s) {
                                    pts.push(qt);
                                } else {
                                    ok = false;
                                    break;
                                }
                            }
                            if ok && pts.len() >= 5 {
                                out_arcs.push(pts);
                            }
                        }
                    }
                }
                k = k_end;
            } else {
                k += 1;
            }
        }
    }
    out_arcs
}

/// Try to build a 3D curved sharp rim-riding (`SurfRst`) tool solid for a straight `PlanarPlanar`
/// constant-radius fillet when one planar face (`F_short`) has a hole mouth or protruding rod root
/// dipping into the fillet setback band (e.g., `fillets/rides-a-hole-rim`, `fillets/rides-a-rod-root`).
#[allow(clippy::too_many_arguments)]
fn try_build_planar_curved_rim_riding_tool(
    current_solid: &Shape,
    current_vol: f64,
    clf: &mut SolidClassifier,
    p0: &Pnt,
    p1: &Pnt,
    u_e: &Dir,
    len: f64,
    n1: &Vec3,
    n2: &Vec3,
    w1: &Vec3,
    w2: &Vec3,
    d1: f64,
    d2: f64,
    r: f64,
    f1_fp: &FaceFingerprint,
    f2_fp: &FaceFingerprint,
    is_convex: bool,
) -> Result<Option<(Shape, Vec<Shape>, bool)>> {
    let ue_v = Vec3::from_dir(u_e);
    let mut ef_map: IndexedDataMapOfShape<Vec<Shape>> = IndexedDataMapOfShape::new();
    top_exp::map_shapes_and_ancestors(current_solid, ShapeEnum::Edge, ShapeEnum::Face, &mut ef_map);

    let find_face_and_spine = |fp: &FaceFingerprint| -> Option<(Face, Edge)> {
        let mut ex_f = occt_topo::Explorer::find(current_solid, ShapeEnum::Face);
        while ex_f.more() {
            if let Ok(f) = to_face(ex_f.current()) {
                if FaceFingerprint::from_face(&f).matches(fp) {
                    let mut ex_e = occt_topo::Explorer::find(f.as_shape(), ShapeEnum::Edge);
                    while ex_e.more() {
                        if let Ok(e) = to_edge(ex_e.current()) {
                            let (va, vb) = top_exp::vertices(&e, false);
                            let pa = brep_tool::pnt(&va);
                            let pb = brep_tool::pnt(&vb);
                            if (pa.distance(p0) < 1e-3 && pb.distance(p1) < 1e-3)
                                || (pa.distance(p1) < 1e-3 && pb.distance(p0) < 1e-3)
                            {
                                return Some((f, e));
                            }
                        }
                        ex_e.next();
                    }
                }
            }
            ex_f.next();
        }
        None
    };

    // Check which side (1 or 2) has dipped curved sharp rim arc(s).
    let mut found_side: Option<(usize, Vec<Vec<(Pnt, Vec3)>>)> = None;
    for (side, fp, n_s, w_s, d_s) in [
        (1usize, f1_fp, *n1, *w1, d1),
        (2usize, f2_fp, *n2, *w2, d2),
    ] {
        let Some((wall_f, spine_e)) = find_face_and_spine(fp) else { continue };
        let arcs = extract_dipped_sharp_rim_arcs(
            current_solid,
            current_vol,
            &ef_map,
            &wall_f,
            &[spine_e],
            &[*p0, *p1],
            |_| Some(n_s),
            |_| Some(w_s),
            |q| Vec3::from_points(p0, q).dot(&w_s),
            d_s,
            is_convex,
            64,
        );
        if !arcs.is_empty() {
            found_side = Some((side, arcs));
            break;
        }
    }

    let Some((short_side, raw_arcs)) = found_side else {
        return Ok(None);
    };
    let (n_k, n_s, w_k, w_s, d_k, d_s) = if short_side == 1 {
        (*n2, *n1, *w2, *w1, d2, d1)
    } else {
        (*n1, *n2, *w1, *w2, d1, d2)
    };
    let c_sign = if is_convex { -1.0 } else { 1.0 };
    let s_in = if is_convex { 1.0 } else { -1.0 };

    // Orient and sort dipped arcs along `s in [0, len]`.
    let mut arcs: Vec<(f64, f64, Vec<(Pnt, Vec3)>)> = Vec::new();
    for mut pts in raw_arcs {
        let s0 = Vec3::from_points(p0, &pts[0].0).dot(&ue_v);
        let s1 = Vec3::from_points(p0, &pts.last().unwrap().0).dot(&ue_v);
        if s0 > s1 {
            pts.reverse();
            for (_, t) in &mut pts {
                *t = t.reversed();
            }
        }
        let sa = Vec3::from_points(p0, &pts[0].0).dot(&ue_v);
        let sb = Vec3::from_points(p0, &pts.last().unwrap().0).dot(&ue_v);
        if sa > 1e-3 && sb < len - 1e-3 && sb > sa + 1e-4 {
            arcs.push((sa, sb, pts));
        }
    }
    if arcs.is_empty() {
        return Ok(None);
    }
    arcs.sort_by(|a, b| a.0.total_cmp(&b.0));
    if arcs.windows(2).any(|w| w[0].1 >= w[1].0 - 1e-4) {
        return Ok(None);
    }

    // Choose safe backing embed/outward margin `m`.
    let want = if is_convex { State::Out } else { State::In };
    let mut m = (r * 0.15).clamp(0.05, 0.25);
    for _ in 0..8 {
        let mut ok = true;
        for frac in [0.1, 0.5, 0.9] {
            let e_pt = p0.translated(&ue_v.scaled(frac * len));
            let b_k = e_pt.translated(&w_k.scaled(d_k)).translated(&n_k.scaled(s_in * m));
            let b_e = e_pt
                .translated(&n_k.scaled(s_in * m))
                .translated(&n_s.scaled(s_in * m));
            if classify_pnt(clf, &b_k) != want || classify_pnt(clf, &b_e) != want {
                ok = false;
                break;
            }
        }
        if ok {
            break;
        }
        m *= 0.5;
        if m < 5e-3 {
            break;
        }
    }

    // End extensions (convex extends past open end walls for clean BOP Cut).
    let b_in = n1.added(n2).normalized()?.reversed();
    let (ext0, ext1) = if is_convex {
        (
            safe_convex_end_extension(clf, p0, &ue_v.reversed(), &b_in, d_k.max(d_s), len),
            safe_convex_end_extension(clf, p1, &ue_v, &b_in, d_k.max(d_s), len),
        )
    } else {
        (0.0, 0.0)
    };

    let make_plain_station = |s: f64| -> RimRideStation {
        let e_pt = p0.translated(&ue_v.scaled(s));
        let p_keep = e_pt.translated(&w_k.scaled(d_k));
        let q_short = e_pt.translated(&w_s.scaled(d_s));
        let center = p_keep.translated(&n_k.scaled(c_sign * r));
        let b_keep = p_keep.translated(&n_k.scaled(s_in * m));
        let b_e = e_pt
            .translated(&n_k.scaled(s_in * m))
            .translated(&n_s.scaled(s_in * m));
        RimRideStation { p_keep, q_short, center, b_keep, b_e, radius: r }
    };

    let mut pieces: Vec<Vec<RimRideStation>> = Vec::new();
    let mut cur_s = -ext0;
    for (sa, sb, pts) in &arcs {
        // Plain piece from `cur_s` to `sa`
        let n_pl = 6usize;
        let plain: Vec<RimRideStation> = (0..=n_pl)
            .map(|i| make_plain_station(cur_s + (sa - cur_s) * (i as f64 / n_pl as f64)))
            .collect();
        pieces.push(plain);

        // Rim-riding piece along `pts`
        let mut ride = Vec::with_capacity(pts.len());
        for (idx, &(q, t_hat)) in pts.iter().enumerate() {
            if idx == 0 {
                ride.push(make_plain_station(*sa));
                continue;
            }
            if idx + 1 == pts.len() {
                ride.push(make_plain_station(*sb));
                continue;
            }
            let Some((center, p_keep)) =
                solve_plane_curve_ball_station(p0, &n_k, &n_s, c_sign, r, &q, &t_hat)
            else {
                return Ok(None);
            };
            let s_mid = 0.5
                * (Vec3::from_points(p0, &p_keep).dot(&ue_v)
                    + Vec3::from_points(p0, &q).dot(&ue_v));
            let e_mid = p0.translated(&ue_v.scaled(s_mid));
            let b_keep = p_keep.translated(&n_k.scaled(s_in * m));
            let b_e = e_mid
                .translated(&n_k.scaled(s_in * m))
                .translated(&n_s.scaled(s_in * m));
            ride.push(RimRideStation { p_keep, q_short: q, center, b_keep, b_e, radius: r });
        }
        pieces.push(ride);
        cur_s = *sb;
    }
    // Trailing plain piece from `cur_s` to `len + ext1`
    let end_s = len + ext1;
    let n_pl = 6usize;
    let tail: Vec<RimRideStation> = (0..=n_pl)
        .map(|i| make_plain_station(cur_s + (end_s - cur_s) * (i as f64 / n_pl as f64)))
        .collect();
    pieces.push(tail);

    let (tool, bfs) = build_curved_rim_riding_tool(&pieces, false)?;
    Ok(Some((tool, bfs, is_convex)))
}

/// Try to build a closed 3D curved sharp rim-riding (`SurfRst`) tool solid for a full circular
/// `Plane`–`Cylinder` edge when the cylindrical wall has hole mouth(s) or protruding rod root(s)
/// dipping into the fillet setback band (e.g., `fillet-rides-a-hole-rim-in-a-turned-wall`,
/// `fillet-rides-a-rod-root-in-a-turned-wall`).
#[allow(clippy::too_many_arguments)]
fn try_build_axisym_curved_rim_riding_tool(
    current_solid: &Shape,
    current_vol: f64,
    clf: &mut SolidClassifier,
    center: &Pnt,
    z_dir: &Dir,
    x_dir: &Dir,
    y_dir: &Dir,
    radius: f64,
    n1_rz: (f64, f64),
    n2_rz: (f64, f64),
    w1: (f64, f64),
    w2: (f64, f64),
    d1: f64,
    d2: f64,
    r: f64,
    f2_fp: &FaceFingerprint,
    is_convex: bool,
) -> Result<Option<(Shape, Vec<Shape>, bool)>> {
    // Only handle vertical cylinder wall meeting horizontal plane floor (`n1` = Plane, `n2` = Cylinder).
    if n1_rz.0.abs() > 1e-3 || n2_rz.1.abs() > 1e-3 {
        return Ok(None);
    }
    let x_v = Vec3::from_dir(x_dir);
    let y_v = Vec3::from_dir(y_dir);
    let z_v = Vec3::from_dir(z_dir);
    let n_k = z_v.scaled(n1_rz.1.signum());
    let w_s = z_v.scaled(w2.1.signum());
    let n_r_sign = n2_rz.0.signum();
    let w_k_r = w1.0.signum();
    let c_sign = if is_convex { -1.0 } else { 1.0 };
    let s_in = if is_convex { 1.0 } else { -1.0 };

    let mut ef_map: IndexedDataMapOfShape<Vec<Shape>> = IndexedDataMapOfShape::new();
    top_exp::map_shapes_and_ancestors(current_solid, ShapeEnum::Edge, ShapeEnum::Face, &mut ef_map);

    let r_hat_of = |q: &Pnt| -> Option<Vec3> {
        let v = Vec3::from_points(center, q);
        let rad = v.subtracted(&z_v.scaled(v.dot(&z_v)));
        rad.normalized().ok()
    };
    let phi_of = |q: &Pnt| -> f64 {
        let v = Vec3::from_points(center, q);
        v.dot(&y_v).atan2(v.dot(&x_v)).rem_euclid(2.0 * PI)
    };

    // Collect dipped sharp rim arcs across all cylinder faces matching `f2_fp`.
    let mut raw_arcs: Vec<Vec<(Pnt, Vec3)>> = Vec::new();
    let mut ex_f = occt_topo::Explorer::find(current_solid, ShapeEnum::Face);
    while ex_f.more() {
        if let Ok(f) = to_face(ex_f.current()) {
            if FaceFingerprint::from_face(&f).matches(f2_fp) {
                // Collect circular spine edges on `z = 0` to skip.
                let mut skip = Vec::new();
                let mut ex_e = occt_topo::Explorer::find(f.as_shape(), ShapeEnum::Edge);
                while ex_e.more() {
                    if let Ok(e) = to_edge(ex_e.current()) {
                        if let Ok((Some(c), a, b)) = brep_tool::curve_transformed(&e) {
                            if let Ok(pm) = c.d0(0.5 * (a + b)) {
                                if Vec3::from_points(center, &pm).dot(&z_v).abs() < 1e-3 {
                                    skip.push(e);
                                }
                            }
                        }
                    }
                    ex_e.next();
                }
                let arcs = extract_dipped_sharp_rim_arcs(
                    current_solid,
                    current_vol,
                    &ef_map,
                    &f,
                    &skip,
                    &[],
                    |q| r_hat_of(q).map(|rh| rh.scaled(n_r_sign)),
                    |_| Some(w_s),
                    |q| Vec3::from_points(center, q).dot(&w_s),
                    d2,
                    is_convex,
                    48,
                );
                raw_arcs.extend(arcs);
            }
        }
        ex_f.next();
    }
    if raw_arcs.is_empty() {
        return Ok(None);
    }

    // Orient each arc along increasing `phi` (mod 2π) and sort by entry angle `phi_enter`.
    let mut arcs: Vec<(f64, f64, Vec<(Pnt, Vec3)>)> = Vec::new();
    for mut pts in raw_arcs {
        let p_a = phi_of(&pts[0].0);
        let p_m = phi_of(&pts[pts.len() / 2].0);
        let mut d_am = p_m - p_a;
        while d_am > PI { d_am -= 2.0 * PI; }
        while d_am < -PI { d_am += 2.0 * PI; }
        if d_am < 0.0 {
            pts.reverse();
            for (_, t) in &mut pts {
                *t = t.reversed();
            }
        }
        let phi_a = phi_of(&pts[0].0);
        let mut phi_b = phi_of(&pts.last().unwrap().0);
        while phi_b <= phi_a {
            phi_b += 2.0 * PI;
        }
        if phi_b - phi_a > 1e-3 && phi_b - phi_a < 1.9 * PI {
            arcs.push((phi_a, phi_b, pts));
        }
    }
    if arcs.is_empty() {
        return Ok(None);
    }
    arcs.sort_by(|a, b| a.0.total_cmp(&b.0));

    // Check gaps between consecutive dipped arcs (including wrap-around).
    let n_arcs = arcs.len();
    for i in 0..n_arcs {
        let end_i = arcs[i].1;
        let mut start_next = arcs[(i + 1) % n_arcs].0;
        if i + 1 == n_arcs {
            start_next += 2.0 * PI;
        }
        if start_next <= end_i + 1e-3 {
            return Ok(None);
        }
    }

    // Choose safe margin `m`.
    let want = if is_convex { State::Out } else { State::In };
    let mut m = (r * 0.15).clamp(0.05, 0.25);
    let mid_gap_phi = {
        let end_0 = arcs[0].1;
        let mut start_1 = arcs[1 % n_arcs].0;
        if n_arcs == 1 {
            start_1 += 2.0 * PI;
        }
        0.5 * (end_0 + start_1)
    };
    let rh_chk = x_v.scaled(mid_gap_phi.cos()).added(&y_v.scaled(mid_gap_phi.sin()));
    let n_w_chk = rh_chk.scaled(n_r_sign);
    let e_chk = center.translated(&rh_chk.scaled(radius));
    for _ in 0..8 {
        let b_k = e_chk
            .translated(&rh_chk.scaled(w_k_r * d1))
            .translated(&n_k.scaled(s_in * m));
        let b_e = e_chk
            .translated(&n_k.scaled(s_in * m))
            .translated(&n_w_chk.scaled(s_in * m));
        if classify_pnt(clf, &b_k) == want && classify_pnt(clf, &b_e) == want {
            break;
        }
        m *= 0.5;
        if m < 5e-3 {
            break;
        }
    }

    let make_plain_station = |phi: f64| -> RimRideStation {
        let rh = x_v.scaled(phi.cos()).added(&y_v.scaled(phi.sin()));
        let n_w = rh.scaled(n_r_sign);
        let e_pt = center.translated(&rh.scaled(radius));
        let p_keep = e_pt.translated(&rh.scaled(w_k_r * d1));
        let q_short = e_pt.translated(&w_s.scaled(d2));
        let c_ball = p_keep.translated(&n_k.scaled(c_sign * r));
        let b_keep = p_keep.translated(&n_k.scaled(s_in * m));
        let b_e = e_pt
            .translated(&n_k.scaled(s_in * m))
            .translated(&n_w.scaled(s_in * m));
        RimRideStation { p_keep, q_short, center: c_ball, b_keep, b_e, radius: r }
    };

    let mut rides: Vec<Vec<RimRideStation>> = Vec::with_capacity(n_arcs);
    let mut plain_spans: Vec<(f64, f64)> = Vec::with_capacity(n_arcs);
    for i in 0..n_arcs {
        let (phi_a, phi_b, ref pts) = arcs[i];
        // Rim-riding piece
        let mut ride = Vec::with_capacity(pts.len());
        for (idx, &(q, t_hat)) in pts.iter().enumerate() {
            if idx == 0 {
                ride.push(make_plain_station(phi_a));
                continue;
            }
            if idx + 1 == pts.len() {
                ride.push(make_plain_station(phi_b));
                continue;
            }
            let Some(rh) = r_hat_of(&q) else { return Ok(None) };
            let n_w = rh.scaled(n_r_sign);
            let Some((c_ball, p_keep)) =
                solve_plane_curve_ball_station(center, &n_k, &n_w, c_sign, r, &q, &t_hat)
            else {
                return Ok(None);
            };
            let phi_m = phi_of(&q);
            let rh_m = x_v.scaled(phi_m.cos()).added(&y_v.scaled(phi_m.sin()));
            let e_m = center.translated(&rh_m.scaled(radius));
            let b_keep = p_keep.translated(&n_k.scaled(s_in * m));
            let b_e = e_m
                .translated(&n_k.scaled(s_in * m))
                .translated(&rh_m.scaled(n_r_sign * s_in * m));
            ride.push(RimRideStation { p_keep, q_short: q, center: c_ball, b_keep, b_e, radius: r });
        }
        rides.push(ride);

        // Plain analytic toroidal span from `phi_b` to `start_next`, normalized to `[0, 2*PI)`.
        let mut start_next = arcs[(i + 1) % n_arcs].0;
        if i + 1 == n_arcs {
            start_next += 2.0 * PI;
        }
        let span = start_next - phi_b;
        let phi0 = phi_b.rem_euclid(2.0 * PI);
        let phi1 = phi0 + span;
        plain_spans.push((phi0, phi1));
    }

    let r_keep = radius + w_k_r * d1;
    let r_be = radius + n_r_sign * s_in * m;
    if r_keep <= 1e-4 || r_be <= 1e-4 {
        return Ok(None);
    }
    let n_k_z = n1_rz.1.signum();
    let w_s_z = w2.1.signum();
    let z_qs = w_s_z * d2;
    let z_m = n_k_z * s_in * m;
    let z_c = c_sign * n_k_z * r;
    let v_pk = (-c_sign * n_k_z).atan2(0.0);
    let v_qs_cand = v_pk + std::f64::consts::FRAC_PI_2;
    let v_qs = if (v_qs_cand.cos() - (-w_k_r)).abs() < 0.5 {
        v_qs_cand
    } else {
        v_pk - std::f64::consts::FRAC_PI_2
    };

    let (tool, bfs) = build_axisym_hybrid_rim_riding_tool(
        &rides,
        &plain_spans,
        center,
        z_dir,
        x_dir,
        y_dir,
        radius,
        r_keep,
        r_be,
        z_qs,
        z_m,
        z_c,
        r,
        v_pk,
        v_qs,
    )?;
    Ok(Some((tool, bfs, is_convex)))
}

/// Try to build a 3D curved sharp rim-riding (`SurfRst`) tool solid for an open `RollingBall`
/// edge where a planar floor `F_keep` meets a vertical extruded curved wall `F_short` that has
/// a hole mouth or protruding rod root dipping into the fillet setback band
/// (e.g., `fillet-rides-a-hole-rim-in-a-bowed-wall`, `fillet-rides-a-rod-root-in-a-bowed-wall`).
fn try_build_bowed_curved_rim_riding_tool(
    current_solid: &Shape,
    current_vol: f64,
    clf: Option<&mut SolidClassifier>,
    seg: &RollingBallSegment,
    is_convex: bool,
    r: f64,
) -> Result<Option<(Shape, Vec<Shape>)>> {
    let (Some(s1_arc), _) = brep_tool::surface(&seg.f1) else { return Ok(None) };
    let (Some(s2_arc), _) = brep_tool::surface(&seg.f2) else { return Ok(None) };
    let (_f_keep, s_keep, keep_out, f_wall, s_wall, wall_out) = match (s1_arc.as_ref(), s2_arc.as_ref()) {
        (Surface::Plane(_), Surface::Plane(_)) => return Ok(None),
        (Surface::Plane(_), _) => (&seg.f1, &s1_arc, seg.s1_out, &seg.f2, &s2_arc, seg.s2_out),
        (_, Surface::Plane(_)) => (&seg.f2, &s2_arc, seg.s2_out, &seg.f1, &s1_arc, seg.s1_out),
        _ => return Ok(None),
    };
    let Surface::Plane(pln) = s_keep.as_ref() else { return Ok(None) };
    let handed = if pln.position().direct() { 1.0 } else { -1.0 };
    let n_k = Vec3::from_dir(pln.position().direction()).scaled(handed * keep_out);
    let p_ref = *pln.location();

    let (Some(c_spine), _, u0, u1) = brep_tool::curve(&seg.edge) else {
        return Ok(None);
    };
    let (t_start, t_end) = if seg.reversed { (u1, u0) } else { (u0, u1) };
    let (Ok(p_s0), Ok(p_s1)) = (c_spine.d0(t_start), c_spine.d0(t_end)) else {
        return Ok(None);
    };

    // Verify wall is vertical (outward wall normal everywhere perpendicular to `n_k`).
    let wall_normal_at = |q: &Pnt| -> Option<Vec3> {
        let (u, v) = project_pnt_on_surface(s_wall.as_ref(), Some(f_wall), None, None, q)?;
        let d1 = s_wall.d1(u, v).ok()?;
        let n = d1.d1u.crossed(&d1.d1v).normalized().ok()?.scaled(wall_out);
        Some(n)
    };
    let Some(n_w_mid) = wall_normal_at(&c_spine.d0(0.5 * (t_start + t_end))?) else {
        return Ok(None);
    };
    if n_w_mid.dot(&n_k).abs() > 1e-3 {
        return Ok(None);
    }

    let c_sign = if is_convex { -1.0 } else { 1.0 };
    let s_in = if is_convex { 1.0 } else { -1.0 };
    // `w_s` points UP the wall away from the floor plane `F_keep`.
    let w_s = n_k.scaled(c_sign);

    let mut ef_map: IndexedDataMapOfShape<Vec<Shape>> = IndexedDataMapOfShape::new();
    top_exp::map_shapes_and_ancestors(current_solid, ShapeEnum::Edge, ShapeEnum::Face, &mut ef_map);

    let raw_arcs = extract_dipped_sharp_rim_arcs(
        current_solid,
        current_vol,
        &ef_map,
        f_wall,
        &[seg.edge.clone()],
        &[p_s0, p_s1],
        wall_normal_at,
        |_| Some(w_s),
        |q| Vec3::from_points(&p_ref, q).dot(&w_s),
        r,
        is_convex,
        64,
    );
    if raw_arcs.is_empty() {
        return Ok(None);
    }
    let Some(clf) = clf else {
        // Probe-only mode: indicate that a curved sharp rim was detected!
        return Ok(Some((Shape::default(), Vec::new())));
    };

    // Helper: project a 3D point onto the spine curve `c_spine` in `[0, 1]` fraction along `t_start -> t_end`.
    let project_spine_frac = |q: &Pnt| -> f64 {
        let q_proj = q.translated(&n_k.scaled(-Vec3::from_points(&p_ref, q).dot(&n_k)));
        let n_s = 128usize;
        let mut best_f = 0.0;
        let mut best_d2 = f64::INFINITY;
        for i in 0..=n_s {
            let f = i as f64 / n_s as f64;
            let t = t_start + (t_end - t_start) * f;
            if let Ok(p) = c_spine.d0(t) {
                let d2 = p.square_distance(&q_proj);
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_f = f;
                }
            }
        }
        // 1D Newton refinement
        let mut f = best_f;
        for _ in 0..15 {
            let t = t_start + (t_end - t_start) * f;
            let Ok(d1) = c_spine.d1(t) else { break };
            let dp = d1.d1.scaled(t_end - t_start);
            let denom = dp.square_magnitude();
            if denom < 1e-18 {
                break;
            }
            let df = Vec3::from_points(&d1.p, &q_proj).dot(&dp) / denom;
            f = (f + df).clamp(0.0, 1.0);
            if df.abs() < 1e-13 {
                break;
            }
        }
        f
    };

    let mut arcs: Vec<(f64, f64, Vec<(Pnt, Vec3)>)> = Vec::new();
    for mut pts in raw_arcs {
        let fa = project_spine_frac(&pts[0].0);
        let fb = project_spine_frac(&pts.last().unwrap().0);
        if fa > fb {
            pts.reverse();
            for (_, t) in &mut pts {
                *t = t.reversed();
            }
        }
        let sa = project_spine_frac(&pts[0].0);
        let sb = project_spine_frac(&pts.last().unwrap().0);
        if sa > 1e-3 && sb < 1.0 - 1e-3 && sb > sa + 1e-4 {
            arcs.push((sa, sb, pts));
        }
    }
    if arcs.is_empty() {
        return Ok(None);
    }
    arcs.sort_by(|a, b| a.0.total_cmp(&b.0));

    // Choose safe margin `m`.
    let want = if is_convex { State::Out } else { State::In };
    let mut m = (r * 0.15).clamp(0.05, 0.25);
    for _ in 0..8 {
        let mut ok = true;
        for frac in [0.05, 0.95] {
            let t = t_start + (t_end - t_start) * frac;
            let Ok(e_pt) = c_spine.d0(t) else { continue };
            let Some(n_w) = wall_normal_at(&e_pt) else { continue };
            let p_k = e_pt.translated(&n_w.scaled(c_sign * r));
            let b_k = p_k.translated(&n_k.scaled(s_in * m));
            let b_e = e_pt
                .translated(&n_k.scaled(s_in * m))
                .translated(&n_w.scaled(s_in * m));
            if classify_pnt(clf, &b_k) != want || classify_pnt(clf, &b_e) != want {
                ok = false;
                break;
            }
        }
        if ok {
            break;
        }
        m *= 0.5;
        if m < 5e-3 {
            break;
        }
    }

    // Compute end extensions along the tangent at `t_start` and `t_end` (both convex Cut and
    // concave blind-wall Fuse extend slightly into open air / solid tub end walls!).
    let mut compute_end_ext = |at_start: bool| -> f64 {
        let t_a = if at_start { t_start } else { t_end };
        let Ok(d1) = c_spine.d1(t_a) else { return 0.0 };
        let Ok(mut tan_out) = d1.d1.normalized() else { return 0.0 };
        if (at_start && t_end > t_start) || (!at_start && t_end < t_start) {
            tan_out = tan_out.reversed();
        }
        let Some(n_w) = wall_normal_at(&d1.p) else { return 0.0 };
        let mut ext = (r * 0.5).clamp(0.1, 0.8);
        for _ in 0..8 {
            let e_ext = d1.p.translated(&tan_out.scaled(ext));
            let p_k = e_ext.translated(&n_w.scaled(c_sign * r));
            let q_s = e_ext.translated(&w_s.scaled(r));
            let c_p = e_ext.translated(&n_w.scaled(c_sign * 0.3 * r)).translated(&w_s.scaled(0.3 * r));
            let ok = [e_ext, p_k, q_s, c_p]
                .iter()
                .all(|pt| classify_pnt(clf, pt) == want);
            if ok {
                return ext;
            }
            ext *= 0.5;
            if ext < 0.02 {
                break;
            }
        }
        0.0
    };
    let ext0 = compute_end_ext(true);
    let ext1 = compute_end_ext(false);

    let make_plain_at = |e_pt: Pnt, n_w: Vec3| -> RimRideStation {
        let p_keep = e_pt.translated(&n_w.scaled(c_sign * r));
        let q_short = e_pt.translated(&w_s.scaled(r));
        let center = p_keep.translated(&n_k.scaled(c_sign * r));
        let b_keep = p_keep.translated(&n_k.scaled(s_in * m));
        let b_e = e_pt
            .translated(&n_k.scaled(s_in * m))
            .translated(&n_w.scaled(s_in * m));
        RimRideStation { p_keep, q_short, center, b_keep, b_e, radius: r }
    };

    let make_plain_frac = |frac: f64| -> Result<RimRideStation> {
        let t = t_start + (t_end - t_start) * frac;
        let e_pt = c_spine.d0(t)?;
        let n_w = wall_normal_at(&e_pt)
            .ok_or(Error::Construction("failed to evaluate bowed wall normal"))?;
        Ok(make_plain_at(e_pt, n_w))
    };

    let mut pieces: Vec<Vec<RimRideStation>> = Vec::new();
    // Optional start extension piece
    if ext0 > 1e-3 {
        let d1 = c_spine.d1(t_start)?;
        let mut tan_out = d1.d1.normalized()?;
        if t_end > t_start {
            tan_out = tan_out.reversed();
        }
        let n_w0 = wall_normal_at(&d1.p)
            .ok_or(Error::Construction("failed to evaluate bowed wall normal at start"))?;
        let n_ext = 5usize;
        let ext_piece: Vec<RimRideStation> = (0..=n_ext)
            .map(|i| {
                let d = ext0 * (1.0 - i as f64 / n_ext as f64);
                make_plain_at(d1.p.translated(&tan_out.scaled(d)), n_w0)
            })
            .collect();
        pieces.push(ext_piece);
    }

    let mut cur_f = 0.0;
    for (fa, fb, pts) in &arcs {
        let n_pl = 16usize;
        let mut plain = Vec::with_capacity(n_pl + 1);
        for i in 0..=n_pl {
            plain.push(make_plain_frac(cur_f + (fa - cur_f) * (i as f64 / n_pl as f64))?);
        }
        pieces.push(plain);

        let mut ride = Vec::with_capacity(pts.len());
        for (idx, &(q, t_hat)) in pts.iter().enumerate() {
            if idx == 0 {
                ride.push(make_plain_frac(*fa)?);
                continue;
            }
            if idx + 1 == pts.len() {
                ride.push(make_plain_frac(*fb)?);
                continue;
            }
            let Some(n_w) = wall_normal_at(&q) else { return Ok(None) };
            let Some((c_ball, p_keep)) =
                solve_plane_curve_ball_station(&p_ref, &n_k, &n_w, c_sign, r, &q, &t_hat)
            else {
                return Ok(None);
            };
            let e_proj = q.translated(&n_k.scaled(-Vec3::from_points(&p_ref, &q).dot(&n_k)));
            let b_keep = p_keep.translated(&n_k.scaled(s_in * m));
            let b_e = e_proj
                .translated(&n_k.scaled(s_in * m))
                .translated(&n_w.scaled(s_in * m));
            ride.push(RimRideStation { p_keep, q_short: q, center: c_ball, b_keep, b_e, radius: r });
        }
        pieces.push(ride);
        cur_f = *fb;
    }

    let n_pl = 16usize;
    let mut tail = Vec::with_capacity(n_pl + 1);
    for i in 0..=n_pl {
        tail.push(make_plain_frac(cur_f + (1.0 - cur_f) * (i as f64 / n_pl as f64))?);
    }
    pieces.push(tail);

    if ext1 > 1e-3 {
        let d1 = c_spine.d1(t_end)?;
        let mut tan_out = d1.d1.normalized()?;
        if t_end < t_start {
            tan_out = tan_out.reversed();
        }
        let n_w1 = wall_normal_at(&d1.p)
            .ok_or(Error::Construction("failed to evaluate bowed wall normal at end"))?;
        let n_ext = 5usize;
        let ext_piece: Vec<RimRideStation> = (0..=n_ext)
            .map(|i| {
                let d = ext1 * (i as f64 / n_ext as f64);
                make_plain_at(d1.p.translated(&tan_out.scaled(d)), n_w1)
            })
            .collect();
        pieces.push(ext_piece);
    }

    let (tool, bfs) = build_curved_rim_riding_tool(&pieces, false)?;
    Ok(Some((tool, bfs)))
}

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
    } else if !is_convex || chord_ext <= 1e-12 {
        // Concave chamfer OR axis-touching convex chamfer (chord_ext == 0, e.g. cone-to-apex
        // on a rounded prism top loop where d == rho): use the exact 5-point profile
        // `[t1, p1, p_corner, p2, t2]` with bevel edge `t2 -> t1` so `t1` and `p1` stay on r = 0.
        let t1 = add2(corner_uv, scale2(w1, r_or_d1));
        let t2 = add2(corner_uv, scale2(w2, d2));
        let s_m = if is_convex { margin } else { -margin };
        let p1 = add2(t1, scale2(n1, s_m));
        let p_corner = add2(corner_uv, scale2(b_out, s_m / sin_h));
        let p2 = add2(t2, scale2(n2, s_m));

        let area = polygon_signed_area(&[t1, p1, p_corner, p2, t2]);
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
        let e_chamf = make_line_edge_on_plane(&bb, &verts[4], &verts[0], &face, pos)?;
        bb.add(&w, &e_chamf)?;
        w.set_closed(true);
        bb.add(&face, &w)?;
        occt_prim::builder::update_face(&face);
        Ok((face, e_chamf))
    } else {
        // Convex chamfer (cut from the solid): 3-point extended-chord triangle (q1, q_corner, q2).
        let t1 = add2(corner_uv, scale2(w1, r_or_d1));
        let t2 = add2(corner_uv, scale2(w2, d2));
        let chord_dir = normalize2(sub2(t1, t2))?;
        let q1 = add2(t1, scale2(chord_dir, chord_ext));
        let q2 = sub2(t2, scale2(chord_dir, chord_ext));
        let q_corner = add2(corner_uv, scale2(b_out, margin / sin_h));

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

/// Create a (rational) Bézier edge on planar `face` (frame `pos`) from `v_start` to `v_end`, whose
/// poles are given in the plane's `(x, y)` coordinates.
fn make_bezier_edge_on_plane(
    bb: &BRepBuilder,
    v_start: &Vertex,
    v_end: &Vertex,
    poles_uv: &[(f64, f64)],
    weights: Option<&[f64]>,
    face: &Face,
    pos: &Ax3,
) -> Result<Edge> {
    let origin = *pos.location();
    let x_vec = Vec3::from_dir(pos.x_direction());
    let y_vec = Vec3::from_dir(pos.y_direction());
    let poles3: Vec<Pnt> = poles_uv.iter().map(|&uv| from_2d(&origin, &x_vec, &y_vec, uv)).collect();
    let poles2: Vec<Pnt2d> = poles_uv.iter().map(|&(u, v)| Pnt2d::new(u, v)).collect();
    let (c3, c2) = match weights {
        Some(w) => (
            BezierCurve::new_rational(poles3, w.to_vec())?,
            BezierCurve2d::new_rational(poles2, w)?,
        ),
        None => (BezierCurve::new(poles3)?, BezierCurve2d::new(poles2)?),
    };
    let e = bb.make_edge(Some(Arc::new(Curve::Bezier(c3))), TOL);
    let vf = v_start.oriented(Orientation::Forward);
    let vr = v_end.oriented(Orientation::Reversed);
    bb.add(&e, &vf)?;
    bb.add(&e, &vr)?;
    bb.update_vertex_on_edge(&vf, 0.0, &e, TOL)?;
    bb.update_vertex_on_edge(&vr, 1.0, &e, TOL)?;
    bb.range(&e, 0.0, 1.0, false)?;
    bb.update_edge_pcurve_face(&e, Some(Arc::new(Curve2d::Bezier(c2))), face, TOL)?;
    bb.range(&e, 0.0, 1.0, false)?;
    Ok(e)
}

/// Build the planar tool profile for a blend with a non-circular section: the fillet's five-point
/// loop `[t1, p1, p_corner, p2, t2]` closed by the section curve, where `t1 = corner + d1·w1` and
/// `t2 = corner + d2·w2` are the contacts and `net` the section in contact coordinates (see
/// `blend_section`). Returns `(face, section_edge)`.
fn build_section_profile_face(
    pos: &Ax3,
    corner_uv: (f64, f64),
    n1_uv: (f64, f64),
    n2_uv: (f64, f64),
    is_convex: bool,
    d1: f64,
    d2: f64,
    margin: f64,
    net: &SectionNet,
) -> Result<(Face, Edge)> {
    let origin = *pos.location();
    let x_vec = Vec3::from_dir(pos.x_direction());
    let y_vec = Vec3::from_dir(pos.y_direction());

    let n1 = normalize2(n1_uv)?;
    let n2 = normalize2(n2_uv)?;
    let ndot = dot2(n1, n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
    let sin_h = (0.5 * (PI - ndot.acos())).sin();
    if sin_h < 1e-6 {
        return Err(Error::Construction("degenerate dihedral angle"));
    }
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
    let to_uv = |(a, b): (f64, f64)| add2(corner_uv, add2(scale2(w1, a * d1), scale2(w2, b * d2)));
    let t1 = to_uv((1.0, 0.0));
    let t2 = to_uv((0.0, 1.0));
    let s = if is_convex { 1.0 } else { -1.0 };
    let p1 = add2(t1, scale2(n1, s * margin));
    let p_c = add2(corner_uv, scale2(b_out, s * margin / sin_h));
    let p2 = add2(t2, scale2(n2, s * margin));

    // The section's middle point orients the loop like the fillet's arc midpoint does.
    let mid = {
        let k = net.poles.len() / 2;
        to_uv(net.poles[k])
    };
    let area = polygon_signed_area(&[t1, p1, p_c, p2, t2, mid]);
    let (poly_pts, forward) = if area >= 0.0 {
        ([t1, p1, p_c, p2, t2], false)
    } else {
        ([t2, p2, p_c, p1, t1], true)
    };

    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(*pos))));
    let bb = BRepBuilder;
    let face = bb.make_face(Some(surf), TOL);
    let verts: Vec<Vertex> = poly_pts
        .iter()
        .map(|&uv| bb.make_vertex(&from_2d(&origin, &x_vec, &y_vec, uv), TOL))
        .collect();
    let w = bb.make_wire();
    for i in 0..4 {
        let e = make_line_edge_on_plane(&bb, &verts[i], &verts[i + 1], &face, pos)?;
        bb.add(&w, &e)?;
    }
    // The closing edge runs verts[4] -> verts[0]: t2 -> t1 (the section reversed) or t1 -> t2.
    let net_run = if forward {
        net.clone()
    } else {
        SectionNet {
            poles: net.poles.iter().rev().copied().collect(),
            weights: net.weights.as_ref().map(|w| w.iter().rev().copied().collect()),
        }
    };
    let poles_uv: Vec<(f64, f64)> = net_run.poles.iter().map(|&ab| to_uv(ab)).collect();
    let e_sec = make_bezier_edge_on_plane(
        &bb,
        &verts[4],
        &verts[0],
        &poles_uv,
        net_run.weights.as_deref(),
        &face,
        pos,
    )?;
    bb.add(&w, &e_sec)?;
    w.set_closed(true);
    bb.add(&face, &w)?;
    occt_prim::builder::update_face(&face);
    Ok((face, e_sec))
}

/// The section of a section-blend op in the prepared spec's own face order (`d1` on face 1),
/// for faces meeting at interior angle `theta`.
fn section_net_for(op: &OpParams, f1_fp: &FaceFingerprint, f2_fp: &FaceFingerprint, theta: f64) -> Result<Option<SectionNet>> {
    let OpParams::Chamfer { section: Some(sec), ref_face_fp, .. } = op else {
        return Ok(None);
    };
    let net = sec.net(theta)?;
    let ref_is_f2 = ref_face_fp.as_ref().is_some_and(|rf| rf.matches(f2_fp) && !rf.matches(f1_fp));
    Ok(Some(if ref_is_f2 { net.swapped() } else { net }))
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

    let multi_edge = raw_specs.len() > 1;
    // The orientation sign of `input`'s volume, integrated once on first use for all the specs.
    let input_vol_sign: std::cell::OnceCell<f64> = std::cell::OnceCell::new();
    let mut seen_edges = IndexedMapOfShape::new();
    let mut prepared = Vec::with_capacity(raw_specs.len());

    for (edge, op) in raw_specs {
        if brep_tool::degenerated(&edge) {
            continue;
        }
        if seen_edges.find_index(edge.as_shape()) != 0 {
            continue;
        }
        seen_edges.add(edge.as_shape());
        let eidx = ef.find_index(edge.as_shape());
        if eidx == 0 {
            return Err(Error::NoSuchObject("edge not found in input solid"));
        }
        let adj = ef.find_from_index(eidx);
        if adj.len() != 2 || adj[0].is_same(&adj[1]) {
            return Err(Error::NotImplemented(
                "edge does not have two distinct adjacent faces",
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
                    if multi_edge {
                        continue;
                    }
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
                        swallowed_tiny_face: false,
                    },
                });
            }
            (CurveType::Line, SurfaceType::Plane, SurfaceType::Cylinder)
            | (CurveType::Line, SurfaceType::Cylinder, SurfaceType::Plane) => {
                let (fp, fc, bas_p, bas_c) = if t1 == SurfaceType::Plane {
                    (&f1, &f2, &bas1, &bas2)
                } else {
                    (&f2, &f1, &bas2, &bas1)
                };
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
                let ue_v = Vec3::from_dir(&u_e);
                let cyl = bas_c.cylinder()?;
                let cyl_ax = Vec3::from_dir(cyl.axis().direction());

                if cyl_ax.dot(&ue_v).abs() > 1.0 - 1e-4 {
                    // Exact parallel-axis Plane-Cylinder straight edge!
                    // Determine exact outward normals and face-interior tangents from topology.
                    let s_vol = *input_vol_sign.get_or_init(|| if shape_volume(input) >= 0.0 { 1.0 } else { -1.0 });
                    let mut fp_ori = Orientation::Forward;
                    let mut fc_ori = Orientation::Forward;
                    let mut fp_oriented_opt: Option<Shape> = None;
                    let mut fc_oriented_opt: Option<Shape> = None;
                    let mut ex_f = occt_topo::Explorer::find(input, ShapeEnum::Face);
                    while ex_f.more() {
                        let cur = ex_f.current();
                        if cur.is_same(fp.as_shape()) {
                            fp_ori = cur.orientation();
                            fp_oriented_opt = Some(cur.clone());
                        } else if cur.is_same(fc.as_shape()) {
                            fc_ori = cur.orientation();
                            fc_oriented_opt = Some(cur.clone());
                        }
                        ex_f.next();
                    }

                    let pln = bas_p.plane()?;
                    let mut n_p = Vec3::from_dir(pln.axis().direction()).scaled(
                        s_vol * if fp_ori == Orientation::Reversed { -1.0 } else { 1.0 },
                    );
                    n_p = n_p.subtracted(&ue_v.scaled(n_p.dot(&ue_v))).normalized()?;

                    // Project cylinder axis onto the cross-section plane through p0.
                    let v_cp = Vec3::from_points(cyl.location(), &p0);
                    let c_cyl_p0 = cyl.location().translated(&cyl_ax.scaled(v_cp.dot(&cyl_ax)));
                    let r_cyl = cyl.radius();
                    let radial_e = Vec3::from_points(&c_cyl_p0, &p0).normalized()?;
                    let cyl_s_sign =
                        s_vol * if fc_ori == Orientation::Reversed { -1.0 } else { 1.0 };
                    // Verify surface normal direction vs radial_e on cylinder:
                    let (Some(sc_arc), sc_loc) = brep_tool::surface(fc) else {
                        return Err(Error::Construction("missing cylinder surface"));
                    };
                    let sc_w = if sc_loc.is_identity() {
                        sc_arc
                    } else {
                        Arc::new(sc_arc.transformed(sc_loc.transformation())?)
                    };
                    let n_c_geom = project_pnt_on_surface(
                        sc_w.as_ref(),
                        Some(fc),
                        Some(&edge),
                        Some(0.5 * (u0 + u1)),
                        &p0.translated(&v_e.scaled(0.5)),
                    )
                    .and_then(|(uc, vc)| sc_w.d1(uc, vc).ok())
                    .and_then(|d| d.d1u.crossed(&d.d1v).normalized().ok())
                    .unwrap_or(radial_e);
                    let mut n_c_e = n_c_geom.scaled(cyl_s_sign);
                    n_c_e = n_c_e.subtracted(&ue_v.scaled(n_c_e.dot(&ue_v))).normalized()?;
                    let cyl_is_outer = n_c_e.dot(&radial_e) > 0.0;

                    let edge_dir_in_face = |f_sh_opt: &Option<Shape>| -> f64 {
                        let Some(f_sh) = f_sh_opt else { return 1.0 };
                        let mut ex_e = occt_topo::Explorer::find(f_sh, ShapeEnum::Edge);
                        while ex_e.more() {
                            if ex_e.current().is_same(edge.as_shape()) {
                                let eo = ex_e.current().orientation();
                                return s_vol * if eo == Orientation::Reversed { -1.0 } else { 1.0 };
                            }
                            ex_e.next();
                        }
                        1.0
                    };
                    let t_dir_p = ue_v.scaled(edge_dir_in_face(&fp_oriented_opt));
                    let t_dir_c = ue_v.scaled(edge_dir_in_face(&fc_oriented_opt));
                    let w_p = n_p.crossed(&t_dir_p).normalized()?;
                    let w_c = n_c_e.crossed(&t_dir_c).normalized()?;

                    let dot_wp_nc = w_p.dot(&n_c_e);
                    let is_convex = if dot_wp_nc.abs() > 1e-4 {
                        dot_wp_nc < 0.0
                    } else {
                        // Tangent / knife edge: `n_p` and `n_c_e` are nearly opposite (0° knife edge)
                        // or aligned (180° smooth seam).
                        if n_p.dot(&n_c_e) > 0.5 {
                            if multi_edge {
                                continue;
                            }
                            return Err(Error::Construction(
                                "smooth tangent edge between plane and cylinder",
                            ));
                        }
                        // 0° knife edge: convex (cut) iff material lies in the thin sliver!
                        w_p.dot(&w_c) > 0.0
                    };

                    prepared.push(PreparedSpec {
                        orig_edge: edge,
                        orig_f1: fp.clone(),
                        orig_f2: fc.clone(),
                        op,
                        geom: PreparedGeom::PlanarCylinderLine {
                            p0,
                            p1,
                            u_e,
                            len,
                            n_p,
                            w_p,
                            c_cyl_p0,
                            r_cyl,
                            cyl_is_outer,
                            n_c_e,
                            w_c,
                            f_plane_fp: FaceFingerprint::from_face(fp),
                            f_cyl_fp: FaceFingerprint::from_face(fc),
                            is_convex,
                        },
                    });
                } else {
                    prepare_rolling_ball_spec(input, &input_vol_sign, edge, &f1, &f2, &bac, op, &mut prepared)?;
                }
            }
            (_, SurfaceType::Plane, SurfaceType::Plane) => {
                // Coplanar curved seam edge (e.g. from BOP Fuse leaving an internal arc on a planar face).
                let pln1 = bas1.plane()?;
                let pln2 = bas2.plane()?;
                let n1 = Vec3::from_dir(pln1.axis().direction());
                let n2 = Vec3::from_dir(pln2.axis().direction());
                if n1.crossed(&n2).magnitude() < 1e-5 && multi_edge {
                    continue;
                }
                prepare_rolling_ball_spec(input, &input_vol_sign, edge, &f1, &f2, &bac, op, &mut prepared)?;
            }
            (CurveType::Circle, t1, t2)
                if matches!(t1, SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Cone)
                    && matches!(t2, SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Cone)
                    && !(t1 == SurfaceType::Plane && t2 == SurfaceType::Plane) =>
            {
                let gp_circ = bac.circle()?;
                let z_dir = *gp_circ.axis().direction();
                let x_dir = *gp_circ.x_axis().direction();
                let y_dir = *gp_circ.y_axis().direction();
                let center = *gp_circ.location();
                let radius = gp_circ.radius();
                let u0 = bac.first_parameter();
                let u1 = bac.last_parameter();
                let span = (u1 - u0).abs();
                let is_full = (span - 2.0 * PI).abs() < 1e-4;

                let meridian_normal_rz = |bas: &BRepAdaptorSurface,
                                          st: SurfaceType|
                 -> Option<(f64, f64)> {
                    match st {
                        SurfaceType::Plane => {
                            let pln = bas.plane().ok()?;
                            if pln.axis().direction().dot(&z_dir).abs() < 1.0 - 1e-3 {
                                return None;
                            }
                            Some((0.0, 1.0))
                        }
                        SurfaceType::Cylinder => {
                            let cyl = bas.cylinder().ok()?;
                            if cyl.axis().direction().dot(&z_dir).abs() < 1.0 - 1e-3 {
                                return None;
                            }
                            let v = Vec3::from_points(cyl.location(), &center);
                            let ax = Vec3::from_dir(&z_dir);
                            let perp = v.subtracted(&ax.scaled(v.dot(&ax)));
                            if perp.magnitude() > 1e-3 {
                                return None;
                            }
                            Some((1.0, 0.0))
                        }
                        SurfaceType::Cone => {
                            let cone = bas.cone().ok()?;
                            let c_ax = *cone.axis().direction();
                            let adot = c_ax.dot(&z_dir);
                            if adot.abs() < 1.0 - 1e-3 {
                                return None;
                            }
                            let v = Vec3::from_points(cone.location(), &center);
                            let ax = Vec3::from_dir(&z_dir);
                            let perp = v.subtracted(&ax.scaled(v.dot(&ax)));
                            if perp.magnitude() > 1e-3 {
                                return None;
                            }
                            let alpha = cone.semi_angle();
                            let s_z = if adot >= 0.0 { 1.0 } else { -1.0 };
                            let z_local = v.dot(&Vec3::from_dir(&c_ax));
                            let r_signed = cone.ref_radius() + z_local * alpha.tan();
                            let s_nappe = if r_signed >= 0.0 { 1.0 } else { -1.0 };
                            // Tangent in (r_hat, z_dir): (s_nappe * sin(alpha), s_z * cos(alpha))
                            // Unit normal in (r_hat, z_dir): (cos(alpha), -s_nappe * s_z * sin(alpha))
                            Some((alpha.cos(), -s_nappe * s_z * alpha.sin()))
                        }
                        _ => None,
                    }
                };

                // Order faces canonically if one is a Plane (Plane first) to simplify tangent chains.
                let (fa, fb, ta, tb, basa, basb) = if t2 == SurfaceType::Plane && t1 != SurfaceType::Plane {
                    (&f2, &f1, t2, t1, &bas2, &bas1)
                } else {
                    (&f1, &f2, t1, t2, &bas1, &bas2)
                };

                if let (Some(u1_rz), Some(u2_rz)) = (
                    meridian_normal_rz(basa, ta),
                    meridian_normal_rz(basb, tb),
                ) {
                    let cross2 = (u1_rz.0 * u2_rz.1 - u1_rz.1 * u2_rz.0).abs();
                    if cross2 < 1e-4 {
                        return Err(Error::Construction(
                            "tangent or colinear meridians on axisymmetric circular edge",
                        ));
                    }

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
                        let u_a = r_hat.scaled(u1_rz.0).added(&z_vec.scaled(u1_rz.1));
                        let u_b = r_hat.scaled(u2_rz.0).added(&z_vec.scaled(u2_rz.1));
                        if let Some((is_convex, n_a, n_b)) =
                            classify_4_sectors(&mut clf, &[p_s], u_a, u_b, base_eps)
                        {
                            let n1_rz = normalize2((n_a.dot(&r_hat), n_a.dot(&z_vec)))?;
                            let n2_rz = normalize2((n_b.dot(&r_hat), n_b.dot(&z_vec)))?;
                            classified = Some((is_convex, n1_rz, n2_rz));
                            break;
                        }
                    }
                    let Some((is_convex, n1_rz, n2_rz)) = classified else {
                        return Err(Error::NotDone(
                            "could not classify axisymmetric circular edge concavity",
                        ));
                    };

                    prepared.push(PreparedSpec {
                        orig_edge: edge,
                        orig_f1: fa.clone(),
                        orig_f2: fb.clone(),
                        op,
                        geom: PreparedGeom::AxisymmetricCircle {
                            center,
                            z_dir,
                            x_dir,
                            y_dir,
                            radius,
                            u0,
                            u1,
                            is_full,
                            n1_rz,
                            n2_rz,
                            f1_type: ta,
                            f2_type: tb,
                            f1_fp: FaceFingerprint::from_face(fa),
                            f2_fp: FaceFingerprint::from_face(fb),
                            is_convex,
                        },
                    });
                } else {
                    // Non-coaxial circular intersection (e.g. oblique plane-cylinder) -> RollingBall!
                    prepare_rolling_ball_spec(input, &input_vol_sign, edge, &f1, &f2, &bac, op, &mut prepared)?;
                }
            }
            _ => {
                // Free-form / curved intersection edge (Cylinder-Cylinder, Plane-BSpline,
                // Cylinder-BSpline, Cone-BSpline, BSpline-BSpline, etc.) -> RollingBall!
                prepare_rolling_ball_spec(input, &input_vol_sign, edge, &f1, &f2, &bac, op, &mut prepared)?;
            }
        }
    }

    if prepared.is_empty() {
        return Err(Error::NotDone("no valid edges to fillet or chamfer"));
    }
    Ok(prepared)
}

/// Prepare a free-form rolling-ball edge specification by classifying its concavity and outward
/// normals on `F1` and `F2` directly from B-Rep topology & face orientations (works on any
/// manifold solid, including free-form `BSplineSurface` / `Extrusion` faces without raycasting).
#[allow(clippy::too_many_arguments)]
fn prepare_rolling_ball_spec(
    input: &Shape,
    input_vol_sign: &std::cell::OnceCell<f64>,
    edge: Edge,
    f1: &Face,
    f2: &Face,
    bac: &BRepAdaptorCurve,
    op: OpParams,
    prepared: &mut Vec<PreparedSpec>,
) -> Result<()> {
    let (Some(s1_arc), loc1) = brep_tool::surface(f1) else {
        return Err(Error::NotImplemented("missing surface on rolling-ball face 1"));
    };
    let (Some(s2_arc), loc2) = brep_tool::surface(f2) else {
        return Err(Error::NotImplemented("missing surface on rolling-ball face 2"));
    };
    let s1 = if loc1.is_identity() {
        s1_arc
    } else {
        Arc::new(s1_arc.transformed(loc1.transformation())?)
    };
    let s2 = if loc2.is_identity() {
        s2_arc
    } else {
        Arc::new(s2_arc.transformed(loc2.transformation())?)
    };

    let u0 = bac.first_parameter();
    let u1 = bac.last_parameter();
    if !u0.is_finite() || !u1.is_finite() || (u1 - u0).abs() < 1e-9 {
        return Err(Error::Construction("degenerate curved edge range"));
    }

    let p_start = bac.d0(u0)?;
    let p_end = bac.d0(u1)?;
    let p_mid = bac.d0(0.5 * (u0 + u1))?;
    let is_self_closed = p_start.distance(&p_end) < 1e-4;

    // Extract exact accumulated orientations of f1 and f2 inside `input`, and orientation of
    // `edge` inside the oriented `f1`!
    let s_vol = *input_vol_sign.get_or_init(|| if shape_volume(input) >= 0.0 { 1.0 } else { -1.0 });
    let mut f1_ori = Orientation::Forward;
    let mut f2_ori = Orientation::Forward;
    let mut f1_oriented_opt: Option<Shape> = None;
    let mut ex_f = occt_topo::Explorer::find(input, ShapeEnum::Face);
    while ex_f.more() {
        let cur = ex_f.current();
        if cur.is_same(f1.as_shape()) {
            f1_ori = cur.orientation();
            f1_oriented_opt = Some(cur.clone());
        } else if cur.is_same(f2.as_shape()) {
            f2_ori = cur.orientation();
        }
        ex_f.next();
    }
    let s1_sign = s_vol * if f1_ori == Orientation::Reversed { -1.0 } else { 1.0 };
    let s2_sign = s_vol * if f2_ori == Orientation::Reversed { -1.0 } else { 1.0 };

    // Orientation of `edge` inside `f1` (accumulated with `f1_ori` -> CCW boundary around n1_out).
    let mut e_ori_in_f1 = Orientation::Forward;
    if let Some(ref f1_sh) = f1_oriented_opt {
        let mut ex_e = occt_topo::Explorer::find(f1_sh, ShapeEnum::Edge);
        while ex_e.more() {
            if ex_e.current().is_same(edge.as_shape()) {
                e_ori_in_f1 = ex_e.current().orientation();
                break;
            }
            ex_e.next();
        }
    }
    let t_sign_f1 = s_vol * if e_ori_in_f1 == Orientation::Reversed { -1.0 } else { 1.0 };

    let fracs = [0.5, 0.31, 0.69, 0.19, 0.81];
    let mut classified = None;
    for &fr in &fracs {
        let u_s = u0 + fr * (u1 - u0);
        let Ok(d1_e) = bac.d1(u_s) else { continue };
        let Ok(t_curve) = d1_e.d1.normalized() else { continue };
        let p_s = d1_e.p;

        let Some((u1s, v1s)) =
            project_pnt_on_surface(s1.as_ref(), Some(f1), Some(&edge), Some(u_s), &p_s)
        else {
            continue;
        };
        let Some((u2s, v2s)) =
            project_pnt_on_surface(s2.as_ref(), Some(f2), Some(&edge), Some(u_s), &p_s)
        else {
            continue;
        };
        let (Ok(r1), Ok(r2)) = (s1.d1(u1s, v1s), s2.d1(u2s, v2s)) else {
            continue;
        };
        let (Ok(n1g), Ok(n2g)) = (
            r1.d1u.crossed(&r1.d1v).normalized(),
            r2.d1u.crossed(&r2.d1v).normalized(),
        ) else {
            continue;
        };
        let n1_out = n1g.scaled(s1_sign);
        let n2_out = n2g.scaled(s2_sign);

        // Tangent along edge in F1's CCW boundary direction -> w1 = n1_out × T_dir points INTO F1!
        let t_dir = t_curve.scaled(t_sign_f1);
        let Ok(w1) = n1_out.crossed(&t_dir).normalized() else { continue };
        let dot_w1_n2 = w1.dot(&n2_out);
        if dot_w1_n2.abs() < 1e-4 {
            continue;
        }
        let is_convex = dot_w1_n2 < 0.0;

        // Evaluate exact outward normals at p_mid for later rematching.
        let n1_mid_out = project_pnt_on_surface(
            s1.as_ref(),
            Some(f1),
            Some(&edge),
            Some(0.5 * (u0 + u1)),
            &p_mid,
        )
        .and_then(|(um, vm)| s1.d1(um, vm).ok())
        .and_then(|d| d.d1u.crossed(&d.d1v).normalized().ok())
        .map(|n| n.scaled(s1_sign))
        .unwrap_or(n1_out);
        let n2_mid_out = project_pnt_on_surface(
            s2.as_ref(),
            Some(f2),
            Some(&edge),
            Some(0.5 * (u0 + u1)),
            &p_mid,
        )
        .and_then(|(um, vm)| s2.d1(um, vm).ok())
        .and_then(|d| d.d1u.crossed(&d.d1v).normalized().ok())
        .map(|n| n.scaled(s2_sign))
        .unwrap_or(n2_out);
        classified = Some((is_convex, n1_mid_out, n2_mid_out));
        break;
    }

    let Some((is_convex, n1_mid_out, n2_mid_out)) = classified else {
        return Err(Error::NotDone(
            "could not classify free-form curved edge concavity",
        ));
    };

    prepared.push(PreparedSpec {
        orig_edge: edge,
        orig_f1: f1.clone(),
        orig_f2: f2.clone(),
        op,
        geom: PreparedGeom::RollingBall {
            p_start,
            p_mid,
            p_end,
            n1_mid_out,
            n2_mid_out,
            f1_fp: FaceFingerprint::from_face(f1),
            f2_fp: FaceFingerprint::from_face(f2),
            is_convex,
            is_self_closed,
        },
    });
    Ok(())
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

/// Compute required convex end extension past oblique planar end faces meeting `end_pnt`
/// (e.g., an already-chamfered 45° adjacent edge in `chamfer/cube-all-edges-mitered`).
/// Intersect a ray `q + s * dir_out` with a surface `surf` starting from `(u0, v0, s0)` via
/// 3×3 Newton iterations (`S(u, v) - (q + s * dir_out) = 0`). Returns `(u, v, s)` on convergence.
fn ray_intersect_surface(
    surf: &Surface,
    q: &Pnt,
    dir_out: &Vec3,
    u0: f64,
    v0: f64,
    s0: f64,
) -> Option<(f64, f64, f64)> {
    let (su0, su1, sv0, sv1) = surf.bounds();
    let (u_lo, u_hi) = if surf.is_u_periodic() || su0 < -1e6 || su1 > 1e6 {
        (-1e6, 1e6)
    } else {
        let pad = if matches!(surf, Surface::BSpline(_) | Surface::Bezier(_)) {
            0.5 * (su1 - su0)
        } else {
            0.0
        };
        (su0 - pad, su1 + pad)
    };
    let (v_lo, v_hi) = if surf.is_v_periodic() || sv0 < -1e6 || sv1 > 1e6 {
        (-1e6, 1e6)
    } else {
        let pad = if matches!(surf, Surface::BSpline(_) | Surface::Bezier(_)) {
            0.5 * (sv1 - sv0)
        } else {
            0.0
        };
        (sv0 - pad, sv1 + pad)
    };

    let mut u = u0.clamp(u_lo, u_hi);
    let mut v = v0.clamp(v_lo, v_hi);
    let mut s = s0;
    let c2 = dir_out.reversed();
    for _ in 0..20 {
        let d1 = surf.d1(u, v).ok()?;
        let ray_p = q.translated(&dir_out.scaled(s));
        let f = Vec3::from_points(&ray_p, &d1.p); // S(u, v) - (q + s * dir_out)
        if f.magnitude() < 1e-10 {
            return Some((u, v, s));
        }
        let c0 = d1.d1u;
        let c1 = d1.d1v;
        let c1xc2 = c1.crossed(&c2);
        let det = c0.dot(&c1xc2);
        if det.abs() < 1e-18 {
            return None;
        }
        let b = f.reversed();
        let du = b.dot(&c1xc2) / det;
        let dv = c0.dot(&b.crossed(&c2)) / det;
        let ds = c0.dot(&c1.crossed(&b)) / det;
        if !du.is_finite() || !dv.is_finite() || !ds.is_finite() {
            return None;
        }
        let f_norm = f.magnitude();
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..8 {
            let un = (u + alpha * du).clamp(u_lo, u_hi);
            let vn = (v + alpha * dv).clamp(v_lo, v_hi);
            let sn = s + alpha * ds;
            if let Ok(pn) = surf.d0(un, vn) {
                let rn = q.translated(&dir_out.scaled(sn));
                if Vec3::from_points(&rn, &pn).magnitude() < f_norm || alpha < 1e-2 {
                    u = un;
                    v = vn;
                    s = sn;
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
    let pn = surf.d0(u, v).ok()?;
    let rn = q.translated(&dir_out.scaled(s));
    if Vec3::from_points(&rn, &pn).magnitude() < 1e-6 {
        Some((u, v, s))
    } else {
        None
    }
}

fn oblique_convex_end_extension(
    current_solid: &Shape,
    current_vol: f64,
    clf: &mut SolidClassifier,
    end_pnt: &Pnt,
    dir_out: &Vec3,
    w1: &Vec3,
    w2: &Vec3,
    d1: f64,
    d2: f64,
    f1_fp: &FaceFingerprint,
    f2_fp: &FaceFingerprint,
) -> f64 {
    let vol_sign = if current_vol >= 0.0 { 1.0 } else { -1.0 };
    let mut s_req = 0.0_f64;
    let mut ex_f = occt_topo::Explorer::find(current_solid, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(face) = to_face(&f_sh) else { continue };
        let fp = FaceFingerprint::from_face(&face);
        if fp.matches(f1_fp) || fp.matches(f2_fp) {
            continue;
        }
        let mut touches = false;
        let mut ex_v = occt_topo::Explorer::find(&f_sh, ShapeEnum::Vertex);
        while ex_v.more() {
            if let Ok(v) = occt_topo::topods::vertex(ex_v.current()) {
                if brep_tool::pnt(&v).distance(end_pnt) < 1e-4 {
                    touches = true;
                    break;
                }
            }
            ex_v.next();
        }
        if !touches {
            continue;
        }
        if let (Some(hs), loc) = brep_tool::surface(&face) {
            let hs_w = if loc.is_identity() {
                hs
            } else if let Ok(s) = hs.transformed(loc.transformation()) {
                Arc::new(s)
            } else {
                continue;
            };
            let s_ori = if f_sh.orientation() == Orientation::Reversed {
                -1.0
            } else {
                1.0
            };
            if let Surface::Plane(pl) = hs_w.as_ref() {
                // A left-handed plane (a mirrored face's) faces against its axis.
                let handed = if pl.position().direct() { 1.0 } else { -1.0 };
                let n_end = Vec3::from_dir(pl.position().direction())
                    .scaled(handed * s_ori * vol_sign);
                let denom = dir_out.dot(&n_end);
                if denom > 0.05 {
                    let s1 = -d1 * w1.dot(&n_end) / denom;
                    let s2 = -d2 * w2.dot(&n_end) / denom;
                    let sr = s1.max(s2);
                    if sr > s_req {
                        s_req = sr;
                    }
                }
            } else if let Some((u0, v0)) =
                project_pnt_on_surface(hs_w.as_ref(), Some(&face), None, None, end_pnt)
            {
                if let Ok(d1s) = hs_w.d1(u0, v0) {
                    if let Ok(ng) = d1s.d1u.crossed(&d1s.d1v).normalized() {
                        let n_end = ng.scaled(s_ori * vol_sign);
                        let denom = dir_out.dot(&n_end);
                        if denom > 0.05 {
                            let s1 = -d1 * w1.dot(&n_end) / denom;
                            let s2 = -d2 * w2.dot(&n_end) / denom;
                            let s12 = -(d1 * w1.dot(&n_end) + d2 * w2.dot(&n_end)) / denom;
                            let mut sr = s1.max(s2).max(s12);
                            let probes = [
                                end_pnt.translated(&w1.scaled(d1)),
                                end_pnt.translated(&w2.scaled(d2)),
                                end_pnt.translated(&w1.scaled(0.5 * d1)),
                                end_pnt.translated(&w2.scaled(0.5 * d2)),
                                end_pnt.translated(&w1.scaled(0.5 * d1).added(&w2.scaled(0.5 * d2))),
                                end_pnt.translated(&w1.scaled(d1).added(&w2.scaled(d2))),
                            ];
                            for q in &probes {
                                let s_init = -Vec3::from_points(end_pnt, q).dot(&n_end) / denom;
                                if let Some((_, _, s_hit)) =
                                    ray_intersect_surface(hs_w.as_ref(), q, dir_out, u0, v0, s_init)
                                {
                                    if s_hit > sr {
                                        sr = s_hit;
                                    }
                                }
                            }
                            if sr > s_req {
                                s_req = sr;
                            }
                        }
                    }
                }
            }
        }
    }
    if s_req <= 1e-4 {
        return 0.0;
    }
    let margin = (d1.max(d2) * 0.25).clamp(0.05, 0.5);
    let ext = s_req + margin;
    let probe = end_pnt.translated(&dir_out.scaled(ext));
    if classify_pnt(clf, &probe) == State::Out {
        ext
    } else {
        0.0
    }
}

/// Apply exact coplanar corner-cap planes at convex polyhedral vertices where `>= 3` chamfered
/// planar-planar edges meet in the same `MakeChamfer` batch (e.g., `chamfer/octahedron-all-edges`).
fn apply_coplanar_chamfer_corner_caps(
    current: &Shape,
    prepared: &[PreparedSpec],
) -> Result<Option<Shape>> {
    struct ChamfEdgeInfo {
        p0: Pnt,
        p1: Pnt,
        f1_fp: FaceFingerprint,
        f2_fp: FaceFingerprint,
        n1: Vec3,
        n2: Vec3,
        w1: Vec3,
        w2: Vec3,
        d1: f64,
        d2: f64,
    }

    let mut infos = Vec::new();
    for sp in prepared {
        if let (
            PreparedGeom::PlanarPlanar {
                p0,
                p1,
                n1,
                n2,
                f1_fp,
                f2_fp,
                is_convex: true,
                ..
            },
            OpParams::Chamfer {
                method,
                d1,
                d2,
                angle,
                ref_face_fp,
                section: None,
            },
        ) = (&sp.geom, &sp.op)
        {
            let ndot = n1.dot(n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
            let theta = PI - ndot.acos();
            let Ok((da, db)) = resolve_chamfer_dists(
                *method,
                *d1,
                *d2,
                *angle,
                ref_face_fp.as_ref(),
                f1_fp,
                f2_fp,
                theta,
            ) else {
                continue;
            };
            let Ok(w1) = n2.reversed().added(&n1.scaled(ndot)).normalized() else { continue };
            let Ok(w2) = n1.reversed().added(&n2.scaled(ndot)).normalized() else { continue };
            infos.push(ChamfEdgeInfo {
                p0: *p0,
                p1: *p1,
                f1_fp: f1_fp.clone(),
                f2_fp: f2_fp.clone(),
                n1: *n1,
                n2: *n2,
                w1,
                w2,
                d1: da,
                d2: db,
            });
        }
    }
    if infos.len() < 3 {
        return Ok(None);
    }

    // Collect unique corner vertices where >= 3 chamfered edges meet
    let mut corners: Vec<(Pnt, Vec<usize>)> = Vec::new();
    for (idx, info) in infos.iter().enumerate() {
        for &pt in &[info.p0, info.p1] {
            if let Some((_, list)) = corners.iter_mut().find(|(v, _)| v.distance(&pt) < 1e-4) {
                if !list.contains(&idx) {
                    list.push(idx);
                }
            } else {
                corners.push((pt, vec![idx]));
            }
        }
    }

    let mut out = current.clone();
    let mut modified = false;

    for (v_pt, edge_indices) in corners {
        if edge_indices.len() < 3 {
            continue;
        }
        // Group incident edges by unique face fingerprint at this vertex
        struct FaceEntry {
            fp: FaceFingerprint,
            n: Vec3,
            lines: Vec<(Vec3, f64)>, // (w_inward, setback_d)
        }
        let mut face_entries: Vec<FaceEntry> = Vec::new();
        for &ei in &edge_indices {
            let inf = &infos[ei];
            for (fp, n, w, d) in [
                (&inf.f1_fp, inf.n1, inf.w1, inf.d1),
                (&inf.f2_fp, inf.n2, inf.w2, inf.d2),
            ] {
                if let Some(fe) = face_entries.iter_mut().find(|fe| fe.fp.matches(fp)) {
                    fe.lines.push((w, d));
                } else {
                    face_entries.push(FaceEntry {
                        fp: fp.clone(),
                        n,
                        lines: vec![(w, d)],
                    });
                }
            }
        }
        // Every incident face must have exactly 2 chamfered edges meeting at V
        if face_entries.len() != edge_indices.len()
            || face_entries.iter().any(|fe| fe.lines.len() != 2)
        {
            continue;
        }

        // Compute exact inset intersection point Q_j on each face F_j
        let mut q_pts = Vec::with_capacity(face_entries.len());
        let mut ok_q = true;
        for fe in &face_entries {
            let (wa, da) = fe.lines[0];
            let (wb, db) = fe.lines[1];
            let u1 = wa;
            let Ok(u2) = fe.n.crossed(&u1).normalized() else {
                ok_q = false;
                break;
            };
            let denom = u2.dot(&wb);
            if denom.abs() < 1e-7 {
                ok_q = false;
                break;
            }
            let alpha = da;
            let beta = (db - alpha * u1.dot(&wb)) / denom;
            let q = v_pt.translated(&u1.scaled(alpha).added(&u2.scaled(beta)));
            q_pts.push(q);
        }
        if !ok_q || q_pts.len() < 3 {
            continue;
        }

        // Fit corner-cap plane through Q_0, Q_1, Q_2 oriented toward V
        let e01 = Vec3::from_points(&q_pts[0], &q_pts[1]);
        let e02 = Vec3::from_points(&q_pts[0], &q_pts[2]);
        let Ok(mut n_cap) = e01.crossed(&e02).normalized() else {
            continue;
        };
        let mut h_v = Vec3::from_points(&q_pts[0], &v_pt).dot(&n_cap);
        if h_v < 0.0 {
            n_cap = n_cap.reversed();
            h_v = -h_v;
        }
        if h_v <= 1e-5 {
            continue;
        }
        // Require ALL Q_j to lie in this plane (exact coplanarity!)
        if q_pts
            .iter()
            .any(|q| Vec3::from_points(&q_pts[0], q).dot(&n_cap).abs() > 1e-4)
        {
            continue;
        }

        // Compute centroid and extent of Q_j in the cap plane
        let mut cx = 0.0;
        let mut cy = 0.0;
        let mut cz = 0.0;
        for q in &q_pts {
            cx += q.x();
            cy += q.y();
            cz += q.z();
        }
        let inv_n = 1.0 / q_pts.len() as f64;
        let cap_center = Pnt::new(cx * inv_n, cy * inv_n, cz * inv_n);
        let max_r = q_pts
            .iter()
            .map(|q| cap_center.distance(q))
            .fold(0.0_f64, f64::max);
        let half_w = (max_r * 1.8).max(h_v * 1.5) + 0.5;
        let height = h_v * 2.0 + 1.0;

        // Build exact planar box prism on the +n_cap side of the cap plane
        let n_dir = Dir::from_vec(n_cap)?;
        let ref_v = if n_cap.x().abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let ux = ref_v.subtracted(&n_cap.scaled(ref_v.dot(&n_cap))).normalized()?;
        let uy = n_cap.crossed(&ux);
        let c_pts = [
            cap_center.translated(&ux.scaled(-half_w).added(&uy.scaled(-half_w))),
            cap_center.translated(&ux.scaled(half_w).added(&uy.scaled(-half_w))),
            cap_center.translated(&ux.scaled(half_w).added(&uy.scaled(half_w))),
            cap_center.translated(&ux.scaled(-half_w).added(&uy.scaled(half_w))),
        ];
        let bb = BRepBuilder;
        let pln = Pln::new(Ax3::new(cap_center, n_dir, Dir::from_vec(ux)?)?);
        let hs = Arc::new(Surface::Plane(Plane::from_pln(&pln)));
        let verts: Vec<Vertex> = c_pts.iter().map(|p| bb.make_vertex(p, TOL)).collect();
        let w = bb.make_wire();
        for i in 0..4 {
            let p_a = c_pts[i];
            let p_b = c_pts[(i + 1) % 4];
            let dv = Vec3::from_points(&p_a, &p_b);
            let len = dv.magnitude();
            let lc = Arc::new(Curve::Line(Line::from_pnt_dir(p_a, Dir::from_vec(dv)?)));
            let e = occt_brepbuilder::MakeEdge::curve_vertices_params(
                &lc,
                &verts[i],
                &verts[(i + 1) % 4],
                0.0,
                len,
            )?
            .edge()?
            .clone();
            bb.add(w.as_shape(), e.as_shape())?;
        }
        w.as_shape().set_closed(true);
        let face = occt_brepbuilder::MakeFace::surface_wire(&hs, &w, false)?
            .face_result()?
            .clone();
        let prism = MakePrism::new(face.as_shape(), &n_cap.scaled(height), true, true)
            .map_err(|e| Error::Message(e.to_string()))?;
        let mut cap_box = prism.shape.clone();
        if shape_volume(&cap_box) < 0.0 {
            cap_box = cap_box.reversed();
        }
        let vol_b = shape_volume(&out);
        let bop = Cut::new(out.clone(), cap_box);
        if bop.is_done() && !bop.has_errors() && !bop.shape().is_null() {
            if let Ok(next) = unwrap_single_solid(bop.shape().clone()) {
                let vol_a = shape_volume(&next);
                if vol_a.is_finite() && vol_a > 1e-9 && vol_a < vol_b - 1e-9 {
                    out = next;
                    modified = true;
                }
            }
        }
    }

    if modified {
        Ok(Some(out))
    } else {
        Ok(None)
    }
}

/// Apply exact spherical concave corner filler (`Box(V - eps .. C) \ Sphere(C, r)`) at any
/// orthogonal inside corner `V` where 3 equal-radius concave planar-planar fillets meet
/// (e.g., `fillet/notched-cube-inside-corner`).
fn apply_concave_3edge_fillet_corner_caps(
    current: &Shape,
    prepared: &[PreparedSpec],
) -> Result<Option<Shape>> {
    struct ConcaveEdgeInfo {
        p0: Pnt,
        p1: Pnt,
        n1: Vec3,
        n2: Vec3,
        r: f64,
    }
    let mut infos = Vec::new();
    for sp in prepared {
        if let (
            PreparedGeom::PlanarPlanar {
                p0,
                p1,
                n1,
                n2,
                is_convex: false,
                ..
            },
            OpParams::Fillet {
                r1,
                variable: false,
                ..
            },
        ) = (&sp.geom, &sp.op)
        {
            infos.push(ConcaveEdgeInfo {
                p0: *p0,
                p1: *p1,
                n1: *n1,
                n2: *n2,
                r: *r1,
            });
        }
    }
    if infos.len() < 3 {
        return Ok(None);
    }

    let mut corners: Vec<(Pnt, Vec<usize>)> = Vec::new();
    for (idx, info) in infos.iter().enumerate() {
        for &pt in &[info.p0, info.p1] {
            if let Some((_, list)) = corners.iter_mut().find(|(v, _)| v.distance(&pt) < 1e-4) {
                if !list.contains(&idx) {
                    list.push(idx);
                }
            } else {
                corners.push((pt, vec![idx]));
            }
        }
    }

    let mut out = current.clone();
    let mut modified = false;

    for (v_pt, edge_indices) in corners {
        if edge_indices.len() != 3 {
            continue;
        }
        let r = infos[edge_indices[0]].r;
        if edge_indices.iter().any(|&i| (infos[i].r - r).abs() > 1e-6) {
            continue;
        }
        // Extract the 3 unique outward face normals meeting at this inside corner
        let mut normals: Vec<Vec3> = Vec::new();
        for &ei in &edge_indices {
            for &n in &[infos[ei].n1, infos[ei].n2] {
                if !normals.iter().any(|m| m.dot(&n) > 1.0 - 1e-3) {
                    normals.push(n);
                }
            }
        }
        if normals.len() != 3 {
            continue;
        }
        // Verify mutual orthogonality (right-angle inside corner)
        if normals[0].dot(&normals[1]).abs() > 1e-3
            || normals[1].dot(&normals[2]).abs() > 1e-3
            || normals[2].dot(&normals[0]).abs() > 1e-3
        {
            continue;
        }
        // Ensure right-handed orthonormal triad (u0, u1, u2) pointing OUT into the notch!
        let u0 = normals[0];
        let u1 = normals[1];
        let u2 = if u0.crossed(&u1).dot(&normals[2]) >= 0.0 {
            normals[2]
        } else {
            // Swap u0, u1 to keep right-handedness without flipping normals[2]
            normals[2]
        };
        let (u0, u1) = if u0.crossed(&u1).dot(&u2) >= 0.0 {
            (u0, u1)
        } else {
            (u1, u0)
        };

        // Rolling-ball center C = V + r * (u0 + u1 + u2).
        let center = v_pt.translated(&u0.scaled(r).added(&u1.scaled(r)).added(&u2.scaled(r)));
        let eps = (r * 0.15).clamp(1e-2, 0.5);

        // Build Box spanning [-eps, r] along each of (u0, u1, u2) from V
        let base_pt = v_pt.translated(&u0.scaled(-eps).added(&u1.scaled(-eps)).added(&u2.scaled(-eps)));
        let side = r + eps;
        let ax3_box = Ax3::new(base_pt, Dir::from_vec(u2)?, Dir::from_vec(u0)?)?;
        let pln = Pln::new(ax3_box);
        let hs_pln = Arc::new(Surface::Plane(Plane::from_pln(&pln)));
        let bb = BRepBuilder;
        let b_pts = [
            base_pt,
            base_pt.translated(&u0.scaled(side)),
            base_pt.translated(&u0.scaled(side).added(&u1.scaled(side))),
            base_pt.translated(&u1.scaled(side)),
        ];
        let verts: Vec<Vertex> = b_pts.iter().map(|p| bb.make_vertex(p, TOL)).collect();
        let w = bb.make_wire();
        for i in 0..4 {
            let pa = b_pts[i];
            let pb = b_pts[(i + 1) % 4];
            let dv = Vec3::from_points(&pa, &pb);
            let lc = Arc::new(Curve::Line(Line::from_pnt_dir(pa, Dir::from_vec(dv)?)));
            let e = occt_brepbuilder::MakeEdge::curve_vertices_params(
                &lc,
                &verts[i],
                &verts[(i + 1) % 4],
                0.0,
                dv.magnitude(),
            )?
            .edge()?
            .clone();
            bb.add(w.as_shape(), e.as_shape())?;
        }
        w.as_shape().set_closed(true);
        let f_base = occt_brepbuilder::MakeFace::surface_wire(&hs_pln, &w, false)?
            .face_result()?
            .clone();
        let prism = MakePrism::new(f_base.as_shape(), &u2.scaled(side), true, true)
            .map_err(|e| Error::Message(e.to_string()))?;
        let mut corner_box = prism.shape.clone();
        if shape_volume(&corner_box) < 0.0 {
            corner_box = corner_box.reversed();
        }

        // Build Sphere(center, r) with poles oriented cleanly AWAY from the (-u0, -u1, -u2) octant!
        let pole_v = u0.subtracted(&u1).normalized()?;
        let xref_v = u0.added(&u1).normalized()?;
        let ax2_sph = Ax2::new(center, Dir::from_vec(pole_v)?, Dir::from_vec(xref_v)?)?;
        let mut mk_sph = occt_prim::api::MakeOneAxis::sphere_axes(ax2_sph, r);
        let mut sph_solid = mk_sph
            .solid()
            .map_err(|e| Error::Message(e.to_string()))?
            .clone()
            .into_shape();
        if shape_volume(&sph_solid) < 0.0 {
            sph_solid = sph_solid.reversed();
        }

        let cut = Cut::new(corner_box, sph_solid);
        if !cut.is_done() || cut.has_errors() || cut.shape().is_null() {
            continue;
        }
        let Ok(corner_tool) = unwrap_single_solid(cut.shape().clone()) else {
            continue;
        };
        let vol_b = shape_volume(&out);
        let fuse = Fuse::new(out.clone(), corner_tool);
        if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
            if let Ok(next) = unwrap_single_solid(fuse.shape().clone()) {
                let vol_a = shape_volume(&next);
                if vol_a.is_finite() && vol_a > vol_b + 1e-9 {
                    out = next;
                    modified = true;
                }
            }
        }
    }

    if modified {
        Ok(Some(out))
    } else {
        Ok(None)
    }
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

/// How one endpoint of a `PlanarPlanar` (or `PlanarCylinderLine`) tool is extended/clipped by an
/// adjacent end face on the solid:
/// - `Plane`: clip to half-space `n_out · (x - pt) <= 0`
/// - `Curved`: remove the `+dir_out` side of curved surface `surf`
/// - `BlindExtend`: extend into a blind floor/wall without clipping (for concave Fuse tools)
enum ConcaveEndClip {
    Plane {
        pt: Pnt,
        n_out: Vec3,
    },
    Curved {
        surf: Arc<Surface>,
        dir_out: Vec3,
        s_max: f64,
        s_min: f64,
        uv_box: (f64, f64, f64, f64),
    },
    BlindExtend {
        ext: f64,
    },
}

/// `convex_blind_end_clip` mitres two rounds that meet. Where the ball is to roll round that corner
/// (`CornerStyle::Ball`) there is no builder for it here, so say so rather than hand over the mitre.
fn refuse_rolled_corner(all: &[PreparedSpec], idx: usize, end: &Pnt, clip: &Option<ConcaveEndClip>) -> Result<()> {
    let meets = |(j, o): (usize, &PreparedSpec)| {
        j != idx && matches!(&o.geom, PreparedGeom::PlanarPlanar { p0, p1, .. } if p0.distance(end) < 1e-4 || p1.distance(end) < 1e-4)
    };
    let ball = matches!(all[idx].op, OpParams::Fillet { corner: CornerStyle::Ball, .. });
    if ball && clip.is_some() && all.iter().enumerate().any(meets) {
        return Err(Error::NotImplemented("a corner rolled by the ball, but for a right prism with every convex edge rounded"));
    }
    Ok(())
}

/// Detect a curved or oblique **blind floor/wall face** (`dir_out · n_end < -0.05`) at one end of
/// a CONVEX straight edge (`PlanarPlanar`), so the convex Cut tool can extend past the sloped/curved
/// floor and be clipped flush to `S_end` (cutting 100% of the boss/step right down to `S_end` with
/// zero gouge into the floor and zero uncut sliver).
#[allow(clippy::too_many_arguments)]
fn convex_blind_end_clip(
    current_solid: &Shape,
    current_vol: f64,
    all_prepared: &[PreparedSpec],
    self_idx: usize,
    end_pnt: &Pnt,
    dir_out: &Vec3,
    n1: &Vec3,
    n2: &Vec3,
    w1: &Vec3,
    w2: &Vec3,
    d1: f64,
    d2: f64,
    f1_fp: &FaceFingerprint,
    f2_fp: &FaceFingerprint,
) -> Option<ConcaveEndClip> {
    // Check if other selected edges meet at this vertex.
    // - If a SINGLE other convex `PlanarPlanar` edge shares ONE coplanar same-side face and its
    //   other wall forms a re-entrant (concave) corner (`dir_out · n_other_wall < -0.05`, e.g., a
    //   sharp pocket rim corner), extend and miter cleanly on the bisector plane!
    // - Otherwise do not clip at multi-edge vertices.
    let mut meeting_others: Vec<usize> = Vec::new();
    for (j, other) in all_prepared.iter().enumerate() {
        if j == self_idx {
            continue;
        }
        if let PreparedGeom::PlanarPlanar { p0: op0, p1: op1, .. } = &other.geom {
            if op0.distance(end_pnt) < 1e-4 || op1.distance(end_pnt) < 1e-4 {
                meeting_others.push(j);
            }
        }
    }
    if !meeting_others.is_empty() {
        if meeting_others.len() == 1 {
            let other = &all_prepared[meeting_others[0]];
            if let PreparedGeom::PlanarPlanar {
                n1: on1,
                n2: on2,
                f1_fp: of1,
                f2_fp: of2,
                is_convex: true,
                ..
            } = &other.geom
            {
                // Find the shared same-side planar face and the two wall normals `(n_self_wall, n_other_wall)`.
                let pair_info = if f1_fp.matches(of1) && n1.dot(on1) > 1.0 - 1e-4 {
                    Some((d1, *n2, *on2, true))
                } else if f1_fp.matches(of2) && n1.dot(on2) > 1.0 - 1e-4 {
                    Some((d1, *n2, *on1, false))
                } else if f2_fp.matches(of1) && n2.dot(on1) > 1.0 - 1e-4 {
                    Some((d2, *n1, *on2, true))
                } else if f2_fp.matches(of2) && n2.dot(on2) > 1.0 - 1e-4 {
                    Some((d2, *n1, *on1, false))
                } else {
                    None
                };
                if let Some((d_self_shared, n_s, n_o, other_shared_is_f1)) = pair_info {
                    if dir_out.dot(&n_o) < -0.05 && n_s.dot(&n_o).abs() < 1.0 - 1e-4 {
                        // Compute the other edge's setback into the shared face.
                        let o_ndot = on1.dot(on2).clamp(-1.0 + 1e-6, 1.0 - 1e-6);
                        let o_theta = PI - o_ndot.acos();
                        let d_other_shared = match &other.op {
                            OpParams::Fillet { r1: or1, variable: false, .. } => {
                                Some(*or1 / (0.5 * o_theta).tan())
                            }
                            OpParams::Chamfer {
                                method,
                                d1: cd1,
                                d2: cd2,
                                angle,
                                ref_face_fp,
                                ..
                            } => resolve_chamfer_dists(
                                *method,
                                *cd1,
                                *cd2,
                                *angle,
                                ref_face_fp.as_ref(),
                                of1,
                                of2,
                                o_theta,
                            )
                            .ok()
                            .map(|(da, db)| if other_shared_is_f1 { da } else { db }),
                            _ => None,
                        };
                        if let Some(d_o) = d_other_shared {
                            if d_self_shared > 1e-6 && d_o > 1e-6 {
                                if let Ok(n_clip) = n_s
                                    .scaled(1.0 / d_self_shared)
                                    .subtracted(&n_o.scaled(1.0 / d_o))
                                    .normalized()
                                {
                                    if dir_out.dot(&n_clip) > 0.05 {
                                        return Some(ConcaveEndClip::Plane {
                                            pt: *end_pnt,
                                            n_out: n_clip,
                                        });
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        return None;
    }

    let vol_sign = if current_vol >= 0.0 { 1.0 } else { -1.0 };
    let mut best_plane: Option<(f64, Vec3)> = None;
    let mut best_curved: Option<(f64, ConcaveEndClip)> = None;
    let mut ex_f = occt_topo::Explorer::find(current_solid, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(face) = to_face(&f_sh) else { continue };
        let fp = FaceFingerprint::from_face(&face);
        if fp.matches(f1_fp) || fp.matches(f2_fp) {
            continue;
        }
        let mut touches = false;
        let mut ex_v = occt_topo::Explorer::find(&f_sh, ShapeEnum::Vertex);
        while ex_v.more() {
            if let Ok(v) = occt_topo::topods::vertex(ex_v.current()) {
                if brep_tool::pnt(&v).distance(end_pnt) < 1e-4 {
                    touches = true;
                    break;
                }
            }
            ex_v.next();
        }
        if !touches {
            continue;
        }
        let (Some(hs), loc) = brep_tool::surface(&face) else { continue };
        let hs_w = if loc.is_identity() {
            hs
        } else if let Ok(s) = hs.transformed(loc.transformation()) {
            Arc::new(s)
        } else {
            continue;
        };
        let s_ori = if f_sh.orientation() == Orientation::Reversed { -1.0 } else { 1.0 };
        if let Surface::Plane(pl) = hs_w.as_ref() {
            let handed = if pl.position().direct() { 1.0 } else { -1.0 };
            let n_end = Vec3::from_dir(pl.position().direction()).scaled(handed * s_ori * vol_sign);
            let denom = dir_out.dot(&n_end);
            // Blind floor/wall facing BACK along the edge, and tilted (not perpendicular).
            if denom < -0.05 && denom > -1.0 + 1e-4 {
                let n_clip = n_end.reversed(); // dir_out · n_clip > 0.05
                let d_clip = -denom;
                let s1 = -d1 * w1.dot(&n_clip) / d_clip;
                let s2 = -d2 * w2.dot(&n_clip) / d_clip;
                let sr = s1.max(s2);
                if best_plane.is_none_or(|(bs, _)| sr > bs) {
                    best_plane = Some((sr, n_clip));
                }
            }
        } else if let Some((u0, v0)) =
            project_pnt_on_surface(hs_w.as_ref(), Some(&face), None, None, end_pnt)
        {
            if let Ok(d1s) = hs_w.d1(u0, v0) {
                if let Ok(ng) = d1s.d1u.crossed(&d1s.d1v).normalized() {
                    let n_end = ng.scaled(s_ori * vol_sign);
                    let denom = dir_out.dot(&n_end);
                    if denom < -0.05 {
                        let m = (d1.min(d2) * 0.4).clamp(0.05, 0.75);
                        let b_out = n1.added(n2).normalized().unwrap_or(*n1);
                        let probes = [
                            *end_pnt,
                            end_pnt.translated(&w1.scaled(d1)),
                            end_pnt.translated(&w2.scaled(d2)),
                            end_pnt.translated(&w1.scaled(d1).added(&w2.scaled(d2))),
                            end_pnt.translated(&w1.scaled(d1).added(&n1.scaled(m))),
                            end_pnt.translated(&w2.scaled(d2).added(&n2.scaled(m))),
                            end_pnt.translated(&b_out.scaled(m * 1.5)),
                            end_pnt.translated(&w1.scaled(0.5 * d1).added(&w2.scaled(0.5 * d2))),
                        ];
                        let mut s_max = 0.0_f64;
                        let mut s_min = 0.0_f64;
                        let mut u_min = u0;
                        let mut u_max = u0;
                        let mut v_min = v0;
                        let mut v_max = v0;
                        let mut hits = 0usize;
                        for q in &probes {
                            let s_init = -Vec3::from_points(end_pnt, q).dot(&n_end) / denom;
                            if let Some((uh, vh, sh)) =
                                ray_intersect_surface(hs_w.as_ref(), q, dir_out, u0, v0, s_init)
                            {
                                s_max = s_max.max(sh);
                                s_min = s_min.min(sh);
                                u_min = u_min.min(uh);
                                u_max = u_max.max(uh);
                                v_min = v_min.min(vh);
                                v_max = v_max.max(vh);
                                hits += 1;
                            }
                        }
                        if hits >= 4 {
                            let (su0, su1, sv0, sv1) = hs_w.bounds();
                            let du = (u_max - u_min).max(1e-3);
                            let dv = (v_max - v_min).max(1e-3);
                            let (mut ul, mut uh) = (u_min - du * 0.5, u_max + du * 0.5);
                            let (mut vl, mut vh) = (v_min - dv * 0.5, v_max + dv * 0.5);
                            if !hs_w.is_u_periodic() && su0 > -1e6 && su1 < 1e6 {
                                ul = ul.max(su0);
                                uh = uh.min(su1);
                            }
                            if !hs_w.is_v_periodic() && sv0 > -1e6 && sv1 < 1e6 {
                                vl = vl.max(sv0);
                                vh = vh.min(sv1);
                            }
                            if uh > ul + 1e-6 && vh > vl + 1e-6 {
                                if best_curved.as_ref().is_none_or(|(bs, _)| s_max > *bs) {
                                    best_curved = Some((
                                        s_max,
                                        ConcaveEndClip::Curved {
                                            surf: hs_w,
                                            dir_out: *dir_out,
                                            s_max,
                                            s_min,
                                            uv_box: (ul, uh, vl, vh),
                                        },
                                    ));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    if let Some((_, c)) = best_curved {
        return Some(c);
    }
    best_plane.map(|(_, n_clip)| ConcaveEndClip::Plane {
        pt: *end_pnt,
        n_out: n_clip,
    })
}

/// Compute an optional outward-pointing clip for one endpoint of a concave `PlanarPlanar` edge
/// (constant-radius fillet OR chamfer), keeping the solid side of the end face:
///
/// 1. **Mitered convex boss corner** (fillet only, when `r_self.is_some()`): if another selected
///    concave `PlanarPlanar` edge in `all_prepared` meets `end_pnt` with the same radius, shares
///    one face (`f1_fp` or `f2_fp`), and its other wall's outward normal satisfies
///    `dir_out · n_other > 0.05`, returns the exact wall-wall bisector miter plane.
/// 2. **Oblique outward-splayed or leaning-back planar end face**: returns `ConcaveEndClip::Plane`.
/// 3. **Curved end face** (e.g. `BSpline`, `Bezier`, `Cylinder`, `Cone`, `Sphere`, etc.) facing
///    outward along `dir_out` (`dir_out · n_end > 0.05`): returns `ConcaveEndClip::Curved` so the
///    tool is extended past the curved face and trimmed cleanly by its exact surface.
#[allow(clippy::too_many_arguments)]
fn concave_planar_end_clip(
    current_solid: &Shape,
    current_vol: f64,
    clf: &mut SolidClassifier,
    all_prepared: &[PreparedSpec],
    self_idx: usize,
    end_pnt: &Pnt,
    dir_out: &Vec3,
    n1: &Vec3,
    n2: &Vec3,
    w1: &Vec3,
    w2: &Vec3,
    d1: f64,
    d2: f64,
    r_self: Option<f64>,
    f1_fp: &FaceFingerprint,
    f2_fp: &FaceFingerprint,
) -> Option<ConcaveEndClip> {
    // 1. Check for a mating selected concave PlanarPlanar edge around a convex boss corner.
    let mut another_selected_at_end = false;
    for (j, other) in all_prepared.iter().enumerate() {
        if j == self_idx {
            continue;
        }
        if let PreparedGeom::PlanarPlanar { p0: op0, p1: op1, .. } = &other.geom {
            if op0.distance(end_pnt) < 1e-4 || op1.distance(end_pnt) < 1e-4 {
                another_selected_at_end = true;
            }
        }
        let Some(r_s) = r_self else {
            continue;
        };
        let (
            OpParams::Fillet { r1: r_other, variable: false, .. },
            PreparedGeom::PlanarPlanar {
                p0: op0,
                p1: op1,
                n1: on1,
                n2: on2,
                f1_fp: of1,
                f2_fp: of2,
                is_convex: false,
                ..
            },
        ) = (&other.op, &other.geom)
        else {
            continue;
        };
        if (r_other - r_s).abs() > 1e-6 {
            continue;
        }
        if op0.distance(end_pnt) > 1e-4 && op1.distance(end_pnt) > 1e-4 {
            continue;
        }
        // Identify the shared face (same-side outward normal!) and the two distinct wall normals `(n_self, n_other)`.
        let walls = if f1_fp.matches(of1) && n1.dot(on1) > 1.0 - 1e-4 && !f2_fp.matches(of2) {
            Some((*n2, *on2))
        } else if f1_fp.matches(of2) && n1.dot(on2) > 1.0 - 1e-4 && !f2_fp.matches(of1) {
            Some((*n2, *on1))
        } else if f2_fp.matches(of1) && n2.dot(on1) > 1.0 - 1e-4 && !f1_fp.matches(of2) {
            Some((*n1, *on2))
        } else if f2_fp.matches(of2) && n2.dot(on2) > 1.0 - 1e-4 && !f1_fp.matches(of1) {
            Some((*n1, *on1))
        } else {
            None
        };
        if let Some((n_self, n_other)) = walls {
            if dir_out.dot(&n_other) > 0.05 && n_self.dot(&n_other) < 1.0 - 1e-5 {
                if let Ok(n_bis) = n_other.subtracted(&n_self).normalized() {
                    if dir_out.dot(&n_bis) > 0.05 {
                        return Some(ConcaveEndClip::Plane {
                            pt: *end_pnt,
                            n_out: n_bis,
                        });
                    }
                }
            }
        }
    }

    // 2. Check for an oblique outward-splayed or leaning-back planar or curved end face.
    let vol_sign = if current_vol >= 0.0 { 1.0 } else { -1.0 };
    let mut best: Option<(f64, Vec3)> = None;
    let mut trim: Option<(f64, Vec3)> = None;
    let mut curved_best: Option<(f64, ConcaveEndClip)> = None;
    let mut blind_ext_best: f64 = 0.0;
    let mut ex_f = occt_topo::Explorer::find(current_solid, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(face) = to_face(&f_sh) else { continue };
        let fp = FaceFingerprint::from_face(&face);
        if fp.matches(f1_fp) || fp.matches(f2_fp) {
            continue;
        }
        let mut touches = false;
        let mut ex_v = occt_topo::Explorer::find(&f_sh, ShapeEnum::Vertex);
        while ex_v.more() {
            if let Ok(v) = occt_topo::topods::vertex(ex_v.current()) {
                if brep_tool::pnt(&v).distance(end_pnt) < 1e-4 {
                    touches = true;
                    break;
                }
            }
            ex_v.next();
        }
        if !touches {
            continue;
        }
        if let (Some(hs), loc) = brep_tool::surface(&face) {
            let hs_w = if loc.is_identity() {
                hs
            } else if let Ok(s) = hs.transformed(loc.transformation()) {
                Arc::new(s)
            } else {
                continue;
            };
            let s_ori = if f_sh.orientation() == Orientation::Reversed {
                -1.0
            } else {
                1.0
            };
            if let Surface::Plane(pl) = hs_w.as_ref() {
                // A left-handed plane (a mirrored face's) faces against its axis.
                let handed = if pl.position().direct() { 1.0 } else { -1.0 };
                let n_end = Vec3::from_dir(pl.position().direction())
                    .scaled(handed * s_ori * vol_sign);
                let denom = dir_out.dot(&n_end);
                if denom > 0.05 {
                    let s1 = -d1 * w1.dot(&n_end) / denom;
                    let s2 = -d2 * w2.dot(&n_end) / denom;
                    let sr = s1.max(s2);
                    if sr > 1e-4 {
                        if best.is_none_or(|(bs, _)| sr > bs) {
                            best = Some((sr, n_end));
                        }
                    } else if trim.is_none_or(|(bs, _)| sr > bs) {
                        trim = Some((sr, n_end));
                    }
                } else if denom < -0.05 && !another_selected_at_end {
                    // Blind planar wall angling back away from the edge (e.g., an obtuse corner
                    // chamfer at a pocket floor): extend the concave Fuse tool past `end_pnt`
                    // into the solid behind the wall so BOP Fuse fills cleanly up to the wall
                    // (and past a narrow chamfer up to the adjacent end wall).
                    let s1 = -d1 * w1.dot(&n_end) / denom;
                    let s2 = -d2 * w2.dot(&n_end) / denom;
                    let s_max = s1.max(s2);
                    if s_max > 1e-4 {
                        let emb = (d1.min(d2) * 0.2).clamp(0.02, 0.3);
                        let probes = [
                            *end_pnt,
                            end_pnt.translated(&w1.scaled(d1)),
                            end_pnt.translated(&w2.scaled(d2)),
                        ];
                        let mut cand = s_max + emb;
                        for _ in 0..8 {
                            if probes
                                .iter()
                                .all(|q| classify_pnt(clf, &q.translated(&dir_out.scaled(cand))) == State::In)
                            {
                                if cand > blind_ext_best {
                                    blind_ext_best = cand;
                                }
                                break;
                            }
                            cand = 0.5 * (cand + s_max);
                        }
                    }
                }
            } else if !another_selected_at_end {
                if let Some((u0, v0)) =
                    project_pnt_on_surface(hs_w.as_ref(), Some(&face), None, None, end_pnt)
                {
                    if let Ok(d1s) = hs_w.d1(u0, v0) {
                        if let Ok(ng) = d1s.d1u.crossed(&d1s.d1v).normalized() {
                            let n_end = ng.scaled(s_ori * vol_sign);
                            let denom = dir_out.dot(&n_end);
                            if denom > 0.05 {
                                let emb = (d1.min(d2) * 0.35).clamp(0.05, 0.75);
                                let probes = [
                                    *end_pnt,
                                    end_pnt.translated(&w1.scaled(d1)),
                                    end_pnt.translated(&w2.scaled(d2)),
                                    end_pnt.translated(&w1.scaled(d1).added(&w2.scaled(d2))),
                                    end_pnt.translated(&w1.scaled(d1).added(&n1.scaled(-emb))),
                                    end_pnt.translated(&w2.scaled(d2).added(&n2.scaled(-emb))),
                                    end_pnt.translated(&n1.scaled(-emb).added(&n2.scaled(-emb))),
                                    end_pnt.translated(&w1.scaled(0.5 * d1).added(&w2.scaled(0.5 * d2))),
                                ];
                                let mut s_max = 0.0_f64;
                                let mut s_min = 0.0_f64;
                                let mut u_min = u0;
                                let mut u_max = u0;
                                let mut v_min = v0;
                                let mut v_max = v0;
                                let mut hits = 0usize;
                                for q in &probes {
                                    let s_init = -Vec3::from_points(end_pnt, q).dot(&n_end) / denom;
                                    if let Some((uh, vh, sh)) = ray_intersect_surface(
                                        hs_w.as_ref(),
                                        q,
                                        dir_out,
                                        u0,
                                        v0,
                                        s_init,
                                    ) {
                                        s_max = s_max.max(sh);
                                        s_min = s_min.min(sh);
                                        u_min = u_min.min(uh);
                                        u_max = u_max.max(uh);
                                        v_min = v_min.min(vh);
                                        v_max = v_max.max(vh);
                                        hits += 1;
                                    }
                                }
                                if hits >= 4 {
                                    let (su0, su1, sv0, sv1) = hs_w.bounds();
                                    let du = (u_max - u_min).max(1e-3);
                                    let dv = (v_max - v_min).max(1e-3);
                                    let pad_u = du * 0.5;
                                    let pad_v = dv * 0.5;
                                    let (mut ul, mut uh) = (u_min - pad_u, u_max + pad_u);
                                    let (mut vl, mut vh) = (v_min - pad_v, v_max + pad_v);
                                    if !hs_w.is_u_periodic() && su0 > -1e6 && su1 < 1e6 {
                                        ul = ul.max(su0);
                                        uh = uh.min(su1);
                                    }
                                    if !hs_w.is_v_periodic() && sv0 > -1e6 && sv1 < 1e6 {
                                        vl = vl.max(sv0);
                                        vh = vh.min(sv1);
                                    }
                                    if uh > ul + 1e-6 && vh > vl + 1e-6 {
                                        let ok_out = s_max <= 1e-4
                                            || classify_pnt(
                                                clf,
                                                &end_pnt.translated(&dir_out.scaled(s_max + 0.05)),
                                            ) == State::Out;
                                        if ok_out
                                            && curved_best.as_ref().is_none_or(|(bs, _)| s_max > *bs)
                                        {
                                            curved_best = Some((
                                                s_max,
                                                ConcaveEndClip::Curved {
                                                    surf: hs_w,
                                                    dir_out: *dir_out,
                                                    s_max,
                                                    s_min,
                                                    uv_box: (ul, uh, vl, vh),
                                                },
                                            ));
                                        }
                                    }
                                }
                            } else if denom < -0.05 {
                                // Blind floor/wall face facing BACK along the edge: extend the
                                // concave Fuse tool into the floor so it embeds cleanly with no gap.
                                let probes = [
                                    *end_pnt,
                                    end_pnt.translated(&w1.scaled(d1)),
                                    end_pnt.translated(&w2.scaled(d2)),
                                    end_pnt.translated(&w1.scaled(d1).added(&w2.scaled(d2))),
                                ];
                                let mut s_max = 0.0_f64;
                                for q in &probes {
                                    let s_init = -Vec3::from_points(end_pnt, q).dot(&n_end) / denom;
                                    if let Some((_, _, sh)) = ray_intersect_surface(
                                        hs_w.as_ref(),
                                        q,
                                        dir_out,
                                        u0,
                                        v0,
                                        s_init,
                                    ) {
                                        s_max = s_max.max(sh);
                                    }
                                }
                                if s_max > 1e-4 {
                                    let emb = (d1.min(d2) * 0.2).clamp(0.02, 0.3);
                                    let mut cand = s_max + emb;
                                    let p_mid = end_pnt
                                        .translated(&w1.scaled(0.5 * d1))
                                        .translated(&w2.scaled(0.5 * d2));
                                    for _ in 0..8 {
                                        if classify_pnt(clf, &p_mid.translated(&dir_out.scaled(cand)))
                                            == State::In
                                        {
                                            if cand > blind_ext_best {
                                                blind_ext_best = cand;
                                            }
                                            break;
                                        }
                                        cand = 0.5 * (cand + s_max);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    if let Some((sr, n_end)) = best {
        let b_out = n1.added(n2).normalized().unwrap_or(*n1);
        let tiny_out = (d1.min(d2) * 0.05).clamp(1e-3, 0.05);
        let probe = end_pnt
            .translated(&dir_out.scaled(sr + 0.05))
            .translated(&b_out.scaled(tiny_out));
        if classify_pnt(clf, &probe) == State::Out {
            return Some(ConcaveEndClip::Plane {
                pt: *end_pnt,
                n_out: n_end,
            });
        }
        return None;
    }
    if let Some((_, c)) = curved_best {
        return Some(c);
    }
    if blind_ext_best > 1e-4 {
        return Some(ConcaveEndClip::BlindExtend { ext: blind_ext_best });
    }
    // 3. An end face leaning back over the blend (OCCT's intersection at end,
    //    ChFi3d_Builder::PerformIntersectionAtEnd): the blend stops where it meets that face's
    //    plane, short of the end vertex, so the face's plane bounds it.
    trim.map(|(_, n_end)| ConcaveEndClip::Plane {
        pt: *end_pnt,
        n_out: n_end,
    })
}

/// A chain's end point and the direction on out of it, along its spine.
fn chain_end_point_dir(seg: &RollingBallSegment, at_start: bool) -> Option<(Pnt, Vec3)> {
    let (Some(c), u0, u1) = brep_tool::curve_transformed(&seg.edge).ok()? else {
        return None;
    };
    let t = if at_start != seg.reversed { u0 } else { u1 };
    let d1 = occt_geom::GeomCurve::d1(c.as_ref(), t).ok()?;
    let mut tan = d1.d1.normalized().ok()?;
    if seg.reversed {
        tan = tan.reversed();
    }
    Some((d1.p, if at_start { tan.reversed() } else { tan }))
}

/// The plane of the face an open concave rolling-ball chain runs into at its start
/// (`at_start`) or end: the one face of `current_solid` other than the end segment's two faces
/// that touches the chain's end vertex, when it is planar and faces on along the chain
/// (`dir_out · n_end > 0.05`). The blend is carried past the vertex and bounded by that plane, as
/// OCCT intersects a blend with the face at its end (ChFi3d_Builder::PerformIntersectionAtEnd).
///
/// `None` when another selected edge ends at that vertex too (the two blends meet there and bound
/// each other), when more than one other face touches it, or when that face is not a plane.
fn concave_chain_end_plane(
    current_solid: &Shape,
    current_vol: f64,
    seg: &RollingBallSegment,
    at_start: bool,
    all_prepared: &[PreparedSpec],
    chain_specs: &[usize],
) -> Option<ConcaveEndPlane> {
    let (end_pnt, dir_out) = chain_end_point_dir(seg, at_start)?;
    let tol = 1e-4;
    let touches = |sh: &Shape| {
        let mut ex_v = occt_topo::Explorer::find(sh, ShapeEnum::Vertex);
        while ex_v.more() {
            if let Ok(v) = occt_topo::topods::vertex(ex_v.current()) {
                if brep_tool::pnt(&v).distance(&end_pnt) < tol {
                    return true;
                }
            }
            ex_v.next();
        }
        false
    };
    for (j, other) in all_prepared.iter().enumerate() {
        if chain_specs.contains(&j) {
            continue;
        }
        if touches(other.orig_edge.as_shape()) {
            return None;
        }
    }
    let vol_sign = if current_vol >= 0.0 { 1.0 } else { -1.0 };
    let mut found: Option<ConcaveEndPlane> = None;
    let mut ex_f = occt_topo::Explorer::find(current_solid, ShapeEnum::Face);
    let mut seen: Vec<Shape> = Vec::new();
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        if f_sh.is_same(seg.f1.as_shape()) || f_sh.is_same(seg.f2.as_shape()) {
            continue;
        }
        if seen.iter().any(|o| o.is_same(&f_sh)) {
            continue;
        }
        seen.push(f_sh.clone());
        if !touches(&f_sh) {
            continue;
        }
        if found.is_some() {
            return None;
        }
        let face = to_face(&f_sh).ok()?;
        let (Some(hs), loc) = brep_tool::surface(&face) else { return None };
        let hs_w = if loc.is_identity() { hs } else { Arc::new(hs.transformed(loc.transformation()).ok()?) };
        let Surface::Plane(pl) = hs_w.as_ref() else { return None };
        let s_ori = if f_sh.orientation() == Orientation::Reversed { -1.0 } else { 1.0 };
        // A left-handed plane (a mirrored face's) faces against its axis.
        let handed = if pl.position().direct() { 1.0 } else { -1.0 };
        let n_end = Vec3::from_dir(pl.position().direction()).scaled(handed * s_ori * vol_sign);
        if dir_out.dot(&n_end) <= 0.05 {
            return None;
        }
        found = Some(ConcaveEndPlane { pt: end_pnt, n_out: n_end });
    }
    found
}

/// A cylindrical wall at a concave blend's end that hollows into the part (a notch's curved wall)
/// and stands on one of the blend's faces, across the blend's contact line on that face. The
/// contact line runs off that face over the wall's foot, so the blend is bounded by the wall's
/// cylinder, as OCCT bounds a blend that meets a face at its end
/// (ChFi3d_Builder::PerformIntersectionAtEnd): the blend keeps out of the cylinder.
#[derive(Clone, Copy)]
struct CylinderEndClip {
    axis: Lin,
    radius: f64,
}

impl CylinderEndClip {
    fn contains(&self, p: &Pnt) -> bool {
        self.axis.distance(p) < self.radius - precision::confusion()
    }
}

#[allow(clippy::too_many_arguments)]
fn cylinder_end_clip(
    current_solid: &Shape,
    current_vol: f64,
    end_pnt: &Pnt,
    n1: &Vec3,
    n2: &Vec3,
    w1: &Vec3,
    w2: &Vec3,
    d1: f64,
    d2: f64,
    f1_fp: &FaceFingerprint,
    f2_fp: &FaceFingerprint,
    is_convex: bool,
) -> Option<CylinderEndClip> {
    let vol_sign = if current_vol >= 0.0 { 1.0 } else { -1.0 };
    let mut ex_f = occt_topo::Explorer::find(current_solid, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(face) = to_face(&f_sh) else { continue };
        let fp = FaceFingerprint::from_face(&face);
        if fp.matches(f1_fp) || fp.matches(f2_fp) {
            continue;
        }
        let mut touches = false;
        let mut ex_v = occt_topo::Explorer::find(&f_sh, ShapeEnum::Vertex);
        while ex_v.more() {
            if let Ok(v) = occt_topo::topods::vertex(ex_v.current()) {
                if brep_tool::pnt(&v).distance(end_pnt) < 1e-4 {
                    touches = true;
                    break;
                }
            }
            ex_v.next();
        }
        if !touches {
            continue;
        }
        let (Some(hs), loc) = brep_tool::surface(&face) else { continue };
        let hs_w = if loc.is_identity() {
            hs
        } else if let Ok(s) = hs.transformed(loc.transformation()) {
            Arc::new(s)
        } else {
            continue;
        };
        let Surface::Cylinder(cyl) = hs_w.as_ref() else { continue };
        let pos = cyl.position();
        // The surface's own normal points away from the axis on a right-handed frame.
        // - For concave rounds (`!is_convex`): clip against hollow cylinders (air inside, solid outside).
        // - For convex rounds (`is_convex`): clip against convex cylinders (solid inside, air outside),
        //   e.g. an earlier convex fillet ending at a re-entrant pocket corner.
        let handed = if pos.direct() { 1.0 } else { -1.0 };
        let s_ori = if f_sh.orientation() == Orientation::Reversed { -1.0 } else { 1.0 };
        let solid_inside_cyl = handed * s_ori * vol_sign > 0.0;
        if solid_inside_cyl != is_convex {
            continue;
        }
        let a = Vec3::from_dir(pos.direction());
        let (w, d) = if a.dot(n1).abs() > 1.0 - 1e-9 {
            (w1, d1)
        } else if a.dot(n2).abs() > 1.0 - 1e-9 {
            (w2, d2)
        } else {
            continue;
        };
        let clip = CylinderEndClip {
            axis: Lin::from_pnt_dir(*pos.location(), *pos.direction()),
            radius: cyl.radius(),
        };
        if clip.contains(&end_pnt.translated(&w.scaled(d))) {
            return Some(clip);
        }
    }
    None
}

/// Cut a cylinder end clip out of a tool solid and its tracked blend faces, near `end_pnt`.
fn clip_tool_by_cylinder(
    tool: Shape,
    blend_faces: Vec<Shape>,
    clip: &CylinderEndClip,
    end_pnt: &Pnt,
    span: f64,
) -> Result<(Shape, Vec<Shape>)> {
    let h = span.max(1.0) * 4.0;
    let along = Vec3::from_dir(clip.axis.direction());
    let foot = clip.axis.location().translated(
        &along.scaled(Vec3::from_points(clip.axis.location(), end_pnt).dot(&along) - 0.5 * h),
    );
    let axes = Ax2::from_pnt_dir(foot, *clip.axis.direction());
    let cyl = occt_prim::api::MakeOneAxis::cylinder_axes(axes, clip.radius, h)
        .solid()
        .map_err(|e| Error::Message(e.to_string()))?
        .into_shape();
    let bop = Cut::new(tool, cyl);
    if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
        return Err(Error::NotDone("cylinder clip failed on concave fillet tool"));
    }
    let clipped = unwrap_single_solid(bop.shape().clone())?;
    let mut out_blends = Vec::new();
    for bf in &blend_faces {
        let m = bop.modified(bf);
        if !m.is_empty() {
            out_blends.extend(m.iter().cloned());
        } else if !bop.is_deleted(bf) {
            out_blends.push(bf.clone());
        }
    }
    Ok((clipped, out_blends))
}

/// Clip a concave tool solid by removing the portion on the `+dir_out` (outside) side of a
/// curved end surface `surf`.
#[allow(clippy::too_many_arguments)]
fn clip_tool_by_curved_end_surface(
    tool: Shape,
    blend_faces: Vec<Shape>,
    surf: &Arc<Surface>,
    dir_out: &Vec3,
    s_max: f64,
    s_min: f64,
    uv_box: (f64, f64, f64, f64),
    span: f64,
) -> Result<(Shape, Vec<Shape>)> {
    let (ul, uh, vl, vh) = uv_box;
    let cap_face = occt_brepbuilder::MakeFace::surface_bounds(surf, ul, uh, vl, vh, 1e-6)?
        .face_result()?
        .clone();
    let h = (s_max - s_min).abs() + span.max(10.0) * 2.0;
    let mut clip_prism = MakePrism::new(cap_face.as_shape(), &dir_out.scaled(h), true, true)
        .map_err(|e| Error::Message(e.to_string()))?
        .shape;
    if shape_volume(&clip_prism) < 0.0 {
        clip_prism = clip_prism.reversed();
    }
    let bop = Cut::new(tool, clip_prism);
    if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
        return Err(Error::NotDone("curved end-surface clip failed on concave tool"));
    }
    let clipped = unwrap_single_solid(bop.shape().clone())?;
    let mut out_blends = Vec::new();
    for bf in &blend_faces {
        let m = bop.modified(bf);
        if !m.is_empty() {
            out_blends.extend(m.iter().cloned());
        } else if !bop.is_deleted(bf) {
            out_blends.push(bf.clone());
        }
    }
    Ok((clipped, out_blends))
}

/// Clip a tool solid and its tracked blend faces to the half-space `n_out · (x - pt) <= 0`.
fn clip_tool_by_halfspace(
    tool: Shape,
    blend_faces: Vec<Shape>,
    pt: &Pnt,
    n_out: &Vec3,
    span: f64,
) -> Result<(Shape, Vec<Shape>)> {
    let tagged = blend_faces.into_iter().map(|bf| ((), bf)).collect();
    let (clipped, out) = clip_tagged_tool_by_halfspace(tool, tagged, pt, n_out, span)?;
    Ok((clipped, out.into_iter().map(|(_, bf)| bf).collect()))
}

/// [`clip_tool_by_halfspace`] keeping each blend face's tag (its spec) on what is left of it.
fn clip_tagged_tool_by_halfspace<T: Copy>(
    tool: Shape,
    blend_faces: Vec<(T, Shape)>,
    pt: &Pnt,
    n_out: &Vec3,
    span: f64,
) -> Result<(Shape, Vec<(T, Shape)>)> {
    let n_keep = Dir::from_vec(n_out.reversed())?;
    let axes = Ax2::from_pnt_dir(*pt, n_keep);
    let vx = axes.x_direction();
    let vy = axes.y_direction();
    let half_w = span.max(20.0) * 4.0;
    let depth = half_w * 2.0;
    let corner = Pnt::new(
        pt.x() - half_w * (vx.x() + vy.x()),
        pt.y() - half_w * (vx.y() + vy.y()),
        pt.z() - half_w * (vx.z() + vy.z()),
    );
    let hs_box = MakeBox::from_axes(Ax2::new(corner, n_keep, *vx)?, 2.0 * half_w, 2.0 * half_w, depth)
        .solid()
        .map_err(|e| Error::Message(e.to_string()))?
        .into_shape();
    let bop = Common::new(tool, hs_box);
    if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
        return Err(Error::NotDone("half-space clip failed on concave fillet tool"));
    }
    let clipped = unwrap_single_solid(bop.shape().clone())?;
    let mut out_blends = Vec::new();
    for (tag, bf) in &blend_faces {
        let m = bop.modified(bf);
        if !m.is_empty() {
            out_blends.extend(m.iter().map(|x| (*tag, x.clone())));
        } else if !bop.is_deleted(bf) {
            out_blends.push((*tag, bf.clone()));
        }
    }
    Ok((clipped, out_blends))
}

/// Build the analytical tool solid (`Shape`) and its blend face(s) (`Vec<Shape>`) for a single step.
/// `current_vol` is the signed volume of `current_solid` (the caller has it already; recomputing it for each
/// end's orientation test cost a full volume integration each time).
fn build_step_tool(
    current_solid: &Shape,
    current_vol: f64,
    clf: &mut SolidClassifier,
    all_prepared: &[PreparedSpec],
    spec_idx: usize,
) -> Result<(Shape, Vec<Shape>, bool)> {
    let spec = &all_prepared[spec_idx];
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
            swallowed_tiny_face,
        } => {
            if !*swallowed_tiny_face && !has_matching_line_edge(current_solid, p0, u_e, *len) {
                return Err(Error::NotDone("edge no longer present on solid"));
            }

            let ndot = n1.dot(n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
            let theta = PI - ndot.acos();
            let half = 0.5 * theta;
            let sin_h = half.sin();
            let tan_h = half.tan();

            // Handle variable-radius planar-planar fillet (`r1 != r2`).
            if let OpParams::Fillet { r1, r2, variable: true, envelope, .. } = &spec.op {
                if !r1.is_finite() || !r2.is_finite() || *r1 <= 1e-9 || *r2 <= 1e-9 {
                    return Err(Error::Domain("variable fillet radii must be positive"));
                }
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
                let ue_v = Vec3::from_dir(u_e);
                let sample_pairs = [
                    (p0.translated(&ue_v.scaled(0.05 * len)), r1 + 0.05 * (r2 - r1)),
                    (p0.translated(&ue_v.scaled(0.5 * len)), 0.5 * (r1 + r2)),
                    (p0.translated(&ue_v.scaled(0.95 * len)), r1 + 0.95 * (r2 - r1)),
                ];
                let mut t1_ok = false;
                let mut t2_ok = false;
                for (anc, rv) in &sample_pairs {
                    let tv = rv / tan_h;
                    let tiny_in = (tv * 0.02).clamp(1e-4, 0.02);
                    let p_t1 = anc.translated(&w1.scaled(tv)).translated(&n1.scaled(-tiny_in));
                    let p_t2 = anc.translated(&w2.scaled(tv)).translated(&n2.scaled(-tiny_in));
                    if matches!(classify_pnt(clf, &p_t1), State::In | State::On) {
                        t1_ok = true;
                    }
                    if matches!(classify_pnt(clf, &p_t2), State::In | State::On) {
                        t2_ok = true;
                    }
                }
                if !t1_ok || !t2_ok {
                    return Err(Error::RadiusTooBig(
                        "variable fillet setback exceeds adjacent face extent",
                    ));
                }

                let max_t = r1.max(*r2) / tan_h;
                let min_t = r1.min(*r2) / tan_h;
                let b_out = n1.added(n2).normalized()?;
                let b_in = b_out.reversed();
                let (ext0, ext1) = if *is_convex {
                    let e0 = safe_convex_end_extension(clf, p0, &ue_v.reversed(), &b_in, r1 / tan_h, *len);
                    let e1 = safe_convex_end_extension(clf, p1, &ue_v, &b_in, r2 / tan_h, *len);
                    (e0, e1)
                } else {
                    (0.0, 0.0)
                };
                let margin = if *is_convex {
                    (min_t * 0.25).clamp(1e-2, 0.5) * sin_h
                } else {
                    let max_emb = (min_t * 0.25).clamp(1e-2, 0.5) * sin_h;
                    let anchors: Vec<Pnt> = sample_pairs.iter().map(|(a, _)| *a).collect();
                    safe_concave_embed(clf, &anchors, n1, n2, &w1, &w2, max_t, max_t, sin_h, max_emb)
                };
                let (tool, bf_opt) = build_var_rad_planar_tool(
                    p0, u_e, *len, n1, n2, *is_convex, *r1, *r2, ext0, ext1, margin, *envelope,
                )?;
                return Ok((tool, bf_opt.into_iter().collect(), *is_convex));
            }

            let (is_fillet, d1, d2) = match &spec.op {
                OpParams::Fillet { r1: r, .. } => {
                    if !r.is_finite() || *r <= 1e-9 {
                        return Err(Error::Domain("fillet radius must be positive"));
                    }
                    let t = *r / tan_h;
                    (true, t, t)
                }
                OpParams::Chamfer { method, d1, d2, angle, ref_face_fp, .. } => {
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

            let ue_v = Vec3::from_dir(u_e);
            let const_op = matches!(
                &spec.op,
                OpParams::Fillet { variable: false, .. } | OpParams::Chamfer { section: None, .. }
            );
            let cyl_clip = |end: &Pnt| {
                const_op
                    .then(|| {
                        cylinder_end_clip(
                            current_solid, current_vol, end, n1, n2, &w1, &w2, d1, d2, f1_fp,
                            f2_fp, *is_convex,
                        )
                    })
                    .flatten()
            };
            let (cyl0, cyl1) = (cyl_clip(p0), cyl_clip(p1));
            let in_cyl_clip =
                |p: &Pnt| cyl0.iter().chain(cyl1.iter()).any(|c| c.contains(p));

            // Validate setback doesn't wildly overshoot the adjacent faces. A contact point the
            // end's cylinder clip cuts away is bounded by that clip, not by the face.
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
                if in_cyl_clip(&p_t1) || matches!(classify_pnt(clf, &p_t1), State::In | State::On) {
                    t1_ok = true;
                }
                if in_cyl_clip(&p_t2) || matches!(classify_pnt(clf, &p_t2), State::In | State::On) {
                    t2_ok = true;
                }
            }

            let section_net = section_net_for(&spec.op, f1_fp, f2_fp, theta)?;

            // Detect rolling over a smooth tangent edge on F1 or F2 onto an earlier parallel
            // cylindrical round (either same-convexity trim or opposite-convexity tangent roll).
            let mut roll_onto_cyl: Option<(usize, f64, Pnt, Pnt, Pnt, Vec3, f64, f64)> = None;
            if !*swallowed_tiny_face && is_fillet && section_net.is_none() {
                if let OpParams::Fillet { r1: r_fil, variable: false, .. } = &spec.op {
                    let mut ef_cyl: IndexedDataMapOfShape<Vec<Shape>> = IndexedDataMapOfShape::new();
                    top_exp::map_shapes_and_ancestors(
                        current_solid,
                        ShapeEnum::Edge,
                        ShapeEnum::Face,
                        &mut ef_cyl,
                    );
                    for (side, f_s_fp, n_s, w_s, n_k, w_k, d_s) in [
                        (1usize, f1_fp, n1, &w1, n2, &w2, d1),
                        (2usize, f2_fp, n2, &w2, n1, &w1, d2),
                    ] {
                        if let Some(hit) = detect_planar_earlier_cyl_round(
                            current_solid,
                            current_vol,
                            clf,
                            &ef_cyl,
                            p0,
                            u_e,
                            *len,
                            f_s_fp,
                            side,
                            n_s,
                            w_s,
                            n_k,
                            w_k,
                            d_s,
                            *r_fil,
                            *is_convex,
                        ) {
                            match hit {
                                EarlierCylOnShortFace::SameConvexityTrim => {
                                    if side == 1 {
                                        t1_ok = true;
                                    } else {
                                        t2_ok = true;
                                    }
                                }
                                EarlierCylOnShortFace::OppositeConvexityRoll {
                                    short_side,
                                    s_keep,
                                    t_keep_p0,
                                    t_cyl_p0,
                                    c_ball_p0,
                                    n_cyl_out,
                                    r_prev,
                                    probe_u,
                                } => {
                                    roll_onto_cyl = Some((
                                        short_side, s_keep, t_keep_p0, t_cyl_p0, c_ball_p0,
                                        n_cyl_out, r_prev, probe_u,
                                    ));
                                    t1_ok = true;
                                    t2_ok = true;
                                    break;
                                }
                            }
                        }
                    }
                }
            }

            // Detect sharp rim-riding (`SurfRst`) for constant-radius standard fillets:
            // - Concave + outer drop-off (`!t1_ok` or `!t2_ok`), OR
            // - Convex + inner rising wall (checked even when `t1_ok && t2_ok` because `p_t` can
            //   land inside the rising wall!).
            let mut rim_ride: Option<(usize, f64, f64, Vec3)> = None;
            if roll_onto_cyl.is_none()
                && !*swallowed_tiny_face
                && is_fillet
                && section_net.is_none()
                && (*is_convex || !t1_ok || !t2_ok)
            {
                let r_fil = match &spec.op {
                    OpParams::Fillet { r1: r, .. } => *r,
                    _ => 0.0,
                };
                let mut ef_map: IndexedDataMapOfShape<Vec<Shape>> = IndexedDataMapOfShape::new();
                top_exp::map_shapes_and_ancestors(
                    current_solid,
                    ShapeEnum::Edge,
                    ShapeEnum::Face,
                    &mut ef_map,
                );
                let rim1 = if *is_convex || !t1_ok {
                    detect_planar_sharp_rim(
                        current_solid,
                        current_vol,
                        &ef_map,
                        all_prepared,
                        spec_idx,
                        p0,
                        u_e,
                        *len,
                        f1_fp,
                        n1,
                        &w1,
                        d1,
                        *is_convex,
                    )
                } else {
                    None
                };
                let rim2 = if *is_convex || !t2_ok {
                    detect_planar_sharp_rim(
                        current_solid,
                        current_vol,
                        &ef_map,
                        all_prepared,
                        spec_idx,
                        p0,
                        u_e,
                        *len,
                        f2_fp,
                        n2,
                        &w2,
                        d2,
                        *is_convex,
                    )
                } else {
                    None
                };
                if let Some((short_side, w_rim, wall_dir)) = match (rim1, rim2) {
                    (Some((w, wd)), None) => Some((1usize, w, wd)),
                    (None, Some((w, wd))) => Some((2usize, w, wd)),
                    _ => None,
                } {
                    // Build local 2D frame to compute `s_keep` and verify `T_keep` lies on `F_keep`.
                    let x_tmp = *n1;
                    let y_tmp = u_e.reversed();
                    let y_v_tmp = Vec3::from_dir(&y_tmp).crossed(&x_tmp).normalized()?;
                    let to2 = |v: &Vec3| (v.dot(&x_tmp), v.dot(&y_v_tmp));
                    let (n_k2, w_s2, w_k2, n_k3, w_k3) = if short_side == 1 {
                        (to2(n2), to2(&w1), to2(&w2), n2, &w2)
                    } else {
                        (to2(n1), to2(&w2), to2(&w1), n1, &w1)
                    };
                    if let Ok((s_keep, _, _, _, _)) =
                        rim_riding_tangency_2d((0.0, 0.0), n_k2, w_s2, w_k2, *is_convex, r_fil, w_rim)
                    {
                        let tiny_k = (s_keep * 0.02).clamp(1e-4, 0.02);
                        let mut keep_ok = false;
                        for &anc in &anchors {
                            let p_k_in = anc.translated(&w_k3.scaled(s_keep)).translated(&n_k3.scaled(-tiny_k));
                            let in_ok = in_cyl_clip(&p_k_in)
                                || matches!(classify_pnt(clf, &p_k_in), State::In | State::On);
                            let out_ok = if *is_convex {
                                let p_k_out = anc
                                    .translated(&w_k3.scaled(s_keep))
                                    .translated(&n_k3.scaled(tiny_k));
                                classify_pnt(clf, &p_k_out) == State::Out
                            } else {
                                true
                            };
                            if in_ok && out_ok {
                                keep_ok = true;
                                break;
                            }
                        }
                        if keep_ok {
                            rim_ride = Some((short_side, w_rim, s_keep, wall_dir));
                            t1_ok = true;
                            t2_ok = true;
                        }
                    }
                }
            }

            if is_fillet && section_net.is_none() && rim_ride.is_none() && roll_onto_cyl.is_none() {
                if let OpParams::Fillet { r1: r_fil, variable: false, .. } = &spec.op {
                    if let Some(res) = try_build_planar_oblique_cyl_roll_tool(
                        current_solid,
                        current_vol,
                        clf,
                        all_prepared,
                        spec_idx,
                        p0,
                        p1,
                        u_e,
                        *len,
                        n1,
                        n2,
                        &w1,
                        &w2,
                        d1,
                        d2,
                        *r_fil,
                        f1_fp,
                        f2_fp,
                        *is_convex,
                    )? {
                        return Ok(res);
                    }
                    if let Some(res) = try_build_planar_curved_rim_riding_tool(
                        current_solid,
                        current_vol,
                        clf,
                        p0,
                        p1,
                        u_e,
                        *len,
                        n1,
                        n2,
                        &w1,
                        &w2,
                        d1,
                        d2,
                        *r_fil,
                        f1_fp,
                        f2_fp,
                        *is_convex,
                    )? {
                        return Ok(res);
                    }
                }
            }

            if !t1_ok || !t2_ok {
                return Err(Error::RadiusTooBig(
                    "fillet/chamfer setback exceeds adjacent face extent",
                ));
            }

            let (eff_d1, eff_d2) = match (roll_onto_cyl, rim_ride) {
                (Some((1, s_keep, ..)), _) => (d1, s_keep),
                (Some((2, s_keep, ..)), _) => (s_keep, d2),
                (_, Some((1, w_rim, s_keep, _))) => (w_rim, s_keep),
                (_, Some((2, w_rim, s_keep, _))) => (s_keep, w_rim),
                _ => (d1, d2),
            };
            let setback = eff_d1.max(eff_d2);
            let b_out = n1.added(n2).normalized()?;
            let b_in = b_out.reversed();

            let req_ext_for = |clip: &Option<ConcaveEndClip>, dir_out: &Vec3| -> f64 {
                match clip {
                    None => 0.0,
                    Some(ConcaveEndClip::Plane { n_out: nc, .. }) => {
                        let denom = dir_out.dot(nc);
                        if denom <= 0.05 {
                            return 0.0;
                        }
                        let s1 = -eff_d1 * w1.dot(nc) / denom;
                        let s2 = -eff_d2 * w2.dot(nc) / denom;
                        let s12 = -(eff_d1 * w1.dot(nc) + eff_d2 * w2.dot(nc)) / denom;
                        s1.max(s2).max(s12).max(0.0) + setback.max(1.0) * 0.5
                    }
                    Some(ConcaveEndClip::Curved { s_max, .. }) => {
                        s_max.max(0.0) + setback.max(1.0) * 0.5
                    }
                    Some(ConcaveEndClip::BlindExtend { ext }) => *ext,
                }
            };

            let (ext0, ext1, clip0, clip1) = if *is_convex {
                let c0 = convex_blind_end_clip(
                    current_solid,
                    current_vol,
                    all_prepared,
                    spec_idx,
                    p0,
                    &ue_v.reversed(),
                    n1,
                    n2,
                    &w1,
                    &w2,
                    eff_d1,
                    eff_d2,
                    f1_fp,
                    f2_fp,
                );
                let c1 = convex_blind_end_clip(
                    current_solid,
                    current_vol,
                    all_prepared,
                    spec_idx,
                    p1,
                    &ue_v,
                    n1,
                    n2,
                    &w1,
                    &w2,
                    eff_d1,
                    eff_d2,
                    f1_fp,
                    f2_fp,
                );
                refuse_rolled_corner(all_prepared, spec_idx, p0, &c0)?;
                refuse_rolled_corner(all_prepared, spec_idx, p1, &c1)?;
                let e0 = if c0.is_some() {
                    req_ext_for(&c0, &ue_v.reversed())
                } else if cyl0.is_some() {
                    0.0
                } else {
                    safe_convex_end_extension(clf, p0, &ue_v.reversed(), &b_in, setback, *len).max(
                        oblique_convex_end_extension(
                            current_solid,
                            current_vol,
                            clf,
                            p0,
                            &ue_v.reversed(),
                            &w1,
                            &w2,
                            eff_d1,
                            eff_d2,
                            f1_fp,
                            f2_fp,
                        ),
                    )
                };
                let e1 = if c1.is_some() {
                    req_ext_for(&c1, &ue_v)
                } else if cyl1.is_some() {
                    0.0
                } else {
                    safe_convex_end_extension(clf, p1, &ue_v, &b_in, setback, *len).max(
                        oblique_convex_end_extension(
                            current_solid,
                            current_vol,
                            clf,
                            p1,
                            &ue_v,
                            &w1,
                            &w2,
                            eff_d1,
                            eff_d2,
                            f1_fp,
                            f2_fp,
                        ),
                    )
                };
                (e0, e1, c0, c1)
            } else {
                let r_self_opt = match &spec.op {
                    OpParams::Fillet { r1: r_self, variable: false, .. } => Some(*r_self),
                    _ => None,
                };
                let c0 = concave_planar_end_clip(
                    current_solid,
                    current_vol,
                    clf,
                    all_prepared,
                    spec_idx,
                    p0,
                    &ue_v.reversed(),
                    n1,
                    n2,
                    &w1,
                    &w2,
                    eff_d1,
                    eff_d2,
                    r_self_opt,
                    f1_fp,
                    f2_fp,
                );
                let c1 = concave_planar_end_clip(
                    current_solid,
                    current_vol,
                    clf,
                    all_prepared,
                    spec_idx,
                    p1,
                    &ue_v,
                    n1,
                    n2,
                    &w1,
                    &w2,
                    eff_d1,
                    eff_d2,
                    r_self_opt,
                    f1_fp,
                    f2_fp,
                );
                (req_ext_for(&c0, &ue_v.reversed()), req_ext_for(&c1, &ue_v), c0, c1)
            };

            let margin = if let Some((
                short_side,
                _s_keep,
                t_keep_p0,
                t_cyl_p0,
                _c_ball_p0,
                n_cyl_out,
                r_prev,
                probe_u,
            )) = roll_onto_cyl
            {
                let n_k = if short_side == 1 { n2 } else { n1 };
                let r_fil = match &spec.op {
                    OpParams::Fillet { r1: r, .. } => *r,
                    _ => d1.min(d2),
                };
                let mut m = (r_fil.min(r_prev) * 0.25).clamp(1e-2, 0.35) * sin_h;
                let want = if *is_convex { State::Out } else { State::In };
                let s_m = if *is_convex { 1.0 } else { -1.0 };
                let shift = ue_v.scaled(probe_u);
                let anc_p = p0.translated(&shift);
                let tk_p = t_keep_p0.translated(&shift);
                let tc_p = t_cyl_p0.translated(&shift);
                for _ in 0..10 {
                    let b_k = tk_p.translated(&n_k.scaled(s_m * m));
                    let b_e = anc_p.translated(&b_out.scaled(s_m * m / sin_h));
                    let b_c = tc_p.translated(&n_cyl_out.scaled(s_m * m));
                    let mid_ec = Pnt::new(
                        0.5 * (b_e.x() + b_c.x()),
                        0.5 * (b_e.y() + b_c.y()),
                        0.5 * (b_e.z() + b_c.z()),
                    );
                    if classify_pnt(clf, &b_k) == want
                        && classify_pnt(clf, &b_e) == want
                        && classify_pnt(clf, &b_c) == want
                        && classify_pnt(clf, &mid_ec) == want
                    {
                        break;
                    }
                    m *= 0.5;
                    if m < 1e-3 {
                        break;
                    }
                }
                m.max(1e-3)
            } else if let Some((short_side, w_rim, s_keep, wall_dir)) = rim_ride {
                let (n_k, w_k, w_s) = if short_side == 1 {
                    (n2, &w2, &w1)
                } else {
                    (n1, &w1, &w2)
                };
                let mut m = (eff_d1.min(eff_d2) * 0.25).clamp(1e-2, 0.5) * sin_h;
                let want = if *is_convex { State::Out } else { State::In };
                let s_m = if *is_convex { 1.0 } else { -1.0 };
                for _ in 0..10 {
                    let mut ok = true;
                    for &anc in &anchors {
                        let b_k = anc.translated(&w_k.scaled(s_keep)).translated(&n_k.scaled(s_m * m));
                        let b_e = anc.translated(&b_out.scaled(s_m * m / sin_h));
                        let t_r = anc.translated(&w_s.scaled(w_rim));
                        let p_end_r = if *is_convex {
                            t_r.translated(&wall_dir.scaled(m))
                        } else {
                            t_r
                        };
                        let mid_er = Pnt::new(
                            0.5 * (b_e.x() + p_end_r.x()),
                            0.5 * (b_e.y() + p_end_r.y()),
                            0.5 * (b_e.z() + p_end_r.z()),
                        );
                        if classify_pnt(clf, &b_k) != want
                            || classify_pnt(clf, &b_e) != want
                            || classify_pnt(clf, &mid_er) != want
                        {
                            ok = false;
                            break;
                        }
                    }
                    if ok {
                        break;
                    }
                    m *= 0.5;
                    if m < 1e-3 {
                        break;
                    }
                }
                m.max(1e-3)
            } else if *is_convex {
                (d1.min(d2) * 0.25).clamp(1e-2, 0.5) * sin_h
            } else {
                let max_emb = (d1.min(d2) * 0.25).clamp(1e-2, 0.5) * sin_h;
                safe_concave_embed(clf, &anchors, n1, n2, &w1, &w2, d1, d2, sin_h, max_emb)
            };
            let chord_ext = (eff_d1.min(eff_d2) * 0.15).min(margin).max(1e-3);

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
                OpParams::Fillet { r1: r, .. } => *r,
                OpParams::Chamfer { .. } => d1,
            };

            let (face, blend_edge) = if let Some((
                short_side,
                _s_keep,
                t_keep_p0,
                t_cyl_p0,
                c_ball_p0,
                n_cyl_out,
                _r_prev,
                _probe_u,
            )) = roll_onto_cyl
            {
                let to_uv = |q: &Pnt| {
                    let v = Vec3::from_points(p0, q);
                    (v.dot(&x_v), v.dot(&y_v))
                };
                let n_keep_uv = if short_side == 1 { n2_uv } else { n1_uv };
                let b_out_uv = (b_out.dot(&x_v), b_out.dot(&y_v));
                let n_cyl_out_uv = (n_cyl_out.dot(&x_v), n_cyl_out.dot(&y_v));
                build_roll_onto_cyl_profile_face(
                    &pos,
                    (0.0, 0.0),
                    n_keep_uv,
                    b_out_uv,
                    sin_h,
                    *is_convex,
                    r_or_d1,
                    to_uv(&t_keep_p0),
                    to_uv(&t_cyl_p0),
                    to_uv(&c_ball_p0),
                    n_cyl_out_uv,
                    margin,
                )?
            } else if let Some((short_side, w_rim, _s_keep, wall_dir)) = rim_ride {
                let wall_uv = (wall_dir.dot(&x_v), wall_dir.dot(&y_v));
                build_rim_riding_profile_face(
                    &pos,
                    (0.0, 0.0),
                    n1_uv,
                    n2_uv,
                    *is_convex,
                    r_or_d1,
                    short_side,
                    w_rim,
                    Some(wall_uv),
                    margin,
                )?
            } else {
                match section_net {
                    Some(net) => build_section_profile_face(
                        &pos,
                        (0.0, 0.0),
                        n1_uv,
                        n2_uv,
                        *is_convex,
                        d1,
                        d2,
                        margin,
                        &net,
                    )?,
                    None => build_profile_face(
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
                    )?,
                }
            };

            let sweep_vec = ue_v.scaled(*len + ext0 + ext1);
            let mut prism = MakePrism::new(face.as_shape(), &sweep_vec, true, true)
                .map_err(|e| Error::Message(e.to_string()))?;
            let mut tool = prism.shape.clone();
            let blend_face = prism
                .generated(blend_edge.as_shape())
                .ok()
                .and_then(|v| v.into_iter().next());

            let mut blend_faces: Vec<Shape> = blend_face.into_iter().collect();
            let span = *len + ext0 + ext1 + setback;
            for clip in [clip0, clip1].into_iter().flatten() {
                match clip {
                    ConcaveEndClip::Plane { pt, n_out: nc } => {
                        let (t_cl, bf_cl) = clip_tool_by_halfspace(tool, blend_faces, &pt, &nc, span)?;
                        tool = t_cl;
                        blend_faces = bf_cl;
                    }
                    ConcaveEndClip::Curved { surf, dir_out, s_max, s_min, uv_box } => {
                        let (t_cl, bf_cl) = clip_tool_by_curved_end_surface(
                            tool,
                            blend_faces,
                            &surf,
                            &dir_out,
                            s_max,
                            s_min,
                            uv_box,
                            span,
                        )?;
                        tool = t_cl;
                        blend_faces = bf_cl;
                    }
                    ConcaveEndClip::BlindExtend { .. } => {}
                }
            }
            for (clip, end) in [(cyl0, p0), (cyl1, p1)] {
                if let Some(c) = clip {
                    let (t_cl, bf_cl) = clip_tool_by_cylinder(tool, blend_faces, &c, end, span)?;
                    tool = t_cl;
                    blend_faces = bf_cl;
                }
            }

            if shape_volume(&tool) < 0.0 {
                tool = tool.reversed();
            }
            if shape_volume(&tool) <= 1e-12 {
                return Err(Error::Construction("degenerate prism tool solid"));
            }
            Ok((tool, blend_faces, *is_convex))
        }

        PreparedGeom::PlanarCylinderLine {
            p0,
            p1,
            u_e,
            len,
            n_p,
            w_p,
            c_cyl_p0,
            r_cyl,
            cyl_is_outer,
            n_c_e,
            w_c,
            f_plane_fp,
            f_cyl_fp,
            is_convex,
        } => {
            if !has_matching_line_edge(current_solid, p0, u_e, *len) {
                return Err(Error::NotDone("plane-cylinder edge no longer present on solid"));
            }

            let ue_v = Vec3::from_dir(u_e);
            let x_v = *n_p; // +u = outward normal of Plane
            let y_v = *w_p; // +v = inward tangent into Plane
            let z_v = x_v.crossed(&y_v).normalized()?;
            let z_dir = Dir::from_vec(z_v)?;
            let x_dir = Dir::from_vec(x_v)?;

            let to_2d = |v: &Vec3| -> (f64, f64) { (v.dot(&x_v), v.dot(&y_v)) };
            let c_uv = to_2d(&Vec3::from_points(p0, c_cyl_p0));
            let nc_e_uv = normalize2(to_2d(n_c_e))?;
            let wc_uv = normalize2(to_2d(w_c))?;
            let np_uv = (1.0, 0.0);

            let is_knife = *is_convex && dot2(np_uv, nc_e_uv) < -0.9;
            let ndot_e = dot2(np_uv, nc_e_uv).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
            let theta_e = PI - ndot_e.acos();

            let bb = BRepBuilder;
            match &spec.op {
                OpParams::Fillet { r1: r, variable: false, .. } => {
                    if !r.is_finite() || *r <= 1e-9 {
                        return Err(Error::Domain("fillet radius must be positive"));
                    }
                    let r = *r;
                    let q_u = if *is_convex { -r } else { r };
                    let s_rad = if *cyl_is_outer { 1.0 } else { -1.0 };
                    let s_conv = if *is_convex { -1.0 } else { 1.0 };
                    let r_target = *r_cyl + s_rad * s_conv * r;
                    if r_target <= 1e-6 {
                        return Err(Error::RadiusTooBig(
                            "fillet radius exceeds cylinder radius",
                        ));
                    }
                    let du = q_u - c_uv.0;
                    let disc = r_target * r_target - du * du;
                    if disc < 0.0 {
                        return Err(Error::RadiusTooBig(
                            "no tangent rolling-ball circle between plane and cylinder",
                        ));
                    }
                    let sq = disc.sqrt();
                    let cand_a = c_uv.1 + sq;
                    let cand_b = c_uv.1 - sq;
                    // Pick the root with T_p = (0, q_v) on the plane (q_v > 0) and T_c on the w_c side.
                    let score_root = |qv: f64| -> f64 {
                        if qv <= 1e-6 {
                            return f64::INFINITY;
                        }
                        let q = (q_u, qv);
                        let dir_cq = normalize2(sub2(q, c_uv)).unwrap_or((1.0, 0.0));
                        let tc = add2(c_uv, scale2(dir_cq, *r_cyl));
                        let side_ok = dot2(tc, wc_uv) > -1e-4;
                        if side_ok {
                            qv
                        } else {
                            1e6 + qv
                        }
                    };
                    let q_v = if score_root(cand_a) <= score_root(cand_b) {
                        cand_a
                    } else {
                        cand_b
                    };
                    if q_v <= 1e-6 {
                        return Err(Error::RadiusTooBig(
                            "plane-cylinder fillet contact lies outside planar face",
                        ));
                    }

                    let q_uv = (q_u, q_v);
                    let tp_uv = (0.0, q_v);
                    let dir_cq = normalize2(sub2(q_uv, c_uv))?;
                    let tc_uv = add2(c_uv, scale2(dir_cq, *r_cyl));
                    let nc_tc_uv = scale2(dir_cq, s_rad);

                    // Minor circular arc midpoint from T_c to T_p around Q:
                    let e_p = normalize2(sub2(tp_uv, q_uv))?;
                    let e_c = normalize2(sub2(tc_uv, q_uv))?;
                    let mid_dir = normalize2(add2(e_p, e_c)).or_else(|_| {
                        // Near 180° arc: pick the side closer to E=(0,0) for concave, away for convex.
                        let perp = (-e_p.1, e_p.0);
                        let toward_e = sub2((0.0, 0.0), q_uv);
                        let want = if *is_convex { scale2(toward_e, -1.0) } else { toward_e };
                        Ok::<_, Error>(if dot2(perp, want) >= 0.0 { perp } else { scale2(perp, -1.0) })
                    })?;
                    let m_arc_uv = add2(q_uv, scale2(mid_dir, r));

                    let setback = q_v.max(tc_uv.0.hypot(tc_uv.1));
                    let (ext0, ext1) = if *is_convex {
                        let e_probe_dir = if is_knife {
                            w_p.reversed()
                        } else {
                            n_p.added(n_c_e).normalized().unwrap_or(*n_p).reversed()
                        };
                        let e0 = safe_convex_end_extension(clf, p0, &ue_v.reversed(), &e_probe_dir, setback, *len);
                        let e1 = safe_convex_end_extension(clf, p1, &ue_v, &e_probe_dir, setback, *len);
                        (e0, e1)
                    } else {
                        (0.0, 0.0)
                    };

                    // Compute safe backing margin.
                    let base_m = (r * 0.25).clamp(0.05, 0.5);
                    let margin = if *is_convex {
                        if is_knife {
                            // Keep B_tc strictly on our side of the cylinder center so opposite knife edges never collide.
                            let max_u = (0.5 * (c_uv.0.abs() - tc_uv.0.abs()).abs()).max(0.05);
                            base_m.min(max_u)
                        } else {
                            base_m
                        }
                    } else {
                        // Concave fuse: verify all backing points stay strictly State::In!
                        let b_out = normalize2(add2(np_uv, nc_e_uv)).unwrap_or(np_uv);
                        let sin_h = (0.5 * theta_e).sin().max(0.2);
                        let anc = p0.translated(&ue_v.scaled(0.5 * len));
                        let mut d = base_m.min(*r_cyl * 0.4);
                        for _ in 0..10 {
                            let bp = sub2(tp_uv, scale2(np_uv, d));
                            let btc = sub2(tc_uv, scale2(nc_tc_uv, d));
                            let be = scale2(b_out, -d / sin_h);
                            let p_bp = from_2d(&anc, &x_v, &y_v, bp);
                            let p_btc = from_2d(&anc, &x_v, &y_v, btc);
                            let p_be = from_2d(&anc, &x_v, &y_v, be);
                            if classify_pnt(clf, &p_bp) == State::In
                                && classify_pnt(clf, &p_btc) == State::In
                                && classify_pnt(clf, &p_be) == State::In
                            {
                                break;
                            }
                            d *= 0.5;
                            if d < 1e-3 {
                                break;
                            }
                        }
                        d.max(1e-3)
                    };

                    let plane_origin = p0.translated(&ue_v.scaled(-ext0));
                    let pos = Ax3::new(plane_origin, z_dir, x_dir)?;
                    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
                    let face = bb.make_face(Some(surf), TOL);

                    let poly_pts: Vec<(f64, f64)> = if !*is_convex {
                        let b_out = normalize2(add2(np_uv, nc_e_uv)).unwrap_or(np_uv);
                        let sin_h = (0.5 * theta_e).sin().max(0.2);
                        let bp = sub2(tp_uv, scale2(np_uv, margin));
                        let be = scale2(b_out, -margin / sin_h);
                        let btc = sub2(tc_uv, scale2(nc_tc_uv, margin));
                        vec![tp_uv, bp, be, btc, tc_uv]
                    } else if is_knife {
                        let bp = add2(tp_uv, scale2(np_uv, margin));
                        let btc = add2(tc_uv, scale2(nc_tc_uv, margin));
                        let be1 = (margin, -margin);
                        let be2 = (btc.0, -margin);
                        vec![tp_uv, bp, be1, be2, btc, tc_uv]
                    } else {
                        let b_out = normalize2(add2(np_uv, nc_e_uv)).unwrap_or(np_uv);
                        let sin_h = (0.5 * theta_e).sin().max(0.2);
                        let bp = add2(tp_uv, scale2(np_uv, margin));
                        let be = scale2(b_out, margin / sin_h);
                        let btc = add2(tc_uv, scale2(nc_tc_uv, margin));
                        vec![tp_uv, bp, be, btc, tc_uv]
                    };

                    let mut area_pts = poly_pts.clone();
                    area_pts.push(m_arc_uv);
                    let mut ordered = poly_pts;
                    if polygon_signed_area(&area_pts) < 0.0 {
                        ordered.reverse();
                    }
                    let n_v = ordered.len();
                    let verts: Vec<Vertex> = ordered
                        .iter()
                        .map(|&uv| bb.make_vertex(&from_2d(&plane_origin, &x_v, &y_v, uv), TOL))
                        .collect();
                    let w = bb.make_wire();
                    for i in 0..(n_v - 1) {
                        let e = make_line_edge_on_plane(&bb, &verts[i], &verts[i + 1], &face, &pos)?;
                        bb.add(&w, &e)?;
                    }
                    let e_arc = make_arc_edge_on_plane(
                        &bb,
                        &verts[n_v - 1],
                        &verts[0],
                        ordered[n_v - 1],
                        m_arc_uv,
                        ordered[0],
                        q_uv,
                        r,
                        &face,
                        &pos,
                    )?;
                    bb.add(&w, &e_arc)?;
                    w.set_closed(true);
                    bb.add(&face, &w)?;
                    occt_prim::builder::update_face(&face);

                    let sweep_vec = ue_v.scaled(*len + ext0 + ext1);
                    let mut prism = MakePrism::new(face.as_shape(), &sweep_vec, true, true)
                        .map_err(|e| Error::Message(e.to_string()))?;
                    let mut tool = prism.shape.clone();
                    let blend_face = prism
                        .generated(e_arc.as_shape())
                        .ok()
                        .and_then(|v| v.into_iter().next());
                    if shape_volume(&tool) < 0.0 {
                        tool = tool.reversed();
                    }
                    if shape_volume(&tool) <= 1e-12 {
                        return Err(Error::Construction("degenerate plane-cylinder fillet prism"));
                    }
                    Ok((tool, blend_face.into_iter().collect(), *is_convex))
                }
                OpParams::Fillet { variable: true, .. } => {
                    Err(Error::NotImplemented(
                        "variable-radius fillet on parallel plane-cylinder line edge",
                    ))
                }
                OpParams::Chamfer { method, d1, d2, angle, ref_face_fp, .. } => {
                    let (d_p, d_c) = resolve_chamfer_dists(
                        *method,
                        *d1,
                        *d2,
                        *angle,
                        ref_face_fp.as_ref(),
                        f_plane_fp,
                        f_cyl_fp,
                        theta_e.max(1e-6),
                    )?;
                    if d_c >= 2.0 * *r_cyl - 1e-6 {
                        return Err(Error::RadiusTooBig(
                            "chamfer chord distance exceeds cylinder diameter",
                        ));
                    }
                    // Contact on Plane: T_p = (0, d_p).
                    let tp_uv = (0.0, d_p);
                    // Contact on Cylinder at exact straight-line chord distance d_c from E=(0,0):
                    // Turning angle around C from E in direction wc_uv is gamma = 2 * asin(d_c / (2 * r_cyl)).
                    let gamma = 2.0 * (d_c / (2.0 * *r_cyl)).asin();
                    let rad_e = normalize2(sub2((0.0, 0.0), c_uv))?;
                    let tang_e = wc_uv;
                    let dir_tc = add2(scale2(rad_e, gamma.cos()), scale2(tang_e, gamma.sin()));
                    let tc_uv = add2(c_uv, scale2(dir_tc, *r_cyl));
                    let s_rad = if *cyl_is_outer { 1.0 } else { -1.0 };
                    let nc_tc_uv = scale2(dir_tc, s_rad);

                    let setback = d_p.max(d_c);
                    let (ext0, ext1) = if *is_convex {
                        let e_probe_dir = if is_knife {
                            w_p.reversed()
                        } else {
                            n_p.added(n_c_e).normalized().unwrap_or(*n_p).reversed()
                        };
                        let e0 = safe_convex_end_extension(clf, p0, &ue_v.reversed(), &e_probe_dir, setback, *len);
                        let e1 = safe_convex_end_extension(clf, p1, &ue_v, &e_probe_dir, setback, *len);
                        (e0, e1)
                    } else {
                        (0.0, 0.0)
                    };

                    let base_m = (d_p.min(d_c) * 0.25).clamp(0.05, 0.5);
                    let chord_dir = normalize2(sub2(tp_uv, tc_uv))?;
                    let chord_ext = (d_p.min(d_c) * 0.15).min(base_m).max(1e-2);

                    let plane_origin = p0.translated(&ue_v.scaled(-ext0));
                    let pos = Ax3::new(plane_origin, z_dir, x_dir)?;
                    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
                    let face = bb.make_face(Some(surf), TOL);

                    let poly_pts: Vec<(f64, f64)> = if !*is_convex {
                        let b_out = normalize2(add2(np_uv, nc_e_uv)).unwrap_or(np_uv);
                        let sin_h = (0.5 * theta_e).sin().max(0.2);
                        let anc = p0.translated(&ue_v.scaled(0.5 * len));
                        let mut d = base_m.min(*r_cyl * 0.4);
                        for _ in 0..10 {
                            let bp = sub2(tp_uv, scale2(np_uv, d));
                            let btc = sub2(tc_uv, scale2(nc_tc_uv, d));
                            let be = scale2(b_out, -d / sin_h);
                            if classify_pnt(clf, &from_2d(&anc, &x_v, &y_v, bp)) == State::In
                                && classify_pnt(clf, &from_2d(&anc, &x_v, &y_v, btc)) == State::In
                                && classify_pnt(clf, &from_2d(&anc, &x_v, &y_v, be)) == State::In
                            {
                                break;
                            }
                            d *= 0.5;
                            if d < 1e-3 {
                                break;
                            }
                        }
                        let m = d.max(1e-3);
                        vec![
                            tp_uv,
                            sub2(tp_uv, scale2(np_uv, m)),
                            scale2(b_out, -m / sin_h),
                            sub2(tc_uv, scale2(nc_tc_uv, m)),
                            tc_uv,
                        ]
                    } else if is_knife {
                        let qp = add2(tp_uv, scale2(chord_dir, chord_ext));
                        let qc = sub2(tc_uv, scale2(chord_dir, chord_ext));
                        let be1 = (qp.0.max(base_m), -base_m);
                        let be2 = (qc.0, -base_m);
                        vec![qp, be1, be2, qc]
                    } else {
                        let b_out = normalize2(add2(np_uv, nc_e_uv)).unwrap_or(np_uv);
                        let sin_h = (0.5 * theta_e).sin().max(0.2);
                        let qp = add2(tp_uv, scale2(chord_dir, chord_ext));
                        let qc = sub2(tc_uv, scale2(chord_dir, chord_ext));
                        let be = scale2(b_out, base_m / sin_h);
                        vec![qp, be, qc]
                    };

                    let mut ordered = poly_pts;
                    if polygon_signed_area(&ordered) < 0.0 {
                        ordered.reverse();
                    }
                    let n_v = ordered.len();
                    let verts: Vec<Vertex> = ordered
                        .iter()
                        .map(|&uv| bb.make_vertex(&from_2d(&plane_origin, &x_v, &y_v, uv), TOL))
                        .collect();
                    let w = bb.make_wire();
                    for i in 0..(n_v - 1) {
                        let e = make_line_edge_on_plane(&bb, &verts[i], &verts[i + 1], &face, &pos)?;
                        bb.add(&w, &e)?;
                    }
                    let e_chamf = make_line_edge_on_plane(&bb, &verts[n_v - 1], &verts[0], &face, &pos)?;
                    bb.add(&w, &e_chamf)?;
                    w.set_closed(true);
                    bb.add(&face, &w)?;
                    occt_prim::builder::update_face(&face);

                    let sweep_vec = ue_v.scaled(*len + ext0 + ext1);
                    let mut prism = MakePrism::new(face.as_shape(), &sweep_vec, true, true)
                        .map_err(|e| Error::Message(e.to_string()))?;
                    let mut tool = prism.shape.clone();
                    let blend_face = prism
                        .generated(e_chamf.as_shape())
                        .ok()
                        .and_then(|v| v.into_iter().next());
                    if shape_volume(&tool) < 0.0 {
                        tool = tool.reversed();
                    }
                    if shape_volume(&tool) <= 1e-12 {
                        return Err(Error::Construction("degenerate plane-cylinder chamfer prism"));
                    }
                    Ok((tool, blend_face.into_iter().collect(), *is_convex))
                }
            }
        }

        PreparedGeom::AxisymmetricCircle {
            center,
            z_dir,
            x_dir,
            y_dir,
            radius,
            u0,
            u1,
            is_full,
            n1_rz,
            n2_rz,
            f1_type,
            f2_type,
            f1_fp,
            f2_fp,
            is_convex,
        } => {
            if !has_matching_circle_edge(current_solid, center, z_dir, *radius) {
                return Err(Error::NotDone("circular edge no longer present on solid"));
            }

            // Variable-radius fillet on Plane-Cylinder circular edge.
            if let OpParams::Fillet { r1, r2, variable: true, .. } = &spec.op {
                if *f1_type == SurfaceType::Plane && *f2_type == SurfaceType::Cylinder {
                    let n_p_sign = if n1_rz.1 >= 0.0 { 1.0 } else { -1.0 };
                    let n_r_sign = if n2_rz.0 >= 0.0 { 1.0 } else { -1.0 };
                    let sections = sample_var_rad_plane_cyl_sections(
                        center, z_dir, x_dir, y_dir, *radius, *u0, *u1, *is_full, n_p_sign,
                        n_r_sign, *is_convex, *r1, *r2, 9,
                    )?;
                    let (tool, bfs) = skin_sections_to_tool_solid(clf, &sections, *is_full, *is_convex)?;
                    return Ok((tool, bfs, *is_convex));
                }
                return Err(Error::NotImplemented(
                    "variable-radius fillet on cone axisymmetric edge not yet supported",
                ));
            }

            let ndot = dot2(*n1_rz, *n2_rz).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
            let theta = PI - ndot.acos();
            let half = 0.5 * theta;
            let sin_h = half.sin();
            let tan_h = half.tan();

            let (is_fillet, d1, d2) = match &spec.op {
                OpParams::Fillet { r1: r, .. } => {
                    if !r.is_finite() || *r <= 1e-9 {
                        return Err(Error::Domain("fillet radius must be positive"));
                    }
                    let t = *r / tan_h;
                    (true, t, t)
                }
                OpParams::Chamfer { method, d1, d2, angle, ref_face_fp, .. } => {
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

            // Meridian 2D basis: R = +r_hat (radial outward), Z = +z_dir (axial).
            let (w1, w2) = if *is_convex {
                (
                    normalize2(add2(scale2(*n2_rz, -1.0), scale2(*n1_rz, ndot)))?,
                    normalize2(add2(scale2(*n1_rz, -1.0), scale2(*n2_rz, ndot)))?,
                )
            } else {
                (
                    normalize2(sub2(*n2_rz, scale2(*n1_rz, ndot)))?,
                    normalize2(sub2(*n1_rz, scale2(*n2_rz, ndot)))?,
                )
            };
            let b_out = normalize2(add2(*n1_rz, *n2_rz))?;

            let corner_rz = (*radius, 0.0);
            let mut t1_rz = add2(corner_rz, scale2(w1, d1));
            let mut t2_rz = add2(corner_rz, scale2(w2, d2));

            let start_angle = if *is_full { 0.0 } else { *u0 };
            let x_v = Vec3::from_dir(x_dir);
            let y_v = Vec3::from_dir(y_dir);
            let z_v = Vec3::from_dir(z_dir);

            let r_hat_at = |ang: f64| -> Vec3 {
                x_v.scaled(ang.cos()).added(&y_v.scaled(ang.sin()))
            };
            let pnt_rz = |rh: &Vec3, rz: (f64, f64)| -> Pnt {
                center.translated(&rh.scaled(rz.0)).translated(&z_v.scaled(rz.1))
            };

            let sample_angs: Vec<f64> = if *is_full {
                vec![0.0, 0.5 * PI, PI, 1.5 * PI]
            } else {
                vec![
                    u0 + 0.5 * (u1 - u0),
                    u0 + 0.25 * (u1 - u0),
                    u0 + 0.75 * (u1 - u0),
                ]
            };

            // Validate setback doesn't overshoot either adjacent face.
            let tiny_in = (d1.min(d2) * 0.02).clamp(1e-4, 0.02);
            let mut t1_ok = false;
            let mut t2_ok = false;
            for &ang in &sample_angs {
                let rh = r_hat_at(ang);
                let p_t1 = pnt_rz(&rh, sub2(t1_rz, scale2(*n1_rz, tiny_in)));
                let p_t2 = pnt_rz(&rh, sub2(t2_rz, scale2(*n2_rz, tiny_in)));
                if t1_rz.0 > 1e-4 && matches!(classify_pnt(clf, &p_t1), State::In | State::On) {
                    t1_ok = true;
                }
                if t2_rz.0 > 1e-4 && matches!(classify_pnt(clf, &p_t2), State::In | State::On) {
                    t2_ok = true;
                }
            }

            // Detect coaxial sharp rim-riding (`SurfRst`) for constant-radius standard fillets:
            // - Concave + outer drop-off (`!t1_ok` or `!t2_ok`), OR
            // - Convex + inner rising wall (checked even when `t1_ok && t2_ok`).
            let section_net = section_net_for(&spec.op, f1_fp, f2_fp, theta)?;
            let mut rim_ride: Option<(usize, f64, f64)> = None;
            if is_fillet && section_net.is_none() && (*is_convex || !t1_ok || !t2_ok) {
                let r_fil = match &spec.op {
                    OpParams::Fillet { r1: r, .. } => *r,
                    _ => 0.0,
                };
                let mut ef_map: IndexedDataMapOfShape<Vec<Shape>> = IndexedDataMapOfShape::new();
                top_exp::map_shapes_and_ancestors(
                    current_solid,
                    ShapeEnum::Edge,
                    ShapeEnum::Face,
                    &mut ef_map,
                );
                let r_hat_mid = r_hat_at(sample_angs[0]);
                let rim1 = if *is_convex || !t1_ok {
                    detect_axisym_sharp_rim(
                        current_solid,
                        current_vol,
                        &ef_map,
                        center,
                        z_dir,
                        &r_hat_mid,
                        *radius,
                        f1_fp,
                        *n1_rz,
                        w1,
                        d1,
                        *is_convex,
                    )
                } else {
                    None
                };
                let rim2 = if *is_convex || !t2_ok {
                    detect_axisym_sharp_rim(
                        current_solid,
                        current_vol,
                        &ef_map,
                        center,
                        z_dir,
                        &r_hat_mid,
                        *radius,
                        f2_fp,
                        *n2_rz,
                        w2,
                        d2,
                        *is_convex,
                    )
                } else {
                    None
                };
                if let Some((short_side, w_rim)) = match (rim1, rim2) {
                    (Some(w), None) => Some((1usize, w)),
                    (None, Some(w)) => Some((2usize, w)),
                    _ => None,
                } {
                    let (n_k_rz, w_s_rz, w_k_rz) = if short_side == 1 {
                        (*n2_rz, w1, w2)
                    } else {
                        (*n1_rz, w2, w1)
                    };
                    if let Ok((s_keep, t_keep_rz, t_rim_rz, _, _)) = rim_riding_tangency_2d(
                        corner_rz, n_k_rz, w_s_rz, w_k_rz, *is_convex, r_fil, w_rim,
                    ) {
                        if t_keep_rz.0 > 1e-4 && t_rim_rz.0 > 1e-4 {
                            let tiny_k = (s_keep * 0.02).clamp(1e-4, 0.02);
                            let mut keep_ok = false;
                            for &ang in &sample_angs {
                                let rh = r_hat_at(ang);
                                let p_k_in = pnt_rz(&rh, sub2(t_keep_rz, scale2(n_k_rz, tiny_k)));
                                let in_ok = matches!(classify_pnt(clf, &p_k_in), State::In | State::On);
                                let out_ok = if *is_convex {
                                    let p_k_out = pnt_rz(&rh, add2(t_keep_rz, scale2(n_k_rz, tiny_k)));
                                    classify_pnt(clf, &p_k_out) == State::Out
                                } else {
                                    true
                                };
                                if in_ok && out_ok {
                                    keep_ok = true;
                                    break;
                                }
                            }
                            if keep_ok {
                                rim_ride = Some((short_side, w_rim, s_keep));
                                if short_side == 1 {
                                    t1_rz = t_rim_rz;
                                    t2_rz = t_keep_rz;
                                } else {
                                    t1_rz = t_keep_rz;
                                    t2_rz = t_rim_rz;
                                }
                                t1_ok = true;
                                t2_ok = true;
                            }
                        }
                    }
                }
            }

            let mut axisym_roll: Option<(usize, (f64, f64), (f64, f64), (f64, f64), (f64, f64), f64)> = None;
            if is_fillet && section_net.is_none() && rim_ride.is_none() {
                if let OpParams::Fillet { r1: r_fil, variable: false, .. } = &spec.op {
                    let mut ef_ax: IndexedDataMapOfShape<Vec<Shape>> = IndexedDataMapOfShape::new();
                    top_exp::map_shapes_and_ancestors(
                        current_solid,
                        ShapeEnum::Edge,
                        ShapeEnum::Face,
                        &mut ef_ax,
                    );
                    for (side, f_s_fp, n_s_rz, w_s_rz, n_k_rz, w_k_rz, d_s) in [
                        (1usize, f1_fp, *n1_rz, w1, *n2_rz, w2, d1),
                        (2usize, f2_fp, *n2_rz, w2, *n1_rz, w1, d2),
                    ] {
                        if let Some(hit) = detect_axisym_earlier_round(
                            current_solid,
                            current_vol,
                            clf,
                            &ef_ax,
                            center,
                            z_dir,
                            &sample_angs,
                            &x_v,
                            &y_v,
                            corner_rz,
                            f_s_fp,
                            side,
                            n_s_rz,
                            w_s_rz,
                            n_k_rz,
                            w_k_rz,
                            d_s,
                            *r_fil,
                            *is_convex,
                        ) {
                            match hit {
                                EarlierAxisymRound::SameConvexityTrim => {
                                    if side == 1 {
                                        t1_ok = true;
                                    } else {
                                        t2_ok = true;
                                    }
                                }
                                EarlierAxisymRound::OppositeConvexityRoll {
                                    short_side,
                                    t_keep_rz,
                                    t_prev_rz,
                                    c_ball_rz,
                                    n_prev_out_rz,
                                    r_prev,
                                } => {
                                    axisym_roll = Some((
                                        short_side, t_keep_rz, t_prev_rz, c_ball_rz,
                                        n_prev_out_rz, r_prev,
                                    ));
                                    if short_side == 1 {
                                        t1_rz = t_prev_rz;
                                        t2_rz = t_keep_rz;
                                    } else {
                                        t1_rz = t_keep_rz;
                                        t2_rz = t_prev_rz;
                                    }
                                    t1_ok = true;
                                    t2_ok = true;
                                    break;
                                }
                            }
                        }
                    }
                }
            }

            // Check that the fillet/chamfer never crosses the revolution axis r = 0.
            if t1_rz.0 <= 1e-4 || t2_rz.0 <= 1e-4 {
                return Err(Error::RadiusTooBig(
                    "fillet/chamfer radius crosses axis of revolution",
                ));
            }
            if is_fillet
                && section_net.is_none()
                && rim_ride.is_none()
                && *is_full
                && ((*f1_type == SurfaceType::Plane && *f2_type == SurfaceType::Cylinder)
                    || (*f1_type == SurfaceType::Cylinder && *f2_type == SurfaceType::Plane))
            {
                if let OpParams::Fillet { r1: r_fil, variable: false, .. } = &spec.op {
                    let (pn_rz, cn_rz, pw, cw, pd, cd, c_fp) =
                        if *f1_type == SurfaceType::Plane {
                            (*n1_rz, *n2_rz, w1, w2, d1, d2, f2_fp)
                        } else {
                            (*n2_rz, *n1_rz, w2, w1, d2, d1, f1_fp)
                        };
                    if let Some(res) = try_build_axisym_curved_rim_riding_tool(
                        current_solid,
                        current_vol,
                        clf,
                        center,
                        z_dir,
                        x_dir,
                        y_dir,
                        *radius,
                        pn_rz,
                        cn_rz,
                        pw,
                        cw,
                        pd,
                        cd,
                        *r_fil,
                        c_fp,
                        *is_convex,
                    )? {
                        return Ok(res);
                    }
                }
            }

            if !t1_ok || !t2_ok {
                return Err(Error::RadiusTooBig(
                    "axisymmetric fillet/chamfer exceeds adjacent face extent",
                ));
            }
            let min_r_ref = radius.min(t1_rz.0).min(t2_rz.0);
            let (eff_d1, eff_d2) = match rim_ride {
                Some((1, w_rim, s_keep)) => (w_rim, s_keep),
                Some((2, w_rim, s_keep)) => (s_keep, w_rim),
                _ => (d1, d2),
            };

            // Compute safe margin staying strictly at r > 1e-3 (and inside solid for concave).
            let s_dir = if *is_convex { 1.0 } else { -1.0 };
            let mut max_margin = (eff_d1.min(eff_d2) * 0.25).clamp(1e-2, 0.5) * sin_h;
            // Ensure p1, p2, p_corner stay at r >= 0.3 * min_r_ref.
            let r_floor = (min_r_ref * 0.3).max(1e-3);
            let clamp_r_margin = |base_r: f64, dir_r: f64, cur_m: f64| -> f64 {
                if dir_r < -1e-9 {
                    let avail = (base_r - r_floor).max(1e-4);
                    cur_m.min(avail / (-dir_r))
                } else {
                    cur_m
                }
            };
            max_margin = clamp_r_margin(t1_rz.0, s_dir * n1_rz.0, max_margin);
            max_margin = clamp_r_margin(t2_rz.0, s_dir * n2_rz.0, max_margin);
            max_margin = clamp_r_margin(corner_rz.0, s_dir * b_out.0 / sin_h, max_margin);

            let margin = if let Some((short_side, _w_rim, _s_keep)) = rim_ride {
                let (t_k_rz, t_r_rz, n_k_rz) = if short_side == 1 {
                    (t2_rz, t1_rz, *n2_rz)
                } else {
                    (t1_rz, t2_rz, *n1_rz)
                };
                let want = if *is_convex { State::Out } else { State::In };
                let mut d = max_margin;
                for _ in 0..10 {
                    let bk_rz = add2(t_k_rz, scale2(n_k_rz, s_dir * d));
                    let be_rz = add2(corner_rz, scale2(b_out, s_dir * d / sin_h));
                    let mid_rz = (0.5 * (be_rz.0 + t_r_rz.0), 0.5 * (be_rz.1 + t_r_rz.1));
                    let mut all_ok = bk_rz.0 > 1e-3 && be_rz.0 > 1e-3 && mid_rz.0 > 1e-3;
                    if all_ok {
                        for &ang in &sample_angs {
                            let rh = r_hat_at(ang);
                            if classify_pnt(clf, &pnt_rz(&rh, bk_rz)) != want
                                || classify_pnt(clf, &pnt_rz(&rh, be_rz)) != want
                                || classify_pnt(clf, &pnt_rz(&rh, mid_rz)) != want
                            {
                                all_ok = false;
                                break;
                            }
                        }
                    }
                    if all_ok {
                        break;
                    }
                    d *= 0.5;
                    if d < 1e-3 {
                        break;
                    }
                }
                d.max(1e-3)
            } else if *is_convex {
                max_margin
            } else {
                let mut d = max_margin;
                for _ in 0..10 {
                    let p1_rz = sub2(t1_rz, scale2(*n1_rz, d));
                    let p2_rz = sub2(t2_rz, scale2(*n2_rz, d));
                    let pc_rz = sub2(corner_rz, scale2(b_out, d / sin_h));
                    let mut all_in = p1_rz.0 > 1e-3 && p2_rz.0 > 1e-3 && pc_rz.0 > 1e-3;
                    if all_in {
                        for &ang in &sample_angs {
                            let rh = r_hat_at(ang);
                            if classify_pnt(clf, &pnt_rz(&rh, p1_rz)) != State::In
                                || classify_pnt(clf, &pnt_rz(&rh, p2_rz)) != State::In
                                || classify_pnt(clf, &pnt_rz(&rh, pc_rz)) != State::In
                            {
                                all_in = false;
                                break;
                            }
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

            let mut chord_ext = (eff_d1.min(eff_d2) * 0.15).min(margin).max(1e-3);
            if let Ok(chord_dir) = normalize2(sub2(t1_rz, t2_rz)) {
                chord_ext = clamp_r_margin(t1_rz.0, chord_dir.0, chord_ext);
                chord_ext = clamp_r_margin(t2_rz.0, -chord_dir.0, chord_ext);
            }

            // Handle partial arc end extension (and outward-angled adjacent-cylinder clipping) for convex cuts.
            let mut adj_cyl_clips: Vec<(Pnt, f64, bool, Pnt)> = Vec::new();
            let (rev_start, rev_angle) = if *is_full {
                (start_angle, 2.0 * PI)
            } else {
                let mut a0 = *u0;
                let mut a1 = *u1;
                if a1 < a0 {
                    std::mem::swap(&mut a0, &mut a1);
                }
                let span = a1 - a0;
                let setback = d1.max(d2);
                if *is_convex {
                    let da_tiny = (0.02 * setback / *radius).min(0.05 * span).max(1e-4);
                    let da_ext = (0.25 * setback / *radius).clamp(1e-3, 0.15);
                    let eps_probe = (0.05 * (*radius) * da_tiny).min(setback * 1e-2).max(1e-5);
                    let in_rz = sub2(corner_rz, scale2(b_out, eps_probe));
                    let eps_in = (setback * 0.02).clamp(1e-4, 0.02);
                    let t1_chk_rz = sub2(t1_rz, scale2(*n1_rz, eps_in));
                    let t2_chk_rz = sub2(t2_rz, scale2(*n2_rz, eps_in));
                    let mid_chk_rz = (0.5 * (t1_chk_rz.0 + t2_chk_rz.0), 0.5 * (t1_chk_rz.1 + t2_chk_rz.1));
                    let max_march = ((2.0 * PI - span) * 0.45).min(PI * 0.45);
                    let step_da = (0.12 * setback / *radius).clamp(5e-3, 0.05);
                    let march_until_out = |clf: &mut SolidClassifier, base_ang: f64, dir_sign: f64| -> f64 {
                        let mut da = da_ext;
                        let sec_clear = |clf: &mut SolidClassifier, ang: f64| -> bool {
                            let rh = r_hat_at(ang);
                            classify_pnt(clf, &pnt_rz(&rh, t1_chk_rz)) == State::Out
                                && classify_pnt(clf, &pnt_rz(&rh, t2_chk_rz)) == State::Out
                                && classify_pnt(clf, &pnt_rz(&rh, mid_chk_rz)) == State::Out
                        };
                        if !sec_clear(clf, base_ang + dir_sign * da) {
                            while da < max_march {
                                da = (da + step_da).min(max_march);
                                if sec_clear(clf, base_ang + dir_sign * da) {
                                    // Add a small clean pad beyond exit if it stays strictly Out.
                                    let pad = (da + 0.5 * step_da).min(max_march);
                                    if sec_clear(clf, base_ang + dir_sign * pad) {
                                        da = pad;
                                    }
                                    break;
                                }
                            }
                        }
                        da
                    };
                    let mut ext_a0 = 0.0_f64;
                    let mut ext_a1 = 0.0_f64;
                    let p_before = pnt_rz(&r_hat_at(a0 - da_tiny), in_rz);
                    if classify_pnt(clf, &p_before) == State::Out {
                        ext_a0 = march_until_out(clf, a0, -1.0);
                    }
                    let p_after = pnt_rz(&r_hat_at(a1 + da_tiny), in_rz);
                    if classify_pnt(clf, &p_after) == State::Out {
                        ext_a1 = march_until_out(clf, a1, 1.0);
                    }

                    // Check if either end of a Plane-Cylinder arc meets an adjacent vertical
                    // Cylinder wall at a real non-90° corner (2°..85°, e.g., ±15° kink between arcs):
                    // - Inward corner: extend far enough to clear the adjacent cylinder at depth `setback`.
                    // - Outward corner: clip the cut tool against the adjacent cylinder continued back!
                    if *f1_type == SurfaceType::Plane && *f2_type == SurfaceType::Cylinder {
                        let s_vol_cur = if shape_volume(current_solid) >= 0.0 { 1.0 } else { -1.0 };
                        let n_r_sign = if n2_rz.0 >= 0.0 { 1.0 } else { -1.0 };
                        let ends_info = [
                            (a0, false, r_hat_at(a0), x_v.scaled(a0.sin()).added(&y_v.scaled(-a0.cos()))),
                            (a1, true, r_hat_at(a1), x_v.scaled(-a1.sin()).added(&y_v.scaled(a1.cos()))),
                        ];
                        for (ang_e, is_hi, r_hat_e, t_out_e) in ends_info {
                            let p_end = center.translated(&r_hat_e.scaled(*radius));
                            let n_wall_e = r_hat_e.scaled(n_r_sign);
                            let mut ex_f = occt_topo::Explorer::find(current_solid, ShapeEnum::Face);
                            while ex_f.more() {
                                let cur_f_sh = ex_f.current().clone();
                                ex_f.next();
                                let Ok(f_adj) = to_face(&cur_f_sh) else { continue };
                                if FaceFingerprint::from_face(&f_adj).matches(f2_fp) {
                                    continue;
                                }
                                let (Some(hs_adj), loc_adj) = brep_tool::surface(&f_adj) else {
                                    continue;
                                };
                                let Surface::Cylinder(cyl_adj) = hs_adj.as_ref() else { continue };
                                let mut ax_adj = *cyl_adj.position();
                                ax_adj.transform(loc_adj.transformation());
                                if ax_adj.direction().dot(z_dir).abs() < 1.0 - 1e-4 {
                                    continue;
                                }
                                let c_adj = *ax_adj.location();
                                let r_adj = cyl_adj.radius();
                                let v_cp = Vec3::from_points(&c_adj, &p_end);
                                let rad_v = v_cp.subtracted(&z_v.scaled(v_cp.dot(&z_v)));
                                if (rad_v.magnitude() - r_adj).abs() > 1e-3 {
                                    continue;
                                }
                                // Confirm `f_adj` actually touches vertex `p_end`.
                                let mut touches = false;
                                let mut ex_v = occt_topo::Explorer::find(f_adj.as_shape(), ShapeEnum::Vertex);
                                while ex_v.more() {
                                    if let Ok(vv) = occt_topo::topods::vertex(ex_v.current()) {
                                        if brep_tool::pnt(&vv).distance(&p_end) < 1e-3 {
                                            touches = true;
                                            break;
                                        }
                                    }
                                    ex_v.next();
                                }
                                if !touches {
                                    continue;
                                }
                                let Ok(rad_u) = rad_v.normalized() else { continue };
                                let handed = if ax_adj.direct() { 1.0 } else { -1.0 };
                                let f_ori_s = if cur_f_sh.orientation() == Orientation::Reversed {
                                    -1.0
                                } else {
                                    1.0
                                };
                                let s_adj = s_vol_cur * f_ori_s * handed;
                                let n_adj = rad_u.scaled(s_adj);
                                let kink = n_wall_e.dot(&n_adj).clamp(-1.0, 1.0).acos();
                                if kink > 0.03 && kink < 1.48 {
                                    let is_inward = t_out_e.dot(&n_adj) > 0.0;
                                    if is_inward {
                                        let da_need = ((setback / kink.tan() + 1.2 * setback) / *radius)
                                            .clamp(da_ext, 0.75 * PI);
                                        if is_hi {
                                            ext_a1 = ext_a1.max(da_need);
                                        } else {
                                            ext_a0 = ext_a0.max(da_need);
                                        }
                                    } else {
                                        // Outward adjacent cylinder continued back cuts the blend short of `p_end`.
                                        let da_pad = (0.15 * setback / *radius).clamp(1e-3, 0.05);
                                        if is_hi {
                                            ext_a1 = ext_a1.max(da_pad);
                                        } else {
                                            ext_a0 = ext_a0.max(da_pad);
                                        }
                                        let _ = ang_e;
                                        adj_cyl_clips.push((c_adj, r_adj, s_adj > 0.0, p_end));
                                    }
                                    break;
                                }
                            }
                        }
                    }

                    a0 -= ext_a0;
                    a1 += ext_a1;
                }
                (a0, (a1 - a0).min(2.0 * PI))
            };

            // Build meridian plane at `rev_start`:
            // X = r_hat(rev_start), Y = z_dir, Z_normal = r_hat × z_dir = -theta_hat.
            let r_hat_0 = r_hat_at(rev_start);
            let plane_z = Dir::from_vec(r_hat_0.crossed(&z_v))?;
            let plane_x = Dir::from_vec(r_hat_0)?;
            let pos = Ax3::new(*center, plane_z, plane_x)?;

            let y_sign = Vec3::from_dir(pos.y_direction()).dot(&z_v);
            let n1_uv = (n1_rz.0, n1_rz.1 * y_sign);
            let n2_uv = (n2_rz.0, n2_rz.1 * y_sign);

            let r_or_d1 = match &spec.op {
                OpParams::Fillet { r1: r, .. } => *r,
                OpParams::Chamfer { .. } => d1,
            };

            let (face, blend_edge) = if let Some((
                short_side,
                t_keep_rz,
                t_prev_rz,
                c_ball_rz,
                n_prev_out_rz,
                _r_prev,
            )) = axisym_roll
            {
                let n_keep_uv = if short_side == 1 { n2_uv } else { n1_uv };
                let b_out_uv = (b_out.0, b_out.1 * y_sign);
                let to_uv = |rz: (f64, f64)| (rz.0, rz.1 * y_sign);
                build_roll_onto_cyl_profile_face(
                    &pos,
                    (*radius, 0.0),
                    n_keep_uv,
                    b_out_uv,
                    sin_h,
                    *is_convex,
                    r_or_d1,
                    to_uv(t_keep_rz),
                    to_uv(t_prev_rz),
                    to_uv(c_ball_rz),
                    to_uv(n_prev_out_rz),
                    margin,
                )?
            } else if let Some((short_side, w_rim, _s_keep)) = rim_ride {
                build_rim_riding_profile_face(
                    &pos,
                    (*radius, 0.0),
                    n1_uv,
                    n2_uv,
                    *is_convex,
                    r_or_d1,
                    short_side,
                    w_rim,
                    None,
                    margin,
                )?
            } else {
                match section_net {
                    Some(net) => build_section_profile_face(
                        &pos,
                        (*radius, 0.0),
                        n1_uv,
                        n2_uv,
                        *is_convex,
                        d1,
                        d2,
                        margin,
                        &net,
                    )?,
                    None => build_profile_face(
                        &pos,
                        (*radius, 0.0),
                        n1_uv,
                        n2_uv,
                        *is_convex,
                        is_fillet,
                        r_or_d1,
                        d2,
                        margin,
                        chord_ext,
                    )?,
                }
            };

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
                let flat = without_placements(&tool)?;
                tool = flat.shape().clone();
                blend_face = blend_face.map(|f| flat.copy_of(&f).unwrap_or(f));
            }

            if shape_volume(&tool) < 0.0 {
                tool = tool.reversed();
            }

            // Apply outward adjacent-cylinder clipping (cuts blend short by the continued cylinder wall:
            // when the adjacent wall is a convex outer cylinder turning outward, the continued cylinder
            // lies on the side of the corner that stops the run, so `Cut(tool, cyl_solid)` trims it cleanly).
            let mut blend_faces: Vec<Shape> = blend_face.into_iter().collect();
            for (c_adj, r_adj, is_outer, _p_corner) in adj_cyl_clips {
                let setback_c = d1.max(d2);
                let h_half = setback_c * 10.0 + 10.0;
                let dz_c = Vec3::from_points(&c_adj, center).dot(&z_v);
                let c_bot = c_adj.translated(&z_v.scaled(dz_c - h_half));
                let cyl_ax2 = Ax2::new(c_bot, *z_dir, *x_dir)?;
                let cyl_solid = MakeOneAxis::cylinder_axes(cyl_ax2, r_adj, 2.0 * h_half)
                    .solid()
                    .map_err(|e| Error::Message(e.to_string()))?
                    .into_shape();
                if is_outer {
                    let bop = Cut::new(tool, cyl_solid);
                    if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
                        return Err(Error::NotDone("adjacent cylinder cut clip failed"));
                    }
                    tool = unwrap_single_solid(bop.shape().clone())?;
                    advance_history_shapes(&mut blend_faces, |s| bop.modified(s).to_vec(), |s| bop.is_deleted(s));
                } else {
                    let bop = Common::new(tool, cyl_solid);
                    if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
                        return Err(Error::NotDone("adjacent cylinder common clip failed"));
                    }
                    tool = unwrap_single_solid(bop.shape().clone())?;
                    advance_history_shapes(&mut blend_faces, |s| bop.modified(s).to_vec(), |s| bop.is_deleted(s));
                }
            }

            if shape_volume(&tool) < 0.0 {
                tool = tool.reversed();
            }
            if shape_volume(&tool) <= 1e-12 {
                return Err(Error::Construction("degenerate revolved tool solid"));
            }
            Ok((tool, blend_faces, *is_convex))
        }

        PreparedGeom::RollingBall { .. } => Err(Error::Construction(
            "RollingBall specs must execute via build_rolling_ball_chain_tool",
        )),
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

/// The tools below are swept solids, whose ends share one body.
fn without_placements(s: &Shape) -> Result<Unplaced> {
    Unplaced::new(s).map_err(|e| Error::Message(e.to_string()))
}

/// The solid to work on: its locations baked in, and edges that are not marked as running along their curves on
/// the faces at the same parameters (a prism's over a B-spline are not) made to. The Booleans do that to their
/// arguments; a round that needs none keeps the edges beside it as they are.
fn ready_to_round(s: &Shape) -> Result<(Shape, IndexedDataMapOfShape<Shape>)> {
    let unmarked = |s: &Shape| -> Result<Vec<Edge>> {
        let mut m = IndexedMapOfShape::new();
        top_exp::map_shapes(s, ShapeEnum::Edge, &mut m);
        let mut out = Vec::new();
        for i in 1..=m.extent() {
            let e = to_edge(m.find_key(i))?;
            let marked = brep_tool::same_range(&e) && brep_tool::same_parameter(&e);
            if !marked && !brep_tool::degenerated(&e) {
                out.push(e);
            }
        }
        Ok(out)
    };
    let any = !unmarked(s)?.is_empty();
    let out = rebuilt(s, any)?;
    if any {
        let apart = |_| Error::NotDone("the solid's edges do not run along their curves on its faces");
        for e in unmarked(&out.0)? {
            occt_brepbuilder2::brep_lib::same_range(&e, 1e-5).map_err(apart)?;
        }
        occt_brepbuilder2::brep_lib::same_parameter_shape(&out.0, 1e-5, false).map_err(apart)?;
    }
    Ok(out)
}

/// The solid with new vertices, edges and faces where any of them is placed, or `anyway`.
fn rebuilt(s: &Shape, anyway: bool) -> Result<(Shape, IndexedDataMapOfShape<Shape>)> {
    let mut has_loc = anyway || !s.location().is_identity();
    // A face or an edge may also lie where its own surface or curve is placed: a Boolean's result keeps the place
    // of a prism's moved cap there.
    let mut ex = occt_topo::Explorer::find(s, ShapeEnum::Face);
    while !has_loc && ex.more() {
        let f = to_face(ex.current())?;
        has_loc = !f.location().is_identity() || !brep_tool::surface(&f).1.is_identity();
        ex.next();
    }
    let mut ex = occt_topo::Explorer::find(s, ShapeEnum::Edge);
    while !has_loc && ex.more() {
        let e = to_edge(ex.current())?;
        has_loc = !e.location().is_identity() || !brep_tool::curve(&e).1.is_identity();
        ex.next();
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

/// A single oriented segment in a planar tangent chain on common planar face `F_p`.
#[derive(Clone)]
enum TangentChainSegKind {
    Line {
        p0: Pnt,
        p1: Pnt,
        u_e: Dir,
        len: f64,
        n_w: Vec3,
    },
    Arc {
        center: Pnt,
        z_dir: Dir,
        x_dir: Dir,
        y_dir: Dir,
        radius: f64,
        a0: f64,
        a1: f64,
        n2_rz: (f64, f64),
        n_p_sign: f64,
        reversed_in_chain: bool,
    },
}

#[derive(Clone)]
struct TangentChainSeg {
    spec_idx: usize,
    p_start: Pnt,
    p_end: Pnt,
    t_start: Vec3,
    t_end: Vec3,
    n_w_start: Vec3,
    n_w_end: Vec3,
    r_start: f64,
    r_end: f64,
    kind: TangentChainSegKind,
}

impl TangentChainSeg {
    fn reversed_copy(&self) -> Self {
        let kind = match &self.kind {
            TangentChainSegKind::Line { p0, p1, u_e, len, n_w } => TangentChainSegKind::Line {
                p0: *p1,
                p1: *p0,
                u_e: u_e.reversed(),
                len: *len,
                n_w: *n_w,
            },
            TangentChainSegKind::Arc {
                center,
                z_dir,
                x_dir,
                y_dir,
                radius,
                a0,
                a1,
                n2_rz,
                n_p_sign,
                reversed_in_chain,
            } => TangentChainSegKind::Arc {
                center: *center,
                z_dir: *z_dir,
                x_dir: *x_dir,
                y_dir: *y_dir,
                radius: *radius,
                a0: *a0,
                a1: *a1,
                n2_rz: *n2_rz,
                n_p_sign: *n_p_sign,
                reversed_in_chain: !reversed_in_chain,
            },
        };
        Self {
            spec_idx: self.spec_idx,
            p_start: self.p_end,
            p_end: self.p_start,
            t_start: self.t_end.reversed(),
            t_end: self.t_start.reversed(),
            n_w_start: self.n_w_end,
            n_w_end: self.n_w_start,
            r_start: self.r_end,
            r_end: self.r_start,
            kind,
        }
    }
}

/// Candidate edge on a common planar face for tangent-chain grouping.
struct PlanarChainCandidate {
    plane_fp: FaceFingerprint,
    n_p: Vec3,
    wall_dot_plane: f64,
    is_convex: bool,
    is_fillet: bool,
    d_plane: f64,
    d_wall: f64,
    seg: TangentChainSeg,
}

/// Try to extract a planar-face chain candidate from `spec` (supports both perpendicular walls
/// and drafted/sloped walls meeting the planar face at a constant dihedral angle!).
fn extract_planar_chain_candidate(
    spec_idx: usize,
    sp: &PreparedSpec,
    plane_choice: usize,
) -> Option<PlanarChainCandidate> {
    // A section blend, or a ball envelope, is built edge by edge with its own surface.
    if matches!(
        sp.op,
        OpParams::Chamfer { section: Some(_), .. } | OpParams::Fillet { variable: true, envelope: true, .. }
    ) {
        return None;
    }
    match &sp.geom {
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
            ..
        } => {
            let ndot = n1.dot(n2);
            if ndot.abs() > 0.99 {
                return None;
            }
            let theta = PI - ndot.clamp(-1.0 + 1e-9, 1.0 - 1e-9).acos();
            let (plane_fp, wall_fp, n_p, n_w) = if plane_choice == 0 {
                (f1_fp, f2_fp, *n1, *n2)
            } else {
                (f2_fp, f1_fp, *n2, *n1)
            };
            let (is_fillet, d_plane, d_wall, r_start, r_end) = match &sp.op {
                OpParams::Fillet { r1, variable: false, .. } => (true, *r1, *r1, *r1, *r1),
                OpParams::Fillet {
                    r1,
                    r2,
                    variable: true,
                    law: RadiusLaw::CubicS | RadiusLaw::Linear,
                    envelope: false,
                    ..
                } => (true, *r1, *r1, *r1, *r2),
                OpParams::Fillet { variable: true, .. } => return None,
                OpParams::Chamfer { method, d1, d2, angle, ref_face_fp, .. } => {
                    let (dp, dw) = resolve_chamfer_dists(
                        *method,
                        *d1,
                        *d2,
                        *angle,
                        ref_face_fp.as_ref(),
                        plane_fp,
                        wall_fp,
                        theta,
                    )
                    .ok()?;
                    (false, dp, dw, dp, dp)
                }
            };
            let ue_v = Vec3::from_dir(u_e);
            Some(PlanarChainCandidate {
                plane_fp: plane_fp.clone(),
                n_p,
                wall_dot_plane: ndot,
                is_convex: *is_convex,
                is_fillet,
                d_plane,
                d_wall,
                seg: TangentChainSeg {
                    spec_idx,
                    p_start: *p0,
                    p_end: *p1,
                    t_start: ue_v,
                    t_end: ue_v,
                    n_w_start: n_w,
                    n_w_end: n_w,
                    r_start,
                    r_end,
                    kind: TangentChainSegKind::Line {
                        p0: *p0,
                        p1: *p1,
                        u_e: *u_e,
                        len: *len,
                        n_w,
                    },
                },
            })
        }
        PreparedGeom::AxisymmetricCircle {
            center,
            z_dir,
            x_dir,
            y_dir,
            radius,
            u0,
            u1,
            is_full,
            n1_rz,
            n2_rz,
            f1_type,
            f2_type,
            f1_fp,
            f2_fp,
            is_convex,
        } => {
            if plane_choice != 0
                || *is_full
                || *f1_type != SurfaceType::Plane
                || !matches!(f2_type, SurfaceType::Cylinder | SurfaceType::Cone)
            {
                return None;
            }
            let n_p_sign = if n1_rz.1 >= 0.0 { 1.0 } else { -1.0 };
            let ndot = n_p_sign * n2_rz.1;
            if ndot.abs() > 0.99 || n2_rz.0.abs() < 0.05 {
                return None;
            }
            let theta = PI - ndot.clamp(-1.0 + 1e-9, 1.0 - 1e-9).acos();
            let (is_fillet, d_plane, d_wall) = match &sp.op {
                OpParams::Fillet { r1, variable: false, .. } => (true, *r1, *r1),
                OpParams::Fillet { variable: true, .. } => return None,
                OpParams::Chamfer { method, d1, d2, angle, ref_face_fp, .. } => {
                    let (dp, dw) = resolve_chamfer_dists(
                        *method,
                        *d1,
                        *d2,
                        *angle,
                        ref_face_fp.as_ref(),
                        f1_fp,
                        f2_fp,
                        theta,
                    )
                    .ok()?;
                    (false, dp, dw)
                }
            };
            let z_v = Vec3::from_dir(z_dir);
            let x_v = Vec3::from_dir(x_dir);
            let y_v = Vec3::from_dir(y_dir);
            let n_p = z_v.scaled(n_p_sign);

            let a0 = u0.min(*u1);
            let a1 = u0.max(*u1);
            let r_hat = |a: f64| x_v.scaled(a.cos()).added(&y_v.scaled(a.sin()));
            let t_hat = |a: f64| x_v.scaled(-a.sin()).added(&y_v.scaled(a.cos()));
            let n_w_at = |a: f64| r_hat(a).scaled(n2_rz.0).added(&z_v.scaled(n2_rz.1));
            let p_start = center.translated(&r_hat(a0).scaled(*radius));
            let p_end = center.translated(&r_hat(a1).scaled(*radius));
            Some(PlanarChainCandidate {
                plane_fp: f1_fp.clone(),
                n_p,
                wall_dot_plane: ndot,
                is_convex: *is_convex,
                is_fillet,
                d_plane,
                d_wall,
                seg: TangentChainSeg {
                    spec_idx,
                    p_start,
                    p_end,
                    t_start: t_hat(a0),
                    t_end: t_hat(a1),
                    n_w_start: n_w_at(a0),
                    n_w_end: n_w_at(a1),
                    r_start: d_plane,
                    r_end: d_plane,
                    kind: TangentChainSegKind::Arc {
                        center: *center,
                        z_dir: *z_dir,
                        x_dir: *x_dir,
                        y_dir: *y_dir,
                        radius: *radius,
                        a0,
                        a1,
                        n2_rz: *n2_rz,
                        n_p_sign,
                        reversed_in_chain: false,
                    },
                },
            })
        }
        PreparedGeom::PlanarCylinderLine { .. } | PreparedGeom::RollingBall { .. } => None,
    }
}

/// Check if segment `a` smoothly connects head-to-tail into segment `b` (`a.p_end == b.p_start`
/// with tangent continuity, matching side-wall outward normal, and matching radius at the seam).
fn segments_tangent_connected(a: &TangentChainSeg, b: &TangentChainSeg) -> bool {
    a.p_end.distance(&b.p_start) < 1e-4
        && a.t_end.dot(&b.t_start) > 1.0 - 1e-2
        && a.n_w_end.dot(&b.n_w_start) > 1.0 - 1e-2
        && (a.r_end - b.r_start).abs() < 1e-5
}

/// Execution step planned from the input specs.
enum ExecutionStep {
    TangentChain {
        n_p: Vec3,
        wall_dot_plane: f64,
        is_convex: bool,
        is_fillet: bool,
        d_plane: f64,
        d_wall: f64,
        is_closed: bool,
        segs: Vec<TangentChainSeg>,
    },
    RollingBallChain {
        spec_indices: Vec<usize>,
        reversed_flags: Vec<bool>,
        is_closed: bool,
        is_convex: bool,
        is_fillet: bool,
        r1: f64,
        r2: f64,
    },
    Single(usize),
}

/// Group specs into tangent chains, rolling-ball chains, and single analytic steps.
fn plan_execution_steps(prepared: &[PreparedSpec]) -> Vec<ExecutionStep> {
    let mut consumed = vec![false; prepared.len()];
    let mut steps = Vec::new();

    // 1. Detect planar tangent chains (seeded from any partial Plane-Cylinder arc so mixed
    //    straight + circular-arc perimeters on a planar face are always grouped cleanly!).
    for seed_idx in 0..prepared.len() {
        if consumed[seed_idx] {
            continue;
        }
        let Some(seed) = extract_planar_chain_candidate(seed_idx, &prepared[seed_idx], 0) else {
            continue;
        };
        if !matches!(seed.seg.kind, TangentChainSegKind::Arc { .. }) {
            continue;
        }

        // Gather all unconsumed candidates sharing the exact same planar face, convexity & op.
        let mut pool: Vec<TangentChainSeg> = Vec::new();
        for j in 0..prepared.len() {
            if j == seed_idx || consumed[j] {
                continue;
            }
            for choice in 0..2 {
                if let Some(cand) = extract_planar_chain_candidate(j, &prepared[j], choice) {
                    let op_match = if seed.is_fillet {
                        cand.is_fillet
                    } else {
                        !cand.is_fillet
                            && (cand.d_plane - seed.d_plane).abs() < 1e-6
                            && (cand.d_wall - seed.d_wall).abs() < 1e-6
                    };
                    if cand.plane_fp.matches(&seed.plane_fp)
                        && cand.n_p.dot(&seed.n_p) > 1.0 - 1e-3
                        && (cand.wall_dot_plane - seed.wall_dot_plane).abs() < 1e-3
                        && cand.is_convex == seed.is_convex
                        && op_match
                    {
                        pool.push(cand.seg);
                        break;
                    }
                }
            }
        }

        let mut chain = vec![seed.seg];
        let mut used_in_pool = vec![false; pool.len()];

        // Extend forward from tail.
        loop {
            let tail = chain.last().unwrap();
            let mut found = None;
            for (pi, cand) in pool.iter().enumerate() {
                if used_in_pool[pi] {
                    continue;
                }
                if segments_tangent_connected(tail, cand) {
                    found = Some((pi, cand.clone()));
                    break;
                }
                let rev = cand.reversed_copy();
                if segments_tangent_connected(tail, &rev) {
                    found = Some((pi, rev));
                    break;
                }
            }
            if let Some((pi, next_seg)) = found {
                used_in_pool[pi] = true;
                chain.push(next_seg);
            } else {
                break;
            }
        }

        // Extend backward from head.
        loop {
            let head = chain.first().unwrap();
            let mut found = None;
            for (pi, cand) in pool.iter().enumerate() {
                if used_in_pool[pi] {
                    continue;
                }
                if segments_tangent_connected(cand, head) {
                    found = Some((pi, cand.clone()));
                    break;
                }
                let rev = cand.reversed_copy();
                if segments_tangent_connected(&rev, head) {
                    found = Some((pi, rev));
                    break;
                }
            }
            if let Some((pi, prev_seg)) = found {
                used_in_pool[pi] = true;
                chain.insert(0, prev_seg);
            } else {
                break;
            }
        }

        if chain.len() >= 2 {
            let is_closed = segments_tangent_connected(chain.last().unwrap(), chain.first().unwrap());
            for seg in &chain {
                consumed[seg.spec_idx] = true;
            }
            steps.push(ExecutionStep::TangentChain {
                n_p: seed.n_p,
                wall_dot_plane: seed.wall_dot_plane,
                is_convex: seed.is_convex,
                is_fillet: seed.is_fillet,
                d_plane: seed.d_plane,
                d_wall: seed.d_wall,
                is_closed,
                segs: chain,
            });
        }
    }

    // 2. Group RollingBall specs (single self-closed edge, open edge, or multi-edge loop/chain).
    for seed_idx in 0..prepared.len() {
        if consumed[seed_idx] {
            continue;
        }
        let PreparedGeom::RollingBall {
            p_start,
            p_end,
            n1_mid_out,
            n2_mid_out,
            f1_fp,
            f2_fp,
            is_convex,
            is_self_closed,
            ..
        } = &prepared[seed_idx].geom
        else {
            continue;
        };
        let (is_fillet, r1, r2, variable) = match &prepared[seed_idx].op {
            OpParams::Fillet { r1, r2, variable, .. } => (true, *r1, *r2, *variable),
            OpParams::Chamfer {
                method,
                d1,
                d2,
                angle,
                ref_face_fp,
                ..
            } => {
                let ndot = n1_mid_out.dot(n2_mid_out).clamp(-1.0 + 1e-6, 1.0 - 1e-6);
                let theta = PI - ndot.acos();
                let Ok((da, db)) = resolve_chamfer_dists(
                    *method,
                    *d1,
                    *d2,
                    *angle,
                    ref_face_fp.as_ref(),
                    f1_fp,
                    f2_fp,
                    theta,
                ) else {
                    continue;
                };
                (false, da, db, false)
            }
        };

        consumed[seed_idx] = true;
        if *is_self_closed {
            steps.push(ExecutionStep::RollingBallChain {
                spec_indices: vec![seed_idx],
                reversed_flags: vec![false],
                is_closed: *is_self_closed,
                is_convex: *is_convex,
                is_fillet,
                r1,
                r2,
            });
            continue;
        }
        if variable {
            // Group open variable-radius RollingBall segments that share the SAME face pair
            // `(f1_fp, f2_fp)` with continuous matching radii at their shared vertices!
            let same_face_pair = |a1: &FaceFingerprint, a2: &FaceFingerprint| -> bool {
                (a1.matches(f1_fp) && a2.matches(f2_fp)) || (a1.matches(f2_fp) && a2.matches(f1_fp))
            };
            let mut chain_indices = vec![seed_idx];
            let mut chain_rev = vec![false];
            let mut head_pt = *p_start;
            let mut tail_pt = *p_end;
            let mut r_head = r1;
            let mut r_tail = r2;

            // Extend forward from tail_pt.
            loop {
                let mut found = None;
                for j in 0..prepared.len() {
                    if consumed[j] {
                        continue;
                    }
                    if let (
                        PreparedGeom::RollingBall {
                            p_start: ps,
                            p_end: pe,
                            f1_fp: g1,
                            f2_fp: g2,
                            is_convex: ic,
                            is_self_closed: false,
                            ..
                        },
                        OpParams::Fillet { r1: jr1, r2: jr2, variable: true, .. },
                    ) = (&prepared[j].geom, &prepared[j].op)
                    {
                        if *ic == *is_convex && same_face_pair(g1, g2) {
                            if tail_pt.distance(ps) < 1e-3 && (*jr1 - r_tail).abs() < 1e-3 {
                                found = Some((j, false, *pe, *jr2));
                                break;
                            } else if tail_pt.distance(pe) < 1e-3 && (*jr2 - r_tail).abs() < 1e-3 {
                                found = Some((j, true, *ps, *jr1));
                                break;
                            }
                        }
                    }
                }
                if let Some((j, rev, new_tail, new_rt)) = found {
                    consumed[j] = true;
                    chain_indices.push(j);
                    chain_rev.push(rev);
                    tail_pt = new_tail;
                    r_tail = new_rt;
                } else {
                    break;
                }
            }
            // Extend backward from head_pt.
            loop {
                let mut found = None;
                for j in 0..prepared.len() {
                    if consumed[j] {
                        continue;
                    }
                    if let (
                        PreparedGeom::RollingBall {
                            p_start: ps,
                            p_end: pe,
                            f1_fp: g1,
                            f2_fp: g2,
                            is_convex: ic,
                            is_self_closed: false,
                            ..
                        },
                        OpParams::Fillet { r1: jr1, r2: jr2, variable: true, .. },
                    ) = (&prepared[j].geom, &prepared[j].op)
                    {
                        if *ic == *is_convex && same_face_pair(g1, g2) {
                            if head_pt.distance(pe) < 1e-3 && (*jr2 - r_head).abs() < 1e-3 {
                                found = Some((j, false, *ps, *jr1));
                                break;
                            } else if head_pt.distance(ps) < 1e-3 && (*jr1 - r_head).abs() < 1e-3 {
                                found = Some((j, true, *pe, *jr2));
                                break;
                            }
                        }
                    }
                }
                if let Some((j, rev, new_head, new_rh)) = found {
                    consumed[j] = true;
                    chain_indices.insert(0, j);
                    chain_rev.insert(0, rev);
                    head_pt = new_head;
                    r_head = new_rh;
                } else {
                    break;
                }
            }
            steps.push(ExecutionStep::RollingBallChain {
                spec_indices: chain_indices,
                reversed_flags: chain_rev,
                is_closed: false,
                is_convex: *is_convex,
                is_fillet: true,
                r1: r_head,
                r2: r_tail,
            });
            continue;
        }

        if !is_fillet {
            let same_face_pair = |a1: &FaceFingerprint, a2: &FaceFingerprint| -> bool {
                (a1.matches(f1_fp) && a2.matches(f2_fp)) || (a1.matches(f2_fp) && a2.matches(f1_fp))
            };
            let shares_face = |a1: &FaceFingerprint, a2: &FaceFingerprint| -> bool {
                a1.matches(f1_fp) || a1.matches(f2_fp) || a2.matches(f1_fp) || a2.matches(f2_fp)
            };
            let end_tangent = |sp_idx: usize, at_end: bool, rev: bool| -> Option<Vec3> {
                let bac = BRepAdaptorCurve::new(&prepared[sp_idx].orig_edge).ok()?;
                let use_last = at_end ^ rev;
                let t = if use_last { bac.last_parameter() } else { bac.first_parameter() };
                let d1 = bac.d1(t).ok()?;
                let mut v = d1.d1.normalized().ok()?;
                if rev {
                    v = v.reversed();
                }
                Some(v)
            };
            let mut chain_indices = vec![seed_idx];
            let mut chain_rev = vec![false];
            let mut head_pt = *p_start;
            let mut tail_pt = *p_end;
            loop {
                let mut found = None;
                let tail_idx = *chain_indices.last().unwrap();
                let tail_r = *chain_rev.last().unwrap();
                let tail_tan = end_tangent(tail_idx, true, tail_r);
                for j in 0..prepared.len() {
                    if consumed[j] {
                        continue;
                    }
                    if let (
                        PreparedGeom::RollingBall {
                            p_start: ps,
                            p_end: pe,
                            f1_fp: g1,
                            f2_fp: g2,
                            is_convex: ic,
                            is_self_closed: false,
                            ..
                        },
                        OpParams::Chamfer { .. },
                    ) = (&prepared[j].geom, &prepared[j].op)
                    {
                        let sp_match = same_face_pair(g1, g2);
                        if *ic == *is_convex && (sp_match || shares_face(g1, g2)) {
                            let cand_rev = if tail_pt.distance(ps) < 1e-3 {
                                Some((false, *pe))
                            } else if tail_pt.distance(pe) < 1e-3 {
                                Some((true, *ps))
                            } else {
                                None
                            };
                            if let Some((rev_j, new_tail)) = cand_rev {
                                let tan_ok = if sp_match {
                                    true
                                } else if let (Some(ta), Some(tb)) =
                                    (tail_tan, end_tangent(j, false, rev_j))
                                {
                                    ta.dot(&tb) > 1.0 - 2e-2
                                } else {
                                    false
                                };
                                if tan_ok {
                                    found = Some((j, rev_j, new_tail));
                                    break;
                                }
                            }
                        }
                    }
                }
                if let Some((j, rev, new_tail)) = found {
                    consumed[j] = true;
                    chain_indices.push(j);
                    chain_rev.push(rev);
                    tail_pt = new_tail;
                } else {
                    break;
                }
            }
            loop {
                let mut found = None;
                let head_idx = chain_indices[0];
                let head_r = chain_rev[0];
                let head_tan = end_tangent(head_idx, false, head_r);
                for j in 0..prepared.len() {
                    if consumed[j] {
                        continue;
                    }
                    if let (
                        PreparedGeom::RollingBall {
                            p_start: ps,
                            p_end: pe,
                            f1_fp: g1,
                            f2_fp: g2,
                            is_convex: ic,
                            is_self_closed: false,
                            ..
                        },
                        OpParams::Chamfer { .. },
                    ) = (&prepared[j].geom, &prepared[j].op)
                    {
                        let sp_match = same_face_pair(g1, g2);
                        if *ic == *is_convex && (sp_match || shares_face(g1, g2)) {
                            let cand_rev = if head_pt.distance(pe) < 1e-3 {
                                Some((false, *ps))
                            } else if head_pt.distance(ps) < 1e-3 {
                                Some((true, *pe))
                            } else {
                                None
                            };
                            if let Some((rev_j, new_head)) = cand_rev {
                                let tan_ok = if sp_match {
                                    true
                                } else if let (Some(ta), Some(tb)) =
                                    (end_tangent(j, true, rev_j), head_tan)
                                {
                                    ta.dot(&tb) > 1.0 - 2e-2
                                } else {
                                    false
                                };
                                if tan_ok {
                                    found = Some((j, rev_j, new_head));
                                    break;
                                }
                            }
                        }
                    }
                }
                if let Some((j, rev, new_head)) = found {
                    consumed[j] = true;
                    chain_indices.insert(0, j);
                    chain_rev.insert(0, rev);
                    head_pt = new_head;
                } else {
                    break;
                }
            }
            let is_closed = head_pt.distance(&tail_pt) < 1e-3;
            steps.push(ExecutionStep::RollingBallChain {
                spec_indices: chain_indices,
                reversed_flags: chain_rev,
                is_closed,
                is_convex: *is_convex,
                is_fillet: false,
                r1,
                r2,
            });
            continue;
        }

        let same_face_pair = |a1: &FaceFingerprint, a2: &FaceFingerprint| -> bool {
            (a1.matches(f1_fp) && a2.matches(f2_fp)) || (a1.matches(f2_fp) && a2.matches(f1_fp))
        };

        let shares_face = |a1: &FaceFingerprint, a2: &FaceFingerprint| -> bool {
            a1.matches(f1_fp) || a1.matches(f2_fp) || a2.matches(f1_fp) || a2.matches(f2_fp)
        };
        let end_tangent = |sp_idx: usize, at_end: bool, rev: bool| -> Option<Vec3> {
            let bac = BRepAdaptorCurve::new(&prepared[sp_idx].orig_edge).ok()?;
            let use_last = at_end ^ rev;
            let t = if use_last { bac.last_parameter() } else { bac.first_parameter() };
            let d1 = bac.d1(t).ok()?;
            let mut v = d1.d1.normalized().ok()?;
            if rev {
                v = v.reversed();
            }
            Some(v)
        };

        let mut chain_indices = vec![seed_idx];
        let mut chain_rev = vec![false];
        let mut head_pt = *p_start;
        let mut tail_pt = *p_end;

        // Extend forward from tail_pt.
        loop {
            let mut found = None;
            let tail_idx = *chain_indices.last().unwrap();
            let tail_r = *chain_rev.last().unwrap();
            let tail_tan = end_tangent(tail_idx, true, tail_r);
            for j in 0..prepared.len() {
                if consumed[j] {
                    continue;
                }
                let cand = match (&prepared[j].geom, &prepared[j].op) {
                    (
                        PreparedGeom::RollingBall {
                            p_start: ps,
                            p_end: pe,
                            f1_fp: g1,
                            f2_fp: g2,
                            is_convex: ic,
                            is_self_closed: false,
                            ..
                        },
                        OpParams::Fillet { r1: jr1, variable: false, .. },
                    ) => {
                        if *ic == *is_convex
                            && (*jr1 - r1).abs() < 1e-6
                            && (same_face_pair(g1, g2) || shares_face(g1, g2))
                        {
                            Some((*ps, *pe, same_face_pair(g1, g2)))
                        } else {
                            None
                        }
                    }
                    (
                        PreparedGeom::PlanarPlanar {
                            p0: ps,
                            p1: pe,
                            f1_fp: g1,
                            f2_fp: g2,
                            is_convex: ic,
                            ..
                        },
                        OpParams::Fillet { r1: jr1, variable: false, .. },
                    ) => {
                        let shares_plane = (matches!(f1_fp, FaceFingerprint::Plane { .. })
                            && (g1.matches(f1_fp) || g2.matches(f1_fp)))
                            || (matches!(f2_fp, FaceFingerprint::Plane { .. })
                                && (g1.matches(f2_fp) || g2.matches(f2_fp)));
                        if *ic == *is_convex && (*jr1 - r1).abs() < 1e-6 && shares_plane {
                            Some((*ps, *pe, false))
                        } else {
                            None
                        }
                    }
                    _ => None,
                };
                if let Some((ps, pe, same_pair)) = cand {
                    let cand_rev = if tail_pt.distance(&ps) < 1e-3 {
                        Some((false, pe))
                    } else if tail_pt.distance(&pe) < 1e-3 {
                        Some((true, ps))
                    } else {
                        None
                    };
                    if let Some((rev_j, new_tail)) = cand_rev {
                        let tan_ok = if same_pair {
                            true
                        } else if let (Some(ta), Some(tb)) = (tail_tan, end_tangent(j, false, rev_j)) {
                            ta.dot(&tb) > 1.0 - 2e-2
                        } else {
                            false
                        };
                        if tan_ok {
                            found = Some((j, rev_j, new_tail));
                            break;
                        }
                    }
                }
            }
            if let Some((j, rev, new_tail)) = found {
                consumed[j] = true;
                chain_indices.push(j);
                chain_rev.push(rev);
                tail_pt = new_tail;
            } else {
                break;
            }
        }

        // Extend backward from head_pt.
        loop {
            let mut found = None;
            let head_idx = chain_indices[0];
            let head_r = chain_rev[0];
            let head_tan = end_tangent(head_idx, false, head_r);
            for j in 0..prepared.len() {
                if consumed[j] {
                    continue;
                }
                let cand = match (&prepared[j].geom, &prepared[j].op) {
                    (
                        PreparedGeom::RollingBall {
                            p_start: ps,
                            p_end: pe,
                            f1_fp: g1,
                            f2_fp: g2,
                            is_convex: ic,
                            is_self_closed: false,
                            ..
                        },
                        OpParams::Fillet { r1: jr1, variable: false, .. },
                    ) => {
                        if *ic == *is_convex
                            && (*jr1 - r1).abs() < 1e-6
                            && (same_face_pair(g1, g2) || shares_face(g1, g2))
                        {
                            Some((*ps, *pe, same_face_pair(g1, g2)))
                        } else {
                            None
                        }
                    }
                    (
                        PreparedGeom::PlanarPlanar {
                            p0: ps,
                            p1: pe,
                            f1_fp: g1,
                            f2_fp: g2,
                            is_convex: ic,
                            ..
                        },
                        OpParams::Fillet { r1: jr1, variable: false, .. },
                    ) => {
                        let shares_plane = (matches!(f1_fp, FaceFingerprint::Plane { .. })
                            && (g1.matches(f1_fp) || g2.matches(f1_fp)))
                            || (matches!(f2_fp, FaceFingerprint::Plane { .. })
                                && (g1.matches(f2_fp) || g2.matches(f2_fp)));
                        if *ic == *is_convex && (*jr1 - r1).abs() < 1e-6 && shares_plane {
                            Some((*ps, *pe, false))
                        } else {
                            None
                        }
                    }
                    _ => None,
                };
                if let Some((ps, pe, same_pair)) = cand {
                    let cand_rev = if head_pt.distance(&pe) < 1e-3 {
                        Some((false, ps))
                    } else if head_pt.distance(&ps) < 1e-3 {
                        Some((true, pe))
                    } else {
                        None
                    };
                    if let Some((rev_j, new_head)) = cand_rev {
                        let tan_ok = if same_pair {
                            true
                        } else if let (Some(ta), Some(tb)) = (end_tangent(j, true, rev_j), head_tan) {
                            ta.dot(&tb) > 1.0 - 2e-2
                        } else {
                            false
                        };
                        if tan_ok {
                            found = Some((j, rev_j, new_head));
                            break;
                        }
                    }
                }
            }
            if let Some((j, rev, new_head)) = found {
                consumed[j] = true;
                chain_indices.insert(0, j);
                chain_rev.insert(0, rev);
                head_pt = new_head;
            } else {
                break;
            }
        }

        let is_closed = head_pt.distance(&tail_pt) < 1e-3;
        steps.push(ExecutionStep::RollingBallChain {
            spec_indices: chain_indices,
            reversed_flags: chain_rev,
            is_closed,
            is_convex: *is_convex,
            is_fillet: true,
            r1,
            r2,
        });
    }

    // 3. Remaining unconsumed specs run individually in original order.
    for (idx, &done) in consumed.iter().enumerate() {
        if !done {
            steps.push(ExecutionStep::Single(idx));
        }
    }

    steps
}

/// The end clips of an open concave tangent chain: for its first and last segments, where they
/// are straight `Plane`–`Plane` creases, the plane bounding the blend at the chain's end (see
/// [`concave_planar_end_clip_plane`]) and how far the tool must run past the end vertex to reach it.
fn tangent_chain_end_clips(
    current: &Shape,
    current_vol: f64,
    clf: &mut SolidClassifier,
    prepared: &[PreparedSpec],
    segs: &[TangentChainSeg],
) -> [Option<((Pnt, Vec3), f64)>; 2] {
    let mut out = [None, None];
    let (Some(first), Some(last)) = (segs.first(), segs.last()) else {
        return out;
    };
    for (slot, seg, at_start) in [(0, first, true), (1, last, false)] {
        let TangentChainSegKind::Line { p0, p1, u_e, .. } = &seg.kind else {
            continue;
        };
        let spec = &prepared[seg.spec_idx];
        let (
            OpParams::Fillet { r1, variable: false, .. },
            PreparedGeom::PlanarPlanar { n1, n2, f1_fp, f2_fp, is_convex: false, .. },
        ) = (&spec.op, &spec.geom)
        else {
            continue;
        };
        let ndot = n1.dot(n2);
        let (Ok(w1), Ok(w2)) = (
            n2.subtracted(&n1.scaled(ndot)).normalized(),
            n1.subtracted(&n2.scaled(ndot)).normalized(),
        ) else {
            continue;
        };
        let ue_v = Vec3::from_dir(u_e);
        let (end, dir_out) = if at_start { (p0, ue_v.reversed()) } else { (p1, ue_v) };
        // The setback on each face, as for a single crease.
        let tan_h = (0.5 * (PI - ndot.clamp(-1.0, 1.0).acos())).tan();
        if tan_h <= 1e-12 {
            continue;
        }
        let d = r1 / tan_h;
        let Some(ConcaveEndClip::Plane { pt, n_out: nc }) = concave_planar_end_clip(
            current, current_vol, clf, prepared, seg.spec_idx, end, &dir_out, n1, n2, &w1, &w2, d,
            d, Some(*r1), f1_fp, f2_fp,
        ) else {
            continue;
        };
        let denom = dir_out.dot(&nc);
        if denom <= 0.05 {
            continue;
        }
        let s1 = -d * w1.dot(&nc) / denom;
        let s2 = -d * w2.dot(&nc) / denom;
        let s12 = -(d * w1.dot(&nc) + d * w2.dot(&nc)) / denom;
        let ext = s1.max(s2).max(s12).max(0.0) + r1.max(1.0) * 0.5;
        out[slot] = Some(((pt, nc), ext));
    }
    out
}

/// Build ONE exact piecewise-analytic ring/ribbon tool solid for a planar tangent chain
/// (mixed straight `Plane`–`Plane` + `Plane`–`Cylinder` arcs) by sewing all segment lateral
/// faces from `MakePrism` and `MakeRevol`.
///
/// Returns `(tool_solid, per_segment_blend_faces)` where `per_segment_blend_faces[i]` holds
/// `(spec_idx, sewn_blend_face)`.
#[allow(clippy::too_many_arguments)]
fn build_tangent_chain_tool(
    current_solid: &Shape,
    current_vol: f64,
    prepared: &[PreparedSpec],
    clf: &mut SolidClassifier,
    n_p: Vec3,
    wall_dot_plane: f64,
    is_convex: bool,
    is_fillet: bool,
    d_plane: f64,
    d_wall: f64,
    is_closed: bool,
    segs: &[TangentChainSeg],
    concave_ext: (f64, f64),
) -> Result<(Shape, Vec<(usize, Shape)>)> {
    if !d_plane.is_finite() || !d_wall.is_finite() || d_plane <= 1e-9 || d_wall <= 1e-9 {
        return Err(Error::Domain("fillet/chamfer size must be positive"));
    }

    // Validate radial clearance & compute ONE common safe `(margin, chord_ext)` across ALL segments.
    let theta = PI - wall_dot_plane.clamp(-1.0 + 1e-9, 1.0 - 1e-9).acos();
    let sin_h = (0.5 * theta).sin();
    let tan_h = (0.5 * theta).tan();
    let t_plane = if is_fillet { d_plane / tan_h } else { d_plane };
    let t_wall = if is_fillet { d_wall / tan_h } else { d_wall };

    // For fillets along a planar tangent chain where a corner arc is tighter than the rolling
    // ball (`r_tp = radius - r / tan_h < -1e-4`), smoothly ease the fillet radius down to
    // `r_arc = radius * tan_h` (`r_tp == 0`, exact spherical corner patch) over symmetric cubic
    // Hermite transitions (`r' = 0` at both ends) strictly inside the corner's open-zone ball!
    let mut eased_segs: Option<Vec<TangentChainSeg>> = None;
    let mut has_tight_eased = false;
    if is_fillet {
        let m = segs.len();
        let mut arc_r_override: Vec<Option<f64>> = vec![None; m];
        let mut line_start_ease: Vec<Option<(f64, f64)>> = vec![None; m];
        let mut line_end_ease: Vec<Option<(f64, f64)>> = vec![None; m];

        for i in 0..m {
            if let TangentChainSegKind::Arc {
                radius,
                a0,
                a1,
                n2_rz,
                ..
            } = segs[i].kind
            {
                let n_r_sign = if n2_rz.0 >= 0.0 { 1.0 } else { -1.0 };
                let wp_r = if is_convex { -n_r_sign } else { n_r_sign };
                let seg_r = segs[i].r_start;
                let seg_t_plane = seg_r / tan_h;
                let r_tp = radius + wp_r * seg_t_plane;
                if r_tp < -1e-4 && wp_r < 0.0 {
                    let r_arc = radius * tan_h;
                    if r_arc <= 1e-5 {
                        return Err(Error::RadiusTooBig(
                            "tangent-chain fillet/chamfer radius exceeds corner arc radius",
                        ));
                    }
                    arc_r_override[i] = Some(r_arc);
                    has_tight_eased = true;

                    let span = (a1 - a0).abs();
                    let half_alpha =
                        (0.5 * (PI - span)).clamp(1e-2, std::f64::consts::FRAC_PI_2 - 1e-4);
                    let reach = seg_r * (1.0 + 1.0 / half_alpha.sin());
                    let d_max = (reach * reach - 2.0 * seg_r * seg_r).max(0.0).sqrt();
                    let mut l_trans = (seg_t_plane - radius) / half_alpha.tan() + 0.55 * d_max;

                    let prev_idx = if i > 0 {
                        Some(i - 1)
                    } else if is_closed {
                        Some(m - 1)
                    } else {
                        None
                    };
                    let next_idx = if i + 1 < m {
                        Some(i + 1)
                    } else if is_closed {
                        Some(0)
                    } else {
                        None
                    };
                    if let Some(pi) = prev_idx {
                        if let TangentChainSegKind::Line { len, .. } = segs[pi].kind {
                            l_trans = l_trans.min(0.45 * len);
                        }
                    }
                    if let Some(ni) = next_idx {
                        if let TangentChainSegKind::Line { len, .. } = segs[ni].kind {
                            l_trans = l_trans.min(0.45 * len);
                        }
                    }
                    if l_trans > 1e-4 {
                        if let Some(pi) = prev_idx {
                            if matches!(segs[pi].kind, TangentChainSegKind::Line { .. }) {
                                line_end_ease[pi] = Some((r_arc, l_trans));
                            }
                        }
                        if let Some(ni) = next_idx {
                            if matches!(segs[ni].kind, TangentChainSegKind::Line { .. }) {
                                line_start_ease[ni] = Some((r_arc, l_trans));
                            }
                        }
                    }
                }
            }
        }

        if has_tight_eased {
            let mut out = Vec::with_capacity(m + 8);
            for i in 0..m {
                let seg = &segs[i];
                if let Some(r_arc) = arc_r_override[i] {
                    let mut s = seg.clone();
                    s.r_start = r_arc;
                    s.r_end = r_arc;
                    out.push(s);
                    continue;
                }
                if let TangentChainSegKind::Line { p0, p1, u_e, len, n_w } = seg.kind {
                    let se = line_start_ease[i];
                    let ee = line_end_ease[i];
                    if se.is_some() || ee.is_some() {
                        let ue_v = Vec3::from_dir(&u_e);
                        let mut s_cur = 0.0;
                        let end_l = ee.map_or(0.0, |(_, l)| l);
                        if let Some((r_a, l_a)) = se {
                            let pa = p0;
                            let pb = p0.translated(&ue_v.scaled(l_a));
                            out.push(TangentChainSeg {
                                spec_idx: seg.spec_idx,
                                p_start: pa,
                                p_end: pb,
                                t_start: seg.t_start,
                                t_end: seg.t_end,
                                n_w_start: seg.n_w_start,
                                n_w_end: seg.n_w_end,
                                r_start: r_a,
                                r_end: seg.r_start,
                                kind: TangentChainSegKind::Line {
                                    p0: pa,
                                    p1: pb,
                                    u_e,
                                    len: l_a,
                                    n_w,
                                },
                            });
                            s_cur = l_a;
                        }
                        let s_mid_end = len - end_l;
                        if s_mid_end - s_cur > 1e-5 {
                            let pa = p0.translated(&ue_v.scaled(s_cur));
                            let pb = p0.translated(&ue_v.scaled(s_mid_end));
                            out.push(TangentChainSeg {
                                spec_idx: seg.spec_idx,
                                p_start: pa,
                                p_end: pb,
                                t_start: seg.t_start,
                                t_end: seg.t_end,
                                n_w_start: seg.n_w_start,
                                n_w_end: seg.n_w_end,
                                r_start: seg.r_start,
                                r_end: seg.r_end,
                                kind: TangentChainSegKind::Line {
                                    p0: pa,
                                    p1: pb,
                                    u_e,
                                    len: s_mid_end - s_cur,
                                    n_w,
                                },
                            });
                        }
                        if let Some((r_b, l_b)) = ee {
                            let pa = p0.translated(&ue_v.scaled(len - l_b));
                            let pb = p1;
                            out.push(TangentChainSeg {
                                spec_idx: seg.spec_idx,
                                p_start: pa,
                                p_end: pb,
                                t_start: seg.t_start,
                                t_end: seg.t_end,
                                n_w_start: seg.n_w_start,
                                n_w_end: seg.n_w_end,
                                r_start: seg.r_end,
                                r_end: r_b,
                                kind: TangentChainSegKind::Line {
                                    p0: pa,
                                    p1: pb,
                                    u_e,
                                    len: l_b,
                                    n_w,
                                },
                            });
                        }
                        continue;
                    }
                }
                out.push(seg.clone());
            }
            eased_segs = Some(out);
        }
    }
    let segs: &[TangentChainSeg] = eased_segs.as_deref().unwrap_or(segs);

    // Detect uniform opposite-convexity roll over the planar face onto an earlier round along
    // a closed constant-radius tangent chain (e.g., eaves/rim loops rolling onto each other).
    // Stored as intrinsic 2D offsets `(t_keep_rel, t_prev_rel, c_ball_rel, n_prev_rel)` in the
    // canonical `(h_w, n_p)` cross-section frame, where `h_w = normalize(n_w - (n_w·n_p)*n_p)`.
    struct ChainRollProfile {
        t_keep_rel: (f64, f64),
        t_prev_rel: (f64, f64),
        c_ball_rel: (f64, f64),
        n_prev_rel: (f64, f64),
        r_prev: f64,
    }
    let mut chain_roll: Option<ChainRollProfile> = None;
    if is_fillet
        && is_closed
        && !has_tight_eased
        && segs
            .iter()
            .all(|s| (s.r_start - d_plane).abs() < 1e-7 && (s.r_end - d_plane).abs() < 1e-7)
    {
        let mut ef_cyl: IndexedDataMapOfShape<Vec<Shape>> = IndexedDataMapOfShape::new();
        top_exp::map_shapes_and_ancestors(
            current_solid,
            ShapeEnum::Edge,
            ShapeEnum::Face,
            &mut ef_cyl,
        );
        let mut all_lines_match = true;
        let mut saw_line = false;
        let mut first_prof: Option<ChainRollProfile> = None;
        for seg in segs {
            let TangentChainSegKind::Line { p0, u_e, len, n_w, .. } = seg.kind else {
                continue;
            };
            saw_line = true;
            let PreparedGeom::PlanarPlanar { n1, n2, f1_fp, f2_fp, .. } =
                &prepared[seg.spec_idx].geom
            else {
                all_lines_match = false;
                break;
            };
            let plane_fp = if n1.dot(&n_p) > n2.dot(&n_p) { f1_fp } else { f2_fp };
            let ndot = n_p.dot(&n_w).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
            let (w_p, w_w) = if is_convex {
                (
                    n_w.reversed().added(&n_p.scaled(ndot)).normalized()?,
                    n_p.reversed().added(&n_w.scaled(ndot)).normalized()?,
                )
            } else {
                (
                    n_w.subtracted(&n_p.scaled(ndot)).normalized()?,
                    n_p.subtracted(&n_w.scaled(ndot)).normalized()?,
                )
            };
            let hit = detect_planar_earlier_cyl_round(
                current_solid,
                current_vol,
                clf,
                &ef_cyl,
                &p0,
                &u_e,
                len,
                plane_fp,
                1,
                &n_p,
                &w_p,
                &n_w,
                &w_w,
                t_plane,
                d_plane,
                is_convex,
            );
            let Some(EarlierCylOnShortFace::OppositeConvexityRoll {
                t_keep_p0,
                t_cyl_p0,
                c_ball_p0,
                n_cyl_out,
                r_prev,
                ..
            }) = hit
            else {
                all_lines_match = false;
                break;
            };
            let h_w = n_w.subtracted(&n_p.scaled(n_w.dot(&n_p))).normalized()?;
            let to_rel = |q: &Pnt| -> (f64, f64) {
                let v = Vec3::from_points(&p0, q);
                (v.dot(&h_w), v.dot(&n_p))
            };
            let prof = ChainRollProfile {
                t_keep_rel: to_rel(&t_keep_p0),
                t_prev_rel: to_rel(&t_cyl_p0),
                c_ball_rel: to_rel(&c_ball_p0),
                n_prev_rel: (n_cyl_out.dot(&h_w), n_cyl_out.dot(&n_p)),
                r_prev,
            };
            if let Some(ref fp0) = first_prof {
                let d_ok = (fp0.t_keep_rel.0 - prof.t_keep_rel.0).abs() < 1e-3
                    && (fp0.t_keep_rel.1 - prof.t_keep_rel.1).abs() < 1e-3
                    && (fp0.t_prev_rel.0 - prof.t_prev_rel.0).abs() < 1e-3
                    && (fp0.t_prev_rel.1 - prof.t_prev_rel.1).abs() < 1e-3
                    && (fp0.r_prev - prof.r_prev).abs() < 1e-3;
                if !d_ok {
                    all_lines_match = false;
                    break;
                }
            } else {
                first_prof = Some(prof);
            }
        }
        if saw_line && all_lines_match {
            if let Some(prof) = first_prof {
                // Verify no Arc segment crosses its own corner axis under the rolled profile.
                let arcs_ok = segs.iter().all(|seg| {
                    if let TangentChainSegKind::Arc { radius, n2_rz, .. } = seg.kind {
                        let n_r_sign = if n2_rz.0 >= 0.0 { 1.0 } else { -1.0 };
                        let r_prev_pt = radius + n_r_sign * prof.t_prev_rel.0;
                        let r_keep_pt = radius + n_r_sign * prof.t_keep_rel.0;
                        r_prev_pt > 1e-4 && r_keep_pt > 1e-4
                    } else {
                        true
                    }
                });
                if arcs_ok {
                    chain_roll = Some(prof);
                }
            }
        }
    }

    let min_seg_r = segs
        .iter()
        .map(|s| s.r_start.min(s.r_end))
        .fold(d_plane.min(d_wall), f64::min);
    let mut margin = ((if is_fillet { min_seg_r / tan_h } else { t_plane.min(t_wall) }) * 0.25)
        .clamp(1e-2, 0.5)
        * sin_h;
    if let Some(ref cr) = chain_roll {
        margin = margin.min((cr.r_prev.min(d_plane) * 0.25).clamp(1e-2, 0.35) * sin_h);
    }
    let mut min_arc_r_ref = f64::INFINITY;

    let mut has_zero_axis_chamfer = false;
    for seg in segs {
        if let TangentChainSegKind::Arc { radius, n2_rz, .. } = seg.kind {
            let n_r_sign = if n2_rz.0 >= 0.0 { 1.0 } else { -1.0 };
            let wp_r = if is_convex { -n_r_sign } else { n_r_sign };
            let seg_t_plane = if is_fillet { seg.r_start / tan_h } else { t_plane };
            let r_tp = if let Some(ref cr) = chain_roll {
                radius + n_r_sign * cr.t_prev_rel.0
            } else {
                radius + wp_r * seg_t_plane
            };
            // Allow exact `r_tp == 0` for fillets (sphere patch) AND chamfers (cone to apex)!
            let zero_axis_ok = r_tp.abs() <= 1e-4;
            if r_tp <= 1e-4 && !zero_axis_ok {
                return Err(Error::RadiusTooBig(
                    "tangent-chain fillet/chamfer radius exceeds corner arc radius",
                ));
            }
            if zero_axis_ok && !is_fillet {
                has_zero_axis_chamfer = true;
            }
            if !zero_axis_ok {
                min_arc_r_ref = min_arc_r_ref.min(radius).min(r_tp);
                let r_shift_sign = if is_convex { n_r_sign } else { -n_r_sign };
                if r_shift_sign < 0.0 {
                    let r_floor = (min_arc_r_ref * 0.3).max(1e-3);
                    margin = margin.min((min_arc_r_ref - r_floor).max(1e-4));
                }
            }
        }
    }

    // For concave chains, verify all backing points across all segments stay strictly State::In.
    if !is_convex {
        let mut d = margin;
        for _ in 0..10 {
            let mut all_in = true;
            for seg in segs {
                let (anc, nw) = match &seg.kind {
                    TangentChainSegKind::Line { p0, u_e, len, n_w, .. } => (
                        p0.translated(&Vec3::from_dir(u_e).scaled(0.5 * len)),
                        *n_w,
                    ),
                    TangentChainSegKind::Arc {
                        center,
                        z_dir,
                        x_dir,
                        y_dir,
                        radius,
                        a0,
                        a1,
                        n2_rz,
                        ..
                    } => {
                        let am = 0.5 * (a0 + a1);
                        let rh = Vec3::from_dir(x_dir)
                            .scaled(am.cos())
                            .added(&Vec3::from_dir(y_dir).scaled(am.sin()));
                        let zv = Vec3::from_dir(z_dir);
                        (
                            center.translated(&rh.scaled(*radius)),
                            rh.scaled(n2_rz.0).added(&zv.scaled(n2_rz.1)),
                        )
                    }
                };
                if let Some(ref cr) = chain_roll {
                    let h_w = nw.subtracted(&n_p.scaled(nw.dot(&n_p))).normalized()?;
                    let b_out = n_p.added(&nw).normalized()?;
                    let t_keep = anc
                        .translated(&h_w.scaled(cr.t_keep_rel.0))
                        .translated(&n_p.scaled(cr.t_keep_rel.1));
                    let t_prev = anc
                        .translated(&h_w.scaled(cr.t_prev_rel.0))
                        .translated(&n_p.scaled(cr.t_prev_rel.1));
                    let b_k = t_keep.translated(&nw.scaled(-d));
                    let b_e = anc.translated(&b_out.scaled(-d / sin_h));
                    let mid_ep = Pnt::new(
                        0.5 * (b_e.x() + t_prev.x()),
                        0.5 * (b_e.y() + t_prev.y()),
                        0.5 * (b_e.z() + t_prev.z()),
                    );
                    if classify_pnt(clf, &b_k) != State::In
                        || classify_pnt(clf, &b_e) != State::In
                        || classify_pnt(clf, &mid_ep) != State::In
                    {
                        all_in = false;
                        break;
                    }
                    continue;
                }
                let seg_r_mid = 0.5 * (seg.r_start + seg.r_end);
                let seg_tp = if is_fillet { seg_r_mid / tan_h } else { t_plane };
                let seg_tw = if is_fillet { seg_r_mid / tan_h } else { t_wall };
                let b1 = anc.translated(&nw.scaled(seg_tp)).translated(&n_p.scaled(-d));
                let b2 = anc.translated(&n_p.scaled(seg_tw)).translated(&nw.scaled(-d));
                let bc = anc.translated(&nw.scaled(-d)).translated(&n_p.scaled(-d));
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
        margin = d.max(1e-3);
    }

    let mut chord_ext = if has_zero_axis_chamfer {
        0.0
    } else {
        (d_plane.min(d_wall) * 0.15).min(margin).max(1e-3)
    };
    if !has_zero_axis_chamfer && min_arc_r_ref.is_finite() {
        let chord_len = d_plane.hypot(d_wall);
        if chord_len > 1e-9 {
            let dr_unit = d_plane / chord_len;
            if dr_unit > 1e-6 {
                chord_ext = chord_ext.min((min_arc_r_ref * 0.5) / dr_unit);
            }
        }
    }

    // If an open convex chain contains slight kinks (`> 1e-6 rad`) between consecutive segments,
    // their end profiles are tilted apart and cannot be sewn directly. Build each segment as a
    // closed solid, extend across every kinked junction (clipping outward parting kinks cleanly on
    // the exact bisector miter plane), and Fuse them into ONE watertight tool solid!
    let has_internal_kink = is_convex
        && !is_closed
        && !has_tight_eased
        && segs.len() >= 2
        && (0..(segs.len() - 1)).any(|i| {
            segs[i].t_end.dot(&segs[i + 1].t_start) < 1.0 - 1e-11
                || segs[i].n_w_end.dot(&segs[i + 1].n_w_start) < 1.0 - 1e-11
        });
    if has_internal_kink {
        let mut combined: Option<Shape> = None;
        let mut combined_blends: Vec<(usize, Shape)> = Vec::new();
        let chain_span: f64 = segs
            .iter()
            .map(|sg| sg.p_start.distance(&sg.p_end) + sg.r_start.max(sg.r_end))
            .sum();

        for (seg_pos, seg) in segs.iter().enumerate() {
            let setback = seg.r_start.max(seg.r_end).max(t_plane).max(t_wall);
            // Inspect internal junctions at start (`seg_pos - 1 -> seg_pos`) and end (`seg_pos -> seg_pos + 1`).
            let mut ext_start_len = 0.0_f64;
            let mut ext_end_len = 0.0_f64;
            let mut clip_planes: Vec<(Pnt, Vec3)> = Vec::new();

            if seg_pos > 0 {
                let prev = &segs[seg_pos - 1];
                let tau = prev.t_end.dot(&seg.t_start).clamp(-1.0, 1.0).acos();
                ext_start_len = (0.35 * setback).max(setback * (0.5 * tau).tan() + 0.25 * setback);
                if let Ok(n_bis) = prev.t_end.added(&seg.t_start).normalized() {
                    // Keep `(X - V) · n_bis >= 0` -> `n_out = -n_bis`.
                    clip_planes.push((seg.p_start, n_bis.reversed()));
                }
            }
            if seg_pos + 1 < segs.len() {
                let next = &segs[seg_pos + 1];
                let tau = seg.t_end.dot(&next.t_start).clamp(-1.0, 1.0).acos();
                ext_end_len = (0.35 * setback).max(setback * (0.5 * tau).tan() + 0.25 * setback);
                if let Ok(n_bis) = seg.t_end.added(&next.t_start).normalized() {
                    // Keep `(X - V) · n_bis <= 0` -> `n_out = +n_bis`.
                    clip_planes.push((seg.p_end, n_bis));
                }
            }

            let (mut seg_solid, mut seg_blends) = match &seg.kind {
                TangentChainSegKind::Line { p0, p1: _, u_e, len, n_w } => {
                    let ue_v = Vec3::from_dir(u_e);
                    let seg_d_plane = if is_fillet { seg.r_start } else { d_plane };
                    let seg_d_wall = if is_fillet { seg.r_start } else { d_wall };
                    let b_in = n_p.added(n_w).normalized()?.reversed();
                    let ext0 = if seg_pos == 0 {
                        safe_convex_end_extension(clf, p0, &ue_v.reversed(), &b_in, setback, *len)
                    } else {
                        ext_start_len
                    };
                    let ext1 = if seg_pos + 1 == segs.len() {
                        safe_convex_end_extension(clf, &seg.p_end, &ue_v, &b_in, setback, *len)
                    } else {
                        ext_end_len
                    };
                    let plane_origin = p0.translated(&ue_v.scaled(-ext0));
                    let h_w = n_w.subtracted(&n_p.scaled(n_w.dot(&n_p))).normalized()?;
                    let pos = Ax3::new(plane_origin, u_e.reversed(), Dir::from_vec(h_w)?)?;
                    let x_v = Vec3::from_dir(pos.x_direction());
                    let y_v = Vec3::from_dir(pos.y_direction());
                    let n1_uv = (0.0, n_p.dot(&y_v));
                    let n2_uv = (n_w.dot(&x_v), n_w.dot(&y_v));
                    let (face, blend_edge) = build_profile_face(
                        &pos,
                        (0.0, 0.0),
                        n1_uv,
                        n2_uv,
                        true,
                        is_fillet,
                        seg_d_plane,
                        seg_d_wall,
                        margin,
                        chord_ext,
                    )?;
                    let sweep_vec = ue_v.scaled(*len + ext0 + ext1);
                    let mut prism = MakePrism::new(face.as_shape(), &sweep_vec, true, true)
                        .map_err(|e| Error::Message(e.to_string()))?;
                    let mut s = prism.shape.clone();
                    let bf = prism
                        .generated(blend_edge.as_shape())
                        .ok()
                        .and_then(|v| v.into_iter().next());
                    if shape_volume(&s) < 0.0 {
                        s = s.reversed();
                    }
                    let bvec = bf.into_iter().map(|f| (seg.spec_idx, f)).collect();
                    (s, bvec)
                }
                TangentChainSegKind::Arc {
                    center,
                    z_dir,
                    x_dir,
                    y_dir,
                    radius,
                    a0,
                    a1,
                    n2_rz,
                    n_p_sign,
                    reversed_in_chain,
                } => {
                    let x_v = Vec3::from_dir(x_dir);
                    let y_v = Vec3::from_dir(y_dir);
                    let z_v = Vec3::from_dir(z_dir);
                    let n_r_sign = if n2_rz.0 >= 0.0 { 1.0 } else { -1.0 };
                    let r_hat_at = |ang: f64| x_v.scaled(ang.cos()).added(&y_v.scaled(ang.sin()));
                    let mut ang0 = *a0;
                    let mut ang1 = *a1;
                    let span = ang1 - ang0;
                    let da_tiny = (0.02 * setback / *radius).min(0.05 * span).max(1e-4);
                    let da_outer = (0.25 * setback / *radius).clamp(1e-3, 0.15);
                    let wp_r = -n_r_sign;
                    let wc_z = -*n_p_sign;

                    let da_start = if seg_pos == 0 {
                        let p_chk = if *reversed_in_chain {
                            center
                                .translated(&r_hat_at(ang1 + da_tiny).scaled(*radius + wp_r * t_plane * 0.25))
                                .translated(&z_v.scaled(wc_z * t_wall * 0.25))
                        } else {
                            center
                                .translated(&r_hat_at(ang0 - da_tiny).scaled(*radius + wp_r * t_plane * 0.25))
                                .translated(&z_v.scaled(wc_z * t_wall * 0.25))
                        };
                        if classify_pnt(clf, &p_chk) == State::Out { da_outer } else { 0.0 }
                    } else {
                        (ext_start_len / *radius).clamp(1e-3, 0.45)
                    };
                    let da_end = if seg_pos + 1 == segs.len() {
                        let p_chk = if *reversed_in_chain {
                            center
                                .translated(&r_hat_at(ang0 - da_tiny).scaled(*radius + wp_r * t_plane * 0.25))
                                .translated(&z_v.scaled(wc_z * t_wall * 0.25))
                        } else {
                            center
                                .translated(&r_hat_at(ang1 + da_tiny).scaled(*radius + wp_r * t_plane * 0.25))
                                .translated(&z_v.scaled(wc_z * t_wall * 0.25))
                        };
                        if classify_pnt(clf, &p_chk) == State::Out { da_outer } else { 0.0 }
                    } else {
                        (ext_end_len / *radius).clamp(1e-3, 0.45)
                    };
                    if *reversed_in_chain {
                        ang1 += da_start;
                        ang0 -= da_end;
                    } else {
                        ang0 -= da_start;
                        ang1 += da_end;
                    }

                    let r_hat_0 = r_hat_at(ang0);
                    let plane_z = Dir::from_vec(r_hat_0.crossed(&z_v))?;
                    let plane_x = Dir::from_vec(r_hat_0)?;
                    let pos = Ax3::new(*center, plane_z, plane_x)?;
                    let y_sign = Vec3::from_dir(pos.y_direction()).dot(&z_v);
                    let n1_uv = (0.0, *n_p_sign * y_sign);
                    let n2_uv = (n2_rz.0, n2_rz.1 * y_sign);
                    let seg_d_plane = if is_fillet { seg.r_start } else { d_plane };
                    let seg_d_wall = if is_fillet { seg.r_start } else { d_wall };
                    let (face, blend_edge) = build_profile_face(
                        &pos,
                        (*radius, 0.0),
                        n1_uv,
                        n2_uv,
                        true,
                        is_fillet,
                        seg_d_plane,
                        seg_d_wall,
                        margin,
                        chord_ext,
                    )?;
                    let ax1 = Ax1::new(*center, *z_dir);
                    let revol = MakeRevol::new(face.as_shape(), &ax1, (ang1 - ang0).min(2.0 * PI - 1e-4), true)
                        .map_err(|e| Error::Message(e.to_string()))?;
                    let raw_bf = revol.generated(blend_edge.as_shape()).into_iter().next();
                    let flat = without_placements(revol.shape())?;
                    let mut s = flat.shape().clone();
                    let bf = raw_bf.map(|f| flat.copy_of(&f).unwrap_or(f));
                    if shape_volume(&s) < 0.0 {
                        s = s.reversed();
                    }
                    let bvec = bf.into_iter().map(|f| (seg.spec_idx, f)).collect();
                    (s, bvec)
                }
            };

            for (pt_c, n_c) in clip_planes {
                let (s_cl, b_cl) =
                    clip_tagged_tool_by_halfspace(seg_solid, seg_blends, &pt_c, &n_c, chain_span)?;
                seg_solid = s_cl;
                seg_blends = b_cl;
            }
            if shape_volume(&seg_solid) < 0.0 {
                seg_solid = seg_solid.reversed();
            }

            if let Some(prev_tool) = combined {
                let bop = Fuse::new(prev_tool, seg_solid);
                if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
                    return Err(Error::NotDone("kinked tangent-chain tool fuse failed"));
                }
                let next_tool = unwrap_single_solid(bop.shape().clone())?;
                let mut next_blends = Vec::new();
                for (tag, bf) in combined_blends.into_iter().chain(seg_blends.into_iter()) {
                    let m = bop.modified(&bf);
                    if !m.is_empty() {
                        next_blends.extend(m.iter().map(|x| (tag, x.clone())));
                    } else if !bop.is_deleted(&bf) {
                        next_blends.push((tag, bf));
                    }
                }
                combined = Some(next_tool);
                combined_blends = next_blends;
            } else {
                combined = Some(seg_solid);
                combined_blends = seg_blends;
            }
        }

        let mut tool = combined.ok_or(Error::Construction("empty kinked tangent-chain tool"))?;
        let flipped = shape_volume(&tool) < 0.0;
        if flipped {
            tool = tool.reversed();
            for (_, bf) in &mut combined_blends {
                *bf = bf.reversed();
            }
        }
        return Ok((tool, combined_blends));
    }

    // Build each segment's analytic sweep/revolve and collect its outward-oriented lateral faces.
    let mut sew = Sewing::new(1e-5, true, true, true, false);
    let mut raw_blend_faces: Vec<(usize, Shape)> = Vec::with_capacity(segs.len());

    for (seg_pos, seg) in segs.iter().enumerate() {
        let keep_start_cap = !is_closed && seg_pos == 0;
        let keep_end_cap = !is_closed && seg_pos + 1 == segs.len();

        match &seg.kind {
            TangentChainSegKind::Line { p0, p1, u_e, len, n_w } => {
                let ue_v = Vec3::from_dir(u_e);
                let seg_d_plane = if is_fillet { seg.r_start } else { d_plane };
                let seg_d_wall = if is_fillet { seg.r_start } else { d_wall };
                let setback = seg.r_start.max(seg.r_end).max(d_plane).max(d_wall);
                let b_in = n_p.added(n_w).normalized()?.reversed();
                let ext0 = if keep_start_cap && is_convex {
                    safe_convex_end_extension(clf, p0, &ue_v.reversed(), &b_in, setback, *len)
                } else if keep_start_cap {
                    concave_ext.0
                } else {
                    0.0
                };
                let ext1 = if keep_end_cap && is_convex {
                    safe_convex_end_extension(clf, p1, &ue_v, &b_in, setback, *len)
                } else if keep_end_cap {
                    concave_ext.1
                } else {
                    0.0
                };

                if is_fillet && (seg.r_start - seg.r_end).abs() > 1e-9 {
                    let (seg_solid, bf_opt) = if has_tight_eased && ext0 == 0.0 && ext1 == 0.0 {
                        build_smooth_var_rad_planar_tool(
                            p0,
                            u_e,
                            *len,
                            &n_p,
                            n_w,
                            is_convex,
                            seg.r_start,
                            seg.r_end,
                            margin,
                        )?
                    } else {
                        build_var_rad_planar_tool(
                            p0,
                            u_e,
                            *len,
                            &n_p,
                            n_w,
                            is_convex,
                            seg.r_start,
                            seg.r_end,
                            ext0,
                            ext1,
                            margin,
                            false,
                        )?
                    };
                    let p_start_cap = p0.translated(&ue_v.scaled(-ext0));
                    let p_end_cap = p1.translated(&ue_v.scaled(ext1));
                    let mut ex = occt_topo::Explorer::find(&seg_solid, ShapeEnum::Face);
                    while ex.more() {
                        let f = ex.current().clone();
                        let mut is_start = false;
                        let mut is_end = false;
                        if let Ok(ff) = to_face(&f) {
                            if let (Some(hs), _) = brep_tool::surface(&ff) {
                                if let Surface::Plane(pln) = hs.as_ref() {
                                    let pn = Vec3::from_dir(pln.axis().direction());
                                    if pn.dot(&ue_v).abs() > 1.0 - 1e-4 {
                                        let po = pln.location();
                                        let ds = Vec3::from_points(&p_start_cap, po).dot(&ue_v).abs();
                                        let de = Vec3::from_points(&p_end_cap, po).dot(&ue_v).abs();
                                        if ds < 1e-4 {
                                            is_start = true;
                                        } else if de < 1e-4 {
                                            is_end = true;
                                        }
                                    }
                                }
                            }
                        }
                        if (is_start && !keep_start_cap) || (is_end && !keep_end_cap) {
                            ex.next();
                            continue;
                        }
                        if let Some(ref bf) = bf_opt {
                            if f.is_same(bf) {
                                raw_blend_faces.push((seg.spec_idx, f.clone()));
                            }
                        }
                        sew.add(&f).map_err(|e| Error::Message(e.to_string()))?;
                        ex.next();
                    }
                    continue;
                }

                let plane_origin = p0.translated(&ue_v.scaled(-ext0));
                let h_w = n_w.subtracted(&n_p.scaled(n_w.dot(&n_p))).normalized()?;
                let pos = Ax3::new(plane_origin, u_e.reversed(), Dir::from_vec(h_w)?)?;
                let x_v = Vec3::from_dir(pos.x_direction());
                let y_v = Vec3::from_dir(pos.y_direction());
                let n1_uv = (0.0, n_p.dot(&y_v));
                let n2_uv = (n_w.dot(&x_v), n_w.dot(&y_v));

                let (face, blend_edge) = if let Some(ref cr) = chain_roll {
                    let y_p = n_p.dot(&y_v);
                    let b_raw = (n1_uv.0 + n2_uv.0, n1_uv.1 + n2_uv.1);
                    let bl = b_raw.0.hypot(b_raw.1).max(1e-12);
                    let b_out_uv = (b_raw.0 / bl, b_raw.1 / bl);
                    let to_uv = |rel: (f64, f64)| (rel.0, rel.1 * y_p);
                    build_roll_onto_cyl_profile_face(
                        &pos,
                        (0.0, 0.0),
                        n2_uv,
                        b_out_uv,
                        sin_h,
                        is_convex,
                        seg_d_plane,
                        to_uv(cr.t_keep_rel),
                        to_uv(cr.t_prev_rel),
                        to_uv(cr.c_ball_rel),
                        to_uv(cr.n_prev_rel),
                        margin,
                    )?
                } else {
                    build_profile_face(
                        &pos,
                        (0.0, 0.0),
                        n1_uv,
                        n2_uv,
                        is_convex,
                        is_fillet,
                        seg_d_plane,
                        seg_d_wall,
                        margin,
                        chord_ext,
                    )?
                };

                let sweep_vec = ue_v.scaled(*len + ext0 + ext1);
                let mut prism = MakePrism::new(face.as_shape(), &sweep_vec, true, true)
                    .map_err(|e| Error::Message(e.to_string()))?;
                let mut seg_solid = prism.shape.clone();
                let f_first = prism.first_shape().map_err(|e| Error::Message(e.to_string()))?;
                let f_last = prism.last_shape().map_err(|e| Error::Message(e.to_string()))?;
                let bf_opt = prism
                    .generated(blend_edge.as_shape())
                    .ok()
                    .and_then(|v| v.into_iter().next());

                let flip = shape_volume(&seg_solid) < 0.0;
                if flip {
                    seg_solid = seg_solid.reversed();
                }

                let mut ex = occt_topo::Explorer::find(&seg_solid, ShapeEnum::Face);
                while ex.more() {
                    let f = ex.current().clone();
                    let is_start = f.is_same(&f_first);
                    let is_end = f.is_same(&f_last);
                    if (is_start && !keep_start_cap) || (is_end && !keep_end_cap) {
                        ex.next();
                        continue;
                    }
                    if let Some(ref bf) = bf_opt {
                        if f.is_same(bf) {
                            raw_blend_faces.push((seg.spec_idx, f.clone()));
                        }
                    }
                    sew.add(&f).map_err(|e| Error::Message(e.to_string()))?;
                    ex.next();
                }
            }

            TangentChainSegKind::Arc {
                center,
                z_dir,
                x_dir,
                y_dir,
                radius,
                a0,
                a1,
                n2_rz,
                n_p_sign,
                reversed_in_chain,
            } => {
                let x_v = Vec3::from_dir(x_dir);
                let y_v = Vec3::from_dir(y_dir);
                let z_v = Vec3::from_dir(z_dir);
                let n_r_sign = if n2_rz.0 >= 0.0 { 1.0 } else { -1.0 };
                let r_hat_at = |ang: f64| x_v.scaled(ang.cos()).added(&y_v.scaled(ang.sin()));

                let mut ang0 = *a0;
                let mut ang1 = *a1;
                let span = ang1 - ang0;
                let keep_a0_cap = if *reversed_in_chain { keep_end_cap } else { keep_start_cap };
                let keep_a1_cap = if *reversed_in_chain { keep_start_cap } else { keep_end_cap };

                if is_convex && (keep_a0_cap || keep_a1_cap) {
                    let setback = t_plane.max(t_wall);
                    let da_tiny = (0.02 * setback / *radius).min(0.05 * span).max(1e-4);
                    let da_ext = (0.25 * setback / *radius).clamp(1e-3, 0.15);
                    let wp_r = -n_r_sign;
                    let wc_z = -*n_p_sign;
                    if keep_a0_cap {
                        let p_before = center
                            .translated(&r_hat_at(ang0 - da_tiny).scaled(*radius + wp_r * t_plane * 0.25))
                            .translated(&z_v.scaled(wc_z * t_wall * 0.25));
                        if classify_pnt(clf, &p_before) == State::Out {
                            ang0 -= da_ext;
                        }
                    }
                    if keep_a1_cap {
                        let p_after = center
                            .translated(&r_hat_at(ang1 + da_tiny).scaled(*radius + wp_r * t_plane * 0.25))
                            .translated(&z_v.scaled(wc_z * t_wall * 0.25));
                        if classify_pnt(clf, &p_after) == State::Out {
                            ang1 += da_ext;
                        }
                    }
                }

                let r_hat_0 = r_hat_at(ang0);
                let plane_z = Dir::from_vec(r_hat_0.crossed(&z_v))?;
                let plane_x = Dir::from_vec(r_hat_0)?;
                let pos = Ax3::new(*center, plane_z, plane_x)?;
                let y_sign = Vec3::from_dir(pos.y_direction()).dot(&z_v);
                let n1_uv = (0.0, *n_p_sign * y_sign);
                let n2_uv = (n2_rz.0, n2_rz.1 * y_sign);

                let seg_d_plane = if is_fillet { seg.r_start } else { d_plane };
                let seg_d_wall = if is_fillet { seg.r_start } else { d_wall };
                let (face, blend_edge) = if let Some(ref cr) = chain_roll {
                    let y_p = *n_p_sign * y_sign;
                    let b_raw = (n1_uv.0 + n2_uv.0, n1_uv.1 + n2_uv.1);
                    let bl = b_raw.0.hypot(b_raw.1).max(1e-12);
                    let b_out_uv = (b_raw.0 / bl, b_raw.1 / bl);
                    let to_uv = |rel: (f64, f64)| (*radius + n_r_sign * rel.0, rel.1 * y_p);
                    let to_dir = |rel: (f64, f64)| (n_r_sign * rel.0, rel.1 * y_p);
                    build_roll_onto_cyl_profile_face(
                        &pos,
                        (*radius, 0.0),
                        n2_uv,
                        b_out_uv,
                        sin_h,
                        is_convex,
                        seg_d_plane,
                        to_uv(cr.t_keep_rel),
                        to_uv(cr.t_prev_rel),
                        to_uv(cr.c_ball_rel),
                        to_dir(cr.n_prev_rel),
                        margin,
                    )?
                } else {
                    build_profile_face(
                        &pos,
                        (*radius, 0.0),
                        n1_uv,
                        n2_uv,
                        is_convex,
                        is_fillet,
                        seg_d_plane,
                        seg_d_wall,
                        margin,
                        chord_ext,
                    )?
                };

                let ax1 = Ax1::new(*center, *z_dir);
                let revol = MakeRevol::new(face.as_shape(), &ax1, ang1 - ang0, true)
                    .map_err(|e| Error::Message(e.to_string()))?;
                let raw_first = revol.first_shape().cloned();
                let raw_last = revol.last_shape().cloned();
                let raw_bf = revol.generated(blend_edge.as_shape()).into_iter().next();

                let flat = without_placements(revol.shape())?;
                let mut seg_solid = flat.shape().clone();
                let map_f = |opt: Option<Shape>| opt.map(|s| flat.copy_of(&s).unwrap_or(s));
                let f_first = map_f(raw_first);
                let f_last = map_f(raw_last);
                let bf_opt = map_f(raw_bf);

                if shape_volume(&seg_solid) < 0.0 {
                    seg_solid = seg_solid.reversed();
                }

                let mut ex = occt_topo::Explorer::find(&seg_solid, ShapeEnum::Face);
                while ex.more() {
                    let f = ex.current().clone();
                    let is_a0 = f_first.as_ref().is_some_and(|ff| f.is_same(ff));
                    let is_a1 = f_last.as_ref().is_some_and(|fl| f.is_same(fl));
                    if (is_a0 && !keep_a0_cap) || (is_a1 && !keep_a1_cap) {
                        ex.next();
                        continue;
                    }
                    if let Some(ref bf) = bf_opt {
                        if f.is_same(bf) {
                            raw_blend_faces.push((seg.spec_idx, f.clone()));
                        }
                    }
                    sew.add(&f).map_err(|e| Error::Message(e.to_string()))?;
                    ex.next();
                }
            }
        }
    }

    sew.perform().map_err(|e| Error::Message(e.to_string()))?;
    if sew.nb_free_edges() > 0 {
        return Err(Error::Construction(
            "tangent-chain ring tool sewing left free boundary edges",
        ));
    }

    let sewed = sew.sewed_shape().clone();
    let mut sh_map = IndexedMapOfShape::new();
    top_exp::map_shapes(&sewed, ShapeEnum::Shell, &mut sh_map);
    if sh_map.extent() == 0 {
        return Err(Error::Construction("tangent-chain sewing produced no shell"));
    }
    let sh = to_shell(sh_map.find_key(1))?;
    sh.as_shape().set_closed(true);
    let mut tool = MakeSolid::from_shells(&[sh])?.solid().clone().into_shape();
    let flipped = shape_volume(&tool) < 0.0;
    if flipped {
        tool = tool.reversed();
    }
    if shape_volume(&tool) <= 1e-12 {
        return Err(Error::Construction("degenerate tangent-chain tool solid"));
    }

    let mut mapped_blends = Vec::with_capacity(raw_blend_faces.len());
    for (spec_idx, bf) in raw_blend_faces {
        let mut m = sew.modified_sub_shape(&bf).unwrap_or(bf);
        if flipped {
            m = m.reversed();
        }
        mapped_blends.push((spec_idx, m));
    }

    Ok((tool, mapped_blends))
}

/// Match a `RollingBall` chain's edges and adjacent faces geometrically on `current`, enforcing
/// consistent `(f1, f2)` ordering across all segments in the chain.
fn match_rolling_ball_segments(
    current: &Shape,
    prepared: &[PreparedSpec],
    spec_indices: &[usize],
    reversed_flags: &[bool],
) -> Result<Vec<RollingBallSegment>> {
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(current, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    let mut em = IndexedMapOfShape::new();
    top_exp::map_shapes(current, ShapeEnum::Edge, &mut em);
    let mut cur_edges: Vec<Edge> = Vec::with_capacity(em.extent());
    for i in 1..=em.extent() {
        if let Ok(e) = to_edge(em.find_key(i)) {
            if !brep_tool::degenerated(&e) {
                cur_edges.push(e);
            }
        }
    }

    let mut segments: Vec<RollingBallSegment> = Vec::with_capacity(spec_indices.len());
    for (&sp_idx, &want_rev) in spec_indices.iter().zip(reversed_flags.iter()) {
        let (p_start, p_mid, p_end, n1_mid_out, n2_mid_out, is_self_closed) =
            match &prepared[sp_idx].geom {
                PreparedGeom::RollingBall {
                    p_start,
                    p_mid,
                    p_end,
                    n1_mid_out,
                    n2_mid_out,
                    is_self_closed,
                    ..
                } => (*p_start, *p_mid, *p_end, *n1_mid_out, *n2_mid_out, *is_self_closed),
                PreparedGeom::PlanarPlanar { p0, p1, n1, n2, .. } => {
                    let pm = Pnt::new(
                        0.5 * (p0.x() + p1.x()),
                        0.5 * (p0.y() + p1.y()),
                        0.5 * (p0.z() + p1.z()),
                    );
                    (*p0, pm, *p1, *n1, *n2, false)
                }
                _ => {
                    return Err(Error::Construction(
                        "expected RollingBall or PlanarPlanar spec",
                    ));
                }
            };

        let mut matched: Option<(Edge, bool)> = None;
        let mut best_err = 1e-2;
        for e in &cur_edges {
            let Ok(bac) = BRepAdaptorCurve::new(e) else { continue };
            let (u0, u1) = (bac.first_parameter(), bac.last_parameter());
            let (Ok(qs), Ok(qm), Ok(qe)) = (bac.d0(u0), bac.d0(0.5 * (u0 + u1)), bac.d0(u1)) else {
                continue;
            };
            let d_mid = qm.distance(&p_mid);
            if is_self_closed {
                let d_s = qs.distance(&p_start).min(qe.distance(&p_start));
                let err = d_mid + d_s;
                if err < best_err {
                    best_err = err;
                    matched = Some((e.clone(), want_rev));
                }
            } else {
                let err_fwd = qs.distance(&p_start) + qe.distance(&p_end) + d_mid;
                let err_rev = qs.distance(&p_end) + qe.distance(&p_start) + d_mid;
                if err_fwd < best_err && err_fwd <= err_rev {
                    best_err = err_fwd;
                    matched = Some((e.clone(), want_rev));
                } else if err_rev < best_err {
                    best_err = err_rev;
                    matched = Some((e.clone(), !want_rev));
                }
            }
        }

        let Some((cur_edge, seg_rev)) = matched else {
            return Err(Error::NotDone(
                "rolling-ball curved edge no longer present on solid",
            ));
        };
        let eidx = ef.find_index(cur_edge.as_shape());
        if eidx == 0 {
            return Err(Error::NoSuchObject("rolling-ball edge missing from edge-face map"));
        }
        let adj = ef.find_from_index(eidx);
        if adj.len() != 2 || adj[0].is_same(&adj[1]) {
            return Err(Error::NotImplemented(
                "rolling-ball edge does not have two distinct adjacent faces",
            ));
        }
        let fa = to_face(&adj[0])?;
        let fb = to_face(&adj[1])?;

        let (Some(sa), _) = brep_tool::surface(&fa) else {
            return Err(Error::Construction("missing surface on face A"));
        };
        let (Some(sb), _) = brep_tool::surface(&fb) else {
            return Err(Error::Construction("missing surface on face B"));
        };
        let bac_cur = BRepAdaptorCurve::new(&cur_edge)?;
        let t_mid = 0.5 * (bac_cur.first_parameter() + bac_cur.last_parameter());
        let (ua, va) =
            project_pnt_on_surface(sa.as_ref(), Some(&fa), Some(&cur_edge), Some(t_mid), &p_mid)
                .ok_or(Error::NotDone("failed to project midpoint onto face A"))?;
        let (ub, vb) =
            project_pnt_on_surface(sb.as_ref(), Some(&fb), Some(&cur_edge), Some(t_mid), &p_mid)
                .ok_or(Error::NotDone("failed to project midpoint onto face B"))?;
        let da = sa.d1(ua, va)?;
        let db = sb.d1(ub, vb)?;
        let na_g = da.d1u.crossed(&da.d1v).normalized()?;
        let nb_g = db.d1u.crossed(&db.d1v).normalized()?;

        let score_direct = na_g.dot(&n1_mid_out).abs() + nb_g.dot(&n2_mid_out).abs();
        let score_swapped = na_g.dot(&n2_mid_out).abs() + nb_g.dot(&n1_mid_out).abs();
        let (mut f1, mut f2, mut s1_out, mut s2_out) = if score_direct >= score_swapped {
            (
                fa,
                fb,
                if na_g.dot(&n1_mid_out) >= 0.0 { 1.0 } else { -1.0 },
                if nb_g.dot(&n2_mid_out) >= 0.0 { 1.0 } else { -1.0 },
            )
        } else {
            (
                fb,
                fa,
                if nb_g.dot(&n1_mid_out) >= 0.0 { 1.0 } else { -1.0 },
                if na_g.dot(&n2_mid_out) >= 0.0 { 1.0 } else { -1.0 },
            )
        };

        // Ensure all segments in a chain align f1/f2 consistently (and when all segments share
        // one common base face across multiple wall faces, put that common face in f1!).
        if segments.len() == 1 {
            let first = &mut segments[0];
            let shares_f1 = f1.as_shape().is_same(first.f1.as_shape())
                || f2.as_shape().is_same(first.f1.as_shape());
            let shares_f2 = f1.as_shape().is_same(first.f2.as_shape())
                || f2.as_shape().is_same(first.f2.as_shape());
            if !shares_f1 && shares_f2 {
                std::mem::swap(&mut first.f1, &mut first.f2);
                std::mem::swap(&mut first.s1_out, &mut first.s2_out);
            }
        }
        if let Some(first_seg) = segments.first() {
            if f2.as_shape().is_same(first_seg.f1.as_shape())
                || (f1.as_shape().is_same(first_seg.f2.as_shape())
                    && !f1.as_shape().is_same(first_seg.f1.as_shape()))
            {
                std::mem::swap(&mut f1, &mut f2);
                std::mem::swap(&mut s1_out, &mut s2_out);
            }
        }

        segments.push(RollingBallSegment {
            edge: cur_edge,
            f1,
            f2,
            reversed: seg_rev,
            s1_out,
            s2_out,
        });
    }
    Ok(segments)
}

/// Resolve `(d_f1, d_f2)` chamfer distances aligned with `segments[0].f1` / `segments[0].f2`
/// after `match_rolling_ball_segments` (which may swap `f1 <-> f2` so a common face sits in `f1`).
fn resolve_rolling_ball_chamfer_dists(
    prepared: &[PreparedSpec],
    spec_indices: &[usize],
    segments: &[RollingBallSegment],
    r1: f64,
    r2: f64,
) -> (f64, f64) {
    let (mut d_f1, mut d_f2) = (r1, r2);
    if let Some(sp0) = spec_indices.first().map(|&idx| &prepared[idx]) {
        if let OpParams::Chamfer {
            method,
            d1,
            d2,
            angle,
            ref_face_fp: Some(rf),
            ..
        } = &sp0.op
        {
            let fp1 = FaceFingerprint::from_face(&segments[0].f1);
            let fp2 = FaceFingerprint::from_face(&segments[0].f2);
            let any_f1 = segments
                .iter()
                .any(|seg| rf.matches(&FaceFingerprint::from_face(&seg.f1)));
            let any_f2 = segments
                .iter()
                .any(|seg| rf.matches(&FaceFingerprint::from_face(&seg.f2)));
            let theta = match &sp0.geom {
                PreparedGeom::RollingBall { n1_mid_out, n2_mid_out, .. } => {
                    PI - n1_mid_out.dot(n2_mid_out).clamp(-1.0 + 1e-6, 1.0 - 1e-6).acos()
                }
                _ => std::f64::consts::FRAC_PI_2,
            };
            if let Ok((a, b)) = resolve_chamfer_dists(
                *method,
                *d1,
                *d2,
                *angle,
                None,
                &fp1,
                &fp2,
                theta,
            ) {
                if any_f2 && !any_f1 {
                    d_f1 = b;
                    d_f2 = a;
                } else {
                    d_f1 = a;
                    d_f2 = b;
                }
            }
        }
    }
    (d_f1, d_f2)
}

/// Apply direct face modification tracking (`mod_pairs`) across a non-BOP topological rebuild.
fn apply_direct_mod_tracks(
    gen_tracks: &mut [(Shape, Vec<Shape>)],
    mod_tracks: &mut [(Shape, Vec<Shape>)],
    mod_pairs: &[(Shape, Shape)],
    gone: Option<&Shape>,
) {
    // A face may have fallen into several.
    let lookup = |s: &Shape| -> Vec<Shape> {
        let of = mod_pairs.iter().filter(|(old_f, _)| s.is_same(old_f));
        of.map(|(_, new_f)| new_f.clone()).collect()
    };
    let gone = |s: &Shape| gone.is_some_and(|f| s.is_same(f));
    for (_, shapes) in gen_tracks {
        advance_history_shapes(shapes, lookup, gone);
    }
    for (_, shapes) in mod_tracks {
        advance_history_shapes(shapes, lookup, gone);
    }
}

/// Merge pairs of parallel convex `PlanarPlanar` fillet edges that share a narrow intermediate
/// planar face completely swallowed by the rolling ball (e.g., `fillet/round-swallowing-a-tiny-face`).
fn merge_swallowed_tiny_face_specs(prepared: &mut Vec<PreparedSpec>) {
    let mut merged = true;
    while merged {
        merged = false;
        'outer: for i in 0..prepared.len() {
            for j in (i + 1)..prepared.len() {
                let (
                    PreparedGeom::PlanarPlanar {
                        p0: pa0,
                        p1: _pa1,
                        u_e: ua,
                        len: la,
                        n1: na1,
                        n2: na2,
                        f1_fp: fa1,
                        f2_fp: fa2,
                        is_convex: true,
                        ..
                    },
                    OpParams::Fillet { r1: ra, variable: false, .. },
                    PreparedGeom::PlanarPlanar {
                        p0: pb0,
                        p1: pb1,
                        u_e: ub,
                        len: lb,
                        n1: nb1,
                        n2: nb2,
                        f1_fp: fb1,
                        f2_fp: fb2,
                        is_convex: true,
                        ..
                    },
                    OpParams::Fillet { r1: rb, variable: false, .. },
                ) = (&prepared[i].geom, &prepared[i].op, &prepared[j].geom, &prepared[j].op)
                else {
                    continue;
                };
                if (ra - rb).abs() > 1e-6 || (la - lb).abs() > 1e-4 {
                    continue;
                }
                let udot = ua.dot(ub);
                if udot.abs() < 1.0 - 1e-4 {
                    continue;
                }
                let r = *ra;
                // Identify the shared intermediate face `F_mid` and the two outer faces `(F_left, F_right)`.
                let shared = if fa1.matches(fb1) {
                    Some((na1, na2, fa2, nb2, fb2, &prepared[i].orig_f2, &prepared[j].orig_f2))
                } else if fa1.matches(fb2) {
                    Some((na1, na2, fa2, nb1, fb1, &prepared[i].orig_f2, &prepared[j].orig_f1))
                } else if fa2.matches(fb1) {
                    Some((na2, na1, fa1, nb2, fb2, &prepared[i].orig_f1, &prepared[j].orig_f2))
                } else if fa2.matches(fb2) {
                    Some((na2, na1, fa1, nb1, fb1, &prepared[i].orig_f1, &prepared[j].orig_f1))
                } else {
                    None
                };
                let Some((n_mid, n_left, fp_left, n_right, fp_right, orig_fl, orig_fr)) = shared
                else {
                    continue;
                };

                // Align pb0/pb1 along ua and verify both edges span the same axial interval!
                let ue_v = Vec3::from_dir(ua);
                let (qb0, _qb1) = if udot >= 0.0 { (*pb0, *pb1) } else { (*pb1, *pb0) };
                let dz = Vec3::from_points(pa0, &qb0).dot(&ue_v);
                if dz.abs() > 1e-4 {
                    continue;
                }
                let width = pa0.distance(&qb0);
                let tan_a = (0.5 * (PI - n_left.dot(n_mid).clamp(-1.0, 1.0).acos())).tan();
                let tan_b = (0.5 * (PI - n_right.dot(n_mid).clamp(-1.0, 1.0).acos())).tan();
                if r / tan_a.max(1e-6) + r / tan_b.max(1e-6) < width + 1e-6 {
                    continue;
                }
                // Compute virtual intersection point `v0` of outer planes `F_left` (through pa0)
                // and `F_right` (through qb0) in the cross-section plane perpendicular to `ua`!
                let ndot_lr = n_left.dot(n_right).clamp(-1.0 + 1e-6, 1.0 - 1e-6);
                let det = 1.0 - ndot_lr * ndot_lr;
                if det < 1e-6 {
                    continue;
                }
                let d_l = Vec3::from_points(pa0, &qb0).dot(n_right); // (qb0 - pa0) · n_right
                // Solve (v0 - pa0) · n_left = 0 and (v0 - pa0) · n_right = d_l, (v0 - pa0) · ue_v = 0:
                // Let v0 - pa0 = alpha * n_left + beta * n_right:
                //   alpha + beta * ndot = 0 => alpha = -beta * ndot
                //   alpha * ndot + beta = d_l => beta * (1 - ndot^2) = d_l
                let beta = d_l / det;
                let alpha = -beta * ndot_lr;
                let v0 = pa0.translated(&n_left.scaled(alpha).added(&n_right.scaled(beta)));
                let v1 = v0.translated(&ue_v.scaled(*la));

                // Verify rolling-ball center `C = v0 - (r / sin(theta_lr/2)) * normalize(n_left + n_right)`
                // lies strictly on the solid side of `F_mid` at distance > r (meaning the ball passes
                // completely clear of `F_mid` and swallows it!).
                let theta_lr = PI - ndot_lr.acos();
                let sin_h = (0.5 * theta_lr).sin();
                let Ok(b_out) = n_left.added(n_right).normalized() else { continue };
                let center = v0.translated(&b_out.scaled(-r / sin_h));
                let dist_to_mid = Vec3::from_points(pa0, &center).dot(n_mid);
                if dist_to_mid >= -r - 1e-5 {
                    continue;
                }

                // Replace specs i and j with the single virtual outer-corner PlanarPlanar spec!
                let merged_spec = PreparedSpec {
                    orig_edge: prepared[i].orig_edge.clone(),
                    orig_f1: orig_fl.clone(),
                    orig_f2: orig_fr.clone(),
                    op: prepared[i].op.clone(),
                    geom: PreparedGeom::PlanarPlanar {
                        p0: v0,
                        p1: v1,
                        u_e: *ua,
                        len: *la,
                        n1: *n_left,
                        n2: *n_right,
                        f1_fp: fp_left.clone(),
                        f2_fp: fp_right.clone(),
                        is_convex: true,
                        swallowed_tiny_face: true,
                    },
                };
                prepared.remove(j);
                prepared[i] = merged_spec;
                merged = true;
                break 'outer;
            }
        }
    }
}

/// Build the concave constant-radius fillets that meet each other at sharp corners, and the chains
/// of edges in line, concave or convex, that go from face to face, each connected group at once
/// (`corner_network`), take them off `prepared` and put their faces on the tracks. Gives the volume
/// of `current` when it changed.
///
/// A chain, or a group between planes, that the network turns down goes on to the steps below, whose
/// tool solids meet along planes there. Between curved faces they do not (their flat ends would stay in the
/// result): there the refusal is the answer.
fn round_corner_networks(
    unwrapped: &Shape,
    current: &mut Shape,
    prepared: &mut Vec<PreparedSpec>,
    gen_tracks: &mut Vec<(Shape, Vec<Shape>)>,
    mod_tracks: &mut [(Shape, Vec<Shape>)],
) -> Result<Option<f64>> {
    let radius = |sp: &PreparedSpec, convex: bool| -> Option<f64> {
        let OpParams::Fillet { r1, r2, variable: false, .. } = sp.op else { return None };
        let ours = match sp.geom {
            PreparedGeom::PlanarPlanar { swallowed_tiny_face, is_convex, .. } => {
                is_convex == convex && !swallowed_tiny_face
            }
            PreparedGeom::PlanarCylinderLine { is_convex, .. }
            | PreparedGeom::AxisymmetricCircle { is_convex, .. }
            | PreparedGeom::RollingBall { is_convex, .. } => is_convex == convex,
        };
        (ours && r1 == r2).then_some(r1)
    };
    let count = |convex| prepared.iter().filter(|sp| radius(sp, convex).is_some()).count();
    if count(false) < 2 && count(true) < 2 {
        return Ok(None);
    }
    // The same edges on `current`, whose locations are baked in.
    let (mut before, mut after) = (IndexedMapOfShape::new(), IndexedMapOfShape::new());
    top_exp::map_shapes(unwrapped, ShapeEnum::Edge, &mut before);
    top_exp::map_shapes(current, ShapeEnum::Edge, &mut after);
    if before.extent() != after.extent() {
        return Ok(None);
    }
    let on_current = |e: &Edge| match before.find_index(e.as_shape()) {
        0 => None,
        i => Some(after.find_key(i).clone()),
    };
    let mut networks = Vec::new();
    for convex in [false, true] {
        let (mut wanted, mut which, mut others) = (Vec::new(), Vec::new(), Vec::new());
        for (i, sp) in prepared.iter().enumerate() {
            let Some(e) = on_current(&sp.orig_edge) else { return Ok(None) };
            match radius(sp, convex) {
                Some(r) => {
                    wanted.push((e, r));
                    which.push(i);
                }
                None => others.push(e),
            }
        }
        for net in corner_network::networks(current, &wanted, &others, convex)? {
            let edges: Vec<(Shape, f64)> = net.edges.iter().map(|&k| wanted[k].clone()).collect();
            let specs: Vec<usize> = net.edges.iter().map(|&k| which[k]).collect();
            networks.push((net, edges, specs));
        }
    }
    if networks.is_empty() {
        return Ok(None);
    }
    let (mut corners_before, mut corners_after) = (IndexedMapOfShape::new(), IndexedMapOfShape::new());
    top_exp::map_shapes(unwrapped, ShapeEnum::Vertex, &mut corners_before);
    top_exp::map_shapes(current, ShapeEnum::Vertex, &mut corners_after);
    let mut vol: Option<f64> = None;
    let mut built: Vec<usize> = Vec::new();
    for (net, edges, specs) in networks {
        let out = match corner_network::round_network(current, &edges, net.convex) {
            Ok(out) => out,
            Err(_) if net.optional => continue,
            Err(e) => return Err(e),
        };
        let vol_before = vol.unwrap_or_else(|| shape_volume(current));
        let vol_after = shape_volume(&out.solid);
        let mut grown = if net.convex { vol_before - vol_after } else { vol_after - vol_before };
        if grown <= 1e-12 {
            // On trimmed splines the quick volume may be off by more than a round is worth.
            if let Ok(more) = volume_between(current, &out.solid) {
                grown = if net.convex { -more } else { more };
            }
        }
        if !grown.is_finite() || grown <= 1e-12 {
            if net.optional {
                continue;
            }
            return Err(Error::NotDone("concave fillet/chamfer did not add material"));
        }
        apply_direct_mod_tracks(gen_tracks, mod_tracks, &out.modified, out.gone.as_ref());
        for (&i, blend) in specs.iter().zip(&out.blends) {
            built.push(i);
            gen_tracks.push((prepared[i].orig_edge.as_shape().clone(), blend.clone()));
        }
        for (v, patch) in out.patches {
            let v = match corners_after.find_index(&v) {
                0 => v,
                i => corners_before.find_key(i).clone(),
            };
            gen_tracks.push((v, vec![patch]));
        }
        vol = Some(vol_after);
        *current = out.solid;
    }
    let mut i = 0;
    prepared.retain(|_| {
        i += 1;
        !built.contains(&(i - 1))
    });
    Ok(vol)
}

/// Exact 3-primitive analytic terminal-sphere corner solver for a 2-spec tangent chain
/// `(PlanarPlanar upright, RollingBall Cyl–Cyl crease)` where the upright fillet radius `rr`
/// reaches or exceeds the earlier rounds' radius (`rr >= min(R1, R2) * (1 - 1e-3)`).
///
/// The ball runs up the upright to the last ball `P` touching both walls and the common cap plane
/// `F_cap`, terminating cleanly with `Sphere(P, rr)` via the exact capsule-complement tool
/// `Tool = (Col \ Cyl) \ Sphere(P, rr)`.
fn try_apply_crease_terminal_sphere_fillets(
    current: &mut Shape,
    current_vol: &mut Option<f64>,
    prepared: &mut Vec<PreparedSpec>,
    gen_tracks: &mut Vec<(Shape, Vec<Shape>)>,
    mod_tracks: &mut Vec<(Shape, Vec<Shape>)>,
) -> Result<()> {
    let solve_3x3 = |a: Vec3, da: f64, b: Vec3, db: f64, c: Vec3, dc: f64| -> Option<Pnt> {
        let bc = b.crossed(&c);
        let det = a.dot(&bc);
        if det.abs() < 1e-10 {
            return None;
        }
        let ca = c.crossed(&a);
        let ab = a.crossed(&b);
        let p = bc.scaled(da).added(&ca.scaled(db)).added(&ab.scaled(dc)).scaled(1.0 / det);
        Some(Pnt::new(p.x(), p.y(), p.z()))
    };

    loop {
        let vol_before = current_vol.unwrap_or_else(|| shape_volume(current));
        let vol_sign = if vol_before >= 0.0 { 1.0 } else { -1.0 };

        // Find a matching `(i_up, i_cr)` pair in `prepared`.
        let mut found_pair: Option<(
            usize,
            usize,
            Pnt,
            Pnt,
            Pnt,
            Vec3,
            Vec3,
            Vec3,
            f64,
            Option<f64>,
            bool,
        )> = None;

        'search: for i_up in 0..prepared.len() {
            let (
                OpParams::Fillet { r1: rr, variable: false, .. },
                PreparedGeom::PlanarPlanar {
                    p0,
                    p1,
                    n1,
                    n2,
                    is_convex,
                    swallowed_tiny_face: false,
                    ..
                },
            ) = (&prepared[i_up].op, &prepared[i_up].geom)
            else {
                continue;
            };
            let rr = *rr;
            let is_convex = *is_convex;
            let (p0, p1, n1, n2) = (*p0, *p1, *n1, *n2);

            for i_cr in 0..prepared.len() {
                if i_cr == i_up {
                    continue;
                }
                let (
                    OpParams::Fillet { r1: rr2, variable: false, .. },
                    PreparedGeom::RollingBall {
                        p_start,
                        p_end,
                        f1_fp: cf1,
                        f2_fp: cf2,
                        is_convex: cr_conv,
                        is_self_closed: false,
                        ..
                    },
                ) = (&prepared[i_cr].op, &prepared[i_cr].geom)
                else {
                    continue;
                };
                if *cr_conv != is_convex || (*rr2 - rr).abs() > 1e-6 {
                    continue;
                }

                // Match junction endpoint between upright and crease.
                let (p_far, p_junc, p_cap_tip) = if p_start.distance(&p1) < 1e-3 {
                    (p0, p1, *p_end)
                } else if p_end.distance(&p1) < 1e-3 {
                    (p0, p1, *p_start)
                } else if p_start.distance(&p0) < 1e-3 {
                    (p1, p0, *p_end)
                } else if p_end.distance(&p0) < 1e-3 {
                    (p1, p0, *p_start)
                } else {
                    continue;
                };

                // Inspect the two cylinder faces adjacent to the crease on `current`.
                let mut cyl_info: Vec<(Pnt, Vec3, f64, bool)> = Vec::new();
                let mut ex_f = occt_topo::Explorer::find(current, ShapeEnum::Face);
                while ex_f.more() {
                    let f_sh = ex_f.current().clone();
                    ex_f.next();
                    let Ok(face) = to_face(&f_sh) else { continue };
                    let fp = FaceFingerprint::from_face(&face);
                    if !fp.matches(cf1) && !fp.matches(cf2) {
                        continue;
                    }
                    let (Some(hs), loc) = brep_tool::surface(&face) else { continue };
                    let hs_w = if loc.is_identity() {
                        hs
                    } else if let Ok(s) = hs.transformed(loc.transformation()) {
                        Arc::new(s)
                    } else {
                        continue;
                    };
                    if let Surface::Cylinder(cyl) = hs_w.as_ref() {
                        let pos = cyl.position();
                        let handed = if pos.direct() { 1.0 } else { -1.0 };
                        let s_ori = if f_sh.orientation() == Orientation::Reversed { -1.0 } else { 1.0 };
                        let c_conv = handed * s_ori * vol_sign > 0.0;
                        cyl_info.push((
                            *pos.location(),
                            Vec3::from_dir(pos.direction()),
                            cyl.radius(),
                            c_conv,
                        ));
                    }
                }
                if cyl_info.len() < 2 {
                    continue;
                }
                if !cyl_info.iter().all(|c| c.3 == is_convex) {
                    continue;
                }
                let r_min_prev = cyl_info.iter().map(|c| c.2).fold(f64::INFINITY, f64::min);
                let r_max_prev = cyl_info.iter().map(|c| c.2).fold(0.0_f64, f64::max);
                if rr < r_min_prev * (1.0 - 1e-3) {
                    continue;
                }
                let ease_to_r = if rr > r_min_prev + 1e-4 && (r_max_prev - r_min_prev).abs() < 1e-3 {
                    Some(r_min_prev)
                } else {
                    None
                };

                // Locate the common planar cap face touching `p_cap_tip` and tangent to both cylinders.
                let Ok(u_up) = Vec3::from_points(&p_far, &p_junc).normalized() else { continue };
                let mut cap_plane: Option<(Pnt, Vec3)> = None;
                let mut ex_cf = occt_topo::Explorer::find(current, ShapeEnum::Face);
                while ex_cf.more() {
                    let f_sh = ex_cf.current().clone();
                    ex_cf.next();
                    let Ok(face) = to_face(&f_sh) else { continue };
                    let mut touches_tip = false;
                    let mut ex_v = occt_topo::Explorer::find(&f_sh, ShapeEnum::Vertex);
                    while ex_v.more() {
                        if let Ok(v) = occt_topo::topods::vertex(ex_v.current()) {
                            if brep_tool::pnt(&v).distance(&p_cap_tip) < 1e-3 {
                                touches_tip = true;
                                break;
                            }
                        }
                        ex_v.next();
                    }
                    if !touches_tip {
                        continue;
                    }
                    let (Some(hs), loc) = brep_tool::surface(&face) else { continue };
                    let hs_w = if loc.is_identity() {
                        hs
                    } else if let Ok(s) = hs.transformed(loc.transformation()) {
                        Arc::new(s)
                    } else {
                        continue;
                    };
                    if let Surface::Plane(pl) = hs_w.as_ref() {
                        let handed = if pl.position().direct() { 1.0 } else { -1.0 };
                        let s_ori = if f_sh.orientation() == Orientation::Reversed { -1.0 } else { 1.0 };
                        let n_cap = Vec3::from_dir(pl.position().direction())
                            .scaled(handed * s_ori * vol_sign);
                        if n_cap.dot(&u_up).abs() < 0.5 {
                            continue;
                        }
                        // Verify both cylinders are tangent to this cap plane.
                        let d_cap = n_cap.x() * p_cap_tip.x()
                            + n_cap.y() * p_cap_tip.y()
                            + n_cap.z() * p_cap_tip.z();
                        let c_sign = if is_convex { -1.0 } else { 1.0 };
                        let all_tan = cyl_info.iter().all(|(cloc, cdir, crad, _)| {
                            n_cap.dot(cdir).abs() < 1e-3
                                && ((n_cap.x() * cloc.x() + n_cap.y() * cloc.y() + n_cap.z() * cloc.z()
                                    - d_cap)
                                    - c_sign * crad)
                                    .abs()
                                    < 1e-3
                        });
                        if all_tan {
                            cap_plane = Some((p_cap_tip, n_cap));
                            break;
                        }
                    }
                }
                let Some((p_cap, n_cap)) = cap_plane else {
                    continue;
                };

                found_pair = Some((
                    i_up, i_cr, p_far, p_junc, p_cap, n1, n2, n_cap, rr, ease_to_r, is_convex,
                ));
                break 'search;
            }
        }

        let Some((i_up, i_cr, p_far, p_junc, p_cap, n1, n2, n_cap, rr, ease_to_r, is_convex)) =
            found_pair
        else {
            break;
        };

        let u_up = Vec3::from_points(&p_far, &p_junc).normalized()?;
        let ndot = n1.dot(&n2).clamp(-1.0 + 1e-9, 1.0 - 1e-9);
        let theta = PI - ndot.acos();
        let sin_h = (0.5 * theta).sin();
        if sin_h < 1e-4 {
            break;
        }
        let b_out = n1.added(&n2).normalized()?;
        let c_sign = if is_convex { -1.0 } else { 1.0 };
        let s_m = if is_convex { 1.0 } else { -1.0 };

        let d1 = n1.x() * p_far.x() + n1.y() * p_far.y() + n1.z() * p_far.z();
        let d2 = n2.x() * p_far.x() + n2.y() * p_far.y() + n2.z() * p_far.z();
        let d_cap = n_cap.x() * p_cap.x() + n_cap.y() * p_cap.y() + n_cap.z() * p_cap.z();
        let Some(p_ball) = solve_3x3(
            n1,
            d1 + c_sign * rr,
            n2,
            d2 + c_sign * rr,
            n_cap,
            d_cap + c_sign * rr,
        ) else {
            break;
        };
        let t_p = Vec3::from_points(&p_far, &p_ball).dot(&u_up);
        let t_cap = Vec3::from_points(&p_far, &p_cap).dot(&u_up);
        if t_p <= 1e-4 || t_cap <= t_p + 1e-4 {
            break;
        }

        let mut clf = SolidClassifier::new(current).map_err(|e| Error::Message(e.to_string()))?;
        let mut m = (0.25 * rr).clamp(0.05, 0.5);
        if !is_convex {
            let p_mid = p_far.translated(&u_up.scaled(0.5 * t_p));
            let t1_mid = p_mid
                .translated(&u_up.scaled(0.0))
                .translated(&Vec3::from_points(&p_mid, &p_ball).subtracted(&u_up.scaled(0.5 * t_p)))
                .translated(&n1.scaled(-c_sign * rr));
            let t2_mid = p_mid
                .translated(&Vec3::from_points(&p_mid, &p_ball).subtracted(&u_up.scaled(0.5 * t_p)))
                .translated(&n2.scaled(-c_sign * rr));
            for _ in 0..10 {
                let b1 = t1_mid.translated(&n1.scaled(-m));
                let b2 = t2_mid.translated(&n2.scaled(-m));
                let be = p_mid.translated(&b_out.scaled(-m / sin_h));
                let b_cap = p_ball.translated(&n_cap.scaled(-(rr + m)));
                if classify_pnt(&mut clf, &b1) == State::In
                    && classify_pnt(&mut clf, &b2) == State::In
                    && classify_pnt(&mut clf, &be) == State::In
                    && classify_pnt(&mut clf, &b_cap) == State::In
                {
                    break;
                }
                m *= 0.5;
                if m < 1e-3 {
                    break;
                }
            }
            m = m.max(1e-3);
        }

        let ext_far = if is_convex {
            safe_convex_end_extension(
                &mut clf,
                &p_far,
                &u_up.reversed(),
                &b_out.reversed(),
                rr / (0.5 * theta).tan(),
                p_far.distance(&p_junc),
            )
        } else {
            0.0
        };
        let ext_cap = if is_convex { (0.25 * rr).clamp(0.05, 0.5) } else { m };
        let z_start = -ext_far;
        let z_end = t_cap + ext_cap;

        let make_col = |p_center_ref: Pnt, r_col: f64, t0: f64, t1_end: f64| -> Result<Shape> {
            let orig_c = p_far.translated(&u_up.scaled(t0));
            let v_op = Vec3::from_points(&orig_c, &p_center_ref);
            let p_proj = orig_c.translated(&v_op.subtracted(&u_up.scaled(v_op.dot(&u_up))));
            let t1 = p_proj.translated(&n1.scaled(-c_sign * r_col));
            let t2 = p_proj.translated(&n2.scaled(-c_sign * r_col));
            let b1 = t1.translated(&n1.scaled(s_m * m));
            let b2 = t2.translated(&n2.scaled(s_m * m));
            let b_e = orig_c.translated(&b_out.scaled(s_m * m / sin_h));
            let mut poly = [p_proj, b1, b_e, b2];
            if Vec3::from_points(&p_proj, &b1)
                .crossed(&Vec3::from_points(&p_proj, &b2))
                .dot(&u_up)
                < 0.0
            {
                poly.reverse();
            }
            let pln_ax3 = Ax3::new(orig_c, Dir::from_vec(u_up)?, Dir::from_vec(n1)?)?;
            let hs_pln = Arc::new(Surface::Plane(Plane::new(pln_ax3)));
            let bb = BRepBuilder;
            let verts: Vec<Vertex> = poly.iter().map(|pt| bb.make_vertex(pt, 1e-7)).collect();
            let w = bb.make_wire();
            for i in 0..poly.len() {
                let pa = poly[i];
                let pb = poly[(i + 1) % poly.len()];
                let dv = Vec3::from_points(&pa, &pb);
                let lc = Arc::new(Curve::Line(Line::from_pnt_dir(pa, Dir::from_vec(dv)?)));
                let e = occt_brepbuilder::MakeEdge::curve_vertices_params(
                    &lc,
                    &verts[i],
                    &verts[(i + 1) % poly.len()],
                    0.0,
                    dv.magnitude(),
                )?
                .edge()?
                .clone();
                bb.add(w.as_shape(), e.as_shape())?;
            }
            w.as_shape().set_closed(true);
            let f_base = occt_brepbuilder::MakeFace::surface_wire(&hs_pln, &w, false)?
                .face_result()?
                .clone();
            let mut col_s = MakePrism::new(f_base.as_shape(), &u_up.scaled(t1_end - t0), true, true)
                .map_err(|e| Error::Message(e.to_string()))?
                .shape
                .clone();
            if shape_volume(&col_s) < 0.0 {
                col_s = col_s.reversed();
            }
            Ok(col_s)
        };

        let is_cap_at = |f_sh: &Shape, t_cut: f64| -> bool {
            let Ok(ff) = to_face(f_sh) else { return false };
            let (Some(hs), loc) = brep_tool::surface(&ff) else { return false };
            let hs_w = if loc.is_identity() {
                hs
            } else if let Ok(s) = hs.transformed(loc.transformation()) {
                Arc::new(s)
            } else {
                return false;
            };
            if let Surface::Plane(pl) = hs_w.as_ref() {
                let pn = Vec3::from_dir(pl.position().direction());
                if pn.dot(&u_up).abs() > 1.0 - 1e-4 {
                    let pt = Vec3::from_points(&p_far, pl.location()).dot(&u_up);
                    return (pt - t_cut).abs() < 1e-3;
                }
            }
            false
        };

        let pole_v = n1.subtracted(&n2).normalized()?;
        let xref_v = n1.added(&n2).normalized()?;
        let cyl_xref = b_out.scaled(-s_m);

        // When `rr > R_prev` (wider upright running into equal earlier rounds of radius `R_prev`),
        // smoothly ease the upright radius from `rr` down to `R_prev` inside the corner zone with
        // an exact degree-(3,2) rational Bézier S-curve (`r' = 0` at both ends), then terminate on
        // `Sphere(P_R, R_prev)` so the transition meets both earlier rounds and the floor with
        // exact C1 tangency and zero cliff/crease.
        let mut smooth_tool: Option<Shape> = None;
        if let Some(r_prev) = ease_to_r {
            if let Some(p_ball_r) = solve_3x3(
                n1,
                d1 + c_sign * r_prev,
                n2,
                d2 + c_sign * r_prev,
                n_cap,
                d_cap + c_sign * r_prev,
            ) {
                let t_r = Vec3::from_points(&p_far, &p_ball_r).dot(&u_up);
                let l_trans = ((t_r - t_p) + 0.5 * rr).clamp(0.4 * r_prev, 1.5 * rr);
                let t_ease = t_r - l_trans;
                if t_r > t_p + 1e-5 && t_cap > t_r + 1e-4 && t_ease > z_start + 1e-3 {
                    let built = (|| -> Result<Shape> {
                        // 1. Upper constant-`rr` cylinder spandrel on `[z_start, t_ease]`.
                        let col_up = make_col(p_ball, rr, z_start, t_ease)?;
                        let cyl_h = (t_ease - z_start) + 1.0;
                        let cyl_base = p_ball.translated(&u_up.scaled(z_start - t_p - 0.5));
                        let cyl_ax2 = Ax2::new(cyl_base, Dir::from_vec(u_up)?, Dir::from_vec(cyl_xref)?)?;
                        let mut cyl_s = occt_prim::api::MakeOneAxis::cylinder_axes(cyl_ax2, rr, cyl_h)
                            .solid()
                            .map_err(|e| Error::Message(e.to_string()))?
                            .clone()
                            .into_shape();
                        if shape_volume(&cyl_s) < 0.0 {
                            cyl_s = cyl_s.reversed();
                        }
                        let c_up = Cut::new(col_up, cyl_s);
                        if !c_up.is_done() || c_up.has_errors() || c_up.shape().is_null() {
                            return Err(Error::NotDone("smooth crease upper cut failed"));
                        }
                        let tool_up = unwrap_single_solid(c_up.shape().clone())?;

                        // 2. Smooth S-curve transition spandrel on `[t_ease, t_r]` (`rr -> r_prev`).
                        let p_ease = p_far.translated(&u_up.scaled(t_ease));
                        let (tool_tr, _) = build_smooth_var_rad_planar_tool(
                            &p_ease,
                            &Dir::from_vec(u_up)?,
                            t_r - t_ease,
                            &n1,
                            &n2,
                            is_convex,
                            rr,
                            r_prev,
                            m,
                        )?;

                        // 3. Lower `Sphere(p_ball_r, r_prev)` corner spandrel on `[t_r, z_end]`.
                        let col_lo = make_col(p_ball_r, r_prev, t_r, z_end)?;
                        let sph_ax2 = Ax2::new(p_ball_r, Dir::from_vec(pole_v)?, Dir::from_vec(xref_v)?)?;
                        let mut sph_s = occt_prim::api::MakeOneAxis::sphere_axes(sph_ax2, r_prev)
                            .solid()
                            .map_err(|e| Error::Message(e.to_string()))?
                            .clone()
                            .into_shape();
                        if shape_volume(&sph_s) < 0.0 {
                            sph_s = sph_s.reversed();
                        }
                        let c_lo = Cut::new(col_lo, sph_s);
                        if !c_lo.is_done() || c_lo.has_errors() || c_lo.shape().is_null() {
                            return Err(Error::NotDone("smooth crease lower cut failed"));
                        }
                        let tool_lo = unwrap_single_solid(c_lo.shape().clone())?;

                        // 4. Sew the 3 pieces directly without internal caps at `t_ease` and `t_r`.
                        let mut sew = Sewing::new(1e-5, true, true, true, false);
                        for (part, drop_a, drop_b) in [
                            (&tool_up, Some(t_ease), None),
                            (&tool_tr, Some(t_ease), Some(t_r)),
                            (&tool_lo, Some(t_r), None),
                        ] {
                            let mut ex = occt_topo::Explorer::find(part, ShapeEnum::Face);
                            while ex.more() {
                                let f = ex.current().clone();
                                ex.next();
                                if drop_a.is_some_and(|tc| is_cap_at(&f, tc))
                                    || drop_b.is_some_and(|tc| is_cap_at(&f, tc))
                                {
                                    continue;
                                }
                                sew.add(&f).map_err(|e| Error::Message(e.to_string()))?;
                            }
                        }
                        sew.perform().map_err(|e| Error::Message(e.to_string()))?;
                        let sewn = sew.sewed_shape();
                        let ex_sh = occt_topo::Explorer::find(sewn, ShapeEnum::Shell);
                        if !ex_sh.more() {
                            return Err(Error::NotDone("smooth crease sewing produced no shell"));
                        }
                        let sh = to_shell(ex_sh.current())?.clone();
                        let mut solid = MakeSolid::from_shells(&[sh])?
                            .solid()
                            .clone()
                            .into_shape();
                        if shape_volume(&solid) < 0.0 {
                            solid = solid.reversed();
                        }
                        Ok(solid)
                    })();
                    if let Ok(st) = built {
                        smooth_tool = Some(st);
                    }
                }
            }
        }

        let tool = if let Some(st) = smooth_tool {
            st
        } else {
            let col = make_col(p_ball, rr, z_start, z_end)?;

            // Upright cylinder ending cleanly at `p_ball` (with seam aimed away from the active arc)
            // and sphere centered at `p_ball` (with poles aimed away from the corner octant).
            let cyl_h = t_p + ext_far + 0.5;
            let cyl_base = p_ball.translated(&u_up.scaled(-cyl_h));
            let cyl_ax2 = Ax2::new(cyl_base, Dir::from_vec(u_up)?, Dir::from_vec(cyl_xref)?)?;
            let mut cyl_s = occt_prim::api::MakeOneAxis::cylinder_axes(cyl_ax2, rr, cyl_h)
                .solid()
                .map_err(|e| Error::Message(e.to_string()))?
                .clone()
                .into_shape();
            if shape_volume(&cyl_s) < 0.0 {
                cyl_s = cyl_s.reversed();
            }

            let sph_ax2 = Ax2::new(p_ball, Dir::from_vec(pole_v)?, Dir::from_vec(xref_v)?)?;
            let mut sph_s = occt_prim::api::MakeOneAxis::sphere_axes(sph_ax2, rr)
                .solid()
                .map_err(|e| Error::Message(e.to_string()))?
                .clone()
                .into_shape();
            if shape_volume(&sph_s) < 0.0 {
                sph_s = sph_s.reversed();
            }

            let cut1 = Cut::new(col, cyl_s);
            if !cut1.is_done() || cut1.has_errors() || cut1.shape().is_null() {
                break;
            }
            let cut2 = Cut::new(cut1.shape().clone(), sph_s);
            if !cut2.is_done() || cut2.has_errors() || cut2.shape().is_null() {
                break;
            }
            let Ok(mut t) = unwrap_single_solid(cut2.shape().clone()) else {
                break;
            };
            if shape_volume(&t) < 0.0 {
                t = t.reversed();
            }
            t
        };

        let (next_raw, bop_mod, bop_del): (Shape, Vec<(Shape, Vec<Shape>)>, Vec<Shape>) = if is_convex {
            let bop = Cut::new(current.clone(), tool);
            if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
                break;
            }
            let mut mods = Vec::new();
            let mut dels = Vec::new();
            for (_, shapes) in mod_tracks.iter() {
                for s in shapes {
                    let m = bop.modified(s);
                    if !m.is_empty() {
                        mods.push((s.clone(), m.to_vec()));
                    } else if bop.is_deleted(s) {
                        dels.push(s.clone());
                    }
                }
            }
            (bop.shape().clone(), mods, dels)
        } else {
            let bop = Fuse::new(current.clone(), tool);
            if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
                break;
            }
            let mut mods = Vec::new();
            let mut dels = Vec::new();
            for (_, shapes) in mod_tracks.iter() {
                for s in shapes {
                    let m = bop.modified(s);
                    if !m.is_empty() {
                        mods.push((s.clone(), m.to_vec()));
                    } else if bop.is_deleted(s) {
                        dels.push(s.clone());
                    }
                }
            }
            (bop.shape().clone(), mods, dels)
        };

        let Ok(next) = unwrap_single_solid(next_raw) else {
            break;
        };
        let vol_after = shape_volume(&next);
        let vol_ok = vol_after.is_finite()
            && vol_after > 1e-9
            && ((is_convex && vol_after < vol_before - 1e-12)
                || (!is_convex && vol_after > vol_before + 1e-12));
        if !vol_ok {
            break;
        }

        for (_, shapes) in mod_tracks.iter_mut() {
            advance_history_shapes(
                shapes,
                |s| {
                    bop_mod
                        .iter()
                        .find(|(k, _)| k.is_same(s))
                        .map(|(_, v)| v.clone())
                        .unwrap_or_default()
                },
                |s| bop_del.iter().any(|d| d.is_same(s)),
            );
        }

        // Record new cylinder/sphere blend faces as generated from the two specs.
        let mut new_blends = Vec::new();
        let mut ex_nf = occt_topo::Explorer::find(&next, ShapeEnum::Face);
        while ex_nf.more() {
            let f_sh = ex_nf.current().clone();
            ex_nf.next();
            if let Ok(ff) = to_face(&f_sh) {
                if let (Some(hs), _) = brep_tool::surface(&ff) {
                    if matches!(
                        hs.as_ref(),
                        Surface::Sphere(_) | Surface::Cylinder(_) | Surface::BSpline(_)
                    ) {
                        new_blends.push(f_sh);
                    }
                }
            }
        }
        gen_tracks.push((prepared[i_up].orig_edge.as_shape().clone(), new_blends.clone()));
        gen_tracks.push((prepared[i_cr].orig_edge.as_shape().clone(), new_blends));

        let (hi_rm, lo_rm) = if i_up > i_cr { (i_up, i_cr) } else { (i_cr, i_up) };
        prepared.remove(hi_rm);
        prepared.remove(lo_rm);
        *current = next;
        *current_vol = Some(vol_after);
    }

    Ok(())
}

/// Exact analytic terminal-sphere corner solver for a 3-spec convex tangent chain
/// `(PlanarCylinderLine side–crown, RollingBall side–torus, PlanarPlanar side–end)`
/// where the side round's radius `rb` reaches or exceeds the earlier end torus's minor radius `ra`
/// (`rb >= ra * (1 - 1e-3)`).
///
/// The two runs stop cleanly at the terminal ball `P` tangent to `F_side`, `F_crown`, and `F_end`,
/// removing the crown-side spandrel up to `x_p`, the end-side spandrel below `z_p`, and the corner
/// quadrant past `P` less `Sphere(P, rb)`.
fn try_apply_torus_bridge_terminal_sphere_fillets(
    current: &mut Shape,
    current_vol: &mut Option<f64>,
    prepared: &mut Vec<PreparedSpec>,
    gen_tracks: &mut Vec<(Shape, Vec<Shape>)>,
    mod_tracks: &mut Vec<(Shape, Vec<Shape>)>,
) -> Result<()> {
    loop {
        let vol_before = current_vol.unwrap_or_else(|| shape_volume(current));

        // Find a matching convex 3-spec chain `(i_along, i_bridge, i_down)`.
        #[allow(clippy::type_complexity)]
        let mut found: Option<(
            usize,
            usize,
            usize,
            Pnt,  // p_far_along
            Pnt,  // p_junc_along
            Pnt,  // p_junc_down
            Pnt,  // p_far_down
            Pnt,  // cyl_origin
            Vec3, // u_x
            Vec3, // u_y (= n_side)
            Vec3, // u_z
            f64,  // cyl_radius
            f64,  // ra (torus minor radius)
            f64,  // rb
        )> = None;

        'search: for i_along in 0..prepared.len() {
            let (
                OpParams::Fillet { r1: rb, variable: false, .. },
                PreparedGeom::PlanarCylinderLine {
                    p0: a0,
                    p1: a1,
                    u_e: cyl_axis,
                    n_p: n_side,
                    c_cyl_p0: cyl_origin,
                    r_cyl: cyl_radius,
                    cyl_is_outer: true,
                    is_convex: true,
                    ..
                },
            ) = (&prepared[i_along].op, &prepared[i_along].geom)
            else {
                continue;
            };
            let rb = *rb;
            let (a0, a1, n_side, cyl_origin, cyl_axis, cyl_radius) =
                (*a0, *a1, *n_side, *cyl_origin, *cyl_axis, *cyl_radius);
            if rb >= cyl_radius - 1e-4 {
                continue;
            }

            for i_bridge in 0..prepared.len() {
                if i_bridge == i_along {
                    continue;
                }
                let (
                    OpParams::Fillet { r1: rb2, variable: false, .. },
                    PreparedGeom::RollingBall {
                        p_start: b0,
                        p_end: b1,
                        f1_fp: bf1,
                        f2_fp: bf2,
                        is_convex: true,
                        is_self_closed: false,
                        ..
                    },
                ) = (&prepared[i_bridge].op, &prepared[i_bridge].geom)
                else {
                    continue;
                };
                if (*rb2 - rb).abs() > 1e-6 {
                    continue;
                }

                // Match junction between `i_along` and `i_bridge`.
                let (p_far_along, p_junc_along, p_bridge_other) = if b0.distance(&a1) < 1e-3 {
                    (a0, a1, *b1)
                } else if b1.distance(&a1) < 1e-3 {
                    (a0, a1, *b0)
                } else if b0.distance(&a0) < 1e-3 {
                    (a1, a0, *b1)
                } else if b1.distance(&a0) < 1e-3 {
                    (a1, a0, *b0)
                } else {
                    continue;
                };

                // Verify `i_bridge` lies between `F_side` (plane) and a torus of minor radius `ra <= rb`.
                let mut torus_minor: Option<f64> = None;
                let mut has_side_plane = false;
                let mut ex_f = occt_topo::Explorer::find(current, ShapeEnum::Face);
                while ex_f.more() {
                    let f_sh = ex_f.current().clone();
                    ex_f.next();
                    let Ok(face) = to_face(&f_sh) else { continue };
                    let fp = FaceFingerprint::from_face(&face);
                    if !fp.matches(bf1) && !fp.matches(bf2) {
                        continue;
                    }
                    let (Some(hs), loc) = brep_tool::surface(&face) else { continue };
                    let hs_w = if loc.is_identity() {
                        hs
                    } else if let Ok(s) = hs.transformed(loc.transformation()) {
                        Arc::new(s)
                    } else {
                        continue;
                    };
                    match hs_w.as_ref() {
                        Surface::Torus(tor) => torus_minor = Some(tor.minor_radius()),
                        Surface::Plane(pl) => {
                            let pn = Vec3::from_dir(pl.position().direction());
                            if pn.dot(&n_side).abs() > 1.0 - 1e-3 {
                                has_side_plane = true;
                            }
                        }
                        _ => {}
                    }
                }
                let Some(ra) = torus_minor else { continue };
                if !has_side_plane || rb < ra * (1.0 - 1e-3) {
                    continue;
                }

                // Match `i_down` (`PlanarPlanar` convex edge meeting `p_bridge_other`).
                for i_down in 0..prepared.len() {
                    if i_down == i_along || i_down == i_bridge {
                        continue;
                    }
                    let (
                        OpParams::Fillet { r1: rb3, variable: false, .. },
                        PreparedGeom::PlanarPlanar {
                            p0: d0,
                            p1: d1,
                            n1,
                            n2,
                            is_convex: true,
                            swallowed_tiny_face: false,
                            ..
                        },
                    ) = (&prepared[i_down].op, &prepared[i_down].geom)
                    else {
                        continue;
                    };
                    if (*rb3 - rb).abs() > 1e-6 {
                        continue;
                    }
                    let (p_junc_down, p_far_down) = if d0.distance(&p_bridge_other) < 1e-3 {
                        (*d0, *d1)
                    } else if d1.distance(&p_bridge_other) < 1e-3 {
                        (*d1, *d0)
                    } else {
                        continue;
                    };

                    // Extract `n_end` orthogonal to `n_side` and aligned with `u_x`.
                    let n_end = if n1.dot(&n_side) > 1.0 - 1e-3 {
                        *n2
                    } else if n2.dot(&n_side) > 1.0 - 1e-3 {
                        *n1
                    } else {
                        continue;
                    };
                    if n_end.dot(&n_side).abs() > 1e-3 {
                        continue;
                    }
                    let Ok(u_x_raw) = Vec3::from_points(&p_far_along, &p_junc_along).normalized()
                    else {
                        continue;
                    };
                    if u_x_raw.dot(&n_end) < 1.0 - 1e-3
                        || Vec3::from_dir(&cyl_axis).dot(&u_x_raw).abs() < 1.0 - 1e-3
                    {
                        continue;
                    }
                    let u_x = u_x_raw;
                    let u_y = n_side;
                    let Ok(mut u_z) = u_x.crossed(&u_y).normalized() else { continue };
                    if Vec3::from_points(&cyl_origin, &p_junc_along).dot(&u_z) < 0.0 {
                        u_z = u_z.reversed();
                    }

                    found = Some((
                        i_along,
                        i_bridge,
                        i_down,
                        p_far_along,
                        p_junc_along,
                        p_junc_down,
                        p_far_down,
                        cyl_origin,
                        u_x,
                        u_y,
                        u_z,
                        cyl_radius,
                        ra,
                        rb,
                    ));
                    break 'search;
                }
            }
        }

        let Some((
            i_along,
            i_bridge,
            i_down,
            p_far_along,
            p_junc_along,
            p_junc_down,
            p_far_down,
            cyl_origin,
            u_x,
            u_y,
            u_z,
            r_c,
            ra,
            rb,
        )) = found
        else {
            break;
        };

        let to_local = |p: &Pnt| -> (f64, f64, f64) {
            let v = Vec3::from_points(&cyl_origin, p);
            (v.dot(&u_x), v.dot(&u_y), v.dot(&u_z))
        };
        let to_world = |x: f64, y: f64, z: f64| -> Pnt {
            cyl_origin
                .translated(&u_x.scaled(x))
                .translated(&u_y.scaled(y))
                .translated(&u_z.scaled(z))
        };

        let (x_far, _, _) = to_local(&p_far_along);
        let (_, y_side, _) = to_local(&p_junc_along);
        let (x_end, _, _) = to_local(&p_junc_down);
        let (_, _, z_bot) = to_local(&p_far_down);

        let x_p = x_end - rb;
        let y_p = y_side - rb;
        let r_inner = r_c - rb;
        let z_p_sq = r_inner * r_inner - y_p * y_p;
        if z_p_sq <= 1e-6 {
            break;
        }
        let z_p = z_p_sq.sqrt();
        if x_p <= x_far + 1e-4 || z_p <= z_bot + 1e-4 {
            break;
        }
        let p_turn = to_world(x_p, y_p, z_p);

        let mut clf = SolidClassifier::new(current).map_err(|e| Error::Message(e.to_string()))?;
        let m = (0.35 * rb).clamp(0.1, 1.0);
        let ext_x = safe_convex_end_extension(
            &mut clf,
            &p_far_along,
            &u_x.reversed(),
            &u_y.reversed(),
            rb,
            x_end - x_far,
        );
        let ext_z = safe_convex_end_extension(
            &mut clf,
            &p_far_down,
            &u_z.reversed(),
            &u_x.added(&u_y).reversed().normalized()?,
            rb,
            z_p - z_bot,
        );

        let make_prism_from_quad = |poly_in: [Pnt; 4], sweep: Vec3, n_ref: Vec3| -> Result<Shape> {
            let dir_s = sweep.normalized()?;
            let mut poly = poly_in;
            if Vec3::from_points(&poly[0], &poly[1])
                .crossed(&Vec3::from_points(&poly[0], &poly[2]))
                .dot(&dir_s)
                < 0.0
            {
                poly.reverse();
            }
            let pln_ax3 = Ax3::new(poly[0], Dir::from_vec(dir_s)?, Dir::from_vec(n_ref)?)?;
            let hs_pln = Arc::new(Surface::Plane(Plane::new(pln_ax3)));
            let bb = BRepBuilder;
            let verts: Vec<Vertex> = poly.iter().map(|pt| bb.make_vertex(pt, 1e-7)).collect();
            let w = bb.make_wire();
            for i in 0..4 {
                let pa = poly[i];
                let pb = poly[(i + 1) % 4];
                let dv = Vec3::from_points(&pa, &pb);
                let lc = Arc::new(Curve::Line(Line::from_pnt_dir(pa, Dir::from_vec(dv)?)));
                let e = occt_brepbuilder::MakeEdge::curve_vertices_params(
                    &lc,
                    &verts[i],
                    &verts[(i + 1) % 4],
                    0.0,
                    dv.magnitude(),
                )?
                .edge()?
                .clone();
                bb.add(w.as_shape(), e.as_shape())?;
            }
            w.as_shape().set_closed(true);
            let f_base = occt_brepbuilder::MakeFace::surface_wire(&hs_pln, &w, false)?
                .face_result()?
                .clone();
            let mut s = MakePrism::new(f_base.as_shape(), &sweep, true, true)
                .map_err(|e| Error::Message(e.to_string()))?
                .shape
                .clone();
            if shape_volume(&s) < 0.0 {
                s = s.reversed();
            }
            Ok(s)
        };

        // 1. `tool_along`: crown-side spandrel prism on `[x_far - ext_x, x_p]`, bounded cleanly
        //    by `z = z_p` (through `T_side`) and the radial line through `P` and `T_crown`.
        let v_rad_y = y_p / r_inner;
        let v_rad_z = z_p / r_inner;
        let b_crown_y = y_p + (rb + m) * v_rad_y;
        let b_crown_z = z_p + (rb + m) * v_rad_z;
        let z_top = ((r_c + m) - (y_side + m) * v_rad_y) / v_rad_z;
        let x_start = x_far - ext_x;
        let quad_along = [
            to_world(x_start, y_p, z_p),
            to_world(x_start, y_side + m, z_p),
            to_world(x_start, y_side + m, z_top),
            to_world(x_start, b_crown_y, b_crown_z),
        ];
        let col_along = make_prism_from_quad(quad_along, u_x.scaled(x_p - x_start), u_y)?;
        let cyl_ax_len = (x_p - x_start) + 1.0;
        let cyl_along_ax2 = Ax2::new(
            to_world(x_start - 0.5, y_p, z_p),
            Dir::from_vec(u_x)?,
            Dir::from_vec(u_y.reversed())?,
        )?;
        let mut cyl_along = MakeOneAxis::cylinder_axes(cyl_along_ax2, rb, cyl_ax_len)
            .solid()
            .map_err(|e| Error::Message(e.to_string()))?
            .clone()
            .into_shape();
        if shape_volume(&cyl_along) < 0.0 {
            cyl_along = cyl_along.reversed();
        }
        let cut_along = Cut::new(col_along, cyl_along);
        if !cut_along.is_done() || cut_along.has_errors() || cut_along.shape().is_null() {
            break;
        }
        let Ok(mut tool_along) = unwrap_single_solid(cut_along.shape().clone()) else {
            break;
        };
        if shape_volume(&tool_along) < 0.0 {
            tool_along = tool_along.reversed();
        }

        // 2. `tool_down`: end-side spandrel prism on `[z_bot - ext_z, z_p]`.
        let z_start = z_bot - ext_z;
        let quad_down = [
            to_world(x_p, y_p, z_start),
            to_world(x_end + m, y_p, z_start),
            to_world(x_end + m, y_side + m, z_start),
            to_world(x_p, y_side + m, z_start),
        ];
        let col_down = make_prism_from_quad(quad_down, u_z.scaled(z_p - z_start), u_x)?;
        let cyl_down_len = (z_p - z_start) + 1.0;
        let cyl_down_xref = u_x.added(&u_y).reversed().normalized()?;
        let cyl_down_ax2 = Ax2::new(
            to_world(x_p, y_p, z_start - 0.5),
            Dir::from_vec(u_z)?,
            Dir::from_vec(cyl_down_xref)?,
        )?;
        let mut cyl_down = MakeOneAxis::cylinder_axes(cyl_down_ax2, rb, cyl_down_len)
            .solid()
            .map_err(|e| Error::Message(e.to_string()))?
            .clone()
            .into_shape();
        if shape_volume(&cyl_down) < 0.0 {
            cyl_down = cyl_down.reversed();
        }
        let cut_down = Cut::new(col_down, cyl_down);
        if !cut_down.is_done() || cut_down.has_errors() || cut_down.shape().is_null() {
            break;
        }
        let Ok(mut tool_down) = unwrap_single_solid(cut_down.shape().clone()) else {
            break;
        };
        if shape_volume(&tool_down) < 0.0 {
            tool_down = tool_down.reversed();
        }

        // 3. `tool_corner`: at the exact limit `rb <= ra + 1e-6`, the radial plane through `P`
        //    and `T_crown` cuts the `ra`-torus in the exact sphere circle (matching the exact
        //    limit wedge). When `rb > ra + 1e-6`, use the full corner quadrant box
        //    `[x_p..x_end+m] × [y_p..y_side+m] × [z_p..z_corner_top]` so the cut stays transverse
        //    to the narrower `ra`-torus without grazing slivers.
        let col_corner = if rb <= ra + 1e-6 {
            let quad_corner = [
                to_world(x_p, y_p, z_p),
                to_world(x_p, y_side + m, z_p),
                to_world(x_p, y_side + m, z_top),
                to_world(x_p, b_crown_y, b_crown_z),
            ];
            make_prism_from_quad(quad_corner, u_x.scaled(x_end + m - x_p), u_y)?
        } else {
            let z_corner_top = (r_c + m).max(z_top);
            let quad_corner = [
                to_world(x_p, y_p, z_p),
                to_world(x_end + m, y_p, z_p),
                to_world(x_end + m, y_side + m, z_p),
                to_world(x_p, y_side + m, z_p),
            ];
            make_prism_from_quad(quad_corner, u_z.scaled(z_corner_top - z_p), u_x)?
        };
        let pole_v = u_x.subtracted(&u_y).normalized()?;
        let xref_v = u_x.added(&u_y).normalized()?;
        let sph_ax2 = Ax2::new(p_turn, Dir::from_vec(pole_v)?, Dir::from_vec(xref_v)?)?;
        let mut sph_s = MakeOneAxis::sphere_axes(sph_ax2, rb)
            .solid()
            .map_err(|e| Error::Message(e.to_string()))?
            .clone()
            .into_shape();
        if shape_volume(&sph_s) < 0.0 {
            sph_s = sph_s.reversed();
        }
        let cut_corner = Cut::new(col_corner, sph_s);
        if !cut_corner.is_done() || cut_corner.has_errors() || cut_corner.shape().is_null() {
            break;
        }
        let Ok(mut tool_corner) = unwrap_single_solid(cut_corner.shape().clone()) else {
            break;
        };
        if shape_volume(&tool_corner) < 0.0 {
            tool_corner = tool_corner.reversed();
        }

        // Apply the three cuts sequentially to `current`, tracking face modifications at each step.
        let mut working = current.clone();
        let mut trial_mod_tracks = mod_tracks.clone();
        let mut ok = true;
        for tool in [tool_along, tool_down, tool_corner] {
            let bop = Cut::new(working.clone(), tool);
            if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
                ok = false;
                break;
            }
            let Ok(next_s) = unwrap_single_solid(bop.shape().clone()) else {
                ok = false;
                break;
            };
            for (_, shapes) in trial_mod_tracks.iter_mut() {
                advance_history_shapes(
                    shapes,
                    |s| bop.modified(s).to_vec(),
                    |s| bop.is_deleted(s),
                );
            }
            working = next_s;
        }
        if !ok {
            break;
        }

        let vol_after = shape_volume(&working);
        if !vol_after.is_finite() || vol_after <= 1e-9 || vol_after >= vol_before - 1e-12 {
            break;
        }

        *mod_tracks = trial_mod_tracks;

        let mut new_blends = Vec::new();
        let mut ex_nf = occt_topo::Explorer::find(&working, ShapeEnum::Face);
        while ex_nf.more() {
            let f_sh = ex_nf.current().clone();
            ex_nf.next();
            if let Ok(ff) = to_face(&f_sh) {
                if let (Some(hs), _) = brep_tool::surface(&ff) {
                    if matches!(hs.as_ref(), Surface::Sphere(_) | Surface::Cylinder(_)) {
                        new_blends.push(f_sh);
                    }
                }
            }
        }
        for &idx in &[i_along, i_bridge, i_down] {
            gen_tracks.push((prepared[idx].orig_edge.as_shape().clone(), new_blends.clone()));
        }

        let mut rm = [i_along, i_bridge, i_down];
        rm.sort_unstable();
        for &idx in rm.iter().rev() {
            prepared.remove(idx);
        }
        *current = working;
        *current_vol = Some(vol_after);
    }

    Ok(())
}

/// Core sequential analytical & rolling-ball solid fillet/chamfer engine.
fn run_general_ops(
    input: &Shape,
    raw_specs: Vec<(Edge, OpParams)>,
) -> Result<(Shape, FilletHistory)> {
    let _volumes = VolumesInScope::enter();
    let mut prepared = prepare_specs(input, raw_specs)?;
    for sp in &prepared {
        if matches!(sp.op, OpParams::Chamfer { section: Some(_), .. })
            && !matches!(
                sp.geom,
                PreparedGeom::PlanarPlanar { swallowed_tiny_face: false, .. }
                    | PreparedGeom::AxisymmetricCircle { .. }
            )
        {
            return Err(Error::NotImplemented(
                "a non-circular blend section needs a straight edge between two planes or a circular edge between two surfaces of revolution about one axis",
            ));
        }
        if let OpParams::Fillet { variable: true, envelope: true, law, .. } = &sp.op {
            if !matches!(sp.geom, PreparedGeom::PlanarPlanar { swallowed_tiny_face: false, .. }) {
                return Err(Error::NotImplemented(
                    "the rolling-ball envelope of a variable radius is built on a straight edge between two planes",
                ));
            }
            if *law != RadiusLaw::Linear {
                return Err(Error::NotImplemented(
                    "the rolling-ball envelope of a variable radius is built for a radius linear along the edge",
                ));
            }
        }
    }
    merge_swallowed_tiny_face_specs(&mut prepared);
    // Reject unsupported 3+ convex planar-planar fillet edges meeting at a vertex in the general
    // sequential builder (which lacks 3-edge spherical corner balls on arbitrary polyhedra, so
    // sequential cuts would silently produce wrong mitered corners instead of rounded balls!).
    {
        let mut convex_fillet_verts: Vec<(Pnt, usize)> = Vec::new();
        for sp in &prepared {
            if let (
                PreparedGeom::PlanarPlanar { p0, p1, is_convex: true, .. },
                OpParams::Fillet { .. },
            ) = (&sp.geom, &sp.op)
            {
                for &pt in &[p0, p1] {
                    if let Some((_, cnt)) =
                        convex_fillet_verts.iter_mut().find(|(v, _)| v.distance(pt) < 1e-4)
                    {
                        *cnt += 1;
                    } else {
                        convex_fillet_verts.push((*pt, 1));
                    }
                }
            }
        }
        if convex_fillet_verts.iter().any(|&(_, cnt)| cnt >= 3) {
            return Err(Error::NotImplemented(
                "3+ convex fillet edges meeting at a non-box polyhedral vertex",
            ));
        }
    }

    let unwrapped = unwrap_single_solid(input.clone())?;
    let (mut current, baked_faces) = ready_to_round(&unwrapped)?;
    let mut gen_tracks: Vec<(Shape, Vec<Shape>)> = Vec::new();
    let mut mod_tracks: Vec<(Shape, Vec<Shape>)> = Vec::new();

    // Seed original face tracking for all faces adjacent to selected edges.
    let mut tracked_face_keys = IndexedMapOfShape::new();
    for sp in &prepared {
        for f in [&sp.orig_f1, &sp.orig_f2] {
            if tracked_face_keys.find_index(f.as_shape()) == 0 {
                tracked_face_keys.add(f.as_shape());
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

    // The volume of `current`, when a step has just measured it as its result: the next step starts from the
    // same solid, so it takes the number instead of integrating the volume again.
    let mut current_vol: Option<f64> =
        round_corner_networks(&unwrapped, &mut current, &mut prepared, &mut gen_tracks, &mut mod_tracks)?;
    try_apply_crease_terminal_sphere_fillets(
        &mut current,
        &mut current_vol,
        &mut prepared,
        &mut gen_tracks,
        &mut mod_tracks,
    )?;
    try_apply_torus_bridge_terminal_sphere_fillets(
        &mut current,
        &mut current_vol,
        &mut prepared,
        &mut gen_tracks,
        &mut mod_tracks,
    )?;
    let steps = plan_execution_steps(&prepared);
    for step in &steps {
        let vol_before = match current_vol.take() {
            Some(v) => v,
            None => shape_volume(&current),
        };

        // Fast direct topological B-Rep reconstruction for closed rolling-ball & free-form chamfer loops
        // (Cylinder-Cylinder saddle curves, Plane-BSpline / Plane-Extrusion curved walls).
        if let ExecutionStep::RollingBallChain {
            spec_indices,
            reversed_flags,
            is_closed: true,
            is_convex,
            is_fillet,
            r1,
            r2,
        } = step
        {
            if !*is_fillet || (r1 - r2).abs() < 1e-12 {
                let segments = match_rolling_ball_segments(
                    &current,
                    &prepared,
                    spec_indices,
                    reversed_flags,
                )?;
                let (next, blends, mod_pairs) = if *is_fillet {
                    apply_closed_rolling_ball_direct(&current, &segments, *is_convex, *r1)?
                } else {
                    let (d_f1, d_f2) =
                        resolve_rolling_ball_chamfer_dists(&prepared, spec_indices, &segments, *r1, *r2);
                    apply_closed_chamfer_direct(&current, &segments, *is_convex, d_f1, d_f2)?
                };
                let vol_after = shape_volume(&next);
                if !vol_after.is_finite() || vol_after <= 1e-9 {
                    return Err(Error::NotDone("rolling-ball fillet/chamfer produced degenerate solid"));
                }
                if *is_convex && vol_after >= vol_before - 1e-12 {
                    return Err(Error::NotDone("convex rolling-ball fillet/chamfer did not remove material"));
                }
                if !*is_convex && vol_after <= vol_before + 1e-12 {
                    return Err(Error::NotDone("concave rolling-ball fillet/chamfer did not add material"));
                }
                apply_direct_mod_tracks(&mut gen_tracks, &mut mod_tracks, &mod_pairs, None);
                for &sp_idx in spec_indices {
                    gen_tracks.push((prepared[sp_idx].orig_edge.as_shape().clone(), blends.clone()));
                }
                current_vol = Some(vol_after);
                current = next;
                continue;
            }
        }

        // Fast direct topological B-Rep reconstruction for open rolling-ball fillets & chamfers
        // bounded by planar end faces (single-edge Plane-Bezier/BSpline, OR multi-edge G^1-tangent
        // Plane/Cylinder chains sharing a common planar wall F1 such as lug-to-wall fillets!).
        if let ExecutionStep::RollingBallChain {
            spec_indices,
            reversed_flags,
            is_closed: false,
            is_convex,
            is_fillet,
            r1,
            r2,
        } = step
        {
            if !spec_indices.is_empty() {
                let segments = match_rolling_ball_segments(
                    &current,
                    &prepared,
                    spec_indices,
                    reversed_flags,
                )?;
                let skip_direct_for_rim = *is_fillet
                    && (r1 - r2).abs() < 1e-12
                    && segments.len() == 1
                    && try_build_bowed_curved_rim_riding_tool(
                        &current,
                        vol_before,
                        None,
                        &segments[0],
                        *is_convex,
                        *r1,
                    )
                    .ok()
                    .flatten()
                    .is_some();
                let direct_res = if skip_direct_for_rim {
                    Ok(None)
                } else if *is_fillet {
                    apply_open_rolling_ball_direct(&current, &segments, *is_convex, *r1, *r2)
                } else {
                    let (d_f1, d_f2) =
                        resolve_rolling_ball_chamfer_dists(&prepared, spec_indices, &segments, *r1, *r2);
                    apply_open_chamfer_direct(&current, &segments, *is_convex, d_f1, d_f2)
                };
                if let Ok(Some((next, blends, mod_pairs))) = direct_res {
                    let vol_after = shape_volume(&next);
                    let mut vol_ok = vol_after.is_finite()
                        && vol_after > 1e-9
                        && ((*is_convex && vol_after < vol_before - 1e-12)
                            || (!*is_convex && vol_after > vol_before + 1e-12));
                    if !vol_ok {
                        // On trimmed multi-span B-splines (e.g. repeated C¹ knots), quick Gauss
                        // quadrature in `shape_volume` can differ from exact volume by more than
                        // the blend's volume. Re-verify with adaptive high-accuracy volume props.
                        if let (Ok((pb, _)), Ok((pa, _))) = (
                            occt_gprop::brep_gprop::volume_properties_full(&current, 1e-7, false),
                            occt_gprop::brep_gprop::volume_properties_full(&next, 1e-7, false),
                        ) {
                            let vb_exact = pb.mass();
                            let va_exact = pa.mass();
                            vol_ok = va_exact.is_finite()
                                && va_exact > 1e-9
                                && ((*is_convex && va_exact < vb_exact - 1e-12)
                                    || (!*is_convex && va_exact > vb_exact + 1e-12));
                        }
                    }
                    if vol_ok {
                        apply_direct_mod_tracks(&mut gen_tracks, &mut mod_tracks, &mod_pairs, None);
                        for &sp_idx in spec_indices {
                            gen_tracks.push((
                                prepared[sp_idx].orig_edge.as_shape().clone(),
                                blends.clone(),
                            ));
                        }
                        current_vol = Some(vol_after);
                        current = next;
                        continue;
                    }
                }
            }
        }

        // Fast direct topological B-Rep reconstruction for concave Planar-Planar creases whose
        // endpoints run tangentially onto two tangent cylindrical rounds (e.g. drafted cross).
        if let ExecutionStep::Single(sp_idx) = step {
            let sp = &prepared[*sp_idx];
            if let (
                OpParams::Fillet { r1, variable: false, .. },
                PreparedGeom::PlanarPlanar { p0, p1, n1, n2, is_convex: false, .. },
            ) = (&sp.op, &sp.geom)
            {
                if let Ok(Some((next, blends, mod_pairs))) =
                    apply_concave_crease_into_rounds_direct(&current, p0, p1, n1, n2, *r1)
                {
                    let vol_after = shape_volume(&next);
                    if vol_after.is_finite() && vol_after > vol_before + 1e-12 {
                        apply_direct_mod_tracks(&mut gen_tracks, &mut mod_tracks, &mod_pairs, None);
                        gen_tracks.push((sp.orig_edge.as_shape().clone(), blends));
                        current_vol = Some(vol_after);
                        current = next;
                        continue;
                    }
                }
            }
        }

        // Fast direct topological B-Rep reconstruction for variable-radius Planar-Planar and
        // full/partial Plane-Cylinder fillets (avoids SolidClassifier non-analytic limitations on BSpline tools).
        if let ExecutionStep::Single(sp_idx) = step {
            let sp = &prepared[*sp_idx];
            if let OpParams::Fillet { r1, r2, variable: true, law, envelope, .. } = &sp.op {
                let direct_res = match &sp.geom {
                    PreparedGeom::PlanarPlanar { p0, p1, u_e, len, n1, n2, is_convex, .. } => {
                        apply_var_rad_planar_direct(
                        &current,
                        p0,
                        p1,
                        u_e,
                        *len,
                        n1,
                        n2,
                        *is_convex,
                        *r1,
                        *r2,
                        BlendSection::Arc,
                        *envelope,
                    )?
                        .map(|r| (r, *is_convex))
                    }
        PreparedGeom::AxisymmetricCircle {
                        center,
                        z_dir,
                        x_dir,
                        y_dir,
                        radius,
                        u0,
                        u1,
                        is_full: true,
                        n1_rz,
                        n2_rz,
                        f1_type: SurfaceType::Plane,
                        f2_type: SurfaceType::Cylinder,
                        is_convex,
                        ..
                    } => {
                        let n_p_sign = if n1_rz.1 >= 0.0 { 1.0 } else { -1.0 };
                        let n_r_sign = if n2_rz.0 >= 0.0 { 1.0 } else { -1.0 };
                        apply_var_rad_plane_cyl_direct(
                            &current, center, z_dir, x_dir, y_dir, *radius, *u0, *u1, n_p_sign,
                            n_r_sign, *is_convex, *r1, *r2,
                        )?
                        .map(|r| (r, *is_convex))
                    }
        PreparedGeom::AxisymmetricCircle {
                        center,
                        z_dir,
                        radius,
                        is_full: false,
                        n1_rz,
                        n2_rz,
                        f1_type: SurfaceType::Plane,
                        f2_type: SurfaceType::Cylinder,
                        is_convex,
                        ..
                    } => {
                        let n_p_sign = if n1_rz.1 >= 0.0 { 1.0 } else { -1.0 };
                        let n_r_sign = if n2_rz.0 >= 0.0 { 1.0 } else { -1.0 };
                        apply_var_rad_plane_cyl_open_direct(
                            &current,
                            center,
                            z_dir,
                            *radius,
                            n_p_sign,
                            n_r_sign,
                            *is_convex,
                            *r1,
                            *r2,
                            law,
                            BlendSection::Arc,
                        )?
                        .map(|r| (r, *is_convex))
                    }
                    _ => None,
                };
                if let Some(((next, blends, mod_pairs), is_convex)) = direct_res {
                    let vol_after = shape_volume(&next);
                    if !vol_after.is_finite() || vol_after <= 1e-9 {
                        return Err(Error::NotDone("variable-radius fillet produced degenerate solid"));
                    }
                    if is_convex && vol_after >= vol_before - 1e-12 {
                        return Err(Error::NotDone("convex variable-radius fillet did not remove material"));
                    }
                    if !is_convex && vol_after <= vol_before + 1e-12 {
                        return Err(Error::NotDone("concave variable-radius fillet did not add material"));
                    }
                    apply_direct_mod_tracks(&mut gen_tracks, &mut mod_tracks, &mod_pairs, None);
                    gen_tracks.push((sp.orig_edge.as_shape().clone(), blends));
                    current_vol = Some(vol_after);
                    current = next;
                    continue;
                }
            }
        }

        let mut clf = SolidClassifier::new(&current).map_err(|e| Error::Message(e.to_string()))?;

        let (tool, step_blends, is_convex): (Shape, Vec<(usize, Shape)>, bool) = match step {
            ExecutionStep::TangentChain {
                n_p,
                wall_dot_plane,
                is_convex,
                is_fillet,
                d_plane,
                d_wall,
                is_closed,
                segs,
            } => {
                // Where an open concave chain ends on a face leaning back over it or splayed out
                // from it, the blend runs on to that face's plane (OCCT's intersection at end).
                let clips = if !*is_convex && !*is_closed {
                    tangent_chain_end_clips(&current, vol_before, &mut clf, &prepared, segs)
                } else {
                    [None, None]
                };
                let (t, mut blends) = build_tangent_chain_tool(
                    &current,
                    vol_before,
                    &prepared,
                    &mut clf,
                    *n_p,
                    *wall_dot_plane,
                    *is_convex,
                    *is_fillet,
                    *d_plane,
                    *d_wall,
                    *is_closed,
                    segs,
                    (
                        clips[0].map_or(0.0, |(_, ext)| ext),
                        clips[1].map_or(0.0, |(_, ext)| ext),
                    ),
                )?;
                let mut t = t;
                let span: f64 = segs
                    .iter()
                    .map(|sg| sg.p_start.distance(&sg.p_end) + sg.r_start.max(sg.r_end))
                    .sum();
                for ((pt, nc), _) in clips.iter().flatten() {
                    let (t_cl, b_cl) = clip_tagged_tool_by_halfspace(t, blends, pt, nc, span)?;
                    t = t_cl;
                    blends = b_cl;
                }
                if shape_volume(&t) < 0.0 {
                    t = t.reversed();
                }
                (t, blends, *is_convex)
            }
            ExecutionStep::RollingBallChain {
                spec_indices,
                reversed_flags,
                is_closed,
                is_convex,
                is_fillet,
                r1,
                r2,
            } => {
                let segments = match_rolling_ball_segments(
                    &current,
                    &prepared,
                    spec_indices,
                    reversed_flags,
                )?;
                let (t, blend_faces) = if !*is_fillet {
                    if *is_closed || !*is_convex {
                        return Err(Error::NotImplemented(
                            "closed/concave free-form chamfer BOP fallback disabled",
                        ));
                    }
                    let (d_f1, d_f2) =
                        resolve_rolling_ball_chamfer_dists(&prepared, spec_indices, &segments, *r1, *r2);
                    build_chamfer_tool(&mut clf, &segments, false, true, d_f1, d_f2)?
                } else {
                    let bowed_rim = if !*is_closed && (r1 - r2).abs() < 1e-12 && segments.len() == 1 {
                        try_build_bowed_curved_rim_riding_tool(
                            &current,
                            vol_before,
                            Some(&mut clf),
                            &segments[0],
                            *is_convex,
                            *r1,
                        )?
                    } else {
                        None
                    };
                    if let Some((t, bfs)) = bowed_rim {
                        (t, bfs)
                    } else {
                    let ends = if !*is_closed && !*is_convex {
                        let last = segments.len() - 1;
                        [
                            concave_chain_end_plane(&current, vol_before, &segments[0], true, &prepared, spec_indices),
                            concave_chain_end_plane(&current, vol_before, &segments[last], false, &prepared, spec_indices),
                        ]
                    } else {
                        [None, None]
                    };
                    let to_planes = if ends.iter().any(Option::is_some) {
                        build_rolling_ball_tool_to_end_planes(&mut clf, &segments, *r1, *r2, ends).ok()
                    } else {
                        None
                    };
                    if let Some((mut t, mut bfs, extended)) = to_planes {
                        let span = ends
                            .iter()
                            .flatten()
                            .map(|e| e.pt)
                            .collect::<Vec<_>>()
                            .windows(2)
                            .map(|w| w[0].distance(&w[1]))
                            .fold(0.0_f64, f64::max)
                            + 20.0 * r1.max(*r2);
                        for (k, end) in ends.iter().enumerate() {
                            if let (true, Some(pl)) = (extended[k], end) {
                                (t, bfs) = clip_tool_by_halfspace(t, bfs, &pl.pt, &pl.n_out, span)?;
                            }
                        }
                        (t, bfs)
                    } else {
                        build_rolling_ball_tool(&mut clf, &segments, *is_closed, *is_convex, *r1, *r2)?
                    }
                    }
                };
                let mut blends = Vec::new();
                for &sp_idx in spec_indices {
                    for bf in &blend_faces {
                        blends.push((sp_idx, bf.clone()));
                    }
                }
                (t, blends, *is_convex)
            }
            ExecutionStep::Single(sp_idx) => {
                let (t, bfs, ic) = build_step_tool(&current, vol_before, &mut clf, &prepared, *sp_idx)?;
                let blends = bfs.into_iter().map(|bf| (*sp_idx, bf)).collect();
                (t, blends, ic)
            }
        };

        // For a fuse: which face of `current` each face of the result is a piece of.
        let mut fuse_origin: Option<std::collections::HashMap<usize, usize>> = None;
        let (next_raw, resolved_blends) = if is_convex {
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
            let mut per_spec: Vec<(usize, Vec<Shape>)> = Vec::new();
            for (sp_idx, bf) in &step_blends {
                let m = bop.modified(bf);
                let out = if !m.is_empty() {
                    m.to_vec()
                } else if !bop.is_deleted(bf) {
                    vec![bf.clone()]
                } else {
                    Vec::new()
                };
                if let Some((_, existing)) = per_spec.iter_mut().find(|(i, _)| i == sp_idx) {
                    existing.extend(out);
                } else {
                    per_spec.push((*sp_idx, out));
                }
            }
            (bop.shape().clone(), per_spec)
        } else {
            let bop = Fuse::new(current.clone(), tool);
            if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
                return Err(Error::NotDone("boolean fuse failed during fillet/chamfer"));
            }
            let mut origin = std::collections::HashMap::new();
            let mut fm = IndexedMapOfShape::new();
            top_exp::map_shapes(&current, ShapeEnum::Face, &mut fm);
            for i in 1..=fm.extent() {
                let f = fm.find_key(i);
                let m = bop.modified(f);
                if !m.is_empty() {
                    for piece in m.iter() {
                        origin.insert(piece.tshape_addr(), i);
                    }
                } else if !bop.is_deleted(f) {
                    origin.insert(f.tshape_addr(), i);
                }
            }
            fuse_origin = Some(origin);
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
            let mut per_spec: Vec<(usize, Vec<Shape>)> = Vec::new();
            for (sp_idx, bf) in &step_blends {
                let m = bop.modified(bf);
                let out = if !m.is_empty() {
                    m.to_vec()
                } else if !bop.is_deleted(bf) {
                    vec![bf.clone()]
                } else {
                    Vec::new()
                };
                if let Some((_, existing)) = per_spec.iter_mut().find(|(i, _)| i == sp_idx) {
                    existing.extend(out);
                } else {
                    per_spec.push((*sp_idx, out));
                }
            }
            (bop.shape().clone(), per_spec)
        };

        let mut next = unwrap_single_solid(next_raw)?;
        let mut resolved_blends = resolved_blends;
        let mut vol_after = shape_volume(&next);
        if let Some(origin) = &fuse_origin {
            // The fuse leaves a face the tool's end lies on split along the tool's outline, where
            // OCCT extends that face (ChFi3d_Builder::PerformIntersectionAtEnd): join the pieces
            // of each face of `current` with the tool's faces in its plane, never two faces of
            // `current` with each other.
            if let Ok((merged, merges)) = merge_coplanar_planar_faces_by(&next, |f: &Face| {
                origin.get(&f.as_shape().tshape_addr()).copied()
            }) {
                if !merges.is_empty() {
                    let vol_m = shape_volume(&merged);
                    if vol_m.is_finite() && (vol_m - vol_after).abs() <= 1e-9 * vol_after.abs().max(1.0) {
                        let remap = |shapes: &mut Vec<Shape>| {
                            let mut out: Vec<Shape> = Vec::with_capacity(shapes.len());
                            for sh in shapes.drain(..) {
                                let to = merges.iter().find(|(olds, _)| {
                                    olds.iter().any(|o| o.as_shape().is_same(&sh))
                                });
                                let new_sh = match to {
                                    Some((_, nf)) => nf.as_shape().clone(),
                                    None => sh,
                                };
                                if !out.iter().any(|o| o.is_same(&new_sh)) {
                                    out.push(new_sh);
                                }
                            }
                            *shapes = out;
                        };
                        for (_, shapes) in &mut gen_tracks {
                            remap(shapes);
                        }
                        for (_, shapes) in &mut mod_tracks {
                            remap(shapes);
                        }
                        for (_, shapes) in &mut resolved_blends {
                            remap(shapes);
                        }
                        next = merged;
                        vol_after = vol_m;
                    }
                }
            }
        }
        if !vol_after.is_finite() || vol_after <= 1e-9 {
            return Err(Error::NotDone("fillet/chamfer produced degenerate solid"));
        }
        if is_convex && vol_after >= vol_before - 1e-12 {
            return Err(Error::NotDone("convex fillet/chamfer did not remove material"));
        }
        if !is_convex && vol_after <= vol_before + 1e-12 {
            return Err(Error::NotDone("concave fillet/chamfer did not add material"));
        }

        for (sp_idx, faces) in resolved_blends {
            gen_tracks.push((prepared[sp_idx].orig_edge.as_shape().clone(), faces));
        }
        current_vol = Some(vol_after);
        current = next;
    }

    // Apply exact coplanar corner-cap planes at convex polyhedral vertices where >= 3 chamfered
    // planar-planar edges met in the same MakeChamfer batch (e.g., octahedron-all-edges!).
    if prepared.len() >= 3 {
        if let Some(capped) = apply_coplanar_chamfer_corner_caps(&current, &prepared)? {
            current = capped;
        }
        if let Some(filled) = apply_concave_3edge_fillet_corner_caps(&current, &prepared)? {
            current = filled;
        }
    }

    // Final validity verification so we never silently return a corrupted solid.
    // Note: `occt_check` returns `NotImplemented` for `Geom2dInt` self-intersection checks on
    // free-form BSpline pcurves when `geom_controls = true`; in that case fall back to
    // `geom_controls = false` (which still validates all topology, tolerances, closedness,
    // orientations, same-parameter, and solid/shell structure).
    let mut check_diag = String::new();
    let valid = match Analyzer::new(&current, true) {
        Ok(a) => {
            let ok = a.is_valid(&current).unwrap_or(false);
            if !ok {
                let mut parts = Vec::new();
                for i in 1..=a.extent() {
                    if let Some(res) = a.result_at(i) {
                        let stype = a.find_key(i).shape_type();
                        let top_bad: Vec<_> = res
                            .status()
                            .iter()
                            .filter(|s| **s != occt_check::Status::NoError)
                            .collect();
                        if !top_bad.is_empty() {
                            parts.push(format!("{:?}:{:?}", stype, top_bad));
                        }
                        for (ctx, sts) in res.base().contexts() {
                            let bad: Vec<_> = sts
                                .iter()
                                .filter(|s| **s != occt_check::Status::NoError)
                                .collect();
                            if !bad.is_empty() {
                                parts.push(format!("{:?}@{:?}:{:?}", stype, ctx.shape_type(), bad));
                                if parts.len() >= 8 {
                                    break;
                                }
                            }
                        }
                        if parts.len() >= 8 {
                            break;
                        }
                    }
                }
                check_diag = parts.join(", ");
            }
            ok
        }
        Err(occt_check::Error::NotImplemented(_)) => match Analyzer::new(&current, false) {
            Ok(a) => {
                let ok = a.is_valid(&current).unwrap_or(false);
                if !ok {
                    let mut parts = Vec::new();
                    for i in 1..=a.extent() {
                        if let Some(res) = a.result_at(i) {
                            let stype = a.find_key(i).shape_type();
                            for (ctx, sts) in res.base().contexts() {
                                let bad: Vec<_> = sts
                                    .iter()
                                    .filter(|s| **s != occt_check::Status::NoError)
                                    .collect();
                                if !bad.is_empty() {
                                    parts.push(format!("{:?}@{:?}:{:?}", stype, ctx.shape_type(), bad));
                                    if parts.len() >= 8 {
                                        break;
                                    }
                                }
                            }
                            if parts.len() >= 8 {
                                break;
                            }
                        }
                    }
                    check_diag = parts.join(", ");
                }
                ok
            }
            Err(e) => {
                check_diag = format!("err2: {e}");
                false
            }
        },
        Err(e) => {
            check_diag = format!("err: {e}");
            false
        }
    };
    if !valid {
        return Err(Error::Message(format!(
            "general fillet/chamfer failed BRepCheck validity ({check_diag})"
        )));
    }

    // Verify closed manifold topology: every non-degenerate edge must belong to >= 2 face uses
    // (or appear twice as a seam on a closed periodic surface).
    {
        let mut ef_final = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(&current, ShapeEnum::Edge, ShapeEnum::Face, &mut ef_final);
        for i in 1..=ef_final.extent() {
            if let Ok(e) = to_edge(ef_final.find_key(i)) {
                if brep_tool::degenerated(&e) {
                    continue;
                }
                let adj = ef_final.find_from_index(i);
                let is_seam = adj.len() == 1
                    && to_face(&adj[0])
                        .map(|f| brep_tool::is_closed_on_face(&e, &f))
                        .unwrap_or(false);
                if adj.len() < 2 && !is_seam {
                    return Err(Error::NotDone(
                        "general fillet/chamfer left open boundary edge",
                    ));
                }
            }
        }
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

/// General analytical & rolling-ball fallback for `build_fillet`.
pub(crate) fn build_general_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    let mut raw = Vec::with_capacity(specs.len());
    for sp in specs {
        let op = match &sp.section {
            Some(sb) => OpParams::Chamfer {
                method: ChamfMethod::TwoDist,
                d1: sb.d1,
                d2: sb.d2,
                angle: 0.0,
                ref_face_fp: sb.ref_face.as_ref().map(FaceFingerprint::from_face),
                section: Some(sb.section.clone()),
            },
            None => OpParams::Fillet {
                r1: sp.r1,
                r2: sp.r2,
                variable: sp.variable,
                law: sp.law.clone(),
                envelope: sp.var_section == VariableSection::Envelope,
                corner: sp.corner,
            },
        };
        raw.push((sp.edge.clone(), op));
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
                section: None,
            },
        ));
    }
    run_general_ops(input, raw)
}

/// A chamfer whose distances vary linearly along its edge (`ChamferEdgeSpec::law`), built
/// directly with straight sections: on a straight edge between two planes (the chamfer is the
/// bilinear patch ruled by its sections) or on an open circular edge between a plane and a coaxial
/// cylinder (ruled between its two rails, each ruling in its half plane). One such chamfer per
/// build; any other edge is refused.
pub(crate) fn build_general_variable_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    let [sp] = specs else {
        return Err(Error::NotImplemented(
            "a variable-distance chamfer is built one edge at a time, on its own",
        ));
    };
    let Some(law) = sp.law else {
        return Err(Error::Domain(
            "variable-distance chamfer without a distance law",
        ));
    };
    let ChamferLaw::Linear { on_ref, on_other } = law;
    let ref_face_fp = sp.ref_face.as_ref().map(FaceFingerprint::from_face);
    // The face a distance pair belongs to: `on_ref` to the reference face (or the edge's first
    // face when none is named), `on_other` to the other.
    let pair_for = |f1_fp: &FaceFingerprint, f2_fp: &FaceFingerprint| match &ref_face_fp {
        Some(rf) if rf.matches(f2_fp) && !rf.matches(f1_fp) => (on_other, on_ref),
        _ => (on_ref, on_other),
    };

    let raw = vec![(
        sp.edge.clone(),
        OpParams::Fillet {
            r1: on_ref.0.max(on_other.0),
            r2: on_ref.1.max(on_other.1),
            variable: true,
            law: RadiusLaw::Linear,
            envelope: false,
            corner: CornerStyle::default(),
        },
    )];
    let prepared = prepare_specs(input, raw)?;
    let [psp] = prepared.as_slice() else {
        return Err(Error::NotImplemented(
            "variable-distance chamfer on this edge",
        ));
    };
    let current = unwrap_single_solid(input.clone())?;
    let vol_before = shape_volume(&current);

    let refused = || {
        Error::NotImplemented(
            "a variable-distance chamfer is built on a straight edge between two planes or an \
             open circular edge between a plane and a coaxial cylinder",
        )
    };
    let (next, blends, _mod_pairs, is_convex) = match &psp.geom {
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
            ..
        } => {
            let (on_1, on_2) = pair_for(f1_fp, f2_fp);
            let (next, blends, mods) = apply_var_rad_planar_direct(
                &current,
                p0,
                p1,
                u_e,
                *len,
                n1,
                n2,
                *is_convex,
                0.0,
                0.0,
                BlendSection::Line { on_1, on_2 },
                false,
            )?
            .ok_or_else(refused)?;
            (next, blends, mods, *is_convex)
        }
        PreparedGeom::AxisymmetricCircle {
            center,
            z_dir,
            radius,
            is_full: false,
            n1_rz,
            n2_rz,
            f1_type,
            f2_type,
            f1_fp,
            f2_fp,
            is_convex,
            ..
        } => {
            let (on_1, on_2) = pair_for(f1_fp, f2_fp);
            // The builder takes the plane's setbacks first and the cylinder's second.
            let (n_plane, n_cyl, on_plane, on_cyl) = match (f1_type, f2_type) {
                (SurfaceType::Plane, SurfaceType::Cylinder) => (n1_rz, n2_rz, on_1, on_2),
                (SurfaceType::Cylinder, SurfaceType::Plane) => (n2_rz, n1_rz, on_2, on_1),
                _ => return Err(refused()),
            };
            let n_p_sign = if n_plane.1 >= 0.0 { 1.0 } else { -1.0 };
            let n_r_sign = if n_cyl.0 >= 0.0 { 1.0 } else { -1.0 };
            let (next, blends, mods) = apply_var_rad_plane_cyl_open_direct(
                &current,
                center,
                z_dir,
                *radius,
                n_p_sign,
                n_r_sign,
                *is_convex,
                0.0,
                0.0,
                &RadiusLaw::Linear,
                BlendSection::Line {
                    on_1: on_plane,
                    on_2: on_cyl,
                },
            )?
            .ok_or_else(refused)?;
            (next, blends, mods, *is_convex)
        }
        _ => return Err(refused()),
    };

    let vol_after = shape_volume(&next);
    if !vol_after.is_finite() || vol_after <= 0.0 {
        return Err(Error::NotDone(
            "variable-distance chamfer produced a degenerate solid",
        ));
    }
    if is_convex != (vol_after < vol_before) {
        return Err(Error::NotDone(
            "variable-distance chamfer did not remove (convex) or add (concave) material",
        ));
    }
    let valid = match Analyzer::new(&next, true) {
        Ok(a) => a.is_valid(&next).unwrap_or(false),
        Err(occt_check::Error::NotImplemented(_)) => Analyzer::new(&next, false)
            .ok()
            .and_then(|a| a.is_valid(&next).ok())
            .unwrap_or(false),
        Err(_) => false,
    };
    if !valid {
        return Err(Error::NotDone(
            "variable-distance chamfer failed BRepCheck validity",
        ));
    }
    let mut hist = FilletHistory::default();
    for f in blends {
        hist.record_generated(sp.edge.as_shape(), f);
    }
    Ok((next, hist))
}
