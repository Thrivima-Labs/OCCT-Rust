// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Spline & free-form chamfer and fillet builders:
//! 1. Exact 2.5D prismatic wall-vs-wall fillets & chamfers (extruded B-spline / analytic walls
//!    meeting along a straight edge, including 0°-tangent knife edges and concave/convex corners).
//! 2. Loose-tolerance / flat-BSpline planar solid normalization & exact blend (STEP read solids).
//! 3. Skew end-clipped straight planar-planar chamfers (leaning side walls at eave ends).

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_blend::chfids::ChamfMethod;
use occt_bop::{Common, Fuse};
use occt_brepadaptor::WireExplorer;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeVertex, MakeWire};
use occt_brepbuilder2::modifier::Unplaced;
use occt_check::Analyzer;
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Circle, Curve, CylindricalSurface, GeomCurve, GeomSurface,
    HSurface, Line, Plane, Surface,
};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt, Pnt2d, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeBox;
use occt_prim::prism::MakePrism;
use occt_sewing::Sewing;
use occt_shapeanalysis::shape_analysis;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_abs::State;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face, shell as to_shell, vertex as to_vertex};
use occt_topo::{
    Builder as BRepBuilder, Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape,
    IndexedMapOfShape, Orientation, Shape, ShapeEnum, Vertex, Wire,
};

use crate::chfi3d::rolling_ball::{
    attach_accurate_pcurve_on_face, build_exact_arc_triples_surface, project_pnt_on_surface,
};
use crate::chfi3d::solid_builder::{
    attach_line_pcurve, build_chamfer, build_fillet, ChamferEdgeSpec, FilletEdgeSpec,
    FilletHistory,
};
use crate::error::{Error, Result};

const TOL: f64 = 1e-7;
const SEW_TOL: f64 = 1e-6;

// ============================================================================
// Public dispatch entry points
// ============================================================================

/// Pre-dispatch for chamfers where specialized exact handling supersedes the generic path
/// (currently: skew end-clipped concave planar-planar chamfers on leaning walls).
pub(crate) fn try_pre_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Option<Result<(Shape, FilletHistory)>> {
    if specs.len() == 1 && specs[0].law.is_none() {
        if let Some(res) = try_skew_clipped_chamfer(input, &specs[0]) {
            return Some(res);
        }
    }
    None
}

/// Fallback for chamfers when `build_chamfer` fails.
pub(crate) fn try_fallback_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    if specs.is_empty() || specs.iter().any(|s| s.law.is_some()) {
        return Err(Error::NotImplemented("spline chamfer fallback not applicable"));
    }
    if specs.len() == 1 {
        if let Ok(res) = try_convexity_flip_chamfer(input, &specs[0]) {
            return Ok(res);
        }
        if let Ok(res) = try_prismatic_wall_chamfer(input, &specs[0]) {
            return Ok(res);
        }
    }
    if let Ok(res) = try_loose_planar_chamfer(input, specs) {
        return Ok(res);
    }
    Err(Error::NotImplemented("spline chamfer fallback did not apply"))
}

/// Fallback for fillets when `build_fillet` fails.
pub(crate) fn try_fallback_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    if specs.is_empty() || specs.iter().any(|s| s.variable || s.section.is_some()) {
        return Err(Error::NotImplemented("spline fillet fallback not applicable"));
    }
    if specs.len() == 1 {
        if let Ok(res) = try_convexity_flip_fillet(input, &specs[0]) {
            return Ok(res);
        }
        if let Ok(res) = try_prismatic_wall_fillet(input, &specs[0]) {
            return Ok(res);
        }
    }
    if let Ok(res) = try_loose_planar_fillet(input, specs) {
        return Ok(res);
    }
    Err(Error::NotImplemented("spline fillet fallback did not apply"))
}

// ============================================================================
// Common topology & geometry helpers
// ============================================================================

fn shape_volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .map(|p| p.mass())
        .unwrap_or(0.0)
}

fn collect_faces(s: &Shape) -> Vec<Face> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_face(map.find_key(i)).ok())
        .collect()
}

fn face_surface_world(face: &Face) -> Option<HSurface> {
    let (Some(hs), loc) = brep_tool::surface(face) else {
        return None;
    };
    if loc.is_identity() {
        Some(hs)
    } else {
        hs.transformed(loc.transformation()).ok().map(Arc::new)
    }
}

fn planar_face_plane(face: &Face, vol_sign: f64) -> Option<(Pnt, Vec3)> {
    let hs = face_surface_world(face)?;
    let Surface::Plane(pl) = hs.as_ref() else {
        return None;
    };
    let pos = pl.position();
    let handed = if pos.direct() { 1.0 } else { -1.0 };
    let ori = if face.as_shape().orientation() == Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    Some((
        *pos.location(),
        Vec3::from_dir(pos.direction()).scaled(handed * ori * vol_sign),
    ))
}

/// Checks if a surface is geometrically planar (either `Plane` or flat `BSplineSurface`) and
/// returns `(origin, unit_geometric_normal)` where the geometric normal is `dS/du × dS/dv`.
fn surface_best_plane(surf: &Surface) -> Option<(Pnt, Vec3, bool)> {
    match surf {
        Surface::Plane(pl) => {
            let pos = pl.position();
            let handed = if pos.direct() { 1.0 } else { -1.0 };
            let n = Vec3::from_dir(pos.direction()).scaled(handed);
            Some((*pos.location(), n, false))
        }
        Surface::BSpline(bs) => {
            let (nu, nv) = (bs.nb_u_poles(), bs.nb_v_poles());
            if nu < 2 || nv < 2 {
                return None;
            }
            let mut pts = Vec::with_capacity((nu * nv) as usize);
            for i in 1..=nu {
                for j in 1..=nv {
                    pts.push(bs.pole(i, j).ok()?);
                }
            }
            let p0 = pts[0];
            // Find two well-separated directions from corners / poles.
            let p_u = bs.pole(nu, 1).ok()?;
            let p_v = bs.pole(1, nv).ok()?;
            let vu = Vec3::from_points(&p0, &p_u);
            let vv = Vec3::from_points(&p0, &p_v);
            let n = vu.crossed(&vv).normalized().ok()?;
            // Verify ALL poles lie within 1e-8 of this plane.
            for p in &pts {
                let d = Vec3::from_points(&p0, p).dot(&n).abs();
                if d > 1e-8 {
                    return None;
                }
            }
            // Also verify geometric normal at center agrees with `n`.
            let (u0, u1, v0, v1) = bs.bounds();
            let d1 = bs.d1(0.5 * (u0 + u1), 0.5 * (v0 + v1)).ok()?;
            let ng = d1.d1u.crossed(&d1.d1v).normalized().ok()?;
            let n_final = if ng.dot(&n) >= 0.0 { n } else { n.reversed() };
            Some((p0, n_final, true))
        }
        _ => None,
    }
}

fn split_face_wires(face: &Face) -> (Wire, Vec<Wire>) {
    let outer = shape_analysis::outer_wire(face);
    let mut holes = Vec::new();
    let mut ex = Explorer::find(face.as_shape(), ShapeEnum::Wire);
    while ex.more() {
        let w = Wire::from_shape_unchecked(ex.current().clone());
        if !w.as_shape().is_same(outer.as_shape()) {
            holes.push(w);
        }
        ex.next();
    }
    (outer, holes)
}

fn sew_faces_to_solid(faces: &[Face]) -> Result<Shape> {
    let mut sew = Sewing::new(SEW_TOL, true, true, true, false);
    for f in faces {
        sew.add(f.as_shape())
            .map_err(|e| Error::Message(e.to_string()))?;
    }
    sew.perform().map_err(|e| Error::Message(e.to_string()))?;
    if sew.nb_free_edges() > 0 {
        return Err(Error::Construction(
            "sewing spline blend faces left free boundary edges",
        ));
    }
    let sewed = sew.sewed_shape().clone();
    let mut sh_map = IndexedMapOfShape::new();
    top_exp::map_shapes(&sewed, ShapeEnum::Shell, &mut sh_map);
    if sh_map.extent() == 0 {
        return Err(Error::Construction("sewing spline blend produced no shell"));
    }
    let mut shells = Vec::with_capacity(sh_map.extent());
    for i in 1..=sh_map.extent() {
        let sh = to_shell(sh_map.find_key(i))?;
        sh.as_shape().set_closed(true);
        shells.push(sh);
    }
    let mut solid = MakeSolid::from_shells(&shells)?.solid().clone().into_shape();
    if shape_volume(&solid) < 0.0 {
        let rev_shells: Vec<_> = shells
            .into_iter()
            .map(|sh| occt_topo::Shell::from_shape_unchecked(sh.as_shape().reversed()))
            .collect();
        solid = MakeSolid::from_shells(&rev_shells)?
            .solid()
            .clone()
            .into_shape();
    }
    if shape_volume(&solid) <= 1e-12 {
        return Err(Error::Construction("spline blend produced zero-volume solid"));
    }
    let an = Analyzer::new(&solid, false).map_err(|e| Error::Message(e.to_string()))?;
    if !an.is_valid_shape().map_err(|e| Error::Message(e.to_string()))? {
        return Err(Error::Construction(
            "spline blend result failed BRepCheck validation",
        ));
    }
    Ok(solid)
}

fn unwrap_single_solid(s: Shape) -> Result<Shape> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(&s, ShapeEnum::Solid, &mut map);
    if map.extent() != 1 {
        return Err(Error::Construction("expected single solid result"));
    }
    Ok(map.find_key(1).clone())
}

fn classify_pnt(clf: &mut SolidClassifier, p: &Pnt) -> State {
    let _ = clf.perform(p, 1e-7);
    clf.state()
}

fn edge_end_points(e: &Edge, cumori: bool) -> Result<(Pnt, Pnt)> {
    let (Some(c), a, b) = brep_tool::curve_transformed(e)? else {
        let (v0, v1) = top_exp::vertices(e, cumori);
        if v0.as_shape().is_null() || v1.as_shape().is_null() {
            return Err(Error::Construction("edge has neither curve nor vertices"));
        }
        return Ok((brep_tool::pnt(&v0), brep_tool::pnt(&v1)));
    };
    let pa = c.value(a)?;
    let pb = c.value(b)?;
    if cumori && e.as_shape().orientation() == Orientation::Reversed {
        Ok((pb, pa))
    } else {
        Ok((pa, pb))
    }
}

fn straight_edge_geom(e: &Edge) -> Option<(Pnt, Pnt, Vec3, f64)> {
    if brep_tool::degenerated(e) {
        return None;
    }
    let (Some(c), a, b) = brep_tool::curve_transformed(e).ok()? else {
        return None;
    };
    let p0 = c.value(a).ok()?;
    let p1 = c.value(b).ok()?;
    let pm = c.value(0.5 * (a + b)).ok()?;
    let pq = c.value(0.25 * a + 0.75 * b).ok()?;
    let chord = Vec3::from_points(&p0, &p1);
    let len = chord.magnitude();
    if len <= 1e-7 {
        return None;
    }
    let u = chord.scaled(1.0 / len);
    if Vec3::from_points(&p0, &pm).crossed(&u).magnitude() > 1e-6 * len.max(1.0) {
        return None;
    }
    if Vec3::from_points(&p0, &pq).crossed(&u).magnitude() > 1e-6 * len.max(1.0) {
        return None;
    }
    Some((p0, p1, u, len))
}

fn is_extruded_wall_along(face: &Face, u_e: &Vec3) -> bool {
    let Some(hs) = face_surface_world(face) else {
        return false;
    };
    match hs.as_ref() {
        Surface::Plane(pl) => Vec3::from_dir(pl.position().direction()).dot(u_e).abs() < 1e-6,
        Surface::Cylinder(cyl) => {
            Vec3::from_dir(cyl.position().direction()).dot(u_e).abs() > 1.0 - 1e-6
        }
        Surface::LinearExtrusion(ext) => {
            Vec3::from_dir(ext.direction()).dot(u_e).abs() > 1.0 - 1e-6
        }
        Surface::BSpline(bs) => {
            let (u0, u1, v0, v1) = bs.bounds();
            let um = 0.5 * (u0 + u1);
            let vm = 0.5 * (v0 + v1);
            if let (Ok(d1), Ok(d2)) = (bs.d1(um, vm), bs.d2(um, vm)) {
                let v_par = d1
                    .d1v
                    .normalized()
                    .map(|d| d.dot(u_e).abs() > 1.0 - 1e-6)
                    .unwrap_or(false)
                    && d2.d2v.magnitude() < 1e-6 * d1.d1v.magnitude().max(1.0);
                let u_par = d1
                    .d1u
                    .normalized()
                    .map(|d| d.dot(u_e).abs() > 1.0 - 1e-6)
                    .unwrap_or(false)
                    && d2.d2u.magnitude() < 1e-6 * d1.d1u.magnitude().max(1.0);
                v_par || u_par
            } else {
                false
            }
        }
        _ => false,
    }
}

// ============================================================================
// 1. Exact 2.5D Prismatic Wall-vs-Wall Fillet & Chamfer
// ============================================================================

#[derive(Clone, Copy)]
enum PrismaticOp {
    Fillet(f64),
    Chamfer(f64, f64), // (d on f1, d on f2)
}

fn map_unplaced_edge(flat: &Unplaced, e: &Edge) -> Result<Edge> {
    if flat.is_unchanged() {
        Ok(e.clone())
    } else {
        let s = flat
            .copy_of(e.as_shape())
            .ok_or(Error::NoSuchObject("edge not found in unplaced solid"))?;
        Ok(to_edge(&s)?)
    }
}

fn map_unplaced_face(flat: &Unplaced, f: &Face) -> Result<Face> {
    if flat.is_unchanged() {
        Ok(f.clone())
    } else {
        let s = flat
            .copy_of(f.as_shape())
            .ok_or(Error::NoSuchObject("face not found in unplaced solid"))?;
        Ok(to_face(&s)?)
    }
}

fn clip_solid_by_halfspace(tool: Shape, pt: &Pnt, n_out: &Vec3, span: f64) -> Result<Shape> {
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
    let hs_box = MakeBox::from_axes(
        Ax2::new(corner, n_keep, *vx)?,
        2.0 * half_w,
        2.0 * half_w,
        depth,
    )
    .solid()
    .map_err(|e| Error::Message(e.to_string()))?
    .into_shape();
    let bop = Common::new(tool, hs_box);
    if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
        return Err(Error::NotDone("half-space clip failed"));
    }
    unwrap_single_solid(bop.shape().clone())
}

fn try_prismatic_wall_fillet(
    input: &Shape,
    spec: &FilletEdgeSpec,
) -> Result<(Shape, FilletHistory)> {
    if !spec.r1.is_finite() || spec.r1 <= 1e-9 {
        return Err(Error::Domain("fillet radius must be positive"));
    }
    let flat = Unplaced::new(input).map_err(|e| Error::Message(e.to_string()))?;
    let s = flat.shape();
    let e_mapped = map_unplaced_edge(&flat, &spec.edge)?;
    let res = build_prismatic_wall_blend(s, &e_mapped, PrismaticOp::Fillet(spec.r1), None)?;
    Ok((res, FilletHistory::default()))
}

fn try_prismatic_wall_chamfer(
    input: &Shape,
    spec: &ChamferEdgeSpec,
) -> Result<(Shape, FilletHistory)> {
    let flat = Unplaced::new(input).map_err(|e| Error::Message(e.to_string()))?;
    let s = flat.shape();
    let e_mapped = map_unplaced_edge(&flat, &spec.edge)?;
    let ref_mapped = spec
        .ref_face
        .as_ref()
        .and_then(|rf| map_unplaced_face(&flat, rf).ok());
    let d1 = spec.d1;
    let d2 = match spec.method {
        ChamfMethod::Sym => d1,
        ChamfMethod::TwoDist => spec.d2,
        ChamfMethod::DistAngle => d1 * spec.angle.tan(),
    };
    if !d1.is_finite() || !d2.is_finite() || d1 <= 1e-9 || d2 <= 1e-9 {
        return Err(Error::Domain("chamfer distances must be positive"));
    }
    let res = build_prismatic_wall_blend(
        s,
        &e_mapped,
        PrismaticOp::Chamfer(d1, d2),
        ref_mapped.as_ref(),
    )?;
    Ok((res, FilletHistory::default()))
}

struct WallCurve2D {
    curve3d: Arc<Curve>,
    s_a: f64,
    s_b: f64,
    /// Parameter at the corner `p0` (either `s_a` or `s_b`).
    s_corner: f64,
    /// Parameter at the far end of the bottom edge.
    s_far: f64,
    /// Direction from corner into wall: +1.0 if s_corner == s_a else -1.0.
    s_dir: f64,
    /// Sign `±1.0` so that `n_in(s) = n_sign * (-ty, tx)` points INTO the solid.
    n_sign: f64,
    origin: Pnt,
    ex: Vec3,
    ey: Vec3,
}

impl WallCurve2D {
    fn pt(&self, s: f64) -> Option<[f64; 2]> {
        let p = self.curve3d.d0(s).ok()?;
        let v = Vec3::from_points(&self.origin, &p);
        Some([v.dot(&self.ex), v.dot(&self.ey)])
    }

    fn d1(&self, s: f64) -> Option<([f64; 2], [f64; 2])> {
        let d = self.curve3d.d1(s).ok()?;
        let v = Vec3::from_points(&self.origin, &d.p);
        Some((
            [v.dot(&self.ex), v.dot(&self.ey)],
            [d.d1.dot(&self.ex), d.d1.dot(&self.ey)],
        ))
    }

    fn inward_normal(&self, s: f64) -> Option<[f64; 2]> {
        let (_, t) = self.d1(s)?;
        let l = (t[0] * t[0] + t[1] * t[1]).sqrt();
        if l < 1e-15 {
            return None;
        }
        Some([-self.n_sign * t[1] / l, self.n_sign * t[0] / l])
    }

    fn offset_center(&self, s: f64, signed_r: f64) -> Option<[f64; 2]> {
        let p = self.pt(s)?;
        let n = self.inward_normal(s)?;
        Some([p[0] + signed_r * n[0], p[1] + signed_r * n[1]])
    }

    fn in_interior(&self, s: f64) -> bool {
        let lo = self.s_a.min(self.s_b);
        let hi = self.s_a.max(self.s_b);
        let margin = 1e-9 * (hi - lo).max(1.0);
        s > lo + margin && s < hi - margin
    }

    /// Parameter along curve at approximate arc length `arc_s` from `s_corner`.
    fn param_at_small_dist(&self, target: f64) -> f64 {
        let speed = self
            .d1(self.s_corner)
            .map(|(_, t)| (t[0] * t[0] + t[1] * t[1]).sqrt())
            .unwrap_or(1.0)
            .max(1e-9);
        let ds = (target / speed).min(0.45 * (self.s_far - self.s_corner).abs());
        self.s_corner + self.s_dir * ds
    }
}

/// Find the edge in `face` that lies in plane `(p_plane, u_e)` and touches `p_corner`.
fn find_cap_edge_on_wall(
    wall: &Face,
    p_corner: &Pnt,
    u_e: &Vec3,
    vertical_edge: &Edge,
) -> Option<Edge> {
    let mut ex = Explorer::find(wall.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        ex.next();
        if brep_tool::degenerated(&e) || e.as_shape().is_same(vertical_edge.as_shape()) {
            continue;
        }
        let Ok((Some(c), a, b)) = brep_tool::curve_transformed(&e) else {
            continue;
        };
        let (Ok(pa), Ok(pb), Ok(pm)) = (c.value(a), c.value(b), c.value(0.5 * (a + b))) else {
            continue;
        };
        let da = Vec3::from_points(p_corner, &pa).dot(u_e).abs();
        let db = Vec3::from_points(p_corner, &pb).dot(u_e).abs();
        let dm = Vec3::from_points(p_corner, &pm).dot(u_e).abs();
        if da < 1e-5 && db < 1e-5 && dm < 1e-5 {
            if pa.distance(p_corner) < 1e-5 || pb.distance(p_corner) < 1e-5 {
                return Some(e);
            }
        }
    }
    None
}

/// Find the planar cap face(s) at `p_cap` containing `e1` and `e2` (normal parallel to `u_e`).
/// If a boolean left multiple coplanar cap faces meeting at `p_cap`, returns all coplanar faces
/// in the connected component on that plane so they can be merged cleanly.
fn find_planar_cap_faces(
    solid: &Shape,
    e1: &Edge,
    e2: &Edge,
    p_cap: &Pnt,
    u_e: &Vec3,
    vol_sign: f64,
) -> Option<Vec<Face>> {
    // First collect all planar faces lying on plane (p_cap, u_e).
    let mut on_plane: Vec<(Face, Vec3)> = Vec::new();
    for f in collect_faces(solid) {
        let Some(hs) = face_surface_world(&f) else {
            continue;
        };
        let Some((pf, ng, _)) = surface_best_plane(hs.as_ref()) else {
            continue;
        };
        let ori = if f.as_shape().orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
        let n_out = ng.scaled(ori * vol_sign);
        if n_out.dot(u_e).abs() < 1.0 - 1e-6 {
            continue;
        }
        if Vec3::from_points(&pf, p_cap).dot(&n_out).abs() > 1e-4 {
            continue;
        }
        on_plane.push((f, n_out));
    }
    let has_edge = |f: &Face, target: &Edge| -> bool {
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            if ex.current().is_same(target.as_shape()) {
                return true;
            }
            ex.next();
        }
        false
    };
    let f_e1 = on_plane.iter().find(|(f, _)| has_edge(f, e1))?;
    let f_e2 = on_plane.iter().find(|(f, _)| has_edge(f, e2))?;
    if f_e1.0.as_shape().is_same(f_e2.0.as_shape()) {
        return Some(vec![f_e1.0.clone()]);
    }
    // Check they have the same outward normal (coplanar on same side of solid).
    if f_e1.1.dot(&f_e2.1) < 1.0 - 1e-5 {
        return None;
    }
    let target_n = f_e1.1;
    // Collect all coplanar faces with same outward normal on this plane.
    let same_plane: Vec<Face> = on_plane
        .into_iter()
        .filter(|(_, n)| n.dot(&target_n) > 1.0 - 1e-5)
        .map(|(f, _)| f)
        .collect();
    Some(same_plane)
}

fn solve_1d_chord_on_wall(w: &WallCurve2D, dist: f64) -> Result<f64> {
    let f = |s: f64| -> Option<f64> {
        let p = w.pt(s)?;
        Some((p[0] * p[0] + p[1] * p[1]).sqrt() - dist)
    };
    let n_steps = 512usize;
    let span = w.s_far - w.s_corner;
    // Use quadratically clustered sampling near s_corner so very small chamfers on long edges
    // are bracketed cleanly.
    let mut prev_s = w.s_corner;
    let mut prev_v = -dist;
    let mut bracket = None;
    for i in 1..=n_steps {
        let frac = (i as f64) / (n_steps as f64);
        let t = frac * frac;
        let s = w.s_corner + span * t;
        let Some(v) = f(s) else { continue };
        if v >= 0.0 && prev_v <= 0.0 {
            bracket = Some((prev_s, s));
            break;
        }
        prev_s = s;
        prev_v = v;
    }
    let Some((mut lo, mut hi)) = bracket else {
        return Err(Error::RadiusTooBig(
            "chamfer distance exceeds wall curve extent",
        ));
    };
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let vm = f(mid).ok_or(Error::NotDone("wall curve eval failed"))?;
        if vm.abs() < 1e-13 * dist.max(1.0) || (hi - lo).abs() < 1e-14 * span.abs().max(1.0) {
            return Ok(mid);
        }
        if vm > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Ok(0.5 * (lo + hi))
}

fn solve_2d_fillet_contacts(
    w1: &WallCurve2D,
    w2: &WallCurve2D,
    r: f64,
    is_convex: bool,
    clf: &mut SolidClassifier,
    mid_z: f64,
    origin: Pnt,
    ex: Vec3,
    ey: Vec3,
    ez: Vec3,
) -> Result<(f64, f64, [f64; 2])> {
    let sigma = if is_convex { 1.0 } else { -1.0 };
    let sr = sigma * r;

    let from2d = |xy: [f64; 2], z: f64| -> Pnt {
        origin
            .translated(&ex.scaled(xy[0]))
            .translated(&ey.scaled(xy[1]))
            .translated(&ez.scaled(z))
    };

    // Sample both offset curves to get robust initial seeds (handles 0° tangency & splines).
    let n = 80usize;
    let mut s1s = Vec::with_capacity(n);
    let mut c1s = Vec::with_capacity(n);
    let mut s2s = Vec::with_capacity(n);
    let mut c2s = Vec::with_capacity(n);
    for i in 1..n {
        let f = (i as f64) / (n as f64);
        let t = 0.25 * f + 0.75 * f * f;
        let u = w1.s_corner + (w1.s_far - w1.s_corner) * t;
        if let Some(c) = w1.offset_center(u, sr) {
            s1s.push(u);
            c1s.push(c);
        }
        let v = w2.s_corner + (w2.s_far - w2.s_corner) * t;
        if let Some(c) = w2.offset_center(v, sr) {
            s2s.push(v);
            c2s.push(c);
        }
    }

    let mut seeds: Vec<(f64, f64, f64)> = Vec::new();
    for (i, &c1) in c1s.iter().enumerate() {
        for (j, &c2) in c2s.iter().enumerate() {
            let d2 = (c1[0] - c2[0]).powi(2) + (c1[1] - c2[1]).powi(2);
            if d2 < (4.0 * r).powi(2) {
                seeds.push((d2, s1s[i], s2s[j]));
            }
        }
    }
    seeds.sort_by(|a, b| a.0.total_cmp(&b.0));
    seeds.truncate(24);

    // Also add analytic wedge seed if tangents aren't collinear.
    if let (Some((_, d1)), Some((_, d2))) = (w1.d1(w1.s_corner), w2.d1(w2.s_corner)) {
        let l1 = (d1[0] * d1[0] + d1[1] * d1[1]).sqrt();
        let l2 = (d2[0] * d2[0] + d2[1] * d2[1]).sqrt();
        if l1 > 1e-12 && l2 > 1e-12 {
            let u1 = [w1.s_dir * d1[0] / l1, w1.s_dir * d1[1] / l1];
            let u2 = [w2.s_dir * d2[0] / l2, w2.s_dir * d2[1] / l2];
            let cos_th = (u1[0] * u2[0] + u1[1] * u2[1]).clamp(-1.0, 1.0);
            let th = cos_th.acos();
            if th > 1e-4 && th < PI - 1e-4 {
                let back = r / (0.5 * th).tan();
                let u0 = w1.s_corner + w1.s_dir * back / l1;
                let v0 = w2.s_corner + w2.s_dir * back / l2;
                if w1.in_interior(u0) && w2.in_interior(v0) {
                    seeds.insert(0, (0.0, u0, v0));
                }
            }
        }
    }

    let h1 = 1e-7 * (w1.s_far - w1.s_corner).abs().max(1.0);
    let h2 = 1e-7 * (w2.s_far - w2.s_corner).abs().max(1.0);
    let mut best: Option<(f64, f64, f64, [f64; 2])> = None;

    for &(_, u0, v0) in &seeds {
        let mut u = u0;
        let mut v = v0;
        let mut converged = false;
        for _ in 0..40 {
            let (Some(c1), Some(c2)) = (w1.offset_center(u, sr), w2.offset_center(v, sr)) else {
                break;
            };
            let fx = c1[0] - c2[0];
            let fy = c1[1] - c2[1];
            let err = (fx * fx + fy * fy).sqrt();
            if err < 1e-11 * r.max(1.0) {
                converged = true;
                break;
            }
            let (Some(c1p), Some(c1m), Some(c2p), Some(c2m)) = (
                w1.offset_center(u + h1, sr),
                w1.offset_center(u - h1, sr),
                w2.offset_center(v + h2, sr),
                w2.offset_center(v - h2, sr),
            ) else {
                break;
            };
            let j11 = (c1p[0] - c1m[0]) / (2.0 * h1);
            let j21 = (c1p[1] - c1m[1]) / (2.0 * h1);
            let j12 = -(c2p[0] - c2m[0]) / (2.0 * h2);
            let j22 = -(c2p[1] - c2m[1]) / (2.0 * h2);
            let det = j11 * j22 - j12 * j21;
            if det.abs() < 1e-18 {
                break;
            }
            let du = -(j22 * fx - j12 * fy) / det;
            let dv = -(-j21 * fx + j11 * fy) / det;
            let mut alpha = 1.0;
            let mut stepped = false;
            for _ in 0..10 {
                let un = u + alpha * du;
                let vn = v + alpha * dv;
                if let (Some(cn1), Some(cn2)) =
                    (w1.offset_center(un, sr), w2.offset_center(vn, sr))
                {
                    let ne = ((cn1[0] - cn2[0]).powi(2) + (cn1[1] - cn2[1]).powi(2)).sqrt();
                    if ne < err || alpha < 1e-3 {
                        u = un;
                        v = vn;
                        stepped = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !stepped {
                break;
            }
        }
        if !converged || !w1.in_interior(u) || !w2.in_interior(v) {
            continue;
        }
        let (Some(c), Some(p1), Some(p2)) = (w1.offset_center(u, sr), w1.pt(u), w2.pt(v)) else {
            continue;
        };
        let d12 = ((p1[0] - p2[0]).powi(2) + (p1[1] - p2[1]).powi(2)).sqrt();
        if d12 < 1e-7 * r.max(1.0) {
            continue;
        }
        // Check that the arc midpoint is on the expected side (In for convex, Out for concave).
        let v1 = [p1[0] - c[0], p1[1] - c[1]];
        let v2 = [p2[0] - c[0], p2[1] - c[1]];
        let sum = [v1[0] + v2[0], v1[1] + v2[1]];
        let sl = (sum[0] * sum[0] + sum[1] * sum[1]).sqrt();
        if sl < 1e-12 {
            continue;
        }
        let mid_arc = [c[0] + r * sum[0] / sl, c[1] + r * sum[1] / sl];
        let st = classify_pnt(clf, &from2d(mid_arc, mid_z));
        let ok_side = if is_convex {
            st == State::In
        } else {
            st == State::Out
        };
        if !ok_side {
            continue;
        }
        let score = (p1[0] * p1[0] + p1[1] * p1[1]).sqrt() + (p2[0] * p2[0] + p2[1] * p2[1]).sqrt();
        if best.as_ref().is_none_or(|b| score < b.0) {
            best = Some((score, u, v, c));
        }
    }

    best.map(|(_, u, v, c)| (u, v, c))
        .ok_or(Error::NotDone("2D prismatic fillet solver did not converge"))
}

/// Create a trimmed copy of `orig_edge` keeping the sub-segment from `keep_end` to `cut_param`
/// (replacing the corner vertex by `new_v`), preserving the exact underlying 3D curve and
/// attaching its exact original pcurve on `wall_face`.
fn make_trimmed_cap_edge(
    orig_edge: &Edge,
    wall_face: &Face,
    cut_param: f64,
    cut_is_first: bool,
    new_v: &Vertex,
) -> Result<(Edge, Pnt2d)> {
    let (Some(c3), t_a, t_b) = brep_tool::curve_transformed(orig_edge)? else {
        return Err(Error::Construction("missing 3D curve on cap edge"));
    };
    let (v_first_raw, v_last_raw) = top_exp::vertices(orig_edge, false);
    let v_first = if v_first_raw.as_shape().is_null() {
        MakeVertex::new(&c3.value(t_a)?)
    } else {
        v_first_raw
    };
    let v_last = if v_last_raw.as_shape().is_null() {
        MakeVertex::new(&c3.value(t_b)?)
    } else {
        v_last_raw
    };
    let (new_t0, new_t1, new_v0, new_v1) = if cut_is_first {
        (cut_param, t_b, new_v.clone(), v_last)
    } else {
        (t_a, cut_param, v_first, new_v.clone())
    };
    if (new_t1 - new_t0).abs() <= 1e-11 {
        return Err(Error::RadiusTooBig("trimmed cap edge collapsed"));
    }
    let e_new = MakeEdge::curve_vertices_params(&c3, &new_v0, &new_v1, new_t0, new_t1)?
        .edge()?
        .clone();

    let bb = BRepBuilder;
    // Retrieve original pcurve on wall_face so we get the exact UV point at `cut_param`!
    let (pc_w_opt, _, _, _) = brep_tool::curve_on_surface(orig_edge, wall_face);
    let wall_uv_at_cut = if let Some(pc_w) = pc_w_opt {
        let uv = pc_w.d0(cut_param)?;
        bb.update_edge_pcurve_face(&e_new, Some(pc_w), wall_face, TOL)?;
        bb.range_face(&e_new, wall_face, new_t0, new_t1)?;
        uv
    } else {
        return Err(Error::Construction("missing wall pcurve on cap edge"));
    };

    bb.same_parameter(&e_new, true)?;
    bb.same_range(&e_new, true)?;
    Ok((e_new, wall_uv_at_cut))
}

/// Project a 3D point onto a 3D curve within `[t_a, t_b]` by coarse sampling + Newton.
fn project_pnt_on_edge_curve(e: &Edge, p: &Pnt) -> Option<f64> {
    let (Some(c), a, b) = brep_tool::curve_transformed(e).ok()? else {
        return None;
    };
    let n = 128usize;
    let mut best_t = a;
    let mut best_d2 = f64::INFINITY;
    for i in 0..=n {
        let t = a + (b - a) * (i as f64 / n as f64);
        if let Ok(q) = c.d0(t) {
            let d2 = q.square_distance(p);
            if d2 < best_d2 {
                best_d2 = d2;
                best_t = t;
            }
        }
    }
    let mut t = best_t;
    for _ in 0..25 {
        let Ok(d1) = c.d1(t) else { break };
        let r = Vec3::from_points(&d1.p, p);
        let denom = d1.d1.square_magnitude();
        if denom < 1e-18 {
            break;
        }
        let dt = r.dot(&d1.d1) / denom;
        t = (t + dt).clamp(a, b);
        if dt.abs() < 1e-13 * (b - a).abs().max(1.0) {
            break;
        }
    }
    if c.d0(t).ok()?.distance(p) < 1e-4 {
        Some(t)
    } else {
        None
    }
}

/// Build a new planar cap face from one or more coplanar cap faces, dropping any internal seam
/// edges shared between them and replacing `(b1, b2)` with `(b1_new, blend_edge, b2_new)`.
fn rebuild_planar_cap_faces(
    orig_caps: &[Face],
    b1_orig: &Edge,
    b1_new: &Edge,
    b2_orig: &Edge,
    b2_new: &Edge,
    blend_edge: &Edge,
    vol_sign: f64,
) -> Result<Face> {
    let ref_cap = &orig_caps[0];
    let Some(hs) = face_surface_world(ref_cap) else {
        return Err(Error::Construction("missing cap surface"));
    };
    let Some((p_pl, ng, _)) = surface_best_plane(hs.as_ref()) else {
        return Err(Error::Construction("cap is not planar"));
    };
    let ori_ref = if ref_cap.as_shape().orientation() == Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    let n_out = ng.scaled(ori_ref * vol_sign);

    // Collect all oriented boundary edges of `orig_caps`, cancelling internal edges shared by 2
    // faces in `orig_caps` (those appear twice with opposite orientation!).
    let mut edge_counts: Vec<(Edge, usize)> = Vec::new();
    let mut oriented_edges: Vec<Edge> = Vec::new();
    for f in orig_caps {
        let f_rev = f.as_shape().orientation() == Orientation::Reversed;
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let mut e = Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            if brep_tool::degenerated(&e) {
                continue;
            }
            if f_rev {
                e = Edge::from_shape_unchecked(e.as_shape().reversed());
            }
            if let Some((_, cnt)) = edge_counts
                .iter_mut()
                .find(|(k, _)| k.as_shape().is_same(e.as_shape()))
            {
                *cnt += 1;
            } else {
                edge_counts.push((e.clone(), 1));
            }
            oriented_edges.push(e);
        }
    }

    // Keep only edges with count == 1 (true boundary edges!), replacing b1_orig -> b1_new and
    // b2_orig -> b2_new while preserving their exact traversal orientation!
    let orient_like = |orig: &Edge, repl: &Edge| -> Edge {
        if orig.as_shape().orientation() == Orientation::Reversed {
            Edge::from_shape_unchecked(repl.as_shape().reversed())
        } else {
            repl.clone()
        }
    };
    let mut boundary: Vec<Edge> = Vec::new();
    for e in oriented_edges {
        let cnt = edge_counts
            .iter()
            .find(|(k, _)| k.as_shape().is_same(e.as_shape()))
            .map(|(_, c)| *c)
            .unwrap_or(0);
        if cnt != 1 {
            continue;
        }
        if e.as_shape().is_same(b1_orig.as_shape()) {
            boundary.push(orient_like(&e, b1_new));
        } else if e.as_shape().is_same(b2_orig.as_shape()) {
            boundary.push(orient_like(&e, b2_new));
        } else {
            boundary.push(e);
        }
    }
    boundary.push(blend_edge.clone());

    // Chain `boundary` into closed oriented loops by vertex/endpoint matching.
    let edge_end_pnts = |e: &Edge| -> Result<(Pnt, Pnt)> { edge_end_points(e, true) };
    let mut used = vec![false; boundary.len()];
    let mut loops: Vec<Vec<Edge>> = Vec::new();
    for start in 0..boundary.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let mut chain = vec![boundary[start].clone()];
        let (p_first, mut p_cur) = edge_end_pnts(&boundary[start])?;
        loop {
            if p_cur.distance(&p_first) < 1e-5 && !chain.is_empty() {
                break;
            }
            let mut next_found = None;
            for j in 0..boundary.len() {
                if used[j] {
                    continue;
                }
                let (q0, q1) = edge_end_pnts(&boundary[j])?;
                if q0.distance(&p_cur) < 1e-5 {
                    next_found = Some((j, boundary[j].clone(), q1));
                    break;
                } else if q1.distance(&p_cur) < 1e-5 {
                    next_found = Some((
                        j,
                        Edge::from_shape_unchecked(boundary[j].as_shape().reversed()),
                        q0,
                    ));
                    break;
                }
            }
            let Some((j, ej, p_next)) = next_found else {
                return Err(Error::Construction("open boundary loop on rebuilt planar cap"));
            };
            used[j] = true;
            chain.push(ej);
            p_cur = p_next;
        }
        loops.push(chain);
    }

    // Build plane with normal `n_out` (so outer wire is CCW around `n_out`).
    let pl_ax3 = Ax3::from_pnt_dir(p_pl, Dir::from_vec(n_out)?);
    let px = Vec3::from_dir(pl_ax3.x_direction());
    let py = Vec3::from_dir(pl_ax3.y_direction());
    let loop_signed_area = |edges: &[Edge]| -> f64 {
        let mut area = 0.0;
        for e in edges {
            if let Ok((Some(c), a, b)) = brep_tool::curve_transformed(e) {
                let rev = e.as_shape().orientation() == Orientation::Reversed;
                let ns = 16usize;
                let mut prev: Option<(f64, f64)> = None;
                for k in 0..=ns {
                    let frac = k as f64 / ns as f64;
                    let t = if rev { b - (b - a) * frac } else { a + (b - a) * frac };
                    if let Ok(pt) = c.d0(t) {
                        let v = Vec3::from_points(&p_pl, &pt);
                        let cur = (v.dot(&px), v.dot(&py));
                        if let Some(pr) = prev {
                            area += pr.0 * cur.1 - cur.0 * pr.1;
                        }
                        prev = Some(cur);
                    }
                }
            }
        }
        0.5 * area
    };

    // Find outer wire (largest |area|), orient outer CCW (+area) and holes CW (-area).
    let mut scored: Vec<(f64, Vec<Edge>)> = loops
        .into_iter()
        .map(|lp| (loop_signed_area(&lp), lp))
        .collect();
    scored.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));

    let build_wire = |edges: &[Edge], want_pos: bool, area: f64| -> Result<Wire> {
        let mut mw = MakeWire::new();
        if (area >= 0.0) == want_pos {
            for e in edges {
                mw.add_edge(e).map_err(|e| Error::Message(e.to_string()))?;
            }
        } else {
            for e in edges.iter().rev() {
                let er = Edge::from_shape_unchecked(e.as_shape().reversed());
                mw.add_edge(&er).map_err(|e| Error::Message(e.to_string()))?;
            }
        }
        Ok(mw.wire().map_err(|e| Error::Message(e.to_string()))?.clone())
    };

    let outer_w = build_wire(&scored[0].1, true, scored[0].0)?;
    let surf: HSurface = Arc::new(Surface::Plane(Plane::new(pl_ax3)));
    let mut mf = MakeFace::surface_wire(&surf, &outer_w, true)
        .map_err(|e| Error::Message(e.to_string()))?;
    for (area, lp) in &scored[1..] {
        let hw = build_wire(lp, false, *area)?;
        mf.add(&hw).map_err(|e| Error::Message(e.to_string()))?;
    }
    let f_new = mf
        .face_result()
        .map_err(|e| Error::Message(e.to_string()))?
        .clone();
    Ok(f_new)
}

/// Rebuild a wall face replacing vertical edge `e_orig` with `e_vert_new`, bottom edge `b_orig`
/// with `b_new`, and top edge `t_orig` with `t_new`.
#[allow(clippy::too_many_arguments)]
fn rebuild_wall_face(
    orig_wall: &Face,
    e_orig: &Edge,
    e_vert_new: &Edge,
    b_orig: &Edge,
    b_new: &Edge,
    t_orig: &Edge,
    t_new: &Edge,
    uv_bot: Pnt2d,
    uv_top: Pnt2d,
) -> Result<Face> {
    let Some(hs) = face_surface_world(orig_wall) else {
        return Err(Error::Construction("missing wall surface"));
    };
    let bb = BRepBuilder;
    let new_face_fwd = bb.make_face(Some(hs.clone()), TOL);

    // Copy pcurves from orig_wall onto new_face_fwd for all retained edges, and attach exact
    // linear UV iso-pcurve for `e_vert_new`.
    let (outer, holes) = split_face_wires(orig_wall);
    let orient_like = |orig: &Edge, repl: &Edge| -> Edge {
        if orig.as_shape().orientation() == Orientation::Reversed {
            Edge::from_shape_unchecked(repl.as_shape().reversed())
        } else {
            repl.clone()
        }
    };

    // Match e_vert_new's direction (v_bot -> v_top) to (uv_bot -> uv_top).
    attach_line_pcurve(&bb, e_vert_new, &new_face_fwd, uv_bot, uv_top)?;

    // Also ensure b_new and t_new have their pcurves on `new_face_fwd`.
    for (orig_e, new_e) in [(b_orig, b_new), (t_orig, t_new)] {
        let (pc_opt, _, _, _) = brep_tool::curve_on_surface(orig_e, orig_wall);
        if let Some(pc) = pc_opt {
            let (t0, t1) = brep_tool::range(new_e);
            bb.update_edge_pcurve_face(new_e, Some(pc), &new_face_fwd, TOL)?;
            bb.range_face(new_e, &new_face_fwd, t0, t1)?;
            bb.same_parameter(new_e, true)?;
            bb.same_range(new_e, true)?;
        }
    }

    for w in std::iter::once(&outer).chain(holes.iter()) {
        let mut mw = MakeWire::new();
        let mut wx = WireExplorer::new(w).map_err(|e| Error::Message(e.to_string()))?;
        while wx.more() {
            let cur = wx.current().clone();
            let _ = wx.next();
            let next_e = if cur.as_shape().is_same(e_orig.as_shape()) {
                // Match orientation of e_vert_new (p0 -> p1) to cur's traversal direction!
                let (p_cur0, _) = edge_end_points(&cur, true)?;
                let (p_n0, p_n1) = edge_end_points(e_vert_new, false)?;
                if p_cur0.distance(&p_n0) <= p_cur0.distance(&p_n1) {
                    e_vert_new.clone()
                } else {
                    Edge::from_shape_unchecked(e_vert_new.as_shape().reversed())
                }
            } else if cur.as_shape().is_same(b_orig.as_shape()) {
                orient_like(&cur, b_new)
            } else if cur.as_shape().is_same(t_orig.as_shape()) {
                orient_like(&cur, t_new)
            } else {
                // Copy original pcurve onto new_face_fwd.
                let (pc_opt, t0, t1, _) = brep_tool::curve_on_surface(&cur, orig_wall);
                if let Some(pc) = pc_opt {
                    bb.update_edge_pcurve_face(&cur, Some(pc), &new_face_fwd, TOL)?;
                    bb.range_face(&cur, &new_face_fwd, t0, t1)?;
                }
                cur
            };
            mw.add_edge(&next_e)
                .map_err(|e| Error::Message(e.to_string()))?;
        }
        let mut nw = mw.wire().map_err(|e| Error::Message(e.to_string()))?.clone();
        if w.as_shape().orientation() == Orientation::Reversed {
            nw = Wire::from_shape_unchecked(nw.as_shape().reversed());
        }
        bb.add(new_face_fwd.as_shape(), nw.as_shape())?;
    }

    let f_out = if orig_wall.as_shape().orientation() == Orientation::Reversed {
        Face::from_shape_unchecked(new_face_fwd.as_shape().reversed())
    } else {
        new_face_fwd
    };
    Ok(f_out)
}

fn build_prismatic_wall_blend(
    solid: &Shape,
    edge: &Edge,
    op: PrismaticOp,
    ref_face: Option<&Face>,
) -> Result<Shape> {
    let Some((p0, p1, ez, len)) = straight_edge_geom(edge) else {
        return Err(Error::NotImplemented("edge is not straight"));
    };

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(solid, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let eidx = ef.find_index(edge.as_shape());
    if eidx == 0 {
        return Err(Error::NoSuchObject("edge not in solid"));
    }
    let adj = ef.find_from_index(eidx);
    if adj.len() != 2 || adj[0].is_same(&adj[1]) {
        return Err(Error::NotImplemented("edge does not have two distinct faces"));
    }
    let f1 = to_face(&adj[0])?;
    let f2 = to_face(&adj[1])?;

    if !is_extruded_wall_along(&f1, &ez) || !is_extruded_wall_along(&f2, &ez) {
        return Err(Error::NotImplemented("faces are not extruded walls along edge"));
    }

    let b1 = find_cap_edge_on_wall(&f1, &p0, &ez, edge)
        .ok_or(Error::NotImplemented("missing bottom cap edge on wall 1"))?;
    let b2 = find_cap_edge_on_wall(&f2, &p0, &ez, edge)
        .ok_or(Error::NotImplemented("missing bottom cap edge on wall 2"))?;
    let t1 = find_cap_edge_on_wall(&f1, &p1, &ez, edge)
        .ok_or(Error::NotImplemented("missing top cap edge on wall 1"))?;
    let t2 = find_cap_edge_on_wall(&f2, &p1, &ez, edge)
        .ok_or(Error::NotImplemented("missing top cap edge on wall 2"))?;

    let vol_sign = if shape_volume(solid) >= 0.0 { 1.0 } else { -1.0 };
    let f_bots = find_planar_cap_faces(solid, &b1, &b2, &p0, &ez, vol_sign)
        .ok_or(Error::NotImplemented("missing planar bottom cap"))?;
    let f_tops = find_planar_cap_faces(solid, &t1, &t2, &p1, &ez, vol_sign)
        .ok_or(Error::NotImplemented("missing planar top cap"))?;
    if f_bots
        .iter()
        .any(|fb| f_tops.iter().any(|ft| fb.as_shape().is_same(ft.as_shape())))
    {
        return Err(Error::NotImplemented("degenerate cap faces"));
    }

    // Orthonormal frame (p0, ex, ey, ez).
    let ref_v = if ez.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let ex = ez.crossed(&ref_v).normalized()?;
    let ey = ez.crossed(&ex).normalized()?;

    let from2d = |xy: [f64; 2], z: f64| -> Pnt {
        p0.translated(&ex.scaled(xy[0]))
            .translated(&ey.scaled(xy[1]))
            .translated(&ez.scaled(z))
    };

    let mut clf = SolidClassifier::new(solid).map_err(|e| Error::Message(e.to_string()))?;
    let mid_z = 0.5 * len;

    let build_wall_curve = |b_edge: &Edge, clf: &mut SolidClassifier| -> Result<WallCurve2D> {
        let (Some(c3), sa, sb) = brep_tool::curve_transformed(b_edge)? else {
            return Err(Error::Construction("missing 3D curve on bottom wall edge"));
        };
        let pa = c3.value(sa)?;
        let pb = c3.value(sb)?;
        let (s_corner, s_far, s_dir) = if pa.distance(&p0) <= pb.distance(&p0) {
            (sa, sb, 1.0)
        } else {
            (sb, sa, -1.0)
        };
        let mut wc = WallCurve2D {
            curve3d: c3,
            s_a: sa,
            s_b: sb,
            s_corner,
            s_far,
            s_dir,
            n_sign: 1.0,
            origin: p0,
            ex,
            ey,
        };
        // Determine inward normal sign using SolidClassifier at a clean interior sample of b_edge.
        let mut determined = false;
        for &frac in &[0.15, 0.3, 0.05, 0.5] {
            let s_probe = s_corner + (s_far - s_corner) * frac;
            let Some((q, d)) = wc.d1(s_probe) else { continue };
            let l = (d[0] * d[0] + d[1] * d[1]).sqrt();
            if l < 1e-12 {
                continue;
            }
            let n = [-d[1] / l, d[0] / l];
            for &eps in &[1e-3, 1e-2, 1e-4, 5e-2] {
                let p_plus = from2d([q[0] + eps * n[0], q[1] + eps * n[1]], mid_z);
                let p_minus = from2d([q[0] - eps * n[0], q[1] - eps * n[1]], mid_z);
                let sp = classify_pnt(clf, &p_plus);
                let sm = classify_pnt(clf, &p_minus);
                if sp == State::In && sm == State::Out {
                    wc.n_sign = 1.0;
                    determined = true;
                    break;
                } else if sp == State::Out && sm == State::In {
                    wc.n_sign = -1.0;
                    determined = true;
                    break;
                }
            }
            if determined {
                break;
            }
        }
        if !determined {
            return Err(Error::NotDone("could not orient wall normal"));
        }
        Ok(wc)
    };

    let w1 = build_wall_curve(&b1, &mut clf)?;
    let w2 = build_wall_curve(&b2, &mut clf)?;

    // Classify convex vs concave by probing midpoint between small marches along w1 and w2
    // (works even when the two walls meet at 0° tangency!).
    let blend_scale = match op {
        PrismaticOp::Fillet(r) => r,
        PrismaticOp::Chamfer(d1, d2) => d1.min(d2),
    };
    let mut is_convex_opt = None;
    for &fac in &[0.05, 0.15, 0.3, 0.02, 0.5, 0.005] {
        let step = (blend_scale * fac).max(1e-4);
        let s1 = w1.param_at_small_dist(step);
        let s2 = w2.param_at_small_dist(step);
        let (Some(q1), Some(q2)) = (w1.pt(s1), w2.pt(s2)) else {
            continue;
        };
        let m = [0.5 * (q1[0] + q2[0]), 0.5 * (q1[1] + q2[1])];
        let st = classify_pnt(&mut clf, &from2d(m, mid_z));
        if st == State::In {
            is_convex_opt = Some(true);
            break;
        } else if st == State::Out {
            is_convex_opt = Some(false);
            break;
        }
    }
    let Some(is_convex) = is_convex_opt else {
        return Err(Error::NotDone("could not classify prismatic edge concavity"));
    };

    // Resolve chamfer distances against ref_face if specified.
    let resolved_op = match op {
        PrismaticOp::Fillet(r) => PrismaticOp::Fillet(r),
        PrismaticOp::Chamfer(d_ref, d_other) => {
            if let Some(rf) = ref_face {
                if rf.as_shape().is_same(f2.as_shape()) {
                    PrismaticOp::Chamfer(d_other, d_ref)
                } else {
                    PrismaticOp::Chamfer(d_ref, d_other)
                }
            } else {
                PrismaticOp::Chamfer(d_ref, d_other)
            }
        }
    };

    // Solve 2D contact parameters (u1, u2) and blend geometry.
    let (u1, u2, fillet_center_opt) = match resolved_op {
        PrismaticOp::Fillet(r) => {
            let (u1, u2, c) =
                solve_2d_fillet_contacts(&w1, &w2, r, is_convex, &mut clf, mid_z, p0, ex, ey, ez)?;
            (u1, u2, Some(c))
        }
        PrismaticOp::Chamfer(d1, d2) => {
            let u1 = solve_1d_chord_on_wall(&w1, d1)?;
            let u2 = solve_1d_chord_on_wall(&w2, d2)?;
            (u1, u2, None)
        }
    };

    let p1_2d = w1.pt(u1).ok_or(Error::NotDone("pt1"))?;
    let p2_2d = w2.pt(u2).ok_or(Error::NotDone("pt2"))?;
    let p1_bot = from2d(p1_2d, 0.0);
    let p1_top = from2d(p1_2d, len);
    let p2_bot = from2d(p2_2d, 0.0);
    let p2_top = from2d(p2_2d, len);

    let v1_bot = MakeVertex::new(&p1_bot);
    let v1_top = MakeVertex::new(&p1_top);
    let v2_bot = MakeVertex::new(&p2_bot);
    let v2_top = MakeVertex::new(&p2_top);

    let ez_dir = Dir::from_vec(ez)?;
    let e_v1 = MakeEdge::curve_vertices_params(
        &Arc::new(Curve::Line(Line::new(Ax1::new(p1_bot, ez_dir)))),
        &v1_bot,
        &v1_top,
        0.0,
        len,
    )?
    .edge()?
    .clone();
    let e_v2 = MakeEdge::curve_vertices_params(
        &Arc::new(Curve::Line(Line::new(Ax1::new(p2_bot, ez_dir)))),
        &v2_bot,
        &v2_top,
        0.0,
        len,
    )?
    .edge()?
    .clone();

    // Trim bottom & top cap edges of walls 1 & 2.
    let (b1_new, uv1_bot) = make_trimmed_cap_edge(&b1, &f1, u1, w1.s_dir > 0.0, &v1_bot)?;
    let (b2_new, uv2_bot) = make_trimmed_cap_edge(&b2, &f2, u2, w2.s_dir > 0.0, &v2_bot)?;

    let u1_top = project_pnt_on_edge_curve(&t1, &p1_top)
        .ok_or(Error::Construction("failed to project P1 onto top edge 1"))?;
    let u2_top = project_pnt_on_edge_curve(&t2, &p2_top)
        .ok_or(Error::Construction("failed to project P2 onto top edge 2"))?;
    let t1_cut_first = {
        let (pa, pb) = edge_end_points(&t1, false)?;
        pa.distance(&p1) <= pb.distance(&p1)
    };
    let t2_cut_first = {
        let (pa, pb) = edge_end_points(&t2, false)?;
        pa.distance(&p1) <= pb.distance(&p1)
    };
    let (t1_new, uv1_top) = make_trimmed_cap_edge(&t1, &f1, u1_top, t1_cut_first, &v1_top)?;
    let (t2_new, uv2_top) = make_trimmed_cap_edge(&t2, &f2, u2_top, t2_cut_first, &v2_top)?;

    // Build blend cap edges & blend face.
    let (e_blend_bot, e_blend_top, f_blend) = match (resolved_op, fillet_center_opt) {
        (PrismaticOp::Fillet(r), Some(c2d)) => {
            let c_bot = from2d(c2d, 0.0);
            let c_top = from2d(c2d, len);
            let r1_vec = Vec3::from_points(&c_bot, &p1_bot).normalized()?;
            let r2_vec = Vec3::from_points(&c_bot, &p2_bot).normalized()?;
            // Choose cylinder axis direction so arc from P1 -> P2 goes through the minor angle (< pi).
            let cross12 = r1_vec.crossed(&r2_vec);
            let axis_dir = if cross12.dot(&ez) >= 0.0 {
                ez_dir
            } else {
                ez_dir.reversed()
            };
            let ax_v = Vec3::from_dir(&axis_dir);
            let y_axis = ax_v.crossed(&r1_vec).normalized()?;
            let mut sweep = r2_vec.dot(&y_axis).atan2(r2_vec.dot(&r1_vec));
            if sweep <= 0.0 {
                sweep += TAU;
            }
            if sweep <= 1e-9 || sweep >= PI + 1e-6 {
                return Err(Error::Construction("invalid prismatic fillet arc sweep"));
            }

            let ax2_bot = Ax2::new(c_bot, axis_dir, Dir::from_vec(r1_vec)?)?;
            let ax2_top = Ax2::new(c_top, axis_dir, Dir::from_vec(r1_vec)?)?;
            let circ_bot = Arc::new(Curve::Circle(Circle::new(ax2_bot, r)?));
            let circ_top = Arc::new(Curve::Circle(Circle::new(ax2_top, r)?));
            let eb = MakeEdge::curve_vertices_params(&circ_bot, &v1_bot, &v2_bot, 0.0, sweep)?
                .edge()?
                .clone();
            let et = MakeEdge::curve_vertices_params(&circ_top, &v1_top, &v2_top, 0.0, sweep)?
                .edge()?
                .clone();

            let cyl_ax3 = Ax3::new(c_bot, axis_dir, Dir::from_vec(r1_vec)?)?;
            let cyl_surf: HSurface = Arc::new(Surface::Cylinder(CylindricalSurface::new(cyl_ax3, r)?));
            let v_top_param = if ax_v.dot(&ez) >= 0.0 { len } else { -len };
            let bb = BRepBuilder;
            let fb_fwd = bb.make_face(Some(cyl_surf.clone()), TOL);
            attach_line_pcurve(&bb, &eb, &fb_fwd, Pnt2d::new(0.0, 0.0), Pnt2d::new(sweep, 0.0))?;
            attach_line_pcurve(
                &bb,
                &et,
                &fb_fwd,
                Pnt2d::new(0.0, v_top_param),
                Pnt2d::new(sweep, v_top_param),
            )?;
            attach_line_pcurve(
                &bb,
                &e_v1,
                &fb_fwd,
                Pnt2d::new(0.0, 0.0),
                Pnt2d::new(0.0, v_top_param),
            )?;
            attach_line_pcurve(
                &bb,
                &e_v2,
                &fb_fwd,
                Pnt2d::new(sweep, 0.0),
                Pnt2d::new(sweep, v_top_param),
            )?;

            let mut mw = MakeWire::new();
            if v_top_param > 0.0 {
                mw.add_edge(&eb)?;
                mw.add_edge(&e_v2)?;
                mw.add_edge(&Edge::from_shape_unchecked(et.as_shape().reversed()))?;
                mw.add_edge(&Edge::from_shape_unchecked(e_v1.as_shape().reversed()))?;
            } else {
                mw.add_edge(&e_v1)?;
                mw.add_edge(&et)?;
                mw.add_edge(&Edge::from_shape_unchecked(e_v2.as_shape().reversed()))?;
                mw.add_edge(&Edge::from_shape_unchecked(eb.as_shape().reversed()))?;
            }
            let w_blend = mw.wire()?.clone();
            bb.add(fb_fwd.as_shape(), w_blend.as_shape())?;
            // Cylinder geometric normal points radially OUTWARD from axis (r1_vec).
            // For convex fillet, outward solid normal points away from center -> Forward.
            // For concave fillet, outward solid normal points toward center -> Reversed.
            let fb = if is_convex {
                fb_fwd
            } else {
                Face::from_shape_unchecked(fb_fwd.as_shape().reversed())
            };
            (eb, et, fb)
        }
        (PrismaticOp::Chamfer(_, _), None) => {
            let chord = Vec3::from_points(&p1_bot, &p2_bot);
            let w_len = chord.magnitude();
            if w_len <= 1e-9 {
                return Err(Error::Construction("zero-width prismatic chamfer"));
            }
            let ch_dir = Dir::from_vec(chord)?;
            let eb = MakeEdge::curve_vertices_params(
                &Arc::new(Curve::Line(Line::new(Ax1::new(p1_bot, ch_dir)))),
                &v1_bot,
                &v2_bot,
                0.0,
                w_len,
            )?
            .edge()?
            .clone();
            let et = MakeEdge::curve_vertices_params(
                &Arc::new(Curve::Line(Line::new(Ax1::new(p1_top, ch_dir)))),
                &v1_top,
                &v2_top,
                0.0,
                w_len,
            )?
            .edge()?
            .clone();

            // Chamfer outward normal: perpendicular to chord and ez, pointing OUT of solid.
            let ch_u = Vec3::from_dir(&ch_dir);
            let mut n_out = ch_u.crossed(&ez).normalized()?;
            // Midpoint of chord: for convex chamfer, chord is inside solid, and edge `p0` is on the
            // outside side of the chamfer plane; for concave chamfer, edge `p0` is on the inside side!
            let mid_ch = [0.5 * (p1_2d[0] + p2_2d[0]), 0.5 * (p1_2d[1] + p2_2d[1])];
            let to_edge = Vec3::from_points(&from2d(mid_ch, 0.0), &p0);
            let wants_toward_edge = is_convex;
            if (to_edge.dot(&n_out) > 0.0) != wants_toward_edge {
                n_out = n_out.reversed();
            }
            let pl_ax3 = Ax3::new(p1_bot, Dir::from_vec(n_out)?, ch_dir)?;
            let pl_surf: HSurface = Arc::new(Surface::Plane(Plane::new(pl_ax3)));
            let y_pl = Vec3::from_dir(pl_ax3.y_direction());
            let v_top_param = y_pl.dot(&ez) * len;

            let bb = BRepBuilder;
            let fb = bb.make_face(Some(pl_surf.clone()), TOL);
            attach_line_pcurve(&bb, &eb, &fb, Pnt2d::new(0.0, 0.0), Pnt2d::new(w_len, 0.0))?;
            attach_line_pcurve(
                &bb,
                &et,
                &fb,
                Pnt2d::new(0.0, v_top_param),
                Pnt2d::new(w_len, v_top_param),
            )?;
            attach_line_pcurve(
                &bb,
                &e_v1,
                &fb,
                Pnt2d::new(0.0, 0.0),
                Pnt2d::new(0.0, v_top_param),
            )?;
            attach_line_pcurve(
                &bb,
                &e_v2,
                &fb,
                Pnt2d::new(w_len, 0.0),
                Pnt2d::new(w_len, v_top_param),
            )?;
            let mut mw = MakeWire::new();
            if v_top_param > 0.0 {
                mw.add_edge(&eb)?;
                mw.add_edge(&e_v2)?;
                mw.add_edge(&Edge::from_shape_unchecked(et.as_shape().reversed()))?;
                mw.add_edge(&Edge::from_shape_unchecked(e_v1.as_shape().reversed()))?;
            } else {
                mw.add_edge(&e_v1)?;
                mw.add_edge(&et)?;
                mw.add_edge(&Edge::from_shape_unchecked(e_v2.as_shape().reversed()))?;
                mw.add_edge(&Edge::from_shape_unchecked(eb.as_shape().reversed()))?;
            }
            let w_blend = mw.wire()?.clone();
            bb.add(fb.as_shape(), w_blend.as_shape())?;
            (eb, et, fb)
        }
        _ => unreachable!(),
    };

    let f1_new = rebuild_wall_face(
        &f1,
        edge,
        &e_v1,
        &b1,
        &b1_new,
        &t1,
        &t1_new,
        uv1_bot,
        uv1_top,
    )?;
    let f2_new = rebuild_wall_face(
        &f2,
        edge,
        &e_v2,
        &b2,
        &b2_new,
        &t2,
        &t2_new,
        uv2_bot,
        uv2_top,
    )?;
    let f_bot_new =
        rebuild_planar_cap_faces(&f_bots, &b1, &b1_new, &b2, &b2_new, &e_blend_bot, vol_sign)?;
    let f_top_new =
        rebuild_planar_cap_faces(&f_tops, &t1, &t1_new, &t2, &t2_new, &e_blend_top, vol_sign)?;

    // Assemble final face list: all untouched faces + 5 rebuilt/new faces.
    let mut all_faces: Vec<Face> = Vec::new();
    for f in collect_faces(solid) {
        if f.as_shape().is_same(f1.as_shape())
            || f.as_shape().is_same(f2.as_shape())
            || f_bots.iter().any(|fb| f.as_shape().is_same(fb.as_shape()))
            || f_tops.iter().any(|ft| f.as_shape().is_same(ft.as_shape()))
        {
            continue;
        }
        all_faces.push(f);
    }
    all_faces.push(f1_new);
    all_faces.push(f2_new);
    all_faces.push(f_blend);
    all_faces.push(f_bot_new);
    all_faces.push(f_top_new);

    let v_before = shape_volume(solid);
    let result = sew_faces_to_solid(&all_faces)?;
    let v_after = shape_volume(&result);
    if is_convex && v_after >= v_before - 1e-12 {
        return Err(Error::NotDone("convex prismatic blend did not remove material"));
    }
    if !is_convex && v_after <= v_before + 1e-12 {
        return Err(Error::NotDone("concave prismatic blend did not add material"));
    }
    Ok(result)
}

// ============================================================================
// 2. Loose-Tolerance / Flat-BSpline Planar Solid Normalization (STEP solids)
// ============================================================================

/// Reconstructs an exact planar polyhedron solid when the input solid's faces are all planar
/// (including flat BSpline surfaces) and at least one face is a flat BSpline or has loose edges.
fn reconstruct_exact_planar_solid(solid: &Shape) -> Option<Shape> {
    let faces = collect_faces(solid);
    if faces.len() < 4 || faces.len() > 64 {
        return None;
    }

    let mut has_flat_bspline = false;
    let mut max_edge_tol = 0.0f64;
    let mut ex_e = Explorer::find(solid, ShapeEnum::Edge);
    while ex_e.more() {
        let e = Edge::from_shape_unchecked(ex_e.current().clone());
        max_edge_tol = max_edge_tol.max(brep_tool::tolerance_edge(&e));
        ex_e.next();
    }

    let vol_sign = if shape_volume(solid) >= 0.0 { 1.0 } else { -1.0 };
    let mut planes: Vec<(Pnt, Vec3)> = Vec::with_capacity(faces.len());
    for f in &faces {
        let hs = face_surface_world(f)?;
        let (p0, ng, is_bs) = surface_best_plane(hs.as_ref())?;
        if is_bs {
            has_flat_bspline = true;
        }
        let ori = if f.as_shape().orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
        planes.push((p0, ng.scaled(ori * vol_sign)));
    }
    if !has_flat_bspline && max_edge_tol <= 1e-6 {
        return None;
    }

    // Check if the solid is convex (every vertex lies on the negative side of every plane within
    // loose tolerance) — if so, intersect half-spaces of exact planes (exact to 1e-14!).
    let mut verts: Vec<Pnt> = Vec::new();
    let mut vmap = IndexedMapOfShape::new();
    top_exp::map_shapes(solid, ShapeEnum::Vertex, &mut vmap);
    for i in 1..=vmap.extent() {
        if let Ok(v) = to_vertex(vmap.find_key(i)) {
            verts.push(brep_tool::pnt(&v));
        }
    }
    if verts.is_empty() {
        return None;
    }
    let loose_tol = (max_edge_tol * 20.0).max(1e-3);
    for &(po, no) in &planes {
        for vp in &verts {
            let sd = Vec3::from_points(&po, vp).dot(&no);
            if sd > loose_tol {
                return None;
            }
        }
    }

    // Build exact convex polyhedron by intersecting an oversized bounding box with exact half-spaces.
    let mut min_p = [f64::INFINITY; 3];
    let mut max_p = [f64::NEG_INFINITY; 3];
    for vp in &verts {
        min_p[0] = min_p[0].min(vp.x());
        min_p[1] = min_p[1].min(vp.y());
        min_p[2] = min_p[2].min(vp.z());
        max_p[0] = max_p[0].max(vp.x());
        max_p[1] = max_p[1].max(vp.y());
        max_p[2] = max_p[2].max(vp.z());
    }
    let pad = ((max_p[0] - min_p[0])
        .max(max_p[1] - min_p[1])
        .max(max_p[2] - min_p[2]))
    .max(1.0)
        * 0.5;
    let lo = Pnt::new(min_p[0] - pad, min_p[1] - pad, min_p[2] - pad);
    let hi = Pnt::new(max_p[0] + pad, max_p[1] + pad, max_p[2] + pad);
    let mut cur = MakeBox::from_corners(&lo, &hi).solid().ok()?.into_shape();

    for &(po, no) in &planes {
        cur = clip_solid_by_halfspace(cur, &po, &no, pad * 4.0).ok()?;
    }

    // Verify reconstructed solid matches original volume closely.
    let v_orig = shape_volume(solid);
    let v_new = shape_volume(&cur);
    if (v_orig - v_new).abs() > loose_tol * 1e3 * v_orig.abs().max(1.0) {
        return None;
    }
    Some(cur)
}

fn match_edge_by_endpoints(target_solid: &Shape, orig_e: &Edge) -> Option<Edge> {
    let (p0, p1, _, _) = straight_edge_geom(orig_e)?;
    let mut best: Option<(f64, Edge)> = None;
    let mut ex = Explorer::find(target_solid, ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        ex.next();
        if let Some((q0, q1, _, _)) = straight_edge_geom(&e) {
            let d = (p0.distance(&q0) + p1.distance(&q1)).min(p0.distance(&q1) + p1.distance(&q0));
            if best.as_ref().is_none_or(|(bd, _)| d < *bd) {
                best = Some((d, e));
            }
        }
    }
    best.and_then(|(d, e)| if d < 1e-2 { Some(e) } else { None })
}

fn match_face_by_plane(target_solid: &Shape, orig_f: &Face, vol_sign: f64) -> Option<Face> {
    let hs = face_surface_world(orig_f)?;
    let (p0, ng, _) = surface_best_plane(hs.as_ref())?;
    let ori = if orig_f.as_shape().orientation() == Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    let n0 = ng.scaled(ori * vol_sign);
    for f in collect_faces(target_solid) {
        if let Some((pf, nf)) = planar_face_plane(&f, 1.0) {
            if nf.dot(&n0) > 1.0 - 1e-5 && Vec3::from_points(&p0, &pf).dot(&n0).abs() < 1e-3 {
                return Some(f);
            }
        }
    }
    None
}

fn try_loose_planar_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    let flat = Unplaced::new(input).map_err(|e| Error::Message(e.to_string()))?;
    let s = flat.shape();
    let clean = reconstruct_exact_planar_solid(s)
        .ok_or(Error::NotImplemented("solid is not a loose planar polyhedron"))?;
    let mut mapped = Vec::with_capacity(specs.len());
    for sp in specs {
        let e_img = map_unplaced_edge(&flat, &sp.edge)?;
        let e_clean = match_edge_by_endpoints(&clean, &e_img)
            .ok_or(Error::NoSuchObject("failed to map edge to clean planar solid"))?;
        let mut sp2 = sp.clone();
        sp2.edge = e_clean;
        mapped.push(sp2);
    }
    build_fillet(&clean, &mapped)
}

fn try_loose_planar_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    let flat = Unplaced::new(input).map_err(|e| Error::Message(e.to_string()))?;
    let s = flat.shape();
    let vol_sign = if shape_volume(s) >= 0.0 { 1.0 } else { -1.0 };
    let clean = reconstruct_exact_planar_solid(s)
        .ok_or(Error::NotImplemented("solid is not a loose planar polyhedron"))?;
    let mut mapped = Vec::with_capacity(specs.len());
    for sp in specs {
        let e_img = map_unplaced_edge(&flat, &sp.edge)?;
        let e_clean = match_edge_by_endpoints(&clean, &e_img)
            .ok_or(Error::NoSuchObject("failed to map edge to clean planar solid"))?;
        let rf_clean = sp.ref_face.as_ref().and_then(|rf| {
            let rf_img = map_unplaced_face(&flat, rf).ok()?;
            match_face_by_plane(&clean, &rf_img, vol_sign)
        });
        let mut sp2 = sp.clone();
        sp2.edge = e_clean;
        sp2.ref_face = rf_clean;
        mapped.push(sp2);
    }
    build_chamfer(&clean, &mapped)
}

// ============================================================================
// 3. Skew End-Clipped Concave Straight Planar-Planar Chamfer
// ============================================================================

/// Handles a single straight concave planar-planar chamfer edge where at least one endpoint meets
/// a skew (non-perpendicular) planar end wall — extending the chamfer fill prism past both ends
/// and clipping by the exact end-wall planes instead of terminating square to the edge.
fn try_skew_clipped_chamfer(
    input: &Shape,
    spec: &ChamferEdgeSpec,
) -> Option<Result<(Shape, FilletHistory)>> {
    let flat = Unplaced::new(input).ok()?;
    let s = flat.shape();
    let edge = map_unplaced_edge(&flat, &spec.edge).ok()?;
    let (p0, p1, u_e, len) = straight_edge_geom(&edge)?;

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let eidx = ef.find_index(edge.as_shape());
    if eidx == 0 {
        return None;
    }
    let adj = ef.find_from_index(eidx);
    if adj.len() != 2 || adj[0].is_same(&adj[1]) {
        return None;
    }
    let f1 = to_face(&adj[0]).ok()?;
    let f2 = to_face(&adj[1]).ok()?;

    let vol_sign = if shape_volume(s) >= 0.0 { 1.0 } else { -1.0 };
    let (_, n1) = planar_face_plane(&f1, vol_sign)?;
    let (_, n2) = planar_face_plane(&f2, vol_sign)?;
    if n1.crossed(&n2).magnitude() < 1e-4 {
        return None;
    }

    // Check concavity by probing the 4 sectors around the edge midpoint.
    let mut clf = SolidClassifier::new(s).ok()?;
    let pm = p0.translated(&u_e.scaled(0.5 * len));
    let n1p = n1.subtracted(&u_e.scaled(n1.dot(&u_e))).normalized().ok()?;
    let n2p = n2.subtracted(&u_e.scaled(n2.dot(&u_e))).normalized().ok()?;
    // Outward bisector: if pm + eps*(n1p + n2p) is Out and pm + eps*(n1p - n2p) is In, wait:
    // For a concave edge, the solid occupies 3 quadrants and air occupies the 1 quadrant (+n1, +n2)
    // where BOTH n1 and n2 point into the empty corner!
    let bis_out = n1p.added(&n2p).normalized().ok()?;
    let eps = (len * 0.01).clamp(1e-4, 0.02);
    let st_out = classify_pnt(&mut clf, &pm.translated(&bis_out.scaled(eps)));
    let st_in = classify_pnt(&mut clf, &pm.translated(&bis_out.scaled(-eps)));
    // Concave means BOTH +n1 and +n2 point into the empty corner, while -n1 and -n2 point into
    // solid, AND the tangent directions along f1 (w1) and f2 (w2) into the solid boundary have
    // w1·n2 > 0! Let's verify using the 4 quadrants directly.
    let w1_cand = u_e.crossed(&n1p).normalized().ok()?;
    let w1 = if w1_cand.dot(&n2p) > 0.0 {
        w1_cand
    } else {
        w1_cand.reversed()
    };
    let w2_cand = u_e.crossed(&n2p).normalized().ok()?;
    let w2 = if w2_cand.dot(&n1p) > 0.0 {
        w2_cand
    } else {
        w2_cand.reversed()
    };
    // Verify w1 lies on f1's boundary (solid on -n1 side of w1) and w2 on f2's boundary:
    let on_f1_in = classify_pnt(
        &mut clf,
        &pm.translated(&w1.scaled(eps * 2.0))
            .translated(&n1p.scaled(-eps * 0.5)),
    );
    let on_f2_in = classify_pnt(
        &mut clf,
        &pm.translated(&w2.scaled(eps * 2.0))
            .translated(&n2p.scaled(-eps * 0.5)),
    );
    let is_concave = st_out == State::Out
        && st_in == State::In
        && on_f1_in == State::In
        && on_f2_in == State::In;
    if !is_concave {
        return None;
    }

    // Find planar end faces at p0 and p1 (faces incident to v0/v1 other than f1, f2).
    let find_end_plane = |p_end: Pnt, inward_dir: Vec3| -> Option<(Pnt, Vec3, bool)> {
        let mut best: Option<(f64, Pnt, Vec3)> = None;
        for f in collect_faces(s) {
            if f.as_shape().is_same(f1.as_shape()) || f.as_shape().is_same(f2.as_shape()) {
                continue;
            }
            let Some((pf, nf)) = planar_face_plane(&f, vol_sign) else {
                continue;
            };
            // Check p_end lies on this plane and face actually has a vertex at p_end.
            if Vec3::from_points(&pf, &p_end).dot(&nf).abs() > 1e-5 {
                continue;
            }
            let mut has_v = false;
            let mut ex_v = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
            while ex_v.more() {
                if let Ok(v) = to_vertex(ex_v.current()) {
                    if brep_tool::pnt(&v).distance(&p_end) < 1e-5 {
                        has_v = true;
                        break;
                    }
                }
                ex_v.next();
            }
            if !has_v {
                continue;
            }
            // The end wall's outward normal must point AWAY from the edge interior (nf · inward_dir < 0).
            let dot_in = nf.dot(&inward_dir);
            if dot_in >= -0.2 {
                continue;
            }
            // Prefer the most perpendicular end face if multiple exist.
            let score = -dot_in;
            if best.as_ref().is_none_or(|(bs, _, _)| score > *bs) {
                best = Some((score, pf, nf));
            }
        }
        best.map(|(score, pf, nf)| {
            let is_skew = score < 1.0 - 1e-5;
            (pf, nf, is_skew)
        })
    };

    let end0 = find_end_plane(p0, u_e)?;
    let end1 = find_end_plane(p1, u_e.reversed())?;
    // Only trigger pre-dispatch when at least one end wall is genuinely skew!
    if !end0.2 && !end1.2 {
        return None;
    }

    // Resolve distances (d1 along w1 on f1, d2 along w2 on f2).
    let d_ref = spec.d1;
    let d_other = match spec.method {
        ChamfMethod::Sym => d_ref,
        ChamfMethod::TwoDist => spec.d2,
        ChamfMethod::DistAngle => d_ref * spec.angle.tan(),
    };
    if !d_ref.is_finite() || !d_other.is_finite() || d_ref <= 1e-9 || d_other <= 1e-9 {
        return None;
    }
    let (d1, d2) = if let Some(ref rf) = spec.ref_face {
        let rf_img = map_unplaced_face(&flat, rf).ok()?;
        if rf_img.as_shape().is_same(f2.as_shape()) {
            (d_other, d_ref)
        } else {
            (d_ref, d_other)
        }
    } else {
        (d_ref, d_other)
    };

    Some(build_skew_clipped_concave_chamfer(
        s, p0, p1, u_e, len, n1p, n2p, w1, w2, d1, d2, (end0.0, end0.1), (end1.0, end1.1),
    ))
}

#[allow(clippy::too_many_arguments)]
fn build_skew_clipped_concave_chamfer(
    solid: &Shape,
    p0: Pnt,
    _p1: Pnt,
    u_e: Vec3,
    len: f64,
    n1: Vec3,
    n2: Vec3,
    w1: Vec3,
    w2: Vec3,
    d1: f64,
    d2: f64,
    end0: (Pnt, Vec3),
    end1: (Pnt, Vec3),
) -> Result<(Shape, FilletHistory)> {
    let ext = (d1.max(d2) * 4.0).max(1.0);
    let embed = (d1.min(d2) * 0.15).clamp(1e-3, 0.2);

    // 5-vertex cross section in plane perpendicular to u_e at p_start = p0 - ext * u_e:
    // P1 (on f1 at d1), P2 (on f2 at d2), B2 (embedded behind f2), B0 (embedded behind corner),
    // B1 (embedded behind f1).
    let p_start = p0.translated(&u_e.scaled(-ext));
    let q1 = p_start.translated(&w1.scaled(d1));
    let q2 = p_start.translated(&w2.scaled(d2));
    let b2 = q2.translated(&n2.scaled(-embed));
    let b0 = p_start
        .translated(&n1.scaled(-embed))
        .translated(&n2.scaled(-embed));
    let b1 = q1.translated(&n1.scaled(-embed));

    let pts = [q1, q2, b2, b0, b1];
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let a = &pts[i];
        let b = &pts[(i + 1) % pts.len()];
        let e = MakeEdge::from_points(a, b)?.edge()?.clone();
        mw.add_edge(&e)?;
    }
    let w_prof = mw.wire()?.clone();
    let pl_ax3 = Ax3::from_pnt_dir(p_start, Dir::from_vec(u_e)?);
    let pl_surf: HSurface = Arc::new(Surface::Plane(Plane::new(pl_ax3)));
    let f_prof = MakeFace::surface_wire(&pl_surf, &w_prof, true)?
        .face_result()?
        .clone();

    let total_len = len + 2.0 * ext;
    let prism_vec = u_e.scaled(total_len);
    let mut tool = MakePrism::new(f_prof.as_shape(), &prism_vec, true, true)
        .map_err(|e| Error::Message(e.to_string()))?
        .shape
        .clone();
    if shape_volume(&tool) < 0.0 {
        tool = tool.reversed();
    }

    // Clip tool by end0 and end1 half-spaces (removing the +nf_end side outside the end walls!).
    for (p_end, n_end) in [end0, end1] {
        tool = clip_solid_by_halfspace(tool, &p_end, &n_end, total_len + ext)?;
    }

    let v_before = shape_volume(solid);
    let fused = Fuse::new(solid.clone(), tool);
    if !fused.is_done() || fused.has_errors() || fused.shape().is_null() {
        return Err(Error::NotDone("skew concave chamfer fuse failed"));
    }
    let res = unwrap_single_solid(fused.shape().clone())?;
    let v_after = shape_volume(&res);
    if v_after <= v_before + 1e-12 {
        return Err(Error::NotDone("skew concave chamfer did not add material"));
    }
    let an = Analyzer::new(&res, false).map_err(|e| Error::Message(e.to_string()))?;
    if !an.is_valid_shape().map_err(|e| Error::Message(e.to_string()))? {
        return Err(Error::Construction(
            "skew concave chamfer failed BRepCheck validation",
        ));
    }
    Ok((res, FilletHistory::default()))
}

// ============================================================================
// 4. General Convexity-Flipping Edge Fillet & Chamfer
// ============================================================================

/// Clamped cubic B-spline 1D interpolation on uniform integer knots `0..=m-1`.
/// Returns `m + 2` poles matching the knot vector `[0, 1, ..., m-1]` with multiplicities
/// `[4, 1, ..., 1, 4]` and degree 3.
fn interp_clamped_cubic_1d(q: &[f64]) -> Vec<f64> {
    let m = q.len();
    assert!(m >= 2);
    if m == 2 {
        return vec![q[0], (2.0 * q[0] + q[1]) / 3.0, (q[0] + 2.0 * q[1]) / 3.0, q[1]];
    }
    let n = m - 1;
    // Natural end derivatives estimated via 3-point quadratic formulas for O(h^3) endpoint accuracy.
    let d0 = if m >= 3 {
        -1.5 * q[0] + 2.0 * q[1] - 0.5 * q[2]
    } else {
        q[1] - q[0]
    };
    let dn = if m >= 3 {
        0.5 * q[n - 2] - 2.0 * q[n - 1] + 1.5 * q[n]
    } else {
        q[n] - q[n - 1]
    };

    // Standard clamped cubic B-spline interpolation on knots 0..=n:
    // Poles are P_0 .. P_{n+2}:
    //   P_0 = q_0
    //   P_1 = q_0 + d0 / 3
    //   P_{n+1} = q_n - dn / 3
    //   P_{n+2} = q_n
    // Interior equations for P_2 .. P_n (total n-1 unknowns, index k = 1..n-1):
    //   At u = k: B_{k}(k) = 1/6, B_{k+1}(k) = 4/6, B_{k+2}(k) = 1/6 (except near ends!)
    // Specifically for knots [0,0,0,0, 1, 2, ..., n-1, n,n,n,n]:
    //   At u = 1 (if n >= 2): (1/4) P_1 + (7/12) P_2 + (1/6) P_3 = q_1  (for n >= 3)
    //   Actually, exact de Boor evaluation at u = 1..n-1 handles ALL n >= 2 seamlessly!
    let n_poles = n + 3;
    let mut flat_knots = Vec::with_capacity(n_poles + 4);
    for _ in 0..4 {
        flat_knots.push(0.0);
    }
    for k in 1..n {
        flat_knots.push(k as f64);
    }
    for _ in 0..4 {
        flat_knots.push(n as f64);
    }

    let eval_basis = |u: f64| -> Vec<f64> {
        let mut b = vec![0.0; n_poles];
        // Find knot span
        let mut span = 3usize;
        for i in 3..(n_poles) {
            if u >= flat_knots[i] && u < flat_knots[i + 1] {
                span = i;
                break;
            }
        }
        if (u - n as f64).abs() < 1e-14 {
            span = n_poles - 1;
        }
        b[span] = 1.0;
        for deg in 1..=3 {
            let mut next = vec![0.0; n_poles];
            for i in 0..n_poles {
                let d1 = flat_knots[i + deg] - flat_knots[i];
                let d2 = flat_knots[i + deg + 1] - flat_knots[i + 1];
                let t1 = if d1 > 1e-15 {
                    (u - flat_knots[i]) / d1 * b[i]
                } else {
                    0.0
                };
                let t2 = if d2 > 1e-15 && i + 1 < n_poles {
                    (flat_knots[i + deg + 1] - u) / d2 * b[i + 1]
                } else {
                    0.0
                };
                next[i] = t1 + t2;
            }
            b = next;
        }
        b
    };

    let p0 = q[0];
    let p1 = q[0] + d0 / 3.0;
    let pn1 = q[n] - dn / 3.0;
    let pn2 = q[n];

    let n_int = n - 1; // unknowns: P_2 .. P_n
    if n_int == 0 {
        return vec![p0, p1, pn1, pn2];
    }
    // Build tridiagonal system for unknowns x[0..n_int] = P_{2..=n}.
    let mut a = vec![0.0; n_int];
    let mut b = vec![0.0; n_int];
    let mut c = vec![0.0; n_int];
    let mut rhs = vec![0.0; n_int];
    for row in 0..n_int {
        let k = row + 1;
        let basis = eval_basis(k as f64);
        let r = q[k] - basis[0] * p0 - basis[1] * p1 - basis[n + 1] * pn1 - basis[n + 2] * pn2;
        b[row] = basis[row + 2];
        if row > 0 {
            a[row] = basis[row + 1];
        }
        if row + 1 < n_int {
            c[row] = basis[row + 3];
        }
        rhs[row] = r;
    }

    // Thomas algorithm
    for i in 1..n_int {
        let w = a[i] / b[i - 1];
        b[i] -= w * c[i - 1];
        rhs[i] -= w * rhs[i - 1];
    }
    let mut x = vec![0.0; n_int];
    x[n_int - 1] = rhs[n_int - 1] / b[n_int - 1];
    for i in (0..n_int - 1).rev() {
        x[i] = (rhs[i] - c[i] * x[i + 1]) / b[i];
    }

    let mut poles = Vec::with_capacity(n_poles);
    poles.push(p0);
    poles.push(p1);
    poles.extend_from_slice(&x);
    poles.push(pn1);
    poles.push(pn2);
    poles
}

fn interp_bspline_curve3d(pts: &[Pnt]) -> Result<BSplineCurve> {
    let m = pts.len();
    let xs: Vec<f64> = pts.iter().map(|p| p.x()).collect();
    let ys: Vec<f64> = pts.iter().map(|p| p.y()).collect();
    let zs: Vec<f64> = pts.iter().map(|p| p.z()).collect();
    let px = interp_clamped_cubic_1d(&xs);
    let py = interp_clamped_cubic_1d(&ys);
    let pz = interp_clamped_cubic_1d(&zs);
    let poles: Vec<Pnt> = px
        .into_iter()
        .zip(py)
        .zip(pz)
        .map(|((x, y), z)| Pnt::new(x, y, z))
        .collect();
    let n_spans = m - 1;
    let knots: Vec<f64> = (0..=n_spans).map(|i| i as f64).collect();
    let mut mults = vec![1i32; n_spans + 1];
    mults[0] = 4;
    mults[n_spans] = 4;
    Ok(BSplineCurve::new(poles, knots, mults, 3, false)?)
}

fn interp_bspline_curve2d(pts: &[Pnt2d]) -> Result<BSplineCurve2d> {
    let m = pts.len();
    let xs: Vec<f64> = pts.iter().map(|p| p.x()).collect();
    let ys: Vec<f64> = pts.iter().map(|p| p.y()).collect();
    let px = interp_clamped_cubic_1d(&xs);
    let py = interp_clamped_cubic_1d(&ys);
    let poles: Vec<Pnt2d> = px
        .into_iter()
        .zip(py)
        .map(|(x, y)| Pnt2d::new(x, y))
        .collect();
    let n_spans = m - 1;
    let knots: Vec<f64> = (0..=n_spans).map(|i| i as f64).collect();
    let mut mults = vec![1i32; n_spans + 1];
    mults[0] = 4;
    mults[n_spans] = 4;
    Ok(BSplineCurve2d::new(poles, knots, mults, 3, false)?)
}

fn build_ruled_bspline_surface(c1: &BSplineCurve, c2: &BSplineCurve) -> Result<BSplineSurface> {
    let n_u = c1.nb_poles();
    if n_u != c2.nb_poles() {
        return Err(Error::Construction("mismatched pole counts for ruled surface"));
    }
    let mut poles = Vec::with_capacity((n_u * 2) as usize);
    for i in 1..=n_u {
        poles.push(c1.pole(i)?);
        poles.push(c2.pole(i)?);
    }
    let u_knots = c1.knots().to_vec();
    let u_mults = c1.multiplicities().to_vec();
    let u_deg = c1.degree();
    Ok(BSplineSurface::new(
        &poles,
        2,
        &u_knots,
        &[0.0, 1.0],
        &u_mults,
        &[2, 2],
        u_deg,
        1,
        false,
        false,
    )?)
}

fn surface_outward_normal(surf: &Surface, u: f64, v: f64, n_sign: f64) -> Option<Vec3> {
    let d1 = surf.d1(u, v).ok()?;
    let n = d1.d1u.crossed(&d1.d1v).normalized().ok()?;
    Some(n.scaled(n_sign))
}

/// Solve for `(u, v)` on `surf` lying in the normal plane `(S(u,v) - e_pt) · nplan = 0` at exact
/// chord distance `dist` from `e_pt` in direction `w_dir`.
#[allow(clippy::too_many_arguments)]
fn solve_chord_point_on_surface(
    surf: &Surface,
    u_e: f64,
    v_e: f64,
    e_pt: &Pnt,
    nplan: &Vec3,
    w_dir: &Vec3,
    dist: f64,
) -> Result<(Pnt, (f64, f64))> {
    if let Surface::Plane(pl) = surf {
        let p = e_pt.translated(&w_dir.scaled(dist));
        let pos = pl.position();
        let d = Vec3::from_points(pos.location(), &p);
        let u = d.dot(&Vec3::from_dir(pos.x_direction()));
        let v = d.dot(&Vec3::from_dir(pos.y_direction()));
        return Ok((p, (u, v)));
    }
    // Tangent-plane initial guess from `d1` at `(u_e, v_e)`.
    let d1_0 = surf.d1(u_e, v_e)?;
    let g11 = d1_0.d1u.dot(&d1_0.d1u);
    let g12 = d1_0.d1u.dot(&d1_0.d1v);
    let g22 = d1_0.d1v.dot(&d1_0.d1v);
    let det_g = g11 * g22 - g12 * g12;
    let delta = w_dir.scaled(dist);
    let (du0, dv0) = if det_g.abs() > 1e-18 {
        let r1 = delta.dot(&d1_0.d1u);
        let r2 = delta.dot(&d1_0.d1v);
        ((g22 * r1 - g12 * r2) / det_g, (-g12 * r1 + g11 * r2) / det_g)
    } else {
        (0.0, 0.0)
    };
    let mut u = u_e + du0;
    let mut v = v_e + dv0;

    for _ in 0..35 {
        let d1 = surf.d1(u, v)?;
        let diff = Vec3::from_points(e_pt, &d1.p);
        let f1 = diff.dot(nplan);
        let f2 = diff.square_magnitude() - dist * dist;
        let err = f1.abs() + f2.abs() / dist.max(1.0);
        if err < 1e-11 && diff.dot(w_dir) > 0.0 {
            return Ok((d1.p, (u, v)));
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
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..10 {
            let un = u + alpha * du;
            let vn = v + alpha * dv;
            if let Ok(pn) = surf.d0(un, vn) {
                let dn = Vec3::from_points(e_pt, &pn);
                let ne = dn.dot(nplan).abs()
                    + (dn.square_magnitude() - dist * dist).abs() / dist.max(1.0);
                if ne < err || alpha < 1e-3 {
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
    let d1 = surf.d1(u, v)?;
    let diff = Vec3::from_points(e_pt, &d1.p);
    if diff.dot(nplan).abs() < 1e-7
        && (diff.magnitude() - dist).abs() < 1e-7 * dist.max(1.0)
        && diff.dot(w_dir) > 0.0
    {
        Ok((d1.p, (u, v)))
    } else {
        Err(Error::NotDone("chord solver on curved surface did not converge"))
    }
}

/// Solve rolling-ball station between a Plane `(pl_pt, n1_out)` and a general surface `s2`
/// (with outward normal sign `n2_sign`), on side `s_side` (`-1.0` = convex, `+1.0` = concave),
/// at station `(S2(u, v) - e_flush) · t_half = y_target`.
/// Returns `(center, p1_on_plane, p2_on_s2, (u2, v2))`.
#[allow(clippy::too_many_arguments)]
fn solve_rolling_ball_plane_surf(
    pl_pt: &Pnt,
    n1_out: &Vec3,
    s2: &Surface,
    n2_sign: f64,
    s_side: f64,
    r: f64,
    e_flush: &Pnt,
    t_half: &Vec3,
    y_target: f64,
    seed: (f64, f64),
) -> Result<(Pnt, Pnt, Pnt, (f64, f64))> {
    let eval_res = |u: f64, v: f64| -> Option<(f64, f64, Pnt, Pnt)> {
        let d1 = s2.d1(u, v).ok()?;
        let n2 = d1.d1u.crossed(&d1.d1v).normalized().ok()?.scaled(n2_sign);
        let c = d1.p.translated(&n2.scaled(s_side * r));
        let f1 = Vec3::from_points(pl_pt, &c).dot(n1_out) - s_side * r;
        let f2 = Vec3::from_points(e_flush, &d1.p).dot(t_half) - y_target;
        Some((f1, f2, c, d1.p))
    };

    let (mut u, mut v) = seed;
    let h = 1e-7;
    for _ in 0..40 {
        let Some((f1, f2, c, p2)) = eval_res(u, v) else {
            return Err(Error::NotDone("rolling-ball eval failed"));
        };
        let err = f1.abs() + f2.abs();
        if err < 1e-12 * r.max(1.0) {
            let p1 = c.translated(&n1_out.scaled(-s_side * r));
            return Ok((c, p1, p2, (u, v)));
        }
        let (Some((f1up, f2up, _, _)), Some((f1um, f2um, _, _))) =
            (eval_res(u + h, v), eval_res(u - h, v))
        else {
            break;
        };
        let (Some((f1vp, f2vp, _, _)), Some((f1vm, f2vm, _, _))) =
            (eval_res(u, v + h), eval_res(u, v - h))
        else {
            break;
        };
        let j11 = (f1up - f1um) / (2.0 * h);
        let j21 = (f2up - f2um) / (2.0 * h);
        let j12 = (f1vp - f1vm) / (2.0 * h);
        let j22 = (f2vp - f2vm) / (2.0 * h);
        let det = j11 * j22 - j12 * j21;
        if det.abs() < 1e-18 {
            break;
        }
        let du = -(j22 * f1 - j12 * f2) / det;
        let dv = -(-j21 * f1 + j11 * f2) / det;
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..10 {
            let un = u + alpha * du;
            let vn = v + alpha * dv;
            if let Some((nf1, nf2, _, _)) = eval_res(un, vn) {
                if nf1.abs() + nf2.abs() < err || alpha < 1e-3 {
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
    let Some((f1, f2, c, p2)) = eval_res(u, v) else {
        return Err(Error::NotDone("rolling-ball eval failed"));
    };
    if f1.abs() + f2.abs() < 1e-8 * r.max(1.0) {
        let p1 = c.translated(&n1_out.scaled(-s_side * r));
        Ok((c, p1, p2, (u, v)))
    } else {
        Err(Error::NotDone("rolling-ball plane-surf did not converge"))
    }
}

/// Rebuild a face replacing `e_orig` with `e_repls` (1 or 2 edges, in order along `e_orig`'s
/// traversal!), `e_start_orig` with `e_start_new`, and `e_end_orig` with `e_end_new`.
#[allow(clippy::too_many_arguments)]
fn rebuild_support_face_for_flip(
    orig_face: &Face,
    e_orig: &Edge,
    e_repls: &[Edge], // oriented from p0 -> p1 (matching `edge`'s natural direction!)
    e_start_orig: &Edge,
    e_start_new: &Edge,
    e_end_orig: &Edge,
    e_end_new: &Edge,
) -> Result<Face> {
    let Some(hs) = face_surface_world(orig_face) else {
        return Err(Error::Construction("missing support face surface"));
    };
    let bb = BRepBuilder;
    let new_face_fwd = bb.make_face(Some(hs.clone()), TOL);

    let orient_like = |orig: &Edge, repl: &Edge| -> Edge {
        if orig.as_shape().orientation() == Orientation::Reversed {
            Edge::from_shape_unchecked(repl.as_shape().reversed())
        } else {
            repl.clone()
        }
    };

    // Attach accurate pcurves on `new_face_fwd` for all replacement contact edges.
    for er in e_repls {
        attach_accurate_pcurve_on_face(&bb, er, &new_face_fwd, hs.as_ref(), None)?;
    }
    for (oe, ne) in [(e_start_orig, e_start_new), (e_end_orig, e_end_new)] {
        let (pc_opt, _, _, _) = brep_tool::curve_on_surface(oe, orig_face);
        if let Some(pc) = pc_opt {
            let (t0, t1) = brep_tool::range(ne);
            bb.update_edge_pcurve_face(ne, Some(pc), &new_face_fwd, TOL)?;
            bb.range_face(ne, &new_face_fwd, t0, t1)?;
            bb.same_parameter(ne, true)?;
            bb.same_range(ne, true)?;
        } else {
            attach_accurate_pcurve_on_face(&bb, ne, &new_face_fwd, hs.as_ref(), None)?;
        }
    }

    let (p_e0, _) = edge_end_points(e_orig, false)?;
    let (outer, holes) = split_face_wires(orig_face);
    for w in std::iter::once(&outer).chain(holes.iter()) {
        let mut mw = MakeWire::new();
        let mut wx = WireExplorer::new(w).map_err(|e| Error::Message(e.to_string()))?;
        while wx.more() {
            let cur = wx.current().clone();
            let _ = wx.next();
            if cur.as_shape().is_same(e_orig.as_shape()) {
                let (p_cur0, _) = edge_end_points(&cur, true)?;
                let forward_match = p_cur0.distance(&p_e0) < 1e-4;
                if forward_match {
                    for er in e_repls {
                        mw.add_edge(er).map_err(|e| Error::Message(e.to_string()))?;
                    }
                } else {
                    for er in e_repls.iter().rev() {
                        let er_rev = Edge::from_shape_unchecked(er.as_shape().reversed());
                        mw.add_edge(&er_rev)
                            .map_err(|e| Error::Message(e.to_string()))?;
                    }
                }
            } else if cur.as_shape().is_same(e_start_orig.as_shape()) {
                let en = orient_like(&cur, e_start_new);
                mw.add_edge(&en).map_err(|e| Error::Message(e.to_string()))?;
            } else if cur.as_shape().is_same(e_end_orig.as_shape()) {
                let en = orient_like(&cur, e_end_new);
                mw.add_edge(&en).map_err(|e| Error::Message(e.to_string()))?;
            } else {
                let (pc_opt, t0, t1, _) = brep_tool::curve_on_surface(&cur, orig_face);
                if let Some(pc) = pc_opt {
                    bb.update_edge_pcurve_face(&cur, Some(pc), &new_face_fwd, TOL)?;
                    bb.range_face(&cur, &new_face_fwd, t0, t1)?;
                }
                mw.add_edge(&cur)
                    .map_err(|e| Error::Message(e.to_string()))?;
            }
        }
        let mut nw = mw.wire().map_err(|e| Error::Message(e.to_string()))?.clone();
        if w.as_shape().orientation() == Orientation::Reversed {
            nw = Wire::from_shape_unchecked(nw.as_shape().reversed());
        }
        bb.add(new_face_fwd.as_shape(), nw.as_shape())?;
    }

    let f_out = if orig_face.as_shape().orientation() == Orientation::Reversed {
        Face::from_shape_unchecked(new_face_fwd.as_shape().reversed())
    } else {
        new_face_fwd
    };
    Ok(f_out)
}

#[derive(Clone, Copy)]
enum FlipOp {
    Fillet(f64),
    Chamfer(f64, f64),
}

fn try_convexity_flip_fillet(
    input: &Shape,
    spec: &FilletEdgeSpec,
) -> Result<(Shape, FilletHistory)> {
    if !spec.r1.is_finite() || spec.r1 <= 1e-9 {
        return Err(Error::Domain("fillet radius must be positive"));
    }
    let flat = Unplaced::new(input).map_err(|e| Error::Message(e.to_string()))?;
    let s = flat.shape();
    let e_mapped = map_unplaced_edge(&flat, &spec.edge)?;
    let res = build_convexity_flip_blend(s, &e_mapped, FlipOp::Fillet(spec.r1), None)?;
    Ok((res, FilletHistory::default()))
}

fn try_convexity_flip_chamfer(
    input: &Shape,
    spec: &ChamferEdgeSpec,
) -> Result<(Shape, FilletHistory)> {
    let flat = Unplaced::new(input).map_err(|e| Error::Message(e.to_string()))?;
    let s = flat.shape();
    let e_mapped = map_unplaced_edge(&flat, &spec.edge)?;
    let ref_mapped = spec
        .ref_face
        .as_ref()
        .and_then(|rf| map_unplaced_face(&flat, rf).ok());
    let d1 = spec.d1;
    let d2 = match spec.method {
        ChamfMethod::Sym => d1,
        ChamfMethod::TwoDist => spec.d2,
        ChamfMethod::DistAngle => d1 * spec.angle.tan(),
    };
    if !d1.is_finite() || !d2.is_finite() || d1 <= 1e-9 || d2 <= 1e-9 {
        return Err(Error::Domain("chamfer distances must be positive"));
    }
    let res =
        build_convexity_flip_blend(s, &e_mapped, FlipOp::Chamfer(d1, d2), ref_mapped.as_ref())?;
    Ok((res, FilletHistory::default()))
}

fn build_convexity_flip_blend(
    solid: &Shape,
    edge: &Edge,
    op: FlipOp,
    ref_face: Option<&Face>,
) -> Result<Shape> {
    let Some((p0, p1, u_e, _len)) = straight_edge_geom(edge) else {
        return Err(Error::NotImplemented("convexity-flip expects straight edge"));
    };
    let (Some(c_edge), t_a, t_b) = brep_tool::curve_transformed(edge)? else {
        return Err(Error::Construction("missing 3D curve on edge"));
    };

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(solid, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let eidx = ef.find_index(edge.as_shape());
    if eidx == 0 {
        return Err(Error::NoSuchObject("edge not in solid"));
    }
    let adj = ef.find_from_index(eidx);
    if adj.len() != 2 || adj[0].is_same(&adj[1]) {
        return Err(Error::NotImplemented("edge does not have two distinct faces"));
    }
    let mut f1 = to_face(&adj[0])?;
    let mut f2 = to_face(&adj[1])?;
    let mut s1 = face_surface_world(&f1).ok_or(Error::Construction("missing s1"))?;
    let mut s2 = face_surface_world(&f2).ok_or(Error::Construction("missing s2"))?;

    // Order so that if one face is planar, it is `f1`.
    let mut swapped = false;
    if !matches!(s1.as_ref(), Surface::Plane(_)) && matches!(s2.as_ref(), Surface::Plane(_)) {
        std::mem::swap(&mut f1, &mut f2);
        std::mem::swap(&mut s1, &mut s2);
        swapped = true;
    }

    let vol_sign = if shape_volume(solid) >= 0.0 { 1.0 } else { -1.0 };
    let n1_sign = vol_sign
        * if f1.as_shape().orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
    let n2_sign = vol_sign
        * if f2.as_shape().orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };

    // Determine edge traversal direction inside f1 (so w1 = n1_out × T_f1 points INTO f1).
    let mut e_ori_in_f1 = Orientation::Forward;
    let mut ex_e = Explorer::find(f1.as_shape(), ShapeEnum::Edge);
    while ex_e.more() {
        if ex_e.current().is_same(edge.as_shape()) {
            e_ori_in_f1 = ex_e.current().orientation();
            break;
        }
        ex_e.next();
    }
    let f1_rev = f1.as_shape().orientation() == Orientation::Reversed;
    let t_sign_f1 = vol_sign
        * if (e_ori_in_f1 == Orientation::Reversed) ^ f1_rev {
            -1.0
        } else {
            1.0
        };

    // Signed dihedral sine at parameter `t` along `edge`: < 0 convex, > 0 concave.
    let dihedral_sin = |t: f64| -> Option<(f64, Vec3, Vec3, (f64, f64), (f64, f64))> {
        let d1e = c_edge.d1(t).ok()?;
        let t_dir = d1e.d1.normalized().ok()?.scaled(t_sign_f1);
        let uv1 = project_pnt_on_surface(s1.as_ref(), Some(&f1), Some(edge), Some(t), &d1e.p)?;
        let uv2 = project_pnt_on_surface(s2.as_ref(), Some(&f2), Some(edge), Some(t), &d1e.p)?;
        let n1 = surface_outward_normal(s1.as_ref(), uv1.0, uv1.1, n1_sign)?;
        let n2 = surface_outward_normal(s2.as_ref(), uv2.0, uv2.1, n2_sign)?;
        let w1 = n1.crossed(&t_dir).normalized().ok()?;
        Some((w1.dot(&n2), n1, n2, uv1, uv2))
    };

    // Scan for convexity sign flip along `edge`.
    let n_scan = 32usize;
    let mut min_s = f64::INFINITY;
    let mut max_s = f64::NEG_INFINITY;
    let mut prev: Option<(f64, f64)> = None;
    let mut flip_bracket: Option<(f64, f64, f64, f64)> = None;
    for i in 0..=n_scan {
        let t = t_a + (t_b - t_a) * (i as f64 / n_scan as f64);
        let Some((sv, _, _, _, _)) = dihedral_sin(t) else {
            continue;
        };
        min_s = min_s.min(sv);
        max_s = max_s.max(sv);
        if let Some((pt, ps)) = prev {
            if ps * sv < 0.0 && flip_bracket.is_none() {
                flip_bracket = Some((pt, t, ps, sv));
            }
        }
        prev = Some((t, sv));
    }
    if !(min_s < -1e-3 && max_s > 1e-3) {
        return Err(Error::NotImplemented("edge does not flip convexity"));
    }
    let Some((mut lo, mut hi, slo, _)) = flip_bracket else {
        return Err(Error::NotImplemented("no convexity flip bracket found"));
    };
    for _ in 0..70 {
        let mid = 0.5 * (lo + hi);
        let (sm, _, _, _, _) =
            dihedral_sin(mid).ok_or(Error::NotDone("dihedral eval failed during bisection"))?;
        if sm.abs() < 1e-14 || (hi - lo).abs() < 1e-13 * (t_b - t_a).abs().max(1.0) {
            lo = mid;
            hi = mid;
            break;
        }
        if sm * slo > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t_flush = 0.5 * (lo + hi);
    let p_flush = c_edge.d0(t_flush)?;
    let s_start_side = if slo < 0.0 { -1.0 } else { 1.0 }; // -1 = convex, +1 = concave
    let s_end_side = -s_start_side;

    // Locate end cap edges and planar end cap faces at p0 (t_a) and p1 (t_b).
    let e1_start = find_cap_edge_on_wall(&f1, &p0, &u_e, edge)
        .ok_or(Error::NotImplemented("missing start cap edge on f1"))?;
    let e2_start = find_cap_edge_on_wall(&f2, &p0, &u_e, edge)
        .ok_or(Error::NotImplemented("missing start cap edge on f2"))?;
    let e1_end = find_cap_edge_on_wall(&f1, &p1, &u_e, edge)
        .ok_or(Error::NotImplemented("missing end cap edge on f1"))?;
    let e2_end = find_cap_edge_on_wall(&f2, &p1, &u_e, edge)
        .ok_or(Error::NotImplemented("missing end cap edge on f2"))?;

    let f_starts = find_planar_cap_faces(solid, &e1_start, &e2_start, &p0, &u_e, vol_sign)
        .ok_or(Error::NotImplemented("missing planar start cap"))?;
    let f_ends = find_planar_cap_faces(solid, &e1_end, &e2_end, &p1, &u_e, vol_sign)
        .ok_or(Error::NotImplemented("missing planar end cap"))?;

    // Resolve chamfer distances if chamfer.
    let resolved_op = match op {
        FlipOp::Fillet(r) => FlipOp::Fillet(r),
        FlipOp::Chamfer(d_ref, d_other) => {
            if let Some(rf) = ref_face {
                if rf.as_shape().is_same(f2.as_shape()) {
                    FlipOp::Chamfer(d_other, d_ref)
                } else {
                    FlipOp::Chamfer(d_ref, d_other)
                }
            } else if swapped {
                FlipOp::Chamfer(d_other, d_ref)
            } else {
                FlipOp::Chamfer(d_ref, d_other)
            }
        }
    };

    let bb = BRepBuilder;

    match resolved_op {
        FlipOp::Chamfer(d1, d2) => {
            let n_st = 64usize;
            let mut p1s = Vec::with_capacity(n_st + 1);
            let mut p2s = Vec::with_capacity(n_st + 1);
            for i in 0..=n_st {
                let t = t_a + (t_b - t_a) * (i as f64 / n_st as f64);
                let d1e = c_edge.d1(t)?;
                let nplan = d1e.d1.normalized()?;
                let t_f1 = nplan.scaled(t_sign_f1);
                let (_, n1, n2, uv1, uv2) = dihedral_sin(t)
                    .ok_or(Error::NotDone("failed surface projection at chamfer station"))?;
                let w1 = n1.crossed(&t_f1).normalized()?;
                let w2 = t_f1.crossed(&n2).normalized()?;
                let (q1, _) =
                    solve_chord_point_on_surface(s1.as_ref(), uv1.0, uv1.1, &d1e.p, &nplan, &w1, d1)?;
                let (q2, _) =
                    solve_chord_point_on_surface(s2.as_ref(), uv2.0, uv2.1, &d1e.p, &nplan, &w2, d2)?;
                p1s.push(q1);
                p2s.push(q2);
            }
            let c1 = interp_bspline_curve3d(&p1s)?;
            let c2 = interp_bspline_curve3d(&p2s)?;
            let surf_ch = build_ruled_bspline_surface(&c1, &c2)?;
            let (u_ch0, u_ch1, v_ch0, v_ch1) = surf_ch.bounds();

            let v1_s = MakeVertex::new(&p1s[0]);
            let v1_e = MakeVertex::new(&p1s[n_st]);
            let v2_s = MakeVertex::new(&p2s[0]);
            let v2_e = MakeVertex::new(&p2s[n_st]);

            let e_c1 = MakeEdge::curve_vertices_params(
                &Arc::new(Curve::BSpline(c1)),
                &v1_s,
                &v1_e,
                u_ch0,
                u_ch1,
            )?
            .edge()?
            .clone();
            let e_c2 = MakeEdge::curve_vertices_params(
                &Arc::new(Curve::BSpline(c2)),
                &v2_s,
                &v2_e,
                u_ch0,
                u_ch1,
            )?
            .edge()?
            .clone();
            let e_seg_s = MakeEdge::curve_vertices_params(
                &Arc::new(Curve::Line(Line::new(Ax1::new(
                    p1s[0],
                    Dir::from_vec(Vec3::from_points(&p1s[0], &p2s[0]))?,
                )))),
                &v1_s,
                &v2_s,
                0.0,
                p1s[0].distance(&p2s[0]),
            )?
            .edge()?
            .clone();
            let e_seg_e = MakeEdge::curve_vertices_params(
                &Arc::new(Curve::Line(Line::new(Ax1::new(
                    p1s[n_st],
                    Dir::from_vec(Vec3::from_points(&p1s[n_st], &p2s[n_st]))?,
                )))),
                &v1_e,
                &v2_e,
                0.0,
                p1s[n_st].distance(&p2s[n_st]),
            )?
            .edge()?
            .clone();

            let ch_hs: HSurface = Arc::new(Surface::BSpline(surf_ch.clone()));
            let fb_fwd = bb.make_face(Some(ch_hs.clone()), TOL);
            attach_line_pcurve(&bb, &e_c1, &fb_fwd, Pnt2d::new(u_ch0, v_ch0), Pnt2d::new(u_ch1, v_ch0))?;
            attach_line_pcurve(&bb, &e_c2, &fb_fwd, Pnt2d::new(u_ch0, v_ch1), Pnt2d::new(u_ch1, v_ch1))?;
            attach_line_pcurve(&bb, &e_seg_s, &fb_fwd, Pnt2d::new(u_ch0, v_ch0), Pnt2d::new(u_ch0, v_ch1))?;
            attach_line_pcurve(&bb, &e_seg_e, &fb_fwd, Pnt2d::new(u_ch1, v_ch0), Pnt2d::new(u_ch1, v_ch1))?;
            let mut mw = MakeWire::new();
            mw.add_edge(&e_c1)?;
            mw.add_edge(&e_seg_e)?;
            mw.add_edge(&Edge::from_shape_unchecked(e_c2.as_shape().reversed()))?;
            mw.add_edge(&Edge::from_shape_unchecked(e_seg_s.as_shape().reversed()))?;
            bb.add(fb_fwd.as_shape(), mw.wire()?.as_shape())?;

            // Orient blend face outward: compare geometric normal at u = 0, v = 0.5 with n1 + n2 at t_a.
            let d1_ch = surf_ch.d1(u_ch0, 0.5)?;
            let n_ch = d1_ch.d1u.crossed(&d1_ch.d1v).normalized()?;
            let (_, n1_a, n2_a, _, _) = dihedral_sin(t_a).ok_or(Error::NotDone("n at t_a"))?;
            let ref_out = n1_a.added(&n2_a);
            let f_blend = if n_ch.dot(&ref_out) >= 0.0 {
                fb_fwd
            } else {
                Face::from_shape_unchecked(fb_fwd.as_shape().reversed())
            };

            // Trim end cap edges on f1 and f2.
            let trim_end = |e_orig: &Edge, wall_f: &Face, p_corner: &Pnt, p_new: &Pnt, v_new: &Vertex| -> Result<Edge> {
                let u_cut = project_pnt_on_edge_curve(e_orig, p_new)
                    .ok_or(Error::Construction("failed to project chamfer contact on end edge"))?;
                let (pa, pb) = edge_end_points(e_orig, false)?;
                let cut_first = pa.distance(p_corner) <= pb.distance(p_corner);
                let (en, _) = make_trimmed_cap_edge(e_orig, wall_f, u_cut, cut_first, v_new)?;
                Ok(en)
            };
            let e1_s_new = trim_end(&e1_start, &f1, &p0, &p1s[0], &v1_s)?;
            let e2_s_new = trim_end(&e2_start, &f2, &p0, &p2s[0], &v2_s)?;
            let e1_e_new = trim_end(&e1_end, &f1, &p1, &p1s[n_st], &v1_e)?;
            let e2_e_new = trim_end(&e2_end, &f2, &p1, &p2s[n_st], &v2_e)?;

            let f1_new = rebuild_support_face_for_flip(
                &f1,
                edge,
                &[e_c1],
                &e1_start,
                &e1_s_new,
                &e1_end,
                &e1_e_new,
            )?;
            let f2_new = rebuild_support_face_for_flip(
                &f2,
                edge,
                &[e_c2],
                &e2_start,
                &e2_s_new,
                &e2_end,
                &e2_e_new,
            )?;
            let f_start_new = rebuild_planar_cap_faces(
                &f_starts, &e1_start, &e1_s_new, &e2_start, &e2_s_new, &e_seg_s, vol_sign,
            )?;
            let f_end_new = rebuild_planar_cap_faces(
                &f_ends, &e1_end, &e1_e_new, &e2_end, &e2_e_new, &e_seg_e, vol_sign,
            )?;

            let mut all_faces = Vec::new();
            for f in collect_faces(solid) {
                if f.as_shape().is_same(f1.as_shape())
                    || f.as_shape().is_same(f2.as_shape())
                    || f_starts.iter().any(|x| f.as_shape().is_same(x.as_shape()))
                    || f_ends.iter().any(|x| f.as_shape().is_same(x.as_shape()))
                {
                    continue;
                }
                all_faces.push(f);
            }
            all_faces.push(f1_new);
            all_faces.push(f2_new);
            all_faces.push(f_blend);
            all_faces.push(f_start_new);
            all_faces.push(f_end_new);
            sew_faces_to_solid(&all_faces)
        }
        FlipOp::Fillet(r) => {
            // Require `f1` to be a Plane for the fast exact 2×2 rolling-ball reduction.
            let Some((pl1_pt, n1_out)) = planar_face_plane(&f1, vol_sign) else {
                return Err(Error::NotImplemented(
                    "convexity-flip fillet requires at least one planar face",
                ));
            };
            let v_flush = MakeVertex::new(&p_flush);

            let make_degen = |v: &Vertex| -> Result<Edge> {
                let e = bb.make_edge(None, TOL);
                bb.add(e.as_shape(), v.oriented(Orientation::Forward).as_shape())?;
                bb.add(e.as_shape(), v.oriented(Orientation::Reversed).as_shape())?;
                bb.degenerated(&e, true)?;
                bb.range(&e, 0.0, 1.0, false)?;
                Ok(e)
            };

            // Build one half from `p_flush` toward `p_end_h` (with end plane normal pointing OUT
            // of solid at `p_end_h`, i.e., `n_cap_out = t_half`).
            let build_half = |p_end_h: Pnt, s_side: f64| -> Result<(Face, Edge, Edge, Edge, Pnt, Pnt, Vertex, Vertex)> {
                let v_half = Vec3::from_points(&p_flush, &p_end_h);
                let l_half = v_half.magnitude();
                let t_half = v_half.scaled(1.0 / l_half);

                // Seed at mid-half on s2.
                let p_mid_h = p_flush.translated(&t_half.scaled(0.5 * l_half));
                let uv2_mid = project_pnt_on_surface(s2.as_ref(), Some(&f2), None, None, &p_mid_h)
                    .ok_or(Error::NotDone("failed to project mid-half on s2"))?;
                // Also nudge slightly into f2 so seed starts away from flush crease.
                let (_, _, _, _, _) = dihedral_sin(0.5 * (t_a + t_b))
                    .ok_or(Error::NotDone("dihedral mid"))?;
                let (_, _, _, uv2_seed_mid) = solve_rolling_ball_plane_surf(
                    &pl1_pt,
                    &n1_out,
                    s2.as_ref(),
                    n2_sign,
                    s_side,
                    r,
                    &p_flush,
                    &t_half,
                    0.5 * l_half,
                    uv2_mid,
                )?;

                // Determine how far past `l_half` we must march so BOTH P1 and P2 cross the end plane.
                let mut y_max = l_half + 0.15 * r.max(1.0);
                let mut cur_uv = uv2_seed_mid;
                let mut cur_y = 0.5 * l_half;
                let step_probe = (l_half * 0.1).min(0.5);
                while cur_y < l_half + 2.5 * r {
                    let next_y = cur_y + step_probe;
                    let Ok((_, q1, q2, nuv)) = solve_rolling_ball_plane_surf(
                        &pl1_pt,
                        &n1_out,
                        s2.as_ref(),
                        n2_sign,
                        s_side,
                        r,
                        &p_flush,
                        &t_half,
                        next_y,
                        cur_uv,
                    ) else {
                        break;
                    };
                    cur_y = next_y;
                    cur_uv = nuv;
                    let d1_end = Vec3::from_points(&p_end_h, &q1).dot(&t_half);
                    let d2_end = Vec3::from_points(&p_end_h, &q2).dot(&t_half);
                    if d1_end > 0.05 && d2_end > 0.05 {
                        y_max = cur_y;
                        break;
                    }
                }

                // Uniform stations from y = 0 (exact flush pinch) to y = y_max!
                let n_st = 48usize;
                let mut triples: Vec<(Pnt, Pnt, Pnt, f64)> = vec![(p_flush, p_flush, p_flush, 1.0); n_st + 1];
                let mut centers: Vec<Pnt> = vec![p_flush; n_st + 1];

                // March from mid index downward to 1, and upward to n_st.
                let i_mid = ((0.5 * l_half / y_max) * n_st as f64).round().clamp(1.0, (n_st - 1) as f64) as usize;
                let make_triple = |c: Pnt, q1: Pnt, q2: Pnt| -> Result<(Pnt, Pnt, Pnt, f64)> {
                    let d1 = Vec3::from_points(&c, &q1).normalized()?;
                    let d2 = Vec3::from_points(&c, &q2).normalized()?;
                    let cos_th = d1.dot(&d2).clamp(-1.0, 1.0);
                    let half_cos = (0.5 * (1.0 + cos_th)).max(0.0).sqrt();
                    if half_cos < 1e-4 {
                        return Err(Error::Construction("degenerate 180-deg rolling-ball arc"));
                    }
                    let bis = d1.added(&d2).normalized()?;
                    let apex = c.translated(&bis.scaled(r / half_cos));
                    Ok((q1, apex, q2, half_cos))
                };

                // Solve at i_mid first.
                let y_im = y_max * (i_mid as f64 / n_st as f64);
                let (c_im, q1_im, q2_im, uv_im) = solve_rolling_ball_plane_surf(
                    &pl1_pt,
                    &n1_out,
                    s2.as_ref(),
                    n2_sign,
                    s_side,
                    r,
                    &p_flush,
                    &t_half,
                    y_im,
                    uv2_seed_mid,
                )?;
                triples[i_mid] = make_triple(c_im, q1_im, q2_im)?;
                centers[i_mid] = c_im;

                // March down i_mid-1 ..= 1
                let mut uv_dn = uv_im;
                for i in (1..i_mid).rev() {
                    let yi = y_max * (i as f64 / n_st as f64);
                    let (ci, q1i, q2i, uvi) = solve_rolling_ball_plane_surf(
                        &pl1_pt,
                        &n1_out,
                        s2.as_ref(),
                        n2_sign,
                        s_side,
                        r,
                        &p_flush,
                        &t_half,
                        yi,
                        uv_dn,
                    )?;
                    uv_dn = uvi;
                    triples[i] = make_triple(ci, q1i, q2i)?;
                    centers[i] = ci;
                }
                // March up i_mid+1 ..= n_st
                let mut uv_up = uv_im;
                for i in (i_mid + 1)..=n_st {
                    let yi = y_max * (i as f64 / n_st as f64);
                    let (ci, q1i, q2i, uvi) = solve_rolling_ball_plane_surf(
                        &pl1_pt,
                        &n1_out,
                        s2.as_ref(),
                        n2_sign,
                        s_side,
                        r,
                        &p_flush,
                        &t_half,
                        yi,
                        uv_up,
                    )?;
                    uv_up = uvi;
                    triples[i] = make_triple(ci, q1i, q2i)?;
                    centers[i] = ci;
                }

                let surf = build_exact_arc_triples_surface(&triples)?;
                let (u_lo, u_hi, _, _) = surf.bounds();

                // Clip `surf(u, w)` against the end plane `(p_end_h, t_half)`:
                // For each w_j in [0, 1], solve `(surf(u, w_j) - p_end_h) · t_half = 0`.
                let k_clip = 32usize;
                let mut uv_clip = Vec::with_capacity(k_clip + 1);
                let mut pt_clip = Vec::with_capacity(k_clip + 1);
                for j in 0..=k_clip {
                    let w = j as f64 / k_clip as f64;
                    let g = |u: f64| -> Result<f64> {
                        let p = surf.d0(u, w)?;
                        Ok(Vec3::from_points(&p_end_h, &p).dot(&t_half))
                    };
                    let mut a = u_lo;
                    let mut b = u_hi;
                    let ga = g(a)?;
                    let gb = g(b)?;
                    if ga * gb > 0.0 {
                        return Err(Error::NotDone("end plane does not bracket canal arc"));
                    }
                    for _ in 0..70 {
                        let mid = 0.5 * (a + b);
                        let gm = g(mid)?;
                        if gm.abs() < 1e-13 || (b - a) < 1e-13 * (u_hi - u_lo) {
                            a = mid;
                            b = mid;
                            break;
                        }
                        if gm * ga > 0.0 {
                            a = mid;
                        } else {
                            b = mid;
                        }
                    }
                    let u_sol = 0.5 * (a + b);
                    uv_clip.push(Pnt2d::new(u_sol, w));
                    pt_clip.push(surf.d0(u_sol, w)?);
                }

                let u_end_1 = uv_clip[0].x();
                let u_end_2 = uv_clip[k_clip].x();
                let p1_end = pt_clip[0];
                let p2_end = pt_clip[k_clip];
                let v1_end = MakeVertex::new(&p1_end);
                let v2_end = MakeVertex::new(&p2_end);

                let c1_iso = Arc::new(surf.v_iso(0.0)?);
                let c2_iso = Arc::new(surf.v_iso(1.0)?);
                let e_c1 = MakeEdge::curve_vertices_params(&c1_iso, &v_flush, &v1_end, u_lo, u_end_1)?
                    .edge()?
                    .clone();
                let e_c2 = MakeEdge::curve_vertices_params(&c2_iso, &v_flush, &v2_end, u_lo, u_end_2)?
                    .edge()?
                    .clone();

                let c3_clip = interp_bspline_curve3d(&pt_clip)?;
                let pc2_clip = interp_bspline_curve2d(&uv_clip)?;
                let (ct0, ct1) = (c3_clip.first_parameter(), c3_clip.last_parameter());
                let e_clip = MakeEdge::curve_vertices_params(
                    &Arc::new(Curve::BSpline(c3_clip)),
                    &v1_end,
                    &v2_end,
                    ct0,
                    ct1,
                )?
                .edge()?
                .clone();
                let e_deg = make_degen(&v_flush)?;

                let hs_b: HSurface = Arc::new(Surface::BSpline(surf.clone()));
                let fb_fwd = bb.make_face(Some(hs_b.clone()), TOL);
                attach_line_pcurve(&bb, &e_c1, &fb_fwd, Pnt2d::new(u_lo, 0.0), Pnt2d::new(u_end_1, 0.0))?;
                attach_line_pcurve(&bb, &e_c2, &fb_fwd, Pnt2d::new(u_lo, 1.0), Pnt2d::new(u_end_2, 1.0))?;
                attach_line_pcurve(&bb, &e_deg, &fb_fwd, Pnt2d::new(u_lo, 0.0), Pnt2d::new(u_lo, 1.0))?;
                bb.update_edge_pcurve_face(
                    &e_clip,
                    Some(Arc::new(Curve2d::BSpline(pc2_clip))),
                    &fb_fwd,
                    TOL,
                )?;
                bb.range_face(&e_clip, &fb_fwd, ct0, ct1)?;
                bb.same_parameter(&e_clip, true)?;
                bb.same_range(&e_clip, true)?;

                let mut mw = MakeWire::new();
                mw.add_edge(&e_c1)?;
                mw.add_edge(&e_clip)?;
                mw.add_edge(&Edge::from_shape_unchecked(e_c2.as_shape().reversed()))?;
                mw.add_edge(&Edge::from_shape_unchecked(e_deg.as_shape().reversed()))?;
                bb.add(fb_fwd.as_shape(), mw.wire()?.as_shape())?;

                // Outward normal at mid-station (i_mid, w = 0.5) must agree with `s_side * (C - P_mid)`:
                // convex (s_side = -1): outward away from C (+(P_mid - C) = s_side*(C - P_mid));
                // concave (s_side = +1): outward toward C (+(C - P_mid) = s_side*(C - P_mid)).
                let d1_m = surf.d1(i_mid as f64, 0.5)?;
                let n_m = d1_m.d1u.crossed(&d1_m.d1v).normalized()?;
                let want_out = Vec3::from_points(&d1_m.p, &centers[i_mid]).scaled(s_side);
                let f_blend = if n_m.dot(&want_out) >= 0.0 {
                    fb_fwd
                } else {
                    Face::from_shape_unchecked(fb_fwd.as_shape().reversed())
                };

                Ok((f_blend, e_c1, e_c2, e_clip, p1_end, p2_end, v1_end, v2_end))
            };

            let (f_b_start, ec1_s_from_flush, ec2_s_from_flush, e_clip_s, p1_s, p2_s, v1_s, v2_s) =
                build_half(p0, s_start_side)?;
            let (f_b_end, ec1_e_from_flush, ec2_e_from_flush, e_clip_e, p1_e, p2_e, v1_e, v2_e) =
                build_half(p1, s_end_side)?;

            // Orient contact edges along `edge`'s natural direction p0 -> p_flush -> p1.
            let ec1_s = Edge::from_shape_unchecked(ec1_s_from_flush.as_shape().reversed());
            let ec2_s = Edge::from_shape_unchecked(ec2_s_from_flush.as_shape().reversed());

            let trim_end = |e_orig: &Edge, wall_f: &Face, p_corner: &Pnt, p_new: &Pnt, v_new: &Vertex| -> Result<Edge> {
                let u_cut = project_pnt_on_edge_curve(e_orig, p_new)
                    .ok_or(Error::Construction("failed to project fillet contact on end edge"))?;
                let (pa, pb) = edge_end_points(e_orig, false)?;
                let cut_first = pa.distance(p_corner) <= pb.distance(p_corner);
                let (en, _) = make_trimmed_cap_edge(e_orig, wall_f, u_cut, cut_first, v_new)?;
                Ok(en)
            };
            let e1_s_new = trim_end(&e1_start, &f1, &p0, &p1_s, &v1_s)?;
            let e2_s_new = trim_end(&e2_start, &f2, &p0, &p2_s, &v2_s)?;
            let e1_e_new = trim_end(&e1_end, &f1, &p1, &p1_e, &v1_e)?;
            let e2_e_new = trim_end(&e2_end, &f2, &p1, &p2_e, &v2_e)?;

            let f1_new = rebuild_support_face_for_flip(
                &f1,
                edge,
                &[ec1_s, ec1_e_from_flush],
                &e1_start,
                &e1_s_new,
                &e1_end,
                &e1_e_new,
            )?;
            let f2_new = rebuild_support_face_for_flip(
                &f2,
                edge,
                &[ec2_s, ec2_e_from_flush],
                &e2_start,
                &e2_s_new,
                &e2_end,
                &e2_e_new,
            )?;
            let f_start_new = rebuild_planar_cap_faces(
                &f_starts, &e1_start, &e1_s_new, &e2_start, &e2_s_new, &e_clip_s, vol_sign,
            )?;
            let f_end_new = rebuild_planar_cap_faces(
                &f_ends, &e1_end, &e1_e_new, &e2_end, &e2_e_new, &e_clip_e, vol_sign,
            )?;

            let mut all_faces = Vec::new();
            for f in collect_faces(solid) {
                if f.as_shape().is_same(f1.as_shape())
                    || f.as_shape().is_same(f2.as_shape())
                    || f_starts.iter().any(|x| f.as_shape().is_same(x.as_shape()))
                    || f_ends.iter().any(|x| f.as_shape().is_same(x.as_shape()))
                {
                    continue;
                }
                all_faces.push(f);
            }
            all_faces.push(f1_new);
            all_faces.push(f2_new);
            all_faces.push(f_b_start);
            all_faces.push(f_b_end);
            all_faces.push(f_start_new);
            all_faces.push(f_end_new);
            sew_faces_to_solid(&all_faces)
        }
    }
}
