// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Spline & free-form chamfer and fillet builders:
//! 1. Exact 2.5D prismatic wall-vs-wall fillets & chamfers (extruded B-spline / analytic walls
//!    meeting along a straight edge, including 0°-tangent knife edges and concave/convex corners).
//! 2. Loose-tolerance / flat-BSpline planar solid normalization & exact blend (STEP read solids).
//! 3. Skew end-clipped straight planar-planar chamfers (leaning side walls at eave ends).

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_blend::chfids::ChamfMethod;
use occt_bop::{Common, Cut, Fuse};
use occt_brepadaptor::WireExplorer;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeVertex, MakeWire};
use occt_brepbuilder2::modifier::Unplaced;
use occt_check::Analyzer;
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Circle, Curve, CylindricalSurface, GeomCurve, GeomSurface,
    HSurface, Line, Plane, SphericalSurface, Surface, ToroidalSurface,
};
use occt_gp::{Ax1, Ax2, Ax3, Circ, Dir, Pnt, Pnt2d, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_prim::MakeRevol;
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

/// Pre-dispatch for chamfers where specialized exact handling supersedes the generic path:
/// 1. Skew end-clipped concave planar-planar chamfers on leaning walls.
/// 2. Open convex Plane-Sphere circular-arc chamfers bounded by planar end walls.
/// 3. Straight planar-planar chamfers ending at a tangent cylindrical fillet face.
pub(crate) fn try_pre_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Option<Result<(Shape, FilletHistory)>> {
    if specs.is_empty()
        || specs
            .iter()
            .any(|s| s.law.is_some() || matches!(s.method, ChamfMethod::DistAngle))
    {
        return None;
    }
    if specs.iter().any(|s| on_a_spline(input, &s.edge)) {
        if let Ok(res) = crate::chfi3d::rim_loop::chamfer_rim(input, specs) {
            return Some(Ok(res));
        }
    }
    if specs.len() == 1 {
        if let Some(res) = try_skew_clipped_chamfer(input, &specs[0]) {
            return Some(res);
        }
    }
    if let Some(res) = try_closed_cone_sphere_chamfer(input, specs) {
        return Some(res);
    }
    if let Some(res) = try_chamfer_ending_at_fillet_cylinder(input, specs) {
        return Some(res);
    }
    if let Some(res) = try_plane_sphere_open_chamfer(input, specs) {
        return Some(res);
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
    if let Ok(res) = crate::chfi3d::rim_loop::chamfer_rim(input, specs) {
        return Ok(res);
    }
    if specs.len() == 1 {
        if let Ok(res) = try_convexity_flip_chamfer(input, &specs[0]) {
            return Ok(res);
        }
        if let Ok(res) = try_prismatic_wall_chamfer(input, &specs[0]) {
            return Ok(res);
        }
    }
    match try_closed_extruded_rim_chamfer(input, specs) {
        Ok(res) => return Ok(res),
        Err(Error::RadiusTooBig(msg)) => return Err(Error::RadiusTooBig(msg)),
        Err(_) => {}
    }
    if let Ok(res) = try_closed_loop_chamfer_tube(input, specs) {
        return Ok(res);
    }
    if let Ok(res) = try_closed_loop_direct_chamfer(input, specs) {
        return Ok(res);
    }
    if let Ok(res) = try_loose_planar_chamfer(input, specs) {
        return Ok(res);
    }
    Err(Error::NotImplemented("spline chamfer fallback did not apply"))
}

/// Rounds that are a plane problem with an exact answer, where a face beside an edge is a spline: along
/// the rim of a flat face, or along the straight crease of two extruded walls. The generic path rolls a
/// ball and cuts, and there the round and the wall touch along a whole edge, which the cut finds by
/// sampling.
pub(crate) fn try_pre_fillet(input: &Shape, specs: &[FilletEdgeSpec]) -> Option<(Shape, FilletHistory)> {
    if specs.iter().any(|s| s.variable || s.section.is_some()) || !specs.iter().any(|s| on_a_spline(input, &s.edge)) {
        return None;
    }
    if let Ok(res) = crate::chfi3d::rim_loop::fillet_rim(input, specs) {
        return Some(res);
    }
    let [spec] = specs else { return None };
    straight_edge_geom(&spec.edge)?;
    try_prismatic_wall_fillet(input, spec).ok()
}

/// Whether a face at the edge is a spline, or an extruded one.
fn on_a_spline(solid: &Shape, edge: &Edge) -> bool {
    let mut faces = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(solid, ShapeEnum::Edge, ShapeEnum::Face, &mut faces);
    let at = faces.find_index(edge.as_shape());
    at > 0
        && faces.find_from_index(at).iter().any(|f| {
            let surface = to_face(f).ok().and_then(|f| face_surface_world(&f));
            match surface.as_deref() {
                Some(Surface::BSpline(_) | Surface::Bezier(_)) => true,
                Some(Surface::LinearExtrusion(e)) => matches!(e.basis_curve().as_ref(), Curve::BSpline(_) | Curve::Bezier(_)),
                _ => false,
            }
        })
}

/// Which face became which, told by where they lie: a new face with an inner point on an old one is
/// what is left of it, and the others were made for `edges`.
pub(crate) fn history_by_place(input: &Shape, edges: &[&Edge], result: &Shape) -> Result<FilletHistory> {
    let failed = |e: occt_inttools::Error| Error::Message(e.to_string());
    let mut ctx = occt_inttools::Context::new();
    let mut history = FilletHistory::default();
    let old = collect_faces(input);
    let mut lives = vec![false; old.len()];
    for new in collect_faces(result) {
        if let Some(i) = old.iter().position(|o| o.as_shape().is_same(new.as_shape())) {
            lives[i] = true;
            continue;
        }
        let Some((p, _)) = occt_bop::tools::point_in_face(&new, &mut ctx) else {
            return Err(Error::NotDone("a face without an inner point"));
        };
        let mut from = None;
        for (i, o) in old.iter().enumerate() {
            if ctx.is_valid_point_for_face(&p, o, 1e-6).map_err(failed)? {
                from = Some(i);
                break;
            }
        }
        match from {
            Some(i) => {
                lives[i] = true;
                history.record_modified(old[i].as_shape(), new.as_shape().clone());
            }
            None => {
                for e in edges {
                    history.record_generated(e.as_shape(), new.as_shape().clone());
                }
            }
        }
    }
    for (o, lives) in old.iter().zip(lives) {
        if !lives {
            history.record_deleted(o.as_shape());
        }
    }
    Ok(history)
}

/// Fallback for fillets when `build_fillet` fails.
pub(crate) fn try_fallback_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    if specs.is_empty() || specs.iter().any(|s| s.variable || s.section.is_some()) {
        return Err(Error::NotImplemented("spline fillet fallback not applicable"));
    }
    if let Ok(res) = crate::chfi3d::rim_loop::fillet_rim(input, specs) {
        return Ok(res);
    }
    if specs.len() == 1 {
        if let Ok(res) = try_convexity_flip_fillet(input, &specs[0]) {
            return Ok(res);
        }
        if let Ok(res) = try_prismatic_wall_fillet(input, &specs[0]) {
            return Ok(res);
        }
    }
    if let Ok(res) = try_closed_loop_direct_fillet(input, specs) {
        return Ok(res);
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
    let history = history_by_place(input, &[&spec.edge], &res)?;
    Ok((res, history))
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
    let history = history_by_place(input, &[&spec.edge], &res)?;
    Ok((res, history))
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

// ============================================================================
// 5. Exact Open Convex Plane-Sphere Circular-Arc Chamfer (Revolved Cone Tool)
// ============================================================================

/// Handles a single open convex circular-arc chamfer edge where a `Plane` meets a `Sphere`
/// (e.g., rim of a square/polygonal hole cut into a ball), bounded by two planar end walls.
/// The exact chamfer surface is an analytic cone (or cylinder) coaxial with the circle; we revolve
/// the exact 2D meridional section, clip both ends by the exact planar end walls, and `Cut`.
fn try_plane_sphere_open_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Option<Result<(Shape, FilletHistory)>> {
    let flat = Unplaced::new(input).ok()?;
    let s = flat.shape();
    let mut edges: Vec<Edge> = Vec::with_capacity(specs.len());
    for sp in specs {
        let e = map_unplaced_edge(&flat, &sp.edge).ok()?;
        if brep_tool::degenerated(&e) {
            continue;
        }
        if !edges.iter().any(|x| x.as_shape().is_same(e.as_shape())) {
            edges.push(e);
        }
    }
    if edges.is_empty() {
        return None;
    }

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let e0_idx = ef.find_index(edges[0].as_shape());
    if e0_idx == 0 {
        return None;
    }
    let adj0 = ef.find_from_index(e0_idx);
    if adj0.len() != 2 || adj0[0].is_same(&adj0[1]) {
        return None;
    }
    let fa = to_face(&adj0[0]).ok()?;
    let fb = to_face(&adj0[1]).ok()?;
    let sa = face_surface_world(&fa)?;
    let sb = face_surface_world(&fb)?;

    let (f_pl, f_sph, sph) = match (sa.as_ref(), sb.as_ref()) {
        (Surface::Plane(_), Surface::Sphere(sp)) => (fa, fb, sp.clone()),
        (Surface::Sphere(sp), Surface::Plane(_)) => (fb, fa, sp.clone()),
        _ => return None,
    };

    // Collect ALL edges in `s` shared by the exact same `(f_pl, f_sph)` pair that are connected to
    // `edges` (handles edges split at the sphere's seam when `expand_chamfer_chains` stops there!).
    let mut all_pair_edges: Vec<Edge> = Vec::new();
    let mut ex_all = Explorer::find(s, ShapeEnum::Edge);
    while ex_all.more() {
        let e = Edge::from_shape_unchecked(ex_all.current().clone());
        ex_all.next();
        if brep_tool::degenerated(&e) {
            continue;
        }
        if all_pair_edges.iter().any(|x| x.as_shape().is_same(e.as_shape())) {
            continue;
        }
        let idx = ef.find_index(e.as_shape());
        if idx == 0 {
            continue;
        }
        let adj = ef.find_from_index(idx);
        if adj.len() == 2
            && ((adj[0].is_same(f_pl.as_shape()) && adj[1].is_same(f_sph.as_shape()))
                || (adj[1].is_same(f_pl.as_shape()) && adj[0].is_same(f_sph.as_shape())))
        {
            all_pair_edges.push(e);
        }
    }
    // Grow `edges` to the connected component inside `all_pair_edges`!
    let mut changed = true;
    while changed {
        changed = false;
        let cur_ends: Vec<Pnt> = edges
            .iter()
            .filter_map(|e| edge_end_points(e, false).ok())
            .flat_map(|(a, b)| [a, b])
            .collect();
        for cand in &all_pair_edges {
            if edges.iter().any(|x| x.as_shape().is_same(cand.as_shape())) {
                continue;
            }
            if let Ok((ca, cb)) = edge_end_points(cand, false) {
                if cur_ends.iter().any(|p| p.distance(&ca) < 1e-4 || p.distance(&cb) < 1e-4) {
                    edges.push(cand.clone());
                    changed = true;
                }
            }
        }
    }

    // Verify every input spec edge was part of this `(f_pl, f_sph)` component.
    if edges.len() < specs.len() {
        return None;
    }

    // Find the two outer endpoints `pa, pb` of the open edge chain (endpoints of degree 1).
    let mut end_pts: Vec<Pnt> = Vec::new();
    let mut best_pm: Option<(f64, Pnt)> = None;
    for e in &edges {
        let (Some(c3), t_a, t_b) = brep_tool::curve_transformed(e).ok()? else {
            return None;
        };
        let p_a = c3.value(t_a).ok()?;
        let p_b = c3.value(t_b).ok()?;
        let p_m = c3.value(0.5 * (t_a + t_b)).ok()?;
        end_pts.push(p_a);
        end_pts.push(p_b);
        let chord = p_a.distance(&p_b);
        if best_pm.is_none_or(|(d, _)| chord > d) {
            best_pm = Some((chord, p_m));
        }
    }
    let mut outer_ends: Vec<Pnt> = Vec::new();
    for (i, p) in end_pts.iter().enumerate() {
        let deg = end_pts
            .iter()
            .enumerate()
            .filter(|&(j, q)| j != i && p.distance(q) < 1e-4)
            .count();
        if deg == 0 {
            outer_ends.push(*p);
        }
    }
    if outer_ends.len() != 2 || outer_ends[0].distance(&outer_ends[1]) < 1e-4 {
        return None;
    }
    let (pa, pb) = (outer_ends[0], outer_ends[1]);
    let pm = best_pm?.1;

    let vol_sign = if shape_volume(s) >= 0.0 { 1.0 } else { -1.0 };
    let (p_pl, n_pl_out) = planar_face_plane(&f_pl, vol_sign)?;
    let o_s = *sph.position().location();
    let r_sph = sph.radius();

    // Axis along +n_pl_out from sphere center O_s.
    let axis = n_pl_out;
    let h = Vec3::from_points(&o_s, &p_pl).dot(&axis);
    let rho_sq = r_sph * r_sph - h * h;
    if rho_sq <= 1e-8 {
        return None;
    }
    let rho = rho_sq.sqrt();

    // Verify strictly CONVEX hole rim (NOT a concave post standing on a ball!):
    // On a hole cut into a ball, EVERY vertex of `f_pl` lies inside or on the sphere
    // (`dist(v, o_s) <= r_sph + 1e-3`), whereas a post standing on a ball has vertices strictly
    // outside the sphere (`dist(v, o_s) > r_sph + 1e-3`)!
    let mut max_pl_r = 0.0f64;
    let mut min_pl_r = f64::INFINITY;
    let mut ex_pl_v = Explorer::find(f_pl.as_shape(), ShapeEnum::Vertex);
    while ex_pl_v.more() {
        if let Ok(v) = to_vertex(ex_pl_v.current()) {
            let rv = brep_tool::pnt(&v).distance(&o_s);
            max_pl_r = max_pl_r.max(rv);
            min_pl_r = min_pl_r.min(rv);
        }
        ex_pl_v.next();
    }
    if max_pl_r > r_sph + 1e-3 || min_pl_r >= r_sph - 1e-4 {
        return None;
    }
    let rad_mid = Vec3::from_points(&o_s, &pm)
        .subtracted(&axis.scaled(Vec3::from_points(&o_s, &pm).dot(&axis)))
        .normalized()
        .ok()?;
    let mut clf = SolidClassifier::new(s).ok()?;
    let eps = (r_sph * 2e-3).clamp(1e-4, 0.05);
    let pt_air_outside_sph = o_s
        .translated(&axis.scaled(h - eps))
        .translated(&rad_mid.scaled(rho + 2.0 * eps));
    let pt_air_corner = o_s
        .translated(&axis.scaled(h + eps))
        .translated(&rad_mid.scaled(rho + 2.0 * eps));
    if classify_pnt(&mut clf, &pt_air_outside_sph) != State::Out
        || classify_pnt(&mut clf, &pt_air_corner) != State::Out
    {
        return None;
    }

    // Resolve distances (d_pl on planar wall, d_sph on sphere).
    let spec = &specs[0];
    let d_ref = spec.d1;
    let d_other = match spec.method {
        ChamfMethod::Sym => d_ref,
        ChamfMethod::TwoDist => spec.d2,
        ChamfMethod::DistAngle => d_ref * spec.angle.tan(),
    };
    if !d_ref.is_finite() || !d_other.is_finite() || d_ref <= 1e-9 || d_other <= 1e-9 {
        return None;
    }
    let (d_pl, d_sph) = if let Some(ref rf) = spec.ref_face {
        let rf_img = map_unplaced_face(&flat, rf).ok()?;
        if rf_img.as_shape().is_same(f_sph.as_shape()) {
            (d_other, d_ref)
        } else {
            (d_ref, d_other)
        }
    } else {
        (d_ref, d_other)
    };

    if d_pl >= rho - 1e-5 || d_sph >= 2.0 * r_sph - 1e-5 {
        return None;
    }

    // Find planar end walls at `pa` and `pb` (other than f_pl and f_sph).
    let find_end_plane = |p_end: Pnt| -> Option<(Pnt, Vec3)> {
        for f in collect_faces(s) {
            if f.as_shape().is_same(f_pl.as_shape()) || f.as_shape().is_same(f_sph.as_shape()) {
                continue;
            }
            let Some((pf, nf)) = planar_face_plane(&f, vol_sign) else {
                continue;
            };
            if Vec3::from_points(&pf, &p_end).dot(&nf).abs() > 1e-4 {
                continue;
            }
            let mut has_v = false;
            let mut ex_v = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
            while ex_v.more() {
                if let Ok(v) = to_vertex(ex_v.current()) {
                    if brep_tool::pnt(&v).distance(&p_end) < 1e-4 {
                        has_v = true;
                        break;
                    }
                }
                ex_v.next();
            }
            if !has_v {
                continue;
            }
            // Orient clipping normal to point AWAY from edge midpoint `pm` (so `pm` is on kept side).
            let mut n_clip = nf;
            if Vec3::from_points(&pf, &pm).dot(&n_clip) > 0.0 {
                n_clip = n_clip.reversed();
            }
            return Some((pf, n_clip));
        }
        None
    };

    let end_a = find_end_plane(pa)?;
    let end_b = find_end_plane(pb)?;

    // Exact meridional contact points in (z_ax, r) coordinates:
    //   E  = (h, rho)
    //   P1 = (h, rho - d_pl)          on the hole wall plane z_ax = h
    //   P2 = (R cos(th2), R sin(th2)) on the sphere, th2 = atan2(rho, h) + 2 asin(d_sph / (2R))
    let theta_e = rho.atan2(h);
    let alpha = 2.0 * (d_sph / (2.0 * r_sph)).asin();
    let theta_2 = theta_e + alpha;
    if theta_2 >= PI - 1e-4 {
        return None;
    }
    let z1 = h;
    let r1 = rho - d_pl;
    let z2 = r_sph * theta_2.cos();
    let r2 = r_sph * theta_2.sin();

    // Verify convex rim: midpoint of (P1, P2) at `pm`'s meridian must be INSIDE solid!
    let pt_check = o_s
        .translated(&axis.scaled(0.5 * (z1 + z2)))
        .translated(&rad_mid.scaled(0.5 * (r1 + r2)));
    if classify_pnt(&mut clf, &pt_check) != State::In {
        return None;
    }

    Some(build_plane_sphere_cone_chamfer(
        s, &f_sph, &sph, o_s, axis, r_sph, h, rho, (z1, r1), (z2, r2), theta_2, pa, pm, pb, end_a,
        end_b,
    ))
}

/// Re-parameterize a full `Sphere` face (with one or more hole loops) so its seam and poles lie
/// strictly away from `avoid_pts`, then sew it back into a valid solid.
fn reparam_sphere_face_in_solid(
    solid: &Shape,
    f_sph: &Face,
    sph: &SphericalSurface,
    extra_avoid: &[Pnt],
) -> Result<Shape> {
    let bb = BRepBuilder;
    let f_sph_fwd = f_sph.oriented(Orientation::Forward);
    let mut hole_edges: Vec<Edge> = Vec::new();
    let mut ex = Explorer::find(f_sph_fwd.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone()).oriented(Orientation::Forward);
        ex.next();
        if brep_tool::degenerated(&e) || brep_tool::is_closed_on_face(&e, &f_sph_fwd) {
            continue;
        }
        if !hole_edges.iter().any(|x| x.as_shape().is_same(e.as_shape())) {
            hole_edges.push(e);
        }
    }
    if hole_edges.is_empty() {
        return Err(Error::NotImplemented("sphere face has no hole edges"));
    }
    let mut loops: Vec<Vec<Edge>> = Vec::new();
    let mut used = vec![false; hole_edges.len()];
    for start in 0..hole_edges.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let mut lp = vec![hole_edges[start].clone()];
        let (pf, mut pc) = edge_end_points(&hole_edges[start], false)?;
        while pc.distance(&pf) > 1e-4 {
            let mut found = None;
            for j in 0..hole_edges.len() {
                if used[j] {
                    continue;
                }
                let (qa, qb) = edge_end_points(&hole_edges[j], false)?;
                if qa.distance(&pc) < 1e-4 {
                    found = Some((j, hole_edges[j].clone(), qb));
                    break;
                } else if qb.distance(&pc) < 1e-4 {
                    found = Some((
                        j,
                        Edge::from_shape_unchecked(hole_edges[j].as_shape().reversed()),
                        qa,
                    ));
                    break;
                }
            }
            let Some((j, ej, pn)) = found else {
                return Err(Error::NotImplemented("open non-seam loop on sphere"));
            };
            used[j] = true;
            lp.push(ej);
            pc = pn;
        }
        loops.push(lp);
    }

    let o = *sph.position().location();
    let r = sph.radius();
    let mut avoid_pts: Vec<Pnt> = extra_avoid.to_vec();
    for lp in &loops {
        for e in lp {
            if let Ok((Some(c), a, b)) = brep_tool::curve_transformed(e) {
                for k in 0..16 {
                    if let Ok(pt) = c.d0(a + (b - a) * (k as f64 / 16.0)) {
                        avoid_pts.push(pt);
                    }
                }
            }
        }
    }
    let unit_pts: Vec<Vec3> = avoid_pts
        .iter()
        .filter_map(|p| Vec3::from_points(&o, p).normalized().ok())
        .collect();
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for u in &unit_pts {
        sum = sum.added(u);
    }
    // Place the new seam at the exact antipode of the hole centroid (`best_x = -sum.normalized()`),
    // and pick `best_z` orthogonal to `best_x` maximizing clearance from all hole points (guarantees
    // BOTH poles and the entire seam lie strictly outside the hole and chamfer region!).
    let best_x = if sum.magnitude() > 1e-6 {
        sum.normalized()?.reversed()
    } else {
        return Err(Error::NotImplemented("degenerate sphere hole centroid"));
    };
    let ref_a = if best_x.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let b1 = best_x.crossed(&ref_a).normalized()?;
    let b2 = best_x.crossed(&b1).normalized()?;
    let mut best_z = b1;
    let mut best_clear = -1.0f64;
    for k in 0..24 {
        let ang = PI * (k as f64 / 24.0);
        let zc = b1.scaled(ang.cos()).added(&b2.scaled(ang.sin()));
        let yc = zc.crossed(&best_x);
        let mut min_c = f64::INFINITY;
        for u in &unit_pts {
            let ux = u.dot(&best_x);
            let uy = u.dot(&yc);
            let c = if ux >= 0.0 { uy.abs() } else { ux.hypot(uy) };
            if c < min_c {
                min_c = c;
            }
        }
        if min_c > best_clear {
            best_clear = min_c;
            best_z = zc;
        }
    }
    if best_clear < 1e-2 {
        return Err(Error::NotImplemented("cannot place seam/poles away from hole"));
    }
    let x_dir = Dir::from_vec(best_x)?;
    let z_dir = Dir::from_vec(best_z)?;
    let y_dir = Dir::from_vec(best_z.crossed(&best_x))?;
    let hs_sph: HSurface = Arc::new(Surface::Sphere(SphericalSurface::new(
        Ax3::new(o, z_dir, x_dir)?,
        r,
    )?));
    let f_new_fwd = bb.make_face(Some(hs_sph.clone()), TOL);
    let p_south = o.translated(&best_z.scaled(-r));
    let p_north = o.translated(&best_z.scaled(r));
    let v_south = MakeVertex::new(&p_south);
    let v_north = MakeVertex::new(&p_north);
    let mk_deg = |v: &Vertex| -> Result<Edge> {
        let e = bb.make_edge(None, TOL);
        bb.add(e.as_shape(), v.oriented(Orientation::Forward).as_shape())?;
        bb.add(e.as_shape(), v.oriented(Orientation::Reversed).as_shape())?;
        bb.degenerated(&e, true)?;
        bb.range(&e, 0.0, TAU, false)?;
        Ok(e)
    };
    let e_deg_s = mk_deg(&v_south)?;
    let e_deg_n = mk_deg(&v_north)?;
    let seam_circ = Arc::new(Curve::Circle(Circle::from_circ(&Circ::new(
        Ax2::new(o, y_dir.reversed(), x_dir)?,
        r,
    )?)));
    let e_seam = MakeEdge::curve_vertices_params(&seam_circ, &v_south, &v_north, -0.5 * PI, 0.5 * PI)?
        .edge()?
        .clone();
    let w_outer = bb.make_wire();
    bb.add(w_outer.as_shape(), e_deg_s.as_shape())?;
    bb.add(w_outer.as_shape(), e_seam.as_shape())?;
    bb.add(w_outer.as_shape(), &e_deg_n.as_shape().reversed())?;
    bb.add(w_outer.as_shape(), &e_seam.as_shape().reversed())?;
    bb.add(f_new_fwd.as_shape(), w_outer.as_shape())?;

    let mk_lin = |a: Pnt2d, b: Pnt2d, k0: f64, k1: f64| -> Result<Arc<Curve2d>> {
        Ok(Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
            vec![a, b],
            vec![k0, k1],
            vec![2, 2],
            1,
            false,
        )?)))
    };
    bb.update_edge_pcurve_face(
        &e_deg_s,
        Some(mk_lin(Pnt2d::new(0.0, -0.5 * PI), Pnt2d::new(TAU, -0.5 * PI), 0.0, TAU)?),
        &f_new_fwd,
        TOL,
    )?;
    bb.range_face(&e_deg_s, &f_new_fwd, 0.0, TAU)?;
    bb.update_edge_pcurve_face(
        &e_deg_n,
        Some(mk_lin(Pnt2d::new(0.0, 0.5 * PI), Pnt2d::new(TAU, 0.5 * PI), 0.0, TAU)?),
        &f_new_fwd,
        TOL,
    )?;
    bb.range_face(&e_deg_n, &f_new_fwd, 0.0, TAU)?;
    let (sr0, sr1) = brep_tool::range(&e_seam);
    bb.update_edge_pcurves_face(
        &e_seam,
        Some(mk_lin(Pnt2d::new(TAU, -0.5 * PI), Pnt2d::new(TAU, 0.5 * PI), sr0, sr1)?),
        Some(mk_lin(Pnt2d::new(0.0, -0.5 * PI), Pnt2d::new(0.0, 0.5 * PI), sr0, sr1)?),
        &f_new_fwd,
        TOL,
    )?;
    bb.range_face(&e_seam, &f_new_fwd, sr0, sr1)?;
    bb.same_parameter(&e_seam, true)?;
    bb.same_range(&e_seam, true)?;

    for lp in &loops {
        let mut u_hint = Some(PI);
        for e in lp {
            let eu = e.oriented(Orientation::Forward);
            let (uv0, uv1) = attach_unwrapped_pcurve_on_face(&bb, &eu, &f_new_fwd, hs_sph.as_ref(), u_hint, None)?;
            u_hint = Some(if e.as_shape().orientation() == Orientation::Reversed {
                uv0.x()
            } else {
                uv1.x()
            });
        }
        let area = wire_uv_signed_area(lp, &f_new_fwd);
        let mut mw = MakeWire::new();
        if area < 0.0 {
            for e in lp {
                mw.add_edge(e)?;
            }
        } else {
            for e in lp.iter().rev() {
                mw.add_edge(&Edge::from_shape_unchecked(e.as_shape().reversed()))?;
            }
        }
        bb.add(f_new_fwd.as_shape(), mw.wire()?.as_shape())?;
    }
    let f_new = if f_sph.as_shape().orientation() == Orientation::Reversed {
        Face::from_shape_unchecked(f_new_fwd.as_shape().reversed())
    } else {
        f_new_fwd
    };
    let mut faces: Vec<Face> = collect_faces(solid)
        .into_iter()
        .filter(|f| !f.as_shape().is_same(f_sph.as_shape()))
        .map(|f| {
            if f.as_shape().orientation() == Orientation::Internal
                || f.as_shape().orientation() == Orientation::External
            {
                f.oriented(Orientation::Forward)
            } else {
                f
            }
        })
        .collect();
    faces.push(f_new);
    sew_faces_to_solid(&faces)
}

#[allow(clippy::too_many_arguments)]
fn build_plane_sphere_cone_chamfer(
    solid: &Shape,
    f_sph: &Face,
    sph: &SphericalSurface,
    o_s: Pnt,
    axis: Vec3,
    r_sph: f64,
    h: f64,
    rho: f64,
    p1_zr: (f64, f64),
    p2_zr: (f64, f64),
    theta_2: f64,
    pa: Pnt,
    pm: Pnt,
    pb: Pnt,
    end_a: (Pnt, Vec3),
    end_b: (Pnt, Vec3),
) -> Result<(Shape, FilletHistory)> {
    // Build orthonormal radial frame (ex, ey) perpendicular to `axis`.
    let rad_of = |p: &Pnt| -> Result<Vec3> {
        let v = Vec3::from_points(&o_s, p);
        let perp = v.subtracted(&axis.scaled(v.dot(&axis)));
        Ok(perp.normalized()?)
    };
    let ex = rad_of(&pm)?;
    let ey = axis.crossed(&ex).normalized()?;
    let angle_of = |p: &Pnt| -> Result<f64> {
        let r = rad_of(p)?;
        Ok(r.dot(&ey).atan2(r.dot(&ex)))
    };

    let mut ang_a = angle_of(&pa)?;
    let mut ang_b = angle_of(&pb)?;
    if ang_a > ang_b {
        std::mem::swap(&mut ang_a, &mut ang_b);
    }
    // Pad sweep past both ends so the revolved tool completely covers the end-wall clipping planes.
    let span = ang_b - ang_a;
    let pad = (0.35f64).min(0.45 * (TAU - span).max(0.05));
    let phi_start = ang_a - pad;
    let sweep = (span + 2.0 * pad).min(TAU - 0.05);

    let r_dir = ex.scaled(phi_start.cos()).added(&ey.scaled(phi_start.sin()));
    let n_merid = axis.crossed(&r_dir).normalized()?;
    let pt_zr = |z: f64, r: f64| -> Pnt { o_s.translated(&axis.scaled(z)).translated(&r_dir.scaled(r)) };

    // Meridional 5-gon strictly outside sphere & inside empty hole on its backing edges:
    // P1 -> P2 -> B2 -> B0 -> B1 -> P1.
    let ext = (r_sph * 0.2).max(1.0);
    let q1 = pt_zr(p1_zr.0, p1_zr.1);
    let q2 = pt_zr(p2_zr.0, p2_zr.1);
    let b2 = pt_zr((r_sph + ext) * theta_2.cos(), (r_sph + ext) * theta_2.sin());
    let b0 = pt_zr(h + ext, rho + ext);
    let b1 = pt_zr(h + ext, p1_zr.1);

    let pts = [q1, q2, b2, b0, b1];
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let e = MakeEdge::from_points(&pts[i], &pts[(i + 1) % pts.len()])?
            .edge()?
            .clone();
        mw.add_edge(&e)?;
    }
    let w_merid = mw.wire()?.clone();
    let pl_ax3 = Ax3::from_pnt_dir(o_s, Dir::from_vec(n_merid)?);
    let pl_surf: HSurface = Arc::new(Surface::Plane(Plane::new(pl_ax3)));
    let f_merid = MakeFace::surface_wire(&pl_surf, &w_merid, true)?
        .face_result()?
        .clone();

    let ax1 = Ax1::new(o_s, Dir::from_vec(axis)?);
    let mut tool = MakeRevol::new(f_merid.as_shape(), &ax1, sweep, true)
        .map_err(|e| Error::Message(e.to_string()))?
        .shape
        .clone();
    if shape_volume(&tool) < 0.0 {
        tool = tool.reversed();
    }

    // Clip tool by both exact end-wall half-spaces.
    let clip_span = (r_sph + ext) * 2.5;
    tool = clip_solid_by_halfspace(tool, &end_a.0, &end_a.1, clip_span)
        .map_err(|e| Error::Message(format!("plane_sphere clip_a: {e}")))?;
    tool = clip_solid_by_halfspace(tool, &end_b.0, &end_b.1, clip_span)
        .map_err(|e| Error::Message(format!("plane_sphere clip_b: {e}")))?;

    let v_before = shape_volume(solid);
    let try_cut = |base: &Shape| -> Result<Shape> {
        let cut = Cut::new(base.clone(), tool.clone());
        if !cut.is_done() || cut.has_errors() || cut.shape().is_null() {
            return Err(Error::NotDone("plane-sphere cone chamfer cut failed"));
        }
        unwrap_single_solid(cut.shape().clone())
    };
    let res = match try_cut(solid) {
        Ok(r) => r,
        Err(_) => {
            // If the chamfer cone crosses the sphere's pole/seam, re-parameterize the sphere
            // face away from the hole & chamfer region and retry the exact analytic Cut!
            let extra = [pa, pm, pb, q1, q2];
            let rot_solid = reparam_sphere_face_in_solid(solid, f_sph, sph, &extra)?;
            try_cut(&rot_solid)
                .map_err(|e| Error::Message(format!("plane_sphere rot cut: {e}")))?
        }
    };
    let v_after = shape_volume(&res);
    if v_after >= v_before - 1e-12 {
        return Err(Error::NotDone(
            "plane-sphere cone chamfer did not remove material",
        ));
    }
    let an = Analyzer::new(&res, false).map_err(|e| Error::Message(e.to_string()))?;
    if !an.is_valid_shape().map_err(|e| Error::Message(e.to_string()))? {
        return Err(Error::Construction(
            "plane-sphere cone chamfer failed BRepCheck validation",
        ));
    }
    Ok((res, FilletHistory::default()))
}

// ============================================================================
// 6. Straight Planar-Planar Chamfer Ending at a Tangent Fillet Cylinder
// ============================================================================

/// Handles a straight planar-planar chamfer edge (convex pocket rim or concave boss foot) where
/// one endpoint meets a tangent cylindrical fillet face `f_cyl` (axis perpendicular to the edge,
/// radius `r1 >= max(d1, d2)`): the chamfer prism extends past the corner up to `f_cyl`'s axis
/// plane and is trimmed cleanly against `f_cyl`'s cylinder!
fn try_chamfer_ending_at_fillet_cylinder(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Option<Result<(Shape, FilletHistory)>> {
    let flat = Unplaced::new(input).ok()?;
    let s = flat.shape();
    let vol_sign = if shape_volume(s) >= 0.0 { 1.0 } else { -1.0 };

    // Map all spec edges and verify they are all straight and collinear!
    let mut segs: Vec<(Edge, Pnt, Pnt, Vec3)> = Vec::with_capacity(specs.len());
    for sp in specs {
        let e = map_unplaced_edge(&flat, &sp.edge).ok()?;
        let (ea, eb, eu, _) = straight_edge_geom(&e)?;
        if segs.iter().any(|(x, ..)| x.as_shape().is_same(e.as_shape())) {
            continue;
        }
        segs.push((e, ea, eb, eu));
    }
    if segs.is_empty() {
        return None;
    }
    let u_e = segs[0].3;
    let p_ref = segs[0].1;
    // Verify collinearity and compute merged endpoints [p0, p1] along u_e.
    let mut t_min = f64::INFINITY;
    let mut t_max = f64::NEG_INFINITY;
    for (_, ea, eb, eu) in &segs {
        if eu.dot(&u_e).abs() < 1.0 - 1e-5 {
            return None;
        }
        if Vec3::from_points(&p_ref, ea).crossed(&u_e).magnitude() > 1e-4 {
            return None;
        }
        if Vec3::from_points(&p_ref, eb).crossed(&u_e).magnitude() > 1e-4 {
            return None;
        }
        let ta = Vec3::from_points(&p_ref, ea).dot(&u_e);
        let tb = Vec3::from_points(&p_ref, eb).dot(&u_e);
        t_min = t_min.min(ta).min(tb);
        t_max = t_max.max(ta).max(tb);
    }
    let len = t_max - t_min;
    if len <= 1e-5 {
        return None;
    }
    let p0 = p_ref.translated(&u_e.scaled(t_min));
    let p1 = p_ref.translated(&u_e.scaled(t_max));
    let edge = segs[0].0.clone();
    let spec = &specs[0];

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

    let (pl1_o, n1) = planar_face_plane(&f1, vol_sign)?;
    let (pl2_o, n2) = planar_face_plane(&f2, vol_sign)?;
    if n1.crossed(&n2).magnitude() < 1e-4 {
        return None;
    }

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
    let d_max = d1.max(d2);

    // Search for a cylindrical fillet face meeting `p0` or `p1` tangentially, with axis
    // perpendicular to `u_e`, radius >= d_max, tangent to one of (f1, f2), whose cylinder axis
    // lies in the plane through `p_end` perpendicular to `u_out` (`past == 0`) AND whose cylindrical
    // face lies BACK along the edge (`(p_face_mid - p_end) · u_out < 0`), i.e., a sharp pocket-rim
    // or boss-foot corner where an earlier fillet runs alongside the chamfer edge!
    let find_cyl_at = |p_end: Pnt, u_out: Vec3| -> Option<(Pnt, Vec3, f64, f64)> {
        for f in collect_faces(s) {
            if f.as_shape().is_same(f1.as_shape()) || f.as_shape().is_same(f2.as_shape()) {
                continue;
            }
            let Some(hs) = face_surface_world(&f) else {
                continue;
            };
            let Surface::Cylinder(cyl) = hs.as_ref() else {
                continue;
            };
            let c_ax = Vec3::from_dir(cyl.position().direction());
            if c_ax.dot(&u_out).abs() > 1e-4 {
                continue;
            }
            let r_c = cyl.radius();
            if r_c < d_max - 1e-5 {
                continue;
            }
            let c_loc = *cyl.position().location();
            // Check cylinder is tangent to f1 or f2 (axis distance to plane == r_c).
            let dist1 = Vec3::from_points(&pl1_o, &c_loc).dot(&n1).abs();
            let dist2 = Vec3::from_points(&pl2_o, &c_loc).dot(&n2).abs();
            if (dist1 - r_c).abs() > 1e-3 && (dist2 - r_c).abs() > 1e-3 {
                continue;
            }
            let past = Vec3::from_points(&p_end, &c_loc).dot(&u_out);
            let mut has_v_end = false;
            let mut has_v_tan = false;
            let p_tan = p_end.translated(&u_out.scaled(r_c));
            let mut back_extent = 0.0f64;
            let mut fwd_extent = 0.0f64;
            let mut ex_v = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
            while ex_v.more() {
                if let Ok(v) = to_vertex(ex_v.current()) {
                    let pv = brep_tool::pnt(&v);
                    if pv.distance(&p_end) < 1e-3 {
                        has_v_end = true;
                    }
                    if pv.distance(&p_tan) < 1e-3 {
                        has_v_tan = true;
                    }
                    let proj = Vec3::from_points(&p_end, &pv).dot(&u_out);
                    back_extent = back_extent.min(proj);
                    fwd_extent = fwd_extent.max(proj);
                }
                ex_v.next();
            }
            // Case A (pocket rim): edge already extends to cylinder axis plane (`past == 0`) and
            // cylinder runs BACK along the edge (`back_extent <= -0.5*r_c`, `fwd_extent <= 1e-3`).
            if past.abs() <= 1e-3 * r_c.max(1.0)
                && has_v_end
                && back_extent < -0.5 * r_c
                && fwd_extent <= 1e-3
            {
                return Some((c_loc, c_ax, r_c, 0.0));
            }
            // Case B (boss foot): edge stops at the corner (`past == +r_c`) and cylinder extends
            // forward past the corner to its tangency vertex `p_tan = p_end + r_c * u_out`.
            if (past - r_c).abs() <= 1e-3 * r_c.max(1.0)
                && has_v_tan
                && fwd_extent > 0.5 * r_c
                && back_extent >= -1e-3
            {
                return Some((c_loc, c_ax, r_c, r_c));
            }
        }
        None
    };

    let cyl0 = find_cyl_at(p0, u_e.reversed());
    let cyl1 = find_cyl_at(p1, u_e);
    let (p_far, _p_cyl, u_to_cyl, cyl_loc, cyl_ax, r_cyl, past_dist) = match (cyl0, cyl1) {
        (Some((cl, ca, rc, pd)), None) => (p1, p0, u_e.reversed(), cl, ca, rc, pd),
        (None, Some((cl, ca, rc, pd))) => (p0, p1, u_e, cl, ca, rc, pd),
        _ => return None,
    };

    // Classify convex vs concave and find tangent directions w1 (into f1), w2 (into f2).
    let mut clf = SolidClassifier::new(s).ok()?;
    let pm = p_far.translated(&u_to_cyl.scaled(0.5 * len));
    let n1p = n1.subtracted(&u_to_cyl.scaled(n1.dot(&u_to_cyl))).normalized().ok()?;
    let n2p = n2.subtracted(&u_to_cyl.scaled(n2.dot(&u_to_cyl))).normalized().ok()?;
    let eps = (len * 0.01).clamp(1e-4, 0.02);

    // Find w1 along f1 (perpendicular to u_to_cyl and n1p, pointing into f1's interior).
    let w1_cand = u_to_cyl.crossed(&n1p).normalized().ok()?;
    let w1 = if classify_pnt(
        &mut clf,
        &pm.translated(&w1_cand.scaled(2.0 * eps)).translated(&n1p.scaled(-0.5 * eps)),
    ) == State::In
    {
        w1_cand
    } else {
        w1_cand.reversed()
    };
    let w2_cand = u_to_cyl.crossed(&n2p).normalized().ok()?;
    let w2 = if classify_pnt(
        &mut clf,
        &pm.translated(&w2_cand.scaled(2.0 * eps)).translated(&n2p.scaled(-0.5 * eps)),
    ) == State::In
    {
        w2_cand
    } else {
        w2_cand.reversed()
    };

    let mid_ch = pm
        .translated(&w1.scaled(0.5 * d1))
        .translated(&w2.scaled(0.5 * d2));
    let is_convex = match classify_pnt(&mut clf, &mid_ch) {
        State::In => true,
        State::Out => false,
        _ => return None,
    };

    // Find planar far-end wall at `p_far` (optional; if perpendicular, prism starts right at `p_far`).
    let mut far_plane: Option<(Pnt, Vec3)> = None;
    for f in collect_faces(s) {
        if f.as_shape().is_same(f1.as_shape()) || f.as_shape().is_same(f2.as_shape()) {
            continue;
        }
        let Some((pf, nf)) = planar_face_plane(&f, vol_sign) else {
            continue;
        };
        if Vec3::from_points(&pf, &p_far).dot(&nf).abs() > 1e-4 {
            continue;
        }
        let mut n_clip = nf;
        if Vec3::from_points(&pf, &pm).dot(&n_clip) > 0.0 {
            n_clip = n_clip.reversed();
        }
        let dot = n_clip.dot(&u_to_cyl);
        // Only clip when the far wall is non-perpendicular (skew); when perpendicular (`dot ≈ -1`),
        // starting the prism directly at `p_far` (`ext_far = 0`) is already exact!
        if dot < -0.5 && dot > -0.9999 {
            far_plane = Some((pf, n_clip));
            break;
        }
    }

    Some(build_chamfer_trimmed_by_cylinder(
        s, p_far, u_to_cyl, len, n1p, n2p, w1, w2, d1, d2, is_convex, cyl_loc, cyl_ax, r_cyl,
        past_dist, far_plane,
    ))
}

#[allow(clippy::too_many_arguments)]
fn build_chamfer_trimmed_by_cylinder(
    solid: &Shape,
    p_far: Pnt,
    u_to_cyl: Vec3,
    len: f64,
    n1: Vec3,
    n2: Vec3,
    w1: Vec3,
    w2: Vec3,
    d1: f64,
    d2: f64,
    is_convex: bool,
    cyl_loc: Pnt,
    cyl_ax: Vec3,
    r_cyl: f64,
    past_dist: f64,
    far_plane: Option<(Pnt, Vec3)>,
) -> Result<(Shape, FilletHistory)> {
    let ext_far = if far_plane.is_some() {
        (d1.max(d2) * 2.0).max(0.5)
    } else {
        0.0
    };
    let p_start = p_far.translated(&u_to_cyl.scaled(-ext_far));
    // Prism stops EXACTLY at the cylinder center plane (past_dist beyond p_cyl)!
    let total_len = ext_far + len + past_dist;

    let q1 = p_start.translated(&w1.scaled(d1));
    let q2 = p_start.translated(&w2.scaled(d2));
    let mut pts: Vec<Pnt> = if is_convex {
        // Convex cutter extends strictly OUTSIDE f1 and f2!
        let out = d1.max(d2) * 0.5;
        let b2 = q2.translated(&n2.scaled(out));
        let b0 = p_start.translated(&n1.scaled(out)).translated(&n2.scaled(out));
        let b1 = q1.translated(&n1.scaled(out));
        vec![q1, q2, b2, b0, b1]
    } else {
        // Concave fill: exact triangular wedge `[p_start, q1, q2]` sitting flush on f1 & f2 so
        // `Cut(tool, cyl_solid)` has zero below-plane overhang under the tangent fillet cylinder!
        vec![p_start, q1, q2]
    };
    // Ensure polygon normal aligns with `+u_to_cyl` so `MakePrism` creates a Forward solid!
    {
        let e01 = Vec3::from_points(&pts[0], &pts[1]);
        let e02 = Vec3::from_points(&pts[0], &pts[2]);
        if e01.crossed(&e02).dot(&u_to_cyl) < 0.0 {
            pts.reverse();
        }
    }

    let make_prism_seg = |seg_origin: Pnt, seg_len: f64| -> Result<Shape> {
        let shift = Vec3::from_points(&p_start, &seg_origin);
        let seg_pts: Vec<Pnt> = pts.iter().map(|p| p.translated(&shift)).collect();
        let mut mw = MakeWire::new();
        for i in 0..seg_pts.len() {
            let e = MakeEdge::from_points(&seg_pts[i], &seg_pts[(i + 1) % seg_pts.len()])?
                .edge()?
                .clone();
            mw.add_edge(&e)?;
        }
        let w_prof = mw.wire()?.clone();
        let pl_ax3 = Ax3::from_pnt_dir(seg_origin, Dir::from_vec(u_to_cyl)?);
        let pl_surf: HSurface = Arc::new(Surface::Plane(Plane::new(pl_ax3)));
        let f_prof = MakeFace::surface_wire(&pl_surf, &w_prof, true)?
            .face_result()?
            .clone();
        let mut pr = MakePrism::new(f_prof.as_shape(), &u_to_cyl.scaled(seg_len), true, true)
            .map_err(|e| Error::Message(e.to_string()))?
            .shape
            .clone();
        if shape_volume(&pr) < 0.0 {
            pr = pr.reversed();
        }
        Ok(pr)
    };

    // Build exact fillet cylinder rod for trimming the chamfer near the fillet corner.
    // Orient cylinder seam away from both `n1` and `n2` so it never lies on the tangent contact!
    let p_cyl = p_far.translated(&u_to_cyl.scaled(len));
    let proj_t = Vec3::from_points(&cyl_loc, &p_cyl).dot(&cyl_ax);
    let c_mid = cyl_loc.translated(&cyl_ax.scaled(proj_t));
    let h_half = (d1.max(d2) * 4.0 + r_cyl * 2.0).max(5.0);
    let c_bot = c_mid.translated(&cyl_ax.scaled(-h_half));
    let cyl_ax2 = {
        let diag = n1.added(&n2);
        let perp = diag.subtracted(&cyl_ax.scaled(diag.dot(&cyl_ax)));
        if let Ok(xd) = perp.normalized() {
            Ax2::new(c_bot, Dir::from_vec(cyl_ax)?, Dir::from_vec(xd)?)?
        } else {
            Ax2::from_pnt_dir(c_bot, Dir::from_vec(cyl_ax)?)
        }
    };
    let cyl_solid = MakeOneAxis::cylinder_axes(cyl_ax2, r_cyl, 2.0 * h_half)
        .solid()
        .map_err(|e| Error::Message(e.to_string()))?
        .into_shape();

    let v_before = shape_volume(solid);
    let res = if is_convex {
        let mut tool = make_prism_seg(p_start, total_len)?;
        if let Some((pf, nf)) = far_plane {
            tool = clip_solid_by_halfspace(tool, &pf, &nf, total_len + r_cyl + 5.0)?;
        }
        let cut_tool = Cut::new(tool, cyl_solid);
        if !cut_tool.is_done() || cut_tool.has_errors() || cut_tool.shape().is_null() {
            return Err(Error::NotDone("failed to trim chamfer tool by fillet cylinder"));
        }
        let tool = unwrap_single_solid(cut_tool.shape().clone())?;
        let bop = Cut::new(solid.clone(), tool);
        if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
            return Err(Error::NotDone("convex chamfer-beside-fillet cut failed"));
        }
        unwrap_single_solid(bop.shape().clone())?
    } else {
        let mut tool = make_prism_seg(p_start, total_len)?;
        if let Some((pf, nf)) = far_plane {
            tool = clip_solid_by_halfspace(tool, &pf, &nf, total_len + r_cyl + 5.0)?;
        }
        let cut_tool = Cut::new(tool, cyl_solid);
        if !cut_tool.is_done() || cut_tool.has_errors() || cut_tool.shape().is_null() {
            return Err(Error::NotDone("failed to trim chamfer tool by fillet cylinder"));
        }
        let tool = unwrap_single_solid(cut_tool.shape().clone())?;
        let bop = Fuse::new(solid.clone(), tool);
        if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
            return Err(Error::NotDone("concave chamfer-beside-fillet fuse failed"));
        }
        unwrap_single_solid(bop.shape().clone())?
    };

    let v_after = shape_volume(&res);
    if is_convex && v_after >= v_before - 1e-12 {
        return Err(Error::NotDone("convex chamfer-beside-fillet did not remove material"));
    }
    if !is_convex && v_after <= v_before + 1e-12 {
        return Err(Error::NotDone("concave chamfer-beside-fillet did not add material"));
    }
    let an = Analyzer::new(&res, false).map_err(|e| Error::Message(e.to_string()))?;
    if !an.is_valid_shape().map_err(|e| Error::Message(e.to_string()))? {
        return Err(Error::Construction(
            "chamfer-beside-fillet failed BRepCheck validation",
        ));
    }
    Ok((res, FilletHistory::default()))
}

// ============================================================================
// 7. Closed Extruded-Prism Rim Chamfer (Cusp-Safe Exact Direct B-Rep)
// ============================================================================

/// Monotone-safe clamped cubic 1D interpolation: prevents endpoint overshoot at zero-velocity
/// cusps (such as an ellipse offset at `d == b^2 / a`) by clamping endpoint slopes to the first
/// chord direction.
fn interp_clamped_cubic_1d_cusp_safe(q: &[f64]) -> Vec<f64> {
    let m = q.len();
    assert!(m >= 2);
    if m <= 3 {
        return interp_clamped_cubic_1d(q);
    }
    let n = m - 1;
    let clamp_slope = |s_quad: f64, chord: f64| -> f64 {
        if s_quad * chord <= 0.0 {
            chord
        } else if s_quad.abs() > 2.5 * chord.abs() {
            2.5 * chord
        } else {
            s_quad
        }
    };
    let d0_raw = -1.5 * q[0] + 2.0 * q[1] - 0.5 * q[2];
    let dn_raw = 0.5 * q[n - 2] - 2.0 * q[n - 1] + 1.5 * q[n];
    let d0 = clamp_slope(d0_raw, q[1] - q[0]);
    let dn = clamp_slope(dn_raw, q[n] - q[n - 1]);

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
        let mut span = 3usize;
        for i in 3..n_poles {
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

    let n_int = n - 1;
    let mut a = vec![0.0; n_int];
    let mut b = vec![0.0; n_int];
    let mut c = vec![0.0; n_int];
    let mut rhs = vec![0.0; n_int];
    for row in 0..n_int {
        let k = row + 1;
        let basis = eval_basis(k as f64);
        b[row] = basis[row + 2];
        if row > 0 {
            a[row] = basis[row + 1];
        }
        if row + 1 < n_int {
            c[row] = basis[row + 3];
        }
        rhs[row] = q[k] - basis[0] * p0 - basis[1] * p1 - basis[n + 1] * pn1 - basis[n + 2] * pn2;
    }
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

fn interp_bspline_curve3d_cusp_safe(pts: &[Pnt]) -> Result<BSplineCurve> {
    let m = pts.len();
    let xs: Vec<f64> = pts.iter().map(|p| p.x()).collect();
    let ys: Vec<f64> = pts.iter().map(|p| p.y()).collect();
    let zs: Vec<f64> = pts.iter().map(|p| p.z()).collect();
    let px = interp_clamped_cubic_1d_cusp_safe(&xs);
    let py = interp_clamped_cubic_1d_cusp_safe(&ys);
    let pz = interp_clamped_cubic_1d_cusp_safe(&zs);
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

/// Direct B-Rep chamfer for a closed smooth outer rim of a vertical extruded prism (planar cap
/// meeting vertical extruded walls at 90°), safely handling curvature-limit cusps (`d == R_min`).
fn try_closed_extruded_rim_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    if specs.is_empty() {
        return Err(Error::NotImplemented("empty specs"));
    }
    let flat = Unplaced::new(input).map_err(|e| Error::Message(e.to_string()))?;
    let s = flat.shape();
    let vol_sign = if shape_volume(s) >= 0.0 { 1.0 } else { -1.0 };

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    // Map all spec edges and verify they all belong to ONE common planar cap face `f_cap`.
    let mut rim_edges: Vec<Edge> = Vec::with_capacity(specs.len());
    for sp in specs {
        let em = map_unplaced_edge(&flat, &sp.edge)?;
        if !rim_edges.iter().any(|x| x.as_shape().is_same(em.as_shape())) {
            rim_edges.push(em);
        }
    }

    // Find common planar cap face shared by all rim edges.
    let e0_idx = ef.find_index(rim_edges[0].as_shape());
    if e0_idx == 0 {
        return Err(Error::NoSuchObject("rim edge not in solid"));
    }
    let adj0 = ef.find_from_index(e0_idx);
    if adj0.len() != 2 {
        return Err(Error::NotImplemented("rim edge does not have 2 faces"));
    }
    let mut f_cap_opt = None;
    for cand_sh in adj0 {
        let Ok(cand) = to_face(cand_sh) else { continue };
        if planar_face_plane(&cand, vol_sign).is_none() {
            continue;
        }
        let all_on = rim_edges.iter().all(|re| {
            let idx = ef.find_index(re.as_shape());
            idx > 0
                && ef
                    .find_from_index(idx)
                    .iter()
                    .any(|af| af.is_same(cand.as_shape()))
        });
        if all_on {
            f_cap_opt = Some(cand);
            break;
        }
    }
    let f_cap = f_cap_opt.ok_or(Error::NotImplemented("no common planar cap face"))?;
    let (cap_o, n_cap) = planar_face_plane(&f_cap, vol_sign)
        .ok_or(Error::NotImplemented("cap is not planar"))?;

    // Verify all rim edges form the ENTIRE outer wire of `f_cap` (a closed rim loop).
    let (outer_w, cap_holes) = split_face_wires(&f_cap);
    let mut ordered_rim: Vec<Edge> = Vec::new();
    let mut wx = WireExplorer::new(&outer_w).map_err(|e| Error::Message(e.to_string()))?;
    while wx.more() {
        let cur = wx.current().clone();
        let _ = wx.next();
        if !brep_tool::degenerated(&cur) {
            ordered_rim.push(cur);
        }
    }
    if ordered_rim.len() != rim_edges.len()
        || !ordered_rim
            .iter()
            .all(|oe| rim_edges.iter().any(|re| re.as_shape().is_same(oe.as_shape())))
    {
        return Err(Error::NotImplemented(
            "specs do not match entire outer wire of planar cap",
        ));
    }

    // Resolve uniform (d_cap, d_wall) across all specs.
    let sp0 = &specs[0];
    let d_ref = sp0.d1;
    let d_other = match sp0.method {
        ChamfMethod::Sym => d_ref,
        ChamfMethod::TwoDist => sp0.d2,
        ChamfMethod::DistAngle => d_ref * sp0.angle.tan(),
    };
    if !d_ref.is_finite() || !d_other.is_finite() || d_ref <= 1e-9 || d_other <= 1e-9 {
        return Err(Error::Domain("chamfer distances must be positive"));
    }
    let (d_cap, d_wall) = if let Some(ref rf) = sp0.ref_face {
        let rf_img = map_unplaced_face(&flat, rf)?;
        if rf_img.as_shape().is_same(f_cap.as_shape()) {
            (d_ref, d_other)
        } else {
            (d_other, d_ref)
        }
    } else {
        (d_ref, d_other)
    };

    // For each edge in `ordered_rim`, find its adjacent vertical extruded wall face!
    let mut wall_faces: Vec<Face> = Vec::with_capacity(ordered_rim.len());
    for re in &ordered_rim {
        let idx = ef.find_index(re.as_shape());
        let adj = ef.find_from_index(idx);
        let wall_sh = adj
            .iter()
            .find(|af| !af.is_same(f_cap.as_shape()))
            .ok_or(Error::NotImplemented("missing wall face"))?;
        let wf = to_face(wall_sh)?;
        if !is_extruded_wall_along(&wf, &n_cap) {
            return Err(Error::NotImplemented("wall is not extruded along cap normal"));
        }
        wall_faces.push(wf);
    }

    // Verify convex rim & determine inward normal direction on `f_cap`:
    // With `ordered_rim` oriented CCW around `n_cap`, `n_in = n_cap × tangent` points INTO `f_cap`!
    // Check using SolidClassifier at the midpoint of edge 0!
    let mut clf = SolidClassifier::new(s).map_err(|e| Error::Message(e.to_string()))?;
    let (Some(c0), a0, b0) = brep_tool::curve_transformed(&ordered_rim[0])? else {
        return Err(Error::Construction("missing curve on rim edge 0"));
    };
    let d1_0 = c0.d1(0.5 * (a0 + b0))?;
    let rev0 = ordered_rim[0].as_shape().orientation() == Orientation::Reversed;
    let t0_dir = d1_0
        .d1
        .normalized()?
        .scaled(if rev0 { -1.0 } else { 1.0 });
    let cand_in = n_cap.crossed(&t0_dir).normalized()?;
    let eps = (d_cap.min(d_wall) * 0.05).clamp(1e-4, 0.05);
    let n_in_sign = if classify_pnt(
        &mut clf,
        &d1_0
            .p
            .translated(&cand_in.scaled(eps))
            .translated(&n_cap.scaled(-eps)),
    ) == State::In
    {
        1.0
    } else if classify_pnt(
        &mut clf,
        &d1_0
            .p
            .translated(&cand_in.scaled(-eps))
            .translated(&n_cap.scaled(-eps)),
    ) == State::In
    {
        -1.0
    } else {
        return Err(Error::NotDone("could not orient closed rim inward normal"));
    };

    // Build sampled top offset curves, bottom shifted curves, and ruled chamfer faces!
    let n_segs = ordered_rim.len();
    let n_st = 64usize;
    let mut top_pts_all: Vec<Vec<Pnt>> = Vec::with_capacity(n_segs);
    let mut bot_pts_all: Vec<Vec<Pnt>> = Vec::with_capacity(n_segs);

    for e in &ordered_rim {
        let (Some(c), ta, tb) = brep_tool::curve_transformed(e)? else {
            return Err(Error::Construction("missing rim curve"));
        };
        let rev = e.as_shape().orientation() == Orientation::Reversed;
        let mut tps = Vec::with_capacity(n_st + 1);
        let mut bps = Vec::with_capacity(n_st + 1);
        for i in 0..=n_st {
            let frac = i as f64 / n_st as f64;
            let t = if rev {
                tb - (tb - ta) * frac
            } else {
                ta + (tb - ta) * frac
            };
            let d2 = c.d2(t)?;
            let speed_sq = d2.d1.square_magnitude();
            if speed_sq < 1e-18 {
                return Err(Error::Construction("degenerate rim curve speed"));
            }
            let tang = d2.d1.scaled(1.0 / speed_sq.sqrt()).scaled(if rev { -1.0 } else { 1.0 });
            let n_in = n_cap.crossed(&tang).normalized()?.scaled(n_in_sign);
            // Signed inward curvature: refuse if chamfer distance strictly exceeds local radius of
            // curvature (would self-intersect on the inward offset!).
            let kappa_in = d2.d2.dot(&n_in) / speed_sq;
            if kappa_in * d_cap > 1.0 + 1e-6 {
                return Err(Error::RadiusTooBig(
                    "chamfer distance exceeds rim radius of curvature",
                ));
            }
            tps.push(d2.p.translated(&n_in.scaled(d_cap)));
            bps.push(d2.p.translated(&n_cap.scaled(-d_wall)));
        }
        top_pts_all.push(tps);
        bot_pts_all.push(bps);
    }

    // Snap adjacent segment junctions so vertices match bit-for-bit across the closed loop!
    let mut top_verts: Vec<Vertex> = Vec::with_capacity(n_segs);
    let mut bot_verts: Vec<Vertex> = Vec::with_capacity(n_segs);
    for k in 0..n_segs {
        let prev = (k + n_segs - 1) % n_segs;
        let tp = top_pts_all[k][0];
        let bp = bot_pts_all[k][0];
        if tp.distance(&top_pts_all[prev][n_st]) > 1e-4
            || bp.distance(&bot_pts_all[prev][n_st]) > 1e-4
        {
            return Err(Error::NotImplemented(
                "closed rim is not G1 smooth at junctions",
            ));
        }
        top_pts_all[prev][n_st] = tp;
        bot_pts_all[prev][n_st] = bp;
        top_verts.push(MakeVertex::new(&tp));
        bot_verts.push(MakeVertex::new(&bp));
    }

    let bb = BRepBuilder;
    let mut top_edges: Vec<Edge> = Vec::with_capacity(n_segs);
    let mut bot_edges: Vec<Edge> = Vec::with_capacity(n_segs);
    let mut seam_edges: Vec<Edge> = Vec::with_capacity(n_segs);
    let mut ch_faces: Vec<Face> = Vec::with_capacity(n_segs);

    for k in 0..n_segs {
        let next = (k + 1) % n_segs;
        let e_seam = MakeEdge::curve_vertices_params(
            &Arc::new(Curve::Line(Line::new(Ax1::new(
                top_pts_all[k][0],
                Dir::from_vec(Vec3::from_points(&top_pts_all[k][0], &bot_pts_all[k][0]))?,
            )))),
            &top_verts[k],
            &bot_verts[k],
            0.0,
            top_pts_all[k][0].distance(&bot_pts_all[k][0]),
        )?
        .edge()?
        .clone();
        seam_edges.push(e_seam);
        let _ = next;
    }

    for k in 0..n_segs {
        let next = (k + 1) % n_segs;
        let c_top = interp_bspline_curve3d_cusp_safe(&top_pts_all[k])?;
        let c_bot = interp_bspline_curve3d_cusp_safe(&bot_pts_all[k])?;
        let surf_ch = build_ruled_bspline_surface(&c_top, &c_bot)?;
        let (u0, u1, v0, v1) = surf_ch.bounds();

        let e_top = MakeEdge::curve_vertices_params(
            &Arc::new(Curve::BSpline(c_top)),
            &top_verts[k],
            &top_verts[next],
            u0,
            u1,
        )?
        .edge()?
        .clone();
        let e_bot = MakeEdge::curve_vertices_params(
            &Arc::new(Curve::BSpline(c_bot)),
            &bot_verts[k],
            &bot_verts[next],
            u0,
            u1,
        )?
        .edge()?
        .clone();

        let hs_ch: HSurface = Arc::new(Surface::BSpline(surf_ch.clone()));
        let fb_fwd = bb.make_face(Some(hs_ch), TOL);
        attach_line_pcurve(&bb, &e_top, &fb_fwd, Pnt2d::new(u0, v0), Pnt2d::new(u1, v0))?;
        attach_line_pcurve(&bb, &e_bot, &fb_fwd, Pnt2d::new(u0, v1), Pnt2d::new(u1, v1))?;
        attach_line_pcurve(
            &bb,
            &seam_edges[k],
            &fb_fwd,
            Pnt2d::new(u0, v0),
            Pnt2d::new(u0, v1),
        )?;
        attach_line_pcurve(
            &bb,
            &seam_edges[next],
            &fb_fwd,
            Pnt2d::new(u1, v0),
            Pnt2d::new(u1, v1),
        )?;

        let mut mw = MakeWire::new();
        mw.add_edge(&e_top)?;
        mw.add_edge(&seam_edges[next])?;
        mw.add_edge(&Edge::from_shape_unchecked(e_bot.as_shape().reversed()))?;
        mw.add_edge(&Edge::from_shape_unchecked(seam_edges[k].as_shape().reversed()))?;
        bb.add(fb_fwd.as_shape(), mw.wire()?.as_shape())?;

        // Check outward normal at midpoint (should point outward: +n_cap component > 0).
        let d1_m = surf_ch.d1(0.5 * (u0 + u1), 0.5)?;
        let n_m = d1_m.d1u.crossed(&d1_m.d1v).normalized()?;
        let fb = if n_m.dot(&n_cap) >= 0.0 {
            fb_fwd
        } else {
            Face::from_shape_unchecked(fb_fwd.as_shape().reversed())
        };

        top_edges.push(e_top);
        bot_edges.push(e_bot);
        ch_faces.push(fb);
    }

    // Rebuild planar cap face `f_cap_new` with `top_edges`!
    let pl_ax3 = Ax3::from_pnt_dir(cap_o, Dir::from_vec(n_cap)?);
    let px = Vec3::from_dir(pl_ax3.x_direction());
    let py = Vec3::from_dir(pl_ax3.y_direction());
    let mut area_top = 0.0;
    for pts in &top_pts_all {
        for w in pts.windows(2) {
            let v0 = Vec3::from_points(&cap_o, &w[0]);
            let v1 = Vec3::from_points(&cap_o, &w[1]);
            area_top += v0.dot(&px) * v1.dot(&py) - v1.dot(&px) * v0.dot(&py);
        }
    }
    let mut mw_cap = MakeWire::new();
    if area_top >= 0.0 {
        for e in &top_edges {
            mw_cap.add_edge(e)?;
        }
    } else {
        for e in top_edges.iter().rev() {
            mw_cap.add_edge(&Edge::from_shape_unchecked(e.as_shape().reversed()))?;
        }
    }
    let w_cap_outer = mw_cap.wire()?.clone();
    let cap_surf: HSurface = Arc::new(Surface::Plane(Plane::new(pl_ax3)));
    let mut mf_cap = MakeFace::surface_wire(&cap_surf, &w_cap_outer, true)
        .map_err(|e| Error::Message(e.to_string()))?;
    for hw in &cap_holes {
        mf_cap.add(hw).map_err(|e| Error::Message(e.to_string()))?;
    }
    let f_cap_new = mf_cap
        .face_result()
        .map_err(|e| Error::Message(e.to_string()))?
        .clone();

    // Rebuild each vertical wall face `wall_faces[k]` by replacing its top edge `ordered_rim[k]`
    // with `bot_edges[k]` and trimming its vertical side edges by `d_wall`!
    let mut rebuilt_walls: Vec<Face> = Vec::with_capacity(n_segs);
    let mut trimmed_vert_map: Vec<(Edge, Edge)> = Vec::new();
    let trim_vert_edge = |orig_v: &Edge,
                          p_top_old: &Pnt,
                          p_top_new: &Pnt,
                          v_top_new: &Vertex,
                          cache: &mut Vec<(Edge, Edge)>|
     -> Result<Edge> {
        if let Some((_, existing)) = cache
            .iter()
            .find(|(k, _)| k.as_shape().is_same(orig_v.as_shape()))
        {
            return Ok(existing.clone());
        }
        let (Some(c), ta, tb) = brep_tool::curve_transformed(orig_v)? else {
            return Err(Error::Construction("missing curve on vertical edge"));
        };
        let pa = c.value(ta)?;
        let pb = c.value(tb)?;
        let cut_first = pa.distance(p_top_old) <= pb.distance(p_top_old);
        let u_cut = project_pnt_on_edge_curve(orig_v, p_top_new)
            .ok_or(Error::RadiusTooBig("chamfer wall distance exceeds prism height"))?;
        let (vf_raw, vl_raw) = top_exp::vertices(orig_v, false);
        let vf = if vf_raw.as_shape().is_null() {
            MakeVertex::new(&pa)
        } else {
            vf_raw
        };
        let vl = if vl_raw.as_shape().is_null() {
            MakeVertex::new(&pb)
        } else {
            vl_raw
        };
        let (nt0, nt1, nv0, nv1) = if cut_first {
            (u_cut, tb, v_top_new.clone(), vl)
        } else {
            (ta, u_cut, vf, v_top_new.clone())
        };
        if (nt1 - nt0).abs() <= 1e-9 {
            return Err(Error::RadiusTooBig("chamfer consumes vertical edge"));
        }
        let en = MakeEdge::curve_vertices_params(&c, &nv0, &nv1, nt0, nt1)?
            .edge()?
            .clone();
        cache.push((orig_v.clone(), en.clone()));
        Ok(en)
    };

    for k in 0..n_segs {
        let next = (k + 1) % n_segs;
        let orig_w = &wall_faces[k];
        let Some(hs_w) = face_surface_world(orig_w) else {
            return Err(Error::Construction("missing wall surface"));
        };
        let (p_r0, p_r1) = edge_end_points(&ordered_rim[k], true)?;
        let (w_outer, w_holes) = split_face_wires(orig_w);
        let fw_fwd = bb.make_face(Some(hs_w.clone()), TOL);
        attach_accurate_pcurve_on_face(&bb, &bot_edges[k], &fw_fwd, hs_w.as_ref(), None)?;

        for w in std::iter::once(&w_outer).chain(w_holes.iter()) {
            let mut mw = MakeWire::new();
            let mut wx = WireExplorer::new(w).map_err(|e| Error::Message(e.to_string()))?;
            while wx.more() {
                let cur = wx.current().clone();
                let _ = wx.next();
                if cur.as_shape().is_same(ordered_rim[k].as_shape()) {
                    let (pc0, _) = edge_end_points(&cur, true)?;
                    if pc0.distance(&p_r0) <= pc0.distance(&p_r1) {
                        mw.add_edge(&bot_edges[k])?;
                    } else {
                        mw.add_edge(&Edge::from_shape_unchecked(bot_edges[k].as_shape().reversed()))?;
                    }
                } else {
                    let (ea, eb) = edge_end_points(&cur, false)?;
                    let touches_r0 = ea.distance(&p_r0) < 1e-4 || eb.distance(&p_r0) < 1e-4;
                    let touches_r1 = ea.distance(&p_r1) < 1e-4 || eb.distance(&p_r1) < 1e-4;
                    if touches_r0 || touches_r1 {
                        let (p_old, p_new, v_new) = if touches_r0 {
                            (&p_r0, &bot_pts_all[k][0], &bot_verts[k])
                        } else {
                            (&p_r1, &bot_pts_all[k][n_st], &bot_verts[next])
                        };
                        let en_unori =
                            trim_vert_edge(&cur, p_old, p_new, v_new, &mut trimmed_vert_map)?;
                        // Copy original pcurve onto fw_fwd with trimmed range!
                        let (pc_opt, _, _, _) = brep_tool::curve_on_surface(&cur, orig_w);
                        if let Some(pc) = pc_opt {
                            let (t0, t1) = brep_tool::range(&en_unori);
                            bb.update_edge_pcurve_face(&en_unori, Some(pc), &fw_fwd, TOL)?;
                            bb.range_face(&en_unori, &fw_fwd, t0, t1)?;
                            bb.same_parameter(&en_unori, true)?;
                            bb.same_range(&en_unori, true)?;
                        } else {
                            attach_accurate_pcurve_on_face(
                                &bb,
                                &en_unori,
                                &fw_fwd,
                                hs_w.as_ref(),
                                None,
                            )?;
                        }
                        let en = if cur.as_shape().orientation() == Orientation::Reversed {
                            Edge::from_shape_unchecked(en_unori.as_shape().reversed())
                        } else {
                            en_unori
                        };
                        mw.add_edge(&en)?;
                    } else {
                        let (pc_opt, t0, t1, _) = brep_tool::curve_on_surface(&cur, orig_w);
                        if let Some(pc) = pc_opt {
                            bb.update_edge_pcurve_face(&cur, Some(pc), &fw_fwd, TOL)?;
                            bb.range_face(&cur, &fw_fwd, t0, t1)?;
                        }
                        mw.add_edge(&cur)?;
                    }
                }
            }
            let mut nw = mw.wire()?.clone();
            if w.as_shape().orientation() == Orientation::Reversed {
                nw = Wire::from_shape_unchecked(nw.as_shape().reversed());
            }
            bb.add(fw_fwd.as_shape(), nw.as_shape())?;
        }
        let fw_out = if orig_w.as_shape().orientation() == Orientation::Reversed {
            Face::from_shape_unchecked(fw_fwd.as_shape().reversed())
        } else {
            fw_fwd
        };
        rebuilt_walls.push(fw_out);
    }

    let mut all_faces: Vec<Face> = Vec::new();
    for f in collect_faces(s) {
        if f.as_shape().is_same(f_cap.as_shape())
            || wall_faces.iter().any(|wf| f.as_shape().is_same(wf.as_shape()))
        {
            continue;
        }
        all_faces.push(f);
    }
    all_faces.push(f_cap_new);
    all_faces.extend(rebuilt_walls);
    all_faces.extend(ch_faces);

    let v_before = shape_volume(s);
    let res = sew_faces_to_solid(&all_faces)?;
    let v_after = shape_volume(&res);
    if v_after >= v_before - 1e-12 {
        return Err(Error::NotDone("closed rim chamfer did not remove material"));
    }
    Ok((res, FilletHistory::default()))
}

// ============================================================================
// 8. General Closed-Loop Transverse Chamfer Tube Engine
// ============================================================================

/// Exact chord point solver on ANY surface `surf` lying in the normal plane
/// `(Q - e_pt) · nplan = 0` at exact straight-line chord distance `dist` from `e_pt` along `w_dir`.
/// Uses closed-form geometry for `Plane`, `Sphere`, and `Cylinder`, and multi-step damped
/// continuation Newton (never clamping periodic parameters!) for `Cone`, `Torus`, `Revolution`,
/// `Extrusion`, and `BSpline`.
#[allow(clippy::too_many_arguments)]
fn solve_exact_chord_any_surface(
    surf: &Surface,
    face_opt: Option<&Face>,
    edge_opt: Option<&Edge>,
    t_edge_opt: Option<f64>,
    e_pt: &Pnt,
    nplan: &Vec3,
    w_dir: &Vec3,
    dist: f64,
) -> Result<Pnt> {
    match surf {
        Surface::Plane(_) => Ok(e_pt.translated(&w_dir.scaled(dist))),
        Surface::Sphere(sph) => {
            // Plane ∩ Sphere = exact circle of radius `r_c = sqrt(R^2 - h^2)`.
            let o = *sph.position().location();
            let r = sph.radius();
            let h = Vec3::from_points(&o, e_pt).dot(nplan);
            let r_c_sq = r * r - h * h;
            if r_c_sq <= 1e-12 {
                return Err(Error::NotDone("normal plane tangent to sphere"));
            }
            let r_c = r_c_sq.sqrt();
            if dist >= 2.0 * r_c - 1e-9 {
                return Err(Error::RadiusTooBig("chamfer chord exceeds sphere section diameter"));
            }
            let c_c = o.translated(&nplan.scaled(h));
            let u_rad = Vec3::from_points(&c_c, e_pt).normalized()?;
            let mut u_tan = nplan.crossed(&u_rad).normalized()?;
            if u_tan.dot(w_dir) < 0.0 {
                u_tan = u_tan.reversed();
            }
            let alpha = 2.0 * (dist / (2.0 * r_c)).asin();
            Ok(c_c
                .translated(&u_rad.scaled(r_c * alpha.cos()))
                .translated(&u_tan.scaled(r_c * alpha.sin())))
        }
        Surface::Cylinder(cyl) => {
            // Plane ∩ Cylinder ∩ Sphere(e_pt, dist):
            // Parameterize by `beta in [0, 2*pi)` where `chord_xy = dist * cos(beta)` and
            // `dz = dist * sin(beta)`, so `|Q(beta) - e_pt| == dist` identically!
            // Zero division by `nz = ax · nplan` — works identically for `nz = 0`, tiny `nz`,
            // and large `nz`!
            let pos = cyl.position();
            let o = *pos.location();
            let ax = Vec3::from_dir(pos.direction());
            let r = cyl.radius();
            let nz = ax.dot(nplan);
            let n_perp = nplan.subtracted(&ax.scaled(nz));

            let ve = Vec3::from_points(&o, e_pt);
            let ze = ve.dot(&ax);
            let e_rad = ve.subtracted(&ax.scaled(ze)).normalized()?;
            let e_phi = ax.crossed(&e_rad).normalized()?;

            let pt_at_beta = |beta: f64| -> Option<(Pnt, f64)> {
                let chord_xy = dist * beta.cos();
                let ratio = chord_xy / (2.0 * r);
                if ratio.abs() > 1.0 - 1e-15 {
                    return None;
                }
                let d_phi = 2.0 * ratio.asin();
                let dz = dist * beta.sin();
                let delta_r = e_rad
                    .scaled(r * (d_phi.cos() - 1.0))
                    .added(&e_phi.scaled(r * d_phi.sin()));
                let g = dz * nz + delta_r.dot(&n_perp);
                let q = e_pt.translated(&delta_r).translated(&ax.scaled(dz));
                Some((q, g))
            };

            let n_scan = 128usize;
            let mut best: Option<(f64, Pnt)> = None;
            for i in 0..n_scan {
                let b0 = TAU * (i as f64 / n_scan as f64);
                let b1 = TAU * ((i + 1) as f64 / n_scan as f64);
                let (Some((_, g0)), Some((_, g1))) = (pt_at_beta(b0), pt_at_beta(b1)) else {
                    continue;
                };
                if g0 * g1 > 0.0 && g0.abs() > 1e-12 && g1.abs() > 1e-12 {
                    continue;
                }
                let (mut lo, mut hi, mut glo) = (b0, b1, g0);
                for _ in 0..70 {
                    let mid = 0.5 * (lo + hi);
                    let Some((_, gm)) = pt_at_beta(mid) else { break };
                    if gm.abs() < 1e-13 * dist.max(1.0) || (hi - lo) < 1e-14 {
                        lo = mid;
                        hi = mid;
                        break;
                    }
                    if gm * glo > 0.0 {
                        lo = mid;
                        glo = gm;
                    } else {
                        hi = mid;
                    }
                }
                if let Some((q, g_sol)) = pt_at_beta(0.5 * (lo + hi)) {
                    if g_sol.abs() < 1e-7 * dist.max(1.0) {
                        let score = Vec3::from_points(e_pt, &q).dot(w_dir);
                        if score > 0.0 && best.as_ref().is_none_or(|(bs, _)| score > *bs) {
                            best = Some((score, q));
                        }
                    }
                }
            }
            best.map(|(_, q)| q)
                .ok_or(Error::NotDone("cylinder chord solver found no root"))
        }
        _ => {
            // General surface (Cone, Torus, Revolution, Extrusion, BSpline):
            // 4-stage continuation Newton from d_k = (k/4)*dist, never clamping periodic U/V!
            let (u_e, v_e) = project_pnt_on_surface(surf, face_opt, edge_opt, t_edge_opt, e_pt)
                .ok_or(Error::NotDone("failed to project edge point on surface"))?;
            let (mut u, mut v) = (u_e, v_e);
            let stages = 4usize;
            for st in 1..=stages {
                let d_cur = dist * (st as f64 / stages as f64);
                // Predict step along w_dir (or radial continuation from previous stage).
                let d1_0 = surf.d1(u, v)?;
                let g11 = d1_0.d1u.dot(&d1_0.d1u);
                let g12 = d1_0.d1u.dot(&d1_0.d1v);
                let g22 = d1_0.d1v.dot(&d1_0.d1v);
                let det_g = g11 * g22 - g12 * g12;
                let step_len = dist / (stages as f64);
                let dir_step = if st == 1 {
                    *w_dir
                } else {
                    let prev_v = Vec3::from_points(e_pt, &d1_0.p);
                    prev_v.normalized().unwrap_or(*w_dir)
                };
                if det_g.abs() > 1e-18 {
                    let delta = dir_step.scaled(step_len);
                    let r1 = delta.dot(&d1_0.d1u);
                    let r2 = delta.dot(&d1_0.d1v);
                    u += (g22 * r1 - g12 * r2) / det_g;
                    v += (-g12 * r1 + g11 * r2) / det_g;
                }
                for _ in 0..30 {
                    let d1 = surf.d1(u, v)?;
                    let diff = Vec3::from_points(e_pt, &d1.p);
                    let f1 = diff.dot(nplan);
                    let f2 = diff.square_magnitude() - d_cur * d_cur;
                    let err = f1.abs() + f2.abs() / d_cur.max(1.0);
                    if err < 1e-12 && diff.dot(w_dir) > 0.0 {
                        break;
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
                                + (dn.square_magnitude() - d_cur * d_cur).abs() / d_cur.max(1.0);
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
            }
            let p_sol = surf.d0(u, v)?;
            let diff = Vec3::from_points(e_pt, &p_sol);
            if diff.dot(nplan).abs() < 1e-6
                && (diff.magnitude() - dist).abs() < 1e-6 * dist.max(1.0)
                && diff.dot(w_dir) > 0.0
            {
                Ok(p_sol)
            } else {
                Err(Error::NotDone("continuation chord solver did not converge"))
            }
        }
    }
}

/// Exact periodic cubic B-spline 1D interpolation for `n` cyclic samples `q[0..n]`
/// (solving the cyclic tridiagonal system `(1/6) P_{i-1} + (4/6) P_i + (1/6) P_{i+1} = q_i`
/// via Sherman-Morrison).
fn solve_periodic_cubic_1d(q: &[f64]) -> Vec<f64> {
    let n = q.len();
    assert!(n >= 4);
    let a = 1.0 / 6.0;
    let b = 4.0 / 6.0;
    let c = 1.0 / 6.0;
    // Sherman-Morrison: A = B + u v^T where u = [gamma, 0, ..., c]^T, v = [1, 0, ..., a/gamma]^T
    // with gamma = -b so B_00 = b - gamma = 2b and B_{n-1,n-1} = b - a*c/gamma.
    let gamma = -b;
    let mut diag = vec![b; n];
    diag[0] = b - gamma;
    diag[n - 1] = b - (a * c) / gamma;

    let solve_tridiag = |rhs: &[f64]| -> Vec<f64> {
        let mut d = diag.clone();
        let mut r = rhs.to_vec();
        for i in 1..n {
            let w = a / d[i - 1];
            d[i] -= w * c;
            r[i] -= w * r[i - 1];
        }
        let mut x = vec![0.0; n];
        x[n - 1] = r[n - 1] / d[n - 1];
        for i in (0..n - 1).rev() {
            x[i] = (r[i] - c * x[i + 1]) / d[i];
        }
        x
    };

    let y = solve_tridiag(q);
    let mut u = vec![0.0; n];
    u[0] = gamma;
    u[n - 1] = c;
    let z = solve_tridiag(&u);
    let vx_y = y[0] + (a / gamma) * y[n - 1];
    let vx_z = z[0] + (a / gamma) * z[n - 1];
    let factor = vx_y / (1.0 + vx_z);
    (0..n).map(|i| y[i] - factor * z[i]).collect()
}

/// Build a clamped cubic `BSplineCurve` representing the sub-arc `[0..=m]` of a periodic cubic
/// B-spline with cyclic poles `p_cyc[0..n]` starting at cyclic index `start_idx`, preserving exact
/// `C^2` continuity at BOTH endpoints!
fn periodic_half_clamped_curve(p_cyc: &[Pnt], start_idx: usize, count: usize) -> Result<BSplineCurve> {
    let n = p_cyc.len();
    // Evaluate exact point and first derivative of the periodic uniform cubic B-spline at integer
    // knots `k = start_idx ..= start_idx + count`:
    //   C(k)  = (P_{k-1} + 4 P_k + P_{k+1}) / 6
    //   C'(k) = (P_{k+1} - P_{k-1}) / 2
    let at = |idx: isize| -> Pnt { p_cyc[idx.rem_euclid(n as isize) as usize] };
    let mut q_pts = Vec::with_capacity(count + 1);
    for j in 0..=count {
        let k = (start_idx + j) as isize;
        let pm = at(k - 1);
        let p0 = at(k);
        let pp = at(k + 1);
        q_pts.push(Pnt::new(
            (pm.x() + 4.0 * p0.x() + pp.x()) / 6.0,
            (pm.y() + 4.0 * p0.y() + pp.y()) / 6.0,
            (pm.z() + 4.0 * p0.z() + pp.z()) / 6.0,
        ));
    }
    let k0 = start_idx as isize;
    let k1 = (start_idx + count) as isize;
    let d0 = Vec3::new(
        0.5 * (at(k0 + 1).x() - at(k0 - 1).x()),
        0.5 * (at(k0 + 1).y() - at(k0 - 1).y()),
        0.5 * (at(k0 + 1).z() - at(k0 - 1).z()),
    );
    let dn = Vec3::new(
        0.5 * (at(k1 + 1).x() - at(k1 - 1).x()),
        0.5 * (at(k1 + 1).y() - at(k1 - 1).y()),
        0.5 * (at(k1 + 1).z() - at(k1 - 1).z()),
    );

    let interp_exact_derivs = |vals: &[f64], ds: f64, de: f64| -> Vec<f64> {
        let m = vals.len();
        let spans = m - 1;
        let n_poles = spans + 3;
        let mut flat_knots = Vec::with_capacity(n_poles + 4);
        for _ in 0..4 {
            flat_knots.push(0.0);
        }
        for k in 1..spans {
            flat_knots.push(k as f64);
        }
        for _ in 0..4 {
            flat_knots.push(spans as f64);
        }
        let eval_basis = |u: f64| -> Vec<f64> {
            let mut b = vec![0.0; n_poles];
            let mut span = 3usize;
            for i in 3..n_poles {
                if u >= flat_knots[i] && u < flat_knots[i + 1] {
                    span = i;
                    break;
                }
            }
            if (u - spans as f64).abs() < 1e-14 {
                span = n_poles - 1;
            }
            b[span] = 1.0;
            for deg in 1..=3 {
                let mut next = vec![0.0; n_poles];
                for i in 0..n_poles {
                    let d1 = flat_knots[i + deg] - flat_knots[i];
                    let d2 = flat_knots[i + deg + 1] - flat_knots[i + 1];
                    let t1 = if d1 > 1e-15 { (u - flat_knots[i]) / d1 * b[i] } else { 0.0 };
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
        let p0 = vals[0];
        let p1 = vals[0] + ds / 3.0;
        let pn1 = vals[spans] - de / 3.0;
        let pn2 = vals[spans];
        let n_int = spans - 1;
        let mut a = vec![0.0; n_int];
        let mut b = vec![0.0; n_int];
        let mut c = vec![0.0; n_int];
        let mut rhs = vec![0.0; n_int];
        for row in 0..n_int {
            let k = row + 1;
            let basis = eval_basis(k as f64);
            b[row] = basis[row + 2];
            if row > 0 {
                a[row] = basis[row + 1];
            }
            if row + 1 < n_int {
                c[row] = basis[row + 3];
            }
            rhs[row] = vals[k]
                - basis[0] * p0
                - basis[1] * p1
                - basis[spans + 1] * pn1
                - basis[spans + 2] * pn2;
        }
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
        let mut out = Vec::with_capacity(n_poles);
        out.push(p0);
        out.push(p1);
        out.extend_from_slice(&x);
        out.push(pn1);
        out.push(pn2);
        out
    };

    let xs: Vec<f64> = q_pts.iter().map(|p| p.x()).collect();
    let ys: Vec<f64> = q_pts.iter().map(|p| p.y()).collect();
    let zs: Vec<f64> = q_pts.iter().map(|p| p.z()).collect();
    let px = interp_exact_derivs(&xs, d0.x(), dn.x());
    let py = interp_exact_derivs(&ys, d0.y(), dn.y());
    let pz = interp_exact_derivs(&zs, d0.z(), dn.z());
    let poles: Vec<Pnt> = px
        .into_iter()
        .zip(py)
        .zip(pz)
        .map(|((x, y), z)| Pnt::new(x, y, z))
        .collect();
    let knots: Vec<f64> = (0..=count).map(|i| i as f64).collect();
    let mut mults = vec![1i32; count + 1];
    mults[0] = 4;
    mults[count] = 4;
    Ok(BSplineCurve::new(poles, knots, mults, 3, false)?)
}

/// Pre-dispatch for a closed Cone-Sphere chamfer loop (1 or more edges forming a closed loop),
/// ensuring 1e-7 accuracy via exact closed-form Sphere + continuation Cone chord solving.
fn try_closed_cone_sphere_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Option<Result<(Shape, FilletHistory)>> {
    let flat = Unplaced::new(input).ok()?;
    let s = flat.shape();
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    for sp in specs {
        let e = map_unplaced_edge(&flat, &sp.edge).ok()?;
        let idx = ef.find_index(e.as_shape());
        if idx == 0 {
            return None;
        }
        let adj = ef.find_from_index(idx);
        if adj.len() != 2 || adj[0].is_same(&adj[1]) {
            return None;
        }
        let fa = to_face(&adj[0]).ok()?;
        let fb = to_face(&adj[1]).ok()?;
        let sa = face_surface_world(&fa)?;
        let sb = face_surface_world(&fb)?;
        let is_cone_sphere = matches!(
            (sa.as_ref(), sb.as_ref()),
            (Surface::Cone(_), Surface::Sphere(_)) | (Surface::Sphere(_), Surface::Cone(_))
        );
        if !is_cone_sphere {
            return None;
        }
    }
    Some(try_closed_loop_chamfer_tube(input, specs))
}

/// Builds a closed-loop chamfer via an exact 2-half (6-face) transverse ruled chamfer tube solid,
/// applied with `Cut` (convex) or `Fuse` (concave). Completely avoids periodic-surface UV seam
/// retrimming (`Wire@Face:[NotClosed]`, `SelfIntersectingWire`) on Spheres, Cylinders, Cones,
/// Tori, Revolutions, and Extrusions!
fn try_closed_loop_chamfer_tube(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    if specs.is_empty() {
        return Err(Error::NotImplemented("empty specs"));
    }
    let flat = Unplaced::new(input).map_err(|e| Error::Message(e.to_string()))?;
    let s = flat.shape();
    let vol_sign = if shape_volume(s) >= 0.0 { 1.0 } else { -1.0 };

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    let mut raw_edges: Vec<Edge> = Vec::with_capacity(specs.len());
    for sp in specs {
        let e = map_unplaced_edge(&flat, &sp.edge)?;
        if brep_tool::degenerated(&e) {
            continue;
        }
        if !raw_edges.iter().any(|x| x.as_shape().is_same(e.as_shape())) {
            raw_edges.push(e);
        }
    }
    if raw_edges.is_empty() {
        return Err(Error::NotImplemented("no non-degenerate edges"));
    }

    // Order `raw_edges` into a single closed loop `(edge, reversed)`.
    let mut chain: Vec<(Edge, bool)> = Vec::with_capacity(raw_edges.len());
    if raw_edges.len() == 1 {
        let (pa, pb) = edge_end_points(&raw_edges[0], false)?;
        if pa.distance(&pb) > 1e-4 {
            return Err(Error::NotImplemented("single edge is not a closed loop"));
        }
        chain.push((raw_edges[0].clone(), false));
    } else {
        let mut used = vec![false; raw_edges.len()];
        used[0] = true;
        chain.push((raw_edges[0].clone(), false));
        let (p_start, mut p_cur) = edge_end_points(&raw_edges[0], false)?;
        for _ in 1..raw_edges.len() {
            let mut next = None;
            for j in 0..raw_edges.len() {
                if used[j] {
                    continue;
                }
                let (qa, qb) = edge_end_points(&raw_edges[j], false)?;
                if qa.distance(&p_cur) < 1e-4 {
                    next = Some((j, false, qb));
                    break;
                } else if qb.distance(&p_cur) < 1e-4 {
                    next = Some((j, true, qa));
                    break;
                }
            }
            let Some((j, rev, p_next)) = next else {
                return Err(Error::NotImplemented("specs do not form a closed chain"));
            };
            used[j] = true;
            chain.push((raw_edges[j].clone(), rev));
            p_cur = p_next;
        }
        if p_cur.distance(&p_start) > 1e-4 {
            return Err(Error::NotImplemented("chain is not closed"));
        }
    }

    // For each segment in `chain`, identify its two adjacent faces `(f1, f2)` consistently
    // across the loop so side 1 is always on the CCW-left (`n1 × T`) side and side 2 is on the
    // right (`T × n2`) side!
    let mut clf = SolidClassifier::new(s).map_err(|e| Error::Message(e.to_string()))?;

    struct SegData {
        edge: Edge,
        rev: bool,
        c3: Arc<Curve>,
        t0: f64,
        t1: f64,
        f1: Face,
        f2: Face,
        s1: HSurface,
        s2: HSurface,
        n1_sign: f64,
        n2_sign: f64,
        w1_sign: f64,
        w2_sign: f64,
    }

    let mut segs: Vec<SegData> = Vec::with_capacity(chain.len());
    let mut is_convex_opt: Option<bool> = None;

    // Helper: orient outward normal sign & inward-into-face tangent sign for `(face, surf)`
    // at `(p, tang)` using `SolidClassifier` (100% immune to face orientation / XOR quirks!).
    let orient_face_frame = |face: &Face,
                             surf: &Surface,
                             edge: &Edge,
                             t: f64,
                             p: &Pnt,
                             tang: &Vec3,
                             clf: &mut SolidClassifier,
                             eps: f64|
     -> Result<(f64, f64, Vec3, Vec3)> {
        let uv = project_pnt_on_surface(surf, Some(face), Some(edge), Some(t), p)
            .ok_or(Error::NotDone("proj surf"))?;
        let d1 = surf.d1(uv.0, uv.1)?;
        let ng = d1.d1u.crossed(&d1.d1v).normalized()?;
        let default_n_sign = vol_sign
            * if face.as_shape().orientation() == Orientation::Reversed {
                -1.0
            } else {
                1.0
            };
        let n_out = ng.scaled(default_n_sign);
        let w_base = n_out.crossed(tang).normalized()?;
        // Probe both +w_base and -w_base shifted slightly inward (-0.35*eps*n_out) and outward (+0.35*eps*n_out):
        // The true face interior direction `w` has `p + eps*w - 0.35*eps*n_out == In` AND
        // `p + eps*w + 0.35*eps*n_out == Out`!
        let mut w_sign_opt = None;
        for &sc in &[1.0, 2.0, 0.5, 4.0] {
            let e = eps * sc;
            let p_pos_in = p.translated(&w_base.scaled(e)).translated(&n_out.scaled(-0.35 * e));
            let p_pos_out = p.translated(&w_base.scaled(e)).translated(&n_out.scaled(0.35 * e));
            let p_neg_in = p.translated(&w_base.scaled(-e)).translated(&n_out.scaled(-0.35 * e));
            let p_neg_out = p.translated(&w_base.scaled(-e)).translated(&n_out.scaled(0.35 * e));
            let pos_ok =
                classify_pnt(clf, &p_pos_in) == State::In && classify_pnt(clf, &p_pos_out) == State::Out;
            let neg_ok =
                classify_pnt(clf, &p_neg_in) == State::In && classify_pnt(clf, &p_neg_out) == State::Out;
            if pos_ok && !neg_ok {
                w_sign_opt = Some(1.0);
                break;
            } else if neg_ok && !pos_ok {
                w_sign_opt = Some(-1.0);
                break;
            }
        }
        let w_sign = w_sign_opt.unwrap_or_else(|| {
            // Fallback: use accumulated edge orientation inside `face` (Explorer::find ALREADY
            // accumulates face orientation!).
            let mut e_ori = Orientation::Forward;
            let mut ex_e = Explorer::find(face.as_shape(), ShapeEnum::Edge);
            while ex_e.more() {
                if ex_e.current().is_same(edge.as_shape()) {
                    e_ori = ex_e.current().orientation();
                    break;
                }
                ex_e.next();
            }
            let same_dir = (e_ori == Orientation::Reversed) ^ (vol_sign < 0.0);
            if same_dir { -1.0 } else { 1.0 }
        });
        Ok((default_n_sign, w_sign, n_out, w_base.scaled(w_sign)))
    };

    let probe_eps = (specs[0].d1 * 0.08).clamp(1e-4, 0.05);

    for (edge, rev) in &chain {
        let idx = ef.find_index(edge.as_shape());
        if idx == 0 {
            return Err(Error::NoSuchObject("loop edge not in solid"));
        }
        let adj = ef.find_from_index(idx);
        if adj.len() != 2 || adj[0].is_same(&adj[1]) {
            return Err(Error::NotImplemented("loop edge does not have 2 distinct faces"));
        }
        let (Some(c3), t0, t1) = brep_tool::curve_transformed(edge)? else {
            return Err(Error::Construction("missing 3D curve on loop edge"));
        };
        let fa = to_face(&adj[0])?;
        let fb = to_face(&adj[1])?;
        let sa = face_surface_world(&fa).ok_or(Error::Construction("missing sa"))?;
        let sb = face_surface_world(&fb).ok_or(Error::Construction("missing sb"))?;

        let tm = 0.5 * (t0 + t1);
        let d1e = c3.d1(tm)?;
        let tang = d1e.d1.normalized()?.scaled(if *rev { -1.0 } else { 1.0 });

        let (na_sign, wa_sign, na, wa) =
            orient_face_frame(&fa, sa.as_ref(), edge, tm, &d1e.p, &tang, &mut clf, probe_eps)?;
        let (nb_sign, wb_sign, nb, wb) =
            orient_face_frame(&fb, sb.as_ref(), edge, tm, &d1e.p, &tang, &mut clf, probe_eps)?;

        // Side 1 is the face whose inward tangent `w` aligns with `+n × tang` (`w_sign > 0`),
        // Side 2 is the face whose inward tangent `w` aligns with `-n × tang = tang × n` (`w_sign < 0`)!
        let (f1, f2, s1, s2, n1_sign, n2_sign, w1_sign, w2_sign, _n1, n2, w1, w2) =
            if wa_sign >= wb_sign {
                (fa, fb, sa, sb, na_sign, nb_sign, wa_sign, wb_sign, na, nb, wa, wb)
            } else {
                (fb, fa, sb, sa, nb_sign, na_sign, wb_sign, wa_sign, nb, na, wb, wa)
            };

        if is_convex_opt.is_none() {
            let probe = d1e
                .p
                .translated(&w1.scaled(probe_eps))
                .translated(&w2.scaled(probe_eps));
            is_convex_opt = match classify_pnt(&mut clf, &probe) {
                State::In => Some(true),
                State::Out => Some(false),
                _ => {
                    let dot_w1_n2 = w1.dot(&n2);
                    if dot_w1_n2.abs() > 1e-4 {
                        Some(dot_w1_n2 < 0.0)
                    } else {
                        None
                    }
                }
            };
        }

        segs.push(SegData {
            edge: edge.clone(),
            rev: *rev,
            c3,
            t0,
            t1,
            f1,
            f2,
            s1,
            s2,
            n1_sign,
            n2_sign,
            w1_sign,
            w2_sign,
        });
    }

    let is_convex = is_convex_opt.ok_or(Error::NotDone("could not classify closed loop concavity"))?;

    // Resolve chamfer distances (d1 on side 1, d2 on side 2).
    let sp0 = &specs[0];
    let d_ref = sp0.d1;
    let d_other = match sp0.method {
        ChamfMethod::Sym => d_ref,
        ChamfMethod::TwoDist => sp0.d2,
        ChamfMethod::DistAngle => d_ref * sp0.angle.tan(),
    };
    if !d_ref.is_finite() || !d_other.is_finite() || d_ref <= 1e-9 || d_other <= 1e-9 {
        return Err(Error::Domain("chamfer distances must be positive"));
    }
    let (d1, d2) = if let Some(ref rf) = sp0.ref_face {
        let rf_img = map_unplaced_face(&flat, rf)?;
        if segs.iter().any(|sg| sg.f2.as_shape().is_same(rf_img.as_shape())) {
            (d_other, d_ref)
        } else {
            (d_ref, d_other)
        }
    } else {
        (d_ref, d_other)
    };

    let ext = 0.06;
    let k_back = if is_convex { 0.5 } else { 0.35 };

    let eval_station = |sg: &SegData, t: f64| -> Result<(Pnt, Pnt, Pnt)> {
        let d1e = sg.c3.d1(t)?;
        let tang = d1e.d1.normalized()?.scaled(if sg.rev { -1.0 } else { 1.0 });
        let uv1 = project_pnt_on_surface(
            sg.s1.as_ref(),
            Some(&sg.f1),
            Some(&sg.edge),
            Some(t),
            &d1e.p,
        )
        .ok_or(Error::NotDone("proj s1"))?;
        let uv2 = project_pnt_on_surface(
            sg.s2.as_ref(),
            Some(&sg.f2),
            Some(&sg.edge),
            Some(t),
            &d1e.p,
        )
        .ok_or(Error::NotDone("proj s2"))?;
        let n1 = surface_outward_normal(sg.s1.as_ref(), uv1.0, uv1.1, sg.n1_sign)
            .ok_or(Error::NotDone("n1"))?;
        let n2 = surface_outward_normal(sg.s2.as_ref(), uv2.0, uv2.1, sg.n2_sign)
            .ok_or(Error::NotDone("n2"))?;
        let w1 = n1.crossed(&tang).normalized()?.scaled(sg.w1_sign);
        let w2 = n2.crossed(&tang).normalized()?.scaled(sg.w2_sign);

        let p1 = solve_exact_chord_any_surface(
            sg.s1.as_ref(),
            Some(&sg.f1),
            Some(&sg.edge),
            Some(t),
            &d1e.p,
            &tang,
            &w1,
            d1,
        )?;
        let p2 = solve_exact_chord_any_surface(
            sg.s2.as_ref(),
            Some(&sg.f2),
            Some(&sg.edge),
            Some(t),
            &d1e.p,
            &tang,
            &w2,
            d2,
        )?;
        let chord = Vec3::from_points(&p1, &p2);
        if chord.magnitude() < 1e-7 {
            return Err(Error::Construction("degenerate chamfer chord"));
        }
        let q1 = p1.translated(&chord.scaled(-ext));
        let q2 = p2.translated(&chord.scaled(ext));
        let mid_ch = Pnt::new(
            0.5 * (p1.x() + p2.x()),
            0.5 * (p1.y() + p2.y()),
            0.5 * (p1.z() + p2.z()),
        );
        let b0 = d1e
            .p
            .translated(&Vec3::from_points(&mid_ch, &d1e.p).scaled(k_back));
        Ok((q1, q2, b0))
    };

    // Build closed tube from smooth clamped patches:
    // - For 1 single closed smooth edge: fit ONE C^2 periodic cubic spline (128 samples) and split
    //   into 2 exact C^2 clamped halves (6 faces, zero seam edges!).
    // - For K >= 2 G1-joined segments (e.g. straight lines + circular arcs like `vane-on-a-crown`):
    //   fit ONE clamped cubic curve per segment so curvature discontinuities at junctions produce
    //   ZERO Gibbs ringing!
    let (half_q1, half_q2, half_b0): (Vec<BSplineCurve>, Vec<BSplineCurve>, Vec<BSplineCurve>) =
        if segs.len() == 1 {
            let n_total = 128usize;
            let sg = &segs[0];
            let mut q1_pts = Vec::with_capacity(n_total);
            let mut q2_pts = Vec::with_capacity(n_total);
            let mut b0_pts = Vec::with_capacity(n_total);
            for j in 0..n_total {
                let frac = j as f64 / n_total as f64;
                let t = if sg.rev {
                    sg.t1 - (sg.t1 - sg.t0) * frac
                } else {
                    sg.t0 + (sg.t1 - sg.t0) * frac
                };
                let (q1, q2, b0) = eval_station(sg, t)?;
                q1_pts.push(q1);
                q2_pts.push(q2);
                b0_pts.push(b0);
            }
            let fit_periodic = |pts: &[Pnt]| -> Vec<Pnt> {
                let px = solve_periodic_cubic_1d(&pts.iter().map(|p| p.x()).collect::<Vec<_>>());
                let py = solve_periodic_cubic_1d(&pts.iter().map(|p| p.y()).collect::<Vec<_>>());
                let pz = solve_periodic_cubic_1d(&pts.iter().map(|p| p.z()).collect::<Vec<_>>());
                px.into_iter()
                    .zip(py)
                    .zip(pz)
                    .map(|((x, y), z)| Pnt::new(x, y, z))
                    .collect()
            };
            let p_q1 = fit_periodic(&q1_pts);
            let p_q2 = fit_periodic(&q2_pts);
            let p_b0 = fit_periodic(&b0_pts);
            let half = n_total / 2;
            // Offset split indices off the 0°/90°/180°/270° symmetry axes so tube split edges
            // never coincide with Sphere/Cylinder/Cone/Torus seams!
            let off = 19usize;
            (
                vec![
                    periodic_half_clamped_curve(&p_q1, off, half)?,
                    periodic_half_clamped_curve(&p_q1, off + half, half)?,
                ],
                vec![
                    periodic_half_clamped_curve(&p_q2, off, half)?,
                    periodic_half_clamped_curve(&p_q2, off + half, half)?,
                ],
                vec![
                    periodic_half_clamped_curve(&p_b0, off, half)?,
                    periodic_half_clamped_curve(&p_b0, off + half, half)?,
                ],
            )
        } else {
            let n_st = 48usize;
            let mut all_q1 = Vec::with_capacity(segs.len());
            let mut all_q2 = Vec::with_capacity(segs.len());
            let mut all_b0 = Vec::with_capacity(segs.len());
            for sg in &segs {
                let mut q1s = Vec::with_capacity(n_st + 1);
                let mut q2s = Vec::with_capacity(n_st + 1);
                let mut b0s = Vec::with_capacity(n_st + 1);
                for j in 0..=n_st {
                    let frac = j as f64 / n_st as f64;
                    let t = if sg.rev {
                        sg.t1 - (sg.t1 - sg.t0) * frac
                    } else {
                        sg.t0 + (sg.t1 - sg.t0) * frac
                    };
                    let (q1, q2, b0) = eval_station(sg, t)?;
                    q1s.push(q1);
                    q2s.push(q2);
                    b0s.push(b0);
                }
                all_q1.push(q1s);
                all_q2.push(q2s);
                all_b0.push(b0s);
            }
            // Snap shared junction points across adjacent segments for watertight sewing.
            let k_segs = segs.len();
            for k in 0..k_segs {
                let prev = (k + k_segs - 1) % k_segs;
                let snap = |a: Pnt, b: Pnt| -> Pnt {
                    Pnt::new(0.5 * (a.x() + b.x()), 0.5 * (a.y() + b.y()), 0.5 * (a.z() + b.z()))
                };
                let pq1 = snap(all_q1[k][0], all_q1[prev][n_st]);
                let pq2 = snap(all_q2[k][0], all_q2[prev][n_st]);
                let pb0 = snap(all_b0[k][0], all_b0[prev][n_st]);
                all_q1[k][0] = pq1;
                all_q1[prev][n_st] = pq1;
                all_q2[k][0] = pq2;
                all_q2[prev][n_st] = pq2;
                all_b0[k][0] = pb0;
                all_b0[prev][n_st] = pb0;
            }
            let mut cq1 = Vec::with_capacity(k_segs);
            let mut cq2 = Vec::with_capacity(k_segs);
            let mut cb0 = Vec::with_capacity(k_segs);
            for k in 0..k_segs {
                cq1.push(interp_bspline_curve3d(&all_q1[k])?);
                cq2.push(interp_bspline_curve3d(&all_q2[k])?);
                cb0.push(interp_bspline_curve3d(&all_b0[k])?);
            }
            (cq1, cq2, cb0)
        };

    let n_pieces = half_q1.len();
    let mut v_q1 = Vec::with_capacity(n_pieces);
    let mut v_q2 = Vec::with_capacity(n_pieces);
    let mut v_b0 = Vec::with_capacity(n_pieces);
    let mut s_12 = Vec::with_capacity(n_pieces);
    let mut s_20 = Vec::with_capacity(n_pieces);
    let mut s_01 = Vec::with_capacity(n_pieces);

    let mk_bs_edge = |c: &BSplineCurve, va: &Vertex, vb: &Vertex| -> Result<Edge> {
        Ok(MakeEdge::curve_vertices_params(
            &Arc::new(Curve::BSpline(c.clone())),
            va,
            vb,
            c.first_parameter(),
            c.last_parameter(),
        )?
        .edge()?
        .clone())
    };
    let mk_lin_edge = |pa: &Pnt, pb: &Pnt, va: &Vertex, vb: &Vertex| -> Result<Edge> {
        let v = Vec3::from_points(pa, pb);
        let l = v.magnitude();
        Ok(MakeEdge::curve_vertices_params(
            &Arc::new(Curve::Line(Line::new(Ax1::new(*pa, Dir::from_vec(v)?)))),
            va,
            vb,
            0.0,
            l,
        )?
        .edge()?
        .clone())
    };

    for k in 0..n_pieces {
        let p1 = half_q1[k].d0(half_q1[k].first_parameter())?;
        let p2 = half_q2[k].d0(half_q2[k].first_parameter())?;
        let p0 = half_b0[k].d0(half_b0[k].first_parameter())?;
        let v1 = MakeVertex::new(&p1);
        let v2 = MakeVertex::new(&p2);
        let v0 = MakeVertex::new(&p0);
        s_12.push(mk_lin_edge(&p1, &p2, &v1, &v2)?);
        s_20.push(mk_lin_edge(&p2, &p0, &v2, &v0)?);
        s_01.push(mk_lin_edge(&p0, &p1, &v0, &v1)?);
        v_q1.push(v1);
        v_q2.push(v2);
        v_b0.push(v0);
    }

    let bb = BRepBuilder;
    let mk_ruled_face = |ca: &BSplineCurve,
                         cb: &BSplineCurve,
                         ea: &Edge,
                         eb: &Edge,
                         es_start: &Edge,
                         es_end: &Edge|
     -> Result<Face> {
        let surf = build_ruled_bspline_surface(ca, cb)?;
        let (u0, u1, v0, v1) = surf.bounds();
        let hs: HSurface = Arc::new(Surface::BSpline(surf));
        let f = bb.make_face(Some(hs), TOL);
        attach_line_pcurve(&bb, ea, &f, Pnt2d::new(u0, v0), Pnt2d::new(u1, v0))?;
        attach_line_pcurve(&bb, eb, &f, Pnt2d::new(u0, v1), Pnt2d::new(u1, v1))?;
        attach_line_pcurve(&bb, es_start, &f, Pnt2d::new(u0, v0), Pnt2d::new(u0, v1))?;
        attach_line_pcurve(&bb, es_end, &f, Pnt2d::new(u1, v0), Pnt2d::new(u1, v1))?;
        let mut mw = MakeWire::new();
        mw.add_edge(ea)?;
        mw.add_edge(es_end)?;
        mw.add_edge(&Edge::from_shape_unchecked(eb.as_shape().reversed()))?;
        mw.add_edge(&Edge::from_shape_unchecked(es_start.as_shape().reversed()))?;
        bb.add(f.as_shape(), mw.wire()?.as_shape())?;
        Ok(f)
    };

    let mut tube_faces = Vec::with_capacity(n_pieces * 3);
    for k in 0..n_pieces {
        let next = (k + 1) % n_pieces;
        let eq1 = mk_bs_edge(&half_q1[k], &v_q1[k], &v_q1[next])?;
        let eq2 = mk_bs_edge(&half_q2[k], &v_q2[k], &v_q2[next])?;
        let eb0 = mk_bs_edge(&half_b0[k], &v_b0[k], &v_b0[next])?;
        tube_faces.push(mk_ruled_face(
            &half_q1[k], &half_q2[k], &eq1, &eq2, &s_12[k], &s_12[next],
        )?);
        tube_faces.push(mk_ruled_face(
            &half_q2[k], &half_b0[k], &eq2, &eb0, &s_20[k], &s_20[next],
        )?);
        tube_faces.push(mk_ruled_face(
            &half_b0[k], &half_q1[k], &eb0, &eq1, &s_01[k], &s_01[next],
        )?);
    }

    let tool = sew_faces_to_solid(&tube_faces)?;

    let v_before = shape_volume(s);
    let res = if is_convex {
        let bop = Cut::new(s.clone(), tool);
        if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
            return Err(Error::NotDone("closed chamfer tube cut failed"));
        }
        unwrap_single_solid(bop.shape().clone())?
    } else {
        let bop = Fuse::new(s.clone(), tool);
        if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
            return Err(Error::NotDone("closed chamfer tube fuse failed"));
        }
        unwrap_single_solid(bop.shape().clone())?
    };

    let v_after = shape_volume(&res);
    if is_convex && v_after >= v_before - 1e-12 {
        return Err(Error::NotDone("closed convex chamfer tube did not remove material"));
    }
    if !is_convex && v_after <= v_before + 1e-12 {
        return Err(Error::NotDone("closed concave chamfer tube did not add material"));
    }
    let an = Analyzer::new(&res, false).map_err(|e| Error::Message(e.to_string()))?;
    if !an.is_valid_shape().map_err(|e| Error::Message(e.to_string()))? {
        return Err(Error::Construction(
            "closed chamfer tube result failed BRepCheck validation",
        ));
    }
    Ok((res, FilletHistory::default()))
}

// ============================================================================
// 9. Seam-Free Direct Closed-Loop Fillet & Chamfer Engine
//    (Re-parameterizes Sphere/Torus seam away from holes; aligns Cylinder/Cone/
//     Revolution seam with exact split station; zero BOP, zero UV seam bugs!)
// ============================================================================

#[derive(Clone, Copy)]
enum ClosedDirectOp {
    Fillet(f64),
    Chamfer(f64, f64), // (d_ref, d_other)
}

fn try_closed_loop_direct_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    if specs.is_empty() {
        return Err(Error::NotImplemented("empty specs"));
    }
    let r = specs[0].r1;
    if !r.is_finite() || r <= 1e-9 || specs.iter().any(|sp| (sp.r1 - r).abs() > 1e-9) {
        return Err(Error::NotImplemented("non-uniform closed fillet"));
    }
    let flat = Unplaced::new(input).map_err(|e| Error::Message(e.to_string()))?;
    let s = flat.shape();
    let mut edges = Vec::with_capacity(specs.len());
    for sp in specs {
        let e = map_unplaced_edge(&flat, &sp.edge)?;
        if !brep_tool::degenerated(&e)
            && !edges.iter().any(|x: &Edge| x.as_shape().is_same(e.as_shape()))
        {
            edges.push(e);
        }
    }
    let res = build_closed_loop_direct_blend(s, &edges, ClosedDirectOp::Fillet(r), None)?;
    Ok((res, FilletHistory::default()))
}

fn try_closed_loop_direct_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    if specs.is_empty() {
        return Err(Error::NotImplemented("empty specs"));
    }
    let sp0 = &specs[0];
    let d_ref = sp0.d1;
    let d_other = match sp0.method {
        ChamfMethod::Sym => d_ref,
        ChamfMethod::TwoDist => sp0.d2,
        ChamfMethod::DistAngle => d_ref * sp0.angle.tan(),
    };
    if !d_ref.is_finite() || !d_other.is_finite() || d_ref <= 1e-9 || d_other <= 1e-9 {
        return Err(Error::Domain("chamfer distances must be positive"));
    }
    let flat = Unplaced::new(input).map_err(|e| Error::Message(e.to_string()))?;
    let s = flat.shape();
    let mut edges = Vec::with_capacity(specs.len());
    for sp in specs {
        let e = map_unplaced_edge(&flat, &sp.edge)?;
        if !brep_tool::degenerated(&e)
            && !edges.iter().any(|x: &Edge| x.as_shape().is_same(e.as_shape()))
        {
            edges.push(e);
        }
    }
    let rf_img = sp0
        .ref_face
        .as_ref()
        .and_then(|rf| map_unplaced_face(&flat, rf).ok());
    let res = build_closed_loop_direct_blend(
        s,
        &edges,
        ClosedDirectOp::Chamfer(d_ref, d_other),
        rf_img.as_ref(),
    )?;
    Ok((res, FilletHistory::default()))
}

/// Evaluate a periodic uniform cubic B-spline with `n` cyclic poles at continuous parameter `s`.
fn eval_periodic_cubic_pnt(poles: &[Pnt], s: f64) -> Pnt {
    let n = poles.len() as isize;
    let sf = s.floor();
    let u = s - sf;
    let k = sf as isize;
    let at = |idx: isize| poles[idx.rem_euclid(n) as usize];
    let p0 = at(k - 1);
    let p1 = at(k);
    let p2 = at(k + 1);
    let p3 = at(k + 2);
    let u2 = u * u;
    let u3 = u2 * u;
    let b0 = (1.0 - u).powi(3) / 6.0;
    let b1 = (3.0 * u3 - 6.0 * u2 + 4.0) / 6.0;
    let b2 = (-3.0 * u3 + 3.0 * u2 + 3.0 * u + 1.0) / 6.0;
    let b3 = u3 / 6.0;
    Pnt::new(
        b0 * p0.x() + b1 * p1.x() + b2 * p2.x() + b3 * p3.x(),
        b0 * p0.y() + b1 * p1.y() + b2 * p2.y() + b3 * p3.y(),
        b0 * p0.z() + b1 * p1.z() + b2 * p2.z() + b3 * p3.z(),
    )
}

fn eval_periodic_cubic_f64(poles: &[f64], s: f64) -> f64 {
    let n = poles.len() as isize;
    let sf = s.floor();
    let u = s - sf;
    let k = sf as isize;
    let at = |idx: isize| poles[idx.rem_euclid(n) as usize];
    let u2 = u * u;
    let u3 = u2 * u;
    let b0 = (1.0 - u).powi(3) / 6.0;
    let b1 = (3.0 * u3 - 6.0 * u2 + 4.0) / 6.0;
    let b2 = (-3.0 * u3 + 3.0 * u2 + 3.0 * u + 1.0) / 6.0;
    let b3 = u3 / 6.0;
    b0 * at(k - 1) + b1 * at(k) + b2 * at(k + 1) + b3 * at(k + 2)
}

/// Solve 2×2 rolling-ball station where `s_elim` is a `Sphere` or `Cylinder` (eliminated
/// analytically to `dist_to_target(C) == R_eff`) and `s_param` is the parametric surface!
/// Returns `(center, p_param, p_elim, (u_param, v_param))`.
#[allow(clippy::too_many_arguments)]
fn solve_rolling_ball_2x2_analytic(
    s_param: &Surface,
    n_param_sign: f64,
    s_elim: &Surface,
    r_eff: f64,
    s_side: f64,
    r: f64,
    e_pt: &Pnt,
    nplan: &Vec3,
    seed: (f64, f64),
) -> Result<(Pnt, Pnt, Pnt, (f64, f64))> {
    let eval_f = |u: f64, v: f64| -> Option<(f64, f64, Pnt, Pnt)> {
        let d1 = s_param.d1(u, v).ok()?;
        let n = d1.d1u.crossed(&d1.d1v).normalized().ok()?.scaled(n_param_sign);
        let c = d1.p.translated(&n.scaled(s_side * r));
        let f1 = match s_elim {
            Surface::Sphere(sph) => {
                let o = *sph.position().location();
                c.square_distance(&o) - r_eff * r_eff
            }
            Surface::Cylinder(cyl) => {
                let o = *cyl.position().location();
                let ax = Vec3::from_dir(cyl.position().direction());
                let vc = Vec3::from_points(&o, &c);
                let perp = vc.subtracted(&ax.scaled(vc.dot(&ax)));
                perp.square_magnitude() - r_eff * r_eff
            }
            _ => return None,
        };
        let f2 = Vec3::from_points(e_pt, &c).dot(nplan);
        Some((f1, f2, c, d1.p))
    };

    let (mut u, mut v) = seed;
    let h = 1e-7;
    for _ in 0..45 {
        let Some((f1, f2, c, p_param)) = eval_f(u, v) else {
            return Err(Error::NotDone("2x2 rolling-ball eval failed"));
        };
        let err = f1.abs() / (2.0 * r_eff.abs().max(1.0)) + f2.abs();
        if err < 1e-12 * r.max(1.0) {
            let p_elim = match s_elim {
                Surface::Sphere(sph) => {
                    let o = *sph.position().location();
                    let dir = Vec3::from_points(&o, &c).normalized()?;
                    o.translated(&dir.scaled(sph.radius()))
                }
                Surface::Cylinder(cyl) => {
                    let o = *cyl.position().location();
                    let ax = Vec3::from_dir(cyl.position().direction());
                    let vc = Vec3::from_points(&o, &c);
                    let z = vc.dot(&ax);
                    let rad = vc.subtracted(&ax.scaled(z)).normalized()?;
                    o.translated(&ax.scaled(z)).translated(&rad.scaled(cyl.radius()))
                }
                _ => return Err(Error::NotImplemented("unsupported elim surface")),
            };
            return Ok((c, p_param, p_elim, (u, v)));
        }
        let (Some((f1up, f2up, _, _)), Some((f1um, f2um, _, _))) =
            (eval_f(u + h, v), eval_f(u - h, v))
        else {
            break;
        };
        let (Some((f1vp, f2vp, _, _)), Some((f1vm, f2vm, _, _))) =
            (eval_f(u, v + h), eval_f(u, v - h))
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
            if let Some((nf1, nf2, _, _)) = eval_f(un, vn) {
                let ne = nf1.abs() / (2.0 * r_eff.abs().max(1.0)) + nf2.abs();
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
    let Some((f1, f2, c, p_param)) = eval_f(u, v) else {
        return Err(Error::NotDone("2x2 rolling-ball eval failed"));
    };
    let err = f1.abs() / (2.0 * r_eff.abs().max(1.0)) + f2.abs();
    if err < 1e-8 * r.max(1.0) {
        let p_elim = match s_elim {
            Surface::Sphere(sph) => {
                let o = *sph.position().location();
                let dir = Vec3::from_points(&o, &c).normalized()?;
                o.translated(&dir.scaled(sph.radius()))
            }
            Surface::Cylinder(cyl) => {
                let o = *cyl.position().location();
                let ax = Vec3::from_dir(cyl.position().direction());
                let vc = Vec3::from_points(&o, &c);
                let z = vc.dot(&ax);
                let rad = vc.subtracted(&ax.scaled(z)).normalized()?;
                o.translated(&ax.scaled(z)).translated(&rad.scaled(cyl.radius()))
            }
            _ => return Err(Error::NotImplemented("unsupported elim surface")),
        };
        Ok((c, p_param, p_elim, (u, v)))
    } else {
        Err(Error::NotDone("2x2 rolling-ball solver did not converge"))
    }
}

/// Surface frame `(origin, axis_dir, x_dir_at_u0, y_dir_at_u_pi_over_2)` for
/// `Cylinder`, `Cone`, or `Revolution`.
fn wrap_surface_frame(surf: &Surface) -> Option<(Pnt, Vec3, Vec3, Vec3)> {
    match surf {
        Surface::Cylinder(c) => {
            let pos = c.position();
            let ax = Vec3::from_dir(pos.direction());
            let x = Vec3::from_dir(pos.x_direction());
            let y = ax.crossed(&x).normalized().ok()?;
            Some((*pos.location(), ax, x, y))
        }
        Surface::Cone(c) => {
            let pos = c.position();
            let ax = Vec3::from_dir(pos.direction());
            let x = Vec3::from_dir(pos.x_direction());
            let y = ax.crossed(&x).normalized().ok()?;
            Some((*pos.location(), ax, x, y))
        }
        Surface::Revolution(r) => {
            let o = *r.location();
            let ax = Vec3::from_dir(r.direction());
            let (v0, v1) = (
                r.basis_curve().first_parameter(),
                r.basis_curve().last_parameter(),
            );
            let vm = if v0.is_finite() && v1.is_finite() {
                0.5 * (v0 + v1)
            } else {
                0.0
            };
            let p0 = r.d0(0.0, vm).ok()?;
            let dv = Vec3::from_points(&o, &p0);
            let x = dv.subtracted(&ax.scaled(dv.dot(&ax))).normalized().ok()?;
            let y = ax.crossed(&x).normalized().ok()?;
            Some((o, ax, x, y))
        }
        _ => None,
    }
}

/// Attach a smooth unwrapped 2D UV pcurve on `face` (underlying surface `surf`) for `edge`,
/// starting its periodic U-branch near `u_start_hint` and unwrapping continuously!
fn attach_unwrapped_pcurve_on_face(
    bb: &BRepBuilder,
    edge: &Edge,
    face: &Face,
    surf: &Surface,
    u_start_hint: Option<f64>,
    v_start_hint: Option<f64>,
) -> Result<(Pnt2d, Pnt2d)> {
    let (Some(c3), t0, t1) = brep_tool::curve_transformed(edge)? else {
        return Err(Error::Construction("missing 3D curve for UV pcurve"));
    };
    let n_st = 64usize;
    let u_per = matches!(
        surf,
        Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
            | Surface::Revolution(_)
    );
    let v_per = matches!(surf, Surface::Torus(_));

    let mut uvs = Vec::with_capacity(n_st + 1);
    let mut prev_u = u_start_hint;
    let mut prev_v = v_start_hint;
    for i in 0..=n_st {
        let t = t0 + (t1 - t0) * (i as f64 / n_st as f64);
        let p = c3.d0(t)?;
        let (mut u, mut v) = project_pnt_on_surface(surf, None, None, None, &p)
            .ok_or(Error::NotDone("UV projection failed on retrimmed face"))?;
        if u_per {
            if let Some(pu) = prev_u {
                while u - pu > PI {
                    u -= TAU;
                }
                while u - pu < -PI {
                    u += TAU;
                }
            }
        }
        if v_per {
            if let Some(pv) = prev_v {
                while v - pv > PI {
                    v -= TAU;
                }
                while v - pv < -PI {
                    v += TAU;
                }
            }
        }
        prev_u = Some(u);
        prev_v = Some(v);
        uvs.push(Pnt2d::new(u, v));
    }

    // Reparameterize knots to exact `[t0, t1]`!
    let xs: Vec<f64> = uvs.iter().map(|p| p.x()).collect();
    let ys: Vec<f64> = uvs.iter().map(|p| p.y()).collect();
    let px = interp_clamped_cubic_1d(&xs);
    let py = interp_clamped_cubic_1d(&ys);
    let poles: Vec<Pnt2d> = px
        .into_iter()
        .zip(py)
        .map(|(x, y)| Pnt2d::new(x, y))
        .collect();
    let knots: Vec<f64> = (0..=n_st)
        .map(|i| t0 + (t1 - t0) * (i as f64 / n_st as f64))
        .collect();
    let mut mults = vec![1i32; n_st + 1];
    mults[0] = 4;
    mults[n_st] = 4;
    let pc = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
        poles, knots, mults, 3, false,
    )?));

    // Check max 3D deviation for edge tolerance safety.
    let mut max_dev = TOL;
    for i in 0..=32 {
        let t = t0 + (t1 - t0) * (i as f64 / 32.0);
        if let (Ok(p3), Ok(uv)) = (c3.d0(t), pc.d0(t)) {
            if let Ok(ps) = surf.d0(uv.x(), uv.y()) {
                max_dev = max_dev.max(p3.distance(&ps) * 1.1);
            }
        }
    }
    bb.update_edge_pcurve_face(edge, Some(pc), face, max_dev)?;
    bb.range_face(edge, face, t0, t1)?;
    bb.same_parameter(edge, true)?;
    bb.same_range(edge, true)?;
    Ok((uvs[0], uvs[n_st]))
}

fn wire_uv_signed_area(edges: &[Edge], face: &Face) -> f64 {
    let mut area = 0.0;
    for e in edges {
        let (pc_opt, t0, t1, _) = brep_tool::curve_on_surface(e, face);
        let Some(pc) = pc_opt else { continue };
        let rev = e.as_shape().orientation() == Orientation::Reversed;
        let ns = 32usize;
        let mut prev: Option<Pnt2d> = None;
        for i in 0..=ns {
            let frac = i as f64 / ns as f64;
            let t = if rev { t1 - (t1 - t0) * frac } else { t0 + (t1 - t0) * frac };
            if let Ok(uv) = pc.d0(t) {
                if let Some(p) = prev {
                    area += p.x() * uv.y() - uv.x() * p.y();
                }
                prev = Some(uv);
            }
        }
    }
    0.5 * area
}

fn build_closed_loop_direct_blend(
    solid: &Shape,
    raw_edges: &[Edge],
    op: ClosedDirectOp,
    ref_face: Option<&Face>,
) -> Result<Shape> {
    if raw_edges.is_empty() {
        return Err(Error::NotImplemented("empty edge list"));
    }
    let vol_sign = if shape_volume(solid) >= 0.0 { 1.0 } else { -1.0 };
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(solid, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    // Order `raw_edges` into a single closed loop `(edge, reversed)`.
    let mut chain: Vec<(Edge, bool)> = Vec::with_capacity(raw_edges.len());
    if raw_edges.len() == 1 {
        let (pa, pb) = edge_end_points(&raw_edges[0], false)?;
        if pa.distance(&pb) > 1e-4 {
            return Err(Error::NotImplemented("not a closed loop"));
        }
        chain.push((raw_edges[0].clone(), false));
    } else {
        let mut used = vec![false; raw_edges.len()];
        used[0] = true;
        chain.push((raw_edges[0].clone(), false));
        let (p_start, mut p_cur) = edge_end_points(&raw_edges[0], false)?;
        for _ in 1..raw_edges.len() {
            let mut next = None;
            for j in 0..raw_edges.len() {
                if used[j] {
                    continue;
                }
                let (qa, qb) = edge_end_points(&raw_edges[j], false)?;
                if qa.distance(&p_cur) < 1e-4 {
                    next = Some((j, false, qb));
                    break;
                } else if qb.distance(&p_cur) < 1e-4 {
                    next = Some((j, true, qa));
                    break;
                }
            }
            let Some((j, rev, p_next)) = next else {
                return Err(Error::NotImplemented("edges not closed chain"));
            };
            used[j] = true;
            chain.push((raw_edges[j].clone(), rev));
            p_cur = p_next;
        }
        if p_cur.distance(&p_start) > 1e-4 {
            return Err(Error::NotImplemented("chain not closed"));
        }
    }

    // Verify all edges in `chain` share the EXACT same two single faces `(fa, fb)`, where one is
    // `Sphere | Torus` (`f_hole`) and the other is `Cylinder | Cone | Revolution` (`f_wrap`)!
    let idx0 = ef.find_index(chain[0].0.as_shape());
    if idx0 == 0 {
        return Err(Error::NoSuchObject("edge not in solid"));
    }
    let adj0 = ef.find_from_index(idx0);
    if adj0.len() != 2 || adj0[0].is_same(&adj0[1]) {
        return Err(Error::NotImplemented("edge does not have 2 distinct faces"));
    }
    let fa = to_face(&adj0[0])?;
    let fb = to_face(&adj0[1])?;
    for (e, _) in &chain[1..] {
        let idx = ef.find_index(e.as_shape());
        if idx == 0 {
            return Err(Error::NoSuchObject("edge not in solid"));
        }
        let adj = ef.find_from_index(idx);
        if adj.len() != 2 {
            return Err(Error::NotImplemented("edge does not have 2 faces"));
        }
        let ok = (adj[0].is_same(fa.as_shape()) && adj[1].is_same(fb.as_shape()))
            || (adj[1].is_same(fa.as_shape()) && adj[0].is_same(fb.as_shape()));
        if !ok {
            return Err(Error::NotImplemented("closed loop spans >2 faces"));
        }
    }

    let sa = face_surface_world(&fa).ok_or(Error::Construction("missing sa"))?;
    let sb = face_surface_world(&fb).ok_or(Error::Construction("missing sb"))?;
    let is_hole_surf = |s: &Surface| matches!(s, Surface::Sphere(_) | Surface::Torus(_));
    let is_wrap_surf =
        |s: &Surface| matches!(s, Surface::Cylinder(_) | Surface::Cone(_) | Surface::Revolution(_));

    let (f_hole, s_hole, f_wrap, s_wrap) =
        if is_hole_surf(sa.as_ref()) && is_wrap_surf(sb.as_ref()) {
            (fa, sa, fb, sb)
        } else if is_hole_surf(sb.as_ref()) && is_wrap_surf(sa.as_ref()) {
            (fb, sb, fa, sa)
        } else {
            return Err(Error::NotImplemented(
                "direct closed loop requires (Sphere|Torus, Cylinder|Cone|Revolution)",
            ));
        };

    let (wrap_o, _wrap_ax, wrap_x, wrap_y) = wrap_surface_frame(s_wrap.as_ref())
        .ok_or(Error::NotImplemented("missing wrap surface frame"))?;

    // Collect ALL existing seam edges on `f_wrap` (0, 1, or 2+ if a hole splits the seam).
    let f_wrap_fwd = f_wrap.oriented(Orientation::Forward);
    let mut wrap_seam_edges: Vec<Edge> = Vec::new();
    let mut ex_ws = Explorer::find(f_wrap_fwd.as_shape(), ShapeEnum::Edge);
    while ex_ws.more() {
        let e = Edge::from_shape_unchecked(ex_ws.current().clone());
        ex_ws.next();
        if !brep_tool::degenerated(&e)
            && !chain.iter().any(|(ce, _)| ce.as_shape().is_same(e.as_shape()))
            && brep_tool::is_closed_on_face(&e, &f_wrap_fwd)
            && !wrap_seam_edges.iter().any(|x| x.as_shape().is_same(e.as_shape()))
        {
            wrap_seam_edges.push(e);
        }
    }

    // Sample the loop around `f_wrap` and compute azimuthal winding (`±2π` for wrapping loops,
    // `0` for hole-on-hole loops)!
    let n_sample_raw = 192usize;
    let per_seg = (n_sample_raw / chain.len()).max(48);
    let n_total = per_seg * chain.len();

    let mut raw_e_pts = Vec::with_capacity(n_total);
    let mut raw_e_tans = Vec::with_capacity(n_total);
    let mut raw_e_edges = Vec::with_capacity(n_total);
    let mut raw_e_ts = Vec::with_capacity(n_total);
    let mut total_dphi = 0.0f64;
    let mut prev_phi: Option<f64> = None;

    for (edge, rev) in &chain {
        let (Some(c3), t0, t1) = brep_tool::curve_transformed(edge)? else {
            return Err(Error::Construction("missing curve on chain edge"));
        };
        for j in 0..per_seg {
            let frac = j as f64 / per_seg as f64;
            let t = if *rev {
                t1 - (t1 - t0) * frac
            } else {
                t0 + (t1 - t0) * frac
            };
            let d1 = c3.d1(t)?;
            let tang = d1.d1.normalized()?.scaled(if *rev { -1.0 } else { 1.0 });
            let vp = Vec3::from_points(&wrap_o, &d1.p);
            let phi = vp.dot(&wrap_y).atan2(vp.dot(&wrap_x));
            if let Some(pp) = prev_phi {
                let mut dp = phi - pp;
                while dp > PI {
                    dp -= TAU;
                }
                while dp < -PI {
                    dp += TAU;
                }
                total_dphi += dp;
            }
            prev_phi = Some(phi);
            raw_e_pts.push(d1.p);
            raw_e_tans.push(tang);
            raw_e_edges.push(edge.clone());
            raw_e_ts.push(t);
        }
    }
    // Close winding back to sample 0.
    if let (Some(pp), Some(p0)) = (prev_phi, raw_e_pts.first()) {
        let vp = Vec3::from_points(&wrap_o, p0);
        let phi0 = vp.dot(&wrap_y).atan2(vp.dot(&wrap_x));
        let mut dp = phi0 - pp;
        while dp > PI {
            dp -= TAU;
        }
        while dp < -PI {
            dp += TAU;
        }
        total_dphi += dp;
    }
    let wraps_axis = (total_dphi.abs() - TAU).abs() <= 0.25;
    let is_hole_on_wrap = total_dphi.abs() <= 0.25;
    if !wraps_axis && !is_hole_on_wrap {
        return Err(Error::NotImplemented("unexpected azimuthal winding around wrap surface"));
    }

    // For wrapping loops, ensure increasing `u` direction (`+2π`) around `wrap_ax`!
    if wraps_axis && total_dphi < 0.0 {
        raw_e_pts.reverse();
        raw_e_tans.reverse();
        for t in &mut raw_e_tans {
            *t = t.reversed();
        }
        raw_e_edges.reverse();
        raw_e_ts.reverse();
    }

    // Orient outward normals and inward tangents + classify convexity using `SolidClassifier`!
    let mut clf = SolidClassifier::new(solid).map_err(|e| Error::Message(e.to_string()))?;
    let n_hole_sign = vol_sign
        * if f_hole.as_shape().orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
    let n_wrap_sign = vol_sign
        * if f_wrap.as_shape().orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };

    let op_scale = match op {
        ClosedDirectOp::Fillet(r) => r,
        ClosedDirectOp::Chamfer(d1, d2) => d1.min(d2),
    };
    let probe_eps = (op_scale * 0.08).clamp(1e-4, 0.05);

    let find_w_sign = |face: &Face,
                       surf: &Surface,
                       n_sign: f64,
                       clf: &mut SolidClassifier|
     -> Result<(f64, Vec3, Vec3)> {
        let p = &raw_e_pts[0];
        let tang = &raw_e_tans[0];
        let uv = project_pnt_on_surface(
            surf,
            Some(face),
            Some(&raw_e_edges[0]),
            Some(raw_e_ts[0]),
            p,
        )
        .ok_or(Error::NotDone("proj"))?;
        let n_out = surface_outward_normal(surf, uv.0, uv.1, n_sign).ok_or(Error::NotDone("n"))?;
        let w_base = n_out.crossed(tang).normalized()?;
        for &sc in &[1.0, 2.0, 0.5, 4.0] {
            let e = probe_eps * sc;
            let pos_ok = classify_pnt(
                clf,
                &p.translated(&w_base.scaled(e)).translated(&n_out.scaled(-0.35 * e)),
            ) == State::In
                && classify_pnt(
                    clf,
                    &p.translated(&w_base.scaled(e)).translated(&n_out.scaled(0.35 * e)),
                ) == State::Out;
            let neg_ok = classify_pnt(
                clf,
                &p.translated(&w_base.scaled(-e)).translated(&n_out.scaled(-0.35 * e)),
            ) == State::In
                && classify_pnt(
                    clf,
                    &p.translated(&w_base.scaled(-e)).translated(&n_out.scaled(0.35 * e)),
                ) == State::Out;
            if pos_ok && !neg_ok {
                return Ok((1.0, n_out, w_base));
            } else if neg_ok && !pos_ok {
                return Ok((-1.0, n_out, w_base.reversed()));
            }
        }
        Err(Error::NotDone("could not orient inward face tangent"))
    };

    let (w_hole_sign, n_hole_0, w_hole_0) =
        find_w_sign(&f_hole, s_hole.as_ref(), n_hole_sign, &mut clf)?;
    let (w_wrap_sign, n_wrap_0, w_wrap_0) =
        find_w_sign(&f_wrap, s_wrap.as_ref(), n_wrap_sign, &mut clf)?;

    let probe_cvx = raw_e_pts[0]
        .translated(&w_hole_0.scaled(probe_eps))
        .translated(&w_wrap_0.scaled(probe_eps));
    let is_convex = match classify_pnt(&mut clf, &probe_cvx) {
        State::In => true,
        State::Out => false,
        _ => w_hole_0.dot(&n_wrap_0) < 0.0,
    };

    // Solve all `n_total` stations `(P_wrap_i, P_hole_i)` (+ `(Apex_i, w_i)` for fillet)!
    let mut p_wrap_raw = Vec::with_capacity(n_total);
    let mut p_hole_raw = Vec::with_capacity(n_total);
    let mut apex_raw: Vec<(Pnt, f64)> = Vec::new();

    match op {
        ClosedDirectOp::Chamfer(d_ref, d_other) => {
            let (d_hole, d_wrap) = if let Some(rf) = ref_face {
                if rf.as_shape().is_same(f_wrap.as_shape()) {
                    (d_other, d_ref)
                } else {
                    (d_ref, d_other)
                }
            } else {
                (d_ref, d_other)
            };
            for i in 0..n_total {
                let p = &raw_e_pts[i];
                let tang = &raw_e_tans[i];
                let uvh = project_pnt_on_surface(
                    s_hole.as_ref(),
                    Some(&f_hole),
                    Some(&raw_e_edges[i]),
                    Some(raw_e_ts[i]),
                    p,
                )
                .ok_or(Error::NotDone("proj hole"))?;
                let uvw = project_pnt_on_surface(
                    s_wrap.as_ref(),
                    Some(&f_wrap),
                    Some(&raw_e_edges[i]),
                    Some(raw_e_ts[i]),
                    p,
                )
                .ok_or(Error::NotDone("proj wrap"))?;
                let nh = surface_outward_normal(s_hole.as_ref(), uvh.0, uvh.1, n_hole_sign)
                    .ok_or(Error::NotDone("nh"))?;
                let nw = surface_outward_normal(s_wrap.as_ref(), uvw.0, uvw.1, n_wrap_sign)
                    .ok_or(Error::NotDone("nw"))?;
                let wh = nh.crossed(tang).normalized()?.scaled(w_hole_sign);
                let ww = nw.crossed(tang).normalized()?.scaled(w_wrap_sign);
                let ph = solve_exact_chord_any_surface(
                    s_hole.as_ref(),
                    Some(&f_hole),
                    Some(&raw_e_edges[i]),
                    Some(raw_e_ts[i]),
                    p,
                    tang,
                    &wh,
                    d_hole,
                )?;
                let pw = solve_exact_chord_any_surface(
                    s_wrap.as_ref(),
                    Some(&f_wrap),
                    Some(&raw_e_edges[i]),
                    Some(raw_e_ts[i]),
                    p,
                    tang,
                    &ww,
                    d_wrap,
                )?;
                p_hole_raw.push(ph);
                p_wrap_raw.push(pw);
            }
        }
        ClosedDirectOp::Fillet(r) => {
            let s_side = if is_convex { -1.0 } else { 1.0 };
            // Decide which surface is eliminated analytically (`Sphere` if present, else `Cylinder`).
            let elim_is_hole = matches!(s_hole.as_ref(), Surface::Sphere(_));
            let r_eff = if elim_is_hole {
                let Surface::Sphere(sph) = s_hole.as_ref() else {
                    unreachable!()
                };
                let rad_dir = Vec3::from_points(sph.position().location(), &raw_e_pts[0]).normalized()?;
                let out_sgn = if n_hole_0.dot(&rad_dir) >= 0.0 { 1.0 } else { -1.0 };
                sph.radius() + s_side * out_sgn * r
            } else {
                let Surface::Cylinder(cyl) = s_wrap.as_ref() else {
                    return Err(Error::NotImplemented(
                        "closed direct fillet requires Sphere or Cylinder",
                    ));
                };
                let o = *cyl.position().location();
                let ax = Vec3::from_dir(cyl.position().direction());
                let ve = Vec3::from_points(&o, &raw_e_pts[0]);
                let rad_dir = ve.subtracted(&ax.scaled(ve.dot(&ax))).normalized()?;
                let out_sgn = if n_wrap_0.dot(&rad_dir) >= 0.0 { 1.0 } else { -1.0 };
                cyl.radius() + s_side * out_sgn * r
            };
            if r_eff <= 1e-6 {
                return Err(Error::RadiusTooBig("fillet radius exceeds surface radius"));
            }

            let mut prev_uv: Option<(f64, f64)> = None;
            for i in 0..n_total {
                let p = &raw_e_pts[i];
                let tang = &raw_e_tans[i];
                let seed = if let Some(pu) = prev_uv {
                    pu
                } else if elim_is_hole {
                    let uvw = project_pnt_on_surface(
                        s_wrap.as_ref(),
                        Some(&f_wrap),
                        Some(&raw_e_edges[i]),
                        Some(raw_e_ts[i]),
                        p,
                    )
                    .ok_or(Error::NotDone("seed wrap"))?;
                    // Nudge seed slightly along w_wrap_0 into f_wrap!
                    let p_nudge = p.translated(&w_wrap_0.scaled(r * 0.5));
                    project_pnt_on_surface(s_wrap.as_ref(), None, None, None, &p_nudge)
                        .unwrap_or(uvw)
                } else {
                    let uvh = project_pnt_on_surface(
                        s_hole.as_ref(),
                        Some(&f_hole),
                        Some(&raw_e_edges[i]),
                        Some(raw_e_ts[i]),
                        p,
                    )
                    .ok_or(Error::NotDone("seed hole"))?;
                    let p_nudge = p.translated(&w_hole_0.scaled(r * 0.5));
                    project_pnt_on_surface(s_hole.as_ref(), None, None, None, &p_nudge)
                        .unwrap_or(uvh)
                };

                let (c, p_wrap, p_hole, uv_sol) = if elim_is_hole {
                    let (c, pw, ph, uv) = solve_rolling_ball_2x2_analytic(
                        s_wrap.as_ref(),
                        n_wrap_sign,
                        s_hole.as_ref(),
                        r_eff,
                        s_side,
                        r,
                        p,
                        tang,
                        seed,
                    )?;
                    (c, pw, ph, uv)
                } else {
                    let (c, ph, pw, uv) = solve_rolling_ball_2x2_analytic(
                        s_hole.as_ref(),
                        n_hole_sign,
                        s_wrap.as_ref(),
                        r_eff,
                        s_side,
                        r,
                        p,
                        tang,
                        seed,
                    )?;
                    (c, pw, ph, uv)
                };
                prev_uv = Some(uv_sol);
                let d1 = Vec3::from_points(&c, &p_wrap).normalized()?;
                let d2 = Vec3::from_points(&c, &p_hole).normalized()?;
                let cos_th = d1.dot(&d2).clamp(-1.0, 1.0);
                let half_cos = (0.5 * (1.0 + cos_th)).max(0.0).sqrt();
                if half_cos < 1e-4 {
                    return Err(Error::Construction("degenerate 180-deg closed fillet arc"));
                }
                let bis = d1.added(&d2).normalized()?;
                let apex = c.translated(&bis.scaled(r / half_cos));
                p_wrap_raw.push(p_wrap);
                p_hole_raw.push(p_hole);
                apex_raw.push((apex, half_cos));
            }
        }
    }

    // Fit periodic cubic B-spline poles for `P_wrap` and `P_hole` (and homogeneous apex/weight for fillet).
    let fit_per_pnt = |pts: &[Pnt]| -> Vec<Pnt> {
        let px = solve_periodic_cubic_1d(&pts.iter().map(|p| p.x()).collect::<Vec<_>>());
        let py = solve_periodic_cubic_1d(&pts.iter().map(|p| p.y()).collect::<Vec<_>>());
        let pz = solve_periodic_cubic_1d(&pts.iter().map(|p| p.z()).collect::<Vec<_>>());
        px.into_iter()
            .zip(py)
            .zip(pz)
            .map(|((x, y), z)| Pnt::new(x, y, z))
            .collect()
    };
    let poles_wrap = fit_per_pnt(&p_wrap_raw);
    let poles_hole = fit_per_pnt(&p_hole_raw);

    // Find ALL continuous parameters `s in [0, n_total)` where `C_wrap(s)` crosses
    // `f_wrap`'s seam half-plane `(P - wrap_o) · wrap_y == 0 && (P - wrap_o) · wrap_x > 0`!
    let seam_y = |s: f64| -> (f64, f64) {
        let p = eval_periodic_cubic_pnt(&poles_wrap, s);
        let vp = Vec3::from_points(&wrap_o, &p);
        (vp.dot(&wrap_y), vp.dot(&wrap_x))
    };
    let mut s_crossings: Vec<f64> = Vec::new();
    for i in 0..n_total {
        let s0 = i as f64;
        let s1 = (i + 1) as f64;
        let (y0, x0) = seam_y(s0);
        let (y1, x1) = seam_y(s1);
        if x0 > 0.0 && x1 > 0.0 && ((y0 <= 0.0 && y1 >= 0.0) || (y0 >= 0.0 && y1 <= 0.0)) {
            let (mut lo, mut hi, mut ylo) = (s0, s1, y0);
            for _ in 0..70 {
                let mid = 0.5 * (lo + hi);
                let (ym, _) = seam_y(mid);
                if ym.abs() < 1e-14 || (hi - lo) < 1e-14 {
                    lo = mid;
                    hi = mid;
                    break;
                }
                if ym * ylo > 0.0 {
                    lo = mid;
                    ylo = ym;
                } else {
                    hi = mid;
                }
            }
            let r_s = (0.5 * (lo + hi)).rem_euclid(n_total as f64);
            let dup = s_crossings.iter().any(|&ex| {
                let d = (r_s - ex).abs();
                d < 1e-3 || (n_total as f64 - d).abs() < 1e-3
            });
            if !dup {
                s_crossings.push(r_s);
            }
        }
    }
    s_crossings.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    let n_cross = s_crossings.len();
    let (s_a0, s_a1, s_b0, s_b1) = match n_cross {
        0 => (0.0, 0.5 * n_total as f64, 0.5 * n_total as f64, n_total as f64),
        1 => (
            s_crossings[0],
            s_crossings[0] + 0.5 * n_total as f64,
            s_crossings[0] + 0.5 * n_total as f64,
            s_crossings[0] + n_total as f64,
        ),
        2 => (
            s_crossings[0],
            s_crossings[1],
            s_crossings[1],
            s_crossings[0] + n_total as f64,
        ),
        _ => {
            return Err(Error::NotImplemented(
                "unexpected wrap seam crossing count",
            ));
        }
    };

    // Re-sample Arc A (`[s_a0 .. s_a1]`) and Arc B (`[s_b0 .. s_b1]`) with `half = 48` intervals each!
    let half = 48usize;
    let n_res = 2 * half;
    let (poles_hx, poles_hy, poles_hz, poles_hw) = if !apex_raw.is_empty() {
        (
            solve_periodic_cubic_1d(&apex_raw.iter().map(|(a, w)| a.x() * w).collect::<Vec<_>>()),
            solve_periodic_cubic_1d(&apex_raw.iter().map(|(a, w)| a.y() * w).collect::<Vec<_>>()),
            solve_periodic_cubic_1d(&apex_raw.iter().map(|(a, w)| a.z() * w).collect::<Vec<_>>()),
            solve_periodic_cubic_1d(&apex_raw.iter().map(|(_, w)| *w).collect::<Vec<_>>()),
        )
    } else {
        (Vec::new(), Vec::new(), Vec::new(), Vec::new())
    };

    let sample_arc = |sa: f64, sb: f64| -> (Vec<Pnt>, Vec<Pnt>, Vec<(Pnt, Pnt, Pnt, f64)>) {
        let mut pws = Vec::with_capacity(half + 1);
        let mut phs = Vec::with_capacity(half + 1);
        let mut trs = Vec::new();
        for i in 0..=half {
            let s = sa + (sb - sa) * (i as f64 / half as f64);
            let pw = eval_periodic_cubic_pnt(&poles_wrap, s);
            let ph = eval_periodic_cubic_pnt(&poles_hole, s);
            pws.push(pw);
            phs.push(ph);
            if !poles_hw.is_empty() {
                let w = eval_periodic_cubic_f64(&poles_hw, s);
                let ax = eval_periodic_cubic_f64(&poles_hx, s) / w;
                let ay = eval_periodic_cubic_f64(&poles_hy, s) / w;
                let az = eval_periodic_cubic_f64(&poles_hz, s) / w;
                trs.push((pw, Pnt::new(ax, ay, az), ph, w));
            }
        }
        (pws, phs, trs)
    };
    let (pw_a, ph_a, tr_a) = sample_arc(s_a0, s_a1);
    let (mut pw_b, mut ph_b, mut tr_b) = sample_arc(s_b0, s_b1);
    // Snap exact shared endpoints!
    pw_b[0] = pw_a[half];
    ph_b[0] = ph_a[half];
    pw_b[half] = pw_a[0];
    ph_b[half] = ph_a[0];
    if !tr_a.is_empty() {
        tr_b[0] = tr_a[half];
        tr_b[half] = tr_a[0];
    }

    let mut pw_aligned = Vec::with_capacity(n_res + 1);
    let mut ph_aligned = Vec::with_capacity(n_res + 1);
    pw_aligned.extend_from_slice(&pw_a[..half]);
    pw_aligned.extend_from_slice(&pw_b);
    ph_aligned.extend_from_slice(&ph_a[..half]);
    ph_aligned.extend_from_slice(&ph_b);

    // Build 2 blend surfaces (`surf_a` for Arc A, `surf_b` for Arc B) and their shared curves/verts!
    let (surf_a, surf_b) = if !tr_a.is_empty() {
        (
            build_exact_arc_triples_surface(&tr_a)?,
            build_exact_arc_triples_surface(&tr_b)?,
        )
    } else if n_cross != 2 {
        let pw_poles = fit_per_pnt(&pw_aligned[..n_res]);
        let ph_poles = fit_per_pnt(&ph_aligned[..n_res]);
        let cwa = periodic_half_clamped_curve(&pw_poles, 0, half)?;
        let cwb = periodic_half_clamped_curve(&pw_poles, half, half)?;
        let cha = periodic_half_clamped_curve(&ph_poles, 0, half)?;
        let chb = periodic_half_clamped_curve(&ph_poles, half, half)?;
        (
            build_ruled_bspline_surface(&cwa, &cha)?,
            build_ruled_bspline_surface(&cwb, &chb)?,
        )
    } else {
        let cwa = interp_bspline_curve3d(&pw_a)?;
        let cwb = interp_bspline_curve3d(&pw_b)?;
        let cha = interp_bspline_curve3d(&ph_a)?;
        let chb = interp_bspline_curve3d(&ph_b)?;
        (
            build_ruled_bspline_surface(&cwa, &cha)?,
            build_ruled_bspline_surface(&cwb, &chb)?,
        )
    };

    let (ua0, ua1, va0, va1) = surf_a.bounds();
    let (ub0, ub1, vb0, vb1) = surf_b.bounds();

    let v_w0 = MakeVertex::new(&pw_aligned[0]);
    let v_wh = MakeVertex::new(&pw_aligned[half]);
    let v_h0 = MakeVertex::new(&ph_aligned[0]);
    let v_hh = MakeVertex::new(&ph_aligned[half]);

    let e_wrap_a = MakeEdge::curve_vertices_params(
        &Arc::new(surf_a.v_iso(va0)?),
        &v_w0,
        &v_wh,
        ua0,
        ua1,
    )?
    .edge()?
    .clone();
    let e_wrap_b = MakeEdge::curve_vertices_params(
        &Arc::new(surf_b.v_iso(vb0)?),
        &v_wh,
        &v_w0,
        ub0,
        ub1,
    )?
    .edge()?
    .clone();
    let e_hole_a = MakeEdge::curve_vertices_params(
        &Arc::new(surf_a.v_iso(va1)?),
        &v_h0,
        &v_hh,
        ua0,
        ua1,
    )?
    .edge()?
    .clone();
    let e_hole_b = MakeEdge::curve_vertices_params(
        &Arc::new(surf_b.v_iso(vb1)?),
        &v_hh,
        &v_h0,
        ub0,
        ub1,
    )?
    .edge()?
    .clone();

    let e_sec_0 = MakeEdge::curve_vertices_params(
        &Arc::new(surf_a.u_iso(ua0)?),
        &v_w0,
        &v_h0,
        va0,
        va1,
    )?
    .edge()?
    .clone();
    let e_sec_h = MakeEdge::curve_vertices_params(
        &Arc::new(surf_a.u_iso(ua1)?),
        &v_wh,
        &v_hh,
        va0,
        va1,
    )?
    .edge()?
    .clone();

    let bb = BRepBuilder;
    let mk_blend_face = |surf: &BSplineSurface,
                         ew: &Edge,
                         eh: &Edge,
                         es0: &Edge,
                         es1: &Edge|
     -> Result<Face> {
        let (u0, u1, v0, v1) = surf.bounds();
        let hs: HSurface = Arc::new(Surface::BSpline(surf.clone()));
        let fb_fwd = bb.make_face(Some(hs), TOL);
        attach_line_pcurve(&bb, ew, &fb_fwd, Pnt2d::new(u0, v0), Pnt2d::new(u1, v0))?;
        attach_line_pcurve(&bb, eh, &fb_fwd, Pnt2d::new(u0, v1), Pnt2d::new(u1, v1))?;
        attach_line_pcurve(&bb, es0, &fb_fwd, Pnt2d::new(u0, v0), Pnt2d::new(u0, v1))?;
        attach_line_pcurve(&bb, es1, &fb_fwd, Pnt2d::new(u1, v0), Pnt2d::new(u1, v1))?;
        let mut mw = MakeWire::new();
        mw.add_edge(ew)?;
        mw.add_edge(es1)?;
        mw.add_edge(&Edge::from_shape_unchecked(eh.as_shape().reversed()))?;
        mw.add_edge(&Edge::from_shape_unchecked(es0.as_shape().reversed()))?;
        bb.add(fb_fwd.as_shape(), mw.wire()?.as_shape())?;

        // Check outward orientation at midpoint (u_mid, v_mid) against reference outward vector!
        let d1 = surf.d1(0.5 * (u0 + u1), 0.5 * (v0 + v1))?;
        let ng = d1.d1u.crossed(&d1.d1v).normalized()?;
        let pw_m = surf.d0(0.5 * (u0 + u1), v0)?;
        let ph_m = surf.d0(0.5 * (u0 + u1), v1)?;
        let uvw_m = project_pnt_on_surface(s_wrap.as_ref(), None, None, None, &pw_m)
            .ok_or(Error::NotDone("orient blend wrap"))?;
        let uvh_m = project_pnt_on_surface(s_hole.as_ref(), None, None, None, &ph_m)
            .ok_or(Error::NotDone("orient blend hole"))?;
        let nw_m = surface_outward_normal(s_wrap.as_ref(), uvw_m.0, uvw_m.1, n_wrap_sign)
            .ok_or(Error::NotDone("nw_m"))?;
        let nh_m = surface_outward_normal(s_hole.as_ref(), uvh_m.0, uvh_m.1, n_hole_sign)
            .ok_or(Error::NotDone("nh_m"))?;
        let ref_out = nw_m.added(&nh_m);
        Ok(if ng.dot(&ref_out) >= 0.0 {
            fb_fwd
        } else {
            Face::from_shape_unchecked(fb_fwd.as_shape().reversed())
        })
    };

    let f_blend_a = mk_blend_face(&surf_a, &e_wrap_a, &e_hole_a, &e_sec_0, &e_sec_h)?;
    let f_blend_b = mk_blend_face(&surf_b, &e_wrap_b, &e_hole_b, &e_sec_h, &e_sec_0)?;

    // ------------------------------------------------------------------------
    // Rebuild `f_wrap_new`: supports 0, 1, or 2 seam crossings on `f_wrap`!
    // ------------------------------------------------------------------------
    let dist_to_chain = |p: &Pnt| -> f64 {
        raw_e_pts
            .iter()
            .map(|q| p.distance(q))
            .fold(f64::INFINITY, f64::min)
    };
    let copy_edge_pcurves_wrap = |e: &Edge, dst: &Face| -> Result<()> {
        if brep_tool::is_closed_on_face(e, &f_wrap_fwd) {
            let ef = e.oriented(Orientation::Forward);
            let er = e.oriented(Orientation::Reversed);
            let (pc_f, t0, t1, _) = brep_tool::curve_on_surface(&ef, &f_wrap_fwd);
            let (pc_r, _, _, _) = brep_tool::curve_on_surface(&er, &f_wrap_fwd);
            if let (Some(c1), Some(c2)) = (pc_f, pc_r) {
                bb.update_edge_pcurves_face(&ef, Some(c1), Some(c2), dst, TOL)?;
                bb.range_face(&ef, dst, t0, t1)?;
            }
        } else {
            let (pc, t0, t1, _) = brep_tool::curve_on_surface(e, &f_wrap_fwd);
            if let Some(c) = pc {
                bb.update_edge_pcurve_face(e, Some(c), dst, TOL)?;
                bb.range_face(e, dst, t0, t1)?;
            }
        }
        Ok(())
    };

    let f_wrap_new_fwd = bb.make_face(Some(s_wrap.clone()), TOL);
    let mut trimmed_seams: Vec<(Edge, Edge)> = Vec::new();
    let mut a_is_pos_y = true;

    if n_cross == 0 {
        let vp0 = Vec3::from_points(&wrap_o, &pw_a[0]);
        let u0 = vp0.dot(&wrap_y).atan2(vp0.dot(&wrap_x)).rem_euclid(TAU);
        let (_, uv_wa_end) = attach_unwrapped_pcurve_on_face(
            &bb,
            &e_wrap_a,
            &f_wrap_new_fwd,
            s_wrap.as_ref(),
            Some(u0),
            None,
        )?;
        let _ = attach_unwrapped_pcurve_on_face(
            &bb,
            &e_wrap_b,
            &f_wrap_new_fwd,
            s_wrap.as_ref(),
            Some(uv_wa_end.x()),
            None,
        )?;
    } else if n_cross == 1 {
        let (_, uv_wa_end) = attach_unwrapped_pcurve_on_face(
            &bb,
            &e_wrap_a,
            &f_wrap_new_fwd,
            s_wrap.as_ref(),
            Some(0.0),
            None,
        )?;
        let _ = attach_unwrapped_pcurve_on_face(
            &bb,
            &e_wrap_b,
            &f_wrap_new_fwd,
            s_wrap.as_ref(),
            Some(uv_wa_end.x()),
            None,
        )?;
        for e_sm in &wrap_seam_edges {
            let (Some(c_sm), ts_a, ts_b) = brep_tool::curve_transformed(e_sm)? else {
                continue;
            };
            let (ps_a, ps_b) = (c_sm.value(ts_a)?, c_sm.value(ts_b)?);
            let da = dist_to_chain(&ps_a);
            let db = dist_to_chain(&ps_b);
            if da.min(db) > 1e-2 {
                continue;
            }
            let t_cut = project_pnt_on_edge_curve(e_sm, &pw_a[0])
                .ok_or(Error::Construction("failed to project seam contact on wrap seam edge"))?;
            let (vs0_raw, vs1_raw) = top_exp::vertices(e_sm, false);
            let vs0 = if vs0_raw.as_shape().is_null() { MakeVertex::new(&ps_a) } else { vs0_raw };
            let vs1 = if vs1_raw.as_shape().is_null() { MakeVertex::new(&ps_b) } else { vs1_raw };
            let (s_nt0, s_nt1, s_nv0, s_nv1) = if da <= db {
                (t_cut, ts_b, v_w0.clone(), vs1)
            } else {
                (ts_a, t_cut, vs0, v_w0.clone())
            };
            let d_cut = c_sm.value(t_cut)?.distance(&pw_a[0]);
            if d_cut > TOL && d_cut < 1e-4 {
                bb.update_vertex_tol(&v_w0, d_cut * 1.2)?;
            }
            let e_sm_new = MakeEdge::curve_vertices_params(&c_sm, &s_nv0, &s_nv1, s_nt0, s_nt1)?
                .edge()
                .map_err(|e| {
                    Error::Message(format!(
                        "e_sm_new(1) edge() failed (t={s_nt0}..{s_nt1}, d_cut={d_cut:.3e}): {e}"
                    ))
                })?
                .clone();
            let (sr0, sr1) = brep_tool::range(&e_sm_new);
            let (pc_f, _, _, _) = brep_tool::curve_on_surface(&e_sm.oriented(Orientation::Forward), &f_wrap_fwd);
            let (pc_r, _, _, _) = brep_tool::curve_on_surface(&e_sm.oriented(Orientation::Reversed), &f_wrap_fwd);
            let (Some(c1), Some(c2)) = (pc_f, pc_r) else {
                return Err(Error::Construction("missing seam pcurves on wrap face"));
            };
            bb.update_edge_pcurves_face(&e_sm_new, Some(c1), Some(c2), &f_wrap_new_fwd, TOL)?;
            bb.range_face(&e_sm_new, &f_wrap_new_fwd, sr0, sr1)?;
            bb.same_parameter(&e_sm_new, true)?;
            bb.same_range(&e_sm_new, true)?;
            trimmed_seams.push((e_sm.clone(), e_sm_new));
        }
        if trimmed_seams.is_empty() {
            return Err(Error::NotImplemented("wrap face missing seam edge touching 2pi loop"));
        }
    } else {
        // n_cross == 2: hole straddles `u = 0 / 2pi`!
        let (ya_mid, _) = seam_y(0.5 * (s_a0 + s_a1));
        a_is_pos_y = ya_mid >= 0.0;
        let u_hint_a = if a_is_pos_y { 0.0 } else { TAU };
        let u_hint_b = if a_is_pos_y { TAU } else { 0.0 };
        let _ = attach_unwrapped_pcurve_on_face(
            &bb,
            &e_wrap_a,
            &f_wrap_new_fwd,
            s_wrap.as_ref(),
            Some(u_hint_a),
            None,
        )?;
        let _ = attach_unwrapped_pcurve_on_face(
            &bb,
            &e_wrap_b,
            &f_wrap_new_fwd,
            s_wrap.as_ref(),
            Some(u_hint_b),
            None,
        )?;
        for e_sm in &wrap_seam_edges {
            let (Some(c_sm), ts_a, ts_b) = brep_tool::curve_transformed(e_sm)? else {
                continue;
            };
            let (ps_a, ps_b) = (c_sm.value(ts_a)?, c_sm.value(ts_b)?);
            let cut_a = dist_to_chain(&ps_a) < 1e-2;
            let cut_b = dist_to_chain(&ps_b) < 1e-2;
            if !cut_a && !cut_b {
                continue;
            }
            let (vs0_raw, vs1_raw) = top_exp::vertices(e_sm, false);
            let mut s_nt0 = ts_a;
            let mut s_nt1 = ts_b;
            let mut s_nv0 = if vs0_raw.as_shape().is_null() { MakeVertex::new(&ps_a) } else { vs0_raw };
            let mut s_nv1 = if vs1_raw.as_shape().is_null() { MakeVertex::new(&ps_b) } else { vs1_raw };
            if cut_a {
                let (p_tgt, v_tgt) = if ps_a.distance(&pw_a[0]) <= ps_a.distance(&pw_a[half]) {
                    (&pw_a[0], &v_w0)
                } else {
                    (&pw_a[half], &v_wh)
                };
                s_nt0 = project_pnt_on_edge_curve(e_sm, p_tgt)
                    .ok_or(Error::Construction("failed to project seam contact A"))?;
                s_nv0 = v_tgt.clone();
            }
            if cut_b {
                let (p_tgt, v_tgt) = if ps_b.distance(&pw_a[0]) <= ps_b.distance(&pw_a[half]) {
                    (&pw_a[0], &v_w0)
                } else {
                    (&pw_a[half], &v_wh)
                };
                s_nt1 = project_pnt_on_edge_curve(e_sm, p_tgt)
                    .ok_or(Error::Construction("failed to project seam contact B"))?;
                s_nv1 = v_tgt.clone();
            }
            if cut_a {
                let da = c_sm.value(s_nt0)?.distance(&brep_tool::pnt(&s_nv0));
                if da > TOL && da < 1e-4 {
                    bb.update_vertex_tol(&s_nv0, da * 1.2)?;
                }
            }
            if cut_b {
                let db = c_sm.value(s_nt1)?.distance(&brep_tool::pnt(&s_nv1));
                if db > TOL && db < 1e-4 {
                    bb.update_vertex_tol(&s_nv1, db * 1.2)?;
                }
            }
            let e_sm_new = MakeEdge::curve_vertices_params(&c_sm, &s_nv0, &s_nv1, s_nt0, s_nt1)?
                .edge()
                .map_err(|e| {
                    Error::Message(format!("e_sm_new(2) edge() failed (t={s_nt0}..{s_nt1}): {e}"))
                })?
                .clone();
            let (sr0, sr1) = brep_tool::range(&e_sm_new);
            let (pc_f, _, _, _) = brep_tool::curve_on_surface(&e_sm.oriented(Orientation::Forward), &f_wrap_fwd);
            let (pc_r, _, _, _) = brep_tool::curve_on_surface(&e_sm.oriented(Orientation::Reversed), &f_wrap_fwd);
            let (Some(c1), Some(c2)) = (pc_f, pc_r) else {
                return Err(Error::Construction("missing seam pcurves on wrap face"));
            };
            bb.update_edge_pcurves_face(&e_sm_new, Some(c1), Some(c2), &f_wrap_new_fwd, TOL)?;
            bb.range_face(&e_sm_new, &f_wrap_new_fwd, sr0, sr1)?;
            bb.same_parameter(&e_sm_new, true)?;
            bb.same_range(&e_sm_new, true)?;
            trimmed_seams.push((e_sm.clone(), e_sm_new));
        }
    }

    // Reconstruct wires of `f_wrap_new_fwd`!
    let (w_outer, w_holes) = split_face_wires(&f_wrap_fwd);
    let is_in_chain = |e: &Edge| chain.iter().any(|(ce, _)| ce.as_shape().is_same(e.as_shape()));
    for w in std::iter::once(&w_outer).chain(w_holes.iter()) {
        let mut raw_w_edges: Vec<Edge> = Vec::new();
        let mut wx = WireExplorer::new(w).map_err(|e| Error::Message(e.to_string()))?;
        while wx.more() {
            raw_w_edges.push(wx.current().clone());
            let _ = wx.next();
        }
        let has_chain = raw_w_edges.iter().any(&is_in_chain);
        if !has_chain {
            for e in &raw_w_edges {
                copy_edge_pcurves_wrap(e, &f_wrap_new_fwd)?;
            }
            bb.add(f_wrap_new_fwd.as_shape(), w.as_shape())?;
            continue;
        }
        if n_cross == 0 {
            // Pure inner hole wire completely inside `(0, 2pi)`!
            let old_area = wire_uv_signed_area(&raw_w_edges, &f_wrap_fwd);
            let cand = vec![e_wrap_a.clone(), e_wrap_b.clone()];
            let new_area = wire_uv_signed_area(&cand, &f_wrap_new_fwd);
            let mut mw = MakeWire::new();
            if (old_area < 0.0 && new_area < 0.0) || (old_area >= 0.0 && new_area >= 0.0) {
                mw.add_edge(&e_wrap_a)?;
                mw.add_edge(&e_wrap_b)?;
            } else {
                mw.add_edge(&Edge::from_shape_unchecked(e_wrap_b.as_shape().reversed()))?;
                mw.add_edge(&Edge::from_shape_unchecked(e_wrap_a.as_shape().reversed()))?;
            }
            let mut nw = mw.wire()?.clone();
            if w.as_shape().orientation() == Orientation::Reversed {
                nw = Wire::from_shape_unchecked(nw.as_shape().reversed());
            }
            bb.add(f_wrap_new_fwd.as_shape(), nw.as_shape())?;
            continue;
        }

        // Rotate `raw_w_edges` so index 0 is NOT in `chain` (keeps every chain run contiguous!).
        if let Some(non_c) = raw_w_edges.iter().position(|e| !is_in_chain(e)) {
            raw_w_edges.rotate_left(non_c);
        }
        let mut new_w_edges: Vec<Edge> = Vec::new();
        let mut idx = 0usize;
        while idx < raw_w_edges.len() {
            if is_in_chain(&raw_w_edges[idx]) {
                let run_start = idx;
                while idx < raw_w_edges.len() && is_in_chain(&raw_w_edges[idx]) {
                    idx += 1;
                }
                let run = &raw_w_edges[run_start..idx];
                if n_cross == 1 {
                    let e_first = &run[0];
                    let (pc_opt, t0, t1, _) = brep_tool::curve_on_surface(e_first, &f_wrap_fwd);
                    let rev_e = e_first.as_shape().orientation() == Orientation::Reversed;
                    let u_inc = if let Some(pc) = pc_opt {
                        let (ua, ub) = (pc.d0(t0)?.x(), pc.d0(t1)?.x());
                        if rev_e { ua > ub } else { ub > ua }
                    } else {
                        true
                    };
                    if u_inc {
                        new_w_edges.push(e_wrap_a.clone());
                        new_w_edges.push(e_wrap_b.clone());
                    } else {
                        new_w_edges.push(Edge::from_shape_unchecked(e_wrap_b.as_shape().reversed()));
                        new_w_edges.push(Edge::from_shape_unchecked(e_wrap_a.as_shape().reversed()));
                    }
                } else {
                    // n_cross == 2: identify whether this chain run is on the `y > 0` (`u < pi`)
                    // or `y < 0` (`u > pi`) side, and orient it to match run's start endpoint!
                    let e_mid = &run[run.len() / 2];
                    let run_is_pos_y = if let (Some(pc), t0, t1, _) =
                        brep_tool::curve_on_surface(e_mid, &f_wrap_fwd)
                    {
                        pc.d0(0.5 * (t0 + t1))?.x() < PI
                    } else {
                        let (p0, p1) = edge_end_points(e_mid, false)?;
                        let pm = Pnt::new(
                            0.5 * (p0.x() + p1.x()),
                            0.5 * (p0.y() + p1.y()),
                            0.5 * (p0.z() + p1.z()),
                        );
                        Vec3::from_points(&wrap_o, &pm).dot(&wrap_y) >= 0.0
                    };
                    let (e_cand, p_cand_s, p_cand_e) = if run_is_pos_y == a_is_pos_y {
                        (&e_wrap_a, &pw_a[0], &pw_a[half])
                    } else {
                        (&e_wrap_b, &pw_a[half], &pw_a[0])
                    };
                    let (p_run_s, _) = edge_end_points(&run[0], true)?;
                    if p_run_s.distance(p_cand_s) <= p_run_s.distance(p_cand_e) {
                        new_w_edges.push(e_cand.clone());
                    } else {
                        new_w_edges.push(Edge::from_shape_unchecked(e_cand.as_shape().reversed()));
                    }
                }
            } else {
                let e = &raw_w_edges[idx];
                idx += 1;
                if let Some((_, e_sm_new)) = trimmed_seams
                    .iter()
                    .find(|(orig, _)| orig.as_shape().is_same(e.as_shape()))
                {
                    let es = if e.as_shape().orientation() == Orientation::Reversed {
                        Edge::from_shape_unchecked(e_sm_new.as_shape().reversed())
                    } else {
                        e_sm_new.clone()
                    };
                    new_w_edges.push(es);
                } else {
                    copy_edge_pcurves_wrap(e, &f_wrap_new_fwd)?;
                    new_w_edges.push(e.clone());
                }
            }
        }
        let mut mw = MakeWire::new();
        for (ei, e) in new_w_edges.iter().enumerate() {
            mw.add_edge(e).map_err(|err| {
                Error::Message(format!(
                    "f_wrap wire add_edge[{ei}/{}] failed: {err} (raw_w={})",
                    new_w_edges.len(),
                    raw_w_edges.len()
                ))
            })?;
        }
        let mut nw = mw
            .wire()
            .map_err(|err| Error::Message(format!("f_wrap wire() failed: {err}")))?
            .clone();
        if w.as_shape().orientation() == Orientation::Reversed {
            nw = Wire::from_shape_unchecked(nw.as_shape().reversed());
        }
        bb.add(f_wrap_new_fwd.as_shape(), nw.as_shape())?;
    }
    let f_wrap_new = if f_wrap.as_shape().orientation() == Orientation::Reversed {
        Face::from_shape_unchecked(f_wrap_new_fwd.as_shape().reversed())
    } else {
        f_wrap_new_fwd
    };

    // ------------------------------------------------------------------------
    // Rebuild `f_hole_new`: re-parameterize Sphere or Torus so seam & poles avoid ALL holes!
    // ------------------------------------------------------------------------
    // Collect any OTHER untouched hole wires on `f_hole` (excluding seam, degenerate, and chain edges).
    let f_hole_fwd = f_hole.oriented(Orientation::Forward);
    let mut untouched_hole_edges: Vec<Edge> = Vec::new();
    let mut ex_he = Explorer::find(f_hole_fwd.as_shape(), ShapeEnum::Edge);
    while ex_he.more() {
        let e = Edge::from_shape_unchecked(ex_he.current().clone()).oriented(Orientation::Forward);
        ex_he.next();
        if brep_tool::degenerated(&e)
            || brep_tool::is_closed_on_face(&e, &f_hole_fwd)
            || is_in_chain(&e)
        {
            continue;
        }
        if !untouched_hole_edges
            .iter()
            .any(|x| x.as_shape().is_same(e.as_shape()))
        {
            untouched_hole_edges.push(e);
        }
    }

    // Group `untouched_hole_edges` into closed loops!
    let mut other_hole_loops: Vec<Vec<Edge>> = Vec::new();
    {
        let mut used = vec![false; untouched_hole_edges.len()];
        for start in 0..untouched_hole_edges.len() {
            if used[start] {
                continue;
            }
            used[start] = true;
            let mut lp = vec![untouched_hole_edges[start].clone()];
            let (pf, mut pc) = edge_end_points(&untouched_hole_edges[start], false)?;
            while pc.distance(&pf) > 1e-4 {
                let mut found = None;
                for j in 0..untouched_hole_edges.len() {
                    if used[j] {
                        continue;
                    }
                    let (qa, qb) = edge_end_points(&untouched_hole_edges[j], false)?;
                    if qa.distance(&pc) < 1e-4 {
                        found = Some((j, untouched_hole_edges[j].clone(), qb));
                        break;
                    } else if qb.distance(&pc) < 1e-4 {
                        found = Some((
                            j,
                            Edge::from_shape_unchecked(untouched_hole_edges[j].as_shape().reversed()),
                            qa,
                        ));
                        break;
                    }
                }
                let Some((j, ej, pn)) = found else {
                    return Err(Error::NotImplemented(
                        "hole face has open non-seam boundary (cannot re-parameterize)",
                    ));
                };
                used[j] = true;
                lp.push(ej);
                pc = pn;
            }
            other_hole_loops.push(lp);
        }
    }

    // Gather all 3D sample points across ALL hole loops (new + untouched) to choose optimal seam!
    let mut all_hole_pts: Vec<Pnt> = ph_aligned[..n_res].to_vec();
    for lp in &other_hole_loops {
        for e in lp {
            if let Ok((Some(c), a, b)) = brep_tool::curve_transformed(e) {
                for k in 0..16 {
                    if let Ok(pt) = c.d0(a + (b - a) * (k as f64 / 16.0)) {
                        all_hole_pts.push(pt);
                    }
                }
            }
        }
    }

    let mut all_hole_wires_edges: Vec<Vec<Edge>> = Vec::with_capacity(1 + other_hole_loops.len());
    all_hole_wires_edges.push(vec![e_hole_a.clone(), e_hole_b.clone()]);
    all_hole_wires_edges.extend(other_hole_loops);

    let f_hole_new_fwd = match s_hole.as_ref() {
        Surface::Sphere(sph) => {
            let o = *sph.position().location();
            let r = sph.radius();
            // Compute centroid of unit radial vectors of all hole points; put X_new at its antipode!
            let mut sum = Vec3::new(0.0, 0.0, 0.0);
            for p in &all_hole_pts {
                if let Ok(u) = Vec3::from_points(&o, p).normalized() {
                    sum = sum.added(&u);
                }
            }
            // Search a deterministic grid of `(x_new, z_new)` frames to maximize exact clearance
            // from the ENTIRE seam half-meridian `{a*x + b*z : a >= 0}` (including both poles)!
            let mut cand_xs: Vec<Vec3> = Vec::with_capacity(30);
            if sum.magnitude() > 1e-6 {
                cand_xs.push(sum.normalized()?.reversed());
                cand_xs.push(sum.normalized()?);
            }
            for ix in -1..=1 {
                for iy in -1..=1 {
                    for iz in -1..=1 {
                        if ix == 0 && iy == 0 && iz == 0 {
                            continue;
                        }
                        if let Ok(v) = Vec3::new(ix as f64, iy as f64, iz as f64).normalized() {
                            cand_xs.push(v);
                        }
                    }
                }
            }
            let unit_pts: Vec<Vec3> = all_hole_pts
                .iter()
                .filter_map(|p| Vec3::from_points(&o, p).normalized().ok())
                .collect();
            let mut best_x = cand_xs[0];
            let mut best_z = Vec3::new(0.0, 0.0, 1.0);
            let mut best_clear = -1.0f64;
            for xc in &cand_xs {
                let ref_a = if xc.x().abs() < 0.9 {
                    Vec3::new(1.0, 0.0, 0.0)
                } else {
                    Vec3::new(0.0, 1.0, 0.0)
                };
                let b1 = xc.crossed(&ref_a).normalized()?;
                let b2 = xc.crossed(&b1).normalized()?;
                for k in 0..16 {
                    let ang = PI * (k as f64 / 16.0);
                    let zc = b1.scaled(ang.cos()).added(&b2.scaled(ang.sin()));
                    let yc = zc.crossed(xc);
                    let mut min_c = f64::INFINITY;
                    for u in &unit_pts {
                        let ux = u.dot(xc);
                        let uy = u.dot(&yc);
                        let c = if ux >= 0.0 { uy.abs() } else { ux.hypot(uy) };
                        if c < min_c {
                            min_c = c;
                        }
                    }
                    if min_c > best_clear {
                        best_clear = min_c;
                        best_x = *xc;
                        best_z = zc;
                    }
                }
            }
            if best_clear < 1e-2 {
                return Err(Error::NotImplemented("holes surround sphere seam and poles"));
            }
            let x_new = best_x;
            let x_dir = Dir::from_vec(x_new)?;
            let z_dir = Dir::from_vec(best_z)?;
            let y_dir = Dir::from_vec(best_z.crossed(&x_new))?;
            let sph_ax3 = Ax3::new(o, z_dir, x_dir)?;
            let hs_sph: HSurface = Arc::new(Surface::Sphere(SphericalSurface::new(sph_ax3, r)?));

            // Determine whether `f_hole` is a full sphere minus holes (`covers_antipode == true`)
            // or a spherical dome/dimple patch (`covers_antipode == false`)!
            let rad0 = Vec3::from_points(&o, &raw_e_pts[0]).normalized()?;
            let out_sgn_hole = if n_hole_0.dot(&rad0) >= 0.0 { 1.0 } else { -1.0 };
            let p_anti = o.translated(&x_new.scaled(r));
            let covers_antipode = classify_pnt(
                &mut clf,
                &p_anti.translated(&x_new.scaled(-out_sgn_hole * probe_eps)),
            ) == State::In
                && classify_pnt(
                    &mut clf,
                    &p_anti.translated(&x_new.scaled(out_sgn_hole * probe_eps)),
                ) == State::Out;

            let f_sph_new = bb.make_face(Some(hs_sph.clone()), TOL);
            if covers_antipode {
                let p_south = o.translated(&best_z.scaled(-r));
                let p_north = o.translated(&best_z.scaled(r));
                let v_south = MakeVertex::new(&p_south);
                let v_north = MakeVertex::new(&p_north);

                let mk_degen_pole = |v: &Vertex| -> Result<Edge> {
                    let e = bb.make_edge(None, TOL);
                    bb.add(e.as_shape(), v.oriented(Orientation::Forward).as_shape())?;
                    bb.add(e.as_shape(), v.oriented(Orientation::Reversed).as_shape())?;
                    bb.degenerated(&e, true)?;
                    bb.range(&e, 0.0, TAU, false)?;
                    Ok(e)
                };
                let e_deg_s = mk_degen_pole(&v_south)?;
                let e_deg_n = mk_degen_pole(&v_north)?;
                let seam_ax2 = Ax2::new(o, y_dir.reversed(), x_dir)?;
                let seam_circ = Arc::new(Curve::Circle(Circle::from_circ(&Circ::new(seam_ax2, r)?)));
                let e_seam_sph = MakeEdge::curve_vertices_params(
                    &seam_circ,
                    &v_south,
                    &v_north,
                    -0.5 * PI,
                    0.5 * PI,
                )?
                .edge()?
                .clone();

                let w_outer_sph = bb.make_wire();
                bb.add(w_outer_sph.as_shape(), e_deg_s.as_shape())?;
                bb.add(w_outer_sph.as_shape(), e_seam_sph.as_shape())?;
                bb.add(w_outer_sph.as_shape(), &e_deg_n.as_shape().reversed())?;
                bb.add(w_outer_sph.as_shape(), &e_seam_sph.as_shape().reversed())?;
                bb.add(f_sph_new.as_shape(), w_outer_sph.as_shape())?;

                let pc_s = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                    vec![Pnt2d::new(0.0, -0.5 * PI), Pnt2d::new(TAU, -0.5 * PI)],
                    vec![0.0, TAU],
                    vec![2, 2],
                    1,
                    false,
                )?));
                bb.update_edge_pcurve_face(&e_deg_s, Some(pc_s), &f_sph_new, TOL)?;
                bb.range_face(&e_deg_s, &f_sph_new, 0.0, TAU)?;

                let pc_n = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                    vec![Pnt2d::new(0.0, 0.5 * PI), Pnt2d::new(TAU, 0.5 * PI)],
                    vec![0.0, TAU],
                    vec![2, 2],
                    1,
                    false,
                )?));
                bb.update_edge_pcurve_face(&e_deg_n, Some(pc_n), &f_sph_new, TOL)?;
                bb.range_face(&e_deg_n, &f_sph_new, 0.0, TAU)?;

                let (sr0, sr1) = brep_tool::range(&e_seam_sph);
                let pc_sm_f = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                    vec![Pnt2d::new(TAU, -0.5 * PI), Pnt2d::new(TAU, 0.5 * PI)],
                    vec![sr0, sr1],
                    vec![2, 2],
                    1,
                    false,
                )?));
                let pc_sm_r = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                    vec![Pnt2d::new(0.0, -0.5 * PI), Pnt2d::new(0.0, 0.5 * PI)],
                    vec![sr0, sr1],
                    vec![2, 2],
                    1,
                    false,
                )?));
                bb.update_edge_pcurves_face(
                    &e_seam_sph,
                    Some(pc_sm_f),
                    Some(pc_sm_r),
                    &f_sph_new,
                    TOL,
                )?;
                bb.range_face(&e_seam_sph, &f_sph_new, sr0, sr1)?;
                bb.same_parameter(&e_seam_sph, true)?;
                bb.same_range(&e_seam_sph, true)?;
            }

            // Add each wire on `f_sph_new`:
            // - If `covers_antipode`, every loop is an inner hole (CW, area < 0).
            // - If `!covers_antipode` (spherical cap/dimple patch), loop 0 (`[e_hole_a, e_hole_b]`)
            //   is the outer boundary (CCW, area > 0) and any others are inner holes (CW, area < 0).
            for (wi, hw_edges) in all_hole_wires_edges.iter().enumerate() {
                let mut u_hint = Some(PI);
                for e in hw_edges {
                    let e_unori = e.oriented(Orientation::Forward);
                    let (uv0, uv1) = attach_unwrapped_pcurve_on_face(
                        &bb,
                        &e_unori,
                        &f_sph_new,
                        hs_sph.as_ref(),
                        u_hint,
                        None,
                    )?;
                    if uv0.x() <= 1e-3 || uv0.x() >= TAU - 1e-3 || uv1.x() <= 1e-3 || uv1.x() >= TAU - 1e-3 {
                        return Err(Error::NotImplemented("hole crosses re-parameterized sphere seam"));
                    }
                    u_hint = Some(if e.as_shape().orientation() == Orientation::Reversed {
                        uv0.x()
                    } else {
                        uv1.x()
                    });
                }
                let area = wire_uv_signed_area(hw_edges, &f_sph_new);
                let want_ccw = !covers_antipode && wi == 0;
                let keep_ori = if want_ccw { area > 0.0 } else { area < 0.0 };
                let mut mw_h = MakeWire::new();
                if keep_ori {
                    for e in hw_edges {
                        mw_h.add_edge(e)?;
                    }
                } else {
                    for e in hw_edges.iter().rev() {
                        mw_h.add_edge(&Edge::from_shape_unchecked(e.as_shape().reversed()))?;
                    }
                }
                bb.add(f_sph_new.as_shape(), mw_h.wire()?.as_shape())?;
            }
            f_sph_new
        }
        Surface::Torus(tor) => {
            let pos = tor.position();
            let o = *pos.location();
            let z_v = Vec3::from_dir(pos.direction());
            let x0 = Vec3::from_dir(pos.x_direction());
            let r_maj = tor.major_radius();
            let r_min = tor.minor_radius();

            // Place new major seam `u = 0` opposite average major direction, AND place minor seam
            // `v = v_seam` opposite average minor angle of all hole points!
            let mut sum_xy = Vec3::new(0.0, 0.0, 0.0);
            let mut sum_cos_v = 0.0f64;
            let mut sum_sin_v = 0.0f64;
            for p in &all_hole_pts {
                let vp = Vec3::from_points(&o, p);
                let dz = vp.dot(&z_v);
                let perp = vp.subtracted(&z_v.scaled(dz));
                let rho = perp.magnitude();
                if rho > 1e-9 {
                    sum_xy = sum_xy.added(&perp.scaled(1.0 / rho));
                }
                let cv = (rho - r_maj) / r_min;
                let sv = dz / r_min;
                let len_v = (cv * cv + sv * sv).sqrt();
                if len_v > 1e-9 {
                    sum_cos_v += cv / len_v;
                    sum_sin_v += sv / len_v;
                }
            }
            let x_new = if sum_xy.magnitude() > 1e-6 {
                sum_xy.normalized()?.reversed()
            } else {
                x0.reversed()
            };
            let v_seam = if sum_cos_v.hypot(sum_sin_v) > 1e-6 {
                (sum_sin_v.atan2(sum_cos_v) + PI).rem_euclid(TAU)
            } else {
                PI
            };
            let x_dir = Dir::from_vec(x_new)?;
            let z_dir = Dir::from_vec(z_v)?;
            let y_dir = Dir::from_vec(z_v.crossed(&x_new))?;
            let tor_ax3 = Ax3::new(o, z_dir, x_dir)?;
            let hs_tor: HSurface =
                Arc::new(Surface::Torus(ToroidalSurface::new(tor_ax3, r_maj, r_min)?));

            let p00 = hs_tor.d0(0.0, v_seam)?;
            let v00 = MakeVertex::new(&p00);
            // Major seam circle at v = v_seam (u in [0, 2pi])
            let c_v0_center = o.translated(&z_v.scaled(r_min * v_seam.sin()));
            let r_v0 = r_maj + r_min * v_seam.cos();
            let c_v0 = Arc::new(Curve::Circle(Circle::from_circ(&Circ::new(
                Ax2::new(c_v0_center, z_dir, x_dir)?,
                r_v0,
            )?)));
            let e_v0 = MakeEdge::curve_vertices_params(&c_v0, &v00, &v00, 0.0, TAU)?
                .edge()
                .map_err(|e| Error::Message(format!("tor e_v0 edge() failed: {e}")))?
                .clone();
            // Minor tube circle at u = 0 (v in [v_seam, v_seam + 2pi])
            let c_u0_center = o.translated(&x_new.scaled(r_maj));
            let c_u0 = Arc::new(Curve::Circle(Circle::from_circ(&Circ::new(
                Ax2::new(c_u0_center, y_dir.reversed(), x_dir)?,
                r_min,
            )?)));
            let e_u0 = MakeEdge::curve_vertices_params(&c_u0, &v00, &v00, v_seam, v_seam + TAU)?
                .edge()
                .map_err(|e| Error::Message(format!("tor e_u0 edge() failed: {e}")))?
                .clone();

            let w_outer_tor = bb.make_wire();
            bb.add(w_outer_tor.as_shape(), e_v0.as_shape())?;
            bb.add(w_outer_tor.as_shape(), e_u0.as_shape())?;
            bb.add(w_outer_tor.as_shape(), &e_v0.as_shape().reversed())?;
            bb.add(w_outer_tor.as_shape(), &e_u0.as_shape().reversed())?;
            let f_tor_new = bb.make_face(Some(hs_tor.clone()), TOL);
            bb.add(f_tor_new.as_shape(), w_outer_tor.as_shape())?;

            let mk_lin_pc = |a: Pnt2d, b: Pnt2d, k0: f64, k1: f64| -> Result<Arc<Curve2d>> {
                Ok(Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                    vec![a, b],
                    vec![k0, k1],
                    vec![2, 2],
                    1,
                    false,
                )?)))
            };
            let (vr0, vr1) = brep_tool::range(&e_v0);
            bb.update_edge_pcurves_face(
                &e_v0,
                Some(mk_lin_pc(Pnt2d::new(0.0, v_seam), Pnt2d::new(TAU, v_seam), vr0, vr1)?),
                Some(mk_lin_pc(
                    Pnt2d::new(0.0, v_seam + TAU),
                    Pnt2d::new(TAU, v_seam + TAU),
                    vr0,
                    vr1,
                )?),
                &f_tor_new,
                TOL,
            )?;
            bb.range_face(&e_v0, &f_tor_new, vr0, vr1)?;
            bb.same_parameter(&e_v0, true)?;
            bb.same_range(&e_v0, true)?;

            let (ur0, ur1) = brep_tool::range(&e_u0);
            bb.update_edge_pcurves_face(
                &e_u0,
                Some(mk_lin_pc(
                    Pnt2d::new(TAU, v_seam),
                    Pnt2d::new(TAU, v_seam + TAU),
                    ur0,
                    ur1,
                )?),
                Some(mk_lin_pc(
                    Pnt2d::new(0.0, v_seam),
                    Pnt2d::new(0.0, v_seam + TAU),
                    ur0,
                    ur1,
                )?),
                &f_tor_new,
                TOL,
            )?;
            bb.range_face(&e_u0, &f_tor_new, ur0, ur1)?;
            bb.same_parameter(&e_u0, true)?;
            bb.same_range(&e_u0, true)?;

            for hw_edges in &all_hole_wires_edges {
                let mut u_hint = Some(PI);
                let mut v_hint = Some(v_seam + PI);
                for e in hw_edges {
                    let e_unori = e.oriented(Orientation::Forward);
                    let (uv0, uv1) = attach_unwrapped_pcurve_on_face(
                        &bb,
                        &e_unori,
                        &f_tor_new,
                        hs_tor.as_ref(),
                        u_hint,
                        v_hint,
                    )?;
                    if uv0.x() <= 1e-3
                        || uv0.x() >= TAU - 1e-3
                        || uv1.x() <= 1e-3
                        || uv1.x() >= TAU - 1e-3
                    {
                        return Err(Error::NotImplemented("hole crosses re-parameterized torus U seam"));
                    }
                    if uv0.y() <= v_seam + 1e-3
                        || uv0.y() >= v_seam + TAU - 1e-3
                        || uv1.y() <= v_seam + 1e-3
                        || uv1.y() >= v_seam + TAU - 1e-3
                    {
                        return Err(Error::NotImplemented("hole crosses re-parameterized torus V seam"));
                    }
                    let is_rev = e.as_shape().orientation() == Orientation::Reversed;
                    u_hint = Some(if is_rev { uv0.x() } else { uv1.x() });
                    v_hint = Some(if is_rev { uv0.y() } else { uv1.y() });
                }
                let area = wire_uv_signed_area(hw_edges, &f_tor_new);
                let mut mw_h = MakeWire::new();
                if area < 0.0 {
                    for e in hw_edges {
                        mw_h.add_edge(e)
                            .map_err(|err| Error::Message(format!("tor mw_h fwd failed: {err}")))?;
                    }
                } else {
                    for e in hw_edges.iter().rev() {
                        mw_h.add_edge(&Edge::from_shape_unchecked(e.as_shape().reversed()))
                            .map_err(|err| Error::Message(format!("tor mw_h rev failed: {err}")))?;
                    }
                }
                bb.add(
                    f_tor_new.as_shape(),
                    mw_h.wire()
                        .map_err(|err| Error::Message(format!("tor mw_h wire() failed: {err}")))?
                        .as_shape(),
                )?;
            }
            f_tor_new
        }
        _ => unreachable!(),
    };
    let f_hole_new = if f_hole.as_shape().orientation() == Orientation::Reversed {
        Face::from_shape_unchecked(f_hole_new_fwd.as_shape().reversed())
    } else {
        f_hole_new_fwd
    };

    // Assemble final solid: all untouched faces + f_wrap_new + f_hole_new + f_blend_a + f_blend_b!
    let mut all_faces = Vec::new();
    for f in collect_faces(solid) {
        if f.as_shape().is_same(f_wrap.as_shape()) || f.as_shape().is_same(f_hole.as_shape()) {
            continue;
        }
        all_faces.push(f);
    }
    all_faces.push(f_wrap_new);
    all_faces.push(f_hole_new);
    all_faces.push(f_blend_a);
    all_faces.push(f_blend_b);

    let v_before = shape_volume(solid);
    let res = sew_faces_to_solid(&all_faces)?;
    let v_after = shape_volume(&res);
    if is_convex && v_after >= v_before - 1e-12 {
        return Err(Error::NotDone("direct closed convex blend did not remove material"));
    }
    if !is_convex && v_after <= v_before + 1e-12 {
        return Err(Error::NotDone("direct closed concave blend did not add material"));
    }
    Ok(res)
}
