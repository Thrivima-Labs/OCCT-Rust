// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Advanced blend operations beyond standard OCCT 8.0.2 `ChFi3d`:
//! - [`full_round`]: replace a middle face between two side faces with a tangent full-round blend.
//! - [`fillet_faces`]: face-to-face rolling-ball blend between two faces (consuming intermediate
//!   chamfer/bridge faces when the two faces do not share an edge).
//! - [`fillet_g2`]: curvature-continuous (G2) Hartmann order-2 blend parameterized by tangent
//!   offset and center radius of curvature.
//! - [`fillet_setback`]: circular fillet with setback corners closed by a smooth symmetric patch.
//! - [`fillet_setback_g2`]: curvature-continuous (G2) fillet with setback corners closed by a G2
//!   symmetric patch.

use std::collections::{HashSet, VecDeque};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_brepadaptor::WireExplorer;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeWire};
use occt_brepbuilder2::modifier::Unplaced;
use occt_check::Analyzer;
use occt_geom::{
    BSplineSurface, BezierCurve, Circle, Curve, CylindricalSurface, GeomCurve, Plane, Surface,
};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_sewing::Sewing;
use occt_shapeanalysis::shape_analysis;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face, shell as to_shell, vertex as to_vertex};
use occt_topo::{
    Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, Orientation, Shape,
    ShapeEnum, Wire,
};

use crate::brep_fillet_api::MakeFillet;
use crate::chfi3d::BlendSection;
use crate::error::{Error, Result};

const TOL: f64 = 1e-7;
const SEW_TOL: f64 = 1e-6;

// ============================================================================
// Common geometry & topology helpers
// ============================================================================

fn shape_volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .map(|p| p.mass())
        .unwrap_or(0.0)
}

/// Returns `(point_on_plane, outward_unit_normal)` for a planar face in an unplaced solid.
fn planar_face_plane(face: &Face, vol_sign: f64) -> Option<(Pnt, Vec3)> {
    let (Some(hs), loc) = brep_tool::surface(face) else {
        return None;
    };
    let hs = if loc.is_identity() {
        hs
    } else {
        Arc::new(hs.transformed(loc.transformation()).ok()?)
    };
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

/// Extracts all distinct faces from a shape.
fn collect_faces(s: &Shape) -> Vec<Face> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_face(map.find_key(i)).ok())
        .collect()
}

/// Checks whether an edge is straight and returns `(p0, p1, unit_dir)` ordered arbitrarily.
fn straight_edge_endpoints(e: &Edge) -> Option<(Pnt, Pnt, Vec3)> {
    if brep_tool::degenerated(e) {
        return None;
    }
    let (Some(c), a, b) = brep_tool::curve_transformed(e).ok()? else {
        return None;
    };
    let p0 = c.value(a).ok()?;
    let p1 = c.value(b).ok()?;
    let pm = c.value(0.5 * (a + b)).ok()?;
    let chord = Vec3::from_points(&p0, &p1);
    let len = chord.magnitude();
    if len <= 1e-9 {
        return None;
    }
    let u = chord.scaled(1.0 / len);
    // Check midpoint collinearity to distinguish straight lines from arcs/splines.
    let v_mid = Vec3::from_points(&p0, &pm);
    if v_mid.crossed(&u).magnitude() > 1e-6 * len.max(1.0) {
        return None;
    }
    let p_q = c.value(0.25 * a + 0.75 * b).ok()?;
    if Vec3::from_points(&p0, &p_q).crossed(&u).magnitude() > 1e-6 * len.max(1.0) {
        return None;
    }
    Some((p0, p1, u))
}

/// Finds all straight edges shared between `f1` and `f2` in `ef`.
fn shared_edges(
    f1: &Face,
    f2: &Face,
    ef: &IndexedDataMapOfShapeListOfShape,
) -> Vec<Edge> {
    let mut res = Vec::new();
    for i in 1..=ef.extent() {
        let faces = ef.find_from_index(i);
        let has1 = faces.iter().any(|f| f.is_same(f1.as_shape()));
        let has2 = faces.iter().any(|f| f.is_same(f2.as_shape()));
        if has1 && has2 {
            if let Ok(e) = to_edge(ef.find_key(i)) {
                if !brep_tool::degenerated(&e) {
                    res.push(e);
                }
            }
        }
    }
    res
}

/// Solve 3x3 linear system `A x = b` via Gaussian elimination with partial pivoting.
fn solve_3x3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for col in 0..3 {
        let mut piv = col;
        let mut best = a[col][col].abs();
        for row in (col + 1)..3 {
            let v = a[row][col].abs();
            if v > best {
                best = v;
                piv = row;
            }
        }
        if best <= 1e-12 {
            return None;
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let diag = a[col][col];
        for row in (col + 1)..3 {
            let f = a[row][col] / diag;
            for k in col..3 {
                a[row][k] -= f * a[col][k];
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = [0.0; 3];
    for i in (0..3).rev() {
        let mut s = b[i];
        for k in (i + 1)..3 {
            s -= a[i][k] * x[k];
        }
        x[i] = s / a[i][i];
    }
    Some(x)
}

/// Extracts the oriented edges and their `(start_pnt, end_pnt)` along a wire on `face`.
fn wire_ordered_edges(wire: &Wire, face: &Face) -> Result<Vec<(Edge, Pnt, Pnt)>> {
    let mut we = WireExplorer::with_face(wire, face).map_err(|e| Error::Message(e.to_string()))?;
    let mut out = Vec::new();
    while we.more() {
        let e = we.current().clone();
        let ori = we.orientation().map_err(|e| Error::Message(e.to_string()))?;
        let v_start = we.current_vertex().clone();
        we.next().map_err(|e| Error::Message(e.to_string()))?;
        if brep_tool::degenerated(&e) {
            continue;
        }
        let vf = top_exp::first_vertex(&e, false);
        let vl = top_exp::last_vertex(&e, false);
        let pf = brep_tool::pnt(&vf);
        let pl = brep_tool::pnt(&vl);
        let ps = brep_tool::pnt(&v_start);
        // Determine start/end points along wire traversal direction.
        let (p0, p1) = if ps.distance(&pf) <= ps.distance(&pl) {
            (pf, pl)
        } else {
            (pl, pf)
        };
        let mut oriented_e = e;
        if ori == Orientation::Reversed {
            oriented_e = Edge::from_shape_unchecked(oriented_e.as_shape().reversed());
        }
        out.push((oriented_e, p0, p1));
    }
    if out.is_empty() {
        return Err(Error::Construction("empty wire on face"));
    }
    Ok(out)
}

/// Collects `(outer_wire, inner_wires)` of `face`.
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

/// Builds a planar face with outward normal `n_out` from `outer` wire and optional `holes`.
fn build_planar_face(origin: Pnt, n_out: Vec3, outer: &Wire, holes: &[Wire]) -> Result<Face> {
    let dir_n = Dir::from_vec(n_out)?;
    let ax3 = Ax3::from_pnt_dir(origin, dir_n);
    let surf: occt_geom::HSurface = Arc::new(Surface::Plane(Plane::new(ax3)));
    let mut mf = MakeFace::surface_wire(&surf, outer, true)
        .map_err(|e| Error::Message(e.to_string()))?;
    for h in holes {
        mf.add(h).map_err(|e| Error::Message(e.to_string()))?;
    }
    mf.face_result()
        .cloned()
        .map_err(|e| Error::Message(e.to_string()))
}

fn make_line_edge(a: &Pnt, b: &Pnt) -> Result<Edge> {
    if a.distance(b) <= 1e-9 {
        return Err(Error::Construction("degenerate zero-length line edge"));
    }
    MakeEdge::from_points(a, b)
        .and_then(|m| m.edge().cloned())
        .map_err(|e| Error::Message(e.to_string()))
}

fn make_arc_edge(center: Pnt, axis: Dir, radius: f64, p_start: Pnt, p_mid: Pnt, p_end: Pnt) -> Result<Edge> {
    let r_start = Vec3::from_points(&center, &p_start).normalized()?;
    let r_mid = Vec3::from_points(&center, &p_mid).normalized()?;
    let r_end = Vec3::from_points(&center, &p_end).normalized()?;

    let mut ax = Vec3::from_dir(&axis);
    let mut y_dir = ax.crossed(&r_start);
    let mut ang_mid = r_mid.dot(&y_dir).atan2(r_mid.dot(&r_start));
    if ang_mid <= 0.0 {
        ang_mid += TAU;
    }
    let mut ang_end = r_end.dot(&y_dir).atan2(r_end.dot(&r_start));
    if ang_end <= 0.0 {
        ang_end += TAU;
    }
    if ang_mid > ang_end {
        ax = ax.reversed();
        y_dir = ax.crossed(&r_start);
        ang_end = r_end.dot(&y_dir).atan2(r_end.dot(&r_start));
        if ang_end <= 0.0 {
            ang_end += TAU;
        }
    }
    if ang_end <= 1e-9 || ang_end >= TAU - 1e-9 {
        return Err(Error::Construction("degenerate arc sweep"));
    }
    let ax2 = Ax2::new(center, Dir::from_vec(ax)?, Dir::from_vec(r_start)?)
        .map_err(|e| Error::Message(e.to_string()))?;
    let circ = Arc::new(Curve::Circle(
        Circle::new(ax2, radius).map_err(|e| Error::Message(e.to_string()))?,
    ));
    MakeEdge::curve_params(&circ, 0.0, ang_end)
        .and_then(|m| m.edge().cloned())
        .map_err(|e| Error::Message(e.to_string()))
}

/// Sews a collection of faces into a closed, positively-oriented, valid solid.
fn sew_faces_to_solid(faces: &[Face]) -> Result<Shape> {
    let mut sew = Sewing::new(SEW_TOL, true, true, true, false);
    for f in faces {
        sew.add(f.as_shape())
            .map_err(|e| Error::Message(e.to_string()))?;
    }
    sew.perform().map_err(|e| Error::Message(e.to_string()))?;
    if sew.nb_free_edges() > 0 {
        return Err(Error::Construction(
            "sewing advanced blend faces left free boundary edges",
        ));
    }
    let sewed = sew.sewed_shape().clone();
    let mut sh_map = IndexedMapOfShape::new();
    top_exp::map_shapes(&sewed, ShapeEnum::Shell, &mut sh_map);
    if sh_map.extent() == 0 {
        return Err(Error::Construction("sewing advanced blend produced no shell"));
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
        return Err(Error::Construction("advanced blend produced zero-volume solid"));
    }
    let an = Analyzer::new(&solid, false).map_err(|e| Error::Message(e.to_string()))?;
    if !an.is_valid_shape().map_err(|e| Error::Message(e.to_string()))? {
        return Err(Error::Construction(
            "advanced blend result failed BRepCheck validation",
        ));
    }
    Ok(solid)
}

/// Replaces a planar strip `strip_faces` between planar `face_a` and `face_b` (all parallel to
/// `axis`) by an exact cylindrical surface tangent to `face_a` at `t_a` and `face_b` at `t_b`
/// passing through `t_mid`.
#[allow(clippy::too_many_arguments)]
fn replace_planar_strip_with_cylinder(
    solid: &Shape,
    vol_sign: f64,
    face_a: &Face,
    face_b: &Face,
    strip_faces: &[Face],
    axis: Vec3,
    origin_2d: Pnt,
    u_dir: Vec3,
    v_dir: Vec3,
    center_2d: (f64, f64),
    radius: f64,
    t_a_2d: (f64, f64),
    t_mid_2d: (f64, f64),
    t_b_2d: (f64, f64),
    is_convex: bool,
) -> Result<Shape> {
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(solid, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    let (p_a, n_a) = planar_face_plane(face_a, vol_sign)
        .ok_or(Error::NotImplemented("face_a must be planar"))?;
    let (p_b, n_b) = planar_face_plane(face_b, vol_sign)
        .ok_or(Error::NotImplemented("face_b must be planar"))?;

    // Find the boundary edges between face_a / strip_faces[0] and strip_faces.last() / face_b.
    let ea_list = shared_edges(face_a, &strip_faces[0], &ef);
    let eb_list = shared_edges(face_b, strip_faces.last().unwrap(), &ef);
    if ea_list.len() != 1 || eb_list.len() != 1 {
        return Err(Error::NotImplemented(
            "expected a single straight edge between each side face and the strip",
        ));
    }
    let e_a = &ea_list[0];
    let e_b = &eb_list[0];
    let (ea_p0, ea_p1, ea_dir) = straight_edge_endpoints(e_a)
        .ok_or(Error::NotImplemented("side edge must be straight"))?;
    let (eb_p0, eb_p1, eb_dir) = straight_edge_endpoints(e_b)
        .ok_or(Error::NotImplemented("side edge must be straight"))?;
    if ea_dir.crossed(&axis).magnitude() > 1e-6 || eb_dir.crossed(&axis).magnitude() > 1e-6 {
        return Err(Error::NotImplemented("strip edges must be parallel to cylinder axis"));
    }

    let proj_z = |p: &Pnt| Vec3::from_points(&origin_2d, p).dot(&axis);
    let (z_lo_a, z_hi_a) = {
        let z0 = proj_z(&ea_p0);
        let z1 = proj_z(&ea_p1);
        if z0 < z1 { (z0, z1) } else { (z1, z0) }
    };
    let (z_lo_b, z_hi_b) = {
        let z0 = proj_z(&eb_p0);
        let z1 = proj_z(&eb_p1);
        if z0 < z1 { (z0, z1) } else { (z1, z0) }
    };
    if (z_lo_a - z_lo_b).abs() > 1e-5 || (z_hi_a - z_hi_b).abs() > 1e-5 {
        return Err(Error::NotImplemented(
            "strip edges must span the same axial range",
        ));
    }
    let z_lo = 0.5 * (z_lo_a + z_lo_b);
    let z_hi = 0.5 * (z_hi_a + z_hi_b);
    let height = z_hi - z_lo;
    if height <= 1e-7 {
        return Err(Error::Domain("strip height is zero"));
    }

    let lift = |xy: (f64, f64), z: f64| -> Pnt {
        Pnt::new(
            origin_2d.x() + xy.0 * u_dir.x() + xy.1 * v_dir.x() + z * axis.x(),
            origin_2d.y() + xy.0 * u_dir.y() + xy.1 * v_dir.y() + z * axis.y(),
            origin_2d.z() + xy.0 * u_dir.z() + xy.1 * v_dir.z() + z * axis.z(),
        )
    };
    let to_2d = |p: &Pnt| -> (f64, f64) {
        let d = Vec3::from_points(&origin_2d, p);
        (d.dot(&u_dir), d.dot(&v_dir))
    };

    // Helper: check that the new contact point lies strictly inside face_a / face_b.
    let check_contact_on_side = |face: &Face, shared_e: &Edge, t_2d: (f64, f64)| -> Result<()> {
        let (outer, _) = split_face_wires(face);
        let edges = wire_ordered_edges(&outer, face)?;
        let n = edges.len();
        let idx = edges
            .iter()
            .position(|(e, _, _)| e.as_shape().is_same(shared_e.as_shape()))
            .ok_or(Error::Construction("shared edge missing from side face outer wire"))?;
        let (_, prev_p0, prev_p1) = &edges[(idx + n - 1) % n];
        let (_, next_p0, next_p1) = &edges[(idx + 1) % n];
        // Both adjacent edges connect shared_e to the rest of the side face.
        let check_seg = |far: &Pnt, near: &Pnt| -> Result<()> {
            let f2 = to_2d(far);
            let n2 = to_2d(near);
            let dx = f2.0 - n2.0;
            let dy = f2.1 - n2.1;
            let len2 = dx * dx + dy * dy;
            if len2 <= 1e-18 {
                return Err(Error::Domain("degenerate side face width"));
            }
            let s = ((t_2d.0 - n2.0) * dx + (t_2d.1 - n2.1) * dy) / len2;
            if s <= 1e-7 || s >= 1.0 - 1e-7 {
                return Err(Error::Domain("blend contact does not fit on side face"));
            }
            Ok(())
        };
        check_seg(prev_p0, prev_p1)?;
        check_seg(next_p1, next_p0)?;
        Ok(())
    };
    check_contact_on_side(face_a, e_a, t_a_2d)?;
    check_contact_on_side(face_b, e_b, t_b_2d)?;

    // Build points at z_lo and z_hi.
    let t_a_lo = lift(t_a_2d, z_lo);
    let t_a_hi = lift(t_a_2d, z_hi);
    let t_b_lo = lift(t_b_2d, z_lo);
    let t_b_hi = lift(t_b_2d, z_hi);
    let t_m_lo = lift(t_mid_2d, z_lo);
    let t_m_hi = lift(t_mid_2d, z_hi);
    let c_lo = lift(center_2d, z_lo);
    let c_hi = lift(center_2d, z_hi);

    // Build the cylindrical face.
    let r_a_3d = Vec3::from_points(&c_lo, &t_a_lo).normalized()?;
    let r_m_3d = Vec3::from_points(&c_lo, &t_m_lo).normalized()?;
    let r_b_3d = Vec3::from_points(&c_lo, &t_b_lo).normalized()?;
    let mut cyl_ax = axis;
    let mut cyl_orig = c_lo;
    let mut y_ref = cyl_ax.crossed(&r_a_3d);
    let mut ang_m = r_m_3d.dot(&y_ref).atan2(r_m_3d.dot(&r_a_3d));
    if ang_m <= 0.0 {
        ang_m += TAU;
    }
    let mut ang_b = r_b_3d.dot(&y_ref).atan2(r_b_3d.dot(&r_a_3d));
    if ang_b <= 0.0 {
        ang_b += TAU;
    }
    if ang_m > ang_b {
        cyl_ax = axis.reversed();
        cyl_orig = c_hi;
        y_ref = cyl_ax.crossed(&r_a_3d);
        ang_b = r_b_3d.dot(&y_ref).atan2(r_b_3d.dot(&r_a_3d));
        if ang_b <= 0.0 {
            ang_b += TAU;
        }
    }
    if ang_b <= 1e-9 || ang_b >= TAU - 1e-9 {
        return Err(Error::Domain("degenerate cylinder arc angle"));
    }
    let cyl_ax3 = Ax3::new(cyl_orig, Dir::from_vec(cyl_ax)?, Dir::from_vec(r_a_3d)?)
        .map_err(|e| Error::Message(e.to_string()))?;
    let cyl_surf: occt_geom::HSurface = Arc::new(Surface::Cylinder(
        CylindricalSurface::new(cyl_ax3, radius).map_err(|e| Error::Message(e.to_string()))?,
    ));
    let mut cyl_face = MakeFace::surface_bounds(&cyl_surf, 0.0, ang_b, 0.0, height, TOL)
        .and_then(|m| m.face_result().cloned())
        .map_err(|e| Error::Message(e.to_string()))?;
    if !is_convex {
        cyl_face = Face::from_shape_unchecked(cyl_face.as_shape().reversed());
    }

    // Helper: rebuild a side face replacing its shared edge with the moved tangent line.
    let rebuild_side_face = |face: &Face, plane_pt: Pnt, n_out: Vec3, shared_e: &Edge, t_lo: Pnt, t_hi: Pnt| -> Result<Face> {
        let (outer, holes) = split_face_wires(face);
        let edges = wire_ordered_edges(&outer, face)?;
        let n = edges.len();
        let idx = edges
            .iter()
            .position(|(e, _, _)| e.as_shape().is_same(shared_e.as_shape()))
            .ok_or(Error::Construction("shared edge missing from side face"))?;
        let (_, e_p0, e_p1) = &edges[idx];
        // Map e_p0 and e_p1 to t_lo / t_hi by their axial z projection.
        let (new_p0, new_p1) = if proj_z(e_p0) < proj_z(e_p1) {
            (t_lo, t_hi)
        } else {
            (t_hi, t_lo)
        };
        let prev_idx = (idx + n - 1) % n;
        let next_idx = (idx + 1) % n;
        let mut new_edges = Vec::with_capacity(n);
        for k in 0..n {
            if k == idx {
                new_edges.push(make_line_edge(&new_p0, &new_p1)?);
            } else if k == prev_idx {
                new_edges.push(make_line_edge(&edges[k].1, &new_p0)?);
            } else if k == next_idx {
                new_edges.push(make_line_edge(&new_p1, &edges[k].2)?);
            } else {
                new_edges.push(edges[k].0.clone());
            }
        }
        let wire = MakeWire::from_edges(&new_edges)
            .and_then(|m| m.wire().cloned())
            .map_err(|e| Error::Message(e.to_string()))?;
        build_planar_face(plane_pt, n_out, &wire, &holes)
    };

    let new_face_a = rebuild_side_face(face_a, p_a, n_a, e_a, t_a_lo, t_a_hi)?;
    let new_face_b = rebuild_side_face(face_b, p_b, n_b, e_b, t_b_lo, t_b_hi)?;

    // Identify the two planar end-cap faces perpendicular to `axis` adjacent to `strip_faces`.
    let all_faces = collect_faces(solid);
    let is_strip = |f: &Face| strip_faces.iter().any(|sf| sf.as_shape().is_same(f.as_shape()));
    let mut cap_lo_face: Option<Face> = None;
    let mut cap_hi_face: Option<Face> = None;
    for f in &all_faces {
        if f.as_shape().is_same(face_a.as_shape())
            || f.as_shape().is_same(face_b.as_shape())
            || is_strip(f)
        {
            continue;
        }
        // Check if this face shares an edge with any strip face.
        let touches_strip = strip_faces.iter().any(|sf| !shared_edges(f, sf, &ef).is_empty());
        if !touches_strip {
            continue;
        }
        let Some((pt, n)) = planar_face_plane(f, vol_sign) else {
            return Err(Error::NotImplemented(
                "end cap adjacent to blend strip must be planar",
            ));
        };
        if n.crossed(&axis).magnitude() > 1e-6 {
            return Err(Error::NotImplemented(
                "end cap adjacent to blend strip must be perpendicular to cylinder axis",
            ));
        }
        let z_cap = proj_z(&pt);
        if (z_cap - z_lo).abs() <= 1e-5 {
            cap_lo_face = Some(f.clone());
        } else if (z_cap - z_hi).abs() <= 1e-5 {
            cap_hi_face = Some(f.clone());
        }
    }
    let cap_lo = cap_lo_face.ok_or(Error::NotImplemented("could not locate lower planar cap"))?;
    let cap_hi = cap_hi_face.ok_or(Error::NotImplemented("could not locate upper planar cap"))?;

    // Helper: rebuild a cap face replacing its strip edges with the exact circular arc.
    let rebuild_cap_face = |cap: &Face, c_pt: Pnt, ta: Pnt, tm: Pnt, tb: Pnt| -> Result<Face> {
        let (cap_pt, cap_n) = planar_face_plane(cap, vol_sign)
            .ok_or(Error::Construction("cap is not planar"))?;
        let (outer, holes) = split_face_wires(cap);
        let edges = wire_ordered_edges(&outer, cap)?;
        let n = edges.len();

        // Mark which edges belong to strip_faces.
        let on_strip: Vec<bool> = edges
            .iter()
            .map(|(e, _, _)| {
                let idx = ef.find_index(e.as_shape());
                if idx == 0 {
                    return false;
                }
                ef.find_from_index(idx)
                    .iter()
                    .any(|f_sh| strip_faces.iter().any(|sf| sf.as_shape().is_same(f_sh)))
            })
            .collect();

        // Find the contiguous run of strip edges (handling wrap-around).
        let strip_count = on_strip.iter().filter(|&&b| b).count();
        if strip_count == 0 || strip_count >= n - 1 {
            return Err(Error::Construction("unexpected strip edge topology on cap face"));
        }
        let first_strip = (0..n)
            .find(|&k| on_strip[k] && !on_strip[(k + n - 1) % n])
            .ok_or(Error::Construction("non-contiguous strip edges on cap face"))?;
        for step in 0..strip_count {
            if !on_strip[(first_strip + step) % n] {
                return Err(Error::Construction("disconnected strip edges on cap face"));
            }
        }
        let prev_idx = (first_strip + n - 1) % n;
        let next_idx = (first_strip + strip_count) % n;

        // Check whether prev_idx lies on face_a or face_b.
        let edge_on_face = |e: &Edge, target: &Face| -> bool {
            let idx = ef.find_index(e.as_shape());
            idx != 0
                && ef
                    .find_from_index(idx)
                    .iter()
                    .any(|f_sh| f_sh.is_same(target.as_shape()))
        };
        let (t_first, t_last) = if edge_on_face(&edges[prev_idx].0, face_a)
            && edge_on_face(&edges[next_idx].0, face_b)
        {
            (ta, tb)
        } else if edge_on_face(&edges[prev_idx].0, face_b)
            && edge_on_face(&edges[next_idx].0, face_a)
        {
            (tb, ta)
        } else {
            return Err(Error::Construction(
                "cap edges adjacent to strip do not match face_a and face_b",
            ));
        };

        let axis_dir = Dir::from_vec(axis)?;
        let arc_e = make_arc_edge(c_pt, axis_dir, radius, t_first, tm, t_last)?;

        let mut new_edges = Vec::with_capacity(n - strip_count + 1);
        // Walk cyclically starting from prev_idx.
        new_edges.push(make_line_edge(&edges[prev_idx].1, &t_first)?);
        new_edges.push(arc_e);
        new_edges.push(make_line_edge(&t_last, &edges[next_idx].2)?);
        let mut k = (next_idx + 1) % n;
        while k != prev_idx {
            new_edges.push(edges[k].0.clone());
            k = (k + 1) % n;
        }
        let wire = MakeWire::from_edges(&new_edges)
            .and_then(|m| m.wire().cloned())
            .map_err(|e| Error::Message(e.to_string()))?;
        build_planar_face(cap_pt, cap_n, &wire, &holes)
    };

    let new_cap_lo = rebuild_cap_face(&cap_lo, c_lo, t_a_lo, t_m_lo, t_b_lo)?;
    let new_cap_hi = rebuild_cap_face(&cap_hi, c_hi, t_a_hi, t_m_hi, t_b_hi)?;

    // Assemble final face list: untouched faces + modified side/cap faces + cylinder face.
    let mut final_faces = Vec::with_capacity(all_faces.len() - strip_faces.len() + 1);
    for f in &all_faces {
        if f.as_shape().is_same(face_a.as_shape())
            || f.as_shape().is_same(face_b.as_shape())
            || f.as_shape().is_same(cap_lo.as_shape())
            || f.as_shape().is_same(cap_hi.as_shape())
            || is_strip(f)
        {
            continue;
        }
        final_faces.push(f.clone());
    }
    final_faces.push(new_face_a);
    final_faces.push(new_face_b);
    final_faces.push(new_cap_lo);
    final_faces.push(new_cap_hi);
    final_faces.push(cyl_face);

    sew_faces_to_solid(&final_faces)
}

// ============================================================================
// 1. full_round
// ============================================================================

/// Replaces `middle` by a full-round surface tangent to `side_a`, `middle`, and `side_b`.
pub fn full_round(solid: &Shape, side_a: &Face, middle: &Face, side_b: &Face) -> Result<Shape> {
    if side_a.as_shape().is_same(middle.as_shape())
        || side_b.as_shape().is_same(middle.as_shape())
        || side_a.as_shape().is_same(side_b.as_shape())
    {
        return Err(Error::Domain(
            "full_round requires three distinct faces",
        ));
    }
    let flat = Unplaced::new(solid).map_err(|e| Error::Message(e.to_string()))?;
    let work = flat.shape();
    let map_face = |f: &Face| -> Result<Face> {
        if flat.is_unchanged() {
            Ok(f.clone())
        } else {
            let s = flat
                .copy_of(f.as_shape())
                .ok_or(Error::Domain("face does not belong to solid"))?;
            Ok(to_face(&s)?)
        }
    };
    let fa = map_face(side_a)?;
    let fm = map_face(middle)?;
    let fb = map_face(side_b)?;
    full_round_unplaced(work, &fa, &fm, &fb)
}

fn full_round_unplaced(solid: &Shape, side_a: &Face, middle: &Face, side_b: &Face) -> Result<Shape> {
    let vol_sign = if shape_volume(solid) < 0.0 { -1.0 } else { 1.0 };

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(solid, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    let ea_list = shared_edges(side_a, middle, &ef);
    let eb_list = shared_edges(side_b, middle, &ef);
    if ea_list.is_empty() || eb_list.is_empty() {
        return Err(Error::Domain(
            "full_round middle face must share an edge with both side_a and side_b",
        ));
    }

    let (pa, na) = planar_face_plane(side_a, vol_sign)
        .ok_or(Error::NotImplemented("full_round requires planar faces"))?;
    let (pm, nm) = planar_face_plane(middle, vol_sign)
        .ok_or(Error::NotImplemented("full_round requires planar faces"))?;
    let (pb, nb) = planar_face_plane(side_b, vol_sign)
        .ok_or(Error::NotImplemented("full_round requires planar faces"))?;

    let (ea_p0, _, axis) = straight_edge_endpoints(&ea_list[0])
        .ok_or(Error::NotImplemented("full_round requires straight shared edges"))?;
    let (eb_p0, _, eb_dir) = straight_edge_endpoints(&eb_list[0])
        .ok_or(Error::NotImplemented("full_round requires straight shared edges"))?;
    if axis.crossed(&eb_dir).magnitude() > 1e-6 {
        return Err(Error::NotImplemented(
            "full_round side edges must be parallel",
        ));
    }

    // Build 2D section frame perpendicular to `axis`.
    let origin_2d = pm;
    let u_dir = nm.normalized()?;
    let v_dir = axis.crossed(&u_dir).normalized()?;
    let proj_n = |n: &Vec3| -> (f64, f64) { (n.dot(&u_dir), n.dot(&v_dir)) };
    let proj_c = |p: &Pnt, n: &Vec3| -> f64 { Vec3::from_points(&origin_2d, p).dot(n) };

    let (nau, nav) = proj_n(&na);
    let (nmu, nmv) = proj_n(&nm);
    let (nbu, nbv) = proj_n(&nb);
    let ca = proj_c(&pa, &na);
    let cm = proj_c(&pm, &nm);
    let cb = proj_c(&pb, &nb);

    // Solve C · n_i + R = c_i for i in {a, m, b}.
    let sol = solve_3x3(
        [[nau, nav, 1.0], [nmu, nmv, 1.0], [nbu, nbv, 1.0]],
        [ca, cm, cb],
    )
    .ok_or(Error::Domain(
        "no circle is simultaneously tangent to side_a, middle, and side_b",
    ))?;
    let (cu, cv, radius) = (sol[0], sol[1], sol[2]);
    if !radius.is_finite() || radius <= 1e-7 {
        return Err(Error::Domain(
            "full_round tangent circle radius is non-positive",
        ));
    }

    let t_a_2d = (cu + radius * nau, cv + radius * nav);
    let t_m_2d = (cu + radius * nmu, cv + radius * nmv);
    let t_b_2d = (cu + radius * nbu, cv + radius * nbv);

    // Verify t_m_2d lies strictly between e_a and e_b on `middle`.
    let to_2d = |p: &Pnt| -> (f64, f64) {
        let d = Vec3::from_points(&origin_2d, p);
        (d.dot(&u_dir), d.dot(&v_dir))
    };
    let ea_2d = to_2d(&ea_p0);
    let eb_2d = to_2d(&eb_p0);
    let dm_x = eb_2d.0 - ea_2d.0;
    let dm_y = eb_2d.1 - ea_2d.1;
    let dm2 = dm_x * dm_x + dm_y * dm_y;
    if dm2 <= 1e-18 {
        return Err(Error::Domain("degenerate middle face width"));
    }
    let s_m = ((t_m_2d.0 - ea_2d.0) * dm_x + (t_m_2d.1 - ea_2d.1) * dm_y) / dm2;
    if s_m <= 1e-7 || s_m >= 1.0 - 1e-7 {
        return Err(Error::Domain("full_round contact does not lie on middle face"));
    }

    replace_planar_strip_with_cylinder(
        solid,
        vol_sign,
        side_a,
        side_b,
        std::slice::from_ref(middle),
        axis,
        origin_2d,
        u_dir,
        v_dir,
        (cu, cv),
        radius,
        t_a_2d,
        t_m_2d,
        t_b_2d,
        true,
    )
}

// ============================================================================
// 2. fillet_faces
// ============================================================================

/// Rounds between `face_a` and `face_b` (which need not share an edge) by a rolling ball of `radius`.
pub fn fillet_faces(solid: &Shape, face_a: &Face, face_b: &Face, radius: f64) -> Result<Shape> {
    if !radius.is_finite() || radius <= 1e-9 {
        return Err(Error::Domain("fillet_faces radius must be positive"));
    }
    if face_a.as_shape().is_same(face_b.as_shape()) {
        return Err(Error::Domain("fillet_faces requires two distinct faces"));
    }
    let flat = Unplaced::new(solid).map_err(|e| Error::Message(e.to_string()))?;
    let work = flat.shape();
    let map_face = |f: &Face| -> Result<Face> {
        if flat.is_unchanged() {
            Ok(f.clone())
        } else {
            let s = flat
                .copy_of(f.as_shape())
                .ok_or(Error::Domain("face does not belong to solid"))?;
            Ok(to_face(&s)?)
        }
    };
    let fa = map_face(face_a)?;
    let fb = map_face(face_b)?;
    fillet_faces_unplaced(work, &fa, &fb, radius)
}

fn fillet_faces_unplaced(solid: &Shape, face_a: &Face, face_b: &Face, radius: f64) -> Result<Shape> {
    let vol_sign = if shape_volume(solid) < 0.0 { -1.0 } else { 1.0 };

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(solid, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    // If face_a and face_b share edge(s), delegate directly to standard MakeFillet.
    let direct = shared_edges(face_a, face_b, &ef);
    if !direct.is_empty() {
        let mut mf = MakeFillet::new(solid.clone());
        for e in &direct {
            mf.add_radius(radius, e);
        }
        mf.build();
        if !mf.is_done() {
            return Err(mf
                .last_error()
                .cloned()
                .unwrap_or(Error::Construction("fillet_faces on shared edge failed")));
        }
        return Ok(mf.shape()?.clone());
    }

    // Non-adjacent faces: planar-strip rolling-ball blend (e.g., across a chamfer or bridge faces).
    let (pa, na) = planar_face_plane(face_a, vol_sign)
        .ok_or(Error::NotImplemented("fillet_faces across non-adjacent faces requires planar faces"))?;
    let (pb, nb) = planar_face_plane(face_b, vol_sign)
        .ok_or(Error::NotImplemented("fillet_faces across non-adjacent faces requires planar faces"))?;

    let cross_ab = na.crossed(&nb);
    let cross_mag = cross_ab.magnitude();
    if cross_mag <= 1e-9 {
        return Err(Error::Domain("fillet_faces faces are parallel"));
    }
    let axis = cross_ab.scaled(1.0 / cross_mag);

    // Build 2D section frame perpendicular to `axis`.
    let u_dir = na.normalized()?;
    let v_dir = axis.crossed(&u_dir).normalized()?;
    let origin_2d = pa;

    let proj_n = |n: &Vec3| -> (f64, f64) { (n.dot(&u_dir), n.dot(&v_dir)) };
    let proj_c = |p: &Pnt, n: &Vec3| -> f64 { Vec3::from_points(&origin_2d, p).dot(n) };
    let to_2d = |p: &Pnt| -> (f64, f64) {
        let d = Vec3::from_points(&origin_2d, p);
        (d.dot(&u_dir), d.dot(&v_dir))
    };

    let (nau, nav) = proj_n(&na);
    let (nbu, nbv) = proj_n(&nb);
    let ca = proj_c(&pa, &na);
    let cb = proj_c(&pb, &nb);

    // Determine convexity using representative vertices of face_a and face_b.
    let face_centroid = |f: &Face| -> Pnt {
        let mut sx = 0.0;
        let mut sy = 0.0;
        let mut sz = 0.0;
        let mut cnt = 0usize;
        let mut vm = IndexedMapOfShape::new();
        top_exp::map_shapes(f.as_shape(), ShapeEnum::Vertex, &mut vm);
        for i in 1..=vm.extent() {
            if let Ok(v) = to_vertex(vm.find_key(i)) {
                let p = brep_tool::pnt(&v);
                sx += p.x();
                sy += p.y();
                sz += p.z();
                cnt += 1;
            }
        }
        if cnt == 0 {
            Pnt::new(0.0, 0.0, 0.0)
        } else {
            Pnt::new(sx / cnt as f64, sy / cnt as f64, sz / cnt as f64)
        }
    };
    let mid_a = face_centroid(face_a);
    let mid_b = face_centroid(face_b);
    let d_b_on_a = Vec3::from_points(&pa, &mid_b).dot(&na);
    let d_a_on_b = Vec3::from_points(&pb, &mid_a).dot(&nb);
    let is_convex = if d_b_on_a < -1e-7 && d_a_on_b < -1e-7 {
        true
    } else if d_b_on_a > 1e-7 && d_a_on_b > 1e-7 {
        false
    } else {
        return Err(Error::Domain(
            "could not determine convex/concave orientation between face_a and face_b",
        ));
    };

    // Solve 2x2 system for cylinder center C_2d:
    // Convex:  C · n_a = ca - radius,  C · n_b = cb - radius
    // Concave: C · n_a = ca + radius,  C · n_b = cb + radius
    let sign = if is_convex { -1.0 } else { 1.0 };
    let rhs_a = ca + sign * radius;
    let rhs_b = cb + sign * radius;
    let det = nau * nbv - nav * nbu;
    if det.abs() <= 1e-12 {
        return Err(Error::Domain("parallel faces in fillet_faces"));
    }
    let cu = (rhs_a * nbv - nav * rhs_b) / det;
    let cv = (nau * rhs_b - rhs_a * nbu) / det;

    let (t_a_2d, t_b_2d) = if is_convex {
        ((cu + radius * nau, cv + radius * nav), (cu + radius * nbu, cv + radius * nbv))
    } else {
        ((cu - radius * nau, cv - radius * nav), (cu - radius * nbu, cv - radius * nbv))
    };
    // Midpoint direction on the rolling-ball arc (bisector of outward/inward contact normals).
    let (bis_u, bis_v) = {
        let su = (t_a_2d.0 - cu) + (t_b_2d.0 - cu);
        let sv = (t_a_2d.1 - cv) + (t_b_2d.1 - cv);
        let l = su.hypot(sv);
        if l <= 1e-12 {
            return Err(Error::Domain("degenerate fillet_faces bisector"));
        }
        (su / l, sv / l)
    };
    let t_mid_2d = (cu + radius * bis_u, cv + radius * bis_v);

    // Find the consumed strip of intermediate planar faces between face_a and face_b whose
    // shared edges are parallel to `axis` and whose vertices lie on the cut-off side of the ball.
    let all_faces = collect_faces(solid);
    let idx_a = all_faces
        .iter()
        .position(|f| f.as_shape().is_same(face_a.as_shape()))
        .ok_or(Error::Domain("face_a not found in solid"))?;
    let idx_b = all_faces
        .iter()
        .position(|f| f.as_shape().is_same(face_b.as_shape()))
        .ok_or(Error::Domain("face_b not found in solid"))?;

    // Build adjacency along straight edges parallel to `axis`.
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); all_faces.len()];
    for i in 1..=ef.extent() {
        let Ok(e) = to_edge(ef.find_key(i)) else { continue };
        let Some((_, _, ed)) = straight_edge_endpoints(&e) else { continue };
        if ed.crossed(&axis).magnitude() > 1e-6 {
            continue;
        }
        let flist = ef.find_from_index(i);
        if flist.len() != 2 {
            continue;
        }
        let Some(fa_i) = all_faces.iter().position(|f| f.as_shape().is_same(&flist[0])) else {
            continue;
        };
        let Some(fb_i) = all_faces.iter().position(|f| f.as_shape().is_same(&flist[1])) else {
            continue;
        };
        if !adj[fa_i].contains(&fb_i) {
            adj[fa_i].push(fb_i);
        }
        if !adj[fb_i].contains(&fa_i) {
            adj[fb_i].push(fa_i);
        }
    }

    // Check if an intermediate face lies strictly in the consumed zone of the rolling ball.
    let face_in_consumed_zone = |f: &Face| -> bool {
        let Some((_, n)) = planar_face_plane(f, vol_sign) else {
            return false;
        };
        if n.dot(&axis).abs() > 1e-6 {
            return false;
        }
        let mut vm = IndexedMapOfShape::new();
        top_exp::map_shapes(f.as_shape(), ShapeEnum::Vertex, &mut vm);
        if vm.extent() == 0 {
            return false;
        }
        for i in 1..=vm.extent() {
            let Ok(v) = to_vertex(vm.find_key(i)) else { return false };
            let p2 = to_2d(&brep_tool::pnt(&v));
            let dx = p2.0 - cu;
            let dy = p2.1 - cv;
            let dist = dx.hypot(dy);
            let along_bis = dx * bis_u + dy * bis_v;
            if is_convex {
                if dist <= radius + 1e-7 || along_bis <= 0.0 {
                    return false;
                }
            } else if dist >= radius - 1e-7 || along_bis <= 0.0 {
                return false;
            }
        }
        true
    };

    // BFS from idx_a to idx_b through faces in the consumed zone.
    let mut parent: Vec<Option<usize>> = vec![None; all_faces.len()];
    let mut visited: HashSet<usize> = HashSet::new();
    let mut queue = VecDeque::new();
    visited.insert(idx_a);
    queue.push_back(idx_a);
    let mut found = false;
    while let Some(u) = queue.pop_front() {
        for &v in &adj[u] {
            if v == idx_b && u != idx_a {
                parent[v] = Some(u);
                found = true;
                break;
            }
            if !visited.contains(&v) && v != idx_b && face_in_consumed_zone(&all_faces[v]) {
                visited.insert(v);
                parent[v] = Some(u);
                queue.push_back(v);
            }
        }
        if found {
            break;
        }
    }
    if !found {
        return Err(Error::Domain(
            "rolling ball of given radius does not cleanly bridge face_a and face_b",
        ));
    }
    let mut strip_indices = Vec::new();
    let mut cur = parent[idx_b];
    while let Some(u) = cur {
        if u == idx_a {
            break;
        }
        strip_indices.push(u);
        cur = parent[u];
    }
    strip_indices.reverse();
    let strip_faces: Vec<Face> = strip_indices.into_iter().map(|i| all_faces[i].clone()).collect();
    if strip_faces.is_empty() {
        return Err(Error::Domain("no intermediate strip found between face_a and face_b"));
    }

    replace_planar_strip_with_cylinder(
        solid,
        vol_sign,
        face_a,
        face_b,
        &strip_faces,
        axis,
        origin_2d,
        u_dir,
        v_dir,
        (cu, cv),
        radius,
        t_a_2d,
        t_mid_2d,
        t_b_2d,
        is_convex,
    )
}

// ============================================================================
// 3. fillet_g2 (Hartmann order-2 curvature-continuous blend)
// ============================================================================

/// Exact center radius of curvature of the Hartmann order-2 G2 blend section with leg length `d`,
/// interior wedge angle `alpha`, and parameter `c = 1 - w > 0`.
#[allow(dead_code)]
pub(crate) fn hartmann_g2_center_radius(c: f64, alpha: f64, d: f64) -> f64 {
    let half = 0.5 * alpha;
    let factor = d * half.sin().powi(2) / half.cos();
    factor * c * (3.0 * c + 5.0).powi(2) / (8.0 * (c + 1.0) * (c + 2.0))
}

/// Solves for the unique `c = 1 - w > 0` such that `hartmann_g2_center_radius(c, alpha, d) == center`.
pub(crate) fn solve_hartmann_g2_c(alpha: f64, d: f64, center: f64) -> Result<f64> {
    if !center.is_finite() || center <= 1e-12 {
        return Err(Error::Domain("fillet_g2 center radius must be positive"));
    }
    let half = 0.5 * alpha;
    let factor = d * half.sin().powi(2) / half.cos();
    if !factor.is_finite() || factor <= 1e-12 {
        return Err(Error::Domain("degenerate dihedral angle in fillet_g2"));
    }
    // Solve g(c) = c * (3c + 5)^2 / (8 (c + 1) (c + 2)) = target := center / factor.
    // Equivalent to cubic: 9 c^3 + (30 - 8t) c^2 + (25 - 24t) c - 16t = 0, strictly increasing for c > 0.
    let target = center / factor;
    let eval = |c: f64| -> (f64, f64) {
        let f = 9.0 * c * c * c + (30.0 - 8.0 * target) * c * c + (25.0 - 24.0 * target) * c
            - 16.0 * target;
        let df = 27.0 * c * c + 2.0 * (30.0 - 8.0 * target) * c + (25.0 - 24.0 * target);
        (f, df)
    };
    let mut lo = 0.0_f64;
    let mut hi = (target * 2.0).max(1.0);
    while eval(hi).0 < 0.0 {
        lo = hi;
        hi *= 2.0;
        if hi > 1e12 {
            return Err(Error::Domain("fillet_g2 center radius out of representable range"));
        }
    }
    let mut c = 0.5 * (lo + hi);
    for _ in 0..80 {
        let (f, df) = eval(c);
        if f > 0.0 {
            hi = c;
        } else {
            lo = c;
        }
        if f.abs() <= 1e-14 * (1.0 + target) || (hi - lo) <= 1e-15 * (1.0 + c) {
            break;
        }
        let next = if df.abs() > 1e-18 { c - f / df } else { 0.5 * (lo + hi) };
        c = if next > lo && next < hi { next } else { 0.5 * (lo + hi) };
    }
    if !c.is_finite() || c <= 1e-12 {
        return Err(Error::Domain("fillet_g2 thumbweight out of domain"));
    }
    Ok(c)
}

/// Exact rational quintic Bézier representation of the Hartmann order-2 G2 section for `c = 1 - w > 0`.
pub(crate) fn hartmann_g2_bezier_section(c: f64) -> BlendSection {
    let p = (c * c) / (1.0 + c * c);
    let w1 = (1.0 + c * c) / (5.0 * c);
    BlendSection::Bezier {
        poles: vec![
            (1.0, 0.0),
            (p, 0.0),
            (0.0, 0.0),
            (0.0, 0.0),
            (0.0, p),
            (0.0, 1.0),
        ],
        weights: Some(vec![1.0, w1, 0.1, 0.1, w1, 1.0]),
    }
}

/// Rounds `edges` by a curvature-continuous (G2) Hartmann order-2 blend whose tangent offset is
/// `offset` (meeting each face where a rolling ball of radius `offset` touches it) and whose
/// radius of curvature at the middle is `center`.
pub fn fillet_g2(solid: &Shape, edges: &[Edge], offset: f64, center: f64) -> Result<Shape> {
    if edges.is_empty() {
        return Err(Error::Domain("fillet_g2 requires at least one edge"));
    }
    if !offset.is_finite() || offset <= 1e-9 {
        return Err(Error::Domain("fillet_g2 offset must be positive"));
    }
    if !center.is_finite() || center <= 1e-9 {
        return Err(Error::Domain("fillet_g2 center radius must be positive"));
    }

    let flat = Unplaced::new(solid).map_err(|e| Error::Message(e.to_string()))?;
    let work = flat.shape();
    let vol_sign = if shape_volume(work) < 0.0 { -1.0 } else { 1.0 };

    let work_edges: Vec<Edge> = edges
        .iter()
        .map(|e| -> Result<Edge> {
            if flat.is_unchanged() {
                Ok(e.clone())
            } else {
                let s = flat
                    .copy_of(e.as_shape())
                    .ok_or(Error::Domain("edge does not belong to solid"))?;
                Ok(to_edge(&s)?)
            }
        })
        .collect::<Result<_>>()?;

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(work, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    // Fast exact direct B-rep builder for prism side edges (avoids BOP sliver failures).
    if let Some(res) = try_fillet_g2_prism(work, vol_sign, &work_edges, &ef, offset, center) {
        return res;
    }

    let mut mf = MakeFillet::new(work.clone());
    for e in &work_edges {
        let idx = ef.find_index(e.as_shape());
        if idx == 0 {
            return Err(Error::Domain("edge not found in solid"));
        }
        let faces = ef.find_from_index(idx);
        if faces.len() != 2 {
            return Err(Error::Domain(
                "fillet_g2 requires a manifold edge shared by two faces",
            ));
        }
        let f1 = to_face(&faces[0])?;
        let f2 = to_face(&faces[1])?;
        let (Some((_, n1)), Some((_, n2))) =
            (planar_face_plane(&f1, vol_sign), planar_face_plane(&f2, vol_sign))
        else {
            return Err(Error::NotImplemented(
                "fillet_g2 on curved faces is not yet implemented",
            ));
        };
        let ndot = n1.dot(&n2).clamp(-1.0 + 1e-12, 1.0 - 1e-12);
        let alpha = PI - ndot.acos();
        if alpha <= 1e-6 || alpha >= PI - 1e-6 {
            return Err(Error::Domain("fillet_g2 faces are smooth or degenerate"));
        }
        let d = offset / (0.5 * alpha).tan();
        let c = solve_hartmann_g2_c(alpha, d, center)?;
        let section = hartmann_g2_bezier_section(c);
        mf.add_section(section, d, d, e, None)?;
    }
    mf.build();
    if !mf.is_done() {
        return Err(mf
            .last_error()
            .cloned()
            .unwrap_or(Error::Construction("fillet_g2 build failed")));
    }
    Ok(mf.shape()?.clone())
}

/// Exact direct B-rep builder for `fillet_g2` on parallel prism side edges between planar caps.
/// Returns `None` if the solid/edges are not a matching planar prism configuration (so the caller
/// can fall back to `MakeFillet::add_section`).
fn try_fillet_g2_prism(
    solid: &Shape,
    vol_sign: f64,
    edges: &[Edge],
    ef: &IndexedDataMapOfShapeListOfShape,
    offset: f64,
    center: f64,
) -> Option<Result<Shape>> {
    // Deduplicate edges while preserving deterministic order.
    let mut uniq_edges: Vec<Edge> = Vec::with_capacity(edges.len());
    for e in edges {
        if !uniq_edges.iter().any(|u| u.as_shape().is_same(e.as_shape())) {
            uniq_edges.push(e.clone());
        }
    }
    if uniq_edges.is_empty() {
        return None;
    }

    // Check that all edges are straight, parallel to a common axis, and span the same axial range.
    let (p0_ref, p1_ref, axis) = straight_edge_endpoints(&uniq_edges[0])?;
    let origin = p0_ref;
    let proj_z = |p: &Pnt| Vec3::from_points(&origin, p).dot(&axis);
    let (z_lo, z_hi) = {
        let a = proj_z(&p0_ref);
        let b = proj_z(&p1_ref);
        if a < b { (a, b) } else { (b, a) }
    };
    let height = z_hi - z_lo;
    if height <= 1e-7 {
        return None;
    }

    struct EdgePlan {
        edge: Edge,
        p_lo: Pnt,
        p_hi: Pnt,
        f1: Face,
        f2: Face,
        n1: Vec3,
        n2: Vec3,
        d: f64,
        c: f64,
    }

    let mut plans = Vec::with_capacity(uniq_edges.len());
    for e in &uniq_edges {
        let (ep0, ep1, ed) = straight_edge_endpoints(e)?;
        if ed.crossed(&axis).magnitude() > 1e-6 {
            return None;
        }
        let za = proj_z(&ep0);
        let zb = proj_z(&ep1);
        let (p_lo, p_hi, elo, ehi) = if za < zb {
            (ep0, ep1, za, zb)
        } else {
            (ep1, ep0, zb, za)
        };
        if (elo - z_lo).abs() > 1e-5 || (ehi - z_hi).abs() > 1e-5 {
            return None;
        }
        let idx = ef.find_index(e.as_shape());
        if idx == 0 {
            return None;
        }
        let faces = ef.find_from_index(idx);
        if faces.len() != 2 {
            return None;
        }
        let f1 = to_face(&faces[0]).ok()?;
        let f2 = to_face(&faces[1]).ok()?;
        let (_, n1) = planar_face_plane(&f1, vol_sign)?;
        let (_, n2) = planar_face_plane(&f2, vol_sign)?;
        if n1.dot(&axis).abs() > 1e-6 || n2.dot(&axis).abs() > 1e-6 {
            return None;
        }
        let ndot = n1.dot(&n2).clamp(-1.0 + 1e-12, 1.0 - 1e-12);
        let alpha = PI - ndot.acos();
        if alpha <= 1e-6 || alpha >= PI - 1e-6 {
            return Some(Err(Error::Domain("fillet_g2 faces are smooth or degenerate")));
        }
        let d = offset / (0.5 * alpha).tan();
        let c = match solve_hartmann_g2_c(alpha, d, center) {
            Ok(val) => val,
            Err(err) => return Some(Err(err)),
        };
        plans.push(EdgePlan {
            edge: e.clone(),
            p_lo,
            p_hi,
            f1,
            f2,
            n1,
            n2,
            d,
            c,
        });
    }

    // Locate the two planar cap faces perpendicular to `axis` at z_lo and z_hi.
    let all_faces = collect_faces(solid);
    let mut cap_lo: Option<Face> = None;
    let mut cap_hi: Option<Face> = None;
    for f in &all_faces {
        let Some((pt, n)) = planar_face_plane(f, vol_sign) else {
            continue;
        };
        if n.crossed(&axis).magnitude() > 1e-6 {
            continue;
        }
        let z = proj_z(&pt);
        if (z - z_lo).abs() <= 1e-5 {
            if cap_lo.is_some() {
                return None;
            }
            cap_lo = Some(f.clone());
        } else if (z - z_hi).abs() <= 1e-5 {
            if cap_hi.is_some() {
                return None;
            }
            cap_hi = Some(f.clone());
        }
    }
    let cap_lo = cap_lo?;
    let cap_hi = cap_hi?;

    // Helper: compute unit direction along cap from corner into side face `f` along straight cap edge.
    let cap_edge_dir_into = |face: &Face, shared_e: &Edge, corner_lo: &Pnt| -> Option<(Vec3, f64)> {
        let (outer, _) = split_face_wires(face);
        let edges = wire_ordered_edges(&outer, face).ok()?;
        let n = edges.len();
        let idx = edges
            .iter()
            .position(|(e, _, _)| e.as_shape().is_same(shared_e.as_shape()))?;
        for &nb_idx in &[(idx + n - 1) % n, (idx + 1) % n] {
            let (_, p0, p1) = &edges[nb_idx];
            if p0.distance(corner_lo) <= 1e-5 {
                let v = Vec3::from_points(p0, p1);
                let l = v.magnitude();
                if l > 1e-9 && v.dot(&axis).abs() <= 1e-5 * l {
                    return Some((v.scaled(1.0 / l), l));
                }
            } else if p1.distance(corner_lo) <= 1e-5 {
                let v = Vec3::from_points(p1, p0);
                let l = v.magnitude();
                if l > 1e-9 && v.dot(&axis).abs() <= 1e-5 * l {
                    return Some((v.scaled(1.0 / l), l));
                }
            }
        }
        None
    };

    // Build G2 blend faces and collect contact points per plan.
    struct BlendGeom {
        edge: Edge,
        p_lo: Pnt,
        p_hi: Pnt,
        f1: Face,
        f2: Face,
        w1: Vec3,
        w2: Vec3,
        d: f64,
        c: f64,
        t1_lo: Pnt,
        t1_hi: Pnt,
        t2_lo: Pnt,
        t2_hi: Pnt,
    }

    let shift_pt = |p: &Pnt, dir: &Vec3, dist: f64| -> Pnt {
        Pnt::new(
            p.x() + dir.x() * dist,
            p.y() + dir.y() * dist,
            p.z() + dir.z() * dist,
        )
    };

    let mut geoms = Vec::with_capacity(plans.len());
    let mut g2_faces = Vec::with_capacity(plans.len());

    for plan in &plans {
        let (w1, len1) = cap_edge_dir_into(&plan.f1, &plan.edge, &plan.p_lo)?;
        let (w2, len2) = cap_edge_dir_into(&plan.f2, &plan.edge, &plan.p_lo)?;
        if plan.d >= len1 - 1e-7 || plan.d >= len2 - 1e-7 {
            return Some(Err(Error::Domain("fillet_g2 offset does not fit on adjacent face")));
        }
        let is_convex = plan.n1.dot(&w2) < -1e-7 && plan.n2.dot(&w1) < -1e-7;
        let is_concave = plan.n1.dot(&w2) > 1e-7 && plan.n2.dot(&w1) > 1e-7;
        if !is_convex && !is_concave {
            return None;
        }

        let t1_lo = shift_pt(&plan.p_lo, &w1, plan.d);
        let t1_hi = shift_pt(&plan.p_hi, &w1, plan.d);
        let t2_lo = shift_pt(&plan.p_lo, &w2, plan.d);
        let t2_hi = shift_pt(&plan.p_hi, &w2, plan.d);

        // Rational quintic Bézier poles and weights for Hartmann order-2 G2 section.
        let p_coeff = (plan.c * plan.c) / (1.0 + plan.c * plan.c);
        let wt1 = (1.0 + plan.c * plan.c) / (5.0 * plan.c);
        let ab = [
            (1.0, 0.0),
            (p_coeff, 0.0),
            (0.0, 0.0),
            (0.0, 0.0),
            (0.0, p_coeff),
            (0.0, 1.0),
        ];
        let wts = [1.0, wt1, 0.1, 0.1, wt1, 1.0];

        // Choose (u-direction) ordering so surface normal dS/du x dS/dv points outward!
        // At u=0..1, tangent dS/du roughly points from t1 to t2 (w2 - w1), dS/dv = axis.
        // Outward normal at midpoint roughly aligns with n1 + n2 (convex) or -(n1 + n2) (concave).
        let du_approx = w2.subtracted(&w1);
        let n_approx = du_approx.crossed(&axis);
        let target_out = if is_convex {
            plan.n1.added(&plan.n2)
        } else {
            plan.n1.added(&plan.n2).reversed()
        };
        let rev_u = n_approx.dot(&target_out) < 0.0;

        let mut poles = Vec::with_capacity(12);
        let mut weights = Vec::with_capacity(12);
        for k in 0..6 {
            let idx_k = if rev_u { 5 - k } else { k };
            let (a, b) = ab[idx_k];
            let p_lo_k = Pnt::new(
                plan.p_lo.x() + a * plan.d * w1.x() + b * plan.d * w2.x(),
                plan.p_lo.y() + a * plan.d * w1.y() + b * plan.d * w2.y(),
                plan.p_lo.z() + a * plan.d * w1.z() + b * plan.d * w2.z(),
            );
            let p_hi_k = Pnt::new(
                plan.p_hi.x() + a * plan.d * w1.x() + b * plan.d * w2.x(),
                plan.p_hi.y() + a * plan.d * w1.y() + b * plan.d * w2.y(),
                plan.p_hi.z() + a * plan.d * w1.z() + b * plan.d * w2.z(),
            );
            poles.push(p_lo_k);
            poles.push(p_hi_k);
            weights.push(wts[idx_k]);
            weights.push(wts[idx_k]);
        }

        let bsp = match BSplineSurface::new_rational(
            &poles,
            &weights,
            2,
            &[0.0, 1.0],
            &[0.0, height],
            &[6, 6],
            &[2, 2],
            5,
            1,
            false,
            false,
        ) {
            Ok(s) => Arc::new(Surface::BSpline(s)),
            Err(e) => return Some(Err(Error::Message(e.to_string()))),
        };
        let face = match MakeFace::surface_bounds(&bsp, 0.0, 1.0, 0.0, height, TOL)
            .and_then(|m| m.face_result().cloned())
        {
            Ok(f) => f,
            Err(e) => return Some(Err(Error::Message(e.to_string()))),
        };
        g2_faces.push(face);
        geoms.push(BlendGeom {
            edge: plan.edge.clone(),
            p_lo: plan.p_lo,
            p_hi: plan.p_hi,
            f1: plan.f1.clone(),
            f2: plan.f2.clone(),
            w1,
            w2,
            d: plan.d,
            c: plan.c,
            t1_lo,
            t1_hi,
            t2_lo,
            t2_hi,
        });
    }

    // Helper: make the rational quintic Bézier edge on a cap plane for a BlendGeom.
    let make_g2_cap_edge = |g: &BlendGeom, is_hi: bool, from_f1_to_f2: bool| -> Result<Edge> {
        let corner = if is_hi { g.p_hi } else { g.p_lo };
        let p_coeff = (g.c * g.c) / (1.0 + g.c * g.c);
        let wt1 = (1.0 + g.c * g.c) / (5.0 * g.c);
        let ab = [
            (1.0, 0.0),
            (p_coeff, 0.0),
            (0.0, 0.0),
            (0.0, 0.0),
            (0.0, p_coeff),
            (0.0, 1.0),
        ];
        let wts = vec![1.0, wt1, 0.1, 0.1, wt1, 1.0];
        let mut poles = Vec::with_capacity(6);
        for k in 0..6 {
            let idx = if from_f1_to_f2 { k } else { 5 - k };
            let (a, b) = ab[idx];
            poles.push(Pnt::new(
                corner.x() + a * g.d * g.w1.x() + b * g.d * g.w2.x(),
                corner.y() + a * g.d * g.w1.y() + b * g.d * g.w2.y(),
                corner.z() + a * g.d * g.w1.z() + b * g.d * g.w2.z(),
            ));
        }
        let bez = Arc::new(Curve::Bezier(
            BezierCurve::new_rational(poles, wts).map_err(|e| Error::Message(e.to_string()))?,
        ));
        MakeEdge::curve(&bez)
            .and_then(|m| m.edge().cloned())
            .map_err(|e| Error::Message(e.to_string()))
    };

    // Rebuild side faces that touch one or two blended edges.
    let mut final_faces: Vec<Face> = Vec::with_capacity(all_faces.len() + g2_faces.len());
    for f in &all_faces {
        if f.as_shape().is_same(cap_lo.as_shape()) || f.as_shape().is_same(cap_hi.as_shape()) {
            continue;
        }
        // Find all blended edges belonging to this side face.
        let mut replacements: Vec<(Edge, Pnt, Pnt)> = Vec::new();
        for g in &geoms {
            if f.as_shape().is_same(g.f1.as_shape()) {
                replacements.push((g.edge.clone(), g.t1_lo, g.t1_hi));
            } else if f.as_shape().is_same(g.f2.as_shape()) {
                replacements.push((g.edge.clone(), g.t2_lo, g.t2_hi));
            }
        }
        if replacements.is_empty() {
            final_faces.push(f.clone());
            continue;
        }
        let Some((plane_pt, n_out)) = planar_face_plane(f, vol_sign) else {
            return None;
        };
        let (outer, holes) = split_face_wires(f);
        let wire_edges = match wire_ordered_edges(&outer, f) {
            Ok(w) => w,
            Err(e) => return Some(Err(e)),
        };
        let n = wire_edges.len();
        // Map each original vertex of the outer wire to its moved position if it lies on a replaced edge.
        let mut new_verts: Vec<Pnt> = wire_edges.iter().map(|(_, p0, _)| *p0).collect();
        for (rep_e, t_lo, t_hi) in &replacements {
            let Some(idx) = wire_edges
                .iter()
                .position(|(e, _, _)| e.as_shape().is_same(rep_e.as_shape()))
            else {
                return None;
            };
            let (_, e_p0, e_p1) = &wire_edges[idx];
            let (m0, m1) = if proj_z(e_p0) < proj_z(e_p1) {
                (*t_lo, *t_hi)
            } else {
                (*t_hi, *t_lo)
            };
            new_verts[idx] = m0;
            new_verts[(idx + 1) % n] = m1;
        }
        // Rebuild edges from moved vertices; if an original edge was curved and untouched, keep it.
        let mut rebuilt = Vec::with_capacity(n);
        for k in 0..n {
            let moved0 = new_verts[k].distance(&wire_edges[k].1) > 1e-8;
            let moved1 = new_verts[(k + 1) % n].distance(&wire_edges[k].2) > 1e-8;
            if !moved0 && !moved1 {
                rebuilt.push(wire_edges[k].0.clone());
            } else {
                // Verify the trimmed cap edge didn't invert or collapse to zero.
                let orig_dir = Vec3::from_points(&wire_edges[k].1, &wire_edges[k].2);
                let new_dir = Vec3::from_points(&new_verts[k], &new_verts[(k + 1) % n]);
                if new_dir.magnitude() <= 1e-7 || new_dir.dot(&orig_dir) <= 0.0 {
                    return Some(Err(Error::Domain(
                        "fillet_g2 contacts cross on adjacent face",
                    )));
                }
                match make_line_edge(&new_verts[k], &new_verts[(k + 1) % n]) {
                    Ok(e) => rebuilt.push(e),
                    Err(err) => return Some(Err(err)),
                }
            }
        }
        let wire = match MakeWire::from_edges(&rebuilt).and_then(|m| m.wire().cloned()) {
            Ok(w) => w,
            Err(e) => return Some(Err(Error::Message(e.to_string()))),
        };
        match build_planar_face(plane_pt, n_out, &wire, &holes) {
            Ok(nf) => final_faces.push(nf),
            Err(err) => return Some(Err(err)),
        }
    }

    // Rebuild cap_lo and cap_hi: replace each blended corner vertex on the outer wire with its G2 curve.
    let rebuild_cap = |cap: &Face, is_hi: bool| -> Result<Face> {
        let (cap_pt, cap_n) =
            planar_face_plane(cap, vol_sign).ok_or(Error::Construction("cap not planar"))?;
        let (outer, holes) = split_face_wires(cap);
        let wire_edges = wire_ordered_edges(&outer, cap)?;
        let n = wire_edges.len();

        // For each vertex k (start of edge k, end of edge (k+n-1)%n), check if it matches a BlendGeom.
        let mut corner_match: Vec<Option<usize>> = vec![None; n];
        for k in 0..n {
            let vk = wire_edges[k].1;
            for (gi, g) in geoms.iter().enumerate() {
                let target = if is_hi { g.p_hi } else { g.p_lo };
                if vk.distance(&target) <= 1e-5 {
                    corner_match[k] = Some(gi);
                    break;
                }
            }
        }

        let edge_on_face = |e: &Edge, f: &Face| -> bool {
            let idx = ef.find_index(e.as_shape());
            idx != 0
                && ef
                    .find_from_index(idx)
                    .iter()
                    .any(|fs| fs.is_same(f.as_shape()))
        };

        let mut new_edges = Vec::with_capacity(n + geoms.len());
        for k in 0..n {
            let prev_idx = (k + n - 1) % n;
            // If vertex k is blended, insert its G2 Bézier curve before edge k!
            if let Some(gi) = corner_match[k] {
                let g = &geoms[gi];
                let from_f1 = edge_on_face(&wire_edges[prev_idx].0, &g.f1)
                    && edge_on_face(&wire_edges[k].0, &g.f2);
                let from_f2 = edge_on_face(&wire_edges[prev_idx].0, &g.f2)
                    && edge_on_face(&wire_edges[k].0, &g.f1);
                if !from_f1 && !from_f2 {
                    return Err(Error::Construction("cap corner edges mismatch blended faces"));
                }
                new_edges.push(make_g2_cap_edge(g, is_hi, from_f1)?);
            }

            // Now emit edge k (trimmed at start if corner_match[k], trimmed at end if corner_match[(k+1)%n]).
            let start_g = corner_match[k];
            let end_g = corner_match[(k + 1) % n];
            if start_g.is_none() && end_g.is_none() {
                new_edges.push(wire_edges[k].0.clone());
            } else {
                let p_start = if let Some(gi) = start_g {
                    let g = &geoms[gi];
                    if edge_on_face(&wire_edges[k].0, &g.f1) {
                        if is_hi { g.t1_hi } else { g.t1_lo }
                    } else {
                        if is_hi { g.t2_hi } else { g.t2_lo }
                    }
                } else {
                    wire_edges[k].1
                };
                let p_end = if let Some(gi) = end_g {
                    let g = &geoms[gi];
                    if edge_on_face(&wire_edges[k].0, &g.f1) {
                        if is_hi { g.t1_hi } else { g.t1_lo }
                    } else {
                        if is_hi { g.t2_hi } else { g.t2_lo }
                    }
                } else {
                    wire_edges[k].2
                };
                let orig_dir = Vec3::from_points(&wire_edges[k].1, &wire_edges[k].2);
                let new_dir = Vec3::from_points(&p_start, &p_end);
                if new_dir.magnitude() <= 1e-7 || new_dir.dot(&orig_dir) <= 0.0 {
                    return Err(Error::Domain("fillet_g2 contacts cross on cap edge"));
                }
                new_edges.push(make_line_edge(&p_start, &p_end)?);
            }
        }
        let wire = MakeWire::from_edges(&new_edges)
            .and_then(|m| m.wire().cloned())
            .map_err(|e| Error::Message(e.to_string()))?;
        build_planar_face(cap_pt, cap_n, &wire, &holes)
    };

    match rebuild_cap(&cap_lo, false) {
        Ok(f) => final_faces.push(f),
        Err(err) => return Some(Err(err)),
    }
    match rebuild_cap(&cap_hi, true) {
        Ok(f) => final_faces.push(f),
        Err(err) => return Some(Err(err)),
    }
    final_faces.extend(g2_faces);

    Some(sew_faces_to_solid(&final_faces))
}
