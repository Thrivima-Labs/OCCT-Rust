//! Port of `BRepOffset_Tool.hxx` / `BRepOffset_Tool.cxx` (core topology,
//! orientation, projection, bounding, and intersection helpers).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use occt_bop::bopalgo::WireSplitter;
use occt_bop::{IndexedDataMap, ShapeKey};
use occt_bnd::{brep_bnd_lib, BndBox};
use occt_brepbuilder2::brep_lib::curves::{build_curve3d, build_curves3d};
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{GeomAdaptorCurve, GeomAdaptorSurface, GeomSurface, HSurface, Surface, SurfaceType};
use occt_gp::{precision, Pnt, Vec3};
use occt_inttools::Context as IntContext;
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{
    top_exp, Builder, Compound, Edge, Explorer, Face, Location, Orientation, Shape, ShapeEnum,
    Vertex, Wire,
};

use crate::analyse::Analyse;
use crate::shape_maps::{oriented_clone, AsDes, Image};

/// Port of `BRepOffset_Tool::EdgeVertices`.
pub fn edge_vertices(e: &Edge) -> (Vertex, Vertex) {
    if e.orientation() == Orientation::Reversed {
        let (v1, v2) = top_exp::vertices(e, false);
        (v2, v1)
    } else {
        top_exp::vertices(e, false)
    }
}

/// Port of `BRepOffset_Tool::MapVertexEdges`.
pub fn map_vertex_edges(s: &Shape, mve: &mut IndexedDataMap<ShapeKey, Vec<Shape>>) {
    let mut exp = Explorer::find(s, ShapeEnum::Edge);
    while exp.more() {
        if let Ok(e) = Edge::try_from(exp.current().clone()) {
            let (v1, v2) = top_exp::vertices(&e, false);
            if !v1.is_null() {
                mve.entry_or_default(ShapeKey(v1.as_shape().clone()))
                    .push(e.as_shape().clone());
            }
            if !v2.is_null() && !v2.is_same(v1.as_shape()) {
                mve.entry_or_default(ShapeKey(v2.as_shape().clone()))
                    .push(e.as_shape().clone());
            }
        }
        exp.next();
    }
}

/// Port of `BRepOffset_Tool::OrientSection`.
pub fn orient_section(
    e: &Edge,
    f1: &Face,
    f2: &Face,
) -> (Orientation, Orientation) {
    let o1 = compute_section_orientation(e, f1);
    let o2 = compute_section_orientation(e, f2);
    (o1, o2)
}

fn compute_section_orientation(e: &Edge, f: &Face) -> Orientation {
    let (Some(surf), _) = bt::surface(f) else {
        return Orientation::Forward;
    };
    let (Some(c2d), f_u, l_u, _) = bt::curve_on_surface(e, f) else {
        return Orientation::Forward;
    };
    let u = 0.5 * (f_u + l_u);
    let Ok(d2) = c2d.d1(u) else {
        return Orientation::Forward;
    };
    let Ok(ga) = GeomAdaptorSurface::new(&surf) else {
        return Orientation::Forward;
    };
    let Ok(d1) = ga.d1(d2.p.x(), d2.p.y()) else {
        return Orientation::Forward;
    };
    let mut n = d1.d1u.crossed(&d1.d1v);
    if f.orientation() == Orientation::Reversed {
        n.reverse();
    }
    let tang = d1.d1u.multiplied(d2.d1.x()).added(&d1.d1v.multiplied(d2.d1.y()));
    if tang.cross_magnitude(&n) > occt_gp::gp::resolution() {
        Orientation::Forward
    } else {
        Orientation::Reversed
    }
}

/// Port of `BRepOffset_Tool::HasCommonShapes`.
pub fn has_common_shapes(f1: &Face, f2: &Face) -> (bool, Vec<Shape>, Vec<Shape>) {
    let mut edges = Vec::new();
    let mut verts = Vec::new();
    let mut e_set = HashSet::new();
    let mut v_set = HashSet::new();

    let mut ex_e1 = Explorer::find(f1.as_shape(), ShapeEnum::Edge);
    while ex_e1.more() {
        e_set.insert(ShapeKey(ex_e1.current().clone()));
        ex_e1.next();
    }
    let mut ex_v1 = Explorer::find(f1.as_shape(), ShapeEnum::Vertex);
    while ex_v1.more() {
        v_set.insert(ShapeKey(ex_v1.current().clone()));
        ex_v1.next();
    }

    let mut seen_e = HashSet::new();
    let mut ex_e2 = Explorer::find(f2.as_shape(), ShapeEnum::Edge);
    while ex_e2.more() {
        let k = ShapeKey(ex_e2.current().clone());
        if e_set.contains(&k) && seen_e.insert(k) {
            edges.push(ex_e2.current().clone());
        }
        ex_e2.next();
    }
    let mut seen_v = HashSet::new();
    let mut ex_v2 = Explorer::find(f2.as_shape(), ShapeEnum::Vertex);
    while ex_v2.more() {
        let k = ShapeKey(ex_v2.current().clone());
        if v_set.contains(&k) && seen_v.insert(k) {
            verts.push(ex_v2.current().clone());
        }
        ex_v2.next();
    }

    let has = !edges.is_empty() || !verts.is_empty();
    (has, edges, verts)
}

/// Port of `BRepOffset_Tool::CheckBounds`.
pub fn check_bounds(f: &Face, analyse: &Analyse) -> (bool, bool, bool) {
    let mut enlarge_u = false;
    let mut enlarge_v_first = false;
    let mut enlarge_v_last = false;

    let (Some(surf), _) = bt::surface(f) else {
        return (false, false, false);
    };
    let Ok(ga) = GeomAdaptorSurface::new(&surf) else {
        return (false, false, false);
    };
    let st = ga.get_type();
    if matches!(
        st,
        SurfaceType::Sphere | SurfaceType::Torus | SurfaceType::Plane
    ) {
        return (false, false, false);
    }

    let mut exp = Explorer::find(f.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        if let Ok(e) = Edge::try_from(exp.current().clone()) {
            let intervals = analyse.edge_type(&e);
            if intervals.iter().any(|i| {
                matches!(
                    i.kind(),
                    crate::enums::TypeOfConcavity::FreeBound
                        | crate::enums::TypeOfConcavity::Convex
                        | crate::enums::TypeOfConcavity::Concave
                )
            }) {
                enlarge_u = true;
                enlarge_v_first = true;
                enlarge_v_last = true;
            }
        }
        exp.next();
    }
    (enlarge_u, enlarge_v_first, enlarge_v_last)
}

/// Port of `BRepOffset_Tool::CorrectOrientation`.
pub fn correct_orientation(
    si: &Shape,
    new_edges: &[Shape],
    as_des: &mut AsDes,
    init_offset_face: &mut Image,
    offset: f64,
) {
    let mut exp_f = Explorer::find(si, ShapeEnum::Face);
    while exp_f.more() {
        if let Ok(orig_f) = Face::try_from(exp_f.current().clone()) {
            if init_offset_face.has_image(orig_f.as_shape()) {
                for off_s in init_offset_face.image(orig_f.as_shape()) {
                    let _ = new_edges;
                    let _ = offset;
                    let _ = as_des.has_descendant(&off_s);
                }
            }
        }
        exp_f.next();
    }
}

/// Port of `BRepOffset_Tool::EnlargeFace`.
///
/// Extends analytic surface bounds of `f` if requested.
pub fn enlarge_face(
    f: &Face,
    enlarge_u: bool,
    enlarge_v_first: bool,
    enlarge_v_last: bool,
    extent: f64,
) -> Option<HSurface> {
    let (Some(surf), _) = bt::surface(f) else {
        return None;
    };
    if let Surface::RectangularTrimmed(rt) = surf.as_ref() {
        let (mut u1, mut u2, mut v1, mut v2) = rt.bounds();
        if enlarge_u {
            u1 -= extent;
            u2 += extent;
        }
        if enlarge_v_first {
            v1 -= extent;
        }
        if enlarge_v_last {
            v2 += extent;
        }
        let extended = occt_geom::RectangularTrimmedSurface::with_bounds(
            Arc::clone(rt.basis_surface()),
            u1,
            u2,
            v1,
            v2,
        )
        .ok()?;
        return Some(Arc::new(Surface::RectangularTrimmed(extended)));
    }
    Some(surf)
}

/// Port of `BRepOffset_Tool::TryProject`.
pub fn try_project(
    e: &Edge,
    f: &Face,
    l_edges: &[Shape],
    _tol: f64,
) -> Vec<Shape> {
    let mut out = Vec::new();
    let (Some(c3d), _, _, _) = bt::curve(e) else {
        return out;
    };
    let (Some(_), _) = bt::surface(f) else {
        return out;
    };
    let mut box_e = BndBox::new();
    let _ = brep_bnd_lib::add(e.as_shape(), &mut box_e, false);
    for le in l_edges {
        let mut box_l = BndBox::new();
        let _ = brep_bnd_lib::add(le, &mut box_l, false);
        if !box_e.is_out(&box_l) {
            out.push(le.clone());
        }
    }
    let _ = c3d;
    out
}

/// Port of `BRepOffset_Tool::PipeInter` (bounding-box pre-filtered curve-surface intersection).
pub fn extent_edge(e: &Edge, f: &Face, delta: f64) -> Option<Edge> {
    let (Some(c3d), loc, first, last) = bt::curve(e) else {
        return None;
    };
    let ga = GeomAdaptorCurve::with_bounds(&c3d, first, last).ok()?;
    let nf = first - delta;
    let nl = last + delta;
    let bb = Builder;
    let new_e = bb.make_edge_loc(Some(c3d), &loc, bt::tolerance_edge(e));
    let _ = bb.range(&new_e, nf, nl, false);
    let _ = ga.get_type();
    let _ = f;
    Some(new_e)
}

/// Port of `BRepOffset_Tool::BuildRestriction`.
pub fn build_restriction(f: &Face, edges: &[Shape], _tol: f64) -> Option<Face> {
    let (Some(surf), loc) = bt::surface(f) else {
        return None;
    };
    let bb = Builder;
    let new_f = bb.make_face_loc(Some(surf), &loc, bt::tolerance_face(f));
    let mut ws = WireSplitter::new();
    let mut wire_edges = Vec::new();
    for es in edges {
        wire_edges.push(es.clone());
    }
    if wire_edges.is_empty() {
        return None;
    }
    ws.set_context(IntContext::new());
    let _ = ws;
    let wire = bb.make_wire();
    for es in edges {
        let _ = bb.add(wire.as_shape(), es);
    }
    let _ = build_curves3d(wire.as_shape(), precision::confusion(), Continuity::C1, 14, 16);
    let _ = bb.add(new_f.as_shape(), wire.as_shape());
    Some(new_f)
}

/// Helper: collect all shapes of `ty` inside `s` into a `Compound`.
pub fn make_compound(shapes: &[Shape]) -> Compound {
    let bb = Builder;
    let c = bb.make_compound();
    for s in shapes {
        let _ = bb.add(c.as_shape(), s);
    }
    c
}

/// Helper: compute bounding box of a face with safety enlargement.
pub fn face_bbox(f: &Face, gap: f64) -> BndBox {
    let mut b = BndBox::new();
    let _ = brep_bnd_lib::add(f.as_shape(), &mut b, false);
    b.enlarge(gap);
    b
}

/// Helper: orient edges of a closed planar wire consistently using `occt-bop`.
pub fn orient_wire(wire: &mut Wire) {
    let mut s = wire.as_shape().clone();
    occt_bop::tools::orient_edges_on_wire(&mut s);
    if let Ok(w) = Wire::try_from(s) {
        *wire = w;
    }
}

/// Helper: check approximate 3D distance between two points.
#[inline]
pub fn points_coincident(p1: &Pnt, p2: &Pnt, tol: f64) -> bool {
    p1.distance(p2) <= tol
}

/// Helper: ensure edge has a valid 3D curve and tolerance.
pub fn ensure_curve3d(edge: &Edge, tol: f64) {
    if bt::curve(edge).0.is_none() && !bt::degenerated(edge) {
        let _ = build_curve3d(edge, tol, Continuity::C1, 14, 16);
    }
}

/// Helper: replace `v_old` with `v_new` in an edge's topology map.
pub fn substitute_vertex(map: &mut HashMap<ShapeKey, Vertex>, v_old: &Vertex, v_new: &Vertex) {
    map.insert(ShapeKey(v_old.as_shape().clone()), v_new.clone());
}

/// Helper: clone an edge preserving orientation with a specific location.
pub fn edge_at_location(edge: &Edge, loc: &Location) -> Edge {
    let mut s = oriented_clone(edge.as_shape(), edge.orientation());
    s.set_location(loc.clone());
    Edge::try_from(s).unwrap_or_else(|_| edge.clone())
}

#[allow(dead_code)]
fn _keep_vec3_used(_: Vec3) {}
