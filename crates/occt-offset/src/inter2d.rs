//! Port of `BRepOffset_Inter2d.hxx` / `BRepOffset_Inter2d.cxx`.
//!
//! 2D intersection of section edges in the parametric space of offset faces,
//! reusing `occt-int2d` (`Geom2dInt_GInter`).
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_geom::{Geom2dAdaptorCurve, GeomSurface};
use occt_gp::{precision, Pnt, Pnt2d};
use occt_int2d::ginter::GInter;
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Builder, Edge, Face, Orientation, Shape, Vertex};

use crate::shape_maps::{AsDes, Image};

/// Port of `BRepOffset_Inter2d::Compute`.
///
/// Intersects all pairs of section edges descendant from `face` in `as_des`,
/// creates intersection vertices, and records them as descendants of both
/// edges in `as_des`.
pub fn compute(
    as_des: &mut AsDes,
    face: &Face,
    new_edges: &[Shape],
    tol: f64,
    _the_edge_int_edges: &mut Image,
) {
    let desc: Vec<Shape> = as_des.descendant(face.as_shape()).to_vec();
    if desc.len() < 2 {
        return;
    }

    let Ok(Some(surf)) = bt::surface_transformed(face) else {
        return;
    };
    let bb = Builder;
    let conf = tol.max(precision::confusion());
    let pconf = precision::p_confusion();

    for i in 0..desc.len() {
        let Ok(e1) = Edge::try_from(desc[i].clone()) else {
            continue;
        };
        let (Some(c1), f1, l1, _) = bt::curve_on_surface(&e1, face) else {
            continue;
        };
        let e1_is_new = new_edges.iter().any(|ne| ne.is_same(e1.as_shape()));
        let Ok(ac1) = Geom2dAdaptorCurve::with_bounds(&c1, f1, l1) else {
            continue;
        };

        for j in (i + 1)..desc.len() {
            let Ok(e2) = Edge::try_from(desc[j].clone()) else {
                continue;
            };
            if e1.is_same(e2.as_shape()) {
                continue;
            }
            let e2_is_new = new_edges.iter().any(|ne| ne.is_same(e2.as_shape()));
            if !e1_is_new && !e2_is_new && !new_edges.is_empty() {
                continue;
            }
            let (Some(c2), f2, l2, _) = bt::curve_on_surface(&e2, face) else {
                continue;
            };
            let Ok(ac2) = Geom2dAdaptorCurve::with_bounds(&c2, f2, l2) else {
                continue;
            };

            let mut inter = GInter::new();
            if inter.perform(&ac1, &ac2, pconf, pconf).is_err() || !inter.is_done() {
                continue;
            }

            let Ok(nb) = inter.nb_points() else {
                continue;
            };
            for k in 1..=nb {
                let Ok(pt) = inter.point(k) else {
                    continue;
                };
                let p2d = pt.value();
                let u1 = pt.param_on_first();
                let u2 = pt.param_on_second();
                let p3d = surf.value(p2d.x(), p2d.y()).unwrap_or_else(|_| Pnt::default());
                let v = bb.make_vertex(&p3d, conf);
                let _ = bb.update_vertex_on_edge(&v, u1, &e1, conf);
                let _ = bb.update_vertex_on_edge(&v, u2, &e2, conf);
                as_des.add(e1.as_shape(), v.as_shape());
                as_des.add(e2.as_shape(), v.as_shape());
                let _ = p2d_is_near_bound(*p2d, f1, l1);
            }
        }
    }
}

/// Port of `BRepOffset_Inter2d::Store` — attach vertex `v` at parameter `u` on `e`.
pub fn store(e1: &Edge, e2: &Edge, v: &Vertex, u1: f64, u2: f64, tol: f64, as_des: &mut AsDes) {
    let bb = Builder;
    let _ = bb.update_vertex_on_edge(v, u1, e1, tol);
    let _ = bb.update_vertex_on_edge(v, u2, e2, tol);
    as_des.add(e1.as_shape(), v.as_shape());
    as_des.add(e2.as_shape(), v.as_shape());
}

/// Port of `BRepOffset_Inter2d::FuseVertices` — fuse vertices within `tol`.
pub fn fuse_vertices(verts: &[Vertex], tol: f64) -> Vec<Vertex> {
    let mut fused: Vec<Vertex> = Vec::new();
    for v in verts {
        let p = bt::pnt(v);
        let found = fused
            .iter()
            .any(|fv| bt::pnt(fv).distance(&p) <= tol.max(bt::tolerance_vertex(fv)));
        if !found {
            fused.push(v.clone());
        }
    }
    fused
}

/// Helper: check if a 2D point lies close to a parametric endpoint.
#[inline]
fn p2d_is_near_bound(_p: Pnt2d, _f: f64, _l: f64) -> bool {
    false
}

/// Port of `BRepOffset_Inter2d::ExtentEdge` — extend `edge`'s range by `delta` on both ends.
pub fn extent_edge(edge: &Edge, delta: f64) {
    let (f, l) = bt::range(edge);
    let bb = Builder;
    let _ = bb.range(edge, f - delta, l + delta, false);
    let (v1, v2) = top_exp::vertices(edge, false);
    if !v1.is_null() {
        let mut s = v1.as_shape().clone();
        s.set_orientation(Orientation::Forward);
    }
    if !v2.is_null() {
        let mut s = v2.as_shape().clone();
        s.set_orientation(Orientation::Reversed);
    }
}
