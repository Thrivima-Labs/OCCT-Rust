// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix.{hxx,cxx}
// Copyright (c) 2000-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix.{hxx,cxx}` top-level static healing functions.

use std::collections::HashMap;

use occt_bnd::BndBox;
use occt_brepadaptor::curve_on_surface::CurveOnSurface;
use occt_brepadaptor::{Curve2dAdaptor, SurfaceAdaptor};
use occt_brepbuilder2::brep_lib::regularity;
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorSurface, GeomCurve, Surface};
use occt_gp::{precision, Pnt, XYZ};
use occt_shapeanalysis::shape_build::{ShapeBuildEdge, ShapeBuildReShape};
use occt_shapeanalysis::shape_extend::Status;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Edge, Face, Orientation, Shape, ShapeEnum, Vertex};

use crate::edge::ShapeFixEdge;
use crate::shape::ShapeFixShape;

fn shape_key(s: &Shape) -> (usize, usize) {
    (s.tshape_addr(), s.location().hash_code() as usize)
}

/// `ShapeFix::SameParameter`.
pub fn same_parameter(shape: &Shape, enforce: bool, preci: f64) -> bool {
    let mut map_ef: HashMap<(usize, usize), Vec<Face>> = HashMap::new();
    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        if let Ok(face) = Face::try_from(exp_f.current().clone()) {
            let mut exp_e = Explorer::find(face.as_shape(), ShapeEnum::Edge);
            while exp_e.more() {
                if let Ok(edge) = Edge::try_from(exp_e.current().clone()) {
                    map_ef
                        .entry(shape_key(edge.as_shape()))
                        .or_default()
                        .push(face.clone());
                }
                exp_e.next();
            }
        }
        exp_f.next();
    }

    let b = Builder;
    let mut status = true;
    let iatol = preci > 0.0;
    let mut sfe = ShapeFixEdge::new();

    let mut ex = Explorer::find(shape, ShapeEnum::Edge);
    while ex.more() {
        if let Ok(edge) = Edge::try_from(ex.current().clone()) {
            let _tol = if !iatol {
                bt::tolerance_edge(&edge)
            } else {
                preci
            };
            if enforce {
                let _ = b.same_range(&edge, false);
                let _ = b.same_parameter(&edge, false);
            }
            if let Some(faces) = map_ef.get(&shape_key(edge.as_shape())) {
                for f in faces {
                    sfe.fix_same_parameter_face(&edge, f, -1.0);
                }
            } else {
                sfe.fix_same_parameter(&edge, -1.0);
            }
            if !bt::same_parameter(&edge) {
                status = false;
                let _ = b.same_range(&edge, false);
                let _ = b.same_parameter(&edge, false);
            } else {
                let _ = sfe.status(Status::Ok);
            }
        }
        ex.next();
    }

    // Update tolerance of edges on planes (ProSTEP TR8 Motor.rle face 710).
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        if let Ok(face) = Face::try_from(exp.current().clone()) {
            if let Ok(Some(surf)) = bt::surface_transformed(&face) {
                let plane_surf = match surf.as_ref() {
                    Surface::Plane(_) => Some(surf.clone()),
                    Surface::RectangularTrimmed(rts) => match rts.basis_surface().as_ref() {
                        Surface::Plane(_) => Some(rts.basis_surface().clone()),
                        _ => None,
                    },
                    _ => None,
                };
                if let Some(plane) = plane_surf {
                    if let Ok(gas) = GeomAdaptorSurface::new(&plane) {
                        let mut ed = Explorer::find(face.as_shape(), ShapeEnum::Edge);
                        while ed.more() {
                            if let Ok(edge) = Edge::try_from(ed.current().clone()) {
                                let (c3d, f, l) = bt::curve_transformed(&edge).unwrap_or((None, 0.0, 0.0));
                                if let Some(crv) = c3d {
                                    let (c2d, _, _, _) = bt::curve_on_surface(&edge, &face);
                                    if let Some(c2d) = c2d {
                                        if let Ok(mut ghpc) = Geom2dAdaptorCurve::new(&c2d) {
                                            let _ = ghpc.load_with_bounds(&c2d, f, l);
                                            if let Ok(acs) = CurveOnSurface::new(
                                                Curve2dAdaptor::Geom(ghpc),
                                                SurfaceAdaptor::Geom(gas.clone()),
                                            ) {
                                                let tol0 = bt::tolerance_edge(&edge);
                                                let mut tol2 = tol0 * tol0;
                                                let mut is_changed = false;
                                                const NCONTROL: usize = 23;
                                                for i in 0..NCONTROL {
                                                    let par = (f * ((NCONTROL - 1 - i) as f64)
                                                        + l * (i as f64))
                                                        / ((NCONTROL - 1) as f64);
                                                    let (Ok(pnt), Ok(prj)) =
                                                        (crv.value(par), acs.value(par))
                                                    else {
                                                        continue;
                                                    };
                                                    let dist = pnt.square_distance(&prj);
                                                    if tol2 < dist {
                                                        tol2 = dist;
                                                        is_changed = true;
                                                    }
                                                }
                                                if is_changed {
                                                    let tol = 1.00005 * tol2.sqrt();
                                                    if tol >= tol0 {
                                                        let _ = b.update_edge_tol(&edge, tol);
                                                        let mut it_v = TIter::new(
                                                            edge.as_shape(),
                                                            true,
                                                            true,
                                                        );
                                                        while it_v.more() {
                                                            if let Ok(v) = Vertex::try_from(
                                                                it_v.value().clone(),
                                                            ) {
                                                                let _ = b.update_vertex_tol(&v, tol);
                                                            }
                                                            it_v.next();
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                            ed.next();
                        }
                    }
                }
            }
        }
        exp.next();
    }

    status
}

/// `ShapeFix::EncodeRegularity`.
pub fn encode_regularity(shape: &Shape, tolang: f64) {
    let _ = regularity::encode_regularity(shape, tolang);
}

/// `ShapeFix::RemoveSmallEdges`.
pub fn remove_small_edges(
    shape: &mut Shape,
    tolerance: f64,
    context: &mut Option<ShapeBuildReShape>,
) -> Shape {
    let mut sfs = ShapeFixShape::new();
    sfs.init(shape);
    sfs.set_precision(tolerance);
    {
        let ff = sfs.fix_face_tool_mut();
        ff.set_fix_missing_seam_mode(0);
        ff.set_fix_orientation_mode(0);
        ff.set_fix_small_area_wire_mode(0);
        let fw = ff.fix_wire_tool_mut();
        fw.set_modify_topology_mode(true);
        fw.set_fix_connected_mode(0);
        fw.set_fix_edge_curves_mode(0);
        fw.set_fix_degenerated_mode(0);
        fw.set_fix_self_intersection_mode(0);
        fw.set_fix_lacking_mode(0);
        fw.set_fix_small_mode(1);
    }
    sfs.perform();
    let result = sfs.shape().clone();
    *context = sfs.context().cloned();
    result
}

fn replace_vertex(edge: &Edge, p: Pnt, fwd: bool) -> Edge {
    let b = Builder;
    let new_v = b.make_vertex(&p, precision::confusion());
    let mut v1 = Shape::default();
    let mut v2 = Shape::default();
    if fwd {
        let mut s = new_v.as_shape().clone();
        s.set_orientation(Orientation::Forward);
        v1 = s;
    } else {
        let mut s = new_v.as_shape().clone();
        s.set_orientation(Orientation::Reversed);
        v2 = s;
    }
    let mut e1 = edge.clone();
    let ori = e1.as_shape().orientation();
    e1.set_orientation(Orientation::Forward);
    let mut new_edge = ShapeBuildEdge.copy_replace_vertices(&e1, &v1, &v2);
    new_edge.set_orientation(ori);
    new_edge
}

fn get_near_point(seq1: &[Pnt], seq2: &[Pnt]) -> (f64, XYZ) {
    let mut ind1 = None;
    let mut ind2 = None;
    let mut mindist = f64::MAX;
    for (i, p1) in seq1.iter().enumerate() {
        for (j, p2) in seq2.iter().enumerate() {
            let d = p1.distance(p2);
            if (d - mindist).abs() <= precision::confusion() {
                continue;
            }
            if d < mindist {
                mindist = d;
                ind1 = Some(i);
                ind2 = Some(j);
            }
        }
    }
    let mut acent = XYZ::new(0.0, 0.0, 0.0);
    if let (Some(i), Some(j)) = (ind1, ind2) {
        acent = seq1[i].xyz().added(seq2[j].xyz()).divided(2.0);
    }
    (mindist, acent)
}

fn get_nearest_edges(
    ledges: &mut Vec<Edge>,
    vert: &Vertex,
    suit_edges: &mut Vec<Edge>,
    reject_edges: &mut Vec<Edge>,
    tolerance: f64,
    center_suit: &mut XYZ,
    center_reject: &mut XYZ,
) -> bool {
    if ledges.is_empty() {
        return false;
    }
    let mut map_edges: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();
    let mut temp_list: Vec<Edge> = ledges.clone();
    let edge1 = temp_list.remove(0);
    let (v11, v12) = top_exp::vertices(&edge1, false);
    map_edges.insert(shape_key(edge1.as_shape()));
    let Ok((Some(c1), f1, l1)) = bt::curve_transformed(&edge1) else {
        return false;
    };
    let is_first1 = vert.as_shape().is_same(v11.as_shape());
    let is_same1 = v11.as_shape().is_same(v12.as_shape());
    let p11 = if is_first1 {
        let Ok(p) = c1.value(f1) else {
            return false;
        };
        p
    } else if !is_same1 {
        let Ok(p) = c1.value(l1) else {
            return false;
        };
        p
    } else {
        Pnt::default()
    };
    let p12 = if is_same1 {
        c1.value(l1).unwrap_or_default()
    } else {
        Pnt::default()
    };

    let mut seq_reject = Vec::new();
    let mut seq_suit = Vec::new();
    let mut num_loop = 0usize;
    let idx = 0usize;
    while idx < temp_list.len() {
        let edge = temp_list[idx].clone();
        if map_edges.contains(&shape_key(edge.as_shape())) {
            temp_list.remove(idx);
            continue;
        }
        let (va, vb) = top_exp::vertices(&edge, false);
        let is_first = vert.as_shape().is_same(va.as_shape());
        let is_same = va.as_shape().is_same(vb.as_shape());
        let is_loop = (va.as_shape().is_same(v11.as_shape())
            && vb.as_shape().is_same(v12.as_shape()))
            || (va.as_shape().is_same(v12.as_shape()) && vb.as_shape().is_same(v11.as_shape()));
        if is_loop && temp_list.len() > num_loop {
            temp_list.push(edge);
            temp_list.remove(idx);
            num_loop += 1;
            continue;
        }
        map_edges.insert(shape_key(edge.as_shape()));
        let (c, f, l) = bt::curve_transformed(&edge).unwrap_or((None, 0.0, 0.0));
        if let Some(curve) = c {
            let p1 = if is_first {
                curve.value(f).unwrap_or_default()
            } else {
                curve.value(l).unwrap_or_default()
            };
            let p2 = if is_same {
                curve.value(l).unwrap_or_default()
            } else {
                Pnt::default()
            };
            let (min_dist, acent) = if !is_same && !is_same1 {
                (p1.distance(&p11), p1.xyz().added(p11.xyz()).divided(2.0))
            } else {
                let mut seq1 = vec![p11];
                if is_same1 {
                    seq1.push(p12);
                }
                let mut seq2 = vec![p1];
                if is_same {
                    seq2.push(p2);
                }
                get_near_point(&seq1, &seq2)
            };
            if min_dist > tolerance {
                if seq_reject.is_empty() {
                    *center_reject = acent;
                }
                seq_reject.push(edge);
            } else if seq_suit.is_empty() {
                *center_suit = acent;
                seq_suit.push(edge);
            } else if !is_same1 || center_suit.subtracted(acent).modulus() < tolerance {
                seq_suit.push(edge);
            } else {
                seq_reject.push(edge);
            }
        }
        temp_list.remove(idx);
    }

    let is_done = !seq_suit.is_empty() || !seq_reject.is_empty();
    if is_done {
        if seq_suit.is_empty() {
            reject_edges.push(edge1);
            ledges.remove(0);
            get_nearest_edges(
                ledges,
                vert,
                suit_edges,
                reject_edges,
                tolerance,
                center_suit,
                center_reject,
            );
        } else {
            suit_edges.push(edge1);
            suit_edges.extend(seq_suit);
            reject_edges.extend(seq_reject);
        }
    } else {
        reject_edges.push(edge1);
    }
    is_done
}

/// `ShapeFix::FixVertexPosition`.
pub fn fix_vertex_position(
    shape: &mut Shape,
    tolerance: f64,
    context: &mut ShapeBuildReShape,
) -> bool {
    let mut keys: Vec<(usize, usize)> = Vec::new();
    let mut verts: HashMap<(usize, usize), Vertex> = HashMap::new();
    let mut map_vert_edges: HashMap<(usize, usize), Vec<Edge>> = HashMap::new();

    let mut exp1 = Explorer::find(shape, ShapeEnum::Edge);
    while exp1.more() {
        if let Ok(edge) = Edge::try_from(exp1.current().clone()) {
            let mut v1 = Shape::default();
            let mut nv = 1;
            let mut exp3 = TIter::new(edge.as_shape(), true, true);
            while exp3.more() {
                let vsh = exp3.value().clone();
                if nv == 1 {
                    v1 = vsh.clone();
                } else if v1.is_same(&vsh) {
                    exp3.next();
                    nv += 1;
                    continue;
                }
                let k = shape_key(&vsh);
                if let std::collections::hash_map::Entry::Vacant(e) = map_vert_edges.entry(k) {
                    keys.push(k);
                    if let Ok(vv) = Vertex::try_from(vsh) {
                        verts.insert(k, vv);
                    }
                    e.insert(vec![edge.clone()]);
                } else if let Some(list) = map_vert_edges.get_mut(&k) {
                    list.push(edge.clone());
                }
                exp3.next();
                nv += 1;
            }
        }
        exp1.next();
    }

    let b = Builder;
    let mut is_done = false;
    for k in keys {
        let Some(vert) = verts.get(&k).cloned() else {
            continue;
        };
        let tol_vert = bt::tolerance_vertex(&vert);
        if tol_vert <= tolerance {
            continue;
        }
        let _ = b.update_vertex_tol(&vert, tolerance);
        let pvert = bt::pnt(&vert);
        let mut center = pvert.xyz();
        let mut center_reject = pvert.xyz();

        let mut ledges = map_vert_edges.get(&k).cloned().unwrap_or_default();
        if ledges.len() == 1 {
            continue;
        }

        let mut suit_edges = Vec::new();
        let mut reject_edges = Vec::new();
        if !get_nearest_edges(
            &mut ledges,
            &vert,
            &mut suit_edges,
            &mut reject_edges,
            tolerance,
            &mut center,
            &mut center_reject,
        ) {
            continue;
        }

        let mut is_add = false;
        for (idx, edge_old) in suit_edges.iter().enumerate() {
            let (v1, v2) = top_exp::vertices(edge_old, false);
            let is_first = v1.as_shape().is_same(vert.as_shape());
            let is_last = v2.as_shape().is_same(vert.as_shape());
            if !is_first && !is_last {
                continue;
            }
            let applied = context.apply(edge_old.as_shape(), ShapeEnum::Shape);
            let Ok(edge) = Edge::try_from(applied) else {
                continue;
            };
            let (v1n, v2n) = top_exp::vertices(&edge, false);
            let Ok((Some(curve), f, l)) = bt::curve_transformed(&edge) else {
                continue;
            };
            let (Ok(p1), Ok(p2)) = (curve.value(f), curve.value(l)) else {
                continue;
            };
            let is_replace = v1n.as_shape().is_same(v2n.as_shape()) && p1.distance(&p2) > tolerance;
            if is_first {
                if idx >= 2 {
                    center = center.added(p1.xyz()).divided(2.0);
                }
                if is_replace {
                    let cp = Pnt::from_xyz(center);
                    let enew = if p1.distance(&cp) < p2.distance(&cp) {
                        replace_vertex(&edge, p2, false)
                    } else {
                        replace_vertex(&edge, p1, true)
                    };
                    context.replace(edge.as_shape(), enew.as_shape());
                    is_done = true;
                }
            } else {
                if idx >= 2 {
                    center = center.added(p2.xyz()).divided(2.0);
                }
                if is_replace {
                    let cp = Pnt::from_xyz(center);
                    let enew = if p1.distance(&cp) < p2.distance(&cp) {
                        replace_vertex(&edge, p2, false)
                    } else {
                        replace_vertex(&edge, p1, true)
                    };
                    context.replace(edge.as_shape(), enew.as_shape());
                    is_done = true;
                }
            }
            is_add = true;
        }

        let cp = Pnt::from_xyz(center);
        if is_add && pvert.distance(&cp) > tolerance {
            is_done = true;
            let mut new_v = b.make_vertex(&cp, precision::confusion());
            new_v.set_orientation(vert.as_shape().orientation());
            context.replace(vert.as_shape(), new_v.as_shape());
        }

        for edge_old in &reject_edges {
            let (v1, v2) = top_exp::vertices(edge_old, false);
            let is_first = v1.as_shape().is_same(vert.as_shape());
            let is_last = v2.as_shape().is_same(vert.as_shape());
            if !is_first && !is_last {
                continue;
            }
            let is_same = v1.as_shape().is_same(v2.as_shape());
            let applied = context.apply(edge_old.as_shape(), ShapeEnum::Shape);
            let Ok(edge) = Edge::try_from(applied) else {
                continue;
            };
            let Ok((Some(curve), f, l)) = bt::curve_transformed(&edge) else {
                continue;
            };
            let (Ok(p1), Ok(p2)) = (curve.value(f), curve.value(l)) else {
                continue;
            };
            let mut enew = if is_first {
                replace_vertex(&edge, p1, true)
            } else {
                replace_vertex(&edge, p2, false)
            };
            if is_same {
                enew = if is_first {
                    replace_vertex(&enew, p2, false)
                } else {
                    replace_vertex(&enew, p1, true)
                };
            }
            context.replace(edge.as_shape(), enew.as_shape());
            is_done = true;
        }
    }

    if is_done {
        *shape = context.apply(shape, ShapeEnum::Shape);
    }
    is_done
}

/// `ShapeFix::LeastEdgeSize`.
pub fn least_edge_size(shape: &Shape) -> f64 {
    let mut res = f64::MAX;
    let mut exp = Explorer::find(shape, ShapeEnum::Edge);
    while exp.more() {
        if let Ok(edge) = Edge::try_from(exp.current().clone()) {
            let (c3d, first, last) = bt::curve_transformed(&edge).unwrap_or((None, 0.0, 0.0));
            if let Some(c) = c3d {
                let mut bb = BndBox::new();
                if let Ok(p) = c.value(first) {
                    bb.add_pnt(&p);
                }
                if let Ok(p) = c.value(last) {
                    bb.add_pnt(&p);
                }
                if let Ok(p) = c.value((last + first) / 2.0) {
                    bb.add_pnt(&p);
                }
                if let Ok((x1, y1, z1, x2, y2, z2)) = bb.get() {
                    let size =
                        (x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1) + (z2 - z1) * (z2 - z1);
                    if size < res {
                        res = size;
                    }
                }
            }
        }
        exp.next();
    }
    res.sqrt()
}
