// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_FaceChecker.{hxx,cxx}
//  and BRepMesh_ModelHealer.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_FaceChecker` and `BRepMesh_ModelHealer`.

use std::collections::BTreeSet;
use std::f64::consts::PI;

use occt_bnd::BndBox2d;
use occt_gp::{gp, precision, Pnt, Pnt2d, Vec2d, XY};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::Orientation;
use occt_topo::top_exp;
use occt_topo::topods::Vertex;

use crate::tidy::key;
use crate::data::{
    EdgeData, FaceData, ModelData, Parameters, STATUS_FAILURE, STATUS_OPEN_WIRE,
    STATUS_SELF_INTERSECTING_WIRE,
};
use crate::edge_discret::{tessellate_2d, tessellate_3d, CurveTessellator};
use crate::geom_tool::{int_seg_seg, IntFlag};
use crate::shape_tool::{compute_face_deflection, compute_wire_deflection};

const MAX_TANGENT_ANGLE: f64 = 5.0 * PI / 180.0;

#[derive(Clone, Copy)]
struct Segment {
    edge_idx: usize,
    p1: Pnt2d,
    p2: Pnt2d,
    bbox: BndBox2d,
}

/// Where a segment lies along X, and which one it is: the number of its wire and its place in it.
struct Swept {
    xmin: f64,
    xmax: f64,
    wire: usize,
    at: usize,
}

/// `BRepMesh_FaceChecker`.
pub struct FaceChecker {
    intersecting_edges: BTreeSet<usize>,
}

impl FaceChecker {
    pub fn perform(face: &FaceData, face_idx: usize, edges: &[EdgeData]) -> (bool, BTreeSet<usize>) {
        let mut fc = FaceChecker { intersecting_edges: BTreeSet::new() };
        let conf = precision::confusion();

        let mut wires_segs: Vec<Vec<Segment>> = Vec::with_capacity(face.wires.len());
        for w in &face.wires {
            let mut segs = Vec::new();
            for &(ei, ori) in &w.edges {
                let de = &edges[ei];
                let Some(pi) = de.find_pcurve_index(face_idx, ori) else {
                    continue;
                };
                let pc = &de.pcurves[pi];
                for k in 1..pc.points.len() {
                    let p1 = pc.points[k - 1];
                    let p2 = pc.points[k];
                    let mut bb = BndBox2d::new();
                    bb.add_pnt(&p1);
                    bb.add_pnt(&p2);
                    bb.enlarge(conf);
                    segs.push(Segment { edge_idx: ei, p1, p2, bbox: bb });
                }
            }
            wires_segs.push(segs);
        }

        let max_loop_size = PI * (2.0 * face.deflection) * (2.0 * face.deflection);
        let res = gp::resolution();

        // OCCT finds the segments whose boxes meet with a BVH per wire. Here one sweep along X does it for all wires.
        let mut sweep: Vec<Swept> = Vec::with_capacity(wires_segs.iter().map(Vec::len).sum());
        for (wire, segs) in wires_segs.iter().enumerate() {
            for (at, s) in segs.iter().enumerate() {
                let (a, b) = (s.p1.x(), s.p2.x());
                sweep.push(Swept { xmin: a.min(b), xmax: a.max(b), wire, at });
            }
        }
        sweep.sort_by(|a, b| a.xmin.total_cmp(&b.xmin));

        for (i, a) in sweep.iter().enumerate() {
            for b in &sweep[i + 1..] {
                // Every later segment starts even further to the right.
                if b.xmin - a.xmax > 2.0 * conf {
                    break;
                }
                let (first, second) = if (a.wire, a.at) < (b.wire, b.at) { (a, b) } else { (b, a) };
                let segs2 = &wires_segs[second.wire];
                let (s1, s2) = (&wires_segs[first.wire][first.at], &segs2[second.at]);
                if s1.bbox.is_out(&s2.bbox) {
                    continue;
                }
                let (flag, int_pnt) =
                    int_seg_seg(&s1.p1.xy(), &s1.p2.xy(), &s2.p1.xy(), &s2.p2.xy(), false, false);
                if flag != IntFlag::Cross {
                    continue;
                }
                let v1 = Vec2d::from_points(&s1.p1, &s1.p2);
                let v2 = Vec2d::from_points(&s2.p1, &s2.p2);
                let angle = v1.angle(&v2).unwrap_or(0.0);
                if angle.abs() < MAX_TANGENT_ANGLE {
                    continue;
                }
                if first.wire == second.wire {
                    let mut prev_vec = XY::new(0.0, 0.0);
                    let mut sum_s = 0.0;
                    let ref_p = int_pnt.xy();
                    for seg in &segs2[first.at..second.at] {
                        let cur_vec = seg.p2.xy().subtracted(ref_p);
                        if cur_vec.square_modulus() < res {
                            continue;
                        }
                        if prev_vec.square_modulus() > res {
                            sum_s += prev_vec.crossed(cur_vec);
                        }
                        prev_vec = cur_vec;
                    }
                    if (sum_s / 2.0).abs() < max_loop_size {
                        continue;
                    }
                }
                fc.intersecting_edges.insert(s1.edge_idx);
                fc.intersecting_edges.insert(s2.edge_idx);
            }
        }

        let ok = fc.intersecting_edges.is_empty();
        (ok, fc.intersecting_edges)
    }
}

fn is_same_with_some_of(rv: &Vertex, v1: &Vertex, v2: &Vertex) -> bool {
    rv.is_same(v1.as_shape()) || rv.is_same(v2.as_shape())
}

fn is_in_tol_with_some_of(rp: &Pnt, p1: &Pnt, p2: &Pnt, tol: f64) -> bool {
    let sq = tol * tol;
    rp.square_distance(p1) < sq || rp.square_distance(p2) < sq
}

fn get_common_vertex(e1: &EdgeData, e2: &EdgeData) -> Option<Vertex> {
    let (v11, v12) = top_exp::vertices(&e1.edge, false);
    if v11.as_shape().is_null() || v12.as_shape().is_null() {
        return None;
    }
    if e1.edge.is_same(e2.edge.as_shape()) {
        return if v11.is_same(v12.as_shape()) { Some(v11) } else { None };
    }
    let (v21, v22) = top_exp::vertices(&e2.edge, false);
    if v21.as_shape().is_null() || v22.as_shape().is_null() {
        return None;
    }
    if is_same_with_some_of(&v11, &v21, &v22) {
        return Some(v11);
    }
    if is_same_with_some_of(&v12, &v21, &v22) {
        return Some(v12);
    }
    let p11 = bt::pnt(&v11);
    let p12 = bt::pnt(&v12);
    let t11 = bt::tolerance_vertex(&v11);
    let t12 = bt::tolerance_vertex(&v12);
    let p21 = bt::pnt(&v21);
    let p22 = bt::pnt(&v22);
    let t21 = bt::tolerance_vertex(&v21);
    let t22 = bt::tolerance_vertex(&v22);
    if is_in_tol_with_some_of(&p11, &p21, &p22, t11 + t21.max(t22)) {
        return Some(v11);
    }
    if is_in_tol_with_some_of(&p12, &p21, &p22, t12 + t21.max(t22)) {
        return Some(v12);
    }
    None
}

/// Endpoint index selector `(edge_idx, pcurve_idx, is_last)`.
#[derive(Clone, Copy, PartialEq, Eq)]
struct EndRef {
    e: usize,
    pc: usize,
    is_last: bool,
}

fn get_pt(edges: &[EdgeData], r: EndRef) -> Pnt2d {
    let pts = &edges[r.e].pcurves[r.pc].points;
    if r.is_last { *pts.last().unwrap() } else { pts[0] }
}

fn set_pt(edges: &mut [EdgeData], r: EndRef, p: Pnt2d) {
    let pts = &mut edges[r.e].pcurves[r.pc].points;
    if r.is_last {
        if let Some(last) = pts.last_mut() {
            *last = p;
        }
    } else if !pts.is_empty() {
        pts[0] = p;
    }
}

fn closest_pt(edges: &[EdgeData], ref_p: Pnt2d, a: EndRef, b: EndRef) -> (EndRef, f64) {
    let d1 = ref_p.square_distance(&get_pt(edges, a));
    let d2 = ref_p.square_distance(&get_pt(edges, b));
    if d1 < d2 { (a, d1) } else { (b, d2) }
}

fn closest_pts(edges: &[EdgeData], a0: EndRef, a1: EndRef, b0: EndRef, b1: EndRef) -> (EndRef, EndRef, f64) {
    let (c1, d1) = closest_pt(edges, get_pt(edges, a0), b0, b1);
    let (c2, d2) = closest_pt(edges, get_pt(edges, a1), b0, b1);
    if d1 - d2 < gp::resolution() {
        (a0, c1, d1)
    } else {
        (a1, c2, d2)
    }
}

#[allow(clippy::too_many_arguments)]
fn adjust_same_points(
    edges: &mut [EdgeData],
    major1: EndRef,
    minor1: EndRef,
    mut major2: EndRef,
    mut minor2: EndRef,
    major_first: EndRef,
    major_last: EndRef,
    minor_first: EndRef,
    minor_last: EndRef,
) {
    if major2 == major1 {
        major2 = if major2 == major_first { major_last } else { major_first };
        let (mc, _) = closest_pt(edges, get_pt(edges, major2), minor_first, minor_last);
        minor2 = mc;
    }
    let v1 = get_pt(edges, minor1);
    set_pt(edges, major1, v1);
    let v2 = get_pt(edges, minor2);
    set_pt(edges, major2, v2);
}

fn connect_closest_points(
    edges: &mut [EdgeData],
    prev: (usize, usize),
    curr: (usize, usize),
    next: (usize, usize),
) -> bool {
    if edges[prev.0].pcurves[prev.1].is_internal()
        || edges[curr.0].pcurves[curr.1].is_internal()
        || edges[next.0].pcurves[next.1].is_internal()
    {
        return true;
    }
    if edges[prev.0].pcurves[prev.1].is_empty()
        || edges[curr.0].pcurves[curr.1].is_empty()
        || edges[next.0].pcurves[next.1].is_empty()
    {
        return true;
    }

    let prev_f = EndRef { e: prev.0, pc: prev.1, is_last: false };
    let prev_l = EndRef { e: prev.0, pc: prev.1, is_last: true };
    if prev == curr {
        let p = get_pt(edges, prev_l);
        set_pt(edges, prev_f, p);
        return true;
    }

    let curr_f = EndRef { e: curr.0, pc: curr.1, is_last: false };
    let curr_l = EndRef { e: curr.0, pc: curr.1, is_last: true };
    let (curr_prev_uv, prev_uv, prev_sq) = closest_pts(edges, curr_f, curr_l, prev_f, prev_l);
    if prev == next {
        let next_uv = if prev_uv == prev_f { prev_l } else { prev_f };
        let curr_next_uv = if curr_prev_uv == curr_f { curr_l } else { curr_f };
        let p1 = get_pt(edges, curr_next_uv);
        set_pt(edges, next_uv, p1);
        let p2 = get_pt(edges, curr_prev_uv);
        set_pt(edges, prev_uv, p2);
        return true;
    }

    let next_f = EndRef { e: next.0, pc: next.1, is_last: false };
    let next_l = EndRef { e: next.0, pc: next.1, is_last: true };
    let (curr_next_uv, next_uv, next_sq) = closest_pts(edges, curr_f, curr_l, next_f, next_l);

    if prev_sq - next_sq > gp::resolution() {
        adjust_same_points(edges, curr_next_uv, next_uv, curr_prev_uv, prev_uv, curr_f, curr_l, prev_f, prev_l);
    } else {
        adjust_same_points(edges, curr_prev_uv, prev_uv, curr_next_uv, next_uv, curr_f, curr_l, next_f, next_l);
    }
    true
}

fn fix_face_boundaries(model: &mut ModelData, face_idx: usize, params: &Parameters) {
    let nb_wires = model.faces[face_idx].wires.len();
    for wi in 0..nb_wires {
        compute_wire_deflection(&mut model.faces[face_idx].wires[wi], &model.edges, params);
        let wire_edges: Vec<(usize, Orientation)> = model.faces[face_idx].wires[wi].edges.clone();
        let nb = wire_edges.len();
        for ei in 0..nb {
            let prev_ei = (ei + nb - 1) % nb;
            let next_ei = (ei + 1) % nb;
            let (pe, po) = wire_edges[prev_ei];
            let (ce, co) = wire_edges[ei];
            let (ne, no) = wire_edges[next_ei];
            let connected = get_common_vertex(&model.edges[ce], &model.edges[ne]).is_some()
                && get_common_vertex(&model.edges[pe], &model.edges[ce]).is_some();
            if connected {
                if let (Some(ppc), Some(cpc), Some(npc)) = (
                    model.edges[pe].find_pcurve_index(face_idx, po),
                    model.edges[ce].find_pcurve_index(face_idx, co),
                    model.edges[ne].find_pcurve_index(face_idx, no),
                ) {
                    connect_closest_points(&mut model.edges, (pe, ppc), (ce, cpc), (ne, npc));
                }
            } else {
                model.faces[face_idx].wires[wi].set_status(STATUS_OPEN_WIRE);
            }
        }
    }
    compute_face_deflection(&mut model.faces[face_idx], params);
}

fn process_face(
    model: &mut ModelData,
    face_idx: usize,
    params: &Parameters,
) -> Option<BTreeSet<usize>> {
    fix_face_boundaries(model, face_idx, params);
    if model.faces[face_idx].is_set(STATUS_FAILURE) {
        return None;
    }
    let (ok, inter) = FaceChecker::perform(&model.faces[face_idx], face_idx, &model.edges);
    if !ok {
        return Some(inter);
    }
    if model.faces[face_idx].wires.len() == 1 {
        let w = &model.faces[face_idx].wires[0];
        if w.edges.len() == 1 {
            let (e0, o0) = w.edges[0];
            if !model.edges[e0].degenerated {
                let pc0_len = model.edges[e0]
                    .find_pcurve_index(face_idx, o0)
                    .map_or(0, |pi| model.edges[e0].pcurves[pi].len());
                if pc0_len < 4 {
                    let mut s = BTreeSet::new();
                    s.insert(e0);
                    return Some(s);
                }
            }
        } else if w.edges.len() == 2 {
            let (e0, o0) = w.edges[0];
            let (e1, o1) = w.edges[1];
            let pc0_len = model.edges[e0]
                .find_pcurve_index(face_idx, o0)
                .map_or(0, |pi| model.edges[e0].pcurves[pi].len());
            let pc1_len = model.edges[e1]
                .find_pcurve_index(face_idx, o1)
                .map_or(0, |pi| model.edges[e1].pcurves[pi].len());
            if pc0_len == 2 && pc1_len == 2 {
                let mut s = BTreeSet::new();
                s.insert(e0);
                s.insert(e1);
                return Some(s);
            }
        }
    }
    None
}

fn amplify_edge(model: &mut ModelData, edge_idx: usize, params: &Parameters) {
    let points_nb = model.edges[edge_idx].curve.len() as i32;
    cut_again(model, edge_idx, params, points_nb);
}

/// Cuts an edge again, finer and into at least `points_nb` points (one more on the rim of a two-sided face).
fn cut_again(model: &mut ModelData, edge_idx: usize, params: &Parameters, mut points_nb: i32) {
    model.edges[edge_idx].clear(true);
    let new_defl = (model.edges[edge_idx].deflection / 3.0).max(precision::confusion());
    model.edges[edge_idx].deflection = new_defl;

    for pi in 0..model.edges[edge_idx].pcurves.len() {
        let fidx = model.edges[edge_idx].pcurves[pi].face_idx;
        if let Some(w) = model.faces[fidx].wires.first() {
            if w.edges.len() <= 2 {
                points_nb += 1;
                break;
            }
        }
    }

    if model.edges[edge_idx].pcurves.is_empty() {
        return;
    }
    let tess_res = if model.edges[edge_idx].same_param {
        CurveTessellator::new(&model.edges[edge_idx], None, None, &model.faces, params, points_nb)
    } else {
        let ori = model.edges[edge_idx].pcurves[0].orientation;
        let fidx = model.edges[edge_idx].pcurves[0].face_idx;
        CurveTessellator::new(
            &model.edges[edge_idx],
            Some(ori),
            Some(&model.faces[fidx]),
            &model.faces,
            params,
            points_nb,
        )
    };
    if let Ok(tess) = tess_res {
        tessellate_3d(&mut model.edges[edge_idx], &tess, false);
        tessellate_2d(&mut model.edges[edge_idx], &model.faces, false);
    }
}

/// Two edges between the same two points that are one segment each would be the same segment, and the shell folded
/// along it: all but one of them are cut in the middle. (Not in OCCT.)
fn part_doubled_edges(model: &mut ModelData, params: &Parameters) {
    let mut seen = std::collections::HashSet::new();
    for ei in 0..model.edges.len() {
        let e = &model.edges[ei];
        if e.pcurves.is_empty() || e.curve.points.len() != 2 {
            continue;
        }
        let (a, b) = (key(&e.curve.points[0]), key(&e.curve.points[1]));
        if a != b && !seen.insert((a.min(b), a.max(b))) {
            cut_again(model, ei, params, 3);
        }
    }
}

/// `BRepMesh_ModelHealer::performInternal`.
pub fn heal_model(model: &mut ModelData, params: &Parameters) -> bool {
    let mut heal_params = params.clone();
    heal_params.min_size = precision::confusion();

    let nb_faces = model.faces.len();
    let mut face_inters: Vec<Option<BTreeSet<usize>>> = vec![None; nb_faces];
    for (fi, slot) in face_inters.iter_mut().enumerate().take(nb_faces) {
        *slot = process_face(model, fi, &heal_params);
    }

    for _ in 0..5 {
        let mut edges_to_update = BTreeSet::new();
        for inter in &mut face_inters {
            if let Some(set) = inter.take() {
                edges_to_update.extend(set);
            }
        }
        if edges_to_update.is_empty() {
            break;
        }
        let mut faces_to_check = BTreeSet::new();
        for &ei in &edges_to_update {
            amplify_edge(model, ei, &heal_params);
            for pc in &model.edges[ei].pcurves {
                faces_to_check.insert(pc.face_idx);
            }
        }
        for fi in faces_to_check {
            face_inters[fi] = process_face(model, fi, &heal_params);
        }
    }

    for (fi, inter) in face_inters.into_iter().enumerate() {
        if inter.is_some() {
            model.faces[fi].set_status(STATUS_SELF_INTERSECTING_WIRE);
            model.faces[fi].set_status(STATUS_FAILURE);
        }
    }
    part_doubled_edges(model, &heal_params);

    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use occt_brepbuilder::{MakeEdge, MakeFace, MakeVertex, MakeWire};
    use occt_geom::{BezierCurve, Curve, Plane, Surface};
    use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
    use occt_prim::prism::MakePrism;

    use crate::incremental_mesh::MeshContext;

    /// A line and a flat arch join the same two points, each of them one segment at this deflection.
    #[test]
    fn two_edges_between_the_same_points_are_parted() {
        let dir = |x: f64, y: f64, z: f64| Dir::new(x, y, z).unwrap();
        let frame = Ax2::new(Pnt::new(0.0, 0.0, 0.0), dir(0.0, 0.0, 1.0), dir(1.0, 0.0, 0.0)).unwrap();
        let (pa, pb) = (Pnt::new(0.0, 0.0, 0.0), Pnt::new(1.0, 0.0, 0.0));
        let arch = Arc::new(Curve::Bezier(BezierCurve::new(vec![pb, Pnt::new(0.5, 0.01, 0.0), pa]).unwrap()));
        let (a, b) = (MakeVertex::new(&pa), MakeVertex::new(&pb));
        let arc = MakeEdge::curve_vertices(&arch, &b, &a).unwrap().edge().unwrap().clone();
        let chord = MakeEdge::from_vertices(&a, &b).unwrap().edge().unwrap().clone();
        let wire = MakeWire::from_edges(&[chord, arc]).unwrap().wire().unwrap().clone();
        let plane = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&frame))));
        let face = MakeFace::surface_wire(&plane, &wire, true).unwrap().face_result().unwrap().clone();
        let solid = MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, 1.0), false, true).unwrap().prism.shape().unwrap();
        let mut p = Parameters { deflection: 0.05, angle: 0.5, ..Parameters::default() };
        p.init();
        let mut c = MeshContext::new(solid, p.clone());
        assert!(c.build_model() && c.discretize_edges());
        let mut m = c.model.take().unwrap();
        let doubled = |m: &ModelData| {
            let ends = |e: &crate::data::EdgeData| {
                let (a, b) = (key(&e.curve.points[0]), key(e.curve.points.last().unwrap()));
                (e.curve.points.len() == 2 && a != b).then(|| (a.min(b), a.max(b)))
            };
            let all: Vec<_> = m.edges.iter().filter_map(ends).collect();
            all.len() - all.iter().collect::<std::collections::HashSet<_>>().len()
        };
        assert_eq!(doubled(&m), 2, "the case has lost its point");
        part_doubled_edges(&mut m, &p);
        assert_eq!(doubled(&m), 0);
        for e in &m.edges {
            for pc in &e.pcurves {
                assert_eq!(pc.points.len(), e.curve.points.len());
            }
        }
    }
}
