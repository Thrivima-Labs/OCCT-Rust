//! The parts of `BRepOffset_Inter2d` (OCCT 8.0.2) the intersection join uses: `ConnexIntByInt`
//! and `ConnexIntByIntInVert` (the section edges of an extended offset face cut against the
//! extended offset edges next to them), `ExtentEdge` and the static helpers `RefEdgeInter`,
//! `ExtendPCurve`, `UpdateVertex`, `CommonVertex`, `GetEdgesOrientedInFace` and
//! `DefineClosedness`.
//!
//! Not ported (refused with `NotImplemented`): the extension of a bounded pcurve by a segment
//! (`Geom2dConvert_CompCurveToBSplineCurve` in `ExtendPCurve`) and the extension of an edge
//! without a 3D curve or without pcurves in `ExtentEdge`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashMap;
use std::sync::Arc;

use occt_bop::ShapeKey;
use occt_brepadaptor::brep::{BRepAdaptorCurve, BRepAdaptorCurve2d, BRepAdaptorSurface};
use occt_brepadaptor::wire_explorer::WireExplorer;
use occt_brepbuilder2::brep_lib::curves::build_curve3d;
use occt_brepbuilder2::brep_lib::same_parameter::same_parameter_shape;
use occt_extrema::ProjectPointOnCurve;
use occt_geom::adaptor2d::Geom2dAdaptorCurve;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{CurveType, GeomCurve, GeomSurface};
use occt_gp::{precision, Dir2d, Pnt, Pnt2d, Vec2d};
use occt_int2d::ginter::GInter;
use occt_inttools::tools::Tools as IntTools;
use occt_topo::brep::{tool as bt, Continuity, CurveRepresentation};
use occt_topo::{
    top_exp, Builder, Edge, Face, IndexedDataMapOfShape, IndexedMapOfShape, Location, Orientation,
    Shape, ShapeEnum, Vertex, Wire,
};

use super::extent::map_vertex_edges;
use super::inter2d::{extrema, store_vertices, store_vertices_on_edge, VertexChains};
use super::inter3d::explore;
use super::inter_join::ShapeMap;
use crate::analyse::Analyse;
use crate::error::{Error, Result};
use crate::offset::Offset;
use crate::shape_maps::{AsDes, Image};

fn get<'a>(m: &'a ShapeMap, s: &Shape) -> Option<&'a Shape> {
    m.get(&ShapeKey(s.clone()))
}

fn edge(s: &Shape) -> Edge {
    Edge::from_shape_unchecked(s.clone())
}

fn reverse(o: Orientation) -> Orientation {
    match o {
        Orientation::Forward => Orientation::Reversed,
        Orientation::Reversed => Orientation::Forward,
        x => x,
    }
}

/// The static `CommonVertex` of `BRepOffset_Inter2d.cxx`: the vertex the current edge `e1` shares
/// with the next one `e2`, its last vertex looked at first (null if none).
fn common_vertex(e1: &Edge, e2: &Edge) -> Vertex {
    let (a0, a1) = top_exp::vertices(e1, true);
    let (b0, b1) = top_exp::vertices(e2, true);
    if a1.is_same(b0.as_shape()) || a1.is_same(b1.as_shape()) {
        return a1;
    }
    if a0.is_same(b0.as_shape()) || a0.is_same(b1.as_shape()) {
        return a0;
    }
    Vertex::default()
}

/// The static `DefineClosedness`: 1 if the face has a seam along v, 2 along u, 0 if none.
fn define_closedness(f: &Face) -> Result<i32> {
    for es in explore(f.as_shape(), ShapeEnum::Edge) {
        let e = edge(&es);
        if occt_brepbuilder::tools::is_really_closed(&e, f) {
            let (pc, fpar, _, _) = bt::curve_on_surface(&e, f);
            let pc = pc.ok_or(Error::Construction("DefineClosedness: edge without pcurve"))?;
            let tangent = pc.dn(fpar, 1)?;
            let cross1 = tangent.crossed(&Vec2d::new(1.0, 0.0));
            let cross2 = tangent.crossed(&Vec2d::new(0.0, 1.0));
            // pcurve is parallel to OY
            return Ok(if cross2.abs() < cross1.abs() { 1 } else { 2 });
        }
    }
    Ok(0)
}

/// The static `GetEdgesOrientedInFace`: the edges of `shape` as `face` holds them in `as_des`,
/// chained from the first one.
fn get_edges_oriented_in_face(shape: &Shape, f: &Face, as_des: &AsDes) -> Result<Vec<Shape>> {
    let edges = as_des.descendant(f.as_shape());
    let mut seq: Vec<Shape> = Vec::new();
    for e in explore(shape, ShapeEnum::Edge) {
        if let Some(x) = edges.iter().find(|x| x.is_same(&e)) {
            seq.push(x.clone());
        }
    }
    if seq.len() == 1 {
        return Ok(seq);
    }
    // TopExp::MapShapesAndAncestors(edge, VERTEX, EDGE) of each edge
    let mut ve_map: IndexedDataMapOfShape<Vec<Shape>> = IndexedDataMapOfShape::new();
    for e in &seq {
        for v in explore(e, ShapeEnum::Vertex) {
            let i = ve_map.add(&v, Vec::new());
            ve_map.change_from_index(i).push(e.clone());
        }
    }
    let mut first_vertex = Vertex::default();
    let mut first_edge = Edge::default();
    for i in 1..=ve_map.extent() {
        let v = ve_map.find_key(i).clone();
        let el = ve_map.find_from_index(i);
        if el.len() == 1 {
            let e = edge(&el[0]);
            let (v1, _) = top_exp::vertices(&e, true);
            if v1.is_same(&v) {
                first_vertex = Vertex::from_shape_unchecked(v);
                first_edge = e;
                break;
            }
        }
    }
    if first_edge.is_null() {
        // closed set of edges
        let ind_coord = define_closedness(f)?;
        if ind_coord != 0 {
            let mut max_delta = 0.0;
            for i in 1..=ve_map.extent() {
                let v = Vertex::from_shape_unchecked(ve_map.find_key(i).clone());
                let el = ve_map.find_from_index(i);
                let e1 = edge(&el[0]);
                let e2 = edge(&el[el.len() - 1]);
                let p1 = bt::parameter(&v, &e1)?;
                let p2 = bt::parameter(&v, &e2)?;
                let pnt1 = BRepAdaptorCurve2d::new(&e1, f)?.d0(p1)?;
                let pnt2 = BRepAdaptorCurve2d::new(&e2, f)?.d0(p2)?;
                let coord = |p: &Pnt2d| if ind_coord == 1 { p.x() } else { p.y() };
                let delta = (coord(&pnt1) - coord(&pnt2)).abs();
                if delta > max_delta {
                    max_delta = delta;
                    first_vertex = v;
                }
            }
            if let Some(el) = ve_map.seek(first_vertex.as_shape()) {
                for es in el {
                    let e = edge(es);
                    let (v1, _) = top_exp::vertices(&e, true);
                    if v1.is_same(first_vertex.as_shape()) {
                        first_edge = e;
                        break;
                    }
                }
            }
        }
    }
    let nb_edges = seq.len();
    seq.clear();
    seq.push(first_edge.as_shape().clone());
    let mut cur = first_edge;
    loop {
        let last_vertex = top_exp::last_vertex(&cur, true);
        if last_vertex.is_same(first_vertex.as_shape()) {
            break;
        }
        let Some(el) = ve_map.seek(last_vertex.as_shape()) else {
            return Err(Error::Construction("GetEdgesOrientedInFace: open chain"));
        };
        if el.len() == 1 {
            break;
        }
        cur = if el[0].is_same(cur.as_shape()) {
            edge(&el[el.len() - 1])
        } else {
            edge(&el[0])
        };
        seq.push(cur.as_shape().clone());
        if seq.len() == nb_edges {
            break;
        }
    }
    Ok(seq)
}

/// The static `RefEdgeInter` of `BRepOffset_Inter2d.cxx`: the intersections of `e1` and `e2` in
/// the parameters of `f` (the one nearest `vref` if several), stored in `as_des` for both edges
/// and recorded in `image_vv` as images of `vref`. True when the two edges are lines found
/// coincident (`theCoincide`).
#[allow(clippy::too_many_arguments)]
fn ref_edge_inter(
    f: &Face,
    bas: &BRepAdaptorSurface,
    e1: &Edge,
    e2: &Edge,
    or1: Orientation,
    or2: Orientation,
    as_des: &mut AsDes,
    tol: f64,
    with_ori: bool,
    vref: &Vertex,
    image_vv: &mut Image,
    dmvv: &mut VertexChains,
) -> Result<bool> {
    if e1.is_same(e2.as_shape()) || e1.is_null() || e2.is_null() {
        return Ok(false);
    }
    let tol_dub = 1.0e-7;
    let mut tol_ll = 0.0;
    let (pc1, f1, l1, _) = bt::curve_on_surface(e1, f);
    let (pc2, f2, l2, _) = bt::curve_on_surface(e2, f);
    let (Some(pc1), Some(pc2)) = (pc1, pc2) else {
        return Ok(false);
    };
    let ce1 = BRepAdaptorCurve::on_face(e1, f)?;
    let ce2 = BRepAdaptorCurve::on_face(e2, f)?;
    let bb = Builder;
    let mut lv1: Vec<Shape> = Vec::new();
    let mut lv2: Vec<Shape> = Vec::new();

    build_curve3d(e1, 1e-5, Continuity::C1, 14, 0)?;
    build_curve3d(e2, 1e-5, Continuity::C1, 14, 0)?;

    let with_degen = bt::degenerated(e1) || bt::degenerated(e2);
    let mut deg_point = Pnt::new(0.0, 0.0, 0.0);
    if with_degen {
        let ed = if bt::degenerated(e1) { e1 } else { e2 };
        let ch = explore(ed.as_shape(), ShapeEnum::Vertex);
        deg_point = if let Some(vd) = ch.first() {
            bt::pnt(&Vertex::from_shape_unchecked(vd.clone()))
        } else {
            let c = BRepAdaptorCurve::on_face(ed, f)?;
            c.d0(c.first_parameter())?
        };
    }
    let gac1 = Geom2dAdaptorCurve::with_bounds(&pc1, f1, l1)?;
    let gac2 = Geom2dAdaptorCurve::with_bounds(&pc2, f2, l2)?;
    let both_lines = gac1.get_type() == CurveType::Line && gac2.get_type() == CurveType::Line;
    if both_lines {
        // Just quickly check if lines coincide
        let angle = gac1
            .line()?
            .direction()
            .angle(gac2.line()?.direction())
            .abs();
        if angle <= 1.0e-8 || std::f64::consts::PI - angle <= 1.0e-8 {
            return Ok(true);
        }
        // Take into account the intersection range of line-line intersection (the smaller angle
        // between curves, the bigger range)
        tol_ll = IntTools::compute_int_range(tol_dub, tol_dub, angle).min(1.0e-5);
    }
    let mut inter2d = GInter::new();
    inter2d.perform(&gac1, &gac2, tol_dub, tol_dub)?;
    let nb_points = if inter2d.is_done() {
        inter2d.nb_points()?
    } else {
        0
    };
    if nb_points == 0 {
        let nb_segments = if inter2d.is_done() {
            inter2d.nb_segments()?
        } else {
            0
        };
        return Ok(nb_segments > 0 && both_lines);
    }
    let mut res: Vec<(Pnt, f64, f64)> = Vec::new();
    for i in 1..=nb_points {
        let ip = inter2d.point(i)?;
        let p3 = if with_degen {
            deg_point
        } else {
            let p2 = ip.value();
            bas.d0(p2.x(), p2.y())?
        };
        res.push((p3, ip.param_on_first(), ip.param_on_second()));
    }
    for (p, t1, t2) in res {
        if precision::is_infinite(t1) || precision::is_infinite(t2) {
            continue;
        }
        let nv = bb.make_vertex(&p, precision::confusion());
        let nvi = Vertex::from_shape_unchecked(nv.as_shape().oriented(Orientation::Internal));
        bb.update_vertex_on_edge(&nvi, t1, e1, tol)?;
        bb.update_vertex_on_edge(&nvi, t2, e2, tol)?;
        let p1 = ce1.d0(t1)?;
        let p2 = ce2.d0(t2)?;
        let d = p1.distance(&p).max(p2.distance(&p)).max(p1.distance(&p2));
        bb.update_vertex_tol(&nv, d)?;

        // define the orientation of a new vertex
        let mut oo1 = Orientation::Reversed;
        let mut oo2 = Orientation::Reversed;
        if with_ori {
            let v1 = BRepAdaptorCurve2d::new(e1, f)?.d1(t1)?.d1;
            let v2 = BRepAdaptorCurve2d::new(e2, f)?.d1(t2)?.d1;
            let mut v1or = v1;
            let mut v2or = v2;
            if e1.orientation() == Orientation::Reversed {
                v1or.reverse();
            }
            if e2.orientation() == Orientation::Reversed {
                v2or.reverse();
            }
            if v2or.crossed(&v1) > 0.0 {
                oo1 = Orientation::Forward;
            }
            if v1or.crossed(&v2) > 0.0 {
                oo2 = Orientation::Forward;
            }
        }
        if or1 != Orientation::External {
            oo1 = or1;
        }
        if or2 != Orientation::External {
            oo2 = or2;
        }
        lv1.push(nv.as_shape().oriented(oo1));
        lv2.push(nv.as_shape().oriented(oo2));
    }

    // Test at end.
    let tol_conf = tol;
    let (a0, a1) = top_exp::vertices(e1, false);
    let (b0, b1) = top_exp::vertices(e2, false);
    for (j, vj) in [a0, a1].iter().enumerate() {
        if vj.is_null() {
            continue;
        }
        for (k, vk) in [&b0, &b1].iter().enumerate() {
            if vk.is_null() {
                continue;
            }
            if vj.is_same(vk.as_shape()) && as_des.has_ascendant(vj.as_shape()) {
                continue;
            }
            let p1 = bt::pnt(vj);
            let p2 = bt::pnt(vk);
            if p1.distance(&p2) < tol_conf {
                let v = bb.make_vertex(&p1, precision::confusion());
                let u1 = if j == 0 { f1 } else { l1 };
                let u2 = if k == 0 { f2 } else { l2 };
                let vi = Vertex::from_shape_unchecked(v.as_shape().oriented(Orientation::Internal));
                bb.update_vertex_on_edge(&vi, u1, e1, tol)?;
                bb.update_vertex_on_edge(&vi, u2, e2, tol)?;
                lv1.insert(0, v.as_shape().oriented(vj.orientation()));
                lv2.insert(0, v.as_shape().oriented(vk.orientation()));
            }
        }
    }

    if !lv1.is_empty() {
        // Remove all vertices. there can be doubles
        loop {
            let mut purged = false;
            'outer: for i in 0..lv1.len() {
                let pi = bt::pnt(&Vertex::from_shape_unchecked(lv1[i].clone()));
                for j in 0..i {
                    let pj = bt::pnt(&Vertex::from_shape_unchecked(lv1[j].clone()));
                    if pi.is_equal(&pj, tol) {
                        lv1.remove(i);
                        lv2.remove(i);
                        purged = true;
                        break 'outer;
                    }
                }
            }
            if !purged {
                break;
            }
        }
        // Vertex storage in SD.
        if lv1.len() > 1 {
            if vref.is_null() {
                return Err(Error::Construction("RefEdgeInter: no reference vertex"));
            }
            let pref = bt::pnt(vref);
            let mut dmin = f64::MAX;
            let mut vmin = Shape::default();
            for v in &lv1 {
                let d = bt::pnt(&Vertex::from_shape_unchecked(v.clone())).square_distance(&pref);
                if d < dmin {
                    dmin = d;
                    vmin = v.clone();
                }
            }
            // OCCT removes with the list iterator, which then stands on the next item and is
            // moved once more by the loop: the item after each removed one is not looked at.
            let mut i = 0;
            while i < lv1.len() {
                if !vmin.is_same(&lv1[i]) {
                    lv1.remove(i);
                    lv2.remove(i);
                    if i >= lv1.len() {
                        break;
                    }
                }
                i += 1;
            }
        }
        for v in &lv1 {
            let new_vertex = v.oriented(Orientation::Forward);
            let vref_f = vref.as_shape().oriented(Orientation::Forward);
            if image_vv.has_image(vref.as_shape()) {
                image_vv.add(&vref_f, &new_vertex)?;
            } else {
                image_vv.bind(&vref_f, &new_vertex)?;
            }
        }
        let tol_store = (bt::tolerance_edge(e1) + bt::tolerance_edge(e2))
            .max(tol)
            // Compare to Line-Line tolerance
            .max(tol_ll);
        store_vertices(e1, &lv1, tol_store, as_des, dmvv)?;
        store_vertices(e2, &lv2, tol_store, as_des, dmvv)?;
    }
    Ok(false)
}

fn is_bounded(c: &Curve2d) -> bool {
    matches!(
        c,
        Curve2d::Bezier(_) | Curve2d::BSpline(_) | Curve2d::Trimmed(_)
    )
}

/// The line through the two poles of a 2-pole curve (`new Geom2d_Line(P1, gp_Vec2d(P1, P2))`).
fn line_through(p1: Pnt2d, p2: Pnt2d) -> Result<HCurve2d> {
    let d = Dir2d::from_vec(&Vec2d::from_points(&p1, &p2))?;
    Ok(Arc::new(Curve2d::Line(Line2d::from_pnt_dir(p1, d))))
}

/// The static `ExtendPCurve`: a bounded pcurve made long enough to cover the extended edge.
///
/// Departure: only the two-pole Bezier and B-spline curves (made lines) are ported; prolonging
/// another bounded curve by segments (`Geom2dConvert_CompCurveToBSplineCurve`) is refused with
/// `NotImplemented`.
fn extend_pcurve(pcurve: &HCurve2d, ef: f64, el: f64, a2_offset: f64) -> Result<HCurve2d> {
    let new_pc: &Curve2d = match pcurve.as_ref() {
        Curve2d::Trimmed(t) => t.basis_curve().as_ref(),
        x => x,
    };
    let first = new_pc.first_parameter();
    let last = new_pc.last_parameter();
    if is_bounded(new_pc) && (first > ef - a2_offset || last < el + a2_offset) {
        match new_pc {
            Curve2d::Bezier(b) if b.nb_poles() == 2 => {
                let p = b.poles();
                return line_through(p[0], p[1]);
            }
            Curve2d::BSpline(b) if b.nb_knots() == 2 && b.nb_poles() == 2 => {
                let p = b.poles();
                return line_through(p[0], p[1]);
            }
            _ => {}
        }
    }
    Err(Error::NotImplemented(
        "BRepOffset_Inter2d ExtendPCurve: Geom2dConvert_CompCurveToBSplineCurve",
    ))
}

/// `BRepOffset_Inter2d::ExtentEdge`: a copy of `e` without vertices, its pcurves extended as far
/// as their surfaces allow (lines: to infinity), its 3D curve over the matching range.
pub(super) fn extent_edge(e: &Edge, offset: f64) -> Result<Option<Edge>> {
    let ne = Edge::from_shape_unchecked(e.as_shape().empty_copied());
    let a2_offset = 2.0 * offset.abs();
    let (ef, el) = bt::range(e);
    let bb = Builder;

    let mut nb_pcurves = 0;
    let mut first_on_pc = precision::REAL_FIRST;
    let mut last_on_pc = precision::REAL_LAST;
    let mut min_pc: Option<HCurve2d> = None;
    let mut min_surf: Option<occt_geom::HSurface> = None;
    let mut min_loc = Location::default();
    {
        let ts = ne
            .as_shape()
            .tshape()
            .ok_or(Error::Construction("ExtentEdge: null edge"))?;
        let mut data = ts
            .edge_data_mut()
            .ok_or(Error::Construction("ExtentEdge: not an edge"))?;
        for rep in data.curves.iter_mut() {
            if !rep.is_curve_on_surface() {
                continue;
            }
            nb_pcurves += 1;
            let the_curve = rep
                .pcurve()
                .cloned()
                .ok_or(Error::Construction("ExtentEdge: no pcurve"))?;
            let mut first = the_curve.first_parameter();
            let mut last = the_curve.last_parameter();
            if is_bounded(&the_curve) && (first > ef - a2_offset || last < el + a2_offset) {
                let new_pc = extend_pcurve(&the_curve, ef, el, a2_offset)?;
                first = new_pc.first_parameter();
                last = new_pc.last_parameter();
                match rep {
                    CurveRepresentation::CurveOnSurface { pcurve, .. } => *pcurve = new_pc,
                    CurveRepresentation::CurveOnClosedSurface {
                        pcurve, pcurve2, ..
                    } => {
                        *pcurve = new_pc;
                        let np2 = extend_pcurve(pcurve2, ef, el, a2_offset)?;
                        *pcurve2 = np2;
                    }
                    _ => {}
                }
            } else if the_curve.is_periodic() {
                let delta = (the_curve.period()? - (el - ef)) * 0.5 * 0.95;
                first = ef - delta;
                last = el + delta;
            } else if the_curve.is_closed() {
                last -= 0.05 * (last - first);
            }

            // check FirstPar and LastPar: the pcurve should be in its surface
            let the_curve = rep
                .pcurve()
                .cloned()
                .ok_or(Error::Construction("ExtentEdge: no pcurve"))?;
            let the_surf = rep
                .surface()
                .cloned()
                .ok_or(Error::Construction("ExtentEdge: no surface"))?;
            let (umin, umax, vmin, vmax) = the_surf.bounds();
            let mut bound_lines: Vec<HCurve2d> = Vec::new();
            let hline = |p: Pnt2d, d: Dir2d| -> HCurve2d {
                Arc::new(Curve2d::Line(Line2d::from_pnt_dir(p, d)))
            };
            if !precision::is_infinite(vmin) {
                bound_lines.push(hline(Pnt2d::new(0.0, vmin), Dir2d::DX));
            }
            if !precision::is_infinite(umin) {
                bound_lines.push(hline(Pnt2d::new(umin, 0.0), Dir2d::DY));
            }
            if !precision::is_infinite(vmax) {
                bound_lines.push(hline(Pnt2d::new(0.0, vmax), Dir2d::DX));
            }
            if !precision::is_infinite(umax) {
                bound_lines.push(hline(Pnt2d::new(umax, 0.0), Dir2d::DY));
            }
            let inside =
                |p: &Pnt2d| p.x() >= umin && p.x() <= umax && p.y() >= vmin && p.y() <= vmax;
            let mut params: Vec<f64> = Vec::new();
            if !bound_lines.is_empty() {
                let ga_curve = Geom2dAdaptorCurve::new(&the_curve)?;
                for bl in &bound_lines {
                    let ga_line = Geom2dAdaptorCurve::new(bl)?;
                    let mut int_cc = GInter::new();
                    int_cc.perform(
                        &ga_curve,
                        &ga_line,
                        precision::p_confusion(),
                        precision::p_confusion(),
                    )?;
                    if int_cc.is_done() {
                        for j in 1..=int_cc.nb_points()? {
                            let ip = int_cc.point(j)?;
                            if inside(ip.value()) {
                                params.push(ip.param_on_first());
                            }
                        }
                        for j in 1..=int_cc.nb_segments()? {
                            let is = int_cc.segment(j)?;
                            if is.has_first_point() {
                                let ip = is.first_point()?;
                                if inside(ip.value()) {
                                    params.push(ip.param_on_first());
                                }
                            }
                            if is.has_last_point() {
                                let ip = is.last_point()?;
                                if inside(ip.value()) {
                                    params.push(ip.param_on_first());
                                }
                            }
                        }
                    }
                }
            }
            if !params.is_empty() {
                if params.len() == 1 {
                    let pnt_first = the_curve.value(first)?;
                    if inside(&pnt_first) {
                        if last > params[0] {
                            last = params[0];
                        }
                    } else if first < params[0] {
                        first = params[0];
                    }
                } else {
                    let mut fpar = precision::REAL_LAST;
                    let mut lpar = precision::REAL_FIRST;
                    for &p in &params {
                        if p < fpar {
                            fpar = p;
                        }
                        if p > lpar {
                            lpar = p;
                        }
                    }
                    if first < fpar {
                        first = fpar;
                    }
                    if last > lpar {
                        last = lpar;
                    }
                }
            }
            rep.set_range(first, last);
            // update FirstParOnPC and LastParOnPC
            if first > first_on_pc {
                first_on_pc = first;
                min_pc = Some(the_curve.clone());
                min_surf = Some(the_surf.clone());
                min_loc = rep.location().clone();
            }
            if last < last_on_pc {
                last_on_pc = last;
                min_pc = Some(the_curve.clone());
                min_surf = Some(the_surf.clone());
                min_loc = rep.location().clone();
            }
        }
    }

    let (c3d, mut f, mut l) = bt::curve_transformed(&ne)?;
    if nb_pcurves == 0 {
        return Err(Error::NotImplemented(
            "BRepOffset_Inter2d::ExtentEdge: edge without pcurves",
        ));
    }
    let min_loc = e.location().multiplied(&min_loc);
    let (Some(min_pc), Some(min_surf)) = (min_pc, min_surf) else {
        return Err(Error::Construction("ExtentEdge: no pcurve to follow"));
    };
    let Some(c3d) = c3d else {
        if bt::degenerated(e) {
            return Ok(Some(ne));
        }
        return Err(Error::NotImplemented(
            "BRepOffset_Inter2d::ExtentEdge: edge without 3D curve",
        ));
    };
    if min_pc.is_closed() {
        f = first_on_pc;
        l = last_on_pc;
    } else if c3d.is_periodic() {
        let delta = (c3d.period()? - (l - f)) * 0.5 * 0.95;
        f -= delta;
        l += delta;
    } else if c3d.is_closed() {
        l -= 0.05 * (l - f);
    } else {
        f = first_on_pc;
        l = last_on_pc;
        let trsf = *min_loc.transformation();
        if !precision::is_infinite(first_on_pc) {
            let p2d1 = min_pc.value(first_on_pc)?;
            let p1 = min_surf.value(p2d1.x(), p2d1.y())?.transformed(&trsf);
            let proj = ProjectPointOnCurve::new(&p1, &c3d).map_err(extrema)?;
            if proj.nb_points() > 0 {
                f = proj.lower_distance_parameter().map_err(extrema)?;
            }
        }
        if !precision::is_infinite(last_on_pc) {
            let p2d2 = min_pc.value(last_on_pc)?;
            let p2 = min_surf.value(p2d2.x(), p2d2.y())?.transformed(&trsf);
            let proj = ProjectPointOnCurve::new(&p2, &c3d).map_err(extrema)?;
            if proj.nb_points() > 0 {
                l = proj.lower_distance_parameter().map_err(extrema)?;
            }
        }
    }
    bb.range(&ne, f, l, false)?;
    if !precision::is_infinite(f) && !precision::is_infinite(l) {
        same_parameter_shape(ne.as_shape(), precision::confusion(), true)?;
    }
    Ok(Some(ne))
}

/// The static `UpdateVertex`: `v`, at an end of the offset edge `oe`, is put on the extended edge
/// `ne` at the same parameter when `ne` passes there.
fn update_vertex(v: &Vertex, oe: &Edge, ne: &Edge, tol_conf: f64) -> Result<bool> {
    let oc = BRepAdaptorCurve::new(oe)?;
    let nc = BRepAdaptorCurve::new(ne)?;
    let of = oc.first_parameter();
    let ol = oc.last_parameter();
    let nf = nc.first_parameter();
    let nl = nc.last_parameter();
    let mut u = 0.0;
    let par_tol = precision::p_confusion();
    let p = bt::pnt(v);
    let mut ok = false;
    if p.distance(&oc.d0(of)?) < tol_conf
        && of >= nf + par_tol
        && of <= nl + par_tol
        && p.distance(&nc.d0(of)?) < tol_conf
    {
        ok = true;
        u = of;
    }
    if p.distance(&oc.d0(ol)?) < tol_conf
        && ol >= nf + par_tol
        && ol <= nl + par_tol
        && p.distance(&nc.d0(ol)?) < tol_conf
    {
        ok = true;
        u = ol;
    }
    if ok {
        let vi = Vertex::from_shape_unchecked(v.as_shape().oriented(Orientation::Internal));
        Builder.update_vertex_on_edge(&vi, u, ne, bt::tolerance_edge(ne))?;
    }
    Ok(ok)
}

/// The edges of the forward wires of `fi`, walked as `BRepTools_WireExplorer` does, with the
/// pairs (current edge, next edge) `ConnexIntByInt` and `ConnexIntByIntInVert` visit.
fn wire_edges(fi: &Face, w: &Shape) -> Result<Vec<Edge>> {
    let wf = Wire::from_shape_unchecked(w.oriented(Orientation::Forward));
    let ff = Face::from_shape_unchecked(fi.as_shape().oriented(Orientation::Forward));
    let mut wexp = WireExplorer::with_face(&wf, &ff)?;
    let mut out = Vec::new();
    while wexp.more() {
        out.push(wexp.current().clone());
        wexp.next()?;
    }
    Ok(out)
}

/// `BRepOffset_Inter2d::ConnexIntByInt`: in the extended offset face of `fi`, each section edge is
/// cut against the section or extended edges coming from the next edge of `fi`'s wires; the
/// offset edges next to the section edges are extended first (`ExtentEdge`, into `mes`).
#[allow(clippy::too_many_arguments)]
pub(super) fn connex_int_by_int(
    fi: &Face,
    ofi: &Offset,
    mes: &mut ShapeMap,
    build: &ShapeMap,
    as_des: &AsDes,
    as_des2d: &mut AsDes,
    offset: f64,
    tol: f64,
    analyse: &Analyse,
    faces_with_verts: &mut IndexedMapOfShape,
    image_vv: &mut Image,
    edge_int_edges: &mut HashMap<ShapeKey, Vec<Shape>>,
    dmvv: &mut VertexChains,
) -> Result<bool> {
    // Extension of edges.
    for (_v, l) in map_vertex_edges(fi.as_shape()) {
        let ya_build = l.iter().any(|e| get(build, e).is_some());
        if !ya_build {
            continue;
        }
        for ei in &l {
            if ei.orientation() != Orientation::Forward && ei.orientation() != Orientation::Reversed
            {
                continue;
            }
            let oe = ofi.generated(ei);
            if get(mes, &oe).is_none() && get(build, ei).is_none() {
                let Some(ne) = extent_edge(&edge(&oe), offset)? else {
                    return Ok(false);
                };
                mes.insert(ShapeKey(oe), ne.as_shape().clone());
            }
        }
    }

    let mut fio = ofi.face().clone();
    if let Some(x) = get(mes, fio.as_shape()) {
        fio = Face::from_shape_unchecked(x.clone());
    }
    let bas = BRepAdaptorSurface::new(&fio, true)?;

    for w in explore(
        &fi.as_shape().oriented(Orientation::Forward),
        ShapeEnum::Wire,
    ) {
        let edges = wire_edges(fi, &w)?;
        if edges.is_empty() {
            continue; // Protection from case when explorer does not contain edges.
        }
        let first_e = edges[0].clone();
        let mut cur_e = first_e.clone();
        for k in 1..=edges.len() {
            let mut next_e = if k < edges.len() {
                edges[k].clone()
            } else {
                first_e.clone()
            };
            if cur_e.is_same(next_e.as_shape()) {
                continue;
            }
            let vref = common_vertex(&cur_e, &next_e);
            cur_e = edge(&analyse.edge_replacement(fi, &cur_e));
            next_e = edge(&analyse.edge_replacement(fi, &next_e));
            let ceo = edge(&ofi.generated(cur_e.as_shape()));
            let neo = edge(&ofi.generated(next_e.as_shape()));
            // Inter processing of images of CurE NextE.
            let mut or1 = Orientation::External;
            let mut or2 = Orientation::External;
            let mut ne1seq: Vec<Shape> = Vec::new();
            let mut ne2seq: Vec<Shape> = Vec::new();
            let choice = if let (Some(ne1), Some(ne2)) =
                (get(build, cur_e.as_shape()), get(build, next_e.as_shape()))
            {
                ne1seq = get_edges_oriented_in_face(ne1, &fio, as_des)?;
                ne2seq = get_edges_oriented_in_face(ne2, &fio, as_des)?;
                or1 = Orientation::Reversed;
                or2 = Orientation::Forward;
                1
            } else if let (Some(ne1), Some(ne2)) =
                (get(build, cur_e.as_shape()), get(mes, neo.as_shape()))
            {
                ne1seq = get_edges_oriented_in_face(ne1, &fio, as_des)?;
                ne2seq.push(ne2.oriented(next_e.orientation()));
                or1 = Orientation::Reversed;
                or2 = Orientation::Forward;
                2
            } else if let (Some(ne1), Some(ne2)) =
                (get(build, next_e.as_shape()), get(mes, ceo.as_shape()))
            {
                ne1seq = get_edges_oriented_in_face(ne1, &fio, as_des)?;
                ne2seq.push(ne2.oriented(cur_e.orientation()));
                or1 = Orientation::Forward;
                or2 = Orientation::Reversed;
                3
            } else {
                0
            };
            if choice != 0 {
                // NE1,NE2 can be a compound of Edges.
                let (e1, e2) = if choice == 1 || choice == 2 {
                    (ne1seq.last(), ne2seq.first())
                } else {
                    (ne1seq.first(), ne2seq.last())
                };
                let (Some(e1), Some(e2)) = (e1.cloned(), e2.cloned()) else {
                    return Err(Error::Construction(
                        "BRepOffset_Inter2d::ConnexIntByInt: section edge not in its face",
                    ));
                };
                if e1.orientation() == Orientation::Reversed {
                    or1 = reverse(or1);
                }
                if e2.orientation() == Orientation::Reversed {
                    or2 = reverse(or2);
                }
                ref_edge_inter(
                    &fio,
                    &bas,
                    &edge(&e1),
                    &edge(&e2),
                    or1,
                    or2,
                    as_des2d,
                    tol,
                    true,
                    &vref,
                    image_vv,
                    dmvv,
                )?;
                edge_int_edges
                    .entry(ShapeKey(e1.clone()))
                    .or_default()
                    .push(e2.clone());
                edge_int_edges.entry(ShapeKey(e2)).or_default().push(e1);
                // check if some of the offset edges have been generated out of the common vertex
                if get(build, vref.as_shape()).is_some() {
                    faces_with_verts.add(fi.as_shape());
                }
            } else {
                let v = common_vertex(&ceo, &neo);
                if !v.is_null() {
                    for o in [&ceo, &neo] {
                        if let Some(m) = get(mes, o.as_shape()).cloned() {
                            update_vertex(&v, o, &edge(&m), tol)?;
                            as_des2d.add(&m, v.as_shape());
                        }
                    }
                }
            }
            // CurE = wexp.Current()
            if k < edges.len() {
                cur_e = edges[k].clone();
            }
        }
    }
    Ok(true)
}

/// `BRepOffset_Inter2d::ConnexIntByIntInVert`: in the extended offset face of `fi`, the edges
/// made at a vertex of `fi` are cut against the section or extended edges of the edges of `fi`
/// meeting there, and against each other.
#[allow(clippy::too_many_arguments)]
pub(super) fn connex_int_by_int_in_vert(
    fi: &Face,
    ofi: &Offset,
    mes: &ShapeMap,
    build: &ShapeMap,
    as_des: &AsDes,
    as_des2d: &mut AsDes,
    tol: f64,
    analyse: &Analyse,
    dmvv: &mut VertexChains,
) -> Result<()> {
    let mut fio = ofi.face().clone();
    if let Some(x) = get(mes, fio.as_shape()) {
        fio = Face::from_shape_unchecked(x.clone());
    }
    let me: Vec<Shape> = as_des.descendant(fio.as_shape()).to_vec();
    let in_me = |e: &Shape| me.iter().any(|x| x.is_same(e));
    let bas = BRepAdaptorSurface::new(&fio, true)?;

    for w in explore(
        &fi.as_shape().oriented(Orientation::Forward),
        ShapeEnum::Wire,
    ) {
        let edges = wire_edges(fi, &w)?;
        if edges.is_empty() {
            continue; // Protection from case when explorer does not contain edges.
        }
        let first_e = edges[0].clone();
        let mut cur_e = first_e.clone();
        for k in 1..=edges.len() {
            let mut next_e = if k < edges.len() {
                edges[k].clone()
            } else {
                first_e.clone()
            };
            let wexp_current = if k < edges.len() {
                edges[k].clone()
            } else {
                Edge::default()
            };
            if cur_e.is_same(next_e.as_shape()) {
                continue;
            }
            let vref = common_vertex(&cur_e, &next_e);
            let Some(ne3) = get(build, vref.as_shape()).cloned() else {
                cur_e = next_e;
                continue;
            };
            cur_e = edge(&analyse.edge_replacement(fi, &cur_e));
            next_e = edge(&analyse.edge_replacement(fi, &next_e));
            let ceo = ofi.generated(cur_e.as_shape());
            let neo = ofi.generated(next_e.as_shape());
            let or1 = Orientation::External;
            let or2 = Orientation::External;
            let (ne1, ne2) = if let (Some(a), Some(b)) =
                (get(build, cur_e.as_shape()), get(build, next_e.as_shape()))
            {
                (a.clone(), b.clone())
            } else if let (Some(a), Some(b)) = (get(build, cur_e.as_shape()), get(mes, &neo)) {
                (a.clone(), b.clone())
            } else if let (Some(a), Some(b)) = (get(build, next_e.as_shape()), get(mes, &ceo)) {
                (a.clone(), b.clone())
            } else {
                cur_e = wexp_current;
                continue;
            };
            // intersect edges generated from vertex with the edges of the face
            let ne3_edges = explore(&ne3, ShapeEnum::Edge);
            for (i3, e3s) in ne3_edges.iter().enumerate() {
                if !in_me(e3s) {
                    continue;
                }
                let e3 = edge(e3s);
                // intersection with first edge, then with second edge
                for nex in [&ne1, &ne2] {
                    for exs in explore(nex, ShapeEnum::Edge) {
                        let ex = edge(&exs);
                        let mut empty_image = Image::new();
                        let coincide = ref_edge_inter(
                            &fio,
                            &bas,
                            &ex,
                            &e3,
                            or1,
                            or2,
                            as_des2d,
                            tol,
                            true,
                            &vref,
                            &mut empty_image,
                            dmvv,
                        )?;
                        if coincide {
                            // in case of coincidence trim the edge E3 the same way as E1
                            let lv = as_des2d.descendant(&exs).to_vec();
                            store_vertices_on_edge(&e3, &lv, tol, as_des2d, dmvv)?;
                        }
                    }
                }
                // intersection of the edges generated from vertex among themselves
                let start = ne3_edges.iter().position(|x| e3s.is_same(x)).unwrap_or(i3);
                for e3n in ne3_edges.iter().skip(start + 1) {
                    if in_me(e3n) {
                        let mut empty_image = Image::new();
                        ref_edge_inter(
                            &fio,
                            &bas,
                            &edge(e3n),
                            &e3,
                            or1,
                            or2,
                            as_des2d,
                            tol,
                            true,
                            &vref,
                            &mut empty_image,
                            dmvv,
                        )?;
                    }
                }
            }
            cur_e = wexp_current;
        }
    }
    Ok(())
}
