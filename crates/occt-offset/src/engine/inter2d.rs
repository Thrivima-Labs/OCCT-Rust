//! Port of `BRepOffset_Inter2d::Compute` and `BRepOffset_Inter2d::FuseVertices` (OCCT 8.0.2) with
//! their `EdgeInter` and `Store` helpers: the edges a face keeps after the 3D intersections are
//! cut against each other in the face's parameter plane, and the vertices found at one point by
//! several faces are fused.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};

use occt_bop::ShapeKey;
use occt_bopds::AlgoTools;
use occt_brepadaptor::brep::{BRepAdaptorCurve, BRepAdaptorCurve2d, BRepAdaptorSurface};
use occt_brepbuilder2::brep_lib::curves::build_curve3d;
use occt_geom::adaptor2d::Geom2dAdaptorCurve;
use occt_gp::{precision, Pnt};
use occt_int2d::ginter::GInter;
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{top_exp, Builder, Edge, Face, Orientation, Shape, Vertex};

use crate::error::Result;
use crate::shape_maps::{AsDes, Image};

/// `NCollection_IndexedDataMap<Vertex, List<Vertex>>` of the vertices found coincident.
#[derive(Default)]
pub struct VertexChains {
    keys: Vec<Shape>,
    map: HashMap<ShapeKey, Vec<Shape>>,
}

impl VertexChains {
    fn push(&mut self, k: &Shape, v: Shape) {
        let e = self.map.entry(ShapeKey(k.clone())).or_insert_with(|| {
            self.keys.push(k.clone());
            Vec::new()
        });
        e.push(v);
    }
}

/// `Store(Edge, LV, Tol, IsToUpdate=false, AsDes2d, DMVV)`.
fn store_edge(
    e: &Edge,
    lv: &[Shape],
    tol: f64,
    as_des: &mut AsDes,
    dmvv: &mut VertexChains,
) -> Result<()> {
    let bb = Builder;
    for v in lv {
        bb.update_vertex_tol(&Vertex::from_shape_unchecked(v.clone()), tol)?;
    }
    let lv_ex: Vec<Shape> = as_des.descendant(e.as_shape()).to_vec();
    if lv_ex.is_empty() {
        if !lv.is_empty() {
            as_des.add_list(e.as_shape(), lv);
        }
        return Ok(());
    }
    let mut seen = HashSet::new();
    for vs in lv {
        if !seen.insert(ShapeKey(vs.clone())) {
            continue;
        }
        let v = Vertex::from_shape_unchecked(vs.clone());
        let p = bt::pnt(&v);
        let tolv = bt::tolerance_vertex(&v);
        let mut lvc = Vec::new();
        let mut found_same = false;
        for vex in &lv_ex {
            if vs.is_same(vex) {
                found_same = true;
                break;
            }
            let vx = Vertex::from_shape_unchecked(vex.clone());
            if p.is_equal(&bt::pnt(&vx), tolv + bt::tolerance_vertex(&vx)) {
                lvc.push(vex.clone());
            }
        }
        if found_same {
            continue;
        }
        if !lvc.is_empty() {
            for vc in &lvc {
                dmvv.push(vc, vs.clone());
            }
            for vc in lvc {
                dmvv.push(vs, vc);
            }
        }
        as_des.add(e.as_shape(), vs);
    }
    Ok(())
}

/// `EdgeInter` of `BRepOffset_Inter2d.cxx` (WithOri = true).
#[allow(clippy::too_many_arguments)]
fn edge_inter(
    f: &Face,
    bas: &BRepAdaptorSurface,
    e1: &Edge,
    e2: &Edge,
    as_des: &mut AsDes,
    tol: f64,
    dmvv: &mut VertexChains,
) -> Result<()> {
    if e1.is_same(e2.as_shape()) {
        return Ok(());
    }
    let tol_dub = 1e-7;
    let (f1r, l1r) = bt::range(e1);
    let (f2r, l2r) = bt::range(e2);
    let ce1 = BRepAdaptorCurve::on_face(e1, f)?;
    let ce2 = BRepAdaptorCurve::on_face(e2, f)?;
    let bb = Builder;
    let mut lv1: Vec<Shape> = Vec::new();
    let mut lv2: Vec<Shape> = Vec::new();

    if top_exp::common_vertex(e1, e2).is_none() {
        let _ = build_curve3d(e1, 1e-5, Continuity::C1, 14, 0);
        let _ = build_curve3d(e2, 1e-5, Continuity::C1, 14, 0);
        let with_degen = bt::degenerated(e1) || bt::degenerated(e2);
        let mut deg_point = Pnt::new(0.0, 0.0, 0.0);
        if with_degen {
            let ed = if bt::degenerated(e1) { e1 } else { e2 };
            let (vd, _) = top_exp::vertices(ed, false);
            deg_point = if !vd.is_null() {
                bt::pnt(&vd)
            } else {
                let c = BRepAdaptorCurve::on_face(ed, f)?;
                c.d0(c.first_parameter())?
            };
        }
        let (pc1, a1, b1, _) = bt::curve_on_surface(e1, f);
        let (pc2, a2, b2, _) = bt::curve_on_surface(e2, f);
        let (Some(pc1), Some(pc2)) = (pc1, pc2) else {
            return Ok(());
        };
        let gac1 = Geom2dAdaptorCurve::with_bounds(&pc1, a1, b1)?;
        let gac2 = Geom2dAdaptorCurve::with_bounds(&pc2, a2, b2)?;
        let mut inter = GInter::new();
        inter.perform(&gac1, &gac2, tol_dub, tol_dub)?;
        let nb = inter.nb_points().unwrap_or(0);
        let mut res: Vec<(Pnt, f64, f64)> = Vec::new();
        for i in 1..=nb {
            let ip = inter.point(i)?;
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
            let pce1 = BRepAdaptorCurve2d::new(e1, f)?;
            let pce2 = BRepAdaptorCurve2d::new(e2, f)?;
            let d1 = pce1.d1(t1)?;
            let d2 = pce2.d1(t2)?;
            let (v1, v2) = (d1.d1, d2.d1);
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
            lv1.push(nv.as_shape().oriented(oo1));
            lv2.push(nv.as_shape().oriented(oo2));
        }
    }

    // vertices of the edges in contact
    let (a0, a1) = top_exp::vertices(e1, false);
    let (b0, b1) = top_exp::vertices(e2, false);
    let va = [a0, a1];
    let vb = [b0, b1];
    for (j, vj) in va.iter().enumerate() {
        if vj.is_null() {
            continue;
        }
        for (k, vk) in vb.iter().enumerate() {
            if vk.is_null() {
                continue;
            }
            if vj.is_same(vk.as_shape()) && as_des.has_ascendant(vj.as_shape()) {
                continue;
            }
            let p1 = bt::pnt(vj);
            let p2 = bt::pnt(vk);
            if p1.distance(&p2) < tol {
                let atol = bt::tolerance_vertex(vj).max(bt::tolerance_vertex(vk));
                let v = bb.make_vertex(&p1, precision::confusion());
                let u1 = if j == 0 { f1r } else { l1r };
                let u2 = if k == 0 { f2r } else { l2r };
                let vi = Vertex::from_shape_unchecked(v.as_shape().oriented(Orientation::Internal));
                bb.update_vertex_on_edge(&vi, u1, e1, atol)?;
                bb.update_vertex_on_edge(&vi, u2, e2, atol)?;
                lv1.insert(0, v.as_shape().oriented(vj.orientation()));
                lv2.insert(0, v.as_shape().oriented(vk.orientation()));
            }
        }
    }

    if !lv1.is_empty() {
        // purge the vertices found twice
        loop {
            let mut purged = false;
            'outer: for i in 0..lv1.len() {
                let a = Vertex::from_shape_unchecked(lv1[i].clone());
                let pa = bt::pnt(&a);
                let ta = bt::tolerance_vertex(&a);
                for j in 0..i {
                    let b = Vertex::from_shape_unchecked(lv1[j].clone());
                    if pa.is_equal(&bt::pnt(&b), ta.max(bt::tolerance_vertex(&b))) {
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
        let tol_store = (bt::tolerance_edge(e1) + bt::tolerance_edge(e2)).max(tol);
        store_edge(e1, &lv1, tol_store, as_des, dmvv)?;
        store_edge(e2, &lv2, tol_store, as_des, dmvv)?;
    }
    Ok(())
}

/// `BRepOffset_Inter2d::Compute`: the edges of `f` met in the 3D intersections are cut against the
/// others of `f` that are new or not yet bounding it.
pub fn compute(
    as_des: &mut AsDes,
    f: &Face,
    new_edges: &HashSet<ShapeKey>,
    tol: f64,
    edge_int_edges: &HashMap<ShapeKey, Vec<Shape>>,
    dmvv: &mut VertexChains,
) -> Result<()> {
    let edges_of_face: HashSet<ShapeKey> =
        super::inter3d::explore(f.as_shape(), occt_topo::ShapeEnum::Edge)
            .into_iter()
            .map(ShapeKey)
            .collect();
    let le: Vec<Shape> = as_des.descendant(f.as_shape()).to_vec();
    let bas = BRepAdaptorSurface::new(f, true)?;
    let ff = Face::from_shape_unchecked(f.as_shape().oriented(Orientation::Forward));
    for (i, e1s) in le.iter().enumerate() {
        for e2s in le.iter().take(i) {
            let mut to_intersect = true;
            if let Some(el) = edge_int_edges.get(&ShapeKey(e1s.clone())) {
                if el.iter().any(|x| x.is_same(e2s)) {
                    to_intersect = false;
                }
                if to_intersect {
                    for an in el {
                        if let Some(el2) = edge_int_edges.get(&ShapeKey(an.clone())) {
                            if el2.iter().any(|x| x.is_same(e2s)) {
                                to_intersect = false;
                            }
                        }
                    }
                }
            }
            let k1 = ShapeKey(e1s.clone());
            let k2 = ShapeKey(e2s.clone());
            if to_intersect
                && (!edges_of_face.contains(&k1) || !edges_of_face.contains(&k2))
                && (new_edges.contains(&k1) || new_edges.contains(&k2))
            {
                let e1 = Edge::from_shape_unchecked(e1s.clone());
                let e2 = Edge::from_shape_unchecked(e2s.clone());
                edge_inter(&ff, &bas, &e1, &e2, as_des, tol, dmvv)?;
            }
        }
    }
    Ok(())
}

fn make_chain(
    v: &Shape,
    dmvv: &VertexChains,
    done: &mut HashSet<ShapeKey>,
    chain: &mut Vec<Shape>,
) {
    if done.insert(ShapeKey(v.clone())) {
        chain.push(v.clone());
        if let Some(lv) = dmvv.map.get(&ShapeKey(v.clone())) {
            for x in lv.clone() {
                make_chain(&x, dmvv, done, chain);
            }
        }
    }
}

/// `BRepOffset_Inter2d::FuseVertices`: each chain of coincident vertices becomes one vertex.
pub fn fuse_vertices(
    dmvv: &VertexChains,
    as_des: &mut AsDes,
    image_vv: &mut Image,
) -> Result<bool> {
    let bb = Builder;
    let mut done = HashSet::new();
    for k in &dmvv.keys {
        let mut chain = Vec::new();
        make_chain(k, dmvv, &mut done, &mut chain);
        if chain.len() < 2 {
            continue;
        }
        let lv: Vec<Vertex> = chain
            .iter()
            .map(|s| Vertex::from_shape_unchecked(s.clone()))
            .collect();
        let Some(v_new) = AlgoTools::make_vertex(&lv) else {
            continue;
        };
        let v_new_int =
            Vertex::from_shape_unchecked(v_new.as_shape().oriented(Orientation::Internal));
        for v_old in &chain {
            let v_old_int = Vertex::from_shape_unchecked(v_old.oriented(Orientation::Internal));
            for es in as_des.ascendant(v_old).to_vec() {
                let e = Edge::from_shape_unchecked(es);
                let tol_e = bt::tolerance_edge(&e);
                let Ok(t) = bt::parameter(&v_old_int, &e) else {
                    return Ok(false);
                };
                bb.update_vertex_on_edge(&v_new_int, t, &e, tol_e)?;
            }
            as_des.replace(v_old, v_new.as_shape());
            if image_vv.is_image(v_old) {
                let pro = image_vv.image_from(v_old)?.clone();
                image_vv.add(&pro, &v_new.as_shape().oriented(Orientation::Forward))?;
            }
        }
    }
    Ok(true)
}

/// An error of `occt_extrema`, as the engine reports it.
pub(super) fn extrema(e: occt_extrema::Error) -> crate::error::Error {
    crate::error::Error::Other(format!("extrema: {e}"))
}

/// `Store(Edge, LV, Tol, IsToUpdate=false, AsDes2d, DMVV)`, for the intersection join
/// (`engine::inter2d_join`).
pub(super) fn store_vertices(
    e: &Edge,
    lv: &[Shape],
    tol: f64,
    as_des: &mut AsDes,
    dmvv: &mut VertexChains,
) -> Result<()> {
    store_edge(e, lv, tol, as_des, dmvv)
}

/// `Store(Edge, LV, Tol, IsToUpdate=true, AsDes2d, DMVV)`: as `store_vertices`, the vertices also
/// put on the edge at their projections (those farther than their tolerances are left out).
pub(super) fn store_vertices_on_edge(
    e: &Edge,
    lv: &[Shape],
    tol: f64,
    as_des: &mut AsDes,
    dmvv: &mut VertexChains,
) -> Result<()> {
    let bb = Builder;
    for v in lv {
        bb.update_vertex_tol(&Vertex::from_shape_unchecked(v.clone()), tol)?;
    }
    let lv_ex: Vec<Shape> = as_des.descendant(e.as_shape()).to_vec();
    let (c, t1, t2) = bt::curve_transformed(e)?;
    let c = c.ok_or(crate::error::Error::Construction(
        "BRepOffset_Inter2d Store: edge without 3D curve",
    ))?;
    let tol_e = bt::tolerance_edge(e);
    let mut seen = HashSet::new();
    for vs in lv {
        if !seen.insert(ShapeKey(vs.clone())) {
            continue;
        }
        let v = Vertex::from_shape_unchecked(vs.clone());
        let p = bt::pnt(&v);
        let tolv = bt::tolerance_vertex(&v);
        let mut lvc = Vec::new();
        let mut found_same = false;
        for vex in &lv_ex {
            if vs.is_same(vex) {
                found_same = true;
                break;
            }
            let vx = Vertex::from_shape_unchecked(vex.clone());
            if p.is_equal(&bt::pnt(&vx), tolv + bt::tolerance_vertex(&vx)) {
                lvc.push(vex.clone());
            }
        }
        if found_same {
            continue;
        }
        // get parameter of the vertex on the edge
        let proj =
            occt_extrema::ProjectPointOnCurve::with_range(&p, &c, t1, t2).map_err(extrema)?;
        if proj.nb_points() == 0 {
            continue;
        }
        if proj.lower_distance().map_err(extrema)? > tolv + tol_e {
            continue;
        }
        let t = proj.lower_distance_parameter().map_err(extrema)?;
        let vi = Vertex::from_shape_unchecked(vs.oriented(Orientation::Internal));
        bb.update_vertex_on_edge(&vi, t, e, tolv)?;
        if !lvc.is_empty() {
            for vc in &lvc {
                dmvv.push(vc, vs.clone());
            }
            for vc in lvc {
                dmvv.push(vs, vc);
            }
        }
        as_des.add(e.as_shape(), vs);
    }
    Ok(())
}
