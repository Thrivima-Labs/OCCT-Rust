//! The intersection join of the classic `BRepOffset_MakeOffset` (OCCT 8.0.2),
//! `GeomAbs_Intersection` without the complete-intersection mode: `BuildOffsetByInter` with its
//! helpers `IntersectEdges`, `TrimEdges`, `TrimEdge`, `GetEnlargedFaces` and `IsPlanar`, and
//! `BRepOffset_Inter3d::ConnexIntByInt`. The offset faces are extended (`EnLargeFace`), cut by
//! their neighbours across the convex and concave edges, and the cut edges bound new faces made by
//! `BRepOffset_MakeLoops::Build`; the rest of `MakeOffsetShape` is the arc join's.
//!
//! Not ported: the complete-intersection mode (`BuildSplitsOfExtendedFaces` for planar shapes,
//! `BRepOffset_Tool::CorrectOrientation` otherwise), the caps (`ContextIntByInt`), and the
//! linearization of non-elementary faces in `IsPlanar` (`GeomLib_IsPlanarSurface`).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};

use occt_bop::ShapeKey;
use occt_bopds::AlgoTools;
use occt_brepadaptor::brep::{BRepAdaptorCurve, BRepAdaptorSurface};
use occt_brepbuilder2::brep_lib::same_parameter::same_parameter_shape;
use occt_extrema::ProjectPointOnCurve;
use occt_geom::{CurveType, Surface, SurfaceType};
use occt_gp::precision;
use occt_topo::brep::tool as bt;
use occt_topo::{
    top_exp, Builder, Edge, Face, IndexedDataMapOfShape, IndexedMapOfShape, Orientation, Shape,
    ShapeEnum, Vertex,
};

use super::extent::{check_bounds, en_large_face};
use super::inter2d::{self, VertexChains};
use super::inter2d_join;
use super::inter3d::{explore, Inter3dEngine};
use super::loops::MakeLoopsEngine;
use super::tool::{self, Side};
use super::OffsetEngine;
use crate::analyse::Analyse;
use crate::enums::TypeOfConcavity;
use crate::error::{Error, Result};
use crate::offset::Offset;
use crate::shape_maps::{AsDes, Image};

/// `MES` and `Build` of `BuildOffsetByInter`: maps of shapes keyed as `TopTools_ShapeMapHasher`.
pub(super) type ShapeMap = HashMap<ShapeKey, Shape>;

fn get<'a>(m: &'a ShapeMap, s: &Shape) -> Option<&'a Shape> {
    m.get(&ShapeKey(s.clone()))
}

fn offset_of<'a>(map_sf: &'a HashMap<ShapeKey, Offset>, s: &Shape) -> Result<&'a Offset> {
    map_sf.get(&ShapeKey(s.clone())).ok_or(Error::Construction(
        "BuildOffsetByInter: face without offset",
    ))
}

/// `TopoDS_Iterator`: the direct children of `s`.
fn children(s: &Shape) -> Vec<Shape> {
    let mut out = Vec::new();
    let mut it = occt_topo::topods::Iterator::of(s);
    while it.more() {
        out.push(it.value().clone());
        it.next();
    }
    out
}

/// `TopExp::MapShapes(S, T, M)`: adds the sub-shapes of type `t` of `s` to `m`.
fn map_shapes(s: &Shape, t: ShapeEnum, m: &mut IndexedMapOfShape) {
    for x in explore(s, t) {
        m.add(&x);
    }
}

/// `BRepOffset_MakeOffset::IsPlanar`: whether every face is planar.
///
/// Departure: OCCT also replaces the faces whose surface `GeomLib_IsPlanarSurface` finds planar
/// by planar faces (linearization); that check is not ported, so a face that is neither a plane
/// nor an elementary surface is refused with `NotImplemented`.
pub(super) fn is_planar(shape: &Shape) -> Result<bool> {
    let mut is_non_planar_found = false;
    for fs in explore(shape, ShapeEnum::Face) {
        let f = Face::from_shape_unchecked(fs);
        let bas = BRepAdaptorSurface::new(&f, false)?;
        if bas.get_type() == SurfaceType::Plane {
            continue;
        }
        let (s, _) = bt::surface(&f);
        let s = s.ok_or(Error::Construction("IsPlanar: face without surface"))?;
        let base = match s.as_ref() {
            Surface::RectangularTrimmed(t) => t.basis_surface().as_ref(),
            x => x,
        };
        match base {
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {
                is_non_planar_found = true;
            }
            _ => {
                return Err(Error::NotImplemented(
                    "BRepOffset_MakeOffset::IsPlanar: GeomLib_IsPlanarSurface (linearization)",
                ));
            }
        }
    }
    Ok(!is_non_planar_found)
}

/// `BRepOffset_Inter3d::ConnexIntByInt`: the extended offset faces (`MES`) of the faces meeting at
/// a convex or concave edge (and, for planar shapes, at a vertex only) are intersected; `Build`
/// takes each such edge or vertex to the compound of the section edges.
#[allow(clippy::too_many_arguments)]
fn connex_int_by_int(
    inter: &mut Inter3dEngine,
    as_des: &mut AsDes,
    si: &Shape,
    map_sf: &HashMap<ShapeKey, Offset>,
    analyse: &mut Analyse,
    mes: &mut ShapeMap,
    build: &mut ShapeMap,
    failed: &mut Vec<Shape>,
    is_planar: bool,
) -> Result<()> {
    let bb = Builder;
    let mut ve_map = IndexedMapOfShape::new();
    map_shapes(si, ShapeEnum::Edge, &mut ve_map);
    // Take the vertices for treatment
    let mut nb = 0;
    if is_planar {
        nb = ve_map.extent();
        for i in 1..=nb {
            let e = ve_map.find_key(i).clone();
            if let Some(fgen) = analyse.generated(&e).cloned() {
                if !fgen.is_null() {
                    map_shapes(&fgen, ShapeEnum::Edge, &mut ve_map);
                }
            }
        }
        // Add vertices for treatment
        map_shapes(si, ShapeEnum::Vertex, &mut ve_map);
        for nf in analyse.new_faces().to_vec() {
            map_shapes(&nf, ShapeEnum::Vertex, &mut ve_map);
        }
    }
    let mut dmvlf1: HashMap<ShapeKey, Vec<Shape>> = HashMap::new();
    let mut dmvlf2: HashMap<ShapeKey, Vec<Shape>> = HashMap::new();
    let mut dmintff: HashMap<ShapeKey, Vec<Shape>> = HashMap::new();
    let mut dminte: IndexedDataMapOfShape<Vec<Shape>> = IndexedDataMapOfShape::new();

    if is_planar {
        // Find internal edges in the faces to skip them while preparing faces for intersection
        // through vertices
        let mut dmfei: HashMap<ShapeKey, HashSet<ShapeKey>> = HashMap::new();
        for fx in explore(si, ShapeEnum::Face) {
            let mut mei = HashSet::new();
            for ex in explore(&fx, ShapeEnum::Edge) {
                if ex.orientation() != Orientation::Forward
                    && ex.orientation() != Orientation::Reversed
                {
                    mei.insert(ShapeKey(ex));
                }
            }
            if !mei.is_empty() {
                dmfei.insert(ShapeKey(fx), mei);
            }
        }
        // Analyze faces connected through vertices
        let nb_all = ve_map.extent();
        for i in (nb + 1)..=nb_all {
            let s = ve_map.find_key(i).clone();
            if s.shape_type() != ShapeEnum::Vertex {
                continue;
            }
            // Find faces connected to the vertex
            let mut lf: Vec<Shape> = Vec::new();
            for e in analyse.ancestors_of(&s).to_vec() {
                for fa in analyse.ancestors_of(&e) {
                    if !lf.iter().any(|x| x.is_equal(fa)) {
                        lf.push(fa.clone());
                    }
                }
            }
            if lf.len() < 2 {
                continue;
            }
            // build lists of faces connected to the same vertex by looking for the pairs in
            // which the vertex is alone (not connected to shared edges)
            let mut lf1 = Vec::new();
            let mut lf2 = Vec::new();
            for (k, fv1) in lf.iter().enumerate() {
                // get edges of first face connected to current vertex
                let mut me: HashSet<ShapeKey> = HashSet::new();
                let f1_internal = dmfei.get(&ShapeKey(fv1.clone()));
                let le1 = analyse.descendants(fv1, false).to_vec();
                // OCCT: a face without descendants is skipped (a null list pointer)
                if le1.is_empty() {
                    continue;
                }
                let mut broke = false;
                for e in &le1 {
                    if f1_internal.is_some_and(|m| m.contains(&ShapeKey(e.clone()))) {
                        broke = true;
                        break;
                    }
                    if explore(e, ShapeEnum::Vertex).iter().any(|v| s.is_same(v)) {
                        me.insert(ShapeKey(e.clone()));
                    }
                }
                if broke {
                    continue;
                }
                // get to the next face in the list
                for fv2 in lf.iter().skip(k + 1) {
                    let f2_internal = dmfei.get(&ShapeKey(fv2.clone()));
                    let le2 = analyse.descendants(fv2, false).to_vec();
                    if le2.is_empty() {
                        continue;
                    }
                    let mut stopped = false;
                    for ev2 in &le2 {
                        if !me.contains(&ShapeKey(ev2.clone())) {
                            continue;
                        }
                        if f2_internal.is_some_and(|m| m.contains(&ShapeKey(ev2.clone()))) {
                            // Avoid intersection of faces connected by internal edge
                            stopped = true;
                            break;
                        }
                        if analyse.has_ancestor(ev2) && analyse.ancestors_of(ev2).len() == 2 {
                            // Faces will be intersected through the edge
                            stopped = true;
                            break;
                        }
                    }
                    if !stopped {
                        lf1.push(fv1.clone());
                        lf2.push(fv2.clone());
                    }
                }
            }
            if !lf1.is_empty() {
                dmvlf1.insert(ShapeKey(s.clone()), lf1);
                dmvlf2.insert(ShapeKey(s), lf2);
            }
        }
    }

    let nb_all = ve_map.extent();
    for i in 1..=nb_all {
        let s = ve_map.find_key(i).clone();
        let mut cur_side = inter.side;
        let mut ref_edge: Option<Edge> = None;
        let (lf1, lf2) = if s.shape_type() == ShapeEnum::Edge {
            // faces connected by the edge
            let e = Edge::from_shape_unchecked(s.clone());
            let Some(first) = analyse.edge_type(&e).first() else {
                continue;
            };
            let ot = first.kind();
            if ot != TypeOfConcavity::Convex && ot != TypeOfConcavity::Concave {
                continue;
            }
            cur_side = if ot == TypeOfConcavity::Concave {
                Side::In
            } else {
                Side::Out
            };
            // edge is of the proper type, return adjacent faces.
            let anc = analyse.ancestors_of(&s);
            if anc.len() != 2 {
                continue;
            }
            let pair = (vec![anc[0].clone()], vec![anc[1].clone()]);
            ref_edge = Some(e);
            pair
        } else {
            let Some(l1) = dmvlf1.get(&ShapeKey(s.clone())) else {
                continue;
            };
            let l2 = dmvlf2
                .get(&ShapeKey(s.clone()))
                .cloned()
                .unwrap_or_default();
            (l1.clone(), l2)
        };
        for (f1s, f2s) in lf1.iter().zip(lf2.iter()) {
            let f1 = Face::from_shape_unchecked(f1s.clone());
            let f2 = Face::from_shape_unchecked(f2s.clone());
            let of1 = offset_of(map_sf, f1s)?.face().clone();
            let of2 = offset_of(map_sf, f2s)?.face().clone();
            let mut nf = [Face::default(), Face::default()];
            for (k, (fi, ofi)) in [(&f1, &of1), (&f2, &of2)].into_iter().enumerate() {
                if let Some(x) = get(mes, ofi.as_shape()) {
                    nf[k] = Face::from_shape_unchecked(x.clone());
                } else {
                    let enlarge = check_bounds(fi, analyse)?;
                    let (n, _) = en_large_face(ofi, true, true, enlarge)?;
                    mes.insert(ShapeKey(ofi.as_shape().clone()), n.as_shape().clone());
                    nf[k] = n;
                }
            }
            let [nf1, nf2] = nf;
            if !inter.is_done(nf1.as_shape(), nf2.as_shape()) {
                let (lint1, lint2) = tool::inter3d(&nf1, &nf2, cur_side, ref_edge.as_ref())?;
                inter.mark_done(nf1.as_shape(), nf2.as_shape());
                if !lint1.is_empty() {
                    inter.store_sections(as_des, nf1.as_shape(), nf2.as_shape(), &lint1, &lint2);
                    let c = bb.make_compound();
                    if let Some(se) = get(build, &s) {
                        for ne in explore(se, ShapeEnum::Edge) {
                            bb.add(c.as_shape(), &ne)?;
                        }
                    }
                    for ne in &lint1 {
                        bb.add(c.as_shape(), ne)?;
                        // keep connection from new edge to shape from which it was created
                        let idx = dminte.add(ne, Vec::new());
                        dminte.change_from_index(idx).push(s.clone());
                        // keep connection to faces created the edge as well
                        dmintff.insert(ShapeKey(ne.clone()), vec![f1s.clone(), f2s.clone()]);
                    }
                    build.insert(ShapeKey(s.clone()), c.as_shape().clone());
                } else {
                    failed.push(s.clone());
                }
            } else {
                let lint1 = as_des.descendant(nf1.as_shape()).to_vec();
                let lint2 = as_des.descendant(nf2.as_shape()).to_vec();
                if !lint1.is_empty() {
                    let c = bb.make_compound();
                    if let Some(se) = get(build, &s) {
                        for ne in explore(se, ShapeEnum::Edge) {
                            bb.add(c.as_shape(), &ne)?;
                        }
                    }
                    for e1 in &lint1 {
                        for e2 in &lint2 {
                            if e1.is_same(e2) {
                                bb.add(c.as_shape(), e1)?;
                                if let Some(ls) = dminte.change_seek(e1) {
                                    ls.push(s.clone());
                                }
                            }
                        }
                    }
                    build.insert(ShapeKey(s.clone()), c.as_shape().clone());
                } else {
                    failed.push(s.clone());
                }
            }
        }
    }

    // create unique intersection for each localized shared part
    for i in 1..=dminte.extent() {
        let ls = dminte.find_from_index(i).clone();
        if ls.len() < 2 {
            continue;
        }
        // intersection edge
        let e = Edge::from_shape_unchecked(dminte.find_key(i).clone());
        // faces created the edge
        let lff = dmintff
            .get(&ShapeKey(e.as_shape().clone()))
            .cloned()
            .unwrap_or_default();
        let (Some(af1), Some(af2)) = (lff.first().cloned(), lff.last().cloned()) else {
            continue;
        };
        // list of vertices, and compound of edges to build connexity blocks
        let mut lv: Vec<Shape> = Vec::new();
        let ce = bb.make_compound();
        let mut ms: HashSet<ShapeKey> = HashSet::new();
        for s in &ls {
            ms.insert(ShapeKey(s.clone()));
            if s.shape_type() == ShapeEnum::Edge {
                bb.add(ce.as_shape(), s)?;
            } else {
                lv.push(s.clone());
            }
        }
        // look for additional edges to connect the shared parts
        let mut me_connection: HashSet<ShapeKey> = HashSet::new();
        for af in [&af1, &af2] {
            for ef in explore(af, ShapeEnum::Edge) {
                let k = ShapeKey(ef.clone());
                if ms.contains(&k) || me_connection.contains(&k) {
                    continue;
                }
                let (v1, v2) = top_exp::vertices(&Edge::from_shape_unchecked(ef.clone()), false);
                // find parts to which the edge is connected
                let mut counter = 0;
                for s in &ls {
                    if explore(s, ShapeEnum::Vertex)
                        .iter()
                        .any(|v| v.is_same(v1.as_shape()) || v.is_same(v2.as_shape()))
                    {
                        counter += 1;
                    }
                }
                if counter >= 2 {
                    bb.add(ce.as_shape(), &ef)?;
                    me_connection.insert(k);
                }
            }
        }
        let mut lcbe = occt_bop::tools::make_connexity_blocks_compounds(
            ce.as_shape(),
            ShapeEnum::Vertex,
            ShapeEnum::Edge,
        );
        // create connexity blocks for alone vertices
        let mut lcbv: Vec<Shape> = Vec::new();
        for v in &lv {
            // check if this vertex is contained in some connexity block of edges
            let mut found = false;
            for cb in &lcbe {
                if explore(cb, ShapeEnum::Vertex).iter().any(|x| v.is_same(x)) {
                    bb.add(cb, v)?;
                    found = true;
                    break;
                }
            }
            if !found {
                let cv = bb.make_compound();
                bb.add(cv.as_shape(), v)?;
                lcbv.push(cv.as_shape().clone());
            }
        }
        lcbe.extend(lcbv);
        if lcbe.len() == 1 {
            continue;
        }
        let nf1 = get(mes, offset_of(map_sf, &af1)?.face().as_shape())
            .cloned()
            .ok_or(Error::Construction("ConnexIntByInt: face not extended"))?;
        let nf2 = get(mes, offset_of(map_sf, &af2)?.face().as_shape())
            .cloned()
            .ok_or(Error::Construction("ConnexIntByInt: face not extended"))?;
        for cb in lcbe.iter().skip(1) {
            // make new edge with different tedge instance
            let (v1, v2) = top_exp::vertices(&e, false);
            let (t1, t2) = bt::range(&e);
            let new_edge = AlgoTools::make_split_edge(
                &e,
                (!v1.is_null()).then_some(&v1),
                t1,
                (!v2.is_null()).then_some(&v2),
                t2,
            )?;
            as_des.add(&nf1, new_edge.as_shape());
            as_des.add(&nf2, new_edge.as_shape());
            for s in children(cb) {
                if me_connection.contains(&ShapeKey(s.clone())) {
                    continue;
                }
                let ci = get(build, &s)
                    .cloned()
                    .ok_or(Error::Construction("ConnexIntByInt: shape not built"))?;
                let new_ci = bb.make_compound();
                for sx in explore(&ci, ShapeEnum::Edge) {
                    if !sx.is_same(e.as_shape()) {
                        bb.add(new_ci.as_shape(), &sx)?;
                    }
                }
                bb.add(new_ci.as_shape(), new_edge.as_shape())?;
                build.insert(ShapeKey(s), new_ci.as_shape().clone());
            }
        }
    }
    Ok(())
}

/// `TrimEdge` of `BRepOffset_MakeOffset.cxx`: the edge is cut to the farthest apart of the
/// vertices `AsDes2d` holds for it, which `AsDes` then holds as its ends; an uncut line is
/// dropped from `AsDes`.
///
/// Departure: the uncut copy kept for `BuildSplitsOfExtendedFaces` (`theETrimEInf`, made by
/// `MakeSplitEdge`) is not made, that mode not being ported.
fn trim_edge(ne: &Edge, as_des2d: &AsDes, as_des: &mut AsDes) -> Result<bool> {
    let same_par_tol = precision::confusion();
    let mut umin = precision::infinite();
    let mut umax = -umin;
    let le = as_des2d.descendant(ne.as_shape()).to_vec();
    let mut b_trim = false;
    if le.len() > 1 {
        let (mut v1, mut v2) = top_exp::vertices(ne, false);
        for vs in &le {
            let mut v = Vertex::from_shape_unchecked(vs.clone());
            if ne.orientation() == Orientation::Reversed {
                v = Vertex::from_shape_unchecked(v.as_shape().reversed());
            }
            let u = match bt::parameter_opt(&v, ne) {
                Some(u) => u,
                None => {
                    let (c, _, _) = bt::curve_transformed(ne)?;
                    let c = c.ok_or(Error::Construction("TrimEdge: edge without curve"))?;
                    let p = bt::pnt(&v);
                    let proj = ProjectPointOnCurve::new(&p, &c).map_err(inter2d::extrema)?;
                    if proj.nb_points() == 0 {
                        return Ok(false);
                    }
                    proj.lower_distance_parameter().map_err(inter2d::extrema)?
                }
            };
            if u < umin {
                umin = u;
                v1 = v.clone();
            }
            if u > umax {
                umax = u;
                v2 = v;
            }
        }
        if v1.is_null() || v2.is_null() {
            return Ok(false);
        }
        if !v1.is_same(v2.as_shape()) {
            ne.as_shape().set_free(true);
            let bb = Builder;
            let fwd = Edge::from_shape_unchecked(ne.as_shape().oriented(Orientation::Forward));
            let (vf, vl) = top_exp::vertices(&fwd, false);
            if !vf.is_null() {
                bb.remove(fwd.as_shape(), vf.as_shape())?;
            }
            if !vl.is_null() {
                bb.remove(fwd.as_shape(), vl.as_shape())?;
            }
            bb.add(
                fwd.as_shape(),
                &v1.as_shape().oriented(Orientation::Forward),
            )?;
            bb.add(
                fwd.as_shape(),
                &v2.as_shape().oriented(Orientation::Reversed),
            )?;
            bb.range(&fwd, umin, umax, false)?;
            as_des.add(ne.as_shape(), &v1.as_shape().oriented(Orientation::Forward));
            as_des.add(
                ne.as_shape(),
                &v2.as_shape().oriented(Orientation::Reversed),
            );
            same_parameter_shape(ne.as_shape(), same_par_tol, true)?;
            b_trim = true;
        }
    }
    if !b_trim {
        let bac = BRepAdaptorCurve::new(ne)?;
        if bac.get_type() == CurveType::Line && as_des.has_ascendant(ne.as_shape()) {
            as_des.remove(ne.as_shape())?;
        }
    }
    Ok(true)
}

/// `TrimEdges` of `BRepOffset_MakeOffset.cxx`: the edges made by the intersections (`Build`) and
/// the extended edges (`MES`) are cut to their intersection vertices (`TrimEdge`) and listed in
/// `new_edges`; the other offset edges go into `AsDes` with their extended faces.
///
/// Departure: `anEdgesOrigins` and the extended copies of the uncut lines (`theETrimEInf`) only
/// serve `BuildSplitsOfExtendedFaces`, which is not ported, and are not made.
#[allow(clippy::too_many_arguments)]
fn trim_edges(
    shape: &Shape,
    analyse: &Analyse,
    map_sf: &HashMap<ShapeKey, Offset>,
    mes: &ShapeMap,
    build: &ShapeMap,
    as_des: &mut AsDes,
    as_des2d: &AsDes,
    new_edges: &mut IndexedMapOfShape,
) -> Result<bool> {
    let mut lfaces: Vec<Shape> = explore(shape, ShapeEnum::Face);
    let mut mf_generated: HashSet<ShapeKey> = HashSet::new();
    let mut dmef: HashMap<ShapeKey, Vec<Shape>> = HashMap::new();
    for fg in analyse.new_faces() {
        lfaces.push(fg.clone());
        mf_generated.insert(ShapeKey(fg.clone()));
        // TopExp::MapShapesAndUniqueAncestors(aFG, EDGE, FACE, aDMEF)
        for e in explore(fg, ShapeEnum::Edge) {
            let l = dmef.entry(ShapeKey(e)).or_default();
            if !l.iter().any(|x| x.is_same(fg)) {
                l.push(fg.clone());
            }
        }
    }
    for fis in &lfaces {
        let mut nf = offset_of(map_sf, fis)?.face().as_shape().clone();
        if let Some(x) = get(mes, &nf) {
            nf = x.clone();
        }
        let mut view: HashSet<ShapeKey> = HashSet::new();
        let mut ve_map = IndexedMapOfShape::new();
        let fwd = fis.oriented(Orientation::Forward);
        map_shapes(&fwd, ShapeEnum::Edge, &mut ve_map);
        map_shapes(&fwd, ShapeEnum::Vertex, &mut ve_map);
        for i in 1..=ve_map.extent() {
            let s = ve_map.find_key(i).clone();
            if !view.insert(ShapeKey(s.clone())) {
                continue;
            }
            if let Some(ne) = get(build, &s).cloned() {
                if ne.shape_type() == ShapeEnum::Edge {
                    if new_edges.find_index(&ne) == 0 {
                        new_edges.add(&ne);
                        if !trim_edge(&Edge::from_shape_unchecked(ne), as_des2d, as_des)? {
                            return Ok(false);
                        }
                    }
                } else {
                    // The Intersections are on several edges. The pieces without intersections
                    // with neighbors are removed from AsDes.
                    for nec in explore(&ne, ShapeEnum::Edge) {
                        if new_edges.find_index(&nec) == 0 {
                            new_edges.add(&nec);
                            if !as_des2d.descendant(&nec).is_empty() {
                                if !trim_edge(&Edge::from_shape_unchecked(nec), as_des2d, as_des)? {
                                    return Ok(false);
                                }
                            } else if as_des.has_ascendant(&nec) {
                                as_des.remove(&nec)?;
                            }
                        }
                    }
                }
            } else {
                if s.shape_type() != ShapeEnum::Edge {
                    continue;
                }
                if mf_generated.contains(&ShapeKey(fis.clone()))
                    && dmef.get(&ShapeKey(s.clone())).map_or(0, Vec::len) == 1
                {
                    continue;
                }
                let mut ne = offset_of(map_sf, fis)?.generated(&s);
                ne.set_orientation(s.orientation());
                if let Some(x) = get(mes, &ne).cloned() {
                    ne = x.oriented(s.orientation());
                    if new_edges.find_index(&ne) == 0 {
                        new_edges.add(&ne);
                        if !trim_edge(&Edge::from_shape_unchecked(ne.clone()), as_des2d, as_des)? {
                            return Ok(false);
                        }
                    }
                }
                as_des.add(&nf, &ne);
            }
        }
    }
    Ok(true)
}

/// `GetEnlargedFaces` of `BRepOffset_MakeOffset.cxx`: the extended offset faces, roots of `image`.
fn get_enlarged_faces(
    faces: &[Shape],
    map_sf: &HashMap<ShapeKey, Offset>,
    mes: &ShapeMap,
    image: &mut Image,
) -> Result<Vec<Shape>> {
    let mut lsf = Vec::new();
    for fi in faces {
        let ofi = offset_of(map_sf, fi)?.face().as_shape().clone();
        if let Some(x) = get(mes, &ofi) {
            lsf.push(x.clone());
            image.set_root(x);
        }
    }
    Ok(lsf)
}

/// The vertices of `coe` go into `as_des` (FORWARD, then REVERSED) when it holds none yet.
fn add_vertices_if_none(as_des: &mut AsDes, coe: &Shape) {
    if !as_des.has_descendant(coe) {
        let (cv1, cv2) = top_exp::vertices(&Edge::from_shape_unchecked(coe.clone()), false);
        if !cv1.is_null() {
            as_des.add(coe, &cv1.as_shape().oriented(Orientation::Forward));
        }
        if !cv2.is_null() {
            as_des.add(coe, &cv2.as_shape().oriented(Orientation::Reversed));
        }
    }
}

impl OffsetEngine {
    /// `BRepOffset_MakeOffset::BuildOffsetByInter` (no caps, not in the complete-intersection
    /// mode): the offset faces extended and cut against their neighbours, the faces rebuilt from
    /// the cut edges, and the history of faces and edges filled.
    pub(super) fn build_offset_by_inter(&mut self, is_planar: bool) -> Result<()> {
        // Construction of faces parallel to initial faces
        let mut map_sf: HashMap<ShapeKey, Offset> = HashMap::new();
        self.make_offset_faces(&mut map_sf)?;
        // MES   : Map of OffsetShape -> Extended Shapes.
        // Build : Map of Initial SS  -> OffsetShape build by Inter.
        //                               can be an edge or a compound of edges
        let mut mes: ShapeMap = HashMap::new();
        let mut build: ShapeMap = HashMap::new();
        let mut failed: Vec<Shape> = Vec::new();
        let mut as_des = AsDes::new();

        // Extension of faces and calculation of new edges of intersection.
        let mut inter3 = Inter3dEngine::new(Side::In, self.tol);
        let face_comp = self.face_comp.clone();
        connex_int_by_int(
            &mut inter3,
            &mut as_des,
            &face_comp,
            &map_sf,
            &mut self.analyse,
            &mut mes,
            &mut build,
            &mut failed,
            is_planar,
        )?;
        // ContextIntByInt: no caps.

        let mut lfaces: Vec<Shape> = explore(&face_comp, ShapeEnum::Face);
        lfaces.extend(self.analyse.new_faces().iter().cloned());

        // Extension of neighbor edges of new edges and intersection between neighbors.
        let mut as_des2d = AsDes::new();
        self.intersect_edges(&lfaces, &map_sf, &mut mes, &build, &as_des, &mut as_des2d)?;

        // Great restriction of new edges and update of AsDes.
        let mut new_edges = IndexedMapOfShape::new();
        if !trim_edges(
            &face_comp,
            &self.analyse,
            &map_sf,
            &mes,
            &build,
            &mut as_des,
            &as_des2d,
            &mut new_edges,
        )? {
            return Err(Error::Other("BRepOffset_CannotTrimEdges".into()));
        }

        // Intersection 2D on //
        let mut dmvv = VertexChains::default();
        let mut imoe = Image::new();
        let lfe = get_enlarged_faces(&lfaces, &map_sf, &mes, &mut imoe)?;
        let new_edges_set: HashSet<ShapeKey> = new_edges.iter().cloned().map(ShapeKey).collect();
        for nefs in &lfe {
            let nef = Face::from_shape_unchecked(nefs.clone());
            let curr_face_tol = bt::tolerance_face(&nef);
            inter2d::compute(
                &mut as_des,
                &nef,
                &new_edges_set,
                curr_face_tol,
                &self.edge_int_edges,
                &mut dmvv,
            )?;
        }
        inter2d::fuse_vertices(&dmvv, &mut as_des, &mut self.image_vv)?;

        // Unwinding of extended Faces.
        let mut loops = MakeLoopsEngine;
        loops.build(&lfe, &as_des, &mut imoe)?;

        // MAJ SD. for faces //
        for fi in &lfaces {
            self.init_offset_face.set_root(fi);
            let mut of = offset_of(&map_sf, fi)?.face().as_shape().clone();
            if let Some(x) = get(&mes, &of).cloned() {
                of = x;
                if imoe.has_image(&of) {
                    let lofe = imoe.image(&of);
                    self.init_offset_face.bind_list(fi, &lofe)?;
                    for ofe in &lofe {
                        self.image_offset.set_root(ofe);
                        let mut view = HashSet::new();
                        for coe in explore(&ofe.oriented(Orientation::Forward), ShapeEnum::Edge) {
                            self.as_des.add(ofe, &coe);
                            if view.insert(ShapeKey(coe.clone())) {
                                add_vertices_if_none(&mut self.as_des, &coe);
                            }
                        }
                    }
                } else {
                    // (aMFDone is empty outside the complete-intersection mode)
                    self.init_offset_face.bind(fi, &of)?;
                    self.image_offset.set_root(&of);
                    for oe in as_des.descendant(&of).to_vec() {
                        if imoe.has_image(&oe) {
                            for x in imoe.image(&oe) {
                                let coe = x.oriented(oe.orientation());
                                self.as_des.add(&of, &coe);
                                add_vertices_if_none(&mut self.as_des, &coe);
                            }
                        } else {
                            self.as_des.add(&of, &oe);
                            let lv = as_des.descendant(&oe).to_vec();
                            self.as_des.add_list(&oe, &lv);
                        }
                    }
                }
            } else {
                self.init_offset_face.bind(fi, &of)?;
                self.image_offset.set_root(&of);
                let mut view = HashSet::new();
                for coe in explore(&of.oriented(Orientation::Forward), ShapeEnum::Edge) {
                    self.as_des.add(&of, &coe);
                    if view.insert(ShapeKey(coe.clone())) {
                        add_vertices_if_none(&mut self.as_des, &coe);
                    }
                }
            }
        }
        // history of the edges
        let mut map_edges: HashSet<ShapeKey> = HashSet::new();
        for face_ref in &lfaces {
            for edge_ref in explore(&face_ref.oriented(Orientation::Forward), ShapeEnum::Edge) {
                if !map_edges.insert(ShapeKey(edge_ref.clone())) {
                    continue;
                }
                self.init_offset_edge.set_root(&edge_ref);
                if let Some(new_shape) = get(&build, &edge_ref).cloned() {
                    if new_shape.shape_type() == ShapeEnum::Edge {
                        if imoe.has_image(&new_shape) {
                            self.init_offset_edge
                                .bind_list(&edge_ref, &imoe.image(&new_shape))?;
                        } else {
                            self.init_offset_edge.bind(&edge_ref, &new_shape)?;
                        }
                    } else {
                        let mut list_new_edge = Vec::new();
                        for res_edge in explore(&new_shape, ShapeEnum::Edge) {
                            if imoe.has_image(&res_edge) {
                                list_new_edge.extend(imoe.image(&res_edge));
                            } else {
                                list_new_edge.push(res_edge);
                            }
                        }
                        self.init_offset_edge.bind_list(&edge_ref, &list_new_edge)?;
                    }
                } else {
                    // Free boundary.
                    let mut new_edge = offset_of(&map_sf, face_ref)?.generated(&edge_ref);
                    if let Some(x) = get(&mes, &new_edge).cloned() {
                        new_edge = x;
                    }
                    if imoe.has_image(&new_edge) {
                        self.init_offset_edge
                            .bind_list(&edge_ref, &imoe.image(&new_edge))?;
                    } else {
                        self.init_offset_edge.bind(&edge_ref, &new_edge)?;
                    }
                }
            }
        }
        // MAJ SD. for caps: no caps.
        let _ = failed;
        Ok(())
    }

    /// `BRepOffset_MakeOffset::IntersectEdges`: the extended offset edges are cut against the
    /// section edges in each extended face (`BRepOffset_Inter2d::ConnexIntByInt`, then
    /// `ConnexIntByIntInVert` for the faces with edges made at vertices), and the vertices found
    /// at one point are fused.
    fn intersect_edges(
        &mut self,
        faces: &[Shape],
        map_sf: &HashMap<ShapeKey, Offset>,
        mes: &mut ShapeMap,
        build: &ShapeMap,
        as_des: &AsDes,
        as_des2d: &mut AsDes,
    ) -> Result<()> {
        let mut dmvv = VertexChains::default();
        // intersect edges created from edges
        let mut mfv = IndexedMapOfShape::new();
        for fs in faces {
            let f = Face::from_shape_unchecked(fs.clone());
            let tol_f = bt::tolerance_face(&f);
            if !inter2d_join::connex_int_by_int(
                &f,
                offset_of(map_sf, fs)?,
                mes,
                build,
                as_des,
                as_des2d,
                self.offset,
                tol_f,
                &self.analyse,
                &mut mfv,
                &mut self.image_vv,
                &mut self.edge_int_edges,
                &mut dmvv,
            )? {
                return Err(Error::Other("BRepOffset_CannotExtentEdge".into()));
            }
        }
        // intersect edges created from vertices
        for i in 1..=mfv.extent() {
            let fs = mfv.find_key(i).clone();
            let f = Face::from_shape_unchecked(fs.clone());
            let tol_f = bt::tolerance_face(&f);
            inter2d_join::connex_int_by_int_in_vert(
                &f,
                offset_of(map_sf, &fs)?,
                mes,
                build,
                as_des,
                as_des2d,
                tol_f,
                &self.analyse,
                &mut dmvv,
            )?;
        }
        // fuse vertices on edges
        if !inter2d::fuse_vertices(&dmvv, as_des2d, &mut self.image_vv)? {
            return Err(Error::Other("BRepOffset_CannotFuseVertices".into()));
        }
        Ok(())
    }
}
