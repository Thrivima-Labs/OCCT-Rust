//! Port of `BRepOffset_MakeLoops::Build` / `BuildFaces` (OCCT 8.0.2) and of the edge cutting of
//! `BRepAlgo_Loop` (`CutEdge`, `Bubble`, `UpdateClosedEdge`).
//!
//! Departure: `BRepAlgo_Loop::Perform` + `WiresToFaces` (its own wire walk and
//! `BRepAlgo_FaceRestrictor`) are replaced by `BOPAlgo_BuilderFace`, which builds the same faces
//! from the kept pieces (the pieces between a FORWARD and a REVERSED vertex, as `CutEdge` keeps
//! them) and drops the pending edges as `RemovePendingEdges` does.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashSet;

use occt_bop::bopalgo::BuilderFace;
use occt_bop::ShapeKey;
use occt_gp::precision;
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Builder, Edge, Face, Orientation, Shape, ShapeEnum, Vertex};

use crate::analyse::Analyse;
use crate::error::Result;
use crate::shape_maps::{AsDes, Image};

fn param(v: &Shape, e: &Edge) -> f64 {
    let vi = Vertex::from_shape_unchecked(v.oriented(Orientation::Internal));
    bt::parameter(&vi, e).unwrap_or(0.0)
}

/// `Bubble`: removes repeated vertices and orders the rest by their parameter on `e`.
fn bubble(e: &Edge, seq: &mut Vec<Shape>) {
    let mut i = 0;
    while i < seq.len() {
        let mut j = i + 1;
        while j < seq.len() {
            if seq[i] == seq[j] {
                seq.remove(j);
            } else {
                j += 1;
            }
        }
        i += 1;
    }
    let mut invert = true;
    while invert {
        invert = false;
        for i in 0..seq.len().saturating_sub(1) {
            if param(&seq[i + 1], e) < param(&seq[i], e) {
                seq.swap(i, i + 1);
                invert = true;
            }
        }
    }
}

/// `UpdateClosedEdge`.
fn update_closed_edge(e: &Edge, sv: &mut Vec<Shape>) -> Option<Vertex> {
    let (v1, _) = top_exp::vertices(e, false);
    let tol = bt::tolerance_vertex(&v1);
    if sv.is_empty() {
        return None;
    }
    let vb = [sv[0].clone(), sv[sv.len() - 1].clone()];
    let pc = bt::pnt(&v1);
    let mut vres = None;
    let (mut on_start, mut on_end) = (false, false);
    for (i, v) in vb.iter().enumerate() {
        let vv = Vertex::from_shape_unchecked(v.clone());
        if bt::pnt(&vv).is_equal(&pc, tol) {
            vres = Some(vv);
            if i == 0 {
                on_start = true;
            } else {
                on_end = true;
            }
        }
    }
    if on_start && on_end {
        if vb[0].is_same(&vb[1]) {
            sv.remove(0);
            if !sv.is_empty() {
                sv.pop();
            }
        }
    } else if on_start {
        sv.remove(0);
    } else if on_end {
        sv.pop();
    }
    vres
}

/// `BRepAlgo_Loop::CutEdge`: the pieces of `e` between a FORWARD and the next REVERSED vertex of
/// `v_on_e` (and its own ends), each oriented as `e`.
pub(crate) fn cut_edge(e: &Edge, v_on_e: &[Shape], face: &Face) -> Result<Vec<Shape>> {
    let we = Edge::from_shape_unchecked(e.as_shape().oriented(Orientation::Forward));
    let mut sv: Vec<Shape> = v_on_e.to_vec();
    bubble(&we, &mut sv);
    if sv.is_empty() {
        return Ok(vec![e.as_shape().clone()]);
    }
    let (f, l) = bt::range(&we);
    let (mut vf, mut vl) = top_exp::vertices(&we, false);
    if sv.len() == 2 && sv[0] == *vf.as_shape() && sv[1] == *vl.as_shape() {
        return Ok(vec![e.as_shape().clone()]);
    }
    if !vf.is_null() && vf.is_same(vl.as_shape()) {
        if let Some(vcei) = update_closed_edge(&we, &mut sv) {
            vf = Vertex::from_shape_unchecked(vcei.as_shape().oriented(Orientation::Forward));
            vl = Vertex::from_shape_unchecked(vcei.as_shape().oriented(Orientation::Reversed));
        }
        sv.insert(0, vf.as_shape().clone());
        sv.push(vl.as_shape().clone());
    } else {
        if !vf.is_null() && !vf.is_same(&sv[0]) {
            sv.insert(0, vf.as_shape().clone());
        }
        if !vl.is_null() && !vl.is_same(&sv[sv.len() - 1]) {
            sv.push(vl.as_shape().clone());
        }
    }
    let bb = Builder;
    let mut ne = Vec::new();
    let mut k = 0;
    while k < sv.len() {
        while k < sv.len() && sv[k].orientation() != Orientation::Forward {
            k += 1;
        }
        if k >= sv.len() {
            break;
        }
        let v1 = sv[k].clone();
        k += 1;
        if k >= sv.len() {
            break;
        }
        if sv[k].orientation() == Orientation::Reversed {
            let v2 = sv[k].clone();
            k += 1;
            let new_edge = we.as_shape().empty_copied();
            bb.add(&new_edge, &v1.oriented(Orientation::Forward))?;
            bb.add(&new_edge, &v2.oriented(Orientation::Reversed))?;
            let u1 = if v1.is_same(vf.as_shape()) {
                f
            } else {
                param(&v1, &we)
            };
            let u2 = if v2.is_same(vl.as_shape()) {
                l
            } else {
                param(&v2, &we)
            };
            let ne_e = Edge::from_shape_unchecked(new_edge.clone());
            bb.range(&ne_e, u1, u2, false)?;
            ne.push(new_edge.oriented(e.orientation()));
        }
    }
    // the edges too small are removed
    let tol = 0.001;
    ne.retain(|s| {
        let ee = Edge::from_shape_unchecked(s.clone());
        let (fp, lp) = bt::range(&ee);
        if lp - fp <= precision::confusion() {
            return false;
        }
        let (pf, pl) = bt::uv_points_face(&ee, face);
        !(pf.distance(&pl) <= tol && !bt::is_closed(ee.as_shape()))
    });
    Ok(ne)
}

/// The faces bounded by `edges` on `face` (`BRepAlgo_Loop::Perform` + `WiresToFaces`, done by
/// `BOPAlgo_BuilderFace`), oriented as `face`.
fn faces_from_edges(face: &Face, edges: &[Shape]) -> Vec<Shape> {
    let mut bf = BuilderFace::new();
    bf.set_face(face);
    bf.set_shapes(edges.to_vec());
    bf.perform();
    if bf.has_errors() {
        return Vec::new();
    }
    let ori = face.orientation();
    let areas: Vec<Shape> = bf.areas().iter().map(drop_nested_holes).collect();
    drop_enclosing_areas(areas, edges)
        .into_iter()
        .map(|a| a.oriented(ori))
        .collect()
}

/// A point of the first edge of `wire`, in the parameters of `face`.
fn point_of_wire(wire: &Shape, face: &Face) -> Option<occt_gp::Pnt2d> {
    use occt_geom::geom2d::GeomCurve2d;
    let es = super::inter3d::explore(wire, ShapeEnum::Edge)
        .into_iter()
        .next()?;
    let e = Edge::from_shape_unchecked(es);
    let (pc, a, b, _) = bt::curve_on_surface(&e, face);
    pc?.value(0.5 * (a + b)).ok()
}

/// Two loops of one sense, one inside the other, make in `BOPAlgo_BuilderFace` two faces, one
/// over the other. `TopOpeBRepBuild_WireToFace` (class forced, the loops in the order
/// `BRepAlgo_Loop` walks them: from the first edge given) puts the inner loop, when it comes
/// after the outer one, in the outer loop's area and takes out every loop of that area lying
/// OUT of it: the outer loop goes, the area is the inner one's. So the face around another face
/// is left out when its boundary was walked first; walked after, both stay, as in OCCT.
fn drop_enclosing_areas(areas: Vec<Shape>, edges: &[Shape]) -> Vec<Shape> {
    if areas.len() < 2 {
        return areas;
    }
    let first_edge = |w: &Shape| -> usize {
        super::inter3d::explore(w, ShapeEnum::Edge)
            .iter()
            .filter_map(|e| edges.iter().position(|x| x.is_same(e)))
            .min()
            .unwrap_or(usize::MAX)
    };
    let outers: Vec<Option<(Shape, usize)>> = areas
        .iter()
        .map(|a| {
            let f = Face::from_shape_unchecked(a.clone());
            occt_brepbuilder::tools::outer_wire(&f)
                .ok()
                .map(|w| (w.as_shape().clone(), first_edge(w.as_shape())))
        })
        .collect();
    let state_in = |pt: &occt_gp::Pnt2d, a: &Shape| -> Option<occt_topo::State> {
        let f = Face::from_shape_unchecked(a.oriented(Orientation::Forward));
        let cls = occt_inttools::FClass2d::new(&f, precision::confusion()).ok()?;
        cls.perform(pt).ok()
    };
    let mut dropped = vec![false; areas.len()];
    for i in 0..areas.len() {
        let Some((wi, ki)) = &outers[i] else { continue };
        for j in 0..areas.len() {
            if i == j {
                continue;
            }
            let Some((wj, kj)) = &outers[j] else { continue };
            if kj <= ki {
                continue;
            }
            // area j's boundary inside area i, and area i's boundary outside area j
            let fj = Face::from_shape_unchecked(areas[j].clone());
            let fi = Face::from_shape_unchecked(areas[i].clone());
            let (Some(pj), Some(pi)) = (point_of_wire(wj, &fj), point_of_wire(wi, &fi)) else {
                continue;
            };
            if state_in(&pj, &areas[i]) == Some(occt_topo::State::In)
                && state_in(&pi, &areas[j]) == Some(occt_topo::State::Out)
            {
                dropped[i] = true;
                break;
            }
        }
    }
    areas
        .into_iter()
        .zip(dropped)
        .filter(|(_, d)| !d)
        .map(|(a, _)| a)
        .collect()
}

/// A hole that lies inside another hole of the same face is left out of it: in OCCT's
/// `TopOpeBRepBuild_WireToFace` such a loop classifies OUT of the area bounded by the outer loop
/// and the enclosing hole and goes to an area of its own (a face with no outer boundary, which no
/// closed shell takes). `BOPAlgo_BuilderFace` gives each hole to the smallest growth around it, so
/// the nested hole is taken out here.
fn drop_nested_holes(area: &Shape) -> Shape {
    let f = Face::from_shape_unchecked(area.clone());
    let wires = super::inter3d::explore(area, ShapeEnum::Wire);
    if wires.len() < 3 {
        return area.clone();
    }
    let Ok(outer) = occt_brepbuilder::tools::outer_wire(&f) else {
        return area.clone();
    };
    let holes: Vec<Shape> = wires
        .iter()
        .filter(|w| !w.is_same(outer.as_shape()))
        .cloned()
        .collect();
    let bb = Builder;
    let rebuild = |keep: &[Shape]| -> Face {
        let nf = Face::from_shape_unchecked(area.empty_copied());
        let _ = bb.add(nf.as_shape(), outer.as_shape());
        for h in keep {
            let _ = bb.add(nf.as_shape(), h);
        }
        nf
    };
    let mut keep = holes.clone();
    for h in &holes {
        // a point of the hole, in the face's parameters
        let Some(es) = super::inter3d::explore(h, ShapeEnum::Edge)
            .into_iter()
            .next()
        else {
            continue;
        };
        let e = Edge::from_shape_unchecked(es);
        let (pc, a, b, _) = bt::curve_on_surface(&e, &f);
        let Some(pc) = pc else { continue };
        use occt_geom::geom2d::GeomCurve2d;
        let Ok(puv) = pc.value(0.5 * (a + b)) else {
            continue;
        };
        let others: Vec<Shape> = keep.iter().filter(|x| !x.is_same(h)).cloned().collect();
        let without = rebuild(&others);
        let Ok(cls) = occt_inttools::FClass2d::new(&without, precision::confusion()) else {
            continue;
        };
        if matches!(cls.perform(&puv), Ok(occt_topo::State::Out)) {
            keep.retain(|x| !x.is_same(h));
        }
    }
    if keep.len() == holes.len() {
        return area.clone();
    }
    rebuild(&keep).as_shape().clone()
}

fn edges_in(faces: &[Shape]) -> HashSet<ShapeKey> {
    let mut out = HashSet::new();
    for f in faces {
        let mut exp = occt_topo::Explorer::find(f, ShapeEnum::Edge);
        while exp.more() {
            out.insert(ShapeKey(exp.current().clone()));
            exp.next();
        }
    }
    out
}

/// Port of `BRepOffset_MakeLoops`.
#[derive(Default)]
pub struct MakeLoopsEngine;

impl MakeLoopsEngine {
    /// `BRepOffset_MakeLoops::Build`: each touched offset face is rebuilt from its edges, the new
    /// ones cut at their intersection vertices.
    pub fn build(&mut self, lf: &[Shape], as_des: &AsDes, image: &mut Image) -> Result<()> {
        for fs in lf {
            let f = Face::from_shape_unchecked(fs.clone());
            let le: Vec<Shape> = as_des.descendant(fs).to_vec();
            let mut all = Vec::new();
            let mut added: Vec<(Shape, Vec<Shape>)> = Vec::new();
            for es in &le {
                let e = Edge::from_shape_unchecked(es.clone());
                if image.has_image(es) {
                    for ce in image.image(es) {
                        all.push(ce.oriented(es.orientation()));
                    }
                } else if let Some((_, cut)) = added.iter().find(|(x, _)| x.is_same(es)) {
                    // a seam: the pieces cut for its other occurrence, in this orientation
                    all.extend(cut.iter().map(|c| c.oriented(es.orientation())));
                } else {
                    let cut = cut_edge(&e, as_des.descendant(es), &f)?;
                    all.extend(cut.iter().cloned());
                    added.push((es.clone(), cut));
                }
            }
            let nf = faces_from_edges(&f, &all);
            image.bind_list(fs, &nf)?;
            let used = edges_in(&nf);
            for (e, cut) in added {
                // PurgeNewEdges: only the pieces used in the new faces are kept
                let kept: Vec<Shape> = cut
                    .into_iter()
                    .filter(|c| used.contains(&ShapeKey(c.clone())))
                    .collect();
                if image.has_image(&e) {
                    image.add_list(&e, &kept)?;
                } else {
                    image.bind_list(&e, &kept)?;
                }
            }
        }
        Ok(())
    }

    /// `BRepOffset_MakeLoops::BuildFaces`: the untouched offset faces some of whose edges were cut
    /// are rebuilt on the pieces.
    pub fn build_faces(&mut self, lf: &[Shape], as_des: &AsDes, image: &mut Image) -> Result<()> {
        let bb = Builder;
        for fs in lf {
            if image.has_image(fs) {
                continue;
            }
            let f = Face::from_shape_unchecked(fs.clone());
            let le: Vec<Shape> = as_des.descendant(fs).to_vec();
            let mut to_rebuild = false;
            let mut all = Vec::new();
            let mut monv: Vec<(Shape, Shape)> = Vec::new();
            for es in &le {
                if !image.has_image(es) {
                    continue;
                }
                let lce = image.image(es);
                if lce.len() == 1 && lce[0].is_same(es) {
                    all.push(lce[0].oriented(es.orientation()));
                    continue;
                }
                to_rebuild = true;
                let e = Edge::from_shape_unchecked(es.clone());
                let (ov1, ov2) = top_exp::vertices(&e, false);
                for c in lce {
                    let ce = Edge::from_shape_unchecked(c.oriented(es.orientation()));
                    let (nv1, nv2) = top_exp::vertices(&ce, false);
                    if !ov1.is_same(nv1.as_shape()) {
                        monv.push((ov1.as_shape().clone(), nv1.as_shape().clone()));
                    }
                    if !ov2.is_same(nv2.as_shape()) {
                        monv.push((ov2.as_shape().clone(), nv2.as_shape().clone()));
                    }
                    all.push(ce.as_shape().clone());
                }
            }
            if !to_rebuild {
                continue;
            }
            let find = |v: &Shape| {
                monv.iter()
                    .rev()
                    .find(|(o, _)| o.is_same(v))
                    .map(|(_, n)| n.clone())
            };
            let mut added: Vec<(Shape, Vec<Shape>)> = Vec::new();
            for es in &le {
                if image.has_image(es) {
                    continue;
                }
                let e = Edge::from_shape_unchecked(es.clone());
                let (f0, l0) = bt::range(&e);
                let (ov1, ov2) = top_exp::vertices(&e, false);
                let mut lv = Vec::new();
                if let Some(vv) = find(ov1.as_shape()) {
                    let vvv = Vertex::from_shape_unchecked(vv.clone());
                    lv.push(vv.oriented(Orientation::Forward));
                    let vi = Vertex::from_shape_unchecked(vv.oriented(Orientation::Internal));
                    bb.update_vertex_on_edge(&vi, f0, &e, bt::tolerance_vertex(&vvv))?;
                }
                if let Some(vv) = find(ov2.as_shape()) {
                    let vvv = Vertex::from_shape_unchecked(vv.clone());
                    lv.push(vv.oriented(Orientation::Reversed));
                    let vi = Vertex::from_shape_unchecked(vv.oriented(Orientation::Internal));
                    bb.update_vertex_on_edge(&vi, l0, &e, bt::tolerance_vertex(&vvv))?;
                }
                if lv.is_empty() {
                    all.push(es.clone());
                } else if let Some((_, cut)) = added.iter().find(|(x, _)| x.is_same(es)) {
                    all.extend(cut.iter().map(|c| c.oriented(es.orientation())));
                } else {
                    let cut = cut_edge(&e, &lv, &f)?;
                    all.extend(cut.iter().cloned());
                    added.push((es.clone(), cut));
                }
            }
            let nf = faces_from_edges(&f, &all);
            image.bind_list(fs, &nf)?;
            let used = edges_in(&nf);
            for (e, cut) in added {
                let kept: Vec<Shape> = cut
                    .into_iter()
                    .filter(|c| used.contains(&ShapeKey(c.clone())))
                    .collect();
                if image.has_image(&e) {
                    image.add_list(&e, &kept)?;
                } else {
                    image.bind_list(&e, &kept)?;
                }
            }
        }
        Ok(())
    }

    /// `BRepOffset_MakeLoops::BuildOnContext`: each cap (`MakeThickSolid`'s closing face) is
    /// rebuilt on its own edges that bound faces of the shape, kept as they are, and on the trace
    /// of the offset faces (`ContextIntByArc`), cut where the offset faces were cut. Going inwards
    /// the loops are walked on the reversed cap. The edges joining two caps only are cut at their
    /// vertices.
    pub fn build_on_context(
        &mut self,
        lcontext: &[Shape],
        analyse: &Analyse,
        as_des: &AsDes,
        image: &mut Image,
        in_side: bool,
    ) -> Result<()> {
        let mut map_extent: HashSet<ShapeKey> = HashSet::new();
        for fs in lcontext {
            let loop_face =
                Face::from_shape_unchecked(if in_side { fs.reversed() } else { fs.clone() });
            let mut mbound: HashSet<ShapeKey> = HashSet::new();
            let mut all: Vec<Shape> = Vec::new();
            // the edges of the cap, not modified by definition
            for ce in super::inter3d::explore(&fs.oriented(Orientation::Forward), ShapeEnum::Edge) {
                mbound.insert(ShapeKey(ce.clone()));
                if analyse.has_ancestor(&ce) {
                    all.push(if in_side { ce } else { ce.reversed() });
                }
            }
            // the trace of the offsets, and the edges joining caps
            let le: Vec<Shape> = as_des.descendant(fs).to_vec();
            let mut added: Vec<(Shape, Vec<Shape>)> = Vec::new();
            for es in &le {
                if image.has_image(es) {
                    // E was already cut in another face: its pieces, oriented as E
                    for piece in image.image(es) {
                        let mut ce = piece.oriented(es.orientation());
                        if map_extent.contains(&ShapeKey(es.clone())) {
                            all.push(ce);
                            continue;
                        }
                        if !mbound.contains(&ShapeKey(es.clone())) {
                            ce = ce.reversed();
                        }
                        all.push(if in_side { ce } else { ce.reversed() });
                    }
                } else {
                    let between = is_between_corks(es, as_des, lcontext);
                    if between && as_des.has_descendant(es) {
                        // a connection between two caps
                        map_extent.insert(ShapeKey(es.clone()));
                        let lv: Vec<Shape> = as_des
                            .descendant(es)
                            .iter()
                            .map(|v| if in_side { v.reversed() } else { v.clone() })
                            .collect();
                        let cut =
                            cut_edge(&Edge::from_shape_unchecked(es.clone()), &lv, &loop_face)?;
                        all.extend(cut.iter().cloned());
                        added.push((es.clone(), cut));
                    } else if between {
                        all.push(if in_side { es.clone() } else { es.reversed() });
                    } else {
                        all.push(if in_side { es.reversed() } else { es.clone() });
                    }
                }
            }
            let nf = faces_from_edges(&loop_face, &all);
            image.bind_list(fs, &nf)?;
            let used = edges_in(&nf);
            for (e, cut) in added {
                let kept: Vec<Shape> = cut
                    .into_iter()
                    .filter(|c| used.contains(&ShapeKey(c.clone())))
                    .collect();
                if image.has_image(&e) {
                    image.add_list(&e, &kept)?;
                } else {
                    image.bind_list(&e, &kept)?;
                }
            }
        }
        Ok(())
    }
}

/// `IsBetweenCorks` of `BRepOffset_MakeLoops.cxx`: every face `e` was stored on is a cap.
fn is_between_corks(e: &Shape, as_des: &AsDes, lcontext: &[Shape]) -> bool {
    if !as_des.has_ascendant(e) {
        return true;
    }
    as_des
        .ascendant(e)
        .iter()
        .all(|s| lcontext.iter().any(|c| c.is_same(s)))
}
