//! Port of the parts of `BRepOffset_Inter3d` (OCCT 8.0.2) the arc-join engine uses: `CompletInt`
//! (every pair of offset faces whose boxes meet, for the "complete" intersection mode),
//! `FaceInter`, `ConnexIntByArc` (neighbours across concave edges, tubes against their
//! neighbours), and the `Store` / `SetDone` / `IsDone` bookkeeping.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bop::ShapeKey;
use occt_gp::precision;
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Builder, Edge, Face, Orientation, Shape, ShapeEnum, Vertex};

use super::tool::{self, Side};
use crate::analyse::Analyse;
use crate::enums::TypeOfConcavity;
use crate::error::Result;
use crate::shape_maps::{AsDes, Image};

/// Port of `BRepOffset_Inter3d`.
pub struct Inter3dEngine {
    pub side: Side,
    pub tol: f64,
    touched: Vec<Shape>,
    touched_set: HashSet<ShapeKey>,
    new_edges: Vec<Shape>,
    new_edges_set: HashSet<ShapeKey>,
    done: HashMap<ShapeKey, Vec<Shape>>,
}

impl Inter3dEngine {
    pub fn new(side: Side, tol: f64) -> Self {
        Self {
            side,
            tol,
            touched: Vec::new(),
            touched_set: HashSet::new(),
            new_edges: Vec::new(),
            new_edges_set: HashSet::new(),
            done: HashMap::new(),
        }
    }

    /// `TouchedFaces`.
    pub fn touched_faces(&self) -> &[Shape] {
        &self.touched
    }

    /// `NewEdges`.
    pub fn new_edges(&self) -> &HashSet<ShapeKey> {
        &self.new_edges_set
    }

    /// `NewEdges` in insertion order.
    pub fn new_edges_list(&self) -> &[Shape] {
        &self.new_edges
    }

    /// `SetDone`.
    fn set_done(&mut self, f1: &Shape, f2: &Shape) {
        self.done
            .entry(ShapeKey(f1.clone()))
            .or_default()
            .push(f2.clone());
        self.done
            .entry(ShapeKey(f2.clone()))
            .or_default()
            .push(f1.clone());
    }

    /// `IsDone`.
    pub fn is_done(&self, f1: &Shape, f2: &Shape) -> bool {
        self.done
            .get(&ShapeKey(f1.clone()))
            .is_some_and(|l| l.iter().any(|s| s.is_same(f2)))
    }

    /// `Store`.
    fn store(&mut self, as_des: &mut AsDes, f1: &Shape, f2: &Shape, l1: &[Shape], l2: &[Shape]) {
        if !l1.is_empty() {
            for f in [f1, f2] {
                if self.touched_set.insert(ShapeKey(f.clone())) {
                    self.touched.push(f.clone());
                }
            }
            as_des.add_list(f1, l1);
            as_des.add_list(f2, l2);
            for e in l1 {
                if self.new_edges_set.insert(ShapeKey(e.clone())) {
                    self.new_edges.push(e.clone());
                }
            }
        }
        self.set_done(f1, f2);
    }

    /// `SetDone`, for the intersection join (`engine::inter_join`).
    pub(super) fn mark_done(&mut self, f1: &Shape, f2: &Shape) {
        self.set_done(f1, f2);
    }

    /// `Store`, for the intersection join (`engine::inter_join`).
    pub(super) fn store_sections(
        &mut self,
        as_des: &mut AsDes,
        f1: &Shape,
        f2: &Shape,
        l1: &[Shape],
        l2: &[Shape],
    ) {
        self.store(as_des, f1, f2, l1, l2);
    }

    /// `CompletInt`: intersects every pair of offset faces whose bounding boxes meet.
    pub fn complet_int(
        &mut self,
        as_des: &mut AsDes,
        faces: &[Shape],
        init_offset_face: &Image,
    ) -> Result<()> {
        let boxes: Vec<BndBox> = faces
            .iter()
            .map(|f| {
                let mut b = BndBox::new();
                let _ = brep_bnd_lib::add(f, &mut b, true);
                b
            })
            .collect();
        for i in 0..faces.len() {
            for j in (i + 1)..faces.len() {
                if boxes[i].is_out(&boxes[j]) {
                    continue;
                }
                let f1 = Face::from_shape_unchecked(faces[i].clone());
                let f2 = Face::from_shape_unchecked(faces[j].clone());
                self.face_inter(as_des, &f1, &f2, init_offset_face)?;
            }
        }
        Ok(())
    }

    /// `FaceInter`.
    pub fn face_inter(
        &mut self,
        as_des: &mut AsDes,
        f1: &Face,
        f2: &Face,
        init_offset_face: &Image,
    ) -> Result<()> {
        if f1.is_same(f2.as_shape()) || self.is_done(f1.as_shape(), f2.as_shape()) {
            return Ok(());
        }
        let init_f1 = init_offset_face.image_from(f1.as_shape())?.clone();
        let init_f2 = init_offset_face.image_from(f2.as_shape())?.clone();
        if init_f1.is_same(&init_f2) {
            return Ok(());
        }
        let inter_pipes =
            init_f1.shape_type() == ShapeEnum::Edge && init_f2.shape_type() == ShapeEnum::Edge;
        let inter_faces =
            init_f1.shape_type() == ShapeEnum::Face && init_f2.shape_type() == ShapeEnum::Face;
        let mut le = Vec::new();
        let mut lv = Vec::new();
        let (mut l1, mut l2) = (Vec::new(), Vec::new());
        let common = tool::find_common_shapes(f1, f2, &mut le, &mut lv) || {
            le = as_des.has_common_descendant(f1.as_shape(), f2.as_shape());
            !le.is_empty()
        };
        if common {
            // the faces are bound by a common edge or vertex
            if le.is_empty() && !lv.is_empty() {
                if inter_pipes {
                    // both faces are pipes: no sphere where their edges meet
                    let e1 = Edge::from_shape_unchecked(init_f1.clone());
                    let e2 = Edge::from_shape_unchecked(init_f2.clone());
                    let (a1, a2) = top_exp::vertices(&e1, false);
                    let (b1, b2) = top_exp::vertices(&e2, false);
                    let mut v = None;
                    for va in [&a1, &a2] {
                        for vb in [&b1, &b2] {
                            if va.is_same(vb.as_shape()) {
                                v = Some(va.as_shape().clone());
                            }
                        }
                    }
                    if v.as_ref().is_some_and(|v| !init_offset_face.has_image(v)) {
                        (l1, l2) = tool::pipe_inter(f1, f2, self.side)?;
                    }
                } else if inter_faces {
                    let fi1 = Face::from_shape_unchecked(init_f1.clone());
                    let fi2 = Face::from_shape_unchecked(init_f2.clone());
                    let mut le2 = Vec::new();
                    let mut lv2 = Vec::new();
                    if tool::find_common_shapes(&fi1, &fi2, &mut le2, &mut lv2) {
                        if !le2.is_empty() {
                            (l1, l2) = tool::inter3d(f1, f2, self.side, None)?;
                        }
                    } else {
                        (l1, l2) = tool::inter3d(f1, f2, self.side, None)?;
                    }
                }
            }
        } else if inter_pipes {
            (l1, l2) = tool::pipe_inter(f1, f2, self.side)?;
        } else {
            (l1, l2) = tool::inter3d(f1, f2, self.side, None)?;
        }
        self.store(as_des, f1.as_shape(), f2.as_shape(), &l1, &l2);
        Ok(())
    }

    /// `ConnexIntByArc`: offsets of faces meeting at a concave edge are cut against each other,
    /// and each tube against the offsets of the edges or faces met at its ends.
    pub fn connex_int_by_arc(
        &mut self,
        as_des: &mut AsDes,
        shape_init: &Shape,
        analyse: &Analyse,
        init_offset_face: &Image,
    ) -> Result<()> {
        let ot = if self.side == Side::Out {
            TypeOfConcavity::Convex
        } else {
            TypeOfConcavity::Concave
        };
        let first_image = |s: &Shape| -> Option<Face> {
            init_offset_face
                .image(s)
                .first()
                .map(|f| Face::from_shape_unchecked(f.clone()))
        };
        let edges = explore(shape_init, ShapeEnum::Edge);
        // 1 - intersection of faces adjacent along an edge of type OT
        for es in &edges {
            let e = Edge::from_shape_unchecked(es.clone());
            let l = analyse.edge_type(&e);
            if l.first().is_some_and(|i| i.kind() == ot) {
                let anc = analyse.ancestors_of(es);
                if anc.len() == 2 {
                    let init_f1 = Face::from_shape_unchecked(anc[0].clone());
                    let init_f2 = Face::from_shape_unchecked(anc[anc.len() - 1].clone());
                    let (Some(f1), Some(f2)) = (
                        first_image(init_f1.as_shape()),
                        first_image(init_f2.as_shape()),
                    ) else {
                        continue;
                    };
                    if !init_offset_face.has_image(init_f1.as_shape())
                        || !init_offset_face.has_image(init_f2.as_shape())
                    {
                        continue;
                    }
                    if !self.is_done(f1.as_shape(), f2.as_shape()) {
                        let (l1, l2) = tool::inter3d(&f1, &f2, self.side, Some(&e))?;
                        self.store(as_des, f1.as_shape(), f2.as_shape(), &l1, &l2);
                    }
                }
            }
        }
        // 2 - intersection of tubes with their neighbours
        for es in &edges {
            if !init_offset_face.has_image(es) {
                continue;
            }
            let e1 = Edge::from_shape_unchecked(es.clone());
            let Some(f1) = first_image(es) else { continue };
            let (v0, v1) = top_exp::vertices(&e1, false);
            let anc_e1 = analyse.ancestors_of(es).to_vec();
            for v in [v0, v1] {
                if v.is_null() || init_offset_face.has_image(v.as_shape()) {
                    continue;
                }
                let anc = analyse.ancestors_of(v.as_shape()).to_vec();
                let tang_on_v = analyse.tangent_edges(&e1, &v);
                let mtev: HashSet<ShapeKey> =
                    tang_on_v.iter().map(|s| ShapeKey(s.clone())).collect();
                for e2s in &anc {
                    let e2 = Edge::from_shape_unchecked(e2s.clone());
                    let mut to_skip = false;
                    if !e1.is_same(e2s) {
                        let al = analyse.edge_type(&e2);
                        to_skip = mtev.contains(&ShapeKey(e2s.clone()))
                            && (al.is_empty() || al.first().is_some_and(|i| i.kind() != ot));
                    }
                    if e1.is_same(e2s) || to_skip {
                        continue;
                    }
                    if init_offset_face.has_image(e2s) {
                        // intersection tube/tube
                        let Some(f2) = first_image(e2s) else { continue };
                        if !self.is_done(f1.as_shape(), f2.as_shape()) {
                            let (l1, l2) = tool::pipe_inter(&f1, &f2, self.side)?;
                            self.store(as_des, f1.as_shape(), f2.as_shape(), &l1, &l2);
                        }
                    } else {
                        // intersection tube/face
                        let l = analyse.edge_type(&e2);
                        if l.first()
                            .is_some_and(|i| i.kind() == TypeOfConcavity::Tangential)
                        {
                            continue;
                        }
                        let anc_e2 = analyse.ancestors_of(e2s).to_vec();
                        if anc_e2.len() == 2 {
                            for init_f2 in [&anc_e2[0], &anc_e2[1]] {
                                let tangent_faces =
                                    anc_e1.first().is_some_and(|a| init_f2.is_same(a))
                                        || anc_e1.last().is_some_and(|a| init_f2.is_same(a));
                                if !tangent_faces {
                                    let Some(f2) = first_image(init_f2) else {
                                        continue;
                                    };
                                    if !self.is_done(f1.as_shape(), f2.as_shape()) {
                                        let (l1, l2) = tool::inter3d(&f1, &f2, self.side, None)?;
                                        self.store(as_des, f1.as_shape(), f2.as_shape(), &l1, &l2);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
    /// `ContextIntByArc`: the offsets of the edges of each cap (`MakeThickSolid`'s closing faces),
    /// extended to the cap by `ToContext`, become the cap's trace of the offset faces: each is
    /// stored on the cap and on the offset face it bounds, as is the offset of each vertex of the
    /// cap that a tube ends at. The offset faces met by the cap at a vertex only are cut against it
    /// (`TryProject`, else `Inter3D`). An edge of a cap that bounds no face of the shape stays on the
    /// cap (going inwards) or is extended (going outwards).
    #[allow(clippy::too_many_arguments)]
    pub fn context_int_by_arc(
        &mut self,
        as_des: &mut AsDes,
        context_faces: &[Shape],
        in_side: bool,
        analyse: &Analyse,
        init_offset_face: &Image,
        init_offset_edge: &mut Image,
    ) -> Result<()> {
        let first_image =
            |img: &Image, s: &Shape| -> Shape { img.image(s).first().cloned().unwrap_or_default() };
        // a pcurve on both faces: else the trace is not stored
        let on_both = |oe: &Shape, f1: &Face, f2: &Shape| -> bool {
            let e = Edge::from_shape_unchecked(oe.clone());
            bt::curve_on_surface(&e, f1).0.is_some()
                && bt::curve_on_surface(&e, &Face::from_shape_unchecked(f2.clone()))
                    .0
                    .is_some()
        };
        for cf in context_faces {
            if self.touched_set.insert(ShapeKey(cf.clone())) {
                self.touched.push(cf.clone());
            }
        }
        let mut mv: HashSet<ShapeKey> = HashSet::new();
        for cfs in context_faces {
            let cf = Face::from_shape_unchecked(cfs.clone());
            for es in explore(&cfs.oriented(Orientation::Forward), ShapeEnum::Edge) {
                let e = Edge::from_shape_unchecked(es.clone());
                if !analyse.has_ancestor(&es) {
                    if in_side {
                        as_des.add(cfs, &es);
                    } else if !init_offset_edge.has_image(&es) {
                        let (f, l) = bt::range(&e);
                        let tol = bt::tolerance_edge(&e);
                        let ne = extent_edge_far(&e)?;
                        let (v1, v2) = top_exp::vertices(&e, false);
                        let nef = ne.oriented(Orientation::Forward);
                        as_des.add(&nef, &v1.as_shape().oriented(Orientation::Reversed));
                        as_des.add(&nef, &v2.as_shape().oriented(Orientation::Forward));
                        let nee = Edge::from_shape_unchecked(nef.clone());
                        let bb = Builder;
                        for (v, u) in [(&v1, f), (&v2, l)] {
                            let vi = Vertex::from_shape_unchecked(
                                v.as_shape().oriented(Orientation::Internal),
                            );
                            bb.update_vertex_on_edge(&vi, u, &nee, tol)?;
                        }
                        let ne = nef.oriented(es.orientation());
                        as_des.add(cfs, &ne);
                        init_offset_edge.bind(&es, &ne)?;
                    } else {
                        let ne = first_image(init_offset_edge, &es);
                        as_des.add(cfs, &ne.oriented(es.orientation()));
                    }
                    continue;
                }
                // OF1: the offset face generated by the ancestor of E
                let si = analyse.ancestors_of(&es)[0].clone();
                let of1 = first_image(init_offset_face, &si);
                let oe = first_image(init_offset_edge, &es);
                if !on_both(&oe, &cf, &of1) {
                    continue;
                }
                // the trace of OE on the cap
                let of1f = Face::from_shape_unchecked(of1.clone());
                let (o1, _) =
                    tool::orient_section(&Edge::from_shape_unchecked(oe.clone()), &cf, &of1f)?;
                let l1 = [oe.oriented(o1.reverse())];
                self.store(as_des, cfs, &of1, &l1, &[]);
                // the offsets on the ancestors of the vertices
                let (va, vb) = top_exp::vertices(&e, false);
                for v in [va, vb] {
                    if v.is_null() || !mv.insert(ShapeKey(v.as_shape().clone())) {
                        continue;
                    }
                    for ev in analyse.ancestors_of(v.as_shape()).to_vec() {
                        if !init_offset_face.has_image(&ev) {
                            continue;
                        }
                        // OF1: the offset face generated by an ancestor edge of V
                        let of1 = first_image(init_offset_face, &ev);
                        let oe = first_image(init_offset_edge, v.as_shape());
                        if !on_both(&oe, &cf, &of1) {
                            continue;
                        }
                        let of1f = Face::from_shape_unchecked(of1.clone());
                        let (o1, _) = tool::orient_section(
                            &Edge::from_shape_unchecked(oe.clone()),
                            &cf,
                            &of1f,
                        )?;
                        let l1 = [oe.oriented(o1.reverse())];
                        self.store(as_des, cfs, &of1, &l1, &[]);
                    }
                }
            }
            for vs in explore(&cfs.oriented(Orientation::Forward), ShapeEnum::Vertex) {
                if !analyse.has_ancestor(&vs) {
                    continue;
                }
                for ev in analyse.ancestors_of(&vs).to_vec() {
                    for fev in analyse.ancestors_of(&ev).to_vec() {
                        // OF1: the offset face generated by a face ancestor of V
                        let of1 = first_image(init_offset_face, &fev);
                        if self.is_done(&of1, cfs) {
                            continue;
                        }
                        let of1f = Face::from_shape_unchecked(of1.clone());
                        // does one of the edges of OF1 have no trace on CF?
                        let loe = explore(&of1.oriented(Orientation::Forward), ShapeEnum::Edge);
                        let (ok, mut l1, mut l2) =
                            super::context::try_project(&cf, &of1f, &loe, self.side, self.tol)?;
                        if !ok || l1.is_empty() {
                            // no trace: try the intersection
                            (l1, l2) = tool::inter3d(&cf, &of1f, self.side, None)?;
                        }
                        self.store(as_des, cfs, &of1, &l1, &l2);
                    }
                }
            }
        }
        Ok(())
    }
}

/// `ExtentEdge` of `BRepOffset_Inter3d.cxx`: the edge copied on a range a hundred times its length
/// further on each side, with new vertices at the ends (enough for analytic edges).
fn extent_edge_far(e: &Edge) -> Result<Shape> {
    let ne = e.as_shape().empty_copied().oriented(Orientation::Forward);
    let nee = Edge::from_shape_unchecked(ne.clone());
    let (mut f, mut l) = bt::range(e);
    let length = l - f;
    f -= 100.0 * length;
    l += 100.0 * length;
    let bb = Builder;
    bb.range(&nee, f, l, false)?;
    let ce = occt_brepadaptor::brep::BRepAdaptorCurve::new(e)?;
    let v1 = bb.make_vertex(&ce.d0(f)?, precision::confusion());
    let v2 = bb.make_vertex(&ce.d0(l)?, precision::confusion());
    bb.add(&ne, &v1.as_shape().oriented(Orientation::Forward))?;
    bb.add(&ne, &v2.as_shape().oriented(Orientation::Reversed))?;
    Ok(ne.oriented(e.orientation()))
}

pub(crate) fn explore(s: &Shape, ty: ShapeEnum) -> Vec<Shape> {
    let mut out = Vec::new();
    let mut exp = occt_topo::Explorer::find(s, ty);
    while exp.more() {
        out.push(exp.current().clone());
        exp.next();
    }
    out
}
