//! Port of the parts of `BRepOffset_Inter3d` (OCCT 8.0.2) the arc-join engine uses: `CompletInt`
//! (every pair of offset faces whose boxes meet, for the "complete" intersection mode),
//! `FaceInter`, `ConnexIntByArc` (neighbours across concave edges, tubes against their
//! neighbours), and the `Store` / `SetDone` / `IsDone` bookkeeping.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bop::ShapeKey;
use occt_topo::{top_exp, Edge, Face, Shape, ShapeEnum};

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
