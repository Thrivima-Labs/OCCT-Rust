// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_Wireframe.{hxx,lxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_Wireframe.{hxx,lxx,cxx}`: fix wire gaps and small edges across a shape.

use std::collections::{HashMap, HashSet};

use occt_gp::precision;
use occt_shapeanalysis::shape_analysis::ShapeAnalysisWire;
use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status, WireData};
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Edge, Face, Location, Orientation, Shape, ShapeEnum, Wire};

use crate::root::ShapeFixRoot;
use crate::wire::ShapeFixWire;

fn shape_key(s: &Shape) -> (usize, usize) {
    (s.tshape_addr(), s.location().hash_code() as usize)
}

/// `ShapeFix_Wireframe`.
#[derive(Clone)]
pub struct ShapeFixWireframe {
    pub root: ShapeFixRoot,
    shape: Shape,
    mode_drop: bool,
    limit_angle: f64,
    status_wire_gaps: i32,
    status_small_edges: i32,
}

impl Default for ShapeFixWireframe {
    fn default() -> Self {
        let ok = encode_status(Status::Ok);
        Self {
            root: ShapeFixRoot::new(),
            shape: Shape::default(),
            mode_drop: false,
            limit_angle: -1.0,
            status_wire_gaps: ok,
            status_small_edges: ok,
        }
    }
}

impl ShapeFixWireframe {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_shape(shape: &Shape) -> Self {
        Self {
            shape: shape.clone(),
            ..Self::default()
        }
    }

    pub fn clear_statuses(&mut self) {
        let ok = encode_status(Status::Ok);
        self.status_wire_gaps = ok;
        self.status_small_edges = ok;
    }

    pub fn load(&mut self, shape: &Shape) {
        self.clear_statuses();
        self.shape = shape.clone();
    }

    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    pub fn mode_drop_small_edges(&self) -> bool {
        self.mode_drop
    }

    pub fn set_mode_drop_small_edges(&mut self, v: bool) {
        self.mode_drop = v;
    }

    pub fn set_limit_angle(&mut self, angle: f64) {
        self.limit_angle = angle;
    }

    pub fn limit_angle(&self) -> f64 {
        self.limit_angle
    }

    pub fn status_wire_gaps(&self, s: Status) -> bool {
        decode_status(self.status_wire_gaps, s)
    }

    pub fn status_small_edges(&self, s: Status) -> bool {
        decode_status(self.status_small_edges, s)
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.root.set_precision(preci);
    }

    pub fn set_context(&mut self, ctx: Option<ShapeBuildReShape>) {
        self.root.set_context(ctx);
    }

    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.root.context()
    }

    /// `ShapeFix_Wireframe::FixWireGaps`.
    pub fn fix_wire_gaps(&mut self) -> bool {
        self.status_wire_gaps = encode_status(Status::Ok);
        if self.shape.is_null() {
            return false;
        }
        if self.root.context().is_none() {
            self.root.set_context(Some(ShapeBuildReShape::new()));
        } else {
            let cur = self.shape.clone();
            self.shape = self
                .root
                .context_mut()
                .unwrap()
                .apply(&cur, ShapeEnum::Shape);
        }

        let prec = if self.root.precision() > 0.0 {
            self.root.precision()
        } else {
            precision::confusion()
        };

        if self.shape.shape_type() == ShapeEnum::Compound {
            let mut loc_modified = false;
            let b = Builder;
            let c = b.make_compound();
            let sav_shape = self.shape.clone();
            let mut cont: HashMap<(usize, usize), Shape> = HashMap::new();
            let mut it = TIter::new(&sav_shape, false, true);
            while it.more() {
                let mut shape1 = it.value().clone();
                let loc = shape1.location().clone();
                let ori = shape1.orientation();
                shape1.set_location(Location::default());
                let key = shape_key(&shape1);
                let mut res = if let Some(prev) = cont.get(&key) {
                    let mut p = prev.clone();
                    p.set_orientation(ori);
                    p
                } else {
                    self.shape = shape1.clone();
                    let _ = self.fix_wire_gaps();
                    let r = self.shape.clone();
                    cont.insert(shape_key(&self.shape), r.clone());
                    r
                };
                if !res.is_same(&shape1) {
                    loc_modified = true;
                }
                res.set_location(loc);
                let _ = b.add(c.as_shape(), &res);
                it.next();
            }
            if loc_modified {
                let mut cs = c.as_shape().clone();
                cs.set_orientation(sav_shape.orientation());
                self.root.context_mut().unwrap().replace(&sav_shape, &cs);
            }
            self.shape = self
                .root
                .context_mut()
                .unwrap()
                .apply(&sav_shape, ShapeEnum::Shape);
            return self.status_wire_gaps(Status::Done);
        }

        let mut sfw = ShapeFixWire::new();
        sfw.set_context(self.root.context().cloned());
        sfw.set_precision(prec);

        let mut exp_f = Explorer::find(&self.shape, ShapeEnum::Face);
        while exp_f.more() {
            let tmp_f = self
                .root
                .context_mut()
                .unwrap()
                .apply(exp_f.current(), ShapeEnum::Shape);
            if let Ok(mut face) = Face::try_from(tmp_f) {
                if face.as_shape().orientation() == Orientation::Reversed {
                    face.set_orientation(Orientation::Forward);
                }
                let mut itw = TIter::new(face.as_shape(), true, true);
                while itw.more() {
                    if itw.value().shape_type() == ShapeEnum::Wire {
                        let tmp_w = self
                            .root
                            .context_mut()
                            .unwrap()
                            .apply(itw.value(), ShapeEnum::Shape);
                        if let Ok(w) = Wire::try_from(tmp_w) {
                            sfw.init(&w, &face, prec);
                            sfw.fix_reorder(false);
                            sfw.fix_gaps3d();
                            if sfw.status_gaps3d(Status::Done) {
                                self.status_wire_gaps |= encode_status(Status::Done1);
                            }
                            if sfw.status_gaps3d(Status::Fail) {
                                self.status_wire_gaps |= encode_status(Status::Fail1);
                            }
                            sfw.fix_gaps2d();
                            if sfw.status_gaps2d(Status::Done) {
                                self.status_wire_gaps |= encode_status(Status::Done2);
                            }
                            if sfw.status_gaps2d(Status::Fail) {
                                self.status_wire_gaps |= encode_status(Status::Fail2);
                            }
                        }
                    }
                    itw.next();
                }
            }
            exp_f.next();
        }
        if let Some(ctx) = sfw.context().cloned() {
            self.root.set_context(Some(ctx));
        }
        self.shape = self
            .root
            .context_mut()
            .unwrap()
            .apply(&self.shape.clone(), ShapeEnum::Shape);
        self.status_wire_gaps(Status::Done)
    }

    /// `ShapeFix_Wireframe::FixSmallEdges`.
    pub fn fix_small_edges(&mut self) -> bool {
        self.status_small_edges = encode_status(Status::Ok);
        if self.shape.is_null() {
            return false;
        }
        if self.root.context().is_none() {
            self.root.set_context(Some(ShapeBuildReShape::new()));
        } else {
            let cur = self.shape.clone();
            self.shape = self
                .root
                .context_mut()
                .unwrap()
                .apply(&cur, ShapeEnum::Shape);
        }

        if self.shape.shape_type() == ShapeEnum::Compound {
            let mut loc_modified = false;
            let b = Builder;
            let c = b.make_compound();
            let sav_shape = self.shape.clone();
            let mut cont: HashMap<(usize, usize), Shape> = HashMap::new();
            let mut it = TIter::new(&sav_shape, false, true);
            while it.more() {
                let mut shape1 = it.value().clone();
                let loc = shape1.location().clone();
                let ori = shape1.orientation();
                shape1.set_location(Location::default());
                let key = shape_key(&shape1);
                let mut res = if let Some(prev) = cont.get(&key) {
                    let mut p = prev.clone();
                    p.set_orientation(ori);
                    p
                } else {
                    self.shape = shape1.clone();
                    let _ = self.fix_small_edges();
                    let r = self.shape.clone();
                    cont.insert(shape_key(&self.shape), r.clone());
                    r
                };
                if !res.is_same(&shape1) {
                    loc_modified = true;
                }
                if !res.is_null() {
                    res.set_location(loc);
                    let _ = b.add(c.as_shape(), &res);
                }
                it.next();
            }
            if loc_modified {
                let mut cs = c.as_shape().clone();
                cs.set_orientation(sav_shape.orientation());
                self.root.context_mut().unwrap().replace(&sav_shape, &cs);
            }
            self.shape = self
                .root
                .context_mut()
                .unwrap()
                .apply(&sav_shape, ShapeEnum::Shape);
            return self.status_small_edges(Status::Done);
        }

        let mut small_edges = HashSet::new();
        let mut multy_edges = HashSet::new();
        let mut edge_to_faces: HashMap<(usize, usize), Vec<Face>> = HashMap::new();
        let mut face_with_small: HashMap<(usize, usize), Vec<Edge>> = HashMap::new();
        self.check_small_edges(
            &mut small_edges,
            &mut edge_to_faces,
            &mut face_with_small,
            &mut multy_edges,
        );
        self.merge_small_edges(
            &mut small_edges,
            &mut edge_to_faces,
            &mut face_with_small,
            &mut multy_edges,
            self.mode_drop,
            self.limit_angle,
        );
        self.status_small_edges(Status::Done)
    }

    /// `ShapeFix_Wireframe::CheckSmallEdges`.
    pub fn check_small_edges(
        &mut self,
        small_edges: &mut HashSet<(usize, usize)>,
        edge_to_faces: &mut HashMap<(usize, usize), Vec<Face>>,
        face_with_small: &mut HashMap<(usize, usize), Vec<Edge>>,
        multy_edges: &mut HashSet<(usize, usize)>,
    ) -> bool {
        let mut saw = ShapeAnalysisWire::new();
        let prec = if self.root.precision() > 0.0 {
            self.root.precision()
        } else {
            precision::confusion()
        };

        let mut exp_f = Explorer::find(&self.shape, ShapeEnum::Face);
        while exp_f.more() {
            if let Ok(facet) = Face::try_from(exp_f.current().clone()) {
                let mut face = facet.clone();
                if facet.as_shape().orientation() == Orientation::Reversed {
                    face.set_orientation(Orientation::Forward);
                }
                let mut edge_list = Vec::new();
                let mut itw = TIter::new(face.as_shape(), true, true);
                while itw.more() {
                    if itw.value().shape_type() == ShapeEnum::Wire {
                        if let Ok(aw) = Wire::try_from(itw.value().clone()) {
                            let (aswd, _) = WireData::from_wire(&aw, true, false);
                            saw.init(aswd, &face, prec);
                            let mut edge_map: HashMap<(usize, usize), usize> = HashMap::new();
                            let nb = saw.nb_edges();
                            for i in 1..=nb {
                                let edge = saw.wire_data().unwrap().edge(i);
                                *edge_map.entry(shape_key(edge.as_shape())).or_insert(0) += 1;
                            }
                            for i in 1..=nb {
                                let edge = saw.wire_data().unwrap().edge(i);
                                let ek = shape_key(edge.as_shape());
                                if edge_map.get(&ek).copied().unwrap_or(0) != 1 {
                                    if !saw.wire_data_mut().unwrap().is_seam(i) {
                                        multy_edges.insert(ek);
                                    }
                                    continue;
                                }
                                edge_to_faces.entry(ek).or_default().push(facet.clone());
                                if small_edges.contains(&ek) {
                                    edge_list.push(edge);
                                    continue;
                                }
                                if saw.check_small_edge(i, prec) {
                                    small_edges.insert(ek);
                                    edge_list.push(edge);
                                }
                            }
                        }
                    }
                    itw.next();
                }
                if !edge_list.is_empty() {
                    face_with_small.insert(shape_key(facet.as_shape()), edge_list);
                }
            }
            exp_f.next();
        }
        !small_edges.is_empty()
    }

    /// `ShapeFix_Wireframe::MergeSmallEdges`.
    ///
    /// Note: joining adjacent curve geometries uses `ShapeConstruct::JoinCurves` (not yet ported).
    /// When `mode_drop` is true, small isolated edges are removed from their wires via context;
    /// full curve-joining sets `Status::Fail1`.
    pub fn merge_small_edges(
        &mut self,
        small_edges: &mut HashSet<(usize, usize)>,
        _edge_to_faces: &mut HashMap<(usize, usize), Vec<Face>>,
        face_with_small: &mut HashMap<(usize, usize), Vec<Edge>>,
        _multy_edges: &mut HashSet<(usize, usize)>,
        mode_drop: bool,
        _limit_angle: f64,
    ) -> bool {
        if small_edges.is_empty() || face_with_small.is_empty() {
            return false;
        }
        if self.root.context().is_none() {
            self.root.set_context(Some(ShapeBuildReShape::new()));
        }
        let mut modified = false;
        if mode_drop {
            let mut exp_f = Explorer::find(&self.shape, ShapeEnum::Face);
            while exp_f.more() {
                if let Ok(face) = Face::try_from(exp_f.current().clone()) {
                    if face_with_small.contains_key(&shape_key(face.as_shape())) {
                        let mut itw = TIter::new(face.as_shape(), true, true);
                        while itw.more() {
                            if itw.value().shape_type() == ShapeEnum::Wire {
                                if let Ok(aw) = Wire::try_from(itw.value().clone()) {
                                    let (wd, _) = WireData::from_wire(&aw, true, false);
                                    let mut wd = wd;
                                    let mut i = wd.nb_edges();
                                    let mut removed = false;
                                    while i >= 1 && wd.nb_edges() > 1 {
                                        let e = wd.edge(i);
                                        if small_edges.contains(&shape_key(e.as_shape())) {
                                            wd.remove(i);
                                            self.root
                                                .context_mut()
                                                .unwrap()
                                                .remove(e.as_shape());
                                            removed = true;
                                            modified = true;
                                        }
                                        i -= 1;
                                    }
                                    if removed {
                                        let nw = wd.wire();
                                        self.root
                                            .context_mut()
                                            .unwrap()
                                            .replace(aw.as_shape(), nw.as_shape());
                                    }
                                }
                            }
                            itw.next();
                        }
                    }
                }
                exp_f.next();
            }
            if modified {
                self.shape = self
                    .root
                    .context_mut()
                    .unwrap()
                    .apply(&self.shape.clone(), ShapeEnum::Shape);
                self.status_small_edges |= encode_status(Status::Done1);
            }
        } else {
            self.status_small_edges |= encode_status(Status::Fail1);
        }
        modified
    }
}
