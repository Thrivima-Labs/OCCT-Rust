// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_SplitCommonVertex.{hxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_SplitCommonVertex.{hxx,cxx}`: split vertices shared between two different
//! wires of the same face.

use std::collections::HashMap;

use occt_gp::precision;
use occt_shapeanalysis::shape_analysis::ShapeAnalysisEdge;
use occt_shapeanalysis::shape_build::{ShapeBuildEdge, ShapeBuildReShape};
use occt_shapeanalysis::shape_extend::{encode_status, Status, WireData};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Face, Shape, ShapeEnum, Vertex, Wire};

use crate::root::ShapeFixRoot;

fn shape_key(s: &Shape) -> (usize, usize) {
    (s.tshape_addr(), s.location().hash_code() as usize)
}

/// `ShapeFix_SplitCommonVertex`.
#[derive(Clone)]
pub struct ShapeFixSplitCommonVertex {
    pub root: ShapeFixRoot,
    shape: Shape,
    result: Shape,
    status: i32,
}

impl Default for ShapeFixSplitCommonVertex {
    fn default() -> Self {
        let mut root = ShapeFixRoot::new();
        root.set_precision(precision::confusion());
        Self {
            root,
            shape: Shape::default(),
            result: Shape::default(),
            status: encode_status(Status::Ok),
        }
    }
}

impl ShapeFixSplitCommonVertex {
    pub fn new() -> Self {
        Self::default()
    }

    /// `ShapeFix_SplitCommonVertex::Init`.
    pub fn init(&mut self, s: &Shape) {
        self.shape = s.clone();
        if self.root.context().is_none() {
            self.root.set_context(Some(ShapeBuildReShape::new()));
        }
        self.result = s.clone();
        let _ = self
            .root
            .context_mut()
            .unwrap()
            .apply(s, ShapeEnum::Shape);
    }

    pub fn set_context(&mut self, ctx: Option<ShapeBuildReShape>) {
        self.root.set_context(ctx);
    }

    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.root.context()
    }

    /// `ShapeFix_SplitCommonVertex::Perform`.
    pub fn perform(&mut self) {
        let st = self.shape.shape_type();
        if st > ShapeEnum::Face {
            return;
        }
        if self.root.context().is_none() {
            self.root.set_context(Some(ShapeBuildReShape::new()));
        }

        let b = Builder;
        let sae = ShapeAnalysisEdge::new();
        let sbe = ShapeBuildEdge;
        let mut itf = Explorer::find(&self.shape, ShapeEnum::Face);
        while itf.more() {
            let tmp_face = self
                .root
                .context_mut()
                .unwrap()
                .apply(itf.current(), ShapeEnum::Shape);
            if let Ok(f) = Face::try_from(tmp_face) {
                let mut wires: Vec<Wire> = Vec::new();
                let mut itw = TIter::new(f.as_shape(), false, true);
                while itw.more() {
                    if let Ok(w) = Wire::try_from(itw.value().clone()) {
                        wires.push(w);
                    }
                    itw.next();
                }
                if wires.len() >= 2 {
                    let mut map_vv: HashMap<(usize, usize), Vertex> = HashMap::new();
                    for nw1 in 0..(wires.len() - 1) {
                        let w1 = &wires[nw1];
                        for nw2 in (nw1 + 1)..wires.len() {
                            let w2 = &wires[nw2];
                            let (sewd2, _) = WireData::from_wire(w2, true, true);
                            let mut expv1 = Explorer::find(w1.as_shape(), ShapeEnum::Vertex);
                            while expv1.more() {
                                if let Ok(v1) = Vertex::try_from(expv1.current().clone()) {
                                    let mut expv2 =
                                        Explorer::find(w2.as_shape(), ShapeEnum::Vertex);
                                    while expv2.more() {
                                        if let Ok(v2) = Vertex::try_from(expv2.current().clone()) {
                                            if v1.as_shape().is_equal(v2.as_shape()) {
                                                let vk = shape_key(v2.as_shape());
                                                let vnew = map_vv
                                                    .entry(vk)
                                                    .or_insert_with(|| {
                                                        b.make_vertex(
                                                            &bt::pnt(&v2),
                                                            bt::tolerance_vertex(&v2),
                                                        )
                                                    })
                                                    .clone();
                                                for ne2 in 1..=sewd2.nb_edges() {
                                                    let e = sewd2.edge(ne2);
                                                    let mut fv = sae.first_vertex(&e);
                                                    let mut lv = sae.last_vertex(&e);
                                                    let mut is_coinc = false;
                                                    if fv.as_shape().is_equal(v2.as_shape()) {
                                                        fv = vnew.clone();
                                                        is_coinc = true;
                                                    }
                                                    if lv.as_shape().is_equal(v2.as_shape()) {
                                                        lv = vnew.clone();
                                                        is_coinc = true;
                                                    }
                                                    if is_coinc {
                                                        let new_e = sbe.copy_replace_vertices(
                                                            &e,
                                                            fv.as_shape(),
                                                            lv.as_shape(),
                                                        );
                                                        self.root
                                                            .context_mut()
                                                            .unwrap()
                                                            .replace(e.as_shape(), new_e.as_shape());
                                                    }
                                                }
                                            }
                                        }
                                        expv2.next();
                                    }
                                }
                                expv1.next();
                            }
                        }
                    }
                    if !map_vv.is_empty() {
                        self.status |= encode_status(Status::Done1);
                    }
                }
            }
            itf.next();
        }

        self.shape = self
            .root
            .context_mut()
            .unwrap()
            .apply(&self.shape.clone(), ShapeEnum::Shape);
        self.result = self.shape.clone();
    }

    pub fn shape(&self) -> &Shape {
        &self.shape
    }
}
