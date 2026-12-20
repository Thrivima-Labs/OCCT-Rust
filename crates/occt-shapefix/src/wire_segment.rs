// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_WireSegment.{hxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_WireSegment.{hxx,cxx}`: wire segment paired with surface patch index bounds.

use occt_shapeanalysis::shape_analysis::ShapeAnalysisEdge;
use occt_shapeanalysis::shape_extend::WireData;
use occt_topo::{Edge, Orientation, Vertex};

const MININD: i32 = -32000;
const MAXIND: i32 = 32000;

/// `ShapeFix_WireSegment`.
#[derive(Clone)]
pub struct ShapeFixWireSegment {
    wire: WireData,
    vertex: Vertex,
    orient: Orientation,
    iu_min: Vec<i32>,
    iu_max: Vec<i32>,
    iv_min: Vec<i32>,
    iv_max: Vec<i32>,
}

impl Default for ShapeFixWireSegment {
    fn default() -> Self {
        let mut wire = WireData::new();
        wire.set_manifold_mode(false);
        Self {
            wire,
            vertex: Vertex::default(),
            orient: Orientation::Forward,
            iu_min: Vec::new(),
            iu_max: Vec::new(),
            iv_min: Vec::new(),
            iv_max: Vec::new(),
        }
    }
}

impl ShapeFixWireSegment {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_wire_data(wire: &WireData, ori: Orientation) -> Self {
        let mut s = Self::default();
        s.load(wire);
        s.orient = ori;
        s
    }

    /// `ShapeFix_WireSegment::Clear`.
    pub fn clear(&mut self) {
        self.wire = WireData::new();
        self.wire.set_manifold_mode(false);
        self.iu_min.clear();
        self.iu_max.clear();
        self.iv_min.clear();
        self.iv_max.clear();
        self.vertex = Vertex::default();
    }

    /// `ShapeFix_WireSegment::Load`.
    pub fn load(&mut self, wire: &WireData) {
        self.clear();
        self.wire.set_manifold_mode(wire.manifold_mode());
        for i in 1..=wire.nb_edges() {
            self.add_edge(i, &wire.edge(i));
        }
    }

    pub fn wire_data(&self) -> &WireData {
        &self.wire
    }

    pub fn wire_data_mut(&mut self) -> &mut WireData {
        &mut self.wire
    }

    pub fn set_orientation(&mut self, ori: Orientation) {
        self.orient = ori;
    }

    pub fn orientation(&self) -> Orientation {
        self.orient
    }

    /// `ShapeFix_WireSegment::FirstVertex`.
    pub fn first_vertex(&self) -> Vertex {
        ShapeAnalysisEdge::new().first_vertex(&self.wire.edge(1))
    }

    /// `ShapeFix_WireSegment::LastVertex`.
    pub fn last_vertex(&self) -> Vertex {
        ShapeAnalysisEdge::new().last_vertex(&self.wire.edge(self.wire.nb_edges()))
    }

    /// `ShapeFix_WireSegment::IsClosed`.
    pub fn is_closed(&self) -> bool {
        let v = self.first_vertex();
        v.as_shape().is_same(self.last_vertex().as_shape())
    }

    pub fn nb_edges(&self) -> i32 {
        self.wire.nb_edges()
    }

    pub fn edge(&self, i: i32) -> Edge {
        self.wire.edge(i)
    }

    pub fn set_edge(&mut self, i: i32, edge: &Edge) {
        self.wire.set(edge, i);
    }

    /// `ShapeFix_WireSegment::AddEdge(i, edge)`.
    pub fn add_edge(&mut self, i: i32, edge: &Edge) {
        self.add_edge_indexed(i, edge, MININD, MAXIND, MININD, MAXIND);
    }

    /// `ShapeFix_WireSegment::AddEdge(i, edge, iumin, iumax, ivmin, ivmax)`.
    pub fn add_edge_indexed(
        &mut self,
        i: i32,
        edge: &Edge,
        iumin: i32,
        iumax: i32,
        ivmin: i32,
        ivmax: i32,
    ) {
        self.wire.add_edge(edge, i);
        if i == 0 {
            self.iu_min.push(iumin);
            self.iu_max.push(iumax);
            self.iv_min.push(ivmin);
            self.iv_max.push(ivmax);
        } else {
            let idx = (i - 1) as usize;
            self.iu_min.insert(idx, iumin);
            self.iu_max.insert(idx, iumax);
            self.iv_min.insert(idx, ivmin);
            self.iv_max.insert(idx, ivmax);
        }
    }

    pub fn set_patch_index(&mut self, i: i32, iumin: i32, iumax: i32, ivmin: i32, ivmax: i32) {
        let idx = (i - 1) as usize;
        self.iu_min[idx] = iumin;
        self.iu_max[idx] = iumax;
        self.iv_min[idx] = ivmin;
        self.iv_max[idx] = ivmax;
    }

    pub fn define_iu_min(&mut self, i: i32, iumin: i32) {
        let idx = (i - 1) as usize;
        if self.iu_min[idx] < iumin {
            self.iu_min[idx] = iumin;
        }
    }

    pub fn define_iu_max(&mut self, i: i32, iumax: i32) {
        let idx = (i - 1) as usize;
        if self.iu_max[idx] > iumax {
            self.iu_max[idx] = iumax;
        }
    }

    pub fn define_iv_min(&mut self, i: i32, ivmin: i32) {
        let idx = (i - 1) as usize;
        if self.iv_min[idx] < ivmin {
            self.iv_min[idx] = ivmin;
        }
    }

    pub fn define_iv_max(&mut self, i: i32, ivmax: i32) {
        let idx = (i - 1) as usize;
        if self.iv_max[idx] > ivmax {
            self.iv_max[idx] = ivmax;
        }
    }

    pub fn get_patch_index(&self, i: i32) -> (i32, i32, i32, i32) {
        let idx = (i - 1) as usize;
        (
            self.iu_min[idx],
            self.iu_max[idx],
            self.iv_min[idx],
            self.iv_max[idx],
        )
    }

    pub fn check_patch_index(&self, i: i32) -> bool {
        let idx = (i - 1) as usize;
        let du = self.iu_max[idx] - self.iu_min[idx];
        let dv = self.iv_max[idx] - self.iv_min[idx];
        (du == 0 || du == 1) && (dv == 0 || dv == 1)
    }

    pub fn set_vertex(&mut self, vertex: Vertex) {
        self.vertex = vertex;
    }

    pub fn get_vertex(&self) -> &Vertex {
        &self.vertex
    }

    pub fn is_vertex(&self) -> bool {
        !self.vertex.is_null()
    }
}
