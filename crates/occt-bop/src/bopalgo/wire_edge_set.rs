//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_WireEdgeSet.{hxx,lxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_topo::{Face, Shape};

/// Holds a face and its edge set for `WireSplitter`.
#[derive(Debug, Clone, Default)]
pub struct WireEdgeSet {
    face: Face,
    start_shapes: Vec<Shape>,
    shapes: Vec<Shape>,
}

impl WireEdgeSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.start_shapes.clear();
        self.shapes.clear();
    }

    pub fn set_face(&mut self, f: Face) {
        self.face = f;
    }

    pub fn face(&self) -> &Face {
        &self.face
    }

    pub fn add_start_element(&mut self, s: Shape) {
        self.start_shapes.push(s);
    }

    pub fn start_elements(&self) -> &[Shape] {
        &self.start_shapes
    }

    pub fn add_shape(&mut self, s: Shape) {
        self.shapes.push(s);
    }

    pub fn shapes(&self) -> &[Shape] {
        &self.shapes
    }
}
