//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_BuilderArea.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_inttools::Context;
use occt_topo::Shape;

use crate::error::BopReport;
use crate::shape_ext::{IndexedSet, ShapeKey};

/// Shared base state for `BuilderFace` and `BuilderSolid` (`BOPAlgo_BuilderArea`).
pub struct BuilderAreaState {
    pub report: BopReport,
    pub run_parallel: bool,
    pub context: Option<Context>,
    pub shapes: Vec<Shape>,
    pub loops: Vec<Shape>,
    pub loops_internal: Vec<Shape>,
    pub areas: Vec<Shape>,
    pub shapes_to_avoid: IndexedSet<ShapeKey>,
    pub avoid_internal_shapes: bool,
}

impl Default for BuilderAreaState {
    fn default() -> Self {
        Self::new()
    }
}

impl BuilderAreaState {
    pub fn new() -> Self {
        Self {
            report: BopReport::new(),
            run_parallel: occt_bopds::bopalgo::Options::get_parallel_mode(),
            context: None,
            shapes: Vec::new(),
            loops: Vec::new(),
            loops_internal: Vec::new(),
            areas: Vec::new(),
            shapes_to_avoid: IndexedSet::new(),
            avoid_internal_shapes: false,
        }
    }
}
