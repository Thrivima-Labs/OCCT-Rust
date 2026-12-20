//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BRepAlgoAPI/BRepAlgoAPI_Cut.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_topo::Shape;

use crate::bopalgo::Operation;
use crate::brepalgoapi::boolean_op::BooleanOperation;
use crate::error::BopReport;
use crate::history::History;

/// Boolean Cut (difference) wrapper (`BRepAlgoAPI_Cut`).
pub struct Cut {
    inner: BooleanOperation,
}

impl Cut {
    pub fn new(s1: Shape, s2: Shape) -> Self {
        let mut inner = BooleanOperation::with_shapes(s1, s2, Operation::Cut);
        inner.build();
        Self { inner }
    }

    /// Cuts all `tools` from `objects` in a single `PaveFiller` + `Bop` pass.
    pub fn new_multi(objects: Vec<Shape>, tools: Vec<Shape>) -> Self {
        let mut inner = BooleanOperation::with_multi(objects, tools, Operation::Cut);
        inner.build();
        Self { inner }
    }

    pub fn empty() -> Self {
        let mut inner = BooleanOperation::new();
        inner.set_operation(Operation::Cut);
        Self { inner }
    }

    pub fn inner(&self) -> &BooleanOperation {
        &self.inner
    }

    pub fn inner_mut(&mut self) -> &mut BooleanOperation {
        &mut self.inner
    }

    pub fn build(&mut self) {
        self.inner.build();
    }

    pub fn is_done(&self) -> bool {
        self.inner.is_done()
    }

    pub fn shape(&self) -> &Shape {
        self.inner.shape()
    }

    pub fn report(&self) -> &BopReport {
        self.inner.report()
    }

    pub fn has_errors(&self) -> bool {
        self.inner.has_errors()
    }

    /// Returns result sub-shapes modified/split from input sub-shape `s`.
    ///
    /// Follows OCCT `BRepAlgoAPI_BooleanOperation` semantics:
    /// - Modified/split input sub-shape: returns surviving result sub-shape(s); `is_deleted(s) == false`.
    /// - Untouched surviving input sub-shape: returns `&[]`; `is_deleted(s) == false`.
    /// - Removed input sub-shape: returns `&[]`; `is_deleted(s) == true`.
    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.inner.modified(s)
    }

    /// Returns newly created result sub-shapes generated from input sub-shape `s`.
    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.inner.generated(s)
    }

    /// Returns `true` if input sub-shape `s` was completely removed by the cut.
    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.inner.is_deleted(s)
    }

    pub fn has_modified(&self) -> bool {
        self.inner.has_modified()
    }

    pub fn has_generated(&self) -> bool {
        self.inner.has_generated()
    }

    pub fn has_deleted(&self) -> bool {
        self.inner.has_deleted()
    }

    pub fn history(&self) -> Option<&History> {
        self.inner.history()
    }
}
