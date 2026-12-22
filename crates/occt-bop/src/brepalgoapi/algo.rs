//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BRepAlgoAPI/BRepAlgoAPI_Algo.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_topo::Shape;

use crate::error::BopReport;

/// Base state for `BRepAlgoAPI` operations (`BRepAlgoAPI_Algo`).
#[derive(Debug, Clone)]
pub struct AlgoState {
    pub is_done: bool,
    pub shape: Shape,
    pub report: BopReport,
    pub run_parallel: bool,
    pub fuzzy_value: f64,
    pub use_obb: bool,
}

impl Default for AlgoState {
    fn default() -> Self {
        Self::new()
    }
}

impl AlgoState {
    pub fn new() -> Self {
        Self {
            is_done: false,
            shape: Shape::default(),
            report: BopReport::new(),
            run_parallel: occt_bopds::bopalgo::Options::get_parallel_mode(),
            fuzzy_value: 0.0,
            use_obb: false,
        }
    }

    pub fn clear(&mut self) {
        self.is_done = false;
        self.shape = Shape::default();
        self.report.clear();
    }
}
