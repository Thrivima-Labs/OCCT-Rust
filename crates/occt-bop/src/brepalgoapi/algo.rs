//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BRepAlgoAPI/BRepAlgoAPI_Algo.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_brepbuilder::precision::precision;
use occt_topo::topods::changes;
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

/// What the last build of an operation was made from. While all of this is the same, another build would only do the
/// same work again. The parallel mode is no part of it: it does not change the result.
pub(crate) struct Built<O> {
    arguments: Vec<Shape>,
    tools: Vec<Shape>,
    options: O,
    /// The tolerance of new vertices and edges, a setting of the whole program.
    precision: f64,
    /// How many changes in place there had been by the end of the build. Shapes are shared, so anyone may change the
    /// arguments or the result later.
    changes: u64,
}

impl<O: PartialEq> Built<O> {
    /// To be called after the build: a destructive one changes tolerances in its own arguments.
    pub(crate) fn from(arguments: &[Shape], tools: &[Shape], options: O) -> Self {
        Built { arguments: arguments.to_vec(), tools: tools.to_vec(), options, precision: precision(), changes: changes() }
    }

    /// Is `result` still what these give?
    pub(crate) fn holds(&self, arguments: &[Shape], tools: &[Shape], options: &O, result: &Shape) -> bool {
        self.arguments == arguments
            && self.tools == tools
            && self.options == *options
            && self.precision == precision()
            && !arguments.iter().chain(tools).chain([result]).any(|s| s.changed_since(self.changes))
    }
}
