//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BRepAlgoAPI/BRepAlgoAPI_BooleanOperation.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_bopds::{GlueEnum, PaveFiller};
use occt_topo::Shape;

use crate::bopalgo::grazing::grazing_boolean;
use crate::bopalgo::{Bop, Operation};
use crate::brepalgoapi::algo::{AlgoState, Built};
use crate::error::{BopAlertKind, BopReport};
use crate::flat_solids;
use crate::history::History;

/// Base Boolean operation API wrapper (`BRepAlgoAPI_BooleanOperation`).
pub struct BooleanOperation {
    pub(crate) algo: AlgoState,
    pub(crate) arguments: Vec<Shape>,
    pub(crate) tools: Vec<Shape>,
    pub(crate) operation: Operation,
    pub(crate) non_destructive: bool,
    pub(crate) glue: GlueEnum,
    pub(crate) check_inverted: bool,
    pub(crate) fill_history: bool,
    pub(crate) history: Option<History>,
    built: Option<Built<Options>>,
}

/// The options that the result depends on.
#[derive(PartialEq)]
struct Options {
    operation: Operation,
    non_destructive: bool,
    glue: GlueEnum,
    check_inverted: bool,
    fill_history: bool,
    fuzzy_value: f64,
    use_obb: bool,
}

impl Default for BooleanOperation {
    fn default() -> Self {
        Self::new()
    }
}

impl BooleanOperation {
    pub fn new() -> Self {
        Self {
            algo: AlgoState::new(),
            arguments: Vec::new(),
            tools: Vec::new(),
            operation: Operation::Unknown,
            non_destructive: false,
            glue: GlueEnum::Off,
            check_inverted: true,
            fill_history: true,
            history: None,
            built: None,
        }
    }

    fn options(&self) -> Options {
        Options {
            operation: self.operation,
            non_destructive: self.non_destructive,
            glue: self.glue,
            check_inverted: self.check_inverted,
            fill_history: self.fill_history,
            fuzzy_value: self.algo.fuzzy_value,
            use_obb: self.algo.use_obb,
        }
    }

    pub fn with_shapes(s1: Shape, s2: Shape, op: Operation) -> Self {
        let mut me = Self::new();
        me.arguments.push(s1);
        me.tools.push(s2);
        me.operation = op;
        me
    }

    /// Creates a batched multi-argument/multi-tool Boolean operation.
    ///
    /// Call [`build`](Self::build) to execute all intersections and the boolean
    /// reconstruction in a single `PaveFiller` + `Bop` pass.
    pub fn with_multi(objects: Vec<Shape>, tools: Vec<Shape>, op: Operation) -> Self {
        let mut me = Self::new();
        me.arguments = objects;
        me.tools = tools;
        me.operation = op;
        me
    }

    pub fn set_operation(&mut self, op: Operation) {
        self.operation = op;
    }

    pub fn operation(&self) -> Operation {
        self.operation
    }

    pub fn set_arguments(&mut self, args: Vec<Shape>) {
        self.arguments = args;
    }

    pub fn arguments(&self) -> &[Shape] {
        &self.arguments
    }

    pub fn set_tools(&mut self, tools: Vec<Shape>) {
        self.tools = tools;
    }

    pub fn tools(&self) -> &[Shape] {
        &self.tools
    }

    pub fn shape1(&self) -> Option<&Shape> {
        self.arguments.first()
    }

    pub fn shape2(&self) -> Option<&Shape> {
        self.tools.first()
    }

    pub fn set_non_destructive(&mut self, flag: bool) {
        self.non_destructive = flag;
    }

    pub fn set_glue(&mut self, glue: GlueEnum) {
        self.glue = glue;
    }

    pub fn set_check_inverted(&mut self, check: bool) {
        self.check_inverted = check;
    }

    pub fn set_run_parallel(&mut self, flag: bool) {
        self.algo.run_parallel = flag;
    }

    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.algo.fuzzy_value = fuzz.max(0.0);
    }

    pub fn set_use_obb(&mut self, use_obb: bool) {
        self.algo.use_obb = use_obb;
    }

    pub fn set_to_fill_history(&mut self, flag: bool) {
        self.fill_history = flag;
    }

    /// Runs the operation, unless the last `build` already ran it for these same shapes and options and nobody has
    /// changed them or the result since. Then the result stays as it is.
    ///
    /// `Cut::new`, `Fuse::new` and `Common::new` build at once, as OCCT's constructors do, and callers used to OCCT
    /// often ask for `build` after them. OCCT's `Build()` then does all the work a second time, on arguments whose
    /// tolerances the first time may have raised, so its result can differ from the first one.
    ///
    /// No other thread may change the arguments while it runs.
    pub fn build(&mut self) {
        let options = self.options();
        if self.built.as_ref().is_some_and(|b| b.holds(&self.arguments, &self.tools, &options, &self.algo.shape)) {
            return;
        }
        // Forgotten first: a panic must not leave it behind.
        self.built = None;
        self.run();
        self.built = Some(Built::from(&self.arguments, &self.tools, options));
    }

    fn run(&mut self) {
        self.algo.clear();
        self.history = None;

        if self.arguments.is_empty() || self.tools.is_empty() {
            self.algo.report.add_error(BopAlertKind::TooFewArguments);
            return;
        }
        if self.operation == Operation::Unknown {
            self.algo.report.add_error(BopAlertKind::BopNotSet);
            return;
        }

        if self.algo.fuzzy_value == 0.0 && self.glue == GlueEnum::Off {
            if let Some((shape, history)) = flat_solids::solve(&self.arguments, &self.tools, self.operation) {
                self.algo.is_done = true;
                self.algo.shape = shape;
                self.history = self.fill_history.then_some(history);
                return;
            }
            if let ([a], [b]) = (self.arguments.as_slice(), self.tools.as_slice()) {
                if let Some((shape, history)) = grazing_boolean(a, b, self.operation) {
                    self.algo.is_done = true;
                    self.algo.shape = shape;
                    self.history = self.fill_history.then_some(history);
                    return;
                }
            }
        }

        let mut args = self.arguments.clone();
        args.extend(self.tools.iter().cloned());

        let mut pf = PaveFiller::new();
        pf.set_arguments(args);
        pf.set_run_parallel(self.algo.run_parallel);
        pf.set_fuzzy_value(self.algo.fuzzy_value);
        pf.set_non_destructive(self.non_destructive);
        pf.set_glue(self.glue);
        pf.set_use_obb(self.algo.use_obb);
        pf.perform();
        if pf.has_errors() {
            // The filler's own errors say why, as OCCT's Merge of its report does.
            self.algo.report.merge_bopds_report(pf.report());
            self.algo.report.add_error(BopAlertKind::IntersectionFailed);
            return;
        }
        self.build_with_filler(pf);
    }

    pub fn build_with_filler(&mut self, pf: PaveFiller) {
        self.built = None;
        self.algo.is_done = false;
        self.history = None;

        if self.arguments.is_empty() || self.tools.is_empty() {
            self.algo.report.add_error(BopAlertKind::TooFewArguments);
            return;
        }
        if self.operation == Operation::Unknown {
            self.algo.report.add_error(BopAlertKind::BopNotSet);
            return;
        }

        let mut bop = Bop::new();
        bop.set_operation(self.operation);
        bop.set_arguments(self.arguments.clone());
        bop.set_tools(self.tools.clone());
        bop.set_run_parallel(self.algo.run_parallel);
        bop.set_check_inverted(self.check_inverted);
        bop.set_to_fill_history(self.fill_history);
        bop.perform_with_filler(pf);
        self.algo.report.merge(bop.report());
        if bop.has_errors() {
            return;
        }
        self.algo.is_done = true;
        self.algo.shape = bop.shape().clone();
        if self.fill_history {
            self.history = bop.history().cloned();
        }
    }

    pub fn is_done(&self) -> bool {
        self.algo.is_done
    }

    pub fn shape(&self) -> &Shape {
        &self.algo.shape
    }

    pub fn report(&self) -> &BopReport {
        &self.algo.report
    }

    pub fn has_errors(&self) -> bool {
        self.algo.report.has_errors()
    }

    pub fn has_warnings(&self) -> bool {
        self.algo.report.has_warnings()
    }

    /// Returns result sub-shapes modified/split from input sub-shape `s`
    /// (`BRepAlgoAPI_BooleanOperation::Modified`).
    ///
    /// Follows OCCT `BRepTools_History` semantics (for `Vertex`, `Edge`, `Face`, `Solid`):
    /// - If `s` was split or merged into result sub-shape(s), returns those surviving result
    ///   sub-shapes and [`is_deleted`](Self::is_deleted) returns `false`.
    /// - If `s` survived unmodified (present identically by `is_same` in [`shape`](Self::shape)),
    ///   returns an empty slice `&[]` and [`is_deleted`](Self::is_deleted) returns `false`.
    /// - If `s` was completely removed from the result, returns `&[]` and
    ///   [`is_deleted`](Self::is_deleted) returns `true`.
    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.history
            .as_ref()
            .map(|h| h.modified(s))
            .unwrap_or(&[])
    }

    /// Returns newly created result sub-shapes generated from input sub-shape `s`
    /// (`BRepAlgoAPI_BooleanOperation::Generated`), such as section edges/vertices
    /// created on an input `Face` or intersection vertices created on an input `Edge`.
    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.history
            .as_ref()
            .map(|h| h.generated(s))
            .unwrap_or(&[])
    }

    /// Returns `true` if input sub-shape `s` was completely removed by the boolean
    /// (`BRepAlgoAPI_BooleanOperation::IsDeleted`).
    ///
    /// Returns `false` both when `s` survived unmodified in [`shape`](Self::shape) and
    /// when `s` was modified/split into surviving result sub-shapes returned by
    /// [`modified`](Self::modified).
    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.history
            .as_ref()
            .is_some_and(|h| h.is_removed(s))
    }

    pub fn has_modified(&self) -> bool {
        self.history.as_ref().is_some_and(History::has_modified)
    }

    pub fn has_generated(&self) -> bool {
        self.history.as_ref().is_some_and(History::has_generated)
    }

    pub fn has_deleted(&self) -> bool {
        self.history.as_ref().is_some_and(History::has_removed)
    }

    pub fn history(&self) -> Option<&History> {
        self.history.as_ref()
    }
}
