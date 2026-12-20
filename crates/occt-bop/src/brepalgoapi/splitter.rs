//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BRepAlgoAPI/BRepAlgoAPI_Splitter.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_bopds::{GlueEnum, PaveFiller};
use occt_topo::Shape;

use crate::bopalgo::Splitter as AlgoSplitter;
use crate::brepalgoapi::algo::AlgoState;
use crate::error::{BopAlertKind, BopReport};
use crate::history::History;

/// Splitter API wrapper (`BRepAlgoAPI_Splitter`).
pub struct SplitterApi {
    algo: AlgoState,
    arguments: Vec<Shape>,
    tools: Vec<Shape>,
    non_destructive: bool,
    glue: GlueEnum,
    check_inverted: bool,
    fill_history: bool,
    history: Option<History>,
}

impl Default for SplitterApi {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitterApi {
    pub fn new() -> Self {
        Self {
            algo: AlgoState::new(),
            arguments: Vec::new(),
            tools: Vec::new(),
            non_destructive: false,
            glue: GlueEnum::Off,
            check_inverted: true,
            fill_history: true,
            history: None,
        }
    }

    pub fn set_arguments(&mut self, args: Vec<Shape>) {
        self.arguments = args;
    }

    pub fn set_tools(&mut self, tools: Vec<Shape>) {
        self.tools = tools;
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

    pub fn set_to_fill_history(&mut self, flag: bool) {
        self.fill_history = flag;
    }

    pub fn build(&mut self) {
        self.algo.clear();
        self.history = None;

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
            self.algo.report.add_error(BopAlertKind::IntersectionFailed);
            return;
        }

        let mut sp = AlgoSplitter::new();
        sp.set_arguments(self.arguments.clone());
        sp.set_tools(self.tools.clone());
        sp.set_run_parallel(self.algo.run_parallel);
        sp.tp.builder.set_check_inverted(self.check_inverted);
        sp.set_to_fill_history(self.fill_history);
        sp.perform_with_filler(pf);
        self.algo.report.merge(sp.report());
        if sp.has_errors() {
            return;
        }
        self.algo.is_done = true;
        self.algo.shape = sp.shape().clone();
        if self.fill_history {
            self.history = sp.history().cloned();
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

    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.history
            .as_ref()
            .map(|h| h.modified(s))
            .unwrap_or(&[])
    }

    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.history
            .as_ref()
            .map(|h| h.generated(s))
            .unwrap_or(&[])
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.history
            .as_ref()
            .is_some_and(|h| h.is_removed(s))
    }

    pub fn history(&self) -> Option<&History> {
        self.history.as_ref()
    }
}
