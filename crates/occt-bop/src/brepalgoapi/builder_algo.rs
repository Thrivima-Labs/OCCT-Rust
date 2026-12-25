//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BRepAlgoAPI/BRepAlgoAPI_BuilderAlgo.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_bopds::{GlueEnum, PaveFiller};
use occt_topo::Shape;

use crate::bopalgo::Builder;
use crate::brepalgoapi::algo::AlgoState;
use crate::error::{BopAlertKind, BopReport};
use crate::history::History;

/// General Fuse API wrapper (`BRepAlgoAPI_BuilderAlgo`).
pub struct BuilderAlgo {
    pub(crate) algo: AlgoState,
    pub(crate) arguments: Vec<Shape>,
    pub(crate) non_destructive: bool,
    pub(crate) glue: GlueEnum,
    pub(crate) check_inverted: bool,
    pub(crate) fill_history: bool,
    pub(crate) history: Option<History>,
    pub(crate) builder: Option<Builder>,
}

impl Default for BuilderAlgo {
    fn default() -> Self {
        Self::new()
    }
}

impl BuilderAlgo {
    pub fn new() -> Self {
        Self {
            algo: AlgoState::new(),
            arguments: Vec::new(),
            non_destructive: false,
            glue: GlueEnum::Off,
            check_inverted: true,
            fill_history: true,
            history: None,
            builder: None,
        }
    }

    pub fn set_arguments(&mut self, args: Vec<Shape>) {
        self.arguments = args;
    }

    pub fn arguments(&self) -> &[Shape] {
        &self.arguments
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

    pub fn build(&mut self) {
        self.algo.clear();
        self.history = None;
        let mut pf = PaveFiller::new();
        pf.set_arguments(self.arguments.clone());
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
        self.algo.is_done = false;
        self.history = None;
        let mut b = Builder::new();
        b.set_arguments(self.arguments.clone());
        b.set_run_parallel(self.algo.run_parallel);
        b.set_check_inverted(self.check_inverted);
        b.set_to_fill_history(self.fill_history);
        b.perform_with_filler(pf);
        self.algo.report.merge(b.report());
        if b.has_errors() {
            self.builder = Some(b);
            return;
        }
        self.algo.is_done = true;
        self.algo.shape = b.shape().clone();
        if self.fill_history {
            self.history = b.history().cloned();
        }
        self.builder = Some(b);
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
