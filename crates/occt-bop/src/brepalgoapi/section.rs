//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BRepAlgoAPI/BRepAlgoAPI_Section.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_bopds::{PaveFiller, SectionAttribute};
use occt_topo::Shape;

use crate::bopalgo::Section as AlgoSection;
use crate::brepalgoapi::algo::{AlgoState, Built};
use crate::error::{BopAlertKind, BopReport};
use crate::history::History;

/// Section curve/vertex intersection API wrapper (`BRepAlgoAPI_Section`).
pub struct SectionApi {
    algo: AlgoState,
    arguments: Vec<Shape>,
    tools: Vec<Shape>,
    attr: SectionAttribute,
    fill_history: bool,
    history: Option<History>,
    /// With the options that the result depends on.
    built: Option<Built<(SectionAttribute, bool, f64)>>,
}

impl SectionApi {
    pub fn new(s1: Shape, s2: Shape, perform_now: bool) -> Self {
        let mut me = Self {
            algo: AlgoState::new(),
            arguments: vec![s1],
            tools: vec![s2],
            attr: SectionAttribute::default(),
            fill_history: true,
            history: None,
            built: None,
        };
        if perform_now {
            me.build();
        }
        me
    }

    pub fn set_approximation(&mut self, flag: bool) {
        self.attr.approximation = flag;
    }

    pub fn set_compute_pcurve_on1(&mut self, flag: bool) {
        self.attr.pcurve_on_s1 = flag;
    }

    pub fn set_compute_pcurve_on2(&mut self, flag: bool) {
        self.attr.pcurve_on_s2 = flag;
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

    /// Runs the operation, unless the last `build` already ran it for these same shapes and options, as
    /// `BooleanOperation::build` does.
    pub fn build(&mut self) {
        let options = (self.attr, self.fill_history, self.algo.fuzzy_value);
        if self.built.as_ref().is_some_and(|b| b.holds(&self.arguments, &self.tools, &options, &self.algo.shape)) {
            return;
        }
        self.built = None;
        self.run();
        self.built = Some(Built::from(&self.arguments, &self.tools, options));
    }

    fn run(&mut self) {
        self.algo.clear();
        self.history = None;
        let mut args = self.arguments.clone();
        args.extend(self.tools.iter().cloned());

        let mut pf = PaveFiller::new();
        pf.set_arguments(args.clone());
        pf.set_run_parallel(self.algo.run_parallel);
        pf.set_fuzzy_value(self.algo.fuzzy_value);
        pf.set_section_attribute(self.attr);
        pf.perform();
        if pf.has_errors() {
            self.algo.report.add_error(BopAlertKind::IntersectionFailed);
            return;
        }

        let mut sec = AlgoSection::new();
        sec.set_arguments(args);
        sec.set_run_parallel(self.algo.run_parallel);
        sec.set_to_fill_history(self.fill_history);
        sec.perform_with_filler(pf);
        self.algo.report.merge(sec.report());
        if sec.has_errors() {
            return;
        }
        self.algo.is_done = true;
        self.algo.shape = sec.shape().clone();
        if self.fill_history {
            self.history = sec.history().cloned();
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
