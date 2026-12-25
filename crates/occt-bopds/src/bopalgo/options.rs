//! Port of `BOPAlgo_Options.{hxx,cxx}` and alert types from `BOPAlgo_Alerts.hxx` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::sync::atomic::{AtomicBool, Ordering};

use occt_gp::precision;

/// On by default, unlike in OCCT: the result is the same either way. `occt_parallel::set_threads` sets the thread count.
static GLOBAL_RUN_PARALLEL: AtomicBool = AtomicBool::new(true);

/// Error and warning alert kinds emitted by `BOPAlgo_PaveFiller` (`BOPAlgo_Alerts.hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AlertKind {
    UserBreak,
    TooFewArguments,
    NullInputShapes,
    IntersectionFailed,
    IntersectionOfPairOfShapesFailed,
    BuildingPCurveFailed,
    TooSmallEdge,
    NotSplittableEdge,
    BadPositioning,
    PostTreatFF,
    SelfInterferingShape,
    AcquiredSelfIntersection,
    /// occt-rs: a section edge ends inside both of its faces (no OCCT counterpart).
    SectionEndsInsideFaces,
}

impl AlertKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            AlertKind::UserBreak => "BOPAlgo_AlertUserBreak",
            AlertKind::TooFewArguments => "BOPAlgo_AlertTooFewArguments",
            AlertKind::NullInputShapes => "BOPAlgo_AlertNullInputShapes",
            AlertKind::IntersectionFailed => "BOPAlgo_AlertIntersectionFailed",
            AlertKind::IntersectionOfPairOfShapesFailed => {
                "BOPAlgo_AlertIntersectionOfPairOfShapesFailed"
            }
            AlertKind::BuildingPCurveFailed => "BOPAlgo_AlertBuildingPCurveFailed",
            AlertKind::TooSmallEdge => "BOPAlgo_AlertTooSmallEdge",
            AlertKind::NotSplittableEdge => "BOPAlgo_AlertNotSplittableEdge",
            AlertKind::BadPositioning => "BOPAlgo_AlertBadPositioning",
            AlertKind::PostTreatFF => "BOPAlgo_AlertPostTreatFF",
            AlertKind::SelfInterferingShape => "BOPAlgo_AlertSelfInterferingShape",
            AlertKind::AcquiredSelfIntersection => "BOPAlgo_AlertAcquiredSelfIntersection",
            AlertKind::SectionEndsInsideFaces => "OCCTRS_AlertSectionEndsInsideFaces",
        }
    }
}

/// Collected fail/warning alerts (`Message_Report` subset).
#[derive(Debug, Clone, Default)]
pub struct Report {
    errors: Vec<AlertKind>,
    warnings: Vec<AlertKind>,
}

impl Report {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.errors.clear();
        self.warnings.clear();
    }

    pub fn clear_errors(&mut self) {
        self.errors.clear();
    }

    pub fn clear_warnings(&mut self) {
        self.warnings.clear();
    }

    pub fn add_error(&mut self, alert: AlertKind) {
        self.errors.push(alert);
    }

    pub fn add_warning(&mut self, alert: AlertKind) {
        self.warnings.push(alert);
    }

    pub fn has_errors(&self) -> bool {
        !self.errors.is_empty()
    }

    pub fn has_error(&self, alert: AlertKind) -> bool {
        self.errors.contains(&alert)
    }

    pub fn has_warnings(&self) -> bool {
        !self.warnings.is_empty()
    }

    pub fn has_warning(&self, alert: AlertKind) -> bool {
        self.warnings.contains(&alert)
    }

    pub fn errors(&self) -> &[AlertKind] {
        &self.errors
    }

    pub fn warnings(&self) -> &[AlertKind] {
        &self.warnings
    }
}

/// Common options for Boolean component algorithms (`BOPAlgo_Options`).
#[derive(Debug, Clone)]
pub struct Options {
    report: Report,
    run_parallel: bool,
    fuzzy_value: f64,
    use_obb: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self::new()
    }
}

impl Options {
    pub fn new() -> Self {
        Self {
            report: Report::new(),
            run_parallel: Self::get_parallel_mode(),
            fuzzy_value: precision::confusion(),
            use_obb: false,
        }
    }

    pub fn clear(&mut self) {
        self.report.clear();
    }

    pub fn add_error(&mut self, alert: AlertKind) {
        self.report.add_error(alert);
    }

    pub fn add_warning(&mut self, alert: AlertKind) {
        self.report.add_warning(alert);
    }

    pub fn has_errors(&self) -> bool {
        self.report.has_errors()
    }

    pub fn has_error(&self, alert: AlertKind) -> bool {
        self.report.has_error(alert)
    }

    pub fn has_warnings(&self) -> bool {
        self.report.has_warnings()
    }

    pub fn has_warning(&self, alert: AlertKind) -> bool {
        self.report.has_warning(alert)
    }

    pub fn report(&self) -> &Report {
        &self.report
    }

    pub fn report_mut(&mut self) -> &mut Report {
        &mut self.report
    }

    pub fn clear_warnings(&mut self) {
        self.report.clear_warnings();
    }

    pub fn get_parallel_mode() -> bool {
        GLOBAL_RUN_PARALLEL.load(Ordering::Relaxed)
    }

    pub fn set_parallel_mode(new_mode: bool) {
        GLOBAL_RUN_PARALLEL.store(new_mode, Ordering::Relaxed);
    }

    #[inline]
    pub fn set_run_parallel(&mut self, flag: bool) {
        self.run_parallel = flag;
    }

    #[inline]
    pub fn run_parallel(&self) -> bool {
        self.run_parallel
    }

    #[inline]
    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.fuzzy_value = fuzz.max(precision::confusion());
    }

    #[inline]
    pub fn fuzzy_value(&self) -> f64 {
        self.fuzzy_value
    }

    #[inline]
    pub fn set_use_obb(&mut self, use_obb: bool) {
        self.use_obb = use_obb;
    }

    #[inline]
    pub fn use_obb(&self) -> bool {
        self.use_obb
    }
}
