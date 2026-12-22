//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BRepAlgoAPI/BRepAlgoAPI_Defeaturing.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_topo::Shape;

use crate::bopalgo::RemoveFeatures;
use crate::brepalgoapi::algo::AlgoState;
use crate::error::BopReport;
use crate::history::History;

/// High-level API wrapper for removing features (holes, bosses, rounds, bevels,
/// grooves, slots, flats, etc.) from solids (`BRepAlgoAPI_Defeaturing`).
pub struct Defeaturing {
    algo: AlgoState,
    input_shape: Shape,
    faces_to_remove: Vec<Shape>,
    fill_history: bool,
    history: Option<History>,
}

impl Default for Defeaturing {
    fn default() -> Self {
        Self::new()
    }
}

impl Defeaturing {
    /// Creates an empty `Defeaturing` operator.
    pub fn new() -> Self {
        Self {
            algo: AlgoState::new(),
            input_shape: Shape::default(),
            faces_to_remove: Vec::new(),
            fill_history: true,
            history: None,
        }
    }

    /// Sets the input shape to be defeatured.
    pub fn set_shape(&mut self, shape: Shape) {
        self.input_shape = shape;
    }

    /// Returns the input shape.
    pub fn input_shape(&self) -> &Shape {
        &self.input_shape
    }

    /// Adds a face (or compound/shell of faces) to remove.
    pub fn add_face_to_remove(&mut self, face: impl Into<Shape>) {
        self.faces_to_remove.push(face.into());
    }

    /// Adds multiple faces to remove.
    pub fn add_faces_to_remove<I, S>(&mut self, faces: I)
    where
        I: IntoIterator<Item = S>,
        S: Into<Shape>,
    {
        for f in faces {
            self.faces_to_remove.push(f.into());
        }
    }

    /// Returns the list of faces registered for removal.
    pub fn faces_to_remove(&self) -> &[Shape] {
        &self.faces_to_remove
    }

    /// Enables or disables parallel execution.
    pub fn set_run_parallel(&mut self, flag: bool) {
        self.algo.run_parallel = flag;
    }

    /// Returns whether parallel execution is enabled.
    pub fn run_parallel(&self) -> bool {
        self.algo.run_parallel
    }

    /// Sets the fuzzy tolerance value.
    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.algo.fuzzy_value = fuzz.max(0.0);
    }

    /// Returns the fuzzy tolerance value.
    pub fn fuzzy_value(&self) -> f64 {
        self.algo.fuzzy_value
    }

    /// Enables or disables OBB usage during intersection.
    pub fn set_use_obb(&mut self, use_obb: bool) {
        self.algo.use_obb = use_obb;
    }

    /// Enables or disables history tracking (`BRepAlgoAPI_Defeaturing::TrackHistory`).
    pub fn track_history(&mut self, flag: bool) {
        self.fill_history = flag;
    }

    /// Alias for `track_history` matching `BuilderAlgo::set_to_fill_history`.
    pub fn set_to_fill_history(&mut self, flag: bool) {
        self.fill_history = flag;
    }

    /// Returns whether history tracking is enabled.
    pub fn has_history(&self) -> bool {
        self.fill_history
    }

    /// Runs the defeaturing algorithm (`BRepAlgoAPI_Defeaturing::Build`).
    pub fn build(&mut self) {
        self.algo.clear();
        self.history = None;

        let mut rf = RemoveFeatures::new();
        rf.set_shape(self.input_shape.clone());
        rf.add_faces_to_remove(self.faces_to_remove.iter().cloned());
        rf.set_run_parallel(self.algo.run_parallel);
        rf.set_fuzzy_value(self.algo.fuzzy_value);
        rf.set_use_obb(self.algo.use_obb);
        rf.set_to_fill_history(self.fill_history);
        rf.perform();

        self.algo.report.merge(rf.report());
        if rf.has_errors() {
            return;
        }
        self.algo.is_done = true;
        self.algo.shape = rf.shape().clone();
        if self.fill_history {
            self.history = rf.history().cloned();
        }
    }

    /// Returns `true` if `build()` succeeded without errors.
    pub fn is_done(&self) -> bool {
        self.algo.is_done
    }

    /// Returns the defeatured result shape.
    pub fn shape(&self) -> &Shape {
        &self.algo.shape
    }

    /// Returns the diagnostic report.
    pub fn report(&self) -> &BopReport {
        &self.algo.report
    }

    /// Returns `true` if any error occurred.
    pub fn has_errors(&self) -> bool {
        self.algo.report.has_errors()
    }

    /// Returns `true` if any warning occurred.
    pub fn has_warnings(&self) -> bool {
        self.algo.report.has_warnings()
    }

    /// Returns result sub-shapes modified from input sub-shape `s`.
    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.history
            .as_ref()
            .map(|h| h.modified(s))
            .unwrap_or(&[])
    }

    /// Returns result sub-shapes generated from input sub-shape `s`.
    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.history
            .as_ref()
            .map(|h| h.generated(s))
            .unwrap_or(&[])
    }

    /// Returns `true` if input sub-shape `s` was deleted.
    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.history
            .as_ref()
            .is_some_and(|h| h.is_removed(s))
    }

    /// Returns `true` if any input shape was modified.
    pub fn has_modified(&self) -> bool {
        self.history.as_ref().is_some_and(History::has_modified)
    }

    /// Returns `true` if any input shape was generated.
    pub fn has_generated(&self) -> bool {
        self.history.as_ref().is_some_and(History::has_generated)
    }

    /// Returns `true` if any input shape was deleted.
    pub fn has_deleted(&self) -> bool {
        self.history.as_ref().is_some_and(History::has_removed)
    }

    /// Returns the collected topological `History`, if enabled.
    pub fn history(&self) -> Option<&History> {
        self.history.as_ref()
    }
}
