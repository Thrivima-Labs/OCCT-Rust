//! Port of `ShapeUpgrade_Tool.{hxx,lxx,cxx}`.
//!
//! Root tool providing `ShapeBuild_ReShape` context, basic precision, and
//! minimal/maximal tolerance bounds.

use occt_gp::precision;
use occt_shapeanalysis::shape_build::ShapeBuildReShape;

/// Mirrors `ShapeUpgrade_Tool`.
#[derive(Clone)]
pub struct ShapeUpgradeTool {
    context: Option<ShapeBuildReShape>,
    precision: f64,
    min_tol: f64,
    max_tol: f64,
}

impl std::fmt::Debug for ShapeUpgradeTool {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ShapeUpgradeTool")
            .field("has_context", &self.context.is_some())
            .field("precision", &self.precision)
            .field("min_tol", &self.min_tol)
            .field("max_tol", &self.max_tol)
            .finish()
    }
}

impl Default for ShapeUpgradeTool {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeUpgradeTool {
    /// Empty constructor (`ShapeUpgrade_Tool()`).
    pub fn new() -> Self {
        let p = precision::confusion();
        Self {
            context: None,
            precision: p,
            min_tol: p,
            max_tol: 1.0,
        }
    }

    /// Copy all fields from another tool (`ShapeUpgrade_Tool::Set`).
    pub fn set(&mut self, tool: &ShapeUpgradeTool) {
        self.context = tool.context.clone();
        self.precision = tool.precision;
        self.min_tol = tool.min_tol;
        self.max_tol = tool.max_tol;
    }

    /// Sets the `ShapeBuild_ReShape` context.
    pub fn set_context(&mut self, context: Option<ShapeBuildReShape>) {
        self.context = context;
    }

    /// Returns a reference to the context, if set.
    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.context.as_ref()
    }

    /// Returns a mutable reference to the context, if set.
    pub fn context_mut(&mut self) -> Option<&mut ShapeBuildReShape> {
        self.context.as_mut()
    }

    /// Ensures a context exists and returns a mutable reference to it.
    pub fn ensure_context(&mut self) -> &mut ShapeBuildReShape {
        self.context.get_or_insert_with(ShapeBuildReShape::new)
    }

    /// Takes the context out of the tool.
    pub fn take_context(&mut self) -> Option<ShapeBuildReShape> {
        self.context.take()
    }

    /// Sets basic precision value, widening `[min_tol, max_tol]` if needed.
    pub fn set_precision(&mut self, preci: f64) {
        self.precision = preci;
        if self.max_tol < self.precision {
            self.max_tol = self.precision;
        }
        if self.min_tol > self.precision {
            self.min_tol = self.precision;
        }
    }

    /// Returns basic precision value.
    pub fn precision(&self) -> f64 {
        self.precision
    }

    /// Sets minimal allowed tolerance.
    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.min_tol = mintol;
    }

    /// Returns minimal allowed tolerance.
    pub fn min_tolerance(&self) -> f64 {
        self.min_tol
    }

    /// Sets maximal allowed tolerance.
    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.max_tol = maxtol;
    }

    /// Returns maximal allowed tolerance.
    pub fn max_tolerance(&self) -> f64 {
        self.max_tol
    }

    /// Returns tolerance limited by `max_tol` (`ShapeUpgrade_Tool::LimitTolerance`).
    ///
    /// Faithful quirk: OCCT comments "only maximal restriction implemented." and
    /// returns `std::min(myMaxTol, toler)` without clamping below by `myMinTol`.
    #[inline]
    pub fn limit_tolerance(&self, toler: f64) -> f64 {
        self.max_tol.min(toler)
    }
}
