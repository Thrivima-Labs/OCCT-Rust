//! Port of OCCT 8.0.2 IntAna and IntAna2d (ModelingData/TKGeomBase): the analytic intersections that surface/surface
//! intersection and the Boolean operations start from.
//!
//! - [`QuadQuadGeo`] (IntAna_QuadQuadGeo): natural quadric pairs whose intersection is a conic, a line or a point.
//! - [`IntConicQuad`] (IntAna_IntConicQuad): a line or conic against a quadric or a plane.
//! - [`Int3Pln`] (IntAna_Int3Pln), [`IntLinTorus`] (IntAna_IntLinTorus), [`Quadric`] (IntAna_Quadric).
//! - [`IntQuadQuad`] (IntAna_IntQuadQuad) and [`Curve`] (IntAna_Curve): the general cylinder/cone - quadric curve.
//! - [`ana2d`] (IntAna2d): 2D lines, circles and conics in implicit (coefficient) form.
//!
//! OCCT's library is built with `No_Exception`: `Raise_if` checks vanish and only explicit `throw`s remain. The port
//! follows that build: geometry construction inside the algorithms never fails (degenerate input gives OCCT's NaN),
//! and the accessors return `Err` exactly where OCCT throws.

pub mod ana2d;
mod curve;
mod error;
mod int3pln;
mod int_conic_quad;
mod int_lin_torus;
mod int_quad_quad;
mod quad_quad_geo;
mod quadric;
pub(crate) mod util;

pub use curve::Curve;
pub use error::{Error, Result};
pub use int3pln::Int3Pln;
pub use int_conic_quad::IntConicQuad;
pub use int_lin_torus::IntLinTorus;
pub use int_quad_quad::IntQuadQuad;
pub use quad_quad_geo::{QuadQuadGeo, ResultType};
pub use quadric::Quadric;
