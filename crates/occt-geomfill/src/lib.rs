//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKGeomAlgo/{Law, AppBlend, GeomFill}`.
//!
//! Keeps OCCT's operation order, branches, tolerances, and iteration limits for
//! bit-for-bit agreement with OCCT 8.0.2.

#![allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    clippy::many_single_char_names,
    clippy::explicit_counter_loop,
    clippy::manual_memcpy,
    clippy::type_complexity,
    clippy::needless_late_init,
    clippy::collapsible_else_if,
    clippy::neg_cmp_op_on_partial_ord
)]

pub mod app_blend;
pub mod bezier_curves;
pub mod bspline_curves;
pub mod error;
pub mod filling;
pub(crate) mod geom_convert_approx;
pub mod law;
pub mod pipe;
pub mod location;
pub(crate) mod plib;
pub mod profiler;
pub mod section;
pub mod sweep;
pub(crate) mod sweep_approx;
pub mod trihedron;

pub use error::{Error, Result};
