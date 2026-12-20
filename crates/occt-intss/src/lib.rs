//! Port of OCCT 8.0.2 surface/surface intersection, the parts that need no approximation (card T6a):
//! IntSurf, the IntPatch data model and analytic (quadric/quadric) intersection, IntImp, IntWalk, IntPolyh,
//! IntStart and IntPatch_PrmPrmIntersection, with IntPatch_Intersection as a dispatcher. Branches that need line
//! approximation (GeomInt, ApproxInt, card T6b) return `Err(Error::NotImplemented)`.
//!
//! See docs/occt-intss.md for the file map, how bit-identity is kept and the measured agreement with OCCT.

// OCCT's negated comparisons are kept for their NaN behaviour; loops mirror OCCT's 1-based ones.
#![allow(
    clippy::neg_cmp_op_on_partial_ord,
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::collapsible_else_if,
    clippy::collapsible_if,
    clippy::type_complexity
)]

pub mod adaptor;
pub mod error;
pub mod intimp;
pub mod intpatch;
pub mod intpolyh;
pub mod intstart;
pub mod intsurf;
pub mod intwalk;

pub use error::{Error, Result};
