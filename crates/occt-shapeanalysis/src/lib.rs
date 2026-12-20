//! Port of OCCT 8.0.2 TKShHealing foundation packages:
//! - `ShapeExtend`: `Status`, `BasicMsgRegistrator`, `WireData`, `ComplexCurve`, `CompositeSurface`
//! - `ShapeBuild`: `Edge`, `Vertex`, `ReShape`
//! - `ShapeAnalysis`: static utilities, `Edge`, `Wire`, `WireOrder`, `Curve`, `Surface`,
//!   `ShapeTolerance`, `ShapeContents`, `FreeBounds`, `Shell`, `TransferParametersProj`.
//!
//! See `docs/occt-shapeanalysis.md` for ported files, agreement numbers, quirks and follow-ups.

#![allow(
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::too_many_arguments,
    clippy::int_plus_one,
    clippy::manual_clamp,
    clippy::collapsible_match,
    clippy::collapsible_else_if
)]

pub mod error;
pub mod shape_analysis;
pub mod shape_build;
pub mod shape_extend;

pub use error::{Error, Result};
