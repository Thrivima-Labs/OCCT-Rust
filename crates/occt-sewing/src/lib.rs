//! Port of OCCT 8.0.2 sewing: BRepBuilderAPI_Sewing (with its BRepBuilderAPI_VertexInspector and
//! BRepBuilderAPI_BndBoxTreeSelector), BRepTools_Quilt and NCollection_CellFilter.
//!
//! See docs/occt-sewing.md for the design, the measured agreement with OCCT and what is not ported.
#![allow(
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::collapsible_else_if,
    clippy::neg_cmp_op_on_partial_ord
)]

pub mod cell_filter;
pub mod error;
pub mod quilt;
pub mod sewing;

pub use error::{Error, Result};
pub use quilt::Quilt;
pub use sewing::Sewing;
