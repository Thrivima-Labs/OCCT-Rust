//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/IntTools` (card T7a — Milestone 5a:
//! Booleans intersection foundation).
//!
//! See `docs/occt-inttools.md` for the file map, how bit-identity is kept, and measured
//! agreement with OCCT 8.0.2.

#![allow(
    clippy::neg_cmp_op_on_partial_ord,
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::collapsible_else_if,
    clippy::collapsible_if,
    clippy::type_complexity,
    clippy::many_single_char_names
)]

pub mod bean_face;
pub(crate) mod bnd_curve_helper;
pub(crate) mod coaxial;
pub(crate) mod parallel_extrusion;
pub mod common_prt;
pub mod context;
pub mod curve;
pub mod edge_edge;
pub mod edge_face;
pub mod error;
pub(crate) mod exact_section;
pub mod face_face;
pub mod fclass2d;
pub(crate) mod helpers;
pub mod int_tools;
pub mod marked_range_set;
pub mod pnt_on_face;
pub mod range;
pub mod range_sample;
pub mod root;
pub mod shrunk_range;
pub mod tools;
pub mod topol_tool;
pub mod wline_tool;

pub use bean_face::BeanFaceIntersector;
pub use common_prt::CommonPrt;
pub use context::Context;
pub use curve::Curve3d;
pub use edge_edge::EdgeEdge;
pub use edge_face::EdgeFace;
pub use error::{Error, Result};
pub use face_face::FaceFace;
pub use fclass2d::FClass2d;
pub use marked_range_set::MarkedRangeSet;
pub use pnt_on_face::{PntOn2Faces, PntOnFace};
pub use range::Range;
pub use range_sample::{
    CurveRangeLocalizeData, CurveRangeSample, SurfaceRangeLocalizeData, SurfaceRangeSample,
};
pub use root::Root;
pub use shrunk_range::ShrunkRange;
pub use tools::Tools;
pub use topol_tool::TopolTool;
pub use wline_tool::WLineTool;
