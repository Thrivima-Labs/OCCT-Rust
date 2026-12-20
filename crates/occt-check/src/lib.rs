//! Port of OCCT 8.0.2 BRepCheck (ModelingAlgorithms/TKTopAlgo/BRepCheck): the shape validity analyzer.
//!
//! [`Analyzer`] builds one result per sub-shape (vertex, edge, wire, face, shell, solid), runs each one's
//! context-free checks (`Minimum`) and then the checks in context (`InContext`: an edge on its faces, a wire in its
//! face, a shell in its solid...), and answers `IsValid` exactly as BRepCheck_Analyzer does. Every status OCCT
//! reports is a [`Status`]; the per-shape status lists come out equal to OCCT's, and the floating values on the way
//! (edge deviations, vertex/edge tolerances) bit-identical. See docs/occt-check.md.

#![allow(clippy::if_same_then_else, clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop, clippy::derivable_impls)]

pub mod analyzer;
pub mod edge;
pub mod error;
pub mod face;
pub mod locate_ext_pc;
pub mod result;
pub mod shell;
pub mod solid;
pub mod status;
mod tool;
pub mod validate_edge;
pub mod vertex;
pub mod wire;

pub use analyzer::{Analyzer, CheckResult};
pub use edge::EdgeCheck;
pub use error::{Error, Result};
pub use face::FaceCheck;
pub use result::{ResultBase, StatusMap};
pub use shell::ShellCheck;
pub use solid::SolidCheck;
pub use status::Status;
pub use vertex::VertexCheck;
pub use wire::WireCheck;
