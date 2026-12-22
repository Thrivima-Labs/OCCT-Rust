//! GCPnts_TangentialDeflection (GCPnts_TangentialDeflection.cxx/.pxx, GCPnts_DistFunction) and the math_PSO
//! fallback it uses, over [`crate::curve_tool::CurveTool`], for `Extrema_CurveTool::DeflCurvIntervals`.
#![allow(
    dead_code,
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::too_many_arguments
)]

pub mod pso;
pub mod tangential;

pub use tangential::TangentialDeflection;
