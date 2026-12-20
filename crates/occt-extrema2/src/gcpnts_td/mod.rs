//! GCPnts_TangentialDeflection (GCPnts_TangentialDeflection.cxx/.pxx, GCPnts_DistFunction) with the curve
//! interface of GCPnts_TCurveTypes.hxx and the math_PSO fallback it uses: a private copy of occt-brepbuilder2's
//! `gcpnts` modules `tangential`, `curve` and `pso` (commit 753f9b4), for Extrema_Curve2dTool::DeflCurvIntervals.
//! occt-extrema2 cannot depend on occt-brepbuilder2 while that crate is being built; the copies should merge when
//! GCPnts moves to a lower crate (STATUS.md, layering cleanup). Changes: the PSO borders multiply by the reciprocal
//! as math_Vector::Divided does.
#![allow(dead_code)]

pub mod curve;
pub mod pso;
pub mod tangential;

pub use curve::{GcCurve, PolyFacts};
pub use tangential::TangentialDeflection;
