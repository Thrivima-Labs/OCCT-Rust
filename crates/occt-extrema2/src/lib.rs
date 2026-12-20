//! Port of the rest of OCCT 8.0.2 Extrema (ModelingData/TKGeomBase/Extrema) on top of occt-extrema: point/surface
//! extrema on every surface kind (Extrema_GenExtPS, GenLocateExtPS, ExtPExtS, ExtPRevS and the full Extrema_ExtPS /
//! GeomAPI_ProjectPointOnSurf dispatcher), with the OCCT 8 grid evaluators they sample through (GeomGridEval).
//!
//! Every algorithm keeps OCCT's operation order, sampling and solver iterations, so solution counts, order and
//! values agree with OCCT bit for bit where measured (docs/occt-extrema2.md). OCCT exceptions are `Err(Error)`;
//! branches that need code not ported yet return `Err(Error::NotImplemented)`.

// OCCT's negated comparisons are kept for their NaN behaviour; loops mirror OCCT's 1-based ones.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop, clippy::too_many_arguments)]

pub mod bnd_surface;
pub mod brep_bnd;
pub mod brep_extrema;
pub mod curve;
pub mod error;
pub mod ext_cc;
pub mod ext_cc2d;
pub mod ext_cs;
pub mod ext_elc;
pub mod ext_elc2d;
pub mod ext_elcs;
pub(crate) mod pso;
pub mod ext_pc2d;
pub mod extrema2d;
pub mod locate_ext_pc;
pub mod ext_ps;
pub mod ext_ss;
pub mod func_ps;
pub mod gcpnts;
#[doc(hidden)]
pub mod gcpnts_td;
pub mod gen_ext_cc;
pub mod gen_ext_ps;
pub mod gen_ext_cs;
pub mod glob_opt_min;
pub mod gen_locate_ext_ps;
pub mod grid_eval;
pub mod int_cs;
pub mod pon;
pub mod ubtree;
mod util;

pub use error::{Error, Result};
