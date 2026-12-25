//! Port of OCCT 8.0.2's curve-projection approximations and the conversions that build on them (TKGeomBase,
//! TKGeomAlgo): AppCont_LeastSquare and Approx_ComputeCLine (Approx_FitAndDivide / FitAndDivide2d),
//! ProjLib_ComputeApprox, ProjLib_ComputeApproxOnPolarSurface, ProjLib_CompProjectedCurve, ProjLib_ProjectOnSurface,
//! the approximation branches of ProjLib_ProjectedCurve and ProjLib_ProjectOnPlane, GeomProjLib,
//! GeomLib_CheckCurveOnSurface, Geom(2d)Convert C0 -> C1 conversion and ApproxCurve/ApproxSurface,
//! Approx_CurvlinFunc and Approx_CurvilinearParameter. See docs/occt-projapprox.md.
//!
//! Every routine keeps OCCT's operation order, branches and iteration tests, so results (segment cuts, degrees,
//! evaluation counts) match OCCT bit for bit. OCCT exceptions become `Err(Error)` under the same conditions.

#![allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    clippy::many_single_char_names,
    clippy::explicit_counter_loop,
    clippy::manual_memcpy,
    clippy::type_complexity,
    clippy::needless_late_init,
    clippy::collapsible_else_if
)]

pub mod error;
pub mod app_cont;
pub mod compute_cline;
pub mod curve;
pub mod compute_approx;
pub mod projected_curve;
pub mod project_on_plane;
pub mod geom_proj_lib;
pub mod polar;
pub mod prj_resolve;
pub mod project_on_surface;
pub mod hcomp;
pub mod check_curve_on_surface;
pub mod geom2d_convert_approx;
pub mod curvlin;
pub mod brep_convert;

pub use error::{Error, Result};
