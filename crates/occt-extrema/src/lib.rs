//! Port of OCCT 8.0.2 Extrema (point-curve and point-surface extrema), ProjLib (projection of curves on planes and
//! elementary surfaces), GeomProjLib and GeomAPI_ProjectPoint* (ModelingData/TKGeomBase, ModelingAlgorithms/TKGeomAlgo).
//!
//! Bit-identical with OCCT 8.0.2 where measured (docs/occt-extrema.md): the closed forms keep OCCT's operation order,
//! and the iterative extrema run OCCT's sampling and math_FunctionRoots iterations (occt-math), so solution counts,
//! order and values agree. OCCT exceptions are `Err(Error)` under OCCT's conditions; branches of OCCT that need code
//! not ported yet (approximation, ...) return `Err(Error::NotImplemented)`.

pub mod error;
pub mod pon;
pub mod curve_tool;
mod gcpnts_td;
pub mod ext_pelc;
pub mod ext_pc;
pub mod ext_pels;
pub mod ext_ps;
pub mod geom_api;
pub mod geom_proj_lib;
pub mod proj_lib;

pub use curve_tool::CurveTool;
pub use error::{Error, Result};
pub use ext_pc::ExtPC;
pub use ext_pelc::ExtPElC;
pub use ext_pels::ExtPElS;
pub use ext_ps::{ExtPS, ProjectPointOnSurf};
pub use geom_api::ProjectPointOnCurve;
pub use pon::{POnCurv, POnSurf};
