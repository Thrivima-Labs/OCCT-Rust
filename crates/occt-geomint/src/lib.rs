//! Port of OCCT 8.0.2 intersection-line approximation (card T6b): ApproxInt (KnotTools, SvSurfaces, MultiLine,
//! Approx), GeomInt (WLApprox, LineConstructor, LineTool, ParameterAndOrientation, IntSS, AdjustPeriodic) and
//! GeomAPI_IntSS, on top of occt-intss (IntPatch_Intersection) and occt-approx (AppDef/Approx generics).
//!
//! See docs/occt-geomint.md for the file map, how bit-identity is kept and the measured agreement with OCCT.

pub mod error;
pub mod plib;
pub mod sv_surfaces;
pub mod multi_line;
pub mod knot_tools;
pub mod wl_approx;
pub mod geom_int;
pub mod check_bspline;
pub mod line_constructor;
pub mod line_tool;
pub mod int_ss;
pub mod geom_api_int_ss;

pub use error::{Error, Result};
pub use geom_api_int_ss::GeomApiIntSS;
pub use int_ss::IntSS;
pub use line_constructor::LineConstructor;
pub use wl_approx::WLApprox;
