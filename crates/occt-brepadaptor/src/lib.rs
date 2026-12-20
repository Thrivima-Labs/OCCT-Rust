//! Port of the OCCT 8.0.2 curve and surface adaptors that topology algorithms use:
//!
//! - Adaptor2d_Curve2d (as the enum [`Curve2dAdaptor`]) and Adaptor2d_Line2d;
//! - Adaptor3d_Curve (enum [`CurveAdaptor`]), Adaptor3d_Surface (enum [`SurfaceAdaptor`]);
//! - Adaptor3d_CurveOnSurface ([`CurveOnSurface`]) with Adaptor3d_InterFunc;
//! - GeomAdaptor_TransformedCurve / _TransformedSurface, GeomAdaptor_SurfaceOfLinearExtrusion /
//!   _SurfaceOfRevolution;
//! - BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface, BRepAdaptor_CompCurve, and
//!   BRepTools_WireExplorer which the compound curve walks wires with.
//!
//! OCCT's adaptor classes form a closed hierarchy used through handles; here each abstract class is an enum over
//! the concrete adaptors (see docs/occt-brepadaptor.md).

// OCCT's negated comparisons are kept for their NaN behaviour; More/Next/Current mirror OCCT's explorers.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::should_implement_trait)]

pub mod adaptor2d;
pub mod brep;
pub mod comp_curve;
pub mod curve;
pub mod curve_on_surface;
pub mod error;
pub mod surface;
pub mod wire_explorer;

pub use adaptor2d::{Curve2dAdaptor, Line2dAdaptor};
pub use brep::{BRepAdaptorCurve, BRepAdaptorCurve2d, BRepAdaptorSurface};
pub use comp_curve::CompCurve;
pub use curve::{CurveAdaptor, TransformedCurve};
pub use curve_on_surface::CurveOnSurface;
pub use error::{Error, Result};
pub use surface::{SurfaceAdaptor, SurfaceOfLinearExtrusionAdaptor, SurfaceOfRevolutionAdaptor, TransformedSurface};
pub use wire_explorer::WireExplorer;
