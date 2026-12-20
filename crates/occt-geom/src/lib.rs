//! Port of OCCT 8.0.2 Geom and Geom2d (ModelingData/TKG3d/Geom, TKG2d/Geom2d): parametric curves and surfaces.
//!
//! Design (docs/occt-geom.md): OCCT's handle-based class hierarchy becomes
//! - a trait per abstract class ([`GeomCurve`] = Geom_Curve, [`GeomSurface`] = Geom_Surface,
//!   [`geom2d::GeomCurve2d`] = Geom2d_Curve), implemented by each concrete type (`Line`, `Circle`, `BSplineCurve`,
//!   ...) so generic code can call a concrete kind with static dispatch, and
//! - a closed enum per abstract class ([`Curve`], [`Surface`], [`geom2d::Curve2d`]) that stores any kind and
//!   dispatches by `match` (no vtable, exhaustive, inlinable). Wrappers (trimmed, offset, extrusion, revolution)
//!   hold their basis as `Arc<Curve>` / `Arc<Surface>`, and the topology shares geometry as `Arc<...>` like OCCT
//!   shares `Handle(Geom_...)`. Mutation is copy-on-write through `Arc::make_mut`.
//!
//! Arithmetic follows OCCT's operation order so results are bit-identical with OCCT 8.0.2 (see the doc for the
//! measured agreement). OCCT exceptions are `Err(Error)` under OCCT's conditions.

pub mod error;
pub mod types;
mod util;
pub mod curve;
pub mod surface;
pub mod line;
pub mod conic;
pub mod trimmed_curve;
pub mod elementary;
pub mod bspline_curve;
pub mod bezier_curve;
pub mod offset_curve;
pub mod bspline_surface;
pub mod bezier_surface;
pub mod rect_trimmed_surface;
pub mod offset_surface;
pub mod extrusion;
pub mod revolution;
pub mod geom2d;
pub mod adaptor;
pub mod adaptor2d;
pub mod adaptor_surface;

pub use conic::{Circle, Ellipse, Hyperbola, Parabola};
pub use curve::{Curve, GeomCurve, HCurve};
pub use elementary::{ConicalSurface, CylindricalSurface, Plane, SphericalSurface, ToroidalSurface};
pub use error::{Error, Result};
pub use line::Line;
pub use adaptor::{CurveType, GeomAdaptorCurve};
pub use adaptor_surface::{GeomAdaptorSurface, SurfaceType};
pub use adaptor2d::Geom2dAdaptorCurve;
pub use bezier_curve::BezierCurve;
pub use bezier_surface::BezierSurface;
pub use bspline_curve::BSplineCurve;
pub use bspline_surface::BSplineSurface;
pub use extrusion::SurfaceOfLinearExtrusion;
pub use offset_curve::OffsetCurve;
pub use offset_surface::OffsetSurface;
pub use rect_trimmed_surface::RectangularTrimmedSurface;
pub use revolution::SurfaceOfRevolution;
pub use surface::{GeomSurface, HSurface, Surface};
pub use trimmed_curve::TrimmedCurve;
pub use types::{Curve2dD1, Curve2dD2, Curve2dD3, CurveD1, CurveD2, CurveD3, Shape, SurfD1, SurfD2, SurfD3};
pub use util::remainder;
