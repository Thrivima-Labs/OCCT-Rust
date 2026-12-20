//! Port of OCCT 8.0.2 Convert (FoundationClasses/TKMath/Convert), GeomConvert and Geom2dConvert
//! (ModelingData/TKGeomBase): exact B-spline forms of conics and elementary surfaces, composite Bezier and
//! polynomial curves to B-splines, and the Geom-level conversion, splitting and concatenation tools.
//!
//! Arithmetic follows OCCT's operation order, and libm calls follow what OCCT's binary calls (glibc `sincos`
//! where GCC merged `sin` and `cos` of one argument, lone `sin`/`cos` otherwise, compile-time folded constants
//! where GCC folded them), so results are bit-identical with OCCT 8.0.2 (docs/occt-convert.md).
//!
//! Errors are `occt_geom::Error` (OCCT's exception kinds), raised under OCCT's conditions.

#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::explicit_counter_loop, clippy::manual_memcpy)]

pub mod conic;
pub mod elementary;
pub mod comp_bezier;
pub mod comp_polynomial;
pub mod grid_polynomial;
pub mod geom_convert;
pub mod geom2d_convert;
pub mod comp_bezier_surfaces;
mod trig;

pub use conic::{ConicToBSplineCurve, ParameterisationType};
pub use elementary::ElementarySurfaceToBSplineSurface;
pub use occt_geom::{Error, Result};
