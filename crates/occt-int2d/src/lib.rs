//! Port of OCCT 8.0.2 2D curve/curve intersection (ModelingAlgorithms/TKGeomAlgo): IntRes2d, IntCurve,
//! IntImpParGen, Geom2dInt and Geom2dAPI_InterCurveCurve.
//!
//! The arithmetic follows OCCT's operation order so that points, parameters and transitions match OCCT bit for
//! bit (see docs/occt-int2d.md for the measured agreement). OCCT exceptions are `Err(Error)`.

pub mod error;
pub mod intres2d;
mod tool;
mod all_roots;
pub mod pconic;
pub mod imp_par;
pub mod conic_conic;
mod conic_conic1;
mod conic_conic2;
pub mod curve_tool;
pub mod ginter;
mod poly_poly;

pub use conic_conic::IntConicConic;
pub use error::{Error, Result};
pub use ginter::{Conic2d, GInter, IntConicCurve, InterCurveCurve};
pub use imp_par::ImpParIntersector;
pub use intres2d::{Domain, Intersection, IntersectionPoint, IntersectionSegment, Position, Situation, Transition, TypeTrans};
