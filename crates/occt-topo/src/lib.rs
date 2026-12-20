//! Port of OCCT 8.0.2 topology (TKBRep, TopLoc from TKMath, TopAbs from TKG3d).
//!
//! See docs/occt-topo.md for the design (shared `Arc` TShapes with OCCT's identity semantics) and the measured
//! agreement with OCCT.

pub mod brep;
pub mod brep_tools;
pub mod error;
pub mod top_abs;
pub mod top_exp;
pub mod top_loc;
pub mod top_tools;
pub mod topods;

pub use error::{Error, Result};
pub use top_abs::{Orientation, ShapeEnum, State};
pub use top_exp::Explorer;
pub use top_loc::{Datum3D, Location};
pub use top_tools::{IndexedDataMapOfShape, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, MapOfShape};
pub use topods::{Builder, CompSolid, Compound, Edge, Face, Shape, Shell, Solid, TShape, Vertex, Wire};
