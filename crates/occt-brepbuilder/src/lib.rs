//! Port of OCCT 8.0.2's shape construction layer (TKTopAlgo BRepLib / BRepBuilderAPI) and BRepTools helpers:
//! vertices, edges (3D and on surfaces), 2D edges, polygons, wires, faces, shells and solids, with OCCT's error
//! enums, plus BRepLib's tolerance and range utilities. See docs/occt-brepbuilder.md.

pub mod brep_lib;
pub mod error;
pub mod make_edge;
pub mod make_face;
pub mod make_polygon;
pub mod make_solid;
pub mod make_wire;
pub mod precision;
pub mod tools;
pub mod transform;
pub(crate) mod validate;

pub use error::{Error, Result};
pub use make_edge::{EdgeError, MakeEdge, MakeVertex};
pub use make_face::{FaceError, MakeFace};
pub use make_polygon::MakePolygon;
pub use make_solid::MakeSolid;
pub use make_wire::{MakeWire, WireError};
pub use precision::{precision, set_precision};
/// BRepTools::Write (format 3), byte for byte: the port in occt-shapediff, re-exported here.
pub use occt_shapediff::brep_write;
