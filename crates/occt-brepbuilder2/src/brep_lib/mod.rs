//! BRepLib (TKTopAlgo/BRepLib/BRepLib.cxx): SameParameter, SameRange, BuildCurve(s)3d, UpdateEdgeTol(erance),
//! EncodeRegularity, OrientClosedSolid. CheckSameRange is occt-brepbuilder's.

pub mod curves;
pub mod regularity;
pub mod same_parameter;

pub use curves::{build_curve3d, build_curves3d, same_range, update_edge_tol, update_edge_tolerance};
pub use occt_brepbuilder::brep_lib::check_same_range;
pub use same_parameter::{same_parameter_edge, same_parameter_edge_ext, same_parameter_shape};
pub use regularity::{continuity_of_faces, encode_regularity, encode_regularity_edge, encode_regularity_list, orient_closed_solid};
