// Copyright (c) 1992-1999 Matra Datavision
// Copyright (c) 1999-2014 OPEN CASCADE SAS
//
// Port of OCCT 8.0.2 TKHLR/HLRBRep.

pub mod algo;
pub mod curve;
pub mod edge_builder;
pub mod edge_data;
pub mod poly_algo;
pub mod surface;
pub mod types;

pub use algo::{
    make_edge, make_edge3d, poly_hlr_angle_and_deflection, HlrAlgo, HlrData, HlrToShape, Hider,
    InternalAlgo, ShapeToHLR,
};
pub use curve::HlrCurve;
pub use edge_builder::{EdgeBuilder, EdgeFaceTransition, EdgeIList, EdgeInterferenceTool, VertexList};
pub use edge_data::{EdgeData, FaceData, FaceIterator};
pub use poly_algo::{HlrPolyAlgo, PolyHlrToShape, RawFacePoly, RawFreeEdge, RawPolyEdge, RawPolyShape};
pub use surface::HlrSurface;
pub use types::{
    AreaLimit, BiPnt2D, BiPoint, EdgeFaceTool, HlrEdge2d, HlrEdge2dKind, HlrResult, ShapeBounds,
    TypeOfResultingEdge,
};
