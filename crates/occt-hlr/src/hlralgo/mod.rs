// Copyright (c) 1995-1999 Matra Datavision
// Copyright (c) 1999-2014 OPEN CASCADE SAS
//
// Port of OCCT 8.0.2 TKHLR/HLRAlgo and TKHLR/Intrv.

pub mod blocks;
pub mod edge_status;
pub mod interference;
pub mod intrv;
pub mod minmax;
pub mod poly_algo;
pub mod poly_data;
pub mod poly_internal;
pub mod projector;

pub use blocks::{EdgesBlock, WiresBlock};
pub use edge_status::{EdgeIterator, EdgeStatus};
pub use interference::{Coincidence, Interference, InterferenceList, Intersection};
pub use intrv::{Interval, Intervals, IntrvPosition};
pub use minmax::{add_min_max, decode_min_max, encode_min_max, enlarge_min_max, init_min_max, size_box, update_min_max, MinMaxIndices};
pub use poly_algo::PolyAlgo;
pub use poly_data::{
    BiPoint, BiPointIndices, BiPointPoints, FaceIndices, PolyData, PolyHidingData, PolyHidingPlane,
    PolyHidingTriangleIndices, PolyMask, PolyShellData, ShellIndices, Triangle, TriangleData,
};
pub use poly_internal::{NodeData, NodeIndices, PolyInternalData, PolyInternalNode, PolyInternalSegment};
pub use projector::Projector;
