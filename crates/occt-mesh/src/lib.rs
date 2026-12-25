// Copyright (c) 1999-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 ModelingAlgorithms/TKMesh.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKMesh`:
//! `IMeshData`, `IMeshTools`, `BRepMeshData`, and `BRepMesh`.
//!
//! Provides the sequential incremental B-Rep meshing pipeline producing
//! 3D/2D triangulations, normals, and polygon-on-triangulation edge records.

pub mod circle_tool;
pub mod classifier;
pub mod cslib;
pub mod data;
pub mod delaun;
pub mod ds;
pub mod edge_discret;
pub mod error;
pub mod face_discret;
pub mod geom_tool;
pub mod incremental_mesh;
pub mod mesh_tool;
pub mod model_builder;
pub mod model_healer;
pub mod model_post_processor;
pub mod model_pre_processor;
pub mod range_splitter;
mod rim_cover;
pub mod shape_tool;
pub mod tidy;
pub mod vertex_tool;

pub use circle_tool::{Circle, CircleInspector, CircleTool};
pub use classifier::Classifier;
pub use data::{
    CurveData, EdgeData, FaceData, MeshAlgoType, MeshResult, ModelData, PCurveData, Parameters,
    Polygon3D, PolygonOnTriangulation, Triangulation, WireData, STATUS_FAILURE, STATUS_NO_ERROR,
    STATUS_OPEN_WIRE, STATUS_OUTDATED, STATUS_REUSED, STATUS_RE_MESH,
    STATUS_SELF_INTERSECTING_WIRE, STATUS_TOO_FEW_POINTS, STATUS_UNORIENTED_WIRE,
    STATUS_USER_BREAK,
};
pub use delaun::Delaun;
pub use ds::{DataStructureOfDelaun, MeshEdge, MeshTriangle, OrientedEdge, PairOfIndex};
pub use error::{Error, Result};
pub use geom_tool::{cells_count, int_lin_lin, int_seg_seg, normal, square_deflection_of_segment, IntFlag};
pub use incremental_mesh::{IncrementalMesh, MeshContext};
pub use range_splitter::{RangeSplitter, SplitterKind};
pub use vertex_tool::{DegreeOfFreedom, MeshVertex, VertexInspector, VertexTool};
