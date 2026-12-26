// Port of OCCT 8.0.2 TKShHealing/ShapeFix
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `TKShHealing/ShapeFix`:
//! - `ShapeFix` top-level helpers (`same_parameter`, `encode_regularity`, `remove_small_edges`,
//!   `fix_vertex_position`, `least_edge_size`)
//! - `ShapeFix_Root`, `ShapeFix_ShapeTolerance`
//! - `ShapeFix_Edge`, `ShapeFix_EdgeProjAux`, `ShapeFix_EdgeConnect`
//! - `ShapeFix_Wire`, `ShapeFix_WireSegment`, `ShapeFix_WireVertex`, `ShapeFix_Wireframe`,
//!   `ShapeFix_IntersectionTool`, `ShapeFix_SplitTool`
//! - `ShapeFix_Face`, `ShapeFix_FaceConnect`, `ShapeFix_FixSmallFace`
//! - `ShapeFix_Shell`, `ShapeFix_Solid`, `ShapeFix_FixSmallSolid`
//! - `ShapeFix_Shape`, `ShapeFix_FreeBounds`, `ShapeFix_SplitCommonVertex`,
//!   `ShapeFix_ComposeShell`.
//!
//! See `docs/occt-shapefix.md` for ported files, agreement numbers, quirks and follow-ups.

#![allow(
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::too_many_arguments,
    clippy::int_plus_one,
    clippy::manual_clamp,
    clippy::collapsible_match,
    clippy::collapsible_else_if,
    clippy::type_complexity
)]

pub mod compose_shell;
pub mod edge;
pub mod edge_connect;
pub mod edge_proj_aux;
pub mod error;
pub mod face;
pub mod face_connect;
pub mod fix_small_face;
pub mod fix_small_solid;
pub mod free_bounds;
pub mod intersection_tool;
pub mod project_curve;
pub mod root;
pub mod shape;
pub mod shape_tolerance;
pub mod shapefix;
pub mod shell;
pub mod solid;
pub mod split_common_vertex;
pub mod split_tool;
pub mod wire;
pub mod wire_segment;
pub mod wire_vertex;
pub mod wireframe;

pub use compose_shell::ShapeFixComposeShell;
pub use edge::ShapeFixEdge;
pub use edge_connect::ShapeFixEdgeConnect;
pub use edge_proj_aux::ShapeFixEdgeProjAux;
pub use error::{Error, Result};
pub use face::ShapeFixFace;
pub use face_connect::ShapeFixFaceConnect;
pub use fix_small_face::ShapeFixFixSmallFace;
pub use fix_small_solid::ShapeFixFixSmallSolid;
pub use free_bounds::ShapeFixFreeBounds;
pub use intersection_tool::ShapeFixIntersectionTool;
pub use project_curve::ProjectCurveOnSurface;
pub use root::ShapeFixRoot;
pub use shape::ShapeFixShape;
pub use shape_tolerance::ShapeFixShapeTolerance;
pub use shapefix::{
    encode_regularity, fix_vertex_position, least_edge_size, remove_small_edges, same_parameter,
};
pub use shell::ShapeFixShell;
pub use solid::ShapeFixSolid;
pub use split_common_vertex::ShapeFixSplitCommonVertex;
pub use split_tool::ShapeFixSplitTool;
pub use wire::ShapeFixWire;
pub use wire_segment::ShapeFixWireSegment;
pub use wire_vertex::ShapeFixWireVertex;
pub use wireframe::ShapeFixWireframe;
