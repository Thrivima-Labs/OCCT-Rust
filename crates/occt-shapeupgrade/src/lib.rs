// Port of OCCT 8.0.2 TKShHealing/ShapeUpgrade
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `TKShHealing/ShapeUpgrade`:
//! - `ShapeUpgrade` static helpers (`c0_bspline_to_sequence_of_c1_bspline_curve_3d/2d`)
//! - `ShapeUpgrade_Tool`
//! - `ShapeUpgrade_SplitCurve`, `SplitCurve2d`, `SplitCurve2dContinuity`,
//!   `SplitCurve3d`, `SplitCurve3dContinuity`
//! - `ShapeUpgrade_SplitSurface`, `SplitSurfaceAngle`, `SplitSurfaceArea`,
//!   `SplitSurfaceContinuity`
//! - `ShapeUpgrade_EdgeDivide`, `ClosedEdgeDivide`
//! - `ShapeUpgrade_WireDivide`
//! - `ShapeUpgrade_FaceDivide`, `ClosedFaceDivide`, `FaceDivideArea`
//! - `ShapeUpgrade_ShapeDivide`, `ShapeDivideAngle`, `ShapeDivideArea`,
//!   `ShapeDivideClosed`, `ShapeDivideClosedEdges`, `ShapeDivideContinuity`
//! - `ShapeUpgrade_RemoveInternalWires`
//! - `ShapeUpgrade_UnifySameDomain` (with `BRepTools_History` tracking)
//!
//! See `docs/occt-shapeupgrade.md` for ported files, agreement numbers, quirks and follow-ups.

#![allow(
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::too_many_arguments,
    clippy::int_plus_one,
    clippy::manual_clamp,
    clippy::collapsible_match,
    clippy::collapsible_else_if,
    clippy::type_complexity,
    clippy::many_single_char_names,
    clippy::mutable_key_type
)]

pub mod edge_divide;
pub mod error;
pub mod face_divide;
pub mod remove_internal_wires;
pub mod shape_divide;
pub mod shape_upgrade;
pub mod split_curve;
pub mod split_surface;
pub mod tool;
mod union_edge;
pub mod unify_same_domain;
pub mod wire_divide;

pub use edge_divide::{ClosedEdgeDivide, EdgeDivide};
pub use error::{Error, Result};
pub use face_divide::{ClosedFaceDivide, FaceDivide, FaceDivideArea};
pub use remove_internal_wires::RemoveInternalWires;
pub use shape_divide::{
    ShapeDivide, ShapeDivideAngle, ShapeDivideArea, ShapeDivideClosed, ShapeDivideClosedEdges,
    ShapeDivideContinuity,
};
pub use shape_upgrade::{
    c0_bspline_to_sequence_of_c1_bspline_curve_2d, c0_bspline_to_sequence_of_c1_bspline_curve_3d,
};
pub use split_curve::{
    SplitCurve, SplitCurve2d, SplitCurve2dContinuity, SplitCurve3d, SplitCurve3dContinuity,
};
pub use split_surface::{
    SplitSurface, SplitSurfaceAngle, SplitSurfaceArea, SplitSurfaceContinuity,
};
pub use tool::ShapeUpgradeTool;
pub use unify_same_domain::UnifySameDomain;
pub use wire_divide::WireDivide;

pub(crate) fn as_face(s: &occt_topo::Shape) -> Option<occt_topo::Face> {
    (s.shape_type() == occt_topo::ShapeEnum::Face)
        .then(|| occt_topo::Face::from_shape_unchecked(s.clone()))
}

pub(crate) fn as_edge(s: &occt_topo::Shape) -> Option<occt_topo::Edge> {
    (s.shape_type() == occt_topo::ShapeEnum::Edge)
        .then(|| occt_topo::Edge::from_shape_unchecked(s.clone()))
}

pub(crate) fn as_wire(s: &occt_topo::Shape) -> Option<occt_topo::Wire> {
    (s.shape_type() == occt_topo::ShapeEnum::Wire)
        .then(|| occt_topo::Wire::from_shape_unchecked(s.clone()))
}

pub(crate) fn as_shell(s: &occt_topo::Shape) -> Option<occt_topo::Shell> {
    (s.shape_type() == occt_topo::ShapeEnum::Shell)
        .then(|| occt_topo::Shell::from_shape_unchecked(s.clone()))
}

pub(crate) fn children(s: &occt_topo::Shape) -> Vec<occt_topo::Shape> {
    let mut out = Vec::new();
    let mut it = occt_topo::topods::Iterator::new(s, false, false);
    while it.more() {
        out.push(it.value().clone());
        it.next();
    }
    out
}
