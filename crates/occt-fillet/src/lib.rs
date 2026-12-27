// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/{BRepBlend, ChFi3d, BRepFilletAPI}`.
//!
//! Layers:
//! - [`brep_blend`]: `BRepBlend` line/extremity/point-on-rst, curve/surface adaptor tools,
//!   inverse evaluators (`SurfPointConstRadInv`, `CurvPointRadInv`, `SurfCurvConstRadInv`, etc.),
//!   `RstRst`/`SurfRst` evaluators, `Walking`, `CSWalking`, `AppSurface`.
//! - [`chfi3d`]: `ChFi3d` fillet & chamfer builder (`Builder`, `FilBuilder`, `ChBuilder`,
//!   `SearchSing`, `FilletShape`, spine/stripe management, analytic & general surface computation,
//!   2-edge/3-edge/multi-edge corners, and solid reconstruction).
//! - [`brep_fillet_api`]: `BRepFilletAPI` (`LocalOperation`, `MakeFillet`, `MakeChamfer`).

#![allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    clippy::collapsible_else_if,
    clippy::collapsible_if,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::type_complexity,
    clippy::many_single_char_names,
    // `ShapeKey` hashes which shape it is, not what is in it
    clippy::mutable_key_type
)]

pub mod brep_blend;
pub mod brep_fillet_api;
pub mod chfi3d;
pub mod error;

pub use brep_fillet_api::{LocalOperation, MakeChamfer, MakeFillet};
pub use chfi3d::advanced_blends::{
    fillet_faces, fillet_g2, fillet_setback, fillet_setback_g2, full_round,
};
pub use chfi3d::{BlendSection, ChFi3dBuilder, ChFi3dChBuilder, ChFi3dFilBuilder, CornerStyle, FilletShape, SectionBlend, VariableSection};
pub use error::{Error, Result};
