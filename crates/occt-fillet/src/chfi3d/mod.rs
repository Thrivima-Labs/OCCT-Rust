// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFi3d/`:
//! - `ChFi3d.cxx` (`concavity`, `is_tangent_faces`, `search_sing`)
//! - `ChFi3d_FilletShape.hxx`
//! - `ChFi3d_Builder.{hxx,cxx}` & `ChFi3d_Builder_{0,1,2,6,C1,C2,CnCrn,SpKP}.cxx`
//! - `ChFi3d_FilBuilder.{hxx,cxx}` & `ChFi3d_FilBuilder_{C2,C3}.cxx`
//! - `ChFi3d_ChBuilder.{hxx,cxx}` & `ChFi3d_ChBuilder_{C2,C3}.cxx`
//! - `ChFi3d_SearchSing.{hxx,cxx}`

pub mod advanced_blends;
pub(crate) mod axisym_chamfer;
pub mod blend_section;
pub mod builder;
pub mod ch_builder;
pub(crate) mod chain;
pub(crate) mod closed_skin;
pub(crate) mod corner_network;
pub(crate) mod earlier_rounds;
pub mod fil_builder;
pub(crate) mod general_builder;
pub(crate) mod merged_walls;
pub(crate) mod mitre_chamfer;
pub(crate) mod polyhedron_fillet;
pub(crate) mod rim_loop;
pub(crate) mod rolling_ball;
pub mod solid_builder;
pub(crate) mod sphere_grid;
pub(crate) mod spline_blends;
pub(crate) mod turned_edge;
pub(crate) mod turned_end;

pub use blend_section::{BlendSection, SectionBlend, CornerStyle, VariableSection};
pub use builder::{search_sing, ChFi3dBuilder, FilletShape};
pub use ch_builder::ChFi3dChBuilder;
pub use fil_builder::ChFi3dFilBuilder;
pub use solid_builder::{
    classify_edge_concavity, ChamferEdgeSpec, ChamferLaw, FilletEdgeSpec, FilletHistory,
};
