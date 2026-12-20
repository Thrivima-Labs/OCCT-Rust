// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/{Blend, BlendFunc, ChFiDS, ChFiKPart}`.

pub mod blend;
pub mod blend_func;
pub mod chfids;
pub mod chfikpart;
pub mod error;

pub use error::{Error, Result};
