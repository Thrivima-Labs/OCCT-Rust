// Copyright (c) 1995-1999 Matra Datavision
// Copyright (c) 1999-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 ModelingAlgorithms/TKHLR.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKHLR`:
//! - [`hlralgo`]: `HLRAlgo` (projection, hiding data structures, edge status/visibility intervals,
//!   polygonal hiding algorithm).
//! - [`contap`]: `Contap` (analytic and parametric contour/silhouette/outline finder).
//! - [`hlrbrep`]: `HLRBRep` (exact and polygonal B-Rep hidden-line removal pipeline and shape builders).
//!
//! See `docs/occt-hlr.md` for the ported file map, bit-identity notes, quirks, and benchmarks.

#![allow(
    clippy::neg_cmp_op_on_partial_ord,
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::collapsible_else_if,
    clippy::collapsible_if,
    clippy::type_complexity,
    clippy::approx_constant
)]

pub mod contap;
pub mod error;
pub mod hlralgo;
pub mod hlrbrep;

pub use error::{Error, Result};
