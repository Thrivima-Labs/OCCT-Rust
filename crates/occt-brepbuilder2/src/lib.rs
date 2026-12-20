//! Port of the second part of OCCT 8.0.2's shape construction layer, on top of occt-brepbuilder:
//!
//! - GCPnts / CPnts (TKGeomBase): curve sampling by deflection and by arc length ([`gcpnts`]);
//! - Extrema_ExtPC with its GCPnts branch ([`extrema`]) and the vertex projections of BRepLib_MakeEdge on it
//!   ([`make_edge`]);
//!
//! See docs/occt-brepbuilder2.md for what is ported, how it is proven, and what is not ported.

// Index loops mirror OCCT's 1-based loops; OCCT's negated comparisons are kept for their NaN behaviour.
#![allow(
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::too_many_arguments,
    clippy::int_plus_one,
    clippy::manual_clamp,
    clippy::collapsible_match
)]

pub mod brep_lib;
pub mod error;
pub mod extrema;
pub mod find_surface;
pub mod gcpnts;
pub mod make_edge;
pub mod make_edge2d;
pub mod make_shell;
pub mod make_wire;
pub mod modifier;
pub mod reshape;

pub use error::{Error, Result};
