//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBool/BRepFill` (sweeps & lofts) and
//! `ModelingAlgorithms/TKOffset/BRepOffsetAPI/{MakePipe, MakePipeShell, ThruSections}`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! Keeps OCCT's operation order, branches, tolerances, and iteration limits for
//! bit-for-bit agreement with OCCT 8.0.2 where the algorithm permits.

#![allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    clippy::many_single_char_names,
    clippy::explicit_counter_loop,
    clippy::manual_memcpy,
    clippy::type_complexity,
    clippy::needless_late_init,
    clippy::collapsible_else_if,
    clippy::neg_cmp_op_on_partial_ord
)]

pub mod api;
pub mod brep_fill;
pub mod compatible_wires;
pub(crate) mod corner;
pub mod deferred;
pub mod developable;
pub mod enums;
pub mod error;
pub mod generator;
pub mod guided_loft;
pub(crate) mod helpers;
pub mod location_law;
pub mod pipe;
pub mod pipe_shell;
pub mod rmf_twist;
pub mod section;
pub mod section_law;
pub mod section_placement;
pub mod sweep;
pub mod transition_loft;

pub use enums::{BRepPipeError, PipeError, ThruSectionErrorStatus, TransitionMode, TransitionStyle, TrihedronKind, TypeOfContact};
pub use error::{Error, Result};
