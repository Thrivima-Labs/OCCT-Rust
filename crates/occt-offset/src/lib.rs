//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKOffset/{BRepOffset, BRepOffsetAPI}`.
//!
//! Covers shell/solid offsetting, thick solids, simple topology-preserving
//! offsets, and planar 2D wire offsetting.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.
//! See `docs/occt-offset.md` for the file map, how bit-identity is kept, and
//! measured agreement with OCCT 8.0.2.

#![allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    clippy::collapsible_else_if,
    clippy::collapsible_if,
    clippy::type_complexity,
    clippy::many_single_char_names,
    clippy::mutable_key_type
)]

pub mod analyse;
pub mod api;
pub mod brep_offset;
pub(crate) mod curved_offsets;
pub mod engine;
pub mod enums;
pub mod error;
pub mod inter2d;
pub mod inter3d;
pub mod interval;
pub mod make_loops;
pub mod make_offset;
pub mod make_simple_offset;
pub mod minkowski;
pub mod offset;
pub(crate) mod offset2d;
pub(crate) mod own_frame;
pub mod shape_maps;
pub(crate) mod shell_builders;
pub mod simple_offset;
pub mod tool;

pub use analyse::Analyse;
pub use api::{
    DraftAngle, DraftErrorStatus, MakeDraft, MakeOffsetShape, MakePipe, MakeThickSolid,
    MakeWireOffset, MiddlePath, MoveFaces,
};
pub use enums::{JoinType, OffsetAlgoKind, OffsetMode, OffsetStatus, TypeOfConcavity};
pub use error::{Error, OffsetError, Result, SimpleOffsetStatus};
pub use inter3d::Inter3d;
pub use interval::{Interval, ListOfInterval};
pub use make_loops::MakeLoops;
pub use make_offset::MakeOffset;
pub use make_simple_offset::MakeSimpleOffset;
pub use minkowski::{minkowski_sum, MinkowskiError};
pub use offset::Offset;
pub use shape_maps::{AsDes, DataMapOfShapeListOfInterval, DataMapOfShapeMapOfShape, Image};
pub use simple_offset::SimpleOffset;
