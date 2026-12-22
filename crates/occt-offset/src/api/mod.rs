//! Port of `TKOffset/BRepOffsetAPI` public builders.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

pub mod deferred;
pub mod draft_angle;
pub mod make_offset;
pub mod make_offset_shape;
pub mod make_thick_solid;

pub use deferred::{MakeDraft, MakePipe, MiddlePath};
pub use draft_angle::{DraftAngle, DraftErrorStatus};
pub use make_offset::MakeWireOffset;
pub use make_offset_shape::MakeOffsetShape;
pub use make_thick_solid::MakeThickSolid;
