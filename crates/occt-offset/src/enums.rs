//! Enumerations for `occt-offset`.
//!
//! Port of `BRepOffset_Mode.hxx`, `BRepOffset_Status.hxx`, and `GeomAbs_JoinType`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

/// Port of `BRepOffset_Mode`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum OffsetMode {
    /// Offset along the surface of a solid to obtain a manifold topological space.
    #[default]
    Skin = 0,
    /// Offset of a curve to obtain a pre-surface.
    Pipe = 1,
    /// Offset of a given surface shell along both sides of the surface.
    RectoVerso = 2,
}

/// Port of `BRepOffset_Status`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum OffsetStatus {
    #[default]
    Good = 0,
    Reversed = 1,
    Degenerated = 2,
    Unknown = 3,
}

/// Port of `GeomAbs_JoinType`.
///
/// Kept locally in `occt-offset` until promoted to `occt-geom`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum JoinType {
    /// Circular/spherical fillet join between offset elements.
    #[default]
    Arc = 0,
    /// Tangent continuation join between offset elements.
    Tangent = 1,
    /// Sharp intersection join between extended offset elements.
    Intersection = 2,
}

/// Internal algorithm selector used by `BRepOffsetAPI_MakeOffsetShape`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum OffsetAlgoKind {
    #[default]
    None,
    Join,
    Simple,
}

pub use occt_blend::chfids::TypeOfConcavity;
