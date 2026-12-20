//! Enumerations for `occt-brepfill`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! Port of OCCT 8.0.2:
//! - `BRepFill_TransitionStyle.hxx`
//! - `BRepFill_TypeOfContact.hxx`
//! - `BRepFill_ThruSectionErrorStatus.hxx`
//! - `BRepBuilderAPI_PipeError.hxx`
//! - `BRepBuilderAPI_TransitionMode.hxx`

pub use occt_geomfill::sweep::ApproxStyle;
pub use occt_geomfill::trihedron::{PipeError, TrihedronKind};

/// Port of `BRepFill_TransitionStyle`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub enum TransitionStyle {
    #[default]
    Modified,
    Right,
    Round,
}

/// Port of `BRepBuilderAPI_TransitionMode` (same numeric mapping as `BRepFill_TransitionStyle`).
pub type TransitionMode = TransitionStyle;

/// Port of `BRepFill_TypeOfContact`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub enum TypeOfContact {
    #[default]
    NoContact,
    Contact,
    ContactOnBorder,
}

/// Port of `BRepFill_ThruSectionErrorStatus`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub enum ThruSectionErrorStatus {
    Done,
    #[default]
    NotDone,
    NotSameTopology,
    ProfilesInconsistent,
    WrongUsage,
    Null3DCurve,
    Failed,
}

/// Port of `BRepBuilderAPI_PipeError`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub enum BRepPipeError {
    #[default]
    PipeDone,
    PipeNotDone,
    PlaneNotIntersectGuide,
    ImpossibleContact,
}

impl From<PipeError> for BRepPipeError {
    fn from(stat: PipeError) -> Self {
        match stat {
            PipeError::PipeOk => BRepPipeError::PipeDone,
            PipeError::PlaneNotIntersectGuide => BRepPipeError::PlaneNotIntersectGuide,
            PipeError::ImpossibleContact => BRepPipeError::ImpossibleContact,
            _ => BRepPipeError::PipeNotDone,
        }
    }
}
