//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKOffset/BRepOffsetAPI/{MakePipe, MakePipeShell, ThruSections}`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

pub mod loft_with_guides;
pub mod make_pipe;
pub mod make_pipe_shell;
pub mod thru_sections;

pub use crate::transition_loft::{DevelopableLoft, LateralFace, SectionFeature};
pub use loft_with_guides::LoftWithGuides;
pub use make_pipe::MakePipe;
pub use make_pipe_shell::MakePipeShell;
pub use thru_sections::ThruSections;
