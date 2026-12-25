//! Port of OCCT 8.0.2 `BOPAlgo` foundation for `PaveFiller`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

pub mod algo;
pub mod options;
pub mod pave_filler;
mod pave_filler_1;
mod pave_filler_10;
mod pave_filler_11;
mod pave_filler_2;
mod pave_filler_3;
mod pave_filler_4;
mod pave_filler_5;
mod pave_filler_6;
mod pave_filler_6_post;
mod pave_filler_7;
mod pave_filler_8;
mod pave_filler_9;
mod pave_filler_section_ends;
pub mod tools;

pub use algo::{Algo, PISteps};
pub use options::{AlertKind, Options, Report};
pub use pave_filler::{EdgeRangeDistance, GlueEnum, PaveFiller, SectionAttribute};
pub use tools::{AlgoToolsBOP, OrderedPbMap};
