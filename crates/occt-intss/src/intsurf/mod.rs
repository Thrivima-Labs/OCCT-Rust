//! Port of OCCT IntSurf (ModelingAlgorithms/TKGeomAlgo/IntSurf).

pub mod couple;
pub mod interior_point;
pub mod line_on_2s;
pub mod path_point;
pub mod pnt_on_2s;
pub mod quadric;
pub mod quadric_tool;
pub mod transition;
pub mod util;

pub use line_on_2s::LineOn2S;
pub use pnt_on_2s::PntOn2S;
pub use transition::{Situation, Transition, TypeTrans};
