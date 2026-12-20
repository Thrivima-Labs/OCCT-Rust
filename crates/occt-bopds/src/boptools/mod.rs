//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPTools`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

pub mod algo_tools;
pub mod algo_tools_2d;
pub mod algo_tools_3d;
pub mod box_tree;
pub mod connexity_block;
pub mod couple_of_shape;
pub mod parallel;
pub mod set;

pub use algo_tools::AlgoTools;
pub use algo_tools_2d::AlgoTools2D;
pub use algo_tools_3d::AlgoTools3D;
pub use box_tree::{BoxTree, BvhBox3};
pub use connexity_block::ConnexityBlock;
pub use couple_of_shape::CoupleOfShape;
pub use parallel::Parallel;
pub use set::ShapeSet;
