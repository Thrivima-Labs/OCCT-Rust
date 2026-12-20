//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPDS`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

pub mod common_block;
pub mod couple_of_pave_blocks;
pub mod curve;
pub mod ds;
pub mod face_info;
pub mod index_range;
pub mod interf;
pub mod iterator;
pub mod iterator_si;
pub mod pair;
pub mod pave;
pub mod pave_block;
pub mod point;
pub mod shape_info;
pub mod sub_iterator;
pub mod tools;

pub use common_block::{CommonBlock, CommonBlockHandle};
pub use couple_of_pave_blocks::CoupleOfPaveBlocks;
pub use curve::Curve;
pub use ds::DS;
pub use face_info::{FaceInfo, IndexedPbSet};
pub use index_range::IndexRange;
pub use interf::{
    InterfBase, InterfEE, InterfEF, InterfEZ, InterfFF, InterfFZ, InterfVE, InterfVF, InterfVV,
    InterfVZ, InterfZZ,
};
pub use iterator::Iterator;
pub use iterator_si::IteratorSI;
pub use pair::Pair;
pub use pave::Pave;
pub use pave_block::{PaveBlock, PaveBlockHandle};
pub use point::Point;
pub use shape_info::ShapeInfo;
pub use sub_iterator::SubIterator;
pub use tools::Tools;
