//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/{BOPDS, BOPTools}` plus
//! `BOPAlgo_Options`, `BOPAlgo_Algo`, `BOPAlgo_PaveFiller` (`_1`..`_11`), and
//! `BOPAlgo_Tools` helpers used by PaveFiller (card T7b — Milestone 5b).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.
//! See `docs/occt-bopds.md` for the file map, how bit-identity is kept, and
//! measured agreement with OCCT 8.0.2.

#![allow(
    clippy::neg_cmp_op_on_partial_ord,
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::collapsible_else_if,
    clippy::collapsible_if,
    clippy::type_complexity,
    clippy::many_single_char_names,
    // `PaveBlockHandle` / `CommonBlockHandle` hash and compare solely by an immutable `u64` ID.
    clippy::mutable_key_type
)]

pub mod bopalgo;
pub mod bopds;
pub mod boptools;
pub mod error;
pub(crate) mod clock;
pub(crate) mod shape_ext;

pub use bopalgo::{Algo, AlertKind, GlueEnum, Options, PaveFiller, Report, SectionAttribute};
pub use bopds::{
    CommonBlock, CommonBlockHandle, CoupleOfPaveBlocks, Curve, FaceInfo, IndexRange, InterfBase,
    InterfEE, InterfEF, InterfEZ, InterfFF, InterfFZ, InterfVE, InterfVF, InterfVV, InterfVZ,
    InterfZZ, Iterator as BOPDSIterator, IteratorSI as BOPDSIteratorSI, Pair, Pave, PaveBlock,
    PaveBlockHandle, Point, ShapeInfo, SubIterator as BOPDSSubIterator, DS,
};
pub use boptools::{
    AlgoTools, AlgoTools2D, AlgoTools3D, BoxTree, ConnexityBlock, CoupleOfShape, Parallel,
    ShapeSet,
};
pub use error::{Error, Result};
