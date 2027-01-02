//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/{BOPAlgo, BRepAlgoAPI}` full
//! Boolean pipeline and `BRepTools_History` maps (Milestone 5c, card T7c).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.
//! See `docs/occt-bop.md` for the file map, how bit-identity is kept, and
//! measured agreement with OCCT 8.0.2.

#![allow(
    clippy::neg_cmp_op_on_partial_ord,
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::collapsible_else_if,
    clippy::collapsible_if,
    clippy::type_complexity,
    clippy::many_single_char_names,
    clippy::mutable_key_type
)]

pub mod bopalgo;
pub mod brepalgoapi;
pub(crate) mod clock;
pub mod correct_tolerances;
pub mod error;
pub mod history;
pub mod interference;
pub mod shape_ext;
pub mod tools;

pub use bopalgo::{
    Bop, Builder, BuilderAreaState, BuilderFace, BuilderShapeState, BuilderSolid, CellsBuilder,
    EdgeInfo, Operation, RemoveFeatures, Section, ShellSplitter, Splitter, ToolsProvider,
    WireEdgeSet, WireSplitter,
};
pub use brepalgoapi::{
    AlgoState, BooleanOperation, BuilderAlgo, Common, Cut, Defeaturing, Fuse, SectionApi,
    SplitterApi,
};
pub use error::{BopAlert, BopAlertKind, BopReport, Error, Result};
pub use history::{History, RelationType};
pub use shape_ext::{IndexedDataMap, IndexedSet, OrientedShapeKey, ShapeKey};
