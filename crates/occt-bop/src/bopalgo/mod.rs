//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo` splitters, builders,
//! Boolean operations, section, splitter, and cells builder.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

pub mod bop;
pub mod builder;
pub mod builder_area;
pub mod builder_face;
pub mod builder_shape;
pub mod builder_solid;
pub mod cells_builder;
pub mod feat_builder;
pub(crate) mod grazing;
pub mod operation;
pub mod remove_features;
pub mod section;
pub mod shell_splitter;
pub mod splitter;
pub mod tools_provider;
pub mod wire_edge_set;
pub mod wire_splitter;

pub use bop::Bop;
pub use builder::Builder;
pub use builder_area::BuilderAreaState;
pub use builder_face::BuilderFace;
pub use builder_shape::BuilderShapeState;
pub use builder_solid::BuilderSolid;
pub use cells_builder::CellsBuilder;
pub use feat_builder::FeatBuilder;
pub use operation::Operation;
pub use remove_features::RemoveFeatures;
pub use section::Section;
pub use shell_splitter::ShellSplitter;
pub use splitter::Splitter;
pub use tools_provider::ToolsProvider;
pub use wire_edge_set::WireEdgeSet;
pub use wire_splitter::{EdgeInfo, WireSplitter};
