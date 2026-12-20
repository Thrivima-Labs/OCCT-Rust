//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_Operation.hxx`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

/// Boolean operation kind (mirrors `BOPAlgo_Operation`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Operation {
    Common,
    Fuse,
    Cut,
    Cut21,
    Section,
    #[default]
    Unknown,
}
