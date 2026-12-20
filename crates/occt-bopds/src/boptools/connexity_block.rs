//! Port of `BOPTools_ConnexityBlock.hxx` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use occt_topo::Shape;

/// Group of topologically connected shapes (`BOPTools_ConnexityBlock`).
#[derive(Debug, Clone)]
pub struct ConnexityBlock {
    regular: bool,
    shapes: Vec<Shape>,
    loops: Vec<Shape>,
}

impl Default for ConnexityBlock {
    fn default() -> Self {
        Self::new()
    }
}

impl ConnexityBlock {
    #[inline]
    pub fn new() -> Self {
        Self {
            regular: true,
            shapes: Vec::new(),
            loops: Vec::new(),
        }
    }

    #[inline]
    pub fn shapes(&self) -> &[Shape] {
        &self.shapes
    }

    #[inline]
    pub fn change_shapes(&mut self) -> &mut Vec<Shape> {
        &mut self.shapes
    }

    #[inline]
    pub fn set_regular(&mut self, flag: bool) {
        self.regular = flag;
    }

    #[inline]
    pub fn is_regular(&self) -> bool {
        self.regular
    }

    #[inline]
    pub fn loops(&self) -> &[Shape] {
        &self.loops
    }

    #[inline]
    pub fn change_loops(&mut self) -> &mut Vec<Shape> {
        &mut self.loops
    }
}
