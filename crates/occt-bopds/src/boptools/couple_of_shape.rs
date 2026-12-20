//! Port of `BOPTools_CoupleOfShape.hxx` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use occt_topo::Shape;

/// Pair of two shapes (`BOPTools_CoupleOfShape`).
#[derive(Debug, Clone, Default)]
pub struct CoupleOfShape {
    shape1: Option<Shape>,
    shape2: Option<Shape>,
}

impl CoupleOfShape {
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    #[inline]
    pub fn with_shapes(s1: Shape, s2: Shape) -> Self {
        Self {
            shape1: Some(s1),
            shape2: Some(s2),
        }
    }

    #[inline]
    pub fn set_shape1(&mut self, s: Shape) {
        self.shape1 = Some(s);
    }

    #[inline]
    pub fn shape1(&self) -> Option<&Shape> {
        self.shape1.as_ref()
    }

    #[inline]
    pub fn set_shape2(&mut self, s: Shape) {
        self.shape2 = Some(s);
    }

    #[inline]
    pub fn shape2(&self) -> Option<&Shape> {
        self.shape2.as_ref()
    }
}
