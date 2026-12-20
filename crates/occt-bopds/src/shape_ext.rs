//! Internal convenience helpers bridging `occt_topo::Shape` to the typed
//! downcasts, sub-shape iteration, and same-shape hashing used throughout
//! the `BOPDS` / `BOPTools` / `BOPAlgo` port.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::hash::Hasher;

use occt_topo::topods::Iterator as TopoDSIterator;
use occt_topo::{Edge, Face, Shape, ShapeEnum, Shell, Solid, Vertex};

/// Helper methods on `occt_topo::Shape`.
pub(crate) trait ShapeExt {
    fn as_vertex(&self) -> Option<Vertex>;
    fn as_edge(&self) -> Option<Edge>;
    fn as_face(&self) -> Option<Face>;
    fn as_shell(&self) -> Option<Shell>;
    fn as_solid(&self) -> Option<Solid>;
    fn children(&self, cum_ori: bool, cum_loc: bool) -> Vec<Shape>;
    #[allow(dead_code)]
    fn tshape_id(&self) -> usize;
    fn hash_same<H: Hasher>(&self, state: &mut H);
}

impl ShapeExt for Shape {
    #[inline]
    fn as_vertex(&self) -> Option<Vertex> {
        (!self.is_null() && self.shape_type() == ShapeEnum::Vertex)
            .then(|| Vertex::from_shape_unchecked(self.clone()))
    }

    #[inline]
    fn as_edge(&self) -> Option<Edge> {
        (!self.is_null() && self.shape_type() == ShapeEnum::Edge)
            .then(|| Edge::from_shape_unchecked(self.clone()))
    }

    #[inline]
    fn as_face(&self) -> Option<Face> {
        (!self.is_null() && self.shape_type() == ShapeEnum::Face)
            .then(|| Face::from_shape_unchecked(self.clone()))
    }

    #[inline]
    fn as_shell(&self) -> Option<Shell> {
        (!self.is_null() && self.shape_type() == ShapeEnum::Shell)
            .then(|| Shell::from_shape_unchecked(self.clone()))
    }

    #[inline]
    fn as_solid(&self) -> Option<Solid> {
        (!self.is_null() && self.shape_type() == ShapeEnum::Solid)
            .then(|| Solid::from_shape_unchecked(self.clone()))
    }

    #[inline]
    fn children(&self, cum_ori: bool, cum_loc: bool) -> Vec<Shape> {
        let mut out = Vec::new();
        let mut it = TopoDSIterator::new(self, cum_ori, cum_loc);
        while it.more() {
            out.push(it.value().clone());
            it.next();
        }
        out
    }

    #[inline]
    fn tshape_id(&self) -> usize {
        self.tshape_addr()
    }

    #[inline]
    fn hash_same<H: Hasher>(&self, state: &mut H) {
        state.write_u64(self.hash_code());
    }
}
