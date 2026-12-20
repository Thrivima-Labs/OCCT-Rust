//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_BuilderShape.hxx`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashSet;

use occt_topo::Shape;

use crate::history::History;
use crate::shape_ext::ShapeKey;

/// Base state for algorithms producing a shape with history (`BOPAlgo_BuilderShape`).
#[derive(Debug, Clone)]
pub struct BuilderShapeState {
    pub shape: Shape,
    pub map_shape: HashSet<ShapeKey>,
    pub fill_history: bool,
    pub history: Option<History>,
}

impl Default for BuilderShapeState {
    fn default() -> Self {
        Self::new()
    }
}

impl BuilderShapeState {
    pub fn new() -> Self {
        Self {
            shape: Shape::default(),
            map_shape: HashSet::new(),
            fill_history: true,
            history: None,
        }
    }

    pub fn clear(&mut self) {
        self.history = None;
        self.map_shape.clear();
    }

    pub fn modified(&self, s: &Shape) -> &[Shape] {
        if self.fill_history {
            if let Some(ref h) = self.history {
                return h.modified(s);
            }
        }
        &[]
    }

    pub fn generated(&self, s: &Shape) -> &[Shape] {
        if self.fill_history {
            if let Some(ref h) = self.history {
                return h.generated(s);
            }
        }
        &[]
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        if self.fill_history {
            if let Some(ref h) = self.history {
                return h.is_removed(s);
            }
        }
        false
    }

    pub fn has_modified(&self) -> bool {
        self.fill_history
            && self
                .history
                .as_ref()
                .is_some_and(History::has_modified)
    }

    pub fn has_generated(&self) -> bool {
        self.fill_history
            && self
                .history
                .as_ref()
                .is_some_and(History::has_generated)
    }

    pub fn has_deleted(&self) -> bool {
        self.fill_history
            && self
                .history
                .as_ref()
                .is_some_and(History::has_removed)
    }

    pub fn history(&mut self) -> Option<&History> {
        if self.fill_history {
            if self.history.is_none() {
                self.history = Some(History::new());
            }
            self.history.as_ref()
        } else {
            None
        }
    }
}
