//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_ToolsProvider.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashSet;

use occt_topo::Shape;

use crate::bopalgo::builder::Builder;
use crate::shape_ext::ShapeKey;

/// Base struct adding a `Tools` list to `Builder` (`BOPAlgo_ToolsProvider`).
pub struct ToolsProvider {
    pub(crate) builder: Builder,
    pub(crate) tools: Vec<Shape>,
    tools_fence: HashSet<ShapeKey>,
}

impl Default for ToolsProvider {
    fn default() -> Self {
        Self::new()
    }
}

impl ToolsProvider {
    pub fn new() -> Self {
        Self {
            builder: Builder::new(),
            tools: Vec::new(),
            tools_fence: HashSet::new(),
        }
    }

    pub fn clear(&mut self) {
        self.builder.clear();
        self.tools.clear();
        self.tools_fence.clear();
    }

    pub fn add_tool(&mut self, shape: Shape) {
        if self.tools_fence.insert(ShapeKey(shape.clone())) {
            self.tools.push(shape);
        }
    }

    pub fn set_tools(&mut self, shapes: Vec<Shape>) {
        self.tools.clear();
        self.tools_fence.clear();
        for s in shapes {
            self.add_tool(s);
        }
    }

    pub fn tools(&self) -> &[Shape] {
        &self.tools
    }

    pub(crate) fn combined_arguments(&self) -> Vec<Shape> {
        let mut ls = Vec::with_capacity(self.builder.arguments.len() + self.tools.len());
        let mut seen: HashSet<ShapeKey> = HashSet::new();
        for s in &self.builder.arguments {
            if seen.insert(ShapeKey(s.clone())) {
                ls.push(s.clone());
            }
        }
        for s in &self.tools {
            if seen.insert(ShapeKey(s.clone())) {
                ls.push(s.clone());
            }
        }
        ls
    }
}
