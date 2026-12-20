//! Port of `BOPTools_Set.{hxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::hash::{Hash, Hasher};

use occt_topo::brep::tool as bt;
use occt_topo::{Explorer, MapOfShape, Orientation, Shape, ShapeEnum};

/// Order-independent set of sub-shapes with additive normalized hash (`BOPTools_Set`).
#[derive(Clone, Debug)]
pub struct ShapeSet {
    shapes: Vec<Shape>,
    shape: Option<Shape>,
    nb_shapes: usize,
    sum: usize,
    upper: usize,
}

impl Default for ShapeSet {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeSet {
    pub fn new() -> Self {
        Self {
            shapes: Vec::new(),
            shape: None,
            nb_shapes: 0,
            sum: 0,
            upper: 432_123,
        }
    }

    pub fn clear(&mut self) {
        self.nb_shapes = 0;
        self.sum = 0;
        self.shapes.clear();
    }

    #[inline]
    pub fn shape(&self) -> Option<&Shape> {
        self.shape.as_ref()
    }

    #[inline]
    pub fn nb_shapes(&self) -> usize {
        self.nb_shapes
    }

    #[inline]
    pub fn get_sum(&self) -> usize {
        self.sum
    }

    pub fn is_equal(&self, other: &Self) -> bool {
        if other.nb_shapes != self.nb_shapes {
            return false;
        }
        let mut m1 = MapOfShape::new();
        for s in &self.shapes {
            m1.add(s);
        }
        for s in &other.shapes {
            if !m1.contains(s) {
                return false;
            }
        }
        true
    }

    pub fn add(&mut self, s: &Shape, shape_type: ShapeEnum) {
        self.shape = Some(s.clone());
        self.shapes.clear();
        self.nb_shapes = 0;
        self.sum = 0;

        let mut exp = Explorer::new(s, shape_type, ShapeEnum::Shape);
        while exp.more() {
            let sx = exp.current();
            if shape_type == ShapeEnum::Edge {
                if let Some(ex) = sx.as_edge() {
                    if bt::degenerated(&ex) {
                        exp.next();
                        continue;
                    }
                }
            }
            if sx.orientation() == Orientation::Internal {
                let mut sy = sx.clone();
                sy.set_orientation(Orientation::Forward);
                self.shapes.push(sy.clone());
                sy.set_orientation(Orientation::Reversed);
                self.shapes.push(sy);
            } else {
                self.shapes.push(sx.clone());
            }
            exp.next();
        }

        self.nb_shapes = self.shapes.len();
        if self.nb_shapes == 0 {
            return;
        }

        for sx in &self.shapes {
            let mut h = std::collections::hash_map::DefaultHasher::new();
            sx.hash_same(&mut h);
            let id = (h.finish() as usize) % self.upper + 1;
            self.sum = self.sum.wrapping_add(normalized_ids(id, self.nb_shapes));
        }
    }
}

fn normalized_ids(id: usize, div: usize) -> usize {
    let thresh = usize::MAX / div;
    if id > thresh {
        id % thresh
    } else {
        id
    }
}

impl PartialEq for ShapeSet {
    fn eq(&self, other: &Self) -> bool {
        self.is_equal(other)
    }
}

impl Eq for ShapeSet {}

impl Hash for ShapeSet {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.sum.hash(state);
    }
}
