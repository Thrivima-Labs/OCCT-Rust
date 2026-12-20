//! Port of `BRepOffsetAPI_MakeOffsetShape.hxx` / `BRepOffsetAPI_MakeOffsetShape.cxx`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_gp::precision;
use occt_topo::Shape;

use crate::enums::{JoinType, OffsetAlgoKind, OffsetMode};
use crate::make_offset::MakeOffset;
use crate::make_simple_offset::MakeSimpleOffset;

/// Port of `BRepOffsetAPI_MakeOffsetShape`.
pub struct MakeOffsetShape {
    last_used_algo: OffsetAlgoKind,
    offset_shape: MakeOffset,
    simple_offset_shape: MakeSimpleOffset,
    shape: Shape,
    done: bool,
    generated: Vec<Shape>,
}

impl Default for MakeOffsetShape {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeOffsetShape {
    pub fn new() -> Self {
        Self {
            last_used_algo: OffsetAlgoKind::None,
            offset_shape: MakeOffset::new(),
            simple_offset_shape: MakeSimpleOffset::new(),
            shape: Shape::default(),
            done: false,
            generated: Vec::new(),
        }
    }

    pub fn perform_by_join(
        &mut self,
        s: &Shape,
        offset: f64,
        tol: f64,
        mode: OffsetMode,
        intersection: bool,
        self_inter: bool,
        join: JoinType,
        remove_int_edges: bool,
    ) {
        self.done = false;
        self.shape = Shape::default();
        self.last_used_algo = OffsetAlgoKind::Join;

        self.offset_shape.initialize(
            s,
            offset,
            tol.max(precision::confusion()),
            mode,
            intersection,
            self_inter,
            join,
            false,
            remove_int_edges,
        );
        self.offset_shape.make_offset_shape();

        if !self.offset_shape.is_done() {
            return;
        }
        self.shape = self.offset_shape.shape().clone();
        self.done = true;
    }

    pub fn perform_by_simple(&mut self, s: &Shape, offset_value: f64) {
        self.done = false;
        self.shape = Shape::default();
        self.last_used_algo = OffsetAlgoKind::Simple;

        self.simple_offset_shape.initialize(s, offset_value);
        self.simple_offset_shape.perform();

        if !self.simple_offset_shape.is_done() {
            return;
        }
        self.shape = self.simple_offset_shape.get_result_shape().clone();
        self.done = true;
    }

    pub fn make_offset(&self) -> &MakeOffset {
        &self.offset_shape
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    pub fn generated(&mut self, s: &Shape) -> &[Shape] {
        self.generated.clear();
        match self.last_used_algo {
            OffsetAlgoKind::Join => {
                self.generated = self.offset_shape.generated(s);
            }
            OffsetAlgoKind::Simple => {
                let gen = self.simple_offset_shape.generated(s);
                if !gen.is_null() && !gen.is_same(s) {
                    self.generated.push(gen);
                }
            }
            OffsetAlgoKind::None => {}
        }
        &self.generated
    }

    pub fn modified(&mut self, s: &Shape) -> &[Shape] {
        self.generated.clear();
        match self.last_used_algo {
            OffsetAlgoKind::Join => {
                self.generated = self.offset_shape.modified(s);
            }
            OffsetAlgoKind::Simple => {
                let gen = self.simple_offset_shape.modified(s);
                if !gen.is_null() && !gen.is_same(s) {
                    self.generated.push(gen);
                }
            }
            OffsetAlgoKind::None => {}
        }
        &self.generated
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        match self.last_used_algo {
            OffsetAlgoKind::Join => self.offset_shape.is_deleted(s),
            _ => false,
        }
    }

    pub fn get_join_type(&self) -> JoinType {
        self.offset_shape.get_join_type()
    }
}
