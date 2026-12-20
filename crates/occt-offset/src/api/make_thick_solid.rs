//! Port of `BRepOffsetAPI_MakeThickSolid.hxx` / `BRepOffsetAPI_MakeThickSolid.cxx`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_gp::precision;
use occt_topo::{Face, Shape};

use crate::enums::{JoinType, OffsetAlgoKind, OffsetMode};
use crate::make_offset::MakeOffset;
use crate::make_simple_offset::MakeSimpleOffset;
use crate::shape_maps::reversed_clone;

/// Port of `BRepOffsetAPI_MakeThickSolid`.
pub struct MakeThickSolid {
    last_used_algo: OffsetAlgoKind,
    offset_shape: MakeOffset,
    simple_offset_shape: MakeSimpleOffset,
    shape: Shape,
    done: bool,
    generated: Vec<Shape>,
}

impl Default for MakeThickSolid {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeThickSolid {
    pub fn new() -> Self {
        let mut simple = MakeSimpleOffset::new();
        simple.set_build_solid_flag(true);
        Self {
            last_used_algo: OffsetAlgoKind::None,
            offset_shape: MakeOffset::new(),
            simple_offset_shape: simple,
            shape: Shape::default(),
            done: false,
            generated: Vec::new(),
        }
    }

    pub fn make_thick_solid_by_join(
        &mut self,
        s: &Shape,
        closing_faces: &[Face],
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
        for f in closing_faces {
            self.offset_shape.add_face(f);
        }

        self.offset_shape.make_thick_solid();
        if !self.offset_shape.is_done() {
            return;
        }
        self.shape = self.offset_shape.shape().clone();
        self.done = true;
    }

    pub fn make_thick_solid_by_simple(&mut self, s: &Shape, offset_value: f64) {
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

    pub fn modified(&mut self, f: &Shape) -> &[Shape] {
        self.generated.clear();
        if self.last_used_algo == OffsetAlgoKind::Join
            && self.offset_shape.offset_faces_from_shapes().has_image(f)
        {
            if self
                .offset_shape
                .closing_faces()
                .iter()
                .any(|cf| cf.is_same(f))
            {
                let mut imgs = Vec::new();
                self.offset_shape
                    .offset_faces_from_shapes()
                    .last_image(f, &mut imgs);
                for img in &mut imgs {
                    *img = reversed_clone(img);
                }
                self.generated = imgs;
            }
        } else if self.last_used_algo == OffsetAlgoKind::Simple {
            let m = self.simple_offset_shape.modified(f);
            if !m.is_null() {
                self.generated.push(m);
            }
        }
        &self.generated
    }
}
