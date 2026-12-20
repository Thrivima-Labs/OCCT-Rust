//! Port of `BOPDS_ShapeInfo.{hxx,lxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use occt_bnd::BndBox;
use occt_topo::{Shape, ShapeEnum};

use crate::bopds::tools::Tools;

/// Information about a shape stored in `BOPDS_DS` (`BOPDS_ShapeInfo`).
#[derive(Debug, Clone)]
pub struct ShapeInfo {
    shape: Option<Shape>,
    shape_type: ShapeEnum,
    bnd_box: BndBox,
    sub_shapes: Vec<i32>,
    reference: i32,
    flag: i32,
}

impl Default for ShapeInfo {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeInfo {
    #[inline]
    pub fn new() -> Self {
        Self {
            shape: None,
            shape_type: ShapeEnum::Shape,
            bnd_box: BndBox::new(),
            sub_shapes: Vec::new(),
            reference: -1,
            flag: -1,
        }
    }

    #[inline]
    pub fn set_shape(&mut self, s: Shape) {
        self.shape = Some(s);
    }

    #[inline]
    pub fn shape(&self) -> Option<&Shape> {
        self.shape.as_ref()
    }

    #[inline]
    pub fn shape_unwrap(&self) -> &Shape {
        self.shape.as_ref().expect("BOPDS_ShapeInfo shape not set")
    }

    #[inline]
    pub fn set_shape_type(&mut self, t: ShapeEnum) {
        self.shape_type = t;
    }

    #[inline]
    pub fn shape_type(&self) -> ShapeEnum {
        self.shape_type
    }

    #[inline]
    pub fn set_box(&mut self, bx: BndBox) {
        self.bnd_box = bx;
    }

    #[inline]
    pub fn bnd_box(&self) -> &BndBox {
        &self.bnd_box
    }

    #[inline]
    pub fn change_box(&mut self) -> &mut BndBox {
        &mut self.bnd_box
    }

    #[inline]
    pub fn sub_shapes(&self) -> &[i32] {
        &self.sub_shapes
    }

    #[inline]
    pub fn change_sub_shapes(&mut self) -> &mut Vec<i32> {
        &mut self.sub_shapes
    }

    #[inline]
    pub fn has_sub_shape(&self, i: i32) -> bool {
        self.sub_shapes.contains(&i)
    }

    #[inline]
    pub fn has_reference(&self) -> bool {
        self.reference >= 0
    }

    #[inline]
    pub fn set_reference(&mut self, i: i32) {
        self.reference = i;
    }

    #[inline]
    pub fn reference(&self) -> i32 {
        self.reference
    }

    #[inline]
    pub fn has_brep(&self) -> bool {
        Tools::has_brep(self.shape_type)
    }

    #[inline]
    pub fn is_interfering(&self) -> bool {
        self.has_brep() || self.shape_type == ShapeEnum::Solid
    }

    #[inline]
    pub fn has_flag(&self) -> bool {
        self.flag >= 0
    }

    #[inline]
    pub fn has_flag_out(&self) -> (bool, i32) {
        (self.flag >= 0, self.flag)
    }

    #[inline]
    pub fn set_flag(&mut self, i: i32) {
        self.flag = i;
    }

    #[inline]
    pub fn flag(&self) -> i32 {
        self.flag
    }
}
