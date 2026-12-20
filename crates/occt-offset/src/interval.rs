//! Port of `BRepOffset_Interval.hxx`, `BRepOffset_Interval.lxx`, `BRepOffset_Interval.cxx`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use crate::enums::TypeOfConcavity;

/// Port of `BRepOffset_Interval`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    f: f64,
    l: f64,
    ty: TypeOfConcavity,
}

impl Default for Interval {
    fn default() -> Self {
        Self {
            f: 0.0,
            l: 0.0,
            ty: TypeOfConcavity::Other,
        }
    }
}

impl Interval {
    #[inline]
    pub fn new(u1: f64, u2: f64, ty: TypeOfConcavity) -> Self {
        Self { f: u1, l: u2, ty }
    }

    #[inline]
    pub fn set_first(&mut self, u: f64) {
        self.f = u;
    }

    #[inline]
    pub fn set_last(&mut self, u: f64) {
        self.l = u;
    }

    #[inline]
    pub fn set_type(&mut self, ty: TypeOfConcavity) {
        self.ty = ty;
    }

    #[inline]
    pub fn first(&self) -> f64 {
        self.f
    }

    #[inline]
    pub fn last(&self) -> f64 {
        self.l
    }

    #[inline]
    pub fn kind(&self) -> TypeOfConcavity {
        self.ty
    }
}

/// Port of `BRepOffset_ListOfInterval`.
pub type ListOfInterval = Vec<Interval>;
