//! Port of `BOPDS_Point.{hxx,lxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use occt_gp::{Pnt, Pnt2d};

/// Intersection point between two faces (`BOPDS_Point`).
#[derive(Debug, Clone, Copy)]
pub struct Point {
    pnt: Pnt,
    pnt2d_1: Pnt2d,
    pnt2d_2: Pnt2d,
    index: i32,
}

impl Default for Point {
    fn default() -> Self {
        Self::new()
    }
}

impl Point {
    #[inline]
    pub fn new() -> Self {
        let p2 = Pnt2d::new(99.0, 99.0);
        Self {
            pnt: Pnt::new(99.0, 99.0, 99.0),
            pnt2d_1: p2,
            pnt2d_2: p2,
            index: -1,
        }
    }

    #[inline]
    pub fn set_pnt(&mut self, p: Pnt) {
        self.pnt = p;
    }

    #[inline]
    pub fn pnt(&self) -> &Pnt {
        &self.pnt
    }

    #[inline]
    pub fn set_pnt2d_1(&mut self, p: Pnt2d) {
        self.pnt2d_1 = p;
    }

    #[inline]
    pub fn pnt2d_1(&self) -> &Pnt2d {
        &self.pnt2d_1
    }

    #[inline]
    pub fn set_pnt2d_2(&mut self, p: Pnt2d) {
        self.pnt2d_2 = p;
    }

    #[inline]
    pub fn pnt2d_2(&self) -> &Pnt2d {
        &self.pnt2d_2
    }

    #[inline]
    pub fn set_index(&mut self, index: i32) {
        self.index = index;
    }

    #[inline]
    pub fn index(&self) -> i32 {
        self.index
    }
}
