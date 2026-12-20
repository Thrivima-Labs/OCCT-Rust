//! Port of `BOPDS_Interf.hxx` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use occt_inttools::CommonPrt;

use crate::bopds::curve::Curve;
use crate::bopds::point::Point;

/// Common header for all `BOPDS_Interf*` types.
#[derive(Debug, Clone, Copy)]
pub struct InterfBase {
    index1: i32,
    index2: i32,
    index_new: i32,
}

impl Default for InterfBase {
    fn default() -> Self {
        Self::new()
    }
}

impl InterfBase {
    #[inline]
    pub fn new() -> Self {
        Self {
            index1: -1,
            index2: -1,
            index_new: -1,
        }
    }

    #[inline]
    pub fn set_indices(&mut self, index1: i32, index2: i32) {
        self.index1 = index1;
        self.index2 = index2;
    }

    #[inline]
    pub fn indices(&self) -> (i32, i32) {
        (self.index1, self.index2)
    }

    #[inline]
    pub fn set_index1(&mut self, index: i32) {
        self.index1 = index;
    }

    #[inline]
    pub fn set_index2(&mut self, index: i32) {
        self.index2 = index;
    }

    #[inline]
    pub fn index1(&self) -> i32 {
        self.index1
    }

    #[inline]
    pub fn index2(&self) -> i32 {
        self.index2
    }

    #[inline]
    pub fn opposite_index(&self, i: i32) -> i32 {
        if i == self.index1 {
            self.index2
        } else if i == self.index2 {
            self.index1
        } else {
            -1
        }
    }

    #[inline]
    pub fn contains(&self, index: i32) -> bool {
        self.index1 == index || self.index2 == index
    }

    #[inline]
    pub fn set_index_new(&mut self, index: i32) {
        self.index_new = index;
    }

    #[inline]
    pub fn index_new(&self) -> i32 {
        self.index_new
    }

    #[inline]
    pub fn has_index_new(&self) -> bool {
        self.index_new != -1
    }

    #[inline]
    pub fn get_index_new(&self) -> Option<i32> {
        if self.index_new != -1 {
            Some(self.index_new)
        } else {
            None
        }
    }
}

macro_rules! impl_interf_deref {
    ($ty:ty) => {
        impl std::ops::Deref for $ty {
            type Target = InterfBase;
            #[inline]
            fn deref(&self) -> &Self::Target {
                &self.base
            }
        }
        impl std::ops::DerefMut for $ty {
            #[inline]
            fn deref_mut(&mut self) -> &mut Self::Target {
                &mut self.base
            }
        }
    };
}

/// Vertex/Vertex interference (`BOPDS_InterfVV`).
#[derive(Debug, Clone, Default)]
pub struct InterfVV {
    pub base: InterfBase,
}
impl_interf_deref!(InterfVV);

/// Vertex/Edge interference (`BOPDS_InterfVE`).
#[derive(Debug, Clone, Default)]
pub struct InterfVE {
    pub base: InterfBase,
    parameter: f64,
}
impl_interf_deref!(InterfVE);
impl InterfVE {
    #[inline]
    pub fn set_parameter(&mut self, t: f64) {
        self.parameter = t;
    }
    #[inline]
    pub fn parameter(&self) -> f64 {
        self.parameter
    }
}

/// Vertex/Face interference (`BOPDS_InterfVF`).
#[derive(Debug, Clone, Default)]
pub struct InterfVF {
    pub base: InterfBase,
    u: f64,
    v: f64,
}
impl_interf_deref!(InterfVF);
impl InterfVF {
    #[inline]
    pub fn set_uv(&mut self, u: f64, v: f64) {
        self.u = u;
        self.v = v;
    }
    #[inline]
    pub fn uv(&self) -> (f64, f64) {
        (self.u, self.v)
    }
}

/// Edge/Edge interference (`BOPDS_InterfEE`).
#[derive(Debug, Clone, Default)]
pub struct InterfEE {
    pub base: InterfBase,
    common_part: CommonPrt,
}
impl_interf_deref!(InterfEE);
impl InterfEE {
    #[inline]
    pub fn set_common_part(&mut self, cp: CommonPrt) {
        self.common_part = cp;
    }
    #[inline]
    pub fn common_part(&self) -> &CommonPrt {
        &self.common_part
    }
}

/// Edge/Face interference (`BOPDS_InterfEF`).
#[derive(Debug, Clone, Default)]
pub struct InterfEF {
    pub base: InterfBase,
    common_part: CommonPrt,
}
impl_interf_deref!(InterfEF);
impl InterfEF {
    #[inline]
    pub fn set_common_part(&mut self, cp: CommonPrt) {
        self.common_part = cp;
    }
    #[inline]
    pub fn common_part(&self) -> &CommonPrt {
        &self.common_part
    }
}

/// Face/Face interference (`BOPDS_InterfFF`).
#[derive(Debug, Clone, Default)]
pub struct InterfFF {
    pub base: InterfBase,
    tangent_faces: bool,
    curves: Vec<Curve>,
    points: Vec<Point>,
}
impl_interf_deref!(InterfFF);
impl InterfFF {
    #[inline]
    pub fn init(&mut self, nb_curves: usize, nb_points: usize) {
        if nb_curves > 0 {
            self.curves.reserve(nb_curves);
        }
        if nb_points > 0 {
            self.points.reserve(nb_points);
        }
    }
    #[inline]
    pub fn set_tangent_faces(&mut self, flag: bool) {
        self.tangent_faces = flag;
    }
    #[inline]
    pub fn tangent_faces(&self) -> bool {
        self.tangent_faces
    }
    #[inline]
    pub fn curves(&self) -> &[Curve] {
        &self.curves
    }
    #[inline]
    pub fn change_curves(&mut self) -> &mut Vec<Curve> {
        &mut self.curves
    }
    #[inline]
    pub fn points(&self) -> &[Point] {
        &self.points
    }
    #[inline]
    pub fn change_points(&mut self) -> &mut Vec<Point> {
        &mut self.points
    }
}

/// Vertex/Solid interference (`BOPDS_InterfVZ`).
#[derive(Debug, Clone, Default)]
pub struct InterfVZ {
    pub base: InterfBase,
}
impl_interf_deref!(InterfVZ);

/// Edge/Solid interference (`BOPDS_InterfEZ`).
#[derive(Debug, Clone, Default)]
pub struct InterfEZ {
    pub base: InterfBase,
}
impl_interf_deref!(InterfEZ);

/// Face/Solid interference (`BOPDS_InterfFZ`).
#[derive(Debug, Clone, Default)]
pub struct InterfFZ {
    pub base: InterfBase,
}
impl_interf_deref!(InterfFZ);

/// Solid/Solid interference (`BOPDS_InterfZZ`).
#[derive(Debug, Clone, Default)]
pub struct InterfZZ {
    pub base: InterfBase,
}
impl_interf_deref!(InterfZZ);
