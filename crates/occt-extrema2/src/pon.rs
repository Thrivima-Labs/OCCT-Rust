//! Extrema_POnSurfParams and Extrema_ElementType.

use occt_extrema::POnSurf;
use occt_gp::Pnt;

/// Extrema_ElementType
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ElementType {
    #[default]
    Node,
    UIsoEdge,
    VIsoEdge,
    Face,
}

/// Extrema_POnSurfParams: a point on a surface with its square distance to the query point, the grid element it
/// lies on and that element's indices.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct POnSurfParams {
    pub u: f64,
    pub v: f64,
    pub p: Pnt,
    pub sqr_distance: f64,
    pub element_type: ElementType,
    pub index_u: i32,
    pub index_v: i32,
}

impl POnSurfParams {
    pub fn new(u: f64, v: f64, p: Pnt) -> Self {
        POnSurfParams { u, v, p, ..Default::default() }
    }
    pub fn value(&self) -> Pnt {
        self.p
    }
    pub fn parameter(&self) -> (f64, f64) {
        (self.u, self.v)
    }
    pub fn pon(&self) -> POnSurf {
        POnSurf::new(self.u, self.v, self.p)
    }
}
