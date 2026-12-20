//! Port of Adaptor3d_HVertex.hxx/.cxx: a vertex of a surface's domain, as a 2D point.

use occt_gp::Pnt2d;
use occt_topo::top_abs::Orientation;
use std::sync::Arc;

/// Adaptor3d_HVertex.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HVertex {
    pub pnt: Pnt2d,
    pub tol: f64,
    pub ori: Orientation,
}

/// Handle(Adaptor3d_HVertex): identity is the `Arc` pointer (`Arc::ptr_eq`), as OCCT compares handles.
pub type HVertexHandle = Arc<HVertex>;

impl HVertex {
    pub fn new(p: Pnt2d, or: Orientation, resolution: f64) -> HVertex {
        HVertex { pnt: p, tol: resolution, ori: or }
    }
    pub fn value(&self) -> Pnt2d {
        self.pnt
    }
    /// Parameter(C): ElCLib::Parameter(C->Line(), myPnt). Only lines are supported, as in OCCT.
    pub fn parameter(&self, c: &crate::adaptor::HCurve2d) -> crate::Result<f64> {
        let l = c.line()?;
        Ok(occt_gp::elclib::parameter_lin2d(&l, &self.pnt))
    }
    pub fn resolution(&self) -> f64 {
        self.tol
    }
    pub fn orientation(&self) -> Orientation {
        self.ori
    }
    pub fn is_same(&self, other: &HVertex) -> bool {
        self.pnt.distance(&other.value()) <= occt_gp::precision::confusion()
    }
}
