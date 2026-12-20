//! Port of IntSurf_InteriorPoint.hxx/.lxx/.cxx and IntSurf_InteriorPointTool.hxx/.lxx: a start point inside the
//! domain for IntWalk_IWalking, with its 3D and 2D tangent directions.

use crate::Result;
use occt_gp::{Dir2d, Pnt, Vec2d, Vec3};

/// IntSurf_InteriorPoint.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct InteriorPoint {
    point: Pnt,
    paramu: f64,
    paramv: f64,
    direc: Vec3,
    direc2d: Vec2d,
}

impl InteriorPoint {
    pub fn new(p: Pnt, u: f64, v: f64, direc: Vec3, direc2d: Vec2d) -> InteriorPoint {
        InteriorPoint { point: p, paramu: u, paramv: v, direc, direc2d }
    }
    pub fn set_value(&mut self, p: Pnt, u: f64, v: f64, direc: Vec3, direc2d: Vec2d) {
        *self = InteriorPoint::new(p, u, v, direc, direc2d);
    }
    pub fn value(&self) -> &Pnt {
        &self.point
    }
    pub fn parameters(&self) -> (f64, f64) {
        (self.paramu, self.paramv)
    }
    pub fn u_parameter(&self) -> f64 {
        self.paramu
    }
    pub fn v_parameter(&self) -> f64 {
        self.paramv
    }
    pub fn direction(&self) -> &Vec3 {
        &self.direc
    }
    pub fn direction_2d(&self) -> &Vec2d {
        &self.direc2d
    }
}

/// IntSurf_InteriorPointTool (static accessors used by IntWalk_IWalking).
pub mod tool {
    use super::*;
    pub fn value_3d(p: &InteriorPoint) -> Pnt {
        p.point
    }
    pub fn value_2d(p: &InteriorPoint) -> (f64, f64) {
        p.parameters()
    }
    pub fn direction_3d(p: &InteriorPoint) -> Vec3 {
        p.direc
    }
    /// Direction2d: gp_Dir2d(gp_Vec2d), Err on a zero vector (gp_Dir2d's inline check).
    pub fn direction_2d(p: &InteriorPoint) -> Result<Dir2d> {
        Ok(Dir2d::from_vec(&p.direc2d)?)
    }
}
