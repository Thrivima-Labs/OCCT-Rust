//! Port of IntSurf_PathPoint.hxx/.lxx/.cxx and IntSurf_PathPointTool.hxx/.lxx: a start point on the domain
//! boundary for IntWalk_IWalking, with its (U, V) parameters (several when the point is multiple).
//!
//! OCCT keeps the parameters in a handle (NCollection_HSequence) that copies share; here they are owned. No OCCT
//! caller adds parameters to a point after copying it without SetValue (which makes a new sequence) in between.

use crate::{Error, Result};
use occt_gp::{Dir2d, Pnt, Vec3, XY};

/// IntSurf_PathPoint.
#[derive(Clone, Debug, PartialEq)]
pub struct PathPoint {
    pt: Pnt,
    ispass: bool,
    istgt: bool,
    vectg: Vec3,
    dirtg: Dir2d,
    sequv: Vec<XY>,
}

impl Default for PathPoint {
    fn default() -> Self {
        PathPoint {
            pt: Pnt::default(),
            ispass: true,
            istgt: true,
            vectg: Vec3::default(),
            dirtg: Dir2d::default(),
            sequv: Vec::new(),
        }
    }
}

impl PathPoint {
    pub fn new(p: Pnt, u: f64, v: f64) -> PathPoint {
        PathPoint { pt: p, sequv: vec![XY::new(u, v)], ..PathPoint::default() }
    }
    /// SetValue: the point and a new parameter sequence (flags and directions kept).
    pub fn set_value(&mut self, p: Pnt, u: f64, v: f64) {
        self.pt = p;
        self.sequv = vec![XY::new(u, v)];
    }
    pub fn add_uv(&mut self, u: f64, v: f64) {
        self.sequv.push(XY::new(u, v));
    }
    /// SetDirections: also clears the tangency flag.
    pub fn set_directions(&mut self, v: Vec3, d: Dir2d) {
        self.istgt = false;
        self.vectg = v;
        self.dirtg = d;
    }
    pub fn set_tangency(&mut self, tang: bool) {
        self.istgt = tang;
    }
    pub fn set_passing(&mut self, pass: bool) {
        self.ispass = pass;
    }
    pub fn value(&self) -> &Pnt {
        &self.pt
    }
    /// Value2d: the first parameter pair. Panics on a default-constructed point (OCCT dereferences a null handle).
    pub fn value_2d(&self) -> (f64, f64) {
        let uv = self.sequv[0];
        (uv.x(), uv.y())
    }
    pub fn is_passing_pnt(&self) -> bool {
        self.ispass
    }
    pub fn is_tangent(&self) -> bool {
        self.istgt
    }
    /// Direction3d: StdFail_UndefinedDerivative when tangent (an inline throw).
    pub fn direction_3d(&self) -> Result<Vec3> {
        if self.istgt {
            return Err(Error::Failure("IntSurf_PathPoint::Direction3d: StdFail_UndefinedDerivative"));
        }
        Ok(self.vectg)
    }
    /// Direction2d: StdFail_UndefinedDerivative when tangent.
    pub fn direction_2d(&self) -> Result<Dir2d> {
        if self.istgt {
            return Err(Error::Failure("IntSurf_PathPoint::Direction2d: StdFail_UndefinedDerivative"));
        }
        Ok(self.dirtg)
    }
    /// Multiplicity: the number of parameter pairs minus one.
    pub fn multiplicity(&self) -> i32 {
        self.sequv.len() as i32 - 1
    }
    /// Parameters(Index): the pair Index + 1 (1-based), so Index runs from 0 to Multiplicity.
    pub fn parameters(&self, index: i32) -> Result<(f64, f64)> {
        let uv = self
            .sequv
            .get(index as usize)
            .filter(|_| index >= 0)
            .ok_or(Error::OutOfRange("IntSurf_PathPoint::Parameters"))?;
        Ok((uv.x(), uv.y()))
    }
}

/// IntSurf_PathPointTool: the static accessors IntWalk_IWalking uses.
pub mod tool {
    use super::*;
    pub fn value_3d(p: &PathPoint) -> Pnt {
        p.pt
    }
    pub fn value_2d(p: &PathPoint) -> (f64, f64) {
        p.value_2d()
    }
    pub fn is_passing_pnt(p: &PathPoint) -> bool {
        p.ispass
    }
    pub fn is_tangent(p: &PathPoint) -> bool {
        p.istgt
    }
    pub fn direction_3d(p: &PathPoint) -> Result<Vec3> {
        p.direction_3d()
    }
    pub fn direction_2d(p: &PathPoint) -> Result<Dir2d> {
        p.direction_2d()
    }
    pub fn multiplicity(p: &PathPoint) -> i32 {
        p.multiplicity()
    }
    pub fn parameters(p: &PathPoint, mult: i32) -> Result<(f64, f64)> {
        p.parameters(mult)
    }
}
