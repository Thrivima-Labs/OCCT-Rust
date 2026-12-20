//! gp_Circ: a circle (ported from gp_Circ.hxx, gp_Circ.cxx).

use crate::error::{Error, Result};
use crate::precision::REAL_LAST;
use crate::{Ax1, Ax2, Pnt, Vec3};
use std::f64::consts::PI;

/// gp_Circ: centre and plane from an Ax2, radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Circ {
    pub(crate) pos: Ax2,
    pub(crate) radius: f64,
}

impl Default for Circ {
    /// gp_Circ(): radius RealLast().
    fn default() -> Self {
        Circ { pos: Ax2::default(), radius: REAL_LAST }
    }
}

impl_moves!(Circ, [radius]);

impl Circ {
    /// gp_Circ(A2, Radius): Err when Radius < 0.
    pub fn new(a2: Ax2, radius: f64) -> Result<Circ> {
        if radius < 0.0 {
            return Err(Error::Construction("gp_Circ() - radius should be positive number"));
        }
        Ok(Circ { pos: a2, radius })
    }
    #[inline]
    pub fn set_axis(&mut self, a1: &Ax1) -> Result<()> {
        self.pos.set_axis(a1)
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt) {
        self.pos.set_location(p);
    }
    #[inline]
    pub fn set_position(&mut self, a2: Ax2) {
        self.pos = a2;
    }
    pub fn set_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("gp_Circ::SetRadius() - radius should be positive number"));
        }
        self.radius = r;
        Ok(())
    }
    #[inline]
    pub fn area(&self) -> f64 {
        PI * self.radius * self.radius
    }
    #[inline]
    pub fn axis(&self) -> &Ax1 {
        self.pos.axis()
    }
    #[inline]
    pub fn length(&self) -> f64 {
        2. * PI * self.radius
    }
    #[inline]
    pub fn location(&self) -> &Pnt {
        self.pos.location()
    }
    #[inline]
    pub fn position(&self) -> &Ax2 {
        &self.pos
    }
    #[inline]
    pub fn radius(&self) -> f64 {
        self.radius
    }
    #[inline]
    pub fn x_axis(&self) -> Ax1 {
        Ax1::new(*self.pos.location(), *self.pos.x_direction())
    }
    #[inline]
    pub fn y_axis(&self) -> Ax1 {
        Ax1::new(*self.pos.location(), *self.pos.y_direction())
    }
    #[inline]
    pub fn distance(&self, p: &Pnt) -> f64 {
        self.square_distance(p).sqrt()
    }
    /// gp_Circ::SquareDistance
    pub fn square_distance(&self, p: &Pnt) -> f64 {
        let v = Vec3::from_points(self.location(), p);
        let x = v.dot(&Vec3::from_dir(self.pos.x_direction()));
        let y = v.dot(&Vec3::from_dir(self.pos.y_direction()));
        let z = v.dot(&Vec3::from_dir(self.pos.direction()));
        let t = (x * x + y * y).sqrt() - self.radius;
        t * t + z * z
    }
    #[inline]
    pub fn contains(&self, p: &Pnt, lin_tol: f64) -> bool {
        self.distance(p) <= lin_tol
    }
}
