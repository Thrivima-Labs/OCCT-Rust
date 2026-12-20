//! gp_Sphere (ported from gp_Sphere.hxx, gp_Sphere.cxx).

use crate::error::{Error, Result};
use crate::precision::REAL_LAST;
use crate::{Ax1, Ax3, Pnt, Trsf};
use std::f64::consts::PI;

/// gp_Sphere: centre and parametrisation frame from an Ax3, radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sphere {
    pub(crate) pos: Ax3,
    pub(crate) radius: f64,
}

impl Default for Sphere {
    fn default() -> Self {
        Sphere { pos: Ax3::default(), radius: REAL_LAST }
    }
}

impl_moves!(Sphere, [radius]);

impl Sphere {
    /// gp_Sphere(A3, Radius): Err when Radius < 0.
    pub fn new(a3: Ax3, radius: f64) -> Result<Sphere> {
        if radius < 0.0 {
            return Err(Error::Construction("gp_Sphere() - radius should be >= 0"));
        }
        Ok(Sphere { pos: a3, radius })
    }
    pub fn set_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("gp_Sphere::SetRadius() - radius should be >= 0"));
        }
        self.radius = r;
        Ok(())
    }
    #[inline]
    pub fn v_reverse(&mut self) {
        self.pos.z_reverse();
    }
    #[inline]
    pub fn radius(&self) -> f64 {
        self.radius
    }
    #[inline]
    pub fn area(&self) -> f64 {
        4.0 * PI * self.radius * self.radius
    }
    #[inline]
    pub fn volume(&self) -> f64 {
        (4.0 * PI * self.radius * self.radius * self.radius) / 3.0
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
    pub fn set_position(&mut self, a3: Ax3) {
        self.pos = a3;
    }
    #[inline]
    pub fn u_reverse(&mut self) {
        self.pos.y_reverse();
    }
    #[inline]
    pub fn direct(&self) -> bool {
        self.pos.direct()
    }
    #[inline]
    pub fn axis(&self) -> &Ax1 {
        self.pos.axis()
    }
    #[inline]
    pub fn location(&self) -> &Pnt {
        self.pos.location()
    }
    #[inline]
    pub fn position(&self) -> &Ax3 {
        &self.pos
    }
    #[inline]
    pub fn x_axis(&self) -> Ax1 {
        Ax1::new(*self.pos.location(), *self.pos.x_direction())
    }
    #[inline]
    pub fn y_axis(&self) -> Ax1 {
        Ax1::new(*self.pos.location(), *self.pos.y_direction())
    }
    /// gp_Sphere::Coefficients (same layout as [`crate::Cylinder::coefficients`]).
    pub fn coefficients(&self) -> [f64; 10] {
        let mut t = Trsf::new();
        t.set_transformation_to(&self.pos);
        let v = |r: usize, c: usize| t.value_nc(r, c);
        let (t11, t12, t13, t14) = (v(1, 1), v(1, 2), v(1, 3), v(1, 4));
        let (t21, t22, t23, t24) = (v(2, 1), v(2, 2), v(2, 3), v(2, 4));
        let (t31, t32, t33, t34) = (v(3, 1), v(3, 2), v(3, 3), v(3, 4));
        [
            t11 * t11 + t21 * t21 + t31 * t31,
            t12 * t12 + t22 * t22 + t32 * t32,
            t13 * t13 + t23 * t23 + t33 * t33,
            t11 * t12 + t21 * t22 + t31 * t32,
            t11 * t13 + t21 * t23 + t31 * t33,
            t12 * t13 + t22 * t23 + t32 * t33,
            t11 * t14 + t21 * t24 + t31 * t34,
            t12 * t14 + t22 * t24 + t32 * t34,
            t13 * t14 + t23 * t24 + t33 * t34,
            t14 * t14 + t24 * t24 + t34 * t34 - self.radius * self.radius,
        ]
    }
}
