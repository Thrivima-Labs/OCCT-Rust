//! gp_Cylinder: an infinite cylinder (ported from gp_Cylinder.hxx, gp_Cylinder.cxx).

use crate::error::{Error, Result};
use crate::precision::REAL_LAST;
use crate::{Ax1, Ax3, Pnt, Trsf};

/// gp_Cylinder: axis from an Ax3 (main direction), radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cylinder {
    pub(crate) pos: Ax3,
    pub(crate) radius: f64,
}

impl Default for Cylinder {
    fn default() -> Self {
        Cylinder { pos: Ax3::default(), radius: REAL_LAST }
    }
}

impl_moves!(Cylinder, [radius]);

impl Cylinder {
    /// gp_Cylinder(A3, Radius): Err when Radius < 0.
    pub fn new(a3: Ax3, radius: f64) -> Result<Cylinder> {
        if radius < 0.0 {
            return Err(Error::Construction("gp_Cylinder() - radius should be positive number"));
        }
        Ok(Cylinder { pos: a3, radius })
    }
    pub fn set_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("gp_Cylinder::SetRadius() - radius should be positive number"));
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
    /// gp_Cylinder::Coefficients: (A1, A2, A3, B1, B2, B3, C1, C2, C3, D) of
    /// A1.X**2 + A2.Y**2 + A3.Z**2 + 2.(B1.X.Y + B2.X.Z + B3.Y.Z) + 2.(C1.X + C2.Y + C3.Z) + D = 0.
    pub fn coefficients(&self) -> [f64; 10] {
        let mut t = Trsf::new();
        t.set_transformation_to(&self.pos);
        let v = |r: usize, c: usize| t.value_nc(r, c);
        let (t11, t12, t13, t14) = (v(1, 1), v(1, 2), v(1, 3), v(1, 4));
        let (t21, t22, t23, t24) = (v(2, 1), v(2, 2), v(2, 3), v(2, 4));
        [
            t11 * t11 + t21 * t21,
            t12 * t12 + t22 * t22,
            t13 * t13 + t23 * t23,
            t11 * t12 + t21 * t22,
            t11 * t13 + t21 * t23,
            t12 * t13 + t22 * t23,
            t11 * t14 + t21 * t24,
            t12 * t14 + t22 * t24,
            t13 * t14 + t23 * t24,
            t14 * t14 + t24 * t24 - self.radius * self.radius,
        ]
    }
}
