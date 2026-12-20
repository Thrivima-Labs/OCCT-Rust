//! gp_Cone: an infinite cone (ported from gp_Cone.hxx, gp_Cone.cxx).

use crate::error::{Error, Result};
use crate::precision::{REAL_LAST, REAL_SMALL as RESOLUTION};
use crate::{Ax1, Ax3, Pnt, Trsf};
use std::f64::consts::PI;

/// gp_Cone: axis from an Ax3, reference radius (in the XY plane of the position) and semi-angle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cone {
    pub(crate) pos: Ax3,
    pub(crate) radius: f64,
    pub(crate) semi_angle: f64,
}

impl Default for Cone {
    fn default() -> Self {
        Cone { pos: Ax3::default(), radius: REAL_LAST, semi_angle: PI * 0.25 }
    }
}

impl_moves!(Cone, [radius]);

impl Cone {
    /// gp_Cone(A3, Ang, Radius): Err when Radius < 0 or |Ang| is not in ]Resolution, PI/2 - Resolution[.
    pub fn new(a3: Ax3, ang: f64, radius: f64) -> Result<Cone> {
        let a = if ang < 0. { -ang } else { ang };
        if radius < 0. || a <= RESOLUTION || PI * 0.5 - a <= RESOLUTION {
            return Err(Error::Construction("gp_Cone() - invalid construction parameters"));
        }
        Ok(Cone { pos: a3, radius, semi_angle: ang })
    }
    pub fn set_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("gp_Cone::SetRadius() - radius should be positive number"));
        }
        self.radius = r;
        Ok(())
    }
    pub fn set_semi_angle(&mut self, ang: f64) -> Result<()> {
        if ang.abs() <= RESOLUTION || PI * 0.5 - ang.abs() <= RESOLUTION {
            return Err(Error::Construction("gp_Cone::SetSemiAngle() - invalid angle range"));
        }
        self.semi_angle = ang;
        Ok(())
    }
    /// gp_Cone::Apex
    pub fn apex(&self) -> Pnt {
        let mut c = self.pos.direction().xyz();
        c.multiply(-self.radius / self.semi_angle.tan());
        c += self.pos.location().0;
        Pnt(c)
    }
    #[inline]
    pub fn v_reverse(&mut self) {
        self.pos.z_reverse();
        self.semi_angle = -self.semi_angle;
    }
    #[inline]
    pub fn ref_radius(&self) -> f64 {
        self.radius
    }
    #[inline]
    pub fn semi_angle(&self) -> f64 {
        self.semi_angle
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
    /// gp_Cone::Coefficients (same layout as [`crate::Cylinder::coefficients`]).
    pub fn coefficients(&self) -> [f64; 10] {
        let mut t = Trsf::new();
        t.set_transformation_to(&self.pos);
        let v = |r: usize, c: usize| t.value_nc(r, c);
        let k = self.semi_angle.tan();
        let (t11, t12, t13, t14) = (v(1, 1), v(1, 2), v(1, 3), v(1, 4));
        let (t21, t22, t23, t24) = (v(2, 1), v(2, 2), v(2, 3), v(2, 4));
        let (t31, t32, t33, t34) = (v(3, 1) * k, v(3, 2) * k, v(3, 3) * k, v(3, 4) * k);
        let r = self.radius;
        [
            t11 * t11 + t21 * t21 - t31 * t31,
            t12 * t12 + t22 * t22 - t32 * t32,
            t13 * t13 + t23 * t23 - t33 * t33,
            t11 * t12 + t21 * t22 - t31 * t32,
            t11 * t13 + t21 * t23 - t31 * t33,
            t12 * t13 + t22 * t23 - t32 * t33,
            t11 * t14 + t21 * t24 - t31 * (r + t34),
            t12 * t14 + t22 * t24 - t32 * (r + t34),
            t13 * t14 + t23 * t24 - t33 * (r + t34),
            t14 * t14 + t24 * t24 - r * r - t34 * t34 - 2.0 * r * t34,
        ]
    }
}
