//! gp_Torus (ported from gp_Torus.hxx, gp_Torus.cxx).

use crate::error::{Error, Result};
use crate::precision::{REAL_LAST, REAL_SMALL as RESOLUTION, REAL_SMALL};
use crate::{Ax1, Ax3, Pnt, Trsf};
use std::f64::consts::PI;

/// gp_Torus: axis and frame from an Ax3, major and minor radii.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Torus {
    pub(crate) pos: Ax3,
    pub(crate) major_radius: f64,
    pub(crate) minor_radius: f64,
}

impl Default for Torus {
    fn default() -> Self {
        Torus { pos: Ax3::default(), major_radius: REAL_LAST, minor_radius: REAL_SMALL }
    }
}

impl_moves!(Torus, [major_radius, minor_radius]);

impl Torus {
    /// gp_Torus(A3, Major, Minor): Err when a radius is negative.
    pub fn new(a3: Ax3, major: f64, minor: f64) -> Result<Torus> {
        if minor < 0.0 || major < 0.0 {
            return Err(Error::Construction("gp_Torus() - invalid construction parameters"));
        }
        Ok(Torus { pos: a3, major_radius: major, minor_radius: minor })
    }
    pub fn set_major_radius(&mut self, r: f64) -> Result<()> {
        if r - self.minor_radius <= RESOLUTION {
            return Err(Error::Construction("gp_Torus::SetMajorRadius() - invalid input parameters"));
        }
        self.major_radius = r;
        Ok(())
    }
    pub fn set_minor_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 || self.major_radius - r <= RESOLUTION {
            return Err(Error::Construction("gp_Torus::SetMinorRadius() - invalid input parameters"));
        }
        self.minor_radius = r;
        Ok(())
    }
    #[inline]
    pub fn v_reverse(&mut self) {
        self.pos.z_reverse();
    }
    #[inline]
    pub fn major_radius(&self) -> f64 {
        self.major_radius
    }
    #[inline]
    pub fn minor_radius(&self) -> f64 {
        self.minor_radius
    }
    #[inline]
    pub fn area(&self) -> f64 {
        4.0 * PI * PI * self.minor_radius * self.major_radius
    }
    #[inline]
    pub fn volume(&self) -> f64 {
        (PI * self.minor_radius * self.minor_radius) * (2.0 * PI * self.major_radius)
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
    /// gp_Torus::Coefficients: the 35 coefficients of the quartic, in OCCT's order.
    pub fn coefficients(&self) -> [f64; 35] {
        let mut t = Trsf::new();
        t.set_transformation_to(&self.pos);
        let v = |r: usize, c: usize| t.value_nc(r, c);
        let (t11, t12, t13, t14) = (v(1, 1), v(1, 2), v(1, 3), v(1, 4));
        let (t21, t22, t23, t24) = (v(2, 1), v(2, 2), v(2, 3), v(2, 4));
        let (t31, t32, t33, t34) = (v(3, 1), v(3, 2), v(3, 3), v(3, 4));
        let c1sq = t11 * t11 + t21 * t21 + t31 * t31;
        let c2sq = t12 * t12 + t22 * t22 + t32 * t32;
        let c3sq = t13 * t13 + t23 * t23 + t33 * t33;
        let c4sq = t14 * t14 + t24 * t24 + t34 * t34;
        let c12 = t11 * t12 + t21 * t22 + t31 * t32;
        let c13 = t11 * t13 + t21 * t23 + t31 * t33;
        let c23 = t12 * t13 + t22 * t23 + t32 * t33;
        let c14 = t11 * t14 + t21 * t24 + t31 * t34;
        let c24 = t12 * t14 + t22 * t24 + t32 * t34;
        let c34 = t13 * t14 + t23 * t24 + t33 * t34;
        let (ma, mi) = (self.major_radius, self.minor_radius);
        let sum = ma * ma + mi * mi;
        let sub = ma * ma - mi * mi;
        [
            c1sq * c1sq,
            c2sq * c2sq,
            c3sq * c3sq,
            4.0 * c1sq * c12,
            4.0 * c1sq * c13,
            4.0 * c2sq * c12,
            4.0 * c2sq * c23,
            4.0 * c3sq * c13,
            4.0 * c3sq * c23,
            2.0 * (c1sq * c2sq + 2.0 * c12 * c12),
            2.0 * (c1sq * c3sq + 2.0 * c13 * c13),
            2.0 * (c2sq * c3sq + 2.0 * c23 * c23),
            4.0 * (c1sq * c23 + 2.0 * c12 * c13),
            4.0 * (c2sq * c13 + 2.0 * c12 * c23),
            4.0 * (c3sq * c12 + 2.0 * c13 * c23),
            4.0 * c1sq * c14,
            4.0 * c2sq * c24,
            4.0 * c3sq * c34,
            4.0 * (c1sq * c24 + 2.0 * c14 * c12),
            4.0 * (c1sq * c34 + 2.0 * c14 * c13),
            4.0 * (c2sq * c14 + 2.0 * c24 * c12),
            4.0 * (c2sq * c34 + 2.0 * c24 * c23),
            4.0 * (c3sq * c14 + 2.0 * c34 * c13),
            4.0 * (c3sq * c24 + 2.0 * c34 * c23),
            8.0 * (c12 * c34 + c23 * c14 + c24 * c13),
            2.0 * (sub * t31 * t31 - sum * (t11 * t11 + t21 * t21) + c4sq * c1sq + 2.0 * c14 * c14),
            2.0 * (sub * t32 * t32 - sum * (t12 * t12 + t22 * t22) + c4sq * c2sq + 2.0 * c24 * c24),
            2.0 * (sub * t33 * t33 - sum * (t13 * t13 + t23 * t23) + c4sq * c3sq + 2.0 * c34 * c34),
            4.0 * (sub * t31 * t32 - sum * (t11 * t12 + t21 * t22) + c4sq * c12 + 2.0 * c14 * c24),
            4.0 * (sub * t31 * t33 - sum * (t11 * t13 + t21 * t23) + c4sq * c13 + 2.0 * c14 * c34),
            4.0 * (sub * t32 * t33 - sum * (t12 * t13 + t22 * t23) + c4sq * c23 + 2.0 * c24 * c34),
            4.0 * (c4sq * c14 + sub * t31 * t34 - sum * (t11 * t14 + t21 * t24)),
            4.0 * (c4sq * c24 + sub * t32 * t34 - sum * (t12 * t14 + t22 * t24)),
            4.0 * (c4sq * c34 + sub * t33 * t34 - sum * (t13 * t14 + t23 * t24)),
            2.0 * sub * t34 * t34 - 2.0 * sum * (t14 * t14 + t24 * t24) + c4sq * c4sq + sub * sub,
        ]
    }
}
