//! gp_Circ2d (ported from gp_Circ2d.hxx, gp_Circ2d.cxx).

use super::ax22d::Ax22d;
use super::ax2d::Ax2d;
use super::lin2d::delegate_pos_moves;
use super::pnt2d::Pnt2d;
use super::trsf2d::Trsf2d;
use super::vec2d::Vec2d;
use crate::error::{Error, Result};
use crate::precision::REAL_LAST;
use std::f64::consts::PI;

/// gp_Circ2d
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Circ2d {
    pub(crate) pos: Ax22d,
    pub(crate) radius: f64,
}

impl Default for Circ2d {
    /// gp_Circ2d(): radius RealLast.
    fn default() -> Self {
        Circ2d {
            pos: Ax22d::default(),
            radius: REAL_LAST,
        }
    }
}

impl Circ2d {
    /// gp_Circ2d(XAxis, Radius, Sense): Err when the radius is negative.
    pub fn new(x_axis: &Ax2d, radius: f64, is_sense: bool) -> Result<Circ2d> {
        let pos = Ax22d::from_ax2d(x_axis, is_sense);
        if radius < 0.0 {
            return Err(Error::Construction(
                "gp_Circ2d() - radius should be positive number",
            ));
        }
        Ok(Circ2d { pos, radius })
    }
    /// gp_Circ2d(Axis, Radius): Err when the radius is negative.
    pub fn from_ax22d(axis: &Ax22d, radius: f64) -> Result<Circ2d> {
        if radius < 0.0 {
            return Err(Error::Construction(
                "gp_Circ2d() - radius should be positive number",
            ));
        }
        Ok(Circ2d { pos: *axis, radius })
    }
    /// Restores an exact state (no check).
    #[inline]
    pub const fn from_parts_unchecked(pos: Ax22d, radius: f64) -> Circ2d {
        Circ2d { pos, radius }
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt2d) {
        self.pos.set_location(p);
    }
    #[inline]
    pub fn set_x_axis(&mut self, a: &Ax2d) {
        self.pos.set_x_axis(a);
    }
    #[inline]
    pub fn set_axis(&mut self, a: &Ax22d) {
        self.pos.set_axis(a);
    }
    #[inline]
    pub fn set_y_axis(&mut self, a: &Ax2d) {
        self.pos.set_y_axis(a);
    }
    pub fn set_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction(
                "gp_Circ2d::SetRadius() - radius should be positive number",
            ));
        }
        self.radius = r;
        Ok(())
    }
    #[inline]
    pub fn area(&self) -> f64 {
        PI * self.radius * self.radius
    }
    /// gp_Circ2d::Coefficients: A*X^2 + B*Y^2 + 2*C*X*Y + 2*D*X + 2*E*Y + F = 0.
    #[inline]
    pub fn coefficients(&self) -> [f64; 6] {
        let xc = self.pos.point.x();
        let yc = self.pos.point.y();
        [
            1.0,
            1.0,
            0.0,
            -xc,
            -yc,
            xc * xc + yc * yc - self.radius * self.radius,
        ]
    }
    #[inline]
    pub fn contains(&self, p: &Pnt2d, lin_tol: f64) -> bool {
        self.distance(p) <= lin_tol
    }
    #[inline]
    pub fn distance(&self, p: &Pnt2d) -> f64 {
        let mut c = p.0;
        c.subtract(self.pos.point.0);
        let mut d = self.radius - c.modulus();
        if d < 0.0 {
            d = -d;
        }
        d
    }
    #[inline]
    pub fn square_distance(&self, p: &Pnt2d) -> f64 {
        let mut c = p.0;
        c.subtract(self.pos.point.0);
        let d = self.radius - c.modulus();
        d * d
    }
    #[inline]
    pub fn length(&self) -> f64 {
        2.0 * PI * self.radius
    }
    #[inline]
    pub fn location(&self) -> &Pnt2d {
        &self.pos.point
    }
    #[inline]
    pub fn radius(&self) -> f64 {
        self.radius
    }
    #[inline]
    pub fn axis(&self) -> &Ax22d {
        &self.pos
    }
    #[inline]
    pub fn position(&self) -> &Ax22d {
        &self.pos
    }
    #[inline]
    pub fn x_axis(&self) -> Ax2d {
        self.pos.x_axis()
    }
    #[inline]
    pub fn y_axis(&self) -> Ax2d {
        self.pos.y_axis()
    }
    #[inline]
    pub fn reverse(&mut self) {
        self.pos = reversed_pos(&self.pos);
    }
    #[inline]
    pub fn reversed(&self) -> Circ2d {
        Circ2d {
            pos: reversed_pos(&self.pos),
            radius: self.radius,
        }
    }
    #[inline]
    pub fn is_direct(&self) -> bool {
        self.pos.vxdir.crossed(&self.pos.vydir) >= 0.0
    }
    pub fn scale(&mut self, p: &Pnt2d, s: f64) {
        self.radius *= s;
        if self.radius < 0.0 {
            self.radius = -self.radius;
        }
        self.pos.scale(p, s);
    }
    #[inline]
    pub fn scaled(&self, p: &Pnt2d, s: f64) -> Circ2d {
        let mut r = *self;
        r.scale(p, s);
        r
    }
    pub fn transform(&mut self, t: &Trsf2d) {
        self.radius *= t.scale_factor();
        if self.radius < 0.0 {
            self.radius = -self.radius;
        }
        self.pos.transform(t);
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf2d) -> Circ2d {
        let mut r = *self;
        r.transform(t);
        r
    }
}

delegate_pos_moves!(Circ2d, translated_2p);

/// `Reverse()` of the 2D conics: `SetAxis(gp_Ax22d(Location, XDirection, -YDirection))`.
#[inline]
pub(crate) fn reversed_pos(pos: &Ax22d) -> Ax22d {
    let mut temp = pos.vydir;
    temp.reverse();
    Ax22d::new(pos.point, pos.vxdir, temp)
}
