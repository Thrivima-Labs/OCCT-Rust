//! gp_Hypr2d (ported from gp_Hypr2d.hxx, gp_Hypr2d.cxx).

use super::ax22d::Ax22d;
use super::ax2d::Ax2d;
use super::circ2d::reversed_pos;
use super::dir2d::Dir2d;
use super::elips2d::conic_coefficients;
use super::lin2d::delegate_pos_moves;
use super::pnt2d::Pnt2d;
use super::trsf2d::Trsf2d;
use super::vec2d::Vec2d;
use crate::error::{Error, Result};
use crate::precision::{REAL_LAST, REAL_SMALL as RESOLUTION};

/// gp_Hypr2d
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hypr2d {
    pub(crate) pos: Ax22d,
    pub(crate) major_radius: f64,
    pub(crate) minor_radius: f64,
}

impl Default for Hypr2d {
    /// gp_Hypr2d(): both radii RealLast.
    fn default() -> Self {
        Hypr2d {
            pos: Ax22d::default(),
            major_radius: REAL_LAST,
            minor_radius: REAL_LAST,
        }
    }
}

impl Hypr2d {
    /// gp_Hypr2d(MajorAxis, MajorRadius, MinorRadius, Sense): Err when a radius is negative.
    pub fn new(
        major_axis: &Ax2d,
        major_radius: f64,
        minor_radius: f64,
        is_sense: bool,
    ) -> Result<Hypr2d> {
        Hypr2d::from_ax22d(
            &Ax22d::from_ax2d(major_axis, is_sense),
            major_radius,
            minor_radius,
        )
    }
    /// gp_Hypr2d(A, MajorRadius, MinorRadius): Err when a radius is negative.
    pub fn from_ax22d(a: &Ax22d, major_radius: f64, minor_radius: f64) -> Result<Hypr2d> {
        if minor_radius < 0.0 || major_radius < 0.0 {
            return Err(Error::Construction(
                "gp_Hypr2d() - invalid construction parameters",
            ));
        }
        Ok(Hypr2d {
            pos: *a,
            major_radius,
            minor_radius,
        })
    }
    /// Restores an exact state (no check).
    #[inline]
    pub const fn from_parts_unchecked(pos: Ax22d, major_radius: f64, minor_radius: f64) -> Hypr2d {
        Hypr2d {
            pos,
            major_radius,
            minor_radius,
        }
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt2d) {
        self.pos.set_location(p);
    }
    pub fn set_major_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction(
                "gp_Hypr2d::SetMajorRadius() - major radius should be greater or equal zero",
            ));
        }
        self.major_radius = r;
        Ok(())
    }
    pub fn set_minor_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction(
                "gp_Hypr2d::SetMinorRadius() - minor radius should be greater or equal zero",
            ));
        }
        self.minor_radius = r;
        Ok(())
    }
    #[inline]
    pub fn set_axis(&mut self, a: &Ax22d) {
        self.pos.set_axis(a);
    }
    #[inline]
    pub fn set_x_axis(&mut self, a: &Ax2d) {
        self.pos.set_x_axis(a);
    }
    #[inline]
    pub fn set_y_axis(&mut self, a: &Ax2d) {
        self.pos.set_y_axis(a);
    }
    /// gp_Hypr2d::Asymptote1. OCCT 8.0.2 builds the direction from YDirection * (1 + minor/major), so the result
    /// is along the Y axis, not along X + (minor/major) Y; kept as OCCT computes it. Err when major <= Resolution.
    pub fn asymptote1(&self) -> Result<Ax2d> {
        if self.major_radius <= RESOLUTION {
            return Err(Error::Construction(
                "gp_Hypr2d::Asymptote1() - major radius is zero",
            ));
        }
        let mut vdir = self.pos.vxdir;
        let mut c1 = self.pos.vydir.0;
        let c2 = c1.multiplied(self.minor_radius / self.major_radius);
        c1 += c2;
        vdir.set_xy(c1)?;
        Ok(Ax2d::new(self.pos.point, vdir))
    }
    /// gp_Hypr2d::Asymptote2 (same quirk as [`Hypr2d::asymptote1`]: YDirection * (1 - minor/major)); Err when
    /// major <= Resolution, or when minor == major (the direction is null).
    pub fn asymptote2(&self) -> Result<Ax2d> {
        if self.major_radius <= RESOLUTION {
            return Err(Error::Construction(
                "gp_Hypr2d::Asymptote2() - major radius is zero",
            ));
        }
        let mut c1 = self.pos.vydir.0;
        let c2 = c1.multiplied(-self.minor_radius / self.major_radius);
        c1 += c2;
        Ok(Ax2d::new(self.pos.point, Dir2d::from_xy(c1)?))
    }
    #[inline]
    pub fn coefficients(&self) -> [f64; 6] {
        conic_coefficients(&self.pos, self.major_radius, self.minor_radius, true)
    }
    #[inline]
    fn is_sign(&self) -> bool {
        self.pos.vxdir.crossed(&self.pos.vydir) >= 0.0
    }
    /// gp_Hypr2d::ConjugateBranch1
    pub fn conjugate_branch1(&self) -> Hypr2d {
        let v = self.pos.vydir;
        let pos = Ax22d::from_ax2d(&Ax2d::new(self.pos.point, v), self.is_sign());
        Hypr2d {
            pos,
            major_radius: self.minor_radius,
            minor_radius: self.major_radius,
        }
    }
    /// gp_Hypr2d::ConjugateBranch2
    pub fn conjugate_branch2(&self) -> Hypr2d {
        let v = self.pos.vydir.reversed();
        let pos = Ax22d::from_ax2d(&Ax2d::new(self.pos.point, v), self.is_sign());
        Hypr2d {
            pos,
            major_radius: self.minor_radius,
            minor_radius: self.major_radius,
        }
    }
    /// gp_Hypr2d::Directrix1: Err when major <= Resolution.
    pub fn directrix1(&self) -> Result<Ax2d> {
        let e = self.eccentricity()?;
        let mut orig = self.pos.vxdir.0;
        orig.multiply(self.major_radius / e);
        orig += self.pos.point.0;
        Ok(Ax2d::new(Pnt2d(orig), self.pos.vydir))
    }
    /// gp_Hypr2d::Directrix2. OCCT 8.0.2 computes Focus1 + (Parameter / e) * XDirection (not the mirror of
    /// Directrix1); kept as OCCT computes it. Err when major <= Resolution.
    pub fn directrix2(&self) -> Result<Ax2d> {
        let e = self.eccentricity()?;
        let mut orig = self.pos.vxdir.0;
        orig.multiply(self.parameter()? / e);
        orig += self.focus1().0;
        Ok(Ax2d::new(Pnt2d(orig), self.pos.vydir))
    }
    /// gp_Hypr2d::Eccentricity: Err (DomainError) when major <= Resolution.
    pub fn eccentricity(&self) -> Result<f64> {
        if self.major_radius <= RESOLUTION {
            return Err(Error::Domain(
                "gp_Hypr2d::Eccentricity() - major radius is zero",
            ));
        }
        Ok(
            (self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt()
                / self.major_radius,
        )
    }
    #[inline]
    pub fn focal(&self) -> f64 {
        2.0 * (self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt()
    }
    #[inline]
    pub fn focus1(&self) -> Pnt2d {
        let c =
            (self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt();
        Pnt2d::new(
            self.pos.point.x() + c * self.pos.vxdir.x(),
            self.pos.point.y() + c * self.pos.vxdir.y(),
        )
    }
    #[inline]
    pub fn focus2(&self) -> Pnt2d {
        let c =
            (self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt();
        Pnt2d::new(
            self.pos.point.x() - c * self.pos.vxdir.x(),
            self.pos.point.y() - c * self.pos.vxdir.y(),
        )
    }
    #[inline]
    pub fn location(&self) -> &Pnt2d {
        &self.pos.point
    }
    #[inline]
    pub fn major_radius(&self) -> f64 {
        self.major_radius
    }
    #[inline]
    pub fn minor_radius(&self) -> f64 {
        self.minor_radius
    }
    /// gp_Hypr2d::OtherBranch
    pub fn other_branch(&self) -> Hypr2d {
        let pos = Ax22d::from_ax2d(
            &Ax2d::new(self.pos.point, self.pos.vxdir.reversed()),
            self.is_sign(),
        );
        Hypr2d {
            pos,
            major_radius: self.major_radius,
            minor_radius: self.minor_radius,
        }
    }
    /// gp_Hypr2d::Parameter: Err (DomainError) when major <= Resolution.
    pub fn parameter(&self) -> Result<f64> {
        if self.major_radius <= RESOLUTION {
            return Err(Error::Domain(
                "gp_Hypr2d::Parameter() - major radius is zero",
            ));
        }
        Ok((self.minor_radius * self.minor_radius) / self.major_radius)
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
    pub fn reversed(&self) -> Hypr2d {
        let mut r = *self;
        r.reverse();
        r
    }
    #[inline]
    pub fn is_direct(&self) -> bool {
        self.is_sign()
    }
    pub fn scale(&mut self, p: &Pnt2d, s: f64) {
        self.major_radius *= s;
        if self.major_radius < 0.0 {
            self.major_radius = -self.major_radius;
        }
        self.minor_radius *= s;
        if self.minor_radius < 0.0 {
            self.minor_radius = -self.minor_radius;
        }
        self.pos.scale(p, s);
    }
    #[inline]
    pub fn scaled(&self, p: &Pnt2d, s: f64) -> Hypr2d {
        let mut r = *self;
        r.scale(p, s);
        r
    }
    pub fn transform(&mut self, t: &Trsf2d) {
        self.major_radius *= t.scale_factor();
        if self.major_radius < 0.0 {
            self.major_radius = -self.major_radius;
        }
        self.minor_radius *= t.scale_factor();
        if self.minor_radius < 0.0 {
            self.minor_radius = -self.minor_radius;
        }
        self.pos.transform(t);
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf2d) -> Hypr2d {
        let mut r = *self;
        r.transform(t);
        r
    }
}

delegate_pos_moves!(Hypr2d, translated_2p);
