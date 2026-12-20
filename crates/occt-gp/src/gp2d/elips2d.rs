//! gp_Elips2d (ported from gp_Elips2d.hxx, gp_Elips2d.cxx).

use super::ax22d::Ax22d;
use super::ax2d::Ax2d;
use super::circ2d::reversed_pos;
use super::lin2d::delegate_pos_moves;
use super::pnt2d::Pnt2d;
use super::trsf2d::Trsf2d;
use super::vec2d::Vec2d;
use crate::error::{Error, Result};
use crate::precision::{REAL_LAST, REAL_SMALL, REAL_SMALL as RESOLUTION};
use std::f64::consts::PI;

/// gp_Elips2d
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Elips2d {
    pub(crate) pos: Ax22d,
    pub(crate) major_radius: f64,
    pub(crate) minor_radius: f64,
}

impl Default for Elips2d {
    /// gp_Elips2d(): radii RealLast and RealSmall.
    fn default() -> Self {
        Elips2d {
            pos: Ax22d::default(),
            major_radius: REAL_LAST,
            minor_radius: REAL_SMALL,
        }
    }
}

/// gp_Elips2d/gp_Hypr2d::Coefficients: A*X^2 + B*Y^2 + 2*C*X*Y + 2*D*X + 2*E*Y + F = 0, with `sign` +1 for the
/// ellipse and -1 for the hyperbola (OCCT writes the two out separately; the operation order is the same).
pub(crate) fn conic_coefficients(pos: &Ax22d, major: f64, minor: f64, hyperbola: bool) -> [f64; 6] {
    let dmin = minor * minor;
    let dmaj = major * major;
    if dmin <= RESOLUTION && dmaj <= RESOLUTION {
        return [0.0; 6];
    }
    let mut t = Trsf2d::new();
    t.set_transformation_to(&pos.x_axis());
    let v = |r: usize, c: usize| {
        if c < 2 {
            t.scale * t.matrix.m[r][c]
        } else if r == 0 {
            t.loc.x
        } else {
            t.loc.y
        }
    };
    let (t11, t12, t13) = (v(0, 0), v(0, 1), v(0, 2));
    if dmin <= RESOLUTION {
        return [
            t11 * t11,
            t12 * t12,
            t11 * t12,
            t11 * t13,
            t12 * t13,
            t13 * t13 - dmaj,
        ];
    }
    let (t21, t22, t23) = (v(1, 0), v(1, 1), v(1, 2));
    if hyperbola {
        [
            (t11 * t11 / dmaj) - (t21 * t21 / dmin),
            (t12 * t12 / dmaj) - (t22 * t22 / dmin),
            (t11 * t12 / dmaj) - (t21 * t22 / dmin),
            (t11 * t13 / dmaj) - (t21 * t23 / dmin),
            (t12 * t13 / dmaj) - (t22 * t23 / dmin),
            (t13 * t13 / dmaj) - (t23 * t23 / dmin) - 1.0,
        ]
    } else {
        [
            (t11 * t11 / dmaj) + (t21 * t21 / dmin),
            (t12 * t12 / dmaj) + (t22 * t22 / dmin),
            (t11 * t12 / dmaj) + (t21 * t22 / dmin),
            (t11 * t13 / dmaj) + (t21 * t23 / dmin),
            (t12 * t13 / dmaj) + (t22 * t23 / dmin),
            (t13 * t13 / dmaj) + (t23 * t23 / dmin) - 1.0,
        ]
    }
}

impl Elips2d {
    /// gp_Elips2d(MajorAxis, MajorRadius, MinorRadius, Sense): Err unless 0 <= minor <= major.
    pub fn new(
        major_axis: &Ax2d,
        major_radius: f64,
        minor_radius: f64,
        is_sense: bool,
    ) -> Result<Elips2d> {
        Elips2d::from_ax22d(
            &Ax22d::from_ax2d(major_axis, is_sense),
            major_radius,
            minor_radius,
        )
    }
    /// gp_Elips2d(A, MajorRadius, MinorRadius): Err unless 0 <= minor <= major.
    pub fn from_ax22d(a: &Ax22d, major_radius: f64, minor_radius: f64) -> Result<Elips2d> {
        if minor_radius < 0.0 || major_radius < minor_radius {
            return Err(Error::Construction(
                "gp_Elips2d() - invalid construction parameters",
            ));
        }
        Ok(Elips2d {
            pos: *a,
            major_radius,
            minor_radius,
        })
    }
    /// Restores an exact state (no check).
    #[inline]
    pub const fn from_parts_unchecked(pos: Ax22d, major_radius: f64, minor_radius: f64) -> Elips2d {
        Elips2d {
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
        if r < self.minor_radius {
            return Err(Error::Construction(
                "gp_Elips2d::SetMajorRadius() - major radius should be greater or equal to minor radius",
            ));
        }
        self.major_radius = r;
        Ok(())
    }
    pub fn set_minor_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 || self.major_radius < r {
            return Err(Error::Construction(
                "gp_Elips2d::SetMinorRadius() - minor radius should be a positive number lesser or equal to major radius",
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
    #[inline]
    pub fn area(&self) -> f64 {
        PI * self.major_radius * self.minor_radius
    }
    #[inline]
    pub fn coefficients(&self) -> [f64; 6] {
        conic_coefficients(&self.pos, self.major_radius, self.minor_radius, false)
    }
    /// gp_Elips2d::Directrix1: Err for a circle (zero eccentricity).
    pub fn directrix1(&self) -> Result<Ax2d> {
        self.directrix(self.major_radius)
    }
    /// gp_Elips2d::Directrix2: Err for a circle (zero eccentricity).
    pub fn directrix2(&self) -> Result<Ax2d> {
        self.directrix(-self.major_radius)
    }
    #[inline]
    fn directrix(&self, signed_major: f64) -> Result<Ax2d> {
        let e = self.eccentricity();
        if e <= RESOLUTION {
            return Err(Error::Construction(
                "gp_Elips2d::Directrix() - zero eccentricity",
            ));
        }
        let mut orig = self.pos.vxdir.0;
        orig.multiply(signed_major / e);
        orig += self.pos.point.0;
        Ok(Ax2d::new(Pnt2d(orig), self.pos.vydir))
    }
    #[inline]
    pub fn eccentricity(&self) -> f64 {
        if self.major_radius == 0.0 {
            0.0
        } else {
            (self.major_radius * self.major_radius - self.minor_radius * self.minor_radius).sqrt()
                / self.major_radius
        }
    }
    /// gp_Elips2d::Focal: the distance between the foci.
    #[inline]
    pub fn focal(&self) -> f64 {
        2.0 * (self.major_radius * self.major_radius - self.minor_radius * self.minor_radius).sqrt()
    }
    #[inline]
    pub fn focus1(&self) -> Pnt2d {
        let c =
            (self.major_radius * self.major_radius - self.minor_radius * self.minor_radius).sqrt();
        let (pp, dd) = (&self.pos.point, &self.pos.vxdir);
        Pnt2d::new(pp.x() + c * dd.x(), pp.y() + c * dd.y())
    }
    #[inline]
    pub fn focus2(&self) -> Pnt2d {
        let c =
            (self.major_radius * self.major_radius - self.minor_radius * self.minor_radius).sqrt();
        let (pp, dd) = (&self.pos.point, &self.pos.vxdir);
        Pnt2d::new(pp.x() - c * dd.x(), pp.y() - c * dd.y())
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
    #[inline]
    pub fn parameter(&self) -> f64 {
        if self.major_radius == 0.0 {
            0.0
        } else {
            (self.minor_radius * self.minor_radius) / self.major_radius
        }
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
    pub fn reversed(&self) -> Elips2d {
        let mut r = *self;
        r.reverse();
        r
    }
    #[inline]
    pub fn is_direct(&self) -> bool {
        self.pos.vxdir.crossed(&self.pos.vydir) >= 0.0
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
    pub fn scaled(&self, p: &Pnt2d, s: f64) -> Elips2d {
        let mut r = *self;
        r.scale(p, s);
        r
    }
    /// gp_Elips2d::Transform (takes |scale| first).
    pub fn transform(&mut self, t: &Trsf2d) {
        let mut tsca = t.scale_factor();
        if tsca < 0.0 {
            tsca = -tsca;
        }
        self.major_radius *= tsca;
        self.minor_radius *= tsca;
        self.pos.transform(t);
    }
    /// gp_Elips2d::Transformed (multiplies by the scale, then takes the absolute value).
    pub fn transformed(&self, t: &Trsf2d) -> Elips2d {
        let mut e = *self;
        e.major_radius *= t.scale_factor();
        if e.major_radius < 0.0 {
            e.major_radius = -e.major_radius;
        }
        e.minor_radius *= t.scale_factor();
        if e.minor_radius < 0.0 {
            e.minor_radius = -e.minor_radius;
        }
        e.pos.transform(t);
        e
    }
}

delegate_pos_moves!(Elips2d, translated_2p);
