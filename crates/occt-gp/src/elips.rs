//! gp_Elips: an ellipse (ported from gp_Elips.hxx, gp_Elips.cxx).

use crate::error::{Error, Result};
use crate::precision::{REAL_LAST, REAL_SMALL as RESOLUTION, REAL_SMALL};
use crate::{Ax1, Ax2, Pnt};
use std::f64::consts::PI;

/// gp_Elips: centre, plane and major axis (X direction) from an Ax2; major >= minor >= 0.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Elips {
    pub(crate) pos: Ax2,
    pub(crate) major_radius: f64,
    pub(crate) minor_radius: f64,
}

impl Default for Elips {
    fn default() -> Self {
        Elips { pos: Ax2::default(), major_radius: REAL_LAST, minor_radius: REAL_SMALL }
    }
}

impl_moves!(Elips, [major_radius, minor_radius]);

impl Elips {
    /// gp_Elips(A2, Major, Minor): Err when Minor < 0 or Major < Minor.
    pub fn new(a2: Ax2, major: f64, minor: f64) -> Result<Elips> {
        if minor < 0.0 || major < minor {
            return Err(Error::Construction("gp_Elips() - invalid construction parameters"));
        }
        Ok(Elips { pos: a2, major_radius: major, minor_radius: minor })
    }
    #[inline]
    pub fn set_axis(&mut self, a1: &Ax1) -> Result<()> {
        self.pos.set_axis(a1)
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt) {
        self.pos.set_location(p);
    }
    pub fn set_major_radius(&mut self, r: f64) -> Result<()> {
        if r < self.minor_radius {
            return Err(Error::Construction("gp_Elips::SetMajorRadius() - major radius should be >= minor radius"));
        }
        self.major_radius = r;
        Ok(())
    }
    pub fn set_minor_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 || self.major_radius < r {
            return Err(Error::Construction("gp_Elips::SetMinorRadius() - invalid minor radius"));
        }
        self.minor_radius = r;
        Ok(())
    }
    #[inline]
    pub fn set_position(&mut self, a2: Ax2) {
        self.pos = a2;
    }
    #[inline]
    pub fn area(&self) -> f64 {
        PI * self.major_radius * self.minor_radius
    }
    #[inline]
    pub fn axis(&self) -> &Ax1 {
        self.pos.axis()
    }
    fn directrix(&self, sign: f64) -> Result<Ax1> {
        let e = self.eccentricity();
        if e <= RESOLUTION {
            return Err(Error::Construction("gp_Elips::Directrix() - zero eccentricity"));
        }
        let mut o = self.pos.x_direction().xyz();
        o.multiply(if sign > 0. { self.major_radius / e } else { -self.major_radius / e });
        o += self.pos.location().0;
        Ok(Ax1::new(Pnt(o), *self.pos.y_direction()))
    }
    /// gp_Elips::Directrix1: Err for a circle (zero eccentricity).
    #[inline]
    pub fn directrix1(&self) -> Result<Ax1> {
        self.directrix(1.)
    }
    /// gp_Elips::Directrix2
    #[inline]
    pub fn directrix2(&self) -> Result<Ax1> {
        self.directrix(-1.)
    }
    /// gp_Elips::Eccentricity
    #[inline]
    pub fn eccentricity(&self) -> f64 {
        let (a, b) = (self.major_radius, self.minor_radius);
        if a == 0.0 {
            0.0
        } else {
            (a * a - b * b).sqrt() / a
        }
    }
    /// gp_Elips::Focal: distance between the foci.
    #[inline]
    pub fn focal(&self) -> f64 {
        let (a, b) = (self.major_radius, self.minor_radius);
        2.0 * (a * a - b * b).sqrt()
    }
    #[inline]
    fn focus(&self, sign: f64) -> Pnt {
        let (a, b) = (self.major_radius, self.minor_radius);
        let c = (a * a - b * b).sqrt();
        let p = self.pos.location();
        let d = self.pos.x_direction();
        if sign > 0. {
            Pnt::new(p.x() + c * d.x(), p.y() + c * d.y(), p.z() + c * d.z())
        } else {
            Pnt::new(p.x() - c * d.x(), p.y() - c * d.y(), p.z() - c * d.z())
        }
    }
    /// gp_Elips::Focus1 (on the positive X side)
    #[inline]
    pub fn focus1(&self) -> Pnt {
        self.focus(1.)
    }
    /// gp_Elips::Focus2
    #[inline]
    pub fn focus2(&self) -> Pnt {
        self.focus(-1.)
    }
    #[inline]
    pub fn location(&self) -> &Pnt {
        self.pos.location()
    }
    #[inline]
    pub fn major_radius(&self) -> f64 {
        self.major_radius
    }
    #[inline]
    pub fn minor_radius(&self) -> f64 {
        self.minor_radius
    }
    /// gp_Elips::Parameter: the semi-latus rectum.
    #[inline]
    pub fn parameter(&self) -> f64 {
        if self.major_radius == 0.0 {
            0.0
        } else {
            (self.minor_radius * self.minor_radius) / self.major_radius
        }
    }
    #[inline]
    pub fn position(&self) -> &Ax2 {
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
}
