//! gp_Hypr: a hyperbola branch (ported from gp_Hypr.hxx, gp_Hypr.cxx).

use crate::error::{Error, Result};
use crate::precision::{REAL_LAST, REAL_SMALL as RESOLUTION};
use crate::{Ax1, Ax2, Dir, Pnt, Vec3};

/// gp_Hypr: centre, plane and major axis from an Ax2; the branch on the positive X side.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hypr {
    pub(crate) pos: Ax2,
    pub(crate) major_radius: f64,
    pub(crate) minor_radius: f64,
}

impl Default for Hypr {
    fn default() -> Self {
        Hypr { pos: Ax2::default(), major_radius: REAL_LAST, minor_radius: REAL_LAST }
    }
}

impl_moves!(Hypr, [major_radius, minor_radius]);

impl Hypr {
    /// gp_Hypr(A2, Major, Minor): Err when a radius is negative.
    pub fn new(a2: Ax2, major: f64, minor: f64) -> Result<Hypr> {
        if minor < 0.0 || major < 0.0 {
            return Err(Error::Construction("gp_Hypr() - invalid construction parameters"));
        }
        Ok(Hypr { pos: a2, major_radius: major, minor_radius: minor })
    }
    #[inline]
    pub fn set_axis(&mut self, a1: &Ax1) -> Result<()> {
        self.pos.set_axis(a1)
    }
    /// gp_Hypr::SetLocation: OCCT rebuilds the frame (gp_Ax2(P, Direction, XDirection)), which can change Y by an ulp.
    pub fn set_location(&mut self, p: Pnt) -> Result<()> {
        self.pos = Ax2::new(p, *self.pos.direction(), *self.pos.x_direction())?;
        Ok(())
    }
    pub fn set_major_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("gp_Hypr::SetMajorRadius() - major radius should be >= 0"));
        }
        self.major_radius = r;
        Ok(())
    }
    pub fn set_minor_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("gp_Hypr::SetMinorRadius() - minor radius should be >= 0"));
        }
        self.minor_radius = r;
        Ok(())
    }
    #[inline]
    pub fn set_position(&mut self, a2: Ax2) {
        self.pos = a2;
    }
    fn asymptote(&self, sign: f64) -> Result<Ax1> {
        if self.major_radius <= RESOLUTION {
            return Err(Error::Construction("gp_Hypr::Asymptote1() - major radius is zero"));
        }
        let mut v1 = Vec3::from_dir(self.pos.y_direction());
        v1.multiply(if sign > 0. { self.minor_radius / self.major_radius } else { -self.minor_radius / self.major_radius });
        let mut v = Vec3::from_dir(self.pos.x_direction());
        v += v1;
        Ok(Ax1::new(*self.pos.location(), Dir::from_vec(v)?))
    }
    /// gp_Hypr::Asymptote1: Err when the major radius is <= gp::Resolution().
    #[inline]
    pub fn asymptote1(&self) -> Result<Ax1> {
        self.asymptote(1.)
    }
    /// gp_Hypr::Asymptote2
    #[inline]
    pub fn asymptote2(&self) -> Result<Ax1> {
        self.asymptote(-1.)
    }
    #[inline]
    pub fn axis(&self) -> &Ax1 {
        self.pos.axis()
    }
    /// gp_Hypr::ConjugateBranch1
    pub fn conjugate_branch1(&self) -> Result<Hypr> {
        Hypr::new(Ax2::new(*self.pos.location(), *self.pos.direction(), *self.pos.y_direction())?, self.minor_radius, self.major_radius)
    }
    /// gp_Hypr::ConjugateBranch2
    pub fn conjugate_branch2(&self) -> Result<Hypr> {
        let d = self.pos.y_direction().reversed();
        Hypr::new(Ax2::new(*self.pos.location(), *self.pos.direction(), d)?, self.minor_radius, self.major_radius)
    }
    fn directrix(&self, sign: f64) -> Result<Ax1> {
        let e = self.eccentricity()?;
        let mut o = self.pos.x_direction().xyz();
        o.multiply(if sign > 0. { self.major_radius / e } else { -self.major_radius / e });
        o += self.pos.location().0;
        Ok(Ax1::new(Pnt(o), *self.pos.y_direction()))
    }
    /// gp_Hypr::Directrix1
    #[inline]
    pub fn directrix1(&self) -> Result<Ax1> {
        self.directrix(1.)
    }
    /// gp_Hypr::Directrix2
    #[inline]
    pub fn directrix2(&self) -> Result<Ax1> {
        self.directrix(-1.)
    }
    /// gp_Hypr::Eccentricity: Err (Standard_DomainError) when the major radius is <= gp::Resolution().
    pub fn eccentricity(&self) -> Result<f64> {
        let (a, b) = (self.major_radius, self.minor_radius);
        if a <= RESOLUTION {
            return Err(Error::Domain("gp_Hypr::Eccentricity() - major radius is zero"));
        }
        Ok((a * a + b * b).sqrt() / a)
    }
    /// gp_Hypr::Focal
    #[inline]
    pub fn focal(&self) -> f64 {
        let (a, b) = (self.major_radius, self.minor_radius);
        2.0 * (a * a + b * b).sqrt()
    }
    #[inline]
    fn focus(&self, sign: f64) -> Pnt {
        let (a, b) = (self.major_radius, self.minor_radius);
        let c = (a * a + b * b).sqrt();
        let p = self.pos.location();
        let d = self.pos.x_direction();
        if sign > 0. {
            Pnt::new(p.x() + c * d.x(), p.y() + c * d.y(), p.z() + c * d.z())
        } else {
            Pnt::new(p.x() - c * d.x(), p.y() - c * d.y(), p.z() - c * d.z())
        }
    }
    #[inline]
    pub fn focus1(&self) -> Pnt {
        self.focus(1.)
    }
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
    /// gp_Hypr::OtherBranch
    pub fn other_branch(&self) -> Result<Hypr> {
        let d = self.pos.x_direction().reversed();
        Hypr::new(Ax2::new(*self.pos.location(), *self.pos.direction(), d)?, self.major_radius, self.minor_radius)
    }
    /// gp_Hypr::Parameter: Err (Standard_DomainError) when the major radius is <= gp::Resolution().
    pub fn parameter(&self) -> Result<f64> {
        if self.major_radius <= RESOLUTION {
            return Err(Error::Domain("gp_Hypr::Parameter() - major radius is zero"));
        }
        Ok((self.minor_radius * self.minor_radius) / self.major_radius)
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
