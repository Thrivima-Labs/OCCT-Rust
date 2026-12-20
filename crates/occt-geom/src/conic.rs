//! Geom_Conic and its subclasses Geom_Circle, Geom_Ellipse, Geom_Hyperbola, Geom_Parabola
//! (Geom_Conic.cxx, Geom_Circle.cxx, Geom_Ellipse.cxx, Geom_Hyperbola.cxx, Geom_Parabola.cxx).
//!
//! The constructors' checks are explicit `throw`s in OCCT, so they hold in release OCCT too.

use std::f64::consts::PI;

use occt_gp::{elclib, precision, Ax1, Ax2, Circ, Elips, Hypr, Parab, Pnt, Trsf, Vec3};

use crate::{CurveD1, CurveD2, CurveD3, Error, GeomCurve, Result, Shape};

/// The members and methods shared through Geom_Conic.
macro_rules! conic_common {
    ($t:ty) => {
        impl $t {
            /// Geom_Conic::Position.
            pub fn position(&self) -> &Ax2 {
                &self.pos
            }
            pub fn set_position(&mut self, a2: Ax2) {
                self.pos = a2;
            }
            /// Geom_Conic::Axis.
            pub fn axis(&self) -> &Ax1 {
                self.pos.axis()
            }
            pub fn set_axis(&mut self, a1: &Ax1) -> Result<()> {
                Ok(self.pos.set_axis(a1)?)
            }
            pub fn location(&self) -> &Pnt {
                self.pos.location()
            }
            pub fn set_location(&mut self, p: Pnt) {
                self.pos.set_location(p);
            }
            /// Geom_Conic::XAxis.
            pub fn x_axis(&self) -> Ax1 {
                Ax1::new(*self.pos.location(), *self.pos.x_direction())
            }
            /// Geom_Conic::YAxis.
            pub fn y_axis(&self) -> Ax1 {
                Ax1::new(*self.pos.location(), *self.pos.y_direction())
            }
        }
    };
}

/// Geom_Conic::Reverse: flips the main direction of the frame.
#[inline]
fn conic_reverse(pos: &mut Ax2) {
    let vz = pos.direction().reversed();
    // A reversed main direction is never parallel to the X direction: SetDirection cannot fail here.
    let _ = pos.set_direction(&vz);
}

macro_rules! conic_trait_common {
    () => {
        fn continuity(&self) -> Shape {
            Shape::CN
        }
        fn is_cn(&self, _n: i32) -> Result<bool> {
            Ok(true)
        }
        fn reverse(&mut self) {
            conic_reverse(&mut self.pos);
        }
    };
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom_Circle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Circle {
    pos: Ax2,
    radius: f64,
}
conic_common!(Circle);

impl Circle {
    pub fn from_circ(c: &Circ) -> Circle {
        Circle { pos: *c.position(), radius: c.radius() }
    }
    /// Geom_Circle(A2, R): Standard_ConstructionError when R < 0.
    pub fn new(a2: Ax2, r: f64) -> Result<Circle> {
        if r < 0.0 {
            return Err(Error::Construction("Geom_Circle"));
        }
        Ok(Circle { pos: a2, radius: r })
    }
    pub fn radius(&self) -> f64 {
        self.radius
    }
    pub fn set_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("Geom_Circle::SetRadius"));
        }
        self.radius = r;
        Ok(())
    }
    pub fn set_circ(&mut self, c: &Circ) {
        self.radius = c.radius();
        self.pos = *c.position();
    }
    pub fn circ(&self) -> Circ {
        Circ::new(self.pos, self.radius).expect("radius >= 0")
    }
    pub fn eccentricity(&self) -> f64 {
        0.0
    }
}

impl GeomCurve for Circle {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt> {
        Ok(elclib::circle_value(u, &self.pos, self.radius))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<CurveD1> {
        let (p, d1) = elclib::circle_d1(u, &self.pos, self.radius);
        Ok(CurveD1 { p, d1 })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<CurveD2> {
        let (p, d1, d2) = elclib::circle_d2(u, &self.pos, self.radius);
        Ok(CurveD2 { p, d1, d2 })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<CurveD3> {
        let (p, d1, d2, d3) = elclib::circle_d3(u, &self.pos, self.radius);
        Ok(CurveD3 { p, d1, d2, d3 })
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        Ok(elclib::circle_dn(u, &self.pos, self.radius, n))
    }
    fn first_parameter(&self) -> f64 {
        0.0
    }
    fn last_parameter(&self) -> f64 {
        2.0 * PI
    }
    fn is_closed(&self) -> bool {
        true
    }
    fn is_periodic(&self) -> bool {
        true
    }
    fn reversed_parameter(&self, u: f64) -> f64 {
        2. * PI - u
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.radius *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    conic_trait_common!();
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom_Ellipse.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ellipse {
    pos: Ax2,
    major_radius: f64,
    minor_radius: f64,
}
conic_common!(Ellipse);

impl Ellipse {
    pub fn from_elips(e: &Elips) -> Ellipse {
        Ellipse { pos: *e.position(), major_radius: e.major_radius(), minor_radius: e.minor_radius() }
    }
    /// Geom_Ellipse(A, Major, Minor): Standard_ConstructionError when Major < Minor or Minor < 0.
    pub fn new(a: Ax2, major_radius: f64, minor_radius: f64) -> Result<Ellipse> {
        if major_radius < minor_radius || minor_radius < 0.0 {
            return Err(Error::Construction("Geom_Ellipse"));
        }
        Ok(Ellipse { pos: a, major_radius, minor_radius })
    }
    pub fn major_radius(&self) -> f64 {
        self.major_radius
    }
    pub fn minor_radius(&self) -> f64 {
        self.minor_radius
    }
    pub fn set_major_radius(&mut self, r: f64) -> Result<()> {
        if r < self.minor_radius {
            return Err(Error::Construction("Geom_Ellipse::SetMajorRadius"));
        }
        self.major_radius = r;
        Ok(())
    }
    pub fn set_minor_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 || self.major_radius < r {
            return Err(Error::Construction("Geom_Ellipse::SetMinorRadius"));
        }
        self.minor_radius = r;
        Ok(())
    }
    pub fn set_elips(&mut self, e: &Elips) {
        self.major_radius = e.major_radius();
        self.minor_radius = e.minor_radius();
        self.pos = *e.position();
    }
    pub fn elips(&self) -> Result<Elips> {
        Ok(Elips::new(self.pos, self.major_radius, self.minor_radius)?)
    }
    pub fn eccentricity(&self) -> f64 {
        if self.major_radius == 0.0 {
            0.0
        } else {
            (self.major_radius * self.major_radius - self.minor_radius * self.minor_radius).sqrt() / self.major_radius
        }
    }
    pub fn focal(&self) -> f64 {
        2.0 * (self.major_radius * self.major_radius - self.minor_radius * self.minor_radius).sqrt()
    }
    pub fn focus1(&self) -> Pnt {
        let c = (self.major_radius * self.major_radius - self.minor_radius * self.minor_radius).sqrt();
        let p = self.pos.location();
        let d = self.pos.x_direction().xyz();
        Pnt::new(p.x() + c * d.x, p.y() + c * d.y, p.z() + c * d.z)
    }
    pub fn focus2(&self) -> Pnt {
        let c = (self.major_radius * self.major_radius - self.minor_radius * self.minor_radius).sqrt();
        let p = self.pos.location();
        let d = self.pos.x_direction().xyz();
        Pnt::new(p.x() - c * d.x, p.y() - c * d.y, p.z() - c * d.z)
    }
    pub fn parameter(&self) -> f64 {
        if self.major_radius == 0.0 {
            0.0
        } else {
            (self.minor_radius * self.minor_radius) / self.major_radius
        }
    }
}

impl GeomCurve for Ellipse {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt> {
        Ok(elclib::ellipse_value(u, &self.pos, self.major_radius, self.minor_radius))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<CurveD1> {
        let (p, d1) = elclib::ellipse_d1(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(CurveD1 { p, d1 })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<CurveD2> {
        let (p, d1, d2) = elclib::ellipse_d2(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(CurveD2 { p, d1, d2 })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<CurveD3> {
        let (p, d1, d2, d3) = elclib::ellipse_d3(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(CurveD3 { p, d1, d2, d3 })
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        Ok(elclib::ellipse_dn(u, &self.pos, self.major_radius, self.minor_radius, n))
    }
    fn first_parameter(&self) -> f64 {
        0.0
    }
    fn last_parameter(&self) -> f64 {
        2.0 * PI
    }
    fn is_closed(&self) -> bool {
        true
    }
    fn is_periodic(&self) -> bool {
        true
    }
    fn reversed_parameter(&self, u: f64) -> f64 {
        2. * PI - u
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.major_radius *= t.scale_factor().abs();
        self.minor_radius *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    conic_trait_common!();
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom_Hyperbola.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hyperbola {
    pos: Ax2,
    major_radius: f64,
    minor_radius: f64,
}
conic_common!(Hyperbola);

impl Hyperbola {
    pub fn from_hypr(h: &Hypr) -> Hyperbola {
        Hyperbola { pos: *h.position(), major_radius: h.major_radius(), minor_radius: h.minor_radius() }
    }
    /// Geom_Hyperbola(A, Major, Minor): Standard_ConstructionError when a radius is negative.
    pub fn new(a: Ax2, major_radius: f64, minor_radius: f64) -> Result<Hyperbola> {
        if major_radius < 0.0 || minor_radius < 0.0 {
            return Err(Error::Construction("Geom_Hyperbola"));
        }
        Ok(Hyperbola { pos: a, major_radius, minor_radius })
    }
    pub fn major_radius(&self) -> f64 {
        self.major_radius
    }
    pub fn minor_radius(&self) -> f64 {
        self.minor_radius
    }
    pub fn set_major_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("Geom_Hyperbola::SetMajorRadius"));
        }
        self.major_radius = r;
        Ok(())
    }
    pub fn set_minor_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("Geom_Hyperbola::SetMinorRadius"));
        }
        self.minor_radius = r;
        Ok(())
    }
    pub fn set_hypr(&mut self, h: &Hypr) {
        self.major_radius = h.major_radius();
        self.minor_radius = h.minor_radius();
        self.pos = *h.position();
    }
    pub fn hypr(&self) -> Result<Hypr> {
        Ok(Hypr::new(self.pos, self.major_radius, self.minor_radius)?)
    }
    /// Standard_ConstructionError when the major radius is 0 (compiled out of release OCCT: inf/NaN there).
    pub fn eccentricity(&self) -> Result<f64> {
        if self.major_radius == 0.0 {
            return Err(Error::Construction("Geom_Hyperbola::Eccentricity"));
        }
        Ok((self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt() / self.major_radius)
    }
    pub fn focal(&self) -> f64 {
        2.0 * (self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt()
    }
    pub fn focus1(&self) -> Pnt {
        let c = (self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt();
        let p = self.pos.location();
        let d = self.pos.x_direction().xyz();
        Pnt::new(p.x() + c * d.x, p.y() + c * d.y, p.z() + c * d.z)
    }
    pub fn focus2(&self) -> Pnt {
        let c = (self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt();
        let p = self.pos.location();
        let d = self.pos.x_direction().xyz();
        Pnt::new(p.x() - c * d.x, p.y() - c * d.y, p.z() - c * d.z)
    }
    /// Standard_ConstructionError when the major radius is 0 (compiled out of release OCCT).
    pub fn parameter(&self) -> Result<f64> {
        if self.major_radius == 0.0 {
            return Err(Error::Construction("Geom_Hyperbola::Parameter"));
        }
        Ok((self.minor_radius * self.minor_radius) / self.major_radius)
    }
}

impl GeomCurve for Hyperbola {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt> {
        Ok(elclib::hyperbola_value(u, &self.pos, self.major_radius, self.minor_radius))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<CurveD1> {
        let (p, d1) = elclib::hyperbola_d1(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(CurveD1 { p, d1 })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<CurveD2> {
        let (p, d1, d2) = elclib::hyperbola_d2(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(CurveD2 { p, d1, d2 })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<CurveD3> {
        let (p, d1, d2, d3) = elclib::hyperbola_d3(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(CurveD3 { p, d1, d2, d3 })
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        Ok(elclib::hyperbola_dn(u, &self.pos, self.major_radius, self.minor_radius, n))
    }
    fn first_parameter(&self) -> f64 {
        -precision::infinite()
    }
    fn last_parameter(&self) -> f64 {
        precision::infinite()
    }
    fn is_closed(&self) -> bool {
        false
    }
    fn is_periodic(&self) -> bool {
        false
    }
    fn reversed_parameter(&self, u: f64) -> f64 {
        -u
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.major_radius *= t.scale_factor().abs();
        self.minor_radius *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    conic_trait_common!();
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom_Parabola.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Parabola {
    pos: Ax2,
    focal_length: f64,
}
conic_common!(Parabola);

impl Parabola {
    pub fn from_parab(p: &Parab) -> Parabola {
        Parabola { pos: *p.position(), focal_length: p.focal() }
    }
    /// Geom_Parabola(A2, Focal): Standard_ConstructionError when Focal < 0.
    pub fn new(a2: Ax2, focal: f64) -> Result<Parabola> {
        if focal < 0.0 {
            return Err(Error::Construction("Geom_Parabola"));
        }
        Ok(Parabola { pos: a2, focal_length: focal })
    }
    /// Geom_Parabola(D, F): from the directrix and the focus.
    pub fn from_directrix_focus(d: &Ax1, f: &Pnt) -> Result<Parabola> {
        let prb = Parab::from_directrix_focus(d, f)?;
        Ok(Parabola { pos: *prb.position(), focal_length: prb.focal() })
    }
    pub fn focal(&self) -> f64 {
        self.focal_length
    }
    pub fn set_focal(&mut self, focal: f64) -> Result<()> {
        if focal < 0.0 {
            return Err(Error::Construction("Geom_Parabola::SetFocal"));
        }
        self.focal_length = focal;
        Ok(())
    }
    pub fn set_parab(&mut self, p: &Parab) {
        self.focal_length = p.focal();
        self.pos = *p.position();
    }
    pub fn parab(&self) -> Parab {
        Parab::new(self.pos, self.focal_length).expect("focal >= 0")
    }
    pub fn eccentricity(&self) -> f64 {
        1.0
    }
    pub fn parameter(&self) -> f64 {
        2.0 * self.focal_length
    }
    pub fn focus(&self) -> Pnt {
        let p = self.pos.location();
        let d = self.pos.x_direction().xyz();
        let f = self.focal_length;
        Pnt::new(p.x() + f * d.x, p.y() + f * d.y, p.z() + f * d.z)
    }
}

impl GeomCurve for Parabola {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt> {
        Ok(elclib::parabola_value(u, &self.pos, self.focal_length))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<CurveD1> {
        let (p, d1) = elclib::parabola_d1(u, &self.pos, self.focal_length);
        Ok(CurveD1 { p, d1 })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<CurveD2> {
        let (p, d1, d2) = elclib::parabola_d2(u, &self.pos, self.focal_length);
        Ok(CurveD2 { p, d1, d2 })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<CurveD3> {
        let (p, d1, d2) = elclib::parabola_d2(u, &self.pos, self.focal_length);
        Ok(CurveD3 { p, d1, d2, d3: Vec3::new(0.0, 0.0, 0.0) })
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        Ok(elclib::parabola_dn(u, &self.pos, self.focal_length, n))
    }
    fn first_parameter(&self) -> f64 {
        -precision::infinite()
    }
    fn last_parameter(&self) -> f64 {
        precision::infinite()
    }
    fn is_closed(&self) -> bool {
        false
    }
    fn is_periodic(&self) -> bool {
        false
    }
    fn reversed_parameter(&self, u: f64) -> f64 {
        -u
    }
    fn transformed_parameter(&self, u: f64, t: &Trsf) -> f64 {
        if precision::is_infinite(u) {
            return u;
        }
        u * t.scale_factor().abs()
    }
    fn parametric_transformation(&self, t: &Trsf) -> f64 {
        t.scale_factor().abs()
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.focal_length *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    conic_trait_common!();
}
