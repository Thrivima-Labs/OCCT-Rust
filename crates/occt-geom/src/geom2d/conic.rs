//! Geom2d_Conic and its subclasses Geom2d_Circle, Geom2d_Ellipse, Geom2d_Hyperbola, Geom2d_Parabola
//! (Geom2d_Conic.cxx, Geom2d_Circle.cxx, Geom2d_Ellipse.cxx, Geom2d_Hyperbola.cxx, Geom2d_Parabola.cxx).
//!
//! The constructors' checks are explicit `throw`s in OCCT, so they hold in release OCCT too.

use std::f64::consts::PI;

use occt_gp::{elclib, gp, precision, Ax22d, Ax2d, Circ2d, Elips2d, Hypr2d, Parab2d, Pnt2d, Trsf2d, Vec2d};

use crate::geom2d::GeomCurve2d;
use crate::{Curve2dD1, Curve2dD2, Curve2dD3, Error, Result, Shape};

macro_rules! conic_common {
    ($t:ty) => {
        impl $t {
            /// Geom2d_Conic::Position.
            pub fn position(&self) -> &Ax22d {
                &self.pos
            }
            /// Geom2d_Conic::SetAxis.
            pub fn set_axis(&mut self, a: &Ax22d) {
                self.pos.set_axis(a);
            }
            pub fn set_x_axis(&mut self, a: &Ax2d) {
                self.pos.set_x_axis(a);
            }
            pub fn set_y_axis(&mut self, a: &Ax2d) {
                self.pos.set_y_axis(a);
            }
            pub fn location(&self) -> &Pnt2d {
                self.pos.location()
            }
            pub fn set_location(&mut self, p: Pnt2d) {
                self.pos.set_location(p);
            }
            /// Geom2d_Conic::XAxis.
            pub fn x_axis(&self) -> Ax2d {
                Ax2d::new(*self.pos.location(), *self.pos.x_direction())
            }
            /// Geom2d_Conic::YAxis.
            pub fn y_axis(&self) -> Ax2d {
                Ax2d::new(*self.pos.location(), *self.pos.y_direction())
            }
        }
    };
}

/// Geom2d_Conic::Reverse: flips the Y direction (the sense of parametrisation).
#[inline]
fn conic_reverse(pos: &mut Ax22d) {
    let temp = pos.y_direction().reversed();
    let a = Ax22d::new(*pos.location(), *pos.x_direction(), temp);
    pos.set_axis(&a);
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

/// Geom2d_Circle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Circle2d {
    pos: Ax22d,
    radius: f64,
}
conic_common!(Circle2d);

impl Circle2d {
    pub fn from_circ2d(c: &Circ2d) -> Circle2d {
        Circle2d { pos: *c.axis(), radius: c.radius() }
    }
    /// Geom2d_Circle(A, Radius, Sense): Standard_ConstructionError when Radius < 0.
    pub fn new(a: &Ax2d, radius: f64, sense: bool) -> Result<Circle2d> {
        if radius < 0.0 {
            return Err(Error::Construction("Geom2d_Circle"));
        }
        Ok(Circle2d { pos: Ax22d::from_ax2d(a, sense), radius })
    }
    /// Geom2d_Circle(A22, Radius).
    pub fn from_ax22d(a: Ax22d, radius: f64) -> Result<Circle2d> {
        if radius < 0.0 {
            return Err(Error::Construction("Geom2d_Circle"));
        }
        Ok(Circle2d { pos: a, radius })
    }
    pub fn radius(&self) -> f64 {
        self.radius
    }
    pub fn set_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("Geom2d_Circle::SetRadius"));
        }
        self.radius = r;
        Ok(())
    }
    pub fn set_circ2d(&mut self, c: &Circ2d) {
        self.radius = c.radius();
        self.pos = *c.axis();
    }
    pub fn circ2d(&self) -> Circ2d {
        Circ2d::from_parts_unchecked(self.pos, self.radius)
    }
    pub fn eccentricity(&self) -> f64 {
        0.0
    }
}

impl GeomCurve2d for Circle2d {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt2d> {
        Ok(elclib::circle_value_2d(u, &self.pos, self.radius))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<Curve2dD1> {
        let (p, d1) = elclib::circle_d1_2d(u, &self.pos, self.radius);
        Ok(Curve2dD1 { p, d1 })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<Curve2dD2> {
        let (p, d1, d2) = elclib::circle_d2_2d(u, &self.pos, self.radius);
        Ok(Curve2dD2 { p, d1, d2 })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<Curve2dD3> {
        let (p, d1, d2, d3) = elclib::circle_d3_2d(u, &self.pos, self.radius);
        Ok(Curve2dD3 { p, d1, d2, d3 })
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec2d> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        Ok(elclib::circle_dn_2d(u, &self.pos, self.radius, n))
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
    fn transform(&mut self, t: &Trsf2d) -> Result<()> {
        self.radius *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    conic_trait_common!();
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom2d_Ellipse.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ellipse2d {
    pos: Ax22d,
    major_radius: f64,
    minor_radius: f64,
}
conic_common!(Ellipse2d);

impl Ellipse2d {
    pub fn from_elips2d(e: &Elips2d) -> Ellipse2d {
        Ellipse2d { pos: *e.axis(), major_radius: e.major_radius(), minor_radius: e.minor_radius() }
    }
    /// Geom2d_Ellipse(MajorAxis, Major, Minor, Sense): Standard_ConstructionError when Major < Minor or Minor < 0.
    pub fn new(major_axis: &Ax2d, major_radius: f64, minor_radius: f64, sense: bool) -> Result<Ellipse2d> {
        if major_radius < minor_radius || minor_radius < 0.0 {
            return Err(Error::Construction("Geom2d_Ellipse"));
        }
        Ok(Ellipse2d { pos: Ax22d::from_ax2d(major_axis, sense), major_radius, minor_radius })
    }
    /// Geom2d_Ellipse(Axis, Major, Minor).
    pub fn from_ax22d(a: Ax22d, major_radius: f64, minor_radius: f64) -> Result<Ellipse2d> {
        if major_radius < minor_radius || minor_radius < 0.0 {
            return Err(Error::Construction("Geom2d_Ellipse"));
        }
        Ok(Ellipse2d { pos: a, major_radius, minor_radius })
    }
    pub fn major_radius(&self) -> f64 {
        self.major_radius
    }
    pub fn minor_radius(&self) -> f64 {
        self.minor_radius
    }
    pub fn set_major_radius(&mut self, r: f64) -> Result<()> {
        if r < self.minor_radius {
            return Err(Error::Construction("Geom2d_Ellipse::SetMajorRadius"));
        }
        self.major_radius = r;
        Ok(())
    }
    pub fn set_minor_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 || self.major_radius < r {
            return Err(Error::Construction("Geom2d_Ellipse::SetMinorRadius"));
        }
        self.minor_radius = r;
        Ok(())
    }
    pub fn set_elips2d(&mut self, e: &Elips2d) {
        self.major_radius = e.major_radius();
        self.minor_radius = e.minor_radius();
        self.pos = *e.axis();
    }
    pub fn elips2d(&self) -> Elips2d {
        Elips2d::from_parts_unchecked(self.pos, self.major_radius, self.minor_radius)
    }
    pub fn directrix1(&self) -> Result<Ax2d> {
        Ok(self.elips2d().directrix1()?)
    }
    pub fn directrix2(&self) -> Result<Ax2d> {
        Ok(self.elips2d().directrix2()?)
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
    pub fn focus1(&self) -> Pnt2d {
        let c = (self.major_radius * self.major_radius - self.minor_radius * self.minor_radius).sqrt();
        let (p, d) = (self.pos.location(), self.pos.x_direction());
        Pnt2d::new(p.x() + c * d.x(), p.y() + c * d.y())
    }
    pub fn focus2(&self) -> Pnt2d {
        let c = (self.major_radius * self.major_radius - self.minor_radius * self.minor_radius).sqrt();
        let (p, d) = (self.pos.location(), self.pos.x_direction());
        Pnt2d::new(p.x() - c * d.x(), p.y() - c * d.y())
    }
    pub fn parameter(&self) -> f64 {
        if self.major_radius == 0.0 {
            0.0
        } else {
            (self.minor_radius * self.minor_radius) / self.major_radius
        }
    }
}

impl GeomCurve2d for Ellipse2d {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt2d> {
        Ok(elclib::ellipse_value_2d(u, &self.pos, self.major_radius, self.minor_radius))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<Curve2dD1> {
        let (p, d1) = elclib::ellipse_d1_2d(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(Curve2dD1 { p, d1 })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<Curve2dD2> {
        let (p, d1, d2) = elclib::ellipse_d2_2d(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(Curve2dD2 { p, d1, d2 })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<Curve2dD3> {
        let (p, d1, d2, d3) = elclib::ellipse_d3_2d(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(Curve2dD3 { p, d1, d2, d3 })
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec2d> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        Ok(elclib::ellipse_dn_2d(u, &self.pos, self.major_radius, self.minor_radius, n))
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
    fn transform(&mut self, t: &Trsf2d) -> Result<()> {
        self.major_radius *= t.scale_factor().abs();
        self.minor_radius *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    conic_trait_common!();
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom2d_Hyperbola.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hyperbola2d {
    pos: Ax22d,
    major_radius: f64,
    minor_radius: f64,
}
conic_common!(Hyperbola2d);

impl Hyperbola2d {
    pub fn from_hypr2d(h: &Hypr2d) -> Hyperbola2d {
        Hyperbola2d { pos: *h.axis(), major_radius: h.major_radius(), minor_radius: h.minor_radius() }
    }
    /// Geom2d_Hyperbola(A, Major, Minor, Sense): Standard_ConstructionError when a radius is negative.
    pub fn new(a: &Ax2d, major_radius: f64, minor_radius: f64, sense: bool) -> Result<Hyperbola2d> {
        if major_radius < 0.0 || minor_radius < 0.0 {
            return Err(Error::Construction("Geom2d_Hyperbola"));
        }
        Ok(Hyperbola2d { pos: Ax22d::from_ax2d(a, sense), major_radius, minor_radius })
    }
    pub fn from_ax22d(a: Ax22d, major_radius: f64, minor_radius: f64) -> Result<Hyperbola2d> {
        if major_radius < 0.0 || minor_radius < 0.0 {
            return Err(Error::Construction("Geom2d_Hyperbola"));
        }
        Ok(Hyperbola2d { pos: a, major_radius, minor_radius })
    }
    pub fn major_radius(&self) -> f64 {
        self.major_radius
    }
    pub fn minor_radius(&self) -> f64 {
        self.minor_radius
    }
    pub fn set_major_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("Geom2d_Hyperbola::SetMajorRadius"));
        }
        self.major_radius = r;
        Ok(())
    }
    pub fn set_minor_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("Geom2d_Hyperbola::SetMinorRadius"));
        }
        self.minor_radius = r;
        Ok(())
    }
    pub fn set_hypr2d(&mut self, h: &Hypr2d) {
        self.major_radius = h.major_radius();
        self.minor_radius = h.minor_radius();
        self.pos = *h.axis();
    }
    pub fn hypr2d(&self) -> Hypr2d {
        Hypr2d::from_parts_unchecked(self.pos, self.major_radius, self.minor_radius)
    }
    pub fn asymptote1(&self) -> Result<Ax2d> {
        Ok(self.hypr2d().asymptote1()?)
    }
    pub fn asymptote2(&self) -> Result<Ax2d> {
        Ok(self.hypr2d().asymptote2()?)
    }
    pub fn conjugate_branch1(&self) -> Hypr2d {
        self.hypr2d().conjugate_branch1()
    }
    pub fn conjugate_branch2(&self) -> Hypr2d {
        self.hypr2d().conjugate_branch2()
    }
    pub fn directrix1(&self) -> Result<Ax2d> {
        Ok(self.hypr2d().directrix1()?)
    }
    pub fn directrix2(&self) -> Result<Ax2d> {
        Ok(self.hypr2d().directrix2()?)
    }
    pub fn other_branch(&self) -> Hypr2d {
        self.hypr2d().other_branch()
    }
    /// Standard_DomainError when Major <= Resolution (compiled out of release OCCT: inf/NaN there).
    pub fn eccentricity(&self) -> Result<f64> {
        if self.major_radius <= gp::resolution() {
            return Err(Error::Domain("Geom2d_Hyperbola::Eccentricity"));
        }
        Ok((self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt() / self.major_radius)
    }
    pub fn focal(&self) -> f64 {
        2.0 * (self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt()
    }
    pub fn focus1(&self) -> Pnt2d {
        let c = (self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt();
        let mut pxy = self.pos.x_direction().xy();
        pxy.multiply(c);
        pxy += self.pos.location().xy();
        Pnt2d::from_xy(pxy)
    }
    pub fn focus2(&self) -> Pnt2d {
        let c = (self.major_radius * self.major_radius + self.minor_radius * self.minor_radius).sqrt();
        let mut pxy = self.pos.x_direction().xy();
        pxy.multiply(-c);
        pxy += self.pos.location().xy();
        Pnt2d::from_xy(pxy)
    }
    /// Standard_DomainError when Major <= Resolution (compiled out of release OCCT).
    pub fn parameter(&self) -> Result<f64> {
        if self.major_radius <= gp::resolution() {
            return Err(Error::Domain("Geom2d_Hyperbola::Parameter"));
        }
        Ok((self.minor_radius * self.minor_radius) / self.major_radius)
    }
}

impl GeomCurve2d for Hyperbola2d {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt2d> {
        Ok(elclib::hyperbola_value_2d(u, &self.pos, self.major_radius, self.minor_radius))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<Curve2dD1> {
        let (p, d1) = elclib::hyperbola_d1_2d(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(Curve2dD1 { p, d1 })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<Curve2dD2> {
        let (p, d1, d2) = elclib::hyperbola_d2_2d(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(Curve2dD2 { p, d1, d2 })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<Curve2dD3> {
        let (p, d1, d2, d3) = elclib::hyperbola_d3_2d(u, &self.pos, self.major_radius, self.minor_radius);
        Ok(Curve2dD3 { p, d1, d2, d3 })
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec2d> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        Ok(elclib::hyperbola_dn_2d(u, &self.pos, self.major_radius, self.minor_radius, n))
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
    fn transform(&mut self, t: &Trsf2d) -> Result<()> {
        self.major_radius *= t.scale_factor().abs();
        self.minor_radius *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    conic_trait_common!();
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom2d_Parabola.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Parabola2d {
    pos: Ax22d,
    focal_length: f64,
}
conic_common!(Parabola2d);

impl Parabola2d {
    pub fn from_parab2d(p: &Parab2d) -> Parabola2d {
        Parabola2d { pos: *p.axis(), focal_length: p.focal() }
    }
    /// Geom2d_Parabola(MirrorAxis, Focal, Sense): Standard_ConstructionError when Focal < 0.
    pub fn new(mirror_axis: &Ax2d, focal: f64, sense: bool) -> Result<Parabola2d> {
        if focal < 0.0 {
            return Err(Error::Construction("Geom2d_Parabola"));
        }
        Ok(Parabola2d { pos: Ax22d::from_ax2d(mirror_axis, sense), focal_length: focal })
    }
    pub fn from_ax22d(a: Ax22d, focal: f64) -> Result<Parabola2d> {
        if focal < 0.0 {
            return Err(Error::Construction("Geom2d_Parabola"));
        }
        Ok(Parabola2d { pos: a, focal_length: focal })
    }
    /// Geom2d_Parabola(D, F): from the directrix and the focus (gp_Parab2d(D, F), Sense = true).
    pub fn from_directrix_focus(d: &Ax2d, f: &Pnt2d) -> Parabola2d {
        let prb = Parab2d::from_directrix_focus(d, f, true);
        Parabola2d { pos: *prb.axis(), focal_length: prb.focal() }
    }
    pub fn focal(&self) -> f64 {
        self.focal_length
    }
    pub fn set_focal(&mut self, focal: f64) -> Result<()> {
        if focal < 0.0 {
            return Err(Error::Construction("Geom2d_Parabola::SetFocal"));
        }
        self.focal_length = focal;
        Ok(())
    }
    pub fn set_parab2d(&mut self, p: &Parab2d) {
        self.focal_length = p.focal();
        self.pos = *p.axis();
    }
    pub fn parab2d(&self) -> Parab2d {
        Parab2d::from_parts_unchecked(self.pos, self.focal_length)
    }
    pub fn directrix(&self) -> Ax2d {
        self.parab2d().directrix()
    }
    pub fn eccentricity(&self) -> f64 {
        1.0
    }
    pub fn parameter(&self) -> f64 {
        2.0 * self.focal_length
    }
    pub fn focus(&self) -> Pnt2d {
        let mut pxy = self.pos.x_direction().xy();
        pxy.multiply(self.focal_length);
        pxy += self.pos.location().xy();
        Pnt2d::from_xy(pxy)
    }
}

impl GeomCurve2d for Parabola2d {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt2d> {
        Ok(elclib::parabola_value_2d(u, &self.pos, self.focal_length))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<Curve2dD1> {
        let (p, d1) = elclib::parabola_d1_2d(u, &self.pos, self.focal_length);
        Ok(Curve2dD1 { p, d1 })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<Curve2dD2> {
        let (p, d1, d2) = elclib::parabola_d2_2d(u, &self.pos, self.focal_length);
        Ok(Curve2dD2 { p, d1, d2 })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<Curve2dD3> {
        let (p, d1, d2) = elclib::parabola_d2_2d(u, &self.pos, self.focal_length);
        Ok(Curve2dD3 { p, d1, d2, d3: Vec2d::new(0.0, 0.0) })
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec2d> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        Ok(elclib::parabola_dn_2d(u, &self.pos, self.focal_length, n))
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
    fn transformed_parameter(&self, u: f64, t: &Trsf2d) -> f64 {
        if precision::is_infinite(u) {
            return u;
        }
        u * t.scale_factor().abs()
    }
    fn parametric_transformation(&self, t: &Trsf2d) -> f64 {
        t.scale_factor().abs()
    }
    fn transform(&mut self, t: &Trsf2d) -> Result<()> {
        self.focal_length *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    conic_trait_common!();
}
