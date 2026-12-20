//! Geom2d_Line (Geom2d_Line.cxx).

use occt_gp::{elclib, precision, Ax2d, Dir2d, Lin2d, Pnt2d, Trsf2d, Vec2d};

use crate::geom2d::GeomCurve2d;
use crate::{Curve2dD1, Curve2dD2, Curve2dD3, Error, Result, Shape};

/// Geom2d_Line: an infinite 2D line, parameter = signed distance from the location along the direction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line2d {
    pos: Ax2d,
}

impl Line2d {
    pub fn new(a: Ax2d) -> Line2d {
        Line2d { pos: a }
    }
    pub fn from_lin2d(l: &Lin2d) -> Line2d {
        Line2d { pos: *l.position() }
    }
    pub fn from_pnt_dir(p: Pnt2d, v: Dir2d) -> Line2d {
        Line2d { pos: Ax2d::new(p, v) }
    }
    pub fn set_direction(&mut self, v: Dir2d) {
        self.pos.set_direction(v);
    }
    pub fn direction(&self) -> &Dir2d {
        self.pos.direction()
    }
    pub fn set_lin2d(&mut self, l: &Lin2d) {
        self.pos = *l.position();
    }
    pub fn set_location(&mut self, p: Pnt2d) {
        self.pos.set_location(p);
    }
    pub fn location(&self) -> &Pnt2d {
        self.pos.location()
    }
    pub fn set_position(&mut self, a: Ax2d) {
        self.pos = a;
    }
    pub fn position(&self) -> &Ax2d {
        &self.pos
    }
    pub fn lin2d(&self) -> Lin2d {
        Lin2d::from_ax2d(self.pos)
    }
    /// Geom2d_Line::Distance.
    pub fn distance(&self, p: &Pnt2d) -> f64 {
        Lin2d::from_ax2d(self.pos).distance(p)
    }
}

impl GeomCurve2d for Line2d {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt2d> {
        Ok(elclib::line_value_2d(u, &self.pos))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<Curve2dD1> {
        let (p, d1) = elclib::line_d1_2d(u, &self.pos);
        Ok(Curve2dD1 { p, d1 })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<Curve2dD2> {
        let (p, d1) = elclib::line_d1_2d(u, &self.pos);
        Ok(Curve2dD2 { p, d1, d2: Vec2d::new(0.0, 0.0) })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<Curve2dD3> {
        let (p, d1) = elclib::line_d1_2d(u, &self.pos);
        Ok(Curve2dD3 { p, d1, d2: Vec2d::new(0.0, 0.0), d3: Vec2d::new(0.0, 0.0) })
    }
    #[inline]
    fn dn(&self, _u: f64, n: i32) -> Result<Vec2d> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        if n == 1 {
            Ok(Vec2d::from_dir(self.pos.direction()))
        } else {
            Ok(Vec2d::new(0.0, 0.0))
        }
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
    fn continuity(&self) -> Shape {
        Shape::CN
    }
    fn is_cn(&self, _n: i32) -> Result<bool> {
        Ok(true)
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
    fn reverse(&mut self) {
        self.pos.reverse();
    }
    fn transform(&mut self, t: &Trsf2d) -> Result<()> {
        self.pos.transform(t);
        Ok(())
    }
}
