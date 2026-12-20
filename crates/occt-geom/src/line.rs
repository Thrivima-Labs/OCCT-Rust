//! Geom_Line (Geom_Line.cxx).

use occt_gp::{elclib, precision, Ax1, Dir, Lin, Pnt, Trsf, Vec3};

use crate::{CurveD1, CurveD2, CurveD3, Error, GeomCurve, Result, Shape};

/// Geom_Line: an infinite line, parameter = signed distance from the location along the direction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line {
    pos: Ax1,
}

impl Line {
    pub fn new(a: Ax1) -> Line {
        Line { pos: a }
    }
    pub fn from_lin(l: &Lin) -> Line {
        Line { pos: *l.position() }
    }
    pub fn from_pnt_dir(p: Pnt, v: Dir) -> Line {
        Line { pos: Ax1::new(p, v) }
    }
    pub fn set_direction(&mut self, v: Dir) {
        self.pos.set_direction(v);
    }
    pub fn set_lin(&mut self, l: &Lin) {
        self.pos = *l.position();
    }
    pub fn set_location(&mut self, p: Pnt) {
        self.pos.set_location(p);
    }
    pub fn set_position(&mut self, a1: Ax1) {
        self.pos = a1;
    }
    pub fn position(&self) -> &Ax1 {
        &self.pos
    }
    pub fn lin(&self) -> Lin {
        Lin::new(self.pos)
    }
}

impl GeomCurve for Line {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt> {
        Ok(elclib::line_value(u, &self.pos))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<CurveD1> {
        let (p, d1) = elclib::line_d1(u, &self.pos);
        Ok(CurveD1 { p, d1 })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<CurveD2> {
        let (p, d1) = elclib::line_d1(u, &self.pos);
        Ok(CurveD2 { p, d1, d2: Vec3::new(0.0, 0.0, 0.0) })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<CurveD3> {
        let (p, d1) = elclib::line_d1(u, &self.pos);
        Ok(CurveD3 { p, d1, d2: Vec3::new(0.0, 0.0, 0.0), d3: Vec3::new(0.0, 0.0, 0.0) })
    }
    #[inline]
    fn dn(&self, _u: f64, n: i32) -> Result<Vec3> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        if n == 1 {
            Ok(Vec3::from_dir(self.pos.direction()))
        } else {
            Ok(Vec3::new(0.0, 0.0, 0.0))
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
    fn transformed_parameter(&self, u: f64, t: &Trsf) -> f64 {
        if precision::is_infinite(u) {
            return u;
        }
        u * t.scale_factor().abs()
    }
    fn parametric_transformation(&self, t: &Trsf) -> f64 {
        t.scale_factor().abs()
    }
    fn reverse(&mut self) {
        self.pos.reverse();
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.pos.transform(t);
        Ok(())
    }
}
