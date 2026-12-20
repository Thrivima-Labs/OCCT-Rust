//! Geom2d (TKG2d): the 2D curves. [`GeomCurve2d`] is the virtual interface of Geom2d_Curve (Geom2d_Curve.hxx/.cxx,
//! Geom2d_Geometry.cxx for the moves); [`Curve2d`] the closed enum of the concrete kinds.

use std::sync::Arc;

use occt_gp::{Ax2d, Pnt2d, Trsf2d, Vec2d};

use crate::{Curve2dD1, Curve2dD2, Curve2dD3, Error, Result, Shape};

pub mod line;
pub mod conic;
pub mod bezier;
pub mod bspline;
pub mod trimmed;
pub mod offset;

pub use bezier::BezierCurve2d;
pub use bspline::BSplineCurve2d;
pub use conic::{Circle2d, Ellipse2d, Hyperbola2d, Parabola2d};
pub use line::Line2d;
pub use offset::OffsetCurve2d;
pub use trimmed::TrimmedCurve2d;

/// The virtual interface of Geom2d_Curve.
pub trait GeomCurve2d {
    fn d0(&self, u: f64) -> Result<Pnt2d>;
    fn d1(&self, u: f64) -> Result<Curve2dD1>;
    fn d2(&self, u: f64) -> Result<Curve2dD2>;
    fn d3(&self, u: f64) -> Result<Curve2dD3>;
    /// Geom2d_Curve::EvalDN (`n >= 1`, else Geom2d_UndefinedDerivative).
    fn dn(&self, u: f64, n: i32) -> Result<Vec2d>;
    fn first_parameter(&self) -> f64;
    fn last_parameter(&self) -> f64;
    fn is_closed(&self) -> bool;
    fn is_periodic(&self) -> bool;
    /// Geom2d_Curve::Period (Standard_NoSuchObject when not periodic; compiled out of release OCCT).
    fn period(&self) -> Result<f64> {
        if !self.is_periodic() {
            return Err(Error::NoSuchObject("Geom2d_Curve::Period"));
        }
        Ok(self.last_parameter() - self.first_parameter())
    }
    fn continuity(&self) -> Shape;
    fn is_cn(&self, n: i32) -> Result<bool>;
    fn reversed_parameter(&self, u: f64) -> f64;
    /// Geom2d_Curve::TransformedParameter (default: `u`).
    fn transformed_parameter(&self, u: f64, _t: &Trsf2d) -> f64 {
        u
    }
    /// Geom2d_Curve::ParametricTransformation (default: 1).
    fn parametric_transformation(&self, _t: &Trsf2d) -> f64 {
        1.0
    }
    fn reverse(&mut self);
    fn transform(&mut self, t: &Trsf2d) -> Result<()>;

    fn mirror(&mut self, p: &Pnt2d) -> Result<()> {
        let mut t = Trsf2d::new();
        t.set_mirror(p);
        self.transform(&t)
    }
    fn mirror_ax2d(&mut self, a: &Ax2d) -> Result<()> {
        let mut t = Trsf2d::new();
        t.set_mirror_ax2d(a);
        self.transform(&t)
    }
    fn rotate(&mut self, p: &Pnt2d, ang: f64) -> Result<()> {
        let mut t = Trsf2d::new();
        t.set_rotation(p, ang);
        self.transform(&t)
    }
    fn scale(&mut self, p: &Pnt2d, s: f64) -> Result<()> {
        let mut t = Trsf2d::new();
        t.set_scale(p, s);
        self.transform(&t)
    }
    fn translate(&mut self, v: &Vec2d) -> Result<()> {
        let mut t = Trsf2d::new();
        t.set_translation(v);
        self.transform(&t)
    }
    fn translate_2p(&mut self, p1: &Pnt2d, p2: &Pnt2d) -> Result<()> {
        self.translate(&Vec2d::from_points(p1, p2))
    }
    #[inline]
    fn value(&self, u: f64) -> Result<Pnt2d> {
        self.d0(u)
    }
}

/// A Geom2d curve of any kind.
#[derive(Clone, Debug)]
pub enum Curve2d {
    Line(Line2d),
    Circle(Circle2d),
    Ellipse(Ellipse2d),
    Hyperbola(Hyperbola2d),
    Parabola(Parabola2d),
    Bezier(BezierCurve2d),
    BSpline(BSplineCurve2d),
    Trimmed(TrimmedCurve2d),
    Offset(OffsetCurve2d),
}

/// `Handle(Geom2d_Curve)`.
pub type HCurve2d = Arc<Curve2d>;

macro_rules! dispatch {
    ($s:expr, $c:ident => $e:expr) => {
        match $s {
            Curve2d::Line($c) => $e,
            Curve2d::Circle($c) => $e,
            Curve2d::Ellipse($c) => $e,
            Curve2d::Hyperbola($c) => $e,
            Curve2d::Parabola($c) => $e,
            Curve2d::Bezier($c) => $e,
            Curve2d::BSpline($c) => $e,
            Curve2d::Trimmed($c) => $e,
            Curve2d::Offset($c) => $e,
        }
    };
}

impl GeomCurve2d for Curve2d {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt2d> {
        dispatch!(self, c => c.d0(u))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<Curve2dD1> {
        dispatch!(self, c => c.d1(u))
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<Curve2dD2> {
        dispatch!(self, c => c.d2(u))
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<Curve2dD3> {
        dispatch!(self, c => c.d3(u))
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec2d> {
        dispatch!(self, c => c.dn(u, n))
    }
    fn first_parameter(&self) -> f64 {
        dispatch!(self, c => c.first_parameter())
    }
    fn last_parameter(&self) -> f64 {
        dispatch!(self, c => c.last_parameter())
    }
    fn is_closed(&self) -> bool {
        dispatch!(self, c => c.is_closed())
    }
    fn is_periodic(&self) -> bool {
        dispatch!(self, c => c.is_periodic())
    }
    fn period(&self) -> Result<f64> {
        dispatch!(self, c => c.period())
    }
    fn continuity(&self) -> Shape {
        dispatch!(self, c => c.continuity())
    }
    fn is_cn(&self, n: i32) -> Result<bool> {
        dispatch!(self, c => c.is_cn(n))
    }
    fn reversed_parameter(&self, u: f64) -> f64 {
        dispatch!(self, c => c.reversed_parameter(u))
    }
    fn transformed_parameter(&self, u: f64, t: &Trsf2d) -> f64 {
        dispatch!(self, c => c.transformed_parameter(u, t))
    }
    fn parametric_transformation(&self, t: &Trsf2d) -> f64 {
        dispatch!(self, c => c.parametric_transformation(t))
    }
    fn reverse(&mut self) {
        dispatch!(self, c => c.reverse())
    }
    fn transform(&mut self, t: &Trsf2d) -> Result<()> {
        dispatch!(self, c => c.transform(t))
    }
}

impl Curve2d {
    pub fn reversed(&self) -> Curve2d {
        let mut c = self.clone();
        c.reverse();
        c
    }
    pub fn transformed(&self, t: &Trsf2d) -> Result<Curve2d> {
        let mut c = self.clone();
        c.transform(t)?;
        Ok(c)
    }
    pub fn type_name(&self) -> &'static str {
        match self {
            Curve2d::Line(_) => "Geom2d_Line",
            Curve2d::Circle(_) => "Geom2d_Circle",
            Curve2d::Ellipse(_) => "Geom2d_Ellipse",
            Curve2d::Hyperbola(_) => "Geom2d_Hyperbola",
            Curve2d::Parabola(_) => "Geom2d_Parabola",
            Curve2d::Bezier(_) => "Geom2d_BezierCurve",
            Curve2d::BSpline(_) => "Geom2d_BSplineCurve",
            Curve2d::Trimmed(_) => "Geom2d_TrimmedCurve",
            Curve2d::Offset(_) => "Geom2d_OffsetCurve",
        }
    }
}

macro_rules! from_kind {
    ($($v:ident($t:ty)),*) => {$(
        impl From<$t> for Curve2d {
            #[inline]
            fn from(c: $t) -> Curve2d {
                Curve2d::$v(c)
            }
        }
    )*};
}
from_kind!(
    Line(Line2d),
    Circle(Circle2d),
    Ellipse(Ellipse2d),
    Hyperbola(Hyperbola2d),
    Parabola(Parabola2d),
    Bezier(BezierCurve2d),
    BSpline(BSplineCurve2d),
    Trimmed(TrimmedCurve2d),
    Offset(OffsetCurve2d)
);
