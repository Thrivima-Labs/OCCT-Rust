//! Geom_Curve: the abstract 3D curve (Geom_Curve.hxx/.cxx, Geom_Geometry.cxx for the moves) as a trait implemented
//! by every concrete curve, and [`Curve`], the closed enum of OCCT's curve kinds that the rest of the port stores
//! (behind `Arc` where OCCT shares a `Handle(Geom_Curve)`). See docs/occt-geom.md for why an enum.

use std::sync::Arc;

use occt_gp::{Ax1, Ax2, Pnt, Trsf, Vec3};

use crate::{
    BSplineCurve, BezierCurve, Circle, CurveD1, CurveD2, CurveD3, Ellipse, Error, Hyperbola, Line, OffsetCurve,
    Parabola, Result, Shape, TrimmedCurve,
};

/// The virtual interface of Geom_Curve. Every concrete curve implements it; so does [`Curve`] (by `match`).
pub trait GeomCurve {
    /// Geom_Curve::EvalD0 (D0 / Value).
    fn d0(&self, u: f64) -> Result<Pnt>;
    /// Geom_Curve::EvalD1.
    fn d1(&self, u: f64) -> Result<CurveD1>;
    /// Geom_Curve::EvalD2.
    fn d2(&self, u: f64) -> Result<CurveD2>;
    /// Geom_Curve::EvalD3.
    fn d3(&self, u: f64) -> Result<CurveD3>;
    /// Geom_Curve::EvalDN (`n >= 1`, else Geom_UndefinedDerivative).
    fn dn(&self, u: f64, n: i32) -> Result<Vec3>;
    fn first_parameter(&self) -> f64;
    fn last_parameter(&self) -> f64;
    fn is_closed(&self) -> bool;
    fn is_periodic(&self) -> bool;
    /// Geom_Curve::Period (Standard_NoSuchObject when not periodic; that check is compiled out of release OCCT,
    /// which returns `Last - First`).
    fn period(&self) -> Result<f64> {
        if !self.is_periodic() {
            return Err(Error::NoSuchObject("Geom_Curve::Period"));
        }
        Ok(self.last_parameter() - self.first_parameter())
    }
    fn continuity(&self) -> Shape;
    fn is_cn(&self, n: i32) -> Result<bool>;
    fn reversed_parameter(&self, u: f64) -> f64;
    /// Geom_Curve::TransformedParameter (default: `u`).
    fn transformed_parameter(&self, u: f64, _t: &Trsf) -> f64 {
        u
    }
    /// Geom_Curve::ParametricTransformation (default: 1).
    fn parametric_transformation(&self, _t: &Trsf) -> f64 {
        1.0
    }
    /// Geom_Curve::Reverse.
    fn reverse(&mut self);
    /// Geom_Geometry::Transform.
    fn transform(&mut self, t: &Trsf) -> Result<()>;

    // ---- Geom_Geometry moves, all through Transform like OCCT.
    fn mirror(&mut self, p: &Pnt) -> Result<()> {
        let mut t = Trsf::default();
        t.set_mirror(p);
        self.transform(&t)
    }
    fn mirror_ax1(&mut self, a1: &Ax1) -> Result<()> {
        let mut t = Trsf::default();
        t.set_mirror_ax1(a1);
        self.transform(&t)
    }
    fn mirror_ax2(&mut self, a2: &Ax2) -> Result<()> {
        let mut t = Trsf::default();
        t.set_mirror_ax2(a2);
        self.transform(&t)
    }
    fn rotate(&mut self, a1: &Ax1, ang: f64) -> Result<()> {
        let mut t = Trsf::default();
        t.set_rotation(a1, ang);
        self.transform(&t)
    }
    fn scale(&mut self, p: &Pnt, s: f64) -> Result<()> {
        let mut t = Trsf::default();
        t.set_scale(p, s)?;
        self.transform(&t)
    }
    fn translate(&mut self, v: &Vec3) -> Result<()> {
        let mut t = Trsf::default();
        t.set_translation(v);
        self.transform(&t)
    }
    fn translate_2p(&mut self, p1: &Pnt, p2: &Pnt) -> Result<()> {
        self.translate(&Vec3::from_points(p1, p2))
    }
    /// Geom_Curve::Value.
    #[inline]
    fn value(&self, u: f64) -> Result<Pnt> {
        self.d0(u)
    }
}

/// A Geom curve of any kind (the concrete subclasses of Geom_Curve in TKG3d).
#[derive(Clone, Debug)]
pub enum Curve {
    Line(Line),
    Circle(Circle),
    Ellipse(Ellipse),
    Hyperbola(Hyperbola),
    Parabola(Parabola),
    Bezier(BezierCurve),
    BSpline(BSplineCurve),
    Trimmed(TrimmedCurve),
    Offset(OffsetCurve),
}

/// `Handle(Geom_Curve)`: shared, immutable geometry. Mutate through `Arc::make_mut` (copy on write).
pub type HCurve = Arc<Curve>;

macro_rules! dispatch {
    ($s:expr, $c:ident => $e:expr) => {
        match $s {
            Curve::Line($c) => $e,
            Curve::Circle($c) => $e,
            Curve::Ellipse($c) => $e,
            Curve::Hyperbola($c) => $e,
            Curve::Parabola($c) => $e,
            Curve::Bezier($c) => $e,
            Curve::BSpline($c) => $e,
            Curve::Trimmed($c) => $e,
            Curve::Offset($c) => $e,
        }
    };
}

impl GeomCurve for Curve {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt> {
        dispatch!(self, c => c.d0(u))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<CurveD1> {
        dispatch!(self, c => c.d1(u))
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<CurveD2> {
        dispatch!(self, c => c.d2(u))
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<CurveD3> {
        dispatch!(self, c => c.d3(u))
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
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
    fn transformed_parameter(&self, u: f64, t: &Trsf) -> f64 {
        dispatch!(self, c => c.transformed_parameter(u, t))
    }
    fn parametric_transformation(&self, t: &Trsf) -> f64 {
        dispatch!(self, c => c.parametric_transformation(t))
    }
    fn reverse(&mut self) {
        dispatch!(self, c => c.reverse())
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        dispatch!(self, c => c.transform(t))
    }
}

impl Curve {
    /// Geom_Curve::Reversed: a reversed copy.
    pub fn reversed(&self) -> Curve {
        let mut c = self.clone();
        c.reverse();
        c
    }
    /// Geom_Geometry::Transformed.
    pub fn transformed(&self, t: &Trsf) -> Result<Curve> {
        let mut c = self.clone();
        c.transform(t)?;
        Ok(c)
    }
    /// The OCCT class name (`Geom_Line`, ...), handy for tests and debugging.
    pub fn type_name(&self) -> &'static str {
        match self {
            Curve::Line(_) => "Geom_Line",
            Curve::Circle(_) => "Geom_Circle",
            Curve::Ellipse(_) => "Geom_Ellipse",
            Curve::Hyperbola(_) => "Geom_Hyperbola",
            Curve::Parabola(_) => "Geom_Parabola",
            Curve::Bezier(_) => "Geom_BezierCurve",
            Curve::BSpline(_) => "Geom_BSplineCurve",
            Curve::Trimmed(_) => "Geom_TrimmedCurve",
            Curve::Offset(_) => "Geom_OffsetCurve",
        }
    }
}

macro_rules! from_kind {
    ($($v:ident($t:ty)),*) => {$(
        impl From<$t> for Curve {
            #[inline]
            fn from(c: $t) -> Curve {
                Curve::$v(c)
            }
        }
    )*};
}
from_kind!(
    Line(Line),
    Circle(Circle),
    Ellipse(Ellipse),
    Hyperbola(Hyperbola),
    Parabola(Parabola),
    Bezier(BezierCurve),
    BSpline(BSplineCurve),
    Trimmed(TrimmedCurve),
    Offset(OffsetCurve)
);
