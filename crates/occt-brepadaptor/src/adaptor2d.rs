//! Adaptor2d_Curve2d as a closed enum (Geom2dAdaptor_Curve, Adaptor2d_Line2d) and Adaptor2d_Line2d.
//!
//! Port of Adaptor2d_Curve2d.hxx and Adaptor2d_Line2d.cxx (TKG2d). BRepAdaptor_Curve2d is a Geom2dAdaptor_Curve
//! (see `brep_curve2d`); inside a curve on surface it is carried as the `Geom` variant.

use crate::error::{Error, Result};
use occt_geom::geom2d::{BSplineCurve2d, BezierCurve2d};
use occt_geom::{Curve2dD1, Curve2dD2, Curve2dD3, CurveType, Geom2dAdaptorCurve, Shape};
use occt_gp::{elclib, precision, Ax2d, Circ2d, Dir2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt2d, Vec2d};

/// Adaptor2d_Line2d: a line with a parameter range.
#[derive(Clone, Debug)]
pub struct Line2dAdaptor {
    first: f64,
    last: f64,
    ax: Ax2d,
}

impl Default for Line2dAdaptor {
    fn default() -> Self {
        Line2dAdaptor { first: 0.0, last: 0.0, ax: Ax2d::default() }
    }
}

impl Line2dAdaptor {
    /// Adaptor2d_Line2d(P, D, UFirst, ULast).
    pub fn new(p: Pnt2d, d: Dir2d, first: f64, last: f64) -> Line2dAdaptor {
        Line2dAdaptor { first, last, ax: Ax2d::new(p, d) }
    }
    /// Load(gp_Lin2d): infinite range.
    pub fn load(&mut self, l: &Lin2d) {
        self.ax = *l.position();
        self.first = -precision::infinite();
        self.last = precision::infinite();
    }
    /// Load(gp_Lin2d, First, Last).
    pub fn load_with_bounds(&mut self, l: &Lin2d, first: f64, last: f64) {
        self.ax = *l.position();
        self.first = first;
        self.last = last;
    }
    pub fn first_parameter(&self) -> f64 {
        self.first
    }
    pub fn last_parameter(&self) -> f64 {
        self.last
    }
    pub fn trim(&self, first: f64, last: f64) -> Line2dAdaptor {
        let mut l = Line2dAdaptor::default();
        l.load_with_bounds(&Lin2d::from_ax2d(self.ax), first, last);
        l
    }
    pub fn d0(&self, x: f64) -> Pnt2d {
        elclib::line_value_2d(x, &self.ax)
    }
    pub fn d1(&self, x: f64) -> Curve2dD1 {
        let (p, d1) = elclib::line_d1_2d(x, &self.ax);
        Curve2dD1 { p, d1 }
    }
    pub fn line(&self) -> Lin2d {
        Lin2d::from_ax2d(self.ax)
    }
}

/// An Adaptor2d_Curve2d: the 2D curve adaptors the ported algorithms use.
#[derive(Clone, Debug)]
pub enum Curve2dAdaptor {
    /// Geom2dAdaptor_Curve (and BRepAdaptor_Curve2d, which is one).
    Geom(Geom2dAdaptorCurve),
    /// Adaptor2d_Line2d.
    Line(Line2dAdaptor),
}

impl From<Geom2dAdaptorCurve> for Curve2dAdaptor {
    fn from(c: Geom2dAdaptorCurve) -> Self {
        Curve2dAdaptor::Geom(c)
    }
}
impl From<Line2dAdaptor> for Curve2dAdaptor {
    fn from(c: Line2dAdaptor) -> Self {
        Curve2dAdaptor::Line(c)
    }
}

const NSO: Error = Error::NoSuchObject("Adaptor2d_Line2d");

impl Curve2dAdaptor {
    pub fn first_parameter(&self) -> f64 {
        match self {
            Curve2dAdaptor::Geom(c) => c.first_parameter(),
            Curve2dAdaptor::Line(l) => l.first,
        }
    }
    pub fn last_parameter(&self) -> f64 {
        match self {
            Curve2dAdaptor::Geom(c) => c.last_parameter(),
            Curve2dAdaptor::Line(l) => l.last,
        }
    }
    pub fn continuity(&self) -> Result<Shape> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.continuity()?),
            Curve2dAdaptor::Line(_) => Ok(Shape::CN),
        }
    }
    pub fn nb_intervals(&self, s: Shape) -> Result<i32> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.nb_intervals(s)?),
            Curve2dAdaptor::Line(_) => Ok(1),
        }
    }
    /// Intervals(T, S): the NbIntervals + 1 bounds.
    pub fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.intervals(s)?),
            Curve2dAdaptor::Line(l) => Ok(vec![l.first, l.last]),
        }
    }
    pub fn trim(&self, first: f64, last: f64, tol: f64) -> Result<Curve2dAdaptor> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(Curve2dAdaptor::Geom(c.trim(first, last, tol)?)),
            Curve2dAdaptor::Line(l) => Ok(Curve2dAdaptor::Line(l.trim(first, last))),
        }
    }
    pub fn is_closed(&self) -> Result<bool> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.is_closed()?),
            Curve2dAdaptor::Line(_) => Ok(false),
        }
    }
    pub fn is_periodic(&self) -> Result<bool> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.is_periodic()?),
            Curve2dAdaptor::Line(_) => Ok(false),
        }
    }
    pub fn period(&self) -> Result<f64> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.period()?),
            Curve2dAdaptor::Line(_) => Err(NSO),
        }
    }
    #[inline]
    pub fn d0(&self, u: f64) -> Result<Pnt2d> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.d0(u)?),
            Curve2dAdaptor::Line(l) => Ok(l.d0(u)),
        }
    }
    #[inline]
    pub fn value(&self, u: f64) -> Result<Pnt2d> {
        self.d0(u)
    }
    #[inline]
    pub fn d1(&self, u: f64) -> Result<Curve2dD1> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.d1(u)?),
            Curve2dAdaptor::Line(l) => Ok(l.d1(u)),
        }
    }
    #[inline]
    pub fn d2(&self, u: f64) -> Result<Curve2dD2> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.d2(u)?),
            Curve2dAdaptor::Line(l) => {
                let r = l.d1(u);
                Ok(Curve2dD2 { p: r.p, d1: r.d1, d2: Vec2d::new(0., 0.) })
            }
        }
    }
    #[inline]
    pub fn d3(&self, u: f64) -> Result<Curve2dD3> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.d3(u)?),
            Curve2dAdaptor::Line(l) => {
                let r = l.d1(u);
                Ok(Curve2dD3 { p: r.p, d1: r.d1, d2: Vec2d::new(0., 0.), d3: Vec2d::new(0., 0.) })
            }
        }
    }
    pub fn dn(&self, u: f64, n: i32) -> Result<Vec2d> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.dn(u, n)?),
            Curve2dAdaptor::Line(l) => {
                if n <= 0 {
                    return Err(Error::OutOfRange("Adaptor2d_Line2d::DN"));
                }
                if n == 1 {
                    return Ok(Vec2d(l.ax.direction().xy()));
                }
                Ok(Vec2d::new(0., 0.))
            }
        }
    }
    pub fn resolution(&self, r3d: f64) -> f64 {
        match self {
            Curve2dAdaptor::Geom(c) => c.resolution(r3d),
            Curve2dAdaptor::Line(_) => r3d,
        }
    }
    pub fn get_type(&self) -> CurveType {
        match self {
            Curve2dAdaptor::Geom(c) => c.get_type(),
            Curve2dAdaptor::Line(_) => CurveType::Line,
        }
    }
    pub fn line(&self) -> Result<Lin2d> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.line()?),
            Curve2dAdaptor::Line(l) => Ok(l.line()),
        }
    }
    pub fn circle(&self) -> Result<Circ2d> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.circle()?),
            Curve2dAdaptor::Line(_) => Err(NSO),
        }
    }
    pub fn ellipse(&self) -> Result<Elips2d> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.ellipse()?),
            Curve2dAdaptor::Line(_) => Err(NSO),
        }
    }
    pub fn hyperbola(&self) -> Result<Hypr2d> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.hyperbola()?),
            Curve2dAdaptor::Line(_) => Err(NSO),
        }
    }
    pub fn parabola(&self) -> Result<Parab2d> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.parabola()?),
            Curve2dAdaptor::Line(_) => Err(NSO),
        }
    }
    pub fn degree(&self) -> Result<i32> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.degree()?),
            Curve2dAdaptor::Line(_) => Err(NSO),
        }
    }
    pub fn is_rational(&self) -> Result<bool> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.is_rational()),
            Curve2dAdaptor::Line(_) => Err(NSO),
        }
    }
    pub fn nb_poles(&self) -> Result<i32> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.nb_poles()?),
            Curve2dAdaptor::Line(_) => Err(NSO),
        }
    }
    pub fn nb_knots(&self) -> Result<i32> {
        match self {
            Curve2dAdaptor::Geom(c) => Ok(c.nb_knots()?),
            Curve2dAdaptor::Line(_) => Err(NSO),
        }
    }
    pub fn bezier(&self) -> Result<&BezierCurve2d> {
        match self {
            Curve2dAdaptor::Geom(c) => c.bezier().ok_or(Error::NoSuchObject("Geom2dAdaptor_Curve::Bezier")),
            Curve2dAdaptor::Line(_) => Err(NSO),
        }
    }
    pub fn bspline(&self) -> Result<&BSplineCurve2d> {
        match self {
            Curve2dAdaptor::Geom(c) => c.bspline().ok_or(Error::NoSuchObject("Geom2dAdaptor_Curve::BSpline")),
            Curve2dAdaptor::Line(_) => Err(NSO),
        }
    }
}
