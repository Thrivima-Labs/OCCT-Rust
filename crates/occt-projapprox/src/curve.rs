//! The Adaptor3d_Curve interface the projections read, as a trait over occt-brepadaptor's `CurveAdaptor` (and a
//! counting wrapper for the tests).
//!
//! OCCT's algorithms take an `Adaptor3d_Curve` handle and call its virtual evaluators; [`Curve3d`] is that
//! interface. [`CountingCurve`] delegates to a `CurveAdaptor` and counts the EvalD0..EvalDN calls, the way the
//! oracles count them on an Adaptor3d_Curve subclass, so the tests can compare evaluation counts with OCCT's.

use std::cell::Cell;

use occt_brepadaptor::CurveAdaptor;
use occt_brepbuilder2::gcpnts::{GcCurve, PolyFacts};
use occt_geom::{BSplineCurve, BezierCurve, CurveD1, CurveD2, CurveD3, CurveType, GeomCurve, OffsetCurve, Shape};
use occt_gp::{Circ, Elips, Hypr, Lin, Parab, Pnt, Vec3};

use crate::Result;

/// Adaptor3d_Curve.
pub trait Curve3d: GcCurve {
    fn c_first(&self) -> f64;
    fn c_last(&self) -> f64;
    fn c_type(&self) -> CurveType;
    fn value(&self, u: f64) -> Result<Pnt>;
    fn deriv1(&self, u: f64) -> Result<CurveD1>;
    fn deriv2(&self, u: f64) -> Result<CurveD2>;
    fn deriv3(&self, u: f64) -> Result<CurveD3>;
    fn deriv_n(&self, u: f64, n: i32) -> Result<Vec3>;
    fn line(&self) -> Result<Lin>;
    fn circle(&self) -> Result<Circ>;
    fn ellipse(&self) -> Result<Elips>;
    fn hyperbola(&self) -> Result<Hypr>;
    fn parabola(&self) -> Result<Parab>;
    fn bspline(&self) -> Result<BSplineCurve>;
    fn bezier(&self) -> Result<BezierCurve>;
    fn offset_curve(&self) -> Result<OffsetCurve>;
    fn c_degree(&self) -> Result<i32>;
    fn c_nb_knots(&self) -> Result<i32>;
    fn c_is_closed(&self) -> Result<bool>;
    fn c_is_periodic(&self) -> Result<bool>;
    fn c_period(&self) -> Result<f64>;
    fn c_continuity(&self) -> Result<Shape>;
    fn c_resolution(&self, r: f64) -> Result<f64>;
    /// Trim(First, Last, Tol): a new adaptor (OCCT returns the inner adaptor's trim: no counting).
    fn c_trim(&self, first: f64, last: f64, tol: f64) -> Result<CurveAdaptor>;
    /// The underlying adaptor (a copy).
    fn adaptor(&self) -> CurveAdaptor;
}

impl Curve3d for CurveAdaptor {
    #[inline]
    fn c_first(&self) -> f64 {
        self.first_parameter()
    }
    #[inline]
    fn c_last(&self) -> f64 {
        self.last_parameter()
    }
    #[inline]
    fn c_type(&self) -> CurveType {
        self.get_type()
    }
    #[inline]
    fn value(&self, u: f64) -> Result<Pnt> {
        Ok(CurveAdaptor::value(self, u)?)
    }
    #[inline]
    fn deriv1(&self, u: f64) -> Result<CurveD1> {
        Ok(CurveAdaptor::d1(self, u)?)
    }
    #[inline]
    fn deriv2(&self, u: f64) -> Result<CurveD2> {
        Ok(CurveAdaptor::d2(self, u)?)
    }
    #[inline]
    fn deriv3(&self, u: f64) -> Result<CurveD3> {
        Ok(CurveAdaptor::d3(self, u)?)
    }
    #[inline]
    fn deriv_n(&self, u: f64, n: i32) -> Result<Vec3> {
        Ok(CurveAdaptor::dn(self, u, n)?)
    }
    fn line(&self) -> Result<Lin> {
        Ok(CurveAdaptor::line(self)?)
    }
    fn circle(&self) -> Result<Circ> {
        Ok(CurveAdaptor::circle(self)?)
    }
    fn ellipse(&self) -> Result<Elips> {
        Ok(CurveAdaptor::ellipse(self)?)
    }
    fn hyperbola(&self) -> Result<Hypr> {
        Ok(CurveAdaptor::hyperbola(self)?)
    }
    fn parabola(&self) -> Result<Parab> {
        Ok(CurveAdaptor::parabola(self)?)
    }
    fn bspline(&self) -> Result<BSplineCurve> {
        Ok(CurveAdaptor::bspline(self)?)
    }
    fn bezier(&self) -> Result<BezierCurve> {
        Ok(CurveAdaptor::bezier(self)?)
    }
    fn offset_curve(&self) -> Result<OffsetCurve> {
        match self {
            CurveAdaptor::Geom(g) => Ok(g.offset_curve()?.clone()),
            _ => Err(crate::Error::NoSuchObject("Adaptor3d_Curve::OffsetCurve")),
        }
    }
    fn c_degree(&self) -> Result<i32> {
        Ok(CurveAdaptor::degree(self)?)
    }
    fn c_nb_knots(&self) -> Result<i32> {
        Ok(CurveAdaptor::nb_knots(self)?)
    }
    fn c_is_closed(&self) -> Result<bool> {
        Ok(CurveAdaptor::is_closed(self)?)
    }
    fn c_is_periodic(&self) -> Result<bool> {
        Ok(CurveAdaptor::is_periodic(self)?)
    }
    fn c_period(&self) -> Result<f64> {
        Ok(CurveAdaptor::period(self)?)
    }
    fn c_continuity(&self) -> Result<Shape> {
        Ok(CurveAdaptor::continuity(self)?)
    }
    fn c_resolution(&self, r: f64) -> Result<f64> {
        Ok(CurveAdaptor::resolution(self, r)?)
    }
    fn c_trim(&self, first: f64, last: f64, tol: f64) -> Result<CurveAdaptor> {
        Ok(CurveAdaptor::trim(self, first, last, tol)?)
    }
    fn adaptor(&self) -> CurveAdaptor {
        self.clone()
    }
}

/// An adaptor that counts its evaluations (EvalD0, EvalD1, EvalD2, EvalD3, EvalDN), as the oracles' counting
/// Adaptor3d_Curve subclass does.
pub struct CountingCurve<'a> {
    pub c: &'a CurveAdaptor,
    pub n_d0: Cell<u64>,
    pub n_d1: Cell<u64>,
    pub n_d2: Cell<u64>,
    pub n_d3: Cell<u64>,
    pub n_dn: Cell<u64>,
}

impl<'a> CountingCurve<'a> {
    pub fn new(c: &'a CurveAdaptor) -> Self {
        CountingCurve { c, n_d0: Cell::new(0), n_d1: Cell::new(0), n_d2: Cell::new(0), n_d3: Cell::new(0), n_dn: Cell::new(0) }
    }
    /// [d0, d1, d2, d3, dn] counts.
    pub fn counts(&self) -> [u64; 5] {
        [self.n_d0.get(), self.n_d1.get(), self.n_d2.get(), self.n_d3.get(), self.n_dn.get()]
    }
}

#[inline]
fn inc(c: &Cell<u64>) {
    c.set(c.get() + 1);
}

impl GcCurve for CountingCurve<'_> {
    const IS_3D: bool = true;
    fn first_parameter(&self) -> f64 {
        self.c.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.c.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        self.c.get_type()
    }
    fn nb_intervals(&self, s: Shape) -> occt_brepbuilder2::Result<i32> {
        GcCurve::nb_intervals(self.c, s)
    }
    fn intervals(&self, s: Shape) -> occt_brepbuilder2::Result<Vec<f64>> {
        GcCurve::intervals(self.c, s)
    }
    fn resolution(&self, r: f64) -> occt_brepbuilder2::Result<f64> {
        GcCurve::resolution(self.c, r)
    }
    fn is_periodic(&self) -> occt_brepbuilder2::Result<bool> {
        GcCurve::is_periodic(self.c)
    }
    fn is_rational(&self) -> occt_brepbuilder2::Result<bool> {
        GcCurve::is_rational(self.c)
    }
    fn degree(&self) -> occt_brepbuilder2::Result<i32> {
        GcCurve::degree(self.c)
    }
    fn nb_poles(&self) -> occt_brepbuilder2::Result<i32> {
        GcCurve::nb_poles(self.c)
    }
    fn circle_radius(&self) -> occt_brepbuilder2::Result<f64> {
        GcCurve::circle_radius(self.c)
    }
    fn d0(&self, u: f64) -> occt_brepbuilder2::Result<Pnt> {
        inc(&self.n_d0);
        GcCurve::d0(self.c, u)
    }
    fn d1(&self, u: f64) -> occt_brepbuilder2::Result<(Pnt, Vec3)> {
        inc(&self.n_d1);
        GcCurve::d1(self.c, u)
    }
    fn d2(&self, u: f64) -> occt_brepbuilder2::Result<(Pnt, Vec3, Vec3)> {
        inc(&self.n_d2);
        GcCurve::d2(self.c, u)
    }
    fn dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        inc(&self.n_dn);
        GcCurve::dn(self.c, u, n)
    }
    fn bezier_facts(&self) -> occt_brepbuilder2::Result<PolyFacts> {
        GcCurve::bezier_facts(self.c)
    }
    fn bspline_facts(&self) -> occt_brepbuilder2::Result<PolyFacts> {
        GcCurve::bspline_facts(self.c)
    }
    fn bezier_dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        GcCurve::bezier_dn(self.c, u, n)
    }
    fn bspline_dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        GcCurve::bspline_dn(self.c, u, n)
    }
}

impl Curve3d for CountingCurve<'_> {
    fn c_first(&self) -> f64 {
        self.c.first_parameter()
    }
    fn c_last(&self) -> f64 {
        self.c.last_parameter()
    }
    fn c_type(&self) -> CurveType {
        self.c.get_type()
    }
    fn value(&self, u: f64) -> Result<Pnt> {
        inc(&self.n_d0);
        Curve3d::value(self.c, u)
    }
    fn deriv1(&self, u: f64) -> Result<CurveD1> {
        inc(&self.n_d1);
        self.c.deriv1(u)
    }
    fn deriv2(&self, u: f64) -> Result<CurveD2> {
        inc(&self.n_d2);
        self.c.deriv2(u)
    }
    fn deriv3(&self, u: f64) -> Result<CurveD3> {
        inc(&self.n_d3);
        self.c.deriv3(u)
    }
    fn deriv_n(&self, u: f64, n: i32) -> Result<Vec3> {
        inc(&self.n_dn);
        self.c.deriv_n(u, n)
    }
    fn line(&self) -> Result<Lin> {
        Curve3d::line(self.c)
    }
    fn circle(&self) -> Result<Circ> {
        Curve3d::circle(self.c)
    }
    fn ellipse(&self) -> Result<Elips> {
        Curve3d::ellipse(self.c)
    }
    fn hyperbola(&self) -> Result<Hypr> {
        Curve3d::hyperbola(self.c)
    }
    fn parabola(&self) -> Result<Parab> {
        Curve3d::parabola(self.c)
    }
    fn bspline(&self) -> Result<BSplineCurve> {
        Curve3d::bspline(self.c)
    }
    fn bezier(&self) -> Result<BezierCurve> {
        Curve3d::bezier(self.c)
    }
    fn offset_curve(&self) -> Result<OffsetCurve> {
        self.c.offset_curve()
    }
    fn c_degree(&self) -> Result<i32> {
        self.c.c_degree()
    }
    fn c_nb_knots(&self) -> Result<i32> {
        self.c.c_nb_knots()
    }
    fn c_is_closed(&self) -> Result<bool> {
        self.c.c_is_closed()
    }
    fn c_is_periodic(&self) -> Result<bool> {
        self.c.c_is_periodic()
    }
    fn c_period(&self) -> Result<f64> {
        self.c.c_period()
    }
    fn c_continuity(&self) -> Result<Shape> {
        self.c.c_continuity()
    }
    fn c_resolution(&self, r: f64) -> Result<f64> {
        self.c.c_resolution(r)
    }
    fn c_trim(&self, first: f64, last: f64, tol: f64) -> Result<CurveAdaptor> {
        self.c.c_trim(first, last, tol)
    }
    fn adaptor(&self) -> CurveAdaptor {
        self.c.clone()
    }
}

#[allow(dead_code)]
fn _assert_geom_curve<T: GeomCurve>() {}
