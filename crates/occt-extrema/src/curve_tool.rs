//! Extrema_CurveTool (Extrema_CurveTool.hxx/.cxx): the Adaptor3d_Curve interface the generic extrema templates call.
//! OCCT instantiates the templates on `Adaptor3d_Curve` (a virtual interface); here [`CurveTool`] is a trait the
//! generic code is monomorphised on, implemented for [`GeomAdaptorCurve`] (more adaptors can implement it).
//!
//! Evaluation can fail (offset curves raise Geom_UndefinedDerivative), so everything returns `Result`.

use occt_geom::{BSplineCurve, BezierCurve, CurveType, GeomAdaptorCurve, Shape};
use occt_gp::{Circ, Elips, Hypr, Lin, Parab, Pnt, Vec3};

use crate::Result;

/// Extrema_CurveTool over an Adaptor3d_Curve.
pub trait CurveTool {
    fn first_parameter(&self) -> f64;
    fn last_parameter(&self) -> f64;
    fn get_type(&self) -> CurveType;
    fn nb_intervals(&self, s: Shape) -> Result<i32>;
    /// The `nb_intervals(s) + 1` bounds.
    fn intervals(&self, s: Shape) -> Result<Vec<f64>>;
    /// Adaptor3d_Curve::IsPeriodic (Extrema_CurveTool::IsPeriodic adds circles and ellipses: [`tool_is_periodic`]).
    fn is_periodic(&self) -> Result<bool>;
    fn period(&self) -> Result<f64>;
    fn resolution(&self, r3d: f64) -> f64;
    fn value(&self, u: f64) -> Result<Pnt>;
    fn d1(&self, u: f64) -> Result<(Pnt, Vec3)>;
    fn d2(&self, u: f64) -> Result<(Pnt, Vec3, Vec3)>;
    fn dn(&self, u: f64, n: i32) -> Result<Vec3>;
    fn line(&self) -> Result<Lin>;
    fn circle(&self) -> Result<Circ>;
    fn ellipse(&self) -> Result<Elips>;
    fn hyperbola(&self) -> Result<Hypr>;
    fn parabola(&self) -> Result<Parab>;
    fn bezier(&self) -> Result<&BezierCurve>;
    fn bspline(&self) -> Result<&BSplineCurve>;
}

/// Extrema_CurveTool::IsPeriodic: circles and ellipses are periodic whatever the adaptor says.
pub fn tool_is_periodic<C: CurveTool + ?Sized>(c: &C) -> Result<bool> {
    match c.get_type() {
        CurveType::Circle | CurveType::Ellipse => Ok(true),
        _ => c.is_periodic(),
    }
}

impl CurveTool for GeomAdaptorCurve {
    #[inline]
    fn first_parameter(&self) -> f64 {
        GeomAdaptorCurve::first_parameter(self)
    }
    #[inline]
    fn last_parameter(&self) -> f64 {
        GeomAdaptorCurve::last_parameter(self)
    }
    #[inline]
    fn get_type(&self) -> CurveType {
        GeomAdaptorCurve::get_type(self)
    }
    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        Ok(GeomAdaptorCurve::nb_intervals(self, s)?)
    }
    fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
        Ok(GeomAdaptorCurve::intervals(self, s)?)
    }
    fn is_periodic(&self) -> Result<bool> {
        Ok(GeomAdaptorCurve::is_periodic(self)?)
    }
    fn period(&self) -> Result<f64> {
        Ok(GeomAdaptorCurve::period(self)?)
    }
    #[inline]
    fn resolution(&self, r3d: f64) -> f64 {
        GeomAdaptorCurve::resolution(self, r3d)
    }
    #[inline]
    fn value(&self, u: f64) -> Result<Pnt> {
        Ok(GeomAdaptorCurve::value(self, u)?)
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<(Pnt, Vec3)> {
        let r = GeomAdaptorCurve::d1(self, u)?;
        Ok((r.p, r.d1))
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<(Pnt, Vec3, Vec3)> {
        let r = GeomAdaptorCurve::d2(self, u)?;
        Ok((r.p, r.d1, r.d2))
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        Ok(GeomAdaptorCurve::dn(self, u, n)?)
    }
    fn line(&self) -> Result<Lin> {
        Ok(GeomAdaptorCurve::line(self)?)
    }
    fn circle(&self) -> Result<Circ> {
        Ok(GeomAdaptorCurve::circle(self)?)
    }
    fn ellipse(&self) -> Result<Elips> {
        Ok(GeomAdaptorCurve::ellipse(self)?)
    }
    fn hyperbola(&self) -> Result<Hypr> {
        Ok(GeomAdaptorCurve::hyperbola(self)?)
    }
    fn parabola(&self) -> Result<Parab> {
        Ok(GeomAdaptorCurve::parabola(self)?)
    }
    fn bezier(&self) -> Result<&BezierCurve> {
        Ok(GeomAdaptorCurve::bezier(self)?)
    }
    fn bspline(&self) -> Result<&BSplineCurve> {
        Ok(GeomAdaptorCurve::bspline(self)?)
    }
}
