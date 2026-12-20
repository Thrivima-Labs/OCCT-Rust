//! Extrema_ExtPC with the GCPnts branch occt-extrema could not run (Extrema_CurveTool::DeflCurvIntervals calls
//! GCPnts_TangentialDeflection), and [`ToolCurve`]: an Extrema_CurveTool seen as the curve GCPnts samples (both
//! are the same Adaptor3d_Curve in OCCT).

pub mod ext_pc;

pub use ext_pc::{defl_curv_intervals, ExtPC};

use occt_extrema::CurveTool;
use occt_geom::{CurveType, GeomCurve, Shape};
use occt_gp::{Pnt, Vec3};

use crate::gcpnts::{GcCurve, PolyFacts};
use crate::{Error, Result};

/// An Extrema_CurveTool as a GCPnts curve.
pub struct ToolCurve<'a, C: CurveTool + ?Sized>(pub &'a C);

/// Errors of GCPnts inside Extrema: the curve's own errors come back unchanged; GCPnts' own exceptions keep their
/// kind as far as occt-extrema's enum has it.
pub(crate) fn to_extrema(e: Error) -> occt_extrema::Error {
    use occt_extrema::Error as X;
    match e {
        Error::Extrema(x) => x,
        Error::Math(m) => X::Math(m),
        Error::Geom(g) => X::Geom(g),
        Error::Gp(g) => X::Gp(g),
        Error::OutOfRange(m) => X::OutOfRange(m),
        Error::Domain(m) => X::Domain(m),
        Error::Construction(m) => X::Construction(m),
        Error::NoSuchObject(m) => X::NoSuchObject(m),
        Error::NotImplemented(m) => X::NotImplemented(m),
        _ => X::NotDone("GCPnts_TangentialDeflection"),
    }
}

fn facts_bz(b: &occt_geom::BezierCurve) -> PolyFacts {
    PolyFacts { nb_poles: b.nb_poles(), degree: b.degree(), rational: b.is_rational(), first_parameter: GeomCurve::first_parameter(b) }
}
fn facts_bs(b: &occt_geom::BSplineCurve) -> PolyFacts {
    PolyFacts { nb_poles: b.nb_poles(), degree: b.degree(), rational: b.is_rational(), first_parameter: GeomCurve::first_parameter(b) }
}

impl<C: CurveTool + ?Sized> GcCurve for ToolCurve<'_, C> {
    const IS_3D: bool = true;
    fn first_parameter(&self) -> f64 {
        self.0.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.0.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        self.0.get_type()
    }
    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        Ok(self.0.nb_intervals(s)?)
    }
    fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
        Ok(self.0.intervals(s)?)
    }
    fn resolution(&self, r: f64) -> Result<f64> {
        Ok(self.0.resolution(r))
    }
    fn is_periodic(&self) -> Result<bool> {
        Ok(self.0.is_periodic()?)
    }
    /// Adaptor3d_Curve::IsRational/Degree/NbPoles of a Bezier or B-spline (Standard_NoSuchObject otherwise).
    fn is_rational(&self) -> Result<bool> {
        Ok(self.poly()?.rational)
    }
    fn degree(&self) -> Result<i32> {
        Ok(self.poly()?.degree)
    }
    fn nb_poles(&self) -> Result<i32> {
        Ok(self.poly()?.nb_poles)
    }
    fn circle_radius(&self) -> Result<f64> {
        Ok(self.0.circle()?.radius())
    }
    fn d0(&self, u: f64) -> Result<Pnt> {
        Ok(self.0.value(u)?)
    }
    fn d1(&self, u: f64) -> Result<(Pnt, Vec3)> {
        Ok(self.0.d1(u)?)
    }
    fn d2(&self, u: f64) -> Result<(Pnt, Vec3, Vec3)> {
        Ok(self.0.d2(u)?)
    }
    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        Ok(self.0.dn(u, n)?)
    }
    fn bezier_facts(&self) -> Result<PolyFacts> {
        Ok(facts_bz(self.0.bezier()?))
    }
    fn bspline_facts(&self) -> Result<PolyFacts> {
        Ok(facts_bs(self.0.bspline()?))
    }
    fn bezier_dn(&self, u: f64, n: i32) -> Result<Vec3> {
        Ok(GeomCurve::dn(self.0.bezier()?, u, n)?)
    }
    fn bspline_dn(&self, u: f64, n: i32) -> Result<Vec3> {
        Ok(GeomCurve::dn(self.0.bspline()?, u, n)?)
    }
}

impl<C: CurveTool + ?Sized> ToolCurve<'_, C> {
    fn poly(&self) -> Result<PolyFacts> {
        match self.0.get_type() {
            CurveType::BezierCurve => self.bezier_facts(),
            CurveType::BSplineCurve => self.bspline_facts(),
            _ => Err(Error::NoSuchObject("Adaptor3d_Curve: not a Bezier or B-spline curve")),
        }
    }
}
