//! GeomProjLib (ModelingAlgorithms/TKGeomAlgo/GeomProjLib/GeomProjLib.cxx): ProjectOnPlane and Curve2d, on the
//! parts of ProjLib this crate has (see [`crate::proj_lib`]).

use std::sync::Arc;

use occt_geom::geom2d::{Circle2d, Curve2d, Ellipse2d, GeomCurve2d, HCurve2d, Hyperbola2d, Line2d, Parabola2d, TrimmedCurve2d};
use occt_geom::{
    Circle, Curve, CurveType, Ellipse, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve, HSurface, Hyperbola,
    Line, Parabola, TrimmedCurve,
};
use occt_gp::{precision, Ax3, Dir};

use crate::proj_lib::project_on_plane::ProjectOnPlane;
use crate::proj_lib::projected_curve::ProjectedCurve;
use crate::Result;

/// GeomProjLib::ProjectOnPlane(Curve, Plane, Dir, KeepParametrization), with the plane given by its position.
/// `Ok(None)` where OCCT returns a null handle.
pub fn project_on_plane(curve: &HCurve, plane: &Ax3, dir: &Dir, keep_param: bool) -> Result<Option<HCurve>> {
    let hc = GeomAdaptorCurve::new(curve)?;
    let proj = ProjectOnPlane::new(plane, dir, &hc, precision::approximation(), keep_param)?;
    let gc: HCurve = match proj.get_type() {
        CurveType::Line => Arc::new(Line::from_lin(&proj.line()?).into()),
        CurveType::Circle => Arc::new(Circle::from_circ(&proj.circle()?).into()),
        CurveType::Ellipse => Arc::new(Ellipse::from_elips(&proj.ellipse()?).into()),
        CurveType::Parabola => Arc::new(Parabola::from_parab(&proj.parabola()?).into()),
        CurveType::Hyperbola => Arc::new(Hyperbola::from_hypr(&proj.hyperbola()?).into()),
        CurveType::BezierCurve => proj.bezier()?,
        CurveType::BSplineCurve => proj.bspline()?,
        _ => return Ok(None),
    };
    if matches!(**curve, Curve::Trimmed(_)) {
        // Geom_TrimmedCurve(GC, First, Last) with the default Sense and theAdjustPeriodic (true, true).
        let t = TrimmedCurve::new(gc, proj.first_parameter(), proj.last_parameter(), true, true)?;
        return Ok(Some(Arc::new(t.into())));
    }
    Ok(Some(gc))
}

/// GeomProjLib::Curve2d(C, First, Last, S, UDeb, UFin, VDeb, VFin, Tolerance): the 2D curve and the tolerance
/// reached. `Ok((None, tol))` where OCCT returns a null handle.
#[allow(clippy::too_many_arguments)]
pub fn curve2d_bounded(
    c: &HCurve,
    first: f64,
    last: f64,
    s: &HSurface,
    udeb: f64,
    ufin: f64,
    vdeb: f64,
    vfin: f64,
    tolerance: f64,
) -> Result<(Option<HCurve2d>, f64)> {
    let tolerance = precision::p_confusion().max(tolerance);
    let ac = GeomAdaptorCurve::with_bounds(c, first, last)?;
    let as_ = GeomAdaptorSurface::with_bounds(s, udeb, ufin, vdeb, vfin, 0.0, 0.0)?;
    let proj = ProjectedCurve::new(&as_, &ac, tolerance)?;
    let g2dc: HCurve2d = match proj.get_type() {
        CurveType::Line => Arc::new(Curve2d::Line(Line2d::from_lin2d(&proj.line()?))),
        CurveType::Circle => Arc::new(Curve2d::Circle(Circle2d::from_circ2d(&proj.circle()?))),
        CurveType::Ellipse => Arc::new(Curve2d::Ellipse(Ellipse2d::from_elips2d(&proj.ellipse()?))),
        CurveType::Parabola => Arc::new(Curve2d::Parabola(Parabola2d::from_parab2d(&proj.parabola()?))),
        CurveType::Hyperbola => Arc::new(Curve2d::Hyperbola(Hyperbola2d::from_hypr2d(&proj.hyperbola()?))),
        CurveType::BezierCurve => proj.bezier()?,
        CurveType::BSplineCurve => proj.bspline()?,
        _ => return Ok((None, tolerance)),
    };
    if let Curve::Trimmed(t) = &**c {
        let mut u1 = t.first_parameter();
        let mut u2 = t.last_parameter();
        if !g2dc.is_periodic() {
            u1 = u1.max(g2dc.first_parameter());
            u2 = u2.min(g2dc.last_parameter());
        }
        let tc = TrimmedCurve2d::new(g2dc, u1, u2, true, true)?;
        return Ok((Some(Arc::new(Curve2d::Trimmed(tc))), proj.get_tolerance()));
    }
    Ok((Some(g2dc), proj.get_tolerance()))
}

/// GeomProjLib::Curve2d(C, First, Last, S, Tolerance): on the surface's own bounds.
pub fn curve2d_range(c: &HCurve, first: f64, last: f64, s: &HSurface, tolerance: f64) -> Result<(Option<HCurve2d>, f64)> {
    let (u1, u2, v1, v2) = s.bounds();
    curve2d_bounded(c, first, last, s, u1, u2, v1, v2, tolerance)
}

/// GeomProjLib::Curve2d(C, S): the whole curve, tolerance Precision::PConfusion().
pub fn curve2d(c: &HCurve, s: &HSurface) -> Result<Option<HCurve2d>> {
    use occt_geom::GeomCurve;
    Ok(curve2d_range(c, c.first_parameter(), c.last_parameter(), s, precision::p_confusion())?.0)
}
