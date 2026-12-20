//! GeomProjLib (ModelingAlgorithms/TKGeomAlgo/GeomProjLib/GeomProjLib.cxx): Curve2d in all its overloads,
//! ProjectOnPlane and Project, on every surface kind (through this crate's ProjLib_ProjectedCurve and
//! ProjLib_ProjectOnPlane); and the geometric part of BRep_Tool::CurveOnPlane.

use std::sync::Arc;

use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::{
    Circle, Curve, CurveType, Ellipse, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve, HSurface,
    Hyperbola, Line, Parabola, Plane, Surface, TrimmedCurve,
};
use occt_gp::{precision, Ax3, Dir};

use crate::app_cont::{cmax, cmin};
use crate::project_on_plane::ProjectOnPlane;
use crate::projected_curve::ProjectedCurve;
use crate::Result;

/// The Geom_Curve of a ProjectOnPlane result (the switch of ProjectOnPlane / Project). None for OCCT's null.
fn geom_of(proj: &ProjectOnPlane) -> Result<Option<HCurve>> {
    Ok(Some(match proj.get_type() {
        CurveType::Line => Arc::new(Line::from_lin(&proj.line()?).into()),
        CurveType::Circle => Arc::new(Circle::from_circ(&proj.circle()?).into()),
        CurveType::Ellipse => Arc::new(Ellipse::from_elips(&proj.ellipse()?).into()),
        CurveType::Parabola => Arc::new(Parabola::from_parab(&proj.parabola()?).into()),
        CurveType::Hyperbola => Arc::new(Hyperbola::from_hypr(&proj.hyperbola()?).into()),
        CurveType::BezierCurve => proj.bezier()?,
        CurveType::BSplineCurve => proj.bspline()?,
        _ => return Ok(None),
    }))
}

/// GeomProjLib::ProjectOnPlane(Curve, Plane, Dir, KeepParametrization), the plane given by its position.
pub fn project_on_plane(curve: &HCurve, plane: &Ax3, dir: &Dir, keep_param: bool) -> Result<Option<HCurve>> {
    let hc = CurveAdaptor::Geom(GeomAdaptorCurve::new(curve)?);
    let proj = ProjectOnPlane::new(plane, dir, &hc, precision::approximation(), keep_param)?;
    let Some(gc) = geom_of(&proj)? else { return Ok(None) };
    if matches!(**curve, Curve::Trimmed(_)) {
        let t = TrimmedCurve::new(gc, proj.first_parameter(), proj.last_parameter(), true, true)?;
        return Ok(Some(Arc::new(t.into())));
    }
    Ok(Some(gc))
}

/// GeomProjLib::Curve2d(C, First, Last, S, UDeb, UFin, VDeb, VFin, Tolerance): the 2D curve and the tolerance.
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
    let tolerance = cmax(precision::p_confusion(), tolerance);
    let ac = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(c, first, last)?);
    let as_ = SurfaceAdaptor::Geom(GeomAdaptorSurface::with_bounds(s, udeb, ufin, vdeb, vfin, 0.0, 0.0)?);
    let proj = ProjectedCurve::new(&as_, &ac, tolerance)?;
    let g2dc = match proj.get_type() {
        CurveType::OffsetCurve | CurveType::OtherCurve => return Ok((None, tolerance)),
        _ => proj.geom2d()?,
    };
    let Some(g2dc) = g2dc else {
        return Ok((None, proj.get_tolerance()));
    };
    if let Curve::Trimmed(t) = &**c {
        let mut u1 = t.first_parameter();
        let mut u2 = t.last_parameter();
        if !g2dc.is_periodic() {
            u1 = cmax(u1, g2dc.first_parameter());
            u2 = cmin(u2, g2dc.last_parameter());
        }
        let tc = TrimmedCurve2d::new(g2dc, u1, u2, true, true)?;
        return Ok((Some(Arc::new(Curve2d::Trimmed(tc))), proj.get_tolerance()));
    }
    Ok((Some(g2dc), proj.get_tolerance()))
}

/// GeomProjLib::Curve2d(C, First, Last, S, Tolerance)
pub fn curve2d_range(c: &HCurve, first: f64, last: f64, s: &HSurface, tolerance: f64) -> Result<(Option<HCurve2d>, f64)> {
    let (u1, u2, v1, v2) = s.bounds();
    curve2d_bounded(c, first, last, s, u1, u2, v1, v2, tolerance)
}

/// GeomProjLib::Curve2d(C, S, UDeb, UFin, VDeb, VFin)
pub fn curve2d_uv(c: &HCurve, s: &HSurface, udeb: f64, ufin: f64, vdeb: f64, vfin: f64) -> Result<Option<HCurve2d>> {
    Ok(curve2d_bounded(c, c.first_parameter(), c.last_parameter(), s, udeb, ufin, vdeb, vfin, precision::p_confusion())?.0)
}

/// GeomProjLib::Curve2d(C, First, Last, S)
pub fn curve2d_fl(c: &HCurve, first: f64, last: f64, s: &HSurface) -> Result<Option<HCurve2d>> {
    Ok(curve2d_range(c, first, last, s, precision::p_confusion())?.0)
}

/// GeomProjLib::Curve2d(C, S)
pub fn curve2d(c: &HCurve, s: &HSurface) -> Result<Option<HCurve2d>> {
    Ok(curve2d_range(c, c.first_parameter(), c.last_parameter(), s, precision::p_confusion())?.0)
}

/// GeomProjLib::Project(C, S): on a plane through ProjLib_ProjectOnPlane (along the normal, parametrization not
/// kept); on other surfaces through ProjLib_CompProjectedCurve + Approx_CurveOnSurface (3D result).
pub fn project(c: &HCurve, s: &HSurface) -> Result<Option<HCurve>> {
    let ac = CurveAdaptor::Geom(GeomAdaptorCurve::new(c)?);
    let as_ = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(s)?);
    if as_.get_type()? == occt_geom::SurfaceType::Plane {
        let pos = *as_.plane()?.position();
        let proj = ProjectOnPlane::along_normal(&pos, &ac, precision::p_approximation(), false)?;
        let Some(gc) = geom_of(&proj)? else { return Ok(None) };
        if let Curve::Trimmed(t) = &**c {
            let tc = TrimmedCurve::new(gc, t.first_parameter(), t.last_parameter(), true, true)?;
            return Ok(Some(Arc::new(tc.into())));
        }
        return Ok(Some(gc));
    }
    crate::hcomp::project_3d(&ac, &as_)
}

/// isValidTrimRange (BRep_Tool.cxx)
pub fn is_valid_trim_range(c: &HCurve, first: f64, last: f64) -> bool {
    let tf = first.min(last);
    let tl = first.max(last);
    if tf.partial_cmp(&tl) != Some(std::cmp::Ordering::Less) {
        return false;
    }
    let mut b: &HCurve = c;
    while let Curve::Trimmed(t) = &**b {
        b = t.basis_curve();
    }
    b.is_periodic() || (b.first_parameter() - tf <= precision::p_confusion() && tl - b.last_parameter() <= precision::p_confusion())
}

/// The geometric part of BRep_Tool::CurveOnPlane: the 3D curve (already in the plane's frame) trimmed to
/// [first, last], projected on the plane keeping its parametrization, then ProjLib_ProjectedCurve on the plane and
/// Geom2dAdaptor::MakeCurve, without its outer trim. Ok(None) for OCCT's null handle.
pub fn curve_on_plane(c3d: &HCurve, first: f64, last: f64, plane: &Plane) -> Result<Option<HCurve2d>> {
    if !is_valid_trim_range(c3d, first, last) {
        return Ok(None);
    }
    let trimmed: HCurve = Arc::new(TrimmedCurve::new(c3d.clone(), first, last, true, false)?.into());
    let pos = *plane.pln().position();
    let Some(proj) = project_on_plane(&trimmed, &pos, pos.direction(), true)? else {
        return Err(crate::Error::NullObject("BRep_Tool::CurveOnPlane: null projected curve"));
    };
    let gp_h: HSurface = Arc::new(Surface::Plane(*plane));
    let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&gp_h)?);
    let hc = CurveAdaptor::Geom(GeomAdaptorCurve::new(&proj)?);
    let pr = ProjectedCurve::with_default_tolerance(&hs, &hc)?;
    let mut pc = pr.make_curve()?;
    if let Curve2d::Trimmed(t) = &*pc {
        pc = t.basis_curve().clone();
    }
    Ok(Some(pc))
}
