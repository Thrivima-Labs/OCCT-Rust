//! The projections BRepTools_NurbsConvertModification::NewCurve2d makes (ProjLib_ComputeApprox on a plane,
//! ProjLib_ComputeApproxOnPolarSurface elsewhere, GeomLib_CheckCurveOnSurface in BRepTools::EvalAndUpdateTol),
//! given to occt-brepbuilder2's NurbsConvert, which this crate depends on; and BRepBuilderAPI_NurbsConvert and
//! BRepBuilderAPI_GTransform with them.

use std::sync::Arc;

use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_brepbuilder2::modifier::nurbs_convert::{
    self as nc, CurveOnSurfaceCheck, PCurveProjector,
};
use occt_geom::geom2d::{Curve2d, HCurve2d};
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, HCurve, HSurface};
use occt_gp::GTrsf;
use occt_topo::Shape;

use crate::check_curve_on_surface::CheckCurveOnSurface;
use crate::compute_approx::ComputeApprox;
use crate::polar::ComputeApproxOnPolarSurface;

type BResult<T> = occt_brepbuilder2::Result<T>;

fn err(e: crate::Error) -> occt_brepbuilder2::Error {
    occt_brepbuilder2::Error::Projection(e.to_string())
}

fn curve3d(c: &HCurve, f: f64, l: f64) -> crate::Result<CurveAdaptor> {
    Ok(CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(c, f, l)?))
}

fn curve2d(c: &HCurve2d, f: f64, l: f64) -> crate::Result<Curve2dAdaptor> {
    Ok(Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(
        c, f, l,
    )?))
}

fn surface(s: &HSurface, uv: [f64; 4]) -> crate::Result<SurfaceAdaptor> {
    Ok(SurfaceAdaptor::Geom(GeomAdaptorSurface::with_bounds(
        s, uv[0], uv[1], uv[2], uv[3], 0.0, 0.0,
    )?))
}

/// The ProjLib projections for NurbsConvert.
#[derive(Clone, Copy, Debug, Default)]
pub struct Projector;

impl PCurveProjector for Projector {
    fn on_plane(
        &self,
        c3d: &HCurve,
        f3d: f64,
        l3d: f64,
        plane: &HSurface,
        tol: f64,
    ) -> BResult<HCurve2d> {
        (|| -> crate::Result<HCurve2d> {
            let s = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(plane)?);
            let proj = ComputeApprox::new(&curve3d(c3d, f3d, l3d)?, &s, tol)?;
            if let Some(bs) = proj.bspline() {
                return Ok(Arc::new(Curve2d::BSpline(bs.clone())));
            }
            let bz = proj
                .bezier()
                .ok_or(crate::Error::NullObject("ProjLib_ComputeApprox: no result"))?;
            let bz: HCurve2d = Arc::new(Curve2d::Bezier(bz.clone()));
            let bs = occt_convert::geom2d_convert::curve_to_bspline_curve(
                &bz,
                occt_convert::ParameterisationType::TgtThetaOver2,
            )?;
            Ok(Arc::new(Curve2d::BSpline(bs)))
        })()
        .map_err(err)
    }

    fn on_polar(
        &self,
        init: (&HCurve2d, f64, f64),
        c3d: (&HCurve, f64, f64),
        s: &HSurface,
        uv: [f64; 4],
        tol: f64,
    ) -> BResult<Option<HCurve2d>> {
        (|| -> crate::Result<Option<HCurve2d>> {
            let proj = ComputeApproxOnPolarSurface::with_init(
                &curve2d(init.0, init.1, init.2)?,
                &curve3d(c3d.0, c3d.1, c3d.2)?,
                &surface(s, uv)?,
                tol,
            )?;
            if !proj.is_done() {
                return Ok(None);
            }
            let bs = proj.bspline().ok_or(crate::Error::NullObject(
                "ProjLib_ComputeApproxOnPolarSurface: no BSpline",
            ))?;
            Ok(Some(Arc::new(Curve2d::BSpline(bs.clone()))))
        })()
        .map_err(err)
    }

    fn on_polar_seam(
        &self,
        init: (&HCurve2d, f64, f64),
        init_bis: (&HCurve2d, f64, f64),
        c3d: (&HCurve, f64, f64),
        s: &HSurface,
        uv: [f64; 4],
        tol: f64,
    ) -> BResult<Option<(HCurve2d, HCurve2d)>> {
        (|| -> crate::Result<Option<(HCurve2d, HCurve2d)>> {
            let proj = ComputeApproxOnPolarSurface::with_two_inits(
                &curve2d(init.0, init.1, init.2)?,
                &curve2d(init_bis.0, init_bis.1, init_bis.2)?,
                &curve3d(c3d.0, c3d.1, c3d.2)?,
                &surface(s, uv)?,
                tol,
            )?;
            if !proj.is_done() {
                return Ok(None);
            }
            let bs = proj.bspline().ok_or(crate::Error::NullObject(
                "ProjLib_ComputeApproxOnPolarSurface: no BSpline",
            ))?;
            let second = proj.curve2d()?.cloned().ok_or(crate::Error::NullObject(
                "ProjLib_ComputeApproxOnPolarSurface: no Curve2d",
            ))?;
            Ok(Some((Arc::new(Curve2d::BSpline(bs.clone())), second)))
        })()
        .map_err(err)
    }

    fn check_curve_on_surface(
        &self,
        c3d: &HCurve,
        c2d: &HCurve2d,
        s: &HSurface,
        first: f64,
        last: f64,
    ) -> BResult<CurveOnSurfaceCheck> {
        (|| -> crate::Result<CurveOnSurfaceCheck> {
            let cos = CurveOnSurface::new(
                curve2d(c2d, first, last)?,
                SurfaceAdaptor::Geom(GeomAdaptorSurface::new(s)?),
            )?;
            let mut ct = CheckCurveOnSurface::new(
                &curve3d(c3d, first, last)?,
                occt_gp::precision::p_confusion(),
            );
            ct.perform(&cos);
            Ok(CurveOnSurfaceCheck {
                is_done: ct.is_done(),
                error_status: ct.error_status(),
                max_distance: ct.max_distance(),
            })
        })()
        .map_err(err)
    }
}

/// BRepBuilderAPI_NurbsConvert(S): every curve and surface of `s` as a B-spline, the pcurves projected anew.
pub fn nurbs_convert(s: &Shape) -> BResult<Shape> {
    nc::nurbs_convert_with(s, Arc::new(Projector))
}

/// BRepBuilderAPI_GTransform(S, T): `s` converted to B-splines, then transformed by `t` (which may be non-uniform).
pub fn gtransform(s: &Shape, t: &GTrsf) -> BResult<Shape> {
    nc::gtransform_with(s, t, Arc::new(Projector))
}
