//! Port of Adaptor3d_HSurfaceTool.hxx/.cxx: static access to an Adaptor3d_Surface for the generic intersection
//! code, and its sampling counts (NbSamplesU / NbSamplesV).
//!
//! The pass-through accessors (bounds, D0..DN, types, gp objects) are the `SurfaceAdaptor` methods themselves;
//! the functions here are the ones with logic, plus the knot counts that `SurfaceAdaptor` does not expose.
//! IsSurfG1 (used only by Approx_CurveOnSurface) is not ported: it needs Geom_BSplineCurve::IsG1 and the iso
//! curves of a B-spline surface.

use super::Surface;
use crate::{Error, Result};
use occt_geom::SurfaceType;

/// S->NbUKnots() (GeomAdaptor_Surface::NbUKnots for a B-spline or an extrusion of a B-spline curve).
pub fn nb_u_knots(s: &Surface) -> Result<i32> {
    match s {
        Surface::Geom(g) => Ok(g.nb_u_knots()?),
        _ => Ok(s.bspline()?.nb_u_knots()),
    }
}

/// S->NbVKnots()
pub fn nb_v_knots(s: &Surface) -> Result<i32> {
    match s {
        Surface::Geom(g) => Ok(g.nb_v_knots()?),
        _ => Ok(s.bspline()?.nb_v_knots()),
    }
}

/// Adaptor3d_HSurfaceTool::NbSamplesU(S)
pub fn nb_samples_u(s: &Surface) -> Result<i32> {
    Ok(match s.get_type()? {
        SurfaceType::Plane => 2,
        SurfaceType::BezierSurface => 3 + s.nb_u_poles()?,
        SurfaceType::BSplineSurface => {
            let nbs = nb_u_knots(s)? * s.u_degree()?;
            if nbs < 2 {
                2
            } else {
                nbs
            }
        }
        SurfaceType::Torus => 20,
        _ => 10,
    })
}

/// Adaptor3d_HSurfaceTool::NbSamplesV(S)
pub fn nb_samples_v(s: &Surface) -> Result<i32> {
    Ok(match s.get_type()? {
        SurfaceType::Plane => 2,
        SurfaceType::BezierSurface => 3 + s.nb_v_poles()?,
        SurfaceType::BSplineSurface => {
            let nbs = nb_v_knots(s)? * s.v_degree()?;
            if nbs < 2 {
                2
            } else {
                nbs
            }
        }
        SurfaceType::Cylinder
        | SurfaceType::Cone
        | SurfaceType::Sphere
        | SurfaceType::Torus
        | SurfaceType::SurfaceOfRevolution
        | SurfaceType::SurfaceOfExtrusion => 15,
        _ => 10,
    })
}

/// C++ `(int)x` on x86-64 (cvttsd2si): truncation, and INT_MIN for NaN or out-of-range values.
#[inline]
pub(crate) fn real_to_int_x86(x: f64) -> i32 {
    if x.is_nan() || x >= 2147483648.0 || x <= -2147483649.0 {
        i32::MIN
    } else {
        x as i32
    }
}

fn nb_samples_range(nbs: i32, f: f64, l: f64, p1: f64, p2: f64) -> i32 {
    let mut n = nbs;
    if nbs > 10 {
        // OCCT's `n *= (int)(...)` overflows when the ratio is infinite or NaN (wraps on x86).
        n = n.wrapping_mul(real_to_int_x86((p2 - p1) / (l - f)));
        if n > nbs || n > 50 {
            n = nbs;
        }
        if n < 5 {
            n = 5;
        }
    }
    n
}

/// Adaptor3d_HSurfaceTool::NbSamplesU(S, u1, u2)
pub fn nb_samples_u_range(s: &Surface, u1: f64, u2: f64) -> Result<i32> {
    let nbs = nb_samples_u(s)?;
    Ok(nb_samples_range(nbs, s.first_u_parameter(), s.last_u_parameter(), u1, u2))
}

/// Adaptor3d_HSurfaceTool::NbSamplesV(S, v1, v2)
pub fn nb_samples_v_range(s: &Surface, v1: f64, v2: f64) -> Result<i32> {
    let nbs = nb_samples_v(s)?;
    Ok(nb_samples_range(nbs, s.first_v_parameter(), s.last_v_parameter(), v1, v2))
}

/// Adaptor3d_HSurfaceTool::IsSurfG1: not ported (see the module header).
pub fn is_surf_g1(_s: &Surface, _along_u: bool, _ang_tol: f64) -> Result<bool> {
    Err(Error::NotImplemented("Adaptor3d_HSurfaceTool::IsSurfG1"))
}
