//! Geom_OffsetSurface::UIso / VIso where the offset has no direct representation: the iso approximated by a
//! B-spline (AdvApprox_ApproxAFunction, 3D tolerance Precision::Approximation, C1, at most 100 segments of
//! degree 14), with OCCT's Geom_OffsetSurface_UIsoEvaluator / VIsoEvaluator. occt-geom has no AdvApprox, so its
//! UIso / VIso refuse these (Error::NotImplemented) and their users here call `u_iso` / `v_iso` instead.

use crate::adv_approx::{ApproxAFunction, EvaluatorFunction};
use crate::error::Result;
use occt_geom::{BSplineCurve, Curve, GeomSurface, Shape, Surface, TrimmedCurve};
use occt_gp::precision;
use std::sync::Arc;

/// Geom_OffsetSurface_UIsoEvaluator (`u` true) or VIsoEvaluator: the point, or the derivative along the
/// running parameter.
struct IsoEvaluator<'a> {
    surface: &'a Surface,
    iso: f64,
    u: bool,
}

impl EvaluatorFunction for IsoEvaluator<'_> {
    fn evaluate(
        &mut self,
        _dimension: i32,
        _start_end: [f64; 2],
        par: f64,
        request: i32,
        result: &mut [f64],
    ) -> Result<i32> {
        let (u, v) = if self.u {
            (self.iso, par)
        } else {
            (par, self.iso)
        };
        let (x, y, z) = if request == 0 {
            self.surface.value(u, v)?.coord()
        } else {
            let d = self.surface.d1(u, v)?;
            if self.u {
                d.d1v.coord()
            } else {
                d.d1u.coord()
            }
        };
        result[0] = x;
        result[1] = y;
        result[2] = z;
        Ok(0)
    }
}

fn approximated(offset: &Surface, iso: f64, u: bool) -> Result<Curve> {
    let (u1, u2, v1, v2) = offset.bounds();
    let (first, last) = if u { (v1, v2) } else { (u1, u2) };
    let mut ev = IsoEvaluator {
        surface: offset,
        iso,
        u,
    };
    let a = ApproxAFunction::new(
        0,
        0,
        1,
        &[],
        &[],
        &[precision::approximation()],
        first,
        last,
        Shape::C1,
        14,
        100,
        &mut ev,
    )?;
    if !a.is_done() {
        return Err(crate::error::Error::Construction(if u {
            "Geom_OffsetSurface : UIso"
        } else {
            "Geom_OffsetSurface : VIso"
        }));
    }
    Ok(Curve::BSpline(BSplineCurve::new(
        a.poles(1),
        a.knots().to_vec(),
        a.multiplicities().to_vec(),
        a.degree(),
        false,
    )?))
}

fn iso(s: &Surface, param: f64, u: bool) -> Result<Curve> {
    let direct = if u { s.u_iso(param) } else { s.v_iso(param) };
    match (direct, s) {
        (Err(occt_geom::Error::NotImplemented(_)), Surface::Offset(_)) => approximated(s, param, u),
        // Geom_RectangularTrimmedSurface::UIso / VIso: the basis's iso, trimmed to the other bounds.
        (Err(occt_geom::Error::NotImplemented(_)), Surface::RectangularTrimmed(t)) => {
            let c = iso(t.basis_surface(), param, u)?;
            let (u1, u2, v1, v2) = s.bounds();
            let (a, b) = if u { (v1, v2) } else { (u1, u2) };
            Ok(Curve::Trimmed(TrimmedCurve::new(
                Arc::new(c),
                a,
                b,
                true,
                true,
            )?))
        }
        (r, _) => Ok(r?),
    }
}

/// Geom_Surface::UIso(U), with an offset surface's approximated iso where occt-geom has none.
pub fn u_iso(s: &Surface, u: f64) -> Result<Curve> {
    iso(s, u, true)
}

/// Geom_Surface::VIso(V), with an offset surface's approximated iso where occt-geom has none.
pub fn v_iso(s: &Surface, v: f64) -> Result<Curve> {
    iso(s, v, false)
}
