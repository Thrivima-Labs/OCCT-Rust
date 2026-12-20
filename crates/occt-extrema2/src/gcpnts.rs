//! GCPnts_AbscissaPoint::Length(C) (with CPnts_AbscissaPoint::Length): the curve length by Gauss integration of
//! |C'(u)|, interval by interval on a curve with several CN pieces. Extrema_GGenExtCC compares the two curves'
//! lengths with it to rebalance their sampling intervals.

use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{CurveType, GeomCurve, Shape};
use occt_math::{Function, GaussSingleIntegration};

use crate::curve::{Curve2, Curve3};
use crate::{Error, Result};

/// CPnts_MyGaussFunction on f3d: |C'(x)|. An evaluation error is kept and returned once the integration ends.
struct Speed<'a, C: Curve3 + ?Sized> {
    c: &'a C,
    err: Option<occt_extrema::Error>,
}

impl<C: Curve3 + ?Sized> Function for Speed<'_, C> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        match self.c.d1(x) {
            Ok((_, v)) => {
                *f = v.magnitude();
                true
            }
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e);
                }
                *f = 0.0;
                true
            }
        }
    }
}

/// CPnts_AbscissaPoint's order(C).
fn order<C: Curve3 + ?Sized>(c: &C) -> Result<i32> {
    Ok(match c.get_type() {
        CurveType::Line => 2,
        CurveType::Parabola => 5,
        CurveType::BezierCurve => 24.min(2 * c.degree()?),
        CurveType::BSplineCurve => 24.min(2 * c.nb_poles()? - 1),
        _ => 10,
    })
}

/// CPnts_AbscissaPoint::Length(C, U1, U2)
fn cpnts_length<C: Curve3 + ?Sized>(c: &C, u1: f64, u2: f64) -> Result<f64> {
    let ord = order(c)?;
    let mut f = Speed { c, err: None };
    let g = GaussSingleIntegration::new(&mut f, u1, u2, ord);
    if let Some(e) = f.err {
        return Err(e.into());
    }
    if !g.is_done() {
        return Err(Error::Construction("CPnts_AbscissaPoint::Length"));
    }
    Ok(g.value()?.abs())
}

/// GCPnts_AbscissaPoint::Length(C, U1, U2)
pub fn length_range<C: Curve3 + ?Sized>(c: &C, u1: f64, u2: f64) -> Result<f64> {
    // computeType
    if c.nb_intervals(Shape::CN)? > 1 {
        let n = c.nb_intervals(Shape::CN)?;
        let ti = c.intervals(Shape::CN)?;
        let uu1 = u1.min(u2);
        let uu2 = u1.max(u2);
        let mut l = 0.0;
        for i in 0..n as usize {
            if ti[i] > uu2 {
                break;
            }
            if ti[i + 1] < uu1 {
                continue;
            }
            l += cpnts_length(c, ti[i].max(uu1), ti[i + 1].min(uu2))?;
        }
        return Ok(l);
    }
    let ratio = match c.get_type() {
        CurveType::Line => Some(1.0),
        CurveType::Circle => Some(c.circle()?.radius()),
        CurveType::BezierCurve => {
            let bz = c.bezier()?;
            if bz.nb_poles() == 2 && !bz.is_rational() {
                Some(bz.dn(0.0, 1)?.magnitude())
            } else {
                None
            }
        }
        CurveType::BSplineCurve => {
            let bs = c.bspline()?;
            if bs.nb_poles() == 2 && !bs.is_rational() {
                Some(bs.dn(bs.first_parameter(), 1)?.magnitude())
            } else {
                None
            }
        }
        _ => None,
    };
    match ratio {
        Some(r) => Ok((u2 - u1).abs() * r),
        None => cpnts_length(c, u1, u2),
    }
}

/// GCPnts_AbscissaPoint::Length(C)
pub fn length<C: Curve3 + ?Sized>(c: &C) -> Result<f64> {
    length_range(c, c.first_parameter(), c.last_parameter())
}

// ---- 2D (GCPnts_AbscissaPoint::Length on Adaptor2d_Curve2d: the same template) ----

struct Speed2<'a, C: Curve2 + ?Sized> {
    c: &'a C,
    err: Option<Error>,
}

impl<C: Curve2 + ?Sized> Function for Speed2<'_, C> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        match self.c.d1(x) {
            Ok((_, v)) => {
                *f = v.magnitude();
                true
            }
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e);
                }
                *f = 0.0;
                true
            }
        }
    }
}

fn order2<C: Curve2 + ?Sized>(c: &C) -> Result<i32> {
    Ok(match c.get_type() {
        CurveType::Line => 2,
        CurveType::Parabola => 5,
        CurveType::BezierCurve => 24.min(2 * c.degree()?),
        CurveType::BSplineCurve => 24.min(2 * c.nb_poles()? - 1),
        _ => 10,
    })
}

fn cpnts_length2<C: Curve2 + ?Sized>(c: &C, u1: f64, u2: f64) -> Result<f64> {
    let ord = order2(c)?;
    let mut f = Speed2 { c, err: None };
    let g = GaussSingleIntegration::new(&mut f, u1, u2, ord);
    if let Some(e) = f.err {
        return Err(e);
    }
    if !g.is_done() {
        return Err(Error::Construction("CPnts_AbscissaPoint::Length"));
    }
    Ok(g.value()?.abs())
}

/// GCPnts_AbscissaPoint::Length(C, U1, U2) on a 2D curve.
pub fn length2d_range<C: Curve2 + ?Sized>(c: &C, u1: f64, u2: f64) -> Result<f64> {
    if c.nb_intervals(Shape::CN)? > 1 {
        let n = c.nb_intervals(Shape::CN)?;
        let ti = c.intervals(Shape::CN)?;
        let uu1 = u1.min(u2);
        let uu2 = u1.max(u2);
        let mut l = 0.0;
        for i in 0..n as usize {
            if ti[i] > uu2 {
                break;
            }
            if ti[i + 1] < uu1 {
                continue;
            }
            l += cpnts_length2(c, ti[i].max(uu1), ti[i + 1].min(uu2))?;
        }
        return Ok(l);
    }
    let ratio = match c.get_type() {
        CurveType::Line => Some(1.0),
        CurveType::Circle => Some(c.circle()?.radius()),
        CurveType::BezierCurve => {
            let bz = c.bezier()?;
            if bz.nb_poles() == 2 && !bz.is_rational() {
                Some(bz.dn(0.0, 1)?.magnitude())
            } else {
                None
            }
        }
        CurveType::BSplineCurve => {
            let bs = c.bspline()?;
            if bs.nb_poles() == 2 && !bs.is_rational() {
                Some(bs.dn(bs.first_parameter(), 1)?.magnitude())
            } else {
                None
            }
        }
        _ => None,
    };
    match ratio {
        Some(r) => Ok((u2 - u1).abs() * r),
        None => cpnts_length2(c, u1, u2),
    }
}

/// GCPnts_AbscissaPoint::Length(C) on a 2D curve.
pub fn length2d<C: Curve2 + ?Sized>(c: &C) -> Result<f64> {
    length2d_range(c, c.first_parameter(), c.last_parameter())
}
