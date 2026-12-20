//! GeomLib (TKGeomBase/GeomLib/GeomLib.cxx): To3d, SameRange, BuildCurve3d, parameter-array helpers
//! (RemovePointsFromArray, DensifyArray1OfReal, FuseIntervals) and the deviation measures
//! (EvalMaxParametricDistance, EvalMaxDistanceAlongParameter).

use crate::adv_approx::{ApproxAFunction, EvaluatorFunction, PrefAndRec};
use crate::approx_curve_on_surface::{build_c3d_on_iso_line, is_iso_line};
use crate::error::{Error, Result};
use crate::extrema_pc::LocateExtPC;
use crate::geomlib::MakeCurveFromApprox;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_bspl::bsplclib;
use occt_convert::conic::ParameterisationType;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::surface::Surface;
use occt_geom::{
    BSplineCurve, BezierCurve, Circle, Curve, Ellipse, HCurve, Hyperbola, Line, OffsetCurve, Parabola, Shape, TrimmedCurve,
};
use occt_gp::{elclib, precision, Ax2, Pnt, Trsf2d, Vec2d};
use std::sync::Arc;

#[inline]
fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}
#[inline]
fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// GeomLib::To3d(Position, Curve2d): the 2D curve placed in the plane of Position.
pub fn to3d(position: &Ax2, curve2d: &Curve2d) -> Result<Curve> {
    Ok(match curve2d {
        Curve2d::Trimmed(ct) => {
            let (u1, u2) = (ct.first_parameter(), ct.last_parameter());
            let cc = to3d(position, ct.basis_curve())?;
            Curve::Trimmed(TrimmedCurve::new(Arc::new(cc), u1, u2, true, true)?)
        }
        Curve2d::Offset(co) => {
            let cc = to3d(position, co.basis_curve())?;
            Curve::Offset(OffsetCurve::new(Arc::new(cc), co.offset(), *position.direction(), false)?)
        }
        Curve2d::Bezier(b) => {
            let poles: Vec<Pnt> = b.poles().iter().map(|p| elclib::to3d_pnt(position, p)).collect();
            match b.weights_opt() {
                Some(w) if b.is_rational() => Curve::Bezier(BezierCurve::new_rational(poles, w.to_vec())?),
                _ => Curve::Bezier(BezierCurve::new(poles)?),
            }
        }
        Curve2d::BSpline(b) => {
            let poles: Vec<Pnt> = b.poles().iter().map(|p| elclib::to3d_pnt(position, p)).collect();
            let (k, m) = (b.knots().to_vec(), b.multiplicities().to_vec());
            if b.is_rational() {
                Curve::BSpline(BSplineCurve::new_rational(poles, b.weights(), k, m, b.degree(), b.is_periodic(), true)?)
            } else {
                Curve::BSpline(BSplineCurve::new(poles, k, m, b.degree(), b.is_periodic())?)
            }
        }
        Curve2d::Line(l) => Curve::Line(Line::from_lin(&elclib::to3d_lin(position, &l.lin2d()))),
        Curve2d::Circle(c) => Curve::Circle(Circle::from_circ(&elclib::to3d_circ(position, &c.circ2d()))),
        Curve2d::Ellipse(e) => Curve::Ellipse(Ellipse::from_elips(&elclib::to3d_elips(position, &e.elips2d()))),
        Curve2d::Parabola(p) => Curve::Parabola(Parabola::from_parab(&elclib::to3d_parab(position, &p.parab2d()))),
        Curve2d::Hyperbola(h) => Curve::Hyperbola(Hyperbola::from_hypr(&elclib::to3d_hypr(position, &h.hypr2d()))),
    })
}

/// GeomLib::SameRange(Tolerance, CurvePtr, FirstOnCurve, LastOnCurve, RequestedFirst, RequestedLast,
/// NewCurvePtr): a copy of the pcurve whose [FirstOnCurve, LastOnCurve] runs over [RequestedFirst,
/// RequestedLast]. A null input curve (Standard_Failure in OCCT) is not representable here.
pub fn same_range(
    tolerance: f64,
    curve: &HCurve2d,
    first_on_curve: f64,
    last_on_curve: f64,
    requested_first: f64,
    requested_last: f64,
) -> Result<Option<HCurve2d>> {
    if (last_on_curve - requested_last).abs() <= tolerance && (first_on_curve - requested_first).abs() <= tolerance {
        return Ok(Some(curve.clone()));
    }
    if (last_on_curve - first_on_curve - requested_last + requested_first).abs() <= tolerance {
        match curve.as_ref() {
            Curve2d::Line(l) => {
                let mut line = *l;
                let du = first_on_curve - requested_first;
                let d = *line.direction();
                line.translate(&(Vec2d::from_dir(&d) * du))?;
                Ok(Some(Arc::new(Curve2d::Line(line))))
            }
            Curve2d::Circle(c) => {
                let mut circ = *c;
                let p = *circ.location();
                let du = if circ.circ2d().is_direct() { first_on_curve - requested_first } else { requested_first - first_on_curve };
                let mut trsf = Trsf2d::default();
                trsf.set_rotation(&p, du);
                circ.transform(&trsf)?;
                Ok(Some(Arc::new(Curve2d::Circle(circ))))
            }
            Curve2d::Trimmed(tc) => {
                let new = same_range(tolerance, tc.basis_curve(), first_on_curve, last_on_curve, requested_first, requested_last)?;
                // OCCT: new Geom2d_TrimmedCurve(NewCurvePtr, ...) - a null basis would throw.
                let new = new.ok_or(Error::NullObject("GeomLib::SameRange"))?;
                Ok(Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(new, requested_first, requested_last, true, true)?))))
            }
            _ => {
                if (last_on_curve - first_on_curve).abs() > precision::p_confusion() || (requested_last + requested_first).abs() > precision::p_confusion() {
                    let tc = Curve2d::Trimmed(TrimmedCurve2d::new(curve.clone(), first_on_curve, last_on_curve, true, true)?);
                    let mut bs = occt_convert::geom2d_convert::curve_to_bspline_curve(&tc, ParameterisationType::TgtThetaOver2)?;
                    let mut knots = bs.knots().to_vec();
                    bsplclib::reparametrize(requested_first, requested_last, &mut knots);
                    bs.set_knots(&knots)?;
                    Ok(Some(Arc::new(Curve2d::BSpline(bs))))
                } else {
                    // OCCT leaves NewCurvePtr as the caller passed it.
                    Ok(None)
                }
            }
        }
    } else {
        let check: &Curve2d = match curve.as_ref() {
            Curve2d::Trimmed(t) => t.basis_curve(),
            c => c,
        };
        let tc = if check.is_periodic() {
            if (last_on_curve - first_on_curve).abs() > precision::p_confusion() {
                TrimmedCurve2d::new(curve.clone(), first_on_curve, last_on_curve, true, true)?
            } else {
                TrimmedCurve2d::new(curve.clone(), curve.first_parameter(), curve.last_parameter(), true, true)?
            }
        } else {
            let udeb = cmax(curve.first_parameter(), first_on_curve);
            let ufin = cmin(curve.last_parameter(), last_on_curve);
            if (ufin - udeb).abs() > precision::p_confusion() {
                TrimmedCurve2d::new(curve.clone(), udeb, ufin, true, true)?
            } else {
                TrimmedCurve2d::new(curve.clone(), curve.first_parameter(), curve.last_parameter(), true, true)?
            }
        };
        let mut bs = occt_convert::geom2d_convert::curve_to_bspline_curve(&Curve2d::Trimmed(tc), ParameterisationType::TgtThetaOver2)?;
        let mut knots = bs.knots().to_vec();
        bsplclib::reparametrize(requested_first, requested_last, &mut knots);
        bs.set_knots(&knots)?;
        Ok(Some(Arc::new(Curve2d::BSpline(bs))))
    }
}

/// GeomLib_CurveOnSurfaceEvaluator: always trims on the first call (the saved range starts one unit outside).
struct CosEvaluator<'a> {
    cos: &'a CurveOnSurface,
    first: f64,
    last: f64,
    trim: Option<CurveOnSurface>,
    calls: usize,
}

impl EvaluatorFunction for CosEvaluator<'_> {
    fn evaluate(&mut self, _dimension: i32, se: [f64; 2], parameter: f64, deriv: i32, result: &mut [f64]) -> Result<i32> {
        self.calls += 1;
        if se[0] != self.first || se[1] != self.last {
            self.trim = Some(self.cos.trim(se[0], se[1], precision::p_confusion())?);
            self.first = se[0];
            self.last = se[1];
        }
        let t = self.trim.as_ref().ok_or(Error::NullObject("GeomLib_CurveOnSurfaceEvaluator"))?;
        match deriv {
            0 => {
                let p = t.d0(parameter)?;
                result[..3].copy_from_slice(&[p.x(), p.y(), p.z()]);
            }
            1 => {
                let r = t.d1(parameter)?;
                result[..3].copy_from_slice(&[r.d1.x(), r.d1.y(), r.d1.z()]);
            }
            2 => {
                let r = t.d2(parameter)?;
                result[..3].copy_from_slice(&[r.d2.x(), r.d2.y(), r.d2.z()]);
            }
            _ => {}
        }
        Ok(0)
    }
}

/// Result of GeomLib::BuildCurve3d.
#[derive(Clone, Debug)]
pub struct BuildCurve3d {
    pub curve: Option<HCurve>,
    pub max_deviation: f64,
    pub average_deviation: f64,
    /// Not in OCCT: 0 plane (To3d), 1 isoline, 2 approximation (3 approximation without result).
    pub path: i32,
}

/// GeomLib::BuildCurve3d(Tolerance, Curve, FirstParameter, LastParameter, NewCurvePtr, MaxDeviation,
/// AverageDeviation, Continuity, MaxDegree, MaxSegment).
#[allow(clippy::too_many_arguments)]
pub fn build_curve3d(
    tolerance: f64,
    curve: &CurveOnSurface,
    first: f64,
    last: f64,
    continuity: Shape,
    max_degree: i32,
    max_segment: i32,
) -> Result<BuildCurve3d> {
    let mut out = BuildCurve3d { curve: None, max_deviation: 0., average_deviation: 0., path: 3 };
    if let (Some(Curve2dAdaptor::Geom(gc)), Some(SurfaceAdaptor::Geom(gs))) = (curve.get_curve(), curve.get_surface()) {
        let s = gs.surface().ok_or(Error::NullObject("GeomLib::BuildCurve3d"))?;
        let plane = match s.as_ref() {
            Surface::RectangularTrimmed(rt) => match rt.basis_surface().as_ref() {
                Surface::Plane(p) => Some(*p),
                _ => None,
            },
            Surface::Plane(p) => Some(*p),
            _ => None,
        };
        if let Some(p) = plane {
            let axes = p.position().ax2()?;
            let c2 = gc.curve().ok_or(Error::NullObject("GeomLib::BuildCurve3d"))?;
            out.curve = Some(Arc::new(to3d(&axes, c2)?));
            out.path = 0;
            return Ok(out);
        }
        let ga = Curve2dAdaptor::Geom(gc.clone());
        let trimmed = ga.trim(first, last, precision::p_confusion())?;
        if let Some((is_u, param, fwd)) = is_iso_line(&trimmed)? {
            let sa = SurfaceAdaptor::Geom(gs.clone());
            if let Some((c, err)) = build_c3d_on_iso_line(&trimmed, &sa, first, last, tolerance, is_u, param, fwd)? {
                if err <= tolerance {
                    out.curve = Some(Arc::new(Curve::BSpline(c)));
                    out.path = 1;
                    return Ok(out);
                }
            }
        }
    }
    let c2 = curve.intervals(Shape::C2)?;
    let c3 = curve.intervals(Shape::C3)?;
    let mut ev = CosEvaluator { cos: curve, first: first - 1., last: last + 1., trim: None, calls: 0 };
    let pref = PrefAndRec::new(&c2, &c3, 5.)?;
    let a = ApproxAFunction::with_cutting(0, 0, 1, &[], &[], &[tolerance], first, last, continuity, max_degree, max_segment, &mut ev, &pref)?;
    if a.has_result() {
        let c = MakeCurveFromApprox::new(&a).curve(1)?;
        out.max_deviation = a.max_error(3, 1)?;
        out.average_deviation = a.average_error(3, 1)?;
        out.curve = Some(Arc::new(Curve::BSpline(c)));
        out.path = 2;
    }
    Ok(out)
}

/// GeomLib::RemovePointsFromArray(NumPoints, InParameters, OutParameters)
pub fn remove_points_from_array(num_points: i32, input: &[f64]) -> Vec<f64> {
    // OCCT indices: Lower = 0 here, Upper = n - 1.
    let up = input.len() as i32 - 1;
    let loc_num_points = 0.max(num_points - 2);
    let mut delta = input[up as usize] - input[0];
    delta /= (loc_num_points + 1) as f64;
    let mut num = 1;
    let mut cur = input[0] + delta * 0.5e0;
    let mut ii = 1;
    let mut jj = 0;
    while ii < up && jj < num_points {
        let mut add = 0;
        while ii < up && input[ii as usize] < cur {
            ii += 1;
            add = 1;
        }
        num += add;
        cur += delta;
        jj += 1;
    }
    if num_points <= 2 {
        num = 2;
    }
    let mut index = 2;
    cur = input[0] + delta * 0.5e0;
    let mut out = vec![0.0; num as usize];
    out[0] = input[0];
    ii = 1;
    jj = 0;
    while ii < up && jj < num_points {
        let mut add = 0;
        while ii < up && input[ii as usize] < cur {
            ii += 1;
            add = 1;
        }
        if add != 0 && index <= num {
            out[index as usize - 1] = input[ii as usize - 1];
            index += 1;
        }
        cur += delta;
        jj += 1;
    }
    out[num as usize - 1] = input[up as usize];
    out
}

/// GeomLib::DensifyArray1OfReal(MinNumPoints, InParameters, OutParameters)
pub fn densify_array1_of_real(min_num_points: i32, input: &[f64]) -> Vec<f64> {
    let len = input.len() as i32;
    let up = input.len() - 1;
    if min_num_points > len {
        let in_order = !input.windows(2).any(|w| w[0] > w[1]);
        if in_order {
            let to_add = min_num_points - len;
            let mut delta = input[up] - input[0];
            delta /= (to_add + 1) as f64;
            let num = min_num_points as usize;
            let mut out = vec![0.0; num];
            let mut index = 1usize;
            let mut cur = input[0];
            out[index - 1] = cur;
            index += 1;
            cur += delta;
            let mut ii = 1usize;
            while index <= num && ii <= up {
                while cur < input[ii] && index <= num {
                    out[index - 1] = cur;
                    index += 1;
                    cur += delta;
                }
                if index <= num {
                    out[index - 1] = input[ii];
                }
                index += 1;
                ii += 1;
            }
            out[num - 1] = input[up];
            return out;
        }
    }
    input.to_vec()
}

/// GeomLib::FuseIntervals(I1, I2, Seq, Epspar, IsAdjustToFirstInterval)
pub fn fuse_intervals(i1: &[f64], i2: &[f64], epspar: f64, adjust_to_first: bool) -> Vec<f64> {
    let mut seq = Vec::new();
    let (mut a, mut b) = (0usize, 0usize);
    while a < i1.len() && b < i2.len() {
        let (v1, v2) = (i1[a], i2[b]);
        if (v1 - v2).abs() <= epspar {
            seq.push(if adjust_to_first { v1 } else { (v1 + v2) / 2. });
            a += 1;
            b += 1;
        } else if v1 < v2 {
            seq.push(v1);
            a += 1;
        } else {
            seq.push(v2);
            b += 1;
        }
    }
    if a >= i1.len() {
        seq.extend_from_slice(&i2[b..]);
    }
    if b >= i2.len() {
        seq.extend_from_slice(&i1[a..]);
    }
    seq
}

/// GeomLib::EvalMaxParametricDistance(ACurve, AReferenceCurve, Tolerance, Parameters, MaxDistance)
pub fn eval_max_parametric_distance(curve: &CurveAdaptor, reference: &CurveAdaptor, parameters: &[f64]) -> Result<f64> {
    let mut max_sq = 0.0e0;
    for &p in parameters {
        let p1 = curve.d0(p)?;
        let p2 = reference.d0(p)?;
        max_sq = cmax(max_sq, p1.square_distance(&p2));
    }
    Ok(if max_sq > 0.0e0 { max_sq.sqrt() } else { 0.0e0 })
}

/// GeomLib::EvalMaxDistanceAlongParameter(ACurve, AReferenceCurve, Tolerance, Parameters, MaxDistance)
pub fn eval_max_distance_along_parameter(curve: &CurveAdaptor, reference: &CurveAdaptor, tolerance: f64, parameters: &[f64]) -> Result<f64> {
    let mut max_sq = 0.0e0;
    let tol_sq = tolerance * tolerance;
    let para_tol = reference.resolution(tolerance)?;
    let mut other = parameters[0];
    let p1 = curve.d0(other)?;
    let mut proj = LocateExtPC::new(reference, reference.first_parameter(), reference.last_parameter(), para_tol)?;
    proj.perform(&p1, other)?;
    for &p in parameters {
        let p1 = curve.d0(p)?;
        let p2 = reference.d0(p)?;
        let mut d = p1.square_distance(&p2);
        if d > tol_sq {
            proj.perform(&p1, other)?;
            if proj.is_done() {
                other = proj.point()?.parameter();
                let p2 = reference.d0(other)?;
                d = p1.square_distance(&p2);
            } else {
                d = 0.0e0;
                other = p;
            }
        } else {
            other = p;
        }
        max_sq = cmax(max_sq, d);
    }
    Ok(if max_sq > tol_sq { max_sq.sqrt() } else { tolerance })
}
