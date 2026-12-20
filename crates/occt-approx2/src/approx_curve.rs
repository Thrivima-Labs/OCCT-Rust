//! Approx_Curve3d and Approx_Curve2d (TKGeomBase/Approx): B-spline approximation of a 3D or 2D curve adaptor by
//! AdvApprox, cut at the C2 breaks first (PrefAndRec over the C2 and C3 intervals).

use crate::adv_approx::{ApproxAFunction, EvaluatorFunction, PrefAndRec};
use crate::error::Result;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor};
use occt_geom::geom2d::BSplineCurve2d;
use occt_geom::{BSplineCurve, Shape};
use occt_gp::{precision, Pnt2d};

/// Approx_Curve3d_Eval
struct Eval3d {
    fonct: CurveAdaptor,
    start_end_sav: [f64; 2],
    calls: usize,
}

impl EvaluatorFunction for Eval3d {
    fn evaluate(&mut self, dimension: i32, start_end: [f64; 2], par: f64, order: i32, result: &mut [f64]) -> Result<i32> {
        self.calls += 1;
        let mut error_code = 0;
        if dimension != 3 {
            error_code = 1;
        }
        if start_end[0] != self.start_end_sav[0] || start_end[1] != self.start_end_sav[1] {
            self.fonct = self.fonct.trim(start_end[0], start_end[1], precision::p_confusion())?;
            self.start_end_sav = start_end;
        }
        match order {
            0 => {
                let p = self.fonct.value(par)?;
                result[..3].copy_from_slice(&[p.x(), p.y(), p.z()]);
            }
            1 => {
                let r = self.fonct.d1(par)?;
                result[..3].copy_from_slice(&[r.d1.x(), r.d1.y(), r.d1.z()]);
            }
            2 => {
                let r = self.fonct.d2(par)?;
                result[..3].copy_from_slice(&[r.d2.x(), r.d2.y(), r.d2.z()]);
            }
            _ => {
                result[..3].fill(0.);
                error_code = 3;
            }
        }
        Ok(error_code)
    }
}

/// Approx_Curve2d_Eval
struct Eval2d {
    fonct: Curve2dAdaptor,
    start_end_sav: [f64; 2],
    calls: usize,
}

impl EvaluatorFunction for Eval2d {
    fn evaluate(&mut self, dimension: i32, start_end: [f64; 2], par: f64, order: i32, result: &mut [f64]) -> Result<i32> {
        self.calls += 1;
        let mut error_code = 0;
        if dimension != 2 {
            error_code = 1;
        }
        if par < start_end[0] || par > start_end[1] {
            error_code = 2;
        }
        if start_end[0] != self.start_end_sav[0] || start_end[1] != self.start_end_sav[1] {
            self.fonct = self.fonct.trim(start_end[0], start_end[1], precision::p_confusion())?;
            self.start_end_sav = start_end;
        }
        match order {
            0 => {
                let p = self.fonct.value(par)?;
                result[..2].copy_from_slice(&[p.x(), p.y()]);
            }
            1 => {
                let r = self.fonct.d1(par)?;
                result[..2].copy_from_slice(&[r.d1.x(), r.d1.y()]);
            }
            2 => {
                let r = self.fonct.d2(par)?;
                result[..2].copy_from_slice(&[r.d2.x(), r.d2.y()]);
            }
            _ => {
                result[..2].fill(0.);
                error_code = 3;
            }
        }
        Ok(error_code)
    }
}

/// Approx_Curve3d
#[derive(Clone, Debug)]
pub struct ApproxCurve3d {
    curve: Option<BSplineCurve>,
    is_done: bool,
    has_result: bool,
    max_error: f64,
    /// Not in OCCT: evaluator calls (the iteration count).
    pub evaluator_calls: usize,
}

impl ApproxCurve3d {
    /// Approx_Curve3d(Curve, Tol3d, Order, MaxSegments, MaxDegree)
    pub fn new(curve: &CurveAdaptor, tol3d: f64, order: Shape, max_segments: i32, max_degree: i32) -> Result<Self> {
        let first = curve.first_parameter();
        let last = curve.last_parameter();
        let c2 = curve.intervals(Shape::C2)?;
        let c3 = curve.intervals(Shape::C3)?;
        let cut = PrefAndRec::new(&c2, &c3, 5.)?;
        let mut ev = Eval3d { fonct: curve.clone(), start_end_sav: [first, last], calls: 0 };
        let a = ApproxAFunction::with_cutting(0, 0, 1, &[], &[], &[tol3d], first, last, order, max_degree, max_segments, &mut ev, &cut)?;
        let mut r = ApproxCurve3d { curve: None, is_done: a.is_done(), has_result: a.has_result(), max_error: 0., evaluator_calls: ev.calls };
        if r.has_result {
            r.curve = Some(BSplineCurve::new(a.poles(1), a.knots().to_vec(), a.multiplicities().to_vec(), a.degree(), false)?);
            r.max_error = a.max_error(3, 1)?;
        }
        Ok(r)
    }
    pub fn curve(&self) -> Option<&BSplineCurve> {
        self.curve.as_ref()
    }
    pub fn is_done(&self) -> bool {
        self.is_done
    }
    pub fn has_result(&self) -> bool {
        self.has_result
    }
    pub fn max_error(&self) -> f64 {
        self.max_error
    }
}

/// Approx_Curve2d
#[derive(Clone, Debug)]
pub struct ApproxCurve2d {
    curve: Option<BSplineCurve2d>,
    is_done: bool,
    has_result: bool,
    max_error_u: f64,
    max_error_v: f64,
    /// Not in OCCT: evaluator calls (the iteration count).
    pub evaluator_calls: usize,
}

impl ApproxCurve2d {
    /// Approx_Curve2d(C2D, First, Last, TolU, TolV, Continuity, MaxDegree, MaxSegments). As in OCCT the C2/C3
    /// breaks are those of the whole adaptor (its Trim result is discarded).
    pub fn new(c2d: &Curve2dAdaptor, first: f64, last: f64, tol_u: f64, tol_v: f64, continuity: Shape, max_degree: i32, max_segments: i32) -> Result<Self> {
        // OCCT: C2D->Trim(First, Last, PConfusion) with the result unused (it can still throw).
        let _ = c2d.trim(first, last, precision::p_confusion())?;
        let c2 = c2d.intervals(Shape::C2)?;
        let c3 = c2d.intervals(Shape::C3)?;
        let cut = PrefAndRec::new(&c2, &c3, 5.)?;
        let mut ev = Eval2d { fonct: c2d.clone(), start_end_sav: [first, last], calls: 0 };
        let a = ApproxAFunction::with_cutting(2, 0, 0, &[tol_u, tol_v], &[], &[], first, last, continuity, max_degree, max_segments, &mut ev, &cut)?;
        let mut r = ApproxCurve2d {
            curve: None,
            is_done: a.is_done(),
            has_result: a.has_result(),
            max_error_u: 0.,
            max_error_v: 0.,
            evaluator_calls: ev.calls,
        };
        if r.has_result {
            let pu = a.poles1d(1);
            let pv = a.poles1d(2);
            let poles: Vec<Pnt2d> = pu.iter().zip(&pv).map(|(&u, &v)| Pnt2d::new(u, v)).collect();
            r.curve = Some(BSplineCurve2d::new(poles, a.knots().to_vec(), a.multiplicities().to_vec(), a.degree(), false)?);
            r.max_error_u = a.max_error(1, 1)?;
            r.max_error_v = a.max_error(1, 2)?;
        }
        Ok(r)
    }
    pub fn curve(&self) -> Option<&BSplineCurve2d> {
        self.curve.as_ref()
    }
    pub fn is_done(&self) -> bool {
        self.is_done
    }
    pub fn has_result(&self) -> bool {
        self.has_result
    }
    pub fn max_error_2d_u(&self) -> f64 {
        self.max_error_u
    }
    pub fn max_error_2d_v(&self) -> f64 {
        self.max_error_v
    }
}
