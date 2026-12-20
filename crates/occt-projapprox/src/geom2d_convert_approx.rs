//! Geom2dConvert_ApproxCurve (ModelingData/TKGeomBase/Geom2dConvert/Geom2dConvert_ApproxCurve.cxx):
//! approximates a 2D curve (or adaptor) by a C0/C1/C2 BSplineCurve2d using AdvApprox_ApproxAFunction
//! with AdvApprox_PrefAndRec cut points at the C2 and C3 breaks.

use occt_approx2::adv_approx::{ApproxAFunction, EvaluatorFunction, PrefAndRec};
use occt_brepadaptor::Curve2dAdaptor;
use occt_geom::geom2d::{BSplineCurve2d, HCurve2d};
use occt_geom::{Geom2dAdaptorCurve, Shape};
use occt_gp::precision;

use crate::Result;

struct ApproxCurve2dEval {
    fonct: Curve2dAdaptor,
    start_end_sav: [f64; 2],
    pub calls: usize,
}

impl EvaluatorFunction for ApproxCurve2dEval {
    fn evaluate(
        &mut self,
        dimension: i32,
        start_end: [f64; 2],
        par: f64,
        order: i32,
        result: &mut [f64],
    ) -> occt_approx2::Result<i32> {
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
                result[0] = p.x();
                result[1] = p.y();
            }
            1 => {
                let d = self.fonct.d1(par)?;
                result[0] = d.d1.x();
                result[1] = d.d1.y();
            }
            2 => {
                let d = self.fonct.d2(par)?;
                result[0] = d.d2.x();
                result[1] = d.d2.y();
            }
            _ => {
                result[0] = 0.0;
                result[1] = 0.0;
                error_code = 3;
            }
        }
        Ok(error_code)
    }
}

/// Geom2dConvert_ApproxCurve.
#[derive(Clone, Debug)]
pub struct ApproxCurve2dConvert {
    curve: Option<BSplineCurve2d>,
    is_done: bool,
    has_result: bool,
    max_error: f64,
    /// Not in OCCT: evaluator calls (iteration trace).
    pub evaluator_calls: usize,
}

impl ApproxCurve2dConvert {
    /// Geom2dConvert_ApproxCurve(Curve, Tol2d, Order, MaxSegments, MaxDegree).
    pub fn from_geom(curve: &HCurve2d, tol2d: f64, order: Shape, max_segments: i32, max_degree: i32) -> Result<Self> {
        let hc = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(curve)?);
        Self::new(&hc, tol2d, order, max_segments, max_degree)
    }

    /// Geom2dConvert_ApproxCurve(Adaptor, Tol2d, Order, MaxSegments, MaxDegree).
    pub fn new(
        curve: &Curve2dAdaptor,
        tol2d: f64,
        order: Shape,
        max_segments: i32,
        max_degree: i32,
    ) -> Result<Self> {
        let first = curve.first_parameter();
        let last = curve.last_parameter();
        let cut_c2 = curve.intervals(Shape::C2)?;
        let cut_c3 = curve.intervals(Shape::C3)?;
        let cut_tool = PrefAndRec::new(&cut_c2, &cut_c3, 5.0)?;
        let mut ev = ApproxCurve2dEval { fonct: curve.clone(), start_end_sav: [first, last], calls: 0 };
        let approx = ApproxAFunction::with_cutting(
            0,
            1,
            0,
            &[],
            &[tol2d],
            &[],
            first,
            last,
            order,
            max_degree,
            max_segments,
            &mut ev,
            &cut_tool,
        )?;
        let is_done = approx.is_done();
        let has_result = approx.has_result();
        let mut res_curve = None;
        let mut max_error = 0.0;
        if has_result {
            let poles = approx.poles2d(1);
            let knots = approx.knots().to_vec();
            let mults = approx.multiplicities().to_vec();
            let degree = approx.degree();
            res_curve = Some(BSplineCurve2d::new(poles, knots, mults, degree, false)?);
            max_error = approx.max_error(2, 1)?;
        }
        Ok(ApproxCurve2dConvert {
            curve: res_curve,
            is_done,
            has_result,
            max_error,
            evaluator_calls: ev.calls,
        })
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
    pub fn max_error(&self) -> f64 {
        self.max_error
    }
}
