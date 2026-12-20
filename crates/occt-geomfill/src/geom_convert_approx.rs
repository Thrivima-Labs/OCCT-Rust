//! Private helper porting `GeomConvert_ApproxCurve` using `occt_approx2::adv_approx`.
//! Follow-up: move to `occt-projapprox` or `occt-convert` during layering cleanup.

use occt_approx2::adv_approx::{ApproxAFunction, EvaluatorFunction, PrefAndRec};
use occt_geom::{BSplineCurve, GeomAdaptorCurve, HCurve, Shape};
use occt_gp::precision::p_confusion;
use occt_gp::Pnt;

use crate::Result;

struct GeomConvertApproxCurveEval {
    fonct: GeomAdaptorCurve,
    start_end_sav: [f64; 2],
}

impl EvaluatorFunction for GeomConvertApproxCurveEval {
    fn evaluate(
        &mut self,
        dimension: i32,
        start_end: [f64; 2],
        parameter: f64,
        derivative_request: i32,
        result: &mut [f64],
    ) -> occt_approx2::Result<i32> {
        let mut error_code = 0;
        if dimension != 3 {
            error_code = 1;
        }
        if start_end[0] != self.start_end_sav[0] || start_end[1] != self.start_end_sav[1] {
            if let Ok(t) = self.fonct.trim(start_end[0], start_end[1], p_confusion()) {
                self.fonct = t;
            }
            self.start_end_sav = start_end;
        }
        match derivative_request {
            0 => match self.fonct.d0(parameter) {
                Ok(pnt) => {
                    result[0] = pnt.x();
                    result[1] = pnt.y();
                    result[2] = pnt.z();
                }
                Err(_) => error_code = 1,
            },
            1 => match self.fonct.d1(parameter) {
                Ok(d) => {
                    result[0] = d.d1.x();
                    result[1] = d.d1.y();
                    result[2] = d.d1.z();
                }
                Err(_) => error_code = 1,
            },
            2 => match self.fonct.d2(parameter) {
                Ok(d) => {
                    result[0] = d.d2.x();
                    result[1] = d.d2.y();
                    result[2] = d.d2.z();
                }
                Err(_) => error_code = 1,
            },
            _ => {
                result[0] = 0.0;
                result[1] = 0.0;
                result[2] = 0.0;
                error_code = 3;
            }
        }
        Ok(error_code)
    }
}

/// Port of `GeomConvert_ApproxCurve`.
#[allow(dead_code)]
pub struct GeomConvertApproxCurve {
    is_done: bool,
    has_result: bool,
    bspl_curve: Option<BSplineCurve>,
    max_error: f64,
}

#[allow(dead_code)]
impl GeomConvertApproxCurve {
    pub fn from_curve(
        curve: &HCurve,
        tol3d: f64,
        order: Shape,
        max_segments: i32,
        max_degree: i32,
    ) -> Result<Self> {
        let adaptor = GeomAdaptorCurve::new(curve)?;
        Self::from_adaptor(&adaptor, tol3d, order, max_segments, max_degree)
    }

    pub fn from_adaptor(
        curve: &GeomAdaptorCurve,
        tol3d: f64,
        order: Shape,
        max_segments: i32,
        max_degree: i32,
    ) -> Result<Self> {
        let first = curve.first_parameter();
        let last = curve.last_parameter();
        let cut_c2 = curve.intervals(Shape::C2)?;
        let cut_c3 = curve.intervals(Shape::C3)?;

        let cut_tool = PrefAndRec::new(&cut_c2, &cut_c3, 5.0)?;
        let mut ev = GeomConvertApproxCurveEval {
            fonct: curve.clone(),
            start_end_sav: [first, last],
        };
        let approx = ApproxAFunction::with_cutting(
            0,
            0,
            1,
            &[],
            &[],
            &[tol3d],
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
        let mut bspl_curve = None;
        let mut max_error = 0.0;
        if has_result {
            let poles: Vec<Pnt> = approx.poles(1);
            let knots = approx.knots().to_vec();
            let mults = approx.multiplicities().to_vec();
            let degree = approx.degree();
            bspl_curve = Some(BSplineCurve::new(poles, knots, mults, degree, false)?);
            max_error = approx.max_error(3, 1)?;
        }
        Ok(Self {
            is_done,
            has_result,
            bspl_curve,
            max_error,
        })
    }

    pub fn is_done(&self) -> bool {
        self.is_done
    }

    pub fn has_result(&self) -> bool {
        self.has_result
    }

    pub fn curve(&self) -> Option<&BSplineCurve> {
        self.bspl_curve.as_ref()
    }

    pub fn into_curve(self) -> Option<BSplineCurve> {
        self.bspl_curve
    }

    pub fn max_error(&self) -> f64 {
        self.max_error
    }
}
