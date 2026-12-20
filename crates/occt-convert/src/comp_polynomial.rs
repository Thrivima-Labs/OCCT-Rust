//! Convert_CompPolynomialToPoles: a B-spline interpolating a sequence of polynomial pieces at the Schoenberg
//! points of the target knot vector (TKMath/Convert/Convert_CompPolynomialToPoles.cxx).
//!
//! Arrays keep OCCT's layout: `coefficients` holds, per curve, `(max(MaxDegree, Degree) + 1) * Dimension`
//! doubles (coefficient-major); `polynomial_intervals` is `NumCurves x 2` row-major; poles are
//! `NbPoles x Dimension` row-major.

use occt_bspl::{bsplclib, plib};
use occt_geom::{Error, Result};

/// The result of Convert_CompPolynomialToPoles.
#[derive(Clone, Debug, PartialEq)]
pub struct CompPolynomialToPoles {
    pub degree: i32,
    pub dimension: usize,
    pub knots: Vec<f64>,
    pub mults: Vec<i32>,
    pub flat_knots: Vec<f64>,
    /// Row-major `nb_poles x dimension`.
    pub poles: Vec<f64>,
}

impl CompPolynomialToPoles {
    /// Convert_CompPolynomialToPoles(NumCurves, Continuity, Dimension, MaxDegree, NumCoeffPerCurve,
    /// Coefficients, PolynomialIntervals, TrueIntervals): one continuity for every inner knot.
    pub fn new(
        num_curves: i32,
        continuity: i32,
        dimension: i32,
        max_degree: i32,
        num_coeff_per_curve: &[i32],
        coefficients: &[f64],
        polynomial_intervals: &[[f64; 2]],
        true_intervals: &[f64],
    ) -> Result<Self> {
        if num_curves <= 0 || continuity < 0 || max_degree <= 0 || dimension <= 0 {
            return Err(Error::Construction("Convert_CompPolynomialToPoles:bad arguments"));
        }
        let mut degree = 0;
        for ii in 0..num_curves as usize {
            degree = (num_coeff_per_curve[ii] - 1).max(degree);
        }
        if continuity > degree && num_curves > 1 {
            return Err(Error::Construction("Convert_CompPolynomialToPoles:Continuity is too great"));
        }
        let n = num_curves as usize;
        let knots = true_intervals[..n + 1].to_vec();
        let mut mults = vec![degree - continuity; n + 1];
        mults[0] = degree + 1;
        mults[n] = degree + 1;
        Self::perform(degree, knots, mults, num_curves, max_degree, dimension as usize, num_coeff_per_curve, coefficients, polynomial_intervals, true_intervals)
    }

    /// Convert_CompPolynomialToPoles(NumCurves, Dimension, MaxDegree, Continuity[], ...): a continuity per
    /// knot (`continuity[ii - 1]` for the inner knot `ii`, 1-based like OCCT).
    pub fn with_continuities(
        num_curves: i32,
        dimension: i32,
        max_degree: i32,
        continuity: &[i32],
        num_coeff_per_curve: &[i32],
        coefficients: &[f64],
        polynomial_intervals: &[[f64; 2]],
        true_intervals: &[f64],
    ) -> Result<Self> {
        if num_curves <= 0 || max_degree <= 0 || dimension <= 0 {
            return Err(Error::Construction("Convert_CompPolynomialToPoles:bad arguments"));
        }
        let mut degree = 0;
        for ii in 0..num_curves as usize {
            degree = (num_coeff_per_curve[ii] - 1).max(degree);
        }
        let n = num_curves as usize;
        let knots = true_intervals[..n + 1].to_vec();
        let mut mults = vec![0; n + 1];
        for ii in 2..(n + 1) {
            if continuity[ii - 1] > degree && num_curves > 1 {
                return Err(Error::Construction("Convert_CompPolynomialToPoles:Continuity is too great"));
            }
            mults[ii - 1] = degree - continuity[ii - 1];
        }
        mults[0] = degree + 1;
        mults[n] = degree + 1;
        Self::perform(degree, knots, mults, num_curves, max_degree, dimension as usize, num_coeff_per_curve, coefficients, polynomial_intervals, true_intervals)
    }

    /// Convert_CompPolynomialToPoles(Dimension, MaxDegree, Degree, Coefficients, PolynomialIntervals,
    /// TrueIntervals): a single polynomial.
    pub fn single(dimension: i32, max_degree: i32, degree: i32, coefficients: &[f64], polynomial_intervals: [f64; 2], true_intervals: &[f64]) -> Result<Self> {
        if max_degree <= 0 || dimension <= 0 {
            return Err(Error::Construction("Convert_CompPolynomialToPoles:bad arguments"));
        }
        let knots = vec![true_intervals[0], true_intervals[1]];
        let mults = vec![degree + 1, degree + 1];
        Self::perform(degree, knots, mults, 1, max_degree, dimension as usize, &[degree + 1], coefficients, &[polynomial_intervals], true_intervals)
    }

    fn perform(
        degree: i32,
        knots: Vec<f64>,
        mults: Vec<i32>,
        num_curves: i32,
        max_degree: i32,
        dimension: usize,
        num_coeff_per_curve: &[i32],
        coefficients: &[f64],
        polynomial_intervals: &[[f64; 2]],
        true_intervals: &[f64],
    ) -> Result<Self> {
        let mut num_flat_knots = 2 * degree + 2;
        for ii in 2..mults.len() {
            num_flat_knots += mults[ii - 1];
        }
        let num_poles = (num_flat_knots - degree - 1) as usize;
        let mut flat_knots = vec![0.0; num_flat_knots as usize];
        bsplclib::knot_sequence(&knots, &mults, degree, false, &mut flat_knots);
        let mut parameters = vec![0.0; num_poles];
        bsplclib::build_schoenberg_points(degree, &flat_knots, &mut parameters);
        let mut poles = vec![0.0; num_poles * dimension];
        let mut index = 2;
        // 0-based positions of OCCT's Tindex (TrueIntervals.Lower() + 1) and Pindex (LowerRow).
        let mut tindex = 1usize;
        let mut pindex = 0usize;
        let contact_array = vec![0i32; num_poles];
        let stride = (max_degree.max(degree) + 1) as usize * dimension;
        for ii in 0..num_poles {
            while parameters[ii] >= true_intervals[tindex] && index <= num_curves {
                index += 1;
                tindex += 1;
                pindex += 1;
            }
            let mut normalized_value = parameters[ii] - true_intervals[tindex - 1];
            normalized_value /= true_intervals[tindex] - true_intervals[tindex - 1];
            normalized_value = (1.0e0 - normalized_value) * polynomial_intervals[pindex][0] + normalized_value * polynomial_intervals[pindex][1];
            let coeff_index = (index - 2) as usize * stride;
            let deg = num_coeff_per_curve[(index - 2) as usize] - 1;
            plib::no_derivative_eval_polynomial(
                normalized_value,
                deg,
                dimension as i32,
                deg * dimension as i32,
                &coefficients[coeff_index..],
                &mut poles[ii * dimension..(ii + 1) * dimension],
            );
        }
        bsplclib::interpolate(degree, &flat_knots, &parameters, &contact_array, dimension, &mut poles)?;
        Ok(CompPolynomialToPoles { degree, dimension, knots, mults, flat_knots, poles })
    }

    pub fn nb_poles(&self) -> i32 {
        (self.poles.len() / self.dimension) as i32
    }
    pub fn nb_knots(&self) -> i32 {
        self.knots.len() as i32
    }
}
