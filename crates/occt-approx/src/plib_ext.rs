//! PLib functions that occt-bspl does not port yet (private here; follow-up: move to occt-bspl).
//! Port of PLib.cxx: EvalLagrange.

use occt_gp::precision::REAL_SMALL;

/// PLib::EvalLagrange: value and derivatives up to `derivative_request` (capped at `degree`) of the Lagrange
/// polynomial of `degree` through `degree + 1` points of `dimension` coordinates (`values`, flat) at
/// `parameters`. Writes `(min(request, degree) + 1) * dimension` doubles to `results`. Returns 1 (and leaves
/// `results` as OCCT does: untouched) when two parameters are closer than RealSmall.
pub fn eval_lagrange(parameter: f64, derivative_request: i32, degree: i32, dimension: usize, values: &[f64], parameters: &[f64], results: &mut [f64]) -> i32 {
    let local_request = if derivative_request >= degree { degree } else { derivative_request };
    let deg = degree as usize;
    let mut dd = vec![0.0f64; (deg + 1) * dimension];
    dd.copy_from_slice(&values[..(deg + 1) * dimension]);
    let mut ii = degree;
    while ii >= 0 {
        let mut jj = degree;
        while jj > degree - ii {
            let index = jj as usize * dimension;
            let index1 = index - dimension;
            for kk in 0..dimension {
                dd[index + kk] -= dd[index1 + kk];
            }
            let mut difference = parameters[jj as usize] - parameters[(jj - degree - 1 + ii) as usize];
            if difference.abs() < REAL_SMALL {
                return 1;
            }
            difference = 1.0e0 / difference;
            for kk in 0..dimension {
                dd[index + kk] *= difference;
            }
            jj -= 1;
        }
        ii -= 1;
    }
    let index = deg * dimension;
    results[..dimension].copy_from_slice(&dd[index..index + dimension]);
    for r in results.iter_mut().take((local_request as usize + 1) * dimension).skip(dimension) {
        *r = 0.0e0;
    }
    let mut ii = degree;
    while ii >= 1 {
        let difference = parameter - parameters[(ii - 1) as usize];
        let mut jj = local_request;
        while jj > 0 {
            let index = jj as usize * dimension;
            let index1 = index - dimension;
            for kk in 0..dimension {
                results[index + kk] *= difference;
                results[index + kk] += results[index1 + kk] * jj as f64;
            }
            jj -= 1;
        }
        let index = (ii - 1) as usize * dimension;
        for kk in 0..dimension {
            results[kk] *= difference;
            results[kk] += dd[index + kk];
        }
        ii -= 1;
    }
    0
}
