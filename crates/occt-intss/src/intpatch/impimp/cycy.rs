//! Port of the cylinder/cylinder part of IntPatch_ImpImpIntersection.cxx (OCCT 8.0.2): the file-local
//! `ComputationMethods` (stCoeffsValue, CylCylMonotonicity, CylCylComputeParameters ×3), `WorkWithBoundaries`
//! (AddBoundaryPoint with its MathRoot::Brent V-boundary search, BoundariesComputing, BoundaryEstimation),
//! MinMax, ExtremaLineLine, VBoundaryPrecise, DeltaU1Computing, StepComputing, CyCyAnalyticalIntersect,
//! ShortCosForm, InscribePoint, InscribeInterval, ExcludeNearElements, AddPointIntoWL, SeekAdditionalPoints,
//! CriticalPointsComputing, CyCyNoGeometric and IntCyCy.
//!
//! Bit-identity notes:
//! - OCCT's compiled code calls glibc `sincos` for sin/cos of U1 and U2 in CylCylComputeParameters (V1, V2) and in
//!   the step computation of CyCyNoGeometric (checked with objdump on an -O3 build of the .cxx; the shipped
//!   libTKGeomAlgo.so has the same 4 sincos, 4 cos and no lone sin in this file). Elsewhere only `cos`/`acos`.
//! - `std::sort` on at most 16 elements is libstdc++'s insertion sort: ported literally (`insertion_sort`).
//! - `MathRoot::Brent` (a header template in OCCT 8) is ported here privately (`brent`).
//! - `Standard_DivideByZero_Raise_if` in CylCylComputeParameters is compiled out of the release build; the port
//!   follows the release build (no error).

// OCCT's clamps and late initialisations are kept literally.
#![allow(clippy::manual_clamp, clippy::needless_late_init, clippy::assign_op_pattern)]

use super::IntStatus;
use crate::intpatch::gline::GLine;
use crate::intpatch::line::{Line, LineTrans};
use crate::intpatch::point::Point;
use crate::intpatch::wline::{WLType, WLine};
use crate::intsurf::quadric::Quadric;
use crate::intsurf::{LineOn2S, PntOn2S, Situation, TypeTrans};
use crate::{Error, Result};
use occt_bnd::bnd_box2d::BndBox2d;
use occt_bnd::bnd_range::BndRange;
use occt_gp::elclib;
use occt_gp::precision;
use occt_gp::{Ax1, Cylinder, Dir, Lin, Pnt, Pnt2d, Vec3, XYZ};
use occt_intana::{QuadQuadGeo, ResultType};
use occt_math::Matrix;
use std::f64::consts::{FRAC_PI_2, PI};

/// If |a| <= A_NUL_VALUE then a is considered to be 0.
const A_NUL_VALUE: f64 = 1.0e-11;
const REAL_LAST: f64 = f64::MAX;
const REAL_FIRST: f64 = -f64::MAX;
const REAL_SMALL: f64 = f64::MIN_POSITIVE;

/// Standard IsEqual(double, double).
#[inline]
fn is_equal(a: f64, b: f64) -> bool {
    (a - b).abs() < REAL_SMALL
}

/// std::min
#[inline]
fn std_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// std::max
#[inline]
fn std_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// RealToInt (x86: a NaN converts to INT_MIN).
#[inline]
fn real_to_int(v: f64) -> i32 {
    if v.is_nan() || v < i32::MIN as f64 {
        i32::MIN
    } else if v > i32::MAX as f64 {
        i32::MAX
    } else {
        v as i32
    }
}

/// gp_Dir(gp_XYZ) of the release build: no null check.
#[inline]
fn dir_unchecked(c: XYZ) -> Dir {
    let sq = c.x * c.x + c.y * c.y + c.z * c.z;
    let res = occt_gp::gp::resolution();
    if sq >= (1.0 - res) && sq <= (1.0 + res) {
        return Dir::from_xyz_unchecked(c);
    }
    let d = sq.sqrt();
    Dir::from_xyz_unchecked(XYZ::new(c.x / d, c.y / d, c.z / d))
}

/// gp_Vec::Angle of the release build (the null-magnitude check is compiled out).
#[inline]
fn vec_angle(a: &Vec3, b: &Vec3) -> f64 {
    dir_unchecked(a.0).angle(&dir_unchecked(b.0))
}

/// libstdc++'s `std::__insertion_sort` (what `std::sort` runs on 16 elements or fewer), with `less` as `<`.
fn insertion_sort<T: Copy>(a: &mut [T], less: impl Fn(&T, &T) -> bool) {
    let n = a.len();
    if n == 0 {
        return;
    }
    for i in 1..n {
        let val = a[i];
        if less(&val, &a[0]) {
            let mut k = i;
            while k > 0 {
                a[k] = a[k - 1];
                k -= 1;
            }
            a[0] = val;
        } else {
            let mut last = i;
            let mut next = i - 1;
            while less(&val, &a[next]) {
                a[last] = a[next];
                last = next;
                next -= 1;
            }
            a[last] = val;
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// ComputationMethods
// ---------------------------------------------------------------------------------------------------------------

/// ComputationMethods::stCoeffsValue: coefficients of the cylinder/cylinder system (see the OCCT comment on
/// ComputationMethods). Vectors are math_Vector(1..3) stored 0-based.
/// All of OCCT's members are kept (some are only computed, as in OCCT).
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(super) struct CoeffsValue {
    pub vec_a1: [f64; 3],
    pub vec_a2: [f64; 3],
    pub vec_b1: [f64; 3],
    pub vec_b2: [f64; 3],
    pub vec_c1: [f64; 3],
    pub vec_c2: [f64; 3],
    pub vec_d: [f64; 3],

    pub k21: f64,
    pub k11: f64,
    pub l21: f64,
    pub l11: f64,
    pub m1: f64,

    pub k22: f64,
    pub k12: f64,
    pub l22: f64,
    pub l12: f64,
    pub m2: f64,

    pub k1: f64,
    pub l1: f64,
    pub k2: f64,
    pub l2: f64,

    pub fiv1: f64,
    pub psiv1: f64,
    pub fiv2: f64,
    pub psiv2: f64,

    pub b: f64,
    pub c: f64,
    pub fi1: f64,
    pub fi2: f64,
}

#[inline]
fn xyz3(v: XYZ) -> [f64; 3] {
    [v.x, v.y, v.z]
}

impl CoeffsValue {
    /// stCoeffsValue(theCyl1, theCyl2). Err (Standard_Failure) when the axes are parallel.
    pub(super) fn new(cyl1: &Cylinder, cyl2: &Cylinder) -> Result<CoeffsValue> {
        let mut a1 = xyz3(cyl1.position().x_direction().xyz().multiplied(-cyl1.radius()));
        let mut a2 = xyz3(cyl2.position().x_direction().xyz().multiplied(cyl2.radius()));
        let mut b1 = xyz3(cyl1.position().y_direction().xyz().multiplied(-cyl1.radius()));
        let mut b2 = xyz3(cyl2.position().y_direction().xyz().multiplied(cyl2.radius()));
        let mut c1 = xyz3(cyl1.axis().direction().xyz());
        let mut c2 = xyz3(cyl2.axis().direction().xyz().reversed());
        let mut d = xyz3(cyl2.location().0.subtracted(cyl1.location().0));

        #[derive(PartialEq)]
        enum Couple {
            C12,
            C23,
            C13,
        }

        let delta1 = c1[0] * c2[1] - c1[1] * c2[0]; // 1-2
        let delta2 = c1[1] * c2[2] - c1[2] * c2[1]; // 2-3
        let delta3 = c1[0] * c2[2] - c1[2] * c2[0]; // 1-3
        let abs_d1 = delta1.abs();
        let abs_d2 = delta2.abs();
        let abs_d3 = delta3.abs();

        let (couple, det_v1v2) = if abs_d1 >= abs_d2 {
            if abs_d3 > abs_d1 {
                (Couple::C13, delta3)
            } else {
                (Couple::C12, delta1)
            }
        } else if abs_d3 > abs_d2 {
            (Couple::C13, delta3)
        } else {
            (Couple::C23, delta2)
        };

        if det_v1v2.abs() < precision::angular() {
            return Err(Error::Failure("Error. Exception in divide by zerro (IntCyCyTrim)!!!!"));
        }

        match couple {
            Couple::C12 => {}
            Couple::C23 => {
                for v in [&mut a1, &mut a2, &mut b1, &mut b2, &mut c1, &mut c2, &mut d] {
                    let t = *v;
                    v[0] = t[1];
                    v[1] = t[2];
                    v[2] = t[0];
                }
            }
            Couple::C13 => {
                for v in [&mut a1, &mut a2, &mut b1, &mut b2, &mut c1, &mut c2, &mut d] {
                    let t = *v;
                    v[1] = t[2];
                    v[2] = t[1];
                }
            }
        }

        let k21 = (c2[1] * b2[0] - c2[0] * b2[1]) / det_v1v2;
        let k11 = (c2[1] * b1[0] - c2[0] * b1[1]) / det_v1v2;
        let l21 = (c2[1] * a2[0] - c2[0] * a2[1]) / det_v1v2;
        let l11 = (c2[1] * a1[0] - c2[0] * a1[1]) / det_v1v2;
        let m1 = (c2[1] * d[0] - c2[0] * d[1]) / det_v1v2;

        let k22 = (c1[0] * b2[1] - c1[1] * b2[0]) / det_v1v2;
        let k12 = (c1[0] * b1[1] - c1[1] * b1[0]) / det_v1v2;
        let l22 = (c1[0] * a2[1] - c1[1] * a2[0]) / det_v1v2;
        let l12 = (c1[0] * a1[1] - c1[1] * a1[0]) / det_v1v2;
        let m2 = (c1[0] * d[1] - c1[1] * d[0]) / det_v1v2;

        let (k1, fiv1) = short_cos_form(l11, k11);
        let (l1, psiv1) = short_cos_form(l21, k21);
        let (k2, fiv2) = short_cos_form(l12, k12);
        let (l2, psiv2) = short_cos_form(l22, k22);

        let a_a1 = c1[2] * k21 + c2[2] * k22 - b2[2]; // sinU2
        let a_a2 = c1[2] * l21 + c2[2] * l22 - a2[2]; // cosU2
        let a_b1 = b1[2] - c1[2] * k11 - c2[2] * k12; // sinU1
        let a_b2 = a1[2] - c1[2] * l11 - c2[2] * l12; // cosU1

        let mut c = d[2] - c1[2] * m1 - c2[2] * m2;

        let (mut b, fi1) = short_cos_form(a_b2, a_b1);
        let (a, fi2) = short_cos_form(a_a2, a_a1);

        b /= a;
        c /= a;

        Ok(CoeffsValue {
            vec_a1: a1,
            vec_a2: a2,
            vec_b1: b1,
            vec_b2: b2,
            vec_c1: c1,
            vec_c2: c2,
            vec_d: d,
            k21,
            k11,
            l21,
            l11,
            m1,
            k22,
            k12,
            l22,
            l12,
            m2,
            k1,
            l1,
            k2,
            l2,
            fiv1,
            psiv1,
            fiv2,
            psiv2,
            b,
            c,
            fi1,
            fi2,
        })
    }
}

/// ShortCosForm: theCosFactor*cosA + theSinFactor*sinA as theCoeff*cos(A - theAngle). Returns (coeff, angle).
fn short_cos_form(cos_factor: f64, sin_factor: f64) -> (f64, f64) {
    let coeff = (cos_factor * cos_factor + sin_factor * sin_factor).sqrt();
    if is_equal(coeff, 0.0) {
        return (coeff, 0.0);
    }

    let mut angle = (cos_factor / coeff).abs().acos();

    if sin_factor > 0.0 {
        if is_equal(cos_factor, 0.0) {
            angle = PI / 2.0;
        } else if cos_factor < 0.0 {
            angle = PI - angle;
        }
    } else if is_equal(sin_factor, 0.0) {
        if cos_factor < 0.0 {
            angle = PI;
        }
    }
    if sin_factor < 0.0 {
        if cos_factor > 0.0 {
            angle = 2.0 * PI - angle;
        } else if is_equal(cos_factor, 0.0) {
            angle = 3.0 * PI / 2.0;
        } else if cos_factor < 0.0 {
            angle = PI + angle;
        }
    }
    (coeff, angle)
}

/// ComputationMethods::CylCylMonotonicity: whether U2(U1) is increasing. None for a bad line index.
pub(super) fn cyl_cyl_monotonicity(u1par: f64, wl_index: usize, coeffs: &CoeffsValue, period: f64) -> Option<bool> {
    let is_plus = match wl_index {
        0 => true,
        1 => false,
        _ => return None,
    };

    let mut u1_temp = u1par - coeffs.fi1;
    inscribe_point(0.0, period, &mut u1_temp, 0.0, period, false);

    let mut is_increasing = true;

    if ((PI - u1_temp) < REAL_SMALL) && (u1_temp < period) {
        is_increasing = false;
    }

    if coeffs.b < 0.0 {
        is_increasing = !is_increasing;
    }

    if !is_plus {
        is_increasing = !is_increasing;
    }

    Some(is_increasing)
}

/// ComputationMethods::CylCylComputeParameters(U1, WLIndex, Coeffs, U2, Delta): U2 and, if asked, the estimated
/// tolerance of its computation.
pub(super) fn cyl_cyl_compute_u2(
    u1par: f64,
    wl_index: usize,
    coeffs: &CoeffsValue,
    u2: &mut f64,
    delta: Option<&mut f64>,
) -> bool {
    // This formula is got from some experience and can be changed.
    let tol0 = std_min(10.0 * occt_math::epsilon(1.0) * coeffs.b, A_NUL_VALUE);
    let tol = 1.0 - tol0;

    if wl_index > 1 {
        return false;
    }

    let sign = if wl_index != 0 { -1.0 } else { 1.0 };

    let mut arg = occt_libm::cos(u1par - coeffs.fi1);
    arg = coeffs.b * arg + coeffs.c;

    if arg >= tol {
        if let Some(d) = delta {
            *d = 0.0;
        }
        arg = 1.0;
    } else if arg <= -tol {
        if let Some(d) = delta {
            *d = 0.0;
        }
        arg = -1.0;
    } else if let Some(d) = delta {
        // Standard_DivideByZero_Raise_if is compiled out of the release build.
        let a_delta = std_min(1.0 - arg, 1.0 + arg);
        *d = tol0 / (a_delta * (2.0 - a_delta)).sqrt();
    }

    *u2 = arg.acos();
    *u2 = coeffs.fi2 + sign * *u2;

    true
}

/// ComputationMethods::CylCylComputeParameters(U1, U2, Coeffs, V1, V2).
pub(super) fn cyl_cyl_compute_v(u1: f64, u2: f64, coeffs: &CoeffsValue, v1: &mut f64, v2: &mut f64) -> bool {
    // OCCT's binary calls sincos for both U2 and U1.
    let (s2, c2) = occt_gp::sin_cos(u2);
    let (s1, c1) = occt_gp::sin_cos(u1);
    *v1 = coeffs.k21 * s2 + coeffs.k11 * s1 + coeffs.l21 * c2 + coeffs.l11 * c1 + coeffs.m1;
    *v2 = coeffs.k22 * s2 + coeffs.k12 * s1 + coeffs.l22 * c2 + coeffs.l12 * c1 + coeffs.m2;
    true
}

/// ComputationMethods::CylCylComputeParameters(U1, WLIndex, Coeffs, U2, V1, V2).
pub(super) fn cyl_cyl_compute_all(
    u1par: f64,
    wl_index: usize,
    coeffs: &CoeffsValue,
    u2: &mut f64,
    v1: &mut f64,
    v2: &mut f64,
) -> bool {
    if !cyl_cyl_compute_u2(u1par, wl_index, coeffs, u2, None) {
        return false;
    }
    if !cyl_cyl_compute_v(u1par, *u2, coeffs, v1, v2) {
        return false;
    }
    true
}

// ---------------------------------------------------------------------------------------------------------------
// Small helpers
// ---------------------------------------------------------------------------------------------------------------

/// MinMax: orders the two parameters.
#[inline]
fn min_max(par_min: &mut f64, par_max: &mut f64) {
    if *par_min > *par_max {
        std::mem::swap(par_min, par_max);
    }
}

/// ExtremaLineLine: parameters of the extrema between two lines.
#[inline]
fn extrema_line_line(c1: &Ax1, c2: &Ax1, cos_a: f64, sq_sin_a: f64) -> (f64, f64) {
    let d1 = c1.direction().xyz();
    let d2 = c2.direction().xyz();
    let l1l2 = c2.location().0.subtracted(c1.location().0);
    let d1l = d1.dot(l1l2);
    let d2l = d2.dot(l1l2);
    ((d1l - cos_a * d2l) / sq_sin_a, (cos_a * d1l - d2l) / sq_sin_a)
}

fn col(m: &Matrix, c: i32) -> occt_math::vector::Vector {
    m.col(c)
}

/// VBoundaryPrecise.
fn v_boundary_precise(matr: &Matrix, v1_after_decr: f64, v2_after_decr: f64, v1_set: &mut f64, v2_set: &mut f64) {
    let mut syst = Matrix::new(1, 3, 1, 3);
    syst.set_col(1, &col(matr, 1));
    syst.set_col(2, &col(matr, 2));
    syst.set_col(3, &col(matr, 4));

    let det = syst.determinant();

    syst.set_col(1, &col(matr, 3));
    let det1 = syst.determinant();

    syst.set_col(1, &col(matr, 1));
    syst.set_col(2, &col(matr, 3));

    let det2 = syst.determinant();

    if det * det1 > 0.0 {
        *v1_set = v1_after_decr;
    }

    if det * det2 > 0.0 {
        *v2_set = v2_after_decr;
    }
}

/// DeltaU1Computing.
#[inline]
fn delta_u1_computing(syst: &Matrix, free: &occt_math::vector::Vector, delta_u1_found: &mut f64) -> bool {
    let det = syst.determinant();

    if det.abs() > A_NUL_VALUE {
        let mut syst1 = syst.clone();
        syst1.set_col(2, free);

        *delta_u1_found = (syst1.determinant() / det).abs();
        return true;
    }

    false
}

/// StepComputing: theMatr is 3x5 (a11 a12 a13 a14 b1 / ...).
fn step_computing(
    matr: &Matrix,
    v1_cur: f64,
    v2_cur: f64,
    delta_v1: f64,
    delta_v2: f64,
    delta_u1_found: &mut f64,
) -> bool {
    let mut is_success = false;
    *delta_u1_found = REAL_LAST;
    let nb_dim = 3;

    let mut syst = Matrix::new(1, nb_dim, 1, nb_dim);
    let mut free = occt_math::vector::Vector::new(1, nb_dim);

    let mut v1_set = v1_cur + delta_v1;
    let mut v2_set = v2_cur + delta_v2;

    v_boundary_precise(matr, v1_cur - delta_v1, v2_cur - delta_v2, &mut v1_set, &mut v2_set);

    syst.set_col(2, &col(matr, 3));
    syst.set_col(3, &col(matr, 4));

    let m = |i: i32, j: i32| matr.value(i, j);

    for i in 0..2 {
        if i == 0 {
            // V1 is known
            syst.set_col(1, &col(matr, 2));
            for r in 1..=nb_dim {
                *free.value_mut(r) = m(r, 5) - v1_set * m(r, 1);
            }
        } else {
            // V2 is known
            syst.set_col(1, &col(matr, 1));
            for r in 1..=nb_dim {
                *free.value_mut(r) = m(r, 5) - v2_set * m(r, 2);
            }
        }

        let mut new_du = *delta_u1_found;
        if delta_u1_computing(&syst, &free, &mut new_du) {
            is_success = true;
            if new_du < *delta_u1_found {
                *delta_u1_found = new_du;
            }
        }
    }

    if !is_success {
        for r in 1..=nb_dim {
            *free.value_mut(r) = m(r, 5) - v1_set * m(r, 1) - v2_set * m(r, 2);
        }
        let f = |r: i32| free.value(r);

        // Now we have overdetermined system.
        let det1 = m(1, 3) * m(2, 4) - m(2, 3) * m(1, 4);
        let det2 = m(1, 3) * m(3, 4) - m(3, 3) * m(1, 4);
        let det3 = m(2, 3) * m(3, 4) - m(3, 3) * m(2, 4);
        let abs_d1 = det1.abs();
        let abs_d2 = det2.abs();
        let abs_d3 = det3.abs();

        if abs_d1 >= abs_d2 {
            if abs_d1 >= abs_d3 {
                if abs_d1 <= A_NUL_VALUE {
                    return is_success;
                }
                *delta_u1_found = (f(1) * m(2, 4) - f(2) * m(1, 4)).abs() / abs_d1;
                is_success = true;
            } else {
                if abs_d3 <= A_NUL_VALUE {
                    return is_success;
                }
                *delta_u1_found = (f(2) * m(3, 4) - f(3) * m(2, 4)).abs() / abs_d3;
                is_success = true;
            }
        } else if abs_d2 >= abs_d3 {
            if abs_d2 <= A_NUL_VALUE {
                return is_success;
            }
            *delta_u1_found = (f(1) * m(3, 4) - f(3) * m(1, 4)).abs() / abs_d2;
            is_success = true;
        } else {
            if abs_d3 <= A_NUL_VALUE {
                return is_success;
            }
            *delta_u1_found = (f(2) * m(3, 4) - f(3) * m(2, 4)).abs() / abs_d3;
            is_success = true;
        }
    }

    is_success
}

/// InscribePoint: brings theUGiven into [theUfTarget, theUlTarget] (by periods). With theFlForce, moves it by a
/// period even if it is already inside, when the moved value is inside too.
pub(super) fn inscribe_point(
    uf_target: f64,
    ul_target: f64,
    u_given: &mut f64,
    tol2d: f64,
    period: f64,
    fl_force: bool,
) -> bool {
    if precision::is_infinite(*u_given) {
        return false;
    }

    if (uf_target - *u_given <= tol2d) && (*u_given - ul_target <= tol2d) {
        // it has already inscribed
        if fl_force {
            let mut u_temp = *u_given + period;
            if (uf_target - u_temp <= tol2d) && (u_temp - ul_target <= tol2d) {
                *u_given = u_temp;
                return true;
            }

            u_temp = *u_given - period;
            if (uf_target - u_temp <= tol2d) && (u_temp - ul_target <= tol2d) {
                *u_given = u_temp;
            }
        }

        return true;
    }

    let uf = uf_target - tol2d;
    let ul = uf + period;

    *u_given = elclib::in_period(*u_given, uf, ul);

    (uf_target - *u_given <= tol2d) && (*u_given - ul_target <= tol2d)
}

/// InscribeInterval: shifts theRange so that at least one of its bounds is in [theUfTarget, theUlTarget].
fn inscribe_interval(uf_target: f64, ul_target: f64, range: &mut BndRange, tol2d: f64, period: f64) -> bool {
    let Some((mut u_par, _)) = range.get_bounds() else {
        return false;
    };

    let delta = range.delta();
    let force = (ul_target - u_par).abs() < tol2d;
    if inscribe_point(uf_target, ul_target, &mut u_par, tol2d, period, force) {
        range.set_void();
        range.add(u_par);
        range.add(u_par + delta);
    } else {
        let Some((_, mut u_par)) = range.get_bounds() else {
            return false;
        };

        let force = (uf_target - u_par).abs() < tol2d;
        if inscribe_point(uf_target, ul_target, &mut u_par, tol2d, period, force) {
            range.set_void();
            range.add(u_par);
            range.add(u_par - delta);
        } else {
            return false;
        }
    }

    true
}

/// ExcludeNearElements: makes one of two almost equal (sorted) elements infinite.
fn exclude_near_elements(arr: &mut [f64], n_of_members: usize, u_surf1f: f64, u_surf1l: f64, tol: f64) -> bool {
    let mut ret = false;
    for i in 1..n_of_members {
        let an_a = arr[i];
        let an_b = arr[i - 1];

        if precision::is_infinite(an_a) {
            break;
        }

        if (an_a - an_b) < tol {
            if (an_b != 0.0) && (an_b != u_surf1f) && (an_b != u_surf1l) {
                arr[i] = (an_a + an_b) / 2.0;
            } else {
                arr[i] = an_b;
            }

            arr[i - 1] = precision::infinite();
            ret = true;
        }
    }

    ret
}

/// The domain of both surfaces, as AddPointIntoWL takes it.
#[derive(Clone, Copy)]
struct Domain {
    uf1: f64,
    ul1: f64,
    uf2: f64,
    ul2: f64,
    vf1: f64,
    vl1: f64,
    vf2: f64,
    vl2: f64,
}

#[inline]
fn params_on(p: &PntOn2S, on_s2: bool) -> (f64, f64) {
    if on_s2 {
        p.parameters_on_s2()
    } else {
        p.parameters_on_s1()
    }
}

/// AddPointIntoWL. Surf1 is the surface whose U is the variable. theFlBefore allows a U1 below the previous
/// point's; with theOnlyCheck nothing is added.
fn add_point_into_wl(
    quad1: &Quadric,
    quad2: &Quadric,
    coeffs: &CoeffsValue,
    is_reverse: bool,
    is_precise: bool,
    pnt_on_surf1: Pnt2d,
    pnt_on_surf2: Pnt2d,
    dom: &Domain,
    period_of_surf1: f64,
    line: &mut LineOn2S,
    wl_index: usize,
    tol3d: f64,
    tol2d: f64,
    fl_before: bool,
    only_check: bool,
) -> bool {
    let pt1 = quad1.value(pnt_on_surf1.x(), pnt_on_surf1.y());
    let pt2 = quad2.value(pnt_on_surf2.x(), pnt_on_surf2.y());

    let mut u1par = pnt_on_surf1.x();

    let force = u1par > 0.5 * (dom.uf1 + dom.ul1);
    if !inscribe_point(dom.uf1, dom.ul1, &mut u1par, tol2d, period_of_surf1, force) {
        return false;
    }

    if (line.nb_points() > 0)
        && ((dom.ul1 - dom.uf1) >= (period_of_surf1 - tol2d))
        && (((u1par + period_of_surf1 - dom.ul1) <= tol2d) || ((u1par - period_of_surf1 - dom.uf1) >= tol2d))
    {
        let (u1, _) = params_on(line.value(line.nb_points()), is_reverse);
        let delta = u1 - u1par;
        if 2.0 * delta.abs() > period_of_surf1 {
            u1par += period_of_surf1.copysign(delta);
        }
    }

    let mut u2par = pnt_on_surf2.x();
    if !inscribe_point(dom.uf2, dom.ul2, &mut u2par, tol2d, period_of_surf1, false) {
        return false;
    }

    let v1par = pnt_on_surf1.y();
    if (v1par - dom.vl1 > tol2d) || (dom.vf1 - v1par > tol2d) {
        return false;
    }

    let v2par = pnt_on_surf2.y();
    if (v2par - dom.vl2 > tol2d) || (dom.vf2 - v2par > tol2d) {
        return false;
    }

    let mut pnt = PntOn2S::new();
    let mid = Pnt(pt1.0.added(pt2.0).divided(2.0));
    if is_reverse {
        pnt.set_value(&mid, u2par, v2par, u1par, v1par);
    } else {
        pnt.set_value(&mid, u1par, v1par, u2par, v2par);
    }

    let mut nb_pnts = line.nb_points();
    if nb_pnts > 0 {
        let plast = *line.value(nb_pnts);
        let (ul, _) = params_on(&plast, is_reverse);

        if !fl_before && (u1par <= ul) {
            // Parameter value must be increased if theFlBefore == FALSE.
            // (OCCT changes only the local copy here; aPnt keeps the old value.)
            u1par += period_of_surf1;

            if (dom.uf1 - u1par > tol2d) || (u1par - dom.ul1 > tol2d) {
                return false;
            }
        }

        if only_check {
            return true;
        }

        let d_tol = 1.0 - occt_math::epsilon(1.0);
        if pnt.is_same(&plast, tol3d * d_tol, tol2d * d_tol) {
            line.remove_point(nb_pnts);
        }
    }

    if only_check {
        return true;
    }

    line.add(&pnt);

    if !is_precise {
        return true;
    }

    // Try to precise existing WLine
    nb_pnts = line.nb_points();
    if nb_pnts >= 3 {
        let (u3, _) = params_on(line.value(nb_pnts), is_reverse);
        let (u2, _) = params_on(line.value(nb_pnts - 1), is_reverse);
        let (u1, _) = params_on(line.value(nb_pnts - 2), is_reverse);

        let step_prev = u2 - u1;
        let step = u3 - u2;

        let delta_step = real_to_int(step_prev / step);

        if (1 < delta_step) && (delta_step < 2000) {
            seek_additional_points(
                quad1,
                quad2,
                line,
                coeffs,
                wl_index,
                delta_step,
                nb_pnts - 2,
                nb_pnts - 1,
                tol2d,
                period_of_surf1,
                is_reverse,
            );
        }
    }

    true
}

/// SeekAdditionalPoints: inserts points in the middle of every interval until there are theMinNbPoints.
fn seek_additional_points(
    quad1: &Quadric,
    quad2: &Quadric,
    line: &mut LineOn2S,
    coeffs: &CoeffsValue,
    wl_index: usize,
    min_nb_points: i32,
    start_point_on_line: i32,
    end_point_on_line: i32,
    tol2d: f64,
    period_of_surf2: f64,
    is_reverse: bool,
) {
    let mut nb_points = end_point_on_line - start_point_on_line + 1;

    let mut min_delta_param = tol2d;

    {
        let (u1, _) = params_on(line.value(start_point_on_line), is_reverse);
        let (u2, _) = params_on(line.value(end_point_on_line), is_reverse);
        min_delta_param = std_max((u2 - u1).abs() / min_nb_points as f64, min_delta_param);
    }

    let mut last_point_index = end_point_on_line;

    loop {
        let nb_points_prev = nb_points;
        let mut fp = start_point_on_line;
        while fp < last_point_index {
            let lp = fp + 1;

            let (u1f, _) = params_on(line.value(fp), is_reverse);
            let (u1l, _) = params_on(line.value(lp), is_reverse);
            let (mut u2f, _) = params_on(line.value(fp), !is_reverse);
            let (mut u2l, _) = params_on(line.value(lp), !is_reverse);

            fp = lp + 1;

            if (u1l - u1f).abs() <= min_delta_param {
                // Step is minimal. It is not necessary to divide it.
                continue;
            }

            let u1prec = 0.5 * (u1f + u1l);
            let (mut u2prec, mut v1prec, mut v2prec) = (0.0, 0.0, 0.0);

            if !cyl_cyl_compute_all(u1prec, wl_index, coeffs, &mut u2prec, &mut v1prec, &mut v2prec) {
                continue;
            }

            min_max(&mut u2f, &mut u2l);
            if !inscribe_point(u2f, u2l, &mut u2prec, tol2d, period_of_surf2, false) {
                continue;
            }

            let p1 = quad1.value(u1prec, v1prec);
            let p2 = quad2.value(u2prec, v2prec);
            let p_int = Pnt(p1.0.added(p2.0).multiplied(0.5));

            let mut ip = PntOn2S::new();
            if is_reverse {
                ip.set_value(&p_int, u2prec, v2prec, u1prec, v1prec);
            } else {
                ip.set_value(&p_int, u1prec, v1prec, u2prec, v2prec);
            }

            line.insert_before(lp, &ip);

            nb_points += 1;
            last_point_index += 1;
        }

        if nb_points >= min_nb_points {
            return;
        }
        if !(nb_points < min_nb_points && (nb_points != nb_points_prev)) {
            break;
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// MathRoot::Brent (OCCT 8 header template), as AddBoundaryPoint uses it
// ---------------------------------------------------------------------------------------------------------------

/// MathRoot::Brent with MathUtils::Config defaults except XTolerance. Returns the root when the status is OK.
fn brent(func: impl Fn(f64) -> Option<f64>, lower: f64, upper: f64, x_tolerance: f64) -> Option<f64> {
    const MAX_ITERATIONS: i32 = 100;
    const F_TOLERANCE: f64 = 1.0e-10;
    const THE_EPSILON: f64 = f64::EPSILON;
    const THE_ZERO_TOL: f64 = 1.0e-15;

    let mut a = lower;
    let mut b = upper;
    let mut fa = func(a)?;
    let mut fb = func(b)?;

    if fa * fb > 0.0 {
        return None;
    }

    if fa.abs() < fb.abs() {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut fa, &mut fb);
    }

    let mut c = a;
    let mut fc = fa;
    let mut d = b - a;
    let mut e = d;

    for _ in 0..MAX_ITERATIONS {
        let tol = 2.0 * THE_EPSILON * b.abs() + 0.5 * x_tolerance;
        let m = 0.5 * (c - b);

        if fb.abs() < F_TOLERANCE || fb == 0.0 || m.abs() <= tol {
            return Some(b);
        }

        let mut s = if (fa - fc).abs() > THE_ZERO_TOL && (fb - fc).abs() > THE_ZERO_TOL {
            a * fb * fc / ((fa - fb) * (fa - fc))
                + b * fa * fc / ((fb - fa) * (fb - fc))
                + c * fa * fb / ((fc - fa) * (fc - fb))
        } else {
            b - fb * (b - a) / (fb - fa)
        };

        let mut use_interp = false;
        let bound1 = (3.0 * a + b) / 4.0;
        if s > std_min(bound1, b) && s < std_max(bound1, b) && (s - b).abs() < e.abs() / 2.0 {
            use_interp = true;
        }

        if !use_interp {
            s = b + m;
            e = m;
            d = m;
        } else {
            e = d;
            d = s - b;
        }

        a = b;
        fa = fb;

        if d.abs() > tol {
            b = s;
        } else {
            b += if m > 0.0 { tol } else { -tol };
        }

        fb = func(b)?;

        if fb * fc > 0.0 {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        } else if fc.abs() < fb.abs() {
            a = b;
            fa = fb;
            std::mem::swap(&mut b, &mut c);
            std::mem::swap(&mut fb, &mut fc);
        }
    }

    // Maximum iterations reached: not OK.
    None
}

// ---------------------------------------------------------------------------------------------------------------
// WorkWithBoundaries
// ---------------------------------------------------------------------------------------------------------------

/// WorkWithBoundaries::StPInfo
#[derive(Clone, Copy)]
struct StPInfo {
    surf_id: i32,
    u1: f64,
    v1: f64,
    u2: f64,
    v2: f64,
}

impl Default for StPInfo {
    fn default() -> Self {
        StPInfo { surf_id: 0, u1: REAL_LAST, v1: REAL_LAST, u2: REAL_LAST, v2: REAL_LAST }
    }
}

/// WorkWithBoundaries (cylinder/cylinder only).
struct WorkWithBoundaries<'a> {
    quad1: &'a Quadric,
    quad2: &'a Quadric,
    coeffs: &'a CoeffsValue,
    uv_surf1: &'a BndBox2d,
    uv_surf2: &'a BndBox2d,
    period: f64,
    tol3d: f64,
    tol2d: f64,
    is_reverse: bool,
}

fn box_get(b: &BndBox2d) -> Result<(f64, f64, f64, f64)> {
    b.get().map_err(|_| Error::Construction("Bnd_Box2d is void"))
}

impl WorkWithBoundaries<'_> {
    /// AddBoundaryPoint: intersection points on the V-boundaries between theU1Prev and theU1.
    fn add_boundary_point(
        &self,
        line: &mut LineOn2S,
        u1: f64,
        u1_prev: f64,
        u1_min: f64,
        u2: f64,
        v1: f64,
        v1_prev: f64,
        v2: f64,
        v2_prev: f64,
        wl_index: usize,
        fl_force: bool,
        found1: &mut bool,
        found2: &mut bool,
    ) -> Result<()> {
        let (u_s1f, v_s1f, u_s1l, v_s1l) = box_get(self.uv_surf1)?;
        let (u_s2f, v_s2f, u_s2l, v_s2l) = box_get(self.uv_surf2)?;
        let dom = Domain { uf1: u_s1f, ul1: u_s1l, uf2: u_s2f, ul2: u_s2l, vf1: v_s1f, vl1: v_s1l, vf2: v_s2f, vl2: v_s2l };

        let arr_vzad = [v_s1f, v_s1l, v_s2f, v_s2l];
        let mut uv_point = [StPInfo::default(); 4];

        let coeffs = self.coeffs;
        let find_v_bound_crossing = |is_v1: bool, v_bound: f64, u_lo: f64, u_hi: f64| -> Option<f64> {
            if !(u_lo < u_hi) {
                return None;
            }
            let func = |x: f64| -> Option<f64> {
                let (mut a_u2, mut a_v1, mut a_v2) = (0.0, 0.0, 0.0);
                if !cyl_cyl_compute_all(x, wl_index, coeffs, &mut a_u2, &mut a_v1, &mut a_v2) {
                    return None;
                }
                Some((if is_v1 { a_v1 } else { a_v2 }) - v_bound)
            };
            let flo = func(u_lo)?;
            let fhi = func(u_hi)?;
            if flo == 0.0 {
                return Some(u_lo);
            }
            if fhi == 0.0 {
                return Some(u_hi);
            }
            if flo * fhi > 0.0 {
                return None;
            }
            brent(func, u_lo, u_hi, precision::p_confusion())
        };

        let mut id_surf = 0usize;
        while id_surf < 4 {
            let vf = if id_surf == 0 { v1 } else { v2 };
            let vl = if id_surf == 0 { v1_prev } else { v2_prev };
            let search_v1 = id_surf == 0;

            for id_bound in 0..2 {
                let index = id_surf + id_bound;

                uv_point[index].surf_id = id_surf as i32;

                if ((vf - arr_vzad[index]).abs() > self.tol2d)
                    && ((vf - arr_vzad[index]) * (vl - arr_vzad[index]) > 0.0)
                {
                    continue;
                }

                let u_lo = std_min(u1_prev, u1);
                let u_hi = std_max(u1_prev, u1);
                let res = find_v_bound_crossing(search_v1, arr_vzad[index], u_lo, u_hi);
                if let Some(u) = res {
                    uv_point[index].u1 = u;
                }

                if res.is_none() || (uv_point[index].u1 >= u1) || (uv_point[index].u1 < u1_min) {
                    uv_point[index].u1 = REAL_LAST;
                    continue;
                } else {
                    let p = &mut uv_point[index];
                    p.u2 = u2;
                    p.v1 = v1;
                    p.v2 = v2;

                    if !cyl_cyl_compute_all(p.u1, wl_index, self.coeffs, &mut p.u2, &mut p.v1, &mut p.v2) {
                        p.u1 = REAL_LAST;
                        continue;
                    }

                    if search_v1 {
                        p.v1 = arr_vzad[index];
                    } else {
                        p.v2 = arr_vzad[index];
                    }
                }
            }
            id_surf += 2;
        }

        // Sort with acceding U1-parameter.
        insertion_sort(&mut uv_point, |a, b| a.u1 < b.u1);

        *found1 = false;
        *found2 = false;

        for p in uv_point.iter() {
            if p.u1 == REAL_LAST {
                break;
            }

            if !add_point_into_wl(
                self.quad1,
                self.quad2,
                self.coeffs,
                self.is_reverse,
                false,
                Pnt2d::new(p.u1, p.v1),
                Pnt2d::new(p.u2, p.v2),
                &dom,
                self.period,
                line,
                wl_index,
                self.tol3d,
                self.tol2d,
                fl_force,
                false,
            ) {
                continue;
            }

            if p.surf_id == 0 {
                *found1 = true;
            } else {
                *found2 = true;
            }
        }
        Ok(())
    }

    /// BoundariesComputing: the true domain of the future intersection curve.
    fn boundaries_computing(coeffs: &CoeffsValue, period: f64, u_range: &mut [BndRange; 2]) -> bool {
        let clamp = |mut a: f64| {
            if a > 1.0 {
                a = 1.0;
            }
            if a < -1.0 {
                a = -1.0;
            }
            a
        };
        let (b, c, fi1) = (coeffs.b, coeffs.c, coeffs.fi1);

        if b > 0.0 {
            if b + c.abs() < -1.0 {
                return false;
            } else if b + c.abs() <= 1.0 {
                u_range[0].add(fi1);
                u_range[0].add(period + fi1);
            } else if (1.0 + c <= b) && (b <= 1.0 - c) {
                let arg = clamp(-(c + 1.0) / b);
                let d_angle = arg.acos();
                u_range[0].add(fi1);
                u_range[0].add(d_angle + fi1);
                u_range[1].add(period - d_angle + fi1);
                u_range[1].add(period + fi1);
            } else if (1.0 - c <= b) && (b <= 1.0 + c) {
                let arg = clamp((1.0 - c) / b);
                let d_angle = arg.acos();
                u_range[0].add(d_angle + fi1);
                u_range[0].add(period - d_angle + fi1);
            } else if b - c.abs() >= 1.0 {
                let arg1 = clamp((1.0 - c) / b);
                let arg2 = clamp(-(c + 1.0) / b);
                let d_angle1 = arg1.acos();
                let d_angle2 = arg2.acos();
                u_range[0].add(d_angle1 + fi1);
                u_range[0].add(d_angle2 + fi1);
                u_range[1].add(period - d_angle2 + fi1);
                u_range[1].add(period - d_angle1 + fi1);
            } else {
                return false;
            }
        } else if b < 0.0 {
            if b + c.abs() > 1.0 {
                return false;
            } else if -b + c.abs() <= 1.0 {
                u_range[0].add(fi1);
                u_range[0].add(period + fi1);
            } else if (-c - 1.0 <= b) && (b <= c - 1.0) {
                let arg = clamp((1.0 - c) / b);
                let d_angle = arg.acos();
                u_range[0].add(fi1);
                u_range[0].add(d_angle + fi1);
                u_range[1].add(period - d_angle + fi1);
                u_range[1].add(period + fi1);
            } else if (c - 1.0 <= b) && (b <= -b - 1.0) {
                // Faithful: OCCT compares B with -B-1 here (probably meant -C-1).
                let arg = clamp(-(c + 1.0) / b);
                let d_angle = arg.acos();
                u_range[0].add(d_angle + fi1);
                u_range[0].add(period - d_angle + fi1);
            } else if -b - c.abs() >= 1.0 {
                let arg1 = clamp(-(c + 1.0) / b);
                let arg2 = clamp((1.0 - c) / b);
                let d_angle1 = arg1.acos();
                let d_angle2 = arg2.acos();
                u_range[0].add(d_angle1 + fi1);
                u_range[0].add(d_angle2 + fi1);
                u_range[1].add(period - d_angle2 + fi1);
                u_range[1].add(period - d_angle1 + fi1);
            } else {
                return false;
            }
        } else {
            return false;
        }

        true
    }

    /// BoundaryEstimation: rough estimation of the V-ranges.
    fn boundary_estimation(
        &self,
        cy1: &Cylinder,
        cy2: &Cylinder,
        out_s1: &mut BndRange,
        out_s2: &mut BndRange,
    ) -> Result<()> {
        let d1 = cy1.axis().direction();
        let d2 = cy2.axis().direction();
        let r1 = cy1.radius();
        let r2 = cy2.radius();

        let cos_a = d1.dot(d2);
        let sq_sin_a = d1.xyz().cross_square_magnitude(d2.xyz());

        if sq_sin_a < precision::angular() * precision::angular() {
            return Ok(());
        }

        let sin_a = sq_sin_a.sqrt();
        let abs_cos_a = cos_a.abs();
        let hdv1 = (r1 * abs_cos_a + r2) / sin_a;
        let hdv2 = (r2 * abs_cos_a + r1) / sin_a;

        let (v01, v02) = extrema_line_line(cy1.axis(), cy2.axis(), cos_a, sq_sin_a);

        out_s1.add(v01 - hdv1);
        out_s1.add(v01 + hdv1);

        out_s2.add(v02 - hdv2);
        out_s2.add(v02 + hdv2);

        out_s1.enlarge(precision::confusion());
        out_s2.enlarge(precision::confusion());

        let (_, bv1, _, bv2) = box_get(self.uv_surf1)?;
        out_s1.common(&BndRange::new(bv1, bv2).map_err(|_| Error::Construction("Bnd_Range: Last < First"))?);

        let (_, bv1, _, bv2) = box_get(self.uv_surf2)?;
        out_s2.common(&BndRange::new(bv1, bv2).map_err(|_| Error::Construction("Bnd_Range: Last < First"))?);
        Ok(())
    }
}

/// CriticalPointsComputing: values of U1 where the WLine must be broken. theNbCritPointsMax is updated.
fn critical_points_computing(
    coeffs: &CoeffsValue,
    u_surf1f: f64,
    u_surf1l: f64,
    u_surf2f: f64,
    u_surf2l: f64,
    period: f64,
    tol2d: f64,
    nb_crit_points_max: &mut usize,
    u1crit: &mut [f64; 12],
) {
    u1crit[0] = 0.0;
    u1crit[1] = period;
    u1crit[2] = u_surf1f;
    u1crit[3] = u_surf1l;

    let a_cos = occt_libm::cos(coeffs.fi2);
    let bsb = coeffs.b.abs();
    if (coeffs.c - bsb <= a_cos) && (a_cos <= coeffs.c + bsb) {
        let mut arg = (a_cos - coeffs.c) / coeffs.b;
        if arg > 1.0 {
            arg = 1.0;
        }
        if arg < -1.0 {
            arg = -1.0;
        }

        u1crit[4] = -arg.acos() + coeffs.fi1;
        u1crit[5] = arg.acos() + coeffs.fi1;
    }

    let mut sf = occt_libm::cos(u_surf2f - coeffs.fi2);
    let mut sl = occt_libm::cos(u_surf2l - coeffs.fi2);
    min_max(&mut sf, &mut sl);

    let inf = precision::infinite();
    let ql = (sl - coeffs.c) / coeffs.b;
    let qf = (sf - coeffs.c) / coeffs.b;
    u1crit[6] = if ql.abs() < 1.0 { -ql.acos() + coeffs.fi1 } else { inf };
    u1crit[7] = if qf.abs() < 1.0 { -qf.acos() + coeffs.fi1 } else { inf };
    u1crit[8] = if qf.abs() < 1.0 { qf.acos() + coeffs.fi1 } else { inf };
    u1crit[9] = if ql.abs() < 1.0 { ql.acos() + coeffs.fi1 } else { inf };

    u1crit[10] = coeffs.fi1;
    u1crit[11] = PI + coeffs.fi1;

    for i in 0..*nb_crit_points_max {
        if precision::is_infinite(u1crit[i]) {
            continue;
        }

        u1crit[i] %= period;
        if u1crit[i] < 0.0 {
            u1crit[i] += period;
        }
    }

    loop {
        insertion_sort(&mut u1crit[..*nb_crit_points_max], |a, b| a < b);
        if !exclude_near_elements(u1crit, *nb_crit_points_max, u_surf1f, u_surf1l, tol2d) {
            break;
        }
    }

    while *nb_crit_points_max > 0 {
        let ib = *nb_crit_points_max - 1;
        if precision::is_infinite(u1crit[ib]) {
            *nb_crit_points_max -= 1;
            continue;
        }

        if *nb_crit_points_max == 1 {
            break;
        }

        if (u1crit[ib] - u1crit[0] - period).abs() < tol2d {
            u1crit[0] = (u1crit[0] + u1crit[ib] - period) / 2.0;
            u1crit[ib] = inf;
            *nb_crit_points_max -= 1;
        }

        break;
    }
}

// ---------------------------------------------------------------------------------------------------------------
// CyCyAnalyticalIntersect
// ---------------------------------------------------------------------------------------------------------------

fn trans_from(qwe: f64) -> (TypeTrans, TypeTrans) {
    if qwe > 0.00000001 {
        (TypeTrans::Out, TypeTrans::In)
    } else if qwe < -0.00000001 {
        (TypeTrans::In, TypeTrans::Out)
    } else {
        (TypeTrans::Undecided, TypeTrans::Undecided)
    }
}

/// CyCyAnalyticalIntersect. Ok(false) where OCCT returns false (circle or no geometric solution), Err for the
/// parabola/hyperbola throw.
pub(super) fn cy_cy_analytical_intersect(
    quad1: &Quadric,
    quad2: &Quadric,
    inter: &QuadQuadGeo,
    tol: f64,
    empty: &mut bool,
    same: &mut bool,
    multpoint: &mut bool,
    slin: &mut Vec<Line>,
    spnt: &mut Vec<Point>,
) -> Result<bool> {
    let mut ptsol = Point::new();

    let cy1 = quad1.cylinder()?;
    let cy2 = quad2.cylinder()?;

    let typint = inter.type_inter()?;
    let nb_sol = inter.nb_solutions()?;
    *empty = false;
    *same = false;

    match typint {
        ResultType::Empty => {
            *empty = true;
        }

        ResultType::Same => {
            *same = true;
        }

        ResultType::Point => {
            let psol = inter.point(1)?;
            ptsol.set_value_tol(&psol, tol, true);

            let (u1, v1) = quad1.parameters(&psol);
            let (u2, v2) = quad2.parameters(&psol);

            ptsol.set_parameters(u1, v1, u2, v2);
            spnt.push(ptsol);
        }

        ResultType::Line => {
            if nb_sol == 1 {
                // Cylinders are tangent to each other by line
                let linsol = inter.line(1)?;
                let ptref = *linsol.location();

                // Radius-vectors
                let crb1 = dir_unchecked(Vec3::from_points(&ptref, cy1.location()).0);
                let crb2 = dir_unchecked(Vec3::from_points(&ptref, cy2.location()).0);

                // outer normal lines
                let norm1 = quad1.normale(&ptref)?;
                let norm2 = quad2.normale(&ptref)?;
                let situcyl1;
                let situcyl2;

                let n1c1 = norm1.dot(&Vec3::from_dir(&crb1));
                let n2c2 = norm2.dot(&Vec3::from_dir(&crb2));

                if crb1.dot(&crb2) < 0.0 {
                    situcyl2 = if n1c1 > 0.0 { Situation::Inside } else { Situation::Outside };
                    situcyl1 = if n2c2 > 0.0 { Situation::Inside } else { Situation::Outside };
                } else if cy1.radius() < cy2.radius() {
                    situcyl2 = if n1c1 > 0.0 { Situation::Inside } else { Situation::Outside };
                    situcyl1 = if n2c2 > 0.0 { Situation::Outside } else { Situation::Inside };
                } else {
                    situcyl2 = if n1c1 > 0.0 { Situation::Outside } else { Situation::Inside };
                    situcyl1 = if n2c2 > 0.0 { Situation::Inside } else { Situation::Outside };
                }

                let glig = GLine::from_lin(&linsol, true, LineTrans::Situ(situcyl1, situcyl2))?;
                slin.push(Line::G(glig));
            } else {
                for i in 1..=nb_sol {
                    let linsol = inter.line(i)?;
                    let ptref = *linsol.location();
                    let lsd = Vec3::from_dir(linsol.direction());

                    // Theoretically, qwe = +/- 1.0.
                    let qwe = lsd.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
                    let (trans1, trans2) = trans_from(qwe);

                    let glig = GLine::from_lin(&linsol, false, LineTrans::Trans(trans1, trans2))?;
                    slin.push(Line::G(glig));
                }
            }
        }

        ResultType::Ellipse => {
            let mut pmult1 = Point::new();
            let mut pmult2 = Point::new();

            let elipsol = inter.ellipse(1)?;

            let pttang1 = elclib::value_elips(0.5 * PI, &elipsol);
            let pttang2 = elclib::value_elips(1.5 * PI, &elipsol);

            *multpoint = true;
            pmult1.set_value_tol(&pttang1, tol, true);
            pmult2.set_value_tol(&pttang2, tol, true);
            pmult1.set_multiple(true);
            pmult2.set_multiple(true);

            let (ou1, ov1) = quad1.parameters(&pttang1);
            let (ou2, ov2) = quad2.parameters(&pttang1);
            pmult1.set_parameters(ou1, ov1, ou2, ov2);

            let (ou1, ov1) = quad1.parameters(&pttang2);
            let (ou2, ov2) = quad2.parameters(&pttang2);
            pmult2.set_parameters(ou1, ov1, ou2, ov2);

            // on traite la premiere ellipse
            let (ptref, tgt) = elclib::d1_elips(0.0, &elipsol);

            // Theoretically, qwe = +/- |Tgt|.
            let qwe = tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
            let (trans1, trans2) = trans_from(qwe);

            //-- Transition calculee au point 0 -> Trans2 , Trans1
            let mut glig = GLine::from_elips(&elipsol, false, LineTrans::Trans(trans2, trans1));
            add_end_vertices(&mut glig, &elipsol, quad1, quad2, tol);

            pmult1.set_parameter(0.5 * PI);
            glig.add_vertex(&pmult1);

            pmult2.set_parameter(1.5 * PI);
            glig.add_vertex(&pmult2);

            slin.push(Line::G(glig));

            // on traite la deuxieme ellipse
            let elipsol = inter.ellipse(2)?;

            let param1 = elclib::parameter_elips(&elipsol, &pttang1);
            let param2 = elclib::parameter_elips(&elipsol, &pttang2);
            let parampourtransition;
            if param1 < param2 {
                pmult1.set_parameter(0.5 * PI);
                pmult2.set_parameter(1.5 * PI);
                parampourtransition = PI;
            } else {
                pmult1.set_parameter(1.5 * PI);
                pmult2.set_parameter(0.5 * PI);
                parampourtransition = 0.0;
            }

            let (ptref, tgt) = elclib::d1_elips(parampourtransition, &elipsol);

            let qwe = tgt.dot_cross(&quad2.normale(&ptref)?, &quad1.normale(&ptref)?);
            let (trans1, trans2) = trans_from(qwe);

            let mut glig = GLine::from_elips(&elipsol, false, LineTrans::Trans(trans1, trans2));
            add_end_vertices(&mut glig, &elipsol, quad1, quad2, tol);

            glig.add_vertex(&pmult1);
            glig.add_vertex(&pmult2);

            slin.push(Line::G(glig));
        }

        ResultType::Parabola | ResultType::Hyperbola => {
            return Err(Error::Failure("IntCyCy(): Wrong intersection type!"));
        }

        _ => {
            // Circle (tangent by their bases), NoGeometricSolution, ...
            return Ok(false);
        }
    }

    Ok(true)
}

/// The two vertices at parameters 0 and 2*PI that CyCyAnalyticalIntersect puts on each ellipse.
fn add_end_vertices(glig: &mut GLine, elipsol: &occt_gp::Elips, quad1: &Quadric, quad2: &Quadric, tol: f64) {
    let mut ip = Point::new();
    let p = elclib::value_elips(0.0, elipsol);

    ip.set_value_tol(&p, tol, false);
    ip.set_multiple(false);

    let (u1, v1) = quad1.parameters(&p);
    let (u2, v2) = quad2.parameters(&p);

    ip.set_parameters(u1, v1, u2, v2);

    ip.set_parameter(0.0);
    glig.add_vertex(&ip);
    glig.set_first_point(1);

    ip.set_parameter(2.0 * PI);
    glig.add_vertex(&ip);
    glig.set_last_point(2);
}

// ---------------------------------------------------------------------------------------------------------------
// CyCyNoGeometric
// ---------------------------------------------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum WLFStatus {
    /// No points have been added in WL
    Absent,
    /// WL contains at least one point
    Exist,
    /// WL has been finished in some critical point
    Broken,
}

fn new_wline() -> WLine {
    let mut wl = WLine::new(LineOn2S::new(), false, LineTrans::Undecided);
    wl.set_creating_way_info(WLType::ImpImp);
    wl
}

/// CyCyNoGeometric: the intersection as walking lines.
fn cy_cy_no_geometric(
    cyl1: &Cylinder,
    cyl2: &Cylinder,
    bw: &WorkWithBoundaries,
    range: &mut [BndRange; 2],
    nb_of_ranges: usize,
    is_empty: &mut bool,
    slin: &mut Vec<Line>,
    spnt: &mut Vec<Point>,
) -> Result<IntStatus> {
    let (u_s1f, v_s1f, u_s1l, v_s1l) = box_get(bw.uv_surf1)?;
    let (u_s2f, v_s2f, u_s2l, v_s2l) = box_get(bw.uv_surf2)?;
    let dom = Domain { uf1: u_s1f, ul1: u_s1l, uf2: u_s2f, ul2: u_s2l, vf1: v_s1f, vl1: v_s1l, vf2: v_s2f, vl2: v_s2l };

    let mut range_s1 = BndRange::default();
    let mut range_s2 = BndRange::default();
    bw.boundary_estimation(cyl1, cyl2, &mut range_s1, &mut range_s2)?;
    if range_s1.is_void() || range_s2.is_void() {
        return Ok(IntStatus::Ok);
    }

    {
        // Issue #26894: an infinite curve of non-analytical type is a failure.
        let f = 1.0e+5;
        let max_v1_range = f * cyl1.radius();
        let max_v2_range = f * cyl2.radius();
        if (range_s1.delta() > max_v1_range) || (range_s2.delta() > max_v2_range) {
            return Ok(IntStatus::InfiniteSectionCurve);
        }
    }

    let mut is_good_intersection = false;
    let mut opt_du = 0.0;
    #[allow(clippy::never_loop)]
    loop {
        let to_much_coeff = 3.0;
        let crit_angle = PI / 18.0; // 10 degree
        let r1 = cyl1.radius();
        let r2 = cyl2.radius();
        let (r_min, r_max);
        if r1 > to_much_coeff * r2 {
            r_max = r1;
            r_min = r2;
        } else if r2 > to_much_coeff * r1 {
            r_max = r2;
            r_min = r1;
        } else {
            break;
        }
        let ax1 = cyl1.axis();
        let ax2 = cyl2.axis();
        if !ax1.is_normal(ax2, crit_angle) {
            break;
        }
        let l1 = Lin::new(*ax1);
        let l2 = Lin::new(*ax2);
        let dist = l1.distance_lin(&l2);
        if dist > r_max / 2.0 {
            break;
        }

        is_good_intersection = true;
        let deflection = 0.001;
        let mut nb_p = 3;
        if r_min * deflection > 1.0e-3 {
            let mut angle = 1.0e0 - deflection;
            angle = 2.0e0 * angle.acos();
            nb_p = (2.0 * PI / angle) as i32 + 1;
        }
        opt_du = 2.0 * FRAC_PI_2 / (nb_p - 1) as f64;
        break;
    }

    let coeffs = bw.coeffs;
    let quad1 = bw.quad1;
    let quad2 = bw.quad2;
    let is_reversed = bw.is_reverse;
    let tol2d = bw.tol2d;
    let tol3d = bw.tol3d;
    let period = 2.0 * PI;
    let mut nb_max_points = 1000;
    let mut nb_min_points = 200;
    let du;
    if is_good_intersection {
        du = opt_du;
        nb_max_points = 200;
        nb_min_points = 50;
    } else {
        du = 2.0 * PI / nb_max_points as f64;
    }
    let nb_pts = std::cmp::min(real_to_int((u_s1l - u_s1f) / du).wrapping_add(1), real_to_int(20.0 * cyl1.radius()));
    let nb_points = std::cmp::min(std::cmp::max(nb_min_points, nb_pts), nb_max_points);
    let step_min = std_max(tol2d, precision::p_confusion());
    let step_max = if u_s1l - u_s1f > PI / 100.0 { (u_s1l - u_s1f) / nb_points as f64 } else { u_s1l - u_s1f };

    for r in range.iter_mut().take(nb_of_ranges) {
        if r.is_void() {
            continue;
        }
        inscribe_interval(u_s1f, u_s1l, r, tol2d, period);
    }

    let r1 = range[1];
    if range[0].union(&r1) {
        // Works only if (theNbOfRanges == 2).
        range[1].set_void();
    }

    const NB_CRIT_POINTS_MAX: usize = 12;
    let mut u1crit = [precision::infinite(); NB_CRIT_POINTS_MAX];

    let mut nb_crit_points = NB_CRIT_POINTS_MAX;
    critical_points_computing(coeffs, u_s1f, u_s1l, u_s2f, u_s2l, period, tol2d, &mut nb_crit_points, &mut u1crit);

    const NB_WLINES: usize = 2;
    for cur_interval in 0..nb_of_ranges {
        let mut is_added_into_wl = [false; NB_WLINES];

        let Some((mut uf, ul)) = range[cur_interval].get_bounds() else {
            continue;
        };

        let is_delta_period = is_equal(ul - uf, period);

        for c in u1crit.iter_mut().take(nb_crit_points) {
            inscribe_point(uf, ul, c, 0.0, period, false);
        }

        insertion_sort(&mut u1crit[..nb_crit_points], |a, b| a < b);

        while uf < ul {
            let mut a_u2 = [0.0f64; NB_WLINES];
            let mut a_v1 = [0.0f64; NB_WLINES];
            let mut a_v2 = [0.0f64; NB_WLINES];
            let mut wl_find_status = [WLFStatus::Absent; NB_WLINES];
            let mut v1_prev = [0.0f64; NB_WLINES];
            let mut v2_prev = [0.0f64; NB_WLINES];
            let mut u_expect = [uf; NB_WLINES];
            let mut is_adding_wl_enabled = [true; NB_WLINES];

            let mut wline: [Option<WLine>; NB_WLINES] = [Some(new_wline()), Some(new_wline())];

            let mut critical_delta = [0.0f64; NB_CRIT_POINTS_MAX];
            for crit_pid in 0..nb_crit_points {
                critical_delta[crit_pid] = uf - u1crit[crit_pid];
            }

            let mut u1 = uf;
            let min_critical_param = uf;
            let mut u1_prev = uf;
            let mut is_first = true;

            while u1 <= ul {
                for i in 0..nb_crit_points {
                    if (u1 - u1crit[i]) * critical_delta[i] < 0.0 {
                        // WL has gone through i-th critical point
                        u1 = u1crit[i];

                        for j in 0..NB_WLINES {
                            wl_find_status[j] = WLFStatus::Broken;
                            u_expect[j] = u1;
                        }

                        break;
                    }
                }

                if is_equal(u1, ul) {
                    for i in 0..NB_WLINES {
                        wl_find_status[i] = WLFStatus::Broken;
                        u_expect[i] = u1;

                        if is_delta_period {
                            is_adding_wl_enabled[i] = !is_added_into_wl[i];
                        } else {
                            is_adding_wl_enabled[i] =
                                (tol2d >= (u_expect[i] - u1)) || (wl_find_status[i] == WLFStatus::Absent);
                        }
                    }
                } else {
                    for i in 0..NB_WLINES {
                        is_adding_wl_enabled[i] =
                            (tol2d >= (u_expect[i] - u1)) || (wl_find_status[i] == WLFStatus::Absent);
                    }
                }

                for i in 0..NB_WLINES {
                    let nb_pnts_wl = wline[i].as_ref().map_or(0, |w| w.curve().nb_points());

                    if (wl_find_status[i] == WLFStatus::Broken) || (wl_find_status[i] == WLFStatus::Absent) {
                        // Begin and end of WLine must be on boundary point
                        // or on seam-edge strictly (if it is possible).
                        let mut tol = tol2d;
                        cyl_cyl_compute_u2(u1, i, coeffs, &mut a_u2[i], Some(&mut tol));
                        inscribe_point(u_s2f, u_s2l, &mut a_u2[i], tol2d, period, false);

                        tol = std_max(tol, tol2d);

                        if a_u2[i].abs() <= tol {
                            a_u2[i] = 0.0;
                        } else if (a_u2[i] - period).abs() <= tol {
                            a_u2[i] = period;
                        } else if (a_u2[i] - u_s2f).abs() <= tol {
                            a_u2[i] = u_s2f;
                        } else if (a_u2[i] - u_s2l).abs() <= tol {
                            a_u2[i] = u_s2l;
                        }
                    } else {
                        cyl_cyl_compute_u2(u1, i, coeffs, &mut a_u2[i], None);
                        inscribe_point(u_s2f, u_s2l, &mut a_u2[i], tol2d, period, false);
                    }

                    if nb_pnts_wl == 0 {
                        // the line has not contained any points yet
                        if ((u_s2f + period - u_s2l) <= 2.0 * tol2d)
                            && (((a_u2[i] - u_s2f).abs() < tol2d) || ((a_u2[i] - u_s2l).abs() < tol2d))
                        {
                            let mut is_increasing = true;
                            if let Some(inc) = cyl_cyl_monotonicity(u1 + step_min, i, coeffs, period) {
                                is_increasing = inc;
                            }

                            if is_increasing {
                                a_u2[i] = u_s2f;
                            } else {
                                a_u2[i] = u_s2l;
                            }
                        }
                    } else {
                        // aNbPntsWL > 0
                        if ((u_s2l - u_s2f) >= period)
                            && (((a_u2[i] - u_s2f).abs() < tol2d) || ((a_u2[i] - u_s2l).abs() < tol2d))
                        {
                            // end of the line
                            let wl = wline[i].as_ref().unwrap();
                            let (u2prev, _) = params_on(wl.curve().value(nb_pnts_wl), !is_reversed);

                            if 2.0 * (u2prev - a_u2[i]).abs() > period {
                                if u2prev > a_u2[i] {
                                    a_u2[i] += period;
                                } else {
                                    a_u2[i] -= period;
                                }
                            }
                        }
                    }

                    cyl_cyl_compute_v(u1, a_u2[i], coeffs, &mut a_v1[i], &mut a_v2[i]);

                    if is_first {
                        v1_prev[i] = a_v1[i];
                        v2_prev[i] = a_v2[i];
                    }
                }

                is_first = false;

                // Looking for points into WLine
                let mut is_broken = false;
                for i in 0..NB_WLINES {
                    if !is_adding_wl_enabled[i] {
                        let is_bound_intersect = ((a_v1[i] - v_s1f).abs() <= tol2d)
                            || ((a_v1[i] - v_s1f) * (v1_prev[i] - v_s1f) < 0.0)
                            || ((a_v1[i] - v_s1l).abs() <= tol2d)
                            || ((a_v1[i] - v_s1l) * (v1_prev[i] - v_s1l) < 0.0)
                            || ((a_v2[i] - v_s2f).abs() <= tol2d)
                            || ((a_v2[i] - v_s2f) * (v2_prev[i] - v_s2f) < 0.0)
                            || ((a_v2[i] - v_s2l).abs() <= tol2d)
                            || ((a_v2[i] - v_s2l) * (v2_prev[i] - v_s2l) < 0.0);

                        if wl_find_status[i] == WLFStatus::Broken {
                            is_broken = true;
                        }

                        if !is_bound_intersect {
                            continue;
                        } else {
                            u_expect[i] = u1;
                        }
                    }

                    // True if the current point already in the domain
                    let is_inscribe = ((u_s2f - a_u2[i]) <= tol2d)
                        && ((a_u2[i] - u_s2l) <= tol2d)
                        && ((v_s1f - a_v1[i]) <= tol2d)
                        && ((a_v1[i] - v_s1l) <= tol2d)
                        && ((v_s2f - a_v2[i]) <= tol2d)
                        && ((a_v2[i] - v_s2l) <= tol2d);

                    // isVIntersect == TRUE if intersection line intersects two (!)
                    // V-bounds of cylinder (1st or 2nd - no matter)
                    let is_v_intersect = (((v_s1f - a_v1[i]) * (v_s1f - v1_prev[i]) < REAL_SMALL)
                        && ((v_s1l - a_v1[i]) * (v_s1l - v1_prev[i]) < REAL_SMALL))
                        || (((v_s2f - a_v2[i]) * (v_s2f - v2_prev[i]) < REAL_SMALL)
                            && ((v_s2l - a_v2[i]) * (v_s2l - v2_prev[i]) < REAL_SMALL));

                    let mut is_found1 = false;
                    let mut is_found2 = false;
                    let mut is_force = false;

                    if wl_find_status[i] == WLFStatus::Absent
                        && ((u_s2l - u_s2f) >= period)
                        && ((u1 - u_s1l).abs() < tol2d)
                    {
                        is_force = true;
                    }

                    bw.add_boundary_point(
                        wline[i].as_mut().unwrap().curve_mut(),
                        u1,
                        u1_prev,
                        min_critical_param,
                        a_u2[i],
                        a_v1[i],
                        v1_prev[i],
                        a_v2[i],
                        v2_prev[i],
                        i,
                        is_force,
                        &mut is_found1,
                        &mut is_found2,
                    )?;

                    let is_prev_v_bound = !is_v_intersect
                        && (((v1_prev[i] - v_s1f).abs() <= tol2d)
                            || ((v1_prev[i] - v_s1l).abs() <= tol2d)
                            || ((v2_prev[i] - v_s2f).abs() <= tol2d)
                            || ((v2_prev[i] - v_s2l).abs() <= tol2d));

                    v1_prev[i] = a_v1[i];
                    v2_prev[i] = a_v2[i];

                    if (wl_find_status[i] == WLFStatus::Exist) && (is_found1 || is_found2) && !is_prev_v_bound {
                        wl_find_status[i] = WLFStatus::Broken; // start a new line
                    } else if is_inscribe {
                        if (wl_find_status[i] == WLFStatus::Absent) && (is_found1 || is_found2) {
                            wl_find_status[i] = WLFStatus::Exist;
                        }

                        let wl = wline[i].as_mut().unwrap();
                        if (wl_find_status[i] != WLFStatus::Broken) || (wl.curve().nb_points() >= 1) || is_equal(u1, ul)
                        {
                            let n = wl.curve().nb_points();
                            if n > 0 {
                                let (u2p, _) = params_on(wl.curve().value(n), !is_reversed);

                                let delta = a_u2[i] - u2p;

                                if 2.0 * delta.abs() > period {
                                    if delta > 0.0 {
                                        a_u2[i] -= period;
                                    } else {
                                        a_u2[i] += period;
                                    }
                                }
                            }

                            if add_point_into_wl(
                                quad1,
                                quad2,
                                coeffs,
                                is_reversed,
                                true,
                                Pnt2d::new(u1, a_v1[i]),
                                Pnt2d::new(a_u2[i], a_v2[i]),
                                &dom,
                                period,
                                wl.curve_mut(),
                                i,
                                tol3d,
                                tol2d,
                                is_force,
                                false,
                            ) {
                                if wl_find_status[i] == WLFStatus::Absent {
                                    wl_find_status[i] = WLFStatus::Exist;
                                }
                            } else if !is_found1 && !is_found2 {
                                // We do not add any point while doing this iteration
                                if wl_find_status[i] == WLFStatus::Exist {
                                    wl_find_status[i] = WLFStatus::Broken;
                                }
                            }
                        }
                    } else {
                        // We do not add any point while doing this iteration
                        if wl_find_status[i] == WLFStatus::Exist {
                            wl_find_status[i] = WLFStatus::Broken;
                        }
                    }

                    if wl_find_status[i] == WLFStatus::Broken {
                        is_broken = true;
                    }
                }

                if is_broken {
                    // current lines are filled. Go to the next lines
                    uf = u1;

                    let mut is_added = true;

                    for i in 0..NB_WLINES {
                        if is_adding_wl_enabled[i] {
                            continue;
                        }

                        is_added = false;

                        let mut is_found1 = false;
                        let mut is_found2 = false;

                        let wl = wline[i].as_mut().unwrap();
                        bw.add_boundary_point(
                            wl.curve_mut(),
                            u1,
                            u1_prev,
                            min_critical_param,
                            a_u2[i],
                            a_v1[i],
                            v1_prev[i],
                            a_v2[i],
                            v2_prev[i],
                            i,
                            false,
                            &mut is_found1,
                            &mut is_found2,
                        )?;

                        if is_found1 || is_found2 {
                            is_added = true;
                        }

                        let n = wl.curve().nb_points();
                        if n > 0 {
                            let (u2p, _) = params_on(wl.curve().value(n), !is_reversed);

                            let delta = a_u2[i] - u2p;

                            if 2.0 * delta.abs() > period {
                                if delta > 0.0 {
                                    a_u2[i] -= period;
                                } else {
                                    a_u2[i] += period;
                                }
                            }
                        }

                        if add_point_into_wl(
                            quad1,
                            quad2,
                            coeffs,
                            is_reversed,
                            true,
                            Pnt2d::new(u1, a_v1[i]),
                            Pnt2d::new(a_u2[i], a_v2[i]),
                            &dom,
                            period,
                            wl.curve_mut(),
                            i,
                            tol3d,
                            tol2d,
                            false,
                            false,
                        ) {
                            is_added = true;
                        }
                    }

                    if !is_added {
                        // Before breaking WL, we must complete it correctly
                        //(e.g. to prolong to the surface boundary).
                        let mut u_max_added = REAL_FIRST;

                        {
                            let mut is_changed = false;
                            for i in 0..NB_WLINES {
                                let wl = wline[i].as_ref().unwrap();
                                if (wl_find_status[i] == WLFStatus::Absent) || (wl.curve().nb_points() == 0) {
                                    continue;
                                }

                                let (u1c, _) = params_on(wl.curve().value(wl.curve().nb_points()), is_reversed);

                                u_max_added = std_max(u_max_added, u1c);
                                is_changed = true;
                            }

                            if !is_changed {
                                // If anUmaxAdded were not changed in previous cycle then
                                // we would break existing WLines.
                                break;
                            }
                        }

                        for i in 0..NB_WLINES {
                            if is_adding_wl_enabled[i] {
                                continue;
                            }

                            let (mut u2i, mut v1i, mut v2i) = (a_u2[i], a_v1[i], a_v2[i]);
                            cyl_cyl_compute_all(u_max_added, i, coeffs, &mut u2i, &mut v1i, &mut v2i);
                            a_u2[i] = u2i;
                            a_v1[i] = v1i;
                            a_v2[i] = v2i;

                            add_point_into_wl(
                                quad1,
                                quad2,
                                coeffs,
                                is_reversed,
                                true,
                                Pnt2d::new(u_max_added, a_v1[i]),
                                Pnt2d::new(a_u2[i], a_v2[i]),
                                &dom,
                                period,
                                wline[i].as_mut().unwrap().curve_mut(),
                                i,
                                tol3d,
                                tol2d,
                                false,
                                false,
                            );
                        }
                    }

                    break;
                }

                // Step computing
                {
                    let delta_v1 = range_s1.delta() / nb_points as f64;
                    let delta_v2 = range_s2.delta() / nb_points as f64;

                    let mut matr = Matrix::new(1, 3, 1, 5);

                    let mut min_uexp = REAL_LAST;

                    for i in 0..NB_WLINES {
                        if tol2d < (u_expect[i] - u1) {
                            continue;
                        }

                        if wl_find_status[i] == WLFStatus::Absent {
                            u_expect[i] += step_max;
                            min_uexp = std_min(min_uexp, u_expect[i]);
                            continue;
                        }

                        if is_good_intersection {
                            // Use constant step
                            u_expect[i] += step_max;
                            min_uexp = std_min(min_uexp, u_expect[i]);
                            continue;
                        }

                        let mut step_tmp = step_max;

                        // OCCT's binary calls sincos for U1 and for U2.
                        let (sin_u1, cos_u1) = occt_gp::sin_cos(u1);
                        let (sin_u2, cos_u2) = occt_gp::sin_cos(a_u2[i]);

                        for r in 0..3 {
                            let ri = r as i32 + 1;
                            *matr.value_mut(ri, 1) = coeffs.vec_c1[r];
                            *matr.value_mut(ri, 2) = coeffs.vec_c2[r];
                            *matr.value_mut(ri, 3) = coeffs.vec_a1[r] * sin_u1 - coeffs.vec_b1[r] * cos_u1;
                            *matr.value_mut(ri, 4) = coeffs.vec_a2[r] * sin_u2 - coeffs.vec_b2[r] * cos_u2;
                            *matr.value_mut(ri, 5) = coeffs.vec_a1[r] * cos_u1
                                + coeffs.vec_b1[r] * sin_u1
                                + coeffs.vec_a2[r] * cos_u2
                                + coeffs.vec_b2[r] * sin_u2
                                + coeffs.vec_d[r];
                        }

                        if !step_computing(&matr, a_v1[i], a_v2[i], delta_v1, delta_v2, &mut step_tmp) {
                            // To avoid cycling-up
                            u_expect[i] += step_max;
                            min_uexp = std_min(min_uexp, u_expect[i]);
                            continue;
                        }

                        if step_tmp < step_min {
                            step_tmp = step_min;
                        }

                        if step_tmp > step_max {
                            step_tmp = step_max;
                        }

                        u_expect[i] = u1 + step_tmp;
                        min_uexp = std_min(min_uexp, u_expect[i]);
                    }

                    u1_prev = u1;
                    u1 = min_uexp;
                }

                if precision::p_confusion() >= (ul - u1) {
                    u1 = ul;
                }

                uf = u1;

                for i in 0..NB_WLINES {
                    if wline[i].as_ref().unwrap().curve().nb_points() != 1 {
                        is_added_into_wl[i] = false;
                    }

                    if u1 == ul {
                        // strictly equal. Tolerance is considered above.
                        u_expect[i] = ul;
                    }
                }
            }

            for i in 0..NB_WLINES {
                let nb = wline[i].as_ref().unwrap().curve().nb_points();
                if (nb == 1) && !is_added_into_wl[i] {
                    *is_empty = false;
                    let wl = wline[i].as_ref().unwrap();
                    let p1 = *wl.curve().value(1);
                    let (pu1, pv1, pu2, pv2) = p1.parameters();
                    let mut ap = Point::new();
                    ap.set_parameter(pu1);
                    ap.set_parameters(pu1, pv1, pu2, pv2);
                    ap.set_tolerance(tol3d);
                    ap.set_value(p1.value());

                    // Check whether the added point exists.
                    // It is enough to check the last point.
                    if spnt.is_empty()
                        || !spnt.last().unwrap().pnt_on_2s().is_same(ap.pnt_on_2s(), precision::confusion(), -1.0)
                    {
                        spnt.push(ap);
                    }
                } else if nb > 1 {
                    let mut is_good = true;
                    let wl = wline[i].as_mut().unwrap();

                    if nb == 2 {
                        let pf = wl.curve().value(1);
                        let pl = wl.curve().value(2);

                        if pf.is_same(pl, precision::confusion(), -1.0) {
                            is_good = false;
                        }
                    } else if nb > 2 {
                        // Sometimes points of the WLine are distributed linearly and uniformly while the real
                        // tangents at the ends deviate (issue #30082): insert points at the ends.
                        let sq_tol3d = tol3d * tol3d;
                        for j in 0..2 {
                            loop {
                                let np = wl.curve().nb_points();
                                if np >= nb_max_points {
                                    break;
                                }

                                let idx1 = if j != 0 { np - 1 } else { 2 };
                                let idx2 = if j != 0 { np } else { 1 };

                                let p1 = *wl.curve().value(idx1).value();
                                let p2 = *wl.curve().value(idx2).value();

                                let dir = Vec3::from_points(&p1, &p2);

                                if dir.square_magnitude() < sq_tol3d {
                                    break;
                                }

                                let n1 = quad1.normale(&p2)?;
                                let n2 = quad2.normale(&p2)?;
                                let tg = n1.crossed(&n2);

                                if tg.square_magnitude() < precision::square_confusion() {
                                    // Tangent zone
                                    break;
                                }

                                // Check of the bending
                                let mut angle = vec_angle(&dir, &tg);

                                if angle > FRAC_PI_2 {
                                    angle -= PI;
                                }

                                if angle.abs() > 0.25 {
                                    // ~ 14deg.
                                    let nb_pnts_prev = wl.curve().nb_points();
                                    seek_additional_points(
                                        quad1,
                                        quad2,
                                        wl.curve_mut(),
                                        coeffs,
                                        i,
                                        3,
                                        idx1,
                                        idx2,
                                        tol2d,
                                        period,
                                        is_reversed,
                                    );

                                    if wl.curve().nb_points() == nb_pnts_prev {
                                        // No points have been added. ==> Exit from a loop.
                                        break;
                                    }
                                } else {
                                    // Good result has been achieved. ==> Exit from a loop.
                                    break;
                                }
                            }
                        }
                    }

                    if is_good {
                        *is_empty = false;
                        is_added_into_wl[i] = true;
                        let np = wl.curve().nb_points();
                        seek_additional_points(
                            quad1,
                            quad2,
                            wl.curve_mut(),
                            coeffs,
                            i,
                            nb_points,
                            1,
                            np,
                            tol2d,
                            period,
                            is_reversed,
                        );

                        wl.compute_vertex_parameters(tol3d)?;
                        slin.push(Line::W(wline[i].take().unwrap()));
                    }
                } else {
                    is_added_into_wl[i] = false;
                }
            }
        }
    }

    // Delete the points in theSPnt, which lie at least in one of the line in theSlin.
    let mut nb_pnt = 1usize;
    while nb_pnt <= spnt.len() {
        for lin in slin.iter() {
            let wl1 = lin.as_wline().expect("CyCyNoGeometric: only WLines here");

            let pnt_f = wl1.curve().value(1);
            let pnt_l = wl1.curve().value(wl1.curve().nb_points());

            let pnt_cur = *spnt[nb_pnt - 1].pnt_on_2s();
            if pnt_cur.is_same(pnt_f, tol3d, -1.0) || pnt_cur.is_same(pnt_l, tol3d, -1.0) {
                spnt.remove(nb_pnt - 1);
                nb_pnt -= 1;
                break;
            }
        }
        nb_pnt += 1;
    }

    // Try to add new points in the neighborhood of existing point
    let mut nb_pnt = 1usize;
    while nb_pnt <= spnt.len() {
        let (u1, v1, u2, v2) = spnt[nb_pnt - 1].parameters();
        let _ = (v1, v2);

        let mut wl = new_wline();

        // Define the index of WLine, which lies the point aPnt2S in.
        let mut index = 0usize;

        let (mut uf, mut ul, cur_u2);
        if is_reversed {
            uf = std_max(u2 - step_max, u_s1f);
            ul = std_min(u2 + step_max, u_s1l);
            cur_u2 = u1;
        } else {
            uf = std_max(u1 - step_max, u_s1f);
            ul = std_min(u1 + step_max, u_s1l);
            cur_u2 = u2;
        }

        let u_inf = uf;
        let u_sup = ul;
        let u_mid = 0.5 * (uf + ul);

        {
            let mut delta = REAL_LAST;
            for i in 0..NB_WLINES {
                let mut u2t = 0.0;
                if !cyl_cyl_compute_u2(u_mid, i, coeffs, &mut u2t, None) {
                    continue;
                }

                let mut du2 = (u2t - cur_u2).abs() % period;
                du2 = std_min(du2, (du2 - period).abs());
                if du2 < delta {
                    delta = du2;
                    index = i;
                }
            }
        }

        let p0 = if is_reversed { u2 } else { u1 };
        let mut added_par = [p0, p0];

        for par_id in 0..2 {
            if par_id == 0 {
                uf = u_inf;
                ul = u_mid;
            } else {
                uf = u_mid;
                ul = u_sup;
            }

            // aPar1/aPar2 are references to anUf/anUl (swapped for the second half).
            let mut ends = [uf, ul];
            let (i_par1, i_par2) = if par_id == 0 { (0, 1) } else { (1, 0) };

            while (ends[i_par2] - ends[i_par1]).abs() > step_min {
                let uc = 0.5 * (ends[0] + ends[1]);
                let (mut a_u2, mut a_v1, mut a_v2) = (0.0, 0.0, 0.0);
                let mut is_done = cyl_cyl_compute_all(uc, index, coeffs, &mut a_u2, &mut a_v1, &mut a_v2);

                if is_done {
                    if (a_v1 - v_s1f).abs() <= tol2d {
                        a_v1 = v_s1f;
                    }
                    if (a_v1 - v_s1l).abs() <= tol2d {
                        a_v1 = v_s1l;
                    }
                    if (a_v2 - v_s2f).abs() <= tol2d {
                        a_v2 = v_s2f;
                    }
                    if (a_v2 - v_s2l).abs() <= tol2d {
                        a_v2 = v_s2l;
                    }

                    is_done = add_point_into_wl(
                        quad1,
                        quad2,
                        coeffs,
                        is_reversed,
                        true,
                        Pnt2d::new(uc, a_v1),
                        Pnt2d::new(a_u2, a_v2),
                        &dom,
                        period,
                        wl.curve_mut(),
                        index,
                        tol3d,
                        tol2d,
                        false,
                        true,
                    );
                }

                if is_done {
                    added_par[0] = std_min(added_par[0], uc);
                    added_par[1] = std_max(added_par[1], uc);
                    ends[i_par2] = uc;
                } else {
                    ends[i_par1] = uc;
                }
            }
        }

        // Fill aWLine by additional points
        if added_par[1] - added_par[0] > step_min {
            for par in added_par {
                let (mut a_u2, mut a_v1, mut a_v2) = (0.0, 0.0, 0.0);
                cyl_cyl_compute_all(par, index, coeffs, &mut a_u2, &mut a_v1, &mut a_v2);

                add_point_into_wl(
                    quad1,
                    quad2,
                    coeffs,
                    is_reversed,
                    true,
                    Pnt2d::new(par, a_v1),
                    Pnt2d::new(a_u2, a_v2),
                    &dom,
                    period,
                    wl.curve_mut(),
                    index,
                    tol3d,
                    tol2d,
                    false,
                    false,
                );
            }

            let np = wl.curve().nb_points();
            seek_additional_points(
                quad1,
                quad2,
                wl.curve_mut(),
                coeffs,
                index,
                nb_min_points,
                1,
                np,
                tol2d,
                period,
                is_reversed,
            );

            wl.compute_vertex_parameters(tol3d)?;
            slin.push(Line::W(wl));

            spnt.remove(nb_pnt - 1);
            nb_pnt -= 1;
        }
        nb_pnt += 1;
    }

    Ok(IntStatus::Ok)
}

// ---------------------------------------------------------------------------------------------------------------
// IntCyCy
// ---------------------------------------------------------------------------------------------------------------

/// IntCyCy: cylinder/cylinder intersection, analytic when possible, else walking lines. Err where OCCT throws.
pub(super) fn int_cy_cy(
    quad1: &Quadric,
    quad2: &Quadric,
    tol3d: f64,
    tol2d: f64,
    uv_surf1: &BndBox2d,
    uv_surf2: &BndBox2d,
    empty: &mut bool,
    same_surface: &mut bool,
    multiple_point: &mut bool,
    slin: &mut Vec<Line>,
    spnt: &mut Vec<Point>,
) -> Result<IntStatus> {
    *empty = true;
    *same_surface = false;
    *multiple_point = false;
    slin.clear();
    spnt.clear();

    let cyl1 = quad1.cylinder()?;
    let cyl2 = quad2.cylinder()?;

    let inter = QuadQuadGeo::cylinder_cylinder(&cyl1, &cyl2, tol3d);

    if !inter.is_done() {
        return Ok(IntStatus::Fail);
    }

    if inter.type_inter()? != ResultType::NoGeometricSolution {
        if cy_cy_analytical_intersect(quad1, quad2, &inter, tol3d, empty, same_surface, multiple_point, slin, spnt)? {
            return Ok(IntStatus::Ok);
        }

        // Analytical handler declined: start the numerical path from a clean output state.
        *empty = true;
        *same_surface = false;
        *multiple_point = false;
        slin.clear();
        spnt.clear();
    }

    // Here, intersection line is not an analytical curve(line, circle, ellipsis etc.)
    let (us00, vs00, us01, vs01) = box_get(uv_surf1)?;
    let (us10, vs10, us11, vs11) = box_get(uv_surf2)?;
    let _ = (vs00, vs01, vs10, vs11);
    let u_s_bou = [[us00, us01], [us10, us11]];

    let period = 2.0 * PI;

    let coeffs1 = CoeffsValue::new(&cyl1, &cyl2)?;
    let coeffs2 = CoeffsValue::new(&cyl2, &cyl1)?;

    let mut u_range = [[BndRange::default(); 2]; 2];

    if !WorkWithBoundaries::boundaries_computing(&coeffs1, period, &mut u_range[0]) {
        return Ok(IntStatus::Ok);
    }

    if !WorkWithBoundaries::boundaries_computing(&coeffs2, period, &mut u_range[1]) {
        return Ok(IntStatus::Ok);
    }

    // Split the ranges by the surface boundary, inscribe them in [Ufirst, Ulast] and sum their common parts with
    // it (see the OCCT comment).
    let mut sum_range = [0.0f64; 2];
    for cid in 0..2 {
        let mut list_of_rng: Vec<BndRange> = vec![u_range[cid][0], u_range[cid][1]];

        let split_arr = [u_s_bou[cid][0], u_s_bou[cid][1], 0.0];

        for split in split_arr {
            let lst_temp = std::mem::take(&mut list_of_rng);
            for rng in lst_temp.iter() {
                rng.split(split, &mut list_of_rng, period);
            }
        }

        for curr_range in list_of_rng.iter_mut() {
            let mut bound_r = BndRange::default();
            bound_r.add(u_s_bou[cid][0]);
            bound_r.add(u_s_bou[cid][1]);

            if !inscribe_interval(u_s_bou[cid][0], u_s_bou[cid][1], curr_range, tol2d, period) {
                let Some((f, l)) = curr_range.get_bounds() else {
                    continue;
                };

                if l < u_s_bou[cid][0] {
                    curr_range.shift(period);
                } else if f > u_s_bou[cid][1] {
                    curr_range.shift(-period);
                }
            }

            bound_r.common(curr_range);

            let delta = bound_r.delta();

            if delta > 0.0 {
                sum_range[cid] += delta;
            }
        }
    }

    // Use the quadric with the bigger range as the 1st one.
    let is_to_reverse = sum_range[1] > sum_range[0];

    if is_to_reverse {
        let bw = WorkWithBoundaries {
            quad1: quad2,
            quad2: quad1,
            coeffs: &coeffs2,
            uv_surf1: uv_surf2,
            uv_surf2: uv_surf1,
            period,
            tol3d,
            tol2d,
            is_reverse: true,
        };
        let [_, r] = &mut u_range;
        cy_cy_no_geometric(&cyl2, &cyl1, &bw, r, 2, empty, slin, spnt)
    } else {
        let bw = WorkWithBoundaries {
            quad1,
            quad2,
            coeffs: &coeffs1,
            uv_surf1,
            uv_surf2,
            period,
            tol3d,
            tol2d,
            is_reverse: false,
        };
        let [r, _] = &mut u_range;
        cy_cy_no_geometric(&cyl1, &cyl2, &bw, r, 2, empty, slin, spnt)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_cos_form_quadrants() {
        let (c, a) = short_cos_form(1.0, 1.0);
        assert!((c - 2f64.sqrt()).abs() < 1e-15 && (a - PI / 4.0).abs() < 1e-15);
        let (_, a) = short_cos_form(-1.0, -1.0);
        assert!((a - 5.0 * PI / 4.0).abs() < 1e-15);
        let (_, a) = short_cos_form(0.0, -2.0);
        assert_eq!(a, 3.0 * PI / 2.0);
    }

    #[test]
    fn insertion_sort_matches() {
        let mut v = [3.0, 1.0, 2.0, 1.0, 0.5];
        insertion_sort(&mut v, |a, b| a < b);
        assert_eq!(v, [0.5, 1.0, 1.0, 2.0, 3.0]);
    }

    #[test]
    fn inscribe_point_periodic() {
        let mut u = 7.0;
        assert!(inscribe_point(0.0, 2.0 * PI, &mut u, 1e-9, 2.0 * PI, false));
        assert!((u - (7.0 - 2.0 * PI)).abs() < 1e-15);
    }
}
