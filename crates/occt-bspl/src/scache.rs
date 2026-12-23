//! BSplSLib_Cache (ported from BSplSLib_Cache.cxx/.hxx): the Taylor polynomial of one patch of a B-spline
//! surface around the patch centre, rebuilt only when (u, v) leaves the patch.

use crate::bsplslib::{self as sl, rational_derivative};
use crate::cache::CacheParams;
use crate::{plib, Coords, Error, MAX_DEGREE};

/// Runs `$body` with a cleared stack buffer of at least `$n` doubles (OCCT's NCollection_LocalArray is not
/// cleared; clearing the largest size on every call would cost more than the evaluation for low degrees).
macro_rules! with_buf {
    ($n:expr, |$b:ident| $body:expr) => {{
        let n = $n;
        if n <= 12 {
            let mut a = [0.0f64; 12];
            let $b = &mut a[..];
            $body
        } else if n <= 24 {
            let mut a = [0.0f64; 24];
            let $b = &mut a[..];
            $body
        } else if n <= 48 {
            let mut a = [0.0f64; 48];
            let $b = &mut a[..];
            $body
        } else if n <= 160 {
            let mut a = [0.0f64; 160];
            let $b = &mut a[..];
            $body
        } else {
            let mut a = [0.0f64; 3 * 4 * (MAX_DEGREE + 1)];
            let $b = &mut a[..];
            $body
        }
    }};
}

/// BSplSLib_Cache.
#[derive(Clone, Debug)]
pub struct SurfaceCache {
    is_rational: bool,
    pub params_u: CacheParams,
    pub params_v: CacheParams,
    /// (max_degree+1) rows of `cols` values.
    poles_weights: Vec<f64>,
    cols: usize,
}

impl SurfaceCache {
    /// The cache array is allocated once here (OCCT allocates its HArray2 in the constructor too).
    pub fn new(udegree: i32, uperiodic: bool, uflat: &[f64], vdegree: i32, vperiodic: bool, vflat: &[f64], rational: bool) -> Self {
        let min = udegree.min(vdegree) as usize;
        let max = udegree.max(vdegree) as usize;
        let cols = (if rational { 4 } else { 3 }) * (min + 1);
        SurfaceCache {
            is_rational: rational,
            params_u: CacheParams::new(udegree, uperiodic, uflat),
            params_v: CacheParams::new(vdegree, vperiodic, vflat),
            poles_weights: vec![0.0; (max + 1) * cols],
            cols,
        }
    }

    #[inline(always)]
    pub fn is_cache_valid(&self, u: f64, v: f64) -> bool {
        self.params_u.is_cache_valid(u) && self.params_v.is_cache_valid(v)
    }

    /// BuildCache: the patch containing (u, v). `poles` is the row-major `nb_u x nb_v` grid.
    #[allow(clippy::too_many_arguments)]
    pub fn build_cache<P: Coords<3>>(
        &mut self,
        u: f64,
        v: f64,
        uflat: &[f64],
        vflat: &[f64],
        poles: &[P],
        nb_v: usize,
        weights: Option<&[f64]>,
    ) -> Result<(), Error> {
        let nu = self.params_u.periodic_normalization(u);
        let nv = self.params_v.periodic_normalization(v);
        self.params_u.locate_parameter(nu, uflat);
        self.params_v.locate_parameter(nv, vflat);
        let (pu, pv) = (&self.params_u, &self.params_v);
        let slu = 0.5 * pu.span_length;
        let ssu = pu.span_start + slu;
        let slv = 0.5 * pv.span_length;
        let ssv = pv.span_start + slv;
        sl::build_cache_array2(
            ssu,
            ssv,
            slu,
            slv,
            pu.is_periodic,
            pv.is_periodic,
            pu.degree,
            pv.degree,
            pu.span_index,
            pv.span_index,
            uflat,
            vflat,
            poles,
            nb_v,
            weights,
            &mut self.poles_weights,
        )
    }

    /// toLocalParamsD0.
    #[inline(always)]
    fn local_d0(&self, u: f64, v: f64) -> (f64, f64) {
        let nu = self.params_u.periodic_normalization(u);
        let nv = self.params_v.periodic_normalization(v);
        let slu = 0.5 * self.params_u.span_length;
        let ssu = self.params_u.span_start + slu;
        let slv = 0.5 * self.params_v.span_length;
        let ssv = self.params_v.span_start + slv;
        ((nu - ssu) / slu, (nv - ssv) / slv)
    }

    /// toLocalParams: (local u, local v, 1/half span u, 1/half span v).
    #[inline(always)]
    fn local(&self, u: f64, v: f64) -> (f64, f64, f64, f64) {
        let nu = self.params_u.periodic_normalization(u);
        let nv = self.params_v.periodic_normalization(v);
        let slu = 0.5 * self.params_u.span_length;
        let ssu = self.params_u.span_start + slu;
        let slv = 0.5 * self.params_v.span_length;
        let ssv = self.params_v.span_start + slv;
        let iu = 1.0 / slu;
        let iv = 1.0 / slv;
        ((nu - ssu) * iu, (nv - ssv) * iv, iu, iv)
    }

    /// D0.
    #[inline]
    pub fn d0(&self, u: f64, v: f64) -> [f64; 3] {
        let (lu, lv) = self.local_d0(u, v);
        self.d0_local(lu, lv)
    }

    /// D0Local.
    #[inline]
    pub fn d0_local(&self, lu: f64, lv: f64) -> [f64; 3] {
        let (du, dv) = (self.params_u.degree, self.params_v.degree);
        let is_max_u = du > dv;
        let (min_d, max_d) = (du.min(dv), du.max(dv));
        let (min_p, max_p) = if is_max_u { (lv, lu) } else { (lu, lv) };
        if min_d == 1 {
            if !self.is_rational {
                let mut tc = [0.0f64; 6];
                plib::eval_poly0_n::<6>(&mut tc, &self.poles_weights, max_d as usize * 6, max_d, max_p);
                return [
                    tc[3] * min_p + tc[0],
                    tc[4] * min_p + tc[1],
                    tc[5] * min_p + tc[2],
                ];
            } else {
                let mut tc = [0.0f64; 8];
                plib::eval_poly0_n::<8>(&mut tc, &self.poles_weights, max_d as usize * 8, max_d, max_p);
                let w = tc[7] * min_p + tc[3];
                return [
                    (tc[4] * min_p + tc[0]) / w,
                    (tc[5] * min_p + tc[1]) / w,
                    (tc[6] * min_p + tc[2]) / w,
                ];
            }
        }
        let dim = if self.is_rational { 4 } else { 3 };
        let cols = self.cols as i32;
        let mut p = [0.0f64; 4];
        with_buf!(self.cols, |tc| {
            plib::no_derivative_eval_polynomial(max_p, max_d, cols, max_d * cols, &self.poles_weights, tc);
            plib::no_derivative_eval_polynomial(min_p, min_d, dim, dim * min_d, tc, &mut p);
        });
        if self.is_rational {
            [p[0] / p[3], p[1] / p[3], p[2] / p[3]]
        } else {
            [p[0], p[1], p[2]]
        }
    }

    /// EvaluatePolynomials.
    #[inline(always)]
    fn evaluate(&self, lu: f64, lv: f64, uderiv: i32, vderiv: i32, result: &mut [f64]) {
        let dim = if self.is_rational { 4 } else { 3 };
        let cols = self.cols;
        let (du, dv) = (self.params_u.degree, self.params_v.degree);
        let is_max_u = du > dv;
        let (min_p, max_p) = if is_max_u { (lv, lu) } else { (lu, lv) };
        let max_deriv = if is_max_u { uderiv } else { vderiv };
        let min_deriv = if is_max_u { vderiv } else { uderiv };
        let (max_deg, min_deg) = if is_max_u { (du, dv) } else { (dv, du) };
        let row_stride = (min_deriv as usize + 1) * dim as usize;
        let need = ((max_deriv as usize + 1) * cols).max(row_stride);
        with_buf!(need, |tc| {
            self.evaluate_with(tc, max_p, min_p, max_deriv, min_deriv, max_deg, min_deg, row_stride, result);
        });
        if self.is_rational {
            let size = ((uderiv + 1) * (vderiv + 1) * 3) as usize;
            let mut tmp = [0.0f64; 27];
            if is_max_u {
                rational_derivative(uderiv, vderiv, uderiv, vderiv, result, &mut tmp, true);
            } else {
                rational_derivative(vderiv, uderiv, vderiv, uderiv, result, &mut tmp, true);
            }
            result[..size].copy_from_slice(&tmp[..size]);
        }
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn evaluate_with(
        &self,
        tc: &mut [f64],
        max_p: f64,
        min_p: f64,
        max_deriv: i32,
        min_deriv: i32,
        max_deg: i32,
        min_deg: i32,
        row_stride: usize,
        result: &mut [f64],
    ) {
        let dim = if self.is_rational { 4 } else { 3 };
        let cols = self.cols;
        plib::eval_polynomial(max_p, max_deriv, max_deg, cols as i32, &self.poles_weights, tc);
        plib::eval_polynomial(min_p, min_deriv, min_deg, dim, tc, result);
        if max_deriv > 0 {
            let d = if self.is_rational { min_deriv } else { min_deriv.min(1) };
            plib::eval_polynomial(min_p, d, min_deg, dim, &tc[cols..], &mut result[row_stride..]);
            if max_deriv > 1 {
                let d2 = if self.is_rational { min_deriv } else { 0 };
                if d2 == 0 {
                    plib::no_derivative_eval_polynomial(min_p, min_deg, dim, min_deg * dim, &tc[cols << 1..], &mut result[row_stride << 1..]);
                } else {
                    plib::eval_polynomial(min_p, d2, min_deg, dim, &tc[cols << 1..], &mut result[row_stride << 1..]);
                }
            }
        }
    }

    /// [P, Vu, Vv] before scaling.
    #[inline(always)]
    fn d1_raw(&self, lu: f64, lv: f64) -> [[f64; 3]; 3] {
        let (du, dv) = (self.params_u.degree, self.params_v.degree);
        let is_max_u = du > dv;
        let (min_d, max_d) = (du.min(dv), du.max(dv));
        if min_d == 1 && !self.is_rational {
            let (min_p, max_p) = if is_max_u { (lv, lu) } else { (lu, lv) };
            let mut tc = [0.0f64; 12];
            plib::eval_poly1_n::<6>(&mut tc, &self.poles_weights, max_d as usize * 6, max_d, max_p);
            let p = [tc[3] * min_p + tc[0], tc[4] * min_p + tc[1], tc[5] * min_p + tc[2]];
            let d_min = [tc[3], tc[4], tc[5]];
            let d_max = [tc[9] * min_p + tc[6], tc[10] * min_p + tc[7], tc[11] * min_p + tc[8]];
            return if is_max_u { [p, d_max, d_min] } else { [p, d_min, d_max] };
        }
        let mut r = [0.0f64; 16];
        self.evaluate(lu, lv, 1, 1, &mut r);
        let p = [r[0], r[1], r[2]];
        let a = [r[3], r[4], r[5]];
        let b = [r[6], r[7], r[8]];
        if is_max_u {
            [p, b, a]
        } else {
            [p, a, b]
        }
    }

    /// D1: [P, Vu, Vv] (tangents multiplied by the inverse half span lengths).
    #[inline]
    pub fn d1(&self, u: f64, v: f64) -> [[f64; 3]; 3] {
        let (lu, lv, iu, iv) = self.local(u, v);
        let [p, tu, tv] = self.d1_raw(lu, lv);
        [p, mul(tu, iu), mul(tv, iv)]
    }

    /// The point of [`d1`](Self::d1), to the last bit, without its tangents. `d0` rounds in another way.
    #[inline]
    pub fn d1_point(&self, u: f64, v: f64) -> [f64; 3] {
        let (lu, lv, _, _) = self.local(u, v);
        if self.is_rational {
            return self.d1_raw(lu, lv)[0];
        }
        self.d0_local(lu, lv)
    }

    /// D1Local: tangents divided by the half span lengths.
    pub fn d1_local(&self, lu: f64, lv: f64) -> [[f64; 3]; 3] {
        let [p, tu, tv] = self.d1_raw(lu, lv);
        let slu = 0.5 * self.params_u.span_length;
        let slv = 0.5 * self.params_v.span_length;
        [p, div(tu, slu), div(tv, slv)]
    }

    /// [P, Vu, Vv, Vuu, Vvv, Vuv] before scaling.
    #[inline(always)]
    fn d2_raw(&self, lu: f64, lv: f64) -> [[f64; 3]; 6] {
        let mut r = [0.0f64; 36];
        self.evaluate(lu, lv, 2, 2, &mut r);
        let g = |k: usize| [r[k], r[k + 1], r[k + 2]];
        if self.params_u.degree > self.params_v.degree {
            [g(0), g(9), g(3), g(18), g(6), g(12)]
        } else {
            [g(0), g(3), g(9), g(6), g(18), g(12)]
        }
    }

    /// D2: [P, Vu, Vv, Vuu, Vvv, Vuv].
    #[inline]
    pub fn d2(&self, u: f64, v: f64) -> [[f64; 3]; 6] {
        let (lu, lv, iu, iv) = self.local(u, v);
        let [p, tu, tv, cu, cv, cuv] = self.d2_raw(lu, lv);
        [p, mul(tu, iu), mul(tv, iv), mul(cu, iu * iu), mul(cv, iv * iv), mul(cuv, iu * iv)]
    }

    /// D2Local.
    pub fn d2_local(&self, lu: f64, lv: f64) -> [[f64; 3]; 6] {
        let [p, tu, tv, cu, cv, cuv] = self.d2_raw(lu, lv);
        let slu = 0.5 * self.params_u.span_length;
        let slv = 0.5 * self.params_v.span_length;
        [p, div(tu, slu), div(tv, slv), div(cu, slu * slu), div(cv, slv * slv), div(cuv, slu * slv)]
    }
}

/// gp_Vec::Multiply.
#[inline(always)]
fn mul(a: [f64; 3], f: f64) -> [f64; 3] {
    [a[0] * f, a[1] * f, a[2] * f]
}

/// gp_Vec::Divide.
#[inline(always)]
fn div(a: [f64; 3], f: f64) -> [f64; 3] {
    [a[0] / f, a[1] / f, a[2] / f]
}
