//! BSplCLib_Cache and BSplCLib_CacheParams (ported from BSplCLib_Cache.cxx/.hxx, BSplCLib_CacheParams.hxx):
//! the Taylor polynomial of one span of a B-spline curve, rebuilt only when the parameter leaves the span.

use crate::bsplclib::{build_cache_array2, locate_parameter};
use crate::{epsilon, plib, Coords, Error, MAX_DEGREE};

/// BSplCLib_CacheParams: the parametrisation of one direction and the cached span.
#[derive(Clone, Copy, Debug)]
pub struct CacheParams {
    pub degree: i32,
    pub is_periodic: bool,
    pub first_parameter: f64,
    pub last_parameter: f64,
    /// 1-based flat-knot span bounds.
    pub span_index_min: i32,
    pub span_index_max: i32,
    pub span_start: f64,
    pub span_length: f64,
    pub span_index: i32,
}

impl CacheParams {
    pub fn new(degree: i32, periodic: bool, flat_knots: &[f64]) -> Self {
        let d = degree as usize;
        CacheParams {
            degree,
            is_periodic: periodic,
            first_parameter: flat_knots[d],
            last_parameter: flat_knots[flat_knots.len() - 1 - d],
            span_index_min: 1 + degree,
            span_index_max: flat_knots.len() as i32 - degree - 1,
            span_start: 0.0,
            span_length: 0.0,
            span_index: 0,
        }
    }

    /// PeriodicNormalization.
    #[inline(always)]
    pub fn periodic_normalization(&self, p: f64) -> f64 {
        if self.is_periodic {
            let period = self.last_parameter - self.first_parameter;
            if p < self.first_parameter {
                let scale = ((self.first_parameter - p) / period).trunc();
                return p + period * (scale + 1.0);
            }
            if p > self.last_parameter {
                let scale = ((p - self.last_parameter) / period).trunc();
                return p - period * (scale + 1.0);
            }
        }
        p
    }

    /// IsCacheValid.
    #[inline(always)]
    pub fn is_cache_valid(&self, p: f64) -> bool {
        let np = self.periodic_normalization(p);
        let delta = np - self.span_start;
        if (delta < 0.0 && self.span_index != self.span_index_min)
            || (delta >= self.span_length && self.span_index != self.span_index_max)
        {
            return false;
        }
        if self.span_index == self.span_index_max {
            return true;
        }
        let eps = epsilon(self.last_parameter.abs().min(np.abs()));
        let to_next = (delta - self.span_length).abs();
        to_next > eps
    }

    /// LocateParameter: finds the span of `p`; returns the (possibly normalised) parameter.
    pub fn locate_parameter(&mut self, p: f64, flat_knots: &[f64]) -> f64 {
        let (si, np) = locate_parameter(self.degree, flat_knots, None, p, self.is_periodic, 0);
        self.span_index = si;
        self.span_start = flat_knots[(si - 1) as usize];
        self.span_length = flat_knots[si as usize] - self.span_start;
        np
    }
}

/// BSplCLib_Cache for `D`-dimensional curves (OCCT has the 2D and 3D variants).
#[derive(Clone, Debug)]
pub struct CurveCache<const D: usize> {
    is_rational: bool,
    pub params: CacheParams,
    row_length: usize,
    buf: [f64; (MAX_DEGREE + 1) * 4],
}

impl<const D: usize> CurveCache<D> {
    /// Prepares an (empty) cache; `rational` says whether the curve has weights.
    pub fn new(degree: i32, periodic: bool, flat_knots: &[f64], rational: bool) -> Self {
        CurveCache {
            is_rational: rational,
            params: CacheParams::new(degree, periodic, flat_knots),
            row_length: if rational { D + 1 } else { D },
            buf: [0.0; (MAX_DEGREE + 1) * 4],
        }
    }

    #[inline(always)]
    pub fn is_cache_valid(&self, p: f64) -> bool {
        self.params.is_cache_valid(p)
    }

    /// BuildCache: the span containing `parameter`.
    pub fn build_cache<P: Coords<D>>(
        &mut self,
        parameter: f64,
        flat_knots: &[f64],
        poles: &[P],
        weights: Option<&[f64]>,
    ) -> Result<(), Error> {
        let np = self.params.periodic_normalization(parameter);
        self.params.locate_parameter(np, flat_knots);
        let p = &self.params;
        build_cache_array2::<P, D>(
            p.span_start,
            p.span_length,
            p.is_periodic,
            p.degree,
            p.span_index,
            flat_knots,
            poles,
            weights,
            &mut self.buf,
        )
    }

    #[inline(always)]
    fn local(&self, p: f64) -> f64 {
        (self.params.periodic_normalization(p) - self.params.span_start) / self.params.span_length
    }

    /// calculateDerivativeLocal: `out` gets `(deriv+1) * D` values.
    #[inline(always)]
    fn derivative_local(&self, local: f64, deriv: i32, out: &mut [f64]) {
        let dim = self.row_length;
        let mut tmp = [0.0f64; 16];
        let degree = self.params.degree;
        let mut aderiv = deriv;
        {
            let pd: &mut [f64] = if self.is_rational { &mut tmp } else { &mut *out };
            if !self.is_rational && degree < deriv {
                aderiv = degree;
                for x in pd[degree as usize * dim..(deriv as usize + 1) * dim].iter_mut() {
                    *x = 0.0;
                }
            }
            plib::eval_polynomial(local, aderiv, degree, dim as i32, &self.buf, pd);
            let mut factor = 1.0;
            for dv in 1..=aderiv as usize {
                factor /= self.params.span_length;
                for x in pd[dim * dv..dim * dv + dim].iter_mut() {
                    *x *= factor;
                }
            }
        }
        if self.is_rational {
            plib::rational_derivative(aderiv, aderiv, dim as i32 - 1, &tmp, out, true);
        }
    }

    /// D0.
    #[inline]
    pub fn d0(&self, p: f64) -> [f64; D] {
        self.d0_local(self.local(p))
    }

    /// D0Local.
    #[inline]
    pub fn d0_local(&self, local: f64) -> [f64; D] {
        let deg = self.params.degree;
        if !self.is_rational {
            let mut r = [0.0; D];
            plib::eval_poly0_n::<D>(&mut r, &self.buf, deg as usize * D, deg, local);
            return r;
        }
        let mut pt = [0.0; 4];
        let rl = self.row_length as i32;
        plib::no_derivative_eval_polynomial(local, deg, rl, deg * rl, &self.buf, &mut pt);
        let mut r = [0.0; D];
        for k in 0..D {
            r[k] = pt[k] / pt[D];
        }
        r
    }

    fn dm(&self) -> usize {
        if self.is_rational {
            self.row_length - 1
        } else {
            self.row_length
        }
    }

    /// D1: point and tangent.
    #[inline]
    pub fn d1(&self, p: f64) -> ([f64; D], [f64; D]) {
        let mut a = [0.0; 8];
        self.derivative_local(self.local(p), 1, &mut a);
        let dm = self.dm();
        (arr(&a), arr(&a[dm..]))
    }

    /// D2: point, first and second derivatives.
    #[inline]
    pub fn d2(&self, p: f64) -> ([f64; D], [f64; D], [f64; D]) {
        let mut a = [0.0; 12];
        self.derivative_local(self.local(p), 2, &mut a);
        let dm = self.dm();
        (arr(&a), arr(&a[dm..]), arr(&a[2 * dm..]))
    }

    /// D3: point and derivatives 1 to 3.
    #[inline]
    #[allow(clippy::type_complexity)]
    pub fn d3(&self, p: f64) -> ([f64; D], [f64; D], [f64; D], [f64; D]) {
        let mut a = [0.0; 16];
        self.derivative_local(self.local(p), 3, &mut a);
        let dm = self.dm();
        (arr(&a), arr(&a[dm..]), arr(&a[2 * dm..]), arr(&a[3 * dm..]))
    }
}

#[inline(always)]
fn arr<const D: usize>(s: &[f64]) -> [f64; D] {
    let mut a = [0.0; D];
    a.copy_from_slice(&s[..D]);
    a
}
