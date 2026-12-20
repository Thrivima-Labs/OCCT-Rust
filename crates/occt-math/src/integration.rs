//! Gauss-Legendre and Gauss-Kronrod integration of OCCT 8.0.2 math: the tables and accessors of `math.cxx`
//! (math::GaussPoints, GaussWeights, OrderedGaussPointsAndWeights) and `math_Kronrod.cxx`
//! (math::KronrodPointsAndWeights), math_ComputeGaussPointsAndWeights, math_ComputeKronrodPointsAndWeights,
//! math_GaussSingleIntegration, math_GaussMultipleIntegration, math_GaussSetIntegration,
//! math_KronrodSingleIntegration.

use crate::eigen::EigenValuesSearcher;
use crate::error::{not_done_if, Error, Result};
use crate::function::{Function, FunctionSet, MultipleVarFunction};
use crate::poly::epsilon;
use crate::tables::{GAUSS_POINT, GAUSS_WEIGHT, KRONROD_POINT, KRONROD_WEIGHT};
use crate::vector::{IntegerVector, Vector};

/// math::GaussPointsMax()
pub const fn gauss_points_max() -> i32 {
    61
}
/// math::KronrodPointsMax()
pub const fn kronrod_points_max() -> i32 {
    123
}

#[inline]
fn gauss_start(index: i32) -> usize {
    let mut som = 0;
    for i in 1..index {
        som += (i + 1) >> 1;
    }
    som as usize
}

/// math::GaussPoints(Index, Points): the positive half (descending), then their negatives. OCCT writes
/// `GPoint(i)` with i from 1, so `points` must cover 1..=index.
pub fn gauss_points(index: i32, points: &mut Vector) {
    let som = gauss_start(index);
    let ind = (index + 1) >> 1;
    for i in 1..=ind {
        points[i] = GAUSS_POINT[som + i as usize];
        if i + ind <= index {
            points[i + ind] = -points[i];
        }
    }
}

/// math::GaussWeights(Index, Weights)
pub fn gauss_weights(index: i32, weights: &mut Vector) {
    let som = gauss_start(index);
    let ind = (index + 1) >> 1;
    for i in 1..=ind {
        weights[i] = GAUSS_WEIGHT[som + i as usize];
        if i + ind <= index {
            weights[i + ind] = weights[i];
        }
    }
}

/// math::OrderedGaussPointsAndWeights(Index, Points, Weights): ascending; computed (Golub-Welsch) above 61.
pub fn ordered_gauss_points_and_weights(index: i32, points: &mut Vector, weights: &mut Vector) -> bool {
    if index < 1 || points.length() != index || weights.length() != index {
        return false;
    }
    if index <= 61 {
        let mut start = 1usize;
        for i in 1..index {
            start += ((i + 1) / 2) as usize;
        }
        let nb = (index / 2) as usize;
        let (lo, up) = (points.lower(), points.upper());
        let (wl, wu) = (weights.lower(), weights.upper());
        let mut i = 0usize;
        while i < nb {
            points[lo + i as i32] = -GAUSS_POINT[start + i];
            points[up - i as i32] = GAUSS_POINT[start + i];
            weights[wl + i as i32] = GAUSS_WEIGHT[start + i];
            weights[wu - i as i32] = GAUSS_WEIGHT[start + i];
            i += 1;
        }
        if index % 2 == 1 {
            points[lo + i as i32] = GAUSS_POINT[start + i];
            weights[wl + i as i32] = GAUSS_WEIGHT[start + i];
        }
        true
    } else {
        let pw = ComputeGaussPointsAndWeights::new(index);
        if !pw.is_done() {
            return false;
        }
        points.assign(&pw.points());
        weights.assign(&pw.weights());
        true
    }
}

/// math::KronrodPointsAndWeights(Index, Points, Weights): Index odd >= 3; ascending; computed above 123.
pub fn kronrod_points_and_weights(index: i32, points: &mut Vector, weights: &mut Vector) -> bool {
    if index < 3 || index % 2 == 0 || points.length() != index || weights.length() != index {
        return false;
    }
    if index <= 123 {
        let mut start = 0usize;
        let mut i = 3;
        while i < index {
            start += ((i + 1) / 2) as usize;
            i += 2;
        }
        let nb = (i / 2) as usize;
        let (lo, up) = (points.lower(), points.upper());
        let (wl, wu) = (weights.lower(), weights.upper());
        for k in 0..nb {
            points[lo + k as i32] = -KRONROD_POINT[start + k];
            points[up - k as i32] = KRONROD_POINT[start + k];
            weights[wl + k as i32] = KRONROD_WEIGHT[start + k];
            weights[wu - k as i32] = KRONROD_WEIGHT[start + k];
        }
        points[lo + nb as i32] = KRONROD_POINT[start + nb];
        weights[wl + nb as i32] = KRONROD_WEIGHT[start + nb];
        true
    } else {
        let pw = ComputeKronrodPointsAndWeights::new((index - 1) / 2);
        if !pw.is_done() {
            return false;
        }
        points.assign(&pw.points());
        weights.assign(&pw.weights());
        true
    }
}

/// Eigen pairs (value, 2 v1^2) of the Jacobi matrix, sorted by value (std::sort; the values are distinct).
fn eigen_nodes(diag: &[f64], sub: &[f64]) -> Option<(Vec<f64>, Vec<f64>)> {
    let ev = EigenValuesSearcher::new(diag, sub);
    if !ev.is_done() {
        return None;
    }
    let n = diag.len();
    let mut vw: Vec<(f64, f64)> = (1..=n as i32)
        .map(|i| {
            let w = ev.eigen_vector(i)[1];
            (ev.eigen_value(i), 2. * w * w)
        })
        .collect();
    vw.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    Some((vw.iter().map(|p| p.0).collect(), vw.iter().map(|p| p.1).collect()))
}

/// math_ComputeGaussPointsAndWeights(Number): Golub-Welsch on the Legendre Jacobi matrix.
#[derive(Clone, Debug)]
pub struct ComputeGaussPointsAndWeights {
    done: bool,
    points: Vec<f64>,
    weights: Vec<f64>,
}

impl ComputeGaussPointsAndWeights {
    pub fn new(number: i32) -> Self {
        let n = number.max(0) as usize;
        let diag = vec![0.0; n];
        let mut sub = vec![0.0; n];
        for i in 2..=n {
            let sqr = ((i - 1) * (i - 1)) as i32;
            sub[i - 1] = sqr as f64 / (4. * sqr as f64 - 1.);
            sub[i - 1] = sub[i - 1].sqrt();
        }
        match eigen_nodes(&diag, &sub) {
            Some((p, w)) => ComputeGaussPointsAndWeights { done: true, points: p, weights: w },
            None => ComputeGaussPointsAndWeights { done: false, points: vec![0.0; n], weights: vec![0.0; n] },
        }
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn points(&self) -> Vector {
        Vector::from_slice(1, &self.points)
    }
    pub fn weights(&self) -> Vector {
        Vector::from_slice(1, &self.weights)
    }
}

/// math_ComputeKronrodPointsAndWeights(Number): Laurie's Jacobi-Kronrod matrix, then Golub-Welsch;
/// 2 Number + 1 nodes.
#[derive(Clone, Debug)]
pub struct ComputeKronrodPointsAndWeights {
    done: bool,
    points: Vec<f64>,
    weights: Vec<f64>,
}

impl ComputeKronrodPointsAndWeights {
    pub fn new(number: i32) -> Self {
        let n = number;
        let a2np1 = (2 * number + 1) as usize;
        // 1-based aDiag/aSubDiag (index 0 unused); OCCT's a = aa + 1, so a[k] == aa[k + 1].
        let mut aa = vec![0.0f64; a2np1 + 1];
        let mut bb = vec![0.0f64; a2np1 + 1];
        let a3kn2p1 = (3 * (number + 1) / 2 + 1).min(2 * number + 1);
        for i in 2..=a3kn2p1 as usize {
            let sqr = ((i - 1) * (i - 1)) as i32;
            bb[i] = sqr as f64 / (4. * sqr as f64 - 1.);
        }
        let nd2 = (number / 2) as usize;
        // s and t are used from index -1: stored with an offset of 1.
        let mut sbuf = vec![0.0f64; nd2 + 2];
        let mut tbuf = vec![0.0f64; nd2 + 2];
        macro_rules! a {
            ($k:expr) => {
                aa[($k + 1) as usize]
            };
        }
        macro_rules! b {
            ($k:expr) => {
                bb[($k + 1) as usize]
            };
        }
        macro_rules! sv {
            ($v:expr, $k:expr) => {
                $v[($k + 1) as usize]
            };
        }
        {
            let (mut s, mut t) = (&mut sbuf, &mut tbuf);
            sv!(t, 0) = b!(n + 1);
            let mut m = 0;
            while m <= n - 2 {
                let mut u = 0.0;
                let mut k = (m + 1) / 2;
                while k >= 0 {
                    let l = m - k;
                    u += (a!(k + n + 1) - a!(l)) * sv!(t, k) + b!(k + n + 1) * sv!(s, k - 1) - b!(l) * sv!(s, k);
                    sv!(s, k) = u;
                    k -= 1;
                }
                std::mem::swap(&mut s, &mut t);
                m += 1;
            }
            let mut j = nd2 as i32;
            while j >= 0 {
                sv!(s, j) = sv!(s, j - 1);
                j -= 1;
            }
            let mut jj = 0i32;
            let mut m = n - 1;
            while m <= 2 * n - 3 {
                let mut u = 0.0;
                let mut k = m + 1 - n;
                while k <= (m - 1) / 2 {
                    let l = m - k;
                    jj = n - 1 - l;
                    u += -(a!(k + n + 1) - a!(l)) * sv!(t, jj) - b!(k + n + 1) * sv!(s, jj) + b!(l) * sv!(s, jj + 1);
                    sv!(s, jj) = u;
                    k += 1;
                }
                if m % 2 == 0 {
                    let k = m / 2;
                    a!(k + n + 1) = a!(k) + (sv!(s, jj) - b!(k + n + 1) * sv!(s, jj + 1)) / sv!(t, jj + 1);
                } else {
                    let k = (m + 1) / 2;
                    b!(k + n + 1) = sv!(s, jj) / sv!(s, jj + 1);
                }
                std::mem::swap(&mut s, &mut t);
                m += 1;
            }
            a!(2 * number) = a!(n - 1) - b!(2 * number) * sv!(s, 0) / sv!(t, 0);
        }
        for x in bb[1..].iter_mut() {
            *x = x.sqrt();
        }
        match eigen_nodes(&aa[1..], &bb[1..]) {
            Some((p, w)) => ComputeKronrodPointsAndWeights { done: true, points: p, weights: w },
            None => ComputeKronrodPointsAndWeights { done: false, points: vec![0.0; a2np1], weights: vec![0.0; a2np1] },
        }
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn points(&self) -> Vector {
        Vector::from_slice(1, &self.points)
    }
    pub fn weights(&self) -> Vector {
        Vector::from_slice(1, &self.weights)
    }
}

/// math_GaussSingleIntegration
#[derive(Clone, Debug)]
pub struct GaussSingleIntegration {
    done: bool,
    val: f64,
}

impl GaussSingleIntegration {
    /// math_GaussSingleIntegration(F, Lower, Upper, Order): Order capped at 61.
    pub fn new<F: Function + ?Sized>(f: &mut F, lower: f64, upper: f64, order: i32) -> Self {
        let mut s = GaussSingleIntegration { done: false, val: 0.0 };
        s.perform(f, lower, upper, gauss_points_max().min(order));
        s
    }
    /// math_GaussSingleIntegration(F, Lower, Upper, Order, Tol): doubles the subintervals until two sums agree
    /// within Tol (at most 13 rounds).
    pub fn with_tolerance<F: Function + ?Sized>(f: &mut F, lower: f64, upper: f64, order: i32, tol: f64) -> Self {
        let order = gauss_points_max().min(order);
        let iter_max = 13;
        let mut niter = 1;
        let mut nb_interval = 1;
        let mut s = GaussSingleIntegration { done: false, val: 0.0 };
        s.perform(f, lower, upper, order);
        let mut len = s.val;
        loop {
            let old_len = len;
            len = 0.;
            nb_interval *= 2;
            let du = (upper - lower) / nb_interval as f64;
            for i in 1..=nb_interval {
                s.perform(f, lower + (i - 1) as f64 * du, lower + i as f64 * du, order);
                if !s.done {
                    return s;
                }
                len += s.val;
            }
            niter += 1;
            if !((old_len - len).abs() > tol && niter <= iter_max) {
                break;
            }
        }
        s.val = len;
        s
    }
    fn perform<F: Function + ?Sized>(&mut self, f: &mut F, lower: f64, upper: f64, order: i32) {
        let mut gp = Vector::new(1, order);
        let mut gw = Vector::new(1, order);
        self.done = false;
        gauss_points(order, &mut gp);
        gauss_weights(order, &mut gw);
        let xm = 0.5 * (upper + lower);
        let xr = 0.5 * (upper - lower);
        self.val = 0.;
        let ind = order / 2;
        let ind1 = (order + 1) / 2;
        if ind1 > ind {
            if !f.value(xm, &mut self.val) {
                return;
            }
            self.val *= gw[ind1];
        }
        let (mut f1, mut f2) = (0.0, 0.0);
        for j in 1..=ind {
            let dx = xr * gp[j];
            if !f.value(xm - dx, &mut f1) {
                return;
            }
            if !f.value(xm + dx, &mut f2) {
                return;
            }
            let ft = f1 + f2;
            self.val += gw[j] * ft;
        }
        self.val *= xr;
        self.done = true;
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn value(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.val)
    }
}

/// math_GaussMultipleIntegration: tensor Gauss rule over a box.
#[derive(Clone, Debug)]
pub struct GaussMultipleIntegration {
    done: bool,
    val: f64,
}

impl GaussMultipleIntegration {
    pub fn new<F: MultipleVarFunction + ?Sized>(f: &mut F, lower: &Vector, upper: &Vector, order: &IntegerVector) -> Self {
        let max_order = gauss_points_max();
        let nvar = f.nb_variables();
        let mut low = Vector::new(1, nvar);
        let mut upp = Vector::new(1, nvar);
        low.assign(lower);
        upp.assign(upper);
        let ord: Vec<i32> = order.as_slice().iter().map(|&o| if o > max_order { max_order } else { o }).collect();
        let mx = ord.iter().copied().fold(0, |m, o| if o >= m { o } else { m }) as usize;
        let n = nvar as usize;
        let mut xm = vec![0.0; n];
        let mut xr = vec![0.0; n];
        let mut gpt = vec![0.0; n * mx];
        let mut gwt = vec![0.0; n * mx];
        for i in 0..n {
            xm[i] = 0.5 * (low.as_slice()[i] + upp.as_slice()[i]);
            xr[i] = 0.5 * (upp.as_slice()[i] - low.as_slice()[i]);
            let o = ord[i];
            let mut gp = Vector::new(1, o);
            let mut gw = Vector::new(1, o);
            gauss_points(o, &mut gp);
            gauss_weights(o, &mut gw);
            gpt[i * mx..i * mx + o as usize].copy_from_slice(gp.as_slice());
            gwt[i * mx..i * mx + o as usize].copy_from_slice(gw.as_slice());
        }
        let mut it = MultiIter {
            f,
            ord,
            n,
            mx,
            xm: Vector::from_slice(1, &xm),
            dx: Vector::new(1, nvar),
            xr,
            gpt,
            gwt,
            val: 0.0,
            inc: vec![0; n],
        };
        let ok = it.recursive_iteration(1);
        let mut val = it.val;
        if ok {
            for i in 0..n {
                val *= it.xr[i];
            }
        }
        GaussMultipleIntegration { done: ok, val }
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn value(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.val)
    }
}

struct MultiIter<'a, F: MultipleVarFunction + ?Sized> {
    f: &'a mut F,
    ord: Vec<i32>,
    n: usize,
    mx: usize,
    xm: Vector,
    dx: Vector,
    xr: Vec<f64>,
    gpt: Vec<f64>,
    gwt: Vec<f64>,
    val: f64,
    inc: Vec<usize>,
}

impl<F: MultipleVarFunction + ?Sized> MultiIter<'_, F> {
    fn recursive_iteration(&mut self, level: usize) -> bool {
        if level == self.n + 1 {
            for j in 0..self.n {
                self.dx.as_mut_slice()[j] = self.xr[j] * self.gpt[j * self.mx + self.inc[j]];
            }
            let mut f1 = 0.0;
            if !self.f.value(&self.xm.added(&self.dx), &mut f1) {
                return false;
            }
            let mut interm = 1.0;
            for j in 0..self.n {
                interm *= self.gwt[j * self.mx + self.inc[j]];
            }
            self.val += interm * f1;
            return true;
        }
        let mut ok = false;
        for k in 0..self.ord[level - 1].max(0) as usize {
            self.inc[level - 1] = k;
            ok = self.recursive_iteration(level + 1);
        }
        ok
    }
}

/// math_GaussSetIntegration: Gauss rule for a vector function of one variable.
#[derive(Clone, Debug)]
pub struct GaussSetIntegration {
    done: bool,
    val: Vector,
}

impl GaussSetIntegration {
    /// Standard_NotImplemented unless F has one variable and Order <= 61.
    pub fn new<F: FunctionSet + ?Sized>(f: &mut F, lower: &Vector, upper: &Vector, order: &IntegerVector) -> Result<Self> {
        let ne = f.nb_equations();
        let nv = f.nb_variables();
        let mut val = Vector::new(1, ne);
        let mut fv1 = Vector::new(1, ne);
        let mut fv2 = Vector::new(1, ne);
        let mut tval = Vector::new(1, nv);
        if nv != 1 || order.value(order.lower()) > gauss_points_max() {
            return Err(Error::NotImplemented);
        }
        let xdeb = lower.value(lower.lower());
        let xfin = upper.value(upper.lower());
        let ordre = order.value(order.lower());
        let mut gp = Vector::new(1, ordre);
        let mut gw = Vector::new(1, ordre);
        gauss_points(ordre, &mut gp);
        gauss_weights(ordre, &mut gw);
        let xm = 0.5 * (xdeb + xfin);
        let xr = 0.5 * (xfin - xdeb);
        let ind = ordre / 2;
        let ind1 = (ordre + 1) / 2;
        if ind1 > ind {
            tval[1] = xm;
            if !f.value(&tval, &mut val) {
                return Ok(GaussSetIntegration { done: false, val });
            }
            val.multiply(gw[ind1]);
        } else {
            val.init(0.0);
        }
        for i in 1..=ind {
            tval[1] = xm + xr * gp[i];
            if !f.value(&tval, &mut fv1) {
                return Ok(GaussSetIntegration { done: false, val });
            }
            tval[1] = xm - xr * gp[i];
            if !f.value(&tval, &mut fv2) {
                return Ok(GaussSetIntegration { done: false, val });
            }
            fv1.add(&fv2);
            fv1.multiply(gw[i]);
            val.add(&fv1);
        }
        val.multiply(xr);
        Ok(GaussSetIntegration { done: true, val })
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn value(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.val)
    }
}

/// math_KronrodSingleIntegration: Gauss-Kronrod rule, optionally adaptive (bisects the worst interval).
#[derive(Clone, Debug, Default)]
pub struct KronrodSingleIntegration {
    done: bool,
    value: f64,
    error_reached: f64,
    absolut_error: f64,
    nb_pnts_reached: i32,
    nb_iter_reached: i32,
}

impl KronrodSingleIntegration {
    /// math_KronrodSingleIntegration(F, Lower, Upper, NbPnts)
    pub fn new<F: Function + ?Sized>(f: &mut F, lower: f64, upper: f64, nb_pnts: i32) -> Self {
        let mut s = Self::default();
        s.perform(f, lower, upper, nb_pnts);
        s
    }
    /// math_KronrodSingleIntegration(F, Lower, Upper, NbPnts, Tolerance, MaxNbIter)
    pub fn with_tolerance<F: Function + ?Sized>(
        f: &mut F,
        lower: f64,
        upper: f64,
        nb_pnts: i32,
        tolerance: f64,
        max_nb_iter: i32,
    ) -> Self {
        let mut s = Self::default();
        s.perform_adaptive(f, lower, upper, nb_pnts, tolerance, max_nb_iter);
        s
    }
    fn tables(&mut self, nb_pnts: i32) -> Option<(Vector, Vector, Vector)> {
        self.nb_pnts_reached = if nb_pnts % 2 == 0 { nb_pnts + 1 } else { nb_pnts };
        let ng = self.nb_pnts_reached / 2;
        let mut kp = Vector::new(1, self.nb_pnts_reached);
        let mut kw = Vector::new(1, self.nb_pnts_reached);
        let mut gp = Vector::new(1, ng);
        let mut gw = Vector::new(1, ng);
        if !kronrod_points_and_weights(self.nb_pnts_reached, &mut kp, &mut kw)
            || !ordered_gauss_points_and_weights(ng, &mut gp, &mut gw)
        {
            return None;
        }
        Some((gw, kp, kw))
    }
    pub fn perform<F: Function + ?Sized>(&mut self, f: &mut F, lower: f64, upper: f64, nb_pnts: i32) {
        let ptol = 1.0e-9;
        self.nb_iter_reached = 0;
        if nb_pnts < 3 || upper - lower < ptol {
            self.done = false;
            return;
        }
        self.nb_pnts_reached = if nb_pnts % 2 == 0 { nb_pnts + 1 } else { nb_pnts };
        self.error_reached = f64::MAX;
        let Some((gw, kp, kw)) = self.tables(nb_pnts) else {
            self.done = false;
            return;
        };
        self.done = gk_rule(f, lower, upper, &gw, &kp, &kw, &mut self.value, &mut self.error_reached);
        if !self.done {
            return;
        }
        self.absolut_error = self.error_reached;
        self.nb_iter_reached += 1;
    }
    pub fn perform_adaptive<F: Function + ?Sized>(
        &mut self,
        f: &mut F,
        lower: f64,
        upper: f64,
        nb_pnts: i32,
        tolerance: f64,
        max_nb_iter: i32,
    ) {
        let min_vol = epsilon(1.);
        self.nb_iter_reached = 0;
        if nb_pnts < 3 || tolerance <= 0. {
            self.done = false;
            return;
        }
        let Some((gw, kp, kw)) = self.tables(nb_pnts) else {
            self.done = false;
            return;
        };
        self.done = gk_rule(f, lower, upper, &gw, &kp, &kw, &mut self.value, &mut self.error_reached);
        if !self.done {
            return;
        }
        let abs_val = self.value.abs();
        self.absolut_error = self.error_reached;
        if abs_val > min_vol {
            self.error_reached /= abs_val;
        }
        self.nb_iter_reached += 1;
        if self.error_reached <= tolerance || self.nb_iter_reached >= max_nb_iter {
            return;
        }
        let mut intervals = vec![lower, upper];
        let mut errors = vec![self.absolut_error];
        let mut values = vec![self.value];
        let mut count = 0;
        while self.error_reached > tolerance && self.nb_iter_reached < max_nb_iter {
            let nbints = intervals.len() - 1;
            let mut nint = 0usize;
            let mut maxerr = 0.;
            for i in 1..=nbints {
                if errors[i - 1] > maxerr {
                    maxerr = errors[i - 1];
                    nint = i;
                }
            }
            // OCCT would read out of range when every error is 0 (nint = 0); stop instead.
            if nint == 0 {
                return;
            }
            let a = intervals[nint - 1];
            let b = intervals[nint];
            let c = 0.5 * (a + b);
            let (mut v1, mut v2, mut e1, mut e2) = (0., 0., 0., 0.);
            self.done = gk_rule(f, a, c, &gw, &kp, &kw, &mut v1, &mut e1);
            if !self.done {
                return;
            }
            self.done = gk_rule(f, c, b, &gw, &kp, &kw, &mut v2, &mut e2);
            if !self.done {
                return;
            }
            self.nb_iter_reached += 1;
            let deltav = v1 + v2 - values[nint - 1];
            self.value += deltav;
            if deltav.abs() <= epsilon(self.value.abs()) {
                count += 1;
            }
            let deltae = e1 + e2 - errors[nint - 1];
            self.absolut_error += deltae;
            if self.absolut_error <= epsilon(self.value.abs()) {
                count += 1;
            }
            if self.value.abs() > min_vol {
                self.error_reached = self.absolut_error / self.value.abs();
            } else {
                self.error_reached = self.absolut_error;
            }
            if count > 50 {
                return;
            }
            intervals.insert(nint, c);
            errors[nint - 1] = e1;
            errors.insert(nint, e2);
            values[nint - 1] = v1;
            values.insert(nint, v2);
        }
    }
    /// GKRule(F, Lower, Upper, GaussP, GaussW, KronrodP, KronrodW, Value, Error): one Gauss-Kronrod estimate
    /// with its error. The Gauss points are not read (OCCT's signature keeps them).
    #[allow(clippy::too_many_arguments)]
    pub fn gk_rule<F: Function + ?Sized>(
        f: &mut F,
        lower: f64,
        upper: f64,
        _gauss_p: &Vector,
        gauss_w: &Vector,
        kronrod_p: &Vector,
        kronrod_w: &Vector,
        value: &mut f64,
        error: &mut f64,
    ) -> bool {
        gk_rule(f, lower, upper, gauss_w, kronrod_p, kronrod_w, value, error)
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn value(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.value)
    }
    pub fn error_reached(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.error_reached)
    }
    pub fn absolut_error(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.absolut_error)
    }
    pub fn order_reached(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.nb_pnts_reached)
    }
    pub fn nb_iter_reached(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.nb_iter_reached)
    }
}

/// GKRule: one Gauss-Kronrod estimate and its QUADPACK-style error on [lower, upper].
#[allow(clippy::too_many_arguments)]
fn gk_rule<F: Function + ?Sized>(
    f: &mut F,
    lower: f64,
    upper: f64,
    gw: &Vector,
    kp: &Vector,
    kw: &Vector,
    value: &mut f64,
    error: &mut f64,
) -> bool {
    let nk = kp.length();
    let np2 = (nk + 1) / 2;
    let mut f1 = [0.0f64; 64];
    let mut f2 = [0.0f64; 64];
    let mut f1v;
    let mut f2v;
    let (f1, f2): (&mut [f64], &mut [f64]) = if np2 as usize <= 64 {
        (&mut f1[..], &mut f2[..])
    } else {
        f1v = vec![0.0; np2 as usize];
        f2v = vec![0.0; np2 as usize];
        (&mut f1v[..], &mut f2v[..])
    };
    let xm = 0.5 * (upper + lower);
    let xr = 0.5 * (upper - lower);
    let mut gauss = 0.;
    *value = 0.;
    let (mut v1, mut v2) = (0.0, 0.0);
    let mut i = 2;
    while i < np2 {
        let dx = xr * kp.value(i);
        if !f.value(xm + dx, &mut v1) || !f.value(xm - dx, &mut v2) {
            return false;
        }
        f1[i as usize] = v1;
        f2[i as usize] = v2;
        gauss += (v1 + v2) * gw.value(i / 2);
        *value += (v1 + v2) * kw.value(i);
        i += 2;
    }
    if !f.value(xm, &mut v1) {
        return false;
    }
    let fc = v1;
    *value += v1 * kw.value(np2);
    if i == np2 {
        gauss += v1 * gw.value(np2 / 2);
    }
    let mut i = 1;
    while i < np2 {
        let dx = xr * kp.value(i);
        if !f.value(xm + dx, &mut v1) || !f.value(xm - dx, &mut v2) {
            return false;
        }
        f1[i as usize] = v1;
        f2[i as usize] = v2;
        *value += (v1 + v2) * kw.value(i);
        i += 2;
    }
    let mean = 0.5 * *value;
    let mut asc = (fc - mean).abs() * kw.value(np2);
    for i in 1..np2 {
        asc += kw.value(i) * ((f1[i as usize] - mean).abs() + (f2[i as usize] - mean).abs());
    }
    asc *= xr;
    *value *= xr;
    gauss *= xr;
    *error = (*value - gauss).abs();
    let mut scale = 1.;
    if asc != 0. && *error != 0. {
        scale = (200. * *error / asc).powf(1.5);
    }
    if scale < 1. {
        let m = asc * scale;
        *error = if m < *error { m } else { *error };
    }
    true
}
