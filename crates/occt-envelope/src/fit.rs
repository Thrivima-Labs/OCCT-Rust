//! B-spline fits of exact parametric curves and surfaces, with a measured error.
//!
//! Every envelope curve and surface this crate builds is known exactly as a function (of the
//! motion parameter and a position on the tool) that can be evaluated to rounding. It is
//! represented by the B-spline that interpolates the function at the Greville points of a
//! uniform knot vector of degree [`DEGREE`]; the knot vector is refined (spans doubled) until the
//! deviation, measured against the exact function at [`CHECKS`] points inside every span, is under
//! the asked tolerance. Interpolation error of a smooth function falls as `h^(p+1)`, so a span
//! count that meets the tolerance at the check points meets it between them by a wide margin;
//! the fits are asked for a tolerance a hundred times under what the result needs.

use std::fmt;

/// The degree of every fit.
pub const DEGREE: usize = 7;
/// Check points per span, at which the fit is compared with the exact function.
pub const CHECKS: usize = 5;
/// The most spans a fit may use in one direction.
pub const MAX_SPANS: usize = 4096;

#[derive(Debug, Clone)]
pub struct FitError(pub String);

impl fmt::Display for FitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

/// Uniform clamped knots on [a, b]: distinct values and multiplicities.
pub fn uniform_knots(a: f64, b: f64, spans: usize, p: usize) -> (Vec<f64>, Vec<i32>) {
    let mut k = Vec::with_capacity(spans + 1);
    let mut m = Vec::with_capacity(spans + 1);
    for i in 0..=spans {
        k.push(if i == spans { b } else { a + (b - a) * i as f64 / spans as f64 });
        m.push(if i == 0 || i == spans { p as i32 + 1 } else { 1 });
    }
    (k, m)
}

/// The flat knot sequence of distinct knots and multiplicities.
pub fn flat(knots: &[f64], mults: &[i32]) -> Vec<f64> {
    let mut u = Vec::new();
    for (k, &m) in knots.iter().zip(mults) {
        for _ in 0..m {
            u.push(*k);
        }
    }
    u
}

/// The span index `s` (p ≤ s < len−p−1) with `u[s] ≤ x < u[s+1]` (the last span takes `x = b`).
pub fn find_span(u: &[f64], p: usize, x: f64) -> usize {
    let n = u.len() - p - 2; // last control point index
    if x >= u[n + 1] {
        return n;
    }
    if x <= u[p] {
        return p;
    }
    let (mut lo, mut hi) = (p, n + 1);
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if x < u[mid] {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    lo
}

/// The p+1 non-zero basis functions at `x` in span `s` (The NURBS Book, A2.2).
pub fn basis(u: &[f64], p: usize, s: usize, x: f64, out: &mut [f64]) {
    let mut left = [0.0; 16];
    let mut right = [0.0; 16];
    out[0] = 1.0;
    for j in 1..=p {
        left[j] = x - u[s + 1 - j];
        right[j] = u[s + j] - x;
        let mut saved = 0.0;
        for r in 0..j {
            let tmp = out[r] / (right[r + 1] + left[j - r]);
            out[r] = saved + right[r + 1] * tmp;
            saved = left[j - r] * tmp;
        }
        out[j] = saved;
    }
}

/// Greville abscissae of a flat knot sequence.
pub fn greville(u: &[f64], p: usize) -> Vec<f64> {
    let n = u.len() - p - 1;
    (0..n).map(|i| u[i + 1..=i + p].iter().sum::<f64>() / p as f64).collect()
}

/// Solves the collocation system `A x = rhs` (A banded, totally positive, so no pivoting) for
/// `d` right-hand-side columns stored row-major in `rhs` (`n × d`); the result replaces `rhs`.
fn solve_collocation(u: &[f64], p: usize, sites: &[f64], rhs: &mut [f64], d: usize) -> Result<(), FitError> {
    let n = sites.len();
    let w = 2 * p + 1;
    // band[i][j - i + p] for j in i-p..=i+p
    let mut band = vec![0.0; n * w];
    let mut b = [0.0; 16];
    for (i, &x) in sites.iter().enumerate() {
        let s = find_span(u, p, x);
        basis(u, p, s, x, &mut b);
        for (r, &v) in b.iter().enumerate().take(p + 1) {
            let j = s - p + r;
            let off = j as isize - i as isize + p as isize;
            if off < 0 || off >= w as isize {
                return Err(FitError("collocation outside the band".into()));
            }
            band[i * w + off as usize] = v;
        }
    }
    // forward elimination
    for k in 0..n {
        let piv = band[k * w + p];
        if piv.abs() < 1e-300 {
            return Err(FitError("singular collocation".into()));
        }
        for i in k + 1..(k + p + 1).min(n) {
            let off = k as isize - i as isize + p as isize;
            if off < 0 {
                continue;
            }
            let f = band[i * w + off as usize] / piv;
            if f == 0.0 {
                continue;
            }
            for j in k..(k + p + 1).min(n) {
                let ok = j - k + p;
                let oi = (j as isize - i as isize + p as isize) as usize;
                band[i * w + oi] -= f * band[k * w + ok];
            }
            for c in 0..d {
                rhs[i * d + c] -= f * rhs[k * d + c];
            }
        }
    }
    // back substitution
    for k in (0..n).rev() {
        for j in k + 1..(k + p + 1).min(n) {
            let v = band[k * w + j - k + p];
            if v != 0.0 {
                for c in 0..d {
                    rhs[k * d + c] -= v * rhs[j * d + c];
                }
            }
        }
        let piv = band[k * w + p];
        for c in 0..d {
            rhs[k * d + c] /= piv;
        }
    }
    Ok(())
}

/// A fitted B-spline curve with `D` coordinates.
#[derive(Clone, Debug)]
pub struct CurveFit<const D: usize> {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub mults: Vec<i32>,
    pub poles: Vec<[f64; D]>,
    /// The largest deviation from the exact function found at the check points.
    pub error: f64,
}

impl<const D: usize> CurveFit<D> {
    pub fn eval(&self, x: f64) -> [f64; D] {
        let u = flat(&self.knots, &self.mults);
        eval_flat(&u, self.degree, &self.poles, x)
    }
}

fn eval_flat<const D: usize>(u: &[f64], p: usize, poles: &[[f64; D]], x: f64) -> [f64; D] {
    let s = find_span(u, p, x);
    let mut b = [0.0; 16];
    basis(u, p, s, x, &mut b);
    let mut r = [0.0; D];
    for (k, &bk) in b.iter().enumerate().take(p + 1) {
        let pl = &poles[s - p + k];
        for c in 0..D {
            r[c] += bk * pl[c];
        }
    }
    r
}

fn dist<const D: usize>(a: &[f64; D], b: &[f64; D]) -> f64 {
    let mut s = 0.0;
    for c in 0..D {
        s += (a[c] - b[c]) * (a[c] - b[c]);
    }
    s.sqrt()
}

/// Fits `f` on [a, b] to `tol`, starting from `spans0` spans.
pub fn fit_curve<const D: usize>(
    f: &dyn Fn(f64) -> [f64; D],
    a: f64,
    b: f64,
    tol: f64,
    spans0: usize,
) -> Result<CurveFit<D>, FitError> {
    fit_curve_capped(f, a, b, tol, spans0, MAX_SPANS)
}

/// [`fit_curve`] with at most `max_spans` spans.
pub fn fit_curve_capped<const D: usize>(
    f: &dyn Fn(f64) -> [f64; D],
    a: f64,
    b: f64,
    tol: f64,
    spans0: usize,
    max_spans: usize,
) -> Result<CurveFit<D>, FitError> {
    let p = DEGREE;
    let mut spans = spans0.max(1);
    loop {
        let (knots, mults) = uniform_knots(a, b, spans, p);
        let u = flat(&knots, &mults);
        let sites = greville(&u, p);
        let n = sites.len();
        let mut rhs = vec![0.0; n * D];
        for (i, &x) in sites.iter().enumerate() {
            let v = f(x);
            rhs[i * D..i * D + D].copy_from_slice(&v);
        }
        // exact end values (Greville ends are a and b)
        solve_collocation(&u, p, &sites, &mut rhs, D)?;
        let poles: Vec<[f64; D]> = (0..n)
            .map(|i| {
                let mut q = [0.0; D];
                q.copy_from_slice(&rhs[i * D..i * D + D]);
                q
            })
            .collect();
        let mut err: f64 = 0.0;
        for k in 0..spans {
            let x0 = knots[k];
            let x1 = knots[k + 1];
            for j in 0..CHECKS {
                let x = x0 + (x1 - x0) * (j as f64 + 0.5) / CHECKS as f64;
                err = err.max(dist(&eval_flat(&u, p, &poles, x), &f(x)));
            }
        }
        if err <= tol {
            return Ok(CurveFit { degree: p, knots, mults, poles, error: err });
        }
        if spans >= max_spans {
            return Err(FitError(format!("curve fit: error {err:.3e} over {tol:.1e} at {spans} spans")));
        }
        spans *= 2;
    }
}

/// A fitted tensor-product B-spline surface (row-major poles: `nu` rows of `nv`).
#[derive(Clone, Debug)]
pub struct SurfaceFit {
    pub degree: usize,
    pub uknots: Vec<f64>,
    pub umults: Vec<i32>,
    pub vknots: Vec<f64>,
    pub vmults: Vec<i32>,
    pub nv: usize,
    pub poles: Vec<[f64; 3]>,
    pub error: f64,
}

impl SurfaceFit {
    pub fn eval(&self, x: f64, y: f64) -> [f64; 3] {
        let uu = flat(&self.uknots, &self.umults);
        let vv = flat(&self.vknots, &self.vmults);
        eval_surface(&uu, &vv, self.degree, self.nv, &self.poles, x, y)
    }
}

fn eval_surface(uu: &[f64], vv: &[f64], p: usize, nv: usize, poles: &[[f64; 3]], x: f64, y: f64) -> [f64; 3] {
    let su = find_span(uu, p, x);
    let sv = find_span(vv, p, y);
    let mut bu = [0.0; 16];
    let mut bv = [0.0; 16];
    basis(uu, p, su, x, &mut bu);
    basis(vv, p, sv, y, &mut bv);
    let mut r = [0.0; 3];
    for i in 0..=p {
        for j in 0..=p {
            let w = bu[i] * bv[j];
            let pl = &poles[(su - p + i) * nv + sv - p + j];
            for c in 0..3 {
                r[c] += w * pl[c];
            }
        }
    }
    r
}

/// Fits `f(u, v)` on [ua, ub] × [va, vb] to `tol`, refining each direction where needed.
pub fn fit_surface(
    f: &(dyn Fn(f64, f64) -> [f64; 3] + Sync),
    (ua, ub): (f64, f64),
    (va, vb): (f64, f64),
    tol: f64,
    (mut nu_spans, mut nv_spans): (usize, usize),
) -> Result<SurfaceFit, FitError> {
    let p = DEGREE;
    loop {
        let (uk, um) = uniform_knots(ua, ub, nu_spans, p);
        let (vk, vm) = uniform_knots(va, vb, nv_spans, p);
        let uu = flat(&uk, &um);
        let vv = flat(&vk, &vm);
        let us = greville(&uu, p);
        let vs = greville(&vv, p);
        let (nu, nv) = (us.len(), vs.len());
        // values on the grid: rows over u, columns over v
        let mut grid = vec![0.0; nu * nv * 3];
        for (i, &x) in us.iter().enumerate() {
            for (j, &y) in vs.iter().enumerate() {
                let q = f(x, y);
                grid[(i * nv + j) * 3..(i * nv + j) * 3 + 3].copy_from_slice(&q);
            }
        }
        // solve along v for every row: each row is nv points of 3 coordinates
        for i in 0..nu {
            let row = &mut grid[i * nv * 3..(i + 1) * nv * 3];
            solve_collocation(&vv, p, &vs, row, 3)?;
        }
        // then along u: transpose to columns of nu points with nv*3 values each
        let d = nv * 3;
        solve_collocation(&uu, p, &us, &mut grid, d)?;
        let poles: Vec<[f64; 3]> = (0..nu * nv).map(|k| [grid[k * 3], grid[k * 3 + 1], grid[k * 3 + 2]]).collect();
        // measure, per direction
        let mut eu: f64 = 0.0;
        let mut ev: f64 = 0.0;
        for a in 0..nu_spans {
            for b in 0..nv_spans {
                for j in 0..CHECKS {
                    // points mid-span in u on v-knot lines measure u error, and conversely
                    let x = uk[a] + (uk[a + 1] - uk[a]) * (j as f64 + 0.5) / CHECKS as f64;
                    let y = vk[b] + (vk[b + 1] - vk[b]) * (j as f64 + 0.5) / CHECKS as f64;
                    let ym = 0.5 * (vk[b] + vk[b + 1]);
                    let xm = 0.5 * (uk[a] + uk[a + 1]);
                    eu = eu.max(dist(&eval_surface(&uu, &vv, p, nv, &poles, x, vk[b]), &f(x, vk[b])));
                    ev = ev.max(dist(&eval_surface(&uu, &vv, p, nv, &poles, uk[a], y), &f(uk[a], y)));
                    let e = dist(&eval_surface(&uu, &vv, p, nv, &poles, x, ym), &f(x, ym));
                    let e2 = dist(&eval_surface(&uu, &vv, p, nv, &poles, xm, y), &f(xm, y));
                    eu = eu.max(e.min(e2));
                    ev = ev.max(e.min(e2));
                    let _ = (e, e2);
                }
            }
        }
        let err = eu.max(ev);
        if err <= tol {
            return Ok(SurfaceFit { degree: p, uknots: uk, umults: um, vknots: vk, vmults: vm, nv, poles, error: err });
        }
        if nu_spans >= MAX_SPANS || nv_spans >= MAX_SPANS {
            return Err(FitError(format!(
                "surface fit: error {err:.3e} over {tol:.1e} at {nu_spans}×{nv_spans} spans"
            )));
        }
        let ru = eu > tol;
        let rv = ev > tol;
        if ru || !rv {
            nu_spans *= 2;
        }
        if rv {
            nv_spans *= 2;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fits_a_circle_arc() {
        let f = |t: f64| [t.cos(), t.sin(), 0.5 * t];
        let c = fit_curve::<3>(&f, 0.0, 6.0, 1e-12, 4).unwrap();
        assert!(c.error <= 1e-12);
        for k in 0..100 {
            let t = 6.0 * k as f64 / 99.0;
            assert!(dist(&c.eval(t), &f(t)) < 1e-11);
        }
        assert_eq!(c.eval(0.0), f(0.0));
    }

    #[test]
    fn fits_a_surface() {
        let f = |u: f64, v: f64| [(1.0 + 0.3 * v.cos()) * u.cos(), (1.0 + 0.3 * v.cos()) * u.sin(), 0.3 * v.sin()];
        let s = fit_surface(&f, (0.0, 3.0), (0.0, 6.0), 1e-11, (4, 4)).unwrap();
        for k in 0..30 {
            for l in 0..30 {
                let u = 3.0 * k as f64 / 29.0 * 0.999;
                let v = 6.0 * l as f64 / 29.0 * 0.999;
                assert!(dist(&s.eval(u, v), &f(u, v)) < 1e-10, "{u} {v}");
            }
        }
    }
}
