//! B-spline fits of exact parametric curves and surfaces, with a measured error.
//!
//! Every envelope curve and surface this crate builds is known exactly as a function (of the
//! motion parameter and a position on the tool) that can be evaluated to rounding. It is
//! represented by the B-spline that interpolates the function at the Greville points of a knot
//! vector of degree [`DEGREE`]; the knot vector is refined where the fit misses (the failing spans
//! and their neighbours are split, neighbouring spans kept within a factor of two of each other)
//! until the deviation, measured against the exact function at [`CHECKS`] points inside every
//! span, is under the asked tolerance. Interpolation error of a smooth function falls as `h^(p+1)`, so a span
//! count that meets the tolerance at the check points meets it between them by a wide margin;
//! the fits are asked for a tolerance a hundred times under what the result needs.

use std::collections::HashMap;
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
    fit_curve_metric(f, a, b, tol, spans0, max_spans, &|x, y| dist(x, y))
}

/// [`fit_curve_capped`] with the error between the fit and the function measured by `metric`
/// (a pcurve's error is what it costs in space on its surface, not its distance in the
/// parameter plane: next to a surface's singular point the parameters that place a point to
/// rounding in space are only known to far less along the singular direction).
pub fn fit_curve_metric<const D: usize>(
    f: &dyn Fn(f64) -> [f64; D],
    a: f64,
    b: f64,
    tol: f64,
    spans0: usize,
    max_spans: usize,
    metric: &dyn Fn(&[f64; D], &[f64; D]) -> f64,
) -> Result<CurveFit<D>, FitError> {
    let p = DEGREE;
    // breakpoints, refined where the checks fail (a curve hard to follow near one end, as by a
    // crossing's degenerate end, is not refined everywhere)
    let (mut knots, _) = uniform_knots(a, b, spans0.max(1), p);
    loop {
        let spans = knots.len() - 1;
        let mults: Vec<i32> = (0..=spans).map(|i| if i == 0 || i == spans { p as i32 + 1 } else { 1 }).collect();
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
        let errs: Vec<f64> = (0..spans)
            .map(|k| {
                let (x0, x1) = (knots[k], knots[k + 1]);
                (0..CHECKS)
                    .map(|j| {
                        let x = x0 + (x1 - x0) * (j as f64 + 0.5) / CHECKS as f64;
                        metric(&eval_flat(&u, p, &poles, x), &f(x))
                    })
                    .fold(0.0, f64::max)
            })
            .collect();
        let err = errs.iter().copied().fold(0.0, f64::max);
        if err <= tol {
            return Ok(CurveFit { degree: p, knots, mults, poles, error: err });
        }
        if spans >= max_spans {
            let worst = (0..spans).max_by(|&i, &j| errs[i].total_cmp(&errs[j])).unwrap_or(0);
            return Err(FitError(format!(
                "curve fit: error {err:.3e} over {tol:.1e} at {spans} spans (worst at {:.6} of [{a}, {b}])",
                0.5 * (knots[worst] + knots[worst + 1])
            )));
        }
        // split the failing spans and their neighbours (a span's neighbours stay within a
        // factor of two of it, which keeps the collocation well conditioned)
        let mut split = vec![false; spans];
        for k in 0..spans {
            if errs[k] > tol {
                for j in k.saturating_sub(1)..(k + 2).min(spans) {
                    split[j] = true;
                }
            }
        }
        loop {
            let lens: Vec<f64> = (0..spans).map(|k| (knots[k + 1] - knots[k]) * if split[k] { 0.5 } else { 1.0 }).collect();
            let mut changed = false;
            for k in 0..spans {
                if split[k] {
                    continue;
                }
                let lk = lens[k];
                if (k > 0 && lk > 2.0 * lens[k - 1] * 1.000001) || (k + 1 < spans && lk > 2.0 * lens[k + 1] * 1.000001) {
                    split[k] = true;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        let mut next = Vec::with_capacity(knots.len() * 2);
        for k in 0..spans {
            next.push(knots[k]);
            if split[k] {
                next.push(0.5 * (knots[k] + knots[k + 1]));
            }
        }
        next.push(b);
        knots = next;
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
    // start from the spans curve fits along a few parameter lines need (cheap), so that the
    // surface is usually fitted once
    for k in 0..3 {
        let y = va + (vb - va) * k as f64 / 2.0;
        if let Ok(c) = fit_curve::<3>(&|x| f(x, y), ua, ub, 0.5 * tol, 4) {
            nu_spans = nu_spans.max(c.knots.len() - 1);
        }
        let x = ua + (ub - ua) * k as f64 / 2.0;
        if let Ok(c) = fit_curve::<3>(&|y| f(x, y), va, vb, 0.5 * tol, 4) {
            nv_spans = nv_spans.max(c.knots.len() - 1);
        }
    }
    loop {
        let (uk, um) = uniform_knots(ua, ub, nu_spans, p);
        let (vk, vm) = uniform_knots(va, vb, nv_spans, p);
        let uu = flat(&uk, &um);
        let vv = flat(&vk, &vm);
        let us = greville(&uu, p);
        let vs = greville(&vv, p);
        let (nu, nv) = (us.len(), vs.len());
        // values on the grid (rows over u, columns over v), each row solved along v
        let mut rows: Vec<usize> = (0..nu).collect();
        let solved: Vec<Result<Vec<f64>, FitError>> = occt_parallel::map_mut(
            true,
            false,
            &mut rows,
            &mut (),
            || (),
            |_, i, _| {
                let mut row = vec![0.0; nv * 3];
                for (j, &y) in vs.iter().enumerate() {
                    row[j * 3..j * 3 + 3].copy_from_slice(&f(us[i], y));
                }
                solve_collocation(&vv, p, &vs, &mut row, 3)?;
                Ok(row)
            },
        );
        let mut grid = Vec::with_capacity(nu * nv * 3);
        for r in solved {
            grid.extend(r?);
        }
        // then along u: columns of nu points with nv*3 values each
        let d = nv * 3;
        solve_collocation(&uu, p, &us, &mut grid, d)?;
        let poles: Vec<[f64; 3]> = (0..nu * nv).map(|k| [grid[k * 3], grid[k * 3 + 1], grid[k * 3 + 2]]).collect();
        // measure, per direction: points inside u spans on v-knot lines measure the u error,
        // and conversely; span centres both
        let mut spans: Vec<usize> = (0..nu_spans).collect();
        let errs: Vec<(f64, f64)> = occt_parallel::map_mut(
            true,
            false,
            &mut spans,
            &mut (),
            || (),
            |_, a, _| {
                let mut eu: f64 = 0.0;
                let mut ev: f64 = 0.0;
                let xm = 0.5 * (uk[a] + uk[a + 1]);
                for b in 0..nv_spans {
                    let ym = 0.5 * (vk[b] + vk[b + 1]);
                    for j in 0..CHECKS {
                        let x = uk[a] + (uk[a + 1] - uk[a]) * (j as f64 + 0.5) / CHECKS as f64;
                        let y = vk[b] + (vk[b + 1] - vk[b]) * (j as f64 + 0.5) / CHECKS as f64;
                        eu = eu.max(dist(&eval_surface(&uu, &vv, p, nv, &poles, x, vk[b]), &f(x, vk[b])));
                        ev = ev.max(dist(&eval_surface(&uu, &vv, p, nv, &poles, uk[a], y), &f(uk[a], y)));
                    }
                    let e = dist(&eval_surface(&uu, &vv, p, nv, &poles, xm, ym), &f(xm, ym));
                    eu = eu.max(e);
                    ev = ev.max(e);
                }
                (eu, ev)
            },
        );
        let eu = errs.iter().map(|e| e.0).fold(0.0, f64::max);
        let ev = errs.iter().map(|e| e.1).fold(0.0, f64::max);
        let err = eu.max(ev);
        if err <= tol {
            return Ok(SurfaceFit { degree: p, uknots: uk, umults: um, vknots: vk, vmults: vm, nv, poles, error: err });
        }
        if nu_spans >= MAX_SPANS || nv_spans >= MAX_SPANS {
            return Err(FitError(format!(
                "surface fit: error {err:.3e} over {tol:.1e} at {nu_spans}×{nv_spans} spans"
            )));
        }
        // the centre error belongs to both directions: refine the one that also fails on its
        // own lines, or both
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

/// Splits the spans marked in `split` and, to keep each span within a factor of two of its
/// neighbours, theirs.
fn refine(knots: &[f64], mut split: Vec<bool>) -> Vec<f64> {
    let spans = knots.len() - 1;
    loop {
        let lens: Vec<f64> = (0..spans).map(|k| (knots[k + 1] - knots[k]) * if split[k] { 0.5 } else { 1.0 }).collect();
        let mut changed = false;
        for k in 0..spans {
            if split[k] {
                continue;
            }
            let lk = lens[k];
            if (k > 0 && lk > 2.0 * lens[k - 1] * 1.000001) || (k + 1 < spans && lk > 2.0 * lens[k + 1] * 1.000001) {
                split[k] = true;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let mut next = Vec::with_capacity(knots.len() * 2);
    for k in 0..spans {
        next.push(knots[k]);
        if split[k] {
            next.push(0.5 * (knots[k] + knots[k + 1]));
        }
    }
    next.push(knots[spans]);
    next
}

/// Fits `f(u, v)` over the box with breakpoints refined only where the function needs them: they
/// start as the union of what curve fits along five lines each way need (from eight uniform
/// spans, refined span by span), and the surface's own failing spans are split from there
/// ([`fit_surface_graded`]). A uniform grid refined by doubling (as [`fit_surface`]) pays for one
/// hard place across the whole box, in both directions.
pub fn fit_surface_local(f: &(dyn Fn(f64, f64) -> [f64; 3] + Sync), (ua, ub): (f64, f64), (va, vb): (f64, f64), tol: f64) -> Result<SurfaceFit, FitError> {
    fit_surface_local_on(f, (ua, ub), (va, vb), tol, None)
}

/// [`fit_surface_local`] held to `tol` only on the cells of its grid that meet `region` (and
/// their neighbours): a trimmed face's surface is used only inside the face, and its box may
/// hold, in a corner the trimming cut away, a place where the sheet's parametrisation is pinched
/// (next to a point where the spine's swept surface is nearly singular, the offset sheet sweeps
/// a strip of the tube round it over a hundredth of the parameter box) that the face never
/// reaches.
pub fn fit_surface_local_on(
    f: &(dyn Fn(f64, f64) -> [f64; 3] + Sync),
    (ua, ub): (f64, f64),
    (va, vb): (f64, f64),
    tol: f64,
    region: Option<&Region>,
) -> Result<SurfaceFit, FitError> {
    let merge = |mut ks: Vec<f64>, a: f64, b: f64| {
        ks.sort_by(|x, y| x.total_cmp(y));
        ks.dedup_by(|x, y| (*x - *y).abs() <= 1e-12 * (b - a));
        ks
    };
    let (mut uk, _) = uniform_knots(ua, ub, 8, 1);
    let (mut vk, _) = uniform_knots(va, vb, 8, 1);
    for k in 0..5 {
        let y = va + (vb - va) * k as f64 / 4.0;
        if let Ok(c) = fit_curve::<3>(&|x| f(x, y), ua, ub, 0.5 * tol, 8) {
            uk.extend(c.knots);
        }
        let x = ua + (ub - ua) * k as f64 / 4.0;
        if let Ok(c) = fit_curve::<3>(&|y| f(x, y), va, vb, 0.5 * tol, 8) {
            vk.extend(c.knots);
        }
    }
    fit_surface_graded_on(f, merge(uk, ua, ub), merge(vk, va, vb), tol, region)
}

/// A trimmed face's region in its parameter plane: its loops as closed polylines (dense enough
/// that the face's boundary lies within the fit's tolerance of them in space, which the edge
/// tolerances measure anyway).
pub struct Region {
    pub loops: Vec<Vec<[f64; 2]>>,
}

impl Region {
    /// Which cells of the grid `uk × vk` meet the region, row-major by u span: those a boundary
    /// segment's box touches and those whose centre is inside (even–odd over all loops), and
    /// their neighbours.
    pub fn cells(&self, uk: &[f64], vk: &[f64]) -> Vec<bool> {
        let (nu, nv) = (uk.len() - 1, vk.len() - 1);
        let mut m = vec![false; nu * nv];
        // the span holding x (clamped)
        let span = |ks: &[f64], x: f64| -> usize {
            let n = ks.len() - 1;
            match ks.binary_search_by(|k| k.total_cmp(&x)) {
                Ok(i) => i.min(n - 1),
                Err(i) => i.saturating_sub(1).min(n - 1),
            }
        };
        for lp in &self.loops {
            for k in 0..lp.len() {
                let (p, q) = (lp[k], lp[(k + 1) % lp.len()]);
                let (a0, a1) = (span(uk, p[0].min(q[0])), span(uk, p[0].max(q[0])));
                let (b0, b1) = (span(vk, p[1].min(q[1])), span(vk, p[1].max(q[1])));
                for a in a0..=a1 {
                    for b in b0..=b1 {
                        m[a * nv + b] = true;
                    }
                }
            }
        }
        for b in 0..nv {
            let y = 0.5 * (vk[b] + vk[b + 1]);
            let mut xs: Vec<f64> = Vec::new();
            for lp in &self.loops {
                for k in 0..lp.len() {
                    let (p, q) = (lp[k], lp[(k + 1) % lp.len()]);
                    if (p[1] <= y) != (q[1] <= y) {
                        xs.push(p[0] + (y - p[1]) / (q[1] - p[1]) * (q[0] - p[0]));
                    }
                }
            }
            xs.sort_by(|x, y| x.total_cmp(y));
            for a in 0..nu {
                let x = 0.5 * (uk[a] + uk[a + 1]);
                if xs.iter().filter(|&&c| c < x).count() % 2 == 1 {
                    m[a * nv + b] = true;
                }
            }
        }
        let mut g = m.clone();
        for a in 0..nu {
            for b in 0..nv {
                if m[a * nv + b] {
                    for (da, db) in [(-1i64, 0i64), (1, 0), (0, -1), (0, 1), (-1, -1), (-1, 1), (1, -1), (1, 1)] {
                        let (x, y) = (a as i64 + da, b as i64 + db);
                        if x >= 0 && y >= 0 && (x as usize) < nu && (y as usize) < nv {
                            g[x as usize * nv + y as usize] = true;
                        }
                    }
                }
            }
        }
        g
    }
}

/// Breakpoints on [a, b] graded towards `at` (one of the ends or a point inside): `base` uniform
/// spans, and spans halving towards `at` down to `finest` of the range, each within a factor of
/// two of its neighbours.
pub fn graded_knots(a: f64, b: f64, base: usize, at: f64, finest: f64) -> Vec<f64> {
    let (mut knots, _) = uniform_knots(a, b, base.max(1), 1);
    let len = b - a;
    loop {
        let spans = knots.len() - 1;
        let split: Vec<bool> = (0..spans)
            .map(|k| {
                let (x0, x1) = (knots[k], knots[k + 1]);
                x1 - x0 > finest * len && x0 - 1e-15 * len <= at && at <= x1 + 1e-15 * len
            })
            .collect();
        if !split.iter().any(|&x| x) {
            return knots;
        }
        knots = refine(&knots, split);
    }
}

/// Fits `f(u, v)` over the tensor grid of breakpoints `uk × vk` (refined in each direction where
/// the checks fail, span by span, as [`fit_curve_capped`] refines a curve), to `tol`.
///
/// For a surface smooth but at a point or along a line of its box, where a uniform grid would
/// need a step everywhere as fine as the worst place asks: the knots start graded towards the
/// singular place ([`graded_knots`]) and the failing spans are split where they fail.
pub fn fit_surface_graded(f: &(dyn Fn(f64, f64) -> [f64; 3] + Sync), uk: Vec<f64>, vk: Vec<f64>, tol: f64) -> Result<SurfaceFit, FitError> {
    fit_surface_graded_on(f, uk, vk, tol, None)
}

/// [`fit_surface_graded`] held to `tol` only on the cells that meet `region` (see
/// [`fit_surface_local_on`]); the error it returns is the largest on those cells.
pub fn fit_surface_graded_on(
    f: &(dyn Fn(f64, f64) -> [f64; 3] + Sync),
    mut uk: Vec<f64>,
    mut vk: Vec<f64>,
    tol: f64,
    region: Option<&Region>,
) -> Result<SurfaceFit, FitError> {
    let p = DEGREE;
    // a value that cannot be had fails its check
    let fin = |x: f64| if x.is_finite() { x } else { f64::INFINITY };
    // the function's values by their exact arguments: refinement leaves most spans as they
    // were, and their check points with them (the function may be costly: a Newton solve)
    let cache: std::sync::RwLock<HashMap<(u64, u64), [f64; 3]>> = std::sync::RwLock::new(HashMap::new());
    let f = |x: f64, y: f64| -> [f64; 3] {
        let key = (x.to_bits(), y.to_bits());
        if let Some(v) = cache.read().ok().and_then(|c| c.get(&key).copied()) {
            return v;
        }
        let v = f(x, y);
        if let Ok(mut c) = cache.write() {
            c.insert(key, v);
        }
        v
    };
    for _ in 0..40 {
        let (nu_spans, nv_spans) = (uk.len() - 1, vk.len() - 1);
        if nu_spans > MAX_SPANS || nv_spans > MAX_SPANS {
            break;
        }
        let um: Vec<i32> = (0..=nu_spans).map(|i| if i == 0 || i == nu_spans { p as i32 + 1 } else { 1 }).collect();
        let vm: Vec<i32> = (0..=nv_spans).map(|i| if i == 0 || i == nv_spans { p as i32 + 1 } else { 1 }).collect();
        let uu = flat(&uk, &um);
        let vv = flat(&vk, &vm);
        let us = greville(&uu, p);
        let vs = greville(&vv, p);
        let (nu, nv) = (us.len(), vs.len());
        let mut rows: Vec<usize> = (0..nu).collect();
        let solved: Vec<Result<Vec<f64>, FitError>> = occt_parallel::map_mut(
            true,
            false,
            &mut rows,
            &mut (),
            || (),
            |_, i, _| {
                let mut row = vec![0.0; nv * 3];
                for (j, &y) in vs.iter().enumerate() {
                    row[j * 3..j * 3 + 3].copy_from_slice(&f(us[i], y));
                }
                solve_collocation(&vv, p, &vs, &mut row, 3)?;
                Ok(row)
            },
        );
        let mut grid = Vec::with_capacity(nu * nv * 3);
        for r in solved {
            grid.extend(r?);
        }
        if grid.iter().any(|x| !x.is_finite()) {
            return Err(FitError("graded surface fit: the function cannot be evaluated everywhere in its box".into()));
        }
        let d = nv * 3;
        solve_collocation(&uu, p, &us, &mut grid, d)?;
        let poles: Vec<[f64; 3]> = (0..nu * nv).map(|k| [grid[k * 3], grid[k * 3 + 1], grid[k * 3 + 2]]).collect();
        // per cell: the error inside its u span on its v lines, inside its v span on its u
        // lines, and at its centre
        let mut spans: Vec<usize> = (0..nu_spans).collect();
        let errs: Vec<Vec<(f64, f64, f64)>> = occt_parallel::map_mut(
            true,
            false,
            &mut spans,
            &mut (),
            || (),
            |_, a, _| {
                let xm = 0.5 * (uk[a] + uk[a + 1]);
                (0..nv_spans)
                    .map(|b| {
                        let (mut eu, mut ev): (f64, f64) = (0.0, 0.0);
                        let ym = 0.5 * (vk[b] + vk[b + 1]);
                        for j in 0..CHECKS {
                            let x = uk[a] + (uk[a + 1] - uk[a]) * (j as f64 + 0.5) / CHECKS as f64;
                            let y = vk[b] + (vk[b + 1] - vk[b]) * (j as f64 + 0.5) / CHECKS as f64;
                            for yl in [vk[b], vk[b + 1]] {
                                eu = eu.max(fin(dist(&eval_surface(&uu, &vv, p, nv, &poles, x, yl), &f(x, yl))));
                            }
                            for xl in [uk[a], uk[a + 1]] {
                                ev = ev.max(fin(dist(&eval_surface(&uu, &vv, p, nv, &poles, xl, y), &f(xl, y))));
                            }
                        }
                        let e = fin(dist(&eval_surface(&uu, &vv, p, nv, &poles, xm, ym), &f(xm, ym)));
                        (eu, ev, e)
                    })
                    .collect()
            },
        );
        let mut err: f64 = 0.0;
        let mut su = vec![false; nu_spans];
        let mut sv = vec![false; nv_spans];
        let needed = region.map(|r| r.cells(&uk, &vk));
        for a in 0..nu_spans {
            for b in 0..nv_spans {
                if needed.as_ref().is_some_and(|m| !m[a * nv_spans + b]) {
                    continue;
                }
                let (eu, ev, e) = errs[a][b];
                err = err.max(eu).max(ev).max(e);
                if eu > tol {
                    su[a] = true;
                }
                if ev > tol {
                    sv[b] = true;
                }
                if e > tol && eu <= tol && ev <= tol {
                    su[a] = true;
                    sv[b] = true;
                }
            }
        }
        if err <= tol {
            return Ok(SurfaceFit { degree: p, uknots: uk, umults: um, vknots: vk, vmults: vm, nv, poles, error: err });
        }
        // neighbours of failing spans too
        let grow = |s: &[bool]| -> Vec<bool> { (0..s.len()).map(|k| s[k] || (k > 0 && s[k - 1]) || (k + 1 < s.len() && s[k + 1])).collect() };
        if su.iter().any(|&x| x) {
            uk = refine(&uk, grow(&su));
        }
        if sv.iter().any(|&x| x) {
            vk = refine(&vk, grow(&sv));
        }
    }
    Err(FitError(format!("graded surface fit: over {tol:.1e} at {}×{} spans", uk.len() - 1, vk.len() - 1)))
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
    fn fits_a_surface_with_a_singular_point() {
        // z = |(x, y)|^(4/3) has unbounded curvature at the origin, a corner of the box
        let f = |x: f64, y: f64| [x, y, (x * x + y * y).powf(2.0 / 3.0)];
        let uk = graded_knots(0.0, 1.0, 4, 0.0, 1e-9);
        let vk = graded_knots(0.0, 1.0, 4, 0.0, 1e-9);
        let s = fit_surface_graded(&f, uk, vk, 1e-11).unwrap();
        assert!(s.error <= 1e-11);
        for k in 0..40 {
            for l in 0..40 {
                let x = (k as f64 / 39.0).powi(4);
                let y = (l as f64 / 39.0).powi(3);
                assert!(dist(&s.eval(x, y), &f(x, y)) < 1e-10, "{x} {y}");
            }
        }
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

    #[test]
    fn fits_a_surface_restricted_to_a_region_ignoring_an_outside_spike() {
        // a sharp Gaussian spike in the corner (0.95, 0.95) outside the triangle (0,0)-(1,0)-(0,1)
        let f = |u: f64, v: f64| {
            let r2 = (u - 0.95).powi(2) + (v - 0.95).powi(2);
            [u, v, 0.2 * u * v + (-r2 / 1e-6).exp()]
        };
        let region = Region { loops: vec![vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]] };
        let s = fit_surface_local_on(&f, (0.0, 1.0), (0.0, 1.0), 1e-10, Some(&region)).unwrap();
        assert!(s.uknots.len() <= 20 && s.vknots.len() <= 20, "{} x {} spans", s.uknots.len() - 1, s.vknots.len() - 1);
        for k in 0..=20 {
            for l in 0..=(20 - k) {
                let (u, v) = (k as f64 / 20.0, l as f64 / 20.0);
                assert!(dist(&s.eval(u, v), &f(u, v)) < 1e-9, "at ({u}, {v})");
            }
        }
    }
}
