// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Small vectors, dense Newton steps and the adaptive C2 cubic fit the corner network is built with.

use occt_geom::geom2d::BSplineCurve2d;
use occt_geom::BSplineCurve;
use occt_gp::{Dir, Pnt, Pnt2d, Vec3};

use crate::error::{Error, Result};

pub(super) type V3 = [f64; 3];

pub(super) fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
pub(super) fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub(super) fn mul(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
pub(super) fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(super) fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub(super) fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
pub(super) fn dist(a: V3, b: V3) -> f64 {
    norm(sub(a, b))
}
pub(super) fn unit(a: V3) -> Option<V3> {
    let n = norm(a);
    (n > 1e-150 && n.is_finite()).then(|| mul(a, 1.0 / n))
}
pub(super) fn from_pnt(p: &Pnt) -> V3 {
    [p.x(), p.y(), p.z()]
}
pub(super) fn from_vec(v: &Vec3) -> V3 {
    [v.x(), v.y(), v.z()]
}
pub(super) fn from_dir(d: &Dir) -> V3 {
    [d.x(), d.y(), d.z()]
}
pub(super) fn pnt(a: V3) -> Pnt {
    Pnt::new(a[0], a[1], a[2])
}
pub(super) fn dir(a: V3) -> Result<Dir> {
    Ok(Dir::new(a[0], a[1], a[2])?)
}

/// Solve `a x = b` by elimination with partial pivoting; `None` when a pivot vanishes.
pub(super) fn solve<const N: usize>(mut a: [[f64; N]; N], mut b: [f64; N]) -> Option<[f64; N]> {
    let scale = a.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()));
    if !scale.is_finite() || scale == 0.0 {
        return None;
    }
    for col in 0..N {
        let piv = (col..N).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        if a[piv][col].abs() <= 1e-15 * scale {
            return None;
        }
        a.swap(col, piv);
        b.swap(col, piv);
        for row in (col + 1)..N {
            let f = a[row][col] / a[col][col];
            for k in col..N {
                a[row][k] -= f * a[col][k];
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = [0.0; N];
    for i in (0..N).rev() {
        let s: f64 = ((i + 1)..N).map(|k| a[i][k] * x[k]).sum();
        x[i] = (b[i] - s) / a[i][i];
    }
    Some(x)
}

/// Newton for `N` equations, each step held to `max_step` (in 3D length, as `step_len` measures it).
/// `eval` gives the residual and its Jacobian (row major). The last iterate is accepted when its
/// residual is at most `accept`.
pub(super) fn newton<const N: usize>(
    mut x: [f64; N],
    accept: f64,
    max_step: f64,
    eval: impl Fn(&[f64; N]) -> Option<([f64; N], [[f64; N]; N])>,
    step_len: impl Fn(&[f64; N], &[[f64; N]; N]) -> f64,
) -> Option<[f64; N]> {
    let size = |f: &[f64; N]| f.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let (mut f, mut j) = eval(&x)?;
    let mut best = (size(&f), x);
    let mut stalled = 0;
    for _ in 0..60 {
        if best.0 <= 1e-3 * accept {
            break;
        }
        let mut dx = solve(j, f.map(|v| -v))?;
        let l = step_len(&dx, &j);
        if l > max_step {
            dx = dx.map(|v| v * max_step / l);
        }
        for i in 0..N {
            x[i] += dx[i];
        }
        (f, j) = eval(&x)?;
        let s = size(&f);
        if s < best.0 {
            stalled = if s > 0.5 * best.0 { stalled + 1 } else { 0 };
            best = (s, x);
        } else {
            stalled += 1;
        }
        if stalled >= 3 && best.0 <= accept {
            break;
        }
    }
    (best.0 <= accept).then_some(best.1)
}

/// A C2 cubic spline through rows of values, in B-spline form.
#[derive(Clone, Debug)]
pub(super) struct Fitted {
    pub knots: Vec<f64>,
    pub poles: Vec<Vec<f64>>,
}

impl Fitted {
    pub(super) fn mults(&self) -> Vec<i32> {
        let mut m = vec![1; self.knots.len()];
        m[0] = 4;
        *m.last_mut().expect("knots") = 4;
        m
    }
    /// The 3D curve of components `k..k + 3`.
    pub(super) fn curve3(&self, k: usize) -> Result<BSplineCurve> {
        let poles = self
            .poles
            .iter()
            .map(|p| Pnt::new(p[k], p[k + 1], p[k + 2]))
            .collect();
        Ok(BSplineCurve::new(
            poles,
            self.knots.clone(),
            self.mults(),
            3,
            false,
        )?)
    }
    /// The 2D curve `map(row)`; `map` must be affine.
    pub(super) fn curve2(&self, map: impl Fn(&[f64]) -> (f64, f64)) -> Result<BSplineCurve2d> {
        let poles = self
            .poles
            .iter()
            .map(|p| {
                let (u, v) = map(p);
                Pnt2d::new(u, v)
            })
            .collect();
        Ok(BSplineCurve2d::new(
            poles,
            self.knots.clone(),
            self.mults(),
            3,
            false,
        )?)
    }
}

/// The slope at `ts[at]` of the polynomial through the nodes `ts` (Lagrange weights).
fn end_slope(ts: &[f64], ys: &[&Vec<f64>], at: usize) -> Vec<f64> {
    let n = ts.len();
    let mut w = vec![0.0; n];
    for j in 0..n {
        if j == at {
            w[j] = (0..n)
                .filter(|&k| k != at)
                .map(|k| 1.0 / (ts[at] - ts[k]))
                .sum();
        } else {
            let mut num = 1.0;
            let mut den = 1.0;
            for k in 0..n {
                if k != j {
                    den *= ts[j] - ts[k];
                    if k != at {
                        num *= ts[at] - ts[k];
                    }
                }
            }
            w[j] = num / den;
        }
    }
    (0..ys[0].len())
        .map(|c| (0..n).map(|j| w[j] * ys[j][c]).sum())
        .collect()
}

/// Slopes at the nodes of the C2 cubic spline through `(ts, ys)`, its end slopes those of the
/// polynomials through the five end nodes.
fn spline_slopes(ts: &[f64], ys: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = ts.len();
    let d = ys[0].len();
    let k = n.min(5);
    let first: Vec<&Vec<f64>> = ys[..k].iter().collect();
    let last: Vec<&Vec<f64>> = ys[n - k..].iter().collect();
    let mut m = vec![vec![0.0; d]; n];
    m[0] = end_slope(&ts[..k], &first, 0);
    m[n - 1] = end_slope(&ts[n - k..], &last, k - 1);
    if n == 2 {
        return m;
    }
    // Thomas elimination of l m[i-1] + 2 m[i] + u m[i+1] = rhs, shared by all the components.
    let mut cp = vec![0.0; n];
    let mut dp = vec![vec![0.0; d]; n];
    dp[0] = m[0].clone();
    for i in 1..n - 1 {
        let (h0, h1) = (ts[i] - ts[i - 1], ts[i + 1] - ts[i]);
        let l = h1 / (h0 + h1);
        let u = 1.0 - l;
        let den = 2.0 - l * cp[i - 1];
        cp[i] = u / den;
        for c in 0..d {
            let rhs =
                3.0 * (l * (ys[i][c] - ys[i - 1][c]) / h0 + u * (ys[i + 1][c] - ys[i][c]) / h1);
            dp[i][c] = (rhs - l * dp[i - 1][c]) / den;
        }
    }
    for i in (1..n - 1).rev() {
        for c in 0..d {
            m[i][c] = dp[i][c] - cp[i] * m[i + 1][c];
        }
    }
    m
}

fn spline(ts: Vec<f64>, ys: &[Vec<f64>], ms: &[Vec<f64>]) -> Fitted {
    let n = ts.len();
    let d = ys[0].len();
    let off =
        |i: usize, s: f64| -> Vec<f64> { (0..d).map(|c| ys[i][c] + s * ms[i][c] / 3.0).collect() };
    let mut poles = Vec::with_capacity(n + 2);
    poles.push(ys[0].clone());
    poles.push(off(0, ts[1] - ts[0]));
    for i in 1..n - 1 {
        // The blossom of the span after ts[i] at (ts[i-1], ts[i], ts[i+1]).
        let (h0, h1) = (ts[i] - ts[i - 1], ts[i + 1] - ts[i]);
        let x = -h0 / h1;
        let b1 = off(i, h1);
        let b2 = off(i + 1, -h1);
        poles.push((0..d).map(|c| (1.0 - x) * b1[c] + x * b2[c]).collect());
    }
    poles.push(off(n - 1, -(ts[n - 1] - ts[n - 2])));
    poles.push(ys[n - 1].clone());
    Fitted { knots: ts, poles }
}

/// Fit `f` on `[t0, t1]`, halving spans until the spline is within `tol` of `f` at every span's
/// middle, as `dev(f, spline)` measures it. Returns the spline and its largest such deviation.
/// Stops at `max_spans` spans; past `worst` there is no fit.
///
/// Only the spans that are off are halved, so that a place where `f` is less smooth (a knot of a
/// face it runs on) takes a few short spans and not short spans throughout. No span is more than
/// four times as long as its neighbour: a cubic spline is not stable over knots spaced worse.
pub(super) fn fit(
    (t0, t1): (f64, f64),
    (min_spans, max_spans): (usize, usize),
    (tol, worst): (f64, f64),
    mut f: impl FnMut(f64) -> Result<Vec<f64>>,
    dev: impl Fn(&[f64], &[f64]) -> f64,
) -> Result<(Fitted, f64)> {
    let n = min_spans.max(4);
    let mut ts: Vec<f64> = (0..=n)
        .map(|i| t0 + (t1 - t0) * i as f64 / n as f64)
        .collect();
    let mut ys = ts.iter().map(|&t| f(t)).collect::<Result<Vec<_>>>()?;
    let mut mids: Vec<Option<Vec<f64>>> = vec![None; n];
    loop {
        let n = mids.len();
        let ms = spline_slopes(&ts, &ys);
        let mut max_dev = 0.0_f64;
        let mut off = vec![false; n];
        for i in 0..n {
            let h = ts[i + 1] - ts[i];
            if mids[i].is_none() {
                mids[i] = Some(f(0.5 * (ts[i] + ts[i + 1]))?);
            }
            let exact = mids[i].as_ref().expect("set above");
            let mid: Vec<f64> = (0..exact.len())
                .map(|c| 0.5 * (ys[i][c] + ys[i + 1][c]) + h * (ms[i][c] - ms[i + 1][c]) / 8.0)
                .collect();
            let d = dev(exact, &mid);
            off[i] = !(d <= tol);
            max_dev = if d.is_finite() {
                max_dev.max(d)
            } else {
                f64::NAN
            };
            if max_dev.is_nan() {
                return Err(Error::NotDone("a corner's curve could not be evaluated"));
            }
        }
        // Halving a span may leave the next one more than four times as long.
        let len = |i: usize, off: &[bool]| (ts[i + 1] - ts[i]) * if off[i] { 0.5 } else { 1.0 };
        let mut again = off.contains(&true);
        while std::mem::take(&mut again) {
            for i in 0..n {
                let short = [i.checked_sub(1), Some(i + 1).filter(|&j| j < n)]
                    .into_iter()
                    .flatten()
                    .any(|j| len(i, &off) > 4.000_001 * len(j, &off));
                if short && !off[i] {
                    off[i] = true;
                    again = true;
                }
            }
        }
        let more = off.iter().filter(|&&o| o).count();
        if more == 0 || n + more > max_spans {
            if max_dev > worst {
                return Err(Error::Message(format!(
                    "NotDone: a corner's curve is not smooth enough to be fitted (off by {max_dev:.1e} with {n} spans)"
                )));
            }
            return Ok((spline(ts, &ys, &ms), max_dev));
        }
        let mut nts = Vec::with_capacity(n + more + 1);
        let mut nys = Vec::with_capacity(n + more + 1);
        let mut nmids = Vec::with_capacity(n + more);
        for (i, mid) in mids.into_iter().enumerate() {
            nts.push(ts[i]);
            nys.push(std::mem::take(&mut ys[i]));
            if off[i] {
                nts.push(0.5 * (ts[i] + ts[i + 1]));
                nys.push(mid.expect("set above"));
                nmids.extend([None, None]);
            } else {
                nmids.push(mid);
            }
        }
        nts.push(ts[n]);
        nys.push(std::mem::take(&mut ys[n]));
        (ts, ys, mids) = (nts, nys, nmids);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_geom::GeomCurve;

    #[test]
    fn spline_reproduces_cubics_and_fits_a_circle() {
        let cubic = |t: f64| vec![t * t * t - 2.0 * t, 1.0 + t * t, 3.0 - t];
        let d = |a: &[f64], b: &[f64]| {
            a.iter()
                .zip(b)
                .map(|(x, y)| (x - y).abs())
                .fold(0.0, f64::max)
        };
        let (s, e) = fit((-1.0, 2.0), (4, 4), (1e-12, 1e-12), |t| Ok(cubic(t)), d).unwrap();
        assert!(e < 1e-13);
        let c = s.curve3(0).unwrap();
        for k in 0..=30 {
            let t = -1.0 + 0.1 * k as f64;
            assert!(
                dist(
                    from_pnt(&c.d0(t).unwrap()),
                    [cubic(t)[0], cubic(t)[1], cubic(t)[2]]
                ) < 1e-12
            );
        }
        let circ = |t: f64| Ok(vec![occt_libm::cos(t), occt_libm::sin(t), 0.0]);
        let (s, e) = fit((0.0, 3.0), (4, 512), (1e-9, 1e-9), circ, d).unwrap();
        assert!(e <= 1e-9);
        let c = s.curve3(0).unwrap();
        for k in 0..=1000 {
            let p = c.d0(3.0 * k as f64 / 1000.0).unwrap();
            assert!((p.x().hypot(p.y()) - 1.0).abs() < 2e-9);
        }
    }

    #[test]
    fn newton_finds_a_root() {
        let r = newton(
            [1.0, 1.0],
            1e-12,
            10.0,
            |x| {
                Some((
                    [x[0] * x[0] - 2.0, x[0] * x[1] - 1.0],
                    [[2.0 * x[0], 0.0], [x[1], x[0]]],
                ))
            },
            |dx, _| dx[0].hypot(dx[1]),
        )
        .unwrap();
        assert!((r[0] - 2f64.sqrt()).abs() < 1e-12 && (r[1] - 0.5f64.sqrt()).abs() < 1e-12);
    }
}
