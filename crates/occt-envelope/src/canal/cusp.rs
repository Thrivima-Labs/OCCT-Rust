//! Cuspidal edges and swallowtail tips of the canal's offset sheets, solved from their own
//! equations.
//!
//! An offset sheet `x = σ + k n` (`k = ±r`) keeps σ's unit normal `n`, so `x_θ × x_t = D n` with
//! the scalar `D(θ, t) = (x_θ × x_t) · n`, closed-form from [`super::sheet_jac`]. The sheet's
//! Jacobian drops to rank one exactly where `D = 0`, which is the cuspidal edge (where `k` meets a
//! principal radius of σ: the ball's least distance to the spine stops being a strict minimum
//! over the motion). `D` changes sign across the edge, so it is a simple zero there. On the edge
//! the Jacobian has a kernel direction `κ`; a swallowtail tip is where `κ` is tangent to the edge's
//! pre-image, `∇D · κ = 0`. Two equations in two unknowns: isolated points.

use super::{sheet_jac, Ctx};
use crate::motion::{cross, dot, norm};
use std::f64::consts::PI;

/// `D(θ, t)` divided by `|x_θ| |x_t|` where that is not zero (a sine, so thresholds are
/// scale-free), or `None` where σ itself is singular (a conical point).
pub(super) fn cusp_fn(c: &Ctx, sign: f64, th: f64, t: f64) -> Option<f64> {
    let (xu, xt, n) = sheet_jac(c, sign, th, t)?;
    let l = norm(xu) * norm(xt);
    (l > 0.0).then(|| dot(cross(xu, xt), n) / l)
}

/// The unit kernel direction `κ` (in normalised parameters: θ over 2π, t over the range) of the
/// sheet's Jacobian, the least singular vector of `[x_θ x_t]`: smooth off the edge, exact on it.
fn kernel(c: &Ctx, sign: f64, th: f64, t: f64) -> Option<[f64; 2]> {
    let (xu, xt, _) = sheet_jac(c, sign, th, t)?;
    let (su, st) = (2.0 * PI, c.t1 - c.t0);
    let (a, b) = ([xu[0] * su, xu[1] * su, xu[2] * su], [xt[0] * st, xt[1] * st, xt[2] * st]);
    let (g11, g12, g22) = (dot(a, a), dot(a, b), dot(b, b));
    // the eigenvector of the 2×2 Gram matrix for its least eigenvalue
    let tr = g11 + g22;
    let det = g11 * g22 - g12 * g12;
    let lam = 0.5 * tr - (0.25 * tr * tr - det).max(0.0).sqrt();
    let v = if (g11 - lam).abs() > (g22 - lam).abs() { [-g12, g11 - lam] } else { [g22 - lam, -g12] };
    let l = v[0].hypot(v[1]);
    (l > 0.0).then(|| [v[0] / l, v[1] / l])
}

/// `∇D` in normalised parameters, by central differences of the closed-form `D` (step 1e-6).
fn grad(c: &Ctx, sign: f64, th: f64, t: f64) -> Option<[f64; 2]> {
    let (su, st) = (2.0 * PI, c.t1 - c.t0);
    let h = 1e-6;
    let du = (cusp_fn(c, sign, th + h * su, t)? - cusp_fn(c, sign, th - h * su, t)?) / (2.0 * h);
    let dt = (cusp_fn(c, sign, th, t + h * st)? - cusp_fn(c, sign, th, t - h * st)?) / (2.0 * h);
    Some([du, dt])
}

/// A point of the edge: Newton on `D = 0` along `∇D` from `(θ, t)`.
fn onto_edge(c: &Ctx, sign: f64, th: f64, t: f64) -> Option<(f64, f64)> {
    let (su, st) = (2.0 * PI, c.t1 - c.t0);
    let (mut u, mut v) = (th / su, (t - c.t0) / st);
    for _ in 0..40 {
        let d = cusp_fn(c, sign, u * su, c.t0 + v * st)?;
        let g = grad(c, sign, u * su, c.t0 + v * st)?;
        let gg = g[0] * g[0] + g[1] * g[1];
        if gg <= 0.0 {
            return None;
        }
        let (du, dv) = (-d * g[0] / gg, -d * g[1] / gg);
        u += du;
        v += dv;
        if du.hypot(dv) < 1e-14 {
            return Some((u * su, c.t0 + v * st));
        }
    }
    None
}

/// The tip equations `(D, ∇D · κ)` at `(θ, t)`.
fn tip_fn(c: &Ctx, sign: f64, th: f64, t: f64) -> Option<[f64; 2]> {
    let d = cusp_fn(c, sign, th, t)?;
    let g = grad(c, sign, th, t)?;
    let k = kernel(c, sign, th, t)?;
    Some([d, g[0] * k[0] + g[1] * k[1]])
}

/// A tip: Newton on the tip equations (differences of step 1e-5 for their Jacobian).
fn tip_newton(c: &Ctx, sign: f64, th: f64, t: f64) -> Option<(f64, f64, [f64; 2])> {
    let (su, st) = (2.0 * PI, c.t1 - c.t0);
    let (mut u, mut v) = (th / su, (t - c.t0) / st);
    let f = |u: f64, v: f64| tip_fn(c, sign, u * su, c.t0 + v * st);
    for _ in 0..60 {
        let r = f(u, v)?;
        let h = 1e-5;
        let (fu1, fu0) = (f(u + h, v)?, f(u - h, v)?);
        let (fv1, fv0) = (f(u, v + h)?, f(u, v - h)?);
        let j = [[(fu1[0] - fu0[0]) / (2.0 * h), (fv1[0] - fv0[0]) / (2.0 * h)], [(fu1[1] - fu0[1]) / (2.0 * h), (fv1[1] - fv0[1]) / (2.0 * h)]];
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if det == 0.0 {
            return None;
        }
        let du = -(r[0] * j[1][1] - r[1] * j[0][1]) / det;
        let dv = -(j[0][0] * r[1] - j[1][0] * r[0]) / det;
        u += du;
        v += dv;
        if du.hypot(dv) < 1e-13 {
            let r = f(u, v)?;
            return Some((u * su, c.t0 + v * st, r));
        }
    }
    None
}

/// What [`find`] reports for one sheet.
#[derive(Debug, Default)]
pub(super) struct Edges {
    /// Points of the cuspidal edges' pre-images, one per grid edge the sign of `D` changes on.
    pub points: Vec<(f64, f64)>,
    /// Tips: `(θ, t)` and the residual of the tip equations there.
    pub tips: Vec<(f64, f64, [f64; 2])>,
}

/// The cuspidal edges and tips of sheet `sign` over the motion's range, away from `skip` (the
/// conical points, within `radius` in normalised parameters).
pub(super) fn find(c: &Ctx, sign: f64, nu: usize, nv: usize, skip: &[(f64, f64)], radius: f64) -> Edges {
    let (su, st) = (2.0 * PI, c.t1 - c.t0);
    let near_skip = |th: f64, t: f64| {
        skip.iter().any(|&(a, b)| {
            let du = ((th - a) / su + 0.5).rem_euclid(1.0) - 0.5;
            du.hypot((t - b) / st) < radius
        })
    };
    let at = |i: usize, j: usize| (su * i as f64 / nu as f64, c.t0 + st * j as f64 / nv as f64);
    let vals: Vec<Vec<Option<f64>>> = (0..=nu).map(|i| (0..=nv).map(|j| {
        let (th, t) = at(i, j);
        if near_skip(th, t) { None } else { cusp_fn(c, sign, th, t) }
    }).collect()).collect();
    let mut out = Edges::default();
    for i in 0..nu {
        for j in 0..=nv {
            for (i2, j2) in [(i + 1, j), (i, j + 1)] {
                if j2 > nv {
                    continue;
                }
                let (Some(a), Some(b)) = (vals[i][j], vals[i2][j2]) else { continue };
                if a * b < 0.0 {
                    let (t1, p1) = at(i, j);
                    let (t2, p2) = at(i2, j2);
                    let f = a / (a - b);
                    if let Some(p) = onto_edge(c, sign, t1 + f * (t2 - t1), p1 + f * (p2 - p1)) {
                        out.points.push(p);
                    }
                }
            }
        }
    }
    // tips: along the edge points, where ∇D · κ changes sign between neighbours
    let g: Vec<Option<f64>> = out.points.iter().map(|&(th, t)| tip_fn(c, sign, th, t).map(|r| r[1])).collect();
    for a in 0..out.points.len() {
        for b in a + 1..out.points.len() {
            let (pa, pb) = (out.points[a], out.points[b]);
            let du = ((pa.0 - pb.0) / su + 0.5).rem_euclid(1.0) - 0.5;
            if du.hypot((pa.1 - pb.1) / st) > 2.5 / (nu.min(nv) as f64) {
                continue;
            }
            let (Some(ga), Some(gb)) = (g[a], g[b]) else { continue };
            if ga * gb < 0.0 {
                if let Some(tip) = tip_newton(c, sign, 0.5 * (pa.0 + pb.0), 0.5 * (pa.1 + pb.1)) {
                    let dup = out.tips.iter().any(|q| {
                        let du = ((q.0 - tip.0) / su + 0.5).rem_euclid(1.0) - 0.5;
                        du.hypot((q.1 - tip.1) / st) < 1e-9
                    });
                    if !dup {
                        out.tips.push(tip);
                    }
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::super::{singular_points, CanalTool, CircleSpine, Ctx};
    use super::*;
    use crate::motion::CompoundMotion;

    /// The forward crossed tumble's inner sheet has two swallowtail tips away from its conical
    /// point, solved from `D = 0` and `∇D · κ = 0`: `D` vanishes there to rounding, the kernel is
    /// tangent to the edge to the differences' accuracy, and each tip is on a traced edge.
    #[test]
    // 0.7071 is the case's own number, not 1/√2
    #[allow(clippy::approx_constant)]
    fn crossed_tumble_tips_solve_their_own_equations() {
        let (l, a) = (45f64.to_radians(), 20f64.to_radians());
        let h = 0.7071;
        let q = [0.0, h * l.cos(), h * l.sin()];
        let u = [a.cos(), a.sin() * l.cos(), a.sin() * l.sin()];
        let tool = CanalTool { spine: CircleSpine { centre: [3.0, 0.0, 2.0], axis: [0.0, 0.0, 1.0], radius: 1.0 }, r: 0.22 };
        let motion = CompoundMotion::new().turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.7).turn(q, u, -1.0);
        let c = Ctx::new(tool, motion, -100f64.to_radians(), 100f64.to_radians());
        let sing = singular_points(&c).unwrap();
        let e = find(&c, -1.0, 512, 256, &sing, 0.02);
        assert_eq!(e.tips.len(), 2, "{:?}", e.tips);
        for &(th, t, r) in &e.tips {
            assert!(r[0].abs() < 1e-13 && r[1].abs() < 1e-8, "{r:?}");
            // the edge's points run up to the tip from both sides along it
            let near = e.points.iter().filter(|p| ((p.0 - th) / (2.0 * PI)).hypot((p.1 - t) / (c.t1 - c.t0)) < 0.01).count();
            assert!(near >= 2, "{near}");
        }
    }

    /// Prints the crossed tumbles' cuspidal edges and tips (a probe, not a check).
    #[test]
    #[ignore]
    #[allow(clippy::approx_constant)]
    fn probe_crossed_tumbles() {
        for kb in [-1.0, 1.0] {
            let (l, a) = (45f64.to_radians(), 20f64.to_radians());
            let h = 0.7071;
            let q = [0.0, h * l.cos(), h * l.sin()];
            let u = [a.cos(), a.sin() * l.cos(), a.sin() * l.sin()];
            let tool = CanalTool { spine: CircleSpine { centre: [3.0, 0.0, 2.0], axis: [0.0, 0.0, 1.0], radius: 1.0 }, r: 0.22 };
            let motion = CompoundMotion::new().turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.7).turn(q, u, kb);
            let c = Ctx::new(tool, motion, -100f64.to_radians(), 100f64.to_radians());
            let sing = singular_points(&c).unwrap();
            println!("kb {kb}: conical points {sing:?}");
            for sign in [-1.0, 1.0] {
                let e = find(&c, sign, 512, 256, &sing, 0.02);
                println!("  sheet {sign}: {} edge points, tips {:?}", e.points.len(), e.tips);
            }
        }
    }
}
