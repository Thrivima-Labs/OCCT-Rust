//! Canal tools: a ball of radius `r` swept along a spine curve (a torus is a circle's).
//!
//! A canal tool is the Minkowski sum `C ⊕ B_r` of its spine `C` and a ball, and a rigid motion
//! commutes with that sum, so the solid it sweeps is `Σ ⊕ B_r`, where `Σ = ⋃_t M(t) C` is the
//! surface the spine sweeps: `σ(θ, t) = M(t) c(θ)`. Its envelope is exactly the two offsets
//! `σ ± r n` of `Σ` (n the unit normal `σ_θ × σ_t`), in closed form over the whole rectangle of
//! (θ, t), with no characteristic curves to trace. The raw boundary is those two sheets and the
//! two half-tubes of the tool at its first and last poses between them: the half facing away
//! from the motion at `t0` and the half facing into it at `t1` (for a torus spine, half-tori).
//! Glued in a ring they make a closed surface; where it passes inside the swept set (the sheets
//! crossing, or the end poses overlapping later ones) [`crate::trim`] cuts it away.
//!
//! The membership test is exact too: `x` is swept iff `min_t dist(M(t)⁻¹ x, C) ≤ r`.

use crate::motion::{add, cross, dot, norm, scale, sub, unit, CompoundMotion, V3};
use crate::patch::{Glue, Patch, RawShell, Side};
use std::f64::consts::PI;
use std::sync::Arc;

/// A circle spine: centre, unit axis and radius.
#[derive(Clone, Copy, Debug)]
pub struct CircleSpine {
    pub centre: V3,
    pub axis: V3,
    pub radius: f64,
}

impl CircleSpine {
    fn frame(&self) -> (V3, V3) {
        let a = unit(self.axis);
        let t = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let e1 = unit(sub(t, scale(a, dot(t, a))));
        (e1, cross(a, e1))
    }
    pub fn point(&self, th: f64) -> V3 {
        let (e1, e2) = self.frame();
        add(self.centre, add(scale(e1, self.radius * th.cos()), scale(e2, self.radius * th.sin())))
    }
    pub fn tangent(&self, th: f64) -> V3 {
        let (e1, e2) = self.frame();
        add(scale(e1, -self.radius * th.sin()), scale(e2, self.radius * th.cos()))
    }
    pub fn distance(&self, p: V3) -> f64 {
        let q = sub(p, self.centre);
        let a = unit(self.axis);
        let z = dot(q, a);
        let rho = norm(sub(q, scale(a, z)));
        ((rho - self.radius).powi(2) + z * z).sqrt()
    }
}

/// The torus (or ring) tool: a circle spine with a tube radius.
#[derive(Clone, Copy, Debug)]
pub struct CanalTool {
    pub spine: CircleSpine,
    pub r: f64,
}

struct Ctx {
    tool: CanalTool,
    motion: CompoundMotion,
    t0: f64,
    t1: f64,
}

impl Ctx {
    /// σ, σ_θ, σ_t, the unit normal n and the unit in-section velocity direction w.
    fn frame(&self, th: f64, t: f64) -> (V3, V3, V3) {
        let c = self.tool.spine.point(th);
        let (s, st) = self.motion.apply_d1(t, c);
        let sth = self.motion.apply_vec(t, self.tool.spine.tangent(th));
        let e = unit(sth);
        let w = unit(sub(st, scale(e, dot(st, e))));
        let n = unit(cross(sth, st));
        (s, n, w)
    }
}

struct Sheet {
    c: Arc<Ctx>,
    sign: f64,
}

impl Sheet {
    fn time(&self, v: f64) -> (f64, f64) {
        let span = self.c.t1 - self.c.t0;
        if self.sign > 0.0 {
            (self.c.t0 + v * span, span)
        } else {
            (self.c.t1 - v * span, -span)
        }
    }
}

impl Patch for Sheet {
    fn eval(&self, u: f64, v: f64) -> V3 {
        let t = self.time(v).0;
        let (s, n, _) = self.c.frame(u, t);
        add(s, scale(n, self.sign * self.c.tool.r))
    }
    fn domain(&self) -> [f64; 4] {
        [0.0, 2.0 * PI, 0.0, 1.0]
    }
    fn normal_line(&self, u: f64, v: f64) -> Option<V3> {
        let t = self.time(v).0;
        Some(self.c.frame(u, t).1)
    }
    fn derivs(&self, u: f64, v: f64) -> Option<(V3, V3)> {
        // x = σ + sign·r·n with n = N/|N|, N = σθ × σt; its derivatives need σ's second ones
        let (t, dtdv) = self.time(v);
        let m = &self.c.motion;
        let sp = &self.c.tool.spine;
        let c = sp.point(u);
        let (_, st, stt) = m.apply_d2(t, c, false);
        let (sth, stht, _) = m.apply_d2(t, sp.tangent(u), true);
        // c''(θ) = −(c − centre), a free vector
        let (sthth, _, _) = m.apply_d2(t, sub(sp.centre, c), true);
        let nn = cross(sth, st);
        let l = norm(nn);
        if l <= 0.0 {
            return None;
        }
        let n = scale(nn, 1.0 / l);
        let dn = |dnn: V3| scale(sub(dnn, scale(n, dot(n, dnn))), 1.0 / l);
        let n_th = dn(add(cross(sthth, st), cross(sth, stht)));
        let n_t = dn(add(cross(stht, st), cross(sth, stt)));
        let k = self.sign * self.c.tool.r;
        let xu = add(sth, scale(n_th, k));
        let xt = add(st, scale(n_t, k));
        Some((xu, scale(xt, dtdv)))
    }
}

struct Cap {
    c: Arc<Ctx>,
    end: bool,
}

impl Patch for Cap {
    fn eval(&self, u: f64, v: f64) -> V3 {
        let r = self.c.tool.r;
        if self.end {
            // the front half at t1, from +n (v = 0) through +w to −n
            let (s, n, w) = self.c.frame(u, self.c.t1);
            let a = PI * v;
            add(s, add(scale(n, r * a.cos()), scale(w, r * a.sin())))
        } else {
            // the back half at t0, from −n (v = 0) through −w to +n
            let (s, n, w) = self.c.frame(u, self.c.t0);
            let a = PI * (1.0 - v);
            add(s, add(scale(n, r * a.cos()), scale(w, -r * a.sin())))
        }
    }
    fn domain(&self) -> [f64; 4] {
        [0.0, 2.0 * PI, 0.0, 1.0]
    }
}

/// Minimum over t ∈ [t0, t1] of the tool's signed distance at `M(t)⁻¹ x`.
fn swept_sd(c: &Ctx, x: V3, samples: usize) -> f64 {
    crate::planar::min_over_t(
        &|t| c.tool.spine.distance(c.motion.inverse(t, x)) - c.tool.r,
        c.t0,
        c.t1,
        samples,
    )
}

impl Ctx {
    /// N = σθ × σt with its partial derivatives, and |σθ|·|σt| (N's natural scale).
    fn n_d1(&self, th: f64, t: f64) -> (V3, V3, V3, f64) {
        let sp = &self.tool.spine;
        let c = sp.point(th);
        let (_, st, stt) = self.motion.apply_d2(t, c, false);
        let (sth, stht, _) = self.motion.apply_d2(t, sp.tangent(th), true);
        let (sthth, _, _) = self.motion.apply_d2(t, sub(sp.centre, c), true);
        let n = cross(sth, st);
        let n_th = add(cross(sthth, st), cross(sth, stht));
        let n_t = add(cross(stht, st), cross(sth, stt));
        (n, n_th, n_t, norm(sth) * norm(st))
    }
}

/// The points `(θ, t)` where a point of the spine moves along the spine (σθ × σt = 0).
///
/// There the tube's contact set with its envelope is the whole cross-section circle instead of
/// two points, the offset sheets `σ ± r n` have no limit, and the boundary is a cone-like
/// surface the sheets reach only after the parameter plane is blown up at the point. Such zeros
/// are generic for compound motions (two equations in two unknowns), so they are searched for,
/// not assumed away: local minima of |N| on a grid, polished by Gauss–Newton on N = 0 with the
/// exact Jacobian. A minimum that is small but not a zero makes the sheets bend too sharply to
/// trust and is reported too (as an error).
fn singular_points(c: &Ctx) -> Result<Vec<(f64, f64)>, String> {
    let (nu, nv) = (256usize, ((128.0 * (c.t1 - c.t0).abs()) as usize).clamp(128, 2048));
    let g = |i: usize, j: usize| {
        let th = 2.0 * PI * i as f64 / nu as f64;
        let t = c.t0 + (c.t1 - c.t0) * j as f64 / nv as f64;
        let (n, _, _, sc) = c.n_d1(th, t);
        norm(n) / sc.max(1e-300)
    };
    let vals: Vec<Vec<f64>> = (0..nu).map(|i| (0..=nv).map(|j| g(i, j)).collect()).collect();
    let mut found: Vec<(f64, f64)> = Vec::new();
    for i in 0..nu {
        for j in 0..=nv {
            let x = vals[i][j];
            if x > 0.25 {
                continue;
            }
            let mut is_min = true;
            for di in [-1i64, 0, 1] {
                for dj in [-1i64, 0, 1] {
                    let (ii, jj) = ((i as i64 + di).rem_euclid(nu as i64) as usize, j as i64 + dj);
                    if (di, dj) != (0, 0) && jj >= 0 && jj <= nv as i64 && vals[ii][jj as usize] < x {
                        is_min = false;
                    }
                }
            }
            if !is_min {
                continue;
            }
            // Gauss–Newton on N(θ, t) = 0
            let (mut th, mut t) = (2.0 * PI * i as f64 / nu as f64, c.t0 + (c.t1 - c.t0) * j as f64 / nv as f64);
            let mut best = f64::INFINITY;
            for _ in 0..60 {
                let (n, a, b, sc) = c.n_d1(th, t);
                best = norm(n) / sc;
                if best < 1e-14 {
                    break;
                }
                let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
                let det = aa * bb - ab * ab;
                if det <= 1e-30 * aa * bb {
                    break;
                }
                let (ra, rb) = (-dot(a, n), -dot(b, n));
                th += (bb * ra - ab * rb) / det;
                t += (aa * rb - ab * ra) / det;
            }
            if t < c.t0.min(c.t1) || t > c.t0.max(c.t1) {
                continue;
            }
            if best < 1e-12 {
                let th = th.rem_euclid(2.0 * PI);
                if !found.iter().any(|&(a, b)| (a - th).abs() < 1e-9 && (b - t).abs() < 1e-9) {
                    found.push((th, t));
                }
            } else if best < 1e-6 {
                return Err(format!(
                    "a point of the spine moves almost along the spine (|σθ × σt| / |σθ||σt| = {best:.1e} near θ = {th:.4}, t = {t:.4}): the envelope bends too sharply there to be trusted"
                ));
            }
        }
    }
    Ok(found)
}

/// What a canal sweep needs checked before its raw boundary can be trusted.
pub fn check(tool: &CanalTool, motion: &CompoundMotion, t0: f64, t1: f64) -> Result<(), String> {
    let c = Ctx { tool: *tool, motion: motion.clone(), t0, t1 };
    let sing = singular_points(&c)?;
    if let Some(&(th, t)) = sing.first() {
        return Err(format!(
            "a point of the tool's spine moves along the spine at θ = {th:.6}, t = {t:.6} ({} such point(s)): the envelope has a conical point there, which this construction does not resolve",
            sing.len()
        ));
    }
    Ok(())
}

/// The raw boundary of a canal tool's sweep, with its exact membership test.
pub fn raw_shell(tool: &CanalTool, motion: &CompoundMotion, t0: f64, t1: f64) -> Result<RawShell<'static>, String> {
    check(tool, motion, t0, t1)?;
    let c = Arc::new(Ctx { tool: *tool, motion: motion.clone(), t0, t1 });
    // size: the extent of the spine's sweep
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut path: f64 = 0.0;
    for j in 0..=64 {
        let t = t0 + (t1 - t0) * j as f64 / 64.0;
        for i in 0..32 {
            let p = tool.spine.point(2.0 * PI * i as f64 / 32.0);
            let (x, v) = c.motion.apply_d1(t, p);
            path = path.max(norm(v) * (t1 - t0));
            for k in 0..3 {
                lo[k] = lo[k].min(x[k] - tool.r);
                hi[k] = hi[k].max(x[k] + tool.r);
            }
        }
    }
    let size = norm(sub(hi, lo));
    // sample t finely enough that the tool moves under r/8 between samples
    let samples = ((8.0 * path / tool.r).ceil() as usize).clamp(2000, 400_000);
    let patches: Vec<Box<dyn Patch>> = vec![
        Box::new(Sheet { c: c.clone(), sign: 1.0 }),
        Box::new(Cap { c: c.clone(), end: true }),
        Box::new(Sheet { c: c.clone(), sign: -1.0 }),
        Box::new(Cap { c: c.clone(), end: false }),
    ];
    let mut glue = Vec::new();
    for p in 0..4 {
        glue.push(Glue { pa: p, a: Side::V1, pb: (p + 1) % 4, b: Side::V0, flip: false });
        glue.push(Glue { pa: p, a: Side::U0, pb: p, b: Side::U1, flip: false });
    }
    Ok(RawShell { patches, glue, inside: Box::new(move |x| swept_sd(&c, x, samples)), size })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sheet_derivatives_match_differences() {
        let tool = CanalTool { spine: CircleSpine { centre: [3.0, 0.0, 2.0], axis: [0.0, 0.0, 1.0], radius: 1.0 }, r: 0.22 };
        let motion = CompoundMotion::new().turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.7).turn([0.0, 0.5, 0.5], [0.94, 0.24, 0.24], -1.0);
        let c = Arc::new(Ctx { tool, motion, t0: -1.0, t1: 1.5 });
        for sign in [1.0, -1.0] {
            let sh = Sheet { c: c.clone(), sign };
            for (u, v) in [(0.3, 0.2), (2.0, 0.7), (5.0, 0.95)] {
                let (xu, xv) = sh.derivs(u, v).unwrap();
                let h = 1e-5;
                for k in 0..3 {
                    let du = (sh.eval(u + h, v)[k] - sh.eval(u - h, v)[k]) / (2.0 * h);
                    let dv = (sh.eval(u, v + h)[k] - sh.eval(u, v - h)[k]) / (2.0 * h);
                    assert!((du - xu[k]).abs() < 1e-6 * (1.0 + du.abs()), "u {sign} {k}: {du} vs {}", xu[k]);
                    assert!((dv - xv[k]).abs() < 1e-6 * (1.0 + dv.abs()), "v {sign} {k}: {dv} vs {}", xv[k]);
                }
            }
        }
    }
}
