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
//! Where `Σ` is singular (a spine point moving along the spine, `σ_θ × σ_t = 0`) the offsets
//! have no limit: every point of the tube's cross-section circle there is on the envelope. Such
//! points are isolated and generic under two skew turns. The parameter rectangle is blown up at
//! each (four wedge patches round it, see [`check`] and the layout), which makes both sheets
//! smooth up to the circle, where the wedges of `σ + r n` meet those of `σ − r n`.
//!
//! The membership test is exact too: `x` is swept iff `min_t dist(M(t)⁻¹ x, C) ≤ r`.

use crate::motion::{add, cross, dot, norm, scale, sub, unit, CompoundMotion, V3};
use crate::patch::{Glue, Patch, Pinch, RawShell, Side};
use crate::poly::pull_velocity;
use std::f64::consts::PI;
use std::sync::Arc;

// the cuspidal edges and tips from their own equations: the ground for charts regular across the
// cusp (used by tests for now)
#[cfg_attr(not(test), allow(dead_code))]
mod cusp;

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
    /// Which context this is, for the per-thread pose cache.
    id: u64,
    /// The spine's swept surface's near-singular places `(θ, t)`, found once.
    pinches: std::sync::OnceLock<Vec<(f64, f64)>>,
}

static NEXT_CTX: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

thread_local! {
    /// The poses asked for on this thread, by t's bits, for one context: a surface fit's rows
    /// run over the spine angle and each visits the same times (each step's (sin, cos)).
    static POSES: std::cell::RefCell<(u64, std::collections::HashMap<u64, Vec<(f64, f64)>>)> = std::cell::RefCell::new((u64::MAX, std::collections::HashMap::new()));
}

impl Ctx {
    fn new(tool: CanalTool, motion: CompoundMotion, t0: f64, t1: f64) -> Ctx {
        Ctx { tool, motion, t0, t1, id: NEXT_CTX.fetch_add(1, std::sync::atomic::Ordering::Relaxed), pinches: std::sync::OnceLock::new() }
    }

    /// σ, σ_θ, σ_t, the unit normal n and the unit in-section velocity direction w.
    fn frame(&self, th: f64, t: f64) -> (V3, V3, V3) {
        let c = self.tool.spine.point(th);
        let tg = self.tool.spine.tangent(th);
        let (s, st, sth) = POSES.with(|p| {
            let mut p = p.borrow_mut();
            if p.0 != self.id || p.1.len() >= 1 << 14 {
                p.0 = self.id;
                p.1.clear();
            }
            let sc = p.1.entry(t.to_bits()).or_insert_with(|| self.motion.turns_at(t));
            let (s, st) = self.motion.apply_d1_with(t, sc, c);
            (s, st, self.motion.apply_vec_with(sc, tg))
        });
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
    fn pinches(&self) -> Vec<Pinch> {
        self.c
            .pinches
            .get_or_init(|| near_singular_points(&self.c))
            .iter()
            .map(|&(th, t)| {
                let span = self.c.t1 - self.c.t0;
                let (v, dtdv) = if self.sign > 0.0 { ((t - self.c.t0) / span, span) } else { ((self.c.t1 - t) / span, -span) };
                let (n, n_th, n_t, _) = self.c.n_d1(th, t);
                Pinch::from_jacobian(th, v, norm(n), n_th, scale(n_t, dtdv))
            })
            .collect()
    }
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
        let (t, dtdv) = self.time(v);
        let (xu, xt, _) = sheet_jac(&self.c, self.sign, u, t)?;
        Some((xu, scale(xt, dtdv)))
    }
    fn cusp(&self, u: f64, v: f64) -> Option<f64> {
        cusp::cusp_fn(&self.c, self.sign, u, self.time(v).0)
    }
}

/// An offset sheet's partial derivatives in `(θ, t)` and its unit normal (σ's: an offset keeps
/// it), in closed form.
fn sheet_jac(c: &Ctx, sign: f64, u: f64, t: f64) -> Option<(V3, V3, V3)> {
    {
        // x = σ + sign·r·n with n = N/|N|, N = σθ × σt; its derivatives need σ's second ones
        let m = &c.motion;
        let sp = &c.tool.spine;
        let k = sign * c.tool.r;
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
        let xu = add(sth, scale(n_th, k));
        let xt = add(st, scale(n_t, k));
        Some((xu, xt, n))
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

/// `min_t dist(M(t)⁻¹x, spine) − r` over `[t0, t1]` as far as its sign: a walk in `t` that
/// steps, at `t`, as far as the value provably stays positive, and returns the first negative
/// value met (else the least met). Sampling missed narrow dips: next to a crossing's degenerate
/// end a point is passed by the tube at two nearby times, and a sheet's own point came out
/// outside the swept set by 7e-10.
///
/// The point seen from the tool, `p(t) = M(t)⁻¹x`, has `|p̈| ≤ A` over the whole range
/// ([`CompoundMotion::pull_back_bounds`], certified: no sampling), so over a window `[t, t + W]`
/// it moves no faster than `V_W = |ṗ(t)| + A W`. The distance to a circle is 1-Lipschitz, so `f`
/// stays positive for `f / V_W`. Its Hessian has eigenvalues `0`, `1/ρ` (in the meridian plane,
/// `ρ` the distance) and `(s − R)/(ρ s)` (round the axis, `s` the distance from it): while
/// `f ≥ 0`, `ρ ≥ r`, and over a step that moves `p` under `s/2`, `|f''| ≤ V_W² max(1/r, 2/s) + A`,
/// so `f` stays above its tangent parabola. The local speed, not the range's largest, is what
/// makes the steps long near the tangential minima classification asks about (the tube grazing
/// a point); the window grows by doubling while the step it proves fills it.
fn swept_sd(c: &Ctx, x: V3) -> f64 {
    let (t0, t1) = (c.t0, c.t1);
    let sp = &c.tool.spine;
    let a = unit(sp.axis);
    let (_, acc, _) = c.motion.pull_back_bounds(x, 0.0, t0.abs().max(t1.abs()));
    let span = t1 - t0;
    let floor = 1e-14 * span.abs();
    let mut best = f64::INFINITY;
    let mut t = t0;
    let mut win = span / 64.0;
    loop {
        let p = c.motion.inverse(t, x);
        let q = sub(p, sp.centre);
        let z = dot(q, a);
        let radial = sub(q, scale(a, z));
        let s = norm(radial);
        let rho = ((s - sp.radius).powi(2) + z * z).sqrt();
        let f = rho - c.tool.r;
        if f < 0.0 {
            return f;
        }
        best = best.min(f);
        if t >= t1 {
            return best;
        }
        let vel = pull_velocity(&c.motion, t, p);
        let v0 = norm(vel);
        // the Lipschitz step over its own window: (v0 + A w) w = f
        let wl = 2.0 * f / (v0 + (v0 * v0 + 4.0 * acc * f).sqrt()).max(1e-300);
        let mut w = wl;
        if s > 0.0 && rho > 0.0 {
            let near = add(sp.centre, scale(radial, sp.radius / s));
            let grad = scale(sub(p, near), 1.0 / rho);
            let d = dot(grad, vel).min(0.0);
            // windows doubling from the last step's: the parabola's step within each is proved
            let mut big = win.max(wl);
            for _ in 0..4 {
                let vw = v0 + acc * big;
                let c2 = vw * vw * (1.0 / c.tool.r).max(2.0 / s) + acc;
                let wp = 2.0 * f / (-d + (d * d + 2.0 * c2 * f).sqrt()).max(1e-300);
                let cap = if vw > 0.0 { 0.5 * s / vw } else { f64::INFINITY };
                let ok = wp.min(cap).min(big);
                w = w.max(ok);
                if ok < big {
                    break;
                }
                big *= 2.0;
            }
        }
        if w.is_infinite() {
            w = span;
        }
        win = w;
        t = (t + (0.999 * w).max(floor)).min(t1);
    }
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

/// The places where the spine's swept surface is nearly singular: local minima of
/// `|σθ × σt| / (|σθ||σt|)` on the grid [`singular_points`] searches, polished by the same
/// Gauss–Newton (which settles on the least-squares minimum of `|N|` when there is no zero),
/// and kept when `N` is not zero there (zeros are conical points, blown up) and the scale over
/// which the normal turns, `εθ = |N| / |N_θ|` or `εt = |N| / |N_t|`, is under a hundredth of its
/// range. Where `N`'s derivative is nearly of rank one the minima lie along a valley, and the
/// polish stops anywhere on it: of places within a few of their across-valley scales of one
/// another only the one with the smallest `|N|` is kept.
fn near_singular_points(c: &Ctx) -> Vec<(f64, f64)> {
    let (nu, nv) = (256usize, ((128.0 * (c.t1 - c.t0).abs()) as usize).clamp(128, 2048));
    let g = |i: usize, j: usize| {
        let th = 2.0 * PI * i as f64 / nu as f64;
        let t = c.t0 + (c.t1 - c.t0) * j as f64 / nv as f64;
        let (n, _, _, sc) = c.n_d1(th, t);
        norm(n) / sc.max(1e-300)
    };
    let vals: Vec<Vec<f64>> = (0..nu).map(|i| (0..=nv).map(|j| g(i, j)).collect()).collect();
    let mut found: Vec<(f64, f64, f64)> = Vec::new();
    for i in 0..nu {
        for j in 1..nv {
            let x = vals[i][j];
            if x > 0.25 {
                continue;
            }
            let is_min = [-1i64, 0, 1].iter().all(|&di| {
                [-1i64, 0, 1].iter().all(|&dj| {
                    let (ii, jj) = ((i as i64 + di).rem_euclid(nu as i64) as usize, (j as i64 + dj) as usize);
                    (di, dj) == (0, 0) || vals[ii][jj] >= x
                })
            });
            if !is_min {
                continue;
            }
            let (mut th, mut t) = (2.0 * PI * i as f64 / nu as f64, c.t0 + (c.t1 - c.t0) * j as f64 / nv as f64);
            for _ in 0..60 {
                let (n, a, b, _) = c.n_d1(th, t);
                let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
                let det = aa * bb - ab * ab;
                if det <= 1e-30 * aa * bb {
                    break;
                }
                let (ra, rb) = (-dot(a, n), -dot(b, n));
                let (dth, dt) = ((bb * ra - ab * rb) / det, (aa * rb - ab * ra) / det);
                th += dth;
                t += dt;
                if dth.abs() < 1e-15 && dt.abs() < 1e-15 * (c.t1 - c.t0).abs() {
                    break;
                }
            }
            if t <= c.t0.min(c.t1) || t >= c.t0.max(c.t1) {
                continue;
            }
            let (n, a, b, sc) = c.n_d1(th, t);
            if norm(n) / sc < 1e-12 {
                continue;
            }
            let (eth, et) = (norm(n) / norm(a).max(1e-300), norm(n) / norm(b).max(1e-300));
            if eth >= 0.01 * 2.0 * PI && et >= 0.01 * (c.t1 - c.t0).abs() {
                continue;
            }
            found.push((th.rem_euclid(2.0 * PI), t, norm(n)));
        }
    }
    // the deepest first, and no other place within a twentieth of the ranges of a kept one (the
    // places a valley's polish stops at lie within a hundredth of one another)
    found.sort_by(|a, b| a.2.total_cmp(&b.2));
    let mut kept: Vec<(f64, f64)> = Vec::new();
    for &(th, t, _) in &found {
        let near = |&(a, b): &(f64, f64)| ((a - th + PI).rem_euclid(2.0 * PI) - PI).abs() / (2.0 * PI) + (b - t).abs() / (c.t1 - c.t0).abs() < 0.05;
        if !kept.iter().any(near) {
            kept.push((th, t));
        }
    }
    if std::env::var("ENVELOPE_DEBUG").is_ok() {
        eprintln!("near-singular places of the spine's swept surface (θ, t): {kept:?} of {found:?}");
    }
    kept
}

/// What a canal sweep needs checked before its raw boundary can be trusted: the conical points
/// it has (points where a spine point moves along the spine), each with the half-widths `(hu, hv)` of the parameter cell
/// blown up round it, or why the sweep is refused.
pub fn check(tool: &CanalTool, motion: &CompoundMotion, t0: f64, t1: f64) -> Result<Vec<Blow>, String> {
    let c = Ctx::new(*tool, motion.clone(), t0, t1);
    let sing = singular_points(&c)?;
    let mut out = Vec::new();
    for &(th, t) in &sing {
        let (_, a, b, _) = c.n_d1(th, t);
        // the zero must be simple: N's derivative of rank 2, so N/ρ has a limit in every direction
        let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
        if aa * bb - ab * ab <= 1e-12 * aa * bb {
            return Err(format!(
                "a point of the spine moves along the spine at θ = {th:.6}, t = {t:.6} and the place where it does is not isolated: the envelope's conical point is degenerate"
            ));
        }
        // the cell: about 2r of the spine's sweep each way, in each parameter
        let sp = &tool.spine;
        let (_, st) = motion.apply_d1(t, sp.point(th));
        let l = 2.0 * tool.r;
        let hu = (l / sp.radius).min(0.25);
        let ht = (l / norm(st).max(1e-300)).min(0.25 * (t1 - t0));
        let v = (t - t0) / (t1 - t0);
        let hv = (ht / (t1 - t0)).min(0.5 * v.min(1.0 - v));
        if hv < 1e-3 {
            return Err(format!(
                "a point of the spine moves along the spine at θ = {th:.6}, t = {t:.6}, too near an end of the motion for its conical point to be resolved apart from the end pose"
            ));
        }
        out.push(Blow { u: th, v, hu, hv });
    }
    // cells must not overlap in θ (each is its own column of the layout)
    let mut iv: Vec<(f64, f64)> = out.iter().map(|b| (b.u - b.hu, b.u + b.hu)).collect();
    iv.sort_by(|x, y| x.0.total_cmp(&y.0));
    for i in 0..iv.len() {
        let (a0, a1) = iv[i];
        let (b0, _) = iv[(i + 1) % iv.len()];
        let b0 = if i + 1 == iv.len() { b0 + 2.0 * PI } else { b0 };
        if iv.len() > 1 && a1 >= b0 {
            return Err("two conical points of the envelope lie too close round the spine to be resolved apart".into());
        }
        let _ = a0;
    }
    Ok(out)
}

/// A conical point of the envelope at `(u, v)` of the first sheet (u = θ, v = (t − t0)/(t1 − t0)),
/// with its cell's half-widths.
#[derive(Clone, Copy, Debug)]
pub struct Blow {
    pub u: f64,
    pub v: f64,
    pub hu: f64,
    pub hv: f64,
}

/// A patch restricted to a sub-rectangle of its domain (the same parameters).
struct Sub {
    inner: Arc<dyn Patch>,
    dom: [f64; 4],
}

impl Patch for Sub {
    fn eval(&self, u: f64, v: f64) -> V3 {
        self.inner.eval(u, v)
    }
    fn domain(&self) -> [f64; 4] {
        self.dom
    }
    fn normal_line(&self, u: f64, v: f64) -> Option<V3> {
        self.inner.normal_line(u, v)
    }
    fn derivs(&self, u: f64, v: f64) -> Option<(V3, V3)> {
        self.inner.derivs(u, v)
    }
    fn cusp(&self, u: f64, v: f64) -> Option<f64> {
        self.inner.cusp(u, v)
    }
    fn pinches(&self) -> Vec<Pinch> {
        // θ is periodic: the copy of each place nearest this piece's columns
        let d = self.dom;
        let mid = 0.5 * (d[0] + d[1]);
        self.inner
            .pinches()
            .into_iter()
            .map(|p| Pinch { u0: p.u0 + (2.0 * PI) * ((mid - p.u0) / (2.0 * PI)).round(), ..p })
            .collect()
    }
}

/// One of the four wedges a sheet's cell round a conical point is cut into, the point blown up
/// to the side `ρ = 0`.
///
/// Parameters `(s, ρ) ∈ [−1, 1] × [0, 1]` map to the sheet's `(u, v) = centre + ρ (hu dᵤ, hv dᵥ)`
/// with `d = e + s τ` (`e` the side's outward direction, `τ` it turned a quarter clockwise, so the
/// wedge keeps the sheet's orientation). The offset direction is `N/|N|` with `N = σθ × σt`; at
/// the conical point N vanishes linearly, so `N/ρ` is used, which is analytic in `ρ` through 0:
/// for small ρ it is the mean of N's directional derivative along the ray (Gauss–Legendre, no
/// cancellation), for larger ρ the quotient itself.
struct Wedge {
    sheet: Arc<Sheet>,
    blow: Blow,
    e: [f64; 2],
}

const GL_X: [f64; 8] = [
    0.019855071751231856,
    0.10166676129318664,
    0.2372337950418355,
    0.4082826787521751,
    0.591717321247825,
    0.7627662049581645,
    0.8983332387068134,
    0.9801449282487681,
];
const GL_W: [f64; 8] = [
    0.05061426814518813,
    0.11119051722668724,
    0.15685332293894363,
    0.181341891689181,
    0.181341891689181,
    0.15685332293894363,
    0.11119051722668724,
    0.05061426814518813,
];

impl Wedge {
    /// The sheet's (u, v) displacement per unit ρ.
    fn dir(&self, s: f64) -> [f64; 2] {
        let tau = [self.e[1], -self.e[0]];
        [self.blow.hu * (self.e[0] + s * tau[0]), self.blow.hv * (self.e[1] + s * tau[1])]
    }
    fn point(&self, s: f64, rho: f64) -> (V3, V3) {
        let c = &self.sheet.c;
        let d = self.dir(s);
        let (t_c, dtdv) = self.sheet.time(self.blow_v());
        let (dth, dt) = (d[0], d[1] * dtdv);
        let (th, t) = (self.blow.u + rho * dth, t_c + rho * dt);
        let sp = &c.tool.spine;
        let spt = c.motion.apply(t, sp.point(th));
        let nr = if rho > 0.25 {
            let (n, _, _, _) = c.n_d1(th, t);
            scale(n, 1.0 / rho)
        } else {
            let mut acc = [0.0; 3];
            for k in 0..8 {
                let x = GL_X[k] * rho;
                let (_, a, b, _) = c.n_d1(self.blow.u + x * dth, t_c + x * dt);
                acc = add(acc, scale(add(scale(a, dth), scale(b, dt)), GL_W[k]));
            }
            acc
        };
        (spt, unit(nr))
    }
    /// The conical point's v in this sheet's own parameters.
    fn blow_v(&self) -> f64 {
        if self.sheet.sign > 0.0 {
            self.blow.v
        } else {
            1.0 - self.blow.v
        }
    }
}

impl Patch for Wedge {
    fn eval(&self, s: f64, rho: f64) -> V3 {
        let (p, n) = self.point(s, rho);
        add(p, scale(n, self.sheet.sign * self.sheet.c.tool.r))
    }
    fn domain(&self) -> [f64; 4] {
        [-1.0, 1.0, 0.0, 1.0]
    }
    fn normal_line(&self, s: f64, rho: f64) -> Option<V3> {
        Some(self.point(s, rho).1)
    }
    /// The sheet's own cusp function at the point the wedge maps to: off the conical point the
    /// wedge is a regular reparametrisation of the sheet, so their cuspidal edges coincide.
    fn cusp(&self, s: f64, rho: f64) -> Option<f64> {
        if rho <= 0.0 {
            return None;
        }
        let d = self.dir(s);
        let (t_c, dtdv) = self.sheet.time(self.blow_v());
        cusp::cusp_fn(&self.sheet.c, self.sheet.sign, self.blow.u + rho * d[0], t_c + rho * d[1] * dtdv)
    }
}

/// The patches of a canal sweep's raw boundary and how they are glued, with each patch's mesh
/// grid: the two sheets and two half-tubes, each cut into columns at the conical points' cells
/// (and the sheets into rows), the cells themselves into four wedges each, so every side is glued
/// to exactly one other side.
fn layout(c: &Arc<Ctx>, blows: &[Blow], base: (usize, usize, usize)) -> Result<(Vec<Box<dyn Patch>>, Vec<Glue>, Vec<(usize, usize)>), String> {
    let (nth, nt, ncap) = base;
    let sheet_p = Arc::new(Sheet { c: c.clone(), sign: 1.0 });
    let sheet_m = Arc::new(Sheet { c: c.clone(), sign: -1.0 });
    let cap1: Arc<dyn Patch> = Arc::new(Cap { c: c.clone(), end: true });
    let cap0: Arc<dyn Patch> = Arc::new(Cap { c: c.clone(), end: false });
    // u breaks: start in the widest gap between cells so no cell straddles the seam
    let mut cells: Vec<Blow> = blows.to_vec();
    cells.sort_by(|a, b| a.u.total_cmp(&b.u));
    let start = if cells.is_empty() {
        0.0
    } else {
        let mut best = (f64::NEG_INFINITY, 0.0);
        for i in 0..cells.len() {
            let a = cells[i].u + cells[i].hu;
            let b = if i + 1 < cells.len() { cells[i + 1].u - cells[i + 1].hu } else { cells[0].u - cells[0].hu + 2.0 * PI };
            if b - a > best.0 {
                best = (b - a, 0.5 * (a + b));
            }
        }
        best.1
    };
    let wrap = |u: f64| start + (u - start).rem_euclid(2.0 * PI);
    let mut ub = vec![start, start + 2.0 * PI];
    let mut vb = vec![0.0, 1.0];
    for b in &cells {
        let u = wrap(b.u);
        ub.push(u - b.hu);
        ub.push(u + b.hu);
        vb.push(b.v - b.hv);
        vb.push(b.v + b.hv);
    }
    ub.sort_by(f64::total_cmp);
    vb.sort_by(f64::total_cmp);
    vb.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
    let (nc, nr) = (ub.len() - 1, vb.len() - 1);
    let ucount: Vec<usize> = (0..nc).map(|i| ((nth as f64 * (ub[i + 1] - ub[i]) / (2.0 * PI)).round() as usize).max(6)).collect();
    let vcount: Vec<usize> = (0..nr).map(|j| ((nt as f64 * (vb[j + 1] - vb[j])).round() as usize).max(6)).collect();
    // the singular cell of each column (column, row) in the first sheet's rows
    let mut sing: Vec<(usize, usize, Blow)> = Vec::new();
    for b in &cells {
        let u = wrap(b.u);
        let ci = (0..nc).find(|&i| (ub[i] - (u - b.hu)).abs() < 1e-12).ok_or("conical cell column")?;
        let rj = (0..nr).find(|&j| (vb[j] - (b.v - b.hv)).abs() < 1e-12).ok_or("conical cell row")?;
        if (vb[rj + 1] - (b.v + b.hv)).abs() > 1e-12 {
            return Err("two conical points' cells overlap in time; they are not resolved apart".into());
        }
        sing.push((ci, rj, Blow { u, ..*b }));
    }
    let mut patches: Vec<Box<dyn Patch>> = Vec::new();
    let mut grids: Vec<(usize, usize)> = Vec::new();
    // ids: sheets [sheet][col][row] → Cell(id) or Wedges([ids; 4]) (right, top, left, bottom)
    #[derive(Clone, Copy)]
    enum Slot {
        Cell(usize),
        Wedges([usize; 4]),
    }
    let dirs = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
    let mut slots = vec![vec![vec![Slot::Cell(0); nr]; nc]; 2];
    let mut caps = [vec![0; nc], vec![0; nc]];
    // in ring order: S+, the half-tube at t1, S−, the half-tube at t0
    for (si, sh) in [&sheet_p, &sheet_m].into_iter().enumerate() {
        if si == 1 {
            for ci in 0..nc {
                caps[0][ci] = patches.len();
                patches.push(Box::new(Sub { inner: cap1.clone(), dom: [ub[ci], ub[ci + 1], 0.0, 1.0] }));
                grids.push((ucount[ci], ncap));
            }
        }
        for ci in 0..nc {
            for rj in 0..nr {
                // this sheet's own row: the second sheet runs v the other way
                let (v0, v1, vn) = if si == 0 { (vb[rj], vb[rj + 1], vcount[rj]) } else { (1.0 - vb[nr - rj], 1.0 - vb[nr - 1 - rj], vcount[nr - 1 - rj]) };
                let frow = if si == 0 { rj } else { nr - 1 - rj };
                if let Some(&(_, _, b)) = sing.iter().find(|x| x.0 == ci && x.1 == frow) {
                    let nrho = ((ucount[ci] + vn) / 2).max(8);
                    let mut ids = [0; 4];
                    for (k, e) in dirs.iter().enumerate() {
                        ids[k] = patches.len();
                        patches.push(Box::new(Wedge { sheet: sh.clone(), blow: b, e: *e }));
                        grids.push((if k % 2 == 0 { vn } else { ucount[ci] }, nrho));
                    }
                    slots[si][ci][rj] = Slot::Wedges(ids);
                } else {
                    slots[si][ci][rj] = Slot::Cell(patches.len());
                    let inner: Arc<dyn Patch> = sh.clone();
                    patches.push(Box::new(Sub { inner, dom: [ub[ci], ub[ci + 1], v0, v1] }));
                    grids.push((ucount[ci], vn));
                }
            }
        }
    }
    for ci in 0..nc {
        caps[1][ci] = patches.len();
        patches.push(Box::new(Sub { inner: cap0.clone(), dom: [ub[ci], ub[ci + 1], 0.0, 1.0] }));
        grids.push((ucount[ci], ncap));
    }
    // the side of a sheet slot facing direction k (0 right/U1, 1 top/V1, 2 left/U0, 3 bottom/V0)
    let side_of = |slot: Slot, k: usize| -> (usize, Side) {
        match slot {
            Slot::Cell(id) => (id, [Side::U1, Side::V1, Side::U0, Side::V0][k]),
            Slot::Wedges(ids) => (ids[k], Side::V1),
        }
    };
    let mut pairs: Vec<((usize, Side), (usize, Side))> = Vec::new();
    for si in 0..2 {
        for ci in 0..nc {
            for rj in 0..nr {
                let here = slots[si][ci][rj];
                pairs.push((side_of(here, 0), side_of(slots[si][(ci + 1) % nc][rj], 2)));
                if rj + 1 < nr {
                    pairs.push((side_of(here, 1), side_of(slots[si][ci][rj + 1], 3)));
                }
                if let Slot::Wedges(ids) = here {
                    for k in 0..4 {
                        pairs.push(((ids[k], Side::U0), (ids[(k + 1) % 4], Side::U1)));
                    }
                }
            }
        }
    }
    // sheets and half-tubes in a ring: S+ top → C1 → S− → C0 → S+ bottom
    for ci in 0..nc {
        pairs.push((side_of(slots[0][ci][nr - 1], 1), (caps[0][ci], Side::V0)));
        pairs.push(((caps[0][ci], Side::V1), side_of(slots[1][ci][0], 3)));
        pairs.push((side_of(slots[1][ci][nr - 1], 1), (caps[1][ci], Side::V0)));
        pairs.push(((caps[1][ci], Side::V1), side_of(slots[0][ci][0], 3)));
        pairs.push(((caps[0][ci], Side::U1), (caps[0][(ci + 1) % nc], Side::U0)));
        pairs.push(((caps[1][ci], Side::U1), (caps[1][(ci + 1) % nc], Side::U0)));
    }
    // the blown-up circles: a wedge of S+ meets the wedge of S− whose ray is opposite in (θ, t)
    for &(ci, rj, _) in &sing {
        let (Slot::Wedges(a), Slot::Wedges(b)) = (slots[0][ci][rj], slots[1][ci][nr - 1 - rj]) else {
            return Err("conical cell layout".into());
        };
        for k in 0..4 {
            // opposite in (θ, t) is (−dθ, −dt); the second sheet's v runs against t, so in its own
            // parameters the ray is (−du, +dv): right ↔ left, top ↔ top
            let m = [2, 1, 0, 3][k];
            pairs.push(((a[k], Side::V0), (b[m], Side::V0)));
        }
    }
    // the sense of each gluing, by evaluation: sides must match point for point one way
    let size = 1.0 + c.tool.spine.radius;
    let mut glue = Vec::new();
    for ((pa, a), (pb, b)) in pairs {
        let (da, db) = (patches[pa].domain(), patches[pb].domain());
        let gap = |flip: bool| {
            [0.13, 0.5, 0.87]
                .iter()
                .map(|&f| {
                    let x = side_point(da, a, f);
                    let y = side_point(db, b, if flip { 1.0 - f } else { f });
                    norm(sub(patches[pa].eval(x[0], x[1]), patches[pb].eval(y[0], y[1])))
                })
                .fold(0.0, f64::max)
        };
        let (g0, g1) = (gap(false), gap(true));
        let flip = g1 < g0;
        if g0.min(g1) > 1e-9 * size {
            return Err(format!("raw boundary layout: patches {pa} and {pb} do not meet along their glued sides (gap {:.1e})", g0.min(g1)));
        }
        glue.push(Glue { pa, a, pb, b, flip });
    }
    Ok((patches, glue, grids))
}

fn side_point(d: [f64; 4], s: Side, f: f64) -> [f64; 2] {
    match s {
        Side::U0 => [d[0], d[2] + f * (d[3] - d[2])],
        Side::U1 => [d[1], d[2] + f * (d[3] - d[2])],
        Side::V0 => [d[0] + f * (d[1] - d[0]), d[2]],
        Side::V1 => [d[0] + f * (d[1] - d[0]), d[3]],
    }
}

/// The raw boundary of a canal tool's sweep, with its exact membership test, and the mesh grid
/// of each of its patches (`base`, given the sweep's size: cells round the spine, along the
/// motion, across a half-tube).
pub fn raw_shell(
    tool: &CanalTool,
    motion: &CompoundMotion,
    t0: f64,
    t1: f64,
    base: &dyn Fn(f64) -> (usize, usize, usize),
) -> Result<(RawShell<'static>, Vec<(usize, usize)>), String> {
    let blows = check(tool, motion, t0, t1)?;
    let c = Arc::new(Ctx::new(*tool, motion.clone(), t0, t1));
    // size: the extent of the spine's sweep
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for j in 0..=64 {
        let t = t0 + (t1 - t0) * j as f64 / 64.0;
        for i in 0..32 {
            let p = tool.spine.point(2.0 * PI * i as f64 / 32.0);
            let x = c.motion.apply(t, p);
            for k in 0..3 {
                lo[k] = lo[k].min(x[k] - tool.r);
                hi[k] = hi[k].max(x[k] + tool.r);
            }
        }
    }
    let size = norm(sub(hi, lo));
    let (patches, glue, grids) = layout(&c, &blows, base(size))?;
    Ok((RawShell { patches, glue, inside: Box::new(move |x| swept_sd(&c, x)), size, free: Vec::new(), collapsed: Vec::new(), work_sd: None, embedded: 0..0 }, grids))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    // 0.7071 is the benchmark case's own number, not 1/√2
    #[allow(clippy::approx_constant)]
    fn a_conical_point_is_blown_up_into_a_closed_raw_boundary() {
        // the forward member of the crossed tumble: one spine point moves along the spine at
        // θ ≈ 5.9712, t ≈ 76°
        let (l, a, h) = (45f64.to_radians(), 20f64.to_radians(), 0.7071);
        let tool = CanalTool { spine: CircleSpine { centre: [3.0, 0.0, 2.0], axis: [0.0, 0.0, 1.0], radius: 1.0 }, r: 0.22 };
        let motion = CompoundMotion::new()
            .turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.7)
            .turn([0.0, h * l.cos(), h * l.sin()], [a.cos(), a.sin() * l.cos(), a.sin() * l.sin()], -1.0);
        let (t0, t1) = (-100f64.to_radians(), 100f64.to_radians());
        let blows = check(&tool, &motion, t0, t1).unwrap();
        assert_eq!(blows.len(), 1);
        assert!((blows[0].u - 5.971165).abs() < 1e-5 && ((t0 + blows[0].v * (t1 - t0)) - 1.326428).abs() < 1e-5, "{blows:?}");
        let (raw, grids) = raw_shell(&tool, &motion, t0, t1, &|_| (96, 48, 12)).unwrap();
        // 3 × 3 cells per sheet, the middle one as 4 wedges, and 3 columns per half-tube
        assert_eq!(raw.patches.len(), 2 * (8 + 4) + 2 * 3);
        let mesh = crate::patch::mesh(&raw, &grids).unwrap();
        // closed: every edge of the triangulation is shared by exactly two triangles
        let mut count = std::collections::HashMap::new();
        for t in &mesh.tris {
            for k in 0..3 {
                let (x, y) = (t[k], t[(k + 1) % 3]);
                *count.entry((x.min(y), x.max(y))).or_insert(0) += 1;
            }
        }
        assert!(count.values().all(|&n| n == 2), "the blown-up raw boundary is not closed");
        // the wedges meet the circle: S+ and S− agree there (checked by the layout) and the
        // circle is the tube's cross-section at the conical point, at distance r from the spine
        let w = raw.patches.iter().position(|p| p.domain() == [-1.0, 1.0, 0.0, 1.0]).unwrap();
        let th = blows[0].u;
        let t = t0 + blows[0].v * (t1 - t0);
        let centre = motion.apply(t, tool.spine.point(th));
        for s in [-1.0, -0.3, 0.4, 1.0] {
            let d = norm(sub(raw.patches[w].eval(s, 0.0), centre));
            assert!((d - tool.r).abs() < 1e-12, "{d}");
        }
    }

    #[test]
    fn sheet_derivatives_match_differences() {
        let tool = CanalTool { spine: CircleSpine { centre: [3.0, 0.0, 2.0], axis: [0.0, 0.0, 1.0], radius: 1.0 }, r: 0.22 };
        let motion = CompoundMotion::new().turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.7).turn([0.0, 0.5, 0.5], [0.94, 0.24, 0.24], -1.0);
        let c = Arc::new(Ctx::new(tool, motion, -1.0, 1.5));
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
