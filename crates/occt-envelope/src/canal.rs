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

impl Patch for Sheet {
    fn eval(&self, u: f64, v: f64) -> V3 {
        let t = if self.sign > 0.0 { self.c.t0 + v * (self.c.t1 - self.c.t0) } else { self.c.t1 - v * (self.c.t1 - self.c.t0) };
        let (s, n, _) = self.c.frame(u, t);
        add(s, scale(n, self.sign * self.c.tool.r))
    }
    fn domain(&self) -> [f64; 4] {
        [0.0, 2.0 * PI, 0.0, 1.0]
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

/// What a canal sweep needs checked before its raw boundary can be trusted.
pub fn check(tool: &CanalTool, motion: &CompoundMotion, t0: f64, t1: f64) -> Result<(), String> {
    let c = Ctx { tool: *tool, motion: motion.clone(), t0, t1 };
    // the spine's sweep must be regular: σ_θ × σ_t never vanishes, so the offsets are defined
    let n = 256;
    let mut worst = f64::INFINITY;
    let scale_ = tool.spine.radius.max(tool.r);
    for i in 0..n {
        for j in 0..=n {
            let th = 2.0 * PI * i as f64 / n as f64;
            let t = t0 + (t1 - t0) * j as f64 / n as f64;
            let cpt = tool.spine.point(th);
            let (_, st) = c.motion.apply_d1(t, cpt);
            let sth = c.motion.apply_vec(t, tool.spine.tangent(th));
            let k = norm(cross(sth, st)) / (norm(sth) * norm(st).max(1e-300));
            worst = worst.min(k * norm(st) / scale_);
        }
    }
    if worst < 1e-3 {
        return Err(format!(
            "the spine moves along itself somewhere (sin·speed {worst:.1e}): the envelope's sheets meet in a fold this construction does not trim"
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
