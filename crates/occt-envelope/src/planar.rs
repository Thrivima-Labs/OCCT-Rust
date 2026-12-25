//! The region a plane profile sweeps under a planar rigid motion, and its set operations with
//! other plane regions, as exact boundary loops.
//!
//! # Method
//!
//! The boundary of the region swept by a polygon `P` over `t ∈ [t0, t1]` lies on
//!
//! * the **trajectories** of its corners, `t ↦ M(t) v`;
//! * the **envelopes** of its sides: at each `t`, the one point of a side's line where the
//!   velocity runs along the side (the foot of the perpendicular from the instantaneous centre of
//!   rotation), while that point lies within the side;
//! * the sides of `P` at `t0` and at `t1` (none when the motion returns to where it began).
//!
//! These candidate curves are known exactly as functions of one parameter. They are cut at all
//! their mutual crossings (found on dense polylines and refined by Newton's method on the exact
//! curves) and at the places they join (known from the construction, so tangential joins are
//! never searched for). Every piece between two cuts is then either all boundary or all not: it
//! is kept when a point just to its left and a point just to its right classify differently
//! against the exact region (for the swept set: `min_t sd(M(t)^{-1} x, P) < 0`, minimised over
//! `t` by sampling and golden-section refinement). Checking three points along every piece
//! catches a missed cut. The kept pieces, oriented with the region on their left, chain into
//! loops: counter-clockwise outer boundaries and clockwise holes.
//!
//! A workpiece region (disk or polygon) adds its own boundary to the candidates, and the region
//! classified becomes the set operation of the two; the swept region of a closed motion with
//! a workpiece is how gear-generating cuts are made.

use crate::motion::{add, cross, dot, sub, unit, CompoundMotion, V3};
use std::f64::consts::PI;

pub type P2 = [f64; 2];

#[inline]
fn sub2(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}
#[inline]
fn add2(a: P2, b: P2) -> P2 {
    [a[0] + b[0], a[1] + b[1]]
}
#[inline]
fn sc2(a: P2, s: f64) -> P2 {
    [a[0] * s, a[1] * s]
}
#[inline]
fn dot2(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
#[inline]
fn cr2(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
#[inline]
fn len2(a: P2) -> f64 {
    dot2(a, a).sqrt()
}
#[inline]
fn perp(a: P2) -> P2 {
    [-a[1], a[0]]
}

/// A plane with a right-handed frame: 2D coordinates `(x, y)` are `origin + x·ex + y·ey`.
#[derive(Clone, Copy, Debug)]
pub struct Frame {
    pub origin: V3,
    pub ex: V3,
    pub ey: V3,
    pub normal: V3,
}

impl Frame {
    /// The frame with normal `n` and first axis `ex` (made square to `n`).
    pub fn new(origin: V3, normal: V3, ex: V3) -> Self {
        let n = unit(normal);
        let ex = unit(sub(ex, crate::motion::scale(n, dot(ex, n))));
        let ey = cross(n, ex);
        Frame { origin, ex, ey, normal: n }
    }
    pub fn to3(&self, p: P2) -> V3 {
        add(self.origin, add(crate::motion::scale(self.ex, p[0]), crate::motion::scale(self.ey, p[1])))
    }
    pub fn to2(&self, x: V3) -> P2 {
        let d = sub(x, self.origin);
        [dot(d, self.ex), dot(d, self.ey)]
    }
}

/// A planar motion seen in a frame's 2D coordinates.
#[derive(Clone, Debug)]
pub struct Motion2 {
    pub motion: CompoundMotion,
    pub frame: Frame,
}

impl Motion2 {
    pub fn pos(&self, t: f64, p: P2) -> P2 {
        self.frame.to2(self.motion.apply(t, self.frame.to3(p)))
    }
    pub fn pos_vel(&self, t: f64, p: P2) -> (P2, P2) {
        let (x, v) = self.motion.apply_d1(t, self.frame.to3(p));
        (self.frame.to2(x), [dot(v, self.frame.ex), dot(v, self.frame.ey)])
    }
    pub fn inverse(&self, t: f64, x: P2) -> P2 {
        self.frame.to2(self.motion.inverse(t, self.frame.to3(x)))
    }
    /// The angular rate about the frame's normal at `t`.
    pub fn omega(&self, t: f64) -> f64 {
        dot(self.motion.twist(t).0, self.frame.normal)
    }
}

/// A closed plane region given exactly.
#[derive(Clone, Debug)]
pub enum Region {
    /// The disk of centre `c` and radius `r`.
    Disk { c: P2, r: f64 },
    /// A simple polygon (either orientation).
    Polygon(Vec<P2>),
}

impl Region {
    /// Signed distance (negative inside).
    pub fn sd(&self, x: P2) -> f64 {
        match self {
            Region::Disk { c, r } => len2(sub2(x, *c)) - r,
            Region::Polygon(p) => polygon_sd(p, x),
        }
    }
}

/// Signed distance from `x` to the simple polygon `p` (negative inside).
pub fn polygon_sd(p: &[P2], x: P2) -> f64 {
    let n = p.len();
    let mut d2 = f64::INFINITY;
    let mut inside = false;
    for i in 0..n {
        let a = p[i];
        let b = p[(i + 1) % n];
        let e = sub2(b, a);
        let w = sub2(x, a);
        let l = dot2(e, e);
        let s = if l > 0.0 { (dot2(w, e) / l).clamp(0.0, 1.0) } else { 0.0 };
        let q = sub2(w, sc2(e, s));
        d2 = d2.min(dot2(q, q));
        if (a[1] > x[1]) != (b[1] > x[1]) {
            let xc = a[0] + (x[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if x[0] < xc {
                inside = !inside;
            }
        }
    }
    let d = d2.sqrt();
    if inside {
        -d
    } else {
        d
    }
}

/// How the swept region combines with a workpiece region.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    /// The workpiece less the swept region.
    Cut,
    /// What the two share.
    Common,
    /// Either.
    Fuse,
}

/// The kind of a candidate curve.
#[derive(Clone, Debug)]
enum Kind {
    /// A straight segment from `a` (s = 0) to `b` (s = 1).
    Seg { a: P2, b: P2 },
    /// A circle, parametrised by angle.
    Circle { c: P2, r: f64 },
    /// The path of a tool corner, parametrised by t.
    Traj { v: P2 },
    /// The envelope of the tool side from `a` to `b`, parametrised by t.
    Env { a: P2, b: P2 },
}

/// A candidate boundary curve on [s0, s1].
#[derive(Clone, Debug)]
struct Piece {
    kind: Kind,
    s0: f64,
    s1: f64,
    closed: bool,
}

/// The geometry of a kept boundary piece, for building its edge.
#[derive(Clone, Debug)]
pub enum EdgeGeom {
    /// A straight segment between the loop's vertices.
    Line,
    /// An arc of the circle of centre `c`, radius `r`, from angle `a0` to `a1` (a1 < a0 runs
    /// clockwise).
    Arc { c: P2, r: f64, a0: f64, a1: f64 },
    /// A curve known only as a function: evaluate with [`Boundary::eval`].
    Curve,
}

/// One edge of a boundary loop, run in the loop's direction from `start` to `end`.
#[derive(Clone, Debug)]
pub struct LoopEdge {
    pub start: P2,
    pub end: P2,
    pub geom: EdgeGeom,
    piece: usize,
    sa: f64,
    sb: f64,
}

/// The region's boundary: loops of edges, the region to the left of each.
#[derive(Clone, Debug)]
pub struct Boundary {
    pieces: Vec<Piece>,
    motion: Motion2,
    pub loops: Vec<Vec<LoopEdge>>,
    /// The scale of the problem (bounding size of the candidate curves).
    pub size: f64,
}

struct Ctx<'a> {
    m: &'a Motion2,
    samples: usize,
}

impl Ctx<'_> {
    /// The envelope point's side parameter λ at t (the foot of the instantaneous centre).
    fn env_lambda(&self, t: f64, a: P2, b: P2) -> f64 {
        let (pa, va) = self.m.pos_vel(t, a);
        let (pb, vb) = self.m.pos_vel(t, b);
        let n = perp(sub2(pb, pa));
        let den = dot2(sub2(vb, va), n);
        -dot2(va, n) / den
    }
}

impl Piece {
    fn pt(&self, m: &Motion2, s: f64) -> P2 {
        match &self.kind {
            Kind::Seg { a, b } => add2(*a, sc2(sub2(*b, *a), s)),
            Kind::Circle { c, r } => [c[0] + r * s.cos(), c[1] + r * s.sin()],
            Kind::Traj { v } => m.pos(s, *v),
            Kind::Env { a, b } => {
                let (pa, va) = m.pos_vel(s, *a);
                let (pb, vb) = m.pos_vel(s, *b);
                let e = sub2(pb, pa);
                let n = perp(e);
                let lam = -dot2(va, n) / dot2(sub2(vb, va), n);
                add2(pa, sc2(e, lam))
            }
        }
    }
    fn d1(&self, m: &Motion2, s: f64) -> P2 {
        match &self.kind {
            Kind::Seg { a, b } => sub2(*b, *a),
            Kind::Circle { r, .. } => [-r * s.sin(), r * s.cos()],
            Kind::Traj { v } => m.pos_vel(s, *v).1,
            Kind::Env { .. } => {
                // five-point stencil: truncation h⁴, rounding ε/h, both far under the fits' tolerance
                let h = 2e-4 * (self.s1 - self.s0).abs().max(1e-3);
                let f = |k: f64| self.pt(m, s + k * h);
                let num = add2(sub2(f(-2.0), f(2.0)), sc2(sub2(f(1.0), f(-1.0)), 8.0));
                sc2(num, 1.0 / (12.0 * h))
            }
        }
    }
    fn wrap(&self, s: f64) -> f64 {
        if self.closed {
            let r = self.s1 - self.s0;
            let mut x = s;
            while x > self.s1 {
                x -= r;
            }
            while x < self.s0 {
                x += r;
            }
            x
        } else {
            s
        }
    }
}

/// Errors of the planar construction.
#[derive(Debug, Clone)]
pub struct PlanarError(pub String);

impl std::fmt::Display for PlanarError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

type R<T> = Result<T, PlanarError>;

fn fail<T>(s: impl Into<String>) -> R<T> {
    Err(PlanarError(s.into()))
}

/// Minimum over t ∈ [t0, t1] of `g(t)`, by sampling and golden-section refinement of the lowest
/// local minima.
/// Whether `min_t g(t) < 0` over `[t0, t1]`, for `g` with `|g'| ≤ lip`: as [`min_over_t`] with
/// `n` samples, except that where `g` is positive the scan steps ahead as far as `g / lip` proves
/// it stays positive (never less than the uniform step), and it stops at the first negative
/// value. Where it steps uniformly it samples and refines the local minima as `min_over_t` does.
pub(crate) fn dips_below_zero(g: &dyn Fn(f64) -> f64, t0: f64, t1: f64, n: usize, lip: f64) -> bool {
    let h = (t1 - t0) / n as f64;
    let mut ts: Vec<f64> = Vec::new();
    let mut vals: Vec<f64> = Vec::new();
    let mut t = t0;
    loop {
        let v = g(t);
        if v < 0.0 {
            return true;
        }
        ts.push(t);
        vals.push(v);
        if t >= t1 {
            break;
        }
        // g ≥ v − lip·|Δt| > 0 for |Δt| < v / lip
        let step = if lip > 0.0 { (0.9 * v / lip).max(h) } else { t1 - t0 };
        t = (t + step).min(t1);
    }
    let m = ts.len() - 1;
    let mut mins: Vec<(f64, usize)> = (0..=m)
        .filter(|&k| (k == 0 || vals[k] <= vals[k - 1]) && (k == m || vals[k] <= vals[k + 1]))
        .map(|k| (vals[k], k))
        .collect();
    mins.sort_by(|a, b| a.0.total_cmp(&b.0));
    let gr = 0.5 * (5f64.sqrt() - 1.0);
    for &(_, k) in mins.iter().take(12) {
        let mut a = ts[k.saturating_sub(1)];
        let mut b = ts[(k + 1).min(m)];
        let mut c = b - gr * (b - a);
        let mut d = a + gr * (b - a);
        let mut gc = g(c);
        let mut gd = g(d);
        for _ in 0..80 {
            if gc < 0.0 || gd < 0.0 {
                return true;
            }
            if gc < gd {
                b = d;
                d = c;
                gd = gc;
                c = b - gr * (b - a);
                gc = g(c);
            } else {
                a = c;
                c = d;
                gc = gd;
                d = a + gr * (b - a);
                gd = g(d);
            }
            if (b - a).abs() <= 1e-15 * (t1 - t0).abs() {
                break;
            }
        }
        if gc < 0.0 || gd < 0.0 {
            return true;
        }
    }
    false
}

pub(crate) fn min_over_t(g: &dyn Fn(f64) -> f64, t0: f64, t1: f64, n: usize) -> f64 {
    let h = (t1 - t0) / n as f64;
    let vals: Vec<f64> = (0..=n).map(|k| g(if k == n { t1 } else { t0 + h * k as f64 })).collect();
    let mut best = vals.iter().cloned().fold(f64::INFINITY, f64::min);
    // local minima, lowest first
    let mut mins: Vec<(f64, usize)> = (0..=n)
        .filter(|&k| (k == 0 || vals[k] <= vals[k - 1]) && (k == n || vals[k] <= vals[k + 1]))
        .map(|k| (vals[k], k))
        .collect();
    mins.sort_by(|a, b| a.0.total_cmp(&b.0));
    let spread = vals.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - best;
    for &(v, k) in mins.iter().take(12) {
        if v > best + 0.05 * spread + 1e-300 && v > 0.0 && best < 0.0 {
            break;
        }
        let mut a = if k == 0 { t0 } else { t0 + h * (k - 1) as f64 };
        let mut b = if k == n { t1 } else { (t0 + h * (k + 1) as f64).min(t1) };
        let gr = 0.5 * (5f64.sqrt() - 1.0);
        let mut c = b - gr * (b - a);
        let mut d = a + gr * (b - a);
        let mut gc = g(c);
        let mut gd = g(d);
        for _ in 0..80 {
            if gc < gd {
                b = d;
                d = c;
                gd = gc;
                c = b - gr * (b - a);
                gc = g(c);
            } else {
                a = c;
                c = d;
                gc = gd;
                d = a + gr * (b - a);
                gd = g(d);
            }
            if (b - a).abs() < 1e-15 * (t1 - t0).abs().max(1.0) {
                break;
            }
        }
        best = best.min(gc).min(gd).min(g(a)).min(g(b));
    }
    best
}

/// The parameters at which `f` changes sign on a sampled grid, refined by bisection.
fn sign_changes(f: &dyn Fn(f64) -> f64, t0: f64, t1: f64, n: usize) -> Vec<f64> {
    let h = (t1 - t0) / n as f64;
    let mut out = Vec::new();
    let mut ta = t0;
    let mut fa = f(t0);
    for k in 1..=n {
        let tb = if k == n { t1 } else { t0 + h * k as f64 };
        let fb = f(tb);
        if (fa < 0.0) != (fb < 0.0) {
            let (mut a, mut b, mut va) = (ta, tb, fa);
            for _ in 0..200 {
                let m = 0.5 * (a + b);
                if m <= a || m >= b {
                    break;
                }
                let vm = f(m);
                if vm == 0.0 {
                    a = m;
                    b = m;
                    break;
                }
                if (vm < 0.0) == (va < 0.0) {
                    a = m;
                    va = vm;
                } else {
                    b = m;
                }
            }
            out.push(0.5 * (a + b));
        }
        ta = tb;
        fa = fb;
    }
    let _ = fa;
    out
}

/// Builds the boundary of the region a polygon `tool` sweeps under `m` over [t0, t1], combined
/// with `work` by `op` when a workpiece is given.
pub fn swept_region(m: &Motion2, tool: &[P2], t0: f64, t1: f64, work: Option<(&Region, Op)>) -> R<Boundary> {
    if tool.len() < 3 {
        return fail("the tool's profile has fewer than three corners");
    }
    if t1 <= t0 {
        return fail("the motion's range is empty");
    }
    // size and sampling
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    let mut grow = |p: P2| {
        for c in 0..2 {
            lo[c] = lo[c].min(p[c]);
            hi[c] = hi[c].max(p[c]);
        }
    };
    let coarse = 2048;
    let mut max_speed: f64 = 0.0;
    for k in 0..=coarse {
        let t = t0 + (t1 - t0) * k as f64 / coarse as f64;
        for &v in tool {
            let (p, vel) = m.pos_vel(t, v);
            grow(p);
            max_speed = max_speed.max(len2(vel));
        }
        let w = m.omega(t);
        if w.abs() < 1e-9 {
            return fail("the motion stops turning within its range, where the sides' envelopes are not single points");
        }
    }
    if let Some((Region::Disk { c, r }, _)) = work {
        grow([c[0] - r, c[1] - r]);
        grow([c[0] + r, c[1] + r]);
    }
    if let Some((Region::Polygon(p), _)) = work {
        for &q in p {
            grow(q);
        }
    }
    let size = len2(sub2(hi, lo)).max(1e-300);
    // samples so that a corner moves under size/4000 between samples
    let path = max_speed * (t1 - t0);
    let samples = ((path / size * 4000.0).ceil() as usize).clamp(4000, 400_000);
    let ctx = Ctx { m, samples };
    let closed_motion = m.motion.returns(t0, t1, size);

    let n = tool.len();
    let mut pieces: Vec<Piece> = Vec::new();
    // joins known by construction: (piece, s) cut points
    let mut cuts: Vec<Vec<f64>> = Vec::new();
    let traj0 = pieces.len();
    for &v in tool {
        pieces.push(Piece { kind: Kind::Traj { v }, s0: t0, s1: t1, closed: closed_motion });
        cuts.push(Vec::new());
    }
    let mut seg_index = vec![[usize::MAX; 2]; n];
    if !closed_motion {
        for (end, &t) in [t0, t1].iter().enumerate() {
            for i in 0..n {
                let a = m.pos(t, tool[i]);
                let b = m.pos(t, tool[(i + 1) % n]);
                seg_index[i][end] = pieces.len();
                pieces.push(Piece { kind: Kind::Seg { a, b }, s0: 0.0, s1: 1.0, closed: false });
                cuts.push(Vec::new());
            }
        }
    }
    // envelopes of the sides
    for i in 0..n {
        let a = tool[i];
        let b = tool[(i + 1) % n];
        let lam = |t: f64| ctx.env_lambda(t, a, b);
        let mut ev: Vec<f64> = vec![t0];
        ev.extend(sign_changes(&lam, t0, t1, ctx.samples));
        ev.extend(sign_changes(&|t| lam(t) - 1.0, t0, t1, ctx.samples));
        ev.push(t1);
        ev.sort_by(|x, y| x.total_cmp(y));
        ev.dedup_by(|x, y| (*x - *y).abs() <= 1e-14 * (t1 - t0));
        for w in ev.windows(2) {
            let (ta, tb) = (w[0], w[1]);
            if tb - ta <= 1e-12 * (t1 - t0) {
                continue;
            }
            let l = lam(0.5 * (ta + tb));
            if !(0.0..=1.0).contains(&l) {
                continue;
            }
            // a side whose envelope point stays at one of its ends (the side passes through the
            // centre of rotation) adds nothing to that corner's path
            let side = len2(sub2(b, a));
            let stuck = |end: f64| (0..=8).all(|j| (lam(ta + (tb - ta) * j as f64 / 8.0) - end).abs() * side <= 1e-9 * size);
            if stuck(0.0) || stuck(1.0) {
                continue;
            }
            let idx = pieces.len();
            let whole = closed_motion && ta == t0 && tb == t1;
            pieces.push(Piece { kind: Kind::Env { a, b }, s0: ta, s1: tb, closed: whole });
            cuts.push(Vec::new());
            // where it joins: a corner's path (λ = 0 or 1) or an end side (t0, t1)
            for &(t, at_end) in &[(ta, 0usize), (tb, 1usize)] {
                let l = lam(t);
                let at_motion_end = (t == t0) || (t == t1);
                if at_motion_end && !closed_motion {
                    let si = seg_index[i][if t == t0 { 0 } else { 1 }];
                    cuts[si].push(l.clamp(0.0, 1.0));
                } else if !at_motion_end {
                    let corner = if (l - 0.0).abs() < (l - 1.0).abs() { i } else { (i + 1) % n };
                    cuts[traj0 + corner].push(t);
                }
                let _ = (idx, at_end);
            }
        }
    }
    // the workpiece's boundary
    if let Some((reg, _)) = work {
        match reg {
            Region::Disk { c, r } => {
                pieces.push(Piece { kind: Kind::Circle { c: *c, r: *r }, s0: 0.0, s1: 2.0 * PI, closed: true });
                cuts.push(Vec::new());
            }
            Region::Polygon(p) => {
                for i in 0..p.len() {
                    pieces.push(Piece {
                        kind: Kind::Seg { a: p[i], b: p[(i + 1) % p.len()] },
                        s0: 0.0,
                        s1: 1.0,
                        closed: false,
                    });
                    cuts.push(Vec::new());
                }
            }
        }
    }

    // a steady turn (one turn about a line square to the plane): every corner's path and every
    // side's envelope is a circle about the centre, swept at the turn's rate; take them as
    // circles parametrised by angle, so their edges are exact arcs and curves on one circle (the
    // corners of a symmetric tool) are recognised as such
    if let Some((c, w)) = steady_turn(m) {
        for (pi, pc) in pieces.iter_mut().enumerate() {
            let p0 = match pc.kind {
                Kind::Traj { v } => v,
                Kind::Env { a, b } => {
                    // the foot of the perpendicular from the centre on the side's line
                    let e = sub2(b, a);
                    add2(a, sc2(e, dot2(sub2(c, a), e) / dot2(e, e)))
                }
                _ => continue,
            };
            let r = len2(sub2(p0, c));
            if r <= 1e-12 * size {
                continue;
            }
            let a0 = (p0[1] - c[1]).atan2(p0[0] - c[0]);
            let ang = |t: f64| a0 + w * t;
            let (s0, s1) = if pc.closed {
                (ang(pc.s0), ang(pc.s0) + 2.0 * PI)
            } else if w > 0.0 {
                (ang(pc.s0), ang(pc.s1))
            } else {
                (ang(pc.s1), ang(pc.s0))
            };
            for x in &mut cuts[pi] {
                *x = ang(*x);
            }
            *pc = Piece { kind: Kind::Circle { c, r }, s0, s1, closed: pc.closed };
            let pc = &*pc;
            for x in &mut cuts[pi] {
                *x = pc.wrap(*x);
            }
        }
    }

    // polylines
    let step = size / 3000.0;
    let polys: Vec<Vec<(f64, P2)>> = pieces
        .iter()
        .map(|pc| {
            let k = match pc.kind {
                Kind::Seg { .. } => 1,
                _ => {
                    // estimate length
                    let mut l = 0.0;
                    let mut prev = pc.pt(m, pc.s0);
                    for j in 1..=256 {
                        let q = pc.pt(m, pc.s0 + (pc.s1 - pc.s0) * j as f64 / 256.0);
                        l += len2(sub2(q, prev));
                        prev = q;
                    }
                    ((l / step).ceil() as usize).clamp(64, 1_000_000)
                }
            };
            (0..=k)
                .map(|j| {
                    let s = if j == k { pc.s1 } else { pc.s0 + (pc.s1 - pc.s0) * j as f64 / k as f64 };
                    (s, pc.pt(m, s))
                })
                .collect()
        })
        .collect();
    // a curve that runs over another (corners of a symmetric tool on one path, a side's envelope
    // on a circle another side's also runs on) is one candidate, not two: keep the first. Where
    // it runs over it along a stretch only, the stretch ends where one of the two ends (both are
    // analytic: curves that agree along an interval agree as far as both run), so each is cut
    // where the other's ends lie on it, and the later one's stretches lying on the first are
    // dropped (`dead_spans`)
    let mut dead = vec![false; pieces.len()];
    let mut dead_spans: Vec<Vec<(f64, f64)>> = vec![Vec::new(); pieces.len()];
    {
        let mut vgrid: std::collections::HashMap<(i64, i64), Vec<(usize, usize)>> = std::collections::HashMap::new();
        let vc = step * 4.0;
        let key = |p: P2| ((p[0] / vc).floor() as i64, (p[1] / vc).floor() as i64);
        for (pi, pl) in polys.iter().enumerate() {
            for (j, q) in pl.iter().enumerate() {
                vgrid.entry(key(q.1)).or_default().push((pi, j));
            }
        }
        let project = |pa: usize, q: P2| -> Option<f64> {
            let (kx, ky) = key(q);
            let mut best: Option<(f64, f64)> = None;
            for gx in kx - 1..=kx + 1 {
                for gy in ky - 1..=ky + 1 {
                    if let Some(l) = vgrid.get(&(gx, gy)) {
                        for &(pi, j) in l {
                            if pi == pa {
                                let d = len2(sub2(polys[pi][j].1, q));
                                if best.is_none_or(|b| d < b.0) {
                                    best = Some((d, polys[pi][j].0));
                                }
                            }
                        }
                    }
                }
            }
            let (_, mut s) = best?;
            let pc = &pieces[pa];
            for _ in 0..30 {
                let d = pc.d1(m, s);
                let r = sub2(pc.pt(m, s), q);
                let dd = dot2(d, d);
                if dd < 1e-300 {
                    break;
                }
                s = pc.wrap(s - dot2(r, d) / dd);
                if !pc.closed {
                    s = s.clamp(pc.s0, pc.s1);
                }
            }
            (len2(sub2(pc.pt(m, s), q)) < 1e-9 * size).then_some(s)
        };
        let on_piece = |pa: usize, q: P2| project(pa, q).is_some();
        for b in 0..pieces.len() {
            if matches!(pieces[b].kind, Kind::Seg { .. }) {
                continue;
            }
            for a in 0..b {
                if dead[a] || matches!(pieces[a].kind, Kind::Seg { .. }) {
                    continue;
                }
                let pl = &polys[b];
                let probe: Vec<P2> = (0..=32).map(|k| pl[(pl.len() - 1) * k / 32].1).collect();
                let hits = probe.iter().filter(|&&q| on_piece(a, q)).count();
                if hits == probe.len() {
                    // b lies on a: drop b when a covers it
                    dead[b] = true;
                    break;
                } else if hits >= 2 {
                    // the ends of each that lie on the other cut it there
                    let ends_of = |pc: &Piece| -> Vec<P2> {
                        if pc.closed { Vec::new() } else { vec![pc.pt(m, pc.s0), pc.pt(m, pc.s1)] }
                    };
                    let inside = |pc: &Piece, s: f64| pc.closed || (s > pc.s0 && s < pc.s1);
                    for q in ends_of(&pieces[b]) {
                        if let Some(s) = project(a, q).filter(|&s| inside(&pieces[a], s)) {
                            cuts[a].push(pieces[a].wrap(s));
                        }
                    }
                    let mut on_b: Vec<f64> = Vec::new();
                    for q in ends_of(&pieces[a]) {
                        if let Some(s) = project(b, q).filter(|&s| inside(&pieces[b], s)) {
                            let s = pieces[b].wrap(s);
                            cuts[b].push(s);
                            on_b.push(s);
                        }
                    }
                    // b's stretches between its ends and those cuts, kept off a or dropped on it
                    let pb = &pieces[b];
                    on_b.sort_by(|x, y| x.total_cmp(y));
                    let mut spans: Vec<(f64, f64)> = Vec::new();
                    if pb.closed {
                        for k in 0..on_b.len() {
                            let hi = if k + 1 < on_b.len() { on_b[k + 1] } else { on_b[0] + (pb.s1 - pb.s0) };
                            spans.push((on_b[k], hi));
                        }
                    } else {
                        let mut prev = pb.s0;
                        for &x in &on_b {
                            spans.push((prev, x));
                            prev = x;
                        }
                        spans.push((prev, pb.s1));
                    }
                    let mut dropped = 0;
                    for (lo, hi) in spans {
                        let probes = [0.25, 0.5, 0.75].map(|f| pb.pt(m, pb.wrap(lo + (hi - lo) * f)));
                        let on = probes.iter().filter(|&&q| on_piece(a, q)).count();
                        if on == 3 {
                            dead_spans[b].push((lo, hi));
                            dropped += 1;
                        } else if on != 0 {
                            return fail("two candidate curves run over each other in part, and the stretch is not bounded by their ends");
                        }
                    }
                    if dropped == 0 && hits > 4 {
                        return fail("two candidate curves run over each other in part, which the trimming cannot split");
                    }
                }
            }
        }
    }
    // a piece whose image is a single point (a corner at the centre of a turn) bounds nothing
    for (pi, pl) in polys.iter().enumerate() {
        let l: f64 = pl.windows(2).map(|w| len2(sub2(w[1].1, w[0].1))).sum();
        if l < 1e-9 * size {
            dead[pi] = true;
        }
    }
    // a parameter within a stretch dropped as lying on an earlier curve
    let in_dead = |pi: usize, s: f64| {
        let pc = &pieces[pi];
        dead_spans[pi].iter().any(|&(lo, hi)| {
            let x = if pc.closed { lo + (s - lo).rem_euclid(pc.s1 - pc.s0) } else { s };
            x > lo && x < hi
        })
    };
    // crossings by grid
    let cell = step * 8.0;
    let mut grid: std::collections::HashMap<(i64, i64), Vec<(usize, usize)>> = std::collections::HashMap::new();
    for (pi, pl) in polys.iter().enumerate() {
        if dead[pi] {
            continue;
        }
        for j in 0..pl.len() - 1 {
            if in_dead(pi, 0.5 * (pl[j].0 + pl[j + 1].0)) {
                continue;
            }
            let (a, b) = (pl[j].1, pl[j + 1].1);
            let x0 = (a[0].min(b[0]) / cell).floor() as i64;
            let x1 = (a[0].max(b[0]) / cell).floor() as i64;
            let y0 = (a[1].min(b[1]) / cell).floor() as i64;
            let y1 = (a[1].max(b[1]) / cell).floor() as i64;
            for gx in x0..=x1 {
                for gy in y0..=y1 {
                    grid.entry((gx, gy)).or_default().push((pi, j));
                }
            }
        }
    }
    let join_tol = 1e-6 * size;
    let mut seen = std::collections::HashSet::new();
    let mut crossings: Vec<(usize, f64, usize, f64)> = Vec::new();
    for list in grid.values() {
        for x in 0..list.len() {
            for y in x + 1..list.len() {
                let (pa, ja) = list[x];
                let (pb, jb) = list[y];
                if pa == pb && (ja as isize - jb as isize).abs() <= 1 {
                    continue;
                }
                let key = if (pa, ja) < (pb, jb) { (pa, ja, pb, jb) } else { (pb, jb, pa, ja) };
                if !seen.insert(key) {
                    continue;
                }
                let (a0, a1) = (polys[pa][ja], polys[pa][ja + 1]);
                let (b0, b1) = (polys[pb][jb], polys[pb][jb + 1]);
                let da = sub2(a1.1, a0.1);
                let db = sub2(b1.1, b0.1);
                let den = cr2(da, db);
                if den.abs() < 1e-300 {
                    continue;
                }
                let w = sub2(b0.1, a0.1);
                let u = cr2(w, db) / den;
                let v = cr2(w, da) / den;
                if !(-1e-9..=1.0 + 1e-9).contains(&u) || !(-1e-9..=1.0 + 1e-9).contains(&v) {
                    continue;
                }
                let sa = a0.0 + (a1.0 - a0.0) * u;
                let sb = b0.0 + (b1.0 - b0.0) * v;
                crossings.push((pa, sa, pb, sb));
            }
        }
    }
    // refine by Newton and keep transversal crossings away from known joins and piece ends
    let mut joins: Vec<P2> = Vec::new();
    for (pi, pc) in pieces.iter().enumerate() {
        if !pc.closed {
            joins.push(pc.pt(m, pc.s0));
            joins.push(pc.pt(m, pc.s1));
        }
        for &s in &cuts[pi] {
            joins.push(pc.pt(m, s));
        }
    }
    let near_join = |p: P2| joins.iter().any(|q| len2(sub2(p, *q)) < join_tol);
    for (pa, sa0, pb, sb0) in crossings {
        let (a, b) = (&pieces[pa], &pieces[pb]);
        let (mut sa, mut sb) = (sa0, sb0);
        let mut ok = false;
        for _ in 0..50 {
            let f = sub2(a.pt(m, sa), b.pt(m, sb));
            if len2(f) < 1e-13 * size {
                ok = true;
                break;
            }
            let ja = a.d1(m, sa);
            let jb = b.d1(m, sb);
            // solve ja·dsa − jb·dsb = −f
            let det = -cr2(ja, jb);
            if det.abs() < 1e-300 {
                break;
            }
            let dsa = (-f[0] * -jb[1] - -jb[0] * -f[1]) / det;
            let dsb = (ja[0] * -f[1] - ja[1] * -f[0]) / det;
            sa += dsa;
            sb += dsb;
        }
        if !ok {
            let f = sub2(a.pt(m, sa), b.pt(m, sb));
            ok = len2(f) < 1e-10 * size;
        }
        let in_a = a.closed || (sa >= a.s0 - 1e-12 && sa <= a.s1 + 1e-12);
        let in_b = b.closed || (sb >= b.s0 - 1e-12 && sb <= b.s1 + 1e-12);
        if !ok || !in_a || !in_b {
            continue;
        }
        let p = a.pt(m, sa);
        if near_join(p) {
            continue;
        }
        cuts[pa].push(a.wrap(sa.clamp(if a.closed { f64::MIN } else { a.s0 }, if a.closed { f64::MAX } else { a.s1 })));
        cuts[pb].push(b.wrap(sb.clamp(if b.closed { f64::MIN } else { b.s0 }, if b.closed { f64::MAX } else { b.s1 })));
    }

    // classification
    // only the sign is asked for: whether the point is in the swept set (the tool's signed
    // distance dips below zero at some t; the pulled-back point moves no faster than the speed
    // bound, and the signed distance is 1-Lipschitz in it), then in the result
    let swept_in = |x: P2| {
        let lip = occt_motion::RigidMotion::speed_bound(&m.motion, m.frame.to3(x), t0, t1).unwrap_or(f64::INFINITY);
        dips_below_zero(&|t| polygon_sd(tool, m.inverse(t, x)), t0, t1, ctx.samples.min(20000), lip)
    };
    let region_in = |x: P2| -> bool {
        match work {
            None => swept_in(x),
            Some((w, Op::Cut)) => w.sd(x) < 0.0 && !swept_in(x),
            Some((w, Op::Common)) => w.sd(x) < 0.0 && swept_in(x),
            Some((w, Op::Fuse)) => w.sd(x) < 0.0 || swept_in(x),
        }
    };
    let eps = 2e-7 * size;
    struct Sub {
        piece: usize,
        sa: f64,
        sb: f64,
    }
    let mut kept: Vec<Sub> = Vec::new();
    for (pi, pc) in pieces.iter().enumerate() {
        if dead[pi] {
            continue;
        }
        if cuts[pi].len() > 20_000 {
            return fail("a candidate curve is cut in too many places: curves run along each other");
        }
        let mut cs: Vec<f64> = cuts[pi].clone();
        cs.retain(|&s| pc.closed || (s > pc.s0 && s < pc.s1));
        cs.sort_by(|x, y| x.total_cmp(y));
        let span = pc.s1 - pc.s0;
        cs.dedup_by(|x, y| (*x - *y).abs() <= 1e-13 * span.abs().max(1.0));
        let mut bounds: Vec<(f64, f64)> = Vec::new();
        if pc.closed {
            if cs.is_empty() {
                bounds.push((pc.s0, pc.s1));
            } else {
                for k in 0..cs.len() {
                    let a = cs[k];
                    let b = if k + 1 < cs.len() { cs[k + 1] } else { cs[0] + span };
                    bounds.push((a, b));
                }
            }
        } else {
            let mut prev = pc.s0;
            for &s in &cs {
                bounds.push((prev, s));
                prev = s;
            }
            bounds.push((prev, pc.s1));
        }
        for (a, b) in bounds {
            if (b - a).abs() <= 1e-13 * span.abs().max(1.0) || in_dead(pi, 0.5 * (a + b)) {
                continue;
            }
            let mut verdicts = Vec::new();
            for &f in &[0.5, 0.25, 0.75] {
                let s = pc.wrap(a + (b - a) * f);
                let p = pc.pt(m, s);
                let d = pc.d1(m, s);
                let dl = len2(d);
                if dl < 1e-300 {
                    continue;
                }
                let nl = sc2(perp(d), 1.0 / dl);
                let left = region_in(add2(p, sc2(nl, eps)));
                let right = region_in(sub2(p, sc2(nl, eps)));
                // keep with direction: +1 region on the left, -1 on the right, 0 not boundary
                let v = match (left, right) {
                    (true, false) => 1,
                    (false, true) => -1,
                    _ => 0,
                };
                verdicts.push(v);
            }
            if verdicts.is_empty() {
                continue;
            }
            if verdicts.iter().any(|&v| v != verdicts[0]) {
                return fail(format!(
                    "a boundary piece classifies differently along its length ({verdicts:?}): a crossing was missed"
                ));
            }
            match verdicts[0] {
                1 => kept.push(Sub { piece: pi, sa: a, sb: b }),
                -1 => kept.push(Sub { piece: pi, sa: b, sb: a }),
                _ => {}
            }
        }
    }
    if kept.is_empty() {
        return fail("the region is empty");
    }
    // chain
    let ends: Vec<(P2, P2)> = kept
        .iter()
        .map(|k| {
            let pc = &pieces[k.piece];
            (pc.pt(m, pc.wrap(k.sa)), pc.pt(m, pc.wrap(k.sb)))
        })
        .collect();
    let chain_tol = 1e-7 * size;
    let mut used = vec![false; kept.len()];
    let mut loops: Vec<Vec<LoopEdge>> = Vec::new();
    for start in 0..kept.len() {
        if used[start] {
            continue;
        }
        let mut lp: Vec<usize> = vec![start];
        used[start] = true;
        let mut cur = start;
        loop {
            let endp = ends[cur].1;
            if len2(sub2(endp, ends[start].0)) < chain_tol && lp.len() > 1 {
                break;
            }
            if len2(sub2(endp, ends[start].0)) < chain_tol && lp.len() == 1 {
                // a closed curve by itself
                break;
            }
            let cands: Vec<usize> =
                (0..kept.len()).filter(|&k| !used[k] && len2(sub2(ends[k].0, endp)) < chain_tol).collect();
            let next = match cands.len() {
                0 => {
                    if len2(sub2(endp, ends[start].0)) < chain_tol {
                        break;
                    }
                    return fail(format!(
                        "the boundary does not close: a piece ends at ({:.6}, {:.6}) with nothing to follow",
                        endp[0], endp[1]
                    ));
                }
                1 => cands[0],
                _ => {
                    // first outgoing piece clockwise from the reversed incoming direction
                    let kc = &kept[cur];
                    let pc = &pieces[kc.piece];
                    let din = {
                        let d = pc.d1(m, pc.wrap(kc.sb));
                        if kc.sb > kc.sa { d } else { sc2(d, -1.0) }
                    };
                    let back = sc2(din, -1.0);
                    let ang = |k: usize| {
                        let kk = &kept[k];
                        let p = &pieces[kk.piece];
                        let d = p.d1(m, p.wrap(kk.sa));
                        let d = if kk.sb > kk.sa { d } else { sc2(d, -1.0) };
                        // clockwise angle from back to d in (0, 2π]
                        let a = cr2(d, back).atan2(dot2(back, d));
                        if a <= 0.0 { a + 2.0 * PI } else { a }
                    };
                    *cands.iter().min_by(|&&x, &&y| ang(x).total_cmp(&ang(y))).unwrap()
                }
            };
            used[next] = true;
            lp.push(next);
            cur = next;
            if lp.len() > kept.len() {
                return fail("the boundary chains without closing");
            }
        }
        // merge consecutive pieces of the same curve
        let mut edges: Vec<LoopEdge> = Vec::new();
        for &k in &lp {
            let kk = &kept[k];
            if let Some(last) = edges.last_mut() {
                let same = last.piece == kk.piece
                    && ((last.sb - kk.sa).abs() < 1e-13 * (1.0 + last.sb.abs())
                        || pieces[kk.piece].closed && {
                            let span = pieces[kk.piece].s1 - pieces[kk.piece].s0;
                            ((last.sb - kk.sa).abs() - span).abs() < 1e-12 * span.abs().max(1.0)
                        })
                    && (last.sb - last.sa).signum() == (kk.sb - kk.sa).signum();
                if same {
                    let shift = kk.sa - last.sb;
                    // continue the parameter past a closed curve's seam
                    let sb = kk.sb - shift;
                    last.sb = sb;
                    last.end = ends[k].1;
                    continue;
                }
            }
            edges.push(LoopEdge { start: ends[k].0, end: ends[k].1, geom: EdgeGeom::Curve, piece: kk.piece, sa: kk.sa, sb: kk.sb });
        }
        // merge across the loop's start
        if edges.len() > 1 {
            let (f, l) = (&edges[0], &edges[edges.len() - 1]);
            let span = pieces[f.piece].s1 - pieces[f.piece].s0;
            if f.piece == l.piece
                && (f.sb - f.sa).signum() == (l.sb - l.sa).signum()
                && ((l.sb - f.sa).abs() < 1e-13 * (1.0 + l.sb.abs())
                    || pieces[f.piece].closed && ((l.sb - f.sa).abs() - span).abs() < 1e-12 * span.abs().max(1.0))
            {
                let first = edges.remove(0);
                let last = edges.last_mut().unwrap();
                let shift = first.sa - last.sb;
                last.sb = first.sb - shift;
                last.end = first.end;
            }
        }
        for e in &mut edges {
            e.geom = match pieces[e.piece].kind {
                Kind::Seg { .. } => EdgeGeom::Line,
                Kind::Circle { c, r } => EdgeGeom::Arc { c, r, a0: e.sa, a1: e.sb },
                _ => EdgeGeom::Curve,
            };
        }
        loops.push(edges);
    }
    Ok(Boundary { pieces, motion: m.clone(), loops, size })
}

impl Boundary {
    /// The point of loop edge `e` at fraction `w ∈ [0, 1]` along it (in its direction).
    pub fn eval(&self, e: &LoopEdge, w: f64) -> P2 {
        let pc = &self.pieces[e.piece];
        if w <= 0.0 {
            return e.start;
        }
        if w >= 1.0 {
            return e.end;
        }
        pc.pt(&self.motion, pc.wrap(e.sa + (e.sb - e.sa) * w))
    }

    /// The signed area of a loop (positive counter-clockwise), by Gauss–Legendre on each edge.
    pub fn loop_area(&self, lp: &[LoopEdge]) -> f64 {
        let (xs, ws) = gauss16();
        let mut a = 0.0;
        for e in lp {
            let pc = &self.pieces[e.piece];
            // subdivide long edges
            let k = 64;
            for j in 0..k {
                let (u0, u1) = (j as f64 / k as f64, (j + 1) as f64 / k as f64);
                for (x, w) in xs.iter().zip(ws.iter()) {
                    let u = u0 + (u1 - u0) * 0.5 * (x + 1.0);
                    let s = pc.wrap(e.sa + (e.sb - e.sa) * u);
                    let p = pc.pt(&self.motion, s);
                    let d = sc2(pc.d1(&self.motion, s), e.sb - e.sa);
                    a += 0.5 * cr2(p, d) * w * 0.5 * (u1 - u0);
                }
            }
        }
        a
    }
}

/// The centre and signed rate of a motion that is one turn about a line square to the frame's
/// plane (a steady planar motion, as [`CompoundMotion::simplified`] leaves one).
fn steady_turn(m: &Motion2) -> Option<(P2, f64)> {
    let [crate::motion::Step::Turn { origin, axis, rate }] = m.motion.steps.as_slice() else { return None };
    let u = unit(*axis);
    let c = cross(u, m.frame.normal);
    if dot(c, c).sqrt() > 1e-14 {
        return None;
    }
    Some((m.frame.to2(*origin), rate * dot(u, m.frame.normal)))
}

/// 16-point Gauss–Legendre nodes and weights on [−1, 1].
pub fn gauss16() -> ([f64; 16], [f64; 16]) {
    let x = [
        -0.989_400_934_991_649_9,
        -0.944_575_023_073_232_6,
        -0.865_631_202_387_831_7,
        -0.755_404_408_355_003,
        -0.617_876_244_402_643_7,
        -0.458_016_777_657_227_4,
        -0.281_603_550_779_258_9,
        -0.095_012_509_837_637_44,
        0.095_012_509_837_637_44,
        0.281_603_550_779_258_9,
        0.458_016_777_657_227_4,
        0.617_876_244_402_643_7,
        0.755_404_408_355_003,
        0.865_631_202_387_831_7,
        0.944_575_023_073_232_6,
        0.989_400_934_991_649_9,
    ];
    let w = [
        0.027_152_459_411_754_09,
        0.062_253_523_938_647_89,
        0.095_158_511_682_492_78,
        0.124_628_971_255_533_9,
        0.149_595_988_816_576_7,
        0.169_156_519_395_002_5,
        0.182_603_415_044_923_6,
        0.189_450_610_455_068_5,
        0.189_450_610_455_068_5,
        0.182_603_415_044_923_6,
        0.169_156_519_395_002_5,
        0.149_595_988_816_576_7,
        0.124_628_971_255_533_9,
        0.095_158_511_682_492_78,
        0.062_253_523_938_647_89,
        0.027_152_459_411_754_09,
    ];
    (x, w)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn z_frame() -> Frame {
        Frame::new([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
    }

    fn area(b: &Boundary) -> f64 {
        b.loops.iter().map(|l| b.loop_area(l)).sum()
    }

    #[test]
    fn square_turned_about_its_corner_quarter_turn() {
        // the unit square turned 90° about its corner at the origin sweeps a quarter disk of
        // radius √2 less nothing… exactly: the union of the squares is the quarter disk of
        // radius √2 in the first two quadrants' wedge from −45°… computed below.
        let m = Motion2 { motion: CompoundMotion::new().turn([0.0; 3], [0.0, 0.0, 1.0], 1.0), frame: z_frame() };
        let sq = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let b = swept_region(&m, &sq, 0.0, 0.5 * PI, None).unwrap();
        // sector of radius √2 from 45° to 135° plus the two half squares (triangles) outside it
        let expect = 0.5 * 2.0 * (0.5 * PI) + 2.0 * 0.5;
        assert!((area(&b) - expect).abs() < 1e-12, "{} vs {}", area(&b), expect);
        assert_eq!(b.loops.len(), 1);
    }

    #[test]
    fn square_spun_about_its_centre() {
        let m = Motion2 { motion: CompoundMotion::new().turn([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0), frame: z_frame() };
        let sq = vec![[4.0, -1.0], [6.0, -1.0], [6.0, 1.0], [4.0, 1.0]];
        let b = swept_region(&m, &sq, 0.0, 2.0 * PI, None).unwrap();
        assert!((area(&b) - 2.0 * PI).abs() < 1e-11, "{}", area(&b));
    }

    #[test]
    fn bar_turned_about_the_origin_makes_an_annulus() {
        let m = Motion2 { motion: CompoundMotion::new().turn([0.0; 3], [0.0, 0.0, 1.0], 1.0), frame: z_frame() };
        let bar = vec![[4.0, -0.5], [6.0, -0.5], [6.0, 0.5], [4.0, 0.5]];
        let b = swept_region(&m, &bar, 0.0, 2.0 * PI, None).unwrap();
        assert_eq!(b.loops.len(), 2);
        let expect = PI * (36.25 - 16.0);
        assert!((area(&b) - expect).abs() < 1e-10, "{} vs {expect}", area(&b));
    }

    #[test]
    fn disk_less_a_turned_bar() {
        // the annulus cut from a disk of radius 5 about the origin leaves the disk of radius 4
        let m = Motion2 { motion: CompoundMotion::new().turn([0.0; 3], [0.0, 0.0, 1.0], 1.0), frame: z_frame() };
        let bar = vec![[4.0, -0.5], [6.0, -0.5], [6.0, 0.5], [4.0, 0.5]];
        let disk = Region::Disk { c: [0.0, 0.0], r: 5.0 };
        let b = swept_region(&m, &bar, 0.0, 2.0 * PI, Some((&disk, Op::Cut))).unwrap();
        assert!((area(&b) - 16.0 * PI).abs() < 1e-10, "{}", area(&b));
    }

}
