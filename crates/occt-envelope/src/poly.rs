//! Convex polyhedra under any rigid motion: the raw boundary from face, edge and vertex sheets.
//!
//! Seen from the tool, a body point `p` moves at `W(p, t) = ω_b(t) × p + v_b(t)` (the motion's
//! body twist). A face of outward normal `n` bounds the swept solid where its points move
//! square to it, `g(p, t) = W(p, t) · n = 0`: a straight line across the face at every `t`,
//! linear in `p`. Clipped to the (convex) face, it is a segment whose ends run along the face's
//! edges. A point of an edge between faces `j` and `k` bounds the swept solid when some normal of
//! its normal cone is square to its velocity, `g_j g_k ≤ 0`; a vertex when the `g` of its faces
//! do not all have one sign, and then exactly two of its edges are exposed at it (the signs of a
//! linear function round a convex cone change twice).
//!
//! So the raw boundary is ruled throughout. Between *events* — times at which a face's line
//! passes one of its vertices (`g_j(v, t) = 0`), or an edge's two contact points meet (its
//! velocity runs along it) — the combinatorics are fixed: each face whose line crosses it has
//! one *face sheet* over `(t, λ)` (`λ` along the segment), each exposed interval of an edge one
//! *edge sheet* over `(t, μ)` between its ends (a vertex, or a face's contact point). Face sheets
//! glue to edge sheets along the contact points, edge sheets to each other along vertex paths,
//! and sheets of consecutive slabs along the event's time, where a segment that is born or dies
//! at a vertex is a collapsed side. At the first and last poses the faces' backward and forward
//! parts are caps (fans round their centres, collapsed there).
//!
//! The membership test is exact: `min_t max_j (n_j · M(t)⁻¹x − d_j)`, negative inside.

use crate::motion::{add, cross, dot, norm, scale, sub, CompoundMotion, V3};
use crate::patch::{Glue, Patch, RawShell, Side};
use std::sync::Arc;

/// A convex polyhedron: vertices, and per face its vertex loop counter-clockwise seen from
/// outside.
#[derive(Clone, Debug)]
pub struct Polyhedron {
    pub vertices: Vec<V3>,
    pub faces: Vec<Vec<usize>>,
}

impl Polyhedron {
    /// The polyhedron with these faces, each a loop of corners in order round it (either way
    /// round): corners shared by faces are merged (within 1e-9 of the size), and every loop is
    /// turned counter-clockwise seen from outside. Convexity is checked by the sweep.
    pub fn from_loops(loops: &[Vec<V3>]) -> Result<Polyhedron, String> {
        let all: Vec<V3> = loops.iter().flatten().copied().collect();
        if all.is_empty() {
            return Err("a polyhedron without corners".into());
        }
        let size = bbox_size(&all);
        let mut vertices: Vec<V3> = Vec::new();
        let mut faces = Vec::new();
        for l in loops {
            let mut f: Vec<usize> = Vec::new();
            for &x in l {
                let i = match vertices.iter().position(|&v| norm(sub(v, x)) <= 1e-9 * size) {
                    Some(i) => i,
                    None => {
                        vertices.push(x);
                        vertices.len() - 1
                    }
                };
                if f.last() != Some(&i) && f.first() != Some(&i) {
                    f.push(i);
                }
            }
            faces.push(f);
        }
        let centre = scale(vertices.iter().fold([0.0; 3], |a, &v| add(a, v)), 1.0 / vertices.len() as f64);
        for f in &mut faces {
            let mut n = [0.0; 3];
            for i in 0..f.len() {
                n = add(n, cross(vertices[f[i]], vertices[f[(i + 1) % f.len()]]));
            }
            // outward: away from the centre (inside a convex solid)
            if dot(n, sub(vertices[f[0]], centre)) < 0.0 {
                f.reverse();
            }
        }
        Ok(Polyhedron { vertices, faces })
    }

    /// The box with opposite corners `lo` and `hi`.
    pub fn cuboid(lo: V3, hi: V3) -> Polyhedron {
        let c = |i: usize| [if i & 1 == 1 { hi[0] } else { lo[0] }, if i & 2 == 2 { hi[1] } else { lo[1] }, if i & 4 == 4 { hi[2] } else { lo[2] }];
        let vertices: Vec<V3> = (0..8).map(c).collect();
        let faces = vec![vec![0, 2, 3, 1], vec![4, 5, 7, 6], vec![0, 1, 5, 4], vec![2, 6, 7, 3], vec![0, 4, 6, 2], vec![1, 3, 7, 5]];
        Polyhedron { vertices, faces }
    }

    /// A plane polygon (corners `profile` in `frame`) carried from `z0` to `z1` along the
    /// frame's normal.
    pub fn prism(frame: &crate::planar::Frame, profile: &[crate::planar::P2], z0: f64, z1: f64) -> Result<Polyhedron, String> {
        let at = |q: crate::planar::P2, z: f64| add(frame.to3(q), scale(frame.normal, z));
        let n = profile.len();
        let mut loops: Vec<Vec<V3>> = vec![profile.iter().map(|&q| at(q, z0)).collect(), profile.iter().map(|&q| at(q, z1)).collect()];
        for i in 0..n {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            loops.push(vec![at(a, z0), at(b, z0), at(b, z1), at(a, z1)]);
        }
        Polyhedron::from_loops(&loops)
    }

    /// Checks that the polyhedron is closed and convex (the sweep's own checks, run up front).
    pub fn check(&self) -> Result<(), String> {
        planes(self).map(|_| ())
    }
}

/// A triangle `c, a, b` over `[0, 1]²`: `c + v ((1 − u) a + u b − c)`; its side `V0` is the point
/// `c`.
struct Fan {
    c: V3,
    a: V3,
    b: V3,
}

impl Patch for Fan {
    fn eval(&self, u: f64, v: f64) -> V3 {
        let e = add(scale(self.a, 1.0 - u), scale(self.b, u));
        add(self.c, scale(sub(e, self.c), v))
    }
    fn domain(&self) -> [f64; 4] {
        [0.0, 1.0, 0.0, 1.0]
    }
    fn derivs(&self, u: f64, v: f64) -> Option<(V3, V3)> {
        let e = add(scale(self.a, 1.0 - u), scale(self.b, u));
        Some((scale(sub(self.b, self.a), v), sub(e, self.c)))
    }
}

/// The faces' outward unit normals and offsets (`n · p = d` on the face), checking convexity.
fn planes(tool: &Polyhedron) -> Result<Vec<(V3, f64)>, String> {
    let size = bbox_size(&tool.vertices);
    let mut out = Vec::new();
    for f in &tool.faces {
        if f.len() < 3 {
            return Err("a face of the polyhedron has fewer than three corners".into());
        }
        // Newell's normal
        let mut n = [0.0; 3];
        for i in 0..f.len() {
            n = add(n, cross(tool.vertices[f[i]], tool.vertices[f[(i + 1) % f.len()]]));
        }
        let l = norm(n);
        if l <= 1e-12 * size * size {
            return Err("a face of the polyhedron has no area".into());
        }
        let n = scale(n, 1.0 / l);
        let d = dot(n, tool.vertices[f[0]]);
        for &v in f {
            if (dot(n, tool.vertices[v]) - d).abs() > 1e-9 * size {
                return Err("a face of the polyhedron is not flat".into());
            }
        }
        for (k, &x) in tool.vertices.iter().enumerate() {
            if !f.contains(&k) && dot(n, x) - d > -1e-9 * size {
                return Err("the polyhedron is not strictly convex (or a face is wound inward)".into());
            }
        }
        out.push((n, d));
    }
    Ok(out)
}

fn bbox_size(pts: &[V3]) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in pts {
        for c in 0..3 {
            lo[c] = lo[c].min(p[c]);
            hi[c] = hi[c].max(p[c]);
        }
    }
    norm(sub(hi, lo))
}

/// The motion seen from the tool: what every sheet evaluates.
struct Kin {
    motion: CompoundMotion,
    planes: Vec<(V3, f64)>,
}

/// The body twist at `t` (`W(p) = wb × p + vb`), its derivative, and the world twist.
#[derive(Clone, Copy)]
struct Tw {
    wb: V3,
    vb: V3,
    dwb: V3,
    dvb: V3,
    w: V3,
    v0: V3,
}

/// With `Ṙ = [ω]× R` the body twist is `(Rᵀω, Rᵀ(ω × c + v₀))` and its derivative
/// `(Rᵀω̇, Rᵀ(ω̇ × c + v̇₀))` (the terms in `ω × …` cancel).
fn body_twist(motion: &CompoundMotion, t: f64) -> Tw {
    let back = |a: V3| sub(motion.inverse(t, a), motion.inverse(t, [0.0; 3]));
    let ((w, v0), (dw, dv0)) = motion.twist_d1(t);
    let c = motion.apply(t, [0.0; 3]);
    Tw { wb: back(w), vb: back(add(cross(w, c), v0)), dwb: back(dw), dvb: back(add(cross(dw, c), dv0)), w, v0 }
}

/// `ṗ` and `p̈` for `p = M(t)⁻¹x` seen from the moving tool, from the body twist at `t`:
/// `ṗ = −(ω_b × p + v_b)`, `p̈ = −(ω̇_b × p + ω_b × ṗ + v̇_b)` (`Tw`'s `dwb`, `dvb` are the
/// derivatives of the body-frame `ω_b`, `v_b`).
fn pull_d2(tw: &Tw, p: V3) -> (V3, V3) {
    let dp = scale(add(cross(tw.wb, p), tw.vb), -1.0);
    let ddp = scale(add(add(cross(tw.dwb, p), cross(tw.wb, dp)), tw.dvb), -1.0);
    (dp, ddp)
}

/// `ṗ` at `t` for `p = M(t)⁻¹x` seen from the moving tool: `−(ω_b × p + v_b)`.
pub(crate) fn pull_velocity(motion: &CompoundMotion, t: f64, p: V3) -> V3 {
    let tw = body_twist(motion, t);
    scale(add(cross(tw.wb, p), tw.vb), -1.0)
}

impl Kin {
    fn tw(&self, t: f64) -> Tw {
        body_twist(&self.motion, t)
    }
    /// `g_j(p) = W(p) · n_j` and its time derivative.
    fn g(&self, tw: &Tw, j: usize, p: V3) -> (f64, f64) {
        let n = self.planes[j].0;
        (dot(add(cross(tw.wb, p), tw.vb), n), dot(add(cross(tw.dwb, p), tw.dvb), n))
    }
    /// Where face `j`'s contact line crosses the segment `p0 p1`, as a fraction, and its rate.
    fn contact(&self, tw: &Tw, j: usize, p0: V3, p1: V3) -> (f64, f64) {
        let (g0, d0) = self.g(tw, j, p0);
        let (g1, d1) = self.g(tw, j, p1);
        let den = g0 - g1;
        (g0 / den, (g0 * d1 - d0 * g1) / (den * den))
    }
    /// A body point's world place and the world derivatives of a body point `p(t)` with body
    /// velocity `dp`: `R dp + ω × x + v₀`.
    fn place(&self, t: f64, tw: &Tw, p: V3, dp: V3) -> (V3, V3) {
        let x = self.motion.apply(t, p);
        let rdp = self.motion.apply_vec(t, dp);
        (x, add(rdp, add(cross(tw.w, x), tw.v0)))
    }
}

/// A face's contact segment carried over `(t, λ)`, between its ends on the edges `a` and `b`
/// (each a segment of the face's loop).
struct FaceSheet {
    k: Arc<Kin>,
    j: usize,
    a: (V3, V3),
    b: (V3, V3),
    t: [f64; 2],
}

impl FaceSheet {
    fn body(&self, tw: &Tw, lam: f64) -> (V3, V3, V3) {
        let (la, da) = self.k.contact(tw, self.j, self.a.0, self.a.1);
        let (lb, db) = self.k.contact(tw, self.j, self.b.0, self.b.1);
        let (ea, eb) = (sub(self.a.1, self.a.0), sub(self.b.1, self.b.0));
        let pa = add(self.a.0, scale(ea, la));
        let pb = add(self.b.0, scale(eb, lb));
        let p = add(scale(pa, 1.0 - lam), scale(pb, lam));
        let dp = add(scale(ea, (1.0 - lam) * da), scale(eb, lam * db));
        (p, dp, sub(pb, pa))
    }
}

impl Patch for FaceSheet {
    fn eval(&self, u: f64, v: f64) -> V3 {
        let tw = self.k.tw(u);
        self.k.motion.apply(u, self.body(&tw, v).0)
    }
    fn domain(&self) -> [f64; 4] {
        [self.t[0], self.t[1], 0.0, 1.0]
    }
    fn derivs(&self, u: f64, v: f64) -> Option<(V3, V3)> {
        let tw = self.k.tw(u);
        let (p, dp, along) = self.body(&tw, v);
        let (_, xt) = self.k.place(u, &tw, p, dp);
        Some((xt, self.k.motion.apply_vec(u, along)))
    }
}

/// An end of an edge's exposed interval: one of its vertices, or a face's contact point on it.
#[derive(Clone, Copy, Debug, PartialEq)]
enum End {
    V0,
    V1,
    Face(usize),
}

/// An exposed interval of an edge carried over `(t, μ)`.
struct EdgeSheet {
    k: Arc<Kin>,
    p0: V3,
    p1: V3,
    lo: End,
    hi: End,
    t: [f64; 2],
}

impl EdgeSheet {
    fn end(&self, tw: &Tw, e: End) -> (f64, f64) {
        match e {
            End::V0 => (0.0, 0.0),
            End::V1 => (1.0, 0.0),
            End::Face(j) => self.k.contact(tw, j, self.p0, self.p1),
        }
    }
    fn body(&self, tw: &Tw, mu: f64) -> (V3, V3, V3) {
        let (a, da) = self.end(tw, self.lo);
        let (b, db) = self.end(tw, self.hi);
        let e = sub(self.p1, self.p0);
        let lam = a + mu * (b - a);
        (add(self.p0, scale(e, lam)), scale(e, da + mu * (db - da)), scale(e, b - a))
    }
}

impl Patch for EdgeSheet {
    fn eval(&self, u: f64, v: f64) -> V3 {
        let tw = self.k.tw(u);
        self.k.motion.apply(u, self.body(&tw, v).0)
    }
    fn domain(&self) -> [f64; 4] {
        [self.t[0], self.t[1], 0.0, 1.0]
    }
    fn derivs(&self, u: f64, v: f64) -> Option<(V3, V3)> {
        let tw = self.k.tw(u);
        let (p, dp, along) = self.body(&tw, v);
        let (_, xt) = self.k.place(u, &tw, p, dp);
        Some((xt, self.k.motion.apply_vec(u, along)))
    }
}

/// The membership value `min_t max_j f_j(t)` over `[t0, t1]` as far as its sign: a walk from
/// `t0` that steps, at `t`, as far as some `f_j` provably stays positive, so that no dip is
/// missed however narrow (a point by where an edge's sweep crosses itself is passed by the edge
/// at two nearby times), and returns the first negative value met; the least value met otherwise.
///
/// `fd(t)` gives every `f_j(t)` with its first and second derivatives `(f, d, a)`; every `f_j`
/// has `|f_j''| ≤ acc` and `|f_j'''| ≤ jerk` over the range. Over a window `[t, t + W]`,
/// `f_j'' ≥ a − jerk·W`, so `f_j(t + τ) ≥ f + d τ − c τ²/2` with `c = max(0, jerk·W − a)`; and
/// always `f_j(t + τ) ≥ f + d τ − acc τ²/2`. The step is where the better of the two first
/// reaches zero (the windowed one only within its window; windows double while the step fills
/// them). Near the tangential minima classification asks about (a point a hair off the swept
/// boundary), `a` is the minimum's own bend, so steps stay as long as the minimum is wide.
/// Steps are at least 1e-14 of the span (where `f` is that close to zero its sign cannot
/// matter).
pub(crate) fn min_sign_over_t(fd: &dyn Fn(f64, &mut Vec<(f64, f64, f64)>), t0: f64, t1: f64, acc: f64, jerk: f64) -> f64 {
    let span = t1 - t0;
    let floor = 1e-14 * span;
    let mut best = f64::INFINITY;
    let mut t = t0;
    let mut buf = Vec::new();
    let mut win = span / 64.0;
    // the first positive root of f + d τ − c τ² / 2 (f > 0), infinite where there is none
    let root = |f: f64, d: f64, c: f64| -> f64 {
        if c > 0.0 {
            (d + (d * d + 2.0 * c * f).sqrt()) / c
        } else if d < 0.0 {
            f / -d
        } else {
            f64::INFINITY
        }
    };
    loop {
        fd(t, &mut buf);
        let v = buf.iter().map(|x| x.0).fold(f64::NEG_INFINITY, f64::max);
        if v < 0.0 {
            return v;
        }
        best = best.min(v);
        if t >= t1 {
            return best;
        }
        let mut w: f64 = 0.0;
        for &(f, d, _) in &buf {
            if f > 0.0 {
                w = w.max(root(f, d, acc));
            }
        }
        let mut big = win.max(w.min(span));
        for _ in 0..6 {
            let mut ok: f64 = 0.0;
            for &(f, d, a) in &buf {
                if f > 0.0 {
                    ok = ok.max(root(f, d, (jerk * big - a).max(0.0)).min(big));
                }
            }
            w = w.max(ok);
            if ok < big {
                break;
            }
            big *= 2.0;
        }
        if !w.is_finite() {
            w = span;
        }
        win = w.min(span);
        t = (t + (0.999 * w).max(floor)).min(t1);
    }
}

/// The roots of `f` over `(t0, t1)`: sign changes on a fine grid, refined by bisection, and
/// local minima of `|f|` refined to see whether they dip through zero (two near roots) or come
/// too near it to tell (a tangency: refused).
fn roots(f: &dyn Fn(f64) -> f64, t0: f64, t1: f64, n: usize, scale_f: f64, what: &str) -> Result<Vec<f64>, String> {
    let h = (t1 - t0) / n as f64;
    let ts: Vec<f64> = (0..=n).map(|k| if k == n { t1 } else { t0 + h * k as f64 }).collect();
    let fs: Vec<f64> = ts.iter().map(|&t| f(t)).collect();
    let bisect = |mut a: f64, mut b: f64| {
        let fa = f(a);
        for _ in 0..200 {
            let m = 0.5 * (a + b);
            if m <= a || m >= b {
                break;
            }
            if (f(m) > 0.0) == (fa > 0.0) {
                a = m;
            } else {
                b = m;
            }
        }
        0.5 * (a + b)
    };
    let mut out = Vec::new();
    for k in 0..n {
        if fs[k] == 0.0 {
            // a zero at a sample: a root if f changes sign through it
            if k > 0 && fs[k - 1] != 0.0 && fs[k + 1] != 0.0 && (fs[k - 1] > 0.0) != (fs[k + 1] > 0.0) {
                out.push(ts[k]);
                continue;
            }
            return Err(format!("{what} at a sample time exactly (t = {})", ts[k]));
        }
        if (fs[k] > 0.0) != (fs[k + 1] > 0.0) {
            out.push(bisect(ts[k], ts[k + 1]));
        } else if k > 0 && fs[k].abs() <= fs[k - 1].abs() && fs[k].abs() <= fs[k + 1].abs() {
            // a dip: golden section on f·sign
            let sg = fs[k].signum();
            let g = |t: f64| sg * f(t);
            let (mut a, mut b) = (ts[k - 1], ts[k + 1]);
            let gr = 0.5 * (5f64.sqrt() - 1.0);
            let (mut c, mut d) = (b - gr * (b - a), a + gr * (b - a));
            let (mut gc, mut gd) = (g(c), g(d));
            for _ in 0..100 {
                if gc < gd {
                    (b, d, gd) = (d, c, gc);
                    c = b - gr * (b - a);
                    gc = g(c);
                } else {
                    (a, c, gc) = (c, d, gd);
                    d = a + gr * (b - a);
                    gd = g(d);
                }
                if gc <= 0.0 || gd <= 0.0 {
                    break;
                }
            }
            let (tm, gm) = if gc < gd { (c, gc) } else { (d, gd) };
            if gm <= 0.0 {
                out.push(bisect(ts[k - 1], tm));
                out.push(bisect(tm, ts[k + 1]));
            } else if gm <= 1e-9 * scale_f {
                return Err(format!("{what} only touches its zero near t = {tm:.6}, where the arrangement cannot be told"));
            }
        }
    }
    out.sort_by(|a, b| a.total_cmp(b));
    Ok(out)
}

/// A side waiting for its partner: the patch, the side, its ends in space.
struct Pending {
    patch: usize,
    side: Side,
    xs: V3,
    xe: V3,
}

/// What a side may be glued to: sides of the same class only.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Class {
    /// face `j`'s sheet or cap at time index `ti`
    FaceTime(usize, usize),
    /// edge `e`'s sheet or caps at time index `ti`
    EdgeTime(usize, usize),
    /// face `j`'s contact on edge `e` in slab `s`
    Contact(usize, usize, usize),
    /// vertex `v`'s path in slab `s`
    Vertex(usize, usize),
    /// edge `e` between two caps at time index `ti`
    CapEdge(usize, usize),
}

/// A workpiece of revolution about the z axis: the solid the polygon `profile`, in `(ρ, z)`
/// with `ρ ≥ 0`, sweeps round the axis (a gear blank).
#[derive(Clone, Debug)]
pub struct RevolvedBlank {
    pub profile: Vec<[f64; 2]>,
}

impl RevolvedBlank {
    /// The signed distance to the blank (negative inside); 1-Lipschitz.
    pub fn sd(&self, x: V3) -> f64 {
        crate::hob::blank_sd(&self.profile, x)
    }
}

/// The raw boundary of what a convex polyhedron fills under `motion` over `[t0, t1]`, with its
/// mesh grids.
pub fn raw_shell(tool: &Polyhedron, motion: &CompoundMotion, t0: f64, t1: f64) -> Result<(RawShell<'static>, Vec<(usize, usize)>), String> {
    raw_shell_with(tool, motion, t0, t1, None)
}

/// Points of a convex polygon (corners in order) such that every point of it is within `sigma`
/// of one: a grid on each triangle of the fan from the first corner.
fn polygon_samples(c: &[V3], sigma: f64) -> Vec<V3> {
    let mut out = vec![c[0]];
    for i in 1..c.len().saturating_sub(1) {
        let (a, b, d) = (c[0], c[i], c[i + 1]);
        let longest = norm(sub(b, a)).max(norm(sub(d, a))).max(norm(sub(d, b)));
        let n = ((longest / sigma).ceil() as usize).max(1);
        for p in 0..=n {
            for q in 0..=(n - p) {
                let (u, v) = (p as f64 / n as f64, q as f64 / n as f64);
                out.push(add(a, add(scale(sub(b, a), u), scale(sub(d, a), v))));
            }
        }
    }
    out
}

/// The raw boundary of a workpiece of revolution less what a convex polyhedron passes through
/// under `motion` over `[t0, t1]`, with its mesh grids: the blank's shell and the tool's sheets,
/// less those of the tool's faces, edges and corners whose every path over the motion stays
/// clear of the blank (certified: their points are sampled to within σ, the paths at steps over
/// which they move at most σ, and every sample stays farther than 2σ from the blank). The
/// sheets' sides left without a partner lie on such parts, outside the blank: free (checked).
/// The membership test: in the blank and outside the swept set.
pub fn raw_shell_cut(
    blank: &RevolvedBlank,
    tool: &Polyhedron,
    motion: &CompoundMotion,
    t0: f64,
    t1: f64,
) -> Result<(RawShell<'static>, Vec<(usize, usize)>), String> {
    raw_shell_with(tool, motion, t0, t1, Some(blank))
}

fn raw_shell_with(
    tool: &Polyhedron,
    motion: &CompoundMotion,
    t0: f64,
    t1: f64,
    blank: Option<&RevolvedBlank>,
) -> Result<(RawShell<'static>, Vec<(usize, usize)>), String> {
    if t1 <= t0 {
        return Err("the motion's range is empty".into());
    }
    let planes = planes(tool)?;
    let nf = tool.faces.len();
    // edges: (a, b) with a < b, the face with a → b in its loop and the one with b → a
    let mut edge_of: std::collections::HashMap<(usize, usize), usize> = std::collections::HashMap::new();
    let mut edges: Vec<(usize, usize, usize, usize)> = Vec::new();
    {
        let mut half: std::collections::HashMap<(usize, usize), usize> = std::collections::HashMap::new();
        for (j, f) in tool.faces.iter().enumerate() {
            for i in 0..f.len() {
                if half.insert((f[i], f[(i + 1) % f.len()]), j).is_some() {
                    return Err("an edge of the polyhedron is used twice the same way".into());
                }
            }
        }
        let mut halves: Vec<_> = half.iter().map(|(&ab, &j)| (ab, j)).collect();
        halves.sort();
        for &((a, b), j) in &halves {
            if a < b {
                let Some(&k) = half.get(&(b, a)) else {
                    return Err("the polyhedron is not closed".into());
                };
                edge_of.insert((a, b), edges.len());
                edge_of.insert((b, a), edges.len());
                edges.push((a, b, j, k));
            }
        }
        if half.len() != 2 * edges.len() {
            return Err("the polyhedron is not closed".into());
        }
    }
    let kin = Arc::new(Kin { motion: motion.clone(), planes: planes.clone() });
    let vx = &tool.vertices;
    let tsize = bbox_size(vx);
    // how far and how fast the tool moves: speeds of its vertices on a fine grid
    let nsamp = 4000;
    let mut path: f64 = 0.0;
    let mut vmax: f64 = 0.0;
    let mut wmax: f64 = 0.0;
    let (mut wb_max, mut vb_max, mut dwb_max, mut dvb_max, mut c_max): (f64, f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let mut swept_pts = Vec::new();
    for k in 0..=nsamp {
        let t = t0 + (t1 - t0) * k as f64 / nsamp as f64;
        let tw = kin.tw(t);
        wmax = wmax.max(norm(tw.wb));
        wb_max = wb_max.max(norm(tw.wb));
        vb_max = vb_max.max(norm(tw.vb));
        dwb_max = dwb_max.max(norm(tw.dwb));
        dvb_max = dvb_max.max(norm(tw.dvb));
        c_max = c_max.max(norm(motion.apply(t, [0.0; 3])));
        let sp = vx.iter().map(|&p| norm(add(cross(tw.wb, p), tw.vb))).fold(0.0, f64::max);
        vmax = vmax.max(sp);
        path += sp * (t1 - t0) / nsamp as f64;
        if k % 40 == 0 {
            swept_pts.extend(vx.iter().map(|&p| motion.apply(t, p)));
        }
    }
    let size = bbox_size(&swept_pts).max(tsize);
    if vmax <= 1e-12 * tsize {
        return Err("the motion does not move the tool".into());
    }
    let (motion2, tmax2) = (motion.clone(), t0.abs().max(t1.abs()));
    // which parts of the tool never reach the blank (none without one)
    let nfaces = tool.faces.len();
    let (mut clear_face, mut clear_edge, mut clear_vertex) = (vec![false; nfaces], vec![false; edges.len()], vec![false; vx.len()]);
    let mut clear_cap = [vec![false; nfaces], vec![false; nfaces]];
    if let Some(bl) = blank {
        let sigma = tsize / 64.0;
        // every point of the part within `sig` of a sample, and every time within half a step of
        // one: steps of 2σ / V, V a certified bound on the world speed of any point of the part
        // (`body_speed_bound`, taken at each sample with `sig` added to its distances), keep every
        // point's path within σ + sig of a sample's place at a step, all of which are farther
        // than 2σ + sig from the blank. The step is bounded in space, not in t.
        let tmax = t0.abs().max(t1.abs());
        let swept_clear = |pts: &[V3], sig: f64| {
            let speed = pts.iter().map(|&p| motion.body_speed_bound(p, sig, tmax)).fold(0.0, f64::max);
            let n = (span_of(t0, t1) * speed / (2.0 * sigma.max(1e-300))).ceil().max(1.0);
            // too many steps to check: not certified clear, so swept
            if n.is_nan() || n > 1e6 {
                return false;
            }
            let n = n as usize;
            (0..=n).all(|k| {
                let t = t0 + (t1 - t0) * k as f64 / n as f64;
                pts.iter().all(|&p| bl.sd(motion.apply(t, p)) > 2.0 * sigma + sig)
            })
        };
        let pose_clear = |pts: &[V3], sig: f64, t: f64| pts.iter().all(|&p| bl.sd(motion.apply(t, p)) > sig + 1e-9 * tsize);
        for (j, f) in tool.faces.iter().enumerate() {
            let c: Vec<V3> = f.iter().map(|&v| vx[v]).collect();
            let pts = polygon_samples(&c, sigma);
            clear_face[j] = swept_clear(&pts, sigma);
            clear_cap[0][j] = pose_clear(&pts, sigma, t0);
            clear_cap[1][j] = pose_clear(&pts, sigma, t1);
        }
        for (e, &(a, b, _, _)) in edges.iter().enumerate() {
            let n = ((norm(sub(vx[b], vx[a])) / sigma).ceil() as usize).max(1);
            let pts: Vec<V3> = (0..=n).map(|i| add(vx[a], scale(sub(vx[b], vx[a]), i as f64 / n as f64))).collect();
            clear_edge[e] = swept_clear(&pts, sigma);
        }
        for v in 0..vx.len() {
            clear_vertex[v] = swept_clear(&[vx[v]], 0.0);
        }
    }
    // a face moving in its own plane over a stretch of time sweeps no envelope of its own: such
    // motions are planar (for an instant it is an event, found below)
    let slides_at = |j: usize, t: f64| {
        let tw = kin.tw(t);
        tool.faces[j].iter().map(|&v| kin.g(&tw, j, vx[v]).0.abs()).fold(0.0, f64::max) <= 1e-9 * vmax
    };
    for j in 0..planes.len() {
        if clear_face[j] {
            continue;
        }
        for k in 0..=200 {
            let t = t0 + (t1 - t0) * k as f64 / 200.0;
            if slides_at(j, t) && slides_at(j, t + 1e-3 * (t1 - t0) * if k < 200 { 1.0 } else { -1.0 }) {
                return Err("a face of the tool slides in its own plane (a planar motion: sweep it as a prism)".into());
            }
        }
    }
    // events
    let n_ev = (((t1 - t0) * wmax / 0.002).ceil() as usize + (path / tsize / 0.002).ceil() as usize).clamp(2000, 200_000);
    let mut events: Vec<f64> = Vec::new();
    let span0 = t1 - t0;
    for (j, f) in tool.faces.iter().enumerate() {
        if clear_face[j] {
            continue;
        }
        for (i, &v) in f.iter().enumerate() {
            let p = vx[v];
            let r = roots(&|t| kin.g(&kin.tw(t), j, p).0, t0, t1, n_ev, vmax, "a face's contact line through one of its corners")?;
            // an instant at which the whole face slides in its plane (its line passes all its
            // corners at once): the face at that pose bounds the swept solid on one side of its
            // line, nearly where its own sheet runs (to third order in time), and the edges'
            // exposed stretches swap; that arrangement is not built
            if i == 0 {
                if let Some(&t) = r.iter().find(|&&t| slides_at(j, t)) {
                    return Err(format!(
                        "a face of the tool slides in its own plane for an instant (t = {t:.6}: the motion turns about the face's normal then), where the face itself bounds the swept solid; that is not handled"
                    ));
                }
            }
            events.extend(r);
        }
    }
    for (e, &(a, b, j, k)) in edges.iter().enumerate() {
        if clear_edge[e] {
            continue;
        }
        let (p0, p1) = (vx[a], vx[b]);
        let h = |t: f64| {
            let tw = kin.tw(t);
            let (gj0, gj1) = (kin.g(&tw, j, p0).0, kin.g(&tw, j, p1).0);
            let (gk0, gk1) = (kin.g(&tw, k, p0).0, kin.g(&tw, k, p1).0);
            gj0 * gk1 - gj1 * gk0
        };
        // identically zero when the two contact points coincide at every time, or neither
        // exists (a slide): then no edge sheet is ever born, and its faces' segments would have
        // to meet each other on the edge, which is not handled
        let flat = (0..=200).all(|i| h(t0 + span0 * i as f64 / 200.0).abs() <= 1e-12 * vmax * vmax);
        if flat {
            let crosses = (0..=200).any(|i| {
                let tw = kin.tw(t0 + span0 * i as f64 / 200.0);
                let (l, _) = kin.contact(&tw, j, p0, p1);
                l.is_finite() && (0.0..=1.0).contains(&l)
            });
            if crosses {
                return Err("two faces' contact lines meet on their edge at every time (a motion symmetric about the edge)".into());
            }
            continue;
        }
        for t in roots(&h, t0, t1, n_ev, vmax * vmax, "an edge's velocity running along it")? {
            let tw = kin.tw(t);
            let (lj, _) = kin.contact(&tw, j, p0, p1);
            if lj > 1e-9 && lj < 1.0 - 1e-9 {
                events.push(t);
            }
        }
    }
    events.sort_by(|a, b| a.total_cmp(b));
    let span = t1 - t0;
    let mut times = vec![t0];
    for e in events {
        if e - t0 <= 1e-7 * span || t1 - e <= 1e-7 * span {
            return Err(format!("the arrangement of the tool's sheets changes at an end of the motion (t = {e:.9})"));
        }
        if e - times.last().unwrap() > 1e-12 * span {
            times.push(e);
        }
    }
    times.push(t1);
    let ns = times.len() - 1;
    // the sheets, slab by slab
    const NV: usize = 12;
    const NR: usize = 6;
    let mut patches: Vec<Box<dyn Patch>> = Vec::new();
    let mut grids: Vec<(usize, usize)> = Vec::new();
    let mut glue: Vec<Glue> = Vec::new();
    let mut collapsed: Vec<(usize, Side)> = Vec::new();
    let mut pending: std::collections::HashMap<Class, Vec<Pending>> = std::collections::HashMap::new();
    let mut descr: Vec<String> = Vec::new();
    let tolc = 1e-9 * size;
    let mut offer = |patches: &Vec<Box<dyn Patch>>, collapsed: &mut Vec<(usize, Side)>, class: Class, patch: usize, side: Side| {
        let p = &*patches[patch];
        let d = p.domain();
        let at = |f: f64| match side {
            Side::U0 => p.eval(d[0], d[2] + f * (d[3] - d[2])),
            Side::U1 => p.eval(d[1], d[2] + f * (d[3] - d[2])),
            Side::V0 => p.eval(d[0] + f * (d[1] - d[0]), d[2]),
            Side::V1 => p.eval(d[0] + f * (d[1] - d[0]), d[3]),
        };
        let (xs, xm, xe) = (at(0.0), at(0.5), at(1.0));
        if norm(sub(xs, xe)) <= tolc && norm(sub(xs, xm)) <= tolc {
            collapsed.push((patch, side));
        } else {
            pending.entry(class).or_default().push(Pending { patch, side, xs, xe });
        }
    };
    for s in 0..ns {
        let (ta, tb) = (times[s], times[s + 1]);
        let tm = 0.5 * (ta + tb);
        let tw = kin.tw(tm);
        let nt = (((tb - ta) * wmax / 0.02).max((tb - ta) * vmax / size / 0.01).ceil() as usize).clamp(2, 400);
        // face sheets: the loop edge where g turns from negative to positive is `a`
        for (j, f) in tool.faces.iter().enumerate() {
            if clear_face[j] {
                continue;
            }
            let m = f.len();
            let gs: Vec<f64> = f.iter().map(|&v| kin.g(&tw, j, vx[v]).0).collect();
            let mut a = None;
            let mut b = None;
            for i in 0..m {
                let (g0, g1) = (gs[i], gs[(i + 1) % m]);
                if g0 < 0.0 && g1 > 0.0 {
                    a = Some(i);
                } else if g0 > 0.0 && g1 < 0.0 {
                    b = Some(i);
                }
            }
            let (Some(ia), Some(ib)) = (a, b) else { continue };
            let seg = |i: usize| (vx[f[i]], vx[f[(i + 1) % m]]);
            let id = patches.len();
            patches.push(Box::new(FaceSheet { k: kin.clone(), j, a: seg(ia), b: seg(ib), t: [ta, tb] }));
            descr.push(format!("face {j} slab {s} edges {ia} {ib}"));
            grids.push((nt, NV));
            let ea = edge_of[&(f[ia], f[(ia + 1) % m])];
            let eb = edge_of[&(f[ib], f[(ib + 1) % m])];
            offer(&patches, &mut collapsed, Class::FaceTime(j, s), id, Side::U0);
            offer(&patches, &mut collapsed, Class::FaceTime(j, s + 1), id, Side::U1);
            offer(&patches, &mut collapsed, Class::Contact(j, ea, s), id, Side::V0);
            offer(&patches, &mut collapsed, Class::Contact(j, eb, s), id, Side::V1);
        }
        // edge sheets: the exposed intervals
        for (e, &(a, b, j, k)) in edges.iter().enumerate() {
            if clear_edge[e] {
                continue;
            }
            let (p0, p1) = (vx[a], vx[b]);
            let mut br: Vec<(f64, End)> = vec![(0.0, End::V0), (1.0, End::V1)];
            for fj in [j, k] {
                let (l, _) = kin.contact(&tw, fj, p0, p1);
                if l.is_finite() && l > 0.0 && l < 1.0 {
                    br.push((l, End::Face(fj)));
                }
            }
            br.sort_by(|x, y| x.0.total_cmp(&y.0));
            for w in br.windows(2) {
                let z = add(p0, scale(sub(p1, p0), 0.5 * (w[0].0 + w[1].0)));
                if kin.g(&tw, j, z).0 * kin.g(&tw, k, z).0 >= 0.0 {
                    continue;
                }
                let id = patches.len();
                patches.push(Box::new(EdgeSheet { k: kin.clone(), p0, p1, lo: w[0].1, hi: w[1].1, t: [ta, tb] }));
                descr.push(format!("edge {e} ({a}-{b}) slab {s} {:?}..{:?}", w[0].1, w[1].1));
                grids.push((nt, NV));
                offer(&patches, &mut collapsed, Class::EdgeTime(e, s), id, Side::U0);
                offer(&patches, &mut collapsed, Class::EdgeTime(e, s + 1), id, Side::U1);
                for (end, side) in [(w[0].1, Side::V0), (w[1].1, Side::V1)] {
                    let class = match end {
                        End::V0 => Class::Vertex(a, s),
                        End::V1 => Class::Vertex(b, s),
                        End::Face(fj) => Class::Contact(fj, e, s),
                    };
                    offer(&patches, &mut collapsed, class, id, side);
                }
            }
        }
    }
    // caps: the faces' backward parts at the first pose, forward parts at the last
    for (ti, tc, sigma) in [(0usize, t0, -1.0f64), (ns, t1, 1.0)] {
        let tw = kin.tw(tc);
        for (j, f) in tool.faces.iter().enumerate() {
            if clear_cap[usize::from(ti != 0)][j] {
                continue;
            }
            let m = f.len();
            let gs: Vec<f64> = f.iter().map(|&v| sigma * kin.g(&tw, j, vx[v]).0).collect();
            // the clipped polygon's boundary: (point, class of the piece that starts there)
            let mut bnd: Vec<(V3, Class)> = Vec::new();
            for i in 0..m {
                let (v0, v1) = (f[i], f[(i + 1) % m]);
                let (p0, p1) = (vx[v0], vx[v1]);
                let e = edge_of[&(v0, v1)];
                let (a, b, ej, ek) = edges[e];
                let other = if ej == j { ek } else { ej };
                let _ = (a, b);
                // the piece of this edge inside the cap, split where the other face's contact
                // crosses it (exposed on one side, between two caps on the other)
                let (g0, g1) = (gs[i], gs[(i + 1) % m]);
                let lin = |l: f64| add(p0, scale(sub(p1, p0), l));
                let (la, lb) = if g0 > 0.0 && g1 > 0.0 {
                    (0.0, 1.0)
                } else if g0 > 0.0 {
                    (0.0, g0 / (g0 - g1))
                } else if g1 > 0.0 {
                    (g0 / (g0 - g1), 1.0)
                } else {
                    continue;
                };
                let (lo_, _) = kin.contact(&tw, other, p0, p1);
                let mut cuts = vec![la];
                if lo_.is_finite() && lo_ > la && lo_ < lb {
                    cuts.push(lo_);
                }
                cuts.push(lb);
                for w in cuts.windows(2) {
                    let z = lin(0.5 * (w[0] + w[1]));
                    let exposed = kin.g(&tw, j, z).0 * kin.g(&tw, other, z).0 < 0.0;
                    let class = if exposed { Class::EdgeTime(e, ti) } else { Class::CapEdge(e, ti) };
                    bnd.push((lin(w[0]), class));
                }
                if lb < 1.0 {
                    // leaving the cap: the contact line runs to where it comes back in
                    bnd.push((lin(lb), Class::FaceTime(j, ti)));
                }
            }
            if bnd.len() < 2 {
                continue;
            }
            let c = scale(bnd.iter().fold([0.0; 3], |acc, x| add(acc, x.0)), 1.0 / bnd.len() as f64);
            let first = patches.len();
            let nb = bnd.len();
            for i in 0..nb {
                let (wa, class) = bnd[i];
                let wb = bnd[(i + 1) % nb].0;
                let id = patches.len();
                patches.push(Box::new(Fan { c: motion.apply(tc, c), a: motion.apply(tc, wa), b: motion.apply(tc, wb) }));
                descr.push(format!("cap face {j} at {ti} piece {i} {class:?}"));
                grids.push((NV, NR));
                collapsed.push((id, Side::V0));
                offer(&patches, &mut collapsed, class, id, Side::V1);
            }
            for i in 0..nb {
                glue.push(Glue { pa: first + i, a: Side::U1, pb: first + (i + 1) % nb, b: Side::U0, flip: false });
            }
        }
    }
    let _ = nf;
    if std::env::var("ENVELOPE_DEBUG").is_ok() {
        eprintln!("poly: {} slabs at {:?}", ns, times);
        for (i, d) in descr.iter().enumerate() {
            eprintln!("poly patch {i}: {d}");
        }
    }
    // pair the sides of each class by their ends
    let tolm = 1e-8 * size;
    let mut free: Vec<(usize, Side)> = Vec::new();
    let mut classes: Vec<_> = pending.into_iter().collect();
    classes.sort_by_key(|(c, _)| format!("{c:?}"));
    let mut left: Vec<(Class, Pending)> = Vec::new();
    for (class, mut list) in classes {
        while let Some(x) = list.pop() {
            let found = list.iter().position(|y| {
                (norm(sub(x.xs, y.xs)) <= tolm && norm(sub(x.xe, y.xe)) <= tolm) || (norm(sub(x.xs, y.xe)) <= tolm && norm(sub(x.xe, y.xs)) <= tolm)
            });
            let Some(i) = found else {
                left.push((class, x));
                continue;
            };
            let y = list.swap_remove(i);
            let flip = norm(sub(x.xs, y.xs)) > tolm;
            glue.push(Glue { pa: x.patch, a: x.side, pb: y.patch, b: y.side, flip });
        }
    }
    // a face's contact line that sweeps onto one of its edges whole at an event (it runs
    // through both corners at once: faces through the apex of a spherical motion) hands the
    // face's sheet over to the edge's there, or takes it back
    let face_edge = |c: Class, d: Class| match (c, d) {
        (Class::FaceTime(j, s), Class::EdgeTime(e, s2)) | (Class::EdgeTime(e, s2), Class::FaceTime(j, s)) => {
            s == s2 && (edges[e].2 == j || edges[e].3 == j)
        }
        _ => false,
    };
    let mut rest: Vec<(Class, Pending)> = Vec::new();
    while let Some((cx, x)) = left.pop() {
        let found = left.iter().position(|(cy, y)| {
            face_edge(cx, *cy)
                && ((norm(sub(x.xs, y.xs)) <= tolm && norm(sub(x.xe, y.xe)) <= tolm) || (norm(sub(x.xs, y.xe)) <= tolm && norm(sub(x.xe, y.xs)) <= tolm))
        });
        match found {
            Some(i) => {
                let (_, y) = left.swap_remove(i);
                let flip = norm(sub(x.xs, y.xs)) > tolm;
                glue.push(Glue { pa: x.patch, a: x.side, pb: y.patch, b: y.side, flip });
            }
            None => rest.push((cx, x)),
        }
    }
    for (class, x) in rest {
        // past the blank: a side of a part that never reaches it, left free
        if let Some(bl) = blank {
            if side_clear(&*patches[x.patch], x.side, &|y| bl.sd(y)) {
                free.push((x.patch, x.side));
                continue;
            }
        }
        return Err(format!("the tool's sheets do not close: a side of class {class:?} has no partner (from {:?} to {:?})", x.xs, x.xe));
    }
    let k2 = kin.clone();
    // t ↦ n_j · M(t)⁻¹x − d_j, with p = M(t)⁻¹x seen from the tool: its derivatives are n_j · ṗ
    // and n_j · p̈ (exact, from the body twist at t), and it bends at most |p̈| and its bend
    // changes at most |p⃛|, both bounded from the motion's steps (`pull_back_bounds`)
    let mut size = size;
    let mut embedded = 0..0;
    if let Some(bl) = blank {
        // the blank's shell joins the tool's
        let mut sh = crate::hob::Shell::default();
        let bsize = bl.profile.iter().map(|q| 2.0 * q[0].hypot(q[1])).fold(0.0, f64::max);
        size = size.max(bsize);
        let unit = size / 400.0;
        let n_along = |len: f64| ((len / unit).ceil() as usize).clamp(4, 64);
        crate::hob::blank_shell(&mut sh, &bl.profile, 96, &n_along)?;
        let off = patches.len();
        embedded = off..off + sh.patches.len();
        patches.extend(sh.patches);
        grids.extend(sh.grids);
        glue.extend(sh.glue.into_iter().map(|g| Glue { pa: g.pa + off, pb: g.pb + off, ..g }));
        free.extend(sh.free.into_iter().map(|(p, sd)| (p + off, sd)));
    }
    let blank_profile = blank.map(|b| b.profile.clone());
    let work_sd: Option<Box<dyn Fn(V3) -> f64 + Sync>> = blank.map(|b| {
        let pr = b.profile.clone();
        Box::new(move |x: V3| crate::hob::blank_sd(&pr, x)) as Box<dyn Fn(V3) -> f64 + Sync>
    });
    let inside = move |x: V3| {
        // in the blank and outside the swept set (outside the blank, nothing more to ask)
        let bsd = match &blank_profile {
            Some(pr) => {
                let b = crate::hob::blank_sd(pr, x);
                if b >= 0.0 {
                    return b;
                }
                Some(b)
            }
            None => None,
        };
        // bounds on |n_j · p̈| and |n_j · p⃛| for every face (unit normals): certified over the range
        let (_, acc, jerk) = motion2.pull_back_bounds(x, 0.0, tmax2);
        let swept = min_sign_over_t(
            &|t, out: &mut Vec<(f64, f64, f64)>| {
                let p = k2.motion.inverse(t, x);
                let tw = k2.tw(t);
                let (dp, ddp) = pull_d2(&tw, p);
                out.clear();
                out.extend(k2.planes.iter().map(|(n, d)| (dot(*n, p) - d, dot(*n, dp), dot(*n, ddp))));
            },
            t0,
            t1,
            acc,
            jerk,
        );
        match bsd {
            Some(b) => b.max(-swept),
            None => swept,
        }
    };
    Ok((RawShell { patches, glue, inside: Box::new(inside), size, free, collapsed, work_sd, embedded }, grids))
}

fn span_of(t0: f64, t1: f64) -> f64 {
    (t1 - t0).abs()
}

/// Whether side `side` of `p` stays outside a set whose signed distance is `sd` (1-Lipschitz):
/// between samples, both ends farther from it than twice their chord, bisected until they are
/// (or the side is found in it).
fn side_clear(p: &dyn Patch, side: Side, sd: &dyn Fn(V3) -> f64) -> bool {
    let d = p.domain();
    let at = |f: f64| match side {
        Side::U0 => p.eval(d[0], d[2] + f * (d[3] - d[2])),
        Side::U1 => p.eval(d[1], d[2] + f * (d[3] - d[2])),
        Side::V0 => p.eval(d[0] + f * (d[1] - d[0]), d[2]),
        Side::V1 => p.eval(d[0] + f * (d[1] - d[0]), d[3]),
    };
    let k = 64;
    let mut stack: Vec<(f64, f64, V3, V3, u32)> = Vec::new();
    let mut prev = at(0.0);
    for i in 1..=k {
        let f = i as f64 / k as f64;
        let x = at(f);
        stack.push((f - 1.0 / k as f64, f, prev, x, 0));
        prev = x;
    }
    while let Some((f0, f1, x0, x1, depth)) = stack.pop() {
        let chord = norm(sub(x1, x0));
        let (d0, d1) = (sd(x0), sd(x1));
        if d0 > 2.0 * chord && d1 > 2.0 * chord {
            continue;
        }
        if d0.is_nan() || d1.is_nan() || d0 <= 0.0 || d1 <= 0.0 || depth >= 24 {
            return false;
        }
        let fm = 0.5 * (f0 + f1);
        let xm = at(fm);
        stack.push((f0, fm, x0, xm, depth + 1));
        stack.push((fm, f1, xm, x1, depth + 1));
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The membership walk's derivatives and bounds: `ṗ`, `p̈` of `p = M(t)⁻¹x` from the body
    /// twist against central differences, and `pull_back_bounds` and `body_speed_bound` at least
    /// what is seen (speed, acceleration and jerk by differences over the range) for a compound
    /// motion with turns about skew lines and a slide.
    #[test]
    fn pulled_back_derivatives_and_their_bounds() {
        let m = CompoundMotion::new()
            .turn([0.0, 12.0, 0.0], [1.0, 0.0, 0.0], 1.0)
            .slide([0.3, -0.2, 0.5])
            .turn([1.0, 0.0, 0.0], [0.0, 0.3, 1.0], 7.0 / 15.0);
        let (t0, t1, tmax) = (-1.2, 1.2, 1.2);
        for x in [[30.0, 2.0, 14.0], [-5.0, 8.0, 1.0], [0.0, 0.0, 0.0]] {
            let p = |t: f64| m.inverse(t, x);
            let d2 = |t: f64| pull_d2(&body_twist(&m, t), p(t));
            let (v, a, j) = m.pull_back_bounds(x, 0.0, tmax);
            let h = 1e-3;
            let (mut sv, mut sa, mut sj) = (0.0f64, 0.0f64, 0.0f64);
            for k in 0..=400 {
                let t = t0 + (t1 - t0) * k as f64 / 400.0;
                let (dp, ddp) = d2(t);
                let fd1 = scale(sub(p(t + h), p(t - h)), 0.5 / h);
                let fd2 = scale(add(sub(p(t + h), scale(p(t), 2.0)), p(t - h)), 1.0 / (h * h));
                assert!(norm(sub(dp, fd1)) < 1e-5 * (1.0 + norm(dp)), "ṗ {dp:?} vs {fd1:?}");
                assert!(norm(sub(ddp, fd2)) < 1e-4 * (1.0 + norm(ddp)), "p̈ {ddp:?} vs {fd2:?}");
                sv = sv.max(norm(dp));
                sa = sa.max(norm(ddp));
                sj = sj.max(norm(scale(sub(d2(t + h).1, d2(t - h).1), 0.5 / h)));
                // the world speed of the body point at p(t)
                let ws = norm(sub(m.apply(t + h, p(t)), m.apply(t - h, p(t)))) * 0.5 / h;
                assert!(ws <= m.body_speed_bound(p(t), 0.0, tmax) * (1.0 + 1e-6), "body speed {ws}");
            }
            assert!(sv <= v && sa <= a && sj <= j * (1.0 + 1e-6), "seen {sv} {sa} {sj}, bounds {v} {a} {j}");
        }
    }

    pub(crate) fn cube(c: V3, a: f64) -> Polyhedron {
        let h = 0.5 * a;
        let vertices: Vec<V3> = (0..8)
            .map(|i| [c[0] + if i & 1 == 1 { h } else { -h }, c[1] + if i & 2 == 2 { h } else { -h }, c[2] + if i & 4 == 4 { h } else { -h }])
            .collect();
        let faces = vec![vec![0, 2, 3, 1], vec![4, 5, 7, 6], vec![0, 1, 5, 4], vec![2, 6, 7, 3], vec![0, 4, 6, 2], vec![1, 3, 7, 5]];
        Polyhedron { vertices, faces }
    }

    /// A raw boundary with collapsed sides: a cube whose faces are fans round their centres.
    /// Meshing, trimming and assembly take the centres as single points (degenerate edges).
    #[test]
    fn a_cube_of_fans_closes() {
        let tool = cube([0.3, -0.2, 0.1], 1.0);
        let pl = planes(&tool).unwrap();
        let mut patches: Vec<Box<dyn Patch>> = Vec::new();
        let mut glue = Vec::new();
        let mut collapsed = Vec::new();
        let mut by_edge = std::collections::HashMap::new();
        for f in &tool.faces {
            let m = f.len();
            let c = scale(f.iter().fold([0.0; 3], |s, &v| add(s, tool.vertices[v])), 1.0 / m as f64);
            let first = patches.len();
            for i in 0..m {
                let (a, b) = (f[i], f[(i + 1) % m]);
                patches.push(Box::new(Fan { c, a: tool.vertices[a], b: tool.vertices[b] }));
                collapsed.push((first + i, Side::V0));
                by_edge.insert((a, b), first + i);
            }
            for i in 0..m {
                glue.push(Glue { pa: first + i, a: Side::U1, pb: first + (i + 1) % m, b: Side::U0, flip: false });
            }
        }
        for (&(a, b), &p) in &by_edge {
            if a < b {
                glue.push(Glue { pa: p, a: Side::V1, pb: by_edge[&(b, a)], b: Side::V1, flip: true });
            }
        }
        let inside = move |x: V3| pl.iter().map(|(n, d)| dot(*n, x) - d).fold(f64::NEG_INFINITY, f64::max);
        let grids = vec![(4, 4); patches.len()];
        let raw = RawShell { patches, glue, inside: Box::new(inside), size: 3f64.sqrt(), free: Vec::new(), collapsed, work_sd: None, embedded: 0..0 };
        let (s, rep) = crate::assemble::solid_from_raw(&raw, &grids).unwrap();
        assert_eq!(rep.faces, 24);
        let v = occt_gprop::brep_gprop::volume_properties(&s, false, false).unwrap().mass();
        let a = occt_gprop::brep_gprop::surface_properties(&s, false).unwrap().mass();
        assert!((v - 1.0).abs() < 1e-9, "{v}");
        assert!((a - 6.0).abs() < 1e-9, "{a}");
        let _ = Arc::new(0);
    }

    /// A cube slid along a slant: the Minkowski sum of the cube and the segment, whose volume is
    /// the cube's plus the segment's length times the cube's shadow square to it
    /// (`|v̂x| + |v̂y| + |v̂z|` for the unit cube). No face has a contact line; the sheets are the
    /// six exposed edges' parallelograms and the caps.
    #[test]
    fn a_cube_slid_aslant() {
        let tool = cube([0.0; 3], 1.0);
        let v = [1.0, 2.0, 3.0];
        let m = CompoundMotion::new().slide(v);
        let (s, rep) = crate::sweep_polyhedron_report(&tool, &m, 0.0, 1.0).unwrap();
        let vol = occt_gprop::brep_gprop::volume_properties(&s, false, false).unwrap().mass();
        let expect = 1.0 + 6.0;
        assert!((vol - expect).abs() < 1e-9 * expect, "{vol} vs {expect} ({rep:?})");
    }

    /// brep-bench `swept/tumbling-cube`: a cube turned about a vertical line while seen from a
    /// frame turning about a horizontal one. next.BREP and cadrs agree to 4.6e-10 on
    /// 11.099319388249999 / 35.165280050899995.
    #[test]
    #[cfg_attr(debug_assertions, ignore = "slow unoptimised: cargo test --release")]
    fn the_tumbling_cube() {
        let tool = cube([3.0, 0.0, 2.0], 1.2);
        let m = CompoundMotion::new().turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.25).turn([0.0, 0.5, 0.5], [1.0, 0.0, 0.0], -1.0);
        let a = 75f64.to_radians();
        let (s, rep) = crate::sweep_polyhedron_report(&tool, &m, -a, a).unwrap();
        let v = occt_gprop::brep_gprop::volume_properties_eps(&s, 1e-9, false, false).unwrap().0.mass();
        let ar = occt_gprop::brep_gprop::surface_properties_eps(&s, 1e-9, false).unwrap().0.mass();
        let (ev, ea) = (11.099319388249999, 35.165280050899995);
        assert!((v - ev).abs() < 1e-8 * ev, "volume {v} vs {ev} ({rep:?})");
        assert!((ar - ea).abs() < 1e-8 * ea, "area {ar} vs {ea} ({rep:?})");
    }

    /// A root of the event functions exactly at a sample time is a root when the function
    /// changes sign through it (a tooth centred on the line of contact meets one at t = 0), and
    /// a refusal when it only touches zero there.
    #[test]
    fn a_root_on_a_sample_is_kept_and_a_touch_refused() {
        let r = roots(&|t| t, -1.0, 1.0, 10, 1.0, "f").unwrap();
        assert_eq!(r, vec![0.0]);
        assert!(roots(&|t| t * t, -1.0, 1.0, 10, 1.0, "f").is_err());
    }

    /// Faces given as loops either way round come out wound counter-clockwise from outside,
    /// with shared corners merged; a prism of a square is the box.
    #[test]
    fn polyhedra_from_loops_and_prisms() {
        let f = crate::planar::Frame::new([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let p = Polyhedron::prism(&f, &[[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]], 0.0, 0.5).unwrap();
        assert_eq!(p.vertices.len(), 8);
        assert_eq!(p.faces.len(), 6);
        p.check().unwrap();
        let b = Polyhedron::cuboid([1.0, 2.0, 3.0], [3.0, 3.0, 3.5]);
        let mut pl: Vec<(V3, f64)> = planes(&p).unwrap();
        let mut bl: Vec<(V3, f64)> = planes(&b).unwrap();
        let key = |x: &(V3, f64)| (x.0[0] * 7.0 + x.0[1] * 3.0 + x.0[2]) as i64;
        pl.sort_by_key(key);
        bl.sort_by_key(key);
        for (a, c) in pl.iter().zip(&bl) {
            assert!(norm(sub(a.0, c.0)) < 1e-15 && (a.1 - c.1).abs() < 1e-14, "{a:?} vs {c:?}");
        }
        // a face wound inward is turned round
        let mut loops: Vec<Vec<V3>> = b.faces.iter().map(|f| f.iter().map(|&i| b.vertices[i]).collect()).collect();
        loops[2].reverse();
        Polyhedron::from_loops(&loops).unwrap().check().unwrap();
    }

    /// The bench's bevel pinion tooth: the frustum of the pyramid with apex O over a trapezoid
    /// square to g = (2, 0, 1)/√5 at 15√5, cut square to g at 15√5 − 12 and 15√5 + 2.
    fn bevel_tooth() -> Polyhedron {
        let r5 = 5f64.sqrt();
        let (g, d) = ([2.0 / r5, 0.0, 1.0 / r5], [-1.0 / r5, 0.0, 2.0 / r5]);
        let s = 15.0 * r5;
        let tan = 20f64.to_radians().tan();
        let trap: Vec<V3> = [(2.5, -1.0), (2.5, 1.0), (-2.5, 1.0), (-2.5, -1.0)]
            .iter()
            .map(|&(u, w): &(f64, f64)| [g[0] * s + d[0] * u, w * (std::f64::consts::FRAC_PI_2 - u * tan), g[2] * s + d[2] * u])
            .collect();
        let near: Vec<V3> = trap.iter().map(|&c| scale(c, (s - 12.0) / s)).collect();
        let far: Vec<V3> = trap.iter().map(|&c| scale(c, (s + 2.0) / s)).collect();
        let mut loops = vec![near.clone(), far.clone()];
        for i in 0..4 {
            let j = (i + 1) % 4;
            loops.push(vec![near[i], near[j], far[j], far[i]]);
        }
        Polyhedron::from_loops(&loops).unwrap()
    }

    /// The bench's bevel blank: the quadrilateral s·g + u·d turned about z.
    fn bevel_blank() -> RevolvedBlank {
        let r5 = 5f64.sqrt();
        let s = 15.0 * r5;
        let at = |s: f64, u: f64| [(2.0 * s - u) / r5, (s + 2.0 * u) / r5];
        RevolvedBlank { profile: vec![at(s, -2.0), at(s, 6.0), at(s - 10.0, 6.0), at(s - 10.0, -2.0 * (s - 10.0) / s)] }
    }

    /// brep-bench `swept/hypoid-gear-cut-by-its-pinion`: the bevel tooth turned by φ about z,
    /// under turns about skew axes, cut from the blank. cad-kernel and cadrs agree on
    /// 11792.24646125 / 5510.28426344 (to 5.9e-10 and 2.1e-9). Locks in: classifying pieces
    /// outside the blank without stepping near the sheets crossing them, the finest step that
    /// settles a piece alike, crossings ended on a collapsed side, and stretches of collapsed
    /// sides in loops.
    #[test]
    #[cfg_attr(debug_assertions, ignore = "slow unoptimised: cargo test --release")]
    fn the_hypoid_gear_cut_by_its_pinion() {
        let phi = (24.0 / (75.0 - 5.0 * 5f64.sqrt())).asin();
        let (c, sn) = (phi.cos(), phi.sin());
        let mut tool = bevel_tooth();
        for v in &mut tool.vertices {
            *v = [c * v[0] - sn * v[1], sn * v[0] + c * v[1], v[2]];
        }
        let m = CompoundMotion::new().turn([0.0, 12.0, 0.0], [1.0, 0.0, 0.0], 1.0).turn([0.0; 3], [0.0, 0.0, 1.0], 7.0 / 15.0);
        let a = 70f64.to_radians();
        let (s, rep) = crate::cut_revolved_blank_report(&bevel_blank(), &tool, &m, -a, a).unwrap();
        let v = occt_gprop::brep_gprop::volume_properties_eps(&s, 1e-9, false, false).unwrap().0.mass();
        let ar = occt_gprop::brep_gprop::surface_properties_eps(&s, 1e-9, false).unwrap().0.mass();
        let (ev, ea) = (11792.24646125, 5510.28426344);
        assert!((v - ev).abs() < 1e-8 * ev, "volume {v} vs {ev} ({rep:?})");
        assert!((ar - ea).abs() < 1e-8 * ea, "area {ar} vs {ea} ({rep:?})");
    }

    /// brep-bench `swept/straight-bevel-gear-cut-by-its-pinion` (unsettled): the tooth's end
    /// faces slide in their own planes at mid-mesh, but never reach the blank (certified), so
    /// the cut is built without them. No second kernel's number yet: integrating the membership
    /// test along lines through the tooth space (spacing 0.1, the same check puts the hypoid
    /// 1e-6 from its consensus) gives 11803.81 against 11803.8045 built.
    #[test]
    #[cfg_attr(debug_assertions, ignore = "slow unoptimised: cargo test --release")]
    fn the_straight_bevel_gear_cut_by_its_pinion() {
        let m = CompoundMotion::new().turn([0.0; 3], [1.0, 0.0, 0.0], 1.0).turn([0.0; 3], [0.0, 0.0, 1.0], 0.5);
        let a = 60f64.to_radians();
        let (s, rep) = crate::cut_revolved_blank_report(&bevel_blank(), &bevel_tooth(), &m, -a, a).unwrap();
        let v = occt_gprop::brep_gprop::volume_properties_eps(&s, 1e-9, false, false).unwrap().0.mass();
        assert!((v - 11803.8045).abs() < 2e-3, "volume {v} ({rep:?})");
    }

    /// brep-bench `swept/straight-bevel-gear-cut-by-its-pinion`: at t = 0 the tooth turns about
    /// the line of contact, square to its end faces, which then slide in their own planes; the
    /// arrangement there is not built, and the sweep of the whole tooth says so.
    #[test]
    fn an_instant_of_a_face_sliding_in_its_plane_is_refused() {
        let r5 = 5f64.sqrt();
        let (g, d) = ([2.0 / r5, 0.0, 1.0 / r5], [-1.0 / r5, 0.0, 2.0 / r5]);
        let s = 15.0 * r5;
        let tan = 20f64.to_radians().tan();
        let trap: Vec<V3> = [(2.5, -1.0), (2.5, 1.0), (-2.5, 1.0), (-2.5, -1.0)]
            .iter()
            .map(|&(u, w): &(f64, f64)| [g[0] * s + d[0] * u, w * (std::f64::consts::FRAC_PI_2 - u * tan), g[2] * s + d[2] * u])
            .collect();
        let near: Vec<V3> = trap.iter().map(|&c| scale(c, (s - 12.0) / s)).collect();
        let far: Vec<V3> = trap.iter().map(|&c| scale(c, (s + 2.0) / s)).collect();
        let mut loops = vec![near.clone(), far.clone()];
        for i in 0..4 {
            let j = (i + 1) % 4;
            loops.push(vec![near[i], near[j], far[j], far[i]]);
        }
        let tooth = Polyhedron::from_loops(&loops).unwrap();
        let m = CompoundMotion::new().turn([0.0; 3], [1.0, 0.0, 0.0], 1.0).turn([0.0; 3], [0.0, 0.0, 1.0], 0.5);
        let a = 60f64.to_radians();
        let e = raw_shell(&tooth, &m, -a, a).err().unwrap();
        assert!(e.contains("slides in its own plane for an instant"), "{e}");
    }
}
