//! Gears hobbed by their worms: a blank of revolution less everything a cylindrical worm's thread
//! passes through as the worm turns in mesh with it (a worm wheel, a helicon face gear).
//!
//! The worm's axis is square to the gear's (the z axis), along x through `(0, a_y, a_z)`. The worm
//! turns by `t` about +x while the gear turns by `t / N` about +z; seen from the gear the thread at
//! `t` is `R_z(−t/N) R_W(t) T`. The thread is a screw's: turning it by α about its axis moves it
//! by `−l·α` along it (`l` its lead per radian), so `R_W(t) T = T_x(−l t) T` and, seen from the
//! gear, the thread is a rack slid along its axis while the gear turns, `P(t) = R_z(−t/N)
//! T_x(−l t)`: a planar motion (the instantaneous axis is the line `x = l t, y = N l` parallel to
//! z in the thread's frame) of a tool that is no prism. Where the thread's ends never reach the
//! blank (checked) the finite thread cuts what the endless one cuts.
//!
//! Every envelope here is closed-form. A point `p` of a flank, normal `n`, meets the gear when
//! the motion's velocity is square to `n`; in the thread's frame that velocity is
//! `V(p) = −(1/N) ẑ × (p − l t x̂) − l x̂`, linear in `t`, so the contact time is
//! `l·t* = p_x − n_x (p_y − N l) / n_y`, and the point's place on the gear is `P(t*) p`. The
//! tooth space's boundary is, per flank, the flank carried to its contact (its sheet over the
//! flank's `(r, θ)`), the path of the tip edge between the flank's contact with it and the tip
//! cylinder's (whose contact is the generator `p_x = l t`), and the tip cylinder carried to its
//! contact: a torus about the gear's axis, the tooth space's floor. The other tooth spaces are
//! turned copies (the motion runs whole turns of the gear).
//!
//! The blank is a solid of revolution of a polygon in `(ρ, z)`, its faces revolved in four
//! quarters (a disk as a square and four ruled patches, so nothing is singular). The raw
//! boundary is the blank's closed shell and the tooth spaces' sheets, whose sides outside the
//! blank are left free (checked to lie outside it); the membership test is exact: in the blank,
//! and at no `t` inside the thread (`min_t` over the windows where the worm is near the point).

use crate::motion::{norm, sub, V3};
use crate::patch::{Glue, Patch, RawShell, Side};
use std::f64::consts::PI;
use std::sync::Arc;

/// A cylindrical worm's single-start thread with straight flanks in its axial section.
#[derive(Clone, Debug)]
pub struct Worm {
    /// The axis is the line through `(0, axis_y, axis_z)` along +x.
    pub axis_y: f64,
    pub axis_z: f64,
    /// Advance along the axis per radian of turn: positive for a right-hand thread.
    pub lead_per_radian: f64,
    pub r_root: f64,
    pub r_tip: f64,
    pub r_pitch: f64,
    /// The thread's axial half-width at the pitch radius.
    pub half_width: f64,
    /// The flanks' angle from square to the axis.
    pub flank_angle: f64,
    /// The thread's extent along the axis.
    pub x0: f64,
    pub x1: f64,
}

/// A blank of revolution about z hobbed by a worm turning in mesh with it.
#[derive(Clone, Debug)]
pub struct Hob {
    pub worm: Worm,
    /// The gear turns once per `teeth` turns of the worm.
    pub teeth: usize,
    /// The blank's meridian polygon, `(ρ, z)` corners in order (an edge on the axis is no face).
    pub blank: Vec<[f64; 2]>,
    pub t0: f64,
    pub t1: f64,
}

struct H {
    w: Worm,
    n: f64,
    l: f64,
    tan: f64,
    blank: Vec<[f64; 2]>,
}

fn rz(phi: f64, p: V3) -> V3 {
    let (s, c) = phi.sin_cos();
    [p[0] * c - p[1] * s, p[0] * s + p[1] * c, p[2]]
}

impl H {
    fn half(&self, r: f64) -> f64 {
        self.w.half_width - (r - self.w.r_pitch) * self.tan
    }
    /// A point of flank `s` (±1) in the thread's frame.
    fn flank(&self, s: f64, r: f64, th: f64) -> V3 {
        [self.l * th + s * self.half(r), self.w.axis_y + r * th.cos(), self.w.axis_z + r * th.sin()]
    }
    /// The flank's normal `p_θ × p_r` (not unit).
    fn flank_normal(&self, s: f64, r: f64, th: f64) -> V3 {
        let (sn, cs) = th.sin_cos();
        let hp = -self.tan;
        [-r, s * hp * r * cs - self.l * sn, self.l * cs + s * hp * r * sn]
    }
    /// The contact time of a point with normal `n` (`None` where the normal has no y part: the
    /// contact runs off to infinity).
    fn contact(&self, p: V3, n: V3) -> Option<f64> {
        if n[1].abs() <= 1e-12 * norm(n) {
            return None;
        }
        Some((p[0] - n[0] * (p[1] - self.n * self.l) / n[1]) / self.l)
    }
    /// The thread-frame point `p` placed on the gear at `t`.
    fn place(&self, t: f64, p: V3) -> V3 {
        rz(-t / self.n, [p[0] - self.l * t, p[1], p[2]])
    }
    fn flank_point(&self, s: f64, r: f64, th: f64) -> V3 {
        let p = self.flank(s, r, th);
        let t = self.contact(p, self.flank_normal(s, r, th)).unwrap_or(f64::NAN);
        self.place(t, p)
    }
    /// The tip edge of flank `s`: its contact with the flank's envelope and with the tip's.
    fn corner_times(&self, s: f64, th: f64) -> (f64, f64) {
        let e = self.flank(s, self.w.r_tip, th);
        let tf = self.contact(e, self.flank_normal(s, self.w.r_tip, th)).unwrap_or(f64::NAN);
        (tf, e[0] / self.l)
    }
    fn corner_point(&self, s: f64, th: f64, sigma: f64) -> V3 {
        let e = self.flank(s, self.w.r_tip, th);
        let (tf, tc) = self.corner_times(s, th);
        self.place(tf + sigma * (tc - tf), e)
    }
    /// The tip cylinder at its contact: axial offset `a` from the thread's centre line, angle `θ`.
    fn root_point(&self, a: f64, th: f64) -> V3 {
        let x = self.l * th + a;
        let p = [x, self.w.axis_y + self.w.r_tip * th.cos(), self.w.axis_z + self.w.r_tip * th.sin()];
        self.place(x / self.l, p)
    }
    /// The thread's membership function at a thread-frame point: negative inside.
    fn thread_f(&self, p: V3) -> f64 {
        let (dy, dz) = (p[1] - self.w.axis_y, p[2] - self.w.axis_z);
        let r = dy.hypot(dz);
        let th = dz.atan2(dy);
        let lead = 2.0 * PI * self.l.abs();
        let mut xi = p[0] - self.l * th;
        xi -= lead * (xi / lead).round();
        (self.w.r_root - r).max(r - self.w.r_tip).max(xi.abs() - self.half(r))
    }
}

/// The signed distance from `(ρ, z)` to the polygon's boundary: negative inside.
fn polygon_sd(poly: &[[f64; 2]], q: [f64; 2]) -> f64 {
    let mut d = f64::INFINITY;
    let mut inside = false;
    let n = poly.len();
    for i in 0..n {
        let (a, b) = (poly[i], poly[(i + 1) % n]);
        let e = [b[0] - a[0], b[1] - a[1]];
        let w = [q[0] - a[0], q[1] - a[1]];
        let f = ((w[0] * e[0] + w[1] * e[1]) / (e[0] * e[0] + e[1] * e[1])).clamp(0.0, 1.0);
        d = d.min((w[0] - f * e[0]).hypot(w[1] - f * e[1]));
        if (a[1] > q[1]) != (b[1] > q[1]) && q[0] < a[0] + (q[1] - a[1]) / (b[1] - a[1]) * e[0] {
            inside = !inside;
        }
    }
    if inside {
        -d
    } else {
        d
    }
}

pub(crate) fn blank_sd(poly: &[[f64; 2]], x: V3) -> f64 {
    polygon_sd(poly, [x[0].hypot(x[1]), x[2]])
}

/// The least of the thread's membership function over the motion, at a point of the gear:
/// over the windows of `t` in which the point, carried into the thread's frame, is within the tip
/// radius of the worm's axis (outside them it is plainly clear).
fn cut_f(h: &H, t0: f64, t1: f64, x: V3) -> f64 {
    let rho = x[0].hypot(x[1]);
    let (ay, az, rt) = (h.w.axis_y, h.w.axis_z, h.w.r_tip * (1.0 + 1e-9));
    let dz = x[2] - az;
    if dz.abs() >= rt || rho <= 0.0 {
        return f64::INFINITY;
    }
    let d = (rt * rt - dz * dz).sqrt();
    let (lo, hi) = ((ay - d) / rho, (ay + d) / rho);
    if hi < -1.0 || lo > 1.0 {
        return f64::INFINITY;
    }
    let (a, b) = (lo.clamp(-1.0, 1.0).asin(), hi.clamp(-1.0, 1.0).asin());
    let phx = x[1].atan2(x[0]);
    let n = h.n;
    let mut best = f64::INFINITY;
    let period = 2.0 * PI * n;
    for (pa, pb) in [(a, b), (PI - b, PI - a)] {
        // t = N (φ − φx) + 2πN m
        let (ta, tb) = (n * (pa - phx), n * (pb - phx));
        let m0 = ((t0 - tb) / period).floor() as i64;
        let m1 = ((t1 - ta) / period).ceil() as i64;
        for m in m0..=m1 {
            let (lo_t, hi_t) = ((ta + period * m as f64).max(t0), (tb + period * m as f64).min(t1));
            if hi_t <= lo_t {
                continue;
            }
            let g = |t: f64| {
                let q = rz(t / n, x);
                h.thread_f([q[0] + h.l * t, q[1], q[2]])
            };
            // the thread passes a point once per turn of the worm: sample a turn finely
            let steps = ((hi_t - lo_t) / (2.0 * PI / 96.0)).ceil().max(8.0) as usize;
            best = best.min(crate::planar::min_over_t(&g, lo_t, hi_t, steps));
        }
    }
    best
}

/// A flank carried to its contact, over `(r, θ)`.
struct Flank {
    h: Arc<H>,
    s: f64,
    dom: [f64; 4],
    rot: f64,
}

impl Patch for Flank {
    fn eval(&self, u: f64, v: f64) -> V3 {
        rz(self.rot, self.h.flank_point(self.s, u, v))
    }
    fn domain(&self) -> [f64; 4] {
        self.dom
    }
}

/// A tip edge's path between its two contacts, over `(θ, σ)`.
struct Corner {
    h: Arc<H>,
    s: f64,
    dom: [f64; 4],
    rot: f64,
}

impl Patch for Corner {
    fn eval(&self, u: f64, v: f64) -> V3 {
        rz(self.rot, self.h.corner_point(self.s, u, v))
    }
    fn domain(&self) -> [f64; 4] {
        self.dom
    }
}

/// The tip cylinder at its contact (the tooth space's floor), over (axial offset, θ).
struct Floor {
    h: Arc<H>,
    dom: [f64; 4],
    rot: f64,
}

impl Patch for Floor {
    fn eval(&self, u: f64, v: f64) -> V3 {
        rz(self.rot, self.h.root_point(u, v))
    }
    fn domain(&self) -> [f64; 4] {
        self.dom
    }
}

/// A quarter of a revolved meridian edge, over (θ, s).
struct Quarter {
    a: [f64; 2],
    b: [f64; 2],
    dom: [f64; 4],
}

impl Patch for Quarter {
    fn eval(&self, u: f64, v: f64) -> V3 {
        let rho = self.a[0] + v * (self.b[0] - self.a[0]);
        let z = self.a[1] + v * (self.b[1] - self.a[1]);
        [rho * u.cos(), rho * u.sin(), z]
    }
    fn domain(&self) -> [f64; 4] {
        self.dom
    }
}

/// The square in the middle of a disk.
struct Square {
    half: f64,
    z: f64,
}

impl Patch for Square {
    fn eval(&self, u: f64, v: f64) -> V3 {
        [u, v, self.z]
    }
    fn domain(&self) -> [f64; 4] {
        [-self.half, self.half, -self.half, self.half]
    }
}

/// A ruled patch of a disk between a side of its square (v = 0) and a quarter of its rim.
struct Ruled {
    c0: [f64; 2],
    c1: [f64; 2],
    th0: f64,
    radius: f64,
    z: f64,
}

impl Patch for Ruled {
    fn eval(&self, u: f64, v: f64) -> V3 {
        let s = [self.c0[0] + u * (self.c1[0] - self.c0[0]), self.c0[1] + u * (self.c1[1] - self.c0[1])];
        let a = self.th0 + u * 0.5 * PI;
        let c = [self.radius * a.cos(), self.radius * a.sin()];
        [(1.0 - v) * s[0] + v * c[0], (1.0 - v) * s[1] + v * c[1], self.z]
    }
    fn domain(&self) -> [f64; 4] {
        [0.0, 1.0, 0.0, 1.0]
    }
}

/// Builder state: patches, glues, free sides and mesh grids.
#[derive(Default)]
pub(crate) struct Shell {
    pub(crate) patches: Vec<Box<dyn Patch>>,
    pub(crate) glue: Vec<Glue>,
    pub(crate) free: Vec<(usize, Side)>,
    pub(crate) grids: Vec<(usize, usize)>,
}

impl Shell {
    fn add(&mut self, p: Box<dyn Patch>, grid: (usize, usize)) -> usize {
        self.patches.push(p);
        self.grids.push(grid);
        self.patches.len() - 1
    }
    fn glue(&mut self, pa: usize, a: Side, pb: usize, b: Side, flip: bool) {
        self.glue.push(Glue { pa, a, pb, b, flip });
    }
}

/// The quarters' start angles: the disks' squares have their corners on the quarter lines.
fn quarter_start(k: usize) -> f64 {
    -0.75 * PI + 0.5 * PI * k as f64
}

/// The blank's closed shell: every meridian edge revolved in four quarters (a disk as a square
/// and four ruled patches), consecutive edges glued along their common circle.
pub(crate) fn blank_shell(sh: &mut Shell, poly: &[[f64; 2]], n_quarter: usize, n_along: &dyn Fn(f64) -> usize) -> Result<(), String> {
    let n = poly.len();
    let on_axis = |p: [f64; 2]| p[0].abs() <= 1e-12;
    // per edge, the four (patch, side) at its start circle and at its end circle
    let mut ends: Vec<Option<([(usize, Side); 4], [(usize, Side); 4])>> = Vec::new();
    for i in 0..n {
        let (a, b) = (poly[i], poly[(i + 1) % n]);
        if (a[0] - b[0]).hypot(a[1] - b[1]) <= 0.0 {
            return Err("the blank's profile has a repeated corner".into());
        }
        if a[0] < 0.0 || b[0] < 0.0 {
            return Err("the blank's profile crosses the axis".into());
        }
        match (on_axis(a), on_axis(b)) {
            (true, true) => ends.push(None),
            (false, false) => {
                let len = (a[0] - b[0]).hypot(a[1] - b[1]);
                let mut q = [(0, Side::V0); 4];
                for k in 0..4 {
                    let th = quarter_start(k);
                    q[k] = (sh.add(Box::new(Quarter { a, b, dom: [th, th + 0.5 * PI, 0.0, 1.0] }), (n_quarter, n_along(len))), Side::V0);
                }
                for k in 0..4 {
                    sh.glue(q[k].0, Side::U1, q[(k + 1) % 4].0, Side::U0, false);
                }
                let start = q.map(|(p, _)| (p, Side::V0));
                let end = q.map(|(p, _)| (p, Side::V1));
                ends.push(Some((start, end)));
            }
            (ca, _) => {
                // a disk: its centre on the axis
                if (a[1] - b[1]).abs() > 1e-12 * (1.0 + a[1].abs()) {
                    return Err("the blank's profile meets the axis other than square to it (a cone's apex)".into());
                }
                let radius = if ca { b[0] } else { a[0] };
                let z = a[1];
                let half = 0.5 * radius;
                let corner = |k: usize| {
                    let th = quarter_start(k);
                    [half * 2f64.sqrt() * th.cos(), half * 2f64.sqrt() * th.sin()]
                };
                let sq = sh.add(Box::new(Square { half, z }), (n_quarter, n_quarter));
                let mut ruled = [0usize; 4];
                for k in 0..4 {
                    ruled[k] = sh.add(
                        Box::new(Ruled { c0: corner(k), c1: corner((k + 1) % 4), th0: quarter_start(k), radius, z }),
                        (n_quarter, n_along(0.5 * radius)),
                    );
                }
                sh.glue(sq, Side::V0, ruled[0], Side::V0, false);
                sh.glue(sq, Side::U1, ruled[1], Side::V0, false);
                sh.glue(sq, Side::V1, ruled[2], Side::V0, true);
                sh.glue(sq, Side::U0, ruled[3], Side::V0, true);
                for k in 0..4 {
                    sh.glue(ruled[k], Side::U1, ruled[(k + 1) % 4], Side::U0, false);
                }
                // the rim is the disk's start circle or its end circle, whichever is off the axis
                let rim = ruled.map(|p| (p, Side::V1));
                ends.push(Some((rim, rim)));
            }
        }
    }
    // consecutive edges meet on their common circle (edges on the axis end at a disk's centre)
    for i in 0..n {
        let j = (i + 1) % n;
        if on_axis(poly[j]) {
            continue;
        }
        let (Some((_, end_i)), Some((start_j, _))) = (&ends[i], &ends[j]) else {
            return Err("the blank's profile has a corner off the axis between edges that are no faces".into());
        };
        for k in 0..4 {
            sh.glue(end_i[k].0, end_i[k].1, start_j[k].0, start_j[k].1, false);
        }
    }
    Ok(())
}

/// Arcs (index ranges, inclusive, on a circular grid of `m` steps) covering the marked steps.
fn marked_arcs(mark: &[bool]) -> Vec<(i64, i64)> {
    let m = mark.len();
    if mark.iter().all(|&b| b) {
        return vec![(0, m as i64 - 1)];
    }
    let Some(start) = mark.iter().position(|&b| !b) else { return vec![] };
    let mut arcs = Vec::new();
    let mut cur: Option<i64> = None;
    for k in 1..=m {
        let i = (start + k) % m;
        let idx = (start + k) as i64;
        if mark[i] {
            if cur.is_none() {
                cur = Some(idx);
            }
        } else if let Some(a) = cur.take() {
            arcs.push((a, idx - 1));
        }
    }
    arcs
}

/// The raw boundary of a hobbed gear, with its exact membership test, and mesh grids.
pub fn raw_shell(hob: &Hob) -> Result<(RawShell<'static>, Vec<(usize, usize)>), String> {
    let w = &hob.worm;
    if hob.teeth == 0 {
        return Err("a gear needs teeth".into());
    }
    let n = hob.teeth as f64;
    let l = w.lead_per_radian;
    if l == 0.0 || !(w.r_root > 0.0 && w.r_root < w.r_tip) {
        return Err("the worm's thread needs a lead and a root under its tip".into());
    }
    let turns = (hob.t1 - hob.t0) / (2.0 * PI * n);
    if turns < 0.5 || (turns - turns.round()).abs() > 1e-12 * turns.max(1.0) {
        return Err("only whole turns of the gear are hobbed (every tooth space cut alike)".into());
    }
    let h = Arc::new(H { w: w.clone(), n, l, tan: w.flank_angle.tan(), blank: hob.blank.clone() });
    let lead = 2.0 * PI * l.abs();
    for r in [w.r_root, w.r_tip] {
        let hw = h.half(r);
        if hw <= 0.0 || 2.0 * hw >= lead {
            return Err("the thread's width leaves no gap between its turns, or none at all".into());
        }
    }
    let poly = &hob.blank;
    if poly.len() < 3 {
        return Err("the blank's profile needs three corners".into());
    }
    // the problem's size: the blank's box
    let rmax = poly.iter().map(|p| p[0]).fold(0.0, f64::max);
    let (zlo, zhi) = poly.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, p| (a.0.min(p[1]), a.1.max(p[1])));
    let size = (8.0 * rmax * rmax + (zhi - zlo).powi(2)).sqrt();
    // the thread beyond its ends never reaches the blank: its tube there, turned about the gear's
    // axis, nearest the axis where x is
    for xe in [w.x1.max(0.0), w.x0.min(0.0)] {
        let (nr, nt) = (256, 2048);
        for i in 0..=nr {
            let r = w.r_tip * i as f64 / nr as f64;
            for j in 0..nt {
                let th = 2.0 * PI * j as f64 / nt as f64;
                let (y, z) = (w.axis_y + r * th.cos(), w.axis_z + r * th.sin());
                let q = [xe.hypot(y), z];
                // the grid's spacing as the margin (the distance is 1-Lipschitz)
                if polygon_sd(poly, q) <= 2.0 * PI * w.r_tip / nt as f64 + w.r_tip / nr as f64 {
                    return Err("the worm's thread ends reach the blank".into());
                }
            }
        }
    }
    let inside_blank = |x: V3| blank_sd(poly, x) < 0.0;
    // the flanks' angular range: every θ whose flank points land in the blank, on a fine circle
    const M: usize = 2880;
    let step = 2.0 * PI / M as f64;
    let nr = 24;
    let r_at = |i: usize| w.r_root + (w.r_tip - w.r_root) * i as f64 / nr as f64;
    let mut mark = vec![false; M];
    for (j, mk) in mark.iter_mut().enumerate() {
        let th = j as f64 * step;
        for s in [-1.0, 1.0] {
            for i in 0..=nr {
                let x = h.flank_point(s, r_at(i), th);
                if x[0].is_finite() && inside_blank(x) {
                    *mk = true;
                }
            }
        }
    }
    // one range of θ holding them all: the complement of the widest unmarked gap
    let arcs = marked_arcs(&mark);
    if arcs.is_empty() {
        return Err("the worm never reaches the blank".into());
    }
    let arcs = if arcs.len() == 1 {
        arcs
    } else {
        let m = M as i64;
        let (mut best, mut at) = (-1i64, 0usize);
        for k in 0..arcs.len() {
            let next = if k + 1 < arcs.len() { arcs[k + 1].0 } else { arcs[0].0 + m };
            let gap = next - arcs[k].1;
            if gap > best {
                best = gap;
                at = k;
            }
        }
        let start = if at + 1 < arcs.len() { arcs[at + 1].0 } else { arcs[0].0 + m };
        vec![(start, arcs[at].1 + m)]
    };
    // a side is clear of the blank where, between samples, both ends are farther from the blank
    // than twice their chord (bisected until they are, or the side is found in the blank)
    let side_clear = |pts: &dyn Fn(f64) -> V3| -> bool {
        let k = 64;
        let mut stack: Vec<(f64, f64, V3, V3, u32)> = Vec::new();
        let mut prev = pts(0.0);
        for i in 1..=k {
            let f = i as f64 / k as f64;
            let x = pts(f);
            stack.push((f - 1.0 / k as f64, f, prev, x, 0));
            prev = x;
        }
        while let Some((f0, f1, x0, x1, depth)) = stack.pop() {
            let chord = norm(sub(x1, x0));
            let (d0, d1) = (blank_sd(poly, x0), blank_sd(poly, x1));
            if d0 > 2.0 * chord && d1 > 2.0 * chord {
                continue;
            }
            if d0.is_nan() || d1.is_nan() || d0 <= 0.0 || d1 <= 0.0 || depth >= 24 {
                return false;
            }
            let fm = 0.5 * (f0 + f1);
            let xm = pts(fm);
            stack.push((f0, fm, x0, xm, depth + 1));
            stack.push((fm, f1, xm, x1, depth + 1));
        }
        true
    };
    // widen until the flanks' angular sides and root sides are clear of the blank
    let (a0, b0) = arcs[0];
    let mut grow = 2i64;
    let (th_lo, th_hi) = loop {
        let (lo, hi) = ((a0 - grow) as f64 * step, (b0 + grow) as f64 * step);
        if hi - lo >= 2.0 * PI - 4.0 * step {
            return Err("the thread meets the blank all round its turn".into());
        }
        let clear = [-1.0, 1.0].iter().all(|&s| {
            side_clear(&|f| h.flank_point(s, w.r_root + f * (w.r_tip - w.r_root), lo))
                && side_clear(&|f| h.flank_point(s, w.r_root + f * (w.r_tip - w.r_root), hi))
                && side_clear(&|f| h.flank_point(s, w.r_root, lo + f * (hi - lo)))
        });
        if clear {
            break (lo, hi);
        }
        grow += 4;
        if grow > (M / 4) as i64 {
            return Err("the flanks' sheets do not leave the blank on their sides".into());
        }
    };
    // the contact must stay finite over the flanks
    for s in [-1.0, 1.0] {
        let mut sign = 0.0;
        for j in 0..=1000 {
            let th = th_lo + (th_hi - th_lo) * j as f64 / 1000.0;
            for i in 0..=nr {
                let ny = h.flank_normal(s, r_at(i), th)[1];
                if sign == 0.0 {
                    sign = ny.signum();
                } else if ny * sign <= 0.0 {
                    return Err("a flank's contact with the gear runs off to infinity inside its range".into());
                }
            }
        }
    }
    // the tip edges' and the floor's angular ranges: where their points land in the blank
    let j_lo = (th_lo / step).round() as i64;
    let j_hi = (th_hi / step).round() as i64;
    let span = (j_hi - j_lo) as usize;
    let mut emark = vec![false; span + 1];
    let h_tip = h.half(w.r_tip);
    for (jj, mk) in emark.iter_mut().enumerate() {
        let th = (j_lo + jj as i64) as f64 * step;
        for s in [-1.0, 1.0] {
            for i in 0..=16 {
                if inside_blank(h.corner_point(s, th, i as f64 / 16.0)) {
                    *mk = true;
                }
            }
        }
        for i in 0..=16 {
            if inside_blank(h.root_point(-h_tip + 2.0 * h_tip * i as f64 / 16.0, th)) {
                *mk = true;
            }
        }
    }
    // runs of marks, widened until their ends are clear
    let mut intervals: Vec<(f64, f64)> = Vec::new();
    let mut jj = 0;
    while jj <= span {
        if !emark[jj] {
            jj += 1;
            continue;
        }
        let a = jj;
        while jj <= span && emark[jj] {
            jj += 1;
        }
        let b = jj - 1;
        let mut g = 2usize;
        loop {
            if a < g || b + g > span {
                return Err("the worm's tip meets the blank at the edge of the flanks' range".into());
            }
            let (lo, hi) = ((j_lo + (a - g) as i64) as f64 * step, (j_lo + (b + g) as i64) as f64 * step);
            let clear = |th: f64| {
                [-1.0, 1.0].iter().all(|&s| side_clear(&|f| h.corner_point(s, th, f))) && side_clear(&|f| h.root_point(-h_tip + 2.0 * h_tip * f, th))
            };
            if clear(lo) && clear(hi) {
                intervals.push((lo, hi));
                break;
            }
            g += 2;
        }
    }
    // merge overlapping
    intervals.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for (a, b) in intervals {
        match merged.last_mut() {
            Some(m) if a <= m.1 + 2.0 * step => m.1 = m.1.max(b),
            _ => merged.push((a, b)),
        }
    }
    if merged.first().is_some_and(|m| m.0 <= th_lo + step) || merged.last().is_some_and(|m| m.1 >= th_hi - step) {
        return Err("the worm's tip meets the blank at the edge of the flanks' range".into());
    }
    // in them the tip edge's two contacts differ (its path is a sheet), and the flanks' tip sides
    // outside them are clear
    for &(a, b) in &merged {
        for s in [-1.0, 1.0] {
            for j in 0..=2000 {
                let th = a + (b - a) * j as f64 / 2000.0;
                let (tf, tc) = h.corner_times(s, th);
                let gap = (tc - tf).abs();
                if gap.is_nan() || gap <= 1e-9 * (1.0 + tc.abs()) {
                    return Err("the worm's tip edge touches the flank's and the tip's envelopes at once inside the blank".into());
                }
            }
        }
    }
    let mut cuts = vec![th_lo];
    for &(a, b) in &merged {
        cuts.push(a);
        cuts.push(b);
    }
    cuts.push(th_hi);
    for s in [-1.0, 1.0] {
        for (k, wnd) in cuts.windows(2).enumerate() {
            if k % 2 == 0 && !side_clear(&|f| h.flank_point(s, w.r_tip, wnd[0] + f * (wnd[1] - wnd[0]))) {
                return Err("a flank's tip side passes through the blank".into());
            }
        }
    }
    // the shell: the blank, then the tooth spaces
    let mut sh = Shell::default();
    let n_quarter = 24 * hob.teeth.div_ceil(4).max(4);
    let unit = size / 400.0;
    let n_along = |len: f64| ((len / unit).ceil() as usize).clamp(4, 64);
    blank_shell(&mut sh, poly, n_quarter, &n_along)?;
    let n_blank = sh.patches.len();
    let nth = |a: f64, b: f64| (((b - a) / 0.02).ceil() as usize).clamp(4, 400);
    let (n_r, n_sigma, n_axial) = (16usize, 8usize, 8usize);
    for tooth in 0..hob.teeth {
        let rot = -2.0 * PI * tooth as f64 / n;
        let mut flank_ids: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
        for (si, s) in [-1.0f64, 1.0].into_iter().enumerate() {
            for wnd in cuts.windows(2) {
                let dom = [w.r_root, w.r_tip, wnd[0], wnd[1]];
                let id = sh.add(Box::new(Flank { h: h.clone(), s, dom, rot }), (n_r, nth(wnd[0], wnd[1])));
                flank_ids[si].push(id);
            }
            let ids = &flank_ids[si];
            for k in 0..ids.len() {
                sh.free.push((ids[k], Side::U0));
                if k + 1 < ids.len() {
                    sh.glue(ids[k], Side::V1, ids[k + 1], Side::V0, false);
                }
                if k % 2 == 0 {
                    sh.free.push((ids[k], Side::U1));
                }
            }
            sh.free.push((ids[0], Side::V0));
            sh.free.push((*ids.last().unwrap(), Side::V1));
        }
        for (m, &(a, b)) in merged.iter().enumerate() {
            let k = 2 * m + 1;
            let nt = nth(a, b);
            let mut corner = [0usize; 2];
            for (si, s) in [-1.0f64, 1.0].into_iter().enumerate() {
                let id = sh.add(Box::new(Corner { h: h.clone(), s, dom: [a, b, 0.0, 1.0], rot }), (nt, n_sigma));
                sh.glue(flank_ids[si][k], Side::U1, id, Side::V0, false);
                sh.free.push((id, Side::U0));
                sh.free.push((id, Side::U1));
                corner[si] = id;
            }
            let floor = sh.add(Box::new(Floor { h: h.clone(), dom: [-h_tip, h_tip, a, b], rot }), (n_axial, nt));
            sh.glue(floor, Side::U0, corner[0], Side::V1, false);
            sh.glue(floor, Side::U1, corner[1], Side::V1, false);
            sh.free.push((floor, Side::V0));
            sh.free.push((floor, Side::V1));
        }
    }
    let hc = h.clone();
    let (t0, t1) = (hob.t0, hob.t1);
    let inside = move |x: V3| blank_sd(&hc.blank, x).max(-cut_f(&hc, t0, t1, x));
    let grids = sh.grids;
    Ok((RawShell { patches: sh.patches, glue: sh.glue, inside: Box::new(inside), size, free: sh.free, collapsed: Vec::new(), work_sd: None, embedded: 0..n_blank }, grids))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wheel() -> Hob {
        Hob {
            worm: Worm {
                axis_y: 40.0,
                axis_z: 0.0,
                lead_per_radian: 1.0,
                r_root: 7.5,
                r_tip: 12.5,
                r_pitch: 10.0,
                half_width: 0.5 * PI,
                flank_angle: 20f64.to_radians(),
                x0: -20.0,
                x1: 20.0,
            },
            teeth: 30,
            blank: vec![[0.0, -6.0], [32.0, -6.0], [32.0, 6.0], [0.0, 6.0]],
            t0: 0.0,
            t1: 60.0 * PI,
        }
    }

    /// The contact time puts the flank's point where the motion's velocity is square to it: the
    /// sheet is tangent to the flank carried there, and its point is on the thread's boundary.
    #[test]
    fn a_flank_point_meets_the_gear_at_its_contact_time() {
        let hob = wheel();
        let h = H { w: hob.worm.clone(), n: 30.0, l: 1.0, tan: 20f64.to_radians().tan(), blank: hob.blank.clone() };
        for &(s, r, th) in &[(1.0, 10.0, PI), (-1.0, 11.0, PI + 0.2), (1.0, 8.0, PI - 0.3)] {
            let p = h.flank(s, r, th);
            let n = h.flank_normal(s, r, th);
            let t = h.contact(p, n).unwrap();
            // the point's velocity seen from the thread at t, square to the normal
            let v = [-(1.0 / 30.0) * -p[1] - 1.0, -(1.0 / 30.0) * (p[0] - t), 0.0];
            let g = n[0] * v[0] + n[1] * v[1];
            assert!(g.abs() < 1e-12 * norm(n), "{g}");
            // on the thread's flank: its membership function vanishes there
            assert!(h.thread_f(p).abs() < 1e-12, "{}", h.thread_f(p));
            // and it lies on the gear where the thread at t puts it
            let x = h.place(t, p);
            let back = rz(t / 30.0, x);
            assert!((back[0] + t - p[0]).abs() < 1e-12 && (back[1] - p[1]).abs() < 1e-12);
        }
        // the corner's two contacts glue to the flank's sheet and to the floor
        let th = PI + 0.1;
        for s in [-1.0, 1.0] {
            let a = h.corner_point(s, th, 0.0);
            let b = h.flank_point(s, 12.5, th);
            assert!(norm(sub(a, b)) < 1e-12);
            let c = h.corner_point(s, th, 1.0);
            let d = h.root_point(s * h.half(12.5), th);
            assert!(norm(sub(c, d)) < 1e-12);
        }
    }

    #[test]
    fn the_blank_shell_closes() {
        let mut sh = Shell::default();
        blank_shell(&mut sh, &[[0.0, -6.0], [32.0, -6.0], [32.0, 6.0], [0.0, 6.0]], 8, &|_| 4).unwrap();
        // every side glued once
        let mut count = std::collections::HashMap::new();
        for g in &sh.glue {
            *count.entry((g.pa, g.a)).or_insert(0) += 1;
            *count.entry((g.pb, g.b)).or_insert(0) += 1;
            for k in 0..=8 {
                let f = k as f64 / 8.0;
                let pa = side(&*sh.patches[g.pa], g.a, f);
                let pb = side(&*sh.patches[g.pb], g.b, if g.flip { 1.0 - f } else { f });
                assert!(norm(sub(pa, pb)) < 1e-12, "glue {g:?} at {f}: {pa:?} vs {pb:?}");
            }
        }
        for k in 0..sh.patches.len() {
            for s in [Side::U0, Side::U1, Side::V0, Side::V1] {
                assert_eq!(count.get(&(k, s)).copied().unwrap_or(0), 1, "patch {k} side {s:?}");
            }
        }
    }

    /// brep-bench `swept/worm-wheel-hobbed-by-its-worm`: thirty tooth spaces cut whole. No closed
    /// form; cad-kernel and cadrs, built independently, agree to 1.6e-9 on 34429.34924855 /
    /// 10356.5110815, and this crate lands within 1e-9 of their mean.
    #[test]
    #[cfg_attr(debug_assertions, ignore = "minutes unoptimised (7 s optimised): cargo test --release")]
    fn the_worm_wheel_matches_two_independent_kernels() {
        let (s, rep) = crate::sweep_hob_report(&wheel()).unwrap();
        let v = occt_gprop::brep_gprop::volume_properties_eps(&s, 1e-9, false, false).unwrap().0.mass();
        let ar = occt_gprop::brep_gprop::surface_properties_eps(&s, 1e-9, false).unwrap().0.mass();
        let (ev, ea) = (34429.34924855, 10356.5110815);
        assert!((v - ev).abs() < 2e-9 * ev, "volume {v} vs {ev} ({rep:?})");
        assert!((ar - ea).abs() < 4e-9 * ea, "area {ar} vs {ea} ({rep:?})");
        assert_eq!(rep.faces, 314);
    }

    /// A worm that does not mesh (its pitch line off the instantaneous axis) cuts a tooth space
    /// whose tip edge meets both envelopes at once inside the flanks' range, or whose flanks'
    /// contact runs off to infinity there; such shapes are refused, not guessed.
    #[test]
    fn what_the_construction_cannot_vouch_for_is_refused() {
        let mut h = wheel();
        h.teeth = 24;
        h.t1 = 48.0 * PI;
        assert!(raw_shell(&h).is_err());
        let mut h = wheel();
        h.t1 = 30.0 * PI;
        assert!(raw_shell(&h).err().unwrap().contains("whole turns"));
        let mut h = wheel();
        h.worm.x1 = 5.0;
        assert!(raw_shell(&h).err().unwrap().contains("ends reach the blank"));
    }

    fn side(p: &dyn Patch, s: Side, f: f64) -> V3 {
        let d = p.domain();
        match s {
            Side::U0 => p.eval(d[0], d[2] + f * (d[3] - d[2])),
            Side::U1 => p.eval(d[1], d[2] + f * (d[3] - d[2])),
            Side::V0 => p.eval(d[0] + f * (d[1] - d[0]), d[2]),
            Side::V1 => p.eval(d[0] + f * (d[1] - d[0]), d[3]),
        }
    }

    #[test]
    fn the_wheel_raw_shell_is_glued_where_its_sheets_meet() {
        let (raw, _) = raw_shell(&wheel()).unwrap();
        for g in &raw.glue {
            for k in 0..=16 {
                let f = k as f64 / 16.0;
                let pa = side(&*raw.patches[g.pa], g.a, f);
                let pb = side(&*raw.patches[g.pb], g.b, if g.flip { 1.0 - f } else { f });
                assert!(norm(sub(pa, pb)) < 1e-9, "glue {g:?} at {f}: {pa:?} vs {pb:?}");
            }
        }
    }
}
