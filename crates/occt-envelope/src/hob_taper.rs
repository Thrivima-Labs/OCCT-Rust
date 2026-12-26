//! Gears hobbed by worms on a cone or a cylinder, the contact charted by its place along the worm
//! (a spiroid face gear, a helicon face gear).
//!
//! The worm's axis is square to the gear's (the z axis), along x through `(0, a, c)`. The worm
//! turns by `t` about +x while the gear turns by `t / N` about +z. Its thread's pitch line lies on
//! the cone `r = R(x) = R₀ + κ x`; with `u = r − R(x)` between its root and its tip and
//! `ξ = x − l θ` in its own frame, the thread is `|ξ| ≤ w − u tan φ` (`l` the lead per radian).
//!
//! # The contact
//!
//! Everything is told in the frame the two axes stand still in. There the thread's radii do not
//! move and turning it only shifts its middle line, `ξ = x + l t − l θ`, so a point `(x, r, θ)`
//! names a place where the thread's flank, tip edge or tip passes at some `t`, and the thread
//! moves there relative to the gear with a velocity that does not depend on `t`:
//! `V = x̂ × (p − A) − (1/N) ẑ × p`. The part with outward normal `n` can bound what the thread
//! sweeps where `n · V = 0`:
//!
//! * the tip cone, `n = (−κ, cos θ, sin θ)`: `g_c = −(κ a + (x + κ r) cos θ) / N`;
//! * flank `s = ±1` (outward `n = s ∇ξ + tan φ ∇u`): `g_f = −s l + ((a + r cos θ) n_x − x n_y) / N`,
//!   `n_x = s − κ tan φ`, `n_y = s l sin θ / r + tan φ cos θ`.
//!
//! (Either flank alone is a screw's, of lead `l / (1 ∓ κ tan φ)` per radian; the thread is not,
//! since the two differ.) At a given `x` both are `A cos θ + B sin θ = D`, solved for `θ` in
//! closed form. Charted by `x` and `u` a flank's contact has no pole: where its normal turns
//! square to the line of centres the contact runs off along the worm to `x = ∞`, which is no part
//! of `[x₀, x₁]`.
//!
//! A tip edge bounds the sweep where some normal between its two faces' is square to `V`, that is
//! where `g_f · g_c ≤ 0`: round the tip circle at `x`, the arcs between neighbouring zeros of the
//! two on which their signs differ. (With `θ` as the chart those arcs ran to infinity where the
//! flank's contact does. Here each ends at a zero, or where the circle is clear of the blank.)
//!
//! # The raw boundary
//!
//! `x` runs over the stretch where the worm's tube reaches the blank at all, `θ` on the tip circle
//! over the window where the circle does. The stretch is cut where a zero enters or leaves that
//! window, and where two zeros pass each other clear of the blank (an arc between them shrinks to a
//! point there), so that each piece has its arcs' ends in one order. These places are zeros of
//! closed-form functions of `x`, and ranges of the functions and of their slopes prove that they are
//! all there are, as they prove that a flank's two contacts exist and stay apart over the stretch.
//! Per tooth space and piece: the flanks at their contact over `(x, u)`, the tip edges over
//! `(x, σ)` between their arcs' ends, the tip cone at its contact over `(x, ξ)` (it sweeps a surface
//! of revolution about the gear's axis), glued edge to edge and piece to piece; the other tooth
//! spaces are turned copies. Sheets clear of the blank are left out, and a side glued to nothing is
//! checked to be clear of it. The membership test is proved over the whole motion
//! ([`crate::thread`]).

use crate::bounds::{above_zero, zeros, Jet, Span};
use crate::hob::{blank_sd, blank_shell, cut_membership, Doubts, Shell};
use crate::motion::V3;
use crate::patch::{Patch, RawShell, Side};
use crate::thread::Thread;
use std::f64::consts::PI;
use std::sync::Arc;

/// A worm's single-start thread with straight flanks in its axial section, its pitch line on a
/// cone about its axis (on a cylinder where `taper_angle` is zero).
#[derive(Clone, Debug)]
pub struct TaperedWorm {
    /// The axis is the line through `(0, axis_y, axis_z)` along +x.
    pub axis_y: f64,
    pub axis_z: f64,
    /// Advance along the axis per radian of turn: positive for a right-hand thread.
    pub lead_per_radian: f64,
    /// The pitch cone's radius at x = 0, and its half-angle: positive where it widens along +x.
    pub r_pitch: f64,
    pub taper_angle: f64,
    /// The root's depth under the pitch cone and the tip's height over it, square to the axis.
    pub below: f64,
    pub above: f64,
    /// The thread's axial half-width at the pitch cone.
    pub half_width: f64,
    /// The flanks' angle from square to the axis, in the axial section.
    pub flank_angle: f64,
    /// The thread's extent along the axis.
    pub x0: f64,
    pub x1: f64,
}

/// A blank of revolution about z hobbed by a worm turning in mesh with it.
#[derive(Clone, Debug)]
pub struct TaperedHob {
    pub worm: TaperedWorm,
    /// The gear turns once per `teeth` turns of the worm.
    pub teeth: usize,
    /// The blank's meridian polygon, `(ρ, z)` corners in order (an edge on the axis is no face).
    pub blank: Vec<[f64; 2]>,
    pub t0: f64,
    pub t1: f64,
}

impl From<&crate::hob::Hob> for TaperedHob {
    fn from(h: &crate::hob::Hob) -> Self {
        let w = &h.worm;
        TaperedHob {
            worm: TaperedWorm {
                axis_y: w.axis_y,
                axis_z: w.axis_z,
                lead_per_radian: w.lead_per_radian,
                r_pitch: w.r_pitch,
                taper_angle: 0.0,
                below: w.r_pitch - w.r_root,
                above: w.r_tip - w.r_pitch,
                half_width: w.half_width,
                flank_angle: w.flank_angle,
                x0: w.x0,
                x1: w.x1,
            },
            teeth: h.teeth,
            blank: h.blank.clone(),
            t0: h.t0,
            t1: h.t1,
        }
    }
}

/// A value with its derivatives by a sheet's two parameters.
pub(crate) type D = [f64; 3];

/// The worm in mesh, in the frame the axes stand still in.
pub(crate) struct Mesh {
    pub(crate) a: f64,
    pub(crate) c: f64,
    pub(crate) n: f64,
    pub(crate) l: f64,
    pub(crate) r0: f64,
    pub(crate) kappa: f64,
    pub(crate) tan: f64,
    pub(crate) above: f64,
    pub(crate) half: f64,
    /// The flanks' reference directions, to keep their roots on one branch of `atan2`.
    turn: [f64; 2],
}

impl Mesh {
    /// The worm in mesh with a gear of `n` teeth, the flanks' roots told apart about `x = xm`.
    pub(crate) fn new(w: &TaperedWorm, n: f64, xm: f64) -> Mesh {
        let mut m = Mesh {
            a: w.axis_y,
            c: w.axis_z,
            n,
            l: w.lead_per_radian,
            r0: w.r_pitch,
            kappa: w.taper_angle.tan(),
            tan: w.flank_angle.tan(),
            above: w.above,
            half: w.half_width,
            turn: [0.0; 2],
        };
        for (i, s) in [-1.0f64, 1.0].into_iter().enumerate() {
            let (a, b, _) = m.flank_coefs(s, xm, m.r0 + m.kappa * xm);
            m.turn[i] = b.atan2(a);
        }
        m
    }

    fn r_tip(&self, x: f64) -> f64 {
        self.r0 + self.kappa * x + self.above
    }

    /// The cosine of the tip cone's contact angle at `x` (no contact outside [−1, 1]).
    fn crest_cos(&self, x: f64) -> f64 {
        -self.kappa * self.a / (x + self.kappa * self.r_tip(x))
    }

    /// The tip cone's contact angle at `x` on branch `b` (the sign of its sine), and its slope.
    fn crest(&self, b: f64, x: f64) -> (f64, f64) {
        let e = x + self.kappa * self.r_tip(x);
        let th = b * self.crest_cos(x).acos();
        (
            th,
            -self.kappa * self.a * (1.0 + self.kappa * self.kappa) / (e * e * th.sin()),
        )
    }

    /// Flank `s`'s contact at `(x, r)` as `A cos θ + B sin θ = D`: `(A, B, D)`, that is `N g_f = 0`.
    fn flank_coefs(&self, s: f64, x: f64, r: f64) -> (f64, f64, f64) {
        let nx = s - self.kappa * self.tan;
        (
            nx * r - x * self.tan,
            -s * self.l * x / r,
            s * self.l * self.n - nx * self.a,
        )
    }

    /// `g_f`, flank `s`'s velocity along its outward normal.
    pub(crate) fn g_flank(&self, s: f64, x: f64, r: f64, th: f64) -> f64 {
        let (a, b, d) = self.flank_coefs(s, x, r);
        (a * th.cos() + b * th.sin() - d) / self.n
    }

    /// Flank `s`'s contact angle at `(x, r)` on root `k` (±1), with its slopes in `x` and `r`.
    pub(crate) fn flank(&self, s: f64, k: f64, x: f64, r: f64) -> (f64, f64, f64) {
        let (a, b, d) = self.flank_coefs(s, x, r);
        let nx = s - self.kappa * self.tan;
        let base = self.turn[(s > 0.0) as usize];
        // atan2 about the reference direction, so that its cut is half a turn from it
        let (sn, cs) = base.sin_cos();
        let q = base + (b * cs - a * sn).atan2(a * cs + b * sn);
        let th = q + k * (d / a.hypot(b)).acos();
        let (sn, cs) = th.sin_cos();
        let g = -a * sn + b * cs;
        (
            th,
            (self.tan * cs + s * self.l / r * sn) / g,
            -(nx * cs + s * self.l * x / (r * r) * sn) / g,
        )
    }

    /// The tip or root cone's `N g_c` (outward from a tip) at `(x, r, θ)`, as ranges.
    pub(crate) fn cone_range(&self, x: Jet, r: Jet, th: Jet) -> Jet {
        let k = Jet::from(self.kappa);
        -(k * self.a.into() + (x + k * r) * th.sin_cos().1)
    }

    /// `(A, B, D)` of [`Mesh::flank_coefs`], as ranges, and `n_x` and `s l`.
    fn flank_coefs_range(&self, s: f64, x: Jet, r: Jet) -> ([Jet; 3], Jet, Jet) {
        let tan = Jet::from(self.tan);
        let nx = Jet::from(s) - Jet::from(self.kappa) * tan;
        let sl = Jet::from(s * self.l);
        let d = sl * self.n.into() - nx * self.a.into();
        ([nx * r - x * tan, -(sl * x / r), d], nx, sl)
    }

    /// `N g_f` of flank `s` at `(x, r, θ)`, as ranges.
    pub(crate) fn flank_range(&self, s: f64, x: Jet, r: Jet, th: Jet) -> Jet {
        let ([a, b, d], ..) = self.flank_coefs_range(s, x, r);
        let (sn, cs) = th.sin_cos();
        a * cs + b * sn - d
    }

    /// `N g_f / s` of either flank on a cone's contact on branch `b` (the terms with `tan φ` are
    /// a multiple of `g_c`, so zero there), as ranges.
    pub(crate) fn flank_on_cone_range(&self, b: f64, x: Jet, r: Jet) -> Jet {
        let k = Jet::from(self.kappa);
        let cs = -(k * self.a.into()) / (x + k * r);
        let sn = Jet::from(b) * (Jet::from(1.0) - cs.square()).sqrt();
        r * cs + self.a.into() - Jet::from(self.l) * (Jet::from(self.n) + x * sn / r)
    }

    /// Whether a cone's two contacts exist and stay apart from `x0` to `x1`, the cone at `u` from
    /// the pitch line: `x + κ r` is linear in `x`, so its ends tell.
    pub(crate) fn cone_apart(&self, x: [f64; 2], u: f64) -> bool {
        let e = x.map(|x| x + self.kappa * (self.r0 + self.kappa * x + u));
        e[0] * e[1] > 0.0
            && e.iter()
                .all(|e| (self.kappa * self.a / e).abs() < 1.0 - 1e-4)
    }

    /// Whether flank `s`'s two contacts are proved to exist and to stay apart all over
    /// `x × u`.
    pub(crate) fn flank_apart(&self, s: f64, x: [f64; 2], u: [f64; 2]) -> bool {
        let near = Span::from((1.0 - 1e-4) * (1.0 - 1e-4));
        let gap = |x: Span, u: Span| {
            let r = Jet::from(self.r0) + Jet::from(self.kappa) * x.into() + u.into();
            let ([a, b, d], ..) = self.flank_coefs_range(s, x.into(), r);
            near * (a.v.square() + b.v.square()) - d.v.square()
        };
        above_zero(&gap, x, u)
    }

    /// Whether the time `t` on flank `s`'s contact `k` is proved to be monotone along the thread
    /// (at a fixed `u`) all over `x × u`: `l ∂t/∂x = l ∂θ/∂x − 1 < 0`, multiplied out.
    pub(crate) fn flank_passes(&self, s: f64, k: f64, x: [f64; 2], u: [f64; 2]) -> bool {
        let ahead = |x: Span, u: Span| {
            let r = Jet::from(self.r0) + Jet::from(self.kappa) * x.into() + u.into();
            let ([a, b, d], nx, sl) = self.flank_coefs_range(s, x.into(), r);
            let (a, b, d) = (a.v, b.v, d.v);
            let rr = a.square() + b.square();
            let w = (rr - d.square()).sqrt();
            let k = Span::from(k);
            let cs = (a * d - k * b * w) / rr;
            let sn = (b * d + k * a * w) / rr;
            let turn = Span::from(self.tan) * cs + sl.v / r.v * sn
                - Span::from(self.kappa) * (nx.v * cs + sl.v * x / r.v.square() * sn);
            Span::from(1.0 - 1e-3) * w + Span::from(self.l) * k * turn
        };
        above_zero(&ahead, x, u)
    }

    /// The point `(x, r, θ)` of the thread at middle-line offset `ξ`, where the motion puts it on
    /// the gear, turned by `rot`; with its derivatives.
    pub(crate) fn place(&self, rot: f64, x: D, r: D, th: D, xi: D) -> (V3, V3, V3) {
        let (st, ct) = th[0].sin_cos();
        let p = [x[0], self.a + r[0] * ct, self.c + r[0] * st];
        // l t = ξ − x + l θ, and the gear's frame turns by −t / N
        let phi = rot - ((xi[0] - x[0]) / self.l + th[0]) / self.n;
        let (sp, cp) = phi.sin_cos();
        let q = [p[0] * cp - p[1] * sp, p[0] * sp + p[1] * cp, p[2]];
        let d = |i: usize| {
            let dy = r[i] * ct - r[0] * st * th[i];
            let dphi = -((xi[i] - x[i]) / self.l + th[i]) / self.n;
            [
                x[i] * cp - dy * sp - q[1] * dphi,
                x[i] * sp + dy * cp + q[0] * dphi,
                r[i] * st + r[0] * ct * th[i],
            ]
        };
        (q, d(1), d(2))
    }
}

/// Where an arc of a tip circle ends.
#[derive(Clone, Copy, Debug, PartialEq)]
enum End {
    /// At this angle, the circle being clear of the blank beyond it.
    At(f64),
    /// At the tip cone's contact on branch `b`, `turns` whole turns on.
    Crest { b: f64, turns: f64 },
    /// At the flank's contact on root `k`, `turns` whole turns on.
    Flank { k: f64, turns: f64 },
}

/// One of a tooth space's sheets, over `(x, ·)`.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    /// Flank `s` at root `k` of its contact, over its height `u`.
    Flank { s: f64, k: f64, turns: f64 },
    /// Tip edge `s` over an arc of the tip circle (`σ` from 0 to 1).
    Edge { s: f64, lo: End, hi: End },
    /// The tip cone at branch `b` of its contact, over the middle-line offset `ξ`.
    Crest { b: f64, turns: f64 },
}

impl Mesh {
    /// An arc's end on the tip circle at `x` for flank `s`, with its slope in `x`.
    fn end(&self, s: f64, e: End, x: f64) -> (f64, f64) {
        match e {
            End::At(th) => (th, 0.0),
            End::Crest { b, turns } => {
                let (th, d) = self.crest(b, x);
                (th + 2.0 * PI * turns, d)
            }
            End::Flank { k, turns } => {
                let (th, dx, dr) = self.flank(s, k, x, self.r_tip(x));
                (th + 2.0 * PI * turns, dx + self.kappa * dr)
            }
        }
    }

    /// The arcs of tip edge `s` that bound the sweep at `x`, within `window`: between neighbouring
    /// zeros of `g_c` and `g_f`, or the window's ends, where the two have opposite signs.
    fn arcs(&self, s: f64, x: f64, window: [f64; 2]) -> Vec<(End, End)> {
        let r = self.r_tip(x);
        let mut ends = vec![
            (window[0], End::At(window[0])),
            (window[1], End::At(window[1])),
        ];
        for b in [-1.0, 1.0] {
            let th = self.crest(b, x).0;
            let turns = ((window[0] - th) / (2.0 * PI)).ceil();
            ends.push((th + 2.0 * PI * turns, End::Crest { b, turns }));
            let th = self.flank(s, b, x, r).0;
            let turns = ((window[0] - th) / (2.0 * PI)).ceil();
            ends.push((th + 2.0 * PI * turns, End::Flank { k: b, turns }));
        }
        ends.retain(|e| e.0 <= window[1]);
        ends.sort_by(|p, q| p.0.total_cmp(&q.0));
        let g_crest = |th: f64| -(self.kappa * self.a + (x + self.kappa * r) * th.cos());
        ends.windows(2)
            .filter(|w| {
                let th = 0.5 * (w[0].0 + w[1].0);
                g_crest(th) * self.g_flank(s, x, r, th) < 0.0
            })
            .map(|w| (w[0].1, w[1].1))
            .collect()
    }
}

struct Sheet {
    m: Arc<Mesh>,
    kind: Kind,
    dom: [f64; 4],
    rot: f64,
}

impl Sheet {
    fn all(&self, x: f64, v: f64) -> (V3, V3, V3) {
        let m = &*self.m;
        let dx = [x, 1.0, 0.0];
        let tip = [m.r_tip(x), m.kappa, 0.0];
        match self.kind {
            Kind::Flank { s, k, turns } => {
                let r = m.r0 + m.kappa * x + v;
                let (th, tx, tr) = m.flank(s, k, x, r);
                let th = [th + 2.0 * PI * turns, tx + m.kappa * tr, tr];
                m.place(
                    self.rot,
                    dx,
                    [r, m.kappa, 1.0],
                    th,
                    [s * (m.half - v * m.tan), 0.0, -s * m.tan],
                )
            }
            Kind::Edge { s, lo, hi } => {
                let ((a, da), (b, db)) = (m.end(s, lo, x), m.end(s, hi, x));
                let th = [a + v * (b - a), da + v * (db - da), b - a];
                m.place(
                    self.rot,
                    dx,
                    tip,
                    th,
                    [s * (m.half - m.above * m.tan), 0.0, 0.0],
                )
            }
            Kind::Crest { b, turns } => {
                let (th, d) = m.end(0.0, End::Crest { b, turns }, x);
                m.place(self.rot, dx, tip, [th, d, 0.0], [v, 0.0, 1.0])
            }
        }
    }
}

impl Patch for Sheet {
    fn eval(&self, u: f64, v: f64) -> V3 {
        self.all(u, v).0
    }
    fn domain(&self) -> [f64; 4] {
        self.dom
    }
    fn derivs(&self, u: f64, v: f64) -> Option<(V3, V3)> {
        let (_, pu, pv) = self.all(u, v);
        Some((pu, pv))
    }
}

/// Whether the disk of radius `r` about the worm's axis at `x`, turned about the gear's axis,
/// stays farther than `gap` from the blank. Exact but for a grid whose spacing is allowed for
/// (the blank's distance is 1-Lipschitz).
fn disk_clear(poly: &[[f64; 2]], (a, c): (f64, f64), x: f64, r: f64, gap: f64) -> bool {
    let mut cells: Vec<([f64; 2], f64)> = vec![([0.0, 0.0], r)];
    while let Some((o, h)) = cells.pop() {
        // the square of half-side h about o, in the worm's section
        let near = [(o[0].abs() - h).max(0.0), (o[1].abs() - h).max(0.0)];
        if near[0].hypot(near[1]) > r {
            continue;
        }
        let d = blank_sd(poly, [x, a + o[0], c + o[1]]);
        if d > h * 2f64.sqrt() + gap {
            continue;
        }
        if d <= gap && o[0].hypot(o[1]) <= r || h < 1e-6 * r {
            return false;
        }
        let g = 0.5 * h;
        for (i, j) in [(-g, -g), (-g, g), (g, -g), (g, g)] {
            cells.push(([o[0] + i, o[1] + j], g));
        }
    }
    true
}

/// Whether a sheet over `[a0, a1] × [b0, b1]` stays clear of the blank: cells are halved until
/// their corners are all farther from it than twice the cell's size, or one is in it.
fn sheet_clear(poly: &[[f64; 2]], pts: &dyn Fn(f64, f64) -> V3, dom: [f64; 4]) -> bool {
    let dist = |p: V3, q: V3| crate::motion::norm(crate::motion::sub(p, q));
    let n = 32;
    let (da, db) = ((dom[1] - dom[0]) / n as f64, (dom[3] - dom[2]) / n as f64);
    let mut cells: Vec<([f64; 4], u32)> = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let (a, b) = (dom[0] + da * i as f64, dom[2] + db * j as f64);
            cells.push(([a, a + da, b, b + db], 0));
        }
    }
    while let Some((c, depth)) = cells.pop() {
        let p = [
            pts(c[0], c[2]),
            pts(c[1], c[2]),
            pts(c[1], c[3]),
            pts(c[0], c[3]),
        ];
        let least = p
            .iter()
            .map(|&x| blank_sd(poly, x))
            .fold(f64::INFINITY, f64::min);
        let across = dist(p[0], p[2])
            .max(dist(p[1], p[3]))
            .max(dist(p[0], p[1]))
            .max(dist(p[2], p[3]));
        if least > 2.0 * across {
            continue;
        }
        if least.is_nan() || across.is_nan() || least <= 0.0 || depth > 24 {
            return false;
        }
        let (a, b) = (0.5 * (c[0] + c[1]), 0.5 * (c[2] + c[3]));
        for q in [
            [c[0], a, c[2], b],
            [a, c[1], c[2], b],
            [c[0], a, b, c[3]],
            [a, c[1], b, c[3]],
        ] {
            cells.push((q, depth + 1));
        }
    }
    true
}

/// The arc holding every marked step of a circle: the rest of its widest unmarked gap, let out
/// into the gap by a quarter of it, at most ten degrees. `None` where there is no gap to speak of.
fn window_of(mark: &[bool]) -> Option<[f64; 2]> {
    let n = mark.len();
    let step = 2.0 * PI / n as f64;
    let start = mark.iter().position(|&b| b)?;
    let (mut best, mut at, mut run) = (0, 0, 0);
    for i in 1..=n {
        if mark[(start + i) % n] {
            if run > best {
                (best, at) = (run, start + i);
            }
            run = 0;
        } else {
            run += 1;
        }
    }
    let gap = best as f64 * step;
    let out = (0.25 * gap).min(PI / 18.0);
    let lo = at as f64 * step;
    (gap > PI / 18.0).then_some([lo - out, lo + 2.0 * PI - gap + out])
}

/// [`sheet_clear`] for a curve over `[0, 1]`.
fn curve_clear(poly: &[[f64; 2]], pts: &dyn Fn(f64) -> V3) -> bool {
    let mut spans: Vec<(f64, f64, u32)> = (0..64)
        .map(|i| (i as f64 / 64.0, (i + 1) as f64 / 64.0, 0))
        .collect();
    while let Some((a, b, depth)) = spans.pop() {
        let (p, q) = (pts(a), pts(b));
        let least = blank_sd(poly, p).min(blank_sd(poly, q));
        let across = crate::motion::norm(crate::motion::sub(p, q));
        if least > 2.0 * across {
            continue;
        }
        if least.is_nan() || across.is_nan() || least <= 0.0 || depth > 24 {
            return false;
        }
        let m = 0.5 * (a + b);
        spans.push((a, m, depth + 1));
        spans.push((m, b, depth + 1));
    }
    true
}

/// The raw boundary of a hobbed gear, with its membership test, mesh grids, and the count of
/// points that test could not settle (to be looked at once the solid is built).
pub fn raw_shell(
    hob: &TaperedHob,
) -> Result<(RawShell<'static>, Vec<(usize, usize)>, Doubts), String> {
    let w = &hob.worm;
    let poly = &hob.blank;
    if hob.teeth == 0 {
        return Err("a gear needs teeth".into());
    }
    if poly.len() < 3 {
        return Err("the blank's profile needs three corners".into());
    }
    let n = hob.teeth as f64;
    let l = w.lead_per_radian;
    let (kappa, tan) = (w.taper_angle.tan(), w.flank_angle.tan());
    let r_root = (w.r_pitch + kappa * w.x0).min(w.r_pitch + kappa * w.x1) - w.below;
    if l == 0.0 || w.x0 >= w.x1 || w.below + w.above <= 0.0 || r_root <= 0.0 {
        return Err(
            "the worm's thread needs a length, a lead and a root above its axis and under its tip"
                .into(),
        );
    }
    let turns = (hob.t1 - hob.t0) / (2.0 * PI * n);
    if turns < 0.5 || (turns - turns.round()).abs() > 1e-12 * turns.max(1.0) {
        return Err("only whole turns of the gear are hobbed (every tooth space cut alike)".into());
    }
    let lead = 2.0 * PI * l.abs();
    for u in [-w.below, w.above] {
        let half = w.half_width - u * tan;
        if half <= 0.0 || 2.0 * half >= lead {
            return Err(
                "the thread's width leaves no gap between its turns, or none at all".into(),
            );
        }
    }
    let rmax = poly.iter().map(|p| p[0]).fold(0.0, f64::max);
    let (zlo, zhi) = poly
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |a, p| {
            (a.0.min(p[1]), a.1.max(p[1]))
        });
    let size = (8.0 * rmax * rmax + (zhi - zlo).powi(2)).sqrt();

    // the stretch of the worm that reaches the blank at all: slabs along it, each shown clear by
    // its middle section with its half-thickness (and the taper over it) to spare
    let slabs = 512usize;
    let hx = 0.5 * (w.x1 - w.x0) / slabs as f64;
    let mid = |i: usize| w.x0 + (2 * i + 1) as f64 * hx;
    let clear = |i: usize, height: f64| {
        let r = w.r_pitch + kappa * mid(i) + height;
        disk_clear(
            poly,
            (w.axis_y, w.axis_z),
            mid(i),
            r,
            hx * (1.0 + kappa * kappa).sqrt(),
        )
    };
    let Some(first) = (0..slabs).find(|&i| !clear(i, w.above)) else {
        return Err("the worm never reaches the blank".into());
    };
    let last = (0..slabs)
        .rev()
        .find(|&i| !clear(i, w.above))
        .unwrap_or(first);
    if first == 0 || last + 1 == slabs {
        return Err("the worm's thread ends reach the blank".into());
    }
    if (first..=last).any(|i| !clear(i, -w.below)) {
        return Err("the worm reaches the blank below its thread's root".into());
    }
    let (xa, xb) = (mid(first) - hx, mid(last) + hx);

    let m = Mesh::new(w, n, 0.5 * (xa + xb));
    // the contacts exist over that stretch and never meet
    if [-1.0, 1.0]
        .iter()
        .any(|&s| !m.flank_apart(s, [xa, xb], [-w.below, w.above]))
    {
        return Err("a flank's two contacts with the gear meet inside the blank's reach".into());
    }
    if !m.cone_apart([xa, xb], w.above) {
        return Err(
            "the tip's contact with the gear begins or ends inside the blank's reach".into(),
        );
    }
    let m = Arc::new(m);
    let h_tip = w.half_width - w.above * tan;

    // the window of θ in which the tip circle reaches the blank somewhere along the stretch, let
    // out a little: the rest of the circle is clear
    const TURN: usize = 1440;
    let step = 2.0 * PI / TURN as f64;
    let mut reach = vec![false; TURN];
    for i in first..=last {
        let r = m.r_tip(mid(i));
        let gap = 0.5 * step * r + hx * (1.0 + kappa * kappa).sqrt();
        for (j, mark) in reach.iter_mut().enumerate() {
            let (sn, cs) = ((j as f64 + 0.5) * step).sin_cos();
            *mark |= blank_sd(poly, [mid(i), w.axis_y + r * cs, w.axis_z + r * sn]) <= gap;
        }
    }
    let window = window_of(&reach).ok_or("the thread meets the blank all round its turn")?;

    // cut the stretch where a zero enters or leaves the window
    let zero = |i: usize, x: f64| -> f64 {
        let r = m.r_tip(x);
        match i {
            0 | 1 => m.crest(2.0 * i as f64 - 1.0, x).0,
            _ => {
                m.flank(
                    if i < 4 { -1.0 } else { 1.0 },
                    2.0 * (i % 2) as f64 - 1.0,
                    x,
                    r,
                )
                .0
            }
        }
    };
    let mut cuts = vec![xa, xb];
    let in_window = |th: f64| {
        (window[0]..=window[1]).contains(&(th + 2.0 * PI * ((window[0] - th) / (2.0 * PI)).ceil()))
    };
    // where `off`, half the angle between two of them or one and an end of the window, passes
    // through zero (in its sine, which does not mind whole turns): the zeros of `g`, which are
    // proved to be all of them, each then bisected on the angle
    let mut crossings = |g: &dyn Fn(Jet) -> Jet,
                         off: &dyn Fn(f64) -> f64,
                         keep: &mut dyn FnMut(f64) -> Result<bool, String>|
     -> Result<(), String> {
        let found = zeros(g, xa, xb).ok_or("the tip edge's contacts only just meet")?;
        for [mut a, mut b] in found {
            let (fa, fb) = ((0.5 * off(a)).sin(), (0.5 * off(b)).sin());
            if fa * fb > 0.0 {
                // another branch's
                continue;
            }
            for _ in 0..80 {
                let c = 0.5 * (a + b);
                if c <= a || c >= b {
                    break;
                }
                if (0.5 * off(c)).sin() * fa > 0.0 {
                    a = c;
                } else {
                    b = c;
                }
            }
            if keep(0.5 * (a + b))? {
                cuts.push(0.5 * (a + b));
            }
        }
        Ok(())
    };
    let tip = |x: Jet| Jet::from(m.r0 + m.above) + Jet::from(m.kappa) * x;
    for i in 0..6 {
        for at in window {
            let g = |x: Jet| match i {
                0 | 1 => m.cone_range(x, tip(x), at.into()),
                _ => m.flank_range(if i < 4 { -1.0 } else { 1.0 }, x, tip(x), at.into()),
            };
            crossings(&g, &|x| zero(i, x) - at, &mut |_| Ok(true))?;
        }
    }
    // on the tip's contact the terms of g_f with tan φ add up to g_c = 0, so the two flanks' are
    // ± the same number there and pass zero at the same x: one flank tells it
    for i in 0..2 {
        for j in 4..6 {
            let g = |x: Jet| m.flank_on_cone_range(2.0 * i as f64 - 1.0, x, tip(x));
            crossings(&g, &|x| zero(i, x) - zero(j, x), &mut |x| {
                let th = zero(i, x);
                if !in_window(th) {
                    return Ok(false);
                }
                let r = m.r_tip(x);
                if blank_sd(poly, [x, w.axis_y + r * th.cos(), w.axis_z + r * th.sin()])
                    <= 1e-3 * size
                {
                    return Err("a tip edge touches its flank's and the tip's envelopes at once in the blank".into());
                }
                Ok(true)
            })?;
        }
    }
    cuts.sort_by(f64::total_cmp);
    if cuts.windows(2).any(|c| c[1] - c[0] < 1e-6 * size) {
        return Err("the contacts reach the edge of the blank's reach together".into());
    }

    // the sheets of each piece: (piece, kind)
    let mut parts: Vec<(usize, Kind)> = Vec::new();
    let mut flank_turns: [[Option<f64>; 2]; 2] = [[None; 2]; 2];
    for (p, c) in cuts.windows(2).enumerate() {
        let xm = 0.5 * (c[0] + c[1]);
        for b in [-1.0, 1.0] {
            let th = m.crest(b, xm).0;
            let turns = ((window[0] - th) / (2.0 * PI)).ceil();
            if th + 2.0 * PI * turns < window[1] {
                parts.push((p, Kind::Crest { b, turns }));
            }
        }
        for (si, s) in [-1.0f64, 1.0].into_iter().enumerate() {
            // the arcs' ends come in one order over the piece: two of them, or one and an end of
            // the window, pass each other only at the cuts (the tip's two contacts, and a
            // flank's, are apart everywhere)
            for (lo, hi) in m.arcs(s, xm, window) {
                for e in [lo, hi] {
                    if let End::Flank { k, turns } = e {
                        let known = &mut flank_turns[si][(k > 0.0) as usize];
                        if known.is_some_and(|t| t != turns) {
                            return Err(
                                "a flank's contact winds round the worm inside the blank's reach"
                                    .into(),
                            );
                        }
                        *known = Some(turns);
                    }
                }
                parts.push((p, Kind::Edge { s, lo, hi }));
            }
        }
    }
    for p in 0..cuts.len() - 1 {
        for (si, s) in [-1.0f64, 1.0].into_iter().enumerate() {
            for (ki, k) in [-1.0f64, 1.0].into_iter().enumerate() {
                parts.push((
                    p,
                    Kind::Flank {
                        s,
                        k,
                        turns: flank_turns[si][ki].unwrap_or(0.0),
                    },
                ));
            }
        }
    }
    let dom = |(p, kind): (usize, Kind)| match kind {
        Kind::Flank { .. } => [cuts[p], cuts[p + 1], -w.below, w.above],
        Kind::Edge { .. } => [cuts[p], cuts[p + 1], 0.0, 1.0],
        Kind::Crest { .. } => [cuts[p], cuts[p + 1], -h_tip, h_tip],
    };
    let sheet = |part: (usize, Kind), rot: f64| Sheet {
        m: m.clone(),
        kind: part.1,
        dom: dom(part),
        rot,
    };
    // only the sheets that reach the blank
    parts.retain(|&part| {
        let sh = sheet(part, 0.0);
        !sheet_clear(poly, &|u, v| sh.eval(u, v), sh.dom)
    });
    if std::env::var("ENVELOPE_DEBUG").is_ok() {
        eprintln!("x cuts {cuts:?}, θ window {window:?}");
        for p in &parts {
            eprintln!("  {p:?}");
        }
    }
    if parts.is_empty() {
        return Err("nothing the thread sweeps reaches the blank".into());
    }

    // the sides that lie along each other: (part, side, part, side)
    let mut seams: Vec<(usize, Side, usize, Side)> = Vec::new();
    for (i, &(p, kind)) in parts.iter().enumerate() {
        for (j, &(q, other)) in parts.iter().enumerate() {
            if p == q {
                if let Kind::Edge { s, lo, hi } = other {
                    for (e, side) in [(lo, Side::V0), (hi, Side::V1)] {
                        match (kind, e) {
                            (Kind::Flank { s: s1, k: k1, .. }, End::Flank { k, .. })
                                if s1 == s && k1 == k =>
                            {
                                seams.push((i, Side::V1, j, side))
                            }
                            (Kind::Crest { b: b1, .. }, End::Crest { b, .. }) if b1 == b => {
                                seams.push((i, if s < 0.0 { Side::V0 } else { Side::V1 }, j, side));
                            }
                            _ => {}
                        }
                    }
                }
            } else if q == p + 1 {
                let x = cuts[q];
                let same =
                    |s: f64, e: End, f: End| (m.end(s, e, x).0 - m.end(s, f, x).0).abs() < 1e-9;
                let joined = match (kind, other) {
                    // an arc shrunk to a point is no side to go on across
                    (
                        Kind::Edge { s, lo, hi },
                        Kind::Edge {
                            s: s1,
                            lo: l1,
                            hi: h1,
                        },
                    ) => s == s1 && !same(s, lo, hi) && same(s, lo, l1) && same(s, hi, h1),
                    _ => kind == other,
                };
                if joined {
                    seams.push((i, Side::U1, j, Side::U0));
                }
            }
        }
    }
    // the others: a single point, or clear of the blank
    let (mut points, mut loose) = (Vec::new(), Vec::new());
    for (i, &part) in parts.iter().enumerate() {
        let sh = sheet(part, 0.0);
        let d = sh.dom;
        for side in [Side::U0, Side::U1, Side::V0, Side::V1] {
            if seams
                .iter()
                .any(|&(a, sa, b, sb)| (a, sa) == (i, side) || (b, sb) == (i, side))
            {
                continue;
            }
            let at = |f: f64| match side {
                Side::U0 => sh.eval(d[0], d[2] + f * (d[3] - d[2])),
                Side::U1 => sh.eval(d[1], d[2] + f * (d[3] - d[2])),
                Side::V0 => sh.eval(d[0] + f * (d[1] - d[0]), d[2]),
                Side::V1 => sh.eval(d[0] + f * (d[1] - d[0]), d[3]),
            };
            if !curve_clear(poly, &at) {
                return Err("a sheet of the thread's path ends inside the blank".into());
            }
            let across = crate::motion::norm(crate::motion::sub(at(0.0), at(1.0)));
            if matches!(side, Side::U0 | Side::U1)
                && matches!(part.1, Kind::Edge { .. })
                && across < 1e-9 * size
            {
                points.push((i, side));
            } else {
                loose.push((i, side));
            }
        }
    }

    let mut sh = Shell::default();
    let n_quarter = 24 * hob.teeth.div_ceil(4).max(4);
    let unit = size / 400.0;
    blank_shell(&mut sh, poly, n_quarter, &|len: f64| {
        ((len / unit).ceil() as usize).clamp(4, 64)
    })?;
    let n_blank = sh.patches.len();
    // mesh steps by the sheets' own lengths (the edges' alike, to be glued to one another)
    let cells = |len: f64| ((len / unit).ceil() as usize).clamp(8, 200);
    let edge_width = parts
        .iter()
        .filter_map(|&(p, kind)| match kind {
            Kind::Edge { s, lo, hi } => Some((0..=32).map(move |i| (p, s, lo, hi, i))),
            _ => None,
        })
        .flatten()
        .map(|(p, s, lo, hi, i)| {
            let x = cuts[p] + (cuts[p + 1] - cuts[p]) * i as f64 / 32.0;
            (m.end(s, hi, x).0 - m.end(s, lo, x).0) * m.r_tip(x)
        })
        .fold(0.0, f64::max);
    let grid = |(p, kind): (usize, Kind)| {
        let across = match kind {
            Kind::Flank { .. } => w.above + w.below,
            Kind::Edge { .. } => edge_width,
            Kind::Crest { .. } => 2.0 * h_tip,
        };
        (cells(cuts[p + 1] - cuts[p]), cells(across))
    };
    let mut collapsed = Vec::new();
    for tooth in 0..hob.teeth {
        let base = sh.patches.len();
        for &part in &parts {
            sh.add(
                Box::new(sheet(part, -2.0 * PI * tooth as f64 / n)),
                grid(part),
            );
        }
        for &(i, a, j, b) in &seams {
            sh.glue(base + i, a, base + j, b, false);
        }
        sh.free
            .extend(loose.iter().map(|&(i, side)| (base + i, side)));
        collapsed.extend(points.iter().map(|&(i, side)| (base + i, side)));
    }
    let thread = Thread {
        ay: w.axis_y,
        az: w.axis_z,
        n,
        l,
        r0: w.r_pitch,
        kappa,
        below: w.below,
        above: w.above,
        half: w.half_width,
        tan,
        ends: Some([w.x0, w.x1]),
    };
    let doubts = Doubts::default();
    let inside = cut_membership(poly.clone(), thread, hob.t0, hob.t1, doubts.clone());
    let profile = poly.clone();
    let shell = RawShell {
        patches: sh.patches,
        glue: sh.glue,
        inside: Box::new(inside),
        size,
        free: sh.free,
        collapsed,
        work_sd: Some(Box::new(move |x: V3| blank_sd(&profile, x))),
        embedded: 0..n_blank,
    };
    Ok((shell, sh.grids, doubts))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{sweep_hob, sweep_tapered_hob, sweep_tapered_hob_report};
    use occt_gprop::brep_gprop::{surface_properties_eps, volume_properties_eps};

    fn worm(axis_z: f64, r_pitch: f64, taper: f64) -> TaperedWorm {
        TaperedWorm {
            axis_y: 30.0,
            axis_z,
            lead_per_radian: 1.0,
            r_pitch,
            taper_angle: taper.to_radians(),
            below: 2.5,
            above: 2.5,
            half_width: 0.5 * PI,
            flank_angle: 20f64.to_radians(),
            x0: 0.0,
            x1: 52.0,
        }
    }

    fn spiroid() -> TaperedHob {
        let blank = vec![[40.0, -9.0], [52.0, -9.0], [52.0, -1.7], [40.0, -0.3]];
        TaperedHob {
            worm: worm(6.0, 6.0, 5.0),
            teeth: 30,
            blank,
            t0: 0.0,
            t1: 60.0 * PI,
        }
    }

    fn helicon() -> crate::hob::Hob {
        crate::hob::Hob {
            worm: crate::hob::Worm {
                axis_y: 30.0,
                axis_z: 10.0,
                lead_per_radian: 1.0,
                r_root: 7.5,
                r_tip: 12.5,
                r_pitch: 10.0,
                half_width: 0.5 * PI,
                flank_angle: 20f64.to_radians(),
                x0: 0.0,
                x1: 52.0,
            },
            teeth: 30,
            blank: vec![[40.0, -6.0], [52.0, -6.0], [52.0, 2.0], [40.0, 2.0]],
            t0: 0.0,
            t1: 60.0 * PI,
        }
    }

    /// The one end of the slot that the whole motion cuts round the gear's circle `(ρ, z)` lying on
    /// the thread's side `s`, with no envelope theory: of all world angles ψ at which the circle
    /// passes the thread, the one where the thread's side reaches farthest. `(x, u, θ)` there.
    fn slot_end(m: &Mesh, below: f64, rho: f64, z: f64, s: f64) -> Option<(f64, f64, f64)> {
        let at = |psi: f64| {
            let (y, w) = (rho * psi.sin() - m.a, z - m.c);
            let (x, r) = (rho * psi.cos(), y.hypot(w));
            // the blank lies under the worm: the angle's cut is over it
            let th = w.atan2(y);
            (
                x,
                r - m.r0 - m.kappa * x,
                if th > 0.5 * PI { th - 2.0 * PI } else { th },
            )
        };
        let reach = |psi: f64| {
            let (x, u, th) = at(psi);
            if u > m.above || u < -below {
                return f64::NEG_INFINITY;
            }
            -s * m.l.signum() * (psi + ((x - s * (m.half - u * m.tan)) / m.l - th) / m.n)
        };
        let steps = 20_000;
        let psi = |i: f64| 0.5 * PI * i / steps as f64;
        let best =
            (0..=steps).max_by(|&i, &j| reach(psi(i as f64)).total_cmp(&reach(psi(j as f64))))?;
        if reach(psi(best as f64)) == f64::NEG_INFINITY {
            return None;
        }
        let (mut a, mut b) = (psi(best as f64 - 1.0), psi(best as f64 + 1.0));
        for _ in 0..90 {
            let (p, q) = (a + 0.382 * (b - a), b - 0.382 * (b - a));
            // where neither is on the thread, stay by the sample that was
            let left = if reach(p) == reach(q) {
                psi(best as f64) < 0.5 * (p + q)
            } else {
                reach(p) > reach(q)
            };
            if left {
                b = q;
            } else {
                a = p;
            }
        }
        Some(at(0.5 * (a + b)))
    }

    /// Several hundred points of the swept boundary found by that search alone: each is on a flank
    /// at its contact, or on a tip edge inside an arc the signs of `g_c` and `g_f` choose.
    #[test]
    fn the_contact_conditions_hold_where_a_brute_search_finds_the_boundary() {
        let taper = spiroid();
        let flat = TaperedHob::from(&helicon());
        let mut left = spiroid();
        left.worm.lead_per_radian = -1.0;
        let (mut on_flanks, mut on_edges) = (0, 0);
        for (hob, top) in [
            (&taper, [-0.3, -1.7]),
            (&flat, [2.0, 2.0]),
            (&left, [-0.3, -1.7]),
        ] {
            let m = Mesh::new(&hob.worm, hob.teeth as f64, 31.0);
            for i in 0..16 {
                for j in 0..16 {
                    let rho = 40.0 + 12.0 * (i as f64 + 0.37) / 16.0;
                    let up = top[0] + (top[1] - top[0]) * (rho - 40.0) / 12.0;
                    let z = up - 5.0 * (j as f64 + 0.41) / 16.0;
                    for s in [-1.0, 1.0] {
                        let Some((x, u, th)) = slot_end(&m, hob.worm.below, rho, z, s) else {
                            continue;
                        };
                        let r = m.r0 + m.kappa * x + u;
                        if u < m.above - 1e-6 {
                            let off = [-1.0, 1.0]
                                .map(|k| (0.5 * (m.flank(s, k, x, r).0 - th)).sin().abs());
                            assert!(
                                off[0].min(off[1]) < 1e-6,
                                "flank {s} at x {x} u {u} θ {th}: {off:?}"
                            );
                            on_flanks += 1;
                        } else {
                            let arcs = m.arcs(s, x, [-1.5 * PI, 0.5 * PI]);
                            let held = |&(lo, hi): &(End, End)| {
                                m.end(s, lo, x).0 - 1e-6 < th && th < m.end(s, hi, x).0 + 1e-6
                            };
                            assert!(arcs.iter().any(held), "edge {s} at x {x} θ {th}: {arcs:?}");
                            on_edges += 1;
                        }
                    }
                }
            }
        }
        assert!(
            on_flanks > 200 && on_edges > 200,
            "{on_flanks} on flanks, {on_edges} on edges"
        );
    }

    /// Every sheet's point is on the thread at the time it is placed by, its slopes are its
    /// differences', and the sheets' shared sides agree.
    #[test]
    fn the_sheets_lie_on_the_thread_and_meet() {
        let hob = spiroid();
        let (w, m) = (&hob.worm, Arc::new(Mesh::new(&hob.worm, 30.0, 31.0)));
        let h_tip = m.half - m.above * m.tan;
        let sheet = |kind: Kind, v: [f64; 2]| Sheet {
            m: m.clone(),
            kind,
            dom: [20.0, 45.0, v[0], v[1]],
            rot: 0.3,
        };
        for s in [-1.0, 1.0] {
            let flank = sheet(
                Kind::Flank {
                    s,
                    k: 1.0,
                    turns: 0.0,
                },
                [-w.below, w.above],
            );
            let (lo, hi) = (
                End::Flank { k: 1.0, turns: 0.0 },
                End::Crest {
                    b: -1.0,
                    turns: 0.0,
                },
            );
            let edge = sheet(Kind::Edge { s, lo, hi }, [0.0, 1.0]);
            let crest = sheet(
                Kind::Crest {
                    b: -1.0,
                    turns: 0.0,
                },
                [-h_tip, h_tip],
            );
            for i in 0..=10 {
                let x = 20.0 + 2.5 * i as f64;
                for (p, q) in [
                    (flank.eval(x, w.above), edge.eval(x, 0.0)),
                    (edge.eval(x, 1.0), crest.eval(x, s * h_tip)),
                ] {
                    assert!(
                        crate::motion::norm(crate::motion::sub(p, q)) < 1e-12,
                        "{p:?} {q:?}"
                    );
                }
                for sh in [&flank, &edge, &crest] {
                    let v = sh.dom[2] + 0.31 * (sh.dom[3] - sh.dom[2]);
                    let (_, pu, pv) = sh.all(x, v);
                    let e = 1e-5;
                    for c in 0..3 {
                        let du = (sh.eval(x + e, v)[c] - sh.eval(x - e, v)[c]) / (2.0 * e);
                        let dv = (sh.eval(x, v + e)[c] - sh.eval(x, v - e)[c]) / (2.0 * e);
                        assert!(
                            (du - pu[c]).abs() < 1e-7 && (dv - pv[c]).abs() < 1e-7,
                            "{:?} at {x}: {du} {} {dv} {}",
                            sh.kind,
                            pu[c],
                            pv[c]
                        );
                    }
                }
            }
            // square to the flank's normal: its contact
            for (x, u) in [(25.0, -2.0), (33.0, 0.4), (44.0, 2.3)] {
                let r = m.r0 + m.kappa * x + u;
                assert!(m.g_flank(s, x, r, m.flank(s, 1.0, x, r).0).abs() < 1e-14);
            }
        }
    }

    fn volume_and_area(s: &occt_topo::Shape) -> (f64, f64) {
        let v = volume_properties_eps(s, 1e-9, false, false)
            .unwrap()
            .0
            .mass();
        (v, surface_properties_eps(s, 1e-9, false).unwrap().0.mass())
    }

    /// The volumes are those of an integral that knows no envelopes: `∫ (2π − N w) ρ dρ dz`, `w`
    /// the slot's width between its two [`slot_end`]s, summed by Gauss points between the depths
    /// where the slots begin and where they meet (19123.820574 and 18610.422486, steady to 2e-5
    /// and 2e-7). The areas are the ones other kernels publish, to the digits they give.
    #[test]
    fn a_spiroid_and_a_helicon_gear_match_an_integral_without_envelopes() {
        let (v, a) = volume_and_area(&sweep_tapered_hob(&spiroid()).unwrap());
        assert!(
            (v / 19123.820574 - 1.0).abs() < 2e-9 && (a - 13497.0133).abs() < 2e-4,
            "{v} {a}"
        );
        // a plain Hob finds its way to the same chart
        let (v, a) = volume_and_area(&sweep_hob(&helicon()).unwrap());
        assert!(
            (v / 18610.422486 - 1.0).abs() < 1e-9 && (a - 13235.1717).abs() < 2e-4,
            "{v} {a}"
        );
    }

    #[test]
    fn what_the_chart_cannot_hold_is_refused() {
        let says = |change: &dyn Fn(&mut TaperedHob)| {
            let mut hob = spiroid();
            change(&mut hob);
            sweep_tapered_hob_report(&hob)
                .map(|_| ())
                .unwrap_err()
                .to_string()
        };
        assert!(says(&|h| h.t1 = 59.0 * PI).contains("whole turns"));
        assert!(says(&|h| h.worm.x1 = 45.0).contains("ends reach the blank"));
        assert!(says(&|h| h.worm.above = 9.0).contains("no gap between its turns"));
        assert!(says(&|h| h.worm.axis_z = 2.0).contains("below its thread's root"));
        assert!(says(&|h| h.worm.axis_z = 40.0).contains("never reaches"));
        // a wheel round the worm: along the worm the contacts turn back (crate::hob charts them)
        let wheel = says(&|h| {
            h.worm = TaperedWorm {
                axis_y: 40.0,
                axis_z: 0.0,
                r_pitch: 10.0,
                taper_angle: 0.0,
                x0: -20.0,
                x1: 20.0,
                ..h.worm.clone()
            };
            h.blank = vec![[0.0, -6.0], [32.0, -6.0], [32.0, 6.0], [0.0, 6.0]];
        });
        assert!(
            wheel.contains("a flank's two contacts with the gear meet"),
            "{wheel}"
        );
    }
}
