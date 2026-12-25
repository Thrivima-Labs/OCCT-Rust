//! A worm's thread, on a cylinder or a cone, in mesh with a gear: whether it ever reaches a point
//! of the gear, proved over the whole motion.
//!
//! The worm's axis runs along x through `(0, a_y, a_z)`; the worm turns by `t` about it while the
//! gear turns by `t / N` about z. Nothing here moves in the worm's own frame: the gear's point is
//! carried through the frame the two axes stand still in, `q(t) = R_z(t/N) x`, where the thread's
//! radii depend on `q_x` alone and its turn only shifts its middle line,
//! `ξ = q_x + l t − l θ` (`l` the lead per radian, `θ` the angle of `q` about the worm's axis).
//! The point is in the thread where every one of
//!
//! `−b − u,  u − a,  |ξ| − w + u tan φ,  x_0 − q_x,  q_x − x_1`,  `u = r − R_0 − κ q_x`
//!
//! is negative (`ξ` taken to the nearest turn). [`Thread::reaches`] looks for such a `t`, or shows
//! there is none: on a window of `t` where one of the five stays positive, by its value and slope
//! in the middle and a bound on its second derivative, the thread is clear; a window where none is
//! shown to is halved. Nothing is concluded from samples, and a point nearer the thread's
//! boundary than rounding tells is `Unsure`.

use crate::motion::V3;
use std::f64::consts::PI;

/// A single-start thread with straight flanks in its axial section, its pitch line on a cone (on
/// a cylinder where `kappa` is zero).
#[derive(Clone, Debug)]
pub(crate) struct Thread {
    pub ay: f64,
    pub az: f64,
    /// The gear turns once per `n` turns of the worm.
    pub n: f64,
    /// Advance along the axis per radian of turn.
    pub l: f64,
    /// The pitch radius at x = 0 and its growth along x.
    pub r0: f64,
    pub kappa: f64,
    /// The root's depth under the pitch line and the tip's height over it.
    pub below: f64,
    pub above: f64,
    /// The axial half-width at the pitch line, and the tangent of the flanks' angle.
    pub half: f64,
    pub tan: f64,
    /// Its extent along x; `None` for an endless thread (one whose ends are known to stay clear).
    pub ends: Option<[f64; 2]>,
}

/// Cells looked at before a point is given up as `Unsure` (a point 1e-9 off the boundary takes some
/// hundreds).
const MOST_CELLS: usize = 200_000;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Reach {
    /// It is inside the thread at this `t`, by this much.
    At(f64, f64),
    Never,
    /// Nearer to the thread's boundary than can be told.
    Unsure,
}

impl Thread {
    /// The largest tip radius along the thread.
    fn r_max(&self) -> f64 {
        let r = match self.ends {
            Some([a, b]) => self.r0 + (self.kappa * a).max(self.kappa * b),
            None => self.r0,
        };
        r + self.above
    }

    /// The windows of `[t0, t1]` in which the gear's point is within the largest tip radius of
    /// the worm's axis (with room to spare for rounding).
    fn windows(&self, t0: f64, t1: f64, x: V3) -> Vec<[f64; 2]> {
        let rho = x[0].hypot(x[1]);
        let rt = self.r_max() * (1.0 + 1e-9);
        let dz = x[2] - self.az;
        if dz.abs() >= rt || rho <= 0.0 {
            return if dz.abs() < rt && self.ay.abs() < rt { vec![[t0, t1]] } else { Vec::new() };
        }
        let d = (rt * rt - dz * dz).sqrt();
        let (lo, hi) = ((self.ay - d) / rho, (self.ay + d) / rho);
        if hi < -1.0 || lo > 1.0 {
            return Vec::new();
        }
        // q_y = ρ sin φ, φ = φ_x + t / N
        let (a, b) = (lo.clamp(-1.0, 1.0).asin(), hi.clamp(-1.0, 1.0).asin());
        let phx = x[1].atan2(x[0]);
        let period = 2.0 * PI * self.n;
        let mut out = Vec::new();
        for (pa, pb) in [(a, b), (PI - b, PI - a)] {
            let slack = 1e-9 * self.n;
            let (ta, tb) = (self.n * (pa - phx) - slack, self.n * (pb - phx) + slack);
            let m0 = ((t0 - tb) / period).floor() as i64;
            let m1 = ((t1 - ta) / period).ceil() as i64;
            for m in m0..=m1 {
                let s = period * m as f64;
                let (lo, hi) = ((ta + s).max(t0), (tb + s).min(t1));
                if hi >= lo {
                    out.push([lo, hi]);
                }
            }
        }
        out
    }

    /// Whether the thread is ever over the gear's point `x` for `t` in `[t0, t1]`.
    pub fn reaches(&self, t0: f64, t1: f64, x: V3) -> Reach {
        let (l, kappa, tan) = (self.l, self.kappa, self.tan);
        let lead = 2.0 * PI * l.abs();
        let rho = x[0].hypot(x[1]);
        // bounds on the speed and the acceleration of q
        let (w, w2) = (rho / self.n, rho / (self.n * self.n));
        let z = x[2] - self.az;
        // the size values are rounded against
        let tiny = 1e-15 * (rho + self.ay.abs() + z.abs() + l.abs() * t0.abs().max(t1.abs()));
        let (mut unsure, mut cells) = (false, 0usize);
        let mut stack: Vec<(f64, f64)> = Vec::with_capacity(64);
        for [lo, hi] in self.windows(t0, t1, x) {
            // cells of a sixteenth of the worm's turn to start with
            let k = ((hi - lo) / (PI / 8.0)).ceil().max(1.0) as usize;
            let h = 0.5 * (hi - lo) / k as f64;
            stack.extend((0..k).rev().map(|i| (lo + (2 * i + 1) as f64 * h, h)));
            while let Some((m, h)) = stack.pop() {
                cells += 1;
                let (sn, cs) = (m / self.n).sin_cos();
                let qx = x[0] * cs - x[1] * sn;
                let qy = x[0] * sn + x[1] * cs;
                let (dx, dy) = (-qy / self.n, qx / self.n);
                let y = qy - self.ay;
                let r = y.hypot(z);
                let u = r - self.r0 - kappa * qx;
                let (f_root, f_tip) = (-self.below - u, u - self.above);
                let mut xi = qx + l * m - l * z.atan2(y);
                xi -= lead * (xi / lead).round();
                let f_side = xi.abs() - self.half + u * tan;
                let f_ends = self.ends.map_or(f64::NEG_INFINITY, |[a, b]| (a - qx).max(qx - b));
                let f = f_root.max(f_tip).max(f_side).max(f_ends);
                if f < -tiny {
                    return Reach::At(m, f);
                }
                // clear over the whole cell by the first derivative's bound?
                let du_max = w * (1.0 + kappa.abs());
                if f_root.max(f_tip) > du_max * h + tiny || f_ends > w * h + tiny {
                    continue;
                }
                // the least radius in the cell
                let rl = (r - w * h).max(z.abs());
                if rl > 0.0 {
                    let dr = y * dy / r;
                    let ddr = w2 + w * w / rl;
                    let du = dr - kappa * dx;
                    let ddu = ddr + kappa.abs() * w2;
                    let above = |v: f64, dv: f64, c: f64| v - dv.abs() * h - 0.5 * c * h * h > tiny;
                    let (dxi, ddxi) = (dx + l + l * z * dy / (r * r), w2 + l.abs() * (w2 / rl + w * w / (rl * rl)));
                    let dxi_max = w + l.abs() * (1.0 + w / rl);
                    let side = if xi.abs() + dxi_max * h < 0.5 * lead {
                        above(f_side, xi.signum() * dxi + tan * du, ddxi + tan.abs() * ddu)
                    } else {
                        f_side > (dxi_max + tan.abs() * du_max) * h + tiny
                    };
                    let ends = self.ends.is_some_and(|[a, b]| above(a - qx, dx, w2) || above(qx - b, dx, w2));
                    if side || ends || above(f_root, du, ddu) || above(f_tip, du, ddu) {
                        continue;
                    }
                }
                if h <= 1e-13 * (1.0 + m.abs()) || cells > MOST_CELLS {
                    unsure = true;
                    continue;
                }
                let g = 0.5 * h;
                stack.push((m + g, g));
                stack.push((m - g, g));
            }
        }
        if unsure {
            Reach::Unsure
        } else {
            Reach::Never
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wheel() -> Thread {
        Thread { ay: 40.0, az: 0.0, n: 30.0, l: 1.0, r0: 10.0, kappa: 0.0, below: 2.5, above: 2.5, half: 0.5 * PI, tan: 20f64.to_radians().tan(), ends: None }
    }

    fn cone() -> Thread {
        Thread { ay: 30.0, az: 6.0, r0: 6.0, kappa: 5f64.to_radians().tan(), ends: Some([0.0, 52.0]), ..wheel() }
    }

    /// The largest of the thread's five functions, from its definition: negative inside.
    fn depth(th: &Thread, t: f64, x: V3) -> f64 {
        let (s, c) = (t / th.n).sin_cos();
        let q = [x[0] * c - x[1] * s, x[0] * s + x[1] * c, x[2]];
        // turned back into the worm's own frame
        let (y, z) = (q[1] - th.ay, q[2] - th.az);
        let own = z.atan2(y) - t;
        let r = y.hypot(z);
        let lead = 2.0 * PI * th.l;
        let xi = (q[0] - th.l * own + 0.5 * lead).rem_euclid(lead) - 0.5 * lead;
        let u = r - (th.r0 + th.kappa * q[0]);
        let e = th.ends.map_or(f64::NEG_INFINITY, |[a, b]| (a - q[0]).max(q[0] - b));
        (-th.below - u).max(u - th.above).max(xi.abs() - th.half + u * th.tan).max(e)
    }

    /// Points of the gear at random, against the least depth over a fine grid of the motion: a
    /// point the grid finds inside is reached, one that is never reached has no grid value
    /// inside, and nothing this far from the boundary is left unsure.
    #[test]
    fn reaches_agrees_with_a_fine_grid() {
        let mut seed = 7u64;
        let mut rnd = |a: f64, b: f64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            a + (b - a) * (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for (th, rho, z) in [(wheel(), [25.0, 32.0], [-6.0, 6.0]), (cone(), [40.0, 52.0], [-7.0, 0.0])] {
            let (mut hit, mut clear) = (0, 0);
            for _ in 0..150 {
                let (r, a) = (rnd(rho[0], rho[1]), rnd(-PI, PI));
                let x = [r * a.cos(), r * a.sin(), rnd(z[0], z[1])];
                let (t0, t1) = (0.0, 60.0 * PI);
                let k = 60_000;
                let grid = (0..=k).map(|i| depth(&th, t0 + (t1 - t0) * i as f64 / k as f64, x)).fold(f64::INFINITY, f64::min);
                match th.reaches(t0, t1, x) {
                    Reach::At(t, f) => {
                        assert!((depth(&th, t, x) - f).abs() < 1e-11);
                        hit += 1;
                    }
                    Reach::Never => {
                        assert!(grid >= 0.0, "{x:?}: {grid}");
                        clear += 1;
                    }
                    Reach::Unsure => panic!("{x:?} unsure, grid {grid}"),
                }
            }
            assert!(hit > 20 && clear > 20, "{hit} reached, {clear} not");
        }
    }

    /// Next to where the thread's path turns back: a flank meets the wheel at its contact time, so
    /// a point a hair to one side of the contact is just reached and one to the other is not. The
    /// dip lasts a few thousandths of a turn, far less than any grid's step.
    #[test]
    fn a_dip_shorter_than_any_sampling_step_is_found() {
        let th = wheel();
        // flank +1 at r = 10, θ = π, in the frame the axes stand still in: contact where
        // q_x n_y = n_x (q_y − N l)
        let (r, ang) = (10.0, PI + 0.2);
        let n = [-r, -th.tan * r * ang.cos() - th.l * ang.sin()];
        let qy = th.ay + r * ang.cos();
        let qx = n[0] * (qy - th.n * th.l) / n[1];
        let t = (th.half + th.l * ang - qx) / th.l;
        let (s, c) = (-t / th.n).sin_cos();
        let z = r * ang.sin();
        let on = [qx * c - qy * s, qx * s + qy * c, z];
        let nz = th.l * ang.cos() - th.tan * r * ang.sin();
        let len = (n[0] * n[0] + n[1] * n[1] + nz * nz).sqrt();
        // outward from the thread (its flank ξ = +half faces +x)
        let out = [-n[0] / len, -n[1] / len, -nz / len];
        let out = [out[0] * c - out[1] * s, out[0] * s + out[1] * c, out[2]];
        for e in [1e-6, 1e-8, 1e-10] {
            let p = |d: f64| [on[0] + d * out[0], on[1] + d * out[1], on[2] + d * out[2]];
            let (a, b) = (t - 0.5, t + 0.5);
            assert!(matches!(th.reaches(a, b, p(-e)), Reach::At(..)), "{e}: inside by it");
            assert_eq!(th.reaches(a, b, p(e)), Reach::Never, "{e}: outside by it");
        }
        assert_eq!(th.reaches(t - 0.5, t + 0.5, on), Reach::Unsure);
    }
}
