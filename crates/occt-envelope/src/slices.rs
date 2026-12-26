//! The volume of a canal sweep from the motion alone, by slices: an independent check on the
//! B-rep's volume that uses none of its faces.
//!
//! A point `x` is in the swept set when some pose's tube holds it, `f(x) = min_t g(x, t) ≤ 0`
//! with `g(x, t) = dist(M(t)⁻¹x, spine circle) − r`. `g` is 1-Lipschitz in `x` and
//! `V`-Lipschitz in `t` (`V` the motion's proved speed bound, [`CompoundMotion::speed_bound`]),
//! so `min_t g` is found by branch and bound to a stated `δ`: an interval whose samples `ga`,
//! `gb` give the lower bound `(ga + gb − V·Δt) / 2` above the best value found is dropped, any
//! other is halved. `f` is then 1-Lipschitz in `x` too, which makes the length of the swept set
//! on a line certain: a stretch between samples `fa`, `fb` of one sign with
//! `|fa| + |fb| > Δy` holds no boundary point and is wholly in or out, any other is halved,
//! down to `ε_y`, where the boundary is placed by linear interpolation. The slice's area and the
//! volume are integrated with adaptive Gauss–Kronrod (7–15) rules, whose error estimates are
//! summed: the result comes with the sum of those estimates and the line lengths' own bound.

use crate::canal::CanalTool;
use crate::motion::{dot, norm, scale, sub, CompoundMotion, V3};

/// Distance from `p` to the spine circle of `tool`.
fn circle_distance(tool: &CanalTool, p: V3) -> f64 {
    let sp = &tool.spine;
    let a = crate::motion::unit(sp.axis);
    let w = sub(p, sp.centre);
    let h = dot(w, a);
    let rho = norm(sub(w, scale(a, h)));
    (rho - sp.radius).hypot(h)
}

pub struct Sliced<'a> {
    pub tool: &'a CanalTool,
    pub motion: &'a CompoundMotion,
    pub t0: f64,
    pub t1: f64,
    /// how closely `min_t g` is found
    pub delta: f64,
    /// how finely a boundary point on a line is placed
    pub eps_y: f64,
}

impl Sliced<'_> {
    /// `min_t g(x, t)` to within `delta`: returns a value in `[min_t g, min_t g + delta]`.
    /// Best-first branch and bound on the Lipschitz lower bound `(ga + gb − V·Δt) / 2` halves the
    /// interval with the lowest bound until every remaining interval's bound is at least
    /// `best − delta` (or the interval is narrower than `h0`, where golden-section search polishes
    /// it).
    pub fn f(&self, x: V3) -> f64 {
        let tmax = self.t0.abs().max(self.t1.abs());
        let v = self.motion.speed_bound(x, tmax);
        let g = |t: f64| circle_distance(self.tool, self.motion.inverse(t, x)) - self.tool.r;
        const N: usize = 32;
        let h0 = 1e-3 * (self.t1 - self.t0).abs();
        let ts: Vec<f64> = (0..=N).map(|i| self.t0 + (self.t1 - self.t0) * i as f64 / N as f64).collect();
        let gs: Vec<f64> = ts.iter().map(|&t| g(t)).collect();
        let mut best = gs.iter().copied().fold(f64::INFINITY, f64::min);
        let mut stack: Vec<(f64, f64, f64, f64)> = (0..N).map(|i| (ts[i], ts[i + 1], gs[i], gs[i + 1])).collect();
        let mut leaves: Vec<(f64, f64)> = Vec::new();
        while let Some((ta, tb, ga, gb)) = stack.pop() {
            if 0.5 * (ga + gb - v * (tb - ta).abs()) >= best - self.delta {
                continue;
            }
            if (tb - ta).abs() <= h0 {
                leaves.push((ta.min(tb), ta.max(tb)));
                continue;
            }
            let tm = 0.5 * (ta + tb);
            let gm = g(tm);
            best = best.min(gm);
            // push the worse half first so the better half is popped next (tightens `best` fast)
            let lb_l = 0.5 * (ga + gm - v * (tm - ta).abs());
            let lb_r = 0.5 * (gm + gb - v * (tb - tm).abs());
            if lb_l < lb_r {
                if lb_r < best - self.delta {
                    stack.push((tm, tb, gm, gb));
                }
                if lb_l < best - self.delta {
                    stack.push((ta, tm, ga, gm));
                }
            } else {
                if lb_l < best - self.delta {
                    stack.push((ta, tm, ga, gm));
                }
                if lb_r < best - self.delta {
                    stack.push((tm, tb, gm, gb));
                }
            }
        }
        leaves.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut i = 0;
        while i < leaves.len() {
            let (a, mut b) = leaves[i];
            while i + 1 < leaves.len() && leaves[i + 1].0 <= b + 1e-15 * (1.0 + b.abs()) {
                i += 1;
                b = leaves[i].1;
            }
            i += 1;
            // golden section on [a, b]
            let r = 0.5 * (5f64.sqrt() - 1.0);
            let (mut lo, mut hi) = (a, b);
            let (mut c, mut d) = (hi - r * (hi - lo), lo + r * (hi - lo));
            let (mut gc, mut gd) = (g(c), g(d));
            let stop = (self.delta / v.max(1e-12)).max(1e-14 * (1.0 + lo.abs()));
            while hi - lo > stop {
                if gc < gd {
                    hi = d;
                    d = c;
                    gd = gc;
                    c = hi - r * (hi - lo);
                    gc = g(c);
                } else {
                    lo = c;
                    c = d;
                    gc = gd;
                    d = lo + r * (hi - lo);
                    gd = g(d);
                }
            }
            best = best.min(gc).min(gd).min(g(a)).min(g(b));
        }
        best
    }

    /// The length of the swept set on the line `(x, ·, z)` over `[ya, yb]`, with its error bound.
    pub fn length(&self, x: f64, z: f64, ya: f64, yb: f64) -> (f64, f64) {
        let f = |y: f64| self.f([x, y, z]);
        const N: usize = 16;
        let (mut len, mut err) = (0.0, 0.0);
        let mut stack: Vec<(f64, f64, f64, f64)> = Vec::new();
        let ys: Vec<f64> = (0..=N).map(|i| ya + (yb - ya) * i as f64 / N as f64).collect();
        let fs: Vec<f64> = ys.iter().map(|&y| f(y)).collect();
        for i in 0..N {
            stack.push((ys[i], ys[i + 1], fs[i], fs[i + 1]));
        }
        while let Some((a, b, fa, fb)) = stack.pop() {
            let h = b - a;
            // (the δ of each value widens the test)
            let sure = fa.abs() + fb.abs() - 2.0 * self.delta > h;
            if fa > 0.0 && fb > 0.0 && sure {
                continue;
            }
            if fa <= 0.0 && fb <= 0.0 && sure {
                len += h;
                continue;
            }
            if h <= self.eps_y {
                // one boundary point (or none) placed by interpolation, within h
                if (fa <= 0.0) != (fb <= 0.0) {
                    len += h * if fa <= 0.0 { fa / (fa - fb) } else { fb / (fb - fa) };
                } else if fa <= 0.0 {
                    len += h;
                }
                err += h;
                continue;
            }
            let m = 0.5 * (a + b);
            let fm = f(m);
            stack.push((a, m, fa, fm));
            stack.push((m, b, fm, fb));
        }
        (len, err)
    }
}

const GK_X: [f64; 8] = [
    0.991_455_371_120_812_6,
    0.949_107_912_342_758_5,
    0.864_864_423_359_769_1,
    0.741_531_185_599_394_4,
    0.586_087_235_467_691_1,
    0.405_845_151_377_397_2,
    0.207_784_955_007_898_5,
    0.0,
];
const GK_WK: [f64; 8] = [
    0.022_935_322_010_529_22,
    0.063_092_092_629_978_55,
    0.104_790_010_322_250_2,
    0.140_653_259_715_525_9,
    0.169_004_726_639_267_9,
    0.190_350_578_064_785_4,
    0.204_432_940_075_298_9,
    0.209_482_141_084_727_8,
];
const GK_WG: [f64; 4] = [0.129_484_966_168_869_7, 0.279_705_391_489_276_7, 0.381_830_050_505_118_9, 0.417_959_183_673_469_4];

/// One Gauss–Kronrod (7–15) rule of `f` (a value and an error bound of its own) over `[a, b]`:
/// the Kronrod value, the rule's error estimate `|K − G|`, and the values' bound.
fn gk15(f: &(dyn Fn(f64) -> (f64, f64) + Sync), a: f64, b: f64) -> (f64, f64, f64) {
    let c = 0.5 * (a + b);
    let h = 0.5 * (b - a);
    let (mut k, mut g, mut own) = (0.0, 0.0, 0.0);
    for i in 0..8 {
        let pts: &[f64] = if i == 7 { &[0.0] } else { &[-1.0, 1.0] };
        for &s in pts {
            let (v, e) = f(c + s * h * GK_X[i]);
            k += GK_WK[i] * v;
            own += GK_WK[i] * e;
            if i % 2 == 1 {
                g += GK_WG[i / 2] * v;
            }
        }
    }
    (k * h, ((k - g) * h).abs(), own * h.abs())
}

/// Adaptive Gauss–Kronrod (7–15) of `f` over `[a, b]` with a global error budget: the interval
/// with the largest estimate is halved until the estimates sum to `tol` (a singular point, the
/// square-root onset of a slice's length where a line grazes the solid, costs a few halvings,
/// not a tolerance that halves with the width). Returns the integral and the sum of the rules'
/// estimates and the values' own bounds.
pub fn integrate(f: &(dyn Fn(f64) -> (f64, f64) + Sync), a: f64, b: f64, tol: f64, max_intervals: usize) -> (f64, f64) {
    let mut iv: Vec<(f64, f64, f64, f64, f64)> = Vec::new();
    let (v, e, o) = gk15(f, a, b);
    iv.push((a, b, v, e, o));
    loop {
        let total: f64 = iv.iter().map(|x| x.3).sum();
        if total <= tol || iv.len() >= max_intervals {
            break;
        }
        let (k, _) = iv.iter().enumerate().max_by(|x, y| x.1 .3.total_cmp(&y.1 .3)).unwrap();
        let (a, b, _, _, _) = iv.swap_remove(k);
        let c = 0.5 * (a + b);
        for (x, y) in [(a, c), (c, b)] {
            let (v, e, o) = gk15(f, x, y);
            iv.push((x, y, v, e, o));
        }
    }
    iv.iter().fold((0.0, 0.0), |s, x| (s.0 + x.2, s.1 + x.3 + x.4))
}

impl Sliced<'_> {
    /// A box holding the swept set: the spine circle's poses on a grid, widened by the tube's
    /// radius and the farthest any spine point moves between grid nodes.
    pub fn bounds(&self) -> [f64; 6] {
        let (nth, nt) = (512usize, 2048usize);
        let sp = &self.tool.spine;
        let mut b = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        let tmax = self.t0.abs().max(self.t1.abs());
        let mut gap: f64 = 0.0;
        for i in 0..nth {
            let th = 2.0 * std::f64::consts::PI * i as f64 / nth as f64;
            let p = sp.point(th);
            gap = gap.max(self.motion.body_speed_bound(p, 0.0, tmax) * (self.t1 - self.t0).abs() / nt as f64);
            for j in 0..=nt {
                let x = self.motion.apply(self.t0 + (self.t1 - self.t0) * j as f64 / nt as f64, p);
                for k in 0..3 {
                    b[2 * k] = b[2 * k].min(x[k]);
                    b[2 * k + 1] = b[2 * k + 1].max(x[k]);
                }
            }
        }
        let m = self.tool.r + gap + sp.radius * std::f64::consts::PI / nth as f64 + 1e-9;
        [b[0] - m, b[1] + m, b[2] - m, b[3] + m, b[4] - m, b[5] + m]
    }

    /// The swept volume to about `tol`, with its error bound: slices across z in `panels`
    /// strips on `threads` threads.
    pub fn volume(&self, tol: f64, panels: usize, threads: usize) -> (f64, f64) {
        self.volume_capped(tol, panels, 4000, 4000, threads)
    }

    /// [`volume`] with explicit caps on the adaptive interval counts in `x` and per `z`-panel.
    pub fn volume_capped(&self, tol: f64, panels: usize, max_x: usize, max_z: usize, threads: usize) -> (f64, f64) {
        let b = self.bounds();
        let area = |z: f64| -> (f64, f64) {
            let len = |x: f64| self.length(x, z, b[2], b[3]);
            integrate(&len, b[0], b[1], tol / (b[5] - b[4]) / 4.0, max_x)
        };
        let next = std::sync::atomic::AtomicUsize::new(0);
        let out = std::sync::Mutex::new(vec![(0.0, 0.0); panels]);
        std::thread::scope(|s| {
            for _ in 0..threads {
                s.spawn(|| loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if i >= panels {
                        break;
                    }
                    let (za, zb) = (b[4] + (b[5] - b[4]) * i as f64 / panels as f64, b[4] + (b[5] - b[4]) * (i + 1) as f64 / panels as f64);
                    let r = integrate(&area, za, zb, tol / panels as f64 / 2.0, max_z);
                    out.lock().unwrap()[i] = r;
                });
            }
        });
        out.into_inner().unwrap().iter().fold((0.0, 0.0), |a, r| (a.0 + r.0, a.1 + r.1))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::canal::CircleSpine;

    /// A torus slid along its axis by L sweeps its own volume and the annulus's area times L:
    /// `2π²Rr² + 4πRrL`.
    #[test]
    #[cfg_attr(debug_assertions, ignore = "slow unoptimised: cargo test --release")]
    fn slices_find_a_slid_torus_volume() {
        let tool = CanalTool { spine: CircleSpine { centre: [0.0, 0.0, 0.0], axis: [0.0, 0.0, 1.0], radius: 1.0 }, r: 0.25 };
        let m = CompoundMotion::new().slide([0.0, 0.0, 1.0]);
        let s = Sliced { tool: &tool, motion: &m, t0: 0.0, t1: 0.5, delta: 1e-7, eps_y: 1e-5 };
        let (v, e) = s.volume_capped(1e-3, 4, 16, 4, 2);
        let pi = std::f64::consts::PI;
        let exact = 2.0 * pi * pi * 0.25 * 0.25 + 4.0 * pi * 0.25 * 0.5;
        assert!((v - exact).abs() <= e.max(2e-3), "{v} vs {exact}, bound {e}");
        assert!((v - exact).abs() < 5e-3, "{v} vs {exact}, bound {e}");
    }

    /// Independent slice-quadrature check on the reverse crossed tumble (no B-rep or envelope).
    #[test]
    #[ignore = "study: cargo test --release -p occt-envelope slices_check_reverse_crossed_tumble -- --ignored --nocapture"]
    fn slices_check_reverse_crossed_tumble() {
        #[allow(clippy::approx_constant)]
        let h = 0.7071;
        let (l, a) = (45f64.to_radians(), 20f64.to_radians());
        let (q, u) = ([0.0, h * l.cos(), h * l.sin()], [a.cos(), a.sin() * l.cos(), a.sin() * l.sin()]);
        let tool = CanalTool { spine: CircleSpine { centre: [3.0, 0.0, 2.0], axis: [0.0, 0.0, 1.0], radius: 1.0 }, r: 0.22 };
        let m = CompoundMotion::new().turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.7).turn(q, u, 1.0);
        let s = Sliced { tool: &tool, motion: &m, t0: -100f64.to_radians(), t1: 100f64.to_radians(), delta: 1e-6, eps_y: 1e-5 };
        let t = std::time::Instant::now();
        let (v, e) = s.volume_capped(5e-3, 6, 20, 3, 2);
        eprintln!("reverse crossed tumble by slices: {v:.6} ± {e:.3e} ({:.1?})", t.elapsed());
        let brep_vol = 13.789847360875;
        assert!((v - brep_vol).abs() <= e.max(2e-2), "{v} vs {brep_vol}, bound {e}");
    }
}

#[cfg(test)]
mod timing {
    use super::*;
    use crate::canal::CircleSpine;

    #[test]
    #[ignore = "timing"]
    fn slice_timing() {
        let tool = CanalTool { spine: CircleSpine { centre: [0.0, 0.0, 0.0], axis: [0.0, 0.0, 1.0], radius: 1.0 }, r: 0.25 };
        let m = CompoundMotion::new().slide([0.0, 0.0, 1.0]);
        let s = Sliced { tool: &tool, motion: &m, t0: 0.0, t1: 0.5, delta: 1e-12, eps_y: 1e-9 };
        let t = std::time::Instant::now();
        eprintln!("one f: {} in {:.2?}", s.f([0.95, 0.1, 0.2]), t.elapsed());
        let t = std::time::Instant::now();
        let mut acc = 0.0;
        for i in 0..1000 {
            acc += s.f([0.9 + 1e-4 * i as f64, 0.1, 0.2]);
        }
        eprintln!("f: {:.2?} per call ({acc})", t.elapsed() / 1000);
        let t = std::time::Instant::now();
        let (l, e) = s.length(0.3, 0.2, -1.5, 1.5);
        eprintln!("length {l} ± {e}: {:.2?}", t.elapsed());
        let b = s.bounds();
        eprintln!("bounds {b:?}");
        let t = std::time::Instant::now();
        let n = std::sync::atomic::AtomicUsize::new(0);
        let (a, e) = integrate(&|x| { n.fetch_add(1, std::sync::atomic::Ordering::Relaxed); s.length(x, 0.2, b[2], b[3]) }, b[0], b[1], 1e-7, 4000);
        eprintln!("{} lines", n.into_inner());
        eprintln!("area {a} ± {e}: {:.2?}", t.elapsed());
    }
}
