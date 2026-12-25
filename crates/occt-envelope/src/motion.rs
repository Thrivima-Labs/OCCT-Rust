//! Rigid motions driven by one parameter: compositions of turns about fixed lines and slides.
//!
//! A [`CompoundMotion`] is a list of steps applied in order: a body point `p` sits at
//! `M(t) p = S_n(t)( … S_1(t)(p))`. A turn by `rate·t` radians about a fixed oriented line, or a
//! slide by `t·w`. The pose, its time derivative (the body's velocity field) and the inverse pose
//! are all exact (closed form), so the envelope condition can be evaluated to rounding.

/// A 3-vector in plain numbers.
pub type V3 = [f64; 3];

#[inline]
pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
pub fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline]
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline]
pub fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
#[inline]
pub fn unit(a: V3) -> V3 {
    let n = norm(a);
    if n > 0.0 {
        scale(a, 1.0 / n)
    } else {
        a
    }
}

/// Rodrigues: `v` turned by `angle` about the unit direction `k` (through the origin).
#[inline]
pub fn rotate_vec(v: V3, k: V3, angle: f64) -> V3 {
    let (s, c) = angle.sin_cos();
    rotate_vec_sc(v, k, s, c)
}

/// [`rotate_vec`] with the angle's sine and cosine given (the same arithmetic, so a caller that
/// keeps `angle.sin_cos()` gets the same bits).
#[inline]
pub fn rotate_vec_sc(v: V3, k: V3, s: f64, c: f64) -> V3 {
    let kv = cross(k, v);
    let kd = dot(k, v) * (1.0 - c);
    [
        v[0] * c + kv[0] * s + k[0] * kd,
        v[1] * c + kv[1] * s + k[1] * kd,
        v[2] * c + kv[2] * s + k[2] * kd,
    ]
}

/// One step of a compound motion.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Step {
    /// Turn by `rate · t` radians, right-handed about the line through `origin` along `axis`.
    Turn { origin: V3, axis: V3, rate: f64 },
    /// Slide by `t · per_unit`.
    Slide { per_unit: V3 },
}

/// A rigid motion: the steps applied in order, all driven by the same `t`.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct CompoundMotion {
    pub steps: Vec<Step>,
}

impl CompoundMotion {
    pub fn new() -> Self {
        Self::default()
    }
    /// Adds a turn by `rate·t` radians about the line through `origin` along `axis`.
    pub fn turn(mut self, origin: V3, axis: V3, rate: f64) -> Self {
        self.steps.push(Step::Turn { origin, axis: unit(axis), rate });
        self
    }
    /// Adds a slide by `t·per_unit`.
    pub fn slide(mut self, per_unit: V3) -> Self {
        self.steps.push(Step::Slide { per_unit });
        self
    }

    /// A bound, over every `t` with `|t| ≤ tmax`, on the speed of the body point that is at `x`
    /// at that `t` (equally, on `|d/dt M(t)⁻¹x|`). Each turn moves the point at its rate times
    /// its distance from the turn's line; going back from `x` through the steps, a turn keeps
    /// that distance, the next line inward is at most the lines' distance farther, and a slide
    /// moves the point by at most `|per_unit|·tmax`.
    pub fn speed_bound(&self, x: V3, tmax: f64) -> f64 {
        let mut reach = 0.0; // how far the intermediate point may be from x
        let mut speed = 0.0;
        for s in self.steps.iter().rev() {
            match *s {
                Step::Turn { origin, rate, .. } => {
                    speed += rate.abs() * (norm(sub(x, origin)) + reach);
                    // the point before this turn is as far from `origin` as after it, at most
                    // |x − origin| + reach, so from x at most 2|x − origin| + reach
                    reach += 2.0 * norm(sub(x, origin));
                }
                Step::Slide { per_unit } => {
                    speed += norm(per_unit);
                    reach += norm(per_unit) * tmax;
                }
            }
        }
        speed
    }

    /// A bound, over every `t` with `|t| ≤ tmax`, on the world speed of every body point within
    /// `slack` of `p` (`|d/dt M(t)p|`). Going forward through the steps, a turn moves the intermediate point at
    /// its rate times its distance from the turn's line, at most `|p − origin|` plus how far the
    /// earlier steps can have carried it (`reach`), and carries it at most twice that distance;
    /// a slide moves it at `|per_unit|`, by at most `|per_unit|·tmax`. Later steps are rigid at
    /// each `t`, so they turn the velocity so far without changing its length.
    pub fn body_speed_bound(&self, p: V3, slack: f64, tmax: f64) -> f64 {
        let (mut reach, mut speed) = (slack, 0.0);
        for s in &self.steps {
            match *s {
                Step::Turn { origin, rate, .. } => {
                    let d = norm(sub(p, origin)) + reach;
                    speed += rate.abs() * d;
                    reach += 2.0 * d;
                }
                Step::Slide { per_unit } => {
                    speed += norm(per_unit);
                    reach += norm(per_unit) * tmax;
                }
            }
        }
        speed
    }

    /// Bounds `(V, A, J)`, over every `t` with `|t| ≤ tmax`, on `|ṗ|`, `|p̈|` and `|p⃛|` for
    /// every `p(t) = M(t)⁻¹x` with `x` within `slack` of `x0`: the world point seen from the moving
    /// body. `M(t)⁻¹` is itself a compound motion (the steps in reverse order, each undone), and a
    /// point carried by one moves, going forward through the steps, as follows: a turn at rate
    /// `ω` about a line at distance at most `d` maps `u(t)` to `R(t)u(t)`, whose derivatives are
    /// `R(u̇ + ω×u)`, `R(ü + 2ω×u̇ + ω×(ω×u))` and `R(u⃛ + 3ω×ü + 3ω×(ω×u̇) + ω×(ω×(ω×u)))`
    /// (`u` measured from the line, so `|u| ≤ d`), and carries the point at most `2d`; a slide
    /// adds its speed and carries it `|per_unit|·tmax`.
    pub fn pull_back_bounds(&self, x0: V3, slack: f64, tmax: f64) -> (f64, f64, f64) {
        let (mut reach, mut v, mut a, mut j) = (slack, 0.0f64, 0.0f64, 0.0f64);
        for s in self.steps.iter().rev() {
            match *s {
                Step::Turn { origin, rate, .. } => {
                    let d = norm(sub(x0, origin)) + reach;
                    let w = rate.abs();
                    j += 3.0 * w * a + 3.0 * w * w * v + w * w * w * d;
                    a += 2.0 * w * v + w * w * d;
                    v += w * d;
                    reach += 2.0 * d;
                }
                Step::Slide { per_unit } => {
                    v += norm(per_unit);
                    reach += norm(per_unit) * tmax;
                }
            }
        }
        (v, a, j)
    }

    /// Where the body point `p` is at `t`.
    pub fn apply(&self, t: f64, p: V3) -> V3 {
        let mut x = p;
        for s in &self.steps {
            match *s {
                Step::Turn { origin, axis, rate } => {
                    x = add(origin, rotate_vec(sub(x, origin), axis, rate * t));
                }
                Step::Slide { per_unit } => x = add(x, scale(per_unit, t)),
            }
        }
        x
    }

    /// Where the body point `p` is at `t`, and its velocity `d/dt`.
    pub fn apply_d1(&self, t: f64, p: V3) -> (V3, V3) {
        let mut x = p;
        let mut dx = [0.0; 3];
        for s in &self.steps {
            match *s {
                Step::Turn { origin, axis, rate } => {
                    let a = rate * t;
                    x = add(origin, rotate_vec(sub(x, origin), axis, a));
                    dx = add(rotate_vec(dx, axis, a), scale(cross(axis, sub(x, origin)), rate));
                }
                Step::Slide { per_unit } => {
                    x = add(x, scale(per_unit, t));
                    dx = add(dx, per_unit);
                }
            }
        }
        (x, dx)
    }

    /// Each step's `(sin, cos)` of its angle at `t` (`(0, 1)` for a slide): the pose the
    /// `_with` forms take, for many points at one `t`.
    pub fn turns_at(&self, t: f64) -> Vec<(f64, f64)> {
        self.steps
            .iter()
            .map(|s| match *s {
                Step::Turn { rate, .. } => (rate * t).sin_cos(),
                Step::Slide { .. } => (0.0, 1.0),
            })
            .collect()
    }

    /// [`Self::apply_d1`] with the pose from [`Self::turns_at`]`(t)`: the same bits.
    pub fn apply_d1_with(&self, t: f64, sc: &[(f64, f64)], p: V3) -> (V3, V3) {
        let mut x = p;
        let mut dx = [0.0; 3];
        for (s, &(sn, cs)) in self.steps.iter().zip(sc) {
            match *s {
                Step::Turn { origin, axis, rate } => {
                    x = add(origin, rotate_vec_sc(sub(x, origin), axis, sn, cs));
                    dx = add(rotate_vec_sc(dx, axis, sn, cs), scale(cross(axis, sub(x, origin)), rate));
                }
                Step::Slide { per_unit } => {
                    x = add(x, scale(per_unit, t));
                    dx = add(dx, per_unit);
                }
            }
        }
        (x, dx)
    }

    /// [`Self::apply_vec`] with the pose from [`Self::turns_at`]: the same bits.
    pub fn apply_vec_with(&self, sc: &[(f64, f64)], v: V3) -> V3 {
        let mut x = v;
        for (s, &(sn, cs)) in self.steps.iter().zip(sc) {
            if let Step::Turn { axis, .. } = *s {
                x = rotate_vec_sc(x, axis, sn, cs);
            }
        }
        x
    }

    /// A body direction (free vector) at `t`.
    pub fn apply_vec(&self, t: f64, v: V3) -> V3 {
        let mut x = v;
        for s in &self.steps {
            if let Step::Turn { axis, rate, .. } = *s {
                x = rotate_vec(x, axis, rate * t);
            }
        }
        x
    }

    /// A body direction at `t` and its derivative.
    pub fn apply_vec_d1(&self, t: f64, v: V3) -> (V3, V3) {
        let mut x = v;
        let mut dx = [0.0; 3];
        for s in &self.steps {
            if let Step::Turn { axis, rate, .. } = *s {
                let a = rate * t;
                x = rotate_vec(x, axis, a);
                dx = add(rotate_vec(dx, axis, a), scale(cross(axis, x), rate));
            }
        }
        (x, dx)
    }

    /// A body point's place, velocity and acceleration at `t` (a vector's when `free`, which
    /// turns but does not slide). A turn by `a = rate·t` about `k` through `o` maps `x` to
    /// `y = o + R(a)(x − o)` with `Ṙ = rate·[k]×R`, so `ẏ = R ẋ + rate k×(y − o)` and
    /// `ÿ = R ẍ + 2 rate k×(R ẋ) + rate² k×(k×(y − o))`.
    pub fn apply_d2(&self, t: f64, p: V3, free: bool) -> (V3, V3, V3) {
        let (mut x, mut dx, mut ddx) = (p, [0.0; 3], [0.0; 3]);
        for s in &self.steps {
            match *s {
                Step::Turn { origin, axis, rate } => {
                    let a = rate * t;
                    let o = if free { [0.0; 3] } else { origin };
                    let y = add(o, rotate_vec(sub(x, o), axis, a));
                    let rdx = rotate_vec(dx, axis, a);
                    let rel = sub(y, o);
                    let dy = add(rdx, scale(cross(axis, rel), rate));
                    let ddy = add(
                        rotate_vec(ddx, axis, a),
                        add(scale(cross(axis, rdx), 2.0 * rate), scale(cross(axis, cross(axis, rel)), rate * rate)),
                    );
                    (x, dx, ddx) = (y, dy, ddy);
                }
                Step::Slide { per_unit } => {
                    if !free {
                        x = add(x, scale(per_unit, t));
                        dx = add(dx, per_unit);
                    }
                }
            }
        }
        (x, dx, ddx)
    }

    /// The body point that is at `x` at time `t`.
    pub fn inverse(&self, t: f64, x: V3) -> V3 {
        let mut p = x;
        for s in self.steps.iter().rev() {
            match *s {
                Step::Turn { origin, axis, rate } => {
                    p = add(origin, rotate_vec(sub(p, origin), axis, -rate * t));
                }
                Step::Slide { per_unit } => p = sub(p, scale(per_unit, t)),
            }
        }
        p
    }

    /// The world velocity field at `t` as a twist: the velocity of the body point at world `x`
    /// is `omega × x + v0`.
    pub fn twist(&self, t: f64) -> (V3, V3) {
        self.twist_d1(t).0
    }

    /// The twist `(ω, v₀)` at `t` and its derivative `(ω̇, v̇₀)`, in closed form. Each step `S`
    /// (pose `R_s, c_s`, constant twist `ω_s, v_s`) applied after the motion so far (twist
    /// `ω, v`) gives `ω' = ω_s + R_s ω`, `v' = v_s + R_s v − (R_s ω) × c_s`; with
    /// `Ṙ_s = [ω_s]× R_s` and `ċ_s = ω_s × c_s + v_s` (the step's own velocity at `c_s`),
    /// `ω̇' = ω_s × (R_s ω) + R_s ω̇` and
    /// `v̇' = ω_s × (R_s v) + R_s v̇ − ω̇_R × c_s − (R_s ω) × ċ_s`, with `ω̇_R = ω_s × (R_s ω) + R_s ω̇`.
    pub fn twist_d1(&self, t: f64) -> ((V3, V3), (V3, V3)) {
        let (mut w, mut v, mut dw, mut dv) = ([0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3]);
        for s in &self.steps {
            match *s {
                Step::Turn { origin, axis, rate } => {
                    let a = rate * t;
                    let ws = scale(axis, rate);
                    let vs = cross(origin, ws);
                    let cs = sub(origin, rotate_vec(origin, axis, a));
                    let rw = rotate_vec(w, axis, a);
                    let rv = rotate_vec(v, axis, a);
                    let rdw = rotate_vec(dw, axis, a);
                    let rdv = rotate_vec(dv, axis, a);
                    let dcs = add(cross(ws, cs), vs);
                    let drw = add(cross(ws, rw), rdw);
                    let nw = add(ws, rw);
                    let nv = sub(add(vs, rv), cross(rw, cs));
                    let ndv = sub(sub(add(cross(ws, rv), rdv), cross(drw, cs)), cross(rw, dcs));
                    (w, v, dw, dv) = (nw, nv, drw, ndv);
                }
                Step::Slide { per_unit } => {
                    // R_s = I, c_s = per_unit·t, ω_s = 0, v_s = per_unit
                    let cs = scale(per_unit, t);
                    let nv = sub(add(per_unit, v), cross(w, cs));
                    let ndv = sub(sub(dv, cross(dw, cs)), cross(w, per_unit));
                    (v, dv) = (nv, ndv);
                }
            }
        }
        ((w, v), (dw, dv))
    }

    /// The same motion as `occt_motion`'s [`occt_motion::Composed`]: steady steps at rates
    /// (`None` if a turn's axis is no direction).
    pub fn composed(&self) -> Option<occt_motion::Composed> {
        use occt_gp::{Ax1, Dir, Pnt, Vec3};
        let mut c = occt_motion::Composed::new();
        for s in &self.steps {
            c = match *s {
                Step::Turn { origin, axis, rate } => c.then(
                    occt_motion::Steady::Turn {
                        axis: Ax1::new(Pnt::new(origin[0], origin[1], origin[2]), Dir::new(axis[0], axis[1], axis[2]).ok()?),
                    },
                    rate,
                ),
                Step::Slide { per_unit } => {
                    c.then(occt_motion::Steady::Slide { direction: Vec3::new(per_unit[0], per_unit[1], per_unit[2]) }, 1.0)
                }
            };
        }
        Some(c)
    }

    /// The same poses in the fewest steps: a motion that is steady (as `occt_motion` classifies
    /// it: turns all about one line, slides along it) becomes one turn, a turn and a slide along
    /// its axis (a screw), one slide, or no step at all when its steps cancel. Anything else is
    /// returned as it is. Turns about one line traced as two motions would find every curve twice.
    pub fn simplified(&self) -> CompoundMotion {
        use occt_motion::{RigidMotion, Steady};
        let Some(f) = self.composed().and_then(|c| c.steady()) else { return self.clone() };
        let of = |p: &occt_gp::Pnt| [p.x(), p.y(), p.z()];
        let dir = |d: &occt_gp::Dir| [d.x(), d.y(), d.z()];
        match f.motion {
            Steady::Slide { direction } => {
                let v = [direction.x() * f.rate, direction.y() * f.rate, direction.z() * f.rate];
                if norm(v) == 0.0 {
                    CompoundMotion::new()
                } else {
                    CompoundMotion::new().slide(v)
                }
            }
            Steady::Turn { axis } => CompoundMotion::new().turn(of(axis.location()), dir(axis.direction()), f.rate),
            Steady::Screw { axis, lead } => {
                let a = dir(axis.direction());
                let k = f.rate * lead / (2.0 * std::f64::consts::PI);
                CompoundMotion::new().turn(of(axis.location()), a, f.rate).slide([a[0] * k, a[1] * k, a[2] * k])
            }
        }
    }

    /// Whether the pose at `t1` equals the pose at `t0` to `tol` over a body of size `size`.
    pub fn returns(&self, t0: f64, t1: f64, size: f64) -> bool {
        let pts = [[0.0, 0.0, 0.0], [size, 0.0, 0.0], [0.0, size, 0.0], [0.0, 0.0, size]];
        pts.iter().all(|&p| norm(sub(self.apply(t0, p), self.apply(t1, p))) <= 1e-12 * size.max(1.0) * 10.0)
    }

    /// Whether every turn is about a line along `n` and every slide is square to it.
    pub fn is_planar(&self, n: V3) -> bool {
        let n = unit(n);
        self.steps.iter().all(|s| match *s {
            Step::Turn { axis, .. } => norm(cross(axis, n)) < 1e-14,
            Step::Slide { per_unit } => dot(per_unit, n).abs() <= 1e-14 * norm(per_unit),
        })
    }
}

/// The motion as the shared [`occt_motion::RigidMotion`]: pose, twist and its derivative in
/// closed form; whether it is steady as `occt_motion`'s own classifier says (one source of truth
/// for which compound motions reduce to a slide, a turn or a screw); the speed bound the tighter
/// of this crate's and `occt_motion`'s (both are bounds).
impl occt_motion::RigidMotion for CompoundMotion {
    fn pose(&self, t: f64) -> occt_motion::Pose {
        let c = self.apply(t, [0.0; 3]);
        let cols = [self.apply_vec(t, [1.0, 0.0, 0.0]), self.apply_vec(t, [0.0, 1.0, 0.0]), self.apply_vec(t, [0.0, 0.0, 1.0])];
        let mut r = [[0.0; 3]; 3];
        for (i, row) in r.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                *x = cols[j][i];
            }
        }
        occt_motion::Pose { r, c }
    }

    fn twist(&self, t: f64) -> occt_motion::Twist {
        let (w, v) = CompoundMotion::twist(self, t);
        occt_motion::Twist { w, v }
    }

    fn twist_d1(&self, t: f64) -> occt_motion::Twist {
        let (_, (w, v)) = CompoundMotion::twist_d1(self, t);
        occt_motion::Twist { w, v }
    }

    fn steady(&self) -> Option<occt_motion::SteadyForm> {
        self.composed()?.steady()
    }

    fn inverse_point(&self, y: V3, t: f64) -> V3 {
        self.inverse(t, y)
    }

    fn speed_bound(&self, y: V3, t0: f64, t1: f64) -> Option<f64> {
        let own = CompoundMotion::speed_bound(self, y, t0.abs().max(t1.abs()));
        let other = self.composed().and_then(|c| c.speed_bound(y, t0, t1)).unwrap_or(f64::INFINITY);
        Some(own.min(other))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: V3, b: V3, tol: f64) -> bool {
        norm(sub(a, b)) <= tol
    }

    #[test]
    fn inverse_and_velocity() {
        let m = CompoundMotion::new()
            .turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.25)
            .turn([0.0, 0.5, 0.5], [1.0, 0.0, 0.0], -1.0)
            .slide([0.1, -0.2, 0.3]);
        let p = [3.0, 0.4, 2.0];
        for &t in &[-1.2, 0.0, 0.7] {
            let x = m.apply(t, p);
            assert!(close(m.inverse(t, x), p, 1e-14));
            let h = 1e-6;
            let fd = scale(sub(m.apply(t + h, p), m.apply(t - h, p)), 0.5 / h);
            let (x1, v) = m.apply_d1(t, p);
            assert!(close(x1, x, 1e-15));
            assert!(close(v, fd, 1e-8));
            let (w, v0) = m.twist(t);
            assert!(close(add(cross(w, x), v0), v, 1e-12));
            let d = [0.0, 0.6, 0.8];
            let (dv, ddv) = m.apply_vec_d1(t, d);
            assert!(close(dv, m.apply_vec(t, d), 1e-15));
            let fdv = scale(sub(m.apply_vec(t + h, d), m.apply_vec(t - h, d)), 0.5 / h);
            assert!(close(ddv, fdv, 1e-8));
        }
    }

    #[test]
    fn second_derivative() {
        let m = CompoundMotion::new()
            .turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.7)
            .turn([0.0, 0.5, 0.5], [0.94, 0.24, 0.24], -1.0)
            .slide([0.1, 0.2, 0.3]);
        let p = [3.0, 1.0, 2.0];
        for free in [false, true] {
            let t = 0.4;
            let h = 1e-4;
            let f = |t: f64| m.apply_d2(t, p, free).0;
            let (x, dx, ddx) = m.apply_d2(t, p, free);
            for k in 0..3 {
                let d1 = (f(t - 2.0 * h)[k] - 8.0 * f(t - h)[k] + 8.0 * f(t + h)[k] - f(t + 2.0 * h)[k]) / (12.0 * h);
                let d2 = (f(t + h)[k] - 2.0 * x[k] + f(t - h)[k]) / (h * h);
                assert!((d1 - dx[k]).abs() < 1e-9, "{free} {k}: {d1} vs {}", dx[k]);
                assert!((d2 - ddx[k]).abs() < 1e-5, "{free} {k}: {d2} vs {}", ddx[k]);
            }
            if !free {
                assert_eq!(x, m.apply(t, p));
            }
        }
    }

    fn skew() -> CompoundMotion {
        CompoundMotion::new()
            .turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.7)
            .slide([0.1, -0.2, 0.3])
            .turn([0.0, 0.5, 0.5], [0.94, 0.24, 0.24], -1.3)
            .turn([-5.0, 1.0, 0.0], [0.0, 0.0, 1.0], 2.0)
    }

    /// The closed-form twist is the velocity field, its derivative the twist's, and the shared
    /// trait's defaults agree with this crate's own derivatives.
    #[test]
    fn rigid_motion_twist_and_derivatives() {
        use occt_motion::RigidMotion;
        let m = skew();
        for &t in &[-1.1, 0.0, 0.37, 2.5] {
            let (w, v) = m.twist(t);
            for y in [[0.0, 0.0, 0.0], [1.0, -2.0, 0.5], [-3.0, 4.0, 2.0]] {
                let vel = m.apply_d1(t, m.inverse(t, y)).1;
                assert!(close(vel, add(cross(w, y), v), 1e-13), "{vel:?}");
                let acc = m.apply_d2(t, m.inverse(t, y), false).2;
                assert!(close(acc, RigidMotion::point_d2(&m, y, t), 1e-12), "{acc:?}");
                assert!(close(RigidMotion::inverse_point(&m, y, t), m.inverse(t, y), 1e-15));
                let p = RigidMotion::pose(&m, t);
                assert!(close(p.apply(m.inverse(t, y)), y, 1e-13));
            }
            // fourth-order differences of the twist
            let h = 1e-3;
            let tw = |x: f64| m.twist_d1(x).0;
            let d4 = |k: usize| -> V3 {
                let pick = |x: f64| if k == 0 { tw(x).0 } else { tw(x).1 };
                let mut out = [0.0; 3];
                for (i, o) in out.iter_mut().enumerate() {
                    *o = (-pick(t + 2.0 * h)[i] + 8.0 * pick(t + h)[i] - 8.0 * pick(t - h)[i] + pick(t - 2.0 * h)[i]) / (12.0 * h);
                }
                out
            };
            let (_, (dw, dv)) = m.twist_d1(t);
            assert!(close(dw, d4(0), 1e-9), "{dw:?} vs {:?} at {t}", d4(0));
            assert!(close(dv, d4(1), 1e-9), "{dv:?} vs {:?} at {t}", d4(1));
        }
    }

    /// Which compound motions are steady: as `occt_motion` classifies them.
    #[test]
    fn rigid_motion_steady_forms() {
        use occt_motion::{RigidMotion, Steady};
        let z = [0.0, 0.0, 1.0];
        let one = CompoundMotion::new().turn([1.0, 0.0, 0.0], z, 2.0);
        assert!(matches!(one.steady().map(|f| f.motion), Some(Steady::Turn { .. })));
        let slides = CompoundMotion::new().slide([1.0, 0.0, 0.0]).slide([0.0, 2.0, 0.0]);
        assert!(matches!(slides.steady().map(|f| f.motion), Some(Steady::Slide { .. })));
        let screw = CompoundMotion::new().turn([1.0, 0.0, 0.0], z, 1.0).slide([0.0, 0.0, 0.5]);
        assert!(matches!(screw.steady().map(|f| f.motion), Some(Steady::Screw { .. })));
        // opposite turns about parallel distinct lines: a translation round a circle, not steady
        let parallel = CompoundMotion::new().turn([0.0; 3], z, 1.0).turn([-50.0, 0.0, 0.0], z, -1.0);
        assert!(parallel.steady().is_none());
        assert!(skew().steady().is_none());
    }

    /// The speed bound holds for the pulled-back point of every world point and time.
    #[test]
    fn speed_bound_holds() {
        let m = CompoundMotion::new()
            .turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.7)
            .slide([0.1, -0.2, 0.3])
            .turn([0.0, 0.5, 0.5], [0.94, 0.24, 0.24], -1.3)
            .turn([-5.0, 1.0, 0.0], [0.0, 0.0, 1.0], 2.0);
        let tmax = 3.0;
        for i in 0..40 {
            let x = [(i as f64 * 0.37).sin() * 6.0, (i as f64 * 0.91).cos() * 4.0, i as f64 * 0.1 - 2.0];
            let bound = m.speed_bound(x, tmax);
            for k in 0..=60 {
                let t = -tmax + 2.0 * tmax * k as f64 / 60.0;
                let p = m.inverse(t, x);
                let v = norm(m.apply_d1(t, p).1);
                assert!(v <= bound * (1.0 + 1e-12), "speed {v} over the bound {bound} at x {x:?}, t {t}");
                let shared = occt_motion::RigidMotion::speed_bound(&m, x, -tmax, tmax).unwrap();
                assert!(shared <= bound && v <= shared * (1.0 + 1e-12), "speed {v} over the shared bound {shared}");
            }
        }
    }

    #[test]
    fn planar_and_return() {
        let m = CompoundMotion::new()
            .turn([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], -3.0)
            .turn([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0);
        assert!(m.is_planar([0.0, 0.0, 1.0]));
        assert!(m.returns(0.0, 2.0 * std::f64::consts::PI, 10.0));
        assert!(!m.returns(0.0, 1.0, 10.0));
    }
}
