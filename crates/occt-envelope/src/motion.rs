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
        // velocity is affine in x: read it at the origin and at three unit offsets
        let b0 = self.inverse(t, [0.0; 3]);
        let (_, v0) = self.apply_d1(t, b0);
        let mut cols = [[0.0; 3]; 3];
        for (i, c) in cols.iter_mut().enumerate() {
            let mut e = [0.0; 3];
            e[i] = 1.0;
            let b = self.inverse(t, e);
            let (_, v) = self.apply_d1(t, b);
            *c = sub(v, v0);
        }
        // skew matrix W with W e_i = cols[i]; omega = (W32, W13, W21)
        let omega = [cols[1][2], cols[2][0], cols[0][1]];
        (omega, v0)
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
