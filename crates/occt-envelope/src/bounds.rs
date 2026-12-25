//! Bounds instead of samples: a function's range over a stretch, rounded outward, and with it the
//! proof that it keeps its sign there, or that its zeros are the ones listed.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// All the numbers from `lo` to `hi`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Span {
    pub lo: f64,
    pub hi: f64,
}

/// Everything: what is known where a division or a root has no bound.
const ANY: Span = Span {
    lo: f64::NEG_INFINITY,
    hi: f64::INFINITY,
};

impl Span {
    pub fn new(a: f64, b: f64) -> Span {
        Span {
            lo: a.min(b),
            hi: a.max(b),
        }
    }

    /// The span of some correctly rounded results, one step out each way.
    fn round(v: &[f64]) -> Span {
        if v.iter().any(|x| x.is_nan()) {
            return ANY;
        }
        Span {
            lo: v.iter().copied().fold(f64::INFINITY, f64::min).next_down(),
            hi: v
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max)
                .next_up(),
        }
    }

    fn mid(self) -> f64 {
        0.5 * (self.lo + self.hi)
    }

    pub fn has(self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }

    pub fn square(self) -> Span {
        let (a, b) = (self.lo * self.lo, self.hi * self.hi);
        let s = Span::round(&[a, b]);
        Span {
            lo: if self.has(0.0) { 0.0 } else { s.lo.max(0.0) },
            hi: s.hi,
        }
    }

    /// The root, of the part that has one; everything if none has.
    pub fn sqrt(self) -> Span {
        if self.hi < 0.0 {
            return ANY;
        }
        let s = Span::round(&[self.lo.max(0.0).sqrt(), self.hi.sqrt()]);
        Span {
            lo: s.lo.max(0.0),
            hi: s.hi,
        }
    }

    /// `(sin, cos)`, by their slopes about the middle.
    pub fn sin_cos(self) -> (Span, Span) {
        let m = self.mid();
        let w = (self.hi - m).max(m - self.lo).next_up();
        let (s, c) = m.sin_cos();
        // the library's own error is under an ulp of a number under 1
        let e = 4.0 * f64::EPSILON;
        let about = |v: f64, slope: f64| {
            let d = (slope.abs() + e) * w + 0.5 * w * w + e;
            Span {
                lo: (v - 1.0001 * d).max(-1.0),
                hi: (v + 1.0001 * d).min(1.0),
            }
        };
        if !w.is_finite() {
            return (Span::new(-1.0, 1.0), Span::new(-1.0, 1.0));
        }
        (about(s, c), about(c, s))
    }
}

impl From<f64> for Span {
    fn from(x: f64) -> Span {
        Span { lo: x, hi: x }
    }
}

impl Add for Span {
    type Output = Span;
    fn add(self, o: Span) -> Span {
        Span::round(&[self.lo + o.lo, self.hi + o.hi])
    }
}

impl Neg for Span {
    type Output = Span;
    fn neg(self) -> Span {
        Span {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
}

impl Sub for Span {
    type Output = Span;
    fn sub(self, o: Span) -> Span {
        self + -o
    }
}

impl Mul for Span {
    type Output = Span;
    fn mul(self, o: Span) -> Span {
        Span::round(&[
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        ])
    }
}

impl Div for Span {
    type Output = Span;
    fn div(self, o: Span) -> Span {
        if o.has(0.0) {
            return ANY;
        }
        Span::round(&[
            self.lo / o.lo,
            self.lo / o.hi,
            self.hi / o.lo,
            self.hi / o.hi,
        ])
    }
}

/// A value and its slope along one parameter, over a stretch of it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Jet {
    pub v: Span,
    pub d: Span,
}

impl Jet {
    /// The parameter itself, from `a` to `b`.
    pub fn along(a: f64, b: f64) -> Jet {
        Jet {
            v: Span::new(a, b),
            d: 1.0.into(),
        }
    }

    pub fn square(self) -> Jet {
        Jet {
            v: self.v.square(),
            d: Span::from(2.0) * self.v * self.d,
        }
    }

    pub fn sqrt(self) -> Jet {
        let v = self.v.sqrt();
        Jet {
            v,
            d: self.d / (v + v),
        }
    }

    pub fn sin_cos(self) -> (Jet, Jet) {
        let (s, c) = self.v.sin_cos();
        (
            Jet {
                v: s,
                d: c * self.d,
            },
            Jet {
                v: c,
                d: -(s * self.d),
            },
        )
    }
}

impl From<Span> for Jet {
    fn from(v: Span) -> Jet {
        Jet { v, d: 0.0.into() }
    }
}

impl From<f64> for Jet {
    fn from(x: f64) -> Jet {
        Jet {
            v: x.into(),
            d: 0.0.into(),
        }
    }
}

impl Add for Jet {
    type Output = Jet;
    fn add(self, o: Jet) -> Jet {
        Jet {
            v: self.v + o.v,
            d: self.d + o.d,
        }
    }
}

impl Neg for Jet {
    type Output = Jet;
    fn neg(self) -> Jet {
        Jet {
            v: -self.v,
            d: -self.d,
        }
    }
}

impl Sub for Jet {
    type Output = Jet;
    fn sub(self, o: Jet) -> Jet {
        self + -o
    }
}

impl Mul for Jet {
    type Output = Jet;
    fn mul(self, o: Jet) -> Jet {
        Jet {
            v: self.v * o.v,
            d: self.d * o.v + self.v * o.d,
        }
    }
}

impl Div for Jet {
    type Output = Jet;
    fn div(self, o: Jet) -> Jet {
        let v = self.v / o.v;
        Jet {
            v,
            d: (self.d - v * o.d) / o.v,
        }
    }
}

/// Stretches of `[a, b]` with one zero of `f` each, in order, and none outside them. `None` where
/// that cannot be told: a zero at an end of `[a, b]`, or one where the slope is zero as well.
pub(crate) fn zeros(f: &dyn Fn(Jet) -> Jet, a: f64, b: f64) -> Option<Vec<[f64; 2]>> {
    let sign = |x: f64| {
        let v = f(x.into()).v;
        (!v.has(0.0)).then_some(v.lo > 0.0)
    };
    let mut out = Vec::new();
    let mut left = vec![[a, b]];
    let mut steps = 0;
    while let Some([p, q]) = left.pop() {
        steps += 1;
        let over = f(Jet::along(p, q));
        if !over.v.has(0.0) {
            continue;
        }
        if !over.d.has(0.0) {
            if let (Some(s), Some(e)) = (sign(p), sign(q)) {
                if s != e {
                    out.push([p, q]);
                }
                continue;
            }
        }
        // (off the middle, where a zero is likelier by symmetry)
        let c = p + 0.4921875 * (q - p);
        if steps > 100_000 || q - p <= 1e-12 * (b - a) {
            return None;
        }
        left.push([c, q]);
        left.push([p, c]);
    }
    Some(out)
}

/// Whether `f` is above zero all over `[x0, x1] × [y0, y1]`; `false` where that cannot be told.
pub(crate) fn above_zero(f: &dyn Fn(Span, Span) -> Span, x: [f64; 2], y: [f64; 2]) -> bool {
    let mut left = vec![(x, y, 0)];
    let mut steps = 0;
    while let Some((p, q, depth)) = left.pop() {
        steps += 1;
        if f(Span::new(p[0], p[1]), Span::new(q[0], q[1])).lo > 0.0 {
            continue;
        }
        let c = [0.5 * (p[0] + p[1]), 0.5 * (q[0] + q[1])];
        if steps > 1_000_000 || depth > 60 || f(c[0].into(), c[1].into()).hi <= 0.0 {
            return false;
        }
        // the side that is wider for its range
        if (p[1] - p[0]) * (y[1] - y[0]).abs() >= (q[1] - q[0]) * (x[1] - x[0]).abs() {
            left.push(([p[0], c[0]], q, depth + 1));
            left.push(([c[0], p[1]], q, depth + 1));
        } else {
            left.push((p, [q[0], c[1]], depth + 1));
            left.push((p, [c[1], q[1]], depth + 1));
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Values at points of a stretch lie in the range over the stretch, their slopes too.
    #[test]
    fn ranges_hold_their_points() {
        let f = |x: Jet| {
            let (s, c) = (x * x).sin_cos();
            (s + Jet::from(2.5)).sqrt() / (c * x + Jet::from(4.0)) - x * Jet::from(0.3)
        };
        let g = |x: f64| ((x * x).sin() + 2.5).sqrt() / ((x * x).cos() * x + 4.0) - x * 0.3;
        for i in 0..400 {
            let (a, w) = (-2.0 + 0.01 * i as f64, 0.3 * ((i * 7) % 11) as f64 / 11.0);
            let r = f(Jet::along(a, a + w));
            for j in 0..=8 {
                let x = a + w * j as f64 / 8.0;
                assert!(r.v.has(g(x)), "{r:?} at {x}: {}", g(x));
                let slope = (g(x + 1e-6) - g(x - 1e-6)) / 2e-6;
                assert!(r.d.lo - 1e-8 < slope && slope < r.d.hi + 1e-8);
            }
        }
    }

    #[test]
    fn zeros_are_all_found_or_none_told() {
        // two zeros 2e-5 apart, between any thousand samples
        let near = |e: f64| {
            move |x: Jet| {
                let d = x - Jet::from(0.3712345);
                d * d - Jet::from(e)
            }
        };
        let z = zeros(&near(1e-10), 0.0, 1.0).unwrap();
        assert_eq!(z.len(), 2);
        assert!(z[0][1] <= z[1][0] && Span::new(z[0][0], z[0][1]).has(0.3712345 - 1e-5));
        assert_eq!(zeros(&near(-1e-10), 0.0, 1.0).unwrap().len(), 0);
        assert!(zeros(&near(0.0), 0.0, 1.0).is_none());
        assert!(zeros(&|x| x, 0.0, 1.0).is_none());
    }

    #[test]
    fn a_dip_between_samples_is_seen() {
        let bowl = |e: f64| {
            move |x: Span, y: Span| {
                (x - Span::from(0.3712345)).square() + (y - Span::from(0.61234)).square()
                    - Span::from(e)
            }
        };
        assert!(above_zero(&bowl(-1e-9), [0.0, 1.0], [0.0, 1.0]));
        assert!(!above_zero(&bowl(1e-9), [0.0, 1.0], [0.0, 1.0]));
    }
}
