//! math_DirectPolynomialRoots (OCCT 8.0.2 `math_DirectPolynomialRoots.cxx`): real roots of polynomials of
//! degree <= 4 by closed forms (Ferrari, Cardano / trigonometric, stable quadratic) with Newton refinement.

use crate::error::{Error, Result};

const ZERO_THRESHOLD: f64 = 1.0e-30;
const MACHINE_EPSILON: f64 = f64::EPSILON;
const FLOATING_RADIX: f64 = 2.0;
const MAX_NEWTON_ITERATIONS: i32 = 10;
const OVERFLOW_LIMIT: f64 = 1.0e+80;
const REAL_SMALL: f64 = f64::MIN_POSITIVE;

#[inline]
fn inv_log_radix() -> f64 {
    1.0 / 2.0f64.ln()
}

#[inline]
fn evaluate(poly: &[f64], x: f64) -> f64 {
    let mut r = poly[0];
    for &c in &poly[1..] {
        r = r * x + c;
    }
    r
}

#[inline]
fn evaluate_with_derivative(poly: &[f64], x: f64) -> (f64, f64) {
    let mut v = poly[0] * x + poly[1];
    let mut d = poly[0];
    for &c in &poly[2..] {
        d = d * x + v;
        v = v * x + c;
    }
    (v, d)
}

fn refine_root(poly: &[f64], guess: f64) -> f64 {
    let mut value = 0.0;
    let mut sol = guess;
    let initial = evaluate(poly, guess);
    for _ in 1..MAX_NEWTON_ITERATIONS {
        let (v, d) = evaluate_with_derivative(poly, sol);
        value = v;
        if d.abs() <= ZERO_THRESHOLD {
            break;
        }
        let delta = -value / d;
        if delta.abs() <= MACHINE_EPSILON * sol.abs() {
            break;
        }
        sol += delta;
    }
    if value.abs() <= initial.abs() {
        sol
    } else {
        guess
    }
}

/// Epsilon(x) of Standard_Real.hxx: distance to the next double away from zero.
#[inline]
pub fn epsilon(v: f64) -> f64 {
    if v >= 0.0 {
        next_after(v, f64::MAX) - v
    } else {
        v - next_after(v, -f64::MAX)
    }
}

/// std::nextafter for finite inputs.
#[inline]
pub(crate) fn next_after(x: f64, toward: f64) -> f64 {
    if x.is_nan() || toward.is_nan() {
        return f64::NAN;
    }
    if x == toward {
        return toward;
    }
    if x == 0.0 {
        let tiny = f64::from_bits(1);
        return if toward > 0.0 { tiny } else { -tiny };
    }
    let b = x.to_bits();
    let up = (toward > x) == (x > 0.0);
    f64::from_bits(if up { b + 1 } else { b - 1 })
}

fn base_exponent(v: f64) -> i32 {
    if v > 1.0 {
        (v.ln() * inv_log_radix()) as i32
    } else if v < -1.0 {
        (-(-v).ln() * inv_log_radix()) as i32
    } else {
        0
    }
}

#[derive(Default)]
struct Scaled {
    a: f64,
    b: f64,
    c: f64,
    d: f64,
    scale: f64,
}

impl Scaled {
    fn quartic(a: f64, b: f64, c: f64, d: f64, e: f64) -> Scaled {
        let exp = base_exponent(e) / 4;
        let sf = FLOATING_RADIX.powf(exp as f64);
        let sf2 = sf * sf;
        Scaled { a: a / sf, b: b / sf2, c: c / (sf2 * sf), d: d / (sf2 * sf2), scale: sf }
    }
    fn cubic(a: f64, b: f64, c: f64, d: f64) -> Scaled {
        let exp = base_exponent(d) / 3;
        let sf = FLOATING_RADIX.powf(exp as f64);
        let sf2 = sf * sf;
        Scaled { a: a / sf, b: b / sf2, c: c / (sf2 * sf), d, scale: sf }
    }
}

fn special_discriminant(beta: f64, gamma: f64, del: f64, a1: f64) -> f64 {
    let sigma = beta * gamma / 3.0 - 2.0 * beta * beta * beta / 27.0;
    let psi = gamma * gamma * (4.0 * gamma - beta * beta) / 27.0;
    let d1 = if sigma >= 0.0 { sigma + 2.0 * (-a1).sqrt() } else { sigma - 2.0 * (-a1).sqrt() };
    let d2 = psi / d1;
    if (del - d1).abs() >= 18.0 * MACHINE_EPSILON * (del.abs() + d1.abs())
        && (del - d2).abs() >= 24.0 * MACHINE_EPSILON * (del.abs() + d2.abs())
    {
        return (del - d1) * (del - d2) / 4.0;
    }
    0.0
}

fn cubic_three_real(beta: f64, gamma: f64, del: f64, p: f64, q: f64, discr: f64, r: &mut [f64; 4]) {
    if beta == 0.0 && q == 0.0 {
        r[0] = (-p).sqrt();
        r[1] = -r[0];
        r[2] = 0.0;
    } else {
        let sb = if beta >= 0.0 { 1.0 } else { -1.0 };
        let omega = (0.5 * q / (-discr).sqrt()).atan();
        let sp3 = (-p / 3.0).sqrt();
        let y1 = -2.0 * sb * sp3 * occt_libm::cos(std::f64::consts::PI / 6.0 - sb * omega / 3.0);
        r[0] = -beta / 3.0 + y1;
        if beta * q <= 0.0 {
            r[1] = -beta / 3.0 + 2.0 * sp3 * occt_libm::sin(omega / 3.0);
        } else {
            let dbg = del - beta * gamma;
            let sdbg = if dbg >= 0.0 { 1.0 } else { -1.0 };
            let den1 = 8.0 * beta * beta / 9.0 - 4.0 * beta * y1 / 3.0 - 2.0 * q / y1;
            let den2 = 2.0 * y1 * y1 - q / y1;
            r[1] = dbg / den1 + sdbg * (-27.0 * discr).sqrt() / den2;
        }
        r[2] = -del / (r[0] * r[1]);
    }
}

fn cubic_one_real(beta: f64, del: f64, p: f64, q: f64, discr: f64, r: &mut [f64; 4]) {
    let mut u = discr.sqrt() + (q / 2.0).abs();
    u = if u >= 0.0 { u.powf(1.0 / 3.0) } else { -(u.abs().powf(1.0 / 3.0)) };
    let h = if p >= 0.0 { u * u + p / 3.0 + (p / u) * (p / u) / 9.0 } else { u * q.abs() / (u * u - p / 3.0) };
    if beta * q >= 0.0 {
        if h.abs() <= REAL_SMALL && q.abs() <= REAL_SMALL {
            r[0] = -beta / 3.0 - u + p / (3.0 * u);
        } else {
            r[0] = -beta / 3.0 - q / h;
        }
    } else {
        r[0] = -del / (beta * beta / 9.0 + h - beta * q / (3.0 * h));
    }
}

fn cubic_multiple(beta: f64, gamma: f64, del: f64, p: f64, q: f64, r: &mut [f64; 4], nb: &mut i32) {
    *nb = 3;
    let sq = if q >= 0.0 { 1.0 } else { -1.0 };
    let sp3 = (-p / 3.0).sqrt();
    if beta * q <= 0.0 {
        r[0] = -beta / 3.0 + sq * sp3;
        r[1] = r[0];
        if beta * q == 0.0 {
            r[2] = -beta / 3.0 - 2.0 * sq * sp3;
        } else {
            r[2] = -del / (r[0] * r[1]);
        }
    } else {
        r[0] = -gamma / (beta + 3.0 * sq * sp3);
        r[1] = r[0];
        r[2] = -beta / 3.0 - 2.0 * sq * sp3;
    }
}

fn should_reduce_quartic(a: f64, b: f64, c: f64, d: f64, e: f64) -> bool {
    if a.abs() <= ZERO_THRESHOLD {
        return true;
    }
    let mut m = ZERO_THRESHOLD;
    m = m.max(b.abs());
    m = m.max(c.abs());
    m = m.max(d.abs());
    m = m.max(e.abs());
    if m > ZERO_THRESHOLD {
        m = epsilon(100.0 * m);
    }
    if a.abs() <= m {
        let m1000 = 1000.0 * m;
        let mut with_a = false;
        for x in [b, c, d, e] {
            if x.abs() > ZERO_THRESHOLD && x.abs() <= m1000 {
                with_a = true;
            }
        }
        return !with_a;
    }
    false
}

/// math_DirectPolynomialRoots
#[derive(Clone, Copy, Debug)]
pub struct DirectPolynomialRoots {
    done: bool,
    infinite: bool,
    nb_sol: i32,
    roots: [f64; 4],
}

impl DirectPolynomialRoots {
    fn blank() -> Self {
        DirectPolynomialRoots { done: true, infinite: false, nb_sol: 0, roots: [0.0; 4] }
    }
    /// A x^4 + B x^3 + C x^2 + D x + E = 0
    pub fn quartic(a: f64, b: f64, c: f64, d: f64, e: f64) -> Self {
        let mut s = Self::blank();
        s.solve4(a, b, c, d, e);
        s
    }
    /// A x^3 + B x^2 + C x + D = 0
    pub fn cubic(a: f64, b: f64, c: f64, d: f64) -> Self {
        let mut s = Self::blank();
        s.solve3(a, b, c, d);
        s
    }
    /// A x^2 + B x + C = 0
    pub fn quadratic(a: f64, b: f64, c: f64) -> Self {
        let mut s = Self::blank();
        s.solve2(a, b, c);
        s
    }
    /// A x + B = 0
    pub fn linear(a: f64, b: f64) -> Self {
        let mut s = Self::blank();
        s.solve1(a, b);
        s
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn infinite_roots(&self) -> bool {
        self.infinite
    }
    /// NbSolutions(). Like OCCT, meaningless when `infinite_roots()` (0 here).
    pub fn nb_solutions(&self) -> i32 {
        self.nb_sol
    }
    /// Value(i), 1-based; Standard_RangeError outside 1..=NbSolutions.
    pub fn value(&self, i: i32) -> Result<f64> {
        if i < 1 || i > self.nb_sol {
            return Err(Error::Range);
        }
        Ok(self.roots[(i - 1) as usize])
    }
    /// The roots found, in OCCT's order.
    pub fn roots(&self) -> &[f64] {
        &self.roots[..self.nb_sol.max(0) as usize]
    }

    fn solve4(&mut self, a: f64, b: f64, c: f64, d: f64, e: f64) {
        if should_reduce_quartic(a, b, c, d, e) {
            self.solve3(b, c, d, e);
            return;
        }
        let an = b / a;
        let bn = c / a;
        let cn = d / a;
        let dn = e / a;
        let sc = Scaled::quartic(an, bn, cn, dn, dn);
        // Ferrari's resolvent cubic
        let r3 = -sc.b;
        let s3 = sc.a * sc.c - 4.0 * sc.d;
        let t3 = sc.d * (4.0 * sc.b - sc.a * sc.a) - sc.c * sc.c;
        let cub = Self::cubic(1.0, r3, s3, t3);
        if !cub.done {
            self.done = false;
            return;
        }
        // OCCT reads Value(1) even when the cubic reports no root (it always has one in exact arithmetic).
        let mut y0 = cub.roots[0];
        for i in 2..=cub.nb_sol {
            if cub.roots[(i - 1) as usize] > y0 {
                y0 = cub.roots[(i - 1) as usize];
            }
        }
        // FactorQuarticViaFerrari
        let discr = sc.a * y0 * 0.5 - sc.c;
        let sdiscr = if discr >= 0.0 { 1.0 } else { -1.0 };
        let mut p0 = sc.a * sc.a * 0.25 - sc.b + y0;
        p0 = if p0 < 0.0 { 0.0 } else { p0.sqrt() };
        let mut q0 = y0 * y0 * 0.25 - sc.d;
        if q0.abs() < 10.0 * MACHINE_EPSILON {
            q0 = 0.0;
        } else {
            q0 = if q0 < 0.0 { 0.0 } else { q0.sqrt() };
        }
        let ademi = sc.a * 0.5;
        let ydemi = y0 * 0.5;
        let sq0 = sdiscr * q0;
        let mut p1 = ademi + p0;
        let mut q1 = ydemi + sq0;
        let mut p2 = ademi - p0;
        let mut q2 = ydemi - sq0;
        let eps = 100.0 * MACHINE_EPSILON;
        if p1.abs() <= eps {
            p1 = 0.0;
        }
        if p2.abs() <= eps {
            p2 = 0.0;
        }
        if q1.abs() <= eps {
            q1 = 0.0;
        }
        if q2.abs() <= eps {
            q2 = 0.0;
        }
        let qa = Self::quadratic(1.0, p1, q1);
        if !qa.done {
            self.done = false;
            return;
        }
        let qb = Self::quadratic(1.0, p2, q2);
        if !qb.done {
            self.done = false;
            return;
        }
        self.nb_sol = qa.nb_sol + qb.nb_sol;
        let mut k = 0;
        for i in 0..qa.nb_sol as usize {
            self.roots[k] = qa.roots[i];
            k += 1;
        }
        for i in 0..qb.nb_sol as usize {
            self.roots[k] = qb.roots[i];
            k += 1;
        }
        let poly = [a, b, c, d, e];
        for i in 0..self.nb_sol as usize {
            self.roots[i] *= sc.scale;
            self.roots[i] = refine_root(&poly, self.roots[i]);
        }
    }

    fn solve3(&mut self, a: f64, b: f64, c: f64, d: f64) {
        if a.abs() <= ZERO_THRESHOLD {
            self.solve2(b, c, d);
            return;
        }
        let beta = b / a;
        let gamma = c / a;
        let del = d / a;
        let sc = Scaled::cubic(beta, gamma, del, del);
        let p1 = sc.b;
        let p2 = -(sc.a * sc.a) / 3.0;
        let mut p = p1 + p2;
        let ep = 5.0 * MACHINE_EPSILON * (p1.abs() + p2.abs());
        if p.abs() <= ep {
            p = 0.0;
        }
        let q1 = sc.c;
        let q2 = -sc.a * sc.b / 3.0;
        let q3 = 2.0 * (sc.a * sc.a * sc.a) / 27.0;
        let mut q = q1 + q2 + q3;
        let eq = 10.0 * MACHINE_EPSILON * (q1.abs() + q2.abs() + q3.abs());
        if q.abs() <= eq {
            q = 0.0;
        }
        if p.abs() > OVERFLOW_LIMIT {
            self.done = false;
            return;
        }
        let a1 = (p * p * p) / 27.0;
        let a2 = (q * q) / 4.0;
        let mut discr = a1 + a2;
        if p < 0.0 {
            discr = special_discriminant(sc.a, sc.b, sc.c, a1);
        }
        if discr < 0.0 {
            self.nb_sol = 3;
            cubic_three_real(sc.a, sc.b, sc.c, p, q, discr, &mut self.roots);
        } else if discr > 0.0 {
            self.nb_sol = 1;
            cubic_one_real(sc.a, sc.c, p, q, discr, &mut self.roots);
        } else {
            cubic_multiple(sc.a, sc.b, sc.c, p, q, &mut self.roots, &mut self.nb_sol);
        }
        let poly = [a, b, c, d];
        for i in 0..self.nb_sol as usize {
            self.roots[i] *= sc.scale;
            self.roots[i] = refine_root(&poly, self.roots[i]);
        }
    }

    fn solve2(&mut self, a: f64, b: f64, c: f64) {
        if a.abs() <= ZERO_THRESHOLD {
            self.solve1(b, c);
            return;
        }
        let p = b / a;
        let q = c / a;
        let eps_d = 3.0 * MACHINE_EPSILON * (p * p + (4.0 * q).abs());
        let mut disc = p * p - 4.0 * q;
        if disc.abs() <= eps_d {
            disc = 0.0;
        }
        let poly = [1.0, p, q];
        if disc < 0.0 {
            self.nb_sol = 0;
        } else if disc == 0.0 {
            self.nb_sol = 2;
            self.roots[0] = -0.5 * p;
            self.roots[0] = refine_root(&poly, self.roots[0]);
            self.roots[1] = self.roots[0];
        } else {
            self.nb_sol = 2;
            if p > 0.0 {
                self.roots[0] = -(p + disc.sqrt()) / 2.0;
            } else {
                self.roots[0] = -(p - disc.sqrt()) / 2.0;
            }
            self.roots[0] = refine_root(&poly, self.roots[0]);
            self.roots[1] = q / self.roots[0];
            self.roots[1] = refine_root(&poly, self.roots[1]);
        }
    }

    fn solve1(&mut self, a: f64, b: f64) {
        if a.abs() <= ZERO_THRESHOLD {
            if b.abs() <= ZERO_THRESHOLD {
                self.infinite = true;
                return;
            }
            self.nb_sol = 0;
            return;
        }
        self.nb_sol = 1;
        self.roots[0] = -b / a;
    }
}
