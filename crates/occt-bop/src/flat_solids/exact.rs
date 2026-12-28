//! Planes, the points where three of them meet, and exact answers about which side of a plane a
//! point is on.
//!
//! A point is never rounded: it is the names of its three planes. Every question below is the sign
//! of a determinant of the planes' own numbers, worked out without any rounding, so all answers fit
//! together, however thin the space between two planes is.

use std::cmp::Ordering;

/// The plane `n · x = d`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Plane {
    pub n: [f64; 3],
    pub d: f64,
}

impl Plane {
    pub fn distance(&self, p: &[f64; 3]) -> f64 {
        dot(&self.n, p) - self.d
    }
}

/// The point on three planes: their numbers, smallest first.
pub(super) type Point = [u32; 3];

pub(super) fn point(a: u32, b: u32, c: u32) -> Point {
    let mut p = [a, b, c];
    p.sort_unstable();
    p
}

pub(super) fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(super) fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// A number as a sum of floating point numbers that do not overlap, the smallest first
/// (J. R. Shewchuk, "Adaptive Precision Floating-Point Arithmetic", 1997).
#[derive(Clone, Default)]
struct Sum(Vec<f64>);

impl Sum {
    fn add(&mut self, mut x: f64) {
        let mut out = Vec::with_capacity(self.0.len() + 1);
        for &e in &self.0 {
            let s = x + e;
            let b = s - x;
            let err = (x - (s - b)) + (e - b);
            if err != 0.0 {
                out.push(err);
            }
            x = s;
        }
        if x != 0.0 {
            out.push(x);
        }
        self.0 = out;
    }

    /// Adds `k` times `other`.
    fn add_scaled(&mut self, other: &Self, k: f64) {
        for &e in &other.0 {
            let p = e * k;
            self.add(e.mul_add(k, -p));
            self.add(p);
        }
    }

    fn sign(&self) -> i32 {
        self.0.last().map_or(0, |&x| if x > 0.0 { 1 } else { -1 })
    }

    fn value(&self) -> f64 {
        self.0.iter().sum()
    }
}

fn exact_det3(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3]) -> Sum {
    let mut out = Sum::default();
    for (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
        let mut minor = Sum::default();
        minor.add_scaled(&Sum(vec![b[j]]), c[k]);
        minor.add_scaled(&Sum(vec![b[k]]), -c[j]);
        out.add_scaled(&minor, a[i]);
    }
    out
}

/// How far, as a part of the sum of the sizes of its terms, a determinant worked out with rounding
/// can be off. The true bound is smaller.
const ROUNDING: f64 = 1e-14;

fn det3_sign(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3]) -> i32 {
    let (mut det, mut size) = (0.0, 0.0);
    for (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
        let (p, q) = (b[j] * c[k], b[k] * c[j]);
        det += a[i] * (p - q);
        size += a[i].abs() * (p.abs() + q.abs());
    }
    if det.abs() > ROUNDING * size {
        return if det > 0.0 { 1 } else { -1 };
    }
    exact_det3(a, b, c).sign()
}

/// The planes of a job, by number.
#[derive(Default)]
pub(super) struct Planes(pub Vec<Plane>);

impl Planes {
    pub fn at(&self, i: u32) -> &Plane {
        &self.0[i as usize]
    }

    /// The sign of `a · (b × c)` of the normals.
    pub fn turn(&self, a: u32, b: u32, c: u32) -> i32 {
        det3_sign(&self.at(a).n, &self.at(b).n, &self.at(c).n)
    }

    /// Which side of a plane a point is on: 1 where its normal points to, -1 behind, 0 on it.
    pub fn side(&self, p: Point, plane: u32) -> i32 {
        if p.contains(&plane) {
            return 0;
        }
        let rows = [self.at(p[0]), self.at(p[1]), self.at(p[2]), self.at(plane)];
        let (mut det, mut size) = (0.0, 0.0);
        for (i, [a, b, c]) in MINORS.into_iter().enumerate() {
            let (a, b, c) = (&rows[a].n, &rows[b].n, &rows[c].n);
            let d = rows[i].d * if i % 2 == 0 { -1.0 } else { 1.0 };
            for (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
                let (p, q) = (b[j] * c[k], b[k] * c[j]);
                det += d * a[i] * (p - q);
                size += (d * a[i]).abs() * (p.abs() + q.abs());
            }
        }
        let sign = if det.abs() > 2.0 * ROUNDING * size {
            if det > 0.0 { 1 } else { -1 }
        } else {
            exact_det4(&rows, |r| r.d).sign()
        };
        -sign * self.turn(p[0], p[1], p[2])
    }

    /// Which of two points comes first on the line of the planes `a` and `b`, along the cross
    /// product of their normals, the smaller number's first.
    pub fn order(&self, a: u32, b: u32, p: Point, q: Point) -> Ordering {
        if p == q {
            return Ordering::Equal;
        }
        let (a, b) = (a.min(b), a.max(b));
        let third = q.into_iter().find(|&x| x != a && x != b).unwrap_or(a);
        (self.side(p, third) * self.turn(a, b, third)).cmp(&0)
    }

    /// Where a point is, rounded once.
    pub fn place(&self, p: Point) -> [f64; 3] {
        let [a, b, c] = p.map(|i| self.at(i));
        let whole = exact_det3(&a.n, &b.n, &c.n).value();
        [0, 1, 2].map(|k| {
            let put = |p: &Plane| {
                let mut row = p.n;
                row[k] = p.d;
                row
            };
            exact_det3(&put(a), &put(b), &put(c)).value() / whole
        })
    }
}

/// The three rows that are left when row `i` is taken out.
const MINORS: [[usize; 3]; 4] = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]];

fn exact_det4(rows: &[&Plane; 4], last: impl Fn(&Plane) -> f64) -> Sum {
    let mut out = Sum::default();
    for (i, [a, b, c]) in MINORS.into_iter().enumerate() {
        let sign = if i % 2 == 0 { -1.0 } else { 1.0 };
        out.add_scaled(&exact_det3(&rows[a].n, &rows[b].n, &rows[c].n), sign * last(rows[i]));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn planes(list: &[([f64; 3], f64)]) -> Planes {
        Planes(list.iter().map(|&(n, d)| Plane { n, d }).collect())
    }

    #[test]
    fn a_point_a_rounding_error_from_a_plane_is_on_its_side() {
        let up = 1.0 + f64::EPSILON;
        let p = planes(&[
            ([1.0, 0.0, 0.0], 3.0),
            ([0.0, 1.0, 0.0], 5.0),
            ([0.0, 0.0, 1.0], up),
            ([0.0, 0.0, 1.0], 1.0),
            ([0.0, 0.0, -1.0], -1.0),
            ([1.0, 1.0, 1.0], 9.0),
        ]);
        let corner = point(2, 0, 1);
        assert_eq!(p.side(corner, 3), 1);
        assert_eq!(p.side(corner, 4), -1);
        assert_eq!(p.side(corner, 5), 1);
        assert_eq!(p.side(point(0, 1, 3), 5), 0);
        assert_eq!(p.place(corner), [3.0, 5.0, up]);
    }

    #[test]
    fn points_on_a_line_have_an_order() {
        let p = planes(&[
            ([0.0, 0.0, 1.0], 0.0),
            ([0.0, 1.0, 0.0], 0.0),
            ([1.0, 0.0, 0.0], 1.0),
            ([-1.0, 0.0, 1e-9], -2.0),
        ]);
        // z × y points to -x.
        assert_eq!(p.order(0, 1, point(0, 1, 2), point(0, 1, 3)), Ordering::Greater);
        assert_eq!(p.order(1, 0, point(0, 1, 3), point(0, 1, 2)), Ordering::Less);
        assert_eq!(p.order(0, 1, point(0, 1, 2), point(2, 1, 0)), Ordering::Equal);
    }
}
