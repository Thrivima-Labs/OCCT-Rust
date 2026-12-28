//! A section curve brought back onto both of its surfaces.
//!
//! The walk's approximation fits one smooth curve through points a step apart. Where a spline
//! surface is only once or twice differentiable across a knot line, the true section is no
//! smoother there, and the fit runs past the knot by some 1e-5: within the tolerance it reports,
//! but the edge is then in the wrong place by that much. Here the curve is laid again through
//! points solved on both surfaces, with a node exactly where it crosses such a knot line, and
//! more nodes until it lies on both surfaces between them too. The pieces are quintics that take
//! the section's direction and curvature at every node from the surfaces, and run at unit speed:
//! some ten nodes do for a section the size of a part. What follows (the crossings of the edges,
//! the checks, the volume) costs by the knot, or by its square.

use std::sync::Arc;

use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{BSplineCurve, Curve, GeomAdaptorSurface, GeomCurve, HCurve, Shape};
use occt_gp::{Pnt, Pnt2d, Vec3};

use crate::curve::Curve3d;
use crate::error::Result;

/// A curve that misses a surface by no more than this is left as it is.
const GOOD_ENOUGH: f64 = 5.0e-7;
/// How closely the new curve follows both surfaces between its nodes.
const TARGET: f64 = 1.0e-8;
/// How closely it follows their crossing beside a place where they touch.
const BESIDE_A_TOUCH: f64 = 5.0e-8;
const MAX_NODES: usize = 1200;
/// No two nodes are closer than this.
const SHORTEST: f64 = 1.0e-6;
/// How far beside a break a surface's second derivatives are taken.
const BESIDE: f64 = 1.0e-7;
/// Below this sine of the angle between the surfaces their section is not well defined.
const MIN_SINE: f64 = 1.0e-5;
/// Beside a point where they touch it is well enough defined from here on.
const CERTAIN: f64 = 3.0e-4;
/// Where the surfaces meet at a smaller sine than this, a curve close to both can be far from
/// their section.
const SHALLOW: f64 = 0.05;
/// The farthest the true section is looked for.
const FARTHEST: f64 = 1.0e-3;

type Uv4 = [f64; 4];
/// A place in space and the four parameters of the surfaces there.
type Row = [f64; 7];

/// What fixes the place of a solved point along the section.
#[derive(Clone, Copy)]
enum Along {
    /// The plane through a point, across a direction.
    Plane(Pnt, Vec3),
    /// One of the four surface parameters has this value.
    Coordinate(usize, f64),
}

/// A point of the section, with its derivatives by arc length.
#[derive(Clone, Copy)]
struct Node {
    at: Row,
    d: Row,
    /// The second derivative before the point and after it: not the same on a knot line across
    /// which a surface is only once differentiable.
    dd: [Row; 2],
    on_a_break: bool,
    /// The surfaces touch here: the second derivatives are taken from the piece next to it.
    touching: bool,
}

struct Section<'a> {
    hs: [&'a GeomAdaptorSurface; 2],
    curve: &'a HCurve,
    pc: [&'a HCurve2d; 2],
    /// How far the old curve may be from the true one.
    reach: f64,
}

/// Where a point of the section is looked for, and which way it runs there.
#[derive(Clone, Copy)]
struct Guess {
    p: Pnt,
    d: Vec3,
    uv: Uv4,
    /// How far from here the section may be.
    reach: f64,
}

fn row(v: &Vec3, uv: &Uv4) -> Row {
    [v.x(), v.y(), v.z(), uv[0], uv[1], uv[2], uv[3]]
}

fn uv_of(r: &Row) -> Uv4 {
    [r[3], r[4], r[5], r[6]]
}

fn mix<const N: usize>(terms: [(f64, &Row); N]) -> Row {
    std::array::from_fn(|k| terms.iter().map(|(w, r)| w * r[k]).sum())
}

impl Node {
    fn place(&self) -> Pnt {
        Pnt::new(self.at[0], self.at[1], self.at[2])
    }
    fn dir(&self) -> Vec3 {
        Vec3::new(self.d[0], self.d[1], self.d[2])
    }
    fn uv(&self) -> Uv4 {
        uv_of(&self.at)
    }
    /// The same point, passed the other way.
    fn turned(&self) -> Node {
        Node { d: self.d.map(|x| -x), dd: [self.dd[1], self.dd[0]], ..*self }
    }
    fn chord(&self, o: &Node) -> Vec3 {
        Vec3::from_points(&self.place(), &o.place())
    }
    /// The polar form of the parabola with the node's derivatives, on `side`, at the parameters
    /// `x` and `y` from it: the poles of the quintics are its values.
    fn blossom(&self, side: usize, x: f64, y: f64) -> Row {
        mix([(1.0, &self.at), ((x + y) / 5.0, &self.d), (x * y / 20.0, &self.dd[side])])
    }
}

fn solve4(mut a: [[f64; 5]; 4]) -> Option<Uv4> {
    for col in 0..4 {
        let piv = (col..4).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        if a[piv][col].abs() < 1.0e-14 {
            return None;
        }
        a.swap(col, piv);
        for row in col + 1..4 {
            let f = a[row][col] / a[col][col];
            for c in col..5 {
                a[row][c] -= f * a[col][c];
            }
        }
    }
    let mut x = [0.0; 4];
    for row in (0..4).rev() {
        let s: f64 = (row + 1..4).map(|c| a[row][c] * x[c]).sum();
        x[row] = (a[row][4] - s) / a[row][row];
    }
    Some(x)
}

/// What a surface has at a point of the section.
struct Local {
    d1u: Vec3,
    d1v: Vec3,
    normal: Vec3,
}

fn local(hs: [&GeomAdaptorSurface; 2], uv: &Uv4) -> Option<[Local; 2]> {
    let one = |i: usize| -> Option<Local> {
        let d = hs[i].d1(uv[2 * i], uv[2 * i + 1]).ok()?;
        Some(Local { d1u: d.d1u, d1v: d.d1v, normal: d.d1u.crossed(&d.d1v) })
    };
    Some([one(0)?, one(1)?])
}

impl Local {
    /// The rates of the parameters that give the tangent vector `w`.
    fn rates(&self, w: &Vec3) -> (f64, f64) {
        let (e, f, g) = (self.d1u.dot(&self.d1u), self.d1u.dot(&self.d1v), self.d1v.dot(&self.d1v));
        let det = e * g - f * f;
        let (x, y) = (self.d1u.dot(w), self.d1v.dot(w));
        ((g * x - f * y) / det, (e * y - f * x) / det)
    }
}

/// The point on both surfaces that `along` picks, from the parameters `x` nearby.
fn solve(hs: [&GeomAdaptorSurface; 2], mut x: Uv4, along: Along) -> Option<(Pnt, Uv4)> {
    let mut before = f64::INFINITY;
    for _ in 0..20 {
        let a = hs[0].d1(x[0], x[1]).ok()?;
        let b = hs[1].d1(x[2], x[3]).ok()?;
        let r = Vec3::from_points(&b.p, &a.p);
        let mut m = [
            [a.d1u.x(), a.d1v.x(), -b.d1u.x(), -b.d1v.x(), -r.x()],
            [a.d1u.y(), a.d1v.y(), -b.d1u.y(), -b.d1v.y(), -r.y()],
            [a.d1u.z(), a.d1v.z(), -b.d1u.z(), -b.d1v.z(), -r.z()],
            [0.0; 5],
        ];
        match along {
            Along::Plane(p, d) => {
                m[3] = [a.d1u.dot(&d), a.d1v.dot(&d), 0.0, 0.0, -Vec3::from_points(&p, &a.p).dot(&d)];
            }
            Along::Coordinate(k, value) => {
                m[3][k] = 1.0;
                m[3][4] = value - x[k];
            }
        }
        let dx = solve4(m)?;
        for k in 0..4 {
            x[k] += dx[k];
        }
        let step = (a.d1u.multiplied(dx[0]) + a.d1v.multiplied(dx[1])).magnitude()
            + (b.d1u.multiplied(dx[2]) + b.d1v.multiplied(dx[3])).magnitude();
        // The smaller the angle between the surfaces, the less sure the last digits.
        let stalled = step < 1.0e-9 && step > 0.5 * before;
        before = step;
        if stalled || step < 1.0e-12 * (1.0 + a.p.xyz().modulus()) {
            if let Along::Coordinate(k, value) = along {
                x[k] = value;
            }
            let (p, q) = (hs[0].value(x[0], x[1]).ok()?, hs[1].value(x[2], x[3]).ok()?);
            return (p.distance(&q) < 1.0e-10 * (1.0 + p.xyz().modulus()))
                .then(|| (Pnt::from_xyz((p.xyz() + q.xyz()).multiplied(0.5)), x));
        }
    }
    None
}

impl Section<'_> {
    fn uv(&self, t: f64) -> Option<Uv4> {
        let (a, b) = (self.pc[0].value(t).ok()?, self.pc[1].value(t).ok()?);
        Some([a.x(), a.y(), b.x(), b.y()])
    }

    fn local(&self, uv: &Uv4) -> Option<[Local; 2]> {
        local(self.hs, uv)
    }

    fn solve(&self, x: Uv4, along: Along) -> Option<(Pnt, Uv4)> {
        solve(self.hs, x, along)
    }

    /// The old curve at `t`.
    fn old(&self, t: f64) -> Option<Guess> {
        let c = self.curve.d1(t).ok()?;
        Some(Guess { p: c.p, d: c.d1, uv: self.uv(t)?, reach: self.reach })
    }

    /// The true section beside `at`.
    fn node(&self, along: Option<Along>, at: &Guess) -> Option<Node> {
        let speed = at.d.magnitude();
        if speed < 1.0e-9 {
            return None;
        }
        let on_a_break = matches!(along, Some(Along::Coordinate(..)));
        let along = along.unwrap_or(Along::Plane(at.p, at.d.divided(speed)));
        let (p, uv) = self.solve(at.uv, along)?;
        if p.distance(&at.p) > at.reach {
            return None;
        }
        let sides = self.local(&uv)?;
        let dir = sides[0].normal.crossed(&sides[1].normal);
        let size = dir.magnitude();
        if size <= MIN_SINE * sides[0].normal.magnitude() * sides[1].normal.magnitude() {
            return None;
        }
        let dir = dir.divided(size.copysign(dir.dot(&at.d)));
        let ((u1, v1), (u2, v2)) = (sides[0].rates(&dir), sides[1].rates(&dir));
        let duv = [u1, v1, u2, v2];
        let dd = if on_a_break {
            [self.bend(&uv, &sides, &dir, &duv, -BESIDE)?, self.bend(&uv, &sides, &dir, &duv, BESIDE)?]
        } else {
            [self.bend(&uv, &sides, &dir, &duv, 0.0)?; 2]
        };
        Some(Node { at: row(&Vec3::from_xyz(p.xyz()), &uv), d: row(&dir, &duv), dd, on_a_break, touching: false })
    }

    /// The section's second derivative at `uv`, with the surfaces' own taken `beside` it.
    fn bend(&self, uv: &Uv4, sides: &[Local; 2], dir: &Vec3, duv: &Uv4, beside: f64) -> Option<Row> {
        // On each surface S the second derivative is Su u'' + Sv v'' and a part known from the
        // first derivatives; across the normal only that part counts.
        let mut known = [Vec3::new(0.0, 0.0, 0.0); 2];
        for i in 0..2 {
            let (du, dv) = (duv[2 * i], duv[2 * i + 1]);
            let d = self.hs[i].d2(uv[2 * i] + beside * du, uv[2 * i + 1] + beside * dv).ok()?;
            known[i] = d.d2u.multiplied(du * du) + d.d2uv.multiplied(2.0 * du * dv) + d.d2v.multiplied(dv * dv);
        }
        let [n0, n1] = [&sides[0].normal, &sides[1].normal];
        let det = n0.crossed(n1).dot(dir);
        let dd = (n1.crossed(dir).multiplied(known[0].dot(n0)) + dir.crossed(n0).multiplied(known[1].dot(n1)))
            .divided(det);
        let ((u1, v1), (u2, v2)) = (sides[0].rates(&(dd - known[0])), sides[1].rates(&(dd - known[1])));
        Some(row(&dd, &[u1, v1, u2, v2]))
    }

    /// The point of the true section nearest to the old curve's end at `t`. The end is where the walk
    /// met a border, so it is right even where the curve arrives there in a wrong direction.
    fn end(&self, t: f64) -> Option<Node> {
        let at = self.old(t)?;
        let sides = self.local(&at.uv)?;
        let dir = sides[0].normal.crossed(&sides[1].normal);
        let size = dir.magnitude();
        if size < 1.0e-14 {
            return None;
        }
        self.node(Some(Along::Plane(at.p, dir.divided(size))), &at)
    }

    /// The end of the old curve at `t` where the surfaces touch. Their normals give no direction there;
    /// the section leaves along one of the two ways in which the surfaces do not curve apart.
    fn touching_end(&self, t: f64) -> Option<Node> {
        let at = self.old(t)?;
        let sides = self.local(&at.uv)?;
        let (p, q) = (self.hs[0].value(at.uv[0], at.uv[1]).ok()?, self.hs[1].value(at.uv[2], at.uv[3]).ok()?);
        if p.distance(&q) > TARGET {
            return None;
        }
        let n = sides[0].normal.divided(sides[0].normal.magnitude());
        let x = sides[0].d1u.divided(sides[0].d1u.magnitude());
        let y = n.crossed(&x);
        // How fast the surfaces part along `w`.
        let part = |w: &Vec3| -> Option<f64> {
            let mut h = [0.0; 2];
            for i in 0..2 {
                let (du, dv) = sides[i].rates(w);
                let d = self.hs[i].d2(at.uv[2 * i], at.uv[2 * i + 1]).ok()?;
                h[i] = (d.d2u.multiplied(du * du) + d.d2uv.multiplied(2.0 * du * dv) + d.d2v.multiplied(dv * dv)).dot(&n);
            }
            Some(h[0] - h[1])
        };
        let (a, c) = (part(&x)?, part(&y)?);
        let b = 0.25 * (part(&(x + y))? - part(&(x - y))?);
        // a cos² + 2 b cos sin + c sin² = 0
        let (mean, half) = (0.5 * (a + c), (0.5 * (a - c)).hypot(b));
        if half <= 1.0e-9 || mean.abs() >= half {
            return None;
        }
        let (turn, open) = (b.atan2(0.5 * (a - c)), (-mean / half).acos());
        let dir = [0.5 * (turn + open), 0.5 * (turn - open)]
            .map(|f| x.multiplied(f.cos()) + y.multiplied(f.sin()))
            .into_iter()
            .max_by(|v, w| v.dot(&at.d).abs().total_cmp(&w.dot(&at.d).abs()))?;
        let dir = if dir.dot(&at.d) < 0.0 { dir.multiplied(-1.0) } else { dir };
        let ((u1, v1), (u2, v2)) = (sides[0].rates(&dir), sides[1].rates(&dir));
        let mid = Vec3::from_xyz((p.xyz() + q.xyz()).multiplied(0.5));
        let d = row(&dir, &[u1, v1, u2, v2]);
        Some(Node { at: row(&mid, &at.uv), d, dd: [[0.0; 7]; 2], on_a_break: false, touching: true })
    }

    /// The parameter values, for each of the four coordinates, where a surface is not smooth or ends.
    fn breaks(&self, range: &[(f64, f64); 4]) -> Option<[Vec<f64>; 4]> {
        let mut out: [Vec<f64>; 4] = Default::default();
        for (i, hs) in self.hs.iter().enumerate() {
            for (j, (values, period)) in [
                (hs.u_intervals(Shape::C3).ok()?, if hs.is_u_periodic() { hs.u_period().ok()? } else { 0.0 }),
                (hs.v_intervals(Shape::C3).ok()?, if hs.is_v_periodic() { hs.v_period().ok()? } else { 0.0 }),
            ]
            .into_iter()
            .enumerate()
            {
                let k = 2 * i + j;
                let (lo, hi) = range[k];
                let slack = 1.0e-3 * (hi - lo) + 1.0e-6;
                for v in values.into_iter().filter(|v| v.is_finite()) {
                    let shifts = if period > 0.0 {
                        (((lo - v) / period).floor() as i32)..=(((hi - v) / period).ceil() as i32)
                    } else {
                        0..=0
                    };
                    for s in shifts {
                        let v = v + f64::from(s) * period;
                        if v >= lo - slack && v <= hi + slack {
                            out[k].push(v);
                        }
                    }
                }
                out[k].sort_by(f64::total_cmp);
                out[k].dedup_by(|a, b| (*a - *b).abs() < 1.0e-12);
            }
        }
        Some(out)
    }

    /// A point about halfway between two nodes.
    fn halfway(&self, a: &Node, b: &Node) -> Option<Node> {
        self.node(None, &Piece::new(a, b).guess(0.5, self.reach)).or_else(|| {
            // Before a sharp bend, such as at the neck of a figure of eight, the quintic of a long
            // piece swings far out.
            let (at, d) = (mix([(0.5, &a.at), (0.5, &b.at)]), a.chord(b));
            let p = Pnt::new(at[0], at[1], at[2]);
            self.node(None, &Guess { p, d, uv: uv_of(&at), reach: self.reach.max(0.25 * d.magnitude()) })
        })
    }

    /// `n`, or the crossing with a break right beside it.
    fn on_a_break(&self, n: Node, breaks: &[Vec<f64>; 4]) -> Node {
        let uv = n.uv();
        for k in 0..4 {
            for &b in &breaks[k] {
                let gap = b - uv[k];
                // Only where the section runs across the line, not along it.
                if gap != 0.0 && gap.abs() < self.reach * n.d[3 + k].abs() {
                    let at = Guess { p: n.place(), d: n.dir(), uv, reach: self.reach };
                    if let Some(m) = self.node(Some(Along::Coordinate(k, b)), &at) {
                        return m;
                    }
                }
            }
        }
        n
    }

    /// The crossings with `breaks` between two nodes, in order.
    fn crossings(&self, a: &Node, b: &Node, breaks: &[Vec<f64>; 4], out: &mut Vec<Node>) -> Option<()> {
        let piece = Piece::new(a, b);
        let mut found: Vec<(f64, Node)> = Vec::new();
        for k in 0..4 {
            for &v in &breaks[k] {
                let (fa, fb) = (a.at[3 + k] - v, b.at[3 + k] - v);
                // (An end that lies on it does not cross it.)
                if fa * fb >= 0.0 || fa.abs().min(fb.abs()) <= 1.0e-12 * (1.0 + v.abs()) {
                    continue;
                }
                let (mut lo, mut hi) = (0.0, 1.0);
                for _ in 0..40 {
                    let mid = 0.5 * (lo + hi);
                    if (piece.at(mid)[3 + k] > v) == (fa > 0.0) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let s = 0.5 * (lo + hi);
                found.push((s, self.node(Some(Along::Coordinate(k, v)), &piece.guess(s, self.reach))?));
            }
        }
        found.sort_by(|x, y| x.0.total_cmp(&y.0));
        for (_, n) in found {
            // A corner of the knot grid is crossed once.
            let last = out.last().unwrap_or(a);
            if last.chord(&n).magnitude() > SHORTEST && n.chord(b).magnitude() > SHORTEST {
                out.push(n);
            }
        }
        Some(())
    }
}

/// The quintic between two nodes, for the place and all parameters.
struct Piece {
    poles: [Row; 6],
    length: f64,
}

/// Gives a node where the surfaces touch the second derivative that leaves the piece between the two a
/// quartic.
fn settle(a: &mut Node, b: &mut Node) {
    if a.touching == b.touching {
        return;
    }
    let mut h = a.chord(b).magnitude();
    for _ in 0..4 {
        let p = Piece::of_length(a, b, h).poles;
        if b.touching {
            let p3 = mix([(0.1, &p[0]), (-0.5, &p[1]), (1.0, &p[2]), (0.5, &p[4]), (-0.1, &p[5])]);
            b.dd = [mix([(20.0 / (h * h), &p3), (-20.0 / (h * h), &b.at), (8.0 / h, &b.d)]); 2];
        } else {
            let p2 = mix([(0.1, &p[5]), (-0.5, &p[4]), (1.0, &p[3]), (0.5, &p[1]), (-0.1, &p[0])]);
            a.dd = [mix([(20.0 / (h * h), &p2), (-20.0 / (h * h), &a.at), (-8.0 / h, &a.d)]); 2];
        }
        h = Piece::new(a, b).length;
    }
}

impl Piece {
    fn new(a: &Node, b: &Node) -> Piece {
        // At unit speed its span is its own length.
        let mut length = a.chord(b).magnitude();
        for _ in 0..4 {
            let piece = Piece::of_length(a, b, length);
            let mut next = 0.0;
            for (x, w) in GAUSS {
                let d = piece.velocity(0.5 * (1.0 + x));
                next += 0.5 * w * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            }
            let same = (next - length).abs() < 1.0e-12 * length;
            length = next;
            if same {
                break;
            }
        }
        Piece::of_length(a, b, length)
    }

    fn of_length(a: &Node, b: &Node, h: f64) -> Piece {
        Piece {
            poles: [
                a.at,
                a.blossom(1, 0.0, h),
                a.blossom(1, h, h),
                b.blossom(0, -h, -h),
                b.blossom(0, 0.0, -h),
                b.at,
            ],
            length: h,
        }
    }

    fn at(&self, s: f64) -> Row {
        bezier(&self.poles, s)
    }

    /// The derivative by the fraction `s`.
    fn velocity(&self, s: f64) -> Row {
        let d: [Row; 5] = std::array::from_fn(|i| mix([(5.0, &self.poles[i + 1]), (-5.0, &self.poles[i])]));
        bezier(&d, s)
    }

    fn guess(&self, s: f64, reach: f64) -> Guess {
        let (at, d) = (self.at(s), self.velocity(s));
        Guess {
            p: Pnt::new(at[0], at[1], at[2]),
            d: Vec3::new(d[0], d[1], d[2]),
            uv: uv_of(&at),
            reach: reach.max(0.25 * self.length),
        }
    }
}

/// Gauss's points and weights on [-1, 1].
const GAUSS: [(f64, f64); 5] = [
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

fn bezier<const N: usize>(poles: &[Row; N], s: f64) -> Row {
    let mut p = *poles;
    for n in (1..N).rev() {
        for i in 0..n {
            p[i] = mix([(1.0 - s, &p[i]), (s, &p[i + 1])]);
        }
    }
    p[0]
}

impl Section<'_> {
    /// How far the curve strays from the section where the surfaces cross at a shallow angle: there
    /// it can lie on both within the tolerance and still run far beside their crossing (the two
    /// halves of a hyperbola past a saddle then cut each other just before the point they share).
    fn strays(&self, old: &BSplineCurve) -> f64 {
        let mut far = 0.0f64;
        for w in old.knots().windows(2) {
            for s in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let t = w[0] + s * (w[1] - w[0]);
                let Some(uv) = self.uv(t) else { continue };
                if self.sine(&uv).is_none_or(|s| s >= SHALLOW || s <= MIN_SINE) {
                    continue;
                }
                if let (Some(n), Ok(p)) = (self.old(t).and_then(|at| self.node(None, &at)), self.curve.value(t)) {
                    far = far.max(n.place().distance(&p));
                }
            }
        }
        far
    }

    /// The sine of the angle between the surfaces.
    fn sine(&self, uv: &Uv4) -> Option<f64> {
        let a = self.hs[0].d1(uv[0], uv[1]).ok()?;
        let b = self.hs[1].d1(uv[2], uv[3]).ok()?;
        let (na, nb) = (a.d1u.crossed(&a.d1v), b.d1u.crossed(&b.d1v));
        let size = na.magnitude() * nb.magnitude();
        (size > 0.0).then(|| na.crossed(&nb).magnitude() / size)
    }
}

/// What becomes of a section curve.
pub(crate) enum Refined {
    /// It is good as it is.
    Good,
    /// It is laid again, on both surfaces.
    Laid(Curve3d),
    /// It is not good, but there is no better one: the surfaces nearly touch along it, or a point of
    /// it has no true section beside it.
    Lost,
}

/// Whether both surfaces are smooth everywhere, so that the walk's fit has no knot line to run past.
pub(crate) fn both_smooth(hs1: &GeomAdaptorSurface, hs2: &GeomAdaptorSurface) -> bool {
    [hs1, hs2].iter().all(|hs| {
        let one = |v: Result<Vec<f64>>| v.is_ok_and(|v| v.len() <= 2);
        one(hs.u_intervals(Shape::C3).map_err(Into::into)) && one(hs.v_intervals(Shape::C3).map_err(Into::into))
    })
}

/// `ic` laid again on both surfaces where it misses one or strays from their crossing.
pub(crate) fn refined(
    ic: &Curve3d,
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    smooth: bool,
) -> Refined {
    let (Some(curve), Some(pc1), Some(pc2)) = (ic.curve(), ic.first_curve2d(), ic.second_curve2d()) else {
        return Refined::Good;
    };
    let Curve::BSpline(old) = curve.as_ref() else {
        return Refined::Good;
    };
    let mut section = Section { hs: [hs1, hs2], curve, pc: [pc1, pc2], reach: FARTHEST };
    let strays = section.strays(old);
    let misses = !smooth && ic.tolerance() > GOOD_ENOUGH;
    if !misses && strays <= GOOD_ENOUGH {
        return Refined::Good;
    }
    section.reach = (10.0 * ic.tolerance()).max(3.0 * strays);
    lay(&section, old)
        .and_then(|nodes| build(&nodes, old.first_parameter(), ic.tangential_tolerance()))
        .map_or(Refined::Lost, Refined::Laid)
}

/// Leaves out the nodes where the old curve turned back (one that strays may do so just before its
/// end), and lets it pass every other one towards the next.
fn onward(nodes: &mut Vec<Node>) {
    let mut kept: Vec<Node> = vec![nodes[0]];
    for (i, n) in nodes.iter().enumerate().skip(1) {
        let before = kept[kept.len() - 1].chord(n);
        let ahead = nodes.get(i + 1).map_or(before, |m| n.chord(m));
        if i + 1 == nodes.len() || (before.magnitude() > SHORTEST && before.dot(&ahead) > 0.0) {
            kept.push(*n);
        }
    }
    let all = kept.clone();
    for (i, n) in kept.iter_mut().enumerate() {
        let way = all[i.saturating_sub(1)].chord(&all[(i + 1).min(all.len() - 1)]);
        if n.dir().dot(&way) < 0.0 {
            *n = n.turned();
        }
    }
    *nodes = kept;
}

fn lay(section: &Section, old: &BSplineCurve) -> Option<Vec<Node>> {
    let (f, l) = (old.first_parameter(), old.last_parameter());
    let mut ts = vec![f];
    ts.extend(old.knots().iter().copied().filter(|t| t - f > 1.0e-6 * (l - f) && l - t > 1.0e-6 * (l - f)));
    ts.push(l);
    // Never start from fewer than eight pieces, so that no bend is missed.
    while ts.len() < 9 {
        ts = ts.windows(2).flat_map(|w| [w[0], 0.5 * (w[0] + w[1])]).chain([l]).collect();
    }

    let last = ts.len() - 1;
    let mut nodes: Vec<Node> = Vec::with_capacity(ts.len());
    let ends = [f, l].map(|t| section.end(t).or_else(|| section.touching_end(t)));
    let [Some(start), Some(end)] = ends else { return None };
    nodes.push(start);
    for &t in &ts[1..last] {
        let at = section.old(t)?;
        // Beside an end where the surfaces touch only the end itself is certain.
        if (start.touching || end.touching) && section.sine(&at.uv)? < CERTAIN {
            continue;
        }
        nodes.push(section.node(None, &at)?);
    }
    nodes.push(end);
    let last = nodes.len() - 1;
    let mut range = [(f64::INFINITY, f64::NEG_INFINITY); 4];
    for n in &nodes {
        for (range, x) in range.iter_mut().zip(n.uv()) {
            *range = (range.0.min(x), range.1.max(x));
        }
    }
    let breaks = section.breaks(&range)?;

    let (p, q) = (old.d0(f).ok()?, old.d0(l).ok()?);
    if p.distance(&q) <= 1.0e-7 {
        // A closed curve ends where it starts.
        let start = nodes[0];
        nodes[last] = section.node(Some(Along::Plane(start.place(), start.dir())), &section.old(l)?)?;
        if nodes[last].chord(&start).magnitude() > 1.0e-10 * (1.0 + p.xyz().modulus()) {
            return None;
        }
    } else {
        nodes[0] = section.on_a_break(nodes[0], &breaks);
        nodes[last] = section.on_a_break(nodes[last], &breaks);
        onward(&mut nodes);
    }

    let mut all = Vec::with_capacity(2 * nodes.len());
    for w in nodes.windows(2) {
        all.push(w[0]);
        section.crossings(&w[0], &w[1], &breaks, &mut all)?;
    }
    all.push(*nodes.last()?);

    let good = |a: &Node, b: &Node| -> Option<bool> {
        let piece = Piece::new(a, b);
        for s in [0.2, 0.35, 0.5, 0.65, 0.8] {
            let at = piece.at(s);
            let p = Pnt::new(at[0], at[1], at[2]);
            let (p1, p2) = (section.hs[0].value(at[3], at[4]).ok()?, section.hs[1].value(at[5], at[6]).ok()?);
            if p.distance(&p1) > TARGET || p.distance(&p2) > TARGET {
                return Some(false);
            }
            // Beside a place where they touch a curve can be close to both and yet not where they cross.
            let shallow = section.sine(&uv_of(&at)).is_some_and(|x| x < SHALLOW && x > CERTAIN);
            if shallow && section.node(None, &piece.guess(s, section.reach))?.place().distance(&p) > BESIDE_A_TOUCH {
                return Some(false);
            }
        }
        Some(true)
    };
    let mut out = vec![all[0]];
    let mut open: Vec<Node> = all[1..].iter().rev().copied().collect();
    while let Some(mut b) = open.last().copied() {
        let mut a = *out.last()?;
        settle(&mut a, &mut b);
        if good(&a, &b)? {
            *out.last_mut()? = a;
            out.push(b);
            open.pop();
        } else {
            if out.len() + open.len() > MAX_NODES || a.chord(&b).magnitude() < SHORTEST {
                return None;
            }
            open.push(section.halfway(&a, &b)?);
        }
    }
    Some(out)
}

/// The curves through the nodes. A node is a triple knot, where the curves are twice differentiable
/// as the section is; on a break it is fourfold.
fn build(nodes: &[Node], first: f64, tangential: f64) -> Option<Curve3d> {
    let mut ts = vec![first];
    for w in nodes.windows(2) {
        ts.push(ts.last()? + Piece::new(&w[0], &w[1]).length);
    }
    let last = nodes.len() - 1;
    let mut mults = vec![6];
    let mut rows = vec![nodes[0].at];
    for (i, n) in nodes.iter().enumerate() {
        let back = if i > 0 { ts[i - 1] - ts[i] } else { 0.0 };
        let on = if i < last { ts[i + 1] - ts[i] } else { 0.0 };
        if i == 0 {
            rows.extend([n.blossom(1, 0.0, on), n.blossom(1, on, on)]);
        } else if i == last {
            rows.extend([n.blossom(0, back, back), n.blossom(0, 0.0, back), n.at]);
            mults.push(6);
        } else if n.on_a_break {
            rows.extend([n.blossom(0, back, back), n.blossom(0, 0.0, back), n.blossom(1, 0.0, on), n.blossom(1, on, on)]);
            mults.push(4);
        } else {
            rows.extend([n.blossom(0, back, back), n.blossom(0, back, on), n.blossom(1, on, on)]);
            mults.push(3);
        }
    }
    let poles = rows.iter().map(|r| Pnt::new(r[0], r[1], r[2])).collect();
    let curve: HCurve = Arc::new(Curve::BSpline(BSplineCurve::new(poles, ts.clone(), mults.clone(), 5, false).ok()?));
    let flat = |i: usize| -> Option<HCurve2d> {
        let poles = rows.iter().map(|r| Pnt2d::new(r[3 + 2 * i], r[4 + 2 * i])).collect();
        Some(Arc::new(Curve2d::BSpline(BSplineCurve2d::new(poles, ts.clone(), mults.clone(), 5, false).ok()?)))
    };
    Some(Curve3d::new(Some(curve), flat(0), flat(1), 0.0, tangential))
}

/// The sine of the angle between two surfaces below which the direction of their section is not known.
const NO_DIRECTION: f64 = 1.0e-8;
/// How far the section may turn between two points of `trace`.
const TURN: f64 = 0.05;

/// The section from the parameters `start`, going on in the direction `toward`, to where one of its four
/// parameters leaves its `bounds`: points as close as its turning asks for, at least nine. For places where
/// the surfaces all but touch; the walk cannot start there. The direction is still known: at an angle of
/// 1e-6 the cross product of the normals keeps nine digits.
pub(crate) fn trace(
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    start: Uv4,
    toward: &Vec3,
    bounds: &[(f64, f64); 4],
) -> Option<Vec<(Pnt, Uv4, Vec3)>> {
    let coarse = trace_with(hs1, hs2, start, toward, bounds, f64::INFINITY)?;
    if coarse.len() >= 9 {
        return Some(coarse);
    }
    let length: f64 = coarse.windows(2).map(|w| w[0].0.distance(&w[1].0)).sum();
    trace_with(hs1, hs2, start, toward, bounds, length / 8.5)
}

fn trace_with(
    hs1: &GeomAdaptorSurface,
    hs2: &GeomAdaptorSurface,
    start: Uv4,
    toward: &Vec3,
    bounds: &[(f64, f64); 4],
    longest: f64,
) -> Option<Vec<(Pnt, Uv4, Vec3)>> {
    let hs = [hs1, hs2];
    // The direction at a point, the way `along` goes, and the rates of the parameters.
    let heading = |uv: &Uv4, along: &Vec3| -> Option<(Vec3, Uv4)> {
        let sides = local(hs, uv)?;
        let dir = sides[0].normal.crossed(&sides[1].normal);
        let size = dir.magnitude();
        if size <= NO_DIRECTION * sides[0].normal.magnitude() * sides[1].normal.magnitude() {
            return None;
        }
        let dir = dir.divided(size.copysign(dir.dot(along)));
        let ((u1, v1), (u2, v2)) = (sides[0].rates(&dir), sides[1].rates(&dir));
        Some((dir, [u1, v1, u2, v2]))
    };
    let ahead = |uv: &Uv4, rates: &Uv4, h: f64| -> Uv4 { std::array::from_fn(|k| uv[k] + h * rates[k]) };
    let (p, uv) = solve(hs, start, Along::Plane(hs1.value(start[0], start[1]).ok()?, *toward))?;
    let (dir, mut rates) = heading(&uv, toward)?;
    let mut points = vec![(p, uv, dir)];
    let mut h = longest.min(1.0e-3);
    while points.len() < MAX_NODES {
        let (p, uv, dir) = *points.last()?;
        let next = solve(hs, ahead(&uv, &rates, h), Along::Plane(p.translated(&dir.multiplied(h)), dir))
            .filter(|(q, _)| q.distance(&p) < 1.1 * h)
            .and_then(|(q, w)| heading(&w, &dir).map(|(d, r)| (q, w, d, r)))
            .filter(|(_, _, d, _)| d.crossed(&dir).magnitude() < TURN);
        let Some((q, w, d, r)) = next else {
            h *= 0.5;
            if h < SHORTEST {
                return None;
            }
            continue;
        };
        // The bound met first, if any.
        let out = (0..4)
            .filter_map(|k| {
                let edge = if w[k] < bounds[k].0 { bounds[k].0 } else { bounds[k].1 };
                (w[k] < bounds[k].0 || w[k] > bounds[k].1).then(|| (k, edge, (edge - uv[k]) / (w[k] - uv[k])))
            })
            .min_by(|a, b| a.2.total_cmp(&b.2));
        if let Some((k, edge, share)) = out {
            let guess = ahead(&uv, &rates, h * share.clamp(0.0, 1.0));
            let (q, w) = solve(hs, guess, Along::Coordinate(k, edge))?;
            if q.distance(&p) > 1.1 * h {
                return None;
            }
            if q.distance(&p) > SHORTEST {
                let d = heading(&w, &dir).map_or(dir, |x| x.0);
                points.push((q, w, d));
            }
            return (points.len() > 1).then_some(points);
        }
        points.push((q, w, d));
        rates = r;
        h = (2.0 * h).min(longest);
    }
    None
}
