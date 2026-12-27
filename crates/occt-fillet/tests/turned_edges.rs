//! Rounds, chamfers and conic blends along an arc between two faces that are both turned into themselves
//! about its axis: a wall and a ball, or two balls. The blend is one plane section turned about that axis
//! until the planes beside it cut it, so what it takes or fills is an integral over that section.
//! The arcs lie anywhere about the balls' own poles and seams, through them too.

use occt_bop::{Common, Cut, Fuse};
use occt_check::Analyzer;
use occt_fillet::{BlendSection, FilletShape, MakeChamfer, MakeFillet};
use occt_geom::{Curve, GeomCurve, HCurve};
use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_gprop::volume_properties;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Edge, Explorer, IndexedDataMapOfShapeListOfShape, Shape, ShapeEnum};

type P2 = [f64; 2];

#[derive(Clone, Copy, Debug)]
enum Blend {
    Round(f64),
    Chamfer(f64),
    Conic(f64, f64),
}

/// A face in the plane through the axis: the wall `x = 0`, or a ball about a point of the axis.
#[derive(Clone, Copy, Debug)]
enum Side {
    Wall,
    Ball { x: f64, radius: f64 },
}

/// The arc about the axis `n` through `centre`, `s` from it, between the planes `y0` and `y1`; the faces
/// and which way out of the solid is on them, along the axis or away from the ball's centre.
struct Arc2 {
    s: f64,
    ys: [f64; 2],
    sides: [Side; 2],
    out: [f64; 2],
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn cross(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn gauss(f: impl Fn(f64) -> f64) -> f64 {
    const X: [f64; 4] = [0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363];
    const W: [f64; 4] = [0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763];
    const N: usize = 16;
    (0..N).map(|i| (0..4).map(|k| W[k] * (f((i as f64 + 0.5 + 0.5 * X[k]) / N as f64) + f((i as f64 + 0.5 - 0.5 * X[k]) / N as f64))).sum::<f64>()).sum::<f64>() / (2 * N) as f64
}

impl Arc2 {
    fn normal(&self, i: usize, p: P2) -> P2 {
        match self.sides[i] {
            Side::Wall => [self.out[i], 0.],
            Side::Ball { x, radius } => [self.out[i] * (p[0] - x) / radius, self.out[i] * p[1] / radius],
        }
    }

    /// Along the side from the edge `(0, s)` to `q`, at `t`.
    fn along(&self, i: usize, q: P2, t: f64) -> P2 {
        match self.sides[i] {
            Side::Wall => [0., self.s + t * (q[1] - self.s)],
            Side::Ball { x, radius } => {
                let (a, b) = (self.s.atan2(-x), q[1].atan2(q[0] - x));
                let (s, c) = (a + t * (b - a)).sin_cos();
                [x + radius * c, radius * s]
            }
        }
    }

    /// The contacts and the section between them.
    fn section(&self, blend: Blend, convex: bool) -> ([P2; 2], Box<dyn Fn(f64) -> P2>) {
        let e = [0., self.s];
        match blend {
            Blend::Round(r) => {
                // The centre as the crossing of the two sides moved by the radius, searched from the edge.
                let h = if convex { -r } else { r };
                let above = |i: usize, p: P2| match self.sides[i] {
                    Side::Wall => self.out[i] * p[0] - h,
                    Side::Ball { x, radius } => self.out[i] * ((p[0] - x).hypot(p[1]) - radius) - h,
                };
                let mut c = e;
                for _ in 0..100 {
                    let d = 1e-6;
                    let g = [0, 1].map(|i| {
                        let slope = |p: P2, q: P2| (above(i, p) - above(i, q)) / (2. * d);
                        [slope([c[0] + d, c[1]], [c[0] - d, c[1]]), slope([c[0], c[1] + d], [c[0], c[1] - d])]
                    });
                    let f = [above(0, c), above(1, c)];
                    let det = cross(g[0], g[1]);
                    c = [c[0] - (f[0] * g[1][1] - f[1] * g[0][1]) / det, c[1] - (g[0][0] * f[1] - g[1][0] * f[0]) / det];
                }
                let q = [0, 1].map(|i| match self.sides[i] {
                    Side::Wall => [0., c[1]],
                    Side::Ball { x, radius } => {
                        let l = (c[0] - x).hypot(c[1]);
                        [x + (c[0] - x) * radius / l, c[1] * radius / l]
                    }
                });
                let (u, v) = (sub(q[0], c), sub(q[1], c));
                let (a, turn) = (u[1].atan2(u[0]), cross(u, v).atan2(u[0] * v[0] + u[1] * v[1]));
                (q, Box::new(move |t| [c[0] + r * (a + t * turn).cos(), c[1] + r * (a + t * turn).sin()]))
            }
            Blend::Chamfer(d) | Blend::Conic(d, _) => {
                let q = [0, 1].map(|i| {
                    // Into the face, away from the other one's outside.
                    let (n, m) = (self.normal(i, e), self.normal(1 - i, e));
                    let k = if convex { -1. } else { 1. };
                    let w = [k * (m[0] - n[0] * (n[0] * m[0] + n[1] * m[1])), k * (m[1] - n[1] * (n[0] * m[0] + n[1] * m[1]))];
                    match self.sides[i] {
                        Side::Wall => [0., self.s + d * w[1].signum()],
                        Side::Ball { x, radius } => {
                            let (a, turn) = (self.s.atan2(-x), 2. * (d / (2. * radius)).asin());
                            let at = |a: f64| [x + radius * a.cos(), radius * a.sin()];
                            let (p, q) = (at(a + turn), at(a - turn));
                            if (p[0] - e[0]) * w[0] + (p[1] - e[1]) * w[1] > 0. { p } else { q }
                        }
                    }
                });
                let Blend::Conic(_, rho) = blend else { return (q, Box::new(move |t| [q[0][0] + t * (q[1][0] - q[0][0]), q[0][1] + t * (q[1][1] - q[0][1])])) };
                let (n, m) = (self.normal(0, q[0]), self.normal(1, q[1]));
                let (a, b) = (n[0] * q[0][0] + n[1] * q[0][1], m[0] * q[1][0] + m[1] * q[1][1]);
                let c = [(a * m[1] - b * n[1]) / cross(n, m), (n[0] * b - m[0] * a) / cross(n, m)];
                let w = 2. * rho / (1. - rho);
                (q, Box::new(move |t| {
                    let u = 1. - t;
                    [0, 1].map(|k| (u * u * q[0][k] + w * t * u * c[k] + t * t * q[1][k]) / (u * u + w * t * u + t * t))
                }))
            }
        }
    }

    /// The volume between the sides and the section, turned from one plane to the other.
    fn volume(&self, blend: Blend, convex: bool) -> f64 {
        let e = [0., self.s];
        let (q, on) = self.section(blend, convex);
        let turned = |s: f64| s * ((self.ys[1] / s).asin() - (self.ys[0] / s).asin());
        // Every piece of the outline as a fan from the edge.
        let fan = |c: &dyn Fn(f64) -> P2| {
            gauss(|t| {
                let (p, d) = (sub(c(t), e), sub(c(t + 1e-5), c(t - 1e-5)));
                gauss(|u| u * cross(p, d) / 2e-5 * turned(e[1] + u * p[1]))
            })
        };
        (fan(&|t| self.along(0, q[0], t)) + fan(&|t| on(t)) - fan(&|t| self.along(1, q[1], t))).abs()
    }
}

/// A frame whose axes are turned any way against the balls' poles.
fn axes(turn: usize) -> [Vec3; 3] {
    let n = match turn {
        0 => Vec3::new(1., 0., 0.),
        1 => Vec3::new(0., -1., 0.),
        2 => Vec3::new(0., 0., 1.),
        _ => Vec3::new(0.48, 0.6, 0.64),
    };
    let up = if turn == 2 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 0., 1.) };
    let y = up.crossed(&n).normalized().unwrap();
    [n, y, n.crossed(&y)]
}

fn at([n, y, z]: &[Vec3; 3], p: [f64; 3]) -> Pnt {
    Pnt::new(0., 0., 0.).translated(&n.scaled(p[0])).translated(&y.scaled(p[1])).translated(&z.scaled(p[2]))
}

fn block(axes: &[Vec3; 3], lo: [f64; 3], hi: [f64; 3]) -> Shape {
    let frame = Ax2::new(at(axes, lo), Dir::from_vec(axes[2]).unwrap(), Dir::from_vec(axes[0]).unwrap()).unwrap();
    MakeBox::from_axes(frame, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).solid().unwrap().clone().into_shape()
}

fn ball(centre: Pnt, radius: f64) -> Shape {
    MakeOneAxis::sphere_axes(Ax2::new(centre, Dir::DZ, Dir::DX).unwrap(), radius).solid().unwrap().clone().into_shape()
}

/// The pieces of the arc through `p`: a seam may have cut it. Past its ends the circle may go on as a
/// seam, with one face on both its sides.
fn arc_through(s: &Shape, p: &Pnt, n: &Vec3) -> Vec<Edge> {
    let mut faces = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut faces);
    let mut out: Vec<Edge> = vec![];
    let mut x = Explorer::find(s, ShapeEnum::Edge);
    while x.more() {
        let e = Edge::from_shape_unchecked(x.current().clone());
        x.next();
        let at = faces.find_index(e.as_shape());
        let around = faces.find_from_index(at);
        if around.len() < 2 || around[0].is_same(&around[1]) {
            continue;
        }
        if bt::degenerated(&e) || out.iter().any(|o| o.as_shape().is_same(e.as_shape())) {
            continue;
        }
        let (c, a, b): (Option<HCurve>, f64, f64) = bt::curve_transformed(&e).unwrap();
        let Some(c) = c else { continue };
        let Curve::Circle(k) = c.as_ref() else { continue };
        let level = |q: &Pnt| Vec3::from_points(p, q).dot(n).abs();
        let same = (k.radius() - k.position().location().distance(p)).abs() < 1e-6;
        if same && level(&c.value(a).unwrap()) < 1e-6 && level(&c.value(0.5 * (a + b)).unwrap()) < 1e-6 && level(&c.value(b).unwrap()) < 1e-6 {
            out.push(e);
        }
    }
    out
}

fn check(name: &str, solid: &Shape, edges: &[Edge], arc: &Arc2, blend: Blend, convex: bool) {
    let name = format!("{name}, {blend:?}, {} pieces", edges.len());
    assert!(!edges.is_empty(), "{name}: no edge");
    if matches!(blend, Blend::Conic(..)) && edges.len() > 1 {
        return;
    }
    let shape = match blend {
        Blend::Chamfer(d) => {
            let mut mk = MakeChamfer::new(solid.clone());
            edges.iter().for_each(|e| mk.add_sym(d, e));
            mk.build();
            mk.shape().unwrap_or_else(|e| panic!("{name}: {e}")).clone()
        }
        _ => {
            let mut mk = MakeFillet::with_shape(solid.clone(), FilletShape::Rational);
            for e in edges {
                match blend {
                    Blend::Conic(d, rho) => mk.add_section(BlendSection::Conic { rho }, d, d, e, None).unwrap(),
                    Blend::Round(r) => mk.add_radius(r, e),
                    Blend::Chamfer(_) => unreachable!(),
                }
            }
            mk.build();
            let shape = mk.shape().unwrap_or_else(|e| panic!("{name}: {e}")).clone();
            assert!(edges.iter().all(|e| mk.generated(e.as_shape()).len() == 1), "{name}: the edge did not become one face");
            shape
        }
    };
    assert!(Analyzer::new(&shape, true).unwrap().is_valid(&shape).unwrap(), "{name}: not valid");
    let volume = |s: &Shape| volume_properties(s, false, false).unwrap().mass();
    let (got, want) = (volume(&shape) - volume(solid), arc.volume(blend, convex));
    let want = if convex { -want } else { want };
    assert!((got - want).abs() < 1e-6 * volume(solid).max(1.), "{name}: {got} instead of {want}");
}

const BLENDS: [Blend; 4] = [Blend::Round(0.3), Blend::Round(0.12), Blend::Chamfer(0.25), Blend::Conic(0.25, 0.6)];

#[test]
fn a_post_on_a_ball_and_a_hole_in_it() {
    let radius = 6.0_f64;
    for turn in 0..4 {
        let frame = axes(turn);
        for x0 in [0., -0.9, 1.3] {
            let ys = [-0.8, 1.7];
            // The wall lies at `x = 0` of the arc's own coordinates.
            let s = (radius * radius - x0 * x0).sqrt();
            let post = block(&frame, [x0, ys[0], 1.5], [x0 + 2.4, ys[1], 8.5]);
            let sphere = ball(Pnt::new(0., 0., 0.), radius);
            for hole in [false, true] {
                let solid = if hole { Cut::new(sphere.clone(), post.clone()).shape().clone() } else { Fuse::new(sphere.clone(), post.clone()).shape().clone() };
                let edges = arc_through(&solid, &at(&frame, [x0, 0., s]), &frame[0]);
                let arc = Arc2 { s, ys, sides: [Side::Wall, Side::Ball { x: -x0, radius }], out: [if hole { 1. } else { -1. }, 1.] };
                for blend in BLENDS {
                    check(&format!("turn {turn}, wall at {x0}, hole {hole}"), &solid, &edges, &arc, blend, hole);
                }
            }
        }
    }
}

#[test]
fn two_balls_in_a_slab() {
    let (r1, r2) = (5.0_f64, 3.5_f64);
    for turn in 0..4 {
        let frame = axes(turn);
        for gap in [4.0, 5.5] {
            // The balls' circle lies at `x = 0`, the first ball's centre at `-a`.
            let a = (gap * gap + r1 * r1 - r2 * r2) / (2. * gap);
            let s = (r1 * r1 - a * a).sqrt();
            let ys = [-0.9, 1.1];
            let slab = block(&frame, [-20., ys[0], 0.], [20., ys[1], 20.]);
            let (one, two) = (ball(at(&frame, [-a, 0., 0.]), r1), ball(at(&frame, [gap - a, 0., 0.]), r2));
            for lens in [false, true] {
                let both = if lens { Common::new(one.clone(), two.clone()).shape().clone() } else { Fuse::new(one.clone(), two.clone()).shape().clone() };
                let solid = Common::new(both, slab.clone()).shape().clone();
                let edges = arc_through(&solid, &at(&frame, [0., 0., s]), &frame[0]);
                let arc = Arc2 { s, ys, sides: [Side::Ball { x: -a, radius: r1 }, Side::Ball { x: gap - a, radius: r2 }], out: [1., 1.] };
                for blend in BLENDS {
                    check(&format!("turn {turn}, {gap} apart, lens {lens}"), &solid, &edges, &arc, blend, lens);
                }
            }
        }
    }
}
