//! Rounds and chamfers on the rim of a flat face whose walls are splines that meet at sharp corners. At
//! each depth the outline is the rim moved sideways, mitred where two moved curves cross and cut by the
//! wall where only one of them moves, so the volume taken off is an integral over plane areas.

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakePolygon, MakeWire};
use occt_check::Analyzer;
use occt_fillet::{FilletShape, MakeChamfer, MakeFillet};
use occt_geom::{BSplineCurve, Curve, GeomCurve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Dir, Pnt, Vec3};
use occt_gprop::volume_properties;
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Face, Shape, ShapeEnum, Wire};

const HEIGHT: f64 = 4.0;

type P2 = [f64; 2];

/// A cubic by its four poles; it goes on as the same cubic outside 0..1.
#[derive(Clone, Copy)]
struct Cubic([P2; 4]);

impl Cubic {
    /// The point, the first and the second derivative.
    fn at(&self, t: f64) -> [P2; 3] {
        let p = &self.0;
        let mut out = [[0.0; 2]; 3];
        for c in 0..2 {
            let (a, b, d) = (3. * (p[1][c] - p[0][c]), 3. * (p[2][c] - 2. * p[1][c] + p[0][c]), p[3][c] - 3. * p[2][c] + 3. * p[1][c] - p[0][c]);
            out[0][c] = p[0][c] + t * (a + t * (b + t * d));
            out[1][c] = a + t * (2. * b + 3. * t * d);
            out[2][c] = 2. * b + 6. * t * d;
        }
        out
    }

    /// The curve moved to its left by `a`, and its derivative.
    fn moved(&self, t: f64, a: f64) -> [P2; 2] {
        let [p, d, s] = self.at(t);
        let l = d[0].hypot(d[1]);
        let k = (d[0] * s[1] - d[1] * s[0]) / (l * l * l);
        [[p[0] - a * d[1] / l, p[1] + a * d[0] / l], [d[0] * (1. - a * k), d[1] * (1. - a * k)]]
    }

    fn edge(&self) -> Edge {
        let poles = self.0.iter().map(|p| Pnt::new(p[0], p[1], 0.)).collect();
        let curve: HCurve = Arc::new(Curve::BSpline(BSplineCurve::new(poles, vec![0., 1.], vec![4, 4], 3, false).unwrap()));
        MakeEdge::curve(&curve).unwrap().edge().unwrap().clone()
    }
}

/// Cubics one after the other round an area on their left.
struct Outline(Vec<Cubic>);

impl Outline {
    fn wire(&self) -> Wire {
        MakeWire::from_edges(&self.0.iter().map(Cubic::edge).collect::<Vec<_>>()).unwrap().wire().unwrap().clone()
    }

    /// The area with each curve moved to the left by its own amount.
    fn area(&self, by: &[f64]) -> f64 {
        let n = self.0.len();
        // Where each curve crosses the next one: the end of the one and the start of the other.
        let cross: Vec<P2> = (0..n)
            .map(|i| {
                let (mut s, mut t) = (1.0, 0.0);
                for _ in 0..50 {
                    let ([p, d], [q, e]) = (self.0[i].moved(s, by[i]), self.0[(i + 1) % n].moved(t, by[(i + 1) % n]));
                    let (g, det) = ([q[0] - p[0], q[1] - p[1]], d[1] * e[0] - d[0] * e[1]);
                    s += (g[1] * e[0] - g[0] * e[1]) / det;
                    t += (g[1] * d[0] - g[0] * d[1]) / det;
                }
                [s, t]
            })
            .collect();
        (0..n)
            .map(|i| {
                let (from, to) = (cross[(i + n - 1) % n][1], cross[i][0]);
                simpson(from, to, 200, |t| {
                    let [p, d] = self.0[i].moved(t, by[i]);
                    0.5 * (p[0] * d[1] - p[1] * d[0])
                })
            })
            .sum()
    }

    /// The prism on the outline, or a block with the outline as its hole.
    fn solid(&self, hole: bool) -> Shape {
        let plane: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ)));
        let face = if hole {
            let block: Vec<Pnt> = [(-9., -9.), (15., -9.), (15., 15.), (-9., 15.)].iter().map(|&(x, y)| Pnt::new(x, y, 0.)).collect();
            let block = MakePolygon::from_points(&block, true).unwrap().wire().unwrap().clone();
            MakeFace::planar_profile(&plane, &block, &[self.wire().reversed()]).unwrap()
        } else {
            MakeFace::planar_profile(&plane, &self.wire(), &[]).unwrap()
        };
        MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, HEIGHT), false, true).unwrap().shape
    }

    /// The edge of the solid's top over curve `i`.
    fn top_edge(&self, s: &Shape, i: usize) -> Edge {
        let [m, ..] = self.0[i].at(0.5);
        let mut ex = Explorer::find(s, ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            let (c, a, b) = bt::curve_transformed(&e).unwrap();
            if c.unwrap().value(0.5 * (a + b)).unwrap().distance(&Pnt::new(m[0], m[1], HEIGHT)) < 1e-6 {
                return e;
            }
            ex.next();
        }
        panic!("no edge over curve {i}");
    }
}

fn simpson(a: f64, b: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / n as f64;
    (0..=n).map(|i| f(a + i as f64 * h) * if i == 0 || i == n { 1. } else { 2. + 2. * (i % 2) as f64 }).sum::<f64>() * h / 3.
}

#[derive(Clone, Copy, Debug)]
enum Blend {
    Round(f64),
    /// On the flat face, and down the wall.
    Chamfer(f64, f64),
}

fn outlines() -> [Outline; 2] {
    let q = |p: [P2; 4]| Cubic(p);
    [
        // Two walls that bulge and dip, between two sharp corners.
        Outline(vec![q([[0., 0.], [3., -3.], [6., 0.5], [9., 1.]]), q([[9., 1.], [7., 6.], [3., 3.5], [0., 0.]])]),
        // Four, of which one is all but straight.
        Outline(vec![
            q([[0., 0.], [2., -0.8], [5., -0.8], [7., 0.]]),
            q([[7., 0.], [8.5, 2.], [6.5, 4.], [7.5, 6.]]),
            q([[7.5, 6.], [5., 6.6], [2.5, 6.1], [-0.5, 6.4]]),
            q([[-0.5, 6.4], [0.6, 4.], [-0.8, 2.], [0., 0.]]),
        ]),
    ]
}

fn check(outline: &Outline, hole: bool, blend: Blend, on: &[usize]) {
    let name = format!("{} walls, hole {hole}, {blend:?} on {on:?}", outline.0.len());
    let solid = outline.solid(hole);
    let before = volume_properties(&solid, false, false).unwrap().mass();
    let edges: Vec<Edge> = on.iter().map(|&i| outline.top_edge(&solid, i)).collect();

    // What the blend takes at a depth where it stands `a` inside the walls.
    let side = if hole { -1. } else { 1. };
    let whole = outline.area(&vec![0.; outline.0.len()]);
    let taken = |a: f64| {
        let by: Vec<f64> = (0..outline.0.len()).map(|i| if on.contains(&i) { side * a } else { 0. }).collect();
        side * (whole - outline.area(&by))
    };
    let want = match blend {
        Blend::Round(r) => simpson(0., FRAC_PI_2, 100, |f| taken(r * (1. - f.sin())) * r * f.sin()),
        Blend::Chamfer(up, down) => simpson(0., down, 100, |b| taken(up * (1. - b / down))),
    };

    let (shape, made) = match blend {
        Blend::Round(r) => {
            let mut mk = MakeFillet::with_shape(solid, FilletShape::Rational);
            edges.iter().for_each(|e| mk.add_radius(r, e));
            mk.build();
            let shape = mk.shape().unwrap_or_else(|e| panic!("{name}: {e}")).clone();
            (shape, edges.iter().map(|e| mk.generated(e.as_shape()).len()).collect::<Vec<_>>())
        }
        Blend::Chamfer(up, down) => {
            let top = top_face(&solid);
            let mut mk = MakeChamfer::new(solid);
            edges.iter().for_each(|e| mk.add_two_dist(up, down, e, &top));
            mk.build();
            let shape = mk.shape().unwrap_or_else(|e| panic!("{name}: {e}")).clone();
            (shape, edges.iter().map(|e| mk.generated(e.as_shape()).len()).collect::<Vec<_>>())
        }
    };
    assert!(Analyzer::new(&shape, true).unwrap().is_valid(&shape).unwrap(), "{name}: not valid");
    assert!(made.iter().all(|&n| n == 1), "{name}: faces made {made:?}");
    let got = before - volume_properties(&shape, false, false).unwrap().mass();
    assert!((got - want).abs() < 1e-5 * want.max(1.), "{name}: {got} taken off instead of {want}");
}

fn top_face(s: &Shape) -> Face {
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let f = Face::from_shape_unchecked(ex.current().clone());
        let mut on = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
        let mut top = true;
        while on.more() {
            top &= (bt::pnt(&occt_topo::Vertex::from_shape_unchecked(on.current().clone())).z() - HEIGHT).abs() < 1e-9;
            on.next();
        }
        if top {
            return f;
        }
        ex.next();
    }
    panic!("no top face");
}

#[test]
fn a_whole_rim_is_mitred_at_its_corners() {
    for outline in outlines() {
        let all: Vec<usize> = (0..outline.0.len()).collect();
        for hole in [false, true] {
            for blend in [Blend::Round(0.6), Blend::Chamfer(0.5, 0.5), Blend::Chamfer(0.3, 0.8)] {
                check(&outline, hole, blend, &all);
            }
        }
    }
}

#[test]
fn a_part_of_a_rim_ends_at_the_next_wall() {
    let [two, four] = outlines();
    for blend in [Blend::Round(0.4), Blend::Chamfer(0.4, 0.4), Blend::Chamfer(0.7, 0.3)] {
        check(&two, false, blend, &[0]);
        check(&two, false, blend, &[1]);
        check(&four, false, blend, &[2]);
        check(&four, false, blend, &[0, 1]);
        check(&four, false, blend, &[1, 3]);
    }
}
