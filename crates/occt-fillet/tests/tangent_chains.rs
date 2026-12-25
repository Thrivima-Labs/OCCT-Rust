// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Rounds along edges that follow each other in line while the faces change on both sides, against
//! OCCT 8.0.2's `BRepFilletAPI_MakeFillet` on the same solids (`data/tangent_chains.cpp`) and, where
//! that is not close enough, quadrature.

use std::sync::Arc;

use occt_bop::{Common, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_fillet::MakeFillet;
use occt_geom::{BSplineCurve, Circle, Curve, GeomCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::edge as to_edge;
use occt_topo::{top_exp, Edge, IndexedMapOfShape, Shape, ShapeEnum};

/// A step of a sketch: a line to a point, an arc about a centre to a point, or a cubic with the
/// given poles after the start.
enum Go {
    Line([f64; 2]),
    Arc([f64; 2], [f64; 2]),
    Cubic(Vec<[f64; 2]>, Vec<f64>),
}

/// The sketch in the plane through `o` with axes `x` and `y`, swept along `v`.
fn prism(o: [f64; 3], x: [f64; 3], y: [f64; 3], from: [f64; 2], go: &[Go], v: [f64; 3]) -> Shape {
    let at = |p: [f64; 2]| {
        let c = |k: usize| o[k] + p[0] * x[k] + p[1] * y[k];
        Pnt::new(c(0), c(1), c(2))
    };
    let n = [
        x[1] * y[2] - x[2] * y[1],
        x[2] * y[0] - x[0] * y[2],
        x[0] * y[1] - x[1] * y[0],
    ];
    let dir = |d: [f64; 3]| Dir::new(d[0], d[1], d[2]).unwrap();
    let mut p = from;
    let mut edges = Vec::new();
    for g in go {
        let (e, q) = match g {
            Go::Line(q) => (MakeEdge::from_points(&at(p), &at(*q)), *q),
            Go::Arc(c, q) => {
                let turn = (p[0] - c[0]) * (q[1] - c[1]) - (p[1] - c[1]) * (q[0] - c[0]);
                let n = if turn > 0.0 { n } else { n.map(|k| -k) };
                let r = (p[0] - c[0]).hypot(p[1] - c[1]);
                let c = Circle::new(Ax2::new(at(*c), dir(n), dir(x)).unwrap(), r).unwrap();
                let c = Arc::new(Curve::Circle(c));
                (MakeEdge::curve_points(&c, &at(p), &at(*q)), *q)
            }
            Go::Cubic(poles, inner) => {
                let pts: Vec<Pnt> = std::iter::once(&p).chain(poles).map(|q| at(*q)).collect();
                let knots: Vec<f64> = [0.0].iter().chain(inner).chain(&[1.0]).copied().collect();
                let mut mults = vec![1; knots.len()];
                (mults[0], mults[knots.len() - 1]) = (4, 4);
                let c = BSplineCurve::new(pts, knots, mults, 3, false).unwrap();
                (
                    MakeEdge::curve(&Arc::new(Curve::BSpline(c))),
                    poles[poles.len() - 1],
                )
            }
        };
        edges.push(e.unwrap().edge().unwrap().clone());
        p = q;
    }
    let w = MakeWire::from_edges(&edges).unwrap();
    let ax = Ax3::new(at([0.0, 0.0]), dir(n), dir(x)).unwrap();
    let pl: HSurface = Arc::new(Surface::Plane(Plane::new(ax)));
    let f = MakeFace::surface_wire(&pl, w.wire().unwrap(), true).unwrap();
    let v = Vec3::new(v[0], v[1], v[2]);
    let p = MakePrism::new(f.face_result().unwrap().as_shape(), &v, true, true).unwrap();
    p.shape.clone()
}

/// Where the step's top goes over from its hollow (radius 5 about `(10, 11)`) into its slope.
const FOOT: [f64; 2] = [10.0 + 5.0 * HALF, 11.0 - 5.0 * HALF];
const HALF: f64 = std::f64::consts::FRAC_1_SQRT_2;

/// A step seen from the side: low, hollow, slope at 45 degrees, crown, high; all in line.
fn step() -> Shape {
    let xb = FOOT[0] + 4.0 * HALF + (8.0 + 4.0 * HALF - FOOT[1]);
    prism(
        [0.0, 20.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [-5.0, 0.0],
        &[
            Go::Line([35.0, 0.0]),
            Go::Line([35.0, 12.0]),
            Go::Line([xb, 12.0]),
            Go::Arc([xb, 8.0], [xb - 4.0 * HALF, 8.0 + 4.0 * HALF]),
            Go::Line(FOOT),
            Go::Arc([10.0, 11.0], [10.0, 6.0]),
            Go::Line([-5.0, 6.0]),
            Go::Line([-5.0, 0.0]),
        ],
        [0.0, -40.0, 0.0],
    )
}

fn common(a: &Shape, b: &Shape) -> Shape {
    let mut c = Common::new(a.clone(), b.clone());
    c.build();
    assert!(c.is_done());
    c.shape().clone()
}

fn volume_area(s: &Shape) -> (f64, f64) {
    let v = brep_gprop::volume_properties_eps(s, 1e-10, false, false).unwrap();
    let a = brep_gprop::surface_properties_eps(s, 1e-10, false).unwrap();
    (v.0.mass(), a.0.mass())
}

fn faces(s: &Shape) -> usize {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut m);
    m.extent()
}

/// Round the edges of the step's top, but for that at its high end.
fn round_top(part: &Shape, r: f64) -> Shape {
    round_top_where(part, r, |_| true)
}

fn round_top_where(part: &Shape, r: f64, take: impl Fn(f64) -> bool) -> Shape {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(part, ShapeEnum::Edge, &mut m);
    let mut f = MakeFillet::new(part.clone());
    for i in 1..=m.extent() {
        let e: Edge = to_edge(m.find_key(i)).unwrap();
        let (Some(c), a, b) = brep_tool::curve_transformed(&e).unwrap() else {
            panic!("an edge without a curve")
        };
        let (p, q) = (c.value(a).unwrap(), c.value(b).unwrap());
        let m = c.value(0.5 * (a + b)).unwrap();
        // on the top, and not across it nor down a wall
        let across = p.y() * q.y() < 0.0 && m.x() > 0.5;
        if m.z() > 5.9 && p.x() + q.x() < 59.9 && !across && take(m.x()) {
            let up = (p.x() - q.x()).hypot(p.y() - q.y()) < 1e-6;
            if !up {
                f.add_radius(r, &e);
            }
        }
    }
    f.build();
    f.shape()
        .unwrap_or_else(|e| panic!("{e:?} {:?}", f.last_error()))
        .clone()
}

/// Walls of lines and arcs. At `FOOT` the wall goes over from flat to round just where the top does
/// from its hollow into the slope: on the way up the ball leaves the one before the other, and
/// there is a stretch on which it rests on the slope and still on the flat wall.
#[test]
fn round_over_faces_that_change_on_both_sides() {
    let end = -31.0 + (1600.0f64 - (30.0 - FOOT[0]).powi(2)).sqrt();
    let plan = prism(
        [0.0; 3],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 6.0],
        &[
            Go::Line([0.0, -6.0]),
            Go::Arc([3.0, -6.0], [3.0, -9.0]),
            Go::Line([FOOT[0], -9.0]),
            Go::Arc([FOOT[0], 31.0], [30.0, -end]),
            Go::Line([30.0, end]),
            Go::Arc([FOOT[0], -31.0], [FOOT[0], 9.0]),
            Go::Line([3.0, 9.0]),
            Go::Arc([3.0, 6.0], [0.0, 6.0]),
        ],
        [0.0, 0.0, 20.0],
    );
    let part = common(&step(), &plan);
    let out = round_top(&part, 0.5);
    assert!(Analyzer::new(&out, true).unwrap().is_valid(&out).unwrap());
    // 14 faces, 13 rounds and the two stretches
    assert_eq!(faces(&out), 29);
    // OCCT's rounds are approximated to 1e-4, and take 4.382852521 and 17.776639416 off.
    let ((v0, a0), (v, a)) = (volume_area(&part), volume_area(&out));
    assert!((v0 - v - 4.3829).abs() < 1e-4, "{}", v0 - v);
    assert!((a0 - a - 17.7768).abs() < 2e-4, "{}", a0 - a);
}

/// A wall that is one spline from side to side: its curvature jumps where its knots are, and its
/// surface ends with it.
#[test]
fn round_along_a_spline_wall() {
    // square to the part's two ends
    let side = [
        [0.0, 9.0],
        [3.0, 9.0],
        [9.0, 11.0],
        [20.0, 9.0],
        [27.0, 4.0],
        [30.0, 4.0],
    ];
    let port = side[1..].to_vec();
    let starboard = side.iter().rev().skip(1).map(|p| [p[0], -p[1]]).collect();
    let plan = prism(
        [0.0; 3],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        side[0],
        &[
            Go::Cubic(port, vec![0.2, 0.3]),
            Go::Line([30.0, -4.0]),
            Go::Cubic(starboard, vec![0.7, 0.8]),
            Go::Line(side[0]),
        ],
        [0.0, 0.0, 20.0],
    );
    let part = common(&step(), &plan);
    let out = round_sides(&part, 0.5);
    assert!(Analyzer::new(&out, true).unwrap().is_valid(&out).unwrap());
    // By quadrature (`data/tangent_chains_exact.py`); OCCT's is 1.1e-3 less.
    let ((v0, _), (v, _)) = (volume_area(&part), volume_area(&out));
    assert!((v0 - v - 4.100579).abs() < 2e-6, "{}", v0 - v);
}

/// As [`round_top`], but not the edge at the low end.
fn round_sides(part: &Shape, r: f64) -> Shape {
    round_top_where(part, r, |x| x > 1e-6)
}

/// A half post so near a plate's rounded rim that the ball at its foot goes on to the rim on the way
/// round and comes back. The plate's top, which the round reaches the end of twice, falls in two.
#[test]
fn round_that_goes_on_to_the_next_face_and_back() {
    let plate = prism(
        [-10.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [-8.0, 0.0],
        &[
            Go::Line([-8.0, -5.0]),
            Go::Line([2.0, -5.0]),
            Go::Line([2.0, -2.0]),
            Go::Arc([0.0, -2.0], [0.0, 0.0]),
            Go::Line([-8.0, 0.0]),
        ],
        [20.0, 0.0, 0.0],
    );
    let post = prism(
        [0.0, 0.0, -1.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [3.0, -3.9],
        &[
            Go::Arc([0.0, -3.9], [0.0, -0.9]),
            Go::Arc([0.0, -3.9], [-3.0, -3.9]),
            Go::Line([-3.0, -6.0]),
            Go::Line([3.0, -6.0]),
            Go::Line([3.0, -3.9]),
        ],
        [0.0, 0.0, 6.0],
    );
    let front = prism(
        [0.0, 0.0, -9.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-20.0, -3.9],
        &[
            Go::Line([20.0, -3.9]),
            Go::Line([20.0, 9.0]),
            Go::Line([-20.0, 9.0]),
            Go::Line([-20.0, -3.9]),
        ],
        [0.0, 0.0, 20.0],
    );
    let mut both = Fuse::new(plate, post);
    both.build();
    assert!(both.is_done());
    let part = common(both.shape(), &front);
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(&part, ShapeEnum::Edge, &mut m);
    let mut f = MakeFillet::new(part.clone());
    for i in 1..=m.extent() {
        let e: Edge = to_edge(m.find_key(i)).unwrap();
        let (Some(c), a, b) = brep_tool::curve_transformed(&e).unwrap() else {
            panic!("an edge without a curve")
        };
        let m = c.value(0.5 * (a + b)).unwrap();
        if m.z().abs() < 1e-9 && (m.x().hypot(m.y() + 3.9) - 3.0).abs() < 1e-6 {
            f.add_radius(1.0, &e);
        }
    }
    f.build();
    let out = f
        .shape()
        .unwrap_or_else(|e| panic!("{e:?} {:?}", f.last_error()))
        .clone();
    assert!(Analyzer::new(&out, true).unwrap().is_valid(&out).unwrap());
    let ((v0, _), (v, _)) = (volume_area(&part), volume_area(&out));
    // The top in two, and at each of the post's two faces a round on the plate and one on its rim.
    // The volume by quadrature (`data/post_near_a_rounded_rim_exact.py`).
    assert_eq!(faces(&out), faces(&part) + 5);
    assert!((v - v0 - 2.171_832_09).abs() < 1e-7, "{}", v - v0);
}
