// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Concave rounds that meet each other at sharp corners, against exact values: closed forms, or
//! quadrature of the balls' closed-form envelopes (`data/roof_rounds_exact.py`). Not against OCCT,
//! which approximates each round's surface and the curve two of them cross in.

use std::sync::Arc;

use occt_bop::{Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_fillet::MakeFillet;
use occt_geom::{GeomCurve, HSurface, Plane, Surface};
use occt_gp::{Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::edge as to_edge;
use occt_topo::{top_exp, Edge, IndexedMapOfShape, Shape, ShapeEnum};

fn boxed(a: [f64; 3], b: [f64; 3]) -> Shape {
    MakeBox::from_corners(&Pnt::new(a[0], a[1], a[2]), &Pnt::new(b[0], b[1], b[2]))
        .solid()
        .unwrap()
        .into_shape()
}

/// The planar polygon `pts` (counter-clockwise seen against `n`) swept along `v`.
fn prism(pts: &[[f64; 3]], n: [f64; 3], v: [f64; 3]) -> Shape {
    let p: Vec<Pnt> = pts.iter().map(|q| Pnt::new(q[0], q[1], q[2])).collect();
    let edges: Vec<Edge> = (0..p.len())
        .map(|k| {
            MakeEdge::from_points(&p[k], &p[(k + 1) % p.len()])
                .unwrap()
                .edge()
                .unwrap()
                .clone()
        })
        .collect();
    let wire = MakeWire::from_edges(&edges)
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let x = Vec3::from_points(&p[0], &p[1]).normalized().unwrap();
    let ax = Ax3::new(
        p[0],
        Dir::new(n[0], n[1], n[2]).unwrap(),
        Dir::from_vec(x).unwrap(),
    )
    .unwrap();
    let pl: HSurface = Arc::new(Surface::Plane(Plane::new(ax)));
    let face = MakeFace::surface_wire(&pl, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    MakePrism::new(face.as_shape(), &Vec3::new(v[0], v[1], v[2]), true, true)
        .unwrap()
        .shape
        .clone()
}

/// The edges whose middle `take` accepts.
fn edges(part: &Shape, take: impl Fn([f64; 3]) -> bool) -> Vec<Edge> {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(part, ShapeEnum::Edge, &mut m);
    (1..=m.extent())
        .map(|i| to_edge(m.find_key(i)).unwrap())
        .filter(|e| {
            let (Some(c), a, b) = brep_tool::curve_transformed(e).unwrap() else {
                return false;
            };
            let p = c.value(0.5 * (a + b)).unwrap();
            take([p.x(), p.y(), p.z()])
        })
        .collect()
}

fn fillet(part: &Shape, edges: &[Edge], r: f64) -> MakeFillet {
    let mut f = MakeFillet::new(part.clone());
    for e in edges {
        f.add_radius(r, e);
    }
    f.build();
    f
}

fn volume_area(s: &Shape) -> (f64, f64) {
    let v = brep_gprop::volume_properties_eps(s, 1e-13, false, false)
        .unwrap()
        .0
        .mass();
    let a = brep_gprop::surface_properties_eps(s, 1e-13, false)
        .unwrap()
        .0
        .mass();
    (v, a)
}

fn count(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

/// Round, and compare the change with the exact one, to `tol` of the change itself.
fn check(part: &Shape, es: &[Edge], r: f64, (dv, da): (f64, f64), tol: f64) -> Shape {
    let f = fillet(part, es, r);
    assert!(f.is_done(), "{:?}", f.last_error());
    let s = f.shape().unwrap().clone();
    assert!(occt_check::Analyzer::new(&s, true)
        .unwrap()
        .is_valid(&s)
        .unwrap());
    let ((v0, a0), (v, a)) = (volume_area(part), volume_area(&s));
    eprintln!("dV {} (exact {dv}), dA {} (exact {da})", v - v0, a - a0);
    assert!(
        (v - v0 - dv).abs() <= tol * dv.abs(),
        "volume grew by {}, exactly {dv}",
        v - v0
    );
    assert!(
        (a - a0 - da).abs() <= tol * da.abs(),
        "area changed by {}, exactly {da}",
        a - a0
    );
    s
}

const HUB: f64 = 20.0;

/// A bar across a round hub, its roof flat on one side of a crease and falling away at 8 degrees on
/// the other.
fn roofed_bar() -> Shape {
    let hub = MakeOneAxis::cylinder(HUB, 30.0)
        .solid()
        .unwrap()
        .into_shape();
    let drop = 9.0 * 8f64.to_radians().tan();
    let bar = prism(
        &[
            [-40.0, -9.0, 0.0],
            [-40.0, 9.0, 0.0],
            [-40.0, 9.0, 10.0 - drop],
            [-40.0, 0.0, 10.0],
            [-40.0, -9.0, 10.0],
        ],
        [1.0, 0.0, 0.0],
        [80.0, 0.0, 0.0],
    );
    Fuse::new(hub, bar).shape().clone()
}

fn roof_edges(part: &Shape) -> Vec<Edge> {
    edges(part, |p| {
        (p[0].hypot(p[1]) - HUB).abs() < 1e-6 && p[2] > 8.0 && p[2] < 10.5 && p[1].abs() < 8.9
    })
}

/// `data/roof_rounds_exact.py`.
const ROOF_DV: f64 = 31.011_347_930;
const ROOF_DA: f64 = -27.473_134_718;

#[test]
fn rounds_crossing_at_eight_degrees_over_a_crease() {
    let part = roofed_bar();
    let es = roof_edges(&part);
    assert_eq!(
        es.len(),
        4,
        "a flat and a sloping edge on each side of the hub"
    );
    let s = check(&part, &es, 2.0, (ROOF_DV, ROOF_DA), 1e-7);
    // One face for each round and no other: the faces around are retrimmed, not split.
    assert_eq!(
        count(&s, ShapeEnum::Face),
        count(&part, ShapeEnum::Face) + 4
    );
}

#[test]
fn history_names_the_round_of_each_edge() {
    let part = roofed_bar();
    let es = roof_edges(&part);
    let f = fillet(&part, &es, 2.0);
    let s = f.shape().unwrap().clone();
    let mut faces = IndexedMapOfShape::new();
    top_exp::map_shapes(&s, ShapeEnum::Face, &mut faces);
    let mut rounds = IndexedMapOfShape::new();
    for e in &es {
        let g = f.generated(e.as_shape()).to_vec();
        assert_eq!(g.len(), 1);
        assert_ne!(
            faces.find_index(&g[0]),
            0,
            "the round is a face of the result"
        );
        rounds.add(&g[0]);
    }
    assert_eq!(rounds.extent(), 4);
}

/// A wedge of 60, 70 and 50 degrees on a plate: at each corner two straight rounds cross in the
/// plane that halves it, however sharp it is.
#[test]
fn rounds_around_a_wedge_meet_in_mitres() {
    let r = 3.0;
    let c = 40.0;
    let (a, b) = (60f64.to_radians(), 70f64.to_radians());
    let g = std::f64::consts::PI - a - b;
    let (sa, sb) = (c * a.sin() / g.sin(), c * b.sin() / g.sin());
    let tri = [
        [0.0, 0.0, 0.0],
        [c, 0.0, 0.0],
        [sb * a.cos(), sb * a.sin(), 0.0],
    ];
    let wedge = prism(&tri, [0.0, 0.0, 1.0], [0.0, 0.0, 25.0]);
    let part = Fuse::new(boxed([-30.0, -30.0, -5.0], [70.0, 60.0, 0.0]), wedge)
        .shape()
        .clone();
    let es = edges(&part, |p| {
        p[2].abs() < 1e-9 && p[0] > -20.0 && p[0] < 60.0 && p[1] > -20.0 && p[1] < 50.0
    });
    assert_eq!(es.len(), 3);
    // At the height z the outline stands off by d(z) = r - sqrt(r^2 - (r - z)^2), and its corners
    // stay sharp: its area grows by L d + K d^2, its length by 2 K d.
    let l = c + sa + sb;
    let k: f64 = [a, b, g].iter().map(|t| 1.0 / (0.5 * t).tan()).sum();
    let q = std::f64::consts::PI / 4.0;
    let (i1, i2) = (r * r * (1.0 - q), r.powi(3) * (5.0 / 3.0 - 2.0 * q));
    let dv = l * i1 + k * i2;
    // The arc at the height angle t stands off by r (1 - cos t).
    let rounds = r * (l * 2.0 * q + 2.0 * k * r * (2.0 * q - 1.0));
    let da = rounds - l * r - (l * r + k * r * r);
    check(&part, &es, r, (dv, da), 1e-9);
}

/// A pocket with leaning walls: at its floor's corners three rounds meet around one ball, and its
/// four upright rounds run out through the top.
#[test]
fn rounds_meet_around_a_ball_in_a_leaning_pocket() {
    let r = 2.0;
    let base = [
        [0.0, 0.0, -12.0],
        [24.0, 0.0, -12.0],
        [30.0, 18.0, -12.0],
        [6.0, 18.0, -12.0],
    ];
    let lean = [4.0, 3.0, 20.0];
    let pocket = prism(&base, [0.0, 0.0, 1.0], lean);
    let part = Cut::new(boxed([-20.0, -20.0, -30.0], [60.0, 50.0, 0.0]), pocket)
        .shape()
        .clone();
    let es = edges(&part, |p| {
        p[2] < -1e-6 && p[2] > -29.0 && p[0] > -19.0 && p[0] < 59.0 && p[1] > -19.0 && p[1] < 49.0
    });
    assert_eq!(es.len(), 8);

    // The rounded pocket is every ball of radius r inside it. Under the plane z = r - 12 its corners
    // are pieces around a ball's centre; above, each upright round is a cylinder along `lean`.
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let unit = |a: [f64; 3]| {
        let n = dot(a, a).sqrt();
        [a[0] / n, a[1] / n, a[2] / n]
    };
    let down = [0.0, 0.0, -1.0];
    // Outward normals of the walls, wall k over the floor's side k.
    let wall: Vec<[f64; 3]> = (0..4)
        .map(|k| unit(cross(sub(base[(k + 1) % 4], base[k]), lean)))
        .collect();
    // The ball's centre at floor corner k, seen from the corner.
    let solve = |k: usize| -> [f64; 3] {
        // Along the lean by h, inwards along the two sides by s and t.
        let (p, q) = (wall[(k + 3) % 4], wall[k]);
        let u = unit(sub(base[(k + 1) % 4], base[k]));
        let v = unit(sub(base[(k + 3) % 4], base[k]));
        let l = unit(lean);
        let h = r / l[2];
        // Wall k holds u and l, the wall before it v and l.
        let (s, t) = (-r / dot(p, u), -r / dot(q, v));
        [0, 1, 2].map(|i| h * l[i] + s * u[i] + t * v[i])
    };
    // Between two planes of outward normals m, n: the section's corner less its sector, and the
    // lengths along the planes less the arc.
    let turn = |m: [f64; 3], n: [f64; 3]| dot(m, n).acos();
    let strip = |phi: f64| r * r * ((0.5 * phi).tan() - 0.5 * phi);
    let ring = |phi: f64| r * (phi - 2.0 * (0.5 * phi).tan());
    let (mut dv, mut da) = (0.0, 0.0);
    let l = unit(lean);
    for k in 0..4 {
        let (p, q) = (wall[(k + 3) % 4], wall[k]);
        let c = solve(k);
        let u = unit(sub(base[(k + 1) % 4], base[k]));
        let v = unit(sub(base[(k + 3) % 4], base[k]));
        // The corner piece: three kites' pyramids over the faces, less the ball's sector.
        let foot = |n: [f64; 3]| [0, 1, 2].map(|i| c[i] + r * n[i]);
        let along = |e: [f64; 3]| {
            let d = dot(c, e);
            [d * e[0], d * e[1], d * e[2]]
        };
        let (eu, ev, el) = (along(u), along(v), along(l));
        let kite = |a: [f64; 3], f: [f64; 3], b: [f64; 3], n: [f64; 3]| {
            0.5 * (dot(cross(a, f), n).abs() + dot(cross(f, b), n).abs())
        };
        let kites =
            kite(eu, foot(down), ev, down) + kite(eu, foot(q), el, q) + kite(ev, foot(p), el, p);
        let omega = {
            let t = dot(down, cross(p, q)).abs();
            2.0 * t.atan2(1.0 + dot(down, p) + dot(p, q) + dot(q, down))
        };
        dv += r * kites / 3.0 - r.powi(3) * omega / 3.0;
        da += r * r * omega - kites;
        // The floor round along side k, between its two balls' centres.
        let next = solve((k + 1) % 4);
        let side = sub(base[(k + 1) % 4], base[k]);
        let len = dot(side, u) - dot(c, u) + dot(next, u);
        let phi = turn(down, q);
        dv += len * strip(phi);
        da += len * ring(phi);
        // The upright round, from its ball to the top 12 over the corner, which cuts it aslant: its
        // volume is its section by the height over that section's centre of area.
        let phi = turn(p, q);
        let (sv, w) = (strip(phi), 0.5 * phi);
        let m = unit([p[0] + q[0], p[1] + q[1], p[2] + q[2]]);
        // The strip is a kite less a sector; their centres of area from the axis, along m.
        let (kite_c, sector_c) = (
            r * (w.cos() + 1.0 / w.cos()) / 3.0,
            2.0 * r * w.sin() / (3.0 * w),
        );
        let centre = r * r * (w.tan() * kite_c - w * sector_c) / sv;
        let up = (12.0 - c[2]) / l[2] - centre * m[2] / l[2];
        dv += sv * up;
        // The faces: the round's own area ends at the slanting top, and so do the walls' strips.
        let arc_c = r * w.sin() / w;
        let round = r * phi * ((12.0 - c[2]) / l[2] - arc_c * m[2] / l[2]);
        let tan = r * w.tan();
        let mut walls = 0.0;
        for n in [p, q] {
            let e = foot(n);
            let mid = [0, 1, 2].map(|i| 0.5 * (e[i] + el[i]));
            walls += tan * (12.0 - mid[2]) / l[2];
        }
        // The top loses the strip's slanting section.
        da += round - walls + sv / l[2];
    }
    let s = check(&part, &es, r, (dv, da), 1e-9);
    assert_eq!(
        count(&s, ShapeEnum::Face),
        count(&part, ShapeEnum::Face) + 8 + 4
    );
}

/// The ball of the wide end does not fit between the crease and the wall: no round, and a reason.
#[test]
fn a_radius_too_big_for_the_faces_is_refused() {
    let part = roofed_bar();
    let f = fillet(&part, &roof_edges(&part), 25.0);
    assert!(!f.is_done());
    assert!(f.last_error().is_some());
}

/// A pin on the flat, under the round: it would be swallowed.
#[test]
fn a_round_over_a_pin_is_refused() {
    let part = roofed_bar();
    let pin = boxed([20.5, -5.5, 9.0], [21.2, -5.0, 10.4]);
    let part = Fuse::new(part, pin).shape().clone();
    let es: Vec<Edge> = roof_edges(&part);
    assert_eq!(es.len(), 4);
    let f = fillet(&part, &es, 2.0);
    assert!(!f.is_done(), "the pin stands where the round goes");
    let e = format!("{}", f.last_error().unwrap());
    assert!(e.contains("covers a hole"), "{e}");
}

/// An arm that stands on the flat clear of the round and reaches back over it. Its near corner is
/// 20.98 from the hub's axis, where the round is 2 - sqrt(4 - 1.02^2) = 0.28 high: the arm dips
/// into the round by 0.08, then clears it by 0.07.
#[test]
fn a_round_into_an_overhanging_arm_is_refused() {
    let with_arm = |under: f64| {
        let post = boxed([25.0, -6.0, 9.0], [27.0, -4.0, 14.0]);
        let arm = boxed([20.6, -6.0, under], [26.0, -4.0, 14.0]);
        Fuse::new(Fuse::new(roofed_bar(), post).shape().clone(), arm)
            .shape()
            .clone()
    };
    let part = with_arm(10.2);
    let es = roof_edges(&part);
    assert_eq!(es.len(), 4);
    let f = fillet(&part, &es, 2.0);
    assert!(!f.is_done(), "the arm is in the way");
    let e = format!("{}", f.last_error().unwrap());
    assert!(e.contains("runs into another part"), "{e}");
    let part = with_arm(10.35);
    check(&part, &roof_edges(&part), 2.0, (ROOF_DV, ROOF_DA), 1e-7);
}
