// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A ring of rounds that swallows the narrow face it goes round and rolls on the round beyond it:
//! against a closed form (`data/swallowed_face_exact.py`) and quadrature
//! (`data/swallowed_face_uneven.py`). `data/swallowed_face.cpp` does the same with OCCT 8.0.2.

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use occt_bop::Fuse;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_fillet::MakeFillet;
use occt_geom::{Circle, Curve, GeomCurve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::edge as to_edge;
use occt_topo::{top_exp, Edge, IndexedMapOfShape, Shape, ShapeEnum};

/// The prism from `z` to `z + h` over the rectangle of half sides `a` and `b` about (`x`, 0), its
/// corners rounded to `r` outside it.
fn oval(x: f64, (a, b, r): (f64, f64, f64), z: f64, h: f64) -> Shape {
    let (up, along) = (
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    );
    let line = |p: [f64; 2], q: [f64; 2]| {
        let [p, q] = [p, q].map(|p| Pnt::new(x + p[0], p[1], z));
        let e = MakeEdge::from_points(&p, &q).unwrap();
        e.edge().unwrap().clone()
    };
    let mut edges: Vec<Edge> = Vec::new();
    for k in 0..4 {
        let (sx, sy) = [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)][k];
        let ax = Ax2::new(Pnt::new(x + sx * a, sy * b, z), up, along).unwrap();
        let c: HCurve = Arc::new(Curve::Circle(Circle::new(ax, r).unwrap()));
        let from = k as f64 * FRAC_PI_2;
        let e = MakeEdge::curve_params(&c, from, from + FRAC_PI_2).unwrap();
        edges.push(e.edge().unwrap().clone());
        edges.push(match k {
            0 => line([a, b + r], [-a, b + r]),
            1 => line([-a - r, b], [-a - r, -b]),
            2 => line([-a, -b - r], [a, -b - r]),
            _ => line([a + r, -b], [a + r, b]),
        });
    }
    let w = MakeWire::from_edges(&edges).unwrap();
    let ax = Ax3::new(Pnt::new(0.0, 0.0, z), up, along).unwrap();
    let plane: HSurface = Arc::new(Surface::Plane(Plane::new(ax)));
    let f = MakeFace::surface_wire(&plane, w.wire().unwrap(), true).unwrap();
    let f = f.face_result().unwrap().as_shape().clone();
    let p = MakePrism::new(&f, &Vec3::new(0.0, 0.0, h), true, true).unwrap();
    p.shape
}

fn rounded(s: &Shape, r: f64, which: impl Fn(&Pnt) -> bool) -> Shape {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut m);
    let mut f = MakeFillet::new(s.clone());
    for i in 1..=m.extent() {
        let e: Edge = to_edge(m.find_key(i)).unwrap();
        let (Some(c), a, b) = brep_tool::curve_transformed(&e).unwrap() else {
            panic!("an edge without a curve")
        };
        if which(&c.value(0.5 * (a + b)).unwrap()) {
            f.add_radius(r, &e);
        }
    }
    f.build();
    f.shape()
        .unwrap_or_else(|e| panic!("{e:?} {:?}", f.last_error()))
        .clone()
}

/// A plate 3 thick over a post that stands `x` off its middle, 0.8 inside its outline there, the
/// hollow between them rounded to 0.75: before and after the plate's lower edge is rounded to 0.4.
/// Gives how much volume and area go, and the number of faces.
fn lid(x: f64) -> (f64, f64, usize) {
    let outline = (5.0, 3.0, 3.0);
    let post = (5.0 - x, 3.0 - x, 3.0 - 0.8);
    let whole = Fuse::new(oval(0.0, outline, 0.0, 3.0), oval(x, post, -9.0, 9.0));
    let on = |p: &Pnt| p.z().abs() < 1e-9;
    let out = |p: &Pnt| {
        let (dx, dy) = ((p.x().abs() - 5.0).max(0.0), (p.y().abs() - 3.0).max(0.0));
        (dx.hypot(dy) - 3.0).abs() < 1e-6
    };
    let before = rounded(whole.shape(), 0.75, |p| on(p) && !out(p));
    let after = rounded(&before, 0.4, |p| on(p) && out(p));
    assert!(Analyzer::new(&after, true)
        .unwrap()
        .is_valid(&after)
        .unwrap());
    let of = |s: &Shape| {
        let v = brep_gprop::volume_properties_eps(s, 1e-11, false, false).unwrap();
        let a = brep_gprop::surface_properties_eps(s, 1e-11, false).unwrap();
        (v.0.mass(), a.0.mass())
    };
    let ((v0, a0), (v1, a1)) = (of(&before), of(&after));
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(&after, ShapeEnum::Face, &mut m);
    (v0 - v1, a0 - a1, m.extent())
}

/// The post is concentric: the ball changes faces at both sides at once.
#[test]
fn ring_that_swallows_the_strip_beside_a_hollow_round() {
    let (dv, da, faces) = lid(0.0);
    assert!((dv - 1.063352965660).abs() < 1e-7, "volume {dv:.10} less");
    assert!((da - 6.304954298992).abs() < 1e-7, "area {da:.10} less");
    // 2 ends, 8 sides, 8 of the hollow round, 8 of the ring, 8 of the post
    assert_eq!(faces, 34);
}

/// The post stands off the middle: the strip is 0.05 wide at one end and 0.25 at the other, and the
/// ball goes over from face to face at its two contacts in turn.
#[test]
fn ring_that_swallows_a_strip_of_uneven_width() {
    let (dv, _, faces) = lid(0.1);
    assert!((dv - 1.348992226).abs() < 1e-7, "volume {dv:.10} less");
    // (the ring is 14 faces here)
    assert_eq!(faces, 40);
}
