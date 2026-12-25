// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A round that ends in a point, where its two faces and the one it runs out on are tangent, convex
//! corners with a curved face, and a ring of rounds round a post with elliptic corners: against exact
//! values (`data/fading_rounds_exact.py`).
//! `data/fading_rounds.cpp` does the same with OCCT 8.0.2.

use std::sync::Arc;

use occt_bop::{Common, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_fillet::MakeFillet;
use occt_geom::{Curve, Ellipse, GeomCurve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::edge as to_edge;
use occt_topo::{top_exp, Edge, IndexedMapOfShape, Shape, ShapeEnum};

fn common(a: &Shape, b: &Shape) -> Shape {
    let mut c = Common::new(a.clone(), b.clone());
    c.build();
    assert!(c.is_done());
    c.shape().clone()
}

fn volume_area(s: &Shape) -> (f64, f64) {
    let v = brep_gprop::volume_properties_eps(s, 1e-11, false, false).unwrap();
    let a = brep_gprop::surface_properties_eps(s, 1e-11, false).unwrap();
    (v.0.mass(), a.0.mass())
}

fn count(s: &Shape, kind: ShapeEnum) -> usize {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, kind, &mut m);
    m.extent()
}

/// Round the edges whose middles are wanted.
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

/// A block two of whose lower edges are rounded, each by itself: the rounds meet in a mitre that
/// runs out on the floor. The crease from the upright edge down the mitre is rounded less.
#[test]
fn round_that_fades_out_on_the_floor() {
    let block = MakeBox::from_corners(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(10.0, 8.0, 6.0))
        .solid()
        .unwrap()
        .into_shape();
    let mitre = common(
        &rounded(&block, 1.0, |p| p.y() < 1e-9 && p.z() < 1e-9),
        &rounded(&block, 1.0, |p| p.x() < 1e-9 && p.z() < 1e-9),
    );
    let out = rounded(&mitre, 0.6, |p| (p.x() - p.y()).abs() < 1e-6 && p.x() < 1.0);
    assert!(Analyzer::new(&out, true).unwrap().is_valid(&out).unwrap());
    assert_eq!(count(&out, ShapeEnum::Face), 10);
    let ((v0, a0), (v1, a1)) = (volume_area(&mitre), volume_area(&out));
    let (dv, da) = (v0 - v1, a0 - a1);
    assert!((v1 - 475.7963819066).abs() < 1e-7, "volume {v1:.10}");
    assert!((dv - 0.436655316301).abs() < 1e-7, "volume {dv:.10} less");
    assert!((da - 1.584278822966).abs() < 1e-7, "area {da:.10} less");
}

/// A cylinder over a floor and a ramp, with all its edges rounded: at the two ends of the edge
/// between them three rounds meet, one of them along the cylinder and the ramp.
#[test]
fn convex_corners_on_a_curved_wall() {
    let (r, top) = (10.0, 12.0);
    let side = |x: f64, z: f64| Pnt::new(x, -20.0, z);
    let rise = 20.0 * 0.6_f64.tan();
    let at = [
        side(-20.0, 0.0),
        side(0.0, 0.0),
        side(20.0, rise),
        side(20.0, 30.0),
        side(-20.0, 30.0),
    ];
    let edges: Vec<Edge> = (0..5)
        .map(|k| {
            let e = MakeEdge::from_points(&at[k], &at[(k + 1) % 5]).unwrap();
            e.edge().unwrap().clone()
        })
        .collect();
    let w = MakeWire::from_edges(&edges).unwrap();
    let d = |x, y, z| Dir::new(x, y, z).unwrap();
    let ax = Ax3::new(at[0], d(0.0, -1.0, 0.0), d(1.0, 0.0, 0.0)).unwrap();
    let plane: HSurface = Arc::new(Surface::Plane(Plane::new(ax)));
    let f = MakeFace::surface_wire(&plane, w.wire().unwrap(), true).unwrap();
    let f = f.face_result().unwrap().as_shape().clone();
    let over = MakePrism::new(&f, &Vec3::new(0.0, 40.0, 0.0), true, true).unwrap();
    let drum = MakeOneAxis::cylinder(r, top).solid().unwrap().into_shape();
    let drum = common(&drum, &over.shape);
    assert_eq!(count(&drum, ShapeEnum::Face), 4);
    // all but the cylinder's seam
    let out = rounded(&drum, 1.0, |p| {
        !(p.y().abs() < 1e-6 && p.x() > r - 1e-6 && p.z() < top - 1e-6)
    });
    assert!(Analyzer::new(&out, true).unwrap().is_valid(&out).unwrap());
    let (v, a) = volume_area(&out);
    assert!((v - 3290.513243048).abs() < 1e-6, "volume {v:.10}");
    assert!((a - 1230.197290333).abs() < 1e-6, "area {a:.10}");
}

/// A post on a plate, its outline a rectangle whose corners are quarters of ellipses. The plate's top
/// is its bottom moved, which the Boolean leaves as a face whose surface is placed inside it.
#[test]
fn ring_round_a_post_with_elliptic_corners() {
    let d = |x, y, z| Dir::new(x, y, z).unwrap();
    let at = |z| Ax3::new(Pnt::new(0.0, 0.0, z), d(0.0, 0.0, 1.0), d(1.0, 0.0, 0.0)).unwrap();
    let raised = |edges: &[Edge], z: f64, h: f64, copy: bool| {
        let w = MakeWire::from_edges(edges).unwrap();
        let plane: HSurface = Arc::new(Surface::Plane(Plane::new(at(z))));
        let f = MakeFace::surface_wire(&plane, w.wire().unwrap(), true).unwrap();
        let f = f.face_result().unwrap().as_shape().clone();
        MakePrism::new(&f, &Vec3::new(0.0, 0.0, h), copy, true)
            .unwrap()
            .shape
    };
    let line = |a: [f64; 3], b: [f64; 3]| {
        let e = MakeEdge::from_points(&Pnt::new(a[0], a[1], a[2]), &Pnt::new(b[0], b[1], b[2]));
        e.unwrap().edge().unwrap().clone()
    };
    let square = [
        [-20.0, -20.0, 0.0],
        [20.0, -20.0, 0.0],
        [20.0, 20.0, 0.0],
        [-20.0, 20.0, 0.0],
    ];
    let sides: Vec<Edge> = (0..4)
        .map(|k| line(square[k], square[(k + 1) % 4]))
        .collect();
    let plate = raised(&sides, 0.0, 5.0, false);
    // The post's outline: half sides 6 and 4 of its straight parts, corners of half axes 3 and 2.
    let (a, b, p, q, z) = (6.0, 4.0, 3.0, 2.0, 5.0);
    let mut outline = Vec::new();
    for k in 0..4 {
        let (sx, sy) = [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)][k];
        let ax = Ax2::new(
            Pnt::new(sx * a, sy * b, z),
            d(0.0, 0.0, 1.0),
            d(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c: HCurve = Arc::new(Curve::Ellipse(Ellipse::new(ax, p, q).unwrap()));
        let from = k as f64 * std::f64::consts::FRAC_PI_2;
        let e = MakeEdge::curve_params(&c, from, from + std::f64::consts::FRAC_PI_2).unwrap();
        outline.push(e.edge().unwrap().clone());
        outline.push(match k {
            0 => line([a, b + q, z], [-a, b + q, z]),
            1 => line([-a - p, b, z], [-a - p, -b, z]),
            2 => line([-a, -b - q, z], [a, -b - q, z]),
            _ => line([a + p, -b, z], [a + p, b, z]),
        });
    }
    let post = raised(&outline, z, 10.0, true);
    let fuse = Fuse::new(plate, post);
    // Cut out of a larger one, so that nothing but the plate's top tells of the move.
    let mut within =
        MakeBox::from_corners(&Pnt::new(-15.0, -15.0, 1.0), &Pnt::new(15.0, 15.0, 20.0));
    let whole = common(fuse.shape(), &within.solid().unwrap().into_shape());
    let foot = |t: &Pnt| (t.z() - z).abs() < 1e-9 && t.x().abs() < 14.0 && t.y().abs() < 14.0;
    let out = rounded(&whole, 1.0, foot);
    assert!(Analyzer::new(&out, true).unwrap().is_valid(&out).unwrap());
    let ((v0, a0), (v1, a1)) = (volume_area(&whole), volume_area(&out));
    let (dv, da) = (v1 - v0, a1 - a0);
    assert!((dv - 12.290011493909).abs() < 1e-7, "volume {dv:.10} more");
    assert!((da + 23.532825436621).abs() < 1e-7, "area {da:.10} more");
}
