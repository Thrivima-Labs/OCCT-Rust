// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! The hub roots of NIST CTC-05 (R 0.25 in) on its body before any rounds: a flange and hub
//! turned without rounds, fused with a bar whose top is a crown cylinder (r 8 in about
//! z = -5.75 in) cut flat at z = 2.15 in. `data/nist_ctc_05_pre_fillet.brep` is that body.
//!
//! The rounds on the hub/crown edges are rolling-ball blends between two cylinders. Each one is
//! carried past its vertices and cut back to the face it runs into there, as OCCT intersects a
//! blend with the face at its end (ChFi3d_Builder::PerformIntersectionAtEnd).
//!
//! The references are exact, not OCCT's. The ball's centre runs on the intersection of the
//! cylinders x² + y² = (R_hub + r)² and y² + (z - z_c)² = (R_crown + r)². The round is then closed
//! form, S(y_c, s) = C + r · slerp(a, b, s) between the two contact directions, and the faces it
//! changes are integrated by Gauss–Legendre quadrature (`data/nist_ctc_05_exact.py`).
//! OCCT 8.0.2 approximates the round to its own tolerance. Its result for the single crown edge
//! is +0.0233 mm³ and -0.0019 mm² off the exact values, 1.6e-9 and 3.0e-9 relative.

use std::path::Path;

use occt_fillet::MakeFillet;
use occt_geom::GeomCurve;
use occt_gprop::brep_gprop;
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::edge as to_edge;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum};

const IN: f64 = 25.4;

fn pre_fillet_body() -> Shape {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/nist_ctc_05_pre_fillet.brep");
    occt_shapediff::read_file(&p).unwrap()
}

/// The edges of `part` on the hub cylinder above the bar top's lowest point that `take` accepts,
/// given each edge's midpoint.
fn hub_top_edges(part: &Shape, take: impl Fn(f64, f64, f64) -> bool) -> Vec<Edge> {
    let hub = 6.0 * IN;
    let mut out: Vec<Edge> = Vec::new();
    let mut ex = Explorer::find(part, ShapeEnum::Edge);
    while ex.more() {
        let e = to_edge(ex.current()).unwrap();
        ex.next();
        if out.iter().any(|o| o.as_shape().is_same(e.as_shape())) {
            continue;
        }
        let (Some(cv), a, b) = brep_tool::curve_transformed(&e).unwrap() else {
            continue;
        };
        let m = cv.value(0.5 * (a + b)).unwrap();
        let on_hub =
            (m.x().hypot(m.y()) - hub).abs() < 1e-6 && m.z() > 1.6 * IN && m.z() < 2.16 * IN;
        if on_hub && take(m.x(), m.y(), m.z()) {
            out.push(e);
        }
    }
    out
}

/// Volume and area, integrated adaptively: the fixed Gauss rule alone is off by about 1e-9 here.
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

fn face_count(s: &Shape) -> usize {
    let mut m = occt_topo::IndexedMapOfShape::new();
    occt_topo::top_exp::map_shapes(s, ShapeEnum::Face, &mut m);
    m.extent()
}

/// Exact change of volume and area that the single crown round (first quadrant) makes:
/// the round, less the hub and crown strips it covers, plus the bar wall and the flat extended
/// up to it.
const CROWN_ROUND_DV: f64 = 233.166_00;
const CROWN_ROUND_DA: f64 = -59.182_719_4;

#[test]
fn crown_round_runs_into_the_bar_wall_and_the_flat() {
    let part = pre_fillet_body();
    let flat_z = 2.15 * IN;
    let edges = hub_top_edges(&part, |x, y, z| {
        (z - flat_z).abs() > 1e-6 && x > 0.0 && y > 0.0
    });
    assert_eq!(edges.len(), 1, "the crown edge in the first quadrant");
    let mut f = MakeFillet::new(part.clone());
    f.add_radius(0.25 * IN, &edges[0]);
    f.build();
    assert!(f.is_done(), "{:?}", f.last_error());
    let s = f.shape().unwrap().clone();
    let ana = occt_check::Analyzer::new(&s, true).unwrap();
    assert!(
        ana.is_valid(&s).unwrap(),
        "the rounded part is a valid solid"
    );
    // OCCT 8.0.2: the hub, the crown, the flat and the bar wall each stay one face, with the round
    // between them, 19 faces in all.
    assert_eq!(face_count(&s), 19);
    let (v0, a0) = volume_area(&part);
    let (v, a) = volume_area(&s);
    let dv = v - v0;
    let da = a - a0;
    assert!(
        (dv - CROWN_ROUND_DV).abs() <= 1e-9 * v,
        "volume grew by {dv}, exactly {CROWN_ROUND_DV}"
    );
    assert!(
        (da - CROWN_ROUND_DA).abs() <= 1e-9 * a,
        "area changed by {da}, exactly {CROWN_ROUND_DA}"
    );
}

/// The change a set of rounds makes, against the exact one of `data/nist_ctc_05_corners_exact.py`
/// to 1e-7 of itself: 2e-11 of the part's volume.
fn rounds_add(part: &Shape, edges: &[Edge], (dv, da): (f64, f64)) -> Shape {
    let mut f = MakeFillet::new(part.clone());
    for e in edges {
        f.add_radius(0.25 * IN, e);
    }
    f.build();
    assert!(f.is_done(), "{:?}", f.last_error());
    let s = f.shape().unwrap().clone();
    let ana = occt_check::Analyzer::new(&s, true).unwrap();
    assert!(ana.is_valid(&s).unwrap(), "the rounded part is a valid solid");
    let ((v0, a0), (v, a)) = (volume_area(part), volume_area(&s));
    eprintln!("dV {} (exact {dv}), dA {} (exact {da})", v - v0, a - a0);
    assert!((v - v0 - dv).abs() <= 1e-7 * dv.abs(), "volume grew by {}, exactly {dv}", v - v0);
    assert!((a - a0 - da).abs() <= 1e-7 * da.abs(), "area changed by {}, exactly {da}", a - a0);
    s
}

/// All six edges around the bar's top at once: at each end of a flat arc its round and the crown's
/// cross at a few degrees over the crease between flat and crown (ChFi3d_Builder's
/// PerformTwoCornerbyInter). The crossing starts at a point of the hub that both rounds touch, so
/// no Boolean can trim one with the other there; `chfi3d::corner_network` solves for it.
#[test]
fn rounds_around_the_bar_top_cross_over_its_creases() {
    let part = pre_fillet_body();
    let edges = hub_top_edges(&part, |_, _, _| true);
    assert_eq!(edges.len(), 6);
    let s = rounds_add(&part, &edges, (2_281.662_309_685, -688.680_018_401));
    // One face for each round; the faces around them are retrimmed, not split.
    assert_eq!(face_count(&s), 18 + 6);
}

/// Every root of the hub and the bar in one go, the part's ends cut off flat first as on the
/// drawing: creases between two rounds, corners where the crown's rounds cross the upright ones over
/// the bar's top edges, balls where three rounds meet on the flange, ends on the flats, and the
/// hub's seam.
#[test]
fn all_seventeen_roots_at_once() {
    use occt_gp::Pnt;
    let mut part = pre_fillet_body();
    let end = 10.375 * IN;
    for (a, b) in [(end, 300.0), (-300.0, -end)] {
        let (p, q) = (Pnt::new(a, -300.0, -10.0), Pnt::new(b, 300.0, 90.0));
        let off = occt_prim::api::MakeBox::from_corners(&p, &q).solid().unwrap().into_shape();
        part = occt_bop::Cut::new(part, off).shape().clone();
    }
    let hub = 6.0 * IN;
    let mut edges: Vec<Edge> = Vec::new();
    let mut ex = Explorer::find(&part, ShapeEnum::Edge);
    while ex.more() {
        let e = to_edge(ex.current()).unwrap();
        ex.next();
        if edges.iter().any(|o| o.as_shape().is_same(e.as_shape())) {
            continue;
        }
        let (Some(cv), a, b) = brep_tool::curve_transformed(&e).unwrap() else {
            continue;
        };
        let m = cv.value(0.5 * (a + b)).unwrap();
        let on_hub = (m.x().hypot(m.y()) - hub).abs() < 1e-6 && m.z() > IN - 1e-6 && m.z() < 2.16 * IN;
        let bar_foot = (m.z() - IN).abs() < 1e-6 && (m.y().abs() - 2.75 * IN).abs() < 1e-6;
        if on_hub || bar_foot {
            edges.push(e);
        }
    }
    assert_eq!(edges.len(), 17);
    let s = rounds_add(&part, &edges, (12_674.316_647_403, -3_935.309_538_159));
    // The rounds and a ball at each of the four corners on the flange.
    assert_eq!(face_count(&s), face_count(&part) + 17 + 4);
}
