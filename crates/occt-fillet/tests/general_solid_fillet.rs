// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Integration tests for the general analytical solid fillet & chamfer builder:
//! validates exact analytical volumes, `occt_check::Analyzer::is_valid()`,
//! history tracking (`generated`/`modified`), and error handling on real-world non-box solids.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_bop::{Cut, Fuse};
use occt_brepadaptor::BRepAdaptorCurve;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_fillet::{MakeChamfer, MakeFillet};
use occt_geom::{CurveType, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{Edge, Explorer, Face, IndexedMapOfShape, Shape, ShapeEnum};

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .expect("volume_properties")
        .mass()
}

fn assert_valid(label: &str, s: &Shape) {
    let ana = Analyzer::new(s, true).unwrap_or_else(|e| panic!("{label}: Analyzer::new failed: {e}"));
    let ok = ana.is_valid(s).unwrap_or_else(|e| panic!("{label}: is_valid failed: {e}"));
    if !ok {
        let mut details = Vec::new();
        for i in 1..=ana.extent() {
            if let Some(r) = ana.result_at(i) {
                let k = ana.find_key(i);
                for st in r.status() {
                    if *st != occt_check::Status::NoError {
                        let msg = format!("{:?}:{:?}", k.shape_type(), st);
                        if !details.contains(&msg) {
                            details.push(msg);
                        }
                    }
                }
            }
        }
        panic!("{label}: BRepCheck failed: {details:?}");
    }
}

fn assert_vol(label: &str, s: &Shape, expected: f64, tol: f64) {
    let got = volume(s);
    let err = (got - expected).abs();
    assert!(
        err < tol,
        "{label}: volume mismatch: got {got:.9}, expected {expected:.9}, diff {err:.3e} >= {tol:.3e}"
    );
}

fn all_edges(s: &Shape) -> Vec<Edge> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_edge(map.find_key(i)).ok())
        .filter(|e| !brep_tool::degenerated(e))
        .collect()
}

fn all_faces(s: &Shape) -> Vec<Face> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_face(map.find_key(i)).ok())
        .collect()
}

fn extrude_xy_polygon(pts: &[(f64, f64)], height: f64) -> Shape {
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let (x1, y1) = pts[i];
        let (x2, y2) = pts[(i + 1) % pts.len()];
        let p1 = Pnt::new(x1, y1, 0.0);
        let p2 = Pnt::new(x2, y2, 0.0);
        let e = MakeEdge::from_points(&p1, &p2)
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    let w = mw.wire().unwrap().clone();
    let ax3 = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
    let pln = Arc::new(Surface::Plane(Plane::new(ax3)));
    let f = MakeFace::surface_wire(&pln, &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    MakePrism::new(f.as_shape(), &Vec3::new(0.0, 0.0, height), false, true)
        .unwrap()
        .shape
}

fn make_plate_with_hole(w: f64, d: f64, h: f64, r_hole: f64) -> Shape {
    let plate = MakeBox::new(w, d, h).solid().unwrap().as_shape().clone();
    let ax2 = Ax2::new(
        Pnt::new(w * 0.5, d * 0.5, -2.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let cyl = MakeOneAxis::cylinder_axes(ax2, r_hole, h + 4.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let cut = Cut::new(plate, cyl);
    assert!(cut.is_done() && !cut.has_errors());
    cut.shape().clone()
}

fn find_circle_edge(s: &Shape, z: f64, r: f64) -> Edge {
    for e in all_edges(s) {
        if let Ok(bac) = BRepAdaptorCurve::new(&e) {
            if bac.get_type() == CurveType::Circle {
                let c = bac.circle().unwrap();
                if (c.location().z() - z).abs() < 1e-4 && (c.radius() - r).abs() < 1e-4 {
                    return e;
                }
            }
        }
    }
    panic!("circle edge at z={z}, r={r} not found");
}

fn find_line_edge_at_xy(s: &Shape, x: f64, y: f64) -> Edge {
    for e in all_edges(s) {
        if let Ok(bac) = BRepAdaptorCurve::new(&e) {
            if bac.get_type() == CurveType::Line {
                let p0 = bac.d0(bac.first_parameter()).unwrap();
                let p1 = bac.d0(bac.last_parameter()).unwrap();
                if (p0.x() - x).abs() < 1e-4
                    && (p0.y() - y).abs() < 1e-4
                    && (p1.x() - x).abs() < 1e-4
                    && (p1.y() - y).abs() < 1e-4
                {
                    return e;
                }
            }
        }
    }
    panic!("vertical line edge at ({x}, {y}) not found");
}

fn find_plane_face_z(s: &Shape, z: f64) -> Face {
    for f in all_faces(s) {
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
        let mut any = false;
        let mut all_z = true;
        while ex.more() {
            any = true;
            let v = occt_topo::topods::vertex(ex.current()).unwrap();
            if (brep_tool::pnt(&v).z() - z).abs() > 1e-4 {
                all_z = false;
                break;
            }
            ex.next();
        }
        if any && all_z {
            return f;
        }
    }
    panic!("plane face at z={z} not found");
}

/// Exact volume removed by a quarter-circle hole-rim fillet (or added by a boss-base fillet)
/// on a circular edge of radius `r_cyl` with fillet radius `r`.
fn vol_torus_spandrel_outer(r_cyl: f64, r: f64) -> f64 {
    2.0 * PI * r * r * (r_cyl * (1.0 - PI / 4.0) + r * (5.0 / 6.0 - PI / 4.0))
}

/// Exact volume removed by an outer cylinder-rim fillet on radius `r_cyl` with fillet radius `r`.
fn vol_torus_spandrel_inner(r_cyl: f64, r: f64) -> f64 {
    2.0 * PI * r * r * (r_cyl * (1.0 - PI / 4.0) - r * (5.0 / 6.0 - PI / 4.0))
}

#[test]
fn plate_with_hole_vertical_outer_corners_fillet() {
    let (w, d, h, r_hole) = (40.0, 30.0, 10.0, 6.0);
    let plate = make_plate_with_hole(w, d, h, r_hole);
    let v_base = w * d * h - PI * r_hole * r_hole * h;
    assert_vol("plate_base", &plate, v_base, 1e-5);

    let corners = [(0.0, 0.0), (w, 0.0), (w, d), (0.0, d)];
    let edges: Vec<Edge> = corners
        .iter()
        .map(|&(x, y)| find_line_edge_at_xy(&plate, x, y))
        .collect();

    let r = 3.0;
    let mut mk = MakeFillet::new(plate);
    for e in &edges {
        mk.add_radius(r, e);
    }
    mk.build();
    assert!(mk.is_done(), "fillet failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();

    assert_valid("plate_4_vertical_corners", res);
    let expected = v_base - 4.0 * r * r * (1.0 - PI / 4.0) * h;
    assert_vol("plate_4_vertical_corners", res, expected, 1e-4);

    for e in &edges {
        assert!(
            !mk.generated(e.as_shape()).is_empty(),
            "expected generated fillet face for vertical corner edge"
        );
    }
}

#[test]
fn plate_with_hole_rim_fillet_and_chamfer() {
    let (w, d, h, r_hole) = (40.0, 30.0, 10.0, 6.0);
    let plate = make_plate_with_hole(w, d, h, r_hole);
    let v_base = w * d * h - PI * r_hole * r_hole * h;

    // 1. Fillet top circular hole rim (convex plane-cylinder hole lip)
    {
        let rim = find_circle_edge(&plate, h, r_hole);
        let r = 2.0;
        let mut mk = MakeFillet::new(plate.clone());
        mk.add_radius(r, &rim);
        mk.build();
        assert!(mk.is_done(), "hole rim fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();

        assert_valid("hole_rim_fillet", res);
        let expected = v_base - vol_torus_spandrel_outer(r_hole, r);
        assert_vol("hole_rim_fillet", res, expected, 1e-4);
        assert!(!mk.generated(rim.as_shape()).is_empty());
    }

    // 2. Chamfer top circular hole rim with two-distance (d_plane = 1.5, d_cyl = 2.5)
    {
        let rim = find_circle_edge(&plate, h, r_hole);
        let top_face = find_plane_face_z(&plate, h);
        let (dp, dc) = (1.5, 2.5);
        let mut mk = MakeChamfer::new(plate.clone());
        mk.add_two_dist(dp, dc, &rim, &top_face);
        mk.build();
        assert!(mk.is_done(), "hole rim chamfer failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();

        assert_valid("hole_rim_chamfer_twodist", res);
        let expected = v_base - PI * dp * dc * (r_hole + dp / 3.0);
        assert_vol("hole_rim_chamfer_twodist", res, expected, 1e-4);
        assert!(!mk.generated(rim.as_shape()).is_empty());
    }
}

#[test]
fn l_bracket_concave_fillet_and_convex_chamfer() {
    let h = 10.0;
    let pts = [
        (0.0, 0.0),
        (30.0, 0.0),
        (30.0, 10.0),
        (10.0, 10.0),
        (10.0, 25.0),
        (0.0, 25.0),
    ];
    let bracket = extrude_xy_polygon(&pts, h);
    let v_base = 450.0 * h;
    assert_vol("l_bracket_base", &bracket, v_base, 1e-5);

    // 1. Concave inner corner fillet at (10, 10)
    let e_inner = find_line_edge_at_xy(&bracket, 10.0, 10.0);
    let r_in = 3.0;
    let mut mk_fil = MakeFillet::new(bracket.clone());
    mk_fil.add_radius(r_in, &e_inner);
    mk_fil.build();
    assert!(mk_fil.is_done(), "concave L-bracket fillet failed: {:?}", mk_fil.last_error());
    let fil_shape = mk_fil.shape().unwrap().clone();
    assert_valid("l_bracket_concave_fillet", &fil_shape);
    let v_after_fil = v_base + r_in * r_in * (1.0 - PI / 4.0) * h;
    assert_vol("l_bracket_concave_fillet", &fil_shape, v_after_fil, 1e-4);
    assert!(!mk_fil.generated(e_inner.as_shape()).is_empty());

    // 2. Convex outer corner chamfer at (0, 0) on top of the filleted L-bracket
    let e_outer = find_line_edge_at_xy(&fil_shape, 0.0, 0.0);
    let d_ch = 4.0;
    let mut mk_ch = MakeChamfer::new(fil_shape);
    mk_ch.add_sym(d_ch, &e_outer);
    mk_ch.build();
    assert!(mk_ch.is_done(), "convex L-bracket chamfer failed: {:?}", mk_ch.last_error());
    let ch_shape = mk_ch.shape().unwrap();
    assert_valid("l_bracket_fillet_then_chamfer", ch_shape);
    let v_after_ch = v_after_fil - 0.5 * d_ch * d_ch * h;
    assert_vol("l_bracket_fillet_then_chamfer", ch_shape, v_after_ch, 1e-4);
    assert!(!mk_ch.generated(e_outer.as_shape()).is_empty());

    // 3. Mixed concave + convex fillet in a single MakeFillet call
    let e_in2 = find_line_edge_at_xy(&bracket, 10.0, 10.0);
    let e_out2 = find_line_edge_at_xy(&bracket, 0.0, 0.0);
    let mut mk_mix = MakeFillet::new(bracket);
    mk_mix.add_radius(3.0, &e_in2);
    mk_mix.add_radius(2.0, &e_out2);
    mk_mix.build();
    assert!(mk_mix.is_done(), "mixed L-bracket fillet failed: {:?}", mk_mix.last_error());
    let mix_shape = mk_mix.shape().unwrap();
    assert_valid("l_bracket_mixed_fillet", mix_shape);
    let v_mix = v_base + (9.0 - 4.0) * (1.0 - PI / 4.0) * h;
    assert_vol("l_bracket_mixed_fillet", mix_shape, v_mix, 1e-4);
}

#[test]
fn tube_outer_fillet_and_inner_chamfer() {
    let (r_out, r_in, h) = (12.0, 6.0, 20.0);
    let ax_out = Ax2::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let ax_in = Ax2::new(
        Pnt::new(0.0, 0.0, -2.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let c_out = MakeOneAxis::cylinder_axes(ax_out, r_out, h).solid().unwrap().as_shape().clone();
    let c_in = MakeOneAxis::cylinder_axes(ax_in, r_in, h + 4.0).solid().unwrap().as_shape().clone();
    let cut = Cut::new(c_out, c_in);
    assert!(cut.is_done() && !cut.has_errors());
    let tube = cut.shape().clone();
    let v_base = PI * (r_out * r_out - r_in * r_in) * h;
    assert_vol("tube_base", &tube, v_base, 1e-4);

    // 1. Multi-edge fillet: BOTH top outer rim (r=2.0) and top inner rim (r=1.5) in ONE op
    {
        let e_top_out = find_circle_edge(&tube, h, r_out);
        let e_top_in = find_circle_edge(&tube, h, r_in);
        let mut mk = MakeFillet::new(tube.clone());
        mk.add_radius(2.0, &e_top_out);
        mk.add_radius(1.5, &e_top_in);
        mk.build();
        assert!(mk.is_done(), "tube dual rim fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("tube_dual_rim_fillet", res);
        let expected = v_base
            - vol_torus_spandrel_inner(r_out, 2.0)
            - vol_torus_spandrel_outer(r_in, 1.5);
        assert_vol("tube_dual_rim_fillet", res, expected, 1e-3);
    }

    // 2. Fillet top outer rim (r=2.0), then chamfer top inner hole rim (d=1.5)
    {
        let e_top_out = find_circle_edge(&tube, h, r_out);
        let mut mk_f = MakeFillet::new(tube);
        mk_f.add_radius(2.0, &e_top_out);
        mk_f.build();
        assert!(mk_f.is_done(), "tube outer rim fillet failed: {:?}", mk_f.last_error());
        let after_fil = mk_f.shape().unwrap().clone();
        assert_valid("tube_outer_fillet", &after_fil);

        let e_top_in = find_circle_edge(&after_fil, h, r_in);
        let d = 1.5;
        let mut mk_c = MakeChamfer::new(after_fil);
        mk_c.add_sym(d, &e_top_in);
        mk_c.build();
        assert!(mk_c.is_done(), "tube inner rim chamfer failed: {:?}", mk_c.last_error());
        let res = mk_c.shape().unwrap();
        assert_valid("tube_outer_fillet_inner_chamfer", res);
        let expected = v_base
            - vol_torus_spandrel_inner(r_out, 2.0)
            - PI * d * d * (r_in + d / 3.0);
        assert_vol("tube_outer_fillet_inner_chamfer", res, expected, 1e-3);
    }
}

#[test]
fn boss_on_plate_multi_edge_concave_base_and_convex_top_fillet() {
    let (w, d, h_plate) = (30.0, 30.0, 8.0);
    let (r_boss, h_boss) = (7.0, 12.0);
    let plate = MakeBox::new(w, d, h_plate).solid().unwrap().as_shape().clone();
    let ax_boss = Ax2::new(
        Pnt::new(w * 0.5, d * 0.5, h_plate),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let boss = MakeOneAxis::cylinder_axes(ax_boss, r_boss, h_boss)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let fused = Fuse::new(plate, boss);
    assert!(fused.is_done() && !fused.has_errors());
    let solid = fused.shape().clone();
    let v_base = w * d * h_plate + PI * r_boss * r_boss * h_boss;
    assert_vol("boss_on_plate_base", &solid, v_base, 1e-4);

    let e_base = find_circle_edge(&solid, h_plate, r_boss);
    let e_top = find_circle_edge(&solid, h_plate + h_boss, r_boss);
    let (r_base, r_top) = (2.0, 1.5);

    let mut mk = MakeFillet::new(solid);
    mk.add_radius(r_base, &e_base);
    mk.add_radius(r_top, &e_top);
    mk.build();
    assert!(mk.is_done(), "boss multi-edge fillet failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();

    assert_valid("boss_on_plate_dual_fillet", res);
    let expected = v_base
        + vol_torus_spandrel_outer(r_boss, r_base)
        - vol_torus_spandrel_inner(r_boss, r_top);
    assert_vol("boss_on_plate_dual_fillet", res, expected, 1e-3);
    assert!(!mk.generated(e_base.as_shape()).is_empty());
    assert!(!mk.generated(e_top.as_shape()).is_empty());
}

#[test]
fn hex_prism_non_90_deg_fillet_and_chamfer() {
    let (r_hex, h) = (15.0, 12.0);
    let pts: Vec<(f64, f64)> = (0..6)
        .map(|k| {
            let ang = (k as f64) * PI / 3.0;
            (r_hex * ang.cos(), r_hex * ang.sin())
        })
        .collect();
    let hex = extrude_xy_polygon(&pts, h);
    let v_base = 1.5 * 3.0_f64.sqrt() * r_hex * r_hex * h;
    assert_vol("hex_base", &hex, v_base, 1e-4);

    let vert_edges: Vec<Edge> = pts
        .iter()
        .map(|&(x, y)| find_line_edge_at_xy(&hex, x, y))
        .collect();

    // 1. Fillet all 6 vertical 120-degree corners (r = 2.0)
    {
        let r = 2.0;
        let mut mk = MakeFillet::new(hex.clone());
        for e in &vert_edges {
            mk.add_radius(r, e);
        }
        mk.build();
        assert!(mk.is_done(), "hex fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("hex_6_fillet", res);
        let expected = v_base - 6.0 * h * r * r * (1.0 / 3.0_f64.sqrt() - PI / 6.0);
        assert_vol("hex_6_fillet", res, expected, 1e-3);
    }

    // 2. Chamfer all 6 vertical 120-degree corners (d = 2.0 sym)
    {
        let d = 2.0;
        let mut mk = MakeChamfer::new(hex);
        for e in &vert_edges {
            mk.add_sym(d, e);
        }
        mk.build();
        assert!(mk.is_done(), "hex chamfer failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("hex_6_chamfer", res);
        let expected = v_base - 6.0 * h * (3.0_f64.sqrt() / 4.0) * d * d;
        assert_vol("hex_6_chamfer", res, expected, 1e-3);
    }
}

#[test]
fn plate_with_hole_connected_top_perimeter_chain_and_error_handling() {
    let (w, d, h, r_hole) = (30.0, 20.0, 10.0, 4.0);
    let plate = make_plate_with_hole(w, d, h, r_hole);
    let v_base = w * d * h - PI * r_hole * r_hole * h;

    // Collect the 4 straight outer edges on the top face z = h.
    let top_edges: Vec<Edge> = all_edges(&plate)
        .into_iter()
        .filter(|e| {
            let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
            if bac.get_type() != CurveType::Line {
                return false;
            }
            let p0 = bac.d0(bac.first_parameter()).unwrap();
            let p1 = bac.d0(bac.last_parameter()).unwrap();
            (p0.z() - h).abs() < 1e-4 && (p1.z() - h).abs() < 1e-4
        })
        .collect();
    assert_eq!(top_edges.len(), 4);

    // 1. Fillet all 4 connected top perimeter edges (Steinmetz mitered corners)
    let r = 2.0;
    let mut mk = MakeFillet::new(plate.clone());
    for e in &top_edges {
        mk.add_radius(r, e);
    }
    mk.build();
    assert!(mk.is_done(), "connected top perimeter fillet failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();
    assert_valid("plate_connected_top_perimeter", res);
    let straight_len = 2.0 * (w - 2.0 * r) + 2.0 * (d - 2.0 * r);
    let v_removed = straight_len * r * r * (1.0 - PI / 4.0) + 4.0 * (r * r * r / 3.0);
    assert_vol("plate_connected_top_perimeter", res, v_base - v_removed, 1e-3);

    // 2. Radius too large returns clean error (does not corrupt solid or panic)
    let mut mk_bad = MakeFillet::new(plate);
    mk_bad.add_radius(50.0, &top_edges[0]);
    mk_bad.build();
    assert!(!mk_bad.is_done(), "expected error for radius exceeding plate thickness");
}

#[test]
fn stepped_shaft_three_rims_in_one_fillet() {
    let (r1, h1) = (10.0, 15.0);
    let (r2, h2) = (6.0, 15.0);
    let ax1 = Ax2::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let ax2 = Ax2::new(
        Pnt::new(0.0, 0.0, h1),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let c1 = MakeOneAxis::cylinder_axes(ax1, r1, h1).solid().unwrap().as_shape().clone();
    let c2 = MakeOneAxis::cylinder_axes(ax2, r2, h2).solid().unwrap().as_shape().clone();
    let shaft = Fuse::new(c1, c2).shape().clone();
    let v_base = PI * r1 * r1 * h1 + PI * r2 * r2 * h2;
    assert_vol("stepped_shaft_base", &shaft, v_base, 1e-4);

    let e_shoulder_in = find_circle_edge(&shaft, h1, r2);
    let e_shoulder_out = find_circle_edge(&shaft, h1, r1);
    let e_top = find_circle_edge(&shaft, h1 + h2, r2);

    let (rf_in, rf_out, rf_top) = (1.5, 1.5, 1.0);
    let mut mk = MakeFillet::new(shaft);
    mk.add_radius(rf_in, &e_shoulder_in);
    mk.add_radius(rf_out, &e_shoulder_out);
    mk.add_radius(rf_top, &e_top);
    mk.build();
    assert!(mk.is_done(), "stepped shaft fillet failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();

    assert_valid("stepped_shaft_3_rims", res);
    let expected = v_base
        + vol_torus_spandrel_outer(r2, rf_in)
        - vol_torus_spandrel_inner(r1, rf_out)
        - vol_torus_spandrel_inner(r2, rf_top);
    assert_vol("stepped_shaft_3_rims", res, expected, 1e-3);
}

#[test]
fn blind_hole_bottom_concave_and_top_convex_fillet() {
    let (w, d, h) = (30.0, 30.0, 12.0);
    let (r_hole, z_bot) = (5.0, 4.0);
    let plate = MakeBox::new(w, d, h).solid().unwrap().as_shape().clone();
    let ax = Ax2::new(
        Pnt::new(w * 0.5, d * 0.5, z_bot),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let drill = MakeOneAxis::cylinder_axes(ax, r_hole, h - z_bot + 2.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let solid = Cut::new(plate, drill).shape().clone();
    let v_base = w * d * h - PI * r_hole * r_hole * (h - z_bot);
    assert_vol("blind_hole_base", &solid, v_base, 1e-4);

    let e_bot = find_circle_edge(&solid, z_bot, r_hole);
    let e_top = find_circle_edge(&solid, h, r_hole);

    // 1. Single-edge concave blind-hole bottom fillet (verifies fast path does not hijack it!)
    {
        let r = 1.5;
        let mut mk = MakeFillet::new(solid.clone());
        mk.add_radius(r, &e_bot);
        mk.build();
        assert!(mk.is_done(), "blind hole bottom fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("blind_hole_bottom_only", res);
        let expected = v_base + vol_torus_spandrel_inner(r_hole, r);
        assert_vol("blind_hole_bottom_only", res, expected, 1e-3);
    }

    // 2. Both blind-hole bottom (concave) AND top rim (convex) in ONE MakeFillet call
    {
        let (r_b, r_t) = (1.5, 1.5);
        let mut mk = MakeFillet::new(solid);
        mk.add_radius(r_b, &e_bot);
        mk.add_radius(r_t, &e_top);
        mk.build();
        assert!(mk.is_done(), "blind hole dual fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("blind_hole_dual", res);
        let expected = v_base
            + vol_torus_spandrel_inner(r_hole, r_b)
            - vol_torus_spandrel_outer(r_hole, r_t);
        assert_vol("blind_hole_dual", res, expected, 1e-3);
    }
}

#[test]
fn partial_circular_arc_rim_fillet() {
    let (r_cyl, h) = (8.0, 12.0);
    let ax = Ax2::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let cyl = MakeOneAxis::cylinder_axes(ax, r_cyl, h).solid().unwrap().as_shape().clone();
    // Clip y < 0 leaving a clean 180-degree semicircular top arc u in [0, PI].
    let clipper = MakeBox::from_corners(&Pnt::new(-12.0, -12.0, -2.0), &Pnt::new(12.0, 0.0, h + 2.0))
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let half_cyl = Cut::new(cyl, clipper).shape().clone();
    let v_base = 0.5 * PI * r_cyl * r_cyl * h;
    assert_vol("half_cyl_base", &half_cyl, v_base, 1e-4);

    let e_arc = find_circle_edge(&half_cyl, h, r_cyl);
    let r = 2.0;
    let mut mk = MakeFillet::new(half_cyl);
    mk.add_radius(r, &e_arc);
    mk.build();
    assert!(mk.is_done(), "partial arc rim fillet failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();
    assert_valid("half_cyl_arc_fillet", res);
    let expected = v_base - 0.5 * vol_torus_spandrel_inner(r_cyl, r);
    assert_vol("half_cyl_arc_fillet", res, expected, 1e-3);
}

#[test]
fn hex_prism_asymmetric_and_dist_angle_chamfer_and_l_bracket_concave_chamfer() {
    // 1. Hex prism (theta = 120 deg) asymmetric TwoDist & DistAngle chamfers
    let (r_hex, h) = (15.0, 12.0);
    let pts: Vec<(f64, f64)> = (0..6)
        .map(|k| {
            let ang = (k as f64) * PI / 3.0;
            (r_hex * ang.cos(), r_hex * ang.sin())
        })
        .collect();
    let hex = extrude_xy_polygon(&pts, h);
    let v_base = 1.5 * 3.0_f64.sqrt() * r_hex * r_hex * h;
    let e0 = find_line_edge_at_xy(&hex, pts[0].0, pts[0].1);

    // Find one of the two adjacent faces to e0 as ref_face.
    let mut ef = occt_topo::IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(&hex, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let ref_f = to_face(&ef.find_from_index(ef.find_index(e0.as_shape()))[0]).unwrap();

    // TwoDist (1.5, 3.0) on 120 deg corner: V_removed = h * 0.5 * 1.5 * 3.0 * sin(120 deg)
    {
        let mut mk = MakeChamfer::new(hex.clone());
        mk.add_two_dist(1.5, 3.0, &e0, &ref_f);
        mk.build();
        assert!(mk.is_done(), "hex twodist chamfer failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("hex_twodist_chamfer", res);
        let expected = v_base - h * 0.5 * 1.5 * 3.0 * (3.0_f64.sqrt() * 0.5);
        assert_vol("hex_twodist_chamfer", res, expected, 1e-4);
    }

    // DistAngle (d1 = 2.0, angle = 30 deg = PI/6) on 120 deg corner:
    // Law of sines: d2 = d1 * sin(30) / sin(120 + 30) = 2.0 * 0.5 / 0.5 = 2.0!
    {
        let mut mk = MakeChamfer::new(hex);
        mk.add_da(2.0, PI / 6.0, &e0, &ref_f);
        mk.build();
        assert!(mk.is_done(), "hex dist_angle chamfer failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("hex_da_chamfer", res);
        let expected = v_base - h * 0.5 * 2.0 * 2.0 * (3.0_f64.sqrt() * 0.5);
        assert_vol("hex_da_chamfer", res, expected, 1e-4);
    }

    // 2. L-bracket concave inner corner chamfer
    let l_pts = [
        (0.0, 0.0),
        (30.0, 0.0),
        (30.0, 10.0),
        (10.0, 10.0),
        (10.0, 25.0),
        (0.0, 25.0),
    ];
    let bracket = extrude_xy_polygon(&l_pts, 10.0);
    let e_in = find_line_edge_at_xy(&bracket, 10.0, 10.0);
    let mut mk = MakeChamfer::new(bracket);
    mk.add_sym(3.0, &e_in);
    mk.build();
    assert!(mk.is_done(), "l-bracket concave chamfer failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();
    assert_valid("l_bracket_concave_chamfer", res);
    assert_vol("l_bracket_concave_chamfer", res, 4500.0 + 45.0, 1e-4);
}


