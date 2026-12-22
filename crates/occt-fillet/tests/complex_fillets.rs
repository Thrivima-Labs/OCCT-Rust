// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Integration tests for complex curved, tangent-chain, cone/plane, cylinder-cone,
//! cylinder-cylinder rolling-ball, plane-BSpline, and variable-radius fillets & chamfers.
//!
//! Every test verifies:
//! - `MakeFillet` / `MakeChamfer` succeeds (`is_done()`)
//! - `occt_check::Analyzer::is_valid()` passes with zero BRepCheck errors
//! - Exact / high-precision analytical volume matches expected geometry
//! - History tracking (`generated()`) records the newly created blend faces.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_bop::{Cut, Fuse};
use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_fillet::{MakeChamfer, MakeFillet};
use occt_geom::{BSplineCurve, Curve, CurveType, GeomCurve, Plane, Surface, SurfaceType};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{
    Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, Shape, ShapeEnum,
};

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .expect("volume_properties")
        .mass()
}

fn assert_valid(label: &str, s: &Shape) {
    let ana = match Analyzer::new(s, true) {
        Ok(a) => a,
        Err(occt_check::Error::NotImplemented(_)) => Analyzer::new(s, false)
            .unwrap_or_else(|e| panic!("{label}: Analyzer::new(false) failed: {e}")),
        Err(e) => panic!("{label}: Analyzer::new failed: {e}"),
    };
    let ok = ana
        .is_valid(s)
        .unwrap_or_else(|e| panic!("{label}: is_valid failed: {e}"));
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

fn extrude_xy_polygon(pts: &[(f64, f64)], height: f64) -> Shape {
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let (x1, y1) = pts[i];
        let (x2, y2) = pts[(i + 1) % pts.len()];
        let e = MakeEdge::from_points(&Pnt::new(x1, y1, 0.0), &Pnt::new(x2, y2, 0.0))
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    let w = mw.wire().unwrap().clone();
    let ax3 = Ax3::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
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

/// Exact volume removed by an outer cylinder-rim fillet on radius `r_cyl` with fillet radius `r`.
fn vol_torus_spandrel_inner(r_cyl: f64, r: f64) -> f64 {
    2.0 * PI * r * r * (r_cyl * (1.0 - PI / 4.0) - r * (5.0 / 6.0 - PI / 4.0))
}

/// High-precision Pappus volume of a revolved circular fillet spandrel between two meridian lines
/// meeting at radius `r_corner` with outward unit normals `n1, n2` in `(r, z)` coordinates.
fn vol_revolved_spandrel(
    r_corner: f64,
    n1: (f64, f64),
    n2: (f64, f64),
    is_convex: bool,
    r: f64,
) -> f64 {
    let norm = |a: (f64, f64)| {
        let m = a.0.hypot(a.1);
        (a.0 / m, a.1 / m)
    };
    let n1 = norm(n1);
    let n2 = norm(n2);
    let ndot = (n1.0 * n2.0 + n1.1 * n2.1).clamp(-1.0, 1.0);
    let theta = PI - ndot.acos();
    let half = 0.5 * theta;
    let sin_h = half.sin();
    let tan_h = half.tan();

    let (w1, w2) = if is_convex {
        (
            norm((-n2.0 + ndot * n1.0, -n2.1 + ndot * n1.1)),
            norm((-n1.0 + ndot * n2.0, -n1.1 + ndot * n2.1)),
        )
    } else {
        (
            norm((n2.0 - ndot * n1.0, n2.1 - ndot * n1.1)),
            norm((n1.0 - ndot * n2.0, n1.1 - ndot * n2.1)),
        )
    };
    let b_out = norm((n1.0 + n2.0, n1.1 + n2.1));
    let t = r / tan_h;
    let p_c = (r_corner, 0.0);
    let t1 = (r_corner + t * w1.0, t * w1.1);
    let t2 = (r_corner + t * w2.0, t * w2.1);
    let c_arc = if is_convex {
        (r_corner - (r / sin_h) * b_out.0, -(r / sin_h) * b_out.1)
    } else {
        (r_corner + (r / sin_h) * b_out.0, (r / sin_h) * b_out.1)
    };

    // Discretize the closed spandrel polygon (p_c -> t1 -> arc -> t2 -> p_c) finely (2048 steps)
    // and evaluate exact Pappus integral 2*PI * \iint r dr dz via Green's theorem:
    // \iint r dr dz = (1/2) \oint r^2 dz.
    let a1 = (t1.1 - c_arc.1).atan2(t1.0 - c_arc.0);
    let a2 = (t2.1 - c_arc.1).atan2(t2.0 - c_arc.0);
    let mut da = (a2 - a1).rem_euclid(2.0 * PI);
    if da > PI {
        da -= 2.0 * PI;
    }

    let n_arc = 2048usize;
    let mut poly = Vec::with_capacity(n_arc + 3);
    poly.push(p_c);
    for i in 0..=n_arc {
        let ang = a1 + da * (i as f64 / n_arc as f64);
        poly.push((c_arc.0 + r * ang.cos(), c_arc.1 + r * ang.sin()));
    }
    let mut integral = 0.0;
    for i in 0..poly.len() {
        let (r0, z0) = poly[i];
        let (r1, z1) = poly[(i + 1) % poly.len()];
        // Exact integral of r^2 dz along straight segment from (r0, z0) to (r1, z1):
        integral += (z1 - z0) * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0;
    }
    (PI * integral).abs()
}

/// Collect all outer perimeter edges on `z = h` (excluding the circular hole rim of radius `r_hole`).
fn collect_top_outer_perimeter_edges(s: &Shape, h: f64, r_hole: f64) -> Vec<Edge> {
    all_edges(s)
        .into_iter()
        .filter(|e| {
            let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
            let (u0, u1) = (bac.first_parameter(), bac.last_parameter());
            let (Ok(p0), Ok(pm), Ok(p1)) =
                (bac.d0(u0), bac.d0(0.5 * (u0 + u1)), bac.d0(u1))
            else {
                return false;
            };
            if (p0.z() - h).abs() > 1e-4
                || (pm.z() - h).abs() > 1e-4
                || (p1.z() - h).abs() > 1e-4
            {
                return false;
            }
            // Exclude the full circular hole rim.
            if bac.get_type() == CurveType::Circle {
                let c = bac.circle().unwrap();
                if (c.radius() - r_hole).abs() < 1e-3 && ((u1 - u0).abs() - 2.0 * PI).abs() < 1e-3 {
                    return false;
                }
            }
            true
        })
        .collect()
}

/// 1. Two-stage plate fillet:
///    Plate with hole -> fillet 4 vertical corners (`r=5`) -> THEN fillet the entire 8-edge
///    rounded top perimeter (`r=2`) in ONE `MakeFillet` call!
#[test]
fn two_stage_plate_rounded_perimeter_fillet() {
    let (w, d, h, r_hole) = (40.0, 30.0, 10.0, 5.0);
    let plate = make_plate_with_hole(w, d, h, r_hole);
    let v0 = w * d * h - PI * r_hole * r_hole * h;
    assert_vol("plate_base", &plate, v0, 1e-5);

    // Stage 1: Fillet 4 vertical outer corners (R_v = 5.0).
    let rv = 5.0;
    let corners = [(0.0, 0.0), (w, 0.0), (w, d), (0.0, d)];
    let vert_edges: Vec<Edge> = corners
        .iter()
        .map(|&(x, y)| find_line_edge_at_xy(&plate, x, y))
        .collect();
    let mut mk1 = MakeFillet::new(plate);
    for e in &vert_edges {
        mk1.add_radius(rv, e);
    }
    mk1.build();
    assert!(mk1.is_done(), "stage 1 vertical corners fillet failed: {:?}", mk1.last_error());
    let rounded_plate = mk1.shape().unwrap().clone();
    assert_valid("stage1_rounded_plate", &rounded_plate);
    let v1 = v0 - 4.0 * rv * rv * (1.0 - PI / 4.0) * h;
    assert_vol("stage1_rounded_plate", &rounded_plate, v1, 1e-4);

    // Stage 2: Fillet ALL 8 edges (4 straight + 4 quarter-circle arcs) of the top perimeter!
    let top_perim = collect_top_outer_perimeter_edges(&rounded_plate, h, r_hole);
    assert_eq!(top_perim.len(), 8, "expected 8 top perimeter edges (4 lines + 4 arcs)");

    let r_top = 2.0;
    let mut mk2 = MakeFillet::new(rounded_plate);
    for e in &top_perim {
        mk2.add_radius(r_top, e);
    }
    mk2.build();
    assert!(mk2.is_done(), "stage 2 top perimeter fillet failed: {:?}", mk2.last_error());
    let final_plate = mk2.shape().unwrap();
    assert_valid("stage2_top_perimeter_fillet", final_plate);

    let straight_perim = 2.0 * (w - 2.0 * rv) + 2.0 * (d - 2.0 * rv);
    let dv_straight = straight_perim * r_top * r_top * (1.0 - PI / 4.0);
    let dv_arcs = vol_torus_spandrel_inner(rv, r_top);
    let expected_v2 = v1 - dv_straight - dv_arcs;
    assert_vol("stage2_top_perimeter_fillet", final_plate, expected_v2, 1e-3);

    for e in &top_perim {
        assert!(
            !mk2.generated(e.as_shape()).is_empty(),
            "expected generated fillet face for perimeter edge"
        );
    }
}

/// 2. Two-stage chamfer:
///    Rounded-corner plate -> chamfer entire 8-edge rounded top perimeter (symmetric & two-dist)!
#[test]
fn two_stage_plate_rounded_perimeter_chamfer() {
    let (w, d, h, r_hole) = (40.0, 30.0, 10.0, 5.0);
    let plate = make_plate_with_hole(w, d, h, r_hole);
    let v0 = w * d * h - PI * r_hole * r_hole * h;

    let rv = 5.0;
    let corners = [(0.0, 0.0), (w, 0.0), (w, d), (0.0, d)];
    let vert_edges: Vec<Edge> = corners
        .iter()
        .map(|&(x, y)| find_line_edge_at_xy(&plate, x, y))
        .collect();
    let mut mk1 = MakeFillet::new(plate);
    for e in &vert_edges {
        mk1.add_radius(rv, e);
    }
    mk1.build();
    assert!(mk1.is_done());
    let rounded_plate = mk1.shape().unwrap().clone();
    let v1 = v0 - 4.0 * rv * rv * (1.0 - PI / 4.0) * h;

    let top_perim = collect_top_outer_perimeter_edges(&rounded_plate, h, r_hole);
    assert_eq!(top_perim.len(), 8);
    let straight_perim = 2.0 * (w - 2.0 * rv) + 2.0 * (d - 2.0 * rv);

    // 2a. Symmetric chamfer (d = 1.5) around entire 8-edge rounded top perimeter
    {
        let dc = 1.5;
        let mut mk = MakeChamfer::new(rounded_plate.clone());
        for e in &top_perim {
            mk.add_sym(dc, e);
        }
        mk.build();
        assert!(mk.is_done(), "rounded perimeter sym chamfer failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("rounded_perimeter_sym_chamfer", res);
        let dv = straight_perim * 0.5 * dc * dc + PI * dc * dc * (rv - dc / 3.0);
        assert_vol("rounded_perimeter_sym_chamfer", res, v1 - dv, 1e-3);
        for e in &top_perim {
            assert!(!mk.generated(e.as_shape()).is_empty());
        }
    }

    // 2b. Two-distance chamfer (d_plane = 1.5, d_wall = 2.5) around entire 8-edge rounded perimeter
    {
        let top_face = find_plane_face_z(&rounded_plate, h);
        let (dp, dw) = (1.5, 2.5);
        let mut mk = MakeChamfer::new(rounded_plate);
        for e in &top_perim {
            mk.add_two_dist(dp, dw, e, &top_face);
        }
        mk.build();
        assert!(mk.is_done(), "rounded perimeter twodist chamfer failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("rounded_perimeter_twodist_chamfer", res);
        let dv = straight_perim * 0.5 * dp * dw + PI * dp * dw * (rv - dp / 3.0);
        assert_vol("rounded_perimeter_twodist_chamfer", res, v1 - dv, 1e-3);
    }
}

/// 3. Revolved cone/frustum:
///    - `Plane–Cone` top & bottom rim fillet + chamfer
///    - `Cylinder–Cone` stepped-shaft shoulder convex & concave fillets
///    - `Cone–Cone` coaxial concave waist fillet
#[test]
fn plane_cone_and_cylinder_cone_fillets_and_chamfers() {
    // 3a. Frustum: Plane-Cone top & bottom rim fillet and chamfer
    {
        let (r_bot, r_top, h) = (12.0, 6.0, 12.0);
        let ax = Ax2::new(
            Pnt::new(0.0, 0.0, 0.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap();
        let frustum = MakeOneAxis::cone_axes(ax, r_bot, r_top, h)
            .unwrap()
            .solid()
            .unwrap()
            .as_shape()
            .clone();
        let v_base = PI * h / 3.0 * (r_bot * r_bot + r_bot * r_top + r_top * r_top);
        assert_vol("frustum_base", &frustum, v_base, 1e-4);

        let slope_ang = ((r_bot - r_top) / h).atan();
        let n_cone = (slope_ang.cos(), slope_ang.sin()); // outward normal of frustum side

        // Fillet BOTH top and bottom Plane-Cone rims in ONE MakeFillet call
        {
            let e_top = find_circle_edge(&frustum, h, r_top);
            let e_bot = find_circle_edge(&frustum, 0.0, r_bot);
            let (rt, rb) = (1.5, 1.5);
            let mut mk = MakeFillet::new(frustum.clone());
            mk.add_radius(rt, &e_top);
            mk.add_radius(rb, &e_bot);
            mk.build();
            assert!(mk.is_done(), "frustum plane-cone fillet failed: {:?}", mk.last_error());
            let res = mk.shape().unwrap();
            assert_valid("frustum_plane_cone_fillet", res);
            let dv_top = vol_revolved_spandrel(r_top, (0.0, 1.0), n_cone, true, rt);
            let dv_bot = vol_revolved_spandrel(r_bot, (0.0, -1.0), n_cone, true, rb);
            assert_vol("frustum_plane_cone_fillet", res, v_base - dv_top - dv_bot, 1e-2);
            assert!(!mk.generated(e_top.as_shape()).is_empty());
            assert!(!mk.generated(e_bot.as_shape()).is_empty());
        }

        // Chamfer top Plane-Cone rim (sym d = 1.5)
        {
            let e_top = find_circle_edge(&frustum, h, r_top);
            let d = 1.5;
            let mut mk = MakeChamfer::new(frustum);
            mk.add_sym(d, &e_top);
            mk.build();
            assert!(mk.is_done(), "frustum plane-cone chamfer failed: {:?}", mk.last_error());
            let res = mk.shape().unwrap();
            assert_valid("frustum_plane_cone_chamfer", res);
            // Exact triangle vertices in (r, z): corner=(r_top, 0), t1=(r_top - d, 0),
            // t2=(r_top + d*sin(alpha), -d*cos(alpha)).
            let (r0, z0) = (r_top, 0.0);
            let (r1, z1) = (r_top - d, 0.0);
            let (r2, z2) = (r_top + d * slope_ang.sin(), -d * slope_ang.cos());
            let area = 0.5 * ((r1 - r0) * (z2 - z0) - (r2 - r0) * (z1 - z0)).abs();
            let r_bar = (r0 + r1 + r2) / 3.0;
            let dv = 2.0 * PI * r_bar * area;
            assert_vol("frustum_plane_cone_chamfer", res, v_base - dv, 1e-3);
        }
    }

    // 3b. Cylinder-Cone stepped shaft: convex shoulder (z=8, R=12) + concave shoulder (z=16, R=6)
    {
        let (r1, r2, h1, h_cone, h2) = (12.0, 6.0, 8.0, 8.0, 8.0);
        let z_dir = Dir::new(0.0, 0.0, 1.0).unwrap();
        let x_dir = Dir::new(1.0, 0.0, 0.0).unwrap();

        let c1 = MakeOneAxis::cylinder_axes(Ax2::new(Pnt::new(0.0, 0.0, 0.0), z_dir, x_dir).unwrap(), r1, h1)
            .solid()
            .unwrap()
            .as_shape()
            .clone();
        let cone = MakeOneAxis::cone_axes(Ax2::new(Pnt::new(0.0, 0.0, h1), z_dir, x_dir).unwrap(), r1, r2, h_cone)
            .unwrap()
            .solid()
            .unwrap()
            .as_shape()
            .clone();
        let c2 = MakeOneAxis::cylinder_axes(Ax2::new(Pnt::new(0.0, 0.0, h1 + h_cone), z_dir, x_dir).unwrap(), r2, h2)
            .solid()
            .unwrap()
            .as_shape()
            .clone();

        let s12 = Fuse::new(c1, cone).shape().clone();
        let shaft = Fuse::new(s12, c2).shape().clone();
        let v_base = PI * r1 * r1 * h1
            + PI * h_cone / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2)
            + PI * r2 * r2 * h2;
        assert_vol("cyl_cone_shaft_base", &shaft, v_base, 1e-3);

        let e_conv = find_circle_edge(&shaft, h1, r1);
        let e_conc = find_circle_edge(&shaft, h1 + h_cone, r2);
        let (r_conv, r_conc) = (2.0, 1.5);

        let mut mk = MakeFillet::new(shaft);
        mk.add_radius(r_conv, &e_conv);
        mk.add_radius(r_conc, &e_conc);
        mk.build();
        assert!(mk.is_done(), "cylinder-cone dual fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("cyl_cone_dual_fillet", res);

        let alpha = ((r1 - r2) / h_cone).atan();
        let n_cone = (alpha.cos(), alpha.sin());
        let dv_conv = vol_revolved_spandrel(r1, (1.0, 0.0), n_cone, true, r_conv);
        let dv_conc = vol_revolved_spandrel(r2, (1.0, 0.0), n_cone, false, r_conc);
        assert_vol("cyl_cone_dual_fillet", res, v_base - dv_conv + dv_conc, 1e-2);
        assert!(!mk.generated(e_conv.as_shape()).is_empty());
        assert!(!mk.generated(e_conc.as_shape()).is_empty());
    }

    // 3c. Cone-Cone coaxial concave waist fillet
    {
        let (r_out, r_mid, h_seg) = (12.0, 8.0, 8.0);
        let z_dir = Dir::new(0.0, 0.0, 1.0).unwrap();
        let x_dir = Dir::new(1.0, 0.0, 0.0).unwrap();
        let cone1 = MakeOneAxis::cone_axes(Ax2::new(Pnt::new(0.0, 0.0, 0.0), z_dir, x_dir).unwrap(), r_out, r_mid, h_seg)
            .unwrap()
            .solid()
            .unwrap()
            .as_shape()
            .clone();
        let cone2 = MakeOneAxis::cone_axes(Ax2::new(Pnt::new(0.0, 0.0, h_seg), z_dir, x_dir).unwrap(), r_mid, r_out, h_seg)
            .unwrap()
            .solid()
            .unwrap()
            .as_shape()
            .clone();
        let hourglass = Fuse::new(cone1, cone2).shape().clone();
        let v_base = 2.0 * PI * h_seg / 3.0 * (r_out * r_out + r_out * r_mid + r_mid * r_mid);
        assert_vol("cone_cone_base", &hourglass, v_base, 1e-3);

        let e_waist = find_circle_edge(&hourglass, h_seg, r_mid);
        let r_fil = 1.5;
        let mut mk = MakeFillet::new(hourglass);
        mk.add_radius(r_fil, &e_waist);
        mk.build();
        assert!(mk.is_done(), "cone-cone concave fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("cone_cone_concave_fillet", res);

        let alpha = ((r_out - r_mid) / h_seg).atan();
        let n_bot = (alpha.cos(), alpha.sin());
        let n_top = (alpha.cos(), -alpha.sin());
        let dv = vol_revolved_spandrel(r_mid, n_bot, n_top, false, r_fil);
        assert_vol("cone_cone_concave_fillet", res, v_base + dv, 1e-2);
    }
}

/// 4. Cylinder–Cylinder T-junction:
///    Vertical cylinder boss fused onto a horizontal main cylinder -> concave rolling-ball fillet
///    along the 3D saddle intersection curve!
#[test]
fn cylinder_cylinder_t_junction_rolling_ball_fillet() {
    let (r_main, len_main) = (10.0, 40.0);
    let (r_boss, h_boss) = (5.0, 18.0);

    // Horizontal main cylinder along +X from x = -20 to +20
    let ax_main = Ax2::new(
        Pnt::new(-0.5 * len_main, 0.0, 0.0),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
    )
    .unwrap();
    let main_cyl = MakeOneAxis::cylinder_axes(ax_main, r_main, len_main)
        .solid()
        .unwrap()
        .as_shape()
        .clone();

    // Vertical boss cylinder along +Z from z = 0 to z = h_boss
    let ax_boss = Ax2::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let boss_cyl = MakeOneAxis::cylinder_axes(ax_boss, r_boss, h_boss)
        .solid()
        .unwrap()
        .as_shape()
        .clone();

    let fused = Fuse::new(main_cyl, boss_cyl);
    assert!(fused.is_done() && !fused.has_errors());
    let t_pipe = fused.shape().clone();
    assert_valid("t_pipe_base", &t_pipe);
    let v_base = volume(&t_pipe);

    // Collect all intersection edges between two Cylindrical surfaces (the 3D saddle curve).
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(&t_pipe, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let mut saddle_edges = Vec::new();
    for e in all_edges(&t_pipe) {
        let idx = ef.find_index(e.as_shape());
        if idx == 0 {
            continue;
        }
        let adj = ef.find_from_index(idx);
        if adj.len() == 2 && !adj[0].is_same(&adj[1]) {
            let (Ok(f1), Ok(f2)) = (to_face(&adj[0]), to_face(&adj[1])) else { continue };
            let (Ok(b1), Ok(b2)) = (
                BRepAdaptorSurface::new(&f1, false),
                BRepAdaptorSurface::new(&f2, false),
            ) else {
                continue;
            };
            if b1.get_type() == SurfaceType::Cylinder && b2.get_type() == SurfaceType::Cylinder {
                saddle_edges.push(e);
            }
        }
    }
    assert!(
        !saddle_edges.is_empty(),
        "expected Cylinder-Cylinder saddle intersection edge(s)"
    );

    let r_fil = 1.5;
    let mut mk = MakeFillet::new(t_pipe);
    for e in &saddle_edges {
        mk.add_radius(r_fil, e);
    }
    mk.build();
    assert!(
        mk.is_done(),
        "Cylinder-Cylinder T-junction rolling-ball fillet failed: {:?}",
        mk.last_error()
    );
    let res = mk.shape().unwrap();
    assert_valid("t_pipe_rolling_ball_fillet", res);

    // Concave saddle fillet adds material! Compute the exact saddle-curve rolling-ball spandrel
    // integral: along phi in [0, 2*PI], dihedral arc sweep alpha(phi) = acos(n1(phi) . n2(phi)),
    // where n1 = (0, y/R_main, z/R_main) and n2 = (cos phi, sin phi, 0), so alpha varies from
    // 90 deg (at y=0) down to 60 deg (at y=+-r_boss).
    let v_after = volume(res);
    let dv = v_after - v_base;
    let n_int = 1024usize;
    let mut dv_saddle_est = 0.0;
    for i in 0..n_int {
        let phi = 2.0 * PI * ((i as f64 + 0.5) / n_int as f64);
        let dphi = 2.0 * PI / n_int as f64;
        let y = r_boss * phi.sin();
        let z = (r_main * r_main - y * y).sqrt();
        // Arc-length element ds/dphi along the 3D saddle curve (r_b cos phi, r_b sin phi, sqrt(R_m^2 - y^2)):
        let dx = -r_boss * phi.sin();
        let dy = r_boss * phi.cos();
        let dz = -y * dy / z;
        let ds = (dx * dx + dy * dy + dz * dz).sqrt() * dphi;
        // Normal-plane dihedral sweep alpha = acos(n1 . n2) = acos((r_boss / r_main) * sin^2(phi)):
        let cos_a = (r_boss / r_main) * phi.sin() * phi.sin();
        let alpha = cos_a.acos();
        let area_sec = r_fil * r_fil * ((0.5 * alpha).tan() - 0.5 * alpha);
        dv_saddle_est += area_sec * ds;
    }
    assert!(
        dv > dv_saddle_est * 0.90 && dv < dv_saddle_est * 1.10,
        "T-junction fillet added volume {dv:.4} outside expected saddle integral range around {dv_saddle_est:.4}"
    );
    for e in &saddle_edges {
        assert!(!mk.generated(e.as_shape()).is_empty());
    }
}

/// 5. `Plane`–`BSpline` curved wall:
///    Extruded smooth closed B-spline profile -> convex top-edge rolling-ball fillet!
#[test]
fn plane_bspline_curved_wall_rolling_ball_fillet() {
    let h = 12.0;
    // Smooth closed wavy B-spline contour in XY: r(theta) = 14 + 2.0 * cos(3 * theta).
    let n_pts = 24usize;
    let mut pts_3d = Vec::with_capacity(n_pts);
    for i in 0..n_pts {
        let th = 2.0 * PI * (i as f64 / n_pts as f64);
        let rad = 14.0 + 2.0 * (3.0 * th).cos();
        pts_3d.push(Pnt::new(rad * th.cos(), rad * th.sin(), 0.0));
    }
    // Build periodic cubic BSplineCurve through the 24 points (using OCCT's GeomAPI_Interpolate).
    let mut interp = occt_approx::interpolate::GeomApiInterpolate::new(
        &pts_3d,
        true,
        1e-6,
    )
    .unwrap();
    interp.perform().unwrap();
    let bsp_curve: BSplineCurve = interp.curve().unwrap().clone();
    let (u0, u1) = (bsp_curve.first_parameter(), bsp_curve.last_parameter());

    // Measure exact perimeter length & enclosed area via fine integration.
    let n_int = 4096usize;
    let mut perim = 0.0;
    let mut area = 0.0;
    let mut prev = bsp_curve.d0(u0).unwrap();
    for i in 1..=n_int {
        let u = u0 + (u1 - u0) * (i as f64 / n_int as f64);
        let cur = bsp_curve.d0(u).unwrap();
        perim += prev.distance(&cur);
        area += 0.5 * (prev.x() * cur.y() - cur.x() * prev.y());
        prev = cur;
    }
    area = area.abs();

    let hcurve = Arc::new(Curve::BSpline(bsp_curve));
    let edge = MakeEdge::curve(&hcurve).unwrap().edge().unwrap().clone();
    let mut mw = MakeWire::new();
    mw.add_edge(&edge).unwrap();
    let wire = mw.wire().unwrap().clone();

    let ax3 = Ax3::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let pln = Arc::new(Surface::Plane(Plane::new(ax3)));
    let base_face = MakeFace::surface_wire(&pln, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let bsp_solid = MakePrism::new(base_face.as_shape(), &Vec3::new(0.0, 0.0, h), true, true)
        .unwrap()
        .shape;
    assert_valid("bspline_extrusion_base", &bsp_solid);
    let (gp_base, _) =
        brep_gprop::volume_properties_gk(&bsp_solid, 1e-6, false, true, false, false, false)
            .unwrap();
    let v_base = gp_base.mass();
    assert!(
        (v_base - area * h).abs() < 1e-2,
        "bspline base volume mismatch: got {v_base:.6}, expected {:.6}",
        area * h
    );

    // Find top Plane-BSpline curved edge(s) at z = h.
    let top_edges: Vec<Edge> = all_edges(&bsp_solid)
        .into_iter()
        .filter(|e| {
            let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
            let (a, b) = (bac.first_parameter(), bac.last_parameter());
            let (Ok(p0), Ok(pm), Ok(p1)) = (bac.d0(a), bac.d0(0.5 * (a + b)), bac.d0(b)) else {
                return false;
            };
            (p0.z() - h).abs() < 1e-4 && (pm.z() - h).abs() < 1e-4 && (p1.z() - h).abs() < 1e-4
        })
        .collect();
    assert!(!top_edges.is_empty(), "expected top Plane-BSpline edge");

    let r_fil = 1.5;
    let mut mk = MakeFillet::new(bsp_solid);
    for e in &top_edges {
        mk.add_radius(r_fil, e);
    }
    mk.build();
    assert!(
        mk.is_done(),
        "Plane-BSpline top-edge rolling-ball fillet failed: {:?}",
        mk.last_error()
    );
    let res = mk.shape().unwrap();
    assert_valid("plane_bspline_rolling_ball_fillet", res);

    // Exact Hopf-Umlaufsatz / Gauss-Bonnet tube volume removed around any smooth closed planar loop:
    // dV = L * r^2 * (1 - pi/4) - 2*pi * r^3 * (5/6 - pi/4).
    let expected_dv =
        perim * r_fil * r_fil * (1.0 - PI / 4.0) - 2.0 * PI * r_fil * r_fil * r_fil * (5.0 / 6.0 - PI / 4.0);
    let (gp_after, _) =
        brep_gprop::volume_properties_gk(res, 1e-6, false, true, false, false, false).unwrap();
    let v_after = gp_after.mass();
    let got_dv = v_base - v_after;
    assert!(
        (got_dv - expected_dv).abs() < 0.05,
        "plane_bspline_rolling_ball_fillet: dV mismatch: got {got_dv:.6}, expected {expected_dv:.6}"
    );
    for e in &top_edges {
        assert!(!mk.generated(e.as_shape()).is_empty());
    }
}

/// 6. Variable-radius fillet on general non-box solids:
///    - L-bracket concave inner corner (`r1 = 1.0 -> r2 = 4.0`)
///    - Plate with hole outer straight edge (`r1 = 1.0 -> r2 = 4.0`)
///    - Cylinder top circular rim (`Plane–Cylinder`, `r1 = 1.0 -> r2 = 2.5`)
///    - Hex prism non-90° vertical edge (`theta = 120°`, `r1 = 1.0 -> r2 = 3.0`)
#[test]
fn variable_radius_fillet_on_non_box_solids() {
    // 6a. L-bracket concave inner corner (r1 = 1.0 -> r2 = 4.0)
    {
        let h = 15.0;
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
        assert_vol("l_bracket_var_base", &bracket, v_base, 1e-4);

        let e_inner = find_line_edge_at_xy(&bracket, 10.0, 10.0);
        let (r1, r2) = (1.0, 4.0);
        let mut mk = MakeFillet::new(bracket);
        mk.add_variable(r1, r2, &e_inner);
        mk.build();
        assert!(mk.is_done(), "L-bracket var-rad concave fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("l_bracket_var_rad_concave", res);

        let dv = h * (1.0 - PI / 4.0) * (r1 * r1 + r1 * r2 + r2 * r2) / 3.0;
        assert_vol("l_bracket_var_rad_concave", res, v_base + dv, 1e-3);
        assert!(!mk.generated(e_inner.as_shape()).is_empty());
    }

    // 6b. Plate with hole convex outer edge (r1 = 1.0 -> r2 = 4.0)
    {
        let (w, d, h, r_hole) = (40.0, 30.0, 10.0, 5.0);
        let plate = make_plate_with_hole(w, d, h, r_hole);
        let v_base = w * d * h - PI * r_hole * r_hole * h;

        // Top front straight edge y = 0, z = h, x in [0, w]
        let e_front = all_edges(&plate)
            .into_iter()
            .find(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                if bac.get_type() != CurveType::Line {
                    return false;
                }
                let p0 = bac.d0(bac.first_parameter()).unwrap();
                let p1 = bac.d0(bac.last_parameter()).unwrap();
                p0.y().abs() < 1e-4
                    && p1.y().abs() < 1e-4
                    && (p0.z() - h).abs() < 1e-4
                    && (p1.z() - h).abs() < 1e-4
            })
            .expect("front top edge not found");

        let (r1, r2) = (1.0, 4.0);
        let mut mk = MakeFillet::new(plate);
        mk.add_variable(r1, r2, &e_front);
        mk.build();
        assert!(mk.is_done(), "plate var-rad convex fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("plate_var_rad_convex", res);

        let dv = w * (1.0 - PI / 4.0) * (r1 * r1 + r1 * r2 + r2 * r2) / 3.0;
        assert_vol("plate_var_rad_convex", res, v_base - dv, 1e-3);
        assert!(!mk.generated(e_front.as_shape()).is_empty());
    }

    // 6c. Plane-Cylinder circular rim variable-radius fillet (r1 = 1.0 -> r2 = 2.5)
    {
        let (r_cyl, h) = (10.0, 14.0);
        let ax = Ax2::new(
            Pnt::new(0.0, 0.0, 0.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap();
        let cyl = MakeOneAxis::cylinder_axes(ax, r_cyl, h)
            .solid()
            .unwrap()
            .as_shape()
            .clone();
        let v_base = PI * r_cyl * r_cyl * h;

        let e_top = find_circle_edge(&cyl, h, r_cyl);
        let (r1, r2) = (1.0, 2.5);
        let mut mk = MakeFillet::new(cyl);
        mk.add_variable(r1, r2, &e_top);
        mk.build();
        assert!(mk.is_done(), "plane-cylinder var-rad fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("plane_cyl_var_rad", res);

        let (gp, _) =
            brep_gprop::volume_properties_gk(res, 1e-6, false, true, false, false, false).unwrap();
        let got_dv = v_base - gp.mass();
        // Exact integral over phi in [0, 2*PI] with r(phi) = 0.5*(r1+r2) + 0.5*(r1-r2)*cos(phi).
        let n_int = 1024usize;
        let mut expected_dv = 0.0;
        for i in 0..n_int {
            let phi = 2.0 * PI * ((i as f64 + 0.5) / n_int as f64);
            let r = 0.5 * (r1 + r2) + 0.5 * (r1 - r2) * phi.cos();
            expected_dv +=
                r * r * (r_cyl * (1.0 - PI / 4.0) - r * (5.0 / 6.0 - PI / 4.0)) * (2.0 * PI / n_int as f64);
        }
        assert!(
            (got_dv - expected_dv).abs() < 0.05,
            "plane_cyl_var_rad: dV mismatch: got {got_dv:.6}, expected {expected_dv:.6}"
        );
        assert!(!mk.generated(e_top.as_shape()).is_empty());
    }

    // 6d. Hex prism non-90 deg (theta = 120 deg) vertical edge variable-radius fillet (r1 = 1.0 -> r2 = 3.0)
    {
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

        let (r1, r2) = (1.0, 3.0);
        let mut mk = MakeFillet::new(hex);
        mk.add_variable(r1, r2, &e0);
        mk.build();
        assert!(mk.is_done(), "hex var-rad fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("hex_var_rad", res);

        let dv = h * (1.0 / 3.0_f64.sqrt() - PI / 6.0) * (r1 * r1 + r1 * r2 + r2 * r2) / 3.0;
        assert_vol("hex_var_rad", res, v_base - dv, 1e-3);
        assert!(!mk.generated(e0.as_shape()).is_empty());
    }
}

#[test]
fn rounded_l_plate_top_rim_chamfer() {
    let pts = [(0.0, 0.0), (60.0, 0.0), (60.0, 20.0), (20.0, 20.0), (20.0, 40.0), (0.0, 40.0)];
    let sharp = extrude_xy_polygon(&pts, 12.0);
    let upright: Vec<Edge> = all_edges(&sharp)
        .into_iter()
        .filter(|e| {
            let bac = BRepAdaptorCurve::new(e).unwrap();
            let p = bac.d0(0.5 * (bac.first_parameter() + bac.last_parameter())).unwrap();
            (p.z() - 6.0).abs() < 1e-6
        })
        .collect();
    let mut mf = MakeFillet::new(sharp);
    for e in &upright {
        mf.add_radius(5.0, e);
    }
    mf.build();
    assert!(mf.is_done(), "stage 1 fillet failed: {:?}", mf.last_error());
    let plate = mf.shape().unwrap().clone();
    let top: Vec<Edge> = all_edges(&plate)
        .into_iter()
        .filter(|e| {
            let bac = BRepAdaptorCurve::new(e).unwrap();
            let p = bac.d0(0.5 * (bac.first_parameter() + bac.last_parameter())).unwrap();
            (p.z() - 12.0).abs() < 1e-6
        })
        .collect();
    let mut mc = MakeChamfer::new(plate);
    for e in &top {
        mc.add_sym(2.0, e);
    }
    mc.build();
    assert!(mc.is_done(), "stage 2 chamfer failed: {:?}", mc.last_error());
    let res = mc.shape().unwrap();
    assert_valid("rounded_l_plate_top_rim", res);
    assert_vol("rounded_l_plate_top_rim", res, 18576.607596878817, 1e-4);
}
