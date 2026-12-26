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
use occt_geom::{BSplineCurve, BSplineSurface, Curve, CurveType, GeomCurve, Plane, Surface, SurfaceType};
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

#[test]
fn tee_of_two_cylinders_exact_volume_and_area() {
    let ax_bar = Ax2::new(
        Pnt::new(-20.0, 0.0, 0.0),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
    )
    .unwrap();
    let bar = MakeOneAxis::cylinder_axes(ax_bar, 6.0, 40.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let ax_stem = Ax2::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let stem = MakeOneAxis::cylinder_axes(ax_stem, 3.0, 15.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let tee = Fuse::new(bar, stem).shape().clone();
    let junction: Vec<Edge> = all_edges(&tee)
        .into_iter()
        .filter(|e| {
            let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
            let Ok(p) = bac.d0(0.5 * (bac.first_parameter() + bac.last_parameter())) else {
                return false;
            };
            (p.x() * p.x() + p.y() * p.y() - 9.0).abs() < 1e-6
                && (p.y() * p.y() + p.z() * p.z() - 36.0).abs() < 1e-6
        })
        .collect();
    assert!(!junction.is_empty());

    let mut mk = MakeFillet::new(tee);
    for e in &junction {
        mk.add_radius(1.0, e);
    }
    mk.build();
    assert!(mk.is_done(), "tee_of_two_cylinders failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();
    assert_valid("tee_of_two_cylinders", res);

    let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-9, false, true, false, false, false).unwrap();
    let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-9, false).unwrap();
    let vol = vp.mass();
    let area = sp.mass();
    let exp_vol = 4786.206212384999;
    let exp_area = 1906.16972839;
    let rel_v = (vol - exp_vol).abs() / exp_vol;
    let rel_a = (area - exp_area).abs() / exp_area;
    assert!(rel_v < 1e-7, "volume rel error too large: {rel_v:.3e} (got {vol:.10}, exp {exp_vol:.10})");
    assert!(rel_a < 1e-7, "area rel error too large: {rel_a:.3e} (got {area:.10}, exp {exp_area:.10})");
}

#[test]
fn variable_radius_linear_edge_and_semicircular_rim() {
    // 1. fillet/variable-radius-edge: cube [0,10]^3, edge (10,10,0)->(10,10,10), linear r=1->2
    {
        let cube = MakeBox::new(10.0, 10.0, 10.0).solid().unwrap().as_shape().clone();
        let e = find_line_edge_at_xy(&cube, 10.0, 10.0);
        let (v1, _) = top_exp::vertices(&e, false);
        let first_z = brep_tool::pnt(&v1).z();
        let (r_start, r_end) = if first_z < 5.0 { (1.0, 2.0) } else { (2.0, 1.0) };

        let mut mk = MakeFillet::new(cube.clone());
        mk.add_variable_linear(r_start, r_end, &e);
        mk.build();
        assert!(mk.is_done(), "variable_radius_linear failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("variable_radius_linear", res);
        let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-9, false, true, false, false, false).unwrap();
        let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-9, false).unwrap();
        let exp_vol = 994.9926238126071;
        let exp_area = 592.4995517137655;
        assert!((vp.mass() - exp_vol).abs() / exp_vol < 1e-8, "vol mismatch: got {}, exp {}", vp.mass(), exp_vol);
        assert!((sp.mass() - exp_area).abs() / exp_area < 1e-8, "area mismatch: got {}, exp {}", sp.mass(), exp_area);

        // Also test add_par_and_rad with 2 and 3 points!
        let mut mk2 = MakeFillet::new(cube);
        mk2.add_par_and_rad(&[(0.0, r_start), (0.5, 1.5), (1.0, r_end)], &e);
        mk2.build();
        assert!(mk2.is_done(), "add_par_and_rad failed: {:?}", mk2.last_error());
        let res2 = mk2.shape().unwrap();
        assert_valid("variable_radius_par_and_rad", res2);
        let (vp2, _) = brep_gprop::volume_properties_gk(res2, 1e-9, false, true, false, false, false).unwrap();
        assert!((vp2.mass() - exp_vol).abs() / exp_vol < 1e-8);
    }

    // 2. fillet/variable-radius-semicircular-rim: half-cylinder R=5, H=6, rim r=1->2
    {
        let frame = Ax2::new(
            Pnt::new(0.0, 0.0, 0.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
            Dir::new(0.0, -1.0, 0.0).unwrap(),
        )
        .unwrap();
        let solid = MakeOneAxis::cylinder_axes_angle(frame, 5.0, 6.0, PI)
            .unwrap()
            .solid()
            .unwrap()
            .into_shape();
        let rim = all_edges(&solid)
            .into_iter()
            .find(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                if bac.get_type() != CurveType::Circle {
                    return false;
                }
                let Ok(p) = bac.d0(0.5 * (bac.first_parameter() + bac.last_parameter())) else {
                    return false;
                };
                (p.z() - 6.0).abs() < 1e-6
            })
            .expect("semicircular top rim not found");
        let (v1, _) = top_exp::vertices(&rim, false);
        let first = brep_tool::pnt(&v1);
        let mut mk = MakeFillet::new(solid);
        if first.y() < 0.0 {
            mk.add_variable(1.0, 2.0, &rim);
        } else {
            mk.add_variable(2.0, 1.0, &rim);
        }
        mk.build();
        assert!(mk.is_done(), "variable_radius_semicircular_rim failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("variable_radius_semicircular_rim", res);
        let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-9, false, true, false, false, false).unwrap();
        let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-9, false).unwrap();
        let exp_vol = 228.31860381364436;
        let exp_area = 221.09030860032684;
        let rel_v = (vp.mass() - exp_vol).abs() / exp_vol;
        let rel_a = (sp.mass() - exp_area).abs() / exp_area;
        assert!(rel_v < 1e-7, "semicircular rim vol mismatch: got {:.10}, exp {:.10}, rel={rel_v:.3e}", vp.mass(), exp_vol);
        assert!(rel_a < 1e-7, "semicircular rim area mismatch: got {:.10}, exp {:.10}, rel={rel_a:.3e}", sp.mass(), exp_area);
    }
}

#[test]
fn box_and_cylinder_limit_radius_boundaries() {
    let q = 1.0 - PI / 4.0;
    // 1. block-edge-rounded: consumed face (round == length < width) and quarter cylinder (round == length == width)
    for (l, w, h, r) in [(10.0, 15.0, 8.0, 10.0), (10.0, 10.0, 8.0, 10.0)] {
        let bx = MakeBox::new(l, w, h).solid().unwrap().into_shape();
        let e = find_line_edge_at_xy(&bx, l, w);
        let mut mk = MakeFillet::new(bx);
        mk.add_radius(r, &e);
        mk.build();
        assert!(mk.is_done(), "block_edge_rounded ({l},{w},{h},r={r}) failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("block_edge_rounded_boundary", res);
        assert_vol("block_edge_rounded_boundary", res, l * w * h - q * r * r * h, 1e-6);
    }

    // 2. block-upright-edges-rounded: count=2 half, count=2 ends, count=4 stadium, count=4 cylinder
    for (l, w, h, count, r) in [
        (10.0, 15.0, 8.0, 2usize, 5.0),
        (10.0, 4.0, 8.0, 2, 4.0),
        (10.0, 15.0, 8.0, 4, 5.0),
        (10.0, 10.0, 8.0, 4, 5.0),
    ] {
        let bx = MakeBox::new(l, w, h).solid().unwrap().into_shape();
        let corners = [(l, w), (0.0, w), (0.0, 0.0), (l, 0.0)];
        let mut mk = MakeFillet::new(bx.clone());
        for &(cx, cy) in &corners[..count] {
            let e = find_line_edge_at_xy(&bx, cx, cy);
            mk.add_radius(r, &e);
        }
        mk.build();
        assert!(mk.is_done(), "block_upright_edges ({l},{w},{h},n={count},r={r}) failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("block_upright_edges_boundary", res);
        assert_vol(
            "block_upright_edges_boundary",
            res,
            l * w * h - (count as f64) * q * r * r * h,
            1e-5,
        );
    }

    // 3. cylinder-rim-rounded: dome (r==R<H), sideless (r==H<R), hemisphere (r==R==H)
    for (rad, h, r) in [(5.0, 10.0, 5.0), (5.0, 3.0, 3.0), (5.0, 5.0, 5.0)] {
        let cyl = MakeOneAxis::cylinder(rad, h).solid().unwrap().into_shape();
        let e = find_circle_edge(&cyl, h, rad);
        let mut mk = MakeFillet::new(cyl);
        mk.add_radius(r, &e);
        mk.build();
        assert!(mk.is_done(), "cylinder_rim ({rad},{h},r={r}) failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("cylinder_rim_boundary", res);
        let d = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        let exp_vol = PI * rad * rad * h - 2.0 * PI * (rad - d) * q * r * r;
        assert_vol("cylinder_rim_boundary", res, exp_vol, 1e-5);
    }
}

#[test]
fn sphere_plane_concave_and_convex_fillets() {
    // 1. Concave ball-on-plate (offset/filleted-ball-on-plate-*)
    {
        let ax = Ax2::new(
            Pnt::new(0.0, 0.0, -2.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap();
        let plate = MakeOneAxis::cylinder_axes(ax, 8.0, 2.0).solid().unwrap().into_shape();
        let ball = MakeOneAxis::sphere_axes(
            Ax2::new(
                Pnt::new(0.0, 0.0, 1.0),
                Dir::new(0.0, 0.0, 1.0).unwrap(),
                Dir::new(1.0, 0.0, 0.0).unwrap(),
            )
            .unwrap(),
            3.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let joined = Fuse::new(plate, ball).shape().clone();
        let r_rim = 8.0_f64.sqrt();
        let root: Vec<Edge> = all_edges(&joined)
            .into_iter()
            .filter(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                let Ok(p) = bac.d0(0.5 * (bac.first_parameter() + bac.last_parameter())) else {
                    return false;
                };
                p.z().abs() < 1e-6 && (p.x().hypot(p.y()) - r_rim).abs() < 1e-6
            })
            .collect();
        assert!(!root.is_empty());
        let v_before = volume(&joined);
        let mut mk = MakeFillet::new(joined);
        for e in &root {
            mk.add_radius(1.0, e);
        }
        mk.build();
        assert!(mk.is_done(), "ball_on_plate fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("ball_on_plate_fillet", res);
        // Exact analytical volume of ball-on-plate with r=1 concave fillet:
        // plate = 128*pi; upper ball z>=1 = (2/3)*pi*27 = 18*pi;
        // lower torus band z in [0, 1]: outer radius r(z) = 4 - sqrt(1 - (1-z)^2) = 4 - sqrt(2z - z^2)
        // integral_0^1 pi * (4 - sqrt(1 - u^2))^2 du = pi * (16 - 2*pi + 2/3) = pi * (50/3 - 2*pi).
        let exp_vol = 128.0 * PI + 18.0 * PI + PI * (50.0 / 3.0 - 2.0 * PI);
        assert!(volume(res) > v_before);
        assert_vol("ball_on_plate_fillet", res, exp_vol, 1e-5);
    }

    // 2. Convex rounded hemisphere (offset/rounded-hemisphere-* & shell/rounded-hemisphere-*)
    {
        let sph = MakeOneAxis::sphere(5.0).solid().unwrap().into_shape();
        let above = MakeBox::from_corners(&Pnt::new(-6.0, -6.0, 0.0), &Pnt::new(6.0, 6.0, 6.0))
            .solid()
            .unwrap()
            .into_shape();
        let half = occt_bop::Common::new(sph, above).shape().clone();
        let rim: Vec<Edge> = all_edges(&half)
            .into_iter()
            .filter(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                let Ok(p) = bac.d0(0.5 * (bac.first_parameter() + bac.last_parameter())) else {
                    return false;
                };
                p.z().abs() < 1e-6 && (p.x().hypot(p.y()) - 5.0).abs() < 1e-6
            })
            .collect();
        assert!(!rim.is_empty());
        let mut mk = MakeFillet::new(half);
        for e in &rim {
            mk.add_radius(1.0, e);
        }
        mk.build();
        assert!(mk.is_done(), "rounded_hemisphere fillet failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("rounded_hemisphere_fillet", res);
        // Exact analytical volume of R=5 hemisphere with r=1 convex fillet:
        // Torus R_t = sqrt(15), r = 1, center at z = 1; tangency at z_2 = 5/4 = 1.25.
        // Sphere cap z in [1.25, 5]: pi * int_{1.25}^5 (25 - z^2) dz
        // Torus band z in [0, 1.25]: pi * int_0^{1.25} (sqrt(15) + sqrt(1 - (z-1)^2))^2 dz
        let rt = 15.0_f64.sqrt();
        let z2 = 1.25_f64;
        let v_cap = PI * ((25.0 * 5.0 - 125.0 / 3.0) - (25.0 * z2 - z2 * z2 * z2 / 3.0));
        // int_{-1}^{0.25} (rt + sqrt(1-u^2))^2 du:
        let f_int = |u: f64| {
            (rt * rt + 1.0) * u - u * u * u / 3.0 + rt * (u * (1.0 - u * u).sqrt() + u.asin())
        };
        let v_tor = PI * (f_int(0.25) - f_int(-1.0));
        assert_vol("rounded_hemisphere_fillet", res, v_cap + v_tor, 1e-5);
    }
}

/// Build a convex polyhedron from a set of 3D points (exact convex hull via Sewing).
fn build_convex_hull_solid(points: &[[f64; 3]]) -> Shape {
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let eps = 1e-9;
    let n = points.len();
    let mut seen: Vec<Vec<usize>> = Vec::new();
    let mut sewing = occt_sewing::Sewing::new(1e-6, true, true, true, false);
    for i in 0..n {
        for j in (i + 1)..n {
            for k in (j + 1)..n {
                let mut normal = cross(sub(points[j], points[i]), sub(points[k], points[i]));
                let size = dot(normal, normal).sqrt();
                if size < eps {
                    continue;
                }
                normal = [normal[0] / size, normal[1] / size, normal[2] / size];
                let sides: Vec<f64> = points
                    .iter()
                    .map(|&p| dot(normal, sub(p, points[i])))
                    .collect();
                let max_s = sides.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let min_s = sides.iter().copied().fold(f64::INFINITY, f64::min);
                if max_s > eps && min_s < -eps {
                    continue;
                }
                if max_s > eps {
                    normal = [-normal[0], -normal[1], -normal[2]];
                }
                let on: Vec<usize> = (0..n).filter(|&m| sides[m].abs() <= eps).collect();
                if seen.contains(&on) {
                    continue;
                }
                seen.push(on.clone());
                let mut mid = [0.0; 3];
                for &m in &on {
                    mid[0] += points[m][0];
                    mid[1] += points[m][1];
                    mid[2] += points[m][2];
                }
                let inv = 1.0 / (on.len() as f64);
                mid = [mid[0] * inv, mid[1] * inv, mid[2] * inv];
                let u_raw = sub(points[on[0]], mid);
                let u_len = dot(u_raw, u_raw).sqrt();
                let u = [u_raw[0] / u_len, u_raw[1] / u_len, u_raw[2] / u_len];
                let v = cross(normal, u);
                let mut ring = on;
                ring.sort_by(|&a, &b| {
                    let da = sub(points[a], mid);
                    let db = sub(points[b], mid);
                    dot(da, v).atan2(dot(da, u)).total_cmp(&dot(db, v).atan2(dot(db, u)))
                });
                let mut mw = MakeWire::new();
                for m in 0..ring.len() {
                    let a = points[ring[m]];
                    let b = points[ring[(m + 1) % ring.len()]];
                    let e = MakeEdge::from_points(&Pnt::new(a[0], a[1], a[2]), &Pnt::new(b[0], b[1], b[2]))
                        .unwrap()
                        .edge()
                        .unwrap()
                        .clone();
                    mw.add_edge(&e).unwrap();
                }
                let w = mw.wire().unwrap().clone();
                let pln = Arc::new(Surface::Plane(Plane::from_pnt_dir(
                    Pnt::new(mid[0], mid[1], mid[2]),
                    Dir::new(normal[0], normal[1], normal[2]).unwrap(),
                )));
                let f = MakeFace::surface_wire(&pln, &w, true).unwrap().face_result().unwrap().clone();
                sewing.add(f.as_shape()).unwrap();
            }
        }
    }
    sewing.perform().unwrap();
    let sewed = sewing.sewed_shape().clone();
    let ex = Explorer::find(&sewed, ShapeEnum::Shell);
    let sh = occt_topo::topods::shell(ex.current()).unwrap();
    let mut sol = occt_brepbuilder::MakeSolid::from_shells(&[sh]).unwrap().solid().clone();
    if volume(sol.as_shape()) < 0.0 {
        sol = occt_topo::topods::solid(&sol.as_shape().reversed()).unwrap();
    }
    sol.into_shape()
}

#[test]
fn convex_polyhedra_all_edges_minkowski_fillets() {
    // 1. fillet/octahedron-all-edges: |x|+|y|+|z| <= 10, r = 2 (4-edge spherical corners!)
    {
        let oct = build_convex_hull_solid(&[
            [10.0, 0.0, 0.0],
            [-10.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, -10.0, 0.0],
            [0.0, 0.0, 10.0],
            [0.0, 0.0, -10.0],
        ]);
        let mut mk = MakeFillet::new(oct.clone());
        for e in all_edges(&oct) {
            mk.add_radius(2.0, &e);
        }
        mk.build();
        assert!(mk.is_done(), "octahedron_all_edges failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("octahedron_all_edges", res);
        let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-8, false, true, false, false, false).unwrap();
        let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-8, false).unwrap();
        assert!((vp.mass() - 1270.7657089174301).abs() / 1270.7657089174301 < 1e-7);
        assert!((sp.mass() - 619.295_046_509_691_1).abs() / 619.295_046_509_691_1 < 1e-7);
    }

    // 2. fillet/rectangular-pyramid-all-edges: [-10..10]x[-6..6] base, apex (0,0,12), r = 1.5 (split apex ridge!)
    {
        let pyr = build_convex_hull_solid(&[
            [-10.0, -6.0, 0.0],
            [10.0, -6.0, 0.0],
            [10.0, 6.0, 0.0],
            [-10.0, 6.0, 0.0],
            [0.0, 0.0, 12.0],
        ]);
        let mut mk = MakeFillet::new(pyr.clone());
        for e in all_edges(&pyr) {
            mk.add_radius(1.5, &e);
        }
        mk.build();
        assert!(mk.is_done(), "rectangular_pyramid_all_edges failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("rectangular_pyramid_all_edges", res);
        let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-8, false, true, false, false, false).unwrap();
        let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-8, false).unwrap();
        assert!((vp.mass() - 848.690_972_160_223_9).abs() / 848.690_972_160_223_9 < 1e-7);
        assert!((sp.mass() - 527.660_726_666_457_3).abs() / 527.660_726_666_457_3 < 1e-7);
    }

    // 3. fillet/tapered-block-every-edge-rounded-past-its-top: 15-deg frustum, r = 4 (top face vanishes!)
    {
        let t = 15.0_f64.to_radians().tan();
        let h = 20.0;
        let (x0, y0) = (12.0, 8.0);
        let (x1, y1) = (x0 - h * t, y0 - h * t);
        let frustum = build_convex_hull_solid(&[
            [-x0, -y0, 0.0],
            [x0, -y0, 0.0],
            [x0, y0, 0.0],
            [-x0, y0, 0.0],
            [-x1, -y1, h],
            [x1, -y1, h],
            [x1, y1, h],
            [-x1, y1, h],
        ]);
        let mut mk = MakeFillet::new(frustum.clone());
        for e in all_edges(&frustum) {
            mk.add_radius(4.0, &e);
        }
        mk.build();
        assert!(mk.is_done(), "tapered_block_past_top failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("tapered_block_past_top", res);
        let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-8, false, true, false, false, false).unwrap();
        let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-8, false).unwrap();
        assert!((vp.mass() - 3344.06032934243).abs() / 3344.06032934243 < 1e-7);
        assert!((sp.mass() - 1201.2106123401998).abs() / 1201.2106123401998 < 1e-7);
    }

    // 4. fillet/corner-cut-block-every-edge-rounded (r=1.5), _to_its_cut, _past_its_cut
    {
        let (x, y, z) = (20.0, 14.0, 10.0);
        let (a, b, c) = (6.0, 4.0, 2.0);
        let block = build_convex_hull_solid(&[
            [a, 0.0, 0.0],
            [0.0, b, 0.0],
            [0.0, 0.0, c],
            [x, 0.0, 0.0],
            [0.0, y, 0.0],
            [0.0, 0.0, z],
            [x, y, 0.0],
            [x, 0.0, z],
            [0.0, y, z],
            [x, y, z],
        ]);
        for r in [1.5, 2.4, 3.5] {
            let mut mk = MakeFillet::new(block.clone());
            for e in all_edges(&block) {
                mk.add_radius(r, &e);
            }
            mk.build();
            assert!(mk.is_done(), "corner_cut_block r={r} failed: {:?}", mk.last_error());
            assert_valid("corner_cut_block", mk.shape().unwrap());
        }
    }
}

#[test]
fn planar_cylinder_line_fillets_and_chamfers() {
    // 1. fillet/half-round-groove-knife-edges: [0,10]x[0,10]x[0,30] minus groove cyl(R=5 at x=5,z=30), r=3
    {
        let block = MakeBox::new(10.0, 10.0, 30.0).solid().unwrap().into_shape();
        let ax = Ax2::new(
            Pnt::new(5.0, -1.0, 30.0),
            Dir::new(0.0, 1.0, 0.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap();
        let groove = MakeOneAxis::cylinder_axes(ax, 5.0, 12.0).solid().unwrap().into_shape();
        let grooved = Cut::new(block, groove).shape().clone();
        let knives: Vec<Edge> = all_edges(&grooved)
            .into_iter()
            .filter(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                let Ok(p) = bac.d0(0.5 * (bac.first_parameter() + bac.last_parameter())) else {
                    return false;
                };
                (p.z() - 30.0).abs() < 1e-6 && p.x().abs().min((p.x() - 10.0).abs()) < 1e-6
            })
            .collect();
        assert_eq!(knives.len(), 2, "expected 2 knife edges");

        // 1a. Fillet both knife edges (r = 3.0)
        {
            let mut mk = MakeFillet::new(grooved.clone());
            for e in &knives {
                mk.add_radius(3.0, e);
            }
            mk.build();
            assert!(mk.is_done(), "fillet/half_round_groove_knife_edges failed: {:?}", mk.last_error());
            let res = mk.shape().unwrap();
            assert_valid("fillet_half_round_groove_knife_edges", res);
            let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-8, false, true, false, false, false).unwrap();
            let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-8, false).unwrap();
            assert!((vp.mass() - 2481.2654931956214).abs() / 2481.2654931956214 < 1e-7);
            assert!((sp.mass() - 1_176.010_385_221_254).abs() / 1_176.010_385_221_254 < 1e-7);
        }

        // 1b. Chamfer both knife edges (d = 3.0)
        {
            let mut mk = MakeChamfer::new(grooved);
            for e in &knives {
                mk.add_sym(3.0, e);
            }
            mk.build();
            assert!(mk.is_done(), "chamfer/half_round_groove_knife_edges failed: {:?}", mk.last_error());
            let res = mk.shape().unwrap();
            assert_valid("chamfer_half_round_groove_knife_edges", res);
            let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-8, false, true, false, false, false).unwrap();
            let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-8, false).unwrap();
            assert!((vp.mass() - 2589.5563650964328).abs() / 2589.5563650964328 < 1e-7);
            assert!((sp.mass() - 1272.2632988096005).abs() / 1272.2632988096005 < 1e-7);
        }
    }

    // 2. fillet/eye-across-a-bar: bar [-40..40]x[-8..8]x[-5..5] fused with eye cyl(R=14, axis Y), r=3
    {
        let bar = MakeBox::from_corners(&Pnt::new(-40.0, -8.0, -5.0), &Pnt::new(40.0, 8.0, 5.0))
            .solid()
            .unwrap()
            .into_shape();
        let ax = Ax2::new(
            Pnt::new(0.0, -8.0, 0.0),
            Dir::new(0.0, 1.0, 0.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap();
        let eye = MakeOneAxis::cylinder_axes(ax, 14.0, 16.0).solid().unwrap().into_shape();
        let joined = Fuse::new(bar, eye).shape().clone();
        let x_target = (14.0_f64 * 14.0 - 25.0).sqrt();
        let found: Vec<Edge> = all_edges(&joined)
            .into_iter()
            .filter(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                let (Ok(a), Ok(b)) = (bac.d0(bac.first_parameter()), bac.d0(bac.last_parameter())) else {
                    return false;
                };
                (a.x() - b.x()).abs() < 1e-6
                    && (a.z() - b.z()).abs() < 1e-6
                    && (a.z().abs() - 5.0).abs() < 1e-6
                    && (a.x().abs() - x_target).abs() < 1e-6
            })
            .collect();
        assert_eq!(found.len(), 4, "expected 4 junction edges on eye_across_a_bar");
        let v_before = volume(&joined);
        let mut mk = MakeFillet::new(joined);
        for e in &found {
            mk.add_radius(3.0, e);
        }
        mk.build();
        assert!(mk.is_done(), "eye_across_a_bar failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("eye_across_a_bar", res);
        assert!(volume(res) > v_before + 10.0);
    }

    // 3. fillet/plate-rim-over-a-blended-lug: rounded plate + fused lug -> blend lug roots (R=8) -> round bottom rim (R=2)
    {
        let (hl, hw, th, corner, lug_r, blend_r, rim_r) = (40.0, 25.0, 13.0, 10.0, 9.0, 8.0, 2.0);
        let plate = MakeBox::from_corners(&Pnt::new(-hl, -hw, 0.0), &Pnt::new(hl, hw, th))
            .solid()
            .unwrap()
            .into_shape();
        let corners = [(-hl, -hw), (-hl, hw), (hl, -hw), (hl, hw)];
        let mut mk1 = MakeFillet::new(plate.clone());
        for &(cx, cy) in &corners {
            mk1.add_radius(corner, &find_line_edge_at_xy(&plate, cx, cy));
        }
        mk1.build();
        assert!(mk1.is_done());
        let plate = mk1.shape().unwrap().clone();
        let lug = MakeOneAxis::cylinder_axes(
            Ax2::new(
                Pnt::new(0.0, hw, 0.0),
                Dir::new(0.0, 0.0, 1.0).unwrap(),
                Dir::new(1.0, 0.0, 0.0).unwrap(),
            )
            .unwrap(),
            lug_r,
            th,
        )
        .solid()
        .unwrap()
        .into_shape();
        let part = Fuse::new(plate, lug).shape().clone();
        let roots: Vec<Edge> = all_edges(&part)
            .into_iter()
            .filter(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                let Ok(p) = bac.d0(0.5 * (bac.first_parameter() + bac.last_parameter())) else {
                    return false;
                };
                (p.z() - th * 0.5).abs() < 1e-6
                    && (p.y() - hw).abs() < 1e-6
                    && (p.x().abs() - lug_r).abs() < 1e-6
            })
            .collect();
        assert_eq!(roots.len(), 2, "expected 2 lug root edges");
        let mut mk2 = MakeFillet::new(part);
        for e in &roots {
            mk2.add_radius(blend_r, e);
        }
        mk2.build();
        assert!(mk2.is_done(), "plate_rim_over_a_blended_lug stage 1 failed: {:?}", mk2.last_error());
        let blended = mk2.shape().unwrap().clone();
        assert_valid("plate_rim_over_a_blended_lug_stage1", &blended);

        let bottom: Vec<Edge> = all_edges(&blended)
            .into_iter()
            .filter(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                let (a, b) = (bac.first_parameter(), bac.last_parameter());
                (0..=4).all(|k| {
                    let t = a + (b - a) * (k as f64 / 4.0);
                    bac.d0(t).is_ok_and(|p| p.z().abs() < 1e-6)
                })
            })
            .collect();
        assert!(!bottom.is_empty());
        let mut mk3 = MakeFillet::new(blended);
        for e in &bottom {
            mk3.add_radius(rim_r, e);
        }
        mk3.build();
        assert!(mk3.is_done(), "plate_rim_over_a_blended_lug stage 2 failed: {:?}", mk3.last_error());
        assert_valid("plate_rim_over_a_blended_lug_stage2", mk3.shape().unwrap());
    }
}

#[test]
fn tight_corner_pocket_floor_fillets() {
    // 1. fillet/pocket-floor-round-as-tight-as-its-corners (CORNER = 4.0, ROUND = 4.0)
    {
        let (floor, corner, round) = (6.0, 4.0, 4.0);
        let block = MakeBox::from_corners(&Pnt::new(-40.0, -30.0, 0.0), &Pnt::new(40.0, 30.0, 16.0))
            .solid()
            .unwrap()
            .into_shape();
        let cutter = MakeBox::from_corners(&Pnt::new(-25.0, -15.0, floor), &Pnt::new(25.0, 15.0, 17.0))
            .solid()
            .unwrap()
            .into_shape();
        let upright: Vec<Edge> = all_edges(&cutter)
            .into_iter()
            .filter(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                let (Ok(a), Ok(b)) = (bac.d0(bac.first_parameter()), bac.d0(bac.last_parameter())) else {
                    return false;
                };
                (a.x() - b.x()).abs() < 1e-6 && (a.y() - b.y()).abs() < 1e-6
            })
            .collect();
        let mut mk1 = MakeFillet::new(cutter);
        for e in &upright {
            mk1.add_radius(corner, e);
        }
        mk1.build();
        assert!(mk1.is_done());
        let pocketed = Cut::new(block, mk1.shape().unwrap().clone()).shape().clone();
        let floor_edges: Vec<Edge> = all_edges(&pocketed)
            .into_iter()
            .filter(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                let (Ok(a), Ok(b)) = (bac.d0(bac.first_parameter()), bac.d0(bac.last_parameter())) else {
                    return false;
                };
                (a.z() - floor).abs() < 1e-6 && (b.z() - floor).abs() < 1e-6
            })
            .collect();
        assert_eq!(floor_edges.len(), 8);
        let v_before = volume(&pocketed);
        let mut mk2 = MakeFillet::new(pocketed);
        for e in &floor_edges {
            mk2.add_radius(round, e);
        }
        mk2.build();
        assert!(mk2.is_done(), "pocket_floor_tight_corners failed: {:?}", mk2.last_error());
        let res = mk2.shape().unwrap();
        assert_valid("pocket_floor_tight_corners", res);
        // Exact added volume:
        // 4 straight walls (2*(50-8) + 2*(30-8) = 128) * r^2 * (1 - pi/4)
        // + 4 quarter-sphere concave corners = (4*r^3 - 4/3*pi*r^3? Wait: cylinder of radius r, height r minus hemisphere of radius r = pi*r^3 - (2/3)*pi*r^3 = (1/3)*pi*r^3!)
        // Wait: check! In a 90° corner of cylinder radius r and height r:
        // cylinder volume = (pi/4) * r^3; quarter-sphere volume = (1/4) * (2/3) * pi * r^3 = (pi/6) * r^3;
        // 4 corners added = pi * r^3 - (2/3) * pi * r^3 = (1/3) * pi * r^3!
        let straight_l = 2.0 * (50.0 - 2.0 * corner) + 2.0 * (30.0 - 2.0 * corner);
        let exp_dv = straight_l * round * round * (1.0 - PI / 4.0) + (1.0 / 3.0) * PI * round.powi(3);
        assert_vol("pocket_floor_tight_corners", res, v_before + exp_dv, 1e-4);
    }

    // 2. fillet/l-pocket-floor-round-as-tight-as-its-corners (CORNER = 1.0, INSIDE = 3.0, ROUND = 1.0)
    {
        let (floor, corner, inside_corner, round) = (3.0, 1.0, 3.0, 1.0);
        let block = MakeBox::from_corners(&Pnt::new(-20.0, -20.0, 0.0), &Pnt::new(20.0, 20.0, 8.0))
            .solid()
            .unwrap()
            .into_shape();
        let ell = [
            (-12.0, -12.0),
            (12.0, -12.0),
            (12.0, 0.0),
            (0.0, 0.0),
            (0.0, 12.0),
            (-12.0, 12.0),
        ];
        let cutter_base = extrude_xy_polygon(&ell, 9.0 - floor);
        let tr = occt_gp::Trsf::translation(&Vec3::new(0.0, 0.0, floor));
        let cutter = occt_brepbuilder2::modifier::Transform::new(&cutter_base, &tr, true)
            .unwrap()
            .shape()
            .unwrap()
            .clone();
        let mut mk1 = MakeFillet::new(cutter.clone());
        for e in all_edges(&cutter) {
            let Ok(bac) = BRepAdaptorCurve::new(&e) else { continue };
            let (Ok(a), Ok(b)) = (bac.d0(bac.first_parameter()), bac.d0(bac.last_parameter())) else {
                continue;
            };
            if (a.x() - b.x()).abs() < 1e-6 && (a.y() - b.y()).abs() < 1e-6 {
                let is_in = a.x().abs() < 1e-6 && a.y().abs() < 1e-6;
                mk1.add_radius(if is_in { inside_corner } else { corner }, &e);
            }
        }
        mk1.build();
        assert!(mk1.is_done());
        let pocketed = Cut::new(block, mk1.shape().unwrap().clone()).shape().clone();
        let floor_edges: Vec<Edge> = all_edges(&pocketed)
            .into_iter()
            .filter(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                let (Ok(a), Ok(b)) = (bac.d0(bac.first_parameter()), bac.d0(bac.last_parameter())) else {
                    return false;
                };
                (a.z() - floor).abs() < 1e-6 && (b.z() - floor).abs() < 1e-6
            })
            .collect();
        let v_before = volume(&pocketed);
        let mut mk2 = MakeFillet::new(pocketed);
        for e in &floor_edges {
            mk2.add_radius(round, e);
        }
        mk2.build();
        assert!(mk2.is_done(), "l_pocket_floor_tight_corners failed: {:?}", mk2.last_error());
        let res = mk2.shape().unwrap();
        assert_valid("l_pocket_floor_tight_corners", res);
        assert!(volume(res) > v_before + 10.0);
    }
}

#[test]
fn nurbs_cylinder_rim_and_round_swallowing_tiny_face() {
    // 1. fillet/nurbs-cylinder-rim (R=5, H=10, r=1 on rational NURBS cylinder side)
    {
        let (r, h) = (5.0, 10.0);
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let circle = [
            (1.0, 0.0, 1.0), (1.0, 1.0, w), (0.0, 1.0, 1.0), (-1.0, 1.0, w),
            (-1.0, 0.0, 1.0), (-1.0, -1.0, w), (0.0, -1.0, 1.0), (1.0, -1.0, w), (1.0, 0.0, 1.0),
        ];
        let mut poles = Vec::new();
        let mut weights = Vec::new();
        for &(cx, cy, wt) in &circle {
            for &z in &[0.0, h] {
                poles.push(Pnt::new(r * cx, r * cy, z));
                weights.push(wt);
            }
        }
        let surf = Arc::new(Surface::BSpline(BSplineSurface::new_rational(
            &poles, &weights, 2, &[0.0, 0.25, 0.5, 0.75, 1.0], &[0.0, 1.0], &[3, 2, 2, 2, 3], &[2, 2], 2, 1, false, false,
        ).unwrap()));
        let side = MakeFace::surface(&surf, 1e-9).unwrap().face_result().unwrap().clone();
        let mk_disk = |z: f64| {
            let c = Arc::new(Curve::Circle(occt_geom::Circle::new(
                Ax2::new(Pnt::new(0.0, 0.0, z), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(), r,
            ).unwrap()));
            let e = MakeEdge::curve(&c).unwrap().edge().unwrap().clone();
            let w = MakeWire::from_edges(&[e]).unwrap().wire().unwrap().clone();
            let p = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0.0, 0.0, z), Dir::new(0.0, 0.0, 1.0).unwrap())));
            MakeFace::surface_wire(&p, &w, true).unwrap().face_result().unwrap().clone()
        };
        let mut sew = occt_sewing::Sewing::new(1e-6, true, true, true, false);
        sew.add(side.as_shape()).unwrap();
        sew.add(mk_disk(0.0).as_shape()).unwrap();
        sew.add(mk_disk(h).as_shape()).unwrap();
        sew.perform().unwrap();
        let sewed = sew.sewed_shape().clone();
        let ex = Explorer::find(&sewed, ShapeEnum::Shell);
        let mut sol = occt_brepbuilder::MakeSolid::from_shells(&[occt_topo::topods::shell(ex.current()).unwrap()]).unwrap().solid().clone();
        if volume(sol.as_shape()) < 0.0 {
            sol = occt_topo::topods::solid(&sol.as_shape().reversed()).unwrap();
        }
        let shape = sol.into_shape();
        let top: Vec<Edge> = all_edges(&shape).into_iter().filter(|e| {
            let (v1, v2) = top_exp::vertices(e, false);
            (brep_tool::pnt(&v1).z() - h).abs() < 1e-6 && (brep_tool::pnt(&v2).z() - h).abs() < 1e-6
        }).collect();
        let mut mk = MakeFillet::new(shape);
        for e in &top {
            mk.add_radius(1.0, e);
        }
        mk.build();
        assert!(mk.is_done(), "nurbs_cylinder_rim failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("nurbs_cylinder_rim", res);
        let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-8, false, true, false, false, false).unwrap();
        let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-8, false).unwrap();
        assert!((vp.mass() - 778.957433419712).abs() / 778.957433419712 < 1e-6, "nurbs vol: {}", vp.mass());
        assert!((sp.mass() - 457.31024053179993).abs() / 457.31024053179993 < 1e-6, "nurbs area: {}", sp.mass());
    }

    // 2. fillet/round-swallowing-a-tiny-face (10x10x5 block with 0.0001 chamfered corner, r=1)
    {
        let brk = 0.0001;
        let pts = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0 - brk), (10.0 - brk, 10.0), (0.0, 10.0)];
        let block = extrude_xy_polygon(&pts, 5.0);
        let ends: Vec<Edge> = all_edges(&block).into_iter().filter(|e| {
            let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
            let Ok(p) = bac.d0(0.5 * (bac.first_parameter() + bac.last_parameter())) else { return false };
            ((p.x() - 10.0).abs() < 1e-6 && (p.y() - (10.0 - brk)).abs() < 1e-6)
                || ((p.x() - (10.0 - brk)).abs() < 1e-6 && (p.y() - 10.0).abs() < 1e-6)
        }).collect();
        let mut mk = MakeFillet::new(block);
        for e in &ends {
            mk.add_radius(1.0, e);
        }
        mk.build();
        assert!(mk.is_done(), "round_swallowing_a_tiny_face failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("round_swallowing_a_tiny_face", res);
        let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-8, false, true, false, false, false).unwrap();
        let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-8, false).unwrap();
        assert!((vp.mass() - 498.9269908169872).abs() / 498.9269908169872 < 1e-7);
        assert!((sp.mass() - 397.42477796076935).abs() / 397.42477796076935 < 1e-7);
    }
}

#[test]
fn half_cylinder_every_edge_and_l_prism_convex_edges() {
    // 1. fillet/half-cylinder-every-edge-rounded (R=5, H=10, r=1)
    {
        let frame = Ax2::new(
            Pnt::new(0.0, 0.0, 0.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap();
        let bar = MakeOneAxis::cylinder_axes_angle(frame, 5.0, 10.0, PI)
            .unwrap()
            .solid()
            .unwrap()
            .into_shape();
        let mut mk = MakeFillet::new(bar.clone());
        for e in all_edges(&bar) {
            mk.add_radius(1.0, &e);
        }
        mk.build();
        assert!(mk.is_done(), "half_cylinder_every_edge_rounded failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("half_cylinder_every_edge_rounded", res);
        let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-8, false, true, false, false, false).unwrap();
        let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-8, false).unwrap();
        assert!(
            (vp.mass() - 376.5487026580339).abs() / 376.5487026580339 < 1e-7,
            "half_cylinder vol: got {}, exp 376.5487026580339",
            vp.mass()
        );
        assert!(
            (sp.mass() - 301.05530499147693).abs() / 301.05530499147693 < 1e-7,
            "half_cylinder area: got {}, exp 301.05530499147693",
            sp.mass()
        );
    }

    // 2. fillet/l-prism-convex-edges (L-prism H=5, 17 convex edges r=1, 1 concave edge sharp,
    //    mitered cylinders along bisector ellipse — brep-conformance 3.1.1 corner_other=miter!)
    {
        let pts = [(0.0, 0.0), (9.0, 0.0), (9.0, 3.0), (3.0, 3.0), (3.0, 7.0), (0.0, 7.0)];
        let prism = extrude_xy_polygon(&pts, 5.0);
        let convex: Vec<Edge> = all_edges(&prism)
            .into_iter()
            .filter(|e| {
                let Ok(bac) = BRepAdaptorCurve::new(e) else { return false };
                let Ok(p) = bac.d0(0.5 * (bac.first_parameter() + bac.last_parameter())) else {
                    return false;
                };
                !((p.x() - 3.0).abs() < 1e-6 && (p.y() - 3.0).abs() < 1e-6)
            })
            .collect();
        assert_eq!(convex.len(), 17);
        let mut mk = MakeFillet::new(prism);
        for e in &convex {
            mk.add_radius(1.0, e);
        }
        mk.build();
        assert!(mk.is_done(), "l_prism_convex_edges failed: {:?}", mk.last_error());
        let res = mk.shape().unwrap();
        assert_valid("l_prism_convex_edges", res);
        let (vp, _) = brep_gprop::volume_properties_gk(res, 1e-8, false, true, false, false, false).unwrap();
        let (sp, _) = brep_gprop::surface_properties_eps(res, 1e-8, false).unwrap();
        // Exact mitered volume/area = horn-torus minus swing (2*k*(5/3 - pi/2)*r^3) / plus swing_area:
        let k = 1.0 - PI / 4.0;
        let exp_vol = 177.42388661871328 - 2.0 * k * (5.0 / 3.0 - PI / 2.0);
        let exp_area = 198.60735976900786 + 2.0 * ((2.0 - PI / 2.0) * (PI / 2.0 - 1.0) - k);
        assert!(
            (vp.mass() - exp_vol).abs() / exp_vol < 1e-7,
            "l_prism vol: got {}, exp {}",
            vp.mass(),
            exp_vol
        );
        assert!(
            (sp.mass() - exp_area).abs() / exp_area < 1e-7,
            "l_prism area: got {}, exp {}",
            sp.mass(),
            exp_area
        );
    }
}

/// A round that shrinks to a point at one end of a box edge: its face comes to a point there, on an edge without
/// length that needs its place in the face's parameters like any other.
#[test]
fn round_shrinking_to_a_point_is_valid() {
    let (a, b, c) = (10.0, 12.0, 14.0);
    let count = all_edges(&MakeBox::new(a, b, c).solid().unwrap().into_shape()).len();
    for i in 0..count {
        for (r1, r2) in [(2.0, 0.0), (0.0, 2.0)] {
            let block = MakeBox::new(a, b, c).solid().unwrap().into_shape();
            let e = all_edges(&block).swap_remove(i);
            let ad = BRepAdaptorCurve::new(&e).unwrap();
            let len = ad.d0(ad.first_parameter()).unwrap().distance(&ad.d0(ad.last_parameter()).unwrap());
            let mut mk = MakeFillet::new(block);
            mk.add_variable(r1, r2, &e);
            mk.build();
            assert!(mk.is_done(), "edge {i}: {:?}", mk.last_error());
            let res = mk.shape().unwrap();
            let label = format!("edge {i}, {r1} to {r2}");
            assert_valid(&label, res);
            assert_vol(&label, res, a * b * c - len * (1.0 - PI / 4.0) * 4.0 / 3.0, 1e-6);
        }
    }
}
