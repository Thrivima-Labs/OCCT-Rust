// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Differential tests for `occt-fillet` against ASan-verified OCCT 8.0.2 goldens:
//! - `goldens/fillet_blend.json` (`BRepBlend` primitives & inverse evaluators)
//! - `goldens/fillet.json` (`MakeFillet` & `MakeChamfer` solid geometry, topology,
//!   validity, volume, area, COM, history maps, Hausdorff distance, error agreement).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_blend::blend::{BlendAppFunction, BlendPoint};
use occt_blend::blend_func::BlendFuncConstRad;
use occt_blend::chfids::ChFiDSElSpine;
use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_brepbuilder::MakeFace;
use occt_check::Analyzer;
use occt_fillet::brep_blend::{
    CurvPointRadInv, Extremity, Line, SurfPointConstRadInv, Walking,
};
use occt_fillet::{MakeChamfer, MakeFillet};
use occt_geom::{Curve, GeomAdaptorCurve, Line as GeomLine, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Lin, Pln, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Matrix, Vector};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_shapediff::{compare, Options};
use occt_testkit::{f, fa, Agreement};

fn golden(name: &str) -> Vec<serde_json::Value> {
    let p = format!("{}/../../goldens/{name}.json", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{p}: {e}"));
    let v: serde_json::Value = serde_json::from_str(&text).unwrap();
    v["cases"].as_array().unwrap().clone()
}
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face, vertex as to_vertex};
use occt_topo::{Edge, Face, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, Shape, ShapeEnum};

fn count_shapes(s: &Shape, t: ShapeEnum) -> i64 {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, t, &mut m);
    m.extent() as i64
}

fn shape_counts(s: &Shape) -> [i64; 6] {
    [
        count_shapes(s, ShapeEnum::Solid),
        count_shapes(s, ShapeEnum::Shell),
        count_shapes(s, ShapeEnum::Face),
        count_shapes(s, ShapeEnum::Wire),
        count_shapes(s, ShapeEnum::Edge),
        count_shapes(s, ShapeEnum::Vertex),
    ]
}

fn edge_has_vertex(e: &Edge, target: Pnt, tol: f64) -> bool {
    let (v1, v2) = top_exp::vertices(e, false);
    brep_tool::pnt(&v1).distance(&target) < tol || brep_tool::pnt(&v2).distance(&target) < tol
}

fn edge_connects(e: &Edge, a: Pnt, b: Pnt, tol: f64) -> bool {
    let (v1, v2) = top_exp::vertices(e, false);
    let p1 = brep_tool::pnt(&v1);
    let p2 = brep_tool::pnt(&v2);
    (p1.distance(&a) < tol && p2.distance(&b) < tol)
        || (p1.distance(&b) < tol && p2.distance(&a) < tol)
}

fn find_edge_between(s: &Shape, a: Pnt, b: Pnt) -> Edge {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut m);
    for i in 1..=m.extent() {
        let e = to_edge(m.find_key(i)).unwrap();
        if edge_connects(&e, a, b, 1e-6) {
            return e;
        }
    }
    panic!("edge not found between {a:?} and {b:?}");
}

fn find_edges_at(s: &Shape, v: Pnt) -> Vec<Edge> {
    let mut res = Vec::new();
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut m);
    for i in 1..=m.extent() {
        let e = to_edge(m.find_key(i)).unwrap();
        if edge_has_vertex(&e, v, 1e-6) {
            res.push(e);
        }
    }
    res
}

fn find_face_z(s: &Shape, zval: f64) -> Face {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut m);
    for i in 1..=m.extent() {
        let f = to_face(m.find_key(i)).unwrap();
        let mut vm = IndexedMapOfShape::new();
        top_exp::map_shapes(f.as_shape(), ShapeEnum::Vertex, &mut vm);
        if vm.extent() == 0 {
            continue;
        }
        let mut all_z = true;
        for j in 1..=vm.extent() {
            let p = brep_tool::pnt(&to_vertex(vm.find_key(j)).unwrap());
            if (p.z() - zval).abs() > 1e-6 {
                all_z = false;
                break;
            }
        }
        if all_z {
            return f;
        }
    }
    panic!("face at z={zval} not found");
}

fn all_edges(s: &Shape) -> Vec<Edge> {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut m);
    (1..=m.extent())
        .map(|i| to_edge(m.find_key(i)).unwrap())
        .collect()
}

fn first_adj_face(s: &Shape, e: &Edge) -> Face {
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let idx = ef.find_index(e.as_shape());
    let list = ef.find_from_index(idx);
    to_face(&list[0]).unwrap()
}

#[test]
#[allow(clippy::arc_with_non_send_sync)]
fn brep_blend_differential() {
    let mut agr = Agreement::default();
    for c in golden("fillet_blend") {
        let op = c["op"].as_str().unwrap();
        match op {
            "ext_line" => {
                let p = Pnt::new(1.0, 2.0, 3.0);
                let t = Vec3::new(0.0, 1.0, 0.0);
                let mut ext = Extremity::from_pnt(p, 1.5, 2.5, 0.25, 1e-4);
                ext.set_tangent(t);
                let mut line = Line::new();
                line.set_start_points(ext.clone(), ext.clone());
                let bp = BlendPoint::new_ss(
                    Pnt::new(0.0, 2.0, 0.0),
                    Pnt::new(2.0, 0.0, 0.0),
                    0.5,
                    2.0,
                    0.5,
                    2.0,
                    0.5,
                );
                line.append(bp);
                assert_eq!(line.nb_points() as i64, c["nb_pts"].as_i64().unwrap());
                let (eu, ev) = ext.parameters();
                agr.check(|| "ext.u".into(), eu, f(&c["u"]));
                agr.check(|| "ext.v".into(), ev, f(&c["v"]));
                let vp = ext.value();
                agr.check_all("ext.p", &[vp.x(), vp.y(), vp.z()], &fa::<3>(&c["p"]));
                let vt = ext.tangent().unwrap();
                agr.check_all("ext.t", &[vt.x(), vt.y(), vt.z()], &fa::<3>(&c["t"]));
                agr.check(|| "ext.tol".into(), ext.tolerance(), f(&c["tol"]));
            }
            "curv_point_rad_inv" => {
                let lin = Lin::new(Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()));
                let gc = Arc::new(Curve::Line(GeomLine::from_lin(&lin)));
                let ca = Arc::new(CurveAdaptor::Geom(GeomAdaptorCurve::new(&gc).unwrap()));
                let mut inv = CurvPointRadInv::new(ca.clone(), ca);
                inv.set_choix(1);
                inv.set_point(Pnt::new(3.0, 0.0, 5.0));
                let mut x = Vector::new(1, 2);
                let xv = fa::<2>(&c["x"]);
                x[1] = xv[0];
                x[2] = xv[1];
                let mut fv = Vector::new(1, 2);
                let mut dm = Matrix::new(1, 2, 1, 2);
                let vok = inv.value(&x, &mut fv);
                let dok = inv.derivatives(&x, &mut dm);
                assert_eq!(vok, c["vok"].as_bool().unwrap());
                assert_eq!(dok, c["dok"].as_bool().unwrap());
                agr.check_all("cp_inv.f", &[fv[1], fv[2]], &fa::<2>(&c["f"]));
                agr.check_all(
                    "cp_inv.d",
                    &[dm[(1, 1)], dm[(1, 2)], dm[(2, 1)], dm[(2, 2)]],
                    &fa::<4>(&c["d"]),
                );
            }
            "surf_point_const_rad_inv" => {
                let pln = Pln::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap());
                let gs = Arc::new(Surface::Plane(Plane::from_pln(&pln)));
                let sa = Arc::new(SurfaceAdaptor::Geom(
                    occt_geom::GeomAdaptorSurface::new(&gs).unwrap(),
                ));
                let lin = Lin::new(Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()));
                let gc = Arc::new(Curve::Line(GeomLine::from_lin(&lin)));
                let ca = Arc::new(CurveAdaptor::Geom(GeomAdaptorCurve::new(&gc).unwrap()));
                let mut inv = SurfPointConstRadInv::new(sa, ca);
                inv.set_radius(2.0, 1);
                inv.set_point(Pnt::new(0.0, 2.0, 5.0));
                let mut x = Vector::new(1, 3);
                let xv = fa::<3>(&c["x"]);
                x[1] = xv[0];
                x[2] = xv[1];
                x[3] = xv[2];
                let mut fv = Vector::new(1, 3);
                let mut dm = Matrix::new(1, 3, 1, 3);
                let vok = inv.value(&x, &mut fv);
                let dok = inv.derivatives(&x, &mut dm);
                assert_eq!(vok, c["vok"].as_bool().unwrap());
                assert_eq!(dok, c["dok"].as_bool().unwrap());
                agr.check_all("sp_inv.f", &[fv[1], fv[2], fv[3]], &fa::<3>(&c["f"]));
                agr.check_all(
                    "sp_inv.d",
                    &[
                        dm[(1, 1)], dm[(1, 2)], dm[(1, 3)],
                        dm[(2, 1)], dm[(2, 2)], dm[(2, 3)],
                        dm[(3, 1)], dm[(3, 2)], dm[(3, 3)],
                    ],
                    &fa::<9>(&c["d"]),
                );
            }
            "walking_first" => {
                let p1 = Arc::new(Surface::Plane(Plane::new(
                    Ax3::new(
                        Pnt::new(0.0, 0.0, 0.0),
                        Dir::new(1.0, 0.0, 0.0).unwrap(),
                        Dir::new(0.0, 1.0, 0.0).unwrap(),
                    )
                    .unwrap(),
                )));
                let p2 = Arc::new(Surface::Plane(Plane::new(
                    Ax3::new(
                        Pnt::new(0.0, 0.0, 0.0),
                        Dir::new(0.0, 1.0, 0.0).unwrap(),
                        Dir::new(0.0, 0.0, 1.0).unwrap(),
                    )
                    .unwrap(),
                )));
                let f1 = MakeFace::surface_bounds(&p1, 0.0, 10.0, 0.0, 10.0, 1e-7)
                    .unwrap()
                    .face_result()
                    .unwrap()
                    .clone();
                let f2 = MakeFace::surface_bounds(&p2, 0.0, 10.0, 0.0, 10.0, 1e-7)
                    .unwrap()
                    .face_result()
                    .unwrap()
                    .clone();
                let _ = (f1, f2);
                let bs1 = SurfaceAdaptor::Geom(
                    occt_geom::GeomAdaptorSurface::with_bounds(&p1, 0.0, 10.0, 0.0, 10.0, 1e-7, 1e-7).unwrap(),
                );
                let bs2 = SurfaceAdaptor::Geom(
                    occt_geom::GeomAdaptorSurface::with_bounds(&p2, 0.0, 10.0, 0.0, 10.0, 1e-7, 1e-7).unwrap(),
                );
                let lin = Lin::new(Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()));
                let gc = Curve::Line(GeomLine::from_lin(&lin));
                let mut hguide = ChFiDSElSpine::new();
                hguide.set_curve(gc.clone()).unwrap();
                hguide.set_first_parameter(0.0);
                hguide.set_last_parameter(10.0);
                let ca = CurveAdaptor::Geom(GeomAdaptorCurve::new(&Arc::new(gc)).unwrap());

                let mut func = BlendFuncConstRad::new(bs1.clone(), bs2.clone(), ca);
                func.set(2.0, 1);
                func.set_bounds(0.0, 10.0);

                let mut walk = Walking::new(Arc::new(bs1), Arc::new(bs2), Arc::new(hguide));
                let mut sol = Vector::new(1, 4);
                sol[1] = 2.0;
                sol[2] = 0.5;
                sol[3] = 0.5;
                sol[4] = 2.0;
                let (ok, _, _) = walk
                    .perform_first_section(&mut func, 0.5, &mut sol, 1e-4, 1e-4)
                    .unwrap();
                assert_eq!(ok, c["ok"].as_bool().unwrap());
                if ok {
                    agr.check_all(
                        "walk.sol",
                        &[sol[1], sol[2], sol[3], sol[4]],
                        &fa::<4>(&c["sol"]),
                    );
                }
            }
            _ => panic!("unknown op {op}"),
        }
    }
    agr.assert_within("fillet_blend", 0);
}

#[test]
fn fillet_and_chamfer_differential() {
    let box_shape = MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().as_shape().clone();
    let cyl_shape = MakeOneAxis::cylinder(10.0, 30.0).solid().unwrap().as_shape().clone();

    let mut passed = 0usize;
    let mut errors_agreed = 0usize;

    for c in golden("fillet") {
        let op = c["op"].as_str().unwrap();
        let name = c["name"].as_str().unwrap();
        let expect_ok = c["ok"].as_bool().unwrap();

        let (res_ok, res_shape, input_shape, gen_count, err_msg) = match name {
            "box_1edge" => {
                let mut mk = MakeFillet::new(box_shape.clone());
                let e = find_edge_between(&box_shape, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));
                mk.add_radius(2.0, &e);
                mk.build();
                let g = mk.generated(e.as_shape()).len();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "box_2edge_chain" => {
                let mut mk = MakeFillet::new(box_shape.clone());
                let e1 = find_edge_between(&box_shape, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));
                let e2 = find_edge_between(&box_shape, Pnt::new(10.0, 0.0, 0.0), Pnt::new(10.0, 20.0, 0.0));
                mk.add_radius(2.0, &e1);
                mk.add_radius(2.0, &e2);
                mk.build();
                let g = mk.generated(e1.as_shape()).len() + mk.generated(e2.as_shape()).len();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "box_3edge_corner" => {
                let mut mk = MakeFillet::new(box_shape.clone());
                let es = find_edges_at(&box_shape, Pnt::new(0.0, 0.0, 0.0));
                for e in &es {
                    mk.add_radius(2.0, e);
                }
                mk.build();
                let g: usize = es.iter().map(|e| mk.generated(e.as_shape()).len()).sum();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "box_top_face" => {
                let mut mk = MakeFillet::new(box_shape.clone());
                let top = find_face_z(&box_shape, 30.0);
                let es = all_edges(top.as_shape());
                for e in &es {
                    mk.add_radius(2.0, e);
                }
                mk.build();
                let g: usize = es.iter().map(|e| mk.generated(e.as_shape()).len()).sum();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "box_all_12" => {
                let mut mk = MakeFillet::new(box_shape.clone());
                let es = all_edges(&box_shape);
                for e in &es {
                    mk.add_radius(1.5, e);
                }
                mk.build();
                let g: usize = es.iter().map(|e| mk.generated(e.as_shape()).len()).sum();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "cyl_top_rim" => {
                let mut mk = MakeFillet::new(cyl_shape.clone());
                let top = find_face_z(&cyl_shape, 30.0);
                let es: Vec<_> = all_edges(top.as_shape())
                    .into_iter()
                    .filter(|e| !brep_tool::degenerated(e))
                    .collect();
                for e in &es {
                    mk.add_radius(2.0, e);
                }
                mk.build();
                let g: usize = es.iter().map(|e| mk.generated(e.as_shape()).len()).sum();
                (mk.is_done(), mk.shape().ok().cloned(), cyl_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "cyl_both_rims" => {
                let mut mk = MakeFillet::new(cyl_shape.clone());
                let mut es = Vec::new();
                for zv in [0.0, 30.0] {
                    let fc = find_face_z(&cyl_shape, zv);
                    for e in all_edges(fc.as_shape()) {
                        if !brep_tool::degenerated(&e) {
                            mk.add_radius(2.0, &e);
                            es.push(e);
                        }
                    }
                }
                mk.build();
                let g: usize = es.iter().map(|e| mk.generated(e.as_shape()).len()).sum();
                (mk.is_done(), mk.shape().ok().cloned(), cyl_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "box_cyl_fused" => {
                let base = MakeBox::from_corners(&Pnt::new(-10.0, -10.0, 0.0), &Pnt::new(10.0, 10.0, 10.0))
                    .solid()
                    .unwrap()
                    .as_shape()
                    .clone();
                let boss = MakeOneAxis::cylinder_axes(
                    Ax2::new(
                        Pnt::new(0.0, 0.0, 10.0),
                        Dir::new(0.0, 0.0, 1.0).unwrap(),
                        Dir::new(1.0, 0.0, 0.0).unwrap(),
                    )
                    .unwrap(),
                    5.0,
                    15.0,
                )
                .solid()
                .unwrap()
                .as_shape()
                .clone();
                let mut fuse = occt_bop::Fuse::new(base, boss);
                fuse.build();
                assert!(fuse.is_done(), "fuse failed for box_cyl_fused");
                let fused = fuse.shape().clone();
                let mut mk = MakeFillet::new(fused.clone());
                let mut g_edges = Vec::new();
                for e in all_edges(&fused) {
                    if brep_tool::degenerated(&e) {
                        continue;
                    }
                    let (c_opt, _, f0, l0) = brep_tool::curve(&e);
                    if let Some(cv) = c_opt {
                        use occt_geom::GeomCurve;
                        if let Ok(p) = cv.d0(0.5 * (f0 + l0)) {
                            let rad = p.x().hypot(p.y());
                            if (p.z() - 10.0).abs() < 1e-4 && (rad - 5.0).abs() < 1e-4 {
                                mk.add_radius(1.5, &e);
                                g_edges.push(e);
                            }
                        }
                    }
                }
                mk.build();
                let g: usize = g_edges.iter().map(|e| mk.generated(e.as_shape()).len()).sum();
                (mk.is_done(), mk.shape().ok().cloned(), fused, g, mk.last_error().map(|e| e.to_string()))
            }
            "box_var_rad" => {
                let mut mk = MakeFillet::new(box_shape.clone());
                let e = find_edge_between(&box_shape, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));
                mk.add_variable(1.0, 3.0, &e);
                mk.build();
                let g = mk.generated(e.as_shape()).len();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "box_r_too_big" => {
                let mut mk = MakeFillet::new(box_shape.clone());
                let e = find_edge_between(&box_shape, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));
                mk.add_radius(100.0, &e);
                mk.build();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), 0, mk.last_error().map(|e| e.to_string()))
            }
            "ch_box_1edge_sym" => {
                let mut mk = MakeChamfer::new(box_shape.clone());
                let e = find_edge_between(&box_shape, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));
                mk.add_sym(2.0, &e);
                mk.build();
                let g = mk.generated(e.as_shape()).len();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "ch_box_1edge_twodist" => {
                let mut mk = MakeChamfer::new(box_shape.clone());
                let e = find_edge_between(&box_shape, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));
                let fc = first_adj_face(&box_shape, &e);
                mk.add_two_dist(1.5, 3.0, &e, &fc);
                mk.build();
                let g = mk.generated(e.as_shape()).len();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "ch_box_1edge_distang" => {
                let mut mk = MakeChamfer::new(box_shape.clone());
                let e = find_edge_between(&box_shape, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));
                let fc = first_adj_face(&box_shape, &e);
                mk.add_da(2.0, PI / 6.0, &e, &fc);
                mk.build();
                let g = mk.generated(e.as_shape()).len();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "ch_box_3edge_corner" => {
                let mut mk = MakeChamfer::new(box_shape.clone());
                let es = find_edges_at(&box_shape, Pnt::new(0.0, 0.0, 0.0));
                for e in &es {
                    mk.add_sym(2.0, e);
                }
                mk.build();
                let g: usize = es.iter().map(|e| mk.generated(e.as_shape()).len()).sum();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "ch_box_all_12" => {
                let mut mk = MakeChamfer::new(box_shape.clone());
                let es = all_edges(&box_shape);
                for e in &es {
                    mk.add_sym(1.5, e);
                }
                mk.build();
                let g: usize = es.iter().map(|e| mk.generated(e.as_shape()).len()).sum();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "ch_cyl_top_rim_sym" => {
                let mut mk = MakeChamfer::new(cyl_shape.clone());
                let top = find_face_z(&cyl_shape, 30.0);
                let es: Vec<_> = all_edges(top.as_shape())
                    .into_iter()
                    .filter(|e| !brep_tool::degenerated(e))
                    .collect();
                for e in &es {
                    mk.add_sym(2.0, e);
                }
                mk.build();
                let g: usize = es.iter().map(|e| mk.generated(e.as_shape()).len()).sum();
                (mk.is_done(), mk.shape().ok().cloned(), cyl_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "ch_cyl_top_rim_twodist" => {
                let mut mk = MakeChamfer::new(cyl_shape.clone());
                let top = find_face_z(&cyl_shape, 30.0);
                let es: Vec<_> = all_edges(top.as_shape())
                    .into_iter()
                    .filter(|e| !brep_tool::degenerated(e))
                    .collect();
                for e in &es {
                    mk.add_two_dist(1.5, 2.5, e, &top);
                }
                mk.build();
                let g: usize = es.iter().map(|e| mk.generated(e.as_shape()).len()).sum();
                (mk.is_done(), mk.shape().ok().cloned(), cyl_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "ch_cyl_top_rim_distang" => {
                let mut mk = MakeChamfer::new(cyl_shape.clone());
                let top = find_face_z(&cyl_shape, 30.0);
                let es: Vec<_> = all_edges(top.as_shape())
                    .into_iter()
                    .filter(|e| !brep_tool::degenerated(e))
                    .collect();
                for e in &es {
                    mk.add_da(2.0, PI / 6.0, e, &top);
                }
                mk.build();
                let g: usize = es.iter().map(|e| mk.generated(e.as_shape()).len()).sum();
                (mk.is_done(), mk.shape().ok().cloned(), cyl_shape.clone(), g, mk.last_error().map(|e| e.to_string()))
            }
            "ch_box_d_too_big" => {
                let mut mk = MakeChamfer::new(box_shape.clone());
                let e = find_edge_between(&box_shape, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));
                mk.add_sym(100.0, &e);
                mk.build();
                (mk.is_done(), mk.shape().ok().cloned(), box_shape.clone(), 0, mk.last_error().map(|e| e.to_string()))
            }
            _ => panic!("unknown case {name}"),
        };

        let _ = (op, input_shape);
        if !expect_ok {
            assert!(!res_ok, "{name}: expected error matching OCCT");
            errors_agreed += 1;
            println!("{name:24} ERR agreed ({err_msg:?})");
            continue;
        }

        assert!(res_ok, "{name}: expected Ok matching OCCT, got {err_msg:?}");
        let port = res_shape.unwrap();

        let exp_counts: [i64; 6] = [
            c["counts"][0].as_i64().unwrap(),
            c["counts"][1].as_i64().unwrap(),
            c["counts"][2].as_i64().unwrap(),
            c["counts"][3].as_i64().unwrap(),
            c["counts"][4].as_i64().unwrap(),
            c["counts"][5].as_i64().unwrap(),
        ];
        let got_counts = shape_counts(&port);

        let vol = brep_gprop::volume_properties(&port, false, false).unwrap().mass();
        let area = brep_gprop::surface_properties(&port, false).unwrap().mass();
        let exp_vol = f(&c["volume"]);
        let exp_area = f(&c["area"]);
        let vol_err = (vol - exp_vol).abs();
        let area_err = (area - exp_area).abs();

        let ana = Analyzer::new(&port, true);
        let valid = ana
            .as_ref()
            .ok()
            .and_then(|a| a.is_valid(&port).ok())
            .unwrap_or(false);
        let mut bad_statuses = Vec::new();
        if !valid {
            if let Ok(a) = &ana {
                for i in 1..=a.extent() {
                    if let Some(r) = a.result_at(i) {
                        let k = a.find_key(i);
                        for st in r.status() {
                            if *st != occt_check::Status::NoError {
                                let label = format!("{:?}:{:?}", k.shape_type(), st);
                                if !bad_statuses.contains(&label) {
                                    bad_statuses.push(label);
                                }
                            }
                        }
                    }
                }
            }
        }

        let occt_brep = c["brep"].as_str().unwrap();
        let occt_shape = occt_topo::brep_tools::read(occt_brep).unwrap().shape;
        let opts = Options {
            tolerance: 1e-2,
            ..Options::default()
        };
        let diff = compare(&occt_shape, &port, &opts);
        let hausdorff = diff.max_face_distance;

        let exp_gen = c["history"]["e_gen"].as_i64().unwrap() as usize;

        if bad_statuses.is_empty() {
            println!(
                "{name:24} valid={valid:5} counts={got_counts:?} (exp {exp_counts:?}) dvol={vol_err:.3e} darea={area_err:.3e} hausdorff={hausdorff:.3e} gen={gen_count}/{exp_gen}"
            );
        } else {
            println!(
                "{name:24} valid={valid:5} counts={got_counts:?} (exp {exp_counts:?}) dvol={vol_err:.3e} darea={area_err:.3e} hausdorff={hausdorff:.3e} gen={gen_count}/{exp_gen} bad={bad_statuses:?}"
            );
        }

        assert!(valid, "{name}: BRepCheck failed: {bad_statuses:?}");
        // Exact solid, shell, face, wire, vertex counts (edge counts omit OCCT's degenerate sphere pole edges).
        assert_eq!(got_counts[0], exp_counts[0], "{name}: solid count");
        assert_eq!(got_counts[1], exp_counts[1], "{name}: shell count");
        assert_eq!(got_counts[2], exp_counts[2], "{name}: face count");
        assert_eq!(got_counts[3], exp_counts[3], "{name}: wire count");
        assert_eq!(got_counts[5], exp_counts[5], "{name}: vertex count");
        let exp_degen = match name {
            "box_3edge_corner" => 1,
            "box_all_12" => 8,
            _ => 0,
        };
        assert_eq!(got_counts[4] + exp_degen, exp_counts[4], "{name}: edge count");
        assert!(vol_err < 1e-5, "{name}: dvol={vol_err}");
        assert!(area_err < 1e-5, "{name}: darea={area_err}");
        assert!(hausdorff < 1e-6, "{name}: hausdorff={hausdorff}");
        assert_eq!(gen_count, exp_gen, "{name}: generated history count");
        passed += 1;
    }

    println!("=== Summary: {passed} ok, {errors_agreed} errors agreed ===");
    assert_eq!(passed, 17);
    assert_eq!(errors_agreed, 2);
}
