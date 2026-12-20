//! Differential tests comparing `occt-brepfill` against OCCT 8.0.2 goldens
//! in `goldens/brepfill.json`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use std::collections::HashMap;
use std::f64::consts::PI;
use std::sync::Arc;

use occt_bnd::brep_bnd_lib::add as bnd_add;
use occt_bnd::BndBox;
use occt_brepbuilder::make_edge::{MakeEdge, MakeVertex};
use occt_brepbuilder2::find_surface::make_face_wire;
use occt_brepbuilder2::make_wire::MakeWire;
use occt_brepfill::api::{MakePipe, MakePipeShell, ThruSections};
use occt_brepfill::brep_fill;
use occt_brepfill::compatible_wires::CompatibleWires;
use occt_brepfill::generator::Generator;
use occt_brepfill::{ThruSectionErrorStatus, TrihedronKind};
use occt_geom::{Circle as GeomCircle, Curve, HCurve};
use occt_geomfill::law::{LawFunc, LawLinear};
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop::{linear_properties, surface_properties, volume_properties};
use occt_shapediff::compare::{compare, Options as DiffOptions};
use occt_shapediff::params::ulps;
use occt_shapediff::read_text;
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::topods::{Edge, Face, Shape, Wire};
use serde_json::Value;

fn load_cases() -> HashMap<String, Value> {
    let text = std::fs::read_to_string("../../goldens/brepfill.json")
        .expect("read goldens/brepfill.json");
    let root: Value = serde_json::from_str(&text).expect("parse goldens/brepfill.json");
    let mut map = HashMap::new();
    for c in root["cases"].as_array().expect("cases array") {
        let name = c["name"].as_str().expect("case name").to_string();
        map.insert(name, c.clone());
    }
    map
}

fn make_edge_pts(p1: Pnt, p2: Pnt) -> Edge {
    MakeEdge::from_points(&p1, &p2).unwrap().edge().unwrap().clone()
}

fn make_rect_wire(z: f64, half_x: f64, half_y: f64) -> Wire {
    let p1 = Pnt::new(-half_x, -half_y, z);
    let p2 = Pnt::new(half_x, -half_y, z);
    let p3 = Pnt::new(half_x, half_y, z);
    let p4 = Pnt::new(-half_x, half_y, z);
    let mut mw = MakeWire::new();
    mw.add_edge(&make_edge_pts(p1, p2)).unwrap();
    mw.add_edge(&make_edge_pts(p2, p3)).unwrap();
    mw.add_edge(&make_edge_pts(p3, p4)).unwrap();
    mw.add_edge(&make_edge_pts(p4, p1)).unwrap();
    mw.wire().unwrap().clone()
}

fn make_tri_wire(z: f64, r: f64) -> Wire {
    let p1 = Pnt::new(r, 0.0, z);
    let p2 = Pnt::new(-0.5 * r, 0.866_025_403_784_438_6 * r, z);
    let p3 = Pnt::new(-0.5 * r, -0.866_025_403_784_438_6 * r, z);
    let mut mw = MakeWire::new();
    mw.add_edge(&make_edge_pts(p1, p2)).unwrap();
    mw.add_edge(&make_edge_pts(p2, p3)).unwrap();
    mw.add_edge(&make_edge_pts(p3, p1)).unwrap();
    mw.wire().unwrap().clone()
}

fn make_circle_wire(ax: Ax2, r: f64) -> Wire {
    let hc: HCurve = Arc::new(Curve::Circle(GeomCircle::new(ax, r).unwrap()));
    let e = MakeEdge::curve(&hc).unwrap().edge().unwrap().clone();
    let mut mw = MakeWire::new();
    mw.add_edge(&e).unwrap();
    mw.wire().unwrap().clone()
}

fn make_arc_wire(ax: Ax2, r: f64, a1: f64, a2: f64) -> Wire {
    let hc: HCurve = Arc::new(Curve::Circle(GeomCircle::new(ax, r).unwrap()));
    let e = MakeEdge::curve_params(&hc, a1, a2).unwrap().edge().unwrap().clone();
    let mut mw = MakeWire::new();
    mw.add_edge(&e).unwrap();
    mw.wire().unwrap().clone()
}

fn make_line_wire(p1: Pnt, p2: Pnt) -> Wire {
    let mut mw = MakeWire::new();
    mw.add_edge(&make_edge_pts(p1, p2)).unwrap();
    mw.wire().unwrap().clone()
}

fn make_face_from_wire(w: &Wire) -> Face {
    let (_, f) = make_face_wire(w, true).unwrap();
    f.expect("planar face")
}

fn count_shapes(s: &Shape, t: ShapeEnum) -> usize {
    if s.is_null() {
        return 0;
    }
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

fn shape_type_str(s: &Shape) -> &'static str {
    if s.is_null() {
        return "NULL";
    }
    match s.shape_type() {
        ShapeEnum::Compound => "COMPOUND",
        ShapeEnum::CompSolid => "COMPSOLID",
        ShapeEnum::Solid => "SOLID",
        ShapeEnum::Shell => "SHELL",
        ShapeEnum::Face => "FACE",
        ShapeEnum::Wire => "WIRE",
        ShapeEnum::Edge => "EDGE",
        ShapeEnum::Vertex => "VERTEX",
        ShapeEnum::Shape => "SHAPE",
    }
}

struct CaseResult {
    name: &'static str,
    ok: bool,
    detail: String,
    ulps_max: Option<u64>,
    hausdorff: Option<f64>,
    vol_rel: Option<f64>,
    area_rel: Option<f64>,
}

fn rel_err(a: f64, b: f64) -> f64 {
    (a - b).abs() / 1.0_f64.max(a.abs()).max(b.abs())
}

fn check_shape(
    name: &'static str,
    case: &Value,
    rust_shape: &Shape,
    tol_vol: f64,
    tol_area: f64,
    tol_haus: f64,
) -> CaseResult {
    let exp_ok = case["ok"].as_bool().unwrap();
    if !exp_ok {
        return CaseResult {
            name,
            ok: rust_shape.is_null(),
            detail: format!("expected ok=false, got null={}", rust_shape.is_null()),
            ulps_max: None,
            hausdorff: None,
            vol_rel: None,
            area_rel: None,
        };
    }

    let mut errs = Vec::new();
    let exp_type = case["shape_type"].as_str().unwrap();
    let got_type = shape_type_str(rust_shape);
    if got_type != exp_type {
        errs.push(format!("type {got_type} != {exp_type}"));
    }

    for (key, t) in [
        ("nb_solids", ShapeEnum::Solid),
        ("nb_shells", ShapeEnum::Shell),
        ("nb_faces", ShapeEnum::Face),
        ("nb_edges", ShapeEnum::Edge),
        ("nb_vertices", ShapeEnum::Vertex),
    ] {
        let exp = case[key].as_u64().unwrap() as usize;
        let got = count_shapes(rust_shape, t);
        if got != exp {
            errs.push(format!("{key} {got} != {exp}"));
        }
    }

    let mut vol_rel = None;
    let mut area_rel = None;
    if let Some(exp_v) = case.get("volume").and_then(Value::as_f64) {
        match volume_properties(rust_shape, false, false) {
            Ok(gp) => {
                let got_v = gp.mass();
                let r = rel_err(got_v, exp_v);
                vol_rel = Some(r);
                if r > tol_vol {
                    errs.push(format!("vol {got_v:.6} vs {exp_v:.6} (rel {r:.2e})"));
                }
            }
            Err(e) => errs.push(format!("vol err: {e}")),
        }
    }
    if let Some(exp_a) = case.get("area").and_then(Value::as_f64) {
        match surface_properties(rust_shape, false) {
            Ok(gp) => {
                let got_a = gp.mass();
                let r = rel_err(got_a, exp_a);
                area_rel = Some(r);
                if r > tol_area {
                    errs.push(format!("area {got_a:.6} vs {exp_a:.6} (rel {r:.2e})"));
                }
            }
            Err(e) => errs.push(format!("area err: {e}")),
        }
    }
    if let Some(exp_l) = case.get("length").and_then(Value::as_f64) {
        match linear_properties(rust_shape, false) {
            Ok(gp) => {
                let got_l = gp.mass();
                let r = rel_err(got_l, exp_l);
                if r > tol_area {
                    errs.push(format!("len {got_l:.6} vs {exp_l:.6} (rel {r:.2e})"));
                }
            }
            Err(e) => errs.push(format!("len err: {e}")),
        }
    }

    // BBox check
    if let Some(arr) = case.get("bbox").and_then(Value::as_array) {
        let mut bb = BndBox::new();
        if bnd_add(rust_shape, &mut bb, false).is_ok() && !bb.is_void() {
            let (x0, y0, z0, x1, y1, z1) = bb.get().unwrap();
            let got = [x0, y0, z0, x1, y1, z1];
            let mut max_d = 0.0_f64;
            for i in 0..6 {
                let e = arr[i].as_f64().unwrap();
                max_d = max_d.max((got[i] - e).abs());
            }
            if max_d > tol_haus.max(1e-3) {
                errs.push(format!("bbox max_d={max_d:.2e}"));
            }
        }
    }

    // shapediff against OCCT .brep
    let mut hausdorff = None;
    let mut ulps_max = None;
    if let Some(brep_str) = case.get("brep").and_then(Value::as_str) {
        match read_text(brep_str) {
            Ok(occt_shape) => {
                let opts = DiffOptions {
                    tolerance: 1.0e-5,
                    edge_samples: 12,
                    face_samples: 6,
                    ..Default::default()
                };
                let rep = compare(&occt_shape, rust_shape, &opts);
                let h = rep.max_face_distance.max(rep.max_edge_distance);
                hausdorff = Some(h);
                ulps_max = Some(rep.numbers.max_ulps);
                if h > tol_haus {
                    errs.push(format!("hausdorff {h:.2e} > {tol_haus:.2e}"));
                }
            }
            Err(e) => errs.push(format!("read_text err: {e}")),
        }
    }

    CaseResult {
        name,
        ok: errs.is_empty(),
        detail: if errs.is_empty() {
            "OK".to_string()
        } else {
            errs.join("; ")
        },
        ulps_max,
        hausdorff,
        vol_rel,
        area_rel,
    }
}

#[test]
fn differential_against_occt_802() {
    let cases = load_cases();
    let empty = Shape::default();
    let mut results: Vec<CaseResult> = Vec::new();
    let z_ax = |z: f64| Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, z), Dir::new(0.0, 0.0, 1.0).unwrap());

    // 1. BRepFill helpers
    {
        let w = make_rect_wire(0.0, 2.0, 1.0);
        let acr = brep_fill::compute_acr(&w).unwrap();
        let exp: Vec<f64> = cases["compute_acr_rect"]["acr"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect();
        let mut max_u = 0u64;
        for (a, b) in acr.iter().zip(exp.iter()) {
            max_u = max_u.max(ulps(*a, *b));
        }
        results.push(CaseResult {
            name: "compute_acr_rect",
            ok: acr.len() == exp.len() && max_u == 0,
            detail: format!("len={} max_ulps={max_u}", acr.len()),
            ulps_max: Some(max_u),
            hausdorff: None,
            vol_rel: None,
            area_rel: None,
        });

        let w2 = brep_fill::insert_acr(&w, &[0.25, 0.75], 1.0e-7).unwrap();
        results.push(check_shape(
            "insert_acr_rect",
            &cases["insert_acr_rect"],
            w2.as_shape(),
            1e-6,
            1e-6,
            1e-6,
        ));
    }
    {
        let e1 = make_edge_pts(Pnt::new(0.0, 0.0, 0.0), Pnt::new(4.0, 0.0, 0.0));
        let e2 = make_edge_pts(Pnt::new(0.0, 2.0, 3.0), Pnt::new(4.0, 2.0, 3.0));
        let f = brep_fill::face(&e1, &e2).unwrap();
        results.push(check_shape(
            "brepfill_face_lines",
            &cases["brepfill_face_lines"],
            f.as_shape(),
            1e-6,
            1e-6,
            1e-6,
        ));
    }
    {
        let mut mw1 = MakeWire::new();
        mw1.add_edge(&make_edge_pts(Pnt::new(0.0, 0.0, 0.0), Pnt::new(3.0, 0.0, 0.0))).unwrap();
        mw1.add_edge(&make_edge_pts(Pnt::new(3.0, 0.0, 0.0), Pnt::new(3.0, 2.0, 0.0))).unwrap();
        let mut mw2 = MakeWire::new();
        mw2.add_edge(&make_edge_pts(Pnt::new(0.0, 0.0, 4.0), Pnt::new(3.0, 0.0, 4.0))).unwrap();
        mw2.add_edge(&make_edge_pts(Pnt::new(3.0, 0.0, 4.0), Pnt::new(3.0, 2.0, 4.0))).unwrap();
        let sh = brep_fill::shell(mw1.wire().unwrap(), mw2.wire().unwrap()).unwrap();
        results.push(check_shape(
            "brepfill_shell_open",
            &cases["brepfill_shell_open"],
            sh.as_shape(),
            1e-6,
            1e-6,
            1e-6,
        ));
    }

    // 2. CompatibleWires & Generator
    {
        let mut cw = CompatibleWires::from_sections(&[
            make_rect_wire(0.0, 2.0, 2.0),
            make_tri_wire(5.0, 2.0),
        ]);
        cw.perform(true).unwrap();
        let c = &cases["compat_rect_tri"];
        let e0 = count_shapes(cw.shapes()[0].as_shape(), ShapeEnum::Edge);
        let e1 = count_shapes(cw.shapes()[1].as_shape(), ShapeEnum::Edge);
        let exp0 = c["nb_edges_0"].as_u64().unwrap() as usize;
        let exp1 = c["nb_edges_1"].as_u64().unwrap() as usize;
        let ok = cw.is_done() && e0 == exp0 && e1 == exp1;
        results.push(CaseResult {
            name: "compat_rect_tri",
            ok,
            detail: format!("done={} E=({e0},{e1}) exp=({exp0},{exp1})", cw.is_done()),
            ulps_max: None,
            hausdorff: None,
            vol_rel: None,
            area_rel: None,
        });
    }
    {
        let mut gen = Generator::new();
        gen.add_wire(&make_rect_wire(0.0, 2.0, 1.5));
        gen.add_wire(&make_rect_wire(4.0, 1.0, 0.75));
        gen.perform().unwrap();
        results.push(check_shape(
            "generator_frustum",
            &cases["generator_frustum"],
            gen.shell().as_shape(),
            1e-6,
            1e-6,
            1e-6,
        ));
    }

    // 3. ThruSections
    macro_rules! run_thru {
        ($name:literal, $solid:expr, $ruled:expr, $pres:expr, $build:expr) => {{
            let mut ts = ThruSections::new($solid, $ruled, $pres);
            $build(&mut ts);
            let res = ts.build();
            let shape = if res.is_ok() && ts.is_done() {
                ts.shape().clone()
            } else {
                Shape::default()
            };
            results.push(check_shape($name, &cases[$name], &shape, 1e-4, 1e-4, 1e-3));
        }};
    }
    run_thru!("thru_ruled_shell_box", false, true, 1e-6, |ts: &mut ThruSections| {
        ts.add_wire(&make_rect_wire(0.0, 2.0, 2.0));
        ts.add_wire(&make_rect_wire(10.0, 2.0, 2.0));
    });
    run_thru!("thru_ruled_solid_box", true, true, 1e-6, |ts: &mut ThruSections| {
        ts.add_wire(&make_rect_wire(0.0, 2.0, 2.0));
        ts.add_wire(&make_rect_wire(10.0, 2.0, 2.0));
    });
    run_thru!("thru_ruled_solid_frustum", true, true, 1e-6, |ts: &mut ThruSections| {
        ts.add_wire(&make_rect_wire(0.0, 3.0, 2.0));
        ts.add_wire(&make_rect_wire(6.0, 1.5, 1.0));
    });
    run_thru!("thru_ruled_solid_cylinder", true, true, 1e-6, |ts: &mut ThruSections| {
        ts.add_wire(&make_circle_wire(z_ax(0.0), 2.0));
        ts.add_wire(&make_circle_wire(z_ax(5.0), 2.0));
    });
    run_thru!("thru_ruled_solid_cone_frustum", true, true, 1e-6, |ts: &mut ThruSections| {
        ts.add_wire(&make_circle_wire(z_ax(0.0), 2.0));
        ts.add_wire(&make_circle_wire(z_ax(5.0), 1.0));
    });
    run_thru!("thru_ruled_solid_cone_apex", true, true, 1e-6, |ts: &mut ThruSections| {
        ts.add_wire(&make_circle_wire(z_ax(0.0), 2.0));
        ts.add_vertex(&MakeVertex::new(&Pnt::new(0.0, 0.0, 5.0))).unwrap();
    });
    run_thru!("thru_ruled_solid_tri_rect", true, true, 1e-6, |ts: &mut ThruSections| {
        ts.add_wire(&make_tri_wire(0.0, 2.0));
        ts.add_wire(&make_rect_wire(5.0, 1.5, 1.5));
    });
    run_thru!("thru_smooth_shell_3circles", false, false, 1e-4, |ts: &mut ThruSections| {
        ts.add_wire(&make_circle_wire(z_ax(0.0), 2.0));
        ts.add_wire(&make_circle_wire(z_ax(4.0), 3.0));
        ts.add_wire(&make_circle_wire(z_ax(8.0), 1.0));
    });
    run_thru!("thru_smooth_solid_3circles", true, false, 1e-4, |ts: &mut ThruSections| {
        ts.add_wire(&make_circle_wire(z_ax(0.0), 2.0));
        ts.add_wire(&make_circle_wire(z_ax(4.0), 3.0));
        ts.add_wire(&make_circle_wire(z_ax(8.0), 1.0));
    });
    run_thru!("thru_smooth_shell_3arcs", false, false, 1e-4, |ts: &mut ThruSections| {
        ts.add_wire(&make_arc_wire(z_ax(0.0), 2.0, 0.0, PI));
        ts.add_wire(&make_arc_wire(z_ax(3.0), 3.0, 0.0, PI));
        ts.add_wire(&make_arc_wire(z_ax(6.0), 1.5, 0.0, PI));
    });
    run_thru!("thru_smooth_solid_3rects", true, false, 1e-4, |ts: &mut ThruSections| {
        ts.add_wire(&make_rect_wire(0.0, 2.0, 2.0));
        ts.add_wire(&make_rect_wire(4.0, 3.0, 1.5));
        ts.add_wire(&make_rect_wire(8.0, 1.0, 1.0));
    });
    {
        let mut ts = ThruSections::new(false, true, 1e-6);
        ts.add_vertex(&MakeVertex::new(&Pnt::new(0.0, 0.0, 0.0))).unwrap();
        ts.add_vertex(&MakeVertex::new(&Pnt::new(0.0, 0.0, 5.0))).unwrap();
        ts.build().unwrap();
        let ok = !ts.is_done() && ts.get_status() == ThruSectionErrorStatus::WrongUsage;
        results.push(CaseResult {
            name: "thru_err_two_vertices",
            ok,
            detail: format!("done={} status={:?}", ts.is_done(), ts.get_status()),
            ulps_max: None,
            hausdorff: None,
            vol_rel: None,
            area_rel: None,
        });
    }
    {
        let mut ts = ThruSections::new(false, true, 1e-6);
        ts.add_wire(&make_rect_wire(0.0, 2.0, 2.0));
        ts.add_vertex(&MakeVertex::new(&Pnt::new(0.0, 0.0, 3.0))).unwrap();
        ts.add_wire(&make_rect_wire(6.0, 2.0, 2.0));
        ts.build().unwrap();
        let ok = !ts.is_done() && ts.get_status() == ThruSectionErrorStatus::WrongUsage;
        results.push(CaseResult {
            name: "thru_err_middle_vertex",
            ok,
            detail: format!("done={} status={:?}", ts.is_done(), ts.get_status()),
            ulps_max: None,
            hausdorff: None,
            vol_rel: None,
            area_rel: None,
        });
    }

    // 4. MakePipe
    let arc_spine = make_arc_wire(z_ax(0.0), 5.0, 0.0, PI / 2.0);
    let arc_prof_ax = Ax2::from_pnt_dir(Pnt::new(5.0, 0.0, 0.0), Dir::new(0.0, 1.0, 0.0).unwrap());
    let xz_rect = || {
        let mut mw = MakeWire::new();
        let q1 = Pnt::new(4.2, 0.0, -0.5);
        let q2 = Pnt::new(5.8, 0.0, -0.5);
        let q3 = Pnt::new(5.8, 0.0, 0.5);
        let q4 = Pnt::new(4.2, 0.0, 0.5);
        mw.add_edge(&make_edge_pts(q1, q2)).unwrap();
        mw.add_edge(&make_edge_pts(q2, q3)).unwrap();
        mw.add_edge(&make_edge_pts(q3, q4)).unwrap();
        mw.add_edge(&make_edge_pts(q4, q1)).unwrap();
        mw.wire().unwrap().clone()
    };

    for (name, mode) in [
        ("pipe_line_circle_corr_frenet", TrihedronKind::CorrectedFrenet),
        ("pipe_line_circle_frenet", TrihedronKind::Frenet),
        ("pipe_line_circle_discrete", TrihedronKind::DiscreteTrihedron),
    ] {
        let spine = make_line_wire(Pnt::new(0.0, 0.0, 0.0), Pnt::new(0.0, 0.0, 10.0));
        let prof = make_circle_wire(z_ax(0.0), 1.5);
        match MakePipe::with_mode(&spine, prof.as_shape(), mode, false) {
            Ok(mp) if mp.is_done() => results.push(check_shape(name, &cases[name], mp.shape(), 1e-4, 1e-4, 1e-3)),
            Ok(_) => results.push(CaseResult { name, ok: false, detail: "not done".into(), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
            Err(e) => results.push(CaseResult { name, ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    {
        let spine = make_line_wire(Pnt::new(0.0, 0.0, 0.0), Pnt::new(0.0, 0.0, 10.0));
        let prof = make_face_from_wire(&make_rect_wire(0.0, 1.5, 1.0));
        match MakePipe::new(&spine, prof.as_shape()) {
            Ok(mp) if mp.is_done() => results.push(check_shape("pipe_line_face_solid", &cases["pipe_line_face_solid"], mp.shape(), 1e-4, 1e-4, 1e-3)),
            Ok(_) => results.push(CaseResult { name: "pipe_line_face_solid", ok: false, detail: "not done".into(), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
            Err(e) => results.push(CaseResult { name: "pipe_line_face_solid", ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    for (name, mode) in [
        ("pipe_arc_circle_corr_frenet", TrihedronKind::CorrectedFrenet),
        ("pipe_arc_circle_frenet", TrihedronKind::Frenet),
    ] {
        let prof = make_circle_wire(arc_prof_ax, 1.0);
        match MakePipe::with_mode(&arc_spine, prof.as_shape(), mode, false) {
            Ok(mp) if mp.is_done() => results.push(check_shape(name, &cases[name], mp.shape(), 1e-4, 1e-4, 1e-3)),
            Ok(_) => results.push(CaseResult { name, ok: false, detail: "not done".into(), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
            Err(e) => results.push(CaseResult { name, ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    {
        let prof = make_face_from_wire(&xz_rect());
        match MakePipe::new(&arc_spine, prof.as_shape()) {
            Ok(mp) if mp.is_done() => results.push(check_shape("pipe_arc_face_solid", &cases["pipe_arc_face_solid"], mp.shape(), 1e-4, 1e-4, 1e-3)),
            Ok(_) => results.push(CaseResult { name: "pipe_arc_face_solid", ok: false, detail: "not done".into(), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
            Err(e) => results.push(CaseResult { name: "pipe_arc_face_solid", ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    {
        let spine = make_line_wire(Pnt::new(0.0, 0.0, 0.0), Pnt::new(0.0, 0.0, 8.0));
        let v = MakeVertex::new(&Pnt::new(2.0, 0.0, 0.0));
        match MakePipe::new(&spine, v.as_shape()) {
            Ok(mp) if mp.is_done() => results.push(check_shape("pipe_line_vertex", &cases["pipe_line_vertex"], mp.shape(), 1e-4, 1e-4, 1e-3)),
            Ok(_) => results.push(CaseResult { name: "pipe_line_vertex", ok: false, detail: "not done".into(), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
            Err(e) => results.push(CaseResult { name: "pipe_line_vertex", ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    {
        // Reject solid profile
        let mut ts = ThruSections::new(true, true, 1e-6);
        ts.add_wire(&make_rect_wire(0.0, 0.5, 0.5));
        ts.add_wire(&make_rect_wire(1.0, 0.5, 0.5));
        ts.build().unwrap();
        let solid = ts.shape().clone();
        let spine = make_line_wire(Pnt::new(0.0, 0.0, 0.0), Pnt::new(0.0, 0.0, 5.0));
        let is_err = MakePipe::new(&spine, &solid).is_err();
        results.push(CaseResult {
            name: "pipe_err_solid_profile",
            ok: is_err,
            detail: format!("err={is_err}"),
            ulps_max: None,
            hausdorff: None,
            vol_rel: None,
            area_rel: None,
        });
    }

    // 5. MakePipeShell
    {
        let prof = make_circle_wire(arc_prof_ax, 1.0);
        let mut ps = MakePipeShell::new(&arc_spine);
        ps.set_mode_frenet(false).unwrap();
        ps.add(prof.as_shape(), false, false).unwrap();
        ps.build().unwrap();
        results.push(check_shape("pipeshell_arc_corr_frenet_shell", &cases["pipeshell_arc_corr_frenet_shell"], ps.shape(), 1e-4, 1e-4, 1e-3));
        match ps.make_solid() {
            Ok(ms_ok) => results.push(check_shape(
                "pipeshell_arc_corr_frenet_solid",
                &cases["pipeshell_arc_corr_frenet_solid"],
                if ms_ok { ps.shape() } else { &empty },
                1e-4,
                1e-4,
                1e-3,
            )),
            Err(e) => results.push(CaseResult { name: "pipeshell_arc_corr_frenet_solid", ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    {
        let prof = make_circle_wire(arc_prof_ax, 1.0);
        let mut ps = MakePipeShell::new(&arc_spine);
        ps.set_mode_frenet(true).unwrap();
        ps.add(prof.as_shape(), false, false).unwrap();
        ps.build().unwrap();
        match ps.make_solid() {
            Ok(ms_ok) => results.push(check_shape(
                "pipeshell_arc_frenet_solid",
                &cases["pipeshell_arc_frenet_solid"],
                if ms_ok { ps.shape() } else { &empty },
                1e-4,
                1e-4,
                1e-3,
            )),
            Err(e) => results.push(CaseResult { name: "pipeshell_arc_frenet_solid", ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    {
        let prof = xz_rect();
        let ax = Ax2::new(
            Pnt::new(0.0, 0.0, 0.0),
            Dir::new(0.0, 1.0, 0.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap();
        let mut ps = MakePipeShell::new(&arc_spine);
        ps.set_mode_fixed(&ax).unwrap();
        ps.add(prof.as_shape(), false, false).unwrap();
        ps.build().unwrap();
        match ps.make_solid() {
            Ok(ms_ok) => results.push(check_shape(
                "pipeshell_arc_fixed_solid",
                &cases["pipeshell_arc_fixed_solid"],
                if ms_ok { ps.shape() } else { &empty },
                1e-4,
                1e-4,
                1e-3,
            )),
            Err(e) => results.push(CaseResult { name: "pipeshell_arc_fixed_solid", ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    {
        let prof = xz_rect();
        let mut ps = MakePipeShell::new(&arc_spine);
        ps.set_mode_binormal(&Dir::new(0.0, 0.0, 1.0).unwrap()).unwrap();
        ps.add(prof.as_shape(), false, false).unwrap();
        ps.build().unwrap();
        match ps.make_solid() {
            Ok(ms_ok) => results.push(check_shape(
                "pipeshell_arc_binormal_solid",
                &cases["pipeshell_arc_binormal_solid"],
                if ms_ok { ps.shape() } else { &empty },
                1e-4,
                1e-4,
                1e-3,
            )),
            Err(e) => results.push(CaseResult { name: "pipeshell_arc_binormal_solid", ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    {
        let spine = make_line_wire(Pnt::new(0.0, 0.0, 0.0), Pnt::new(0.0, 0.0, 10.0));
        let mut ps = MakePipeShell::new(&spine);
        ps.add(make_circle_wire(z_ax(0.0), 2.0).as_shape(), false, false).unwrap();
        ps.add(make_circle_wire(z_ax(10.0), 1.0).as_shape(), false, false).unwrap();
        match ps.build().and_then(|()| ps.make_solid()) {
            Ok(true) => results.push(check_shape("pipeshell_multisec_2circles_solid", &cases["pipeshell_multisec_2circles_solid"], ps.shape(), 1e-3, 1e-3, 1e-2)),
            Ok(false) => results.push(CaseResult { name: "pipeshell_multisec_2circles_solid", ok: false, detail: "make_solid=false".into(), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
            Err(e) => results.push(CaseResult { name: "pipeshell_multisec_2circles_solid", ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    {
        let spine = make_line_wire(Pnt::new(0.0, 0.0, 0.0), Pnt::new(0.0, 0.0, 10.0));
        let mut ps = MakePipeShell::new(&spine);
        ps.add(make_circle_wire(z_ax(0.0), 1.0).as_shape(), false, false).unwrap();
        ps.add(make_circle_wire(z_ax(5.0), 2.0).as_shape(), false, false).unwrap();
        ps.add(make_circle_wire(z_ax(10.0), 0.5).as_shape(), false, false).unwrap();
        match ps.build().and_then(|()| ps.make_solid()) {
            Ok(true) => results.push(check_shape("pipeshell_multisec_3circles_solid", &cases["pipeshell_multisec_3circles_solid"], ps.shape(), 1e-3, 1e-3, 1e-2)),
            Ok(false) => results.push(CaseResult { name: "pipeshell_multisec_3circles_solid", ok: false, detail: "make_solid=false".into(), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
            Err(e) => results.push(CaseResult { name: "pipeshell_multisec_3circles_solid", ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    {
        let spine = make_line_wire(Pnt::new(0.0, 0.0, 0.0), Pnt::new(0.0, 0.0, 8.0));
        let prof = make_circle_wire(z_ax(0.0), 1.0);
        let mut lin = LawLinear::new();
        lin.set(0.0, 1.0, 8.0, 2.0);
        let mut ps = MakePipeShell::new(&spine);
        ps.set_law(prof.as_shape(), LawFunc::Linear(lin), false, false).unwrap();
        match ps.build().and_then(|()| ps.make_solid()) {
            Ok(true) => results.push(check_shape("pipeshell_law_linear_solid", &cases["pipeshell_law_linear_solid"], ps.shape(), 1e-3, 1e-3, 1e-2)),
            Ok(false) => results.push(CaseResult { name: "pipeshell_law_linear_solid", ok: false, detail: "make_solid=false".into(), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
            Err(e) => results.push(CaseResult { name: "pipeshell_law_linear_solid", ok: false, detail: format!("err: {e}"), ulps_max: None, hausdorff: None, vol_rel: None, area_rel: None }),
        }
    }
    {
        let spine = make_line_wire(Pnt::new(0.0, 0.0, 0.0), Pnt::new(0.0, 0.0, 8.0));
        let prof = make_rect_wire(0.0, 1.0, 1.0);
        let mut ps = MakePipeShell::new(&spine);
        ps.add(prof.as_shape(), false, false).unwrap();
        let sim = ps.simulate(5).unwrap();
        let exp = cases["pipeshell_simulate_5"]["nb_sections"].as_u64().unwrap() as usize;
        results.push(CaseResult {
            name: "pipeshell_simulate_5",
            ok: sim.len() == exp,
            detail: format!("len={} exp={exp}", sim.len()),
            ulps_max: None,
            hausdorff: None,
            vol_rel: None,
            area_rel: None,
        });
    }
    {
        let spine = make_line_wire(Pnt::new(0.0, 0.0, 0.0), Pnt::new(0.0, 0.0, 5.0));
        let ps = MakePipeShell::new(&spine);
        results.push(CaseResult {
            name: "pipeshell_err_empty",
            ok: !ps.is_ready(),
            detail: format!("is_ready={}", ps.is_ready()),
            ulps_max: None,
            hausdorff: None,
            vol_rel: None,
            area_rel: None,
        });
    }

    println!("\n=== occt-brepfill vs OCCT 8.0.2 ({} cases) ===", results.len());
    let mut failed = 0usize;
    for r in &results {
        let mark = if r.ok { "PASS" } else { "FAIL" };
        if !r.ok {
            failed += 1;
        }
        let u = r.ulps_max.map(|x| format!("ulps={x}")).unwrap_or_default();
        let h = r.hausdorff.map(|x| format!("haus={x:.2e}")).unwrap_or_default();
        let v = r.vol_rel.map(|x| format!("vol_r={x:.2e}")).unwrap_or_default();
        let a = r.area_rel.map(|x| format!("area_r={x:.2e}")).unwrap_or_default();
        println!("  [{mark}] {:36} {u:12} {h:14} {v:14} {a:14} {}", r.name, r.detail);
    }
    assert_eq!(failed, 0, "{failed} / {} differential cases failed", results.len());
}
