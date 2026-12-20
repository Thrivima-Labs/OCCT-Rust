// Copyright (c) 1999-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 ModelingAlgorithms/TKMesh.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::BTreeSet;

use occt_brepadaptor::BRepAdaptorSurface;
use occt_brepbuilder::make_face::MakeFace;
use occt_geom::{
    ConicalSurface, CylindricalSurface, Plane, SphericalSurface, Surface, ToroidalSurface,
};
use occt_gp::{precision, Ax3, Dir, Pnt, Pnt2d, XY};
use occt_mesh::{
    int_lin_lin, int_seg_seg, normal, square_deflection_of_segment, CircleTool, Classifier,
    DegreeOfFreedom, Delaun, IntFlag, MeshVertex,
};
use occt_testkit::{f, fa, golden, Agreement};
use occt_topo::top_abs::{Orientation, State};

fn parse_flag(s: &str) -> IntFlag {
    match s {
        "NoIntersection" => IntFlag::NoIntersection,
        "Cross" => IntFlag::Cross,
        "EndPointTouch" => IntFlag::EndPointTouch,
        "PointOnSegment" => IntFlag::PointOnSegment,
        "Glued" => IntFlag::Glued,
        "Same" => IntFlag::Same,
        other => panic!("unknown flag: {other}"),
    }
}

#[test]
fn test_int_lin_lin() {
    let mut agr = Agreement::default();
    let mut flags_ok = 0usize;
    for c in golden("mesh_tools") {
        if c["op"] != "int_lin_lin" {
            continue;
        }
        let inp: [f64; 8] = fa(&c["in"]);
        let (flag, ip, params) = int_lin_lin(
            &XY::new(inp[0], inp[1]),
            &XY::new(inp[2], inp[3]),
            &XY::new(inp[4], inp[5]),
            &XY::new(inp[6], inp[7]),
        );
        let exp = parse_flag(c["flag"].as_str().unwrap());
        assert_eq!(flag, exp, "int_lin_lin flag mismatch: {c}");
        flags_ok += 1;
        if flag == IntFlag::Cross {
            let exp_out: [f64; 4] = fa(&c["out"]);
            agr.check_all("int_lin_lin", &[ip.x(), ip.y(), params[0], params[1]], &exp_out);
        }
    }
    assert!(flags_ok > 0);
    println!("int_lin_lin flags={flags_ok}");
    agr.assert_within("int_lin_lin", 0);
}

#[test]
fn test_int_seg_seg() {
    let mut agr = Agreement::default();
    let mut flags_ok = 0usize;
    for c in golden("mesh_tools") {
        if c["op"] != "int_seg_seg" {
            continue;
        }
        let inp: [f64; 8] = fa(&c["in"]);
        let touch = c["touch"].as_bool().unwrap();
        let onseg = c["onseg"].as_bool().unwrap();
        let (flag, ip) = int_seg_seg(
            &XY::new(inp[0], inp[1]),
            &XY::new(inp[2], inp[3]),
            &XY::new(inp[4], inp[5]),
            &XY::new(inp[6], inp[7]),
            touch,
            onseg,
        );
        let exp = parse_flag(c["flag"].as_str().unwrap());
        assert_eq!(flag, exp, "int_seg_seg flag mismatch: {c}");
        flags_ok += 1;
        if flag == IntFlag::Cross || flag == IntFlag::PointOnSegment {
            let exp_out: [f64; 2] = fa(&c["out"]);
            agr.check_all("int_seg_seg", &[ip.x(), ip.y()], &exp_out);
        }
    }
    assert!(flags_ok > 0);
    println!("int_seg_seg flags={flags_ok}");
    agr.assert_within("int_seg_seg", 0);
}

#[test]
fn test_sq_defl() {
    let mut agr = Agreement::default();
    for c in golden("mesh_tools") {
        if c["op"] != "sq_defl" {
            continue;
        }
        let inp: [f64; 9] = fa(&c["in"]);
        let d = square_deflection_of_segment(
            &Pnt::new(inp[0], inp[1], inp[2]),
            &Pnt::new(inp[3], inp[4], inp[5]),
            &Pnt::new(inp[6], inp[7], inp[8]),
        );
        agr.check(|| "sq_defl".to_string(), d, f(&c["out"]));
    }
    agr.assert_within("sq_defl", 0);
}

#[test]
fn test_make_circle() {
    let mut agr = Agreement::default();
    let mut ok_count = 0usize;
    for c in golden("mesh_tools") {
        if c["op"] != "make_circle" {
            continue;
        }
        let inp: [f64; 6] = fa(&c["in"]);
        let res = CircleTool::make_circle(
            &XY::new(inp[0], inp[1]),
            &XY::new(inp[2], inp[3]),
            &XY::new(inp[4], inp[5]),
        );
        let exp_ok = c["ok"].as_bool().unwrap();
        assert_eq!(res.is_some(), exp_ok, "make_circle ok mismatch: {c}");
        ok_count += 1;
        if let Some((loc, r)) = res {
            let exp_out: [f64; 3] = fa(&c["out"]);
            agr.check_all("make_circle", &[loc.x(), loc.y(), r], &exp_out);
        }
    }
    assert!(ok_count > 0);
    println!("make_circle cases={ok_count}");
    agr.assert_within("make_circle", 0);
}

#[test]
fn test_normals() {
    let ax3 = Ax3::from_pnt_dir(Pnt::new(1.0, -2.0, 3.0), Dir::new(0.2, -0.3, 1.0).unwrap());
    let mut agr = Agreement::default();
    let mut status_ok = 0usize;

    for c in golden("mesh_tools") {
        if c["op"] != "normal" {
            continue;
        }
        let kind = c["surf"].as_str().unwrap();
        let rev = c["rev"].as_bool().unwrap();
        let uv: [f64; 2] = fa(&c["uv"]);
        let surf = std::sync::Arc::new(match kind {
            "plane" => Surface::Plane(Plane::new(ax3)),
            "cyl" => Surface::Cylinder(CylindricalSurface::new(ax3, 2.5).unwrap()),
            "cone" => Surface::Cone(ConicalSurface::new(ax3, 0.4, 1.5).unwrap()),
            "sphere" => Surface::Sphere(SphericalSurface::new(ax3, 3.0).unwrap()),
            "torus" => Surface::Torus(ToroidalSurface::new(ax3, 4.0, 1.2).unwrap()),
            other => panic!("unknown surf: {other}"),
        });
        let mut face = MakeFace::surface(&surf, precision::confusion())
            .unwrap()
            .face_result()
            .unwrap()
            .clone();
        if rev {
            face = occt_topo::topods::Face::from_shape_unchecked(
                face.as_shape().oriented(Orientation::Reversed),
            );
        }
        let adaptor = BRepAdaptorSurface::new(&face, false).unwrap();
        let res = normal(&adaptor, uv[0], uv[1]);
        let exp_ok = c["ok"].as_bool().unwrap();
        assert_eq!(res.is_some(), exp_ok, "normal ok mismatch: {c}");
        status_ok += 1;
        if let Some((p, n)) = res {
            let ep: [f64; 3] = fa(&c["p"]);
            let en: [f64; 3] = fa(&c["n"]);
            agr.check_all("normal_p", &[p.x(), p.y(), p.z()], &ep);
            agr.check_all("normal_n", &[n.x(), n.y(), n.z()], &en);
        }
    }
    assert!(status_ok > 0);
    println!("normal cases={status_ok}");
    agr.assert_within("normal", 0);
}

#[test]
fn test_classifier() {
    let mut total = 0usize;
    for c in golden("mesh_tools") {
        if c["op"] != "classifier" {
            continue;
        }
        let tol: [f64; 2] = fa(&c["tol"]);
        let ru: [f64; 2] = fa(&c["ru"]);
        let rv: [f64; 2] = fa(&c["rv"]);
        let mut cls = Classifier::new();
        for w in c["wires"].as_array().unwrap() {
            let pts: Vec<Pnt2d> = w
                .as_array()
                .unwrap()
                .iter()
                .map(|p| {
                    let xy: [f64; 2] = fa(p);
                    Pnt2d::new(xy[0], xy[1])
                })
                .collect();
            cls.register_wire(&pts, (tol[0], tol[1]), (ru[0], ru[1]), (rv[0], rv[1]));
        }
        let queries = c["queries"].as_array().unwrap();
        let states = c["states"].as_array().unwrap();
        for (q, s) in queries.iter().zip(states.iter()) {
            let xy: [f64; 2] = fa(q);
            let got = cls.perform(&Pnt2d::new(xy[0], xy[1]));
            let got_code = match got {
                State::In => 0,
                State::Out => 1,
                State::On => 2,
                State::Unknown => 3,
            };
            assert_eq!(got_code, s.as_i64().unwrap(), "classifier mismatch for {} at {:?}", c["name"], xy);
            total += 1;
        }
    }
    println!("classifier queries={total} exact match");
    assert!(total > 0);
}

#[test]
fn test_delaun_2d() {
    let mut cases = 0usize;
    let mut total_tris = 0usize;
    for c in golden("mesh_tools") {
        if c["op"] != "delaun2d" {
            continue;
        }
        let pts: Vec<MeshVertex> = c["pts"]
            .as_array()
            .unwrap()
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let xy: [f64; 2] = fa(p);
                MeshVertex::new(XY::new(xy[0], xy[1]), i as i32, DegreeOfFreedom::Free)
            })
            .collect();
        let d = Delaun::from_vertices(&pts);
        let got_tris: BTreeSet<[usize; 3]> = d
            .mesh_data
            .elements_of_domain()
            .iter()
            .map(|&tid| {
                let e = d.mesh_data.get_element(tid);
                d.mesh_data.element_nodes(e)
            })
            .collect();
        let exp_tris: BTreeSet<[usize; 3]> = c["tris"]
            .as_array()
            .unwrap()
            .iter()
            .map(|t| {
                let a = t.as_array().unwrap();
                [
                    a[0].as_u64().unwrap() as usize,
                    a[1].as_u64().unwrap() as usize,
                    a[2].as_u64().unwrap() as usize,
                ]
            })
            .collect();
        assert_eq!(
            got_tris.len(),
            exp_tris.len(),
            "delaun2d tri count mismatch for {}",
            c["name"]
        );
        // Check exact set (canonicalized by cyclic rotation)
        let canon = |t: [usize; 3]| -> [usize; 3] {
            let m = t[0].min(t[1]).min(t[2]);
            if t[0] == m {
                t
            } else if t[1] == m {
                [t[1], t[2], t[0]]
            } else {
                [t[2], t[0], t[1]]
            }
        };
        let gc: BTreeSet<_> = got_tris.iter().copied().map(canon).collect();
        let ec: BTreeSet<_> = exp_tris.iter().copied().map(canon).collect();
        assert_eq!(gc, ec, "delaun2d triangles mismatch for {}", c["name"]);
        cases += 1;
        total_tris += got_tris.len();
    }
    println!("delaun2d cases={cases} tris={total_tris} exact match");
    assert!(cases > 0);
}
