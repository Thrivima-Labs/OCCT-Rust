// Copyright (c) 1999-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 ModelingAlgorithms/TKMesh.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::BTreeMap;

use occt_brepadaptor::BRepAdaptorSurface;
use occt_gp::Pnt;
use occt_mesh::{normal, IncrementalMesh, Parameters, Triangulation};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_testkit::{f, fa, golden, Agreement};
use occt_topo::brep_tools;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Face, Shape};

fn load_shape(c: &serde_json::Value) -> Shape {
    let name = c["name"].as_str().unwrap();
    match name {
        "box_0.1_0.5" | "box_rel_0.05" => return MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().as_shape().clone(),
        "cyl_full_0.2_0.5" | "cyl_full_0.05_0.2" => return MakeOneAxis::cylinder(5.0, 10.0).solid().unwrap().as_shape().clone(),
        "cyl_part_0.2_0.5" => return MakeOneAxis::cylinder_angle(5.0, 10.0, std::f64::consts::PI * 1.25).unwrap().solid().unwrap().as_shape().clone(),
        "cone_frustum_0.2_0.5" => return MakeOneAxis::cone(5.0, 2.0, 10.0).unwrap().solid().unwrap().as_shape().clone(),
        "cone_apex_0.2_0.5" => return MakeOneAxis::cone(5.0, 0.0, 10.0).unwrap().solid().unwrap().as_shape().clone(),
        "cone_part_0.2_0.5" => return MakeOneAxis::cone_angle(5.0, 2.0, 10.0, std::f64::consts::PI).unwrap().solid().unwrap().as_shape().clone(),
        "sphere_full_0.3_0.6" | "sphere_full_0.1_0.4" => return MakeOneAxis::sphere(5.0).solid().unwrap().as_shape().clone(),
        "sphere_part_0.3_0.6" => return MakeOneAxis::sphere_lat_angle(5.0, -0.4, 0.8, std::f64::consts::PI * 1.1).unwrap().solid().unwrap().as_shape().clone(),
        "torus_full_0.4_0.8" => return MakeOneAxis::torus(10.0, 3.0).solid().unwrap().as_shape().clone(),
        "torus_part_0.4_0.8" => return MakeOneAxis::torus_lat(10.0, 3.0, -std::f64::consts::PI * 0.5, std::f64::consts::PI * 0.5, Some(std::f64::consts::PI)).unwrap().solid().unwrap().as_shape().clone(),
        "null_shape" => return Shape::default(),
        _ => {}
    }
    let brep = c.get("brep").and_then(|v| v.as_str()).unwrap_or_else(|| panic!("missing brep for {name}"));
    brep_tools::read(brep).unwrap_or_else(|e| panic!("brep read failed for {name}: {e}")).shape
}

fn find_matching_face_idx(
    port_faces: &[(Face, Option<Triangulation>)],
    target_face: &Face,
) -> Option<usize> {
    let taddr = target_face.as_shape().tshape_addr();
    port_faces
        .iter()
        .position(|(pf, _)| pf.as_shape().tshape_addr() == taddr)
}

fn check_valid_mesh(name: &str, tri: &Triangulation) {
    assert!(tri.nb_nodes() >= 3, "{name}: <3 nodes");
    assert!(tri.nb_triangles() >= 1, "{name}: <1 tri");
    assert!(tri.has_uv_nodes(), "{name}: missing UV nodes");
    for (ti, t) in tri.triangles.iter().enumerate() {
        for &ni in t {
            assert!(
                ni >= 1 && ni <= tri.nb_nodes(),
                "{name}: tri {ti} out-of-range node {ni} (nb={})",
                tri.nb_nodes()
            );
        }
        assert!(
            t[0] != t[1] && t[1] != t[2] && t[2] != t[0],
            "{name}: degenerate tri {ti}: {t:?}"
        );
    }
}

#[test]
fn test_mesh_shapes_vs_occt() {
    let mut agr_nodes = Agreement::default();
    let mut agr_uvs = Agreement::default();
    let mut agr_normals = Agreement::default();
    let mut shape_count = 0usize;
    let mut face_count = 0usize;
    let mut exact_tri_faces = 0usize;
    let mut exact_node_faces = 0usize;
    let mut total_occt_nodes = 0usize;
    let mut total_port_nodes = 0usize;
    let mut total_occt_tris = 0usize;
    let mut total_port_tris = 0usize;

    for c in golden("mesh_shapes") {
        let name = c["name"].as_str().unwrap();
        let lin_defl = f(&c["lin_defl"]);
        let ang_defl = f(&c["ang_defl"]);
        let relative = c["relative"].as_bool().unwrap();
        let exp_status = c["status"].as_i64().unwrap() as i32;

        let shape = load_shape(&c);
        let params = Parameters {
            deflection: lin_defl,
            angle: ang_defl,
            relative,
            in_parallel: false,
            ..Parameters::default()
        };
        let mesher = IncrementalMesh::with_parameters(&shape, params.clone());
        let res = mesher.result();

        assert_eq!(res.status, exp_status, "{name}: status mismatch (got {} exp {})", res.status, exp_status);
        shape_count += 1;

        let orig_faces: Vec<Face> = Explorer::new(&shape, ShapeEnum::Face, ShapeEnum::Shape)
            .map(|s| Face::from_shape_unchecked(s.clone()))
            .collect();
        let exp_faces = c["faces"].as_array().unwrap();
        assert_eq!(orig_faces.len(), exp_faces.len(), "{name}: face count mismatch");

        // Build edge-sharing map to check watertightness (every interior edge has 2 coincident tris,
        // and boundary edges match face edge polygons).
        for (fi, (orig_face, ef)) in orig_faces.iter().zip(exp_faces.iter()).enumerate() {
            face_count += 1;
            let Some(p_idx) = find_matching_face_idx(&res.faces, orig_face) else {
                eprintln!("MISSING FACE {name}[{fi}] ({})", ef["surf"].as_str().unwrap());
                continue;
            };
            let exp_null = ef["null"].as_bool().unwrap();
            let Some(tri_owned) = res.triangulation_for_face(orig_face) else {
                if !exp_null {
                    eprintln!("NULL DIFF {name}[{fi}] ({}): port_null=true exp_null=false", ef["surf"].as_str().unwrap());
                }
                continue;
            };
            if exp_null {
                eprintln!("NULL DIFF {name}[{fi}] ({}): port_null=false exp_null=true", ef["surf"].as_str().unwrap());
                continue;
            }
            let tri = &tri_owned;

            check_valid_mesh(&format!("{name}[{fi}]"), tri);

            let exp_nn = ef["nb_nodes"].as_u64().unwrap() as usize;
            let exp_nt = ef["nb_tris"].as_u64().unwrap() as usize;
            total_occt_nodes += exp_nn;
            total_port_nodes += tri.nb_nodes();
            total_occt_tris += exp_nt;
            total_port_tris += tri.nb_triangles();

            if tri.nb_nodes() == exp_nn {
                exact_node_faces += 1;
            }
            if tri.nb_triangles() == exp_nt {
                exact_tri_faces += 1;
            }

            // Compare sorted node 3D & UV clouds when counts match (or nearest-node distance otherwise)
            let exp_nodes: Vec<Pnt> = ef["nodes"]
                .as_array()
                .unwrap()
                .iter()
                .map(|p| {
                    let a: [f64; 3] = fa(p);
                    Pnt::new(a[0], a[1], a[2])
                })
                .collect();
            let exp_uvs: Vec<[f64; 2]> = ef["uvs"]
                .as_array()
                .unwrap()
                .iter()
                .map(fa)
                .collect();

            if tri.nb_nodes() == exp_nn {
                // Match each port node to its exact nearest OCCT node (handles symmetric ties flipped by 1 ulp)
                let mut used = vec![false; exp_nn];
                for (gi, gp) in tri.nodes.iter().enumerate() {
                    let mut best = 0usize;
                    let mut best_d = f64::MAX;
                    for (ei, ep) in exp_nodes.iter().enumerate() {
                        if used[ei] { continue; }
                        let d = gp.square_distance(ep);
                        if d < best_d {
                            best_d = d;
                            best = ei;
                        }
                    }
                    used[best] = true;
                    let ep = &exp_nodes[best];
                    agr_nodes.check_all(name, &[gp.x(), gp.y(), gp.z()], &[ep.x(), ep.y(), ep.z()]);
                    let guv = &tri.uv_nodes[gi];
                    let euv = &exp_uvs[best];
                    agr_uvs.check_all(name, &[guv.x(), guv.y()], euv);
                }
            } else {
                eprintln!(
                    "COUNT DIFF {name}[{fi}] ({}): nodes port={} occt={}, tris port={} occt={}",
                    ef["surf"].as_str().unwrap(),
                    tri.nb_nodes(),
                    exp_nn,
                    tri.nb_triangles(),
                    exp_nt
                );
                if name == "sphere_part_0.3_0.6" && fi == 3 {
                    eprintln!("  PORT uvs: {:?}", tri.uv_nodes.iter().map(|p| (p.x(), p.y())).collect::<Vec<_>>());
                    eprintln!("  OCCT uvs: {:?}", exp_uvs);
                }
            }

            // Check normals at the exact OCCT UV nodes using our GeomTool::Normal
            if let Some(exp_norms) = ef.get("normals").and_then(|v| v.as_array()) {
                let mut oriented = orig_face.clone();
                if ef["ori"].as_i64().unwrap() == 1 {
                    oriented = Face::from_shape_unchecked(
                        oriented.as_shape().oriented(Orientation::Reversed),
                    );
                }
                let adapt = BRepAdaptorSurface::new(&oriented, false).unwrap();
                for (ni, en_val) in exp_norms.iter().enumerate() {
                    if en_val.is_null() {
                        continue;
                    }
                    let uv = exp_uvs[ni];
                    let got = normal(&adapt, uv[0], uv[1]).unwrap_or_else(|| {
                        panic!("{name}[{fi}]: missing normal at node {ni} uv={uv:?}")
                    });
                    let en: [f64; 3] = fa(en_val);
                    agr_normals.check_all(name, &[got.1.x(), got.1.y(), got.1.z()], &en);
                }
            }

            // Check edge polygon node indices are valid 1..=nb_nodes
            for (_, polys) in &res.edge_polys_by_face[p_idx] {
                for poly in polys {
                    for &nid in &poly.nodes {
                        assert!(
                            nid >= 1 && nid <= tri.nb_nodes(),
                            "{name}[{fi}]: edge poly node {nid} out of range {}",
                            tri.nb_nodes()
                        );
                    }
                }
            }
        }

        // Check watertight edge matching on closed solids (box, wedge, cyl, cone, sphere, torus, prism)
        if !name.starts_with("bezier")
            && !name.starts_with("bspline")
            && !name.starts_with("holed")
            && !name.starts_with("revol")
            && name != "null_shape"
        {
            type QPt = (i64, i64, i64);
            let q = |p: &Pnt| -> QPt {
                (
                    (p.x() * 1e6).round() as i64,
                    (p.y() * 1e6).round() as i64,
                    (p.z() * 1e6).round() as i64,
                )
            };
            let mut edge_counts: BTreeMap<(QPt, QPt), usize> = BTreeMap::new();
            for orig_face in &orig_faces {
                let Some(tri) = res.triangulation_for_face(orig_face) else { continue };
                for &[a, b, c] in &tri.triangles {
                    for (u, v) in [(a, b), (b, c), (c, a)] {
                        let pu = q(&tri.nodes[u - 1]);
                        let pv = q(&tri.nodes[v - 1]);
                        if pu == pv {
                            continue;
                        }
                        let key = if pu < pv { (pu, pv) } else { (pv, pu) };
                        *edge_counts.entry(key).or_insert(0) += 1;
                    }
                }
            }
            let open_edges = edge_counts.values().filter(|&&cnt| cnt != 2).count();
            if open_edges > 0 {
                eprintln!("WATERTIGHT NOTE {name}: {open_edges}/{} non-manifold/open quantized edges", edge_counts.len());
            }
        }
    }

    println!(
        "mesh_shapes: {shape_count} shapes, {face_count} faces | node_count_exact={exact_node_faces}/{face_count} ({total_port_nodes} vs {total_occt_nodes}) | tri_count_exact={exact_tri_faces}/{face_count} ({total_port_tris} vs {total_occt_tris})"
    );
    println!(
        "  nodes:   {}/{} exact, max_ulps={}, max_abs={:.3e}, worst={}",
        agr_nodes.exact, agr_nodes.compared, agr_nodes.max_ulps, agr_nodes.max_abs, agr_nodes.worst
    );
    println!(
        "  uvs:     {}/{} exact, max_ulps={}, max_abs={:.3e}, worst={}",
        agr_uvs.exact, agr_uvs.compared, agr_uvs.max_ulps, agr_uvs.max_abs, agr_uvs.worst
    );
    println!(
        "  normals: {}/{} exact, max_ulps={}, max_abs={:.3e}, worst={}",
        agr_normals.exact, agr_normals.compared, agr_normals.max_ulps, agr_normals.max_abs, agr_normals.worst
    );
    assert_eq!(exact_node_faces, face_count, "expected 65/65 exact node counts");
    assert_eq!(exact_tri_faces, face_count, "expected 65/65 exact triangle counts");
    agr_normals.assert_within("mesh_shapes_normals", 0);
    agr_nodes.assert_within("mesh_shapes_nodes", 14);
    agr_uvs.assert_within("mesh_shapes_uvs", 4);
    assert!(shape_count > 0);
}
