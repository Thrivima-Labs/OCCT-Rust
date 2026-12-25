use occt_gp::{Ax2, Dir, Pnt, XYZ};
use occt_hlr::hlralgo::Projector;
use occt_hlr::hlrbrep::{HlrPolyAlgo, PolyHlrToShape, RawFacePoly, RawPolyEdge, RawPolyShape};
use occt_testkit::{fa, golden};
use serde_json::Value;
use std::collections::HashMap;

fn parse_raw_mesh(c: &Value) -> RawPolyShape {
    let mut faces = Vec::new();
    for (fi, jf) in c["faces"].as_array().unwrap().iter().enumerate() {
        let nodes: Vec<XYZ> = jf["nodes"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| {
                let a = fa::<3>(p);
                XYZ::new(a[0], a[1], a[2])
            })
            .collect();
        let triangles: Vec<[i32; 3]> = jf["tris"]
            .as_array()
            .unwrap()
            .iter()
            .map(|t| {
                let arr = t.as_array().unwrap();
                [
                    arr[0].as_i64().unwrap() as i32,
                    arr[1].as_i64().unwrap() as i32,
                    arr[2].as_i64().unwrap() as i32,
                ]
            })
            .collect();
        let normals: Vec<XYZ> = jf
            .get("normals")
            .and_then(|v| v.as_array())
            .map(|arr| {
                arr.iter()
                    .map(|p| {
                        let a = fa::<3>(p);
                        XYZ::new(a[0], a[1], a[2])
                    })
                    .collect()
            })
            .unwrap_or_default();
        faces.push(RawFacePoly {
            face_id: (fi + 1) as i32,
            reversed: jf["rev"].as_bool().unwrap(),
            planar: jf["planar"].as_bool().unwrap(),
            nodes,
            uv_nodes: Vec::new(),
            normals,
            triangles,
        });
    }
    let mut edges = Vec::new();
    for (ei, je) in c["edges"].as_array().unwrap().iter().enumerate() {
        let f1 = je["f"].as_u64().unwrap() as usize - 1;
        let poly1: Vec<i32> = je["nodes"]
            .as_array()
            .unwrap()
            .iter()
            .map(|n| n.as_i64().unwrap() as i32)
            .collect();
        let (f2, poly2) = if let Some(f2v) = je.get("f2") {
            let p2 = je["nodes2"]
                .as_array()
                .unwrap()
                .iter()
                .map(|n| n.as_i64().unwrap() as i32)
                .collect();
            (Some(f2v.as_u64().unwrap() as usize - 1), p2)
        } else {
            (None, Vec::new())
        };
        edges.push(RawPolyEdge {
            edge_id: (ei + 1) as i32,
            face1_idx: f1,
            poly1,
            face2_idx: f2,
            poly2,
            reg1: je["reg1"].as_bool().unwrap(),
            regn: je["regn"].as_bool().unwrap(),
            degenerated: false,
        });
    }
    RawPolyShape {
        closed: true,
        faces,
        edges,
        free_edges: Vec::new(),
    }
}

fn seg_hausdorff(got: &[[f64; 4]], exp: &[[f64; 4]]) -> f64 {
    if got.is_empty() && exp.is_empty() {
        return 0.0;
    }
    if got.is_empty() || exp.is_empty() {
        return f64::INFINITY;
    }
    let seg_dist = |a: &[f64; 4], b: &[f64; 4]| -> f64 {
        let d1 = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt()
            + ((a[2] - b[2]).powi(2) + (a[3] - b[3]).powi(2)).sqrt();
        let d2 = ((a[0] - b[2]).powi(2) + (a[1] - b[3]).powi(2)).sqrt()
            + ((a[2] - b[0]).powi(2) + (a[3] - b[1]).powi(2)).sqrt();
        d1.min(d2) * 0.5
    };
    let mut max_d = 0.0_f64;
    for a in got {
        let m = exp.iter().map(|b| seg_dist(a, b)).fold(f64::INFINITY, f64::min);
        if m > max_d {
            max_d = m;
        }
    }
    for b in exp {
        let m = got.iter().map(|a| seg_dist(a, b)).fold(f64::INFINITY, f64::min);
        if m > max_d {
            max_d = m;
        }
    }
    max_d
}

fn make_proj(view: &str) -> Projector {
    match view {
        "front" => Projector::from_ax2(&Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, -1.0, 0.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap()),
        "top" => Projector::from_ax2(&Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap()),
        "iso" => Projector::from_ax2(&Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 1.0, 1.0).unwrap())),
        "oblique" => Projector::from_ax2(&Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.3, -2.1, 0.7).unwrap())),
        "persp_iso" => Projector::from_ax2_perspective(&Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 1.0, 1.0).unwrap()), 100.0),
        other => panic!("unknown view {other}"),
    }
}

#[test]
fn hlr_poly_differential_raw_mesh() {
    let g = golden("hlr_poly");
    let cases = &g;

    let mut meshes: HashMap<String, RawPolyShape> = HashMap::new();
    for c in cases {
        if c["kind"].as_str().unwrap() == "mesh" {
            let sname = c["shape"].as_str().unwrap().to_string();
            meshes.insert(sname, parse_raw_mesh(c));
        }
    }

    let mut total = 0usize;
    let mut exact_cnt = 0usize;
    let mut max_hd = 0.0_f64;

    for c in cases {
        if c["kind"].as_str().unwrap() != "proj" {
            continue;
        }
        let sname = c["shape"].as_str().unwrap();
        let vname = c["view"].as_str().unwrap();
        let raw = meshes.get(sname).unwrap().clone();

        let mut algo = HlrPolyAlgo::new();
        algo.set_projector(make_proj(vname));
        algo.load_raw(raw);
        algo.update();

        let mut h2s = PolyHlrToShape::new();
        h2s.update(&mut algo);

        let buckets = [
            ("v", h2s.v_compound()),
            ("h", h2s.h_compound()),
            ("rg1_v", h2s.rg1_line_v_compound()),
            ("rg1_h", h2s.rg1_line_h_compound()),
            ("rgn_v", h2s.rgn_line_v_compound()),
            ("rgn_h", h2s.rgn_line_h_compound()),
            ("out_v", h2s.out_line_v_compound()),
            ("out_h", h2s.out_line_h_compound()),
        ];

        let mut cnt_ok = true;
        let mut worst_b = 0.0_f64;
        for (bname, edges) in &buckets {
            let exp_cnt = c["counts"][*bname].as_u64().unwrap() as usize;
            if edges.len() != exp_cnt {
                cnt_ok = false;
            }
            let got_segs: Vec<[f64; 4]> = edges
                .iter()
                .map(|e| [e.p_start.x(), e.p_start.y(), e.p_end.x(), e.p_end.y()])
                .collect();
            let exp_segs: Vec<[f64; 4]> = c["buckets"][*bname]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| {
                    let a = fa::<4>(v);
                    [a[0], a[1], a[2], a[3]]
                })
                .collect();
            let hd = seg_hausdorff(&got_segs, &exp_segs);
            if hd.is_finite() && hd > worst_b {
                worst_b = hd;
            }
            if !got_segs.is_empty() && !exp_segs.is_empty() && hd > max_hd {
                max_hd = hd;
            }
        }
        total += 1;
        if cnt_ok {
            exact_cnt += 1;
        }
        let got_summary: Vec<(&str, usize)> = buckets.iter().map(|(n, e)| (*n, e.len())).filter(|x| x.1 > 0).collect();
        let exp_summary: Vec<(&str, u64)> = buckets
            .iter()
            .map(|(n, _)| (*n, c["counts"][*n].as_u64().unwrap()))
            .filter(|x| x.1 > 0)
            .collect();
        println!(
            "poly {:8} {:9}: ok={} max_hd={:.3e} got={:?} exp={:?}",
            sname, vname, cnt_ok, worst_b, got_summary, exp_summary
        );
    }
    println!("poly bucket count exact match: {exact_cnt}/{total}, max Hausdorff (non-empty)={max_hd:.3e}");
    assert!(exact_cnt >= 13, "expected strong poly match, got {exact_cnt}/{total}");
}

#[test]
fn hlr_poly_end_to_end_occt_mesh() {
    let b = occt_prim::api::MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().as_shape().clone();
    let mut algo = HlrPolyAlgo::new();
    algo.set_projector(make_proj("iso"));
    algo.load(b);
    algo.update();
    let mut h2s = PolyHlrToShape::new();
    h2s.update(&mut algo);
    let v = h2s.v_compound();
    let h = h2s.h_compound();
    println!("occt-mesh box iso: v={} h={}", v.len(), h.len());
    assert_eq!(v.len(), 9);
    assert_eq!(h.len(), 3);
}

/// The top of an extruded box is its bottom moved: the same body, and still another face.
#[test]
fn an_extrusion_keeps_its_top() {
    let plane = occt_geom::Plane::from_pnt_dir(occt_gp::Pnt::new(0.0, 0.0, 0.0), occt_gp::Dir::DZ);
    let plane = std::sync::Arc::new(occt_geom::Surface::Plane(plane));
    let base = occt_brepbuilder::MakeFace::surface_bounds(&plane, 0.0, 10.0, 0.0, 20.0, 1e-7).unwrap();
    let base = base.face_result().unwrap().as_shape().clone();
    let up = occt_gp::Vec3::new(0.0, 0.0, 30.0);
    let mut algo = HlrPolyAlgo::new();
    algo.set_projector(make_proj("iso"));
    algo.load(occt_prim::prism::MakePrism::new(&base, &up, false, true).unwrap().shape.clone());
    algo.update();
    let mut h2s = PolyHlrToShape::new();
    h2s.update(&mut algo);
    assert_eq!((h2s.v_compound().len(), h2s.h_compound().len()), (9, 3));
}
