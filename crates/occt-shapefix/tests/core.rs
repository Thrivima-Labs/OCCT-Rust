//! Differential tests for ShapeFix core against `goldens/shapefix_core.json`.

use occt_gp::precision;
use occt_shapeanalysis::shape_analysis::ShapeAnalysisEdge;
use occt_shapeanalysis::shape_extend::WireData;
use occt_shapefix::{
    encode_regularity, least_edge_size, ShapeFixEdge, ShapeFixEdgeConnect, ShapeFixEdgeProjAux,
    ShapeFixRoot, ShapeFixShapeTolerance, ShapeFixWireSegment, ShapeFixWireVertex,
};
use occt_testkit::{f, golden, Agreement};
use occt_topo::brep::tool as bt;
use occt_topo::brep_tools;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::{Edge, Face, Orientation, Shape, ShapeEnum, Vertex, Wire};

fn fv(v: &serde_json::Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(f).collect()
}

fn collect_tols(s: &Shape, st: ShapeEnum) -> Vec<f64> {
    let mut out = Vec::new();
    let mut ex = Explorer::find(s, st);
    while ex.more() {
        match st {
            ShapeEnum::Vertex => {
                if let Ok(v) = Vertex::try_from(ex.current().clone()) {
                    out.push(bt::tolerance_vertex(&v));
                }
            }
            ShapeEnum::Edge => {
                if let Ok(e) = Edge::try_from(ex.current().clone()) {
                    out.push(bt::tolerance_edge(&e));
                }
            }
            ShapeEnum::Face => {
                if let Ok(fc) = Face::try_from(ex.current().clone()) {
                    out.push(bt::tolerance_face(&fc));
                }
            }
            _ => {}
        }
        ex.next();
    }
    out
}

fn map_shape_enum(v: i64) -> ShapeEnum {
    match v {
        0 => ShapeEnum::Compound,
        1 => ShapeEnum::CompSolid,
        2 => ShapeEnum::Solid,
        3 => ShapeEnum::Shell,
        4 => ShapeEnum::Face,
        5 => ShapeEnum::Wire,
        6 => ShapeEnum::Edge,
        7 => ShapeEnum::Vertex,
        _ => ShapeEnum::Shape,
    }
}

#[test]
fn root() {
    let mut agr = Agreement::default();
    for c in golden("shapefix_core") {
        if c["op"] != "root" {
            continue;
        }
        let inp = fv(&c["in"]);
        let exp = fv(&c["out"]);
        let mut r = ShapeFixRoot::new();
        r.set_min_tolerance(inp[1]);
        r.set_max_tolerance(inp[2]);
        r.set_precision(inp[0]);
        let lim = r.limit_tolerance(inp[3]);
        let nf = ShapeFixRoot::need_fix(inp[4] as i32, inp[5] != 0.0);
        let got = [
            r.precision(),
            r.min_tolerance(),
            r.max_tolerance(),
            lim,
            if nf { 1.0 } else { 0.0 },
        ];
        agr.check_all("root", &got, &exp);
    }
    agr.assert_within("root", 0);
}

#[test]
fn shape_tolerance() {
    let mut agr = Agreement::default();
    for c in golden("shapefix_core") {
        if c["op"] != "shape_tol" {
            continue;
        }
        let s = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
        let kind = c["kind"].as_i64().unwrap();
        let a = f(&c["a"]);
        let b = f(&c["b"]);
        let st = map_shape_enum(c["st"].as_i64().unwrap());
        let sfst = ShapeFixShapeTolerance::new();
        let ret = if kind == 0 {
            sfst.limit_tolerance(&s, a, b, st)
        } else {
            sfst.set_tolerance(&s, a, st);
            false
        };
        let exp_ret = c["ret"].as_i64().unwrap() != 0;
        assert_eq!(ret, exp_ret, "ret mismatch on {c}");

        for (key, sty) in [
            ("tv", ShapeEnum::Vertex),
            ("te", ShapeEnum::Edge),
            ("tf", ShapeEnum::Face),
        ] {
            let t = collect_tols(&s, sty);
            let sum: f64 = t.iter().copied().sum();
            let got = [t.len() as f64, *t.first().unwrap(), *t.last().unwrap(), sum];
            agr.check_all(key, &got, &fv(&c[key]));
        }
    }
    agr.assert_within("shape_tol", 0);
}

#[test]
fn least_edge_size_test() {
    let mut agr = Agreement::default();
    for c in golden("shapefix_core") {
        if c["op"] != "least_edge_size" {
            continue;
        }
        let s = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
        let got = least_edge_size(&s);
        agr.check(|| "least_edge_size".to_string(), got, f(&c["out"]));
    }
    agr.assert_within("least_edge_size", 0);
}

#[test]
fn wire_segment_test() {
    let mut agr = Agreement::default();
    let b = occt_topo::Builder;
    let v1 = b.make_vertex(&occt_gp::Pnt::new(0.0, 0.0, 0.0), precision::confusion());
    let v2 = b.make_vertex(&occt_gp::Pnt::new(1.0, 0.0, 0.0), precision::confusion());
    let v3 = b.make_vertex(&occt_gp::Pnt::new(1.0, 1.0, 0.0), precision::confusion());
    let e1 = b.make_edge_empty();
    let e2 = b.make_edge_empty();
    let e3 = b.make_edge_empty();
    let _ = b.add(e1.as_shape(), v1.as_shape());
    let mut v2r = v2.clone();
    v2r.set_orientation(Orientation::Reversed);
    let _ = b.add(e1.as_shape(), v2r.as_shape());
    let _ = b.add(e2.as_shape(), v2.as_shape());
    let mut v3r = v3.clone();
    v3r.set_orientation(Orientation::Reversed);
    let _ = b.add(e2.as_shape(), v3r.as_shape());
    let _ = b.add(e3.as_shape(), v3.as_shape());
    let mut v1r = v1.clone();
    v1r.set_orientation(Orientation::Reversed);
    let _ = b.add(e3.as_shape(), v1r.as_shape());
    let mut wd = WireData::new();
    wd.add_edge(&e1, 0);
    wd.add_edge(&e2, 0);
    wd.add_edge(&e3, 0);
    let mut seg = ShapeFixWireSegment::from_wire_data(&wd, Orientation::Forward);
    assert_eq!(seg.nb_edges(), 3);
    assert!(seg.is_closed());

    for c in golden("shapefix_core") {
        if c["op"] != "wire_segment" {
            continue;
        }
        let inp = fv(&c["in"]);
        let exp = fv(&c["out"]);
        let idx = inp[0] as i32;
        let (iun, iux, ivn, ivx) = (inp[1] as i32, inp[2] as i32, inp[3] as i32, inp[4] as i32);
        let (du, dumax, dvmin, dvmax) = (inp[5] as i32, inp[6] as i32, inp[7] as i32, inp[8] as i32);
        seg.set_patch_index(idx, iun, iux, ivn, ivx);
        seg.define_iu_min(idx, iun + du);
        seg.define_iu_max(idx, iux - dumax);
        seg.define_iv_min(idx, ivn + dvmin);
        seg.define_iv_max(idx, ivx - dvmax);
        let (r1, r2, r3, r4) = seg.get_patch_index(idx);
        let ok = seg.check_patch_index(idx);
        let got = [
            r1 as f64,
            r2 as f64,
            r3 as f64,
            r4 as f64,
            if ok { 1.0 } else { 0.0 },
        ];
        agr.check_all("wire_segment", &got, &exp);
    }
    agr.assert_within("wire_segment", 0);
}

#[test]
fn wire_vertex_test() {
    let mut agr = Agreement::default();
    for c in golden("shapefix_core") {
        if c["op"] != "wire_vertex" {
            continue;
        }
        let s = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
        let w = Wire::try_from(s).unwrap();
        let prec = f(&c["prec"]);
        let mut wv = ShapeFixWireVertex::new();
        wv.init_wire(&w, prec);
        let stats: Vec<f64> = (1..=wv.analyzer().nb_edges())
            .map(|i| wv.analyzer().status(i) as f64)
            .collect();
        agr.check_all("stats", &stats, &fv(&c["stats"]));
        let nfix = wv.fix_same();
        let exp_nfix = c["nfix_same"].as_i64().unwrap() as i32;
        assert_eq!(nfix, exp_nfix, "nfix_same mismatch on {prec}");
        let stats_after: Vec<f64> = (1..=wv.analyzer().nb_edges())
            .map(|i| wv.analyzer().status(i) as f64)
            .collect();
        agr.check_all("stats_after", &stats_after, &fv(&c["stats_after"]));
    }
    agr.assert_within("wire_vertex", 0);
}

#[test]
fn edge_connect_test() {
    let mut agr = Agreement::default();
    for c in golden("shapefix_core") {
        if c["op"] != "edge_connect" {
            continue;
        }
        let s = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
        let mut ec = ShapeFixEdgeConnect::new();
        ec.add_shape(&s);
        ec.build();
        let vtols = collect_tols(&s, ShapeEnum::Vertex);
        let max_t = vtols.iter().copied().fold(0.0f64, f64::max);
        assert_eq!(vtols.len() as i64, c["n_verts"].as_i64().unwrap());
        agr.check(|| "max_tol".to_string(), max_t, f(&c["max_tol"]));
    }
    agr.assert_within("edge_connect", 0);
}

#[test]
fn edge_ops_and_proj_aux_and_regularity() {
    let mut agr = Agreement::default();
    let mut seen = 0;
    for c in golden("shapefix_core") {
        match c["op"].as_str().unwrap() {
            "edge_add_c3d" => {
                let s = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
                let e = Edge::try_from(s).unwrap();
                let mut sfe = ShapeFixEdge::new();
                let r = sfe.fix_add_curve3d(&e);
                let sae = ShapeAnalysisEdge::new();
                assert_eq!(r, c["ret"].as_i64().unwrap() != 0);
                assert_eq!(sae.has_curve3d(&e), c["has_c3d"].as_i64().unwrap() != 0);
                seen += 1;
            }
            "edge_box_fix" => {
                let s = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
                let mut sfe = ShapeFixEdge::new();
                let (mut n_vt, mut n_sp) = (0, 0);
                let mut ex = Explorer::find(&s, ShapeEnum::Edge);
                while ex.more() {
                    if let Ok(e) = Edge::try_from(ex.current().clone()) {
                        if sfe.fix_vertex_tolerance(&e) {
                            n_vt += 1;
                        }
                        if sfe.fix_same_parameter(&e, precision::confusion()) {
                            n_sp += 1;
                        }
                    }
                    ex.next();
                }
                assert_eq!(n_vt, c["n_vt"].as_i64().unwrap());
                assert_eq!(n_sp, c["n_sp"].as_i64().unwrap());
                seen += 1;
            }
            "edge_proj_aux" => {
                let f_s = brep_tools::read(c["face"].as_str().unwrap()).unwrap().shape;
                let e_s = brep_tools::read(c["edge"].as_str().unwrap()).unwrap().shape;
                let face = Face::try_from(f_s).unwrap();
                let edge = Edge::try_from(e_s).unwrap();
                let mut aux = ShapeFixEdgeProjAux::from_face_edge(&face, &edge);
                aux.compute(1e-6);
                assert_eq!(aux.is_first_done(), c["first_done"].as_i64().unwrap() != 0);
                assert_eq!(aux.is_last_done(), c["last_done"].as_i64().unwrap() != 0);
                agr.check(|| "first".to_string(), aux.first_param(), f(&c["first"]));
                agr.check(|| "last".to_string(), aux.last_param(), f(&c["last"]));
                seen += 1;
            }
            "encode_regularity" => {
                let s = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
                encode_regularity(&s, 1e-4);
                let mut map_ef = occt_topo::IndexedDataMapOfShape::new();
                top_exp::map_shapes_and_ancestors(&s, ShapeEnum::Edge, ShapeEnum::Face, &mut map_ef);
                let (mut n_c0, mut n_g1, mut n_other) = (0, 0, 0);
                let mut ex = Explorer::find(&s, ShapeEnum::Edge);
                while ex.more() {
                    if let Ok(e) = Edge::try_from(ex.current().clone()) {
                        let idx = map_ef.find_index(e.as_shape());
                        if idx > 0 {
                            let list: &Vec<Shape> = map_ef.find_from_index(idx);
                            if list.len() >= 2 {
                                let f1 = Face::try_from(list[0].clone()).unwrap();
                                let f2 = Face::try_from(list[1].clone()).unwrap();
                                match bt::continuity_faces(&e, &f1, &f2) {
                                    occt_geom::types::Shape::C0 => n_c0 += 1,
                                    occt_geom::types::Shape::G1 => n_g1 += 1,
                                    _ => n_other += 1,
                                }
                            }
                        }
                    }
                    ex.next();
                }
                assert_eq!(n_c0, c["n_c0"].as_i64().unwrap());
                assert_eq!(n_g1, c["n_g1"].as_i64().unwrap());
                assert_eq!(n_other, c["n_other"].as_i64().unwrap());
                seen += 1;
            }
            _ => {}
        }
    }
    assert_eq!(seen, 4);
    agr.assert_within("edge_ops", 0);
}
