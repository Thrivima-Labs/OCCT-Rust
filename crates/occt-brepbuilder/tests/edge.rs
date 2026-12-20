//! BRepLib_MakeEdge on 3D curves against goldens/brepb_edge.json (oracle/brepb_edge.cpp).
mod common;
use common::*;
use occt_brepbuilder::{MakeEdge, Result};
use occt_topo::brep::tool as bt;

fn res(me: Result<MakeEdge>) -> Result<(i32, String)> {
    let me = me?;
    Ok((me.error() as i32, written(me.edge().ok().map(|e| e.as_shape()))))
}

#[test]
fn make_edge_3d() {
    let mut t = Tally::default();
    for (ci, case) in golden("brepb_edge").iter().enumerate() {
        let inp = Inputs::new(case);
        let c = bt::curve(&inp.e(0)).0.expect("curve");
        for op in case["ops"].as_array().unwrap() {
            let a = fs(&op["a"]);
            let r = match op["o"].as_str().unwrap() {
                "c" => res(MakeEdge::curve(&c)),
                "cp" => res(MakeEdge::curve_params(&c, a[0], a[1])),
                "cP" => res(MakeEdge::curve_points(&c, &pnt(&a, 0), &pnt(&a, 3))),
                "cv" => res(MakeEdge::curve_vertices(&c, &inp.v(a[0]), &inp.v(a[1]))),
                "cvp" => res(MakeEdge::curve_vertices_params(&c, &inp.v(a[0]), &inp.v(a[1]), a[2], a[3])),
                "cPp" => res(MakeEdge::curve_points_params(&c, &pnt(&a, 0), &pnt(&a, 3), a[6], a[7])),
                "pp" => res(MakeEdge::from_points(&pnt(&a, 0), &pnt(&a, 3))),
                "vv" => res(MakeEdge::from_vertices(&inp.v(a[0]), &inp.v(a[1]))),
                o => panic!("op {o}"),
            };
            t.check(ci, op, r);
        }
    }
    let cases = golden("brepb_edge");
    let mut fams = std::collections::BTreeMap::<i64, usize>::new();
    for ci in t.gaps.keys() {
        *fams.entry(cases[*ci]["fam"].as_i64().unwrap()).or_default() += 1;
    }
    eprintln!("brepb_edge: gap cases by curve family (9 = offset, 8 = trimmed): {fams:?}");
    t.finish("brepb_edge");
}
