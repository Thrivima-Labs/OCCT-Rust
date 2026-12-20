//! BRepLib_MakeEdge on a pcurve and a surface against goldens/brepb_pcurve.json (oracle/brepb_pcurve.cpp).
mod common;
use common::*;
use occt_brepbuilder::{MakeEdge, Result};
use occt_topo::brep::tool as bt;
use occt_topo::Face;

fn res(me: Result<MakeEdge>) -> Result<(i32, String)> {
    let me = me?;
    Ok((me.error() as i32, written(me.edge().ok().map(|e| e.as_shape()))))
}

#[test]
fn make_edge_on_surface() {
    let mut t = Tally::default();
    for (ci, case) in golden("brepb_pcurve").iter().enumerate() {
        let inp = Inputs::new(case);
        let f = Face::from_shape_unchecked(inp.items[0].clone());
        let s = bt::surface(&f).0.expect("surface");
        let c = bt::curve_on_surface(&inp.e(1), &f).0.expect("pcurve");
        for op in case["ops"].as_array().unwrap() {
            let a = fs(&op["a"]);
            let r = match op["o"].as_str().unwrap() {
                "s" => res(MakeEdge::pcurve(&c, &s)),
                "sp" => res(MakeEdge::pcurve_params(&c, &s, a[0], a[1])),
                "sP" => res(MakeEdge::pcurve_points(&c, &s, &pnt(&a, 0), &pnt(&a, 3))),
                "sv" => res(MakeEdge::pcurve_vertices(&c, &s, &inp.v(a[0]), &inp.v(a[1]))),
                "svp" => res(MakeEdge::pcurve_vertices_params(&c, &s, &inp.v(a[0]), &inp.v(a[1]), a[2], a[3])),
                "sPp" => res(MakeEdge::pcurve_points_params(&c, &s, &pnt(&a, 0), &pnt(&a, 3), a[6], a[7])),
                o => panic!("op {o}"),
            };
            t.check(ci, op, r);
        }
    }
    t.finish("brepb_pcurve");
}
