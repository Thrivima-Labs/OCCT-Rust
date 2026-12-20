//! occt-brepbuilder's MakeEdge goldens (goldens/brepb_edge.json, goldens/brepb_pcurve.json; oracles
//! oracle/brepb_edge.cpp, oracle/brepb_pcurve.cpp) re-run with the vertex projections of this crate
//! (Extrema_ExtPC with its GCPnts branch). occt-brepbuilder skips the ops whose projection needs that branch;
//! here every op must run and agree.
mod common;
use common::*;
use occt_brepbuilder::MakeEdge;
use occt_brepbuilder2::make_edge::MakeEdgeP;
use occt_brepbuilder2::Result;
use occt_topo::brep::tool as bt;
use occt_topo::Face;

fn res(me: Result<MakeEdge>) -> Result<(i32, String)> {
    let me = me?;
    Ok((me.error() as i32, written(me.edge().ok().map(|e| e.as_shape()))))
}
fn res1(me: occt_brepbuilder::Result<MakeEdge>) -> Result<(i32, String)> {
    res(me.map_err(Into::into))
}

#[test]
fn make_edge_3d_rerun() {
    let mut t = Tally::default();
    for (ci, case) in golden("brepb_edge").iter().enumerate() {
        let inp = Inputs::new(case);
        let c = bt::curve(&inp.e(0)).0.expect("curve");
        for op in case["ops"].as_array().unwrap() {
            let a = fs(&op["a"]);
            let r = match op["o"].as_str().unwrap() {
                "c" => res1(MakeEdge::curve(&c)),
                "cp" => res1(MakeEdge::curve_params(&c, a[0], a[1])),
                "cP" => res(MakeEdgeP::curve_points(&c, &pnt(&a, 0), &pnt(&a, 3))),
                "cv" => res(MakeEdgeP::curve_vertices(&c, &inp.v(a[0]), &inp.v(a[1]))),
                "cvp" => res1(MakeEdge::curve_vertices_params(&c, &inp.v(a[0]), &inp.v(a[1]), a[2], a[3])),
                "cPp" => res1(MakeEdge::curve_points_params(&c, &pnt(&a, 0), &pnt(&a, 3), a[6], a[7])),
                "pp" => res1(MakeEdge::from_points(&pnt(&a, 0), &pnt(&a, 3))),
                "vv" => res1(MakeEdge::from_vertices(&inp.v(a[0]), &inp.v(a[1]))),
                o => panic!("op {o}"),
            };
            t.check(ci, op, r);
        }
    }
    t.finish("brepb_edge (rerun)");
    assert!(t.gaps.is_empty());
}

#[test]
fn make_edge_on_surface_rerun() {
    let mut t = Tally::default();
    for (ci, case) in golden("brepb_pcurve").iter().enumerate() {
        let inp = Inputs::new(case);
        let f = Face::from_shape_unchecked(inp.items[0].clone());
        let s = bt::surface(&f).0.expect("surface");
        let c = bt::curve_on_surface(&inp.e(1), &f).0.expect("pcurve");
        for op in case["ops"].as_array().unwrap() {
            let a = fs(&op["a"]);
            let r = match op["o"].as_str().unwrap() {
                "s" => res1(MakeEdge::pcurve(&c, &s)),
                "sp" => res1(MakeEdge::pcurve_params(&c, &s, a[0], a[1])),
                "sP" => res(MakeEdgeP::pcurve_points(&c, &s, &pnt(&a, 0), &pnt(&a, 3))),
                "sv" => res(MakeEdgeP::pcurve_vertices(&c, &s, &inp.v(a[0]), &inp.v(a[1]))),
                "svp" => res1(MakeEdge::pcurve_vertices_params(&c, &s, &inp.v(a[0]), &inp.v(a[1]), a[2], a[3])),
                "sPp" => res1(MakeEdge::pcurve_points_params(&c, &s, &pnt(&a, 0), &pnt(&a, 3), a[6], a[7])),
                o => panic!("op {o}"),
            };
            t.check(ci, op, r);
        }
    }
    t.finish("brepb_pcurve (rerun)");
    assert!(t.gaps.is_empty());
}
