//! BRepLib_MakeFace against goldens/brepb_face.json (oracle/brepb_face.cpp).
mod common;
use common::*;
use occt_brepbuilder::{MakeFace, Result};
use occt_topo::brep::tool as bt;
use occt_topo::{Face, Wire};

fn res(m: Result<MakeFace>) -> Result<(i32, String)> {
    let m = m?;
    Ok((m.error() as i32, written(m.face_result().ok().map(|f| f.as_shape()))))
}

#[test]
fn make_face() {
    let mut t = Tally::default();
    for (ci, case) in golden("brepb_face").iter().enumerate() {
        let inp = Inputs::new(case);
        let f0 = Face::from_shape_unchecked(inp.items[0].clone());
        let s = bt::surface(&f0).0.expect("surface");
        let wire = |i: f64| Wire::from_shape_unchecked(inp.items[i as usize].clone());
        for op in case["ops"].as_array().unwrap() {
            let a = fs(&op["a"]);
            let r = match op["o"].as_str().unwrap() {
                "s" => res(MakeFace::surface(&s, a[0])),
                "sb" => res(MakeFace::surface_bounds(&s, a[0], a[1], a[2], a[3], a[4])),
                "sw" => {
                    let mut w = wire(a[0]);
                    if a[2] != 0. {
                        w.reverse();
                    }
                    res(MakeFace::surface_wire(&s, &w, a[1] != 0.))
                }
                "fw" => res((|| {
                    let m0 = MakeFace::surface_wire(&s, &wire(a[0]), true)?;
                    MakeFace::face_wire(m0.face_result()?, &wire(a[1]))
                })()),
                "f" => res(MakeFace::face(&f0)),
                o => panic!("op {o}"),
            };
            t.check(ci, op, r);
        }
    }
    t.finish("brepb_face");
}
