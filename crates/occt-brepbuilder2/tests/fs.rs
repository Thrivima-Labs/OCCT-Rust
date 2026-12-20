//! BRepLib_FindSurface, BRepLib_MakeFace(W, OnlyPlane), BRepBuilderAPI_FindPlane, BRepLib_MakeShell,
//! BRepLib_MakeEdge2d and BRepLib_MakeWire::Add(list) against goldens/brepb2_fs.json (oracle/brepb2_fs.cpp).
mod common;
use common::*;
use occt_brepbuilder2::find_surface::{find_plane, make_face_wire, FindSurface};
use occt_brepbuilder2::make_edge2d::MakeEdge2d;
use occt_brepbuilder2::make_shell::{make_shell, make_shell_bounds};
use occt_brepbuilder2::make_wire::MakeWire;
use occt_brepbuilder2::Result;
use occt_geom::geom2d::HCurve2d;
use occt_geom::{HSurface, Surface};
use occt_gp::{Pnt, Pnt2d};
use occt_topo::brep::tool as bt;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Edge, Face, Location, Shape, Vertex, Wire};
use std::sync::Arc;

fn nth(x: &Shape, i: usize) -> Shape {
    TIter::of(x).nth(i).expect("child")
}

fn face_on(s: &HSurface, l: &Location) -> Shape {
    Builder.make_face_loc(Some(s.clone()), l, 1.0e-7).as_shape().clone()
}

fn compound(v: &[Shape]) -> Shape {
    let b = Builder;
    let c = b.make_compound();
    for s in v {
        b.add(c.as_shape(), s).expect("add");
    }
    c.as_shape().clone()
}

fn pcurve(x: &Shape) -> HCurve2d {
    let e = Edge::from_shape_unchecked(nth(x, 0));
    bt::curve_on_surface_index(&e, 1).and_then(|p| p.0).expect("pcurve")
}

fn edge2d(m: MakeEdge2d) -> (i32, String) {
    match &m.edge {
        Some(e) => (0, written(Some(e.as_shape()))),
        None => (m.error as i32, String::new()),
    }
}

fn run(text: &str, name: &str, a: &[f64]) -> Result<(i32, String)> {
    let x = occt_shapediff::read_text(text).expect("input");
    let v = |i: usize| Vertex::from_shape_unchecked(nth(&x, i));
    let p2 = |i: usize| Pnt2d::new(a[i], a[i + 1]);
    Ok(match name {
        "fs" => {
            let fs = FindSurface::new(&x, a[0], a[1] != 0., a[2] != 0.)?;
            let mut out = Vec::new();
            if let Some(s) = fs.surface() {
                out.push(face_on(s, fs.location()));
            }
            out.push(Builder.make_vertex(&Pnt::new(fs.tolerance(), fs.tolerance_reached(), 0.), 1.0e-7).as_shape().clone());
            (fs.found() as i32 + 2 * fs.existed() as i32, written(Some(&compound(&out))))
        }
        "mfw" => {
            let (e, f) = make_face_wire(&Wire::from_shape_unchecked(x.clone()), a[0] != 0.)?;
            (e as i32, written(f.as_ref().map(Face::as_shape)))
        }
        "fp" => match find_plane(&x, a[0])? {
            Some(p) => {
                let s: HSurface = Arc::new(Surface::Plane(p));
                (1, written(Some(&face_on(&s, &Location::default()))))
            }
            None => (0, String::new()),
        },
        "msh" | "mshb" => {
            let s = bt::surface(&Face::from_shape_unchecked(x.clone())).0.expect("surface");
            let (e, sh) = if name == "msh" { make_shell(&s, a[0] != 0.)? } else { make_shell_bounds(&s, a[0], a[1], a[2], a[3], a[4] != 0.)? };
            (e.as_i32(), written(sh.as_ref().map(|s| s.as_shape())))
        }
        "e2c" => edge2d(MakeEdge2d::curve(&pcurve(&x))?),
        "e2p" => edge2d(MakeEdge2d::curve_params(&pcurve(&x), a[0], a[1])?),
        "e2pp" => edge2d(MakeEdge2d::curve_points(&pcurve(&x), &p2(0), &p2(2))?),
        "e2v" => edge2d(MakeEdge2d::curve_vertices(&pcurve(&x), &v(1), &v(2))?),
        "e2vp" => edge2d(MakeEdge2d::curve_vertices_params(&pcurve(&x), &v(1), &v(2), a[0], a[1])?),
        "e2pt" => edge2d(MakeEdge2d::curve_points_params(&pcurve(&x), &p2(0), &p2(2), a[4], a[5])?),
        "e2ll" => edge2d(MakeEdge2d::from_points(&p2(0), &p2(2))?),
        "e2vv" => edge2d(MakeEdge2d::from_vertices(&v(1), &v(2))?),
        "mwl" => {
            let k = a[0] as usize;
            let mut mw = MakeWire::new();
            let mut l = Vec::new();
            for (i, e) in TIter::of(&x).enumerate() {
                let e = Edge::from_shape_unchecked(e);
                if i < k {
                    mw.add_edge(&e)?;
                } else {
                    l.push(e);
                }
            }
            mw.add_list(&l)?;
            let done = mw.is_done();
            (mw.error() as i32 + 100 * done as i32, if done && !mw.wire()?.is_null() { written(Some(mw.wire()?.as_shape())) } else { String::new() })
        }
        o => panic!("op {o}"),
    })
}

#[test]
fn find_surface_shell_edge2d_wire_list() {
    let mut t = Tally::default();
    for (ci, case) in golden("brepb2_fs").iter().enumerate() {
        let text = case["in"].as_str().unwrap();
        for op in case["ops"].as_array().unwrap() {
            let a = fs(&op["a"]);
            let name = op["o"].as_str().unwrap();
            let r = run(text, name, &a);
            t.check(ci, op, r);
        }
    }
    t.finish("brepb2_fs");
}
