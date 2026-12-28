// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A smooth loft through sections with arcs is the same part however its sections are turned in space.

use occt_brepbuilder::make_edge::MakeEdge;
use occt_brepbuilder2::make_wire::MakeWire;
use occt_brepfill::api::ThruSections;
use occt_gp::{Ax1, Ax2, Circ, Dir, Pnt, Trsf};
use occt_geom::Surface;
use occt_topo::brep::tool;
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Edge, Face, Wire};

/// A rectangle with round corners of radius `r` at height `z`, turned by `t`.
fn section(w: f64, d: f64, r: f64, z: f64, t: &Trsf) -> Wire {
    let at = |x: f64, y: f64| Pnt::new(x, y, z).transformed(t);
    let line = |a: Pnt, b: Pnt| MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone();
    let up = Dir::DZ.transformed(t);
    let along = Dir::DX.transformed(t);
    let arc = |x: f64, y: f64, a: Pnt, b: Pnt| -> Edge {
        let circle = MakeEdge::circle(&Circ::new(Ax2::new(at(x, y), up, along).unwrap(), r).unwrap());
        MakeEdge::curve_points(&circle, &a, &b).unwrap().edge().unwrap().clone()
    };
    let (x, y) = (w / 2., d / 2.);
    let mut wire = MakeWire::new();
    for e in [
        line(at(r - x, -y), at(x - r, -y)),
        arc(x - r, r - y, at(x - r, -y), at(x, r - y)),
        line(at(x, r - y), at(x, y - r)),
        arc(x - r, y - r, at(x, y - r), at(x - r, y)),
        line(at(x - r, y), at(r - x, y)),
        arc(r - x, y - r, at(r - x, y), at(-x, y - r)),
        line(at(-x, y - r), at(-x, r - y)),
        arc(r - x, r - y, at(-x, r - y), at(r - x, -y)),
    ] {
        wire.add_edge(&e).unwrap();
    }
    wire.wire().unwrap().clone()
}

/// The degrees and poles of the walls of a loft of `size`, its corners `round`.
fn loft(t: &Trsf, size: f64, round: f64) -> Vec<([usize; 2], Vec<Pnt>)> {
    let mut ts = ThruSections::new(true, false, 1e-6);
    for (w, d, r, z) in [(5.7, 8.4, 0.38, 0.), (5.2, 7.1, 0.31, 4.), (6.3, 7.8, 0.37, 7.), (5.9, 6.6, 0.29, 12.)] {
        ts.add_wire(&section(w * size, d * size, r * size * round, z * size, t));
    }
    ts.build().unwrap();
    let mut walls = vec![];
    let mut faces = Explorer::find(ts.shape(), ShapeEnum::Face);
    while faces.more() {
        let f = Face::from_shape_unchecked(faces.current().clone());
        if let Some(Surface::BSpline(b)) = tool::surface(&f).0.as_deref() {
            let poles = (1..=b.nb_u_poles()).flat_map(|i| (1..=b.nb_v_poles()).map(move |j| b.pole(i, j).unwrap())).collect();
            walls.push(([b.u_degree(), b.v_degree()].map(|d| d as usize), poles));
        }
        faces.next();
    }
    assert!(walls.len() >= 8, "{} walls", walls.len());
    walls
}

/// How closely the arcs are approximated must not depend on the axes: at some sizes a turned arc got
/// another degree than one that was not.
#[test]
fn a_loft_turned_in_space() {
    let mut t = Trsf::default();
    t.set_rotation(&Ax1::new(Pnt::new(3., -8., 1.), Dir::new(1., 2., 3.).unwrap()), 0.7);
    for size in [0.3, 1., 3., 10.] {
        for round in [0.5, 1., 2., 4., 6., 8.] {
            let (straight, turned) = (loft(&Trsf::default(), size, round), loft(&t, size, round));
            for (a, b) in straight.iter().zip(&turned) {
                assert_eq!((a.0, a.1.len()), (b.0, b.1.len()), "size {size}, corners {round}");
                let off = a.1.iter().zip(&b.1).map(|(p, q)| p.transformed(&t).distance(q)).fold(0., f64::max);
                assert!(off < 1e-9, "size {size}, corners {round}: a pole is {off:e} off");
            }
        }
    }
}
