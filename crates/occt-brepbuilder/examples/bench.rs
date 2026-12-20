//! Timing of occt-brepbuilder, the Rust side of oracle/brepb_bench.cpp (same workloads on the same shapes; see
//! there). Prints `name ns/op checksum`, best of 5 runs.
//!
//!   oracle/bin/brepb_bench (writes goldens/brepb_bench.brep), then
//!   cargo run --release -p occt-brepbuilder --example bench
use occt_brepbuilder::{brep_lib, make_face, MakeEdge, MakeFace, MakePolygon, MakeWire};
use occt_geom::{GeomCurve, GeomSurface};
use occt_gp::{Pln, Pnt};
use occt_topo::brep::tool as bt;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{top_exp, Edge, Explorer, Face, IndexedMapOfShape, Orientation, Shape, ShapeEnum, Vertex};
use std::time::Instant;

fn best(mut f: impl FnMut()) -> f64 {
    let mut b = f64::MAX;
    for _ in 0..5 {
        let t0 = Instant::now();
        f();
        b = b.min(t0.elapsed().as_nanos() as f64);
    }
    b
}

fn report(name: &str, n: usize, mut f: impl FnMut() -> f64) {
    let mut cs = 0.0;
    let t = best(|| cs = f());
    println!("{name:<12} {:>10.1} ns/op  checksum {cs:.17e}", t / n as f64);
}

fn vsum(s: &Shape) -> f64 {
    let mut c = 0.;
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Vertex, &mut m);
    for i in 1..=m.extent() {
        let v = Vertex::from_shape_unchecked(m[i].clone());
        let p = bt::pnt(&v);
        c += p.x() + 0.5 * p.y() + 0.25 * p.z() + bt::tolerance_vertex(&v);
    }
    let mut e = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut e);
    for i in 1..=e.extent() {
        c += bt::tolerance_edge(&Edge::from_shape_unchecked(e[i].clone()));
    }
    c + m.extent() as f64 + 3. * e.extent() as f64
}

fn main() {
    let path = format!("{}/../../goldens/brepb_bench.brep", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|_| panic!("{path}: run oracle/bin/brepb_bench first"));
    let s = occt_shapediff::read_text(&text).unwrap();
    let (mut solids, mut curves, mut ranges) = (Vec::new(), Vec::new(), Vec::new());
    let mut it = TIter::of(&s);
    while it.more() {
        let x = it.value().clone();
        match x.shape_type() {
            ShapeEnum::Solid => solids.push(x),
            ShapeEnum::Edge => {
                let (c, _, f, l) = bt::curve(&Edge::from_shape_unchecked(x));
                if let Some(c) = c {
                    curves.push(c);
                    ranges.push((f, l));
                }
            }
            _ => {}
        }
        it.next();
    }
    let mut faces = Vec::new();
    let mut ex = Explorer::find(&s, ShapeEnum::Face);
    while ex.more() {
        faces.push(Face::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }
    let mut pcs = Vec::new();
    for f in &faces {
        if !f.location().is_identity() {
            continue;
        }
        let mut it = TIter::of(&s);
        while it.more() {
            if it.value().shape_type() == ShapeEnum::Compound {
                let mut ee = Explorer::find(it.value(), ShapeEnum::Edge);
                while ee.more() {
                    let e = Edge::from_shape_unchecked(ee.current().clone());
                    let (pc, a, b, stored) = bt::curve_on_surface(&e, f);
                    if let (Some(pc), true, true) = (pc, stored, e.location().is_identity()) {
                        pcs.push((pc, bt::surface(f).0.unwrap(), a, b));
                    }
                    ee.next();
                }
            }
            it.next();
        }
    }
    let mut poly: Vec<Pnt> = (0..12)
        .map(|j| Pnt::new(3. * (0.5 * j as f64 + 0.1).cos(), 2. * (0.5 * j as f64 + 0.1).sin(), 0.01 * j as f64))
        .collect();
    for p in poly.iter_mut() {
        *p = Pnt::new(p.x(), p.y(), 0.);
    }
    const R: usize = 50;
    report("edge_par", curves.len() * R, || {
        let mut c = 0.;
        for _ in 0..R {
            for (cv, &(f, l)) in curves.iter().zip(&ranges) {
                let me = MakeEdge::curve_params(cv, f + 0.1 * (l - f), f + 0.9 * (l - f)).unwrap();
                c += if me.is_done() {
                    bt::pnt(me.vertex1().unwrap()).x() + bt::pnt(me.vertex2().unwrap()).y()
                } else {
                    1.
                };
            }
        }
        c
    });
    report("edge_pnt", curves.len() * R, || {
        let mut c = 0.;
        for _ in 0..R {
            for (cv, &(f, l)) in curves.iter().zip(&ranges) {
                let p1 = cv.d0(f + 0.25 * (l - f)).unwrap();
                let p2 = cv.d0(f + 0.75 * (l - f)).unwrap();
                let me = MakeEdge::curve_points(cv, &p1, &p2).unwrap();
                let (a, b) = if me.is_done() { bt::range(me.edge().unwrap()) } else { (0., 0.) };
                c += a + 2. * b + me.error() as i32 as f64;
            }
        }
        c
    });
    report("edge_2d", pcs.len() * R, || {
        let mut c = 0.;
        for _ in 0..R {
            for (pc, su, a, b) in &pcs {
                let me = MakeEdge::pcurve_params(pc, su, a + 0.1 * (b - a), b - 0.1 * (b - a)).unwrap();
                c += if me.is_done() {
                    bt::pnt(me.vertex1().unwrap()).x() + bt::pnt(me.vertex2().unwrap()).z()
                } else {
                    1.
                };
            }
        }
        c
    });
    const RP: usize = 2000;
    report("polygon", RP, || {
        let mut c = 0.;
        for _ in 0..RP {
            let mut mp = MakePolygon::new();
            for p in &poly {
                mp.add_point(p).unwrap();
            }
            mp.close().unwrap();
            c += bt::pnt(mp.last_vertex()).x() + if mp.wire().unwrap().closed() { 1. } else { 0. };
        }
        c
    });
    let mp0 = MakePolygon::from_points(&poly, true).unwrap();
    let w0 = mp0.wire().unwrap().clone();
    let mut wedges = Vec::new();
    let mut it = TIter::of(w0.as_shape());
    while it.more() {
        wedges.push(Edge::from_shape_unchecked(it.value().clone()));
        it.next();
    }
    report("wire", RP, || {
        let mut c = 0.;
        for _ in 0..RP {
            let mut mw = MakeWire::new();
            for e in wedges.iter().rev() {
                mw.add_edge(e).unwrap();
            }
            c += if mw.wire().unwrap().closed() { 1. } else { 0. } + mw.error() as i32 as f64 + bt::pnt(mw.vertex()).y();
        }
        c
    });
    report("face_uv", faces.len() * R, || {
        let mut c = 0.;
        for _ in 0..R {
            for f in &faces {
                let su = bt::surface(f).0.unwrap();
                let (u1, u2, v1, v2) = su.bounds();
                let mf = MakeFace::surface_bounds(&su, u1.max(-5.), u2.min(5.), v1.max(-5.), v2.min(5.), 1e-7).unwrap();
                c += if mf.is_done() { vsum(mf.face_result().unwrap().as_shape()) } else { 1. };
            }
        }
        c
    });
    let pl = make_face::plane(&Pln::default());
    let w0r = occt_topo::Wire::from_shape_unchecked(w0.as_shape().reversed());
    report("face_wire", RP, || {
        let mut c = 0.;
        for k in 0..RP {
            let mf = MakeFace::surface_wire(&pl, if k % 2 == 1 { &w0r } else { &w0 }, true).unwrap();
            let ex = Explorer::find(mf.face_result().unwrap().as_shape(), ShapeEnum::Wire);
            c += if ex.current().orientation() == Orientation::Forward { 1. } else { 2. };
        }
        c
    });
    const RS: usize = 20;
    report("utol", solids.len() * RS, || {
        let mut c = 0.;
        for _ in 0..RS {
            for s in &solids {
                brep_lib::update_tolerances(s, true).unwrap();
                c += vsum(s);
            }
        }
        c
    });
    report("uitol", solids.len() * RS, || {
        let mut c = 0.;
        for _ in 0..RS {
            for s in &solids {
                brep_lib::update_inner_tolerances(s).unwrap();
                c += vsum(s);
            }
        }
        c
    });
}
