//! Timing of occt-brepadaptor, the Rust side of oracle/badapt_bench.cpp (same workloads on the same shapes; see
//! there). Prints `name ns/op checksum`, best of 5 runs.
//!
//!   oracle/bin/badapt_bench (writes goldens/badapt_bench.brep), then
//!   cargo run --release -p occt-brepadaptor --example bench
use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface, CompCurve, WireExplorer};
use occt_geom::Shape as Cont;
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Face, IndexedMapOfShape, ShapeEnum, Wire};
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

fn explore(s: &occt_topo::Shape, k: ShapeEnum) -> Vec<occt_topo::Shape> {
    let mut v = Vec::new();
    let mut ex = Explorer::find(s, k);
    while ex.more() {
        v.push(ex.current().clone());
        ex.next();
    }
    v
}

fn main() {
    let path = format!("{}/../../goldens/badapt_bench.brep", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|_| panic!("{path}: run oracle/bin/badapt_bench first"));
    let s = occt_topo::brep_tools::read(&text).unwrap().shape;
    let mut m = IndexedMapOfShape::new();
    occt_topo::top_exp::map_shapes(&s, ShapeEnum::Edge, &mut m);
    let edges: Vec<Edge> = m.iter().map(|e| Edge::from_shape_unchecked(e.clone())).collect();
    let e3: Vec<Edge> = edges.iter().filter(|e| bt::curve(e).0.is_some()).cloned().collect();
    let faces: Vec<Face> = explore(&s, ShapeEnum::Face).into_iter().map(Face::from_shape_unchecked).collect();
    let mut pairs = Vec::new();
    for f in &faces {
        for e in &edges {
            let (pc, _, _, stored) = bt::curve_on_surface(e, f);
            if pc.is_some() && stored {
                pairs.push((e.clone(), f.clone()));
            }
        }
    }
    let mut wires = Vec::new();
    for f in &faces {
        for w in explore(f.as_shape(), ShapeEnum::Wire) {
            wires.push((Wire::from_shape_unchecked(w), f.clone()));
        }
    }
    eprintln!("{} edges with curves, {} faces, {} pcurve pairs, {} wires", e3.len(), faces.len(), pairs.len(), wires.len());

    const R: usize = 20;
    report("curve_init", R * e3.len(), || {
        let mut s = 0.0;
        for _ in 0..R {
            for e in &e3 {
                s += BRepAdaptorCurve::new(e).unwrap().last_parameter();
            }
        }
        s
    });
    let cs: Vec<BRepAdaptorCurve> = e3.iter().map(|e| BRepAdaptorCurve::new(e).unwrap()).collect();
    report("curve_d1", 64 * cs.len(), || {
        let mut s = 0.0;
        for c in &cs {
            let (f, l) = (c.first_parameter(), c.last_parameter());
            for i in 0..64 {
                let d = c.d1(f + (l - f) * i as f64 / 63.0).unwrap();
                s += d.p.x() + d.d1.y();
            }
        }
        s
    });
    report("cos_init", R * pairs.len(), || {
        let mut s = 0.0;
        for _ in 0..R {
            for (e, f) in &pairs {
                s += BRepAdaptorCurve::on_face(e, f).unwrap().last_parameter();
            }
        }
        s
    });
    let ps: Vec<BRepAdaptorCurve> = pairs.iter().map(|(e, f)| BRepAdaptorCurve::on_face(e, f).unwrap()).collect();
    report("cos_d2", 64 * ps.len(), || {
        let mut s = 0.0;
        for c in &ps {
            let (f, l) = (c.first_parameter(), c.last_parameter());
            for i in 0..64 {
                let d = c.d2(f + (l - f) * i as f64 / 63.0).unwrap();
                s += d.p.x() + d.d1.y() + d.d2.z();
            }
        }
        s
    });
    report("cos_nbint", pairs.len(), || {
        let mut s = 0.0;
        for (e, f) in &pairs {
            s += BRepAdaptorCurve::on_face(e, f).unwrap().nb_intervals(Cont::C2).unwrap() as f64;
        }
        s
    });
    report("surf_init", R * faces.len(), || {
        let mut s = 0.0;
        for _ in 0..R {
            for f in &faces {
                s += BRepAdaptorSurface::new(f, true).unwrap().last_u_parameter();
            }
        }
        s
    });
    let ss: Vec<BRepAdaptorSurface> = faces.iter().map(|f| BRepAdaptorSurface::new(f, true).unwrap()).collect();
    report("surf_d1", 64 * ss.len(), || {
        let mut s = 0.0;
        for a in &ss {
            let (u1, u2, v1, v2) = (a.first_u_parameter(), a.last_u_parameter(), a.first_v_parameter(), a.last_v_parameter());
            for i in 0..8 {
                for j in 0..8 {
                    let d = a.d1(u1 + (u2 - u1) * i as f64 / 7.0, v1 + (v2 - v1) * j as f64 / 7.0).unwrap();
                    s += d.p.x() + d.d1u.y() + d.d1v.z();
                }
            }
        }
        s
    });
    report("wexp", R * wires.len(), || {
        let mut s = 0.0;
        for _ in 0..R {
            for (w, f) in &wires {
                let mut ex = WireExplorer::with_face(w, f).unwrap();
                while ex.more() {
                    s += 1.0;
                    ex.next().unwrap();
                }
            }
        }
        s
    });
    report("comp_d0", 64 * wires.len(), || {
        let mut s = 0.0;
        for (w, _) in &wires {
            let c = CompCurve::new(w, false).unwrap();
            let (f, l) = (c.first_parameter(), c.last_parameter());
            for i in 0..64 {
                s += c.d0(f + (l - f) * i as f64 / 63.0).unwrap().y();
            }
        }
        s
    });
}
