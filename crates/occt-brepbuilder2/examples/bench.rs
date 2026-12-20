//! Timing of occt-brepbuilder2, the Rust side of oracle/brepb2_bench.cpp (same workloads on the same shapes; see
//! there). Prints `name ns/op checksum`, best of 5 runs.
//!
//!   oracle/bin/brepb_bench (writes goldens/brepb_bench.brep), then
//!   cargo run --release -p occt-brepbuilder2 --example bench
use occt_brepadaptor::{BRepAdaptorCurve, CurveAdaptor};
use occt_brepbuilder2::gcpnts::{AbscissaPoint, QuasiUniformDeflection, TangentialDeflection, UniformAbscissa, UniformDeflection};
use occt_brepbuilder2::brep_lib as bl;
use occt_brepbuilder2::find_surface::FindSurface;
use occt_brepbuilder2::modifier::{Copy, Transform};
use occt_brepbuilder2::reshape::ReShape;
use occt_geom::Shape as Cont;
use occt_gp::{Ax1, Dir, Pnt, Trsf};
use occt_topo::brep::tool as bt;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{top_exp, Edge, Face, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, Shape, ShapeEnum, Vertex};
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
    println!("{name:<8} {:>12.1} ns/op  checksum {cs:.17e}", t / n as f64);
}

fn vsum(s: &Shape) -> f64 {
    let mut c = 0.;
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Vertex, &mut m);
    for i in 1..=m.extent() {
        let v = Vertex::from_shape_unchecked(m.find_key(i).clone());
        let p = bt::pnt(&v);
        c += p.x() + 0.5 * p.y() + 0.25 * p.z() + bt::tolerance_vertex(&v);
    }
    c + m.extent() as f64
}

fn adaptor(e: &Edge) -> CurveAdaptor {
    CurveAdaptor::BRep(Box::new(BRepAdaptorCurve::new(e).unwrap()))
}

fn main() {
    let txt = std::fs::read_to_string("goldens/brepb_bench.brep").expect("run oracle/bin/brepb_bench first");
    let s = occt_shapediff::read_text(&txt).unwrap();
    let mut em = IndexedMapOfShape::new();
    top_exp::map_shapes(&s, ShapeEnum::Edge, &mut em);
    let edges: Vec<Edge> = (1..=em.extent())
        .map(|i| Edge::from_shape_unchecked(em.find_key(i).clone()))
        .filter(|e| bt::curve(e).0.is_some())
        .collect();
    let mut solids = Vec::new();
    let mut it = TIter::of(&s);
    while it.more() {
        if it.value().shape_type() == ShapeEnum::Solid {
            solids.push(it.value().clone());
        }
        it.next();
    }
    let ne = edges.len();
    report("td", ne, || {
        let mut c = 0.;
        for e in &edges {
            let g = TangentialDeflection::new_all(&adaptor(e), 0.2, 1e-2, 2, 1e-9, 1e-7).unwrap();
            c += g.nb_points() as f64;
            for i in 1..=g.nb_points() {
                c += g.parameter(i);
            }
        }
        c
    });
    report("qud", ne, || {
        let mut c = 0.;
        for e in &edges {
            let g = QuasiUniformDeflection::new_all(&adaptor(e), 1e-2, Cont::C1).unwrap();
            if !g.is_done() {
                continue;
            }
            c += g.nb_points().unwrap() as f64;
            for i in 1..=g.nb_points().unwrap() {
                c += g.parameter(i).unwrap();
            }
        }
        c
    });
    report("ud", ne, || {
        let mut c = 0.;
        for e in &edges {
            let g = UniformDeflection::new_all(&adaptor(e), 1e-2, true).unwrap();
            if !g.is_done() {
                continue;
            }
            c += g.nb_points().unwrap() as f64;
            for i in 1..=g.nb_points().unwrap() {
                c += g.parameter(i).unwrap();
            }
        }
        c
    });
    report("ua", ne, || {
        let mut c = 0.;
        for e in &edges {
            let g = UniformAbscissa::with_nb_points_all(&adaptor(e), 20, 1e-6).unwrap();
            if !g.is_done() {
                continue;
            }
            c += g.nb_points().unwrap() as f64;
            for i in 1..=g.nb_points().unwrap() {
                c += g.parameter(i).unwrap();
            }
        }
        c
    });
    report("len", ne, || {
        let mut c = 0.;
        for e in &edges {
            c += AbscissaPoint::length_all(&adaptor(e), None).unwrap();
        }
        c
    });
    let mut t = Trsf::default();
    t.set_rotation(&Ax1::new(Pnt::new(1., 2., 3.), Dir::new(0., 0., 1.).unwrap()), 0.7);
    let mut t2 = Trsf::default();
    t2.set_scale(&Pnt::new(0., 0., 0.), 1.5).unwrap();
    let t = t2 * t;
    report("trsf", solids.len(), || {
        let mut c = 0.;
        for so in &solids {
            c += vsum(Transform::new(so, &t, true).unwrap().shape().unwrap());
        }
        c
    });
    report("copy", 1, || vsum(Copy::new(&s, true).unwrap().shape().unwrap()));
    let mut efs = Vec::new();
    for so in &solids {
        let mut m = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(so, ShapeEnum::Edge, ShapeEnum::Face, &mut m);
        for i in 1..=m.extent() {
            let l = m.find_from_index(i);
            if l.len() == 2 {
                let e = Edge::from_shape_unchecked(m.find_key(i).clone());
                efs.push((e, Face::from_shape_unchecked(l[0].clone()), Face::from_shape_unchecked(l[1].clone())));
            }
        }
    }
    report("cof", efs.len(), || {
        let mut c = 0.;
        for (e, f1, f2) in &efs {
            c += bl::continuity_of_faces(e, f1, f2, 1.0e-10).unwrap().as_i32() as f64;
        }
        c
    });
    let mut wm = IndexedMapOfShape::new();
    top_exp::map_shapes(&s, ShapeEnum::Wire, &mut wm);
    report("fs", wm.extent(), || {
        let mut c = 0.;
        for i in 1..=wm.extent() {
            let f = FindSurface::new(wm.find_key(i), -1., false, true).unwrap();
            c += f.found() as i32 as f64 + f.tolerance_reached();
        }
        c
    });
    let mut vm = IndexedMapOfShape::new();
    top_exp::map_shapes(&s, ShapeEnum::Vertex, &mut vm);
    report("rs", 1, || {
        let mut rs = ReShape::new();
        for i in 1..=vm.extent() {
            rs.copy_vertex(&Vertex::from_shape_unchecked(vm.find_key(i).clone()), 1.0e-6).unwrap();
        }
        vsum(&rs.apply(&s, ShapeEnum::Shape).unwrap())
    });
    report("sps", 1, || {
        bl::same_parameter_shape(&s, 1.0e-5, true).unwrap();
        vsum(&s)
    });
}
