//! Timing of the topology layer, the Rust side of oracle/topo_bench.cpp (same workloads, same sizes; see there).
//! Prints ns per operation, best of 5 runs.
//!
//!   cargo run --release -p occt-topo --example bench
use occt_gp::{Ax1, Dir, Pnt, Trsf, Vec3};
use occt_topo::*;
use std::hint::black_box;
use std::time::Instant;

fn grid(n: usize) -> Shell {
    let b = Builder;
    let mut v = Vec::with_capacity((n + 1) * (n + 1));
    for j in 0..=n {
        for i in 0..=n {
            v.push(b.make_vertex(&Pnt::new(i as f64, j as f64, 0.0), 1e-7));
        }
    }
    let edge = |a: &Vertex, c: &Vertex| {
        let e = b.make_edge_empty();
        b.add(&e, &a.oriented(Orientation::Forward)).unwrap();
        b.add(&e, &c.oriented(Orientation::Reversed)).unwrap();
        e
    };
    let mut h = Vec::with_capacity(n * (n + 1));
    for j in 0..=n {
        for i in 0..n {
            h.push(edge(&v[j * (n + 1) + i], &v[j * (n + 1) + i + 1]));
        }
    }
    let mut w = Vec::with_capacity(n * (n + 1));
    for i in 0..=n {
        for j in 0..n {
            w.push(edge(&v[j * (n + 1) + i], &v[(j + 1) * (n + 1) + i]));
        }
    }
    let sh = b.make_shell();
    for j in 0..n {
        for i in 0..n {
            let wi = b.make_wire();
            b.add(&wi, &h[j * n + i]).unwrap();
            b.add(&wi, &w[(i + 1) * n + j]).unwrap();
            b.add(&wi, &h[(j + 1) * n + i].reversed()).unwrap();
            b.add(&wi, &w[i * n + j].reversed()).unwrap();
            let f = b.make_face_empty();
            b.add(&f, &wi).unwrap();
            b.add(&sh, &f).unwrap();
        }
    }
    sh
}

fn best(mut f: impl FnMut()) -> f64 {
    let mut b = f64::MAX;
    for _ in 0..5 {
        let t0 = Instant::now();
        f();
        b = b.min(t0.elapsed().as_nanos() as f64);
    }
    b
}

fn main() {
    const N: usize = 60;
    let nsub = ((N + 1) * (N + 1) + 2 * N * (N + 1) + 2 * N * N + 1) as f64;
    let t = best(|| {
        black_box(grid(N).nb_children());
    });
    println!("build    {:8.1} ns/shape", t / nsub);

    let sh: Shape = grid(N).into();
    for (ty, name) in [(ShapeEnum::Face, "F"), (ShapeEnum::Edge, "E"), (ShapeEnum::Vertex, "V")] {
        let cnt = Explorer::find(&sh, ty).count();
        let te = best(|| {
            let mut c = 0usize;
            let mut ex = Explorer::find(&sh, ty);
            while ex.more() {
                c += ex.current().orientation() as usize;
                ex.next();
            }
            black_box(c);
        });
        println!("explore {name} {:8.1} ns/shape ({cnt})", te / cnt as f64);
    }
    let nocc = (4 * N * N) as f64;
    let tm = best(|| {
        let mut m = IndexedMapOfShape::default();
        top_exp::map_shapes(&sh, ShapeEnum::Edge, &mut m);
        black_box(m.extent());
    });
    println!("map      {:8.1} ns/occurrence", tm / nocc);
    let ta = best(|| {
        let mut m = IndexedDataMapOfShapeListOfShape::default();
        top_exp::map_shapes_and_ancestors(&sh, ShapeEnum::Edge, ShapeEnum::Face, &mut m);
        black_box(m.extent());
    });
    println!("anc      {:8.1} ns/occurrence", ta / nocc);
    let mut em = IndexedMapOfShape::default();
    top_exp::map_shapes(&sh, ShapeEnum::Edge, &mut em);
    let occ: Vec<Shape> = Explorer::find(&sh, ShapeEnum::Edge).collect();
    let tl = best(|| {
        let mut s = 0usize;
        for _ in 0..10 {
            for e in &occ {
                s += em.find_index(e);
            }
        }
        black_box(s);
    });
    println!("lookup   {:8.1} ns/lookup", tl / (10.0 * occ.len() as f64));

    let g: Shape = grid(10).into();
    let mut a = Trsf::new();
    a.set_rotation(&Ax1::new(Pnt::new(0., 0., 0.), Dir::new(0., 0., 1.).unwrap()), 0.3);
    let mut bt = Trsf::new();
    bt.set_translation(&Vec3::new(5., 0., 1.));
    let mut c = Trsf::new();
    c.set_rotation(&Ax1::new(Pnt::new(1., 2., 3.), Dir::new(1., 1., 1.).unwrap()), 0.7);
    let b = Builder;
    let top = b.make_compound();
    for _ in 0..20 {
        let mid = b.make_compound();
        for _ in 0..20 {
            b.add(&mid, &g.moved(&Location::new(&c)).moved(&Location::new(&bt))).unwrap();
        }
        b.add(&top, &mid.moved(&Location::new(&a))).unwrap();
    }
    let top: Shape = top.into();
    let tc = best(|| {
        let mut s = 0usize;
        let mut ex = Explorer::find(&top, ShapeEnum::Face);
        while ex.more() {
            s += ex.current().location().is_identity() as usize;
            ex.next();
        }
        black_box(s);
    });
    println!("located  {:8.1} ns/face", tc / (400.0 * 100.0));
}
