//! Timing of occt-prim, the Rust side of oracle/prim_bench.cpp (same workloads, same sizes; see there). Prints ns per
//! operation, best of 5 runs of N operations.
//!
//!   cargo run --release -p occt-prim --example bench
use occt_geom::{BSplineCurve, Curve, HCurve};
use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_prim::api::{MakeBox, MakeOneAxis as M, MakeWedge};
use occt_prim::prism::MakePrism;
use std::hint::black_box;
use std::sync::Arc;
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

fn report(name: &str, n: usize, f: impl FnMut()) {
    println!("{name:<14} {:>10.1} ns/op", best(f) / n as f64);
}

fn read(name: &str) -> occt_topo::Shape {
    let path = format!("{}/../../goldens/{name}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|_| panic!("{path}: run oracle/bin/prim_bench first"));
    occt_topo::brep_tools::read(&text).unwrap().shape
}

fn main() {
    let a = Ax2::new(Pnt::new(1., 2., 3.), Dir::new(0.2, 0.3, 0.9).unwrap(), Dir::new(1., 0., 0.).unwrap()).unwrap();
    let poly = read("prim_bench_polygon.brep");
    let disk = read("prim_bench_disk.brep");
    let slot = read("prim_bench_slot.brep");
    let (px, pz) = ([2., 3., 2.5, 4., 3.], [0., 1., 2., 3., 4.]);
    let poles = (0..5).map(|i| Pnt::new(px[i], 0., pz[i])).collect();
    let mer: HCurve =
        Arc::new(Curve::BSpline(BSplineCurve::new(poles, vec![0., 0.4, 1.], vec![4, 1, 4], 3, false).unwrap()));

    const N: usize = 2000;
    let f = |i: usize| i as f64;
    report("box", N, || {
        for i in 0..N {
            black_box(MakeBox::from_axes(a, 1. + f(i) * 1e-4, 2., 3.).solid().unwrap());
        }
    });
    report("wedge", N, || {
        for i in 0..N {
            black_box(MakeWedge::from_axes_general(a, 4. + f(i) * 1e-4, 2., 3., 1., 0.5, 3., 2.5).solid().unwrap());
        }
    });
    report("cylinder", N, || {
        for i in 0..N {
            black_box(M::cylinder_axes(a, 1. + f(i) * 1e-4, 2.).solid().unwrap());
        }
    });
    report("cylinder_ang", N, || {
        for i in 0..N {
            black_box(M::cylinder_axes_angle(a, 1. + f(i) * 1e-4, 2., 3.).unwrap().solid().unwrap());
        }
    });
    report("cone", N, || {
        for i in 0..N {
            black_box(M::cone_axes(a, 1. + f(i) * 1e-4, 0.5, 2.).unwrap().solid().unwrap());
        }
    });
    report("sphere", N, || {
        for i in 0..N {
            black_box(M::sphere_axes(a, 1. + f(i) * 1e-4).solid().unwrap());
        }
    });
    report("sphere_zone", N, || {
        for i in 0..N {
            black_box(M::sphere_axes_lat(a, 1. + f(i) * 1e-4, -0.5, 1., Some(4.)).unwrap().solid().unwrap());
        }
    });
    report("torus", N, || {
        for i in 0..N {
            black_box(M::torus_axes(a, 3. + f(i) * 1e-4, 1.).solid().unwrap());
        }
    });
    report("revolution", N, || {
        for i in 0..N {
            black_box(M::revolution(Some(a), mer.clone(), Some((0.1, 0.9 - f(i) * 1e-5)), None).unwrap().solid().unwrap());
        }
    });
    report("prism_poly", N, || {
        for i in 0..N {
            black_box(MakePrism::new(&poly, &Vec3::new(1., 2., 5. + f(i) * 1e-4), false, true).unwrap().shape);
        }
    });
    report("prism_disk", N, || {
        for i in 0..N {
            black_box(MakePrism::new(&disk, &Vec3::new(1., 2., 5. + f(i) * 1e-4), true, true).unwrap().shape);
        }
    });
    report("prism_wire", N, || {
        for i in 0..N {
            black_box(MakePrism::new(&slot, &Vec3::new(0., 1., 5. + f(i) * 1e-4), false, true).unwrap().shape);
        }
    });
}
