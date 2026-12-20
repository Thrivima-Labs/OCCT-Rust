//! Benchmark pair for `occt-bop` matching `oracle/bop_bench.cpp`.

use std::time::Instant;

use occt_bop::{Bop, Operation};
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::volume_properties;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::Shape;

fn mk_box(x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) -> Shape {
    MakeBox::from_corners(&Pnt::new(x0, y0, z0), &Pnt::new(x1, y1, z1))
        .solid()
        .unwrap()
        .into_shape()
}

fn mk_cyl(ox: f64, oy: f64, oz: f64, r: f64, h: f64) -> Shape {
    let ax = Ax2::from_pnt_dir(Pnt::new(ox, oy, oz), Dir::new(0.0, 0.0, 1.0).unwrap());
    MakeOneAxis::cylinder_axes(ax, r, h)
        .solid()
        .unwrap()
        .into_shape()
}

fn run_bop(a: &Shape, b: &Shape, op: Operation) -> f64 {
    let mut bop = Bop::new();
    bop.set_run_parallel(false);
    bop.set_operation(op);
    bop.add_argument(a.clone());
    bop.add_tool(b.clone());
    bop.perform();
    volume_properties(bop.shape(), false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0)
}

fn bench<F: Fn() -> f64>(name: &str, iters: usize, f: F) {
    let mut checksum = f();
    let mut best_ns = f64::MAX;
    for _ in 0..5 {
        let t0 = Instant::now();
        let mut sum = 0.0;
        for _ in 0..iters {
            sum += f();
        }
        let ns = t0.elapsed().as_secs_f64() * 1e9 / (iters as f64);
        if ns < best_ns {
            best_ns = ns;
            checksum = sum;
        }
    }
    println!("{name:<24} {best_ns:12.1} ns/op   checksum={checksum:.6e}");
}

fn main() {
    let b1 = mk_box(0.0, 0.0, 0.0, 10.0, 10.0, 10.0);
    let b2 = mk_box(5.0, 5.0, 5.0, 15.0, 15.0, 15.0);
    let box_h = mk_box(-5.0, -5.0, 0.0, 5.0, 5.0, 10.0);
    let cyl_h = mk_cyl(0.0, 0.0, -2.0, 2.5, 14.0);

    let iters = 20;
    bench("box_box_fuse", iters, || run_bop(&b1, &b2, Operation::Fuse));
    bench("box_box_cut", iters, || run_bop(&b1, &b2, Operation::Cut));
    bench("box_box_common", iters, || run_bop(&b1, &b2, Operation::Common));
    bench("cyl_box_cut", iters, || run_bop(&box_h, &cyl_h, Operation::Cut));
    bench("cyl_box_fuse", iters, || run_bop(&box_h, &cyl_h, Operation::Fuse));
    bench("cyl_box_common", iters, || run_bop(&box_h, &cyl_h, Operation::Common));
}
