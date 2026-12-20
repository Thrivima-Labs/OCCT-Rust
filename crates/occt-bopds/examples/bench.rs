//! Benchmark for `occt-bopds` matching `oracle/bopds_bench.cpp`
//! (same splitmix64 seed & inputs, single thread, best of 5).

use std::time::Instant;

use occt_bopds::bopalgo::tools::AlgoToolsBOP;
use occt_bopds::bopds::{Iterator as BOPDSIterator, DS};
use occt_bopds::PaveFiller;
use occt_gp::{precision, Ax2, Dir, Pnt};
use occt_inttools::Context;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::{Builder, Shape, ShapeEnum};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * ((self.next() >> 11) as f64 * (1.0 / 9_007_199_254_740_992.0))
    }
}

fn bench(name: &str, iters: usize, mut f: impl FnMut(usize) -> f64) {
    let mut best_ns = f64::MAX;
    let mut sum = 0.0;
    for _ in 0..5 {
        sum = 0.0;
        let t0 = Instant::now();
        for i in 0..iters {
            sum += f(i);
        }
        let ns = t0.elapsed().as_nanos() as f64 / iters as f64;
        if ns < best_ns {
            best_ns = ns;
        }
    }
    println!("{name:<28} {best_ns:10.1} {sum:20.12e}");
}

fn mk_box(x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) -> Shape {
    MakeBox::from_corners(&Pnt::new(x0, y0, z0), &Pnt::new(x1, y1, z1))
        .solid()
        .unwrap()
        .into_shape()
}

fn main() {
    let mut rng = Rng(0xB09D5B37C400001u64);
    const M: usize = 16;
    let off: Vec<f64> = (0..M).map(|_| 0.25 + 0.5 * rng.uniform(0.0, 1.0)).collect();

    let box_a = mk_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0);
    let box_bs: Vec<Shape> = off
        .iter()
        .map(|&o| mk_box(o, o, o, o + 1.0, o + 1.0, o + 1.0))
        .collect();
    let box_far = mk_box(5.0, 5.0, 5.0, 6.0, 6.0, 6.0);
    let box_c = mk_box(-1.0, -1.0, 0.0, 1.0, 1.0, 1.0);
    let cyl = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, -0.5), Dir::new(0.0, 0.0, 1.0).unwrap()),
        0.3,
        2.0,
    )
    .solid()
    .unwrap()
    .into_shape();

    // 1. DS::Init + Iterator::Prepare
    bench("DS::Init+Iter::Prepare", 200, |i| {
        let mut ds = DS::new();
        ds.set_arguments(vec![box_a.clone(), box_bs[i % M].clone()]);
        ds.init(precision::confusion());
        let mut it = BOPDSIterator::new();
        let mut ctx = Context::new();
        it.prepare(&ds, Some(&mut ctx), false, 0.0);
        let pairs = it.collect_pairs(&ds, ShapeEnum::Face, ShapeEnum::Face);
        (ds.nb_source_shapes() + pairs.len()) as f64
    });

    // 2. PaveFiller box-box overlap
    bench("PaveFiller::box_box", 50, |i| {
        let mut pf = PaveFiller::new();
        pf.set_run_parallel(false);
        pf.set_arguments(vec![box_a.clone(), box_bs[i % M].clone()]);
        pf.perform();
        let ds = pf.ds();
        (ds.nb_shapes() + ds.interf_ff().len() + ds.interf_ef().len()) as f64
    });

    // 3. PaveFiller cylinder through box
    bench("PaveFiller::cyl_box", 50, |_| {
        let mut pf = PaveFiller::new();
        pf.set_run_parallel(false);
        pf.set_arguments(vec![box_c.clone(), cyl.clone()]);
        pf.perform();
        let ds = pf.ds();
        (ds.nb_shapes() + ds.interf_ff().len() + ds.interf_ef().len()) as f64
    });

    // 4. PaveFiller disjoint boxes
    bench("PaveFiller::disjoint", 200, |_| {
        let mut pf = PaveFiller::new();
        pf.set_run_parallel(false);
        pf.set_arguments(vec![box_a.clone(), box_far.clone()]);
        pf.perform();
        pf.ds().nb_shapes() as f64
    });

    // 5. BOPAlgo_Tools::IntersectVertices
    let bb = Builder;
    let mv: Vec<_> = (0..40)
        .map(|_| {
            let x = rng.uniform(0.0, 1.0);
            let y = rng.uniform(0.0, 1.0);
            let z = rng.uniform(0.0, 1.0);
            (bb.make_vertex(&Pnt::new(x, y, z), precision::confusion()), 0.25)
        })
        .collect();
    bench("Tools::IntersectVertices", 200, |_| {
        let chains = AlgoToolsBOP::intersect_vertices(&mv, 0.0);
        chains.len() as f64
    });
}
