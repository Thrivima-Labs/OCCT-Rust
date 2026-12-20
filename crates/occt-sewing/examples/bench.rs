//! Timing of occt-sewing's workloads in Rust, the Rust side of oracle/sewing_bench.cpp.
//! Same inputs, single thread, best of 5 runs; prints `name ns/op checksum`.
//!
//!   cargo run --release -p occt-sewing --example bench
use std::time::Instant;

use occt_gp::XYZ;
use occt_sewing::cell_filter::{CellFilter, VertexInspector};
use occt_sewing::{Quilt, Sewing};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Shape, ShapeEnum, Vertex};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn uniform(&mut self, a: f64, b: f64) -> f64 {
        let u = (self.next() >> 11) as f64 * (1.0 / (1u64 << 53) as f64);
        a + (b - a) * u
    }
}

fn best<F: FnMut() -> f64>(mut f: F) -> (f64, f64) {
    let mut best_t = f64::INFINITY;
    let mut cs = 0.0;
    for _ in 0..5 {
        let t0 = Instant::now();
        cs = f();
        let dt = t0.elapsed().as_nanos() as f64;
        if dt < best_t {
            best_t = dt;
        }
    }
    (best_t, cs)
}

fn report<F: FnMut() -> f64>(name: &str, n: usize, f: F) {
    let (t, cs) = best(f);
    println!("{name:<14} {:>11.1} ns/op  checksum {cs:.17}", t / n as f64);
}

fn sew_checksum(sew: &Sewing, res: &Shape) -> f64 {
    let mut cs = sew.nb_free_edges() as f64 * 1.0
        + sew.nb_multiple_edges() as f64 * 100.0
        + sew.nb_contigous_edges() as f64 * 1000.0
        + sew.nb_degenerated_shapes() as f64 * 10.0
        + sew.nb_deleted_faces() as f64 * 0.1;
    if !res.is_null() {
        let mut m = IndexedMapOfShape::new();
        top_exp::map_shapes(res, ShapeEnum::Face, &mut m);
        cs += m.extent() as f64 * 0.01;
        m.clear();
        top_exp::map_shapes(res, ShapeEnum::Edge, &mut m);
        cs += m.extent() as f64 * 0.001;
        m.clear();
        top_exp::map_shapes(res, ShapeEnum::Vertex, &mut m);
        for i in 1..=m.extent() {
            cs += bt::tolerance_vertex(&Vertex::from_shape_unchecked(m.find_key(i).clone()));
        }
    }
    cs
}

fn main() {
    let path = "goldens/sewing_bench.brep";
    let text = std::fs::read_to_string(path)
        .expect("run oracle/bin/sewing_bench first to generate goldens/sewing_bench.brep");
    let root = occt_shapediff::read_text(&text).expect("read bench brep");
    let all: Vec<Shape> = TIter::of(&root).collect();
    const N: usize = 16;
    const TOL: f64 = 1e-4;
    let texts: Vec<String> = all.iter().map(occt_shapediff::brep_write::write).collect();

    let bench_sew = |name: &str, group: usize, nonmanifold: bool, reps: usize| {
        let mut best_t = f64::INFINITY;
        let mut cs = 0.0;
        for _ in 0..5 {
            let mut copies = Vec::with_capacity(N * reps);
            for _ in 0..reps {
                for i in 0..N {
                    copies.push(occt_shapediff::read_text(&texts[group * N + i]).expect("read copy"));
                }
            }
            let mut c = 0.0;
            let t0 = Instant::now();
            for s in &copies {
                let mut sew = Sewing::new(TOL, true, true, true, nonmanifold);
                for ch in TIter::of(s) {
                    sew.add(&ch).expect("add");
                }
                sew.perform().expect("perform");
                c += sew_checksum(&sew, sew.sewed_shape());
            }
            let dt = t0.elapsed().as_nanos() as f64;
            if dt < best_t {
                best_t = dt;
            }
            cs = c;
        }
        println!("{name:<14} {:>11.1} ns/op  checksum {cs:.17}", best_t / (N * reps) as f64);
    };

    bench_sew("sew_box", 0, false, 8);
    bench_sew("sew_cyl", 1, false, 8);
    bench_sew("sew_sphere", 2, false, 8);
    bench_sew("sew_torus", 3, false, 8);
    bench_sew("sew_box_nm", 0, true, 8);

    // quilt_box
    {
        let reps = 64;
        report("quilt_box", N * reps, || {
            let mut cs = 0.0;
            for _ in 0..reps {
                for i in 0..N {
                    let mut q = Quilt::new();
                    for ch in TIter::of(&all[4 * N + i]) {
                        q.add(&ch).expect("add");
                    }
                    let res = q.shells().expect("shells");
                    let mut m = IndexedMapOfShape::new();
                    top_exp::map_shapes(&res, ShapeEnum::Shell, &mut m);
                    cs += m.extent() as f64;
                    m.clear();
                    top_exp::map_shapes(&res, ShapeEnum::Face, &mut m);
                    cs += m.extent() as f64 * 0.01;
                }
            }
            cs
        });
    }

    // cell_filter: pure splitmix64 points (500 pts + 500 box queries per batch)
    {
        let mut r = Rng(0x5e31cf);
        let npts = 500;
        let nq = 500;
        let reps = 20;
        let ctol = 0.05;
        let pts: Vec<XYZ> =
            (0..npts).map(|_| XYZ::new(r.uniform(-1.0, 1.0), r.uniform(-1.0, 1.0), r.uniform(-1.0, 1.0))).collect();
        let qs: Vec<XYZ> =
            (0..nq).map(|_| XYZ::new(r.uniform(-1.0, 1.0), r.uniform(-1.0, 1.0), r.uniform(-1.0, 1.0))).collect();
        report("cell_filter", reps * nq, || {
            let mut cs = 0.0;
            for _ in 0..reps {
                let mut ins = VertexInspector::new(ctol);
                let mut cf = CellFilter::new(ctol);
                for (i, p) in pts.iter().enumerate() {
                    ins.add(*p);
                    cf.add((i + 1) as i32, p);
                }
                for q in &qs {
                    let pmin = VertexInspector::shift(q, -ctol);
                    let pmax = VertexInspector::shift(q, ctol);
                    ins.clear_res_list();
                    ins.set_current(*q);
                    cf.inspect_box(&pmin, &pmax, &mut ins);
                    for &idx in ins.res_ind() {
                        cs += idx as f64;
                    }
                }
            }
            cs
        });
    }
}
