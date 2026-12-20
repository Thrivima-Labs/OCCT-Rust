//! Timing of occt-check, the Rust side of oracle/check_bench.cpp (same workloads on the same shapes; see there).
//! Prints `name ns/op checksum`, best of 5 runs.
//!
//!   oracle/bin/check_bench (writes goldens/check_bench.brep), then
//!   cargo run --release -p occt-check --example bench
use occt_check::{Analyzer, EdgeCheck};
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::topods::Iterator as TIterator;
use occt_topo::{top_exp, Edge, Shape, ShapeEnum};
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
    println!("{name:<15} {:>10.1} ns/op  checksum {cs:?}", t / n as f64);
}

fn main() {
    let path = format!("{}/../../goldens/check_bench.brep", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|_| panic!("{path}: run oracle/bin/check_bench first"));
    let s = occt_topo::brep_tools::read(&text).unwrap().shape;
    let mut shapes: Vec<Shape> = Vec::new();
    let mut it = TIterator::new(&s, true, true);
    while it.more() {
        shapes.push(it.value().clone());
        it.next();
    }
    let mut edges: Vec<Edge> = Vec::new();
    for sh in &shapes {
        let mut m = IndexedMapOfShape::new();
        top_exp::map_shapes(sh, ShapeEnum::Edge, &mut m);
        edges.extend(m.iter().map(|e| Edge::from_shape_unchecked(e.clone())));
    }
    let analyze = |geom: bool| {
        let mut cs = 0.0;
        for (i, sh) in shapes.iter().enumerate() {
            let an = Analyzer::new(sh, geom).expect("analyzer");
            cs += (i + 1) as f64 * if an.is_valid_shape().expect("IsValid") { 1.0 } else { 0.0 };
            if let Some(r) = an.result(sh) {
                cs += r.status().iter().map(|s| *s as i32 as f64).sum::<f64>();
            }
        }
        cs
    };
    report("analyzer", shapes.len(), || analyze(true));
    report("analyzer_topo", shapes.len(), || analyze(false));
    report("edge_tolerance", edges.len(), || {
        let mut cs = 0.0;
        for e in &edges {
            cs += EdgeCheck::new(e).expect("edge").tolerance().expect("tolerance");
        }
        cs
    });
}
