//! Benchmark pair for `oracle/shapefix_bench.cpp`.

use std::time::Instant;

use occt_gp::precision;
use occt_shapeanalysis::shape_extend::WireData;
use occt_shapefix::{
    least_edge_size, ShapeFixRoot, ShapeFixShapeTolerance, ShapeFixWireSegment,
};
use occt_topo::brep_tools;
use occt_topo::{Builder, Orientation, ShapeEnum};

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
        a + (b - a) * ((self.next() >> 11) as f64) * (1.0 / 9_007_199_254_740_992.0)
    }
}

fn bench<F: FnMut() -> f64>(name: &str, n: usize, mut f: F) {
    let mut best_ns = f64::MAX;
    let mut checksum = 0.0;
    for _ in 0..5 {
        let t0 = Instant::now();
        checksum = f();
        let ns = t0.elapsed().as_nanos() as f64 / n as f64;
        if ns < best_ns {
            best_ns = ns;
        }
    }
    println!("{name:<24} {best_ns:10.2} ns/op  {checksum:.17e}");
}

fn main() {
    const N: usize = 1024;
    let mut rng = Rng(0x5F1B_0001);
    let vals: Vec<f64> = (0..N).map(|_| rng.uniform(1e-7, 1e-1)).collect();

    bench("root_limit_tol", N, || {
        let mut r = ShapeFixRoot::new();
        r.set_min_tolerance(1e-6);
        r.set_max_tolerance(1e-2);
        r.set_precision(1e-4);
        let mut sum = 0.0;
        for &v in &vals {
            sum += r.limit_tolerance(v);
        }
        sum
    });

    // Load box brep from goldens/shapefix_core.json so input matches oracle bit-for-bit.
    let g: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../goldens/shapefix_core.json"
        ))
        .unwrap(),
    )
    .unwrap();
    let box_brep = g["cases"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["op"] == "shape_tol")
        .unwrap()["brep"]
        .as_str()
        .unwrap();
    let box_shape = brep_tools::read(box_brep).unwrap().shape;

    bench("least_edge_size", N, || {
        let mut sum = 0.0;
        for _ in 0..N {
            sum += least_edge_size(&box_shape);
        }
        sum
    });

    bench("shape_tol_limit", N, || {
        let st = ShapeFixShapeTolerance::new();
        let mut sum = 0.0;
        for _ in 0..N {
            sum += if st.limit_tolerance(&box_shape, 1e-7, 1e-3, ShapeEnum::Shape) {
                1.0
            } else {
                0.0
            };
        }
        sum
    });

    let b = Builder;
    let v1 = b.make_vertex(&occt_gp::Pnt::new(0.0, 0.0, 0.0), precision::confusion());
    let v2 = b.make_vertex(&occt_gp::Pnt::new(1.0, 0.0, 0.0), precision::confusion());
    let v3 = b.make_vertex(&occt_gp::Pnt::new(1.0, 1.0, 0.0), precision::confusion());
    let e1 = b.make_edge_empty();
    let e2 = b.make_edge_empty();
    let e3 = b.make_edge_empty();
    let _ = b.add(e1.as_shape(), v1.as_shape());
    let _ = b.add(e2.as_shape(), v2.as_shape());
    let _ = b.add(e3.as_shape(), v3.as_shape());
    let mut wd = WireData::new();
    wd.add_edge(&e1, 0);
    wd.add_edge(&e2, 0);
    wd.add_edge(&e3, 0);
    bench("wire_segment_patch", N, || {
        let mut seg = ShapeFixWireSegment::from_wire_data(&wd, Orientation::Forward);
        let mut sum = 0.0;
        for i in 0..N {
            let idx = (i % 3) as i32 + 1;
            seg.set_patch_index(idx, 1, 3, 2, 4);
            seg.define_iu_min(idx, 2);
            seg.define_iu_max(idx, 2);
            let (a, b, c, d) = seg.get_patch_index(idx);
            sum += (a + b + c + d) as f64;
        }
        sum
    });
}
