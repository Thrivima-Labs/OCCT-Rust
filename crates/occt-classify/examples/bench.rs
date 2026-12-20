//! Timing of occt-classify, the Rust side of oracle/classify_bench.cpp (same workloads on the same shapes; see
//! there). Prints `name ns/op checksum`, best of 5 runs.
//!
//!   oracle/bin/classify_bench (writes goldens/classify_bench.brep), then
//!   cargo run --release -p occt-classify --example bench
use occt_bnd::BndBox;
use occt_classify::brep_class::FaceClassifier;
use occt_classify::brep_class3d::SolidClassifier;
use occt_classify::fclass2d::FClass2d;
use occt_gp::{Pnt, Pnt2d};
use occt_topo::top_abs::{ShapeEnum, State};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::topods::{Face, Shape};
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
    println!("{name:<15} {:>10.1} ns/op  checksum {cs}", t / n as f64);
}

fn code(s: State) -> f64 {
    match s {
        State::In => 0.0,
        State::Out => 1.0,
        State::On => 2.0,
        State::Unknown => 3.0,
    }
}

fn grid(a: f64, b: f64, i: usize, n: usize) -> f64 {
    a + (b - a) * (i as f64 + 0.5) / n as f64
}

fn main() {
    let path = format!("{}/../../goldens/classify_bench.brep", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|_| panic!("{path}: run oracle/bin/classify_bench first"));
    let s = occt_topo::brep_tools::read(&text).unwrap().shape;
    let mut sols: Vec<Shape> = Vec::new();
    let mut ex = Explorer::find(&s, ShapeEnum::Solid);
    while ex.more() {
        sols.push(ex.current().clone());
        ex.next();
    }
    let mut fm = IndexedMapOfShape::new();
    top_exp::map_shapes(&s, ShapeEnum::Face, &mut fm);
    let faces: Vec<Face> = fm.iter().map(|f| Face::from_shape_unchecked(f.clone())).collect();
    let uvb: Vec<[f64; 4]> = faces
        .iter()
        .map(|f| {
            let (u1, u2, v1, v2) = occt_bnd::brep_bnd_lib::uv_bounds(f).unwrap();
            let (du, dv) = (0.1 * (u2 - u1), 0.1 * (v2 - v1));
            [u1 - du, u2 + du, v1 - dv, v2 + dv]
        })
        .collect();
    let boxes: Vec<[f64; 6]> = sols
        .iter()
        .map(|so| {
            let mut b = BndBox::default();
            occt_bnd::brep_bnd_lib::add(so, &mut b, true).unwrap();
            let (x0, y0, z0, x1, y1, z1) = b.get().unwrap();
            let (dx, dy, dz) = (0.1 * (x1 - x0), 0.1 * (y1 - y0), 0.1 * (z1 - z0));
            [x0 - dx, x1 + dx, y0 - dy, y1 + dy, z0 - dz, z1 + dz]
        })
        .collect();
    eprintln!("{} solids, {} faces", sols.len(), faces.len());

    report("fclass2d_init", faces.len(), || {
        let mut s = 0.0;
        for f in &faces {
            s += code(FClass2d::new(f, 1e-7).unwrap().perform_infinite_point().unwrap());
        }
        s
    });
    let fcs: Vec<FClass2d> = faces.iter().map(|f| FClass2d::new(f, 1e-7).unwrap()).collect();
    report("fclass2d", 64 * faces.len(), || {
        let mut s = 0.0;
        for (k, c) in fcs.iter().enumerate() {
            let b = &uvb[k];
            for i in 0..8 {
                for j in 0..8 {
                    let p = Pnt2d::new(grid(b[0], b[1], i, 8), grid(b[2], b[3], j, 8));
                    s += (i * 8 + j + 1) as f64 * code(c.perform(&p, true).unwrap());
                }
            }
        }
        s
    });
    report("face_classify", 16 * faces.len(), || {
        let mut s = 0.0;
        for (k, f) in faces.iter().enumerate() {
            let b = &uvb[k];
            for i in 0..4 {
                for j in 0..4 {
                    let mut fc = FaceClassifier::new();
                    let p = Pnt2d::new(grid(b[0], b[1], i, 4), grid(b[2], b[3], j, 4));
                    fc.perform(f, &p, 1e-7, false, 0.1).unwrap();
                    s += (i * 4 + j + 1) as f64 * code(fc.state());
                }
            }
        }
        s
    });
    report("solid_init", sols.len(), || {
        let mut s = 0.0;
        for so in &sols {
            let _sc = SolidClassifier::new(so).unwrap();
            s += 1.0;
        }
        s
    });
    report("solid_classify", 64 * sols.len(), || {
        let mut s = 0.0;
        for (k, so) in sols.iter().enumerate() {
            let mut sc = SolidClassifier::new(so).unwrap();
            let b = &boxes[k];
            let mut n = 0;
            for i in 0..4 {
                for j in 0..4 {
                    for l in 0..4 {
                        let p = Pnt::new(grid(b[0], b[1], i, 4), grid(b[2], b[3], j, 4), grid(b[4], b[5], l, 4));
                        sc.perform(&p, 1e-7).unwrap();
                        n += 1;
                        s += n as f64 * code(sc.state());
                    }
                }
            }
        }
        s
    });
}
