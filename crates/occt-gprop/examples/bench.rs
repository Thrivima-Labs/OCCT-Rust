//! Timing of occt-gprop, the Rust side of oracle/gprop_bench.cpp: the same shapes (read from the .brep texts in
//! goldens/gprop.json), the same workloads and kinds, ns per shape, best of 5 rounds, and the same checksum.
//!
//!   cargo run -p occt-gprop --release --example bench
//!   make -C oracle bin/gprop_bench && oracle/bin/gprop_bench

use std::time::Instant;

use occt_gprop::*;
use occt_topo::topods::Shape;

fn best(mut f: impl FnMut()) -> f64 {
    let mut b = f64::MAX;
    for _ in 0..5 {
        let t0 = Instant::now();
        f();
        let ns = t0.elapsed().as_nanos() as f64;
        if ns < b {
            b = ns;
        }
    }
    b
}

fn kind_of(n: &str) -> &str {
    n.trim_end_matches(|c: char| c.is_ascii_digit())
}

fn main() {
    let cases = occt_testkit::golden("gprop");
    let mut order: Vec<String> = Vec::new();
    let mut kinds: std::collections::HashMap<String, Vec<Shape>> = Default::default();
    for c in &cases {
        let name = c["name"].as_str().unwrap();
        let k = kind_of(name);
        if ["loft", "prism_curved2_", "revol2_", "prism_raw"].contains(&k) {
            continue;
        }
        let s = occt_topo::brep_tools::read(c["brep"].as_str().unwrap())
            .expect("brep")
            .shape;
        if !kinds.contains_key(k) {
            order.push(k.to_string());
        }
        kinds.entry(k.to_string()).or_default().push(s);
    }
    println!(
        "{:<16} {:>10} {:>10} {:>10} {:>10} {:>10} {:>10}  checksum",
        "kind", "lin", "surf", "surf_eps", "vol", "vol_eps", "gk"
    );
    for k in &order {
        let v = &kinds[k];
        let n = v.len() as f64;
        let mut sum = 0.0f64;
        let mut t = [0.0f64; 6];
        t[0] = best(|| {
            for s in v {
                sum += linear_properties(s, false).unwrap().mass();
            }
        });
        t[1] = best(|| {
            for s in v {
                sum += surface_properties(s, false).unwrap().mass();
            }
        });
        t[2] = best(|| {
            for s in v {
                sum += surface_properties_eps(s, 1e-5, false).unwrap().0.mass();
            }
        });
        t[3] = best(|| {
            for s in v {
                sum += volume_properties(s, false, false).unwrap().mass();
            }
        });
        t[4] = best(|| {
            for s in v {
                sum += volume_properties_eps(s, 1e-5, false, false)
                    .unwrap()
                    .0
                    .mass();
            }
        });
        t[5] = best(|| {
            for s in v {
                sum += volume_properties_gk(s, 1e-6, false, false, true, true, false)
                    .unwrap()
                    .0
                    .mass();
            }
        });
        println!(
            "{:<16} {:>10.0} {:>10.0} {:>10.0} {:>10.0} {:>10.0} {:>10.0}  {:?}",
            k,
            t[0] / n,
            t[1] / n,
            t[2] / n,
            t[3] / n,
            t[4] / n,
            t[5] / n,
            sum
        );
    }
}
