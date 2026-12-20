//! Timing of shapediff on the oracle's benchmark pairs (goldens/shapediff.json, bench_*): a compound of 12
//! filleted boxes (312 faces, 672 edges) and one of 60 revolved B-spline profiles (120 faces).
//!
//!   cargo run --release -p occt-shapediff --example bench
//!
//! Reading the texts is timed apart from the comparison. "projected" turns off the shortcut that reports 0 for
//! bit-identical sample sets, so every sample is projected onto the other side.

use occt_shapediff::{compare_named, read_text, Options};
use occt_testkit::golden;
use std::time::Instant;

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

fn main() {
    let runs = 7;
    for c in golden("shapediff") {
        let base = c["base"].as_str().unwrap();
        if !base.starts_with("bench") {
            continue;
        }
        let kind = c["kind"].as_str().unwrap();
        let t = Instant::now();
        let a = read_text(c["a"].as_str().unwrap()).unwrap();
        let b = read_text(c["b"].as_str().unwrap()).unwrap();
        let read_ms = t.elapsed().as_secs_f64() * 1e3 / 2.0;
        for (label, opts) in [
            ("default", Options::default()),
            ("projected", Options { exact_shortcut: false, ..Options::default() }),
            ("no measures", Options { measures: false, ..Options::default() }),
        ] {
            let mut times = Vec::new();
            let mut verdict = "";
            for _ in 0..runs {
                let t = Instant::now();
                let r = compare_named(&a, &b, "A", "B", &opts);
                times.push(t.elapsed().as_secs_f64() * 1e3);
                verdict = r.verdict.name();
            }
            println!(
                "{base:13} {kind:9} faces {:3}  {label:11}: {:7.1} ms (median of {runs}; read {read_ms:.1} ms per shape)  {verdict}",
                c["faces"],
                median(times)
            );
        }
    }
}
