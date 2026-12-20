//! Benchmark against OCCT 8.0.2 (pair: oracle/extrema2_bench.cpp): Extrema_ExtCC on the 510 curve pairs of
//! goldens/extrema2_cc.json with each "cc" record's ranges and tolerances. Prints "<op> <ns/op> <checksum>", best
//! of 5 runs. Also Extrema_ExtCS and Extrema_ExtSS on the first "cs" / "ss" record of every case of
//! goldens/extrema2_cs.json / extrema2_ss.json (pair: `E2_BENCH=1 oracle/bin/extrema2_cs` / `extrema2_ss`, which
//! print their timing on stderr). `cargo run --release -p occt-extrema2 --example bench`
use occt_extrema2::brep_extrema::DistShapeShape;
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_extrema2::ext_cc::ExtCC;
use occt_extrema2::ext_cs::ExtCS;
use occt_extrema2::ext_ss::ExtSS;
use occt_extrema2::int_cs::HInter;
use occt_geom::{BSplineCurve, Curve, GeomAdaptorCurve, HCurve};
use occt_gp::Pnt;
use std::sync::Arc;
use std::time::Instant;

#[path = "../tests/common/curves.rs"]
mod curves;

struct Job {
    c1: HCurve,
    c2: HCurve,
    a: Vec<f64>,
}

fn bench(name: &str, reps: usize, jobs: &[Job], f: impl Fn(&Job) -> f64) {
    let (mut best, mut sum) = (f64::MAX, 0.0);
    for _ in 0..5 {
        let t0 = Instant::now();
        let mut s = 0.0;
        for _ in 0..reps {
            for j in jobs {
                s += f(j);
            }
        }
        let ns = t0.elapsed().as_nanos() as f64 / (reps * jobs.len()) as f64;
        best = best.min(ns);
        sum = s;
    }
    println!("{name:<30} {best:>11.0}  {sum:.17e}");
}

fn main() {
    let (mut elem, mut ecc) = (Vec::new(), Vec::new());
    for case in occt_testkit::golden("extrema2_cc") {
        let curve = |v: &serde_json::Value| -> HCurve {
            let a = occt_testkit::fs(v);
            Arc::new(curves::build_curve(&mut curves::In { a: &a, i: 0 }).expect("curve"))
        };
        let rec = case["recs"].as_array().unwrap().iter().find(|r| r["k"] == "cc").unwrap();
        let j = Job { c1: curve(&case["c1"]), c2: curve(&case["c2"]), a: occt_testkit::fs(&rec["a"]) };
        if case["kind"].as_i64().unwrap() <= 3 {
            elem.push(j);
        } else {
            ecc.push(j);
        }
    }
    let run = |j: &Job| {
        let a1 = GeomAdaptorCurve::new(&j.c1).unwrap();
        let a2 = GeomAdaptorCurve::new(&j.c2).unwrap();
        let a = &j.a;
        match ExtCC::with_ranges(&a1, &a2, a[0], a[1], a[2], a[3], a[4], a[5]) {
            Ok(e) if e.is_done() && e.nb_ext().unwrap() > 0 => e.square_distance(1).unwrap(),
            _ => 0.0,
        }
    };
    bench("ExtCC line/conic, circles", 20, &elem, run);
    bench("ExtCC Extrema_ECC", 1, &ecc, run);

    let face = |t: &str| {
        let shape = occt_topo::brep_tools::read(t).unwrap().shape;
        let ex = occt_topo::Explorer::find(&shape, occt_topo::ShapeEnum::Face);
        let f = occt_topo::Face::from_shape_unchecked(ex.current().clone());
        occt_brepadaptor::BRepAdaptorSurface::new(&f, true).unwrap().to_surface()
    };
    let mut cs = Vec::new();
    for case in occt_testkit::golden("extrema2_cs") {
        let a = occt_testkit::fs(&case["c"]);
        let hc: HCurve = Arc::new(curves::build_curve(&mut curves::In { a: &a, i: 0 }).expect("curve"));
        let b = occt_testkit::fs(&case["b"]);
        let ac = if b[2] != 0.0 { GeomAdaptorCurve::new(&hc).unwrap() } else { GeomAdaptorCurve::with_bounds(&hc, b[0], b[1]).unwrap() };
        let rec = case["recs"].as_array().unwrap().iter().find(|r| r["k"] == "cs").unwrap();
        cs.push((ac, face(case["brep"].as_str().unwrap()), occt_testkit::fs(&rec["a"])));
    }
    bench_once("ExtCS (first cs record)", &cs, |(c, s, a)| match ExtCS::with_ranges(c, s, a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]) {
        Ok(e) if e.is_done() && e.nb_ext().unwrap() > 0 => e.square_distance(1).unwrap(),
        _ => 0.0,
    });
    let mut ss = Vec::new();
    for case in occt_testkit::golden("extrema2_ss") {
        let rec = case["recs"].as_array().unwrap().iter().find(|r| r["k"] == "ss").unwrap();
        ss.push((face(case["brep1"].as_str().unwrap()), face(case["brep2"].as_str().unwrap()), occt_testkit::fs(&rec["a"])));
    }
    bench_once("ExtSS (first ss record)", &ss, |(s1, s2, a)| {
        match ExtSS::with_ranges(s1, s2, [a[0], a[1], a[2], a[3]], [a[4], a[5], a[6], a[7]], a[8], a[9]) {
            Ok(e) if e.is_done() && e.nb_ext().unwrap() > 0 => e.square_distance(1).unwrap(),
            _ => 0.0,
        }
    });

    let mut dss = Vec::new();
    for case in occt_testkit::golden("extrema2_dss").iter().take(60) {
        let s1 = occt_topo::brep_tools::read(case["brep1"].as_str().unwrap()).unwrap().shape;
        let s2 = occt_topo::brep_tools::read(case["brep2"].as_str().unwrap()).unwrap().shape;
        dss.push((s1, s2));
    }
    bench_once("DistShapeShape (first 60)", &dss, |(s1, s2)| match DistShapeShape::new(s1, s2, ExtFlag::MinMax, ExtAlgo::Grad, 1) {
        Ok(d) if d.is_done() => d.value().unwrap_or(0.0),
        _ => 0.0,
    });

    let pole_spline = |e: &[f64]| -> Curve {
        let deg = e[1] as usize;
        let np = e[2] as usize;
        let poles: Vec<Pnt> = (0..np).map(|i| Pnt::new(e[3 + 3 * i], e[4 + 3 * i], e[5 + 3 * i])).collect();
        let nk = np - deg + 1;
        let knots: Vec<f64> = (1..=nk).map(|i| (i - 1) as f64).collect();
        let mut mults = vec![1i32; nk];
        mults[0] = (deg + 1) as i32;
        mults[nk - 1] = (deg + 1) as i32;
        Curve::BSpline(BSplineCurve::new(poles, knots, mults, deg as i32, false).expect("poleSpline"))
    };
    let mut ics = Vec::new();
    for case in occt_testkit::golden("extrema2_ics") {
        let kind = case["kind"].as_i64().unwrap();
        let ca = occt_testkit::fs(&case["c"]);
        let raw = if kind == 5 { pole_spline(&ca) } else { curves::build_curve(&mut curves::In { a: &ca, i: 0 }).expect("curve") };
        let hc: HCurve = Arc::new(raw);
        let bd = occt_testkit::fs(&case["b"]);
        let ac = if bd[2] != 0.0 { GeomAdaptorCurve::new(&hc).unwrap() } else { GeomAdaptorCurve::with_bounds(&hc, bd[0], bd[1]).unwrap() };
        ics.push((ac, face(case["brep"].as_str().unwrap())));
    }
    bench_once("HInter::Perform (576 cases)", &ics, |(c, s)| match HInter::perform(c, s) {
        Ok(h) if h.is_done() && !h.points.is_empty() => h.points[0].w,
        _ => 0.0,
    });
}

fn bench_once<J>(name: &str, jobs: &[J], f: impl Fn(&J) -> f64) {
    let (mut best, mut sum) = (f64::MAX, 0.0);
    for _ in 0..5 {
        let t0 = Instant::now();
        let mut s = 0.0;
        for j in jobs {
            s += f(j);
        }
        best = best.min(t0.elapsed().as_nanos() as f64 / jobs.len() as f64);
        sum = s;
    }
    println!("{name:<30} {best:>11.0}  {sum:.17e}");
}
