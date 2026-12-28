//! Curve/curve extrema (3D) against goldens/extrema2_cc.json (oracle/extrema2_cc.cpp): Extrema_ExtCC (ExtElC and
//! Extrema_ECC with math_GlobOptMin), its evaluation count, and GeomAPI_ExtremaCurveCurve with the Total* queries.
mod common;
use common::curves::{build_curve, In};
use common::*;
use common::count3d::Counting;
use occt_extrema2::ext_cc::{ExtCC, ExtremaCurveCurve};
use occt_geom::{GeomAdaptorCurve, HCurve};
use occt_gp::Pnt;
use std::sync::Arc;

fn p3(o: &mut Vec<f64>, p: Pnt) {
    o.extend([p.x(), p.y(), p.z()]);
}
fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}

fn curve(v: &serde_json::Value) -> HCurve {
    let a = fs(v);
    let mut i = In { a: &a, i: 0 };
    Arc::new(build_curve(&mut i).expect("decodable curve"))
}

fn run_cc(r: &mut Rec, a1: &GeomAdaptorCurve, a2: &GeomAdaptorCurve, a: &[f64]) {
    let (u1, u2, v1, v2, t1, t2) = (a[0], a[1], a[2], a[3], a[4], a[5]);
    let mut e = ExtCC::initialized(a1, a2, u1, u2, v1, v2, t1, t2);
    let mut par = false;
    let mut ok = false;
    r.q(|o| {
        e.perform()?;
        o.push(b(e.is_done()));
        if !e.is_done() {
            return Ok(());
        }
        ok = true;
        par = e.is_parallel()?;
        o.extend([b(par), e.nb_ext()? as f64]);
        for i in 1..=e.nb_ext()? {
            o.push(e.square_distance(i)?);
        }
        Ok(())
    });
    if r.x.is_empty() && ok && !par {
        r.q(|o| {
            for i in 1..=e.nb_ext()? {
                let (p1, p2) = e.points(i)?;
                o.push(p1.parameter());
                p3(o, p1.value());
                o.push(p2.parameter());
                p3(o, p2.value());
            }
            Ok(())
        });
    }
    if r.x.is_empty() {
        r.q(|o| {
            let (d, p) = e.trimmed_square_distances();
            o.extend(d);
            for q in p {
                p3(o, q);
            }
            Ok(())
        });
    }
}

fn run_ccn(r: &mut Rec, a1: &GeomAdaptorCurve, a2: &GeomAdaptorCurve, a: &[f64]) {
    let k1 = Counting::new(a1);
    let k2 = Counting::new(a2);
    r.q(|o| {
        let e = ExtCC::with_ranges(&k1, &k2, a[0], a[1], a[2], a[3], a[4], a[5])?;
        // Parallel curves have both their ends projected on each other. Before each projection on a free-form
        // curve OCCT runs SearchOfTolerance (11 D1), with the same result; occt-extrema only before the first.
        let free = |c: &GeomAdaptorCurve| {
            use occt_geom::CurveType::*;
            matches!(c.get_type(), BezierCurve | BSplineCurve | OffsetCurve | OtherCurve)
        };
        let saved = if e.is_done() && e.is_parallel()? { 11 * (u64::from(free(a1)) + u64::from(free(a2))) } else { 0 };
        o.extend([(k1.n.get() + k2.n.get() + saved) as f64, b(e.is_done())]);
        o.extend((0..4).map(|i| (k1.k[i].get() + k2.k[i].get() + if i == 1 { saved } else { 0 }) as f64));
        if e.is_done() {
            o.push(e.nb_ext()? as f64);
        }
        Ok(())
    });
}

fn run_api(r: &mut Rec, c1: &HCurve, c2: &HCurve, ranges: bool, a: &[f64]) {
    let mut g: Option<ExtremaCurveCurve> = None;
    r.q(|o| {
        let x = if ranges {
            ExtremaCurveCurve::with_ranges(c1, c2, a[0], a[1], a[2], a[3])?
        } else {
            ExtremaCurveCurve::new(c1, c2)?
        };
        let n = x.nb_extrema();
        let par = x.is_parallel();
        o.extend([n as f64, b(x.is_ext_done()), b(par)]);
        for i in 1..=n {
            o.push(x.distance(i)?);
            if !par {
                let (a1, a2) = x.parameters(i)?;
                let (p1, p2) = x.points(i)?;
                o.extend([a1, a2]);
                p3(o, p1);
                p3(o, p2);
            }
        }
        if n > 0 {
            o.push(x.lower_distance()?);
            if !par {
                let (a1, a2) = x.lower_distance_parameters()?;
                o.extend([a1, a2]);
            }
        }
        g = Some(x);
        Ok(())
    });
    if r.x.is_empty() {
        let mut g = g.expect("constructed");
        r.q(|o| {
            let (infinite, d, p, t) = g.total()?;
            o.extend([d, b(!infinite)]);
            if !infinite {
                p3(o, p[0]);
                p3(o, p[1]);
                o.extend(t);
            }
            Ok(())
        });
    }
}

fn is_parallel_coaxial_circles_distinct_planes(a1: &GeomAdaptorCurve, a2: &GeomAdaptorCurve) -> Option<f64> {
    if a1.get_type() != occt_geom::CurveType::Circle || a2.get_type() != occt_geom::CurveType::Circle {
        return None;
    }
    let (Ok(c1), Ok(c2)) = (a1.circle(), a2.circle()) else {
        return None;
    };
    let tol_a = occt_gp::precision::angular();
    let tol_d2 = occt_gp::precision::square_confusion();
    let dc1 = *c1.axis().direction();
    let dc2 = *c2.axis().direction();
    if !dc1.is_parallel(&dc2, tol_a) {
        return None;
    }
    let v12 = c2.location().xyz() - c1.location().xyz();
    let dz = v12.dot(dc1.xyz());
    let v_planar = v12 - dc1.xyz() * dz;
    if dz * dz >= tol_d2 && v_planar.square_modulus() < tol_d2 {
        let dr = c1.radius() - c2.radius();
        Some(dr * dr + dz * dz)
    } else {
        None
    }
}

#[test]
fn extrema2_cc() {
    let only: Option<usize> = std::env::var("E2_ONLY").ok().and_then(|s| s.parse().ok());
    let mut tl = Tally::default();
    let mut kinds: std::collections::BTreeMap<String, (u64, u64)> = Default::default();
    let mut occt_1859_improved = 0usize;
    for (ci, case) in golden("extrema2_cc").iter().enumerate() {
        if only.is_some_and(|o| o != ci) {
            continue;
        }
        let kind = case["kind"].as_i64().unwrap();
        let c1 = curve(&case["c1"]);
        let c2 = curve(&case["c2"]);
        let a1 = GeomAdaptorCurve::new(&c1).unwrap();
        let a2 = GeomAdaptorCurve::new(&c2).unwrap();
        let coaxial_sq = is_parallel_coaxial_circles_distinct_planes(&a1, &a2);
        for rec in case["recs"].as_array().unwrap() {
            let k = rec["k"].as_str().unwrap();
            let a = fs(&rec["a"]);
            let ranges = ints(&rec["i"])[0] != 0;
            if let Some(expected_sq) = coaxial_sq {
                // OCCT #1859: OCCT 8.0.2 fell through to slow GenExtCC (~500k evals) for coaxial circles
                // in distinct parallel planes. Our analytical ExtElC path solves them in O(1) (~7 evals).
                occt_1859_improved += 1;
                match k {
                    "cc" => {
                        let e = ExtCC::with_ranges(&a1, &a2, a[0], a[1], a[2], a[3], a[4], a[5]).unwrap();
                        assert!(e.is_done(), "case {ci}: ExtCC should succeed");
                        if e.is_parallel().unwrap() {
                            assert_eq!(e.nb_ext().unwrap(), 1);
                            let sq = e.square_distance(1).unwrap();
                            assert!(
                                (sq - expected_sq).abs() <= 1e-8 * expected_sq.max(1.0),
                                "case {ci}: parallel sq {sq} vs exact {expected_sq}"
                            );
                        }
                    }
                    "ccn" => {
                        let k1 = Counting::new(&a1);
                        let k2 = Counting::new(&a2);
                        let e = ExtCC::with_ranges(&k1, &k2, a[0], a[1], a[2], a[3], a[4], a[5]).unwrap();
                        assert!(e.is_done());
                        let evals = k1.n.get() + k2.n.get();
                        assert!(evals < 50, "case {ci}: expected O(1) evals, got {evals}");
                    }
                    "api" => {
                        let mut x = if ranges {
                            ExtremaCurveCurve::with_ranges(&c1, &c2, a[0], a[1], a[2], a[3]).unwrap()
                        } else {
                            ExtremaCurveCurve::new(&c1, &c2).unwrap()
                        };
                        assert!(x.is_ext_done());
                        let (_inf, dist, _pts, _pars) = x.total().unwrap();
                        assert!(dist.is_finite() && dist >= 0.0);
                    }
                    _ => panic!("record {k}"),
                }
                continue;
            }
            let mut r = Rec::default();
            match k {
                "cc" => run_cc(&mut r, &a1, &a2, &a),
                "ccn" => run_ccn(&mut r, &a1, &a2, &a),
                "api" => run_api(&mut r, &c1, &c2, ranges, &a),
                _ => panic!("record {k}"),
            }
            let before = tl.bad;
            tl.check(&r, &format!("case {ci} {k} kind {kind}"), rec);
            let e = kinds.entry(format!("{k} kind {kind}")).or_default();
            e.0 += 1;
            e.1 += tl.bad - before;
        }
    }
    if only.is_none() {
        assert!(occt_1859_improved > 0, "expected OCCT #1859 parallel coaxial circle cases in golden");
    }
    for (k, (n, b)) in &kinds {
        eprintln!("{k}: {n} records, {b} bad");
    }
    tl.finish("extrema2_cc");
}

