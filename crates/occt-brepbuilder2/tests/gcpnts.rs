//! GCPnts on GeomAdaptor_Curve / BRepAdaptor_Curve (3D edges) and Geom2dAdaptor_Curve / BRepAdaptor_Curve(E, F)
//! (pcurves) against goldens/brepb2_gcpnts.json (oracle/brepb2_gcpnts.cpp).

use occt_brepadaptor::{BRepAdaptorCurve, CurveAdaptor};
use occt_brepbuilder2::gcpnts::*;
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorCurve, Shape};
use occt_testkit::{fs, golden, Agreement};
use occt_topo::brep::tool as bt;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Edge, Face};
use serde_json::Value;
use std::collections::BTreeMap;

#[derive(Default)]
struct Tally {
    agr: BTreeMap<String, Agreement>,
    ops: usize,
    throws: usize,
    not_done: usize,
    fails: Vec<String>,
}

fn seq(done: bool, n: i32, p: impl Fn(i32) -> f64) -> Vec<f64> {
    let mut r = vec![done as i32 as f64];
    if done {
        r.push(n as f64);
        // Long sequences: every s-th parameter and the last (as the oracle writes them).
        let st = if n > 256 { n / 128 } else { 1 };
        for i in 1..=n {
            if (i - 1) % st == 0 || i == n {
                r.push(p(i));
            }
        }
    }
    r
}
fn seqp(done: bool, n: i32, p: impl Fn(i32) -> f64, q: impl Fn(i32) -> occt_gp::Pnt) -> Vec<f64> {
    let mut r = seq(done, n, p);
    if done && n <= 64 {
        for i in 1..=n {
            let x = q(i);
            r.extend([x.x(), x.y(), x.z()]);
        }
    }
    r
}

fn run<C: GcCurve>(c: &C, op: &Value) -> occt_brepbuilder2::Result<Vec<f64>> {
    let a = fs(&op["a"]);
    let name = op["o"].as_str().unwrap();
    Ok(match name {
        "len" => vec![AbscissaPoint::length_all(c, None)?],
        "lent" => vec![AbscissaPoint::length_all(c, Some(a[0]))?],
        "lenr" => vec![AbscissaPoint::length(c, a[0], a[1], None)?],
        "ap" | "apt" | "apg" | "apgt" => {
            let g = match name {
                "ap" => AbscissaPoint::new(c, a[0], a[1])?,
                "apt" => AbscissaPoint::new_tol(a[0], c, a[1], a[2])?,
                "apg" => AbscissaPoint::with_guess(c, a[0], a[1], a[2])?,
                _ => AbscissaPoint::with_guess_tol(c, a[0], a[1], a[2], a[3])?,
            };
            vec![g.is_done() as i32 as f64, if g.is_done() { g.parameter()? } else { 0.0 }]
        }
        "ua" | "uar" | "uan" | "uanr" => {
            let g = match name {
                "ua" => UniformAbscissa::with_abscissa_all(c, a[0], a[1])?,
                "uar" => UniformAbscissa::with_abscissa(c, a[0], a[1], a[2], a[3])?,
                "uan" => UniformAbscissa::with_nb_points_all(c, a[0] as i32, a[1])?,
                _ => UniformAbscissa::with_nb_points(c, a[0] as i32, a[1], a[2], a[3])?,
            };
            seq(g.is_done(), g.nb_points_raw(), |i| g.parameter(i).unwrap())
        }
        "qua" => {
            let g = QuasiUniformAbscissa::new(c, a[0] as i32, a[1], a[2])?;
            let n = if g.is_done() { g.nb_points()? } else { 0 };
            seq(g.is_done(), n, |i| g.parameter(i).unwrap())
        }
        "ud" | "udr" => {
            let g = if name == "ud" {
                UniformDeflection::new_all(c, a[0], a[1] != 0.)?
            } else {
                UniformDeflection::new(c, a[0], a[1], a[2], a[3] != 0.)?
            };
            let n = if g.is_done() { g.nb_points()? } else { 0 };
            seqp(g.is_done(), n, |i| g.parameter(i).unwrap(), |i| g.value(i).unwrap())
        }
        "qud" | "qudr" => {
            let g = if name == "qud" {
                QuasiUniformDeflection::new_all(c, a[0], Shape::C0)?
            } else {
                QuasiUniformDeflection::new(c, a[0], a[1], a[2], Shape::C2)?
            };
            let n = if g.is_done() { g.nb_points()? } else { 0 };
            seqp(g.is_done(), n, |i| g.parameter(i).unwrap(), |i| g.value(i).unwrap())
        }
        "td" => {
            let g = if a[5] != 0. {
                TangentialDeflection::new(c, a[6], a[7], a[0], a[1], a[2] as i32, a[3], a[4])?
            } else {
                TangentialDeflection::new_all(c, a[0], a[1], a[2] as i32, a[3], a[4])?
            };
            seqp(true, g.nb_points(), |i| g.parameter(i), |i| g.value(i))
        }
        o => panic!("op {o}"),
    })
}

impl Tally {
    fn check<C: GcCurve>(&mut self, ci: usize, c: &C, kind: &str, op: &Value) {
        self.ops += 1;
        let name = op["o"].as_str().unwrap();
        let key = format!("{kind}:{name}");
        let want_throw = op.get("x").is_some();
        match run(c, op) {
            Err(e) => {
                if want_throw {
                    self.throws += 1;
                } else {
                    self.fail(format!("case {ci} {key} {:?}: port threw {e:?}", op["a"]));
                }
            }
            Ok(v) => {
                if want_throw {
                    self.fail(format!("case {ci} {key} {:?}: OCCT threw, port gave {:?}", op["a"], &v[..v.len().min(4)]));
                    return;
                }
                let w = fs(&op["r"]);
                if v.len() != w.len() {
                    self.fail(format!(
                        "case {ci} {key} {:?}: {} values, OCCT {} (port {:?}, OCCT {:?})",
                        op["a"],
                        v.len(),
                        w.len(),
                        &v[..v.len().min(6)],
                        &w[..w.len().min(6)]
                    ));
                    return;
                }
                if (name.starts_with("ua") || name.starts_with("ud") || name.starts_with("q") || name.starts_with("ap"))
                    && w[0] == 0.
                {
                    self.not_done += 1;
                }
                let a = self.agr.entry(key.clone()).or_default();
                let before = a.max_ulps;
                a.check_all(&key, &v, &w);
                if a.max_ulps > before && a.max_ulps > 0 {
                    eprintln!("case {ci} {key} {:?}: {} ulps", op["a"], a.max_ulps);
                }
            }
        }
    }
    fn fail(&mut self, m: String) {
        if self.fails.len() < 20 {
            eprintln!("{m}");
        }
        self.fails.push(m);
    }
}

#[test]
fn gcpnts() {
    let mut t = Tally::default();
    for (ci, case) in golden("brepb2_gcpnts").iter().enumerate() {
        let s = occt_shapediff::read_text(case["in"].as_str().unwrap()).expect("input");
        let ops = case["ops"].as_array().unwrap();
        if case["k"] == 0 {
            let e = Edge::from_shape_unchecked(s.clone());
            let (c, f, l) = bt::curve_transformed(&e).unwrap();
            let c = c.unwrap();
            let gc = GeomAdaptorCurve::with_bounds(&c, f, l).unwrap();
            let bc = CurveAdaptor::BRep(Box::new(BRepAdaptorCurve::new(&e).unwrap()));
            for op in ops {
                if op["ad"] == 0 {
                    t.check(ci, &gc, "geom", op);
                } else {
                    t.check(ci, &bc, "brep", op);
                }
            }
        } else {
            let mut items = Vec::new();
            let mut it = TIter::of(&s);
            while it.more() {
                items.push(it.value().clone());
                it.next();
            }
            let face = Face::from_shape_unchecked(items[0].clone());
            let mut cache: BTreeMap<i64, (Geom2dAdaptorCurve, CurveAdaptor)> = BTreeMap::new();
            for op in ops {
                let ei = op["ei"].as_i64().unwrap();
                let (g2, cs) = cache.entry(ei).or_insert_with(|| {
                    let e = Edge::from_shape_unchecked(items[ei as usize].clone());
                    let (pc, f, l, _) = bt::curve_on_surface(&e, &face);
                    let g2 = Geom2dAdaptorCurve::with_bounds(&pc.unwrap(), f, l).unwrap();
                    let cs = CurveAdaptor::BRep(Box::new(BRepAdaptorCurve::on_face(&e, &face).unwrap()));
                    (g2, cs)
                });
                if op["ad"] == 0 {
                    t.check(ci, &*g2, "2d", op);
                } else {
                    t.check(ci, &*cs, "cos", op);
                }
            }
        }
    }
    let mut total = 0;
    for (k, a) in &t.agr {
        a.assert_within(k, u64::MAX);
        total += a.compared;
    }
    eprintln!(
        "brepb2_gcpnts: {} ops, {} values compared, {} throws agreed, {} not done agreed, {} disagreements",
        t.ops,
        total,
        t.throws,
        t.not_done,
        t.fails.len()
    );
    let worst = t.agr.values().map(|a| a.max_ulps).max().unwrap_or(0);
    assert!(t.fails.is_empty(), "{} disagreements", t.fails.len());
    assert_eq!(worst, 0, "worst ulps");
}
