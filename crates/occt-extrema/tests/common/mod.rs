//! Shared golden runner for the occt-extrema tests: reads the flattened inputs of oracle/extrema*.cpp (layouts of
//! oracle/gp_common.hxx and oracle/extrema_common.hxx), rebuilds curves, and compares outputs per op with
//! occt_testkit::Agreement.
#![allow(dead_code)]

use std::collections::BTreeMap;
use std::sync::Arc;

use occt_geom::*;
use occt_gp::*;
use occt_testkit::{f, golden, Agreement};

pub struct In<'a> {
    pub a: &'a [f64],
    pub i: usize,
}

impl In<'_> {
    pub fn f(&mut self) -> f64 {
        let v = self.a[self.i];
        self.i += 1;
        v
    }
    pub fn int(&mut self) -> i32 {
        self.f() as i32
    }
    pub fn bool(&mut self) -> bool {
        self.f() != 0.0
    }
    pub fn fs(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.f()).collect()
    }
    pub fn ints(&mut self, n: usize) -> Vec<i32> {
        (0..n).map(|_| self.int()).collect()
    }
    pub fn xyz(&mut self) -> XYZ {
        XYZ::new(self.f(), self.f(), self.f())
    }
    pub fn pnt(&mut self) -> Pnt {
        Pnt(self.xyz())
    }
    pub fn pnts(&mut self, n: usize) -> Vec<Pnt> {
        (0..n).map(|_| self.pnt()).collect()
    }
    pub fn dir(&mut self) -> Dir {
        Dir::from_xyz_unchecked(self.xyz())
    }
    pub fn pnt2d(&mut self) -> Pnt2d {
        Pnt2d::new(self.f(), self.f())
    }
    pub fn ax1(&mut self) -> Ax1 {
        Ax1::new(self.pnt(), self.dir())
    }
    pub fn ax2(&mut self) -> Ax2 {
        let (p, n, x, y) = (self.pnt(), self.dir(), self.dir(), self.dir());
        Ax2::from_parts_unchecked(p, n, x, y)
    }
    pub fn ax3(&mut self) -> Ax3 {
        let (p, n, x, y) = (self.pnt(), self.dir(), self.dir(), self.dir());
        Ax3::from_parts_unchecked(p, n, x, y)
    }
    pub fn rest(&self) -> usize {
        self.a.len() - self.i
    }
}

/// The curve encoding of oracle/extrema_common.hxx (= oracle/geom_adaptor.cpp).
pub fn build_curve(i: &mut In) -> occt_geom::Result<Curve> {
    Ok(match i.int() {
        0 => Line::new(i.ax1()).into(),
        1 => {
            let a = i.ax2();
            Circle::new(a, i.f())?.into()
        }
        2 => {
            let a = i.ax2();
            let (r1, r2) = (i.f(), i.f());
            Ellipse::new(a, r1, r2)?.into()
        }
        3 => {
            let a = i.ax2();
            let (r1, r2) = (i.f(), i.f());
            Hyperbola::new(a, r1, r2)?.into()
        }
        4 => {
            let a = i.ax2();
            Parabola::new(a, i.f())?.into()
        }
        5 => {
            let (u1, u2, s, adj) = (i.f(), i.f(), i.bool(), i.bool());
            let b = build_curve(i)?;
            TrimmedCurve::new(Arc::new(b), u1, u2, s, adj)?.into()
        }
        6 => {
            let (off, d, nc) = (i.f(), i.dir(), i.bool());
            let b = build_curve(i)?;
            OffsetCurve::new(Arc::new(b), off, d, nc)?.into()
        }
        7 => {
            let (deg, per, rat, nk) = (i.int(), i.bool(), i.bool(), i.int() as usize);
            let knots = i.fs(nk);
            let mults = i.ints(nk);
            let np = i.int() as usize;
            let poles = i.pnts(np);
            if rat {
                let w = i.fs(np);
                BSplineCurve::new_rational(poles, w, knots, mults, deg, per, true)?.into()
            } else {
                BSplineCurve::new(poles, knots, mults, deg, per)?.into()
            }
        }
        8 => {
            let (np, rat) = (i.int() as usize, i.bool());
            let poles = i.pnts(np);
            if rat {
                let w = i.fs(np);
                BezierCurve::new_rational(poles, w)?.into()
            } else {
                BezierCurve::new(poles)?.into()
            }
        }
        k => panic!("curve code {k}"),
    })
}

pub fn p3(o: &mut Vec<f64>, p: Pnt) {
    o.extend([p.x(), p.y(), p.z()]);
}
pub fn p2(o: &mut Vec<f64>, p: Pnt2d) {
    o.extend([p.x(), p.y()]);
}
pub fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}

/// An evaluator's answer: values, an error (OCCT raised), or Skip (the case is not compared, with a reason).
pub enum Res {
    Vals(Vec<f64>),
    Err(String),
    Skip(&'static str),
}

/// Runs every case of `goldens/<name>.json` through `eval`. Asserts that errors agree, that output counts agree,
/// and that the worst ulps per op is within `budget(op)`. Returns (per-op agreements, skipped count by reason).
pub fn run(
    name: &str,
    eval: impl Fn(&str, &mut In) -> Res,
    budget: impl Fn(&str) -> u64,
) -> (BTreeMap<String, Agreement>, BTreeMap<&'static str, u64>) {
    let cases = golden(name);
    let mut stats: BTreeMap<String, Agreement> = BTreeMap::new();
    let mut errs: BTreeMap<String, u64> = BTreeMap::new();
    let mut skips: BTreeMap<&'static str, u64> = BTreeMap::new();
    let mut failures = Vec::new();
    for (ci, c) in cases.iter().enumerate() {
        let op = c["op"].as_str().unwrap().to_string();
        let a: Vec<f64> = c["a"].as_array().unwrap().iter().map(f).collect();
        let mut inp = In { a: &a, i: 0 };
        let res = eval(&op, &mut inp);
        let st = stats.entry(op.clone()).or_default();
        let expect_err = c.get("e").is_some();
        match (res, expect_err) {
            (Res::Skip(why), _) => *skips.entry(why).or_default() += 1,
            (Res::Err(_), true) => *errs.entry(op.clone()).or_default() += 1,
            (Res::Err(e), false) => failures.push(format!("case {ci} {op}: rust error {e}, OCCT returned a value")),
            (Res::Vals(_), true) => failures.push(format!("case {ci} {op}: OCCT raised, rust returned a value")),
            (Res::Vals(r), false) => {
                let o: Vec<f64> = c["r"].as_array().unwrap().iter().map(f).collect();
                if r.len() != o.len() {
                    failures.push(format!("case {ci} {op}: {} outputs, OCCT {}\n  rust {r:?}\n  occt {o:?}", r.len(), o.len()));
                    continue;
                }
                if std::env::var("EXT_CASE").ok().and_then(|v| v.parse::<usize>().ok()) == Some(ci) {
                    eprintln!("case {ci}\n rust {r:?}\n occt {o:?}");
                }
                for (k, (x, y)) in r.iter().zip(&o).enumerate() {
                    st.check(|| format!("case {ci} {op}[{k}]"), *x, *y);
                }
            }
        }
    }
    let mut total = Agreement::default();
    for (op, st) in &stats {
        let e = errs.get(op).copied().unwrap_or(0);
        eprintln!(
            "{name}/{op:<28} {:>7} values {:>7} exact  worst {:>3} ulps  {:>3} errors agreed",
            st.compared, st.exact, st.max_ulps, e
        );
        total.compared += st.compared;
        total.exact += st.exact;
        total.max_ulps = total.max_ulps.max(st.max_ulps);
    }
    eprintln!(
        "{name}: {} cases, {} values compared, {} bit-identical, worst {} ulps, {} errors agreed, skipped {:?}",
        cases.len(),
        total.compared,
        total.exact,
        total.max_ulps,
        errs.values().sum::<u64>(),
        skips
    );
    for (op, st) in &stats {
        let b = budget(op);
        if st.max_ulps > b {
            failures.push(format!("{op}: worst {} ulps > budget {b}: {}", st.max_ulps, st.worst));
        }
    }
    let shown: Vec<_> = failures.iter().take(15).cloned().collect();
    assert!(failures.is_empty(), "{} failures:\n{}", failures.len(), shown.join("\n"));
    (stats, skips)
}
