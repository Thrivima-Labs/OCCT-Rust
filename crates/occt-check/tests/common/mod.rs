//! Shared comparison of BRepCheck_Analyzer results with the goldens of oracle/check_*.cpp (format in
//! oracle/check_common.hxx).
#![allow(dead_code)]

use occt_check::{Analyzer, CheckResult, Error};
use occt_testkit::{f, golden, Agreement};
use serde_json::Value;
use std::collections::HashMap;

#[derive(Default)]
pub struct Stats {
    pub cases: usize,
    /// Cases OCCT's analyzer throws on, and the port agreed.
    pub throws_agreed: usize,
    /// Analyzer entries compared (own list, lists in context, IsValid).
    pub entries: usize,
    pub lists: usize,
    pub tolerances: usize,
    pub devs: usize,
    pub agree: Agreement,
    /// Cases the port refuses (Error::NotImplemented), with the reason.
    pub skipped: Vec<String>,
    /// Tolerance() exceptions agreed with OCCT, by the port's message.
    pub tol_throws: std::collections::BTreeMap<&'static str, usize>,
    pub mismatches: Vec<String>,
}

fn st_list(l: &[occt_check::Status]) -> Vec<i64> {
    l.iter().map(|s| *s as i64).collect()
}
fn jlist(v: &Value) -> Vec<i64> {
    v.as_array().expect("list").iter().map(|x| x.as_i64().unwrap()).collect()
}

pub fn compare_case(c: &Value, st: &mut Stats) {
    st.cases += 1;
    let name = c["name"].as_str().unwrap().to_string();
    let shape = occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).expect("read .brep").shape;
    let an = match Analyzer::new(&shape, true) {
        Ok(a) => a,
        Err(Error::NotImplemented(m)) => {
            st.skipped.push(format!("{name}: {m}"));
            return;
        }
        Err(Error::Failure(m)) => {
            if c.get("throw").is_some() {
                st.throws_agreed += 1;
            } else {
                st.mismatches.push(format!("{name}: the port throws {m}, OCCT does not"));
            }
            return;
        }
    };
    if let Some(t) = c.get("throw") {
        st.mismatches.push(format!("{name}: OCCT throws {t}, the port does not"));
        return;
    }
    let map = c["map"].as_array().unwrap();
    if map.len() != an.extent() {
        st.mismatches.push(format!("{name}: {} entries, OCCT {}", an.extent(), map.len()));
        return;
    }
    // The analyzer's keys: type, orientation and TShape ids in first-seen order.
    let mut tsid: HashMap<usize, i64> = HashMap::new();
    let same_index = |s: &occt_topo::Shape| -> i64 {
        (1..=an.extent()).find(|&i| an.find_key(i).is_same(s)).map_or(-1, |i| i as i64 - 1)
    };
    for (i, m) in map.iter().enumerate() {
        let k = an.find_key(i + 1);
        let n = tsid.len() as i64;
        let id = *tsid.entry(k.tshape_addr()).or_insert(n);
        let mine = vec![k.shape_type() as i64, k.orientation() as i64, id];
        if mine != jlist(m) {
            st.mismatches.push(format!("{name}: entry {i} is {mine:?}, OCCT {m}"));
            return;
        }
    }
    let mut ok = true;
    let mut my_devs: Vec<(i64, i64, Vec<f64>)> = Vec::new();
    for i in 0..map.len() {
        st.entries += 1;
        let r = an.result_at(i + 1);
        let own = &c["own"][i];
        match r {
            None => {
                if !own.is_null() {
                    st.mismatches.push(format!("{name}: entry {i} has no result, OCCT has"));
                    ok = false;
                }
            }
            Some(r) => {
                st.lists += 1;
                let mine = st_list(r.status());
                if own.is_null() || mine != jlist(own) {
                    st.mismatches.push(format!("{name}: entry {i} own {mine:?}, OCCT {own}"));
                    ok = false;
                }
                let mut ctx: Vec<(i64, Vec<i64>)> =
                    r.base().contexts().map(|(k, l)| (same_index(k), st_list(l))).collect();
                ctx.sort();
                let gctx: Vec<(i64, Vec<i64>)> = c["ctx"][i]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|p| (p[0].as_i64().unwrap(), jlist(&p[1])))
                    .collect();
                st.lists += gctx.len();
                if ctx != gctx {
                    st.mismatches.push(format!("{name}: entry {i} contexts {ctx:?}, OCCT {gctx:?}"));
                    ok = false;
                }
                let tol = match r {
                    CheckResult::Vertex(v) => Some(v.tolerance()),
                    CheckResult::Edge(e) => Some(e.tolerance()),
                    _ => None,
                };
                let gt = &c["tol"][i];
                match tol {
                    None => {}
                    Some(Ok(t)) => {
                        if gt.as_str() == Some("throw") {
                            st.mismatches.push(format!("{name}: entry {i} Tolerance() throws in OCCT"));
                            ok = false;
                        } else {
                            st.tolerances += 1;
                            st.agree.check(|| format!("{name}: entry {i} Tolerance()"), t, f(gt));
                        }
                    }
                    Some(Err(Error::Failure(m))) => {
                        *st.tol_throws.entry(m).or_insert(0) += 1;
                        if gt.as_str() != Some("throw") {
                            st.mismatches.push(format!("{name}: entry {i} Tolerance() throws in the port"));
                            ok = false;
                        }
                    }
                    Some(Err(Error::NotImplemented(m))) => st.skipped.push(format!("{name}: entry {i} Tolerance: {m}")),
                }
                if let CheckResult::Edge(e) = r {
                    for d in &e.deviations {
                        let rep = if d.rep == usize::MAX { -1.0 } else { d.rep as f64 };
                        my_devs.push((
                            i as i64,
                            same_index(&d.face),
                            vec![rep, d.kind as f64, if d.done { 1. } else { 0. }, d.distance * 1.00001],
                        ));
                    }
                }
            }
        }
        let gv = &c["valid"][i];
        match an.is_valid(an.find_key(i + 1)) {
            Ok(v) => {
                if gv.as_bool() != Some(v) {
                    st.mismatches.push(format!("{name}: entry {i} IsValid {v}, OCCT {gv}"));
                    ok = false;
                }
            }
            Err(e) => {
                st.mismatches.push(format!("{name}: entry {i} IsValid: {e}, OCCT {gv}"));
                ok = false;
            }
        }
    }
    let mut gdevs: Vec<(i64, i64, Vec<f64>)> = c["dev"]
        .as_array()
        .unwrap()
        .iter()
        .map(|d| {
            let a = d.as_array().unwrap();
            (
                a[0].as_i64().unwrap(),
                a[1].as_i64().unwrap(),
                vec![f(&a[2]), f(&a[3]), if a[4].as_bool().unwrap() { 1. } else { 0. }, f(&a[5])],
            )
        })
        .collect();
    // Golden order is edge entry, then faces in OCCT's hash order: compare per (edge, face), in run order.
    gdevs.sort_by_key(|d| (d.0, d.1));
    my_devs.sort_by_key(|d| (d.0, d.1));
    if gdevs.len() != my_devs.len() {
        st.mismatches.push(format!("{name}: {} deviations, OCCT {}", my_devs.len(), gdevs.len()));
        ok = false;
    } else {
        for (m, g) in my_devs.iter().zip(&gdevs) {
            if m.0 != g.0 || m.1 != g.1 || m.2[..3] != g.2[..3] {
                st.mismatches.push(format!("{name}: deviation {m:?}, OCCT {g:?}"));
                ok = false;
                break;
            }
            st.devs += 1;
            st.agree.check(|| format!("{name}: deviation edge {} face {}", m.0, m.1), m.2[3], g.2[3]);
        }
    }
    let _ = ok;
}

pub fn run(golden_name: &str) -> Stats {
    let mut st = Stats::default();
    for c in golden(golden_name) {
        compare_case(&c, &mut st);
    }
    st
}

pub fn report(name: &str, st: &Stats) {
    eprintln!(
        "{name}: {} cases ({} OCCT throws agreed, {} refused as not ported), {} entries, {} status lists, {} tolerances, {} deviations",
        st.cases,
        st.throws_agreed,
        st.skipped.len(),
        st.entries,
        st.lists,
        st.tolerances,
        st.devs
    );
    for (m, n) in &st.tol_throws {
        eprintln!("  Tolerance() throws (agreed): {n} x {m}");
    }
    for s in st.skipped.iter().take(20) {
        eprintln!("  not ported: {s}");
    }
    for m in st.mismatches.iter().take(30) {
        eprintln!("  MISMATCH {m}");
    }
}
