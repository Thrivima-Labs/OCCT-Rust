//! Shared by the occt-brepbuilder2 tests (from occt-brepbuilder's tests/common): the case format of
//! oracle/brepb_common.hxx. Each op's result is written
//! with occt_shapediff::brep_write (a byte-for-byte port of BRepTools::Write) and compared with OCCT's text.
#![allow(dead_code)]

use occt_brepbuilder2::Result;
use occt_gp::Pnt;
pub use occt_testkit::{fs, golden};
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Edge, Shape, Vertex};
use serde_json::Value;
use std::collections::BTreeMap;

pub struct Inputs {
    pub items: Vec<Shape>,
}

impl Inputs {
    pub fn new(case: &Value) -> Inputs {
        let s = occt_shapediff::read_text(case["in"].as_str().unwrap()).expect("input compound");
        let mut items = Vec::new();
        let mut it = TIter::of(&s);
        while it.more() {
            items.push(it.value().clone());
            it.next();
        }
        Inputs { items }
    }
    pub fn v(&self, i: f64) -> Vertex {
        if i < 0. {
            Vertex::default()
        } else {
            Vertex::from_shape_unchecked(self.items[i as usize].clone())
        }
    }
    pub fn e(&self, i: usize) -> Edge {
        Edge::from_shape_unchecked(self.items[i].clone())
    }
}

pub fn pnt(a: &[f64], i: usize) -> Pnt {
    Pnt::new(a[i], a[i + 1], a[i + 2])
}

/// The ops that run one MakeEdge / MakeFace (their error enum is the result's).
const BUILDERS: &[&str] =
    &["c", "cp", "cP", "cv", "cvp", "cPp", "pp", "vv", "s", "sp", "sP", "sv", "svp", "sPp", "sb", "sw", "f", "fw"];

/// Tally of op outcomes: agreed / disagreed by op name and error code.
#[derive(Default)]
pub struct Tally {
    pub ops: usize,
    pub texts: usize,
    pub bytes: usize,
    pub thrown: usize,
    /// Builders refused with an error enum value other than *Done, agreed (edges and faces).
    pub refused: usize,
    pub by_err: BTreeMap<String, usize>,
    pub fails: Vec<String>,
    /// Ops the port cannot run because a crate below returns NotImplemented (counted, not failed), by case.
    pub gaps: BTreeMap<usize, usize>,
}

impl Tally {
    /// One op: `res` is the port's (error code, written result or "").
    pub fn check(&mut self, ci: usize, op: &Value, res: Result<(i32, String)>) {
        self.ops += 1;
        let name = op["o"].as_str().unwrap();
        let want_throw = op.get("x").is_some();
        match res {
            Err(e) => {
                if is_gap(&e) {
                    *self.gaps.entry(ci).or_default() += 1;
                } else if want_throw {
                    self.thrown += 1;
                    let kind = format!("{e:?}");
                    let kind: String = kind.chars().take(48).collect();
                    *self.by_err.entry(format!("throw {kind}")).or_default() += 1;
                } else {
                    self.fail(format!("case {ci} op {name} {:?}: port threw {e:?}, OCCT gave e={}", op["a"], op["e"]));
                }
            }
            Ok((code, text)) => {
                if want_throw {
                    self.fail(format!("case {ci} op {name} {:?}: OCCT threw, port gave e={code}", op["a"]));
                    return;
                }
                let want_code = op["e"].as_i64().unwrap() as i32;
                let want = op["s"].as_str().unwrap();
                if code != want_code {
                    self.fail(format!("case {ci} op {name} {:?}: error {code}, OCCT {want_code}", op["a"]));
                } else if text != want {
                    let detail = match occt_shapediff::compare_texts(want, &text, &occt_shapediff::Options::default()) {
                        Ok(r) => r.text(),
                        Err(e) => e,
                    };
                    self.fail(format!("case {ci} op {name} {:?}: text differs\n{detail}", op["a"]));
                } else {
                    let key = if code < 16 { format!("{name}:{code}") } else { format!("{name}:packed") };
                    *self.by_err.entry(key).or_default() += 1;
                    if text.is_empty() && code != 0 && BUILDERS.contains(&name) {
                        self.refused += 1;
                    }
                    if !text.is_empty() {
                        self.texts += 1;
                        self.bytes += text.len();
                    }
                }
            }
        }
    }
    fn fail(&mut self, m: String) {
        if self.fails.len() < 12 {
            eprintln!("{m}");
        }
        self.fails.push(m);
    }
    pub fn finish(&self, name: &str) {
        eprintln!(
            "{name}: {} ops, {} results byte-identical ({} bytes), {} refusals (error enum) agreed, {} throws agreed, {} disagreements",
            self.ops,
            self.texts,
            self.bytes,
            self.refused,
            self.thrown,
            self.fails.len()
        );
        eprintln!("{name}: by op:error {:?}", self.by_err);
        eprintln!(
            "{name}: {} ops not run (not ported) in {} cases",
            self.gaps.values().sum::<usize>(),
            self.gaps.len()
        );
        assert!(self.fails.is_empty(), "{name}: {} disagreements", self.fails.len());
    }
}

/// Errors from parts not ported here or below (counted as gaps, not as disagreements).
pub fn is_gap(e: &occt_brepbuilder2::Error) -> bool {
    use occt_brepbuilder::Error as B;
    use occt_brepbuilder2::Error as E;
    match e {
        E::Extrema(occt_extrema::Error::NotImplemented(_)) | E::NotImplemented(_) => true,
        E::Classify(occt_classify::Error::NotImplemented(_)) => true,
        E::Builder(B::Extrema(occt_extrema::Error::NotImplemented(_)) | B::NotImplemented(_)) => true,
        E::Bnd(occt_bnd::Error::Failure(m)) | E::Builder(B::Bnd(occt_bnd::Error::Failure(m))) => m.contains("not ported"),
        _ => false,
    }
}

/// Texts that differ only in vertex tolerances (the OCCT results that depend on a map's address order).
pub fn only_vertex_tolerances_differ(want: &str, got: &str) -> bool {
    match occt_shapediff::compare_texts(want, got, &occt_shapediff::Options::default()) {
        Ok(r) => {
            r.structure_equal
                && !r.differences.is_empty()
                && r.differences.iter().all(|d| {
                    d.category == occt_shapediff::report::Category::Tolerance && d.location.starts_with("vertex")
                })
        }
        Err(_) => false,
    }
}

pub fn written(s: Option<&Shape>) -> String {
    s.map(occt_shapediff::brep_write::write).unwrap_or_default()
}
