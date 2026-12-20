//! Shared by the occt-sewing tests: one sewing op of oracle/sewing_common.hxx run on the port and recorded the
//! same way (the sewn shape written with occt_shapediff::brep_write, the query lists as shape references).
#![allow(dead_code)]

use occt_sewing::{Result, Sewing};
use occt_shapediff::fmt::g;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum, Vertex};
use serde_json::Value;
use std::collections::BTreeMap;

pub fn oc(s: &Shape) -> char {
    b"FRIE"[s.orientation() as usize] as char
}

pub struct Maps {
    f: IndexedMapOfShape,
    e: IndexedMapOfShape,
    v: IndexedMapOfShape,
    w: IndexedMapOfShape,
    sh: IndexedMapOfShape,
}

impl Maps {
    pub fn new(s: &Shape) -> Maps {
        let mut m = Maps {
            f: IndexedMapOfShape::new(),
            e: IndexedMapOfShape::new(),
            v: IndexedMapOfShape::new(),
            w: IndexedMapOfShape::new(),
            sh: IndexedMapOfShape::new(),
        };
        if !s.is_null() {
            top_exp::map_shapes(s, ShapeEnum::Face, &mut m.f);
            top_exp::map_shapes(s, ShapeEnum::Edge, &mut m.e);
            top_exp::map_shapes(s, ShapeEnum::Vertex, &mut m.v);
            top_exp::map_shapes(s, ShapeEnum::Wire, &mut m.w);
            top_exp::map_shapes(s, ShapeEnum::Shell, &mut m.sh);
        }
        m
    }
    fn of(&self, t: ShapeEnum) -> Option<&IndexedMapOfShape> {
        match t {
            ShapeEnum::Face => Some(&self.f),
            ShapeEnum::Edge => Some(&self.e),
            ShapeEnum::Vertex => Some(&self.v),
            ShapeEnum::Wire => Some(&self.w),
            ShapeEnum::Shell => Some(&self.sh),
            _ => None,
        }
    }
}

fn num(x: f64) -> String {
    g(x, 17)
}

fn fp(s: &Shape) -> String {
    let mut o = (s.shape_type() as i32).to_string();
    let pt = |o: &mut String, p: occt_gp::Pnt| {
        o.push_str(&format!(",{},{},{}", num(p.x()), num(p.y()), num(p.z())));
    };
    match s.shape_type() {
        ShapeEnum::Vertex => {
            let v = Vertex::from_shape_unchecked(s.clone());
            pt(&mut o, bt::pnt(&v));
            o.push_str(&format!(",{}", num(bt::tolerance_vertex(&v))));
        }
        ShapeEnum::Edge => {
            let e = Edge::from_shape_unchecked(s.clone());
            let (f, l) = bt::range(&e);
            o.push_str(&format!(",{},{},{}", num(f), num(l), num(bt::tolerance_edge(&e))));
            o.push_str(if bt::degenerated(&e) { ",d" } else { ",n" });
            for c in TIter::new(s, false, true) {
                o.push(',');
                o.push(oc(&c));
                pt(&mut o, bt::pnt(&Vertex::from_shape_unchecked(c.clone())));
            }
        }
        _ => {
            let n = Explorer::find(s, ShapeEnum::Edge).count();
            o.push_str(&format!(",{n}"));
        }
    }
    o
}

pub fn shape_ref(s: &Shape, res: &Maps, inp: &Maps) -> String {
    if s.is_null() {
        return "-".into();
    }
    if let Some(m) = res.of(s.shape_type()) {
        if m.contains(s) {
            return format!("r{}{}", m.find_index(s), oc(s));
        }
    }
    if let Some(m) = inp.of(s.shape_type()) {
        if m.contains(s) {
            return format!("i{}{}", m.find_index(s), oc(s));
        }
    }
    format!("t{}{}", oc(s), fp(s))
}

/// The options of an op: [tol, sewing, analysis, cutting, nonmanifold, faceMode, floatingEdgesMode,
/// sameParameterMode, localTolerancesMode, minTol, maxTol, load].
pub struct OpOut {
    pub text: String,
    pub valid: i32,
    pub q: Value,
    pub gap: Option<String>,
}

pub fn children(inp: &Shape) -> Vec<Shape> {
    TIter::of(inp).collect()
}

/// One op on the port. Err: Perform (or a query OCCT would not throw on) failed.
pub fn run(inp: &Shape, kids: &[Shape], op: &Value, validate: bool) -> Result<OpOut> {
    let o = occt_testkit::fs(&op["o"]);
    let adds: Vec<usize> = op["a"].as_array().unwrap().iter().map(|x| x.as_u64().unwrap() as usize).collect();
    let mut sew = Sewing::new(o[0], o[1] != 0., o[2] != 0., o[3] != 0., o[4] != 0.);
    sew.set_face_mode(o[5] != 0.);
    sew.set_floating_edges_mode(o[6] != 0.);
    sew.set_same_parameter_mode(o[7] != 0.);
    sew.set_local_tolerances_mode(o[8] != 0.);
    if o[9] >= 0. {
        sew.set_min_tolerance(o[9]);
    }
    if o[10] >= 0. {
        sew.set_max_tolerance(o[10]);
    }
    if o[11] >= 0. {
        sew.load(&kids[o[11] as usize])?;
    }
    for &i in &adds {
        sew.add(&kids[i])?;
    }
    sew.perform()?;
    let res = sew.sewed_shape().clone();
    let text = if res.is_null() { String::new() } else { occt_shapediff::brep_write::write(&res) };
    let valid = if res.is_null() || !validate {
        -1
    } else {
        match occt_check::Analyzer::new(&res, true).and_then(|a| a.is_valid_shape()) {
            Ok(true) => 1,
            Ok(false) => 0,
            // An occt-check gap (a self-intersection test not ported below): -3, not compared.
            Err(e) if format!("{e:?}").contains("NotImplemented") => -3,
            Err(e) => {
                if std::env::var("SEW_DBG").is_ok() {
                    eprintln!("analyzer: {e:?}");
                }
                -2
            }
        }
    };
    let rm = Maps::new(&res);
    let im = Maps::new(inp);
    let r = |s: &Shape| Value::String(shape_ref(s, &rm, &im));
    let mut q = serde_json::Map::new();
    let nfe = sew.nb_free_edges();
    let fe: Vec<Edge> = (1..=nfe).map(|i| sew.free_edge(i)).collect::<Result<_>>()?;
    q.insert("fe".into(), Value::Array(fe.iter().map(|e| r(e)).collect()));
    q.insert(
        "wf".into(),
        Value::Array(
            fe.iter()
                .map(|e| Value::Array(vec![r(&sew.which_face(e, 1).into()), r(&sew.which_face(e, 2).into())]))
                .collect(),
        ),
    );
    let me: Vec<Value> =
        (1..=sew.nb_multiple_edges()).map(|i| sew.multiple_edge(i).map(|e| r(&e))).collect::<Result<_>>()?;
    q.insert("me".into(), Value::Array(me));
    let de: Vec<Value> =
        (1..=sew.nb_degenerated_shapes()).map(|i| sew.degenerated_shape(i).map(|e| r(&e))).collect::<Result<_>>()?;
    q.insert("de".into(), Value::Array(de));
    let df: Vec<Value> =
        (1..=sew.nb_deleted_faces()).map(|i| sew.deleted_face(i).map(|e| r(&e))).collect::<Result<_>>()?;
    q.insert("df".into(), Value::Array(df));
    let mut ce = Vec::new();
    for i in 1..=sew.nb_contigous_edges() {
        let e = sew.contigous_edge(i)?;
        let couple = sew.contigous_edge_couple(i)?.to_vec();
        let mut secs = Vec::new();
        let mut b = Vec::new();
        let mut sb = Vec::new();
        for s in &couple {
            let sec = Edge::from_shape_unchecked(s.clone());
            secs.push(r(s));
            let isb = sew.is_section_bound(&sec);
            b.push(Value::from(isb as i32));
            sb.push(if isb { r(&sew.section_to_boundary(&sec)?.into()) } else { Value::String("-".into()) });
        }
        ce.push(Value::Array(vec![r(&e), Value::Array(secs), Value::Array(b), Value::Array(sb)]));
    }
    q.insert("ce".into(), Value::Array(ce));
    let mo: Vec<Value> = adds
        .iter()
        .map(|&j| Value::Array(vec![Value::from(sew.is_modified(&kids[j]) as i32), r(&sew.modified(&kids[j]))]))
        .collect();
    q.insert("mo".into(), Value::Array(mo));
    let mut ss = Vec::new();
    for t in [ShapeEnum::Face, ShapeEnum::Edge, ShapeEnum::Vertex] {
        let mut m = IndexedMapOfShape::new();
        top_exp::map_shapes(inp, t, &mut m);
        for i in 1..=m.extent() {
            let s = m.find_key(i).clone();
            let ims = sew.is_modified_sub_shape(&s)?;
            let ms = sew.modified_sub_shape(&s)?;
            let id = sew.is_degenerated(&s)?;
            ss.push(Value::Array(vec![Value::from(ims as i32), r(&ms), Value::from(id as i32)]));
        }
    }
    q.insert("ss".into(), Value::Array(ss));
    Ok(OpOut { text, valid, q: Value::Object(q), gap: sew.gap().map(str::to_owned) })
}

/// The first line where two texts differ, with a few lines of context.
pub fn first_diff(a: &str, b: &str) -> String {
    let (la, lb): (Vec<&str>, Vec<&str>) = (a.lines().collect(), b.lines().collect());
    for i in 0..la.len().max(lb.len()) {
        let (x, y) = (la.get(i).copied().unwrap_or("<eof>"), lb.get(i).copied().unwrap_or("<eof>"));
        if x != y {
            return format!("line {}: port `{x}` occt `{y}` ({} / {} lines)", i + 1, la.len(), lb.len());
        }
    }
    "same lines".into()
}

#[derive(Default)]
pub struct Tally {
    pub ops: usize,
    pub identical: usize,
    pub null_both: usize,
    pub queries: usize,
    pub valid_agree: usize,
    pub valid_gap: usize,
    pub thrown: usize,
    pub gaps: usize,
    pub fails: Vec<String>,
    pub by_kind: BTreeMap<String, usize>,
}

impl Tally {
    pub fn check(&mut self, ci: usize, oi: usize, op: &Value, res: Result<OpOut>, order_free: bool) {
        self.ops += 1;
        let want_throw = op.get("x").is_some();
        let out = match res {
            Err(e) => {
                if e.is_gap() {
                    if std::env::var("SEW_DBG").is_ok() {
                        eprintln!("case {ci} op {oi}: gap err {e:?}");
                    }
                    self.gaps += 1;
                } else if want_throw {
                    self.thrown += 1;
                } else {
                    self.fail("throw", format!("case {ci} op {oi}: port threw {e:?}"));
                }
                return;
            }
            Ok(o) => o,
        };
        if want_throw {
            self.fail("nothrow", format!("case {ci} op {oi}: OCCT threw, the port did not"));
            return;
        }
        if let Some(g) = &out.gap {
            if std::env::var("SEW_DBG").is_ok() {
                eprintln!("case {ci} op {oi}: gap {g}");
            }
            self.gaps += 1;
            return;
        }
        let want = op["s"].as_str().unwrap();
        if let Ok(d) = std::env::var("SEW_DUMP") {
            let _ = std::fs::write(format!("{d}/port_{ci}_{oi}.brep"), &out.text);
            let _ = std::fs::write(format!("{d}/occt_{ci}_{oi}.brep"), want);
        }
        let mut ok = true;
        if out.text == want {
            if want.is_empty() {
                self.null_both += 1;
            } else {
                self.identical += 1;
            }
        } else if order_free && same_lines_unordered(&out.text, want) {
            self.identical += 1;
        } else {
            ok = false;
            self.fail("text", format!("case {ci} op {oi}: text differs, {}", first_diff(&out.text, want)));
        }
        if out.q == op["q"] {
            self.queries += 1;
        } else if ok {
            let mut what = String::new();
            for k in ["fe", "wf", "me", "de", "df", "ce", "mo", "ss"] {
                if out.q[k] != op["q"][k] {
                    what = format!("{k}: port {} occt {}", trunc(&out.q[k]), trunc(&op["q"][k]));
                    break;
                }
            }
            self.fail("query", format!("case {ci} op {oi}: query differs, {what}"));
        }
        let wv = op["v"].as_i64().unwrap() as i32;
        if out.valid == -3 {
            self.valid_gap += 1;
        } else if out.valid == wv || out.valid == -1 {
            self.valid_agree += 1;
        } else {
            self.fail("valid", format!("case {ci} op {oi}: valid port {} occt {wv}", out.valid));
        }
    }
    fn fail(&mut self, kind: &str, msg: String) {
        *self.by_kind.entry(kind.into()).or_default() += 1;
        self.fails.push(msg);
    }
    pub fn report(&self, name: &str) {
        println!(
            "{name}: {} ops, {} byte-identical, {} null in both, {} query lists equal, {} validity agreed ({} not checkable: occt-check gap), {} thrown in both, {} gaps, {} failures {:?}",
            self.ops,
            self.identical,
            self.null_both,
            self.queries,
            self.valid_agree,
            self.valid_gap,
            self.thrown,
            self.gaps,
            self.fails.len(),
            self.by_kind
        );
        for f in self.fails.iter().take(25) {
            println!("  {f}");
        }
    }
}

fn trunc(v: &Value) -> String {
    let s = v.to_string();
    if s.len() > 300 {
        format!("{}…", &s[..300])
    } else {
        s
    }
}

/// The same lines in any order (a Quilt result whose loose shapes OCCT adds in address order).
pub fn same_lines_unordered(a: &str, b: &str) -> bool {
    let mut x: Vec<&str> = a.lines().collect();
    let mut y: Vec<&str> = b.lines().collect();
    x.sort_unstable();
    y.sort_unstable();
    x == y
}
