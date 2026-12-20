//! Shared golden runner for the occt-intana tests: rebuilds the inputs the oracles flatten (layouts in
//! oracle/intana_common.hxx) and compares the flattened outputs with occt_testkit::Agreement, per op.
#![allow(dead_code)]

use occt_gp::*;
use occt_intana::QuadQuadGeo;
use occt_testkit::{f, golden, Agreement};
use std::collections::BTreeMap;

/// Reads flattened inputs in order.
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
    pub fn b(&mut self) -> bool {
        self.f() != 0.0
    }
    pub fn int(&mut self) -> i32 {
        self.f() as i32
    }
    pub fn xyz(&mut self) -> XYZ {
        XYZ::new(self.f(), self.f(), self.f())
    }
    pub fn pnt(&mut self) -> Pnt {
        Pnt(self.xyz())
    }
    pub fn dir(&mut self) -> Dir {
        Dir::from_xyz_unchecked(self.xyz())
    }
    pub fn ax2(&mut self) -> Ax2 {
        let (p, n, x, y) = (self.pnt(), self.dir(), self.dir(), self.dir());
        Ax2::from_parts_unchecked(p, n, x, y)
    }
    pub fn ax3(&mut self) -> Ax3 {
        let (p, n, x, y) = (self.pnt(), self.dir(), self.dir(), self.dir());
        Ax3::from_parts_unchecked(p, n, x, y)
    }
    pub fn pln(&mut self) -> Pln {
        Pln::new(self.ax3())
    }
    pub fn cyl(&mut self) -> Cylinder {
        let a = self.ax3();
        Cylinder::new(a, self.f()).expect("cylinder")
    }
    pub fn cone(&mut self) -> Cone {
        let a = self.ax3();
        let ang = self.f();
        Cone::new(a, ang, self.f()).expect("cone")
    }
    pub fn sph(&mut self) -> Sphere {
        let a = self.ax3();
        Sphere::new(a, self.f()).expect("sphere")
    }
    pub fn tor(&mut self) -> Torus {
        let a = self.ax3();
        let rr = self.f();
        Torus::new(a, rr, self.f()).expect("torus")
    }
    pub fn lin(&mut self) -> Lin {
        let p = self.pnt();
        Lin::from_pnt_dir(p, self.dir())
    }
    pub fn circ(&mut self) -> Circ {
        let a = self.ax2();
        Circ::new(a, self.f()).expect("circ")
    }
    pub fn elips(&mut self) -> Elips {
        let a = self.ax2();
        let rr = self.f();
        Elips::new(a, rr, self.f()).expect("elips")
    }
    pub fn hypr(&mut self) -> Hypr {
        let a = self.ax2();
        let rr = self.f();
        Hypr::new(a, rr, self.f()).expect("hypr")
    }
    pub fn parab(&mut self) -> Parab {
        let a = self.ax2();
        Parab::new(a, self.f()).expect("parab")
    }
    pub fn xy(&mut self) -> XY {
        XY::new(self.f(), self.f())
    }
    pub fn pnt2d(&mut self) -> Pnt2d {
        Pnt2d::new(self.f(), self.f())
    }
    pub fn dir2d(&mut self) -> Dir2d {
        Dir2d::from_xy_unchecked(self.xy())
    }
}

/// Flattened outputs, in the oracle's layout.
#[derive(Default)]
pub struct Out(pub Vec<f64>);

pub trait Put {
    fn put(&self, o: &mut Out);
}
impl Put for f64 {
    fn put(&self, o: &mut Out) {
        o.0.push(*self);
    }
}
impl Put for i32 {
    fn put(&self, o: &mut Out) {
        o.0.push(*self as f64);
    }
}
impl Put for bool {
    fn put(&self, o: &mut Out) {
        o.0.push(if *self { 1.0 } else { 0.0 });
    }
}
impl Put for XYZ {
    fn put(&self, o: &mut Out) {
        o.0.extend([self.x, self.y, self.z]);
    }
}
impl Put for XY {
    fn put(&self, o: &mut Out) {
        o.0.extend([self.x, self.y]);
    }
}
impl Put for Pnt2d {
    fn put(&self, o: &mut Out) {
        o.0.extend([self.x(), self.y()]);
    }
}
impl Put for Pnt {
    fn put(&self, o: &mut Out) {
        self.0.put(o)
    }
}
impl Put for Vec3 {
    fn put(&self, o: &mut Out) {
        self.0.put(o)
    }
}
impl Put for Dir {
    fn put(&self, o: &mut Out) {
        self.xyz().put(o)
    }
}
impl Put for Ax2 {
    fn put(&self, o: &mut Out) {
        self.location().put(o);
        self.direction().put(o);
        self.x_direction().put(o);
        self.y_direction().put(o);
    }
}
impl Put for Ax3 {
    fn put(&self, o: &mut Out) {
        self.location().put(o);
        self.direction().put(o);
        self.x_direction().put(o);
        self.y_direction().put(o);
    }
}
impl Put for Lin {
    fn put(&self, o: &mut Out) {
        self.location().put(o);
        self.direction().put(o);
    }
}
impl Put for Circ {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        self.radius().put(o);
    }
}
impl Put for Elips {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        self.major_radius().put(o);
        self.minor_radius().put(o);
    }
}
impl Put for Hypr {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        self.major_radius().put(o);
        self.minor_radius().put(o);
    }
}
impl Put for Parab {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        self.focal().put(o);
    }
}

impl Out {
    pub fn p<T: Put>(&mut self, x: T) -> &mut Self {
        x.put(self);
        self
    }
    /// The oracle's `guarded`: -1 on an error, else 1 then the value.
    pub fn g<T: Put, E>(&mut self, r: std::result::Result<T, E>) -> &mut Self {
        match r {
            Ok(x) => {
                self.0.push(1.0);
                x.put(self);
            }
            Err(_) => self.0.push(-1.0),
        }
        self
    }
}

/// The QuadQuadGeo dump of intana_common.hxx.
pub fn put_qqg(o: &mut Out, g: &QuadQuadGeo) {
    let s = g.state();
    o.p(s.done).p(s.nbint).p(s.typeres as i32 as f64);
    for p in s.pts {
        o.p(p);
    }
    for d in s.dirs {
        o.p(d);
    }
    for v in s.params {
        o.p(v);
    }
    o.p(s.common_gen).p(s.p_char);
    let nmax = s.nbint.max(0) + 1;
    for n in 1..=nmax {
        o.g(g.point(n));
    }
    for n in 1..=nmax {
        o.g(g.line(n));
    }
    for n in 1..=nmax {
        o.g(g.circle(n));
    }
    for n in 1..=nmax {
        o.g(g.ellipse(n));
    }
    for n in 1..=nmax {
        o.g(g.parabola(n));
    }
    for n in 1..=nmax {
        o.g(g.hyperbola(n));
    }
}

/// What an evaluator returns: Some(outputs), or None for an OCCT exception.
pub type R = Option<Vec<f64>>;

/// Runs every case of `goldens/<name>.json` through `eval` (panics on an unknown op). Asserts per op that errors
/// agree, output lengths agree, and that the worst ulps is within `budget(op)`. Returns the per-op agreements.
pub fn run(name: &str, eval: impl Fn(&str, &mut In) -> R, budget: impl Fn(&str) -> u64) -> BTreeMap<String, Agreement> {
    let cases = golden(name);
    let mut stats: BTreeMap<String, Agreement> = BTreeMap::new();
    let mut failures = Vec::new();
    for (ci, c) in cases.iter().enumerate() {
        let op = c["op"].as_str().unwrap().to_string();
        let a: Vec<f64> = c["a"].as_array().unwrap().iter().map(f).collect();
        let mut inp = In { a: &a, i: 0 };
        let res = eval(&op, &mut inp);
        let st = stats.entry(op.clone()).or_default();
        let expect_err = c.get("e").is_some();
        match (res, expect_err) {
            (None, true) => {}
            (None, false) => failures.push(format!("case {ci} {op}: rust raised, OCCT returned a value")),
            (Some(_), true) => failures.push(format!("case {ci} {op}: OCCT raised, rust returned a value")),
            (Some(r), false) => {
                let o: Vec<f64> = c["r"].as_array().unwrap().iter().map(f).collect();
                if r.len() != o.len() {
                    let k = r.iter().zip(&o).position(|(x, y)| occt_testkit::ulps(*x, *y) != 0).unwrap_or(r.len().min(o.len()));
                    failures.push(format!(
                        "case {ci} {op}: {} outputs, OCCT {}; first difference at {k}: rust {:?} occt {:?} (a={a:?})",
                        r.len(),
                        o.len(),
                        &r[k.saturating_sub(3)..(k + 6).min(r.len())],
                        &o[k.saturating_sub(3)..(k + 6).min(o.len())]
                    ));
                    continue;
                }
                for (k, (x, y)) in r.iter().zip(&o).enumerate() {
                    st.check(|| format!("case {ci} {op}[{k}]"), *x, *y);
                }
            }
        }
    }
    for f in failures.iter().take(20) {
        eprintln!("{f}");
    }
    assert!(failures.is_empty(), "{name}: {} structural failures", failures.len());
    let mut over = Vec::new();
    for (op, st) in &stats {
        if st.max_ulps <= budget(op) {
            st.assert_within(&format!("{name}/{op}"), budget(op));
        } else {
            eprintln!(
                "{name}/{op}: OVER BUDGET {} > {}: {} compared, {} exact; {}",
                st.max_ulps,
                budget(op),
                st.compared,
                st.exact,
                st.worst
            );
            over.push(op.clone());
        }
    }
    assert!(over.is_empty(), "{name}: over budget: {over:?}");
    stats
}
