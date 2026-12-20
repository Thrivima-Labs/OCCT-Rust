//! Shared golden runner for the occt-geom tests (adapted from occt-gp's): rebuilds gp objects from the flattened
//! inputs the oracles write (layouts in oracle/gp_common.hxx, read-only from occt-gp) and compares outputs per op
//! with occt_testkit::Agreement.
#![allow(dead_code)]

use occt_gp::*;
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
    pub fn int(&mut self) -> i32 {
        self.f() as i32
    }
    pub fn bool(&mut self) -> bool {
        self.f() != 0.0
    }
    /// `n` doubles.
    pub fn fs(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.f()).collect()
    }
    /// `n` ints.
    pub fn ints(&mut self, n: usize) -> Vec<i32> {
        (0..n).map(|_| self.int()).collect()
    }
    /// `n` points.
    pub fn pnts(&mut self, n: usize) -> Vec<Pnt> {
        (0..n).map(|_| self.pnt()).collect()
    }
    pub fn pnt2d(&mut self) -> Pnt2d {
        Pnt2d::new(self.f(), self.f())
    }
    pub fn vec2d(&mut self) -> Vec2d {
        Vec2d::new(self.f(), self.f())
    }
    pub fn dir2d(&mut self) -> Dir2d {
        Dir2d::from_xy_unchecked(XY::new(self.f(), self.f()))
    }
    pub fn pnts2d(&mut self, n: usize) -> Vec<Pnt2d> {
        (0..n).map(|_| self.pnt2d()).collect()
    }
    pub fn xyz(&mut self) -> XYZ {
        XYZ::new(self.f(), self.f(), self.f())
    }
    pub fn pnt(&mut self) -> Pnt {
        Pnt(self.xyz())
    }
    pub fn vec(&mut self) -> Vec3 {
        Vec3(self.xyz())
    }
    pub fn dir(&mut self) -> Dir {
        Dir::from_xyz_unchecked(self.xyz())
    }
    pub fn mat(&mut self) -> Mat {
        let mut m = Mat::default();
        for i in 0..3 {
            for j in 0..3 {
                m.m[i][j] = self.f();
            }
        }
        m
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
    pub fn trsf(&mut self) -> Trsf {
        let s = self.f();
        let form = TrsfForm::from_i32(self.int()).expect("form");
        let m = self.mat();
        let l = self.xyz();
        Trsf::from_parts_unchecked(s, form, m, l)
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
impl Put for Pnt2d {
    fn put(&self, o: &mut Out) {
        o.0.extend([self.x(), self.y()]);
    }
}
impl Put for Vec2d {
    fn put(&self, o: &mut Out) {
        o.0.extend([self.x(), self.y()]);
    }
}
impl Put for Dir2d {
    fn put(&self, o: &mut Out) {
        o.0.extend([self.x(), self.y()]);
    }
}
impl Put for Vec<f64> {
    fn put(&self, o: &mut Out) {
        o.0.extend(self);
    }
}
impl Put for occt_geom::CurveD1 {
    fn put(&self, o: &mut Out) {
        self.p.put(o);
        self.d1.put(o);
    }
}
impl Put for occt_geom::CurveD2 {
    fn put(&self, o: &mut Out) {
        self.p.put(o);
        self.d1.put(o);
        self.d2.put(o);
    }
}
impl Put for occt_geom::CurveD3 {
    fn put(&self, o: &mut Out) {
        self.p.put(o);
        self.d1.put(o);
        self.d2.put(o);
        self.d3.put(o);
    }
}
impl Put for occt_geom::SurfD1 {
    fn put(&self, o: &mut Out) {
        self.p.put(o);
        self.d1u.put(o);
        self.d1v.put(o);
    }
}
impl Put for occt_geom::SurfD2 {
    fn put(&self, o: &mut Out) {
        self.p.put(o);
        self.d1u.put(o);
        self.d1v.put(o);
        self.d2u.put(o);
        self.d2v.put(o);
        self.d2uv.put(o);
    }
}
impl Put for occt_geom::SurfD3 {
    fn put(&self, o: &mut Out) {
        self.p.put(o);
        self.d1u.put(o);
        self.d1v.put(o);
        self.d2u.put(o);
        self.d2v.put(o);
        self.d2uv.put(o);
        self.d3u.put(o);
        self.d3v.put(o);
        self.d3uuv.put(o);
        self.d3uvv.put(o);
    }
}
impl Put for occt_geom::Curve2dD1 {
    fn put(&self, o: &mut Out) {
        self.p.put(o);
        self.d1.put(o);
    }
}
impl Put for occt_geom::Curve2dD2 {
    fn put(&self, o: &mut Out) {
        self.p.put(o);
        self.d1.put(o);
        self.d2.put(o);
    }
}
impl Put for occt_geom::Curve2dD3 {
    fn put(&self, o: &mut Out) {
        self.p.put(o);
        self.d1.put(o);
        self.d2.put(o);
        self.d3.put(o);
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
impl Put for Mat {
    fn put(&self, o: &mut Out) {
        o.0.extend(self.to_array());
    }
}
impl Put for Ax1 {
    fn put(&self, o: &mut Out) {
        self.location().put(o);
        self.direction().put(o);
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
impl Put for Trsf {
    fn put(&self, o: &mut Out) {
        o.0.push(self.scale_factor());
        o.0.push(self.form() as i32 as f64);
        self.h_vectorial_part().put(o);
        self.translation_part().put(o);
    }
}

/// Builds an output list: `out!(a, b, c)`.
#[macro_export]
macro_rules! out {
    ($($x:expr),* $(,)?) => {{
        let mut o = $crate::common::Out::default();
        $( $crate::common::Put::put(&$x, &mut o); )*
        Ok(o.0)
    }};
}

pub type R = occt_geom::Result<Vec<f64>>;

/// What an evaluator returns for an op it does not know.
pub const UNKNOWN: occt_geom::Error = occt_geom::Error::NotImplemented("unknown golden op");

/// Runs every case of `goldens/<name>.json` through `eval` (which returns Err(UNKNOWN) for an op it does not know: that
/// fails the test, so every golden op is covered). Asserts per op that errors agree and that the worst ulps is within
/// `budget(op)`. Returns the per-op agreements.
pub fn run(
    name: &str,
    eval: impl Fn(&str, &mut In) -> R,
    budget: impl Fn(&str) -> u64,
) -> BTreeMap<String, Agreement> {
    let cases = golden(name);
    let mut stats: BTreeMap<String, Agreement> = BTreeMap::new();
    let mut errs: BTreeMap<String, u64> = BTreeMap::new();
    let mut failures = Vec::new();
    for (ci, c) in cases.iter().enumerate() {
        let op = c["op"].as_str().unwrap().to_string();
        let a: Vec<f64> = c["a"].as_array().unwrap().iter().map(f).collect();
        let mut inp = In { a: &a, i: 0 };
        let res = eval(&op, &mut inp);
        if res == Err(UNKNOWN) {
            panic!("{name}: no evaluator for op {op}");
        }
        let st = stats.entry(op.clone()).or_default();
        let expect_err = c.get("e").is_some();
        match (res, expect_err) {
            (Err(_), true) => {
                *errs.entry(op.clone()).or_default() += 1;
            }
            (Err(e), false) => failures.push(format!(
                "case {ci} {op}: rust error {e}, OCCT returned a value"
            )),
            (Ok(_), true) => failures.push(format!(
                "case {ci} {op}: OCCT raised, rust returned a value"
            )),
            (Ok(r), false) => {
                let o: Vec<f64> = c["r"].as_array().unwrap().iter().map(f).collect();
                if r.len() != o.len() {
                    failures.push(format!(
                        "case {ci} {op}: {} outputs, OCCT {}",
                        r.len(),
                        o.len()
                    ));
                    continue;
                }
                for (k, (x, y)) in r.iter().zip(&o).enumerate() {
                    st.check(|| format!("case {ci} {op}[{k}] a={a:?}"), *x, *y);
                }
            }
        }
    }
    let mut total = Agreement::default();
    for (op, st) in &stats {
        let e = errs.get(op).copied().unwrap_or(0);
        eprintln!(
            "{name}/{op:<32} {:>6} values {:>6} exact  worst {:>3} ulps  {:>3} errors agreed",
            st.compared, st.exact, st.max_ulps, e
        );
        total.compared += st.compared;
        total.exact += st.exact;
        total.max_ulps = total.max_ulps.max(st.max_ulps);
    }
    eprintln!(
        "{name}: {} cases, {} values compared, {} bit-identical, worst {} ulps, {} errors agreed",
        cases.len(),
        total.compared,
        total.exact,
        total.max_ulps,
        errs.values().sum::<u64>()
    );
    for (op, st) in &stats {
        let b = budget(op);
        if st.max_ulps > b {
            failures.push(format!(
                "{op}: worst {} ulps > budget {b}: {}",
                st.max_ulps, st.worst
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures
            .iter()
            .take(40)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
    stats
}

// Curves and surfaces: position, then lengths (oracle/gp_shapes.cpp layout). Inputs are rebuilt exactly (the
// constructors' checks hold for every golden input).
impl In<'_> {
    pub fn lin(&mut self) -> Lin {
        Lin::new(self.ax1())
    }
    pub fn pln(&mut self) -> Pln {
        Pln::new(self.ax3())
    }
    pub fn circ(&mut self) -> Circ {
        Circ::new(self.ax2(), self.f()).unwrap()
    }
    pub fn elips(&mut self) -> Elips {
        Elips::new(self.ax2(), self.f(), self.f()).unwrap()
    }
    pub fn hypr(&mut self) -> Hypr {
        Hypr::new(self.ax2(), self.f(), self.f()).unwrap()
    }
    pub fn parab(&mut self) -> Parab {
        Parab::new(self.ax2(), self.f()).unwrap()
    }
    pub fn cylinder(&mut self) -> Cylinder {
        Cylinder::new(self.ax3(), self.f()).unwrap()
    }
    pub fn cone(&mut self) -> Cone {
        let a = self.ax3();
        let (r, ang) = (self.f(), self.f());
        Cone::new(a, ang, r).unwrap()
    }
    pub fn sphere(&mut self) -> Sphere {
        Sphere::new(self.ax3(), self.f()).unwrap()
    }
    pub fn torus(&mut self) -> Torus {
        Torus::new(self.ax3(), self.f(), self.f()).unwrap()
    }
}

impl Put for Lin {
    fn put(&self, o: &mut Out) {
        self.position().put(o)
    }
}
impl Put for Pln {
    fn put(&self, o: &mut Out) {
        self.position().put(o)
    }
}
impl Put for Circ {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        o.0.push(self.radius());
    }
}
impl Put for Elips {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        o.0.extend([self.major_radius(), self.minor_radius()]);
    }
}
impl Put for Hypr {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        o.0.extend([self.major_radius(), self.minor_radius()]);
    }
}
impl Put for Parab {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        o.0.push(self.focal());
    }
}
impl Put for Cylinder {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        o.0.push(self.radius());
    }
}
impl Put for Cone {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        o.0.extend([self.ref_radius(), self.semi_angle()]);
    }
}
impl Put for Sphere {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        o.0.push(self.radius());
    }
}
impl Put for Torus {
    fn put(&self, o: &mut Out) {
        self.position().put(o);
        o.0.extend([self.major_radius(), self.minor_radius()]);
    }
}
impl<const N: usize> Put for [f64; N] {
    fn put(&self, o: &mut Out) {
        o.0.extend(self);
    }
}
impl<A: Put, B: Put, C: Put, D: Put> Put for (A, B, C, D) {
    fn put(&self, o: &mut Out) {
        self.0.put(o);
        self.1.put(o);
        self.2.put(o);
        self.3.put(o);
    }
}
