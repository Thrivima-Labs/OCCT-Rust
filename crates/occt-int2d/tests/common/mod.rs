//! Shared helpers for the occt-int2d golden tests: rebuild conics and domains from oracle/int2d_common.hxx
//! descriptions and compare an intersection result with OCCT's.
#![allow(dead_code)]

use occt_gp::{Ax2d, Circ2d, Dir2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt2d};
use occt_int2d::{Domain, Intersection, IntersectionPoint, Position, Situation, Transition, TypeTrans};
use occt_testkit::{f, fs, Agreement};
use serde_json::Value;

pub enum Conic {
    Lin(Lin2d),
    Circ(Circ2d),
    Elips(Elips2d),
    Hypr(Hypr2d),
    Parab(Parab2d),
}

pub fn conic(v: &Value) -> Conic {
    let c = fs(v);
    let ax = Ax2d::new(Pnt2d::new(c[1], c[2]), Dir2d::new(c[3], c[4]).unwrap());
    let sense = c[5] != 0.0;
    match c[0] as i32 {
        0 => Conic::Lin(Lin2d::new(Pnt2d::new(c[1], c[2]), Dir2d::new(c[3], c[4]).unwrap())),
        1 => Conic::Circ(Circ2d::new(&ax, c[6], sense).unwrap()),
        2 => Conic::Elips(Elips2d::new(&ax, c[6], c[7], sense).unwrap()),
        3 => Conic::Hypr(Hypr2d::new(&ax, c[6], c[7], sense).unwrap()),
        _ => Conic::Parab(Parab2d::new(&ax, c[6], sense).unwrap()),
    }
}

pub fn domain(v: &Value) -> Domain {
    let d = fs(v);
    let p1 = Pnt2d::new(d[1], d[2]);
    let p2 = Pnt2d::new(d[5], d[6]);
    let mut dom = match d[0] as i32 {
        3 => Domain::new(&p1, d[3], d[4], &p2, d[7], d[8]),
        1 => Domain::new_half(&p1, d[3], d[4], true),
        2 => Domain::new_half(&p2, d[7], d[8], false),
        _ => Domain::default(),
    };
    if d[9] != 0.0 {
        dom.set_equivalent_parameters(d[10], d[11]).unwrap();
    }
    dom
}

fn pos_code(p: Position) -> f64 {
    match p {
        Position::Head => 0.0,
        Position::Middle => 1.0,
        Position::End => 2.0,
    }
}

pub fn transition(t: &Transition) -> [f64; 5] {
    let ty = match t.transition_type() {
        TypeTrans::In => 0.0,
        TypeTrans::Out => 1.0,
        TypeTrans::Touch => 2.0,
        TypeTrans::Undecided => 3.0,
    };
    let mut r = [pos_code(t.position_on_curve()), ty, -1.0, -1.0, -1.0];
    if t.transition_type() != TypeTrans::Undecided {
        r[2] = if t.is_tangent().unwrap() { 1.0 } else { 0.0 };
        if t.transition_type() == TypeTrans::Touch {
            r[3] = match t.situation().unwrap() {
                Situation::Inside => 0.0,
                Situation::Outside => 1.0,
                Situation::Unknown => 2.0,
            };
            r[4] = if t.is_opposite().unwrap() { 1.0 } else { 0.0 };
        }
    }
    r
}

/// The 4 numbers and the 10 transition codes of a point.
pub fn point(p: &IntersectionPoint) -> ([f64; 4], [f64; 10]) {
    let t1 = transition(p.transition_of_first());
    let t2 = transition(p.transition_of_second());
    let mut t = [0.0; 10];
    t[..5].copy_from_slice(&t1);
    t[5..].copy_from_slice(&t2);
    ([p.value().x(), p.value().y(), p.param_on_first(), p.param_on_second()], t)
}

/// Counters for a golden comparison: numbers by ULP, and exact structure (counts, transitions, flags).
#[derive(Default)]
pub struct Check {
    pub agree: Agreement,
    pub cases: usize,
    pub errors: usize,
    pub points: usize,
    pub segments: usize,
    pub structure_fail: Vec<String>,
}

impl Check {
    fn cmp_point(&mut self, id: &str, rp: &IntersectionPoint, o: &[f64]) {
        let (n, t) = point(rp);
        self.agree.check_all(id, &n, &o[..4]);
        if t[..] != o[4..14] {
            self.structure_fail.push(format!("{id}: transitions rust {t:?} occt {:?}", &o[4..14]));
        }
    }

    /// Compares a Rust result (Ok) or error with the golden case.
    pub fn compare(&mut self, id: &str, case: &Value, r: Result<&Intersection, String>) {
        self.cases += 1;
        if case.get("e").is_some() {
            self.errors += 1;
            if r.is_ok() {
                self.structure_fail.push(format!("{id}: OCCT threw, Rust did not"));
            }
            return;
        }
        let inter = match r {
            Ok(i) => i,
            Err(e) => {
                self.structure_fail.push(format!("{id}: Rust failed ({e}), OCCT did not"));
                return;
            }
        };
        let done = case["d"].as_i64().unwrap() != 0;
        if inter.is_done() != done {
            self.structure_fail.push(format!("{id}: done rust {} occt {done}", inter.is_done()));
            return;
        }
        if !done {
            return;
        }
        let pts = case["p"].as_array().unwrap();
        let segs = case["s"].as_array().unwrap();
        if inter.points().len() != pts.len() || inter.segments().len() != segs.len() {
            self.structure_fail.push(format!(
                "{id}: counts rust {}p {}s occt {}p {}s (rust {:?})",
                inter.points().len(),
                inter.segments().len(),
                pts.len(),
                segs.len(),
                inter.points().iter().map(|p| (p.param_on_first(), p.param_on_second())).collect::<Vec<_>>()
            ));
            return;
        }
        for (i, (rp, op)) in inter.points().iter().zip(pts).enumerate() {
            self.points += 1;
            self.cmp_point(&format!("{id} p{i}"), rp, &fs(op));
        }
        for (i, (rs, os)) in inter.segments().iter().zip(segs).enumerate() {
            self.segments += 1;
            let o = fs(os);
            let flags = [rs.is_opposite() as i32 as f64, rs.has_first_point() as i32 as f64, rs.has_last_point() as i32 as f64];
            if flags[..] != o[..3] {
                self.structure_fail.push(format!("{id} s{i}: flags rust {flags:?} occt {:?}", &o[..3]));
                continue;
            }
            if rs.has_first_point() {
                self.cmp_point(&format!("{id} s{i}.first"), rs.first_point().unwrap(), &o[3..17]);
            }
            if rs.has_last_point() {
                self.cmp_point(&format!("{id} s{i}.last"), rs.last_point().unwrap(), &o[17..31]);
            }
        }
    }

    pub fn finish(&self, name: &str, max_ulps: u64) {
        eprintln!(
            "{name}: {} cases ({} OCCT exceptions), {} points, {} segments, {} structure mismatches",
            self.cases,
            self.errors,
            self.points,
            self.segments,
            self.structure_fail.len()
        );
        for s in self.structure_fail.iter().take(30) {
            eprintln!("  {s}");
        }
        assert!(self.structure_fail.is_empty(), "{name}: {} structure mismatches", self.structure_fail.len());
        self.agree.assert_within(name, max_ulps);
    }
}

pub fn num(v: &Value) -> f64 {
    f(v)
}

/// Reads a curve description of oracle/geom2d_common.hxx (the kinds the int2d oracles write) and builds it with
/// the constructor OCCT used.
pub fn geom2d_curve(v: &Value) -> occt_geom::geom2d::HCurve2d {
    use occt_geom::geom2d::*;
    use occt_gp::{Ax22d, XY};
    use std::sync::Arc;
    struct In<'a> {
        a: &'a [f64],
        i: usize,
    }
    impl In<'_> {
        fn f(&mut self) -> f64 {
            self.i += 1;
            self.a[self.i - 1]
        }
        fn int(&mut self) -> i32 {
            self.f() as i32
        }
        fn fs(&mut self, n: usize) -> Vec<f64> {
            (0..n).map(|_| self.f()).collect()
        }
        fn ints(&mut self, n: usize) -> Vec<i32> {
            (0..n).map(|_| self.int()).collect()
        }
        fn pnt(&mut self) -> Pnt2d {
            Pnt2d::new(self.f(), self.f())
        }
        fn dir(&mut self) -> Dir2d {
            Dir2d::from_xy_unchecked(XY::new(self.f(), self.f()))
        }
        fn ax22d(&mut self) -> Ax22d {
            let (p, x, y) = (self.pnt(), self.dir(), self.dir());
            Ax22d::from_parts_unchecked(p, x, y)
        }
        fn curve(&mut self) -> Curve2d {
            let kind = self.int();
            match kind {
                0 => {
                    let (p, d) = (self.pnt(), self.dir());
                    Curve2d::Line(Line2d::new(Ax2d::new(p, d)))
                }
                1 => {
                    let a = self.ax22d();
                    Curve2d::Circle(Circle2d::from_ax22d(a, self.f()).unwrap())
                }
                2 => {
                    let a = self.ax22d();
                    let (m, n) = (self.f(), self.f());
                    Curve2d::Ellipse(Ellipse2d::from_ax22d(a, m, n).unwrap())
                }
                3 => {
                    let a = self.ax22d();
                    let (m, n) = (self.f(), self.f());
                    Curve2d::Hyperbola(Hyperbola2d::from_ax22d(a, m, n).unwrap())
                }
                4 => {
                    let a = self.ax22d();
                    Curve2d::Parabola(Parabola2d::from_ax22d(a, self.f()).unwrap())
                }
                5 => {
                    let n = self.int() as usize;
                    let p: Vec<Pnt2d> = (0..n).map(|_| self.pnt()).collect();
                    if self.f() != 0.0 {
                        let w = self.fs(n);
                        Curve2d::Bezier(BezierCurve2d::new_rational(p, &w).unwrap())
                    } else {
                        Curve2d::Bezier(BezierCurve2d::new(p).unwrap())
                    }
                }
                6 => {
                    let n = self.int() as usize;
                    let p: Vec<Pnt2d> = (0..n).map(|_| self.pnt()).collect();
                    let w = if self.f() != 0.0 { Some(self.fs(n)) } else { None };
                    let nk = self.int() as usize;
                    let k = self.fs(nk);
                    let m = self.ints(nk);
                    let (deg, per) = (self.int(), self.f() != 0.0);
                    Curve2d::BSpline(match w {
                        Some(w) => BSplineCurve2d::new_rational(p, w, k, m, deg, per).unwrap(),
                        None => BSplineCurve2d::new(p, k, m, deg, per).unwrap(),
                    })
                }
                7 => {
                    let (u1, u2, sense, adj) = (self.f(), self.f(), self.f() != 0.0, self.f() != 0.0);
                    let b = self.curve();
                    Curve2d::Trimmed(TrimmedCurve2d::new(Arc::new(b), u1, u2, sense, adj).unwrap())
                }
                8 => {
                    let off = self.f();
                    let b = self.curve();
                    Curve2d::Offset(OffsetCurve2d::new(Arc::new(b), off, false).unwrap())
                }
                _ => panic!("curve kind {kind}"),
            }
        }
    }
    let a = fs(v);
    let mut i = In { a: &a, i: 0 };
    Arc::new(i.curve())
}
