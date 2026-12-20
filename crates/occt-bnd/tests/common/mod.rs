//! Shared test helpers: replay the oracle's box recipes, rebuild gp objects from golden numbers.
#![allow(dead_code)]

use occt_bnd::{BndBox, BndBox2d};
use occt_gp::{Dir, Dir2d, Mat, Mat2d, Pnt, Pnt2d, Trsf, Trsf2d, TrsfForm, XY, XYZ};
use serde_json::Value;

pub use occt_testkit::{f, fs, golden, Agreement};

/// Reads numbers off a golden array in order.
pub struct Rd<'a> {
    pub v: &'a [f64],
    pub i: usize,
}

impl<'a> Rd<'a> {
    pub fn new(v: &'a [f64]) -> Self {
        Self { v, i: 0 }
    }
    pub fn n(&mut self) -> f64 {
        let x = self.v[self.i];
        self.i += 1;
        x
    }
    pub fn k(&mut self) -> usize {
        self.n() as usize
    }
    pub fn pnt(&mut self) -> Pnt {
        Pnt::new(self.n(), self.n(), self.n())
    }
    pub fn xyz(&mut self) -> XYZ {
        XYZ::new(self.n(), self.n(), self.n())
    }
    /// A direction exactly as OCCT stored it (already normalised by OCCT).
    pub fn dir(&mut self) -> Dir {
        let (x, y, z) = (self.n(), self.n(), self.n());
        Dir::from_xyz_unchecked(XYZ::new(x, y, z))
    }
    pub fn pnt2(&mut self) -> Pnt2d {
        Pnt2d::new(self.n(), self.n())
    }
    pub fn xy(&mut self) -> XY {
        XY::new(self.n(), self.n())
    }
    pub fn dir2(&mut self) -> Dir2d {
        Dir2d::from_xy_unchecked(XY::new(self.n(), self.n()))
    }
    pub fn trsf(&mut self) -> Trsf {
        let s = self.n();
        let form = TrsfForm::from_i32(self.n() as i32).unwrap();
        let mut m = [0.0; 9];
        for x in &mut m {
            *x = self.n();
        }
        let loc = self.xyz();
        Trsf::from_parts_unchecked(s, form, Mat::new(m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8]), loc)
    }
    pub fn trsf2(&mut self) -> Trsf2d {
        let s = self.n();
        let form = TrsfForm::from_i32(self.n() as i32).unwrap();
        let m = Mat2d { m: [[self.n(), self.n()], [self.n(), self.n()]] };
        let loc = self.xy();
        Trsf2d::from_parts_unchecked(s, form, m, loc)
    }
    pub fn box3(&mut self) -> BndBox {
        let n = self.k();
        let mut b = BndBox::new();
        for _ in 0..n {
            match self.k() {
                0 => b.set_void(),
                1 => b.set_whole(),
                2 => {
                    let a: Vec<f64> = (0..6).map(|_| self.n()).collect();
                    b.update(a[0], a[1], a[2], a[3], a[4], a[5]);
                }
                3 => {
                    let (x, y, z) = (self.n(), self.n(), self.n());
                    b.update_point(x, y, z)
                }
                4 => b.set_gap(self.n()),
                5 => b.enlarge(self.n()),
                6 => b.add_pnt(&self.pnt()),
                7 => b.add_dir(&self.dir()),
                8 => match self.k() {
                    0 => b.open_x_min(),
                    1 => b.open_x_max(),
                    2 => b.open_y_min(),
                    3 => b.open_y_max(),
                    4 => b.open_z_min(),
                    _ => b.open_z_max(),
                },
                9 => b.set(&self.pnt()),
                10 => {
                    let p = self.pnt();
                    b.set_dir(&p, &self.dir())
                }
                11 => {
                    let p = self.pnt();
                    b.add_pnt_dir(&p, &self.dir())
                }
                c => panic!("op {c}"),
            }
        }
        b
    }
    pub fn box2(&mut self) -> BndBox2d {
        let n = self.k();
        let mut b = BndBox2d::new();
        for _ in 0..n {
            match self.k() {
                0 => b.set_void(),
                1 => b.set_whole(),
                2 => {
                    let a: Vec<f64> = (0..4).map(|_| self.n()).collect();
                    b.update(a[0], a[1], a[2], a[3]);
                }
                3 => {
                    let (x, y) = (self.n(), self.n());
                    b.update_point(x, y)
                }
                4 => b.set_gap(self.n()),
                5 => b.enlarge(self.n()),
                6 => b.add_pnt(&self.pnt2()),
                7 => b.add_dir(&self.dir2()),
                8 => match self.k() {
                    0 => b.open_x_min(),
                    1 => b.open_x_max(),
                    2 => b.open_y_min(),
                    _ => b.open_y_max(),
                },
                9 => b.set(&self.pnt2()),
                10 => {
                    let p = self.pnt2();
                    b.set_dir(&p, &self.dir2())
                }
                11 => {
                    let p = self.pnt2();
                    b.add_pnt_dir(&p, &self.dir2())
                }
                c => panic!("op {c}"),
            }
        }
        b
    }
}

pub fn raw3(v: &mut Vec<f64>, b: &BndBox) {
    let (r, fl) = b.raw();
    v.extend_from_slice(&r);
    v.push(fl as f64);
}
pub fn raw2(v: &mut Vec<f64>, b: &BndBox2d) {
    let (r, fl) = b.raw();
    v.extend_from_slice(&r);
    v.push(fl as f64);
}
pub fn bf(x: bool) -> f64 {
    if x { 1.0 } else { 0.0 }
}

/// Per-op agreement table, so a failure names the op.
#[derive(Default)]
pub struct Table {
    pub ops: std::collections::BTreeMap<String, Agreement>,
    pub errors: u64,
}

impl Table {
    pub fn check(&mut self, op: &str, case: usize, rust: &[f64], occt: &[f64]) {
        let a = self.ops.entry(op.to_string()).or_default();
        assert_eq!(rust.len(), occt.len(), "{op} case {case}: length");
        for (i, (r, o)) in rust.iter().zip(occt).enumerate() {
            a.check(|| format!("{op} case {case} [{i}]"), *r, *o);
        }
    }
    pub fn finish(&self, name: &str, budget: u64) {
        let mut total = Agreement::default();
        for (op, a) in &self.ops {
            a.assert_within(&format!("{name}/{op}"), budget);
            total.compared += a.compared;
            total.exact += a.exact;
            total.max_ulps = total.max_ulps.max(a.max_ulps);
        }
        eprintln!("{name}: total {} values, {} bit-identical, worst {} ulps, {} errors agreed", total.compared, total.exact, total.max_ulps, self.errors);
    }
}

/// Runs every case of a golden: `f(op, args)` returns `Ok(values)` or `Err(())` for an OCCT exception.
pub fn run(name: &str, budget: u64, mut fun: impl FnMut(&str, &mut Rd) -> Result<Vec<f64>, ()>) {
    let cases = golden(name);
    let mut t = Table::default();
    for (i, c) in cases.iter().enumerate() {
        let op = c["op"].as_str().unwrap();
        let a = fs(&c["a"]);
        let mut rd = Rd::new(&a);
        let got = fun(op, &mut rd);
        match (&c.get("e"), got) {
            (Some(_), Err(())) => t.errors += 1,
            (Some(_), Ok(v)) => panic!("{op} case {i}: OCCT threw, Rust returned {v:?}"),
            (None, Err(())) => panic!("{op} case {i}: Rust failed, OCCT returned {:?}", c["r"]),
            (None, Ok(v)) => t.check(op, i, &v, &fs(&c["r"])),
        }
    }
    t.finish(name, budget);
}

pub fn val(v: &Value) -> f64 {
    f(v)
}

/// The Geom curve encoding of oracle/extrema_common.hxx (codes 0 line .. 8 Bezier; Ax2 as P, N, X, Y).
pub fn build_curve(rd: &mut Rd) -> occt_geom::Result<occt_geom::Curve> {
    use occt_geom::*;
    use occt_gp::{Ax1, Ax2};
    use std::sync::Arc;
    fn ax2(rd: &mut Rd) -> Ax2 {
        let (p, n, x, y) = (rd.pnt(), rd.dir(), rd.dir(), rd.dir());
        Ax2::from_parts_unchecked(p, n, x, y)
    }
    let b = |x: f64| x != 0.0;
    Ok(match rd.k() {
        0 => {
            let (p, d) = (rd.pnt(), rd.dir());
            Line::new(Ax1::new(p, d)).into()
        }
        1 => {
            let a = ax2(rd);
            Circle::new(a, rd.n())?.into()
        }
        2 => {
            let a = ax2(rd);
            let (r1, r2) = (rd.n(), rd.n());
            Ellipse::new(a, r1, r2)?.into()
        }
        3 => {
            let a = ax2(rd);
            let (r1, r2) = (rd.n(), rd.n());
            Hyperbola::new(a, r1, r2)?.into()
        }
        4 => {
            let a = ax2(rd);
            Parabola::new(a, rd.n())?.into()
        }
        5 => {
            let (u1, u2, s, adj) = (rd.n(), rd.n(), b(rd.n()), b(rd.n()));
            let bc = build_curve(rd)?;
            TrimmedCurve::new(Arc::new(bc), u1, u2, s, adj)?.into()
        }
        6 => {
            let (off, d, nc) = (rd.n(), rd.dir(), b(rd.n()));
            let bc = build_curve(rd)?;
            OffsetCurve::new(Arc::new(bc), off, d, nc)?.into()
        }
        7 => {
            let (deg, per, rat, nk) = (rd.n() as i32, b(rd.n()), b(rd.n()), rd.k());
            let knots: Vec<f64> = (0..nk).map(|_| rd.n()).collect();
            let mults: Vec<i32> = (0..nk).map(|_| rd.n() as i32).collect();
            let np = rd.k();
            let poles: Vec<_> = (0..np).map(|_| rd.pnt()).collect();
            if rat {
                let w: Vec<f64> = (0..np).map(|_| rd.n()).collect();
                BSplineCurve::new_rational(poles, w, knots, mults, deg, per, true)?.into()
            } else {
                BSplineCurve::new(poles, knots, mults, deg, per)?.into()
            }
        }
        8 => {
            let (np, rat) = (rd.k(), b(rd.n()));
            let poles: Vec<_> = (0..np).map(|_| rd.pnt()).collect();
            if rat {
                let w: Vec<f64> = (0..np).map(|_| rd.n()).collect();
                BezierCurve::new_rational(poles, w)?.into()
            } else {
                BezierCurve::new(poles)?.into()
            }
        }
        k => panic!("curve code {k}"),
    })
}

/// The Geom2d curve description of oracle/geom2d_common.hxx (kinds 0 line .. 8 offset; Ax22d as P, X, Y).
pub fn build_curve2d(rd: &mut Rd) -> occt_geom::Result<occt_geom::geom2d::Curve2d> {
    use occt_geom::geom2d::*;
    use occt_gp::{Ax22d, Ax2d};
    use std::sync::Arc;
    fn ax22(rd: &mut Rd) -> Ax22d {
        let (p, x, y) = (rd.pnt2(), rd.dir2(), rd.dir2());
        Ax22d::from_parts_unchecked(p, x, y)
    }
    let kind = rd.k();
    Ok(match kind {
        0 => {
            let (p, d) = (rd.pnt2(), rd.dir2());
            Curve2d::Line(Line2d::new(Ax2d::new(p, d)))
        }
        1 => {
            let a = ax22(rd);
            Curve2d::Circle(Circle2d::from_ax22d(a, rd.n())?)
        }
        2 => {
            let a = ax22(rd);
            let (m, n) = (rd.n(), rd.n());
            Curve2d::Ellipse(Ellipse2d::from_ax22d(a, m, n)?)
        }
        3 => {
            let a = ax22(rd);
            let (m, n) = (rd.n(), rd.n());
            Curve2d::Hyperbola(Hyperbola2d::from_ax22d(a, m, n)?)
        }
        4 => {
            let a = ax22(rd);
            Curve2d::Parabola(Parabola2d::from_ax22d(a, rd.n())?)
        }
        5 => {
            let n = rd.k();
            let p: Vec<_> = (0..n).map(|_| rd.pnt2()).collect();
            if rd.n() != 0.0 {
                let w: Vec<f64> = (0..n).map(|_| rd.n()).collect();
                Curve2d::Bezier(BezierCurve2d::new_rational(p, &w)?)
            } else {
                Curve2d::Bezier(BezierCurve2d::new(p)?)
            }
        }
        6 => {
            let n = rd.k();
            let p: Vec<_> = (0..n).map(|_| rd.pnt2()).collect();
            let w = if rd.n() != 0.0 { Some((0..n).map(|_| rd.n()).collect::<Vec<f64>>()) } else { None };
            let nk = rd.k();
            let k: Vec<f64> = (0..nk).map(|_| rd.n()).collect();
            let m: Vec<i32> = (0..nk).map(|_| rd.n() as i32).collect();
            let (deg, per) = (rd.n() as i32, rd.n() != 0.0);
            Curve2d::BSpline(match w {
                Some(w) => BSplineCurve2d::new_rational(p, w, k, m, deg, per)?,
                None => BSplineCurve2d::new(p, k, m, deg, per)?,
            })
        }
        7 => {
            let (u1, u2, s, adj) = (rd.n(), rd.n(), rd.n() != 0.0, rd.n() != 0.0);
            let b = build_curve2d(rd)?;
            Curve2d::Trimmed(TrimmedCurve2d::new(Arc::new(b), u1, u2, s, adj)?)
        }
        8 => {
            let off = rd.n();
            let b = build_curve2d(rd)?;
            Curve2d::Offset(OffsetCurve2d::new(Arc::new(b), off, false)?)
        }
        k => panic!("curve2d kind {k}"),
    })
}
