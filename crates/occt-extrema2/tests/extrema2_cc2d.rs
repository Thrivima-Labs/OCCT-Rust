//! 2D curve/curve extrema against goldens/extrema2_cc2d.json (oracle/extrema2_cc2d.cpp): Extrema_ExtCC2d
//! (ExtElC2d and Extrema_ECC2d), its evaluation count, Geom2dAPI_ExtremaCurveCurve, Extrema_ExtPC2d and
//! Extrema_LocateExtPC2d.
mod common;
use common::curves2d::curve2d;
use common::*;
use occt_extrema2::curve::Curve2;
use occt_extrema2::ext_cc2d::{ExtCC2d, ExtremaCurveCurve2d};
use occt_extrema2::ext_pc2d::ExtPC2d;
use occt_extrema2::extrema2d::Curve2dTool;
use occt_extrema2::locate_ext_pc::LocateExtPC2d;
use occt_geom::geom2d::{BSplineCurve2d, BezierCurve2d, HCurve2d};
use occt_geom::{CurveType, Geom2dAdaptorCurve, Shape};
use occt_extrema2::gcpnts_td::{GcCurve, PolyFacts, TangentialDeflection};
use occt_gp::{Circ2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt, Pnt2d, Vec2d, Vec3};
use std::cell::Cell;

type R<T> = occt_extrema2::Result<T>;

/// The oracle's Count2d: a Geom2dAdaptor_Curve counting its evaluations.
struct Counting<'a> {
    c: &'a Geom2dAdaptorCurve,
    n: Cell<u64>,
    k: [Cell<u64>; 4],
}
impl<'a> Counting<'a> {
    fn new(c: &'a Geom2dAdaptorCurve) -> Self {
        Counting { c, n: Cell::new(0), k: Default::default() }
    }
    fn tick(&self, i: usize) {
        self.n.set(self.n.get() + 1);
        self.k[i].set(self.k[i].get() + 1);
    }
}
impl Curve2dTool for Counting<'_> {
    fn first_parameter(&self) -> f64 {
        self.c.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.c.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        self.c.get_type()
    }
    fn nb_intervals(&self, s: Shape) -> R<i32> {
        Curve2dTool::nb_intervals(self.c, s)
    }
    fn intervals(&self, s: Shape) -> R<Vec<f64>> {
        Curve2dTool::intervals(self.c, s)
    }
    fn is_periodic(&self) -> R<bool> {
        Curve2dTool::is_periodic(self.c)
    }
    fn period(&self) -> R<f64> {
        Curve2dTool::period(self.c)
    }
    fn resolution(&self, r: f64) -> f64 {
        Curve2dTool::resolution(self.c, r)
    }
    fn value(&self, u: f64) -> R<Pnt2d> {
        self.tick(0);
        Curve2dTool::value(self.c, u)
    }
    fn d1(&self, u: f64) -> R<(Pnt2d, Vec2d)> {
        self.tick(1);
        Curve2dTool::d1(self.c, u)
    }
    fn d2(&self, u: f64) -> R<(Pnt2d, Vec2d, Vec2d)> {
        self.tick(2);
        Curve2dTool::d2(self.c, u)
    }
    fn dn(&self, u: f64, n: i32) -> R<Vec2d> {
        self.tick(3);
        Curve2dTool::dn(self.c, u, n)
    }
    fn line(&self) -> R<Lin2d> {
        Curve2dTool::line(self.c)
    }
    fn circle(&self) -> R<Circ2d> {
        Curve2dTool::circle(self.c)
    }
    fn ellipse(&self) -> R<Elips2d> {
        Curve2dTool::ellipse(self.c)
    }
    fn hyperbola(&self) -> R<Hypr2d> {
        Curve2dTool::hyperbola(self.c)
    }
    fn parabola(&self) -> R<Parab2d> {
        Curve2dTool::parabola(self.c)
    }
    fn bezier(&self) -> R<&BezierCurve2d> {
        Curve2dTool::bezier(self.c)
    }
    fn bspline(&self) -> R<&BSplineCurve2d> {
        Curve2dTool::bspline(self.c)
    }
    fn tangential_parameters(&self, ang: f64, defl: f64, min_pts: i32, utol: f64, min_len: f64) -> R<Vec<f64>> {
        let g = TangentialDeflection::new_all(self, ang, defl, min_pts, utol, min_len)?;
        Ok(g.parameters().to_vec())
    }
}
/// GCPnts_TangentialDeflection on the counting adaptor (Extrema_Curve2dTool::DeflCurvIntervals): evaluations
/// through the adaptor are counted, the Geom curve's own DN is not (OCCT calls C.BSpline()->DN).
impl GcCurve for Counting<'_> {
    const IS_3D: bool = false;
    fn first_parameter(&self) -> f64 {
        GcCurve::first_parameter(self.c)
    }
    fn last_parameter(&self) -> f64 {
        GcCurve::last_parameter(self.c)
    }
    fn get_type(&self) -> CurveType {
        GcCurve::get_type(self.c)
    }
    fn nb_intervals(&self, s: Shape) -> R<i32> {
        GcCurve::nb_intervals(self.c, s)
    }
    fn intervals(&self, s: Shape) -> R<Vec<f64>> {
        GcCurve::intervals(self.c, s)
    }
    fn resolution(&self, r: f64) -> R<f64> {
        GcCurve::resolution(self.c, r)
    }
    fn is_periodic(&self) -> R<bool> {
        GcCurve::is_periodic(self.c)
    }
    fn is_rational(&self) -> R<bool> {
        GcCurve::is_rational(self.c)
    }
    fn degree(&self) -> R<i32> {
        GcCurve::degree(self.c)
    }
    fn nb_poles(&self) -> R<i32> {
        GcCurve::nb_poles(self.c)
    }
    fn circle_radius(&self) -> R<f64> {
        GcCurve::circle_radius(self.c)
    }
    fn d0(&self, u: f64) -> R<Pnt> {
        self.tick(0);
        GcCurve::d0(self.c, u)
    }
    fn d1(&self, u: f64) -> R<(Pnt, Vec3)> {
        self.tick(1);
        GcCurve::d1(self.c, u)
    }
    fn d2(&self, u: f64) -> R<(Pnt, Vec3, Vec3)> {
        self.tick(2);
        GcCurve::d2(self.c, u)
    }
    fn dn(&self, u: f64, n: i32) -> R<Vec3> {
        self.tick(3);
        GcCurve::dn(self.c, u, n)
    }
    fn bezier_facts(&self) -> R<PolyFacts> {
        GcCurve::bezier_facts(self.c)
    }
    fn bspline_facts(&self) -> R<PolyFacts> {
        GcCurve::bspline_facts(self.c)
    }
    fn bezier_dn(&self, u: f64, n: i32) -> R<Vec3> {
        GcCurve::bezier_dn(self.c, u, n)
    }
    fn bspline_dn(&self, u: f64, n: i32) -> R<Vec3> {
        GcCurve::bspline_dn(self.c, u, n)
    }
}
impl Curve2 for Counting<'_> {
    fn is_closed(&self) -> R<bool> {
        Curve2::is_closed(self.c)
    }
    fn degree(&self) -> R<i32> {
        Curve2::degree(self.c)
    }
    fn nb_poles(&self) -> R<i32> {
        Curve2::nb_poles(self.c)
    }
    fn is_rational(&self) -> R<bool> {
        Curve2::is_rational(self.c)
    }
}

fn p2(o: &mut Vec<f64>, p: Pnt2d) {
    o.extend([p.x(), p.y()]);
}
fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}

fn run_cc(r: &mut Rec, a1: &Geom2dAdaptorCurve, a2: &Geom2dAdaptorCurve, a: &[f64]) {
    r.q(|o| {
        let e = ExtCC2d::with_ranges(a1, a2, a[0], a[1], a[2], a[3], a[4], a[5])?;
        o.push(b(e.is_done()));
        if !e.is_done() {
            return Ok(());
        }
        o.extend([b(e.is_parallel()?), e.nb_ext()? as f64]);
        for i in 1..=e.nb_ext()? {
            o.push(e.square_distance(i)?);
        }
        for i in 1..=e.nb_ext()? {
            let (q1, q2) = e.points(i)?;
            o.push(q1.parameter());
            p2(o, q1.value());
            o.push(q2.parameter());
            p2(o, q2.value());
        }
        let (d, p) = e.trimmed_square_distances();
        o.extend(d);
        for q in p {
            p2(o, q);
        }
        Ok(())
    });
}

fn run_ccn(r: &mut Rec, a1: &Geom2dAdaptorCurve, a2: &Geom2dAdaptorCurve, a: &[f64]) {
    let k1 = Counting::new(a1);
    let k2 = Counting::new(a2);
    r.q(|o| {
        let e = ExtCC2d::with_ranges(&k1, &k2, a[0], a[1], a[2], a[3], a[4], a[5])?;
        o.extend([(k1.n.get() + k2.n.get()) as f64, b(e.is_done())]);
        o.extend((0..4).map(|i| (k1.k[i].get() + k2.k[i].get()) as f64));
        if e.is_done() {
            o.push(e.nb_ext()? as f64);
        }
        Ok(())
    });
}

fn run_api(r: &mut Rec, c1: &HCurve2d, c2: &HCurve2d, a: &[f64]) {
    r.q(|o| {
        let g = ExtremaCurveCurve2d::new(c1, c2, a[0], a[1], a[2], a[3])?;
        let n = g.nb_extrema();
        o.push(n as f64);
        for i in 1..=n {
            let (a1, a2) = g.parameters(i)?;
            let (q1, q2) = g.points(i)?;
            o.extend([g.distance(i)?, a1, a2]);
            p2(o, q1);
            p2(o, q2);
        }
        if n > 0 {
            let (a1, a2) = g.lower_distance_parameters()?;
            let (q1, q2) = g.nearest_points()?;
            o.extend([g.lower_distance()?, a1, a2]);
            p2(o, q1);
            p2(o, q2);
        }
        Ok(())
    });
}

fn run_pc(r: &mut Rec, c: &Geom2dAdaptorCurve, a: &[f64]) {
    let p = Pnt2d::new(a[0], a[1]);
    r.q(|o| {
        let e = ExtPC2d::with_range(&p, c, a[2], a[3], 1.0e-10)?;
        o.push(b(e.is_done()));
        if !e.is_done() {
            return Ok(());
        }
        o.push(e.nb_ext()? as f64);
        for i in 1..=e.nb_ext()? {
            let q = e.point(i)?;
            o.extend([e.square_distance(i)?, b(e.is_min(i)?), q.parameter()]);
            p2(o, q.value());
        }
        let (d1, d2, q1, q2) = e.trimmed_square_distances();
        o.extend([d1, d2]);
        p2(o, q1);
        p2(o, q2);
        Ok(())
    });
}

fn run_loc(r: &mut Rec, c: &Geom2dAdaptorCurve, a: &[f64]) {
    let p = Pnt2d::new(a[0], a[1]);
    r.q(|o| {
        let e = LocateExtPC2d::with_range(&p, c, a[2], a[3], a[4], a[5])?;
        o.push(b(e.is_done()));
        if !e.is_done() {
            return Ok(());
        }
        let q = e.point()?;
        o.extend([e.square_distance()?, b(e.is_min()?), q.parameter()]);
        p2(o, q.value());
        Ok(())
    });
}

#[test]
fn extrema2_cc2d() {
    let only: Option<usize> = std::env::var("E2_ONLY").ok().and_then(|s| s.parse().ok());
    let mut tl = Tally::default();
    let mut kinds: std::collections::BTreeMap<String, (u64, u64)> = Default::default();
    let mut skipped = 0;
    for (ci, case) in golden("extrema2_cc2d").iter().enumerate() {
        if only.is_some_and(|o| o != ci) {
            continue;
        }
        let kind = case["kind"].as_i64().unwrap();
        let c1 = curve2d(&case["c1"]);
        let c2 = curve2d(&case["c2"]);
        let bd = fs(&case["b"]);
        let a1 = Geom2dAdaptorCurve::with_bounds(&c1, bd[0], bd[1]).unwrap();
        let a2 = Geom2dAdaptorCurve::with_bounds(&c2, bd[2], bd[3]).unwrap();
        for rec in case["recs"].as_array().unwrap() {
            let k = rec["k"].as_str().unwrap();
            let a = fs(&rec["a"]);
            let mut r = Rec::default();
            let which = || if ints(&rec["i"])[0] == 0 { &a1 } else { &a2 };
            match k {
                "cc" => run_cc(&mut r, &a1, &a2, &a),
                "ccn" => run_ccn(&mut r, &a1, &a2, &a),
                "api" => run_api(&mut r, &c1, &c2, &a),
                "pc" => run_pc(&mut r, which(), &a),
                "loc" => run_loc(&mut r, which(), &a),
                _ => panic!("record {k}"),
            }
            if r.ni {
                skipped += 1;
                continue;
            }
            let before = tl.bad;
            tl.check(&r, &format!("case {ci} {k} kind {kind}"), rec);
            let e = kinds.entry(format!("{k} kind {kind}")).or_default();
            e.0 += 1;
            e.1 += tl.bad - before;
        }
    }
    for (k, (n, b)) in &kinds {
        eprintln!("{k}: {n} records, {b} bad");
    }
    eprintln!("skipped (not ported): {skipped}");
    assert_eq!(skipped, 0);
    tl.finish("extrema2_cc2d");
}
