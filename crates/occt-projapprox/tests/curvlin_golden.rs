//! Differential test for Approx_CurvlinFunc and Approx_CurvilinearParameter against goldens/projapprox_curvlin.json.

#[path = "../../occt-extrema/tests/common/mod.rs"]
mod common;

use std::sync::Arc;

use common::{build_curve, In};
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geom::geom2d::{BSplineCurve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::*;
use occt_gp::{Ax2d, Dir2d, Pnt2d};
use occt_projapprox::curvlin::{CurvilinearParameter, CurvlinFunc};
use occt_testkit::{f, golden, Agreement};

fn put_bs3_compact(o: &mut Vec<f64>, b: &BSplineCurve) {
    let nk = b.nb_knots();
    let np = b.nb_poles();
    o.extend([b.degree() as f64, if b.is_periodic() { 1.0 } else { 0.0 }, if b.is_rational() { 1.0 } else { 0.0 }, nk as f64, np as f64]);
    let pick = |n: i32, i: i32| n <= 60 || i <= 30 || i > n - 30;
    let (mut ks, mut ms) = (0.0, 0.0);
    for i in 1..=nk {
        let k = b.knot(i).unwrap();
        let m = b.multiplicity(i).unwrap() as f64;
        if pick(nk, i) { o.extend([k, m]); }
        ks += k; ms += m;
    }
    o.extend([ks, ms]);
    for i in 1..=np {
        if pick(np, i) {
            let p = b.pole(i).unwrap();
            o.extend([p.x(), p.y(), p.z()]);
            if b.is_rational() { o.push(b.weight(i).unwrap()); }
        }
    }
    let (fp, lp) = (b.first_parameter(), b.last_parameter());
    for i in 0..=8 {
        let p = b.value(fp + (lp - fp) * i as f64 / 8.0).unwrap();
        o.extend([p.x(), p.y(), p.z()]);
    }
}

fn put_bs2_compact(o: &mut Vec<f64>, b: &BSplineCurve2d) {
    let nk = b.nb_knots();
    let np = b.nb_poles();
    o.extend([b.degree() as f64, if b.is_periodic() { 1.0 } else { 0.0 }, if b.is_rational() { 1.0 } else { 0.0 }, nk as f64, np as f64]);
    let pick = |n: i32, i: i32| n <= 60 || i <= 30 || i > n - 30;
    let (mut ks, mut ms) = (0.0, 0.0);
    for i in 1..=nk {
        let k = b.knot(i).unwrap();
        let m = b.multiplicity(i).unwrap() as f64;
        if pick(nk, i) { o.extend([k, m]); }
        ks += k; ms += m;
    }
    o.extend([ks, ms]);
    for i in 1..=np {
        if pick(np, i) {
            let p = b.pole(i).unwrap();
            o.extend([p.x(), p.y()]);
            if b.is_rational() { o.push(b.weight(i).unwrap()); }
        }
    }
    let (fp, lp) = (b.first_parameter(), b.last_parameter());
    for i in 0..=8 {
        let p = b.value(fp + (lp - fp) * i as f64 / 8.0).unwrap();
        o.extend([p.x(), p.y()]);
    }
}

fn eval(op: &str, a: &[f64]) -> occt_projapprox::Result<Vec<f64>> {
    let mut i = In { a, i: 0 };
    let orders = [Shape::C0, Shape::C1, Shape::C2];
    match op {
        "curvlin_case1" => {
            let (cf, cl, t, ord, md, ms) = (i.f(), i.f(), i.f(), i.int(), i.int(), i.int());
            let c: HCurve = Arc::new(build_curve(&mut i)?);
            let hac = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c, cf, cl)?);
            let fn_ = CurvlinFunc::from_curve3d(&hac, t / 10.0)?;
            let cp = CurvilinearParameter::from_curve3d(&hac, t, orders[ord as usize], md, ms)?;
            let mut o = vec![
                fn_.get_length(),
                if cp.is_done() { 1.0 } else { 0.0 },
                if cp.has_result() { 1.0 } else { 0.0 },
                cp.max_error3d(),
            ];
            if cp.has_result() {
                if let Some(bs) = cp.curve3d() { put_bs3_compact(&mut o, bs); }
            }
            Ok(o)
        }
        "curvlin_case2" => {
            let sk = i.int();
            let ax = i.ax3();
            let (r1, r2) = (i.f(), i.f());
            let (px, py, dx, dy, u1, u2, t, ord, md, ms) = (i.f(), i.f(), i.f(), i.f(), i.f(), i.f(), i.f(), i.int(), i.int(), i.int());
            let s: HSurface = Arc::new(match sk {
                1 => CylindricalSurface::new(ax, r1)?.into(),
                2 => ConicalSurface::new(ax, r2, r1)?.into(),
                _ => SphericalSurface::new(ax, r1)?.into(),
            });
            let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s)?);
            let c2: HCurve2d = Arc::new(Line2d::new(Ax2d::new(Pnt2d::new(px, py), Dir2d::new(dx, dy)?)).into());
            let hc2 = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c2, u1, u2)?);
            let cp = CurvilinearParameter::from_curve_on_surface(&hc2, &hs, t, orders[ord as usize], md, ms)?;
            let mut o = vec![
                if cp.is_done() { 1.0 } else { 0.0 },
                if cp.has_result() { 1.0 } else { 0.0 },
                cp.max_error3d(),
                cp.max_error2d1(),
            ];
            if cp.has_result() {
                if let Some(bs) = cp.curve3d() { put_bs3_compact(&mut o, bs); }
                if let Some(bs) = cp.curve2d1() { put_bs2_compact(&mut o, bs); }
            }
            Ok(o)
        }
        _ => {
            let ax1 = i.ax3();
            let rad1 = i.f();
            let ax2 = i.ax3();
            let (px, py, dx1, dy1, dx2, dy2, u1, u2, t, ord) = (i.f(), i.f(), i.f(), i.f(), i.f(), i.f(), i.f(), i.f(), i.f(), i.int());
            let s1: HSurface = Arc::new(CylindricalSurface::new(ax1, rad1)?.into());
            let s2: HSurface = Arc::new(Plane::new(ax2).into());
            let hs1 = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s1)?);
            let hs2 = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s2)?);
            let c1: HCurve2d = Arc::new(Line2d::new(Ax2d::new(Pnt2d::new(px, py), Dir2d::new(dx1, dy1)?)).into());
            let c2: HCurve2d = Arc::new(Line2d::new(Ax2d::new(Pnt2d::new(px, py), Dir2d::new(dx2, dy2)?)).into());
            let hc1 = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c1, u1, u2)?);
            let hc2 = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c2, u1, u2)?);
            let cp = CurvilinearParameter::from_curve_on_two_surfaces(&hc1, &hs1, &hc2, &hs2, t, orders[ord as usize], 8, 12)?;
            let mut o = vec![
                if cp.is_done() { 1.0 } else { 0.0 },
                if cp.has_result() { 1.0 } else { 0.0 },
                cp.max_error3d(),
                cp.max_error2d1(),
                cp.max_error2d2(),
            ];
            if cp.has_result() {
                if let Some(bs) = cp.curve3d() { put_bs3_compact(&mut o, bs); }
                if let Some(bs) = cp.curve2d1() { put_bs2_compact(&mut o, bs); }
                if let Some(bs) = cp.curve2d2() { put_bs2_compact(&mut o, bs); }
            }
            Ok(o)
        }
    }
}

#[test]
fn curvlin_matches_occt() {
    let cases = golden("projapprox_curvlin");
    let mut by_op: std::collections::BTreeMap<String, (Agreement, usize)> = std::collections::BTreeMap::new();
    for (ci, c) in cases.iter().enumerate() {
        let op = c["op"].as_str().unwrap().to_string();
        let a: Vec<f64> = c["a"].as_array().unwrap().iter().map(f).collect();
        let entry = by_op.entry(op.clone()).or_insert_with(|| (Agreement::default(), 0));
        match (eval(&op, &a), c.get("r"), c.get("e")) {
            (Err(_), None, Some(_)) => entry.1 += 1,
            (Ok(v), Some(r), None) => {
                let exp: Vec<f64> = r.as_array().unwrap().iter().map(f).collect();
                assert_eq!(v.len(), exp.len(), "case {ci} {op}: len {} != {}", v.len(), exp.len());
                entry.0.check_all(&op, &v, &exp);
            }
            (res, _, e) => panic!("case {ci} {op}: mismatch err={e:?} res={:?}", res.as_ref().err()),
        }
    }
    let (mut total, mut exact, mut worst, mut errs) = (0u64, 0u64, 0u64, 0usize);
    for (op, (agr, ec)) in &by_op {
        eprintln!("{op:20} {:6} values {:6} exact  worst {:5} ulps  {:3} errors", agr.compared, agr.exact, agr.max_ulps, ec);
        total += agr.compared; exact += agr.exact; worst = worst.max(agr.max_ulps); errs += ec;
    }
    eprintln!("projapprox_curvlin: {} cases, {} values, {} bit-identical, worst {} ulps, {} errors agreed", cases.len(), total, exact, worst, errs);
    for (op, (agr, _)) in &by_op {
        agr.assert_within(op, 0);
    }
}
