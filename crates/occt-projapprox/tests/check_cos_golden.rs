//! Differential test for GeomLib_CheckCurveOnSurface against goldens/projapprox_check_cos.json.

#[path = "../../occt-extrema/tests/common/mod.rs"]
mod common;

use std::sync::Arc;

use common::{build_curve, In};
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_geom::geom2d::{BSplineCurve2d, Circle2d, HCurve2d, Line2d};
use occt_geom::*;
use occt_gp::{Ax2, Ax22d, Ax2d, Dir2d, Pnt, Pnt2d};
use occt_projapprox::check_curve_on_surface::CheckCurveOnSurface;
use occt_testkit::{f, golden, Agreement};

fn dec_surf(i: &mut In) -> HSurface {
    let k = i.int();
    if k == 5 {
        let du = i.int();
        let dv = i.int();
        let nu = i.int() as usize;
        let nv = i.int() as usize;
        let nku = i.int() as usize;
        let nkv = i.int() as usize;
        let mut ku = Vec::with_capacity(nku);
        let mut mu = Vec::with_capacity(nku);
        for _ in 0..nku { ku.push(i.f()); mu.push(i.int()); }
        let mut kv = Vec::with_capacity(nkv);
        let mut mv = Vec::with_capacity(nkv);
        for _ in 0..nkv { kv.push(i.f()); mv.push(i.int()); }
        let mut poles = Vec::with_capacity(nu * nv);
        for _ in 0..(nu * nv) { poles.push(Pnt::new(i.f(), i.f(), i.f())); }
        let _ = nu;
        Arc::new(BSplineSurface::new(&poles, nv, &ku, &kv, &mu, &mv, du, dv, false, false).unwrap().into())
    } else {
        let ax = i.ax3();
        let (r1, r2) = (i.f(), i.f());
        Arc::new(match k {
            0 => Plane::new(ax).into(),
            1 => CylindricalSurface::new(ax, r1).unwrap().into(),
            2 => ConicalSurface::new(ax, r2, r1).unwrap().into(),
            3 => SphericalSurface::new(ax, r1).unwrap().into(),
            _ => ToroidalSurface::new(ax, r1, r2).unwrap().into(),
        })
    }
}

fn dec_c2d(i: &mut In) -> HCurve2d {
    let k = i.int();
    if k == 0 {
        let (x, y, dx, dy) = (i.f(), i.f(), i.f(), i.f());
        Arc::new(Line2d::new(Ax2d::new(Pnt2d::new(x, y), Dir2d::new(dx, dy).unwrap())).into())
    } else {
        let deg = i.int();
        let nk = i.int() as usize;
        let np = i.int() as usize;
        let mut knots = Vec::with_capacity(nk);
        let mut mults = Vec::with_capacity(nk);
        for _ in 0..nk { knots.push(i.f()); mults.push(i.int()); }
        let poles: Vec<Pnt2d> = (0..np).map(|_| Pnt2d::new(i.f(), i.f())).collect();
        Arc::new(BSplineCurve2d::new(poles, knots, mults, deg, false).unwrap().into())
    }
}

fn eval(op: &str, a: &[f64]) -> Vec<f64> {
    let mut i = In { a, i: 0 };
    let s = dec_surf(&mut i);
    let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s).unwrap());
    let (h2, h3, tr) = if op == "cos_circle_plane" {
        i.i += 5;
        let rc = i.f();
        let aa = i.f();
        let (c2f, c2l, c3f, c3l, tr) = (i.f(), i.f(), i.f(), i.f(), i.f());
        let o3 = i.pnt();
        let z3 = i.dir();
        let x3 = i.dir();
        let r3 = i.f();
        let c2d: HCurve2d = Arc::new(Circle2d::from_ax22d(Ax22d::from_pnt_dir(Pnt2d::new(0.0, 0.0), Dir2d::new(aa.cos(), aa.sin()).unwrap(), true), rc).unwrap().into());
        let c3d: HCurve = Arc::new(Circle::new(Ax2::new(o3, z3, x3).unwrap(), r3).unwrap().into());
        (
            Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c2d, c2f, c2l).unwrap()),
            CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c3d, c3f, c3l).unwrap()),
            tr,
        )
    } else {
        let c2d = dec_c2d(&mut i);
        let (c2f, c2l, c3f, c3l, tr) = (i.f(), i.f(), i.f(), i.f(), i.f());
        let c3d: HCurve = Arc::new(build_curve(&mut i).unwrap());
        (
            Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c2d, c2f, c2l).unwrap()),
            CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c3d, c3f, c3l).unwrap()),
            tr,
        )
    };
    let cos = CurveOnSurface::new(h2, hs).unwrap();
    let mut chk = CheckCurveOnSurface::new(&h3, tr);
    chk.perform(&cos);
    let mut o = vec![chk.error_status() as f64, if chk.is_done() { 1.0 } else { 0.0 }];
    if chk.is_done() {
        o.extend([chk.max_distance(), chk.max_parameter()]);
    }
    o
}

#[test]
fn check_cos_matches_occt() {
    let cases = golden("projapprox_check_cos");
    let mut by_op: std::collections::BTreeMap<String, (Agreement, usize)> = std::collections::BTreeMap::new();
    for (ci, c) in cases.iter().enumerate() {
        let op = c["op"].as_str().unwrap().to_string();
        let a: Vec<f64> = c["a"].as_array().unwrap().iter().map(f).collect();
        let entry = by_op.entry(op.clone()).or_insert_with(|| (Agreement::default(), 0));
        match (c.get("r"), c.get("e")) {
            (Some(r), None) => {
                let exp: Vec<f64> = r.as_array().unwrap().iter().map(f).collect();
                let v = eval(&op, &a);
                assert_eq!(v.len(), exp.len(), "case {ci} {op}: len {} != {}", v.len(), exp.len());
                entry.0.check_all(&op, &v, &exp);
            }
            (None, Some(_)) => {
                let v = eval(&op, &a);
                assert!(v[0] != 0.0 || v[1] == 0.0, "case {ci} {op}: expected error, got {v:?}");
                entry.1 += 1;
            }
            _ => panic!("case {ci} {op}: malformed golden entry"),
        }
    }
    let (mut total, mut exact, mut worst, mut errs) = (0u64, 0u64, 0u64, 0usize);
    for (op, (agr, ec)) in &by_op {
        eprintln!("{op:20} {:6} values {:6} exact  worst {:5} ulps  {:3} errors", agr.compared, agr.exact, agr.max_ulps, ec);
        total += agr.compared;
        exact += agr.exact;
        worst = worst.max(agr.max_ulps);
        errs += ec;
    }
    eprintln!("projapprox_check_cos: {} cases, {} values, {} bit-identical, worst {} ulps, {} errors agreed", cases.len(), total, exact, worst, errs);
    for (op, (agr, _)) in &by_op {
        agr.assert_within(op, 0);
    }
}
