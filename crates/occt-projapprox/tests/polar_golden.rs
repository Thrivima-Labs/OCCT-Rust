//! Differential test for ProjLib_ComputeApproxOnPolarSurface against goldens/projapprox_polar.json.

#[path = "../../occt-extrema/tests/common/mod.rs"]
mod common;

use std::sync::Arc;

use common::{build_curve, In};
use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_geom::geom2d::{BSplineCurve2d, GeomCurve2d};
use occt_geom::*;
use occt_gp::Pnt;
use occt_projapprox::polar::ComputeApproxOnPolarSurface;
use occt_testkit::{f, golden, Agreement};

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
    let (s, tol): (HSurface, f64) = if op == "polar_elem" {
        let sk = i.int();
        let ax = i.ax3();
        let (r1, r2, t) = (i.f(), i.f(), i.f());
        let s: HSurface = Arc::new(match sk {
            1 => CylindricalSurface::new(ax, r1)?.into(),
            2 => ConicalSurface::new(ax, r2, r1)?.into(),
            3 => SphericalSurface::new(ax, r1)?.into(),
            _ => ToroidalSurface::new(ax, r1, r2)?.into(),
        });
        (s, t)
    } else {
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
        let t = i.f();
        let _ = nu;
        let s: HSurface = Arc::new(BSplineSurface::new(&poles, nv, &ku, &kv, &mu, &mv, du, dv, false, false)?.into());
        (s, t)
    };
    let c: HCurve = Arc::new(build_curve(&mut i)?);
    let hc = CurveAdaptor::Geom(GeomAdaptorCurve::new(&c)?);
    let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s)?);
    let mut p = ComputeApproxOnPolarSurface::default();
    p.set_tolerance(tol);
    p.set_max_segments(50);
    p.perform(&hc, &hs)?;
    let mut o = vec![
        if p.is_done() { 1.0 } else { 0.0 },
        if p.bspline().is_none() { 1.0 } else { 0.0 },
        p.tolerance(),
    ];
    if let Some(bs) = p.bspline() {
        put_bs2_compact(&mut o, bs);
    }
    Ok(o)
}

#[test]
fn polar_matches_occt() {
    let cases = golden("projapprox_polar");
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
    eprintln!("projapprox_polar: {} cases, {} values, {} bit-identical, worst {} ulps, {} errors agreed", cases.len(), total, exact, worst, errs);
    for (op, (agr, _)) in &by_op {
        agr.assert_within(op, 0);
    }
}
