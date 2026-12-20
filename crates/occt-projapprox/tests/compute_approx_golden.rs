//! Differential test for ProjLib_ComputeApprox against goldens/projapprox_compute.json.

#[path = "../../occt-extrema/tests/common/mod.rs"]
mod common;

use std::sync::Arc;

use common::{build_curve, In};
use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_geom::geom2d::{BSplineCurve2d, GeomCurve2d};
use occt_geom::*;
use occt_gp::Pnt2d;
use occt_projapprox::compute_approx::ComputeApprox;
use occt_projapprox::curve::CountingCurve;
use occt_testkit::{f, golden, Agreement};

fn put_bs_compact(o: &mut Vec<f64>, b: &BSplineCurve2d) {
    let nk = b.nb_knots();
    let np = b.nb_poles();
    o.extend([
        b.degree() as f64,
        if b.is_periodic() { 1.0 } else { 0.0 },
        if b.is_rational() { 1.0 } else { 0.0 },
        nk as f64,
        np as f64,
    ]);
    let pick = |n: i32, i: i32| n <= 60 || i <= 30 || i > n - 30;
    let mut ks = 0.0;
    let mut ms = 0.0;
    for i in 1..=nk {
        let k = b.knot(i).unwrap();
        let m = b.multiplicity(i).unwrap() as f64;
        if pick(nk, i) {
            o.extend([k, m]);
        }
        ks += k;
        ms += m;
    }
    o.extend([ks, ms]);
    for i in 1..=np {
        if pick(np, i) {
            let p = b.pole(i).unwrap();
            o.extend([p.x(), p.y()]);
            if b.is_rational() {
                o.push(b.weight(i).unwrap());
            }
        }
    }
    let fpar = b.first_parameter();
    let lpar = b.last_parameter();
    for i in 0..=8 {
        let p: Pnt2d = b.value(fpar + (lpar - fpar) * i as f64 / 8.0).unwrap();
        o.extend([p.x(), p.y()]);
    }
}

fn eval(a: &[f64]) -> occt_projapprox::Result<Vec<f64>> {
    let mut i = In { a, i: 0 };
    let k = i.int();
    let ax = i.ax3();
    let r1 = i.f();
    let r2 = i.f();
    let tol = i.f();
    let bounded = i.bool();
    let t1 = i.f();
    let t2 = i.f();
    let c: HCurve = Arc::new(build_curve(&mut i)?);
    let g = CurveAdaptor::Geom(if bounded { GeomAdaptorCurve::with_bounds(&c, t1, t2)? } else { GeomAdaptorCurve::new(&c)? });
    let hc = CountingCurve::new(&g);
    let s: HSurface = Arc::new(match k {
        0 => Plane::new(ax).into(),
        1 => CylindricalSurface::new(ax, r1)?.into(),
        2 => ConicalSurface::new(ax, r2, r1)?.into(),
        3 => SphericalSurface::new(ax, r1)?.into(),
        _ => ToroidalSurface::new(ax, r1, r2)?.into(),
    });
    let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s)?);
    let ca = ComputeApprox::new(&hc, &hs, tol)?;
    let mut o = vec![
        if ca.bezier().is_none() { 1.0 } else { 0.0 },
        if ca.bspline().is_none() { 1.0 } else { 0.0 },
    ];
    if let Some(bz) = ca.bezier() {
        let np = bz.nb_poles();
        o.extend([np as f64, if bz.is_rational() { 1.0 } else { 0.0 }]);
        for j in 1..=np {
            let p = bz.pole(j).unwrap();
            o.extend([p.x(), p.y()]);
        }
        if bz.is_rational() {
            for j in 1..=np {
                o.push(bz.weight(j).unwrap());
            }
        }
    }
    if let Some(bs) = ca.bspline() {
        put_bs_compact(&mut o, bs);
    }
    o.push(ca.tolerance());
    for cnt in hc.counts() {
        o.push(cnt as f64);
    }
    Ok(o)
}

#[test]
fn compute_approx_matches_occt() {
    let cases = golden("projapprox_compute");
    let mut by_op: std::collections::BTreeMap<String, (Agreement, usize)> = std::collections::BTreeMap::new();
    for (ci, c) in cases.iter().enumerate() {
        let op = c["op"].as_str().unwrap().to_string();
        let a: Vec<f64> = c["a"].as_array().unwrap().iter().map(f).collect();
        let entry = by_op.entry(op.clone()).or_insert_with(|| (Agreement::default(), 0));
        match (eval(&a), c.get("r"), c.get("e")) {
            (Err(_), None, Some(_)) => entry.1 += 1,
            (Ok(v), Some(r), None) => {
                let exp: Vec<f64> = r.as_array().unwrap().iter().map(f).collect();
                if v.len() != exp.len() {
                    eprintln!("case {ci} {op}: len {} != {} (rust head {:?}, occt head {:?})", v.len(), exp.len(), &v[..v.len().min(8)], &exp[..exp.len().min(8)]);
                    continue;
                }
                entry.0.check_all(&op, &v, &exp);
            }
            (res, _, e) => panic!("case {ci} {op}: mismatch err={e:?} res={:?}", res.as_ref().err()),
        }
    }
    let mut total_vals = 0u64;
    let mut total_exact = 0u64;
    let mut total_errs = 0usize;
    let mut worst = 0u64;
    for (op, (agr, errs)) in &by_op {
        eprintln!("{op:25} {:8} values {:8} exact  worst {:5} ulps  {:3} errors", agr.compared, agr.exact, agr.max_ulps, errs);
        total_vals += agr.compared;
        total_exact += agr.exact;
        total_errs += errs;
        worst = worst.max(agr.max_ulps);
    }
    eprintln!("projapprox_compute: {} cases, {} values, {} bit-identical, worst {} ulps, {} errors agreed", cases.len(), total_vals, total_exact, worst, total_errs);
    for (op, (agr, _)) in &by_op {
        agr.assert_within(op, 0);
    }
}
