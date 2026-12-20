//! Differential test for ProjLib_PrjResolve and ProjLib_CompProjectedCurve against goldens/projapprox_comp.json.

#[path = "../../occt-extrema/tests/common/mod.rs"]
mod common;

use std::sync::Arc;

use common::In;
use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_geom::*;
use occt_gp::{Ax1, Pnt, Pnt2d};
use occt_projapprox::hcomp::CompProjectedCurve;
use occt_projapprox::prj_resolve::PrjResolve;
use occt_testkit::{f, golden, Agreement};

fn dec_bsurf(i: &mut In) -> HSurface {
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
}

fn eval(op: &str, a: &[f64]) -> occt_projapprox::Result<Vec<f64>> {
    let mut i = In { a, i: 0 };
    let s = dec_bsurf(&mut i);
    let hs = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s)?);
    if op == "prj_resolve" {
        let p = i.pnt();
        let d = i.dir();
        let (t, iu, iv) = (i.f(), i.f(), i.f());
        let c: HCurve = Arc::new(Line::from_lin(&occt_gp::Lin::new(Ax1::new(p, d))).into());
        let hc = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c, -2.0, 2.0)?);
        let mut pr = PrjResolve::new(&hc, &hs, 1)?;
        pr.perform(t, iu, iv, Pnt2d::new(1e-7, 1e-7), Pnt2d::new(0.0, 0.0), Pnt2d::new(1.0, 1.0), 1e-10, true)?;
        let mut o = vec![if pr.is_done() { 1.0 } else { 0.0 }];
        if pr.is_done() {
            let sol = pr.solution()?;
            o.extend([sol.x(), sol.y()]);
        }
        Ok(o)
    } else {
        let pa = i.pnt();
        let dd = i.dir();
        let (t1, t2, tu, tv) = (i.f(), i.f(), i.f(), i.f());
        let c: HCurve = Arc::new(Line::from_lin(&occt_gp::Lin::new(Ax1::new(pa, dd))).into());
        let hc = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c, t1, t2)?);
        let cp = CompProjectedCurve::new(&hs, &hc, tu, tv, -1.0)?;
        let mut o = vec![cp.nb_curves() as f64];
        for k in 1..=cp.nb_curves() {
            let (ud, uf) = cp.bounds(k)?;
            let (sp, _) = cp.is_single_pnt(k)?;
            let (ui, _) = cp.is_u_iso(k)?;
            let (vi, _) = cp.is_v_iso(k)?;
            o.extend([
                ud, uf,
                if sp { 1.0 } else { 0.0 },
                if ui { 1.0 } else { 0.0 },
                if vi { 1.0 } else { 0.0 },
                cp.max_distance(k)?,
            ]);
            for s in 0..=4 {
                let tt = ud + (uf - ud) * s as f64 / 4.0;
                let p2 = cp.d0(tt)?;
                let (_, d1) = cp.d1(tt)?;
                o.extend([p2.x(), p2.y(), d1.x(), d1.y()]);
            }
        }
        Ok(o)
    }
}

#[test]
fn comp_matches_occt() {
    let cases = golden("projapprox_comp");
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
    eprintln!("projapprox_comp: {} cases, {} values, {} bit-identical, worst {} ulps, {} errors agreed", cases.len(), total, exact, worst, errs);
    for (op, (agr, _)) in &by_op {
        agr.assert_within(op, 0);
    }
}
