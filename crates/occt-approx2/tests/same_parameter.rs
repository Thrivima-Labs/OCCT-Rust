//! Approx_SameParameter against goldens/approx2_sameparam.json (oracle/approx2_sameparam.cpp).
mod common;
use common::*;
use occt_approx2::approx_same_parameter::SameParameter;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface};
use std::collections::BTreeMap;

#[test]
fn same_parameter_matches_occt() {
    let cases = golden("approx2_sameparam");
    let mut ag = Agreement::default();
    let mut fails = Vec::new();
    let mut flags = 0;
    let mut thrown = 0;
    let mut gaps = 0;
    let mut ub = 0;
    let mut exits: BTreeMap<i32, usize> = BTreeMap::new();
    for (ci, c) in cases.iter().enumerate() {
        let e = EdgeIn::new(c);
        let tol = f(&c["tol"]);
        let res = if int(&c["form"]) == 0 {
            SameParameter::with_adaptors(
                CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&e.c3d, e.a, e.b).unwrap()),
                Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&e.c2d, e.f, e.l).unwrap()),
                SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&e.s).unwrap()),
                tol,
            )
        } else {
            SameParameter::new(&e.c3d, &e.c2d, &e.s, tol)
        };
        let what = format!("case {ci} kind {}", c["kind"]);
        if c.get("ub").is_some() {
            // OCCT reads uninitialised samples there; the port refuses.
            match res {
                Err(occt_approx2::Error::Failure(_)) => ub += 1,
                _ => fails.push(format!("{what}: expected the undefined-behaviour refusal")),
            }
            continue;
        }
        let sp = match res {
            Err(err) if err.is_not_implemented() => {
                gaps += 1;
                continue;
            }
            Err(err) => {
                if c.get("x").is_some() {
                    thrown += 1;
                } else {
                    fails.push(format!("{what}: rust error {err:?}"));
                }
                continue;
            }
            Ok(sp) => sp,
        };
        if c.get("x").is_some() {
            fails.push(format!("{what}: occt threw, rust did not"));
            continue;
        }
        *exits.entry(sp.trace.exit).or_default() += 1;
        if sp.is_done() != (int(&c["done"]) != 0) || sp.is_same_parameter() != (int(&c["sp"]) != 0) {
            fails.push(format!("{what}: done/sp rust {} {} occt {} {}", sp.is_done(), sp.is_same_parameter(), c["done"], c["sp"]));
            continue;
        }
        flags += 1;
        ag.check(|| format!("{what}.tol_reached"), sp.tol_reached(), f(&c["tr"]));
        cmp_c2d(&mut ag, &format!("{what}.c2"), sp.curve2d().map(|h| h.as_ref()), &c["c2"], &mut fails);
    }
    eprintln!(
        "same_parameter: {} cases, flags agreed {flags}, both threw {thrown}, UB refused {ub}, not implemented below {gaps}, exits {exits:?}",
        cases.len()
    );
    for x in fails.iter().take(20) {
        eprintln!("FAIL {x}");
    }
    assert!(fails.is_empty(), "{} failures", fails.len());
    ag.assert_within("same_parameter", 0);
}
