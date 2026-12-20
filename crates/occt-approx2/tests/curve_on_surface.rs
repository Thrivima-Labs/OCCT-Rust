//! Approx_CurveOnSurface against goldens/approx2_cos.json (oracle/approx2_cos.cpp).
mod common;
use common::*;
use occt_approx2::approx_curve_on_surface::ApproxCurveOnSurface;
use occt_brepadaptor::{Curve2dAdaptor, SurfaceAdaptor};
use occt_geom::geom2d::Curve2d;
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorSurface, Shape};
use std::collections::BTreeMap;

fn shape(code: i64) -> Shape {
    // GeomAbs_Shape: C0 G1 C1 G2 C2 C3 CN
    [Shape::C0, Shape::G1, Shape::C1, Shape::G2, Shape::C2, Shape::C3, Shape::CN][code as usize]
}

#[test]
fn curve_on_surface_matches_occt() {
    let cases = golden("approx2_cos");
    let mut ag = Agreement::default();
    let mut fails = Vec::new();
    let mut flags = 0;
    let mut thrown = 0;
    let mut gaps = 0;
    let mut iso = 0;
    let mut tools: BTreeMap<i32, usize> = BTreeMap::new();
    for (ci, c) in cases.iter().enumerate() {
        let e = EdgeIn::new(c);
        let prm = ints(&c["prm"]);
        let fl = fs(&c["fl"]);
        let res = ApproxCurveOnSurface::new(
            Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&e.c2d, e.f, e.l).unwrap()),
            SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&e.s).unwrap()),
            fl[0],
            fl[1],
            f(&c["tol"]),
            shape(prm[0] as i64),
            prm[1],
            prm[2],
            prm[3] == 1,
            prm[3] == 2,
        );
        let what = format!("case {ci} kind {} prm {:?}", c["kind"], prm);
        let a = match res {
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
            Ok(a) => a,
        };
        if c.get("x").is_some() {
            fails.push(format!("{what}: occt threw, rust did not"));
            continue;
        }
        if a.is_done() != (int(&c["done"]) != 0) || a.has_result() != (int(&c["hr"]) != 0) {
            fails.push(format!("{what}: done/hr rust {} {} occt {} {}", a.is_done(), a.has_result(), c["done"], c["hr"]));
            continue;
        }
        flags += 1;
        if a.trace.iso {
            iso += 1;
        }
        *tools.entry(a.trace.cut_tool).or_default() += 1;
        ag.check(|| format!("{what}.e3"), a.max_error_3d(), f(&c["e3"]));
        ag.check(|| format!("{what}.eu"), a.max_error_2d_u(), f(&c["eu"]));
        ag.check(|| format!("{what}.ev"), a.max_error_2d_v(), f(&c["ev"]));
        cmp_c3d(&mut ag, &format!("{what}.c3"), a.curve3d(), &c["c3"], &mut fails);
        let c2 = a.curve2d().map(|b| Curve2d::BSpline(b.clone()));
        cmp_c2d(&mut ag, &format!("{what}.c2"), c2.as_ref(), &c["c2"], &mut fails);
    }
    eprintln!(
        "curve_on_surface: {} cases, flags agreed {flags}, isoline path {iso}, cut tools {tools:?}, both threw {thrown}, not implemented below {gaps}",
        cases.len()
    );
    for x in fails.iter().take(20) {
        eprintln!("FAIL {x}");
    }
    assert!(fails.is_empty(), "{} failures", fails.len());
    ag.assert_within("curve_on_surface", 0);
}
