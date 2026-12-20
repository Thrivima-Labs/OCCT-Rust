//! Approx_Curve3d / Approx_Curve2d against goldens/approx2_curve.json (oracle/approx2_curve.cpp).
mod common;
use common::*;
use occt_approx2::approx_curve::{ApproxCurve2d, ApproxCurve3d};
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_geom::geom2d::Curve2d;
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, Shape};

#[test]
fn approx_curve_matches_occt() {
    let cases = golden("approx2_curve");
    let shapes = [Shape::C0, Shape::G1, Shape::C1, Shape::G2, Shape::C2, Shape::C3, Shape::CN];
    let mut ag = Agreement::default();
    let mut fails = Vec::new();
    let (mut flags, mut thrown, mut gaps) = (0, 0, 0);
    for (ci, c) in cases.iter().enumerate() {
        let e = EdgeIn::new(c);
        let prm = ints(&c["prm"]);
        let t = fs(&c["t"]);
        let fl = fs(&c["fl"]);
        let cont = shapes[prm[1] as usize];
        let what = format!("case {ci} prm {prm:?}");
        let c2a = || Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&e.c2d, e.f, e.l).unwrap());
        let res: occt_approx2::Result<(bool, bool, Vec<f64>)> = if prm[0] == 2 {
            ApproxCurve2d::new(&c2a(), fl[0], fl[1], t[0], t[1], cont, prm[2], prm[3]).map(|a| {
                let cv = a.curve().map(|b| Curve2d::BSpline(b.clone()));
                cmp_c2d(&mut ag, &format!("{what}.c2"), cv.as_ref(), &c["c2"], &mut fails);
                (a.is_done(), a.has_result(), vec![a.max_error_2d_u(), a.max_error_2d_v()])
            })
        } else {
            let c3 = if prm[0] == 0 {
                CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&e.c3d, e.a, e.b).unwrap())
            } else {
                CurveAdaptor::OnSurface(Box::new(
                    CurveOnSurface::new(c2a(), SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&e.s).unwrap())).unwrap(),
                ))
            };
            ApproxCurve3d::new(&c3, t[0], cont, prm[3], prm[2]).map(|a| {
                cmp_c3d(&mut ag, &format!("{what}.c3"), a.curve(), &c["c3"], &mut fails);
                (a.is_done(), a.has_result(), vec![a.max_error()])
            })
        };
        match res {
            Err(err) if err.is_not_implemented() => gaps += 1,
            Err(err) => {
                if c.get("x").is_some() {
                    thrown += 1;
                } else {
                    fails.push(format!("{what}: rust error {err:?}"));
                }
            }
            Ok((done, hr, errs)) => {
                if c.get("x").is_some() {
                    fails.push(format!("{what}: occt threw"));
                    continue;
                }
                if done != (int(&c["done"]) != 0) || hr != (int(&c["hr"]) != 0) {
                    fails.push(format!("{what}: done/hr"));
                    continue;
                }
                flags += 1;
                let occt: Vec<f64> = if prm[0] == 2 { vec![f(&c["eu"]), f(&c["ev"])] } else { vec![f(&c["e3"])] };
                ag.check_all(&format!("{what}.err"), &errs, &occt);
            }
        }
    }
    eprintln!("approx_curve: {} cases, flags agreed {flags}, both threw {thrown}, not implemented below {gaps}", cases.len());
    for x in fails.iter().take(20) {
        eprintln!("FAIL {x}");
    }
    assert!(fails.is_empty(), "{} failures", fails.len());
    ag.assert_within("approx_curve", 0);
}
