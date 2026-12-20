//! GeomLib against goldens/approx2_geomlib.json (oracle/approx2_geomlib.cpp).
mod common;
use common::*;
use occt_approx2::geomlib;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, Shape};
use occt_gp::{Ax2, Dir, Pnt};
use std::collections::BTreeMap;

#[test]
fn geomlib_matches_occt() {
    let cases = golden("approx2_geomlib");
    let mut ag = Agreement::default();
    let mut fails = Vec::new();
    let mut by_q: BTreeMap<String, usize> = BTreeMap::new();
    let mut paths: BTreeMap<i32, usize> = BTreeMap::new();
    let mut thrown = 0;
    let mut gaps = 0;
    let mut ub = 0;
    for (ci, c) in cases.iter().enumerate() {
        let q = c["q"].as_str().unwrap().to_string();
        let what = format!("case {ci} {q}");
        let x = c.get("x").is_some();
        let mut res_err: Option<occt_approx2::Error> = None;
        match q.as_str() {
            "bc3" => {
                let e = EdgeIn::new(c);
                let prm = ints(&c["prm"]);
                let a = fs(&c["a"]);
                let cos = CurveOnSurface::new(
                    Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&e.c2d, e.f, e.l).unwrap()),
                    SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&e.s).unwrap()),
                )
                .unwrap();
                let cont = [Shape::C0, Shape::C1, Shape::C2][prm[0] as usize];
                match geomlib::build_curve3d(a[0], &cos, a[1], a[2], cont, prm[1], prm[2]) {
                    Ok(r) if !x => {
                        *paths.entry(r.path).or_default() += 1;
                        ag.check_all(&format!("{what}.dev"), &[r.max_deviation, r.average_deviation], &fs(&c["dev"]));
                        cmp_curve3(&mut ag, &what, r.curve.as_deref(), &c["c"], &mut fails);
                    }
                    Ok(_) => fails.push(format!("{what}: occt threw")),
                    Err(e) => res_err = Some(e),
                }
            }
            "to3d" => {
                let c2 = pcurve_only(c);
                let v = fs(&c["ax"]);
                let ax = Ax2::new(Pnt::new(v[0], v[1], v[2]), Dir::new(v[3], v[4], v[5]).unwrap(), Dir::new(v[6], v[7], v[8]).unwrap()).unwrap();
                match geomlib::to3d(&ax, &c2) {
                    Ok(r) if !x => cmp_curve3(&mut ag, &what, Some(&r), &c["c"], &mut fails),
                    Ok(_) => fails.push(format!("{what}: occt threw")),
                    Err(e) => res_err = Some(e),
                }
            }
            "srange" => {
                let c2 = pcurve_only(c);
                let a = fs(&c["a"]);
                match geomlib::same_range(a[0], &c2, a[1], a[2], a[3], a[4]) {
                    Ok(r) if !x => cmp_c2d(&mut ag, &what, r.as_deref(), &c["c"], &mut fails),
                    Ok(_) => fails.push(format!("{what}: occt threw")),
                    Err(e) => res_err = Some(e),
                }
            }
            "rem" => ag.check_all(&what, &geomlib::remove_points_from_array(int(&c["n"]) as i32, &fs(&c["a"])), &fs(&c["v"])),
            "dens" if c.get("ub").is_some() => ub += 1,
            "dens" => ag.check_all(&what, &geomlib::densify_array1_of_real(int(&c["n"]) as i32, &fs(&c["a"])), &fs(&c["v"])),
            "fuse" => ag.check_all(
                &what,
                &geomlib::fuse_intervals(&fs(&c["a"]), &fs(&c["b"]), f(&c["eps"]), int(&c["adj"]) != 0),
                &fs(&c["v"]),
            ),
            "dist" => {
                let e = EdgeIn::new(c);
                let c3 = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&e.c3d, e.a, e.b).unwrap());
                let cos = CurveAdaptor::OnSurface(Box::new(
                    CurveOnSurface::new(
                        Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&e.c2d, e.f, e.l).unwrap()),
                        SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&e.s).unwrap()),
                    )
                    .unwrap(),
                ));
                let prm = fs(&c["a"]);
                let tol = f(&c["tol"]);
                let r = geomlib::eval_max_parametric_distance(&c3, &cos, &prm)
                    .and_then(|d1| geomlib::eval_max_distance_along_parameter(&c3, &cos, tol, &prm).map(|d2| [d1, d2]));
                match r {
                    Ok(v) if !x => ag.check_all(&what, &v, &fs(&c["v"])),
                    Ok(_) => fails.push(format!("{what}: occt threw")),
                    Err(e) => res_err = Some(e),
                }
            }
            _ => panic!("{q}"),
        }
        if let Some(e) = res_err {
            if e.is_not_implemented() {
                gaps += 1;
            } else if x {
                thrown += 1;
            } else {
                fails.push(format!("{what}: rust error {e:?}"));
            }
        }
        *by_q.entry(q).or_default() += 1;
    }
    eprintln!("geomlib: {} records {by_q:?}, BuildCurve3d paths {paths:?}, both threw {thrown}, not implemented below {gaps}, Densify cases undefined in OCCT {ub}", cases.len());
    for x in fails.iter().take(20) {
        eprintln!("FAIL {x}");
    }
    assert!(fails.is_empty(), "{} failures", fails.len());
    ag.assert_within("geomlib", 0);
}
