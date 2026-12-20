mod common;

use common::{build_surface, check_curve2d, check_curve3d};
use occt_bnd::bnd_box2d::BndBox2d;
use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{Curve, HCurve, Line as GeomLine};
use occt_geomint::{GeomApiIntSS, IntSS};
use occt_gp::{Dir, Dir2d, Pnt, Pnt2d};
use occt_testkit::{f, fa, golden, Agreement};
use std::sync::Arc;

#[test]
fn intss_matches_occt() {
    let mut agr = Agreement::default();
    let mut cases = 0;
    let mut errs = 0;
    let mut gaps = 0;
    for c in golden("geomint_intss") {
        if c["op"] != "intss" { continue; }
        cases += 1;
        let tag = c["tag"].as_str().unwrap();
        let s1 = build_surface(&c["s1"]);
        let s2 = build_surface(&c["s2"]);
        let tol = f(&c["tol"]);
        let approx = c["approx"].as_bool().unwrap();
        let a1 = c["a1"].as_bool().unwrap();
        let a2 = c["a2"].as_bool().unwrap();

        let mut iss = IntSS::new();
        let r = iss.perform(&s1, &s2, tol, approx, a1, a2);
        if let Err(e) = &r {
            if e.is_not_implemented() {
                gaps += 1;
                println!("intss gap {tag}: {e}");
                continue;
            }
        }
        match (r, c.get("e")) {
            (Err(_), Some(_)) => { errs += 1; continue; }
            (Ok(()), Some(_)) => panic!("case {tag}: OCCT threw, Rust succeeded"),
            (Err(e), None) => panic!("case {tag}: Rust failed ({e}), OCCT succeeded"),
            (Ok(()), None) => {}
        }
        assert_eq!(iss.is_done(), c["done"].as_bool().unwrap(), "case {tag} done");
        if iss.is_done() {
            let nl = c["nl"].as_i64().unwrap() as usize;
            let np = c["np"].as_i64().unwrap() as i32;
            assert_eq!(iss.nb_lines(), nl, "case {tag} nb_lines");
            assert_eq!(iss.nb_points().unwrap(), np, "case {tag} nb_points");
            let mut ca = Agreement::default();
            ca.check(|| format!("{tag} t3"), iss.tol_reached_3d(), f(&c["t3"]));
            ca.check(|| format!("{tag} t2"), iss.tol_reached_2d(), f(&c["t2"]));
            for (i, el) in c["lines"].as_array().unwrap().iter().enumerate() {
                let idx = i + 1;
                check_curve3d(&mut ca, &format!("{tag}_l{idx}"), iss.line(idx).unwrap(), &el["c"]);
                if a1 {
                    let h1 = el["h1"].as_bool().unwrap();
                    assert_eq!(iss.has_line_on_s1(idx).unwrap(), h1, "{tag}_l{idx} h1");
                    if h1 {
                        check_curve2d(&mut ca, &format!("{tag}_l{idx}_c1"), iss.line_on_s1(idx).unwrap().unwrap(), &el["c1"]);
                    }
                }
                if a2 {
                    let h2 = el["h2"].as_bool().unwrap();
                    assert_eq!(iss.has_line_on_s2(idx).unwrap(), h2, "{tag}_l{idx} h2");
                    if h2 {
                        check_curve2d(&mut ca, &format!("{tag}_l{idx}_c2"), iss.line_on_s2(idx).unwrap().unwrap(), &el["c2"]);
                    }
                }
            }
            for (i, ep) in c["pts"].as_array().unwrap().iter().enumerate() {
                let p = iss.point((i + 1) as i32).unwrap();
                ca.check_all("pt", &[p.x(), p.y(), p.z()], &fa::<3>(ep));
            }
            if ca.max_ulps > 0 {
                println!("INTSS DIFF {tag}: exact={}/{} max_ulps={} max_abs={:e} {}", ca.exact, ca.compared, ca.max_ulps, ca.max_abs, ca.worst);
            }
            agr.compared += ca.compared;
            agr.exact += ca.exact;
            if ca.max_ulps > agr.max_ulps {
                agr.max_ulps = ca.max_ulps;
                agr.max_abs = ca.max_abs;
                agr.worst = ca.worst;
            }
        }
    }
    println!("intss: {cases} cases, {errs} errs agreed, {gaps} gaps");
    assert!(cases > 0);
    agr.assert_within("intss", 0);
}

#[test]
fn geomapi_matches_occt() {
    let mut agr = Agreement::default();
    let mut cases = 0;
    for c in golden("geomint_intss") {
        if c["op"] != "geomapi" { continue; }
        cases += 1;
        let tag = c["tag"].as_str().unwrap();
        let s1 = build_surface(&c["s1"]);
        let s2 = build_surface(&c["s2"]);
        let tol = f(&c["tol"]);
        let api = GeomApiIntSS::from_surfaces(&s1, &s2, tol).unwrap();
        assert_eq!(api.is_done(), c["done"].as_bool().unwrap(), "api {tag} done");
        if api.is_done() {
            let nl = c["nl"].as_i64().unwrap() as usize;
            assert_eq!(api.nb_lines(), nl, "api {tag} nb_lines");
            for (i, el) in c["lines"].as_array().unwrap().iter().enumerate() {
                check_curve3d(&mut agr, &format!("api_{tag}_l{}", i + 1), api.line(i + 1).unwrap(), el);
            }
        }
    }
    assert!(cases > 0);
    agr.assert_within("geomapi", 0);
}

#[test]
fn trim_iline_matches_occt() {
    let mut agr = Agreement::default();
    let mut cases = 0;
    for c in golden("geomint_intss") {
        if c["op"] != "trim_iline" { continue; }
        cases += 1;
        let [o1x, o1y] = fa::<2>(&c["o1"]);
        let [d1x, d1y] = fa::<2>(&c["d1"]);
        let [o2x, o2y] = fa::<2>(&c["o2"]);
        let [d2x, d2y] = fa::<2>(&c["d2"]);
        let c1: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(o1x, o1y), Dir2d::from_xy_unchecked(occt_gp::XY::new(d1x, d1y)))));
        let c2: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(o2x, o2y), Dir2d::from_xy_unchecked(occt_gp::XY::new(d2x, d2y)))));
        let [u1f, v1f, u1l, v1l] = fa::<4>(&c["b1"]);
        let [u2f, v2f, u2l, v2l] = fa::<4>(&c["b2"]);
        let mut b1 = BndBox2d::default();
        b1.update_point(u1f, v1f);
        b1.update_point(u1l, v1l);
        let mut b2 = BndBox2d::default();
        b2.update_point(u2f, v2f);
        b2.update_point(u2l, v2l);
        let mut params = vec![-5.0, 5.0];
        IntSS::trim_iline_on_surf_boundaries(Some(&c1), Some(&c2), &b1, &b2, &mut params).unwrap();
        let exp: Vec<f64> = c["params"].as_array().unwrap().iter().map(f).collect();
        agr.check_all("params", &params, &exp);
    }
    assert!(cases > 0);
    agr.assert_within("trim_iline", 0);
}

#[test]
fn build_pcurves_tiny_matches_occt() {
    let mut agr = Agreement::default();
    let mut cases = 0;
    for c in golden("geomint_intss") {
        if c["op"] != "build_pcurves_tiny" { continue; }
        cases += 1;
        let s = build_surface(&c["s"]);
        let [ox, oy, oz] = fa::<3>(&c["o"]);
        let [dx, dy, dz] = fa::<3>(&c["d"]);
        let curve: HCurve = Arc::new(Curve::Line(GeomLine::from_lin(&occt_gp::Lin::new(occt_gp::Ax1::new(Pnt::new(ox, oy, oz), Dir::from_xyz_unchecked(occt_gp::XYZ::new(dx, dy, dz)))))));
        let mut tol = 1e-7;
        let mut c2d = None;
        IntSS::build_pcurves(f(&c["f"]), f(&c["l"]), &mut tol, &s, &curve, &mut c2d).unwrap();
        agr.check(|| "tiny tol".into(), tol, f(&c["tol"]));
        if c["c2d"].is_null() {
            assert!(c2d.is_none());
        } else {
            check_curve2d(&mut agr, "tiny_c2d", c2d.as_ref().unwrap(), &c["c2d"]);
        }
    }
    assert!(cases > 0);
    agr.assert_within("build_pcurves_tiny", 0);
}

#[test]
fn errors_and_start_point_match_occt() {
    let mut agr = Agreement::default();
    let mut err_agreed = 0;
    let mut sp_cases = 0;
    for c in golden("geomint_intss") {
        match c["op"].as_str().unwrap() {
            "err" => {
                let what = c["what"].as_str().unwrap();
                let exp_e = c["e"].as_i64().unwrap() == 1;
                let empty = IntSS::new();
                let lc = occt_geomint::LineConstructor::new();
                let mut iss = IntSS::new();
                let z0 = Arc::new(occt_geom::Surface::Plane(occt_geom::Plane::new(occt_gp::Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()))));
                let x0 = Arc::new(occt_geom::Surface::Plane(occt_geom::Plane::new(occt_gp::Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap()))));
                iss.perform(&z0, &x0, 1e-7, true, false, false).unwrap();
                let failed = match what {
                    "empty_nb_boundaries" => empty.nb_boundaries().is_err(),
                    "empty_line" => empty.line(1).is_err(),
                    "empty_boundary" => empty.boundary(1).is_err(),
                    "empty_has_s1" => empty.has_line_on_s1(1).is_err(),
                    "empty_has_s2" => empty.has_line_on_s2(1).is_err(),
                    "empty_line_s1" => empty.line_on_s1(1).is_err(),
                    "empty_line_s2" => empty.line_on_s2(1).is_err(),
                    "done_boundary_oob" => iss.boundary(1).is_err(),
                    "lc_nb_parts_not_done" => lc.nb_parts().is_err(),
                    "lc_part_not_done" => lc.part(1).is_err(),
                    other => panic!("unknown err case: {other}"),
                };
                assert_eq!(failed, exp_e, "err case {what}");
                if failed {
                    err_agreed += 1;
                }
            }
            "intss_start" => {
                sp_cases += 1;
                let s1 = build_surface(&c["s1"]);
                let s2 = build_surface(&c["s2"]);
                let [u1, v1, u2, v2] = fa::<4>(&c["uv"]);
                let mut sp = IntSS::new();
                sp.perform_with_start(&s1, &s2, 1e-7, u1, v1, u2, v2, true, true, true).unwrap();
                assert_eq!(sp.is_done(), c["done"].as_bool().unwrap());
                if sp.is_done() {
                    let nl = c["nl"].as_i64().unwrap() as usize;
                    assert_eq!(sp.nb_lines(), nl);
                    for (i, el) in c["lines"].as_array().unwrap().iter().enumerate() {
                        check_curve3d(&mut agr, &format!("sp_l{}", i + 1), sp.line(i + 1).unwrap(), el);
                    }
                }
            }
            "intss_start_ood" => {
                sp_cases += 1;
                let s1 = build_surface(&c["s1"]);
                let s2 = build_surface(&c["s2"]);
                let mut sp = IntSS::new();
                sp.perform_with_start(&s1, &s2, 1e-7, 2.0, 2.0, 0.5, 0.5, true, false, false).unwrap();
                assert_eq!(sp.is_done(), c["done"].as_bool().unwrap());
            }
            _ => {}
        }
    }
    println!("errors_agreed={err_agreed}, start_point_cases={sp_cases}");
    assert_eq!(err_agreed, 10);
    assert!(sp_cases >= 2);
    if agr.compared > 0 {
        agr.assert_within("start_point", 0);
    }
}
