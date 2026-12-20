mod common;

use common::{build_surface, build_wline, check_mbspc, parse_doubles, parse_ints, pnt, pnt2};
use occt_approx::bspl_compute_line::ParametrizationType;
use occt_geom::geom2d::BSplineCurve2d;
use occt_geom::BSplineCurve;
use occt_geomint::check_bspline::{check_and_fix_tangent_2d, check_and_fix_tangent_3d};
use occt_geomint::geom_int::adjust_periodic;
use occt_geomint::knot_tools::define_par_type;
use occt_geomint::WLApprox;
use occt_geom::GeomAdaptorSurface;
use occt_intss::adaptor::Surface;
use occt_testkit::{f, fa, golden, Agreement};

#[test]
fn adjust_periodic_matches_occt() {
    let mut agr = Agreement::default();
    let mut cases = 0;
    for c in golden("geomint_approx") {
        if c["op"] != "adjust_periodic" { continue; }
        cases += 1;
        let (adj, new_par, off) = adjust_periodic(f(&c["par"]), f(&c["pmin"]), f(&c["pmax"]), f(&c["per"]), f(&c["eps"]));
        assert_eq!(adj, c["adj"].as_bool().unwrap());
        agr.check(|| "new_par".into(), new_par, f(&c["new_par"]));
        agr.check(|| "offset".into(), off, f(&c["offset"]));
    }
    assert!(cases > 0);
    agr.assert_within("adjust_periodic", 0);
}

#[test]
fn check_bspline_matches_occt() {
    let mut agr = Agreement::default();
    let mut cases = 0;
    for c in golden("geomint_approx") {
        match c["op"].as_str().unwrap() {
            "check_bspl3" => {
                cases += 1;
                let poles: Vec<_> = c["poles"].as_array().unwrap().iter().map(pnt).collect();
                let mut bs = BSplineCurve::new(poles, parse_doubles(&c["knots"]), parse_ints(&c["mults"]), c["deg"].as_i64().unwrap() as i32, false).unwrap();
                let (ff, fl) = check_and_fix_tangent_3d(&mut bs, f(&c["tol"]), f(&c["atol"]), true, true);
                assert_eq!(ff, c["ff"].as_bool().unwrap());
                assert_eq!(fl, c["fl"].as_bool().unwrap());
                for (i, ep) in c["out"]["poles"].as_array().unwrap().iter().enumerate() {
                    let p = bs.pole((i + 1) as i32).unwrap();
                    agr.check_all("pole3", &[p.x(), p.y(), p.z()], &fa::<3>(ep));
                }
            }
            "check_bspl2" => {
                cases += 1;
                let poles: Vec<_> = c["poles"].as_array().unwrap().iter().map(pnt2).collect();
                let mut bs = BSplineCurve2d::new(poles, parse_doubles(&c["knots"]), parse_ints(&c["mults"]), c["deg"].as_i64().unwrap() as i32, false).unwrap();
                let (ff, fl) = check_and_fix_tangent_2d(&mut bs, f(&c["tol"]), f(&c["atol"]), true, true);
                assert_eq!(ff, c["ff"].as_bool().unwrap());
                assert_eq!(fl, c["fl"].as_bool().unwrap());
                for (i, ep) in c["out"]["poles"].as_array().unwrap().iter().enumerate() {
                    let p = bs.pole((i + 1) as i32).unwrap();
                    agr.check_all("pole2", &[p.x(), p.y()], &fa::<2>(ep));
                }
            }
            _ => {}
        }
    }
    assert!(cases > 0);
    agr.assert_within("check_bspline", 0);
}

#[test]
fn wl_approx_line_matches_occt() {
    let mut agr = Agreement::default();
    let mut cases = 0;
    let mut errs = 0;
    for c in golden("geomint_approx") {
        if c["op"] != "wl_approx_line" { continue; }
        cases += 1;
        let id = c["id"].as_i64().unwrap();
        let wl = build_wline(&c["pts"]);
        let n = wl.nb_pnts();
        let axyz = c["axyz"].as_bool().unwrap();
        let au1 = c["au1"].as_bool().unwrap();
        let au2 = c["au2"].as_bool().unwrap();
        let tang = c["tang"].as_bool().unwrap();
        let pt = ParametrizationType::from_i32(c["pt"].as_i64().unwrap() as i32);
        let tol = f(&c["tol"]);

        let def_pt = define_par_type(&wl, 1, n, axyz, au1, au2);
        assert_eq!(def_pt as i32, c["def_pt"].as_i64().unwrap() as i32, "case {id} define_par_type");

        let mut app = WLApprox::new();
        app.set_parameters(tol, tol, 4, 8, 0, 30, tang, pt);
        let r = app.perform_line(&wl, axyz, au1, au2, 1, n);
        match (r, c.get("e")) {
            (Err(_), Some(_)) => { errs += 1; continue; }
            (Ok(()), Some(_)) => panic!("case {id}: OCCT threw, Rust succeeded"),
            (Err(e), None) => panic!("case {id}: Rust failed ({e}), OCCT succeeded"),
            (Ok(()), None) => {}
        }
        let done = app.is_done();
        assert_eq!(done, c["done"].as_bool().unwrap(), "case {id} done");
        if done {
            agr.check(|| format!("wl_line_{id} t3"), app.tol_reached3d(), f(&c["t3"]));
            agr.check(|| format!("wl_line_{id} t2"), app.tol_reached2d(), f(&c["t2"]));
            check_mbspc(&mut agr, &format!("wl_line_{id}"), app.value(1), &c["val"]);
        }
    }
    println!("wl_approx_line: {cases} cases, {errs} errs agreed");
    assert!(cases > 0);
    agr.assert_within("wl_approx_line", 0);
}

#[test]
fn wl_approx_surf_matches_occt() {
    let mut agr = Agreement::default();
    let mut cases = 0;
    let mut errs = 0;
    for c in golden("geomint_approx") {
        if c["op"] != "wl_approx_surf" { continue; }
        cases += 1;
        let id = c["id"].as_i64().unwrap();
        let li = c["li"].as_i64().unwrap();
        let s1 = Surface::Geom(GeomAdaptorSurface::new(&build_surface(&c["s1"])).unwrap());
        let s2 = Surface::Geom(GeomAdaptorSurface::new(&build_surface(&c["s2"])).unwrap());
        let wl = build_wline(&c["pts"]);
        let n = wl.nb_pnts();
        let axyz = c["axyz"].as_bool().unwrap();
        let au1 = c["au1"].as_bool().unwrap();
        let au2 = c["au2"].as_bool().unwrap();
        let pt = ParametrizationType::from_i32(c["pt"].as_i64().unwrap() as i32);

        let mut app = WLApprox::new();
        app.set_parameters(1e-7, 1e-7, 4, 8, 0, 30, true, pt);
        let r = app.perform(&s1, &s2, &wl, axyz, au1, au2, 1, n);
        match (r, c.get("e")) {
            (Err(_), Some(_)) => { errs += 1; continue; }
            (Ok(()), Some(_)) => panic!("case {id}/{li}: OCCT threw, Rust succeeded"),
            (Err(e), None) => panic!("case {id}/{li}: Rust failed ({e}), OCCT succeeded"),
            (Ok(()), None) => {}
        }
        let done = app.is_done();
        assert_eq!(done, c["done"].as_bool().unwrap(), "case {id}/{li} done");
        if done {
            agr.check(|| format!("wl_surf_{id}_{li} t3"), app.tol_reached3d(), f(&c["t3"]));
            agr.check(|| format!("wl_surf_{id}_{li} t2"), app.tol_reached2d(), f(&c["t2"]));
            check_mbspc(&mut agr, &format!("wl_surf_{id}_{li}"), app.value(1), &c["val"]);
        }
    }
    println!("wl_approx_surf: {cases} cases, {errs} errs agreed");
    assert!(cases > 0);
    agr.assert_within("wl_approx_surf", 0);
}
