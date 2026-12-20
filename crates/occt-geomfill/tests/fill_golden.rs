use occt_geom::{BSplineCurve, BSplineSurface, BezierCurve, BezierSurface, Circle, Curve, GeomSurface, HCurve};
use occt_geomfill::app_blend::{AppBlendApprox, AppSurf};
use occt_geomfill::bezier_curves::GeomFillBezierCurves;
use occt_geomfill::bspline_curves::GeomFillBSplineCurves;
use occt_geomfill::filling::{
    coons, coons_rational, curved, curved2, curved2_rational, curved_rational, stretch,
    stretch_rational, FillingStyle,
};
use occt_geomfill::profiler::{GeomFillGenerator, GeomFillLine, GeomFillSectionGenerator};
use occt_gp::{Ax2, Dir, Pnt};
use occt_testkit::{f, golden, Agreement};
use serde_json::Value;
use std::sync::Arc;

fn fv(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(f).collect()
}

fn iv(v: &Value) -> Vec<i32> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap() as i32).collect()
}

fn pv(v: &Value) -> Vec<Pnt> {
    let a = fv(v);
    a.as_chunks::<3>().0.iter().map(|c| Pnt::new(c[0], c[1], c[2])).collect()
}

fn flat_pnts(ps: &[Pnt]) -> Vec<f64> {
    let mut out = Vec::with_capacity(ps.len() * 3);
    for p in ps {
        out.push(p.x());
        out.push(p.y());
        out.push(p.z());
    }
    out
}

fn build_bez(v: &Value) -> BezierCurve {
    let p = pv(&v["p"]);
    if v["rat"].as_i64().unwrap() != 0 {
        BezierCurve::new_rational(p, fv(&v["w"])).unwrap()
    } else {
        BezierCurve::new(p).unwrap()
    }
}

fn build_bs(v: &Value) -> BSplineCurve {
    let deg = v["deg"].as_i64().unwrap() as i32;
    let per = v["per"].as_i64().unwrap() != 0;
    let p = pv(&v["p"]);
    let k = fv(&v["k"]);
    let m = iv(&v["m"]);
    if v["rat"].as_i64().unwrap() != 0 {
        BSplineCurve::new_rational(p, fv(&v["w"]), k, m, deg, per, false).unwrap()
    } else {
        BSplineCurve::new(p, k, m, deg, per).unwrap()
    }
}

fn style_from(i: i64) -> FillingStyle {
    match i {
        0 => FillingStyle::StretchStyle,
        1 => FillingStyle::CoonsStyle,
        2 => FillingStyle::CurvedStyle,
        _ => unreachable!(),
    }
}

fn cmp_bez_surf(agr: &mut Agreement, label: &str, s: &BezierSurface, exp: &Value) {
    assert_eq!(s.nb_u_poles() as i64, exp["nu"].as_i64().unwrap(), "{label} nu");
    assert_eq!(s.nb_v_poles() as i64, exp["nv"].as_i64().unwrap(), "{label} nv");
    assert_eq!(s.u_degree() as i64, exp["udeg"].as_i64().unwrap(), "{label} udeg");
    assert_eq!(s.v_degree() as i64, exp["vdeg"].as_i64().unwrap(), "{label} vdeg");
    assert_eq!(s.is_u_rational(), exp["urat"].as_i64().unwrap() != 0, "{label} urat");
    assert_eq!(s.is_v_rational(), exp["vrat"].as_i64().unwrap() != 0, "{label} vrat");
    agr.check_all(&format!("{label}_p"), &flat_pnts(s.poles()), &fv(&exp["p"]));
    let exp_w = fv(&exp["w"]);
    if s.is_u_rational() || s.is_v_rational() {
        agr.check_all(&format!("{label}_w"), s.weights(), &exp_w);
    }
}

fn cmp_bs_surf(agr: &mut Agreement, label: &str, s: &BSplineSurface, exp: &Value) {
    assert_eq!(s.nb_u_poles() as i64, exp["nu"].as_i64().unwrap(), "{label} nu");
    assert_eq!(s.nb_v_poles() as i64, exp["nv"].as_i64().unwrap(), "{label} nv");
    assert_eq!(s.u_degree() as i64, exp["udeg"].as_i64().unwrap(), "{label} udeg");
    assert_eq!(s.v_degree() as i64, exp["vdeg"].as_i64().unwrap(), "{label} vdeg");
    assert_eq!(s.is_u_periodic(), exp["uper"].as_i64().unwrap() != 0, "{label} uper");
    assert_eq!(s.is_v_periodic(), exp["vper"].as_i64().unwrap() != 0, "{label} vper");
    assert_eq!(s.u_multiplicities(), iv(&exp["um"]).as_slice(), "{label} um");
    assert_eq!(s.v_multiplicities(), iv(&exp["vm"]).as_slice(), "{label} vm");
    agr.check_all(&format!("{label}_p"), &flat_pnts(s.poles()), &fv(&exp["p"]));
    agr.check_all(&format!("{label}_w"), s.weights(), &fv(&exp["w"]));
    agr.check_all(&format!("{label}_uk"), s.u_knots(), &fv(&exp["uk"]));
    agr.check_all(&format!("{label}_vk"), s.v_knots(), &fv(&exp["vk"]));
}

#[test]
fn fill_golden() {
    let mut agr = Agreement::default();
    let mut errs = 0usize;

    for c in golden("geomfill_fill") {
        let op = c["op"].as_str().unwrap();
        match op {
            "filling4" => {
                let style = style_from(c["style"].as_i64().unwrap());
                let rat = c["rat"].as_i64().unwrap() != 0;
                let (p1, p2, p3, p4) = (pv(&c["p1"]), pv(&c["p2"]), pv(&c["p3"]), pv(&c["p4"]));
                let res = if rat {
                    let (w1, w2, w3, w4) = (fv(&c["w1"]), fv(&c["w2"]), fv(&c["w3"]), fv(&c["w4"]));
                    match style {
                        FillingStyle::StretchStyle => stretch_rational(&p1, &p2, &p3, &p4, &w1, &w2, &w3, &w4),
                        FillingStyle::CoonsStyle => coons_rational(&p1, &p2, &p3, &p4, &w1, &w2, &w3, &w4),
                        FillingStyle::CurvedStyle => curved_rational(&p1, &p2, &p3, &p4, &w1, &w2, &w3, &w4),
                    }
                } else {
                    match style {
                        FillingStyle::StretchStyle => stretch(&p1, &p2, &p3, &p4),
                        FillingStyle::CoonsStyle => coons(&p1, &p2, &p3, &p4),
                        FillingStyle::CurvedStyle => curved(&p1, &p2, &p3, &p4),
                    }
                }
                .unwrap();
                let exp = &c["out"];
                assert_eq!(res.nb_u_poles() as i64, exp["nu"].as_i64().unwrap());
                assert_eq!(res.nb_v_poles() as i64, exp["nv"].as_i64().unwrap());
                assert_eq!(res.is_rational(), exp["rat"].as_i64().unwrap() != 0);
                agr.check_all("filling4_p", &flat_pnts(res.poles()), &fv(&exp["p"]));
                if rat {
                    agr.check_all("filling4_w", res.weights(), &fv(&exp["w"]));
                }
            }
            "filling2" => {
                let rat = c["rat"].as_i64().unwrap() != 0;
                let (p1, p2) = (pv(&c["p1"]), pv(&c["p2"]));
                let res = if rat {
                    curved2_rational(&p1, &p2, &fv(&c["w1"]), &fv(&c["w2"])).unwrap()
                } else {
                    curved2(&p1, &p2).unwrap()
                };
                let exp = &c["out"];
                agr.check_all("filling2_p", &flat_pnts(res.poles()), &fv(&exp["p"]));
                if rat {
                    agr.check_all("filling2_w", res.weights(), &fv(&exp["w"]));
                }
            }
            "bez4" => {
                let gf = GeomFillBezierCurves::from_4(
                    &build_bez(&c["c1"]),
                    &build_bez(&c["c2"]),
                    &build_bez(&c["c3"]),
                    &build_bez(&c["c4"]),
                    style_from(c["style"].as_i64().unwrap()),
                )
                .unwrap();
                cmp_bez_surf(&mut agr, "bez4", gf.surface().unwrap(), &c["out"]);
            }
            "bez3" => {
                let gf = GeomFillBezierCurves::from_3(
                    &build_bez(&c["c1"]),
                    &build_bez(&c["c2"]),
                    &build_bez(&c["c3"]),
                    style_from(c["style"].as_i64().unwrap()),
                )
                .unwrap();
                cmp_bez_surf(&mut agr, "bez3", gf.surface().unwrap(), &c["out"]);
            }
            "bez2" => {
                let mut c1 = build_bez(&c["c1"]);
                let c2 = build_bez(&c["c2"]);
                let gf = GeomFillBezierCurves::from_2(&mut c1, &c2, style_from(c["style"].as_i64().unwrap())).unwrap();
                cmp_bez_surf(&mut agr, "bez2", gf.surface().unwrap(), &c["out"]);
            }
            "bez2_err" => {
                let mut c1 = build_bez(&c["c1"]);
                let c2 = build_bez(&c["c2"]);
                assert!(GeomFillBezierCurves::from_2(&mut c1, &c2, FillingStyle::CurvedStyle).is_err());
                errs += 1;
            }
            "bs4" => {
                let res = GeomFillBSplineCurves::from_4(
                    &build_bs(&c["c1"]),
                    &build_bs(&c["c2"]),
                    &build_bs(&c["c3"]),
                    &build_bs(&c["c4"]),
                    style_from(c["style"].as_i64().unwrap()),
                );
                match (res, c.get("e")) {
                    (Err(_), Some(_)) => errs += 1,
                    (Ok(gf), None) => cmp_bs_surf(&mut agr, "bs4", gf.surface().unwrap(), &c["out"]),
                    other => panic!("bs4 mismatch: {other:?}"),
                }
            }
            "bs3" => {
                let res = GeomFillBSplineCurves::from_3(
                    &build_bs(&c["c1"]),
                    &build_bs(&c["c2"]),
                    &build_bs(&c["c3"]),
                    style_from(c["style"].as_i64().unwrap()),
                );
                match (res, c.get("e")) {
                    (Err(_), Some(_)) => errs += 1,
                    (Ok(gf), None) => cmp_bs_surf(&mut agr, "bs3", gf.surface().unwrap(), &c["out"]),
                    other => panic!("bs3 mismatch: {other:?}"),
                }
            }
            "bs2" => {
                let mut c1 = build_bs(&c["c1"]);
                let c2 = build_bs(&c["c2"]);
                let res = GeomFillBSplineCurves::from_2(&mut c1, &c2, style_from(c["style"].as_i64().unwrap()));
                match (res, c.get("e")) {
                    (Err(_), Some(_)) => errs += 1,
                    (Ok(gf), None) => cmp_bs_surf(&mut agr, "bs2", gf.surface().unwrap(), &c["out"]),
                    other => panic!("bs2 mismatch: {other:?}"),
                }
            }
            "generator" => {
                let mut gen = GeomFillGenerator::new();
                for k in ["c1", "c2", "c3"] {
                    let hc: HCurve = Arc::new(Curve::BSpline(build_bs(&c[k])));
                    gen.add_curve(&hc).unwrap();
                }
                gen.perform(1e-6).unwrap();
                cmp_bs_surf(&mut agr, "generator", gen.surface().unwrap(), &c["out"]);
            }
            "generator_circ" => {
                let mut gen = GeomFillGenerator::new();
                let c1 = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()), f(&c["r1"])).unwrap();
                let c2 = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 3.0), Dir::new(0.0, 0.0, 1.0).unwrap()), f(&c["r2"])).unwrap();
                let hc1: HCurve = Arc::new(Curve::Circle(c1));
                let hc2: HCurve = Arc::new(Curve::Circle(c2));
                gen.add_curve(&hc1).unwrap();
                gen.add_curve(&hc2).unwrap();
                gen.perform(1e-6).unwrap();
                cmp_bs_surf(&mut agr, "generator_circ", gen.surface().unwrap(), &c["out"]);
            }
            "appsurf" => {
                let sp = c["sp"].as_i64().unwrap() != 0;
                let kp = c["kp"].as_i64().unwrap() != 0;
                let nsec = c["nsec"].as_i64().unwrap() as usize;
                let mut sg = GeomFillSectionGenerator::new();
                for k in 0..nsec {
                    let hc: HCurve = Arc::new(Curve::BSpline(build_bs(&c[format!("c{k}")])));
                    sg.add_curve(&hc).unwrap();
                }
                sg.perform(1e-6).unwrap();
                sg.set_param(&fv(&c["params"]));
                let lin = GeomFillLine::new(nsec as i32);
                let mut app = AppSurf::with_params(3, 8, 1e-4, 1e-4, 15, kp);
                app.perform(&lin, &sg, sp).unwrap();
                assert_eq!(app.is_done(), c["done"].as_i64().unwrap() != 0);
                if app.is_done() {
                    let exp = &c["out"];
                    let (ud, vd, nu, nv, _nuk, _nvk) = app.surf_shape().unwrap();
                    assert_eq!(nu as i64, exp["nu"].as_i64().unwrap(), "appsurf nu");
                    assert_eq!(nv as i64, exp["nv"].as_i64().unwrap(), "appsurf nv");
                    assert_eq!(ud as i64, exp["udeg"].as_i64().unwrap(), "appsurf udeg");
                    assert_eq!(vd as i64, exp["vdeg"].as_i64().unwrap(), "appsurf vdeg");
                    assert_eq!(app.surf_u_mults(), iv(&exp["um"]).as_slice(), "appsurf um");
                    assert_eq!(app.surf_v_mults(), iv(&exp["vm"]).as_slice(), "appsurf vm");
                    agr.check_all("appsurf_p", &flat_pnts(app.surf_poles()), &fv(&exp["p"]));
                    agr.check_all("appsurf_w", app.surf_weights(), &fv(&exp["w"]));
                    agr.check_all("appsurf_uk", app.surf_u_knots(), &fv(&exp["uk"]));
                    agr.check_all("appsurf_vk", app.surf_v_knots(), &fv(&exp["vk"]));
                    let (t3, t2) = app.tol_reached();
                    agr.check(|| "appsurf_t3".into(), t3, f(&exp["t3"]));
                    agr.check(|| "appsurf_t2".into(), t2, f(&exp["t2"]));
                }
            }
            other => panic!("unknown op {other}"),
        }
    }
    println!("fill_golden: errors agreed = {errs}");
    agr.assert_within("fill_golden", 0);
}
