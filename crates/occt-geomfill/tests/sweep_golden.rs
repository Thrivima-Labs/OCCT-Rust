use occt_geom::{
    BSplineCurve, Circle, Curve, GeomAdaptorCurve, GeomAdaptorSurface, GeomSurface, HCurve,
    HSurface, Line, Plane, Surface, TrimmedCurve,
};
use occt_geomfill::law::{LawFunc, LawLinear, LawS};
use occt_geomfill::location::{CurveAndTrihedron, LocationDraft, LocationLaw};
use occt_geomfill::section::{EvolvedSection, NSections, SectionLaw, UniformSection};
use occt_geomfill::sweep::{ApproxStyle, Sweep};
use occt_geomfill::trihedron::{ConstantBiNormal, CorrectedFrenet, Fixed, Frenet, TrihedronLaw};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Mat, Pnt, Pnt2d, Vec2d, Vec3};
use occt_testkit::{f, golden, Agreement};
use serde_json::Value;
use std::f64::consts::PI;
use std::sync::Arc;

fn fv(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(f).collect()
}

fn iv(v: &Value) -> Vec<i32> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap() as i32).collect()
}

fn pv(v: &Value) -> Vec<Pnt> {
    fv(v).as_chunks::<3>().0.iter().map(|c| Pnt::new(c[0], c[1], c[2])).collect()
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

fn bs_adaptor(v: &Value) -> GeomAdaptorCurve {
    let hc: HCurve = Arc::new(Curve::BSpline(build_bs(v)));
    GeomAdaptorCurve::new(&hc).unwrap()
}

fn push_mat(out: &mut Vec<f64>, m: &Mat) {
    for i in 1..=3 {
        for j in 1..=3 {
            out.push(m.value(i, j).unwrap());
        }
    }
}

fn push_v(out: &mut Vec<f64>, v: &Vec3) {
    out.push(v.x());
    out.push(v.y());
    out.push(v.z());
}

fn push_p(out: &mut Vec<f64>, p: &Pnt) {
    out.push(p.x());
    out.push(p.y());
    out.push(p.z());
}

fn check_loc(agr: &mut Agreement, label: &str, loc: &mut dyn LocationLaw, c: &Value, n2d: usize) {
    let ts = fv(&c["ts"]);
    let mut d0 = Vec::new();
    let mut d1 = Vec::new();
    let mut d2 = Vec::new();
    let mut p2d0 = Vec::new();
    let mut p2d1 = Vec::new();
    let mut dp2d1 = Vec::new();
    let mut ok0 = Vec::new();
    let mut ok1 = Vec::new();
    let mut ok2 = Vec::new();
    let mut a2d = vec![Pnt2d::new(0.0, 0.0); n2d.max(1)];
    let mut da2d = vec![Vec2d::default(); n2d.max(1)];
    let mut d2a2d = vec![Vec2d::default(); n2d.max(1)];

    for t in ts {
        let r0 = if n2d > 0 { loc.d0_2d(t, &mut a2d).unwrap() } else { loc.d0(t).unwrap() };
        match r0 {
            Some((m, v)) => {
                ok0.push(1);
                push_mat(&mut d0, &m);
                push_v(&mut d0, &v);
                for p in a2d.iter().take(n2d) {
                    p2d0.push(p.x());
                    p2d0.push(p.y());
                }
            }
            None => ok0.push(0),
        }
        match loc.d1(t, &mut a2d, &mut da2d).unwrap() {
            Some((m, v, dm, dv)) => {
                ok1.push(1);
                push_mat(&mut d1, &m);
                push_v(&mut d1, &v);
                push_mat(&mut d1, &dm);
                push_v(&mut d1, &dv);
                for k in 0..n2d {
                    p2d1.push(a2d[k].x());
                    p2d1.push(a2d[k].y());
                    dp2d1.push(da2d[k].x());
                    dp2d1.push(da2d[k].y());
                }
            }
            None => ok1.push(0),
        }
        match loc.d2(t, &mut a2d, &mut da2d, &mut d2a2d).unwrap() {
            Some((m, v, dm, dv, d2m, d2v)) => {
                ok2.push(1);
                push_mat(&mut d2, &m);
                push_v(&mut d2, &v);
                push_mat(&mut d2, &dm);
                push_v(&mut d2, &dv);
                push_mat(&mut d2, &d2m);
                push_v(&mut d2, &d2v);
            }
            None => ok2.push(0),
        }
    }
    assert_eq!(ok0, iv(&c["ok0"]), "{label} ok0");
    agr.check_all(&format!("{label}_d0"), &d0, &fv(&c["d0"]));
    assert_eq!(ok1, iv(&c["ok1"]), "{label} ok1");
    agr.check_all(&format!("{label}_d1"), &d1, &fv(&c["d1"]));
    assert_eq!(ok2, iv(&c["ok2"]), "{label} ok2");
    agr.check_all(&format!("{label}_d2"), &d2, &fv(&c["d2"]));
    if n2d > 0 {
        agr.check_all(&format!("{label}_p2d0"), &p2d0, &fv(&c["p2d0"]));
        agr.check_all(&format!("{label}_p2d1"), &p2d1, &fv(&c["p2d1"]));
        agr.check_all(&format!("{label}_dp2d1"), &dp2d1, &fv(&c["dp2d1"]));
    }
}

fn check_sec(agr: &mut Agreement, label: &str, sec: &mut dyn SectionLaw, c: &Value) {
    let (np, nk, deg) = sec.section_shape();
    assert_eq!(vec![np as i32, nk as i32, deg], iv(&c["shape"]), "{label} shape");
    let ts = fv(&c["ts"]);
    let mut p = vec![Pnt::new(0.0, 0.0, 0.0); np];
    let mut dp = vec![Vec3::default(); np];
    let mut d2p = vec![Vec3::default(); np];
    let mut w = vec![0.0; np];
    let mut dw = vec![0.0; np];
    let mut d2w = vec![0.0; np];
    let mut d0 = Vec::new();
    let mut d1 = Vec::new();
    let mut d2 = Vec::new();
    let mut ok0 = Vec::new();
    let mut ok1 = Vec::new();
    let mut ok2 = Vec::new();
    for t in ts {
        let b0 = sec.d0(t, &mut p, &mut w).unwrap();
        ok0.push(if b0 { 1 } else { 0 });
        if b0 {
            for i in 0..np {
                push_p(&mut d0, &p[i]);
                d0.push(w[i]);
            }
        }
        let b1 = sec.d1(t, &mut p, &mut dp, &mut w, &mut dw).unwrap();
        ok1.push(if b1 { 1 } else { 0 });
        if b1 {
            for i in 0..np {
                push_p(&mut d1, &p[i]);
                push_v(&mut d1, &dp[i]);
                d1.push(w[i]);
                d1.push(dw[i]);
            }
        }
        let b2 = sec.d2(t, &mut p, &mut dp, &mut d2p, &mut w, &mut dw, &mut d2w).unwrap();
        ok2.push(if b2 { 1 } else { 0 });
        if b2 {
            for i in 0..np {
                push_p(&mut d2, &p[i]);
                push_v(&mut d2, &dp[i]);
                push_v(&mut d2, &d2p[i]);
                d2.push(w[i]);
                d2.push(dw[i]);
                d2.push(d2w[i]);
            }
        }
    }
    assert_eq!(ok0, iv(&c["ok0"]), "{label} ok0");
    agr.check_all(&format!("{label}_d0"), &d0, &fv(&c["d0"]));
    assert_eq!(ok1, iv(&c["ok1"]), "{label} ok1");
    agr.check_all(&format!("{label}_d1"), &d1, &fv(&c["d1"]));
    assert_eq!(ok2, iv(&c["ok2"]), "{label} ok2");
    agr.check_all(&format!("{label}_d2"), &d2, &fv(&c["d2"]));
    let bary = sec.barycentre_of_surf().unwrap();
    agr.check_all(&format!("{label}_bary"), &[bary.x(), bary.y(), bary.z()], &fv(&c["bary"]));
    agr.check(|| format!("{label}_maxs"), sec.maximal_section().unwrap(), f(&c["maxs"]));
}

fn check_surf_grid(agr: &mut Agreement, label: &str, s: &Surface, c: &Value, nu: usize, nv: usize) {
    let (u1, u2, v1, v2) = s.bounds();
    agr.check_all(&format!("{label}_bnds"), &[u1, u2, v1, v2], &fv(&c["bnds"]));
    let mut pts = Vec::new();
    for i in 0..nu {
        let u = u1 + (u2 - u1) * i as f64 / (nu - 1) as f64;
        for j in 0..nv {
            let v = v1 + (v2 - v1) * j as f64 / (nv - 1) as f64;
            push_p(&mut pts, &s.d0(u, v).unwrap());
        }
    }
    agr.check_all(&format!("{label}_pts"), &pts, &fv(&c["pts"]));
}

#[test]
fn sweep_golden() {
    let mut agr = Agreement::default();
    let mut errs = 0usize;

    for c in golden("geomfill_sweep") {
        let op = c["op"].as_str().unwrap();
        match op {
            "loc_cat" => {
                let kind = c["kind"].as_i64().unwrap();
                let ac = bs_adaptor(&c["bs"]);
                let tri: Box<dyn TrihedronLaw> = match kind {
                    0 => Box::new(Frenet::new()),
                    1 => Box::new(CorrectedFrenet::new(false)),
                    2 => Box::new(Fixed::new(&Vec3::new(0.0, 0.0, 1.0), &Vec3::new(1.0, 0.0, 0.0)).unwrap()),
                    _ => Box::new(ConstantBiNormal::new(&Dir::DZ)),
                };
                let mut loc = CurveAndTrihedron::new(tri);
                loc.set_curve(&ac).unwrap();
                check_loc(&mut agr, &format!("loc_cat_{kind}"), &mut loc, &c, 0);
                let (am, av) = loc.get_average_law().unwrap();
                let mut avg = Vec::new();
                push_mat(&mut avg, &am);
                push_v(&mut avg, &av);
                agr.check_all(&format!("loc_cat_{kind}_avg"), &avg, &fv(&c["avg"]));
            }
            "loc_draft" => {
                let ac = bs_adaptor(&c["bs"]);
                let ang = f(&c["ang"]);
                let pln = Plane::new(Ax3::from_ax2(&Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 6.0), Dir::DZ)));
                let hs: HSurface = Arc::new(Surface::Plane(pln));
                let gas = GeomAdaptorSurface::new(&hs).unwrap();
                let mut loc = LocationDraft::new(&Dir::DZ, ang).unwrap();
                loc.set_curve(&ac).unwrap();
                loc.set_stop_surf(&gas).unwrap();
                let intersec = c["intersec"].as_i64().unwrap() != 0;
                assert_eq!(loc.is_intersec(), intersec, "loc_draft intersec");
                check_loc(&mut agr, "loc_draft", &mut loc, &c, if intersec { 2 } else { 0 });
            }
            "sec_unif_circ" => {
                let circ = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), 1.5).unwrap();
                let mut sec = UniformSection::new(&Curve::Circle(circ), 0.0, 4.0).unwrap();
                check_sec(&mut agr, "sec_unif_circ", &mut sec, &c);
            }
            "sec_unif_bs" => {
                let bs = build_bs(&c["bs"]);
                let mut sec = UniformSection::new(&Curve::BSpline(bs), 0.0, 4.0).unwrap();
                check_sec(&mut agr, "sec_unif_bs", &mut sec, &c);
            }
            "sec_evolved" => {
                let kind = c["kind"].as_i64().unwrap();
                let bs = build_bs(&c["bs"]);
                let law = if kind == 0 {
                    let mut lin = LawLinear::new();
                    lin.set(0.0, 0.6, 4.0, 1.8);
                    LawFunc::Linear(lin)
                } else {
                    LawFunc::BSpFunc(LawS::build_with_slopes(0.0, 0.7, 0.0, 4.0, 1.5, 0.0).unwrap())
                };
                let mut sec = EvolvedSection::new(&Curve::BSpline(bs), &law).unwrap();
                check_sec(&mut agr, &format!("sec_evolved_{kind}"), &mut sec, &c);
            }
            "sec_nsections" => {
                let n = c["n"].as_i64().unwrap() as usize;
                let secs: Vec<Curve> = c["secs"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|v| Curve::BSpline(build_bs(v)))
                    .collect();
                let params: Vec<f64> = (0..n).map(|k| k as f64 / (n - 1) as f64).collect();
                let mut sec = NSections::with_bounds(secs, params, 0.0, 1.0, 0.0, 1.0).unwrap();
                check_sec(&mut agr, &format!("sec_nsections_{n}"), &mut sec, &c);
                assert_eq!(sec.is_constant().0, c["is_const"].as_i64().unwrap() != 0);
                assert_eq!(sec.is_conical_law().0, c["is_conic"].as_i64().unwrap() != 0);
            }
            "sweep_kpart_cyl" => {
                let spine = Line::new(Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ));
                let ac = GeomAdaptorCurve::with_bounds(&Arc::new(Curve::Line(spine)), 0.0, 5.0).unwrap();
                let tri = Box::new(Fixed::new(&Vec3::new(0.0, 0.0, 1.0), &Vec3::new(1.0, 0.0, 0.0)).unwrap());
                let mut loc = CurveAndTrihedron::new(tri);
                loc.set_curve(&ac).unwrap();
                let circ = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), 2.0).unwrap();
                let mut sec = UniformSection::new(&Curve::Circle(circ), 0.0, 5.0).unwrap();
                let mut sw = Sweep::new(&mut loc, true);
                sw.build(&mut sec, ApproxStyle::Location, occt_geom::Shape::C2, 11, 20).unwrap();
                assert_eq!(sw.is_done(), c["done"].as_i64().unwrap() != 0);
                assert_eq!(sw.exchange_uv(), c["exch"].as_i64().unwrap() != 0);
                assert_eq!(sw.u_reversed(), c["urev"].as_i64().unwrap() != 0);
                assert_eq!(sw.v_reversed(), c["vrev"].as_i64().unwrap() != 0);
                agr.check(|| "sweep_kpart_cyl_err".to_string(), sw.error_on_surface(), f(&c["err"]));
                check_surf_grid(&mut agr, "sweep_kpart_cyl", sw.surface().unwrap(), &c, 5, 5);
            }
            "sweep_kpart_plane" => {
                let spine = Line::new(Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ));
                let ac = GeomAdaptorCurve::with_bounds(&Arc::new(Curve::Line(spine)), 0.0, 5.0).unwrap();
                let tri = Box::new(Fixed::new(&Vec3::new(0.0, 0.0, 1.0), &Vec3::new(1.0, 0.0, 0.0)).unwrap());
                let mut loc = CurveAndTrihedron::new(tri);
                loc.set_curve(&ac).unwrap();
                let lsec = Line::new(Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DX));
                let tsec = TrimmedCurve::new(Arc::new(Curve::Line(lsec)), -1.0, 2.0, true, true).unwrap();
                let mut sec = UniformSection::new(&Curve::Trimmed(tsec), 0.0, 5.0).unwrap();
                let mut sw = Sweep::new(&mut loc, true);
                sw.build(&mut sec, ApproxStyle::Location, occt_geom::Shape::C2, 11, 20).unwrap();
                assert_eq!(sw.is_done(), c["done"].as_i64().unwrap() != 0);
                assert_eq!(sw.exchange_uv(), c["exch"].as_i64().unwrap() != 0);
                agr.check(|| "sweep_kpart_plane_err".to_string(), sw.error_on_surface(), f(&c["err"]));
                check_surf_grid(&mut agr, "sweep_kpart_plane", sw.surface().unwrap(), &c, 5, 5);
            }
            "sweep_kpart_torus" => {
                let spine = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), 5.0).unwrap();
                let ac = GeomAdaptorCurve::with_bounds(&Arc::new(Curve::Circle(spine)), 0.0, 2.0 * PI).unwrap();
                let tri = Box::new(Frenet::new());
                let mut loc = CurveAndTrihedron::new(tri);
                loc.set_curve(&ac).unwrap();
                let circ = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DY), 1.0).unwrap();
                let mut sec = UniformSection::new(&Curve::Circle(circ), 0.0, 2.0 * PI).unwrap();
                let mut sw = Sweep::new(&mut loc, true);
                sw.build(&mut sec, ApproxStyle::Location, occt_geom::Shape::C2, 11, 20).unwrap();
                assert_eq!(sw.is_done(), c["done"].as_i64().unwrap() != 0);
                assert_eq!(sw.exchange_uv(), c["exch"].as_i64().unwrap() != 0);
                assert_eq!(sw.u_reversed(), c["urev"].as_i64().unwrap() != 0);
                assert_eq!(sw.v_reversed(), c["vrev"].as_i64().unwrap() != 0);
                agr.check(|| "sweep_kpart_torus_err".to_string(), sw.error_on_surface(), f(&c["err"]));
                check_surf_grid(&mut agr, "sweep_kpart_torus", sw.surface().unwrap(), &c, 5, 5);
            }
            "sweep_all" => {
                let mode = c["mode"].as_i64().unwrap();
                let ac = bs_adaptor(&c["spine"]);
                let tri: Box<dyn TrihedronLaw> = match mode {
                    0 => Box::new(Frenet::new()),
                    1 => Box::new(CorrectedFrenet::new(false)),
                    _ => Box::new(Fixed::new(&Vec3::new(0.0, 0.0, 1.0), &Vec3::new(1.0, 0.0, 0.0)).unwrap()),
                };
                let mut loc = CurveAndTrihedron::new(tri);
                loc.set_curve(&ac).unwrap();
                let mut sec: Box<dyn SectionLaw> = match mode {
                    0 => {
                        let circ = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), 0.5).unwrap();
                        Box::new(UniformSection::new(&Curve::Circle(circ), 0.0, 4.0).unwrap())
                    }
                    1 => {
                        let sbs = build_bs(&c["sec"]);
                        Box::new(UniformSection::new(&Curve::BSpline(sbs), 0.0, 4.0).unwrap())
                    }
                    _ => {
                        let sbs = build_bs(&c["sec"]);
                        let mut lin = LawLinear::new();
                        lin.set(0.0, 0.5, 4.0, 1.4);
                        Box::new(EvolvedSection::new(&Curve::BSpline(sbs), &LawFunc::Linear(lin)).unwrap())
                    }
                };
                let mut sw = Sweep::new(&mut loc, false);
                sw.set_tolerance(1.0e-3, 1.0e-3, 1.0e-4, 1.0e-2);
                sw.build(sec.as_mut(), ApproxStyle::Location, occt_geom::Shape::C2, 11, 20).unwrap();
                assert_eq!(sw.is_done(), c["done"].as_i64().unwrap() != 0, "sweep_all {mode} done");
                agr.check(|| format!("sweep_all_{mode}_err"), sw.error_on_surface(), f(&c["err"]));
                if sw.is_done() {
                    let s = sw.surface().unwrap();
                    let bs = match s {
                        Surface::BSpline(b) => b,
                        _ => panic!("expected BSplineSurface"),
                    };
                    assert_eq!(
                        vec![
                            bs.u_degree(),
                            bs.v_degree(),
                            bs.nb_u_poles(),
                            bs.nb_v_poles(),
                            bs.nb_u_knots(),
                            bs.nb_v_knots(),
                        ],
                        iv(&c["shape"]),
                        "sweep_all {mode} shape"
                    );
                    check_surf_grid(&mut agr, &format!("sweep_all_{mode}"), s, &c, 5, 7);
                }
            }
            "sweep_periodic" => {
                let ac = bs_adaptor(&c["spine"]);
                let tri = Box::new(Frenet::new());
                let mut loc = CurveAndTrihedron::new(tri);
                loc.set_curve(&ac).unwrap();
                let circ = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), 0.4).unwrap();
                let mut sec = UniformSection::new(&Curve::Circle(circ), 0.0, 2.0 * PI).unwrap();
                let mut sw = Sweep::new(&mut loc, false);
                sw.set_tolerance(1.0e-3, 1.0e-3, 1.0e-4, 1.0e-2);
                sw.build(&mut sec, ApproxStyle::Location, occt_geom::Shape::C2, 11, 20).unwrap();
                assert_eq!(sw.is_done(), c["done"].as_i64().unwrap() != 0, "sweep_periodic done");
                agr.check(|| "sweep_periodic_err".to_string(), sw.error_on_surface(), f(&c["err"]));
                if sw.is_done() {
                    let s = sw.surface().unwrap();
                    let bs = match s {
                        Surface::BSpline(b) => b,
                        _ => panic!("expected BSplineSurface"),
                    };
                    assert_eq!(
                        vec![
                            bs.u_degree(),
                            bs.v_degree(),
                            bs.nb_u_poles(),
                            bs.nb_v_poles(),
                            bs.nb_u_knots(),
                            bs.nb_v_knots(),
                        ],
                        iv(&c["shape"]),
                        "sweep_periodic shape"
                    );
                    check_surf_grid(&mut agr, "sweep_periodic", s, &c, 5, 7);
                }
            }
            "err_evolved_const" => {
                let circ = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), 1.0).unwrap();
                let mut lin = LawLinear::new();
                lin.set(0.0, 0.5, 1.0, 1.5);
                let sec = EvolvedSection::new(&Curve::Circle(circ), &LawFunc::Linear(lin)).unwrap();
                assert!(sec.constant_section().is_err());
                errs += 1;
            }
            "err_nsec_circl" => {
                let line = Line::new(Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DX));
                let t1 = Curve::Trimmed(TrimmedCurve::new(Arc::new(Curve::Line(line)), 0.0, 1.0, true, true).unwrap());
                let t2 = Curve::Trimmed(TrimmedCurve::new(Arc::new(Curve::Line(line)), 0.0, 2.0, true, true).unwrap());
                let sec = NSections::new(vec![t1, t2]).unwrap();
                assert!(sec.circl_section(0.5).is_err());
                errs += 1;
            }
            "err_unif_circl" => {
                let circ = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), 1.0).unwrap();
                let sec = UniformSection::new(&Curve::Circle(circ), 0.0, 1.0).unwrap();
                assert!(sec.circl_section(0.5).is_err());
                errs += 1;
            }
            "sweep_kpart_rev_line" => {
                let kind = c["kind"].as_i64().unwrap();
                let spine = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), 3.0).unwrap();
                let ac = GeomAdaptorCurve::with_bounds(&Arc::new(Curve::Circle(spine)), 0.0, 2.0 * PI).unwrap();
                let tri = Box::new(Frenet::new());
                let mut loc = CurveAndTrihedron::new(tri);
                loc.set_curve(&ac).unwrap();
                let ldir = if kind == 0 { Dir::DY } else { Dir::new(0.5, 1.0, 0.0).unwrap() };
                let lsec = Line::new(Ax1::new(Pnt::new(0.0, 0.0, 0.0), ldir));
                let tsec = TrimmedCurve::new(Arc::new(Curve::Line(lsec)), 0.0, 2.0, true, true).unwrap();
                let mut sec = UniformSection::new(&Curve::Trimmed(tsec), 0.0, 2.0 * PI).unwrap();
                let mut sw = Sweep::new(&mut loc, true);
                sw.build(&mut sec, ApproxStyle::Location, occt_geom::Shape::C2, 11, 20).unwrap();
                assert_eq!(sw.is_done(), c["done"].as_i64().unwrap() != 0);
                assert_eq!(sw.exchange_uv(), c["exch"].as_i64().unwrap() != 0);
                agr.check(|| format!("sweep_kpart_rev_line_{kind}_err"), sw.error_on_surface(), f(&c["err"]));
                if sw.is_done() {
                    check_surf_grid(&mut agr, &format!("sweep_kpart_rev_line_{kind}"), sw.surface().unwrap(), &c, 5, 5);
                }
            }
            other => panic!("unknown op {other}"),
        }
    }
    println!("sweep_golden: errors agreed = {errs}");
    agr.assert_within("sweep_golden", 0);
}
