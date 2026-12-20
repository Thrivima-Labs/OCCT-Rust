use occt_geom::{
    geom2d::{Curve2d, HCurve2d, Line2d},
    BSplineCurve, Circle, Curve, CylindricalSurface, Geom2dAdaptorCurve, GeomAdaptorCurve,
    GeomAdaptorSurface, HCurve, HSurface, Line, Shape, SphericalSurface, Surface,
};
use occt_geomfill::trihedron::*;
use occt_gp::{Ax1, Ax2, Ax2d, Ax3, Dir, Dir2d, Pnt, Pnt2d, Vec3, XYZ};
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
    fv(v).as_chunks::<3>().0.iter().map(|c| Pnt::new(c[0], c[1], c[2])).collect()
}

fn pnt(v: &Value) -> Pnt {
    let a = fv(v);
    Pnt::new(a[0], a[1], a[2])
}

fn vec3(v: &Value) -> Vec3 {
    let a = fv(v);
    Vec3::new(a[0], a[1], a[2])
}

fn dir(v: &Value) -> Dir {
    let a = fv(v);
    Dir::from_xyz_unchecked(XYZ::new(a[0], a[1], a[2]))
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

fn push_v(out: &mut Vec<f64>, v: &Vec3) {
    out.push(v.x());
    out.push(v.y());
    out.push(v.z());
}

fn check_tri(agr: &mut Agreement, label: &str, law: &mut dyn TrihedronLaw, c: &Value, do_d2: bool) {
    let ts = fv(&c["ts"]);
    let mut d0s = Vec::new();
    let mut d1s = Vec::new();
    let mut d2s = Vec::new();
    let mut ok0 = Vec::new();
    let mut ok1 = Vec::new();
    let mut ok2 = Vec::new();
    for t in ts {
        match law.d0(t).unwrap() {
            Some(r) => {
                ok0.push(1);
                push_v(&mut d0s, &r.tangent);
                push_v(&mut d0s, &r.normal);
                push_v(&mut d0s, &r.binormal);
            }
            None => ok0.push(0),
        }
        match law.d1(t).unwrap() {
            Some(r) => {
                ok1.push(1);
                push_v(&mut d1s, &r.tangent);
                push_v(&mut d1s, &r.dtangent);
                push_v(&mut d1s, &r.normal);
                push_v(&mut d1s, &r.dnormal);
                push_v(&mut d1s, &r.binormal);
                push_v(&mut d1s, &r.dbinormal);
            }
            None => ok1.push(0),
        }
        if do_d2 {
            match law.d2(t).unwrap() {
                Some(r) => {
                    ok2.push(1);
                    push_v(&mut d2s, &r.tangent);
                    push_v(&mut d2s, &r.dtangent);
                    push_v(&mut d2s, &r.d2tangent);
                    push_v(&mut d2s, &r.normal);
                    push_v(&mut d2s, &r.dnormal);
                    push_v(&mut d2s, &r.d2normal);
                    push_v(&mut d2s, &r.binormal);
                    push_v(&mut d2s, &r.dbinormal);
                    push_v(&mut d2s, &r.d2binormal);
                }
                None => ok2.push(0),
            }
        }
    }
    assert_eq!(ok0, iv(&c["ok0"]), "{label} ok0");
    agr.check_all(&format!("{label}_d0"), &d0s, &fv(&c["d0"]));
    assert_eq!(ok1, iv(&c["ok1"]), "{label} ok1");
    agr.check_all(&format!("{label}_d1"), &d1s, &fv(&c["d1"]));
    if do_d2 {
        assert_eq!(ok2, iv(&c["ok2"]), "{label} ok2");
        agr.check_all(&format!("{label}_d2"), &d2s, &fv(&c["d2"]));
    }
}

fn check_avg(agr: &mut Agreement, label: &str, law: &mut dyn TrihedronLaw, c: &Value) {
    let avg = law.get_average_law().unwrap();
    let mut got = Vec::new();
    push_v(&mut got, &avg.tangent);
    push_v(&mut got, &avg.normal);
    push_v(&mut got, &avg.binormal);
    let mut exp = fv(&c["at"]);
    exp.extend(fv(&c["an"]));
    exp.extend(fv(&c["ab"]));
    agr.check_all(&format!("{label}_avg"), &got, &exp);
}

#[test]
fn trihedron_golden() {
    let mut agr = Agreement::default();
    let mut errs = 0usize;

    for c in golden("geomfill_trihedron") {
        let op = c["op"].as_str().unwrap();
        match op {
            "fixed" => {
                let res = Fixed::new(&vec3(&c["T"]), &vec3(&c["N"]));
                match (res, c.get("e")) {
                    (Err(_), Some(_)) => errs += 1,
                    (Ok(mut law), None) => {
                        check_tri(&mut agr, "fixed", &mut law, &c, true);
                        check_avg(&mut agr, "fixed", &mut law, &c);
                    }
                    other => panic!("fixed mismatch: {other:?}"),
                }
            }
            "fixed_err" => {
                assert!(Fixed::new(&Vec3::new(1.0, 0.0, 0.0), &Vec3::new(1.0, 0.001, 0.0)).is_err());
                errs += 1;
            }
            "frenet_line" => {
                let lin = Line::new(Ax1::new(Pnt::new(1.0, 2.0, 3.0), Dir::new(1.0, 1.0, 0.5).unwrap()));
                let hc: HCurve = Arc::new(Curve::Line(lin));
                let ac = GeomAdaptorCurve::with_bounds(&hc, 0.0, 5.0).unwrap();
                let mut law = Frenet::new();
                law.set_curve(&ac).unwrap();
                check_tri(&mut agr, "frenet_line", &mut law, &c, true);
                check_avg(&mut agr, "frenet_line", &mut law, &c);
            }
            "frenet_circ" => {
                let ax = Ax2::from_pnt_dir(pnt(&c["loc"]), dir(&c["dir"]));
                let circ = Circle::new(ax, f(&c["rad"])).unwrap();
                let hc: HCurve = Arc::new(Curve::Circle(circ));
                let ac = GeomAdaptorCurve::with_bounds(&hc, 0.0, 2.0 * std::f64::consts::PI).unwrap();
                let mut law = Frenet::new();
                law.set_curve(&ac).unwrap();
                check_tri(&mut agr, "frenet_circ", &mut law, &c, true);
            }
            "frenet_bs" => {
                let ac = bs_adaptor(&c["bs"]);
                let mut law = Frenet::new();
                law.set_curve(&ac).unwrap();
                check_tri(&mut agr, "frenet_bs", &mut law, &c, true);
                assert_eq!(law.nb_intervals(Shape::C0).unwrap(), c["nbi0"].as_i64().unwrap() as i32);
                assert_eq!(law.nb_intervals(Shape::C1).unwrap(), c["nbi1"].as_i64().unwrap() as i32);
                check_avg(&mut agr, "frenet_bs", &mut law, &c);
            }
            "const_bn" => {
                let ac = bs_adaptor(&c["bs"]);
                let mut law = ConstantBiNormal::new(&dir(&c["bn"]));
                law.set_curve(&ac).unwrap();
                check_tri(&mut agr, "const_bn", &mut law, &c, true);
            }
            "draft" => {
                let ac = bs_adaptor(&c["bs"]);
                let mut law = DraftTrihedron::new(&vec3(&c["bn"]), f(&c["ang"])).unwrap();
                law.set_curve(&ac).unwrap();
                check_tri(&mut agr, "draft", &mut law, &c, true);
                check_avg(&mut agr, "draft", &mut law, &c);
            }
            "discrete" => {
                let ac = bs_adaptor(&c["bs"]);
                let mut law = DiscreteTrihedron::new();
                law.set_curve(&ac).unwrap();
                check_tri(&mut agr, "discrete", &mut law, &c, true);
            }
            "corr_frenet" => {
                let ac = bs_adaptor(&c["bs"]);
                let feval = c["feval"].as_i64().unwrap() != 0;
                let mut law = CorrectedFrenet::new(feval);
                let isf = law.set_curve(&ac).unwrap();
                assert_eq!(isf, c["isf"].as_i64().unwrap() != 0, "corr_frenet isf");
                check_tri(&mut agr, "corr_frenet", &mut law, &c, true);
                assert_eq!(law.evaluate_best_mode().unwrap() as i32, c["best"].as_i64().unwrap() as i32);
            }
            "darboux" => {
                let is_sph = c["sph"].as_i64().unwrap() != 0;
                let rad = f(&c["rad"]);
                let ax3 = Ax3::from_ax2(&Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()));
                let hs: HSurface = if is_sph {
                    Arc::new(Surface::Sphere(SphericalSurface::new(ax3, rad).unwrap()))
                } else {
                    Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, rad).unwrap()))
                };
                let c2d = Line2d::new(Ax2d::new(Pnt2d::new(0.2, 0.3), Dir2d::new(1.0, if is_sph { 0.2 } else { 0.7 }).unwrap()));
                let hc2: HCurve2d = Arc::new(Curve2d::Line(c2d));
                let gas = GeomAdaptorSurface::new(&hs).unwrap();
                let gac2 = Geom2dAdaptorCurve::with_bounds(&hc2, 0.0, 2.0).unwrap();
                let law = Darboux::new(gac2, gas);
                let ts = fv(&c["ts"]);
                let mut d0s = Vec::new();
                let mut d1s = Vec::new();
                let mut d2s = Vec::new();
                for t in ts {
                    let r0 = law.d0(t).unwrap();
                    push_v(&mut d0s, &r0.tangent); push_v(&mut d0s, &r0.normal); push_v(&mut d0s, &r0.binormal);
                    let r1 = law.d1(t).unwrap();
                    push_v(&mut d1s, &r1.tangent); push_v(&mut d1s, &r1.dtangent);
                    push_v(&mut d1s, &r1.normal); push_v(&mut d1s, &r1.dnormal);
                    push_v(&mut d1s, &r1.binormal); push_v(&mut d1s, &r1.dbinormal);
                    let r2 = law.d2(t).unwrap();
                    push_v(&mut d2s, &r2.tangent); push_v(&mut d2s, &r2.dtangent); push_v(&mut d2s, &r2.d2tangent);
                    push_v(&mut d2s, &r2.normal); push_v(&mut d2s, &r2.dnormal); push_v(&mut d2s, &r2.d2normal);
                    push_v(&mut d2s, &r2.binormal); push_v(&mut d2s, &r2.dbinormal); push_v(&mut d2s, &r2.d2binormal);
                }
                agr.check_all("darboux_d0", &d0s, &fv(&c["d0"]));
                agr.check_all("darboux_d1", &d1s, &fv(&c["d1"]));
                agr.check_all("darboux_d2", &d2s, &fv(&c["d2"]));
            }
            "guide_ac" => {
                let ap = bs_adaptor(&c["path"]);
                let ag = bs_adaptor(&c["guide"]);
                let mut law = GuideTrihedronAC::new(&ag).unwrap();
                law.set_curve(&ap).unwrap();
                check_tri(&mut agr, "guide_ac", &mut law, &c, true);
            }
            "guide_plan" => {
                let ap = bs_adaptor(&c["path"]);
                let ag = bs_adaptor(&c["guide"]);
                let mut law = GuideTrihedronPlan::new(&ag);
                law.set_curve(&ap).unwrap();
                check_tri(&mut agr, "guide_plan", &mut law, &c, true);
            }
            other => panic!("unknown op {other}"),
        }
    }
    println!("trihedron_golden: errors agreed = {errs}");
    agr.assert_within("trihedron_golden", 0);
}
