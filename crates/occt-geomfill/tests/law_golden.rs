use occt_geom::{Circle, GeomAdaptorCurve, HCurve, Curve, Shape};
use occt_geomfill::law::*;
use occt_gp::{Ax2, Dir, Pnt, Pnt2d};
use occt_testkit::{f, golden, Agreement};
use serde_json::Value;
use std::sync::Arc;

fn fv(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(f).collect()
}

fn iv(v: &Value) -> Vec<i32> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap() as i32).collect()
}

fn build_law_bs(v: &Value) -> LawBSpline {
    let deg = v["deg"].as_i64().unwrap() as i32;
    let per = v["per"].as_i64().unwrap() != 0;
    let rat = v["rat"].as_i64().unwrap() != 0;
    let p = fv(&v["p"]);
    let w = fv(&v["w"]);
    let k = fv(&v["k"]);
    let m = iv(&v["m"]);
    if rat {
        LawBSpline::new_rational(&p, &w, &k, &m, deg, per).unwrap()
    } else {
        LawBSpline::new(&p, &k, &m, deg, per).unwrap()
    }
}

fn cmp_law_bs(agr: &mut Agreement, label: &str, got: &LawBSpline, exp: &Value) {
    assert_eq!(got.degree(), exp["deg"].as_i64().unwrap() as i32, "{label} deg");
    assert_eq!(got.is_periodic(), exp["per"].as_i64().unwrap() != 0, "{label} per");
    assert_eq!(got.is_rational(), exp["rat"].as_i64().unwrap() != 0, "{label} rat");
    assert_eq!(got.continuity().as_i32(), exp["cont"].as_i64().unwrap() as i32, "{label} cont");
    assert_eq!(got.multiplicities(), iv(&exp["m"]).as_slice(), "{label} mults");
    agr.check_all(&format!("{label}_p"), got.poles(), &fv(&exp["p"]));
    agr.check_all(&format!("{label}_w"), &got.weights(), &fv(&exp["w"]));
    agr.check_all(&format!("{label}_k"), got.knots(), &fv(&exp["k"]));
}

fn check_eval_law_fn(agr: &mut Agreement, label: &str, fn_obj: &mut dyn LawFunction, c: &Value) {
    let (f0, f1) = fn_obj.bounds().unwrap();
    agr.check(|| format!("{label}_f0"), f0, f(&c["f0"]));
    agr.check(|| format!("{label}_f1"), f1, f(&c["f1"]));
    let xs = fv(&c["xs"]);
    let mut vals = Vec::new();
    let mut d1s = Vec::new();
    let mut d2s = Vec::new();
    for x in xs {
        vals.push(fn_obj.value(x).unwrap());
        let (p, d) = fn_obj.d1(x).unwrap();
        d1s.push(p);
        d1s.push(d);
        let (p, d, dd) = fn_obj.d2(x).unwrap();
        d2s.push(p);
        d2s.push(d);
        d2s.push(dd);
    }
    agr.check_all(&format!("{label}_v"), &vals, &fv(&c["v"]));
    agr.check_all(&format!("{label}_d1"), &d1s, &fv(&c["d1"]));
    agr.check_all(&format!("{label}_d2"), &d2s, &fv(&c["d2"]));
}

#[test]
fn law_golden() {
    let mut agr = Agreement::default();
    let mut errs = 0usize;

    for c in golden("geomfill_law") {
        let op = c["op"].as_str().unwrap();
        match op {
            "const" => {
                let mut lc = LawConstant::with_values(f(&c["rad"]), f(&c["p0"]), f(&c["p1"]));
                check_eval_law_fn(&mut agr, "const", &mut lc, &c);
                assert_eq!(lc.continuity().unwrap().as_i32(), c["cont"].as_i64().unwrap() as i32);
                assert_eq!(lc.nb_intervals(Shape::CN).unwrap(), c["nbi"].as_i64().unwrap() as i32);
                let mut iv_out = vec![0.0; 2];
                lc.intervals(&mut iv_out, Shape::CN).unwrap();
                agr.check_all("const_iv", &iv_out, &fv(&c["iv"]));
                let mut tr = lc.trim(f(&c["t0"]), f(&c["t1"]), 1e-6).unwrap();
                let (tf, tl) = tr.bounds().unwrap();
                agr.check(|| "const_tf".into(), tf, f(&c["tf"]));
                agr.check(|| "const_tl".into(), tl, f(&c["tl"]));
                agr.check(|| "const_tv".into(), tr.value(0.5 * (f(&c["t0"]) + f(&c["t1"]))).unwrap(), f(&c["tv"]));
            }
            "linear" => {
                let mut ll = LawLinear::with_values(f(&c["p0"]), f(&c["v0"]), f(&c["p1"]), f(&c["v1"]));
                check_eval_law_fn(&mut agr, "linear", &mut ll, &c);
                let mut tr = ll.trim(f(&c["t0"]), f(&c["t1"]), 1e-6).unwrap();
                let (tf, tl) = tr.bounds().unwrap();
                agr.check(|| "linear_tf".into(), tf, f(&c["tf"]));
                agr.check(|| "linear_tl".into(), tl, f(&c["tl"]));
                agr.check(|| "linear_tv".into(), tr.value(0.5 * (f(&c["t0"]) + f(&c["t1"]))).unwrap(), f(&c["tv"]));
            }
            "law_s" => {
                let slopes = c["slopes"].as_i64().unwrap() != 0;
                let mut ls = if slopes {
                    LawS::build_with_slopes(f(&c["p0"]), f(&c["v0"]), f(&c["dv0"]), f(&c["p1"]), f(&c["v1"]), f(&c["dv1"])).unwrap()
                } else {
                    LawS::build(f(&c["p0"]), f(&c["v0"]), f(&c["p1"]), f(&c["v1"])).unwrap()
                };
                check_eval_law_fn(&mut agr, "law_s", &mut ls, &c);
                cmp_law_bs(&mut agr, "law_s", ls.curve().unwrap(), &c["bs"]);
            }
            "bs_eval" => {
                let b = build_law_bs(&c["in"]);
                let xs = fv(&c["xs"]);
                let mut v0 = Vec::new();
                let mut v1 = Vec::new();
                let mut v2 = Vec::new();
                let mut v3 = Vec::new();
                let mut dn2 = Vec::new();
                for x in xs {
                    v0.push(b.d0(x));
                    let (p, d1) = b.d1(x);
                    v1.push(p); v1.push(d1);
                    let (p, d1, d2) = b.d2(x);
                    v2.push(p); v2.push(d1); v2.push(d2);
                    let (p, d1, d2, d3) = b.d3(x);
                    v3.push(p); v3.push(d1); v3.push(d2); v3.push(d3);
                    dn2.push(b.dn(x, 2));
                }
                agr.check_all("bs_v0", &v0, &fv(&c["v0"]));
                agr.check_all("bs_v1", &v1, &fv(&c["v1"]));
                agr.check_all("bs_v2", &v2, &fv(&c["v2"]));
                agr.check_all("bs_v3", &v3, &fv(&c["v3"]));
                agr.check_all("bs_dn2", &dn2, &fv(&c["dn2"]));
                agr.check(|| "bs_sp".into(), b.start_point(), f(&c["sp"]));
                agr.check(|| "bs_ep".into(), b.end_point(), f(&c["ep"]));
                assert_eq!(b.is_closed(), c["closed"].as_i64().unwrap() != 0);
                assert_eq!(b.knot_distribution() as i32, c["kdist"].as_i64().unwrap() as i32);
                assert_eq!(b.first_u_knot_index(), c["fk"].as_i64().unwrap() as i32);
                assert_eq!(b.last_u_knot_index(), c["lk"].as_i64().unwrap() as i32);
                agr.check(|| "bs_res".into(), b.resolution(1e-3), f(&c["res"]));
                let (li1, li2) = b.locate_u(0.5 * (b.first_parameter() + b.last_parameter()), 1e-7, false);
                assert_eq!(li1, c["li1"].as_i64().unwrap() as i32);
                assert_eq!(li2, c["li2"].as_i64().unwrap() as i32);
                let sp1 = LawBSplineKnotSplitting::new(&b, 1).unwrap();
                let sp2 = LawBSplineKnotSplitting::new(&b, 2).unwrap();
                assert_eq!(sp1.splitting(), iv(&c["sp1"]).as_slice());
                assert_eq!(sp2.splitting(), iv(&c["sp2"]).as_slice());
            }
            "bs_mut" => {
                let mut b = build_law_bs(&c["in"]);
                let kind = c["kind"].as_i64().unwrap();
                let res = match kind {
                    0 => b.increase_degree(c["arg"].as_i64().unwrap() as i32),
                    1 => b.insert_knot(f(&c["u"]), 1, 1e-9, true),
                    2 => { b.reverse(); Ok(()) }
                    3 => b.segment(f(&c["u1"]), f(&c["u2"])),
                    4 => { b.set_not_periodic(); Ok(()) }
                    _ => unreachable!(),
                };
                match (res, c.get("e")) {
                    (Err(_), Some(_)) => errs += 1,
                    (Ok(()), None) => cmp_law_bs(&mut agr, "bs_mut", &b, &c["out"]),
                    other => panic!("bs_mut error mismatch: {other:?} on {c}"),
                }
            }
            "bs_err" => {
                let case = c["case"].as_i64().unwrap();
                let r = match case {
                    0 => LawBSpline::new(&[0.0, 1.0], &[0.0, 1.0], &[2, 2], 0, false).map(|_| ()),
                    1 => LawBSpline::new_rational(&[0.0, 1.0], &[0.0, 1.0], &[0.0, 1.0], &[2, 2], 1, false).map(|_| ()),
                    2 => LawBSpline::new(&[0.0, 1.0, 2.0], &[1.0, 1.0], &[3, 3], 2, false).map(|_| ()),
                    3 => {
                        let b = LawBSpline::new(&[0.0, 1.0], &[0.0, 1.0], &[2, 2], 1, false).unwrap();
                        LawBSplineKnotSplitting::new(&b, -1).map(|_| ())
                    }
                    _ => unreachable!(),
                };
                assert!(r.is_err() && c.get("e").is_some(), "bs_err mismatch {case}");
                errs += 1;
            }
            "bspfunc" => {
                let b = build_law_bs(&c["bs"]);
                let mut bf = LawBSpFunc::from_bspline(b, f(&c["t0"]), f(&c["t1"]));
                check_eval_law_fn(&mut agr, "bspfunc", &mut bf, &c);
                for (sh, key) in [(Shape::C1, "iv1"), (Shape::C2, "iv2"), (Shape::CN, "ivn")] {
                    let n = bf.nb_intervals(sh).unwrap();
                    let exp = fv(&c[key]);
                    assert_eq!(n as usize + 1, exp.len(), "bspfunc {key} len");
                    let mut got = vec![0.0; exp.len()];
                    bf.intervals(&mut got, sh).unwrap();
                    agr.check_all(&format!("bspfunc_{key}"), &got, &exp);
                }
            }
            "bspfunc_err" => {
                let c0 = LawBSpline::new(&[0.0, 1.0, 2.0, 1.0, 0.0], &[0.0, 0.5, 1.0], &[3, 2, 3], 2, false).unwrap();
                let bf = LawBSpFunc::from_bspline(c0, 0.0, 1.0);
                assert!(bf.nb_intervals(Shape::G1).is_err() && c.get("e").is_some());
                errs += 1;
            }
            "interp" => {
                let per = c["per"].as_i64().unwrap() != 0;
                let wp = c["wp"].as_i64().unwrap() != 0;
                let mode = c["mode"].as_i64().unwrap();
                let pts = fv(&c["pts"]);
                let res = (|| -> occt_geomfill::Result<_> {
                    let mut inter = if wp {
                        LawInterpolate::with_parameters(&pts, &fv(&c["pars"]), per, 1e-6)?
                    } else {
                        LawInterpolate::new(&pts, per, 1e-6)
                    };
                    if mode == 1 {
                        inter.load_end_tangents(f(&c["t0"]), f(&c["t1"]));
                    } else if mode == 2 {
                        let tans = fv(&c["tans"]);
                        let fl: Vec<bool> = iv(&c["fl"]).into_iter().map(|x| x != 0).collect();
                        inter.load_tangents(&tans, &fl)?;
                    }
                    inter.perform()?;
                    Ok(inter)
                })();
                match (res, c.get("e")) {
                    (Err(_), Some(_)) => errs += 1,
                    (Ok(inter), None) => {
                        assert_eq!(inter.is_done(), c["done"].as_i64().unwrap() != 0);
                        if inter.is_done() {
                            cmp_law_bs(&mut agr, "interp", inter.curve().unwrap(), &c["bs"]);
                        }
                    }
                    other => panic!("interp error mismatch: {other:?} on {c}"),
                }
            }
            "law_interpol" => {
                let mode = c["mode"].as_i64().unwrap();
                let per = c["per"].as_i64().unwrap() != 0;
                let xs = fv(&c["x"]);
                let ys = fv(&c["y"]);
                let pts: Vec<Pnt2d> = xs.into_iter().zip(ys).map(|(x, y)| Pnt2d::new(x, y)).collect();
                let res = match mode {
                    0 => LawInterpol::build(&pts, per),
                    1 => LawInterpol::build_in_relative(&pts, f(&c["ud"]), f(&c["uf"]), per),
                    2 => LawInterpol::build_with_slopes(&pts, f(&c["dd"]), f(&c["df"]), per),
                    3 => LawInterpol::build_in_relative_with_slopes(&pts, f(&c["ud"]), f(&c["uf"]), f(&c["dd"]), f(&c["df"]), per),
                    _ => unreachable!(),
                };
                match (res, c.get("e")) {
                    (Err(_), Some(_)) => errs += 1,
                    (Ok(f), None) => cmp_law_bs(&mut agr, "law_interpol", f.curve().unwrap(), &c["bs"]),
                    other => panic!("law_interpol error mismatch: {other:?} on {c}"),
                }
            }
            "composite" => {
                let per = c["per"].as_i64().unwrap() != 0;
                let (a, b, cc, d) = (0.0, 1.2, 2.7, 4.0);
                let (v0, v1, v2) = (f(&c["v0"]), f(&c["v1"]), f(&c["v2"]));
                let mut comp = LawComposite::with_bounds(a, d, 1e-6);
                if per { comp.set_periodic(); }
                comp.laws_mut().push(LawFunc::Linear(LawLinear::with_values(a, v0, b, v1)));
                comp.laws_mut().push(LawFunc::Constant(LawConstant::with_values(v1, b, cc)));
                comp.laws_mut().push(LawFunc::BSpFunc(LawS::build(cc, v1, d, v2).unwrap()));
                let nbi = comp.nb_intervals(Shape::C1).unwrap();
                assert_eq!(nbi, c["nbi"].as_i64().unwrap() as i32);
                let mut iv_out = vec![0.0; (nbi + 1) as usize];
                comp.intervals(&mut iv_out, Shape::C1).unwrap();
                agr.check_all("composite_iv", &iv_out, &fv(&c["iv"]));
                check_eval_law_fn(&mut agr, "composite", &mut comp, &c);
            }
            "composite_err" => {
                let comp = LawComposite::new();
                assert!(comp.continuity().is_err() && c.get("e").is_some());
                errs += 1;
            }
            "mix_bnd" => {
                let mut ll = LawLinear::with_values(f(&c["p0"]), f(&c["v0"]), f(&c["p1"]), f(&c["v1"]));
                let mb = mix_bnd(&mut ll).unwrap();
                cmp_law_bs(&mut agr, "mix_bnd", mb.curve().unwrap(), &c["bs"]);
            }
            "mix_tgt" => {
                let pol = mix_tgt(3, &fv(&c["k"]), &iv(&c["m"]), c["nulr"].as_i64().unwrap() != 0, c["idx"].as_i64().unwrap() as i32).unwrap();
                agr.check_all("mix_tgt", &pol, &fv(&c["pol"]));
            }
            "scale" => {
                let (f0, l0) = (f(&c["f"]), f(&c["l"]));
                let hf = c["hf"].as_i64().unwrap() != 0;
                let hl = c["hl"].as_i64().unwrap() != 0;
                let (vf, vl) = (f(&c["vf"]), f(&c["vl"]));
                let bs1 = scale(f0, l0, hf, hl, vf, vl).unwrap();
                let bs2 = scale_cub(f0, l0, hf, hl, vf, vl).unwrap();
                cmp_law_bs(&mut agr, "scale", &bs1, &c["scale"]);
                cmp_law_bs(&mut agr, "scale_cub", &bs2, &c["scale_cub"]);
            }
            "reparam_circ" => {
                let circ = Circle::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()), f(&c["rad"])).unwrap();
                let hc: HCurve = Arc::new(Curve::Circle(circ));
                let ac = GeomAdaptorCurve::with_bounds(&hc, 0.0, 2.5).unwrap();
                let bs = reparametrize(
                    &ac,
                    f(&c["f"]),
                    f(&c["l"]),
                    c["hdf"].as_i64().unwrap() != 0,
                    c["hdl"].as_i64().unwrap() != 0,
                    f(&c["df"]),
                    f(&c["dl"]),
                    c["rev"].as_i64().unwrap() != 0,
                    c["nbp"].as_i64().unwrap() as usize,
                ).unwrap();
                cmp_law_bs(&mut agr, "reparam_circ", &bs, &c["bs"]);
            }
            other => panic!("unknown op {other}"),
        }
    }
    println!("law_golden: errors agreed = {errs}");
    agr.assert_within("law_golden", 0);
}
