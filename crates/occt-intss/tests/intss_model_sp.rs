//! IntPatch_SpecialPoints against OCCT 8.0.2 (goldens/intss_model_sp.json written by oracle/intss_model_sp.cpp).

mod common;

use common::*;
use occt_gp::{Ax3, Cone, Pnt, Vec3, XYZ};
use occt_intss::intpatch::point::Point;
use occt_intss::intpatch::special_points::*;
use occt_intss::intsurf::PntOn2S;
use occt_math::Vector;
use occt_testkit::{f, fs, golden, Agreement};

fn p2s(v: &[f64]) -> PntOn2S {
    let mut p = PntOn2S::new();
    p.set_value(&Pnt::new(v[0], v[1], v[2]), v[3], v[4], v[5], v[6]);
    p
}
fn p2s_out(p: &PntOn2S) -> Vec<f64> {
    let q = p.value();
    let (a, b, c, d) = p.parameters();
    vec![q.x(), q.y(), q.z(), a, b, c, d]
}
fn vec3(v: &[f64]) -> Vec3 {
    Vec3::new(v[0], v[1], v[2])
}
fn vec_of(v: &[f64]) -> Vector {
    let mut x = Vector::new(1, v.len() as i32);
    for (k, a) in v.iter().enumerate() {
        x[k as i32 + 1] = *a;
    }
    x
}

#[test]
fn model_special_points() {
    let mut agr = Agreement::default();
    let mut n = std::collections::BTreeMap::<String, (u32, u32, u32)>::new();
    for c in golden("intss_model_sp") {
        let op = c["op"].as_str().unwrap().to_string();
        let inp = &c["in"];
        let o = &c["out"];
        let id = c["id"].clone();
        let mut ok_n = 0;
        let mut err_n = 0;
        // Ok(Some(point)) / Ok(None) / Err against {"ok":1,"pt"} / {"ok":0} / {"e":1}.
        let mut cmp_opt = |r: occt_intss::Result<Option<PntOn2S>>, agr: &mut Agreement| match (r, o.get("e")) {
            (Err(_), Some(_)) => err_n += 1,
            (Ok(Some(p)), None) => {
                assert!(bo(&o["ok"]), "case {id}: port found a point, OCCT did not");
                agr.check_all(&op, &p2s_out(&p), &fs(&o["pt"]));
                ok_n += 1;
            }
            (Ok(None), None) => assert!(!bo(&o["ok"]), "case {id}: OCCT found a point, the port did not"),
            (r, e) => panic!("case {id}: {:?} vs {e:?}", r.err()),
        };
        match op.as_str() {
            "adjust" => {
                let per = fs(&inp["per"]);
                let mut np = p2s(&fs(&inp["np"]));
                adjust_point_and_vertex(&p2s(&fs(&inp["ref"])), &[per[0], per[1], per[2], per[3]], &mut np, None);
                agr.check_all("adjust", &p2s_out(&np), &fs(o));
                ok_n += 1;
            }
            "tancone" => {
                let nn = fs(&inp["n"]);
                let mut res = [XYZ::default(); 2];
                let nb = get_tangent_to_int_line_for_cone(f(&inp["ang"]), &XYZ::new(nn[0], nn[1], nn[2]), &mut res);
                assert_eq!(nb as i64, i(&o["nb"]), "case {id}");
                let got: Vec<f64> = res.iter().take(nb as usize).flat_map(|x| [x.x(), x.y(), x.z()]).collect();
                agr.check_all("tancone", &got, &fs(&o["r"]));
                ok_n += 1;
            }
            "psph" | "pcone" => {
                let iso = p2s(&fs(&inp["iso"]));
                let (du, dv) = (vec3(&fs(&inp["du"])), vec3(&fs(&inp["dv"])));
                let (u, is_iso) = if op == "psph" {
                    process_sphere(&iso, &du, &dv, bo(&inp["rev"]), f(&inp["vq"]))
                } else {
                    let co = Cone::new(Ax3::default(), f(&inp["ang"]), f(&inp["r"])).unwrap();
                    process_cone(&iso, &du, &dv, &co, bo(&inp["rev"]), f(&inp["uq"]))
                };
                assert_eq!(is_iso, bo(&o["iso"]), "case {id}");
                agr.check(|| format!("case {id} u"), u, f(&o["u"]));
                ok_n += 1;
            }
            "cross" => {
                let (q, p) = (surface(&inp["q"]), surface(&inp["p"]));
                cmp_opt(add_cross_uv_iso_point(&q, &p, &p2s(&fs(&inp["ref"])), f(&inp["tol"]), bo(&inp["rev"])), &mut agr);
            }
            "uviso" => {
                let (q, p) = (surface(&inp["q"]), surface(&inp["p"]));
                let t = f(&inp["tol"]);
                let r = add_point_on_u_or_v_iso(
                    &q,
                    &p,
                    &p2s(&fs(&inp["ref"])),
                    bo(&inp["u"]),
                    f(&inp["iso"]),
                    &vec_of(&[t, t, t]),
                    &vec_of(&fs(&inp["x0"])),
                    &vec_of(&fs(&inp["lo"])),
                    &vec_of(&fs(&inp["hi"])),
                    bo(&inp["rev"]),
                );
                cmp_opt(r, &mut agr);
            }
            "pole" => {
                let (q, p) = (surface(&inp["q"]), surface(&inp["p"]));
                let prm = fs(&inp["prm"]);
                let mut v = Point::new();
                v.set_value_tol(&pnt(&fs(&inp["vp"])), f(&inp["tol"]), false);
                v.set_parameters(prm[0], prm[1], prm[2], prm[3]);
                let r = add_singular_pole(&q, &p, &p2s(&fs(&inp["iso"])), &mut v, bo(&inp["rev"]), bo(&inp["check"]));
                let failed = r.is_err();
                cmp_opt(r, &mut agr);
                if !failed {
                    agr.check_all("pole vertex", &p2s_out(v.pnt_on_2s()), &fs(&o["v"]));
                }
            }
            "cont" => {
                let (q, p) = (surface(&inp["q"]), surface(&inp["p"]));
                let ty = [SpecPntType::None, SpecPntType::SeamU, SpecPntType::SeamV, SpecPntType::SeamUV, SpecPntType::PoleSeamU, SpecPntType::Pole]
                    [i(&inp["type"]) as usize];
                let mut np = p2s(&fs(&inp["np"]));
                let r = continue_after_special_point(&q, &p, &p2s(&fs(&inp["ref"])), ty, f(&inp["tol2d"]), &mut np, bo(&inp["rev"]));
                match (r, o.get("e")) {
                    (Err(_), Some(_)) => err_n += 1,
                    (Ok(ok), None) => {
                        assert_eq!(ok, bo(&o["ok"]), "case {id}");
                        agr.check_all("cont", &p2s_out(&np), &fs(&o["pt"]));
                        ok_n += 1;
                    }
                    (r, e) => panic!("case {id}: {:?} vs {e:?}", r.err()),
                }
            }
            other => panic!("op {other}"),
        }
        let e = n.entry(op).or_default();
        e.0 += 1;
        e.1 += ok_n;
        e.2 += err_n;
    }
    for (k, (cases, ok, errs)) in &n {
        eprintln!("{k}: {cases} cases, {ok} with a result, {errs} throws agreed");
    }
    agr.assert_within("special points", 0);
}
