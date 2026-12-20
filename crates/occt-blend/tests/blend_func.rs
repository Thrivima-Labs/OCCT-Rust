// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Differential tests for `Blend` and `BlendFunc` against `goldens/blend_func.json`.

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use occt_blend::blend::{BlendAppFunction, BlendFuncInv, BlendFunction, BlendPoint};
use occt_blend::blend_func::{
    compute_d_normal, compute_normal, get_minimal_weights, get_shape, BlendFuncCSCircular,
    BlendFuncCSConstRad, BlendFuncChAsym, BlendFuncChAsymInv, BlendFuncChamfInv, BlendFuncChamfer,
    BlendFuncConstRad, BlendFuncConstRadInv, BlendFuncConstThroat, BlendFuncConstThroatInv,
    BlendFuncConstThroatWithPenetration, BlendFuncConstThroatWithPenetrationInv, BlendFuncCorde,
    BlendFuncEvolRad, BlendFuncEvolRadInv, BlendFuncRuled, BlendFuncRuledInv, BlendFuncTensor,
    SectionShape,
};
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_convert::ParameterisationType;
use occt_geom::geom2d::{Curve2d, Line2d};
use occt_geom::{
    Circle, Curve, CylindricalSurface, Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface,
    Line, Plane, SphericalSurface, Surface,
};
use occt_geomfill::law::{LawConstant, LawFunc, LawLinear};
use occt_gp::{gp, Ax2, Ax3, Dir2d, Lin2d, Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Matrix, Vector};
use occt_testkit::{fs, golden, Agreement};
use serde_json::Value;

fn vec_from(vals: &[f64]) -> Vector {
    let mut v = Vector::new(1, vals.len() as i32);
    for (i, &x) in vals.iter().enumerate() {
        *v.value_mut(i as i32 + 1) = x;
    }
    v
}
fn vec_to_vec(v: &Vector) -> Vec<f64> {
    (v.lower()..=v.upper()).map(|i| v.value(i)).collect()
}
fn mat_to_vec(m: &Matrix) -> Vec<f64> {
    let mut out = Vec::new();
    for i in m.lower_row()..=m.upper_row() {
        for j in m.lower_col()..=m.upper_col() {
            out.push(m.value(i, j));
        }
    }
    out
}

fn plane_adaptor(p: Pnt, z: occt_gp::Dir, x: occt_gp::Dir) -> SurfaceAdaptor {
    let ax = Ax3::new(p, z, x).unwrap();
    let s = Arc::new(Surface::Plane(Plane::new(ax)));
    SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s).unwrap())
}

fn cyl_adaptor(p: Pnt, z: occt_gp::Dir, x: occt_gp::Dir, r: f64) -> SurfaceAdaptor {
    let ax = Ax3::new(p, z, x).unwrap();
    let s = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax, r).unwrap()));
    SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s).unwrap())
}

fn sph_adaptor(r: f64) -> SurfaceAdaptor {
    let s = Arc::new(Surface::Sphere(SphericalSurface::new(Ax3::default(), r).unwrap()));
    SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s).unwrap())
}

fn lin_adaptor(p: Pnt, d: occt_gp::Dir) -> CurveAdaptor {
    let c = Arc::new(Curve::Line(Line::from_pnt_dir(p, d)));
    CurveAdaptor::Geom(GeomAdaptorCurve::new(&c).unwrap())
}

fn circ_adaptor(p: Pnt, z: occt_gp::Dir, x: occt_gp::Dir, r: f64) -> CurveAdaptor {
    let ax = Ax2::new(p, z, x).unwrap();
    let c = Arc::new(Curve::Circle(Circle::new(ax, r).unwrap()));
    CurveAdaptor::Geom(GeomAdaptorCurve::new(&c).unwrap())
}

fn line2d_adaptor(p: Pnt2d, d: Dir2d) -> Curve2dAdaptor {
    let c = Arc::new(Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(p, d))));
    Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(&c).unwrap())
}

#[allow(clippy::too_many_arguments)]
fn check_func(
    ag: &mut Agreement,
    c: &Value,
    fn_obj: &mut dyn BlendFunction,
    t: f64,
    x: &Vector,
    tol: f64,
    do_sec: bool,
    do_sec_d2: bool,
) {
    let name = c["name"].as_str().unwrap();
    fn_obj.set_param(t);
    let mut fval = Vector::new(1, 4);
    let mut dval = Matrix::new(1, 4, 1, 4);
    let vok = fn_obj.value(x, &mut fval);
    let dok = fn_obj.derivatives(x, &mut dval);
    let mut f2 = Vector::new(1, 4);
    let mut d2 = Matrix::new(1, 4, 1, 4);
    let valsok = fn_obj.values(x, &mut f2, &mut d2);
    let issol = fn_obj.is_solution(x, tol);

    assert_eq!(vok, c["vok"].as_bool().unwrap(), "{name}: vok");
    assert_eq!(dok, c["dok"].as_bool().unwrap(), "{name}: dok");
    assert_eq!(valsok, c["valsok"].as_bool().unwrap(), "{name}: valsok");
    assert_eq!(issol, c["issol"].as_bool().unwrap(), "{name}: issol");

    ag.check_all(&format!("{name}.f"), &vec_to_vec(&fval), &fs(&c["f"]));
    ag.check_all(&format!("{name}.d"), &mat_to_vec(&dval), &fs(&c["d"]));
    ag.check_all(&format!("{name}.f2"), &vec_to_vec(&f2), &fs(&c["f2"]));
    ag.check_all(&format!("{name}.d2"), &mat_to_vec(&d2), &fs(&c["d2"]));

    let (np, nk, deg, nc) = fn_obj.get_shape();
    let exp_shape: Vec<i64> = c["shape"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap()).collect();
    assert_eq!([np as i64, nk as i64, deg as i64, nc as i64], exp_shape.as_slice(), "{name}: shape");

    let mut knots = vec![0.0; nk as usize];
    let mut mults = vec![0i32; nk as usize];
    fn_obj.knots(&mut knots);
    fn_obj.mults(&mut mults);
    ag.check_all(&format!("{name}.knots"), &knots, &fs(&c["knots"]));
    let mf: Vec<f64> = mults.iter().map(|&m| m as f64).collect();
    ag.check_all(&format!("{name}.mults"), &mf, &fs(&c["mults"]));

    let mut mw = vec![0.0; np as usize];
    fn_obj.get_minimal_weight(&mut mw);
    ag.check_all(&format!("{name}.minw"), &mw, &fs(&c["minw"]));

    if issol {
        let p1 = *fn_obj.point_on_s1();
        let p2 = *fn_obj.point_on_s2();
        ag.check_all(&format!("{name}.p1"), &[p1.x(), p1.y(), p1.z()], &fs(&c["p1"]));
        ag.check_all(&format!("{name}.p2"), &[p2.x(), p2.y(), p2.z()], &fs(&c["p2"]));
        let istgt = fn_obj.is_tangency_point();
        assert_eq!(istgt, c["istgt"].as_bool().unwrap(), "{name}: istgt");
        let bp = if istgt {
            BlendPoint::new_ss(p1, p2, t, x.value(1), x.value(2), x.value(3), x.value(4))
        } else {
            let tg1 = *fn_obj.tangent_on_s1().unwrap();
            let tg2 = *fn_obj.tangent_on_s2().unwrap();
            let tg2d1 = *fn_obj.tangent_2d_on_s1().unwrap();
            let tg2d2 = *fn_obj.tangent_2d_on_s2().unwrap();
            ag.check_all(&format!("{name}.tg1"), &[tg1.x(), tg1.y(), tg1.z()], &fs(&c["tg1"]));
            ag.check_all(&format!("{name}.tg2"), &[tg2.x(), tg2.y(), tg2.z()], &fs(&c["tg2"]));
            ag.check_all(&format!("{name}.tg2d1"), &[tg2d1.x(), tg2d1.y()], &fs(&c["tg2d1"]));
            ag.check_all(&format!("{name}.tg2d2"), &[tg2d2.x(), tg2d2.y()], &fs(&c["tg2d2"]));
            BlendPoint::new_ss_with_tg(
                p1, p2, t, x.value(1), x.value(2), x.value(3), x.value(4), tg1, tg2, tg2d1, tg2d2,
            )
        };
        if do_sec && c.get("sec0_poles").is_some() {
            let mut poles = vec![Pnt::default(); np as usize];
            let mut p2d = vec![Pnt2d::default(); 2];
            let mut w = vec![0.0; np as usize];
            fn_obj.section_d0(&bp, &mut poles, &mut p2d, &mut w);
            let pv: Vec<f64> = poles.iter().flat_map(|p| [p.x(), p.y(), p.z()]).collect();
            let p2v: Vec<f64> = p2d.iter().flat_map(|p| [p.x(), p.y()]).collect();
            ag.check_all(&format!("{name}.sec0_poles"), &pv, &fs(&c["sec0_poles"]));
            ag.check_all(&format!("{name}.sec0_p2d"), &p2v, &fs(&c["sec0_p2d"]));
            ag.check_all(&format!("{name}.sec0_w"), &w, &fs(&c["sec0_w"]));

            let mut dpoles = vec![Vec3::default(); np as usize];
            let mut dp2d = vec![Vec2d::default(); 2];
            let mut dw = vec![0.0; np as usize];
            let sd1 = fn_obj.section_d1(&bp, &mut poles, &mut dpoles, &mut p2d, &mut dp2d, &mut w, &mut dw);
            assert_eq!(sd1, c["sec1_ok"].as_bool().unwrap(), "{name}: sec1_ok");
            if sd1 {
                let dpv: Vec<f64> = dpoles.iter().flat_map(|p| [p.x(), p.y(), p.z()]).collect();
                let dp2v: Vec<f64> = dp2d.iter().flat_map(|p| [p.x(), p.y()]).collect();
                ag.check_all(&format!("{name}.sec1_dpoles"), &dpv, &fs(&c["sec1_dpoles"]));
                ag.check_all(&format!("{name}.sec1_dp2d"), &dp2v, &fs(&c["sec1_dp2d"]));
                ag.check_all(&format!("{name}.sec1_dw"), &dw, &fs(&c["sec1_dw"]));
            }
            if do_sec_d2 && c.get("sec2_ok").is_some() {
                let mut d2poles = vec![Vec3::default(); np as usize];
                let mut d2p2d = vec![Vec2d::default(); 2];
                let mut d2w = vec![0.0; np as usize];
                let sd2 = fn_obj.section(
                    &bp,
                    &mut poles,
                    &mut dpoles,
                    &mut d2poles,
                    &mut p2d,
                    &mut dp2d,
                    &mut d2p2d,
                    &mut w,
                    &mut dw,
                    &mut d2w,
                );
                assert_eq!(sd2, c["sec2_ok"].as_bool().unwrap(), "{name}: sec2_ok");
                if sd2 {
                    let d2pv: Vec<f64> = d2poles.iter().flat_map(|p| [p.x(), p.y(), p.z()]).collect();
                    let d2p2v: Vec<f64> = d2p2d.iter().flat_map(|p| [p.x(), p.y()]).collect();
                    ag.check_all(&format!("{name}.sec2_d2poles"), &d2pv, &fs(&c["sec2_d2poles"]));
                    ag.check_all(&format!("{name}.sec2_d2p2d"), &d2p2v, &fs(&c["sec2_d2p2d"]));
                    ag.check_all(&format!("{name}.sec2_d2w"), &d2w, &fs(&c["sec2_d2w"]));
                }
            }
        }
    }
}

fn check_inv(ag: &mut Agreement, c: &Value, inv: &mut dyn BlendFuncInv, c2d: &Curve2dAdaptor, x: &Vector) {
    let name = c["name"].as_str().unwrap();
    inv.set_curve(true, c2d.clone());
    let mut fval = Vector::new(1, 4);
    let mut dval = Matrix::new(1, 4, 1, 4);
    let vok = inv.value(x, &mut fval);
    let dok = inv.derivatives(x, &mut dval);
    let mut f2 = Vector::new(1, 4);
    let mut d2 = Matrix::new(1, 4, 1, 4);
    let valsok = inv.values(x, &mut f2, &mut d2);
    assert_eq!(vok, c["vok"].as_bool().unwrap(), "{name}: vok");
    assert_eq!(dok, c["dok"].as_bool().unwrap(), "{name}: dok");
    assert_eq!(valsok, c["valsok"].as_bool().unwrap(), "{name}: valsok");
    ag.check_all(&format!("{name}.f"), &vec_to_vec(&fval), &fs(&c["f"]));
    ag.check_all(&format!("{name}.d"), &mat_to_vec(&dval), &fs(&c["d"]));
    ag.check_all(&format!("{name}.f2"), &vec_to_vec(&f2), &fs(&c["f2"]));
    ag.check_all(&format!("{name}.d2"), &mat_to_vec(&d2), &fs(&c["d2"]));
}

#[test]
fn differential_blend_func() {
    let cases = golden("blend_func");
    let find = |kind: &str, name: Option<&str>| -> &Value {
        cases
            .iter()
            .find(|c| {
                c["kind"].as_str() == Some(kind)
                    && match name {
                        Some(n) => c["name"].as_str() == Some(n),
                        None => true,
                    }
            })
            .unwrap_or_else(|| panic!("missing golden case kind={kind} name={name:?}"))
    };

    let mut ag = Agreement::default();

    // 1. Static shape/minw helpers
    let shapes = [
        SectionShape::Rational,
        SectionShape::QuasiAngular,
        SectionShape::Polynomial,
        SectionShape::Linear,
    ];
    let convs = [
        ParameterisationType::TgtThetaOver2,
        ParameterisationType::QuasiAngular,
        ParameterisationType::Polynomial,
    ];
    for c in cases.iter().filter(|c| c["kind"].as_str() == Some("shape")) {
        let si = c["si"].as_u64().unwrap() as usize;
        let ci = c["ci"].as_u64().unwrap() as usize;
        let (np, nk, deg, tc) = get_shape(shapes[si], FRAC_PI_2, convs[ci]);
        let exp: Vec<i64> = c["shape"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap()).collect();
        assert_eq!([np as i64, nk as i64, deg as i64], exp.as_slice(), "shape si={si} ci={ci}");
        let mut mw = vec![0.0; np as usize];
        get_minimal_weights(shapes[si], tc, 0.0, FRAC_PI_2, &mut mw);
        ag.check_all(&format!("shape_{si}_{ci}.minw"), &mw, &fs(&c["minw"]));
    }

    // Normal / DNormal
    {
        let c = find("normal", None);
        let sph = sph_adaptor(5.0);
        let p2d = Pnt2d::new(0.4, 0.3);
        let n = compute_normal(&sph, &p2d).unwrap();
        let (n2, dnu, dnv) = compute_d_normal(&sph, &p2d).unwrap();
        ag.check_all("normal.n", &[n.x(), n.y(), n.z()], &fs(&c["n"]));
        ag.check_all("normal.n2", &[n2.x(), n2.y(), n2.z()], &fs(&c["n2"]));
        ag.check_all("normal.dnu", &[dnu.x(), dnu.y(), dnu.z()], &fs(&c["dnu"]));
        ag.check_all("normal.dnv", &[dnv.x(), dnv.y(), dnv.z()], &fs(&c["dnv"]));
    }

    // 2. Tensor
    {
        let c = find("tensor", None);
        let mut t = BlendFuncTensor::new(2, 3, 4);
        t.init(0.0);
        for i in 1..=2 {
            for j in 1..=3 {
                for k in 1..=4 {
                    t.set_value(i, j, k, i as f64 * 100.0 + j as f64 * 10.0 + k as f64 * 0.5);
                }
            }
        }
        let r = vec_from(&[1.5, -0.25, 2.0, 0.75]);
        let mut prod = Matrix::new(1, 2, 1, 3);
        t.multiply(&r, &mut prod);
        ag.check_all("tensor.prod", &mat_to_vec(&prod), &fs(&c["prod"]));
    }

    let pl1 = plane_adaptor(Pnt::new(0.0, 0.0, 0.0), gp::DZ, gp::DX);
    let pl2 = plane_adaptor(Pnt::new(0.0, 0.0, 0.0), gp::DX, gp::DY);
    let cyl = cyl_adaptor(Pnt::new(0.0, 0.0, 0.0), gp::DZ, gp::DX, 5.0);
    let spine_lin = lin_adaptor(Pnt::new(0.0, 0.0, 0.0), gp::DY);
    let spine_circ = circ_adaptor(Pnt::new(0.0, 0.0, 0.0), gp::DZ, gp::DX, 5.0);
    let c2d = line2d_adaptor(Pnt2d::new(0.0, 0.0), Dir2d::new(1.0, 0.5).unwrap());

    // 3. Corde
    {
        let c = find("corde", None);
        let mut corde = BlendFuncCorde::new(pl1.clone(), spine_lin.clone());
        corde.set_dist(2.0);
        let _ = corde.set_param(1.5);
        let x = vec_from(&[2.0, 1.5]);
        let mut fval = Vector::new(1, 2);
        let mut dval = Matrix::new(1, 2, 1, 2);
        let vok = corde.value(&x, &mut fval);
        let dok = corde.derivatives(&x, &mut dval);
        let iss = corde.is_solution(&x, 1e-6);
        assert_eq!(vok, c["vok"].as_bool().unwrap());
        assert_eq!(dok, c["dok"].as_bool().unwrap());
        assert_eq!(iss, c["issol"].as_bool().unwrap());
        ag.check_all("corde.f", &vec_to_vec(&fval), &fs(&c["f"]));
        ag.check_all("corde.d", &mat_to_vec(&dval), &fs(&c["d"]));
        if iss {
            assert_eq!(corde.is_tangency_point(), c["istgt"].as_bool().unwrap());
            if !corde.is_tangency_point() {
                let tg = corde.tangent_on_s().unwrap();
                let tg2 = corde.tangent_2d_on_s().unwrap();
                ag.check_all("corde.tg", &[tg.x(), tg.y(), tg.z()], &fs(&c["tg"]));
                ag.check_all("corde.tg2d", &[tg2.x(), tg2.y()], &fs(&c["tg2d"]));
            }
        }
    }

    // 4. ConstRad & Inv
    {
        let mut cr = BlendFuncConstRad::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        cr.set_section_shape(SectionShape::Rational);
        cr.set(1.5, 1);
        check_func(&mut ag, find("func", Some("constrad_plpl_sol")), &mut cr, 2.0, &vec_from(&[1.5, 2.0, 2.0, 1.5]), 1e-6, true, true);
        check_func(&mut ag, find("func", Some("constrad_plpl_off")), &mut cr, 2.0, &vec_from(&[1.7, 2.2, 1.8, 1.2]), 1e-6, false, false);

        let mut cr2 = BlendFuncConstRad::new(pl1.clone(), cyl.clone(), spine_circ.clone());
        cr2.set_section_shape(SectionShape::QuasiAngular);
        cr2.set(1.0, 2);
        check_func(&mut ag, find("func", Some("constrad_plcyl")), &mut cr2, 0.0, &vec_from(&[6.0, 0.0, 0.0, 1.0]), 1e-6, true, true);

        let mut crinv = BlendFuncConstRadInv::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        crinv.set(1.5, 1);
        check_inv(&mut ag, find("inv", Some("constrad_inv")), &mut crinv, &c2d, &vec_from(&[1.7, 2.2, 1.8, 1.2]));
    }

    // 5. EvolRad & Inv
    {
        let law = LawFunc::from_linear(LawLinear::with_values(0.0, 1.0, 10.0, 3.0));
        let mut er = BlendFuncEvolRad::new(pl1.clone(), pl2.clone(), spine_lin.clone(), law.clone());
        er.set_section_shape(SectionShape::Rational);
        er.set(1);
        check_func(&mut ag, find("func", Some("evolrad_plpl_sol")), &mut er, 2.0, &vec_from(&[1.4, 2.0, 2.0, 1.4]), 1e-6, true, true);
        check_func(&mut ag, find("func", Some("evolrad_plpl_off")), &mut er, 2.0, &vec_from(&[1.8, 2.3, 1.9, 1.3]), 1e-6, false, false);

        let mut erinv = BlendFuncEvolRadInv::new(pl1.clone(), pl2.clone(), spine_lin.clone(), law);
        erinv.set(1);
        check_inv(&mut ag, find("inv", Some("evolrad_inv")), &mut erinv, &c2d, &vec_from(&[1.8, 2.3, 1.9, 1.3]));
    }

    // 6. Chamfer & Inv
    {
        let mut ch = BlendFuncChamfer::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        ch.set(1.2, 2.4, 1);
        check_func(&mut ag, find("func", Some("chamfer_plpl_sol")), &mut ch, 2.0, &vec_from(&[1.2, 2.0, 2.0, 2.4]), 1e-6, true, false);

        let mut chinv = BlendFuncChamfInv::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        chinv.set(1.2, 2.4, 1);
        check_inv(&mut ag, find("inv", Some("chamfer_inv")), &mut chinv, &c2d, &vec_from(&[1.5, 2.1, 1.9, 2.2]));
    }

    // 7. ChAsym & Inv
    {
        let mut ca = BlendFuncChAsym::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        ca.set(1.5, 0.7, 1);
        let xoff = vec_from(&[1.5, 2.0, 2.0, 1.2]);
        check_func(&mut ag, find("func", Some("chasym_plpl")), &mut ca, 2.0, &xoff, 1e-6, false, false);

        let mut cainv = BlendFuncChAsymInv::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        cainv.set(1.5, 0.7, 1);
        check_inv(&mut ag, find("inv", Some("chasym_inv")), &mut cainv, &c2d, &xoff);
    }

    // 8. ConstThroat & Inv
    {
        let mut ct = BlendFuncConstThroat::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        ct.set(1.5, 1.5, 1);
        let d_eq = 1.5 * 2.0_f64.sqrt();
        check_func(&mut ag, find("func", Some("constthroat_sol")), &mut ct, 2.0, &vec_from(&[d_eq, 2.0, 2.0, d_eq]), 1e-6, true, false);

        let mut ctinv = BlendFuncConstThroatInv::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        ctinv.set(1.5, 1.5, 1);
        check_inv(&mut ag, find("inv", Some("constthroat_inv")), &mut ctinv, &c2d, &vec_from(&[1.5, 2.1, 1.9, 1.8]));
    }

    // 9. ConstThroatWithPenetration & Inv
    {
        let mut ctp = BlendFuncConstThroatWithPenetration::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        ctp.set(1.2, 2.0, 1);
        let xoff = vec_from(&[1.6, 2.0, 2.0, 2.2]);
        check_func(&mut ag, find("func", Some("constthroatpen_off")), &mut ctp, 2.0, &xoff, 1e-6, false, false);

        let mut ctpinv = BlendFuncConstThroatWithPenetrationInv::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        ctpinv.set(1.2, 2.0, 1);
        check_inv(&mut ag, find("inv", Some("constthroatpen_inv")), &mut ctpinv, &c2d, &xoff);
    }

    // 10. Ruled & Inv
    {
        let mut rl = BlendFuncRuled::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        check_func(&mut ag, find("func", Some("ruled_plpl")), &mut rl, 2.0, &vec_from(&[1.5, 2.0, 2.0, 1.5]), 1e-6, false, false);

        let mut rlinv = BlendFuncRuledInv::new(pl1.clone(), pl2.clone(), spine_lin.clone());
        check_inv(&mut ag, find("inv", Some("ruled_inv")), &mut rlinv, &c2d, &vec_from(&[1.5, 2.1, 1.9, 1.3]));
    }

    // 11. CSConstRad & CSCircular
    {
        let x = vec_from(&[1.5, 2.0, 0.2]);
        let mut fval = Vector::new(1, 3);
        let mut dval = Matrix::new(1, 3, 1, 3);

        let c = find("csconstrad", None);
        let mut cscr = BlendFuncCSConstRad::new(pl1.clone(), spine_lin.clone(), spine_circ.clone());
        cscr.set_section_shape(SectionShape::Rational);
        cscr.set(1.5, 1);
        cscr.set_param(2.0);
        let vok = cscr.value(&x, &mut fval);
        let dok = cscr.derivatives(&x, &mut dval);
        let iss = cscr.is_solution(&x, 1e-6);
        assert_eq!(vok, c["vok"].as_bool().unwrap());
        assert_eq!(dok, c["dok"].as_bool().unwrap());
        assert_eq!(iss, c["issol"].as_bool().unwrap());
        ag.check_all("csconstrad.f", &vec_to_vec(&fval), &fs(&c["f"]));
        ag.check_all("csconstrad.d", &mat_to_vec(&dval), &fs(&c["d"]));

        let c = find("cscircular", None);
        let mut csc = BlendFuncCSCircular::new(pl1, spine_lin, spine_circ, LawFunc::from_constant(LawConstant::new()));
        csc.set_section_shape(SectionShape::Rational);
        csc.set(1.5, 1);
        csc.set_param(2.0);
        let vok = csc.value(&x, &mut fval);
        let dok = csc.derivatives(&x, &mut dval);
        let iss = csc.is_solution(&x, 1e-6);
        assert_eq!(vok, c["vok"].as_bool().unwrap());
        assert_eq!(dok, c["dok"].as_bool().unwrap());
        assert_eq!(iss, c["issol"].as_bool().unwrap());
        ag.check_all("cscircular.f", &vec_to_vec(&fval), &fs(&c["f"]));
        ag.check_all("cscircular.d", &mat_to_vec(&dval), &fs(&c["d"]));
    }

    ag.assert_within("blend_func", 0);
}
