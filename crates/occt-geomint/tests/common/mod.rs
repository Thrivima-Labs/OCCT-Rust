#![allow(dead_code)]

use occt_approx::app_par_curves::MultiBSpCurve;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{
    BSplineSurface, BezierSurface, ConicalSurface, Curve, CylindricalSurface, GeomCurve, HCurve, HSurface, Plane,
    RectangularTrimmedSurface, SphericalSurface, Surface, ToroidalSurface,
};
use occt_gp::{Ax3, Dir, Pnt, Pnt2d, XYZ};
use occt_intss::intpatch::line::LineTrans;
use occt_intss::intpatch::wline::WLine;
use occt_intss::intsurf::{LineOn2S, PntOn2S};
use occt_testkit::{f, fa, Agreement};
use serde_json::Value;
use std::sync::Arc;

pub fn pnt(v: &Value) -> Pnt {
    let [x, y, z] = fa::<3>(v);
    Pnt::new(x, y, z)
}

pub fn pnt2(v: &Value) -> Pnt2d {
    let [x, y] = fa::<2>(v);
    Pnt2d::new(x, y)
}

pub fn dir(v: &Value) -> Dir {
    let [x, y, z] = fa::<3>(v);
    Dir::from_xyz_unchecked(XYZ::new(x, y, z))
}

pub fn ax3(v: &Value) -> Ax3 {
    if v.get("y").is_some() {
        Ax3::from_parts_unchecked(pnt(&v["o"]), dir(&v["n"]), dir(&v["x"]), dir(&v["y"]))
    } else if v.get("x").is_some() {
        Ax3::new(pnt(&v["o"]), dir(&v["n"]), dir(&v["x"])).unwrap()
    } else {
        Ax3::from_pnt_dir(pnt(&v["o"]), dir(&v["n"]))
    }
}

pub fn parse_doubles(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(f).collect()
}

pub fn parse_ints(v: &Value) -> Vec<i32> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap() as i32).collect()
}

pub fn build_surface(v: &Value) -> HSurface {
    match v["t"].as_str().unwrap() {
        "pln" => Arc::new(Surface::Plane(Plane::new(ax3(&v["ax"])))),
        "cyl" => Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3(&v["ax"]), f(&v["r"])).unwrap())),
        "sph" => Arc::new(Surface::Sphere(SphericalSurface::new(ax3(&v["ax"]), f(&v["r"])).unwrap())),
        "cone" => Arc::new(Surface::Cone(ConicalSurface::new(ax3(&v["ax"]), f(&v["ang"]), f(&v["r"])).unwrap())),
        "tor" => Arc::new(Surface::Torus(ToroidalSurface::new(ax3(&v["ax"]), f(&v["r1"]), f(&v["r2"])).unwrap())),
        "trim" => {
            let basis = build_surface(&v["basis"]);
            Arc::new(Surface::RectangularTrimmed(
                RectangularTrimmedSurface::new(basis, f(&v["u1"]), f(&v["u2"]), f(&v["v1"]), f(&v["v2"]), true, true).unwrap(),
            ))
        }
        "bez" => {
            let rows = v["poles"].as_array().unwrap();
            let nu = rows.len();
            let nv = rows[0].as_array().unwrap().len();
            let mut poles = Vec::with_capacity(nu * nv);
            for r in rows {
                for p in r.as_array().unwrap() {
                    poles.push(pnt(p));
                }
            }
            let _ = nu;
            Arc::new(Surface::Bezier(BezierSurface::new(&poles, nv).unwrap()))
        }
        "bspl" => {
            let rows = v["poles"].as_array().unwrap();
            let nu = rows.len();
            let nv = rows[0].as_array().unwrap().len();
            let mut poles = Vec::with_capacity(nu * nv);
            for r in rows {
                for p in r.as_array().unwrap() {
                    poles.push(pnt(p));
                }
            }
            let ku = parse_doubles(&v["ku"]);
            let kv = parse_doubles(&v["kv"]);
            let mu = parse_ints(&v["mu"]);
            let mv = parse_ints(&v["mv"]);
            let du = v["du"].as_i64().unwrap() as i32;
            let dv = v["dv"].as_i64().unwrap() as i32;
            let _ = nu;
            Arc::new(Surface::BSpline(
                BSplineSurface::new(&poles, nv, &ku, &kv, &mu, &mv, du, dv, false, false).unwrap(),
            ))
        }
        other => panic!("unknown surface type: {other}"),
    }
}

pub fn build_wline(v: &Value) -> WLine {
    let mut lon = LineOn2S::new();
    for item in v.as_array().unwrap() {
        let a = fa::<7>(item);
        let mut p = PntOn2S::new();
        p.set_value(&Pnt::new(a[0], a[1], a[2]), a[3], a[4], a[5], a[6]);
        lon.add(&p);
    }
    WLine::new(lon, false, LineTrans::Undecided)
}

pub fn check_mbspc(agr: &mut Agreement, label: &str, m: &MultiBSpCurve, exp: &Value) {
    assert_eq!(m.degree(), exp["deg"].as_i64().unwrap() as i32, "{label} degree");
    assert_eq!(m.nb_poles(), exp["np"].as_i64().unwrap() as i32, "{label} nb_poles");
    assert_eq!(m.nb_curves(), exp["nc"].as_i64().unwrap() as i32, "{label} nb_curves");
    let ek = parse_doubles(&exp["knots"]);
    agr.check_all("knots", m.knots(), &ek);
    let em = parse_ints(&exp["mults"]);
    assert_eq!(m.multiplicities(), em.as_slice(), "{label} mults");
    for (ci, ec) in exp["curves"].as_array().unwrap().iter().enumerate() {
        let cidx = (ci + 1) as i32;
        let dim = ec["dim"].as_i64().unwrap() as i32;
        let epoles = ec["poles"].as_array().unwrap();
        assert_eq!(epoles.len(), m.nb_poles() as usize, "{label} curve {cidx} pole count");
        for (pi, ep) in epoles.iter().enumerate() {
            let pidx = (pi + 1) as i32;
            if dim == 3 {
                let got = m.curve.pole(cidx, pidx);
                agr.check_all("pole3", &got, &fa::<3>(ep));
            } else {
                let got = m.curve.pole2d(cidx, pidx);
                agr.check_all("pole2", &got, &fa::<2>(ep));
            }
        }
    }
}

pub fn check_curve3d(agr: &mut Agreement, label: &str, c: &HCurve, exp: &Value) {
    let tag = exp["t"].as_str().unwrap();
    match (c.as_ref(), tag) {
        (Curve::Trimmed(tc), "trim") => {
            agr.check(|| format!("{label} trim_f"), tc.first_parameter(), f(&exp["f"]));
            agr.check(|| format!("{label} trim_l"), tc.last_parameter(), f(&exp["l"]));
            check_curve3d(agr, label, tc.basis_curve(), &exp["basis"]);
        }
        (Curve::BSpline(b), "bspl") => {
            assert_eq!(b.degree(), exp["deg"].as_i64().unwrap() as i32, "{label} bspl deg");
            assert_eq!(b.is_periodic(), exp["per"].as_bool().unwrap(), "{label} bspl per");
            agr.check_all("bspl_knots", b.knots(), &parse_doubles(&exp["knots"]));
            assert_eq!(b.multiplicities(), parse_ints(&exp["mults"]).as_slice(), "{label} bspl mults");
            let epoles = exp["poles"].as_array().unwrap();
            assert_eq!(b.nb_poles() as usize, epoles.len(), "{label} bspl np");
            for (i, ep) in epoles.iter().enumerate() {
                let p = b.pole((i + 1) as i32).unwrap();
                agr.check_all("bspl_pole", &[p.x(), p.y(), p.z()], &fa::<3>(ep));
            }
        }
        (Curve::Line(l), "lin") => {
            let g = l.lin();
            let o = g.location();
            let d = g.direction();
            agr.check_all("lin_o", &[o.x(), o.y(), o.z()], &fa::<3>(&exp["o"]));
            agr.check_all("lin_d", &[d.x(), d.y(), d.z()], &fa::<3>(&exp["d"]));
        }
        (Curve::Circle(ci), "circ") => {
            let g = ci.circ();
            let o = g.location();
            let n = g.axis().direction();
            let xa = g.x_axis();
            let x = xa.direction();
            agr.check_all("circ_o", &[o.x(), o.y(), o.z()], &fa::<3>(&exp["ax"]["o"]));
            agr.check_all("circ_n", &[n.x(), n.y(), n.z()], &fa::<3>(&exp["ax"]["n"]));
            agr.check_all("circ_x", &[x.x(), x.y(), x.z()], &fa::<3>(&exp["ax"]["x"]));
            agr.check(|| format!("{label} circ_r"), g.radius(), f(&exp["r"]));
        }
        (Curve::Ellipse(el), "elips") => {
            let g = el.elips().unwrap();
            let o = g.location();
            let n = g.axis().direction();
            let xa = g.x_axis();
            let x = xa.direction();
            agr.check_all("elips_o", &[o.x(), o.y(), o.z()], &fa::<3>(&exp["ax"]["o"]));
            agr.check_all("elips_n", &[n.x(), n.y(), n.z()], &fa::<3>(&exp["ax"]["n"]));
            agr.check_all("elips_x", &[x.x(), x.y(), x.z()], &fa::<3>(&exp["ax"]["x"]));
            agr.check(|| format!("{label} elips_rmaj"), g.major_radius(), f(&exp["rmaj"]));
            agr.check(|| format!("{label} elips_rmin"), g.minor_radius(), f(&exp["rmin"]));
        }
        (Curve::Hyperbola(hy), "hypr") => {
            let g = hy.hypr().unwrap();
            let o = g.location();
            let n = g.axis().direction();
            let xa = g.x_axis();
            let x = xa.direction();
            agr.check_all("hypr_o", &[o.x(), o.y(), o.z()], &fa::<3>(&exp["ax"]["o"]));
            agr.check_all("hypr_n", &[n.x(), n.y(), n.z()], &fa::<3>(&exp["ax"]["n"]));
            agr.check_all("hypr_x", &[x.x(), x.y(), x.z()], &fa::<3>(&exp["ax"]["x"]));
            agr.check(|| format!("{label} hypr_rmaj"), g.major_radius(), f(&exp["rmaj"]));
            agr.check(|| format!("{label} hypr_rmin"), g.minor_radius(), f(&exp["rmin"]));
        }
        (Curve::Parabola(pa), "parab") => {
            let g = pa.parab();
            let o = g.location();
            let n = g.axis().direction();
            let xa = g.x_axis();
            let x = xa.direction();
            agr.check_all("parab_o", &[o.x(), o.y(), o.z()], &fa::<3>(&exp["ax"]["o"]));
            agr.check_all("parab_n", &[n.x(), n.y(), n.z()], &fa::<3>(&exp["ax"]["n"]));
            agr.check_all("parab_x", &[x.x(), x.y(), x.z()], &fa::<3>(&exp["ax"]["x"]));
            agr.check(|| format!("{label} parab_f"), g.focal(), f(&exp["f"]));
        }
        (got, exp_t) => panic!("{label}: curve3d type mismatch: got {got:?}, expected {exp_t}"),
    }
}

pub fn check_curve2d(agr: &mut Agreement, label: &str, c: &HCurve2d, exp: &Value) {
    let tag = exp["t"].as_str().unwrap();
    match (c.as_ref(), tag) {
        (Curve2d::Trimmed(tc), "trim2") => {
            agr.check(|| format!("{label} trim2_f"), tc.first_parameter(), f(&exp["f"]));
            agr.check(|| format!("{label} trim2_l"), tc.last_parameter(), f(&exp["l"]));
            check_curve2d(agr, label, tc.basis_curve(), &exp["basis"]);
        }
        (Curve2d::BSpline(b), "bspl2") => {
            assert_eq!(b.degree(), exp["deg"].as_i64().unwrap() as i32, "{label} bspl2 deg");
            assert_eq!(b.is_periodic(), exp["per"].as_bool().unwrap(), "{label} bspl2 per");
            agr.check_all("bspl2_knots", b.knots(), &parse_doubles(&exp["knots"]));
            assert_eq!(b.multiplicities(), parse_ints(&exp["mults"]).as_slice(), "{label} bspl2 mults");
            let epoles = exp["poles"].as_array().unwrap();
            assert_eq!(b.nb_poles() as usize, epoles.len(), "{label} bspl2 np");
            for (i, ep) in epoles.iter().enumerate() {
                let p = b.pole((i + 1) as i32).unwrap();
                agr.check_all("bspl2_pole", &[p.x(), p.y()], &fa::<2>(ep));
            }
        }
        (Curve2d::Line(l), "lin2") => {
            let o = l.location();
            let d = l.direction();
            agr.check_all("lin2_o", &[o.x(), o.y()], &fa::<2>(&exp["o"]));
            agr.check_all("lin2_d", &[d.x(), d.y()], &fa::<2>(&exp["d"]));
        }
        (Curve2d::Circle(ci), "circ2") => {
            let g = ci.circ2d();
            let o = g.location();
            let xa = g.x_axis();
            let x = xa.direction();
            agr.check_all("circ2_o", &[o.x(), o.y()], &fa::<2>(&exp["o"]));
            agr.check_all("circ2_x", &[x.x(), x.y()], &fa::<2>(&exp["x"]));
            agr.check(|| format!("{label} circ2_r"), g.radius(), f(&exp["r"]));
        }
        (Curve2d::Ellipse(el), "elips2") => {
            let g = el.elips2d();
            let o = g.location();
            let xa = g.x_axis();
            let x = xa.direction();
            agr.check_all("elips2_o", &[o.x(), o.y()], &fa::<2>(&exp["o"]));
            agr.check_all("elips2_x", &[x.x(), x.y()], &fa::<2>(&exp["x"]));
            agr.check(|| format!("{label} elips2_rmaj"), g.major_radius(), f(&exp["rmaj"]));
            agr.check(|| format!("{label} elips2_rmin"), g.minor_radius(), f(&exp["rmin"]));
        }
        (Curve2d::Hyperbola(hy), "hypr2") => {
            let g = hy.hypr2d();
            let o = g.location();
            let xa = g.x_axis();
            let x = xa.direction();
            agr.check_all("hypr2_o", &[o.x(), o.y()], &fa::<2>(&exp["o"]));
            agr.check_all("hypr2_x", &[x.x(), x.y()], &fa::<2>(&exp["x"]));
            agr.check(|| format!("{label} hypr2_rmaj"), g.major_radius(), f(&exp["rmaj"]));
            agr.check(|| format!("{label} hypr2_rmin"), g.minor_radius(), f(&exp["rmin"]));
        }
        (Curve2d::Parabola(pa), "parab2") => {
            let g = pa.parab2d();
            let o = g.location();
            let xa = g.mirror_axis();
            let x = xa.direction();
            agr.check_all("parab2_o", &[o.x(), o.y()], &fa::<2>(&exp["o"]));
            agr.check_all("parab2_x", &[x.x(), x.y()], &fa::<2>(&exp["x"]));
            agr.check(|| format!("{label} parab2_f"), g.focal(), f(&exp["f"]));
        }
        (Curve2d::Bezier(bz), "bez2") => {
            assert_eq!(bz.degree(), exp["deg"].as_i64().unwrap() as i32, "{label} bez2 deg");
            let epoles = exp["poles"].as_array().unwrap();
            assert_eq!(bz.nb_poles() as usize, epoles.len(), "{label} bez2 np");
            for (i, ep) in epoles.iter().enumerate() {
                let p = bz.pole((i + 1) as i32).unwrap();
                agr.check_all("bez2_pole", &[p.x(), p.y()], &fa::<2>(ep));
            }
        }
        (got, exp_t) => panic!("{label}: curve2d type mismatch: got {got:?}, expected {exp_t}"),
    }
}
