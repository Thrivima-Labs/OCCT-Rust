//! Differential tests for ShapeAnalysis static period utils, Curve, Surface, and WireOrder
//! against `goldens/shapeanalysis_geom.json`.

use std::sync::Arc;

use occt_bnd::BndBox2d;
use occt_geom::geom2d::{Circle2d, Curve2d, Line2d};
use occt_geom::{
    BezierCurve, BezierSurface, Circle, ConicalSurface, Curve, CylindricalSurface, Ellipse, HCurve,
    HSurface, Line, Plane, SphericalSurface, Surface, ToroidalSurface,
};
use occt_gp::{Ax2, Ax2d, Ax3, Dir, Dir2d, Pnt, Pnt2d, XY, XYZ};
use occt_shapeanalysis::shape_analysis::{
    adjust_by_period, adjust_to_period, ShapeAnalysisCurve, ShapeAnalysisSurface, WireOrder,
};
use occt_testkit::{f, golden, Agreement};

fn fv(v: &serde_json::Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(f).collect()
}

fn make_curve(kind: &str) -> (HCurve, f64, f64) {
    let ax2 = Ax2::new(
        Pnt::new(1.0, -0.5, 0.25),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    match kind {
        "line" => (
            Arc::new(Curve::Line(Line::from_pnt_dir(
                Pnt::new(0.0, 1.0, -1.0),
                Dir::new(1.0, 2.0, -0.5).unwrap(),
            ))),
            -5.0,
            5.0,
        ),
        "circle" => (Arc::new(Curve::Circle(Circle::new(ax2, 3.0).unwrap())), 0.0, 2.0 * std::f64::consts::PI),
        "ellipse" => (Arc::new(Curve::Ellipse(Ellipse::new(ax2, 4.0, 2.0).unwrap())), 0.0, 2.0 * std::f64::consts::PI),
        "bezier" => {
            let poles = vec![
                Pnt::new(0.0, 0.0, 0.0),
                Pnt::new(1.0, 2.0, 0.5),
                Pnt::new(3.0, 1.5, -0.5),
                Pnt::new(4.0, 0.0, 0.0),
            ];
            (Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap())), 0.0, 1.0)
        }
        _ => panic!("unknown curve kind {kind}"),
    }
}

fn make_surface(kind: &str) -> HSurface {
    let ax3 = Ax3::new(
        Pnt::new(0.5, -0.25, 0.75),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    match kind {
        "plane" => Arc::new(Surface::Plane(Plane::new(ax3))),
        "cylinder" => Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, 2.5).unwrap())),
        "cone" => Arc::new(Surface::Cone(ConicalSurface::new(ax3, 0.4, 1.5).unwrap())),
        "sphere" => Arc::new(Surface::Sphere(SphericalSurface::new(ax3, 3.0).unwrap())),
        "torus" => Arc::new(Surface::Torus(ToroidalSurface::new(ax3, 4.0, 1.0).unwrap())),
        "bezier" => {
            let mut poles = Vec::with_capacity(9);
            for i in 1..=3usize {
                for j in 1..=3usize {
                    poles.push(Pnt::new(
                        (i - 1) as f64 * 2.0,
                        (j - 1) as f64 * 2.0,
                        0.5 * ((i + j) as f64).sin(),
                    ));
                }
            }
            Arc::new(Surface::Bezier(BezierSurface::new(&poles, 3).unwrap()))
        }
        _ => panic!("unknown surface kind {kind}"),
    }
}

#[test]
fn geom_adjust_period() {
    let mut agr = Agreement::default();
    for c in golden("shapeanalysis_geom") {
        if c["op"] == "adjust_by_period" {
            let inp = fv(&c["in"]);
            agr.check(|| "adjust_by_period".into(), adjust_by_period(inp[0], inp[1], inp[2]), f(&c["out"]));
        } else if c["op"] == "adjust_period" {
            let inp = fv(&c["in"]);
            agr.check(|| "by".into(), adjust_by_period(inp[0], inp[1], inp[2]), f(&c["by"]));
            agr.check(
                || "to".into(),
                adjust_to_period(inp[0], inp[1] - 0.5 * inp[2], inp[1] + 0.5 * inp[2]),
                f(&c["to"]),
            );
        }
    }
    agr.assert_within("geom_adjust_period", 0);
}

#[test]
fn geom_curve_ops() {
    let mut agr = Agreement::default();
    let sac = ShapeAnalysisCurve::new();
    let c2d = Arc::new(Curve2d::Circle(
        Circle2d::new(&Ax2d::new(Pnt2d::new(1.0, -2.0), Dir2d::new(1.0, 0.0).unwrap()), 2.5, true).unwrap(),
    ));
    for c in golden("shapeanalysis_geom") {
        match c["op"].as_str().unwrap() {
            "curve_proj" => {
                let (mut crv, cf, cl) = make_curve(c["kind"].as_str().unwrap());
                let _ = &mut crv;
                let q = fv(&c["q"]);
                let (d, proj, par) = sac.project_range(&crv, &Pnt::new(q[0], q[1], q[2]), 1e-6, cf, cl, true);
                agr.check_all(c["kind"].as_str().unwrap(), &[d, par, proj.x(), proj.y(), proj.z()], &fv(&c["out"]));
            }
            "curve_props" => {
                let (crv, _, _) = make_curve(c["kind"].as_str().unwrap());
                let mut n = XYZ::new(0.0, 0.0, 0.0);
                let pl = ShapeAnalysisCurve::is_planar_curve(&crv, &mut n, 1e-6);
                let cl = ShapeAnalysisCurve::is_closed(&crv, 1e-6);
                let pe = ShapeAnalysisCurve::is_periodic(&crv);
                assert_eq!(i64::from(pl), c["pl"].as_i64().unwrap());
                assert_eq!(i64::from(cl), c["cl"].as_i64().unwrap());
                assert_eq!(i64::from(pe), c["pe"].as_i64().unwrap());
                agr.check_all("normal", &[n.x(), n.y(), n.z()], &fv(&c["n"]));
            }
            "is_planar_pts" => {
                let flat = fv(&c["pts"]);
                let pts: Vec<Pnt> = flat.chunks(3).map(|p| Pnt::new(p[0], p[1], p[2])).collect();
                let mut n = XYZ::new(0.0, 0.0, 0.0);
                let pl = ShapeAnalysisCurve::is_planar_points(&pts, &mut n, 1e-6);
                assert_eq!(i64::from(pl), c["pl"].as_i64().unwrap());
                agr.check_all("pts_normal", &[n.x(), n.y(), n.z()], &fv(&c["n"]));
            }
            "fill_bnd_box" => {
                let mut b = BndBox2d::new();
                sac.fill_bnd_box(&c2d, f(&c["f"]), f(&c["l"]), 20, c["exact"].as_i64().unwrap() != 0, &mut b);
                let (x0, y0, x1, y1) = b.get().unwrap();
                agr.check_all("fill_bnd_box", &[x0, y0, x1, y1], &fv(&c["out"]));
            }
            "select_seam" => {
                let inp = fv(&c["in"]);
                let l1 = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(
                    Pnt2d::new(inp[0], inp[1]),
                    Dir2d::new(inp[4], inp[5]).unwrap(),
                )));
                let l2 = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(
                    Pnt2d::new(inp[2], inp[3]),
                    Dir2d::new(inp[4], inp[5]).unwrap(),
                )));
                assert_eq!(sac.select_forward_seam(&l1, &l2) as i64, c["out"].as_i64().unwrap());
            }
            "validate_range" => {
                let (mut crv, _, _) = make_curve(c["kind"].as_str().unwrap());
                let inp = fv(&c["in"]);
                let mut f1 = inp[0];
                let mut l1 = inp[1];
                let ok = sac.validate_range(&mut crv, &mut f1, &mut l1, 1e-6);
                assert_eq!(i64::from(ok), c["ok"].as_i64().unwrap());
                agr.check_all("validate_range", &[f1, l1], &fv(&c["out"]));
            }
            _ => {}
        }
    }
    agr.assert_within("geom_curve_ops", 0);
}

#[test]
fn geom_surface_ops() {
    let mut agr = Agreement::default();
    let mut cache = std::collections::HashMap::<String, ShapeAnalysisSurface>::new();
    for c in golden("shapeanalysis_geom") {
        match c["op"].as_str().unwrap() {
            "surf_meta" => {
                let kind = c["kind"].as_str().unwrap().to_string();
                let mut sas = ShapeAnalysisSurface::new(make_surface(&kind));
                let nbs = sas.nb_singularities(1e-3);
                assert_eq!(nbs as i64, c["nbs"].as_i64().unwrap(), "nbs {kind}");
                assert_eq!(i64::from(sas.is_u_closed(1e-6)), c["uc"].as_i64().unwrap(), "uc {kind}");
                assert_eq!(i64::from(sas.is_v_closed(1e-6)), c["vc"].as_i64().unwrap(), "vc {kind}");
                let mut sing = Vec::new();
                for k in 1..=nbs {
                    let (pr, p3, _, _, _, _, uid) = sas.singularity(k).unwrap();
                    sing.extend_from_slice(&[pr, p3.x(), p3.y(), p3.z(), f64::from(i32::from(uid))]);
                }
                if !sing.is_empty() {
                    agr.check_all(&format!("sing_{kind}"), &sing, &fv(&c["sing"]));
                }
                cache.insert(kind, sas);
            }
            "surf_uv" => {
                let kind = c["kind"].as_str().unwrap();
                let sas = cache.get_mut(kind).unwrap();
                let q = fv(&c["q"]);
                let uv = sas.value_of_uv(Pnt::new(q[0], q[1], q[2]), 1e-6);
                let gap = sas.gap();
                agr.check_all(&format!("uv_{kind}"), &[uv.x(), uv.y()], &fv(&c["uv"]));
                agr.check(|| format!("gap_{kind}"), gap, f(&c["gap"]));
            }
            _ => {}
        }
    }
    agr.assert_within("geom_surface_ops", 0);
}

#[test]
fn geom_wire_order() {
    let mut agr = Agreement::default();
    for c in golden("shapeanalysis_geom") {
        if c["op"] != "wire_order" {
            continue;
        }
        let mode = c["mode"].as_i64().unwrap();
        let kl = c["kl"].as_i64().unwrap() != 0;
        let n = c["n"].as_u64().unwrap() as usize;
        let data = fv(&c["data"]);
        let mut wo = WireOrder::with_mode(mode != 1, 1e-6, mode == 2);
        wo.set_keep_loops_mode(kl);
        if mode == 0 {
            for ch in data.chunks(6) {
                wo.add_3d(XYZ::new(ch[0], ch[1], ch[2]), XYZ::new(ch[3], ch[4], ch[5]));
            }
        } else if mode == 1 {
            for ch in data.chunks(4) {
                wo.add_2d(XY::new(ch[0], ch[1]), XY::new(ch[2], ch[3]));
            }
        } else {
            for ch in data.chunks(6) {
                wo.add_both(
                    XYZ::new(ch[0], ch[1], ch[2]),
                    XYZ::new(ch[3], ch[4], ch[5]),
                    XY::new(ch[0], ch[1]),
                    XY::new(ch[3], ch[4]),
                );
            }
        }
        wo.perform(true);
        wo.set_chains(1e-5);
        assert_eq!(wo.status() as i64, c["stat"].as_i64().unwrap());
        let ord_ref = fv(&c["ord"]);
        let gaps_ref = fv(&c["gaps"]);
        for j in 1..=n {
            assert_eq!(wo.ordered(j as i32) as f64, ord_ref[j - 1]);
            agr.check(|| "gap".into(), wo.gap(j as i32), gaps_ref[j - 1]);
        }
        let chains_ref = fv(&c["chains"]);
        let nbc = wo.nb_chains() as usize;
        assert_eq!(nbc * 2, chains_ref.len());
        for j in 1..=nbc {
            let (c1, c2) = wo.chain(j as i32);
            assert_eq!(c1 as f64, chains_ref[2 * (j - 1)]);
            assert_eq!(c2 as f64, chains_ref[2 * (j - 1) + 1]);
        }
    }
    agr.assert_within("geom_wire_order", 0);
}
