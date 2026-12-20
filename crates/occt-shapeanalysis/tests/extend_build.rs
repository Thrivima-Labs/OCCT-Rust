//! Differential tests for ShapeExtend (Status, CompositeSurface, WireData) and ShapeBuild
//! (Vertex, Edge, ReShape) against `goldens/shapeanalysis_extend.json`.

use std::sync::Arc;

use occt_geom::geom2d::{BezierCurve2d, Curve2d, GeomCurve2d, Line2d};
use occt_geom::{BezierSurface, Curve, HSurface, Line, Surface};
use occt_gp::{Dir, Dir2d, Pnt, Pnt2d, Trsf2d};
use occt_topo::Location;
use occt_shapeanalysis::shape_build::{ShapeBuildEdge, ShapeBuildReShape, ShapeBuildVertex};
use occt_shapeanalysis::shape_extend::{
    decode_status, encode_status, CompositeSurface, Parametrisation, Status, WireData,
};
use occt_testkit::{f, golden, Agreement};
use occt_topo::brep::tool as bt;
use occt_topo::brep_tools;
use occt_topo::top_exp::Explorer;
use occt_topo::{Face, ShapeEnum, Wire};

fn fv(v: &serde_json::Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(f).collect()
}

fn iv(v: &serde_json::Value) -> Vec<i64> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect()
}

fn make_bezier_grid() -> Vec<Vec<HSurface>> {
    let mut grid = Vec::new();
    for i in 1..=2usize {
        let mut row = Vec::new();
        for j in 1..=2usize {
            let x0 = (i - 1) as f64;
            let x1 = i as f64;
            let y0 = (j - 1) as f64;
            let y1 = j as f64;
            let poles = vec![
                Pnt::new(x0, y0, 0.1 * (i - 1) as f64 + 0.2 * (j - 1) as f64),
                Pnt::new(x0, y1, 0.1 * (i - 1) as f64 + 0.2 * j as f64),
                Pnt::new(x1, y0, 0.1 * i as f64 + 0.2 * (j - 1) as f64),
                Pnt::new(x1, y1, 0.1 * i as f64 + 0.2 * j as f64),
            ];
            row.push(Arc::new(Surface::Bezier(BezierSurface::new(&poles, 2).unwrap())));
        }
        grid.push(row);
    }
    grid
}

#[test]
fn extend_status() {
    let all = [
        Status::Ok, Status::Done1, Status::Done2, Status::Done3, Status::Done4, Status::Done5,
        Status::Done6, Status::Done7, Status::Done8, Status::Done, Status::Fail1, Status::Fail2,
        Status::Fail3, Status::Fail4, Status::Fail5, Status::Fail6, Status::Fail7, Status::Fail8,
        Status::Fail,
    ];
    let flags = [0, 1, 2, 0x00ff, 0x0100, 0x8000, 0xff00, 0x0102, 0xffff];
    let mut n = 0;
    for c in golden("shapeanalysis_extend") {
        if c["op"] != "status" {
            continue;
        }
        let st = all[c["idx"].as_u64().unwrap() as usize];
        assert_eq!(encode_status(st), c["enc"].as_i64().unwrap() as i32);
        let dec = iv(&c["dec"]);
        for (k, &fl) in flags.iter().enumerate() {
            assert_eq!(i64::from(decode_status(fl, st)), dec[k]);
        }
        n += 1;
    }
    assert_eq!(n, 19);
}

#[test]
fn extend_composite_surface() {
    let mut agr = Agreement::default();
    let grid = make_bezier_grid();
    let params = [Parametrisation::Natural, Parametrisation::Uniform, Parametrisation::Unitary];
    for c in golden("shapeanalysis_extend") {
        if c["op"] == "comp_surf" {
            let pm = c["pm"].as_u64().unwrap() as usize;
            let (mut cs, _) = CompositeSurface::from_grid(grid.clone(), params[pm]);
            if pm == 1 {
                cs.set_u_first_value(2.5);
            }
            if pm == 2 {
                cs.set_v_first_value(-1.25);
            }
            let (u1, u2, v1, v2) = cs.bounds();
            agr.check_all("bounds", &[u1, u2, v1, v2], &fv(&c["bounds"]));
            agr.check_all("uj", cs.u_joint_values(), &fv(&c["uj"]));
            agr.check_all("vj", cs.v_joint_values(), &fv(&c["vj"]));
            assert_eq!(i64::from(cs.is_u_closed()), c["uc"].as_i64().unwrap());
            assert_eq!(i64::from(cs.is_v_closed()), c["vc"].as_i64().unwrap());
            let u = f(&c["u"]);
            let v = f(&c["v"]);
            let pi = cs.locate_u_parameter(u);
            let pj = cs.locate_v_parameter(v);
            assert_eq!(pi as i64, c["pi"].as_i64().unwrap());
            assert_eq!(pj as i64, c["pj"].as_i64().unwrap());
            let loc = cs.global_to_local(pi, pj, Pnt2d::new(u, v));
            let glb = cs.local_to_global(pi, pj, loc);
            agr.check_all("loc", &[loc.x(), loc.y()], &fv(&c["loc"]));
            agr.check_all("glb", &[glb.x(), glb.y()], &fv(&c["glb"]));
            let p = cs.d0(u, v).unwrap();
            let pv = cs.value_pnt2d(Pnt2d::new(u, v)).unwrap();
            agr.check_all("p", &[p.x(), p.y(), p.z()], &fv(&c["p"]));
            agr.check_all("pv", &[pv.x(), pv.y(), pv.z()], &fv(&c["pv"]));
            let d1 = cs.d1(u, v).unwrap();
            agr.check_all(
                "d1",
                &[d1.d1u.x(), d1.d1u.y(), d1.d1u.z(), d1.d1v.x(), d1.d1v.y(), d1.d1v.z()],
                &fv(&c["d1"]),
            );
            let d2 = cs.d2(u, v).unwrap();
            agr.check_all(
                "d2",
                &[
                    d2.d2u.x(), d2.d2u.y(), d2.d2u.z(),
                    d2.d2v.x(), d2.d2v.y(), d2.d2v.z(),
                    d2.d2uv.x(), d2.d2uv.y(), d2.d2uv.z(),
                ],
                &fv(&c["d2"]),
            );
            let (chg, ufact, _) = cs.global_to_local_transformation(pi, pj).unwrap();
            agr.check(|| "ufact".into(), ufact, f(&c["ufact"]));
            assert_eq!(i64::from(chg), c["chg"].as_i64().unwrap());
        } else if c["op"] == "comp_surf_joints" {
            let (cs1, ok1) = CompositeSurface::from_grid_joints(grid.clone(), &[-1.0, 0.5, 4.0], &[0.0, 2.0, 5.0]);
            assert_eq!(i64::from(ok1), c["ok1"].as_i64().unwrap());
            let (u1, u2, v1, v2) = cs1.bounds();
            agr.check_all("b1", &[u1, u2, v1, v2], &fv(&c["b1"]));
            let p1 = cs1.d0(0.25, 1.5).unwrap();
            agr.check_all("p1", &[p1.x(), p1.y(), p1.z()], &fv(&c["p1"]));
            let (cs2, ok2) = CompositeSurface::from_grid_joints(grid.clone(), &[1.0, 1.0, 2.0], &[0.0, 2.0, 5.0]);
            assert_eq!(i64::from(ok2), c["ok2"].as_i64().unwrap());
            let (bu1, bu2, bv1, bv2) = cs2.bounds();
            agr.check_all("b2", &[bu1, bu2, bv1, bv2], &fv(&c["b2"]));
        }
    }
    agr.assert_within("extend_composite_surface", 0);
}

#[test]
fn build_combine_vertex() {
    let mut agr = Agreement::default();
    let sbv = ShapeBuildVertex::new();
    for c in golden("shapeanalysis_extend") {
        if c["op"] != "combine_vtx" {
            continue;
        }
        let p1 = fv(&c["p1"]);
        let p2 = fv(&c["p2"]);
        let v = sbv.combine_vertex_pnt(
            Pnt::new(p1[0], p1[1], p1[2]),
            Pnt::new(p2[0], p2[1], p2[2]),
            f(&c["t1"]),
            f(&c["t2"]),
            f(&c["tf"]),
        );
        let pr = bt::pnt(&v);
        let tr = bt::tolerance_vertex(&v);
        agr.check_all("combine_vtx", &[pr.x(), pr.y(), pr.z(), tr], &fv(&c["out"]));
    }
    agr.assert_within("build_combine_vertex", 0);
}

#[test]
fn build_transform_pcurve_line() {
    let mut agr = Agreement::default();
    let sbe = ShapeBuildEdge::new();
    for c in golden("shapeanalysis_extend") {
        if c["op"] != "transform_pcurve_line" {
            continue;
        }
        let p0 = fv(&c["p0"]);
        let d0 = fv(&c["d0"]);
        let rp = fv(&c["rot_p"]);
        let ang = f(&c["ang"]);
        let l2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(
            Pnt2d::new(p0[0], p0[1]),
            Dir2d::new(d0[0], d0[1]).unwrap(),
        )));
        let mut tr = Trsf2d::default();
        tr.set_rotation(&Pnt2d::new(rp[0], rp[1]), ang);
        let mut cf = f(&c["f"]);
        let mut cl = f(&c["l"]);
        let res = sbe.transform_pcurve(&l2d, &tr, f(&c["ufact"]), &mut cf, &mut cl).unwrap();
        let rp0 = res.value(cf).unwrap();
        let rpm = res.value(0.5 * (cf + cl)).unwrap();
        let rp1 = res.value(cl).unwrap();
        agr.check_all(
            "transform_pcurve_line",
            &[cf, cl, rp0.x(), rp0.y(), rpm.x(), rpm.y(), rp1.x(), rp1.y()],
            &fv(&c["out"]),
        );
    }
    for c in golden("shapeanalysis_extend") {
        match c["op"].as_str().unwrap() {
            "transform_pcurve_bezier" => {
                let pv = fv(&c["poles"]);
                let poles: Vec<Pnt2d> = pv.chunks(2).map(|p| Pnt2d::new(p[0], p[1])).collect();
                let bz = Arc::new(Curve2d::Bezier(BezierCurve2d::new(poles).unwrap()));
                let rp = fv(&c["rot_p"]);
                let mut tr = Trsf2d::default();
                tr.set_rotation(&Pnt2d::new(rp[0], rp[1]), f(&c["ang"]));
                let mut cf = 0.0;
                let mut cl = 1.0;
                let res = sbe.transform_pcurve(&bz, &tr, f(&c["ufact"]), &mut cf, &mut cl).unwrap();
                let rp0 = res.value(cf).unwrap();
                let rpm = res.value(0.5 * (cf + cl)).unwrap();
                let rp1 = res.value(cl).unwrap();
                agr.check_all(
                    "transform_pcurve_bezier",
                    &[cf, cl, rp0.x(), rp0.y(), rpm.x(), rpm.y(), rp1.x(), rp1.y()],
                    &fv(&c["out"]),
                );
            }
            "transform_pcurve_err" => {
                // OCCT's release libTKShHealing.so is compiled with No_Exception, so
                // gp_Dir2d(0, 0) in TransformPCurve is compiled out (NaN); Rust returns Err.
                let l2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(
                    Pnt2d::new(1.0, 2.0),
                    Dir2d::new(1.0, 0.0).unwrap(),
                )));
                let tr = Trsf2d::default();
                let mut cf = 1.0;
                let mut cl = 1.0;
                let _occt_e = c["e"].as_i64().unwrap();
                assert!(sbe.transform_pcurve(&l2d, &tr, 2.0, &mut cf, &mut cl).is_err(), "transform_pcurve_err");
            }
            "make_edge_err" => {
                let l3d = Arc::new(Curve::Line(Line::from_pnt_dir(
                    Pnt::new(0.0, 0.0, 0.0),
                    Dir::new(1.0, 0.0, 0.0).unwrap(),
                )));
                let _occt_e = c["e"].as_i64().unwrap();
                assert!(sbe.make_edge_curve_params(l3d, &Location::default(), 2.0, 2.0).is_err(), "make_edge_err");
            }
            _ => {}
        }
    }
    agr.assert_within("build_transform_pcurve_line", 0);
}

#[test]
fn extend_wire_data_and_reshape() {
    let mut n_wd = 0;
    let mut n_rs = 0;
    for c in golden("shapeanalysis_extend") {
        if c["op"] == "wire_data" {
            let f_sh = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
            let f = Face::try_from(f_sh).unwrap();
            let ew = Explorer::find(f.as_shape(), ShapeEnum::Wire);
            let w = Wire::try_from(ew.current().clone()).unwrap();
            let (mut wd, _) = WireData::from_wire(&w, false, true);
            assert_eq!(wd.nb_edges() as i64, c["nbe"].as_i64().unwrap());
            assert_eq!(wd.nb_non_manifold_edges() as i64, c["nbnm"].as_i64().unwrap());
            let seams = fv(&c["seams"]);
            for i in 1..=wd.nb_edges() {
                assert_eq!(i32::from(wd.is_seam(i)) as f64, seams[(i - 1) as usize]);
            }
            let e1 = wd.edge(1);
            assert_eq!(wd.index(&e1) as i64, c["idx1"].as_i64().unwrap());
            wd.reverse();
            let rev_ori = fv(&c["rev_ori"]);
            for i in 1..=wd.nb_edges() {
                assert_eq!(wd.edge(i).orientation() as i32 as f64, rev_ori[(i - 1) as usize]);
            }
            n_wd += 1;
        } else if c["op"] == "reshape" {
            let box_sh = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
            let ex_f = Explorer::find(&box_sh, ShapeEnum::Face);
            let first_face = ex_f.current().clone();
            let mut rs = ShapeBuildReShape::new();
            rs.remove(&first_face);
            let res = rs.apply(&box_sh, ShapeEnum::Shape);
            let mut nf_before = 0;
            let mut e = Explorer::find(&box_sh, ShapeEnum::Face);
            while e.more() {
                nf_before += 1;
                e.next();
            }
            let mut nf_after = 0;
            let mut e = Explorer::find(&res, ShapeEnum::Face);
            while e.more() {
                nf_after += 1;
                e.next();
            }
            assert_eq!(nf_before, c["nf_before"].as_i64().unwrap());
            assert_eq!(nf_after, c["nf_after"].as_i64().unwrap());
            assert_eq!(i64::from(rs.status(Status::Done3)), c["done3"].as_i64().unwrap());
            assert_eq!(i64::from(rs.status(Status::Done4)), c["done4"].as_i64().unwrap());
            n_rs += 1;
        }
    }
    assert!(n_wd > 0 && n_rs == 1);
}
