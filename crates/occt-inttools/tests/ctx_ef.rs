use std::sync::Arc;

use occt_brepadaptor::BRepAdaptorCurve;
use occt_brepbuilder::{make_face, MakeEdge, MakeFace, MakeVertex};
use occt_geom::{
    BSplineCurve, BSplineSurface, BezierSurface, ConicalSurface, Curve, CylindricalSurface,
    HCurve, HSurface, SphericalSurface, Surface,
};
use occt_gp::{Ax2, Ax3, Circ, Dir, Pln, Pnt, Pnt2d};
use occt_inttools::{BeanFaceIntersector, CommonPrt, Context, EdgeEdge, EdgeFace};
use occt_testkit::{f, fa, golden, Agreement};
use occt_topo::Builder;
use occt_topo::{Edge, Face};

fn make_bspl_curve(y_off: f64, z_scale: f64) -> HCurve {
    let poles = vec![
        Pnt::new(0.0, y_off, -z_scale),
        Pnt::new(1.0, y_off + 0.8, 0.5 * z_scale),
        Pnt::new(2.0, y_off - 0.6, 1.2 * z_scale),
        Pnt::new(3.0, y_off, 1.0 * z_scale),
    ];
    Arc::new(Curve::BSpline(
        BSplineCurve::new(poles, vec![0.0, 1.0], vec![4, 4], 3, false).unwrap(),
    ))
}

fn make_bspl_surface() -> HSurface {
    let mut poles = Vec::with_capacity(16);
    for i in 0..4 {
        for j in 0..4 {
            let x = i as f64;
            let y = j as f64;
            poles.push(Pnt::new(x, y, 0.5 * x.sin() * y.cos()));
        }
    }
    Arc::new(Surface::BSpline(
        BSplineSurface::new(&poles, 4, &[0.0, 1.0], &[0.0, 1.0], &[4, 4], &[4, 4], 3, 3, false, false).unwrap(),
    ))
}

fn make_bez_surface() -> HSurface {
    let mut poles = Vec::with_capacity(9);
    for i in 0..3 {
        for j in 0..3 {
            let x = i as f64;
            let y = j as f64;
            let z = if i == 1 && j == 1 { 1.0 } else { 0.0 };
            poles.push(Pnt::new(x, y, z));
        }
    }
    Arc::new(Surface::Bezier(BezierSurface::new(&poles, 3).unwrap()))
}

fn edge_pts(p1: (f64, f64, f64), p2: (f64, f64, f64)) -> Edge {
    MakeEdge::from_points(&Pnt::new(p1.0, p1.1, p1.2), &Pnt::new(p2.0, p2.1, p2.2))
        .unwrap()
        .edge()
        .unwrap()
        .clone()
}

fn check_cps(ag: &mut Agreement, label: &str, cps: &[CommonPrt], expected: &serde_json::Value) {
    let exp = expected.as_array().unwrap();
    assert_eq!(cps.len(), exp.len(), "{label}.len");
    for (i, (cp, e)) in cps.iter().zip(exp.iter()).enumerate() {
        assert_eq!(cp.shape_type() as i32, e["ty"].as_i64().unwrap() as i32, "{label}[{i}].ty");
        let (r1a, r1b) = cp.range1_bounds();
        ag.check_all(&format!("{label}[{i}].r1"), &[r1a, r1b], &fa::<2>(&e["r1"]));
        let r2s = e["r2"].as_array().unwrap();
        assert_eq!(cp.ranges2().len(), r2s.len(), "{label}[{i}].r2.len");
        for (j, (r2, er2)) in cp.ranges2().iter().zip(r2s.iter()).enumerate() {
            ag.check_all(&format!("{label}[{i}].r2[{j}]"), &[r2.first(), r2.last()], &fa::<2>(er2));
        }
        ag.check(|| format!("{label}[{i}].vp1"), cp.vertex_parameter1(), f(&e["vp1"]));
        ag.check(|| format!("{label}[{i}].vp2"), cp.vertex_parameter2(), f(&e["vp2"]));
        assert_eq!(cp.all_null_flag(), e["null"].as_bool().unwrap(), "{label}[{i}].null");
    }
}

#[test]
fn inttools_ctx_ef_differential() {
    let cases = golden("inttools_ctx_ef");
    let mut ag = Agreement::default();
    let mut ctx = Context::new();

    let pln_xy = make_face::plane(&Pln::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap())));
    let fpln = MakeFace::surface_bounds(&pln_xy, -5.0, 5.0, -5.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone();
    let fcyl = MakeFace::surface_bounds(&Arc::new(Surface::Cylinder(CylindricalSurface::new(Ax3::default(), 2.0).unwrap())), 0.0, std::f64::consts::TAU, -5.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone();
    let fcone = MakeFace::surface_bounds(&Arc::new(Surface::Cone(ConicalSurface::new(Ax3::default(), std::f64::consts::PI / 6.0, 1.0).unwrap())), 0.0, std::f64::consts::TAU, -2.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone();
    let fsph = MakeFace::surface_bounds(&Arc::new(Surface::Sphere(SphericalSurface::new(Ax3::default(), 2.0).unwrap())), 0.0, std::f64::consts::TAU, -std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2, 1e-7).unwrap().face_result().unwrap().clone();
    let fbs = MakeFace::surface(&make_bspl_surface(), 1e-7).unwrap().face_result().unwrap().clone();
    let fbz = MakeFace::surface(&make_bez_surface(), 1e-7).unwrap().face_result().unwrap().clone();

    let l1 = edge_pts((0.0, 0.0, 0.0), (4.0, 0.0, 0.0));
    let l2 = edge_pts((2.0, -2.0, 0.0), (2.0, 2.0, 0.0));
    let l_ov = edge_pts((1.0, 0.0, 0.0), (3.0, 0.0, 0.0));
    let l_part = edge_pts((2.0, 0.0, 0.0), (6.0, 0.0, 0.0));
    let l_skew = edge_pts((2.0, -2.0, 0.5), (2.0, 2.0, 0.5));
    let l_par = edge_pts((0.0, 1.0, 0.0), (4.0, 1.0, 0.0));
    let l_coinc = edge_pts((0.0, 0.0, 0.0), (4.0, 0.0, 0.0));
    let l_fuzz = edge_pts((2.0, -2.0, 0.05), (2.0, 2.0, 0.05));
    let c1 = MakeEdge::curve_params(&MakeEdge::circle(&Circ::new(Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(), 2.0).unwrap()), 0.0, std::f64::consts::PI).unwrap().edge().unwrap().clone();
    let c2 = MakeEdge::curve_params(&MakeEdge::circle(&Circ::new(Ax2::new(Pnt::new(2.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(), 2.0).unwrap()), 0.0, std::f64::consts::PI).unwrap().edge().unwrap().clone();
    let lc_hit = edge_pts((-3.0, 1.0, 0.0), (3.0, 1.0, 0.0));
    let bs1 = MakeEdge::curve(&make_bspl_curve(0.0, 1.0)).unwrap().edge().unwrap().clone();
    let bs2 = edge_pts((1.5, -1.0, 0.5), (1.5, 1.0, 0.5));
    let bs3 = MakeEdge::curve(&make_bspl_curve(0.0, 1.0)).unwrap().edge().unwrap().clone();

    for c in &cases {
        match c["k"].as_str().unwrap() {
            "ctx" => {
                let e = edge_pts((0.0, 0.0, 0.0), (4.0, 0.0, 0.0));
                let (r_on, t1, d1) = ctx.compute_ve(&MakeVertex::new(&Pnt::new(2.0, 0.0, 1e-8)), &e, 0.0).unwrap();
                let (r_off, t2, d2) = ctx.compute_ve(&MakeVertex::new(&Pnt::new(2.0, 0.0, 0.5)), &e, 0.0).unwrap();
                let (r_end, t3, d3) = ctx.compute_ve(&MakeVertex::new(&Pnt::new(4.0, 0.0, 0.0)), &e, 0.0).unwrap();
                assert_eq!(vec![r_on, r_off, r_end], c["ve"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap() as i32).collect::<Vec<_>>());
                ag.check_all("ctx.vet", &[t1, d1, t2, d2, t3, d3], &fa::<6>(&c["vet"]));

                let f4 = MakeFace::surface_bounds(&pln_xy, 0.0, 4.0, 0.0, 4.0, 1e-7).unwrap().face_result().unwrap().clone();
                let (vf_in, u1, v1, df1) = ctx.compute_vf(&MakeVertex::new(&Pnt::new(2.0, 2.0, 1e-8)), &f4, 0.0).unwrap();
                let (vf_out, u2, v2, df2) = ctx.compute_vf(&MakeVertex::new(&Pnt::new(5.0, 2.0, 0.0)), &f4, 0.0).unwrap();
                assert_eq!(vec![vf_in, vf_out], c["vf"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap() as i32).collect::<Vec<_>>());
                ag.check_all("ctx.vfp", &[u1, v1, df1, u2, v2, df2], &fa::<6>(&c["vfp"]));

                let st_in = ctx.state_point_face(&f4, &Pnt2d::new(2.0, 2.0)).unwrap() as i32;
                let st_out = ctx.state_point_face(&f4, &Pnt2d::new(5.0, 2.0)).unwrap() as i32;
                assert_eq!(vec![st_in, st_out], c["st"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap() as i32).collect::<Vec<_>>());

                let fl = vec![
                    ctx.is_point_in_face_2d(&f4, &Pnt2d::new(2.0, 2.0)).unwrap() as i32,
                    ctx.is_point_in_on_face(&f4, &Pnt2d::new(0.0, 2.0)).unwrap() as i32,
                    ctx.is_valid_point_for_face(&Pnt::new(2.0, 2.0, 0.0), &f4, 1e-4).unwrap() as i32,
                    ctx.is_valid_point_for_face(&Pnt::new(2.0, 2.0, 1.0), &f4, 1e-4).unwrap() as i32,
                    ctx.is_infinite_face(&f4).unwrap() as i32,
                ];
                assert_eq!(fl, c["fl"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap() as i32).collect::<Vec<_>>());
                let (umin, umax, vmin, vmax) = ctx.uv_bounds(&f4).unwrap();
                ag.check_all("ctx.uv", &[umin, umax, vmin, vmax], &fa::<4>(&c["uv"]));
            }
            "ee_err" => {
                let mut ee = EdgeEdge::new();
                ee.perform().unwrap();
                assert_eq!(ee.is_done(), c["done"].as_bool().unwrap());
            }
            "ee" => {
                let name = c["name"].as_str().unwrap();
                let (e1, e2, fuzz, qcc) = match name {
                    "ll_cross" => (&l1, &l2, 0.0, false),
                    "ll_overlap" => (&l1, &l_ov, 0.0, false),
                    "ll_partial" => (&l1, &l_part, 0.0, false),
                    "ll_skew" => (&l1, &l_skew, 0.0, false),
                    "ll_parallel" => (&l1, &l_par, 0.0, false),
                    "ll_coinc_qcc" => (&l1, &l_coinc, 0.0, true),
                    "ll_fuzzy" => (&l1, &l_fuzz, 0.1, false),
                    "lc_cross" => (&lc_hit, &c1, 0.0, false),
                    "cc_cross" => (&c1, &c2, 0.0, false),
                    "l_bspl" => (&bs2, &bs1, 0.0, false),
                    "bspl_coinc" => (&bs1, &bs3, 0.0, true),
                    _ => panic!("unknown ee {name}"),
                };
                let mut ee = EdgeEdge::from_edges(e1.clone(), e2.clone());
                ee.set_fuzzy_value(fuzz);
                ee.use_quick_coincidence_check(qcc);
                ee.perform().unwrap();
                assert_eq!(ee.is_done(), c["done"].as_bool().unwrap(), "ee.{name}.done");
                check_cps(&mut ag, &format!("ee.{name}"), ee.common_parts(), &c["cps"]);
            }
            "bfi" => {
                let name = c["name"].as_str().unwrap();
                let (e, face, fuzz): (Edge, &Face, f64) = match name {
                    "l_pln_hit" => (edge_pts((0.0, 0.0, -2.0), (0.0, 0.0, 2.0)), &fpln, 0.0),
                    "l_pln_in" => (edge_pts((-1.0, 1.0, 0.0), (2.0, 1.0, 0.0)), &fpln, 0.0),
                    "l_pln_par" => (edge_pts((-1.0, 1.0, 1.0), (2.0, 1.0, 1.0)), &fpln, 0.0),
                    "l_pln_fuzz" => (edge_pts((-1.0, 1.0, 1.0), (2.0, 1.0, 1.0)), &fpln, 2.2),
                    "l_cyl_hit" => (edge_pts((-4.0, 0.0, 0.0), (4.0, 0.0, 0.0)), &fcyl, 0.0),
                    "l_cyl_tan" => (edge_pts((2.0, -3.0, 0.0), (2.0, 3.0, 0.0)), &fcyl, 0.0),
                    "l_sph_hit" => (edge_pts((0.0, 0.0, -2.0), (0.0, 0.0, 2.0)), &fsph, 0.0),
                    "c_pln_hit" => {
                        let circ = Circ::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap()), 2.0).unwrap();
                        (MakeEdge::curve_params(&MakeEdge::circle(&circ), 0.0, std::f64::consts::PI).unwrap().edge().unwrap().clone(), &fpln, 0.0)
                    }
                    "bs_bs_hit" => (MakeEdge::curve(&make_bspl_curve(1.5, 1.0)).unwrap().edge().unwrap().clone(), &fbs, 0.0),
                    "l_bz_hit" => (edge_pts((1.0, 1.0, -1.0), (1.0, 1.0, 2.0)), &fbz, 0.0),
                    _ => panic!("unknown bfi {name}"),
                };
                let bac = BRepAdaptorCurve::new(&e).unwrap();
                let bas = occt_brepadaptor::BRepAdaptorSurface::new(face, true).unwrap();
                let mut bfi = BeanFaceIntersector::new();
                bfi.init_adaptors(bac.clone(), bas, 1e-7 + fuzz * 0.5, 1e-7 + fuzz * 0.5).unwrap();
                bfi.set_bean_parameters(bac.first_parameter(), bac.last_parameter());
                bfi.perform(&mut ctx).unwrap();
                assert_eq!(bfi.is_done(), c["done"].as_bool().unwrap(), "bfi.{name}.done");
                let rs = c["rs"].as_array().unwrap();
                assert_eq!(bfi.result().len(), rs.len(), "bfi.{name}.len");
                for (i, (r, er)) in bfi.result().iter().zip(rs.iter()).enumerate() {
                    ag.check_all(&format!("bfi.{name}[{i}]"), &[r.first(), r.last()], &fa::<2>(er));
                }
            }
            "ef_err" => {
                let b = Builder;
                let e_deg = b.make_edge_empty();
                b.degenerated(&e_deg, true).unwrap();
                let mut ef = EdgeFace::new();
                ef.set_edge(e_deg);
                ef.set_face(fpln.clone());
                ef.perform(&mut ctx).unwrap();
                assert_eq!(ef.is_done(), c["done"].as_bool().unwrap());
                assert_eq!(ef.error_status(), c["err"].as_i64().unwrap() as i32);
            }
            "ef" => {
                let name = c["name"].as_str().unwrap();
                let (e, face, fuzz): (Edge, &Face, f64) = match name {
                    "l_pln_hit" => (edge_pts((1.0, 1.0, -2.0), (1.0, 1.0, 2.0)), &fpln, 0.0),
                    "l_pln_in" => (edge_pts((-1.0, 1.0, 0.0), (2.0, 1.0, 0.0)), &fpln, 0.0),
                    "l_pln_par_miss" => (edge_pts((-1.0, 1.0, 1.0), (2.0, 1.0, 1.0)), &fpln, 0.0),
                    "l_cyl_hit" => (edge_pts((-4.0, 0.0, 0.0), (4.0, 0.0, 0.0)), &fcyl, 0.0),
                    "l_cyl_tan" => (edge_pts((2.0, -3.0, 0.0), (2.0, 3.0, 0.0)), &fcyl, 0.0),
                    "l_cone_hit" => (edge_pts((-4.0, 0.0, 1.0), (4.0, 0.0, 1.0)), &fcone, 0.0),
                    "l_sph_hit" => (edge_pts((0.0, 0.0, -4.0), (0.0, 0.0, 4.0)), &fsph, 0.0),
                    "c_pln_hit" => {
                        let circ = Circ::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap()), 2.0).unwrap();
                        (MakeEdge::curve_params(&MakeEdge::circle(&circ), 0.0, std::f64::consts::PI).unwrap().edge().unwrap().clone(), &fpln, 0.0)
                    }
                    "bs_pln_hit" => (MakeEdge::curve(&make_bspl_curve(0.0, 1.0)).unwrap().edge().unwrap().clone(), &fpln, 0.0),
                    "bs_bs_hit" => (MakeEdge::curve(&make_bspl_curve(1.5, 1.0)).unwrap().edge().unwrap().clone(), &fbs, 0.0),
                    "l_pln_fuzz" => (edge_pts((1.0, 1.0, 0.05), (3.0, 1.0, 0.05)), &fpln, 0.2),
                    _ => panic!("unknown ef {name}"),
                };
                let bac = BRepAdaptorCurve::new(&e).unwrap();
                let mut ef = EdgeFace::new();
                ef.set_edge(e);
                ef.set_face(face.clone());
                ef.set_range_bounds(bac.first_parameter(), bac.last_parameter());
                ef.set_fuzzy_value(fuzz);
                ef.perform(&mut ctx).unwrap();
                assert_eq!(ef.is_done(), c["done"].as_bool().unwrap(), "ef.{name}.done");
                assert_eq!(ef.error_status(), c["err"].as_i64().unwrap() as i32, "ef.{name}.err");
                check_cps(&mut ag, &format!("ef.{name}"), ef.common_parts(), &c["cps"]);
            }
            other => panic!("unexpected case {other}"),
        }
    }
    ag.assert_within("inttools_ctx_ef", 0);
}

#[test]
fn edge_face_circle_plane_splits_near_tangent_crossings() {
    // Torus seam circle of radius 2 centered at (6, 0, 0) in XZ plane, cut by plane x = 4 + 1e-9:
    // the two transverse crossings near v = pi are separated by ~1.26e-4 mm >> 2 * tol and must
    // remain two distinct Vertex common parts.
    let circ = Circ::new(
        Ax2::new(
            Pnt::new(6.0, 0.0, 0.0),
            Dir::new(0.0, -1.0, 0.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap(),
        2.0,
    )
    .unwrap();
    let edge = MakeEdge::curve(&MakeEdge::circle(&circ))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let pln: HSurface = Arc::new(Surface::Plane(occt_geom::Plane::new(
        Ax3::new(
            Pnt::new(4.0 + 1e-9, 0.0, 0.0),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
            Dir::new(0.0, 1.0, 0.0).unwrap(),
        )
        .unwrap(),
    )));
    let face = MakeFace::surface_bounds(&pln, -10.0, 10.0, -10.0, 10.0, 1e-7)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let mut ctx = Context::new();
    let bac = BRepAdaptorCurve::new(&edge).unwrap();
    let mut ef = EdgeFace::new();
    ef.set_edge(edge);
    ef.set_face(face);
    ef.set_range_bounds(bac.first_parameter(), bac.last_parameter());
    ef.perform(&mut ctx).unwrap();
    assert!(ef.is_done());
    assert_eq!(
        ef.common_parts().len(),
        2,
        "expected 2 split crossings, got {:?}",
        ef.common_parts().len()
    );
    for cp in ef.common_parts() {
        assert_eq!(cp.shape_type(), occt_topo::ShapeEnum::Vertex);
    }
    let t0 = occt_inttools::tools::Tools::vertex_parameter(&ef.common_parts()[0]);
    let t1 = occt_inttools::tools::Tools::vertex_parameter(&ef.common_parts()[1]);
    assert!((t1 - t0).abs() > 5e-5, "crossings collapsed: t0={t0} t1={t1}");
}
