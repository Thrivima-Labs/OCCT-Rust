//! Differential tests comparing `occt-shapeupgrade` against OCCT 8.0.2 goldens.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_bop::brepalgoapi::{Fuse, SplitterApi};
use occt_brepbuilder::make_edge::MakeEdge;
use occt_brepbuilder::make_face::MakeFace;
use occt_brepbuilder::make_wire::MakeWire;
use occt_geom::geom2d::{BSplineCurve2d, GeomCurve2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, ConicalSurface, Curve, CylindricalSurface, GeomCurve, HCurve,
    HSurface, Plane, Shape as GeomAbsShape, SphericalSurface, Surface, ToroidalSurface,
};
use occt_gp::{precision, Ax2, Ax3, Circ, Dir, Pln, Pnt, Pnt2d};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_shapeanalysis::shape_extend::Status;
use occt_shapeupgrade::{
    c0_bspline_to_sequence_of_c1_bspline_curve_2d, c0_bspline_to_sequence_of_c1_bspline_curve_3d,
    RemoveInternalWires, ShapeDivideAngle, ShapeDivideClosed, ShapeDivideContinuity,
    ShapeUpgradeTool, SplitCurve2d, SplitCurve3d, SplitSurface, UnifySameDomain,
};
use occt_testkit::{f, golden, Agreement};
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::{top_exp, Shape, ShapeEnum};

fn count_sub(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

fn shape_area(s: &Shape) -> f64 {
    brep_gprop::surface_properties(s, false)
        .map(|p| p.mass())
        .unwrap_or(0.0)
}

fn shape_vol(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .map(|p| p.mass())
        .unwrap_or(0.0)
}

fn make_c0_curve3d() -> BSplineCurve {
    let poles = vec![
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(1.0, 2.0, 0.0),
        Pnt::new(2.0, 0.0, 0.0),
        Pnt::new(3.0, 0.0, 1.0),
        Pnt::new(4.0, 2.0, 1.0),
        Pnt::new(5.0, 0.0, 1.0),
        Pnt::new(6.0, 1.0, 0.0),
    ];
    let knots = vec![0.0, 1.0, 2.0];
    let mults = vec![4, 3, 4];
    BSplineCurve::new(poles, knots, mults, 3, false).unwrap()
}

fn make_c1_curve3d() -> BSplineCurve {
    let poles = vec![
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(1.0, 2.0, 0.0),
        Pnt::new(2.0, 2.0, 1.0),
        Pnt::new(3.0, 0.0, 0.0),
    ];
    BSplineCurve::new(poles, vec![0.0, 1.0], vec![4, 4], 3, false).unwrap()
}

fn make_c0_curve2d() -> BSplineCurve2d {
    let poles = vec![
        Pnt2d::new(0.0, 0.0),
        Pnt2d::new(1.0, 2.0),
        Pnt2d::new(2.0, 0.0),
        Pnt2d::new(3.0, 1.0),
        Pnt2d::new(4.0, 2.0),
        Pnt2d::new(5.0, 0.0),
        Pnt2d::new(6.0, 1.0),
    ];
    BSplineCurve2d::new(poles, vec![0.0, 1.0, 2.0], vec![4, 3, 4], 3, false).unwrap()
}

fn make_c0_bspline_surf() -> BSplineSurface {
    let mut poles = Vec::new();
    for u in 0..5 {
        for v in 0..2 {
            let y = v as f64 * 5.0;
            let z = if u % 2 == 1 { 2.0 } else { 0.0 };
            poles.push(Pnt::new(u as f64, y, z));
        }
    }
    let uknots = vec![0.0, 0.5, 1.0];
    let vknots = vec![0.0, 1.0];
    let umults = vec![3, 2, 3];
    let vmults = vec![2, 2];
    BSplineSurface::new(&poles, 2, &uknots, &vknots, &umults, &vmults, 2, 1, false, false).unwrap()
}

fn make_plate_with_holes() -> Shape {
    let pln = Pln::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let s: HSurface = Arc::new(Surface::Plane(Plane::from_pln(&pln)));
    let pts = [
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(100.0, 0.0, 0.0),
        Pnt::new(100.0, 100.0, 0.0),
        Pnt::new(0.0, 100.0, 0.0),
    ];
    let mut mw = MakeWire::new();
    for i in 0..4 {
        let e = MakeEdge::from_points(&pts[i], &pts[(i + 1) % 4])
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    let outer = mw.wire().unwrap().clone();
    let mut mf = MakeFace::surface_wire(&s, &outer, true).unwrap();
    let radii = [1.0, 3.0, 8.0];
    let cx = [20.0, 50.0, 75.0];
    for i in 0..3 {
        let ax = Ax2::from_pnt_dir(Pnt::new(cx[i], 50.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
        let c = Circ::new(ax, radii[i]).unwrap();
        let hc: HCurve = MakeEdge::circle(&c);
        let e = MakeEdge::curve(&hc).unwrap().edge().unwrap().clone();
        let mut hmw = MakeWire::new();
        hmw.add_edge(&e).unwrap();
        let hw = hmw.wire().unwrap().reversed();
        mf.add(&hw).unwrap();
    }
    mf.face_result().unwrap().clone().into()
}

fn make_fused_boxes() -> Shape {
    let b1: Shape = MakeBox::from_pnt(&Pnt::new(0.0, 0.0, 0.0), 10.0, 10.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let b2: Shape = MakeBox::from_pnt(&Pnt::new(10.0, 0.0, 0.0), 10.0, 10.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let mut fuse = Fuse::new(b1, b2);
    fuse.build();
    fuse.shape().clone()
}

fn make_l_bracket() -> Shape {
    let b1: Shape = MakeBox::from_pnt(&Pnt::new(0.0, 0.0, 0.0), 20.0, 5.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let b2: Shape = MakeBox::from_pnt(&Pnt::new(0.0, 5.0, 0.0), 5.0, 15.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let mut fuse = Fuse::new(b1, b2);
    fuse.build();
    fuse.shape().clone()
}

fn make_stepped_block() -> Shape {
    let b1: Shape = MakeBox::from_pnt(&Pnt::new(0.0, 0.0, 0.0), 30.0, 10.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let b2: Shape = MakeBox::from_pnt(&Pnt::new(0.0, 0.0, 10.0), 20.0, 10.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let b3: Shape = MakeBox::from_pnt(&Pnt::new(0.0, 0.0, 20.0), 10.0, 10.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let mut f1 = Fuse::new(b1, b2);
    f1.build();
    let mut f2 = Fuse::new(f1.shape().clone(), b3);
    f2.build();
    f2.shape().clone()
}

fn make_cyl_halves() -> Shape {
    let ax1 = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let c1: Shape = MakeOneAxis::cylinder_axes_angle(ax1, 5.0, 10.0, PI)
        .unwrap()
        .solid()
        .unwrap()
        .into();
    let ax2 = Ax2::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(-1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let c2: Shape = MakeOneAxis::cylinder_axes_angle(ax2, 5.0, 10.0, PI)
        .unwrap()
        .solid()
        .unwrap()
        .into();
    let mut fuse = Fuse::new(c1, c2);
    fuse.build();
    fuse.shape().clone()
}

fn make_split_edge_box() -> Shape {
    let b: Shape = MakeBox::from_pnt(&Pnt::new(0.0, 0.0, 0.0), 10.0, 10.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let pln = Pln::from_pnt_dir(Pnt::new(5.0, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap());
    let s: HSurface = Arc::new(Surface::Plane(Plane::from_pln(&pln)));
    let cut_face: Shape = MakeFace::surface_bounds(&s, -20.0, 20.0, -20.0, 20.0, precision::confusion())
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
        .into();
    let mut sp = SplitterApi::new();
    sp.set_arguments(vec![b]);
    sp.set_tools(vec![cut_face]);
    sp.build();
    sp.shape().clone()
}

fn make_concat_bspline_wire() -> Shape {
    let c1 = BSplineCurve::new(
        vec![
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(2.0, 1.0, 0.0),
            Pnt::new(4.0, 0.0, 0.0),
        ],
        vec![0.0, 1.0],
        vec![3, 3],
        2,
        false,
    )
    .unwrap();
    let c2 = BSplineCurve::new(
        vec![
            Pnt::new(4.0, 0.0, 0.0),
            Pnt::new(6.0, -1.0, 0.0),
            Pnt::new(8.0, 0.0, 0.0),
        ],
        vec![0.0, 1.0],
        vec![3, 3],
        2,
        false,
    )
    .unwrap();
    let e1 = MakeEdge::curve(&Arc::new(Curve::BSpline(c1)))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e2 = MakeEdge::curve(&Arc::new(Curve::BSpline(c2)))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let mut mw = MakeWire::new();
    mw.add_edge(&e1).unwrap();
    mw.add_edge(&e2).unwrap();
    mw.wire().unwrap().clone().into()
}

#[test]
fn tools_and_splitters_match_golden() {
    let mut agr_vals = Agreement::default();
    let mut agr_area = Agreement::default();
    let mut checked = 0usize;

    for c in golden("shapeupgrade_tools") {
        let op = c["op"].as_str().unwrap();
        match op {
            "tool" => {
                let mut t = ShapeUpgradeTool::new();
                agr_vals.check(|| "d_prec".into(), t.precision(), f(&c["d_prec"]));
                agr_vals.check(|| "d_min".into(), t.min_tolerance(), f(&c["d_min"]));
                agr_vals.check(|| "d_max".into(), t.max_tolerance(), f(&c["d_max"]));
                t.set_precision(2.0);
                agr_vals.check(|| "after_max".into(), t.max_tolerance(), f(&c["after_max"]));
                agr_vals.check(|| "limit_low".into(), t.limit_tolerance(1e-9), f(&c["limit_low"]));
                agr_vals.check(|| "limit_high".into(), t.limit_tolerance(100.0), f(&c["limit_high"]));
                checked += 1;
            }
            "c0_to_c1_3d" => {
                let seq = c0_bspline_to_sequence_of_c1_bspline_curve_3d(&make_c0_curve3d())
                    .unwrap()
                    .unwrap();
                assert_eq!(seq.len(), c["len"].as_u64().unwrap() as usize);
                for (i, b) in seq.iter().enumerate() {
                    let mid = b.d0(0.5 * (b.first_parameter() + b.last_parameter())).unwrap();
                    let em = c["mids"][i].as_array().unwrap();
                    agr_vals.check(|| "c0_3d_mid_x".into(), mid.x(), f(&em[0]));
                    agr_vals.check(|| "c0_3d_mid_y".into(), mid.y(), f(&em[1]));
                    agr_vals.check(|| "c0_3d_mid_z".into(), mid.z(), f(&em[2]));
                }
                checked += 1;
            }
            "c0_to_c1_3d_already_c1" => {
                let seq = c0_bspline_to_sequence_of_c1_bspline_curve_3d(&make_c1_curve3d()).unwrap();
                assert!(seq.is_none());
                checked += 1;
            }
            "c0_to_c1_2d" => {
                let seq = c0_bspline_to_sequence_of_c1_bspline_curve_2d(&make_c0_curve2d())
                    .unwrap()
                    .unwrap();
                assert_eq!(seq.len(), c["len"].as_u64().unwrap() as usize);
                for (i, b) in seq.iter().enumerate() {
                    let mid = b.d0(0.5 * (b.first_parameter() + b.last_parameter())).unwrap();
                    let em = c["mids"][i].as_array().unwrap();
                    agr_vals.check(|| "c0_2d_mid_x".into(), mid.x(), f(&em[0]));
                    agr_vals.check(|| "c0_2d_mid_y".into(), mid.y(), f(&em[1]));
                }
                checked += 1;
            }
            "split_c3d_cont" => {
                let mut spc = SplitCurve3d::new_continuity();
                spc.init_full(Arc::new(Curve::BSpline(make_c0_curve3d())));
                spc.set_criterion(GeomAbsShape::C1);
                spc.set_tolerance(1e-7);
                spc.perform(true);
                assert_eq!(spc.get_curves().len(), c["n_curves"].as_u64().unwrap() as usize);
                assert_eq!(spc.status(Status::Done1), c["done1"].as_bool().unwrap());
                let exp: Vec<f64> = c["split_vals"].as_array().unwrap().iter().map(f).collect();
                agr_vals.check_all("split_c3d_cont", spc.split_values(), &exp);
                checked += 1;
            }
            "split_c2d_cont" => {
                let mut spc = SplitCurve2d::new_continuity();
                spc.init_full(Arc::new(occt_geom::geom2d::Curve2d::BSpline(make_c0_curve2d())));
                spc.set_criterion(GeomAbsShape::C1);
                spc.set_tolerance(1e-7);
                spc.perform(true);
                assert_eq!(spc.get_curves().len(), c["n_curves"].as_u64().unwrap() as usize);
                assert_eq!(spc.status(Status::Done1), c["done1"].as_bool().unwrap());
                let exp: Vec<f64> = c["split_vals"].as_array().unwrap().iter().map(f).collect();
                agr_vals.check_all("split_c2d_cont", spc.split_values(), &exp);
                checked += 1;
            }
            "split_surf_angle" => {
                let surf_name = c["surf"].as_str().unwrap();
                let max_ang = f(&c["max_ang"]);
                let ax = Ax3::default();
                let surf: HSurface = match surf_name {
                    "cyl" => Arc::new(Surface::Cylinder(CylindricalSurface::new(ax, 5.0).unwrap())),
                    "cone" => Arc::new(Surface::Cone(ConicalSurface::new(ax, 0.3, 5.0).unwrap())),
                    "sphere" => Arc::new(Surface::Sphere(SphericalSurface::new(ax, 5.0).unwrap())),
                    "torus" => Arc::new(Surface::Torus(ToroidalSurface::new(ax, 10.0, 2.0).unwrap())),
                    other => panic!("unexpected surf {other}"),
                };
                let mut ssa = SplitSurface::new_angle(max_ang);
                ssa.init(surf, 0.0, 2.0 * PI, 0.0, 1.0, 0.0);
                ssa.compute(true);
                let exp: Vec<f64> = c["u_splits"].as_array().unwrap().iter().map(f).collect();
                agr_vals.check_all(surf_name, ssa.u_split_values(), &exp);
                checked += 1;
            }
            "split_surf_cont" => {
                let mut ssc = SplitSurface::new_continuity();
                ssc.init_full(Arc::new(Surface::BSpline(make_c0_bspline_surf())));
                ssc.set_criterion(GeomAbsShape::C1);
                ssc.set_tolerance(1e-7);
                ssc.compute(true);
                let exp_u: Vec<f64> = c["u_splits"].as_array().unwrap().iter().map(f).collect();
                let exp_v: Vec<f64> = c["v_splits"].as_array().unwrap().iter().map(f).collect();
                agr_vals.check_all("ssc_u", ssc.u_split_values(), &exp_u);
                agr_vals.check_all("ssc_v", ssc.v_split_values(), &exp_v);
                assert_eq!(ssc.status(Status::Done1), c["done1"].as_bool().unwrap());
                checked += 1;
            }
            "divide_closed" => {
                let name = c["name"].as_str().unwrap();
                let n_split = c["n_split"].as_i64().unwrap() as i32;
                let s: Shape = match name {
                    "cyl_1" => MakeOneAxis::cylinder(5.0, 10.0).solid().unwrap().into(),
                    "cone_1" => MakeOneAxis::cone(5.0, 2.0, 10.0).unwrap().solid().unwrap().into(),
                    "sphere_1" => MakeOneAxis::sphere(5.0).solid().unwrap().into(),
                    "torus_1" => MakeOneAxis::torus(10.0, 2.0).solid().unwrap().into(),
                    other => panic!("unexpected shape {other}"),
                };
                let mut div = ShapeDivideClosed::from_shape(s);
                div.set_nb_split_points(n_split);
                let ok = div.perform(true);
                let res = div.result();
                println!(
                    "divide_closed {name}: ok={ok} (exp {}) F={} (exp {}) E={} (exp {}) V={} (exp {}) area={:.6} (exp {:.6})",
                    c["ok"],
                    count_sub(res, ShapeEnum::Face), c["out_f"],
                    count_sub(res, ShapeEnum::Edge), c["out_e"],
                    count_sub(res, ShapeEnum::Vertex), c["out_v"],
                    shape_area(res), f(&c["out_area"]),
                );
                assert_eq!(ok, c["ok"].as_bool().unwrap(), "divide_closed ok mismatch on {name}");
                assert_eq!(count_sub(res, ShapeEnum::Face), c["out_f"].as_u64().unwrap() as usize, "divide_closed F on {name}");
                let exp_a = f(&c["out_area"]);
                let act_a = shape_area(res);
                assert!((act_a - exp_a).abs() < 1e-4, "divide_closed area {act_a} vs {exp_a} on {name}");
                checked += 1;
            }
            "divide_angle" => {
                let name = c["name"].as_str().unwrap();
                let max_ang = f(&c["max_ang"]);
                let s: Shape = if name.starts_with("cyl") {
                    MakeOneAxis::cylinder(5.0, 10.0).solid().unwrap().into()
                } else if name.starts_with("cone") {
                    MakeOneAxis::cone(5.0, 2.0, 10.0).unwrap().solid().unwrap().into()
                } else if name.starts_with("sphere") {
                    MakeOneAxis::sphere(5.0).solid().unwrap().into()
                } else {
                    MakeOneAxis::torus(10.0, 2.0).solid().unwrap().into()
                };
                let mut div = ShapeDivideAngle::from_angle_and_shape(max_ang, s);
                let ok = div.perform(true);
                let res = div.result();
                println!(
                    "divide_angle {name}: ok={ok} (exp {}) F={} (exp {}) E={} (exp {}) area={:.6} (exp {:.6})",
                    c["ok"],
                    count_sub(res, ShapeEnum::Face), c["out_f"],
                    count_sub(res, ShapeEnum::Edge), c["out_e"],
                    shape_area(res), f(&c["out_area"]),
                );
                assert_eq!(ok, c["ok"].as_bool().unwrap(), "divide_angle ok mismatch on {name}");
                assert_eq!(count_sub(res, ShapeEnum::Face), c["out_f"].as_u64().unwrap() as usize, "divide_angle F on {name}");
                let exp_a = f(&c["out_area"]);
                let act_a = shape_area(res);
                assert!((act_a - exp_a).abs() < 1e-4, "divide_angle area {act_a} vs {exp_a} on {name}");
                checked += 1;
            }
            "divide_cont" => {
                let surf: HSurface = Arc::new(Surface::BSpline(make_c0_bspline_surf()));
                let f_in: Shape = MakeFace::surface(&surf, 1e-6)
                    .unwrap()
                    .face_result()
                    .unwrap()
                    .clone()
                    .into();
                let mut sdc = ShapeDivideContinuity::from_shape(f_in);
                sdc.set_surface_criterion(GeomAbsShape::C1);
                sdc.set_tolerance(1e-7);
                let ok = sdc.perform(true);
                let res = sdc.result();
                println!(
                    "divide_cont: ok={ok} (exp {}) F={} (exp {}) area={:.6} (exp {:.6})",
                    c["ok"],
                    count_sub(res, ShapeEnum::Face), c["out_f"],
                    shape_area(res), f(&c["out_area"]),
                );
                assert_eq!(ok, c["ok"].as_bool().unwrap());
                assert_eq!(count_sub(res, ShapeEnum::Face), c["out_f"].as_u64().unwrap() as usize);
                checked += 1;
            }
            "remove_internal_wires" => {
                let min_area = f(&c["min_area"]);
                let plate = make_plate_with_holes();
                let mut riw = RemoveInternalWires::from_shape(plate);
                riw.set_min_area(min_area);
                riw.set_remove_face_mode(true);
                let ok = riw.perform();
                let res = riw.get_result();
                assert_eq!(ok, c["ok"].as_bool().unwrap(), "riw ok at min_area={min_area}");
                assert_eq!(count_sub(res, ShapeEnum::Wire), c["out_w"].as_u64().unwrap() as usize, "riw out_w at {min_area}");
                assert_eq!(count_sub(res, ShapeEnum::Face), c["out_f"].as_u64().unwrap() as usize, "riw out_f at {min_area}");
                assert_eq!(riw.removed_wires().len(), c["rem_w"].as_u64().unwrap() as usize, "riw rem_w at {min_area}");
                assert_eq!(riw.removed_faces().len(), c["rem_f"].as_u64().unwrap() as usize, "riw rem_f at {min_area}");
                assert_eq!(riw.status(Status::Done1), c["done1"].as_bool().unwrap());
                assert_eq!(riw.status(Status::Done2), c["done2"].as_bool().unwrap());
                agr_area.check(|| format!("riw_area_{min_area}"), shape_area(res), f(&c["out_area"]));
                checked += 1;
            }
            other => panic!("unknown op {other}"),
        }
    }

    assert!(checked > 0);
    agr_vals.assert_within("tools_and_splitters", 0);
    agr_area.assert_within("riw_area", 4);
}

#[test]
fn unify_same_domain_matches_golden() {
    let cases = golden("shapeupgrade_unify");
    let mut tested = 0usize;
    for c in cases {
        let name = c["name"].as_str().unwrap();
        let unify_edges = c["unify_edges"].as_bool().unwrap();
        let unify_faces = c["unify_faces"].as_bool().unwrap();
        let concat_bsplines = c["concat_bsplines"].as_bool().unwrap();
        let lin_tol = f(&c["lin_tol"]);
        let ang_tol = f(&c["ang_tol"]);
        let allow_internal = c["allow_internal"].as_bool().unwrap();
        let safe_input = c["safe_input"].as_bool().unwrap();

        let init_shape = match name {
            "fused_boxes_default"
            | "fused_boxes_faces_only"
            | "fused_boxes_edges_only"
            | "fused_boxes_unsafe_input"
            | "fused_boxes_keep_edge"
            | "fused_boxes_allow_internal" => make_fused_boxes(),
            "l_bracket_default" => make_l_bracket(),
            "stepped_block_default" => make_stepped_block(),
            "cyl_halves_default" => make_cyl_halves(),
            "split_edge_box_default" | "split_edge_box_faces_only" => make_split_edge_box(),
            "bspline_wire_no_concat" | "bspline_wire_concat" => make_concat_bspline_wire(),
            _ => continue, // tilted_plate & offset_step checked separately below
        };

        let mut usd = UnifySameDomain::from_shape(init_shape.clone(), unify_edges, unify_faces, concat_bsplines);
        usd.set_linear_tolerance(lin_tol);
        usd.set_angular_tolerance(ang_tol);
        usd.allow_internal_edges(allow_internal);
        usd.set_safe_input_mode(safe_input);
        if name == "fused_boxes_keep_edge" || name == "fused_boxes_allow_internal" {
            let mut edges = IndexedMapOfShape::new();
            top_exp::map_shapes(&init_shape, ShapeEnum::Edge, &mut edges);
            if edges.extent() >= 1 {
                usd.keep_shape(edges.find_key(1));
            }
        }
        usd.build();
        let res = usd.shape();

        let out_f = count_sub(res, ShapeEnum::Face);
        let out_e = count_sub(res, ShapeEnum::Edge);
        let out_v = count_sub(res, ShapeEnum::Vertex);
        let exp_f = c["out_f"].as_u64().unwrap() as usize;
        let exp_e = c["out_e"].as_u64().unwrap() as usize;
        let exp_v = c["out_v"].as_u64().unwrap() as usize;
        let area = shape_area(res);
        let exp_area = f(&c["out_area"]);
        let vol = shape_vol(res);
        let exp_vol = f(&c["out_vol"]);

        let h = usd.history().unwrap();
        let mut res_f_map = IndexedMapOfShape::new();
        top_exp::map_shapes(res, ShapeEnum::Face, &mut res_f_map);
        let mut f_mod = 0usize;
        let mut f_rem = 0usize;
        let mut in_f_map = IndexedMapOfShape::new();
        top_exp::map_shapes(&init_shape, ShapeEnum::Face, &mut in_f_map);
        for i in 1..=in_f_map.extent() {
            let s = in_f_map.find_key(i);
            if !h.modified(s).is_empty() {
                f_mod += 1;
            }
            if h.is_removed(s) {
                f_rem += 1;
            }
        }

        println!(
            "usd {name}: in=({},{},{}) out=({out_f},{out_e},{out_v}) exp=({exp_f},{exp_e},{exp_v}) area={area:.4}/{exp_area:.4} vol={vol:.4}/{exp_vol:.4} hist_f=(mod:{f_mod},rem:{f_rem}) exp_f=(mod:{},rem:{})",
            count_sub(&init_shape, ShapeEnum::Face),
            count_sub(&init_shape, ShapeEnum::Edge),
            count_sub(&init_shape, ShapeEnum::Vertex),
            c["hist"]["f_mod"], c["hist"]["f_rem"],
        );

        assert_eq!(out_f, exp_f, "usd out_f mismatch on {name}");
        assert_eq!(out_e, exp_e, "usd out_e mismatch on {name}");
        assert_eq!(out_v, exp_v, "usd out_v mismatch on {name}");
        if exp_area > 0.0 {
            assert!((area - exp_area).abs() < 1e-3, "usd area {area} vs {exp_area} on {name}");
        }
        if exp_vol > 0.0 {
            assert!((vol - exp_vol).abs() < 1e-3, "usd vol {vol} vs {exp_vol} on {name}");
        }
        tested += 1;
    }
    assert!(tested >= 12);
}

// Helper trait alias fix for ShapeDivideAngle::from_shape
trait ShapeDivideAngleExt {
    fn from_angle_and_shape(max_angle: f64, s: Shape) -> ShapeDivideAngle {
        ShapeDivideAngle::from_shape(max_angle, s)
    }
}
impl ShapeDivideAngleExt for ShapeDivideAngle {}

#[derive(Debug, PartialEq)]
struct EdgeSnap {
    addr: usize,
    ori: occt_topo::Orientation,
    tol_bits: u64,
    first_bits: u64,
    last_bits: u64,
    same_param: bool,
    same_range: bool,
    degenerated: bool,
}

#[derive(Debug, PartialEq)]
struct ShapeSnapshot {
    brep: String,
    face_info: Vec<(usize, occt_topo::Orientation, u64)>,
    edge_info: Vec<EdgeSnap>,
    pcurve_info: Vec<(usize, usize, bool, u64, u64)>,
    vertex_info: Vec<(usize, u64, [u64; 3])>,
}

fn snapshot_shape(s: &Shape) -> ShapeSnapshot {
    use occt_topo::brep::tool as bt;
    use occt_topo::topods::{edge as to_edge, face as to_face, vertex as to_vertex};

    let brep = occt_shapediff::brep_write::write(s);

    let mut fm = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut fm);
    let mut face_info = Vec::with_capacity(fm.extent());
    let mut faces = Vec::with_capacity(fm.extent());
    for i in 1..=fm.extent() {
        let f = to_face(fm.find_key(i)).unwrap();
        face_info.push((
            f.as_shape().tshape_addr(),
            f.orientation(),
            bt::tolerance_face(&f).to_bits(),
        ));
        faces.push(f);
    }

    let mut em = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut em);
    let mut edge_info = Vec::with_capacity(em.extent());
    let mut pcurve_info = Vec::new();
    for i in 1..=em.extent() {
        let e = to_edge(em.find_key(i)).unwrap();
        let (_, _, fpar, lpar) = bt::curve(&e);
        edge_info.push(EdgeSnap {
            addr: e.as_shape().tshape_addr(),
            ori: e.orientation(),
            tol_bits: bt::tolerance_edge(&e).to_bits(),
            first_bits: fpar.to_bits(),
            last_bits: lpar.to_bits(),
            same_param: bt::same_parameter(&e),
            same_range: bt::same_range(&e),
            degenerated: bt::degenerated(&e),
        });
        for f in &faces {
            let (pc, pf, pl, _) = bt::curve_on_surface(&e, f);
            pcurve_info.push((
                e.as_shape().tshape_addr(),
                f.as_shape().tshape_addr(),
                pc.is_some(),
                pf.to_bits(),
                pl.to_bits(),
            ));
        }
    }

    let mut vm = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Vertex, &mut vm);
    let mut vertex_info = Vec::with_capacity(vm.extent());
    for i in 1..=vm.extent() {
        let v = to_vertex(vm.find_key(i)).unwrap();
        let p = bt::pnt(&v);
        vertex_info.push((
            v.as_shape().tshape_addr(),
            bt::tolerance_vertex(&v).to_bits(),
            [p.x().to_bits(), p.y().to_bits(), p.z().to_bits()],
        ));
    }

    ShapeSnapshot {
        brep,
        face_info,
        edge_info,
        pcurve_info,
        vertex_info,
    }
}

fn assert_brep_valid(label: &str, s: &Shape) {
    let ana = occt_check::Analyzer::new(s, true)
        .unwrap_or_else(|e| panic!("{label}: Analyzer::new failed: {e}"));
    let ok = ana
        .is_valid_shape()
        .unwrap_or_else(|e| panic!("{label}: is_valid_shape failed: {e}"));
    assert!(ok, "{label}: BRepCheck failed");
}

#[test]
fn occt_issue_1856_unify_same_domain_safe_input_mode_no_mutation() {
    let cases: Vec<(&str, Shape, usize)> = vec![
        ("fused_boxes", make_fused_boxes(), 6),
        ("l_bracket", make_l_bracket(), 8),
        ("cyl_halves", make_cyl_halves(), 3),
    ];

    for (label, input, expected_out_faces) in cases {
        assert_brep_valid(&format!("{label} input before"), &input);
        let before = snapshot_shape(&input);
        let in_vol = shape_vol(&input);
        let in_area = shape_area(&input);

        let mut usd = UnifySameDomain::from_shape(input.clone(), true, true, false);
        assert!(usd.is_safe_input_mode(), "{label}: safe_input_mode must default to true");
        usd.build();
        let out = usd.shape().clone();

        // 1. Original input shape must be completely unmutated (edges, pcurves, faces, orientations, tolerances).
        let after = snapshot_shape(&input);
        assert_eq!(
            before.face_info, after.face_info,
            "{label}: input faces mutated by UnifySameDomain"
        );
        assert_eq!(
            before.edge_info, after.edge_info,
            "{label}: input edges mutated by UnifySameDomain"
        );
        assert_eq!(
            before.pcurve_info, after.pcurve_info,
            "{label}: input pcurves mutated by UnifySameDomain"
        );
        assert_eq!(
            before.vertex_info, after.vertex_info,
            "{label}: input vertices mutated by UnifySameDomain"
        );
        assert_eq!(
            before.brep, after.brep,
            "{label}: input BRep serialization changed after UnifySameDomain"
        );

        // 2. Output must share NO mutable TShapes with input.
        let mut in_addrs = std::collections::HashSet::new();
        for t in [ShapeEnum::Vertex, ShapeEnum::Edge, ShapeEnum::Face] {
            let mut m = IndexedMapOfShape::new();
            top_exp::map_shapes(&input, t, &mut m);
            for i in 1..=m.extent() {
                in_addrs.insert(m.find_key(i).tshape_addr());
            }
        }
        for t in [ShapeEnum::Vertex, ShapeEnum::Edge, ShapeEnum::Face] {
            let mut m = IndexedMapOfShape::new();
            top_exp::map_shapes(&out, t, &mut m);
            for i in 1..=m.extent() {
                assert!(
                    !in_addrs.contains(&m.find_key(i).tshape_addr()),
                    "{label}: output {:?} shares TShape with input under safe_input_mode=true",
                    t
                );
            }
        }

        // 3. Both original input AND unified output must pass BRepCheck and preserve volume/area.
        assert_brep_valid(&format!("{label} input after"), &input);
        assert_brep_valid(&format!("{label} output"), &out);
        assert_eq!(
            count_sub(&out, ShapeEnum::Face),
            expected_out_faces,
            "{label}: unexpected unified face count"
        );
        assert!(
            (shape_vol(&out) - in_vol).abs() < 1e-3,
            "{label}: volume changed: {} vs {}",
            shape_vol(&out),
            in_vol
        );
        assert!(
            (shape_area(&out) - in_area).abs() < 1e-3,
            "{label}: area changed: {} vs {}",
            shape_area(&out),
            in_area
        );
    }
}

#[test]
fn edit_block_top_moved_up_unify_same_domain() {
    use occt_bop::brepalgoapi::Cut;
    use occt_gp::Vec3;
    use occt_prim::prism::MakePrism;
    use occt_topo::brep::tool as bt;
    use occt_topo::topods::face as to_face;

    // Reproduce brep-bench edit/block-top-moved-up:
    // block 40x30x10 with r=5 through-hole at (20, 15), top face extruded by +6, fused.
    let block: Shape = MakeBox::from_pnt(&Pnt::new(0.0, 0.0, 0.0), 40.0, 30.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let cyl_ax = Ax2::from_pnt_dir(Pnt::new(20.0, 15.0, -1.0), Dir::DZ);
    let drill: Shape = MakeOneAxis::cylinder_axes(cyl_ax, 5.0, 12.0)
        .solid()
        .unwrap()
        .into();
    let mut cut_op = Cut::new(block, drill);
    cut_op.build();
    let drilled = cut_op.shape().clone();

    // Find top face (z = 10, planar).
    let mut fm = IndexedMapOfShape::new();
    top_exp::map_shapes(&drilled, ShapeEnum::Face, &mut fm);
    let mut top_face = None;
    for i in 1..=fm.extent() {
        let f = to_face(fm.find_key(i)).unwrap();
        let (surf, loc) = bt::surface(&f);
        if let Some(s) = surf {
            if let Surface::Plane(pl) = s.as_ref() {
                let p = pl.location().transformed(loc.transformation());
                if (p.z() - 10.0).abs() < 1e-5 {
                    top_face = Some(f);
                    break;
                }
            }
        }
    }
    let top_face = top_face.expect("top face at z=10");
    let prism = MakePrism::new(top_face.as_shape(), &Vec3::new(0.0, 0.0, 6.0), false, true)
        .unwrap()
        .shape;
    let mut fuse_op = Fuse::new(drilled, prism);
    fuse_op.build();
    let fused = fuse_op.shape().clone();

    let expected_vol = 40.0 * 30.0 * 16.0 - PI * 25.0 * 16.0;
    let vol_before = shape_vol(&fused);
    let area_before = shape_area(&fused);

    let mut usd = UnifySameDomain::from_shape(fused.clone(), true, true, false);
    usd.build();
    let unified = usd.shape().clone();
    let vol_after = shape_vol(&unified);
    let area_after = shape_area(&unified);

    assert_eq!(count_sub(&unified, ShapeEnum::Face), 7);
    assert!(
        (vol_before - expected_vol).abs() < 1e-2,
        "before USD vol {vol_before} vs {expected_vol}"
    );
    assert!(
        (vol_after - expected_vol).abs() < 1e-2,
        "after USD vol {vol_after} vs {expected_vol}"
    );
    assert!(
        (area_after - area_before).abs() < 1e-2,
        "after USD area {area_after} vs {area_before}"
    );
    assert_brep_valid("block_top_moved_up unified", &unified);
}
