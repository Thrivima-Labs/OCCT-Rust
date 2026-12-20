//! Differential tests for BOPDS, BOPTools, and BOPAlgo_Tools against
//! `goldens/bopds_core.json` (OCCT 8.0.2).

use std::sync::Arc;

use occt_bnd::BndBox;
use occt_bopds::bopalgo::tools::AlgoToolsBOP;
use occt_bopds::bopds::{
    CommonBlockHandle, IndexRange, Iterator as BOPDSIterator, IteratorSI as BOPDSIteratorSI, Pair,
    Pave, PaveBlockHandle, DS,
};
use occt_bopds::boptools::{AlgoTools, AlgoTools2D, AlgoTools3D};
use occt_brepbuilder::make_edge::MakeEdge;
use occt_geom::{CylindricalSurface, Plane, Surface};
use occt_gp::{precision, Ax3, Dir, Pnt};
use occt_inttools::{Context, Range};
use occt_prim::api::MakeBox;
use occt_testkit::{fa, golden, Agreement};
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Explorer, Face, ShapeEnum, Shell, Solid};
use serde_json::Value;

fn find_case<'a>(cases: &'a [Value], name: &str) -> &'a Value {
    cases
        .iter()
        .find(|c| c["name"].as_str() == Some(name))
        .unwrap_or_else(|| panic!("missing golden case: {name}"))
}

#[test]
fn bopds_core_matches_occt() {
    let cases = golden("bopds_core");
    let mut rep = Agreement::default();

    // 1. IndexRange
    {
        let c = find_case(&cases, "index_range");
        let r = IndexRange::from_indices(3, 7);
        assert_eq!(r.first(), c["first"].as_i64().unwrap() as i32);
        assert_eq!(r.last(), c["last"].as_i64().unwrap() as i32);
        let exp: Vec<bool> = c["contains"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_bool().unwrap())
            .collect();
        let got: Vec<bool> = (2..=8).map(|i| r.contains(i)).collect();
        assert_eq!(got, exp);
        assert_eq!(r.last() - r.first() + 1, c["nb"].as_i64().unwrap() as i32);
    }

    // 2. Pair
    {
        let c = find_case(&cases, "pair");
        let p1 = Pair::from_indices(2, 5);
        let p2 = Pair::from_indices(5, 2);
        let p3 = Pair::from_indices(2, 6);
        assert_eq!(p1 == p2, c["eq_12"].as_bool().unwrap());
        assert_eq!(p1 == p3, c["eq_13"].as_bool().unwrap());
        assert_eq!(p1 < p2, c["lt_12"].as_bool().unwrap());
        assert_eq!(p2 < p1, c["lt_21"].as_bool().unwrap());
        assert_eq!(p1 < p3, c["lt_13"].as_bool().unwrap());
    }

    // 3. Pave
    {
        let c = find_case(&cases, "pave");
        let a = Pave::from(1, 0.5);
        let b = Pave::from(2, 0.5);
        let cc = Pave::from(1, 0.75);
        assert_eq!(a.is_less(&b), c["less_ab"].as_bool().unwrap());
        assert_eq!(a.is_less(&cc), c["less_ac"].as_bool().unwrap());
        assert_eq!(a.is_equal(&b), c["eq_ab"].as_bool().unwrap());
        assert_eq!(a.is_equal(&a), c["eq_aa"].as_bool().unwrap());
    }

    // 4. PaveBlock & CommonBlock
    {
        let c = find_case(&cases, "pave_common_block");
        let pb = PaveBlockHandle::new();
        {
            let mut m = pb.borrow_mut();
            m.set_pave1(Pave::from(10, 0.0));
            m.set_pave2(Pave::from(20, 1.0));
            m.set_original_edge(5);
            m.set_edge(12);
            m.append_ext_pave(Pave::from(30, 0.5));
        }
        let mut lpb = Vec::new();
        pb.borrow_mut().update(&mut lpb, true);
        let (rf, rl) = pb.borrow().range();
        let er: [f64; 2] = fa(&c["range"]);
        rep.check(|| "pb.range_first".into(), rf, er[0]);
        rep.check(|| "pb.range_last".into(), rl, er[1]);
        assert_eq!(lpb.len() as i64, c["nb_split"].as_i64().unwrap());
        assert_eq!(pb.borrow().has_edge(), c["has_edge"].as_bool().unwrap());
        assert_eq!(
            pb.borrow().contains_parameter(0.5, 1e-7).unwrap_or(-1) as i64,
            c["contains_05"].as_i64().unwrap()
        );
        assert_eq!(
            pb.borrow().contains_parameter(0.2, 1e-7).unwrap_or(-1) as i64,
            c["contains_02"].as_i64().unwrap()
        );
        let cb = CommonBlockHandle::new();
        cb.borrow_mut().add_pave_block(pb.clone());
        cb.borrow_mut().add_face(7);
        cb.borrow_mut().set_tolerance(1.5e-5);
        assert_eq!(cb.borrow().pave_blocks().len() as i64, c["cb_nb_pb"].as_i64().unwrap());
        assert_eq!(cb.borrow().faces().len() as i64, c["cb_nb_f"].as_i64().unwrap());
        rep.check(|| "cb.tol".into(), cb.borrow().tolerance(), c["cb_tol"].as_f64().unwrap());
        assert_eq!(cb.borrow().contains_face(7), c["cb_contains_7"].as_bool().unwrap());
        assert_eq!(cb.borrow().contains_face(8), c["cb_contains_8"].as_bool().unwrap());
    }

    // 5. DS::Init + Iterator + IteratorSI on boxes
    {
        let c = find_case(&cases, "ds_init_iter_boxes");
        let b1 = MakeBox::from_corners(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(1.0, 1.0, 1.0))
            .solid()
            .unwrap()
            .into_shape();
        let b2 = MakeBox::from_corners(&Pnt::new(0.5, 0.5, 0.5), &Pnt::new(1.5, 1.5, 1.5))
            .solid()
            .unwrap()
            .into_shape();
        let mut ds = DS::new();
        ds.set_arguments(vec![b1.clone(), b2]);
        ds.init(precision::confusion());

        assert_eq!(ds.nb_source_shapes() as i64, c["nb_source"].as_i64().unwrap());
        assert_eq!(ds.nb_ranges() as i64, c["nb_ranges"].as_i64().unwrap());

        let (mut nv, mut ne, mut nf, mut nsh, mut nsol) = (0, 0, 0, 0, 0);
        for i in 0..ds.nb_source_shapes() as i32 {
            match ds.shape_info(i).shape_type() {
                ShapeEnum::Vertex => nv += 1,
                ShapeEnum::Edge => ne += 1,
                ShapeEnum::Face => nf += 1,
                ShapeEnum::Shell => nsh += 1,
                ShapeEnum::Solid => nsol += 1,
                _ => {}
            }
        }
        let exp_counts: Vec<i64> = c["counts"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_i64().unwrap())
            .collect();
        assert_eq!(vec![nsol, nsh, nf, ne, nv], exp_counts);
        assert!(ds.shape_info(0).bnd_box().is_void());
        assert!(c["box0"].is_null());

        let mut it = BOPDSIterator::new();
        let mut ctx = Context::new();
        it.prepare(&ds, Some(&mut ctx), false, 0.0);

        let vv = it.collect_pairs(&ds, ShapeEnum::Vertex, ShapeEnum::Vertex);
        let ve = it.collect_pairs(&ds, ShapeEnum::Vertex, ShapeEnum::Edge);
        let ee = it.collect_pairs(&ds, ShapeEnum::Edge, ShapeEnum::Edge);
        let vf = it.collect_pairs(&ds, ShapeEnum::Vertex, ShapeEnum::Face);
        let ef = it.collect_pairs(&ds, ShapeEnum::Edge, ShapeEnum::Face);
        let mut ff = it.collect_pairs(&ds, ShapeEnum::Face, ShapeEnum::Face);
        ff.sort();

        assert_eq!(vv.len() as i64, c["n_vv"].as_i64().unwrap(), "n_vv");
        assert_eq!(ve.len() as i64, c["n_ve"].as_i64().unwrap(), "n_ve");
        assert_eq!(ee.len() as i64, c["n_ee"].as_i64().unwrap(), "n_ee");
        assert_eq!(vf.len() as i64, c["n_vf"].as_i64().unwrap(), "n_vf");
        assert_eq!(ef.len() as i64, c["n_ef"].as_i64().unwrap(), "n_ef");
        assert_eq!(ff.len() as i64, c["n_ff"].as_i64().unwrap(), "n_ff");

        let exp_ff: Vec<(i32, i32)> = c["ff_pairs"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| (p[0].as_i64().unwrap() as i32, p[1].as_i64().unwrap() as i32))
            .collect();
        assert_eq!(ff, exp_ff, "ff_pairs");

        let mut ds_si = DS::new();
        ds_si.set_arguments(vec![b1]);
        ds_si.init(precision::confusion());
        let mut itsi = BOPDSIteratorSI::new();
        itsi.prepare(&ds_si, Some(&mut ctx), false, 0.0);
        let si_ff = itsi.collect_pairs(&ds_si, ShapeEnum::Face, ShapeEnum::Face);
        let si_ee = itsi.collect_pairs(&ds_si, ShapeEnum::Edge, ShapeEnum::Edge);
        assert_eq!(si_ff.len() as i64, c["si_n_ff"].as_i64().unwrap(), "si_n_ff");
        assert_eq!(si_ee.len() as i64, c["si_n_ee"].as_i64().unwrap(), "si_n_ee");
    }

    // 6. AlgoTools unit ops
    {
        let c = find_case(&cases, "algo_tools_unit");
        rep.check(|| "dtol".into(), AlgoTools::d_tolerance(), c["dtol"].as_f64().unwrap());

        let bb = Builder;
        let v1 = bb.make_vertex(&Pnt::new(0.0, 0.0, 0.0), precision::confusion());
        let v2 = bb.make_vertex(&Pnt::new(1e-8, 0.0, 0.0), precision::confusion());
        let v3 = bb.make_vertex(&Pnt::new(0.1, 0.0, 0.0), precision::confusion());
        assert_eq!(AlgoTools::compute_vv(&v1, &v2, 0.0) as i64, c["vv_close"].as_i64().unwrap());
        assert_eq!(AlgoTools::compute_vv(&v1, &v3, 0.0) as i64, c["vv_far"].as_i64().unwrap());
        assert_eq!(AlgoTools::compute_vv(&v1, &v3, 0.2) as i64, c["vv_fuzzy"].as_i64().unwrap());

        let vnew = AlgoTools::make_vertex(&[v1.clone(), v2.clone()]).unwrap();
        let pn = bt::pnt(&vnew);
        let ep: [f64; 3] = fa(&c["make_v_pnt"]);
        rep.check_all("make_v_pnt", &[pn.x(), pn.y(), pn.z()], &ep);
        rep.check(|| "make_v_tol".into(), bt::tolerance_vertex(&vnew), c["make_v_tol"].as_f64().unwrap());

        let me = MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(2.0, 0.0, 0.0)).unwrap();
        let e = me.edge().unwrap();
        let pe = AlgoTools::point_on_edge(e, 0.75).unwrap();
        let epe: [f64; 3] = fa(&c["pnt_on_edge"]);
        rep.check_all("pnt_on_edge", &[pe.x(), pe.y(), pe.z()], &epe);

        let me2 = MakeEdge::from_points(&Pnt::new(0.0, -1.0, 0.0), &Pnt::new(0.0, 1.0, 0.0)).unwrap();
        let e2 = me2.edge().unwrap();
        let sr = AlgoTools::correct_range_ee(e, e2, &Range::new(0.0, 2.0)).unwrap();
        let esr: [f64; 2] = fa(&c["correct_range_ee"]);
        rep.check_all("correct_range_ee", &[sr.first(), sr.last()], &esr);

        let me_micro = MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(1e-9, 0.0, 0.0)).unwrap();
        let e_micro = me_micro.edge().unwrap();
        assert_eq!(AlgoTools::is_micro_edge(e, false), c["is_micro_normal"].as_bool().unwrap());
        assert_eq!(AlgoTools::is_micro_edge(e_micro, false), c["is_micro_tiny"].as_bool().unwrap());

        let bx = MakeBox::from_corners(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(1.0, 1.0, 1.0))
            .solid()
            .unwrap()
            .into_shape();
        let exp_sh = Explorer::new(&bx, ShapeEnum::Shell, ShapeEnum::Shape);
        let sh = Shell::from_shape_unchecked(exp_sh.current().clone());
        let sol = Solid::from_shape_unchecked(bx.clone());
        let sol_rev = Solid::from_shape_unchecked(bx.reversed());
        assert_eq!(AlgoTools::is_open_shell(&sh), c["is_open_box_shell"].as_bool().unwrap());
        assert_eq!(AlgoTools::is_inverted_solid(&sol), c["is_inv_box"].as_bool().unwrap());
        assert_eq!(AlgoTools::is_inverted_solid(&sol_rev), c["is_inv_box_rev"].as_bool().unwrap());
    }

    // 7. AlgoTools2D & AlgoTools3D
    {
        let c = find_case(&cases, "algo_tools_2d_3d");
        rep.check(
            || "mid_01".into(),
            AlgoTools2D::intermediate_point(0.0, 1.0),
            c["mid_01"].as_f64().unwrap(),
        );
        rep.check(
            || "mid_25_475".into(),
            AlgoTools2D::intermediate_point(-2.5, 4.75),
            c["mid_25_475"].as_f64().unwrap(),
        );

        let bx = MakeBox::from_corners(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(1.0, 1.0, 1.0))
            .solid()
            .unwrap()
            .into_shape();
        let exp_f = Explorer::new(&bx, ShapeEnum::Face, ShapeEnum::Shape);
        let f = Face::from_shape_unchecked(exp_f.current().clone());
        let exp_e = Explorer::new(f.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
        let e = occt_topo::Edge::from_shape_unchecked(exp_e.current().clone());
        assert_eq!(AlgoTools2D::has_curve_on_surface(&e, &f), c["has_pcurve"].as_bool().unwrap());
        let (is_u, is_v) = AlgoTools2D::is_edge_isoline(&e, &f).unwrap();
        let ei = c["is_iso"].as_array().unwrap();
        assert_eq!(is_u, ei[0].as_bool().unwrap());
        assert_eq!(is_v, ei[1].as_bool().unwrap());

        let pln = Arc::new(Surface::Plane(Plane::from_pnt_dir(
            Pnt::new(0.0, 0.0, 0.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
        )));
        let cyl = Arc::new(Surface::Cylinder(
            CylindricalSurface::new(
                Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()),
                2.0,
            )
            .unwrap(),
        ));
        assert_eq!(
            AlgoTools3D::get_normal_to_surface(&pln, 0.5, 0.5).is_some(),
            c["get_normal_pln"].as_bool().unwrap()
        );
        assert_eq!(
            AlgoTools3D::get_normal_to_surface(&cyl, 0.3, 1.0).is_some(),
            c["get_normal_cyl"].as_bool().unwrap()
        );
        let d1 = Dir::new(1.0, 0.0, 0.0).unwrap();
        let d2 = Dir::new(0.0, 1.0, 0.0).unwrap();
        let esf: Vec<i64> = c["sense_flags"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_i64().unwrap())
            .collect();
        assert_eq!(
            vec![
                AlgoTools3D::sense_flag(&d1, &d2) as i64,
                AlgoTools3D::sense_flag(&d1, &Dir::new(-1.0, 0.0, 0.0).unwrap()) as i64,
                AlgoTools3D::sense_flag(&d1, &d1) as i64,
            ],
            esf
        );
    }

    // 8. BOPAlgo_Tools
    {
        let c = find_case(&cases, "bopalgo_tools_unit");
        let bb = Builder;
        let mv = vec![
            (bb.make_vertex(&Pnt::new(0.0, 0.0, 0.0), precision::confusion()), 0.01),
            (bb.make_vertex(&Pnt::new(0.015, 0.0, 0.0), precision::confusion()), 0.01),
            (bb.make_vertex(&Pnt::new(10.0, 0.0, 0.0), precision::confusion()), 0.01),
        ];
        let chains = AlgoToolsBOP::intersect_vertices(&mv, 0.0);
        assert_eq!(chains.len() as i64, c["n_chains"].as_i64().unwrap());
        let mut sizes: Vec<i64> = chains.iter().map(|l| l.len() as i64).collect();
        sizes.sort();
        let exp_sizes: Vec<i64> = c["chain_sizes"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_i64().unwrap())
            .collect();
        assert_eq!(sizes, exp_sizes);

        let mut b1 = BndBox::new();
        b1.update(1e6, 0.0, 0.0, 1e6 + 1.0, 1.0, 1.0);
        let mut b2 = BndBox::new();
        b2.update(1e6 + 0.5, 0.0, 0.0, 1e6 + 1.5, 1.0, 1.0);
        let trsf = AlgoToolsBOP::trsf_to_point(&b1, &b2, &Pnt::new(0.0, 0.0, 0.0), 1.0e5);
        assert_eq!(trsf.is_some(), c["trsf_moved"].as_bool().unwrap());
        let trsf = trsf.unwrap();
        let t = trsf.translation_part();
        let et: [f64; 3] = fa(&c["trsf_xyz"]);
        rep.check_all("trsf_xyz", &[t.x(), t.y(), t.z()], &et);
    }

    rep.assert_within("bopds_core", 0);
}

#[test]
fn shape_set_ignores_orientation() {
    use occt_bopds::boptools::ShapeSet;
    use occt_topo::Orientation;
    use std::collections::HashSet;

    let e1 = MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(1.0, 0.0, 0.0))
        .unwrap()
        .edge()
        .unwrap()
        .as_shape()
        .clone();
    let e2 = MakeEdge::from_points(&Pnt::new(1.0, 0.0, 0.0), &Pnt::new(1.0, 1.0, 0.0))
        .unwrap()
        .edge()
        .unwrap()
        .as_shape()
        .clone();

    let mut e1_rev = e1.clone();
    e1_rev.set_orientation(Orientation::Reversed);
    let mut e2_rev = e2.clone();
    e2_rev.set_orientation(Orientation::Reversed);

    let bb = Builder;
    let w_fwd = bb.make_wire().into_shape();
    bb.add(&w_fwd, &e1).unwrap();
    bb.add(&w_fwd, &e2).unwrap();

    let w_rev = bb.make_wire().into_shape();
    bb.add(&w_rev, &e2_rev).unwrap();
    bb.add(&w_rev, &e1_rev).unwrap();

    let mut s_fwd = ShapeSet::new();
    s_fwd.add(&w_fwd, ShapeEnum::Edge);
    let mut s_rev = ShapeSet::new();
    s_rev.add(&w_rev, ShapeEnum::Edge);

    assert_eq!(s_fwd.nb_shapes(), 2);
    assert_eq!(s_rev.nb_shapes(), 2);
    assert!(s_fwd.is_equal(&s_rev));
    assert_eq!(s_fwd, s_rev);
    assert_eq!(s_fwd.get_sum(), s_rev.get_sum());

    #[allow(clippy::mutable_key_type)]
    let mut map = HashSet::new();
    map.insert(s_fwd);
    assert!(map.contains(&s_rev));
}
