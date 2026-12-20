//! Differential tests for ShapeAnalysis topology: ShapeTolerance, ShapeContents, Shell,
//! FreeBounds, static utils, Edge, Wire, and TransferParametersProj against
//! `goldens/shapeanalysis_topo.json`.

use occt_shapeanalysis::shape_analysis::{
    contour_area, get_face_uv_bounds, is_outer_bound, outer_wire, tot_cross_2d, FreeBounds,
    ShapeAnalysisEdge, ShapeAnalysisShell, ShapeAnalysisWire, ShapeContents, ShapeTolerance,
    TransferParametersProj,
};
use occt_shapeanalysis::shape_extend::{Status, WireData};
use occt_testkit::{f, golden, Agreement};
use occt_topo::brep_tools;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Compound, Face, Shape, ShapeEnum};
use occt_topo::top_exp::Explorer;

fn fv(v: &serde_json::Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(f).collect()
}

fn count_sub(s: &Shape, ty: ShapeEnum) -> usize {
    let mut n = 0;
    let mut e = Explorer::find(s, ty);
    while e.more() {
        n += 1;
        e.next();
    }
    n
}

#[test]
fn topo_shape_suite() {
    let mut agr = Agreement::default();
    let mut seen = 0;
    for c in golden("shapeanalysis_topo") {
        if c["op"] != "shape_suite" {
            continue;
        }
        let name = c["name"].as_str().unwrap();
        let shape = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;

        // ShapeTolerance
        let mut st = ShapeTolerance::new();
        let tmin = st.tolerance(&shape, -1, ShapeEnum::Shape);
        let tavg = st.tolerance(&shape, 0, ShapeEnum::Shape);
        let tmax = st.tolerance(&shape, 1, ShapeEnum::Shape);
        let fmax = st.tolerance(&shape, 1, ShapeEnum::Face);
        let emax = st.tolerance(&shape, 1, ShapeEnum::Edge);
        let vmax = st.tolerance(&shape, 1, ShapeEnum::Vertex);
        agr.check_all(
            &format!("tols_{name}"),
            &[tmin, tavg, tmax, fmax, emax, vmax],
            &fv(&c["tols"]),
        );
        assert_eq!(st.over_tolerance(&shape, 1e-8, ShapeEnum::Edge).len() as i64, c["n_over"].as_i64().unwrap(), "n_over {name}");
        assert_eq!(st.in_tolerance(&shape, 1e-9, 1e-6, ShapeEnum::Vertex).len() as i64, c["n_in_v"].as_i64().unwrap(), "n_in_v {name}");

        // ShapeContents
        let mut sc = ShapeContents::new();
        sc.perform(&shape);
        let counts = vec![
            sc.nb_solids as f64, sc.nb_shells as f64, sc.nb_faces as f64,
            sc.nb_wires as f64, sc.nb_edges as f64, sc.nb_vertices as f64,
            sc.nb_solids_with_voids as f64, sc.nb_big_splines as f64, sc.nb_c0_surfaces as f64,
            sc.nb_c0_curves as f64, sc.nb_offset_surf as f64, sc.nb_indirect_surf as f64,
            sc.nb_offset_curves as f64, sc.nb_trimmed_curve_2d as f64, sc.nb_trimmed_curve_3d as f64,
            sc.nb_bspline_surf as f64, sc.nb_bezier_surf as f64, sc.nb_trim_surf as f64,
            sc.nb_wire_with_seam as f64, sc.nb_wire_with_sev_seams as f64, sc.nb_face_with_sev_wires as f64,
            sc.nb_no_pcurve as f64, sc.nb_free_faces as f64, sc.nb_free_wires as f64,
            sc.nb_free_edges as f64,
            sc.nb_shared_solids as f64, sc.nb_shared_shells as f64, sc.nb_shared_faces as f64,
            sc.nb_shared_wires as f64, sc.nb_shared_free_wires as f64, sc.nb_shared_free_edges as f64,
            sc.nb_shared_edges as f64, sc.nb_shared_vertices as f64,
        ];
        assert_eq!(counts, fv(&c["counts"]), "counts {name}");

        // Shell
        let mut sash = ShapeAnalysisShell::new();
        let bad_ret = sash.check_oriented_shells(&shape, true, false);
        let n_bad = count_sub(sash.bad_edges().as_shape(), ShapeEnum::Edge);
        let n_free = count_sub(sash.free_edges().as_shape(), ShapeEnum::Edge);
        let sh_got = vec![
            f64::from(i32::from(bad_ret)),
            n_bad as f64,
            n_free as f64,
            f64::from(i32::from(sash.has_connected_edges())),
        ];
        assert_eq!(sh_got, fv(&c["shell"]), "shell {name}");

        // FreeBounds (shared)
        let fb = FreeBounds::from_shape_shared(&shape, false, false, false);
        let fb_c = count_sub(fb.get_closed_wires().as_shape(), ShapeEnum::Wire);
        let fb_o = count_sub(fb.get_open_wires().as_shape(), ShapeEnum::Wire);
        assert_eq!(vec![fb_c as f64, fb_o as f64], fv(&c["fb"]), "fb {name}");
        seen += 1;
    }
    assert_eq!(seen, 5);
    agr.assert_within("topo_shape_suite", 0);
}

#[test]
fn topo_face_wire_edge() {
    let mut agr = Agreement::default();
    let mut seen = 0;
    for c in golden("shapeanalysis_topo") {
        if c["op"] == "face_wire_edge" {
            let tag = format!("{}_{}", c["name"].as_str().unwrap(), c["fi"].as_i64().unwrap());
            let f_sh = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
            let face = Face::try_from(f_sh).unwrap();
            let (umin, umax, vmin, vmax) = get_face_uv_bounds(&face);
            agr.check_all(&format!("uvb_{tag}"), &[umin, umax, vmin, vmax], &fv(&c["uvb"]));
            let is_out = is_outer_bound(&face).unwrap();
            assert_eq!(i64::from(is_out), c["is_out"].as_i64().unwrap(), "is_out {tag}");
            let ow = outer_wire(&face);
            let ca = contour_area(&ow);
            let (sewd, _) = WireData::from_wire(&ow, true, true);
            let tc = tot_cross_2d(&sewd, &face);
            agr.check(|| format!("ca_{tag}"), ca, f(&c["ca"]));
            agr.check(|| format!("tc_{tag}"), tc, f(&c["tc"]));

            let mut saw = ShapeAnalysisWire::from_wire_face(&ow, &face, 1e-6);
            let ch_ord = saw.check_order(true, true);
            let st_ord = (saw.status_order & 0x00ff) != 0;
            let ch_conn = saw.check_connected(1e-6);
            let ch_gaps3 = saw.check_gaps_3d();
            let max3 = saw.max_distance_3d();
            let ch_gaps2 = saw.check_gaps_2d();
            let max2 = saw.max_distance_2d();
            let ch_cg = saw.check_curve_gaps();
            let maxcg = saw.max_distance_3d();
            let ch_small = saw.check_small(1e-6);
            let ch_deg = saw.check_degenerated();
            let ch_lack = saw.check_lacking();
            let ch_ob = saw.check_outer_bound(false);
            let w_flags = vec![
                f64::from(i32::from(ch_ord)), f64::from(i32::from(st_ord)),
                f64::from(i32::from(ch_conn)), f64::from(i32::from(ch_gaps3)),
                f64::from(i32::from(ch_gaps2)), f64::from(i32::from(ch_cg)),
                f64::from(i32::from(ch_small)), f64::from(i32::from(ch_deg)),
                f64::from(i32::from(ch_lack)), f64::from(i32::from(ch_ob)),
            ];
            assert_eq!(w_flags, fv(&c["w_flags"]), "w_flags {tag}");
            agr.check_all(&format!("w_dists_{tag}"), &[max3, max2, maxcg], &fv(&c["w_dists"]));

            let e0 = sewd.edge(1);
            let mut sae = ShapeAnalysisEdge::new();
            let has3 = sae.has_curve3d(&e0);
            let hasp = sae.has_pcurve_face(&e0, &face);
            let seam = sae.is_seam_face(&e0, &face);
            let cl3 = sae.is_closed3d(&e0);
            let (cvt, t1, t2) = sae.check_vertex_tolerance_face(&e0, &face);
            let (csp, maxdev) = sae.check_same_parameter_face(&e0, &face, 23);
            let got_t = sae.get_end_tangent2d_face(&e0, &face, false, 0.0);
            let (px, py, vx, vy) = match got_t {
                Some((p, v)) => (p.x(), p.y(), v.x(), v.y()),
                None => (0.0, 0.0, 0.0, 0.0),
            };
            let tpp = TransferParametersProj::from_edge_face(&e0, &face);
            let tp_mid = tpp.perform(0.5, true);
            let tp_sr = tpp.is_same_range();
            let e_flags = vec![
                f64::from(i32::from(has3)), f64::from(i32::from(hasp)),
                f64::from(i32::from(seam)), f64::from(i32::from(cl3)),
                f64::from(i32::from(cvt)), f64::from(i32::from(csp)),
                f64::from(i32::from(got_t.is_some())), f64::from(i32::from(tp_sr)),
            ];
            assert_eq!(e_flags, fv(&c["e_flags"]), "e_flags {tag}");
            agr.check_all(
                &format!("e_vals_{tag}"),
                &[t1, t2, maxdev, px, py, vx, vy, tp_mid],
                &fv(&c["e_vals"]),
            );
            // Status sanity
            let _ = sae.status(Status::Ok);
            seen += 1;
        } else if c["op"] == "connect_edges" {
            let comp = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
            let mut edges = Vec::new();
            let mut it = TIter::new(&comp, true, true);
            while it.more() {
                edges.push(it.value().clone());
                it.next();
            }
            let wires = FreeBounds::connect_edges_to_wires(&mut edges, 1e-4, false);
            let mut c_cl = Compound::default();
            let mut c_op = Compound::default();
            FreeBounds::dispatch_wires(&wires, &mut c_cl, &mut c_op);
            assert_eq!(wires.len() as i64, c["nw"].as_i64().unwrap());
            assert_eq!(count_sub(c_cl.as_shape(), ShapeEnum::Wire) as i64, c["ncl"].as_i64().unwrap());
            assert_eq!(count_sub(c_op.as_shape(), ShapeEnum::Wire) as i64, c["nop"].as_i64().unwrap());
        } else if c["op"] == "edge_wire_err" {
            use occt_brepbuilder::MakeEdge;
            use occt_geom::{Plane, Surface};
            use occt_gp::{Ax3, Pnt};
            use occt_topo::Builder;
            use std::sync::Arc;

            let e_no_pc = MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(1.0, 0.0, 0.0)).unwrap().edge().unwrap().clone();
            let s = Arc::new(Surface::Plane(Plane::new(Ax3::default())));
            let f_pl = Builder.make_face(Some(s), 1e-6);
            let sae = ShapeAnalysisEdge::new();
            assert_eq!(i64::from(sae.has_curve3d(&e_no_pc)), c["has3"].as_i64().unwrap());
            assert_eq!(i64::from(sae.has_pcurve_face(&e_no_pc, &f_pl)), c["hasp"].as_i64().unwrap());
            assert_eq!(i64::from(sae.is_seam_face(&e_no_pc, &f_pl)), c["seam"].as_i64().unwrap());
            let mut saw_empty = ShapeAnalysisWire::new();
            let _ = saw_empty.check_order(true, false);
            assert_eq!(i64::from(saw_empty.last_check_status(Status::Fail)), c["unloaded_fail"].as_i64().unwrap());
            let e_empty = Builder.make_edge(None, 0.0);
            assert_eq!(i64::from(sae.has_curve3d(&e_empty)), c["empty_has3"].as_i64().unwrap());
            assert_eq!(i64::from(sae.is_closed3d(&e_empty)), c["empty_closed3"].as_i64().unwrap());
        }
    }
    // Dependency-gated paths explicitly return Err(Error::NotImplemented).
    assert!(FreeBounds::from_shape_toler(&occt_topo::Shape::default(), 1e-6, false, false).is_err());
    assert!(is_outer_bound(&occt_topo::Face::default()).is_err());
    assert_eq!(seen, 11);
    agr.assert_within("topo_face_wire_edge", 0);
}
