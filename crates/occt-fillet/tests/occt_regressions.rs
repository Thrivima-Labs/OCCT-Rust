// Regression tests for active upstream OCCT 8.0.2 / 8.1.0 fillet & chamfer issues:
// - OCCT #1909: reset_contour(ic) followed by build() must never crash/panic
// - OCCT #1886, #1887: set_radius(...) with edge/vertex not belonging to contour ic rejected cleanly
// - OCCT #1888, #1889: repeated build() (with and without reset()), and set_radius(new_r) after build()
// - OCCT #1854: normal and face-consuming chamfers (and fillets) on solids with non-identity Location

use std::f64::consts::{FRAC_PI_4, FRAC_PI_6, PI};

use occt_check::Analyzer;
use occt_fillet::{LocalOperation, MakeChamfer, MakeFillet};
use occt_gp::{Ax1, Dir, Pnt, Trsf, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeBox;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face, vertex as to_vertex};
use occt_topo::{Edge, Face, IndexedMapOfShape, Location, Shape, ShapeEnum, Vertex};

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .expect("volume_properties")
        .mass()
}

fn assert_valid(label: &str, s: &Shape) {
    let ana = Analyzer::new(s, true).unwrap_or_else(|e| panic!("{label}: Analyzer failed: {e}"));
    let ok = ana
        .is_valid(s)
        .unwrap_or_else(|e| panic!("{label}: is_valid failed: {e}"));
    if !ok {
        let mut details = Vec::new();
        for i in 1..=ana.extent() {
            if let Some(r) = ana.result_at(i) {
                let k = ana.find_key(i);
                for st in r.status() {
                    if *st != occt_check::Status::NoError {
                        let msg = format!("{:?}:{:?}", k.shape_type(), st);
                        if !details.contains(&msg) {
                            details.push(msg);
                        }
                    }
                }
            }
        }
        panic!("{label}: BRepCheck failed: {details:?}");
    }
}

fn assert_vol(label: &str, s: &Shape, expected: f64, tol: f64) {
    let got = volume(s);
    let err = (got - expected).abs();
    assert!(
        err < tol,
        "{label}: volume mismatch got={got:.9} expected={expected:.9} diff={err:.3e}"
    );
}

fn all_edges(s: &Shape) -> Vec<Edge> {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut m);
    (1..=m.extent())
        .filter_map(|i| to_edge(m.find_key(i)).ok())
        .filter(|e| !brep_tool::degenerated(e))
        .collect()
}

fn all_faces(s: &Shape) -> Vec<Face> {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut m);
    (1..=m.extent())
        .filter_map(|i| to_face(m.find_key(i)).ok())
        .collect()
}

fn all_vertices(s: &Shape) -> Vec<Vertex> {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Vertex, &mut m);
    (1..=m.extent())
        .filter_map(|i| to_vertex(m.find_key(i)).ok())
        .collect()
}

fn find_edge_between(s: &Shape, a: Pnt, b: Pnt) -> Edge {
    for e in all_edges(s) {
        let (v1, v2) = top_exp::vertices(&e, false);
        let p1 = brep_tool::pnt(&v1);
        let p2 = brep_tool::pnt(&v2);
        if (p1.distance(&a) < 1e-5 && p2.distance(&b) < 1e-5)
            || (p1.distance(&b) < 1e-5 && p2.distance(&a) < 1e-5)
        {
            return e;
        }
    }
    panic!("edge not found between {a:?} and {b:?}");
}

fn expected_1edge_fillet_box_vol(w: f64, d: f64, h: f64, edge_len: f64, r: f64) -> f64 {
    w * d * h - (1.0 - PI / 4.0) * r * r * edge_len
}

fn expected_1edge_sym_chamfer_box_vol(w: f64, d: f64, h: f64, edge_len: f64, c: f64) -> f64 {
    w * d * h - 0.5 * c * c * edge_len
}

#[test]
fn occt_issue_1909_reset_contour_followed_by_build() {
    let bx = MakeBox::new(10.0, 20.0, 30.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let e1 = find_edge_between(&bx, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));
    let e2 = find_edge_between(&bx, Pnt::new(0.0, 20.0, 30.0), Pnt::new(10.0, 20.0, 30.0));

    // Case 1: Single contour reset -> build() fails cleanly without panic.
    let mut mk = MakeFillet::new(bx.clone());
    mk.add_radius(2.0, &e1);
    assert_eq!(mk.contour(&e1), 1);
    mk.reset_contour(1).expect("reset_contour(1) should succeed");
    assert!(mk.reset_contour(0).is_err(), "out-of-range ic=0 must fail");
    assert!(mk.reset_contour(2).is_err(), "out-of-range ic=2 must fail");
    mk.build();
    assert!(!mk.is_done(), "build with all contours reset must fail cleanly");
    assert!(mk.shape().is_err());

    // Re-setting radius on the reset contour then building succeeds cleanly!
    mk.set_radius(1.5, 1).expect("set_radius after reset_contour");
    mk.build();
    assert!(mk.is_done(), "build after re-setting radius must succeed");
    let res = mk.shape().unwrap();
    assert_valid("1909_re_set", res);
    assert_vol(
        "1909_re_set",
        res,
        expected_1edge_fillet_box_vol(10.0, 20.0, 30.0, 10.0, 1.5),
        1e-6,
    );

    // Case 2: Two contours, reset contour 2 -> build() cleanly skips contour 2 and fillets contour 1!
    let mut mk2 = MakeFillet::new(bx.clone());
    mk2.add_radius(2.0, &e1);
    mk2.add_radius(2.5, &e2);
    mk2.reset_contour(2).expect("reset_contour(2)");
    mk2.build();
    assert!(mk2.is_done(), "build with contour 1 active & contour 2 reset must succeed");
    let res2 = mk2.shape().unwrap();
    assert_valid("1909_skip_reset_contour", res2);
    assert_vol(
        "1909_skip_reset_contour",
        res2,
        expected_1edge_fillet_box_vol(10.0, 20.0, 30.0, 10.0, 2.0),
        1e-6,
    );

    // Case 3: MakeChamfer reset_contour via LocalOperation trait as well.
    let mut ch = MakeChamfer::new(bx.clone());
    ch.add_sym(2.0, &e1);
    ch.add_sym(2.0, &e2);
    LocalOperation::reset_contour(&mut ch, 2).expect("chamfer reset_contour(2)");
    ch.build();
    assert!(ch.is_done());
    assert_valid("1909_chamfer_skip_reset", ch.shape().unwrap());
    assert_vol(
        "1909_chamfer_skip_reset",
        ch.shape().unwrap(),
        expected_1edge_sym_chamfer_box_vol(10.0, 20.0, 30.0, 10.0, 2.0),
        1e-6,
    );

    // Resetting all chamfer contours fails cleanly without panicking.
    ch.reset_contour(1).expect("chamfer reset_contour(1)");
    ch.build();
    assert!(!ch.is_done());
}

#[test]
fn occt_issue_1886_1887_set_radius_foreign_edge_or_vertex_rejected() {
    let bx = MakeBox::new(10.0, 20.0, 30.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let e1 = find_edge_between(&bx, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));
    let e2 = find_edge_between(&bx, Pnt::new(0.0, 20.0, 30.0), Pnt::new(10.0, 20.0, 30.0));

    // Find a vertex on e1 and a vertex NOT on e1 (at (10, 20, 30)).
    let (v_on_e1, _) = top_exp::vertices(&e1, false);
    let v_not_on_e1 = all_vertices(&bx)
        .into_iter()
        .find(|v| brep_tool::pnt(v).distance(&Pnt::new(10.0, 20.0, 30.0)) < 1e-5)
        .expect("far vertex");

    let mut mk = MakeFillet::new(bx.clone());
    mk.add_radius(2.0, &e1);

    // Foreign edge must be rejected cleanly without corrupting contour 1's radius.
    assert!(
        mk.set_radius_on_edge(4.0, 1, &e2).is_err(),
        "OCCT #1886: set_radius_on_edge with foreign edge must return Err"
    );
    assert!(
        mk.set_radius_variable_on_edge(1.0, 3.0, 1, &e2).is_err(),
        "OCCT #1886: set_radius_variable_on_edge with foreign edge must return Err"
    );
    assert_eq!(mk.radius(1).unwrap(), 2.0, "contour 1 radius must stay uncorrupted");

    // Foreign vertex must be rejected cleanly without corrupting contour 1's radius.
    assert!(
        mk.set_radius_on_vertex(4.0, 1, &v_not_on_e1).is_err(),
        "OCCT #1887: set_radius_on_vertex with foreign vertex must return Err"
    );
    assert_eq!(mk.radius(1).unwrap(), 2.0, "contour 1 radius must stay uncorrupted");

    // Non-positive or NaN radius must be rejected cleanly.
    assert!(mk.set_radius(0.0, 1).is_err());
    assert!(mk.set_radius(-1.0, 1).is_err());
    assert!(mk.set_radius(f64::NAN, 1).is_err());

    // Valid edge & valid vertex succeed cleanly.
    mk.set_radius_on_edge(2.5, 1, &e1).expect("valid edge on contour 1");
    assert_eq!(mk.radius(1).unwrap(), 2.5);
    mk.build();
    assert!(mk.is_done());
    assert_valid("1886_valid_edge", mk.shape().unwrap());
    assert_vol(
        "1886_valid_edge",
        mk.shape().unwrap(),
        expected_1edge_fillet_box_vol(10.0, 20.0, 30.0, 10.0, 2.5),
        1e-6,
    );

    // Valid vertex on contour 1 adjusts that endpoint cleanly.
    mk.set_radius_on_vertex(1.5, 1, &v_on_e1).expect("valid vertex on contour 1");
    mk.build();
    assert!(mk.is_done());
    assert_valid("1887_valid_vertex", mk.shape().unwrap());
    assert!(!mk.is_constant(1).unwrap());

    // MakeChamfer: foreign face rejected cleanly on set_dists / set_dist_angle.
    let far_face = all_faces(&bx)
        .into_iter()
        .find(|f| {
            all_vertices(f.as_shape())
                .iter()
                .all(|v| (brep_tool::pnt(v).z() - 30.0).abs() < 1e-5)
        })
        .expect("top face z=30");
    let mut ch = MakeChamfer::new(bx);
    ch.add_sym(2.0, &e1);
    assert!(
        ch.set_dists(1.0, 2.0, 1, &far_face).is_err(),
        "chamfer set_dists with non-adjacent face must return Err"
    );
    assert!(
        ch.set_dist_angle(1.0, FRAC_PI_4, 1, &far_face).is_err(),
        "chamfer set_dist_angle with non-adjacent face must return Err"
    );
}

#[test]
fn occt_issue_1888_1889_repeated_build_and_radius_change() {
    let bx = MakeBox::new(10.0, 20.0, 30.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let orig_vol = volume(&bx);
    let e1 = find_edge_between(&bx, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));

    // --- MakeFillet ---
    let mut mk = MakeFillet::new(bx.clone());
    mk.add_radius(2.0, &e1);
    mk.build();
    assert!(mk.is_done(), "first fillet build");
    let exp_r2 = expected_1edge_fillet_box_vol(10.0, 20.0, 30.0, 10.0, 2.0);
    assert_valid("1888_fillet_build1", mk.shape().unwrap());
    assert_vol("1888_fillet_build1", mk.shape().unwrap(), exp_r2, 1e-6);

    // Build a SECOND time WITHOUT reset(): must NOT panic and must NOT return unmodified box!
    mk.build();
    assert!(mk.is_done(), "second fillet build without reset");
    assert_valid("1888_fillet_build2_no_reset", mk.shape().unwrap());
    assert_vol("1888_fillet_build2_no_reset", mk.shape().unwrap(), exp_r2, 1e-6);
    assert!((volume(mk.shape().unwrap()) - orig_vol).abs() > 1.0);

    // Build a THIRD time WITH reset(): must keep contours and rebuild cleanly!
    mk.reset();
    assert!(!mk.is_done());
    mk.build();
    assert!(mk.is_done(), "third fillet build after reset");
    assert_valid("1888_fillet_build3_after_reset", mk.shape().unwrap());
    assert_vol("1888_fillet_build3_after_reset", mk.shape().unwrap(), exp_r2, 1e-6);

    // OCCT #1889: Change radius from variable/old to clean constant new_r after build() and rebuild!
    mk.set_radius_variable(1.0, 3.0, 1).unwrap();
    mk.build();
    assert!(mk.is_done(), "variable fillet build");
    assert_valid("1889_fillet_var", mk.shape().unwrap());

    mk.set_radius(3.0, 1).unwrap();
    assert!(mk.is_constant(1).unwrap());
    mk.build();
    assert!(mk.is_done(), "constant rebuild after variable build");
    let exp_r3 = expected_1edge_fillet_box_vol(10.0, 20.0, 30.0, 10.0, 3.0);
    assert_valid("1889_fillet_const_r3", mk.shape().unwrap());
    assert_vol("1889_fillet_const_r3", mk.shape().unwrap(), exp_r3, 1e-6);

    // Also change radius with reset() in between.
    mk.reset();
    mk.set_radius_on_edge(1.0, 1, &e1).unwrap();
    mk.build();
    assert!(mk.is_done(), "rebuild after reset + set_radius_on_edge");
    let exp_r1 = expected_1edge_fillet_box_vol(10.0, 20.0, 30.0, 10.0, 1.0);
    assert_valid("1889_fillet_const_r1", mk.shape().unwrap());
    assert_vol("1889_fillet_const_r1", mk.shape().unwrap(), exp_r1, 1e-6);

    // --- MakeChamfer ---
    let mut ch = MakeChamfer::new(bx);
    ch.add_sym(2.0, &e1);
    ch.build();
    assert!(ch.is_done(), "first chamfer build");
    let exp_c2 = expected_1edge_sym_chamfer_box_vol(10.0, 20.0, 30.0, 10.0, 2.0);
    assert_valid("1888_chamfer_build1", ch.shape().unwrap());
    assert_vol("1888_chamfer_build1", ch.shape().unwrap(), exp_c2, 1e-6);

    // Second build WITHOUT reset().
    ch.build();
    assert!(ch.is_done(), "second chamfer build without reset");
    assert_valid("1888_chamfer_build2_no_reset", ch.shape().unwrap());
    assert_vol("1888_chamfer_build2_no_reset", ch.shape().unwrap(), exp_c2, 1e-6);

    // Third build WITH reset().
    ch.reset();
    assert!(!ch.is_done());
    ch.build();
    assert!(ch.is_done(), "third chamfer build after reset");
    assert_valid("1888_chamfer_build3_after_reset", ch.shape().unwrap());
    assert_vol("1888_chamfer_build3_after_reset", ch.shape().unwrap(), exp_c2, 1e-6);

    // Change distance and rebuild.
    ch.set_dist(3.5, 1).unwrap();
    ch.build();
    assert!(ch.is_done(), "chamfer rebuild after set_dist");
    let exp_c35 = expected_1edge_sym_chamfer_box_vol(10.0, 20.0, 30.0, 10.0, 3.5);
    assert_valid("1889_chamfer_d35", ch.shape().unwrap());
    assert_vol("1889_chamfer_d35", ch.shape().unwrap(), exp_c35, 1e-6);
}

#[test]
fn occt_issue_1854_located_box_normal_and_face_consuming_chamfer() {
    // Base box: 10 x 10 x 5 (volume = 500).
    let base_box = MakeBox::new(10.0, 10.0, 5.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();

    // Location 1: Pure translation (+100, -50, +25).
    let tr_shift = Trsf::translation(&Vec3::new(100.0, -50.0, 25.0));
    let loc_shift = Location::new(&tr_shift);
    let shifted_box = base_box.moved(&loc_shift);

    // Location 2: Rotation (30 deg around Z) + Translation (20, 30, 40).
    let mut tr_rot = Trsf::rotation(&Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), FRAC_PI_6);
    tr_rot = Trsf::translation(&Vec3::new(20.0, 30.0, 40.0)).multiplied(&tr_rot);
    let loc_rot = Location::new(&tr_rot);
    let rotated_box = base_box.moved(&loc_rot);

    let find_top_front_edge = |sh: &Shape, tr: &Trsf| -> Edge {
        let p0 = Pnt::new(0.0, 0.0, 5.0).transformed(tr);
        let p1 = Pnt::new(10.0, 0.0, 5.0).transformed(tr);
        find_edge_between(sh, p0, p1)
    };

    for (label, bx_sh, tr) in [
        ("translated", &shifted_box, &tr_shift),
        ("rotated_translated", &rotated_box, &tr_rot),
    ] {
        let e = find_top_front_edge(bx_sh, tr);

        // 1. Normal symmetric chamfer d = 2.0 on located box (vol = 500 - 0.5*2*2*10 = 480).
        let mut ch_norm = MakeChamfer::new(bx_sh.clone());
        ch_norm.add_sym(2.0, &e);
        ch_norm.build();
        assert!(
            ch_norm.is_done(),
            "OCCT #1854 ({label}) normal chamfer failed: {:?}",
            ch_norm.last_error()
        );
        let res_norm = ch_norm.shape().unwrap();
        assert_valid(&format!("1854_{label}_normal_chamfer"), res_norm);
        assert_vol(&format!("1854_{label}_normal_chamfer"), res_norm, 480.0, 1e-4);

        // Verify the resulting solid's vertices actually lie at the transformed coordinates!
        let exp_origin = Pnt::new(0.0, 0.0, 0.0).transformed(tr);
        let min_d = all_vertices(res_norm)
            .iter()
            .map(|v| brep_tool::pnt(v).distance(&exp_origin))
            .fold(f64::INFINITY, f64::min);
        assert!(
            min_d < 1e-5,
            "OCCT #1854 ({label}) normal chamfer lost shape Location (min dist to origin={min_d})"
        );

        // 2. Face-consuming symmetric chamfer d = 5.0 (= full box height 5.0, consuming front face!)
        //    Volume = 500 - 0.5*5*5*10 = 375.0!
        let mut ch_fc = MakeChamfer::new(bx_sh.clone());
        ch_fc.add_sym(5.0, &e);
        ch_fc.build();
        assert!(
            ch_fc.is_done(),
            "OCCT #1854 ({label}) face-consuming chamfer d=5.0 failed: {:?}",
            ch_fc.last_error()
        );
        let res_fc = ch_fc.shape().unwrap();
        assert_valid(&format!("1854_{label}_face_consuming_chamfer"), res_fc);
        assert_vol(&format!("1854_{label}_face_consuming_chamfer"), res_fc, 375.0, 1e-4);

        let min_d_fc = all_vertices(res_fc)
            .iter()
            .map(|v| brep_tool::pnt(v).distance(&exp_origin))
            .fold(f64::INFINITY, f64::min);
        assert!(
            min_d_fc < 1e-5,
            "OCCT #1854 ({label}) face-consuming chamfer lost shape Location (min dist={min_d_fc})"
        );

        // 3. Normal fillet r = 2.0 on located box (vol = 500 - (1 - pi/4)*4*10).
        let mut fil = MakeFillet::new(bx_sh.clone());
        fil.add_radius(2.0, &e);
        fil.build();
        assert!(
            fil.is_done(),
            "OCCT #1854 ({label}) fillet failed: {:?}",
            fil.last_error()
        );
        let res_fil = fil.shape().unwrap();
        assert_valid(&format!("1854_{label}_fillet"), res_fil);
        assert_vol(
            &format!("1854_{label}_fillet"),
            res_fil,
            expected_1edge_fillet_box_vol(10.0, 10.0, 5.0, 10.0, 2.0),
            1e-4,
        );
    }

    // Also test a 2-face-consuming chamfer on a translated AND rotated+translated 10x10x10 cube
    // (d = 10.0 -> triangular prism, vol = 500.0), plus two-distance face-consuming chamfer.
    let base_cube = MakeBox::new(10.0, 10.0, 10.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    for (label, tr, loc) in [
        ("translated", &tr_shift, &loc_shift),
        ("rotated_translated", &tr_rot, &loc_rot),
    ] {
        let cube = base_cube.moved(loc);
        let e_cube = find_edge_between(
            &cube,
            Pnt::new(0.0, 0.0, 10.0).transformed(tr),
            Pnt::new(10.0, 0.0, 10.0).transformed(tr),
        );
        let mut ch_diag = MakeChamfer::new(cube.clone());
        ch_diag.add_sym(10.0, &e_cube);
        ch_diag.build();
        assert!(
            ch_diag.is_done(),
            "OCCT #1854 ({label}) diagonal 2-face-consuming chamfer failed: {:?}",
            ch_diag.last_error()
        );
        assert_valid(&format!("1854_{label}_diag_cube"), ch_diag.shape().unwrap());
        assert_vol(&format!("1854_{label}_diag_cube"), ch_diag.shape().unwrap(), 500.0, 1e-4);

        // Two-distance face-consuming chamfer: d1=10.0 (consumes 1 face), d2=4.0 -> vol = 1000 - 200 = 800.
        let top_face = all_faces(&cube)
            .into_iter()
            .find(|f| {
                let target_z = Pnt::new(0.0, 0.0, 10.0).transformed(tr);
                let top_p = Pnt::new(10.0, 10.0, 10.0).transformed(tr);
                let verts = all_vertices(f.as_shape());
                verts.iter().any(|v| brep_tool::pnt(v).distance(&target_z) < 1e-5)
                    && verts.iter().any(|v| brep_tool::pnt(v).distance(&top_p) < 1e-5)
            })
            .expect("top face of located cube");
        let mut ch_2d = MakeChamfer::new(cube);
        ch_2d.add_two_dist(10.0, 4.0, &e_cube, &top_face);
        ch_2d.build();
        assert!(
            ch_2d.is_done(),
            "OCCT #1854 ({label}) two-dist face-consuming chamfer failed: {:?}",
            ch_2d.last_error()
        );
        assert_valid(&format!("1854_{label}_twodist_fc"), ch_2d.shape().unwrap());
        assert_vol(&format!("1854_{label}_twodist_fc"), ch_2d.shape().unwrap(), 800.0, 1e-4);
    }
}
