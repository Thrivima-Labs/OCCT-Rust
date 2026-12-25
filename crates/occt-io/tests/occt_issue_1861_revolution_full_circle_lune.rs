// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//
// Regression test for upstream OCCT #1861:
// STEP round-trip of a face or solid on SurfaceOfRevolution of a full circle must preserve
// the exact patch/solid (area, volume, bounding box) and NOT invert to the complementary lune.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeWire};
use occt_check::Analyzer;
use occt_geom::{Circle, Curve, Plane, Surface, SurfaceOfRevolution};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt};
use occt_gprop::{surface_properties, volume_properties};
use occt_io::{read_step, read_stl, write_step, write_stl_binary};
use occt_sewing::Sewing;
use occt_topo::{Explorer, Shape, ShapeEnum, Shell};

fn mesh_bbox(shape: &Shape) -> (f64, f64, f64, f64, f64, f64) {
    let stl = write_stl_binary(shape, 0.05, 0.2).expect("write_stl_binary");
    let mesh = read_stl(&stl).expect("read_stl");
    let (bmin, bmax) = mesh.bounding_box().expect("bounding_box");
    (bmin[0], bmin[1], bmin[2], bmax[0], bmax[1], bmax[2])
}

fn assert_brep_valid(shape: &Shape, label: &str) {
    let analyzer = Analyzer::new(shape, true).expect("Analyzer::new");
    let valid = analyzer.is_valid_shape().expect("is_valid_shape");
    if !valid {
        let mut diag = String::new();
        for i in 1..=analyzer.extent() {
            let k = analyzer.find_key(i);
            if let Some(res) = analyzer.result_at(i) {
                let st = res.status();
                if st.iter().any(|s| *s != occt_check::Status::NoError) {
                    diag.push_str(&format!("\n  {:?} {:?}: {st:?}", k.shape_type(), k.orientation()));
                }
                for (ctx, lst) in res.base().contexts() {
                    if lst.iter().any(|s| *s != occt_check::Status::NoError) {
                        diag.push_str(&format!(
                            "\n  {:?} {:?} in {:?}: {lst:?}",
                            k.shape_type(),
                            k.orientation(),
                            ctx.shape_type()
                        ));
                    }
                }
            }
        }
        panic!("{label}: BRepCheck_Analyzer reported invalid shape:{diag}");
    }
}

fn check_rev_circle_patch(u1: f64, u2: f64, v1: f64, v2: f64, reversed: bool, label: &str) {
    // Full circle in XZ plane centered at (20, 0, 0) with radius 5, revolved around Z axis.
    let circ_ax = Ax2::new(
        Pnt::new(20.0, 0.0, 0.0),
        Dir::new(0.0, -1.0, 0.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let basis = Arc::new(Curve::Circle(Circle::new(circ_ax, 5.0).unwrap()));
    let rev_axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let surf = Arc::new(Surface::Revolution(SurfaceOfRevolution::new(basis, &rev_axis)));

    let mut orig = MakeFace::surface_bounds(&surf, u1, u2, v1, v2, 1e-7)
        .expect("MakeFace::surface_bounds")
        .face_result()
        .unwrap()
        .clone();
    if reversed {
        orig.reverse();
    }
    assert_brep_valid(orig.as_shape(), &format!("{label} orig"));

    let orig_area = surface_properties(orig.as_shape(), false).unwrap().mass();
    let ob = mesh_bbox(orig.as_shape());

    let step = write_step(orig.as_shape(), label).expect("write_step");
    // a circle turned about an axis in its plane is written as the torus it is
    assert!(step.contains("TOROIDAL_SURFACE(") && !step.contains("SURFACE_OF_REVOLUTION"));
    let imp = read_step(step.as_bytes()).expect("read_step");
    assert!(imp.warnings.is_empty(), "{label} warnings: {:?}", imp.warnings);

    let imp_area = surface_properties(&imp.shape, false).unwrap().mass();
    let rel_err = (imp_area - orig_area).abs() / orig_area.abs().max(1.0);
    assert!(
        rel_err < 1e-4,
        "{label}: area mismatch (inverted lune?): orig={orig_area}, imp={imp_area}, rel_err={rel_err}"
    );

    let ib = mesh_bbox(&imp.shape);
    let diffs = [
        (ob.0 - ib.0).abs(),
        (ob.1 - ib.1).abs(),
        (ob.2 - ib.2).abs(),
        (ob.3 - ib.3).abs(),
        (ob.4 - ib.4).abs(),
        (ob.5 - ib.5).abs(),
    ];
    assert!(
        diffs.iter().all(|&d| d < 0.05),
        "{label}: bbox mismatch: orig={ob:?}, imp={ib:?}"
    );

    assert_brep_valid(&imp.shape, &format!("{label} roundtrip"));
}

fn check_rev_circle_elbow_solid(angle: f64, label: &str) {
    // Build a closed toroidal elbow solid over u in [0, angle] using SurfaceOfRevolution(Circle, Axis)
    // + two circular planar end caps sewn into a Solid.
    let r_maj = 20.0;
    let r_min = 5.0;
    let circ_ax = Ax2::new(
        Pnt::new(r_maj, 0.0, 0.0),
        Dir::new(0.0, -1.0, 0.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let basis = Arc::new(Curve::Circle(Circle::new(circ_ax, r_min).unwrap()));
    let rev_axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let surf = Arc::new(Surface::Revolution(SurfaceOfRevolution::new(basis, &rev_axis)));

    let rev_face = MakeFace::surface_bounds(&surf, 0.0, angle, 0.0, 2.0 * PI, 1e-7)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();

    // End cap 1 at u = 0 (plane y = 0, normal -Y).
    let cap1_c = Arc::new(Curve::Circle(Circle::new(circ_ax, r_min).unwrap()));
    let cap1_e = MakeEdge::curve(&cap1_c).unwrap().edge().unwrap().clone();
    let cap1_w = MakeWire::from_edges(&[cap1_e]).unwrap().wire().unwrap().clone();
    let cap1_pln = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&circ_ax))));
    let cap1_f = MakeFace::surface_wire(&cap1_pln, &cap1_w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();

    // End cap 2 at u = angle (rotated around Z by `angle`).
    let cos_a = angle.cos();
    let sin_a = angle.sin();
    let cap2_ax = Ax2::new(
        Pnt::new(r_maj * cos_a, r_maj * sin_a, 0.0),
        Dir::new(-sin_a, cos_a, 0.0).unwrap(),
        Dir::new(cos_a, sin_a, 0.0).unwrap(),
    )
    .unwrap();
    let cap2_c = Arc::new(Curve::Circle(Circle::new(cap2_ax, r_min).unwrap()));
    let cap2_e = MakeEdge::curve(&cap2_c).unwrap().edge().unwrap().clone();
    let cap2_w = MakeWire::from_edges(&[cap2_e]).unwrap().wire().unwrap().clone();
    let cap2_pln = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&cap2_ax))));
    let cap2_f = MakeFace::surface_wire(&cap2_pln, &cap2_w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();

    let mut sew = Sewing::new(1e-5, true, true, true, false);
    sew.add(rev_face.as_shape()).unwrap();
    sew.add(cap1_f.as_shape()).unwrap();
    sew.add(cap2_f.as_shape()).unwrap();
    sew.perform().expect("Sewing::perform");
    let sewn = sew.sewed_shape();
    let ex = Explorer::find(sewn, ShapeEnum::Shell);
    assert!(ex.more(), "{label}: sewing did not produce a Shell");
    let sh = Shell::from_shape_unchecked(ex.current().clone());
    let mut solid = MakeSolid::from_shells(std::slice::from_ref(&sh))
        .unwrap()
        .shape()
        .clone();
    if volume_properties(&solid, false, false).unwrap().mass() < 0.0 {
        solid = MakeSolid::from_shells(&[sh.reversed()]).unwrap().shape().clone();
    }

    let expected_vol = (angle / (2.0 * PI)) * 2.0 * PI * PI * r_maj * r_min * r_min;
    let orig_vol = volume_properties(&solid, false, false).unwrap().mass();
    assert!(
        (orig_vol - expected_vol).abs() / expected_vol < 1e-4,
        "{label}: orig_vol={orig_vol}, expected={expected_vol}"
    );
    let ob = mesh_bbox(&solid);

    let step = write_step(&solid, label).expect("write_step solid");
    // a circle turned about an axis in its plane is written as the torus it is
    assert!(step.contains("TOROIDAL_SURFACE(") && !step.contains("SURFACE_OF_REVOLUTION"));
    let imp = read_step(step.as_bytes()).expect("read_step solid");
    assert!(imp.warnings.is_empty(), "{label} warnings: {:?}", imp.warnings);
    assert_eq!(imp.solids.len(), 1);

    let imp_vol = volume_properties(&imp.shape, false, false).unwrap().mass();
    assert!(
        (imp_vol - orig_vol).abs() / orig_vol < 1e-4,
        "{label}: solid volume mismatch: orig={orig_vol}, imp={imp_vol}"
    );
    let ib = mesh_bbox(&imp.shape);
    for (o, i) in [ob.0, ob.1, ob.2, ob.3, ob.4, ob.5]
        .into_iter()
        .zip([ib.0, ib.1, ib.2, ib.3, ib.4, ib.5])
    {
        assert!((o - i).abs() < 0.05, "{label}: bbox mismatch orig={ob:?}, imp={ib:?}");
    }
    assert_brep_valid(&imp.shape, &format!("{label} solid roundtrip"));
}

#[test]
fn occt_issue_1861_surface_of_revolution_full_circle_patches_and_solids() {
    // 1. Quarter-revolution, quarter-meridian corner patch (both Forward and Reversed).
    check_rev_circle_patch(0.0, PI / 2.0, 0.0, PI / 2.0, false, "rev_corner_q1");
    check_rev_circle_patch(0.0, PI / 2.0, 0.0, PI / 2.0, true, "rev_corner_q1_rev");

    // 2. Patch crossing U=0 and V=0.
    check_rev_circle_patch(-PI / 4.0, PI / 4.0, -PI / 3.0, PI / 3.0, false, "rev_crossing_zero");

    // 3. Large patch (> PI in U and V) — must NOT invert to smaller complementary lune!
    check_rev_circle_patch(0.0, 1.5 * PI, 0.0, 1.5 * PI, false, "rev_large_patch");

    // 4. Full V circle over partial U (elbow) and full U over partial V (outer band).
    check_rev_circle_patch(0.0, PI / 2.0, 0.0, 2.0 * PI, false, "rev_full_v_partial_u");
    check_rev_circle_patch(0.0, 2.0 * PI, -PI / 2.0, PI / 2.0, false, "rev_full_u_partial_v");

    // 5. Full U and Full V closed torus on SurfaceOfRevolution.
    check_rev_circle_patch(0.0, 2.0 * PI, 0.0, 2.0 * PI, false, "rev_full_u_full_v");

    // 6. Closed toroidal elbow solids (90 deg and 270 deg) on SurfaceOfRevolution(Circle, Axis).
    check_rev_circle_elbow_solid(PI / 2.0, "rev_elbow_solid_90");
    check_rev_circle_elbow_solid(1.5 * PI, "rev_elbow_solid_270");
}
