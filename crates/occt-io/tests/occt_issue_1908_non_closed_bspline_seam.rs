// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//
// Regression test for upstream OCCT #1908:
// STEP import of a face/solid on a non-closed (non-periodic clamped) B-spline surface whose
// u_min and u_max boundary curves coincide geometrically in 3D.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeWire};
use occt_check::Analyzer;
use occt_geom::{BSplineSurface, Circle, Curve, GeomSurface, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt};
use occt_gprop::{surface_properties, volume_properties};
use occt_io::{read_step, write_step};
use occt_sewing::Sewing;
use occt_topo::{Explorer, Shape, ShapeEnum, Shell};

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

/// Build a non-periodic clamped rational B-spline cylinder of radius `r` and height `h`
/// (`is_u_periodic() == false`) whose `u = 0` and `u = 1` boundary curves coincide identically in 3D.
/// When `end_perturbation > 0`, slightly shifts the last column's x-coordinate within `1e-5` so
/// even `BSplineSurface::is_u_closed()` returns `false` (strictly non-closed B-spline surface whose
/// two ends meet within tolerance, matching OCCT #1908!).
fn make_clamped_bspline_tube_surface(r: f64, h: f64, end_perturbation: f64) -> Arc<Surface> {
    let w_diag = std::f64::consts::FRAC_1_SQRT_2;
    let ring: [(f64, f64, f64); 9] = [
        (r, 0.0, 1.0),
        (r, r, w_diag),
        (0.0, r, 1.0),
        (-r, r, w_diag),
        (-r, 0.0, 1.0),
        (-r, -r, w_diag),
        (0.0, -r, 1.0),
        (r, -r, w_diag),
        (r + end_perturbation, 0.0, 1.0),
    ];
    let mut poles = Vec::with_capacity(9 * 2);
    let mut weights = Vec::with_capacity(9 * 2);
    for &(x, y, w) in &ring {
        poles.push(Pnt::new(x, y, 0.0));
        poles.push(Pnt::new(x, y, h));
        weights.push(w);
        weights.push(w);
    }
    let u_knots = [0.0, 0.25, 0.5, 0.75, 1.0];
    let u_mults = [3, 2, 2, 2, 3];
    let v_knots = [0.0, 1.0];
    let v_mults = [2, 2];

    let bs = BSplineSurface::new_rational(
        &poles, &weights, 2, &u_knots, &v_knots, &u_mults, &v_mults, 2, 1, false, false,
    )
    .expect("clamped NURBS tube");
    assert!(!bs.is_u_periodic());
    if end_perturbation > 1e-6 {
        assert!(!bs.is_u_closed(), "expected strictly non-closed BSplineSurface");
    }
    Arc::new(Surface::BSpline(bs))
}

#[test]
fn occt_issue_1908_non_periodic_bspline_tube_full_partial_and_solid() {
    let r = 10.0;
    let h = 25.0;
    let surf = make_clamped_bspline_tube_surface(r, h, 0.0);

    // 1. Full closed tube face spanning u in [0, 1], v in [0, 1] (closed seam edge at u=0 / u=1).
    let full_face = MakeFace::surface(&surf, 1e-7)
        .expect("MakeFace full tube")
        .face_result()
        .unwrap()
        .clone();
    let expected_full_area = 2.0 * PI * r * h;
    let orig_full_area = surface_properties(full_face.as_shape(), false).unwrap().mass();
    assert!(
        (orig_full_area - expected_full_area).abs() / expected_full_area < 5e-3,
        "orig full tube area={orig_full_area}, expected={expected_full_area}"
    );
    assert_brep_valid(full_face.as_shape(), "full tube orig");

    let step_full =
        write_step(full_face.as_shape(), "clamped_bspline_tube").expect("write_step full");
    let imp_full = read_step(step_full.as_bytes()).expect("read_step full");
    assert!(imp_full.warnings.is_empty(), "full warnings: {:?}", imp_full.warnings);
    let imp_full_area = surface_properties(&imp_full.shape, false).unwrap().mass();
    assert!(
        (imp_full_area - orig_full_area).abs() / orig_full_area < 1e-4,
        "imp full tube area={imp_full_area}, orig={orig_full_area}"
    );
    assert_brep_valid(&imp_full.shape, "full tube roundtrip");

    // 2. Partial face ENDING right at u_max = 1.0 (where u=0 and u=1 meet in 3D!).
    let half_hi = MakeFace::surface_bounds(&surf, 0.5, 1.0, 0.0, 1.0, 1e-7)
        .expect("MakeFace half tube ending at u_max")
        .face_result()
        .unwrap()
        .clone();
    let orig_hi_area = surface_properties(half_hi.as_shape(), false).unwrap().mass();
    assert_brep_valid(half_hi.as_shape(), "half_hi orig");

    let step_hi = write_step(half_hi.as_shape(), "clamped_bspline_half_hi").expect("write_step hi");
    let imp_hi = read_step(step_hi.as_bytes()).expect("read_step hi");
    assert!(imp_hi.warnings.is_empty(), "half_hi warnings: {:?}", imp_hi.warnings);
    let imp_hi_area = surface_properties(&imp_hi.shape, false).unwrap().mass();
    assert!(
        (imp_hi_area - orig_hi_area).abs() / orig_hi_area < 1e-4,
        "imp_hi_area={imp_hi_area}, orig={orig_hi_area}"
    );
    assert_brep_valid(&imp_hi.shape, "half_hi roundtrip");

    // 3. Partial face STARTING at u_min = 0.0 (u in [0.0, 0.5]).
    let half_lo = MakeFace::surface_bounds(&surf, 0.0, 0.5, 0.0, 1.0, 1e-7)
        .expect("MakeFace half tube starting at u_min")
        .face_result()
        .unwrap()
        .clone();
    let orig_lo_area = surface_properties(half_lo.as_shape(), false).unwrap().mass();
    let step_lo = write_step(half_lo.as_shape(), "clamped_bspline_half_lo").expect("write_step lo");
    let imp_lo = read_step(step_lo.as_bytes()).expect("read_step lo");
    assert!(imp_lo.warnings.is_empty(), "half_lo warnings: {:?}", imp_lo.warnings);
    let imp_lo_area = surface_properties(&imp_lo.shape, false).unwrap().mass();
    assert!(
        (imp_lo_area - orig_lo_area).abs() / orig_lo_area < 1e-4,
        "imp_lo_area={imp_lo_area}, orig={orig_lo_area}"
    );
    assert_brep_valid(&imp_lo.shape, "half_lo roundtrip");

    // 4. Strictly non-closed B-spline surface (`is_u_closed() == false`, ends meet within 5e-6 mm)
    //    with a face ending at u_max = 1.0!
    let non_closed_surf = make_clamped_bspline_tube_surface(r, h, 5e-6);
    let nc_half = MakeFace::surface_bounds(&non_closed_surf, 0.5, 1.0, 0.0, 1.0, 1e-5)
        .expect("MakeFace strictly non-closed half")
        .face_result()
        .unwrap()
        .clone();
    let orig_nc_area = surface_properties(nc_half.as_shape(), false).unwrap().mass();
    let step_nc = write_step(nc_half.as_shape(), "non_closed_bspline_half").expect("write_step nc");
    let imp_nc = read_step(step_nc.as_bytes()).expect("read_step nc");
    assert!(imp_nc.warnings.is_empty(), "nc warnings: {:?}", imp_nc.warnings);
    let imp_nc_area = surface_properties(&imp_nc.shape, false).unwrap().mass();
    assert!(
        (imp_nc_area - orig_nc_area).abs() / orig_nc_area < 1e-4,
        "imp_nc_area={imp_nc_area}, orig={orig_nc_area}"
    );
    assert_brep_valid(&imp_nc.shape, "strictly non-closed half roundtrip");

    // 5. Closed SOLID formed from the non-periodic clamped B-spline cylinder + 2 planar circular caps!
    let bot_ax = Ax2::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let top_ax = Ax2::new(
        Pnt::new(0.0, 0.0, h),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let bot_c = Arc::new(Curve::Circle(Circle::new(bot_ax, r).unwrap()));
    let top_c = Arc::new(Curve::Circle(Circle::new(top_ax, r).unwrap()));
    let bot_w = MakeWire::from_edges(&[MakeEdge::curve(&bot_c).unwrap().edge().unwrap().clone()])
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let top_w = MakeWire::from_edges(&[MakeEdge::curve(&top_c).unwrap().edge().unwrap().clone()])
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let bot_f = MakeFace::surface_wire(
        &Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&bot_ax)))),
        &bot_w,
        true,
    )
    .unwrap()
    .face_result()
    .unwrap()
    .clone();
    let top_f = MakeFace::surface_wire(
        &Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&top_ax)))),
        &top_w,
        true,
    )
    .unwrap()
    .face_result()
    .unwrap()
    .clone();

    let mut sew = Sewing::new(1e-5, true, true, true, false);
    sew.add(full_face.as_shape()).unwrap();
    sew.add(bot_f.as_shape()).unwrap();
    sew.add(top_f.as_shape()).unwrap();
    sew.perform().expect("Sewing::perform tube solid");
    let sewn = sew.sewed_shape();
    let ex = Explorer::find(sewn, ShapeEnum::Shell);
    assert!(ex.more(), "tube solid sewing did not produce a Shell");
    let sh = Shell::from_shape_unchecked(ex.current().clone());
    let mut solid = MakeSolid::from_shells(std::slice::from_ref(&sh))
        .unwrap()
        .shape()
        .clone();
    if volume_properties(&solid, false, false).unwrap().mass() < 0.0 {
        solid = MakeSolid::from_shells(&[sh.reversed()]).unwrap().shape().clone();
    }

    let expected_vol = PI * r * r * h;
    let orig_vol = volume_properties(&solid, false, false).unwrap().mass();
    assert!(
        (orig_vol - expected_vol).abs() / expected_vol < 1e-2,
        "orig tube solid vol={orig_vol}, expected={expected_vol}"
    );

    let step_sol = write_step(&solid, "clamped_bspline_tube_solid").expect("write_step solid");
    let imp_sol = read_step(step_sol.as_bytes()).expect("read_step solid");
    assert!(imp_sol.warnings.is_empty(), "solid warnings: {:?}", imp_sol.warnings);
    assert_eq!(imp_sol.solids.len(), 1);
    let imp_vol = volume_properties(&imp_sol.shape, false, false).unwrap().mass();
    assert!(
        (imp_vol - orig_vol).abs() / orig_vol < 1e-4,
        "imp tube solid vol={imp_vol}, orig={orig_vol}"
    );
    assert_brep_valid(&imp_sol.shape, "clamped bspline tube solid roundtrip");
}
