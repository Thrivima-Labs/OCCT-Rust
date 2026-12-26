//! Regression tests for brep-bench STEP writer/reader fixes:
//! - PARABOLA and HYPERBOLA curve export & round-trip
//! - Exact SPHERICAL_SURFACE emission for circle-based SurfaceOfRevolution (bmander bug #3)
//! - UV segmentation of folded Bezier patches (nurbs/folded-patch-notched-at-its-rim)
//! - Seam/equator-free SPHERICAL_SURFACE frame for tiny spherical caps (tangent/thin-lens)

use std::f64::consts::PI;
use std::sync::Arc;

use occt_bop::{Common, Cut};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeWire};
use occt_geom::{
    BezierSurface, Circle, Curve, HCurve, HSurface, Hyperbola, Parabola, Plane, Surface,
};
use occt_gp::{gp, Ax2, Ax3, Dir, Pnt};
use occt_gprop::{surface_properties, volume_properties};
use occt_io::{read_step, write_step};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::revol::MakeRevol;
use occt_sewing::Sewing;
use occt_topo::top_exp::Explorer;
use occt_topo::{ShapeEnum, Shell};

#[test]
fn step_paraboloid_and_hyperboloid_export_and_roundtrip() {
    // 1. Paraboloid of revolution: z = r^2 / (4*f), f = 2, H = 8 => V = pi * (4*f*H) * H / 2 = 256*pi
    let focal = 2.0;
    let h = 8.0;
    let frame = Ax2::new(gp::ORIGIN, gp::DY, gp::DZ).unwrap();
    let parab: HCurve = Arc::new(Curve::Parabola(Parabola::new(frame, focal).unwrap()));
    let u_rim = (4.0 * focal * h).sqrt();
    let vertex = Pnt::new(0.0, 0.0, 0.0);
    let rim = Pnt::new(u_rim, 0.0, h);
    let top = Pnt::new(0.0, 0.0, h);
    let e_arc = MakeEdge::curve_points_params(&parab, &vertex, &rim, 0.0, u_rim)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e_top = MakeEdge::from_points(&rim, &top).unwrap().edge().unwrap().clone();
    let e_axis = MakeEdge::from_points(&top, &vertex).unwrap().edge().unwrap().clone();
    let wire = MakeWire::from_edges(&[e_arc, e_top, e_axis]).unwrap().wire().unwrap().clone();
    let pl: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&frame))));
    let sec = MakeFace::surface_wire(&pl, &wire, true).unwrap().face_result().unwrap().clone();
    let paraboloid = MakeRevol::full(sec.as_shape(), &gp::OZ, true)
        .unwrap()
        .shape()
        .clone();

    let step = write_step(&paraboloid, "paraboloid").expect("write_step paraboloid");
    assert!(step.contains("PARABOLA("), "STEP should contain PARABOLA entity");
    let imp = read_step(step.as_bytes()).expect("read_step paraboloid");
    let v_orig = volume_properties(&paraboloid, false, false).unwrap().mass().abs();
    let v_imp = volume_properties(&imp.shape, false, false).unwrap().mass().abs();
    assert!(
        (v_imp - v_orig).abs() / v_orig < 1e-4,
        "paraboloid roundtrip volume mismatch: orig={v_orig}, imp={v_imp}"
    );

    // 2. One-sheet hyperboloid of revolution: r = A * cosh(u), z = C * sinh(u), A=4, C=6, H=6
    let a = 4.0;
    let c = 6.0;
    let hh = 6.0;
    let hframe = Ax2::new(gp::ORIGIN, Dir::new(0.0, -1.0, 0.0).unwrap(), gp::DX).unwrap();
    let branch: HCurve = Arc::new(Curve::Hyperbola(Hyperbola::new(hframe, a, c).unwrap()));
    let u_hi = (hh / c).asinh();
    let u_lo = -u_hi;
    let r_rim = a * (1.0 + hh * hh / (c * c)).sqrt();
    let low = Pnt::new(r_rim, 0.0, -hh);
    let high = Pnt::new(r_rim, 0.0, hh);
    let top_p = Pnt::new(0.0, 0.0, hh);
    let bot_p = Pnt::new(0.0, 0.0, -hh);
    let he_arc = MakeEdge::curve_points_params(&branch, &low, &high, u_lo, u_hi)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let he_top = MakeEdge::from_points(&high, &top_p).unwrap().edge().unwrap().clone();
    let he_axis = MakeEdge::from_points(&top_p, &bot_p).unwrap().edge().unwrap().clone();
    let he_bot = MakeEdge::from_points(&bot_p, &low).unwrap().edge().unwrap().clone();
    let hwire = MakeWire::from_edges(&[he_arc, he_top, he_axis, he_bot])
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let hpl: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&hframe))));
    let hsec = MakeFace::surface_wire(&hpl, &hwire, true).unwrap().face_result().unwrap().clone();
    let hyperboloid = MakeRevol::full(hsec.as_shape(), &gp::OZ, true)
        .unwrap()
        .shape()
        .clone();

    let hstep = write_step(&hyperboloid, "hyperboloid").expect("write_step hyperboloid");
    assert!(hstep.contains("HYPERBOLA("), "STEP should contain HYPERBOLA entity");
    let himp = read_step(hstep.as_bytes()).expect("read_step hyperboloid");
    let hv_orig = volume_properties(&hyperboloid, false, false).unwrap().mass().abs();
    let hv_imp = volume_properties(&himp.shape, false, false).unwrap().mass().abs();
    assert!(
        (hv_imp - hv_orig).abs() / hv_orig < 1e-4,
        "hyperboloid roundtrip volume mismatch: orig={hv_orig}, imp={hv_imp}"
    );
}

#[test]
fn step_revolved_off_meridian_circle_exports_exact_sphere() {
    // A circle of radius 0.5 at (2, 0, 0) with normal (1, 0, 0) revolved about Z sweeps an exact
    // spherical band of radius sqrt(2^2 + 0.5^2) centered at the origin.
    let r_circ = 0.5;
    let x0 = 2.0;
    let ax2 = Ax2::new(Pnt::new(x0, 0.0, 0.0), gp::DX, gp::DY).unwrap();
    let circ: HCurve = Arc::new(Curve::Circle(Circle::new(ax2, r_circ).unwrap()));
    // Take only the front half of the circle (angle in [-pi/2, pi/2], y >= 0..no, cos >= 0 -> y>=0)
    // Wait: X=DY, Y=DZ => P(t) = (2, 0.5 cos t, 0.5 sin t).
    let edge = MakeEdge::curve_params(&circ, -0.4 * PI, 0.4 * PI)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let rev = MakeRevol::new(edge.as_shape(), &gp::OZ, 0.5 * PI, false)
        .unwrap()
        .shape()
        .clone();

    let step = write_step(&rev, "revolved_circle_sphere").expect("write_step");
    assert!(
        step.contains("SPHERICAL_SURFACE("),
        "circle revolved into sphere must export as SPHERICAL_SURFACE, not self-overlapping SURFACE_OF_REVOLUTION:\n{step}"
    );
    assert!(
        !step.contains("SURFACE_OF_REVOLUTION("),
        "should not emit SURFACE_OF_REVOLUTION for spherical circle sweep"
    );
    let imp = read_step(step.as_bytes()).expect("read_step");
    let a_orig = surface_properties(&rev, false).unwrap().mass();
    let a_imp = surface_properties(&imp.shape, false).unwrap().mass();
    assert!(
        (a_imp - a_orig).abs() / a_orig < 1e-4,
        "sphere-revolution area mismatch: orig={a_orig}, imp={a_imp}"
    );
}

#[test]
fn step_folded_bezier_patch_segments_to_face_uv_bounds() {
    let xs = [1.0, 0.0, -1.0 / 3.0, 0.0, 1.0];
    let zs = [0.8, 0.2, 0.8, 0.2, 0.8];
    let mut poles = Vec::with_capacity(10);
    for (&x, &z) in xs.iter().zip(zs.iter()) {
        poles.push(Pnt::new(x, 0.0, z));
        poles.push(Pnt::new(x, 1.0, z + 0.1));
    }
    let patch = BezierSurface::new(&poles, 2).unwrap();
    let patch_surf: HSurface = Arc::new(Surface::Bezier(patch.clone()));
    let top = MakeFace::surface_bounds(&patch_surf, 13.0 / 20.0, 1.0, 0.0, 1.0, 1e-9)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();

    let mut part = patch;
    part.segment(13.0 / 20.0, 1.0, 0.0, 1.0).unwrap();
    let nu = part.nb_u_poles();
    let nv = part.nb_v_poles();
    let mut part_rows = Vec::new();
    for i in 1..=nu {
        let mut row = Vec::new();
        for j in 1..=nv {
            row.push(part.pole(i, j).unwrap().coord());
        }
        part_rows.push(row);
    }
    let mk_bez = |rows: &[Vec<(f64, f64, f64)>]| -> HSurface {
        let nbv = rows[0].len();
        let ps: Vec<Pnt> = rows
            .iter()
            .flat_map(|r| r.iter().map(|&(x, y, z)| Pnt::new(x, y, z)))
            .collect();
        Arc::new(Surface::Bezier(BezierSurface::new(&ps, nbv).unwrap()))
    };
    let floor_rows: Vec<Vec<(f64, f64, f64)>> = part_rows
        .iter()
        .map(|row| row.iter().map(|&(x, y, _)| (x, y, 0.0)).collect())
        .collect();
    let floor = MakeFace::surface(&mk_bez(&floor_rows), 1e-9)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();

    let rims: Vec<Vec<(f64, f64, f64)>> = vec![
        part_rows[0].clone(),
        part_rows[part_rows.len() - 1].clone(),
        part_rows.iter().map(|r| r[0]).collect(),
        part_rows.iter().map(|r| r[r.len() - 1]).collect(),
    ];
    let mut sewing = Sewing::new(1e-7, true, true, true, false);
    sewing.add(top.as_shape()).unwrap();
    sewing.add(floor.as_shape()).unwrap();
    for rim in rims {
        let wall_rows: Vec<Vec<(f64, f64, f64)>> = rim
            .iter()
            .map(|&(x, y, z)| vec![(x, y, 0.0), (x, y, z)])
            .collect();
        let wall = MakeFace::surface(&mk_bez(&wall_rows), 1e-9)
            .unwrap()
            .face_result()
            .unwrap()
            .clone();
        sewing.add(wall.as_shape()).unwrap();
    }
    sewing.perform().unwrap();
    let ex = Explorer::find(sewing.sewed_shape(), ShapeEnum::Shell);
    assert!(ex.more());
    let shell = Shell::from_shape_unchecked(ex.current().clone());
    let solid = MakeSolid::from_shells(&[shell]).unwrap().solid().clone();

    let notch = MakeBox::from_pnt(&Pnt::new(0.05, -1.0, -1.0), 0.45, 1.5, 4.0)
        .solid()
        .unwrap()
        .into_shape();
    let cut_op = Cut::new(solid.as_shape().clone(), notch);
    assert!(cut_op.is_done());

    let step = write_step(cut_op.shape(), "folded_patch").expect("write_step folded_patch");
    // The folded pole (-0.333333...) lies at u=0.5 outside [0.65, 1.0] and MUST NOT appear!
    assert!(
        !step.contains("-0.3333333333333333"),
        "Bezier patch should be segmented to [0.65, 1.0] so folded half is absent"
    );
    let imp = read_step(step.as_bytes()).expect("read_step folded_patch");
    let v_orig = volume_properties(cut_op.shape(), false, false).unwrap().mass().abs();
    let v_imp = volume_properties(&imp.shape, false, false).unwrap().mass().abs();
    assert!(
        (v_imp - v_orig).abs() / v_orig < 1e-4,
        "folded_patch roundtrip volume mismatch: orig={v_orig}, imp={v_imp}"
    );
}

#[test]
fn step_thin_lens_spherical_cap_frame() {
    let s1 = MakeOneAxis::sphere_center(Pnt::new(0.0, 0.0, 0.0), 5.0)
        .solid()
        .unwrap()
        .into_shape();
    let s2 = MakeOneAxis::sphere_center(Pnt::new(9.999999, 0.0, 0.0), 5.0)
        .solid()
        .unwrap()
        .into_shape();
    let lens = Common::new(s1, s2);
    assert!(lens.is_done());
    let step = write_step(lens.shape(), "thin_lens").expect("write_step thin_lens");
    // Verify sphere axes were reoriented away from the cap's equator/seam.
    assert!(step.contains("SPHERICAL_SURFACE("));
    assert!(
        !step.contains("DIRECTION('',(0.,0.,1.0));\n#20 = DIRECTION('',(1.0,0.,0.));"),
        "small spherical cap should have reoriented sphere frame away from seam/equator"
    );
}

#[test]
fn step_read_collapsed_bspline_inserts_degenerated_edge() {
    use occt_brepbuilder::MakeFace;
    use occt_geom::{BSplineSurface, HSurface, Surface};

    // Triangular B-spline patch whose u=1 boundary collapses to the apex (0, 0, 10):
    // read_step must restore its degenerated UV edge and preserve its surface area (50.0).
    let poles = vec![
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(0.0, 0.0, 10.0),
        Pnt::new(10.0, 0.0, 0.0),
        Pnt::new(0.0, 0.0, 10.0),
    ];
    let bs = BSplineSurface::new(&poles, 2, &[0.0, 1.0], &[0.0, 1.0], &[2, 2], &[2, 2], 1, 1, false, false).unwrap();
    let hs: HSurface = Arc::new(Surface::BSpline(bs));
    let f_top = MakeFace::surface(&hs, 1e-7).unwrap().face_result().unwrap().as_shape().clone();

    let step = write_step(&f_top, "collapsed_patch").expect("write_step collapsed_patch");
    let imp = read_step(step.as_bytes()).expect("read_step collapsed_patch");
    let a_orig = occt_gprop::surface_properties_eps(&f_top, 1e-7, false).unwrap().0.mass().abs();
    let a_imp = occt_gprop::surface_properties_eps(&imp.shape, 1e-7, false).unwrap().0.mass().abs();
    assert!(
        (a_imp - a_orig).abs() / a_orig < 1e-5,
        "collapsed B-spline patch area mismatch: orig={a_orig}, imp={a_imp}"
    );
}
