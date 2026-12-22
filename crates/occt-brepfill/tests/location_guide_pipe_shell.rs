//! Integration tests for `GeomFill_LocationGuide` and `MakePipeShell::set_mode_auxiliary_spine`
//! covering `loft/twisted-tapering-square`, `loft/twisted-thin-blade`, and `CurvilinearEquivalence`.

use std::f64::consts::{FRAC_PI_4, PI, SQRT_2, TAU};
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeWire};
use occt_brepbuilder2::brep_lib::build_curves3d;
use occt_brepfill::api::MakePipeShell;
use occt_brepfill::TypeOfContact;
use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{ConicalSurface, CylindricalSurface, HSurface, Shape as GeomShape, Surface};
use occt_geomfill::law::{LawFunc, LawLinear};
use occt_gp::{Ax3, Dir2d, Pnt, Pnt2d, D};
use occt_gprop::volume_properties;
use occt_topo::Wire;

fn polygon_wire(pts: &[Pnt]) -> Wire {
    let n = pts.len();
    let mut edges = Vec::with_capacity(n);
    for i in 0..n {
        edges.push(
            MakeEdge::from_points(&pts[i], &pts[(i + 1) % n])
                .unwrap()
                .edge()
                .unwrap()
                .clone(),
        );
    }
    MakeWire::from_edges(&edges).unwrap().wire().unwrap().clone()
}

#[test]
fn pipe_shell_auxiliary_spine_twisted_tapering_square() {
    const HEIGHT: f64 = 40.0;
    const HALF_START: f64 = 15.0;
    const HALF_END: f64 = 5.0;
    const TURN: f64 = PI;

    let slope = (HALF_END - HALF_START) * SQRT_2 / HEIGHT;
    let angle = slope.atan();
    let cone: HSurface = Arc::new(Surface::Cone(
        ConicalSurface::new(
            Ax3::from_pnt_d_d(Pnt::new(0.0, 0.0, 0.0), D::Z, D::X),
            angle,
            HALF_START * SQRT_2,
        )
        .unwrap(),
    ));
    let du = TURN / HEIGHT;
    let dv = 1.0 / angle.cos();
    let run = du.hypot(dv);
    let line: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(
        Pnt2d::new(FRAC_PI_4, 0.0),
        Dir2d::new(du, dv).unwrap(),
    )));
    let guide_edge = MakeEdge::pcurve_params(&line, &cone, 0.0, HEIGHT * run)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    build_curves3d(guide_edge.as_shape(), 1e-9, GeomShape::C2, 14, 0).unwrap();
    let spiral = MakeWire::from_edges(&[guide_edge]).unwrap().wire().unwrap().clone();

    let h = HALF_START;
    let foot = polygon_wire(&[
        Pnt::new(h, h, 0.0),
        Pnt::new(-h, h, 0.0),
        Pnt::new(-h, -h, 0.0),
        Pnt::new(h, -h, 0.0),
    ]);
    let axis_edge = MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(0.0, 0.0, HEIGHT))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let axis = MakeWire::from_edges(&[axis_edge]).unwrap().wire().unwrap().clone();

    let taper = LawFunc::from_linear(LawLinear::with_values(
        0.0,
        1.0,
        HEIGHT,
        HALF_END / HALF_START,
    ));
    let mut pipe = MakePipeShell::new(&axis);
    pipe.set_mode_auxiliary_spine(&spiral, false, TypeOfContact::NoContact)
        .unwrap();
    pipe.set_law(foot.as_shape(), taper, false, false).unwrap();
    pipe.set_tolerance(1e-7, 1e-7, 1e-6);
    pipe.set_max_degree(14);
    pipe.build().unwrap();
    assert!(pipe.is_done(), "MakePipeShell failed on twisted tapering square");
    assert!(pipe.make_solid().unwrap(), "MakePipeShell failed to close into solid");

    // Cavalieri's principle: cross-section at height z is a square of side 2*s(z),
    // s(z) = HALF_START + (HALF_END - HALF_START)*z/HEIGHT, so exact volume is
    // 4 * HEIGHT / 3 * (a^2 + a*b + b^2) = 4 * 40 / 3 * (225 + 75 + 25) = 17333.3333...
    let expected = 4.0 * HEIGHT / 3.0 * (HALF_START * HALF_START + HALF_START * HALF_END + HALF_END * HALF_END);
    let vol = volume_properties(pipe.shape(), false, false).unwrap().mass().abs();
    assert!(
        (vol - expected).abs() / expected < 1e-5,
        "twisted tapering square volume mismatch: got {vol}, expected {expected}"
    );
}

#[test]
fn pipe_shell_auxiliary_spine_twisted_thin_blade() {
    const HEIGHT: f64 = 60.0;
    const HALF_LENGTH: f64 = 20.0;
    const HALF_WIDTH: f64 = 0.2;
    const TURN: f64 = TAU;

    let radius = HALF_LENGTH.hypot(HALF_WIDTH);
    let cyl: HSurface = Arc::new(Surface::Cylinder(
        CylindricalSurface::new(Ax3::from_pnt_d_d(Pnt::new(0.0, 0.0, 0.0), D::Z, D::X), radius)
            .unwrap(),
    ));
    let du = TURN / HEIGHT;
    let dv = 1.0;
    let line: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(
        Pnt2d::new(HALF_WIDTH.atan2(HALF_LENGTH), 0.0),
        Dir2d::new(du, dv).unwrap(),
    )));
    let guide_edge = MakeEdge::pcurve_params(&line, &cyl, 0.0, HEIGHT * du.hypot(dv))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    build_curves3d(guide_edge.as_shape(), 1e-9, GeomShape::C2, 14, 0).unwrap();
    let helix = MakeWire::from_edges(&[guide_edge]).unwrap().wire().unwrap().clone();

    let (a, b) = (HALF_LENGTH, HALF_WIDTH);
    let foot = polygon_wire(&[
        Pnt::new(a, b, 0.0),
        Pnt::new(-a, b, 0.0),
        Pnt::new(-a, -b, 0.0),
        Pnt::new(a, -b, 0.0),
    ]);
    let axis_edge = MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(0.0, 0.0, HEIGHT))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let axis = MakeWire::from_edges(&[axis_edge]).unwrap().wire().unwrap().clone();

    // Test both Plan (curvilinear_equivalence = false) and AC (curvilinear_equivalence = true).
    for &curvilinear in &[false, true] {
        let mut pipe = MakePipeShell::new(&axis);
        pipe.set_mode_auxiliary_spine(&helix, curvilinear, TypeOfContact::NoContact)
            .unwrap();
        pipe.add(foot.as_shape(), false, false).unwrap();
        pipe.set_tolerance(1e-7, 1e-7, 1e-6);
        pipe.set_max_degree(14);
        pipe.build().unwrap();
        assert!(
            pipe.is_done(),
            "MakePipeShell failed on twisted thin blade (curvilinear={curvilinear})"
        );
        assert!(
            pipe.make_solid().unwrap(),
            "MakePipeShell failed to close thin blade into solid (curvilinear={curvilinear})"
        );

        let expected = 4.0 * HALF_LENGTH * HALF_WIDTH * HEIGHT;
        let vol = volume_properties(pipe.shape(), false, false).unwrap().mass().abs();
        assert!(
            (vol - expected).abs() / expected < 1e-5,
            "twisted thin blade volume mismatch (curvilinear={curvilinear}): got {vol}, expected {expected}"
        );
    }
}
