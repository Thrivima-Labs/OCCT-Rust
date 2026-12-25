//! A plate cut by the sweep of a drum sliding almost edge-on (2e-6° and 1e-5° off), as a solid sweep
//! writes it: a prism whose ends are half-ellipses about 5e-8 wide. At 2e-6° the prism's edges lie
//! farther from its end faces than their tolerance (OCCT's checker says InvalidCurveOnSurface), so
//! the plate's section with an end face stops at the face's boundary in parameter space, 2e-6 away
//! from the vertex where the prism's edge crosses the plate. OCCT 8.0.2 builds plate faces whose
//! section loops do not close and reports success (volume 144, nothing cut); the filler here refuses.

use occt_bop::{BopAlertKind, Cut};
use occt_brepbuilder2::brep_lib::same_parameter::same_parameter_shape;
use occt_check::Analyzer;
use occt_gprop::volume_properties_eps;
use occt_topo::Shape;

fn read(s: &str) -> Shape {
    occt_topo::brep_tools::read(s).unwrap().shape
}

fn is_valid(s: &Shape) -> bool {
    Analyzer::new(s, true)
        .and_then(|a| a.is_valid_shape())
        .unwrap_or(false)
}

fn volume(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-9, false, false)
        .unwrap()
        .0
        .mass()
}

#[test]
fn cut_refuses_a_section_that_ends_inside_both_faces() {
    let plate = read(include_str!("data/drum_2e-6_plate.brep"));
    let prism = read(include_str!("data/drum_2e-6_prism.brep"));
    assert!(
        !is_valid(&prism),
        "the fixture's prism is meant to be out of tolerance"
    );
    let cut = Cut::new(plate, prism);
    assert!(
        !cut.is_done(),
        "a cut whose plate sections do not close must not report done"
    );
    assert!(cut.report().has_error(BopAlertKind::SectionEndsInsideFaces));
}

#[test]
fn cut_by_the_same_prism_once_its_tolerances_are_true() {
    // BRepLib::SameParameter gives the edges the tolerance their real distance needs; OCCT then
    // cuts it to 119.999992985 as well.
    let plate = read(include_str!("data/drum_2e-6_plate.brep"));
    let prism = read(include_str!("data/drum_2e-6_prism.brep"));
    same_parameter_shape(&prism, 1e-7, true).unwrap();
    assert!(is_valid(&prism));
    let cut = Cut::new(plate, prism);
    assert!(cut.is_done());
    let r = cut.shape();
    assert!(is_valid(r));
    let v = volume(r);
    assert!((v - 119.999_992_985).abs() < 1e-7, "volume {v}");
}

#[test]
fn cut_by_the_drum_a_little_farther_off_edge_on() {
    // OCCT: 119.999997660.
    let plate = read(include_str!("data/drum_1e-5_plate.brep"));
    let prism = read(include_str!("data/drum_1e-5_prism.brep"));
    let cut = Cut::new(plate, prism);
    assert!(cut.is_done());
    let r = cut.shape();
    assert!(is_valid(r));
    let v = volume(r);
    assert!((v - 119.999_997_66).abs() < 1e-6, "volume {v}");
}
