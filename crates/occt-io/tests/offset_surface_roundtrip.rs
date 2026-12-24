//! STEP OFFSET_SURFACE: a sheet of revolution with an elliptic meridian thickened to both sides has two faces on
//! offset surfaces of the sheet's surface of revolution. Written and read back, the solid keeps its volume
//! and area and stays valid.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::MakeEdge;
use occt_check::Analyzer;
use occt_geom::{Curve, Ellipse};
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::{surface_properties, volume_properties};
use occt_io::{read_step, write_step};
use occt_offset::api::MakeThickSolid;

#[test]
fn thickened_sheet_of_revolution_roundtrip() {
    let ell = Ellipse::new(
        Ax2::new(Pnt::new(6.0, 0.0, 0.0), Dir::DY, Dir::DZ).unwrap(),
        5.0,
        3.0,
    )
    .unwrap();
    let edge = MakeEdge::curve_params(
        &Arc::new(Curve::Ellipse(ell)),
        PI / 2.0 - 1.0,
        PI / 2.0 + 1.0,
    )
    .unwrap()
    .edge()
    .unwrap()
    .clone();
    let sheet = occt_prim::revol::MakeRevol::new(edge.as_shape(), &occt_gp::gp::OZ, 2.0 * PI, true)
        .unwrap()
        .shape()
        .clone();
    let mut ts = MakeThickSolid::new();
    ts.make_thick_solid_by_simple_both_sides(&sheet, 0.5, 0.5);
    assert!(ts.is_done());
    let solid = ts.shape().clone();
    let step = write_step(&solid, "offset surfaces").expect("write_step");
    assert_eq!(
        step.matches("OFFSET_SURFACE(").count(),
        2,
        "two offset surfaces in the file"
    );
    let imp = read_step(step.as_bytes()).expect("read_step");
    assert_eq!(imp.solids.len(), 1);
    let (v0, v1) = (
        volume_properties(&solid, false, false).unwrap().mass(),
        volume_properties(&imp.shape, false, false).unwrap().mass(),
    );
    let (a0, a1) = (
        surface_properties(&solid, false).unwrap().mass(),
        surface_properties(&imp.shape, false).unwrap().mass(),
    );
    assert!((v1 - v0).abs() <= 1e-9 * v0, "volume {v0} -> {v1}");
    assert!((a1 - a0).abs() <= 1e-9 * a0, "area {a0} -> {a1}");
    assert!(
        Analyzer::new(&imp.shape, true)
            .unwrap()
            .is_valid_shape()
            .unwrap(),
        "read back valid"
    );
}
