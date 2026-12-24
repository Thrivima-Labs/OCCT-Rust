//! The intersection join of the general offset engine (`occt_offset::engine::OffsetEngine`, the
//! classic path of `BRepOffset_MakeOffset` with `GeomAbs_Intersection`, not in the
//! complete-intersection mode) against OCCT 8.0.2 run on the same inputs
//! (`BRepOffset_MakeOffset(S, Offset, 1e-7, Skin, false, false, GeomAbs_Intersection, true)`):
//! volume, area, faces/edges/vertices, validity.
#![allow(clippy::excessive_precision)]

use occt_brepbuilder::MakePolygon;
use occt_check::Analyzer;
use occt_gp::{Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::engine::OffsetEngine;
use occt_offset::JoinType;
use occt_prim::api::MakeBox;
use occt_prim::prism::MakePrism;
use occt_topo::{Shape, ShapeEnum};

fn count(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = occt_topo::top_tools::IndexedMapOfShape::new();
    occt_topo::top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

/// The open polyline through `pts` pushed 8 along y.
fn sheet(pts: &[Pnt]) -> Shape {
    let w = MakePolygon::from_points(pts, false)
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    MakePrism::new(w.as_shape(), &Vec3::new(0.0, 8.0, 0.0), false, true)
        .unwrap()
        .shape
        .clone()
}

/// The polyline (10,0,0) → (0,0,0) → (10 cos a, 0, 10 sin a) pushed 8 along y: two flat faces
/// meeting at the crease x = z = 0.
fn bracket(angle_deg: f64) -> Shape {
    let a = angle_deg.to_radians();
    sheet(&[
        Pnt::new(10.0, 0.0, 0.0),
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(10.0 * a.cos(), 0.0, 10.0 * a.sin()),
    ])
}

fn thicken(s: &Shape, offset: f64) -> Shape {
    let mut eng = OffsetEngine::new(s, offset, 1e-7, false, JoinType::Intersection, true);
    eng.perform().unwrap()
}

fn check(label: &str, s: &Shape, volume: f64, area: f64, fev: (usize, usize, usize)) {
    assert_eq!(s.shape_type(), ShapeEnum::Solid, "{label}: a solid");
    let v = brep_gprop::volume_properties_eps(s, 1e-12, false, false)
        .unwrap()
        .0
        .mass();
    let a = brep_gprop::surface_properties_eps(s, 1e-12, false)
        .unwrap()
        .0
        .mass();
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{label}: volume {v}, OCCT {volume}"
    );
    assert!(
        (a - area).abs() <= 1e-9 * area,
        "{label}: area {a}, OCCT {area}"
    );
    let got = (
        count(s, ShapeEnum::Face),
        count(s, ShapeEnum::Edge),
        count(s, ShapeEnum::Vertex),
    );
    assert_eq!(got, fev, "{label}: faces/edges/vertices");
    assert!(
        Analyzer::new(s, true).unwrap().is_valid(s).unwrap(),
        "{label}: not valid"
    );
}

#[test]
fn bracket_90_thickened_outside_its_crease_sharp() {
    // OCCT 8.0.2: valid solid, 168, 394, 10/20/12
    check(
        "bracket 90, -1",
        &thicken(&bracket(90.0), -1.0),
        168.0,
        394.0,
        (10, 20, 12),
    );
}

#[test]
fn bracket_60_thickened_outside_its_crease_sharp() {
    // OCCT 8.0.2: valid solid, 173.856406460551, 407.17691453623968, 10/20/12
    check(
        "bracket 60, -1",
        &thicken(&bracket(60.0), -1.0),
        173.856406460551,
        407.17691453623968,
        (10, 20, 12),
    );
}

/// OCCT 8.0.2 on brackets of every angle, thickened by -1, +1 and -2: (angle, offset, volume,
/// area), all valid solids of 10 faces, 20 edges, 12 vertices.
const BRACKETS: &[(f64, f64, f64, f64)] = &[
    (30.0, -1.0, 189.856406460551, 443.17691453623974),
    (30.0, 1.0, 130.14359353944897, 308.82308546376021),
    (30.0, -2.0, 439.42562584220406, 581.28203230275517),
    (45.0, -1.0, 179.31370849898479, 419.45584412271569),
    (45.0, 1.0, 140.68629150101523, 332.54415587728425),
    (45.0, -2.0, 397.25483399593895, 528.5685424949238),
    (60.0, 1.0, 146.14359353944897, 344.82308546376021),
    (60.0, -2.0, 375.42562584220411, 501.282032302755),
    (90.0, 1.0, 151.99999999999997, 358.0),
    (90.0, -2.0, 351.99999999999989, 472.0),
    (120.0, -1.0, 164.61880215351701, 386.39230484541326),
    (120.0, 1.0, 155.38119784648296, 365.60769515458662),
    (120.0, -2.0, 338.47520861406804, 455.09401076758496),
    (135.0, -1.0, 163.31370849898479, 383.45584412271569),
    (135.0, 1.0, 156.68629150101526, 368.54415587728425),
    (135.0, -2.0, 333.25483399593907, 448.56854249492386),
    (150.0, -1.0, 162.14359353944897, 380.82308546376021),
    (150.0, 1.0, 157.856406460551, 371.17691453623968),
    (150.0, -2.0, 328.57437415779589, 442.71796769724494),
];

#[test]
fn brackets_of_every_angle_both_sides() {
    for &(angle, offset, volume, area) in BRACKETS {
        let label = format!("bracket {angle}, {offset}");
        check(
            &label,
            &thicken(&bracket(angle), offset),
            volume,
            area,
            (10, 20, 12),
        );
    }
}

/// A step: (0,0,0) → (10,0,0) → (10,0,6) → (20,0,6), one convex and one concave crease.
fn zigzag() -> Shape {
    sheet(&[
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(10.0, 0.0, 0.0),
        Pnt::new(10.0, 0.0, 6.0),
        Pnt::new(20.0, 0.0, 6.0),
    ])
}

/// A channel: (0,0,6) → (0,0,0) → (10,0,0) → (10,0,6), two creases of one kind.
fn channel() -> Shape {
    sheet(&[
        Pnt::new(0.0, 0.0, 6.0),
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(10.0, 0.0, 0.0),
        Pnt::new(10.0, 0.0, 6.0),
    ])
}

#[test]
fn step_thickened_both_sides() {
    // OCCT 8.0.2: valid solids of 14/28/16
    check(
        "zigzag, -1",
        &thicken(&zigzag(), -1.0),
        208.00000000000003,
        484.0,
        (14, 28, 16),
    );
    check(
        "zigzag, +1",
        &thicken(&zigzag(), 1.0),
        208.0,
        484.0,
        (14, 28, 16),
    );
}

#[test]
fn channel_thickened_both_sides() {
    // OCCT 8.0.2: valid solids of 14/28/16
    check(
        "channel, -1",
        &thicken(&channel(), -1.0),
        159.99999999999994,
        376.0,
        (14, 28, 16),
    );
    check(
        "channel, +1",
        &thicken(&channel(), 1.0),
        191.99999999999994,
        448.0,
        (14, 28, 16),
    );
}

/// A 10 x 8 x 6 box without its top face (z = 6): five faces meeting three at each bottom corner.
fn open_box() -> Shape {
    let solid = MakeBox::new(10.0, 8.0, 6.0).solid().unwrap().into_shape();
    let bb = occt_topo::Builder;
    let shell = bb.make_shell();
    let mut faces = occt_topo::Explorer::find(&solid, ShapeEnum::Face);
    while faces.more() {
        let f = faces.current().clone();
        faces.next();
        let mut vs = occt_topo::top_tools::IndexedMapOfShape::new();
        occt_topo::top_exp::map_shapes(&f, ShapeEnum::Vertex, &mut vs);
        let top = vs.iter().all(|v| {
            (occt_topo::brep::tool::pnt(&occt_topo::Vertex::from_shape_unchecked(v.clone())).z()
                - 6.0)
                .abs()
                <= 1e-9
        });
        if !top {
            bb.add(shell.as_shape(), &f).unwrap();
        }
    }
    shell.as_shape().clone()
}

#[test]
fn open_box_thickened_both_sides() {
    // OCCT 8.0.2: valid solids of 14/28/16
    check(
        "open box, -1",
        &thicken(&open_box(), -1.0),
        240.0,
        516.0,
        (14, 28, 16),
    );
    check(
        "open box, +1",
        &thicken(&open_box(), 1.0),
        359.99999999999983,
        764.0,
        (14, 28, 16),
    );
}

#[test]
fn make_offset_thickens_with_the_intersection_join() {
    // BRepOffset_MakeOffset::MakeOffsetShape with the same arguments
    let mut mo = occt_offset::MakeOffset::new();
    mo.initialize(
        &bracket(90.0),
        -1.0,
        1e-7,
        occt_offset::OffsetMode::Skin,
        false,
        false,
        JoinType::Intersection,
        true,
        false,
    );
    mo.make_offset_shape();
    assert!(mo.is_done());
    check(
        "MakeOffset bracket 90, -1",
        mo.shape(),
        168.0,
        394.0,
        (10, 20, 12),
    );
}
