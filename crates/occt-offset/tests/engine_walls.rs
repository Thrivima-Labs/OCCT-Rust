//! Thickening open sheets past a bend's radius through the general offset engine
//! (`BRepOffset_MakeOffset(S, d, 1e-7, Skin, Inter, false, GeomAbs_Arc, true)`): the walls between
//! two coaxial circles, loops nested in one face, and the walls over a face whose offset turns inside
//! out. Each is checked against OCCT 8.0.2 run on the same input where OCCT's result is right, and
//! against the closed form where it is not.
#![allow(clippy::excessive_precision)]

use occt_check::Analyzer;
use occt_gp::Pnt;
use occt_gprop::brep_gprop;
use occt_offset::engine::OffsetEngine;
use occt_offset::JoinType;
use occt_topo::{Shape, ShapeEnum};

fn count(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = occt_topo::top_tools::IndexedMapOfShape::new();
    occt_topo::top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

fn props(s: &Shape) -> (f64, f64) {
    let v = brep_gprop::volume_properties_eps(s, 1e-12, false, false)
        .unwrap()
        .0
        .mass();
    let a = brep_gprop::surface_properties_eps(s, 1e-12, false)
        .unwrap()
        .0
        .mass();
    (v, a)
}

/// A cup turned about z: the floor out to `floor`, a quarter-torus bend of radius `bend`, the
/// wall up to `top`.
fn cup(floor: f64, bend: f64, top: f64) -> Shape {
    use occt_brepbuilder::{MakeEdge, MakeWire};
    use occt_geom::{Circle, Curve};
    use occt_gp::{Ax1, Ax2, Dir};
    use std::sync::Arc;
    let ny = Dir::new(0.0, -1.0, 0.0).unwrap();
    let e1 = MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(floor, 0.0, 0.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let ax = Ax2::new(Pnt::new(floor, 0.0, bend), ny, Dir::DX).unwrap();
    let circ = Arc::new(Curve::Circle(Circle::new(ax, bend).unwrap()));
    let e2 = MakeEdge::curve_params(&circ, 1.5 * std::f64::consts::PI, std::f64::consts::TAU)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e3 = MakeEdge::from_points(
        &Pnt::new(floor + bend, 0.0, bend),
        &Pnt::new(floor + bend, 0.0, top),
    )
    .unwrap()
    .edge()
    .unwrap()
    .clone();
    let w = MakeWire::from_edges(&[e1, e2, e3])
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    occt_prim::revol::MakeRevol::new(
        w.as_shape(),
        &Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ),
        std::f64::consts::TAU,
        true,
    )
    .unwrap()
    .shape
    .clone()
}

fn check(label: &str, s: &Shape, volume: f64, area: f64, fev: (usize, usize, usize)) {
    assert_eq!(s.shape_type(), ShapeEnum::Solid, "{label}: a solid");
    let (v, a) = props(s);
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{label}: volume {v}, expected {volume}"
    );
    assert!(
        (a - area).abs() <= 1e-9 * area,
        "{label}: area {a}, expected {area}"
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

fn thicken(sheet: &Shape, d: f64, inter: bool) -> occt_offset::Result<Shape> {
    OffsetEngine::new(sheet, d, 1e-7, inter, JoinType::Arc, true).perform()
}

#[test]
fn cup_thickened_within_its_bend_walls_its_rim_with_a_ring() {
    // OCCT 8.0.2 (either mode): valid solid 400.60402809662691, 837.85997048513502, 7/10/6; the
    // top wall joins two coaxial circles in one plane
    for inter in [false, true] {
        let s = thicken(&cup(4.0, 2.0, 10.0), -1.0, inter).unwrap();
        check(
            "cup by 1",
            &s,
            400.60402809662691,
            837.85997048513502,
            (7, 10, 6),
        );
    }
}

#[test]
fn cup_thickened_past_its_bend_with_neighbours_only_is_no_solid() {
    // as OCCT 8.0.2: the moved floor and wall are not cut where they cross (they are not
    // neighbours), two shells, 871.88173100538859, 741.83288511616115
    let s = thicken(&cup(4.0, 2.0, 10.0), -3.0, false).unwrap();
    assert_eq!(s.shape_type(), ShapeEnum::Compound);
    let (v, a) = props(&s);
    assert!((v - 871.88173100538859).abs() < 1e-8 && (a - 741.83288511616115).abs() < 1e-8);
}

/// The closed form of a cup (floor radius c, bend radius r, height H) thickened inside by t > r:
/// the floor's slab, the wall's between z = r and H, less the ring they share, and the bend's
/// quarter disk turned about the axis (Pappus); the area of the sheet, the moved floor and wall
/// and the rim.
fn cup_closed_form(c: f64, r: f64, h: f64, t: f64) -> (f64, f64) {
    let pi = std::f64::consts::PI;
    let big_r = c + r;
    let w = big_r - t;
    let v = pi * c * c * t + pi * (big_r * big_r - w * w) * (h - r)
        - pi * (c * c - w * w) * (t - r)
        + (pi * pi * r * r / 2.0) * (c + 4.0 * r / (3.0 * pi));
    let a = pi * c * c
        + pi * pi * r * (c + 2.0 * r / pi)
        + 2.0 * pi * big_r * (h - r)
        + pi * w * w
        + 2.0 * pi * w * (h - t)
        + pi * (big_r * big_r - w * w);
    (v, a)
}

#[test]
fn cups_thickened_past_their_bends_in_complete_intersection_mode() {
    // OCCT 8.0.2, Inter = true: valid solids, 6/8/5, the values below. The moved floor is cut
    // by the moved wall into a disk inside the floor's own boundary circle: the loop of that
    // circle, walked first, is left out (TopOpeBRepBuild_WireToFace).
    for (fl, b, top, t, v, a) in [
        (4.0, 2.0, 10.0, 3.0, 903.10130800043737, 700.99218061949398),
        (3.0, 2.0, 10.0, 4.0, 741.99042978671787, 480.19104198756844),
        (5.0, 1.0, 8.0, 3.0, 755.61790173794873, 605.40992169084029),
    ] {
        let (cv, ca) = cup_closed_form(fl, b, top, t);
        assert!((cv - v).abs() < 1e-9 * v && (ca - a).abs() < 1e-9 * a);
        let s = thicken(&cup(fl, b, top), -t, true).unwrap();
        check(
            &format!("cup({fl}, {b}, {top}) by {t}"),
            &s,
            v,
            a,
            (6, 8, 5),
        );
    }
}

#[test]
fn bent_flange_thickened_within_its_bend_matches_occt() {
    // OCCT 8.0.2 (either mode): valid solid 178.84955592153884, 418.41150082346223, 14/28/16
    for inter in [false, true] {
        let s = thicken(&bent_flange(), -1.0, inter).unwrap();
        check(
            "flange by 1",
            &s,
            178.84955592153884,
            418.41150082346223,
            (14, 28, 16),
        );
    }
}

#[test]
fn bent_flange_thickened_past_its_bend_has_one_wall_a_side() {
    // OCCT 8.0.2 leaves the shell open where the bend's offset turned inside out (497.705…,
    // invalid). Closed form: the section is the floor's 3 × 10 and the wall's 3 × 10 overlapping
    // in 1 × 1, plus the bend's quarter disk π·2²/4, so V = 8(59 + π); the area is the two sides,
    // the sheet's 80 + 8π + 80, the moved floor and wall 72 + 72 and the two end walls 24 + 24.
    let s = thicken(&bent_flange(), -3.0, true).unwrap();
    let pi = std::f64::consts::PI;
    let v = 8.0 * (59.0 + pi);
    let a = 2.0 * (59.0 + pi) + 160.0 + 8.0 * pi + 144.0 + 48.0;
    check("flange by 3", &s, v, a, (9, 21, 14));
}

#[test]
fn make_offset_thickens_past_a_bend_in_complete_intersection_mode() {
    // MakeOffset asked for neighbours only: the engine's result is no solid, so it runs again
    // cutting every pair of offset faces
    let mut mk = occt_offset::MakeOffset::new();
    mk.initialize(
        &cup(4.0, 2.0, 10.0),
        -3.0,
        1e-7,
        occt_offset::OffsetMode::Skin,
        false,
        false,
        JoinType::Arc,
        true,
        false,
    );
    mk.make_offset_shape();
    assert!(mk.is_done());
    let s = mk.shape().clone();
    let (v, a) = props(&s);
    assert!((v.abs() - 903.10130800043737).abs() < 1e-8, "volume {v}");
    assert!((a - 700.99218061949398).abs() < 1e-8, "area {a}");
}

/// The bent sheet: the floor from (−10,0,0) to the origin, a quarter circle of radius 2 about
/// (0,0,2) up to (2,0,2), the wall up to (2,0,12), pushed 8 along y.
fn bent_flange() -> Shape {
    use occt_brepbuilder::{MakeEdge, MakeWire};
    use occt_geom::{Circle, Curve};
    use occt_gp::{Ax2, Dir, Vec3};
    use std::sync::Arc;
    let e1 = MakeEdge::from_points(&Pnt::new(-10.0, 0.0, 0.0), &Pnt::new(0.0, 0.0, 0.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let ny = Dir::new(0.0, -1.0, 0.0).unwrap();
    let ax = Ax2::new(Pnt::new(0.0, 0.0, 2.0), ny, Dir::DX).unwrap();
    let circ = Arc::new(Curve::Circle(Circle::new(ax, 2.0).unwrap()));
    let e2 = MakeEdge::curve_params(&circ, 1.5 * std::f64::consts::PI, std::f64::consts::TAU)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e3 = MakeEdge::from_points(&Pnt::new(2.0, 0.0, 2.0), &Pnt::new(2.0, 0.0, 12.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let w = MakeWire::from_edges(&[e1, e2, e3])
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    occt_prim::prism::MakePrism::new(w.as_shape(), &Vec3::new(0.0, 8.0, 0.0), false, true)
        .unwrap()
        .shape
        .clone()
}

/// A flat face bounded by three segments and a quadratic B-spline from (10,5) over (5,9) to (0,5).
fn plate_with_a_curved_side() -> Shape {
    use occt_brepbuilder::{MakeEdge, MakeWire};
    use occt_geom::{BSplineCurve, Curve};
    let bs = std::sync::Arc::new(Curve::BSpline(
        BSplineCurve::new(
            vec![
                Pnt::new(10.0, 5.0, 0.0),
                Pnt::new(5.0, 9.0, 0.0),
                Pnt::new(0.0, 5.0, 0.0),
            ],
            vec![0.0, 1.0],
            vec![3, 3],
            2,
            false,
        )
        .unwrap(),
    ));
    let seg = |a: Pnt, b: Pnt| {
        MakeEdge::from_points(&a, &b)
            .unwrap()
            .edge()
            .unwrap()
            .clone()
    };
    let edges = [
        seg(Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0)),
        seg(Pnt::new(10.0, 0.0, 0.0), Pnt::new(10.0, 5.0, 0.0)),
        MakeEdge::curve(&bs).unwrap().edge().unwrap().clone(),
        seg(Pnt::new(0.0, 5.0, 0.0), Pnt::new(0.0, 0.0, 0.0)),
    ];
    let w = MakeWire::from_edges(&edges)
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    occt_brepbuilder2::find_surface::make_face_wire(&w, true)
        .unwrap()
        .1
        .unwrap()
        .as_shape()
        .clone()
}

#[test]
fn plate_with_a_curved_side_gets_a_ruled_wall() {
    // OCCT 8.0.2 (either side, either mode): valid solid 63.333333333333329, 157.64896751756572,
    // 6/12/8; the wall on the B-spline is the ruled surface between it and its offset
    // (GeomFill_Generator), the others planes
    for d in [1.0, -1.0] {
        let s = thicken(&plate_with_a_curved_side(), d, false).unwrap();
        let s = if props(&s).0 < 0.0 { s.reversed() } else { s };
        check(
            "plate",
            &s,
            63.333333333333329,
            157.64896751756572,
            (6, 12, 8),
        );
    }
}
