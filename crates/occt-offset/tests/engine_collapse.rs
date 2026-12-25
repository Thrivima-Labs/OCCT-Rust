//! Faces whose offsets collapse (`BRepOffset_Degenerated`: a sphere moved to its center, a
//! torus's tube to its center circle, a cylinder to its axis) through the general offset engine:
//! OCCT 8.0.2 leaves such shells open or not done; here the faces drop out, their edges collapse
//! onto shared points and curves, and the results are checked against their closed forms.
#![allow(clippy::excessive_precision)]

use occt_check::Analyzer;
use occt_gp::{Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::engine::OffsetEngine;
use occt_offset::JoinType;
use occt_topo::{Explorer, Shape, ShapeEnum};
use std::f64::consts::PI;

fn count(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = occt_topo::top_tools::IndexedMapOfShape::new();
    occt_topo::top_exp::map_shapes(s, t, &mut m);
    m.extent()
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
        (v.abs() - volume).abs() <= 1e-9 * volume,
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

/// The upper half of the sphere of radius 5 about the origin, one face bounded by its equator.
fn hemisphere() -> Shape {
    use occt_geom::{SphericalSurface, Surface};
    use occt_gp::Ax3;
    let s = std::sync::Arc::new(Surface::Sphere(
        SphericalSurface::new(Ax3::default(), 5.0).unwrap(),
    ));
    occt_brepbuilder::MakeFace::surface_bounds(&s, 0.0, 2.0 * PI, 0.0, PI / 2.0, 1e-7)
        .unwrap()
        .face_result()
        .unwrap()
        .as_shape()
        .clone()
}

#[test]
fn hemisphere_thickened_to_its_center_is_a_half_ball() {
    // OCCT 8.0.2: an open shell (invalid). The sphere moved 5 inward is its center: the face
    // drops out, the equator's image is that point, and the wall is the flat disk the equator
    // bounds. V = 2π5³/3, A = 2π5² + π5².
    for inter in [false, true] {
        let s = OffsetEngine::new(&hemisphere(), -5.0, 1e-7, inter, JoinType::Arc, true)
            .perform()
            .unwrap();
        check(
            "half ball",
            &s,
            2.0 * PI * 125.0 / 3.0,
            75.0 * PI,
            (2, 3, 2),
        );
    }
}

#[test]
fn hemisphere_thickened_short_of_its_center_matches_occt() {
    // OCCT 8.0.2: valid solid 259.70499269675622, 238.76104167282429, 3/6/4
    let s = OffsetEngine::new(&hemisphere(), -4.0, 1e-7, false, JoinType::Arc, true)
        .perform()
        .unwrap();
    check(
        "hemisphere by 4",
        &s,
        259.70499269675622,
        238.76104167282429,
        (3, 6, 4),
    );
}

fn revolved(profile: &[(f64, f64, f64, f64, Option<f64>)]) -> Shape {
    use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
    use occt_geom::{Circle, Curve, Plane, Surface};
    use occt_gp::{Ax1, Ax2, Ax3, Dir};
    use std::sync::Arc;
    let ny = Dir::new(0.0, -1.0, 0.0).unwrap();
    let edges: Vec<occt_topo::Edge> = profile
        .iter()
        .map(|&(a, b, c, d, e)| match e {
            None => MakeEdge::from_points(&Pnt::new(a, 0.0, b), &Pnt::new(c, 0.0, d))
                .unwrap()
                .edge()
                .unwrap()
                .clone(),
            Some(a1) => {
                let ax = Ax2::new(Pnt::new(a, 0.0, b), ny, Dir::DX).unwrap();
                let circ = Arc::new(Curve::Circle(Circle::new(ax, c).unwrap()));
                MakeEdge::curve_params(&circ, d.to_radians(), a1.to_radians())
                    .unwrap()
                    .edge()
                    .unwrap()
                    .clone()
            }
        })
        .collect();
    let w = MakeWire::from_edges(&edges)
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let pl = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(
        &Ax2::new(Pnt::new(0.0, 0.0, 0.0), ny, Dir::DX).unwrap(),
    ))));
    let f = MakeFace::surface_wire(&pl, &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let mut s = occt_prim::revol::MakeRevol::new(
        f.as_shape(),
        &Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ),
        std::f64::consts::TAU,
        true,
    )
    .unwrap()
    .shape
    .clone();
    if brep_gprop::volume_properties_eps(&s, 1e-9, false, false)
        .unwrap()
        .0
        .mass()
        < 0.0
    {
        s = s.reversed();
    }
    let ex = Explorer::find(&s, ShapeEnum::Solid);
    ex.current().clone()
}

fn rounded_puck() -> Shape {
    revolved(&[
        (0.0, 0.0, 4.0, 0.0, None),
        (4.0, 2.0, 2.0, 270.0, Some(360.0)),
        (6.0, 2.0, 6.0, 8.0, None),
        (4.0, 8.0, 2.0, 0.0, Some(90.0)),
        (4.0, 10.0, 0.0, 10.0, None),
        (0.0, 10.0, 0.0, 0.0, None),
    ])
}

#[test]
fn rounded_puck_shrunk_by_exactly_its_rounds_is_a_cylinder() {
    // OCCT 8.0.2: not done (every shell open). The rounds' tubes shrink onto their center
    // circles, which the moved top, bottom and side share: the cylinder of radius 4 from z = 2 to
    // 8, V = 96π, A = 2π4² + 2π·4·6 = 80π
    for inter in [true, false] {
        let s = OffsetEngine::new(&rounded_puck(), -2.0, 1e-7, inter, JoinType::Arc, false)
            .perform()
            .unwrap();
        check("puck by its rounds", &s, 96.0 * PI, 80.0 * PI, (3, 3, 2));
    }
}

/// Half the cylinder of radius 2 about the x axis, below it (z ≤ 0), from x = 0 to x = 8.
fn half_pipe() -> Shape {
    use occt_brepbuilder::{MakeEdge, MakeWire};
    use occt_geom::{Circle, Curve};
    use occt_gp::{Ax2, Dir};
    let ax = Ax2::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::DX,
        Dir::new(0.0, 1.0, 0.0).unwrap(),
    )
    .unwrap();
    let c = std::sync::Arc::new(Curve::Circle(Circle::new(ax, 2.0).unwrap()));
    let e = MakeEdge::curve_params(&c, PI, 2.0 * PI)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let w = MakeWire::from_edges(&[e]).unwrap().wire().unwrap().clone();
    occt_prim::prism::MakePrism::new(w.as_shape(), &Vec3::new(8.0, 0.0, 0.0), false, true)
        .unwrap()
        .shape
        .clone()
}

#[test]
fn half_pipe_thickened_to_its_axis_is_a_half_rod() {
    // the cylinder moved 2 inward is its axis: the straight edges' images are one edge on the
    // axis, the arcs' images its ends; the walls are the two halves of the flat top and the two
    // half disks. V = 8·π2²/2 = 16π, A = 16π + 2·2π + 4·8
    let pipe = half_pipe();
    let mut ex = Explorer::find(&pipe, ShapeEnum::Face);
    let f = occt_topo::Face::from_shape_unchecked(ex.current().clone());
    ex.next();
    // inward, toward the axis: the distance that takes the cylinder's radius to 0, as the face
    // is oriented on it
    let (Some(srf), _) = occt_topo::brep::tool::surface(&f) else {
        panic!("no surface")
    };
    let occt_geom::Surface::Cylinder(cyl) = srf.as_ref() else {
        panic!("not a cylinder")
    };
    let mut d = if cyl.position().direct() { -2.0 } else { 2.0 };
    if f.orientation() == occt_topo::Orientation::Reversed {
        d = -d;
    }
    let s = OffsetEngine::new(&pipe, d, 1e-7, false, JoinType::Arc, true)
        .perform()
        .unwrap();
    check("half rod", &s, 16.0 * PI, 20.0 * PI + 32.0, (5, 9, 6));
}
