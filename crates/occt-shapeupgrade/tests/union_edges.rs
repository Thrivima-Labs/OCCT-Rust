//! Merging the edges and faces of a solid must not change the solid.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use std::f64::consts::PI;
use std::sync::Arc;

use occt_bop::Cut;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_geom::{BSplineCurve, Circle, Curve, Ellipse, Plane, Surface};
use occt_gp::{Ax1, Ax2, Dir, Pnt, Trsf, Vec3};
use occt_gprop::brep_gprop::{surface_properties_eps, volume_properties_eps};
use occt_prim::api::MakeOneAxis;
use occt_prim::prism::MakePrism;
use occt_shapeupgrade::UnifySameDomain;
use occt_topo::{brep_tools, Edge, Explorer, IndexedMapOfShape, Location, Shape, ShapeEnum};

fn count(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = IndexedMapOfShape::new();
    occt_topo::top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

fn uses(s: &Shape, t: ShapeEnum) -> usize {
    let (mut n, mut ex) = (0, Explorer::find(s, t));
    while ex.more() {
        n += 1;
        ex.next();
    }
    n
}

fn size(s: &Shape) -> (f64, f64) {
    let v = volume_properties_eps(s, 1e-10, false, false).unwrap().0.mass();
    (v, surface_properties_eps(s, 1e-10, false).unwrap().0.mass())
}

fn unified(s: &Shape, concat_bsplines: bool) -> Shape {
    let mut op = UnifySameDomain::from_shape(s.clone(), true, true, concat_bsplines);
    op.build();
    op.shape().clone()
}

/// The solid between a closed chain of edges at z = 0 and the same chain at z = 5.
fn extruded(edges: &[Edge]) -> Shape {
    let wire = MakeWire::from_edges(edges).unwrap().wire().unwrap().clone();
    let plane = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ)));
    let face = MakeFace::surface_wire(&plane, &wire, true).unwrap();
    let face = face.face_result().unwrap().as_shape().clone();
    MakePrism::new(&face, &Vec3::new(0.0, 0.0, 5.0), false, true).unwrap().shape.clone()
}

/// A curve from its first parameter to its last through `cuts`, one edge for each stretch.
fn pieces(c: Curve, cuts: &[f64]) -> Vec<Edge> {
    let c = Arc::new(c);
    cuts.windows(2).map(|w| MakeEdge::curve_params(&c, w[0], w[1]).unwrap().edge().unwrap().clone()).collect()
}

fn line(a: Pnt, b: Pnt) -> Edge {
    MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone()
}

fn moved(s: &Shape) -> Shape {
    let mut t = Trsf::new();
    t.set_rotation(&Ax1::new(Pnt::new(3.0, -2.0, 1.0), Dir::new(1.0, 2.0, -1.5).unwrap()), 0.7);
    s.moved(&Location::new(&t))
}

/// `s` merged is `faces` faces and `edges` edges, and the same solid; so is it where it is moved.
fn merges_to(name: &str, s: &Shape, concat_bsplines: bool, faces: usize, edges: usize) {
    for (place, s) in [("at rest", s.clone()), ("moved", moved(s))] {
        let before = size(&s);
        let u = unified(&s, concat_bsplines);
        let after = size(&u);
        assert!((after.0 - before.0).abs() < 1e-9 * before.0, "{name} {place}: volume {before:?} to {after:?}");
        assert!((after.1 - before.1).abs() < 1e-9 * before.1, "{name} {place}: area {before:?} to {after:?}");
        assert_eq!((count(&u, ShapeEnum::Face), count(&u, ShapeEnum::Edge)), (faces, edges), "{name} {place}");
        let valid = occt_check::Analyzer::new(&u, true).and_then(|a| a.is_valid_shape()).unwrap();
        assert!(valid, "{name} {place}: not valid");
    }
}

#[test]
fn an_arc_in_two_pieces() {
    let at = Ax2::from_pnt_dir(Pnt::new(10.0, 5.0, 0.0), Dir::DZ);
    let mut chain = vec![line(Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0))];
    chain.extend(pieces(Curve::Circle(Circle::new(at, 5.0).unwrap()), &[-PI / 2.0, 0.3, PI / 2.0]));
    chain.push(line(Pnt::new(10.0, 10.0, 0.0), Pnt::new(0.0, 10.0, 0.0)));
    chain.push(line(Pnt::new(0.0, 10.0, 0.0), Pnt::new(0.0, 0.0, 0.0)));
    merges_to("arc", &extruded(&chain), false, 6, 12);
}

/// A hole in the merged face must come onto the same turn of the cylinder as the face's own edge.
#[test]
fn an_arc_in_two_pieces_with_a_hole_in_one() {
    let at = Ax2::from_pnt_dir(Pnt::new(10.0, 5.0, 0.0), Dir::DZ);
    for cut in [-0.6, 0.6] {
        let mut chain = vec![line(Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0))];
        chain.extend(pieces(Curve::Circle(Circle::new(at, 5.0).unwrap()), &[-PI / 2.0, cut, PI / 2.0]));
        chain.push(line(Pnt::new(10.0, 10.0, 0.0), Pnt::new(0.0, 10.0, 0.0)));
        chain.push(line(Pnt::new(0.0, 10.0, 0.0), Pnt::new(0.0, 0.0, 0.0)));
        let along = Ax2::from_pnt_dir(Pnt::new(10.0, 5.0, 2.5), Dir::DX);
        let pin = MakeOneAxis::cylinder_axes(along, 1.0, 9.0).solid().unwrap().into_shape();
        let mut op = Cut::new(extruded(&chain), pin);
        op.build();
        merges_to("arc with a hole", op.shape(), false, 8, 16);
        merges_to("arc with a hole, splines joined", op.shape(), true, 8, 15);
    }
}

#[test]
fn a_straight_side_in_three_pieces() {
    let corner = |x: f64, y: f64| Pnt::new(x, y, 0.0);
    let at = [(0.0, 0.0), (3.0, 0.0), (4.5, 0.0), (10.0, 0.0), (10.0, 6.0), (0.0, 6.0), (0.0, 0.0)];
    let chain: Vec<Edge> = at.windows(2).map(|w| line(corner(w[0].0, w[0].1), corner(w[1].0, w[1].1))).collect();
    merges_to("side", &extruded(&chain), false, 6, 12);
}

/// Extruded from an ellipse or a spline, two faces are not known to lie on one surface (as in OCCT): they stay, and
/// so do the edges that end at them.
#[test]
fn an_ellipse_in_three_pieces() {
    let e = Ellipse::new(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), 7.0, 4.0).unwrap();
    let mut chain = pieces(Curve::Ellipse(e), &[0.0, 0.9, 1.7, PI]);
    chain.push(line(Pnt::new(-7.0, 0.0, 0.0), Pnt::new(7.0, 0.0, 0.0)));
    merges_to("ellipse", &extruded(&chain), false, 6, 12);
}

#[test]
fn a_full_circle_in_three_pieces() {
    let at = Ax2::from_pnt_dir(Pnt::new(1.0, 2.0, 0.0), Dir::DZ);
    let chain = pieces(Curve::Circle(Circle::new(at, 3.0).unwrap()), &[0.0, 2.0, 4.5, 2.0 * PI]);
    let s = extruded(&chain);
    merges_to("circle", &s, false, 3, 3);
}

#[test]
fn a_spline_in_two_pieces() {
    let poles = [(0.0, 0.0), (2.0, -3.0), (5.0, -4.0), (8.0, -1.0), (9.0, 1.0), (12.0, 0.0)];
    let poles = poles.iter().map(|(x, y)| Pnt::new(*x, *y, 0.0)).collect();
    let c = BSplineCurve::new(poles, vec![0.0, 0.4, 0.7, 1.0], vec![4, 1, 1, 4], 3, false).unwrap();
    let mut chain = pieces(Curve::BSpline(c), &[0.0, 0.55, 1.0]);
    chain.push(line(Pnt::new(12.0, 0.0, 0.0), Pnt::new(12.0, 6.0, 0.0)));
    chain.push(line(Pnt::new(12.0, 6.0, 0.0), Pnt::new(0.0, 6.0, 0.0)));
    chain.push(line(Pnt::new(0.0, 6.0, 0.0), Pnt::new(0.0, 0.0, 0.0)));
    merges_to("spline", &extruded(&chain), true, 7, 15);
}

/// A cone slid sideways into itself and fused: arcs of one circle meet on faces of the slid
/// surface. Merging them lost the placement of the arcs and with it a fifth of the volume.
#[test]
fn a_cone_slid_along() {
    let s = brep_tools::read(include_str!("data/cone-slid-in.brep")).unwrap().shape;
    let before = size(&s);
    assert!((before.0 - 339.472814065).abs() < 1e-8);
    let u = unified(&s, false);
    let after = size(&u);
    assert!((after.0 - before.0).abs() < 1e-9 * before.0, "volume {before:?} to {after:?}");
    assert!((after.1 - before.1).abs() < 1e-9 * before.1, "area {before:?} to {after:?}");
    assert_eq!((uses(&s, ShapeEnum::Edge), uses(&u, ShapeEnum::Edge)), (34, 28));
}
