//! The triangles written for a closed solid close: every side is used once each way, and they bound the solid's
//! volume. Shapes that use one edge or face at two places, that come to a point, that are very small, and whose faces
//! touch along their rims.

use std::collections::HashMap;
use std::f64::consts::PI;
use std::sync::Arc;

use occt_bop::Cut;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_geom::{Curve, Ellipse, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt, Trsf, Vec3};
use occt_io::stl::write_stl_binary;
use occt_prim::api::MakeOneAxis;
use occt_prim::prism::MakePrism;
use occt_topo::top_loc::Location;
use occt_topo::{Builder, Shape};

type P = [f32; 3];

/// The triangles' sides that are not used exactly once each way, and the volume they bound.
fn check(shape: &Shape, deflection: f64) -> (usize, f64) {
    let stl = write_stl_binary(shape, deflection, 0.2).unwrap();
    let n = u32::from_le_bytes(stl[80..84].try_into().unwrap()) as usize;
    let at = |o: usize| f32::from_le_bytes(stl[o..o + 4].try_into().unwrap());
    let mut sides: HashMap<([u32; 3], [u32; 3]), usize> = HashMap::new();
    let mut volume = 0.0;
    for t in 0..n {
        let p: [P; 3] = [0, 1, 2].map(|c| [0, 1, 2].map(|x| at(84 + 50 * t + 12 + 12 * c + 4 * x)));
        let bits = p.map(|q| q.map(|c| (c + 0.0).to_bits()));
        assert!(bits[0] != bits[1] && bits[1] != bits[2] && bits[2] != bits[0], "a triangle with two equal corners");
        for i in 0..3 {
            *sides.entry((bits[i], bits[(i + 1) % 3])).or_default() += 1;
        }
        let q = p.map(|q| q.map(f64::from));
        volume += (q[0][0] * (q[1][1] * q[2][2] - q[1][2] * q[2][1]) + q[0][1] * (q[1][2] * q[2][0] - q[1][0] * q[2][2])
            + q[0][2] * (q[1][0] * q[2][1] - q[1][1] * q[2][0]))
            / 6.0;
    }
    let open = sides.iter().filter(|(&(a, b), &k)| k != 1 || sides.get(&(b, a)) != Some(&1)).count();
    (open, volume)
}

fn assert_closes(what: &str, shape: &Shape, deflection: f64, volume: f64, within: f64) {
    let (open, v) = check(shape, deflection);
    assert_eq!(open, 0, "{what}: sides not used once each way");
    assert!((v / volume - 1.0).abs() < within, "{what}: the triangles bound {v}, the solid {volume}");
}

fn cut(a: Shape, b: Shape) -> Shape {
    let mut op = Cut::new(a, b);
    op.build();
    op.shape().clone()
}

fn dir(x: f64, y: f64, z: f64) -> Dir {
    Dir::new(x, y, z).unwrap()
}

/// The prism of an ellipse with semi-axes 5 and 3: its two ends are one face, and its two rims one edge.
fn elliptic_prism(by: Vec3) -> Shape {
    let frame = Ax2::new(Pnt::new(0.0, 0.0, 0.0), dir(0.0, 0.0, 1.0), dir(1.0, 0.0, 0.0)).unwrap();
    let rim = Arc::new(Curve::Ellipse(Ellipse::new(frame, 5.0, 3.0).unwrap()));
    let edge = MakeEdge::curve(&rim).unwrap().edge().unwrap().clone();
    let wire = MakeWire::from_edges(&[edge]).unwrap().wire().unwrap().clone();
    let plane = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&frame))));
    let face = MakeFace::surface_wire(&plane, &wire, true).unwrap().face_result().unwrap().clone();
    MakePrism::new(face.as_shape(), &by, false, true).unwrap().prism.shape().unwrap()
}

/// A placement that leaves no coordinate round.
fn place(k: f64) -> Location {
    let axis = Ax1::new(Pnt::new(1.0, -2.0, 0.5), dir(0.3, -0.5, 0.8));
    let mut turn = Trsf::new();
    turn.set_rotation(&axis, 0.7 + k);
    let mut slide = Trsf::new();
    slide.set_translation(&Vec3::new(37.123 * k, -11.7, 3.3 + k));
    Location::new(&slide.multiplied(&turn))
}

#[test]
fn an_edge_used_at_two_places_is_meshed_at_both() {
    // the interior points of the far rim were left at the near one
    assert_closes("prism", &elliptic_prism(Vec3::new(0.0, 0.0, 10.0)), 0.01, 150.0 * PI, 5e-3);
    assert_closes("leaning prism", &elliptic_prism(Vec3::new(7.0, -2.0, 10.0)), 0.01, 150.0 * PI, 5e-3);
}

#[test]
fn a_placed_solid_is_not_placed_twice() {
    let s = elliptic_prism(Vec3::new(1.0, 2.0, 10.0));
    for k in [0.1, 1.3, -2.9] {
        assert_closes("placed prism", &s.located(place(k)), 0.01, 150.0 * PI, 5e-3);
    }
}

#[test]
fn copies_of_a_solid_all_close() {
    let s = elliptic_prism(Vec3::new(1.0, 2.0, 10.0));
    let b = Builder;
    let all = b.make_compound();
    for k in [0.0, 1.0, 2.0, 3.0] {
        b.add(all.as_shape(), &s.located(place(k))).unwrap();
    }
    assert_closes("four placed prisms", all.as_shape(), 0.01, 600.0 * PI, 5e-3);
}

#[test]
fn a_solid_that_comes_to_a_point_closes() {
    // on a ruling the point and two nodes make a triangle in the cone's parameters and none in space
    let cone = |angle| MakeOneAxis::cone_angle(5.0, 0.0, 10.0, angle).unwrap().solid().unwrap().into_shape();
    let whole = 250.0 * PI / 3.0;
    for part in [0.5, 0.25, 0.8] {
        assert_closes("part of a cone", &cone(2.0 * PI * part), 0.01, whole * part, 5e-3);
    }
    let down = Ax2::new(Pnt::new(0.0, 0.0, 10.0), dir(1.0, 0.2, 0.1), dir(0.0, 1.0, -2.0)).unwrap();
    let rod = MakeOneAxis::cylinder_axes_angle(down, 20.0, 30.0, 2.0 * PI).unwrap().solid().unwrap().into_shape();
    let halved = cut(cone(2.0 * PI), rod);
    let (open, _) = check(&halved, 0.01);
    assert_eq!(open, 0, "a cone cut near its apex");
}

#[test]
fn a_very_small_solid_keeps_its_triangles() {
    // (2e-6 is twenty times the modelling tolerance; its triangles have areas under 5e-13)
    for size in [1e-3, 1e-5, 2e-6] {
        let s = MakeOneAxis::cylinder_angle(size, size, 2.0 * PI).unwrap().solid().unwrap().into_shape();
        assert_closes("small cylinder", &s, size * 1e-3, PI * size.powi(3), 1e-2);
    }
}

#[test]
fn faces_that_touch_along_their_rims_do_not_share_a_chord() {
    // Viviani's cut: the ball and the rod are tangent at (10, 0, 0), where both faces join the same pairs of rim points
    let ball = MakeOneAxis::sphere_angle(10.0, 2.0 * PI).unwrap().solid().unwrap().into_shape();
    let frame = Ax2::new(Pnt::new(5.0, 0.0, -15.0), dir(0.0, 0.0, 1.0), dir(1.0, 0.0, 0.0)).unwrap();
    let rod = MakeOneAxis::cylinder_axes_angle(frame, 5.0, 30.0, 2.0 * PI).unwrap().solid().unwrap().into_shape();
    let left = cut(ball, rod);
    // Viviani's body is (2 pi / 3 - 8 / 9) r³
    assert_closes("Viviani's cut", &left, 0.03, 4000.0 * PI / 3.0 - (2.0 * PI / 3.0 - 8.0 / 9.0) * 1000.0, 5e-3);
}
