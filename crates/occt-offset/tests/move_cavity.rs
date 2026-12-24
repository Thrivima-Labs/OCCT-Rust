//! A cavity's wall moved bodily (not along its normals): a bore through a disk moved toward the rim, up to it
//! and out through it, and a ball-shaped pocket moved inside a box; closed-form volume and area.

use std::f64::consts::PI;

use occt_bop::Cut;
use occt_check::Analyzer;
use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::api::move_cavity_wall;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::{Explorer, Face, Shape, ShapeEnum};

fn cut(a: &Shape, b: &Shape) -> Shape {
    let mut c = Cut::new(a.clone(), b.clone());
    c.build();
    assert!(c.is_done());
    c.shape().clone()
}

/// The face of `s` on the surface `pick` accepts.
fn face_where(s: &Shape, pick: impl Fn(&occt_geom::Surface) -> bool) -> Face {
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let f = Face::try_from(ex.current().clone()).unwrap();
        if let (Some(surf), _) = occt_topo::brep::tool::surface(&f) {
            if pick(surf.as_ref()) {
                return f;
            }
        }
        ex.next();
    }
    panic!("no such face");
}

fn check(label: &str, s: &Shape, volume: f64, area: f64) {
    let v = brep_gprop::volume_properties(s, false, false)
        .unwrap()
        .mass();
    let a = brep_gprop::surface_properties(s, false).unwrap().mass();
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{label}: volume {v} against {volume}"
    );
    assert!(
        (a - area).abs() <= 1e-9 * area,
        "{label}: area {a} against {area}"
    );
    assert!(
        Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(),
        "{label}: valid"
    );
}

/// A disk of radius 10 and height 6 about z, bored through by radius 4 about (4, 0); the bore moved to
/// (d, 0). Its section is the disk less the bore's disk: B = 100 pi - 100 p - 16 q + 10 d sin p, p and q the
/// half angles of the lens (0 and pi while the bore is inside), its perimeter 2 (10 (pi - p) + 4 q).
#[test]
fn bore_moved_toward_and_through_the_rim() {
    let disk = MakeOneAxis::cylinder(10.0, 6.0).solid().unwrap();
    let bore = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(Pnt::new(4.0, 0.0, -1.0), Dir::DZ),
        4.0,
        8.0,
    )
    .solid()
    .unwrap();
    let drilled = cut(disk.as_shape(), bore.as_shape());
    let wall = face_where(
        &drilled,
        |s| matches!(s, occt_geom::Surface::Cylinder(c) if (c.radius() - 4.0).abs() < 1e-9),
    );
    for d in [4.5, 5.0, 5.9999, 6.0001, 7.0, 7.9] {
        let moved = move_cavity_wall(&drilled, &wall, &Vec3::new(d - 4.0, 0.0, 0.0)).unwrap();
        let p = ((d * d + 84.0) / (20.0 * d)).min(1.0).acos();
        let q = ((d * d - 84.0) / (8.0 * d)).max(-1.0).acos();
        let b = 100.0 * PI - 100.0 * p - 16.0 * q + 10.0 * d * p.sin();
        check(
            &format!("bore at {d}"),
            &moved,
            6.0 * b,
            2.0 * b + 12.0 * (10.0 * (PI - p) + 4.0 * q),
        );
    }
}

/// A ball of radius 2 hollowed out of a 10-cube about (5, 5, 5), moved by (1.5, -1, 0.5): still inside, the
/// box less a ball wherever it is.
#[test]
fn spherical_pocket_moved_inside_a_box() {
    let cube = MakeBox::new(10.0, 10.0, 10.0).solid().unwrap();
    let ball = MakeOneAxis::sphere_center(Pnt::new(5.0, 5.0, 5.0), 2.0)
        .solid()
        .unwrap();
    let pocketed = cut(cube.as_shape(), ball.as_shape());
    let wall = face_where(&pocketed, |s| matches!(s, occt_geom::Surface::Sphere(_)));
    let moved = move_cavity_wall(&pocketed, &wall, &Vec3::new(1.5, -1.0, 0.5)).unwrap();
    check(
        "pocket",
        &moved,
        1000.0 - 32.0 / 3.0 * PI,
        600.0 + 16.0 * PI,
    );
}

/// The disk's outer cylinder bounds no cavity, and a blind bore's wall is not the whole of what its cylinder
/// encloses: both refused, not answered.
#[test]
fn a_wall_that_bounds_no_cavity_is_refused() {
    let disk = MakeOneAxis::cylinder(10.0, 6.0).solid().unwrap();
    let bore = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(Pnt::new(4.0, 0.0, -1.0), Dir::DZ),
        4.0,
        8.0,
    )
    .solid()
    .unwrap();
    let drilled = cut(disk.as_shape(), bore.as_shape());
    let rim = face_where(
        &drilled,
        |s| matches!(s, occt_geom::Surface::Cylinder(c) if (c.radius() - 10.0).abs() < 1e-9),
    );
    assert!(move_cavity_wall(&drilled, &rim, &Vec3::new(1.0, 0.0, 0.0)).is_err());
    let blind = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(Pnt::new(4.0, 0.0, 3.0), Dir::DZ),
        4.0,
        5.0,
    )
    .solid()
    .unwrap();
    let drilled = cut(disk.as_shape(), blind.as_shape());
    let wall = face_where(
        &drilled,
        |s| matches!(s, occt_geom::Surface::Cylinder(c) if (c.radius() - 4.0).abs() < 1e-9),
    );
    assert!(move_cavity_wall(&drilled, &wall, &Vec3::new(1.0, 0.0, 0.0)).is_err());
}
