//! IntAna_QuadQuadGeo(Cylinder, Sphere) with the centre on the axis to within the tolerance
//! (a departure from OCCT 8.0.2, which asks for exact zero; see docs/STATUS.md).
use occt_gp::{Ax3, Cylinder, Dir, Pnt, Sphere, Vec3};
use occt_intana::{QuadQuadGeo, ResultType};

const TOL: f64 = 1e-7;

/// A cylinder of radius 3 along the slide of a raster move (tilted, as the ball's sweep is).
fn tilted_cylinder() -> (Cylinder, Pnt, Dir) {
    let loc = Pnt::new(5.0, 2.0, -1.806_636_367_186_461);
    let d = Dir::new(-0.999_253_047_850_657_4, 0.0, -0.038_643_839_886_481_04).unwrap();
    (
        Cylinder::new(Ax3::new(loc, d, Dir::DY).unwrap(), 3.0).unwrap(),
        loc,
        d,
    )
}

/// The point at arc length `s` along the axis, moved by `off` along a direction square to it.
fn on_axis(loc: Pnt, d: Dir, s: f64, off: f64) -> Pnt {
    let n = Vec3::new(0.0, 1.0, 0.0);
    Pnt::new(
        loc.x() + s * d.x() + off * n.x(),
        loc.y() + s * d.y() + off * n.y(),
        loc.z() + s * d.z() + off * n.z(),
    )
}

fn sphere(c: Pnt, r: f64) -> Sphere {
    Sphere::new(Ax3::new(c, Dir::DZ, Dir::DX).unwrap(), r).unwrap()
}

#[test]
fn centre_off_the_axis_within_the_tolerance_gives_the_touching_circle() {
    let (cyl, loc, d) = tilted_cylinder();
    for off in [0.0, 1e-9, 1e-8] {
        let c = on_axis(loc, d, 5.003_737_552_519_602, off);
        let q = QuadQuadGeo::cylinder_sphere(&cyl, &sphere(c, 3.0), TOL);
        assert!(q.is_done());
        assert_eq!(
            q.type_inter().unwrap(),
            ResultType::Circle,
            "offset {off:e}"
        );
        assert_eq!(q.nb_solutions().unwrap(), 1, "offset {off:e}");
        let circ = q.circle(1).unwrap();
        assert!((circ.radius() - 3.0).abs() < 1e-12);
        // the circle lies on the cylinder: its centre is on the axis
        let v = Vec3::from_points(&loc, circ.location());
        let along = v.dot(&Vec3::from_dir(&d));
        let radial = (v.square_magnitude() - along * along).max(0.0).sqrt();
        assert!(
            radial < 1e-12,
            "offset {off:e}: circle centre {radial:e} off the axis"
        );
        assert!(circ.location().distance(&c) <= off + 1e-12);
    }
}

#[test]
fn radii_within_the_tolerance_touch_along_one_circle() {
    let cyl = Cylinder::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(),
        3.0,
    )
    .unwrap();
    for dr in [-5e-8, 0.0, 5e-8] {
        let q = QuadQuadGeo::cylinder_sphere(&cyl, &sphere(Pnt::new(0.0, 0.0, 5.0), 3.0 + dr), TOL);
        assert_eq!(q.type_inter().unwrap(), ResultType::Circle, "dr {dr:e}");
        assert_eq!(q.nb_solutions().unwrap(), 1, "dr {dr:e}");
        let circ = q.circle(1).unwrap();
        assert!(circ.location().distance(&Pnt::new(0.0, 0.0, 5.0)) < 1e-15);
        assert!((circ.radius() - 3.0).abs() < 1e-15);
    }
}

#[test]
fn radii_apart_by_more_than_the_tolerance_keep_their_answers() {
    let cyl = Cylinder::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(),
        3.0,
    )
    .unwrap();
    let q = QuadQuadGeo::cylinder_sphere(&cyl, &sphere(Pnt::new(0.0, 0.0, 5.0), 3.0 - 1e-5), TOL);
    assert_eq!(q.type_inter().unwrap(), ResultType::Empty);
    let q = QuadQuadGeo::cylinder_sphere(&cyl, &sphere(Pnt::new(0.0, 0.0, 5.0), 3.0 + 1e-5), TOL);
    assert_eq!(q.type_inter().unwrap(), ResultType::Circle);
    assert_eq!(q.nb_solutions().unwrap(), 2);
    let h = ((3.0f64 + 1e-5).powi(2) - 9.0).sqrt();
    let z: Vec<f64> = (1..=2)
        .map(|i| q.circle(i).unwrap().location().z())
        .collect();
    assert!(
        (z[0] - (5.0 + h)).abs() < 1e-12 && (z[1] - (5.0 - h)).abs() < 1e-12,
        "{z:?}"
    );
}

#[test]
fn centre_off_the_axis_beyond_the_tolerance_takes_the_general_path() {
    let (cyl, loc, d) = tilted_cylinder();
    for off in [1e-6, 1e-3, 0.5] {
        let c = on_axis(loc, d, 2.0, off);
        let q = QuadQuadGeo::cylinder_sphere(&cyl, &sphere(c, 3.0), TOL);
        assert!(q.is_done());
        assert_eq!(
            q.type_inter().unwrap(),
            ResultType::NoGeometricSolution,
            "offset {off:e}"
        );
    }
    // without a tolerance only the exact case is geometric, as in OCCT
    let c = on_axis(loc, d, 2.0, 1e-12);
    let q = QuadQuadGeo::cylinder_sphere(&cyl, &sphere(c, 3.0), 0.0);
    assert_eq!(q.type_inter().unwrap(), ResultType::NoGeometricSolution);
}
