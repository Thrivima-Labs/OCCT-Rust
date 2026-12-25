//! developable_surface: the developable surface ruled between two curves, checked on the oloid's
//! quarter (two circles of radius 10 in perpendicular planes, each through the other's centre),
//! whose area is exactly π r², a quarter of a ball's.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::MakeFace;
use occt_brepfill::developable::developable_surface;
use occt_geom::{BSplineSurface, Circle, Curve, GeomSurface, HCurve, Surface};
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop;

const R: f64 = 10.0;

fn circles() -> (HCurve, HCurve) {
    let a = Arc::new(Curve::Circle(
        Circle::new(
            Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(),
            R,
        )
        .unwrap(),
    ));
    let b = Arc::new(Curve::Circle(
        Circle::new(
            Ax2::new(
                Pnt::new(R, 0.0, 0.0),
                Dir::new(0.0, -1.0, 0.0).unwrap(),
                Dir::DX,
            )
            .unwrap(),
            R,
        )
        .unwrap(),
    ));
    (a, b)
}

fn quarter() -> BSplineSurface {
    let (a, b) = circles();
    developable_surface(&a, &b, (PI / 3.0, 0.0), (PI, 2.0 * PI / 3.0), 1e-9 * R).unwrap()
}

#[test]
fn oloid_quarter_area_is_a_quarter_of_a_balls() {
    let s = quarter();
    let face = MakeFace::surface(&Arc::new(Surface::BSpline(s)), 1e-9)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let area = brep_gprop::surface_properties(face.as_shape(), false)
        .unwrap()
        .mass();
    let exact = PI * R * R;
    assert!(
        (area - exact).abs() / exact < 1e-8,
        "area {area}, expected {exact}"
    );
}

#[test]
fn rails_on_the_circles_and_tangent_plane_constant_along_each_ruling() {
    let s = quarter();
    for k in 0..=40 {
        let u = k as f64 / 40.0;
        // Rail on the first circle: in the plane z = 0 at distance R from the origin.
        let p = s.value(u, 0.0).unwrap();
        assert!(
            p.z().abs() < 1e-8 && (p.x().hypot(p.y()) - R).abs() < 1e-8,
            "rail 1 at {u}: {p:?}"
        );
        // Rail on the second: in the plane y = 0 at distance R from (R, 0, 0).
        let q = s.value(u, 1.0).unwrap();
        assert!(
            q.y().abs() < 1e-8 && ((q.x() - R).hypot(q.z()) - R).abs() < 1e-8,
            "rail 2 at {u}: {q:?}"
        );
        // Developable: one normal along the whole ruling (away from the ends, where it degenerates).
        if k == 0 || k == 40 {
            continue;
        }
        let n = |v: f64| {
            let d = s.d1(u, v).unwrap();
            d.d1u.crossed(&d.d1v).normalized().unwrap()
        };
        let (n0, n1) = (n(0.1), n(0.9));
        assert!(n0.crossed(&n1).magnitude() < 1e-6, "twisted ruling at {u}");
    }
}

#[test]
fn ends_that_no_plane_touches_are_refused() {
    let (a, b) = circles();
    // (2π/3, 0) joins the first circle at 120° to (20, 0, 0): the chord and the two tangents span
    // space, cos t cos s + cos t − cos s = −2, not a plane.
    let r = developable_surface(&a, &b, (2.0 * PI / 3.0, 0.0), (PI, 2.0 * PI / 3.0), 1e-9);
    assert!(r.is_err());
}
