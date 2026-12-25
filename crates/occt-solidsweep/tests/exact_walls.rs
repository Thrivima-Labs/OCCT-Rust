//! Swept solids whose characteristic curves and walls are elementary: built exactly, with
//! elementary faces, and checked against closed forms.

use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_gprop::{surface_properties_eps, volume_properties_eps};
use occt_prim::api::MakeOneAxis;
use occt_solidsweep::{sweep_solid, Motion};
use occt_topo::Shape;
use std::collections::BTreeMap;
use std::f64::consts::PI;

fn vol(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-10, false, false)
        .unwrap()
        .0
        .mass()
}
fn area(s: &Shape) -> f64 {
    surface_properties_eps(s, 1e-10, false).unwrap().0.mass()
}
fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}
/// How many faces of each surface type.
fn face_types(s: &Shape) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    let mut ex = occt_topo::top_exp::Explorer::find(s, occt_topo::ShapeEnum::Face);
    while ex.more() {
        let f = occt_topo::Face::from_shape_unchecked(ex.current().clone());
        let sa = occt_brepadaptor::BRepAdaptorSurface::new(&f, true).unwrap();
        *out.entry(format!("{:?}", sa.get_type())).or_insert(0) += 1;
        ex.next();
    }
    out
}

/// A ball slid any way is a capsule: its wall is one circular cylinder about the slide's line
/// through the centre (the great circle square to the slide, carried along), whether that circle
/// is the ball's equator, one of its meridians (through both poles) or neither.
#[test]
fn ball_slid_is_a_capsule_with_a_cylinder() {
    let r = 2.5;
    let ball = MakeOneAxis::sphere_center(Pnt::new(1.0, 2.0, 3.0), r)
        .solid()
        .unwrap()
        .into_shape();
    for d in [
        [10.0f64, 0.0, -2.0],
        [10.0, 0.0, 0.0],
        [0.0, 0.0, -10.0],
        [3.0, -4.0, 7.0],
        [0.3, 0.2, 0.1],
    ] {
        let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let s = sweep_solid(&ball, &Motion::slide(Vec3::new(d[0], d[1], d[2])), 0.0, 1.0)
            .unwrap_or_else(|e| panic!("{d:?}: {e}"));
        let (ve, ae) = (
            4.0 / 3.0 * PI * r * r * r + PI * r * r * l,
            4.0 * PI * r * r + 2.0 * PI * r * l,
        );
        assert!(rel(vol(&s), ve) < 1e-10, "{d:?}: {} vs {ve}", vol(&s));
        assert!(rel(area(&s), ae) < 1e-10, "{d:?}: {} vs {ae}", area(&s));
        let t = face_types(&s);
        assert_eq!(t.get("Cylinder"), Some(&1), "{d:?}: {t:?}");
        assert!(
            t.keys().all(|k| k == "Cylinder" || k == "Sphere"),
            "{d:?}: {t:?}"
        );
    }
}

/// The projected area of a convex tool along `d` times the distance, plus its volume: what a
/// convex tool sweeps sliding along `d`.
fn convex_slid(volume: f64, projected: f64, d: [f64; 3]) -> f64 {
    volume + projected * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// A leaning cylinder slid aslant: its walls are the planes of the two generators the slide
/// touches it along and the elliptic cylinders its end circles sweep (both exact), with no
/// fitted surface; the volume against the closed form (the cylinder's projected area along the
/// slide is `2rh sin θ + πr² |cos θ|`).
#[test]
fn leaning_cylinder_slid_aslant() {
    let (r, h) = (2.5f64, 7.0f64);
    let axis = [0.2f64, -0.3, 1.0];
    let an = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let c = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(
            Pnt::new(1.0, 2.0, 3.0),
            Dir::new(axis[0], axis[1], axis[2]).unwrap(),
        ),
        r,
        h,
    )
    .solid()
    .unwrap()
    .into_shape();
    for d in [
        [10.0f64, 0.0, -2.0],
        [3.0, -4.0, 7.0],
        [0.0, 2.0, 0.1933],
        [1.0, 1.0, 0.0],
    ] {
        let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let cos = ((axis[0] * d[0] + axis[1] * d[1] + axis[2] * d[2]) / (an * l)).abs();
        let sin = (1.0 - cos * cos).sqrt();
        let s = sweep_solid(&c, &Motion::slide(Vec3::new(d[0], d[1], d[2])), 0.0, 1.0)
            .unwrap_or_else(|e| panic!("{d:?}: {e}"));
        let ve = convex_slid(PI * r * r * h, 2.0 * r * h * sin + PI * r * r * cos, d);
        assert!(rel(vol(&s), ve) < 1e-10, "{d:?}: {} vs {ve}", vol(&s));
        let t = face_types(&s);
        assert!(!t.contains_key("BSplineSurface"), "{d:?}: {t:?}");
        assert!(t.get("Plane").is_some_and(|n| *n >= 2), "{d:?}: {t:?}");
    }
}

/// A ball-end mill (a half ball under a cylinder) slid aslant, level and rising: every face
/// elementary or an exact extrusion. Convex, so it sweeps its projected area along the slide:
/// the shank's band `2rh sin θ`, half its top ellipse and half the ball's disc,
/// `πr² (1 + |cos θ|) / 2`.
#[test]
fn ball_end_mill_slid_aslant() {
    let (r, h) = (3.0f64, 27.0f64);
    let ball = MakeOneAxis::sphere_center(Pnt::new(-5.0, 0.0, 8.0), r)
        .solid()
        .unwrap()
        .into_shape();
    let shank = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(Pnt::new(-5.0, 0.0, 8.0), Dir::new(0.0, 0.0, 1.0).unwrap()),
        r,
        h,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut op = occt_bop::Fuse::new(ball, shank);
    op.build();
    assert!(op.is_done());
    let mill = op.shape().clone();
    let v0 = 2.0 / 3.0 * PI * r * r * r + PI * r * r * h;
    for d in [
        [10.0f64, 0.0, -2.0],
        [10.0, 0.0, 0.0],
        [3.0, -4.0, 7.0],
        [0.0, 2.0, 0.1933],
    ] {
        let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let cos = d[2].abs() / l;
        let sin = (1.0 - cos * cos).sqrt();
        let t = std::time::Instant::now();
        let s = sweep_solid(&mill, &Motion::slide(Vec3::new(d[0], d[1], d[2])), 0.0, 1.0)
            .unwrap_or_else(|e| panic!("{d:?}: {e}"));
        eprintln!("mill slid {d:?}: {:?}", t.elapsed());
        let ve = convex_slid(v0, 2.0 * r * h * sin + PI * r * r * (1.0 + cos) / 2.0, d);
        assert!(rel(vol(&s), ve) < 1e-10, "{d:?}: {} vs {ve}", vol(&s));
        let t = face_types(&s);
        assert!(!t.contains_key("BSplineSurface"), "{d:?}: {t:?}");
    }
}
