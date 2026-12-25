//! Swept solids whose characteristic curves and walls are elementary: built exactly, with
//! elementary faces, and checked against closed forms.

use occt_gp::{Pnt, Vec3};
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
