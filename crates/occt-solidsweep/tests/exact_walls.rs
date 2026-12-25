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
        // the wall one face, each half ball one face (its pieces across the seam merged)
        let t = face_types(&s);
        assert_eq!(t.get("Cylinder"), Some(&1), "{d:?}: {t:?}");
        assert_eq!(t.get("Sphere"), Some(&2), "{d:?}: {t:?}");
        assert_eq!(t.len(), 2, "{d:?}: {t:?}");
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
        // each half of the side one face, two generator planes and the two ends (an end the
        // slide runs in sweeps a plane region; one it crosses, its circle sweeps an extrusion)
        let t = face_types(&s);
        assert!(!t.contains_key("BSplineSurface"), "{d:?}: {t:?}");
        assert_eq!(t.get("Cylinder"), Some(&2), "{d:?}: {t:?}");
        assert_eq!(t.get("Plane"), Some(&4), "{d:?}: {t:?}");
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
        // the shank's two halves, the ball's wall, the two generator planes, the top, the two
        // ball pieces, and (unless the slide is level) the extrusion of the top circle's arc
        let t = face_types(&s);
        assert!(!t.contains_key("BSplineSurface"), "{d:?}: {t:?}");
        assert_eq!(t.get("Cylinder"), Some(&3), "{d:?}: {t:?}");
        assert_eq!(t.get("Plane"), Some(&3), "{d:?}: {t:?}");
        assert_eq!(t.get("Sphere"), Some(&2), "{d:?}: {t:?}");
        assert_eq!(
            t.get("SurfaceOfExtrusion").copied().unwrap_or(0),
            usize::from(d[2] != 0.0),
            "{d:?}: {t:?}"
        );
    }
}

/// A frustum and a pointed cone slid square to their axis (the projection a trapezoid or a
/// triangle: two generator planes), steeper than their half-angle (no generator touched: the
/// projection is the large end's ellipse) and exactly along a generator (the limit between: that
/// generator runs along the slide and sweeps nothing). All exact, no fitted surface.
#[test]
fn cones_slid_square_steep_and_along_a_generator() {
    let h = 7.0f64;
    for (big, small) in [(2.5f64, 1.0f64), (2.5, 0.0)] {
        let c = MakeOneAxis::cone_axes(
            Ax2::from_pnt_dir(Pnt::new(1.0, 2.0, 3.0), Dir::new(0.0, 0.0, 1.0).unwrap()),
            big,
            small,
            h,
        )
        .unwrap()
        .solid()
        .unwrap()
        .into_shape();
        let v0 = PI * h / 3.0 * (big * big + big * small + small * small);
        let g = big - small;
        let cases: Vec<([f64; 3], f64)> = vec![
            ([10.0, 0.0, 0.0], (big + small) * h),
            ([3.0, -4.0, 0.0], (big + small) * h),
            ([1.0, 0.0, -10.0], PI * big * big * 10.0 / 101f64.sqrt()),
            ([1.0, 0.0, 5.0], PI * big * big * 5.0 / 26f64.sqrt()),
            ([-g, 0.0, h], PI * big * big * h / (g * g + h * h).sqrt()),
            (
                [0.0, 2.0 * g, -2.0 * h],
                PI * big * big * h / (g * g + h * h).sqrt(),
            ),
        ];
        for (d, projected) in cases {
            let s = sweep_solid(&c, &Motion::slide(Vec3::new(d[0], d[1], d[2])), 0.0, 1.0)
                .unwrap_or_else(|e| panic!("{big} {small} {d:?}: {e}"));
            let ve = convex_slid(v0, projected, d);
            assert!(
                rel(vol(&s), ve) < 1e-10,
                "{big} {small} {d:?}: {} vs {ve}",
                vol(&s)
            );
            let t = face_types(&s);
            assert!(!t.contains_key("BSplineSurface"), "{d:?}: {t:?}");
        }
    }
}

/// A ball slid a thousandth, and a hundred-thousandth, of a unit: still the capsule. Slid less
/// than the tolerance its faces are sewn with, it is refused (the walls would close up), never
/// built from walls thinner than that.
#[test]
fn ball_slid_a_little_and_too_little() {
    let r = 2.5;
    let ball = MakeOneAxis::sphere_center(Pnt::new(1.0, 2.0, 3.0), r)
        .solid()
        .unwrap()
        .into_shape();
    for l in [1e-3, 1e-5] {
        let s = sweep_solid(&ball, &Motion::slide(Vec3::new(l, 0.0, 0.0)), 0.0, 1.0)
            .unwrap_or_else(|e| panic!("{l}: {e}"));
        let ve = 4.0 / 3.0 * PI * r * r * r + PI * r * r * l;
        assert!(rel(vol(&s), ve) < 1e-11, "{l}: {} vs {ve}", vol(&s));
    }
    for l in [5e-7, 1e-9] {
        match sweep_solid(&ball, &Motion::slide(Vec3::new(l, 0.0, -l)), 0.0, 1.0) {
            Err(occt_solidsweep::SweepError::BadMotion(m)) => {
                assert!(m.contains("within the tolerance"), "{m}")
            }
            other => panic!("{l}: {:?}", other.map(|s| vol(&s))),
        }
    }
}
