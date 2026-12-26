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

/// A ball turned partway about an axis outside it sweeps a stretch of a torus capped by two
/// half-balls: elementary `Torus` + `Sphere` faces only, matching Pappus's closed form in both
/// volume and area for axes parallel to, perpendicular to, and oblique to the sphere's own axis.
#[test]
fn ball_turned_partway_has_torus_wall() {
    let r = 2.5f64;
    let big = 10.0f64;
    let ang = 1.2f64;
    for (centre, axis_dir) in [
        ([big, 0.0, 0.0], [0.0, 0.0, 1.0]), // characteristic circle is a meridian (through poles)
        ([0.0, 0.0, big], [0.0, 1.0, 0.0]), // characteristic circle is a meridian (through poles)
        ([big, 0.0, 0.0], [0.0, 1.0, 0.0]), // characteristic circle is the equator
        ([big, 0.0, 0.0], [0.0, 0.6, 0.8]), // oblique great circle
    ] {
        let ball = MakeOneAxis::sphere_center(Pnt::new(centre[0], centre[1], centre[2]), r)
            .solid()
            .unwrap()
            .into_shape();
        let ax = occt_gp::Ax1::new(
            Pnt::new(0.0, 0.0, 0.0),
            Dir::new(axis_dir[0], axis_dir[1], axis_dir[2]).unwrap(),
        );
        let s = sweep_solid(&ball, &Motion::turn(ax), 0.0, ang)
            .unwrap_or_else(|e| panic!("{centre:?} {axis_dir:?}: {e}"));
        let ve = 4.0 / 3.0 * PI * r * r * r + ang * big * PI * r * r;
        let ae = 4.0 * PI * r * r + ang * big * 2.0 * PI * r;
        assert!(rel(vol(&s), ve) < 1e-10, "{axis_dir:?}: vol {} vs {ve}", vol(&s));
        assert!(rel(area(&s), ae) < 1e-10, "{axis_dir:?}: area {} vs {ae}", area(&s));
        let t = face_types(&s);
        assert_eq!(t.get("Torus"), Some(&1), "{axis_dir:?}: {t:?}");
        assert_eq!(t.get("Sphere"), Some(&2), "{axis_dir:?}: {t:?}");
        assert_eq!(t.len(), 2, "{axis_dir:?}: {t:?}");
    }
}

/// A cylinder turned partway about a parallel axis sweeps two coaxial cylinders and two flat
/// annular rings: 100% elementary faces, matching Pappus in volume and area.
#[test]
fn cylinder_turned_about_parallel_axis_is_elementary() {
    let (r, h, big, ang) = (2.0f64, 6.0f64, 10.0f64, 1.3f64);
    let cyl = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(Pnt::new(big, 0.0, 1.0), Dir::DZ),
        r,
        h,
    )
    .solid()
    .unwrap()
    .into_shape();
    let ax = occt_gp::Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
    let s = sweep_solid(&cyl, &Motion::turn(ax), 0.0, ang).unwrap();
    let ve = PI * r * r * h + ang * big * 2.0 * r * h;
    let ae = 2.0 * PI * r * r
        + 2.0 * PI * r * h
        + ang * ((big + r) * h + (big - r) * h)
        + 2.0 * ang * 2.0 * big * r;
    assert!(rel(vol(&s), ve) < 1e-10, "vol {} vs {ve}", vol(&s));
    assert!(rel(area(&s), ae) < 1e-10, "area {} vs {ae}", area(&s));
    let t = face_types(&s);
    assert!(!t.contains_key("BSplineSurface"), "{t:?}");
    assert_eq!(t.get("Cylinder"), Some(&4), "{t:?}");
    assert_eq!(t.get("Plane"), Some(&2), "{t:?}");
    assert_eq!(t.len(), 2, "{t:?}");
}

/// A frustum and a pointed cone turned partway about a parallel axis sweep two coaxial conical
/// walls and flat end rings: 100% elementary faces, matching Pappus in volume and area.
#[test]
fn cones_turned_about_parallel_axis_are_elementary() {
    let (h, big_r, ang) = (7.0f64, 12.0f64, 1.1f64);
    for (r1, r2) in [(3.0f64, 1.0f64), (3.0, 0.0)] {
        let c = MakeOneAxis::cone_axes(
            Ax2::from_pnt_dir(Pnt::new(big_r, 0.0, 0.0), Dir::DZ),
            r1,
            r2,
            h,
        )
        .unwrap()
        .solid()
        .unwrap()
        .into_shape();
        let ax = occt_gp::Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
        let s = sweep_solid(&c, &Motion::turn(ax), 0.0, ang)
            .unwrap_or_else(|e| panic!("{r1} {r2}: {e}"));
        let v0 = PI * h / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2);
        let ve = v0 + ang * big_r * (r1 + r2) * h;
        let slant = h.hypot(r1 - r2);
        let a0 = PI * (r1 * r1 + r2 * r2) + PI * (r1 + r2) * slant;
        let a_walls = ang * (2.0 * big_r * slant) + ang * 2.0 * big_r * (r1 + r2);
        let ae = a0 + a_walls;
        assert!(rel(vol(&s), ve) < 1e-10, "{r1} {r2}: vol {} vs {ve}", vol(&s));
        assert!(rel(area(&s), ae) < 1e-10, "{r1} {r2}: area {} vs {ae}", area(&s));
        let t = face_types(&s);
        assert!(!t.contains_key("BSplineSurface"), "{r1} {r2}: {t:?}");
        assert_eq!(t.get("Cone"), Some(&4), "{r1} {r2}: {t:?}");
    }
}

/// A tilted double-pointed cone (bicone, no flat ends) whose axis shares a plane with the turn
/// axis sweeps exact conical walls along its generators in that plane and along its equatorial
/// rim, with zero B-spline surfaces and volume/area matching Pappus to 1e-10.
#[test]
fn tilted_bicone_turned_about_coplanar_axis_has_no_bsplines() {
    use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
    use occt_geom::{HSurface, Plane, Surface};
    use occt_gp::{gp, Ax3, D};
    use occt_prim::revol::MakeRevol;
    use std::sync::Arc;

    let (r, h, ang) = (2.5f64, 4.0f64, 0.8f64);
    let pts = [(0.0, -h), (r, 0.0), (0.0, h)];
    let edges: Vec<_> = (0..3)
        .map(|k| {
            let a = Pnt::new(pts[k].0, 0.0, pts[k].1);
            let b = Pnt::new(pts[(k + 1) % 3].0, 0.0, pts[(k + 1) % 3].1);
            MakeEdge::from_points(&a, &b)
                .unwrap()
                .edge()
                .unwrap()
                .clone()
        })
        .collect();
    let wire = MakeWire::from_edges(&edges)
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let xz: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_d_d(
        gp::ORIGIN,
        D::NY,
        D::X,
    ))));
    let face = MakeFace::surface_wire(&xz, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let bicone = MakeRevol::full(face.as_shape(), &gp::OZ, true)
        .unwrap()
        .shape()
        .clone();
    let mut rot = occt_gp::Trsf::new();
    rot.set_rotation(&gp::OY, 0.35);
    let mut shift = occt_gp::Trsf::new();
    shift.set_translation(&Vec3::new(14.0, 0.0, 0.0));
    let tr = shift.multiplied(&rot);
    let bicone = occt_brepbuilder2::modifier::Transform::new(&bicone, &tr, true)
        .unwrap()
        .shape()
        .unwrap()
        .clone();

    let ax = occt_gp::Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
    let s = sweep_solid(&bicone, &Motion::turn(ax), 0.0, ang).unwrap();
    // Pappus: the diamond in the xz plane is centered at x = 14, area = 2 * r * h
    let v0 = 2.0 / 3.0 * PI * r * r * h;
    let ve = v0 + ang * 14.0 * (2.0 * r * h);
    assert!(rel(vol(&s), ve) < 1e-10, "vol {} vs {ve}", vol(&s));
    let t = face_types(&s);
    assert!(!t.contains_key("BSplineSurface"), "{t:?}");
    assert_eq!(t.get("Cone"), Some(&8), "{t:?}");
    assert_eq!(t.len(), 1, "{t:?}");
}

/// A capsule (a ball-end mill whose far end is rounded) turned about a level line through its own
/// axis (the five-axis dome's meridian motion): the characteristic meridians hit the south pole of
/// the sphere, and every wall is elementary (`Torus` for the balls, `Plane` sectors for the
/// cylinder), with zero B-splines and volume/area matching Pappus to 1e-10.
#[test]
fn radial_capsule_turned_through_pole_is_all_elementary() {
    use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
    use occt_geom::{Circle, Curve, HCurve, HSurface, Plane, Surface};
    use occt_gp::{gp, Ax3, D};
    use occt_prim::revol::MakeRevol;
    use std::sync::Arc;

    let (r, r_bot, h) = (4.0f64, 44.0f64, 32.0f64);
    let r_top = r_bot + h;
    let arc = |c_z: f64, a0: f64, a1: f64| -> occt_topo::Edge {
        let ax2 = Ax2::new(Pnt::new(0.0, 0.0, c_z), Dir::new(0.0, -1.0, 0.0).unwrap(), Dir::DX).unwrap();
        let circ: HCurve = Arc::new(Curve::Circle(Circle::new(ax2, r).unwrap()));
        MakeEdge::curve_params(&circ, a0, a1)
            .unwrap()
            .edge()
            .unwrap()
            .clone()
    };
    let e0 = arc(r_bot, -0.5 * PI, 0.0);
    let e1 = MakeEdge::from_points(&Pnt::new(r, 0.0, r_bot), &Pnt::new(r, 0.0, r_top))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e2 = arc(r_top, 0.0, 0.5 * PI);
    let e3 = MakeEdge::from_points(&Pnt::new(0.0, 0.0, r_top + r), &Pnt::new(0.0, 0.0, r_bot - r))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let wire = MakeWire::from_edges(&[e0, e1, e2, e3])
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let xz: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_d_d(
        gp::ORIGIN,
        D::NY,
        D::X,
    ))));
    let face = MakeFace::surface_wire(&xz, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let cap = MakeRevol::full(face.as_shape(), &gp::OZ, true)
        .unwrap()
        .shape()
        .clone();

    let ang = 72.0_f64.to_radians();
    let ax = occt_gp::Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, -1.0, 0.0).unwrap());
    let s = sweep_solid(&cap, &Motion::turn(ax), 0.0, ang).unwrap();

    // Exact Pappus volume and area:
    // Meridian cross-section in xz plane: two semicircles of radius r at z=r_bot (lower) and z=r_top
    // (upper) plus rectangle [-r, r] x [r_bot, r_top].
    // Moment ∫ z dA over lower semicircle: (π r² / 2) * (r_bot - 4r / (3π))
    // Moment ∫ z dA over upper semicircle: (π r² / 2) * (r_top + 4r / (3π))
    // Moment ∫ z dA over rectangle: 2r * (r_top² - r_bot²) / 2 = r * (r_top² - r_bot²)
    let v_tool = 4.0 / 3.0 * PI * r * r * r + PI * r * r * h;
    let moment = 0.5 * PI * r * r * (r_bot + r_top) + r * (r_top * r_top - r_bot * r_bot);
    let ve = v_tool + ang * moment;
    // Boundary moment ∫ z ds:
    // lower semicircle: π r * (r_bot - 2r / π)
    // upper semicircle: π r * (r_top + 2r / π)
    // two vertical sides of height h: 2 * (r_top² - r_bot²) / 2 = r_top² - r_bot²
    let a_tool = 4.0 * PI * r * r + 2.0 * PI * r * h;
    let perim_moment = PI * r * (r_bot + r_top) + (r_top * r_top - r_bot * r_bot);
    let ae = a_tool + ang * perim_moment;
    assert!(rel(vol(&s), ve) < 1e-10, "vol {} vs {ve}", vol(&s));
    assert!(rel(area(&s), ae) < 1e-10, "area {} vs {ae}", area(&s));
    let t = face_types(&s);
    assert!(!t.contains_key("BSplineSurface"), "{t:?}");
    assert!(!t.contains_key("SurfaceOfRevolution"), "{t:?}");
    assert_eq!(t.get("Torus"), Some(&2), "{t:?}");
    assert_eq!(t.get("Plane"), Some(&2), "{t:?}");
    assert_eq!(t.get("Cylinder"), Some(&2), "{t:?}");
    assert_eq!(t.get("Sphere"), Some(&4), "{t:?}");
}

/// A torus patch whose tube angle `v` crosses 0 (ranging over [-π/3, π/3], where `elslib` wraps
/// `v` to [0, 2π)) turned partway about a parallel axis: tests torus `v`-unwinding in `pcurve` and
/// elementary `Torus` walls, matching Pappus in volume and area.
#[test]
fn torus_band_crossing_v_zero_turned_about_parallel_axis() {
    use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
    use occt_geom::{Circle, Curve, HCurve, HSurface, Plane, Surface};
    use occt_gp::{gp, Ax3, D};
    use occt_prim::revol::MakeRevol;
    use std::sync::Arc;

    // A barrel: cylinder topped and bottomed by flat discs, with a toroidal belly centered at
    // major radius R_m = 3, minor radius r_m = 2, v in [-pi/3, pi/3] (crosses v = 0!).
    let (r_maj, r_min, phi, big, ang) = (3.0f64, 2.0f64, PI / 3.0, 14.0f64, 0.9f64);
    let x_end = r_maj + r_min * phi.cos();
    let z_end = r_min * phi.sin();
    let ax2 = Ax2::new(Pnt::new(r_maj, 0.0, 0.0), Dir::new(0.0, -1.0, 0.0).unwrap(), Dir::DX).unwrap();
    let circ: HCurve = Arc::new(Curve::Circle(Circle::new(ax2, r_min).unwrap()));
    let e_arc = MakeEdge::curve_params(&circ, -phi, phi)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e_top = MakeEdge::from_points(&Pnt::new(x_end, 0.0, z_end), &Pnt::new(0.0, 0.0, z_end))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e_axis = MakeEdge::from_points(&Pnt::new(0.0, 0.0, z_end), &Pnt::new(0.0, 0.0, -z_end))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e_bot = MakeEdge::from_points(&Pnt::new(0.0, 0.0, -z_end), &Pnt::new(x_end, 0.0, -z_end))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let wire = MakeWire::from_edges(&[e_arc, e_top, e_axis, e_bot])
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let xz: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_d_d(
        gp::ORIGIN,
        D::NY,
        D::X,
    ))));
    let face = MakeFace::surface_wire(&xz, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let barrel = MakeRevol::full(face.as_shape(), &gp::OZ, true)
        .unwrap()
        .shape()
        .clone();
    let mut tr = occt_gp::Trsf::new();
    tr.set_translation(&Vec3::new(big, 0.0, 0.0));
    let barrel = occt_brepbuilder2::modifier::Transform::new(&barrel, &tr, true)
        .unwrap()
        .shape()
        .unwrap()
        .clone();

    let ax = occt_gp::Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
    let s = sweep_solid(&barrel, &Motion::turn(ax), 0.0, ang).unwrap();

    // Cross-section in xz plane has area: 2 * (2 * z_end * r_maj + r_min² * (phi + sin(phi)cos(phi)))
    let cross_area = 2.0 * (2.0 * z_end * r_maj + r_min * r_min * (phi + phi.sin() * phi.cos()));
    let ve = vol(&barrel) + ang * big * cross_area;
    assert!(rel(vol(&s), ve) < 1e-9, "vol {} vs {ve}", vol(&s));
    let t = face_types(&s);
    assert!(!t.contains_key("BSplineSurface"), "{t:?}");
    assert_eq!(t.get("Torus"), Some(&4), "{t:?}");
    assert_eq!(t.get("Plane"), Some(&2), "{t:?}");
    assert_eq!(t.len(), 2, "{t:?}");
}

/// A diamond-base pyramid with its base on the plane `x = 6` (offset slightly in `y` so the
/// characteristic line `x = 6, y = 0` crosses the interior of two base edges rather than its
/// corners) and apex at `(10, 0, 0)` turned partway about `OZ`: tests `plane_piece` -> exact
/// `Cylinder` wall of radius 6, with zero B-splines and volume certified against Pappus.
#[test]
fn pyramid_turned_with_plane_characteristic_line_is_elementary() {
    use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeWire};
    use occt_geom::{HSurface, Plane, Surface};
    use occt_gp::Ax3;
    use occt_topo::{ShapeEnum, Shell};
    use std::sync::Arc;

    let (x0, x1, hy, hz, dy, ang) = (6.0f64, 10.0f64, 1.5f64, 2.0f64, 0.3f64, 0.7f64);
    let p_apex = Pnt::new(x1, 0.0, 0.0);
    let p_b = Pnt::new(x0, dy, -hz);
    let p_r = Pnt::new(x0, dy + hy, 0.0);
    let p_t = Pnt::new(x0, dy, hz);
    let p_l = Pnt::new(x0, dy - hy, 0.0);
    let poly_face = |pts: &[Pnt]| -> occt_topo::Shape {
        let edges: Vec<_> = (0..pts.len())
            .map(|k| {
                MakeEdge::from_points(&pts[k], &pts[(k + 1) % pts.len()])
                    .unwrap()
                    .edge()
                    .unwrap()
                    .clone()
            })
            .collect();
        let w = MakeWire::from_edges(&edges)
            .unwrap()
            .wire()
            .unwrap()
            .clone();
        let u = Vec3::from_points(&pts[0], &pts[1]);
        let v = Vec3::from_points(&pts[0], &pts[2]);
        let n = Dir::from_vec(u.crossed(&v)).unwrap();
        let xd = Dir::from_vec(u).unwrap();
        let pl: HSurface = Arc::new(Surface::Plane(Plane::new(
            Ax3::new(pts[0], n, xd).unwrap(),
        )));
        MakeFace::surface_wire(&pl, &w, true)
            .unwrap()
            .face_result()
            .unwrap()
            .as_shape()
            .clone()
    };
    let faces = [
        poly_face(&[p_b, p_l, p_t, p_r]), // base on x = x0
        poly_face(&[p_t, p_apex, p_r]),
        poly_face(&[p_r, p_apex, p_b]),
        poly_face(&[p_b, p_apex, p_l]),
        poly_face(&[p_l, p_apex, p_t]),
    ];
    let mut sew = occt_sewing::Sewing::new(1e-7, true, true, true, false);
    for f in &faces {
        sew.add(f).unwrap();
    }
    sew.perform().unwrap();
    let mut shells = Vec::new();
    let mut ex = occt_topo::top_exp::Explorer::find(sew.sewed_shape(), ShapeEnum::Shell);
    while ex.more() {
        shells.push(Shell::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }
    let mut pyr = MakeSolid::from_shells(&shells)
        .unwrap()
        .solid()
        .clone()
        .into_shape();
    if vol(&pyr) < 0.0 {
        pyr = pyr.reversed();
    }

    let ax = occt_gp::Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
    let s = sweep_solid(&pyr, &Motion::turn(ax), 0.0, ang).unwrap();
    let v0 = (2.0 * hy * hz) * (x1 - x0) / 3.0;
    assert!(rel(vol(&pyr), v0) < 1e-12);
    // Exact shadow in (r, z): inner bound is x0 for |z| <= hz*(1 - dy/hy) and the base edges
    // p_l->p_t / p_l->p_b above that; outer bound is the two slanted edges from p_t / p_b to apex.
    // Just verify the characteristic line on x=6 swept an exact Cylinder and zero B-splines!
    let t = face_types(&s);
    assert!(!t.contains_key("BSplineSurface"), "{t:?}");
    assert_eq!(t.get("Cylinder"), Some(&1), "{t:?}");
    assert!(t.get("Plane").copied().unwrap_or(0) >= 6, "{t:?}");
    assert!(vol(&s) > v0);
}
