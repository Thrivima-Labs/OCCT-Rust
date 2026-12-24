//! Booleans of solids of revolution about one axis: the faces meet along parallels, found from their
//! meridians (occt-inttools `coaxial`). The dies cross along a circle where their meridians agree to second
//! order; the walk of the general face / face intersection lost that crossing and left the union short.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_bop::{Common, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{BezierCurve, Curve, GeomCurve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, D};
use occt_gprop::{surface_properties_eps, volume_properties_eps};
use occt_prim::api::MakeOneAxis;
use occt_prim::MakeRevol;
use occt_topo::{Explorer, Shape, ShapeEnum};

/// The solid turned from the closed meridian `edges` (in the XZ plane) about Z.
fn turned(edges: &[occt_topo::Edge]) -> Shape {
    let wire = MakeWire::from_edges(edges).unwrap().wire().unwrap().clone();
    let xz: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_d_d(
        Pnt::new(0.0, 0.0, 0.0),
        D::NY,
        D::X,
    ))));
    let face = MakeFace::surface_wire(&xz, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let s = MakeRevol::new(face.as_shape(), &occt_gp::gp::OZ, TAU, true)
        .unwrap()
        .shape()
        .clone();
    if volume_properties_eps(&s, 1e-12, false, false)
        .unwrap()
        .0
        .mass()
        < 0.0
    {
        s.reversed()
    } else {
        s
    }
}

fn segment(a: Pnt, b: Pnt) -> occt_topo::Edge {
    MakeEdge::from_points(&a, &b)
        .unwrap()
        .edge()
        .unwrap()
        .clone()
}

/// An annular die: top meridian rho = 4 + t - t^5/5, z = 2 + sign 2t^3/3 on [-1, 1] (a quintic Bezier),
/// closed down to z = 0 at both ends; one edge for the whole top.
fn die(sign: f64) -> Shape {
    let radii = [16.0 / 5.0, 16.0 / 5.0, 4.0, 4.0, 24.0 / 5.0, 24.0 / 5.0];
    let offsets = [-10.0, 2.0, 2.0, -2.0, -2.0, 10.0];
    let poles: Vec<Pnt> = radii
        .iter()
        .zip(offsets)
        .map(|(&r, dz)| Pnt::new(r, 0.0, 2.0 + sign * dz / 15.0))
        .collect();
    let curve: HCurve = Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()));
    let (p0, p1) = (curve.value(0.0).unwrap(), curve.value(1.0).unwrap());
    turned(&[
        MakeEdge::curve_params(&curve, 0.0, 1.0)
            .unwrap()
            .edge()
            .unwrap()
            .clone(),
        segment(p1, Pnt::new(24.0 / 5.0, 0.0, 0.0)),
        segment(
            Pnt::new(24.0 / 5.0, 0.0, 0.0),
            Pnt::new(16.0 / 5.0, 0.0, 0.0),
        ),
        segment(Pnt::new(16.0 / 5.0, 0.0, 0.0), p0),
    ])
}

fn faces(s: &Shape) -> usize {
    let mut n = 0;
    let mut ex = Explorer::new(s, ShapeEnum::Face, ShapeEnum::Shape);
    while ex.more() {
        n += 1;
        ex.next();
    }
    n
}

fn check(s: &Shape, volume: f64, area: f64) {
    let v = volume_properties_eps(s, 1e-12, false, false)
        .unwrap()
        .0
        .mass();
    let a = surface_properties_eps(s, 1e-12, false).unwrap().0.mass();
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v}, expected {volume}"
    );
    assert!((a - area).abs() <= 1e-9 * area, "area {a}, expected {area}");
    assert!(
        Analyzer::new(s, true).unwrap().is_valid(s).unwrap(),
        "the result is not valid"
    );
}

#[test]
fn dies_crossing_at_equal_curvature_unite() {
    let mut op = Fuse::new(die(-1.0), die(1.0));
    op.build();
    assert!(op.is_done());
    let r = op.shape().clone();
    // Each top split at the crossing; the two half tops, two walls, one base.
    assert_eq!(faces(&r), 5 + 2, "faces");
    check(&r, 404.0 * PI / 15.0, 224.0 * PI / 3.0);
}

#[test]
fn dies_crossing_at_equal_curvature_common() {
    let mut op = Common::new(die(-1.0), die(1.0));
    op.build();
    assert!(op.is_done());
    let r = op.shape().clone();
    // The lower top: z = 2 - 2|t|^3/3. Volume 16 pi int_0^1 (2 - 2t^3/3)(1 - t^4) dt, area as the union's.
    let v = 16.0 * PI * (8.0 / 5.0 - 1.0 / 12.0);
    let wall = 4.0 / 3.0;
    let a = 16.0 * PI * (4.0 / 5.0 + 6.0 / 5.0) + 2.0 * PI * (16.0 / 5.0 + 24.0 / 5.0) * wall;
    check(&r, v, a);
}

/// A cone turned from a straight quadratic Bezier (a surface of revolution, not a conical surface) and a
/// coaxial cylinder through it: the common is the cylinder under the cone.
#[test]
fn turned_cone_and_coaxial_cylinder_common() {
    let (big_r, h, r) = (5.0, 4.0, 2.0);
    let slant: HCurve = Arc::new(Curve::Bezier(
        BezierCurve::new(vec![
            Pnt::new(big_r, 0.0, 0.0),
            Pnt::new(big_r / 2.0, 0.0, h / 2.0),
            Pnt::new(0.0, 0.0, h),
        ])
        .unwrap(),
    ));
    let cone = turned(&[
        segment(Pnt::new(0.0, 0.0, 0.0), Pnt::new(big_r, 0.0, 0.0)),
        MakeEdge::curve_params(&slant, 0.0, 1.0)
            .unwrap()
            .edge()
            .unwrap()
            .clone(),
        segment(Pnt::new(0.0, 0.0, h), Pnt::new(0.0, 0.0, 0.0)),
    ]);
    let cyl: Shape = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, -1.0), Dir::DZ),
        r,
        h + 2.0,
    )
    .solid()
    .unwrap()
    .into();
    let mut op = Common::new(cone, cyl);
    op.build();
    assert!(op.is_done());
    let v = TAU * h * (r * r / 2.0 - r * r * r / (3.0 * big_r));
    let a = PI * r * r
        + TAU * r * h * (1.0 - r / big_r)
        + PI * r * r * (1.0 + (h / big_r).powi(2)).sqrt();
    check(op.shape(), v, a);
}
