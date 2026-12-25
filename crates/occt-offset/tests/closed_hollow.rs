//! MakeThickSolid::make_closed_hollow_by_join: a hollow with no opening, one solid bounded by the outside and a
//! closed cavity facing in (the solid less its inner parallel body). Closed-form volumes and areas: the box, the
//! sphere and the torus, the spheroids by Steiner's formula (wall below the least radius of curvature), and a box
//! hollowed outward (its Minkowski sum with a ball, less the box).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{Curve, Ellipse, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_offset::api::MakeThickSolid;
use occt_offset::JoinType;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::revol::MakeRevol;
use occt_topo::{top_exp, IndexedMapOfShape, Shape, ShapeEnum};

fn shells(s: &Shape) -> usize {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Shell, &mut m);
    m.extent()
}

fn hollow(s: &Shape, offset: f64) -> Shape {
    let mut ts = MakeThickSolid::new();
    ts.make_closed_hollow_by_join(s, offset, 1e-7, true, false, JoinType::Arc);
    assert!(ts.is_done(), "the hollow is not done");
    ts.shape().clone()
}

fn check(label: &str, s: &Shape, volume: f64, area: f64, rel: f64) {
    assert_eq!(s.shape_type(), ShapeEnum::Solid, "{label}: one solid");
    assert_eq!(shells(s), 2, "{label}: the outside and the cavity");
    let v = brep_gprop::volume_properties_eps(s, 1e-12, false, false)
        .unwrap()
        .0
        .mass();
    let a = brep_gprop::surface_properties_eps(s, 1e-12, false)
        .unwrap()
        .0
        .mass();
    assert!(
        (v - volume).abs() <= rel * volume,
        "{label}: volume {v}, expected {volume}"
    );
    assert!(
        (a - area).abs() <= rel * area,
        "{label}: area {a}, expected {area}"
    );
    assert!(
        Analyzer::new(s, true).unwrap().is_valid(s).unwrap(),
        "{label}: not valid"
    );
}

/// The solid spheroid (x^2 + y^2)/eq^2 + z^2/pole^2 <= 1, turned from a half ellipse.
fn spheroid(eq: f64, pole: f64) -> Shape {
    let o = Pnt::new(0.0, 0.0, 0.0);
    let plane = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(
        &Ax2::new(o, Dir::DY, Dir::DZ).unwrap(),
    ))));
    // Major axis along z (prolate) or x (oblate); the half on x >= 0.
    let (frame, maj, min, a, b) = if pole >= eq {
        (Ax2::new(o, Dir::DY, Dir::DZ).unwrap(), pole, eq, 0.0, PI)
    } else {
        (
            Ax2::new(o, Dir::new(0.0, -1.0, 0.0).unwrap(), Dir::DX).unwrap(),
            eq,
            pole,
            -PI / 2.0,
            PI / 2.0,
        )
    };
    let el = Arc::new(Curve::Ellipse(Ellipse::new(frame, maj, min).unwrap()));
    let arc = MakeEdge::curve_params(&el, a, b)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let (p, q) = if pole >= eq {
        (-pole, pole)
    } else {
        (pole, -pole)
    };
    let axis = MakeEdge::from_points(&Pnt::new(0.0, 0.0, p), &Pnt::new(0.0, 0.0, q))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let wire = MakeWire::from_edges(&[arc, axis])
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let face = MakeFace::surface_wire(&plane, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let s = MakeRevol::full(face.as_shape(), &Ax1::new(o, Dir::DZ), true)
        .unwrap()
        .shape()
        .clone();
    if brep_gprop::volume_properties(&s, false, false)
        .unwrap()
        .mass()
        < 0.0
    {
        s.reversed()
    } else {
        s
    }
}

#[test]
fn box_hollowed_inward_and_outward() {
    let (a, b, c, t) = (10.0, 8.0, 6.0, 1.0);
    let block: Shape = MakeBox::from_corners(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(a, b, c))
        .solid()
        .unwrap()
        .into();
    let (ia, ib, ic) = (a - 2.0 * t, b - 2.0 * t, c - 2.0 * t);
    let inner_area = 2.0 * (ia * ib + ib * ic + ia * ic);
    check(
        "box inward",
        &hollow(&block, -t),
        a * b * c - ia * ib * ic,
        2.0 * (a * b + b * c + a * c) + inner_area,
        1e-9,
    );
    // Outward: the Minkowski sum with a ball of radius t, less the box.
    let grown = a * b * c
        + 2.0 * t * (a * b + b * c + a * c)
        + PI * t * t * (a + b + c)
        + 4.0 / 3.0 * PI * t.powi(3);
    let grown_area = 2.0 * (a * b + b * c + a * c) + 2.0 * PI * t * (a + b + c) + 4.0 * PI * t * t;
    check(
        "box outward",
        &hollow(&block, t),
        grown - a * b * c,
        grown_area + 2.0 * (a * b + b * c + a * c),
        1e-9,
    );
}

#[test]
fn sphere_and_torus_hollowed() {
    let (r, t) = (5.0, 1.5);
    let ball: Shape = MakeOneAxis::sphere(r).solid().unwrap().into();
    let ri = r - t;
    check(
        "sphere",
        &hollow(&ball, -t),
        4.0 / 3.0 * PI * (r.powi(3) - ri.powi(3)),
        4.0 * PI * (r * r + ri * ri),
        1e-9,
    );

    let (big, small, t) = (6.0, 2.0, 0.5);
    let ring: Shape = MakeOneAxis::torus(big, small).solid().unwrap().into();
    let si = small - t;
    check(
        "torus",
        &hollow(&ring, -t),
        2.0 * PI * PI * big * (small * small - si * si),
        4.0 * PI * PI * big * (small + si),
        1e-9,
    );
}

/// Steiner: the inner parallel body at depth d below the least radius of curvature has volume
/// V - S d + M d^2 - 4 pi d^3 / 3 and area S - 2 M d + 4 pi d^2 (S the area, M the integral of mean curvature).
fn steiner(label: &str, eq: f64, pole: f64, d: f64, s: f64, m: f64) {
    let solid = spheroid(eq, pole);
    let wall = s * d - m * d * d + 4.0 * PI * d.powi(3) / 3.0;
    check(
        label,
        &hollow(&solid, -d),
        wall,
        s + (s - 2.0 * m * d + 4.0 * PI * d * d),
        1e-8,
    );
}

#[test]
fn spheroids_hollowed() {
    let r3 = 3.0_f64.sqrt();
    // Oblate a = 6, c = 3, least radius of curvature c^2/a = 3/2.
    steiner(
        "oblate",
        6.0,
        3.0,
        1.0,
        72.0 * PI + 12.0 * r3 * PI * (2.0 + r3).ln(),
        6.0 * PI + 8.0 * r3 * PI * PI / 3.0,
    );
    // Prolate a = 3, c = 6, least radius of curvature a^2/c = 3/2.
    steiner(
        "prolate",
        3.0,
        6.0,
        1.0,
        18.0 * PI + 8.0 * r3 * PI * PI,
        12.0 * PI + 2.0 * r3 * PI * (2.0 + r3).ln(),
    );
}

/// The prolate spheroid of polar radius 10 and equatorial radius 4 hollowed to wall t, through the curvature
/// limit at its tips (t > 8/5): the cavity's parallel is trimmed where the normals of a whole latitude meet on
/// the axis, leaving two pointed ends. Volume and area as brep-bench's
/// shell/prolate-spheroid-past-its-tip-curvature derives them.
#[test]
fn prolate_spheroid_hollowed_past_its_tip_curvature() {
    let solid = spheroid(4.0, 10.0);
    for t in [0.5, 1.0, 1.6, 2.0, 3.0, 3.5] {
        let d: f64 = 84.0;
        let sd = d.sqrt();
        let u = ((100.0 - 25.0 * t * t / 4.0) / d).sqrt().min(1.0);
        let w = (100.0 - d * u * u).sqrt();
        let q = sd * u / 10.0;
        let im2 = 2.0 * (100.0 * u - 28.0 * u.powi(3));
        let im1 = u * w + 100.0 * q.asin() / sd;
        let i0 = 2.0 * u;
        let i1 = 2.0 * q.asin() / sd;
        let i2 = ((1.0 + q) / (1.0 - q)).ln() / (10.0 * sd);
        let i3 = 2.0 * u / (100.0 * w);
        let i4 = (2.0 * u / (w * w) + i2) / 200.0;
        let i5 = (2.0 * u / w.powi(3) + 2.0 * i3) / 300.0;
        let j = [
            im2 - 16.0 * i0,
            im1 - 16.0 * i1,
            i0 - 16.0 * i2,
            i1 - 16.0 * i3,
            i2 - 16.0 * i4,
            i3 - 16.0 * i5,
        ]
        .map(|x| x / d);
        let f = 10.0
            * PI
            * (16.0 * (j[0] - 40.0 * t * j[3]) - 80.0 * t * (j[1] - 40.0 * t * j[4])
                + 100.0 * t * t * (j[2] - 40.0 * t * j[5]));
        let s0 = 8.0 * PI * (4.0 + 100.0 * (sd / 10.0).asin() / sd);
        let s = 2.0 * PI * (4.0 * im1 - 10.0 * t * i0 - 160.0 * t * i2 + 400.0 * t * t * i3);
        check(
            &format!("prolate t={t}"),
            &hollow(&solid, -t),
            640.0 * PI / 3.0 - f,
            s0 + s,
            1e-8,
        );
    }
}
