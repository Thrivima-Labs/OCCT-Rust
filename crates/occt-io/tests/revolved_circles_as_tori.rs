//! A circle turned about an axis in its plane is written as the torus it is: `TOROIDAL_SURFACE`
//! where its tube misses the axis, `DEGENERATE_TOROIDAL_SURFACE` where it reaches it, with the
//! part the face lies on (the lemon inside a spindle torus, the apple outside it) and the face's
//! sense taken against the torus's own normal, which on the inner part points toward the tube's
//! centre. Each solid is read back to its volume and area, and not inside out.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_geom::{Circle, Curve, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_io::step_read::read_step;
use occt_io::step_write::write_step;
use occt_prim::revol::MakeRevol;
use occt_topo::Shape;

/// The solid turned about z from the section between the circle of radius `r` about
/// (`centre`, 0, 0) in the xz plane and the axis, on the circle's arc from `a0` to `a1` (radians
/// about its centre, from +x) closed by the chord along the axis; or, with no arc, the whole
/// circle (a ring torus).
fn turned(centre: f64, r: f64, arc: Option<(f64, f64)>) -> Shape {
    let frame = Ax2::new(
        Pnt::new(centre, 0.0, 0.0),
        Dir::new(0.0, -1.0, 0.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let circ = Arc::new(Curve::Circle(Circle::new(frame, r).unwrap()));
    let wire = match arc {
        Some((a0, a1)) => {
            let at = |a: f64| Pnt::new(centre + r * a.cos(), 0.0, r * a.sin());
            let (p0, p1) = (at(a0), at(a1));
            let e_arc = MakeEdge::curve_points_params(&circ, &p0, &p1, a0, a1)
                .unwrap()
                .edge()
                .unwrap()
                .clone();
            let e_chord = MakeEdge::from_points(&p1, &p0)
                .unwrap()
                .edge()
                .unwrap()
                .clone();
            MakeWire::from_edges(&[e_arc, e_chord])
                .unwrap()
                .wire()
                .unwrap()
                .clone()
        }
        None => {
            let e = MakeEdge::curve_params(&circ, 0.0, 2.0 * PI)
                .unwrap()
                .edge()
                .unwrap()
                .clone();
            MakeWire::from_edges(&[e]).unwrap().wire().unwrap().clone()
        }
    };
    let plane = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&frame))));
    let section = MakeFace::surface_wire(&plane, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    MakeRevol::new(section.as_shape(), &axis, 2.0 * PI, true)
        .unwrap()
        .shape()
        .clone()
}

fn vol_area(s: &Shape) -> (f64, f64) {
    let v = brep_gprop::volume_properties(s, false, false)
        .unwrap()
        .mass();
    let a = brep_gprop::surface_properties(s, false).unwrap().mass();
    (v, a)
}

fn round_trip(label: &str, s: &Shape, entity: &str) {
    let (v, a) = vol_area(s);
    assert!(v > 0.0, "{label}: built inside out");
    let text = write_step(s, label).unwrap();
    assert!(text.contains(entity), "{label}: no {entity} written");
    assert!(
        !text.contains("SURFACE_OF_REVOLUTION"),
        "{label}: a torus written as a surface of revolution"
    );
    let back = read_step(text.as_bytes()).unwrap();
    let (rv, ra) = vol_area(&back.solids[0]);
    assert!(
        (rv / v - 1.0).abs() < 1e-9,
        "{label}: volume read back {rv} against {v}"
    );
    assert!(
        (ra / a - 1.0).abs() < 1e-9,
        "{label}: area read back {ra} against {a}"
    );
}

#[test]
fn lemon_is_the_inner_part_of_a_spindle_torus() {
    // the circle of radius 5 about (-3, 0, 0): its arc on the axis's +x side, from tip to tip
    let alpha = 4f64.atan2(3.0);
    round_trip(
        "lemon",
        &turned(-3.0, 5.0, Some((-alpha, alpha))),
        "DEGENERATE_TOROIDAL_SURFACE(",
    );
    let text = write_step(&turned(-3.0, 5.0, Some((-alpha, alpha))), "lemon").unwrap();
    assert!(text.contains(",.F.);"), "lemon: not the inner part");
}

#[test]
fn apple_is_the_outer_part_of_a_spindle_torus() {
    // the circle of radius 5 about (3, 0, 0): its arc away from the axis, from tip to tip
    let a = 4f64.atan2(-3.0);
    round_trip(
        "apple",
        &turned(3.0, 5.0, Some((-a, a))),
        "DEGENERATE_TOROIDAL_SURFACE(",
    );
    let text = write_step(&turned(3.0, 5.0, Some((-a, a))), "apple").unwrap();
    assert!(text.contains(",.T.);"), "apple: not the outer part");
}

#[test]
fn ring_torus_stays_a_torus() {
    round_trip("ring", &turned(6.0, 2.0, None), "TOROIDAL_SURFACE(");
}

/// Read back, a degenerate torus is a whole Geom torus: written again, the part the face lies on
/// and its sense come from the face, so two trips keep it.
#[test]
fn spindle_parts_survive_two_trips() {
    let a_lemon = 4f64.atan2(3.0);
    let a_apple = 4f64.atan2(-3.0);
    for (label, s, flag) in [
        (
            "lemon",
            turned(-3.0, 5.0, Some((-a_lemon, a_lemon))),
            ",.F.);",
        ),
        (
            "apple",
            turned(3.0, 5.0, Some((-a_apple, a_apple))),
            ",.T.);",
        ),
    ] {
        let (v, a) = vol_area(&s);
        let once = read_step(write_step(&s, label).unwrap().as_bytes()).unwrap();
        let text = write_step(&once.solids[0], label).unwrap();
        assert!(
            text.contains("DEGENERATE_TOROIDAL_SURFACE(") && text.contains(flag),
            "{label}: second trip's torus"
        );
        let twice = read_step(text.as_bytes()).unwrap();
        let (rv, ra) = vol_area(&twice.solids[0]);
        assert!(
            (rv / v - 1.0).abs() < 1e-9,
            "{label}: volume after two trips {rv} against {v}"
        );
        assert!(
            (ra / a - 1.0).abs() < 1e-9,
            "{label}: area after two trips {ra} against {a}"
        );
    }
}
