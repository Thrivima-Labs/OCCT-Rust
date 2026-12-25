// Concave root rounds meeting at a corner whose third edge stays sharp (OCCT's
// ChFi3d_Builder::PerformTwoCornerbyInter): a block or a hexagonal boss on a plate, its root
// edges rounded 5. The rounds meet in the plane bisecting the corner (a mitre), each trimmed by
// the other.
//
// Goldens: OCCT 8.0.2, BRepFilletAPI_MakeFillet on the same solids built with BRepPrimAPI and
// BRepAlgoAPI_Fuse (/data/occt-bench/a2-scratch/oct3/two.cpp).

use occt_bop::Fuse;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_fillet::MakeFillet;
use std::sync::Arc;

use occt_geom::{GeomCurve, HSurface, Plane, Surface};
use occt_gp::{Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeBox;
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::edge as to_edge;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum};

fn plate() -> Shape {
    MakeBox::from_corners(
        &Pnt::new(-100.0, -100.0, -10.0),
        &Pnt::new(100.0, 100.0, 0.0),
    )
    .solid()
    .unwrap()
    .into_shape()
}

fn block() -> Shape {
    let b = MakeBox::from_corners(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(50.0, 50.0, 30.0))
        .solid()
        .unwrap()
        .into_shape();
    Fuse::new(plate(), b).shape().clone()
}

fn hex_boss() -> Shape {
    let rh = 50.0 / (std::f64::consts::PI / 6.0).cos();
    let pts: Vec<Pnt> = (0..6)
        .map(|k| {
            let a = std::f64::consts::FRAC_PI_2 + k as f64 * std::f64::consts::PI / 3.0;
            Pnt::new(rh * a.cos(), rh * a.sin(), 0.0)
        })
        .collect();
    let edges: Vec<Edge> = (0..6)
        .map(|k| {
            MakeEdge::from_points(&pts[k], &pts[(k + 1) % 6])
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
    let pl: HSurface = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(),
    )));
    let face = MakeFace::surface_wire(&pl, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let hex = MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, 50.0), true, true)
        .unwrap()
        .shape
        .clone();
    Fuse::new(plate(), hex).shape().clone()
}

fn rounded(part: Shape, pick: impl Fn(&Pnt) -> bool, n: usize) -> Shape {
    let mut edges: Vec<Edge> = Vec::new();
    let mut ex = Explorer::find(&part, ShapeEnum::Edge);
    while ex.more() {
        let e = to_edge(ex.current()).unwrap();
        ex.next();
        let (Some(cv), f, l) = brep_tool::curve_transformed(&e).unwrap() else {
            continue;
        };
        let m = cv.value(0.5 * (f + l)).unwrap();
        if pick(&m) && !edges.iter().any(|o| o.as_shape().is_same(e.as_shape())) {
            edges.push(e);
        }
    }
    assert_eq!(edges.len(), n);
    let mut f = MakeFillet::new(part);
    for e in &edges {
        f.add_radius(5.0, e);
    }
    f.build();
    assert!(f.is_done(), "{:?}", f.last_error());
    f.shape().unwrap().clone()
}

fn check(label: &str, s: &Shape, volume: f64, area: f64) {
    let v = brep_gprop::volume_properties(s, false, false)
        .unwrap()
        .mass();
    let a = brep_gprop::surface_properties(s, false).unwrap().mass();
    eprintln!(
        "{label}: volume {v} ({:.3e}), area {a} ({:.3e})",
        v - volume,
        a - area
    );
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{label}: volume {v} against OCCT's {volume}"
    );
    assert!(
        (a - area).abs() <= 1e-9 * area,
        "{label}: area {a} against OCCT's {area}"
    );
}

#[test]
fn two_root_rounds_meet_at_a_sharp_corner() {
    let s = rounded(
        block(),
        |m| {
            m.z().abs() < 1e-7
                && ((m.y().abs() < 1e-7 && m.x() > 0.0 && m.x() < 50.0)
                    || (m.x().abs() < 1e-7 && m.y() > 0.0 && m.y() < 50.0))
        },
        2,
    );
    check("two", &s, 475548.4883839939, 93799.6680715673);
}

#[test]
fn four_root_rounds_round_a_block() {
    let s = rounded(
        block(),
        |m| {
            m.z().abs() < 1e-7
                && m.x() > -1e-7
                && m.x() < 50.0 + 1e-7
                && m.y() > -1e-7
                && m.y() < 50.0 + 1e-7
        },
        4,
    );
    check("four", &s, 476120.944352972, 93584.9555921538);
}

#[test]
fn hexagonal_boss_root_round() {
    let s = rounded(
        hex_boss(),
        |m| m.z().abs() < 1e-7 && m.x().hypot(m.y()) < 50.01,
        6,
    );
    check("hex", &s, 834912.7213915297, 104589.367790619);
}
