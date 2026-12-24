//! The general offset engine (`occt_offset::engine::OffsetEngine`, the classic path of
//! `BRepOffset_MakeOffset` with the arc join) against OCCT 8.0.2 run on the same inputs
//! (`BRepOffset_MakeOffset(S, Offset, 1e-7, Skin, Inter, false, GeomAbs_Arc, Thickening)`):
//! volume, area, faces/edges/vertices, validity.
#![allow(clippy::excessive_precision)]

use occt_brepbuilder::MakePolygon;
use occt_check::Analyzer;
use occt_gp::{Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::engine::OffsetEngine;
use occt_offset::JoinType;
use occt_prim::prism::MakePrism;
use occt_topo::{Explorer, Shape, ShapeEnum};

fn count(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = occt_topo::top_tools::IndexedMapOfShape::new();
    occt_topo::top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

/// The polyline (10,0,0) → (0,0,0) → (10 cos a, 0, 10 sin a) pushed 8 along y: two flat faces
/// meeting at the crease x = z = 0.
fn bracket(angle_deg: f64) -> Shape {
    let a = angle_deg.to_radians();
    let w = MakePolygon::from_points(
        &[
            Pnt::new(10.0, 0.0, 0.0),
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(10.0 * a.cos(), 0.0, 10.0 * a.sin()),
        ],
        false,
    )
    .unwrap()
    .wire()
    .unwrap()
    .clone();
    MakePrism::new(w.as_shape(), &Vec3::new(0.0, 8.0, 0.0), false, true)
        .unwrap()
        .shape
        .clone()
}

fn check(label: &str, s: &Shape, volume: f64, area: f64, fev: (usize, usize, usize)) {
    assert_eq!(s.shape_type(), ShapeEnum::Solid, "{label}: a solid");
    let v = brep_gprop::volume_properties_eps(s, 1e-12, false, false)
        .unwrap()
        .0
        .mass();
    let a = brep_gprop::surface_properties_eps(s, 1e-12, false)
        .unwrap()
        .0
        .mass();
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{label}: volume {v}, OCCT {volume}"
    );
    assert!(
        (a - area).abs() <= 1e-9 * area,
        "{label}: area {a}, OCCT {area}"
    );
    let got = (
        count(s, ShapeEnum::Face),
        count(s, ShapeEnum::Edge),
        count(s, ShapeEnum::Vertex),
    );
    assert_eq!(got, fev, "{label}: faces/edges/vertices");
    assert!(
        Analyzer::new(s, true).unwrap().is_valid(s).unwrap(),
        "{label}: not valid"
    );
}

#[test]
fn bracket_thickened_outside_its_crease_rounded() {
    // OCCT 8.0.2: valid solid, 166.28318530717962, 390.137_166_941_154_1, 13/25/14
    let mut eng = OffsetEngine::new(&bracket(90.0), -1.0, 1e-7, false, JoinType::Arc, true);
    let s = eng.perform().unwrap();
    check(
        "angle-bracket-rounded",
        &s,
        166.28318530717962,
        390.137_166_941_154_1,
        (13, 25, 14),
    );
}

#[test]
fn bracket_thickened_inside_its_crease() {
    // OCCT 8.0.2: valid solid, 151.99999999999997, 358, 10/20/12
    let mut eng = OffsetEngine::new(&bracket(90.0), 1.0, 1e-7, false, JoinType::Arc, true);
    let s = eng.perform().unwrap();
    check("angle-bracket-inward", &s, 152.0, 358.0, (10, 20, 12));
}

/// A solid of revolution about z from a closed (r, z) profile of segments and arcs
/// `(r0, z0, r1, z1, None)` or `(cr, cz, radius, a0_deg, Some(a1_deg))`.
fn revolved(profile: &[(f64, f64, f64, f64, Option<f64>)]) -> Shape {
    use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
    use occt_geom::{Circle, Curve, Plane, Surface};
    use occt_gp::{Ax1, Ax2, Ax3, Dir};
    use std::sync::Arc;
    let ny = Dir::new(0.0, -1.0, 0.0).unwrap();
    let edges: Vec<occt_topo::Edge> = profile
        .iter()
        .map(|&(a, b, c, d, e)| match e {
            None => MakeEdge::from_points(&Pnt::new(a, 0.0, b), &Pnt::new(c, 0.0, d))
                .unwrap()
                .edge()
                .unwrap()
                .clone(),
            Some(a1) => {
                let ax = Ax2::new(Pnt::new(a, 0.0, b), ny, Dir::DX).unwrap();
                let circ = Arc::new(Curve::Circle(Circle::new(ax, c).unwrap()));
                MakeEdge::curve_params(&circ, d.to_radians(), a1.to_radians())
                    .unwrap()
                    .edge()
                    .unwrap()
                    .clone()
            }
        })
        .collect();
    let w = MakeWire::from_edges(&edges)
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let pl = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(
        &Ax2::new(Pnt::new(0.0, 0.0, 0.0), ny, Dir::DX).unwrap(),
    ))));
    let f = MakeFace::surface_wire(&pl, &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let mut s = occt_prim::revol::MakeRevol::new(
        f.as_shape(),
        &Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ),
        std::f64::consts::TAU,
        true,
    )
    .unwrap()
    .shape
    .clone();
    if brep_gprop::volume_properties_eps(&s, 1e-9, false, false)
        .unwrap()
        .0
        .mass()
        < 0.0
    {
        s = s.reversed();
    }
    let ex = Explorer::find(&s, ShapeEnum::Solid);
    ex.current().clone()
}

fn filleted_post() -> Shape {
    revolved(&[
        (0.0, -4.0, 8.0, -4.0, None),
        (8.0, -4.0, 8.0, 0.0, None),
        (8.0, 0.0, 5.0, 0.0, None),
        (5.0, 2.0, 2.0, 180.0, Some(270.0)),
        (3.0, 2.0, 3.0, 8.0, None),
        (3.0, 8.0, 0.0, 8.0, None),
        (0.0, 8.0, 0.0, -4.0, None),
    ])
}

fn filleted_blind_bore() -> Shape {
    revolved(&[
        (0.0, 0.0, 10.0, 0.0, None),
        (10.0, 0.0, 10.0, 8.0, None),
        (10.0, 8.0, 5.0, 8.0, None),
        (5.0, 8.0, 5.0, 4.0, None),
        (3.0, 4.0, 2.0, 270.0, Some(360.0)),
        (3.0, 2.0, 0.0, 2.0, None),
        (0.0, 2.0, 0.0, 0.0, None),
    ])
}

fn rounded_puck() -> Shape {
    revolved(&[
        (0.0, 0.0, 4.0, 0.0, None),
        (4.0, 2.0, 2.0, 270.0, Some(360.0)),
        (6.0, 2.0, 6.0, 8.0, None),
        (4.0, 8.0, 2.0, 0.0, Some(90.0)),
        (4.0, 10.0, 0.0, 10.0, None),
        (0.0, 10.0, 0.0, 0.0, None),
    ])
}

#[test]
fn inputs_match_occt() {
    // OCCT 8.0.2 builds them by fillets: 6/8/5 1049.0324721005777, 6/8/5 2066.5934025225574,
    // 5/7/4 1071.0699350608629
    for (label, s, v, fev) in [
        (
            "filleted-post",
            filleted_post(),
            1049.0324721005777,
            (6, 8, 5),
        ),
        (
            "filleted-blind-bore",
            filleted_blind_bore(),
            2066.5934025225574,
            (6, 8, 5),
        ),
        (
            "rounded-puck",
            rounded_puck(),
            1071.0699350608629,
            (5, 7, 4),
        ),
    ] {
        let vol = brep_gprop::volume_properties_eps(&s, 1e-12, false, false)
            .unwrap()
            .0
            .mass();
        assert!(
            (vol - v).abs() <= 1e-9 * v,
            "{label}: volume {vol}, OCCT {v}"
        );
        let got = (
            count(&s, ShapeEnum::Face),
            count(&s, ShapeEnum::Edge),
            count(&s, ShapeEnum::Vertex),
        );
        assert_eq!(got, fev, "{label}");
    }
}

#[test]
fn filleted_post_grown_past_its_fillet_complete_mode() {
    // OCCT 8.0.2 (Intersection = true): valid solid, 4390.7092821960159, 1514.4700248998006, 8/12/7
    let mut eng = OffsetEngine::new(&filleted_post(), 3.0, 1e-7, true, JoinType::Arc, false);
    let s = eng.perform().unwrap();
    check(
        "filleted-post",
        &s,
        4390.7092821960159,
        1514.4700248998006,
        (8, 12, 7),
    );
}

#[test]
fn filleted_blind_bore_grown_past_its_fillet_complete_mode() {
    // OCCT 8.0.2 (Intersection = true): valid solid, 7025.9494618321305, 2050.264466628646, 8/12/7
    let mut eng = OffsetEngine::new(
        &filleted_blind_bore(),
        3.0,
        1e-7,
        true,
        JoinType::Arc,
        false,
    );
    let s = eng.perform().unwrap();
    check(
        "filleted-blind-bore",
        &s,
        7025.9494618321305,
        2050.264466628646,
        (8, 12, 7),
    );
}

#[test]
fn rounded_puck_shrunk_past_its_rounds_complete_mode() {
    // OCCT 8.0.2 (Intersection = true): valid solid, 113.09733552923255, 131.94689145077132, 3/3/2
    let mut eng = OffsetEngine::new(&rounded_puck(), -3.0, 1e-7, true, JoinType::Arc, false);
    let s = eng.perform().unwrap();
    check(
        "rounded-puck",
        &s,
        113.09733552923255,
        131.94689145077132,
        (3, 3, 2),
    );
}

#[test]
fn rounded_puck_shrunk_by_exactly_its_rounds_is_not_done() {
    // OCCT 8.0.2: MakeOffset not done (every shell open: the rounds shrink onto circles)
    let r = OffsetEngine::new(&rounded_puck(), -2.0, 1e-7, true, JoinType::Arc, false).perform();
    assert!(matches!(r, Err(occt_offset::Error::NotDone(_))), "{r:?}");
}

#[test]
fn make_offset_thickens_through_the_engine() {
    // BRepOffset_MakeOffset(Skin, Inter = false, Arc, Thickening): the analytic builders decline a
    // creased sheet, and MakeOffset goes to the general engine (OCCT 8.0.2's numbers as above)
    for (d, volume, area, fev) in [
        (
            -1.0,
            166.28318530717962,
            390.137_166_941_154_1,
            (13, 25, 14),
        ),
        (1.0, 152.0, 358.0, (10, 20, 12)),
    ] {
        let mut m = occt_offset::MakeOffset::new();
        m.initialize(
            &bracket(90.0),
            d,
            1e-7,
            occt_offset::OffsetMode::Skin,
            false,
            false,
            JoinType::Arc,
            true,
            false,
        );
        m.make_offset_shape();
        assert!(m.is_done(), "thickening by {d}");
        check("MakeOffset thickening", m.shape(), volume, area, fev);
    }
}

/// A cone on z, base radius 6 at z = 0, apex at z = 12, its tip rounded by a ball of radius 1
/// tangent to the side.
fn ball_tipped_cone() -> Shape {
    let r5 = 5f64.sqrt();
    let (zc, rt, zt) = (12.0 - r5, 2.0 / r5, 12.0 - 4.0 / r5);
    let a_t = (zt - zc).atan2(rt).to_degrees();
    revolved(&[
        (0.0, 0.0, 6.0, 0.0, None),
        (6.0, 0.0, rt, zt, None),
        (0.0, zc, 1.0, a_t, Some(90.0)),
        (0.0, 13.0 - r5, 0.0, 0.0, None),
    ])
}

#[test]
fn ball_tipped_cone_shrunk_past_its_tip() {
    // Deliberate departure: OCCT 8.0.2 returns an open two-face shell (42.04307814837189 for
    // d = 2, the moved cone kept past its apex on the other nappe). The cone is cut at its apex:
    // the plain cone of height h = 12 - d·√5 - d and base radius h/2, πh³/12 and πh²(1 + √5)/4.
    let r5 = 5f64.sqrt();
    for d in [1.5, 2.0] {
        let h: f64 = 12.0 - d * r5 - d;
        let s = OffsetEngine::new(&ball_tipped_cone(), -d, 1e-7, true, JoinType::Arc, false)
            .perform()
            .unwrap();
        let pi = std::f64::consts::PI;
        check(
            "ball-tipped cone shrunk",
            &s,
            pi * h.powi(3) / 12.0,
            pi * h * h * (1.0 + r5) / 4.0,
            (2, 3, 2),
        );
    }
}

#[test]
fn ball_tipped_cone_hollowed_past_its_tip() {
    // MakeThickSolid's closed hollow (the solid less its inner parallel body) through MakeOffset,
    // which goes to the engine: V₀ − πh³/12, h = 10.5 − 1.5√5
    let r5 = 5f64.sqrt();
    let pi = std::f64::consts::PI;
    let v0 = pi / 3.0 * (12.0 - 4.0 / r5) * (36.0 + 12.0 / r5 + 0.8)
        + pi / 3.0 * (1.0 - 1.0 / r5).powi(2) * (2.0 + 1.0 / r5);
    let h: f64 = 10.5 - 1.5 * r5;
    let mut m = occt_offset::MakeThickSolid::new();
    m.make_closed_hollow_by_join(&ball_tipped_cone(), -1.5, 1e-7, true, false, JoinType::Arc);
    assert!(m.is_done());
    let v = brep_gprop::volume_properties_eps(m.shape(), 1e-12, false, false)
        .unwrap()
        .0
        .mass();
    let want = v0 - pi * h.powi(3) / 12.0;
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, exact {want}");
}

#[test]
fn ball_tipped_cone_from_primitives_shrunk_past_its_tip() {
    // the same solid fused from a frustum and a ball: the circle of tangency in four arcs and the
    // ball's pole a degenerated edge; the arcs shrink to the apex as one degenerated edge
    use occt_gp::{Ax2, Dir};
    use occt_prim::api::MakeOneAxis;
    let r5 = 5f64.sqrt();
    let ax = Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap();
    let frustum = MakeOneAxis::cone_axes(ax, 6.0, 2.0 / r5, 12.0 - 4.0 / r5)
        .unwrap()
        .solid()
        .unwrap()
        .into_shape();
    let tip = MakeOneAxis::sphere_center(Pnt::new(0.0, 0.0, 12.0 - r5), 1.0)
        .solid()
        .unwrap()
        .into_shape();
    let mut fuse = occt_bop::Fuse::new(frustum, tip);
    fuse.build();
    let solid = Explorer::find(fuse.shape(), ShapeEnum::Solid)
        .current()
        .clone();
    let h: f64 = 10.0 - 2.0 * r5;
    let pi = std::f64::consts::PI;
    let s = OffsetEngine::new(&solid, -2.0, 1e-7, true, JoinType::Arc, false)
        .perform()
        .unwrap();
    check(
        "fused ball-tipped cone shrunk by 2",
        &s,
        pi * h.powi(3) / 12.0,
        pi * h * h * (1.0 + r5) / 4.0,
        (2, 3, 2),
    );
}
