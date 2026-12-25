//! MakeChamfer::add_variable: chamfers whose distances vary linearly along their edge, built with
//! straight sections, checked against their exact volumes.

use std::f64::consts::PI;

use occt_check::Analyzer;
use occt_fillet::MakeChamfer;
use occt_geom::Surface;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{Edge, Face, IndexedMapOfShape, Shape, ShapeEnum};

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .unwrap()
        .mass()
}

fn edges(s: &Shape) -> Vec<Edge> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_edge(map.find_key(i)).ok())
        .filter(|e| !brep_tool::degenerated(e))
        .collect()
}

fn faces_of(s: &Shape, e: &Edge) -> Vec<Face> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_face(map.find_key(i)).ok())
        .filter(|f| {
            edges(f.as_shape())
                .iter()
                .any(|x| x.as_shape().is_same(e.as_shape()))
        })
        .collect()
}

fn first_point(e: &Edge) -> Pnt {
    brep_tool::pnt(&top_exp::vertices(e, false).0)
}

fn mid(e: &Edge) -> Pnt {
    let (a, b) = top_exp::vertices(e, false);
    let (pa, pb) = (brep_tool::pnt(&a), brep_tool::pnt(&b));
    Pnt::new(
        0.5 * (pa.x() + pb.x()),
        0.5 * (pa.y() + pb.y()),
        0.5 * (pa.z() + pb.z()),
    )
}

fn chamfered(s: &Shape, on_f: (f64, f64), on_other: (f64, f64), e: &Edge, f: &Face) -> Shape {
    let mut mk = MakeChamfer::new(s.clone());
    mk.add_variable(on_f, on_other, e, f);
    mk.build();
    assert!(mk.is_done(), "chamfer failed: {:?}", mk.last_error());
    let out = mk.shape().unwrap().clone();
    // Free-form pcurves' self-intersection is not checked yet (occt-check answers NotImplemented);
    // everything else is, with geometric controls off.
    let valid = match Analyzer::new(&out, true) {
        Ok(a) => a.is_valid(&out).unwrap(),
        Err(occt_check::Error::NotImplemented(_)) => {
            Analyzer::new(&out, false).unwrap().is_valid(&out).unwrap()
        }
        Err(e) => panic!("{e}"),
    };
    assert!(valid, "invalid result");
    out
}

#[test]
fn straight_edge_between_planes() {
    // The cube's edge x = y = 10: 1 + z/5 on x = 10, a constant 2 on y = 10. Each horizontal
    // section cuts a right triangle of legs d₁ and 2, so 1000 − ∫(1 + z/5) dz = 980.
    let cube = MakeBox::new(10.0, 10.0, 10.0).solid().unwrap().into_shape();
    let edge = edges(&cube)
        .into_iter()
        .find(|e| {
            let m = mid(e);
            (m.x() - 10.0).abs() < 1e-9 && (m.y() - 10.0).abs() < 1e-9
        })
        .unwrap();
    let face_x = faces_of(&cube, &edge)
        .into_iter()
        .find(|f| {
            edges(f.as_shape())
                .iter()
                .all(|e| (mid(e).x() - 10.0).abs() < 1e-9)
        })
        .unwrap();
    let on_x = if first_point(&edge).z() < 5.0 {
        (1.0, 3.0)
    } else {
        (3.0, 1.0)
    };
    let s = chamfered(&cube, on_x, (2.0, 2.0), &edge, &face_x);
    assert!((volume(&s) - 980.0).abs() < 1e-9, "volume {}", volume(&s));
}

#[test]
fn open_circular_edge_between_plane_and_cylinder() {
    // A half cylinder (radius 5, height 6, x ≥ 0), its top's half circle chamfered by d on both
    // faces, d growing linearly with the angle from 1 to 2. Each half-plane section loses a right
    // triangle of legs d at the rim: V = 75π − ∫(5d²/2 − d³/6) dφ = 75π − 35π/6 + 5π/8.
    let frame = Ax2::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::DZ,
        Dir::new(0.0, -1.0, 0.0).unwrap(),
    )
    .unwrap();
    let half = MakeOneAxis::cylinder_axes_angle(frame, 5.0, 6.0, PI)
        .unwrap()
        .solid()
        .unwrap()
        .into_shape();
    let rim = edges(&half)
        .into_iter()
        .find(|e| {
            let (c, _, f, l) = brep_tool::curve(e);
            c.is_some_and(|c| {
                use occt_geom::GeomCurve;
                let q = c.value(0.5 * (f + l)).unwrap();
                (q.z() - 6.0).abs() < 1e-9 && (q.x().hypot(q.y()) - 5.0).abs() < 1e-9
            })
        })
        .unwrap();
    let top = faces_of(&half, &rim)
        .into_iter()
        .find(|f| matches!(brep_tool::surface(f).0.as_deref(), Some(Surface::Plane(_))))
        .unwrap();
    let law = if first_point(&rim).y() < 0.0 {
        (1.0, 2.0)
    } else {
        (2.0, 1.0)
    };
    let s = chamfered(&half, law, law, &rim, &top);
    let exact = 75.0 * PI - 35.0 * PI / 6.0 + 5.0 * PI / 8.0;
    let rel = (volume(&s) - exact).abs() / exact;
    assert!(
        rel < 1e-7,
        "volume {} against {exact} (rel {rel:e})",
        volume(&s)
    );
}

#[test]
fn other_edges_are_refused() {
    // A full circle between a plane and a cylinder has no start and end for the law to run between.
    let cyl = MakeOneAxis::cylinder(5.0, 6.0)
        .solid()
        .unwrap()
        .into_shape();
    let rim = edges(&cyl)
        .into_iter()
        .find(|e| first_point(e).z() > 3.0 && !brep_tool::degenerated(e) && mid(e).x() > 4.0)
        .unwrap();
    let top = faces_of(&cyl, &rim)
        .into_iter()
        .find(|f| matches!(brep_tool::surface(f).0.as_deref(), Some(Surface::Plane(_))))
        .unwrap();
    let mut mk = MakeChamfer::new(cyl);
    mk.add_variable((1.0, 2.0), (1.0, 2.0), &rim, &top);
    mk.build();
    assert!(!mk.is_done());
}

#[test]
fn every_edge_of_a_swept_block() {
    // A 40 × 20 rectangle swept 10 up: the prism's side faces list their two laterals, then the
    // caps' edges, not in chain order. Each straight edge chamfered 1 → 3 on one face and 2 → 1
    // on the other loses L/2 · (a₀b₀ + (a₀Δb + b₀Δa)/2 + ΔaΔb/3) = L · 17/12 whichever way round.
    use occt_brepbuilder::{make_face, MakeFace, MakePolygon};
    use occt_gp::{Pln, Vec3};
    let pts =
        [(0.0, 0.0), (40.0, 0.0), (40.0, 20.0), (0.0, 20.0)].map(|(x, y)| Pnt::new(x, y, 0.0));
    let poly = MakePolygon::from_points(&pts, true).unwrap();
    let face = MakeFace::surface_wire(
        &make_face::plane(&Pln::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ)),
        poly.wire().unwrap(),
        true,
    )
    .unwrap()
    .face_result()
    .unwrap()
    .clone();
    let block =
        occt_prim::prism::MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, 10.0), false, true)
            .unwrap()
            .shape;
    assert!((volume(&block) - 8000.0).abs() < 1e-9);
    for e in edges(&block) {
        let (a, b) = top_exp::vertices(&e, false);
        let len = brep_tool::pnt(&a).distance(&brep_tool::pnt(&b));
        let f = faces_of(&block, &e).remove(0);
        let s = chamfered(&block, (1.0, 3.0), (2.0, 1.0), &e, &f);
        let want = 8000.0 - len * 17.0 / 12.0;
        assert!(
            (volume(&s) - want).abs() < 1e-9 * 8000.0,
            "edge of length {len}: {} vs {want}",
            volume(&s)
        );
    }
}
