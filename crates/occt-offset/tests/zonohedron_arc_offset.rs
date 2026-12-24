//! A zonohedron grown by a ball (Arc join). Its corner patches include small spherical triangles
//! whose own centre direction lies outside the triangle, and vertices where six faces meet: the
//! patch's arcs must still run counterclockwise round each vertex seen from outside.

use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_geom::{Plane, Surface};
use occt_gp::{Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::api::MakeOffsetShape;
use occt_offset::{JoinType, OffsetMode};
use occt_topo::brep::tool as bt;
use occt_topo::{Explorer, Face, Shape, ShapeEnum};

fn polygon(pts: &[Pnt], n: Vec3) -> Face {
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let e = MakeEdge::from_points(&pts[i], &pts[(i + 1) % pts.len()]).unwrap();
        mw.add_edge(e.edge().unwrap()).unwrap();
    }
    let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(
        pts[0],
        Dir::from_vec(n).unwrap(),
    )));
    MakeFace::surface_wire(&pl, mw.wire().unwrap(), true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
}

/// The zonohedron of the segments `[-g/2, g/2]`, no three generators coplanar.
fn zonohedron(gens: &[Vec3]) -> Shape {
    let mut sw = occt_sewing::Sewing::new(1e-6, true, true, false, false);
    for i in 0..gens.len() {
        for j in (i + 1)..gens.len() {
            let mut n = gens[i].crossed(&gens[j]);
            n.normalize().unwrap();
            for sign in [1.0, -1.0] {
                let ns = n.multiplied(sign);
                let mut c = Vec3::new(0.0, 0.0, 0.0);
                for (k, g) in gens.iter().enumerate() {
                    if k != i && k != j {
                        c = c.added(&g.multiplied(0.5 * ns.dot(g).signum()));
                    }
                }
                let (a, b) = (gens[i].multiplied(0.5), gens[j].multiplied(0.5 * sign));
                let at = |p: Vec3| Pnt::new(p.x(), p.y(), p.z());
                let pts = [
                    at(c.added(&a).added(&b)),
                    at(c.subtracted(&a).added(&b)),
                    at(c.subtracted(&a).subtracted(&b)),
                    at(c.added(&a).subtracted(&b)),
                ];
                sw.add(polygon(&pts, ns).as_shape()).unwrap();
            }
        }
    }
    sw.perform().unwrap();
    let sh = Explorer::find(sw.sewed_shape(), ShapeEnum::Shell)
        .current()
        .clone();
    let bb = occt_topo::Builder;
    let solid = bb.make_solid();
    bb.add(solid.as_shape(), &sh).unwrap();
    solid.into_shape()
}

#[test]
fn zonohedron_grown_by_a_ball_has_every_corner_patch_right_side_out() {
    // Two skew boxes' edges (half-extents 4, 3, 2 on the axes; 2.5, 1.5, 1 along the rows of the
    // rotation [[1, 8, -4], [8, 1, 4], [4, -4, -7]] / 9): the Minkowski sum of the two boxes.
    let rows = [
        (1.0, 8.0, -4.0, 2.5),
        (8.0, 1.0, 4.0, 1.5),
        (4.0, -4.0, -7.0, 1.0),
    ];
    let mut gens = vec![
        Vec3::new(8.0, 0.0, 0.0),
        Vec3::new(0.0, 6.0, 0.0),
        Vec3::new(0.0, 0.0, 4.0),
    ];
    for (x, y, z, h) in rows {
        gens.push(Vec3::new(x, y, z).multiplied(2.0 * h / 9.0));
    }
    let core = zonohedron(&gens);
    let v0 = brep_gprop::volume_properties(&core, false, false)
        .unwrap()
        .mass();
    assert!((v0 - 9278.0 / 9.0).abs() < 1e-9 * v0, "core volume {v0}");

    let mut mo = MakeOffsetShape::new();
    mo.perform_by_join(
        &core,
        1.5,
        1e-7,
        OffsetMode::Skin,
        true,
        false,
        JoinType::Arc,
        false,
    );
    assert!(mo.is_done(), "the zonohedron was not grown");
    let grown = mo.shape();

    let mut spheres = 0;
    let mut exp = Explorer::find(grown, ShapeEnum::Face);
    while exp.more() {
        let f = Face::try_from(exp.current().clone()).unwrap();
        if matches!(bt::surface(&f).0.as_deref(), Some(Surface::Sphere(_))) {
            spheres += 1;
            let a = brep_gprop::surface_properties(f.as_shape(), false)
                .unwrap()
                .mass();
            assert!(a > 0.0, "corner patch {spheres} has area {a}");
        }
        exp.next();
    }
    assert_eq!(spheres, 32);

    // brep-bench offset/rounded-boxes-in-translation: 9278/9 + 3A0/2 + 135π/2 and A0 + 93π.
    let a0 = 270.0
        + 64.0 * 2f64.sqrt() / 9.0
        + 12.0 * 17f64.sqrt()
        + 40.0 * 65f64.sqrt() / 3.0
        + 464.0 * 5f64.sqrt() / 9.0;
    let pi = std::f64::consts::PI;
    let (ev, ea) = (9278.0 / 9.0 + 1.5 * a0 + 67.5 * pi, a0 + 93.0 * pi);
    let v = brep_gprop::volume_properties(grown, false, false)
        .unwrap()
        .mass();
    let a = brep_gprop::surface_properties(grown, false).unwrap().mass();
    assert!((v - ev).abs() < 1e-9 * ev, "volume {v} against {ev}");
    assert!((a - ea).abs() < 1e-9 * ea, "area {a} against {ea}");
}
