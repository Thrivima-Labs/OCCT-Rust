//! A disc turned about an upright line through its rim: the rim circle touches the turned rim at
//! the axis, on the meridian shared with the swept revolution face. In `PerformNewVertices`
//! (`occt-bopds/src/bopalgo/pave_filler_3.rs`), a new vertex lying on a pave block in a common
//! block must also be intersected with the sibling pave blocks of that common block; otherwise
//! the common block splits on one side only and comes apart, leaving the flat disc face with an
//! unsplit 2-edge rim and one of the swept revolution faces with a 4-edge wire doubling back along
//! the meridian (and a `SelfIntersectingWire` when the rim is nudged by 1e-8). OCCT 8.0.2 does
//! this too.

use occt_bop::{Fuse, SplitterApi};
use occt_brepbuilder::MakeFace;
use occt_brepbuilder2::modifier::Transform;
use occt_brepbuilder2::reshape::ReShape;
use occt_check::{Analyzer, Status};
use occt_classify::brep_class::FaceClassifier;
use occt_geom::{HSurface, Plane, Surface};
use occt_gp::{Ax1, Ax2, Dir, Pnt, Pnt2d, Trsf, Vec3, D};
use occt_gprop::face::GFace;
use occt_gprop::{surface_properties_eps, volume_properties_eps};
use occt_prim::api::MakeOneAxis;
use occt_prim::revol::MakeRevol;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::{Edge, Face, IndexedMapOfShape, Shape, ShapeEnum, State, Vertex, Wire};
use std::collections::HashMap;
use std::sync::Arc;

fn found(shape: &Shape, kind: ShapeEnum) -> Vec<Shape> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(shape, kind, &mut map);
    (1..=map.extent())
        .map(|i| map.find_key(i).clone())
        .collect()
}

fn found_faces(shape: &Shape) -> Vec<Face> {
    found(shape, ShapeEnum::Face)
        .into_iter()
        .map(Face::from_shape_unchecked)
        .collect()
}

fn volume(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-9, false, false)
        .unwrap()
        .0
        .mass()
}

fn area(s: &Shape) -> f64 {
    surface_properties_eps(s, 1e-9, false).unwrap().0.mass()
}

fn outward(solid: &Shape) -> Shape {
    if volume_properties_eps(solid, 1e-6, false, false)
        .unwrap()
        .0
        .mass()
        < 0.0
    {
        solid.reversed()
    } else {
        solid.clone()
    }
}

fn flattened(solid: &Shape, axis: Ax1) -> Shape {
    let d = *axis.direction();
    let dv = Vec3::from_dir(&d);
    let orig = *axis.location();
    let mut reshape = ReShape::new();
    let mut changed = false;

    for face in found_faces(solid) {
        let (Some(surf), _) = bt::surface(&face) else {
            continue;
        };
        if !matches!(*surf, Surface::Revolution(_)) {
            continue;
        }
        let Ok(gface) = GFace::with_face(&face, false) else {
            continue;
        };
        let (u0, u1, v0, v1) = gface.bounds();
        let Ok((p, n)) = gface.normal(0.5 * (u0 + u1), 0.5 * (v0 + v1)) else {
            continue;
        };
        let nm = n.magnitude();
        if nm <= 1e-15 || n.multiplied(1.0 / nm).crossed(&dv).magnitude() > 1e-9 {
            continue;
        }
        let level = Vec3::from_points(&orig, &p).dot(&dv);
        let mut flat_ok = true;
        let mut ex_v = Explorer::find(face.as_shape(), ShapeEnum::Vertex);
        while ex_v.more() {
            let v = Vertex::from_shape_unchecked(ex_v.current().clone());
            let vp = bt::pnt(&v);
            if (Vec3::from_points(&orig, &vp).dot(&dv) - level).abs() > 1e-9 {
                flat_ok = false;
                break;
            }
            ex_v.next();
        }
        if !flat_ok {
            continue;
        }
        let normal = if n.dot(&dv) > 0.0 { d } else { d.reversed() };
        let pl: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(p, normal)));
        let wires = found(face.as_shape(), ShapeEnum::Wire);
        let Some(first_w) = wires.first() else {
            continue;
        };
        let Ok(mut mf) = MakeFace::surface_wire(
            &pl,
            &Wire::from_shape_unchecked(first_w.clone()),
            true,
        ) else {
            continue;
        };
        for ws in wires.iter().skip(1) {
            let _ = mf.add(&Wire::from_shape_unchecked(ws.clone()));
        }
        if let Ok(flat) = mf.face_result() {
            reshape.replace(face.as_shape(), flat.as_shape());
            changed = true;
        }
    }

    if changed {
        reshape.apply(solid, ShapeEnum::Shape).unwrap()
    } else {
        solid.clone()
    }
}

fn turned_coin(radius: f64, cx: f64, thick: f64, turn_deg: f64, dx: f64, dz: f64) -> Shape {
    let centre = Pnt::new(cx + dx, 0.0, dz);
    let coin = MakeOneAxis::cylinder_axes(Ax2::from_pnt_d(centre, D::Y), radius, thick)
        .solid()
        .unwrap()
        .into_shape();
    let pl: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(
        centre,
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )));
    let cutter = MakeFace::surface_bounds(&pl, -100.0, 100.0, -100.0, 100.0, 1e-7)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
        .into_shape();

    let mut sp = SplitterApi::new();
    sp.set_arguments(found(&coin, ShapeEnum::Shell));
    sp.set_tools(vec![cutter]);
    sp.build();
    assert!(sp.is_done());

    let axis = Ax1::from_pnt_d(Pnt::new(dx, 0.0, dz), D::Z);
    let orig = *axis.location();
    let dvec = Vec3::from_dir(axis.direction());

    let mut leading = Vec::new();
    for face in found_faces(sp.shape()) {
        let gface = GFace::with_face(&face, false).unwrap();
        let (u0, u1, v0, v1) = gface.bounds();
        let mut clf = FaceClassifier::new();
        let mut leads = false;
        for i in 0..9 {
            for j in 0..9 {
                let u = u0 + (u1 - u0) * (i as f64 + 0.5) / 9.0;
                let v = v0 + (v1 - v0) * (j as f64 + 0.5) / 9.0;
                if clf
                    .perform(&face, &Pnt2d::new(u, v), 1e-9, false, 0.0)
                    .is_ok()
                    && clf.state() == State::In
                {
                    if let Ok((p, n)) = gface.normal(u, v) {
                        let w = dvec.crossed(&Vec3::from_points(&orig, &p));
                        let nm = n.magnitude();
                        let wm = w.magnitude();
                        if nm > 1e-15 && wm > 1e-15 && n.dot(&w) / (nm * wm) > 1e-9 {
                            leads = true;
                        }
                    }
                }
            }
        }
        if leads {
            leading.push(face);
        }
    }

    let spans = ((turn_deg.abs() / 180.0) - 1e-9).ceil().max(1.0) as usize;
    let step = turn_deg / spans as f64;
    let mut pieces = vec![coin];
    for k in 0..spans {
        for face in &leading {
            let mut tr = Trsf::new();
            tr.set_rotation(&axis, (k as f64 * step).to_radians());
            let mf = Transform::new(face.as_shape(), &tr, true)
                .unwrap()
                .shape()
                .unwrap()
                .clone();
            let rev = MakeRevol::new(&mf, &axis, step.to_radians(), true)
                .unwrap()
                .shape()
                .clone();
            pieces.push(outward(&flattened(&rev, axis)));
        }
    }

    let fuse = Fuse::new_multi(vec![pieces[0].clone()], pieces[1..].to_vec());
    assert!(fuse.is_done(), "Fuse failed on turned coin");
    fuse.shape().clone()
}

/// Check that every wire is closed in 3D, every non-degenerate edge is shared by exactly 2 faces,
/// no wire is self-intersecting, and the trailing disc face at `y = 0` shares the split rim edges
/// (3 edges total) with the two swept revolution faces meeting the axis (3 edges each).
fn assert_clean_coin_topology(s: &Shape, label: &str) {
    assert_eq!(found(s, ShapeEnum::Solid).len(), 1, "{label}: 1 solid");
    assert_eq!(found(s, ShapeEnum::Shell).len(), 1, "{label}: 1 shell");
    let faces = found(s, ShapeEnum::Face);
    assert_eq!(faces.len(), 10, "{label}: 10 faces");

    let all_edges = found(s, ShapeEnum::Edge);
    let mut edge_uses: HashMap<usize, usize> = HashMap::new();
    let mut y0_plane_edges = Vec::new();
    let mut rev_face_edges = Vec::new();

    for fs in &faces {
        let f = Face::from_shape_unchecked(fs.clone());
        let f_edges = found(fs, ShapeEnum::Edge);
        for es in &f_edges {
            if let Some(idx) = all_edges.iter().position(|e| e.is_same(es)) {
                *edge_uses.entry(idx).or_insert(0) += 1;
            }
        }
        if let (Some(surf), _) = bt::surface(&f) {
            match surf.as_ref() {
                Surface::Plane(pl) => {
                    let loc = pl.location();
                    let dir = pl.axis().direction();
                    if loc.y().abs() < 1e-9 && dir.y().abs() > 0.99 {
                        y0_plane_edges.push(f_edges.len());
                    }
                }
                Surface::Revolution(_) | Surface::Torus(_) => {
                    rev_face_edges.push(f_edges.len());
                }
                _ => {}
            }
        }
        // Every wire must be balanced in 3D (every vertex has net in/out degree 0).
        for ws in found(fs, ShapeEnum::Wire) {
            let mut bal: Vec<(Vertex, i32)> = Vec::new();
            let mut ex = Explorer::find(&ws, ShapeEnum::Edge);
            while ex.more() {
                let e = Edge::from_shape_unchecked(ex.current().clone());
                if !bt::degenerated(&e) {
                    for (v, d) in [
                        (top_exp::first_vertex(&e, true), -1),
                        (top_exp::last_vertex(&e, true), 1),
                    ] {
                        if let Some(slot) =
                            bal.iter_mut().find(|(vx, _)| vx.as_shape().is_same(v.as_shape()))
                        {
                            slot.1 += d;
                        } else {
                            bal.push((v, d));
                        }
                    }
                }
                ex.next();
            }
            assert!(
                bal.iter().all(|(_, b)| *b == 0),
                "{label}: open 3D wire on face"
            );
        }
    }

    let unpaired = edge_uses.values().filter(|&&c| c != 2).count();
    assert_eq!(unpaired, 0, "{label}: {unpaired} unpaired edges");

    // Without propagating the common-block vertex to sibling pave blocks, the trailing y=0 disc
    // face stays unsplit (2 edges) and one revolution face on the axis gets a doubled 4-edge wire.
    assert_eq!(
        y0_plane_edges,
        vec![3],
        "{label}: trailing y=0 plane must split at the axis into 3 edges"
    );
    rev_face_edges.sort_unstable();
    assert_eq!(
        rev_face_edges,
        vec![3, 3, 4],
        "{label}: axis-touching revolution faces must each have 3 edges (no doubled meridian)"
    );

    // No wire may be self-intersecting (fails on cx = r + 1e-8 without the fix).
    let analyzer = Analyzer::new(s, true).unwrap();
    for fs in &faces {
        for ws in found(fs, ShapeEnum::Wire) {
            if let Some(res) = analyzer.result(&ws) {
                for st in res.status() {
                    assert_ne!(
                        *st,
                        Status::SelfIntersectingWire,
                        "{label}: self-intersecting wire"
                    );
                }
                if let Some(ctx) = res.base().status_on_shape(fs) {
                    for st in ctx {
                        assert_ne!(
                            *st,
                            Status::SelfIntersectingWire,
                            "{label}: self-intersecting wire on face"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn coin_turned_about_rim_axis_splits_common_block_meridian_cleanly() {
    // Default brep-bench parameters: r = 2, thick = 0.5, turn = 90 deg
    let s = turned_coin(2.0, 2.0, 0.5, 90.0, 0.0, 0.0);
    assert_clean_coin_topology(&s, "default");
    let v = volume(&s);
    let a = area(&s);
    assert!(
        (v - 46.547_001_074_9).abs() <= 1e-8 * 46.547_001_074_9,
        "volume {v}"
    );
    assert!(
        (a - 71.455_057_153_9).abs() <= 1e-8 * 71.455_057_153_9,
        "area {a}"
    );

    // Varied radii, thicknesses, turn angles, shifted axes, and near-tangent offset (cx = r + 1e-8)
    let cases: &[(&str, f64, f64, f64, f64, f64, f64)] = &[
        ("cx+1e-8", 2.0, 2.0 + 1e-8, 0.5, 90.0, 0.0, 0.0),
        ("shifted", 2.0, 2.0, 0.5, 90.0, 1.3, -0.7),
        ("r=3,turn=60", 3.0, 3.0, 0.5, 60.0, 0.0, 0.0),
        ("r=1.3,turn=120", 1.3, 1.3, 0.4, 120.0, 0.0, 0.0),
        ("turn=180", 2.0, 2.0, 0.5, 180.0, 0.0, 0.0),
    ];
    for &(label, r, cx, thick, turn, dx, dz) in cases {
        let s = turned_coin(r, cx, thick, turn, dx, dz);
        assert_clean_coin_topology(&s, label);
        let disc_vol = std::f64::consts::PI * r * r * thick;
        let vv = volume(&s);
        assert!(vv > disc_vol, "{label}: volume {vv} <= disc volume {disc_vol}");
        if label == "shifted" {
            assert!(
                (vv - v).abs() <= 1e-8 * v,
                "shifted volume {vv} != default {v}"
            );
        }
    }
}
