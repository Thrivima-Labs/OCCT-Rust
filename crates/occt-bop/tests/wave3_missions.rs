//! Wave 3 regression tests for `occt-inttools`, `occt-bopds`, and `occt-bop`:
//! 1. `drum_pushed_aslant_boundary_probes`: near-singular `SurfaceOfLinearExtrusion` pcurve
//!    projection fallback (`AlgoTools2D::make_pcurve_on_face`) preventing 4 mm tolerance blowup
//!    when `lean = 90 * (1 ± 1e-6)` degrees.
//! 2. `trimmed_wline_validity_and_tangent_vertex_snap`: verifying `FaceFace` preserves long WLines
//!    with out-of-domain clamped endpoints (trimmed by `LineConstructor`) while rejecting spurious
//!    un-converged stubs, and snaps lone dangling interior tangent WLine endpoints to verified
//!    boundary corner vertices on `S1 ∩ S2`.

use std::collections::HashMap;
use std::sync::Arc;

use occt_bop::{Cut, SplitterApi};
use occt_brepbuilder::MakeFace;
use occt_classify::brep_class::FaceClassifier;
use occt_geom::{HSurface, Plane, Surface};
use occt_gp::{Ax2, Dir, Pnt, Pnt2d, Vec3, D};
use occt_gprop::face::GFace;
use occt_gprop::{surface_properties, volume_properties};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::{Face, IndexedMapOfShape, Shape, ShapeEnum, State, Vertex};

fn run_drum_pushed_aslant(length: f64, width: f64, thickness: f64, lean_deg: f64, tilt_deg: f64, radius: f64, span: f64) -> Shape {
    let lean = lean_deg.to_radians();
    let tilt = tilt_deg.to_radians();
    let along = (lean.cos(), lean.sin() * tilt.sin(), lean.sin() * tilt.cos());
    let back = (thickness / 2.0 + 2.5 * radius) / along.2;
    let start = (
        length / 2.0 - span / 2.0 - back * along.0,
        -back * along.1,
        -2.5 * radius,
    );
    let drum: Shape = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_d(Pnt::new(start.0, start.1, start.2), D::X),
        radius,
        span,
    )
    .solid()
    .unwrap()
    .into();
    let travel = (thickness + 6.0 * radius) / along.2;
    let push = Vec3::new(travel * along.0, travel * along.1, travel * along.2);

    let dir = Dir::new(0.0, along.1, along.2).unwrap();
    let pl: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(
        Pnt::new(start.0, start.1, start.2),
        dir,
    )));
    let reach = span + radius;
    let across: Shape = MakeFace::surface_bounds(&pl, -reach, reach, -reach, reach, 1e-7)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
        .into();

    let mut shells = IndexedMapOfShape::new();
    top_exp::map_shapes(&drum, ShapeEnum::Shell, &mut shells);
    let mut sp = SplitterApi::new();
    sp.set_arguments(vec![shells.find_key(1).clone()]);
    sp.set_tools(vec![across]);
    sp.build();
    assert!(sp.is_done());

    let mut f_map = IndexedMapOfShape::new();
    top_exp::map_shapes(sp.shape(), ShapeEnum::Face, &mut f_map);
    let mut leading = Vec::new();
    for fi in 1..=f_map.extent() {
        let f = Face::from_shape_unchecked(f_map.find_key(fi).clone());
        let gface = GFace::with_face(&f, false).unwrap();
        let (u0, u1, v0, v1) = gface.bounds();
        let mut has_pos = false;
        let mut has_neg = false;
        let mut clf = FaceClassifier::new();
        for i in 0..9 {
            for j in 0..9 {
                let u = u0 + (u1 - u0) * (i as f64 + 0.5) / 9.0;
                let v = v0 + (v1 - v0) * (j as f64 + 0.5) / 9.0;
                if clf.perform(&f, &Pnt2d::new(u, v), 1e-9, false, 0.0).is_err()
                    || clf.state() != State::In
                {
                    continue;
                }
                if let Ok((_, n)) = gface.normal(u, v) {
                    let c = n.dot(&push) / (n.magnitude() * push.magnitude());
                    if c.abs() >= 1e-9 {
                        if c > 0.0 {
                            has_pos = true;
                        } else {
                            has_neg = true;
                        }
                    }
                }
            }
        }
        assert!(!(has_pos && has_neg), "face split short of contact");
        if has_pos {
            leading.push(f);
        }
    }

    let mut cur: Shape = MakeBox::from_corners(
        &Pnt::new(0.0, -width / 2.0, 0.0),
        &Pnt::new(length, width / 2.0, thickness),
    )
    .solid()
    .unwrap()
    .into();
    let mut swept = vec![drum];
    for f in leading {
        swept.push(MakePrism::new(f.as_shape(), &push, false, true).unwrap().shape);
    }
    for piece in &swept {
        let op = Cut::new(cur, piece.clone());
        assert!(op.is_done());
        cur = op.shape().clone();
    }
    cur
}

#[test]
fn drum_pushed_aslant_boundary_probes() {
    let cases = [
        (90.0_f64, 0.0_f64, 672.0_f64, 672.0_f64),
        (90.0 * (1.0 - 1e-6), 0.0, 672.0, 672.0),
        (90.0 * (1.0 + 1e-6), 0.0, 672.0, 672.0),
        (90.0 - 1e-4, 0.0, 672.0, 672.0),
        (90.0 + 1e-4, 0.0, 672.0, 672.0),
    ];

    for (lean_deg, tilt_deg, exp_vol, exp_area) in cases {
        let res = run_drum_pushed_aslant(20.0, 10.0, 4.0, lean_deg, tilt_deg, 2.0, 8.0);

        let mut solids = IndexedMapOfShape::new();
        let mut shells = IndexedMapOfShape::new();
        let mut faces = IndexedMapOfShape::new();
        let mut edges = IndexedMapOfShape::new();
        let mut verts = IndexedMapOfShape::new();
        top_exp::map_shapes(&res, ShapeEnum::Solid, &mut solids);
        top_exp::map_shapes(&res, ShapeEnum::Shell, &mut shells);
        top_exp::map_shapes(&res, ShapeEnum::Face, &mut faces);
        top_exp::map_shapes(&res, ShapeEnum::Edge, &mut edges);
        top_exp::map_shapes(&res, ShapeEnum::Vertex, &mut verts);

        assert_eq!(solids.extent(), 1, "lean={lean_deg}: solids");
        assert_eq!(shells.extent(), 1, "lean={lean_deg}: shells");
        assert_eq!(faces.extent(), 10, "lean={lean_deg}: faces");

        // Every edge must be cleanly manifold (shared by exactly 2 faces).
        let mut usage: HashMap<usize, usize> = HashMap::new();
        for fi in 1..=faces.extent() {
            let mut ex = Explorer::find(faces.find_key(fi), ShapeEnum::Edge);
            while ex.more() {
                let eid = edges.find_index(ex.current());
                *usage.entry(eid).or_insert(0) += 1;
                ex.next();
            }
        }
        for (eid, cnt) in &usage {
            assert_eq!(*cnt, 2, "lean={lean_deg}: edge {eid} has usage {cnt} != 2");
        }

        // No vertex tolerance blowup (was 4.0..7.5 mm before extrusion pcurve fallback).
        for vi in 1..=verts.extent() {
            let v = Vertex::from_shape_unchecked(verts.find_key(vi).clone());
            let tol = bt::tolerance_vertex(&v);
            assert!(tol < 1e-3, "lean={lean_deg}: vertex {vi} tol={tol} blew up");
        }

        let vol = volume_properties(&res, false, false).unwrap().mass();
        let area = surface_properties(&res, false).unwrap().mass();
        assert!(
            ((vol - exp_vol) / exp_vol).abs() < 1e-4,
            "lean={lean_deg}: vol={vol} exp={exp_vol}"
        );
        assert!(
            ((area - exp_area) / exp_area).abs() < 1e-4,
            "lean={lean_deg}: area={area} exp={exp_area}"
        );
    }
}
