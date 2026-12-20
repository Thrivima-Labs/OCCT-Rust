// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//
// Regression test for upstream OCCT #1776:
// STEP export must emit ONE shared VERTEX_POINT when a face's outer wire and inner wire
// touch/share the exact same TopoDS_Vertex, never two duplicate VERTEX_POINT entities.

use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{Circle, Curve, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Trsf, Vec3};
use occt_gprop::{surface_properties, volume_properties};
use occt_io::{read_step, write_step};
use occt_prim::prism::MakePrism;
use occt_topo::top_exp::map_shapes;
use occt_topo::{Builder, IndexedMapOfShape, Location, Shape, ShapeEnum};

fn count_step_entities(step: &str, entity_name: &str) -> usize {
    let needle = format!("= {entity_name}(");
    step.lines().filter(|l| l.contains(&needle)).count()
}

fn all_vertex_points_with_coords(step: &str) -> Vec<(u64, Pnt)> {
    let mut pts: std::collections::HashMap<u64, Pnt> = std::collections::HashMap::new();
    for line in step.lines() {
        let line = line.trim();
        if let Some(rest) = line.strip_prefix('#') {
            if let Some((id_str, body)) = rest.split_once(" = ") {
                if let Some(inner) = body.strip_prefix("CARTESIAN_POINT('',(") {
                    if let Some(coords_str) = inner.strip_suffix("));") {
                        let nums: Vec<f64> = coords_str
                            .split(',')
                            .filter_map(|s| s.trim().parse::<f64>().ok())
                            .collect();
                        if nums.len() == 3 {
                            if let Ok(id) = id_str.trim().parse::<u64>() {
                                pts.insert(id, Pnt::new(nums[0], nums[1], nums[2]));
                            }
                        }
                    }
                }
            }
        }
    }
    let mut out = Vec::new();
    for line in step.lines() {
        let line = line.trim();
        if let Some(rest) = line.strip_prefix('#') {
            if let Some((id_str, body)) = rest.split_once(" = ") {
                if let Some(inner) = body.strip_prefix("VERTEX_POINT('',#") {
                    if let Some(pid_str) = inner.strip_suffix(");") {
                        if let (Ok(vid), Ok(pid)) =
                            (id_str.trim().parse::<u64>(), pid_str.trim().parse::<u64>())
                        {
                            if let Some(&p) = pts.get(&pid) {
                                out.push((vid, p));
                            }
                        }
                    }
                }
            }
        }
    }
    out
}

fn assert_no_duplicate_vertex_points(step: &str, label: &str) {
    let vps = all_vertex_points_with_coords(step);
    for i in 0..vps.len() {
        for j in (i + 1)..vps.len() {
            let d = vps[i].1.distance(&vps[j].1);
            assert!(
                d > 1e-6,
                "{label}: duplicate VERTEX_POINTs #{} and #{} at {:?} and {:?} (dist={d})",
                vps[i].0,
                vps[j].0,
                vps[i].1,
                vps[j].1
            );
        }
    }
}

fn assert_brep_valid(shape: &Shape, label: &str) {
    let analyzer = Analyzer::new(shape, true).expect("Analyzer::new");
    assert!(
        analyzer.is_valid_shape().expect("is_valid_shape"),
        "{label}: BRepCheck_Analyzer reported invalid shape"
    );
}

#[test]
fn occt_issue_1776_shared_vertex_outer_and_inner_wire_single_vertex_point() {
    // 1. Planar face whose outer wire and inner wire share the exact same TopoDS_Vertex `v_touch`.
    let v00 = Builder.make_vertex(&Pnt::new(0.0, 0.0, 0.0), 1e-7);
    let v_touch = Builder.make_vertex(&Pnt::new(10.0, 0.0, 0.0), 1e-7);
    let v20 = Builder.make_vertex(&Pnt::new(20.0, 0.0, 0.0), 1e-7);
    let v22 = Builder.make_vertex(&Pnt::new(20.0, 20.0, 0.0), 1e-7);
    let v02 = Builder.make_vertex(&Pnt::new(0.0, 20.0, 0.0), 1e-7);

    let e1 = MakeEdge::from_vertices(&v00, &v_touch).unwrap().edge().unwrap().clone();
    let e2 = MakeEdge::from_vertices(&v_touch, &v20).unwrap().edge().unwrap().clone();
    let e3 = MakeEdge::from_vertices(&v20, &v22).unwrap().edge().unwrap().clone();
    let e4 = MakeEdge::from_vertices(&v22, &v02).unwrap().edge().unwrap().clone();
    let e5 = MakeEdge::from_vertices(&v02, &v00).unwrap().edge().unwrap().clone();
    let outer_wire = MakeWire::from_edges(&[e1, e2, e3, e4, e5])
        .unwrap()
        .wire()
        .unwrap()
        .clone();

    // Inner circular hole tangent at v_touch = (10, 0, 0), center = (10, 4, 0), radius = 4.
    let hole_ax2 = Ax2::new(
        Pnt::new(10.0, 4.0, 0.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(0.0, -1.0, 0.0).unwrap(),
    )
    .unwrap();
    let hole_circ = Arc::new(Curve::Circle(Circle::new(hole_ax2, 4.0).unwrap()));
    let hole_edge = MakeEdge::curve_vertices_params(
        &hole_circ,
        &v_touch,
        &v_touch,
        0.0,
        2.0 * std::f64::consts::PI,
    )
    .unwrap()
    .edge()
    .unwrap()
    .clone();
    let inner_wire = MakeWire::from_edges(&[hole_edge.reversed()])
        .unwrap()
        .wire()
        .unwrap()
        .clone();

    let xy = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&occt_gp::gp::XOY))));
    let mut mf = MakeFace::surface_wire(&xy, &outer_wire, true).unwrap();
    mf.add(&inner_wire).unwrap();
    let face = mf.face_result().unwrap().clone();

    let expected_area = 400.0 - std::f64::consts::PI * 16.0;
    let orig_area = surface_properties(face.as_shape(), false).unwrap().mass();
    assert!((orig_area - expected_area).abs() < 1e-4, "orig_area={orig_area}");

    let step = write_step(face.as_shape(), "issue_1776").expect("write_step");
    assert_eq!(count_step_entities(&step, "VERTEX_POINT"), 5);
    assert_no_duplicate_vertex_points(&step, "issue_1776 face");

    let vps = all_vertex_points_with_coords(&step);
    let touch_vps: Vec<u64> = vps
        .iter()
        .filter(|(_, p)| p.distance(&Pnt::new(10.0, 0.0, 0.0)) < 1e-6)
        .map(|(id, _)| *id)
        .collect();
    assert_eq!(touch_vps.len(), 1, "expected 1 VERTEX_POINT at (10,0,0)");
    let vp_ref = format!("#{}", touch_vps[0]);
    let ec_refs = step
        .lines()
        .filter(|l| l.contains("= EDGE_CURVE(") && l.contains(&vp_ref))
        .count();
    assert_eq!(
        ec_refs, 3,
        "expected 3 EDGE_CURVEs (2 outer + 1 inner) referencing shared VERTEX_POINT {vp_ref}"
    );

    let imp = read_step(step.as_bytes()).expect("read_step");
    assert!(imp.warnings.is_empty(), "warnings: {:?}", imp.warnings);
    let mut vmap = IndexedMapOfShape::new();
    map_shapes(&imp.shape, ShapeEnum::Vertex, &mut vmap);
    assert_eq!(vmap.extent(), 5);
    let imp_area = surface_properties(&imp.shape, false).unwrap().mass();
    assert!((imp_area - expected_area).abs() < 1e-3);
    assert_brep_valid(&imp.shape, "issue_1776 face roundtrip");

    // 2. Reversed face with shared vertex must also emit 5 unique VERTEX_POINTs.
    let step_rev = write_step(face.reversed().as_shape(), "issue_1776_rev").expect("write_step rev");
    assert_eq!(count_step_entities(&step_rev, "VERTEX_POINT"), 5);
    assert_no_duplicate_vertex_points(&step_rev, "issue_1776 rev face");

    // 3. Outer & inner wires carrying distinct Location Arc instances with identical Trsf.
    let mut trsf_a = Trsf::new();
    trsf_a.set_translation(&Vec3::new(5.0, 0.0, 0.0));
    let mut trsf_b = Trsf::new();
    trsf_b.set_translation(&Vec3::new(5.0, 0.0, 0.0));
    let outer_moved = outer_wire.moved(&Location::new(&trsf_a));
    let inner_moved = inner_wire.moved(&Location::new(&trsf_b));
    let mut mf2 = MakeFace::surface_wire(&xy, &outer_moved, true).unwrap();
    mf2.add(&inner_moved).unwrap();
    let face2 = mf2.face_result().unwrap().clone();
    let step2 = write_step(face2.as_shape(), "issue_1776_loc").expect("write_step loc");
    assert_eq!(count_step_entities(&step2, "VERTEX_POINT"), 5);
    assert_no_duplicate_vertex_points(&step2, "issue_1776 distinct Location wrappers");

    // 4. Extruded solid of the touching-wire face (10 unique vertices: 5 bottom + 5 top).
    let prism = MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, 8.0), false, true)
        .expect("MakePrism touching-wire solid");
    let step_solid = write_step(&prism.shape, "issue_1776_solid").expect("write_step solid");
    assert_eq!(count_step_entities(&step_solid, "VERTEX_POINT"), 10);
    assert_no_duplicate_vertex_points(&step_solid, "issue_1776 extruded solid");
    let imp_solid = read_step(step_solid.as_bytes()).expect("read_step solid");
    assert!(imp_solid.warnings.is_empty());
    let imp_vol = volume_properties(&imp_solid.shape, false, false).unwrap().mass();
    assert!((imp_vol - expected_area * 8.0).abs() / (expected_area * 8.0) < 1e-4);
}
