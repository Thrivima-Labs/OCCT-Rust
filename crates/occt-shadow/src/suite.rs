//! Built-in 14-part real-world CAD regression suite matching `oracle/shadow_bench.cpp` 1-to-1.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use crate::metrics::{diff_shapes, measure_shape, ShapeMetrics};
use occt_bop::{Common, Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepfill::api::{MakePipe, ThruSections};
use occt_fillet::{MakeChamfer, MakeFillet};
use occt_gp::{Ax2, Ax3, Circ, Dir, Pnt, Vec3};
use occt_offset::{JoinType, MakeOffsetShape, MakeThickSolid, OffsetMode};
use occt_prim::api::{MakeBox, MakeOneAxis, MakeWedge};
use occt_prim::prism::MakePrism;
use occt_shapediff::read_text;
use occt_shapeupgrade::UnifySameDomain;
use occt_topo::{top_exp, IndexedMapOfShape, Shape, ShapeEnum};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::f64::consts::PI;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::time::Instant;

pub type CaseFn = fn() -> Result<Shape, String>;

pub fn suite_cases() -> Vec<(&'static str, CaseFn)> {
    vec![
        ("box_block", build_box_block),
        ("flanged_plate_bolt_circle", build_flanged_plate_bolt_circle),
        ("l_bracket_bosses", build_l_bracket_bosses),
        ("hollowed_enclosure_shell", build_hollowed_enclosure_shell),
        ("stepped_shaft", build_stepped_shaft),
        ("swept_elbow_pipe", build_swept_elbow_pipe),
        ("lofted_transition_nozzle", build_lofted_transition_nozzle),
        ("boolean_manifold_block", build_boolean_manifold_block),
        ("cylinder_sphere_cone_assy", build_cylinder_sphere_cone_assy),
        ("offset_bracket", build_offset_bracket),
        ("torus_pulley_rim", build_torus_pulley_rim),
        ("extruded_hex_nut", build_extruded_hex_nut),
        ("boolean_common_lens", build_boolean_common_lens),
        ("wedge_rib_gusset", build_wedge_rib_gusset),
        ("filleted_box_all_12", build_filleted_box_all_12),
        ("chamfered_plate_all_12", build_chamfered_plate_all_12),
        ("unified_l_bracket_union", build_unified_l_bracket_union),
    ]
}

fn pnt(x: f64, y: f64, z: f64) -> Pnt {
    Pnt::new(x, y, z)
}

fn dir(x: f64, y: f64, z: f64) -> Result<Dir, String> {
    Dir::new(x, y, z).map_err(|e| format!("dir: {e:?}"))
}

fn ax2(p: Pnt, n: Dir, vx: Dir) -> Result<Ax2, String> {
    Ax2::new(p, n, vx).map_err(|e| format!("ax2: {e:?}"))
}

fn ax2_z(p: Pnt) -> Result<Ax2, String> {
    Ok(Ax2::from_pnt_dir(p, dir(0.0, 0.0, 1.0)?))
}

fn cyl_solid(p: Pnt, d: Dir, r: f64, h: f64) -> Result<Shape, String> {
    let ax = Ax2::from_pnt_dir(p, d);
    let mut m = MakeOneAxis::cylinder_axes(ax, r, h);
    Ok(m.solid().map_err(|e| format!("cyl solid: {e}"))?.into_shape())
}

fn bop_fuse(a: Shape, b: Shape) -> Result<Shape, String> {
    let mut op = Fuse::new(a, b);
    op.build();
    if !op.is_done() || op.has_errors() {
        return Err(format!("Fuse failed (done={} errors={})", op.is_done(), op.has_errors()));
    }
    Ok(op.shape().clone())
}

fn bop_cut(a: Shape, b: Shape) -> Result<Shape, String> {
    let mut op = Cut::new(a, b);
    op.build();
    if !op.is_done() || op.has_errors() {
        return Err(format!("Cut failed (done={} errors={})", op.is_done(), op.has_errors()));
    }
    Ok(op.shape().clone())
}

fn bop_common(a: Shape, b: Shape) -> Result<Shape, String> {
    let mut op = Common::new(a, b);
    op.build();
    if !op.is_done() || op.has_errors() {
        return Err(format!("Common failed (done={} errors={})", op.is_done(), op.has_errors()));
    }
    Ok(op.shape().clone())
}

fn build_box_block() -> Result<Shape, String> {
    let mut mb = MakeBox::new(100.0, 60.0, 40.0);
    Ok(mb.solid().map_err(|e| e.to_string())?.into_shape())
}

fn build_flanged_plate_bolt_circle() -> Result<Shape, String> {
    let plate = MakeBox::from_pnt(&pnt(-60.0, -60.0, 0.0), 120.0, 120.0, 10.0)
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    let bore = cyl_solid(pnt(0.0, 0.0, -1.0), dir(0.0, 0.0, 1.0)?, 18.0, 12.0)?;
    let mut cur = bop_cut(plate, bore)?;
    let r_bc = 42.0;
    for i in 0..4 {
        let ang = (i as f64) * (PI * 0.5);
        let (s, c) = occt_libm::sin_cos(ang);
        let x = r_bc * c;
        let y = r_bc * s;
        let hole = cyl_solid(pnt(x, y, -1.0), dir(0.0, 0.0, 1.0)?, 6.0, 12.0)?;
        cur = bop_cut(cur, hole)?;
    }
    Ok(cur)
}

fn build_l_bracket_bosses() -> Result<Shape, String> {
    let base = MakeBox::new(80.0, 50.0, 10.0).solid().map_err(|e| e.to_string())?.into_shape();
    let wall = MakeBox::from_pnt(&pnt(0.0, 0.0, 10.0), 10.0, 50.0, 50.0).solid().map_err(|e| e.to_string())?.into_shape();
    let cur = bop_fuse(base, wall)?;
    let b1 = cyl_solid(pnt(50.0, 15.0, 10.0), dir(0.0, 0.0, 1.0)?, 8.0, 14.0)?;
    let cur = bop_fuse(cur, b1)?;
    let b2 = cyl_solid(pnt(50.0, 35.0, 10.0), dir(0.0, 0.0, 1.0)?, 8.0, 14.0)?;
    bop_fuse(cur, b2)
}

fn build_hollowed_enclosure_shell() -> Result<Shape, String> {
    let mut mb = MakeBox::new(80.0, 60.0, 40.0);
    let b = mb.solid().map_err(|e| e.to_string())?.into_shape();
    let top = mb.top_face().map_err(|e| e.to_string())?;
    let mut ts = MakeThickSolid::new();
    ts.make_thick_solid_by_join(
        &b,
        &[top],
        -3.0,
        1e-3,
        OffsetMode::Skin,
        false,
        false,
        JoinType::Intersection,
        false,
    );
    if !ts.is_done() {
        return Err("MakeThickSolid failed".to_string());
    }
    Ok(ts.shape().clone())
}

fn build_stepped_shaft() -> Result<Shape, String> {
    let s1 = cyl_solid(pnt(0.0, 0.0, 0.0), dir(0.0, 0.0, 1.0)?, 20.0, 30.0)?;
    let s2 = cyl_solid(pnt(0.0, 0.0, 30.0), dir(0.0, 0.0, 1.0)?, 14.0, 45.0)?;
    let s3 = cyl_solid(pnt(0.0, 0.0, 75.0), dir(0.0, 0.0, 1.0)?, 10.0, 25.0)?;
    let cur = bop_fuse(s1, s2)?;
    bop_fuse(cur, s3)
}

fn build_swept_elbow_pipe() -> Result<Shape, String> {
    let arc_ax = ax2(pnt(40.0, 0.0, 0.0), dir(0.0, 1.0, 0.0)?, dir(-1.0, 0.0, 0.0)?)?;
    let arc_circ = Circ::new(arc_ax, 40.0).map_err(|e| format!("arc circ: {e:?}"))?;
    let hc_arc = MakeEdge::circle(&arc_circ);
    let arc_edge = MakeEdge::curve_params(&hc_arc, 0.0, PI * 0.5)
        .map_err(|e| e.to_string())?
        .edge()
        .map_err(|e| e.to_string())?
        .clone();
    let straight = MakeEdge::from_points(&pnt(40.0, 0.0, 40.0), &pnt(70.0, 0.0, 40.0))
        .map_err(|e| e.to_string())?
        .edge()
        .map_err(|e| e.to_string())?
        .clone();
    let mut mw_spine = MakeWire::new();
    mw_spine.add_edge(&arc_edge).map_err(|e| e.to_string())?;
    mw_spine.add_edge(&straight).map_err(|e| e.to_string())?;
    let spine = mw_spine.wire().map_err(|e| e.to_string())?.clone();

    let prof_ax = ax2_z(pnt(0.0, 0.0, 0.0))?;
    let prof_circ = Circ::new(prof_ax, 10.0).map_err(|e| format!("prof circ: {e:?}"))?;
    let hc_prof = MakeEdge::circle(&prof_circ);
    let prof_edge = MakeEdge::curve(&hc_prof).map_err(|e| e.to_string())?.edge().map_err(|e| e.to_string())?.clone();
    let prof_wire = MakeWire::from_edges(&[prof_edge]).map_err(|e| e.to_string())?.wire().map_err(|e| e.to_string())?.clone();
    let surf: occt_geom::HSurface = std::sync::Arc::new(occt_geom::Surface::Plane(
        occt_geom::Plane::new(Ax3::from_ax2(&prof_ax)),
    ));
    let prof_face = MakeFace::surface_wire(&surf, &prof_wire, true)
        .map_err(|e| e.to_string())?
        .face_result()
        .map_err(|e| e.to_string())?
        .clone();

    let mut pipe = MakePipe::new(&spine, prof_face.as_shape()).map_err(|e| e.to_string())?;
    pipe.build();
    if !pipe.is_done() {
        return Err("MakePipe failed".to_string());
    }
    Ok(pipe.shape().clone())
}

fn build_lofted_transition_nozzle() -> Result<Shape, String> {
    let c1 = Circ::new(ax2_z(pnt(0.0, 0.0, 0.0))?, 25.0).map_err(|e| format!("c1: {e:?}"))?;
    let c2 = Circ::new(ax2_z(pnt(0.0, 0.0, 50.0))?, 12.0).map_err(|e| format!("c2: {e:?}"))?;
    let e1 = MakeEdge::curve(&MakeEdge::circle(&c1)).map_err(|e| e.to_string())?.edge().map_err(|e| e.to_string())?.clone();
    let e2 = MakeEdge::curve(&MakeEdge::circle(&c2)).map_err(|e| e.to_string())?.edge().map_err(|e| e.to_string())?.clone();
    let w1 = MakeWire::from_edges(&[e1]).map_err(|e| e.to_string())?.wire().map_err(|e| e.to_string())?.clone();
    let w2 = MakeWire::from_edges(&[e2]).map_err(|e| e.to_string())?.wire().map_err(|e| e.to_string())?.clone();
    let mut ts = ThruSections::new(true, true, 1e-6);
    ts.add_wire(&w1);
    ts.add_wire(&w2);
    ts.build().map_err(|e| e.to_string())?;
    if !ts.is_done() {
        return Err(format!("ThruSections failed: {:?}", ts.get_status()));
    }
    Ok(ts.shape().clone())
}

fn build_boolean_manifold_block() -> Result<Shape, String> {
    let blk = MakeBox::from_pnt(&pnt(-30.0, -30.0, -20.0), 60.0, 60.0, 40.0)
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    let cz = cyl_solid(pnt(0.0, 0.0, -25.0), dir(0.0, 0.0, 1.0)?, 10.0, 50.0)?;
    let cx = cyl_solid(pnt(-35.0, 0.0, 0.0), dir(1.0, 0.0, 0.0)?, 10.0, 70.0)?;
    let cy = cyl_solid(pnt(0.0, -35.0, 0.0), dir(0.0, 1.0, 0.0)?, 10.0, 70.0)?;
    let c1 = bop_cut(blk, cz)?;
    let c2 = bop_cut(c1, cx)?;
    bop_cut(c2, cy)
}

fn build_cylinder_sphere_cone_assy() -> Result<Shape, String> {
    let cyl = cyl_solid(pnt(0.0, 0.0, 0.0), dir(0.0, 0.0, 1.0)?, 25.0, 20.0)?;
    let cone = MakeOneAxis::cone_axes(ax2_z(pnt(0.0, 0.0, 20.0))?, 25.0, 12.0, 25.0)
        .map_err(|e| e.to_string())?
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    let sph = MakeOneAxis::sphere_center(pnt(0.0, 0.0, 45.0), 14.0)
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    let f1 = bop_fuse(cyl, cone)?;
    bop_fuse(f1, sph)
}

fn build_offset_bracket() -> Result<Shape, String> {
    let blk = MakeBox::new(40.0, 30.0, 15.0).solid().map_err(|e| e.to_string())?.into_shape();
    let mut off = MakeOffsetShape::new();
    off.perform_by_join(
        &blk,
        2.5,
        1e-3,
        OffsetMode::Skin,
        false,
        false,
        JoinType::Intersection,
        false,
    );
    if !off.is_done() {
        return Err("MakeOffsetShape failed".to_string());
    }
    Ok(off.shape().clone())
}

fn build_torus_pulley_rim() -> Result<Shape, String> {
    let rim = MakeOneAxis::torus_axes(ax2_z(pnt(0.0, 0.0, 0.0))?, 30.0, 8.0)
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    let hub = cyl_solid(pnt(0.0, 0.0, -6.0), dir(0.0, 0.0, 1.0)?, 24.0, 12.0)?;
    let bore = cyl_solid(pnt(0.0, 0.0, -10.0), dir(0.0, 0.0, 1.0)?, 8.0, 20.0)?;
    let f = bop_fuse(rim, hub)?;
    bop_cut(f, bore)
}

fn build_extruded_hex_nut() -> Result<Shape, String> {
    let r = 20.0;
    let pts: Vec<Pnt> = (0..6)
        .map(|i| {
            let a = (i as f64) * (PI / 3.0);
            let (s, c) = occt_libm::sin_cos(a);
            pnt(r * c, r * s, 0.0)
        })
        .collect();
    let mut mw = MakeWire::new();
    for i in 0..6 {
        let e = MakeEdge::from_points(&pts[i], &pts[(i + 1) % 6])
            .map_err(|e| e.to_string())?
            .edge()
            .map_err(|e| e.to_string())?
            .clone();
        mw.add_edge(&e).map_err(|e| e.to_string())?;
    }
    let outer = mw.wire().map_err(|e| e.to_string())?.clone();

    let hole_c = Circ::new(ax2_z(pnt(0.0, 0.0, 0.0))?, 9.0).map_err(|e| format!("hole circ: {e:?}"))?;
    let hole_e = MakeEdge::curve(&MakeEdge::circle(&hole_c))
        .map_err(|e| e.to_string())?
        .edge()
        .map_err(|e| e.to_string())?
        .clone();
    let inner = MakeWire::from_edges(&[hole_e])
        .map_err(|e| e.to_string())?
        .wire()
        .map_err(|e| e.to_string())?
        .reversed();

    let surf: occt_geom::HSurface = std::sync::Arc::new(occt_geom::Surface::Plane(
        occt_geom::Plane::new(Ax3::from_ax2(&ax2_z(pnt(0.0, 0.0, 0.0))?)),
    ));
    let mut mf = MakeFace::surface_wire(&surf, &outer, true).map_err(|e| e.to_string())?;
    mf.add(&inner).map_err(|e| e.to_string())?;
    let face = mf.face_result().map_err(|e| e.to_string())?.clone();
    let mp = MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, 14.0), false, true).map_err(|e| e.to_string())?;
    Ok(mp.shape)
}

fn build_boolean_common_lens() -> Result<Shape, String> {
    let s1 = MakeOneAxis::sphere_center(pnt(-18.0, 0.0, 0.0), 30.0)
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    let s2 = MakeOneAxis::sphere_center(pnt(18.0, 0.0, 0.0), 30.0)
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    bop_common(s1, s2)
}

fn build_wedge_rib_gusset() -> Result<Shape, String> {
    let plate = MakeBox::from_pnt(&pnt(0.0, 0.0, 0.0), 80.0, 50.0, 8.0)
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    let rib_ax = ax2(pnt(10.0, 20.0, 8.0), dir(0.0, 0.0, 1.0)?, dir(1.0, 0.0, 0.0)?)?;
    let rib = MakeWedge::from_axes(rib_ax, 60.0, 10.0, 35.0, 5.0)
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    let pocket = MakeBox::from_pnt(&pnt(20.0, 5.0, 4.0), 40.0, 10.0, 10.0)
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    let f = bop_fuse(plate, rib)?;
    bop_cut(f, pocket)
}

fn build_filleted_box_all_12() -> Result<Shape, String> {
    let blk = MakeBox::new(40.0, 30.0, 20.0).solid().map_err(|e| e.to_string())?.into_shape();
    let mut mk = MakeFillet::new(blk.clone());
    let mut edges = IndexedMapOfShape::new();
    top_exp::map_shapes(&blk, ShapeEnum::Edge, &mut edges);
    for i in 1..=edges.extent() {
        let e = occt_topo::Edge::from_shape_unchecked(edges.find_key(i).clone());
        mk.add_radius(3.0, &e);
    }
    mk.build();
    mk.shape().cloned().map_err(|e| e.to_string())
}

fn build_chamfered_plate_all_12() -> Result<Shape, String> {
    let blk = MakeBox::new(50.0, 35.0, 12.0).solid().map_err(|e| e.to_string())?.into_shape();
    let mut mk = MakeChamfer::new(blk.clone());
    let mut edges = IndexedMapOfShape::new();
    top_exp::map_shapes(&blk, ShapeEnum::Edge, &mut edges);
    for i in 1..=edges.extent() {
        let e = occt_topo::Edge::from_shape_unchecked(edges.find_key(i).clone());
        mk.add_sym(2.0, &e);
    }
    mk.build();
    mk.shape().cloned().map_err(|e| e.to_string())
}

fn build_unified_l_bracket_union() -> Result<Shape, String> {
    let a = MakeBox::from_pnt(&pnt(0.0, 0.0, 0.0), 40.0, 20.0, 10.0)
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    let b = MakeBox::from_pnt(&pnt(20.0, 0.0, 0.0), 20.0, 40.0, 10.0)
        .solid()
        .map_err(|e| e.to_string())?
        .into_shape();
    let fused = bop_fuse(a, b)?;
    let mut usd = UnifySameDomain::from_shape(fused, true, true, false);
    usd.build();
    Ok(usd.shape().clone())
}

#[derive(Clone, Debug)]
pub struct SuiteCaseResult {
    pub name: String,
    pub rust_ms: f64,
    pub occt_ms: Option<f64>,
    pub speedup: Option<f64>,
    pub error: Option<String>,
    pub metrics: Option<ShapeMetrics>,
    pub occt_volume: Option<f64>,
    pub occt_area: Option<f64>,
    pub occt_valid: Option<bool>,
    pub occt_faces: Option<usize>,
    pub occt_edges: Option<usize>,
    pub occt_triangles: Option<usize>,
    pub vol_rel_err: Option<f64>,
    pub area_rel_err: Option<f64>,
    pub bbox_max_err: Option<f64>,
    pub topo_match: Option<bool>,
    pub diff_verdict: Option<String>,
    pub max_hausdorff: Option<f64>,
    pub first_diff: Option<String>,
}

impl SuiteCaseResult {
    pub fn to_json(&self) -> Value {
        json!({
            "name": self.name,
            "rust_ms": self.rust_ms,
            "occt_ms": self.occt_ms,
            "speedup": self.speedup,
            "error": self.error,
            "metrics": self.metrics.as_ref().map(ShapeMetrics::to_json),
            "occt_volume": self.occt_volume,
            "occt_area": self.occt_area,
            "occt_valid": self.occt_valid,
            "occt_faces": self.occt_faces,
            "occt_edges": self.occt_edges,
            "occt_triangles": self.occt_triangles,
            "vol_rel_err": self.vol_rel_err,
            "area_rel_err": self.area_rel_err,
            "bbox_max_err": self.bbox_max_err,
            "topo_match": self.topo_match,
            "diff_verdict": self.diff_verdict,
            "max_hausdorff": self.max_hausdorff,
            "first_diff": self.first_diff,
        })
    }
}

#[derive(Clone, Debug)]
pub struct SuiteReport {
    pub occt_version: String,
    pub repeats: usize,
    pub cases: Vec<SuiteCaseResult>,
}

/// Run the 14-part CAD regression suite and compare each result against the OCCT 8.0.2 oracle golden JSON.
pub fn run_suite(oracle_json: &Value, repeats: usize) -> SuiteReport {
    let occt_version = oracle_json
        .get("occt_version")
        .and_then(|v| v.as_str())
        .unwrap_or("unknown")
        .to_string();
    let mut oracle_map: HashMap<&str, &Value> = HashMap::new();
    if let Some(arr) = oracle_json.get("cases").and_then(|v| v.as_array()) {
        for c in arr {
            if let Some(n) = c.get("name").and_then(|v| v.as_str()) {
                oracle_map.insert(n, c);
            }
        }
    }

    let reps = repeats.max(1);
    let mut results = Vec::new();
    for (name, f) in suite_cases() {
        let mut best_ms = f64::INFINITY;
        let mut last_res: Result<Shape, String> = Err("not run".to_string());
        for _ in 0..reps {
            let t0 = Instant::now();
            let step = catch_unwind(AssertUnwindSafe(f));
            let ms = t0.elapsed().as_secs_f64() * 1000.0;
            if ms < best_ms {
                best_ms = ms;
            }
            last_res = match step {
                Ok(r) => r,
                Err(p) => {
                    let msg = if let Some(s) = p.downcast_ref::<&str>() {
                        (*s).to_string()
                    } else if let Some(s) = p.downcast_ref::<String>() {
                        s.clone()
                    } else {
                        "non-string panic".to_string()
                    };
                    Err(format!("PANIC: {msg}"))
                }
            };
        }

        let occt = oracle_map.get(name).copied();
        let occt_ms = occt.and_then(|v| v.get("time_ms")).and_then(|v| v.as_f64());
        let speedup = occt_ms.map(|o| if best_ms > 0.0 { o / best_ms } else { 0.0 });
        let occt_volume = occt.and_then(|v| v.get("volume")).and_then(|v| v.as_f64());
        let occt_area = occt.and_then(|v| v.get("area")).and_then(|v| v.as_f64());
        let occt_valid = occt.and_then(|v| v.get("valid")).and_then(|v| v.as_bool());
        let occt_faces = occt
            .and_then(|v| v.get("counts"))
            .and_then(|c| c.get("face"))
            .and_then(|v| v.as_u64())
            .map(|x| x as usize);
        let occt_edges = occt
            .and_then(|v| v.get("counts"))
            .and_then(|c| c.get("edge"))
            .and_then(|v| v.as_u64())
            .map(|x| x as usize);
        let occt_triangles = occt
            .and_then(|v| v.get("triangles"))
            .and_then(|v| v.as_u64())
            .map(|x| x as usize);

        match last_res {
            Err(e) => results.push(SuiteCaseResult {
                name: name.to_string(),
                rust_ms: best_ms,
                occt_ms,
                speedup,
                error: Some(e),
                metrics: None,
                occt_volume,
                occt_area,
                occt_valid,
                occt_faces,
                occt_edges,
                occt_triangles,
                vol_rel_err: None,
                area_rel_err: None,
                bbox_max_err: None,
                topo_match: None,
                diff_verdict: None,
                max_hausdorff: None,
                first_diff: None,
            }),
            Ok(shape) => {
                let metrics = measure_shape(&shape, true);
                let vol_rel_err = match (metrics.volume, occt_volume) {
                    (Some(r), Some(o)) if o.abs() > 0.0 => Some((r - o).abs() / o.abs()),
                    _ => None,
                };
                let area_rel_err = match (metrics.area, occt_area) {
                    (Some(r), Some(o)) if o.abs() > 0.0 => Some((r - o).abs() / o.abs()),
                    _ => None,
                };
                let bbox_max_err = match (
                    metrics.bbox,
                    occt.and_then(|v| v.get("bbox")).and_then(|v| v.as_array()),
                ) {
                    (Some(rb), Some(ob)) if ob.len() == 6 => {
                        let mut mx = 0.0_f64;
                        for (i, ov) in ob.iter().enumerate() {
                            if let Some(o) = ov.as_f64() {
                                mx = mx.max((rb[i] - o).abs());
                            }
                        }
                        Some(mx)
                    }
                    _ => None,
                };
                let topo_match = match (occt_faces, occt_edges) {
                    (Some(f), Some(e)) => Some(metrics.counts.face == f && metrics.counts.edge == e),
                    _ => None,
                };

                let (diff_verdict, max_hausdorff, first_diff) =
                    if let Some(brep) = occt.and_then(|v| v.get("brep")).and_then(|v| v.as_str()) {
                        match read_text(brep) {
                            Ok(oshape) => {
                                let d = diff_shapes(&oshape, &shape);
                                (Some(d.verdict), Some(d.max_hausdorff), d.first_diff)
                            }
                            Err(e) => (Some("BREP_READ_ERR".to_string()), None, Some(e)),
                        }
                    } else {
                        (None, None, None)
                    };

                results.push(SuiteCaseResult {
                    name: name.to_string(),
                    rust_ms: best_ms,
                    occt_ms,
                    speedup,
                    error: None,
                    metrics: Some(metrics),
                    occt_volume,
                    occt_area,
                    occt_valid,
                    occt_faces,
                    occt_edges,
                    occt_triangles,
                    vol_rel_err,
                    area_rel_err,
                    bbox_max_err,
                    topo_match,
                    diff_verdict,
                    max_hausdorff,
                    first_diff,
                });
            }
        }
    }

    SuiteReport {
        occt_version,
        repeats: reps,
        cases: results,
    }
}

pub fn format_suite_markdown(report: &SuiteReport) -> String {
    use std::fmt::Write;
    let mut s = String::new();
    let _ = writeln!(
        s,
        "## CAD Regression Suite vs OCCT {} (best of {} runs)",
        report.occt_version, report.repeats
    );
    let _ = writeln!(s);
    let _ = writeln!(
        s,
        "| Part | Rust ms | OCCT ms | Speedup | Vol rel err | Area rel err | BBox err | F/E (R vs O) | Valid | Hausdorff | Verdict |"
    );
    let _ = writeln!(s, "|---|---:|---:|---:|---:|---:|---:|---|---|---|---|");
    for c in &report.cases {
        let om = c.occt_ms.map(|v| format!("{v:.3}")).unwrap_or_else(|| "-".to_string());
        let sp = c.speedup.map(|v| format!("{v:.2}x")).unwrap_or_else(|| "-".to_string());
        if let Some(err) = &c.error {
            let _ = writeln!(
                s,
                "| `{}` | {:.3} | {om} | {sp} | - | - | - | - | - | - | ERR: `{err}` |",
                c.name, c.rust_ms
            );
            continue;
        }
        let m = c.metrics.as_ref().unwrap();
        let vr = c.vol_rel_err.map(|v| format!("{v:.2e}")).unwrap_or_else(|| "-".to_string());
        let ar = c.area_rel_err.map(|v| format!("{v:.2e}")).unwrap_or_else(|| "-".to_string());
        let bb = c.bbox_max_err.map(|v| format!("{v:.2e}")).unwrap_or_else(|| "-".to_string());
        let fe = format!(
            "{}/{} vs {}/{}",
            m.counts.face,
            m.counts.edge,
            c.occt_faces.map(|x| x.to_string()).unwrap_or_else(|| "?".to_string()),
            c.occt_edges.map(|x| x.to_string()).unwrap_or_else(|| "?".to_string())
        );
        let val = m
            .valid
            .map(|v| if v { "yes" } else { "NO" })
            .unwrap_or("?");
        let hd = c
            .max_hausdorff
            .map(|v| format!("{v:.2e}"))
            .unwrap_or_else(|| "-".to_string());
        let verd = c.diff_verdict.as_deref().unwrap_or("-");
        let _ = writeln!(
            s,
            "| `{}` | {:.3} | {om} | {sp} | {vr} | {ar} | {bb} | {fe} | {val} | {hd} | {verd} |",
            c.name, c.rust_ms
        );
    }
    s
}
