//! Port of `BOPTools_AlgoTools` and `BOPAlgo_Tools` methods needed by
//! `BOPAlgo_{WireSplitter,ShellSplitter,BuilderFace,BuilderSolid,Builder,BOP,Section,Splitter,CellsBuilder}`
//! that are not already exported by `occt-bopds`.
//!
//! OCCT 8.0.2 sources:
//! - `ModelingAlgorithms/TKBO/BOPTools/BOPTools_AlgoTools.cxx`
//! - `ModelingAlgorithms/TKBO/BOPTools/BOPTools_AlgoTools_1.cxx`
//! - `ModelingAlgorithms/TKBO/BOPTools/BOPTools_AlgoTools_2.cxx`
//! - `ModelingAlgorithms/TKBO/BOPTools/BOPTools_AlgoTools3D.cxx`
//! - `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_Tools.cxx`
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bopds::boptools::box_tree::{BoxTree, BvhBox3};
use occt_bopds::boptools::parallel::is_simple_face;
use occt_bopds::boptools::{AlgoTools as BopdsAlgoTools, AlgoTools2D, AlgoTools3D, ConnexityBlock};
use occt_geom::geom2d::{Curve2d, GeomCurve2d, Line2d, TrimmedCurve2d};
use occt_geom::{GeomCurve, GeomSurface, HSurface, Surface};
use occt_gp::{precision, Dir, Dir2d, Lin, Pnt, Pnt2d, Vec2d, Vec3};
use occt_inttools::{Context, Tools as IntTools};
use occt_topo::brep::tool as brep_tool;
use occt_topo::{
    Builder as BRepBuilder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Solid, State,
    Vertex,
};

use crate::error::{BopAlertKind, BopReport};
use crate::shape_ext::{
    edge_vertices, first_vertex, map_shapes_and_ancestors, map_shapes_type, IndexedDataMap,
    IndexedSet, OrientedShapeKey, ShapeExt, ShapeKey,
};

// ---------------------------------------------------------------------------
// Dimension & compound helpers (BOPTools_AlgoTools_2.cxx)
// ---------------------------------------------------------------------------

/// `BOPTools_AlgoTools::TreatCompound`.
pub fn treat_compound(s: &Shape, out: &mut Vec<Shape>, fence: Option<&mut HashSet<ShapeKey>>) {
    if s.is_null() {
        return;
    }
    if s.shape_type() != ShapeEnum::Compound {
        let should_add = match fence {
            Some(f) => f.insert(ShapeKey(s.clone())),
            None => true,
        };
        if should_add {
            out.push(s.clone());
        }
        return;
    }
    let mut it = occt_topo::topods::Iterator::new(s, true, true);
    match fence {
        Some(f) => {
            while it.more() {
                treat_compound(it.value(), out, Some(f));
                it.next();
            }
        }
        None => {
            while it.more() {
                treat_compound(it.value(), out, None);
                it.next();
            }
        }
    }
}

fn single_dimension(s: &Shape) -> i32 {
    match s.shape_type() {
        ShapeEnum::Vertex => 0,
        ShapeEnum::Edge | ShapeEnum::Wire => 1,
        ShapeEnum::Face | ShapeEnum::Shell => 2,
        ShapeEnum::Solid | ShapeEnum::CompSolid => 3,
        _ => -1,
    }
}

/// `BOPTools_AlgoTools::Dimensions`.
pub fn dimensions(s: &Shape) -> (i32, i32) {
    let d = single_dimension(s);
    if d >= 0 {
        return (d, d);
    }
    let mut ls = Vec::new();
    let mut fence = HashSet::new();
    treat_compound(s, &mut ls, Some(&mut fence));
    if ls.is_empty() {
        return (-1, -1);
    }
    let mut dmin = 3;
    let mut dmax = 0;
    for item in &ls {
        let di = single_dimension(item);
        if di < dmin {
            dmin = di;
        }
        if di > dmax {
            dmax = di;
        }
    }
    (dmin, dmax)
}

/// `BOPTools_AlgoTools::Dimension`.
pub fn dimension(s: &Shape) -> i32 {
    let (dmin, dmax) = dimensions(s);
    if dmin == dmax { dmin } else { -1 }
}

/// `BOPTools_AlgoTools::MakeContainer`.
pub fn make_container(t: ShapeEnum) -> Shape {
    let bb = BRepBuilder;
    match t {
        ShapeEnum::Compound => bb.make_compound().into_shape(),
        ShapeEnum::CompSolid => bb.make_compsolid().into_shape(),
        ShapeEnum::Solid => bb.make_solid().into_shape(),
        ShapeEnum::Shell => bb.make_shell().into_shape(),
        ShapeEnum::Wire => bb.make_wire().into_shape(),
        _ => Shape::default(),
    }
}

// ---------------------------------------------------------------------------
// Connexity blocks (BOPTools_AlgoTools.cxx)
// ---------------------------------------------------------------------------

/// `BOPTools_AlgoTools::MakeConnexityBlocks` (returns list of element lists + connection map).
pub fn make_connexity_blocks_raw(
    s: &Shape,
    conn_type: ShapeEnum,
    elem_type: ShapeEnum,
) -> (Vec<Vec<Shape>>, IndexedDataMap<ShapeKey, Vec<Shape>>) {
    let mut conn_map: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
    map_shapes_and_ancestors(s, conn_type, elem_type, &mut conn_map);

    let mut blocks: Vec<Vec<Shape>> = Vec::new();
    let mut fence: HashSet<ShapeKey> = HashSet::new();

    let mut exp = Explorer::find(s, elem_type);
    while exp.more() {
        let start = exp.current().clone();
        exp.next();
        if !fence.insert(ShapeKey(start.clone())) {
            continue;
        }
        let mut block = vec![start];
        let mut idx = 0;
        while idx < block.len() {
            let s1 = block[idx].clone();
            idx += 1;
            let mut exp_ss = Explorer::find(&s1, conn_type);
            while exp_ss.more() {
                let sub = exp_ss.current();
                if let Some(ancestors) = conn_map.get(&ShapeKey(sub.clone())) {
                    for s2 in ancestors {
                        if fence.insert(ShapeKey(s2.clone())) {
                            block.push(s2.clone());
                        }
                    }
                }
                exp_ss.next();
            }
        }
        blocks.push(block);
    }
    (blocks, conn_map)
}

/// `BOPTools_AlgoTools::MakeConnexityBlocks` (returns list of `Compound` blocks).
pub fn make_connexity_blocks_compounds(
    s: &Shape,
    conn_type: ShapeEnum,
    elem_type: ShapeEnum,
) -> Vec<Shape> {
    let (blocks, _) = make_connexity_blocks_raw(s, conn_type, elem_type);
    let bb = BRepBuilder;
    blocks
        .into_iter()
        .map(|lb| {
            let c = bb.make_compound().into_shape();
            for item in &lb {
                let _ = bb.add(&c, item);
            }
            c
        })
        .collect()
}

/// `BOPTools_AlgoTools::MakeConnexityBlocks` (from list of shapes into `ConnexityBlock`s).
pub fn make_connexity_blocks(
    ls: &[Shape],
    conn_type: ShapeEnum,
    elem_type: ShapeEnum,
) -> Vec<ConnexityBlock> {
    let bb = BRepBuilder;
    let c_start = bb.make_compound().into_shape();
    let mut fence: HashSet<ShapeKey> = HashSet::new();
    let mut non_regular: HashSet<ShapeKey> = HashSet::new();

    for s in ls {
        let key = ShapeKey(s.clone());
        if fence.insert(key.clone()) {
            let _ = bb.add(&c_start, s);
        } else {
            non_regular.insert(key);
        }
    }

    let (blocks, conn_map) = make_connexity_blocks_raw(&c_start, conn_type, elem_type);
    let mut out = Vec::with_capacity(blocks.len());

    for block in blocks {
        let mut cb = ConnexityBlock::new();
        let mut regular = true;
        for s in block {
            if non_regular.contains(&ShapeKey(s.clone())) {
                regular = false;
                cb.change_shapes()
                    .push(s.oriented_shape(Orientation::Forward));
                cb.change_shapes()
                    .push(s.oriented_shape(Orientation::Reversed));
            } else {
                if regular {
                    let mut exp = Explorer::find(&s, conn_type);
                    while exp.more() && regular {
                        let cnt = conn_map
                            .get(&ShapeKey(exp.current().clone()))
                            .map(|v| v.len())
                            .unwrap_or(0);
                        regular = cnt == 2;
                        exp.next();
                    }
                }
                cb.change_shapes().push(s);
            }
        }
        cb.set_regular(regular);
        out.push(cb);
    }

    out
}

// ---------------------------------------------------------------------------
// Wire & Shell orientation (BOPTools_AlgoTools.cxx)
// ---------------------------------------------------------------------------

/// `BOPTools_AlgoTools::OrientEdgesOnWire`.
pub fn orient_edges_on_wire(wire: &mut Shape) {
    let mut ve_map: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
    map_shapes_and_ancestors(wire, ShapeEnum::Vertex, ShapeEnum::Edge, &mut ve_map);
    if ve_map.is_empty() {
        return;
    }

    let bb = BRepBuilder;
    let new_wire = bb.make_wire().into_shape();
    let mut fence: HashSet<OrientedShapeKey> = HashSet::new();

    for child in wire.children(true, true) {
        let Some(ec) = child.as_edge() else {
            continue;
        };
        if !fence.insert(OrientedShapeKey(child.clone())) {
            continue;
        }
        let _ = bb.add(&new_wire, &child);

        let (Some(v1), Some(v2)) = edge_vertices(&ec, true) else {
            continue;
        };
        if v1.as_shape().is_same(v2.as_shape()) {
            continue;
        }

        for i in 0..2 {
            let mut vc = if i == 0 {
                v1.as_shape().clone()
            } else {
                v2.as_shape().clone()
            };
            loop {
                let Some(le) = ve_map.get(&ShapeKey(vc.clone())) else {
                    break;
                };
                if le.len() != 2 {
                    break;
                }
                let mut stop = true;
                for en_s in le {
                    if fence.contains(&OrientedShapeKey(en_s.clone())) {
                        continue;
                    }
                    let Some(en) = en_s.as_edge() else {
                        continue;
                    };
                    let (Some(vn1), Some(vn2)) = edge_vertices(&en, true) else {
                        continue;
                    };
                    if vn1.as_shape().is_same(vn2.as_shape()) {
                        break;
                    }
                    if (i == 0 && vc.is_same(vn2.as_shape()))
                        || (i == 1 && vc.is_same(vn1.as_shape()))
                    {
                        let _ = bb.add(&new_wire, en_s);
                    } else {
                        let _ = bb.add(&new_wire, &en_s.reversed_shape());
                    }
                    fence.insert(OrientedShapeKey(en_s.clone()));
                    vc = if vc.is_same(vn1.as_shape()) {
                        vn2.as_shape().clone()
                    } else {
                        vn1.as_shape().clone()
                    };
                    stop = false;
                    break;
                }
                if stop {
                    break;
                }
            }
        }
    }

    *wire = new_wire;
}

/// `BOPTools_AlgoTools::OrientFacesOnShell`.
pub fn orient_faces_on_shell(shell: &mut Shape) {
    let bb = BRepBuilder;
    let new_shell = make_container(ShapeEnum::Shell);

    // Map each edge -> deduplicated list of (face, edge_orientation_in_original_face) in O(E).
    let mut ef_map: IndexedDataMap<ShapeKey, Vec<(Shape, Orientation)>> = IndexedDataMap::new();
    let mut exp_f = Explorer::find(shell, ShapeEnum::Face);
    while exp_f.more() {
        let f = exp_f.current().clone();
        exp_f.next();
        let mut seen_e: HashSet<ShapeKey> = HashSet::new();
        let mut exp_e = Explorer::find(&f, ShapeEnum::Edge);
        while exp_e.more() {
            let es = exp_e.current();
            let ek = ShapeKey(es.clone());
            if seen_e.insert(ek.clone()) {
                ef_map
                    .entry_or_default(ek)
                    .push((f.clone(), es.orientation()));
            }
            exp_e.next();
        }
    }

    let n_e = ef_map.len();
    let mut processed: IndexedSet<ShapeKey> = IndexedSet::new();
    let mut flipped: HashSet<ShapeKey> = HashSet::new();

    for i in 0..n_e {
        let (ek, lf) = ef_map.get_index(i).unwrap();
        let Some(e) = ek.0.as_edge() else {
            continue;
        };
        if brep_tool::degenerated(&e) {
            continue;
        }
        if lf.len() != 2 {
            continue;
        }
        let (mut f1, raw_or1) = lf[0].clone();
        let (mut f2, raw_or2) = lf[1].clone();
        let fk1 = ShapeKey(f1.clone());
        let fk2 = ShapeKey(f2.clone());
        let p1 = processed.contains(&fk1);
        let p2 = processed.contains(&fk2);
        if p1 && p2 {
            continue;
        }
        let p1_now = if !p1 && !p2 {
            processed.add(fk1.clone());
            let _ = bb.add(&new_shell, &f1);
            true
        } else {
            p1
        };

        let or1 = if flipped.contains(&fk1) {
            raw_or1.reverse()
        } else {
            raw_or1
        };
        let or2 = if flipped.contains(&fk2) {
            raw_or2.reverse()
        } else {
            raw_or2
        };

        if p1_now && !p2 {
            if or1 == or2 {
                if let (Some(ff1), Some(ff2)) = (f1.as_face(), f2.as_face()) {
                    if !brep_tool::is_closed_on_face(&e, &ff1)
                        && !brep_tool::is_closed_on_face(&e, &ff2)
                    {
                        f2.reverse();
                        flipped.insert(fk2.clone());
                    }
                }
            }
            processed.add(fk2);
            let _ = bb.add(&new_shell, &f2);
        } else if !p1_now && p2 {
            if or1 == or2 {
                if let (Some(ff1), Some(ff2)) = (f1.as_face(), f2.as_face()) {
                    if !brep_tool::is_closed_on_face(&e, &ff1)
                        && !brep_tool::is_closed_on_face(&e, &ff2)
                    {
                        f1.reverse();
                        flipped.insert(fk1.clone());
                    }
                }
            }
            processed.add(fk1);
            let _ = bb.add(&new_shell, &f1);
        }
    }

    for i in 0..n_e {
        let (ek, lf) = ef_map.get_index(i).unwrap();
        let Some(e) = ek.0.as_edge() else {
            continue;
        };
        if brep_tool::degenerated(&e) {
            continue;
        }
        if lf.len() != 2 {
            for (f, _) in lf {
                if !processed.contains(&ShapeKey(f.clone())) {
                    processed.add(ShapeKey(f.clone()));
                    let _ = bb.add(&new_shell, f);
                }
            }
        }
    }

    *shell = new_shell;
}

// ---------------------------------------------------------------------------
// Point-in-face & Point-near-edge (BOPTools_AlgoTools3D.cxx)
// ---------------------------------------------------------------------------

/// Finds an interior point on `face` (mirroring `BOPTools_AlgoTools3D::PointInFace`).
///
/// Uses `AlgoTools3D::point_near_edge_step` along non-degenerated edges first? No,
/// first probes a scanline grid inside UV bounds via `IntTools_FClass2d` (matching
/// OCCT's hatcher strategy), then falls back to `point_near_edge`.
pub fn point_in_face(face: &Face, ctx: &mut Context) -> Option<(Pnt, Pnt2d)> {
    let (surf_opt, loc) = brep_tool::surface(face);
    let surf = surf_opt?;
    let (u_min, u_max, v_min, v_max) = ctx.uv_bounds(face).ok()?;
    if !u_min.is_finite() || !u_max.is_finite() || !v_min.is_finite() || !v_max.is_finite() {
        return None;
    }
    let du = u_max - u_min;
    let dv = v_max - v_min;
    if du <= 0.0 || dv <= 0.0 {
        return None;
    }

    // Try center and deterministic interior grid points using FClass2d.
    let fclass = ctx.fclass2d(face).ok()?;
    let candidates: &[(f64, f64)] = &[
        (0.5, 0.5),
        (0.43213918, 0.5),
        (0.5, 0.43213918),
        (0.25, 0.25),
        (0.75, 0.25),
        (0.25, 0.75),
        (0.75, 0.75),
    ];
    for &(fu, fv) in candidates {
        let p2d = Pnt2d::new(u_min + fu * du, v_min + fv * dv);
        if matches!(fclass.perform(&p2d), Ok(State::In)) {
            if let Ok(mut p3d) = surf.value(p2d.x(), p2d.y()) {
                if !loc.is_identity() {
                    p3d.transform(loc.transformation());
                }
                return Some((p3d, p2d));
            }
        }
    }

    // Broader deterministic grid.
    for iy in 1..10 {
        let v = v_min + (iy as f64) * 0.1 * dv;
        for ix in 1..10 {
            let u = u_min + (ix as f64) * 0.1 * du;
            let p2d = Pnt2d::new(u, v);
            if matches!(fclass.perform(&p2d), Ok(State::In)) {
                if let Ok(mut p3d) = surf.value(u, v) {
                    if !loc.is_identity() {
                        p3d.transform(loc.transformation());
                    }
                    return Some((p3d, p2d));
                }
            }
        }
    }

    // Fallback: near an edge.
    let mut exp = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        if let Some(e) = exp.current().as_edge() {
            if !brep_tool::degenerated(&e) {
                if let Some((p2d, p3d)) = point_near_edge(&e, face, ctx) {
                    return Some((p3d, p2d));
                }
            }
        }
        exp.next();
    }
    None
}

/// Finds a point inside `face` near `edge` (mirroring `BOPTools_AlgoTools3D::PointNearEdge`).
pub fn point_near_edge(edge: &Edge, face: &Face, ctx: &mut Context) -> Option<(Pnt2d, Pnt)> {
    let (_c2d, f, l, _) = AlgoTools2D::curve_on_surface(edge, face, ctx).ok()?;
    let t = AlgoTools2D::intermediate_point(f, l);
    let step = AlgoTools3D::min_step_in_2d();
    AlgoTools3D::point_near_edge_step(edge, face, t, step)
        .ok()
        .flatten()
}

/// `BOPTools_AlgoTools3D::DoSplitSEAMOnFace(e_origin, e_split, face)`.
pub fn do_split_seam_on_face_origin(e_orig: &Edge, e_split: &Edge, face: &Face) -> bool {
    if !brep_tool::is_closed_on_face(e_orig, face) {
        return false;
    }
    if brep_tool::is_closed_on_face(e_split, face) {
        return true;
    }
    let e_sp_fwd = e_split
        .as_shape()
        .oriented_shape(Orientation::Forward)
        .as_edge()
        .unwrap();
    let f_fwd = face
        .as_shape()
        .oriented_shape(Orientation::Forward)
        .as_face()
        .unwrap();
    let (Some(c2d_sp), ts1, ts2, _) = brep_tool::curve_on_surface(&e_sp_fwd, &f_fwd) else {
        return false;
    };

    let e_orig_fwd = e_orig
        .as_shape()
        .oriented_shape(Orientation::Forward)
        .as_edge()
        .unwrap();
    let e_orig_rev = e_orig
        .as_shape()
        .oriented_shape(Orientation::Reversed)
        .as_edge()
        .unwrap();
    let (Some(c2d_1), t1, t2, _) = brep_tool::curve_on_surface(&e_orig_fwd, &f_fwd) else {
        return false;
    };
    let (Some(c2d_2), _, _, _) = brep_tool::curve_on_surface(&e_orig_rev, &f_fwd) else {
        return false;
    };

    let t = AlgoTools2D::intermediate_point(ts1, ts2);
    let Ok(d1_sp) = c2d_sp.d1(t) else {
        return false;
    };
    let (p_mid, v_tgt) = (d1_sp.p, d1_sp.d1);

    let (d1, u1) = project_pnt2d_on_curve(&p_mid, &c2d_1, t1, t2);
    let (d2, u2) = project_pnt2d_on_curve(&p_mid, &c2d_2, t1, t2);
    if !d1.is_finite() && !d2.is_finite() {
        return false;
    }
    if d1 > precision::p_confusion() && d2 > precision::p_confusion() {
        return false;
    }

    let (new_pnt, v_tgt_orig) = if d1 < d2 {
        let Ok(np) = c2d_2.value(u1) else {
            return false;
        };
        let Ok(d1o) = c2d_1.d1(u1) else {
            return false;
        };
        (np, d1o.d1)
    } else {
        let Ok(np) = c2d_1.value(u2) else {
            return false;
        };
        let Ok(d1o) = c2d_2.d1(u2) else {
            return false;
        };
        (np, d1o.d1)
    };

    let Ok(c1) = TrimmedCurve2d::new(c2d_sp.clone(), ts1, ts2, true, true) else {
        return false;
    };
    let mut c2_base = (*c2d_sp).clone();
    let tr = Vec2d::from_points(&p_mid, &new_pnt);
    let _ = c2_base.translate(&tr);
    let Ok(c2) = TrimmedCurve2d::new(std::sync::Arc::new(c2_base), ts1, ts2, true, true) else {
        return false;
    };
    let h1 = std::sync::Arc::new(Curve2d::Trimmed(c1));
    let h2 = std::sync::Arc::new(Curve2d::Trimmed(c2));

    let same_dir = v_tgt.dot(&v_tgt_orig) > 0.0;
    let tol = brep_tool::tolerance_edge(&e_sp_fwd);
    let bb = BRepBuilder;
    let (first_c, second_c) = if (d1 < d2) == same_dir {
        (h1, h2)
    } else {
        (h2, h1)
    };
    bb.update_edge_pcurves_face(&e_sp_fwd, Some(first_c), Some(second_c), &f_fwd, tol)
        .is_ok()
}

fn project_pnt2d_on_curve(p: &Pnt2d, c: &occt_geom::geom2d::HCurve2d, t1: f64, t2: f64) -> (f64, f64) {
    let mut best_d = f64::INFINITY;
    let mut best_u = t1;
    let n = 64;
    for i in 0..=n {
        let u = t1 + (t2 - t1) * (i as f64) / (n as f64);
        if let Ok(q) = c.value(u) {
            let d = p.distance(&q);
            if d < best_d {
                best_d = d;
                best_u = u;
            }
        }
    }
    // Golden-section refine
    let step = (t2 - t1) / (n as f64);
    let mut a = (best_u - step).max(t1);
    let mut b = (best_u + step).min(t2);
    for _ in 0..40 {
        let m1 = a + (b - a) * 0.3819660112501051;
        let m2 = b - (b - a) * 0.3819660112501051;
        let d1 = c.value(m1).map(|q| p.distance(&q)).unwrap_or(f64::INFINITY);
        let d2 = c.value(m2).map(|q| p.distance(&q)).unwrap_or(f64::INFINITY);
        if d1 < d2 {
            b = m2;
            if d1 < best_d {
                best_d = d1;
                best_u = m1;
            }
        } else {
            a = m1;
            if d2 < best_d {
                best_d = d2;
                best_u = m2;
            }
        }
    }
    (best_d, best_u)
}

// ---------------------------------------------------------------------------
// Classification helpers (BOPTools_AlgoTools.cxx)
// ---------------------------------------------------------------------------

/// `BOPTools_AlgoTools::ComputeState(gp_Pnt, Solid, tol, ctx)`.
pub fn compute_state_pnt(p: &Pnt, ref_solid: &Solid, tol: f64, ctx: &mut Context) -> State {
    let Ok(sc) = ctx.solid_classifier(ref_solid) else {
        return State::Unknown;
    };
    if sc.perform(p, tol).is_err() {
        return State::Unknown;
    }
    sc.state()
}

/// `BOPTools_AlgoTools::ComputeState(Vertex, Solid, tol, ctx)`.
pub fn compute_state_vertex(v: &Vertex, ref_solid: &Solid, tol: f64, ctx: &mut Context) -> State {
    let p = brep_tool::pnt(v);
    compute_state_pnt(&p, ref_solid, tol, ctx)
}

/// `BOPTools_AlgoTools::ComputeState(Edge, Solid, tol, ctx)`.
pub fn compute_state_edge(e: &Edge, ref_solid: &Solid, tol: f64, ctx: &mut Context) -> State {
    let (c3d_opt, loc, t1, t2) = brep_tool::curve(e);
    let p3d = match c3d_opt {
        None => {
            let Some(v) = first_vertex(e) else {
                return State::Unknown;
            };
            brep_tool::pnt(&v)
        }
        Some(c3d) => {
            let f_inf = precision::is_negative_infinite(t1);
            let l_inf = precision::is_positive_infinite(t2);
            let t = if f_inf && !l_inf {
                t2 - 10.0
            } else if !f_inf && l_inf {
                t1 + 10.0
            } else if f_inf && l_inf {
                0.0
            } else {
                IntTools::intermediate_point(t1, t2)
            };
            let Ok(mut p) = c3d.value(t) else {
                return State::Unknown;
            };
            if !loc.is_identity() {
                p.transform(loc.transformation());
            }
            p
        }
    };
    compute_state_pnt(&p3d, ref_solid, tol, ctx)
}

/// `BOPTools_AlgoTools::ComputeState(Face, Solid, tol, bounds, ctx)`.
pub fn compute_state_face(
    f: &Face,
    ref_solid: &Solid,
    tol: f64,
    bounds: &IndexedSet<ShapeKey>,
    ctx: &mut Context,
) -> State {
    let mut exp = Explorer::find(f.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        let es = exp.current();
        if let Some(e) = es.as_edge() {
            if !brep_tool::degenerated(&e) && !bounds.contains(&ShapeKey(es.clone())) {
                return compute_state_edge(&e, ref_solid, tol, ctx);
            }
        }
        exp.next();
    }

    if let Some((p3d, _)) = point_in_face(f, ctx) {
        return compute_state_pnt(&p3d, ref_solid, tol, ctx);
    }
    State::Unknown
}

/// `BOPTools_AlgoTools::ComputeStateByOnePoint`.
pub fn compute_state_by_one_point(
    s: &Shape,
    ref_solid: &Solid,
    tol: f64,
    ctx: &mut Context,
) -> State {
    match s.shape_type() {
        ShapeEnum::Vertex => s
            .as_vertex()
            .map(|v| compute_state_vertex(&v, ref_solid, tol, ctx))
            .unwrap_or(State::Unknown),
        ShapeEnum::Edge => s
            .as_edge()
            .map(|e| compute_state_edge(&e, ref_solid, tol, ctx))
            .unwrap_or(State::Unknown),
        ShapeEnum::Face => {
            let mut bounds = IndexedSet::new();
            map_shapes_type(ref_solid.as_shape(), ShapeEnum::Edge, &mut bounds);
            s.as_face()
                .map(|f| compute_state_face(&f, ref_solid, tol, &bounds, ctx))
                .unwrap_or(State::Unknown)
        }
        _ => {
            let it = occt_topo::topods::Iterator::new(s, true, true);
            if it.more() {
                // Note OCCT quirk: ignores return value in default branch; here we stay faithful?
                // Actually Wait: in BOPTools_AlgoTools.cxx:650 it forgets `aState =`, returning UNKNOWN.
                // Let's check: only used on VERTEX/EDGE/FACE in Builder/BOP. Return Unknown to be faithful.
                let _ = compute_state_by_one_point(it.value(), ref_solid, tol, ctx);
            }
            State::Unknown
        }
    }
}

/// `BOPTools_AlgoTools::GetEdgeOff`.
pub fn get_edge_off(e1: &Edge, f2: &Face) -> Option<Edge> {
    let or1c = e1.as_shape().orientation().reverse();
    let mut exp = Explorer::find(f2.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        let cur = exp.current();
        if cur.is_same(e1.as_shape()) && cur.orientation() == or1c {
            return cur.as_edge();
        }
        exp.next();
    }
    None
}

fn angle_with_ref(d1: &Dir, d2: &Dir, d_ref: &Dir) -> f64 {
    let mut beta = d1.angle(d2);
    let mut cross = d1.xyz();
    cross.cross(d2.xyz());
    let sc = d_ref.xyz().dot(cross);
    if sc < 0.0 {
        beta = -beta;
    }
    beta
}

fn min_step_3d(
    e1: &Edge,
    f1: &Face,
    lcs: &[(Edge, Face)],
    p: &Pnt,
    ctx: &mut Context,
) -> (f64, bool) {
    // the current pair of edge/face is checked as well
    let mut all: Vec<&Face> = lcs.iter().map(|(_, f)| f).collect();
    all.push(f1);

    let tol_e = brep_tool::tolerance_edge(e1);
    let mut dt_max = -1.0_f64;
    let mut dt_min = 5.0e-6_f64;
    for f in &all {
        let dt = 2.0 * (tol_e + brep_tool::tolerance_face(f));
        if dt > dt_max {
            dt_max = dt;
        }
        // try to compute the minimal 3D step
        let Ok(bas) = ctx.surface_adaptor(f) else {
            continue;
        };
        let r = match bas.get_type() {
            occt_geom::SurfaceType::Cylinder => bas.cylinder().map(|c| c.radius()).unwrap_or(0.0),
            occt_geom::SurfaceType::Cone => bas.cone().map(|c| Lin::new(*c.axis()).distance(p)).unwrap_or(0.0),
            occt_geom::SurfaceType::Sphere => {
                dt_min = dt_min.max(5.0e-4);
                bas.sphere().map(|s| s.radius()).unwrap_or(0.0)
            }
            occt_geom::SurfaceType::Torus => bas.torus().map(|t| t.major_radius()).unwrap_or(0.0),
            _ => {
                dt_min = dt_min.max(5.0e-4);
                0.0
            }
        };
        if r > 100.0 {
            let d = 10.0 * precision::p_confusion();
            dt_min = dt_min.max((d * d + 2.0 * d * r).sqrt());
        }
    }
    if dt_max < dt_min {
        dt_max = dt_min;
    }

    // check if the computed 3D step is too big for any of the faces in the list
    let mut small_faces = false;
    for f in &all {
        let Ok((u_min, u_max, v_min, v_max)) = ctx.uv_bounds(f) else {
            continue;
        };
        let Ok(bas) = ctx.surface_adaptor(f) else {
            continue;
        };
        let du = u_max - u_min;
        if du > 0.0 && 2.0 * bas.u_resolution(dt_max) > du {
            small_faces = true;
            break;
        }
        let dv = v_max - v_min;
        if dv > 0.0 && 2.0 * bas.v_resolution(dt_max) > dv {
            small_faces = true;
            break;
        }
    }
    (dt_max, small_faces)
}

#[inline]
fn project_onto_plane(pt: &Pnt, pl_orig: &Pnt, pl_norm: &Dir) -> Pnt {
    let v = Vec3::from_points(pl_orig, pt);
    let d = v.x() * pl_norm.x() + v.y() * pl_norm.y() + v.z() * pl_norm.z();
    Pnt::new(
        pt.x() - d * pl_norm.x(),
        pt.y() - d * pl_norm.y(),
        pt.z() - d * pl_norm.z(),
    )
}

fn get_face_dir(
    e: &Edge,
    f: &Face,
    p: &Pnt,
    t: f64,
    d_tgt: &Dir,
    small_faces: bool,
    ctx: &mut Context,
    pl_orig: &Pnt,
    pl_norm: &Dir,
    dt: f64,
) -> Option<(Dir, Dir, bool)> {
    // Analytic fast path for Planes and axial-ruling Cylinders: compute normal directly
    // from the surface geometry without pcurve lookup or ExtPS projection.
    if !small_faces {
        let (surf_opt, loc) = brep_tool::surface(f);
        if let Some(ref s) = surf_opt {
            match s.as_ref() {
                Surface::Plane(pl) => {
                    let ax = pl.position();
                    let mut n = Vec3::from_dir(ax.x_direction())
                        .crossed(&Vec3::from_dir(ax.y_direction()));
                    if !loc.is_identity() {
                        n.transform(loc.transformation());
                    }
                    let mut dn = Dir::from_xyz(n.xyz()).ok()?;
                    if f.as_shape().orientation() == Orientation::Reversed {
                        dn.reverse();
                    }
                    let mut db_xyz = dn.xyz();
                    db_xyz.cross(d_tgt.xyz());
                    let db = Dir::from_xyz(db_xyz).ok()?;
                    return Some((dn, db, true));
                }
                Surface::Cylinder(cyl) => {
                    let ax = cyl.position();
                    let (orig, z_dir) = if loc.is_identity() {
                        (*ax.location(), *ax.direction())
                    } else {
                        let tr = loc.transformation();
                        (ax.location().transformed(tr), ax.direction().transformed(tr))
                    };
                    let v = Vec3::from_points(&orig, p);
                    let zv = Vec3::from_dir(&z_dir);
                    let rad = v.subtracted(&zv.multiplied(v.dot(&zv)));
                    if rad.square_magnitude() > precision::square_confusion() {
                        let mut dn = Dir::from_xyz(rad.xyz()).ok()?;
                        if !ax.direct() {
                            dn.reverse();
                        }
                        if f.as_shape().orientation() == Orientation::Reversed {
                            dn.reverse();
                        }
                        let mut db_xyz = dn.xyz();
                        db_xyz.cross(d_tgt.xyz());
                        if let Ok(db) = Dir::from_xyz(db_xyz) {
                            if db.dot(&z_dir).abs() > 1.0 - 1.0e-12 {
                                return Some((dn, db, true));
                            }
                        }
                    }
                }
                _ => {}
            }
        }
    }

    let mut dn = AlgoTools3D::get_normal_to_face_on_edge_at(e, f, t, ctx).ok()?;
    if f.as_shape().orientation() == Orientation::Reversed {
        dn.reverse();
    }
    let tol_e = brep_tool::tolerance_edge(e);
    let mut db_xyz = dn.xyz();
    db_xyz.cross(d_tgt.xyz());
    let mut db = Dir::from_xyz(db_xyz).ok()?;

    let mut found = false;
    if !small_faces {
        if let Some(new_db) = find_point_in_face(f, p, &db, ctx, pl_orig, pl_norm, dt, tol_e) {
            db = new_db;
            found = true;
        }
    }
    if !found {
        let step = AlgoTools3D::min_step_in_2d();
        if let Ok(Some((_, px))) = AlgoTools3D::point_near_edge_step(e, f, t, step) {
            let px_pl = project_onto_plane(&px, pl_orig, pl_norm);
            let v = Vec3::from_points(p, &px_pl);
            if let Ok(nd) = Dir::from_xyz(v.xyz()) {
                db = nd;
                found = true;
            }
        }
    }
    Some((dn, db, found))
}

fn find_point_in_face(
    f: &Face,
    p: &Pnt,
    db_init: &Dir,
    ctx: &mut Context,
    pl_orig: &Pnt,
    pl_norm: &Dir,
    dt: f64,
    tol_e: f64,
) -> Option<Dir> {
    let mut d_tol = precision::angular();
    let pm = p.xyz().modulus();
    if pm > 1000.0 {
        d_tol = 5.0e-16 * pm;
    }
    let eps = precision::square_confusion();
    let mut db = *db_init;

    let (_, _, _, p_near) = ctx.project_point_on_face(p, f).ok()??;
    let mut ps = project_onto_plane(&p_near, pl_orig, pl_norm);

    let p_shifted = Pnt::from_xyz(ps.xyz() + db.xyz() * (2.0 * tol_e));
    let (_, _, _, p_near2) = ctx.project_point_on_face(&p_shifted, f).ok()??;
    ps = project_onto_plane(&p_near2, pl_orig, pl_norm);

    let mut nb_it = 15;
    let mut dist;
    loop {
        let p1 = Pnt::from_xyz(ps.xyz() + db.xyz() * dt);
        let (_, _, d_cur, p_near3) = ctx.project_point_on_face(&p1, f).ok()??;
        let p_out = project_onto_plane(&p_near3, pl_orig, pl_norm);
        dist = d_cur;
        let v = Vec3::from_points(&ps, &p_out);
        if v.square_magnitude() < eps {
            return None;
        }
        db = Dir::from_xyz(v.xyz()).ok()?;
        nb_it -= 1;
        if !(dist > d_tol && nb_it > 0) {
            break;
        }
    }
    if dist < d_tol {
        Some(db)
    } else {
        None
    }
}

/// `BOPTools_AlgoTools::GetFaceOff`.
pub fn get_face_off(
    e1: &Edge,
    f1: &Face,
    lcs: &[(Edge, Face)],
    ctx: &mut Context,
) -> (bool, Option<Face>) {
    let mut angle_min = 100.0_f64;
    let two_pi = std::f64::consts::PI + std::f64::consts::PI;
    let Ok((Some(c3d), t1, t2)) = brep_tool::curve_transformed(e1) else {
        return (false, None);
    };
    let t = AlgoTools2D::intermediate_point(t1, t2);
    let Ok(px) = c3d.value(t) else {
        return (false, None);
    };
    let Ok(Some(vtgt)) = AlgoTools2D::edge_tangent(e1, t) else {
        return (false, None);
    };
    let Ok(d_tgt) = Dir::from_xyz(vtgt.xyz()) else {
        return (false, None);
    };
    let or1 = e1.as_shape().orientation();

    let (dt, small_faces) = min_step_3d(e1, f1, lcs, &px, ctx);
    let Some((dn1, dbf, _)) =
        get_face_dir(e1, f1, &px, t, &d_tgt, small_faces, ctx, &px, &d_tgt, dt)
    else {
        return (false, None);
    };
    let mut dtf_xyz = dn1.xyz();
    dtf_xyz.cross(dbf.xyz());
    let Ok(dtf) = Dir::from_xyz(dtf_xyz) else {
        return (false, None);
    };

    let angle_criteria = precision::confusion();
    let mut ret = true;
    let mut best_face: Option<Face> = None;

    for (e2, f2) in lcs {
        let d_tgt2 = if e2.as_shape().orientation() == or1 {
            d_tgt
        } else {
            let mut r = d_tgt;
            r.reverse();
            r
        };
        let (dbf2, is_comp) = match get_face_dir(
            e2,
            f2,
            &px,
            t,
            &d_tgt2,
            small_faces,
            ctx,
            &px,
            &d_tgt,
            dt,
        ) {
            Some((_, d, ok)) => (d, ok),
            None => continue,
        };
        let mut angle = angle_with_ref(&dbf, &dbf2, &dtf);
        if angle.abs() < precision::angular() {
            if f2.as_shape().is_equal(f1.as_shape()) {
                angle = std::f64::consts::PI;
            } else if f2.as_shape().is_same(f1.as_shape()) || !is_comp {
                angle = two_pi;
            }
        }
        if angle.abs() < angle_criteria || (angle - angle_min).abs() < angle_criteria {
            ret = false;
        }
        if angle < 0.0 {
            angle += two_pi;
        }
        if angle < angle_min {
            angle_min = angle;
            best_face = Some(f2.clone());
        }
    }
    (ret, best_face)
}

/// `BOPTools_AlgoTools::AreFacesSameDomain`.
pub fn are_faces_same_domain(f1: &Face, f2: &Face, ctx: &mut Context, fuzz: f64) -> bool {
    let Some((p1, _)) = point_in_face(f1, ctx) else {
        return false;
    };
    let mut tol_f1 = brep_tool::tolerance_face(f1);
    let mut tol_f2 = brep_tool::tolerance_face(f2);

    let mut tol_e_max = -1.0_f64;
    let mut exp = Explorer::find(f1.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        if let Some(e) = exp.current().as_edge() {
            if !brep_tool::degenerated(&e) {
                let te = brep_tool::tolerance_edge(&e);
                if te > tol_e_max {
                    tol_e_max = te;
                }
            }
        }
        exp.next();
    }
    if tol_e_max > tol_f1 {
        tol_f1 = tol_e_max;
    }
    if tol_e_max > tol_f2 {
        tol_f2 = tol_e_max;
    }

    let tol = tol_f1 + tol_f2 + fuzz.max(precision::confusion());
    ctx.is_valid_point_for_face(&p1, f2, tol).unwrap_or(false)
}

/// `BOPTools_AlgoTools::IsSplitToReverse` for faces.
pub fn is_split_to_reverse_face(f_sp: &Face, f_sr: &Face, ctx: &mut Context) -> (bool, i32) {
    let (s_sp_opt, loc_sp) = brep_tool::surface(f_sp);
    let (s_sr_opt, loc_sr) = brep_tool::surface(f_sr);
    let (Some(s_sp), Some(s_sr)) = (s_sp_opt, s_sr_opt) else {
        return (false, 1);
    };
    if same_surface_ptr(&s_sp, &s_sr) && loc_sp == loc_sr {
        return (f_sp.as_shape().orientation() != f_sr.as_shape().orientation(), 0);
    }

    let p_opt = point_in_face(f_sp, ctx);
    let Some((p_fsp, p2d_fsp)) = p_opt else {
        return (false, 1);
    };
    let Some(mut dn_fsp) = AlgoTools3D::get_normal_to_surface(&s_sp, p2d_fsp.x(), p2d_fsp.y())
    else {
        return (false, 2);
    };
    if !loc_sp.is_identity() {
        dn_fsp = dn_fsp.transformed(loc_sp.transformation());
    }
    if f_sp.as_shape().orientation() == Orientation::Reversed {
        dn_fsp.reverse();
    }

    if let Ok(Some((u, v, _, _))) = ctx.project_point_on_face(&p_fsp, f_sr) {
        let Some(mut dn_for) = AlgoTools3D::get_normal_to_surface(&s_sr, u, v) else {
            return (false, 4);
        };
        if !loc_sr.is_identity() {
            dn_for = dn_for.transformed(loc_sr.transformation());
        }
        if f_sr.as_shape().orientation() == Orientation::Reversed {
            dn_for.reverse();
        }
        let cos = dn_fsp.dot(&dn_for);
        return (cos < 0.0, 0);
    }
    (false, 3)
}

fn same_surface_ptr(a: &HSurface, b: &HSurface) -> bool {
    std::sync::Arc::ptr_eq(a, b)
}

/// `BOPTools_AlgoTools::IsSplitToReverse` dispatching on shape type.
pub fn is_split_to_reverse(sp: &Shape, sr: &Shape, ctx: &mut Context) -> (bool, i32) {
    match sp.shape_type() {
        ShapeEnum::Edge => {
            let (Some(esp), Some(esr)) = (sp.as_edge(), sr.as_edge()) else {
                return (false, 100);
            };
            BopdsAlgoTools::is_split_to_reverse_edge(&esp, &esr, ctx)
        }
        ShapeEnum::Face => {
            let (Some(fsp), Some(fsr)) = (sp.as_face(), sr.as_face()) else {
                return (false, 100);
            };
            is_split_to_reverse_face(&fsp, &fsr, ctx)
        }
        _ => (false, 100),
    }
}

/// `BOPTools_AlgoTools::IsSplitToReverseWithWarn`.
pub fn is_split_to_reverse_with_warn(
    split: &Shape,
    orig: &Shape,
    ctx: &mut Context,
    report: &mut BopReport,
) -> bool {
    let (rev, err) = is_split_to_reverse(split, orig, ctx);
    if err != 0 {
        let bb = BRepBuilder;
        let wc = bb.make_compound().into_shape();
        let _ = bb.add(&wc, split);
        let _ = bb.add(&wc, orig);
        report.add_warning_with_shape(BopAlertKind::UnableToOrientTheShape, wc);
    }
    rev
}

// ---------------------------------------------------------------------------
// Tolerance correction (BOPTools_AlgoTools_1.cxx)
// ---------------------------------------------------------------------------

/// `BOPTools_AlgoTools::CorrectTolerances`.
pub fn correct_tolerances(
    shape: &Shape,
    map_to_avoid: &IndexedSet<ShapeKey>,
    max_tol: f64,
    _run_parallel: bool,
) {
    let bb = BRepBuilder;
    let mut seen_edges: HashSet<ShapeKey> = HashSet::new();
    let mut exp_e = Explorer::find(shape, ShapeEnum::Edge);
    while exp_e.more() {
        let es = exp_e.current().clone();
        exp_e.next();
        let ek = ShapeKey(es.clone());
        if !seen_edges.insert(ek.clone()) || map_to_avoid.contains(&ek) {
            continue;
        }
        if let Some(e) = es.as_edge() {
            let (c3d_opt, loc_e, _, _) = brep_tool::curve(&e);
            if let Some(c3d) = c3d_opt {
                let mut it_v = occt_topo::topods::Iterator::new(&es, false, true);
                while it_v.more() {
                    if let Some(v) = it_v.value().as_vertex() {
                        if !map_to_avoid.contains(&ShapeKey(v.as_shape().clone())) {
                            if let Ok(t) = brep_tool::parameter(&v, &e) {
                                if let Ok(mut pc) = c3d.value(t) {
                                    if !loc_e.is_identity() {
                                        pc.transform(loc_e.transformation());
                                    }
                                    let pv = brep_tool::pnt(&v);
                                    let d = pv.distance(&pc);
                                    let tol_v = brep_tool::tolerance_vertex(&v);
                                    if d > tol_v && d < max_tol {
                                        let _ = bb.update_vertex_tol(&v, d);
                                    }
                                }
                            }
                        }
                    }
                    it_v.next();
                }
            }
        }
    }

    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        let fs = exp_f.current().clone();
        exp_f.next();
        let Some(f) = fs.as_face() else {
            continue;
        };
        let (Some(surf), loc_f) = brep_tool::surface(&f) else {
            continue;
        };
        let is_plane = matches!(surf.as_ref(), Surface::Plane(_));
        let mut exp_fe = Explorer::find(&fs, ShapeEnum::Edge);
        while exp_fe.more() {
            let es = exp_fe.current().clone();
            exp_fe.next();
            if map_to_avoid.contains(&ShapeKey(es.clone())) {
                continue;
            }
            if let Some(e) = es.as_edge() {
                if brep_tool::degenerated(&e) {
                    continue;
                }
                let (c3d_opt, loc_e, t1, t2) = brep_tool::curve(&e);
                let (c2d_opt, p1, p2, _) = brep_tool::curve_on_surface(&e, &f);
                if let (Some(c3d), Some(c2d)) = (c3d_opt, c2d_opt) {
                    let tol_e = brep_tool::tolerance_edge(&e);
                    let mut max_d = tol_e;
                    let n = if is_plane
                        && matches!(c3d.as_ref(), occt_geom::Curve::Line(_))
                        && matches!(c2d.as_ref(), Curve2d::Line(_))
                    {
                        1
                    } else {
                        11
                    };
                    for k in 0..=n {
                        let frac = (k as f64) / (n as f64);
                        let t3 = t1 + (t2 - t1) * frac;
                        let t2d = p1 + (p2 - p1) * frac;
                        if let (Ok(mut p3), Ok(uv)) = (c3d.value(t3), c2d.value(t2d)) {
                            if let Ok(mut ps) = surf.value(uv.x(), uv.y()) {
                                if !loc_e.is_identity() {
                                    p3.transform(loc_e.transformation());
                                }
                                if !loc_f.is_identity() {
                                    ps.transform(loc_f.transformation());
                                }
                                let d = p3.distance(&ps);
                                if d > max_d {
                                    max_d = d;
                                }
                            }
                        }
                    }
                    if max_d > tol_e && max_d < max_tol {
                        let _ = bb.update_edge_tol(&e, max_d);
                    }
                }
            }
        }
    }
}

/// `BOPTools_AlgoTools::CorrectShapeTolerances`: enforce `tol(V) >= tol(E) >= tol(F)`.
pub fn correct_shape_tolerances(
    shape: &Shape,
    map_to_avoid: &IndexedSet<ShapeKey>,
    _run_parallel: bool,
) {
    let bb = BRepBuilder;
    let mut seen_edges: HashSet<ShapeKey> = HashSet::new();
    let mut exp_e = Explorer::find(shape, ShapeEnum::Edge);
    while exp_e.more() {
        let es = exp_e.current().clone();
        exp_e.next();
        if !seen_edges.insert(ShapeKey(es.clone())) {
            continue;
        }
        if let Some(e) = es.as_edge() {
            let tol_e = brep_tool::tolerance_edge(&e);
            let mut it_v = occt_topo::topods::Iterator::new(&es, false, true);
            while it_v.more() {
                let vs = it_v.value();
                if !map_to_avoid.contains(&ShapeKey(vs.clone())) {
                    if let Some(v) = vs.as_vertex() {
                        if brep_tool::tolerance_vertex(&v) < tol_e {
                            let _ = bb.update_vertex_tol(&v, tol_e);
                        }
                    }
                }
                it_v.next();
            }
        }
    }
    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        let fs = exp_f.current().clone();
        exp_f.next();
        if let Some(f) = fs.as_face() {
            let tol_f = brep_tool::tolerance_face(&f);
            let mut exp_fe = Explorer::find(&fs, ShapeEnum::Edge);
            while exp_fe.more() {
                let es = exp_fe.current().clone();
                exp_fe.next();
                if !map_to_avoid.contains(&ShapeKey(es.clone())) {
                    if let Some(e) = es.as_edge() {
                        if brep_tool::tolerance_edge(&e) < tol_f {
                            let _ = bb.update_edge_tol(&e, tol_f);
                        }
                    }
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// IsInternalFace & BOPAlgo_Tools::ClassifyFaces / FillInternals
// ---------------------------------------------------------------------------

/// `BOPTools_AlgoTools::IsInternalFace(face, edge, f1, f2, ctx)`.
pub fn is_internal_face_pair(
    face: &Face,
    edge: &Edge,
    f1: &Face,
    f2: &Face,
    ctx: &mut Context,
) -> i32 {
    let Some(e1) = BopdsAlgoTools::get_edge_on_face(edge, f1) else {
        return 2;
    };
    let e2 = if e1.as_shape().orientation() == Orientation::Internal
        || f1.as_shape().is_equal(f2.as_shape())
    {
        e1.clone()
    } else {
        let Some(found) = BopdsAlgoTools::get_edge_on_face(edge, f2) else {
            return 2;
        };
        found
    };
    is_internal_face_pair_edges(face, edge, f1, e1, f2, e2, ctx)
}

fn is_internal_face_pair_edges(
    face: &Face,
    edge: &Edge,
    f1: &Face,
    mut e1: Edge,
    f2: &Face,
    mut e2: Edge,
    ctx: &mut Context,
) -> i32 {
    if e1.as_shape().orientation() == Orientation::Internal
        || f1.as_shape().is_equal(f2.as_shape())
    {
        e2 = e1.clone();
        e1 = e1
            .as_shape()
            .oriented_shape(Orientation::Forward)
            .as_edge()
            .unwrap();
        e2 = e2
            .as_shape()
            .oriented_shape(Orientation::Reversed)
            .as_edge()
            .unwrap();
    }

    let lcs = vec![(edge.clone(), face.clone()), (e2, f2.clone())];
    let (ok, f_off) = get_face_off(&e1, f1, &lcs, ctx);
    if !ok {
        2
    } else if f_off
        .as_ref()
        .is_some_and(|fo| face.as_shape().is_equal(fo.as_shape()))
    {
        1
    } else {
        0
    }
}

/// `BOPTools_AlgoTools::IsInternalFace(face, solid, mef, tol, ctx)`.
pub fn is_internal_face(
    face: &Face,
    solid: &Solid,
    mef: &IndexedDataMap<ShapeKey, Vec<Shape>>,
    tol: f64,
    ctx: &mut Context,
) -> bool {
    is_internal_face_with_bounds(face, solid, mef, None, tol, ctx)
}

/// Departure from OCCT, here and in `is_internal_face_with_bounds`: OCCT trusts the angle test at the
/// first edge the face shares with two faces of the solid. A split face is all in or all out, so the
/// other such edges must agree; where one does not (a short edge among near-tangent faces, where the
/// directions into the faces are lost), the face is classified by a point instead.
fn is_internal_face_with_edge_map(
    face: &Face,
    solid: &Solid,
    mef_edges: &IndexedDataMap<ShapeKey, Vec<(Shape, Edge)>>,
    solid_bounds: &IndexedSet<ShapeKey>,
    tol: f64,
    ctx: &mut Context,
) -> bool {
    let mut i_ret = 0;
    let mut found_edge = false;

    let mut exp = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        let es = exp.current();
        if let Some(e) = es.as_edge() {
            if let Some(lf) = mef_edges.get(&ShapeKey(es.clone())) {
                if es.orientation() != Orientation::Internal && !brep_tool::degenerated(&e) {
                    if lf.len() == 1 && !found_edge {
                        if let Some(f1) = lf[0].0.as_face() {
                            if lf[0].1.as_shape().orientation() == Orientation::Internal {
                                i_ret = is_internal_face_pair_edges(
                                    face,
                                    &e,
                                    &f1,
                                    lf[0].1.clone(),
                                    &f1,
                                    lf[0].1.clone(),
                                    ctx,
                                );
                                found_edge = true;
                                break;
                            }
                        }
                    } else if lf.len() == 2 {
                        if let (Some(f1), Some(f2)) = (lf[0].0.as_face(), lf[1].0.as_face()) {
                            let r = is_internal_face_pair_edges(
                                face,
                                &e,
                                &f1,
                                lf[0].1.clone(),
                                &f2,
                                lf[1].1.clone(),
                                ctx,
                            );
                            match (r, found_edge) {
                                (2, _) => {}
                                (_, false) => {
                                    i_ret = r;
                                    found_edge = true;
                                }
                                (_, true) if r != i_ret => {
                                    found_edge = false;
                                    break;
                                }
                                _ => {}
                            }
                        }
                    }
                }
            }
        }
        exp.next();
    }

    if found_edge && i_ret != 2 {
        return i_ret == 1;
    }

    compute_state_face(face, solid, tol, solid_bounds, ctx) == State::In
}

fn is_internal_face_with_bounds(
    face: &Face,
    solid: &Solid,
    mef: &IndexedDataMap<ShapeKey, Vec<Shape>>,
    solid_bounds: Option<&IndexedSet<ShapeKey>>,
    tol: f64,
    ctx: &mut Context,
) -> bool {
    let mut i_ret = 0;
    let mut found_edge = false;

    let mut exp = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        let es = exp.current();
        if let Some(e) = es.as_edge() {
            if let Some(lf) = mef.get(&ShapeKey(es.clone())) {
                if es.orientation() != Orientation::Internal && !brep_tool::degenerated(&e) {
                    if lf.len() == 1 && !found_edge {
                        if let Some(f1) = lf[0].as_face() {
                            if let Some(e1) = BopdsAlgoTools::get_edge_on_face(&e, &f1) {
                                if e1.as_shape().orientation() == Orientation::Internal {
                                    i_ret = is_internal_face_pair(face, &e, &f1, &f1, ctx);
                                    found_edge = true;
                                    break;
                                }
                            }
                        }
                    } else if lf.len() == 2 {
                        if let (Some(f1), Some(f2)) = (lf[0].as_face(), lf[1].as_face()) {
                            let r = is_internal_face_pair(face, &e, &f1, &f2, ctx);
                            match (r, found_edge) {
                                (2, _) => {}
                                (_, false) => {
                                    i_ret = r;
                                    found_edge = true;
                                }
                                (_, true) if r != i_ret => {
                                    found_edge = false;
                                    break;
                                }
                                _ => {}
                            }
                        }
                    }
                }
            }
        }
        exp.next();
    }

    if found_edge && i_ret != 2 {
        return i_ret == 1;
    }

    if let Some(bounds) = solid_bounds {
        compute_state_face(face, solid, tol, bounds, ctx) == State::In
    } else {
        let mut bounds = IndexedSet::new();
        map_shapes_type(solid.as_shape(), ShapeEnum::Edge, &mut bounds);
        compute_state_face(face, solid, tol, &bounds, ctx) == State::In
    }
}

/// `BOPAlgo_Tools::ClassifyFaces`.
pub fn classify_faces(
    faces: &[Shape],
    solids: &[Shape],
    run_parallel: bool,
    ctx: &mut Context,
    shape_box_map: &HashMap<ShapeKey, BndBox>,
    solids_if: &HashMap<ShapeKey, Vec<Shape>>,
) -> IndexedDataMap<ShapeKey, Vec<Shape>> {
    let mut in_parts: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();

    // Build face boxes and BVH tree.
    let mut face_boxes: Vec<(Shape, BndBox)> = faces.iter().map(|f| (f.clone(), BndBox::new())).collect();
    occt_parallel::map_mut(run_parallel, false, &mut face_boxes, &mut (), || (), |_, _, (f, b)| {
        if let Some(known) = shape_box_map.get(&ShapeKey(f.clone())) {
            *b = *known;
        } else {
            let _ = brep_bnd_lib::add(f, b, false);
        }
    });
    let mut tree = BoxTree::with_capacity(faces.len());
    for (i, (_, bx)) in face_boxes.iter().enumerate() {
        tree.add_bnd(i as i32, bx);
    }
    tree.build();

    // The solids do not depend on each other. Each thread has its own context, as in BOPTools_Parallel.
    let mut solids: Vec<(&Shape, Solid)> = solids.iter().filter_map(|s| Some((s, s.as_solid()?))).collect();
    let long = !faces.iter().all(|f| f.as_face().is_some_and(|f| is_simple_face(&f)));
    let inside = occt_parallel::map_mut(run_parallel, long, &mut solids, ctx, Context::new, |ctx, _, (sol_s, solid)| {
        let (sol_s, solid) = (*sol_s, &*solid);
        let mut indices = Vec::new();
        let box_s = if let Some(b) = shape_box_map.get(&ShapeKey(sol_s.clone())) {
            *b
        } else {
            let mut b = BndBox::new();
            let _ = brep_bnd_lib::add(sol_s, &mut b, false);
            if !b.is_whole() && BopdsAlgoTools::is_inverted_solid(solid) {
                b.set_whole();
            }
            b
        };

        // Select candidate faces via BVH before exploring the solid's own sub-shapes.
        if box_s.is_whole() {
            indices.extend(0..face_boxes.len() as i32);
        } else if let Some(bvh) = BvhBox3::from_bnd(&box_s) {
            tree.select_box(&bvh, &mut indices);
        }
        if indices.is_empty() {
            return Vec::new();
        }

        let own_if = solids_if
            .get(&ShapeKey(sol_s.clone()))
            .cloned()
            .unwrap_or_default();

        // Collect solid faces/edges to exclude.
        let mut own_faces: HashSet<ShapeKey> = HashSet::new();
        let mut solid_edges: IndexedSet<ShapeKey> = IndexedSet::new();
        let mut exp_f = Explorer::find(sol_s, ShapeEnum::Face);
        while exp_f.more() {
            own_faces.insert(ShapeKey(exp_f.current().clone()));
            exp_f.next();
        }
        map_shapes_type(sol_s, ShapeEnum::Edge, &mut solid_edges);

        // Build EF map of candidate faces (excluding solid's own faces, own_if, and any face
        // that has a vertex strictly outside the solid's bounding box).
        let mut own_if_set: HashSet<ShapeKey> = own_if.iter().map(|s| ShapeKey(s.clone())).collect();
        let mut ef_map: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
        let mut cand_faces: Vec<Shape> = Vec::new();
        let box_s_bounded = !box_s.is_whole();
        let box_s_limits = if box_s_bounded { box_s.get().ok() } else { None };
        for &idx in &indices {
            let (f, bx_f) = &face_boxes[idx as usize];
            let fk = ShapeKey(f.clone());
            if own_faces.contains(&fk) || own_if_set.contains(&fk) {
                continue;
            }
            // Fast reject: if the face's bbox extends beyond the solid's bbox, check whether
            // any vertex of the face lies outside `box_s` before iterating all its edges
            // (prevents O(N^2) scans of giant multi-hole planar faces against every small solid).
            if let Some((sx0, sy0, sz0, sx1, sy1, sz1)) = box_s_limits {
                let bx_inside = bx_f.get().is_ok_and(|(fx0, fy0, fz0, fx1, fy1, fz1)| {
                    fx0 >= sx0 && fy0 >= sy0 && fz0 >= sz0 && fx1 <= sx1 && fy1 <= sy1 && fz1 <= sz1
                });
                if !bx_inside {
                    let mut v_out = false;
                    let mut exp_v = Explorer::find(f, ShapeEnum::Vertex);
                    while exp_v.more() {
                        if let Some(v) = exp_v.current().as_vertex() {
                            let mut bbv = BndBox::new();
                            bbv.add_pnt(&brep_tool::pnt(&v));
                            bbv.set_gap(brep_tool::tolerance_vertex(&v));
                            if box_s.is_out(&bbv) {
                                v_out = true;
                                break;
                            }
                        }
                        exp_v.next();
                    }
                    if v_out {
                        continue;
                    }
                }
            }
            cand_faces.push(f.clone());
            let mut it_f = occt_topo::topods::Iterator::new(f, true, true);
            while it_f.more() {
                let w = it_f.value();
                if w.shape_type() == ShapeEnum::Wire {
                    let mut it_w = occt_topo::topods::Iterator::new(w, true, true);
                    while it_w.more() {
                        let e = it_w.value();
                        if !solid_edges.contains(&ShapeKey(e.clone())) {
                            ef_map
                                .entry_or_default(ShapeKey(e.clone()))
                                .push(f.clone());
                        }
                        it_w.next();
                    }
                }
                it_f.next();
            }
        }
        own_if_set.clear();

        // Build connexity blocks of candidate faces bounded by solid edges and classify one face per block.
        let mut mf_done: HashSet<ShapeKey> = HashSet::new();
        let mut mef_ds: IndexedDataMap<ShapeKey, Vec<(Shape, Edge)>> = IndexedDataMap::new();
        let mut in_faces: Vec<Shape> = Vec::new();

        for f_start in &cand_faces {
            if !mf_done.insert(ShapeKey(f_start.clone())) {
                continue;
            }
            let mut lcb: Vec<Shape> = vec![f_start.clone()];
            let mut face_to_classify: Option<Face> = None;

            let mut bi = 0;
            while bi < lcb.len() {
                let f = lcb[bi].clone();
                bi += 1;
                let mut it_f = occt_topo::topods::Iterator::new(&f, true, true);
                while it_f.more() {
                    let w = it_f.value();
                    if w.shape_type() == ShapeEnum::Wire {
                        let mut it_w = occt_topo::topods::Iterator::new(w, true, true);
                        while it_w.more() {
                            let es = it_w.value();
                            let degen = es
                                .as_edge()
                                .map(|e| brep_tool::degenerated(&e))
                                .unwrap_or(false);
                            if solid_edges.contains(&ShapeKey(es.clone())) || degen {
                                if face_to_classify.is_none() {
                                    face_to_classify = f.as_face();
                                }
                            } else if let Some(lf) = ef_map.get(&ShapeKey(es.clone())) {
                                for f_add in lf {
                                    if mf_done.insert(ShapeKey(f_add.clone())) {
                                        lcb.push(f_add.clone());
                                    }
                                }
                            }
                            it_w.next();
                        }
                    }
                    it_f.next();
                }
            }

            // Vertex bounding box quick reject when solid box is bounded.
            if !box_s.is_whole() {
                let mut is_out = false;
                'outer: for bf in &lcb {
                    let mut exp_v = Explorer::find(bf, ShapeEnum::Vertex);
                    while exp_v.more() {
                        if let Some(v) = exp_v.current().as_vertex() {
                            let mut bbv = BndBox::new();
                            bbv.add_pnt(&brep_tool::pnt(&v));
                            bbv.set_gap(brep_tool::tolerance_vertex(&v));
                            if box_s.is_out(&bbv) {
                                is_out = true;
                                break 'outer;
                            }
                        }
                        exp_v.next();
                    }
                }
                if is_out {
                    continue;
                }
            }

            let Some(f_cls) = face_to_classify.or_else(|| f_start.as_face()) else {
                continue;
            };
            if mef_ds.is_empty() {
                let mut exp_f = Explorer::find(sol_s, ShapeEnum::Face);
                while exp_f.more() {
                    let fs = exp_f.current().clone();
                    let mut exp_e = Explorer::find(&fs, ShapeEnum::Edge);
                    while exp_e.more() {
                        let es = exp_e.current();
                        if let Some(e) = es.as_edge() {
                            mef_ds
                                .entry_or_default(ShapeKey(es.clone()))
                                .push((fs.clone(), e));
                        }
                        exp_e.next();
                    }
                    exp_f.next();
                }
            }
            if is_internal_face_with_edge_map(
                &f_cls,
                solid,
                &mef_ds,
                &solid_edges,
                precision::confusion(),
                ctx,
            ) {
                in_faces.extend(lcb);
            }
        }

        in_faces
    });
    for ((sol_s, _), in_faces) in solids.into_iter().zip(inside) {
        in_parts.add(ShapeKey(sol_s.clone()), in_faces);
    }

    in_parts
}

/// `BOPAlgo_Tools::FillInternals`.
pub fn fill_internals(
    solids: &[Shape],
    parts: &[Shape],
    images: &HashMap<ShapeKey, Vec<Shape>>,
    ctx: &mut Context,
) {
    if solids.is_empty() || parts.is_empty() {
        return;
    }

    let mut ms_solids: IndexedSet<ShapeKey> = IndexedSet::new();
    for s in solids {
        if s.shape_type() == ShapeEnum::Solid {
            map_shapes_type(s, ShapeEnum::Vertex, &mut ms_solids);
            map_shapes_type(s, ShapeEnum::Edge, &mut ms_solids);
            map_shapes_type(s, ShapeEnum::Face, &mut ms_solids);
        }
    }

    let mut queue: Vec<Shape> = parts.to_vec();
    let mut l_parts: Vec<Shape> = Vec::new();
    let mut qi = 0;
    while qi < queue.len() {
        let part = queue[qi].clone();
        qi += 1;
        match part.shape_type() {
            ShapeEnum::Vertex | ShapeEnum::Edge | ShapeEnum::Face => {
                if let Some(im) = images.get(&ShapeKey(part.clone())) {
                    for p_im in im {
                        if !ms_solids.contains(&ShapeKey(p_im.clone())) {
                            l_parts.push(p_im.clone());
                        }
                    }
                } else if !ms_solids.contains(&ShapeKey(part.clone())) {
                    l_parts.push(part);
                }
            }
            _ => {
                let mut it = occt_topo::topods::Iterator::new(&part, true, true);
                while it.more() {
                    queue.push(it.value().clone());
                    it.next();
                }
            }
        }
    }

    let bb = BRepBuilder;
    let mut in_faces_map: HashMap<ShapeKey, (Shape, Vec<Shape>)> = HashMap::new();
    for s in solids {
        let Some(sd) = s.as_solid() else {
            continue;
        };
        let mut remaining = Vec::with_capacity(l_parts.len());
        for part in l_parts.drain(..) {
            let state = compute_state_by_one_point(&part, &sd, precision::confusion(), ctx);
            if state == State::In {
                if part.shape_type() == ShapeEnum::Face {
                    in_faces_map
                        .entry(ShapeKey(s.clone()))
                        .or_insert_with(|| (s.clone(), Vec::new()))
                        .1
                        .push(part);
                } else {
                    let _ = bb.add(s, &part.oriented_shape(Orientation::Internal));
                }
            } else {
                remaining.push(part);
            }
        }
        l_parts = remaining;
    }

    for (_, (sd, faces)) in in_faces_map {
        let cf = bb.make_compound().into_shape();
        for f in &faces {
            let _ = bb.add(&cf, f);
        }
        let blocks = make_connexity_blocks_compounds(&cf, ShapeEnum::Edge, ShapeEnum::Face);
        for cb in blocks {
            let sh = bb.make_shell().into_shape();
            let mut exp_f = Explorer::find(&cb, ShapeEnum::Face);
            while exp_f.more() {
                let _ = bb.add(&sh, &exp_f.current().oriented_shape(Orientation::Internal));
                exp_f.next();
            }
            let _ = bb.add(&sd, &sh);
        }
    }
}

/// Helper: 2D angle of `Dir2d` in `[0, 2*PI)` from `+X` (`WireSplitter_1.cxx:Angle`).
#[allow(dead_code)]
pub(crate) fn angle_2d_dir(d: &Dir2d) -> f64 {
    let ref_d = Dir2d::new(1.0, 0.0).unwrap();
    let mut a = ref_d.angle(d);
    if a < 0.0 {
        a += std::f64::consts::PI + std::f64::consts::PI;
    }
    a
}

/// Helper: `Line2d` construct check used by `WireSplitter_1.cxx`.
#[allow(dead_code)]
pub(crate) fn make_line2d(p: Pnt2d, d: Dir2d) -> std::sync::Arc<Curve2d> {
    std::sync::Arc::new(Curve2d::Line(Line2d::from_pnt_dir(p, d)))
}
