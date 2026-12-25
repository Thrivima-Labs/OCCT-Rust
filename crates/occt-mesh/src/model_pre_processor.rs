// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_ModelPreProcessor.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_ModelPreProcessor` (cone seam edge amplification).

use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{GeomCurve, SurfaceType};
use occt_gp::{gp, precision};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::Orientation;
use occt_topo::topods::Edge;

use crate::data::{ModelData, Parameters, STATUS_FAILURE};
use crate::range_splitter::{RangeSplitter, SplitterKind};

fn get_cone_step(model: &ModelData, face_idx: usize, params: &Parameters) -> f64 {
    let face = &model.faces[face_idx];
    let Some(mut splitter) = RangeSplitter::new(SplitterKind::Cone, face, params) else {
        return 0.0;
    };
    if let Some(wire) = face.wires.first() {
        for &(ei, ori) in &wire.edges {
            let de = &model.edges[ei];
            if let Some(pi) = de.find_pcurve_index(face_idx, ori) {
                for p in &de.pcurves[pi].points {
                    splitter.add_point(p);
                }
            }
        }
    }
    let ((_, dv), _) = splitter.cone_split_steps(params);
    dv
}

fn split_curve_3d(curve: &occt_geom::HCurve, data: &mut crate::data::CurveData, dt: f64) -> bool {
    if data.len() < 2 {
        return false;
    }
    let first = data.parameters[0];
    let last = *data.parameters.last().unwrap();
    let reversed = first > last;
    let mut updated = false;
    let mut idx = 1i32;
    loop {
        let cur = first + idx as f64 * dt * if reversed { -1.0 } else { 1.0 };
        if (reversed && (cur - last < precision::p_confusion()))
            || (!reversed && (cur - last >= -precision::p_confusion()))
        {
            break;
        }
        if let Ok(p) = curve.d0(cur) {
            let pos = data.len() - 1;
            data.insert_point(pos, p, cur);
            updated = true;
        }
        idx += 1;
    }
    updated
}

fn split_curve_2d(curve: &occt_geom::geom2d::HCurve2d, data: &mut crate::data::PCurveData, dt: f64) -> bool {
    if data.len() < 2 {
        return false;
    }
    let first = data.parameters[0];
    let last = *data.parameters.last().unwrap();
    let reversed = first > last;
    let mut updated = false;
    let mut idx = 1i32;
    loop {
        let cur = first + idx as f64 * dt * if reversed { -1.0 } else { 1.0 };
        if (reversed && (cur - last < precision::p_confusion()))
            || (!reversed && (cur - last >= -precision::p_confusion()))
        {
            break;
        }
        if let Ok(p) = curve.d0(cur) {
            let pos = data.len() - 1;
            data.insert_point(pos, p, cur);
            updated = true;
        }
        idx += 1;
    }
    updated
}

fn split_cone_seam_edge(model: &mut ModelData, edge_idx: usize, face_idx: usize, du: f64) -> bool {
    let e = model.edges[edge_idx].edge.clone();
    let f = model.faces[face_idx].face.clone();
    let Ok((Some(hc), fparam, lparam)) = bt::curve_transformed(&e) else {
        return false;
    };
    if model.edges[edge_idx].pcurves.len() < 2 {
        return false;
    }
    let fp = model.edges[edge_idx].pcurves[0].points.first().copied();
    let lp = model.edges[edge_idx].pcurves[0].points.last().copied();
    let (Some(fp), Some(lp)) = (fp, lp) else {
        return false;
    };
    let a_mod = (fp.y() - lp.y()).abs();
    if a_mod < gp::resolution() {
        return false;
    }
    let dt = (lparam - fparam).abs() / a_mod * du;
    if !split_curve_3d(&hc, &mut model.edges[edge_idx].curve, dt) {
        return false;
    }

    let e_fwd = Edge::from_shape_unchecked(e.as_shape().oriented(Orientation::Forward));
    let e_rev = Edge::from_shape_unchecked(e.as_shape().oriented(Orientation::Reversed));
    let (Some(mut pc1), _, _, _) = bt::curve_on_surface(&e_fwd, &f) else {
        return false;
    };
    let (Some(mut pc2), _, _, _) = bt::curve_on_surface(&e_rev, &f) else {
        return false;
    };

    if let Ok(fp_pc1) = pc1.d0(pc1.first_parameter()) {
        if (lp.x() - fp_pc1.x()).abs() > precision::confusion() {
            std::mem::swap(&mut pc1, &mut pc2);
        }
    }

    split_curve_2d(&pc1, &mut model.edges[edge_idx].pcurves[0], dt);
    split_curve_2d(&pc2, &mut model.edges[edge_idx].pcurves[1], dt);
    true
}

/// `BRepMesh_ModelPreProcessor::performInternal`.
pub fn pre_process_model(model: &mut ModelData, params: &Parameters) -> bool {
    let nb_faces = model.faces.len();
    for fi in 0..nb_faces {
        let is_cone = model.faces[fi]
            .surface
            .as_ref()
            .is_some_and(|s| s.get_type() == SurfaceType::Cone);
        if !is_cone || model.faces[fi].is_set(STATUS_FAILURE) {
            continue;
        }
        let edges_snapshot = model.faces[fi]
            .wires
            .first()
            .map(|w| w.edges.clone())
            .unwrap_or_default();
        if edges_snapshot.len() < 2 {
            continue;
        }
        for &(ei, _) in &edges_snapshot[..edges_snapshot.len() - 1] {
            let p_fwd = model.edges[ei].find_pcurve_index(fi, Orientation::Forward);
            let p_rev = model.edges[ei].find_pcurve_index(fi, Orientation::Reversed);
            if p_fwd != p_rev && model.edges[ei].curve.len() == 2 {
                let step = get_cone_step(model, fi, params).abs();
                if step > 0.0 {
                    split_cone_seam_edge(model, ei, fi, step);
                }
                break;
            }
        }
    }
    true
}
