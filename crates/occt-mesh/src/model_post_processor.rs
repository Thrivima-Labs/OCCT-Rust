// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_ModelPostProcessor.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_ModelPostProcessor`.

use std::collections::BTreeMap;

use crate::data::{
    MeshResult, ModelData, Polygon3D, PolygonOnTriangulation, STATUS_FAILURE, STATUS_REUSED,
};

/// `BRepMesh_ModelPostProcessor::performInternal`.
/// Collects clean `MeshResult` outputs (triangulations, 3D polygons, polygons on triangulation).
pub fn post_process_model(model: &ModelData) -> MeshResult {
    let mut free_edge_polys = Vec::new();
    let mut edge_polys_by_face: Vec<Vec<(occt_topo::topods::Edge, Vec<PolygonOnTriangulation>)>> =
        vec![Vec::new(); model.faces.len()];
    let mut face_edge_polygons = std::collections::HashMap::new();

    for (ei, de) in model.edges.iter().enumerate() {
        if de.curve.is_empty() {
            continue;
        }
        if de.is_free() {
            if !de.is_set(STATUS_REUSED) {
                free_edge_polys.push((
                    de.edge.clone(),
                    Polygon3D {
                        nodes: de.curve.points.clone(),
                        parameters: de.curve.parameters.clone(),
                        deflection: de.deflection,
                    },
                ));
            }
        } else {
            let mut by_face: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
            for (pi, pc) in de.pcurves.iter().enumerate() {
                let df = &model.faces[pc.face_idx];
                if df.is_set(STATUS_FAILURE) || df.is_set(STATUS_REUSED) {
                    continue;
                }
                by_face.entry(pc.face_idx).or_default().push(pi);
            }
            for (fi, pis) in by_face {
                if model.faces[fi].triangulation.is_none() {
                    continue;
                }
                let polys: Vec<PolygonOnTriangulation> = pis
                    .into_iter()
                    .map(|pi| {
                        let pc = &de.pcurves[pi];
                        PolygonOnTriangulation {
                            nodes: pc.indices.clone(),
                            parameters: pc.parameters.clone(),
                            deflection: de.deflection,
                        }
                    })
                    .collect();
                edge_polys_by_face[fi].push((de.edge.clone(), polys.clone()));
                face_edge_polygons.insert((fi, ei), polys);
            }
        }
    }

    let mut status = 0;
    let mut faces = Vec::with_capacity(model.faces.len());
    for df in &model.faces {
        status |= df.status;
        for dw in &df.wires {
            status |= dw.status;
        }
        faces.push((df.face.clone(), df.triangulation.clone()));
    }

    MeshResult {
        status,
        faces,
        face_edge_polygons,
        edge_polys_by_face,
        free_edge_polys,
        occurrences: model.occurrences.clone(),
    }
}
