//! Geometry metrics, validity check, meshing, and OCCT comparison helpers.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_check::Analyzer;
use occt_gprop::{surface_properties, volume_properties};
use occt_mesh::IncrementalMesh;
use occt_shapediff::{compare, Options as DiffOptions, Report as DiffReport};
use occt_topo::{top_exp, IndexedMapOfShape, Shape, ShapeEnum};
use serde_json::{json, Value};

#[derive(Clone, Debug, Default)]
pub struct TopoCounts {
    pub solid: usize,
    pub shell: usize,
    pub face: usize,
    pub wire: usize,
    pub edge: usize,
    pub vertex: usize,
}

impl TopoCounts {
    pub fn from_shape(s: &Shape) -> Self {
        let count = |kind: ShapeEnum| -> usize {
            let mut m = IndexedMapOfShape::new();
            top_exp::map_shapes(s, kind, &mut m);
            m.extent()
        };
        Self {
            solid: count(ShapeEnum::Solid),
            shell: count(ShapeEnum::Shell),
            face: count(ShapeEnum::Face),
            wire: count(ShapeEnum::Wire),
            edge: count(ShapeEnum::Edge),
            vertex: count(ShapeEnum::Vertex),
        }
    }

    pub fn to_json(&self) -> Value {
        json!({
            "solid": self.solid,
            "shell": self.shell,
            "face": self.face,
            "wire": self.wire,
            "edge": self.edge,
            "vertex": self.vertex,
        })
    }
}

#[derive(Clone, Debug)]
pub struct ShapeMetrics {
    pub valid: Option<bool>,
    pub volume: Option<f64>,
    pub area: Option<f64>,
    pub bbox: Option<[f64; 6]>,
    pub counts: TopoCounts,
    pub triangles: Option<usize>,
    pub mesh_status: Option<i32>,
    pub notes: Vec<String>,
}

impl ShapeMetrics {
    pub fn to_json(&self) -> Value {
        json!({
            "valid": self.valid,
            "volume": self.volume,
            "area": self.area,
            "bbox": self.bbox,
            "counts": self.counts.to_json(),
            "triangles": self.triangles,
            "mesh_status": self.mesh_status,
            "notes": self.notes,
        })
    }
}

/// Measure a rebuilt shape with `occt-gprop`, `occt-bnd`, `occt-check`, and `occt-mesh`.
pub fn measure_shape(shape: &Shape, run_mesh: bool) -> ShapeMetrics {
    let mut notes = Vec::new();
    let counts = TopoCounts::from_shape(shape);

    let volume = match volume_properties(shape, false, false) {
        Ok(vp) => Some(vp.mass()),
        Err(e) => {
            notes.push(format!("gprop volume err: {e}"));
            None
        }
    };

    let area = match surface_properties(shape, false) {
        Ok(sp) => Some(sp.mass()),
        Err(e) => {
            notes.push(format!("gprop area err: {e}"));
            None
        }
    };

    let mut bb = BndBox::new();
    let bbox = match brep_bnd_lib::add(shape, &mut bb, false) {
        Ok(()) => match bb.get() {
            Ok((x0, y0, z0, x1, y1, z1)) => Some([x0, y0, z0, x1, y1, z1]),
            Err(_) => None,
        },
        Err(e) => {
            notes.push(format!("bnd err: {e}"));
            None
        }
    };

    let valid = match Analyzer::new(shape, true) {
        Ok(a) => match a.is_valid_shape() {
            Ok(v) => Some(v),
            Err(e) => {
                notes.push(format!("check is_valid err: {e}"));
                None
            }
        },
        Err(e) => {
            notes.push(format!("check analyzer err: {e}"));
            None
        }
    };

    let (triangles, mesh_status) = if run_mesh {
        let mesher = IncrementalMesh::new(shape, 0.5, false, 0.5);
        let st = mesher.status_flags();
        let res = mesher.into_result();
        let tris: usize = res
            .faces
            .iter()
            .filter_map(|(_, t)| t.as_ref())
            .map(|t| t.triangles.len())
            .sum();
        (Some(tris), Some(st))
    } else {
        (None, None)
    };

    ShapeMetrics {
        valid,
        volume,
        area,
        bbox,
        counts,
        triangles,
        mesh_status,
        notes,
    }
}

/// Summary of `occt-shapediff` comparison between OCCT 8.0.2 and `occt-rs`.
#[derive(Clone, Debug)]
pub struct DiffSummary {
    pub verdict: String,
    pub max_face_hausdorff: f64,
    pub max_edge_hausdorff: f64,
    pub max_hausdorff: f64,
    pub diff_count: usize,
    pub beyond_count: usize,
    pub first_diff: Option<String>,
}

pub fn diff_shapes(occt: &Shape, rust: &Shape) -> DiffSummary {
    let opts = DiffOptions::default();
    let r: DiffReport = compare(occt, rust, &opts);
    let max_face_hausdorff = r.max_face_distance;
    let max_edge_hausdorff = r.max_edge_distance;
    let max_hausdorff = max_face_hausdorff.max(max_edge_hausdorff);
    let beyond_count = r.differences.iter().filter(|d| d.beyond).count();
    let first_diff = r
        .differences
        .iter()
        .find(|d| d.beyond)
        .or_else(|| r.differences.first())
        .map(|d| d.line());
    DiffSummary {
        verdict: r.verdict.name().to_string(),
        max_face_hausdorff,
        max_edge_hausdorff,
        max_hausdorff,
        diff_count: r.differences.len(),
        beyond_count,
        first_diff,
    }
}
