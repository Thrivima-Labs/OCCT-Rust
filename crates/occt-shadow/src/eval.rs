//! Document loader and PartStudio feature-tree evaluator for `occt-shadow`.
//!
//! Supports:
//! - Bare `Document` JSON (`{"id": ..., "tabs": {...}}`)
//! - Wrapped `{"doc": <Document>, "ops": [...]}` JSON
//! - Bare `Tab` JSON (`{"id": ..., "kind": {"type": "part_studio", ...}}`)
//! - Library bundle JSON (`{"parts": [{"name": ..., "tab": <Tab>}]}`)
//!
//! Includes persistent face & edge topological naming (`face:<fid>.end`,
//! `face:<fid>.side.<eid>`, `edge:<faceA>|<faceB>`), full plane resolution
//! (`plane:`, `feature:`, `frame:`, `face:`), and P1/P2 feature evaluation
//! (`plane`, `sketch`, `extrude`, `fillet`, `chamfer`, `hole`, `boolean`,
//! `transform`, `linear_pattern`, `circular_pattern`, `mirror`, `loft`,
//! `shell`, `offset`, `unify`).
//!
//! Every PartStudio rebuild is wrapped in `std::panic::catch_unwind` so a single
//! panic is recorded cleanly with its message and location while the rest of
//! the corpus completes.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use crate::expr::{eval_expr, resolve_variables};
use crate::metrics::{measure_shape, ShapeMetrics};
use crate::sketch::{
    add3, build_circle_wire_on_frame, build_closed_wire, build_open_thin_wall_face,
    build_path_wire, build_polygon_wire_on_frame, build_thin_wall_face, cross3, dot3,
    extract_planar_circle, len3, norm3, offset_planar_wire, scale3, sub3, PlaneFrame, SketchData,
};
use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bop::{Common, Cut, Defeaturing, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_brepfill::api::{MakePipe, MakePipeShell, ThruSections};
use occt_brepfill::{TransitionMode, TrihedronKind};
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::{BSplineCurve, Curve, GeomCurve, HCurve, Surface};
use occt_geomfill::law::{LawFunc, LawLinear};
use occt_gp::{Ax1, Ax3, Circ, Dir, Pln, Pnt, Trsf, Vec3};
use occt_offset::{
    DraftAngle, JoinType, MakeOffset, MakeOffsetShape, MakeThickSolid, MoveFaces, OffsetMode,
};
use occt_prim::api::MakeOneAxis;
use occt_prim::prism::MakePrism;
use occt_prim::{MakeRevol, MakeSlab};
use occt_topo::brep::tool as bt;
use occt_topo::{
    top_exp, Builder, Edge, Face, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, Location,
    Orientation, Shape, ShapeEnum, State, Vertex, Wire,
};
use serde_json::{json, Value};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FeatureOutcome {
    Ok,
    Err(String),
    Panic(String),
    Skipped(String),
}

impl FeatureOutcome {
    pub fn label(&self) -> &'static str {
        match self {
            Self::Ok => "ok",
            Self::Err(_) => "err",
            Self::Panic(_) => "panic",
            Self::Skipped(_) => "skipped",
        }
    }
}

#[derive(Clone, Debug)]
pub struct FeatureReport {
    pub id: String,
    pub name: String,
    pub kind: String,
    pub order: String,
    pub time_ms: f64,
    pub outcome: FeatureOutcome,
    pub primary_solids: usize,
    pub primary_faces: usize,
    pub primary_volume: Option<f64>,
}

impl FeatureReport {
    pub fn to_json(&self) -> Value {
        let (status, detail) = match &self.outcome {
            FeatureOutcome::Ok => ("ok", None),
            FeatureOutcome::Err(m) => ("err", Some(m.as_str())),
            FeatureOutcome::Panic(m) => ("panic", Some(m.as_str())),
            FeatureOutcome::Skipped(m) => ("skipped", Some(m.as_str())),
        };
        json!({
            "id": self.id,
            "name": self.name,
            "kind": self.kind,
            "order": self.order,
            "time_ms": self.time_ms,
            "status": status,
            "detail": detail,
            "solids": self.primary_solids,
            "faces": self.primary_faces,
            "volume": self.primary_volume,
        })
    }
}

#[derive(Clone, Debug)]
pub struct BodyReport {
    pub id: String,
    pub metrics: ShapeMetrics,
}

impl BodyReport {
    pub fn to_json(&self) -> Value {
        json!({
            "id": self.id,
            "metrics": self.metrics.to_json(),
        })
    }
}

#[derive(Clone, Debug)]
pub struct StudioReport {
    pub name: String,
    pub time_ms: f64,
    pub features: Vec<FeatureReport>,
    pub bodies: Vec<BodyReport>,
    pub panicked: Option<String>,
}

impl StudioReport {
    pub fn to_json(&self) -> Value {
        json!({
            "name": self.name,
            "time_ms": self.time_ms,
            "panicked": self.panicked,
            "features": self.features.iter().map(FeatureReport::to_json).collect::<Vec<_>>(),
            "bodies": self.bodies.iter().map(BodyReport::to_json).collect::<Vec<_>>(),
        })
    }
}

#[derive(Clone, Debug)]
pub struct DocumentReport {
    pub path: String,
    pub format: String,
    pub ops_applied: usize,
    pub studios: Vec<StudioReport>,
    pub load_error: Option<String>,
}

impl DocumentReport {
    pub fn to_json(&self) -> Value {
        json!({
            "path": self.path,
            "format": self.format,
            "ops_applied": self.ops_applied,
            "load_error": self.load_error,
            "studios": self.studios.iter().map(StudioReport::to_json).collect::<Vec<_>>(),
        })
    }
}

#[derive(Clone, Debug, Default)]
pub struct CorpusReport {
    pub documents: Vec<DocumentReport>,
}

impl CorpusReport {
    pub fn total_studios(&self) -> usize {
        self.documents.iter().map(|d| d.studios.len()).sum()
    }

    /// Map `kind -> (ok, err, panic, skipped)`.
    pub fn feature_breakdown(&self) -> BTreeMap<String, (usize, usize, usize, usize)> {
        let mut map: BTreeMap<String, (usize, usize, usize, usize)> = BTreeMap::new();
        for d in &self.documents {
            for s in &d.studios {
                for f in &s.features {
                    let e = map.entry(f.kind.clone()).or_default();
                    match f.outcome {
                        FeatureOutcome::Ok => e.0 += 1,
                        FeatureOutcome::Err(_) => e.1 += 1,
                        FeatureOutcome::Panic(_) => e.2 += 1,
                        FeatureOutcome::Skipped(_) => e.3 += 1,
                    }
                }
            }
        }
        map
    }
}

/// Recursively collect `.json` files from the provided file/directory arguments.
pub fn collect_json_files(inputs: &[PathBuf]) -> Vec<PathBuf> {
    let mut out = Vec::new();
    for p in inputs {
        if p.is_file() {
            out.push(p.clone());
        } else if p.is_dir() {
            visit_dir(p, &mut out);
        }
    }
    out.sort();
    out
}

fn visit_dir(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(rd) = std::fs::read_dir(dir) else {
        return;
    };
    for ent in rd.flatten() {
        let path = ent.path();
        if path.is_dir() {
            let name = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
            if matches!(name, "target" | "node_modules" | ".git") {
                continue;
            }
            visit_dir(&path, out);
        } else if path.extension().and_then(|e| e.to_str()) == Some("json") {
            out.push(path);
        }
    }
}

/// Load and evaluate a JSON document file. Returns a `DocumentReport` even if unreadable or unsupported.
pub fn eval_document_file(path: &Path, run_mesh: bool) -> DocumentReport {
    let path_str = path.display().to_string();
    let text = match std::fs::read_to_string(path) {
        Ok(t) => t,
        Err(e) => {
            return DocumentReport {
                path: path_str,
                format: "unreadable".to_string(),
                ops_applied: 0,
                studios: Vec::new(),
                load_error: Some(e.to_string()),
            };
        }
    };
    let value: Value = match serde_json::from_str(&text) {
        Ok(v) => v,
        Err(e) => {
            return DocumentReport {
                path: path_str,
                format: "invalid_json".to_string(),
                ops_applied: 0,
                studios: Vec::new(),
                load_error: Some(e.to_string()),
            };
        }
    };
    eval_document_value(&path_str, &value, run_mesh)
}

/// Extract PartStudio tabs from any supported JSON shape and evaluate them.
pub fn eval_document_value(label: &str, value: &Value, run_mesh: bool) -> DocumentReport {
    eval_document_value_with_solved(label, value, run_mesh, None)
}

/// Extract PartStudio tabs from any supported JSON shape and evaluate them, optionally
/// consuming pre-solved sketch coordinates & regions from `gc-sketch` (`solved_sketches`).
pub fn eval_document_value_with_solved(
    label: &str,
    value: &Value,
    run_mesh: bool,
    solved_sketches: Option<&Value>,
) -> DocumentReport {
    let (format, studios, ops_applied) = extract_studios(value);
    if studios.is_empty() {
        return DocumentReport {
            path: label.to_string(),
            format,
            ops_applied,
            studios: Vec::new(),
            load_error: None,
        };
    }

    let mut reports = Vec::with_capacity(studios.len());
    for (name, tab_kind) in studios {
        let rep = eval_studio_safe(&name, tab_kind, run_mesh, solved_sketches);
        reports.push(rep);
    }

    DocumentReport {
        path: label.to_string(),
        format,
        ops_applied,
        studios: reports,
        load_error: None,
    }
}

fn extract_studios(value: &Value) -> (String, Vec<(String, &Value)>, usize) {
    // 1. {"doc": <Document>, "ops": [...]}
    if let Some(doc) = value.get("doc") {
        let ops_len = value
            .get("ops")
            .and_then(|v| v.as_array())
            .map(|a| a.len())
            .unwrap_or(0);
        let (_, studios, _) = extract_studios(doc);
        return ("doc_ops".to_string(), studios, ops_len);
    }

    // 2. Bare Document {"tabs": { ... }}
    if let Some(tabs) = value.get("tabs").and_then(|v| v.as_object()) {
        let mut out = Vec::new();
        let mut tab_vec: Vec<&Value> = tabs.values().collect();
        tab_vec.sort_by_key(|t| t.get("order").and_then(|v| v.as_str()).unwrap_or(""));
        for t in tab_vec {
            if let Some(kind) = t.get("kind") {
                if kind.get("type").and_then(|v| v.as_str()) == Some("part_studio") {
                    let name = t
                        .get("name")
                        .or_else(|| t.get("id"))
                        .and_then(|v| v.as_str())
                        .unwrap_or("PartStudio")
                        .to_string();
                    out.push((name, kind));
                }
            }
        }
        return ("document".to_string(), out, 0);
    }

    // 3. Library bundle {"parts": [{"name": ..., "tab": <Tab>}]}
    if let Some(parts) = value.get("parts").and_then(|v| v.as_array()) {
        let mut out = Vec::new();
        for p in parts {
            if let Some(kind) = p.get("tab").and_then(|t| t.get("kind")) {
                if kind.get("type").and_then(|v| v.as_str()) == Some("part_studio") {
                    let name = p
                        .get("name")
                        .and_then(|v| v.as_str())
                        .unwrap_or("LibraryPart")
                        .to_string();
                    out.push((name, kind));
                }
            }
        }
        if !out.is_empty() {
            return ("library_bundle".to_string(), out, 0);
        }
    }

    // 4. Bare Tab {"id": ..., "kind": {"type": "part_studio", ...}}
    if let Some(kind) = value.get("kind") {
        if kind.get("type").and_then(|v| v.as_str()) == Some("part_studio") {
            let name = value
                .get("name")
                .or_else(|| {
                    kind.get("collections")
                        .and_then(|c| c.get("parts"))
                        .and_then(|p| p.as_object())
                        .and_then(|m| m.values().next())
                        .and_then(|v| v.get("name"))
                })
                .or_else(|| value.get("id"))
                .and_then(|v| v.as_str())
                .unwrap_or("PartStudio")
                .to_string();
            return ("bare_tab".to_string(), vec![(name, kind)], 0);
        }
    }

    ("non_document".to_string(), Vec::new(), 0)
}

fn format_panic_payload(payload: &(dyn std::any::Any + Send)) -> String {
    if let Some(s) = payload.downcast_ref::<&str>() {
        (*s).to_string()
    } else if let Some(s) = payload.downcast_ref::<String>() {
        s.clone()
    } else {
        "non-string panic payload".to_string()
    }
}

fn eval_studio_safe(
    name: &str,
    tab_kind: &Value,
    run_mesh: bool,
    solved_sketches: Option<&Value>,
) -> StudioReport {
    let t0 = Instant::now();
    let res = catch_unwind(AssertUnwindSafe(|| {
        eval_studio_inner(name, tab_kind, run_mesh, solved_sketches)
    }));
    match res {
        Ok(r) => r,
        Err(payload) => StudioReport {
            name: name.to_string(),
            time_ms: t0.elapsed().as_secs_f64() * 1000.0,
            features: Vec::new(),
            bodies: Vec::new(),
            panicked: Some(format_panic_payload(&*payload)),
        },
    }
}

// ---------------------------------------------------------------- topo-naming & geometry inspection

#[derive(Clone, Debug)]
enum SurfKind {
    Plane {
        origin: [f64; 3],
        normal: [f64; 3],
    },
    Cylinder {
        origin: [f64; 3],
        dir: [f64; 3],
        radius: f64,
    },
    Cone {
        origin: [f64; 3],
        dir: [f64; 3],
        radius: f64,
        semi_angle: f64,
    },
    Sphere {
        center: [f64; 3],
        radius: f64,
    },
    Torus {
        center: [f64; 3],
        dir: [f64; 3],
        major: f64,
        minor: f64,
    },
    Other,
}

#[derive(Clone, Debug)]
struct FaceGeom {
    face: Face,
    centroid: [f64; 3],
    area: f64,
    bbox: Option<[f64; 6]>,
    surf: SurfKind,
}

impl FaceGeom {
    fn plane_frame(&self) -> Option<PlaneFrame> {
        match self.surf {
            SurfKind::Plane { normal, .. } => Some(PlaneFrame::from_normal(self.centroid, normal)),
            _ => None,
        }
    }
}

fn shape_bbox(s: &Shape) -> Option<[f64; 6]> {
    let mut bb = BndBox::new();
    brep_bnd_lib::add(s, &mut bb, false).ok()?;
    let (x0, y0, z0, x1, y1, z1) = bb.get().ok()?;
    Some([x0, y0, z0, x1, y1, z1])
}

fn bboxes_overlap_tol(a: Option<[f64; 6]>, b: Option<[f64; 6]>, tol: f64) -> bool {
    match (a, b) {
        (Some(x), Some(y)) => {
            x[0] <= y[3] + tol
                && y[0] <= x[3] + tol
                && x[1] <= y[4] + tol
                && y[1] <= x[4] + tol
                && x[2] <= y[5] + tol
                && y[2] <= x[5] + tol
        }
        _ => true,
    }
}

fn bbox_intersection_vol(a: Option<[f64; 6]>, b: Option<[f64; 6]>) -> f64 {
    let (Some(x), Some(y)) = (a, b) else {
        return 0.0;
    };
    let dx = (x[3].min(y[3]) - x[0].max(y[0])).max(0.0);
    let dy = (x[4].min(y[4]) - x[1].max(y[1])).max(0.0);
    let dz = (x[5].min(y[5]) - x[2].max(y[2])).max(0.0);
    dx * dy * dz
}

fn extract_face_geom(face: &Face) -> FaceGeom {
    let bbox = shape_bbox(face.as_shape());
    let sp = occt_gprop::surface_properties(face.as_shape(), false).ok();
    let area = sp.as_ref().map(|p| p.mass()).unwrap_or(0.0);
    let centroid = sp
        .as_ref()
        .map(|p| {
            let c = p.centre_of_mass();
            [c.x(), c.y(), c.z()]
        })
        .or_else(|| {
            bbox.map(|b| {
                [
                    0.5 * (b[0] + b[3]),
                    0.5 * (b[1] + b[4]),
                    0.5 * (b[2] + b[5]),
                ]
            })
        })
        .unwrap_or([0.0; 3]);

    let rev = face.orientation() == Orientation::Reversed;
    let surf = match bt::surface_transformed(face).ok().flatten() {
        Some(hs) => match hs.as_ref() {
            Surface::Plane(pl) => {
                let pos = pl.position();
                let loc = pos.location();
                // For a left-handed Ax3 (e.g. mirrored plane), d1u x d1v = X x Y = -Z.
                let xd = pos.x_direction();
                let yd = pos.y_direction();
                let mut n = norm3(cross3(
                    [xd.x(), xd.y(), xd.z()],
                    [yd.x(), yd.y(), yd.z()],
                ));
                if rev {
                    n = scale3(n, -1.0);
                }
                SurfKind::Plane {
                    origin: [loc.x(), loc.y(), loc.z()],
                    normal: n,
                }
            }
            Surface::Cylinder(cyl) => {
                let ax = cyl.axis();
                let loc = ax.location();
                let d = ax.direction();
                SurfKind::Cylinder {
                    origin: [loc.x(), loc.y(), loc.z()],
                    dir: [d.x(), d.y(), d.z()],
                    radius: cyl.radius(),
                }
            }
            Surface::Cone(cone) => {
                let ax = cone.axis();
                let loc = ax.location();
                let d = ax.direction();
                SurfKind::Cone {
                    origin: [loc.x(), loc.y(), loc.z()],
                    dir: [d.x(), d.y(), d.z()],
                    radius: cone.ref_radius(),
                    semi_angle: cone.semi_angle(),
                }
            }
            Surface::Sphere(sph) => {
                let loc = sph.location();
                SurfKind::Sphere {
                    center: [loc.x(), loc.y(), loc.z()],
                    radius: sph.radius(),
                }
            }
            Surface::Torus(tor) => {
                let ax = tor.axis();
                let loc = ax.location();
                let d = ax.direction();
                SurfKind::Torus {
                    center: [loc.x(), loc.y(), loc.z()],
                    dir: [d.x(), d.y(), d.z()],
                    major: tor.major_radius(),
                    minor: tor.minor_radius(),
                }
            }
            _ => SurfKind::Other,
        },
        None => SurfKind::Other,
    };

    FaceGeom {
        face: face.clone(),
        centroid,
        area,
        bbox,
        surf,
    }
}

pub(crate) fn shape_faces_ordered(shape: &Shape) -> Vec<Face> {
    let mut fm = IndexedMapOfShape::new();
    top_exp::map_shapes(shape, ShapeEnum::Face, &mut fm);
    (1..=fm.extent())
        .map(|i| Face::from_shape_unchecked(fm.find_key(i).clone()))
        .collect()
}

fn centroid_key(c: [f64; 3]) -> (i64, i64, i64) {
    (
        (c[0] * 1e4).round() as i64,
        (c[1] * 1e4).round() as i64,
        (c[2] * 1e4).round() as i64,
    )
}

/// Deduplicate face names on a shape (`name`, `name#2`, `name#3` sorted by centroid).
fn dedupe_names(centroids: &[[f64; 3]], names: &mut [String]) {
    let mut groups: HashMap<String, Vec<usize>> = HashMap::new();
    for (i, n) in names.iter().enumerate() {
        groups.entry(n.clone()).or_default().push(i);
    }
    if groups.values().all(|v| v.len() == 1) {
        return;
    }
    for (name, mut idx) in groups {
        if idx.len() < 2 {
            continue;
        }
        idx.sort_by_key(|&i| centroids.get(i).copied().map(centroid_key).unwrap_or_default());
        for (k, &i) in idx.iter().enumerate().skip(1) {
            names[i] = format!("{name}#{}", k + 1);
        }
    }
}

/// Score how well a result face `cand` matches a prior named face `prior`.
/// `allow_flipped_normal` is true for tool faces of a `Cut` (whose normals invert).
/// True when two faces lie on the same underlying analytical surface (coplanar same-normal
/// planes, coaxial equal-radius cylinders, etc.), without requiring bounding-box overlap.
/// Used for F15 unify alias mapping and coplanar edge-ref equivalence in `find_edge`.
fn faces_same_surface(a: &FaceGeom, b: &FaceGeom) -> bool {
    if a.face.is_same(b.face.as_shape()) {
        return true;
    }
    match (&a.surf, &b.surf) {
        (
            SurfKind::Plane {
                origin: o1,
                normal: n1,
            },
            SurfKind::Plane {
                origin: o2,
                normal: n2,
            },
        ) => dot3(*n1, *n2) > 1.0 - 1e-4 && dot3(sub3(*o2, *o1), *n1).abs() < 2e-3,
        (
            SurfKind::Cylinder {
                origin: o1,
                dir: d1,
                radius: r1,
            },
            SurfKind::Cylinder {
                origin: o2,
                dir: d2,
                radius: r2,
            },
        ) => {
            if len3(cross3(*d1, *d2)) > 1e-3 || (r1 - r2).abs() > 2e-3 {
                return false;
            }
            let rel = sub3(*o2, *o1);
            len3(sub3(rel, scale3(*d1, dot3(rel, *d1)))) < 2e-3
        }
        (
            SurfKind::Cone {
                origin: o1,
                dir: d1,
                radius: r1,
                semi_angle: a1,
            },
            SurfKind::Cone {
                origin: o2,
                dir: d2,
                radius: r2,
                semi_angle: a2,
            },
        ) => {
            len3(cross3(*d1, *d2)) < 1e-3
                && (a1 - a2).abs() < 1e-3
                && (r1 - r2).abs() < 2e-3
                && len3(sub3(*o1, *o2)) < 2e-3
        }
        (
            SurfKind::Sphere {
                center: c1,
                radius: r1,
            },
            SurfKind::Sphere {
                center: c2,
                radius: r2,
            },
        ) => len3(sub3(*c1, *c2)) < 2e-3 && (r1 - r2).abs() < 2e-3,
        (
            SurfKind::Torus {
                center: c1,
                dir: d1,
                major: maj1,
                minor: min1,
            },
            SurfKind::Torus {
                center: c2,
                dir: d2,
                major: maj2,
                minor: min2,
            },
        ) => {
            len3(sub3(*c1, *c2)) < 2e-3
                && len3(cross3(*d1, *d2)) < 1e-3
                && (maj1 - maj2).abs() < 2e-3
                && (min1 - min2).abs() < 2e-3
        }
        _ => false,
    }
}

fn face_match_score(prior: &FaceGeom, cand: &FaceGeom, allow_flipped_normal: bool) -> Option<f64> {
    if prior.face.is_same(cand.face.as_shape()) {
        return Some(1e9);
    }
    if !bboxes_overlap_tol(prior.bbox, cand.bbox, 1e-2) {
        return None;
    }
    let dist_c = len3(sub3(prior.centroid, cand.centroid));
    match (&prior.surf, &cand.surf) {
        (
            SurfKind::Plane {
                origin: o1,
                normal: n1,
            },
            SurfKind::Plane {
                origin: _,
                normal: n2,
            },
        ) => {
            let d = dot3(*n1, *n2);
            let aligned = d > 1.0 - 1e-4 || (allow_flipped_normal && d < -(1.0 - 1e-4));
            if !aligned {
                return None;
            }
            let plane_dist = dot3(sub3(cand.centroid, *o1), *n1).abs();
            if plane_dist > 2e-3 {
                return None;
            }
            let overlap = bbox_intersection_vol(prior.bbox, cand.bbox);
            Some(1000.0 + overlap - dist_c * 1e-3 - plane_dist * 100.0)
        }
        (
            SurfKind::Cylinder {
                origin: o1,
                dir: d1,
                radius: r1,
            },
            SurfKind::Cylinder {
                origin: o2,
                dir: d2,
                radius: r2,
            },
        ) => {
            if len3(cross3(*d1, *d2)) > 1e-3 || (r1 - r2).abs() > 2e-3 {
                return None;
            }
            let rel = sub3(*o2, *o1);
            let off = len3(sub3(rel, scale3(*d1, dot3(rel, *d1))));
            if off > 2e-3 {
                return None;
            }
            Some(1000.0 - dist_c * 1e-3 - (r1 - r2).abs() * 100.0)
        }
        (
            SurfKind::Cone {
                origin: o1,
                dir: d1,
                radius: r1,
                semi_angle: a1,
            },
            SurfKind::Cone {
                origin: o2,
                dir: d2,
                radius: r2,
                semi_angle: a2,
            },
        ) => {
            if len3(cross3(*d1, *d2)) > 1e-3 || (a1 - a2).abs() > 1e-3 {
                return None;
            }
            let rel = sub3(*o2, *o1);
            let off = len3(sub3(rel, scale3(*d1, dot3(rel, *d1))));
            if off > 2e-3 || (r1 - r2).abs() > 1e-2 {
                return None;
            }
            Some(900.0 - dist_c * 1e-3)
        }
        (
            SurfKind::Sphere {
                center: c1,
                radius: r1,
            },
            SurfKind::Sphere {
                center: c2,
                radius: r2,
            },
        ) => {
            if len3(sub3(*c1, *c2)) > 2e-3 || (r1 - r2).abs() > 2e-3 {
                return None;
            }
            Some(900.0 - dist_c * 1e-3)
        }
        (
            SurfKind::Torus {
                center: c1,
                dir: d1,
                major: maj1,
                minor: min1,
            },
            SurfKind::Torus {
                center: c2,
                dir: d2,
                major: maj2,
                minor: min2,
            },
        ) => {
            if len3(sub3(*c1, *c2)) > 2e-3
                || len3(cross3(*d1, *d2)) > 1e-3
                || (maj1 - maj2).abs() > 2e-3
                || (min1 - min2).abs() > 2e-3
            {
                return None;
            }
            Some(900.0 - dist_c * 1e-3)
        }
        (SurfKind::Other, SurfKind::Other) => {
            if dist_c < 0.5 && (prior.area - cand.area).abs() <= 0.1 * prior.area.max(1.0) {
                Some(500.0 - dist_c)
            } else {
                None
            }
        }
        _ => None,
    }
}

/// Remap surviving face names on `new_shape` from ordered `(name, FaceGeom, allow_flipped)` sources.
fn remap_face_names(
    fid: &str,
    gen_tag: &str,
    new_shape: &Shape,
    sources: &[(String, FaceGeom, bool)],
) -> Vec<String> {
    let faces = shape_faces_ordered(new_shape);
    let geoms: Vec<FaceGeom> = faces.iter().map(extract_face_geom).collect();
    let centroids: Vec<[f64; 3]> = geoms.iter().map(|g| g.centroid).collect();
    let mut names: Vec<String> = Vec::with_capacity(faces.len());
    for (idx, g) in geoms.iter().enumerate() {
        let mut best: Option<(f64, &str)> = None;
        for (sname, sg, allow_flip) in sources {
            if let Some(sc) = face_match_score(sg, g, *allow_flip) {
                if best.is_none_or(|(bs, _)| sc > bs) {
                    best = Some((sc, sname.as_str()));
                }
            }
        }
        if let Some((_, matched)) = best {
            // Strip any previous `#N` before re-deduping so split numbering stays clean.
            let base = matched.split('#').next().unwrap_or(matched);
            names.push(base.to_string());
        } else {
            names.push(format!("{fid}.{gen_tag}{idx}"));
        }
    }
    dedupe_names(&centroids, &mut names);
    names
}

/// Pair every face of `shape` (in `shape_faces_ordered` order) with its tracked face name.
fn shape_faces_and_names(
    shape: &Shape,
    face_names: &[String],
    fallback_prefix: &str,
) -> Vec<(Face, String)> {
    shape_faces_ordered(shape)
        .into_iter()
        .enumerate()
        .map(|(i, f)| {
            let nm = face_names
                .get(i)
                .cloned()
                .unwrap_or_else(|| format!("{fallback_prefix}.f{i}"));
            (f, nm)
        })
        .collect()
}

/// Remap surviving face names on `res_shape` using exact `occt-bop` `modified()` / `is_deleted()`
/// history first, falling back to geometric surface matching (`face_match_score`) ONLY for any
/// face not resolved by BOP history.
fn remap_face_names_with_bop_history<'a, FM, FD>(
    fid: &str,
    gen_tag: &str,
    res_shape: &Shape,
    orig_faces_and_names: &[(Face, String)],
    bop_modified: FM,
    bop_deleted: FD,
    fallback_srcs: &[(String, FaceGeom, bool)],
) -> Vec<String>
where
    FM: Fn(&Shape) -> &'a [Shape],
    FD: Fn(&Shape) -> bool,
{
    let mut fm = IndexedMapOfShape::new();
    top_exp::map_shapes(res_shape, ShapeEnum::Face, &mut fm);
    let n = fm.extent();
    let res_faces: Vec<Face> = (1..=n)
        .map(|i| Face::from_shape_unchecked(fm.find_key(i).clone()))
        .collect();
    let mut assigned: Vec<Option<String>> = vec![None; n];

    // 1. Exact BOP history mapping:
    //    - Modified/split faces via `bop.modified(orig_face)`.
    //    - Unmodified surviving faces via direct `is_same` lookup when `!bop.is_deleted(orig_face)`.
    //    Strip any previous `#N` before `dedupe_names` so split faces keep deterministic
    //    centroid-sorted `#2`, `#3` suffixes.
    for (orig_face, orig_name) in orig_faces_and_names {
        let base = orig_name.split('#').next().unwrap_or(orig_name);
        let mods = bop_modified(orig_face.as_shape());
        if !mods.is_empty() {
            for mf in mods {
                let idx = fm.find_index(mf);
                if idx > 0 && assigned[idx - 1].is_none() {
                    assigned[idx - 1] = Some(base.to_string());
                }
            }
        } else if !bop_deleted(orig_face.as_shape()) {
            let idx = fm.find_index(orig_face.as_shape());
            if idx > 0 && assigned[idx - 1].is_none() {
                assigned[idx - 1] = Some(base.to_string());
            }
        }
    }

    // 2. Fallback to geometric surface matching ONLY for faces unresolved by BOP history.
    let need_fallback = assigned.iter().any(Option::is_none);
    let mut centroids: Vec<[f64; 3]> = Vec::with_capacity(n);
    let mut names: Vec<String> = Vec::with_capacity(n);

    if need_fallback {
        for (idx, face) in res_faces.iter().enumerate() {
            let g = extract_face_geom(face);
            centroids.push(g.centroid);
            if let Some(nm) = assigned[idx].take() {
                names.push(nm);
            } else {
                let mut best: Option<(f64, &str)> = None;
                for (sname, sg, allow_flip) in fallback_srcs {
                    if let Some(sc) = face_match_score(sg, &g, *allow_flip) {
                        if best.is_none_or(|(bs, _)| sc > bs) {
                            best = Some((sc, sname.as_str()));
                        }
                    }
                }
                if let Some((_, matched)) = best {
                    let base = matched.split('#').next().unwrap_or(matched);
                    names.push(base.to_string());
                } else {
                    names.push(format!("{fid}.{gen_tag}{idx}"));
                }
            }
        }
    } else {
        for (idx, face) in res_faces.iter().enumerate() {
            centroids.push(extract_face_geom(face).centroid);
            names.push(assigned[idx].take().unwrap());
        }
    }

    dedupe_names(&centroids, &mut names);
    names
}

/// Fuse one or more `(Shape, face_names)` pairs in a single batched `Fuse::batch` pass
/// (falling back to sequential `Fuse::new` if batched ever reports errors on >2 inputs),
/// preserving face names via exact BOP `modified()` / `is_deleted()` history.
fn fuse_named_shapes(
    fid: &str,
    mut items: Vec<(Shape, Vec<String>)>,
    err_label: &str,
) -> Result<(Shape, Vec<String>), String> {
    if items.is_empty() {
        return Err(format!("{err_label}: no shapes to fuse"));
    }
    if items.len() == 1 {
        return Ok(items.pop().unwrap());
    }

    let mut orig_faces_and_names: Vec<(Face, String)> = Vec::new();
    let mut fallback_srcs: Vec<(String, FaceGeom, bool)> = Vec::new();
    let mut shapes: Vec<Shape> = Vec::with_capacity(items.len());
    for (idx, (sh, nms)) in items.iter().enumerate() {
        let prefix = format!("{fid}.u{idx}");
        let fn_pairs = shape_faces_and_names(sh, nms, &prefix);
        for (f, nm) in &fn_pairs {
            fallback_srcs.push((nm.clone(), extract_face_geom(f), false));
        }
        orig_faces_and_names.extend(fn_pairs);
        shapes.push(sh.clone());
    }

    let f = Fuse::batch(shapes);
    if f.is_done() && !f.has_errors() && face_count(f.shape()) > 0 {
        let res_shape = f.shape().clone();
        let res_names = remap_face_names_with_bop_history(
            fid,
            "gen",
            &res_shape,
            &orig_faces_and_names,
            |s| f.modified(s),
            |s| f.is_deleted(s),
            &fallback_srcs,
        );
        return Ok((res_shape, res_names));
    }

    // Clean sequential fallback when batched multi-tool fuse fails on >2 shapes.
    if items.len() > 2 {
        let mut iter = items.into_iter();
        let (mut acc_shape, mut acc_names) = iter.next().unwrap();
        for (step, (next_shape, next_names)) in iter.enumerate() {
            let mut step_orig = shape_faces_and_names(&acc_shape, &acc_names, fid);
            step_orig.extend(shape_faces_and_names(
                &next_shape,
                &next_names,
                &format!("{fid}.s{step}"),
            ));
            let step_fb: Vec<(String, FaceGeom, bool)> = step_orig
                .iter()
                .map(|(fc, nm)| (nm.clone(), extract_face_geom(fc), false))
                .collect();
            let sf = Fuse::new(acc_shape, next_shape);
            if !sf.is_done() || sf.has_errors() || face_count(sf.shape()) == 0 {
                return Err(format!("{err_label} failed"));
            }
            acc_shape = sf.shape().clone();
            acc_names = remap_face_names_with_bop_history(
                fid,
                "gen",
                &acc_shape,
                &step_orig,
                |s| sf.modified(s),
                |s| sf.is_deleted(s),
                &step_fb,
            );
        }
        return Ok((acc_shape, acc_names));
    }

    Err(format!("{err_label} failed"))
}

/// Cut one or more `(Shape, face_names)` tools from `target` in a single batched
/// `Cut::new_multi` pass (falling back to sequential `Cut::new` if batched ever reports
/// errors on >1 tools), preserving face names via exact BOP `modified()` / `is_deleted()` history.
fn cut_named_tools(
    fid: &str,
    target: (Shape, Vec<String>),
    tools: Vec<(Shape, Vec<String>)>,
    err_label: &str,
) -> Result<(Shape, Vec<String>), String> {
    if tools.is_empty() {
        return Ok(target);
    }

    let mut orig_faces_and_names = shape_faces_and_names(&target.0, &target.1, fid);
    let mut fallback_srcs: Vec<(String, FaceGeom, bool)> = orig_faces_and_names
        .iter()
        .map(|(f, nm)| (nm.clone(), extract_face_geom(f), false))
        .collect();
    let mut tool_shapes: Vec<Shape> = Vec::with_capacity(tools.len());
    for (idx, (ts, tn)) in tools.iter().enumerate() {
        let prefix = format!("{fid}.t{idx}");
        let tpairs = shape_faces_and_names(ts, tn, &prefix);
        for (f, nm) in &tpairs {
            fallback_srcs.push((nm.clone(), extract_face_geom(f), true));
        }
        orig_faces_and_names.extend(tpairs);
        tool_shapes.push(ts.clone());
    }

    let c = if tool_shapes.len() == 1 {
        Cut::new(target.0.clone(), tool_shapes.pop().unwrap())
    } else {
        Cut::new_multi(vec![target.0.clone()], tool_shapes)
    };
    if c.is_done() && !c.has_errors() {
        let res_shape = c.shape().clone();
        let res_names = if face_count(&res_shape) == 0 {
            Vec::new()
        } else {
            remap_face_names_with_bop_history(
                fid,
                "gen",
                &res_shape,
                &orig_faces_and_names,
                |s| c.modified(s),
                |s| c.is_deleted(s),
                &fallback_srcs,
            )
        };
        return Ok((res_shape, res_names));
    }

    // Clean sequential fallback when batched multi-tool cut fails on >1 tools.
    if tools.len() > 1 {
        let (mut acc_shape, mut acc_names) = target;
        for (step, (t_shape, t_names)) in tools.into_iter().enumerate() {
            let mut step_orig = shape_faces_and_names(&acc_shape, &acc_names, fid);
            let mut step_fb: Vec<(String, FaceGeom, bool)> = step_orig
                .iter()
                .map(|(fc, nm)| (nm.clone(), extract_face_geom(fc), false))
                .collect();
            let tpairs = shape_faces_and_names(&t_shape, &t_names, &format!("{fid}.t{step}"));
            for (fc, nm) in &tpairs {
                step_fb.push((nm.clone(), extract_face_geom(fc), true));
            }
            step_orig.extend(tpairs);
            let sc = Cut::new(acc_shape, t_shape);
            if !sc.is_done() || sc.has_errors() {
                return Err(format!("{err_label} failed"));
            }
            acc_shape = sc.shape().clone();
            if face_count(&acc_shape) == 0 {
                return Ok((acc_shape, Vec::new()));
            }
            acc_names = remap_face_names_with_bop_history(
                fid,
                "gen",
                &acc_shape,
                &step_orig,
                |s| sc.modified(s),
                |s| sc.is_deleted(s),
                &step_fb,
            );
        }
        return Ok((acc_shape, acc_names));
    }

    Err(format!("{err_label} failed"))
}

/// Intersect `target` sequentially with each tool in `tools` (`target ∩ t1 ∩ t2 ...`),
/// preserving face names via exact BOP `modified()` / `is_deleted()` history.
fn common_named_tools(
    fid: &str,
    target: (Shape, Vec<String>),
    tools: Vec<(Shape, Vec<String>)>,
    err_label: &str,
) -> Result<(Shape, Vec<String>), String> {
    let (mut acc_shape, mut acc_names) = target;
    for (step, (t_shape, t_names)) in tools.into_iter().enumerate() {
        let mut step_orig = shape_faces_and_names(&acc_shape, &acc_names, fid);
        let tpairs = shape_faces_and_names(&t_shape, &t_names, &format!("{fid}.i{step}"));
        step_orig.extend(tpairs);
        let step_fb: Vec<(String, FaceGeom, bool)> = step_orig
            .iter()
            .map(|(fc, nm)| (nm.clone(), extract_face_geom(fc), false))
            .collect();
        let cm = Common::new(acc_shape, t_shape);
        if !cm.is_done() || cm.has_errors() {
            return Err(format!("{err_label} failed"));
        }
        acc_shape = cm.shape().clone();
        if face_count(&acc_shape) == 0 {
            return Ok((acc_shape, Vec::new()));
        }
        acc_names = remap_face_names_with_bop_history(
            fid,
            "gen",
            &acc_shape,
            &step_orig,
            |s| cm.modified(s),
            |s| cm.is_deleted(s),
            &step_fb,
        );
    }
    Ok((acc_shape, acc_names))
}

/// Compute edge midpoint in 3D for deduplicating edges that share the same two faces.
fn edge_midpoint(e: &Edge) -> [f64; 3] {
    if let Ok((Some(c), f, l)) = bt::curve_transformed(e) {
        if f.is_finite() && l.is_finite() {
            if let Ok(p) = c.d0(0.5 * (f + l)) {
                return [p.x(), p.y(), p.z()];
            }
        }
    }
    let (v1, v2) = top_exp::vertices(e, false);
    let (p1, p2) = (bt::pnt(&v1), bt::pnt(&v2));
    [
        0.5 * (p1.x() + p2.x()),
        0.5 * (p1.y() + p2.y()),
        0.5 * (p1.z() + p2.z()),
    ]
}

/// Build `(Edge, edge_name, adjacent_faces)` for every edge on `shape`.
pub(crate) fn compute_body_edges(shape: &Shape, face_names: &[String]) -> Vec<(Edge, String, Vec<Face>)> {
    let mut fm = IndexedMapOfShape::new();
    top_exp::map_shapes(shape, ShapeEnum::Face, &mut fm);
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(shape, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    let n = ef.extent();
    let mut edges = Vec::with_capacity(n);
    let mut names = Vec::with_capacity(n);
    let mut mids = Vec::with_capacity(n);
    let mut adj_lists = Vec::with_capacity(n);

    for i in 1..=n {
        let e = Edge::from_shape_unchecked(ef.find_key(i).clone());
        let adj = ef.find_from_index(i);
        let mut fnames: Vec<&str> = Vec::new();
        let mut adj_faces: Vec<Face> = Vec::new();
        for fshape in adj {
            let fi = fm.find_index(fshape);
            if fi > 0 {
                if let Some(fnm) = face_names.get(fi - 1) {
                    fnames.push(fnm.as_str());
                }
            }
            adj_faces.push(Face::from_shape_unchecked(fshape.clone()));
        }
        fnames.sort_unstable();
        fnames.dedup();
        names.push(fnames.join("|"));
        mids.push(edge_midpoint(&e));
        edges.push(e);
        adj_lists.push(adj_faces);
    }

    dedupe_names(&mids, &mut names);
    edges
        .into_iter()
        .zip(names)
        .zip(adj_lists)
        .map(|((e, nm), adj)| (e, nm, adj))
        .collect()
}

// ---------------------------------------------------------------- evaluator state

#[derive(Clone, Debug)]
struct NamedFaceEntry {
    body_id: String,
    face: Face,
    frame: Option<PlaneFrame>,
}

struct EvalState {
    planes: HashMap<String, PlaneFrame>,
    sketches: HashMap<String, SketchData>,
    sketch_order: Vec<String>,
    face_sketches: HashSet<String>,
    /// For sketches placed on a model face (`face:<name>`), records the host `body_id`.
    sketch_host_body: HashMap<String, String>,
    /// Named 3D curves from `sketch3d` / `composite_curve` / `helix` features: `fid -> Vec<(entity_name, Edge)>`.
    curves: HashMap<String, Vec<(String, Edge)>>,
    /// Feature IDs of 3D helix curves (used by `sweep` to select Frenet mode, matching `gc-features`).
    helices: HashSet<String>,
    bodies: BTreeMap<String, Shape>,
    /// Insertion-ordered body IDs matching `gc-features::Regen::bodies` (`Vec<Body>`).
    body_order: Vec<String>,
    /// Body IDs absorbed into another surviving body via `add` / `boolean union`.
    body_aliases: HashMap<String, String>,
    /// Face names merged into another surviving face name (F15 unify aliases).
    face_aliases: HashMap<String, String>,
    /// Per-body face names aligned with `shape_faces_ordered(&bodies[body_id])`.
    body_face_names: HashMap<String, Vec<String>>,
    /// Global lookup `face_name -> NamedFaceEntry` kept synced with `bodies`.
    named_faces: HashMap<String, NamedFaceEntry>,
    /// Cutting tools of remove-type features (extrude remove, hole), for patterns/mirror.
    feature_cuts: HashMap<String, Vec<Shape>>,
    /// Added tools of add-type features, for patterns/mirror.
    feature_adds: HashMap<String, Vec<Shape>>,
    /// Body IDs created by each feature, for patterns/mirror/transform.
    feature_bodies: HashMap<String, Vec<String>>,
    /// Feature IDs that were non-suppressed and returned `FeatureOutcome::Skipped(_)`
    /// (e.g. unsupported `import`/`frame`/`derived`), used solely to cascade downstream
    /// references to those features into `Skipped` without masking genuine missing-body errors.
    skipped_features: HashSet<String>,
    /// Optional per-feature metadata published into `features_status[fid]["data"]`
    /// (e.g. `canvas` -> `{ "frame": { "origin", "x", "y", "n" } }`).
    feature_data: HashMap<String, Value>,
    /// Variables defined with explicit angle units (`deg`/`rad`).
    angle_vars: HashSet<String>,
}

impl EvalState {
    fn new(angle_vars: HashSet<String>) -> Self {
        Self {
            planes: HashMap::new(),
            sketches: HashMap::new(),
            sketch_order: Vec::new(),
            face_sketches: HashSet::new(),
            sketch_host_body: HashMap::new(),
            curves: HashMap::new(),
            helices: HashSet::new(),
            bodies: BTreeMap::new(),
            body_order: Vec::new(),
            body_aliases: HashMap::new(),
            face_aliases: HashMap::new(),
            body_face_names: HashMap::new(),
            named_faces: HashMap::new(),
            feature_cuts: HashMap::new(),
            feature_adds: HashMap::new(),
            feature_bodies: HashMap::new(),
            skipped_features: HashSet::new(),
            feature_data: HashMap::new(),
            angle_vars,
        }
    }

    /// True if a raw body/face/feature identifier (or any `.`-delimited segment, e.g.
    /// `fmwjp7wjnw5qr.m0`, `fmwjp8dr8ni31.0.fmwjp7wjnw5qr.m0`, `fmwub20jn8qua1.p1`)
    /// belongs to a non-suppressed feature that returned `FeatureOutcome::Skipped`.
    fn id_references_skipped(&self, raw_id: &str) -> bool {
        if self.skipped_features.is_empty() || raw_id.is_empty() {
            return false;
        }
        if self.skipped_features.contains(raw_id) {
            return true;
        }
        raw_id.split('.').any(|seg| self.skipped_features.contains(seg))
    }

    /// True if a GraphiCAD ref string (`body:`, `face:`, `edge:`, `vertex:`, `feature:`,
    /// `sketch:`, `plane:`, `spoint:`, `point:`, `sline:`, `region:`, `curve:`, or bare id)
    /// points to a feature in `skipped_features`.
    fn ref_references_skipped(&self, r: &str) -> bool {
        if self.skipped_features.is_empty() {
            return false;
        }
        let t = r.trim();
        if t.is_empty() {
            return false;
        }
        if let Some(rest) = t
            .strip_prefix("spoint:")
            .or_else(|| t.strip_prefix("point:"))
            .or_else(|| t.strip_prefix("sline:"))
            .or_else(|| t.strip_prefix("region:"))
            .or_else(|| t.strip_prefix("curve:"))
        {
            let sk_or_fid = rest.split(':').next().unwrap_or("");
            return self.id_references_skipped(sk_or_fid);
        }
        if let Some(rest) = t
            .strip_prefix("edge:")
            .or_else(|| t.strip_prefix("vertex:"))
        {
            return rest.split("--").any(|part| self.id_references_skipped(part));
        }
        let stripped = t
            .strip_prefix("body:")
            .or_else(|| t.strip_prefix("part:"))
            .or_else(|| t.strip_prefix("feature:"))
            .or_else(|| t.strip_prefix("sketch:"))
            .or_else(|| t.strip_prefix("plane:"))
            .or_else(|| t.strip_prefix("face:"))
            .unwrap_or(t);
        self.id_references_skipped(stripped)
    }

    fn set_body(&mut self, id: String, shape: Shape, face_names: Vec<String>) {
        if !self.bodies.contains_key(&id) {
            self.body_order.push(id.clone());
        }
        self.bodies.insert(id.clone(), shape);
        self.body_face_names.insert(id, face_names);
        self.rebuild_named_faces();
    }

    fn insert_body_at(&mut self, pos: usize, id: String, shape: Shape, face_names: Vec<String>) {
        if let Some(existing) = self.body_order.iter().position(|b| b == &id) {
            self.body_order.remove(existing);
        }
        let idx = pos.min(self.body_order.len());
        self.body_order.insert(idx, id.clone());
        self.bodies.insert(id.clone(), shape);
        self.body_face_names.insert(id, face_names);
        self.rebuild_named_faces();
    }

    fn remove_body(&mut self, id: &str) {
        self.bodies.remove(id);
        self.body_face_names.remove(id);
        self.body_order.retain(|b| b != id);
        self.rebuild_named_faces();
    }

    fn body_index(&self, id: &str) -> Option<usize> {
        self.body_order.iter().position(|b| b == id)
    }

    /// Push a newly created solid (or multi-solid compound) matching `gc-features/src/regen.rs::push_new`:
    /// single solid -> `body_id`, multi-solid compound -> `"{body_id}.0"`, `"{body_id}.1"`, ...
    /// mapping each solid's face names by face identity (`is_same`).
    fn push_new_body(
        &mut self,
        body_id: &str,
        owner_fid: &str,
        shape: Shape,
        face_names: Vec<String>,
    ) -> Vec<String> {
        let mut sm = IndexedMapOfShape::new();
        top_exp::map_shapes(&shape, ShapeEnum::Solid, &mut sm);
        let n_solids = sm.extent();
        if n_solids <= 1 {
            let id = body_id.to_string();
            self.set_body(id.clone(), shape, face_names);
            self.feature_bodies
                .entry(owner_fid.to_string())
                .or_default()
                .push(id.clone());
            return vec![id];
        }
        let all_faces = shape_faces_ordered(&shape);
        let mut created = Vec::with_capacity(n_solids);
        for s in 0..n_solids {
            let solid = sm.find_key(s + 1).clone();
            let s_faces = shape_faces_ordered(&solid);
            let fnames: Vec<String> = s_faces
                .iter()
                .enumerate()
                .map(|(i, f)| {
                    all_faces
                        .iter()
                        .position(|g| g.as_shape().is_same(f.as_shape()))
                        .and_then(|k| face_names.get(k).cloned())
                        .unwrap_or_else(|| format!("{body_id}.f{i}"))
                })
                .collect();
            let sid = format!("{body_id}.{s}");
            self.set_body(sid.clone(), solid, fnames);
            self.feature_bodies
                .entry(owner_fid.to_string())
                .or_default()
                .push(sid.clone());
            created.push(sid);
        }
        created
    }

    fn face_alias<'a>(&'a self, name: &'a str) -> Option<&'a str> {
        let mut cur = self.face_aliases.get(name)?.as_str();
        for _ in 0..self.face_aliases.len() {
            match self.face_aliases.get(cur) {
                Some(next) if next.as_str() != cur => cur = next.as_str(),
                _ => break,
            }
        }
        Some(cur)
    }

    fn body_alias<'a>(&'a self, id: &'a str) -> Option<&'a str> {
        let mut cur = self.body_aliases.get(id)?.as_str();
        for _ in 0..self.body_aliases.len() {
            match self.body_aliases.get(cur) {
                Some(next) if next.as_str() != cur => cur = next.as_str(),
                _ => break,
            }
        }
        Some(cur)
    }

    fn body_face_sources(&self, id: &str, allow_flip: bool) -> Vec<(String, FaceGeom, bool)> {
        let Some(shape) = self.bodies.get(id) else {
            return Vec::new();
        };
        let faces = shape_faces_ordered(shape);
        let names = self.body_face_names.get(id);
        faces
            .iter()
            .enumerate()
            .map(|(i, f)| {
                let nm = names
                    .and_then(|v| v.get(i))
                    .cloned()
                    .unwrap_or_else(|| format!("{id}.f{i}"));
                (nm, extract_face_geom(f), allow_flip)
            })
            .collect()
    }

    fn rebuild_named_faces(&mut self) {
        self.named_faces.clear();
        for bid in &self.body_order {
            let Some(shape) = self.bodies.get(bid) else {
                continue;
            };
            let faces = shape_faces_ordered(shape);
            let names = self.body_face_names.get(bid);
            for (i, face) in faces.into_iter().enumerate() {
                let nm = names
                    .and_then(|v| v.get(i))
                    .cloned()
                    .unwrap_or_else(|| format!("{bid}.f{i}"));
                let geom = extract_face_geom(&face);
                let frame = geom.plane_frame();
                self.named_faces.insert(
                    nm,
                    NamedFaceEntry {
                        body_id: bid.clone(),
                        face,
                        frame,
                    },
                );
            }
        }
    }

    fn lookup_face_exact_or_split(&self, name: &str) -> Option<&NamedFaceEntry> {
        if let Some(e) = self.named_faces.get(name) {
            return Some(e);
        }
        if let Some(aliased) = self.face_alias(name) {
            if let Some(e) = self.named_faces.get(aliased) {
                return Some(e);
            }
        }
        // Fallback: strip `#N` suffix if split numbering shifted.
        let base = name.split('#').next().unwrap_or(name);
        if base != name {
            if let Some(e) = self.named_faces.get(base) {
                return Some(e);
            }
            if let Some(aliased) = self.face_alias(base) {
                if let Some(e) = self.named_faces.get(aliased) {
                    return Some(e);
                }
            }
        }
        // Or match a split variant `{base}#2` when asking for `{base}`.
        let prefix = format!("{base}#");
        self.named_faces
            .iter()
            .find(|(k, _)| k.starts_with(&prefix))
            .map(|(_, v)| v)
    }

    fn find_face(&self, raw: &str) -> Option<&NamedFaceEntry> {
        let name = raw.strip_prefix("face:").unwrap_or(raw);
        if let Some(e) = self.lookup_face_exact_or_split(name) {
            return Some(e);
        }
        // Suffix aliases (`.top` <-> `.end`, `.bottom` <-> `.start`, `.cap` -> `.end`/`.start`).
        for (from, to) in [
            (".top", ".end"),
            (".bottom", ".start"),
            (".end", ".top"),
            (".start", ".bottom"),
            (".cap", ".end"),
            (".cap", ".start"),
        ] {
            if let Some(stem) = name.strip_suffix(from) {
                let alt = format!("{stem}{to}");
                if let Some(e) = self.lookup_face_exact_or_split(&alt) {
                    return Some(e);
                }
            }
        }
        // Direct body face index fallback: `<body_id>.f<N>`.
        if let Some((bid_raw, fidx_str)) = name.rsplit_once(".f") {
            if !fidx_str.is_empty() && fidx_str.bytes().all(|b| b.is_ascii_digit()) {
                if let Ok(fi) = fidx_str.parse::<usize>() {
                    for bid in self.resolve_body_ids(bid_raw) {
                        if let Some(names) = self.body_face_names.get(&bid) {
                            if let Some(actual) = names.get(fi) {
                                if let Some(e) = self.named_faces.get(actual) {
                                    return Some(e);
                                }
                            }
                        }
                    }
                }
            }
        }
        None
    }

    fn find_edge(&self, raw: &str) -> Option<(String, Edge, Vec<Face>)> {
        let name = raw.strip_prefix("edge:").unwrap_or(raw);

        // Direct body edge index fallback: `edge:<body_id>.e<N>`.
        if let Some((bid_raw, eidx_str)) = name.rsplit_once(".e") {
            if !eidx_str.is_empty() && eidx_str.bytes().all(|b| b.is_ascii_digit()) {
                if let Ok(ei) = eidx_str.parse::<usize>() {
                    for bid in self.resolve_body_ids(bid_raw) {
                        if let Some(shape) = self.bodies.get(&bid) {
                            let fnames = self
                                .body_face_names
                                .get(&bid)
                                .map(Vec::as_slice)
                                .unwrap_or(&[]);
                            let edges = compute_body_edges(shape, fnames);
                            if let Some((edge, _, adj)) = edges.into_iter().nth(ei) {
                                return Some((bid, edge, adj));
                            }
                        }
                    }
                }
            }
        }

        // Build candidate edge names matching `gc-features/src/regen/r6.rs::edge_aliases`:
        // A trailing `#<digits>` can be EITHER an edge-level disambiguator (two edges between the
        // same two faces) OR part of the last face's name (e.g. `ex1.end|ex1.side.l1#2`).
        let mut readings: Vec<(&str, Option<&str>)> = vec![(name, None)];
        if let Some((front, suf)) = name.rsplit_once('#') {
            if !suf.is_empty() && suf.bytes().all(|b| b.is_ascii_digit()) {
                readings.push((front, Some(suf)));
            }
        }

        let map_face_suffix = |f: &str| -> String {
            if let Some(a) = self.face_alias(f) {
                return a.to_string();
            }
            if let Some(stem) = f.strip_suffix(".top") {
                return format!("{stem}.end");
            }
            if let Some(stem) = f.strip_suffix(".bottom") {
                return format!("{stem}.start");
            }
            f.to_string()
        };

        let mut exact_candidates: Vec<String> = Vec::new();
        let mut base_candidates: Vec<String> = Vec::new();
        for (pair_part, edge_suf) in &readings {
            let mut raw_parts: Vec<&str> = pair_part.split('|').collect();
            raw_parts.sort_unstable();
            let sorted_raw = match edge_suf {
                Some(s) => format!("{}#{s}", raw_parts.join("|")),
                None => raw_parts.join("|"),
            };
            if !exact_candidates.contains(&sorted_raw) {
                exact_candidates.push(sorted_raw);
            }

            let mut aliased_parts: Vec<String> =
                pair_part.split('|').map(map_face_suffix).collect();
            aliased_parts.sort();
            aliased_parts.dedup();
            let sorted_aliased = match edge_suf {
                Some(s) => format!("{}#{s}", aliased_parts.join("|")),
                None => aliased_parts.join("|"),
            };
            if !exact_candidates.contains(&sorted_aliased) {
                exact_candidates.push(sorted_aliased);
            }

            let mut bp: Vec<String> = aliased_parts
                .iter()
                .map(|p| p.split('#').next().unwrap_or(p).to_string())
                .collect();
            bp.sort();
            bp.dedup();
            let base_key = bp.join("|");
            if !base_candidates.contains(&base_key) {
                base_candidates.push(base_key);
            }
        }

        // Pass 1 & 2: exact/canonical/alias match, recording first base-name fallback.
        let mut fallback: Option<(String, Edge, Vec<Face>)> = None;
        for bid in &self.body_order {
            let Some(shape) = self.bodies.get(bid) else {
                continue;
            };
            let fnames = self
                .body_face_names
                .get(bid)
                .map(Vec::as_slice)
                .unwrap_or(&[]);
            for (edge, ename, adj) in compute_body_edges(shape, fnames) {
                if ename == name || exact_candidates.iter().any(|c| c == &ename) {
                    return Some((bid.clone(), edge, adj));
                }
                if fallback.is_none() {
                    // Strip only edge-level `#<digits>` and per-face `#<digits>` safely.
                    let epair = match ename.rsplit_once('#') {
                        Some((f, s)) if !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()) => f,
                        _ => ename.as_str(),
                    };
                    let mut eparts: Vec<&str> = epair
                        .split('|')
                        .map(|p| p.split('#').next().unwrap_or(p))
                        .collect();
                    eparts.sort_unstable();
                    eparts.dedup();
                    let ebase = eparts.join("|");
                    if base_candidates.iter().any(|b| b == &ebase) {
                        fallback = Some((bid.clone(), edge, adj));
                    }
                }
            }
        }
        if fallback.is_some() {
            return fallback;
        }

        // Pass 3: coplanar / same-surface equivalence fallback.
        // Handles cases where `gc-features` merged two coplanar faces `ex1.end` and `ex2.end`
        // into `ex1.end` so the saved document names `edge:ex1.end|ex2.side.l1`, while
        // `occt-shadow` kept `ex1.end` and `ex2.end` separate on the same body.
        let pair_for_geom = match name.rsplit_once('#') {
            Some((f, s)) if !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()) && f.contains('|') => f,
            _ => name,
        };
        let parts: Vec<&str> = pair_for_geom.split('|').collect();
        if parts.len() == 2 {
            if let (Some(fa), Some(fb)) = (self.find_face(parts[0]), self.find_face(parts[1])) {
                if fa.body_id == fb.body_id {
                    let bid = fa.body_id.clone();
                    if let Some(shape) = self.bodies.get(&bid) {
                        let ga = extract_face_geom(&fa.face);
                        let gb = extract_face_geom(&fb.face);
                        let fnames = self
                            .body_face_names
                            .get(&bid)
                            .map(Vec::as_slice)
                            .unwrap_or(&[]);
                        for (edge, _, adj) in compute_body_edges(shape, fnames) {
                            if adj.len() < 2 {
                                continue;
                            }
                            let g0 = extract_face_geom(&adj[0]);
                            let g1 = extract_face_geom(&adj[1]);
                            let direct =
                                faces_same_surface(&ga, &g0) && faces_same_surface(&gb, &g1);
                            let swapped =
                                faces_same_surface(&ga, &g1) && faces_same_surface(&gb, &g0);
                            if direct || swapped {
                                return Some((bid, edge, adj));
                            }
                        }
                    }
                }
            }
        }
        None
    }

    fn resolve_plane_frame(&self, r: &str) -> Result<PlaneFrame, String> {
        if let Some(name) = r.strip_prefix("plane:") {
            return PlaneFrame::principal(name)
                .ok_or_else(|| format!("unknown principal plane `{name}`"));
        }
        if let Some(spec) = r.strip_prefix("frame:") {
            return PlaneFrame::parse(spec);
        }
        if let Some(fid) = r.strip_prefix("feature:") {
            return self
                .planes
                .get(fid)
                .copied()
                .ok_or_else(|| format!("unknown plane feature `{fid}`"));
        }
        if let Some(fname) = r.strip_prefix("face:") {
            let entry = self
                .find_face(fname)
                .ok_or_else(|| format!("unknown face `{fname}`"))?;
            return entry
                .frame
                .ok_or_else(|| format!("face `{fname}` is not planar"));
        }
        Err(format!("unsupported plane ref `{r}`"))
    }

    fn resolve_point(&self, r: &str) -> Result<[f64; 3], String> {
        let rest = r
            .strip_prefix("spoint:")
            .or_else(|| r.strip_prefix("point:"));
        if let Some(rest) = rest {
            if let Some((sk_id, pid)) = rest.split_once(':') {
                let sk = self
                    .sketches
                    .get(sk_id)
                    .ok_or_else(|| format!("unknown sketch `{sk_id}`"))?;
                let p2 = sk
                    .points
                    .get(pid)
                    .ok_or_else(|| format!("unknown point `{pid}` in sketch `{sk_id}`"))?;
                return Ok(sk.frame.to_world_arr(*p2));
            }
        }
        if let Some(ename) = r.strip_prefix("edge:") {
            let (_, edge, _) = self
                .find_edge(ename)
                .ok_or_else(|| format!("unknown edge `{ename}`"))?;
            if let Ok((Some(c), _, _)) = bt::curve_transformed(&edge) {
                if let Curve::Circle(circ) = c.as_ref() {
                    let loc = circ.location();
                    return Ok([loc.x(), loc.y(), loc.z()]);
                }
            }
            return Ok(edge_midpoint(&edge));
        }
        if let Some(vname) = r.strip_prefix("vertex:") {
            if let Some((pt, _)) = self.find_vertex(vname) {
                return Ok(pt);
            }
            return Err(format!("unknown vertex `{vname}`"));
        }
        Err(format!("unsupported point ref `{r}`"))
    }

    /// Resolve a `vertex:<faceA>|<faceB>|<faceC>[#N]` ref into `(3D point, optional planar normal)`.
    fn find_vertex(&self, raw: &str) -> Option<([f64; 3], Option<[f64; 3]>)> {
        let name = raw.strip_prefix("vertex:").unwrap_or(raw);
        let pair_part = match name.rsplit_once('#') {
            Some((f, s)) if !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()) => f,
            _ => name,
        };
        let mut want: Vec<String> = pair_part
            .split('|')
            .map(|f| {
                let f = self.face_alias(f).unwrap_or(f);
                f.split('#').next().unwrap_or(f).to_string()
            })
            .collect();
        want.sort();
        want.dedup();
        if want.is_empty() {
            return None;
        }
        for bid in &self.body_order {
            let Some(shape) = self.bodies.get(bid) else {
                continue;
            };
            let fnames = self
                .body_face_names
                .get(bid)
                .map(Vec::as_slice)
                .unwrap_or(&[]);
            let mut fm = IndexedMapOfShape::new();
            top_exp::map_shapes(shape, ShapeEnum::Face, &mut fm);
            let mut vf = IndexedDataMapOfShapeListOfShape::new();
            top_exp::map_shapes_and_ancestors(shape, ShapeEnum::Vertex, ShapeEnum::Face, &mut vf);
            for i in 1..=vf.extent() {
                let v = Vertex::from_shape_unchecked(vf.find_key(i).clone());
                let adj = vf.find_from_index(i);
                let mut vfaces: Vec<String> = Vec::new();
                let mut best_plane_normal: Option<(f64, [f64; 3])> = None;
                for fs in adj {
                    let fi = fm.find_index(fs);
                    if fi > 0 {
                        if let Some(fnm) = fnames.get(fi - 1) {
                            let base = fnm.split('#').next().unwrap_or(fnm).to_string();
                            vfaces.push(base);
                        }
                        let face = Face::from_shape_unchecked(fs.clone());
                        let g = extract_face_geom(&face);
                        if let SurfKind::Plane { normal, .. } = g.surf {
                            let area = occt_gprop::surface_properties(face.as_shape(), false)
                                .map(|p| p.mass())
                                .unwrap_or(1.0);
                            if best_plane_normal.is_none_or(|(ba, _)| area > ba) {
                                best_plane_normal = Some((area, norm3(normal)));
                            }
                        }
                    }
                }
                vfaces.sort();
                vfaces.dedup();
                if vfaces == want || want.iter().all(|w| vfaces.contains(w)) {
                    let p = bt::pnt(&v);
                    return Some(([p.x(), p.y(), p.z()], best_plane_normal.map(|(_, n)| n)));
                }
            }
        }
        None
    }

    fn resolve_axis(&self, r: &str) -> Result<([f64; 3], [f64; 3]), String> {
        if let Some(ax) = r.strip_prefix("axis:") {
            return match ax {
                "x" | "X" => Ok(([0.0; 3], [1.0, 0.0, 0.0])),
                "y" | "Y" => Ok(([0.0; 3], [0.0, 1.0, 0.0])),
                "z" | "Z" => Ok(([0.0; 3], [0.0, 0.0, 1.0])),
                _ => Err(format!("unknown axis `{ax}`")),
            };
        }
        if let Some(rest) = r
            .strip_prefix("sline:")
            .or_else(|| r.strip_prefix("line:"))
        {
            if let Some((sk_id, eid)) = rest.split_once(':') {
                let sk = self
                    .sketches
                    .get(sk_id)
                    .ok_or_else(|| format!("unknown sketch `{sk_id}`"))?;
                return sk
                    .line_axis(eid)
                    .ok_or_else(|| format!("entity `{eid}` in sketch `{sk_id}` is not a line"));
            }
        }
        if let Some(ename) = r.strip_prefix("edge:") {
            let (_, edge, _) = self
                .find_edge(ename)
                .ok_or_else(|| format!("unknown edge `{ename}`"))?;
            if let Ok((Some(c), f, l)) = bt::curve_transformed(&edge) {
                match c.as_ref() {
                    Curve::Line(lin) => {
                        let p = c.d0(f).unwrap_or(*lin.position().location());
                        let d = lin.position().direction();
                        return Ok(([p.x(), p.y(), p.z()], norm3([d.x(), d.y(), d.z()])));
                    }
                    Curve::Circle(circ) => {
                        let loc = circ.location();
                        let d = circ.axis().direction();
                        return Ok(([loc.x(), loc.y(), loc.z()], norm3([d.x(), d.y(), d.z()])));
                    }
                    _ => {
                        if let (Ok(p1), Ok(p2)) = (c.d0(f), c.d0(l)) {
                            let d = [p2.x() - p1.x(), p2.y() - p1.y(), p2.z() - p1.z()];
                            if len3(d) > 1e-9 {
                                return Ok(([p1.x(), p1.y(), p1.z()], norm3(d)));
                            }
                        }
                    }
                }
            }
            return Err(format!("edge `{ename}` has no axis direction"));
        }
        if let Some(fname) = r.strip_prefix("face:") {
            let entry = self
                .find_face(fname)
                .ok_or_else(|| format!("unknown face `{fname}`"))?;
            let g = extract_face_geom(&entry.face);
            return match g.surf {
                SurfKind::Cylinder { origin, dir, .. }
                | SurfKind::Cone { origin, dir, .. }
                | SurfKind::Torus {
                    center: origin,
                    dir,
                    ..
                } => Ok((origin, norm3(dir))),
                SurfKind::Plane { normal, .. } => Ok((g.centroid, norm3(normal))),
                _ => Err(format!("face `{fname}` has no axis or normal")),
            };
        }
        if let Some(pname) = r.strip_prefix("plane:") {
            let f = PlaneFrame::principal(pname)
                .ok_or_else(|| format!("unknown plane `{pname}`"))?;
            return Ok((f.origin, f.n));
        }
        Err(format!("unsupported axis ref `{r}`"))
    }

    /// Resolve a body reference (`body:`, `part:`, `feature:`, `face:`, `all`, or bare id)
    /// into all matching live body IDs in `body_order`.
    fn resolve_body_ids(&self, r: &str) -> Vec<String> {
        let trimmed = r.trim();
        if trimmed.is_empty() {
            return Vec::new();
        }
        if trimmed.eq_ignore_ascii_case("all") {
            return self.body_order.clone();
        }
        if let Some(fname) = trimmed.strip_prefix("face:") {
            if let Some(entry) = self.find_face(fname) {
                return vec![entry.body_id.clone()];
            }
            // Fallback: `face:<body_id>.*` when the named face itself didn't resolve.
            if let Some((stem, _)) = fname.split_once('.') {
                let by_stem = self.resolve_body_ids(stem);
                if !by_stem.is_empty() {
                    return by_stem;
                }
            }
            return Vec::new();
        }
        if let Some(fid) = trimmed.strip_prefix("feature:") {
            let mut out = Vec::new();
            if let Some(bids) = self.feature_bodies.get(fid) {
                for b in bids {
                    if self.bodies.contains_key(b) && !out.contains(b) {
                        out.push(b.clone());
                    } else if let Some(al) = self.body_alias(b) {
                        if self.bodies.contains_key(al) && !out.iter().any(|x| x == al) {
                            out.push(al.to_string());
                        }
                    }
                }
            }
            let prefix = format!("{fid}.");
            for b in &self.body_order {
                if (b == fid || b.starts_with(&prefix)) && !out.contains(b) {
                    out.push(b.clone());
                }
            }
            if out.is_empty() {
                if let Some(al) = self.body_alias(fid) {
                    if self.bodies.contains_key(al) {
                        out.push(al.to_string());
                    }
                }
            }
            return out;
        }

        let id = trimmed
            .strip_prefix("body:")
            .or_else(|| trimmed.strip_prefix("part:"))
            .unwrap_or(trimmed);

        // 1. Exact live body match.
        if self.bodies.contains_key(id) {
            return vec![id.to_string()];
        }
        // 2. Follow merged-body alias chain (`add` / `boolean union`).
        if let Some(al) = self.body_alias(id) {
            if self.bodies.contains_key(al) {
                return vec![al.to_string()];
            }
        }
        // 3. Split-body children (`{id}.0`, `{id}.1`, ... or pattern/transform copies `{id}.*`).
        let prefix = format!("{id}.");
        let children: Vec<String> = self
            .body_order
            .iter()
            .filter(|k| k.starts_with(&prefix))
            .cloned()
            .collect();
        if !children.is_empty() {
            return children;
        }
        // 4. Feature-body map (e.g. caller passed bare feature ID).
        if let Some(bids) = self.feature_bodies.get(id) {
            let live: Vec<String> = bids
                .iter()
                .filter_map(|b| {
                    if self.bodies.contains_key(b) {
                        Some(b.clone())
                    } else {
                        self.body_alias(b)
                            .filter(|al| self.bodies.contains_key(*al))
                            .map(str::to_string)
                    }
                })
                .collect();
            if !live.is_empty() {
                return live;
            }
        }
        // 5. Numeric `.N` suffix fallback (e.g. `transform(copy)` body index shifted by a skipped
        //    feature, or caller asked for `{fid}.0` on a single-solid body stored as `{fid}`).
        if let Some((base, num_str)) = id.rsplit_once('.') {
            if !num_str.is_empty() && num_str.bytes().all(|b| b.is_ascii_digit()) {
                if let Ok(idx) = num_str.parse::<usize>() {
                    if let Some(bids) = self.feature_bodies.get(base) {
                        let live: Vec<String> = bids
                            .iter()
                            .filter(|b| self.bodies.contains_key(*b))
                            .cloned()
                            .collect();
                        if let Some(picked) = live.get(idx) {
                            return vec![picked.clone()];
                        }
                        if live.len() == 1 {
                            return live;
                        }
                    }
                    if idx == 0 && self.bodies.contains_key(base) {
                        return vec![base.to_string()];
                    }
                    if let Some(al) = self.body_alias(base) {
                        if self.bodies.contains_key(al) {
                            return vec![al.to_string()];
                        }
                    }
                }
            }
        }
        Vec::new()
    }

    fn resolve_body_id(&self, r: &str) -> Option<String> {
        self.resolve_body_ids(r).into_iter().next()
    }

    /// How far a through-all feature from `origin` along `dir` must reach to clear every body.
    fn through_reach(&self, origin: [f64; 3], dir: [f64; 3], scope: &[String]) -> f64 {
        let mut ahead: Option<f64> = None;
        for (bid, shape) in &self.bodies {
            if !scope.is_empty() && !scope.contains(bid) {
                continue;
            }
            if let Some(bb) = shape_bbox(shape) {
                for i in 0..8 {
                    let c = [
                        if i & 1 == 0 { bb[0] } else { bb[3] },
                        if i & 2 == 0 { bb[1] } else { bb[4] },
                        if i & 4 == 0 { bb[2] } else { bb[5] },
                    ];
                    let d = dot3(sub3(c, origin), dir);
                    ahead = Some(ahead.map_or(d, |a| a.max(d)));
                }
            }
        }
        match ahead {
            None => 100.0,
            Some(a) => {
                let a = a.max(0.0);
                a + (0.1 * a).max(2.0)
            }
        }
    }
}

fn eval_studio_inner(
    name: &str,
    tab_kind: &Value,
    run_mesh: bool,
    solved_sketches: Option<&Value>,
) -> StudioReport {
    let t0 = Instant::now();
    let mut angle_vars = HashSet::new();
    let vars = if let Some(vmap) = tab_kind.get("variables").and_then(|v| v.as_object()) {
        for (k, v) in vmap {
            if let Some(s) = v.as_str() {
                if has_angle_unit(s) {
                    angle_vars.insert(k.clone());
                }
            }
        }
        resolve_variables(vmap)
    } else {
        HashMap::new()
    };

    let mut features: Vec<&Value> = tab_kind
        .get("features")
        .and_then(|v| v.as_object())
        .map(|m| m.values().collect())
        .unwrap_or_default();
    features.sort_by_key(|f| f.get("order").and_then(|v| v.as_str()).unwrap_or(""));

    let mut state = EvalState::new(angle_vars);
    let mut feat_reports = Vec::with_capacity(features.len());

    for feat in features {
        let fid = feat
            .get("id")
            .and_then(|v| v.as_str())
            .unwrap_or("?")
            .to_string();
        let fname = feat
            .get("name")
            .and_then(|v| v.as_str())
            .unwrap_or(&fid)
            .to_string();
        let fkind = feat
            .get("kind")
            .and_then(|v| v.as_str())
            .unwrap_or("unknown")
            .to_string();
        let order = feat
            .get("order")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string();
        let suppressed = feat
            .get("suppressed")
            .and_then(|v| v.as_bool())
            .unwrap_or(false);
        let ft0 = Instant::now();

        if suppressed {
            feat_reports.push(FeatureReport {
                id: fid,
                name: fname,
                kind: fkind,
                order,
                time_ms: 0.0,
                outcome: FeatureOutcome::Skipped("suppressed".to_string()),
                primary_solids: 0,
                primary_faces: 0,
                primary_volume: None,
            });
            continue;
        }

        let empty_map = serde_json::Map::new();
        let params = feat
            .get("params")
            .and_then(|v| v.as_object())
            .unwrap_or(&empty_map);

        let step_res = catch_unwind(AssertUnwindSafe(|| {
            eval_feature(&fid, &fkind, params, &vars, solved_sketches, &mut state)
        }));

        let outcome = match step_res {
            Ok(o) => o,
            Err(payload) => FeatureOutcome::Panic(format_panic_payload(&*payload)),
        };
        if matches!(outcome, FeatureOutcome::Skipped(_)) {
            state.skipped_features.insert(fid.clone());
        }

        let (primary_solids, primary_faces, primary_volume) =
            if let Some(b) = state.bodies.values().next() {
                let mut sm = IndexedMapOfShape::new();
                top_exp::map_shapes(b, ShapeEnum::Solid, &mut sm);
                let mut fm = IndexedMapOfShape::new();
                top_exp::map_shapes(b, ShapeEnum::Face, &mut fm);
                let vol = occt_gprop::volume_properties(b, false, false)
                    .ok()
                    .map(|p| p.mass());
                (sm.extent(), fm.extent(), vol)
            } else {
                (0, 0, None)
            };

        feat_reports.push(FeatureReport {
            id: fid,
            name: fname,
            kind: fkind,
            order,
            time_ms: ft0.elapsed().as_secs_f64() * 1000.0,
            outcome,
            primary_solids,
            primary_faces,
            primary_volume,
        });
    }

    let body_reports = state
        .body_order
        .into_iter()
        .filter_map(|id| {
            state.bodies.remove(&id).map(|shape| BodyReport {
                id,
                metrics: measure_shape(&shape, run_mesh),
            })
        })
        .collect();

    StudioReport {
        name: name.to_string(),
        time_ms: t0.elapsed().as_secs_f64() * 1000.0,
        features: feat_reports,
        bodies: body_reports,
        panicked: None,
    }
}

/// One rebuilt body returned by [`eval_studio_for_worker`].
pub struct WorkerBody {
    pub id: String,
    pub name: String,
    pub shape: Shape,
    pub face_names: Vec<String>,
    pub edge_names: Vec<String>,
    pub valid: bool,
}

/// Result of evaluating a PartStudio for live worker serving.
pub struct WorkerStudioResult {
    pub regen_ms: f64,
    pub eligible: bool,
    pub fallback_reason: Option<String>,
    pub features_status: BTreeMap<String, Value>,
    pub planes: HashMap<String, PlaneFrame>,
    pub sketch_frames: HashMap<String, PlaneFrame>,
    pub bodies: Vec<WorkerBody>,
}

impl WorkerStudioResult {
    fn ineligible(regen_ms: f64, reason: impl Into<String>) -> Self {
        Self {
            regen_ms,
            eligible: false,
            fallback_reason: Some(reason.into()),
            features_status: BTreeMap::new(),
            planes: HashMap::new(),
            sketch_frames: HashMap::new(),
            bodies: Vec::new(),
        }
    }
}

fn is_supported_feature_kind(kind: &str) -> bool {
    matches!(
        kind,
        "plane"
            | "sketch"
            | "extrude"
            | "sheet_metal"
            | "fillet"
            | "chamfer"
            | "full_round"
            | "face_fillet"
            | "height_field_slab"
            | "hole"
            | "boolean"
            | "transform"
            | "linear_pattern"
            | "circular_pattern"
            | "mirror"
            | "loft"
            | "shell"
            | "offset"
            | "unify"
            | "unify_same_domain"
            | "revolve"
            | "sweep"
            | "pipe"
            | "split"
            | "sketch3d"
            | "composite_curve"
            | "helix"
            | "canvas"
            | "remove_parts"
            | "draft"
            | "delete_face"
            | "offset_face"
            | "move_face"
            | "thicken"
            | "motion_sweep"
            | "ellipsoid"
            | "transition_loft"
            | "minkowski_sum"
    )
}

/// True for a feature only occt-rs builds (gc-features' `regen::needs_occt_rs`, which gc-server
/// routes by): OCCT has no such operation, so a failure is not a reason to fall back to it. The
/// feature reports the kernel's message and the rebuild stops there, as gc-features stops a
/// Component at an error it can't pass. Some kinds are occt-rs only for some values of a
/// parameter: a fillet whose section is not circular.
pub fn occt_rs_only(kind: &str, params: &serde_json::Map<String, Value>) -> bool {
    match kind {
        "motion_sweep" | "transition_loft" | "minkowski_sum" => true,
        "chamfer" => param_choice(params, "type", "equal") == "variable",
        "loft" => !param_refs(params, "guides").is_empty(),
        "fillet" => {
            param_choice(params, "type", "constant") != "variable"
                && matches!(
                    param_choice(params, "section", "circular"),
                    "conic" | "curvature" | "elliptic" | "bezier"
                )
        }
        _ => false,
    }
}

/// Evaluate a single `part_studio` JSON (`tab_kind`) for live serving in `POST /worker/rebuild`.
///
/// Fails fast (`eligible = false`) if any non-suppressed feature is unsupported, errors, panics,
/// is skipped, or if any rebuilt body fails `occt_check::Analyzer::is_valid_shape()`.
pub fn eval_studio_for_worker(tab_kind: &Value) -> WorkerStudioResult {
    eval_studio_for_worker_with_solved(tab_kind, None)
}

/// Evaluate a single `part_studio` JSON (`tab_kind`) for live serving in `POST /worker/rebuild`,
/// optionally consuming pre-solved sketch coordinates & regions from `gc-sketch` (`solved_sketches`).
pub fn eval_studio_for_worker_with_solved(
    tab_kind: &Value,
    solved_sketches: Option<&Value>,
) -> WorkerStudioResult {
    let t0 = Instant::now();
    match catch_unwind(AssertUnwindSafe(|| {
        eval_studio_for_worker_inner(tab_kind, solved_sketches, t0)
    })) {
        Ok(res) => res,
        Err(payload) => WorkerStudioResult::ineligible(
            t0.elapsed().as_secs_f64() * 1000.0,
            format!("panic: {}", format_panic_payload(&*payload)),
        ),
    }
}

fn eval_studio_for_worker_inner(
    tab_kind: &Value,
    solved_sketches: Option<&Value>,
    t0: Instant,
) -> WorkerStudioResult {
    let ms_since = || t0.elapsed().as_secs_f64() * 1000.0;

    if let Some(ty) = tab_kind.get("type").and_then(Value::as_str) {
        if ty != "part_studio" {
            return WorkerStudioResult::ineligible(
                ms_since(),
                format!("unsupported tab type `{ty}`"),
            );
        }
    }
    if let Some(rb) = tab_kind.get("rollback").and_then(Value::as_str) {
        if !rb.is_empty() {
            return WorkerStudioResult::ineligible(ms_since(), "rollback active");
        }
    }

    let mut features: Vec<&Value> = tab_kind
        .get("features")
        .and_then(Value::as_object)
        .map(|m| m.values().collect())
        .unwrap_or_default();
    features.sort_by_key(|f| f.get("order").and_then(Value::as_str).unwrap_or(""));

    // Fast pre-flight: reject unsupported feature kinds before doing any geometry work.
    for feat in &features {
        let suppressed = feat
            .get("suppressed")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        if suppressed {
            continue;
        }
        let fkind = feat
            .get("kind")
            .and_then(Value::as_str)
            .unwrap_or("unknown");
        if !is_supported_feature_kind(fkind) {
            return WorkerStudioResult::ineligible(
                ms_since(),
                format!("unsupported feature kind `{fkind}`"),
            );
        }
    }

    let mut angle_vars = HashSet::new();
    let vars = if let Some(vmap) = tab_kind.get("variables").and_then(Value::as_object) {
        for (k, v) in vmap {
            if let Some(s) = v.as_str() {
                if has_angle_unit(s) {
                    angle_vars.insert(k.clone());
                }
            }
        }
        resolve_variables(vmap)
    } else {
        HashMap::new()
    };

    let mut state = EvalState::new(angle_vars);
    let mut features_status: BTreeMap<String, Value> = BTreeMap::new();
    let empty_map = serde_json::Map::new();

    // Set when an occt-rs-only feature fails: it and every later feature report it, and the
    // bodies are those before it.
    let mut stopped_at: Option<String> = None;
    for feat in features {
        let fid = feat
            .get("id")
            .and_then(Value::as_str)
            .unwrap_or("?")
            .to_string();
        let fkind = feat
            .get("kind")
            .and_then(Value::as_str)
            .unwrap_or("unknown");
        let suppressed = feat
            .get("suppressed")
            .and_then(Value::as_bool)
            .unwrap_or(false);

        if let Some(stop) = &stopped_at {
            if !suppressed {
                features_status.insert(
                    fid,
                    json!({
                        "status": "error",
                        "message": format!("not rebuilt: the rebuild stopped at `{stop}`"),
                    }),
                );
                continue;
            }
        }
        if suppressed {
            features_status.insert(
                fid,
                json!({
                    "status": "ok",
                    "message": "suppressed",
                }),
            );
            continue;
        }

        let params = feat
            .get("params")
            .and_then(Value::as_object)
            .unwrap_or(&empty_map);

        let ft0 = Instant::now();
        let step_res = catch_unwind(AssertUnwindSafe(|| {
            eval_feature(&fid, fkind, params, &vars, solved_sketches, &mut state)
        }));
        let fms = (ft0.elapsed().as_secs_f64() * 100_000.0).round() / 100.0;

        let occt_rs_only = occt_rs_only(fkind, params);
        let failure = match &step_res {
            Ok(FeatureOutcome::Ok) => None,
            Ok(FeatureOutcome::Err(m))
            | Ok(FeatureOutcome::Panic(m))
            | Ok(FeatureOutcome::Skipped(m)) => Some(m.clone()),
            Err(payload) => Some(format!("panic: {}", format_panic_payload(&**payload))),
        };
        if let (true, Some(msg)) = (occt_rs_only, failure) {
            // OCCT can't build this kind either, so declining would only trade the kernel's
            // reason for "not available": report it on the feature instead.
            state.feature_data.remove(&fid);
            features_status.insert(
                fid.clone(),
                json!({
                    "status": "error",
                    "message": msg,
                    "ms": fms,
                }),
            );
            stopped_at = Some(fid);
            continue;
        }
        match step_res {
            Ok(FeatureOutcome::Ok) => {
                let mut status_obj = json!({
                    "status": "ok",
                    "ms": fms,
                });
                if let Some(data) = state.feature_data.remove(&fid) {
                    status_obj["data"] = data;
                }
                features_status.insert(fid, status_obj);
            }
            Ok(FeatureOutcome::Err(msg)) => {
                return WorkerStudioResult::ineligible(
                    ms_since(),
                    format!("feature `{fid}` ({fkind}) error: {msg}"),
                );
            }
            Ok(FeatureOutcome::Panic(msg)) => {
                return WorkerStudioResult::ineligible(
                    ms_since(),
                    format!("feature `{fid}` ({fkind}) panic: {msg}"),
                );
            }
            Ok(FeatureOutcome::Skipped(reason)) => {
                return WorkerStudioResult::ineligible(
                    ms_since(),
                    format!("feature `{fid}` ({fkind}) skipped: {reason}"),
                );
            }
            Err(payload) => {
                return WorkerStudioResult::ineligible(
                    ms_since(),
                    format!(
                        "feature `{fid}` ({fkind}) panic: {}",
                        format_panic_payload(&*payload)
                    ),
                );
            }
        }
    }

    let parts_meta = tab_kind
        .get("collections")
        .and_then(|c| c.get("parts"))
        .and_then(Value::as_object);

    let mut bodies = Vec::with_capacity(state.body_order.len());
    for (idx, id) in state.body_order.into_iter().enumerate() {
        let Some(shape) = state.bodies.remove(&id) else {
            continue;
        };
        let valid = shape_is_valid_brep(&shape);
        if !valid {
            return WorkerStudioResult::ineligible(
                ms_since(),
                format!("body `{id}` failed B-Rep validity check"),
            );
        }

        let face_count = shape_faces_ordered(&shape).len();
        let mut face_names = state.body_face_names.remove(&id).unwrap_or_default();
        while face_names.len() < face_count {
            let i = face_names.len();
            face_names.push(format!("{id}.f{i}"));
        }
        face_names.truncate(face_count);

        let edge_names = compute_body_edges(&shape, &face_names)
            .into_iter()
            .map(|(_, nm, _)| nm)
            .collect();

        let name = parts_meta
            .and_then(|m| m.get(&id))
            .and_then(|p| p.get("name"))
            .and_then(Value::as_str)
            .filter(|s| !s.is_empty())
            .map(str::to_string)
            .unwrap_or_else(|| format!("Part {}", idx + 1));

        bodies.push(WorkerBody {
            id,
            name,
            shape,
            face_names,
            edge_names,
            valid,
        });
    }

    let sketch_frames = state
        .sketches
        .into_iter()
        .map(|(k, sk)| (k, sk.frame))
        .collect();

    WorkerStudioResult {
        regen_ms: ms_since(),
        eligible: true,
        fallback_reason: None,
        features_status,
        planes: state.planes,
        sketch_frames,
        bodies,
    }
}

// ---------------------------------------------------------------- parameter helpers

fn param_expr(
    params: &serde_json::Map<String, Value>,
    key: &str,
    vars: &HashMap<String, f64>,
) -> Result<f64, String> {
    let p = params
        .get(key)
        .ok_or_else(|| format!("missing param `{key}`"))?;
    match p.get("v") {
        Some(Value::String(s)) => {
            let t = s.trim();
            if t.is_empty() || t.eq_ignore_ascii_case("auto") {
                return Err(format!("param `{key}` is auto/empty"));
            }
            eval_expr(t, vars)
        }
        Some(Value::Number(n)) => n.as_f64().ok_or_else(|| format!("bad number for `{key}`")),
        _ => Err(format!("param `{key}` is not an expression")),
    }
}

fn has_angle_unit(s: &str) -> bool {
    let bytes = s.as_bytes();
    for unit in ["deg", "rad"] {
        let ub = unit.as_bytes();
        let mut i = 0;
        while i + ub.len() <= bytes.len() {
            if &bytes[i..i + ub.len()] == ub {
                let left_ok = i == 0 || !(bytes[i - 1].is_ascii_alphanumeric() || bytes[i - 1] == b'_');
                let right_ok = i + ub.len() == bytes.len()
                    || !(bytes[i + ub.len()].is_ascii_alphanumeric() || bytes[i + ub.len()] == b'_');
                if left_ok && right_ok {
                    return true;
                }
            }
            i += 1;
        }
    }
    false
}

fn references_angle_var(s: &str, angle_vars: &HashSet<String>) -> bool {
    if angle_vars.is_empty() {
        return false;
    }
    for tok in s.split(|c: char| !(c.is_ascii_alphanumeric() || c == '_')) {
        if !tok.is_empty() && angle_vars.contains(tok) {
            return true;
        }
    }
    false
}

/// Evaluate an angle parameter in **degrees** (handling `"45 deg"`, `"0.5 rad"`, `"45"`, `45`, and angle vars).
fn param_angle_deg(
    params: &serde_json::Map<String, Value>,
    key: &str,
    vars: &HashMap<String, f64>,
    angle_vars: &HashSet<String>,
) -> Result<f64, String> {
    let p = params
        .get(key)
        .ok_or_else(|| format!("missing param `{key}`"))?;
    match p.get("v") {
        Some(Value::String(s)) => {
            let t = s.trim();
            if t.is_empty() || t.eq_ignore_ascii_case("auto") {
                return Err(format!("param `{key}` is auto/empty"));
            }
            let val = eval_expr(t, vars)?;
            if has_angle_unit(t) || references_angle_var(t, angle_vars) {
                // `eval_expr` already converted `deg` -> radians.
                Ok(val.to_degrees())
            } else {
                // Bare numeric angle expression in GraphiCAD is in degrees.
                Ok(val)
            }
        }
        Some(Value::Number(n)) => n.as_f64().ok_or_else(|| format!("bad number for `{key}`")),
        _ => Err(format!("param `{key}` is not an angle")),
    }
}

fn param_angle_rad(
    params: &serde_json::Map<String, Value>,
    key: &str,
    vars: &HashMap<String, f64>,
    angle_vars: &HashSet<String>,
) -> Result<f64, String> {
    Ok(param_angle_deg(params, key, vars, angle_vars)?.to_radians())
}

fn param_bool(params: &serde_json::Map<String, Value>, key: &str, default: bool) -> bool {
    params
        .get(key)
        .and_then(|p| p.get("v"))
        .and_then(|v| v.as_bool())
        .unwrap_or(default)
}

fn param_choice<'a>(
    params: &'a serde_json::Map<String, Value>,
    key: &str,
    default: &'a str,
) -> &'a str {
    params
        .get(key)
        .and_then(|p| p.get("v"))
        .and_then(|v| v.as_str())
        .filter(|s| !s.is_empty())
        .unwrap_or(default)
}

fn param_refs<'a>(params: &'a serde_json::Map<String, Value>, key: &str) -> Vec<&'a str> {
    params
        .get(key)
        .and_then(|p| p.get("v"))
        .and_then(|v| v.as_array())
        .map(|arr| arr.iter().filter_map(|x| x.as_str()).collect())
        .unwrap_or_default()
}

fn param_text<'a>(params: &'a serde_json::Map<String, Value>, key: &str) -> &'a str {
    params
        .get(key)
        .and_then(|p| p.get("v"))
        .and_then(|v| v.as_str())
        .unwrap_or("")
}

fn param_i64(params: &serde_json::Map<String, Value>, key: &str, default: i64) -> i64 {
    params
        .get(key)
        .and_then(|p| p.get("v"))
        .and_then(|v| v.as_i64())
        .unwrap_or(default)
}

// ---------------------------------------------------------------- feature dispatch

fn eval_feature(
    fid: &str,
    fkind: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    solved_sketches: Option<&Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    match fkind {
        "plane" => eval_plane(fid, params, vars, state),
        "sketch" => eval_sketch(fid, params, solved_sketches.and_then(|m| m.get(fid)), state),
        "extrude" => eval_extrude(fid, params, vars, state),
        "sheet_metal" => eval_sheet_metal(fid, params, vars, state),
        "fillet" => eval_fillet(fid, params, vars, state),
        "chamfer" => eval_chamfer(fid, params, vars, state),
        "hole" => eval_hole(fid, params, vars, state),
        "boolean" => eval_boolean(fid, params, state),
        "transform" => eval_transform(fid, params, vars, state),
        "linear_pattern" | "circular_pattern" | "mirror" => {
            eval_pattern(fid, fkind, params, vars, state)
        }
        "loft" => eval_loft(fid, params, state),
        "ellipsoid" => eval_ellipsoid(fid, params, vars, state),
        "transition_loft" => eval_transition_loft(fid, params, state),
        "minkowski_sum" => eval_minkowski_sum(fid, params, state),
        "shell" => eval_shell(fid, params, vars, state),
        "offset" => eval_offset(fid, params, vars, state),
        "unify" | "unify_same_domain" => eval_unify(fid, state),
        "revolve" => eval_revolve(fid, params, vars, state),
        "sweep" => eval_sweep(fid, params, vars, state),
        "pipe" => eval_pipe(fid, params, vars, state),
        "split" => eval_split(fid, params, state),
        "sketch3d" => eval_sketch3d(fid, params, state),
        "composite_curve" => eval_composite_curve(fid, params, state),
        "helix" => eval_helix(fid, params, vars, state),
        "canvas" => eval_canvas(fid, params, vars, state),
        "remove_parts" => eval_remove_parts(params, state),
        "draft" => eval_draft(fid, params, vars, state),
        "delete_face" => eval_delete_face(fid, params, state),
        "offset_face" => eval_offset_face(fid, params, vars, state),
        "move_face" => eval_move_face(fid, params, vars, state),
        "thicken" => eval_thicken(fid, params, vars, state),
        "height_field_slab" => eval_height_field_slab(fid, params, vars, state),
        "full_round" => eval_full_round(fid, params, state),
        "face_fillet" => eval_face_fillet(fid, params, vars, state),
        "motion_sweep" => eval_motion_sweep(fid, params, vars, state),
        other => FeatureOutcome::Skipped(format!("unsupported feature kind `{other}`")),
    }
}

// ---------------------------------------------------------------- plane & sketch

fn eval_plane(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let method = param_choice(params, "method", "offset");
    let plane_rule = param_i64(params, "plane_rule", 1);
    let res: Result<PlaneFrame, String> = match method {
        "offset" => {
            let refs = param_refs(params, "reference");
            let r = refs.first().copied().unwrap_or("plane:top");
            let base = state.resolve_plane_frame(r);
            base.map(|b| {
                let off = param_expr(params, "offset", vars).unwrap_or(0.0);
                let angle_deg = param_angle_deg(params, "angle", vars, &state.angle_vars)
                    .or_else(|_| param_angle_deg(params, "rot_x", vars, &state.angle_vars))
                    .unwrap_or(0.0);
                if angle_deg.abs() < 1e-12 {
                    b.offset(off)
                } else if plane_rule >= 2 {
                    b.offset_angled(off, angle_deg)
                } else {
                    b.offset_then_turn(off, angle_deg)
                }
            })
        }
        "angled" => (|| {
            let ax_ref = param_refs(params, "axis")
                .first()
                .copied()
                .ok_or("angled plane missing axis")?;
            let (o, d) = state.resolve_axis(ax_ref)?;
            let ref_r = param_refs(params, "reference")
                .first()
                .copied()
                .unwrap_or("plane:top");
            let reference = state.resolve_plane_frame(ref_r)?;
            let deg = param_angle_deg(params, "angle", vars, &state.angle_vars).unwrap_or(0.0);
            let flip = param_bool(params, "flip", false);
            PlaneFrame::angled(o, d, &reference, deg, flip)
        })(),
        "mid" | "midway" => (|| {
            let sides = param_refs(params, "sides");
            if sides.len() < 2 {
                return Err("mid plane needs two planes".to_string());
            }
            let a = state.resolve_plane_frame(sides[0])?;
            let b = state.resolve_plane_frame(sides[1])?;
            PlaneFrame::midway(&a, &b, param_bool(params, "flip", false))
        })(),
        "three_point" | "through_points" => (|| {
            let pts = param_refs(params, "points");
            if pts.len() < 3 {
                return Err("three_point plane needs three points".to_string());
            }
            PlaneFrame::through_points(
                state.resolve_point(pts[0])?,
                state.resolve_point(pts[1])?,
                state.resolve_point(pts[2])?,
            )
        })(),
        "point_line" => (|| {
            let pt_ref = param_refs(params, "point")
                .first()
                .copied()
                .ok_or("point_line plane missing point")?;
            let ax_ref = param_refs(params, "axis")
                .first()
                .copied()
                .ok_or("point_line plane missing axis")?;
            let at = state.resolve_point(pt_ref)?;
            let (o, d) = state.resolve_axis(ax_ref)?;
            PlaneFrame::through_point_and_line(at, o, d)
        })(),
        "point_plane" | "parallel_through" => (|| {
            let pt_ref = param_refs(params, "point")
                .first()
                .copied()
                .ok_or("point_plane missing point")?;
            let ref_r = param_refs(params, "reference")
                .first()
                .copied()
                .unwrap_or("plane:top");
            let at = state.resolve_point(pt_ref)?;
            let other = state.resolve_plane_frame(ref_r)?;
            Ok(PlaneFrame::parallel_through(at, &other))
        })(),
        "normal" | "normal_to" => (|| {
            let pt_ref = param_refs(params, "point")
                .first()
                .copied()
                .ok_or("normal plane missing point")?;
            let ax_ref = param_refs(params, "axis")
                .first()
                .copied()
                .ok_or("normal plane missing axis")?;
            let at = state.resolve_point(pt_ref)?;
            let (_, d) = state.resolve_axis(ax_ref)?;
            PlaneFrame::normal_to(at, d)
        })(),
        other => return FeatureOutcome::Skipped(format!("unsupported plane method `{other}`")),
    };

    match res {
        Ok(frame) => {
            state.planes.insert(fid.to_string(), frame);
            FeatureOutcome::Ok
        }
        Err(e) => {
            let skipped_dep = ["reference", "axis", "sides", "points", "point"]
                .iter()
                .flat_map(|k| param_refs(params, k))
                .any(|r| state.ref_references_skipped(r));
            if skipped_dep {
                FeatureOutcome::Skipped(format!("plane depends on skipped feature ({e})"))
            } else {
                FeatureOutcome::Err(e)
            }
        }
    }
}

fn eval_sketch(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    solved: Option<&Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let refs = param_refs(params, "plane");
    let r = refs.first().copied().unwrap_or("plane:top");
    let mut frame = match state.resolve_plane_frame(r) {
        Ok(f) => f,
        Err(e) => {
            if state.ref_references_skipped(r) {
                return FeatureOutcome::Skipped(format!(
                    "sketch plane `{r}` depends on skipped feature"
                ));
            }
            return FeatureOutcome::Err(e);
        }
    };
    if param_choice(params, "origin", "") == "projected"
        && (r.starts_with("face:") || r.starts_with("feature:"))
    {
        frame.origin = scale3(frame.n, dot3(frame.origin, frame.n));
    }
    if let Some(fname) = r.strip_prefix("face:") {
        state.face_sketches.insert(fid.to_string());
        if let Some(entry) = state.find_face(fname) {
            state
                .sketch_host_body
                .insert(fid.to_string(), entry.body_id.clone());
        }
    }
    match SketchData::from_feature_json_with_solved(fid, params, frame, solved) {
        Ok(sk) => {
            state.sketches.insert(fid.to_string(), sk);
            state.sketch_order.push(fid.to_string());
            FeatureOutcome::Ok
        }
        Err(e) => FeatureOutcome::Err(e),
    }
}

// ---------------------------------------------------------------- extrude

struct ResolvedProfile {
    face: Face,
    edge_tags: Vec<(Edge, String)>,
    frame: PlaneFrame,
}

fn resolve_profiles(
    prof_refs: &[&str],
    state: &EvalState,
    offset_fn: &dyn Fn(PlaneFrame) -> PlaneFrame,
) -> Result<Vec<ResolvedProfile>, String> {
    let mut out = Vec::new();
    if prof_refs.is_empty() {
        // Fallback: use the most recent sketch's closed region(s).
        let Some(last_sk_id) = state.sketch_order.last() else {
            return Err("extrude has no profile refs and no prior sketch".to_string());
        };
        let sk = state
            .sketches
            .get(last_sk_id)
            .ok_or_else(|| format!("unknown sketch `{last_sk_id}`"))?;
        let frame = offset_fn(sk.frame);
        for (face, edge_tags) in sk.build_all_regions_on_frame(frame)? {
            out.push(ResolvedProfile {
                face,
                edge_tags,
                frame: sk.frame,
            });
        }
        return Ok(out);
    }

    for &pref in prof_refs {
        if let Some(rest) = pref.strip_prefix("region:") {
            let Some((sk_id, region_spec)) = rest.split_once(':') else {
                return Err(format!("malformed region ref `{pref}`"));
            };
            let sk = state
                .sketches
                .get(sk_id)
                .ok_or_else(|| format!("unknown sketch `{sk_id}`"))?;
            let frame = offset_fn(sk.frame);
            let (face, edge_tags) = sk.build_region_spec_on_frame(region_spec, frame)?;
            out.push(ResolvedProfile {
                face,
                edge_tags,
                frame: sk.frame,
            });
        } else if let Some(sk_id) = pref
            .strip_prefix("sketch:")
            .or_else(|| pref.strip_prefix("feature:"))
        {
            let sk = state
                .sketches
                .get(sk_id)
                .ok_or_else(|| format!("unknown sketch `{sk_id}`"))?;
            let frame = offset_fn(sk.frame);
            for (face, edge_tags) in sk.build_all_regions_on_frame(frame)? {
                out.push(ResolvedProfile {
                    face,
                    edge_tags,
                    frame: sk.frame,
                });
            }
        } else if let Some(fname) = pref.strip_prefix("face:") {
            let entry = state
                .find_face(fname)
                .ok_or_else(|| format!("unknown face `{fname}`"))?;
            let base_frame = entry
                .frame
                .ok_or_else(|| format!("face `{fname}` is not planar"))?;
            let shifted_frame = offset_fn(base_frame);
            let shift = sub3(shifted_frame.origin, base_frame.origin);
            let face = if len3(shift) > 1e-12 {
                let mut trsf = Trsf::new();
                trsf.set_translation(&Vec3::new(shift[0], shift[1], shift[2]));
                let s = entry.face.as_shape().moved(&Location::new(&trsf));
                Face::try_from(s).map_err(|_| "moved face cast failed".to_string())?
            } else {
                entry.face.clone()
            };
            let mut em = IndexedMapOfShape::new();
            top_exp::map_shapes(face.as_shape(), ShapeEnum::Edge, &mut em);
            let edge_tags = (1..=em.extent())
                .map(|i| {
                    let e = Edge::from_shape_unchecked(em.find_key(i).clone());
                    (e, format!("{fname}.e{}", i - 1))
                })
                .collect();
            out.push(ResolvedProfile {
                face,
                edge_tags,
                frame: base_frame,
            });
        } else {
            return Err(format!("unsupported profile ref `{pref}`"));
        }
    }
    Ok(out)
}

/// Name the faces of a freshly extruded `MakePrism` solid:
/// `{fid}.start`, `{fid}.end`, and `{fid}.side.{sketch_entity_id}`.
/// Extrude Up to face, `up_to_rule` 2: the prism of `face` along `dir` up to the Up to face
/// (`occt_feat::MakePrism`, the feature alone, `perform_until`), with gc-features' face names:
/// `start`, `end` (on the target) and `side.<edge>`. `None` when the target is a plane parallel to
/// the sketch: the prism to its plane is the same.
fn extrude_until_face(
    fid: &str,
    face: &Face,
    edge_tags: &[(Edge, String)],
    dir: [f64; 3],
    params: &serde_json::Map<String, Value>,
    state: &EvalState,
) -> Result<Option<(Shape, Vec<String>)>, String> {
    let up_ref = param_refs(params, "up_to")
        .first()
        .copied()
        .ok_or("up_to_face missing up_to ref")?;
    let entry = state
        .find_face(up_ref)
        .ok_or_else(|| format!("up_to face `{up_ref}` not found"))?;
    let g = extract_face_geom(&entry.face);
    if let SurfKind::Plane { normal, .. } = g.surf {
        if len3(cross3(normal, dir)) < 1e-9 {
            return Ok(None);
        }
    }
    if param_expr(params, "draft", &HashMap::new()).is_ok_and(|d| d.abs() > 1e-9) {
        return Err(
            "a draft angle needs an Up to face that is a plane parallel to the sketch".to_string(),
        );
    }
    let sbase = state
        .bodies
        .get(&entry.body_id)
        .ok_or("the Up to face's part is gone")?
        .clone();
    let d = Dir::new(dir[0], dir[1], dir[2]).map_err(|e| format!("extrude direction: {e:?}"))?;
    // The form ends on the target's surface, extended without bound: a profile point whose line
    // along the extrude misses the face itself would end past it, somewhere on the extension.
    if !rays_meet_face(face, &d, &entry.face)? {
        return Err(
            "the Up to face does not cross the whole profile: pick an Up to face that lies across the whole profile"
                .to_string(),
        );
    }
    let mut mp = occt_feat::MakePrism::new(&sbase, face.as_shape(), None, &d, 2, false);
    mp.perform_until(entry.face.as_shape())
        .map_err(|e| format!("{e}: pick an Up to face that lies across the whole profile"))?;
    if !mp.is_done() {
        return Err(format!(
            "the extrude cannot end on the Up to face ({:?}): pick a face that lies across the whole profile",
            mp.prism_status()
        ));
    }
    let shape = ensure_positive_solid(mp.shape().clone());
    let faces = shape_faces_ordered(&shape);
    let mut names: Vec<Option<String>> = vec![None; faces.len()];
    let mark = |src: &[Shape], label: &str, names: &mut [Option<String>]| {
        for s in src {
            let mut fm = IndexedMapOfShape::new();
            top_exp::map_shapes(s, ShapeEnum::Face, &mut fm);
            for k in 1..=fm.extent() {
                for (i, bf) in faces.iter().enumerate() {
                    if names[i].is_none() && bf.as_shape().is_same(fm.find_key(k)) {
                        names[i] = Some(label.to_string());
                    }
                }
            }
        }
    };
    let first = mp.form.first_shape().to_vec();
    let last = mp.form.last_shape().to_vec();
    mark(&first, &format!("{fid}.start"), &mut names);
    mark(&last, &format!("{fid}.end"), &mut names);
    for (edge, eid) in edge_tags {
        let generated = mp.form.generated(edge.as_shape()).to_vec();
        mark(&generated, &format!("{fid}.side.{eid}"), &mut names);
    }
    // Faces the history did not name: on the target is the end, a plane through the profile the
    // start, and a side is the one along the profile edge it runs beside.
    let geoms: Vec<FaceGeom> = faces.iter().map(extract_face_geom).collect();
    let start_pt = extract_face_geom(face).centroid;
    let mut out: Vec<String> = names
        .into_iter()
        .enumerate()
        .map(|(i, nm)| {
            nm.unwrap_or_else(|| {
                let gi = &geoms[i];
                if face_match_score(&g, gi, false).is_some() {
                    return format!("{fid}.end");
                }
                if let SurfKind::Plane { normal, .. } = gi.surf {
                    if dot3(normal, dir) < -(1.0 - 1e-4)
                        && dot3(sub3(gi.centroid, start_pt), dir).abs() < 1e-6
                    {
                        return format!("{fid}.start");
                    }
                }
                edge_tags
                    .iter()
                    .min_by(|(a, _), (b, _)| {
                        let da = len3(cross3(sub3(gi.centroid, edge_midpoint(a)), dir));
                        let db = len3(cross3(sub3(gi.centroid, edge_midpoint(b)), dir));
                        da.total_cmp(&db)
                    })
                    .map(|(_, eid)| format!("{fid}.side.{eid}"))
                    .unwrap_or_else(|| format!("{fid}.f{i}"))
            })
        })
        .collect();
    let centroids: Vec<[f64; 3]> = geoms.iter().map(|g| g.centroid).collect();
    dedupe_names(&centroids, &mut out);
    Ok(Some((shape, out)))
}

/// Whether the line along `d` from every sampled point of the profile's boundary (each edge's
/// ends and 15 points between) meets `target` inside its bounds, ahead of the profile.
fn rays_meet_face(profile: &Face, d: &Dir, target: &Face) -> Result<bool, String> {
    let mut inter = occt_classify::brep_class3d::CurvesFaceIntersector::with_tolerance(
        target, 1e-7, true, false,
    )
    .map_err(|e| format!("Up to face: {e}"))?;
    let mut ex = occt_topo::Explorer::find(profile.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        ex.next();
        let Ok((Some(c), f, l)) = bt::curve_transformed(&e) else {
            continue;
        };
        for k in 0..=16 {
            let p = c
                .d0(f + (l - f) * k as f64 / 16.0)
                .map_err(|e| format!("profile edge: {e}"))?;
            inter
                .perform(&occt_gp::Lin::from_pnt_dir(p, *d), -1e-7, f64::INFINITY)
                .map_err(|e| format!("Up to face: {e}"))?;
            let hit =
                (1..=inter.nb_pnt()).any(|i| inter.state(i) != occt_topo::top_abs::State::Out);
            if !hit {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn name_prism_faces(
    fid: &str,
    mp: &mut MakePrism,
    edge_tags: &[(Edge, String)],
    start_origin: [f64; 3],
    dir: [f64; 3],
    len: f64,
) -> Vec<String> {
    let faces = shape_faces_ordered(&mp.shape);
    let geoms: Vec<FaceGeom> = faces.iter().map(extract_face_geom).collect();
    let centroids: Vec<[f64; 3]> = geoms.iter().map(|g| g.centroid).collect();
    let mut names: Vec<Option<String>> = vec![None; faces.len()];

    let mark_shape_faces = |src: &Shape, label: &str, names: &mut [Option<String>]| {
        let mut fm = IndexedMapOfShape::new();
        top_exp::map_shapes(src, ShapeEnum::Face, &mut fm);
        for k in 1..=fm.extent() {
            let f = fm.find_key(k);
            for (i, bf) in faces.iter().enumerate() {
                if bf.as_shape().is_same(f) {
                    names[i] = Some(label.to_string());
                }
            }
        }
    };

    if let Ok(first) = mp.first_shape() {
        mark_shape_faces(&first, &format!("{fid}.start"), &mut names);
    }
    if let Ok(last) = mp.last_shape() {
        mark_shape_faces(&last, &format!("{fid}.end"), &mut names);
    }
    for (edge, eid) in edge_tags {
        for cand in [
            edge.clone(),
            edge.oriented(Orientation::Forward),
            edge.oriented(Orientation::Reversed),
        ] {
            if let Ok(gen_shapes) = mp.generated(cand.as_shape()) {
                if !gen_shapes.is_empty() {
                    let label = format!("{fid}.side.{eid}");
                    for gs in &gen_shapes {
                        mark_shape_faces(gs, &label, &mut names);
                    }
                    break;
                }
            }
        }
    }

    // Geometric fallback for any unnamed face (e.g. if generated() missed an edge).
    let end_origin = add3(start_origin, scale3(dir, len));
    let half_extrude = scale3(dir, len * 0.5);
    let edge_expected_centroids: Vec<([f64; 3], &str)> = edge_tags
        .iter()
        .map(|(e, eid)| (add3(edge_midpoint(e), half_extrude), eid.as_str()))
        .collect();
    let mut out: Vec<String> = Vec::with_capacity(faces.len());
    for (i, nm) in names.into_iter().enumerate() {
        if let Some(s) = nm {
            out.push(s);
            continue;
        }
        let g = &geoms[i];
        let assigned = match g.surf {
            SurfKind::Plane { normal, .. } => {
                if dot3(normal, dir) > 1.0 - 1e-4
                    && dot3(sub3(g.centroid, end_origin), dir).abs() < 1e-3
                {
                    format!("{fid}.end")
                } else if dot3(normal, dir) < -(1.0 - 1e-4)
                    && dot3(sub3(g.centroid, start_origin), dir).abs() < 1e-3
                {
                    format!("{fid}.start")
                } else if let Some((_, eid)) = edge_expected_centroids.iter().min_by(|(a, _), (b, _)| {
                    len3(sub3(g.centroid, *a)).total_cmp(&len3(sub3(g.centroid, *b)))
                }) {
                    format!("{fid}.side.{eid}")
                } else {
                    format!("{fid}.side.f{i}")
                }
            }
            _ => {
                if let Some((_, eid)) = edge_expected_centroids.iter().min_by(|(a, _), (b, _)| {
                    len3(sub3(g.centroid, *a)).total_cmp(&len3(sub3(g.centroid, *b)))
                }) {
                    format!("{fid}.side.{eid}")
                } else {
                    format!("{fid}.side.f{i}")
                }
            }
        };
        out.push(assigned);
    }

    dedupe_names(&centroids, &mut out);
    out
}

/// Check B-Rep validity with full geometric controls, falling back to topological controls
/// ONLY when `occt-check` hits an unported `NotImplemented` check (such as free-form 2D pcurve
/// self-intersection on periodic BSpline sweep/loft faces). Actual invalid shapes (`Ok(false)`
/// or `Err(Failure)`) always return `false`.
fn shape_is_valid_brep(shape: &Shape) -> bool {
    match occt_check::Analyzer::new(shape, true).and_then(|a| a.is_valid_shape()) {
        Ok(v) => v,
        Err(occt_check::Error::NotImplemented(_)) => {
            occt_check::Analyzer::new(shape, false)
                .and_then(|a| a.is_valid_shape())
                .unwrap_or(false)
        }
        Err(_) => false,
    }
}

/// Ensure a solid shape has positive enclosed volume by reversing its shell(s) when inverted
/// (keeping the outer Solid `Orientation::Forward` so downstream booleans remain clean).
fn ensure_positive_solid(shape: Shape) -> Shape {
    if let Ok(vp) = occt_gprop::volume_properties(&shape, false, false) {
        if vp.mass() < -1e-9 {
            if shape.shape_type() == ShapeEnum::Solid {
                let bb = Builder;
                let ns = bb.make_solid();
                let mut it = occt_topo::topods::Iterator::new(&shape, true, true);
                while it.more() {
                    let _ = bb.add(ns.as_shape(), &it.value().reversed());
                    it.next();
                }
                return ns.into_shape();
            }
            return shape.reversed();
        }
    }
    shape
}

/// Parse thin-wall side thicknesses `(side1_inside, side2_outside)` matching GraphiCAD's
/// `regen/thin.rs`, plus `"symmetric"` as an alias for `"midplane"`.
fn parse_thin_sides(
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
) -> Result<Option<(f64, f64)>, String> {
    let mode = param_choice(params, "thin", "off");
    if mode.is_empty() || mode == "off" {
        return Ok(None);
    }
    let t = param_expr(params, "thickness", vars)?;
    let (a, b) = match mode {
        "one_side" => (t, 0.0),
        "other_side" => (0.0, t),
        "midplane" | "symmetric" => (t * 0.5, t * 0.5),
        "two_sides" => (t, param_expr(params, "thickness2", vars)?),
        other => return Err(format!("unknown thin mode `{other}`")),
    };
    if a < 0.0 || b < 0.0 || a + b <= 1e-6 {
        return Err("thin wall thickness must be positive".to_string());
    }
    Ok(Some((a, b)))
}

/// Resolve profiles for extrude/revolve/sweep, converting them into thin-wall faces when
/// `thin != "off"` (supporting both closed profiles and open `thin_curves` chains).
fn resolve_profiles_or_thin(
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &EvalState,
) -> Result<Vec<ResolvedProfile>, String> {
    let Some((side1, side2)) = parse_thin_sides(params, vars)? else {
        let prof_refs = param_refs(params, "profiles");
        return resolve_profiles(&prof_refs, state, &|f| f);
    };

    let mut out = Vec::new();
    let prof_refs = param_refs(params, "profiles");
    if !prof_refs.is_empty() {
        let base = resolve_profiles(&prof_refs, state, &|f| f)?;
        for bp in base {
            let (wall_face, wall_tags) =
                build_thin_wall_face(&bp.face, &bp.edge_tags, &bp.frame, side1, side2)?;
            out.push(ResolvedProfile {
                face: wall_face,
                edge_tags: wall_tags,
                frame: bp.frame,
            });
        }
    }

    let open_refs = param_refs(params, "thin_curves");
    if !open_refs.is_empty() {
        let mut by_sketch: Vec<(&str, Vec<&str>)> = Vec::new();
        for r in open_refs {
            let Some(rest) = r.strip_prefix("sline:").or_else(|| r.strip_prefix("line:")) else {
                return Err(format!("thin_curves `{r}` is not a sketch line ref"));
            };
            let Some((sk_id, eid)) = rest.split_once(':') else {
                return Err(format!("malformed thin_curves ref `{r}`"));
            };
            if let Some((_, list)) = by_sketch.iter_mut().find(|(s, _)| *s == sk_id) {
                list.push(eid);
            } else {
                by_sketch.push((sk_id, vec![eid]));
            }
        }
        for (sk_id, eids) in by_sketch {
            let sk = state
                .sketches
                .get(sk_id)
                .ok_or_else(|| format!("thin_curves unknown sketch `{sk_id}`"))?;
            let mut edges = Vec::new();
            for eid in eids {
                let e = sk
                    .edges
                    .get(eid)
                    .ok_or_else(|| format!("thin_curves unknown edge `{eid}` in `{sk_id}`"))?;
                edges.push((e.clone(), eid.to_string()));
            }
            let (wall_face, wall_tags) =
                build_open_thin_wall_face(&edges, &sk.frame, side1, side2)?;
            out.push(ResolvedProfile {
                face: wall_face,
                edge_tags: wall_tags,
                frame: sk.frame,
            });
        }
    }

    if out.is_empty() {
        return Err("thin feature has no profiles or open curves".to_string());
    }
    Ok(out)
}

/// Extract outer wire and any inner hole wires from a planar `Face`.
fn split_face_wires(face: &Face) -> Result<(Wire, Vec<Wire>), String> {
    let outer = occt_brepbuilder::tools::outer_wire(face).or_else(|_| {
        let mut wm = IndexedMapOfShape::new();
        top_exp::map_shapes(face.as_shape(), ShapeEnum::Wire, &mut wm);
        if wm.extent() == 0 {
            return Err("face has no wire".to_string());
        }
        Ok(Wire::from_shape_unchecked(wm.find_key(1).clone()))
    })?;
    let mut wm = IndexedMapOfShape::new();
    top_exp::map_shapes(face.as_shape(), ShapeEnum::Wire, &mut wm);
    let mut holes = Vec::new();
    for i in 1..=wm.extent() {
        let w = Wire::from_shape_unchecked(wm.find_key(i).clone());
        if !w.as_shape().is_same(outer.as_shape()) {
            holes.push(w);
        }
    }
    Ok((outer, holes))
}

/// Name faces of a tapered/drafted extrude solid (`{fid}.start`, `{fid}.end`, `{fid}.side.{eid}`).
fn name_extruded_faces_geom(
    fid: &str,
    shape: &Shape,
    edge_tags: &[(Edge, String)],
    start_origin: [f64; 3],
    dir: [f64; 3],
    len: f64,
) -> Vec<String> {
    let faces = shape_faces_ordered(shape);
    let geoms: Vec<FaceGeom> = faces.iter().map(extract_face_geom).collect();
    let centroids: Vec<[f64; 3]> = geoms.iter().map(|g| g.centroid).collect();
    let end_origin = add3(start_origin, scale3(dir, len));
    let half_extrude = scale3(dir, len * 0.5);
    let edge_expected: Vec<([f64; 3], &str)> = edge_tags
        .iter()
        .map(|(e, eid)| (add3(edge_midpoint(e), half_extrude), eid.as_str()))
        .collect();

    let mut out = Vec::with_capacity(faces.len());
    for (i, g) in geoms.iter().enumerate() {
        let assigned = match g.surf {
            SurfKind::Plane { normal, .. }
                if dot3(normal, dir).abs() > 1.0 - 1e-4
                    && dot3(sub3(g.centroid, end_origin), dir).abs() < 2e-3 =>
            {
                format!("{fid}.end")
            }
            SurfKind::Plane { normal, .. }
                if dot3(normal, dir).abs() > 1.0 - 1e-4
                    && dot3(sub3(g.centroid, start_origin), dir).abs() < 2e-3 =>
            {
                format!("{fid}.start")
            }
            _ => {
                if let Some((_, eid)) = edge_expected.iter().min_by(|(a, _), (b, _)| {
                    len3(sub3(g.centroid, *a)).total_cmp(&len3(sub3(g.centroid, *b)))
                }) {
                    format!("{fid}.side.{eid}")
                } else {
                    format!("{fid}.side.f{i}")
                }
            }
        };
        out.push(assigned);
    }
    dedupe_names(&centroids, &mut out);
    out
}

enum DraftBuildResult {
    Solid(Shape, Vec<String>),
    Collapsed(String),
}

/// Build an exact tapered (`draft != 0`) extrude solid from a planar profile `face` along `dir`
/// for distance `len`, where `delta` is the outward offset at the end (`delta < 0` narrows).
#[allow(clippy::too_many_arguments)]
fn build_drafted_extrude_solid(
    fid: &str,
    face: &Face,
    edge_tags: &[(Edge, String)],
    start_origin: [f64; 3],
    frame_x: [f64; 3],
    dir: [f64; 3],
    len: f64,
    delta: f64,
) -> Result<DraftBuildResult, String> {
    let x_proj = sub3(frame_x, scale3(dir, dot3(frame_x, dir)));
    let extrude_frame = if len3(x_proj) > 1e-9 {
        let x = norm3(x_proj);
        PlaneFrame {
            origin: start_origin,
            x,
            y: cross3(dir, x),
            n: dir,
        }
    } else {
        PlaneFrame::from_normal(start_origin, dir)
    };
    let end_frame = extrude_frame.offset(len);

    let (outer_wire, hole_wires) = split_face_wires(face)?;

    // Build a single drafted solid for a closed planar loop with outward offset `off_delta`.
    let build_loop_solid = |w: &Wire, off_delta: f64| -> Result<Option<Shape>, String> {
        // Exact analytical frustum/cone for circular profiles.
        if let Some((c2, r1)) = extract_planar_circle(w, &extrude_frame) {
            let r2 = r1 + off_delta;
            if r2 < -1e-6 {
                return Ok(None);
            }
            let r2_clamped = if r2 <= 1e-6 { 0.0 } else { r2 };
            let ax2 = extrude_frame.ax2_at(c2)?;
            let cone = MakeOneAxis::cone_axes(ax2, r1, r2_clamped, len)
                .and_then(|mut c| c.solid())
                .map_err(|e| format!("draft cone: {e}"))?;
            return Ok(Some(ensure_positive_solid(cone.into_shape())));
        }

        // General polygon / line+arc profile: exact 2D offset loop + ruled ThruSections.
        let (start_w, _) = match offset_planar_wire(w, &extrude_frame, &extrude_frame, 0.0) {
            Ok(x) => x,
            Err(_) => return Ok(None),
        };
        let (end_w, _) = match offset_planar_wire(w, &extrude_frame, &end_frame, off_delta) {
            Ok(x) => x,
            Err(_) => return Ok(None),
        };
        let mut ts = ThruSections::new(true, true, 1e-6);
        ts.add_wire(&start_w);
        ts.add_wire(&end_w);
        ts.build().map_err(|e| format!("draft ThruSections: {e}"))?;
        if !ts.is_done() {
            return Ok(None);
        }
        let solid = ensure_positive_solid(ts.shape().clone());
        Ok(Some(solid))
    };

    let Some(mut outer_solid) = build_loop_solid(&outer_wire, delta)? else {
        return Ok(DraftBuildResult::Collapsed(
            "draft offset collapsed or self-intersected".to_string(),
        ));
    };

    // Subtract any inner hole loops (drafting inner walls in the opposite outward sense so
    // narrowing material widens interior cavities, matching OCCT LocOpe_DPrism).
    if !hole_wires.is_empty() {
        let mut hole_cutters = Vec::new();
        for hw in &hole_wires {
            // Extend cutter slightly past start & end caps for clean non-coplanar boolean cut.
            let eps = 0.25_f64.min(len * 0.1).max(1e-3);
            let h_delta_per_mm = -delta / len;
            let hole_start_frame = extrude_frame.offset(-eps);
            let hole_end_frame = extrude_frame.offset(len + eps);
            let hole_solid = if let Some((c2, r_mid)) = extract_planar_circle(hw, &extrude_frame) {
                let r_s = r_mid - h_delta_per_mm * eps;
                let r_e = r_mid + h_delta_per_mm * (len + eps);
                if r_s <= 1e-6 || r_e <= 1e-6 {
                    return Ok(DraftBuildResult::Collapsed(
                        "draft hole collapsed".to_string(),
                    ));
                }
                let ax2 = hole_start_frame.ax2_at(c2)?;
                MakeOneAxis::cone_axes(ax2, r_s, r_e, len + 2.0 * eps)
                    .and_then(|mut c| c.solid())
                    .map(|s| ensure_positive_solid(s.into_shape()))
                    .map_err(|e| format!("draft hole cone: {e}"))?
            } else {
                let (w_s, _) = match offset_planar_wire(
                    hw,
                    &extrude_frame,
                    &hole_start_frame,
                    -h_delta_per_mm * eps,
                ) {
                    Ok(x) => x,
                    Err(_) => {
                        return Ok(DraftBuildResult::Collapsed(
                            "draft hole start offset collapsed".to_string(),
                        ))
                    }
                };
                let (w_e, _) = match offset_planar_wire(
                    hw,
                    &extrude_frame,
                    &hole_end_frame,
                    h_delta_per_mm * (len + eps),
                ) {
                    Ok(x) => x,
                    Err(_) => {
                        return Ok(DraftBuildResult::Collapsed(
                            "draft hole end offset collapsed".to_string(),
                        ))
                    }
                };
                let mut ts = ThruSections::new(true, true, 1e-6);
                ts.add_wire(&w_s);
                ts.add_wire(&w_e);
                ts.build()
                    .map_err(|e| format!("draft hole ThruSections: {e}"))?;
                if !ts.is_done() {
                    return Ok(DraftBuildResult::Collapsed(
                        "draft hole ThruSections failed".to_string(),
                    ));
                }
                ensure_positive_solid(ts.shape().clone())
            };
            hole_cutters.push(hole_solid);
        }
        let cut = Cut::new_multi(vec![outer_solid], hole_cutters);
        if !cut.is_done() || cut.has_errors() || face_count(cut.shape()) == 0 {
            return Ok(DraftBuildResult::Collapsed(
                "draft hole boolean cut failed".to_string(),
            ));
        }
        outer_solid = cut.shape().clone();
    }

    let names = name_extruded_faces_geom(fid, &outer_solid, edge_tags, start_origin, dir, len);
    Ok(DraftBuildResult::Solid(outer_solid, names))
}

fn eval_extrude(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let draft_deg = param_angle_deg(params, "draft", vars, &state.angle_vars).unwrap_or(0.0);
    if draft_deg.abs() >= 89.5 {
        return FeatureOutcome::Skipped(format!("extrude draft angle out of range: {draft_deg:.2} deg"));
    }
    let end = param_choice(params, "end", "blind");
    let op = param_choice(params, "operation", "new");
    let flip = param_bool(params, "flip", false);
    let flip_rule = param_i64(params, "flip_rule", 1);
    let legacy_flip = flip_rule < 2;
    let offset_rule2 = param_i64(params, "offset_rule", 1) >= 2;
    let up_to_rule2 = param_i64(params, "up_to_rule", 1) >= 2;
    let draft_rule2 = param_i64(params, "draft_rule", 1) >= 2;
    let start_offset = param_expr(params, "start_offset", vars).unwrap_or(0.0);

    let depth = if matches!(end, "blind" | "symmetric") {
        match param_expr(params, "depth", vars) {
            Ok(d) => d,
            Err(e) => return FeatureOutcome::Err(e),
        }
    } else {
        param_expr(params, "depth", vars).unwrap_or(0.0)
    };
    if matches!(end, "blind" | "symmetric") && depth.abs() < 1e-9 {
        return FeatureOutcome::Err("extrude depth is zero".to_string());
    }

    let scope_refs = param_refs(params, "merge_scope");
    let mut scope_ids: Vec<String> = Vec::new();
    for r in scope_refs {
        for id in state.resolve_body_ids(r) {
            if !scope_ids.contains(&id) {
                scope_ids.push(id);
            }
        }
    }

    let base_profiles = match resolve_profiles_or_thin(params, vars, state) {
        Ok(p) if !p.is_empty() => p,
        Ok(_) => return FeatureOutcome::Err("no profiles resolved for extrude".to_string()),
        Err(e) => {
            if param_choice(params, "thin", "off") != "off" {
                return FeatureOutcome::Skipped(format!("thin extrude: {e}"));
            }
            return FeatureOutcome::Err(e);
        }
    };

    let mut collapsed_reason: Option<String> = None;
    let mut build_tool = |reverse: bool| -> Result<(Shape, Vec<String>), String> {
        let against = if legacy_flip {
            (op == "remove") != flip
        } else {
            flip
        };

        let mut built: Vec<(Shape, Vec<String>)> = Vec::new();
        for bp in &base_profiles {
            let mut dir = bp.frame.n;
            if against != reverse {
                dir = scale3(dir, -1.0);
            }
            let along0 = if offset_rule2 { bp.frame.n } else { dir };
            let start_pt = add3(bp.frame.origin, scale3(along0, start_offset));

            let (extra_shift, len) = match end {
                "symmetric" => (-depth * 0.5, depth),
                "through_all" => (0.0, state.through_reach(start_pt, dir, &scope_ids)),
                "through_all_both" => {
                    let r1 = state.through_reach(start_pt, dir, &scope_ids);
                    let r2 = state.through_reach(start_pt, scale3(dir, -1.0), &scope_ids);
                    let half = r1.max(r2);
                    (-half, 2.0 * half)
                }
                "up_to_face" => {
                    let up_ref = param_refs(params, "up_to")
                        .first()
                        .copied()
                        .ok_or("up_to_face missing up_to ref")?;
                    let entry = state
                        .find_face(up_ref)
                        .ok_or_else(|| format!("up_to face `{up_ref}` not found"))?;
                    let g = extract_face_geom(&entry.face);
                    let mut d = dot3(sub3(g.centroid, start_pt), dir);
                    if d <= 1e-9 && !flip && -d > 1e-9 {
                        dir = scale3(dir, -1.0);
                        d = -d;
                    }
                    if d <= 1e-9 {
                        return Err("up_to target face is behind sketch plane".to_string());
                    }
                    (0.0, d)
                }
                _ => (0.0, depth),
            };

            let total_shift = add3(
                scale3(along0, start_offset),
                scale3(dir, extra_shift),
            );
            let shifted_origin = add3(bp.frame.origin, total_shift);

            // Shift profile face & edge tags if needed.
            let (face, edge_tags) = if len3(total_shift) > 1e-12 {
                let mut trsf = Trsf::new();
                trsf.set_translation(&Vec3::new(
                    total_shift[0],
                    total_shift[1],
                    total_shift[2],
                ));
                let loc = Location::new(&trsf);
                let f = Face::try_from(bp.face.as_shape().moved(&loc))
                    .map_err(|_| "shifted face cast failed".to_string())?;
                let tags = bp
                    .edge_tags
                    .iter()
                    .map(|(e, eid)| {
                        let me = Edge::from_shape_unchecked(e.as_shape().moved(&loc));
                        (me, eid.clone())
                    })
                    .collect();
                (f, tags)
            } else {
                (bp.face.clone(), bp.edge_tags.clone())
            };

            if draft_deg.abs() > 1e-6 && !matches!(end, "symmetric" | "through_all_both") {
                let flipped = if dot3(dir, bp.frame.n) < 0.0 { -1.0 } else { 1.0 };
                let inward = if draft_rule2 {
                    len * draft_deg.to_radians().tan()
                } else {
                    len * flipped * draft_deg.to_radians().tan()
                };
                match build_drafted_extrude_solid(
                    fid,
                    &face,
                    &edge_tags,
                    shifted_origin,
                    bp.frame.x,
                    dir,
                    len,
                    -inward,
                )? {
                    DraftBuildResult::Solid(s, fnames) => {
                        built.push((s, fnames));
                        continue;
                    }
                    DraftBuildResult::Collapsed(why) => {
                        collapsed_reason = Some(why.clone());
                        return Err(why);
                    }
                }
            }

            // `up_to_rule` 2: the end takes the Up to face's shape (BRepFeat_MakePrism's Until),
            // unless the face is a plane parallel to the sketch, where the centre's plane is it.
            if end == "up_to_face" && up_to_rule2 {
                if let Some(built_until) =
                    extrude_until_face(fid, &face, &edge_tags, dir, params, state)?
                {
                    built.push(built_until);
                    continue;
                }
            }
            let vec = Vec3::new(dir[0] * len, dir[1] * len, dir[2] * len);
            let mut mp = MakePrism::new(face.as_shape(), &vec, true, true)
                .map_err(|e| format!("MakePrism: {e}"))?;
            let fnames = name_prism_faces(fid, &mut mp, &edge_tags, shifted_origin, dir, len);
            built.push((mp.shape, fnames));
        }

        fuse_named_shapes(fid, built, "Fuse multi-profile extrude")
    };

    let (mut tool_shape, mut tool_names) = match build_tool(false) {
        Ok(x) => x,
        Err(e) => {
            if let Some(why) = collapsed_reason {
                return FeatureOutcome::Skipped(format!("draft extrude skipped: {why}"));
            }
            return FeatureOutcome::Err(e);
        }
    };

    // Auto-side detection (F17): for unflipped blind/through_all remove/intersect, if default side
    // has no interior overlap with targets while the reversed side does, use the reversed side.
    if matches!(op, "remove" | "intersect")
        && !flip
        && matches!(end, "blind" | "through_all")
        && !state.bodies.is_empty()
    {
        let targets_overlap = |tool: &Shape| -> f64 {
            let tb = shape_bbox(tool);
            state
                .bodies
                .iter()
                .filter(|(bid, _)| scope_ids.is_empty() || scope_ids.contains(*bid))
                .map(|(_, s)| bbox_intersection_vol(shape_bbox(s), tb))
                .sum()
        };
        if targets_overlap(&tool_shape) < 1e-6 {
            if let Ok((other_shape, other_names)) = build_tool(true) {
                if targets_overlap(&other_shape) > 1e-6 {
                    tool_shape = other_shape;
                    tool_names = other_names;
                }
            }
        }
    }

    apply_body_op(fid, op, tool_shape, tool_names, &scope_ids, state)
}

/// Sheet-metal base extrusion (`gc-features/src/regen.rs:1572`): extrudes `profiles` as a new
/// blind solid of `thickness` (default 1.5 mm, or standard sheet-metal gauge thickness).
fn eval_sheet_metal(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let mut thickness = param_expr(params, "thickness", vars).unwrap_or(1.5);
    let mat = param_choice(params, "material", "custom");
    let gauge = param_choice(params, "gauge", "none");
    if mat != "custom" && gauge != "none" {
        // Approximate US/SWG sheet-metal gauge thicknesses in mm matching `gc-features/sheet/gauge.rs`.
        let g_mm = match (mat, gauge) {
            ("aluminium_5052", "10") => Some(2.588),
            ("aluminium_5052", "11") => Some(2.305),
            ("aluminium_5052", "12") => Some(2.053),
            ("aluminium_5052", "14") => Some(1.628),
            ("aluminium_5052", "16") => Some(1.291),
            ("aluminium_5052", "18") => Some(1.024),
            ("aluminium_5052", "20") => Some(0.812),
            ("aluminium_5052", "22") => Some(0.644),
            ("aluminium_5052", "24") => Some(0.511),
            ("stainless_304", "10") => Some(3.571),
            ("stainless_304", "11") => Some(3.175),
            ("stainless_304", "12") => Some(2.778),
            ("stainless_304", "14") => Some(1.984),
            ("stainless_304", "16") => Some(1.588),
            ("stainless_304", "18") => Some(1.270),
            ("stainless_304", "20") => Some(0.953),
            ("stainless_304", "22") => Some(0.794),
            ("stainless_304", "24") => Some(0.635),
            (_, "10") => Some(3.416),
            (_, "11") => Some(3.038),
            (_, "12") => Some(2.657),
            (_, "14") => Some(1.897),
            (_, "16") => Some(1.519),
            (_, "18") => Some(1.214),
            (_, "20") => Some(0.912),
            (_, "22") => Some(0.759),
            (_, "24") => Some(0.607),
            _ => None,
        };
        if let Some(t) = g_mm {
            thickness = t;
        }
    }
    let mut synth = params.clone();
    synth.insert("operation".to_string(), json!({"t": "choice", "v": "new"}));
    synth.insert("end".to_string(), json!({"t": "choice", "v": "blind"}));
    synth.insert(
        "depth".to_string(),
        json!({"t": "expr", "v": format!("{thickness} mm")}),
    );
    synth.remove("draft");
    synth.remove("start_offset");
    eval_extrude(fid, &synth, vars, state)
}

fn name_revol_faces(
    fid: &str,
    mr: &MakeRevol,
    edge_tags: &[(Edge, String)],
    axis_origin: [f64; 3],
    axis_dir: [f64; 3],
) -> Vec<String> {
    let first: Vec<Shape> = mr.first_shape().into_iter().cloned().collect();
    let last: Vec<Shape> = mr.last_shape().into_iter().cloned().collect();
    name_revolved(
        fid,
        mr.shape(),
        &first,
        &last,
        &mut |e: &Shape| mr.generated(e),
        edge_tags,
        axis_origin,
        axis_dir,
    )
}

/// gc-features' names for a revolved solid's faces: `start`, `end` and `rev.<edge>` (by the
/// revolve's history, else by where a face sits along and away from the axis).
#[allow(clippy::too_many_arguments)]
fn name_revolved(
    fid: &str,
    shape: &Shape,
    first: &[Shape],
    last: &[Shape],
    generated: &mut dyn FnMut(&Shape) -> Vec<Shape>,
    edge_tags: &[(Edge, String)],
    axis_origin: [f64; 3],
    axis_dir: [f64; 3],
) -> Vec<String> {
    let faces = shape_faces_ordered(shape);
    let mut names: Vec<Option<String>> = vec![None; faces.len()];
    let centroids: Vec<[f64; 3]> = faces.iter().map(|f| extract_face_geom(f).centroid).collect();

    let mark_shape_faces = |target: &Shape, label: &str, names: &mut [Option<String>]| {
        let mut fm = IndexedMapOfShape::new();
        top_exp::map_shapes(target, ShapeEnum::Face, &mut fm);
        for k in 1..=fm.extent() {
            let tf = fm.find_key(k);
            for (i, f) in faces.iter().enumerate() {
                if names[i].is_none() && f.as_shape().is_same(tf) {
                    names[i] = Some(label.to_string());
                }
            }
        }
    };

    for f in first {
        mark_shape_faces(f, &format!("{fid}.start"), &mut names);
    }
    for l in last {
        mark_shape_faces(l, &format!("{fid}.end"), &mut names);
    }

    for (edge, eid) in edge_tags {
        for cand in [
            edge.clone(),
            edge.oriented(Orientation::Forward),
            edge.oriented(Orientation::Reversed),
        ] {
            let gen_shapes = generated(cand.as_shape());
            if !gen_shapes.is_empty() {
                let label = format!("{fid}.rev.{eid}");
                for gs in &gen_shapes {
                    mark_shape_faces(gs, &label, &mut names);
                }
                break;
            }
        }
    }

    // Geometric fallback for any revolved face not tagged by `generated()` (e.g. after full
    // revolution or rotated start): match axial projection + radial distance against profile edges.
    let ax_zr = |p: [f64; 3]| -> (f64, f64) {
        let v = sub3(p, axis_origin);
        let z = dot3(v, axis_dir);
        let rad_v = sub3(v, scale3(axis_dir, z));
        (z, len3(rad_v))
    };
    let edge_zr: Vec<(f64, f64, &str)> = edge_tags
        .iter()
        .map(|(e, eid)| {
            let (z, r) = ax_zr(edge_midpoint(e));
            (z, r, eid.as_str())
        })
        .collect();

    let mut out: Vec<String> = names
        .into_iter()
        .enumerate()
        .map(|(i, nm)| {
            if let Some(s) = nm {
                return s;
            }
            let (fz, fr) = ax_zr(centroids[i]);
            if let Some((_, _, eid)) = edge_zr.iter().min_by(|(za, ra, _), (zb, rb, _)| {
                let da = (fz - za).hypot(fr - ra);
                let db = (fz - zb).hypot(fr - rb);
                da.total_cmp(&db)
            }) {
                format!("{fid}.rev.{eid}")
            } else {
                format!("{fid}.rev.f{i}")
            }
        })
        .collect();
    dedupe_names(&centroids, &mut out);
    out
}

fn eval_revolve(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let axis_refs = param_refs(params, "axis");
    let Some(axis_ref) = axis_refs.first().copied() else {
        return FeatureOutcome::Err("revolve missing axis ref".to_string());
    };
    let (origin, mut dir) = match state.resolve_axis(axis_ref) {
        Ok(a) => a,
        Err(e) => return FeatureOutcome::Err(format!("revolve axis: {e}")),
    };
    if param_bool(params, "flip", false) {
        dir = scale3(dir, -1.0);
    }

    let end = param_choice(params, "end", "blind");
    let mut until: Option<(Shape, Face)> = None;
    let (start_deg, angle_deg) = match end {
        "full" => (0.0, 360.0),
        "two_directions" => {
            let a1 = match param_angle_deg(params, "angle", vars, &state.angle_vars) {
                Ok(a) => a,
                Err(e) => return FeatureOutcome::Err(e),
            };
            let a2 = match param_angle_deg(params, "angle2", vars, &state.angle_vars) {
                Ok(a) => a,
                Err(e) => return FeatureOutcome::Err(e),
            };
            if a1 + a2 <= 1e-9 {
                return FeatureOutcome::Err("revolve two_directions angles sum to 0".to_string());
            }
            (-a2, (a1 + a2).min(360.0))
        }
        // `up_to_rule` 2 (gc-features): Up to a face ends on the face's own shape. The angle to a
        // plane through the axis, an edge or a point (and revolves saved before the stamp) is
        // left to OCCT.
        "up_to" => {
            let target = param_refs(params, "up_to").first().copied();
            match target.filter(|_| param_i64(params, "up_to_rule", 1) >= 2) {
                Some(t) => match revolve_until_target(t, origin, dir, state) {
                    Ok(Some(x)) => {
                        until = Some(x);
                        (0.0, 0.0)
                    }
                    Ok(None) => return FeatureOutcome::Skipped("revolve end `up_to`".to_string()),
                    Err(e) => return FeatureOutcome::Err(e),
                },
                None => return FeatureOutcome::Skipped("revolve end `up_to`".to_string()),
            }
        }
        _ => {
            let a = param_angle_deg(params, "angle", vars, &state.angle_vars).unwrap_or(360.0);
            if a.abs() <= 1e-9 {
                return FeatureOutcome::Err("revolve angle is zero".to_string());
            }
            if param_bool(params, "symmetric", false) {
                (-a * 0.5, a)
            } else {
                (0.0, a)
            }
        }
    };

    let base_profiles = match resolve_profiles_or_thin(params, vars, state) {
        Ok(p) if !p.is_empty() => p,
        Ok(_) => return FeatureOutcome::Err("no profiles resolved for revolve".to_string()),
        Err(e) => {
            if param_choice(params, "thin", "off") != "off" {
                return FeatureOutcome::Skipped(format!("thin revolve: {e}"));
            }
            return FeatureOutcome::Err(e);
        }
    };

    let ax_dir = match Dir::new(dir[0], dir[1], dir[2]) {
        Ok(d) => d,
        Err(e) => return FeatureOutcome::Err(format!("revolve bad axis dir: {e:?}")),
    };
    let ax1 = Ax1::new(Pnt::new(origin[0], origin[1], origin[2]), ax_dir);

    let mut built: Vec<(Shape, Vec<String>)> = Vec::new();
    for bp in &base_profiles {
        let (face_shape, edge_tags) = if start_deg.abs() > 1e-9 {
            let mut trsf = Trsf::new();
            trsf.set_rotation(&ax1, start_deg.to_radians());
            let loc = Location::new(&trsf);
            let moved_face = bp.face.as_shape().moved(&loc);
            let moved_tags = bp
                .edge_tags
                .iter()
                .map(|(e, eid)| (Edge::from_shape_unchecked(e.as_shape().moved(&loc)), eid.clone()))
                .collect();
            (moved_face, moved_tags)
        } else {
            (bp.face.as_shape().clone(), bp.edge_tags.clone())
        };

        if let Some((sbase, target)) = &until {
            match revolve_until_face(
                fid,
                &face_shape,
                &edge_tags,
                &ax1,
                sbase,
                target,
                origin,
                dir,
            ) {
                Ok(x) => built.push(x),
                Err(e) => return FeatureOutcome::Err(e),
            }
            continue;
        }
        let mr = match MakeRevol::new(&face_shape, &ax1, angle_deg.to_radians(), true) {
            Ok(m) => m,
            Err(e) => return FeatureOutcome::Err(format!("MakeRevol: {e}")),
        };
        let fnames = name_revol_faces(fid, &mr, &edge_tags, origin, dir);
        let rshape = ensure_positive_solid(mr.shape().clone());
        built.push((rshape, fnames));
    }

    let (tool_shape, tool_names) = match fuse_named_shapes(fid, built, "Fuse multi-profile revolve") {
        Ok(x) => x,
        Err(e) => return FeatureOutcome::Err(e),
    };

    let op = param_choice(params, "operation", "new");
    let scope_refs = param_refs(params, "merge_scope");
    let mut scope_ids: Vec<String> = Vec::new();
    for r in scope_refs {
        for id in state.resolve_body_ids(r) {
            if !scope_ids.contains(&id) {
                scope_ids.push(id);
            }
        }
    }
    apply_body_op(fid, op, tool_shape, tool_names, &scope_ids, state)
}

/// Revolve Up to face, `up_to_rule` 2: the target face and its part, when the revolve must end on
/// the face's surface. `None` for a target that is no face, or a plane through the axis (the
/// angle to it is the same either way).
fn revolve_until_target(
    target: &str,
    origin: [f64; 3],
    dir: [f64; 3],
    state: &EvalState,
) -> Result<Option<(Shape, Face)>, String> {
    let Some(entry) = state.find_face(target) else {
        return Ok(None);
    };
    let g = extract_face_geom(&entry.face);
    if let SurfKind::Plane { normal, .. } = g.surf {
        let d = scale3(dir, 1.0 / len3(dir));
        if dot3(normal, d).abs() < 1e-9 && dot3(sub3(origin, g.centroid), normal).abs() < 1e-6 {
            return Ok(None);
        }
    }
    let sbase = state
        .bodies
        .get(&entry.body_id)
        .ok_or("the Up to face's part is gone")?
        .clone();
    Ok(Some((sbase, entry.face.clone())))
}

/// The revolve of `face` about `ax1` up to `target`, a face of `sbase`
/// (`occt_feat::MakeRevol`, the feature alone, `perform_until`), with gc-features' face names.
/// The form ends on the target's surface extended without bound, so first every sampled point of
/// the profile's boundary must meet the face itself on its circle about the axis.
#[allow(clippy::too_many_arguments)]
fn revolve_until_face(
    fid: &str,
    face: &Shape,
    edge_tags: &[(Edge, String)],
    ax1: &Ax1,
    sbase: &Shape,
    target: &Face,
    origin: [f64; 3],
    dir: [f64; 3],
) -> Result<(Shape, Vec<String>), String> {
    let mut inter = occt_classify::brep_class3d::CurvesFaceIntersector::with_tolerance(
        target, 1e-7, true, false,
    )
    .map_err(|e| format!("Up to face: {e}"))?;
    let line = occt_gp::Lin::new(*ax1);
    let (o, d) = (ax1.location(), ax1.direction());
    let mut ex = occt_topo::Explorer::find(face, ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        ex.next();
        let Ok((Some(c), f, l)) = bt::curve_transformed(&e) else {
            continue;
        };
        for k in 0..=16 {
            let p = c
                .d0(f + (l - f) * k as f64 / 16.0)
                .map_err(|e| format!("profile edge: {e}"))?;
            let r = line.distance(&p);
            if r < 1e-9 {
                continue;
            }
            let along = (p.x() - o.x()) * d.x() + (p.y() - o.y()) * d.y() + (p.z() - o.z()) * d.z();
            let foot = Pnt::new(
                o.x() + d.x() * along,
                o.y() + d.y() * along,
                o.z() + d.z() * along,
            );
            let frame = occt_gp::Ax2::new(
                foot,
                *ax1.direction(),
                Dir::new(p.x() - foot.x(), p.y() - foot.y(), p.z() - foot.z())
                    .map_err(|e| format!("revolve: {e:?}"))?,
            )
            .map_err(|e| format!("revolve: {e:?}"))?;
            inter
                .perform_circle(
                    &occt_gp::Circ::new(frame, r).map_err(|e| format!("revolve: {e:?}"))?,
                    -1e-9,
                    2.0 * std::f64::consts::PI,
                )
                .map_err(|e| format!("Up to face: {e}"))?;
            if !(1..=inter.nb_pnt()).any(|i| inter.state(i) != occt_topo::top_abs::State::Out) {
                return Err("the Up to face does not cross the whole profile as it turns: pick an Up to face that lies across the whole profile".to_string());
            }
        }
    }
    let mut mr = occt_feat::MakeRevol::new(sbase, face, None, ax1, 2, false);
    mr.perform_until(target.as_shape())
        .map_err(|e| format!("{e}: pick an Up to face that lies across the whole profile"))?;
    if !mr.is_done() {
        return Err("the revolve cannot end on the Up to face: pick a face that lies across the whole profile".to_string());
    }
    let shape = ensure_positive_solid(mr.shape().clone());
    let first = mr.form.first_shape().to_vec();
    let last = mr.form.last_shape().to_vec();
    let mut names = name_revolved(
        fid,
        &shape,
        &first,
        &last,
        &mut |e: &Shape| mr.form.generated(e).to_vec(),
        edge_tags,
        origin,
        dir,
    );
    // The form's last shape for Until is not the end face: the end is the face on the target's
    // surface.
    let tg = extract_face_geom(target);
    for (i, f) in shape_faces_ordered(&shape).iter().enumerate() {
        if face_match_score(&tg, &extract_face_geom(f), true).is_some() {
            names[i] = format!("{fid}.end");
        }
    }
    Ok((shape, names))
}

/// Apply `new` / `add` / `remove` / `intersect` of `tool_shape` against `state.bodies`,
/// preserving & remapping surviving face names and recording tools for patterns/mirror.
fn apply_body_op(
    fid: &str,
    op: &str,
    tool_shape: Shape,
    tool_names: Vec<String>,
    scope_ids: &[String],
    state: &mut EvalState,
) -> FeatureOutcome {
    if op == "new" {
        state.push_new_body(fid, fid, tool_shape, tool_names);
        return FeatureOutcome::Ok;
    }

    let tool_bb = shape_bbox(&tool_shape);
    let target_ids: Vec<String> = if !scope_ids.is_empty() {
        // Order explicitly scoped bodies in `body_order` (matches `gc-features`'s `targets.sort_unstable()`).
        let mut ordered: Vec<String> = state
            .body_order
            .iter()
            .filter(|id| scope_ids.contains(*id))
            .cloned()
            .collect();
        for id in scope_ids {
            if state.bodies.contains_key(id) && !ordered.contains(id) {
                ordered.push(id.clone());
            }
        }
        ordered
    } else {
        let mut overlapping: Vec<String> = state
            .body_order
            .iter()
            .filter(|k| {
                state
                    .bodies
                    .get(*k)
                    .is_some_and(|s| bboxes_overlap_tol(shape_bbox(s), tool_bb, 1e-4))
            })
            .cloned()
            .collect();
        if overlapping.is_empty() && state.body_order.len() == 1 {
            overlapping.push(state.body_order[0].clone());
        }
        overlapping
    };

    if op == "remove" {
        state
            .feature_cuts
            .entry(fid.to_string())
            .or_default()
            .push(tool_shape.clone());
    } else if op == "add" {
        state
            .feature_adds
            .entry(fid.to_string())
            .or_default()
            .push(tool_shape.clone());
    }

    if target_ids.is_empty() {
        return match op {
            "add" => {
                state.push_new_body(fid, fid, tool_shape, tool_names);
                FeatureOutcome::Ok
            }
            "remove" | "intersect" => {
                FeatureOutcome::Err(format!("{op} has no overlapping target body"))
            }
            other => FeatureOutcome::Skipped(format!("unsupported operation `{other}`")),
        };
    }

    match op {
        "add" => {
            let first_id = target_ids[0].clone();
            let mut items: Vec<(Shape, Vec<String>)> = Vec::with_capacity(target_ids.len() + 1);
            for tid in &target_ids {
                let s = state.bodies[tid].clone();
                let nms = state.body_face_names.get(tid).cloned().unwrap_or_default();
                items.push((s, nms));
            }
            items.push((tool_shape, tool_names));
            let (res_shape, res_names) = match fuse_named_shapes(fid, items, "BOP Fuse (add)") {
                Ok(x) => x,
                Err(e) => return FeatureOutcome::Err(e),
            };
            for other_id in &target_ids[1..] {
                state
                    .body_aliases
                    .insert(other_id.clone(), first_id.clone());
                state.remove_body(other_id);
            }
            state.set_body(first_id, res_shape, res_names);
            FeatureOutcome::Ok
        }
        "remove" => {
            for tid in target_ids {
                let existing = state.bodies[&tid].clone();
                let existing_names = state.body_face_names.get(&tid).cloned().unwrap_or_default();
                let (res_shape, res_names) = match cut_named_tools(
                    fid,
                    (existing, existing_names),
                    vec![(tool_shape.clone(), tool_names.clone())],
                    "BOP Cut (remove)",
                ) {
                    Ok(x) => x,
                    Err(e) => return FeatureOutcome::Err(e),
                };
                if face_count(&res_shape) == 0 {
                    state.remove_body(&tid);
                } else {
                    state.set_body(tid, res_shape, res_names);
                }
            }
            FeatureOutcome::Ok
        }
        "intersect" => {
            for tid in target_ids {
                let existing = state.bodies[&tid].clone();
                let existing_names = state.body_face_names.get(&tid).cloned().unwrap_or_default();
                let (res_shape, res_names) = match common_named_tools(
                    fid,
                    (existing, existing_names),
                    vec![(tool_shape.clone(), tool_names.clone())],
                    "BOP Common (intersect)",
                ) {
                    Ok(x) => x,
                    Err(e) => return FeatureOutcome::Err(e),
                };
                if face_count(&res_shape) == 0 {
                    state.remove_body(&tid);
                } else {
                    state.set_body(tid, res_shape, res_names);
                }
            }
            FeatureOutcome::Ok
        }
        other => FeatureOutcome::Skipped(format!("extrude operation `{other}`")),
    }
}

// ---------------------------------------------------------------- fillet & chamfer

/// Per-body resolved blend edges: `(edge, optional_face_hint_from_face_selection)`.
type BlendEdgeMap = BTreeMap<String, Vec<(Edge, Option<Face>)>>;

fn resolve_blend_edges(
    edge_refs: &[&str],
    state: &EvalState,
) -> Result<BlendEdgeMap, String> {
    let mut by_body: BTreeMap<String, Vec<(Edge, Option<Face>)>> = BTreeMap::new();
    for &r in edge_refs {
        if let Some(ename) = r.strip_prefix("edge:") {
            let (bid, edge, _adj) = state
                .find_edge(ename)
                .ok_or_else(|| format!("edge `{ename}` not found"))?;
            let list = by_body.entry(bid.clone()).or_default();
            let push_direct = |list: &mut Vec<(Edge, Option<Face>)>, ed: Edge| {
                if let Some(existing) = list.iter_mut().find(|(e, _)| e.is_same(ed.as_shape())) {
                    // Direct edge pick takes precedence over a face pick (matches gc-features/blend.rs).
                    existing.1 = None;
                } else {
                    list.push((ed, None));
                }
            };
            push_direct(list, edge.clone());
            // When a full circle was kept as 2 split half-arcs (e.g. `ex1.end|ex1.side.c1` and
            // `ex1.end|ex1.side.c1#2`), a single-edge ref from `gc-features` (which merges full
            // circles into 1 edge) names the entire circular rim: include the coaxial split half
            // on the exact same circle if the caller did not specify an explicit `#N` disambiguator.
            if !ename.contains('#') {
                if let Ok((Some(c), f0, l0)) = bt::curve_transformed(&edge) {
                    if let Curve::Circle(circ) = c.as_ref() {
                        if (l0 - f0).abs() < std::f64::consts::TAU - 1e-3 {
                            let c0 = *circ.location();
                            let r0 = circ.radius();
                            let d0 = *circ.axis().direction();
                            let shape = &state.bodies[&bid];
                            let fnames = state
                                .body_face_names
                                .get(&bid)
                                .map(Vec::as_slice)
                                .unwrap_or(&[]);
                            let want_base = {
                                let mut bp: Vec<&str> = ename.split('|').collect();
                                bp.sort_unstable();
                                bp.join("|")
                            };
                            for (other_e, other_nm, _) in compute_body_edges(shape, fnames) {
                                if other_e.is_same(edge.as_shape()) {
                                    continue;
                                }
                                let obase = {
                                    let epair = match other_nm.rsplit_once('#') {
                                        Some((f, s))
                                            if !s.is_empty()
                                                && s.bytes().all(|b| b.is_ascii_digit()) =>
                                        {
                                            f
                                        }
                                        _ => other_nm.as_str(),
                                    };
                                    let mut bp: Vec<&str> = epair
                                        .split('|')
                                        .map(|p| p.split('#').next().unwrap_or(p))
                                        .collect();
                                    bp.sort_unstable();
                                    bp.dedup();
                                    bp.join("|")
                                };
                                if obase != want_base {
                                    continue;
                                }
                                if let Ok((Some(oc), _, _)) = bt::curve_transformed(&other_e) {
                                    if let Curve::Circle(ocirc) = oc.as_ref() {
                                        let same_c = ocirc.location().distance(&c0) < 1e-4;
                                        let same_r = (ocirc.radius() - r0).abs() < 1e-4;
                                        let same_ax =
                                            ocirc.axis().direction().dot(&d0).abs() > 1.0 - 1e-4;
                                        if same_c && same_r && same_ax {
                                            push_direct(list, other_e);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        } else if let Some(fname) = r.strip_prefix("face:") {
            let entry = state
                .find_face(fname)
                .ok_or_else(|| format!("face `{fname}` not found"))?;
            let bid = entry.body_id.clone();
            let face = entry.face.clone();
            let mut em = IndexedMapOfShape::new();
            top_exp::map_shapes(face.as_shape(), ShapeEnum::Edge, &mut em);
            let list = by_body.entry(bid).or_default();
            for i in 1..=em.extent() {
                let edge = Edge::from_shape_unchecked(em.find_key(i).clone());
                if !list.iter().any(|(e, _)| e.is_same(edge.as_shape())) {
                    list.push((edge, Some(face.clone())));
                }
            }
        } else {
            return Err(format!("unsupported blend edge ref `{r}`"));
        }
    }
    Ok(by_body)
}

/// Choose the first-side face for an asymmetric chamfer (`two` or `angle`), matching
/// `gc-occt/cpp/ops.cpp::first_side`: use `hint` when beside `edge`, else the lower-indexed
/// adjacent face in `body`; `flip` selects the opposite adjacent face.
fn chamfer_first_side(
    body: &Shape,
    edge: &Edge,
    hint: Option<&Face>,
    flip: bool,
) -> Option<Face> {
    let mut fmap = IndexedMapOfShape::new();
    top_exp::map_shapes(body, ShapeEnum::Face, &mut fmap);
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(body, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let mut sides: Vec<(usize, Face)> = Vec::new();
    if let Some(list) = ef.seek(edge.as_shape()) {
        for fs in list {
            let k = fmap.find_index(fs);
            if k > 0 && !sides.iter().any(|(idx, _)| *idx == k) {
                sides.push((k, Face::from_shape_unchecked(fs.clone())));
            }
        }
    }
    sides.sort_by_key(|(k, _)| *k);
    if sides.is_empty() {
        return hint.cloned();
    }
    if sides.len() == 1 {
        return Some(sides[0].1.clone());
    }
    let hint_idx = hint.and_then(|h| {
        let hk = fmap.find_index(h.as_shape());
        sides.iter().position(|(k, _)| *k == hk)
    });
    let mut pick = hint_idx.unwrap_or(0);
    if flip {
        pick = if pick == 0 { 1 } else { 0 };
    }
    Some(sides[pick].1.clone())
}

/// Remap face names after `MakeFillet` / `MakeChamfer` using exact builder `generated(edge)`
/// (producing `{fid}.{kind}.{edge_name}`, matching `gc-features/src/regen/blend.rs:258`),
/// surviving `modified(face)` / `is_same`, and geometric surface matching as fallback.
#[allow(clippy::too_many_arguments)]
fn remap_blend_face_names<'a, FM, FG, FD>(
    fid: &str,
    kind: &str,
    res_shape: &Shape,
    orig_faces_and_names: &[(Face, String)],
    edge_names: &[(Edge, String)],
    blend_modified: FM,
    blend_generated: FG,
    blend_deleted: FD,
    fallback_srcs: &[(String, FaceGeom, bool)],
) -> Vec<String>
where
    FM: Fn(&Shape) -> &'a [Shape],
    FG: Fn(&Shape) -> &'a [Shape],
    FD: Fn(&Shape) -> bool,
{
    let mut fm = IndexedMapOfShape::new();
    top_exp::map_shapes(res_shape, ShapeEnum::Face, &mut fm);
    let n = fm.extent();
    let res_faces: Vec<Face> = (1..=n)
        .map(|i| Face::from_shape_unchecked(fm.find_key(i).clone()))
        .collect();
    let res_geoms: Vec<FaceGeom> = res_faces.iter().map(extract_face_geom).collect();
    let centroids: Vec<[f64; 3]> = res_geoms.iter().map(|g| g.centroid).collect();
    let mut assigned: Vec<Option<String>> = vec![None; n];

    // 1. Exact generated blend faces from picked edges: `{fid}.{kind}.{edge_name}`.
    for (edge, ename) in edge_names {
        let gen = blend_generated(edge.as_shape());
        if gen.is_empty() {
            continue;
        }
        let label = format!("{fid}.{kind}.{ename}");
        for gs in gen {
            let mut gfm = IndexedMapOfShape::new();
            top_exp::map_shapes(gs, ShapeEnum::Face, &mut gfm);
            for k in 1..=gfm.extent() {
                let idx = fm.find_index(gfm.find_key(k));
                if idx > 0 && assigned[idx - 1].is_none() {
                    assigned[idx - 1] = Some(label.clone());
                }
            }
        }
    }

    // 2. Surviving / modified original faces (verified geometrically so coarse cylinder history
    //    doesn't mislabel a cap as a cylinder face).
    for (orig_face, orig_name) in orig_faces_and_names {
        let base = orig_name.split('#').next().unwrap_or(orig_name);
        let orig_geom = extract_face_geom(orig_face);
        let mods = blend_modified(orig_face.as_shape());
        if !mods.is_empty() {
            for mf in mods {
                let idx = fm.find_index(mf);
                if idx > 0
                    && assigned[idx - 1].is_none()
                    && face_match_score(&orig_geom, &res_geoms[idx - 1], false).is_some()
                {
                    assigned[idx - 1] = Some(base.to_string());
                }
            }
        } else if !blend_deleted(orig_face.as_shape()) {
            let idx = fm.find_index(orig_face.as_shape());
            if idx > 0 && assigned[idx - 1].is_none() {
                assigned[idx - 1] = Some(base.to_string());
            }
        }
    }

    // 3. Geometric fallback for any remaining faces (surviving faces first, then nearest picked
    //    edge midpoint for newly generated blend faces without builder history).
    let edge_mids: Vec<([f64; 3], &str)> = edge_names
        .iter()
        .map(|(e, nm)| (edge_midpoint(e), nm.as_str()))
        .collect();
    let mut names: Vec<String> = Vec::with_capacity(n);
    for (idx, g) in res_geoms.iter().enumerate() {
        if let Some(nm) = assigned[idx].take() {
            names.push(nm);
            continue;
        }
        let mut best: Option<(f64, &str)> = None;
        for (sname, sg, allow_flip) in fallback_srcs {
            if let Some(sc) = face_match_score(sg, g, *allow_flip) {
                if best.is_none_or(|(bs, _)| sc > bs) {
                    best = Some((sc, sname.as_str()));
                }
            }
        }
        if let Some((_, matched)) = best {
            let base = matched.split('#').next().unwrap_or(matched);
            names.push(base.to_string());
        } else if let Some((_, ename)) = edge_mids.iter().min_by(|(a, _), (b, _)| {
            len3(sub3(g.centroid, *a)).total_cmp(&len3(sub3(g.centroid, *b)))
        }) {
            names.push(format!("{fid}.{kind}.{ename}"));
        } else {
            names.push(format!("{fid}.{kind}.{idx}"));
        }
    }

    dedupe_names(&centroids, &mut names);
    names
}

fn eval_fillet(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let radius = match param_expr(params, "radius", vars) {
        Ok(r) if r > 0.0 => r,
        Ok(r) => return FeatureOutcome::Err(format!("fillet radius must be > 0 (got {r})")),
        Err(e) => return FeatureOutcome::Skipped(format!("fillet missing radius ({e})")),
    };
    let ftype = param_choice(params, "type", "constant");
    let flip = param_bool(params, "flip", false);
    let radius2 = if ftype == "variable" {
        param_expr(params, "radius2", vars).ok()
    } else {
        None
    };
    let (r_start, r_end) = match radius2 {
        Some(r2) if flip => (r2, Some(radius)),
        Some(r2) => (radius, Some(r2)),
        None => (radius, None),
    };
    let skip_failing = param_bool(params, "skip_failing", false);
    // A non-circular cross-section (constant fillets only): `radius` is the setback on the
    // edge's first face, `setback2` on the other for an elliptic one.
    let section = if ftype == "variable" {
        None
    } else {
        match fillet_section(params, vars, radius) {
            Ok(s) => s,
            Err(e) => return FeatureOutcome::Err(e),
        }
    };

    let edge_refs = param_refs(params, "edges");
    let by_body: BTreeMap<String, Vec<(Edge, Option<Face>)>> = if edge_refs.is_empty() {
        let Some(key) = state.body_order.first().cloned() else {
            return FeatureOutcome::Err("fillet has no target body".to_string());
        };
        let existing = &state.bodies[&key];
        let mut edges = IndexedMapOfShape::new();
        top_exp::map_shapes(existing, ShapeEnum::Edge, &mut edges);
        let all = (1..=edges.extent())
            .map(|i| (Edge::from_shape_unchecked(edges.find_key(i).clone()), None))
            .collect();
        let mut m = BTreeMap::new();
        m.insert(key, all);
        m
    } else {
        match resolve_blend_edges(&edge_refs, state) {
            Ok(m) => m,
            Err(e) => return FeatureOutcome::Err(e),
        }
    };

    for (bid, picked) in by_body {
        let existing = state.bodies[&bid].clone();
        let old_names = state.body_face_names.get(&bid).cloned().unwrap_or_default();
        let orig_pairs = shape_faces_and_names(&existing, &old_names, &bid);
        let all_body_edges = compute_body_edges(&existing, &old_names);
        let picked_edge_names: Vec<(Edge, String)> = picked
            .iter()
            .map(|(pe, _)| {
                let nm = all_body_edges
                    .iter()
                    .find(|(be, _, _)| be.is_same(pe.as_shape()))
                    .map(|(_, nm, _)| nm.clone())
                    .unwrap_or_default();
                (pe.clone(), nm)
            })
            .collect();
        let srcs = state.body_face_sources(&bid, false);
        let mut mk = occt_fillet::MakeFillet::new(existing.clone());
        for (e, face) in &picked {
            if let Some((sec, d1, d2)) = &section {
                if let Err(err) = mk.add_section(sec.clone(), *d1, *d2, e, face.as_ref()) {
                    return FeatureOutcome::Err(format!("fillet section: {err}"));
                }
            } else if let Some(r2) = r_end {
                mk.add_variable(r_start, r2, e);
            } else {
                mk.add_radius(r_start, e);
            }
        }
        mk.build();
        let (res_shape, res_names) = match mk.shape() {
            Ok(s) => {
                let rs = s.clone();
                let rn = remap_blend_face_names(
                    fid,
                    "fillet",
                    &rs,
                    &orig_pairs,
                    &picked_edge_names,
                    |sh| mk.modified(sh),
                    |sh| mk.generated(sh),
                    |sh| mk.is_deleted(sh),
                    &srcs,
                );
                (rs, rn)
            }
            Err(e) if skip_failing && picked.len() > 1 => {
                // Retry edge-by-edge skipping failing edges.
                let mut cur = existing;
                let mut any_ok = false;
                for (e, _) in &picked {
                    let mut m1 = occt_fillet::MakeFillet::new(cur.clone());
                    if let Some(r2) = r_end {
                        m1.add_variable(r_start, r2, e);
                    } else {
                        m1.add_radius(r_start, e);
                    }
                    m1.build();
                    if let Ok(s) = m1.shape() {
                        cur = s.clone();
                        any_ok = true;
                    }
                }
                if !any_ok {
                    return FeatureOutcome::Err(format!("MakeFillet failed: {e}"));
                }
                let rn = remap_blend_face_names(
                    fid,
                    "fillet",
                    &cur,
                    &orig_pairs,
                    &picked_edge_names,
                    |_| &[],
                    |_| &[],
                    |_| false,
                    &srcs,
                );
                (cur, rn)
            }
            Err(e) => {
                let detail = mk
                    .last_error()
                    .map(|le| format!("{e} ({le})"))
                    .unwrap_or_else(|| format!("{e}"));
                return FeatureOutcome::Err(format!("MakeFillet failed: {detail}"));
            }
        };
        state.set_body(bid, res_shape, res_names);
    }
    FeatureOutcome::Ok
}

/// The fillet's cross-section when it is not circular, with its two setbacks:
/// `section` conic (`rho`), curvature (G2), elliptic (`setback2` on the second face) or
/// bezier (`poles` "a,b; a,b; …" in contact coordinates, optional `weights` "w, w, …").
fn fillet_section(
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    d: f64,
) -> Result<Option<(occt_fillet::BlendSection, f64, f64)>, String> {
    use occt_fillet::BlendSection;
    let numbers = |key: &str, text: &str| -> Result<Vec<f64>, String> {
        text.split([',', ';'])
            .map(str::trim)
            .filter(|t| !t.is_empty())
            .map(|t| {
                t.parse::<f64>()
                    .map_err(|_| format!("fillet {key}: `{t}` is not a number"))
            })
            .collect()
    };
    let sec = match param_choice(params, "section", "circular") {
        "circular" | "" => return Ok(None),
        "conic" => {
            let rho = param_expr(params, "rho", vars).unwrap_or(0.5);
            (BlendSection::Conic { rho }, d, d)
        }
        "curvature" => (BlendSection::Curvature, d, d),
        "elliptic" => {
            let d2 = param_expr(params, "setback2", vars)
                .map_err(|e| format!("fillet second setback: {e}"))?;
            (BlendSection::Elliptic, d, d2)
        }
        "bezier" => {
            let text = param_text(params, "poles");
            let flat = numbers("poles", text)?;
            if flat.len() % 2 != 0 {
                return Err("fillet poles: give them as pairs a,b; a,b; …".to_string());
            }
            let poles = flat.chunks(2).map(|c| (c[0], c[1])).collect();
            let weights = match param_text(params, "weights").trim() {
                "" => None,
                w => Some(numbers("weights", w)?),
            };
            (BlendSection::Bezier { poles, weights }, d, d)
        }
        other => return Err(format!("unknown fillet section `{other}`")),
    };
    sec.0
        .validate()
        .map_err(|e| format!("fillet section: {e}"))?;
    Ok(Some(sec))
}

fn eval_chamfer(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let dist = match param_expr(params, "distance", vars) {
        Ok(d) if d > 0.0 => d,
        Ok(d) => return FeatureOutcome::Err(format!("chamfer distance must be > 0 (got {d})")),
        Err(e) => return FeatureOutcome::Skipped(format!("chamfer missing distance ({e})")),
    };
    let ctype = param_choice(params, "type", "equal");
    let flip = param_bool(params, "flip", false);
    let dist2 = if matches!(ctype, "two" | "two_distances") {
        param_expr(params, "distance2", vars).ok()
    } else {
        None
    };
    let angle_rad = if matches!(ctype, "angle" | "distance_angle") {
        param_angle_rad(params, "angle", vars, &state.angle_vars).ok()
    } else {
        None
    };
    // Variable: `distance` -> `distance_end` on the first face, `distance2` -> `distance2_end` on
    // the other, from the edge's start to its end (`MakeChamfer::add_variable`, one edge a build).
    let variable = if ctype == "variable" {
        let mut v = [0.0; 3];
        for (k, key) in ["distance_end", "distance2", "distance2_end"]
            .iter()
            .enumerate()
        {
            v[k] = match param_expr(params, key, vars) {
                Ok(d) if d > 0.0 => d,
                Ok(d) => {
                    return FeatureOutcome::Err(format!("chamfer {key} must be > 0 (got {d})"))
                }
                Err(e) => return FeatureOutcome::Err(format!("chamfer {key}: {e}")),
            };
        }
        Some(v)
    } else {
        None
    };

    let edge_refs = param_refs(params, "edges");
    let by_body: BTreeMap<String, Vec<(Edge, Option<Face>)>> = if edge_refs.is_empty() {
        let Some(key) = state.body_order.first().cloned() else {
            return FeatureOutcome::Err("chamfer has no target body".to_string());
        };
        let existing = &state.bodies[&key];
        let mut ef = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(existing, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
        let all = (1..=ef.extent())
            .map(|i| {
                let e = Edge::from_shape_unchecked(ef.find_key(i).clone());
                (e, None)
            })
            .collect();
        let mut m = BTreeMap::new();
        m.insert(key, all);
        m
    } else {
        match resolve_blend_edges(&edge_refs, state) {
            Ok(m) => m,
            Err(e) => return FeatureOutcome::Err(e),
        }
    };

    if variable.is_some() && by_body.values().map(Vec::len).sum::<usize>() != 1 {
        return FeatureOutcome::Err(
            "a variable chamfer takes one edge: add a chamfer for each edge".to_string(),
        );
    }
    for (bid, picked) in by_body {
        let existing = state.bodies[&bid].clone();
        let old_names = state.body_face_names.get(&bid).cloned().unwrap_or_default();
        let orig_pairs = shape_faces_and_names(&existing, &old_names, &bid);
        let all_body_edges = compute_body_edges(&existing, &old_names);
        let picked_edge_names: Vec<(Edge, String)> = picked
            .iter()
            .map(|(pe, _)| {
                let nm = all_body_edges
                    .iter()
                    .find(|(be, _, _)| be.is_same(pe.as_shape()))
                    .map(|(_, nm, _)| nm.clone())
                    .unwrap_or_default();
                (pe.clone(), nm)
            })
            .collect();
        let srcs = state.body_face_sources(&bid, false);
        let mut mk = occt_fillet::MakeChamfer::new(existing.clone());
        for (e, hint_f) in &picked {
            if let Some([d_end, d2, d2_end]) = variable {
                let Some(f) = chamfer_first_side(&existing, e, hint_f.as_ref(), flip) else {
                    return FeatureOutcome::Err(
                        "chamfer: the edge has no face on its first side".to_string(),
                    );
                };
                mk.add_variable((dist, d_end), (d2, d2_end), e, &f);
                continue;
            }
            if dist2.is_some() || angle_rad.is_some() {
                if let Some(f) = chamfer_first_side(&existing, e, hint_f.as_ref(), flip) {
                    if let Some(d2) = dist2 {
                        mk.add_two_dist(dist, d2, e, &f);
                        continue;
                    }
                    if let Some(ang) = angle_rad {
                        mk.add_da(dist, ang, e, &f);
                        continue;
                    }
                }
            }
            mk.add_sym(dist, e);
        }
        mk.build();
        match mk.shape() {
            Ok(s) => {
                let res_shape = s.clone();
                let res_names = remap_blend_face_names(
                    fid,
                    "chamfer",
                    &res_shape,
                    &orig_pairs,
                    &picked_edge_names,
                    |sh| mk.modified(sh),
                    |sh| mk.generated(sh),
                    |sh| mk.is_deleted(sh),
                    &srcs,
                );
                state.set_body(bid, res_shape, res_names);
            }
            Err(e) => {
                let detail = mk
                    .last_error()
                    .map(|le| format!("{e} ({le})"))
                    .unwrap_or_else(|| format!("{e}"));
                return FeatureOutcome::Err(format!("MakeChamfer failed: {detail}"));
            }
        }
    }
    FeatureOutcome::Ok
}

// ---------------------------------------------------------------- hole

/// ISO 261 / ISO 273 / ISO 4762 / ISO 7380-1 / ISO 10642 / ISO 4032 metric table
/// matching `gc-core/src/standards/metric.rs`.
struct MetricHoleRow {
    label: &'static str,
    d: f64,
    tap_coarse: f64,
    clearance: [f64; 3],  // [close/fine, normal/medium, loose/coarse]
    cbore_4762: [f64; 2], // [diameter, depth]
    csink_10642: f64,     // 90 deg countersink diameter
    cbore_7380: [f64; 2], // [diameter, depth]
    nut_4032_e: f64,      // across corners e_min (spotface = ceil(e + 2))
}

#[rustfmt::skip]
const METRIC_HOLE_TABLE: &[MetricHoleRow] = &[
    MetricHoleRow { label: "M1",   d: 1.0,  tap_coarse: 0.75, clearance: [1.1, 1.2, 1.3],    cbore_4762: [0.0, 0.0],    csink_10642: 0.0,   cbore_7380: [0.0, 0.0],   nut_4032_e: 0.0 },
    MetricHoleRow { label: "M1.2", d: 1.2,  tap_coarse: 0.95, clearance: [1.3, 1.4, 1.5],    cbore_4762: [0.0, 0.0],    csink_10642: 0.0,   cbore_7380: [0.0, 0.0],   nut_4032_e: 0.0 },
    MetricHoleRow { label: "M1.4", d: 1.4,  tap_coarse: 1.1,  clearance: [1.5, 1.6, 1.8],    cbore_4762: [0.0, 0.0],    csink_10642: 0.0,   cbore_7380: [0.0, 0.0],   nut_4032_e: 0.0 },
    MetricHoleRow { label: "M1.6", d: 1.6,  tap_coarse: 1.25, clearance: [1.7, 1.8, 2.0],    cbore_4762: [3.5, 1.8],    csink_10642: 0.0,   cbore_7380: [0.0, 0.0],   nut_4032_e: 3.41 },
    MetricHoleRow { label: "M2",   d: 2.0,  tap_coarse: 1.6,  clearance: [2.2, 2.4, 2.6],    cbore_4762: [4.4, 2.2],    csink_10642: 4.4,   cbore_7380: [0.0, 0.0],   nut_4032_e: 4.32 },
    MetricHoleRow { label: "M2.5", d: 2.5,  tap_coarse: 2.05, clearance: [2.7, 2.9, 3.1],    cbore_4762: [5.5, 2.7],    csink_10642: 5.5,   cbore_7380: [0.0, 0.0],   nut_4032_e: 5.45 },
    MetricHoleRow { label: "M3",   d: 3.0,  tap_coarse: 2.5,  clearance: [3.2, 3.4, 3.6],    cbore_4762: [6.5, 3.3],    csink_10642: 6.72,  cbore_7380: [6.5, 2.1],   nut_4032_e: 6.01 },
    MetricHoleRow { label: "M3.5", d: 3.5,  tap_coarse: 2.9,  clearance: [3.7, 3.9, 4.2],    cbore_4762: [0.0, 0.0],    csink_10642: 0.0,   cbore_7380: [0.0, 0.0],   nut_4032_e: 6.58 },
    MetricHoleRow { label: "M4",   d: 4.0,  tap_coarse: 3.3,  clearance: [4.3, 4.5, 4.8],    cbore_4762: [8.0, 4.4],    csink_10642: 8.96,  cbore_7380: [8.5, 2.6],   nut_4032_e: 7.66 },
    MetricHoleRow { label: "M5",   d: 5.0,  tap_coarse: 4.2,  clearance: [5.3, 5.5, 5.8],    cbore_4762: [10.0, 5.4],   csink_10642: 11.2,  cbore_7380: [10.5, 3.2],  nut_4032_e: 8.79 },
    MetricHoleRow { label: "M6",   d: 6.0,  tap_coarse: 5.0,  clearance: [6.4, 6.6, 7.0],    cbore_4762: [11.0, 6.5],   csink_10642: 13.44, cbore_7380: [11.5, 3.7],  nut_4032_e: 11.05 },
    MetricHoleRow { label: "M7",   d: 7.0,  tap_coarse: 6.0,  clearance: [7.4, 7.6, 8.0],    cbore_4762: [0.0, 0.0],    csink_10642: 0.0,   cbore_7380: [0.0, 0.0],   nut_4032_e: 0.0 },
    MetricHoleRow { label: "M8",   d: 8.0,  tap_coarse: 6.8,  clearance: [8.4, 9.0, 10.0],   cbore_4762: [14.0, 8.6],   csink_10642: 17.92, cbore_7380: [15.0, 4.8],  nut_4032_e: 14.38 },
    MetricHoleRow { label: "M9",   d: 9.0,  tap_coarse: 7.8,  clearance: [9.5, 10.0, 11.0],  cbore_4762: [0.0, 0.0],    csink_10642: 0.0,   cbore_7380: [0.0, 0.0],   nut_4032_e: 0.0 },
    MetricHoleRow { label: "M10",  d: 10.0, tap_coarse: 8.5,  clearance: [10.5, 11.0, 12.0], cbore_4762: [17.5, 10.8],  csink_10642: 22.4,  cbore_7380: [18.5, 5.9],  nut_4032_e: 17.77 },
    MetricHoleRow { label: "M12",  d: 12.0, tap_coarse: 10.2, clearance: [13.0, 13.5, 14.5], cbore_4762: [20.0, 13.0],  csink_10642: 26.88, cbore_7380: [22.0, 7.0],  nut_4032_e: 20.03 },
    MetricHoleRow { label: "M14",  d: 14.0, tap_coarse: 12.0, clearance: [15.0, 15.5, 16.5], cbore_4762: [24.0, 15.0],  csink_10642: 30.8,  cbore_7380: [0.0, 0.0],   nut_4032_e: 23.36 },
    MetricHoleRow { label: "M16",  d: 16.0, tap_coarse: 14.0, clearance: [17.0, 17.5, 18.5], cbore_4762: [26.0, 17.5],  csink_10642: 33.6,  cbore_7380: [29.0, 9.2],  nut_4032_e: 26.75 },
    MetricHoleRow { label: "M18",  d: 18.0, tap_coarse: 15.5, clearance: [19.0, 20.0, 21.0], cbore_4762: [0.0, 0.0],    csink_10642: 0.0,   cbore_7380: [0.0, 0.0],   nut_4032_e: 29.56 },
    MetricHoleRow { label: "M20",  d: 20.0, tap_coarse: 17.5, clearance: [21.0, 22.0, 24.0], cbore_4762: [33.0, 21.5],  csink_10642: 40.32, cbore_7380: [0.0, 0.0],   nut_4032_e: 32.95 },
    MetricHoleRow { label: "M22",  d: 22.0, tap_coarse: 19.5, clearance: [23.0, 24.0, 26.0], cbore_4762: [0.0, 0.0],    csink_10642: 0.0,   cbore_7380: [0.0, 0.0],   nut_4032_e: 37.29 },
    MetricHoleRow { label: "M24",  d: 24.0, tap_coarse: 21.0, clearance: [25.0, 26.0, 28.0], cbore_4762: [40.0, 25.5],  csink_10642: 48.0,  cbore_7380: [0.0, 0.0],   nut_4032_e: 39.55 },
    MetricHoleRow { label: "M27",  d: 27.0, tap_coarse: 24.0, clearance: [28.0, 30.0, 32.0], cbore_4762: [0.0, 0.0],    csink_10642: 0.0,   cbore_7380: [0.0, 0.0],   nut_4032_e: 45.2 },
    MetricHoleRow { label: "M30",  d: 30.0, tap_coarse: 26.5, clearance: [31.0, 33.0, 35.0], cbore_4762: [50.0, 32.0],  csink_10642: 0.0,   cbore_7380: [0.0, 0.0],   nut_4032_e: 50.85 },
];

fn lookup_metric_hole_row(size: &str) -> Option<&'static MetricHoleRow> {
    let s = size.trim().to_ascii_uppercase();
    let base = s.split('X').next().unwrap_or(&s).trim();
    METRIC_HOLE_TABLE.iter().find(|r| r.label == base)
}

fn standard_drill_diameter(size: &str, hole_kind: &str, fit: &str) -> Option<f64> {
    let s = size.trim().to_ascii_uppercase();
    let is_tapped = hole_kind == "tapped" || hole_kind == "tapered_tapped";
    let fit_idx = match fit {
        "close" => 0,
        "loose" => 2,
        _ => 1,
    };
    if let Some(row) = lookup_metric_hole_row(&s) {
        if is_tapped {
            // Check fine pitch like "M8X1" -> d - pitch rounded to 0.05 mm.
            if let Some((_, pitch_str)) = s.split_once('X') {
                let p_num: String = pitch_str
                    .trim()
                    .chars()
                    .take_while(|c| c.is_ascii_digit() || *c == '.')
                    .collect();
                if let Ok(pitch) = p_num.parse::<f64>() {
                    if pitch > 0.0 && pitch < row.d {
                        return Some(((row.d - pitch) * 20.0).round() / 20.0);
                    }
                }
            }
            return Some(row.tap_coarse);
        }
        return Some(row.clearance[fit_idx]);
    }
    if let Some(rest) = s.strip_prefix('M') {
        let num_str: String = rest
            .chars()
            .take_while(|c| c.is_ascii_digit() || *c == '.')
            .collect();
        if let Ok(d) = num_str.parse::<f64>() {
            if d > 0.0 {
                return Some(if is_tapped { d * 0.85 } else { d * 1.1 });
            }
        }
    }
    None
}

/// Build a cylinder solid along `axis_dir` starting at `origin` with radius `r` and length `h`.
fn make_cylinder_solid(origin: [f64; 3], axis_dir: [f64; 3], r: f64, h: f64) -> Result<Shape, String> {
    let f = PlaneFrame::from_normal(origin, axis_dir);
    let ax2 = f.ax2_at([0.0, 0.0])?;
    let mut cyl = MakeOneAxis::cylinder_axes(ax2, r, h);
    let solid = cyl.solid().map_err(|e| format!("hole cylinder: {e}"))?;
    Ok(solid.into_shape())
}

/// Interval `[t0, t1]` inside `[0, len]` where ray `at + t * dir` meets an axis-aligned box
/// `[min_x, min_y, min_z, max_x, max_y, max_z]` (padded by `pad`).
fn ray_bbox_interval(
    at: [f64; 3],
    dir: [f64; 3],
    len: f64,
    bb: [f64; 6],
    pad: f64,
) -> Option<(f64, f64)> {
    let (mut t0, mut t1) = (0.0_f64, len);
    for i in 0..3 {
        let (lo, hi) = (bb[i] - pad, bb[i + 3] + pad);
        if dir[i].abs() < 1e-12 {
            if at[i] < lo || at[i] > hi {
                return None;
            }
            continue;
        }
        let (a, b) = ((lo - at[i]) / dir[i], (hi - at[i]) / dir[i]);
        t0 = t0.max(a.min(b));
        t1 = t1.min(a.max(b));
        if t0 > t1 {
            return None;
        }
    }
    Some((t0, t1))
}

/// Find the first `(entry, exit)` material run along ray `at + t * dir` (`-1e-3 <= t <= reach`)
/// across `target_ids` using `SolidClassifier` clipped to each body's bounding box.
fn ray_first_material_hit(
    at: [f64; 3],
    dir: [f64; 3],
    reach: f64,
    target_ids: &[String],
    state: &EvalState,
) -> Option<(f64, f64)> {
    const BACK: f64 = 1e-3;
    let origin = add3(at, scale3(dir, -BACK));
    let total_len = reach + BACK;
    let mut best: Option<(f64, f64)> = None;
    for bid in target_ids {
        let Some(shape) = state.bodies.get(bid) else {
            continue;
        };
        let Some(bb) = shape_bbox(shape) else {
            continue;
        };
        let Some((t_lo, t_hi)) = ray_bbox_interval(origin, dir, total_len, bb, 1e-3) else {
            continue;
        };
        let Ok(mut clf) = SolidClassifier::new(shape) else {
            continue;
        };
        let span = (t_hi - t_lo).max(0.0);
        let step = (span / 64.0).clamp(0.01, 1.0);
        let t_start = (t_lo - step).max(0.0);
        let t_end = (t_hi + step).min(total_len);
        let n = ((t_end - t_start) / step).ceil().max(1.0) as usize;
        let is_in = |clf: &mut SolidClassifier, t: f64| -> bool {
            let p = add3(origin, scale3(dir, t));
            clf.perform(&Pnt::new(p[0], p[1], p[2]), 1e-5).is_ok()
                && matches!(clf.state(), State::In | State::On)
        };

        let mut prev_t = t_start;
        let mut prev_in = is_in(&mut clf, prev_t);
        let mut entry = if prev_in { Some(prev_t) } else { None };
        let mut exit = None;
        for k in 1..=n {
            let t = if k == n {
                t_end
            } else {
                (t_start + k as f64 * step).min(t_end)
            };
            let now_in = is_in(&mut clf, t);
            if now_in != prev_in {
                // Refine transition by bisection.
                let (mut a, mut b) = (prev_t, t);
                for _ in 0..16 {
                    let m = 0.5 * (a + b);
                    if is_in(&mut clf, m) == prev_in {
                        a = m;
                    } else {
                        b = m;
                    }
                }
                let edge_t = 0.5 * (a + b);
                if !prev_in {
                    if entry.is_none() {
                        entry = Some(edge_t);
                    }
                } else if entry.is_some() {
                    exit = Some(edge_t);
                    break;
                }
            }
            prev_t = t;
            prev_in = now_in;
        }
        if let Some(t0_raw) = entry {
            let t1_raw = exit.unwrap_or(t_end);
            let t0 = (t0_raw - BACK).max(0.0);
            let t1 = (t1_raw - BACK).max(0.0);
            if t1 - t0 > 1e-4 && best.is_none_or(|(b0, _)| t0 < b0) {
                best = Some((t0, t1));
            }
        }
    }
    best
}

/// Choose drill direction into material matching `gc-features/src/regen/project.rs::drill_direction`:
/// 1. Short-range `SolidClassifier` probe along `+n` vs `-n` starting at `±1e-3` (handles thin
///    shelled walls and concave brackets where bbox lies on both sides).
/// 2. Full-reach ray `SolidClassifier` scan along `+n` vs `-n` (handles sketches on offset datum
///    planes or bodies shifted by a `transform`).
/// 3. Ray-bbox slab entry fallback along `±n` (first tight, then infinite-line padded by
///    `hole_radius + 1e-2` for edge-centered / grazing holes).
fn choose_drill_dir(
    at: [f64; 3],
    normal: [f64; 3],
    flip: bool,
    hole_radius: f64,
    target_ids: &[String],
    state: &EvalState,
) -> [f64; 3] {
    let n = norm3(normal);
    let neg = scale3(n, -1.0);

    // 1. Short-range actual solid material check (`1e-3..1.0 mm` ahead, with `-1e-3` bbox slack).
    let material_score = |dir: [f64; 3]| -> f64 {
        let mut score = 0.0;
        let back_start = add3(at, scale3(dir, -1e-3));
        for bid in target_ids {
            let Some(shape) = state.bodies.get(bid) else {
                continue;
            };
            let Some(bb) = shape_bbox(shape) else {
                continue;
            };
            if ray_bbox_interval(back_start, dir, 2.0 + 1e-3, bb, 1e-2).is_none() {
                continue;
            }
            if let Ok(mut clf) = SolidClassifier::new(shape) {
                for &d in &[1e-3_f64, 0.01, 0.05, 0.25, 0.5, 1.0] {
                    let p = add3(at, scale3(dir, d));
                    if clf.perform(&Pnt::new(p[0], p[1], p[2]), 1e-5).is_ok()
                        && clf.state() == State::In
                    {
                        score += d;
                    }
                }
            }
        }
        score
    };
    let fwd_short = material_score(n);
    let back_short = material_score(neg);

    let base = if fwd_short > 2.0 * back_short + 1e-6 {
        n
    } else if back_short > 2.0 * fwd_short + 1e-6 {
        neg
    } else {
        // 2. Full-reach ray check along both directions (for offset datum planes / moved bodies).
        let reach = state
            .through_reach(at, n, target_ids)
            .max(state.through_reach(at, neg, target_ids));
        let fwd_hit = ray_first_material_hit(at, n, reach, target_ids, state).map(|(t0, _)| t0);
        let back_hit = ray_first_material_hit(at, neg, reach, target_ids, state).map(|(t0, _)| t0);
        match (fwd_hit, back_hit) {
            (Some(_), None) => n,
            (None, Some(_)) => neg,
            (Some(f), Some(b)) if (f - b).abs() > 1e-6 => {
                if f < b {
                    n
                } else {
                    neg
                }
            }
            _ => {
                // 3. Fallback: closer ray-bbox hit along `+n` vs `-n` (tight first, then padded
                //    by `hole_radius + 1e-2` along the full infinite line).
                let bbox_hit = |dir: [f64; 3], pad: f64| -> Option<f64> {
                    let start = add3(at, scale3(dir, -1e-3));
                    target_ids
                        .iter()
                        .filter_map(|bid| state.bodies.get(bid).and_then(shape_bbox))
                        .filter_map(|bb| {
                            ray_bbox_interval(start, dir, reach + 1e-3, bb, pad).map(|(t0, _)| t0)
                        })
                        .reduce(f64::min)
                };
                match (bbox_hit(n, 1e-3), bbox_hit(neg, 1e-3)) {
                    (Some(_), None) => n,
                    (None, Some(_)) => neg,
                    (Some(f), Some(b)) if (f - b).abs() > 1e-6 => {
                        if f < b {
                            n
                        } else {
                            neg
                        }
                    }
                    _ => {
                        let wide = hole_radius + 1e-2;
                        match (bbox_hit(n, wide), bbox_hit(neg, wide)) {
                            (Some(_), None) => n,
                            (None, Some(_)) => neg,
                            (Some(f), Some(b)) if (f - b).abs() > 1e-6 => {
                                if f < b {
                                    n
                                } else {
                                    neg
                                }
                            }
                            _ => neg,
                        }
                    }
                }
            }
        }
    };
    if flip {
        scale3(base, -1.0)
    } else {
        base
    }
}

fn eval_hole(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    if state.bodies.is_empty() {
        if !state.skipped_features.is_empty() {
            return FeatureOutcome::Skipped(
                "hole has no target body (earlier feature skipped)".to_string(),
            );
        }
        return FeatureOutcome::Err("hole has no target body".to_string());
    }

    // Explicit target scope (`merge_scope` / `scope` / `target` / `targets` / `bodies`).
    let mut scope_ids: Vec<String> = Vec::new();
    let mut scope_refs_raw: Vec<&str> = Vec::new();
    for key in ["merge_scope", "scope", "target", "targets", "bodies"] {
        let refs = param_refs(params, key);
        if !refs.is_empty() {
            scope_refs_raw = refs;
            for r in &scope_refs_raw {
                for bid in state.resolve_body_ids(r) {
                    if !scope_ids.contains(&bid) {
                        scope_ids.push(bid);
                    }
                }
            }
            break;
        }
    }
    if !scope_refs_raw.is_empty()
        && scope_ids.is_empty()
        && scope_refs_raw
            .iter()
            .any(|r| state.ref_references_skipped(r))
    {
        return FeatureOutcome::Skipped("hole scope depends on skipped feature".to_string());
    }

    let default_kind = if params.contains_key("diameter") && !params.contains_key("size") {
        "drilled"
    } else {
        "clearance"
    };
    let hole_kind = param_choice(params, "type", default_kind);
    let style = params
        .get("style")
        .or_else(|| params.get("hole_type"))
        .and_then(|p| p.get("v"))
        .and_then(|v| v.as_str())
        .filter(|s| !s.is_empty())
        .unwrap_or("simple");

    let size = param_choice(params, "size", "M5");
    let fit = param_choice(params, "fit", "normal");
    let fastener = param_choice(params, "fastener", "auto");
    let metric_row = lookup_metric_hole_row(size);

    let diameter = if matches!(hole_kind, "clearance" | "tapped" | "tapered_tapped") {
        standard_drill_diameter(size, hole_kind, fit)
            .or_else(|| param_expr(params, "diameter", vars).ok())
            .unwrap_or(5.0)
    } else {
        param_expr(params, "diameter", vars)
            .ok()
            .or_else(|| standard_drill_diameter(size, hole_kind, fit))
            .unwrap_or(5.0)
    };
    if diameter <= 1e-6 {
        return FeatureOutcome::Err(format!("hole diameter must be > 0 (got {diameter})"));
    }

    let through_all_flag = param_bool(params, "through_all", false);
    let end = if through_all_flag {
        "through_all"
    } else {
        param_choice(
            params,
            "end",
            if params.contains_key("depth") {
                "blind"
            } else {
                "through_all"
            },
        )
    };
    let blind_depth = param_expr(params, "depth", vars).unwrap_or(10.0);
    let flip = param_bool(params, "flip", false);
    let angled_dir = param_refs(params, "direction")
        .first()
        .and_then(|r| state.resolve_axis(r).ok())
        .map(|(_, d)| norm3(d));

    struct HoleLocation {
        at: [f64; 3],
        normal: [f64; 3],
        label: String,
        host_bid: Option<String>,
    }
    struct HoleTool {
        shape: Shape,
        names: Vec<String>,
        bbox: Option<[f64; 6]>,
        at: [f64; 3],
        down: [f64; 3],
        depth: f64,
    }

    // Collect (origin, normal, label, optional host_body_id) locations from `points` and `locations`.
    let mut locations: Vec<HoleLocation> = Vec::new();
    let mut pt_refs = param_refs(params, "points");
    for r in param_refs(params, "locations") {
        if !pt_refs.contains(&r) {
            pt_refs.push(r);
        }
    }
    for r in &pt_refs {
        if let Some(rest) = r
            .strip_prefix("spoint:")
            .or_else(|| r.strip_prefix("point:"))
        {
            if let Some((sk_id, pid)) = rest.split_once(':') {
                let Some(sk) = state.sketches.get(sk_id) else {
                    if state.id_references_skipped(sk_id) {
                        return FeatureOutcome::Skipped(format!(
                            "hole references skipped sketch `{sk_id}`"
                        ));
                    }
                    return FeatureOutcome::Err(format!("hole unknown sketch `{sk_id}`"));
                };
                let Some(&xy) = sk.points.get(pid) else {
                    return FeatureOutcome::Err(format!("hole unknown point `{pid}`"));
                };
                let host = state
                    .sketch_host_body
                    .get(sk_id)
                    .filter(|b| state.bodies.contains_key(*b))
                    .cloned();
                locations.push(HoleLocation {
                    at: sk.frame.to_world_arr(xy),
                    normal: sk.frame.n,
                    label: pid.to_string(),
                    host_bid: host,
                });
            }
        } else if let Some(sk_id) = r
            .strip_prefix("feature:")
            .or_else(|| r.strip_prefix("sketch:"))
        {
            let Some(sk) = state.sketches.get(sk_id) else {
                if state.id_references_skipped(sk_id) {
                    return FeatureOutcome::Skipped(format!(
                        "hole references skipped sketch `{sk_id}`"
                    ));
                }
                return FeatureOutcome::Err(format!("hole unknown sketch `{sk_id}`"));
            };
            let host = state
                .sketch_host_body
                .get(sk_id)
                .filter(|b| state.bodies.contains_key(*b))
                .cloned();
            for (pid, xy) in sk.hole_points() {
                locations.push(HoleLocation {
                    at: sk.frame.to_world_arr(xy),
                    normal: sk.frame.n,
                    label: pid,
                    host_bid: host.clone(),
                });
            }
        } else if let Some(ename) = r.strip_prefix("edge:") {
            let Some((bid, edge, _)) = state.find_edge(ename) else {
                if state.ref_references_skipped(r) {
                    return FeatureOutcome::Skipped(format!(
                        "hole edge `{ename}` depends on skipped feature"
                    ));
                }
                return FeatureOutcome::Err(format!("hole unknown edge `{ename}`"));
            };
            if let Ok((Some(c), _, _)) = bt::curve_transformed(&edge) {
                if let Curve::Circle(circ) = c.as_ref() {
                    let loc = circ.location();
                    let d = circ.axis().direction();
                    locations.push(HoleLocation {
                        at: [loc.x(), loc.y(), loc.z()],
                        normal: [d.x(), d.y(), d.z()],
                        label: format!("e{}", locations.len() + 1),
                        host_bid: Some(bid),
                    });
                }
            }
        } else if let Some(vname) = r.strip_prefix("vertex:") {
            let Some((pt, n_opt)) = state.find_vertex(vname) else {
                if state.ref_references_skipped(r) {
                    return FeatureOutcome::Skipped(format!(
                        "hole vertex `{vname}` depends on skipped feature"
                    ));
                }
                return FeatureOutcome::Err(format!("hole unknown vertex `{vname}`"));
            };
            let n = n_opt.unwrap_or([0.0, 0.0, 1.0]);
            locations.push(HoleLocation {
                at: pt,
                normal: n,
                label: format!("v{}", locations.len() + 1),
                host_bid: None,
            });
        } else if let Some(fname) = r.strip_prefix("face:") {
            let Some(entry) = state.find_face(fname) else {
                if state.ref_references_skipped(r) {
                    return FeatureOutcome::Skipped(format!(
                        "hole face `{fname}` depends on skipped feature"
                    ));
                }
                return FeatureOutcome::Err(format!("hole unknown face `{fname}`"));
            };
            let Some(fr) = entry.frame else {
                return FeatureOutcome::Err(format!("hole face `{fname}` is not planar"));
            };
            locations.push(HoleLocation {
                at: fr.origin,
                normal: fr.n,
                label: fname.to_string(),
                host_bid: Some(entry.body_id.clone()),
            });
        }
    }

    // Fallback shorthand params (`sketch`, `face` + `position`).
    if locations.is_empty() {
        for r in param_refs(params, "sketch") {
            let sk_id = r
                .strip_prefix("feature:")
                .or_else(|| r.strip_prefix("sketch:"))
                .unwrap_or(r);
            if let Some(sk) = state.sketches.get(sk_id) {
                let host = state
                    .sketch_host_body
                    .get(sk_id)
                    .filter(|b| state.bodies.contains_key(*b))
                    .cloned();
                for (pid, xy) in sk.hole_points() {
                    locations.push(HoleLocation {
                        at: sk.frame.to_world_arr(xy),
                        normal: sk.frame.n,
                        label: pid,
                        host_bid: host.clone(),
                    });
                }
            } else if state.id_references_skipped(sk_id) {
                return FeatureOutcome::Skipped(format!(
                    "hole references skipped sketch `{sk_id}`"
                ));
            }
        }
    }
    if locations.is_empty() {
        let face_ref = param_refs(params, "face").first().copied();
        if let Some(fr_ref) = face_ref {
            if state.find_face(fr_ref).is_none()
                && state.resolve_plane_frame(fr_ref).is_err()
                && state.ref_references_skipped(fr_ref)
            {
                return FeatureOutcome::Skipped(format!(
                    "hole face `{fr_ref}` depends on skipped feature"
                ));
            }
        }
        let face_host = face_ref
            .and_then(|r| state.find_face(r))
            .map(|e| e.body_id.clone());
        let face_frame = face_ref.and_then(|r| state.resolve_plane_frame(r).ok());
        let pos_arr = params
            .get("position")
            .and_then(|p| p.get("v"))
            .and_then(|v| v.as_array());
        if let Some(arr) = pos_arr {
            let nums: Vec<f64> = arr.iter().filter_map(|x| x.as_f64()).collect();
            if nums.len() == 3 {
                let n = face_frame.map(|f| f.n).unwrap_or([0.0, 0.0, 1.0]);
                locations.push(HoleLocation {
                    at: [nums[0], nums[1], nums[2]],
                    normal: n,
                    label: "p0".to_string(),
                    host_bid: face_host,
                });
            } else if nums.len() == 2 {
                let fr = face_frame.unwrap_or(PlaneFrame::TOP);
                locations.push(HoleLocation {
                    at: fr.to_world_arr([nums[0], nums[1]]),
                    normal: fr.n,
                    label: "p0".to_string(),
                    host_bid: face_host,
                });
            }
        } else if let Some(fr) = face_frame {
            locations.push(HoleLocation {
                at: fr.origin,
                normal: fr.n,
                label: "f0".to_string(),
                host_bid: face_host,
            });
        }
    }

    if locations.is_empty() {
        return FeatureOutcome::Err("hole has no valid locations".to_string());
    }

    const EPS: f64 = 1e-2;
    let bottom = param_choice(params, "bottom", "drill");
    let tip_angle_deg = param_angle_deg(params, "tip_angle", vars, &state.angle_vars).unwrap_or(118.0);
    let candidate_bodies: Vec<String> = if !scope_ids.is_empty() {
        scope_ids.clone()
    } else {
        state.body_order.clone()
    };
    let mut all_hole_tools: Vec<HoleTool> = Vec::new();

    for HoleLocation {
        at,
        normal,
        label,
        host_bid,
    } in locations
    {
        // When scoping wasn't explicit, prefer probing all candidate bodies (with host body first).
        let mut probe_bodies = candidate_bodies.clone();
        if let Some(ref hb) = host_bid {
            if let Some(pos) = probe_bodies.iter().position(|b| b == hb) {
                if pos > 0 {
                    probe_bodies.remove(pos);
                    probe_bodies.insert(0, hb.clone());
                }
            }
        }
        let default_down =
            choose_drill_dir(at, normal, false, diameter * 0.5, &probe_bodies, state);
        let base_down = match angled_dir {
            Some(d) => {
                if dot3(d, default_down) < 0.0 {
                    scale3(d, -1.0)
                } else {
                    d
                }
            }
            None => default_down,
        };
        let down = if flip {
            scale3(base_down, -1.0)
        } else {
            base_down
        };
        let reach = state.through_reach(at, down, &scope_ids);
        let depth = match end {
            "blind" => blind_depth,
            "up_to_next" => ray_first_material_hit(at, down, reach, &probe_bodies, state)
                .map(|(_, t1)| t1 + 0.05)
                .unwrap_or(reach),
            "up_to_face" => {
                if let Some(up_ref) = param_refs(params, "up_to").first().copied() {
                    if let Some(entry) = state.find_face(up_ref) {
                        let g = extract_face_geom(&entry.face);
                        let d = dot3(sub3(g.centroid, at), down);
                        if d > 1e-6 {
                            d
                        } else {
                            reach
                        }
                    } else if let Some(bid) = state.resolve_body_id(up_ref) {
                        ray_first_material_hit(at, down, reach, &[bid], state)
                            .map(|(_, t1)| t1)
                            .unwrap_or(reach)
                    } else {
                        reach
                    }
                } else {
                    reach
                }
            }
            _ => reach,
        };
        if depth <= 1e-6 {
            return FeatureOutcome::Err("hole depth must be > 0".to_string());
        }

        let start_pt = add3(at, scale3(down, -EPS));
        let main_cyl = match make_cylinder_solid(start_pt, down, diameter * 0.5, depth + EPS) {
            Ok(s) => s,
            Err(e) => return FeatureOutcome::Err(e),
        };
        let mut tool_parts: Vec<(Shape, &str)> = vec![(main_cyl, "wall")];

        // Conical drill point at the bottom of a blind hole (GraphiCAD default: 118 deg, omitted when bottom == "flat").
        if end == "blind"
            && bottom != "flat"
            && tip_angle_deg > 1.0
            && tip_angle_deg < 179.0
        {
            let r = diameter * 0.5;
            let tip_h = r / (tip_angle_deg * 0.5).to_radians().tan();
            if tip_h > 1e-6 {
                let tip_origin = add3(at, scale3(down, depth));
                let cf = PlaneFrame::from_normal(tip_origin, down);
                let ax2 = match cf.ax2_at([0.0, 0.0]) {
                    Ok(a) => a,
                    Err(e) => return FeatureOutcome::Err(e),
                };
                let tip_cone = match MakeOneAxis::cone_axes(ax2, r, 0.0, tip_h)
                    .and_then(|mut c| c.solid())
                {
                    Ok(s) => s.into_shape(),
                    Err(e) => return FeatureOutcome::Err(format!("hole drill tip cone: {e}")),
                };
                tool_parts.push((tip_cone, "tip"));
            }
        }

        match style {
            "counterbore" => {
                let table_cb = metric_row.map(|r| {
                    if fastener == "iso7380" {
                        r.cbore_7380
                    } else {
                        r.cbore_4762
                    }
                });
                let cb_d = param_expr(params, "cbore_diameter", vars)
                    .ok()
                    .or_else(|| table_cb.filter(|t| t[0] > 0.0).map(|t| t[0]))
                    .unwrap_or(diameter * 1.8);
                let cb_h = param_expr(params, "cbore_depth", vars)
                    .ok()
                    .or_else(|| table_cb.filter(|t| t[1] > 0.0).map(|t| t[1]))
                    .unwrap_or(diameter);
                if cb_d > diameter && cb_h > 1e-6 {
                    let cb = match make_cylinder_solid(start_pt, down, cb_d * 0.5, cb_h + EPS) {
                        Ok(s) => s,
                        Err(e) => return FeatureOutcome::Err(e),
                    };
                    tool_parts.push((cb, "cbore"));
                }
            }
            "spotface" => {
                let nominal_d = metric_row.map(|r| r.d).unwrap_or(diameter);
                let sf_d = param_expr(params, "spotface_diameter", vars)
                    .or_else(|_| param_expr(params, "cbore_diameter", vars))
                    .ok()
                    .or_else(|| {
                        metric_row
                            .filter(|r| r.nut_4032_e > 0.0)
                            .map(|r| (r.nut_4032_e + 2.0).ceil())
                    })
                    .unwrap_or_else(|| (2.0 * nominal_d.max(diameter)).ceil());
                let sf_h = param_expr(params, "spotface_depth", vars)
                    .or_else(|_| param_expr(params, "cbore_depth", vars))
                    .unwrap_or(1.0);
                if sf_d > diameter && sf_h > 1e-6 {
                    let sf = match make_cylinder_solid(start_pt, down, sf_d * 0.5, sf_h + EPS) {
                        Ok(s) => s,
                        Err(e) => return FeatureOutcome::Err(e),
                    };
                    tool_parts.push((sf, "cbore"));
                }
            }
            "countersink" => {
                let cs_d = param_expr(params, "csink_diameter", vars)
                    .ok()
                    .or_else(|| {
                        metric_row
                            .filter(|r| r.csink_10642 > 0.0)
                            .map(|r| r.csink_10642)
                    })
                    .unwrap_or(diameter * 2.0);
                let cs_ang_deg = param_angle_deg(params, "csink_angle", vars, &state.angle_vars)
                    .unwrap_or(90.0);
                if cs_d > diameter && cs_ang_deg > 1.0 && cs_ang_deg < 179.0 {
                    let half_tan = (cs_ang_deg * 0.5).to_radians().tan();
                    let h = ((cs_d - diameter) * 0.5) / half_tan;
                    if h > 1e-6 {
                        let r_top = cs_d * 0.5 + EPS * half_tan;
                        let r_bot = diameter * 0.5;
                        let cf = PlaneFrame::from_normal(start_pt, down);
                        let ax2 = match cf.ax2_at([0.0, 0.0]) {
                            Ok(a) => a,
                            Err(e) => return FeatureOutcome::Err(e),
                        };
                        let cone_shape = match MakeOneAxis::cone_axes(ax2, r_top, r_bot, h + EPS)
                            .and_then(|mut c| c.solid())
                        {
                            Ok(s) => s.into_shape(),
                            Err(e) => {
                                return FeatureOutcome::Err(format!("hole countersink cone: {e}"));
                            }
                        };
                        tool_parts.push((cone_shape, "csink"));
                    }
                }
            }
            "counterdrill" => {
                let cd_d = param_expr(params, "cdrill_diameter", vars).unwrap_or(diameter * 1.8);
                let cd_h = param_expr(params, "cdrill_depth", vars).unwrap_or(diameter * 0.5);
                let cd_ang_deg = param_angle_deg(params, "cdrill_angle", vars, &state.angle_vars)
                    .unwrap_or(90.0);
                if cd_d > diameter && cd_h > 1e-6 {
                    let cd_cyl = match make_cylinder_solid(start_pt, down, cd_d * 0.5, cd_h + EPS) {
                        Ok(s) => s,
                        Err(e) => return FeatureOutcome::Err(e),
                    };
                    tool_parts.push((cd_cyl, "cdrill"));
                    if cd_ang_deg > 1.0 && cd_ang_deg < 179.0 {
                        let ch = ((cd_d - diameter) * 0.5) / (cd_ang_deg * 0.5).to_radians().tan();
                        if ch > 1e-6 {
                            let cone_origin = add3(at, scale3(down, cd_h));
                            let cf = PlaneFrame::from_normal(cone_origin, down);
                            let ax2 = match cf.ax2_at([0.0, 0.0]) {
                                Ok(a) => a,
                                Err(e) => return FeatureOutcome::Err(e),
                            };
                            let cone_shape = match MakeOneAxis::cone_axes(
                                ax2,
                                cd_d * 0.5,
                                diameter * 0.5,
                                ch,
                            )
                            .and_then(|mut c| c.solid())
                            {
                                Ok(s) => s.into_shape(),
                                Err(e) => {
                                    return FeatureOutcome::Err(format!(
                                        "hole counterdrill cone: {e}"
                                    ));
                                }
                            };
                            tool_parts.push((cone_shape, "cdrill_cone"));
                        }
                    }
                }
            }
            _ => {}
        }

        // Fuse multi-part hole tool (e.g. cylinder + conical drill tip / counterbore) into one
        // manifold solid per location so touching internal caps vanish cleanly before cutting.
        let named_parts: Vec<(Shape, Vec<String>)> = tool_parts
            .into_iter()
            .map(|(tool, part_tag)| {
                let n_faces = face_count(&tool);
                let tool_names: Vec<String> = (0..n_faces)
                    .map(|i| format!("{fid}.hole.{label}.{part_tag}{i}"))
                    .collect();
                (tool, tool_names)
            })
            .collect();

        if named_parts.len() > 1 {
            match fuse_named_shapes(fid, named_parts.clone(), "Fuse hole tool parts") {
                Ok((fused_tool, fused_names)) => {
                    let tb = shape_bbox(&fused_tool);
                    state
                        .feature_cuts
                        .entry(fid.to_string())
                        .or_default()
                        .push(fused_tool.clone());
                    all_hole_tools.push(HoleTool {
                        shape: fused_tool,
                        names: fused_names,
                        bbox: tb,
                        at,
                        down,
                        depth,
                    });
                    continue;
                }
                Err(_) => {
                    // Fallback: pass individual parts to Cut::new_multi.
                }
            }
        }
        for (tool, tool_names) in named_parts {
            let tb = shape_bbox(&tool);
            state
                .feature_cuts
                .entry(fid.to_string())
                .or_default()
                .push(tool.clone());
            all_hole_tools.push(HoleTool {
                shape: tool,
                names: tool_names,
                bbox: tb,
                at,
                down,
                depth,
            });
        }
    }

    // Batch all hole tools hitting each target body into a single `Cut::new_multi` pass.
    let body_ids: Vec<String> = if !scope_ids.is_empty() {
        scope_ids
    } else {
        state.body_order.clone()
    };
    let single_body = body_ids.len() == 1;
    let mut any_hit = false;

    for tid in body_ids {
        let Some(existing) = state.bodies.get(&tid).cloned() else {
            continue;
        };
        let body_bb = shape_bbox(&existing);
        let mut body_tools: Vec<(Shape, Vec<String>)> = all_hole_tools
            .iter()
            .filter(|ht| {
                bboxes_overlap_tol(body_bb, ht.bbox, 1e-3)
                    || body_bb.is_some_and(|bb| {
                        let start = add3(ht.at, scale3(ht.down, -EPS));
                        ray_bbox_interval(
                            start,
                            ht.down,
                            ht.depth + 2.0 * EPS,
                            bb,
                            diameter * 0.5 + 1e-2,
                        )
                        .is_some()
                    })
            })
            .map(|ht| (ht.shape.clone(), ht.names.clone()))
            .collect();
        if body_tools.is_empty() && single_body {
            body_tools = all_hole_tools
                .iter()
                .map(|ht| (ht.shape.clone(), ht.names.clone()))
                .collect();
        }
        if body_tools.is_empty() {
            continue;
        }
        any_hit = true;
        let existing_names = state.body_face_names.get(&tid).cloned().unwrap_or_default();
        let (res_shape, res_names) = match cut_named_tools(
            fid,
            (existing, existing_names),
            body_tools,
            "BOP Cut (hole)",
        ) {
            Ok(x) => x,
            Err(e) => return FeatureOutcome::Err(e),
        };
        if face_count(&res_shape) == 0 {
            state.remove_body(&tid);
        } else {
            state.set_body(tid, res_shape, res_names);
        }
    }

    if !any_hit {
        return FeatureOutcome::Err("remove has no overlapping target body".to_string());
    }

    FeatureOutcome::Ok
}

// ---------------------------------------------------------------- boolean

fn eval_boolean(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let op = param_choice(params, "operation", "union");
    let keep_tools = param_bool(params, "keep_tools", false);

    let mut target_refs = param_refs(params, "targets");
    if target_refs.is_empty() {
        target_refs = param_refs(params, "bodies");
    }
    let tool_refs = param_refs(params, "tools");

    let targets: Vec<String> = target_refs
        .iter()
        .flat_map(|r| state.resolve_body_ids(r))
        .collect();
    let mut tools: Vec<String> = tool_refs
        .iter()
        .flat_map(|r| state.resolve_body_ids(r))
        .collect();

    if targets.is_empty() {
        if target_refs.iter().any(|r| state.ref_references_skipped(r)) {
            return FeatureOutcome::Skipped("boolean target depends on skipped feature".to_string());
        }
        return FeatureOutcome::Err("boolean has no valid targets".to_string());
    }
    let first = targets[0].clone();
    if op == "union" {
        tools.extend(targets[1..].iter().cloned());
    }
    tools.retain(|t| t != &first);
    // Dedup preserving order.
    let mut seen = HashSet::new();
    tools.retain(|t| seen.insert(t.clone()));
    if tools.is_empty() {
        if tool_refs.iter().any(|r| state.ref_references_skipped(r))
            || target_refs.iter().any(|r| state.ref_references_skipped(r))
        {
            return FeatureOutcome::Skipped("boolean tool depends on skipped feature".to_string());
        }
        return FeatureOutcome::Err("boolean has no valid tools".to_string());
    }

    let first_shape = state.bodies[&first].clone();
    let first_names = state.body_face_names.get(&first).cloned().unwrap_or_default();
    let tool_items: Vec<(Shape, Vec<String>)> = tools
        .iter()
        .map(|tid| {
            let s = state.bodies[tid].clone();
            let nms = state.body_face_names.get(tid).cloned().unwrap_or_default();
            (s, nms)
        })
        .collect();

    let (res_shape, res_names) = match op {
        "union" => {
            let mut items = Vec::with_capacity(tool_items.len() + 1);
            items.push((first_shape, first_names));
            items.extend(tool_items);
            match fuse_named_shapes(fid, items, "boolean union") {
                Ok(x) => x,
                Err(e) => return FeatureOutcome::Err(e),
            }
        }
        "subtract" => {
            match cut_named_tools(fid, (first_shape, first_names), tool_items, "boolean subtract") {
                Ok(x) => x,
                Err(e) => return FeatureOutcome::Err(e),
            }
        }
        "intersect" => {
            match common_named_tools(
                fid,
                (first_shape, first_names),
                tool_items,
                "boolean intersect",
            ) {
                Ok(x) => x,
                Err(e) => return FeatureOutcome::Err(e),
            }
        }
        other => {
            return FeatureOutcome::Skipped(format!("unsupported boolean operation `{other}`"));
        }
    };

    if !keep_tools || op == "union" {
        for tid in &tools {
            if op == "union" {
                state.body_aliases.insert(tid.clone(), first.clone());
            }
            state.remove_body(tid);
        }
    }
    if face_count(&res_shape) == 0 {
        state.remove_body(&first);
    } else {
        state.set_body(first, res_shape, res_names);
    }
    FeatureOutcome::Ok
}

// ---------------------------------------------------------------- transform & mirror geometry helper

/// Apply any `Trsf` (rigid motion, reflection/mirror, or uniform scale) to a `Shape`.
/// Always bakes the transform into fresh geometry (`rebuild_shape_with_trsf`, matching
/// `BRepBuilderAPI_Transform(S, T, copyGeom=true)`) so downstream BOPs never share
/// TShapes with differing Locations and negative/scaled transforms work uniformly.
fn apply_trsf_to_shape(shape: &Shape, trsf: &Trsf) -> Result<Shape, String> {
    rebuild_shape_with_trsf(shape, trsf)
}

fn rebuild_shape_with_trsf(shape: &Shape, trsf: &Trsf) -> Result<Shape, String> {
    let b = Builder;
    let ascale = trsf.scale_factor().abs();
    let rev_face = trsf.is_negative();

    // 1. Transform every unique vertex (with accumulated location baked in).
    let mut vm = IndexedMapOfShape::new();
    top_exp::map_shapes(shape, ShapeEnum::Vertex, &mut vm);
    let mut new_verts: Vec<Vertex> = Vec::with_capacity(vm.extent());
    for i in 1..=vm.extent() {
        let v = Vertex::from_shape_unchecked(vm.find_key(i).clone());
        let p = bt::pnt(&v).transformed(trsf);
        let tol = bt::tolerance_vertex(&v) * ascale;
        new_verts.push(b.make_vertex(&p, tol));
    }

    // 2. Transform every unique edge (baking its accumulated location into the 3D curve).
    let mut em = IndexedMapOfShape::new();
    top_exp::map_shapes(shape, ShapeEnum::Edge, &mut em);
    let mut new_edges: Vec<Edge> = Vec::with_capacity(em.extent());
    for i in 1..=em.extent() {
        let e = Edge::from_shape_unchecked(em.find_key(i).clone());
        let tol = bt::tolerance_edge(&e) * ascale;
        let degen = bt::degenerated(&e);
        let new_e = if degen {
            let ne = b.make_edge_empty();
            let _ = b.degenerated(&ne, true);
            let _ = b.update_edge_tol(&ne, tol);
            ne
        } else {
            let (c_opt, f0, l0) = bt::curve_transformed(&e)
                .map_err(|err| format!("edge curve_transformed: {err:?}"))?;
            match c_opt {
                Some(c) => {
                    let c_tr = Arc::new(
                        c.transformed(trsf)
                            .map_err(|err| format!("curve transform: {err:?}"))?,
                    );
                    let nf = c.transformed_parameter(f0, trsf);
                    let nl = c.transformed_parameter(l0, trsf);
                    let ne = b.make_edge(Some(c_tr), tol);
                    let _ = b.range(&ne, nf, nl, true);
                    ne
                }
                None => {
                    let ne = b.make_edge_empty();
                    let _ = b.update_edge_tol(&ne, tol);
                    ne
                }
            }
        };
        let _ = b.same_parameter(&new_e, bt::same_parameter(&e));
        let _ = b.same_range(&new_e, bt::same_range(&e));

        // Attach transformed child vertices preserving their orientations in the forward edge.
        let ef = e.oriented(Orientation::Forward);
        let mut vit = occt_topo::topods::Iterator::of(ef.as_shape());
        while vit.more() {
            let cv = vit.value();
            let vidx = vm.find_index(cv);
            if vidx > 0 {
                let nv = new_verts[vidx - 1].oriented(cv.orientation());
                let _ = b.add(new_e.as_shape(), nv.as_shape());
            }
            vit.next();
        }
        new_edges.push(new_e);
    }

    // 3. Transform every unique face (surface + wires + pcurves on non-planar surfaces).
    let mut fm = IndexedMapOfShape::new();
    top_exp::map_shapes(shape, ShapeEnum::Face, &mut fm);
    let mut new_faces: Vec<Face> = Vec::with_capacity(fm.extent());
    for i in 1..=fm.extent() {
        let f = Face::from_shape_unchecked(fm.find_key(i).clone());
        let tol = bt::tolerance_face(&f) * ascale;
        let s_opt = bt::surface_transformed(&f)
            .map_err(|err| format!("face surface_transformed: {err:?}"))?;
        let is_plane = matches!(s_opt.as_deref(), Some(Surface::Plane(_)));
        let new_s = match s_opt {
            Some(s) => Some(Arc::new(
                s.transformed(trsf)
                    .map_err(|err| format!("surface transform: {err:?}"))?,
            )),
            None => None,
        };
        let mut nf = b.make_face(new_s, tol);
        let _ = b.natural_restriction(&nf, bt::natural_restriction(&f));

        // Rebuild wires of the forward face.
        let ff = f.oriented(Orientation::Forward);
        let mut wit = occt_topo::topods::Iterator::of(ff.as_shape());
        while wit.more() {
            let w_shape = wit.value();
            if w_shape.shape_type() == ShapeEnum::Wire {
                let nw = b.make_wire();
                let wf = w_shape.oriented(Orientation::Forward);
                let mut eit = occt_topo::topods::Iterator::of(&wf);
                while eit.more() {
                    let e_shape = eit.value();
                    let eidx = em.find_index(e_shape);
                    if eidx > 0 {
                        let old_e = Edge::from_shape_unchecked(e_shape.clone());
                        let ne = &new_edges[eidx - 1];
                        // Copy pcurve(s) for non-planar faces (for mirror, scale == 1 so UV is unchanged!).
                        // Use `ff` (Forward) so seam pcurves `(pc1, pc2)` match `nf` (which is Forward)
                        // even when `fm.find_key(i)` recorded `f` with `Orientation::Reversed`.
                        if !is_plane {
                            if bt::is_closed_on_face(&old_e, &ff) {
                                let (pc1, pf, pl, _) =
                                    bt::curve_on_surface(&old_e.oriented(Orientation::Forward), &ff);
                                let (pc2, _, _, _) =
                                    bt::curve_on_surface(&old_e.oriented(Orientation::Reversed), &ff);
                                if pc1.is_some() && pc2.is_some() {
                                    let _ = b.update_edge_pcurves_face(ne, pc1, pc2, &nf, tol);
                                    let _ = b.range_face(ne, &nf, pf, pl);
                                }
                            } else {
                                let (pc, pf, pl, _) = bt::curve_on_surface(&old_e, &ff);
                                if pc.is_some() {
                                    let _ = b.update_edge_pcurve_face(ne, pc, &nf, tol);
                                    let _ = b.range_face(ne, &nf, pf, pl);
                                }
                            }
                        }
                        let _ = b.add(nw.as_shape(), ne.oriented(e_shape.orientation()).as_shape());
                    }
                    eit.next();
                }
                nw.as_shape().set_closed(w_shape.closed());
                let _ = b.add(nf.as_shape(), nw.oriented(w_shape.orientation()).as_shape());
            }
            wit.next();
        }
        if rev_face {
            nf = nf.reversed();
        }
        new_faces.push(nf);
    }

    // 4. Rebuild containers recursively (Solid / Shell / Compound / Face).
    fn rebuild_container(
        s: &Shape,
        fm: &IndexedMapOfShape,
        new_faces: &[Face],
    ) -> Result<Shape, String> {
        let b = Builder;
        match s.shape_type() {
            ShapeEnum::Face => {
                let fidx = fm.find_index(s);
                if fidx == 0 {
                    return Err("missing face during transform rebuild".to_string());
                }
                let mut nf = new_faces[fidx - 1].as_shape().clone();
                if s.orientation() == Orientation::Reversed {
                    nf.reverse();
                }
                Ok(nf)
            }
            ShapeEnum::Shell => {
                let ns = b.make_shell();
                let sf = s.oriented(Orientation::Forward);
                let mut it = occt_topo::topods::Iterator::of(&sf);
                while it.more() {
                    let child = rebuild_container(it.value(), fm, new_faces)?;
                    let _ = b.add(ns.as_shape(), &child);
                    it.next();
                }
                ns.as_shape().set_closed(s.closed());
                Ok(ns.as_shape().oriented(s.orientation()))
            }
            ShapeEnum::Solid => {
                let ns = b.make_solid();
                let sf = s.oriented(Orientation::Forward);
                let mut it = occt_topo::topods::Iterator::of(&sf);
                while it.more() {
                    let child = rebuild_container(it.value(), fm, new_faces)?;
                    let _ = b.add(ns.as_shape(), &child);
                    it.next();
                }
                Ok(ns.as_shape().oriented(s.orientation()))
            }
            ShapeEnum::Compound => {
                let nc = b.make_compound();
                let cf = s.oriented(Orientation::Forward);
                let mut it = occt_topo::topods::Iterator::of(&cf);
                while it.more() {
                    let child = rebuild_container(it.value(), fm, new_faces)?;
                    let _ = b.add(nc.as_shape(), &child);
                    it.next();
                }
                Ok(nc.as_shape().oriented(s.orientation()))
            }
            other => Err(format!("unsupported shape type in transform rebuild: {other:?}")),
        }
    }

    rebuild_container(shape, &fm, &new_faces)
}

fn eval_transform(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let dx = param_expr(params, "dx", vars).unwrap_or(0.0);
    let dy = param_expr(params, "dy", vars).unwrap_or(0.0);
    let dz = param_expr(params, "dz", vars).unwrap_or(0.0);
    let rx = param_angle_rad(params, "rx", vars, &state.angle_vars).unwrap_or(0.0);
    let ry = param_angle_rad(params, "ry", vars, &state.angle_vars).unwrap_or(0.0);
    let rz = param_angle_rad(params, "rz", vars, &state.angle_vars).unwrap_or(0.0);
    let scale = param_expr(params, "scale", vars).unwrap_or(1.0);
    let copy = param_bool(params, "copy", false);

    let mut body_refs = Vec::new();
    for key in ["bodies", "targets", "entities", "parts"] {
        let refs = param_refs(params, key);
        if !refs.is_empty() {
            body_refs = refs;
            break;
        }
    }
    let mut body_ids: Vec<String> = if body_refs.is_empty() {
        state.body_order.clone()
    } else {
        let mut resolved = Vec::new();
        for r in &body_refs {
            for bid in state.resolve_body_ids(r) {
                if !resolved.contains(&bid) {
                    resolved.push(bid);
                }
            }
        }
        resolved
    };
    body_ids.retain(|id| state.bodies.contains_key(id));
    if body_ids.is_empty() {
        if !body_refs.is_empty() && body_refs.iter().any(|r| state.ref_references_skipped(r)) {
            return FeatureOutcome::Skipped(
                "transform target depends on skipped feature".to_string(),
            );
        }
        if body_refs.is_empty() && state.bodies.is_empty() && !state.skipped_features.is_empty() {
            return FeatureOutcome::Skipped(
                "transform has no target bodies (earlier feature skipped)".to_string(),
            );
        }
        return FeatureOutcome::Err("transform has no target bodies".to_string());
    }

    // Compose: scale -> rx -> ry -> rz -> translate (matches gc-features::regen).
    let mut trsf = Trsf::new();
    if (scale - 1.0).abs() > 1e-12 {
        let mut ts = Trsf::new();
        if let Err(e) = ts.set_scale(&Pnt::new(0.0, 0.0, 0.0), scale) {
            return FeatureOutcome::Err(format!("transform scale: {e:?}"));
        }
        trsf.pre_multiply(&ts);
    }
    for (ang, ax) in [
        (rx, Dir::new(1.0, 0.0, 0.0).unwrap()),
        (ry, Dir::new(0.0, 1.0, 0.0).unwrap()),
        (rz, Dir::new(0.0, 0.0, 1.0).unwrap()),
    ] {
        if ang.abs() > 1e-12 {
            let r = Trsf::rotation(&Ax1::new(Pnt::new(0.0, 0.0, 0.0), ax), ang);
            trsf.pre_multiply(&r);
        }
    }
    if dx.abs() > 1e-12 || dy.abs() > 1e-12 || dz.abs() > 1e-12 {
        let t = Trsf::translation(&Vec3::new(dx, dy, dz));
        trsf.pre_multiply(&t);
    }

    // Snapshot global body indices before mutating `state.bodies` so `copy: true` matches
    // `gc-features/src/regen.rs` (`format!("{fid}.{bi}")` where `bi == self.body_index(id)`).
    let targets_with_idx: Vec<(usize, String)> = body_ids
        .into_iter()
        .enumerate()
        .map(|(k, bid)| {
            let bi = state.body_index(&bid).unwrap_or(k);
            (bi, bid)
        })
        .collect();

    for (k, (bi, bid)) in targets_with_idx.into_iter().enumerate() {
        let orig = state.bodies[&bid].clone();
        let moved = match apply_trsf_to_shape(&orig, &trsf) {
            Ok(s) => s,
            Err(e) => return FeatureOutcome::Err(e),
        };
        let old_names = state
            .body_face_names
            .get(&bid)
            .cloned()
            .unwrap_or_default();
        if copy {
            let new_names: Vec<String> = old_names
                .into_iter()
                .map(|n| format!("{fid}.{n}"))
                .collect();
            let created = state.push_new_body(&format!("{fid}.{bi}"), fid, moved, new_names);
            if let Some(first_created) = created.first() {
                state
                    .body_aliases
                    .entry(format!("{fid}.{k}.{bid}"))
                    .or_insert_with(|| first_created.clone());
            }
        } else {
            state.set_body(bid, moved, old_names);
        }
    }
    FeatureOutcome::Ok
}

// ---------------------------------------------------------------- patterns & mirror

fn parse_skip_set(text: &str) -> HashSet<String> {
    let mut out = HashSet::new();
    let norm = text.replace(['x', 'X', '*'], "×");
    for tok in norm.split(|c: char| c == ',' || c == ';' || c.is_whitespace()) {
        let t = tok.trim();
        if t.is_empty() {
            continue;
        }
        if let Some((a, b)) = t.split_once('-') {
            if let (Ok(ia), Ok(ib)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                for k in ia..=ib {
                    out.insert(k.to_string());
                }
                continue;
            }
        }
        out.insert(t.to_string());
    }
    out
}

fn eval_pattern(
    fid: &str,
    fkind: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let skip_str = param_choice(params, "skip", "");
    let skip_set = parse_skip_set(skip_str);
    let mut transforms: Vec<(Trsf, String)> = Vec::new();

    match fkind {
        "linear_pattern" => {
            let d1_ref = match param_refs(params, "direction").first().copied() {
                Some(r) => r,
                None => return FeatureOutcome::Err("linear_pattern missing direction".to_string()),
            };
            let (_, mut d1) = match state.resolve_axis(d1_ref) {
                Ok(a) => a,
                Err(e) => {
                    if state.ref_references_skipped(d1_ref) {
                        return FeatureOutcome::Skipped(format!(
                            "linear_pattern direction depends on skipped feature ({e})"
                        ));
                    }
                    return FeatureOutcome::Err(e);
                }
            };
            if param_bool(params, "opposite", false) {
                d1 = scale3(d1, -1.0);
            }
            let n1 = param_expr(params, "count", vars)
                .map(|v| v.round().max(1.0) as usize)
                .unwrap_or(3);
            let extent = param_choice(params, "distance_type", "spacing") == "extent";
            let s1 = if extent {
                let tot = param_expr(params, "extent", vars).unwrap_or(40.0);
                if n1 > 1 { tot / (n1 - 1) as f64 } else { 0.0 }
            } else {
                param_expr(params, "spacing", vars).unwrap_or(20.0)
            };

            let d2_refs = param_refs(params, "direction2");
            let grid = !d2_refs.is_empty();
            let (d2, n2, s2) = if grid {
                let (_, mut dir2) = match state.resolve_axis(d2_refs[0]) {
                    Ok(a) => a,
                    Err(e) => {
                        if state.ref_references_skipped(d2_refs[0]) {
                            return FeatureOutcome::Skipped(format!(
                                "linear_pattern direction2 depends on skipped feature ({e})"
                            ));
                        }
                        return FeatureOutcome::Err(e);
                    }
                };
                if param_bool(params, "opposite2", false) {
                    dir2 = scale3(dir2, -1.0);
                }
                let cnt2 = param_expr(params, "count2", vars)
                    .map(|v| v.round().max(1.0) as usize)
                    .unwrap_or(1);
                let sp2 = if extent {
                    let tot = param_expr(params, "extent2", vars).unwrap_or(40.0);
                    if cnt2 > 1 { tot / (cnt2 - 1) as f64 } else { 0.0 }
                } else {
                    param_expr(params, "spacing2", vars).unwrap_or(20.0)
                };
                (dir2, cnt2, sp2)
            } else {
                ([0.0; 3], 1, 0.0)
            };

            for j in 0..n2 {
                for i in 0..n1 {
                    if i == 0 && j == 0 {
                        continue;
                    }
                    let label = if grid {
                        format!("{}×{}", i + 1, j + 1)
                    } else {
                        (i + 1).to_string()
                    };
                    if skip_set.contains(&label) {
                        continue;
                    }
                    let v = add3(scale3(d1, s1 * i as f64), scale3(d2, s2 * j as f64));
                    transforms.push((Trsf::translation(&Vec3::new(v[0], v[1], v[2])), label));
                }
            }
        }
        "circular_pattern" => {
            let ax_ref = match param_refs(params, "axis").first().copied() {
                Some(r) => r,
                None => return FeatureOutcome::Err("circular_pattern missing axis".to_string()),
            };
            let (origin, mut axis) = match state.resolve_axis(ax_ref) {
                Ok(a) => a,
                Err(e) => {
                    if state.ref_references_skipped(ax_ref) {
                        return FeatureOutcome::Skipped(format!(
                            "circular_pattern axis depends on skipped feature ({e})"
                        ));
                    }
                    return FeatureOutcome::Err(e);
                }
            };
            if param_bool(params, "opposite", false) {
                axis = scale3(axis, -1.0);
            }
            let n = param_expr(params, "count", vars)
                .map(|v| v.round().max(1.0) as usize)
                .unwrap_or(6);
            let equal_spacing = param_bool(params, "equal_spacing", true);
            let step_deg = if equal_spacing {
                let total = param_angle_deg(params, "angle", vars, &state.angle_vars).unwrap_or(360.0);
                if (total.abs() - 360.0).abs() < 1e-6 || n < 2 {
                    total / n as f64
                } else {
                    total / (n - 1) as f64
                }
            } else {
                param_angle_deg(params, "step", vars, &state.angle_vars).unwrap_or(60.0)
            };
            let Ok(ax_dir) = Dir::new(axis[0], axis[1], axis[2]) else {
                return FeatureOutcome::Err("circular_pattern invalid axis direction".to_string());
            };
            let ax1 = Ax1::new(Pnt::new(origin[0], origin[1], origin[2]), ax_dir);
            for i in 1..n {
                let label = (i + 1).to_string();
                if skip_set.contains(&label) {
                    continue;
                }
                let ang = (step_deg * i as f64).to_radians();
                transforms.push((Trsf::rotation(&ax1, ang), label));
            }
        }
        "mirror" => {
            let pl_ref = match param_refs(params, "plane").first().copied() {
                Some(r) => r,
                None => return FeatureOutcome::Err("mirror missing plane".to_string()),
            };
            let frame = match state.resolve_plane_frame(pl_ref) {
                Ok(f) => f,
                Err(e) => {
                    if state.ref_references_skipped(pl_ref) {
                        return FeatureOutcome::Skipped(format!(
                            "mirror plane depends on skipped feature ({e})"
                        ));
                    }
                    return FeatureOutcome::Err(e);
                }
            };
            let ax2 = match frame.ax2_at([0.0, 0.0]) {
                Ok(a) => a,
                Err(e) => return FeatureOutcome::Err(e),
            };
            transforms.push((Trsf::mirror_ax2(&ax2), "copy".to_string()));
        }
        _ => return FeatureOutcome::Skipped(format!("unsupported pattern `{fkind}`")),
    }

    let mut target_refs = param_refs(params, "targets");
    if target_refs.is_empty() {
        target_refs = param_refs(params, "bodies");
    }
    let mut part_ids: Vec<String> = Vec::new();
    let mut cut_tools: Vec<Shape> = Vec::new();
    let mut add_tools: Vec<Shape> = Vec::new();
    let mut saw_skipped_target = false;

    if target_refs.is_empty() {
        // Fallback to first body if targets omitted.
        if let Some(first) = state.body_order.first().cloned() {
            part_ids.push(first);
        } else if !state.skipped_features.is_empty() {
            return FeatureOutcome::Skipped(format!(
                "{fkind}: no target bodies (earlier feature skipped)"
            ));
        }
    } else {
        for r in &target_refs {
            if let Some(bid) = r.strip_prefix("body:") {
                let resolved = state.resolve_body_ids(r);
                if !resolved.is_empty() {
                    part_ids.extend(resolved);
                } else if state.ref_references_skipped(r) {
                    saw_skipped_target = true;
                } else {
                    return FeatureOutcome::Err(format!("{fkind}: unknown body `{bid}`"));
                }
            } else if let Some(tfid) = r.strip_prefix("feature:") {
                let mut found = false;
                if let Some(cuts) = state.feature_cuts.get(tfid) {
                    cut_tools.extend(cuts.iter().cloned());
                    found = true;
                }
                if let Some(adds) = state.feature_adds.get(tfid) {
                    add_tools.extend(adds.iter().cloned());
                    found = true;
                }
                let made = state.resolve_body_ids(r);
                if !made.is_empty() {
                    part_ids.extend(made);
                    found = true;
                }
                if !found {
                    if state.ref_references_skipped(r) {
                        saw_skipped_target = true;
                    } else {
                        return FeatureOutcome::Err(format!("{fkind}: unknown feature `{tfid}`"));
                    }
                }
            } else {
                let resolved = state.resolve_body_ids(r);
                if !resolved.is_empty() {
                    part_ids.extend(resolved);
                } else if state.ref_references_skipped(r) {
                    saw_skipped_target = true;
                } else {
                    return FeatureOutcome::Err(format!("{fkind}: unsupported target ref `{r}`"));
                }
            }
        }
    }

    if part_ids.is_empty() && cut_tools.is_empty() && add_tools.is_empty() && saw_skipped_target {
        return FeatureOutcome::Skipped(format!(
            "{fkind}: target depends on skipped feature"
        ));
    }

    // Sort by `body_order` and dedup (matches `gc-features/src/regen/pattern.rs`: `parts.sort_unstable(); parts.dedup()`).
    part_ids.sort_by_key(|id| state.body_index(id).unwrap_or(usize::MAX));
    let mut seen_parts = HashSet::new();
    part_ids.retain(|id| seen_parts.insert(id.clone()));

    let merge_bodies =
        param_bool(params, "merge", false) || param_choice(params, "operation", "") == "add";

    // 1. Copy / mirror body targets (batched `Fuse::batch` when `merge_bodies` is true).
    let part_snapshots: Vec<(String, Shape, Vec<String>)> = part_ids
        .iter()
        .filter_map(|id| {
            let s = state.bodies.get(id)?.clone();
            let fnames = state.body_face_names.get(id).cloned().unwrap_or_default();
            Some((id.clone(), s, fnames))
        })
        .collect();

    if merge_bodies {
        for (orig_id, shape, fnames) in &part_snapshots {
            let mut copies: Vec<(Shape, Vec<String>)> = Vec::with_capacity(transforms.len() + 1);
            let cur_shape = state.bodies.get(orig_id).cloned().unwrap_or_else(|| shape.clone());
            let cur_names = state
                .body_face_names
                .get(orig_id)
                .cloned()
                .unwrap_or_else(|| fnames.clone());
            copies.push((cur_shape, cur_names));
            for (k, (trsf, _)) in transforms.iter().enumerate() {
                let moved = match apply_trsf_to_shape(shape, trsf) {
                    Ok(s) => s,
                    Err(e) => return FeatureOutcome::Err(e),
                };
                let new_names: Vec<String> = fnames
                    .iter()
                    .map(|n| format!("{fid}.{k}.{n}"))
                    .collect();
                state
                    .feature_adds
                    .entry(fid.to_string())
                    .or_default()
                    .push(moved.clone());
                copies.push((moved, new_names));
            }
            if copies.len() > 1 {
                let (res_shape, res_names) =
                    match fuse_named_shapes(fid, copies, "BOP Fuse (pattern merge)") {
                        Ok(x) => x,
                        Err(e) => return FeatureOutcome::Err(e),
                    };
                state.set_body(orig_id.clone(), res_shape, res_names);
            }
        }
    } else {
        for (k, (trsf, _)) in transforms.iter().enumerate() {
            for (part_idx, (orig_id, shape, fnames)) in part_snapshots.iter().enumerate() {
                let moved = match apply_trsf_to_shape(shape, trsf) {
                    Ok(s) => s,
                    Err(e) => return FeatureOutcome::Err(e),
                };
                let new_names: Vec<String> = fnames
                    .iter()
                    .map(|n| format!("{fid}.{k}.{n}"))
                    .collect();
                // Exact `gc-features/src/regen/pattern.rs` body ID: `{fid}.{k}.{orig_id}`.
                let created =
                    state.push_new_body(&format!("{fid}.{k}.{orig_id}"), fid, moved, new_names);
                if let Some(first_created) = created.first() {
                    // Backward-compatible aliases (never shadow a real body in `state.bodies`).
                    if fkind == "mirror" {
                        state
                            .body_aliases
                            .entry(format!("{fid}.m{part_idx}"))
                            .or_insert_with(|| first_created.clone());
                        state
                            .body_aliases
                            .entry(format!("{orig_id}.{fid}.m{part_idx}"))
                            .or_insert_with(|| first_created.clone());
                    } else {
                        let inst = k + 1;
                        if part_snapshots.len() == 1 {
                            state
                                .body_aliases
                                .entry(format!("{fid}.p{inst}"))
                                .or_insert_with(|| first_created.clone());
                        } else {
                            state
                                .body_aliases
                                .entry(format!("{fid}.p{inst}.{part_idx}"))
                                .or_insert_with(|| first_created.clone());
                            if part_idx == 0 {
                                state
                                    .body_aliases
                                    .entry(format!("{fid}.p{inst}"))
                                    .or_insert_with(|| first_created.clone());
                            }
                        }
                    }
                }
            }
        }
    }

    // 2. Repeat feature adds (batched `Fuse::batch`) & cuts (batched `Cut::new_multi`).
    if !add_tools.is_empty() && !transforms.is_empty() {
        let mut moved_adds: Vec<(Shape, Vec<String>, Option<[f64; 6]>)> = Vec::new();
        for (k, (trsf, _)) in transforms.iter().enumerate() {
            for (ti, tshape) in add_tools.iter().enumerate() {
                let moved = match apply_trsf_to_shape(tshape, trsf) {
                    Ok(s) => s,
                    Err(e) => return FeatureOutcome::Err(e),
                };
                let nf = face_count(&moved);
                let tnames: Vec<String> = (0..nf)
                    .map(|i| format!("{fid}.{k}.{ti}.add{i}"))
                    .collect();
                let tb = shape_bbox(&moved);
                state
                    .feature_adds
                    .entry(fid.to_string())
                    .or_default()
                    .push(moved.clone());
                moved_adds.push((moved, tnames, tb));
            }
        }
        let mut target_ids: Vec<String> = state
            .body_order
            .iter()
            .filter(|k| {
                state.bodies.get(*k).is_some_and(|s| {
                    let sb = shape_bbox(s);
                    moved_adds
                        .iter()
                        .any(|(_, _, tb)| bboxes_overlap_tol(sb, *tb, 1e-4))
                })
            })
            .cloned()
            .collect();
        if target_ids.is_empty() && state.body_order.len() == 1 {
            target_ids.push(state.body_order[0].clone());
        }
        if target_ids.is_empty() {
            let items: Vec<(Shape, Vec<String>)> = moved_adds
                .into_iter()
                .map(|(s, nms, _)| (s, nms))
                .collect();
            let (res_shape, res_names) =
                match fuse_named_shapes(fid, items, "BOP Fuse (pattern add)") {
                    Ok(x) => x,
                    Err(e) => return FeatureOutcome::Err(e),
                };
            state.push_new_body(fid, fid, res_shape, res_names);
        } else {
            let first_id = target_ids[0].clone();
            let mut items: Vec<(Shape, Vec<String>)> =
                Vec::with_capacity(target_ids.len() + moved_adds.len());
            for tid in &target_ids {
                let s = state.bodies[tid].clone();
                let nms = state.body_face_names.get(tid).cloned().unwrap_or_default();
                items.push((s, nms));
            }
            for (s, nms, _) in moved_adds {
                items.push((s, nms));
            }
            let (res_shape, res_names) =
                match fuse_named_shapes(fid, items, "BOP Fuse (pattern add)") {
                    Ok(x) => x,
                    Err(e) => return FeatureOutcome::Err(e),
                };
            for other_id in &target_ids[1..] {
                state
                    .body_aliases
                    .insert(other_id.clone(), first_id.clone());
                state.remove_body(other_id);
            }
            state.set_body(first_id, res_shape, res_names);
        }
    }

    if !cut_tools.is_empty() && !transforms.is_empty() {
        let mut moved_cuts: Vec<(Shape, Vec<String>, Option<[f64; 6]>)> = Vec::new();
        for (k, (trsf, _)) in transforms.iter().enumerate() {
            for (ti, tshape) in cut_tools.iter().enumerate() {
                let moved = match apply_trsf_to_shape(tshape, trsf) {
                    Ok(s) => s,
                    Err(e) => return FeatureOutcome::Err(e),
                };
                // Skip instances that miss all bodies (matches GraphiCAD pattern behavior).
                let tb = shape_bbox(&moved);
                let hits = state
                    .bodies
                    .values()
                    .any(|s| bboxes_overlap_tol(shape_bbox(s), tb, 1e-4));
                if !hits {
                    continue;
                }
                let nf = face_count(&moved);
                let tnames: Vec<String> = (0..nf)
                    .map(|i| format!("{fid}.{k}.{ti}.cut{i}"))
                    .collect();
                state
                    .feature_cuts
                    .entry(fid.to_string())
                    .or_default()
                    .push(moved.clone());
                moved_cuts.push((moved, tnames, tb));
            }
        }
        if !moved_cuts.is_empty() {
            let body_ids: Vec<String> = state.bodies.keys().cloned().collect();
            for tid in body_ids {
                let existing = state.bodies[&tid].clone();
                let body_bb = shape_bbox(&existing);
                let body_cuts: Vec<(Shape, Vec<String>)> = moved_cuts
                    .iter()
                    .filter(|(_, _, tb)| bboxes_overlap_tol(body_bb, *tb, 1e-4))
                    .map(|(s, nms, _)| (s.clone(), nms.clone()))
                    .collect();
                if body_cuts.is_empty() {
                    continue;
                }
                let existing_names = state.body_face_names.get(&tid).cloned().unwrap_or_default();
                let (res_shape, res_names) = match cut_named_tools(
                    fid,
                    (existing, existing_names),
                    body_cuts,
                    "BOP Cut (pattern cut)",
                ) {
                    Ok(x) => x,
                    Err(e) => return FeatureOutcome::Err(e),
                };
                if face_count(&res_shape) == 0 {
                    state.remove_body(&tid);
                } else {
                    state.set_body(tid, res_shape, res_names);
                }
            }
        }
    }

    FeatureOutcome::Ok
}

// ---------------------------------------------------------------- loft

fn eval_loft(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let prof_refs = param_refs(params, "profiles");
    if prof_refs.len() < 2 {
        return FeatureOutcome::Err("loft requires at least 2 profile refs".to_string());
    }
    let solid = param_bool(params, "solid", true);
    let ruled = param_bool(params, "ruled", false);
    let op = param_choice(params, "operation", "new");
    let mut scope_ids: Vec<String> = Vec::new();
    for r in param_refs(params, "merge_scope") {
        for id in state.resolve_body_ids(r) {
            if !scope_ids.contains(&id) {
                scope_ids.push(id);
            }
        }
    }

    let profiles = match resolve_profiles(&prof_refs, state, &|f| f) {
        Ok(p) => p,
        Err(e) => return FeatureOutcome::Err(e),
    };
    if profiles.len() < 2 {
        return FeatureOutcome::Err("loft resolved fewer than 2 profiles".to_string());
    }

    let guide_refs = param_refs(params, "guides");
    if !guide_refs.is_empty() {
        return loft_on_guides(fid, &profiles, &guide_refs, op, &scope_ids, state);
    }
    let mut ts = ThruSections::new(solid, ruled, 1e-6);
    for prof in &profiles {
        let wire: Wire = match occt_brepbuilder::tools::outer_wire(&prof.face) {
            Ok(w) => w,
            Err(_) => {
                let mut wm = IndexedMapOfShape::new();
                top_exp::map_shapes(prof.face.as_shape(), ShapeEnum::Wire, &mut wm);
                if wm.extent() == 0 {
                    return FeatureOutcome::Err("loft profile face has no wire".to_string());
                }
                Wire::from_shape_unchecked(wm.find_key(1).clone())
            }
        };
        ts.add_wire(&wire);
    }

    if let Err(e) = ts.build() {
        return FeatureOutcome::Err(format!("ThruSections build: {e}"));
    }
    if !ts.is_done() {
        return FeatureOutcome::Err(format!(
            "ThruSections not done (status: {:?})",
            ts.get_status()
        ));
    }

    let shape = ts.shape().clone();
    let faces = shape_faces_ordered(&shape);
    let first_s = ts.first_shape().clone();
    let last_s = ts.last_shape().clone();
    let mut names: Vec<String> = Vec::with_capacity(faces.len());
    for (i, f) in faces.iter().enumerate() {
        if !first_s.is_null() && f.as_shape().is_same(&first_s) {
            names.push(format!("{fid}.start"));
        } else if !last_s.is_null() && f.as_shape().is_same(&last_s) {
            names.push(format!("{fid}.end"));
        } else {
            names.push(format!("{fid}.loft.{i}"));
        }
    }

    apply_body_op(fid, op, shape, names, &scope_ids, state)
}

/// Loft along guide curves (`occt_brepfill::api::LoftWithGuides`): the sections' outer wires in
/// order, each guide one curve (or a chain of sketch curves) through a vertex of every section.
/// Names: `start`, `end`, and `loft.<i>` for the side faces in order.
fn loft_on_guides(
    fid: &str,
    profiles: &[ResolvedProfile],
    guide_refs: &[&str],
    op: &str,
    scope_ids: &[String],
    state: &mut EvalState,
) -> FeatureOutcome {
    let mut loft = occt_brepfill::api::LoftWithGuides::new(true);
    for prof in profiles {
        match occt_brepbuilder::tools::outer_wire(&prof.face) {
            Ok(w) => loft.add_wire(&w),
            Err(e) => return FeatureOutcome::Err(format!("loft section: {e}")),
        }
    }
    for r in guide_refs {
        let edges = match resolve_path_edges(&[*r], state) {
            Ok(e) if !e.is_empty() => e,
            Ok(_) => return FeatureOutcome::Err(format!("guide `{r}` has no curve")),
            Err(e) => return FeatureOutcome::Err(format!("guide `{r}`: {e}")),
        };
        if edges.len() == 1 {
            loft.add_guide(edges[0].as_shape());
        } else {
            match build_path_wire(&edges) {
                Ok(w) => loft.add_guide(w.as_shape()),
                Err(e) => return FeatureOutcome::Err(format!("guide `{r}`: {e}")),
            }
        }
    }
    if let Err(e) = loft.build() {
        return FeatureOutcome::Err(format!("loft along guides: {e}"));
    }
    let (shape, first, last) = match (loft.shape(), loft.first_face(), loft.last_face()) {
        (Ok(s), Ok(f), Ok(l)) => (s.clone(), f.cloned(), l.cloned()),
        _ => return FeatureOutcome::Err("loft along guides: no result".to_string()),
    };
    let shape = ensure_positive_solid(shape);
    let faces = shape_faces_ordered(&shape);
    let mut side = 0;
    let names: Vec<String> = faces
        .iter()
        .map(|f| {
            if first
                .as_ref()
                .is_some_and(|x| x.as_shape().is_same(f.as_shape()))
            {
                format!("{fid}.start")
            } else if last
                .as_ref()
                .is_some_and(|x| x.as_shape().is_same(f.as_shape()))
            {
                format!("{fid}.end")
            } else {
                side += 1;
                format!("{fid}.loft.{}", side - 1)
            }
        })
        .collect();
    apply_body_op(fid, op, shape, names, scope_ids, state)
}

/// Bodies named in `merge_scope`.
fn merge_scope_ids(params: &serde_json::Map<String, Value>, state: &EvalState) -> Vec<String> {
    let mut ids: Vec<String> = Vec::new();
    for r in param_refs(params, "merge_scope") {
        for id in state.resolve_body_ids(r) {
            if !ids.contains(&id) {
                ids.push(id);
            }
        }
    }
    ids
}

/// Ellipsoid: semi-axes `a`, `b`, `c` along the plane's x, y and normal, centred on the plane's
/// origin or the `center` point (`occt_prim::MakeEllipsoid`, the same exact rational surface
/// OCCT's general transform of a sphere gives).
fn eval_ellipsoid(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let mut axes = [0.0; 3];
    for (k, key) in ["a", "b", "c"].iter().enumerate() {
        axes[k] = match param_expr(params, key, vars) {
            Ok(v) if v > 0.0 => v,
            Ok(v) => {
                return FeatureOutcome::Err(format!(
                    "the semi-axes must all be longer than 0 (got {key} = {v})"
                ))
            }
            Err(e) => return FeatureOutcome::Err(format!("ellipsoid {key}: {e}")),
        };
    }
    let plane = param_refs(params, "plane")
        .first()
        .copied()
        .unwrap_or("plane:top");
    let fr = match state.resolve_plane_frame(plane) {
        Ok(f) => f,
        Err(e) => return FeatureOutcome::Err(e),
    };
    let o = match param_refs(params, "center").first() {
        Some(r) => match state.resolve_point(r) {
            Ok(p) => p,
            Err(e) => return FeatureOutcome::Err(e),
        },
        None => fr.origin,
    };
    let dir =
        |v: [f64; 3]| Dir::new(v[0], v[1], v[2]).map_err(|e| format!("ellipsoid frame: {e:?}"));
    let shape = (|| -> Result<Shape, String> {
        let ax2 = occt_gp::Ax2::new(Pnt::new(o[0], o[1], o[2]), dir(fr.n)?, dir(fr.x)?)
            .map_err(|e| format!("ellipsoid frame: {e:?}"))?;
        occt_prim::MakeEllipsoid::from_axes(ax2, axes[0], axes[1], axes[2])
            .and_then(|m| m.shape())
            .map_err(|e| format!("ellipsoid: {e}"))
    })();
    let shape = match shape {
        Ok(s) => s,
        Err(e) => return FeatureOutcome::Err(e),
    };
    let names = (0..face_count(&shape))
        .map(|i| format!("{fid}.ellipsoid.{i}"))
        .collect();
    let op = param_choice(params, "operation", "new");
    let scope = merge_scope_ids(params, state);
    apply_body_op(fid, op, shape, names, &scope, state)
}

/// Transition loft: the developable solid between two planar convex sections, every point of one
/// joined to the points of the other sharing a supporting plane with it
/// (`occt_brepfill::transition_loft::DevelopableLoft`; OCCT has no such operation).
fn eval_transition_loft(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let prof_refs = param_refs(params, "profiles");
    if prof_refs.len() != 2 {
        return FeatureOutcome::Err("transition loft: pick two sections".to_string());
    }
    let profiles = match resolve_profiles(&prof_refs, state, &|f| f) {
        Ok(p) => p,
        Err(e) => return FeatureOutcome::Err(e),
    };
    if profiles.len() != 2 {
        return FeatureOutcome::Err(format!(
            "transition loft: the sections make {} profiles, not 2",
            profiles.len()
        ));
    }
    let mut loft = occt_brepfill::transition_loft::DevelopableLoft::new(true);
    for prof in &profiles {
        match occt_brepbuilder::tools::outer_wire(&prof.face) {
            Ok(w) => loft.add_wire(&w),
            Err(e) => return FeatureOutcome::Err(format!("transition loft section: {e}")),
        }
    }
    if let Err(e) = loft.build() {
        return FeatureOutcome::Err(format!("transition loft: {e}"));
    }
    let shape = loft.shape().clone();
    let (first, last) = (loft.first_shape().clone(), loft.last_shape().clone());
    let names = shape_faces_ordered(&shape)
        .iter()
        .enumerate()
        .map(|(i, f)| {
            if !first.is_null() && f.as_shape().is_same(&first) {
                format!("{fid}.start")
            } else if !last.is_null() && f.as_shape().is_same(&last) {
                format!("{fid}.end")
            } else {
                format!("{fid}.loft.{i}")
            }
        })
        .collect();
    let op = param_choice(params, "operation", "new");
    let scope = merge_scope_ids(params, state);
    apply_body_op(fid, op, ensure_positive_solid(shape), names, &scope, state)
}

/// Minkowski sum: `body` grown by `with` (every point of one moved by every point of the
/// other, so a ball centred on the origin rounds the part off by its radius), in place of
/// `body` (`occt_offset::minkowski_sum`, exact for convex solids of planes, cylinders and
/// spheres; OCCT has no such operation).
fn eval_minkowski_sum(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let one = |key: &str| -> Result<String, String> {
        let ids: Vec<String> = param_refs(params, key)
            .iter()
            .flat_map(|r| state.resolve_body_ids(r))
            .collect();
        match ids.as_slice() {
            [id] => Ok(id.clone()),
            [] => Err(format!(
                "Minkowski sum: pick the {}",
                if key == "body" {
                    "part"
                } else {
                    "part to grow it by"
                }
            )),
            _ => Err(format!("Minkowski sum: `{key}` names more than one part")),
        }
    };
    let (body, with) = match (one("body"), one("with")) {
        (Ok(a), Ok(b)) => (a, b),
        (Err(e), _) | (_, Err(e)) => return FeatureOutcome::Err(e),
    };
    if body == with {
        return FeatureOutcome::Err("Minkowski sum: pick two different parts".to_string());
    }
    let (a, b) = (state.bodies[&body].clone(), state.bodies[&with].clone());
    let sum = match occt_offset::minkowski_sum(&a, &b) {
        Ok(s) => ensure_positive_solid(s),
        Err(e) => return FeatureOutcome::Err(format!("Minkowski sum: {e}")),
    };
    if face_count(&sum) == 0 || !shape_is_valid_brep(&sum) {
        return FeatureOutcome::Err(
            "Minkowski sum: the kernel's result is not a valid solid".to_string(),
        );
    }
    let names = (0..face_count(&sum))
        .map(|i| format!("{fid}.minkowski.{i}"))
        .collect();
    if !param_bool(params, "keep_with", false) {
        state.remove_body(&with);
    }
    state.set_body(body, sum, names);
    FeatureOutcome::Ok
}

// ---------------------------------------------------------------- sketch3d, composite_curve, sweep, pipe

fn build_arc3_edge(p0: [f64; 3], p1: [f64; 3], p2: [f64; 3]) -> Result<Edge, String> {
    let a = sub3(p0, p1);
    let b = sub3(p2, p1);
    let n = cross3(a, b);
    let nl = len3(n);
    if nl < 1e-8 {
        // Collinear: fall back to straight segment p0 -> p2.
        let me = MakeEdge::from_points(&Pnt::new(p0[0], p0[1], p0[2]), &Pnt::new(p2[0], p2[1], p2[2]))
            .map_err(|e| format!("arc3 collinear line: {e}"))?;
        return Ok(me.edge().map_err(|e| format!("arc3 line edge: {e}"))?.clone());
    }
    let n_unit = scale3(n, 1.0 / nl);
    // Circumcenter in 3D: c = p1 + (|b|^2 (a x b) x a + |a|^2 b x (a x b)) / (2 |a x b|^2)
    let a2 = dot3(a, a);
    let b2 = dot3(b, b);
    let num = add3(scale3(cross3(n, a), b2), scale3(cross3(b, n), a2));
    let center = add3(p1, scale3(num, 0.5 / (nl * nl)));
    let r_vec = sub3(p0, center);
    let r = len3(r_vec);
    if r < 1e-7 {
        return Err("arc3 degenerate radius".to_string());
    }
    let x = scale3(r_vec, 1.0 / r);
    // Choose plane normal so p0 -> p1 -> p2 goes CCW.
    let mut normal = n_unit;
    let y_try = cross3(normal, x);
    let ang_of = |q: [f64; 3], xv: [f64; 3], yv: [f64; 3]| {
        let d = sub3(q, center);
        dot3(d, yv).atan2(dot3(d, xv)).rem_euclid(std::f64::consts::TAU)
    };
    let a1_try = ang_of(p1, x, y_try);
    let a2_try = ang_of(p2, x, y_try);
    if a1_try > a2_try {
        normal = scale3(normal, -1.0);
    }
    let y = cross3(normal, x);
    let end_ang = ang_of(p2, x, y);
    let ax2 = occt_gp::Ax2::new(
        Pnt::new(center[0], center[1], center[2]),
        Dir::new(normal[0], normal[1], normal[2]).map_err(|e| format!("arc3 dir: {e:?}"))?,
        Dir::new(x[0], x[1], x[2]).map_err(|e| format!("arc3 x: {e:?}"))?,
    )
    .map_err(|e| format!("arc3 ax2: {e:?}"))?;
    let circ = Circ::new(ax2, r).map_err(|e| format!("arc3 circ: {e:?}"))?;
    let hc = MakeEdge::circle(&circ);
    let me = MakeEdge::curve_params(&hc, 0.0, end_ang).map_err(|e| format!("arc3 edge: {e}"))?;
    Ok(me.edge().map_err(|e| format!("arc3 edge result: {e}"))?.clone())
}

fn eval_sketch3d(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let Some(geom) = params.get("geometry").and_then(|v| v.get("v")) else {
        return FeatureOutcome::Err(format!("sketch3d `{fid}` missing geometry.v"));
    };
    let mut pts: HashMap<String, [f64; 3]> = HashMap::new();
    if let Some(arr) = geom.get("points").and_then(Value::as_array) {
        for q in arr {
            let Some(id) = q.get("id").and_then(Value::as_str) else { continue };
            let x = q.get("x").and_then(Value::as_f64).unwrap_or(0.0);
            let y = q.get("y").and_then(Value::as_f64).unwrap_or(0.0);
            let z = q.get("z").and_then(Value::as_f64).unwrap_or(0.0);
            pts.insert(id.to_string(), [x, y, z]);
        }
    }
    if let Some(cons) = geom.get("constraints").and_then(Value::as_array) {
        for c in cons {
            let (Some(pid), Some(r)) = (
                c.get("p").and_then(Value::as_str),
                c.get("ref").and_then(Value::as_str),
            ) else {
                continue;
            };
            if !pts.contains_key(pid) {
                continue;
            }
            match c.get("type").and_then(Value::as_str) {
                Some("coincident") => {
                    if let Ok(w) = state.resolve_point(r) {
                        pts.insert(pid.to_string(), w);
                    }
                }
                Some("on_curve") => {
                    if let (Some(t), Some(ename)) =
                        (c.get("t").and_then(Value::as_f64), r.strip_prefix("edge:"))
                    {
                        if let Some((_, edge, _)) = state.find_edge(ename) {
                            if let Ok((Some(cv), f0, l0)) = bt::curve_transformed(&edge) {
                                if let Ok(p) = cv.d0(f0 + (l0 - f0) * t) {
                                    pts.insert(pid.to_string(), [p.x(), p.y(), p.z()]);
                                }
                            }
                        }
                    }
                }
                _ => {}
            }
        }
    }
    let bend = geom.get("bend_radius").and_then(Value::as_f64).unwrap_or(0.0);

    enum Piece3 {
        Line(String, String, String, [f64; 3], [f64; 3]),
        Arc(String, [f64; 3], [f64; 3], [f64; 3]),
        Spline(String, Vec<[f64; 3]>),
    }

    let mut pieces: Vec<Piece3> = Vec::new();
    if let Some(ents) = geom.get("entities").and_then(Value::as_array) {
        for e in ents {
            let Some(eid) = e.get("id").and_then(Value::as_str) else { continue };
            let ty = e
                .get("type")
                .and_then(Value::as_str)
                .unwrap_or("")
                .to_ascii_lowercase();
            let pids: Vec<&str> = e
                .get("points")
                .and_then(Value::as_array)
                .map(|a| a.iter().filter_map(Value::as_str).collect())
                .unwrap_or_default();
            let get = |id: &str| -> Result<[f64; 3], String> {
                pts.get(id)
                    .copied()
                    .ok_or_else(|| format!("sketch3d `{fid}` unknown point `{id}`"))
            };
            match ty.as_str() {
                "line" | "segment" | "polyline" if pids.len() >= 2 => {
                    for (k, w) in pids.windows(2).enumerate() {
                        let (Ok(a), Ok(b)) = (get(w[0]), get(w[1])) else {
                            return FeatureOutcome::Err(format!("sketch3d `{fid}` bad point ref"));
                        };
                        let name = if pids.len() == 2 {
                            eid.to_string()
                        } else {
                            format!("{eid}:{}", k + 1)
                        };
                        pieces.push(Piece3::Line(name, w[0].to_string(), w[1].to_string(), a, b));
                    }
                }
                "arc" if pids.len() == 3 => {
                    let (Ok(a), Ok(b), Ok(c)) = (get(pids[0]), get(pids[1]), get(pids[2])) else {
                        return FeatureOutcome::Err(format!("sketch3d `{fid}` bad arc point ref"));
                    };
                    pieces.push(Piece3::Arc(eid.to_string(), a, b, c));
                }
                "spline" if pids.len() >= 2 => {
                    let Ok(ps) = pids.iter().map(|p| get(p)).collect::<Result<Vec<_>, _>>() else {
                        return FeatureOutcome::Err(format!("sketch3d `{fid}` bad spline point"));
                    };
                    pieces.push(Piece3::Spline(eid.to_string(), ps));
                }
                _ => {}
            }
        }
    }

    // Apply tangent bend_radius fillets between consecutive connected straight lines.
    struct BendArc {
        name: String,
        t1: [f64; 3],
        mid: [f64; 3],
        t2: [f64; 3],
    }
    let mut bends: Vec<BendArc> = Vec::new();
    if bend > 1e-9 && pieces.len() >= 2 {
        for i in 0..pieces.len() - 1 {
            let conn = match (&pieces[i], &pieces[i + 1]) {
                (
                    Piece3::Line(id1, _, pe, a, p0),
                    Piece3::Line(id2, ns, _, _, b),
                ) if pe == ns => Some((id1.clone(), id2.clone(), *a, *p0, *b)),
                _ => None,
            };
            let Some((id1, id2, a, p0, b)) = conn else { continue };
            let (u, v) = (norm3(sub3(a, p0)), norm3(sub3(b, p0)));
            let phi = dot3(u, v).clamp(-1.0, 1.0).acos();
            if phi > std::f64::consts::PI - 1e-6 || phi < 1e-6 {
                continue;
            }
            let d = bend / (phi * 0.5).tan();
            if d >= len3(sub3(a, p0)) - 1e-6 || d >= len3(sub3(b, p0)) - 1e-6 {
                return FeatureOutcome::Err(format!("sketch3d `{fid}` bend_radius too large"));
            }
            let t1 = add3(p0, scale3(u, d));
            let t2 = add3(p0, scale3(v, d));
            let bis = norm3(add3(u, v));
            let center = add3(p0, scale3(bis, bend / (phi * 0.5).sin()));
            let mid = sub3(center, scale3(bis, bend));
            if let Piece3::Line(_, _, _, _, ref mut end_a) = pieces[i] {
                *end_a = t1;
            }
            if let Piece3::Line(_, _, _, ref mut start_b, _) = pieces[i + 1] {
                *start_b = t2;
            }
            bends.push(BendArc {
                name: format!("{id1}~{id2}"),
                t1,
                mid,
                t2,
            });
        }
    }

    let mut edges: Vec<(String, Edge)> = Vec::new();
    for pc in pieces {
        match pc {
            Piece3::Line(name, _, _, a, b) => {
                if len3(sub3(b, a)) < 1e-7 {
                    continue;
                }
                let me = match MakeEdge::from_points(
                    &Pnt::new(a[0], a[1], a[2]),
                    &Pnt::new(b[0], b[1], b[2]),
                ) {
                    Ok(m) => m,
                    Err(e) => return FeatureOutcome::Err(format!("sketch3d line `{name}`: {e}")),
                };
                match me.edge() {
                    Ok(ed) => edges.push((name, ed.clone())),
                    Err(e) => return FeatureOutcome::Err(format!("sketch3d line `{name}`: {e}")),
                }
            }
            Piece3::Arc(name, a, b, c) => match build_arc3_edge(a, b, c) {
                Ok(ed) => edges.push((name, ed)),
                Err(e) => return FeatureOutcome::Err(format!("sketch3d arc `{name}`: {e}")),
            },
            Piece3::Spline(name, ps) => {
                let pts3: Vec<Pnt> = ps.iter().map(|p| Pnt::new(p[0], p[1], p[2])).collect();
                let edge = if pts3.len() == 2 {
                    MakeEdge::from_points(&pts3[0], &pts3[1])
                        .and_then(|m| m.edge().cloned())
                        .map_err(|e| format!("{e}"))
                } else {
                    occt_approx::GeomApiInterpolate::new(&pts3, false, 1e-6)
                        .and_then(|mut interp| {
                            interp.perform()?;
                            interp.curve()
                        })
                        .map_err(|e| format!("{e:?}"))
                        .and_then(|bsp: BSplineCurve| {
                            let hc: HCurve = Arc::new(Curve::BSpline(bsp));
                            MakeEdge::curve(&hc)
                                .and_then(|m| m.edge().cloned())
                                .map_err(|e| format!("{e}"))
                        })
                };
                match edge {
                    Ok(ed) => edges.push((name, ed)),
                    Err(e) => return FeatureOutcome::Err(format!("sketch3d spline `{name}`: {e}")),
                }
            }
        }
    }
    for b in bends {
        match build_arc3_edge(b.t1, b.mid, b.t2) {
            Ok(ed) => edges.push((b.name, ed)),
            Err(e) => return FeatureOutcome::Err(format!("sketch3d bend `{}`: {e}", b.name)),
        }
    }

    state.curves.insert(fid.to_string(), edges);
    FeatureOutcome::Ok
}

fn eval_helix(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let pitch = param_expr(params, "pitch", vars).unwrap_or(5.0);
    let turns = param_expr(params, "turns", vars).unwrap_or(5.0);
    let mut radius = param_expr(params, "radius", vars).unwrap_or(10.0);
    let left = param_choice(params, "handedness", "right") == "left";
    let start = param_angle_rad(params, "start_angle", vars, &state.angle_vars).unwrap_or(0.0);
    let htype = param_choice(params, "type", "helix");
    if !turns.is_finite() || turns <= 1e-9 {
        return FeatureOutcome::Err("helix turns must be > 0".to_string());
    }

    let pts3: Vec<Pnt> = if htype == "spiral" {
        let plane_ref = param_refs(params, "plane")
            .first()
            .copied()
            .unwrap_or("plane:top");
        let fr = match state.resolve_plane_frame(plane_ref) {
            Ok(f) => f,
            Err(e) => return FeatureOutcome::Err(format!("spiral plane: {e}")),
        };
        if radius < 0.0 || pitch <= 1e-9 {
            return FeatureOutcome::Err(
                "spiral needs radius >= 0 and pitch > 0".to_string(),
            );
        }
        let n = ((turns * 32.0).ceil() as usize).max(8);
        let sign = if left { -1.0 } else { 1.0 };
        state.helices.remove(fid);
        (0..=n)
            .map(|k| {
                let th = turns * std::f64::consts::TAU * k as f64 / n as f64;
                let r = radius + pitch * th / std::f64::consts::TAU;
                let a = start + sign * th;
                fr.to_world([r * a.cos(), r * a.sin()])
            })
            .collect()
    } else {
        let axis_ref = param_refs(params, "axis")
            .first()
            .copied()
            .unwrap_or("axis:z");
        let (o, d) = match state.resolve_axis(axis_ref) {
            Ok(a) => a,
            Err(e) => return FeatureOutcome::Err(format!("helix axis: {e}")),
        };
        if radius <= 1e-9 {
            let inferred = if let Some(fname) = axis_ref.strip_prefix("face:") {
                state.find_face(fname).and_then(|e| match extract_face_geom(&e.face).surf {
                    SurfKind::Cylinder { radius: r, .. } => Some(r),
                    SurfKind::Cone { radius: r, .. } => Some(r),
                    _ => None,
                })
            } else if let Some(ename) = axis_ref.strip_prefix("edge:") {
                state.find_edge(ename).and_then(|(_, ed, _)| {
                    bt::curve_transformed(&ed).ok().and_then(|(c, _, _)| match c.as_deref() {
                        Some(Curve::Circle(circ)) => Some(circ.radius()),
                        _ => None,
                    })
                })
            } else {
                None
            };
            match inferred {
                Some(r) if r > 1e-9 => radius = r,
                _ => return FeatureOutcome::Err("helix radius must be > 0".to_string()),
            }
        }
        let taper = param_angle_rad(params, "taper", vars, &state.angle_vars).unwrap_or(0.0);
        let tan_taper = taper.tan();
        let d = norm3(d);
        let seed = if d[2].abs() < 0.9 {
            [0.0, 0.0, 1.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        let x0 = norm3(cross3(d, seed));
        let y0 = cross3(d, x0);
        let x = add3(scale3(x0, start.cos()), scale3(y0, start.sin()));
        let y = cross3(d, x);
        let sign = if left { -1.0 } else { 1.0 };
        let n = ((turns * 32.0).ceil() as usize).max(16);
        state.helices.insert(fid.to_string());
        (0..=n)
            .map(|k| {
                let frac = k as f64 / n as f64;
                let th = turns * std::f64::consts::TAU * frac;
                let z = pitch * turns * frac;
                let r = (radius + z * tan_taper).max(1e-6);
                let a = sign * th;
                let p = add3(
                    o,
                    add3(
                        scale3(d, z),
                        add3(scale3(x, r * a.cos()), scale3(y, r * a.sin())),
                    ),
                );
                Pnt::new(p[0], p[1], p[2])
            })
            .collect()
    };

    let edge = occt_approx::GeomApiInterpolate::new(&pts3, false, 1e-6)
        .and_then(|mut interp| {
            interp.perform()?;
            interp.curve()
        })
        .map_err(|e| format!("helix interpolate: {e:?}"))
        .and_then(|bsp: BSplineCurve| {
            let hc: HCurve = Arc::new(Curve::BSpline(bsp));
            MakeEdge::curve(&hc)
                .and_then(|m| m.edge().cloned())
                .map_err(|e| format!("helix edge: {e}"))
        });
    match edge {
        Ok(ed) => {
            state
                .curves
                .insert(fid.to_string(), vec![("helix".to_string(), ed)]);
            FeatureOutcome::Ok
        }
        Err(e) => FeatureOutcome::Err(e),
    }
}

fn eval_composite_curve(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let refs = param_refs(params, "curves");
    let edges = match resolve_path_edges(&refs, state) {
        Ok(e) => e,
        Err(e) => return FeatureOutcome::Err(e),
    };
    let named: Vec<(String, Edge)> = if edges.len() == 1 {
        vec![("path".to_string(), edges.into_iter().next().unwrap())]
    } else {
        edges
            .into_iter()
            .enumerate()
            .map(|(i, e)| (format!("e{i}"), e))
            .collect()
    };
    state.curves.insert(fid.to_string(), named);
    FeatureOutcome::Ok
}

/// Resolve path references (`sline:`, `line:`, `sketch:`, `feature:`, `curve:`, `edge:`, or bare
/// feature/sketch id) into an ordered list of 3D `Edge`s.
fn resolve_path_edges(path_refs: &[&str], state: &EvalState) -> Result<Vec<Edge>, String> {
    if path_refs.is_empty() {
        return Err("path has no curve references".to_string());
    }
    let mut out = Vec::new();
    for &r in path_refs {
        if let Some(rest) = r.strip_prefix("sline:").or_else(|| r.strip_prefix("line:")) {
            let Some((sk_id, eid)) = rest.split_once(':') else {
                return Err(format!("malformed sketch curve ref `{r}`"));
            };
            let sk = state
                .sketches
                .get(sk_id)
                .ok_or_else(|| format!("path unknown sketch `{sk_id}`"))?;
            let e = sk
                .edges
                .get(eid)
                .ok_or_else(|| format!("path unknown entity `{eid}` in sketch `{sk_id}`"))?;
            out.push(e.clone());
        } else if let Some(rest) = r.strip_prefix("curve:") {
            let (cfid, ent) = match rest.split_once(':') {
                Some((a, b)) => (a, Some(b)),
                None => (rest, None),
            };
            if let Some(set) = state.curves.get(cfid) {
                match ent {
                    None => out.extend(set.iter().map(|(_, e)| e.clone())),
                    Some(ename) => {
                        if let Some((_, e)) = set.iter().find(|(n, _)| n == ename) {
                            out.push(e.clone());
                        } else if matches!(ename, "path" | "helix") && !set.is_empty() {
                            // `composite_curve` / `helix` store whole-path under `:path` / `:helix`.
                            out.extend(set.iter().map(|(_, e)| e.clone()));
                        } else {
                            // Match polyline sub-segments `l1:1`, `l1:2`, ... when caller passed `l1`.
                            let sub_prefix = format!("{ename}:");
                            let subs: Vec<Edge> = set
                                .iter()
                                .filter(|(n, _)| n.starts_with(&sub_prefix))
                                .map(|(_, e)| e.clone())
                                .collect();
                            if !subs.is_empty() {
                                out.extend(subs);
                            } else {
                                return Err(format!("path unknown curve `{ename}` in `{cfid}`"));
                            }
                        }
                    }
                }
            } else if let Some(sk) = state.sketches.get(cfid) {
                match ent {
                    Some(eid) => {
                        let e = sk
                            .edges
                            .get(eid)
                            .ok_or_else(|| format!("path unknown entity `{eid}` in sketch `{cfid}`"))?;
                        out.push(e.clone());
                    }
                    None => {
                        for eid in &sk.edge_order {
                            if let Some(e) = sk.edges.get(eid) {
                                out.push(e.clone());
                            }
                        }
                    }
                }
            } else {
                return Err(format!("path unknown curve feature `{cfid}`"));
            }
        } else if let Some(sk_id) = r
            .strip_prefix("sketch:")
            .or_else(|| r.strip_prefix("feature:"))
        {
            if let Some(sk) = state.sketches.get(sk_id) {
                for eid in &sk.edge_order {
                    if let Some(e) = sk.edges.get(eid) {
                        out.push(e.clone());
                    }
                }
            } else if let Some(set) = state.curves.get(sk_id) {
                out.extend(set.iter().map(|(_, e)| e.clone()));
            } else {
                return Err(format!("path unknown feature/sketch `{sk_id}`"));
            }
        } else if let Some(ename) = r.strip_prefix("edge:") {
            let (_, edge, _) = state
                .find_edge(ename)
                .ok_or_else(|| format!("path unknown edge `{ename}`"))?;
            out.push(edge);
        } else if let Some(set) = state.curves.get(r) {
            out.extend(set.iter().map(|(_, e)| e.clone()));
        } else if let Some(sk) = state.sketches.get(r) {
            for eid in &sk.edge_order {
                if let Some(e) = sk.edges.get(eid) {
                    out.push(e.clone());
                }
            }
        } else {
            return Err(format!("unsupported path ref `{r}`"));
        }
    }
    if out.is_empty() {
        return Err("path resolved to 0 edges".to_string());
    }
    Ok(out)
}

/// Extract `(point, unit_tangent)` at the start (`at_end == false`) or end (`at_end == true`)
/// of an ordered spine `Wire`.
fn spine_endpoint_frame(spine: &Wire, at_end: bool) -> Result<([f64; 3], [f64; 3]), String> {
    let mut edges = Vec::new();
    let mut it = occt_topo::topods::Iterator::new(spine.as_shape(), true, true);
    while it.more() {
        if let Ok(e) = Edge::try_from(it.value().clone()) {
            edges.push(e);
        }
        it.next();
    }
    let edge = if at_end {
        edges.last()
    } else {
        edges.first()
    }
    .ok_or("spine wire has no edges")?;

    let (Some(c), f, l) = bt::curve_transformed(edge).map_err(|e| format!("spine curve: {e}"))?
    else {
        return Err("spine edge has no 3D curve".to_string());
    };
    let rev = edge.orientation() == Orientation::Reversed;
    let t = match (at_end, rev) {
        (false, false) | (true, true) => f,
        (true, false) | (false, true) => l,
    };
    let d1 = c.d1(t).map_err(|e| format!("spine d1: {e:?}"))?;
    let mut tan = [d1.d1.x(), d1.d1.y(), d1.d1.z()];
    if rev {
        tan = scale3(tan, -1.0);
    }
    if len3(tan) < 1e-12 {
        return Err("spine has zero tangent at endpoint".to_string());
    }
    Ok(([d1.p.x(), d1.p.y(), d1.p.z()], norm3(tan)))
}

/// Build an extended copy of an open spine wire by prepending/appending short tangent line
/// segments of length `ext` (used so inner pipe cutters cleanly pierce outer pipe end caps).
fn extend_open_spine(spine: &Wire, ext: f64) -> Result<Wire, String> {
    let mut edges = Vec::new();
    let mut it = occt_topo::topods::Iterator::new(spine.as_shape(), true, true);
    while it.more() {
        if let Ok(e) = Edge::try_from(it.value().clone()) {
            edges.push(e);
        }
        it.next();
    }
    if edges.is_empty() {
        return Err("empty spine".to_string());
    }
    let (p0, t0) = spine_endpoint_frame(spine, false)?;
    let (p1, t1) = spine_endpoint_frame(spine, true)?;
    if len3(sub3(p0, p1)) < 1e-5 {
        return Ok(spine.clone());
    }
    let p0_ext = sub3(p0, scale3(t0, ext));
    let p1_ext = add3(p1, scale3(t1, ext));
    let e_pre = MakeEdge::from_points(
        &Pnt::new(p0_ext[0], p0_ext[1], p0_ext[2]),
        &Pnt::new(p0[0], p0[1], p0[2]),
    )
    .and_then(|m| m.edge().cloned())
    .map_err(|e| format!("extend spine start: {e}"))?;
    let e_post = MakeEdge::from_points(
        &Pnt::new(p1[0], p1[1], p1[2]),
        &Pnt::new(p1_ext[0], p1_ext[1], p1_ext[2]),
    )
    .and_then(|m| m.edge().cloned())
    .map_err(|e| format!("extend spine end: {e}"))?;

    let mut all = Vec::with_capacity(edges.len() + 2);
    all.push(e_pre);
    all.extend(edges);
    all.push(e_post);
    build_path_wire(&all)
}

/// Transform a closed planar `Wire` by an arbitrary similarity `Trsf` (rigid + uniform scale),
/// preserving exact analytic curve types (lines, circles, arcs, ellipses, BSplines).
fn transform_wire_similarity(wire: &Wire, trsf: &Trsf) -> Result<Wire, String> {
    let mut edges_out = Vec::new();
    let mut it = occt_topo::topods::Iterator::new(wire.as_shape(), true, true);
    while it.more() {
        if let Ok(e) = Edge::try_from(it.value().clone()) {
            if bt::degenerated(&e) {
                it.next();
                continue;
            }
            let rev = e.orientation() == Orientation::Reversed;
            let (Some(c), f, l) = bt::curve_transformed(&e)
                .map_err(|err| format!("transform_wire curve: {err}"))?
            else {
                return Err("transform_wire edge has no 3D curve".to_string());
            };
            let mut new_edge = match c.as_ref() {
                Curve::Line(_) => {
                    let p0 = c
                        .d0(f)
                        .map_err(|err| format!("transform_wire line d0: {err:?}"))?
                        .transformed(trsf);
                    let p1 = c
                        .d0(l)
                        .map_err(|err| format!("transform_wire line d0: {err:?}"))?
                        .transformed(trsf);
                    let me = MakeEdge::from_points(&p0, &p1)
                        .map_err(|err| format!("transform_wire line edge: {err}"))?;
                    me.edge()
                        .map_err(|err| format!("transform_wire line edge: {err}"))?
                        .clone()
                }
                Curve::Circle(_) | Curve::Ellipse(_)
                    if (l - f).abs() >= std::f64::consts::TAU - 1e-4 =>
                {
                    let tc: HCurve = Arc::new(
                        c.transformed(trsf)
                            .map_err(|err| format!("transform_wire periodic: {err:?}"))?,
                    );
                    let me = MakeEdge::curve(&tc)
                        .map_err(|err| format!("transform_wire periodic edge: {err}"))?;
                    me.edge()
                        .map_err(|err| format!("transform_wire periodic edge: {err}"))?
                        .clone()
                }
                _ => {
                    let tc: HCurve = Arc::new(
                        c.transformed(trsf)
                            .map_err(|err| format!("transform_wire curve: {err:?}"))?,
                    );
                    let f2 = c.transformed_parameter(f, trsf);
                    let l2 = c.transformed_parameter(l, trsf);
                    let (u0, u1) = if f2 <= l2 { (f2, l2) } else { (l2, f2) };
                    let me = MakeEdge::curve_params(&tc, u0, u1)
                        .map_err(|err| format!("transform_wire trimmed edge: {err}"))?;
                    let mut edge = me
                        .edge()
                        .map_err(|err| format!("transform_wire trimmed edge: {err}"))?
                        .clone();
                    if f2 > l2 {
                        edge = edge.reversed();
                    }
                    edge
                }
            };
            if rev {
                new_edge = new_edge.reversed();
            }
            edges_out.push(new_edge);
        }
        it.next();
    }
    build_closed_wire(&edges_out)
}

/// Bishop (rotation-minimising) frame along a sweep spine: `(origin, tangent, normal, binormal)`.
type BishopFrame = ([f64; 3], [f64; 3], [f64; 3], [f64; 3]);

/// Sample a `Wire` spine at `n_stations + 1` equal arc-length stations and compute exact
/// rotation-minimising (Bishop double-reflection) frames `(origin, tangent, normal, binormal)`,
/// matching `gc-occt/cpp/sweep_law.cpp::twist_spine`.
fn sample_spine_bishop_frames(
    spine: &Wire,
    n_stations: usize,
) -> Result<(Vec<BishopFrame>, bool), String> {
    struct SpineEdge {
        curve: HCurve,
        u0: f64,
        u1: f64,
        rev: bool,
        is_line: bool,
    }
    let mut raw_edges = Vec::new();
    let mut it = occt_topo::topods::Iterator::new(spine.as_shape(), true, true);
    while it.more() {
        if let Ok(e) = Edge::try_from(it.value().clone()) {
            if !bt::degenerated(&e) {
                let rev = e.orientation() == Orientation::Reversed;
                if let Ok((Some(c), f, l)) = bt::curve_transformed(&e) {
                    let is_line = matches!(c.as_ref(), Curve::Line(_));
                    raw_edges.push(SpineEdge {
                        curve: c,
                        u0: f,
                        u1: l,
                        rev,
                        is_line,
                    });
                }
            }
        }
        it.next();
    }
    if raw_edges.is_empty() {
        return Err("sweep spine has no curve edges".to_string());
    }
    let all_straight = raw_edges.len() == 1 && raw_edges[0].is_line;

    // Build dense arc-length table across all spine edges.
    const SUBS_PER_EDGE: usize = 64;
    let mut table: Vec<(f64, usize, f64)> = Vec::with_capacity(raw_edges.len() * SUBS_PER_EDGE + 1);
    let mut total_len = 0.0_f64;
    for (ei, se) in raw_edges.iter().enumerate() {
        let mut prev_p: Option<[f64; 3]> = None;
        for k in 0..=SUBS_PER_EDGE {
            let frac = k as f64 / SUBS_PER_EDGE as f64;
            let u = if se.rev {
                se.u1 + (se.u0 - se.u1) * frac
            } else {
                se.u0 + (se.u1 - se.u0) * frac
            };
            let p = se
                .curve
                .d0(u)
                .map_err(|err| format!("spine d0: {err:?}"))?;
            let pa = [p.x(), p.y(), p.z()];
            if let Some(pp) = prev_p {
                total_len += len3(sub3(pa, pp));
            }
            if ei == 0 || k > 0 {
                table.push((total_len, ei, u));
            }
            prev_p = Some(pa);
        }
    }
    if total_len <= 1e-9 {
        return Err("sweep spine has zero length".to_string());
    }

    let eval_at_s = |s_target: f64| -> Result<([f64; 3], [f64; 3]), String> {
        let s_clamped = s_target.clamp(0.0, total_len);
        let idx = table.partition_point(|&(s, _, _)| s < s_clamped);
        let (ei, u) = if idx == 0 {
            (table[0].1, table[0].2)
        } else if idx >= table.len() {
            let last = table[table.len() - 1];
            (last.1, last.2)
        } else {
            let (s0, e0, u0) = table[idx - 1];
            let (s1, e1, u1) = table[idx];
            if e0 == e1 && (s1 - s0).abs() > 1e-15 {
                let alpha = (s_clamped - s0) / (s1 - s0);
                (e0, u0 + (u1 - u0) * alpha)
            } else {
                (e1, u1)
            }
        };
        let se = &raw_edges[ei];
        let r1 = se
            .curve
            .d1(u)
            .map_err(|err| format!("spine d1: {err:?}"))?;
        let p = r1.p;
        let d1 = r1.d1;
        let mut t = [d1.x(), d1.y(), d1.z()];
        if se.rev {
            t = scale3(t, -1.0);
        }
        if len3(t) < 1e-12 {
            return Err("sweep spine has a degenerate tangent".to_string());
        }
        Ok(([p.x(), p.y(), p.z()], norm3(t)))
    };

    let mut pts = Vec::with_capacity(n_stations + 1);
    let mut tans = Vec::with_capacity(n_stations + 1);
    for i in 0..=n_stations {
        let s = total_len * (i as f64 / n_stations as f64);
        let (p, t) = eval_at_s(s)?;
        pts.push(p);
        tans.push(t);
    }

    // Rotation-minimising frame by double reflection (exact port of gc-occt sweep_law.cpp).
    let mut nrms = Vec::with_capacity(n_stations + 1);
    let a0 = if tans[0][2].abs() < 0.9 {
        [0.0, 0.0, 1.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let n0 = norm3(sub3(a0, scale3(tans[0], dot3(a0, tans[0]))));
    nrms.push(n0);
    for i in 0..n_stations {
        let v1 = sub3(pts[i + 1], pts[i]);
        let c1 = dot3(v1, v1);
        if c1 < 1e-24 {
            nrms.push(nrms[i]);
            continue;
        }
        let rl = sub3(nrms[i], scale3(v1, (2.0 / c1) * dot3(v1, nrms[i])));
        let tl = sub3(tans[i], scale3(v1, (2.0 / c1) * dot3(v1, tans[i])));
        let v2 = sub3(tans[i + 1], tl);
        let c2 = dot3(v2, v2);
        let mut r = if c2 < 1e-24 {
            rl
        } else {
            sub3(rl, scale3(v2, (2.0 / c2) * dot3(v2, rl)))
        };
        r = sub3(r, scale3(tans[i + 1], dot3(r, tans[i + 1])));
        let nr = if len3(r) > 1e-12 { norm3(r) } else { nrms[i] };
        nrms.push(nr);
    }

    let frames = (0..=n_stations)
        .map(|i| {
            let b = cross3(tans[i], nrms[i]);
            (pts[i], tans[i], nrms[i], b)
        })
        .collect();
    Ok((frames, all_straight))
}

/// Sweep a single closed `Wire` along `spine` with linear scale `1.0 -> end_scale` and linear
/// twist `0 -> twist_rad` using exact Bishop double-reflection frames + `ThruSections`.
fn sweep_wire_bishop_loft(
    wire: &Wire,
    spine: &Wire,
    end_scale: f64,
    twist_rad: f64,
) -> Result<Shape, String> {
    let base_stations = if twist_rad.abs() <= 1e-12 {
        16usize
    } else {
        let by_twist = ((twist_rad.abs() / 15.0_f64.to_radians()).ceil() as usize) * 2;
        by_twist.clamp(16, 96)
    };
    let (mut frames, all_straight) = sample_spine_bishop_frames(spine, base_stations)?;
    if all_straight && twist_rad.abs() <= 1e-12 {
        // Straight tapered loft: 2 end sections + ruled = exact frustum!
        frames = vec![frames[0], *frames.last().unwrap()];
    }
    let n_seg = frames.len() - 1;
    let (p0, t0, n0, _) = frames[0];
    let ax3_0 = Ax3::new(
        Pnt::new(p0[0], p0[1], p0[2]),
        Dir::new(t0[0], t0[1], t0[2]).map_err(|e| format!("sweep t0: {e:?}"))?,
        Dir::new(n0[0], n0[1], n0[2]).map_err(|e| format!("sweep n0: {e:?}"))?,
    )
    .map_err(|e| format!("sweep ax3_0: {e:?}"))?;
    let p0_pnt = Pnt::new(p0[0], p0[1], p0[2]);

    let ruled = all_straight && twist_rad.abs() <= 1e-12;
    let mut section_wires = Vec::with_capacity(frames.len());
    for (i, &(pi, ti, ni, bi)) in frames.iter().enumerate() {
        let u = i as f64 / n_seg as f64;
        let sc = 1.0 + (end_scale - 1.0) * u;
        let ang = twist_rad * u;
        let (sa, ca) = ang.sin_cos();
        let n_rot = add3(scale3(ni, ca), scale3(bi, sa));
        let ax3_i = Ax3::new(
            Pnt::new(pi[0], pi[1], pi[2]),
            Dir::new(ti[0], ti[1], ti[2]).map_err(|e| format!("sweep ti: {e:?}"))?,
            Dir::new(n_rot[0], n_rot[1], n_rot[2]).map_err(|e| format!("sweep n_rot: {e:?}"))?,
        )
        .map_err(|e| format!("sweep ax3_i: {e:?}"))?;

        let mut t_scale = Trsf::new();
        if (sc - 1.0).abs() > 1e-12 {
            t_scale
                .set_scale(&p0_pnt, sc)
                .map_err(|e| format!("sweep set_scale: {e:?}"))?;
        }
        let mut t_disp = Trsf::new();
        t_disp.set_displacement(&ax3_0, &ax3_i);
        let trsf = t_disp.multiplied(&t_scale);
        section_wires.push(transform_wire_similarity(wire, &trsf)?);
    }

    // 1. Try `MakePipeShell` multi-section along the exact spine (matches OCCT BRepFill_NSections).
    {
        let mut ps = MakePipeShell::new(spine);
        let _ = ps.set_mode_frenet(false);
        ps.set_transition_mode(TransitionMode::Modified);
        let mut all_added = true;
        for w_i in &section_wires {
            if ps.add(w_i.as_shape(), false, false).is_err() {
                all_added = false;
                break;
            }
        }
        if all_added && ps.build().is_ok() && ps.is_done() {
            let _ = ps.make_solid();
            let s = ensure_positive_solid(ps.shape().clone());
            let vol = occt_gprop::volume_properties(&s, false, false)
                .map(|v| v.mass())
                .unwrap_or(0.0);
            if vol > 1e-6 && shape_is_valid_brep(&s) {
                return Ok(s);
            }
        }
    }

    // 2. Fallback: `ThruSections` through all Bishop-frame transformed sections.
    let run_thru = |check_compat: bool| -> Result<Shape, String> {
        let mut ts = ThruSections::new(true, ruled, 1e-6);
        ts.check_compatibility(check_compat);
        ts.set_max_degree(3);
        for w_i in &section_wires {
            ts.add_wire(w_i);
        }
        ts.build()
            .map_err(|e| format!("sweep law ThruSections build: {e}"))?;
        if !ts.is_done() {
            return Err("sweep law ThruSections did not finish".to_string());
        }
        let solid = ensure_positive_solid(ts.shape().clone());
        let vol = occt_gprop::volume_properties(&solid, false, false)
            .map(|v| v.mass())
            .unwrap_or(0.0);
        if vol <= 1e-6 {
            return Err(format!("sweep law produced non-positive volume ({vol})"));
        }
        Ok(solid)
    };

    if let Ok(solid) = run_thru(true) {
        if shape_is_valid_brep(&solid) {
            return Ok(solid);
        }
        if let Ok(solid2) = run_thru(false) {
            if shape_is_valid_brep(&solid2) {
                return Ok(solid2);
            }
        }
        return Ok(solid);
    }
    run_thru(false)
}

/// Sweep a planar `Face` along a 3D `Wire` spine into a positive-volume solid, supporting
/// `keep_orientation`, linear `end_scale` (1.0 -> `end_scale`), and linear `twist_rad`
/// (0 -> `twist_rad`), matching `gc-features/src/regen.rs` & `gc-occt/cpp/sweep_law.cpp`.
fn sweep_face_along_spine(
    face: &Face,
    spine: &Wire,
    keep_orientation: bool,
    frenet_mode: bool,
    end_scale: f64,
    twist_rad: f64,
) -> Result<Shape, String> {
    let has_scale = (end_scale - 1.0).abs() > 1e-12;
    let has_twist = twist_rad.abs() > 1e-12;
    let has_law = has_scale || has_twist;

    if !has_law {
        let mode = if keep_orientation {
            TrihedronKind::Fixed
        } else if frenet_mode {
            TrihedronKind::Frenet
        } else {
            TrihedronKind::CorrectedFrenet
        };

        // 1. Primary path: `BRepOffsetAPI_MakePipe` (directly handles faces, including holes, and closes caps).
        if let Ok(mp) = MakePipe::with_mode(spine, face.as_shape(), mode, false) {
            if mp.is_done() && face_count(mp.shape()) > 0 {
                let s = ensure_positive_solid(mp.shape().clone());
                if let Ok(vp) = occt_gprop::volume_properties(&s, false, false) {
                    if vp.mass() > 1e-6 {
                        return Ok(s);
                    }
                }
            }
        }
    }

    let (outer_wire, hole_wires) = split_face_wires(face)?;
    let sweep_wire_solid = |w: &Wire, sp: &Wire| -> Result<Shape, String> {
        if has_twist {
            return sweep_wire_bishop_loft(w, sp, end_scale, twist_rad);
        }
        // Try `BRepOffsetAPI_MakePipeShell` (with linear `LawFunc` when scaled).
        let mut ps = MakePipeShell::new(sp);
        if !keep_orientation {
            let _ = ps.set_mode_frenet(frenet_mode);
        }
        ps.set_transition_mode(TransitionMode::Modified);
        let add_res = if has_scale {
            let law = LawFunc::from_linear(LawLinear::with_values(0.0, 1.0, 1.0, end_scale));
            ps.set_law(w.as_shape(), law, false, false)
        } else {
            ps.add(w.as_shape(), false, false)
        };
        if add_res.is_ok() && ps.build().is_ok() && ps.is_done() {
            let _ = ps.make_solid();
            let s = ensure_positive_solid(ps.shape().clone());
            let vol = occt_gprop::volume_properties(&s, false, false)
                .map(|v| v.mass())
                .unwrap_or(0.0);
            if vol > 1e-6 && (shape_is_valid_brep(&s) || !has_scale) {
                return Ok(s);
            }
        }
        if has_scale {
            return sweep_wire_bishop_loft(w, sp, end_scale, 0.0);
        }
        Err("MakePipeShell did not produce a valid solid".to_string())
    };

    let mut solid = sweep_wire_solid(&outer_wire, spine)?;
    if !hole_wires.is_empty() {
        let ext_spine = if has_law {
            spine.clone()
        } else {
            extend_open_spine(spine, 0.5).unwrap_or_else(|_| spine.clone())
        };
        let mut cutters = Vec::new();
        for hw in &hole_wires {
            cutters.push(sweep_wire_solid(hw, &ext_spine)?);
        }
        let cut = Cut::new_multi(vec![solid], cutters);
        if !cut.is_done() || cut.has_errors() || face_count(cut.shape()) == 0 {
            return Err("sweep inner-hole Cut failed".to_string());
        }
        solid = cut.shape().clone();
    }
    Ok(solid)
}

/// Name the faces of a swept solid (`{fid}.start`, `{fid}.end`, `{fid}.sweep.{eid}`) matching
/// `gc-features/src/regen.rs:1874`.
fn name_sweep_faces(
    fid: &str,
    solid: &Shape,
    spine: &Wire,
    edge_tags: &[(Edge, String)],
) -> Vec<String> {
    let faces = shape_faces_ordered(solid);
    let geoms: Vec<FaceGeom> = faces.iter().map(extract_face_geom).collect();
    let centroids: Vec<[f64; 3]> = geoms.iter().map(|g| g.centroid).collect();
    let start_fr = spine_endpoint_frame(spine, false).ok();
    let end_fr = spine_endpoint_frame(spine, true).ok();
    let closed_spine = match (start_fr, end_fr) {
        (Some((p0, _)), Some((p1, _))) => len3(sub3(p0, p1)) < 1e-4,
        _ => false,
    };

    // Map each face's start-boundary edge midpoint to the closest profile edge tag.
    let tag_mids: Vec<([f64; 3], &str)> = edge_tags
        .iter()
        .map(|(e, eid)| (edge_midpoint(e), eid.as_str()))
        .collect();

    let mut names: Vec<String> = Vec::with_capacity(faces.len());
    let mut start_cap_idx: Option<(usize, f64)> = None;
    let mut end_cap_idx: Option<(usize, f64)> = None;

    if !closed_spine {
        for (i, g) in geoms.iter().enumerate() {
            if let SurfKind::Plane { normal, .. } = g.surf {
                if let Some((p0, t0)) = start_fr {
                    if dot3(normal, t0).abs() > 0.95
                        && dot3(sub3(g.centroid, p0), t0).abs() < 1e-2
                    {
                        let d = len3(sub3(g.centroid, p0));
                        if start_cap_idx.is_none_or(|(_, bd)| d < bd) {
                            start_cap_idx = Some((i, d));
                        }
                    }
                }
                if let Some((p1, t1)) = end_fr {
                    if dot3(normal, t1).abs() > 0.95
                        && dot3(sub3(g.centroid, p1), t1).abs() < 1e-2
                    {
                        let d = len3(sub3(g.centroid, p1));
                        if end_cap_idx.is_none_or(|(_, bd)| d < bd) {
                            end_cap_idx = Some((i, d));
                        }
                    }
                }
            }
        }
    }

    let start_idx = start_cap_idx.map(|(i, _)| i);
    let end_idx = end_cap_idx
        .map(|(i, _)| i)
        .filter(|&i| Some(i) != start_idx);

    for (i, f) in faces.iter().enumerate() {
        if Some(i) == start_idx {
            names.push(format!("{fid}.start"));
            continue;
        }
        if Some(i) == end_idx {
            names.push(format!("{fid}.end"));
            continue;
        }
        // Match any boundary edge of this side face against the start profile's edges.
        let mut em = IndexedMapOfShape::new();
        top_exp::map_shapes(f.as_shape(), ShapeEnum::Edge, &mut em);
        let mut best: Option<(f64, &str)> = None;
        for k in 1..=em.extent() {
            let e = Edge::from_shape_unchecked(em.find_key(k).clone());
            let m = edge_midpoint(&e);
            for &(tm, eid) in &tag_mids {
                let d = len3(sub3(m, tm));
                if best.is_none_or(|(bd, _)| d < bd) {
                    best = Some((d, eid));
                }
            }
        }
        if let Some((d, eid)) = best {
            if d < 1.0 {
                names.push(format!("{fid}.sweep.{eid}"));
                continue;
            }
        }
        names.push(format!("{fid}.sweep.{i}"));
    }
    dedupe_names(&centroids, &mut names);
    names
}

fn eval_sweep(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let path_refs = param_refs(params, "path");
    let path_edges = match resolve_path_edges(&path_refs, state) {
        Ok(e) => e,
        Err(e) => return FeatureOutcome::Err(format!("sweep path: {e}")),
    };
    let spine = match build_path_wire(&path_edges) {
        Ok(w) => w,
        Err(e) => return FeatureOutcome::Err(format!("sweep spine wire: {e}")),
    };

    let profiles = match resolve_profiles_or_thin(params, vars, state) {
        Ok(p) if !p.is_empty() => p,
        Ok(_) => return FeatureOutcome::Err("sweep has no profiles".to_string()),
        Err(e) => return FeatureOutcome::Err(format!("sweep profiles: {e}")),
    };

    let keep_orientation = param_bool(params, "keep_orientation", false);
    let helix_path = !path_refs.is_empty()
        && path_refs.iter().all(|r| {
            r.strip_prefix("curve:")
                .map(|rest| rest.split_once(':').map_or(rest, |(f, _)| f))
                .is_some_and(|cfid| state.helices.contains(cfid))
        });
    let twist_deg = param_angle_deg(params, "twist", vars, &state.angle_vars).unwrap_or(0.0);
    let end_scale = param_expr(params, "scale", vars).unwrap_or(1.0);
    if !end_scale.is_finite() || end_scale <= 1e-6 {
        return FeatureOutcome::Err(format!("sweep scale must be > 0 (got {end_scale})"));
    }
    let has_law = twist_deg.abs() > 1e-9 || (end_scale - 1.0).abs() > 1e-9;
    if has_law && keep_orientation {
        return FeatureOutcome::Err(
            "sweep twist/scale requires keep_orientation to be false".to_string(),
        );
    }

    let mut built: Vec<(Shape, Vec<String>)> = Vec::new();
    for bp in &profiles {
        let solid = match sweep_face_along_spine(
            &bp.face,
            &spine,
            keep_orientation,
            helix_path,
            end_scale,
            twist_deg.to_radians(),
        ) {
            Ok(s) => s,
            Err(e) => return FeatureOutcome::Err(format!("sweep: {e}")),
        };
        let fnames = name_sweep_faces(fid, &solid, &spine, &bp.edge_tags);
        built.push((solid, fnames));
    }

    let (tool_shape, tool_names) = match fuse_named_shapes(fid, built, "Fuse multi-profile sweep") {
        Ok(x) => x,
        Err(e) => return FeatureOutcome::Err(e),
    };
    let op = param_choice(params, "operation", "new");
    let mut scope_ids: Vec<String> = Vec::new();
    for r in param_refs(params, "merge_scope") {
        for id in state.resolve_body_ids(r) {
            if !scope_ids.contains(&id) {
                scope_ids.push(id);
            }
        }
    }
    apply_body_op(fid, op, tool_shape, tool_names, &scope_ids, state)
}

fn eval_pipe(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let path_refs = param_refs(params, "path");
    let path_edges = match resolve_path_edges(&path_refs, state) {
        Ok(e) => e,
        Err(e) => return FeatureOutcome::Err(format!("pipe path: {e}")),
    };
    let spine = match build_path_wire(&path_edges) {
        Ok(w) => w,
        Err(e) => return FeatureOutcome::Err(format!("pipe spine wire: {e}")),
    };

    let diameter = match param_expr(params, "diameter", vars)
        .or_else(|_| param_expr(params, "od", vars))
    {
        Ok(d) => d,
        Err(e) => return FeatureOutcome::Err(format!("pipe diameter/od: {e}")),
    };
    if diameter <= 1e-6 {
        return FeatureOutcome::Err(format!("pipe diameter must be > 0 (got {diameter})"));
    }
    let r_out = diameter * 0.5;

    let r_in = if params.contains_key("id") {
        match param_expr(params, "id", vars) {
            Ok(id) => (id * 0.5).max(0.0),
            Err(e) => return FeatureOutcome::Err(format!("pipe id: {e}")),
        }
    } else if param_bool(params, "hollow", false)
        || params.contains_key("wall_thickness")
        || (params.contains_key("wall") && !params.contains_key("hollow"))
    {
        let wall = match param_expr(params, "wall", vars)
            .or_else(|_| param_expr(params, "wall_thickness", vars))
        {
            Ok(w) => w,
            Err(e) => return FeatureOutcome::Err(format!("pipe wall thickness: {e}")),
        };
        if wall <= 0.0 || wall >= r_out - 1e-6 {
            return FeatureOutcome::Err("pipe wall must be between 0 and outer radius".to_string());
        }
        r_out - wall
    } else {
        0.0
    };
    if r_in >= r_out - 1e-6 {
        return FeatureOutcome::Err("pipe inner radius must be smaller than outer radius".to_string());
    }

    let (p0, t0) = match spine_endpoint_frame(&spine, false) {
        Ok(x) => x,
        Err(e) => return FeatureOutcome::Err(format!("pipe start frame: {e}")),
    };
    let start_frame = PlaneFrame::from_normal(p0, t0);
    let surf = match start_frame.plane_surface() {
        Ok(s) => s,
        Err(e) => return FeatureOutcome::Err(e),
    };
    let (outer_wire, _) = match build_circle_wire_on_frame(&start_frame, [0.0, 0.0], r_out) {
        Ok(x) => x,
        Err(e) => return FeatureOutcome::Err(e),
    };
    let outer_face = match MakeFace::surface_wire(&surf, &outer_wire, true)
        .and_then(|mf| mf.face_result().cloned())
    {
        Ok(f) => f,
        Err(e) => return FeatureOutcome::Err(format!("pipe outer face: {e}")),
    };

    let outer_solid = match sweep_face_along_spine(&outer_face, &spine, false, false, 1.0, 0.0) {
        Ok(s) => s,
        Err(e) => return FeatureOutcome::Err(format!("pipe outer sweep: {e}")),
    };

    let pipe_solid = if r_in > 1e-6 {
        // Cut an extended inner pipe from the outer pipe so hollow pipes are always clean
        // manifold solids (avoiding coplanar end caps on open paths).
        let ext_spine = extend_open_spine(&spine, 0.5).unwrap_or_else(|_| spine.clone());
        let (p0_in, t0_in) = match spine_endpoint_frame(&ext_spine, false) {
            Ok(x) => x,
            Err(e) => return FeatureOutcome::Err(format!("pipe inner start frame: {e}")),
        };
        let in_frame = PlaneFrame::from_normal(p0_in, t0_in);
        let in_surf = match in_frame.plane_surface() {
            Ok(s) => s,
            Err(e) => return FeatureOutcome::Err(e),
        };
        let (in_wire, _) = match build_circle_wire_on_frame(&in_frame, [0.0, 0.0], r_in) {
            Ok(x) => x,
            Err(e) => return FeatureOutcome::Err(e),
        };
        let in_face = match MakeFace::surface_wire(&in_surf, &in_wire, true)
            .and_then(|mf| mf.face_result().cloned())
        {
            Ok(f) => f,
            Err(e) => return FeatureOutcome::Err(format!("pipe inner face: {e}")),
        };
        let inner_solid = match sweep_face_along_spine(&in_face, &ext_spine, false, false, 1.0, 0.0) {
            Ok(s) => s,
            Err(e) => return FeatureOutcome::Err(format!("pipe inner sweep: {e}")),
        };
        let cut = Cut::new(outer_solid, inner_solid);
        if !cut.is_done() || cut.has_errors() || face_count(cut.shape()) == 0 {
            return FeatureOutcome::Err("pipe hollow boolean Cut failed".to_string());
        }
        cut.shape().clone()
    } else {
        outer_solid
    };

    // Name pipe faces matching `gc-features/src/regen/curves.rs:399` (`start`, `end`, `pipe.outer`, `pipe.inner`).
    let pfaces = shape_faces_ordered(&pipe_solid);
    let pgeoms: Vec<FaceGeom> = pfaces.iter().map(extract_face_geom).collect();
    let pcentroids: Vec<[f64; 3]> = pgeoms.iter().map(|g| g.centroid).collect();
    let start_fr = spine_endpoint_frame(&spine, false).ok();
    let end_fr = spine_endpoint_frame(&spine, true).ok();
    let mut names: Vec<String> = Vec::with_capacity(pfaces.len());
    for g in &pgeoms {
        let assigned = match g.surf {
            SurfKind::Plane { normal, .. } => {
                if start_fr.is_some_and(|(p0, t0)| {
                    dot3(normal, t0).abs() > 0.95 && dot3(sub3(g.centroid, p0), t0).abs() < 1e-2
                }) {
                    format!("{fid}.start")
                } else if end_fr.is_some_and(|(p1, t1)| {
                    dot3(normal, t1).abs() > 0.95 && dot3(sub3(g.centroid, p1), t1).abs() < 1e-2
                }) {
                    format!("{fid}.end")
                } else {
                    format!("{fid}.pipe.outer")
                }
            }
            SurfKind::Cylinder { radius: r, .. } | SurfKind::Torus { minor: r, .. } => {
                if r_in > 1e-6 && (r - r_in).abs() < (r - r_out).abs() {
                    format!("{fid}.pipe.inner")
                } else {
                    format!("{fid}.pipe.outer")
                }
            }
            _ => format!("{fid}.pipe.outer"),
        };
        names.push(assigned);
    }
    dedupe_names(&pcentroids, &mut names);
    let op = param_choice(params, "operation", "new");
    let mut scope_ids: Vec<String> = Vec::new();
    for r in param_refs(params, "merge_scope") {
        for id in state.resolve_body_ids(r) {
            if !scope_ids.contains(&id) {
                scope_ids.push(id);
            }
        }
    }
    apply_body_op(fid, op, pipe_solid, names, &scope_ids, state)
}

// ---------------------------------------------------------------- split

fn make_halfspace_box(plane: &PlaneFrame, big: f64, positive_side: bool) -> Result<Shape, String> {
    let rect = [[-big, -big], [big, -big], [big, big], [-big, big]];
    let (wire, _) = build_polygon_wire_on_frame(plane, &rect)?;
    let surf = plane.plane_surface()?;
    let face = MakeFace::surface_wire(&surf, &wire, true)
        .and_then(|mf| mf.face_result().cloned())
        .map_err(|e| format!("split halfspace face: {e}"))?;
    let sign = if positive_side { 1.0 } else { -1.0 };
    let vec = Vec3::new(
        plane.n[0] * sign * big,
        plane.n[1] * sign * big,
        plane.n[2] * sign * big,
    );
    let mp = MakePrism::new(face.as_shape(), &vec, true, true)
        .map_err(|e| format!("split halfspace MakePrism: {e}"))?;
    Ok(ensure_positive_solid(mp.shape))
}

fn eval_split(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let tool_refs = param_refs(params, "tool");
    let Some(tool_ref) = tool_refs.first().copied() else {
        return FeatureOutcome::Err("split missing tool plane ref".to_string());
    };
    let plane = match state.resolve_plane_frame(tool_ref) {
        Ok(f) => f,
        Err(e) => return FeatureOutcome::Err(format!("split tool plane: {e}")),
    };
    let keep = param_choice(params, "keep", "both");

    let mut body_refs = param_refs(params, "bodies");
    if body_refs.is_empty() {
        body_refs = param_refs(params, "targets");
    }
    let target_ids: Vec<String> = if body_refs.is_empty() {
        state.body_order.clone()
    } else {
        let mut ids = Vec::new();
        for r in body_refs {
            let resolved = state.resolve_body_ids(r);
            if resolved.is_empty() {
                return FeatureOutcome::Err(format!("split target body `{r}` not found"));
            }
            for id in resolved {
                if !ids.contains(&id) {
                    ids.push(id);
                }
            }
        }
        ids
    };
    if target_ids.is_empty() {
        return FeatureOutcome::Err("split has no target bodies".to_string());
    }

    for bid in target_ids {
        let Some(body) = state.bodies.get(&bid).cloned() else { continue };
        let body_names = state.body_face_names.get(&bid).cloned().unwrap_or_default();
        let Some(bb) = shape_bbox(&body) else { continue };

        // Check whether the splitting plane actually crosses the target body's bounding box.
        let mut min_d = f64::INFINITY;
        let mut max_d = f64::NEG_INFINITY;
        let mut max_r = 0.0_f64;
        for i in 0..8 {
            let c = [
                if i & 1 == 0 { bb[0] } else { bb[3] },
                if i & 2 == 0 { bb[1] } else { bb[4] },
                if i & 4 == 0 { bb[2] } else { bb[5] },
            ];
            let rel = sub3(c, plane.origin);
            let d = dot3(rel, plane.n);
            min_d = min_d.min(d);
            max_d = max_d.max(d);
            max_r = max_r.max(len3(rel));
        }
        if max_d <= 1e-6 || min_d >= -1e-6 {
            // Plane lies entirely to one side of the body: leave untouched (matching gc-features/regen/split.rs).
            continue;
        }
        let big = (max_r * 2.5).max(50.0);

        let front_box = match make_halfspace_box(&plane, big, true) {
            Ok(b) => b,
            Err(e) => return FeatureOutcome::Err(e),
        };
        let back_box = match make_halfspace_box(&plane, big, false) {
            Ok(b) => b,
            Err(e) => return FeatureOutcome::Err(e),
        };

        let box_names = |b: &Shape| -> Vec<String> {
            (0..face_count(b)).map(|_| format!("{fid}.split")).collect()
        };

        // Cut by front_box -> back piece (on -n side); Cut by back_box -> front piece (on +n side).
        let back_res = cut_named_tools(
            fid,
            (body.clone(), body_names.clone()),
            vec![(front_box.clone(), box_names(&front_box))],
            "BOP Cut (split back)",
        );
        let front_res = cut_named_tools(
            fid,
            (body, body_names),
            vec![(back_box.clone(), box_names(&back_box))],
            "BOP Cut (split front)",
        );

        let (back_shape, back_names) = match back_res {
            Ok(x) => x,
            Err(e) => return FeatureOutcome::Err(e),
        };
        let (front_shape, front_names) = match front_res {
            Ok(x) => x,
            Err(e) => return FeatureOutcome::Err(e),
        };

        let back_vol = occt_gprop::volume_properties(&back_shape, false, false)
            .map(|v| v.mass())
            .unwrap_or(0.0);
        let front_vol = occt_gprop::volume_properties(&front_shape, false, false)
            .map(|v| v.mass())
            .unwrap_or(0.0);
        if back_vol <= 1e-6 || front_vol <= 1e-6 {
            // Plane did not truly bisect the solid.
            continue;
        }

        match keep {
            "front" => {
                state.set_body(bid.clone(), front_shape, front_names);
                state
                    .feature_bodies
                    .entry(fid.to_string())
                    .or_default()
                    .push(bid);
            }
            "back" => {
                state.set_body(bid.clone(), back_shape, back_names);
                state
                    .feature_bodies
                    .entry(fid.to_string())
                    .or_default()
                    .push(bid);
            }
            _ => {
                // "both": back piece keeps original body ID; front piece gets `{bid}.{fid}` right after it.
                let bi = state.body_index(&bid).unwrap_or(state.body_order.len());
                let front_id = format!("{bid}.{fid}");
                state.set_body(bid.clone(), back_shape, back_names);
                state.insert_body_at(bi + 1, front_id.clone(), front_shape, front_names);
                let entry = state.feature_bodies.entry(fid.to_string()).or_default();
                entry.push(bid);
                entry.push(front_id);
            }
        }
    }

    FeatureOutcome::Ok
}

// ---------------------------------------------------------------- shell, offset, unify

/// Validate a thick-solid (`shell`) result against its input solid, matching
/// `gc-occt/cpp/ops.cpp::sound`: valid positive B-Rep solid, and for inward shell strictly
/// smaller volume than the input solid.
fn shell_result_sound(res: &Shape, orig_vol: Option<f64>, outward: bool) -> bool {
    if face_count(res) == 0 {
        return false;
    }
    let Ok(vp) = occt_gprop::volume_properties(res, false, false) else {
        return false;
    };
    let vol = vp.mass();
    if !vol.is_finite() || vol <= 1e-6 {
        return false;
    }
    if let Some(v0) = orig_vol {
        if !outward && vol >= v0 - 1e-6 {
            return false;
        }
    }
    shape_is_valid_brep(res)
}

fn eval_shell(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let thickness = match param_expr(params, "thickness", vars) {
        Ok(t) => t,
        Err(e) => return FeatureOutcome::Err(e),
    };
    if thickness.abs() <= 1e-9 {
        return FeatureOutcome::Err("shell thickness must be non-zero".to_string());
    }
    let outward = param_bool(params, "outward", false);
    let offset = if outward {
        thickness.abs()
    } else {
        -thickness.abs()
    };

    let face_refs = param_refs(params, "faces");
    let mut by_body: BTreeMap<String, Vec<Face>> = BTreeMap::new();
    if face_refs.is_empty() {
        // Match gc-features/src/regen.rs: pick the last solid body when no faces are specified.
        let Some(key) = state.body_order.last().cloned() else {
            return FeatureOutcome::Err("shell has no target body".to_string());
        };
        by_body.insert(key, Vec::new());
    } else {
        for r in face_refs {
            let Some(entry) = state.find_face(r) else {
                return FeatureOutcome::Err(format!("shell face `{r}` not found"));
            };
            by_body
                .entry(entry.body_id.clone())
                .or_default()
                .push(entry.face.clone());
        }
    }

    let shell_rule2 = param_i64(params, "shell_rule", 1) >= 2;
    // The corner join (gc-features: sharp unless `join` is arc). The repairs keep it: a wall
    // rounded where sharp was asked for is a different part.
    let join = match param_choice(params, "join", "intersection") {
        "arc" => JoinType::Arc,
        _ => JoinType::Intersection,
    };
    // Progressive shell attempts matching gc-occt/cpp/ops.cpp::op_shell:
    // default join -> complete intersection mode -> tighter tol.
    let attempts: [(f64, bool, bool); 3] = [
        (1e-3, false, false),
        (1e-3, true, true),
        (1e-4, false, false),
    ];

    for (bid, closing_faces) in by_body {
        let existing = state.bodies[&bid].clone();
        let orig_vol = occt_gprop::volume_properties(&existing, false, false)
            .ok()
            .map(|v| v.mass());
        let srcs = state.body_face_sources(&bid, false);
        let mut chosen: Option<Shape> = None;
        // `shell_rule` 2 (gc-features): no faces removed is a closed hollow. Shells saved before
        // it take the thick-solid attempts below, as they always did.
        if closing_faces.is_empty() && shell_rule2 {
            // No opening: the part less its inner offset (or its outer offset less the part), one
            // solid with a closed cavity. OCCT's thick solid gives back the offset body alone.
            let mut ts = MakeThickSolid::new();
            ts.make_closed_hollow_by_join(&existing, offset, 1e-6, false, false, join);
            if !ts.is_done() {
                return FeatureOutcome::Err(
                    "shell: the part's offset by the wall could not be built".to_string(),
                );
            }
            chosen = Some(ensure_positive_solid(ts.shape().clone()));
        }
        for &(tol, complete, remove_int) in &attempts {
            if chosen.is_some() {
                break;
            }
            let mut ts = MakeThickSolid::new();
            ts.make_thick_solid_by_join(
                &existing,
                &closing_faces,
                offset,
                tol,
                OffsetMode::Skin,
                complete,
                false,
                join,
                remove_int,
            );
            if !ts.is_done() {
                continue;
            }
            let cand = ensure_positive_solid(ts.shape().clone());
            if shell_result_sound(&cand, orig_vol, outward) {
                chosen = Some(cand);
                break;
            }
        }
        let Some(res_shape) = chosen else {
            return FeatureOutcome::Err("MakeThickSolid failed".to_string());
        };
        // Match surviving faces first, then match offset faces against displaced source faces
        // (`{fid}.offset.{orig_face_name}`, matching `gc-features/src/regen.rs:1971`).
        let res_faces = shape_faces_ordered(&res_shape);
        let res_geoms: Vec<FaceGeom> = res_faces.iter().map(extract_face_geom).collect();
        let centroids: Vec<[f64; 3]> = res_geoms.iter().map(|g| g.centroid).collect();
        let abs_off = offset.abs();
        let mut res_names: Vec<String> = Vec::with_capacity(res_faces.len());
        for (idx, g) in res_geoms.iter().enumerate() {
            let mut best_surv: Option<(f64, &str)> = None;
            for (sname, sg, allow_flip) in &srcs {
                if let Some(sc) = face_match_score(sg, g, *allow_flip) {
                    if best_surv.is_none_or(|(bs, _)| sc > bs) {
                        best_surv = Some((sc, sname.as_str()));
                    }
                }
            }
            if let Some((_, matched)) = best_surv {
                let base = matched.split('#').next().unwrap_or(matched);
                res_names.push(base.to_string());
                continue;
            }
            // Check if this is an offset parallel plane or coaxial cylinder at distance `abs_off`.
            let mut best_off: Option<(f64, &str)> = None;
            for (sname, sg, _) in &srcs {
                let off_err = match (&sg.surf, &g.surf) {
                    (
                        SurfKind::Plane {
                            origin: o1,
                            normal: n1,
                        },
                        SurfKind::Plane {
                            origin: o2,
                            normal: n2,
                        },
                    ) if dot3(*n1, *n2).abs() > 1.0 - 1e-3 => {
                        let dist = dot3(sub3(*o2, *o1), *n1).abs();
                        if (dist - abs_off).abs() < 5e-2 {
                            Some((dist - abs_off).abs() + 1e-4 * len3(sub3(sg.centroid, g.centroid)))
                        } else {
                            None
                        }
                    }
                    (
                        SurfKind::Cylinder {
                            origin: o1,
                            dir: d1,
                            radius: r1,
                        },
                        SurfKind::Cylinder {
                            origin: o2,
                            dir: d2,
                            radius: r2,
                        },
                    ) if dot3(*d1, *d2).abs() > 1.0 - 1e-3 => {
                        let diff = sub3(*o2, *o1);
                        let axial = len3(sub3(diff, scale3(*d1, dot3(diff, *d1))));
                        let r_err = ((r1 - r2).abs() - abs_off).abs();
                        if axial < 5e-2 && r_err < 5e-2 {
                            Some(axial + r_err)
                        } else {
                            None
                        }
                    }
                    _ => None,
                };
                if let Some(err) = off_err {
                    if best_off.is_none_or(|(be, _)| err < be) {
                        best_off = Some((err, sname.as_str()));
                    }
                }
            }
            if let Some((_, src_nm)) = best_off {
                res_names.push(format!("{fid}.offset.{src_nm}"));
            } else {
                res_names.push(format!("{fid}.offset.{idx}"));
            }
        }
        dedupe_names(&centroids, &mut res_names);
        state.set_body(bid, res_shape, res_names);
    }
    FeatureOutcome::Ok
}

fn eval_offset(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let mut distance = match param_expr(params, "distance", vars) {
        Ok(d) => d,
        Err(e) => return FeatureOutcome::Err(e),
    };
    if param_bool(params, "flip", false) {
        distance = -distance;
    }
    if distance.abs() < 1e-9 {
        return FeatureOutcome::Ok;
    }
    let join = match param_choice(params, "join", "arc") {
        "intersection" | "sharp" => JoinType::Intersection,
        _ => JoinType::Arc,
    };
    let body_refs = param_refs(params, "bodies");
    let keys: Vec<String> = if body_refs.is_empty() {
        match state.bodies.keys().next().cloned() {
            Some(k) => vec![k],
            None => return FeatureOutcome::Err("offset has no target body".to_string()),
        }
    } else {
        let mut out = Vec::new();
        for r in body_refs {
            let id = r.strip_prefix("body:").unwrap_or(r);
            let resolved = match state.resolve_body_id(id) {
                Some(k) => k,
                None => return FeatureOutcome::Err(format!("part `{id}` no longer exists")),
            };
            if !out.contains(&resolved) {
                out.push(resolved);
            }
        }
        out
    };
    for key in keys {
        let existing = state.bodies[&key].clone();
        let srcs = state.body_face_sources(&key, false);
        let mut off = MakeOffsetShape::new();
        off.perform_by_join(
            &existing,
            distance,
            1e-4,
            OffsetMode::Skin,
            false,
            false,
            join,
            false,
        );
        if !off.is_done() {
            return FeatureOutcome::Skipped("MakeOffsetShape declined".to_string());
        }
        let res_shape = off.shape().clone();
        let res_names = remap_face_names(fid, "offset.", &res_shape, &srcs);
        state.set_body(key, res_shape, res_names);
    }
    FeatureOutcome::Ok
}

// ---------------------------------------------------------------- canvas, remove_parts, draft, direct-edit, thicken

fn eval_canvas(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    if param_text(params, "image").trim().is_empty() {
        return FeatureOutcome::Err(
            "no image: upload one (Insert image) or give `image` an uploaded file's hash"
                .to_string(),
        );
    }
    let width = if params.contains_key("width") {
        match param_expr(params, "width", vars) {
            Ok(w) => w,
            Err(e) => return FeatureOutcome::Err(e),
        }
    } else {
        100.0
    };
    if !width.is_finite() || width <= 0.0 {
        return FeatureOutcome::Err(format!("the width must be more than 0 (it is {width} mm)"));
    }
    let opacity = if params.contains_key("opacity") {
        match param_expr(params, "opacity", vars) {
            Ok(o) => o,
            Err(e) => return FeatureOutcome::Err(e),
        }
    } else {
        0.5
    };
    if !opacity.is_finite() || !(0.0..=1.0).contains(&opacity) {
        return FeatureOutcome::Err(format!("opacity goes from 0 to 1 (it is {opacity})"));
    }

    let plane = param_refs(params, "plane")
        .first()
        .copied()
        .unwrap_or("plane:top");
    let mut frame = match state.resolve_plane_frame(plane) {
        Ok(f) => f,
        Err(e) => {
            if state.ref_references_skipped(plane) {
                return FeatureOutcome::Skipped(format!(
                    "canvas plane `{plane}` depends on skipped feature"
                ));
            }
            return FeatureOutcome::Err(format!("the canvas plane: {e}"));
        }
    };
    // Match gc-features/src/regen/media.rs: project world origin onto the plane
    // for face or feature plane refs so the image doesn't shift when a face outline changes.
    if plane.starts_with("face:") || plane.starts_with("feature:") {
        frame.origin = scale3(frame.n, dot3(frame.origin, frame.n));
    }

    state.feature_data.insert(
        fid.to_string(),
        json!({
            "frame": {
                "origin": frame.origin,
                "x": frame.x,
                "y": frame.y,
                "n": frame.n,
            }
        }),
    );
    FeatureOutcome::Ok
}

fn eval_remove_parts(
    params: &serde_json::Map<String, Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let body_refs = param_refs(params, "bodies");
    if body_refs.is_empty() {
        return FeatureOutcome::Err("remove_parts missing `bodies`".to_string());
    }
    let mut ids: Vec<&str> = Vec::with_capacity(body_refs.len());
    for r in body_refs {
        let id = if let Some(b) = r.strip_prefix("body:") {
            b
        } else if !r.contains(':') {
            r
        } else {
            return FeatureOutcome::Err(format!("`{r}` is not a part"));
        };
        if id.is_empty() {
            return FeatureOutcome::Err(format!("`{r}` is not a part"));
        }
        if !ids.contains(&id) {
            ids.push(id);
        }
    }

    let mut missing: Vec<String> = Vec::new();
    let mut any_skipped = false;
    for id in &ids {
        if !state.bodies.contains_key(*id) {
            if state.id_references_skipped(id) {
                any_skipped = true;
            }
            missing.push(format!("`{id}`"));
        }
    }
    if !missing.is_empty() {
        if any_skipped {
            return FeatureOutcome::Skipped(format!(
                "remove_parts references skipped part(s): {}",
                missing.join(", ")
            ));
        }
        return match missing.len() {
            1 => FeatureOutcome::Err(format!("part {} does not exist here", missing[0])),
            _ => FeatureOutcome::Err(format!(
                "parts {} do not exist here",
                missing.join(", ")
            )),
        };
    }

    for id in ids {
        state.remove_body(id);
    }
    FeatureOutcome::Ok
}

/// Remap surviving/modified face names using owned `Vec<Shape>` history from `occt-offset`
/// operators (`DraftAngle`, `MakeOffset`), falling back to `fallback_srcs` geometric matching.
fn remap_face_names_with_owned_history<FM, FD>(
    fid: &str,
    gen_tag: &str,
    res_shape: &Shape,
    orig_faces_and_names: &[(Face, String)],
    modified_fn: FM,
    deleted_fn: FD,
    fallback_srcs: &[(String, FaceGeom, bool)],
) -> Vec<String>
where
    FM: Fn(&Shape) -> Vec<Shape>,
    FD: Fn(&Shape) -> bool,
{
    let mut fm = IndexedMapOfShape::new();
    top_exp::map_shapes(res_shape, ShapeEnum::Face, &mut fm);
    let n = fm.extent();
    let res_faces: Vec<Face> = (1..=n)
        .map(|i| Face::from_shape_unchecked(fm.find_key(i).clone()))
        .collect();
    let mut assigned: Vec<Option<String>> = vec![None; n];

    for (orig_face, orig_name) in orig_faces_and_names {
        let base = orig_name.split('#').next().unwrap_or(orig_name);
        let mods = modified_fn(orig_face.as_shape());
        if !mods.is_empty() {
            for mf in &mods {
                let idx = fm.find_index(mf);
                if idx > 0 && assigned[idx - 1].is_none() {
                    assigned[idx - 1] = Some(base.to_string());
                }
            }
        } else if !deleted_fn(orig_face.as_shape()) {
            let idx = fm.find_index(orig_face.as_shape());
            if idx > 0 && assigned[idx - 1].is_none() {
                assigned[idx - 1] = Some(base.to_string());
            }
        }
    }

    let mut centroids: Vec<[f64; 3]> = Vec::with_capacity(n);
    let mut names: Vec<String> = Vec::with_capacity(n);
    for (idx, face) in res_faces.iter().enumerate() {
        let g = extract_face_geom(face);
        centroids.push(g.centroid);
        if let Some(nm) = assigned[idx].take() {
            names.push(nm);
        } else {
            let mut best: Option<(f64, &str)> = None;
            for (sname, sg, allow_flip) in fallback_srcs {
                if let Some(sc) = face_match_score(sg, &g, *allow_flip) {
                    if best.is_none_or(|(bs, _)| sc > bs) {
                        best = Some((sc, sname.as_str()));
                    }
                }
            }
            if let Some((_, matched)) = best {
                let base = matched.split('#').next().unwrap_or(matched);
                names.push(base.to_string());
            } else {
                names.push(format!("{fid}.{gen_tag}{idx}"));
            }
        }
    }
    dedupe_names(&centroids, &mut names);
    names
}

fn eval_draft(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let angle_deg = if params.contains_key("angle") {
        match param_angle_deg(params, "angle", vars, &state.angle_vars) {
            Ok(a) => a,
            Err(e) => return FeatureOutcome::Err(e),
        }
    } else {
        3.0
    };
    let angle_rad = angle_deg.to_radians();
    if !angle_rad.is_finite()
        || angle_rad.abs() <= 1e-9
        || angle_rad.abs() >= std::f64::consts::FRAC_PI_2
    {
        return FeatureOutcome::Err("draft angle must be between 0 and 90 degrees".to_string());
    }

    let Some(neutral_ref) = param_refs(params, "neutral").first().copied() else {
        return FeatureOutcome::Err("draft needs a neutral plane".to_string());
    };
    let fr = match state.resolve_plane_frame(neutral_ref) {
        Ok(f) => f,
        Err(e) => {
            if state.ref_references_skipped(neutral_ref) {
                return FeatureOutcome::Skipped(format!(
                    "draft neutral plane `{neutral_ref}` depends on skipped feature"
                ));
            }
            return FeatureOutcome::Err(e);
        }
    };

    let face_refs = param_refs(params, "faces");
    if face_refs.is_empty() {
        return FeatureOutcome::Err("draft needs the faces to tilt".to_string());
    }
    let mut by_body: BTreeMap<String, Vec<Face>> = BTreeMap::new();
    for r in face_refs {
        let Some(entry) = state.find_face(r) else {
            if state.ref_references_skipped(r) {
                return FeatureOutcome::Skipped(format!(
                    "draft face `{r}` depends on skipped feature"
                ));
            }
            return FeatureOutcome::Err(format!("face `{r}` no longer exists"));
        };
        let list = by_body.entry(entry.body_id.clone()).or_default();
        if !list
            .iter()
            .any(|f| f.as_shape().is_same(entry.face.as_shape()))
        {
            list.push(entry.face.clone());
        }
    }

    let origin = Pnt::new(fr.origin[0], fr.origin[1], fr.origin[2]);
    let pull_dir = match Dir::new(fr.n[0], fr.n[1], fr.n[2]) {
        Ok(d) => d,
        Err(e) => return FeatureOutcome::Err(format!("draft pull direction invalid: {e:?}")),
    };
    let neutral_pln = match Dir::new(fr.x[0], fr.x[1], fr.x[2])
        .and_then(|xd| Ax3::new(origin, pull_dir, xd))
    {
        Ok(ax3) => Pln::new(ax3),
        Err(_) => Pln::from_pnt_dir(origin, pull_dir),
    };

    for (bid, faces) in by_body {
        let existing = state.bodies[&bid].clone();
        let old_names = state.body_face_names.get(&bid).cloned().unwrap_or_default();
        let orig_pairs = shape_faces_and_names(&existing, &old_names, &bid);
        let srcs = state.body_face_sources(&bid, false);

        let mut d = DraftAngle::new(&existing);
        for face in &faces {
            d.add(face, pull_dir, angle_rad, neutral_pln, true);
            if !d.add_done() {
                return FeatureOutcome::Skipped(format!(
                    "DraftAngle::add declined face on body `{bid}` ({:?})",
                    d.status()
                ));
            }
        }
        d.build();
        if !d.is_done() {
            return FeatureOutcome::Skipped(format!(
                "DraftAngle::build declined on body `{bid}` ({:?})",
                d.status()
            ));
        }
        let Ok(res_shape) = d.shape() else {
            return FeatureOutcome::Skipped(format!("DraftAngle::shape failed on body `{bid}`"));
        };
        if face_count(&res_shape) == 0 || !shape_is_valid_brep(&res_shape) {
            return FeatureOutcome::Skipped(format!(
                "DraftAngle produced invalid shape on body `{bid}`"
            ));
        }

        let res_names = remap_face_names_with_owned_history(
            fid,
            "draft.",
            &res_shape,
            &orig_pairs,
            |s| d.modified(s),
            |_| false,
            &srcs,
        );
        state.set_body(bid, res_shape, res_names);
    }

    FeatureOutcome::Ok
}

fn eval_delete_face(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let mode = param_choice(params, "mode", "heal");
    match mode {
        "heal" => {}
        "cap" | "open" => {
            return FeatureOutcome::Skipped(format!(
                "delete_face mode `{mode}` delegated to C++ fallback"
            ));
        }
        other => return FeatureOutcome::Err(format!("unknown mode `{other}` (heal, cap or open)")),
    }
    let partial = param_bool(params, "partial", false);

    let face_refs = param_refs(params, "faces");
    if face_refs.is_empty() {
        return FeatureOutcome::Err("delete_face missing `faces`".to_string());
    }
    let mut by_body: BTreeMap<String, Vec<Face>> = BTreeMap::new();
    for r in face_refs {
        let Some(entry) = state.find_face(r) else {
            if state.ref_references_skipped(r) {
                return FeatureOutcome::Skipped(format!(
                    "delete_face `{r}` depends on skipped feature"
                ));
            }
            return FeatureOutcome::Err(format!("face `{r}` no longer exists"));
        };
        let list = by_body.entry(entry.body_id.clone()).or_default();
        if !list
            .iter()
            .any(|f| f.as_shape().is_same(entry.face.as_shape()))
        {
            list.push(entry.face.clone());
        }
    }

    for (bid, faces) in by_body {
        let existing = state.bodies[&bid].clone();
        let old_names = state.body_face_names.get(&bid).cloned().unwrap_or_default();
        let orig_pairs = shape_faces_and_names(&existing, &old_names, &bid);
        let srcs = state.body_face_sources(&bid, false);

        let mut def = Defeaturing::new();
        def.set_shape(existing);
        def.add_faces_to_remove(faces.into_iter().map(|f| f.into_shape()));
        def.track_history(true);
        def.build();
        if !def.is_done() || def.has_errors() || face_count(def.shape()) == 0 {
            return FeatureOutcome::Skipped(format!(
                "Defeaturing declined on body `{bid}` (partial={partial})"
            ));
        }
        let res_shape = def.shape().clone();
        if !shape_is_valid_brep(&res_shape) {
            return FeatureOutcome::Skipped(format!(
                "Defeaturing produced invalid shape on body `{bid}`"
            ));
        }

        let res_names = remap_face_names_with_bop_history(
            fid,
            "heal.",
            &res_shape,
            &orig_pairs,
            |s| def.modified(s),
            |s| def.is_deleted(s),
            &srcs,
        );
        state.set_body(bid, res_shape, res_names);
    }

    FeatureOutcome::Ok
}

fn eval_offset_face(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let mut dist = if params.contains_key("distance") {
        match param_expr(params, "distance", vars) {
            Ok(d) => d,
            Err(e) => return FeatureOutcome::Err(e),
        }
    } else {
        1.0
    };
    if param_bool(params, "flip", false) {
        dist = -dist;
    }
    if dist.abs() < 1e-9 {
        return FeatureOutcome::Ok;
    }

    let face_refs = param_refs(params, "faces");
    if face_refs.is_empty() {
        return FeatureOutcome::Err("offset_face missing `faces`".to_string());
    }
    let mut by_body: BTreeMap<String, Vec<Face>> = BTreeMap::new();
    for r in face_refs {
        let Some(entry) = state.find_face(r) else {
            if state.ref_references_skipped(r) {
                return FeatureOutcome::Skipped(format!(
                    "offset_face `{r}` depends on skipped feature"
                ));
            }
            return FeatureOutcome::Err(format!("face `{r}` no longer exists"));
        };
        let list = by_body.entry(entry.body_id.clone()).or_default();
        if !list
            .iter()
            .any(|f| f.as_shape().is_same(entry.face.as_shape()))
        {
            list.push(entry.face.clone());
        }
    }

    for (bid, faces) in by_body {
        let existing = state.bodies[&bid].clone();
        let old_names = state.body_face_names.get(&bid).cloned().unwrap_or_default();
        let orig_pairs = shape_faces_and_names(&existing, &old_names, &bid);
        let mut srcs = state.body_face_sources(&bid, false);

        // Add displaced face descriptors for selected faces so moved planar/cylindrical
        // faces keep their persistent topological names after offset.
        for (sname, sg, _) in srcs.clone() {
            let is_moved = faces
                .iter()
                .any(|f| f.as_shape().is_same(sg.face.as_shape()));
            if !is_moved {
                continue;
            }
            match sg.surf {
                SurfKind::Plane { origin, normal } => {
                    let shift = scale3(normal, dist);
                    let mut moved = sg.clone();
                    moved.centroid = add3(sg.centroid, shift);
                    moved.surf = SurfKind::Plane {
                        origin: add3(origin, shift),
                        normal,
                    };
                    moved.bbox = sg.bbox.map(|b| {
                        [
                            b[0] + shift[0],
                            b[1] + shift[1],
                            b[2] + shift[2],
                            b[3] + shift[0],
                            b[4] + shift[1],
                            b[5] + shift[2],
                        ]
                    });
                    srcs.push((sname, moved, false));
                }
                SurfKind::Cylinder {
                    origin,
                    dir,
                    radius,
                } => {
                    for cand_r in [radius + dist, radius - dist] {
                        if cand_r > 1e-6 {
                            let mut moved = sg.clone();
                            moved.surf = SurfKind::Cylinder {
                                origin,
                                dir,
                                radius: cand_r,
                            };
                            moved.bbox = sg.bbox.map(|b| {
                                let pad = dist.abs();
                                [
                                    b[0] - pad,
                                    b[1] - pad,
                                    b[2] - pad,
                                    b[3] + pad,
                                    b[4] + pad,
                                    b[5] + pad,
                                ]
                            });
                            srcs.push((sname.clone(), moved, false));
                        }
                    }
                }
                _ => {}
            }
        }

        let mut maker = MakeOffset::new();
        maker.initialize(
            &existing,
            0.0,
            1e-7,
            OffsetMode::Skin,
            false,
            false,
            JoinType::Intersection,
            false,
            false,
        );
        for face in &faces {
            maker.set_offset_on_face(face, dist);
        }
        maker.make_offset_shape();
        if !maker.is_done() {
            return FeatureOutcome::Skipped(format!(
                "MakeOffset per-face offset declined on body `{bid}` ({:?})",
                maker.error()
            ));
        }
        let res_shape = ensure_positive_solid(maker.shape().clone());
        if face_count(&res_shape) == 0 || !shape_is_valid_brep(&res_shape) {
            return FeatureOutcome::Skipped(format!(
                "MakeOffset per-face offset produced invalid shape on body `{bid}`"
            ));
        }

        let res_names = remap_face_names_with_owned_history(
            fid,
            "offset.",
            &res_shape,
            &orig_pairs,
            |s| {
                let m = maker.modified(s);
                if !m.is_empty() {
                    m
                } else {
                    maker.generated(s)
                }
            },
            |s| maker.is_deleted(s),
            &srcs,
        );
        state.set_body(bid, res_shape, res_names);
    }

    FeatureOutcome::Ok
}

fn eval_move_face(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let sign = if param_bool(params, "flip", false) {
        -1.0
    } else {
        1.0
    };
    let rotate = param_choice(params, "method", "translate") == "rotate";

    let face_refs = param_refs(params, "faces");
    if face_refs.is_empty() {
        return FeatureOutcome::Err("move_face missing `faces`".to_string());
    }
    let mut by_body: BTreeMap<String, Vec<Face>> = BTreeMap::new();
    for r in face_refs {
        let Some(entry) = state.find_face(r) else {
            if state.ref_references_skipped(r) {
                return FeatureOutcome::Skipped(format!(
                    "move_face `{r}` depends on skipped feature"
                ));
            }
            return FeatureOutcome::Err(format!("face `{r}` no longer exists"));
        };
        let list = by_body.entry(entry.body_id.clone()).or_default();
        if !list
            .iter()
            .any(|f| f.as_shape().is_same(entry.face.as_shape()))
        {
            list.push(entry.face.clone());
        }
    }

    let matrix: [[f64; 4]; 3] = if !rotate {
        let dist = match param_expr(params, "distance", vars) {
            Ok(d) => d * sign,
            Err(e) => return FeatureOutcome::Err(format!("move_face distance: {e}")),
        };
        if dist.abs() < 1e-9 {
            return FeatureOutcome::Ok;
        }
        let dir = if let Some(dir_ref) = param_refs(params, "direction").first().copied() {
            match state.resolve_axis(dir_ref) {
                Ok((_, d)) => {
                    if len3(d) < 1e-12 {
                        return FeatureOutcome::Err("move_face direction is degenerate".to_string());
                    }
                    norm3(d)
                }
                Err(e) => {
                    if state.ref_references_skipped(dir_ref) {
                        return FeatureOutcome::Skipped(format!(
                            "move_face direction `{dir_ref}` depends on skipped feature"
                        ));
                    }
                    return FeatureOutcome::Err(e);
                }
            }
        } else {
            // Default direction: outward normal of first picked planar face.
            let first_face = &by_body.values().next().unwrap()[0];
            match extract_face_geom(first_face).surf {
                SurfKind::Plane { normal, .. } => normal,
                _ => {
                    return FeatureOutcome::Skipped(
                        "move_face without direction requires planar faces".to_string(),
                    );
                }
            }
        };
        let t = scale3(dir, dist);
        [
            [1.0, 0.0, 0.0, t[0]],
            [0.0, 1.0, 0.0, t[1]],
            [0.0, 0.0, 1.0, t[2]],
        ]
    } else {
        let Some(axis_ref) = param_refs(params, "axis").first().copied() else {
            return FeatureOutcome::Err("move_face rotate requires `axis`".to_string());
        };
        let (o, raw_d) = match state.resolve_axis(axis_ref) {
            Ok(a) => a,
            Err(e) => {
                if state.ref_references_skipped(axis_ref) {
                    return FeatureOutcome::Skipped(format!(
                        "move_face axis `{axis_ref}` depends on skipped feature"
                    ));
                }
                return FeatureOutcome::Err(e);
            }
        };
        if len3(raw_d) < 1e-12 {
            return FeatureOutcome::Err("move_face rotation axis is degenerate".to_string());
        }
        let u = norm3(raw_d);
        let ang_deg = match param_angle_deg(params, "angle", vars, &state.angle_vars) {
            Ok(a) => a * sign,
            Err(e) => return FeatureOutcome::Err(format!("move_face angle: {e}")),
        };
        let rad = ang_deg.to_radians();
        if rad.abs() < 1e-9 {
            return FeatureOutcome::Ok;
        }
        // Rodrigues rotation matrix around axis (o, u) by angle `rad`.
        let (c, s) = (rad.cos(), rad.sin());
        let ic = 1.0 - c;
        let (ux, uy, uz) = (u[0], u[1], u[2]);
        let r00 = c + ux * ux * ic;
        let r01 = ux * uy * ic - uz * s;
        let r02 = ux * uz * ic + uy * s;
        let r10 = uy * ux * ic + uz * s;
        let r11 = c + uy * uy * ic;
        let r12 = uy * uz * ic - ux * s;
        let r20 = uz * ux * ic - uy * s;
        let r21 = uz * uy * ic + ux * s;
        let r22 = c + uz * uz * ic;
        let tx = o[0] - (r00 * o[0] + r01 * o[1] + r02 * o[2]);
        let ty = o[1] - (r10 * o[0] + r11 * o[1] + r12 * o[2]);
        let tz = o[2] - (r20 * o[0] + r21 * o[1] + r22 * o[2]);
        [
            [r00, r01, r02, tx],
            [r10, r11, r12, ty],
            [r20, r21, r22, tz],
        ]
    };

    let apply_pt = |p: [f64; 3]| -> [f64; 3] {
        [
            matrix[0][0] * p[0] + matrix[0][1] * p[1] + matrix[0][2] * p[2] + matrix[0][3],
            matrix[1][0] * p[0] + matrix[1][1] * p[1] + matrix[1][2] * p[2] + matrix[1][3],
            matrix[2][0] * p[0] + matrix[2][1] * p[1] + matrix[2][2] * p[2] + matrix[2][3],
        ]
    };
    let apply_vec = |v: [f64; 3]| -> [f64; 3] {
        [
            matrix[0][0] * v[0] + matrix[0][1] * v[1] + matrix[0][2] * v[2],
            matrix[1][0] * v[0] + matrix[1][1] * v[1] + matrix[1][2] * v[2],
            matrix[2][0] * v[0] + matrix[2][1] * v[1] + matrix[2][2] * v[2],
        ]
    };

    for (bid, faces) in by_body {
        let existing = state.bodies[&bid].clone();
        let mut srcs = state.body_face_sources(&bid, false);
        for (sname, sg, _) in srcs.clone() {
            let is_moved = faces
                .iter()
                .any(|f| f.as_shape().is_same(sg.face.as_shape()));
            if !is_moved {
                continue;
            }
            let mut moved = sg.clone();
            moved.centroid = apply_pt(sg.centroid);
            moved.surf = match sg.surf {
                SurfKind::Plane { origin, normal } => SurfKind::Plane {
                    origin: apply_pt(origin),
                    normal: norm3(apply_vec(normal)),
                },
                SurfKind::Cylinder {
                    origin,
                    dir,
                    radius,
                } => SurfKind::Cylinder {
                    origin: apply_pt(origin),
                    dir: norm3(apply_vec(dir)),
                    radius,
                },
                other => other,
            };
            moved.bbox = sg.bbox.map(|b| {
                let p0 = apply_pt([b[0], b[1], b[2]]);
                let p1 = apply_pt([b[3], b[4], b[5]]);
                [
                    p0[0].min(p1[0]),
                    p0[1].min(p1[1]),
                    p0[2].min(p1[2]),
                    p0[0].max(p1[0]),
                    p0[1].max(p1[1]),
                    p0[2].max(p1[2]),
                ]
            });
            srcs.push((sname, moved, false));
        }

        let mut mf = MoveFaces::new(&existing, &faces, matrix, 1e-6);
        mf.build();
        if !mf.is_done() {
            return FeatureOutcome::Skipped(format!(
                "MoveFaces declined on body `{bid}`: {}",
                mf.error_message()
            ));
        }
        let res_shape = ensure_positive_solid(mf.shape().clone());
        if face_count(&res_shape) == 0 || !shape_is_valid_brep(&res_shape) {
            return FeatureOutcome::Skipped(format!(
                "MoveFaces produced invalid shape on body `{bid}`"
            ));
        }
        let res_names = remap_face_names(fid, "move.", &res_shape, &srcs);
        state.set_body(bid, res_shape, res_names);
    }

    FeatureOutcome::Ok
}

fn eval_full_round(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let Some(side_a_ref) = param_refs(params, "side_a").first().copied() else {
        return FeatureOutcome::Err("full_round missing `side_a`".to_string());
    };
    let Some(middle_ref) = param_refs(params, "middle").first().copied() else {
        return FeatureOutcome::Err("full_round missing `middle`".to_string());
    };
    let Some(side_b_ref) = param_refs(params, "side_b").first().copied() else {
        return FeatureOutcome::Err("full_round missing `side_b`".to_string());
    };

    let resolve = |r: &str, label: &str| -> Result<(String, Face), FeatureOutcome> {
        match state.find_face(r) {
            Some(e) => Ok((e.body_id.clone(), e.face.clone())),
            None if state.ref_references_skipped(r) => Err(FeatureOutcome::Skipped(format!(
                "full_round {label} `{r}` depends on skipped feature"
            ))),
            None => Err(FeatureOutcome::Err(format!(
                "{label} face `{r}` no longer exists"
            ))),
        }
    };
    let (bid_a, fa) = match resolve(side_a_ref, "side_a") {
        Ok(v) => v,
        Err(o) => return o,
    };
    let (bid_m, fm) = match resolve(middle_ref, "middle") {
        Ok(v) => v,
        Err(o) => return o,
    };
    let (bid_b, fb) = match resolve(side_b_ref, "side_b") {
        Ok(v) => v,
        Err(o) => return o,
    };
    if bid_a != bid_m || bid_m != bid_b {
        return FeatureOutcome::Err(
            "full_round faces (side_a, middle, side_b) must all belong to the same part"
                .to_string(),
        );
    }

    let existing = state.bodies[&bid_m].clone();
    let srcs = state.body_face_sources(&bid_m, false);
    let res = match occt_fillet::full_round(&existing, &fa, &fm, &fb) {
        Ok(s) => ensure_positive_solid(s),
        Err(e) => {
            return FeatureOutcome::Skipped(format!(
                "full_round declined on body `{bid_m}`: {e}"
            ));
        }
    };
    if face_count(&res) == 0 || !shape_is_valid_brep(&res) {
        return FeatureOutcome::Skipped(format!(
            "full_round produced invalid shape on body `{bid_m}`"
        ));
    }
    let res_names = remap_face_names(fid, "full_round.", &res, &srcs);
    state.set_body(bid_m, res, res_names);
    FeatureOutcome::Ok
}

fn eval_face_fillet(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let Some(face_a_ref) = param_refs(params, "face_a").first().copied() else {
        return FeatureOutcome::Err("face_fillet missing `face_a`".to_string());
    };
    let Some(face_b_ref) = param_refs(params, "face_b").first().copied() else {
        return FeatureOutcome::Err("face_fillet missing `face_b`".to_string());
    };
    let radius = match param_expr(params, "radius", vars) {
        Ok(r) if r.is_finite() && r > 1e-9 => r,
        Ok(_) => return FeatureOutcome::Err("face_fillet radius must be greater than 0".to_string()),
        Err(e) => return FeatureOutcome::Err(format!("face_fillet radius: {e}")),
    };

    let resolve = |r: &str, label: &str| -> Result<(String, Face), FeatureOutcome> {
        match state.find_face(r) {
            Some(e) => Ok((e.body_id.clone(), e.face.clone())),
            None if state.ref_references_skipped(r) => Err(FeatureOutcome::Skipped(format!(
                "face_fillet {label} `{r}` depends on skipped feature"
            ))),
            None => Err(FeatureOutcome::Err(format!(
                "{label} `{r}` no longer exists"
            ))),
        }
    };
    let (bid_a, fa) = match resolve(face_a_ref, "face_a") {
        Ok(v) => v,
        Err(o) => return o,
    };
    let (bid_b, fb) = match resolve(face_b_ref, "face_b") {
        Ok(v) => v,
        Err(o) => return o,
    };
    if bid_a != bid_b {
        return FeatureOutcome::Err(
            "face_fillet faces (face_a, face_b) must belong to the same part".to_string(),
        );
    }

    let existing = state.bodies[&bid_a].clone();
    let srcs = state.body_face_sources(&bid_a, false);
    let res = match occt_fillet::fillet_faces(&existing, &fa, &fb, radius) {
        Ok(s) => ensure_positive_solid(s),
        Err(e) => {
            return FeatureOutcome::Skipped(format!(
                "face_fillet declined on body `{bid_a}`: {e}"
            ));
        }
    };
    if face_count(&res) == 0 || !shape_is_valid_brep(&res) {
        return FeatureOutcome::Skipped(format!(
            "face_fillet produced invalid shape on body `{bid_a}`"
        ));
    }
    let res_names = remap_face_names(fid, "face_fillet.", &res, &srcs);
    state.set_body(bid_a, res, res_names);
    FeatureOutcome::Ok
}

/// Evaluate cubic B-spline basis functions `N_{0..n, 3}(t)` over clamped knot vector `knots`.
fn eval_cubic_bspline_basis(knots: &[f64], n: usize, t: f64) -> Vec<f64> {
    let mut b = vec![0.0; n];
    if t <= knots[3] {
        b[0] = 1.0;
        return b;
    }
    if t >= knots[n] {
        b[n - 1] = 1.0;
        return b;
    }
    for i in 0..n {
        if t >= knots[i] && t < knots[i + 1] {
            b[i] = 1.0;
            break;
        }
    }
    for p in 1..=3 {
        let mut next = vec![0.0; n];
        for i in 0..n {
            let d1 = knots[i + p] - knots[i];
            if d1 > 1e-15 && b[i] != 0.0 {
                next[i] += ((t - knots[i]) / d1) * b[i];
            }
            let d2 = knots[i + p + 1] - knots[i + 1];
            if d2 > 1e-15 && i + 1 < n && b[i + 1] != 0.0 {
                next[i] += ((knots[i + p + 1] - t) / d2) * b[i + 1];
            }
        }
        b = next;
    }
    b
}

/// Solve `A x = b` via Gaussian elimination with partial pivoting.
fn solve_dense_linear(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let mut piv = col;
        let mut max_v = a[col][col].abs();
        for r in (col + 1)..n {
            let v = a[r][col].abs();
            if v > max_v {
                max_v = v;
                piv = r;
            }
        }
        if max_v < 1e-14 {
            return None;
        }
        if piv != col {
            a.swap(col, piv);
            b.swap(col, piv);
        }
        let diag = a[col][col];
        for r in (col + 1)..n {
            let f = a[r][col] / diag;
            if f == 0.0 {
                continue;
            }
            for c in col..n {
                a[r][c] -= f * a[col][c];
            }
            b[r] -= f * b[col];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut sum = b[i];
        for j in (i + 1)..n {
            sum -= a[i][j] * x[j];
        }
        x[i] = sum / a[i][i];
    }
    Some(x)
}

/// Clamped uniform cubic knot vector for `n >= 4` control points (or 4 points when `n < 4`).
fn clamped_cubic_knots_for_samples(n: usize) -> Vec<f64> {
    let nc = n.max(4);
    let m = nc - 3;
    let mut k = Vec::with_capacity(nc + 4);
    k.extend_from_slice(&[0.0, 0.0, 0.0, 0.0]);
    for i in 1..m {
        k.push(i as f64 / m as f64);
    }
    k.extend_from_slice(&[1.0, 1.0, 1.0, 1.0]);
    k
}

/// 1D clamped cubic B-spline interpolation of `vals` at uniform parameters `t_i = i / (n - 1)`.
fn cubic_bspline_interp_1d(vals: &[f64], knots: &[f64]) -> Option<Vec<f64>> {
    let n = vals.len();
    match n {
        2 => {
            let (z0, z1) = (vals[0], vals[1]);
            Some(vec![z0, z0 + (z1 - z0) / 3.0, z0 + 2.0 * (z1 - z0) / 3.0, z1])
        }
        3 => {
            let (z0, z1, z2) = (vals[0], vals[1], vals[2]);
            let q1 = 2.0 * z1 - 0.5 * (z0 + z2);
            Some(vec![z0, (z0 + 2.0 * q1) / 3.0, (z2 + 2.0 * q1) / 3.0, z2])
        }
        _ => {
            let mat: Vec<Vec<f64>> = (0..n)
                .map(|i| {
                    let t = i as f64 / (n - 1) as f64;
                    eval_cubic_bspline_basis(knots, n, t)
                })
                .collect();
            solve_dense_linear(mat, vals.to_vec())
        }
    }
}

fn eval_height_field_slab(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let width = match param_expr(params, "width", vars) {
        Ok(w) if w.is_finite() && w > 1e-6 => w,
        Ok(_) => return FeatureOutcome::Err("Width must be greater than 0".to_string()),
        Err(e) => return FeatureOutcome::Err(format!("height_field_slab width: {e}")),
    };
    let depth = match param_expr(params, "depth", vars) {
        Ok(d) if d.is_finite() && d > 1e-6 => d,
        Ok(_) => return FeatureOutcome::Err("Depth must be greater than 0".to_string()),
        Err(e) => return FeatureOutcome::Err(format!("height_field_slab depth: {e}")),
    };
    let raw = param_text(params, "heights").trim();
    let parsed: Value = match serde_json::from_str(raw) {
        Ok(v) => v,
        Err(e) => {
            return FeatureOutcome::Err(format!(
                "heights must be a JSON 2D array of numbers: {e}"
            ));
        }
    };
    let Some(rows_arr) = parsed.as_array() else {
        return FeatureOutcome::Err("heights must be a JSON 2D array".to_string());
    };
    let rows = rows_arr.len();
    if rows < 2 {
        return FeatureOutcome::Err("heights grid must have at least 2 rows".to_string());
    }
    let mut cols: Option<usize> = None;
    let mut grid: Vec<Vec<f64>> = Vec::with_capacity(rows);
    for (r, rv) in rows_arr.iter().enumerate() {
        let Some(row_arr) = rv.as_array() else {
            return FeatureOutcome::Err(format!("heights row {r} must be a JSON array"));
        };
        match cols {
            None => {
                if row_arr.len() < 2 {
                    return FeatureOutcome::Err(
                        "heights grid must have at least 2 columns".to_string(),
                    );
                }
                cols = Some(row_arr.len());
            }
            Some(c) if row_arr.len() != c => {
                return FeatureOutcome::Err("heights grid must be rectangular".to_string());
            }
            _ => {}
        }
        let mut row = Vec::with_capacity(row_arr.len());
        for cell in row_arr {
            let Some(h) = cell.as_f64() else {
                return FeatureOutcome::Err("heights entries must be numbers".to_string());
            };
            if !h.is_finite() || h <= 1e-6 {
                return FeatureOutcome::Err(
                    "heights entries must be finite positive numbers".to_string(),
                );
            }
            row.push(h);
        }
        grid.push(row);
    }
    let cols = cols.unwrap_or(0);

    let plane_ref = param_refs(params, "plane")
        .first()
        .copied()
        .unwrap_or("plane:top");
    let fr = match state.resolve_plane_frame(plane_ref) {
        Ok(f) => f,
        Err(e) => {
            if state.ref_references_skipped(plane_ref) {
                return FeatureOutcome::Skipped(format!(
                    "height_field_slab plane `{plane_ref}` depends on skipped feature"
                ));
            }
            return FeatureOutcome::Err(e);
        }
    };

    let knots_u = clamped_cubic_knots_for_samples(cols);
    let knots_v = clamped_cubic_knots_for_samples(rows);
    let nu = knots_u.len() - 4;
    let nv = knots_v.len() - 4;

    // Interpolate along rows (u / cols), then along cols (v / rows).
    let ctrl_heights: Vec<Vec<f64>> = (|| -> Option<Vec<Vec<f64>>> {
        let mut tmp = Vec::with_capacity(rows);
        for row in &grid {
            tmp.push(cubic_bspline_interp_1d(row, &knots_u)?);
        }
        let mut out = vec![vec![0.0; nv]; nu];
        for i in 0..nu {
            let col_vals: Vec<f64> = (0..rows).map(|r| tmp[r][i]).collect();
            let c = cubic_bspline_interp_1d(&col_vals, &knots_v)?;
            out[i] = c;
        }
        if out.iter().flatten().all(|&h| h.is_finite() && h > 1e-6) {
            Some(out)
        } else {
            None
        }
    })()
    .unwrap_or_else(|| {
        // Safe bilinear sampling at Greville abscissae if cubic interpolation dips <= 0.
        let gu: Vec<f64> = (0..nu)
            .map(|i| (knots_u[i + 1] + knots_u[i + 2] + knots_u[i + 3]) / 3.0)
            .collect();
        let gv: Vec<f64> = (0..nv)
            .map(|j| (knots_v[j + 1] + knots_v[j + 2] + knots_v[j + 3]) / 3.0)
            .collect();
        let sample = |u: f64, v: f64| -> f64 {
            let fx = u * (cols - 1) as f64;
            let fy = v * (rows - 1) as f64;
            let c0 = (fx.floor() as usize).min(cols - 2);
            let r0 = (fy.floor() as usize).min(rows - 2);
            let tx = (fx - c0 as f64).clamp(0.0, 1.0);
            let ty = (fy - r0 as f64).clamp(0.0, 1.0);
            let z00 = grid[r0][c0];
            let z10 = grid[r0][c0 + 1];
            let z01 = grid[r0 + 1][c0];
            let z11 = grid[r0 + 1][c0 + 1];
            (1.0 - tx) * (1.0 - ty) * z00
                + tx * (1.0 - ty) * z10
                + (1.0 - tx) * ty * z01
                + tx * ty * z11
        };
        (0..nu)
            .map(|i| (0..nv).map(|j| sample(gu[i], gv[j])).collect())
            .collect()
    });

    let dir = |v: [f64; 3]| {
        Dir::new(v[0], v[1], v[2]).map_err(|e| format!("height_field_slab frame: {e:?}"))
    };
    let shape = (|| -> Result<Shape, String> {
        let ax2 = occt_gp::Ax2::new(
            Pnt::new(fr.origin[0], fr.origin[1], fr.origin[2]),
            dir(fr.n)?,
            dir(fr.x)?,
        )
        .map_err(|e| format!("height_field_slab frame: {e:?}"))?;
        MakeSlab::from_axes(ax2, width, depth, knots_u, knots_v, ctrl_heights)
            .and_then(|m| m.solid())
            .map(|s| s.into_shape())
            .map_err(|e| format!("height_field_slab: {e}"))
    })();
    let shape = match shape {
        Ok(s) => ensure_positive_solid(s),
        Err(e) => return FeatureOutcome::Err(e),
    };

    // Deterministic semantic face names matching gc-features/src/regen/platform.rs.
    let faces = shape_faces_ordered(&shape);
    let mut names = Vec::with_capacity(faces.len());
    let mut used = HashSet::new();
    for (i, f) in faces.iter().enumerate() {
        let fg = extract_face_geom(f);
        let base = match fg.surf {
            SurfKind::Plane { normal, .. } => {
                let nx = dot3(normal, fr.x);
                let ny = dot3(normal, fr.y);
                let nz = dot3(normal, fr.n);
                if nz < -0.9 {
                    "bottom"
                } else if nz > 0.9 {
                    "top"
                } else if ny < -0.9 {
                    "front"
                } else if nx > 0.9 {
                    "right"
                } else if ny > 0.9 {
                    "back"
                } else if nx < -0.9 {
                    "left"
                } else {
                    "slab"
                }
            }
            _ => "top",
        };
        let cand = format!("{fid}.{base}");
        if used.insert(cand.clone()) {
            names.push(cand);
        } else {
            names.push(format!("{fid}.slab.{i}"));
        }
    }

    let op = param_choice(params, "operation", "new");
    let scope = merge_scope_ids(params, state);
    apply_body_op(fid, op, shape, names, &scope, state)
}

fn eval_thicken(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let thickness = if params.contains_key("thickness") {
        match param_expr(params, "thickness", vars) {
            Ok(t) => t,
            Err(e) => return FeatureOutcome::Err(e),
        }
    } else {
        2.0
    };
    if !thickness.is_finite() || thickness.abs() <= 1e-9 {
        return FeatureOutcome::Err("thicken thickness must be non-zero".to_string());
    }

    let face_refs = param_refs(params, "faces");
    if face_refs.is_empty() {
        return FeatureOutcome::Err("thicken missing `faces`".to_string());
    }
    let mut faces: Vec<Face> = Vec::with_capacity(face_refs.len());
    for r in face_refs {
        let Some(entry) = state.find_face(r) else {
            if state.ref_references_skipped(r) {
                return FeatureOutcome::Skipped(format!(
                    "thicken face `{r}` depends on skipped feature"
                ));
            }
            return FeatureOutcome::Err(format!("face `{r}` no longer exists"));
        };
        if !faces
            .iter()
            .any(|f| f.as_shape().is_same(entry.face.as_shape()))
        {
            faces.push(entry.face.clone());
        }
    }

    let shell_shape = if faces.len() == 1 {
        faces[0].as_shape().clone()
    } else {
        let mut sew = occt_sewing::Sewing::new(1e-6, true, true, true, false);
        for f in &faces {
            if sew.add(f.as_shape()).is_err() {
                return FeatureOutcome::Skipped("thicken Sewing::add failed".to_string());
            }
        }
        if sew.perform().is_err() {
            return FeatureOutcome::Skipped("thicken Sewing::perform failed".to_string());
        }
        sew.sewed_shape().clone()
    };

    // `join` arc / intersection: the join offset in thickening mode (gc-occt `op_thicken_join`),
    // where the sheet's faces meet at a crease the wall's corner is round or sharp.
    let join = match param_choice(params, "join", "simple") {
        "arc" => Some(JoinType::Arc),
        "intersection" => Some(JoinType::Intersection),
        _ => None,
    };
    if let Some(join) = join {
        let mut mo = MakeOffset::new();
        mo.initialize(
            &shell_shape,
            thickness,
            1e-6,
            OffsetMode::Skin,
            false,
            false,
            join,
            true,
            false,
        );
        mo.make_offset_shape();
        if !mo.is_done() {
            return FeatureOutcome::Err(format!(
                "thicken: the sheet's offset by {thickness} could not be built ({:?})",
                mo.error()
            ));
        }
        let mut solid = mo.shape().clone();
        if solid.shape_type() == ShapeEnum::Shell {
            match occt_brepbuilder::MakeSolid::from_shells(&[
                occt_topo::topods::Shell::from_shape_unchecked(solid.clone()),
            ]) {
                Ok(ms) => solid = ms.shape().clone(),
                Err(e) => {
                    return FeatureOutcome::Err(format!("thicken: the offset does not close: {e}"))
                }
            }
        }
        let solid = ensure_positive_solid(solid);
        if !shape_is_valid_brep(&solid) {
            return FeatureOutcome::Err("thicken: the offset solid is not valid".to_string());
        }
        let names = (0..face_count(&solid))
            .map(|i| format!("{fid}.thicken.{i}"))
            .collect();
        let op = param_choice(params, "operation", "new");
        let scope_ids = merge_scope_ids(params, state);
        return apply_body_op(fid, op, solid, names, &scope_ids, state);
    }

    // Match gc-occt/cpp/ops.cpp::op_thicken: try MakeThickSolidBySimple on the face/shell first.
    let mut ts = MakeThickSolid::new();
    ts.make_thick_solid_by_simple(&shell_shape, thickness);
    let solid = if ts.is_done() {
        let cand = ensure_positive_solid(ts.shape().clone());
        let vol = occt_gprop::volume_properties(&cand, false, false)
            .ok()
            .map(|p| p.mass())
            .unwrap_or(0.0);
        if face_count(&cand) > 0 && vol > 1e-9 && shape_is_valid_brep(&cand) {
            Some(cand)
        } else {
            None
        }
    } else {
        None
    };

    // Exact analytic prism fallback for single planar face or coplanar planar faces.
    let solid = solid.or_else(|| {
        let geoms: Vec<FaceGeom> = faces.iter().map(extract_face_geom).collect();
        let first_plane = match geoms.first().map(|g| &g.surf) {
            Some(SurfKind::Plane { origin, normal }) => Some((*origin, *normal)),
            _ => None,
        }?;
        let (o0, n0) = first_plane;
        let all_coplanar = geoms.iter().all(|g| match g.surf {
            SurfKind::Plane { origin, normal } => {
                dot3(normal, n0) > 1.0 - 1e-4 && dot3(sub3(origin, o0), n0).abs() < 1e-3
            }
            _ => false,
        });
        if !all_coplanar {
            return None;
        }
        let vec = Vec3::new(n0[0] * thickness, n0[1] * thickness, n0[2] * thickness);
        let mut prisms: Vec<Shape> = Vec::with_capacity(faces.len());
        for f in &faces {
            let mp = MakePrism::new(f.as_shape(), &vec, true, true).ok()?;
            prisms.push(ensure_positive_solid(mp.shape));
        }
        let combined = if prisms.len() == 1 {
            prisms.pop().unwrap()
        } else {
            let f = Fuse::batch(prisms);
            if !f.is_done() || f.has_errors() {
                return None;
            }
            ensure_positive_solid(f.shape().clone())
        };
        let vol = occt_gprop::volume_properties(&combined, false, false)
            .ok()
            .map(|p| p.mass())
            .unwrap_or(0.0);
        if face_count(&combined) > 0 && vol > 1e-9 && shape_is_valid_brep(&combined) {
            Some(combined)
        } else {
            None
        }
    });

    let Some(solid) = solid else {
        return FeatureOutcome::Skipped(
            "thicken could not build a valid solid natively; falling back to C++".to_string(),
        );
    };

    let fnames: Vec<String> = (0..face_count(&solid))
        .map(|i| format!("{fid}.thicken.{i}"))
        .collect();
    let op = param_choice(params, "operation", "new");
    let mut scope_ids: Vec<String> = Vec::new();
    for r in param_refs(params, "merge_scope") {
        for id in state.resolve_body_ids(r) {
            if !scope_ids.contains(&id) {
                scope_ids.push(id);
            }
        }
    }
    apply_body_op(fid, op, solid, fnames, &scope_ids, state)
}

// ---------------------------------------------------------------- motion sweep

/// An axis param as `occt_gp::Ax1`, reversed when `flip` (a negative angle turns the other way).
fn motion_axis(
    params: &serde_json::Map<String, Value>,
    key: &str,
    flip: bool,
    state: &EvalState,
) -> Result<([f64; 3], [f64; 3]), String> {
    let r = param_refs(params, key).first().copied().ok_or_else(|| {
        format!(
            "motion sweep: pick the {}",
            if key == "axis2" { "second axis" } else { key }
        )
    })?;
    let (o, d) = state
        .resolve_axis(r)
        .map_err(|e| format!("motion sweep {key}: {e}"))?;
    let n = len3(d);
    if n.is_nan() || n <= 1e-12 {
        return Err(format!("motion sweep {key}: the axis has no direction"));
    }
    let s = if flip { -1.0 / n } else { 1.0 / n };
    Ok((o, [d[0] * s, d[1] * s, d[2] * s]))
}

fn ax1_of((o, d): ([f64; 3], [f64; 3])) -> Result<Ax1, String> {
    let dir = Dir::new(d[0], d[1], d[2]).map_err(|e| format!("motion sweep axis: {e:?}"))?;
    Ok(Ax1::new(Pnt::new(o[0], o[1], o[2]), dir))
}

/// The solid a body fills as it moves (gc-core's `motion_sweep`): slide, turn and screw through
/// `occt-solidsweep`, two simultaneous turns through `occt-envelope`. The swept solid is then
/// cut, added, intersected or kept as a new body like any other tool; the moving body is used up
/// unless `keep_tool`. The kernel's refusal is the feature's message, word for word.
fn eval_motion_sweep(
    fid: &str,
    params: &serde_json::Map<String, Value>,
    vars: &HashMap<String, f64>,
    state: &mut EvalState,
) -> FeatureOutcome {
    let Some(tool_ref) = param_refs(params, "tool").first().copied() else {
        return FeatureOutcome::Err("motion sweep: pick the moving body".to_string());
    };
    let Some(tool_id) = state.resolve_body_ids(tool_ref).into_iter().next() else {
        if state.ref_references_skipped(tool_ref) {
            return FeatureOutcome::Skipped(format!(
                "motion sweep body `{tool_ref}` depends on a skipped feature"
            ));
        }
        return FeatureOutcome::Err(format!(
            "motion sweep: the body `{tool_ref}` no longer exists"
        ));
    };
    let Some(tool) = state.bodies.get(&tool_id).cloned() else {
        return FeatureOutcome::Err(format!(
            "motion sweep: the body `{tool_ref}` no longer exists"
        ));
    };
    let angle = |key: &str| param_angle_rad(params, key, vars, &state.angle_vars);
    let motion = param_choice(params, "motion", "slide");
    // A steady rigid motion over [t0, t1] (solidsweep), a compound one over t ∈ [0, 1]
    // (envelope), or a path: one piece per edge, the body placed where the last piece left it.
    enum Sweep {
        Rigid(occt_solidsweep::Motion, f64, f64),
        Compound(occt_envelope::CompoundMotion),
        Path(Vec<PathPiece>),
    }
    let sweep: Result<Sweep, String> = (|| match motion {
        "slide" => {
            let distance = param_expr(params, "distance", vars)?;
            if !(distance.is_finite() && distance.abs() > 1e-9) {
                return Err("motion sweep: the distance must not be zero".to_string());
            }
            let (_, d) = motion_axis(params, "direction", false, state)?;
            let m = occt_solidsweep::Motion::slide(Vec3::new(
                d[0] * distance,
                d[1] * distance,
                d[2] * distance,
            ));
            Ok(Sweep::Rigid(m, 0.0, 1.0))
        }
        "turn" | "screw" => {
            let a = angle("angle")?;
            if !(a.is_finite() && a.abs() > 1e-12) {
                return Err("motion sweep: the angle must not be zero".to_string());
            }
            let axis = ax1_of(motion_axis(params, "axis", a < 0.0, state)?)?;
            let m = if motion == "turn" {
                occt_solidsweep::Motion::turn(axis)
            } else {
                let pitch = param_expr(params, "pitch", vars)?;
                if !(pitch.is_finite() && pitch.abs() > 1e-9) {
                    return Err("motion sweep: a screw needs a non-zero pitch".to_string());
                }
                // A negative angle flips the axis; the advance keeps its sense along the picked
                // axis, so the lead per turn about the flipped axis flips too.
                occt_solidsweep::Motion::screw(axis, if a < 0.0 { -pitch } else { pitch })
            };
            Ok(Sweep::Rigid(m, 0.0, a.abs()))
        }
        "two_turns" => {
            let (a1, a2) = (angle("angle")?, angle("angle2")?);
            let (o1, d1) = motion_axis(params, "axis", false, state)?;
            let (o2, d2) = motion_axis(params, "axis2", false, state)?;
            // Seen from the workpiece, which turns by a2·t about the second axis, the body turns
            // by a1·t about the first and then back by a2·t about the second.
            let m = occt_envelope::CompoundMotion::new()
                .turn(o1, d1, a1)
                .turn(o2, d2, -a2);
            // Turns about one line (or ones that cancel to a slide or a screw) are a steady motion:
            // the steady routes then, as a plain turn takes, with their cut inside the bodies the
            // motion carries the body through.
            use occt_solidsweep::RigidMotion;
            let cancel =
                || Err("motion sweep: the two turns cancel: the body does not move".to_string());
            if m.simplified().steps.is_empty() {
                return cancel();
            }
            if let Some(f) = m.steady() {
                let (a, b) = f.range(0.0, 1.0);
                if b - a <= 1e-12 {
                    return cancel();
                }
                return Ok(Sweep::Rigid(occt_solidsweep::Motion::from(f.motion), a, b));
            }
            Ok(Sweep::Compound(m))
        }
        "path" => {
            use occt_solidsweep::RigidMotion;
            let follow = param_choice(params, "orientation", "fixed") == "follow";
            let pieces = motion_path_pieces(&param_refs(params, "path"), follow, &tool, state)?;
            // One straight or circular piece is a steady motion: the steady routes, with their
            // cut inside the bodies a motion carries the body through.
            if let [only] = pieces.as_slice() {
                if let Some(f) = only.motion.steady() {
                    let (a, b) = f.range(only.t0, only.t1);
                    return Ok(Sweep::Rigid(occt_solidsweep::Motion::from(f.motion), a, b));
                }
            }
            Ok(Sweep::Path(pieces))
        }
        other => Err(format!("motion sweep: unknown motion `{other}`")),
    })();
    let sweep = match sweep {
        Ok(s) => s,
        Err(e) => return FeatureOutcome::Err(e),
    };

    let keep_tool = param_bool(params, "keep_tool", false);
    let op = param_choice(params, "operation", "remove");
    let mut scope_ids: Vec<String> = Vec::new();
    for r in param_refs(params, "merge_scope") {
        for id in state.resolve_body_ids(r) {
            if id != tool_id && !scope_ids.contains(&id) {
                scope_ids.push(id);
            }
        }
    }

    let swept = match &sweep {
        Sweep::Rigid(m, t0, t1) => {
            occt_solidsweep::sweep_solid(&tool, m, *t0, *t1).map_err(|e| e.to_string())
        }
        Sweep::Compound(m) => {
            occt_envelope::sweep_solid(&tool, m, 0.0, 1.0).map_err(|e| e.to_string())
        }
        Sweep::Path(pieces) => sweep_path_pieces(pieces),
    };
    let swept = match swept {
        Ok(s) => ensure_positive_solid(s),
        Err(why) => {
            // The whole swept solid is refused (a face sliding within itself, a partial turn
            // round the tool…), but a cut or an intersection needs it only inside the bodies it
            // meets: when the motion carries the body wholly through them, the kernel builds that
            // part exactly from the body's shadow.
            if let (Sweep::Rigid(m, t0, t1), "remove" | "intersect") = (&sweep, op) {
                return motion_sweep_within(
                    fid,
                    op,
                    &tool,
                    &tool_id,
                    m,
                    (*t0, *t1),
                    keep_tool,
                    &scope_ids,
                    &why,
                    state,
                );
            }
            return FeatureOutcome::Err(why);
        }
    };
    if face_count(&swept) == 0 || !shape_is_valid_brep(&swept) {
        return FeatureOutcome::Err(
            "motion sweep: the kernel's swept solid is not a valid solid".to_string(),
        );
    }
    let fnames: Vec<String> = (0..face_count(&swept))
        .map(|i| format!("{fid}.motion.{i}"))
        .collect();
    if !keep_tool {
        state.remove_body(&tool_id);
        return apply_body_op(fid, op, swept, fnames, &scope_ids, state);
    }
    // The moving body stays, and is never its own target: with no scope given, the targets are
    // the other bodies the swept solid reaches.
    if op != "new" && scope_ids.is_empty() {
        let bb = shape_bbox(&swept);
        scope_ids = state
            .body_order
            .iter()
            .filter(|id| **id != tool_id)
            .filter(|id| {
                state
                    .bodies
                    .get(*id)
                    .is_some_and(|s| bboxes_overlap_tol(shape_bbox(s), bb, 1e-4))
            })
            .cloned()
            .collect();
        if scope_ids.is_empty() {
            return match op {
                "add" => {
                    state.push_new_body(fid, fid, swept, fnames);
                    FeatureOutcome::Ok
                }
                _ => FeatureOutcome::Err(format!("motion sweep: {op} reaches no other body")),
            };
        }
    }
    apply_body_op(fid, op, swept, fnames, &scope_ids, state)
}

/// One edge of a path motion: the body (placed where the pieces before left it) carried along the
/// edge's curve from `t0` to `t1` of its parameter, starting at `motion.start`.
struct PathPiece {
    tool: Shape,
    motion: occt_solidsweep::PathMotion,
    t0: f64,
    t1: f64,
}

/// One edge of a path in world coordinates: its curve, the parameters it is run from and to, and
/// the points there.
type PathSeg = (occt_geom::HCurve, f64, f64, [f64; 3], [f64; 3]);

/// The pieces of a motion along `path_refs` (sketch curves, edges, composite curves). The edges
/// are chained in the order given, from the end of the first that the second does not share; the
/// body sits where the path starts, and each piece starts it where the last one left it. With
/// `follow` the body turns with the tangent in the path's plane, which needs a plane path whose
/// edges meet tangent (at a corner it would have to turn on the spot).
fn motion_path_pieces(
    path_refs: &[&str],
    follow: bool,
    tool: &Shape,
    state: &EvalState,
) -> Result<Vec<PathPiece>, String> {
    use occt_solidsweep::{PathMotion, PathOrientation, RigidMotion};
    if path_refs.is_empty() {
        return Err("motion sweep: pick the path".to_string());
    }
    let edges = resolve_path_edges(path_refs, state).map_err(|e| format!("motion sweep {e}"))?;
    let pnt3 = |v: &Vertex| {
        let p = bt::pnt(v);
        [p.x(), p.y(), p.z()]
    };
    let mut segs: Vec<PathSeg> = Vec::new();
    for e in &edges {
        if bt::degenerated(e) {
            continue;
        }
        let (c, first, last) =
            bt::curve_transformed(e).map_err(|err| format!("motion sweep path: {err:?}"))?;
        let c = c.ok_or("motion sweep path: an edge has no 3D curve")?;
        let (a, b) = if e.orientation() == Orientation::Reversed {
            (last, first)
        } else {
            (first, last)
        };
        let (pa, pb) = (
            pnt3(&top_exp::first_vertex(e, true)),
            pnt3(&top_exp::last_vertex(e, true)),
        );
        segs.push((c, a, b, pa, pb));
    }
    if segs.is_empty() {
        return Err("motion sweep: the path has no curve".to_string());
    }
    let scale = {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for (_, _, _, pa, pb) in &segs {
            for p in [pa, pb] {
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
        }
        len3(sub3(hi, lo)).max(1.0)
    };
    let tol = 1e-6 * scale;
    // chain in the order given, flipping an edge when it is met from its end
    if segs.len() > 1 {
        let joins =
            |p: [f64; 3], s: &PathSeg| len3(sub3(p, s.3)) <= tol || len3(sub3(p, s.4)) <= tol;
        if !joins(segs[0].4, &segs[1]) && joins(segs[0].3, &segs[1]) {
            let s0 = &mut segs[0];
            *s0 = (s0.0.clone(), s0.2, s0.1, s0.4, s0.3);
        }
        for i in 1..segs.len() {
            let end = segs[i - 1].4;
            let s = &mut segs[i];
            if len3(sub3(end, s.3)) <= tol {
                continue;
            }
            if len3(sub3(end, s.4)) <= tol {
                *s = (s.0.clone(), s.2, s.1, s.4, s.3);
                continue;
            }
            return Err(
                "motion sweep: the path's curves do not join end to end in the order given"
                    .to_string(),
            );
        }
    }
    let up = if follow {
        Some(path_plane_normal(
            &segs
                .iter()
                .map(|s| (s.0.clone(), s.1, s.2))
                .collect::<Vec<_>>(),
            tol,
        )?)
    } else {
        None
    };
    let tangent = |c: &occt_geom::HCurve, t: f64, sign: f64| -> Result<[f64; 3], String> {
        let d = c.d1(t).map_err(|e| format!("motion sweep path: {e:?}"))?.d1;
        let v = [d.x() * sign, d.y() * sign, d.z() * sign];
        let n = len3(v);
        if n <= 1e-12 {
            return Err("motion sweep path: the path stops (zero tangent) at a joint".to_string());
        }
        Ok([v[0] / n, v[1] / n, v[2] / n])
    };
    let mut pieces = Vec::with_capacity(segs.len());
    let mut placed = tool.clone();
    for (i, (c, a, b, _, _)) in segs.iter().enumerate() {
        if i > 0 && follow {
            let (pc, pa, pb, _, _) = &segs[i - 1];
            let t_in = tangent(pc, *pb, (pb - pa).signum())?;
            let t_out = tangent(c, *a, (b - a).signum())?;
            if dot3(t_in, t_out) < 1.0 - 1e-9 {
                return Err(
                    "motion sweep: to follow the path its curves must meet tangent; this \
                            path turns a corner (use orientation fixed there)"
                        .to_string(),
                );
            }
        }
        let orientation = match up {
            Some(n) => PathOrientation::Follow {
                up: Dir::new(n[0], n[1], n[2]).map_err(|e| format!("motion sweep: {e:?}"))?,
            },
            None => PathOrientation::Fixed,
        };
        let motion = PathMotion {
            curve: c.clone(),
            start: *a,
            orientation,
        };
        let next = placed.moved(&Location::new(&motion.pose(*b).trsf()));
        pieces.push(PathPiece {
            tool: placed,
            motion,
            t0: a.min(*b),
            t1: a.max(*b),
        });
        placed = next;
    }
    Ok(pieces)
}

/// The normal of the plane the path lies in (any normal of a straight path).
fn path_plane_normal(segs: &[(occt_geom::HCurve, f64, f64)], tol: f64) -> Result<[f64; 3], String> {
    let mut pts: Vec<[f64; 3]> = Vec::new();
    for (c, a, b) in segs {
        for k in 0..=16 {
            let t = a + (b - a) * k as f64 / 16.0;
            let p = c.d0(t).map_err(|e| format!("motion sweep path: {e:?}"))?;
            pts.push([p.x(), p.y(), p.z()]);
        }
    }
    let p0 = pts[0];
    let far = pts
        .iter()
        .copied()
        .max_by(|x, y| len3(sub3(*x, p0)).total_cmp(&len3(sub3(*y, p0))))
        .unwrap_or(p0);
    let u = sub3(far, p0);
    let mut best = [0.0; 3];
    for p in &pts {
        let c = cross3(u, sub3(*p, p0));
        if len3(c) > len3(best) {
            best = c;
        }
    }
    if len3(best) <= tol * len3(u).max(1.0) {
        // a straight path: any normal; the motion is a slide whatever the frame does
        let w = if u[0].abs() < 0.9 * len3(u) {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let n = cross3(u, w);
        let l = len3(n);
        return Ok([n[0] / l, n[1] / l, n[2] / l]);
    }
    let l = len3(best);
    let n = [best[0] / l, best[1] / l, best[2] / l];
    if pts.iter().any(|p| dot3(sub3(*p, p0), n).abs() > tol) {
        return Err("motion sweep: to follow the path it must lie in one plane".to_string());
    }
    Ok(n)
}

/// The solid swept along every piece of a path, joined.
fn sweep_path_pieces(pieces: &[PathPiece]) -> Result<Shape, String> {
    let mut solids = Vec::with_capacity(pieces.len());
    for p in pieces {
        let s = occt_solidsweep::sweep_solid_general(&p.tool, &p.motion, p.t0, p.t1)
            .map_err(|e| e.to_string())?;
        solids.push(ensure_positive_solid(s));
    }
    if solids.len() == 1 {
        return Ok(solids.pop().unwrap());
    }
    let f = Fuse::batch(solids);
    if !f.is_done() || f.has_errors() {
        return Err("motion sweep: joining the path's pieces failed".to_string());
    }
    Ok(ensure_positive_solid(f.shape().clone()))
}

/// A box around everything `tool` passes through under `m` over [0, t1]: the tool's box carried
/// along the motion in small steps, padded by the most a point can stray from a chord in a step.
fn motion_bbox(
    tool: &Shape,
    m: &occt_solidsweep::Motion,
    (t0, t1): (f64, f64),
) -> Option<[f64; 6]> {
    let b = shape_bbox(tool)?;
    let corners: Vec<Pnt> = (0..8)
        .map(|i| {
            Pnt::new(
                if i & 1 == 0 { b[0] } else { b[3] },
                if i & 2 == 0 { b[1] } else { b[4] },
                if i & 4 == 0 { b[2] } else { b[5] },
            )
        })
        .collect();
    let steps = 64usize;
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for k in 0..=steps {
        let tr = m.trsf(t0 + (t1 - t0) * k as f64 / steps as f64);
        for c in &corners {
            let q = c.transformed(&tr);
            for (j, v) in [q.x(), q.y(), q.z()].into_iter().enumerate() {
                lo[j] = lo[j].min(v);
                hi[j] = hi[j].max(v);
            }
        }
    }
    // A turn's arcs bulge past their chords by at most r·(1 − cos(Δθ/2)) per step, r the
    // farthest a corner of the tool's box is from the axis.
    let pad = 1e-6
        + match m {
            occt_solidsweep::Motion::Slide { .. } => 0.0,
            occt_solidsweep::Motion::Turn { axis }
            | occt_solidsweep::Motion::Screw { axis, .. } => {
                let o = axis.location();
                let d = axis.direction();
                let (o, d) = ([o.x(), o.y(), o.z()], [d.x(), d.y(), d.z()]);
                let r = corners
                    .iter()
                    .map(|c| {
                        let v = sub3([c.x(), c.y(), c.z()], o);
                        len3(sub3(v, scale3(d, dot3(v, d))))
                    })
                    .fold(0.0, f64::max);
                r * (1.0 - (0.5 * (t1 - t0) / steps as f64).cos()) * 1.01
            }
        };
    Some([
        lo[0] - pad,
        lo[1] - pad,
        lo[2] - pad,
        hi[0] + pad,
        hi[1] + pad,
        hi[2] + pad,
    ])
}

/// A cut or an intersection by a rigid motion, built from the part of the sweep inside each body
/// it meets (`occt_solidsweep::sweep_within`). `refused` is why the whole swept solid was not
/// built; it is reported with the per-body reason when this route fails too.
#[allow(clippy::too_many_arguments)]
fn motion_sweep_within(
    fid: &str,
    op: &str,
    tool: &Shape,
    tool_id: &str,
    m: &occt_solidsweep::Motion,
    range: (f64, f64),
    keep_tool: bool,
    scope_ids: &[String],
    refused: &str,
    state: &mut EvalState,
) -> FeatureOutcome {
    let reach = motion_bbox(tool, m, range);
    let targets: Vec<String> = if scope_ids.is_empty() {
        state
            .body_order
            .iter()
            .filter(|id| id.as_str() != tool_id)
            .filter(|id| {
                state
                    .bodies
                    .get(*id)
                    .is_some_and(|s| bboxes_overlap_tol(shape_bbox(s), reach, 1e-4))
            })
            .cloned()
            .collect()
    } else {
        scope_ids.to_vec()
    };
    if targets.is_empty() {
        return FeatureOutcome::Err(format!("motion sweep: {op} reaches no other body"));
    }
    let mut results: Vec<(String, Shape, Vec<String>)> = Vec::with_capacity(targets.len());
    for tid in &targets {
        let Some(work) = state.bodies.get(tid).cloned() else {
            continue;
        };
        let within = match occt_solidsweep::sweep_within(&work, tool, m, range.0, range.1) {
            Ok(s) => ensure_positive_solid(s),
            Err(e) => {
                return FeatureOutcome::Err(format!(
                    "{refused}; and inside the bodies it meets: {e}"
                ))
            }
        };
        if face_count(&within) == 0 || !shape_is_valid_brep(&within) {
            return FeatureOutcome::Err(format!(
                "{refused}; and the part inside the bodies it meets is not a valid solid"
            ));
        }
        let wnames: Vec<String> = (0..face_count(&within))
            .map(|i| format!("{fid}.motion.{i}"))
            .collect();
        let names = state.body_face_names.get(tid).cloned().unwrap_or_default();
        let res = if op == "remove" {
            state
                .feature_cuts
                .entry(fid.to_string())
                .or_default()
                .push(within.clone());
            cut_named_tools(
                fid,
                (work, names),
                vec![(within, wnames)],
                "BOP Cut (motion sweep)",
            )
        } else {
            common_named_tools(
                fid,
                (work, names),
                vec![(within, wnames)],
                "BOP Common (motion sweep)",
            )
        };
        match res {
            Ok((s, n)) => results.push((tid.clone(), s, n)),
            Err(e) => return FeatureOutcome::Err(e),
        }
    }
    if !keep_tool {
        state.remove_body(tool_id);
    }
    for (tid, s, n) in results {
        if face_count(&s) == 0 {
            state.remove_body(&tid);
        } else {
            state.set_body(tid, s, n);
        }
    }
    FeatureOutcome::Ok
}
fn eval_unify(fid: &str, state: &mut EvalState) -> FeatureOutcome {
    if state.bodies.is_empty() {
        return FeatureOutcome::Skipped("unify has no target body".to_string());
    }
    let keys: Vec<String> = state.body_order.clone();
    for key in keys {
        let Some(existing) = state.bodies.get(&key).cloned() else {
            continue;
        };
        let srcs = state.body_face_sources(&key, false);
        let mut usd = occt_shapeupgrade::UnifySameDomain::from_shape(existing, true, true, false);
        usd.build();
        let res_shape = usd.shape().clone();
        let res_names = remap_face_names(fid, "unify.", &res_shape, &srcs);
        // Record `face_aliases` for any source face whose name was merged into another face
        // (matching `gc-features/src/regen/merge.rs::unify_named`).
        let res_faces = shape_faces_ordered(&res_shape);
        let res_geoms: Vec<FaceGeom> = res_faces.iter().map(extract_face_geom).collect();
        for (sname, sg, allow_flip) in &srcs {
            if res_names.iter().any(|n| n == sname) {
                continue;
            }
            let mut best: Option<(f64, usize)> = None;
            for (i, rg) in res_geoms.iter().enumerate() {
                if let Some(sc) = face_match_score(sg, rg, *allow_flip) {
                    if best.is_none_or(|(bs, _)| sc > bs) {
                        best = Some((sc, i));
                    }
                } else if faces_same_surface(sg, rg) {
                    let sc = 100.0 - len3(sub3(sg.centroid, rg.centroid)) * 1e-3;
                    if best.is_none_or(|(bs, _)| sc > bs) {
                        best = Some((sc, i));
                    }
                }
            }
            if let Some((_, ri)) = best {
                if let Some(target_nm) = res_names.get(ri) {
                    if target_nm != sname {
                        state
                            .face_aliases
                            .insert(sname.clone(), target_nm.clone());
                    }
                }
            }
        }
        state.set_body(key, res_shape, res_names);
    }
    FeatureOutcome::Ok
}

/// Helper used by tests to inspect face counts quickly.
pub fn face_count(shape: &Shape) -> usize {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(shape, ShapeEnum::Face, &mut m);
    m.extent()
}

/// Render a crisp Markdown summary table for a corpus replay.
pub fn format_corpus_markdown(report: &CorpusReport) -> String {
    use std::fmt::Write;
    let mut s = String::new();
    let _ = writeln!(s, "## Corpus Replay Summary");
    let _ = writeln!(s);
    let _ = writeln!(
        s,
        "- Documents scanned: **{}** (with PartStudios: **{}**)",
        report.documents.len(),
        report
            .documents
            .iter()
            .filter(|d| !d.studios.is_empty())
            .count()
    );
    let _ = writeln!(s, "- PartStudios rebuilt: **{}**", report.total_studios());
    let _ = writeln!(s);

    let bd = report.feature_breakdown();
    if !bd.is_empty() {
        let _ = writeln!(s, "### Feature Breakdown by Kind");
        let _ = writeln!(s, "| Kind | Ok | Err | Panic | Skipped |");
        let _ = writeln!(s, "|---|---:|---:|---:|---:|");
        for (kind, (ok, err, pan, sk)) in bd {
            let _ = writeln!(s, "| `{kind}` | {ok} | {err} | {pan} | {sk} |");
        }
        let _ = writeln!(s);
    }

    let _ = writeln!(s, "### PartStudios");
    let _ = writeln!(
        s,
        "| Document | Studio | Time (ms) | Feats (ok/err/pan/skip) | Bodies | Vol | Area | F/E | Valid |"
    );
    let _ = writeln!(s, "|---|---|---:|---|---:|---:|---:|---|---|");
    for d in &report.documents {
        let short_doc = Path::new(&d.path)
            .file_name()
            .and_then(|x| x.to_str())
            .unwrap_or(&d.path);
        for st in &d.studios {
            let (mut ok, mut err, mut pan, mut sk) = (0, 0, 0, 0);
            for f in &st.features {
                match f.outcome {
                    FeatureOutcome::Ok => ok += 1,
                    FeatureOutcome::Err(_) => err += 1,
                    FeatureOutcome::Panic(_) => pan += 1,
                    FeatureOutcome::Skipped(_) => sk += 1,
                }
            }
            let (vol, area, fe, valid) = if let Some(b) = st.bodies.first() {
                let v = b
                    .metrics
                    .volume
                    .map(|x| format!("{x:.2}"))
                    .unwrap_or_else(|| "-".to_string());
                let a = b
                    .metrics
                    .area
                    .map(|x| format!("{x:.2}"))
                    .unwrap_or_else(|| "-".to_string());
                let fe = format!("{}/{}", b.metrics.counts.face, b.metrics.counts.edge);
                let val = b
                    .metrics
                    .valid
                    .map(|x| if x { "yes" } else { "NO" })
                    .unwrap_or("?");
                (v, a, fe, val.to_string())
            } else {
                (
                    "-".to_string(),
                    "-".to_string(),
                    "-".to_string(),
                    "-".to_string(),
                )
            };
            let pan_tag = if st.panicked.is_some() { " PANIC" } else { "" };
            let _ = writeln!(
                s,
                "| `{short_doc}` | `{}`{pan_tag} | {:.2} | {ok}/{err}/{pan}/{sk} | {} | {vol} | {area} | {fe} | {valid} |",
                st.name,
                st.time_ms,
                st.bodies.len()
            );
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    fn studio_doc(features: Value) -> Value {
        json!({
            "id": "d_unit",
            "name": "unit",
            "tabs": {
                "t1": {
                    "id": "t1",
                    "name": "PS",
                    "order": "A",
                    "kind": {
                        "type": "part_studio",
                        "variables": {},
                        "features": features
                    }
                }
            }
        })
    }

    fn rect_sketch(id: &str, order: &str, plane: &str, x0: f64, y0: f64, x1: f64, y1: f64) -> Value {
        json!({
            "id": id,
            "name": id,
            "order": order,
            "kind": "sketch",
            "params": {
                "plane": {"t": "refs", "v": [plane]},
                "geometry": {"t": "json", "v": {
                    "points": [
                        {"id": "p0", "x": x0, "y": y0},
                        {"id": "p1", "x": x1, "y": y0},
                        {"id": "p2", "x": x1, "y": y1},
                        {"id": "p3", "x": x0, "y": y1}
                    ],
                    "entities": [
                        {"id": "l1", "type": "line", "p1": "p0", "p2": "p1"},
                        {"id": "l2", "type": "line", "p1": "p1", "p2": "p2"},
                        {"id": "l3", "type": "line", "p1": "p2", "p2": "p3"},
                        {"id": "l4", "type": "line", "p1": "p3", "p2": "p0"}
                    ],
                    "constraints": []
                }}
            }
        })
    }

    // ---- motion sweep (occt-rs only)

    fn ms_rect(
        id: &str,
        order: &str,
        plane: &str,
        x0: f64,
        y0: f64,
        x1: f64,
        y1: f64,
    ) -> (String, Value) {
        (
            id.to_string(),
            rect_sketch(id, order, plane, x0, y0, x1, y1),
        )
    }

    fn ms_circle(id: &str, order: &str, plane: &str, cx: f64, cy: f64, r: f64) -> (String, Value) {
        (
            id.to_string(),
            json!({
                "id": id, "name": id, "order": order, "kind": "sketch",
                "params": {
                    "plane": {"t": "refs", "v": [plane]},
                    "geometry": {"t": "json", "v": {
                        "points": [{"id": "c", "x": cx, "y": cy}],
                        "entities": [{"id": "c1", "type": "circle", "center": "c", "r": r}]
                    }}
                }
            }),
        )
    }

    fn ms_extrude(id: &str, order: &str, region: &str, depth: f64) -> (String, Value) {
        (
            id.to_string(),
            json!({
                "id": id, "name": id, "order": order, "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": format!("{depth} mm")},
                    "operation": {"t": "choice", "v": "new"},
                    "profiles": {"t": "refs", "v": [region]}
                }
            }),
        )
    }

    fn ms_kind(feats: Vec<(String, Value)>) -> Value {
        let mut m = serde_json::Map::new();
        for (k, v) in feats {
            m.insert(k, v);
        }
        json!({"type": "part_studio", "variables": {}, "features": m})
    }

    fn ms_sweep(order: &str, tool: &str, motion: Value) -> (String, Value) {
        let mut params = json!({
            "tool": {"t": "refs", "v": [format!("feature:{tool}")]},
            "operation": {"t": "choice", "v": "remove"},
            "keep_tool": {"t": "bool", "v": false}
        });
        for (k, v) in motion.as_object().unwrap() {
            params[k] = v.clone();
        }
        (
            "ms".to_string(),
            json!({"id": "ms", "name": "Motion sweep", "order": order, "kind": "motion_sweep", "params": params}),
        )
    }

    fn body_volume(b: &WorkerBody) -> f64 {
        occt_gprop::volume_properties(&b.shape, false, false)
            .unwrap()
            .mass()
    }

    /// A plate 40 × 30 × 4 (z from 0 to 4), and a tool standing through it from z = −5 to 10.
    fn plate_and_tool(tool: (String, Value)) -> Vec<(String, Value)> {
        vec![
            ms_rect("sk_plate", "A", "plane:top", 0.0, 0.0, 40.0, 30.0),
            ms_extrude("plate", "B", "region:sk_plate:l1+l2+l3+l4", 4.0),
            tool,
        ]
    }

    /// A ball of radius `r` centered at `c`: a half disk in the plane through `c` normal to y,
    /// turned whole about its straight edge (parallel to z).
    fn ms_ball(order: &str, c: [f64; 3], r: f64) -> Vec<(String, Value)> {
        vec![
            (
                "sk_ball".to_string(),
                json!({
                    "id": "sk_ball", "name": "sk_ball", "order": format!("{order}1"), "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": [format!("frame:{},{},{};0,-1,0;1,0,0", c[0], c[1], c[2])]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "c", "x": 0.0, "y": 0.0},
                                {"id": "s", "x": 0.0, "y": -r},
                                {"id": "e", "x": 0.0, "y": r}
                            ],
                            "entities": [
                                {"id": "a1", "type": "arc", "center": "c", "start": "s", "end": "e"},
                                {"id": "l1", "type": "line", "p1": "e", "p2": "s"}
                            ]
                        }}
                    }
                }),
            ),
            (
                "ball".to_string(),
                json!({
                    "id": "ball", "name": "ball", "order": format!("{order}2"), "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": []},
                        "axis": {"t": "refs", "v": ["sline:sk_ball:l1"]},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }),
            ),
        ]
    }

    #[test]
    fn motion_sweep_slides_a_box_through_a_plate_and_a_ball_into_one() {
        // A 10 × 6 box from x = −20 to −10, slid 70 along x right through the 40-long plate: a
        // slot 40 × 6 through its 4 thickness. The box's sides slide within themselves, so the
        // whole swept solid is refused and the cut is built inside the plate from the shadow.
        let mut feats = plate_and_tool(ms_rect(
            "sk_box",
            "C",
            "frame:0,0,-5;0,0,1;1,0,0",
            -20.0,
            12.0,
            -10.0,
            18.0,
        ));
        feats.push(ms_extrude("box", "D", "region:sk_box:l1+l2+l3+l4", 15.0));
        feats.push(ms_sweep(
            "E",
            "box",
            json!({
                "motion": {"t": "choice", "v": "slide"},
                "direction": {"t": "refs", "v": ["axis:x"]},
                "distance": {"t": "expr", "v": "70 mm"}
            }),
        ));
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert!(w.eligible, "{:?}", w.fallback_reason);
        assert_eq!(
            w.features_status["ms"]["status"], "ok",
            "{:?}",
            w.features_status["ms"]
        );
        assert_eq!(w.bodies.len(), 1, "the box is used up");
        let v = body_volume(&w.bodies[0]);
        assert!((v - (4800.0 - 40.0 * 6.0 * 4.0)).abs() < 1e-6, "slot: {v}");

        // A ball r = 3 inside a 40 × 30 × 10 block, slid 20 along x: it hollows out a capsule,
        // a cylinder 20 long and the two half balls, 4/3·πr³ + πr²·20.
        let mut feats = vec![
            ms_rect("sk_plate", "A", "plane:top", 0.0, 0.0, 40.0, 30.0),
            ms_extrude("plate", "B", "region:sk_plate:l1+l2+l3+l4", 10.0),
        ];
        feats.extend(ms_ball("C", [10.0, 15.0, 5.0], 3.0));
        feats.push(ms_sweep(
            "D",
            "ball",
            json!({
                "motion": {"t": "choice", "v": "slide"},
                "direction": {"t": "refs", "v": ["axis:x"]},
                "distance": {"t": "expr", "v": "20 mm"}
            }),
        ));
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert!(w.eligible, "{:?}", w.fallback_reason);
        assert_eq!(
            w.features_status["ball"]["status"], "ok",
            "{:?}",
            w.features_status["ball"]
        );
        assert_eq!(
            w.features_status["ms"]["status"], "ok",
            "{:?}",
            w.features_status["ms"]
        );
        assert_eq!(w.bodies.len(), 1);
        let v = body_volume(&w.bodies[0]);
        let want = 12000.0 - (4.0 / 3.0 * PI * 27.0 + PI * 9.0 * 20.0);
        assert!((v - want).abs() < 1e-3, "capsule: {v} vs {want}");

        // What the worker reports for it (the sphere-sweep faces make it a freeform body): the
        // centre stays the block's, and the inertia about it is the block's less the capsule's
        // (cylinder m·r²/2 and m(3r² + L²)/12; half balls 2/5·m·r² about their flat faces,
        // carried out to 10 + 3r/8).
        let t = Instant::now();
        let p = crate::worker::body_volume_props(&w.bodies[0].shape).unwrap();
        let took = t.elapsed();
        assert!(
            (p.mass() - want).abs() < 1e-9 * want,
            "volume {} vs {want}",
            p.mass()
        );
        let c = p.centre_of_mass();
        assert!(
            c.distance(&Pnt::new(20.0, 15.0, 5.0)) < 1e-9 * 40.0,
            "centre {c:?}"
        );
        let m = p.matrix_of_inertia().m;
        let (cyl, balls) = (9.0 * PI * 20.0, 36.0 * PI);
        let ixx = 1.0e6 - (cyl * 4.5 + 0.4 * balls * 9.0);
        let iyy_cap = cyl * (27.0 + 400.0) / 12.0
            + 0.4 * balls * 9.0
            + balls * (100.0 + 2.0 * 10.0 * 3.0 * 3.0 / 8.0);
        let want_m = [
            [ixx, 0.0, 0.0],
            [0.0, 1.7e6 - iyy_cap, 0.0],
            [0.0, 0.0, 2.5e6 - iyy_cap],
        ];
        for i in 0..3 {
            for j in 0..3 {
                assert!(
                    (m[i][j] - want_m[i][j]).abs() < 1e-9 * 2.5e6,
                    "inertia [{i}][{j}] {} vs {}",
                    m[i][j],
                    want_m[i][j]
                );
            }
        }
        // OCCT's own Gauss–Kronrod takes about a minute for the centre and inertia of this one
        assert!(took.as_secs_f64() < 2.0, "mass properties took {took:?}");
    }

    /// Volume, centre and inertia as the worker reports them (one Gauss–Kronrod pass at 1e-9).
    fn mass_of(b: &WorkerBody) -> occt_gprop::GProps {
        crate::worker::body_volume_props(&b.shape).unwrap()
    }

    fn feat(id: &str, order: &str, kind: &str, params: Value) -> (String, Value) {
        (
            id.to_string(),
            json!({"id": id, "name": id, "order": order, "kind": kind, "params": params}),
        )
    }

    #[test]
    fn ellipsoid_on_a_tilted_plane_and_at_a_point() {
        // 4/3·πabc whatever the plane; its centre where it is put, and the inertia about it
        // m(b² + c²)/5 along the plane's x.
        let (a, b, c) = (20.0, 10.0, 5.0);
        let m = 4.0 / 3.0 * PI * a * b * c;
        for (plane, centre, at) in [
            ("plane:top", None, [0.0, 0.0, 0.0]),
            ("frame:5,-3,7;0,0.6,0.8;1,0,0", None, [5.0, -3.0, 7.0]),
            ("plane:front", Some("spoint:sk_pt:p"), [4.0, -2.0, 0.0]),
        ] {
            let mut feats = vec![feat(
                "sk_pt",
                "A",
                "sketch",
                json!({
                    "plane": {"t": "refs", "v": ["plane:top"]},
                    "geometry": {"t": "json", "v": {"points": [{"id": "p", "x": 4.0, "y": -2.0}], "entities": []}}
                }),
            )];
            let mut params = json!({
                "plane": {"t": "refs", "v": [plane]},
                "a": {"t": "expr", "v": "20 mm"},
                "b": {"t": "expr", "v": "10 mm"},
                "c": {"t": "expr", "v": "5 mm"},
                "operation": {"t": "choice", "v": "new"}
            });
            if let Some(r) = centre {
                params["center"] = json!({"t": "refs", "v": [r]});
            }
            feats.push(feat("el", "B", "ellipsoid", params));
            let w = eval_studio_for_worker(&ms_kind(feats));
            assert!(w.eligible, "{:?}", w.fallback_reason);
            assert_eq!(
                w.features_status["el"]["status"], "ok",
                "{:?}",
                w.features_status["el"]
            );
            assert_eq!(w.bodies.len(), 1);
            let g = mass_of(&w.bodies[0]);
            assert!(
                (g.mass() - m).abs() < 1e-9 * m,
                "{plane}: {} vs {m}",
                g.mass()
            );
            let cg = g.centre_of_mass();
            assert!(
                cg.distance(&Pnt::new(at[0], at[1], at[2])) < 1e-8 * a,
                "{plane}: centre {cg:?}"
            );
            if plane == "plane:top" {
                let i = g.matrix_of_inertia().m;
                let want = [
                    m * (b * b + c * c) / 5.0,
                    m * (a * a + c * c) / 5.0,
                    m * (a * a + b * b) / 5.0,
                ];
                for k in 0..3 {
                    assert!(
                        (i[k][k] - want[k]).abs() < 1e-9 * want[2],
                        "I{k}{k} {} vs {}",
                        i[k][k],
                        want[k]
                    );
                }
            }
        }
    }

    #[test]
    fn transition_loft_square_to_round_is_the_hull_of_its_sections() {
        // A 20 × 20 square at z = 0 and a circle r = 5 over its centre at z = 30: the section at
        // height t is (1 − t)·square + t·disc, of area (1 − t)²·4s² + 2t(1 − t)·4s·r + t²·πr²,
        // so V = h(4s² + 4sr + πr²)/3 = 6000 + 250π (s = 10).
        let feats = vec![
            ms_rect("sk_sq", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
            ms_circle("sk_ci", "B", "frame:0,0,30;0,0,1;1,0,0", 10.0, 10.0, 5.0),
            feat(
                "tl",
                "C",
                "transition_loft",
                json!({
                    "profiles": {"t": "refs", "v": ["region:sk_sq:l1+l2+l3+l4", "region:sk_ci:c1"]},
                    "operation": {"t": "choice", "v": "new"}
                }),
            ),
        ];
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert!(w.eligible, "{:?}", w.fallback_reason);
        assert_eq!(
            w.features_status["tl"]["status"], "ok",
            "{:?}",
            w.features_status["tl"]
        );
        assert_eq!(w.bodies.len(), 1);
        let v = mass_of(&w.bodies[0]).mass();
        let want = 6000.0 + 250.0 * PI;
        assert!((v - want).abs() < 1e-9 * want, "{v} vs {want}");

        // A concave section is refused with the kernel's reason.
        let l_shape = feat(
            "sk_l",
            "A",
            "sketch",
            json!({
                "plane": {"t": "refs", "v": ["plane:top"]},
                "geometry": {"t": "json", "v": {
                    "points": [
                        {"id": "p0", "x": 0.0, "y": 0.0}, {"id": "p1", "x": 20.0, "y": 0.0},
                        {"id": "p2", "x": 20.0, "y": 10.0}, {"id": "p3", "x": 10.0, "y": 10.0},
                        {"id": "p4", "x": 10.0, "y": 20.0}, {"id": "p5", "x": 0.0, "y": 20.0}
                    ],
                    "entities": [
                        {"id": "l1", "type": "line", "p1": "p0", "p2": "p1"},
                        {"id": "l2", "type": "line", "p1": "p1", "p2": "p2"},
                        {"id": "l3", "type": "line", "p1": "p2", "p2": "p3"},
                        {"id": "l4", "type": "line", "p1": "p3", "p2": "p4"},
                        {"id": "l5", "type": "line", "p1": "p4", "p2": "p5"},
                        {"id": "l6", "type": "line", "p1": "p5", "p2": "p0"}
                    ]
                }}
            }),
        );
        let feats = vec![
            l_shape,
            ms_circle("sk_ci", "B", "frame:0,0,30;0,0,1;1,0,0", 10.0, 10.0, 5.0),
            feat(
                "tl",
                "C",
                "transition_loft",
                json!({
                    "profiles": {"t": "refs", "v": ["region:sk_l:l1+l2+l3+l4+l5+l6", "region:sk_ci:c1"]},
                    "operation": {"t": "choice", "v": "new"}
                }),
            ),
        ];
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert_eq!(w.features_status["tl"]["status"], "error");
        assert!(
            w.features_status["tl"]["message"]
                .as_str()
                .unwrap()
                .starts_with("transition loft: "),
            "{:?}",
            w.features_status["tl"]
        );
    }

    #[test]
    fn minkowski_sum_of_a_box_and_a_ball_rounds_it_by_the_radius() {
        // Steiner: V + S·r + M·r² + 4/3·πr³ with S = 2(ab + bc + ca), M = π(a + b + c).
        let (a, b, c, r) = (20.0, 10.0, 6.0, 2.0);
        let mut feats = vec![
            ms_rect("sk_box", "A", "plane:top", 0.0, 0.0, a, b),
            ms_extrude("box", "B", "region:sk_box:l1+l2+l3+l4", c),
        ];
        feats.extend(ms_ball("C", [0.0, 0.0, 0.0], r));
        feats.push(feat(
            "mk",
            "D",
            "minkowski_sum",
            json!({
                "body": {"t": "refs", "v": ["body:box"]},
                "with": {"t": "refs", "v": ["body:ball"]}
            }),
        ));
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert!(w.eligible, "{:?}", w.fallback_reason);
        assert_eq!(
            w.features_status["mk"]["status"], "ok",
            "{:?}",
            w.features_status["mk"]
        );
        assert_eq!(w.bodies.len(), 1, "the ball is used up");
        let g = mass_of(&w.bodies[0]);
        let want = a * b * c
            + 2.0 * r * (a * b + b * c + c * a)
            + PI * r * r * (a + b + c)
            + 4.0 / 3.0 * PI * r.powi(3);
        assert!(
            (g.mass() - want).abs() < 1e-9 * want,
            "{} vs {want}",
            g.mass()
        );
        let cg = g.centre_of_mass();
        assert!(
            cg.distance(&Pnt::new(a / 2.0, b / 2.0, c / 2.0)) < 1e-8 * a,
            "{cg:?}"
        );

        // A non-convex part (an L-shaped prism) is refused with the kernel's reason.
        let mut feats = vec![
            feat(
                "sk_l",
                "A",
                "sketch",
                json!({
                    "plane": {"t": "refs", "v": ["plane:top"]},
                    "geometry": {"t": "json", "v": {
                        "points": [
                            {"id": "p0", "x": 0.0, "y": 0.0}, {"id": "p1", "x": 20.0, "y": 0.0},
                            {"id": "p2", "x": 20.0, "y": 10.0}, {"id": "p3", "x": 10.0, "y": 10.0},
                            {"id": "p4", "x": 10.0, "y": 20.0}, {"id": "p5", "x": 0.0, "y": 20.0}
                        ],
                        "entities": [
                            {"id": "l1", "type": "line", "p1": "p0", "p2": "p1"},
                            {"id": "l2", "type": "line", "p1": "p1", "p2": "p2"},
                            {"id": "l3", "type": "line", "p1": "p2", "p2": "p3"},
                            {"id": "l4", "type": "line", "p1": "p3", "p2": "p4"},
                            {"id": "l5", "type": "line", "p1": "p4", "p2": "p5"},
                            {"id": "l6", "type": "line", "p1": "p5", "p2": "p0"}
                        ]
                    }}
                }),
            ),
            ms_extrude("box", "B", "region:sk_l:l1+l2+l3+l4+l5+l6", c),
        ];
        feats.extend(ms_ball("C", [0.0, 0.0, 30.0], r));
        feats.push(feat(
            "mk",
            "G",
            "minkowski_sum",
            json!({
                "body": {"t": "refs", "v": ["body:box"]},
                "with": {"t": "refs", "v": ["body:ball"]},
                "keep_with": {"t": "bool", "v": true}
            }),
        ));
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert_eq!(
            w.features_status["mk"]["status"], "error",
            "{:?}",
            w.features_status["mk"]
        );
        let msg = w.features_status["mk"]["message"].as_str().unwrap();
        assert!(msg.starts_with("Minkowski sum: "), "{msg}");
    }

    #[test]
    fn fillet_sections_remove_their_closed_form_area_along_the_edge() {
        // The top edge of a 20 × 20 × 10 box, 20 long, setback 2. Removed per unit length, the
        // area between the corner and the section: circular r²(1 − π/4); conic rho 0.5 (a
        // parabola) d²/6; curvature-continuous (the quartic Bézier) d²/10; elliptic d1·d2(1 − π/4);
        // a quadratic Bézier with its middle pole on the corner is the parabola again.
        let d = 2.0;
        for (section, extra, removed) in [
            ("circular", json!({}), d * d * (1.0 - PI / 4.0)),
            (
                "conic",
                json!({"rho": {"t": "expr", "v": "0.5"}}),
                d * d / 6.0,
            ),
            ("curvature", json!({}), d * d / 10.0),
            (
                "elliptic",
                json!({"setback2": {"t": "expr", "v": "4 mm"}}),
                d * 4.0 * (1.0 - PI / 4.0),
            ),
            (
                "bezier",
                json!({"poles": {"t": "text", "v": "1,0; 0,0; 0,1"}}),
                d * d / 6.0,
            ),
        ] {
            let mut params = json!({
                "edges": {"t": "refs", "v": ["edge:box.end|box.side.l2"]},
                "radius": {"t": "expr", "v": "2 mm"},
                "section": {"t": "choice", "v": section}
            });
            for (k, v) in extra.as_object().unwrap() {
                params[k] = v.clone();
            }
            let feats = vec![
                ms_rect("sk_box", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
                ms_extrude("box", "B", "region:sk_box:l1+l2+l3+l4", 10.0),
                feat("fil", "C", "fillet", params),
            ];
            let w = eval_studio_for_worker(&ms_kind(feats));
            assert_eq!(
                w.features_status["fil"]["status"], "ok",
                "{section}: {:?}",
                w.features_status["fil"]
            );
            let v = mass_of(&w.bodies[0]).mass();
            let want = 4000.0 - 20.0 * removed;
            assert!((v - want).abs() < 1e-7 * 4000.0, "{section}: {v} vs {want}");
        }
        // A conic rho outside (0, 1) is refused with the kernel's reason.
        let feats = vec![
            ms_rect("sk_box", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
            ms_extrude("box", "B", "region:sk_box:l1+l2+l3+l4", 10.0),
            feat(
                "fil",
                "C",
                "fillet",
                json!({
                    "edges": {"t": "refs", "v": ["edge:box.end|box.side.l2"]},
                    "radius": {"t": "expr", "v": "2 mm"},
                    "section": {"t": "choice", "v": "conic"},
                    "rho": {"t": "expr", "v": "1.5"}
                }),
            ),
        ];
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert_eq!(w.features_status["fil"]["status"], "error");
        assert!(
            w.features_status["fil"]["message"]
                .as_str()
                .unwrap()
                .contains("rho"),
            "{:?}",
            w.features_status["fil"]
        );
    }

    fn sk_poly(id: &str, order: &str, plane: &str, pts: &[(f64, f64)]) -> (String, Value) {
        let n = pts.len();
        (
            id.to_string(),
            json!({
                "id": id, "name": id, "order": order, "kind": "sketch",
                "params": {
                    "plane": {"t": "refs", "v": [plane]},
                    "geometry": {"t": "json", "v": {
                        "points": pts.iter().enumerate().map(|(i, (x, y))| json!({"id": format!("p{i}"), "x": x, "y": y})).collect::<Vec<_>>(),
                        "entities": (0..n).map(|i| json!({"id": format!("l{}", i + 1), "type": "line", "p1": format!("p{i}"), "p2": format!("p{}", (i + 1) % n)})).collect::<Vec<_>>()
                    }}
                }
            }),
        )
    }

    fn box_40_20_10() -> Vec<(String, Value)> {
        vec![
            ms_rect("sk_box", "A", "plane:top", 0.0, 0.0, 40.0, 20.0),
            ms_extrude("box", "B", "region:sk_box:l1+l2+l3+l4", 10.0),
        ]
    }

    fn part_volume(w: &WorkerStudioResult, id: &str) -> f64 {
        mass_of(
            w.bodies
                .iter()
                .find(|b| b.id == id)
                .unwrap_or_else(|| panic!("no part {id}")),
        )
        .mass()
    }

    #[test]
    fn variable_chamfer_removes_the_wedge_of_its_linear_setbacks() {
        // The top front edge of a 40 × 20 × 10 block. Square to the edge the chamfer cuts the
        // triangle of legs d1(t), d2(t), both linear from the edge's start to its end, so it
        // removes L ∫ d1 d2 / 2 dt: d1 1 → 3, d2 2 → 1 gives 40/2 · (2 + 3/2 − 2/3).
        let feats = |edges: Value| {
            let mut f = box_40_20_10();
            f.push(feat(
                "ch",
                "C",
                "chamfer",
                json!({
                    "edges": {"t": "refs", "v": edges},
                    "type": {"t": "choice", "v": "variable"},
                    "distance": {"t": "expr", "v": "1 mm"},
                    "distance_end": {"t": "expr", "v": "3 mm"},
                    "distance2": {"t": "expr", "v": "2 mm"},
                    "distance2_end": {"t": "expr", "v": "1 mm"}
                }),
            ));
            f
        };
        let w = eval_studio_for_worker(&ms_kind(feats(json!(["edge:box.end|box.side.l1"]))));
        assert_eq!(
            w.features_status["ch"]["status"], "ok",
            "{:?}",
            w.features_status["ch"]
        );
        let v = part_volume(&w, "box");
        let want = 8000.0 - 20.0 * (2.0 + 1.5 - 2.0 / 3.0);
        assert!((v - want).abs() < 1e-9 * 8000.0, "{v} vs {want}");
        // Two edges: one chamfer each.
        let w = eval_studio_for_worker(&ms_kind(feats(json!([
            "edge:box.end|box.side.l1",
            "edge:box.end|box.side.l3"
        ]))));
        assert_eq!(w.features_status["ch"]["status"], "error");
        assert!(
            w.features_status["ch"]["message"]
                .as_str()
                .unwrap()
                .contains("one edge"),
            "{:?}",
            w.features_status["ch"]
        );
    }

    #[test]
    fn loft_on_guides_follows_straight_and_circular_guides() {
        // A 20 × 20 square at z 0 and a 10 × 10 one at z 30 on four straight guides through their
        // corners: the frustum of a pyramid, 30/3 · (400 + 100 + 200).
        let r2 = std::f64::consts::SQRT_2;
        let diag = |id: &str, order: &str, n: &str, x: &str| {
            (
                id.to_string(),
                json!({
                    "id": id, "name": id, "order": order, "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": [format!("frame:0,0,0;{n};{x}")]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "a", "x": 10.0 * r2, "y": 0.0}, {"id": "b", "x": 5.0 * r2, "y": 30.0},
                                {"id": "c", "x": -10.0 * r2, "y": 0.0}, {"id": "d", "x": -5.0 * r2, "y": 30.0}
                            ],
                            "entities": [
                                {"id": "l1", "type": "line", "p1": "a", "p2": "b"},
                                {"id": "l2", "type": "line", "p1": "c", "p2": "d"}
                            ]
                        }}
                    }
                }),
            )
        };
        let h = 0.5f64.sqrt();
        let feats = vec![
            ms_rect("sk_a", "A", "plane:top", -10.0, -10.0, 10.0, 10.0),
            ms_rect(
                "sk_b",
                "B",
                "frame:0,0,30;0,0,1;1,0,0",
                -5.0,
                -5.0,
                5.0,
                5.0,
            ),
            diag(
                "sk_g1",
                "C",
                &format!("{h},{},0", -h),
                &format!("{h},{h},0"),
            ),
            diag(
                "sk_g2",
                "D",
                &format!("{h},{h},0"),
                &format!("{},{h},0", -h),
            ),
            feat(
                "lo",
                "E",
                "loft",
                json!({
                    "profiles": {"t": "refs", "v": ["region:sk_a:l1+l2+l3+l4", "region:sk_b:l1+l2+l3+l4"]},
                    "guides": {"t": "refs", "v": ["sline:sk_g1:l1", "sline:sk_g1:l2", "sline:sk_g2:l1", "sline:sk_g2:l2"]},
                    "operation": {"t": "choice", "v": "new"}
                }),
            ),
        ];
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert_eq!(
            w.features_status["lo"]["status"], "ok",
            "{:?}",
            w.features_status["lo"]
        );
        let v = part_volume(&w, "lo");
        assert!((v - 7000.0).abs() < 1e-9 * 7000.0, "frustum: {v}");

        // A 20 × 10 rectangle at z 0 and at z 30, its x sides carried on circular arcs bulging 3
        // out at mid-height: every horizontal section a rectangle 2x(z) × 10, so the volume is
        // 20 (10 · 30 + the arc's segment), the segment of chord 30 and sagitta 3 (radius 39).
        let arcs = |id: &str, order: &str, y: f64| {
            (
                id.to_string(),
                json!({
                    "id": id, "name": id, "order": order, "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": [format!("frame:0,{y},0;0,-1,0;1,0,0")]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "c1", "x": -26.0, "y": 15.0}, {"id": "s1", "x": 10.0, "y": 0.0}, {"id": "e1", "x": 10.0, "y": 30.0},
                                {"id": "c2", "x": 26.0, "y": 15.0}, {"id": "s2", "x": -10.0, "y": 30.0}, {"id": "e2", "x": -10.0, "y": 0.0}
                            ],
                            "entities": [
                                {"id": "a1", "type": "arc", "center": "c1", "start": "s1", "end": "e1"},
                                {"id": "a2", "type": "arc", "center": "c2", "start": "s2", "end": "e2"}
                            ]
                        }}
                    }
                }),
            )
        };
        let feats = vec![
            ms_rect("sk_a", "A", "plane:top", -10.0, -5.0, 10.0, 5.0),
            ms_rect(
                "sk_b",
                "B",
                "frame:0,0,30;0,0,1;1,0,0",
                -10.0,
                -5.0,
                10.0,
                5.0,
            ),
            arcs("sk_g1", "C", 5.0),
            arcs("sk_g2", "D", -5.0),
            feat(
                "lo",
                "E",
                "loft",
                json!({
                    "profiles": {"t": "refs", "v": ["region:sk_a:l1+l2+l3+l4", "region:sk_b:l1+l2+l3+l4"]},
                    "guides": {"t": "refs", "v": ["sline:sk_g1:a1", "sline:sk_g1:a2", "sline:sk_g2:a1", "sline:sk_g2:a2"]},
                    "operation": {"t": "choice", "v": "new"}
                }),
            ),
        ];
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert_eq!(
            w.features_status["lo"]["status"], "ok",
            "{:?}",
            w.features_status["lo"]
        );
        let v = part_volume(&w, "lo");
        let (r, chord) = (39.0f64, 30.0f64);
        let th = 2.0 * (chord / 2.0 / r).asin();
        let want = 20.0 * (10.0 * 30.0 + r * r * (th - th.sin()) / 2.0);
        assert!((v - want).abs() < 1e-7 * want, "arcs: {v} vs {want}");

        // A guide that misses the sections' corners is refused with the kernel's reason.
        let mut feats = vec![
            ms_rect("sk_a", "A", "plane:top", -10.0, -10.0, 10.0, 10.0),
            ms_rect(
                "sk_b",
                "B",
                "frame:0,0,30;0,0,1;1,0,0",
                -5.0,
                -5.0,
                5.0,
                5.0,
            ),
            sk_poly(
                "sk_g",
                "C",
                "frame:0,0,0;0,-1,0;1,0,0",
                &[(2.0, 0.0), (1.0, 30.0), (-1.0, 30.0)],
            ),
        ];
        feats.push(feat(
            "lo",
            "E",
            "loft",
            json!({
                "profiles": {"t": "refs", "v": ["region:sk_a:l1+l2+l3+l4", "region:sk_b:l1+l2+l3+l4"]},
                "guides": {"t": "refs", "v": ["sline:sk_g:l1"]},
                "operation": {"t": "choice", "v": "new"}
            }),
        ));
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert_eq!(
            w.features_status["lo"]["status"], "error",
            "{:?}",
            w.features_status["lo"]
        );
        assert!(
            w.features_status["lo"]["message"]
                .as_str()
                .unwrap()
                .starts_with("loft along guides"),
            "{:?}",
            w.features_status["lo"]
        );
    }

    #[test]
    fn shell_and_thicken_joins_and_the_closed_hollow() {
        let (a, b, c, r) = (40.0, 20.0, 10.0, 2.0);
        let run_shell = |outward: bool, join: &str, faces: Value| {
            let mut f = box_40_20_10();
            f.push(feat(
                "sh",
                "C",
                "shell",
                json!({
                    "faces": {"t": "refs", "v": faces},
                    "thickness": {"t": "expr", "v": "2 mm"},
                    "outward": {"t": "bool", "v": outward},
                    "join": {"t": "choice", "v": join},
                    "shell_rule": {"t": "json", "v": 2}
                }),
            ));
            let w = eval_studio_for_worker(&ms_kind(f));
            assert_eq!(
                w.features_status["sh"]["status"], "ok",
                "{join}: {:?}",
                w.features_status["sh"]
            );
            part_volume(&w, "box")
        };
        for (outward, join, faces, want) in [
            (
                true,
                "intersection",
                json!(["face:box.end"]),
                (a + 2.0 * r) * (b + 2.0 * r) * (c + r) - a * b * c,
            ),
            (
                true,
                "arc",
                json!(["face:box.end"]),
                a * b * r
                    + 2.0 * r * (a + b) * c
                    + PI * r * r * c
                    + PI * r * r * (a + b) / 2.0
                    + 2.0 / 3.0 * PI * r.powi(3),
            ),
            (
                false,
                "intersection",
                json!([]),
                a * b * c - 36.0 * 16.0 * 6.0,
            ),
            (
                true,
                "arc",
                json!([]),
                2.0 * r * (a * b + b * c + c * a)
                    + PI * r * r * (a + b + c)
                    + 4.0 / 3.0 * PI * r.powi(3),
            ),
        ] {
            let v = run_shell(outward, join, faces.clone());
            assert!(
                (v - want).abs() < 1e-7 * want,
                "shell {outward} {join} {faces}: {v} vs {want}"
            );
        }

        // Thicken the top and front faces (a sheet creased along the 40 edge) by 2: two slabs and
        // the corner along the crease, a square or a quarter disc.
        let slabs = (40.0 * 20.0 + 40.0 * 10.0) * r;
        for (join, want) in [
            ("intersection", slabs + r * r * a),
            ("arc", slabs + PI * r * r / 4.0 * a),
        ] {
            let mut f = box_40_20_10();
            f.push(feat(
                "th",
                "C",
                "thicken",
                json!({
                    "faces": {"t": "refs", "v": ["face:box.end", "face:box.side.l1"]},
                    "thickness": {"t": "expr", "v": "2 mm"},
                    "join": {"t": "choice", "v": join},
                    "operation": {"t": "choice", "v": "new"}
                }),
            ));
            let w = eval_studio_for_worker(&ms_kind(f));
            assert_eq!(
                w.features_status["th"]["status"], "ok",
                "{join}: {:?}",
                w.features_status["th"]
            );
            let v = part_volume(&w, "th");
            assert!(
                (v - want).abs() < 1e-7 * want,
                "thicken {join}: {v} vs {want}"
            );
        }

        // Refusals (neither kind is occt-rs only, so the rebuild declines with the reason): a
        // closed hollow whose wall leaves nothing inside, and a creased sheet thickened 12 into a block
        // 10 high.
        let mut f = box_40_20_10();
        f.push(feat(
            "sh",
            "C",
            "shell",
            json!({
                "faces": {"t": "refs", "v": []},
                "thickness": {"t": "expr", "v": "6 mm"},
                "join": {"t": "choice", "v": "intersection"},
                "shell_rule": {"t": "json", "v": 2}
            }),
        ));
        let w = eval_studio_for_worker(&ms_kind(f));
        assert!(!w.eligible);
        assert!(
            w.fallback_reason
                .as_deref()
                .unwrap()
                .contains("offset by the wall"),
            "{:?}",
            w.fallback_reason
        );
        // A shell saved before `shell_rule` with no faces removed is not a closed hollow: the
        // service builds what OCCT's thick solid gave it: the block's inner offset alone,
        // 36 × 16 × 6.
        let mut f = box_40_20_10();
        f.push(feat(
            "sh",
            "C",
            "shell",
            json!({
                "faces": {"t": "refs", "v": []},
                "thickness": {"t": "expr", "v": "2 mm"}
            }),
        ));
        let w = eval_studio_for_worker(&ms_kind(f));
        assert!(w.eligible, "{:?}", w.fallback_reason);
        assert_eq!(w.features_status["sh"]["status"], "ok");
        let v = part_volume(&w, "box");
        assert!((v - 3456.0).abs() < 1e-6 * 3456.0, "legacy shell: {v}");
        let mut f = box_40_20_10();
        f.push(feat(
            "th",
            "C",
            "thicken",
            json!({
                "faces": {"t": "refs", "v": ["face:box.end", "face:box.side.l1"]},
                "thickness": {"t": "expr", "v": "-12 mm"},
                "join": {"t": "choice", "v": "arc"},
                "operation": {"t": "choice", "v": "new"}
            }),
        ));
        let w = eval_studio_for_worker(&ms_kind(f));
        assert!(!w.eligible);
        assert!(
            w.fallback_reason
                .as_deref()
                .unwrap()
                .contains("offset by -12"),
            "{:?}",
            w.fallback_reason
        );
    }

    #[test]
    fn up_to_face_ends_on_a_cylinder_and_a_slope() {
        let sym = |id: &str, order: &str, region: &str| {
            feat(
                id,
                order,
                "extrude",
                json!({
                    "profiles": {"t": "refs", "v": [region]},
                    "operation": {"t": "choice", "v": "new"},
                    "end": {"t": "choice", "v": "symmetric"},
                    "depth": {"t": "expr", "v": "40 mm"}
                }),
            )
        };
        let post = |id: &str, order: &str, sk: &str, target: &str, rule: Option<i64>| {
            let mut p = json!({
                "profiles": {"t": "refs", "v": [format!("region:{sk}:c1")]},
                "operation": {"t": "choice", "v": "new"},
                "end": {"t": "choice", "v": "up_to_face"},
                "up_to": {"t": "refs", "v": [target]}
            });
            if let Some(r) = rule {
                p["up_to_rule"] = json!({"t": "json", "v": r});
            }
            feat(id, order, "extrude", p)
        };
        let base = || {
            vec![
                ms_circle("sk_cy", "A", "plane:front", 20.0, 30.0, 10.0),
                sym("cy", "B", "region:sk_cy:c1"),
                sk_poly(
                    "sk_w",
                    "C",
                    "plane:front",
                    &[(60.0, 20.0), (100.0, 40.0), (60.0, 40.0)],
                ),
                sym("we", "D", "region:sk_w:l1+l2+l3"),
                ms_circle("sk_p", "E", "plane:top", 20.0, 0.0, 3.0),
                ms_circle("sk_q", "F", "plane:top", 70.0, 0.0, 3.0),
            ]
        };
        // ∫∫ sqrt(100 − u²) over the disc of radius 3: u = 3 sin θ, trapezoid on a periodic integrand.
        let n = 400;
        let hh = PI / n as f64;
        let under: f64 = (0..n)
            .map(|i| {
                let th = -PI / 2.0 + (i as f64 + 0.5) * hh;
                18.0 * th.cos().powi(2) * (100.0 - (3.0 * th.sin()).powi(2)).sqrt() * hh
            })
            .sum();
        let area = PI * 9.0;
        let mut f = base();
        f.push(post("p1", "G", "sk_p", "face:cy.side.c1", Some(2)));
        f.push(post("p2", "H", "sk_q", "face:we.side.l1", Some(2)));
        let w = eval_studio_for_worker(&ms_kind(f));
        for id in ["p1", "p2"] {
            assert_eq!(
                w.features_status[id]["status"], "ok",
                "{id}: {:?}",
                w.features_status[id]
            );
        }
        let (v1, want1) = (part_volume(&w, "p1"), area * 30.0 - under);
        assert!(
            (v1 - want1).abs() < 1e-7 * want1,
            "under the cylinder: {v1} vs {want1}"
        );
        let (v2, want2) = (part_volume(&w, "p2"), area * 25.0);
        assert!(
            (v2 - want2).abs() < 1e-7 * want2,
            "under the slope: {v2} vs {want2}"
        );

        // Saved before the rule: the plane through the face's centre.
        let mut f = base();
        f.push(post("p1", "G", "sk_p", "face:cy.side.c1", None));
        f.push(post("p2", "H", "sk_q", "face:we.side.l1", None));
        let w = eval_studio_for_worker(&ms_kind(f));
        assert!((part_volume(&w, "p1") - area * 30.0).abs() < 1e-7 * area * 30.0);
        assert!((part_volume(&w, "p2") - area * 30.0).abs() < 1e-7 * area * 30.0);

        // A face that does not lie across the whole profile is refused.
        let mut f = base();
        f.push(ms_circle("sk_r", "G", "plane:top", 20.0, 0.0, 12.0));
        f.push(post("p3", "H", "sk_r", "face:cy.side.c1", Some(2)));
        let w = eval_studio_for_worker(&ms_kind(f));
        // (An extrude is not occt-rs only: the rebuild declines and OCCT gives its own refusal.)
        assert!(!w.eligible);
        assert!(
            w.fallback_reason
                .as_deref()
                .unwrap()
                .contains("whole profile"),
            "{:?}",
            w.fallback_reason
        );
    }

    /// A line 10 long along x from (10, 15) and the quarter circle of radius 10 tangent to it,
    /// turning left round (20, 25), in the plane z = 5.
    fn ms_line_arc_path(order: &str) -> (String, Value) {
        (
            "sk_path".to_string(),
            json!({
                "id": "sk_path", "name": "sk_path", "order": order, "kind": "sketch",
                "params": {
                    "plane": {"t": "refs", "v": ["frame:0,0,5;0,0,1;1,0,0"]},
                    "geometry": {"t": "json", "v": {
                        "points": [
                            {"id": "p0", "x": 10.0, "y": 15.0},
                            {"id": "p1", "x": 20.0, "y": 15.0},
                            {"id": "c", "x": 20.0, "y": 25.0},
                            {"id": "p2", "x": 30.0, "y": 25.0}
                        ],
                        "entities": [
                            {"id": "l1", "type": "line", "p1": "p0", "p2": "p1"},
                            {"id": "a1", "type": "arc", "center": "c", "start": "p1", "end": "p2"}
                        ]
                    }}
                }
            }),
        )
    }

    #[test]
    fn motion_sweep_carries_a_box_along_a_line_and_an_arc_following_it() {
        // The 4 × 4 × 4 box centred on the path's start slides 10 (4 × 4 × 14) and then turns a
        // quarter about the arc's centre (20, 25), its section 8…12 from it and ±2 across. A
        // circle of radius r meets the section in one arc below 12 and in two beyond (out to
        // √148), so the turn sweeps 4 [16 + π/4 (148 − 64) + E], E = ∫ 2r acos(12/r) dr over
        // [12, √148] = 148 atan(1/6) − 24. The two overlap in the box at the joint.
        let mut feats = vec![
            ms_rect("sk_plate", "A", "plane:top", 0.0, 0.0, 40.0, 40.0),
            ms_extrude("plate", "B", "region:sk_plate:l1+l2+l3+l4", 10.0),
            ms_rect(
                "sk_box",
                "C",
                "frame:0,0,3;0,0,1;1,0,0",
                8.0,
                13.0,
                12.0,
                17.0,
            ),
            ms_extrude("box", "D", "region:sk_box:l1+l2+l3+l4", 4.0),
        ];
        feats.push(ms_line_arc_path("E"));
        feats.push(ms_sweep(
            "F",
            "box",
            json!({
                "motion": {"t": "choice", "v": "path"},
                "path": {"t": "refs", "v": ["sline:sk_path:l1", "sline:sk_path:a1"]},
                "orientation": {"t": "choice", "v": "follow"}
            }),
        ));
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert!(w.eligible, "{:?}", w.fallback_reason);
        assert_eq!(
            w.features_status["ms"]["status"], "ok",
            "{:?}",
            w.features_status["ms"]
        );
        let e = 148.0 * (1.0f64 / 6.0).atan() - 24.0;
        let turned = 4.0 * (16.0 + PI / 4.0 * 84.0 + e);
        let want = 16000.0 - (224.0 + turned - 64.0);
        let v = part_volume(&w, "plate");
        assert!((v - want).abs() < 1e-6 * 16000.0, "{v} vs {want}");
    }

    #[test]
    fn motion_sweep_carries_a_ball_along_a_line_and_an_arc() {
        // Fixed: the ball r = 3 centred on the path's start rides the path itself: a tube of
        // length 10 + 10·π/2 with a half ball at each end, 9π·(10 + 5π) + 36π.
        // Follow: a ball 5 to the left of the path's start keeps 5 to the left of it, so it rides
        // a line of 10 and a quarter circle of radius 5: 9π·(10 + 2.5π) + 36π.
        for (follow, centre, len) in [
            (false, [10.0, 15.0, 5.0], 10.0 + 5.0 * PI),
            (true, [10.0, 20.0, 5.0], 10.0 + 2.5 * PI),
        ] {
            let mut feats = vec![
                ms_rect("sk_plate", "A", "plane:top", 0.0, 0.0, 40.0, 40.0),
                ms_extrude("plate", "B", "region:sk_plate:l1+l2+l3+l4", 10.0),
            ];
            feats.extend(ms_ball("C", centre, 3.0));
            feats.push(ms_line_arc_path("D"));
            feats.push(ms_sweep(
                "E",
                "ball",
                json!({
                    "motion": {"t": "choice", "v": "path"},
                    "path": {"t": "refs", "v": ["sline:sk_path:l1", "sline:sk_path:a1"]},
                    "orientation": {"t": "choice", "v": if follow { "follow" } else { "fixed" }}
                }),
            ));
            let w = eval_studio_for_worker(&ms_kind(feats));
            assert!(w.eligible, "{:?}", w.fallback_reason);
            assert_eq!(
                w.features_status["ms"]["status"], "ok",
                "follow {follow}: {:?}",
                w.features_status["ms"]
            );
            assert_eq!(w.bodies.len(), 1);
            let v = occt_gprop::volume_properties_eps(&w.bodies[0].shape, 1e-10, false, false)
                .unwrap()
                .0
                .mass();
            let want = 16000.0 - (9.0 * PI * len + 36.0 * PI);
            assert!(
                (v - want).abs() < 1e-6 * 16000.0,
                "follow {follow}: {v} vs {want}"
            );
        }
    }

    #[test]
    fn motion_sweep_follow_refuses_a_corner() {
        let mut feats = vec![
            ms_rect("sk_plate", "A", "plane:top", 0.0, 0.0, 40.0, 40.0),
            ms_extrude("plate", "B", "region:sk_plate:l1+l2+l3+l4", 10.0),
        ];
        feats.extend(ms_ball("C", [10.0, 15.0, 5.0], 3.0));
        feats.push(ms_rect(
            "sk_path",
            "D",
            "frame:0,0,5;0,0,1;1,0,0",
            10.0,
            15.0,
            30.0,
            30.0,
        ));
        feats.push(ms_sweep(
            "E",
            "ball",
            json!({
                "motion": {"t": "choice", "v": "path"},
                "path": {"t": "refs", "v": ["sline:sk_path:l1", "sline:sk_path:l2"]},
                "orientation": {"t": "choice", "v": "follow"}
            }),
        ));
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert!(w.eligible);
        assert_eq!(w.features_status["ms"]["status"], "error");
        let msg = w.features_status["ms"]["message"].as_str().unwrap();
        assert!(msg.contains("corner"), "{msg}");
    }

    #[test]
    fn revolve_up_to_face_ends_on_the_face_itself() {
        // A 4 × 4 square at x 10…14, z 0…4 turned about z towards +y. A block's face y = 5 is met
        // at θ = asin(5 / r): 4 ∫ r asin(5 / r) dr over [10, 14] = 4 [F(14) − F(10)],
        // F(r) = r²/2 asin(5/r) + 5/2 √(r² − 25). A cylinder r 8 standing at (0, 15) is met at
        // sin θ = (r² + 161) / 30r (Gauss–Legendre against the same integral).
        let base = |x1: f64| {
            vec![
                ms_rect(
                    "sk_blk",
                    "A",
                    "frame:0,0,-2;0,0,1;1,0,0",
                    0.0,
                    5.0,
                    x1,
                    15.0,
                ),
                ms_extrude("blk", "B", "region:sk_blk:l1+l2+l3+l4", 8.0),
                ms_circle("sk_cy", "C", "frame:0,0,-2;0,0,1;1,0,0", 0.0, 15.0, 8.0),
                ms_extrude("cy", "D", "region:sk_cy:c1", 8.0),
                ms_rect(
                    "sk_sq",
                    "E",
                    "frame:0,0,0;0,-1,0;1,0,0",
                    10.0,
                    0.0,
                    14.0,
                    4.0,
                ),
            ]
        };
        let rev = |target: &str| {
            feat(
                "rv",
                "F",
                "revolve",
                json!({
                    "profiles": {"t": "refs", "v": ["region:sk_sq:l1+l2+l3+l4"]},
                    "axis": {"t": "refs", "v": ["axis:z"]},
                    "operation": {"t": "choice", "v": "new"},
                    "end": {"t": "choice", "v": "up_to"},
                    "up_to": {"t": "refs", "v": [target]},
                    "up_to_rule": {"t": "json", "v": 2}
                }),
            )
        };
        let gl = |g: &dyn Fn(f64) -> f64, a: f64, b: f64| {
            let x = [0.0, 0.538_469_310_105_683_1, 0.906_179_845_938_664];
            let w = [
                0.568_888_888_888_888_9,
                0.478_628_670_499_366_5,
                0.236_926_885_056_189_1,
            ];
            let n = 64;
            let mut s = 0.0;
            for i in 0..n {
                let (lo, hi) = (
                    a + (b - a) * i as f64 / n as f64,
                    a + (b - a) * (i + 1) as f64 / n as f64,
                );
                let (m, h) = (0.5 * (lo + hi), 0.5 * (hi - lo));
                s += h * w[0] * g(m);
                for k in 1..3 {
                    s += h * w[k] * (g(m + h * x[k]) + g(m - h * x[k]));
                }
            }
            s
        };
        let big_f = |r: f64| r * r / 2.0 * (5.0 / r).asin() + 2.5 * (r * r - 25.0).sqrt();
        for (target, want) in [
            ("face:blk.side.l1", 4.0 * (big_f(14.0) - big_f(10.0))),
            (
                "face:cy.side.c1",
                4.0 * gl(
                    &|r: f64| r * ((r * r + 161.0) / (30.0 * r)).asin(),
                    10.0,
                    14.0,
                ),
            ),
        ] {
            let mut f = base(20.0);
            f.push(rev(target));
            let w = eval_studio_for_worker(&ms_kind(f));
            assert!(w.eligible, "{:?}", w.fallback_reason);
            assert_eq!(
                w.features_status["rv"]["status"], "ok",
                "{target}: {:?}",
                w.features_status["rv"]
            );
            let v = part_volume(&w, "rv");
            assert!(
                (v - want).abs() < 1e-7 * want,
                "up to {target}: {v} vs {want}"
            );
            let names = &w.bodies.iter().find(|b| b.id == "rv").unwrap().face_names;
            assert!(names.iter().any(|n| n == "rv.end"), "{names:?}");
        }
        // A face the profile's outer corners pass beside (the block only to x 10) is refused.
        let mut f = base(10.0);
        f.push(rev("face:blk.side.l1"));
        let w = eval_studio_for_worker(&ms_kind(f));
        let msg = format!("{:?} {:?}", w.fallback_reason, w.features_status.get("rv"));
        assert!(msg.contains("whole profile"), "{msg}");
    }

    #[test]
    fn two_turns_about_one_line_are_one_turn() {
        // A 4 × 4 box at (18…22, −2…2) turned 120° about z and back 30° about z: a 90° turn, two of
        // whose corners circle at the same radius (the envelope's planar trimming cannot split
        // those arcs; the steady route can). In the block x, y ∈ [8, 30] the box sweeps the
        // annulus 18 < r < √488 where x, y ≥ 8, times 4.
        let feats = vec![
            ms_rect("sk_plate", "A", "plane:top", 8.0, 8.0, 30.0, 30.0),
            ms_extrude("plate", "B", "region:sk_plate:l1+l2+l3+l4", 4.0),
            ms_rect(
                "sk_box",
                "C",
                "frame:0,0,-5;0,0,1;1,0,0",
                18.0,
                -2.0,
                22.0,
                2.0,
            ),
            ms_extrude("box", "D", "region:sk_box:l1+l2+l3+l4", 15.0),
            ms_sweep(
                "E",
                "box",
                json!({
                    "motion": {"t": "choice", "v": "two_turns"},
                    "axis": {"t": "refs", "v": ["axis:z"]},
                    "angle": {"t": "expr", "v": "120 deg"},
                    "axis2": {"t": "refs", "v": ["axis:z"]},
                    "angle2": {"t": "expr", "v": "30 deg"}
                }),
            ),
        ];
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert!(w.eligible, "{:?}", w.fallback_reason);
        assert_eq!(
            w.features_status["ms"]["status"], "ok",
            "{:?}",
            w.features_status["ms"]
        );
        let f = |r: f64| r * r / 2.0 * (8.0 / r).asin() + 4.0 * (r * r - 64.0).sqrt();
        let (r0, r1) = (18.0f64, 488.0f64.sqrt());
        let area = PI / 4.0 * (r1 * r1 - r0 * r0) - 2.0 * (f(r1) - f(r0));
        let want = 484.0 * 4.0 - area * 4.0;
        let plate = w.bodies.iter().find(|b| b.id == "plate").expect("plate");
        let v = mass_of(plate).mass();
        assert!((v - want).abs() < 1e-6 * want, "{v} vs {want}");
        // Turns that cancel move nothing: refused with the reason, not swept as a point motion.
        let feats = vec![
            ms_rect("sk_plate", "A", "plane:top", 8.0, 8.0, 30.0, 30.0),
            ms_extrude("plate", "B", "region:sk_plate:l1+l2+l3+l4", 4.0),
            ms_rect(
                "sk_box",
                "C",
                "frame:0,0,-5;0,0,1;1,0,0",
                18.0,
                -2.0,
                22.0,
                2.0,
            ),
            ms_extrude("box", "D", "region:sk_box:l1+l2+l3+l4", 15.0),
            ms_sweep(
                "E",
                "box",
                json!({
                    "motion": {"t": "choice", "v": "two_turns"},
                    "axis": {"t": "refs", "v": ["axis:z"]},
                    "angle": {"t": "expr", "v": "30 deg"},
                    "axis2": {"t": "refs", "v": ["axis:z"]},
                    "angle2": {"t": "expr", "v": "30 deg"}
                }),
            ),
        ];
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert_eq!(w.features_status["ms"]["status"], "error");
        let msg = w.features_status["ms"]["message"].as_str().unwrap();
        assert!(msg.contains("cancel"), "{msg}");
    }

    #[test]
    fn motion_sweep_turns_a_pin_through_a_block_and_keeps_it() {
        // A block x, y ∈ [8, 30] (z 0 to 4) and a pin r = 3 standing at (20, 0), turned 90° about
        // z: it starts and ends clear of the block, so the block loses the annulus 17 < r < 23
        // where x, y ≥ 8, i.e. ∫ r·(π/2 − 2·asin(8/r)) dr over [17, 23], times 4.
        let feats = vec![
            ms_rect("sk_plate", "A", "plane:top", 8.0, 8.0, 30.0, 30.0),
            ms_extrude("plate", "B", "region:sk_plate:l1+l2+l3+l4", 4.0),
            ms_circle("sk_pin", "C", "frame:0,0,-5;0,0,1;1,0,0", 20.0, 0.0, 3.0),
            ms_extrude("pin", "D", "region:sk_pin:c1", 15.0),
            ms_sweep(
                "E",
                "pin",
                json!({
                    "motion": {"t": "choice", "v": "turn"},
                    "axis": {"t": "refs", "v": ["axis:z"]},
                    "angle": {"t": "expr", "v": "90 deg"},
                    "keep_tool": {"t": "bool", "v": true}
                }),
            ),
        ];
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert!(w.eligible, "{:?}", w.fallback_reason);
        assert_eq!(
            w.features_status["ms"]["status"], "ok",
            "{:?}",
            w.features_status["ms"]
        );
        assert_eq!(w.bodies.len(), 2, "the pin is kept");
        // ∫ r·asin(a/r) dr = r²/2·asin(a/r) + a/2·√(r² − a²)
        let f = |r: f64| r * r / 2.0 * (8.0 / r).asin() + 4.0 * (r * r - 64.0).sqrt();
        let area = PI / 4.0 * (23.0f64.powi(2) - 17.0f64.powi(2)) - 2.0 * (f(23.0) - f(17.0));
        let want = 484.0 * 4.0 - area * 4.0;
        let plate = w.bodies.iter().find(|b| b.id == "plate").expect("plate");
        // The cut's walls come from the envelope as B-spline faces: the body's own volume
        // (`body_volume_props`, adaptive there), not the fixed rule, which is 3e-5 off on them.
        assert!(
            (mass_of(plate).mass() - want).abs() < 1e-6,
            "{} vs {want}",
            mass_of(plate).mass()
        );
        let pin = w.bodies.iter().find(|b| b.id == "pin").expect("pin");
        assert!(
            (body_volume(pin) - 9.0 * PI * 15.0).abs() < 1e-6,
            "the pin is not cut"
        );
    }

    #[test]
    fn a_failing_motion_sweep_reports_the_kernels_reason_on_the_feature() {
        let mut feats = plate_and_tool(ms_rect(
            "sk_box",
            "C",
            "frame:0,0,-5;0,0,1;1,0,0",
            -20.0,
            12.0,
            -10.0,
            18.0,
        ));
        feats.push(ms_extrude("box", "D", "region:sk_box:l1+l2+l3+l4", 15.0));
        feats.push(ms_sweep(
            "E",
            "box",
            json!({
                "motion": {"t": "choice", "v": "path"},
                "path": {"t": "refs", "v": []}
            }),
        ));
        feats.push(ms_rect("sk_after", "F", "plane:top", 1.0, 1.0, 2.0, 2.0));
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert!(
            w.eligible,
            "an occt-rs-only failure is not a reason to fall back: {:?}",
            w.fallback_reason
        );
        assert_eq!(w.features_status["ms"]["status"], "error");
        let msg = w.features_status["ms"]["message"].as_str().unwrap();
        assert!(msg.contains("pick the path"), "{msg}");
        assert_eq!(w.features_status["sk_after"]["status"], "error");
        assert!(w.features_status["sk_after"]["message"]
            .as_str()
            .unwrap()
            .contains("stopped at `ms`"));
        // the bodies are those before the failing feature
        assert_eq!(w.bodies.len(), 2);

        // A kernel refusal (a zero slide) comes back word for word.
        let mut feats = plate_and_tool(ms_rect(
            "sk_box",
            "C",
            "frame:0,0,-5;0,0,1;1,0,0",
            -20.0,
            12.0,
            -10.0,
            18.0,
        ));
        feats.push(ms_extrude("box", "D", "region:sk_box:l1+l2+l3+l4", 15.0));
        feats.push(ms_sweep(
            "E",
            "box",
            json!({
                "motion": {"t": "choice", "v": "slide"},
                "direction": {"t": "refs", "v": ["axis:x"]},
                "distance": {"t": "expr", "v": "0 mm"}
            }),
        ));
        let w = eval_studio_for_worker(&ms_kind(feats));
        assert!(w.eligible);
        assert_eq!(w.features_status["ms"]["status"], "error");
        assert!(w.features_status["ms"]["message"]
            .as_str()
            .unwrap()
            .contains("distance"));
    }
    #[test]
    fn annular_region_and_start_end_arc_extrude() {
        let doc = studio_doc(json!({
            "sk_ring": {
                "id": "sk_ring", "name": "Ring", "order": "A", "kind": "sketch",
                "params": {
                    "plane": {"t": "refs", "v": ["plane:top"]},
                    "geometry": {"t": "json", "v": {
                        "points": [{"id": "c", "x": 0.0, "y": 0.0}],
                        "entities": [
                            {"id": "od", "type": "circle", "center": "c", "r": 10.0},
                            {"id": "id", "type": "circle", "center": "c", "r": 5.0}
                        ]
                    }}
                }
            },
            "ex_ring": {
                "id": "ex_ring", "name": "RingPad", "order": "B", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "8 mm"},
                    "operation": {"t": "choice", "v": "new"},
                    "profiles": {"t": "refs", "v": ["region:sk_ring:od-id"]}
                }
            },
            "sk_arc": {
                "id": "sk_arc", "name": "Arc", "order": "C", "kind": "sketch",
                "params": {
                    "plane": {"t": "refs", "v": ["frame:30,0,0;0,0,1;1,0,0"]},
                    "geometry": {"t": "json", "v": {
                        "points": [
                            {"id": "c", "x": 0.0, "y": 0.0},
                            {"id": "s", "x": 6.0, "y": 0.0},
                            {"id": "e", "x": -6.0, "y": 0.0}
                        ],
                        "entities": [
                            {"id": "a1", "type": "arc", "center": "c", "start": "s", "end": "e"},
                            {"id": "l1", "type": "line", "p1": "e", "p2": "s"}
                        ]
                    }}
                }
            },
            "ex_arc": {
                "id": "ex_arc", "name": "ArcPad", "order": "D", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "4 mm"},
                    "operation": {"t": "choice", "v": "new"},
                    "profiles": {"t": "refs", "v": []}
                }
            }
        }));
        let rep = eval_document_value("ring_arc.json", &doc, false);
        let st = &rep.studios[0];
        for f in &st.features {
            assert_eq!(f.outcome, FeatureOutcome::Ok, "feature {} failed: {:?}", f.id, f.outcome);
        }
        assert_eq!(st.bodies.len(), 2);
        let ring_vol = st.bodies.iter().find(|b| b.id == "ex_ring").unwrap().metrics.volume.unwrap();
        let expected_ring = PI * (100.0 - 25.0) * 8.0;
        assert!((ring_vol - expected_ring).abs() < 1e-2, "ring vol {ring_vol} != {expected_ring}");

        let arc_vol = st.bodies.iter().find(|b| b.id == "ex_arc").unwrap().metrics.volume.unwrap();
        let expected_arc = 0.5 * PI * 36.0 * 4.0;
        assert!((arc_vol - expected_arc).abs() < 1e-2, "arc vol {arc_vol} != {expected_arc}");
    }

    #[test]
    fn sketch_on_face_chains_and_named_edge_fillet_chamfer_and_shell() {
        // Base 20x20x10 box -> boss on face:ex1.end -> boss on face:ex1.side.l1
        // -> fillet named edge:ex1.end|ex1.side.l2 -> chamfer named edge:ex1.end|ex1.side.l3
        let doc = studio_doc(json!({
            "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
            "ex1": {
                "id": "ex1", "name": "Base", "order": "B", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "10 mm"},
                    "operation": {"t": "choice", "v": "new"},
                    "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                }
            },
            "sk_top": rect_sketch("sk_top", "C", "face:ex1.end", -4.0, -4.0, 4.0, 4.0),
            "ex_top": {
                "id": "ex_top", "name": "TopBoss", "order": "D", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "5 mm"},
                    "operation": {"t": "choice", "v": "add"},
                    "profiles": {"t": "refs", "v": ["region:sk_top:l1+l2+l3+l4"]}
                }
            },
            "sk_side": rect_sketch("sk_side", "E", "face:ex1.side.l1", -3.0, -2.0, 3.0, 2.0),
            "ex_side": {
                "id": "ex_side", "name": "SideBoss", "order": "F", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "4 mm"},
                    "operation": {"t": "choice", "v": "add"},
                    "profiles": {"t": "refs", "v": ["region:sk_side:l1+l2+l3+l4"]}
                }
            }
        }));
        let rep = eval_document_value("face_chain.json", &doc, false);
        let st = &rep.studios[0];
        for f in &st.features {
            assert_eq!(f.outcome, FeatureOutcome::Ok, "feature {} failed: {:?}", f.id, f.outcome);
        }
        // Base 4000 + TopBoss 320 + SideBoss 96 = 4416
        let vol = st.bodies[0].metrics.volume.unwrap();
        assert!((vol - 4416.0).abs() < 1e-2, "unexpected boss chain volume {vol} != 4416");

        // Named edge fillet (`edge:ex1.end|ex1.side.l2`) on a single box edge
        let fil_doc = studio_doc(json!({
            "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
            "ex1": {
                "id": "ex1", "name": "Box", "order": "B", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "10 mm"},
                    "operation": {"t": "choice", "v": "new"},
                    "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                }
            },
            "fil1": {
                "id": "fil1", "name": "EdgeFillet", "order": "C", "kind": "fillet",
                "params": {
                    "edges": {"t": "refs", "v": ["edge:ex1.end|ex1.side.l2"]},
                    "radius": {"t": "expr", "v": "2.0 mm"}
                }
            }
        }));
        let frep = eval_document_value("fillet_named.json", &fil_doc, false);
        for f in &frep.studios[0].features {
            assert_eq!(f.outcome, FeatureOutcome::Ok, "feature {} failed: {:?}", f.id, f.outcome);
        }
        let fvol = frep.studios[0].bodies[0].metrics.volume.unwrap();
        let expected_fillet = 4000.0 - (4.0 - PI) * 20.0;
        assert!((fvol - expected_fillet).abs() < 0.1, "named fillet vol {fvol} != {expected_fillet}");

        // Two-distance chamfer on named edge + Plane feature methods (angled offset, mid, normal)
        let pl_doc = studio_doc(json!({
            "pl_ang": {
                "id": "pl_ang", "name": "Tilted", "order": "A", "kind": "plane",
                "params": {
                    "method": {"t": "choice", "v": "offset"},
                    "reference": {"t": "refs", "v": ["plane:top"]},
                    "offset": {"t": "expr", "v": "10 mm"},
                    "angle": {"t": "expr", "v": "30 deg"},
                    "plane_rule": {"t": "json", "v": 2}
                }
            },
            "pl_off": {
                "id": "pl_off", "name": "Top20", "order": "B", "kind": "plane",
                "params": {
                    "reference": {"t": "refs", "v": ["plane:top"]},
                    "offset": {"t": "expr", "v": "20 mm"}
                }
            },
            "pl_mid": {
                "id": "pl_mid", "name": "Mid", "order": "C", "kind": "plane",
                "params": {
                    "method": {"t": "choice", "v": "mid"},
                    "sides": {"t": "refs", "v": ["plane:top", "feature:pl_off"]}
                }
            },
            "sk1": rect_sketch("sk1", "D", "feature:pl_mid", 0.0, 0.0, 20.0, 20.0),
            "ex1": {
                "id": "ex1", "name": "Box", "order": "E", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "10 mm"},
                    "end": {"t": "choice", "v": "symmetric"},
                    "operation": {"t": "choice", "v": "new"},
                    "profiles": {"t": "refs", "v": ["sketch:sk1"]}
                }
            },
            "ch_two": {
                "id": "ch_two", "name": "TwoDist", "order": "F", "kind": "chamfer",
                "params": {
                    "edges": {"t": "refs", "v": ["edge:ex1.end|ex1.side.l1"]},
                    "type": {"t": "choice", "v": "two"},
                    "distance": {"t": "expr", "v": "1.0 mm"},
                    "distance2": {"t": "expr", "v": "2.0 mm"}
                }
            }
        }));
        let plrep = eval_document_value("planes_chamfer.json", &pl_doc, false);
        for f in &plrep.studios[0].features {
            assert_eq!(f.outcome, FeatureOutcome::Ok, "feature {} failed: {:?}", f.id, f.outcome);
        }
        // Symmetric box 20x20x10 = 4000 minus 1x2x20/2 = 20 -> 3980
        let pvol = plrep.studios[0].bodies[0].metrics.volume.unwrap();
        assert!((pvol - 3980.0).abs() < 1e-2, "two-dist chamfer vol {pvol} != 3980");

        // Shell with named face removal (`face:ex1.end`)
        let sh_doc = studio_doc(json!({
            "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
            "ex1": {
                "id": "ex1", "name": "Box", "order": "B", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "10 mm"},
                    "operation": {"t": "choice", "v": "new"},
                    "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                }
            },
            "sh1": {
                "id": "sh1", "name": "Shell", "order": "C", "kind": "shell",
                "params": {
                    "faces": {"t": "refs", "v": ["face:ex1.end"]},
                    "thickness": {"t": "expr", "v": "2 mm"},
                    "outward": {"t": "bool", "v": false}
                }
            }
        }));
        let srep = eval_document_value("shell_named.json", &sh_doc, false);
        assert_eq!(srep.studios[0].features[2].outcome, FeatureOutcome::Ok);
        let svol = srep.studios[0].bodies[0].metrics.volume.unwrap();
        // Outer 20x20x10 = 4000, inner cavity 16x16x8 = 2048 -> shell = 1952
        assert!((svol - 1952.0).abs() < 1e-2, "shell vol {svol} != 1952");
    }

    #[test]
    fn hole_simple_counterbore_and_countersink() {
        let doc = studio_doc(json!({
            "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 60.0, 20.0),
            "ex1": {
                "id": "ex1", "name": "Plate", "order": "B", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "12 mm"},
                    "operation": {"t": "choice", "v": "new"},
                    "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                }
            },
            "sk_pts": {
                "id": "sk_pts", "name": "Pts", "order": "C", "kind": "sketch",
                "params": {
                    "plane": {"t": "refs", "v": ["face:ex1.end"]},
                    "geometry": {"t": "json", "v": {
                        "points": [
                            {"id": "h1", "x": -18.0, "y": 0.0},
                            {"id": "h2", "x": 0.0, "y": 0.0},
                            {"id": "h3", "x": 18.0, "y": 0.0}
                        ],
                        "entities": []
                    }}
                }
            },
            "hole_simple": {
                "id": "hole_simple", "name": "Simple", "order": "D", "kind": "hole",
                "params": {
                    "points": {"t": "refs", "v": ["spoint:sk_pts:h1"]},
                    "type": {"t": "choice", "v": "drilled"},
                    "style": {"t": "choice", "v": "simple"},
                    "diameter": {"t": "expr", "v": "6 mm"},
                    "end": {"t": "choice", "v": "through_all"}
                }
            },
            "hole_cbore": {
                "id": "hole_cbore", "name": "CBore", "order": "E", "kind": "hole",
                "params": {
                    "points": {"t": "refs", "v": ["spoint:sk_pts:h2"]},
                    "type": {"t": "choice", "v": "drilled"},
                    "style": {"t": "choice", "v": "counterbore"},
                    "diameter": {"t": "expr", "v": "4 mm"},
                    "cbore_diameter": {"t": "expr", "v": "8 mm"},
                    "cbore_depth": {"t": "expr", "v": "4 mm"},
                    "end": {"t": "choice", "v": "through_all"}
                }
            },
            "hole_csink": {
                "id": "hole_csink", "name": "CSink", "order": "F", "kind": "hole",
                "params": {
                    "points": {"t": "refs", "v": ["spoint:sk_pts:h3"]},
                    "type": {"t": "choice", "v": "drilled"},
                    "style": {"t": "choice", "v": "countersink"},
                    "diameter": {"t": "expr", "v": "4 mm"},
                    "csink_diameter": {"t": "expr", "v": "8 mm"},
                    "csink_angle": {"t": "expr", "v": "90 deg"},
                    "end": {"t": "choice", "v": "blind"},
                    "depth": {"t": "expr", "v": "8 mm"}
                }
            }
        }));
        let rep = eval_document_value("holes.json", &doc, false);
        let st = &rep.studios[0];
        for f in &st.features {
            assert_eq!(f.outcome, FeatureOutcome::Ok, "feature {} failed: {:?}", f.id, f.outcome);
        }
        let vol = st.bodies[0].metrics.volume.unwrap();
        let v_plate = 60.0 * 20.0 * 12.0;
        let v_h1 = PI * 9.0 * 12.0;
        let v_h2 = PI * 4.0 * 8.0 + PI * 16.0 * 4.0;
        // Countersink: frustum height = (8-4)/2 / tan(45°) = 2 mm; frustum vol = PI*h/3*(R^2+R*r+r^2) = PI*2/3*(16+8+4)
        // Plus default 118° blind drill tip at bottom: h_tip = r / tan(59°), vol = (1/3)*PI*r^2*h_tip.
        let v_cs_cone = PI * 2.0 / 3.0 * (16.0 + 8.0 + 4.0);
        let tip_h = 2.0 / 59.0_f64.to_radians().tan();
        let v_tip = (1.0 / 3.0) * PI * 4.0 * tip_h;
        let v_h3 = v_cs_cone + PI * 4.0 * 6.0 + v_tip;
        let expected = v_plate - v_h1 - v_h2 - v_h3;
        assert!((vol - expected).abs() < 0.5, "holes vol {vol} != {expected}");
    }

    #[test]
    fn boolean_transform_patterns_mirror_loft_and_extrude_intersect() {
        // 1. Boolean + Transform + Extrude Intersect + Through All
        let doc = studio_doc(json!({
            "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
            "ex1": {
                "id": "ex1", "name": "B1", "order": "B", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "10 mm"},
                    "operation": {"t": "choice", "v": "new"},
                    "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                }
            },
            "tr1": {
                "id": "tr1", "name": "CopyMove", "order": "C", "kind": "transform",
                "params": {
                    "bodies": {"t": "refs", "v": ["body:ex1"]},
                    "dx": {"t": "expr", "v": "10 mm"},
                    "copy": {"t": "bool", "v": true}
                }
            },
            "bool1": {
                "id": "bool1", "name": "Union", "order": "D", "kind": "boolean",
                "params": {
                    "operation": {"t": "choice", "v": "union"},
                    "targets": {"t": "refs", "v": ["body:ex1", "body:tr1.0"]}
                }
            },
            "sk_int": rect_sketch("sk_int", "E", "plane:top", 5.0, 0.0, 25.0, 10.0),
            "ex_int": {
                "id": "ex_int", "name": "Intersect", "order": "F", "kind": "extrude",
                "params": {
                    "end": {"t": "choice", "v": "through_all"},
                    "operation": {"t": "choice", "v": "intersect"},
                    "profiles": {"t": "refs", "v": ["region:sk_int:l1+l2+l3+l4"]},
                    "merge_scope": {"t": "refs", "v": ["body:ex1"]}
                }
            }
        }));
        let rep = eval_document_value("bool_xform.json", &doc, false);
        let st = &rep.studios[0];
        for f in &st.features {
            assert_eq!(f.outcome, FeatureOutcome::Ok, "feature {} failed: {:?}", f.id, f.outcome);
        }
        assert_eq!(st.bodies.len(), 1);
        // Union is [0..30]x[0..20]x[0..10], intersect with [5..25]x[0..10] -> 20x10x10 = 2000
        let vol = st.bodies[0].metrics.volume.unwrap();
        assert!((vol - 2000.0).abs() < 1e-2, "intersect vol {vol} != 2000");

        // 2. Circular pattern + Linear pattern + Mirror
        let pdoc = studio_doc(json!({
            "sk1": rect_sketch("sk1", "A", "plane:top", 10.0, -2.0, 14.0, 2.0),
            "ex1": {
                "id": "ex1", "name": "Lug", "order": "B", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "5 mm"},
                    "operation": {"t": "choice", "v": "new"},
                    "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                }
            },
            "cpat": {
                "id": "cpat", "name": "CircPat", "order": "C", "kind": "circular_pattern",
                "params": {
                    "targets": {"t": "refs", "v": ["body:ex1"]},
                    "axis": {"t": "refs", "v": ["axis:z"]},
                    "count": {"t": "expr", "v": "4"},
                    "equal_spacing": {"t": "bool", "v": true},
                    "angle": {"t": "expr", "v": "360 deg"}
                }
            },
            "lpat": {
                "id": "lpat", "name": "LinPat", "order": "D", "kind": "linear_pattern",
                "params": {
                    "targets": {"t": "refs", "v": ["body:ex1"]},
                    "direction": {"t": "refs", "v": ["axis:z"]},
                    "count": {"t": "expr", "v": "2"},
                    "spacing": {"t": "expr", "v": "10 mm"}
                }
            },
            "mir": {
                "id": "mir", "name": "Mirror", "order": "E", "kind": "mirror",
                "params": {
                    "targets": {"t": "refs", "v": ["body:ex1"]},
                    "plane": {"t": "refs", "v": ["plane:top"]}
                }
            }
        }));
        let prep = eval_document_value("patterns.json", &pdoc, false);
        let pst = &prep.studios[0];
        for f in &pst.features {
            assert_eq!(f.outcome, FeatureOutcome::Ok, "feature {} failed: {:?}", f.id, f.outcome);
        }
        // 1 orig + 3 circular + 1 linear + 1 mirrored = 6 bodies, each volume 80
        assert_eq!(pst.bodies.len(), 6);
        for b in &pst.bodies {
            let v = b.metrics.volume.unwrap();
            assert!((v - 80.0).abs() < 1e-2, "body {} vol {v} != 80", b.id);
        }

        // 3. Loft between two offset squares (frustum)
        let ldoc = studio_doc(json!({
            "pl2": {
                "id": "pl2", "name": "TopOff", "order": "A", "kind": "plane",
                "params": {
                    "reference": {"t": "refs", "v": ["plane:top"]},
                    "offset": {"t": "expr", "v": "12 mm"}
                }
            },
            "sk1": rect_sketch("sk1", "B", "plane:top", -10.0, -10.0, 10.0, 10.0),
            "sk2": rect_sketch("sk2", "C", "feature:pl2", -5.0, -5.0, 5.0, 5.0),
            "lf": {
                "id": "lf", "name": "Frustum", "order": "D", "kind": "loft",
                "params": {
                    "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4", "region:sk2:l1+l2+l3+l4"]},
                    "solid": {"t": "bool", "v": true},
                    "ruled": {"t": "bool", "v": true}
                }
            }
        }));
        let lrep = eval_document_value("loft.json", &ldoc, false);
        let lst = &lrep.studios[0];
        for f in &lst.features {
            assert_eq!(f.outcome, FeatureOutcome::Ok, "feature {} failed: {:?}", f.id, f.outcome);
        }
        // Frustum of 20x20 to 10x10 height 12: h/3*(400 + 200 + 100) = 4*700 = 2800
        let lvol = lst.bodies[0].metrics.volume.unwrap();
        assert!((lvol - 2800.0).abs() < 1.0, "loft vol {lvol} != 2800");
    }

    #[test]
    fn revolve_full_and_partial_and_remove() {
        // Revolve a 5x10 rectangle offset R=[10, 15], Z=[0, 10] around Z axis (360° -> tube)
        // Expected volume = pi * (15^2 - 10^2) * 10 = pi * 1250 ≈ 3926.9908
        let doc = studio_doc(json!({
            "sk1": rect_sketch("sk1", "A", "plane:front", 10.0, 0.0, 15.0, 10.0),
            "rev1": {
                "id": "rev1", "name": "Tube", "order": "B", "kind": "revolve",
                "params": {
                    "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]},
                    "axis": {"t": "refs", "v": ["axis:z"]},
                    "end": {"t": "choice", "v": "full"},
                    "operation": {"t": "choice", "v": "new"}
                }
            },
            // Cut a 90° sector from the tube (R=[9, 16], Z=[-1, 11]) -> remaining 3/4 volume
            "sk2": rect_sketch("sk2", "C", "plane:front", 9.0, -1.0, 16.0, 11.0),
            "rev2": {
                "id": "rev2", "name": "Cut90", "order": "D", "kind": "revolve",
                "params": {
                    "profiles": {"t": "refs", "v": ["region:sk2:l1+l2+l3+l4"]},
                    "axis": {"t": "refs", "v": ["axis:z"]},
                    "end": {"t": "choice", "v": "blind"},
                    "angle": {"t": "expr", "v": "90 deg"},
                    "operation": {"t": "choice", "v": "remove"}
                }
            }
        }));
        let rep = eval_document_value("revolve.json", &doc, false);
        let st = &rep.studios[0];
        for f in &st.features {
            assert_eq!(f.outcome, FeatureOutcome::Ok, "feature {} failed: {:?}", f.id, f.outcome);
        }
        assert_eq!(st.bodies.len(), 1);
        let expected = std::f64::consts::PI * (15.0_f64.powi(2) - 10.0_f64.powi(2)) * 10.0 * 0.75;
        let vol = st.bodies[0].metrics.volume.unwrap();
        assert!(
            (vol - expected).abs() / expected < 1e-4,
            "revolve vol {vol} != expected {expected}"
        );
        assert_eq!(st.bodies[0].metrics.valid, Some(true));
    }

    #[test]
    fn t_junction_solved_sketches_extrudes_both_split_subregions() {
        // 40x20 rectangle (l1..l4) with a T-junction interior divider line l5 at x=15:
        // raw l1 (0..40) and l3 (40..0) are NOT split at x=15, so raw MakeWire would fail.
        // Pre-solved `solved_sketches` provides the two exact closed half-edge loops:
        //   left  (area = 15*20 = 300) -> extrude 10 -> volume = 3000
        //   right (area = 25*20 = 500) -> extrude 10 -> volume = 5000
        let tab_kind = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1", "name": "TJunctionSketch", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "p1", "x": 0.0, "y": 0.0},
                                {"id": "p2", "x": 40.0, "y": 0.0},
                                {"id": "p3", "x": 40.0, "y": 20.0},
                                {"id": "p4", "x": 0.0, "y": 20.0},
                                {"id": "p5", "x": 15.0, "y": 0.0},
                                {"id": "p6", "x": 15.0, "y": 20.0}
                            ],
                            "entities": [
                                {"id": "l1", "type": "line", "p1": "p1", "p2": "p2"},
                                {"id": "l2", "type": "line", "p1": "p2", "p2": "p3"},
                                {"id": "l3", "type": "line", "p1": "p3", "p2": "p4"},
                                {"id": "l4", "type": "line", "p1": "p4", "p2": "p1"},
                                {"id": "l5", "type": "line", "p1": "p5", "p2": "p6"}
                            ]
                        }}
                    }
                },
                "ex_left": {
                    "id": "ex_left", "name": "Left", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l3+l4+l5"]}
                    }
                },
                "ex_right": {
                    "id": "ex_right", "name": "Right", "order": "C", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l5"]}
                    }
                }
            }
        });
        let solved_sketches = json!({
            "sk1": {
                "points": {
                    "p1": [0.0, 0.0],
                    "p2": [40.0, 0.0],
                    "p3": [40.0, 20.0],
                    "p4": [0.0, 20.0],
                    "p5": [15.0, 0.0],
                    "p6": [15.0, 20.0]
                },
                "regions": [
                    {
                        "id": "l1+l3+l4+l5",
                        "area": 300.0,
                        "outer": [
                            {"type": "line", "a": [0.0, 0.0], "b": [15.0, 0.0], "entity": "l1"},
                            {"type": "line", "a": [15.0, 0.0], "b": [15.0, 20.0], "entity": "l5"},
                            {"type": "line", "a": [15.0, 20.0], "b": [0.0, 20.0], "entity": "l3"},
                            {"type": "line", "a": [0.0, 20.0], "b": [0.0, 0.0], "entity": "l4"}
                        ],
                        "holes": []
                    },
                    {
                        "id": "l1+l2+l3+l5",
                        "area": 500.0,
                        "outer": [
                            {"type": "line", "a": [15.0, 0.0], "b": [40.0, 0.0], "entity": "l1"},
                            {"type": "line", "a": [40.0, 0.0], "b": [40.0, 20.0], "entity": "l2"},
                            {"type": "line", "a": [40.0, 20.0], "b": [15.0, 20.0], "entity": "l3"},
                            {"type": "line", "a": [15.0, 20.0], "b": [15.0, 0.0], "entity": "l5"}
                        ],
                        "holes": []
                    }
                ]
            }
        });

        let wres = eval_studio_for_worker_with_solved(&tab_kind, Some(&solved_sketches));
        assert!(
            wres.eligible,
            "expected eligible worker result, got fallback: {:?}",
            wres.fallback_reason
        );
        assert_eq!(wres.bodies.len(), 2);

        let left = wres.bodies.iter().find(|b| b.id == "ex_left").unwrap();
        let right = wres.bodies.iter().find(|b| b.id == "ex_right").unwrap();
        assert!(left.valid && right.valid);

        let v_left = occt_gprop::volume_properties(&left.shape, false, false)
            .unwrap()
            .mass();
        let v_right = occt_gprop::volume_properties(&right.shape, false, false)
            .unwrap()
            .mass();
        assert!((v_left - 3000.0).abs() < 1e-2, "left vol {v_left} != 3000");
        assert!((v_right - 5000.0).abs() < 1e-2, "right vol {v_right} != 5000");
        assert!(left.face_names.iter().any(|n| n == "ex_left.side.l5"));
        assert!(right.face_names.iter().any(|n| n == "ex_right.side.l5"));
    }

    #[test]
    fn bop_modified_history_preserves_end_face_and_named_edges_after_multi_hole_cut() {
        // Plate 100x60x10 with 4 through-holes cut via batched `Cut::new_multi`, then a fillet
        // referencing the outer top edge `edge:ex1.end|ex1.side.l1`.
        let tab_kind = json!({
            "type": "part_studio",
            "features": {
                "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 100.0, 60.0),
                "ex1": {
                    "id": "ex1", "name": "Plate", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                    }
                },
                "sk_holes": {
                    "id": "sk_holes", "name": "HolePts", "order": "C", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["face:ex1.end"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "h1", "x": -30.0, "y": -15.0},
                                {"id": "h2", "x": 30.0, "y": -15.0},
                                {"id": "h3", "x": 30.0, "y": 15.0},
                                {"id": "h4", "x": -30.0, "y": 15.0}
                            ],
                            "entities": []
                        }}
                    }
                },
                "hole1": {
                    "id": "hole1", "name": "MountHoles", "order": "D", "kind": "hole",
                    "params": {
                        "points": {"t": "refs", "v": ["feature:sk_holes"]},
                        "type": {"t": "choice", "v": "drilled"},
                        "style": {"t": "choice", "v": "simple"},
                        "diameter": {"t": "expr", "v": "8 mm"},
                        "end": {"t": "choice", "v": "through_all"}
                    }
                }
            }
        });

        let wres = eval_studio_for_worker(&tab_kind);
        assert!(
            wres.eligible,
            "multi-hole cut ineligible: {:?}",
            wres.fallback_reason
        );
        assert_eq!(wres.bodies.len(), 1);
        let body = &wres.bodies[0];
        assert!(body.valid);

        // Exact BOP `modified()` history must preserve `ex1.end`, `ex1.start`, and all 4 side faces.
        for expected_face in [
            "ex1.end",
            "ex1.start",
            "ex1.side.l1",
            "ex1.side.l2",
            "ex1.side.l3",
            "ex1.side.l4",
        ] {
            assert!(
                body.face_names.iter().any(|n| n == expected_face),
                "missing preserved face `{expected_face}` in {:?}",
                body.face_names
            );
        }

        // Exact edge naming `edge:<faceA>|<faceB>` must survive the batched multi-hole cut.
        assert!(
            body.edge_names.iter().any(|e| e == "ex1.end|ex1.side.l1"),
            "missing preserved edge `ex1.end|ex1.side.l1` in {:?}",
            body.edge_names
        );

        let expected_vol = 100.0 * 60.0 * 10.0 - 4.0 * std::f64::consts::PI * 16.0 * 10.0;
        let vol = occt_gprop::volume_properties(&body.shape, false, false)
            .unwrap()
            .mass();
        assert!(
            (vol - expected_vol).abs() < 0.2,
            "4-hole plate vol {vol} != {expected_vol}"
        );

        // Downstream fillet referencing the preserved named edge must succeed cleanly.
        let mut tab_with_fillet = tab_kind.clone();
        tab_with_fillet["features"]["fil1"] = json!({
            "id": "fil1", "name": "TopEdgeFillet", "order": "E", "kind": "fillet",
            "params": {
                "edges": {"t": "refs", "v": ["edge:ex1.end|ex1.side.l1"]},
                "radius": {"t": "expr", "v": "2 mm"}
            }
        });
        let wres_fil = eval_studio_for_worker(&tab_with_fillet);
        assert!(
            wres_fil.eligible,
            "downstream fillet on preserved edge failed: {:?}",
            wres_fil.fallback_reason
        );
        let vol_fil = occt_gprop::volume_properties(&wres_fil.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        let expected_fil = expected_vol - 100.0 * (4.0 - std::f64::consts::PI);
        assert!(
            (vol_fil - expected_fil).abs() < 0.3,
            "filleted 4-hole plate vol {vol_fil} != {expected_fil}"
        );
    }

    #[test]
    fn batched_8_hole_and_6_copy_circular_pattern_exact_volume_and_valid_brep() {
        use std::f64::consts::PI;

        // 1. Batched 8-hole `hole` feature on a 120x60x10 plate (4x2 bolt grid, d=6mm through).
        let mut pts = Vec::new();
        let mut idx = 0;
        for &y in &[-15.0, 15.0] {
            for &x in &[-45.0, -15.0, 15.0, 45.0] {
                idx += 1;
                pts.push(json!({"id": format!("h{idx}"), "x": x, "y": y}));
            }
        }
        let tab_8hole = json!({
            "type": "part_studio",
            "features": {
                "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 120.0, 60.0),
                "ex1": {
                    "id": "ex1", "name": "Plate", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                    }
                },
                "sk_h": {
                    "id": "sk_h", "name": "EightHoles", "order": "C", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["face:ex1.end"]},
                        "geometry": {"t": "json", "v": {
                            "points": pts,
                            "entities": []
                        }}
                    }
                },
                "hole8": {
                    "id": "hole8", "name": "BoltGrid", "order": "D", "kind": "hole",
                    "params": {
                        "points": {"t": "refs", "v": ["feature:sk_h"]},
                        "type": {"t": "choice", "v": "drilled"},
                        "style": {"t": "choice", "v": "simple"},
                        "diameter": {"t": "expr", "v": "6 mm"},
                        "end": {"t": "choice", "v": "through_all"}
                    }
                }
            }
        });
        let w8 = eval_studio_for_worker(&tab_8hole);
        assert!(
            w8.eligible,
            "batched 8-hole failed: {:?}",
            w8.fallback_reason
        );
        assert_eq!(w8.bodies.len(), 1);
        assert!(w8.bodies[0].valid);
        let v8 = occt_gprop::volume_properties(&w8.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        let exp8 = 120.0 * 60.0 * 10.0 - 8.0 * PI * 9.0 * 10.0;
        assert!(
            (v8 - exp8).abs() < 0.2,
            "batched 8-hole vol {v8} != {exp8}"
        );

        // 2. Batched 6-copy `circular_pattern`: flange disc (R=50, H=10) with 6 bolt holes (r=4 at R=35)
        //    and 6 merged outer lugs (6x6x10 at R=48..54) — exercises BOTH batched `Cut::new_multi`
        //    and batched `Fuse::batch` inside `eval_pattern`.
        let tab_cpat = json!({
            "type": "part_studio",
            "features": {
                "sk_disc": {
                    "id": "sk_disc", "name": "Disc", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "c", "x": 0.0, "y": 0.0}],
                            "entities": [{"id": "od", "type": "circle", "center": "c", "r": 50.0}]
                        }}
                    }
                },
                "ex_disc": {
                    "id": "ex_disc", "name": "Flange", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk_disc:od"]}
                    }
                },
                "sk_h1": {
                    "id": "sk_h1", "name": "SeedHole", "order": "C", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["face:ex_disc.end"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "p1", "x": 35.0, "y": 0.0}],
                            "entities": []
                        }}
                    }
                },
                "h_seed": {
                    "id": "h_seed", "name": "Hole1", "order": "D", "kind": "hole",
                    "params": {
                        "points": {"t": "refs", "v": ["spoint:sk_h1:p1"]},
                        "type": {"t": "choice", "v": "drilled"},
                        "style": {"t": "choice", "v": "simple"},
                        "diameter": {"t": "expr", "v": "8 mm"},
                        "end": {"t": "choice", "v": "through_all"}
                    }
                },
                "cpat_holes": {
                    "id": "cpat_holes", "name": "BoltCircle6", "order": "E", "kind": "circular_pattern",
                    "params": {
                        "targets": {"t": "refs", "v": ["feature:h_seed"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "count": {"t": "expr", "v": "6"},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "equal_spacing": {"t": "bool", "v": true}
                    }
                },
                "sk_boss": {
                    "id": "sk_boss", "name": "SeedBoss", "order": "F", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["face:ex_disc.end"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "bc", "x": 20.0, "y": 0.0}],
                            "entities": [{"id": "b1", "type": "circle", "center": "bc", "r": 3.0}]
                        }}
                    }
                },
                "ex_boss": {
                    "id": "ex_boss", "name": "Boss1", "order": "G", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "5 mm"},
                        "operation": {"t": "choice", "v": "add"},
                        "profiles": {"t": "refs", "v": ["region:sk_boss:b1"]}
                    }
                },
                "cpat_bosses": {
                    "id": "cpat_bosses", "name": "BossCircle6", "order": "H", "kind": "circular_pattern",
                    "params": {
                        "targets": {"t": "refs", "v": ["feature:ex_boss"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "count": {"t": "expr", "v": "6"},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "equal_spacing": {"t": "bool", "v": true}
                    }
                }
            }
        });
        let w6 = eval_studio_for_worker(&tab_cpat);
        assert!(
            w6.eligible,
            "6-copy circular pattern failed: {:?}",
            w6.fallback_reason
        );
        assert_eq!(w6.bodies.len(), 1);
        assert!(w6.bodies[0].valid);
        let v6 = occt_gprop::volume_properties(&w6.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        let exp6 = PI * 2500.0 * 10.0 - 6.0 * PI * 16.0 * 10.0 + 6.0 * PI * 9.0 * 5.0;
        assert!(
            (v6 - exp6).abs() < 0.5,
            "6-copy circular pattern vol {v6} != {exp6}"
        );
    }

    #[test]
    fn blind_hole_118_deg_conical_drill_tip_vs_flat_bottom() {
        use std::f64::consts::PI;

        // 40x40x30 block with a blind hole d=10mm, depth=15mm:
        // 1) default 118-deg drill tip: V_hole = pi*r^2*15 + (1/3)*pi*r^2*(r/tan(59 deg))
        // 2) bottom="flat": V_hole = pi*r^2*15
        let make_tab = |bottom: &str| {
            json!({
                "type": "part_studio",
                "features": {
                    "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 40.0, 40.0),
                    "ex1": {
                        "id": "ex1", "name": "Block", "order": "B", "kind": "extrude",
                        "params": {
                            "depth": {"t": "expr", "v": "30 mm"},
                            "operation": {"t": "choice", "v": "new"},
                            "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                        }
                    },
                    "sk_h": {
                        "id": "sk_h", "name": "CenterPt", "order": "C", "kind": "sketch",
                        "params": {
                            "plane": {"t": "refs", "v": ["face:ex1.end"]},
                            "geometry": {"t": "json", "v": {
                                "points": [{"id": "p1", "x": 0.0, "y": 0.0}],
                                "entities": []
                            }}
                        }
                    },
                    "h1": {
                        "id": "h1", "name": "BlindHole", "order": "D", "kind": "hole",
                        "params": {
                            "points": {"t": "refs", "v": ["spoint:sk_h:p1"]},
                            "type": {"t": "choice", "v": "drilled"},
                            "style": {"t": "choice", "v": "simple"},
                            "diameter": {"t": "expr", "v": "10 mm"},
                            "end": {"t": "choice", "v": "blind"},
                            "depth": {"t": "expr", "v": "15 mm"},
                            "bottom": {"t": "choice", "v": bottom},
                            "tip_angle": {"t": "expr", "v": "118 deg"}
                        }
                    }
                }
            })
        };

        let r = 5.0_f64;
        let tip_h = r / 59.0_f64.to_radians().tan();
        let v_block = 40.0 * 40.0 * 30.0;
        let v_cyl = PI * r * r * 15.0;
        let v_tip = (1.0 / 3.0) * PI * r * r * tip_h;

        let w_drill = eval_studio_for_worker(&make_tab("drill"));
        assert!(w_drill.eligible, "drill blind hole failed: {:?}", w_drill.fallback_reason);
        assert!(w_drill.bodies[0].valid);
        let vol_drill = occt_gprop::volume_properties(&w_drill.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        let exp_drill = v_block - (v_cyl + v_tip);
        assert!(
            (vol_drill - exp_drill).abs() < 0.2,
            "118-deg blind hole vol {vol_drill} != {exp_drill} (tip_vol={v_tip})"
        );

        let w_flat = eval_studio_for_worker(&make_tab("flat"));
        assert!(w_flat.eligible, "flat blind hole failed: {:?}", w_flat.fallback_reason);
        assert!(w_flat.bodies[0].valid);
        let vol_flat = occt_gprop::volume_properties(&w_flat.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        let exp_flat = v_block - v_cyl;
        assert!(
            (vol_flat - exp_flat).abs() < 0.2,
            "flat blind hole vol {vol_flat} != {exp_flat}"
        );
        assert!((vol_flat - vol_drill - v_tip).abs() < 0.2);
    }

    #[test]
    fn tapered_draft_extrude_circle_and_square_frustums_and_collapse_skip() {
        use std::f64::consts::PI;

        // 1. Circle frustum: r1 = 10, height = 20, draft = 10 deg -> r2 = 10 - 20*tan(10 deg)
        let h = 20.0_f64;
        let draft_deg = 10.0_f64;
        let inward = h * draft_deg.to_radians().tan();
        let r1 = 10.0_f64;
        let r2 = r1 - inward;
        let exp_cone = (PI * h / 3.0) * (r1 * r1 + r1 * r2 + r2 * r2);

        let tab_circ = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1", "name": "Circ", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "c", "x": 0.0, "y": 0.0}],
                            "entities": [{"id": "c1", "type": "circle", "center": "c", "r": 10.0}]
                        }}
                    }
                },
                "ex1": {
                    "id": "ex1", "name": "ConeFrustum", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "20 mm"},
                        "draft": {"t": "expr", "v": "10 deg"},
                        "draft_rule": {"t": "int", "v": 2},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:c1"]}
                    }
                }
            }
        });
        let wc = eval_studio_for_worker(&tab_circ);
        assert!(wc.eligible, "draft circle failed: {:?}", wc.fallback_reason);
        assert!(wc.bodies[0].valid);
        let vc = occt_gprop::volume_properties(&wc.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        assert!((vc - exp_cone).abs() < 0.1, "circle frustum vol {vc} != {exp_cone}");

        // 2. Square frustum: base 20x20, height 20, draft = 10 deg -> top side b = 20 - 2*inward
        let a = 20.0_f64;
        let b = a - 2.0 * inward;
        let exp_sq = (h / 3.0) * (a * a + a * b + b * b);
        let tab_sq = json!({
            "type": "part_studio",
            "features": {
                "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
                "ex1": {
                    "id": "ex1", "name": "SqFrustum", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "20 mm"},
                        "draft": {"t": "expr", "v": "10 deg"},
                        "draft_rule": {"t": "int", "v": 2},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                    }
                }
            }
        });
        let ws = eval_studio_for_worker(&tab_sq);
        assert!(ws.eligible, "draft square failed: {:?}", ws.fallback_reason);
        assert!(ws.bodies[0].valid);
        let vs = occt_gprop::volume_properties(&ws.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        assert!((vs - exp_sq).abs() < 0.2, "square frustum vol {vs} != {exp_sq}");

        // 3. Collapsed draft (45 deg over 20mm on 10mm square) must cleanly return Skipped.
        let tab_collapse = json!({
            "type": "part_studio",
            "features": {
                "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 10.0, 10.0),
                "ex1": {
                    "id": "ex1", "name": "Collapse", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "20 mm"},
                        "draft": {"t": "expr", "v": "45 deg"},
                        "draft_rule": {"t": "int", "v": 2},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                    }
                }
            }
        });
        let rep = eval_document_value("collapse_draft", &json!({"id": "t", "kind": tab_collapse}), false);
        let ex_rep = &rep.studios[0].features[1];
        assert_eq!(ex_rep.outcome.label(), "skipped", "expected skipped, got {:?}", ex_rep.outcome);
    }

    #[test]
    fn thin_wall_extrude_square_tube_pipe_and_revolve() {
        use std::f64::consts::PI;

        // 1. Hollow square tube: 20x20 square, thin="one_side", thickness=2mm, depth=30mm
        //    -> outer 20x20, inner 16x16 -> area = 400 - 256 = 144, vol = 4320
        let tab_sq = json!({
            "type": "part_studio",
            "features": {
                "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
                "ex1": {
                    "id": "ex1", "name": "SqTube", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "30 mm"},
                        "thin": {"t": "choice", "v": "one_side"},
                        "thickness": {"t": "expr", "v": "2 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                    }
                }
            }
        });
        let wsq = eval_studio_for_worker(&tab_sq);
        assert!(wsq.eligible, "thin square tube failed: {:?}", wsq.fallback_reason);
        assert!(wsq.bodies[0].valid);
        let vsq = occt_gprop::volume_properties(&wsq.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        assert!((vsq - 4320.0).abs() < 0.2, "hollow sq tube vol {vsq} != 4320");

        // 2. Thin circular pipe: R=10, thin="symmetric", thickness=2mm (R_out=11, R_in=9), depth=25mm
        //    -> vol = pi * (121 - 81) * 25 = 1000 * pi
        let tab_circ = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1", "name": "Circ", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "c", "x": 0.0, "y": 0.0}],
                            "entities": [{"id": "c1", "type": "circle", "center": "c", "r": 10.0}]
                        }}
                    }
                },
                "ex1": {
                    "id": "ex1", "name": "ThinPipe", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "25 mm"},
                        "thin": {"t": "choice", "v": "symmetric"},
                        "thickness": {"t": "expr", "v": "2 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:c1"]}
                    }
                }
            }
        });
        let wc = eval_studio_for_worker(&tab_circ);
        assert!(wc.eligible, "thin circular pipe failed: {:?}", wc.fallback_reason);
        assert!(wc.bodies[0].valid);
        let vc = occt_gprop::volume_properties(&wc.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        let exp_c = 1000.0 * PI;
        assert!((vc - exp_c).abs() < 0.2, "thin pipe vol {vc} != {exp_c}");

        // 3. Thin revolve: 20x10 rectangle on plane:front at x in [20, 40], z in [0, 10],
        //    thin="one_side", thickness=2mm -> hollow torus-like ring:
        //    outer box [20,40]x[0,10], inner hole [22,38]x[2,8], centroid x=30, area=200-96=104
        //    -> Pappus volume = 2*pi*30*104 = 6240*pi
        let tab_rev = json!({
            "type": "part_studio",
            "features": {
                "sk1": rect_sketch("sk1", "A", "plane:front", 20.0, 0.0, 40.0, 10.0),
                "rev1": {
                    "id": "rev1", "name": "ThinRevolve", "order": "B", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "thin": {"t": "choice", "v": "one_side"},
                        "thickness": {"t": "expr", "v": "2 mm"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }
            }
        });
        let wr = eval_studio_for_worker(&tab_rev);
        assert!(wr.eligible, "thin revolve failed: {:?}", wr.fallback_reason);
        assert!(wr.bodies[0].valid);
        let vr = occt_gprop::volume_properties(&wr.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        let exp_r = 2.0 * PI * 30.0 * (200.0 - 96.0);
        assert!((vr - exp_r).abs() < 1.0, "thin revolve vol {vr} != {exp_r}");
    }

    #[test]
    fn sweep_and_pipe_straight_and_90_deg_elbow() {
        use std::f64::consts::PI;

        // 1. Straight solid sweep: 10x10 square on plane:top swept along 40mm vertical line on plane:front
        let tab_sweep_straight = json!({
            "type": "part_studio",
            "features": {
                "sk_prof": rect_sketch("sk_prof", "A", "plane:top", -5.0, -5.0, 5.0, 5.0),
                "sk_path": {
                    "id": "sk_path", "name": "Path", "order": "B", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "p0", "x": 0.0, "y": 0.0},
                                {"id": "p1", "x": 0.0, "y": 40.0}
                            ],
                            "entities": [
                                {"id": "l1", "type": "line", "p1": "p0", "p2": "p1"}
                            ]
                        }}
                    }
                },
                "sw1": {
                    "id": "sw1", "name": "StraightSweep", "order": "C", "kind": "sweep",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk_prof:l1+l2+l3+l4"]},
                        "path": {"t": "refs", "v": ["sline:sk_path:l1"]},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }
            }
        });
        let wsw = eval_studio_for_worker(&tab_sweep_straight);
        assert!(wsw.eligible, "straight sweep failed: {:?}", wsw.fallback_reason);
        let vsw = occt_gprop::volume_properties(&wsw.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        assert!((vsw - 4000.0).abs() < 1.0, "straight sweep vol {vsw} != 4000");

        // 2. 90-degree smooth elbow pipe (hollow!):
        //    Path on plane:front: straight (0,0)->(0,20), 90-deg arc center (20,20) R=20 from (0,20) to (20,40),
        //    straight (20,40)->(40,40).
        //    Total path length = 20 + (pi/2)*20 + 20 = 40 + 10*pi.
        //    OD = 10 (r_out = 5), wall = 1.5 (r_in = 3.5).
        //    Pappus exact volume = pi * (r_out^2 - r_in^2) * total_length!
        let path_len = 20.0 + 0.5 * PI * 20.0 + 20.0;
        let exp_pipe_vol = PI * (25.0 - 12.25) * path_len;
        let tab_pipe_elbow = json!({
            "type": "part_studio",
            "features": {
                "sk_elbow": {
                    "id": "sk_elbow", "name": "ElbowPath", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "p0", "x": 0.0, "y": 0.0},
                                {"id": "p1", "x": 0.0, "y": 20.0},
                                {"id": "c",  "x": 20.0, "y": 20.0},
                                {"id": "p2", "x": 20.0, "y": 40.0},
                                {"id": "p3", "x": 40.0, "y": 40.0}
                            ],
                            "entities": [
                                {"id": "s1", "type": "line", "p1": "p0", "p2": "p1"},
                                {"id": "a1", "type": "arc", "center": "c", "start": "p2", "end": "p1"},
                                {"id": "s2", "type": "line", "p1": "p2", "p2": "p3"}
                            ]
                        }}
                    }
                },
                "pipe1": {
                    "id": "pipe1", "name": "ElbowPipe", "order": "B", "kind": "pipe",
                    "params": {
                        "path": {"t": "refs", "v": ["sline:sk_elbow:s1", "sline:sk_elbow:a1", "sline:sk_elbow:s2"]},
                        "diameter": {"t": "expr", "v": "10 mm"},
                        "hollow": {"t": "bool", "v": true},
                        "wall": {"t": "expr", "v": "1.5 mm"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }
            }
        });
        let wp = eval_studio_for_worker(&tab_pipe_elbow);
        assert!(wp.eligible, "90-deg elbow pipe failed: {:?}", wp.fallback_reason);
        let vp = occt_gprop::volume_properties(&wp.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        let rel_err = (vp - exp_pipe_vol).abs() / exp_pipe_vol;
        assert!(
            rel_err < 0.005,
            "90-deg hollow elbow pipe vol {vp} != {exp_pipe_vol} (rel_err={rel_err:.4})"
        );
    }

    #[test]
    fn split_feature_keep_both_and_keep_front() {
        // 40x20x30 box (z in [0, 30], vol = 24000) split by horizontal plane at z = 10:
        // back (z in [0, 10]) = 8000, front (z in [10, 30]) = 16000.
        let make_split_tab = |keep: &str| {
            json!({
                "type": "part_studio",
                "features": {
                    "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 40.0, 20.0),
                    "ex1": {
                        "id": "ex1", "name": "Block", "order": "B", "kind": "extrude",
                        "params": {
                            "depth": {"t": "expr", "v": "30 mm"},
                            "operation": {"t": "choice", "v": "new"},
                            "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                        }
                    },
                    "pl_cut": {
                        "id": "pl_cut", "name": "CutPlane", "order": "C", "kind": "plane",
                        "params": {
                            "method": {"t": "choice", "v": "offset"},
                            "reference": {"t": "refs", "v": ["plane:top"]},
                            "offset": {"t": "expr", "v": "10 mm"}
                        }
                    },
                    "sp1": {
                        "id": "sp1", "name": "SplitBlock", "order": "D", "kind": "split",
                        "params": {
                            "bodies": {"t": "refs", "v": ["body:ex1"]},
                            "tool": {"t": "refs", "v": ["feature:pl_cut"]},
                            "keep": {"t": "choice", "v": keep}
                        }
                    }
                }
            })
        };

        // 1. keep == "both": 2 bodies (`ex1` back = 8000, `ex1.sp1` front = 16000)
        let wb = eval_studio_for_worker(&make_split_tab("both"));
        assert!(wb.eligible, "split keep=both failed: {:?}", wb.fallback_reason);
        assert_eq!(wb.bodies.len(), 2);
        let back = wb.bodies.iter().find(|b| b.id == "ex1").expect("back body ex1");
        let front = wb.bodies.iter().find(|b| b.id == "ex1.sp1").expect("front body ex1.sp1");
        assert!(back.valid && front.valid);
        let vb = occt_gprop::volume_properties(&back.shape, false, false).unwrap().mass();
        let vf = occt_gprop::volume_properties(&front.shape, false, false).unwrap().mass();
        assert!((vb - 8000.0).abs() < 0.2, "back vol {vb} != 8000");
        assert!((vf - 16000.0).abs() < 0.2, "front vol {vf} != 16000");

        // 2. keep == "front": 1 body (`ex1` = 16000)
        let wf = eval_studio_for_worker(&make_split_tab("front"));
        assert!(wf.eligible, "split keep=front failed: {:?}", wf.fallback_reason);
        assert_eq!(wf.bodies.len(), 1);
        assert_eq!(wf.bodies[0].id, "ex1");
        let v_only_front = occt_gprop::volume_properties(&wf.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        assert!((v_only_front - 16000.0).abs() < 0.2, "keep=front vol {v_only_front} != 16000");
    }

    #[test]
    fn revolve_plane_front_negative_x_axis_touching_and_multi_region() {
        use std::f64::consts::PI;

        // Reproduces multi-region revolve on `plane:front` (`x = +X, y = +Z, n = -Y`) around `axis:z`
        // with 4 separate regions in one sketch:
        //   R1: negative-X off-axis rectangle x in [-15, -5], z in [0, 10]
        //       -> annulus cylinder: pi * (15^2 - 5^2) * 10 = 2000 * pi
        //   R2: negative-X axis-touching rectangle x in [-10, 0], z in [12, 22]
        //       -> solid cylinder: pi * 10^2 * 10 = 1000 * pi
        //   R3: positive-X axis-touching stepped polygon (6 lines, touching x=0)
        //       (0,0)->(8,0)->(8,5)->(4,5)->(4,10)->(0,10)->(0,0) shifted z += 25
        //       -> pi * (8^2 * 5 + 4^2 * 5) = 400 * pi
        //   R4: negative-X C-shape touching axis x=0 at TWO disjoint vertical edges (8 lines):
        //       (0,40)->(-10,40)->(-10,55)->(0,55)->(0,50)->(-4,50)->(-4,45)->(0,45)->(0,40)
        //       -> cylinder R=10 H=15 minus inner cylinder R=4 H=5 = pi * (1500 - 80) = 1420 * pi
        let tab = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1", "name": "MultiProfile", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                // R1: [-15,-5] x [0,10] (given CW to also stress wire orientation!)
                                {"id": "a0", "x": -15.0, "y": 0.0},
                                {"id": "a1", "x": -15.0, "y": 10.0},
                                {"id": "a2", "x": -5.0, "y": 10.0},
                                {"id": "a3", "x": -5.0, "y": 0.0},
                                // R2: [-10,0] x [12,22]
                                {"id": "b0", "x": -10.0, "y": 12.0},
                                {"id": "b1", "x": 0.0, "y": 12.0},
                                {"id": "b2", "x": 0.0, "y": 22.0},
                                {"id": "b3", "x": -10.0, "y": 22.0},
                                // R3: stepped positive-X axis-touching
                                {"id": "c0", "x": 0.0, "y": 25.0},
                                {"id": "c1", "x": 8.0, "y": 25.0},
                                {"id": "c2", "x": 8.0, "y": 30.0},
                                {"id": "c3", "x": 4.0, "y": 30.0},
                                {"id": "c4", "x": 4.0, "y": 35.0},
                                {"id": "c5", "x": 0.0, "y": 35.0},
                                // R4: negative-X C-shape touching axis at two segments
                                {"id": "d0", "x": 0.0, "y": 40.0},
                                {"id": "d1", "x": -10.0, "y": 40.0},
                                {"id": "d2", "x": -10.0, "y": 55.0},
                                {"id": "d3", "x": 0.0, "y": 55.0},
                                {"id": "d4", "x": 0.0, "y": 50.0},
                                {"id": "d5", "x": -4.0, "y": 50.0},
                                {"id": "d6", "x": -4.0, "y": 45.0},
                                {"id": "d7", "x": 0.0, "y": 45.0}
                            ],
                            "entities": [
                                {"id": "r1_1", "type": "line", "p1": "a0", "p2": "a1"},
                                {"id": "r1_2", "type": "line", "p1": "a1", "p2": "a2"},
                                {"id": "r1_3", "type": "line", "p1": "a2", "p2": "a3"},
                                {"id": "r1_4", "type": "line", "p1": "a3", "p2": "a0"},

                                {"id": "r2_1", "type": "line", "p1": "b0", "p2": "b1"},
                                {"id": "r2_2", "type": "line", "p1": "b1", "p2": "b2"},
                                {"id": "r2_3", "type": "line", "p1": "b2", "p2": "b3"},
                                {"id": "r2_4", "type": "line", "p1": "b3", "p2": "b0"},

                                {"id": "r3_1", "type": "line", "p1": "c0", "p2": "c1"},
                                {"id": "r3_2", "type": "line", "p1": "c1", "p2": "c2"},
                                {"id": "r3_3", "type": "line", "p1": "c2", "p2": "c3"},
                                {"id": "r3_4", "type": "line", "p1": "c3", "p2": "c4"},
                                {"id": "r3_5", "type": "line", "p1": "c4", "p2": "c5"},
                                {"id": "r3_6", "type": "line", "p1": "c5", "p2": "c0"},

                                {"id": "r4_1", "type": "line", "p1": "d0", "p2": "d1"},
                                {"id": "r4_2", "type": "line", "p1": "d1", "p2": "d2"},
                                {"id": "r4_3", "type": "line", "p1": "d2", "p2": "d3"},
                                {"id": "r4_4", "type": "line", "p1": "d3", "p2": "d4"},
                                {"id": "r4_5", "type": "line", "p1": "d4", "p2": "d5"},
                                {"id": "r4_6", "type": "line", "p1": "d5", "p2": "d6"},
                                {"id": "r4_7", "type": "line", "p1": "d6", "p2": "d7"},
                                {"id": "r4_8", "type": "line", "p1": "d7", "p2": "d0"}
                            ]
                        }}
                    }
                },
                "rev1": {
                    "id": "rev1", "name": "RevNegXRing", "order": "B", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:r1_1+r1_2+r1_3+r1_4"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "rev2": {
                    "id": "rev2", "name": "RevNegXCyl", "order": "C", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:r2_1+r2_2+r2_3+r2_4"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "rev3": {
                    "id": "rev3", "name": "RevPosXStep", "order": "D", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:r3_1+r3_2+r3_3+r3_4+r3_5+r3_6"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "rev4": {
                    "id": "rev4", "name": "RevNegXMultiAxis", "order": "E", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:r4_1+r4_2+r4_3+r4_4+r4_5+r4_6+r4_7+r4_8"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "sk_cone": {
                    "id": "sk_cone", "name": "NegXTrap", "order": "F", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "t0", "x": 0.0, "y": 60.0},
                                {"id": "t1", "x": -12.0, "y": 60.0},
                                {"id": "t2", "x": -6.0, "y": 75.0},
                                {"id": "t3", "x": 0.0, "y": 75.0}
                            ],
                            "entities": [
                                {"id": "e1", "type": "line", "p1": "t0", "p2": "t1"},
                                {"id": "e2", "type": "line", "p1": "t1", "p2": "t2"},
                                {"id": "e3", "type": "line", "p1": "t2", "p2": "t3"},
                                {"id": "e4", "type": "line", "p1": "t3", "p2": "t0"}
                            ]
                        }}
                    }
                },
                "rev5": {
                    "id": "rev5", "name": "RevNegXFrustum", "order": "G", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk_cone:e1+e2+e3+e4"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }
            }
        });

        let w = eval_studio_for_worker(&tab);
        assert!(w.eligible, "multi-region revolve failed: {:?}", w.fallback_reason);
        assert_eq!(w.bodies.len(), 5);

        let exp_frustum = (PI * 15.0 / 3.0) * (144.0 + 72.0 + 36.0);
        let expected = [
            ("rev1", 2000.0 * PI),
            ("rev2", 1000.0 * PI),
            ("rev3", 400.0 * PI),
            ("rev4", 1420.0 * PI),
            ("rev5", exp_frustum),
        ];
        for (bid, exp_vol) in expected {
            let b = w.bodies.iter().find(|b| b.id == bid).unwrap();
            let vol = occt_gprop::volume_properties(&b.shape, false, false)
                .unwrap()
                .mass();
            assert!(
                (vol - exp_vol).abs() < 1.0,
                "body `{bid}` vol={vol} expected={exp_vol}"
            );
            assert!(b.valid, "body `{bid}` failed B-Rep validity");
        }
    }

    #[test]
    fn revolve_stacked_4_region_pen_on_plane_front_touching_axis() {
        use std::f64::consts::PI;

        // Regression for customer audit Mismatch #1 (`01a28cfc`):
        // 1 sketch on `plane:front` (`xr=[0, 4.6]`, `yr=[0, 142]`) partitioned into 4 stacked
        // adjacent regions (`tip`, `grip`, `barrel`, `button`) sharing horizontal divider lines
        // and touching the revolution axis `x = 0` (`axis:z`), revolved 360 deg as 4 new bodies.
        let tab = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1", "name": "PenProfile", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "ax0", "x": 0.0, "y": 0.0},
                                {"id": "ax1", "x": 0.0, "y": 22.0},
                                {"id": "ax2", "x": 0.0, "y": 62.0},
                                {"id": "ax3", "x": 0.0, "y": 130.0},
                                {"id": "ax4", "x": 0.0, "y": 142.0},
                                {"id": "o0", "x": 0.5, "y": 0.0},
                                {"id": "o1", "x": 4.6, "y": 22.0},
                                {"id": "o2", "x": 4.6, "y": 62.0},
                                {"id": "o3", "x": 4.0, "y": 130.0},
                                {"id": "o4", "x": 3.5, "y": 130.0},
                                {"id": "o5", "x": 3.5, "y": 138.5},
                                {"id": "oc", "x": 0.0, "y": 138.5}
                            ],
                            "entities": [
                                {"id": "h0", "type": "line", "p1": "ax0", "p2": "o0"},
                                {"id": "h1", "type": "line", "p1": "ax1", "p2": "o1"},
                                {"id": "h2", "type": "line", "p1": "ax2", "p2": "o2"},
                                {"id": "h3", "type": "line", "p1": "ax3", "p2": "o3"},
                                {"id": "h3b", "type": "line", "p1": "ax3", "p2": "o4"},
                                {"id": "v1", "type": "line", "p1": "ax0", "p2": "ax1"},
                                {"id": "v2", "type": "line", "p1": "ax1", "p2": "ax2"},
                                {"id": "v3", "type": "line", "p1": "ax2", "p2": "ax3"},
                                {"id": "v4", "type": "line", "p1": "ax3", "p2": "ax4"},
                                {"id": "tip_out", "type": "line", "p1": "o1", "p2": "o0"},
                                {"id": "grip_out", "type": "line", "p1": "o2", "p2": "o1"},
                                {"id": "barrel_out", "type": "line", "p1": "o3", "p2": "o2"},
                                {"id": "btn_side", "type": "line", "p1": "o5", "p2": "o4"},
                                {"id": "btn_dome", "type": "arc", "center": "oc", "start": "o5", "end": "ax4"}
                            ]
                        }}
                    }
                },
                "rev_tip": {
                    "id": "rev_tip", "name": "Tip", "order": "B", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:h0+tip_out+h1+v1"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "rev_grip": {
                    "id": "rev_grip", "name": "Grip", "order": "C", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:h1+grip_out+h2+v2"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "rev_barrel": {
                    "id": "rev_barrel", "name": "Barrel", "order": "D", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:h2+barrel_out+h3+v3"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "rev_btn": {
                    "id": "rev_btn", "name": "Button", "order": "E", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:h3b+btn_side+btn_dome+v4"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }
            }
        });

        let w = eval_studio_for_worker(&tab);
        assert!(w.eligible, "stacked 4-region pen failed: {:?}", w.fallback_reason);
        assert_eq!(w.bodies.len(), 4);

        let exp_tip = PI * 22.0 / 3.0 * (0.25 + 0.5 * 4.6 + 4.6 * 4.6);
        let exp_grip = PI * 4.6 * 4.6 * 40.0;
        let exp_barrel = PI * 68.0 / 3.0 * (4.6 * 4.6 + 4.6 * 4.0 + 4.0 * 4.0);
        let exp_btn = PI * 3.5 * 3.5 * 8.5 + (2.0 / 3.0) * PI * 3.5_f64.powi(3);
        let expected = [
            ("rev_tip", exp_tip),
            ("rev_grip", exp_grip),
            ("rev_barrel", exp_barrel),
            ("rev_btn", exp_btn),
        ];
        let mut total_got = 0.0;
        let mut total_exp = 0.0;
        for (bid, exp_vol) in expected {
            let b = w.bodies.iter().find(|b| b.id == bid).unwrap();
            assert!(b.valid, "body `{bid}` invalid");
            let vol = occt_gprop::volume_properties(&b.shape, false, false)
                .unwrap()
                .mass();
            assert!(
                (vol - exp_vol).abs() < 0.2,
                "body `{bid}` vol={vol} expected={exp_vol}"
            );
            total_got += vol;
            total_exp += exp_vol;
        }
        assert!(
            (total_got - total_exp).abs() < 0.5,
            "total pen vol={total_got} != {total_exp}"
        );

        // Also verify pre-solved `solved_sketches` with a single split spline + shared axis line
        // partitioned across 4 regions (with both forward & reversed spline sub-segments).
        let poles = vec![
            [0.5, 0.0],
            [4.6, 22.0],
            [4.6, 62.0],
            [4.2, 130.0],
            [3.5, 142.0],
        ];
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
        let bsp = BSplineCurve::new(
            poles.iter().map(|p| Pnt::new(p[0], p[1], 0.0)).collect(),
            vec![0.0, 0.5, 1.0],
            vec![4, 1, 4],
            3,
            false,
        )
        .unwrap();
        let eval_bsp = |u: f64| -> [f64; 2] {
            let p = bsp.d0(u).unwrap();
            [p.x(), p.y()]
        };
        let us = [0.0, 0.2, 0.5, 0.85, 1.0];
        let pts: Vec<[f64; 2]> = us.iter().map(|&u| eval_bsp(u)).collect();
        let mut solved_regions = Vec::new();
        for i in 0..4 {
            let (a, b) = (pts[i], pts[i + 1]);
            solved_regions.push(json!({
                "id": format!("ax+h{i}+h{}+sp1", i + 1),
                "area": 100.0,
                "outer": [
                    {"type": "line", "a": [0.0, a[1]], "b": a, "entity": format!("h{i}")},
                    {"type": "spline", "a": a, "b": b, "degree": 3, "poles": poles, "knots": knots, "u0": us[i], "u1": us[i + 1], "entity": "sp1"},
                    {"type": "line", "a": b, "b": [0.0, b[1]], "entity": format!("h{}", i + 1)},
                    {"type": "line", "a": [0.0, b[1]], "b": [0.0, a[1]], "entity": "ax"}
                ],
                "holes": []
            }));
        }
        let solved = json!({ "sk1": { "points": {}, "regions": solved_regions } });
        let tab_sp = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1", "name": "SplinePen", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "geometry": {"t": "json", "v": {"points": [], "entities": []}}
                    }
                },
                "r0": { "id": "r0", "name": "S0", "order": "B", "kind": "revolve",
                    "params": { "profiles": {"t": "refs", "v": ["region:sk1:ax+h0+h1+sp1"]}, "axis": {"t": "refs", "v": ["axis:z"]}, "end": {"t": "choice", "v": "full"}, "operation": {"t": "choice", "v": "new"} } },
                "r1": { "id": "r1", "name": "S1", "order": "C", "kind": "revolve",
                    "params": { "profiles": {"t": "refs", "v": ["region:sk1:ax+h1+h2+sp1"]}, "axis": {"t": "refs", "v": ["axis:z"]}, "end": {"t": "choice", "v": "full"}, "operation": {"t": "choice", "v": "new"} } },
                "r2": { "id": "r2", "name": "S2", "order": "D", "kind": "revolve",
                    "params": { "profiles": {"t": "refs", "v": ["region:sk1:ax+h2+h3+sp1"]}, "axis": {"t": "refs", "v": ["axis:z"]}, "end": {"t": "choice", "v": "full"}, "operation": {"t": "choice", "v": "new"} } },
                "r3": { "id": "r3", "name": "S3", "order": "E", "kind": "revolve",
                    "params": { "profiles": {"t": "refs", "v": ["region:sk1:ax+h3+h4+sp1"]}, "axis": {"t": "refs", "v": ["axis:z"]}, "end": {"t": "choice", "v": "full"}, "operation": {"t": "choice", "v": "new"} } }
            }
        });
        let wsp = eval_studio_for_worker_with_solved(&tab_sp, Some(&solved));
        assert!(wsp.eligible, "split-spline pen failed: {:?}", wsp.fallback_reason);
        assert_eq!(wsp.bodies.len(), 4);
        for i in 0..4 {
            let mut exp = 0.0;
            for k in 0..2000 {
                let ua = us[i] + (us[i + 1] - us[i]) * (k as f64 / 2000.0);
                let ub = us[i] + (us[i + 1] - us[i]) * ((k + 1) as f64 / 2000.0);
                let (pa, pb) = (eval_bsp(ua), eval_bsp(ub));
                let rm = 0.5 * (pa[0] + pb[0]);
                exp += PI * rm * rm * (pb[1] - pa[1]);
            }
            let b = wsp.bodies.iter().find(|b| b.id == format!("r{i}")).unwrap();
            let v = occt_gprop::volume_properties(&b.shape, false, false).unwrap().mass();
            assert!((v - exp).abs() / exp < 1e-4, "slice r{i} got={v} exp={exp}");
        }
    }

    #[test]
    fn extrude_and_shell_curved_arc_circle_plate_with_hole_on_plane_right() {
        // Regression for customer audit Mismatch #2 (`01a27ac7`):
        // Sketch on `plane:right` with mixed arcs + circles (`a1+a2+c1+c2-a3+c3`),
        // extruded 10 mm blind, followed by `shell` (`faces: ["face:ex1.end"]`,
        // `outward: false`, `thickness: "1.5 mm"`).
        //
        // Part A: 4 tangent arcs (2 convex end circles c1, c2 + 2 concave waist arcs a1, a2)
        // with a 2-arc lens hole (a3+c3).
        let d = 45.0_f64.hypot(30.0);
        let rw = d - 25.0;
        let ux = 45.0 / d;
        let uy = 30.0 / d;
        let p_tr = [25.0 * ux, 30.0 - 25.0 * uy];
        let p_tl = [-25.0 * ux, 30.0 - 25.0 * uy];
        let p_br = [25.0 * ux, -30.0 + 25.0 * uy];
        let p_bl = [-25.0 * ux, -30.0 + 25.0 * uy];
        let hx = 119.0_f64.sqrt();
        let h_r = [hx, -25.0];
        let h_l = [-hx, -25.0];

        let outer_segs = json!([
            {"type": "arc", "a": p_bl, "b": p_br, "center": [0.0, -30.0], "r": 25.0, "ccw": true, "entity": "c1"},
            {"type": "arc", "a": p_br, "b": p_tr, "center": [45.0, 0.0], "r": rw, "ccw": false, "entity": "a1"},
            {"type": "arc", "a": p_tr, "b": p_tl, "center": [0.0, 30.0], "r": 25.0, "ccw": true, "entity": "c2"},
            {"type": "arc", "a": p_tl, "b": p_bl, "center": [-45.0, 0.0], "r": rw, "ccw": false, "entity": "a2"}
        ]);

        let make_tab = |include_shell: bool, outward: bool| {
            let mut features = json!({
                "sk1": {
                    "id": "sk1", "name": "CurvedPlate", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:right"]},
                        "geometry": {"t": "json", "v": {"points": [], "entities": []}}
                    }
                },
                "ex1": {
                    "id": "ex1", "name": "Plate", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:a1+a2+c1+c2-a3+c3"]}
                    }
                }
            });
            if include_shell {
                features["sh1"] = json!({
                    "id": "sh1", "name": "Shell", "order": "C", "kind": "shell",
                    "params": {
                        "faces": {"t": "refs", "v": ["face:ex1.end"]},
                        "outward": {"t": "bool", "v": outward},
                        "thickness": {"t": "expr", "v": "1.5 mm"}
                    }
                });
            }
            json!({ "type": "part_studio", "features": features })
        };

        let solved_lens = json!({
            "sk1": {
                "points": {},
                "regions": [{
                    "id": "a1+a2+c1+c2-a3+c3",
                    "area": 4184.0,
                    "outer": outer_segs,
                    "holes": [[
                        {"type": "arc", "a": h_r, "b": h_l, "center": [0.0, -30.0], "r": 12.0, "ccw": true, "entity": "a3"},
                        {"type": "arc", "a": h_l, "b": h_r, "center": [0.0, -20.0], "r": 12.0, "ccw": true, "entity": "c3"}
                    ]]
                }]
            }
        });
        let w_solid = eval_studio_for_worker_with_solved(&make_tab(false, false), Some(&solved_lens));
        assert!(w_solid.eligible, "plate solid failed: {:?}", w_solid.fallback_reason);
        let v_solid = occt_gprop::volume_properties(&w_solid.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        assert!((v_solid - 41842.6).abs() < 5.0, "solid plate vol={v_solid}");

        let w_shell = eval_studio_for_worker_with_solved(&make_tab(true, false), Some(&solved_lens));
        assert!(w_shell.eligible, "plate inward shell failed: {:?}", w_shell.fallback_reason);
        assert!(w_shell.bodies[0].valid);
        let v_shell = occt_gprop::volume_properties(&w_shell.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        // Floor (1.5mm * 4184.26 mm^2 = 6276.4) + 8.5mm walls (t=1.5mm) around outer + hole (~4324) ~= 10600
        assert!(
            v_shell > 9500.0 && v_shell < 11500.0 && v_shell < v_solid,
            "inward shell vol={v_shell} out of expected range (solid={v_solid})"
        );

        // Part B: 2-half-arc full circle hole (as emitted by gc-sketch) must merge into 1 clean
        // cylindrical hole face (7 total faces on the extruded plate: 4 outer + 1 merged hole + start + end)
        // and shell cleanly both inward and outward.
        let solved_merged_hole = json!({
            "sk1": {
                "points": {},
                "regions": [{
                    "id": "a1+a2+c1+c2-a3+c3",
                    "area": 3900.0,
                    "outer": outer_segs,
                    "holes": [[
                        {"type": "arc", "a": [10.0, -30.0], "b": [-10.0, -30.0], "center": [0.0, -30.0], "r": 10.0, "ccw": false, "entity": "c3"},
                        {"type": "arc", "a": [-10.0, -30.0], "b": [10.0, -30.0], "center": [0.0, -30.0], "r": 10.0, "ccw": false, "entity": "c3"}
                    ]]
                }]
            }
        });
        let w_m_solid = eval_studio_for_worker_with_solved(&make_tab(false, false), Some(&solved_merged_hole));
        assert!(w_m_solid.eligible, "2-half-arc circle hole solid failed: {:?}", w_m_solid.fallback_reason);
        let v_m_solid = occt_gprop::volume_properties(&w_m_solid.bodies[0].shape, false, false)
            .unwrap()
            .mass();

        let w_m_in = eval_studio_for_worker_with_solved(&make_tab(true, false), Some(&solved_merged_hole));
        assert!(w_m_in.eligible, "2-half-arc circle hole inward shell failed: {:?}", w_m_in.fallback_reason);
        let v_m_in = occt_gprop::volume_properties(&w_m_in.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        assert!(v_m_in > 8000.0 && v_m_in < v_m_solid * 0.4, "inward vol={v_m_in}");

        let w_m_out = eval_studio_for_worker_with_solved(&make_tab(true, true), Some(&solved_merged_hole));
        assert!(w_m_out.eligible, "merged-hole outward shell failed: {:?}", w_m_out.fallback_reason);
        let v_m_out = occt_gprop::volume_properties(&w_m_out.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        assert!(v_m_out > v_m_in, "outward shell vol {v_m_out} should exceed inward {v_m_in}");
    }

    #[test]
    fn draft_extrude_rule2_flip_and_scaled_twisted_spline_sweep() {
        use std::f64::consts::PI;

        // Regression for customer audit Mismatch #3 (`01a28db9`):
        // 1. `extrude` draft with `draft_rule: 2` (both `flip: false` and `flip: true` narrow!)
        //    vs legacy `draft_rule: 1` (`flip: true` widens!).
        let h = 20.0_f64;
        let d_tan = h * 10.0_f64.to_radians().tan();
        let r1 = 10.0_f64;
        let r_narrow = r1 - d_tan;
        let r_wide = r1 + d_tan;
        let exp_narrow = (PI * h / 3.0) * (r1 * r1 + r1 * r_narrow + r_narrow * r_narrow);
        let exp_wide = (PI * h / 3.0) * (r1 * r1 + r1 * r_wide + r_wide * r_wide);

        let run_circ_draft = |draft_rule: i64, flip: bool| -> f64 {
            let tab = json!({
                "type": "part_studio",
                "features": {
                    "sk1": {
                        "id": "sk1", "name": "Circ", "order": "A", "kind": "sketch",
                        "params": {
                            "plane": {"t": "refs", "v": ["plane:top"]},
                            "geometry": {"t": "json", "v": {
                                "points": [{"id": "c", "x": 0.0, "y": 0.0}],
                                "entities": [{"id": "c1", "type": "circle", "center": "c", "r": 10.0}]
                            }}
                        }
                    },
                    "ex1": {
                        "id": "ex1", "name": "DraftCyl", "order": "B", "kind": "extrude",
                        "params": {
                            "depth": {"t": "expr", "v": "20 mm"},
                            "draft": {"t": "expr", "v": "10 deg"},
                            "draft_rule": {"t": "json", "v": draft_rule},
                            "flip": {"t": "bool", "v": flip},
                            "flip_rule": {"t": "json", "v": 2},
                            "operation": {"t": "choice", "v": "new"},
                            "profiles": {"t": "refs", "v": ["region:sk1:c1"]}
                        }
                    }
                }
            });
            let w = eval_studio_for_worker(&tab);
            assert!(w.eligible, "draft rule={draft_rule} flip={flip} failed: {:?}", w.fallback_reason);
            occt_gprop::volume_properties(&w.bodies[0].shape, false, false).unwrap().mass()
        };

        assert!((run_circ_draft(2, false) - exp_narrow).abs() < 0.2);
        assert!((run_circ_draft(2, true) - exp_narrow).abs() < 0.2);
        assert!((run_circ_draft(1, true) - exp_wide).abs() < 0.2);

        // 2. Scaled sweep (`scale: "0.12"`) along a straight line -> exact frustum volume!
        let r_s = 10.0_f64;
        let sc = 0.12_f64;
        let r_e = r_s * sc;
        let l_sw = 50.0_f64;
        let exp_scaled_straight = (PI * l_sw / 3.0) * (r_s * r_s + r_s * r_e + r_e * r_e);
        let tab_scale_straight = json!({
            "type": "part_studio",
            "features": {
                "sk_p": {
                    "id": "sk_p", "name": "Prof", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "c", "x": 0.0, "y": 0.0}],
                            "entities": [{"id": "c1", "type": "circle", "center": "c", "r": 10.0}]
                        }}
                    }
                },
                "sk_path": {
                    "id": "sk_path", "name": "Path", "order": "B", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "p0", "x": 0.0, "y": 0.0}, {"id": "p1", "x": 0.0, "y": 50.0}],
                            "entities": [{"id": "tail", "type": "line", "p1": "p0", "p2": "p1"}]
                        }}
                    }
                },
                "sw1": {
                    "id": "sw1", "name": "TaperTail", "order": "C", "kind": "sweep",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk_p:c1"]},
                        "path": {"t": "refs", "v": ["sline:sk_path:tail"]},
                        "scale": {"t": "expr", "v": "0.12"},
                        "twist": {"t": "expr", "v": "0 deg"},
                        "keep_orientation": {"t": "bool", "v": false},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }
            }
        });
        let w_sc = eval_studio_for_worker(&tab_scale_straight);
        assert!(w_sc.eligible, "scaled straight sweep failed: {:?}", w_sc.fallback_reason);
        let v_sc = occt_gprop::volume_properties(&w_sc.bodies[0].shape, false, false).unwrap().mass();
        assert!(
            (v_sc - exp_scaled_straight).abs() / exp_scaled_straight < 0.005,
            "scaled straight sweep vol={v_sc} != {exp_scaled_straight}"
        );

        // 3. Curved spline sweep with `scale: "0.12"` (matching `01a28db9` tail sweep!).
        let tab_scale_spline = json!({
            "type": "part_studio",
            "features": {
                "sk_p": {
                    "id": "sk_p", "name": "Prof", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "c", "x": 0.0, "y": 0.0}],
                            "entities": [{"id": "t", "type": "circle", "center": "c", "r": 12.0}]
                        }}
                    }
                },
                "sk_path": {
                    "id": "sk_path", "name": "Path", "order": "B", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "p0", "x": 0.0, "y": 0.0},
                                {"id": "p1", "x": 15.0, "y": 35.0},
                                {"id": "p2", "x": 5.0, "y": 75.0},
                                {"id": "p3", "x": 25.0, "y": 110.0}
                            ],
                            "entities": [
                                {"id": "tail", "type": "spline", "points": ["p0", "p1", "p2", "p3"], "interpolate": true}
                            ]
                        }}
                    }
                },
                "sw1": {
                    "id": "sw1", "name": "SplineTail", "order": "C", "kind": "sweep",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk_p:t"]},
                        "path": {"t": "refs", "v": ["sline:sk_path:tail"]},
                        "scale": {"t": "expr", "v": "0.12"},
                        "twist": {"t": "expr", "v": "0 deg"},
                        "keep_orientation": {"t": "bool", "v": false},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }
            }
        });
        let w_sp = eval_studio_for_worker(&tab_scale_spline);
        assert!(w_sp.eligible, "scaled spline sweep failed: {:?}", w_sp.fallback_reason);
        let v_sp = occt_gprop::volume_properties(&w_sp.bodies[0].shape, false, false).unwrap().mass();
        // Compare against unscaled spline sweep: scaled volume must be ~ (1 + 0.12 + 0.12^2)/3 = 0.3781x!
        let mut tab_unscaled_spline = tab_scale_spline.clone();
        tab_unscaled_spline["features"]["sw1"]["params"]["scale"] = json!({"t": "expr", "v": "1.0"});
        let w_un = eval_studio_for_worker(&tab_unscaled_spline);
        assert!(w_un.eligible, "unscaled spline sweep failed: {:?}", w_un.fallback_reason);
        let v_un = occt_gprop::volume_properties(&w_un.bodies[0].shape, false, false).unwrap().mass();
        let expected_ratio = (1.0 + sc + sc * sc) / 3.0;
        let got_ratio = v_sp / v_un;
        assert!(
            (got_ratio - expected_ratio).abs() < 0.02,
            "scaled/unscaled spline ratio={got_ratio:.4} != expected={expected_ratio:.4} (v_sp={v_sp:.1}, v_un={v_un:.1})"
        );

        // 4. Twisted sweep (`twist: "90 deg"`) + combined `twist: "90 deg"` & `scale: "0.5"`:
        //    10x6 rectangle (area=60) along 40 mm vertical line -> pure twist vol = 2400,
        //    combined twist+scale vol = 60 * 40 * (1 + 0.5 + 0.25)/3 = 1400.
        let make_twist_tab = |scale_str: &str| {
            json!({
                "type": "part_studio",
                "features": {
                    "sk_p": rect_sketch("sk_p", "A", "plane:top", -5.0, -3.0, 5.0, 3.0),
                    "sk_path": {
                        "id": "sk_path", "name": "Path", "order": "B", "kind": "sketch",
                        "params": {
                            "plane": {"t": "refs", "v": ["plane:front"]},
                            "geometry": {"t": "json", "v": {
                                "points": [{"id": "p0", "x": 0.0, "y": 0.0}, {"id": "p1", "x": 0.0, "y": 40.0}],
                                "entities": [{"id": "l1", "type": "line", "p1": "p0", "p2": "p1"}]
                            }}
                        }
                    },
                    "sw1": {
                        "id": "sw1", "name": "TwistedBar", "order": "C", "kind": "sweep",
                        "params": {
                            "profiles": {"t": "refs", "v": ["region:sk_p:l1+l2+l3+l4"]},
                            "path": {"t": "refs", "v": ["sline:sk_path:l1"]},
                            "scale": {"t": "expr", "v": scale_str},
                            "twist": {"t": "expr", "v": "90 deg"},
                            "keep_orientation": {"t": "bool", "v": false},
                            "operation": {"t": "choice", "v": "new"}
                        }
                    }
                }
            })
        };
        let w_tw = eval_studio_for_worker(&make_twist_tab("1.0"));
        assert!(w_tw.eligible, "twisted sweep failed: {:?}", w_tw.fallback_reason);
        let v_tw = occt_gprop::volume_properties(&w_tw.bodies[0].shape, false, false).unwrap().mass();
        assert!((v_tw - 2400.0).abs() / 2400.0 < 0.01, "twisted vol={v_tw} != 2400");

        let w_tws = eval_studio_for_worker(&make_twist_tab("0.5"));
        assert!(w_tws.eligible, "twisted+scaled sweep failed: {:?}", w_tws.fallback_reason);
        let v_tws = occt_gprop::volume_properties(&w_tws.bodies[0].shape, false, false).unwrap().mass();
        assert!((v_tws - 1400.0).abs() / 1400.0 < 0.015, "twisted+scaled vol={v_tws} != 1400");
    }

    #[test]
    fn chamfer_flip_asymmetric_variable_fillet_and_iso_metric_holes() {
        use std::f64::consts::PI;

        // 1. Asymmetric two-distance chamfer (2 mm x 6 mm) on top edge of 40x30x20 box
        //    with `flip: false` vs `flip: true`: both remove 0.5 * 2 * 6 * 40 = 240 mm^3
        //    (vol = 23760), and flipping swaps which face loses 6 mm vs 2 mm!
        let run_chamfer = |flip: bool| -> (f64, [f64; 3]) {
            let tab = json!({
                "type": "part_studio",
                "features": {
                    "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 40.0, 30.0),
                    "ex1": {
                        "id": "ex1", "name": "Box", "order": "B", "kind": "extrude",
                        "params": {
                            "depth": {"t": "expr", "v": "20 mm"},
                            "operation": {"t": "choice", "v": "new"},
                            "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                        }
                    },
                    "ch1": {
                        "id": "ch1", "name": "AsymChamfer", "order": "C", "kind": "chamfer",
                        "params": {
                            "edges": {"t": "refs", "v": ["edge:ex1.end|ex1.side.l1"]},
                            "type": {"t": "choice", "v": "two"},
                            "distance": {"t": "expr", "v": "2 mm"},
                            "distance2": {"t": "expr", "v": "6 mm"},
                            "flip": {"t": "bool", "v": flip}
                        }
                    }
                }
            });
            let w = eval_studio_for_worker(&tab);
            assert!(w.eligible, "asym chamfer flip={flip} failed: {:?}", w.fallback_reason);
            let vp = occt_gprop::volume_properties(&w.bodies[0].shape, false, false).unwrap();
            let c = vp.centre_of_mass();
            (vp.mass(), [c.x(), c.y(), c.z()])
        };
        let (v0, c0) = run_chamfer(false);
        let (v1, c1) = run_chamfer(true);
        assert!((v0 - 23760.0).abs() < 0.2, "chamfer flip=false vol={v0}");
        assert!((v1 - 23760.0).abs() < 0.2, "chamfer flip=true vol={v1}");
        assert!(
            (c0[1] - c1[1]).abs() > 1e-3 || (c0[2] - c1[2]).abs() > 1e-3,
            "chamfer flip did not swap legs: c0={c0:?} c1={c1:?}"
        );

        // 2. ISO metric holes:
        //    - M6 clearance with `fit: "close"` (Ø6.4) vs `fit: "loose"` (Ø7.0) through 20mm block
        //    - M5 ISO 4762 auto counterbore (Ø5.5 thru + Ø10.0 x 5.4 mm cbore)
        //    - Drilled Ø5 counterdrill (`cdrill_diameter: 10 mm`, `cdrill_depth: 3 mm`, `cdrill_angle: 90 deg`)
        let run_hole_on_box = |hole_params: Value| -> f64 {
            let tab = json!({
                "type": "part_studio",
                "features": {
                    "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 40.0, 40.0),
                    "ex1": {
                        "id": "ex1", "name": "Box", "order": "B", "kind": "extrude",
                        "params": {
                            "depth": {"t": "expr", "v": "20 mm"},
                            "operation": {"t": "choice", "v": "new"},
                            "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                        }
                    },
                    "sk2": {
                        "id": "sk2", "name": "HolePt", "order": "C", "kind": "sketch",
                        "params": {
                            "plane": {"t": "refs", "v": ["face:ex1.end"]},
                            "origin": {"t": "choice", "v": "projected"},
                            "geometry": {"t": "json", "v": {
                                "points": [{"id": "p0", "x": 20.0, "y": 20.0}],
                                "entities": []
                            }}
                        }
                    },
                    "h1": {
                        "id": "h1", "name": "Hole", "order": "D", "kind": "hole",
                        "params": hole_params
                    }
                }
            });
            let w = eval_studio_for_worker(&tab);
            assert!(w.eligible, "hole failed: {:?}", w.fallback_reason);
            occt_gprop::volume_properties(&w.bodies[0].shape, false, false).unwrap().mass()
        };

        let box_vol = 40.0 * 40.0 * 20.0;
        let v_m6_close = run_hole_on_box(json!({
            "points": {"t": "refs", "v": ["spoint:sk2:p0"]},
            "type": {"t": "choice", "v": "clearance"},
            "size": {"t": "choice", "v": "M6"},
            "fit": {"t": "choice", "v": "close"},
            "end": {"t": "choice", "v": "through_all"}
        }));
        let exp_m6_close = box_vol - PI * 3.2 * 3.2 * 20.0;
        assert!((v_m6_close - exp_m6_close).abs() < 0.2, "M6 close vol={v_m6_close} != {exp_m6_close}");

        let v_m6_loose = run_hole_on_box(json!({
            "points": {"t": "refs", "v": ["spoint:sk2:p0"]},
            "type": {"t": "choice", "v": "clearance"},
            "size": {"t": "choice", "v": "M6"},
            "fit": {"t": "choice", "v": "loose"},
            "end": {"t": "choice", "v": "through_all"}
        }));
        let exp_m6_loose = box_vol - PI * 3.5 * 3.5 * 20.0;
        assert!((v_m6_loose - exp_m6_loose).abs() < 0.2, "M6 loose vol={v_m6_loose} != {exp_m6_loose}");

        // M5 ISO 4762 auto counterbore: drill Ø5.5 thru + cbore Ø10.0 x 5.4 mm
        let v_m5_cbore = run_hole_on_box(json!({
            "points": {"t": "refs", "v": ["spoint:sk2:p0"]},
            "type": {"t": "choice", "v": "clearance"},
            "size": {"t": "choice", "v": "M5"},
            "style": {"t": "choice", "v": "counterbore"},
            "end": {"t": "choice", "v": "through_all"}
        }));
        let exp_m5_cbore = box_vol - PI * 2.75 * 2.75 * 20.0 - PI * (5.0 * 5.0 - 2.75 * 2.75) * 5.4;
        assert!((v_m5_cbore - exp_m5_cbore).abs() < 0.2, "M5 ISO4762 cbore vol={v_m5_cbore} != {exp_m5_cbore}");

        // Counterdrill: drill Ø5 thru + cdrill Ø10 x 3 mm + 90 deg cone (h = (10-5)/2 / tan(45) = 2.5 mm)
        let v_cdrill = run_hole_on_box(json!({
            "points": {"t": "refs", "v": ["spoint:sk2:p0"]},
            "type": {"t": "choice", "v": "drilled"},
            "diameter": {"t": "expr", "v": "5 mm"},
            "style": {"t": "choice", "v": "counterdrill"},
            "cdrill_diameter": {"t": "expr", "v": "10 mm"},
            "cdrill_depth": {"t": "expr", "v": "3 mm"},
            "cdrill_angle": {"t": "expr", "v": "90 deg"},
            "end": {"t": "choice", "v": "through_all"}
        }));
        let cone_h = 2.5_f64;
        let frustum_vol = (PI * cone_h / 3.0) * (5.0 * 5.0 + 5.0 * 2.5 + 2.5 * 2.5);
        let exp_cdrill = box_vol
            - PI * 2.5 * 2.5 * (20.0 - 3.0 - cone_h)
            - PI * 5.0 * 5.0 * 3.0
            - frustum_vol;
        assert!((v_cdrill - exp_cdrill).abs() < 0.3, "counterdrill vol={v_cdrill} != {exp_cdrill}");
    }

    #[test]
    fn cylinder_rim_chamfer_and_fillet_top_bottom_and_mirror_volume_parity() {
        use std::f64::consts::PI;

        // Solved 2-half-arc circle sketch (R = 10 mm) extruded 20 mm -> 3-face cylinder.
        let r = 10.0_f64;
        let h = 20.0_f64;
        let solved = json!({
            "sk1": {
                "points": { "c0": [0.0, 0.0] },
                "regions": [{
                    "id": "c1",
                    "area": PI * r * r,
                    "outer": [
                        {"type": "arc", "a": [r, 0.0], "b": [-r, 0.0], "center": [0.0, 0.0], "r": r, "ccw": true, "entity": "c1"},
                        {"type": "arc", "a": [-r, 0.0], "b": [r, 0.0], "center": [0.0, 0.0], "r": r, "ccw": true, "entity": "c1"}
                    ],
                    "holes": []
                }]
            }
        });
        let base_cyl = |extra_feat: Value| {
            json!({
                "type": "part_studio",
                "features": {
                    "sk1": {
                        "id": "sk1", "name": "Circ", "order": "A", "kind": "sketch",
                        "params": {
                            "plane": {"t": "refs", "v": ["plane:top"]},
                            "geometry": {"t": "json", "v": {"points": [], "entities": []}}
                        }
                    },
                    "ex1": {
                        "id": "ex1", "name": "Cyl", "order": "B", "kind": "extrude",
                        "params": {
                            "depth": {"t": "expr", "v": "20 mm"},
                            "operation": {"t": "choice", "v": "new"},
                            "profiles": {"t": "refs", "v": ["region:sk1:c1"]}
                        }
                    },
                    "op1": extra_feat
                }
            })
        };

        let cyl_vol = PI * r * r * h;
        let d = 2.0_f64;
        // Frustum removed from cylinder rim with (d_rad = d, d_h = d):
        // V_cyl_band = pi * R^2 * d, V_frustum = pi * d / 3 * (R^2 + R*(R-d) + (R-d)^2)
        // V_removed = pi * d * (R * d - d^2 / 3)
        let exp_chamf = cyl_vol - PI * d * (r * d - d * d / 3.0);
        let rf = 2.0_f64;
        let rt = r - rf;
        let v_fil_band = PI * (rt * rt * rf + 0.5 * PI * rt * rf * rf + (2.0 / 3.0) * rf.powi(3));
        let exp_fil = PI * r * r * (h - rf) + v_fil_band;

        for (label, feat, exp) in [
            (
                "top_ch",
                json!({
                    "id": "op1", "name": "TopCh", "order": "C", "kind": "chamfer",
                    "params": {
                        "edges": {"t": "refs", "v": ["edge:ex1.end|ex1.side.c1"]},
                        "type": {"t": "choice", "v": "equal"},
                        "distance": {"t": "expr", "v": "2 mm"}
                    }
                }),
                exp_chamf,
            ),
            (
                "bot_ch",
                json!({
                    "id": "op1", "name": "BotCh", "order": "C", "kind": "chamfer",
                    "params": {
                        "edges": {"t": "refs", "v": ["edge:ex1.start|ex1.side.c1"]},
                        "type": {"t": "choice", "v": "equal"},
                        "distance": {"t": "expr", "v": "2 mm"}
                    }
                }),
                exp_chamf,
            ),
            (
                "top_fil",
                json!({
                    "id": "op1", "name": "TopFil", "order": "C", "kind": "fillet",
                    "params": {
                        "edges": {"t": "refs", "v": ["edge:ex1.end|ex1.side.c1"]},
                        "radius": {"t": "expr", "v": "2 mm"}
                    }
                }),
                exp_fil,
            ),
            (
                "bot_fil",
                json!({
                    "id": "op1", "name": "BotFil", "order": "C", "kind": "fillet",
                    "params": {
                        "edges": {"t": "refs", "v": ["edge:ex1.start|ex1.side.c1"]},
                        "radius": {"t": "expr", "v": "2 mm"}
                    }
                }),
                exp_fil,
            ),
        ] {
            let tab = base_cyl(feat);
            let w = eval_studio_for_worker_with_solved(&tab, Some(&solved));
            assert!(w.eligible, "{label} failed: {:?}", w.fallback_reason);
            let v = occt_gprop::volume_properties(&w.bodies[0].shape, false, false)
                .unwrap()
                .mass();
            let rel = (v - exp).abs() / exp;
            assert!(rel < 1e-4, "{label}: vol={v:.4} exp={exp:.4} rel_err={rel:.3e}");
        }

        // Asymmetric chamfer on cylinder rim (`d1 = 1 mm`, `d2 = 3 mm`, `face:ex1.end`):
        // - `flip = false` measures `d1 = 1` radially on `ex1.end` and `d2 = 3` axially along wall:
        //   V_removed = pi * 3 * (10*1 - 1/3) = pi * 29.0
        // - `flip = true` swaps to `d_rad = 3`, `d_h = 1`:
        //   V_removed = pi * 1 * (10*3 - 9/3) = pi * 27.0
        let exp_unflipped = cyl_vol - PI * 3.0 * (r * 1.0 - 1.0 / 3.0);
        let exp_flipped = cyl_vol - PI * 1.0 * (r * 3.0 - 9.0 / 3.0);
        for (flip, exp_v) in [(false, exp_unflipped), (true, exp_flipped)] {
            let tab = base_cyl(json!({
                "id": "op1", "name": "AsymCylCh", "order": "C", "kind": "chamfer",
                "params": {
                    "edges": {"t": "refs", "v": ["face:ex1.end"]},
                    "type": {"t": "choice", "v": "two"},
                    "distance": {"t": "expr", "v": "1 mm"},
                    "distance2": {"t": "expr", "v": "3 mm"},
                    "flip": {"t": "bool", "v": flip}
                }
            }));
            let w = eval_studio_for_worker_with_solved(&tab, Some(&solved));
            assert!(w.eligible, "asym cyl chamfer flip={flip} failed: {:?}", w.fallback_reason);
            let v = occt_gprop::volume_properties(&w.bodies[0].shape, false, false)
                .unwrap()
                .mass();
            assert!(
                (v - exp_v).abs() / exp_v < 1e-4,
                "asym cyl chamfer flip={flip}: vol={v:.4} exp={exp_v:.4}"
            );
        }
    }

    #[test]
    fn transform_target_resolution_multi_solid_copy_index_and_aliases() {
        // 1. Disjoint 2-region extrude splits into `ex_multi.0` and `ex_multi.1` (matching `gc-features::push_new`).
        let tab = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1", "name": "TwoRects", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "a1", "x": 0.0, "y": 0.0}, {"id": "a2", "x": 10.0, "y": 0.0},
                                {"id": "a3", "x": 10.0, "y": 10.0}, {"id": "a4", "x": 0.0, "y": 10.0},
                                {"id": "b1", "x": 30.0, "y": 0.0}, {"id": "b2", "x": 40.0, "y": 0.0},
                                {"id": "b3", "x": 40.0, "y": 10.0}, {"id": "b4", "x": 30.0, "y": 10.0}
                            ],
                            "entities": [
                                {"id": "la1", "type": "line", "p1": "a1", "p2": "a2"},
                                {"id": "la2", "type": "line", "p1": "a2", "p2": "a3"},
                                {"id": "la3", "type": "line", "p1": "a3", "p2": "a4"},
                                {"id": "la4", "type": "line", "p1": "a4", "p2": "a1"},
                                {"id": "lb1", "type": "line", "p1": "b1", "p2": "b2"},
                                {"id": "lb2", "type": "line", "p1": "b2", "p2": "b3"},
                                {"id": "lb3", "type": "line", "p1": "b3", "p2": "b4"},
                                {"id": "lb4", "type": "line", "p1": "b4", "p2": "b1"}
                            ]
                        }}
                    }
                },
                "ex_multi": {
                    "id": "ex_multi", "name": "TwoBoxes", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:la1+la2+la3+la4", "region:sk1:lb1+lb2+lb3+lb4"]}
                    }
                },
                // Copy the 2nd body (`body_index == 1`) -> must create `tr_copy.1` (not `tr_copy.0`)!
                "tr_copy": {
                    "id": "tr_copy", "name": "CopySecond", "order": "C", "kind": "transform",
                    "params": {
                        "bodies": {"t": "refs", "v": ["body:ex_multi.1"]},
                        "dx": {"t": "expr", "v": "20 mm"},
                        "copy": {"t": "bool", "v": true}
                    }
                },
                // Move `tr_copy.1` using `entities` param & `part:` prefix!
                "tr_move_copy": {
                    "id": "tr_move_copy", "name": "MoveCopy", "order": "D", "kind": "transform",
                    "params": {
                        "entities": {"t": "refs", "v": ["part:tr_copy.1"]},
                        "dy": {"t": "expr", "v": "15 mm"}
                    }
                },
                // Move via `feature:ex_multi` (targets both `ex_multi.0` and `ex_multi.1`).
                "tr_feat": {
                    "id": "tr_feat", "name": "MoveFeat", "order": "E", "kind": "transform",
                    "params": {
                        "parts": {"t": "refs", "v": ["feature:ex_multi"]},
                        "dz": {"t": "expr", "v": "5 mm"}
                    }
                }
            }
        });
        let w = eval_studio_for_worker(&tab);
        assert!(w.eligible, "multi-solid transform failed: {:?}", w.fallback_reason);
        assert_eq!(w.bodies.len(), 3);
        let ids: Vec<&str> = w.bodies.iter().map(|b| b.id.as_str()).collect();
        assert_eq!(ids, vec!["ex_multi.0", "ex_multi.1", "tr_copy.1"]);
        // Verify `tr_copy.1` moved +20 in X and +15 in Y (so bbox is [50..60, 15..25, 0..10]).
        let copy_bb = shape_bbox(&w.bodies[2].shape).unwrap();
        assert!((copy_bb[0] - 50.0).abs() < 1e-3 && (copy_bb[1] - 15.0).abs() < 1e-3, "copy_bb={copy_bb:?}");
        // Verify `ex_multi.0` moved +5 in Z.
        let b0_bb = shape_bbox(&w.bodies[0].shape).unwrap();
        assert!((b0_bb[2] - 5.0).abs() < 1e-3, "b0_bb={b0_bb:?}");

        // 2. Body creation order preserved on `add` merge (`f_z` created before `f_a` -> keeps `f_z`,
        //    and aliases `f_a -> f_z` so a transform targeting `body:f_a` still resolves).
        let tab_order = json!({
            "type": "part_studio",
            "features": {
                "sk_z": rect_sketch("sk_z", "A", "plane:top", 0.0, 0.0, 10.0, 10.0),
                "f_z": {
                    "id": "f_z", "name": "First", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk_z:l1+l2+l3+l4"]}
                    }
                },
                "sk_a": rect_sketch("sk_a", "C", "plane:top", 20.0, 0.0, 30.0, 10.0),
                "f_a": {
                    "id": "f_a", "name": "Second", "order": "D", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk_a:l1+l2+l3+l4"]}
                    }
                },
                "sk_bridge": rect_sketch("sk_bridge", "E", "plane:top", 8.0, 2.0, 22.0, 8.0),
                "f_bridge": {
                    "id": "f_bridge", "name": "Bridge", "order": "F", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "add"},
                        "profiles": {"t": "refs", "v": ["region:sk_bridge:l1+l2+l3+l4"]}
                    }
                },
                "tr_z": {
                    "id": "tr_z", "name": "MoveZ", "order": "G", "kind": "transform",
                    "params": {
                        "bodies": {"t": "refs", "v": ["body:f_z"]},
                        "dz": {"t": "expr", "v": "2 mm"}
                    }
                },
                "tr_a_alias": {
                    "id": "tr_a_alias", "name": "MoveAliasA", "order": "H", "kind": "transform",
                    "params": {
                        "bodies": {"t": "refs", "v": ["body:f_a"]},
                        "dz": {"t": "expr", "v": "3 mm"}
                    }
                }
            }
        });
        let w2 = eval_studio_for_worker(&tab_order);
        assert!(w2.eligible, "body creation order merge + transform failed: {:?}", w2.fallback_reason);
        assert_eq!(w2.bodies.len(), 1);
        assert_eq!(w2.bodies[0].id, "f_z");
        let bb = shape_bbox(&w2.bodies[0].shape).unwrap();
        assert!((bb[2] - 5.0).abs() < 1e-3, "expected dz=2+3=5, got bb={bb:?}");
    }

    #[test]
    fn hole_target_resolution_datum_plane_l_bracket_scope_and_sheet_metal() {
        use std::f64::consts::PI;

        // 1. Hole sketch on an offset datum plane 10 mm ABOVE a 40x40x10 block (`Z in [0, 10]`,
        //    datum plane at `Z = 20`): ray-cast `choose_drill_dir` must drill DOWN (`-Z`) into the block.
        let tab_datum = json!({
            "type": "part_studio",
            "features": {
                "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 40.0, 40.0),
                "ex1": {
                    "id": "ex1", "name": "Block", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                    }
                },
                "pl1": {
                    "id": "pl1", "name": "AbovePlane", "order": "C", "kind": "plane",
                    "params": {
                        "method": {"t": "choice", "v": "offset"},
                        "reference": {"t": "refs", "v": ["plane:top"]},
                        "offset": {"t": "expr", "v": "20 mm"}
                    }
                },
                "sk2": {
                    "id": "sk2", "name": "HolePt", "order": "D", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["feature:pl1"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "p0", "x": 20.0, "y": 20.0}],
                            "entities": []
                        }}
                    }
                },
                "h1": {
                    "id": "h1", "name": "ThruHole", "order": "E", "kind": "hole",
                    "params": {
                        "points": {"t": "refs", "v": ["spoint:sk2:p0"]},
                        "type": {"t": "choice", "v": "drilled"},
                        "diameter": {"t": "expr", "v": "6 mm"},
                        "end": {"t": "choice", "v": "through_all"}
                    }
                }
            }
        });
        let w_dat = eval_studio_for_worker(&tab_datum);
        assert!(w_dat.eligible, "datum plane hole failed: {:?}", w_dat.fallback_reason);
        let v_dat = occt_gprop::volume_properties(&w_dat.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        let exp_dat = 40.0 * 40.0 * 10.0 - PI * 3.0 * 3.0 * 10.0;
        assert!((v_dat - exp_dat).abs() < 0.2, "datum hole vol={v_dat} != {exp_dat}");

        // 2. Two stacked blocks (`ex1` at Z=[0,10], `ex2` at Z=[15,25]) with `merge_scope: ["body:ex1"]`:
        //    hole cuts ONLY `ex1` and leaves `ex2` untouched!
        let tab_scope = json!({
            "type": "part_studio",
            "features": {
                "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 30.0, 30.0),
                "ex1": {
                    "id": "ex1", "name": "BotPlate", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                    }
                },
                "pl2": {
                    "id": "pl2", "name": "UpperPlane", "order": "C", "kind": "plane",
                    "params": {
                        "method": {"t": "choice", "v": "offset"},
                        "reference": {"t": "refs", "v": ["plane:top"]},
                        "offset": {"t": "expr", "v": "15 mm"}
                    }
                },
                "sk2": rect_sketch("sk2", "D", "feature:pl2", 0.0, 0.0, 30.0, 30.0),
                "ex2": {
                    "id": "ex2", "name": "TopPlate", "order": "E", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk2:l1+l2+l3+l4"]}
                    }
                },
                "sk_h": {
                    "id": "sk_h", "name": "HolePt", "order": "F", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["face:ex2.end"]},
                        "origin": {"t": "choice", "v": "projected"},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "p0", "x": 15.0, "y": 15.0}],
                            "entities": []
                        }}
                    }
                },
                "h1": {
                    "id": "h1", "name": "ScopedHole", "order": "G", "kind": "hole",
                    "params": {
                        "points": {"t": "refs", "v": ["spoint:sk_h:p0"]},
                        "type": {"t": "choice", "v": "drilled"},
                        "diameter": {"t": "expr", "v": "8 mm"},
                        "end": {"t": "choice", "v": "through_all"},
                        "merge_scope": {"t": "refs", "v": ["body:ex1"]}
                    }
                }
            }
        });
        let w_sc = eval_studio_for_worker(&tab_scope);
        assert!(w_sc.eligible, "scoped hole failed: {:?}", w_sc.fallback_reason);
        assert_eq!(w_sc.bodies.len(), 2);
        let v1 = occt_gprop::volume_properties(&w_sc.bodies[0].shape, false, false).unwrap().mass();
        let v2 = occt_gprop::volume_properties(&w_sc.bodies[1].shape, false, false).unwrap().mass();
        assert!((v1 - (9000.0 - PI * 16.0 * 10.0)).abs() < 0.2, "ex1 vol={v1}");
        assert!((v2 - 9000.0).abs() < 0.2, "ex2 should be untouched, vol={v2}");

        // 3. `sheet_metal` base + `hole` succeeds via corpus evaluator (no "hole has no target body").
        let doc_sm = json!({
            "id": "sm_doc",
            "tabs": {
                "t1": {
                    "id": "t1",
                    "kind": {
                        "type": "part_studio",
                        "features": {
                            "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 50.0, 30.0),
                            "sm1": {
                                "id": "sm1", "name": "SheetBase", "order": "B", "kind": "sheet_metal",
                                "params": {
                                    "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]},
                                    "thickness": {"t": "expr", "v": "2 mm"}
                                }
                            },
                            "sk2": {
                                "id": "sk2", "name": "HolePt", "order": "C", "kind": "sketch",
                                "params": {
                                    "plane": {"t": "refs", "v": ["face:sm1.end"]},
                                    "origin": {"t": "choice", "v": "projected"},
                                    "geometry": {"t": "json", "v": {
                                        "points": [{"id": "p0", "x": 25.0, "y": 15.0}],
                                        "entities": []
                                    }}
                                }
                            },
                            "h1": {
                                "id": "h1", "name": "Hole", "order": "D", "kind": "hole",
                                "params": {
                                    "points": {"t": "refs", "v": ["spoint:sk2:p0"]},
                                    "type": {"t": "choice", "v": "drilled"},
                                    "diameter": {"t": "expr", "v": "6 mm"},
                                    "end": {"t": "choice", "v": "through_all"}
                                }
                            }
                        }
                    }
                }
            }
        });
        let rep = eval_document_value_with_solved("sm_doc", &doc_sm, false, None);
        let st = &rep.studios[0];
        assert!(
            st.features.iter().all(|f| f.outcome == FeatureOutcome::Ok),
            "sheet_metal+hole outcomes: {:?}",
            st.features.iter().map(|f| (&f.id, &f.outcome)).collect::<Vec<_>>()
        );
        let v_sm = st.bodies[0].metrics.volume.unwrap();
        let exp_sm = 50.0 * 30.0 * 2.0 - PI * 3.0 * 3.0 * 2.0;
        assert!((v_sm - exp_sm).abs() < 0.2, "sheet_metal hole vol={v_sm} != {exp_sm}");
    }

    #[test]
    fn face_and_edge_ref_preservation_split_hash_blend_coplanar_and_shell() {
        // 1. Fillet generates `{fid}.fillet.{edge_name}`, coplanar `add` allows resolving
        //    `edge:ex1.end|ex2.side.l1` even across un-unified coplanar top faces,
        //    and `edge:<faceA#2>|<faceB>` (with `#2` on a component face!) resolves cleanly.
        let tab = json!({
            "type": "part_studio",
            "features": {
                "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
                "ex1": {
                    "id": "ex1", "name": "Base", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                    }
                },
                "sk2": rect_sketch("sk2", "C", "plane:top", 18.0, 0.0, 40.0, 20.0),
                "ex2": {
                    "id": "ex2", "name": "Ext", "order": "D", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "add"},
                        "profiles": {"t": "refs", "v": ["region:sk2:l1+l2+l3+l4"]}
                    }
                },
                // Reference an edge on `ex2`'s side using `ex1.end` (coplanar with `ex2.end`!)
                "ch1": {
                    "id": "ch1", "name": "CoplanarEdgeChamfer", "order": "E", "kind": "chamfer",
                    "params": {
                        "edges": {"t": "refs", "v": ["edge:ex2.side.l2|ex1.end"]},
                        "type": {"t": "choice", "v": "equal"},
                        "distance": {"t": "expr", "v": "2 mm"}
                    }
                },
                // Unify coplanar faces and verify face alias for `ex2.end` still works in a sketch!
                "u1": {
                    "id": "u1", "name": "Unify", "order": "F", "kind": "unify",
                    "params": {}
                },
                "sk3": {
                    "id": "sk3", "name": "OnAliasedFace", "order": "G", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["face:ex2.end"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "p0", "x": 10.0, "y": 10.0}],
                            "entities": []
                        }}
                    }
                },
                // Sketch on generated chamfer face `{fid}.chamfer.*` or `.top` alias.
                "sk4": {
                    "id": "sk4", "name": "OnTopAlias", "order": "H", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["face:ex1.top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "p0", "x": 5.0, "y": 5.0}],
                            "entities": []
                        }}
                    }
                }
            }
        });
        let w = eval_studio_for_worker(&tab);
        assert!(w.eligible, "coplanar edge + unify alias failed: {:?}", w.fallback_reason);
        // Chamfer face must carry a `ch1.chamfer.` name and volume must be 40*20*10 - 0.5*2*2*20 = 7960.
        assert!(
            w.bodies[0].face_names.iter().any(|n| n.starts_with("ch1.chamfer.")),
            "expected ch1.chamfer.* face name, got {:?}",
            w.bodies[0].face_names
        );
        let v = occt_gprop::volume_properties(&w.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        assert!((v - 7960.0).abs() < 0.2, "vol={v} != 7960");

        // 2. Shell names offset faces `{fid}.offset.{orig_face}` and `edge:` with `#2` on a
        //    component face resolves cleanly (reversed order too!).
        let tab_shell = json!({
            "type": "part_studio",
            "features": {
                "sk1": rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
                "ex1": {
                    "id": "ex1", "name": "Box", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "15 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
                    }
                },
                "sh1": {
                    "id": "sh1", "name": "Shell", "order": "C", "kind": "shell",
                    "params": {
                        "faces": {"t": "refs", "v": ["face:ex1.end"]},
                        "thickness": {"t": "expr", "v": "2 mm"}
                    }
                }
            }
        });
        let w_sh = eval_studio_for_worker(&tab_shell);
        assert!(w_sh.eligible, "shell failed: {:?}", w_sh.fallback_reason);
        assert!(
            w_sh.bodies[0].face_names.iter().any(|n| n == "sh1.offset.ex1.start"),
            "expected sh1.offset.ex1.start, got {:?}",
            w_sh.bodies[0].face_names
        );

        // 3. Direct edge lookup with `#2` on a component face name (previously broken by `split_once('#')`).
        let mut st = EvalState::new(HashSet::new());
        let sk_f = eval_sketch("sk1", rect_sketch("sk1", "A", "plane:top", 0.0, 0.0, 10.0, 10.0)["params"].as_object().unwrap(), None, &mut st);
        assert_eq!(sk_f, FeatureOutcome::Ok);
        let ex_params = json!({
            "depth": {"t": "expr", "v": "10 mm"},
            "operation": {"t": "choice", "v": "new"},
            "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]}
        });
        assert_eq!(eval_extrude("ex1", ex_params.as_object().unwrap(), &HashMap::new(), &mut st), FeatureOutcome::Ok);
        // Simulate a split side face named `ex1.side.l1#2`.
        let mut fnames = st.body_face_names["ex1"].clone();
        for n in &mut fnames {
            if n == "ex1.side.l1" {
                *n = "ex1.side.l1#2".to_string();
            }
        }
        let sh = st.bodies["ex1"].clone();
        st.set_body("ex1".to_string(), sh, fnames);
        assert!(
            st.find_edge("edge:ex1.side.l1#2|ex1.end").is_some(),
            "failed to find edge with `#2` on first component face"
        );
        assert!(
            st.find_edge("edge:ex1.end|ex1.side.l1#2").is_some(),
            "failed to find edge with `#2` on second component face"
        );
        assert!(
            st.find_edge("edge:ex1.e0").is_some(),
            "failed to find edge via `edge:<body_id>.e<N>`"
        );
    }

    #[test]
    fn sweep_path_helix_spiral_composite_curve_multi_sline_and_edge() {
        // 1. 3D `helix` feature + `sweep` referencing `curve:hx1:helix` (previously failed with
        //    `sweep path: path unknown curve feature hx1`)!
        let tab_helix = json!({
            "type": "part_studio",
            "features": {
                "hx1": {
                    "id": "hx1", "name": "CoilPath", "order": "A", "kind": "helix",
                    "params": {
                        "type": {"t": "choice", "v": "helix"},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "radius": {"t": "expr", "v": "10 mm"},
                        "pitch": {"t": "expr", "v": "8 mm"},
                        "turns": {"t": "expr", "v": "2"},
                        "handedness": {"t": "choice", "v": "right"}
                    }
                },
                "sk_p": {
                    "id": "sk_p", "name": "WireSec", "order": "B", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "c", "x": 10.0, "y": 0.0}],
                            "entities": [{"id": "w", "type": "circle", "center": "c", "r": 1.2}]
                        }}
                    }
                },
                "sw1": {
                    "id": "sw1", "name": "Spring", "order": "C", "kind": "sweep",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk_p:w"]},
                        "path": {"t": "refs", "v": ["curve:hx1:helix"]},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }
            }
        });
        let w_hx = eval_studio_for_worker(&tab_helix);
        assert!(w_hx.eligible, "helix sweep failed: {:?}", w_hx.fallback_reason);
        let v_hx = occt_gprop::volume_properties(&w_hx.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        assert!(v_hx > 400.0 && v_hx < 700.0, "helix sweep vol out of range: {v_hx}");

        // 2. `composite_curve` of multi-entity `sline:` path (line + tangent 90° arc + line)
        //    referenced via `curve:cc1:path`, verifying `{fid}.start` / `{fid}.end` naming,
        //    plus a 2D `spiral` curve feature.
        let tab_cc = json!({
            "type": "part_studio",
            "features": {
                "sk_path": {
                    "id": "sk_path", "name": "ElbowPath", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "p0", "x": 0.0, "y": 0.0},
                                {"id": "p1", "x": 0.0, "y": 15.0},
                                {"id": "pc", "x": 10.0, "y": 15.0},
                                {"id": "p2", "x": 10.0, "y": 25.0},
                                {"id": "p3", "x": 25.0, "y": 25.0}
                            ],
                            "entities": [
                                {"id": "l1", "type": "line", "p1": "p0", "p2": "p1"},
                                {"id": "a1", "type": "arc", "center": "pc", "start": "p2", "end": "p1"},
                                {"id": "l2", "type": "line", "p1": "p2", "p2": "p3"}
                            ]
                        }}
                    }
                },
                "cc1": {
                    "id": "cc1", "name": "CompPath", "order": "B", "kind": "composite_curve",
                    "params": {
                        "curves": {"t": "refs", "v": ["sline:sk_path:l1", "sline:sk_path:a1", "sline:sk_path:l2"]}
                    }
                },
                "sk_prof": rect_sketch("sk_prof", "C", "plane:top", -2.0, -2.0, 2.0, 2.0),
                "sw_cc": {
                    "id": "sw_cc", "name": "SweepComp", "order": "D", "kind": "sweep",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk_prof:l1+l2+l3+l4"]},
                        "path": {"t": "refs", "v": ["curve:cc1:path"]},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                // Also verify a model `edge:` path sweep along a straight edge of `sw_cc`!
                "sk_sp": {
                    "id": "sk_sp", "name": "Spiral", "order": "E", "kind": "helix",
                    "params": {
                        "type": {"t": "choice", "v": "spiral"},
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "radius": {"t": "expr", "v": "5 mm"},
                        "pitch": {"t": "expr", "v": "6 mm"},
                        "turns": {"t": "expr", "v": "1.5"}
                    }
                },
                "sk_wire": {
                    "id": "sk_wire", "name": "SpiralSec", "order": "F", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "c", "x": 5.0, "y": 0.0}],
                            "entities": [{"id": "r", "type": "circle", "center": "c", "r": 0.8}]
                        }}
                    }
                },
                "sw_sp": {
                    "id": "sw_sp", "name": "SweepSpiral", "order": "G", "kind": "sweep",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk_wire:r"]},
                        "path": {"t": "refs", "v": ["curve:sk_sp"]},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }
            }
        });
        let w_cc = eval_studio_for_worker(&tab_cc);
        assert!(w_cc.eligible, "composite_curve + spiral sweep failed: {:?}", w_cc.fallback_reason);
        assert_eq!(w_cc.bodies.len(), 2);
        assert!(
            w_cc.bodies[0].face_names.iter().any(|n| n == "sw_cc.start")
                && w_cc.bodies[0].face_names.iter().any(|n| n == "sw_cc.end"),
            "sweep missing start/end face names: {:?}",
            w_cc.bodies[0].face_names
        );
        let v_sp = occt_gprop::volume_properties(&w_cc.bodies[1].shape, false, false)
            .unwrap()
            .mass();
        assert!(v_sp > 100.0, "spiral sweep vol too small: {v_sp}");
    }

    #[test]
    fn repro_01a28cfc_pen_revolve_and_clip_fuse() {
        let seg = |a: [f64; 2], b: [f64; 2], entity: &str| {
            json!({"type": "line", "a": a, "b": b, "entity": entity})
        };
        let tab = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1", "name": "PenProfile", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:front"]},
                        "origin": {"t": "choice", "v": "projected"},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "tp0", "x": 0.0, "y": 0.0},
                                {"id": "tp1", "x": 0.5, "y": 0.0},
                                {"id": "tp2", "x": 0.5, "y": 1.0},
                                {"id": "tp3", "x": 3.0, "y": 12.0},
                                {"id": "tp4", "x": 0.0, "y": 12.0},
                                {"id": "gp0", "x": 0.0, "y": 12.0},
                                {"id": "gp1", "x": 3.0, "y": 12.0},
                                {"id": "gp2", "x": 4.2, "y": 16.0},
                                {"id": "gp3", "x": 4.2, "y": 40.0},
                                {"id": "gp4", "x": 0.0, "y": 40.0},
                                {"id": "bp0", "x": 0.0, "y": 40.0},
                                {"id": "bp1", "x": 4.6, "y": 40.0},
                                {"id": "bp2", "x": 4.6, "y": 132.0},
                                {"id": "bp3", "x": 4.0, "y": 135.0},
                                {"id": "bp4", "x": 0.0, "y": 135.0},
                                {"id": "up0", "x": 0.0, "y": 135.0},
                                {"id": "up1", "x": 2.5, "y": 135.0},
                                {"id": "up2", "x": 2.5, "y": 141.0},
                                {"id": "up3", "x": 2.0, "y": 142.0},
                                {"id": "up4", "x": 0.0, "y": 142.0}
                            ],
                            "entities": [
                                {"id": "tip_e1", "type": "line", "p1": "tp0", "p2": "tp1"},
                                {"id": "tip_e2", "type": "line", "p1": "tp1", "p2": "tp2"},
                                {"id": "tip_e3", "type": "line", "p1": "tp2", "p2": "tp3"},
                                {"id": "tip_e4", "type": "line", "p1": "tp3", "p2": "tp4"},
                                {"id": "tip_e5", "type": "line", "p1": "tp4", "p2": "tp0"},
                                {"id": "grip_e1", "type": "line", "p1": "gp0", "p2": "gp1"},
                                {"id": "grip_e2", "type": "line", "p1": "gp1", "p2": "gp2"},
                                {"id": "grip_e3", "type": "line", "p1": "gp2", "p2": "gp3"},
                                {"id": "grip_e4", "type": "line", "p1": "gp3", "p2": "gp4"},
                                {"id": "grip_e5", "type": "line", "p1": "gp4", "p2": "gp0"},
                                {"id": "barrel_e1", "type": "line", "p1": "bp0", "p2": "bp1"},
                                {"id": "barrel_e2", "type": "line", "p1": "bp1", "p2": "bp2"},
                                {"id": "barrel_e3", "type": "line", "p1": "bp2", "p2": "bp3"},
                                {"id": "barrel_e4", "type": "line", "p1": "bp3", "p2": "bp4"},
                                {"id": "barrel_e5", "type": "line", "p1": "bp4", "p2": "bp0"},
                                {"id": "button_e1", "type": "line", "p1": "up0", "p2": "up1"},
                                {"id": "button_e2", "type": "line", "p1": "up1", "p2": "up2"},
                                {"id": "button_e3", "type": "line", "p1": "up2", "p2": "up3"},
                                {"id": "button_e4", "type": "line", "p1": "up3", "p2": "up4"},
                                {"id": "button_e5", "type": "line", "p1": "up4", "p2": "up0"}
                            ]
                        }}
                    }
                },
                "rev_tip": {
                    "id": "rev_tip", "name": "Tip", "order": "B", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:tip_e1+tip_e2+tip_e3+tip_e4+tip_e5"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "rev_grip": {
                    "id": "rev_grip", "name": "Grip", "order": "C", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:grip_e2+grip_e3+grip_e4+grip_e5+tip_e4"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "rev_barrel": {
                    "id": "rev_barrel", "name": "Barrel", "order": "D", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:barrel_e1+barrel_e2+barrel_e3+barrel_e4+barrel_e5+grip_e4"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "rev_button": {
                    "id": "rev_button", "name": "Button", "order": "E", "kind": "revolve",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:barrel_e4+button_e2+button_e3+button_e4+button_e5"]},
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "end": {"t": "choice", "v": "full"},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "sk2": {
                    "id": "sk2", "name": "ClipProfile", "order": "F", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:right"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "cp0", "x": 4.2, "y": 126.0},
                                {"id": "cp1", "x": 4.2, "y": 133.0},
                                {"id": "cp2", "x": 6.6, "y": 133.0},
                                {"id": "cp3", "x": 6.6, "y": 98.0},
                                {"id": "cp4", "x": 6.0, "y": 95.0},
                                {"id": "cp5", "x": 5.4, "y": 95.0},
                                {"id": "cp6", "x": 5.4, "y": 126.0}
                            ],
                            "entities": [
                                {"id": "clip_e1", "type": "line", "p1": "cp0", "p2": "cp1"},
                                {"id": "clip_e2", "type": "line", "p1": "cp1", "p2": "cp2"},
                                {"id": "clip_e3", "type": "line", "p1": "cp2", "p2": "cp3"},
                                {"id": "clip_e4", "type": "line", "p1": "cp3", "p2": "cp4"},
                                {"id": "clip_e5", "type": "line", "p1": "cp4", "p2": "cp5"},
                                {"id": "clip_e6", "type": "line", "p1": "cp5", "p2": "cp6"},
                                {"id": "clip_e7", "type": "line", "p1": "cp6", "p2": "cp0"}
                            ]
                        }}
                    }
                },
                "ex_clip": {
                    "id": "ex_clip", "name": "Clip", "order": "G", "kind": "extrude",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk2:clip_e1+clip_e2+clip_e3+clip_e4+clip_e5+clip_e6+clip_e7"]},
                        "depth": {"t": "expr", "v": "3 mm"},
                        "end": {"t": "choice", "v": "symmetric"},
                        "operation": {"t": "choice", "v": "add"},
                        "merge_scope": {"t": "refs", "v": ["body:rev_barrel"]}
                    }
                }
            }
        });

        let solved = json!({
            "sk1": {
                "regions": [
                    {
                        "id": "tip_e1+tip_e2+tip_e3+tip_e4+tip_e5",
                        "area": 20.0,
                        "outer": [
                            seg([0.0, 0.0], [0.5, 0.0], "tip_e1"),
                            seg([0.5, 0.0], [0.5, 1.0], "tip_e2"),
                            seg([0.5, 1.0], [3.0, 12.0], "tip_e3"),
                            seg([3.0, 12.0], [0.0, 12.0], "tip_e4"),
                            seg([0.0, 12.0], [0.0, 0.0], "tip_e5")
                        ],
                        "holes": []
                    },
                    {
                        "id": "grip_e2+grip_e3+grip_e4+grip_e5+tip_e4",
                        "area": 115.2,
                        "outer": [
                            seg([0.0, 12.0], [3.0, 12.0], "tip_e4"),
                            seg([3.0, 12.0], [4.2, 16.0], "grip_e2"),
                            seg([4.2, 16.0], [4.2, 40.0], "grip_e3"),
                            seg([4.2, 40.0], [0.0, 40.0], "grip_e4"),
                            seg([0.0, 40.0], [0.0, 12.0], "grip_e5")
                        ],
                        "holes": []
                    },
                    {
                        "id": "barrel_e1+barrel_e2+barrel_e3+barrel_e4+barrel_e5+grip_e4",
                        "area": 436.1,
                        "outer": [
                            seg([0.0, 40.0], [4.2, 40.0], "grip_e4"),
                            seg([4.2, 40.0], [4.6, 40.0], "barrel_e1"),
                            seg([4.6, 40.0], [4.6, 132.0], "barrel_e2"),
                            seg([4.6, 132.0], [4.0, 135.0], "barrel_e3"),
                            seg([4.0, 135.0], [2.5, 135.0], "barrel_e4"),
                            seg([2.5, 135.0], [0.0, 135.0], "barrel_e4"),
                            seg([0.0, 135.0], [0.0, 40.0], "barrel_e5")
                        ],
                        "holes": []
                    },
                    {
                        "id": "barrel_e4+button_e2+button_e3+button_e4+button_e5",
                        "area": 17.25,
                        "outer": [
                            seg([0.0, 135.0], [2.5, 135.0], "barrel_e4"),
                            seg([2.5, 135.0], [2.5, 141.0], "button_e2"),
                            seg([2.5, 141.0], [2.0, 142.0], "button_e3"),
                            seg([2.0, 142.0], [0.0, 142.0], "button_e4"),
                            seg([0.0, 142.0], [0.0, 135.0], "button_e5")
                        ],
                        "holes": []
                    }
                ]
            },
            "sk2": {
                "regions": [
                    {
                        "id": "clip_e1+clip_e2+clip_e3+clip_e4+clip_e5+clip_e6+clip_e7",
                        "area": 50.0,
                        "outer": [
                            seg([4.2, 126.0], [4.2, 133.0], "clip_e1"),
                            seg([4.2, 133.0], [6.6, 133.0], "clip_e2"),
                            seg([6.6, 133.0], [6.6, 98.0], "clip_e3"),
                            seg([6.6, 98.0], [6.0, 95.0], "clip_e4"),
                            seg([6.0, 95.0], [5.4, 95.0], "clip_e5"),
                            seg([5.4, 95.0], [5.4, 126.0], "clip_e6"),
                            seg([5.4, 126.0], [4.2, 126.0], "clip_e7")
                        ],
                        "holes": []
                    }
                ]
            }
        });

        let w = eval_studio_for_worker_with_solved(&tab, Some(&solved));
        assert!(w.eligible, "worker ineligible: {:?}", w.fallback_reason);
        assert_eq!(w.bodies.len(), 4);
        let mut total_vol = 0.0;
        let mut by_id = HashMap::new();
        for b in &w.bodies {
            assert!(b.valid, "body `{}` invalid", b.id);
            let m = measure_shape(&b.shape, true);
            assert!(
                m.notes.is_empty(),
                "body `{}` had measure_shape notes: {:?}",
                b.id,
                m.notes
            );
            let v = m.volume.expect("volume should succeed");
            assert!(m.area.is_some_and(|a| a > 0.0), "area missing on {}", b.id);
            assert!(
                m.triangles.is_some_and(|t| t > 0),
                "meshing produced 0 triangles on {}",
                b.id
            );
            by_id.insert(b.id.clone(), v);
            total_vol += v;
        }
        assert!((by_id["rev_tip"] - 124.6165).abs() < 1e-3);
        assert!((by_id["rev_grip"] - 1494.3928).abs() < 1e-3);
        assert!((by_id["rev_barrel"] - 6443.2931).abs() < 1e-3);
        assert!((by_id["rev_button"] - 133.7795).abs() < 1e-3);
        assert!(
            (total_vol - 8196.0819).abs() < 1e-4,
            "expected total_vol ≈ 8196.0819, got {total_vol:.6}"
        );
    }

    #[test]
    fn mirror_pattern_transform_body_ids_and_skipped_cascades() {
        // 1. Canonical gc-features body IDs + backward-compatible aliases for mirror,
        //    linear_pattern, circular_pattern, and transform(copy: true).
        let tab_ids = json!({
            "type": "part_studio",
            "features": {
                "sk1": rect_sketch("sk1", "A", "plane:top", 5.0, 5.0, 15.0, 15.0),
                "ex1": {
                    "id": "ex1", "name": "Base", "order": "B", "kind": "extrude",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l4"]},
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "mir1": {
                    "id": "mir1", "name": "Mirror", "order": "C", "kind": "mirror",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:right"]},
                        "targets": {"t": "refs", "v": ["body:ex1"]}
                    }
                },
                "lp1": {
                    "id": "lp1", "name": "LinPat", "order": "D", "kind": "linear_pattern",
                    "params": {
                        "direction": {"t": "refs", "v": ["axis:y"]},
                        "spacing": {"t": "expr", "v": "25 mm"},
                        "count": {"t": "expr", "v": "3"},
                        "targets": {"t": "refs", "v": ["body:ex1"]}
                    }
                },
                "cp1": {
                    "id": "cp1", "name": "CircPat", "order": "E", "kind": "circular_pattern",
                    "params": {
                        "axis": {"t": "refs", "v": ["axis:z"]},
                        "count": {"t": "expr", "v": "3"},
                        "angle": {"t": "expr", "v": "360 deg"},
                        "targets": {"t": "refs", "v": ["body:ex1"]}
                    }
                },
                "tr_cp": {
                    "id": "tr_cp", "name": "CopyBase", "order": "F", "kind": "transform",
                    "params": {
                        "bodies": {"t": "refs", "v": ["body:ex1"]},
                        "dz": {"t": "expr", "v": "30 mm"},
                        "copy": {"t": "bool", "v": true}
                    }
                },
                // Transform targeting mirror alias `body:mir1.m0`, linear pattern alias `body:lp1.p1`,
                // circular pattern alias `body:cp1.p1`, and transform copy canonical `body:tr_cp.0`.
                "tr_aliases": {
                    "id": "tr_aliases", "name": "MoveAliases", "order": "G", "kind": "transform",
                    "params": {
                        "bodies": {"t": "refs", "v": [
                            "body:mir1.m0",
                            "body:ex1.mir1.m0",
                            "body:lp1.p1",
                            "body:lp1.p2",
                            "body:cp1.p1",
                            "body:tr_cp.0"
                        ]},
                        "dz": {"t": "expr", "v": "5 mm"},
                        "copy": {"t": "bool", "v": false}
                    }
                }
            }
        });
        let w = eval_studio_for_worker(&tab_ids);
        assert!(w.eligible, "worker ineligible: {:?}", w.fallback_reason);
        let body_ids: Vec<&str> = w.bodies.iter().map(|b| b.id.as_str()).collect();
        assert_eq!(
            body_ids,
            vec![
                "ex1",
                "mir1.0.ex1",
                "lp1.0.ex1",
                "lp1.1.ex1",
                "cp1.0.ex1",
                "cp1.1.ex1",
                "tr_cp.0",
            ],
            "body IDs must match gc-features exactly"
        );
        // Verify `mir1.0.ex1` moved up by dz=5 mm (z in [5, 15]).
        let mir_bb = shape_bbox(&w.bodies[1].shape).unwrap();
        assert!((mir_bb[2] - 5.0).abs() < 1e-4 && (mir_bb[5] - 15.0).abs() < 1e-4);

        // 2. Skipped-feature cascades (`frame` -> `.m0/.m1`, `mirror` -> `.0.<frame>.m0`, `import` -> `.p1`)
        //    must emit `Skipped`, while a genuine missing body or suppressed feature still emits `Err`.
        let doc_skipped = json!({
            "tabs": {
                "t1": {
                    "name": "SkippedCascade",
                    "kind": {
                        "type": "part_studio",
                        "features": {
                            "fmwjp7wjnw5qr": {
                                "id": "fmwjp7wjnw5qr", "name": "Frame", "order": "A", "kind": "frame",
                                "params": {}
                            },
                            "fmwjp8dr8ni31": {
                                "id": "fmwjp8dr8ni31", "name": "MirrorFrame", "order": "B", "kind": "mirror",
                                "params": {
                                    "plane": {"t": "refs", "v": ["plane:right"]},
                                    "targets": {"t": "refs", "v": ["body:fmwjp7wjnw5qr.m0"]}
                                }
                            },
                            "tr_frame": {
                                "id": "tr_frame", "name": "TransformFrame", "order": "C", "kind": "transform",
                                "params": {
                                    "bodies": {"t": "refs", "v": [
                                        "body:fmwjp7wjnw5qr.m0",
                                        "body:fmwjp7wjnw5qr.m1",
                                        "body:fmwjp8dr8ni31.0.fmwjp7wjnw5qr.m0"
                                    ]},
                                    "dx": {"t": "expr", "v": "10 mm"}
                                }
                            },
                            "fmwub20jn8qua1": {
                                "id": "fmwub20jn8qua1", "name": "ImportStep", "order": "D", "kind": "import",
                                "params": {}
                            },
                            "tr_import": {
                                "id": "tr_import", "name": "TransformImport", "order": "E", "kind": "transform",
                                "params": {
                                    "bodies": {"t": "refs", "v": ["body:fmwub20jn8qua1.p1"]},
                                    "dy": {"t": "expr", "v": "20 mm"}
                                }
                            },
                            "ex_suppressed": {
                                "id": "ex_suppressed", "name": "Suppressed", "order": "F", "kind": "extrude",
                                "suppressed": true,
                                "params": {}
                            },
                            "tr_genuine_err": {
                                "id": "tr_genuine_err", "name": "MissingBody", "order": "G", "kind": "transform",
                                "params": {
                                    "bodies": {"t": "refs", "v": ["body:ex_suppressed"]},
                                    "dz": {"t": "expr", "v": "5 mm"}
                                }
                            }
                        }
                    }
                }
            }
        });
        let rep = eval_document_value("skipped_cascade", &doc_skipped, false);
        let feats = &rep.studios[0].features;
        let outcome_of = |id: &str| feats.iter().find(|f| f.id == id).unwrap().outcome.label();
        assert_eq!(outcome_of("fmwjp7wjnw5qr"), "skipped");
        assert_eq!(outcome_of("fmwjp8dr8ni31"), "skipped");
        assert_eq!(outcome_of("tr_frame"), "skipped");
        assert_eq!(outcome_of("fmwub20jn8qua1"), "skipped");
        assert_eq!(outcome_of("tr_import"), "skipped");
        assert_eq!(outcome_of("tr_genuine_err"), "err");
    }

    #[test]
    fn hole_point_only_locations_post_transform_shell_and_skipped_cascade() {
        // 1. Point-only sketches (`n_ents = 0`) on `face:ex1.end`, referenced via `points`
        //    AND `locations`, with `solved_sketches` coordinates (array and object formats).
        let tab_pts = json!({
            "type": "part_studio",
            "features": {
                "sk_base": rect_sketch("sk_base", "A", "plane:top", 0.0, 0.0, 40.0, 20.0),
                "ex1": {
                    "id": "ex1", "name": "Plate", "order": "B", "kind": "extrude",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk_base:l1+l2+l3+l4"]},
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "sk_pts1": {
                    "id": "sk_pts1", "name": "HolePts1", "order": "C", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["face:ex1.end"]},
                        "origin": {"t": "choice", "v": "projected"},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "h1", "x": 1.0, "y": 1.0}],
                            "entities": []
                        }}
                    }
                },
                "sk_pts2": {
                    "id": "sk_pts2", "name": "HolePts2", "order": "D", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["face:ex1.end"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "h2", "x": 10.0, "y": 0.0}],
                            "entities": []
                        }}
                    }
                },
                "h_points": {
                    "id": "h_points", "name": "HoleByPoints", "order": "E", "kind": "hole",
                    "params": {
                        "points": {"t": "refs", "v": ["spoint:sk_pts1:h1"]},
                        "type": {"t": "choice", "v": "drilled"},
                        "diameter": {"t": "expr", "v": "6 mm"},
                        "end": {"t": "choice", "v": "through_all"}
                    }
                },
                "h_locs": {
                    "id": "h_locs", "name": "HoleByLocations", "order": "F", "kind": "hole",
                    "params": {
                        "locations": {"t": "refs", "v": ["spoint:sk_pts2:h2"]},
                        "type": {"t": "choice", "v": "drilled"},
                        "diameter": {"t": "expr", "v": "6 mm"},
                        "end": {"t": "choice", "v": "through_all"}
                    }
                }
            }
        });
        // `solved_sketches` moves `h1` to (10, 10) using array format!
        let solved_pts = json!({
            "sk_pts1": {
                "points": [{"id": "h1", "x": 10.0, "y": 10.0}]
            }
        });
        let w_pts = eval_studio_for_worker_with_solved(&tab_pts, Some(&solved_pts));
        assert!(w_pts.eligible, "point-only hole failed: {:?}", w_pts.fallback_reason);
        let v_pts = occt_gprop::volume_properties(&w_pts.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        let expected_pts = 40.0 * 20.0 * 10.0 - 2.0 * std::f64::consts::PI * 9.0 * 10.0;
        assert!(
            (v_pts - expected_pts).abs() < 1e-2,
            "expected {expected_pts:.4}, got {v_pts:.4}"
        );

        // 2. Hole after `transform` (body translated +25mm along +Z above `plane:top` sketch),
        //    plus edge-centered hole (center 0.2mm outside box edge, radius 3mm).
        let tab_moved = json!({
            "type": "part_studio",
            "features": {
                "sk_base": rect_sketch("sk_base", "A", "plane:top", 0.0, 0.0, 30.0, 20.0),
                "ex1": {
                    "id": "ex1", "name": "Block", "order": "B", "kind": "extrude",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk_base:l1+l2+l3+l4"]},
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "tr1": {
                    "id": "tr1", "name": "Lift", "order": "C", "kind": "transform",
                    "params": {
                        "bodies": {"t": "refs", "v": ["body:ex1"]},
                        "dz": {"t": "expr", "v": "25 mm"}
                    }
                },
                "sk_h": {
                    "id": "sk_h", "name": "HoleOnTop", "order": "D", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "p_mid", "x": 15.0, "y": 10.0},
                                {"id": "p_edge", "x": -0.2, "y": 10.0}
                            ],
                            "entities": []
                        }}
                    }
                },
                "h_moved": {
                    "id": "h_moved", "name": "ThroughMoved", "order": "E", "kind": "hole",
                    "params": {
                        "points": {"t": "refs", "v": ["spoint:sk_h:p_mid", "spoint:sk_h:p_edge"]},
                        "type": {"t": "choice", "v": "drilled"},
                        "diameter": {"t": "expr", "v": "6 mm"},
                        "end": {"t": "choice", "v": "through_all"}
                    }
                }
            }
        });
        let w_moved = eval_studio_for_worker(&tab_moved);
        assert!(w_moved.eligible, "post-transform hole failed: {:?}", w_moved.fallback_reason);
        let v_moved = occt_gprop::volume_properties(&w_moved.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        // Both center hole (~282.7 mm³) and grazing edge notch (~130 mm³) must cut material.
        assert!(
            v_moved < 30.0 * 20.0 * 10.0 - 350.0,
            "expected both center and edge-grazing holes to cut material, got vol={v_moved:.3}"
        );

        // 3. Hole after `shell` (thin 0.5 mm wall) on shelled face.
        let tab_shell = json!({
            "type": "part_studio",
            "features": {
                "sk_base": rect_sketch("sk_base", "A", "plane:top", 0.0, 0.0, 20.0, 20.0),
                "ex1": {
                    "id": "ex1", "name": "Box", "order": "B", "kind": "extrude",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk_base:l1+l2+l3+l4"]},
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                },
                "sh1": {
                    "id": "sh1", "name": "Shell", "order": "C", "kind": "shell",
                    "params": {
                        "faces": {"t": "refs", "v": ["face:ex1.end"]},
                        "thickness": {"t": "expr", "v": "0.5 mm"}
                    }
                },
                "sk_bot": {
                    "id": "sk_bot", "name": "BotHole", "order": "D", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "c1", "x": 10.0, "y": 10.0}],
                            "entities": []
                        }}
                    }
                },
                "h_sh": {
                    "id": "h_sh", "name": "ShellHole", "order": "E", "kind": "hole",
                    "params": {
                        "points": {"t": "refs", "v": ["spoint:sk_bot:c1"]},
                        "type": {"t": "choice", "v": "drilled"},
                        "diameter": {"t": "expr", "v": "4 mm"},
                        "end": {"t": "choice", "v": "through_all"}
                    }
                }
            }
        });
        let w_sh = eval_studio_for_worker(&tab_shell);
        assert!(w_sh.eligible, "post-shell hole failed: {:?}", w_sh.fallback_reason);
        let v_sh = occt_gprop::volume_properties(&w_sh.bodies[0].shape, false, false)
            .unwrap()
            .mass();
        let shell_only_vol = 20.0 * 20.0 * 10.0 - 19.0 * 19.0 * 9.5;
        let expected_sh = shell_only_vol - std::f64::consts::PI * 4.0 * 0.5;
        assert!(
            (v_sh - expected_sh).abs() < 0.2,
            "expected post-shell hole vol ≈ {expected_sh:.3}, got {v_sh:.3}"
        );

        // 4. Skipped-feature cascades for `hole` vs genuine "hole has no target body" error.
        let doc_hole_skip = json!({
            "tabs": {
                "t1": {
                    "name": "HoleOnSkippedImport",
                    "kind": {
                        "type": "part_studio",
                        "features": {
                            "imp1": {
                                "id": "imp1", "name": "Import", "order": "A", "kind": "import",
                                "params": {}
                            },
                            "sk_imp": {
                                "id": "sk_imp", "name": "OnImportFace", "order": "B", "kind": "sketch",
                                "params": {
                                    "plane": {"t": "refs", "v": ["face:imp1.p0.f0"]},
                                    "geometry": {"t": "json", "v": {
                                        "points": [{"id": "h1", "x": 5.0, "y": 5.0}],
                                        "entities": []
                                    }}
                                }
                            },
                            "h_imp": {
                                "id": "h_imp", "name": "HoleOnImport", "order": "C", "kind": "hole",
                                "params": {
                                    "points": {"t": "refs", "v": ["spoint:sk_imp:h1"]},
                                    "type": {"t": "choice", "v": "drilled"},
                                    "diameter": {"t": "expr", "v": "5 mm"}
                                }
                            }
                        }
                    }
                },
                "t2": {
                    "name": "HoleGenuineEmpty",
                    "kind": {
                        "type": "part_studio",
                        "features": {
                            "sk_empty": {
                                "id": "sk_empty", "name": "Empty", "order": "A", "kind": "sketch",
                                "params": {
                                    "plane": {"t": "refs", "v": ["plane:top"]},
                                    "geometry": {"t": "json", "v": {
                                        "points": [{"id": "h1", "x": 5.0, "y": 5.0}],
                                        "entities": []
                                    }}
                                }
                            },
                            "h_err": {
                                "id": "h_err", "name": "HoleNoBody", "order": "B", "kind": "hole",
                                "params": {
                                    "points": {"t": "refs", "v": ["spoint:sk_empty:h1"]},
                                    "type": {"t": "choice", "v": "drilled"},
                                    "diameter": {"t": "expr", "v": "5 mm"}
                                }
                            }
                        }
                    }
                }
            }
        });
        let rep = eval_document_value("hole_skip_vs_err", &doc_hole_skip, false);
        let s1 = rep.studios.iter().find(|s| s.name == "HoleOnSkippedImport").unwrap();
        let s2 = rep.studios.iter().find(|s| s.name == "HoleGenuineEmpty").unwrap();
        assert_eq!(s1.features[1].outcome.label(), "skipped", "sk_imp should cascade to skipped");
        assert_eq!(s1.features[2].outcome.label(), "skipped", "h_imp should cascade to skipped");
        assert_eq!(s2.features[1].outcome.label(), "err", "h_err must remain genuine err");
    }

    #[test]
    fn native_canvas_remove_parts_draft_delete_offset_and_thicken() {
        // Helper: 20x20x10 box sketch + extrude on plane:top ([0,20]x[0,20]x[0,10]).
        let base_box_features = || {
            json!({
                "sk1": {
                    "id": "sk1", "name": "Sketch 1", "order": "a1", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "p1", "x": 0.0, "y": 0.0},
                                {"id": "p2", "x": 20.0, "y": 0.0},
                                {"id": "p3", "x": 20.0, "y": 20.0},
                                {"id": "p4", "x": 0.0, "y": 20.0}
                            ],
                            "entities": [
                                {"id": "e1", "type": "line", "p1": "p1", "p2": "p2"},
                                {"id": "e2", "type": "line", "p1": "p2", "p2": "p3"},
                                {"id": "e3", "type": "line", "p1": "p3", "p2": "p4"},
                                {"id": "e4", "type": "line", "p1": "p4", "p2": "p1"}
                            ]
                        }}
                    }
                },
                "ex1": {
                    "id": "ex1", "name": "Box 1", "order": "a2", "kind": "extrude",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk1:e1+e2+e3+e4"]},
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }
            })
        };

        // 1. `canvas` on both a principal plane and a model face (verifying origin projection
        //    and `features_status[fid].data.frame` via worker response).
        {
            let mut feats = base_box_features().as_object().unwrap().clone();
            feats.insert(
                "cv_top".to_string(),
                json!({
                    "id": "cv_top", "name": "Top Canvas", "order": "a3", "kind": "canvas",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "image": {"t": "text", "v": "sha256:abc123"},
                        "width": {"t": "expr", "v": "100 mm"},
                        "opacity": {"t": "expr", "v": "0.6"}
                    }
                }),
            );
            feats.insert(
                "cv_face".to_string(),
                json!({
                    "id": "cv_face", "name": "Face Canvas", "order": "a4", "kind": "canvas",
                    "params": {
                        "plane": {"t": "refs", "v": ["face:ex1.end"]},
                        "image": {"t": "text", "v": "sha256:def456"},
                        "width": {"t": "expr", "v": "50 mm"},
                        "opacity": {"t": "expr", "v": "0.8"}
                    }
                }),
            );
            let studio = json!({ "type": "part_studio", "features": feats });
            let resp = crate::worker::build_worker_response(&studio, "draft");
            assert_eq!(resp["eligible"], true, "canvas worker resp={resp}");
            let top_fr = &resp["result"]["features"]["cv_top"]["data"]["frame"];
            assert_eq!(top_fr["origin"], json!([0.0, 0.0, 0.0]));
            assert_eq!(top_fr["n"], json!([0.0, 0.0, 1.0]));
            // Face ex1.end has centroid (10,10,10) and normal (0,0,1); projected world origin is (0,0,10).
            let face_fr = &resp["result"]["features"]["cv_face"]["data"]["frame"];
            let orig = face_fr["origin"].as_array().unwrap();
            assert!(orig[0].as_f64().unwrap().abs() < 1e-6, "orig={orig:?}");
            assert!(orig[1].as_f64().unwrap().abs() < 1e-6, "orig={orig:?}");
            assert!((orig[2].as_f64().unwrap() - 10.0).abs() < 1e-6, "orig={orig:?}");
            assert_eq!(face_fr["n"], json!([0.0, 0.0, 1.0]));

            // Invalid canvas (empty image) must fail cleanly.
            let bad_studio = json!({
                "type": "part_studio",
                "features": {
                    "cv_bad": {
                        "id": "cv_bad", "name": "Bad Canvas", "order": "a1", "kind": "canvas",
                        "params": {
                            "image": {"t": "text", "v": ""},
                            "width": {"t": "expr", "v": "50 mm"},
                            "opacity": {"t": "expr", "v": "0.5"}
                        }
                    }
                }
            });
            let w_bad = eval_studio_for_worker(&bad_studio);
            assert!(!w_bad.eligible);
        }

        // 2. `remove_parts` drops one of two bodies while preserving the remaining body & faces.
        {
            let mut feats = base_box_features().as_object().unwrap().clone();
            feats.insert(
                "sk2".to_string(),
                json!({
                    "id": "sk2", "name": "Sketch 2", "order": "a3", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "q1", "x": 30.0, "y": 0.0},
                                {"id": "q2", "x": 40.0, "y": 0.0},
                                {"id": "q3", "x": 40.0, "y": 10.0},
                                {"id": "q4", "x": 30.0, "y": 10.0}
                            ],
                            "entities": [
                                {"id": "f1", "type": "line", "p1": "q1", "p2": "q2"},
                                {"id": "f2", "type": "line", "p1": "q2", "p2": "q3"},
                                {"id": "f3", "type": "line", "p1": "q3", "p2": "q4"},
                                {"id": "f4", "type": "line", "p1": "q4", "p2": "q1"}
                            ]
                        }}
                    }
                }),
            );
            feats.insert(
                "ex2".to_string(),
                json!({
                    "id": "ex2", "name": "Box 2", "order": "a4", "kind": "extrude",
                    "params": {
                        "profiles": {"t": "refs", "v": ["region:sk2:f1+f2+f3+f4"]},
                        "depth": {"t": "expr", "v": "5 mm"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }),
            );
            feats.insert(
                "rm1".to_string(),
                json!({
                    "id": "rm1", "name": "Remove Box 1", "order": "a5", "kind": "remove_parts",
                    "params": {
                        "bodies": {"t": "refs", "v": ["body:ex1"]}
                    }
                }),
            );
            let studio = json!({ "type": "part_studio", "features": feats });
            let w = eval_studio_for_worker(&studio);
            assert!(w.eligible, "remove_parts failed: {:?}", w.fallback_reason);
            assert_eq!(w.bodies.len(), 1);
            assert_eq!(w.bodies[0].id, "ex2");
            assert!(w.bodies[0].face_names.iter().any(|n| n == "ex2.end"));
            let vol = occt_gprop::volume_properties(&w.bodies[0].shape, false, false)
                .unwrap()
                .mass();
            assert!((vol - 500.0).abs() < 1e-3, "vol={vol}");
        }

        // 3. `draft` tapering all 4 vertical sides of a 20x20x10 box by 5 deg about plane:top (Z=0).
        {
            let mut feats = base_box_features().as_object().unwrap().clone();
            feats.insert(
                "dr1".to_string(),
                json!({
                    "id": "dr1", "name": "Draft 1", "order": "a3", "kind": "draft",
                    "params": {
                        "faces": {"t": "refs", "v": [
                            "face:ex1.side.e1",
                            "face:ex1.side.e2",
                            "face:ex1.side.e3",
                            "face:ex1.side.e4"
                        ]},
                        "neutral": {"t": "refs", "v": ["plane:top"]},
                        "angle": {"t": "expr", "v": "5 deg"}
                    }
                }),
            );
            let studio = json!({ "type": "part_studio", "features": feats });
            let w = eval_studio_for_worker(&studio);
            assert!(w.eligible, "draft failed: {:?}", w.fallback_reason);
            assert_eq!(w.bodies.len(), 1);
            let vol = occt_gprop::volume_properties(&w.bodies[0].shape, false, false)
                .unwrap()
                .mass();
            // Frustum with base a=20, top b = 20 - 2*10*tan(5°), height h=10:
            // V = h/3 * (a^2 + a*b + b^2).
            let a = 20.0_f64;
            let b = a - 2.0 * 10.0 * 5.0_f64.to_radians().tan();
            let expected = 10.0 / 3.0 * (a * a + a * b + b * b);
            assert!(
                (vol - expected).abs() / expected < 1e-4,
                "draft vol={vol:.4}, expected={expected:.4}"
            );
            // Surviving and drafted face names stay tracked.
            assert!(
                w.bodies[0].face_names.iter().any(|n| n == "ex1.side.e1"),
                "face_names={:?}",
                w.bodies[0].face_names
            );
        }

        // 4. `delete_face` (heal) removes a through-hole bore from the 20x20x10 box, restoring V=4000.
        {
            let mut feats = base_box_features().as_object().unwrap().clone();
            feats.insert(
                "sk_h".to_string(),
                json!({
                    "id": "sk_h", "name": "Hole Sketch", "order": "a3", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["face:ex1.end"]},
                        "geometry": {"t": "json", "v": {
                            "points": [{"id": "c1", "x": 10.0, "y": 10.0}],
                            "entities": []
                        }}
                    }
                }),
            );
            feats.insert(
                "h1".to_string(),
                json!({
                    "id": "h1", "name": "Hole 1", "order": "a4", "kind": "hole",
                    "params": {
                        "points": {"t": "refs", "v": ["spoint:sk_h:c1"]},
                        "type": {"t": "choice", "v": "drilled"},
                        "diameter": {"t": "expr", "v": "6 mm"},
                        "end": {"t": "choice", "v": "through_all"}
                    }
                }),
            );
            // Discover the bore face name from the drilled box first.
            let drilled_studio = json!({ "type": "part_studio", "features": feats.clone() });
            let w_drilled = eval_studio_for_worker(&drilled_studio);
            assert!(w_drilled.eligible, "drilled box failed: {:?}", w_drilled.fallback_reason);
            let bore_name = w_drilled.bodies[0]
                .face_names
                .iter()
                .find(|n| n.starts_with("h1."))
                .cloned()
                .expect("expected hole bore face");

            feats.insert(
                "df1".to_string(),
                json!({
                    "id": "df1", "name": "Delete Hole", "order": "a5", "kind": "delete_face",
                    "params": {
                        "faces": {"t": "refs", "v": [format!("face:{bore_name}")]},
                        "mode": {"t": "choice", "v": "heal"}
                    }
                }),
            );
            let healed_studio = json!({ "type": "part_studio", "features": feats.clone() });
            let w_healed = eval_studio_for_worker(&healed_studio);
            assert!(
                w_healed.eligible,
                "delete_face heal failed: {:?}",
                w_healed.fallback_reason
            );
            let vol = occt_gprop::volume_properties(&w_healed.bodies[0].shape, false, false)
                .unwrap()
                .mass();
            assert!((vol - 4000.0).abs() < 1e-2, "healed vol={vol:.4}, expected 4000.0");

            // `cap` mode must cleanly skip to C++ fallback (not error).
            feats.get_mut("df1").unwrap()["params"]["mode"] = json!({"t": "choice", "v": "cap"});
            let cap_studio = json!({ "type": "part_studio", "features": feats });
            let w_cap = eval_studio_for_worker(&cap_studio);
            assert!(!w_cap.eligible);
            assert!(
                w_cap
                    .fallback_reason
                    .as_deref()
                    .unwrap_or("")
                    .contains("skipped"),
                "cap reason={:?}",
                w_cap.fallback_reason
            );
        }

        // 5. `offset_face` pushes top face `ex1.end` up by +5 mm (20x20x15 -> V=6000) and
        //    preserves `ex1.end` face name.
        {
            let mut feats = base_box_features().as_object().unwrap().clone();
            feats.insert(
                "of1".to_string(),
                json!({
                    "id": "of1", "name": "Offset Top", "order": "a3", "kind": "offset_face",
                    "params": {
                        "faces": {"t": "refs", "v": ["face:ex1.end"]},
                        "distance": {"t": "expr", "v": "5 mm"},
                        "flip": {"t": "bool", "v": false}
                    }
                }),
            );
            let studio = json!({ "type": "part_studio", "features": feats });
            let w = eval_studio_for_worker(&studio);
            assert!(w.eligible, "offset_face failed: {:?}", w.fallback_reason);
            let vol = occt_gprop::volume_properties(&w.bodies[0].shape, false, false)
                .unwrap()
                .mass();
            assert!((vol - 6000.0).abs() < 1e-2, "offset_face vol={vol:.4}, expected 6000.0");
            assert!(
                w.bodies[0].face_names.iter().any(|n| n == "ex1.end"),
                "moved face name not preserved: {:?}",
                w.bodies[0].face_names
            );
        }

        // 6. `thicken` thickens `face:ex1.end` by +3 mm as a `"new"` body (20x20x3 -> V=1200)
        //    and with `"add"` merges into `body:ex1` (20x20x13 -> V=5200).
        {
            let mut feats = base_box_features().as_object().unwrap().clone();
            feats.insert(
                "th1".to_string(),
                json!({
                    "id": "th1", "name": "Thicken New", "order": "a3", "kind": "thicken",
                    "params": {
                        "faces": {"t": "refs", "v": ["face:ex1.end"]},
                        "thickness": {"t": "expr", "v": "3 mm"},
                        "operation": {"t": "choice", "v": "new"}
                    }
                }),
            );
            let studio_new = json!({ "type": "part_studio", "features": feats.clone() });
            let w_new = eval_studio_for_worker(&studio_new);
            assert!(w_new.eligible, "thicken new failed: {:?}", w_new.fallback_reason);
            assert_eq!(w_new.bodies.len(), 2);
            let th_body = w_new.bodies.iter().find(|b| b.id == "th1").unwrap();
            let v_th = occt_gprop::volume_properties(&th_body.shape, false, false)
                .unwrap()
                .mass();
            assert!((v_th - 1200.0).abs() < 1e-2, "thicken new vol={v_th:.4}, expected 1200.0");

            feats.get_mut("th1").unwrap()["params"]["operation"] =
                json!({"t": "choice", "v": "add"});
            feats.get_mut("th1").unwrap()["params"]["merge_scope"] =
                json!({"t": "refs", "v": ["body:ex1"]});
            let studio_add = json!({ "type": "part_studio", "features": feats });
            let w_add = eval_studio_for_worker(&studio_add);
            assert!(w_add.eligible, "thicken add failed: {:?}", w_add.fallback_reason);
            assert_eq!(w_add.bodies.len(), 1);
            let v_add = occt_gprop::volume_properties(&w_add.bodies[0].shape, false, false)
                .unwrap()
                .mass();
            assert!((v_add - 5200.0).abs() < 1e-2, "thicken add vol={v_add:.4}, expected 5200.0");
        }
    }
}
