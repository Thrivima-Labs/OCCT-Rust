// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/IMeshData, IMeshTools, BRepMeshData.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `IMeshData_*`, `IMeshTools_Parameters`, `IMeshTools_MeshAlgoType`,
//! and `BRepMeshData_*` plus output triangulation/polygon types.

use std::collections::HashMap;

use occt_brepadaptor::BRepAdaptorSurface;
use occt_gp::{precision, Pnt, Pnt2d, Trsf};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::Orientation;
use occt_topo::top_loc::Location;
use occt_topo::topods::{Edge, Face, Shape, Wire};

/// `IMeshData_Status` bitmask flags.
pub const STATUS_NO_ERROR: i32 = 0x0;
pub const STATUS_OPEN_WIRE: i32 = 0x1;
pub const STATUS_SELF_INTERSECTING_WIRE: i32 = 0x2;
pub const STATUS_FAILURE: i32 = 0x4;
pub const STATUS_RE_MESH: i32 = 0x8;
pub const STATUS_UNORIENTED_WIRE: i32 = 0x10;
pub const STATUS_TOO_FEW_POINTS: i32 = 0x20;
pub const STATUS_OUTDATED: i32 = 0x40;
pub const STATUS_REUSED: i32 = 0x80;
pub const STATUS_USER_BREAK: i32 = 0x100;

/// `IMeshTools_MeshAlgoType`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum MeshAlgoType {
    #[default]
    Default = -1,
    Watson = 0,
    Delabella = 1,
}

/// `IMeshTools_Parameters`.
#[derive(Clone, Debug)]
pub struct Parameters {
    pub mesh_algo: MeshAlgoType,
    pub angle: f64,
    pub deflection: f64,
    pub angle_interior: f64,
    pub deflection_interior: f64,
    pub min_size: f64,
    /// Mesh the faces at the same time. On by default, unlike in OCCT, as the result is the same either way;
    /// `occt_parallel::set_threads` sets how many threads are used.
    pub in_parallel: bool,
    pub relative: bool,
    pub internal_vertices_mode: bool,
    pub control_surface_deflection: bool,
    pub enable_control_surface_deflection_all_surfaces: bool,
    pub clean_model: bool,
    pub adjust_min_size: bool,
    pub force_face_deflection: bool,
    pub allow_quality_decrease: bool,
}

impl Default for Parameters {
    fn default() -> Self {
        Parameters {
            mesh_algo: MeshAlgoType::Default,
            angle: 0.5,
            deflection: 0.001,
            angle_interior: -1.0,
            deflection_interior: -1.0,
            min_size: -1.0,
            in_parallel: true,
            relative: false,
            internal_vertices_mode: true,
            control_surface_deflection: true,
            enable_control_surface_deflection_all_surfaces: false,
            clean_model: true,
            adjust_min_size: false,
            force_face_deflection: false,
            allow_quality_decrease: false,
        }
    }
}

impl Parameters {
    /// `IMeshTools_Parameters::RelMinSize()`.
    #[inline]
    pub fn rel_min_size() -> f64 {
        0.1
    }

    /// `BRepMesh_IncrementalMesh::initParameters()`.
    pub fn init(&mut self) {
        if self.deflection_interior < precision::confusion() {
            self.deflection_interior = self.deflection;
        }
        if self.angle_interior < precision::angular() {
            self.angle_interior = 2.0 * self.angle;
        }
        if self.min_size < precision::confusion() {
            self.min_size = (self.deflection * Self::rel_min_size()).max(precision::confusion());
        }
    }
}

/// Output `Poly_Triangulation` equivalent stored in `MeshResult`.
#[derive(Clone, Debug, Default)]
pub struct Triangulation {
    pub nodes: Vec<Pnt>,
    pub uv_nodes: Vec<Pnt2d>,
    /// 1-based node indices `[n1, n2, n3]`.
    pub triangles: Vec<[usize; 3]>,
    pub deflection: f64,
}

impl Triangulation {
    pub fn nb_nodes(&self) -> usize {
        self.nodes.len()
    }

    pub fn nb_triangles(&self) -> usize {
        self.triangles.len()
    }

    pub fn has_uv_nodes(&self) -> bool {
        self.uv_nodes.len() == self.nodes.len() && !self.nodes.is_empty()
    }
}

/// Output `Poly_Polygon3D` equivalent for free edges.
#[derive(Clone, Debug, Default)]
pub struct Polygon3D {
    pub nodes: Vec<Pnt>,
    pub parameters: Vec<f64>,
    pub deflection: f64,
}

/// Output `Poly_PolygonOnTriangulation` equivalent for edges on faces.
#[derive(Clone, Debug, Default)]
pub struct PolygonOnTriangulation {
    /// 1-based node indices into the face's `Triangulation`.
    pub nodes: Vec<usize>,
    pub parameters: Vec<f64>,
    pub deflection: f64,
}

/// Clean mesh output without needing to mutate `occt-topo` TShapes.
#[derive(Clone, Debug, Default)]
pub struct MeshResult {
    pub status: i32,
    pub faces: Vec<(Face, Option<Triangulation>)>,
    /// Per `(face_index, edge_index_in_model)` polygons (1 for normal edge, 2 for seam edge).
    pub face_edge_polygons: HashMap<(usize, usize), Vec<PolygonOnTriangulation>>,
    /// Keyed by `(face_index, TShape ptr, Location hash)`? Use `Shape::tshape_id()` + orientation-independent lookup.
    pub edge_polys_by_face: Vec<Vec<(Edge, Vec<PolygonOnTriangulation>)>>,
    pub free_edge_polys: Vec<(Edge, Polygon3D)>,
    /// Every occurrence of a face in the shape (its TShape and the hash of its location): the entry of `faces` that
    /// holds its triangles, and how those are moved to it where it was not meshed itself.
    pub occurrences: HashMap<(usize, u64), (usize, Option<Trsf>)>,
}

impl MeshResult {
    /// Where the triangles of an occurrence of a face are: the entry of `faces`, and what moves its nodes to this
    /// occurrence (None where they are its own). The nodes are kept placed as they were made, so that the points two
    /// faces share along an edge stay equal to the last bit; a node must not be moved by the face's own location again.
    pub fn occurrence_of(&self, face: &Face) -> Option<(usize, Option<Trsf>)> {
        let taddr = face.as_shape().tshape_addr();
        if let Some(found) = self.occurrences.get(&(taddr, face.location().hash_code())) {
            return Some(*found);
        }
        // a face of the shape, but placed as it is nowhere in it
        let fi = self.faces.iter().position(|(pf, _)| pf.as_shape().tshape_addr() == taddr)?;
        let rel = face.location().multiplied(&self.faces[fi].0.location().inverted());
        Some((fi, (!rel.is_identity()).then(|| *rel.transformation())))
    }

    pub fn triangulation_of(&self, face_index: usize) -> Option<&Triangulation> {
        self.faces.get(face_index).and_then(|(_, t)| t.as_ref())
    }

    /// The triangulation of an occurrence of a face, its nodes placed (`BRep_Tool::Triangulation` with the nodes moved
    /// by the location it returns).
    pub fn triangulation_for_face(&self, face: &Face) -> Option<Triangulation> {
        let (fi, moved) = self.occurrence_of(face)?;
        let mut tri = self.faces[fi].1.clone()?;
        if let Some(trsf) = moved {
            for p in &mut tri.nodes {
                p.transform(&trsf);
            }
        }
        Some(tri)
    }
}

/// `IMeshData_Curve` / `BRepMeshData_Curve`.
#[derive(Clone, Debug, Default)]
pub struct CurveData {
    pub points: Vec<Pnt>,
    pub parameters: Vec<f64>,
}

impl CurveData {
    pub fn clear(&mut self, is_keep_end_points: bool) {
        if is_keep_end_points && self.points.len() >= 2 {
            let p0 = self.points[0];
            let p1 = *self.points.last().unwrap();
            let t0 = self.parameters[0];
            let t1 = *self.parameters.last().unwrap();
            self.points.clear();
            self.parameters.clear();
            self.points.push(p0);
            self.points.push(p1);
            self.parameters.push(t0);
            self.parameters.push(t1);
        } else {
            self.points.clear();
            self.parameters.clear();
        }
    }

    pub fn add_point(&mut self, p: Pnt, t: f64) {
        self.points.push(p);
        self.parameters.push(t);
    }

    pub fn insert_point(&mut self, index: usize, p: Pnt, t: f64) {
        self.points.insert(index, p);
        self.parameters.insert(index, t);
    }

    pub fn len(&self) -> usize {
        self.parameters.len()
    }

    pub fn is_empty(&self) -> bool {
        self.parameters.is_empty()
    }
}

/// `IMeshData_PCurve` / `BRepMeshData_PCurve`.
#[derive(Clone, Debug)]
pub struct PCurveData {
    pub face_idx: usize,
    pub orientation: Orientation,
    pub points: Vec<Pnt2d>,
    pub parameters: Vec<f64>,
    /// 1-based node indices in the face's triangulation structure.
    pub indices: Vec<usize>,
}

impl PCurveData {
    pub fn new(face_idx: usize, orientation: Orientation) -> Self {
        PCurveData {
            face_idx,
            orientation,
            points: Vec::new(),
            parameters: Vec::new(),
            indices: Vec::new(),
        }
    }

    pub fn is_forward(&self) -> bool {
        self.orientation == Orientation::Forward
    }

    pub fn is_internal(&self) -> bool {
        self.orientation == Orientation::Internal
    }

    pub fn add_point(&mut self, p: Pnt2d, t: f64) {
        self.points.push(p);
        self.parameters.push(t);
        self.indices.push(0);
    }

    pub fn insert_point(&mut self, index: usize, p: Pnt2d, t: f64) {
        self.points.insert(index, p);
        self.parameters.insert(index, t);
        self.indices.insert(index, 0);
    }

    pub fn clear(&mut self, is_keep_end_points: bool) {
        if is_keep_end_points && self.points.len() >= 2 {
            let p0 = self.points[0];
            let p1 = *self.points.last().unwrap();
            let t0 = self.parameters[0];
            let t1 = *self.parameters.last().unwrap();
            let i0 = self.indices[0];
            let i1 = *self.indices.last().unwrap();
            self.points = vec![p0, p1];
            self.parameters = vec![t0, t1];
            self.indices = vec![i0, i1];
        } else {
            self.points.clear();
            self.parameters.clear();
            self.indices.clear();
        }
    }

    pub fn len(&self) -> usize {
        self.parameters.len()
    }

    pub fn is_empty(&self) -> bool {
        self.parameters.is_empty()
    }
}

/// `IMeshData_Edge` / `BRepMeshData_Edge`.
#[derive(Clone, Debug)]
pub struct EdgeData {
    pub edge: Edge,
    pub status: i32,
    pub deflection: f64,
    pub ang_deflection: f64,
    pub same_param: bool,
    pub same_range: bool,
    pub degenerated: bool,
    pub curve: CurveData,
    pub pcurves: Vec<PCurveData>,
    /// Map face_idx -> indices into `self.pcurves`.
    pub pcurves_map: HashMap<usize, Vec<usize>>,
}

impl EdgeData {
    pub fn new(edge: Edge) -> Self {
        let same_param = bt::same_parameter(&edge);
        let same_range = bt::same_range(&edge);
        let degenerated = bt::degenerated(&edge);
        EdgeData {
            edge,
            status: STATUS_NO_ERROR,
            deflection: f64::MAX,
            ang_deflection: f64::MAX,
            same_param,
            same_range,
            degenerated,
            curve: CurveData::default(),
            pcurves: Vec::new(),
            pcurves_map: HashMap::new(),
        }
    }

    pub fn set_status(&mut self, s: i32) {
        self.status |= s;
    }

    pub fn is_set(&self, s: i32) -> bool {
        (self.status & s) != 0
    }

    pub fn is_free(&self) -> bool {
        self.pcurves.is_empty()
    }

    pub fn add_pcurve(&mut self, face_idx: usize, ori: Orientation) -> usize {
        // Avoid duplicating exact same (face, orientation) unless seam.
        if let Some(list) = self.pcurves_map.get(&face_idx) {
            for &pi in list {
                if self.pcurves[pi].orientation == ori {
                    return pi;
                }
            }
        }
        let idx = self.pcurves.len();
        self.pcurves.push(PCurveData::new(face_idx, ori));
        self.pcurves_map.entry(face_idx).or_default().push(idx);
        idx
    }

    pub fn find_pcurve_index(&self, face_idx: usize, ori: Orientation) -> Option<usize> {
        let list = self.pcurves_map.get(&face_idx)?;
        if list.len() == 1 {
            return Some(list[0]);
        }
        for &pi in list {
            if self.pcurves[pi].orientation == ori {
                return Some(pi);
            }
        }
        list.first().copied()
    }

    pub fn clear(&mut self, is_keep_end_points: bool) {
        self.curve.clear(is_keep_end_points);
        for pc in &mut self.pcurves {
            pc.clear(is_keep_end_points);
        }
    }
}

/// `IMeshData_Wire` / `BRepMeshData_Wire`.
#[derive(Clone, Debug)]
pub struct WireData {
    pub wire: Wire,
    pub status: i32,
    pub deflection: f64,
    pub edges: Vec<(usize, Orientation)>,
}

impl WireData {
    pub fn new(wire: Wire) -> Self {
        WireData {
            wire,
            status: STATUS_NO_ERROR,
            deflection: f64::MAX,
            edges: Vec::new(),
        }
    }

    pub fn set_status(&mut self, s: i32) {
        self.status |= s;
    }

    pub fn is_set(&self, s: i32) -> bool {
        (self.status & s) != 0
    }
}

/// `IMeshData_Face` / `BRepMeshData_Face`.
#[derive(Clone, Debug)]
pub struct FaceData {
    pub face: Face,
    pub status: i32,
    pub deflection: f64,
    pub surface: Option<BRepAdaptorSurface>,
    pub wires: Vec<WireData>,
    pub triangulation: Option<Triangulation>,
}

impl FaceData {
    pub fn new(face: Face) -> Self {
        let surface = BRepAdaptorSurface::new(&face, false).ok();
        FaceData {
            face,
            status: STATUS_NO_ERROR,
            deflection: f64::MAX,
            surface,
            wires: Vec::new(),
            triangulation: None,
        }
    }

    pub fn set_status(&mut self, s: i32) {
        self.status |= s;
    }

    pub fn is_set(&self, s: i32) -> bool {
        (self.status & s) != 0
    }

    pub fn is_valid(&self) -> bool {
        self.surface.is_some()
    }
}

/// `IMeshData_Model` / `BRepMeshData_Model`.
#[derive(Clone, Debug)]
pub struct ModelData {
    pub shape: Shape,
    pub max_size: f64,
    pub faces: Vec<FaceData>,
    pub edges: Vec<EdgeData>,
    pub free_edge_polys: Vec<(Edge, Polygon3D)>,
    /// As `MeshResult::occurrences`.
    pub occurrences: HashMap<(usize, u64), (usize, Option<Trsf>)>,
}

impl ModelData {
    pub fn new(shape: Shape) -> Self {
        ModelData {
            shape,
            max_size: 1.0,
            faces: Vec::new(),
            edges: Vec::new(),
            free_edge_polys: Vec::new(),
            occurrences: HashMap::new(),
        }
    }

    pub fn add_face(&mut self, face: Face) -> usize {
        let idx = self.faces.len();
        self.faces.push(FaceData::new(face));
        idx
    }

    pub fn add_edge(&mut self, edge: Edge) -> usize {
        let idx = self.edges.len();
        self.edges.push(EdgeData::new(edge));
        idx
    }
}

/// Helper: transform a point using a `Location` if non-identity (`BRepMesh_ShapeTool::UseLocation`).
#[inline]
pub fn use_location(p: &Pnt, loc: &Location) -> Pnt {
    if loc.is_identity() {
        *p
    } else {
        p.transformed(loc.transformation())
    }
}
