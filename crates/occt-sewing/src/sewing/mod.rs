//! BRepBuilderAPI_Sewing (TKTopAlgo/BRepBuilderAPI/BRepBuilderAPI_Sewing.cxx), single-threaded (no progress
//! indicator: OCCT's Message_ProgressRange is never interrupted here).
//!
//! Sewing glues the free boundaries (edges with one face) of a set of shapes that lie within a tolerance:
//! FaceAnalysis makes tiny edges degenerated and removes faces made of them; FindFreeBoundaries collects the free
//! edges ("bounds") with their faces; VerticesAssembling glues the bound vertices that are close into "nodes";
//! Cutting splits the bounds at the nodes of other bounds that project on them ("sections"); Merging pairs the
//! bounds or sections that follow each other within the tolerance and replaces each pair by one same-parameter
//! edge; EdgeProcessing makes the free wires too small to keep degenerated; CreateSewedShape rebuilds the shapes
//! through the recorded replacements and glues them into shells (BRepTools_Quilt); EdgeRegularity encodes the
//! continuity of the merged edges; SameParameterShape runs BRepLib::SameParameter on every edge; and
//! CreateOutputInformations lists the free, contiguous, multiple and degenerated edges.
//!
//! The order of every list and map follows OCCT's (indexed maps and sequences, with NCollection's swap-on-remove).
//! OCCT's plain DataMaps and Maps here are only looked up, except two: the merged-edge map walked by EdgeRegularity
//! (each step only touches its own edge) and the loose shapes of BRepTools_Quilt::Shells (see quilt.rs).

mod analysis;
mod cutting;
mod merging;
mod output;
mod vertices;

use occt_brepbuilder2::reshape::ReShape;
use occt_gp::precision;
use occt_topo::brep::tool as bt;
use occt_topo::top_tools::{IndexedDataMapOfShape, IndexedMapOfShape, MapOfShape};
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Edge, Face, Shape, ShapeEnum, Vertex};

use crate::{Error, Result};

pub(crate) type List = Vec<Shape>;

/// BRepBuilderAPI_Sewing
pub struct Sewing {
    pub(crate) tolerance: f64,
    pub(crate) sewing: bool,
    pub(crate) analysis: bool,
    pub(crate) cutting: bool,
    pub(crate) nonmanifold: bool,
    pub(crate) old_shapes: IndexedDataMapOfShape<Shape>,
    pub(crate) sewed_shape: Shape,
    pub(crate) degenerated: IndexedMapOfShape,
    pub(crate) free_edges: IndexedMapOfShape,
    pub(crate) multiple_edges: IndexedMapOfShape,
    pub(crate) contigous_edges: IndexedDataMapOfShape<List>,
    /// A DataMap in OCCT (looked up only).
    pub(crate) contig_sec_bound: IndexedDataMapOfShape<Shape>,
    pub(crate) nb_shapes: i32,
    pub(crate) nb_vertices: i32,
    pub(crate) nb_edges: i32,
    pub(crate) bound_faces: IndexedDataMapOfShape<List>,
    /// DataMap (looked up only).
    pub(crate) bound_sections: IndexedDataMapOfShape<List>,
    /// DataMap (looked up only).
    pub(crate) section_bound: IndexedDataMapOfShape<Shape>,
    pub(crate) vertex_node: IndexedDataMapOfShape<Shape>,
    pub(crate) vertex_node_free: IndexedDataMapOfShape<Shape>,
    /// DataMap (looked up only).
    pub(crate) node_sections: IndexedDataMapOfShape<List>,
    /// DataMap (looked up only).
    pub(crate) cutting_node: IndexedDataMapOfShape<List>,
    pub(crate) little_face: IndexedMapOfShape,
    pub(crate) shape: Shape,
    pub(crate) reshape: ReShape,
    pub(crate) face_mode: bool,
    pub(crate) floating_edges_mode: bool,
    pub(crate) same_parameter_mode: bool,
    pub(crate) local_tolerance_mode: bool,
    pub(crate) min_tolerance: f64,
    pub(crate) max_tolerance: f64,
    pub(crate) merged_edges: MapOfShape,
    /// The first error from a part not ported that one of OCCT's try/catch blocks would have swallowed: the result
    /// then cannot be trusted to be OCCT's.
    pub(crate) gap: Option<String>,
}

// ---- small helpers shared by the phases ----

#[inline]
pub(crate) fn edge(s: &Shape) -> Edge {
    Edge::from_shape_unchecked(s.clone())
}
#[inline]
pub(crate) fn vertex(s: &Shape) -> Vertex {
    Vertex::from_shape_unchecked(s.clone())
}
#[inline]
pub(crate) fn face(s: &Shape) -> Face {
    Face::from_shape_unchecked(s.clone())
}

/// DataMap::Bind (overwrites).
pub(crate) fn bind<V>(m: &mut IndexedDataMapOfShape<V>, k: &Shape, v: V) {
    match m.change_seek(k) {
        Some(x) => *x = v,
        None => {
            m.add(k, v);
        }
    }
}
/// DataMap::UnBind
pub(crate) fn unbind<V>(m: &mut IndexedDataMapOfShape<V>, k: &Shape) {
    let i = m.find_index(k);
    if i > 0 {
        m.remove_from_index(i);
    }
}
/// DataMap::Find / IndexedDataMap::FindFromKey: Standard_NoSuchObject when the key is not bound.
pub(crate) fn find<'a, V>(m: &'a IndexedDataMapOfShape<V>, k: &Shape, what: &'static str) -> Result<&'a V> {
    m.seek(k).ok_or(Error::NoSuchObject(what))
}
/// IndexedDataMap::RemoveKey (the last entry moves into the hole).
pub(crate) fn remove_key<V>(m: &mut IndexedDataMapOfShape<V>, k: &Shape) {
    let i = m.find_index(k);
    if i > 0 {
        m.remove_from_index(i);
    }
}

impl Default for Sewing {
    fn default() -> Self {
        Sewing::new(1.0e-06, true, true, true, false)
    }
}

impl Sewing {
    /// BRepBuilderAPI_Sewing(tolerance, option1 = sewing, option2 = analysis, option3 = cutting, option4 =
    /// non-manifold)
    pub fn new(tolerance: f64, sewing: bool, analysis: bool, cutting: bool, nonmanifold: bool) -> Self {
        let mut s = Sewing {
            tolerance: 0.,
            sewing: true,
            analysis: true,
            cutting: true,
            nonmanifold: false,
            old_shapes: IndexedDataMapOfShape::new(),
            sewed_shape: Shape::default(),
            degenerated: IndexedMapOfShape::new(),
            free_edges: IndexedMapOfShape::new(),
            multiple_edges: IndexedMapOfShape::new(),
            contigous_edges: IndexedDataMapOfShape::new(),
            contig_sec_bound: IndexedDataMapOfShape::new(),
            nb_shapes: 0,
            nb_vertices: 0,
            nb_edges: 0,
            bound_faces: IndexedDataMapOfShape::new(),
            bound_sections: IndexedDataMapOfShape::new(),
            section_bound: IndexedDataMapOfShape::new(),
            vertex_node: IndexedDataMapOfShape::new(),
            vertex_node_free: IndexedDataMapOfShape::new(),
            node_sections: IndexedDataMapOfShape::new(),
            cutting_node: IndexedDataMapOfShape::new(),
            little_face: IndexedMapOfShape::new(),
            shape: Shape::default(),
            reshape: ReShape::new(),
            face_mode: true,
            floating_edges_mode: false,
            same_parameter_mode: true,
            local_tolerance_mode: false,
            min_tolerance: 0.,
            max_tolerance: 0.,
            merged_edges: MapOfShape::new(),
            gap: None,
        };
        s.init(tolerance, sewing, analysis, cutting, nonmanifold);
        s
    }

    /// Init: tolerance and options; the min tolerance is tolerance * 1e-4 (at least Confusion), the max one
    /// Precision::Infinite; the modes back to their defaults; then Load of a null shape.
    pub fn init(&mut self, tolerance: f64, sewing: bool, analysis: bool, cutting: bool, nonmanifold: bool) {
        self.tolerance = tolerance.max(precision::confusion());
        self.sewing = sewing;
        self.analysis = analysis;
        self.cutting = cutting;
        self.nonmanifold = nonmanifold;
        self.min_tolerance = self.tolerance * 1e-4;
        if self.min_tolerance < precision::confusion() {
            self.min_tolerance = precision::confusion();
        }
        self.max_tolerance = precision::infinite();
        self.face_mode = true;
        self.floating_edges_mode = false;
        self.same_parameter_mode = true;
        self.local_tolerance_mode = false;
        self.sewed_shape = Shape::default();
        // A null shape: Load never fails.
        let _ = self.load(&Shape::default());
    }

    /// Load(shape): the context shape (local sewing of the shapes added later inside it); clears everything.
    pub fn load(&mut self, s: &Shape) -> Result<()> {
        self.reshape.clear();
        self.shape = if s.is_null() { Shape::default() } else { self.reshape.apply(s, ShapeEnum::Shape)? };
        self.sewed_shape = Shape::default();
        self.nb_shapes = 0;
        self.nb_edges = 0;
        self.nb_vertices = 0;
        self.old_shapes.clear();
        self.degenerated.clear();
        self.free_edges.clear();
        self.multiple_edges.clear();
        self.contigous_edges.clear();
        self.contig_sec_bound.clear();
        self.bound_faces.clear();
        self.bound_sections.clear();
        self.vertex_node.clear();
        self.vertex_node_free.clear();
        self.node_sections.clear();
        self.cutting_node.clear();
        self.section_bound.clear();
        self.little_face.clear();
        self.gap = None;
        Ok(())
    }

    /// Add(shape)
    pub fn add(&mut self, s: &Shape) -> Result<()> {
        if s.is_null() {
            return Ok(());
        }
        let o = self.reshape.apply(s, ShapeEnum::Shape)?;
        if !self.old_shapes.contains(s) {
            self.old_shapes.add(s, o);
        }
        self.nb_shapes = self.old_shapes.extent() as i32;
        Ok(())
    }

    /// Perform(): every phase in turn (see the module documentation).
    pub fn perform(&mut self) -> Result<()> {
        if self.analysis {
            self.face_analysis()?;
        }
        if self.nb_shapes != 0 || !self.shape.is_null() {
            self.find_free_boundaries()?;
            if !self.bound_faces.is_empty() {
                self.vertices_assembling()?;
                if self.cutting {
                    self.cutting()?;
                }
                self.merging()?;
            }
            if self.sewing {
                self.edge_processing()?;
                self.create_sewed_shape()?;
                self.edge_regularity()?;
                if self.same_parameter_mode && self.face_mode {
                    self.same_parameter_shape()?;
                }
            }
            self.create_output_informations()?;
        }
        Ok(())
    }

    /// Records an error that one of OCCT's try/catch blocks swallows: kept only when it is a gap of the port.
    pub(crate) fn swallow(&mut self, e: Error) {
        if e.is_gap() && self.gap.is_none() {
            self.gap = Some(format!("{e:?}"));
        }
    }

    /// The first error from a part not ported that a swallowed exception hid (None: the run is OCCT's).
    pub fn gap(&self) -> Option<&str> {
        self.gap.as_deref()
    }

    // ---- results and queries ----

    /// SewedShape(): null when nothing was sewn (sewing option off, or no usable shape).
    pub fn sewed_shape(&self) -> &Shape {
        &self.sewed_shape
    }

    /// Returns all shells from `sewed_shape()`. If `sewed_shape()` is a single closed face
    /// (which OCCT unwraps out of its 1-face shell, e.g. a single spherical or toroidal face)
    /// with no free edges, wraps that face in a shell so callers can build a solid uniformly.
    pub fn sewed_shells(&self) -> Result<Vec<occt_topo::Shell>> {
        let mut shells = Vec::new();
        let mut sex = occt_topo::Explorer::find(&self.sewed_shape, ShapeEnum::Shell);
        while sex.more() {
            shells.push(occt_topo::Shell::from_shape_unchecked(sex.current().clone()));
            sex.next();
        }
        if shells.is_empty() && self.nb_free_edges() == 0 {
            let mut faces = Vec::new();
            let mut fex = occt_topo::Explorer::find(&self.sewed_shape, ShapeEnum::Face);
            while fex.more() {
                faces.push(fex.current().clone());
                fex.next();
            }
            if faces.len() == 1 {
                let b = occt_topo::Builder;
                let sh = b.make_shell();
                b.add(sh.as_shape(), &faces[0])?;
                shells.push(sh);
            }
        }
        Ok(shells)
    }
    pub fn nb_free_edges(&self) -> i32 {
        self.free_edges.extent() as i32
    }
    /// FreeEdge(index), 1-based. Err(OutOfRange) for a bad index (release OCCT does not check: see the docs).
    pub fn free_edge(&self, i: i32) -> Result<Edge> {
        if i < 1 || i > self.nb_free_edges() {
            return Err(Error::OutOfRange("BRepBuilderAPI_Sewing::FreeEdge"));
        }
        Ok(edge(self.free_edges.find_key(i as usize)))
    }
    pub fn nb_multiple_edges(&self) -> i32 {
        self.multiple_edges.extent() as i32
    }
    pub fn multiple_edge(&self, i: i32) -> Result<Edge> {
        if i < 1 || i > self.nb_multiple_edges() {
            return Err(Error::OutOfRange("BRepBuilderAPI_Sewing::MultipleEdge"));
        }
        Ok(edge(self.multiple_edges.find_key(i as usize)))
    }
    pub fn nb_contigous_edges(&self) -> i32 {
        self.contigous_edges.extent() as i32
    }
    pub fn contigous_edge(&self, i: i32) -> Result<Edge> {
        if i < 1 || i > self.nb_contigous_edges() {
            return Err(Error::OutOfRange("BRepBuilderAPI_Sewing::ContigousEdge"));
        }
        Ok(edge(self.contigous_edges.find_key(i as usize)))
    }
    /// ContigousEdgeCouple(index): the sections merged into the contiguous edge.
    pub fn contigous_edge_couple(&self, i: i32) -> Result<&[Shape]> {
        if i < 1 || i > self.nb_contigous_edges() {
            return Err(Error::OutOfRange("BRepBuilderAPI_Sewing::ContigousEdgeCouple"));
        }
        Ok(self.contigous_edges.find_from_index(i as usize))
    }
    pub fn is_section_bound(&self, section: &Edge) -> bool {
        self.contig_sec_bound.contains(section)
    }
    /// SectionToBoundary(section): Err(NoSuchObject) when the section is not bound.
    pub fn section_to_boundary(&self, section: &Edge) -> Result<Edge> {
        Ok(edge(find(&self.contig_sec_bound, section, "BRepBuilderAPI_Sewing::SectionToBoundary")?))
    }
    pub fn nb_deleted_faces(&self) -> i32 {
        self.little_face.extent() as i32
    }
    pub fn deleted_face(&self, i: i32) -> Result<Face> {
        if i < 1 || i > self.nb_deleted_faces() {
            return Err(Error::OutOfRange("BRepBuilderAPI_Sewing::DeletedFace"));
        }
        Ok(face(self.little_face.find_key(i as usize)))
    }
    pub fn nb_degenerated_shapes(&self) -> i32 {
        self.degenerated.extent() as i32
    }
    pub fn degenerated_shape(&self, i: i32) -> Result<Shape> {
        if i < 1 || i > self.nb_degenerated_shapes() {
            return Err(Error::OutOfRange("BRepBuilderAPI_Sewing::DegeneratedShape"));
        }
        Ok(self.degenerated.find_key(i as usize).clone())
    }

    /// IsDegenerated(shape): a removed face, a degenerated edge, a wire of degenerated edges. Applies the reshaper
    /// (which records what it rebuilds, as OCCT's does).
    pub fn is_degenerated(&mut self, s: &Shape) -> Result<bool> {
        let ns = self.reshape.apply(s, ShapeEnum::Shape)?;
        if s.shape_type() == ShapeEnum::Face {
            return Ok(ns.is_null());
        }
        if ns.is_null() {
            return Ok(false);
        }
        match ns.shape_type() {
            ShapeEnum::Edge => Ok(bt::degenerated(&edge(&ns))),
            ShapeEnum::Wire => {
                let mut d = true;
                for c in TIter::of(&ns) {
                    if !d {
                        break;
                    }
                    d = bt::degenerated(&edge(&c));
                }
                Ok(d)
            }
            _ => Ok(false),
        }
    }

    /// IsModified(shape): an added shape that sewing changed.
    pub fn is_modified(&self, s: &Shape) -> bool {
        match self.old_shapes.seek(s) {
            Some(n) => !n.is_same(s),
            None => false,
        }
    }
    /// Modified(shape): the sewn version of an added shape (the shape itself when it was not added).
    pub fn modified(&self, s: &Shape) -> Shape {
        match self.old_shapes.seek(s) {
            Some(n) => n.clone(),
            None => s.clone(),
        }
    }
    /// IsModifiedSubShape(shape)
    pub fn is_modified_sub_shape(&mut self, s: &Shape) -> Result<bool> {
        let n = self.reshape.apply(s, ShapeEnum::Shape)?;
        Ok(!n.is_same(s))
    }
    /// ModifiedSubShape(shape)
    pub fn modified_sub_shape(&mut self, s: &Shape) -> Result<Shape> {
        Ok(self.reshape.apply(s, ShapeEnum::Shape)?)
    }

    /// WhichFace(edge, index): the index-th face (1-based) of the bound of a free edge or section; null if none.
    pub fn which_face(&self, e: &Edge, index: i32) -> Face {
        let mut bound: Shape = e.as_shape().clone();
        if let Some(b) = self.section_bound.seek(&bound) {
            bound = b.clone();
        }
        if let Some(l) = self.bound_faces.seek(&bound) {
            if index >= 1 && (index as usize) <= l.len() {
                return face(&l[index as usize - 1]);
            }
        }
        Face::default()
    }

    // ---- options ----

    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }
    pub fn set_tolerance(&mut self, t: f64) {
        self.tolerance = t;
    }
    pub fn min_tolerance(&self) -> f64 {
        self.min_tolerance
    }
    pub fn set_min_tolerance(&mut self, t: f64) {
        self.min_tolerance = t;
    }
    pub fn max_tolerance(&self) -> f64 {
        self.max_tolerance
    }
    pub fn set_max_tolerance(&mut self, t: f64) {
        self.max_tolerance = t;
    }
    pub fn face_mode(&self) -> bool {
        self.face_mode
    }
    pub fn set_face_mode(&mut self, b: bool) {
        self.face_mode = b;
    }
    pub fn floating_edges_mode(&self) -> bool {
        self.floating_edges_mode
    }
    pub fn set_floating_edges_mode(&mut self, b: bool) {
        self.floating_edges_mode = b;
    }
    pub fn same_parameter_mode(&self) -> bool {
        self.same_parameter_mode
    }
    pub fn set_same_parameter_mode(&mut self, b: bool) {
        self.same_parameter_mode = b;
    }
    /// LocalTolerancesMode: stored but read nowhere in OCCT 8.0.2's sewing.
    pub fn local_tolerances_mode(&self) -> bool {
        self.local_tolerance_mode
    }
    pub fn set_local_tolerances_mode(&mut self, b: bool) {
        self.local_tolerance_mode = b;
    }
    pub fn non_manifold_mode(&self) -> bool {
        self.nonmanifold
    }
    pub fn set_non_manifold_mode(&mut self, b: bool) {
        self.nonmanifold = b;
    }
    /// GetContext(): the reshaper holding every replacement sewing recorded.
    pub fn context(&self) -> &ReShape {
        &self.reshape
    }
    pub fn context_mut(&mut self) -> &mut ReShape {
        &mut self.reshape
    }
    /// SetContext(theContext)
    pub fn set_context(&mut self, r: ReShape) {
        self.reshape = r;
    }
}
