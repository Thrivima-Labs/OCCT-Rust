//! Port of `ShapeUpgrade_RemoveInternalWires.{hxx,lxx,cxx}`.
//!
//! Removes all internal wires having contour area less than `min_area` and,
//! when `remove_face_mode` is true (default), removes faces whose outer wire
//! consists only of edges from removed internal wires (and seam edges).

use occt_gp::precision;
use occt_shapeanalysis::shape_analysis;
use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status, WireData};
use occt_topo::top_tools::{IndexedDataMapOfShapeListOfShape, IndexedMapOfShape};
use occt_topo::{top_exp, Face, Shape, ShapeEnum, Wire};

use crate::tool::ShapeUpgradeTool;

/// Port of `ShapeUpgrade_RemoveInternalWires`.
#[derive(Clone)]
pub struct RemoveInternalWires {
    pub tool: ShapeUpgradeTool,
    pub status: i32,
    shape: Shape,
    result: Shape,
    min_area: f64,
    remove_faces_mode: bool,
    edge_faces: IndexedDataMapOfShapeListOfShape,
    /// Map from edge (keyed by `is_same`) to list of faces whose removed internal wire contains it.
    remove_edges: IndexedDataMapOfShapeListOfShape,
    removed_faces: Vec<Shape>,
    removed_wires: Vec<Shape>,
}

impl Default for RemoveInternalWires {
    fn default() -> Self {
        Self::new()
    }
}

impl RemoveInternalWires {
    pub fn new() -> Self {
        let mut tool = ShapeUpgradeTool::new();
        tool.set_context(Some(ShapeBuildReShape::new()));
        Self {
            tool,
            status: encode_status(Status::Ok),
            shape: Shape::default(),
            result: Shape::default(),
            min_area: 0.0,
            remove_faces_mode: true,
            edge_faces: IndexedDataMapOfShapeListOfShape::new(),
            remove_edges: IndexedDataMapOfShapeListOfShape::new(),
            removed_faces: Vec::new(),
            removed_wires: Vec::new(),
        }
    }

    pub fn from_shape(shape: Shape) -> Self {
        let mut s = Self::new();
        s.init(shape);
        s
    }

    pub fn init(&mut self, shape: Shape) {
        self.shape = shape.clone();
        self.tool.ensure_context().apply(&shape, ShapeEnum::Shape);
        self.edge_faces.clear();
        top_exp::map_shapes_and_ancestors(&self.shape, ShapeEnum::Edge, ShapeEnum::Face, &mut self.edge_faces);
        self.status = encode_status(Status::Ok);
        self.min_area = 0.0;
        self.remove_faces_mode = true;
    }

    pub fn set_min_area(&mut self, area: f64) {
        self.min_area = area;
    }

    pub fn min_area(&self) -> f64 {
        self.min_area
    }

    pub fn set_remove_face_mode(&mut self, mode: bool) {
        self.remove_faces_mode = mode;
    }

    pub fn remove_face_mode(&self) -> bool {
        self.remove_faces_mode
    }

    pub fn get_result(&self) -> &Shape {
        &self.result
    }

    pub fn removed_faces(&self) -> &[Shape] {
        &self.removed_faces
    }

    pub fn removed_wires(&self) -> &[Shape] {
        &self.removed_wires
    }

    pub fn status(&self, s: Status) -> bool {
        decode_status(self.status, s)
    }

    pub fn perform(&mut self) -> bool {
        self.clear();
        if self.shape.is_null() {
            self.status |= encode_status(Status::Fail1);
            return false;
        }
        let shape = self.shape.clone();
        let mut exp_f = top_exp::Explorer::new(&shape, ShapeEnum::Face, ShapeEnum::Shape);
        while exp_f.more() {
            if let Some(f) = crate::as_face(exp_f.current()) {
                self.remove_small_wire(&f, None);
            }
            exp_f.next();
        }
        if self.remove_faces_mode {
            self.remove_small_faces();
        }
        self.result = self.tool.ensure_context().apply(&self.shape, ShapeEnum::Shape);
        self.status(Status::Done)
    }

    pub fn perform_shapes(&mut self, seq_shapes: &[Shape]) -> bool {
        if self.shape.is_null() {
            self.status |= encode_status(Status::Fail1);
            return false;
        }
        self.clear();
        let mut wire_faces = IndexedDataMapOfShapeListOfShape::new();
        for s in seq_shapes {
            if s.shape_type() == ShapeEnum::Face {
                if let Some(f) = crate::as_face(s) {
                    self.remove_small_wire(&f, None);
                }
            } else if s.shape_type() == ShapeEnum::Wire {
                if wire_faces.extent() == 0 {
                    top_exp::map_shapes_and_ancestors(
                        &self.shape,
                        ShapeEnum::Wire,
                        ShapeEnum::Face,
                        &mut wire_faces,
                    );
                }
                let idx = wire_faces.find_index(s);
                if idx != 0 {
                    let faces = wire_faces.find_from_index(idx).to_vec();
                    let w = crate::as_wire(s);
                    for f_s in faces {
                        if let Some(f) = crate::as_face(&f_s) {
                            self.remove_small_wire(&f, w.as_ref());
                        }
                    }
                }
            }
        }
        if self.remove_faces_mode {
            self.remove_small_faces();
        }
        self.result = self.tool.ensure_context().apply(&self.shape, ShapeEnum::Shape);
        self.status(Status::Done)
    }

    fn remove_small_wire(&mut self, face: &Face, target_wire: Option<&Wire>) {
        let out_w = shape_analysis::outer_wire(face);
        let f_shape: Shape = face.clone().into();
        let out_w_shape: Shape = out_w.into();

        for child in crate::children(&f_shape) {
            if child.shape_type() != ShapeEnum::Wire || child.is_same(&out_w_shape) {
                continue;
            }
            let Some(w) = crate::as_wire(&child) else {
                continue;
            };
            if let Some(tw) = target_wire {
                if !tw.is_same(&w) {
                    continue;
                }
            }
            let an_area = shape_analysis::contour_area(&w);
            if an_area < self.min_area - precision::confusion() {
                let w_shape: Shape = w.clone().into();
                self.tool.ensure_context().remove(&w_shape);
                self.removed_wires.push(w_shape.clone());
                self.status |= encode_status(Status::Done1);
                if !self.remove_faces_mode {
                    continue;
                }
                for e in crate::children(&w_shape) {
                    let idx = self.remove_edges.find_index(&e);
                    if idx != 0 {
                        self.remove_edges.change_from_index(idx).push(f_shape.clone());
                    } else {
                        self.remove_edges.add(&e, vec![f_shape.clone()]);
                    }
                }
            }
        }
    }

    fn remove_small_faces(&mut self) {
        let wires = self.removed_wires.clone();
        for wire in wires {
            let mut face_candidates = IndexedMapOfShape::new();
            for edge in crate::children(&wire) {
                let ef_idx = self.edge_faces.find_index(&edge);
                if ef_idx == 0 {
                    self.status |= encode_status(Status::Fail2);
                    continue;
                }
                let lface1 = self.edge_faces.find_from_index(ef_idx).to_vec();
                let re_idx = self.remove_edges.find_index(&edge);
                let lface2 = if re_idx != 0 {
                    self.remove_edges.find_from_index(re_idx).to_vec()
                } else {
                    Vec::new()
                };
                // Faithful OCCT quirk: aliter2 is declared outside the aliter loop in OCCT,
                // so it is not reset between iterations.
                let mut l2_pos = 0usize;
                for f1_raw in lface1 {
                    let af = self.tool.ensure_context().apply(&f1_raw, ShapeEnum::Shape);
                    if af.is_null() {
                        continue;
                    }
                    let mut is_find = false;
                    while l2_pos < lface2.len() && !is_find {
                        let f2 = self.tool.ensure_context().apply(&lface2[l2_pos], ShapeEnum::Shape);
                        is_find = af.is_same(&f2);
                        l2_pos += 1;
                    }
                    if !is_find {
                        if let Some(face) = crate::as_face(&af) {
                            let w_out: Shape = shape_analysis::outer_wire(&face).into();
                            let is_outer = crate::children(&w_out).iter().any(|ev| edge.is_same(ev));
                            if is_outer {
                                face_candidates.add(&af);
                            }
                        }
                    }
                }
            }

            for k in 1..=face_candidates.extent() {
                let af = face_candidates.find_key(k).clone();
                let Some(face) = crate::as_face(&af) else {
                    continue;
                };
                let out_w = shape_analysis::outer_wire(&face);
                let (mut sewd, _) = WireData::from_wire(&out_w, true, false);
                let mut nb_not_removed = 0usize;
                for n in 1..=sewd.nb_edges() {
                    if sewd.is_seam(n) {
                        continue;
                    }
                    let ae: Shape = sewd.edge(n).into();
                    if self.remove_edges.find_index(&ae) == 0 {
                        let ef_idx = self.edge_faces.find_index(&ae);
                        if ef_idx != 0 {
                            let lface3 = self.edge_faces.find_from_index(ef_idx).to_vec();
                            for f3_raw in lface3 {
                                let af2 = self.tool.ensure_context().apply(&f3_raw, ShapeEnum::Shape);
                                if af2.is_null() {
                                    continue;
                                }
                                if !af.is_same(&af2) && !face_candidates.contains(&af2) {
                                    nb_not_removed += 1;
                                }
                            }
                        }
                    }
                }
                if nb_not_removed == 0 {
                    self.tool.ensure_context().remove(&af);
                    self.removed_faces.push(af);
                }
            }
        }

        if !self.removed_faces.is_empty() {
            self.status |= encode_status(Status::Done2);
        }
    }

    fn clear(&mut self) {
        self.remove_edges.clear();
        self.removed_faces.clear();
        self.removed_wires.clear();
        self.status = encode_status(Status::Ok);
    }
}
