// Copyright (c) 2011-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_DegreeOfFreedom.hxx,
//  BRepMesh_Vertex.hxx, BRepMesh_VertexInspector.hxx, BRepMesh_VertexTool.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_DegreeOfFreedom`, `BRepMesh_Vertex`, `BRepMesh_VertexInspector`,
//! and `BRepMesh_VertexTool`.

use std::collections::VecDeque;

use occt_gp::{precision, XY};
use occt_sewing::cell_filter::{Action, CellFilter, Inspector};

/// `BRepMesh_DegreeOfFreedom`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum DegreeOfFreedom {
    #[default]
    Free,
    InVolume,
    OnSurface,
    OnCurve,
    Fixed,
    Frontier,
    Deleted,
}

/// `BRepMesh_Vertex`.
#[derive(Clone, Copy, Debug, Default)]
pub struct MeshVertex {
    uv: XY,
    location_3d: i32,
    movability: DegreeOfFreedom,
}

impl MeshVertex {
    pub fn new(uv: XY, location_3d: i32, movability: DegreeOfFreedom) -> Self {
        MeshVertex { uv, location_3d, movability }
    }

    #[inline]
    pub fn coord(&self) -> &XY {
        &self.uv
    }

    #[inline]
    pub fn location_3d(&self) -> i32 {
        self.location_3d
    }

    #[inline]
    pub fn movability(&self) -> DegreeOfFreedom {
        self.movability
    }

    #[inline]
    pub fn set_movability(&mut self, m: DegreeOfFreedom) {
        self.movability = m;
    }
}

/// `BRepMesh_VertexInspector`.
pub struct VertexInspector {
    index: usize,
    min_sq_dist: f64,
    tolerance: [f64; 2],
    vertices: Vec<MeshVertex>,
    del_nodes: VecDeque<usize>,
    point: XY,
}

impl Default for VertexInspector {
    fn default() -> Self {
        Self::new()
    }
}

impl VertexInspector {
    pub fn new() -> Self {
        let mut ins = VertexInspector {
            index: 0,
            min_sq_dist: f64::MAX,
            tolerance: [0.0, 0.0],
            vertices: Vec::new(),
            del_nodes: VecDeque::new(),
            point: XY::new(0.0, 0.0),
        };
        ins.set_tolerance(precision::confusion());
        ins
    }

    pub fn add(&mut self, v: MeshVertex) -> usize {
        if let Some(node_idx) = self.del_nodes.pop_front() {
            self.vertices[node_idx - 1] = v;
            node_idx
        } else {
            self.vertices.push(v);
            self.vertices.len()
        }
    }

    pub fn set_tolerance(&mut self, tol: f64) {
        self.tolerance[0] = tol * tol;
        self.tolerance[1] = 0.0;
    }

    pub fn set_tolerance_xy(&mut self, tol_x: f64, tol_y: f64) {
        self.tolerance[0] = tol_x * tol_x;
        self.tolerance[1] = tol_y * tol_y;
    }

    pub fn clear(&mut self) {
        self.vertices.clear();
        self.del_nodes.clear();
    }

    pub fn delete(&mut self, index: usize) {
        self.vertices[index - 1].set_movability(DegreeOfFreedom::Deleted);
        self.del_nodes.push_back(index);
    }

    pub fn nb_vertices(&self) -> usize {
        self.vertices.len()
    }

    pub fn get_vertex(&self, index: usize) -> &MeshVertex {
        &self.vertices[index - 1]
    }

    pub fn get_vertex_mut(&mut self, index: usize) -> &mut MeshVertex {
        &mut self.vertices[index - 1]
    }

    pub fn set_point(&mut self, p: XY) {
        self.index = 0;
        self.min_sq_dist = f64::MAX;
        self.point = p;
    }

    pub fn get_coincident_point(&self) -> usize {
        self.index
    }

    pub fn del_nodes(&self) -> &VecDeque<usize> {
        &self.del_nodes
    }

    pub fn del_nodes_mut(&mut self) -> &mut VecDeque<usize> {
        &mut self.del_nodes
    }
}

impl Inspector for VertexInspector {
    const DIMENSION: usize = 2;
    type Target = usize;
    type Point = XY;

    fn coord(i: usize, p: &Self::Point) -> f64 {
        if i == 0 { p.x() } else { p.y() }
    }

    fn inspect(&mut self, &target: &Self::Target) -> Action {
        let vertex = self.vertices[target - 1];
        if vertex.movability() == DegreeOfFreedom::Deleted {
            self.del_nodes.push_back(target);
            return Action::Purge;
        }
        let vec = self.point.subtracted(*vertex.coord());
        let in_tol = if self.tolerance[1].abs() < precision::confusion() {
            vec.square_modulus() < self.tolerance[0]
        } else {
            (vec.x() * vec.x()) < self.tolerance[0] && (vec.y() * vec.y()) < self.tolerance[1]
        };
        if in_tol {
            let sq_dist = vec.square_modulus();
            if sq_dist < self.min_sq_dist {
                self.min_sq_dist = sq_dist;
                self.index = target;
            }
        }
        Action::Keep
    }

    fn is_equal(a: &Self::Target, b: &Self::Target) -> bool {
        a == b
    }
}

/// `BRepMesh_VertexTool`.
pub struct VertexTool {
    cell_filter: CellFilter<VertexInspector>,
    selector: VertexInspector,
    tolerance: [f64; 2],
}

impl Default for VertexTool {
    fn default() -> Self {
        Self::new()
    }
}

impl VertexTool {
    pub fn new() -> Self {
        let tol = precision::confusion();
        let mut vt = VertexTool {
            cell_filter: CellFilter::new(tol + 0.05 * tol),
            selector: VertexInspector::new(),
            tolerance: [tol, tol],
        };
        vt.set_tolerance_xy(tol, tol);
        vt
    }

    pub fn set_cell_size(&mut self, size: f64) {
        self.cell_filter.reset(size);
        self.selector.clear();
    }

    pub fn set_cell_size_xy(&mut self, size_x: f64, size_y: f64) {
        self.cell_filter.reset_sizes(&[size_x, size_y]);
        self.selector.clear();
    }

    pub fn set_tolerance(&mut self, tol: f64) {
        self.selector.set_tolerance(tol);
        self.tolerance = [tol, tol];
    }

    pub fn set_tolerance_xy(&mut self, tol_x: f64, tol_y: f64) {
        self.selector.set_tolerance_xy(tol_x, tol_y);
        self.tolerance = [tol_x, tol_y];
    }

    pub fn get_tolerance(&self) -> (f64, f64) {
        (self.tolerance[0], self.tolerance[1])
    }

    fn expand_point(&self, p: &XY) -> (XY, XY) {
        (
            XY::new(p.x() - self.tolerance[0], p.y() - self.tolerance[1]),
            XY::new(p.x() + self.tolerance[0], p.y() + self.tolerance[1]),
        )
    }

    pub fn find_index(&mut self, v: &MeshVertex) -> usize {
        self.selector.set_point(*v.coord());
        self.cell_filter.inspect(v.coord(), &mut self.selector);
        self.selector.get_coincident_point()
    }

    pub fn add(&mut self, v: MeshVertex, is_force_add: bool) -> usize {
        let mut idx = if is_force_add { 0 } else { self.find_index(&v) };
        if idx == 0 {
            idx = self.selector.add(v);
            let (pmin, pmax) = self.expand_point(v.coord());
            self.cell_filter.add_box(idx, &pmin, &pmax);
        }
        idx
    }

    pub fn delete_vertex(&mut self, index: usize) {
        let coord = *self.selector.get_vertex(index).coord();
        let (pmin, pmax) = self.expand_point(&coord);
        self.cell_filter.remove_box(&index, &pmin, &pmax);
        self.selector.delete(index);
    }

    pub fn substitute(&mut self, index: usize, v: MeshVertex) {
        let old_coord = *self.selector.get_vertex(index).coord();
        let (pmin, pmax) = self.expand_point(&old_coord);
        self.cell_filter.remove_box(&index, &pmin, &pmax);
        *self.selector.get_vertex_mut(index) = v;
        let (pmin2, pmax2) = self.expand_point(v.coord());
        self.cell_filter.add_box(index, &pmin2, &pmax2);
    }

    pub fn find_key(&self, index: usize) -> &MeshVertex {
        self.selector.get_vertex(index)
    }

    pub fn find_key_mut(&mut self, index: usize) -> &mut MeshVertex {
        self.selector.get_vertex_mut(index)
    }

    pub fn extent(&self) -> usize {
        self.selector.nb_vertices()
    }

    pub fn is_empty(&self) -> bool {
        self.extent() == 0
    }
}
