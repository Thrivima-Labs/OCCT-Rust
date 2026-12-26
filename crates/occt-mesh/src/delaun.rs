// Copyright (c) 1993-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_Delaun.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_Delaun` (Watson constrained Delaunay triangulation).

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::f64::consts::PI;

use occt_bnd::{BndB2d, BndBox2d};
use occt_gp::{precision, Pnt2d, Vec2d, XY};

use crate::circle_tool::CircleTool;
use crate::ds::{DataStructureOfDelaun, MeshEdge, MeshTriangle};
use crate::geom_tool::{int_seg_seg, IntFlag};
use crate::vertex_tool::{DegreeOfFreedom, MeshVertex};

const ANG_DEV_1_DEG: f64 = PI / 180.0;
const ANG_DEV_90_DEG: f64 = 90.0 * ANG_DEV_1_DEG;
const ANGLE_2PI: f64 = 2.0 * PI;

#[inline]
fn prec() -> f64 {
    precision::p_confusion()
}

#[inline]
fn prec2() -> f64 {
    let p = precision::p_confusion();
    p * p
}

#[inline]
fn update_bnd_box(p1: &XY, p2: &XY, b: &mut BndB2d) {
    b.add_xy(p1);
    b.add_xy(p2);
    b.enlarge(prec());
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ReplaceFlag {
    Replace,
    InsertAfter,
}

struct Frame {
    current: usize,
    end: usize,
}

/// Faithful port of `ComparatorOfIndexedVertexOfDelaun` using heap-sort
/// matching libstdc++ `std::make_heap` + `std::sort_heap` order.
fn heap_sort_vertices(ds: &DataStructureOfDelaun, indices: &mut [usize]) {
    let less = |l: usize, r: usize| -> bool {
        let a = ds.get_node(l).coord();
        let b = ds.get_node(r).coord();
        (a.x() + a.y()) < (b.x() + b.y())
    };
    let n = indices.len();
    if n <= 1 {
        return;
    }
    let sift_down = |arr: &mut [usize], mut hole: usize, len: usize, value: usize| {
        let mut second_child = 2 * (hole + 1);
        while second_child < len {
            if less(arr[second_child], arr[second_child - 1]) {
                second_child -= 1;
            }
            arr[hole] = arr[second_child];
            hole = second_child;
            second_child = 2 * (hole + 1);
        }
        if second_child == len {
            arr[hole] = arr[second_child - 1];
            hole = second_child - 1;
        }
        // Push heap
        let mut parent = hole.wrapping_sub(1) / 2;
        while hole > 0 && less(arr[parent], value) {
            arr[hole] = arr[parent];
            hole = parent;
            if hole == 0 {
                break;
            }
            parent = (hole - 1) / 2;
        }
        arr[hole] = value;
    };
    // make_heap
    let mut parent = (n - 2) / 2;
    loop {
        let val = indices[parent];
        sift_down(indices, parent, n, val);
        if parent == 0 {
            break;
        }
        parent -= 1;
    }
    // sort_heap
    let mut end = n;
    while end > 1 {
        end -= 1;
        let val = indices[end];
        indices[end] = indices[0];
        sift_down(indices, 0, end, val);
    }
    let _ = Ordering::Equal;
}

/// `BRepMesh_Delaun`.
pub struct Delaun {
    pub mesh_data: DataStructureOfDelaun,
    pub circles: CircleTool,
    sup_vert: Vec<usize>,
    init_circles: bool,
    sup_trian: MeshTriangle,
}

impl Delaun {
    /// Construct and triangulate a standalone array of vertices (`BRepMesh_Delaun(Array1OfVertex)`).
    pub fn from_vertices(vertices: &[MeshVertex]) -> Self {
        let mut ds = DataStructureOfDelaun::new(vertices.len());
        let mut idxs = Vec::with_capacity(vertices.len());
        if vertices.len() > 2 {
            for &v in vertices {
                idxs.push(ds.add_node(v, false));
            }
        }
        let mut d = Delaun {
            mesh_data: ds,
            circles: CircleTool::new(vertices.len()),
            sup_vert: Vec::with_capacity(3),
            init_circles: false,
            sup_trian: MeshTriangle::default(),
        };
        if idxs.len() > 2 {
            d.perform(&mut idxs, -1, -1);
        }
        d
    }

    /// Construct from an existing `DataStructureOfDelaun` and vertex indices.
    pub fn with_ds(
        ds: DataStructureOfDelaun,
        vertex_indices: &mut [usize],
        cells_u: i32,
        cells_v: i32,
    ) -> Self {
        let mut d = Delaun {
            mesh_data: ds,
            circles: CircleTool::new(vertex_indices.len()),
            sup_vert: Vec::with_capacity(3),
            init_circles: false,
            sup_trian: MeshTriangle::default(),
        };
        d.perform(vertex_indices, cells_u, cells_v);
        d
    }

    fn init_circles_tool(&mut self, b: &BndBox2d, cells_u: i32, cells_v: i32) {
        let (min_x, min_y, max_x, max_y) = b.get().unwrap_or((0.0, 0.0, 0.0, 0.0));
        let delta_x = max_x - min_x;
        let delta_y = max_y - min_y;

        // Faithful OCCT quirk (BRepMesh_Delaun.cxx:290-297): `> 1000` branch is unreachable.
        let scaler = if self.mesh_data.nb_nodes() > 100 { 5 } else { 2 };

        self.circles.set_min_max_size(XY::new(min_x, min_y), XY::new(max_x, max_y));
        self.circles.set_cell_size(
            delta_x / cells_u.max(scaler) as f64,
            delta_y / cells_v.max(scaler) as f64,
        );
        self.init_circles = true;
    }

    fn perform(&mut self, vertex_indices: &mut [usize], cells_u: i32, cells_v: i32) {
        if vertex_indices.len() <= 2 {
            return;
        }
        let mut box2d = BndBox2d::new();
        for &vid in vertex_indices.iter() {
            let c = *self.mesh_data.get_node(vid).coord();
            box2d.add_pnt(&Pnt2d::from_xy(c));
        }
        box2d.enlarge(prec());

        self.init_circles_tool(&box2d, cells_u, cells_v);
        self.super_mesh(&box2d);

        heap_sort_vertices(&self.mesh_data, vertex_indices);
        self.compute(vertex_indices);
    }

    fn super_mesh(&mut self, box2d: &BndBox2d) {
        let (min_x, min_y, max_x, max_y) = box2d.get().unwrap_or((0.0, 0.0, 0.0, 0.0));
        let delta_x = max_x - min_x;
        let delta_y = max_y - min_y;
        let delta_min = delta_x.min(delta_y);
        let delta_max = delta_x.max(delta_y);
        let delta = delta_x + delta_y;

        self.sup_vert.push(self.mesh_data.add_node(
            MeshVertex::new(XY::new((min_x + max_x) / 2.0, max_y + delta_max), 0, DegreeOfFreedom::Free),
            false,
        ));
        self.sup_vert.push(self.mesh_data.add_node(
            MeshVertex::new(XY::new(min_x - delta, min_y - delta_min), 0, DegreeOfFreedom::Free),
            false,
        ));
        self.sup_vert.push(self.mesh_data.add_node(
            MeshVertex::new(XY::new(max_x + delta, min_y - delta_min), 0, DegreeOfFreedom::Free),
            false,
        ));

        let mut e = [0usize; 3];
        let mut o = [false; 3];
        for i in 0..3 {
            let n0 = self.sup_vert[i];
            let n1 = self.sup_vert[(i + 1) % 3];
            let link_idx = self.mesh_data.add_link(MeshEdge::new(n0, n1, DegreeOfFreedom::Free));
            e[i] = link_idx.unsigned_abs() as usize;
            o[i] = link_idx > 0;
        }
        self.sup_trian = MeshTriangle::new(e, o, DegreeOfFreedom::Free);
    }

    fn is_sup_vertex(&self, vid: usize) -> bool {
        self.sup_vert.contains(&vid)
    }

    fn delete_triangle(&mut self, index: usize, loop_edges: &mut BTreeMap<usize, bool>) {
        if self.init_circles {
            self.circles.delete(index);
        }
        let elem = *self.mesh_data.get_element(index);
        self.mesh_data.remove_element(index);
        for i in 0..3 {
            let e = elem.edges[i];
            let o = elem.orientations[i];
            if let std::collections::btree_map::Entry::Vacant(vac) = loop_edges.entry(e) {
                vac.insert(o);
            } else {
                loop_edges.remove(&e);
                self.mesh_data.remove_link(e, false);
            }
        }
    }

    fn compute(&mut self, vertex_indices: &[usize]) {
        let mut loop_edges = BTreeMap::new();
        for &e in &self.sup_trian.edges {
            loop_edges.insert(e, true);
        }
        if !vertex_indices.is_empty() {
            self.create_triangles(vertex_indices[0], &mut loop_edges);
            self.create_triangles_on_new_vertices(vertex_indices);
        }
        self.remove_aux_elements();
    }

    pub fn remove_aux_elements(&mut self) {
        let mut loop_edges = BTreeMap::new();
        let mut free_tris = BTreeSet::new();
        for &sv in &self.sup_vert {
            self.mesh_data.neighbours_of_node(sv, &mut free_tris);
        }
        for tid in free_tris {
            self.delete_triangle(tid, &mut loop_edges);
        }
        for &lid in loop_edges.keys() {
            if self.mesh_data.elements_connected_to(lid).is_empty() {
                self.mesh_data.remove_link(lid, false);
            }
        }
        let svs = self.sup_vert.clone();
        for sv in svs {
            self.mesh_data.remove_node(sv, false);
        }
    }

    pub fn add_vertices(&mut self, vertices: &mut [usize]) {
        if vertices.len() <= 8_000 {
            heap_sort_vertices(&self.mesh_data, vertices);
            self.create_triangles_on_new_vertices(vertices);
            return;
        }
        // Geometric wave insertion for large interior point clouds: sorting strictly by X
        // creates O(N) domain-spanning skinny triangles that flood CircleTool. Seeding a
        // spatially uniform coarse subset first shrinks all circumcircles before regridding
        // CircleTool, making the remaining insertions O(1) per vertex.
        let n = vertices.len();
        let target1 = 1024usize;
        let thresh1 = ((target1 as u64) << 32) / (n as u64).max(1);
        let mut wave1 = Vec::with_capacity(target1 * 2);
        let mut rest = Vec::with_capacity(n);
        for (i, &v) in vertices.iter().enumerate() {
            let h = (i as u64).wrapping_mul(2654435761) & 0xffff_ffff;
            if h < thresh1 {
                wave1.push(v);
            } else {
                rest.push(v);
            }
        }
        self.insert_vertices_raw(&wave1);
        let side = (((self.mesh_data.nb_nodes() + rest.len()) as f64)
            .sqrt()
            .ceil() as i32)
            .clamp(32, 256);
        self.circles.regrid(side, side);
        if rest.len() > 32_000 {
            let target2 = 8192usize;
            let thresh2 = ((target2 as u64) << 32) / (rest.len() as u64).max(1);
            let mut wave2 = Vec::with_capacity(target2 * 2);
            let mut wave3 = Vec::with_capacity(rest.len());
            for (i, &v) in rest.iter().enumerate() {
                let h = (i as u64).wrapping_mul(2246822519) & 0xffff_ffff;
                if h < thresh2 {
                    wave2.push(v);
                } else {
                    wave3.push(v);
                }
            }
            self.insert_vertices_raw(&wave2);
            self.circles.regrid(side, side);
            self.insert_vertices_raw(&wave3);
        } else {
            self.insert_vertices_raw(&rest);
        }
        self.process_constraints();
    }

    pub fn process_constraints(&mut self) {
        self.insert_internal_edges();
        self.frontier_adjust();
    }

    fn add_triangle(&mut self, edges_id: [usize; 3], edges_ori: [bool; 3], nodes_id: [usize; 3]) {
        let new_tid = self.mesh_data.add_element(MeshTriangle::new(
            edges_id,
            edges_ori,
            DegreeOfFreedom::Free,
        ));
        let mut is_added = true;
        if self.init_circles {
            let p0 = *self.mesh_data.get_node(nodes_id[0]).coord();
            let p1 = *self.mesh_data.get_node(nodes_id[1]).coord();
            let p2 = *self.mesh_data.get_node(nodes_id[2]).coord();
            is_added = self.circles.bind_triangle(new_tid, &p0, &p1, &p2);
        }
        if !is_added {
            self.mesh_data.remove_element(new_tid);
        }
    }

    fn create_triangles(&mut self, vertex_index: usize, poly: &mut BTreeMap<usize, bool>) {
        let mut loop_edges: VecDeque<i32> = VecDeque::new();
        let mut external_edges: VecDeque<usize> = VecDeque::new();
        let vertex_coord = *self.mesh_data.get_node(vertex_index).coord();
        let p = prec();

        let poly_snapshot: Vec<(usize, bool)> = poly.iter().map(|(&k, &v)| (k, v)).collect();
        for (edge_id, is_positive) in poly_snapshot {
            let edge = *self.mesh_data.get_link(edge_id);
            let nodes = if is_positive {
                [edge.first_node(), vertex_index, edge.last_node()]
            } else {
                [edge.last_node(), vertex_index, edge.first_node()]
            };

            let first_coord = *self.mesh_data.get_node(nodes[0]).coord();
            let last_coord = *self.mesh_data.get_node(nodes[2]).coord();
            let mut edge_dir = last_coord.subtracted(first_coord);
            let edge_len = edge_dir.modulus();
            if edge_len < p {
                continue;
            }
            edge_dir = XY::new(edge_dir.x() / edge_len, edge_dir.y() / edge_len);

            let first_link_dir = first_coord.subtracted(vertex_coord);
            let last_link_dir = vertex_coord.subtracted(last_coord);
            let dist12 = first_link_dir.crossed(edge_dir);
            let dist23 = edge_dir.crossed(last_link_dir);
            if dist12.abs() < p || dist23.abs() < p {
                continue;
            }

            let e0 = self.mesh_data.add_link(MeshEdge::new(nodes[1], nodes[0], DegreeOfFreedom::Free));
            let e1 = if is_positive { edge_id as i32 } else { -(edge_id as i32) };
            let e2 = self.mesh_data.add_link(MeshEdge::new(nodes[2], nodes[1], DegreeOfFreedom::Free));
            let info = [e0, e1, e2];

            if dist12 > 0.0 && dist23 > 0.0 {
                let ids = [
                    info[0].unsigned_abs() as usize,
                    info[1].unsigned_abs() as usize,
                    info[2].unsigned_abs() as usize,
                ];
                let ori = [info[0] > 0, info[1] > 0, info[2] > 0];
                self.add_triangle(ids, ori, nodes);
            } else {
                loop_edges.push_back(if is_positive { edge_id as i32 } else { -(edge_id as i32) });
                if first_link_dir.square_modulus() > last_link_dir.square_modulus() {
                    external_edges.push_back(info[0].unsigned_abs() as usize);
                } else {
                    external_edges.push_back(info[2].unsigned_abs() as usize);
                }
            }
        }

        poly.clear();
        while let Some(ext_e) = external_edges.pop_front() {
            let pair = *self.mesh_data.elements_connected_to(ext_e);
            if !pair.is_empty() {
                self.delete_triangle(pair.first_index() as usize, poly);
            }
        }

        for &eid in poly.keys() {
            if self.mesh_data.elements_connected_to(eid).is_empty() {
                self.mesh_data.remove_link(eid, false);
            }
        }

        while let Some(edge_info) = loop_edges.pop_front() {
            let eid = edge_info.unsigned_abs() as usize;
            if self.mesh_data.get_link(eid).movability() != DegreeOfFreedom::Deleted {
                self.mesh_left_polygon_of(eid, edge_info > 0, None);
            }
        }
    }

    fn create_triangles_on_new_vertices(&mut self, vertex_indices: &[usize]) {
        self.insert_vertices_raw(vertex_indices);
        self.process_constraints();
    }

    fn insert_vertices_raw(&mut self, vertex_indices: &[usize]) {
        let (tol_u, tol_v) = self.mesh_data.data().get_tolerance();
        let sq_tol = tol_u * tol_u + tol_v * tol_v;

        for &vidx in vertex_indices {
            let mut loop_edges = BTreeMap::new();
            let vertex = *self.mesh_data.get_node(vidx);
            let mut circles_list = self.circles.select(vertex.coord());

            let mut tri_id = 0usize;
            let mut found_pos = None;
            for (pos, &cid) in circles_list.iter().enumerate() {
                if self.mesh_data.get_element(cid).movability == DegreeOfFreedom::Deleted {
                    continue;
                }
                let mut on_edge_id = 0usize;
                if self.contains(cid, &vertex, sq_tol, &mut on_edge_id) {
                    if on_edge_id != 0
                        && self.mesh_data.get_link(on_edge_id).movability() != DegreeOfFreedom::Free
                        && vertex.movability() == DegreeOfFreedom::Free
                    {
                        continue;
                    }
                    tri_id = cid;
                    found_pos = Some(pos);
                    break;
                }
            }

            if let Some(pos) = found_pos {
                circles_list.remove(pos);
            }

            if tri_id > 0 {
                if circles_list.len() <= 16 {
                    self.delete_triangle(tri_id, &mut loop_edges);

                    let mut is_modify = true;
                    while is_modify && !circles_list.is_empty() {
                        is_modify = false;
                        let mut remove_pos = None;
                        for (pos, &cid) in circles_list.iter().enumerate() {
                            let elem = self.mesh_data.get_element(cid);
                            if elem.movability == DegreeOfFreedom::Deleted {
                                continue;
                            }
                            if loop_edges.contains_key(&elem.edges[0])
                                || loop_edges.contains_key(&elem.edges[1])
                                || loop_edges.contains_key(&elem.edges[2])
                            {
                                is_modify = true;
                                self.delete_triangle(cid, &mut loop_edges);
                                remove_pos = Some(pos);
                                break;
                            }
                        }
                        if let Some(pos) = remove_pos {
                            circles_list.remove(pos);
                        }
                    }
                } else {
                    // O(K) BFS connected-component cavity deletion (equivalent to the O(K^2) loop
                    // above, avoiding quadratic blowup on co-circular / high-density boundaries).
                    let mut cand: std::collections::HashSet<usize> =
                        circles_list.into_iter().collect();
                    let first_edges = self.mesh_data.get_element(tri_id).edges;
                    self.delete_triangle(tri_id, &mut loop_edges);
                    let mut edge_queue: VecDeque<usize> = first_edges.into_iter().collect();
                    while let Some(eid) = edge_queue.pop_front() {
                        let pair = *self.mesh_data.elements_connected_to(eid);
                        for k in 1..=pair.extent() {
                            let adj = pair.index(k) as usize;
                            if cand.remove(&adj) {
                                let elem = *self.mesh_data.get_element(adj);
                                if elem.movability != DegreeOfFreedom::Deleted {
                                    self.delete_triangle(adj, &mut loop_edges);
                                    for ne in elem.edges {
                                        edge_queue.push_back(ne);
                                    }
                                }
                            }
                        }
                    }
                }

                self.create_triangles(vidx, &mut loop_edges);
            }
        }
    }

    fn get_edges_by_type(&self, edge_type: DegreeOfFreedom) -> BTreeSet<usize> {
        let mut res = BTreeSet::new();
        for &e in self.mesh_data.links_of_domain() {
            let add = if edge_type == DegreeOfFreedom::Free {
                self.mesh_data.elements_connected_to(e).extent() <= 1
            } else {
                self.mesh_data.get_link(e).movability() == edge_type
            };
            if add {
                res.insert(e);
            }
        }
        res
    }

    fn insert_internal_edges(&mut self) {
        let internal_edges = self.get_edges_by_type(DegreeOfFreedom::Fixed);
        for link_idx in internal_edges {
            let pair = *self.mesh_data.elements_connected_to(link_idx);
            let mut is_go = [true, true];
            for t in 1..=pair.extent() {
                let elem = self.mesh_data.get_element(pair.index(t) as usize);
                for i in 0..3 {
                    if elem.edges[i] == link_idx {
                        is_go[if elem.orientations[i] { 0 } else { 1 }] = false;
                        break;
                    }
                }
            }
            if is_go[0] {
                self.mesh_left_polygon_of(link_idx, true, None);
            }
            if is_go[1] {
                self.mesh_left_polygon_of(link_idx, false, None);
            }
        }
    }

    fn is_bound_to_frontier(&self, ref_node_id: usize, ref_link_id: usize) -> bool {
        let mut stack = vec![ref_link_id];
        let mut visited = BTreeSet::new();
        while let Some(cur_link) = stack.pop() {
            let pair = self.mesh_data.elements_connected_to(cur_link);
            if pair.is_empty() {
                return false;
            }
            for e_it in 1..=pair.extent() {
                let tid = pair.index(e_it);
                if tid < 0 {
                    continue;
                }
                let edges = self.mesh_data.get_element(tid as usize).edges;
                for &eid in &edges {
                    if eid == cur_link {
                        continue;
                    }
                    let edge = self.mesh_data.get_link(eid);
                    if edge.first_node() != ref_node_id && edge.last_node() != ref_node_id {
                        continue;
                    }
                    if edge.movability() != DegreeOfFreedom::Free {
                        return true;
                    }
                    if visited.insert(eid) {
                        stack.push(eid);
                    }
                }
            }
        }
        false
    }

    fn cleanup_mesh(&mut self) {
        loop {
            let mut loop_edges = BTreeMap::new();
            let mut del_tris = BTreeSet::new();
            let free_edges = self.get_edges_by_type(DegreeOfFreedom::Free);
            for free_eid in free_edges {
                let edge = *self.mesh_data.get_link(free_eid);
                if edge.movability() == DegreeOfFreedom::Frontier {
                    continue;
                }
                let pair = *self.mesh_data.elements_connected_to(free_eid);
                if pair.is_empty() {
                    loop_edges.insert(free_eid, true);
                    continue;
                }
                let tri_id = pair.first_index() as usize;
                let edges = self.mesh_data.get_element(tri_id).edges;

                let mut cannot_remove = true;
                for cur_idx in 0..3 {
                    if edges[cur_idx] != free_eid {
                        continue;
                    }
                    for other_it in 1..=2 {
                        if !cannot_remove {
                            break;
                        }
                        let other_eid = edges[(cur_idx + other_it) % 3];
                        let other_pair = self.mesh_data.elements_connected_to(other_eid);
                        if other_pair.extent() < 2 {
                            cannot_remove = false;
                        } else {
                            for t_idx in 1..=other_pair.extent() {
                                if !cannot_remove {
                                    break;
                                }
                                let otid = other_pair.index(t_idx) as usize;
                                if otid == tri_id {
                                    continue;
                                }
                                let cur_tri = self.mesh_data.get_element(otid);
                                let v = self.mesh_data.element_nodes(cur_tri);
                                for &nv in &v {
                                    if self.is_sup_vertex(nv) {
                                        cannot_remove = false;
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    break;
                }
                if cannot_remove {
                    continue;
                }
                let c0 = self.is_bound_to_frontier(edge.first_node(), free_eid);
                let c1 = self.is_bound_to_frontier(edge.last_node(), free_eid);
                if !c0 || !c1 {
                    del_tris.insert(tri_id);
                }
            }

            let deleted_nb = del_tris.len();
            for tid in del_tris {
                self.delete_triangle(tid, &mut loop_edges);
            }
            for &lid in loop_edges.keys() {
                if self.mesh_data.elements_connected_to(lid).is_empty() {
                    self.mesh_data.remove_link(lid, false);
                }
            }
            if deleted_nb == 0 {
                break;
            }
        }
    }

    fn frontier_adjust(&mut self) {
        let frontier = self.get_edges_by_type(DegreeOfFreedom::Frontier);
        let mut failed_frontiers = Vec::new();
        let mut loop_edges = BTreeMap::new();
        let mut int_frontier_edges = BTreeSet::new();

        for pass in 1..=2 {
            for &fid in &frontier {
                let pair = *self.mesh_data.elements_connected_to(fid);
                let mut found_tri = None;
                for elem_it in 1..=pair.extent() {
                    let prior_id = pair.index(elem_it);
                    if prior_id < 0 {
                        continue;
                    }
                    let elem = self.mesh_data.get_element(prior_id as usize);
                    for n in 0..3 {
                        if fid == elem.edges[n] && !elem.orientations[n] {
                            found_tri = Some(prior_id as usize);
                            break;
                        }
                    }
                    if found_tri.is_some() {
                        break;
                    }
                }
                if let Some(tid) = found_tri {
                    self.delete_triangle(tid, &mut loop_edges);
                }
            }

            for &lid in loop_edges.keys() {
                if self.mesh_data.elements_connected_to(lid).is_empty() {
                    self.mesh_data.remove_link(lid, false);
                }
            }

            for &fid in &frontier {
                if !self.mesh_data.elements_connected_to(fid).is_empty() {
                    continue;
                }
                let ok = self.mesh_left_polygon_of(fid, true, Some(&mut int_frontier_edges));
                if pass == 2 && !ok {
                    failed_frontiers.push(fid);
                }
            }
        }

        self.cleanup_mesh();

        for fid in failed_frontiers {
            if !self.mesh_data.elements_connected_to(fid).is_empty() {
                continue;
            }
            self.mesh_left_polygon_of(fid, true, Some(&mut int_frontier_edges));
        }
    }

    fn fill_bnd_box(&self, boxes: &mut Vec<BndB2d>, v1: &MeshVertex, v2: &MeshVertex) {
        let mut b = BndB2d::new();
        update_bnd_box(v1.coord(), v2.coord(), &mut b);
        boxes.push(b);
    }

    fn mesh_left_polygon_of(
        &mut self,
        start_edge_id: usize,
        is_forward: bool,
        skipped: Option<&mut BTreeSet<usize>>,
    ) -> bool {
        if let Some(ref sk) = skipped {
            if sk.contains(&start_edge_id) {
                return true;
            }
        }
        let ref_edge = *self.mesh_data.get_link(start_edge_id);
        let mut polygon: Vec<i32> = Vec::new();
        let (mut start_node, mut pivot_node) = if is_forward {
            polygon.push(start_edge_id as i32);
            (ref_edge.first_node(), ref_edge.last_node())
        } else {
            polygon.push(-(start_edge_id as i32));
            (ref_edge.last_node(), ref_edge.first_node())
        };

        let start_v = *self.mesh_data.get_node(start_node);
        let mut pivot_v = *self.mesh_data.get_node(pivot_node);
        let mut ref_link_dir = Vec2d::from_xy(pivot_v.coord().subtracted(*start_v.coord()));
        if ref_link_dir.square_magnitude() < prec2() {
            return true;
        }

        let mut boxes = Vec::new();
        self.fill_bnd_box(&mut boxes, &start_v, &pivot_v);

        let mut dead_links = BTreeSet::new();
        let mut leprous_links = BTreeSet::new();
        leprous_links.insert(start_edge_id);

        let mut is_skip_leprous = true;
        let first_node = start_node;
        while pivot_node != first_node {
            let found = self.find_next_polygon_link(
                first_node,
                pivot_node,
                &pivot_v,
                &ref_link_dir,
                &boxes,
                &polygon,
                skipped.as_deref(),
                is_skip_leprous,
                &mut leprous_links,
                &mut dead_links,
            );
            if let Some((next_link_id, next_pivot, next_dir, next_box)) = found {
                start_node = pivot_node;
                ref_link_dir = next_dir;
                pivot_node = next_pivot;
                pivot_v = *self.mesh_data.get_node(next_pivot);
                boxes.push(next_box);
                polygon.push(next_link_id);
                is_skip_leprous = true;
            } else {
                if polygon.len() == 1 {
                    return false;
                }
                let dead_id = polygon.pop().unwrap().unsigned_abs() as usize;
                dead_links.insert(dead_id);
                leprous_links.remove(&dead_id);
                boxes.pop();

                let prev_info = *polygon.last().unwrap();
                let prev_link = self.mesh_data.get_link(prev_info.unsigned_abs() as usize);
                if prev_info > 0 {
                    start_node = prev_link.first_node();
                    pivot_node = prev_link.last_node();
                } else {
                    start_node = prev_link.last_node();
                    pivot_node = prev_link.first_node();
                }
                pivot_v = *self.mesh_data.get_node(pivot_node);
                ref_link_dir = Vec2d::from_xy(
                    pivot_v.coord().subtracted(*self.mesh_data.get_node(start_node).coord()),
                );
                is_skip_leprous = false;
            }
        }

        if polygon.len() < 3 {
            return false;
        }
        self.cleanup_polygon(&polygon, &boxes);
        self.mesh_polygon(&mut polygon, &mut boxes, skipped);
        let _ = start_node;
        true
    }

    #[allow(clippy::too_many_arguments)]
    fn find_next_polygon_link(
        &self,
        first_node: usize,
        pivot_node: usize,
        pivot_vertex: &MeshVertex,
        ref_link_dir: &Vec2d,
        boxes: &[BndB2d],
        polygon: &[i32],
        skipped: Option<&BTreeSet<usize>>,
        is_skip_leprous: bool,
        leprous_links: &mut BTreeSet<usize>,
        dead_links: &mut BTreeSet<usize>,
    ) -> Option<(i32, usize, Vec2d, BndB2d)> {
        let mut max_angle = -f64::MAX;
        let mut result: Option<(i32, usize, Vec2d, BndB2d)> = None;
        let p2 = prec2();

        for &n_link_id in self.mesh_data.links_connected_to(pivot_node) {
            if dead_links.contains(&n_link_id)
                || skipped.is_some_and(|s| s.contains(&n_link_id))
            {
                continue;
            }
            let is_leprous = leprous_links.contains(&n_link_id);
            if is_skip_leprous && is_leprous {
                continue;
            }
            let n_link = self.mesh_data.get_link(n_link_id);
            if n_link.movability() == DegreeOfFreedom::Free
                && self.mesh_data.elements_connected_to(n_link_id).is_empty()
            {
                dead_links.insert(n_link_id);
                continue;
            }
            let other_node = if n_link.first_node() == pivot_node {
                n_link.last_node()
            } else {
                n_link.first_node()
            };
            let cur_dir = Vec2d::from_xy(
                self.mesh_data.get_node(other_node).coord().subtracted(*pivot_vertex.coord()),
            );
            if cur_dir.square_magnitude() < p2 {
                dead_links.insert(n_link_id);
                continue;
            }
            if !is_leprous {
                leprous_links.insert(n_link_id);
            }
            let Ok(mut angle) = ref_link_dir.angle(&cur_dir) else {
                continue;
            };
            let is_frontier = n_link.movability() == DegreeOfFreedom::Frontier;
            let mut check_point_on_edge = true;
            if is_frontier && (angle.abs() - PI).abs() < precision::angular() {
                check_point_on_edge = false;
                angle = angle.abs();
            }
            if angle <= max_angle {
                continue;
            }
            let check_end_points = other_node != first_node;
            if let Some(b) = self.check_intersection(
                n_link,
                polygon,
                boxes,
                check_end_points,
                check_point_on_edge,
                true,
            ) {
                max_angle = angle;
                let signed = if n_link.first_node() == pivot_node {
                    n_link_id as i32
                } else {
                    -(n_link_id as i32)
                };
                result = Some((signed, other_node, cur_dir, b));
            }
        }
        result
    }

    fn check_intersection(
        &self,
        link: &MeshEdge,
        polygon: &[i32],
        poly_boxes: &[BndB2d],
        consider_end_point_touch: bool,
        consider_point_on_edge: bool,
        skip_last_edge: bool,
    ) -> Option<BndB2d> {
        let mut link_box = BndB2d::new();
        update_bnd_box(
            self.mesh_data.get_node(link.first_node()).coord(),
            self.mesh_data.get_node(link.last_node()).coord(),
            &mut link_box,
        );
        let poly_len = if skip_last_edge && !polygon.is_empty() {
            polygon.len() - 1
        } else {
            polygon.len()
        };
        let is_frontier = link.movability() == DegreeOfFreedom::Frontier;
        for i in 0..poly_len {
            if !link_box.is_out(&poly_boxes[i]) {
                let poly_link = self.mesh_data.get_link(polygon[i].unsigned_abs() as usize);
                if poly_link.movability() == DegreeOfFreedom::Frontier && is_frontier {
                    continue;
                }
                let (flag, _) = self.int_seg_seg(
                    link,
                    poly_link,
                    consider_end_point_touch,
                    consider_point_on_edge,
                );
                if flag != IntFlag::NoIntersection {
                    return None;
                }
            }
        }
        Some(link_box)
    }

    fn cleanup_polygon(&mut self, polygon: &[i32], poly_boxes: &[BndB2d]) {
        if polygon.len() < 3 {
            return;
        }
        let mut loop_edges = BTreeMap::new();
        let mut ignored_edges = BTreeSet::new();
        let mut poly_verts_set = BTreeSet::new();
        let mut poly_verts = Vec::new();

        for (idx, &edge_info) in polygon.iter().enumerate() {
            let eid = edge_info.unsigned_abs() as usize;
            ignored_edges.insert(eid);
            let is_forward = edge_info > 0;
            let pair = *self.mesh_data.elements_connected_to(eid);
            for elem_it in 1..=pair.extent() {
                let elem_id = pair.index(elem_it);
                if elem_id < 0 {
                    continue;
                }
                let elem = self.mesh_data.get_element(elem_id as usize);
                let mut found = false;
                for i in 0..3 {
                    if elem.edges[i] == eid && elem.orientations[i] == is_forward {
                        found = true;
                        break;
                    }
                }
                if found {
                    self.delete_triangle(elem_id as usize, &mut loop_edges);
                    break;
                }
            }
            // Note: OCCT `aPolyIt` is 1-based, so `(aPolyIt % 2) != 0` corresponds to `(idx % 2) == 0`.
            if idx % 2 == 0 {
                let pe = self.mesh_data.get_link(eid);
                let (n0, n1) = (pe.first_node(), pe.last_node());
                poly_verts_set.insert(n0);
                poly_verts_set.insert(n1);
                if edge_info > 0 {
                    poly_verts.push(n0);
                    poly_verts.push(n1);
                } else {
                    poly_verts.push(n1);
                    poly_verts.push(n0);
                }
            }
        }
        if !poly_verts.is_empty() && poly_verts[0] != *poly_verts.last().unwrap() {
            poly_verts.push(poly_verts[0]);
        }
        let mut survived_links = ignored_edges.clone();
        for i in 0..poly_verts.len().saturating_sub(1) {
            let mut frames: Vec<Frame> = Vec::new();
            let mut stack_data: Vec<usize> = Vec::new();
            let mut current = Some(poly_verts[i]);
            while let Some(victim) = current {
                let prev_len = stack_data.len();
                self.kill_triangles_around_vertex(
                    victim,
                    &poly_verts,
                    &poly_verts_set,
                    polygon,
                    poly_boxes,
                    &mut survived_links,
                    &mut loop_edges,
                    &mut stack_data,
                );
                let new_len = stack_data.len();
                if new_len > prev_len {
                    frames.push(Frame { current: prev_len, end: new_len });
                }
                current = if let Some(top) = frames.last_mut() {
                    let elem = stack_data[top.current];
                    top.current += 1;
                    if top.current == top.end {
                        frames.pop();
                    }
                    Some(elem)
                } else {
                    None
                };
            }
        }
        for &lid in loop_edges.keys() {
            if ignored_edges.contains(&lid) {
                continue;
            }
            if self.mesh_data.elements_connected_to(lid).is_empty() {
                self.mesh_data.remove_link(lid, false);
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn kill_triangles_around_vertex(
        &mut self,
        zombie_node_id: usize,
        poly_verts: &[usize],
        poly_verts_set: &BTreeSet<usize>,
        polygon: &[i32],
        poly_boxes: &[BndB2d],
        survived_links: &mut BTreeSet<usize>,
        loop_edges: &mut BTreeMap<usize, bool>,
        victim_nodes: &mut Vec<usize>,
    ) {
        let neighbors: Vec<usize> = self.mesh_data.links_connected_to(zombie_node_id).to_vec();
        for n_link_id in neighbors {
            if survived_links.contains(&n_link_id) {
                continue;
            }
            let n_link = *self.mesh_data.get_link(n_link_id);
            if n_link.movability() == DegreeOfFreedom::Frontier {
                if self
                    .check_intersection(&n_link, polygon, poly_boxes, false, true, false)
                    .is_some()
                {
                    survived_links.insert(n_link_id);
                    continue;
                }
            } else {
                let other_node = if n_link.first_node() == zombie_node_id {
                    n_link.last_node()
                } else {
                    n_link.first_node()
                };
                if !poly_verts_set.contains(&other_node) {
                    if self.is_vertex_inside_polygon(other_node, poly_verts) {
                        victim_nodes.push(other_node);
                    } else {
                        self.kill_triangles_on_intersecting_links(
                            n_link_id,
                            &n_link,
                            other_node,
                            polygon,
                            poly_boxes,
                            survived_links,
                            loop_edges,
                        );
                        continue;
                    }
                }
            }
            survived_links.insert(n_link_id);
            self.kill_link_triangles(n_link_id, loop_edges);
        }
    }

    fn is_vertex_inside_polygon(&self, vertex_id: usize, poly_verts: &[usize]) -> bool {
        if poly_verts.len() < 3 {
            return false;
        }
        let center = *self.mesh_data.get_node(vertex_id).coord();
        let mut prev_dir = Vec2d::from_xy(
            self.mesh_data.get_node(poly_verts[0]).coord().subtracted(center),
        );
        let p2 = prec2();
        if prev_dir.square_magnitude() < p2 {
            return true;
        }
        let mut total_ang = 0.0;
        for &pv in &poly_verts[1..] {
            let cur_dir = Vec2d::from_xy(self.mesh_data.get_node(pv).coord().subtracted(center));
            if cur_dir.square_magnitude() < p2 {
                return true;
            }
            if let Ok(a) = cur_dir.angle(&prev_dir) {
                total_ang += a;
            }
            prev_dir = cur_dir;
        }
        (total_ang.abs() - ANGLE_2PI).abs() <= precision::angular()
    }

    #[allow(clippy::too_many_arguments)]
    fn kill_triangles_on_intersecting_links(
        &mut self,
        link_id: usize,
        link: &MeshEdge,
        end_point: usize,
        polygon: &[i32],
        poly_boxes: &[BndB2d],
        survived_links: &mut BTreeSet<usize>,
        loop_edges: &mut BTreeMap<usize, bool>,
    ) {
        if survived_links.contains(&link_id) {
            return;
        }
        let not_intersect = self
            .check_intersection(link, polygon, poly_boxes, false, false, false)
            .is_some();
        survived_links.insert(link_id);
        if not_intersect {
            return;
        }
        self.kill_link_triangles(link_id, loop_edges);
        let neighbors: Vec<usize> = self.mesh_data.links_connected_to(end_point).to_vec();
        for n_id in neighbors {
            let n_link = *self.mesh_data.get_link(n_id);
            let other = if n_link.first_node() == end_point {
                n_link.last_node()
            } else {
                n_link.first_node()
            };
            self.kill_triangles_on_intersecting_links(
                n_id,
                &n_link,
                other,
                polygon,
                poly_boxes,
                survived_links,
                loop_edges,
            );
        }
    }

    fn kill_link_triangles(&mut self, link_id: usize, loop_edges: &mut BTreeMap<usize, bool>) {
        let nb = self.mesh_data.elements_connected_to(link_id).extent();
        for _ in 0..nb {
            let eid = self.mesh_data.elements_connected_to(link_id).first_index();
            if eid < 0 {
                continue;
            }
            self.delete_triangle(eid as usize, loop_edges);
        }
    }

    fn get_oriented_nodes(edge: &MeshEdge, is_forward: bool) -> [usize; 2] {
        if is_forward {
            [edge.first_node(), edge.last_node()]
        } else {
            [edge.last_node(), edge.first_node()]
        }
    }

    fn process_loop(&mut self, link_from: usize, link_to: usize, polygon: &[i32], poly_boxes: &[BndB2d]) {
        if link_to <= link_from + 1 {
            return;
        }
        let nb = link_to - link_from - 1;
        if nb < 3 {
            return;
        }
        let mut sub_poly = polygon[link_from + 1..link_to].to_vec();
        let mut sub_boxes = poly_boxes[link_from + 1..link_to].to_vec();
        self.mesh_polygon(&mut sub_poly, &mut sub_boxes, None);
    }

    fn create_and_replace_polygon_link(
        &mut self,
        nodes: [usize; 2],
        pnts: [Pnt2d; 2],
        root_idx: usize,
        flag: ReplaceFlag,
        polygon: &mut Vec<i32>,
        poly_boxes: &mut Vec<BndB2d>,
    ) -> i32 {
        let new_eid = self
            .mesh_data
            .add_link(MeshEdge::new(nodes[0], nodes[1], DegreeOfFreedom::Free));
        let mut new_box = BndB2d::new();
        update_bnd_box(&pnts[0].xy(), &pnts[1].xy(), &mut new_box);
        match flag {
            ReplaceFlag::Replace => {
                polygon[root_idx] = new_eid;
                poly_boxes[root_idx] = new_box;
            }
            ReplaceFlag::InsertAfter => {
                polygon.insert(root_idx + 1, new_eid);
                poly_boxes.insert(root_idx + 1, new_box);
            }
        }
        new_eid
    }

    fn mesh_polygon(
        &mut self,
        polygon: &mut Vec<i32>,
        poly_boxes: &mut Vec<BndB2d>,
        mut skipped: Option<&mut BTreeSet<usize>>,
    ) {
        if self.mesh_elementary_polygon(polygon) {
            return;
        }

        let mut poly_len = polygon.len();
        let poly_area = self.poly_area(polygon, 0, poly_len).abs();
        let small_loop_area = 0.001 * poly_area;
        let p = prec();

        let mut poly_it = 0usize;
        while poly_it + 1 < poly_len {
            let cur_info = polygon[poly_it];
            let cur_eid = cur_info.unsigned_abs() as usize;
            let mut cur_edge = *self.mesh_data.get_link(cur_eid);
            if cur_edge.movability() != DegreeOfFreedom::Frontier {
                poly_it += 1;
                continue;
            }
            let mut cur_nodes = Self::get_oriented_nodes(&cur_edge, cur_info > 0);
            let mut cur_pnts = [
                Pnt2d::from_xy(*self.mesh_data.get_node(cur_nodes[0]).coord()),
                Pnt2d::from_xy(*self.mesh_data.get_node(cur_nodes[1]).coord()),
            ];

            let mut revisit = false;
            let mut next_it = poly_it + 1;
            while next_it < poly_len {
                let next_info = polygon[next_it];
                let next_eid = next_info.unsigned_abs() as usize;
                let next_edge = *self.mesh_data.get_link(next_eid);
                if next_edge.movability() != DegreeOfFreedom::Frontier {
                    next_it += 1;
                    continue;
                }
                let mut next_nodes = Self::get_oriented_nodes(&next_edge, next_info > 0);
                let mut next_pnts = [
                    Pnt2d::from_xy(*self.mesh_data.get_node(next_nodes[0]).coord()),
                    Pnt2d::from_xy(*self.mesh_data.get_node(next_nodes[1]).coord()),
                ];

                let (int_flag, int_pnt) = self.int_seg_seg(&cur_edge, &next_edge, false, true);
                if int_flag == IntFlag::NoIntersection {
                    next_it += 1;
                    continue;
                }

                let mut is_remove_from_first = false;
                let mut is_add_replacing_edge = true;
                let mut idx_to_remove_to = next_it;

                match int_flag {
                    IntFlag::Cross => {
                        let mut loop_area = self.poly_area(polygon, poly_it + 1, next_it + 1);
                        let v1 = Vec2d::from_points(&int_pnt, &cur_pnts[1]);
                        let v2 = Vec2d::from_points(&int_pnt, &next_pnts[0]);
                        loop_area += v1.crossed(&v2) / 2.0;
                        if loop_area.abs() > small_loop_area {
                            next_nodes[1] = cur_nodes[0];
                            next_pnts[1] = cur_pnts[0];
                            self.create_and_replace_polygon_link(
                                next_nodes,
                                next_pnts,
                                next_it,
                                ReplaceFlag::Replace,
                                polygon,
                                poly_boxes,
                            );
                            self.process_loop(poly_it, next_it, polygon, poly_boxes);
                            return;
                        }
                        let d1 = int_pnt.square_distance(&next_pnts[0]);
                        let d2 = int_pnt.square_distance(&next_pnts[1]);
                        let close_to_start = d1 < d2;
                        let end_idx = if close_to_start { 0 } else { 1 };
                        cur_nodes[1] = next_nodes[end_idx];
                        cur_pnts[1] = next_pnts[end_idx];
                        if close_to_start {
                            idx_to_remove_to -= 1;
                        }
                        if let Some(ref mut sk) = skipped {
                            for &item in &polygon[poly_it..=idx_to_remove_to] {
                                sk.insert(item.unsigned_abs() as usize);
                            }
                        }
                    }
                    IntFlag::PointOnSegment => {
                        let mut is_first_chopping = false;
                        let mut check_pt = 0usize;
                        for (ci, &rp) in cur_pnts.iter().enumerate() {
                            let v1 = Vec2d::from_points(&rp, &next_pnts[0]);
                            let v2 = Vec2d::from_points(&rp, &next_pnts[1]);
                            if v1.crossed(&v2).abs() < p {
                                is_first_chopping = true;
                                check_pt = ci;
                                break;
                            }
                        }
                        if is_first_chopping {
                            is_add_replacing_edge = false;
                            is_remove_from_first = check_pt == 0;
                            let sn = [next_nodes[0], cur_nodes[check_pt], next_nodes[1]];
                            let sp = [next_pnts[0], cur_pnts[check_pt], next_pnts[1]];
                            self.create_and_replace_polygon_link(
                                [sn[0], sn[1]],
                                [sp[0], sp[1]],
                                next_it,
                                ReplaceFlag::Replace,
                                polygon,
                                poly_boxes,
                            );
                            self.create_and_replace_polygon_link(
                                [sn[1], sn[2]],
                                [sp[1], sp[2]],
                                next_it,
                                ReplaceFlag::InsertAfter,
                                polygon,
                                poly_boxes,
                            );
                            self.process_loop(poly_it + check_pt, idx_to_remove_to, polygon, poly_boxes);
                        } else {
                            self.create_and_replace_polygon_link(
                                [next_nodes[1], cur_nodes[1]],
                                [next_pnts[1], cur_pnts[1]],
                                poly_it,
                                ReplaceFlag::InsertAfter,
                                polygon,
                                poly_boxes,
                            );
                            cur_nodes[1] = next_nodes[1];
                            cur_pnts[1] = next_pnts[1];
                            idx_to_remove_to += 1;
                            self.process_loop(poly_it + 1, idx_to_remove_to, polygon, poly_boxes);
                        }
                    }
                    IntFlag::Glued => {
                        if cur_nodes[1] == next_nodes[0] {
                            cur_nodes[1] = next_nodes[1];
                            cur_pnts[1] = next_pnts[1];
                        }
                    }
                    IntFlag::Same => {
                        self.process_loop(poly_it, next_it, polygon, poly_boxes);
                        is_remove_from_first = true;
                        is_add_replacing_edge = false;
                    }
                    _ => {
                        next_it += 1;
                        continue;
                    }
                }

                if is_add_replacing_edge {
                    let new_eid = self.create_and_replace_polygon_link(
                        cur_nodes,
                        cur_pnts,
                        poly_it,
                        ReplaceFlag::Replace,
                        polygon,
                        poly_boxes,
                    );
                    // The following links must be checked against the replacing link, as OCCT does
                    // (`aCurEdge = &GetEdge(aCurEdgeId)`). Testing them against the old link finds the
                    // same touch again and again: a polygon pinched to a cusp then never shrinks.
                    cur_edge = *self.mesh_data.get_link(new_eid.unsigned_abs() as usize);
                }

                let rem_from = if is_remove_from_first { poly_it } else { poly_it + 1 };
                if rem_from <= idx_to_remove_to && idx_to_remove_to < polygon.len() {
                    polygon.drain(rem_from..=idx_to_remove_to);
                    poly_boxes.drain(rem_from..=idx_to_remove_to);
                }
                poly_len = polygon.len();
                if is_remove_from_first {
                    revisit = true;
                    break;
                }
                next_it = poly_it + 1;
            }
            // OCCT steps back (`--aPolyIt; break;`) after removing the current link, so the link that
            // took its place is checked at the same index.
            if !revisit {
                poly_it += 1;
            }
        }

        let mut stack: Vec<(Vec<i32>, Vec<BndB2d>)> = Vec::new();
        let mut cur_poly = std::mem::take(polygon);
        let mut cur_boxes = std::mem::take(poly_boxes);
        loop {
            let mut cut_poly = Vec::new();
            let mut cut_boxes = Vec::new();
            self.decompose_simple_polygon(&mut cur_poly, &mut cur_boxes, &mut cut_poly, &mut cut_boxes);
            if !cut_poly.is_empty() {
                stack.push((cut_poly, cut_boxes));
            }
            if cur_poly.is_empty() {
                if let Some((p_next, b_next)) = stack.pop() {
                    cur_poly = p_next;
                    cur_boxes = b_next;
                } else {
                    break;
                }
            }
        }
    }

    fn mesh_elementary_polygon(&mut self, polygon: &[i32]) -> bool {
        if polygon.len() < 3 {
            return true;
        }
        if polygon.len() > 3 {
            return false;
        }
        let mut edges = [0usize; 3];
        let mut ori = [false; 3];
        for i in 0..3 {
            let info = polygon[i];
            edges[i] = info.unsigned_abs() as usize;
            ori[i] = info > 0;
        }
        let e1 = self.mesh_data.get_link(edges[0]);
        let e2 = self.mesh_data.get_link(edges[1]);
        let mut nodes = [e1.first_node(), e1.last_node(), e2.first_node()];
        if nodes[2] == nodes[0] || nodes[2] == nodes[1] {
            nodes[2] = e2.last_node();
        }
        self.add_triangle(edges, ori, nodes);
        true
    }

    fn decompose_simple_polygon(
        &mut self,
        polygon: &mut Vec<i32>,
        poly_boxes: &mut Vec<BndB2d>,
        poly_cut: &mut Vec<i32>,
        boxes_cut: &mut Vec<BndB2d>,
    ) {
        if self.mesh_elementary_polygon(polygon) {
            polygon.clear();
            poly_boxes.clear();
            return;
        }

        let first_info = polygon[0];
        let first_edge = *self.mesh_data.get_link(first_info.unsigned_abs() as usize);
        let [n0, n1] = Self::get_oriented_nodes(&first_edge, first_info > 0);
        let mut nodes = [n0, n1, 0usize];
        let ref_v0 = Pnt2d::from_xy(*self.mesh_data.get_node(n0).coord());
        let ref_v1 = Pnt2d::from_xy(*self.mesh_data.get_node(n1).coord());
        let mut ref_dir = Vec2d::from_points(&ref_v0, &ref_v1);
        let ref_len = ref_dir.magnitude();
        if ref_len < prec() {
            polygon.clear();
            poly_boxes.clear();
            return;
        }
        ref_dir.divide(ref_len);

        let mut used_link_idx: Option<usize> = None;
        let mut opt_angle = 0.0;
        let mut min_dist = f64::MAX;
        let mut ref_v2 = Pnt2d::new(0.0, 0.0);
        let poly_len = polygon.len();

        for link_it in 2..poly_len {
            let info = polygon[link_it];
            let next_edge = self.mesh_data.get_link(info.unsigned_abs() as usize);
            let pivot_node = if info > 0 {
                next_edge.first_node()
            } else {
                next_edge.last_node()
            };
            if pivot_node == n1 {
                continue;
            }
            let pivot_v = Pnt2d::from_xy(*self.mesh_data.get_node(pivot_node).coord());
            let dist_dir = Vec2d::from_points(&ref_v1, &pivot_v);
            let dist = ref_dir.crossed(&dist_dir);
            let Ok(ang_raw) = ref_dir.angle(&dist_dir) else {
                continue;
            };
            let angle = ang_raw.abs();
            let abs_dist = dist.abs();
            if abs_dist < prec() || dist < 0.0 {
                continue;
            }
            if abs_dist >= min_dist && (angle <= opt_angle || angle > ANG_DEV_90_DEG) {
                continue;
            }

            let mut is_intersect = false;
            for &(ref_n, ref_p) in &[(n0, ref_v0), (n1, ref_v1)] {
                let mut b = BndB2d::new();
                update_bnd_box(&ref_p.xy(), &pivot_v.xy(), &mut b);
                let check_link = MeshEdge::new(ref_n, pivot_node, DegreeOfFreedom::Free);
                for check_it in 1..poly_len {
                    if check_it == link_it {
                        continue;
                    }
                    if !b.is_out(&poly_boxes[check_it]) {
                        let poly_link = self.mesh_data.get_link(polygon[check_it].unsigned_abs() as usize);
                        if check_link.is_equal(poly_link) {
                            continue;
                        }
                        let (flag, _) = self.int_seg_seg(&check_link, poly_link, false, false);
                        if flag != IntFlag::NoIntersection {
                            is_intersect = true;
                            break;
                        }
                    }
                }
                if is_intersect {
                    break;
                }
            }
            if is_intersect {
                continue;
            }
            opt_angle = angle;
            min_dist = abs_dist;
            nodes[2] = pivot_node;
            ref_v2 = pivot_v;
            used_link_idx = Some(link_it);
        }

        let Some(used_idx) = used_link_idx else {
            polygon.clear();
            poly_boxes.clear();
            return;
        };

        let new_e0 = self
            .mesh_data
            .add_link(MeshEdge::new(nodes[1], nodes[2], DegreeOfFreedom::Free));
        let new_e1 = self
            .mesh_data
            .add_link(MeshEdge::new(nodes[2], nodes[0], DegreeOfFreedom::Free));
        let info = [first_info, new_e0, new_e1];
        let edges = [
            info[0].unsigned_abs() as usize,
            info[1].unsigned_abs() as usize,
            info[2].unsigned_abs() as usize,
        ];
        let ori = [info[0] > 0, info[1] > 0, info[2] > 0];
        self.add_triangle(edges, ori, nodes);

        // `used_idx` is 0-based (OCCT's `aUsedLinkId` is `used_idx + 1`).
        if used_idx == 2 {
            polygon.remove(0);
            poly_boxes.remove(0);
            polygon[0] = -info[2];
            let mut b = BndB2d::new();
            update_bnd_box(&ref_v0.xy(), &ref_v2.xy(), &mut b);
            poly_boxes[0] = b;
        } else {
            if used_idx + 1 < poly_len {
                *poly_cut = polygon.split_off(used_idx);
                poly_cut.insert(0, -info[2]);
                *boxes_cut = poly_boxes.split_off(used_idx);
                let mut b = BndB2d::new();
                update_bnd_box(&ref_v0.xy(), &ref_v2.xy(), &mut b);
                boxes_cut.insert(0, b);
            } else {
                polygon.pop();
                poly_boxes.pop();
            }
            polygon[0] = -info[1];
            let mut b = BndB2d::new();
            update_bnd_box(&ref_v1.xy(), &ref_v2.xy(), &mut b);
            poly_boxes[0] = b;
        }
    }

    fn calculate_dist(
        v_edges: &[XY; 3],
        points: &[XY; 3],
        vertex: &MeshVertex,
        distance: &mut [f64; 3],
        sq_mod: &mut [f64; 3],
        edge_on: &mut usize,
    ) -> f64 {
        let p2 = prec2();
        let mut min_dist = f64::MAX;
        for i in 0..3 {
            sq_mod[i] = v_edges[i].square_modulus();
            if sq_mod[i] <= p2 {
                return -1.0;
            }
            distance[i] = v_edges[i].crossed(vertex.coord().subtracted(points[i]));
            let mut d = distance[i] * distance[i];
            d /= sq_mod[i];
            if d < min_dist {
                *edge_on = i;
                min_dist = d;
            }
        }
        min_dist
    }

    pub fn contains(
        &self,
        triangle_id: usize,
        vertex: &MeshVertex,
        sq_tol: f64,
        edge_on: &mut usize,
    ) -> bool {
        *edge_on = 0;
        let elem = self.mesh_data.get_element(triangle_id);
        let p = self.mesh_data.element_nodes(elem);
        let pts = [
            *self.mesh_data.get_node(p[0]).coord(),
            *self.mesh_data.get_node(p[1]).coord(),
            *self.mesh_data.get_node(p[2]).coord(),
        ];
        let v_edges = [
            pts[1].subtracted(pts[0]),
            pts[2].subtracted(pts[1]),
            pts[0].subtracted(pts[2]),
        ];
        let mut distance = [0.0; 3];
        let mut sq_mod = [0.0; 3];
        let mut edge_on_id = 0usize;
        let sq_min_dist =
            Self::calculate_dist(&v_edges, &pts, vertex, &mut distance, &mut sq_mod, &mut edge_on_id);
        if sq_min_dist < 0.0 {
            return false;
        }
        let is_not_free =
            self.mesh_data.get_link(elem.edges[edge_on_id]).movability() != DegreeOfFreedom::Free;
        if sq_min_dist <= sq_tol {
            if is_not_free {
                return false;
            }
            *edge_on = elem.edges[edge_on_id];
        }
        distance[0] >= 0.0 && distance[1] >= 0.0 && distance[2] >= 0.0
    }

    fn int_seg_seg(
        &self,
        e1: &MeshEdge,
        e2: &MeshEdge,
        consider_end_point_touch: bool,
        consider_point_on_edge: bool,
    ) -> (IntFlag, Pnt2d) {
        int_seg_seg(
            self.mesh_data.get_node(e1.first_node()).coord(),
            self.mesh_data.get_node(e1.last_node()).coord(),
            self.mesh_data.get_node(e2.first_node()).coord(),
            self.mesh_data.get_node(e2.last_node()).coord(),
            consider_end_point_touch,
            consider_point_on_edge,
        )
    }

    /// `start_idx` inclusive, `end_idx` exclusive (0-based slice of `polygon`).
    fn poly_area(&self, polygon: &[i32], start_idx: usize, end_idx: usize) -> f64 {
        let mut area = 0.0;
        if start_idx + 1 >= end_idx || start_idx >= polygon.len() {
            return area;
        }
        let cur_info = polygon[start_idx];
        let cur_edge = self.mesh_data.get_link(cur_info.unsigned_abs() as usize);
        let nodes0 = Self::get_oriented_nodes(cur_edge, cur_info > 0);
        let ref_pnt = Pnt2d::from_xy(*self.mesh_data.get_node(nodes0[0]).coord());

        let stop = end_idx.min(polygon.len());
        for &info in &polygon[start_idx + 1..stop] {
            let e = self.mesh_data.get_link(info.unsigned_abs() as usize);
            let n = Self::get_oriented_nodes(e, info > 0);
            let v1 = Vec2d::from_points(&ref_pnt, &Pnt2d::from_xy(*self.mesh_data.get_node(n[0]).coord()));
            let v2 = Vec2d::from_points(&ref_pnt, &Pnt2d::from_xy(*self.mesh_data.get_node(n[1]).coord()));
            area += v1.crossed(&v2);
        }
        area / 2.0
    }
}
