// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_BaseMeshAlgo.cxx,
//  BRepMesh_DelaunayBaseMeshAlgo.cxx, BRepMesh_NodeInsertionMeshAlgo.hxx,
//  BRepMesh_DelaunayNodeInsertionMeshAlgo.hxx, BRepMesh_DelaunayDeflectionControlMeshAlgo.hxx,
//  BRepMesh_MeshAlgoFactory.cxx, BRepMesh_FaceDiscret.cxx.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_FaceDiscret` and the Watson Delaunay face meshing hierarchy.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use occt_geom::SurfaceType;
use occt_gp::{gp, precision, Pnt, Pnt2d, Vec2d, Vec3, XY};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{Orientation, ShapeEnum, State};
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Vertex;

use crate::classifier::Classifier;
use crate::cslib::norm_estim;
use crate::data::{
    EdgeData, FaceData, ModelData, Parameters, Triangulation, STATUS_FAILURE, STATUS_OPEN_WIRE, STATUS_REUSED,
    STATUS_SELF_INTERSECTING_WIRE,
};
use crate::delaun::Delaun;
use crate::ds::{DataStructureOfDelaun, MeshEdge, OrientedEdge};
use crate::geom_tool::{cells_count, square_deflection_of_segment};
use crate::mesh_tool::erase_free_links;
use crate::rim_cover::cover_rim;
use crate::range_splitter::{RangeSplitter, SplitterKind};
use crate::vertex_tool::{DegreeOfFreedom, MeshVertex};

struct FaceAlgoSpec {
    splitter: Option<SplitterKind>,
    deflection_control: bool,
}

fn algo_spec(surface_type: SurfaceType, params: &Parameters) -> FaceAlgoSpec {
    match surface_type {
        SurfaceType::Plane => {
            if params.enable_control_surface_deflection_all_surfaces {
                FaceAlgoSpec { splitter: Some(SplitterKind::Default), deflection_control: true }
            } else if params.internal_vertices_mode {
                FaceAlgoSpec { splitter: Some(SplitterKind::Default), deflection_control: false }
            } else {
                FaceAlgoSpec { splitter: None, deflection_control: false }
            }
        }
        SurfaceType::Sphere => FaceAlgoSpec {
            splitter: Some(SplitterKind::Sphere),
            deflection_control: params.enable_control_surface_deflection_all_surfaces,
        },
        SurfaceType::Cylinder => {
            if params.enable_control_surface_deflection_all_surfaces {
                FaceAlgoSpec { splitter: Some(SplitterKind::Cylinder), deflection_control: true }
            } else if params.internal_vertices_mode {
                FaceAlgoSpec { splitter: Some(SplitterKind::Cylinder), deflection_control: false }
            } else {
                FaceAlgoSpec { splitter: None, deflection_control: false }
            }
        }
        SurfaceType::Cone => FaceAlgoSpec {
            splitter: Some(SplitterKind::Cone),
            deflection_control: params.enable_control_surface_deflection_all_surfaces,
        },
        SurfaceType::Torus => FaceAlgoSpec {
            splitter: Some(SplitterKind::Torus),
            deflection_control: params.enable_control_surface_deflection_all_surfaces,
        },
        SurfaceType::SurfaceOfRevolution => FaceAlgoSpec {
            splitter: Some(SplitterKind::BoundaryParams),
            deflection_control: true,
        },
        SurfaceType::SurfaceOfExtrusion => FaceAlgoSpec {
            splitter: Some(SplitterKind::Extrusion),
            deflection_control: true,
        },
        SurfaceType::BezierSurface | SurfaceType::BSplineSurface => FaceAlgoSpec {
            splitter: Some(SplitterKind::Nurbs),
            deflection_control: true,
        },
        _ => FaceAlgoSpec {
            splitter: Some(SplitterKind::Undefined),
            deflection_control: true,
        },
    }
}

struct FaceMesher {
    ds: DataStructureOfDelaun,
    nodes_map: Vec<Pnt>,
    used_nodes: BTreeMap<usize, usize>,
    splitter: Option<RangeSplitter>,
    classifier: Option<Classifier>,
    /// Node indices found for the points of the face's pcurves. The edges are shared with the neighbouring faces, so
    /// `discretize_faces` stores these once every face is done.
    pcurve_nodes: Vec<PCurveNodes>,
}

/// The node indices of one pcurve, from its first point on.
struct PCurveNodes {
    edge_idx: usize,
    pcurve_idx: usize,
    nodes: Vec<usize>,
}

impl FaceMesher {
    fn new(splitter: Option<RangeSplitter>) -> Self {
        let has_cls = splitter.is_some();
        FaceMesher {
            ds: DataStructureOfDelaun::new(64),
            nodes_map: Vec::with_capacity(256),
            used_nodes: BTreeMap::new(),
            splitter,
            classifier: if has_cls { Some(Classifier::new()) } else { None },
            pcurve_nodes: Vec::new(),
        }
    }

    fn scale_to_basis(&self, p: &Pnt2d) -> Pnt2d {
        match &self.splitter {
            Some(sp) => sp.scale(p, true),
            None => *p,
        }
    }

    fn scale_from_basis(&self, p: &XY) -> Pnt2d {
        match &self.splitter {
            Some(sp) => sp.scale(&Pnt2d::from_xy(*p), false),
            None => Pnt2d::from_xy(*p),
        }
    }

    fn register_node(
        &mut self,
        p3d: Pnt,
        p2d: Pnt2d,
        movability: DegreeOfFreedom,
        force_add: bool,
    ) -> usize {
        let scaled = self.scale_to_basis(&p2d);
        let v = MeshVertex::new(scaled.xy(), self.nodes_map.len() as i32, movability);
        let node_idx = self.ds.add_node(v, force_add);
        if node_idx > self.nodes_map.len() {
            self.nodes_map.push(p3d);
            if movability != DegreeOfFreedom::Free {
                self.used_nodes.insert(node_idx, node_idx);
            }
        }
        node_idx
    }

    fn add_link_to_mesh(&mut self, n1: usize, n2: usize, ori: Orientation) -> usize {
        let link_idx = if ori == Orientation::Reversed {
            self.ds.add_link(MeshEdge::new(n2, n1, DegreeOfFreedom::Frontier))
        } else if ori == Orientation::Internal {
            self.ds.add_link(MeshEdge::new(n1, n2, DegreeOfFreedom::Fixed))
        } else {
            self.ds.add_link(MeshEdge::new(n1, n2, DegreeOfFreedom::Frontier))
        };
        link_idx.unsigned_abs() as usize
    }

    fn fix_seam_edge_orientation(
        edges: &[EdgeData],
        edge_idx: usize,
        face_idx: usize,
        pc_idx: usize,
    ) -> Orientation {
        let de = &edges[edge_idx];
        let ref_pc = &de.pcurves[pc_idx];
        if !ref_pc.is_empty() {
            let p1_1 = ref_pc.points[0];
            let p2_1 = *ref_pc.points.last().unwrap();
            let sq_conf = precision::square_confusion();
            for (i, pc) in de.pcurves.iter().enumerate() {
                if pc.face_idx == face_idx && i != pc_idx && !pc.is_empty() {
                    let p1_2 = pc.points[0];
                    let p2_2 = *pc.points.last().unwrap();
                    let d1 = p1_1.square_distance(&p1_2).min(p1_1.square_distance(&p2_2));
                    let d2 = p2_1.square_distance(&p1_2).min(p2_1.square_distance(&p2_2));
                    if d1 < sq_conf && d2 < sq_conf {
                        return Orientation::Internal;
                    }
                }
            }
        }
        ref_pc.orientation
    }

    fn init_data_structure(
        &mut self,
        face: &mut FaceData,
        edges: &[EdgeData],
        face_idx: usize,
        params: &Parameters,
    ) -> bool {
        // NodeInsertionMeshAlgo::initDataStructure
        if let Some(mut splitter) = self.splitter.take() {
            let nb_wires = face.wires.len();
            let mut wires_pts: Vec<Option<Vec<Pnt2d>>> = vec![None; nb_wires];
            for (wi, wire_slot) in wires_pts.iter_mut().enumerate().take(nb_wires) {
                let w = &face.wires[wi];
                let is_internal_wire =
                    !w.edges.is_empty() && w.edges.iter().all(|&(_, ori)| ori == Orientation::Internal);
                if w.is_set(STATUS_SELF_INTERSECTING_WIRE)
                    || (w.is_set(STATUS_OPEN_WIRE) && wi != 0)
                    || is_internal_wire
                {
                    continue;
                }
                let mut pts = Vec::new();
                for &(ei, ori) in &w.edges {
                    let de = &edges[ei];
                    let Some(pi) = de.find_pcurve_index(face_idx, ori) else {
                        continue;
                    };
                    let pc = &de.pcurves[pi];
                    let n = pc.len();
                    if n == 0 {
                        continue;
                    }
                    if pc.is_forward() {
                        for k in 0..(n - 1) {
                            let pt = pc.points[k];
                            pts.push(pt);
                            splitter.add_point(&pt);
                        }
                    } else {
                        for k in (1..n).rev() {
                            let pt = pc.points[k];
                            pts.push(pt);
                            splitter.add_point(&pt);
                        }
                    }
                }
                *wire_slot = Some(pts);
            }

            splitter.adjust_range();
            if !splitter.is_valid {
                face.set_status(STATUS_FAILURE);
                return false;
            }
            let delta = splitter.delta;
            let tol_uv = splitter.tolerance;
            self.ds.data_mut().set_cell_size_xy(
                14.0 * tol_uv.0 / delta.0,
                14.0 * tol_uv.1 / delta.1,
            );
            self.ds.data_mut().set_tolerance_xy(tol_uv.0 / delta.0, tol_uv.1 / delta.1);

            if let Some(ref mut cls) = self.classifier {
                for wpts in wires_pts.into_iter().flatten() {
                    if !wpts.is_empty() {
                        cls.register_wire(&wpts, tol_uv, splitter.range_u, splitter.range_v);
                    }
                }
            }
            self.splitter = Some(splitter);

            if params.internal_vertices_mode {
                let topo_face = face.face.clone();
                for ex in Explorer::new(topo_face.as_shape(), ShapeEnum::Vertex, ShapeEnum::Edge) {
                    let v = Vertex::from_shape_unchecked(ex.clone());
                    if v.orientation() != Orientation::Internal {
                        continue;
                    }
                    if let Ok(uv) = bt::parameters(&v, &topo_face) {
                        let inside = self
                            .classifier
                            .as_ref()
                            .is_some_and(|c| c.perform(&uv) == State::In);
                        if inside {
                            self.register_node(bt::pnt(&v), uv, DegreeOfFreedom::Fixed, false);
                        }
                    }
                }
            }
        }

        // BaseMeshAlgo::initDataStructure
        let nb_wires = face.wires.len();
        for wi in 0..nb_wires {
            if face.wires[wi].is_set(STATUS_SELF_INTERSECTING_WIRE) {
                continue;
            }
            let wire_edges = face.wires[wi].edges.clone();
            for (ei, ori) in wire_edges {
                let Some(pc_idx) = edges[ei].find_pcurve_index(face_idx, ori) else {
                    continue;
                };
                let link_ori = Self::fix_seam_edge_orientation(edges, ei, face_idx, pc_idx);
                let curve_pts = edges[ei].curve.points.clone();
                let pc_pts = edges[ei].pcurves[pc_idx].points.clone();
                let mut prev_node = None;
                let mut nodes = Vec::with_capacity(pc_pts.len());
                for (&p3d, &p2d) in curve_pts.iter().zip(pc_pts.iter()) {
                    let node_idx =
                        self.register_node(p3d, p2d, DegreeOfFreedom::Frontier, false);
                    nodes.push(node_idx);
                    if let Some(prev) = prev_node {
                        if prev != node_idx {
                            let links_nb = self.ds.nb_links();
                            let link_idx = self.add_link_to_mesh(prev, node_idx, link_ori);
                            if wi != 0 && link_idx <= links_nb {
                                self.ds
                                    .get_link_mut(link_idx)
                                    .set_movability(DegreeOfFreedom::Fixed);
                            }
                        }
                    }
                    prev_node = Some(node_idx);
                }
                self.pcurve_nodes.push(PCurveNodes { edge_idx: ei, pcurve_idx: pc_idx, nodes });

                // Register other pcurves of this edge on the same face (seam edge)
                let other_pcs = edges[ei]
                    .pcurves_map
                    .get(&face_idx)
                    .cloned()
                    .unwrap_or_default();
                for opi in other_pcs {
                    if opi == pc_idx {
                        continue;
                    }
                    let op_pts = edges[ei].pcurves[opi].points.clone();
                    let mut nodes = Vec::with_capacity(op_pts.len());
                    for (&p3d, &p2d) in curve_pts.iter().zip(op_pts.iter()) {
                        nodes.push(self.register_node(p3d, p2d, DegreeOfFreedom::Frontier, false));
                    }
                    self.pcurve_nodes.push(PCurveNodes { edge_idx: ei, pcurve_idx: opi, nodes });
                }
            }
        }
        true
    }

    fn insert_nodes(&mut self, nodes: &[Pnt2d], mesher: &mut Delaun) -> bool {
        if nodes.is_empty() {
            return false;
        }
        let mut idxs = Vec::with_capacity(nodes.len());
        for p2d in nodes {
            let inside = self
                .classifier
                .as_ref()
                .is_some_and(|c| c.perform(p2d) == State::In);
            if inside {
                let p3d = self
                    .splitter
                    .as_ref()
                    .map(|sp| sp.point(p2d))
                    .unwrap_or_else(|| Pnt::new(0.0, 0.0, 0.0));
                let scaled = self.scale_to_basis(p2d);
                let v = MeshVertex::new(scaled.xy(), self.nodes_map.len() as i32, DegreeOfFreedom::Free);
                let node_idx = mesher.mesh_data.add_node(v, false);
                if node_idx > self.nodes_map.len() {
                    self.nodes_map.push(p3d);
                }
                idxs.push(node_idx);
            }
        }
        if idxs.is_empty() {
            return false;
        }
        mesher.add_vertices(&mut idxs);
        true
    }

    fn optimize_mesh(&mut self, face: &mut FaceData, mesher: &mut Delaun, params: &Parameters) {
        let sq_min_size = params.min_size * params.min_size;
        let face_defl = face.deflection;
        let sq_face_defl = face_defl * face_defl;
        let Some(surf_adapt) = face.surface.clone() else {
            return;
        };
        let geom_surf = surf_adapt.geom_surface().cloned();

        let mut couples_map: HashSet<OrientedEdge> = HashSet::new();
        let mut max_sq_defl = -1.0_f64;
        let mut all_degen = false;
        let mut inserted = true;
        let mut normal_cache: Vec<Option<(i32, Option<occt_gp::Dir>)>> = Vec::new();
        let mut cur_grid_cap: usize = 4096;
        const MAX_OPT_NODES: usize = 160_000;

        for _pass in 1..=11 {
            if !inserted || all_degen || self.nodes_map.len() >= MAX_OPT_NODES {
                break;
            }
            if self.nodes_map.len() > cur_grid_cap {
                let side = ((self.nodes_map.len() as f64).sqrt().ceil() as i32).clamp(32, 256);
                mesher.circles.regrid(side, side);
                cur_grid_cap = (side as usize) * (side as usize) * 4;
            }
            if normal_cache.len() <= mesher.mesh_data.nb_nodes() {
                normal_cache.resize(mesher.mesh_data.nb_nodes() + 1, None);
            }
            max_sq_defl = -1.0;
            all_degen = true;
            let mut control_nodes: Vec<Pnt2d> = Vec::new();
            let tris: Vec<usize> = mesher.mesh_data.elements_of_domain().iter().copied().collect();
            if tris.is_empty() {
                break;
            }

            let reject_by_min_size = |p2d: &XY, p3d: &Pnt, circles: &mut crate::circle_tool::CircleTool, ds: &DataStructureOfDelaun, nodes_map: &[Pnt], sp: Option<&RangeSplitter>| -> bool {
                let scaled = match sp {
                    Some(s) => s.scale(&Pnt2d::from_xy(*p2d), true).xy(),
                    None => *p2d,
                };
                let shot = circles.select(&scaled);
                let mut used = BTreeSet::new();
                for tid in shot {
                    let elem = ds.get_element(tid);
                    if elem.movability == DegreeOfFreedom::Deleted {
                        continue;
                    }
                    let ns = ds.element_nodes(elem);
                    for &nid in &ns {
                        if used.insert(nid) {
                            let v = ds.get_node(nid);
                            let p = &nodes_map[v.location_3d() as usize];
                            if p3d.square_distance(p) < sq_min_size {
                                return true;
                            }
                        }
                    }
                }
                false
            };

            for tid in tris {
                let tri = *mesher.mesh_data.get_element(tid);
                if tri.movability == DegreeOfFreedom::Deleted {
                    continue;
                }
                let nidx = mesher.mesh_data.element_nodes(&tri);
                let mut p2 = [XY::new(0.0, 0.0); 3];
                let mut p3 = [Pnt::new(0.0, 0.0, 0.0); 3];
                let mut frontier = [false; 3];
                for i in 0..3 {
                    let v = mesher.mesh_data.get_node(nidx[i]);
                    p2[i] = match &self.splitter {
                        Some(sp) => sp.scale(&Pnt2d::from_xy(*v.coord()), false).xy(),
                        None => *v.coord(),
                    };
                    p3[i] = self.nodes_map[v.location_3d() as usize];
                    frontier[i] = mesher.mesh_data.get_link(tri.edges[i]).movability()
                        == DegreeOfFreedom::Frontier;
                }

                // checkTriangleForDegenerativityAndGetLinks
                let mut links = [Vec3::new(0.0, 0.0, 0.0); 3];
                let mut ok = true;
                for i in 0..3 {
                    links[i] = Vec3::from_points(&p3[i], &p3[(i + 1) % 3]);
                    if links[i].square_magnitude() < 1.0e-12 {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                // checkTriangleArea2d
                let l2d1 = Vec2d::from_xy(p2[1].subtracted(p2[0]));
                let l2d2 = Vec2d::from_xy(p2[2].subtracted(p2[1]));
                if l2d1.crossed(&l2d2).abs() <= 1.0e-9 {
                    continue;
                }
                // computeNormal
                let raw_n = links[0].crossed(&links[1]);
                if raw_n.square_magnitude() <= gp::resolution() {
                    continue;
                }
                let Ok(tri_normal) = raw_n.normalized() else {
                    continue;
                };

                all_degen = false;
                let center2d = XY::new(
                    (p2[0].x() + p2[1].x() + p2[2].x()) / 3.0,
                    (p2[0].y() + p2[1].y() + p2[2].y()) / 3.0,
                );
                if let Ok(cp3) = surf_adapt.d0(center2d.x(), center2d.y()) {
                    let dev = tri_normal.dot(&Vec3::from_points(&p3[0], &cp3)).abs();
                    let sq_dev = dev * dev;
                    if sq_dev > max_sq_defl {
                        max_sq_defl = sq_dev;
                    }
                    if sq_dev >= sq_face_defl
                        && !reject_by_min_size(
                            &center2d,
                            &cp3,
                            &mut mesher.circles,
                            &mesher.mesh_data,
                            &self.nodes_map,
                            self.splitter.as_ref(),
                        )
                    {
                        control_nodes.push(Pnt2d::from_xy(center2d));
                    }
                }

                // splitLinks
                for i in 0..3 {
                    if frontier[i] {
                        continue;
                    }
                    let j = (i + 1) % 3;
                    let (a, b) = if nidx[i] < nidx[j] {
                        (nidx[i], nidx[j])
                    } else {
                        (nidx[j], nidx[i])
                    };
                    if couples_map.insert(OrientedEdge::new(a, b)) {
                        let mid2d = XY::new(
                            (p2[i].x() + p2[j].x()) / 2.0,
                            (p2[i].y() + p2[j].y()) / 2.0,
                        );
                        let Ok(mp3) = surf_adapt.d0(mid2d.x(), mid2d.y()) else {
                            continue;
                        };
                        let sq_dev = square_deflection_of_segment(&p3[i], &p3[j], &mp3);
                        if sq_dev > max_sq_defl {
                            max_sq_defl = sq_dev;
                        }
                        let ok_defl = if sq_dev < sq_face_defl {
                            true
                        } else {
                            reject_by_min_size(
                                &mid2d,
                                &mp3,
                                &mut mesher.circles,
                                &mesher.mesh_data,
                                &self.nodes_map,
                                self.splitter.as_ref(),
                            )
                        };
                        if !ok_defl {
                            control_nodes.push(Pnt2d::from_xy(mid2d));
                        } else {
                            let reject_min = p3[i].square_distance(&mp3) < sq_min_size
                                || p3[j].square_distance(&mp3) < sq_min_size;
                            if !reject_min {
                                if let Some(ref gs) = geom_surf {
                                    let (r1, n1) = *normal_cache[nidx[i]].get_or_insert_with(|| {
                                        norm_estim(gs, &Pnt2d::from_xy(p2[i]), precision::confusion())
                                    });
                                    let (r2, n2) = *normal_cache[nidx[j]].get_or_insert_with(|| {
                                        norm_estim(gs, &Pnt2d::from_xy(p2[j]), precision::confusion())
                                    });
                                    if r1 == 0 && r2 == 0 {
                                        if let (Some(d1), Some(d2)) = (n1, n2) {
                                            if d1.angle(&d2) > params.angle_interior {
                                                control_nodes.push(Pnt2d::from_xy(mid2d));
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            inserted = self.insert_nodes(&control_nodes, mesher);
        }

        if max_sq_defl >= 0.0 {
            face.deflection = max_sq_defl.sqrt();
        }
    }

    fn perform(
        &mut self,
        face: &mut FaceData,
        edges: &[EdgeData],
        face_idx: usize,
        params: &Parameters,
        deflection_control: bool,
    ) {
        if !self.init_data_structure(face, edges, face_idx, params) {
            return;
        }
        let mut vertex_order: Vec<usize> = (1..=self.nodes_map.len()).collect();
        let (cu, cv) = match (&self.splitter, &face.surface) {
            (Some(sp), Some(surf)) => cells_count(
                surf,
                vertex_order.len(),
                face.deflection,
                sp.range_u,
                sp.range_v,
                sp.delta,
            ),
            _ => (-1, -1),
        };
        let ds = std::mem::replace(&mut self.ds, DataStructureOfDelaun::new(0));
        let mut mesher = Delaun::with_ds(ds, &mut vertex_order, cu, cv);
        erase_free_links(&mut mesher.mesh_data);

        // NodeInsertionMeshAlgo::postProcessMesh -> DelaunayNodeInsertionMeshAlgo::postProcessMesh
        if let Some(mut splitter) = self.splitter.take() {
            let surf_nodes =
                splitter.generate_surface_nodes(face, face_idx, edges, params);
            self.splitter = Some(splitter);
            self.insert_nodes(&surf_nodes, &mut mesher);
        }

        if deflection_control
            && params.control_surface_deflection
            && !mesher.mesh_data.elements_of_domain().is_empty()
        {
            self.optimize_mesh(face, &mut mesher, params);
        }

        // Put DS back and commit triangulation
        self.ds = mesher.mesh_data;
        self.commit_surface_triangulation(face);
    }

    fn commit_surface_triangulation(&mut self, face: &mut FaceData) {
        let tris_keys: Vec<usize> = self.ds.elements_of_domain().iter().copied().collect();
        if tris_keys.is_empty() {
            face.set_status(STATUS_FAILURE);
            return;
        }

        let mut triangles = Vec::with_capacity(tris_keys.len());
        for tk in tris_keys {
            let elem = *self.ds.get_element(tk);
            let mut n = self.ds.element_nodes(&elem);
            for ni in &mut n {
                let next_id = self.used_nodes.len() + 1;
                let mapped = *self.used_nodes.entry(*ni).or_insert(next_id);
                *ni = mapped;
            }
            triangles.push(n);
        }

        let nb_nodes = self.used_nodes.len();
        let mut nodes = vec![Pnt::new(0.0, 0.0, 0.0); nb_nodes];
        let mut uv_nodes = vec![Pnt2d::new(0.0, 0.0); nb_nodes];
        for i in 1..=self.nodes_map.len() {
            if let Some(&mapped) = self.used_nodes.get(&i) {
                let v = self.ds.get_node(i);
                nodes[mapped - 1] = self.nodes_map[v.location_3d() as usize];
                uv_nodes[mapped - 1] = self.scale_from_basis(v.coord());
            }
        }

        crate::tidy::merge_flat_triangles(&nodes, &mut triangles);

        face.triangulation = Some(Triangulation {
            nodes,
            uv_nodes,
            triangles,
            deflection: face.deflection,
        });
    }
}

/// `BRepMesh_FaceDiscret::performInternal`. A face reads the shared edges but writes only to itself, so the faces can be
/// meshed at the same time (`Parameters::in_parallel`) with the same result.
pub fn discretize_faces(model: &mut ModelData, params: &Parameters) -> bool {
    let ModelData { faces, edges, .. } = model;
    let shared: &[EdgeData] = edges;
    let found = occt_parallel::map_mut(params.in_parallel, true, faces, &mut (), || (), |_, fi, face| {
        discretize_face(face, shared, fi, params)
    });
    for pc in found.into_iter().flatten() {
        let indices = &mut edges[pc.edge_idx].pcurves[pc.pcurve_idx].indices;
        indices[..pc.nodes.len()].copy_from_slice(&pc.nodes);
    }
    crate::tidy::part_shared_chords(model);
    true
}

/// `BRepMesh_FaceDiscret::process` for one face.
fn discretize_face(
    face: &mut FaceData,
    edges: &[EdgeData],
    face_idx: usize,
    params: &Parameters,
) -> Vec<PCurveNodes> {
    let mut found = mesh_face(face, edges, face_idx, params);
    if face.is_set(STATUS_REUSED) || face.surface.is_none() {
        return found;
    }
    if let Some(on_rim) = cover_rim(face, edges, face_idx) {
        face.status &= !STATUS_FAILURE;
        found = on_rim
            .into_iter()
            .map(|(edge_idx, pcurve_idx, nodes)| PCurveNodes { edge_idx, pcurve_idx, nodes })
            .collect();
    }
    found
}

fn mesh_face(face: &mut FaceData, edges: &[EdgeData], face_idx: usize, params: &Parameters) -> Vec<PCurveNodes> {
    if face.is_set(STATUS_FAILURE) || face.is_set(STATUS_REUSED) {
        return Vec::new();
    }
    let Some(stype) = face.surface.as_ref().map(|s| s.get_type()) else {
        face.set_status(STATUS_FAILURE);
        return Vec::new();
    };
    let spec = algo_spec(stype, params);
    let splitter = spec.splitter.and_then(|k| RangeSplitter::new(k, face, params));
    let mut fm = FaceMesher::new(splitter);
    fm.perform(face, edges, face_idx, params, spec.deflection_control);
    fm.pcurve_nodes
}
