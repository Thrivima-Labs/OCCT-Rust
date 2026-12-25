// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/IMeshTools/IMeshTools_ShapeExplorer.cxx,
//  BRepMesh/BRepMesh_ModelBuilder.{hxx,cxx}, BRepMesh/BRepMesh_ShapeVisitor.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `IMeshTools_ShapeExplorer`, `BRepMesh_ModelBuilder`, and `BRepMesh_ShapeVisitor`.

use std::collections::{HashMap, HashSet};

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_geom::{GeomAdaptorSurface, SurfaceType};
use occt_gp::{precision, Trsf};
use occt_shapeanalysis::shape_analysis::{outer_wire, ShapeAnalysisWire, WireOrder};
use occt_shapeanalysis::shape_extend::{Status, WireData as SaWireData};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::Explorer;
use occt_topo::top_loc::Location;
use occt_topo::topods::{Edge, Face, Shape, Wire};

use crate::data::{
    ModelData, Parameters, WireData, STATUS_FAILURE, STATUS_UNORIENTED_WIRE,
};
use crate::shape_tool::box_max_dimension;

/// `BRepLib::ReverseSortFaces` bucket order: Other, Torus, Sphere, Cone, Cylinder, Plane.
fn reverse_sort_faces(shape: &Shape) -> Vec<Face> {
    let mut l_plan = Vec::new();
    let mut l_cyl = Vec::new();
    let mut l_con = Vec::new();
    let mut l_sph = Vec::new();
    let mut l_tor = Vec::new();
    let mut l_other = Vec::new();

    for ex in Explorer::new(shape, ShapeEnum::Face, ShapeEnum::Shape) {
        let f = Face::from_shape_unchecked(ex.clone());
        if let (Some(s), _) = bt::surface(&f) {
            let st = GeomAdaptorSurface::new(&s)
                .map(|a| a.get_type())
                .unwrap_or(SurfaceType::OtherSurface);
            match st {
                SurfaceType::Plane => l_plan.push(f),
                SurfaceType::Cylinder => l_cyl.push(f),
                SurfaceType::Cone => l_con.push(f),
                SurfaceType::Sphere => l_sph.push(f),
                SurfaceType::Torus => l_tor.push(f),
                _ => l_other.push(f),
            }
        }
    }

    let mut out = Vec::with_capacity(
        l_other.len() + l_tor.len() + l_sph.len() + l_con.len() + l_cyl.len() + l_plan.len(),
    );
    out.extend(l_other);
    out.extend(l_tor);
    out.extend(l_sph);
    out.extend(l_con);
    out.extend(l_cyl);
    out.extend(l_plan);
    out
}

/// Key identifying a `TopoDS_Shape` up to orientation (matches `TopTools_ShapeMapHasher`).
fn shape_key(s: &Shape) -> (usize, u64) {
    (s.tshape_addr(), s.location().hash_code())
}

fn edge_key(e: &Edge) -> (usize, u64) {
    shape_key(e.as_shape())
}

fn face_key(f: &Face) -> (usize, u64) {
    shape_key(f.as_shape())
}

/// The occurrence of a face that is meshed for each occurrence of it, and what moves one to the other (None where it
/// is itself).
///
/// OCCT meshes a face once and shows it wherever it is used, its triangles being stored in the TShape. Within one
/// shell that leaves cracks: the two ends of a prism are one face, but their rims are two edges, each cut by the faces
/// around it. So a face is meshed at each of its places in a shell, where it must meet its neighbours; a whole shell
/// used again (the parts of an assembly) is meshed once and moved, all its faces alike.
type FaceHomes = HashMap<(usize, u64), ((usize, u64), Option<Trsf>)>;

fn face_homes(shape: &Shape) -> FaceHomes {
    let mut homes = FaceHomes::new();
    let mut shells: HashMap<usize, (Location, Vec<(usize, u64)>)> = HashMap::new();
    let faces_in = |s: &Shape, avoid| -> Vec<Face> {
        Explorer::new(s, ShapeEnum::Face, avoid).map(|f| Face::from_shape_unchecked(f.clone())).collect()
    };
    for shell in Explorer::new(shape, ShapeEnum::Shell, ShapeEnum::Shape) {
        let keys: Vec<_> = faces_in(&shell, ShapeEnum::Shape).iter().map(face_key).collect();
        if let Some((loc, first)) = shells.get(&shell.tshape_addr()) {
            let rel = shell.location().multiplied(&loc.inverted());
            for (k, k0) in keys.iter().zip(first) {
                // (a face of the first may itself be shown from elsewhere: then this one is meshed)
                let home = if homes[k0].1.is_none() { (*k0, Some(*rel.transformation())) } else { (*k, None) };
                homes.entry(*k).or_insert(home);
            }
        } else {
            for k in &keys {
                homes.entry(*k).or_insert((*k, None));
            }
            shells.insert(shell.tshape_addr(), (shell.location().clone(), keys));
        }
    }
    let mut alone: HashMap<usize, Face> = HashMap::new();
    for f in faces_in(shape, ShapeEnum::Shell) {
        let first = alone.entry(f.as_shape().tshape_addr()).or_insert_with(|| f.clone()).clone();
        let (k, k0) = (face_key(&f), face_key(&first));
        let own = k == k0 || homes.get(&k0).is_some_and(|h| h.1.is_some());
        let home = if own {
            (k, None)
        } else {
            (k0, Some(*f.location().multiplied(&first.location().inverted()).transformation()))
        };
        homes.entry(k).or_insert(home);
    }
    homes
}

/// Fallback bounding box when `occt_bnd::brep_bnd_lib::add` returns void/Err
/// (e.g. Bezier / BSpline / swept / offset surfaces).
fn compute_shape_bbox_fallback(shape: &Shape) -> BndBox {
    let mut b = BndBox::new();
    let _ = brep_bnd_lib::add(shape, &mut b, false);
    if !b.is_void() {
        return b;
    }
    for ex in Explorer::new(shape, ShapeEnum::Vertex, ShapeEnum::Shape) {
        let v = occt_topo::topods::Vertex::from_shape_unchecked(ex.clone());
        let p = bt::pnt(&v);
        b.add_pnt(&p);
    }
    for ex in Explorer::new(shape, ShapeEnum::Face, ShapeEnum::Shape) {
        let f = Face::from_shape_unchecked(ex.clone());
        if let Ok(adapt) = occt_brepadaptor::BRepAdaptorSurface::new(&f, false) {
            let (u0, u1) = (adapt.first_u_parameter(), adapt.last_u_parameter());
            let (v0, v1) = (adapt.first_v_parameter(), adapt.last_v_parameter());
            if u0.is_finite() && u1.is_finite() && v0.is_finite() && v1.is_finite() {
                let n = 10;
                for i in 0..=n {
                    let u = u0 + (u1 - u0) * (i as f64 / n as f64);
                    for j in 0..=n {
                        let v = v0 + (v1 - v0) * (j as f64 / n as f64);
                        if let Ok(p) = adapt.d0(u, v) {
                            b.add_pnt(&p);
                        }
                    }
                }
            }
        }
    }
    b
}

fn is_edge_geometric(edge: &Edge) -> bool {
    bt::curve(edge).0.is_some() || bt::degenerated(edge)
}

fn is_face_geometric(face: &Face) -> bool {
    bt::surface(face).0.is_some()
}

fn visit_edge(model: &mut ModelData, edge_map: &mut HashMap<(usize, u64), usize>, edge: Edge) {
    let key = edge_key(&edge);
    if let std::collections::hash_map::Entry::Vacant(vac) = edge_map.entry(key) {
        let idx = model.add_edge(edge);
        vac.insert(idx);
    }
}

fn add_wire(
    model: &mut ModelData,
    edge_map: &HashMap<(usize, u64), usize>,
    face_idx: usize,
    wire: &Wire,
) -> bool {
    if wire.as_shape().is_null() {
        return false;
    }
    let (wire_data, _) = SaWireData::from_wire(wire, true, false);
    let face = model.faces[face_idx].face.clone();
    let mut wire_tool = ShapeAnalysisWire::new();
    wire_tool.load(wire_data.clone());
    wire_tool.set_face(&face);
    wire_tool.set_precision(precision::confusion());

    let mut order_tool = WireOrder::new();
    wire_tool.check_order_with(&mut order_tool, true, false, false);
    if wire_tool.last_check_status(Status::Fail) {
        return false;
    }
    if wire_tool.last_check_status(Status::Done3) {
        model.faces[face_idx].set_status(STATUS_UNORIENTED_WIRE);
    }
    let nb_edges = order_tool.nb_edges();
    if nb_edges != wire_data.nb_edges() {
        return false;
    }

    let mut d_wire = WireData::new(wire.clone());
    for i in 1..=nb_edges {
        let ordered_idx = order_tool.ordered(i);
        let edge = wire_data.edge(ordered_idx);
        if edge.as_shape().is_null() {
            return false;
        }
        let ori = edge.orientation();
        if ori != Orientation::External {
            let key = edge_key(&edge);
            if let Some(&de_idx) = edge_map.get(&key) {
                model.edges[de_idx].add_pcurve(face_idx, ori);
                d_wire.edges.push((de_idx, ori));
            }
        }
    }
    model.faces[face_idx].wires.push(d_wire);
    true
}

/// `BRepMesh_ModelBuilder::performInternal`.
pub fn build_model(shape: &Shape, params: &Parameters) -> Option<ModelData> {
    if shape.is_null() {
        return None;
    }
    let b = compute_shape_bbox_fallback(shape);
    if b.is_void() {
        return None;
    }

    let mut model = ModelData::new(shape.clone());
    if params.relative {
        if let Some(max_size) = box_max_dimension(&b) {
            model.max_size = max_size;
        }
    } else {
        model.max_size = params.deflection.max(params.deflection_interior);
    }

    let mut edge_map: HashMap<(usize, u64), usize> = HashMap::new();
    // Free edges (not belonging to any face)
    for ex in Explorer::new(shape, ShapeEnum::Edge, ShapeEnum::Face) {
        let e = Edge::from_shape_unchecked(ex.clone());
        if !is_edge_geometric(&e) {
            continue;
        }
        let e_noloc = Edge::from_shape_unchecked(e.as_shape().located(Location::default()));
        visit_edge(&mut model, &mut edge_map, e_noloc);
    }

    // Faces in ReverseSortFaces order
    let homes = face_homes(shape);
    let mut index_of: HashMap<(usize, u64), usize> = HashMap::new();
    let mut seen_faces: HashSet<(usize, u64)> = HashSet::new();
    for face in reverse_sort_faces(shape) {
        let fkey = face_key(&face);
        if homes.get(&fkey).is_some_and(|h| h.1.is_some()) || !seen_faces.insert(fkey) {
            continue;
        }
        if !is_face_geometric(&face) {
            continue;
        }
        for ex in Explorer::new(face.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape) {
            let e = Edge::from_shape_unchecked(ex.clone());
            if !is_edge_geometric(&e) {
                continue;
            }
            visit_edge(&mut model, &mut edge_map, e);
        }

        // Store only FORWARD face in model (IMeshTools_ShapeExplorer.cxx:101).
        let fwd_face = Face::from_shape_unchecked(face.as_shape().oriented(Orientation::Forward));
        let face_idx = model.add_face(fwd_face.clone());
        index_of.insert(fkey, face_idx);

        let ow = outer_wire(&fwd_face);
        if !add_wire(&mut model, &edge_map, face_idx, &ow) {
            model.faces[face_idx].set_status(STATUS_FAILURE);
            continue;
        }

        for wex in Explorer::new(fwd_face.as_shape(), ShapeEnum::Wire, ShapeEnum::Shape) {
            let w = Wire::from_shape_unchecked(wex.clone());
            if w.is_same(ow.as_shape()) {
                continue;
            }
            if !add_wire(&mut model, &edge_map, face_idx, &w) {
                model.faces[face_idx].set_status(STATUS_UNORIENTED_WIRE);
            }
        }
    }

    model.occurrences = homes
        .into_iter()
        .filter_map(|(k, (home, moved))| Some((k, (*index_of.get(&home)?, moved))))
        .collect();
    Some(model)
}
