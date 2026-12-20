//! VerticesAssembling: gluing the close bound vertices into nodes (GlueVertices, CreateNewNodes, IsMergedVertices,
//! IsClosedShape).

use occt_brepbuilder2::gcpnts::AbscissaPoint;
use occt_geom::GeomAdaptorCurve;
use occt_gp::{Pnt, XYZ};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::top_tools::{IndexedDataMapOfShape, MapOfShape};
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Explorer, Shape, ShapeEnum};

use super::{bind, edge, find, remove_key, unbind, vertex, List, Sewing};
use crate::cell_filter::{CellFilter, VertexInspector};
use crate::{Error, Result};

impl Sewing {
    /// VerticesAssembling: the node -> sections map, then GlueVertices until nothing more is glued (bound
    /// vertices, then those of floating edges).
    pub(crate) fn vertices_assembling(&mut self) -> Result<()> {
        let nb_vert = self.vertex_node.extent();
        let nb_vert_free = self.vertex_node_free.extent();
        if nb_vert == 0 && nb_vert_free == 0 {
            return Ok(());
        }
        for i in 1..=self.bound_faces.extent() {
            let bound = self.bound_faces.find_key(i).clone();
            for node in TIter::new(&bound, false, true) {
                match self.node_sections.change_seek(&node) {
                    Some(l) => l.push(bound.clone()),
                    None => {
                        self.node_sections.add(&node, vec![bound.clone()]);
                    }
                }
            }
        }
        if nb_vert > 0 {
            while glue_vertices(&mut self.vertex_node, &mut self.node_sections, &self.bound_faces, self.tolerance)? {}
        }
        if nb_vert_free > 0 {
            while glue_vertices(&mut self.vertex_node_free, &mut self.node_sections, &self.bound_faces, self.tolerance)? {}
        }
        Ok(())
    }
}

/// IsClosedShape(shape, v1, v2): the edges of the shape from v1 or v2 (up to one ending at v1 or v2) are long
/// compared with the distance between the two vertices (more than 1.2 pi times it).
pub(crate) fn is_closed_shape(s: &Shape, v1: &Shape, v2: &Shape) -> Result<bool> {
    let mut tot = 0.0;
    for es in Explorer::find(s, ShapeEnum::Edge) {
        let e = edge(&es);
        if e.is_null() {
            continue;
        }
        let (ve1, ve2) = top_exp::vertices(&e, false);
        if !ve1.is_same(v1) && !ve1.is_same(v2) {
            continue;
        }
        if bt::degenerated(&e) {
            continue;
        }
        let (c3d, first, last) = bt::curve_transformed(&e)?;
        if let Some(c3d) = c3d {
            let ca = GeomAdaptorCurve::new(&c3d)?;
            let length = AbscissaPoint::length(&ca, first, last, None)?;
            tot += length;
            if ve2.is_same(v1) || ve2.is_same(v2) {
                break;
            }
        }
    }
    if tot > 0.0 {
        let p1 = bt::pnt(&vertex(v1));
        let p2 = bt::pnt(&vertex(v2));
        return Ok(p1.distance(&p2) < tot / (1.2 * std::f64::consts::PI));
    }
    Ok(false)
}

/// IsMergedVertices(face, e1, e2, v1, v2): 1 when the vertices are the two ends of one short edge or of a wire
/// that is not closed through them (they must not be glued), -1 when the edges are in different wires of the
/// face, 0 otherwise.
fn is_merged_vertices(face1: &Shape, e1: &Shape, e2: &Shape, vtx1: &Shape, vtx2: &Shape) -> Result<i32> {
    if face1.is_null() {
        return Ok(if !is_closed_shape(e1, vtx1, vtx2)? { 1 } else { 0 });
    }
    let mut wire1 = Shape::default();
    let mut wire2 = Shape::default();
    let mut itw = Explorer::find(face1, ShapeEnum::Wire);
    while itw.more() && (wire1.is_null() || wire2.is_null()) {
        let w = itw.current().clone();
        let mut ite = TIter::new(&w, false, true);
        while ite.more() && (wire1.is_null() || wire2.is_null()) {
            if wire1.is_null() && e1.is_same(ite.value()) {
                wire1 = w.clone();
            }
            if wire2.is_null() && e2.is_same(ite.value()) {
                wire2 = w.clone();
            }
            ite.next();
        }
        itw.next();
    }
    let mut status = 0;
    if !wire1.is_null() && !wire2.is_null() {
        if wire1.is_same(&wire2) {
            for ae in TIter::new(&wire1, false, true) {
                let (ve1, ve2) = top_exp::vertices(&edge(&ae), false);
                if (ve1.is_same(vtx1) && ve2.is_same(vtx2)) || (ve2.is_same(vtx1) && ve1.is_same(vtx2)) {
                    return Ok(if is_closed_shape(&ae, vtx1, vtx2)? { 0 } else { 1 });
                }
            }
            if is_closed_shape(&wire1, vtx1, vtx2)? {
                let (v1, v2) = top_exp::wire_vertices(&occt_topo::Wire::from_shape_unchecked(wire1.clone()));
                let is_end = (v1.is_same(vtx1) && v2.is_same(vtx2)) || (v2.is_same(vtx1) && v1.is_same(vtx2));
                if !is_end {
                    status = 1;
                }
            } else {
                status = 1;
            }
        } else {
            status = -1;
        }
    }
    Ok(status)
}

/// GlueVertices: each node takes its nearest node within the tolerance (with the merging conditions of
/// IsMergedVertices); the chains of nearest nodes become new nodes (CreateNewNodes). False when nothing was glued.
fn glue_vertices(
    vertex_node: &mut IndexedDataMapOfShape<Shape>,
    node_edges: &mut IndexedDataMapOfShape<List>,
    bound_faces: &IndexedDataMapOfShape<List>,
    tolerance: f64,
) -> Result<bool> {
    let mut node_vertices: IndexedDataMapOfShape<List> = IndexedDataMapOfShape::new();
    let mut filter: CellFilter<VertexInspector> = CellFilter::new(tolerance);
    let mut inspector = VertexInspector::new(tolerance);
    for i in 1..=vertex_node.extent() {
        let v = vertex_node.find_key(i).clone();
        let node = vertex_node.find_from_index(i).clone();
        if let Some(l) = node_vertices.change_seek(&node) {
            l.push(v);
        } else {
            let idx = node_vertices.add(&node, vec![v]);
            let p = bt::pnt(&vertex(&node)).0;
            filter.add(idx as i32, &p);
            inspector.add(p);
        }
    }
    let nb_nodes = node_vertices.extent();
    let mut node_nearest: IndexedDataMapOfShape<Shape> = IndexedDataMapOfShape::new();
    for i in 1..=nb_nodes {
        let node1 = node_vertices.find_key(i).clone();
        let pt1 = bt::pnt(&vertex(&node1));
        inspector.set_current(pt1.0);
        let pmin = VertexInspector::shift(&pt1.0, -tolerance);
        let pmax = VertexInspector::shift(&pt1.0, tolerance);
        filter.inspect_box(&pmin, &pmax, &mut inspector);
        if inspector.res_ind().is_empty() {
            continue;
        }
        let ledges1 = find(node_edges, &node1, "NCollection_DataMap::Find")?.clone();
        let mut seq_nodes: Vec<Shape> = Vec::new();
        let mut same_edge_nodes: Vec<Shape> = Vec::new();
        let res: Vec<i32> = inspector.res_ind().to_vec();
        for &ri in &res {
            let node2 = node_vertices.find_key(ri as usize).clone();
            if node1 == node2 {
                continue;
            }
            let ledges2 = find(node_edges, &node2, "NCollection_DataMap::Find")?.clone();
            let mut status = 0;
            let mut is_same_edge = false;
            let mut ie1 = 0;
            while ie1 < ledges1.len() && status == 0 && !is_same_edge {
                let e1 = &ledges1[ie1];
                ie1 += 1;
                let v1 = real_vertex(&node1, e1, vertex_node);
                let mut faces1 = MapOfShape::new();
                let lfac1 = find(bound_faces, e1, "NCollection_IndexedDataMap::FindFromKey")?;
                for f in lfac1 {
                    if !f.is_null() {
                        faces1.add(f);
                    }
                }
                let mut ie2 = 0;
                while ie2 < ledges2.len() && status == 0 && !is_same_edge {
                    let e2 = &ledges2[ie2];
                    ie2 += 1;
                    let v2 = real_vertex(&node2, e2, vertex_node);
                    let lfac2 = find(bound_faces, e2, "NCollection_IndexedDataMap::FindFromKey")?;
                    if !lfac2.is_empty() {
                        let mut k = 0;
                        while k < lfac2.len() && status == 0 && !is_same_edge {
                            let f = &lfac2[k];
                            k += 1;
                            if faces1.contains(f) {
                                let stat = is_merged_vertices(f, e1, e2, &v1, &v2)?;
                                if stat == 1 {
                                    is_same_edge = true;
                                } else {
                                    status = stat;
                                }
                            }
                        }
                    } else if faces1.is_empty() && e1 == e2 {
                        let stat = is_merged_vertices(&Shape::default(), e1, e1, &v1, &v2)?;
                        if stat == 1 {
                            is_same_edge = true;
                        } else {
                            status = stat;
                        }
                        break;
                    }
                }
            }
            if status != 0 {
                continue;
            }
            if is_same_edge {
                same_edge_nodes.push(node2.clone());
            }
            let pt2 = bt::pnt(&vertex(&node2));
            let dist = pt1.distance(&pt2);
            if dist < tolerance {
                let mut ins = false;
                let mut kk = 0;
                while kk < seq_nodes.len() && !ins {
                    let pt = bt::pnt(&vertex(&seq_nodes[kk]));
                    if dist < pt1.distance(&pt) {
                        seq_nodes.insert(kk, node2.clone());
                        ins = true;
                    }
                    kk += 1;
                }
                if !ins {
                    seq_nodes.push(node2.clone());
                }
            }
        }
        if !seq_nodes.is_empty() {
            for n2 in &same_edge_nodes {
                let p2 = bt::pnt(&vertex(n2));
                let mut k = 0;
                while k < seq_nodes.len() {
                    let n1 = &seq_nodes[k];
                    if n1 != n2 {
                        let p1 = bt::pnt(&vertex(n1));
                        if p2.distance(&p1) >= pt1.distance(&p1) {
                            k += 1;
                            continue;
                        }
                    }
                    seq_nodes.remove(k);
                }
            }
            if !seq_nodes.is_empty() {
                node_nearest.add(&node1, seq_nodes[0].clone());
            }
        }
        inspector.clear_res_list();
    }
    if node_nearest.is_empty() {
        return Ok(false);
    }
    create_new_nodes(&node_nearest, &node_vertices, vertex_node, node_edges)
}

/// The vertex of the edge that the node stands for (the node itself when neither is).
fn real_vertex(node: &Shape, e: &Shape, vertex_node: &IndexedDataMapOfShape<Shape>) -> Shape {
    let mut v = node.clone();
    let (ov1, ov2) = top_exp::vertices(&edge(e), false);
    if let Some(n) = vertex_node.seek(&ov1) {
        if node.is_same(n) {
            v = ov1.into();
        }
    }
    if let Some(n) = vertex_node.seek(&ov2) {
        if node.is_same(n) {
            v = ov2.into();
        }
    }
    v
}

/// CreateNewNodes: the pairs (node, nearest node) chained into groups, each group a new vertex at the mean point
/// of all the vertices it stands for, with a tolerance covering them.
fn create_new_nodes(
    node_nearest: &IndexedDataMapOfShape<Shape>,
    node_vertices: &IndexedDataMapOfShape<List>,
    vertex_node: &mut IndexedDataMapOfShape<Shape>,
    node_edges: &mut IndexedDataMapOfShape<List>,
) -> Result<bool> {
    let b = Builder;
    // OldNodeNewNode is a DataMap (looked up only).
    let mut old_new: IndexedDataMapOfShape<Shape> = IndexedDataMapOfShape::new();
    let mut new_old: IndexedDataMapOfShape<List> = IndexedDataMapOfShape::new();
    for i in 1..=node_nearest.extent() {
        let oldnode1 = node_nearest.find_key(i).clone();
        let oldnode2 = node_nearest.find_from_index(i).clone();
        if !node_nearest.contains(&oldnode2) {
            continue;
        }
        if let Some(newnode1) = old_new.seek(&oldnode1).cloned() {
            if let Some(newnode2) = old_new.seek(&oldnode2).cloned() {
                if !newnode1.is_same(&newnode2) {
                    let l2 = find(&new_old, &newnode2, "NCollection_IndexedDataMap::FindFromKey")?.clone();
                    for node2 in &l2 {
                        new_old
                            .change_seek(&newnode1)
                            .ok_or(Error::NoSuchObject("NCollection_IndexedDataMap::ChangeFromKey"))?
                            .push(node2.clone());
                        *old_new.change_seek(node2).ok_or(Error::NoSuchObject("NCollection_DataMap::ChangeFind"))? =
                            newnode1.clone();
                    }
                    remove_key(&mut new_old, &newnode2);
                }
            } else {
                bind(&mut old_new, &oldnode2, newnode1.clone());
                new_old
                    .change_seek(&newnode1)
                    .ok_or(Error::NoSuchObject("NCollection_IndexedDataMap::ChangeFromKey"))?
                    .push(oldnode2.clone());
            }
        } else if let Some(newnode2) = old_new.seek(&oldnode2).cloned() {
            bind(&mut old_new, &oldnode1, newnode2.clone());
            new_old
                .change_seek(&newnode2)
                .ok_or(Error::NoSuchObject("NCollection_IndexedDataMap::ChangeFromKey"))?
                .push(oldnode1.clone());
        } else {
            let newnode: Shape = b.make_vertex_empty().into();
            bind(&mut old_new, &oldnode1, newnode.clone());
            bind(&mut old_new, &oldnode2, newnode.clone());
            new_old.add(&newnode, vec![oldnode1.clone(), oldnode2.clone()]);
        }
    }
    if new_old.is_empty() {
        return Ok(false);
    }
    for i in 1..=new_old.extent() {
        let newnode = new_old.find_key(i).clone();
        let olds = new_old.find_from_index(i).clone();
        let mut coords = XYZ::new(0., 0., 0.);
        let mut lvert: Vec<Shape> = Vec::new();
        let mut medge = MapOfShape::new();
        let mut ledge: Vec<Shape> = Vec::new();
        for oldnode in &olds {
            for v in find(node_vertices, oldnode, "NCollection_IndexedDataMap::FindFromKey")? {
                *vertex_node
                    .change_seek(v)
                    .ok_or(Error::NoSuchObject("NCollection_IndexedDataMap::ChangeFromKey"))? = newnode.clone();
                coords += bt::pnt(&vertex(v)).0;
                lvert.push(v.clone());
            }
            let edges = find(node_edges, oldnode, "NCollection_DataMap::Find")?.clone();
            for e in &edges {
                if !medge.contains(e) {
                    medge.add(e);
                    ledge.push(e.clone());
                }
            }
            unbind(node_edges, oldnode);
        }
        bind(node_edges, &newnode, ledge);
        let center = Pnt(coords.divided(lvert.len() as f64));
        let mut toler = 0.0f64;
        for v in &lvert {
            let vv = vertex(v);
            let t = center.distance(&bt::pnt(&vv)) + bt::tolerance_vertex(&vv);
            if toler < t {
                toler = t;
            }
        }
        b.update_vertex(&vertex(&newnode), &center, toler)?;
    }
    Ok(true)
}
