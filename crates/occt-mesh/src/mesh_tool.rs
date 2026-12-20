// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_MeshTool.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_MeshTool`.

use std::collections::{BTreeSet, HashMap};

use occt_gp::precision;

use crate::circle_tool::CircleTool;
use crate::ds::{DataStructureOfDelaun, MeshEdge, MeshTriangle};
use crate::vertex_tool::DegreeOfFreedom;

fn find_apex_index(nodes: &[usize; 3], link: &MeshEdge) -> usize {
    for (i, &n) in nodes.iter().enumerate() {
        if n != link.first_node() && n != link.last_node() {
            return i;
        }
    }
    0
}

pub fn check_circle(ds: &DataStructureOfDelaun, nodes: &[usize; 3], point: usize) -> bool {
    let v0 = ds.get_node(nodes[0]);
    let v1 = ds.get_node(nodes[1]);
    let v2 = ds.get_node(nodes[2]);
    if let Some((loc, radius)) = CircleTool::make_circle(v0.coord(), v1.coord(), v2.coord()) {
        let vp = ds.get_node(point);
        let dist = vp.coord().subtracted(loc).square_modulus() - (radius * radius);
        return dist < precision::square_confusion();
    }
    false
}

pub fn add_link(ds: &mut DataStructureOfDelaun, n1: usize, n2: usize) -> (usize, bool) {
    let link_it = ds.add_link(MeshEdge::new(n1, n2, DegreeOfFreedom::Free));
    (link_it.unsigned_abs() as usize, link_it > 0)
}

pub fn add_triangle(ds: &mut DataStructureOfDelaun, p1: usize, p2: usize, p3: usize) -> [usize; 3] {
    let (e0, o0) = add_link(ds, p1, p2);
    let (e1, o1) = add_link(ds, p2, p3);
    let (e2, o2) = add_link(ds, p3, p1);
    let edges = [e0, e1, e2];
    ds.add_element(MeshTriangle::new(edges, [o0, o1, o2], DegreeOfFreedom::Free));
    edges
}

pub fn legalize(ds: &mut DataStructureOfDelaun, start_link: usize) {
    let mut stack = vec![start_link];
    let mut used = BTreeSet::new();
    while let Some(link_idx) = stack.pop() {
        used.insert(link_idx);
        let link = *ds.get_link(link_idx);
        if link.movability() != DegreeOfFreedom::Frontier {
            let pair = *ds.elements_connected_to(link_idx);
            if pair.extent() == 2 {
                let t1_idx = pair.first_index() as usize;
                let t2_idx = pair.last_index() as usize;
                let t1 = *ds.get_element(t1_idx);
                let t2 = *ds.get_element(t2_idx);
                let n0 = ds.element_nodes(&t1);
                let n1 = ds.element_nodes(&t2);
                let a0 = find_apex_index(&n0, &link);
                let a1 = find_apex_index(&n1, &link);
                if check_circle(ds, &n0, n1[a1]) || check_circle(ds, &n1, n0[a0]) {
                    ds.remove_element(t1_idx);
                    ds.remove_element(t2_idx);
                    ds.remove_link(link_idx, false);
                    let e_a = add_triangle(ds, n0[a0], n0[(a0 + 1) % 3], n1[a1]);
                    for e in e_a {
                        if !used.contains(&e) {
                            stack.push(e);
                        }
                    }
                    let e_b = add_triangle(ds, n1[a1], n1[(a1 + 1) % 3], n0[a0]);
                    for e in e_b {
                        if !used.contains(&e) {
                            stack.push(e);
                        }
                    }
                }
            }
        }
    }
}

pub fn erase_triangle(
    ds: &mut DataStructureOfDelaun,
    tri_idx: usize,
    loop_edges: &mut HashMap<usize, bool>,
) {
    let elem = *ds.get_element(tri_idx);
    ds.remove_element(tri_idx);
    for i in 0..3 {
        let e = elem.edges[i];
        let o = elem.orientations[i];
        if let std::collections::hash_map::Entry::Vacant(vac) = loop_edges.entry(e) {
            vac.insert(o);
        } else {
            loop_edges.remove(&e);
            ds.remove_link(e, false);
        }
    }
}

pub fn erase_free_links(ds: &mut DataStructureOfDelaun) {
    let nb = ds.nb_links();
    for i in 1..=nb {
        if ds.elements_connected_to(i).is_empty() {
            let mov = ds.get_link(i).movability();
            if mov == DegreeOfFreedom::Deleted {
                continue;
            }
            ds.get_link_mut(i).set_movability(DegreeOfFreedom::Free);
            ds.remove_link(i, false);
        }
    }
}

pub fn erase_free_links_in(ds: &mut DataStructureOfDelaun, links: &HashMap<usize, bool>) {
    for &link_id in links.keys() {
        if ds.elements_connected_to(link_id).is_empty() {
            ds.remove_link(link_id, false);
        }
    }
}

pub fn get_edges_by_type(
    ds: &DataStructureOfDelaun,
    edge_type: DegreeOfFreedom,
) -> BTreeSet<usize> {
    let mut res = BTreeSet::new();
    for &k in ds.links_of_domain() {
        if ds.get_link(k).movability() == edge_type {
            res.insert(k);
        }
    }
    res
}
