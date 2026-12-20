// Copyright (c) 1993-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_OrientedEdge.hxx,
//  BRepMesh_Edge.hxx, BRepMesh_Triangle.hxx, BRepMesh_PairOfIndex.hxx,
//  BRepMesh_DataStructureOfDelaun.{hxx,cxx}, BRepMesh_SelectorOfDataStructureOfDelaun.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_DataStructureOfDelaun` and its element types.

use std::collections::{BTreeSet, HashMap, VecDeque};

use crate::vertex_tool::{DegreeOfFreedom, MeshVertex, VertexTool};

/// `BRepMesh_OrientedEdge` (hash/eq are orientation-preserving).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct OrientedEdge {
    pub first_node: usize,
    pub last_node: usize,
}

impl OrientedEdge {
    pub fn new(first_node: usize, last_node: usize) -> Self {
        OrientedEdge { first_node, last_node }
    }
}

/// `BRepMesh_Edge` (equality is undirected, matching OCCT's `IsEqual`).
#[derive(Clone, Copy, Debug)]
pub struct MeshEdge {
    first_node: usize,
    last_node: usize,
    movability: DegreeOfFreedom,
}

impl MeshEdge {
    pub fn new(first_node: usize, last_node: usize, movability: DegreeOfFreedom) -> Self {
        MeshEdge { first_node, last_node, movability }
    }

    #[inline]
    pub fn first_node(&self) -> usize {
        self.first_node
    }

    #[inline]
    pub fn last_node(&self) -> usize {
        self.last_node
    }

    #[inline]
    pub fn movability(&self) -> DegreeOfFreedom {
        self.movability
    }

    #[inline]
    pub fn set_movability(&mut self, m: DegreeOfFreedom) {
        self.movability = m;
    }

    #[inline]
    pub fn is_same_orientation(&self, other: &MeshEdge) -> bool {
        self.first_node == other.first_node && self.last_node == other.last_node
    }

    #[inline]
    pub fn is_equal(&self, other: &MeshEdge) -> bool {
        if self.movability == DegreeOfFreedom::Deleted
            || other.movability == DegreeOfFreedom::Deleted
        {
            return false;
        }
        (self.first_node == other.first_node && self.last_node == other.last_node)
            || (self.first_node == other.last_node && self.last_node == other.first_node)
    }

    #[inline]
    fn canonical_key(&self) -> (usize, usize) {
        if self.first_node <= self.last_node {
            (self.first_node, self.last_node)
        } else {
            (self.last_node, self.first_node)
        }
    }
}

/// `BRepMesh_Triangle`.
#[derive(Clone, Copy, Debug, Default)]
pub struct MeshTriangle {
    pub edges: [usize; 3],
    pub orientations: [bool; 3],
    pub movability: DegreeOfFreedom,
}

impl MeshTriangle {
    pub fn new(edges: [usize; 3], orientations: [bool; 3], movability: DegreeOfFreedom) -> Self {
        MeshTriangle { edges, orientations, movability }
    }
}

/// `BRepMesh_PairOfIndex` (stores up to 2 1-based triangle indices).
#[derive(Clone, Copy, Debug)]
pub struct PairOfIndex {
    idx: [i32; 2],
}

impl Default for PairOfIndex {
    fn default() -> Self {
        PairOfIndex { idx: [-1, -1] }
    }
}

impl PairOfIndex {
    #[inline]
    pub fn clear(&mut self) {
        self.idx = [-1, -1];
    }

    #[inline]
    pub fn append(&mut self, index: usize) {
        let i = index as i32;
        if self.idx[0] < 0 {
            self.idx[0] = i;
        } else {
            debug_assert!(self.idx[1] < 0, "PairOfIndex::append: more than two indices");
            self.idx[1] = i;
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.idx[0] < 0
    }

    #[inline]
    pub fn extent(&self) -> usize {
        if self.idx[0] < 0 {
            0
        } else if self.idx[1] < 0 {
            1
        } else {
            2
        }
    }

    #[inline]
    pub fn first_index(&self) -> i32 {
        self.idx[0]
    }

    #[inline]
    pub fn last_index(&self) -> i32 {
        if self.idx[1] < 0 {
            self.idx[0]
        } else {
            self.idx[1]
        }
    }

    /// 1-based position (1 or 2).
    #[inline]
    pub fn index(&self, pos: usize) -> i32 {
        self.idx[pos - 1]
    }

    /// 1-based position (1 or 2).
    #[inline]
    pub fn remove_index(&mut self, pos: usize) {
        if pos == 1 {
            self.idx[0] = self.idx[1];
        }
        self.idx[1] = -1;
    }
}

/// `BRepMesh_DataStructureOfDelaun`.
pub struct DataStructureOfDelaun {
    nodes: VertexTool,
    node_links: HashMap<usize, Vec<usize>>,
    /// 1-based indexed links (slot 0 unused).
    links: Vec<(MeshEdge, PairOfIndex)>,
    link_map: HashMap<(usize, usize), usize>,
    del_links: VecDeque<usize>,
    links_of_domain: BTreeSet<usize>,
    /// 1-based indexed elements (slot 0 unused).
    elements: Vec<MeshTriangle>,
    elements_of_domain: BTreeSet<usize>,
}

impl DataStructureOfDelaun {
    pub fn new(reserved_nodes: usize) -> Self {
        let mut links = Vec::with_capacity(reserved_nodes * 3 + 1);
        links.push((MeshEdge::new(0, 0, DegreeOfFreedom::Deleted), PairOfIndex::default()));
        let mut elements = Vec::with_capacity(reserved_nodes * 2 + 1);
        elements.push(MeshTriangle::default());
        DataStructureOfDelaun {
            nodes: VertexTool::new(),
            node_links: HashMap::with_capacity(reserved_nodes * 3),
            links,
            link_map: HashMap::with_capacity(reserved_nodes * 3),
            del_links: VecDeque::new(),
            links_of_domain: BTreeSet::new(),
            elements,
            elements_of_domain: BTreeSet::new(),
        }
    }

    pub fn data(&self) -> &VertexTool {
        &self.nodes
    }

    pub fn data_mut(&mut self) -> &mut VertexTool {
        &mut self.nodes
    }

    pub fn nb_nodes(&self) -> usize {
        self.nodes.extent()
    }

    pub fn add_node(&mut self, node: MeshVertex, is_force_add: bool) -> usize {
        let id = self.nodes.add(node, is_force_add);
        self.node_links.entry(id).or_default();
        id
    }

    pub fn get_node(&self, index: usize) -> &MeshVertex {
        self.nodes.find_key(index)
    }

    pub fn remove_node(&mut self, index: usize, is_force: bool) {
        if is_force
            || self.node_links.get(&index).is_none_or(|v| v.is_empty())
        {
            self.nodes.delete_vertex(index);
        }
    }

    pub fn links_connected_to(&self, node_id: usize) -> &[usize] {
        self.node_links.get(&node_id).map_or(&[], |v| v.as_slice())
    }

    pub fn nb_links(&self) -> usize {
        self.links.len() - 1
    }

    pub fn index_of_link(&self, link: &MeshEdge) -> usize {
        if link.movability() == DegreeOfFreedom::Deleted {
            return 0;
        }
        self.link_map.get(&link.canonical_key()).copied().unwrap_or(0)
    }

    /// Returns signed 1-based link index (negative if opposite orientation to existing link).
    pub fn add_link(&mut self, link: MeshEdge) -> i32 {
        let existing = self.index_of_link(&link);
        if existing > 0 {
            return if link.is_same_orientation(&self.links[existing].0) {
                existing as i32
            } else {
                -(existing as i32)
            };
        }

        let key = link.canonical_key();
        let link_id = if let Some(reused) = self.del_links.pop_front() {
            self.links[reused] = (link, PairOfIndex::default());
            reused
        } else {
            let id = self.links.len();
            self.links.push((link, PairOfIndex::default()));
            id
        };

        self.link_map.insert(key, link_id);
        self.node_links.entry(link.first_node()).or_default().push(link_id);
        self.node_links.entry(link.last_node()).or_default().push(link_id);
        self.links_of_domain.insert(link_id);
        link_id as i32
    }

    pub fn get_link(&self, index: usize) -> &MeshEdge {
        &self.links[index].0
    }

    pub fn get_link_mut(&mut self, index: usize) -> &mut MeshEdge {
        &mut self.links[index].0
    }

    pub fn elements_connected_to(&self, link_index: usize) -> &PairOfIndex {
        &self.links[link_index].1
    }

    pub fn remove_link(&mut self, index: usize, is_force: bool) {
        let link = self.links[index].0;
        if link.movability() == DegreeOfFreedom::Deleted
            || (!is_force && link.movability() != DegreeOfFreedom::Free)
            || !self.links[index].1.is_empty()
        {
            return;
        }
        self.clean_link(index, &link);
        self.link_map.remove(&link.canonical_key());
        self.links[index].0.set_movability(DegreeOfFreedom::Deleted);
        self.links_of_domain.remove(&index);
        self.del_links.push_back(index);
    }

    fn clean_link(&mut self, index: usize, link: &MeshEdge) {
        for node_id in [link.first_node(), link.last_node()] {
            if let Some(list) = self.node_links.get_mut(&node_id) {
                if let Some(pos) = list.iter().position(|&x| x == index) {
                    list.remove(pos);
                }
            }
        }
    }

    pub fn nb_elements(&self) -> usize {
        self.elements.len() - 1
    }

    pub fn add_element(&mut self, element: MeshTriangle) -> usize {
        let id = self.elements.len();
        self.elements.push(element);
        self.elements_of_domain.insert(id);
        for &e in &element.edges {
            self.links[e].1.append(id);
        }
        id
    }

    pub fn get_element(&self, index: usize) -> &MeshTriangle {
        &self.elements[index]
    }

    pub fn remove_element(&mut self, index: usize) {
        let elem = self.elements[index];
        if elem.movability == DegreeOfFreedom::Deleted {
            return;
        }
        self.clean_element(index, &elem);
        self.elements[index].movability = DegreeOfFreedom::Deleted;
        self.elements_of_domain.remove(&index);
    }

    fn clean_element(&mut self, index: usize, elem: &MeshTriangle) {
        if elem.movability != DegreeOfFreedom::Free {
            return;
        }
        for &e in &elem.edges {
            let pair = &mut self.links[e].1;
            let n = pair.extent();
            for i in 1..=n {
                if pair.index(i) == index as i32 {
                    pair.remove_index(i);
                    break;
                }
            }
        }
    }

    pub fn element_nodes(&self, elem: &MeshTriangle) -> [usize; 3] {
        let l1 = &self.links[elem.edges[0]].0;
        let (n0, n1) = if elem.orientations[0] {
            (l1.first_node(), l1.last_node())
        } else {
            (l1.last_node(), l1.first_node())
        };
        let l2 = &self.links[elem.edges[2]].0;
        let n2 = if elem.orientations[2] {
            l2.first_node()
        } else {
            l2.last_node()
        };
        [n0, n1, n2]
    }

    pub fn links_of_domain(&self) -> &BTreeSet<usize> {
        &self.links_of_domain
    }

    pub fn elements_of_domain(&self) -> &BTreeSet<usize> {
        &self.elements_of_domain
    }

    /// `BRepMesh_SelectorOfDataStructureOfDelaun::NeighboursOfNode`.
    pub fn neighbours_of_node(&self, node_index: usize, out: &mut BTreeSet<usize>) {
        for &link_id in self.links_connected_to(node_index) {
            let pair = self.elements_connected_to(link_id);
            for j in 1..=pair.extent() {
                let id = pair.index(j);
                if id > 0 {
                    out.insert(id as usize);
                }
            }
        }
    }
}
