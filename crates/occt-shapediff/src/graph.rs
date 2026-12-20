//! The shape graph: every distinct sub-shape (OCCT's IsSame: same TShape and same location), with its children
//! and their orientations, in TopExp::MapShapes order.

use occt_topo::{Orientation, Shape, ShapeEnum};
use std::collections::HashMap;

/// The shape types in the order the reports list them.
pub const TYPES: [ShapeEnum; 8] = [
    ShapeEnum::Compound,
    ShapeEnum::CompSolid,
    ShapeEnum::Solid,
    ShapeEnum::Shell,
    ShapeEnum::Face,
    ShapeEnum::Wire,
    ShapeEnum::Edge,
    ShapeEnum::Vertex,
];

/// The index of a type in [`TYPES`].
pub fn type_slot(t: ShapeEnum) -> usize {
    TYPES.iter().position(|&x| x == t).unwrap_or(0)
}

/// Short lowercase name of a type.
pub fn type_name(t: ShapeEnum) -> &'static str {
    match t {
        ShapeEnum::Compound => "compound",
        ShapeEnum::CompSolid => "compsolid",
        ShapeEnum::Solid => "solid",
        ShapeEnum::Shell => "shell",
        ShapeEnum::Face => "face",
        ShapeEnum::Wire => "wire",
        ShapeEnum::Edge => "edge",
        ShapeEnum::Vertex => "vertex",
        ShapeEnum::Shape => "shape",
    }
}

pub fn orientation_name(o: Orientation) -> &'static str {
    match o {
        Orientation::Forward => "FORWARD",
        Orientation::Reversed => "REVERSED",
        Orientation::Internal => "INTERNAL",
        Orientation::External => "EXTERNAL",
    }
}

/// A distinct sub-shape.
pub struct Node {
    /// The sub-shape with its cumulative location and the orientation it had where it was first met.
    pub shape: Shape,
    pub kind: ShapeEnum,
    /// 1-based index among the nodes of its type (TopExp::MapShapes order).
    pub number: usize,
    /// Children: node index and the orientation stored in the parent's list (not composed).
    pub children: Vec<(usize, Orientation)>,
    /// Parent nodes (each once).
    pub parents: Vec<usize>,
}

/// The graph of a shape.
pub struct Graph {
    pub nodes: Vec<Node>,
    /// Node indices per type, in [`TYPES`] order.
    pub by_type: [Vec<usize>; 8],
    /// Distinct TShapes per type (sharing under different locations counts once).
    pub tshapes: [usize; 8],
    /// The root node (None for a null shape).
    pub root: Option<usize>,
    index: HashMap<(usize, u64), Vec<usize>>,
}

impl Graph {
    pub fn new(s: &Shape) -> Graph {
        let mut g =
            Graph { nodes: Vec::new(), by_type: Default::default(), tshapes: [0; 8], root: None, index: HashMap::new() };
        if s.is_null() {
            return g;
        }
        let mut index: HashMap<(usize, u64), Vec<usize>> = HashMap::new();
        let mut tshapes: HashMap<usize, ()> = HashMap::new();
        g.root = Some(g.visit(s, &mut index, &mut tshapes));
        g.index = index;
        g
    }

    /// The node of a sub-shape (IsSame), if it belongs to the graph.
    pub fn find(&self, s: &Shape) -> Option<usize> {
        let key = (s.tshape_addr(), s.location().hash_code());
        self.index.get(&key)?.iter().copied().find(|&i| self.nodes[i].shape.is_same(s))
    }

    fn visit(&mut self, s: &Shape, index: &mut HashMap<(usize, u64), Vec<usize>>, tsh: &mut HashMap<usize, ()>) -> usize {
        let key = (s.tshape_addr(), s.location().hash_code());
        if let Some(v) = index.get(&key) {
            if let Some(&i) = v.iter().find(|&&i| self.nodes[i].shape.is_same(s)) {
                return i;
            }
        }
        let kind = s.shape_type();
        let slot = type_slot(kind);
        if tsh.insert(s.tshape_addr(), ()).is_none() {
            self.tshapes[slot] += 1;
        }
        let id = self.nodes.len();
        self.by_type[slot].push(id);
        let number = self.by_type[slot].len();
        self.nodes.push(Node { shape: s.clone(), kind, number, children: Vec::new(), parents: Vec::new() });
        index.entry(key).or_default().push(id);
        let raw = s.tshape().unwrap().children();
        let mut children = Vec::with_capacity(raw.len());
        for c in raw.iter() {
            // TopoDS_Iterator with cumulative orientation and location.
            let located = c.moved(s.location()).composed(s.orientation());
            let ci = self.visit(&located, index, tsh);
            children.push((ci, c.orientation()));
            if !self.nodes[ci].parents.contains(&id) {
                self.nodes[ci].parents.push(id);
            }
        }
        self.nodes[id].children = children;
        id
    }

    /// The nodes of one type.
    pub fn of(&self, t: ShapeEnum) -> &[usize] {
        &self.by_type[type_slot(t)]
    }

    /// "face 3" style label.
    pub fn label(&self, i: usize) -> String {
        format!("{} {}", type_name(self.nodes[i].kind), self.nodes[i].number)
    }

    /// Ancestors of node `i` of type `t` (e.g. the faces around an edge, through its wires).
    pub fn ancestors(&self, i: usize, t: ShapeEnum, out: &mut Vec<usize>) {
        let mut stack = self.nodes[i].parents.clone();
        let mut seen = std::collections::HashSet::new();
        while let Some(p) = stack.pop() {
            if !seen.insert(p) {
                continue;
            }
            if self.nodes[p].kind == t {
                if !out.contains(&p) {
                    out.push(p);
                }
                continue;
            }
            stack.extend(self.nodes[p].parents.iter().copied());
        }
    }

    /// Descendants of node `i` of type `t`.
    pub fn descendants(&self, i: usize, t: ShapeEnum, out: &mut Vec<usize>) {
        let mut stack = vec![i];
        let mut seen = std::collections::HashSet::new();
        while let Some(p) = stack.pop() {
            if !seen.insert(p) {
                continue;
            }
            for &(c, _) in &self.nodes[p].children {
                if self.nodes[c].kind == t {
                    if !out.contains(&c) {
                        out.push(c);
                    }
                } else {
                    stack.push(c);
                }
            }
        }
    }
}
