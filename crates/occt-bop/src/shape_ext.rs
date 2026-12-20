//! Internal shape helpers and deterministic map keys for `occt-bop`.
//!
//! Mirrors `TopTools_ShapeMapHasher` (ignores orientation) and
//! `NCollection_Map<TopoDS_Shape>` (checks orientation via `IsEqual`),
//! plus `TopExp::MapShapes*` insertion-order indexed maps.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};
use std::hash::{Hash, Hasher};

use occt_topo::{
    Compound, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Shell, Solid, Vertex, Wire,
};

/// Extension trait for downcasting and querying `occt_topo::Shape`.
#[allow(dead_code)]
pub(crate) trait ShapeExt {
    fn as_vertex(&self) -> Option<Vertex>;
    fn as_edge(&self) -> Option<Edge>;
    fn as_wire(&self) -> Option<Wire>;
    fn as_face(&self) -> Option<Face>;
    fn as_shell(&self) -> Option<Shell>;
    fn as_solid(&self) -> Option<Solid>;
    fn as_compound(&self) -> Option<Compound>;
    fn children(&self, cum_ori: bool, cum_loc: bool) -> Vec<Shape>;
    fn reversed_shape(&self) -> Shape;
    fn oriented_shape(&self, ori: Orientation) -> Shape;
    fn hash_same<H: Hasher>(&self, state: &mut H);
    fn hash_equal<H: Hasher>(&self, state: &mut H);
}

impl ShapeExt for Shape {
    #[inline]
    fn as_vertex(&self) -> Option<Vertex> {
        Vertex::try_from(self.clone()).ok()
    }
    #[inline]
    fn as_edge(&self) -> Option<Edge> {
        Edge::try_from(self.clone()).ok()
    }
    #[inline]
    fn as_wire(&self) -> Option<Wire> {
        Wire::try_from(self.clone()).ok()
    }
    #[inline]
    fn as_face(&self) -> Option<Face> {
        Face::try_from(self.clone()).ok()
    }
    #[inline]
    fn as_shell(&self) -> Option<Shell> {
        Shell::try_from(self.clone()).ok()
    }
    #[inline]
    fn as_solid(&self) -> Option<Solid> {
        Solid::try_from(self.clone()).ok()
    }
    #[inline]
    fn as_compound(&self) -> Option<Compound> {
        Compound::try_from(self.clone()).ok()
    }
    #[inline]
    fn children(&self, cum_ori: bool, cum_loc: bool) -> Vec<Shape> {
        let mut out = Vec::new();
        let mut it = occt_topo::topods::Iterator::new(self, cum_ori, cum_loc);
        while it.more() {
            out.push(it.value().clone());
            it.next();
        }
        out
    }
    #[inline]
    fn reversed_shape(&self) -> Shape {
        let mut s = self.clone();
        s.reverse();
        s
    }
    #[inline]
    fn oriented_shape(&self, ori: Orientation) -> Shape {
        let mut s = self.clone();
        s.set_orientation(ori);
        s
    }
    #[inline]
    fn hash_same<H: Hasher>(&self, state: &mut H) {
        state.write_u64(self.hash_code());
    }
    #[inline]
    fn hash_equal<H: Hasher>(&self, state: &mut H) {
        let o = match self.orientation() {
            Orientation::Forward => 0u8,
            Orientation::Reversed => 1u8,
            Orientation::Internal => 2u8,
            Orientation::External => 3u8,
        };
        state.write_u64(self.hash_code());
        state.write_u8(o);
    }
}

/// Key comparing `Shape` by `is_same` (ignores orientation), matching `TopTools_ShapeMapHasher`.
#[derive(Clone, Debug)]
pub struct ShapeKey(pub Shape);

impl PartialEq for ShapeKey {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.0.is_same(&other.0)
    }
}
impl Eq for ShapeKey {}
impl Hash for ShapeKey {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.0.hash_same(state);
    }
}

/// Key comparing `Shape` by `is_equal` (includes orientation).
#[derive(Clone, Debug)]
pub struct OrientedShapeKey(pub Shape);

impl PartialEq for OrientedShapeKey {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.0.is_equal(&other.0)
    }
}
impl Eq for OrientedShapeKey {}
impl Hash for OrientedShapeKey {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.0.hash_equal(state);
    }
}

/// Insertion-order indexed map keyed by `K` (mirrors OCCT `NCollection_IndexedDataMap`).
#[derive(Clone, Debug)]
pub struct IndexedDataMap<K, V> {
    items: Vec<(K, V)>,
    index: HashMap<K, usize>,
}

impl<K: Eq + Hash + Clone, V> Default for IndexedDataMap<K, V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K: Eq + Hash + Clone, V> IndexedDataMap<K, V> {
    pub fn new() -> Self {
        Self {
            items: Vec::new(),
            index: HashMap::new(),
        }
    }

    pub fn clear(&mut self) {
        self.items.clear();
        self.index.clear();
    }

    pub fn len(&self) -> usize {
        self.items.len()
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    pub fn contains_key(&self, k: &K) -> bool {
        self.index.contains_key(k)
    }

    pub fn find_index(&self, k: &K) -> Option<usize> {
        self.index.get(k).copied()
    }

    /// Inserts `(k, v)` if absent, or returns existing 0-based index without overwriting.
    pub fn add(&mut self, k: K, v: V) -> usize {
        if let Some(&i) = self.index.get(&k) {
            i
        } else {
            let i = self.items.len();
            self.index.insert(k.clone(), i);
            self.items.push((k, v));
            i
        }
    }

    pub fn entry_or_default(&mut self, k: K) -> &mut V
    where
        V: Default,
    {
        let i = if let Some(&i) = self.index.get(&k) {
            i
        } else {
            let i = self.items.len();
            self.index.insert(k.clone(), i);
            self.items.push((k, V::default()));
            i
        };
        &mut self.items[i].1
    }

    pub fn get(&self, k: &K) -> Option<&V> {
        self.index.get(k).map(|&i| &self.items[i].1)
    }

    pub fn get_mut(&mut self, k: &K) -> Option<&mut V> {
        self.index.get(k).copied().map(|i| &mut self.items[i].1)
    }

    pub fn get_index(&self, i: usize) -> Option<(&K, &V)> {
        self.items.get(i).map(|(k, v)| (k, v))
    }

    pub fn get_index_mut(&mut self, i: usize) -> Option<(&K, &mut V)> {
        self.items.get_mut(i).map(|(k, v)| (&*k, v))
    }

    pub fn iter(&self) -> impl Iterator<Item = (&K, &V)> {
        self.items.iter().map(|(k, v)| (k, v))
    }

    pub fn keys(&self) -> impl Iterator<Item = &K> {
        self.items.iter().map(|(k, _)| k)
    }
}

/// Insertion-order indexed set keyed by `K` (mirrors OCCT `NCollection_IndexedMap`).
#[derive(Clone, Debug)]
pub struct IndexedSet<K> {
    items: Vec<K>,
    index: HashMap<K, usize>,
}

impl<K: Eq + Hash + Clone> Default for IndexedSet<K> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K: Eq + Hash + Clone> IndexedSet<K> {
    pub fn new() -> Self {
        Self {
            items: Vec::new(),
            index: HashMap::new(),
        }
    }

    pub fn clear(&mut self) {
        self.items.clear();
        self.index.clear();
    }

    pub fn len(&self) -> usize {
        self.items.len()
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    pub fn contains(&self, k: &K) -> bool {
        self.index.contains_key(k)
    }

    pub fn find_index(&self, k: &K) -> Option<usize> {
        self.index.get(k).copied()
    }

    pub fn add(&mut self, k: K) -> usize {
        if let Some(&i) = self.index.get(&k) {
            i
        } else {
            let i = self.items.len();
            self.index.insert(k.clone(), i);
            self.items.push(k);
            i
        }
    }

    pub fn get(&self, i: usize) -> &K {
        &self.items[i]
    }

    pub fn as_slice(&self) -> &[K] {
        &self.items
    }

    pub fn iter(&self) -> std::slice::Iter<'_, K> {
        self.items.iter()
    }
}

/// Mirrors `TopExp::MapShapes(s, t, map)` with `ShapeKey` (same-shape equality).
pub(crate) fn map_shapes_type(s: &Shape, t: ShapeEnum, map: &mut IndexedSet<ShapeKey>) {
    let mut exp = Explorer::find(s, t);
    while exp.more() {
        map.add(ShapeKey(exp.current().clone()));
        exp.next();
    }
}

/// Mirrors `TopExp::MapShapes(s, t, map)` with `OrientedShapeKey` (equal-shape equality).
#[allow(dead_code)]
pub(crate) fn map_shapes_type_oriented(
    s: &Shape,
    t: ShapeEnum,
    map: &mut IndexedSet<OrientedShapeKey>,
) {
    let mut exp = Explorer::find(s, t);
    while exp.more() {
        map.add(OrientedShapeKey(exp.current().clone()));
        exp.next();
    }
}

/// Mirrors `TopExp::MapShapes(s, map)` (all sub-shapes recursively) with `HashSet<ShapeKey>`.
pub(crate) fn map_all_shapes(s: &Shape, map: &mut HashSet<ShapeKey>) {
    if s.is_null() {
        return;
    }
    if map.insert(ShapeKey(s.clone())) {
        let mut it = occt_topo::topods::Iterator::new(s, true, true);
        while it.more() {
            map_all_shapes(it.value(), map);
            it.next();
        }
    }
}

/// Mirrors `TopExp::MapShapesAndAncestors(s, ts, ta, map)` using `ShapeKey`.
pub(crate) fn map_shapes_and_ancestors(
    s: &Shape,
    ts: ShapeEnum,
    ta: ShapeEnum,
    map: &mut IndexedDataMap<ShapeKey, Vec<Shape>>,
) {
    let mut exp_a = Explorer::find(s, ta);
    while exp_a.more() {
        let anc = exp_a.current();
        let mut exp_s = Explorer::find(anc, ts);
        while exp_s.more() {
            let sub = exp_s.current();
            map.entry_or_default(ShapeKey(sub.clone()))
                .push(anc.clone());
            exp_s.next();
        }
        exp_a.next();
    }
    // Insert isolated sub-shapes not belonging to any ancestor `ta` (matching TopExp::MapShapesAndAncestors).
    let mut exp_s = Explorer::new(s, ts, ta);
    while exp_s.more() {
        map.entry_or_default(ShapeKey(exp_s.current().clone()));
        exp_s.next();
    }
}

/// Mirrors `TopExp::MapShapesAndAncestors` preserving ancestor duplicates? No, same as OCCT
/// `TopExp::MapShapesAndAncestors` (which appends each occurrence). For `UniqueAncestors`:
#[allow(dead_code)]
pub(crate) fn map_shapes_and_unique_ancestors(
    s: &Shape,
    ts: ShapeEnum,
    ta: ShapeEnum,
    map: &mut IndexedDataMap<ShapeKey, Vec<Shape>>,
) {
    let mut exp_a = Explorer::find(s, ta);
    while exp_a.more() {
        let anc = exp_a.current();
        let mut exp_s = Explorer::find(anc, ts);
        while exp_s.more() {
            let sub = exp_s.current();
            let list = map.entry_or_default(ShapeKey(sub.clone()));
            if !list.iter().any(|x| x.is_same(anc)) {
                list.push(anc.clone());
            }
            exp_s.next();
        }
        exp_a.next();
    }
    let mut exp_s = Explorer::new(s, ts, ta);
    while exp_s.more() {
        map.entry_or_default(ShapeKey(exp_s.current().clone()));
        exp_s.next();
    }
}

/// Mirrors `TopExp::Vertices(edge, v1, v2, cum_ori)`.
pub(crate) fn edge_vertices(edge: &Edge, cum_ori: bool) -> (Option<Vertex>, Option<Vertex>) {
    let mut v1 = None;
    let mut v2 = None;
    let mut it = occt_topo::topods::Iterator::new(edge.as_shape(), cum_ori, false);
    while it.more() {
        let s = it.value();
        if let Some(v) = s.as_vertex() {
            match s.orientation() {
                Orientation::Forward => v1 = Some(v),
                Orientation::Reversed => v2 = Some(v),
                _ => {}
            }
        }
        it.next();
    }
    (v1, v2)
}

/// Mirrors `TopExp::FirstVertex(edge, false)`.
pub(crate) fn first_vertex(edge: &Edge) -> Option<Vertex> {
    edge_vertices(edge, false).0
}

/// Local `BOPTools_Set` matching OCCT `BOPTools_Set.cxx:176` (`TopTools_ShapeMapHasher`,
/// ignoring orientation) — works around `occt-bopds::boptools::ShapeSet` hashing orientation.
#[derive(Clone, Debug)]
pub(crate) struct LocalShapeSet {
    shapes: Vec<Shape>,
    shape: Option<Shape>,
    nb_shapes: usize,
    sum: usize,
    upper: usize,
}

impl LocalShapeSet {
    pub fn new() -> Self {
        Self {
            shapes: Vec::new(),
            shape: None,
            nb_shapes: 0,
            sum: 0,
            upper: 432_123,
        }
    }

    pub fn shape(&self) -> Option<&Shape> {
        self.shape.as_ref()
    }

    pub fn add(&mut self, s: &Shape, shape_type: ShapeEnum) {
        self.shape = Some(s.clone());
        self.shapes.clear();
        self.nb_shapes = 0;
        self.sum = 0;

        let mut exp = Explorer::find(s, shape_type);
        while exp.more() {
            let sx = exp.current();
            if shape_type == ShapeEnum::Edge {
                if let Some(ex) = sx.as_edge() {
                    if occt_topo::brep::tool::degenerated(&ex) {
                        exp.next();
                        continue;
                    }
                }
            }
            if sx.orientation() == Orientation::Internal {
                self.shapes.push(sx.oriented_shape(Orientation::Forward));
                self.shapes.push(sx.oriented_shape(Orientation::Reversed));
            } else {
                self.shapes.push(sx.clone());
            }
            exp.next();
        }

        self.nb_shapes = self.shapes.len();
        if self.nb_shapes == 0 {
            return;
        }
        let thresh = usize::MAX / self.nb_shapes;
        for sx in &self.shapes {
            let id = (sx.hash_code() as usize) % self.upper + 1;
            let id_n = if id > thresh { id % thresh } else { id };
            self.sum = self.sum.wrapping_add(id_n);
        }
    }
}

impl PartialEq for LocalShapeSet {
    fn eq(&self, other: &Self) -> bool {
        if other.nb_shapes != self.nb_shapes {
            return false;
        }
        let m1: HashSet<ShapeKey> = self.shapes.iter().map(|s| ShapeKey(s.clone())).collect();
        other.shapes.iter().all(|s| m1.contains(&ShapeKey(s.clone())))
    }
}
impl Eq for LocalShapeSet {}
impl Hash for LocalShapeSet {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.sum.hash(state);
    }
}
