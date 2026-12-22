//! TopExp (ModelingData/TKBRep/TopExp): TopExp_Explorer and the TopExp package functions (MapShapes,
//! MapShapesAndAncestors, MapShapesAndUniqueAncestors, FirstVertex, LastVertex, Vertices, CommonVertex).

use crate::top_abs::{Orientation, ShapeEnum};
use crate::top_tools::{IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, MapOfShape};
use crate::topods::{Edge, Iterator as TIterator, Shape, Vertex, Wire};

const INLINE_DEPTH: usize = 5;

/// TopExp_Explorer: depth-first visit of the sub-shapes of type `to_find`, not entering shapes of type `to_avoid`
/// (`ShapeEnum::Shape` = avoid nothing). Every occurrence is visited (a box gives 48 edges, each shared edge twice),
/// with orientations and locations composed down the path, in OCCT's order.
pub struct Explorer {
    inline: [Option<TIterator>; INLINE_DEPTH],
    inline_len: usize,
    overflow: Vec<TIterator>,
    shape: Shape,
    to_find: ShapeEnum,
    to_avoid: ShapeEnum,
    has_more: bool,
}

impl Default for Explorer {
    fn default() -> Self {
        Explorer {
            inline: [const { None }; INLINE_DEPTH],
            inline_len: 0,
            overflow: Vec::new(),
            shape: Shape::default(),
            to_find: ShapeEnum::Shape,
            to_avoid: ShapeEnum::Shape,
            has_more: false,
        }
    }
}

impl Explorer {
    #[inline]
    fn stack_is_empty(&self) -> bool {
        self.inline_len == 0
    }
    #[inline]
    fn stack_push(&mut self, it: TIterator) {
        if self.inline_len < INLINE_DEPTH {
            self.inline[self.inline_len] = Some(it);
            self.inline_len += 1;
        } else {
            self.overflow.push(it);
        }
    }
    #[inline]
    fn stack_pop(&mut self) {
        if !self.overflow.is_empty() {
            self.overflow.pop();
        } else if self.inline_len > 0 {
            self.inline_len -= 1;
            self.inline[self.inline_len] = None;
        }
    }
    #[inline]
    fn stack_last(&self) -> Option<&TIterator> {
        if !self.overflow.is_empty() {
            self.overflow.last()
        } else if self.inline_len > 0 {
            self.inline[self.inline_len - 1].as_ref()
        } else {
            None
        }
    }
    #[inline]
    fn stack_last_mut(&mut self) -> Option<&mut TIterator> {
        if !self.overflow.is_empty() {
            self.overflow.last_mut()
        } else if self.inline_len > 0 {
            self.inline[self.inline_len - 1].as_mut()
        } else {
            None
        }
    }
    /// TopExp_Explorer(S, ToFind, ToAvoid)
    pub fn new(s: &Shape, to_find: ShapeEnum, to_avoid: ShapeEnum) -> Explorer {
        let mut e = Explorer::default();
        e.init(s, to_find, to_avoid);
        e
    }
    /// TopExp_Explorer(S, ToFind) (avoid nothing).
    #[inline]
    pub fn find(s: &Shape, to_find: ShapeEnum) -> Explorer {
        Explorer::new(s, to_find, ShapeEnum::Shape)
    }
    /// TopExp_Explorer::Init
    pub fn init(&mut self, s: &Shape, to_find: ShapeEnum, to_avoid: ShapeEnum) {
        self.clear();
        self.shape = s.clone();
        self.to_find = to_find;
        self.to_avoid = to_avoid;
        if s.is_null() {
            self.has_more = false;
            return;
        }
        if to_find == ShapeEnum::Shape {
            self.has_more = false;
        } else {
            let ty = s.shape_type();
            if ty > to_find {
                self.has_more = false;
            } else if ty != to_find {
                self.has_more = true;
                self.next();
            } else {
                self.has_more = true;
            }
        }
    }
    /// TopExp_Explorer::More
    #[inline]
    pub fn more(&self) -> bool {
        self.has_more
    }
    /// TopExp_Explorer::Next
    pub fn next(&mut self) {
        let (to_find, to_avoid) = (self.to_find, self.to_avoid);
        let avoid = |ty: ShapeEnum| to_avoid != ShapeEnum::Shape && to_avoid == ty;
        if self.stack_is_empty() {
            let ty = self.shape.shape_type();
            if ty == to_find || avoid(ty) {
                self.has_more = false;
                return;
            }
            self.stack_push(TIterator::of(&self.shape));
        } else {
            self.stack_last_mut().unwrap().next();
        }
        loop {
            let top = self.stack_last_mut().unwrap();
            if top.more() {
                let ty = top.value().shape_type();
                if ty == to_find {
                    self.has_more = true;
                    return;
                } else if to_find > ty && !avoid(ty) {
                    let it = TIterator::of(top.value());
                    self.stack_push(it);
                } else {
                    top.next();
                }
            } else {
                self.stack_pop();
                match self.stack_last_mut() {
                    None => break,
                    Some(t) => t.next(),
                }
            }
        }
        self.has_more = false;
    }
    /// TopExp_Explorer::Current / Value
    #[inline]
    pub fn current(&self) -> &Shape {
        match self.stack_last() {
            None => &self.shape,
            Some(t) => t.value(),
        }
    }
    #[inline]
    pub fn value(&self) -> &Shape {
        self.current()
    }
    /// TopExp_Explorer::ReInit
    pub fn reinit(&mut self) {
        let s = self.shape.clone();
        self.init(&s, self.to_find, self.to_avoid);
    }
    /// TopExp_Explorer::ExploredShape
    #[inline]
    pub fn explored_shape(&self) -> &Shape {
        &self.shape
    }
    /// TopExp_Explorer::Depth
    #[inline]
    pub fn depth(&self) -> usize {
        self.inline_len + self.overflow.len()
    }
    /// TopExp_Explorer::Clear
    pub fn clear(&mut self) {
        for slot in &mut self.inline[..self.inline_len] {
            *slot = None;
        }
        self.inline_len = 0;
        self.overflow.clear();
        self.has_more = false;
    }
}

impl std::iter::Iterator for Explorer {
    type Item = Shape;
    fn next(&mut self) -> Option<Shape> {
        if !self.has_more {
            return None;
        }
        let v = self.current().clone();
        Explorer::next(self);
        Some(v)
    }
}

/// TopExp::MapShapes(S, T, M): every sub-shape of type `t`, in explorer order, by IsSame.
pub fn map_shapes(s: &Shape, t: ShapeEnum, m: &mut IndexedMapOfShape) {
    let mut ex = Explorer::find(s, t);
    while ex.more() {
        m.add(ex.current());
        ex.next();
    }
}

/// TopExp::MapShapes(S, M, cumOri, cumLoc): `s` and all its sub-shapes, pre-order. The recursion below the first
/// level uses the default cumOri = cumLoc = true, as OCCT's does.
pub fn map_shapes_all(s: &Shape, m: &mut IndexedMapOfShape, cum_ori: bool, cum_loc: bool) {
    m.add(s);
    let mut it = TIterator::new(s, cum_ori, cum_loc);
    while it.more() {
        map_shapes_all(it.value(), m, true, true);
        it.next();
    }
}

/// TopExp::MapShapes(S, M, cumOri, cumLoc) into a NCollection_Map.
pub fn map_shapes_set(s: &Shape, m: &mut MapOfShape, cum_ori: bool, cum_loc: bool) {
    m.add(s);
    let mut it = TIterator::new(s, cum_ori, cum_loc);
    while it.more() {
        map_shapes_set(it.value(), m, true, true);
        it.next();
    }
}

/// TopExp::MapShapesAndAncestors(S, TS, TA, M): for every sub-shape of type `ts`, the list of its ancestors of type
/// `ta` (an ancestor appears once per occurrence of the sub-shape in it, so a seam edge lists its face twice).
/// Sub-shapes of type `ts` outside any `ta` are added with an empty list.
pub fn map_shapes_and_ancestors(s: &Shape, ts: ShapeEnum, ta: ShapeEnum, m: &mut IndexedDataMapOfShapeListOfShape) {
    let mut exa = Explorer::find(s, ta);
    while exa.more() {
        let anc = exa.current();
        let mut exs = Explorer::find(anc, ts);
        while exs.more() {
            let mut index = m.find_index(exs.current());
            if index == 0 {
                index = m.add(exs.current(), Vec::new());
            }
            m.change_from_index(index).push(anc.clone());
            exs.next();
        }
        exa.next();
    }
    let mut ex = Explorer::new(s, ts, ta);
    while ex.more() {
        if m.find_index(ex.current()) == 0 {
            m.add(ex.current(), Vec::new());
        }
        ex.next();
    }
}

/// TopExp::MapShapesAndUniqueAncestors: as `map_shapes_and_ancestors`, but each ancestor at most once per
/// sub-shape (compared with IsEqual when `use_orientation`, IsSame otherwise).
pub fn map_shapes_and_unique_ancestors(
    s: &Shape,
    ts: ShapeEnum,
    ta: ShapeEnum,
    m: &mut IndexedDataMapOfShapeListOfShape,
    use_orientation: bool,
) {
    let mut exa = Explorer::find(s, ta);
    while exa.more() {
        let anc = exa.current();
        let mut exs = Explorer::find(anc, ts);
        while exs.more() {
            let mut index = m.find_index(exs.current());
            if index == 0 {
                index = m.add(exs.current(), Vec::new());
            }
            let list = m.change_from_index(index);
            let found = list.iter().any(|x| if use_orientation { anc.is_equal(x) } else { anc.is_same(x) });
            if !found {
                list.push(anc.clone());
            }
            exs.next();
        }
        exa.next();
    }
    let mut ex = Explorer::new(s, ts, ta);
    while ex.more() {
        if m.find_index(ex.current()) == 0 {
            m.add(ex.current(), Vec::new());
        }
        ex.next();
    }
}

/// TopExp::FirstVertex: the first FORWARD vertex child (orientation composed with the edge's when `cum_ori`), or a
/// null vertex.
pub fn first_vertex(e: &Edge, cum_ori: bool) -> Vertex {
    let mut it = TIterator::new(e, cum_ori, true);
    while it.more() {
        if it.value().orientation() == Orientation::Forward {
            return Vertex::from_shape_unchecked(it.value().clone());
        }
        it.next();
    }
    Vertex::default()
}

/// TopExp::LastVertex: the first REVERSED vertex child, or a null vertex.
pub fn last_vertex(e: &Edge, cum_ori: bool) -> Vertex {
    let mut it = TIterator::new(e, cum_ori, true);
    while it.more() {
        if it.value().orientation() == Orientation::Reversed {
            return Vertex::from_shape_unchecked(it.value().clone());
        }
        it.next();
    }
    Vertex::default()
}

/// TopExp::Vertices(Edge): (first, last) = the last FORWARD and the last REVERSED vertex children (null if none).
pub fn vertices(e: &Edge, cum_ori: bool) -> (Vertex, Vertex) {
    let (mut vf, mut vl) = (Vertex::default(), Vertex::default());
    let mut it = TIterator::new(e, cum_ori, true);
    while it.more() {
        let v = it.value();
        match v.orientation() {
            Orientation::Forward => vf = Vertex::from_shape_unchecked(v.clone()),
            Orientation::Reversed => vl = Vertex::from_shape_unchecked(v.clone()),
            _ => {}
        }
        it.next();
    }
    (vf, vl)
}

/// TopExp::Vertices(Wire): the two free ends of an open wire (FORWARD = first, REVERSED = last), or for a closed
/// wire the last edge's end vertex as both. OCCT scans a NCollection_Map, whose order depends on addresses; the
/// result only depends on it for degenerate wires with two ends of the same orientation, where the port takes the
/// first in insertion order.
pub fn wire_vertices(w: &Wire) -> (Vertex, Vertex) {
    let mut vmap = MapOfShape::new();
    let mut v2 = Vertex::default();
    let mut it = TIterator::of(w);
    while it.more() {
        let e = Edge::from_shape_unchecked(it.value().clone());
        let mut v1;
        if e.orientation() == Orientation::Reversed {
            (v2, v1) = vertices(&e, false);
        } else {
            (v1, v2) = vertices(&e, false);
        }
        v1.set_orientation(Orientation::Forward);
        v2.set_orientation(Orientation::Reversed);
        if !vmap.add(&v1) {
            vmap.remove(&v1);
        }
        if !vmap.add(&v2) {
            vmap.remove(&v2);
        }
        it.next();
    }
    if vmap.is_empty() {
        (v2.oriented(Orientation::Forward), v2.oriented(Orientation::Reversed))
    } else if vmap.extent() == 2 {
        let f = vmap.iter().find(|k| k.orientation() == Orientation::Forward).cloned().unwrap_or_default();
        let l = vmap.iter().find(|k| k.orientation() == Orientation::Reversed).cloned().unwrap_or_default();
        (Vertex::from_shape_unchecked(f), Vertex::from_shape_unchecked(l))
    } else {
        (Vertex::default(), Vertex::default())
    }
}

/// TopExp::CommonVertex: a vertex shared (IsSame) by the two edges, first vertex of `e1` preferred.
pub fn common_vertex(e1: &Edge, e2: &Edge) -> Option<Vertex> {
    let (f1, l1) = vertices(e1, false);
    let (f2, l2) = vertices(e2, false);
    if f1.is_same(&f2) || f1.is_same(&l2) {
        return Some(f1);
    }
    if l1.is_same(&f2) || l1.is_same(&l2) {
        return Some(l1);
    }
    None
}
