//! BRepCheck_Result: the status lists of one sub-shape, on its own and in each context shape.
//!
//! Port of BRepCheck_Result.hxx/.cxx. OCCT keeps the lists in an NCollection_DataMap keyed by
//! TopTools_ShapeMapHasher (IsSame): the shape's own list under the shape itself, one list per context shape. The map
//! iterates in bucket order, which follows TShape addresses; nothing in BRepCheck depends on that order (every lookup
//! is by key), so [`StatusMap`] keeps insertion order.

use crate::status::{add, Status};
use occt_topo::Shape;

/// The DataMap<Shape, List<Status>> of a result, keyed by IsSame, in insertion order.
#[derive(Clone, Debug, Default)]
pub struct StatusMap {
    entries: Vec<(Shape, Vec<Status>)>,
}

impl StatusMap {
    fn position(&self, s: &Shape) -> Option<usize> {
        self.entries.iter().position(|(k, _)| k.is_same(s))
    }
    pub fn is_bound(&self, s: &Shape) -> bool {
        self.position(s).is_some()
    }
    pub fn find(&self, s: &Shape) -> Option<&Vec<Status>> {
        self.position(s).map(|i| &self.entries[i].1)
    }
    pub fn find_mut(&mut self, s: &Shape) -> Option<&mut Vec<Status>> {
        self.position(s).map(move |i| &mut self.entries[i].1)
    }
    /// Bound(S, new list): the existing list when S is bound already, else a new empty one.
    pub fn bound(&mut self, s: &Shape) -> &mut Vec<Status> {
        let i = match self.position(s) {
            Some(i) => i,
            None => {
                self.entries.push((s.clone(), Vec::new()));
                self.entries.len() - 1
            }
        };
        &mut self.entries[i].1
    }
    pub fn clear(&mut self) {
        self.entries.clear();
    }
    pub fn iter(&self) -> impl Iterator<Item = (&Shape, &Vec<Status>)> {
        self.entries.iter().map(|(k, v)| (k, v))
    }
    pub fn len(&self) -> usize {
        self.entries.len()
    }
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
}

/// The state BRepCheck_Result holds for every kind of result.
#[derive(Clone, Debug, Default)]
pub struct ResultBase {
    pub(crate) shape: Shape,
    pub(crate) min: bool,
    pub(crate) blind: bool,
    pub(crate) map: StatusMap,
}

impl ResultBase {
    /// The first half of BRepCheck_Result::Init(S) (the caller then runs its Minimum).
    pub(crate) fn init(&mut self, s: &Shape) {
        self.shape = s.clone();
        self.min = false;
        self.blind = false;
        self.map.clear();
    }

    /// The checked shape.
    pub fn shape(&self) -> &Shape {
        &self.shape
    }
    /// Status(): the shape's own list.
    pub fn status(&self) -> &[Status] {
        self.map.find(&self.shape).map(|v| v.as_slice()).unwrap_or(&[])
    }
    pub(crate) fn own_mut(&mut self) -> &mut Vec<Status> {
        let s = self.shape.clone();
        self.map.bound(&s)
    }
    pub fn is_minimum(&self) -> bool {
        self.min
    }
    pub fn is_blind(&self) -> bool {
        self.blind
    }
    /// IsStatusOnShape(S)
    pub fn is_status_on_shape(&self, s: &Shape) -> bool {
        self.map.is_bound(s)
    }
    /// StatusOnShape(S): the list for S (its own list when S is the shape).
    pub fn status_on_shape(&self, s: &Shape) -> Option<&[Status]> {
        self.map.find(s).map(|v| v.as_slice())
    }
    /// The context shapes and their lists: what InitContextIterator / MoreShapeInContext / ContextualShape /
    /// StatusOnShape / NextShapeInContext walk (the shape's own entry skipped).
    pub fn contexts(&self) -> impl Iterator<Item = (&Shape, &[Status])> {
        let me = self.shape.clone();
        self.map.iter().filter(move |(k, _)| !k.is_same(&me)).map(|(k, v)| (k, v.as_slice()))
    }
    /// The whole map, own entry included.
    pub fn status_map(&self) -> &StatusMap {
        &self.map
    }
    /// SetFailStatus(S): CheckFail in S's list (bound when missing).
    pub fn set_fail_status(&mut self, s: &Shape) {
        add(self.map.bound(s), Status::CheckFail);
    }
}
