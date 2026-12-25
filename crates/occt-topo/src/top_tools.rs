//! TopTools maps keyed by shape identity: TopTools_ShapeMapHasher with NCollection_IndexedMap
//! (TopTools_IndexedMapOfShape), NCollection_IndexedDataMap (TopTools_IndexedDataMapOfShapeListOfShape),
//! NCollection_Map (TopTools_MapOfShape).
//!
//! Keys are compared with `Shape::is_same` (same TShape and location; the orientation is ignored), as
//! TopTools_ShapeMapHasher does. Indices are 1-based like OCCT's and follow insertion order, which is what
//! algorithms rely on. `MapOfShape` iterates in insertion order too; OCCT's NCollection_Map iterates in bucket order,
//! which depends on TShape addresses and so differs from run to run: no OCCT result can depend on it reproducibly.
//!
//! The table is open addressing with linear probing over 32-bit indices into a dense vector of keys, so lookups touch
//! one small array and the keys stay contiguous.

use crate::topods::Shape;

#[derive(Clone, Default)]
struct Table {
    /// 0 = empty, otherwise index + 1 into the dense key vector.
    slots: Vec<u32>,
    mask: usize,
}

impl Table {
    #[inline]
    fn find(&self, keys: &[Shape], k: &Shape, h: u64) -> Option<usize> {
        if self.slots.is_empty() {
            return None;
        }
        let mut i = (h as usize) & self.mask;
        loop {
            let s = self.slots[i];
            if s == 0 {
                return None;
            }
            let idx = (s - 1) as usize;
            if keys[idx].is_same(k) {
                return Some(idx);
            }
            i = (i + 1) & self.mask;
        }
    }
    #[inline]
    fn slot_for_insert(&self, h: u64) -> usize {
        let mut i = (h as usize) & self.mask;
        while self.slots[i] != 0 {
            i = (i + 1) & self.mask;
        }
        i
    }
    fn grow_if_needed(&mut self, keys: &[Shape]) {
        let n = keys.len() + 1;
        if self.slots.is_empty() || n * 4 > self.slots.len() * 3 {
            let cap = (n * 2).next_power_of_two().max(16);
            self.slots = vec![0; cap];
            self.mask = cap - 1;
            for (idx, k) in keys.iter().enumerate() {
                let i = self.slot_for_insert(k.hash_code());
                self.slots[i] = idx as u32 + 1;
            }
        }
    }
    fn reserve(&mut self, keys: &[Shape], n: usize) {
        let need = (n * 4).div_ceil(3) + 1;
        if self.slots.len() < need {
            let cap = need.next_power_of_two().max(16);
            self.slots = vec![0; cap];
            self.mask = cap - 1;
            for (idx, k) in keys.iter().enumerate() {
                let i = self.slot_for_insert(k.hash_code());
                self.slots[i] = idx as u32 + 1;
            }
        }
    }
    /// The slot that holds dense index `idx`, whose key is `k`.
    #[inline]
    fn slot_of(&self, k: &Shape, idx: usize) -> usize {
        let want = idx as u32 + 1;
        let mut i = (k.hash_code() as usize) & self.mask;
        while self.slots[i] != want {
            debug_assert!(self.slots[i] != 0, "TopTools map: a key is missing from its table");
            i = (i + 1) & self.mask;
        }
        i
    }
    /// Empties slot `hole` and closes the gap the way linear probing needs (Knuth's algorithm R): each later slot of
    /// the same run whose home is not cyclically in (hole, slot] moves back into the hole. Every key stays reachable
    /// from its home without tombstones, in time proportional to the run, not to the map.
    fn erase_slot(&mut self, keys: &[Shape], mut hole: usize) {
        self.slots[hole] = 0;
        let mut j = hole;
        loop {
            j = (j + 1) & self.mask;
            let s = self.slots[j];
            if s == 0 {
                return;
            }
            let home = (keys[(s - 1) as usize].hash_code() as usize) & self.mask;
            // Does `home` lie cyclically in (hole, j]? Then this entry may not move before its home.
            let stays = if hole <= j { hole < home && home <= j } else { hole < home || home <= j };
            if !stays {
                self.slots[hole] = s;
                self.slots[j] = 0;
                hole = j;
            }
        }
    }
    /// Takes dense index `i` (0-based) out of the table, with the last key (index n - 1) taking its place, as the
    /// callers then do in the dense vector: OCCT's swap in RemoveFromIndex. `keys` is the dense vector before the swap.
    fn remove_swapping_last(&mut self, keys: &[Shape], i: usize) {
        let last = keys.len() - 1;
        let hole = self.slot_of(&keys[i], i);
        self.erase_slot(keys, hole);
        if i != last {
            let s = self.slot_of(&keys[last], last);
            self.slots[s] = i as u32 + 1;
        }
    }
}

/// NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> (TopTools_IndexedMapOfShape).
#[derive(Clone, Default)]
pub struct IndexedMapOfShape {
    keys: Vec<Shape>,
    table: Table,
}

impl IndexedMapOfShape {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn with_capacity(n: usize) -> Self {
        let mut m = Self { keys: Vec::with_capacity(n), table: Table::default() };
        m.table.reserve(&m.keys, n);
        m
    }
    /// NCollection_IndexedMap::Add: the 1-based index of the key, added at the end if new. A key already there keeps
    /// the shape first added (with its orientation).
    pub fn add(&mut self, k: &Shape) -> usize {
        let h = k.hash_code();
        if let Some(i) = self.table.find(&self.keys, k, h) {
            return i + 1;
        }
        self.table.grow_if_needed(&self.keys);
        let i = self.table.slot_for_insert(h);
        self.keys.push(k.clone());
        self.table.slots[i] = self.keys.len() as u32;
        self.keys.len()
    }
    /// NCollection_IndexedMap::FindIndex: 1-based, 0 when absent.
    #[inline]
    pub fn find_index(&self, k: &Shape) -> usize {
        self.table.find(&self.keys, k, k.hash_code()).map_or(0, |i| i + 1)
    }
    /// NCollection_IndexedMap::Contains
    #[inline]
    pub fn contains(&self, k: &Shape) -> bool {
        self.find_index(k) != 0
    }
    /// NCollection_IndexedMap::FindKey (1-based). Panics when out of range (OCCT: Standard_OutOfRange).
    #[inline]
    pub fn find_key(&self, i: usize) -> &Shape {
        &self.keys[i - 1]
    }
    /// NCollection_IndexedMap::Extent
    #[inline]
    pub fn extent(&self) -> usize {
        self.keys.len()
    }
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }
    pub fn clear(&mut self) {
        self.keys.clear();
        self.table = Table::default();
    }
    /// NCollection_IndexedMap::RemoveLast
    pub fn remove_last(&mut self) {
        if !self.keys.is_empty() {
            self.table.remove_swapping_last(&self.keys, self.keys.len() - 1);
            self.keys.pop();
        }
    }
    /// NCollection_IndexedMap::RemoveFromIndex: the last key takes the removed key's index (OCCT's swap).
    pub fn remove_from_index(&mut self, i: usize) {
        let n = self.keys.len();
        assert!(i >= 1 && i <= n, "NCollection_IndexedMap::RemoveFromIndex");
        self.table.remove_swapping_last(&self.keys, i - 1);
        self.keys.swap(i - 1, n - 1);
        self.keys.pop();
    }
    /// NCollection_IndexedMap::RemoveKey
    pub fn remove_key(&mut self, k: &Shape) -> bool {
        let i = self.find_index(k);
        if i == 0 {
            return false;
        }
        self.remove_from_index(i);
        true
    }
    /// The keys in index order (index i is at position i - 1).
    #[inline]
    pub fn keys(&self) -> &[Shape] {
        &self.keys
    }
    pub fn iter(&self) -> std::slice::Iter<'_, Shape> {
        self.keys.iter()
    }
}

impl std::ops::Index<usize> for IndexedMapOfShape {
    type Output = Shape;
    /// 1-based, like OCCT's operator().
    fn index(&self, i: usize) -> &Shape {
        self.find_key(i)
    }
}

/// NCollection_IndexedDataMap<TopoDS_Shape, V, TopTools_ShapeMapHasher> (e.g.
/// TopTools_IndexedDataMapOfShapeListOfShape with `V = Vec<Shape>`).
#[derive(Clone)]
pub struct IndexedDataMapOfShape<V> {
    keys: Vec<Shape>,
    values: Vec<V>,
    table: Table,
}

impl<V> Default for IndexedDataMapOfShape<V> {
    fn default() -> Self {
        Self { keys: Vec::new(), values: Vec::new(), table: Table::default() }
    }
}

/// TopTools_IndexedDataMapOfShapeListOfShape.
pub type IndexedDataMapOfShapeListOfShape = IndexedDataMapOfShape<Vec<Shape>>;

impl<V> IndexedDataMapOfShape<V> {
    pub fn new() -> Self {
        Self::default()
    }
    /// NCollection_IndexedDataMap::Add: the 1-based index; an existing key keeps its value (`v` is dropped).
    pub fn add(&mut self, k: &Shape, v: V) -> usize {
        let h = k.hash_code();
        if let Some(i) = self.table.find(&self.keys, k, h) {
            return i + 1;
        }
        self.table.grow_if_needed(&self.keys);
        let i = self.table.slot_for_insert(h);
        self.keys.push(k.clone());
        self.values.push(v);
        self.table.slots[i] = self.keys.len() as u32;
        self.keys.len()
    }
    /// FindIndex: 1-based, 0 when absent.
    #[inline]
    pub fn find_index(&self, k: &Shape) -> usize {
        self.table.find(&self.keys, k, k.hash_code()).map_or(0, |i| i + 1)
    }
    #[inline]
    pub fn contains(&self, k: &Shape) -> bool {
        self.find_index(k) != 0
    }
    #[inline]
    pub fn extent(&self) -> usize {
        self.keys.len()
    }
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }
    /// FindKey (1-based).
    #[inline]
    pub fn find_key(&self, i: usize) -> &Shape {
        &self.keys[i - 1]
    }
    /// FindFromIndex (1-based).
    #[inline]
    pub fn find_from_index(&self, i: usize) -> &V {
        &self.values[i - 1]
    }
    /// ChangeFromIndex (1-based).
    #[inline]
    pub fn change_from_index(&mut self, i: usize) -> &mut V {
        &mut self.values[i - 1]
    }
    /// FindFromKey / Seek.
    #[inline]
    pub fn seek(&self, k: &Shape) -> Option<&V> {
        self.table.find(&self.keys, k, k.hash_code()).map(|i| &self.values[i])
    }
    /// ChangeSeek.
    #[inline]
    pub fn change_seek(&mut self, k: &Shape) -> Option<&mut V> {
        self.table.find(&self.keys, k, k.hash_code()).map(|i| &mut self.values[i])
    }
    pub fn clear(&mut self) {
        self.keys.clear();
        self.values.clear();
        self.table = Table::default();
    }
    /// RemoveFromIndex: the last pair takes the removed index (OCCT's swap).
    pub fn remove_from_index(&mut self, i: usize) {
        let n = self.keys.len();
        assert!(i >= 1 && i <= n, "NCollection_IndexedDataMap::RemoveFromIndex");
        self.table.remove_swapping_last(&self.keys, i - 1);
        self.keys.swap(i - 1, n - 1);
        self.values.swap(i - 1, n - 1);
        self.keys.pop();
        self.values.pop();
    }
    pub fn keys(&self) -> &[Shape] {
        &self.keys
    }
    pub fn values(&self) -> &[V] {
        &self.values
    }
    pub fn iter(&self) -> impl Iterator<Item = (&Shape, &V)> {
        self.keys.iter().zip(self.values.iter())
    }
}

/// NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> (TopTools_MapOfShape): a set by IsSame. Iteration is in
/// insertion order (see the module note).
#[derive(Clone, Default)]
pub struct MapOfShape {
    inner: IndexedMapOfShape,
}

impl MapOfShape {
    pub fn new() -> Self {
        Self::default()
    }
    /// NCollection_Map::Add: true when the key was not there.
    pub fn add(&mut self, k: &Shape) -> bool {
        let n = self.inner.extent();
        self.inner.add(k) > n
    }
    #[inline]
    pub fn contains(&self, k: &Shape) -> bool {
        self.inner.contains(k)
    }
    /// NCollection_Map::Remove: true when the key was there.
    pub fn remove(&mut self, k: &Shape) -> bool {
        self.inner.remove_key(k)
    }
    #[inline]
    pub fn extent(&self) -> usize {
        self.inner.extent()
    }
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }
    pub fn clear(&mut self) {
        self.inner.clear()
    }
    pub fn iter(&self) -> std::slice::Iter<'_, Shape> {
        self.inner.iter()
    }
}
