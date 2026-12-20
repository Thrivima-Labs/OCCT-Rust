//! Port of `BOPDS_FaceInfo.{hxx,lxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::collections::{BTreeSet, HashMap};

use crate::bopds::pave_block::PaveBlockHandle;

/// Deterministic insertion-ordered set (like OCCT's `NCollection_IndexedMap`).
#[derive(Debug, Clone, Default)]
pub struct IndexedPbSet {
    items: Vec<PaveBlockHandle>,
    map: HashMap<u64, usize>,
}

impl IndexedPbSet {
    pub fn new() -> Self {
        Self::default()
    }

    #[inline]
    pub fn add(&mut self, pb: PaveBlockHandle) -> usize {
        let id = pb.id();
        if let Some(&idx) = self.map.get(&id) {
            return idx;
        }
        self.items.push(pb);
        let idx = self.items.len(); // 1-based like OCCT
        self.map.insert(id, idx);
        idx
    }

    #[inline]
    pub fn contains(&self, pb: &PaveBlockHandle) -> bool {
        self.map.contains_key(&pb.id())
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.items.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    #[inline]
    pub fn get(&self, idx_0: usize) -> &PaveBlockHandle {
        &self.items[idx_0]
    }

    #[inline]
    pub fn as_slice(&self) -> &[PaveBlockHandle] {
        &self.items
    }

    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, PaveBlockHandle> {
        self.items.iter()
    }

    pub fn remove_at(&mut self, idx_0: usize) {
        let last_idx = self.items.len() - 1;
        let removed = self.items.swap_remove(idx_0);
        self.map.remove(&removed.id());
        if idx_0 != last_idx {
            let moved_id = self.items[idx_0].id();
            self.map.insert(moved_id, idx_0 + 1);
        }
    }

    pub fn clear(&mut self) {
        self.items.clear();
        self.map.clear();
    }
}

/// Information about the state of a face (`BOPDS_FaceInfo`).
#[derive(Debug, Clone)]
pub struct FaceInfo {
    index: i32,
    pave_blocks_in: IndexedPbSet,
    vertices_in: BTreeSet<i32>,
    pave_blocks_on: IndexedPbSet,
    vertices_on: BTreeSet<i32>,
    pave_blocks_sc: IndexedPbSet,
    vertices_sc: BTreeSet<i32>,
}

impl Default for FaceInfo {
    fn default() -> Self {
        Self::new()
    }
}

impl FaceInfo {
    pub fn new() -> Self {
        Self {
            index: -1,
            pave_blocks_in: IndexedPbSet::new(),
            vertices_in: BTreeSet::new(),
            pave_blocks_on: IndexedPbSet::new(),
            vertices_on: BTreeSet::new(),
            pave_blocks_sc: IndexedPbSet::new(),
            vertices_sc: BTreeSet::new(),
        }
    }

    /// Note: Faithful to `BOPDS_FaceInfo::Clear()`: clears In and On, leaves Sc intact.
    pub fn clear(&mut self) {
        self.pave_blocks_in.clear();
        self.vertices_in.clear();
        self.pave_blocks_on.clear();
        self.vertices_on.clear();
    }

    #[inline]
    pub fn set_index(&mut self, i: i32) {
        self.index = i;
    }

    #[inline]
    pub fn index(&self) -> i32 {
        self.index
    }

    #[inline]
    pub fn pave_blocks_in(&self) -> &IndexedPbSet {
        &self.pave_blocks_in
    }

    #[inline]
    pub fn change_pave_blocks_in(&mut self) -> &mut IndexedPbSet {
        &mut self.pave_blocks_in
    }

    #[inline]
    pub fn vertices_in(&self) -> &BTreeSet<i32> {
        &self.vertices_in
    }

    #[inline]
    pub fn change_vertices_in(&mut self) -> &mut BTreeSet<i32> {
        &mut self.vertices_in
    }

    #[inline]
    pub fn pave_blocks_on(&self) -> &IndexedPbSet {
        &self.pave_blocks_on
    }

    #[inline]
    pub fn change_pave_blocks_on(&mut self) -> &mut IndexedPbSet {
        &mut self.pave_blocks_on
    }

    #[inline]
    pub fn vertices_on(&self) -> &BTreeSet<i32> {
        &self.vertices_on
    }

    #[inline]
    pub fn change_vertices_on(&mut self) -> &mut BTreeSet<i32> {
        &mut self.vertices_on
    }

    #[inline]
    pub fn pave_blocks_sc(&self) -> &IndexedPbSet {
        &self.pave_blocks_sc
    }

    #[inline]
    pub fn change_pave_blocks_sc(&mut self) -> &mut IndexedPbSet {
        &mut self.pave_blocks_sc
    }

    #[inline]
    pub fn vertices_sc(&self) -> &BTreeSet<i32> {
        &self.vertices_sc
    }

    #[inline]
    pub fn change_vertices_sc(&mut self) -> &mut BTreeSet<i32> {
        &mut self.vertices_sc
    }
}
