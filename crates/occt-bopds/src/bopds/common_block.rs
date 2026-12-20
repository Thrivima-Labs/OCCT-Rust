//! Port of `BOPDS_CommonBlock.{hxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::cell::{Cell, Ref, RefCell, RefMut};
use std::hash::{Hash, Hasher};
use std::rc::Rc;

use crate::bopds::pave_block::PaveBlockHandle;

thread_local! {
    static NEXT_CB_ID: Cell<u64> = const { Cell::new(1) };
}

fn alloc_cb_id() -> u64 {
    NEXT_CB_ID.with(|c| {
        let id = c.get();
        c.set(id + 1);
        id
    })
}

/// Information about geometrically coincident pave blocks and faces (`BOPDS_CommonBlock`).
#[derive(Debug)]
pub struct CommonBlock {
    id: u64,
    pave_blocks: Vec<PaveBlockHandle>,
    faces: Vec<i32>,
    tolerance: f64,
}

impl Default for CommonBlock {
    fn default() -> Self {
        Self::new()
    }
}

impl CommonBlock {
    pub fn new() -> Self {
        Self {
            id: alloc_cb_id(),
            pave_blocks: Vec::new(),
            faces: Vec::new(),
            tolerance: 0.0,
        }
    }

    #[inline]
    pub fn id(&self) -> u64 {
        self.id
    }

    /// Adds a pave block, placing the one with minimal original edge index first.
    pub fn add_pave_block(&mut self, pb: PaveBlockHandle) {
        if self.pave_blocks.is_empty() {
            self.pave_blocks.push(pb);
            return;
        }
        let orig = pb.borrow().original_edge();
        let first_orig = self.pave_blocks[0].borrow().original_edge();
        if orig < first_orig {
            self.pave_blocks.insert(0, pb);
        } else {
            self.pave_blocks.push(pb);
        }
    }

    pub fn set_pave_blocks(&mut self, lpb: &[PaveBlockHandle]) {
        self.pave_blocks.clear();
        for pb in lpb {
            self.add_pave_block(pb.clone());
        }
    }

    #[inline]
    pub fn pave_blocks(&self) -> &[PaveBlockHandle] {
        &self.pave_blocks
    }

    #[inline]
    pub fn add_face(&mut self, f: i32) {
        self.faces.push(f);
    }

    #[inline]
    pub fn set_faces(&mut self, faces: Vec<i32>) {
        self.faces = faces;
    }

    #[inline]
    pub fn append_faces(&mut self, faces: &mut Vec<i32>) {
        self.faces.append(faces);
    }

    #[inline]
    pub fn faces(&self) -> &[i32] {
        &self.faces
    }

    #[inline]
    pub fn pave_block1(&self) -> &PaveBlockHandle {
        &self.pave_blocks[0]
    }

    pub fn set_real_pave_block(&mut self, pb: &PaveBlockHandle) {
        if let Some(pos) = self.pave_blocks.iter().position(|p| p == pb) {
            let item = self.pave_blocks.remove(pos);
            self.pave_blocks.insert(0, item);
        }
    }

    pub fn pave_block_on_edge(&self, index: i32) -> Option<PaveBlockHandle> {
        for pb in &self.pave_blocks {
            if pb.borrow().original_edge() == index {
                return Some(pb.clone());
            }
        }
        None
    }

    #[inline]
    pub fn is_pave_block_on_face(&self, index: i32) -> bool {
        self.faces.contains(&index)
    }

    pub fn is_pave_block_on_edge(&self, index: i32) -> bool {
        self.pave_blocks
            .iter()
            .any(|pb| pb.borrow().original_edge() == index)
    }

    #[inline]
    pub fn contains_pb(&self, pb: &PaveBlockHandle) -> bool {
        self.pave_blocks.iter().any(|p| p == pb)
    }

    #[inline]
    pub fn contains_face(&self, f: i32) -> bool {
        self.faces.contains(&f)
    }

    pub fn set_edge(&mut self, edge: i32) {
        for pb in &self.pave_blocks {
            pb.borrow_mut().set_edge(edge);
        }
    }

    pub fn edge(&self) -> i32 {
        if let Some(pb) = self.pave_blocks.first() {
            pb.borrow().edge()
        } else {
            -1
        }
    }

    #[inline]
    pub fn set_tolerance(&mut self, tol: f64) {
        self.tolerance = tol;
    }

    #[inline]
    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }
}

/// Shared handle with identity equality/hashing (`opencascade::handle<BOPDS_CommonBlock>`).
#[derive(Clone, Debug)]
pub struct CommonBlockHandle {
    inner: Rc<RefCell<CommonBlock>>,
    id: u64,
}

impl Default for CommonBlockHandle {
    fn default() -> Self {
        Self::new()
    }
}

impl CommonBlockHandle {
    #[inline]
    pub fn new() -> Self {
        let cb = CommonBlock::new();
        let id = cb.id;
        Self {
            inner: Rc::new(RefCell::new(cb)),
            id,
        }
    }

    #[inline]
    pub fn id(&self) -> u64 {
        self.id
    }

    #[inline]
    pub fn borrow(&self) -> Ref<'_, CommonBlock> {
        self.inner.borrow()
    }

    #[inline]
    pub fn borrow_mut(&self) -> RefMut<'_, CommonBlock> {
        self.inner.borrow_mut()
    }
}

impl PartialEq for CommonBlockHandle {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id
    }
}

impl Eq for CommonBlockHandle {}

impl Hash for CommonBlockHandle {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.id.hash(state);
    }
}
