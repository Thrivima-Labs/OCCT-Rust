//! Port of `BOPDS_PaveBlock.{hxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::cell::{Cell, Ref, RefCell, RefMut};
use std::collections::BTreeSet;
use std::hash::{Hash, Hasher};
use std::rc::Rc;

use occt_bnd::BndBox;

use crate::bopds::pave::Pave;

thread_local! {
    static NEXT_PB_ID: Cell<u64> = const { Cell::new(1) };
}

fn alloc_pb_id() -> u64 {
    NEXT_PB_ID.with(|c| {
        let id = c.get();
        c.set(id + 1);
        id
    })
}

/// Information about a pave block on an edge (`BOPDS_PaveBlock`).
#[derive(Debug)]
pub struct PaveBlock {
    id: u64,
    edge: i32,
    original_edge: i32,
    pave1: Pave,
    pave2: Pave,
    ext_paves: Vec<Pave>,
    ts1: f64,
    ts2: f64,
    shrunk_box: BndBox,
    fence: BTreeSet<i32>,
    is_splittable: bool,
}

impl Default for PaveBlock {
    fn default() -> Self {
        Self::new()
    }
}

impl PaveBlock {
    pub fn new() -> Self {
        Self {
            id: alloc_pb_id(),
            edge: -1,
            original_edge: -1,
            pave1: Pave::new(),
            pave2: Pave::new(),
            ext_paves: Vec::new(),
            ts1: -99.0,
            ts2: -99.0,
            shrunk_box: BndBox::new(),
            fence: BTreeSet::new(),
            is_splittable: false,
        }
    }

    #[inline]
    pub fn id(&self) -> u64 {
        self.id
    }

    #[inline]
    pub fn set_edge(&mut self, edge: i32) {
        self.edge = edge;
    }

    #[inline]
    pub fn edge(&self) -> i32 {
        self.edge
    }

    #[inline]
    pub fn has_edge(&self) -> bool {
        self.edge >= 0
    }

    #[inline]
    pub fn has_edge_out(&self) -> (bool, i32) {
        (self.edge >= 0, self.edge)
    }

    #[inline]
    pub fn set_original_edge(&mut self, edge: i32) {
        self.original_edge = edge;
    }

    #[inline]
    pub fn original_edge(&self) -> i32 {
        self.original_edge
    }

    #[inline]
    pub fn is_split_edge(&self) -> bool {
        self.edge != self.original_edge
    }

    #[inline]
    pub fn set_pave1(&mut self, pave: Pave) {
        self.pave1 = pave;
    }

    #[inline]
    pub fn pave1(&self) -> &Pave {
        &self.pave1
    }

    #[inline]
    pub fn set_pave2(&mut self, pave: Pave) {
        self.pave2 = pave;
    }

    #[inline]
    pub fn pave2(&self) -> &Pave {
        &self.pave2
    }

    #[inline]
    pub fn range(&self) -> (f64, f64) {
        (self.pave1.parameter(), self.pave2.parameter())
    }

    #[inline]
    pub fn indices(&self) -> (i32, i32) {
        (self.pave1.index(), self.pave2.index())
    }

    #[inline]
    pub fn has_same_bounds(&self, other: &PaveBlock) -> bool {
        let (n11, n12) = self.indices();
        let (n21, n22) = other.indices();
        (n11 == n21 && n12 == n22) || (n11 == n22 && n12 == n21)
    }

    #[inline]
    pub fn append_ext_pave(&mut self, pave: Pave) {
        if self.fence.insert(pave.index()) {
            self.ext_paves.push(pave);
        }
    }

    #[inline]
    pub fn append_ext_pave1(&mut self, pave: Pave) {
        self.ext_paves.push(pave);
    }

    pub fn remove_ext_pave(&mut self, vert_num: i32) {
        if self.fence.remove(&vert_num) {
            self.ext_paves.retain(|p| p.index() != vert_num);
        }
    }

    #[inline]
    pub fn ext_paves(&self) -> &[Pave] {
        &self.ext_paves
    }

    #[inline]
    pub fn change_ext_paves(&mut self) -> &mut Vec<Pave> {
        &mut self.ext_paves
    }

    #[inline]
    pub fn is_to_update(&self) -> bool {
        !self.ext_paves.is_empty()
    }

    pub fn contains_parameter(&self, t: f64, tol: f64) -> Option<i32> {
        for p in &self.ext_paves {
            if (p.parameter() - t).abs() < tol {
                return Some(p.index());
            }
        }
        None
    }

    /// Updates this pave block from its extra paves, appending new pave blocks to `out_lpb`.
    pub fn update(&mut self, out_lpb: &mut Vec<PaveBlockHandle>, flag: bool) {
        let mut nb = self.ext_paves.len();
        if flag {
            nb += 2;
        }
        if nb <= 1 {
            self.ext_paves.clear();
            self.fence.clear();
            return;
        }
        let mut paves = Vec::with_capacity(nb);
        if flag {
            paves.push(self.pave1);
            paves.push(self.pave2);
        }
        paves.extend_from_slice(&self.ext_paves);
        self.ext_paves.clear();
        self.fence.clear();

        paves.sort_by(|a, b| {
            a.parameter()
                .partial_cmp(&b.parameter())
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        let mut pave1 = paves[0];
        for &pave2 in &paves[1..] {
            let pb = PaveBlockHandle::new();
            {
                let mut b = pb.borrow_mut();
                b.set_original_edge(self.original_edge);
                b.set_pave1(pave1);
                b.set_pave2(pave2);
            }
            out_lpb.push(pb);
            pave1 = pave2;
        }
    }

    #[inline]
    pub fn has_shrunk_data(&self) -> bool {
        !self.shrunk_box.is_void()
    }

    #[inline]
    pub fn set_shrunk_data(&mut self, t1: f64, t2: f64, bx: BndBox, is_splittable: bool) {
        self.ts1 = t1;
        self.ts2 = t2;
        self.shrunk_box = bx;
        self.is_splittable = is_splittable;
    }

    #[inline]
    pub fn shrunk_data(&self) -> (f64, f64, BndBox, bool) {
        (self.ts1, self.ts2, self.shrunk_box, self.is_splittable)
    }

    #[inline]
    pub fn is_splittable(&self) -> bool {
        self.is_splittable
    }
}

/// Shared handle with identity equality/hashing (`opencascade::handle<BOPDS_PaveBlock>`).
#[derive(Clone, Debug)]
pub struct PaveBlockHandle {
    inner: Rc<RefCell<PaveBlock>>,
    id: u64,
}

impl Default for PaveBlockHandle {
    fn default() -> Self {
        Self::new()
    }
}

impl PaveBlockHandle {
    #[inline]
    pub fn new() -> Self {
        let pb = PaveBlock::new();
        let id = pb.id;
        Self {
            inner: Rc::new(RefCell::new(pb)),
            id,
        }
    }

    #[inline]
    pub fn from_pb(pb: PaveBlock) -> Self {
        let id = pb.id;
        Self {
            inner: Rc::new(RefCell::new(pb)),
            id,
        }
    }

    #[inline]
    pub fn id(&self) -> u64 {
        self.id
    }

    #[inline]
    pub fn borrow(&self) -> Ref<'_, PaveBlock> {
        self.inner.borrow()
    }

    #[inline]
    pub fn borrow_mut(&self) -> RefMut<'_, PaveBlock> {
        self.inner.borrow_mut()
    }

    #[inline]
    pub fn ptr_eq(&self, other: &Self) -> bool {
        Rc::ptr_eq(&self.inner, &other.inner)
    }
}

impl PartialEq for PaveBlockHandle {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id
    }
}

impl Eq for PaveBlockHandle {}

impl Hash for PaveBlockHandle {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.id.hash(state);
    }
}

impl PartialOrd for PaveBlockHandle {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for PaveBlockHandle {
    #[inline]
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.id.cmp(&other.id)
    }
}
