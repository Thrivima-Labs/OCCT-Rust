//! Port of `BOPDS_CoupleOfPaveBlocks.hxx` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::bopds::pave_block::PaveBlockHandle;

/// Stores two pave blocks and associated satellite data (`BOPDS_CoupleOfPaveBlocks`).
#[derive(Debug, Clone)]
pub struct CoupleOfPaveBlocks {
    index_interf: i32,
    index: i32,
    pb: [Option<PaveBlockHandle>; 2],
    tolerance: f64,
}

impl Default for CoupleOfPaveBlocks {
    fn default() -> Self {
        Self::new()
    }
}

impl CoupleOfPaveBlocks {
    #[inline]
    pub fn new() -> Self {
        Self {
            index_interf: -1,
            index: -1,
            pb: [None, None],
            tolerance: 0.0,
        }
    }

    #[inline]
    pub fn from_pave_blocks(pb1: PaveBlockHandle, pb2: PaveBlockHandle) -> Self {
        Self {
            index_interf: -1,
            index: -1,
            pb: [Some(pb1), Some(pb2)],
            tolerance: 0.0,
        }
    }

    #[inline]
    pub fn set_index(&mut self, index: i32) {
        self.index = index;
    }

    #[inline]
    pub fn index(&self) -> i32 {
        self.index
    }

    #[inline]
    pub fn set_index_interf(&mut self, index: i32) {
        self.index_interf = index;
    }

    #[inline]
    pub fn index_interf(&self) -> i32 {
        self.index_interf
    }

    #[inline]
    pub fn set_pave_blocks(&mut self, pb1: Option<PaveBlockHandle>, pb2: Option<PaveBlockHandle>) {
        self.pb = [pb1, pb2];
    }

    #[inline]
    pub fn set_pave_block1(&mut self, pb: Option<PaveBlockHandle>) {
        self.pb[0] = pb;
    }

    #[inline]
    pub fn pave_block1(&self) -> Option<&PaveBlockHandle> {
        self.pb[0].as_ref()
    }

    #[inline]
    pub fn set_pave_block2(&mut self, pb: Option<PaveBlockHandle>) {
        self.pb[1] = pb;
    }

    #[inline]
    pub fn pave_block2(&self) -> Option<&PaveBlockHandle> {
        self.pb[1].as_ref()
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
