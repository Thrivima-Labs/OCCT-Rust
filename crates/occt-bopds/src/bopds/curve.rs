//! Port of `BOPDS_Curve.{hxx,lxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use occt_bnd::BndBox;
use occt_inttools::Curve3d;

use crate::bopds::pave_block::PaveBlockHandle;

/// Information about an intersection curve (`BOPDS_Curve`).
#[derive(Debug, Clone)]
pub struct Curve {
    curve: Curve3d,
    pave_blocks: Vec<PaveBlockHandle>,
    techno_vertices: Vec<i32>,
    bnd_box: BndBox,
    tolerance: f64,
}

impl Default for Curve {
    fn default() -> Self {
        Self::new()
    }
}

impl Curve {
    pub fn new() -> Self {
        Self {
            curve: Curve3d::default(),
            pave_blocks: Vec::new(),
            techno_vertices: Vec::new(),
            bnd_box: BndBox::new(),
            tolerance: 0.0,
        }
    }

    #[inline]
    pub fn set_curve(&mut self, c: Curve3d) {
        self.curve = c;
    }

    #[inline]
    pub fn curve(&self) -> &Curve3d {
        &self.curve
    }

    #[inline]
    pub fn change_curve(&mut self) -> &mut Curve3d {
        &mut self.curve
    }

    #[inline]
    pub fn set_box(&mut self, bx: BndBox) {
        self.bnd_box = bx;
    }

    #[inline]
    pub fn bnd_box(&self) -> &BndBox {
        &self.bnd_box
    }

    #[inline]
    pub fn change_box(&mut self) -> &mut BndBox {
        &mut self.bnd_box
    }

    #[inline]
    pub fn set_pave_blocks(&mut self, lpb: Vec<PaveBlockHandle>) {
        self.pave_blocks = lpb;
    }

    #[inline]
    pub fn pave_blocks(&self) -> &[PaveBlockHandle] {
        &self.pave_blocks
    }

    #[inline]
    pub fn change_pave_blocks(&mut self) -> &mut Vec<PaveBlockHandle> {
        &mut self.pave_blocks
    }

    #[inline]
    pub fn init_pave_block1(&mut self) {
        if self.pave_blocks.is_empty() {
            self.pave_blocks.push(PaveBlockHandle::new());
        }
    }

    #[inline]
    pub fn change_pave_block1(&mut self) -> &mut PaveBlockHandle {
        &mut self.pave_blocks[0]
    }

    #[inline]
    pub fn pave_block1(&self) -> &PaveBlockHandle {
        &self.pave_blocks[0]
    }

    #[inline]
    pub fn techno_vertices(&self) -> &[i32] {
        &self.techno_vertices
    }

    #[inline]
    pub fn change_techno_vertices(&mut self) -> &mut Vec<i32> {
        &mut self.techno_vertices
    }

    pub fn has_edge(&self) -> bool {
        self.pave_blocks.iter().any(|pb| pb.borrow().has_edge())
    }

    #[inline]
    pub fn set_tolerance(&mut self, tol: f64) {
        self.tolerance = tol;
    }

    #[inline]
    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }

    #[inline]
    pub fn tangential_tolerance(&self) -> f64 {
        self.curve.tangential_tolerance()
    }
}
