//! Port of `HLRAlgo_EdgesBlock.{hxx,cxx}` and `HLRAlgo_WiresBlock.{hxx,cxx}`.

use crate::hlralgo::minmax::MinMaxIndices;
use occt_topo::top_abs::Orientation;

const E_MASK_ORIENT: i32 = 15;
const E_MASK_OUTLINE: i32 = 16;
const E_MASK_INTERNAL: i32 = 32;
const E_MASK_DOUBLE: i32 = 64;
const E_MASK_ISOLINE: i32 = 128;

fn orient_to_int(o: Orientation) -> i32 {
    match o {
        Orientation::Forward => 0,
        Orientation::Reversed => 1,
        Orientation::Internal => 2,
        Orientation::External => 3,
    }
}

fn int_to_orient(v: i32) -> Orientation {
    match v & E_MASK_ORIENT {
        0 => Orientation::Forward,
        1 => Orientation::Reversed,
        2 => Orientation::Internal,
        _ => Orientation::External,
    }
}

/// `HLRAlgo_EdgesBlock`.
#[derive(Clone, Debug)]
pub struct EdgesBlock {
    edges: Vec<i32>,
    flags: Vec<i32>,
    pub min_max: MinMaxIndices,
}

impl EdgesBlock {
    pub fn new(nb_edges: usize) -> Self {
        Self {
            edges: vec![0; nb_edges],
            flags: vec![0; nb_edges],
            min_max: MinMaxIndices::default(),
        }
    }

    #[inline]
    pub fn nb_edges(&self) -> usize {
        self.edges.len()
    }

    #[inline]
    pub fn set_edge(&mut self, i_1based: usize, ei: i32) {
        self.edges[i_1based - 1] = ei;
    }

    #[inline]
    pub fn edge(&self, i_1based: usize) -> i32 {
        self.edges[i_1based - 1]
    }

    #[inline]
    pub fn set_orientation(&mut self, i_1based: usize, o: Orientation) {
        let f = &mut self.flags[i_1based - 1];
        *f &= !E_MASK_ORIENT;
        *f |= orient_to_int(o) & E_MASK_ORIENT;
    }

    #[inline]
    pub fn orientation(&self, i_1based: usize) -> Orientation {
        int_to_orient(self.flags[i_1based - 1])
    }

    #[inline]
    pub fn out_line(&self, i_1based: usize) -> bool {
        (self.flags[i_1based - 1] & E_MASK_OUTLINE) != 0
    }

    #[inline]
    pub fn set_out_line(&mut self, i_1based: usize, b: bool) {
        if b {
            self.flags[i_1based - 1] |= E_MASK_OUTLINE;
        } else {
            self.flags[i_1based - 1] &= !E_MASK_OUTLINE;
        }
    }

    #[inline]
    pub fn internal(&self, i_1based: usize) -> bool {
        (self.flags[i_1based - 1] & E_MASK_INTERNAL) != 0
    }

    #[inline]
    pub fn set_internal(&mut self, i_1based: usize, b: bool) {
        if b {
            self.flags[i_1based - 1] |= E_MASK_INTERNAL;
        } else {
            self.flags[i_1based - 1] &= !E_MASK_INTERNAL;
        }
    }

    #[inline]
    pub fn is_double(&self, i_1based: usize) -> bool {
        (self.flags[i_1based - 1] & E_MASK_DOUBLE) != 0
    }

    #[inline]
    pub fn set_double(&mut self, i_1based: usize, b: bool) {
        if b {
            self.flags[i_1based - 1] |= E_MASK_DOUBLE;
        } else {
            self.flags[i_1based - 1] &= !E_MASK_DOUBLE;
        }
    }

    #[inline]
    pub fn iso_line(&self, i_1based: usize) -> bool {
        (self.flags[i_1based - 1] & E_MASK_ISOLINE) != 0
    }

    #[inline]
    pub fn set_iso_line(&mut self, i_1based: usize, b: bool) {
        if b {
            self.flags[i_1based - 1] |= E_MASK_ISOLINE;
        } else {
            self.flags[i_1based - 1] &= !E_MASK_ISOLINE;
        }
    }

    #[inline]
    pub fn update_min_max(&mut self, tot: &MinMaxIndices) {
        self.min_max = *tot;
    }
}

/// `HLRAlgo_WiresBlock`.
#[derive(Clone, Debug)]
pub struct WiresBlock {
    wires: Vec<EdgesBlock>,
    pub min_max: MinMaxIndices,
}

impl WiresBlock {
    pub fn new(nb_wires: usize) -> Self {
        Self {
            wires: vec![EdgesBlock::new(0); nb_wires],
            min_max: MinMaxIndices::default(),
        }
    }

    #[inline]
    pub fn nb_wires(&self) -> usize {
        self.wires.len()
    }

    #[inline]
    pub fn set(&mut self, i_1based: usize, eb: EdgesBlock) {
        self.wires[i_1based - 1] = eb;
    }

    #[inline]
    pub fn wire(&self, i_1based: usize) -> &EdgesBlock {
        &self.wires[i_1based - 1]
    }

    #[inline]
    pub fn wire_mut(&mut self, i_1based: usize) -> &mut EdgesBlock {
        &mut self.wires[i_1based - 1]
    }

    #[inline]
    pub fn update_min_max(&mut self, tot: &MinMaxIndices) {
        self.min_max = *tot;
    }
}
