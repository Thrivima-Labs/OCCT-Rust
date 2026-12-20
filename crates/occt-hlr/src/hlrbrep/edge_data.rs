//! Port of `HLRBRep_EdgeData.{hxx,lxx,cxx}`, `HLRBRep_FaceData.{hxx,lxx,cxx}`,
//! `HLRBRep_FaceIterator.{hxx,lxx,cxx}`.

use crate::hlralgo::{EdgeStatus, EdgesBlock, MinMaxIndices, WiresBlock};
use crate::hlrbrep::curve::HlrCurve;
use crate::hlrbrep::surface::HlrSurface;
use crate::Result;
use occt_topo::brep::tool;
use occt_topo::top_abs::Orientation;
use occt_topo::topods::{Edge, Face};

const EM_SELECTED: i32 = 1;
const EM_USED: i32 = 2;
const EM_RG1_LINE: i32 = 4;
const EM_RGN_LINE: i32 = 8;
const EM_VERTICAL: i32 = 16;
const EM_SIMPLE: i32 = 32;
const EM_OUT_L_VSTA: i32 = 64;
const EM_OUT_L_VEND: i32 = 128;
const EM_CUT_AT_STA: i32 = 256;
const EM_CUT_AT_END: i32 = 512;
const EM_VER_AT_STA: i32 = 1024;
const EM_VER_AT_END: i32 = 2048;
const EM_AUTO_HID: i32 = 4096;
const EM_AUTO_CUT: i32 = 8192;

/// `HLRBRep_EdgeData`.
#[derive(Clone, Debug)]
pub struct EdgeData {
    pub flags: i32,
    pub hide_count: i32,
    pub v_sta: usize,
    pub v_end: usize,
    pub min_max: MinMaxIndices,
    pub status: EdgeStatus,
    pub geometry: HlrCurve,
    pub tolerance: f32,
    pub edge: Option<Edge>,
}

impl Default for EdgeData {
    fn default() -> Self {
        Self::new()
    }
}

impl EdgeData {
    pub fn new() -> Self {
        Self {
            flags: EM_SELECTED,
            hide_count: 0,
            v_sta: 0,
            v_end: 0,
            min_max: MinMaxIndices::default(),
            status: EdgeStatus::default(),
            geometry: HlrCurve::new(),
            tolerance: 0.0,
            edge: None,
        }
    }

    pub fn set(
        &mut self,
        rg1_l: bool,
        rgn_l: bool,
        eg: &Edge,
        v1: usize,
        v2: usize,
        out1: bool,
        out2: bool,
        cut1: bool,
        cut2: bool,
        start: f64,
        tol_start: f32,
        end: f64,
        tol_end: f32,
    ) -> Result<()> {
        self.set_rg1_line(rg1_l);
        self.set_rgn_line(rgn_l);
        self.set_used(false);
        self.geometry.set_edge(eg)?;
        self.edge = Some(eg.clone());
        self.tolerance = tool::tolerance_edge(eg) as f32;
        self.v_sta = v1;
        self.v_end = v2;
        self.set_out_l_vsta(out1);
        self.set_out_l_vend(out2);
        self.set_cut_at_sta(cut1);
        self.set_cut_at_end(cut2);
        let ts = self.geometry.resolution(tol_start as f64) as f32;
        let te = self.geometry.resolution(tol_end as f64) as f32;
        self.status.initialize(start, ts, end, te);
        Ok(())
    }

    #[inline] fn flag(&self, m: i32) -> bool { (self.flags & m) != 0 }
    #[inline] fn set_flag(&mut self, m: i32, b: bool) {
        if b { self.flags |= m; } else { self.flags &= !m; }
    }

    #[inline] pub fn selected(&self) -> bool { self.flag(EM_SELECTED) }
    #[inline] pub fn set_selected(&mut self, b: bool) { self.set_flag(EM_SELECTED, b); }
    #[inline] pub fn used(&self) -> bool { self.flag(EM_USED) }
    #[inline] pub fn set_used(&mut self, b: bool) { self.set_flag(EM_USED, b); }
    #[inline] pub fn rg1_line(&self) -> bool { self.flag(EM_RG1_LINE) }
    #[inline] pub fn set_rg1_line(&mut self, b: bool) { self.set_flag(EM_RG1_LINE, b); }
    #[inline] pub fn rgn_line(&self) -> bool { self.flag(EM_RGN_LINE) }
    #[inline] pub fn set_rgn_line(&mut self, b: bool) { self.set_flag(EM_RGN_LINE, b); }
    #[inline] pub fn vertical(&self) -> bool { self.flag(EM_VERTICAL) }
    #[inline] pub fn set_vertical(&mut self, b: bool) { self.set_flag(EM_VERTICAL, b); }
    #[inline] pub fn simple(&self) -> bool { self.flag(EM_SIMPLE) }
    #[inline] pub fn set_simple(&mut self, b: bool) { self.set_flag(EM_SIMPLE, b); }
    #[inline] pub fn out_l_vsta(&self) -> bool { self.flag(EM_OUT_L_VSTA) }
    #[inline] pub fn set_out_l_vsta(&mut self, b: bool) { self.set_flag(EM_OUT_L_VSTA, b); }
    #[inline] pub fn out_l_vend(&self) -> bool { self.flag(EM_OUT_L_VEND) }
    #[inline] pub fn set_out_l_vend(&mut self, b: bool) { self.set_flag(EM_OUT_L_VEND, b); }
    #[inline] pub fn cut_at_sta(&self) -> bool { self.flag(EM_CUT_AT_STA) }
    #[inline] pub fn set_cut_at_sta(&mut self, b: bool) { self.set_flag(EM_CUT_AT_STA, b); }
    #[inline] pub fn cut_at_end(&self) -> bool { self.flag(EM_CUT_AT_END) }
    #[inline] pub fn set_cut_at_end(&mut self, b: bool) { self.set_flag(EM_CUT_AT_END, b); }
    #[inline] pub fn ver_at_sta(&self) -> bool { self.flag(EM_VER_AT_STA) }
    #[inline] pub fn set_ver_at_sta(&mut self, b: bool) { self.set_flag(EM_VER_AT_STA, b); }
    #[inline] pub fn ver_at_end(&self) -> bool { self.flag(EM_VER_AT_END) }
    #[inline] pub fn set_ver_at_end(&mut self, b: bool) { self.set_flag(EM_VER_AT_END, b); }
    #[inline] pub fn auto_hid(&self) -> bool { self.flag(EM_AUTO_HID) }
    #[inline] pub fn set_auto_hid(&mut self, b: bool) { self.set_flag(EM_AUTO_HID, b); }
    #[inline] pub fn auto_cut(&self) -> bool { self.flag(EM_AUTO_CUT) }
    #[inline] pub fn set_auto_cut(&mut self, b: bool) { self.set_flag(EM_AUTO_CUT, b); }
}

const FM_ORIENT_MASK: i32 = 3;
const FM_SELECTED: i32 = 4;
const FM_BACK: i32 = 8;
const FM_CLOSED: i32 = 16;
const FM_SIDE: i32 = 32;
const FM_SIMPLE: i32 = 64;
const FM_WITH_OUT_L: i32 = 128;
const FM_CONCAVE: i32 = 256;
const FM_CUT: i32 = 512;
const FM_HIDING: i32 = 1024;

/// `HLRBRep_FaceData`.
#[derive(Clone, Debug)]
pub struct FaceData {
    pub flags: i32,
    pub wires: WiresBlock,
    pub geometry: HlrSurface,
    pub size: f64,
    pub tolerance: f32,
    pub face: Option<Face>,
}

impl Default for FaceData {
    fn default() -> Self {
        Self::new()
    }
}

impl FaceData {
    pub fn new() -> Self {
        Self {
            flags: FM_SELECTED,
            wires: WiresBlock::new(0),
            geometry: HlrSurface::new(),
            size: 0.0,
            tolerance: 0.0,
            face: None,
        }
    }

    pub fn set(&mut self, fg: &Face, or: Orientation, cl: bool, nw: usize) -> Result<()> {
        self.set_closed(cl);
        self.geometry.set_face(fg)?;
        self.face = Some(fg.clone());
        self.tolerance = tool::tolerance_face(fg) as f32;
        self.set_orientation(or);
        self.wires = WiresBlock::new(nw);
        Ok(())
    }

    pub fn set_wire(&mut self, wi_1based: usize, ne: usize) {
        self.wires.set(wi_1based, EdgesBlock::new(ne));
    }

    pub fn set_wedge(
        &mut self,
        wi_1based: usize,
        ewi_1based: usize,
        ei: i32,
        or: Orientation,
        out_l: bool,
        inte: bool,
        dble: bool,
        iso_l: bool,
    ) {
        let w = self.wires.wire_mut(wi_1based);
        w.set_edge(ewi_1based, ei);
        w.set_orientation(ewi_1based, or);
        w.set_out_line(ewi_1based, out_l);
        w.set_internal(ewi_1based, inte);
        w.set_double(ewi_1based, dble);
        w.set_iso_line(ewi_1based, iso_l);
    }

    #[inline] fn flag(&self, m: i32) -> bool { (self.flags & m) != 0 }
    #[inline] fn set_flag(&mut self, m: i32, b: bool) {
        if b { self.flags |= m; } else { self.flags &= !m; }
    }

    #[inline] pub fn orientation(&self) -> Orientation {
        match self.flags & FM_ORIENT_MASK {
            0 => Orientation::Forward,
            1 => Orientation::Reversed,
            2 => Orientation::Internal,
            _ => Orientation::External,
        }
    }
    #[inline] pub fn set_orientation(&mut self, o: Orientation) {
        let v = match o {
            Orientation::Forward => 0,
            Orientation::Reversed => 1,
            Orientation::Internal => 2,
            Orientation::External => 3,
        };
        self.flags = (self.flags & !FM_ORIENT_MASK) | v;
    }
    #[inline] pub fn selected(&self) -> bool { self.flag(FM_SELECTED) }
    #[inline] pub fn set_selected(&mut self, b: bool) { self.set_flag(FM_SELECTED, b); }
    #[inline] pub fn back(&self) -> bool { self.flag(FM_BACK) }
    #[inline] pub fn set_back(&mut self, b: bool) { self.set_flag(FM_BACK, b); }
    #[inline] pub fn closed(&self) -> bool { self.flag(FM_CLOSED) }
    #[inline] pub fn set_closed(&mut self, b: bool) { self.set_flag(FM_CLOSED, b); }
    #[inline] pub fn side(&self) -> bool { self.flag(FM_SIDE) }
    #[inline] pub fn set_side(&mut self, b: bool) { self.set_flag(FM_SIDE, b); }
    #[inline] pub fn simple(&self) -> bool { self.flag(FM_SIMPLE) }
    #[inline] pub fn set_simple(&mut self, b: bool) { self.set_flag(FM_SIMPLE, b); }
    #[inline] pub fn with_out_l(&self) -> bool { self.flag(FM_WITH_OUT_L) }
    #[inline] pub fn set_with_out_l(&mut self, b: bool) { self.set_flag(FM_WITH_OUT_L, b); }
    #[inline] pub fn concave(&self) -> bool { self.flag(FM_CONCAVE) }
    #[inline] pub fn set_concave(&mut self, b: bool) { self.set_flag(FM_CONCAVE, b); }
    #[inline] pub fn cut(&self) -> bool { self.flag(FM_CUT) }
    #[inline] pub fn set_cut(&mut self, b: bool) { self.set_flag(FM_CUT, b); }
    #[inline] pub fn hiding(&self) -> bool { self.flag(FM_HIDING) }
    #[inline] pub fn set_hiding(&mut self, b: bool) { self.set_flag(FM_HIDING, b); }
}

/// `HLRBRep_FaceIterator`.
#[derive(Clone, Debug, Default)]
pub struct FaceIterator {
    i_wire: usize,
    nb_wires: usize,
    i_edge: usize,
    nb_edges: usize,
}

impl FaceIterator {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn init_edge(&mut self, fd: &FaceData) {
        self.nb_wires = fd.wires.nb_wires();
        self.i_wire = 0;
        self.i_edge = 1;
        self.nb_edges = 0;
        self.next_edge(fd);
    }

    #[inline]
    pub fn more_edge(&self) -> bool {
        self.i_wire <= self.nb_wires
    }

    pub fn next_edge(&mut self, fd: &FaceData) {
        self.i_edge += 1;
        if self.i_edge > self.nb_edges {
            self.i_wire += 1;
            while self.i_wire <= self.nb_wires {
                let nb = fd.wires.wire(self.i_wire).nb_edges();
                if nb > 0 {
                    self.nb_edges = nb;
                    self.i_edge = 1;
                    break;
                }
                self.i_wire += 1;
            }
        }
    }

    #[inline] pub fn beginning_of_wire(&self) -> bool { self.i_edge == 1 }
    #[inline] pub fn end_of_wire(&self) -> bool { self.i_edge == self.nb_edges }
    #[inline] pub fn edge(&self, fd: &FaceData) -> i32 { fd.wires.wire(self.i_wire).edge(self.i_edge) }
    #[inline] pub fn orientation(&self, fd: &FaceData) -> Orientation { fd.wires.wire(self.i_wire).orientation(self.i_edge) }
    #[inline] pub fn out_line(&self, fd: &FaceData) -> bool { fd.wires.wire(self.i_wire).out_line(self.i_edge) }
    #[inline] pub fn internal(&self, fd: &FaceData) -> bool { fd.wires.wire(self.i_wire).internal(self.i_edge) }
    #[inline] pub fn is_double(&self, fd: &FaceData) -> bool { fd.wires.wire(self.i_wire).is_double(self.i_edge) }
    #[inline] pub fn iso_line(&self, fd: &FaceData) -> bool { fd.wires.wire(self.i_wire).iso_line(self.i_edge) }
}
