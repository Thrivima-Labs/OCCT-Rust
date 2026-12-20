//! Port of IntSurf_LineOn2S.hxx/.lxx/.cxx: a polyline of points on two surfaces with lazily built boxes.
//!
//! OCCT shares the line through a handle; the port owns it (`Clone` where OCCT copies the handle and nobody
//! mutates it afterwards). Indices are 1-based like OCCT's sequence.

use crate::intsurf::PntOn2S;
use occt_bnd::{BndBox, BndBox2d};
use occt_gp::{Pnt, Pnt2d};

/// IntSurf_LineOn2S.
#[derive(Clone, Debug)]
pub struct LineOn2S {
    seq: Vec<PntOn2S>,
    buv1: BndBox2d,
    buv2: BndBox2d,
    bxyz: BndBox,
}

impl Default for LineOn2S {
    fn default() -> Self {
        LineOn2S::new()
    }
}

impl LineOn2S {
    pub fn new() -> LineOn2S {
        let mut l = LineOn2S { seq: Vec::new(), buv1: BndBox2d::default(), buv2: BndBox2d::default(), bxyz: BndBox::default() };
        l.set_whole_boxes();
        l
    }
    fn set_whole_boxes(&mut self) {
        self.buv1.set_whole();
        self.buv2.set_whole();
        self.bxyz.set_whole();
    }
    /// The points, 0-based.
    pub fn points(&self) -> &[PntOn2S] {
        &self.seq
    }
    #[inline]
    pub fn nb_points(&self) -> i32 {
        self.seq.len() as i32
    }
    /// Value(Index), 1-based.
    #[inline]
    pub fn value(&self, index: i32) -> &PntOn2S {
        &self.seq[(index - 1) as usize]
    }
    /// Value(Index, P): replaces a point.
    pub fn set_value(&mut self, index: i32, p: &PntOn2S) {
        self.seq[(index - 1) as usize] = *p;
        self.set_whole_boxes();
    }
    /// SetPoint(Index, thePnt): replaces the 3D point only.
    pub fn set_point(&mut self, index: i32, pnt: &Pnt) {
        self.seq[(index - 1) as usize].set_value_pnt(pnt);
        self.set_whole_boxes();
    }
    pub fn reverse(&mut self) {
        self.seq.reverse();
    }
    pub fn clear(&mut self) {
        self.seq.clear();
        self.set_whole_boxes();
    }
    fn add_to_boxes(&mut self, p: &PntOn2S) {
        if !self.bxyz.is_whole() {
            self.bxyz.add_pnt(p.value());
        }
        if !self.buv1.is_whole() {
            self.buv1.add_pnt(&p.value_on_surface(true));
        }
        if !self.buv2.is_whole() {
            self.buv2.add_pnt(&p.value_on_surface(false));
        }
    }
    pub fn add(&mut self, p: &PntOn2S) {
        self.seq.push(*p);
        self.add_to_boxes(p);
    }
    /// InsertBefore(index, P): appends when `index` is past the end.
    pub fn insert_before(&mut self, index: i32, p: &PntOn2S) {
        if index > self.nb_points() {
            self.seq.push(*p);
        } else {
            self.seq.insert((index - 1) as usize, *p);
        }
        self.add_to_boxes(p);
    }
    pub fn remove_point(&mut self, index: i32) {
        self.seq.remove((index - 1) as usize);
        self.set_whole_boxes();
    }
    /// Split(Index): keeps points 1..Index-1, returns the rest as a new line.
    pub fn split(&mut self, index: i32) -> LineOn2S {
        let tail = self.seq.split_off((index - 1) as usize);
        let mut ns = LineOn2S::new();
        for p in &tail {
            ns.add(p);
        }
        ns
    }
    pub fn set_uv(&mut self, index: i32, on_first: bool, u: f64, v: f64) {
        self.seq[(index - 1) as usize].set_value_uv(on_first, u, v);
        if on_first && !self.buv1.is_whole() {
            self.buv1.add_pnt(&Pnt2d::new(u, v));
        } else if !on_first && !self.buv2.is_whole() {
            self.buv2.add_pnt(&Pnt2d::new(u, v));
        }
    }
    pub fn is_out_box(&mut self, pxyz: &Pnt) -> bool {
        if self.seq.is_empty() {
            return false;
        }
        if self.bxyz.is_whole() {
            self.bxyz.set_void();
            for p in &self.seq {
                self.bxyz.add_pnt(&p.pt);
            }
            let (x0, y0, z0, mut x1, mut y1, mut z1) = self.bxyz.get().unwrap_or((0.0, 0.0, 0.0, 0.0, 0.0, 0.0));
            x1 -= x0;
            y1 -= y0;
            z1 -= z0;
            if x1 > y1 {
                if x1 > z1 {
                    self.bxyz.enlarge(x1 * 0.01);
                } else {
                    self.bxyz.enlarge(z1 * 0.01);
                }
            } else if y1 > z1 {
                self.bxyz.enlarge(y1 * 0.01);
            } else {
                self.bxyz.enlarge(z1 * 0.01);
            }
        }
        self.bxyz.is_out_pnt(pxyz)
    }
    fn is_out_uv_box(seq: &[PntOn2S], b: &mut BndBox2d, first: bool, p: &Pnt2d) -> bool {
        if seq.is_empty() {
            return false;
        }
        if b.is_whole() {
            b.set_void();
            for q in seq {
                b.add_pnt(&q.value_on_surface(first));
            }
            let (pu1, pv1, mut pu2, mut pv2) = b.get().unwrap_or((0.0, 0.0, 0.0, 0.0));
            pu2 -= pu1;
            pv2 -= pv1;
            if pu2 > pv2 {
                b.enlarge(pu2 * 0.01);
            } else {
                b.enlarge(pv2 * 0.01);
            }
        }
        b.is_out_pnt(p)
    }
    pub fn is_out_surf1_box(&mut self, p1uv: &Pnt2d) -> bool {
        Self::is_out_uv_box(&self.seq, &mut self.buv1, true, p1uv)
    }
    pub fn is_out_surf2_box(&mut self, p2uv: &Pnt2d) -> bool {
        Self::is_out_uv_box(&self.seq, &mut self.buv2, false, p2uv)
    }
}
