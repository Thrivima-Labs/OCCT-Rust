//! Port of `HLRAlgo_EdgeStatus.{hxx,cxx}` and `HLRAlgo_EdgeIterator.{hxx,lxx,cxx}`.

use crate::hlralgo::intrv::{Interval, Intervals};

/// `HLRAlgo_EdgeStatus`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct EdgeStatus {
    my_start: f64,
    my_end: f64,
    my_tol_start: f32,
    my_tol_end: f32,
    my_all_hidden: bool,
    my_all_visible: bool,
    my_visibles: Intervals,
}

impl EdgeStatus {
    pub fn new(start: f64, tol_start: f32, end: f64, tol_end: f32) -> Self {
        let mut s = Self {
            my_start: start,
            my_end: end,
            my_tol_start: tol_start,
            my_tol_end: tol_end,
            my_all_hidden: false,
            my_all_visible: false,
            my_visibles: Intervals::new(),
        };
        s.show_all();
        s
    }

    pub fn initialize(&mut self, start: f64, tol_start: f32, end: f64, tol_end: f32) {
        self.my_start = start;
        self.my_tol_start = tol_start;
        self.my_end = end;
        self.my_tol_end = tol_end;
        self.show_all();
    }

    #[inline]
    pub fn bounds(&self) -> (f64, f32, f64, f32) {
        (self.my_start, self.my_tol_start, self.my_end, self.my_tol_end)
    }

    #[inline]
    pub fn all_hidden(&self) -> bool {
        self.my_all_hidden
    }

    #[inline]
    pub fn set_all_hidden(&mut self, b: bool) {
        self.my_all_hidden = b;
    }

    #[inline]
    pub fn all_visible(&self) -> bool {
        self.my_all_visible
    }

    #[inline]
    pub fn set_all_visible(&mut self, b: bool) {
        self.my_all_visible = b;
    }

    #[inline]
    pub fn hide_all(&mut self) {
        self.my_all_visible = false;
        self.my_all_hidden = true;
    }

    #[inline]
    pub fn show_all(&mut self) {
        self.my_all_visible = true;
        self.my_all_hidden = false;
    }

    #[inline]
    pub fn nb_visible_part(&self) -> usize {
        if self.all_hidden() {
            0
        } else if self.all_visible() {
            1
        } else {
            self.my_visibles.nb_intervals()
        }
    }

    #[inline]
    pub fn visible_part(&self, index_1based: usize) -> (f64, f32, f64, f32) {
        if self.all_visible() {
            self.bounds()
        } else {
            self.my_visibles.value(index_1based).bounds()
        }
    }

    pub fn hide(
        &mut self,
        start: f64,
        tol_start: f32,
        end: f64,
        tol_end: f32,
        on_face: bool,
        _on_boundary: bool,
    ) {
        if !on_face {
            if self.all_visible() {
                self.my_visibles = Intervals::from_interval(Interval::with_tol(
                    self.my_start,
                    self.my_tol_start,
                    self.my_end,
                    self.my_tol_end,
                ));
                self.set_all_visible(false);
            }
            self.my_visibles.subtract_interval(&Interval::with_tol(
                start, tol_start, end, tol_end,
            ));
            if !self.all_hidden() {
                self.set_all_hidden(self.my_visibles.nb_intervals() == 0);
            }
        }
    }
}

/// `HLRAlgo_EdgeIterator`.
#[derive(Clone, Debug, Default)]
pub struct EdgeIterator {
    my_nb_vis: usize,
    my_nb_hid: usize,
    i_vis: usize,
    i_hid: usize,
    my_hid_start: f64,
    my_hid_end: f64,
    my_hid_tol_start: f32,
    my_hid_tol_end: f32,
}

impl EdgeIterator {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn init_hidden(&mut self, status: &EdgeStatus) {
        self.i_hid = 1;
        if status.all_hidden() {
            let (s, ts, e, te) = status.bounds();
            self.my_hid_start = s;
            self.my_hid_tol_start = ts;
            self.my_hid_end = e;
            self.my_hid_tol_end = te;
            self.my_nb_hid = 0;
        } else {
            self.my_nb_hid = status.nb_visible_part();
            let (s, ts, _, _) = status.bounds();
            let (e, te, _, _) = status.visible_part(self.i_hid);
            self.my_hid_start = s;
            self.my_hid_tol_start = ts;
            self.my_hid_end = e;
            self.my_hid_tol_end = te;
        }
        if self.my_hid_start + self.my_hid_tol_start as f64
            >= self.my_hid_end - self.my_hid_tol_end as f64
            && self.my_hid_end + self.my_hid_tol_end as f64
                >= self.my_hid_start - self.my_hid_tol_start as f64
        {
            self.next_hidden(status);
        }
    }

    #[inline]
    pub fn more_hidden(&self) -> bool {
        self.i_hid <= self.my_nb_hid + 1
    }

    pub fn next_hidden(&mut self, status: &EdgeStatus) {
        if self.i_hid > self.my_nb_hid {
            self.i_hid += 1;
        } else {
            let (_, _, s, ts) = status.visible_part(self.i_hid);
            self.my_hid_start = s;
            self.my_hid_tol_start = ts;
            self.i_hid += 1;
            if self.i_hid == self.my_nb_hid + 1 {
                let (_, _, e, te) = status.bounds();
                self.my_hid_end = e;
                self.my_hid_tol_end = te;
                if self.my_hid_start + self.my_hid_tol_start as f64
                    >= self.my_hid_end - self.my_hid_tol_end as f64
                    && self.my_hid_end + self.my_hid_tol_end as f64
                        >= self.my_hid_start - self.my_hid_tol_start as f64
                {
                    self.i_hid += 1;
                }
            } else {
                let (e, te, _, _) = status.visible_part(self.i_hid);
                self.my_hid_end = e;
                self.my_hid_tol_end = te;
            }
        }
    }

    #[inline]
    pub fn hidden(&self) -> (f64, f32, f64, f32) {
        (
            self.my_hid_start,
            self.my_hid_tol_start,
            self.my_hid_end,
            self.my_hid_tol_end,
        )
    }

    #[inline]
    pub fn init_visible(&mut self, status: &EdgeStatus) {
        self.my_nb_vis = status.nb_visible_part();
        self.i_vis = 1;
    }

    #[inline]
    pub fn more_visible(&self) -> bool {
        self.i_vis <= self.my_nb_vis
    }

    #[inline]
    pub fn next_visible(&mut self) {
        self.i_vis += 1;
    }

    #[inline]
    pub fn visible(&self, status: &EdgeStatus) -> (f64, f32, f64, f32) {
        status.visible_part(self.i_vis)
    }
}
