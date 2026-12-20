//! Port of `Intrv_Interval.{hxx,lxx,cxx}`, `Intrv_Intervals.{hxx,lxx,cxx}`, `Intrv_Position.hxx`.

use occt_bspl::epsilon;
use occt_gp::precision::{REAL_FIRST, REAL_LAST};

/// `Intrv_Position`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IntrvPosition {
    Before,
    JustBefore,
    OverlappingAtStart,
    JustEnclosingAtEnd,
    Enclosing,
    JustOverlappingAtStart,
    Similar,
    JustEnclosingAtStart,
    Inside,
    JustOverlappingAtEnd,
    OverlappingAtEnd,
    JustAfter,
    After,
}

#[inline]
fn are_fused(c1: f64, t1: f32, c2: f64, t2: f32) -> bool {
    (t1 + t2) as f64 >= (c1 - c2).abs()
}

/// `Intrv_Interval`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interval {
    pub start: f64,
    pub end: f64,
    pub tol_start: f32,
    pub tol_end: f32,
}

impl Default for Interval {
    fn default() -> Self {
        Self {
            start: REAL_FIRST,
            end: REAL_LAST,
            tol_start: epsilon(REAL_FIRST) as f32,
            tol_end: epsilon(REAL_LAST) as f32,
        }
    }
}

impl Interval {
    pub fn new(start: f64, end: f64) -> Self {
        Self {
            start,
            end,
            tol_start: epsilon(start) as f32,
            tol_end: epsilon(end) as f32,
        }
    }

    pub fn with_tol(start: f64, mut tol_start: f32, end: f64, mut tol_end: f32) -> Self {
        let eps_start = epsilon(start) as f32;
        let eps_end = epsilon(end) as f32;
        if tol_start < eps_start {
            tol_start = eps_start;
        }
        if tol_end < eps_end {
            tol_end = eps_end;
        }
        Self { start, end, tol_start, tol_end }
    }

    #[inline]
    pub fn bounds(&self) -> (f64, f32, f64, f32) {
        (self.start, self.tol_start, self.end, self.tol_end)
    }

    #[inline]
    pub fn set_start(&mut self, start: f64, tol_start: f32) {
        self.start = start;
        self.tol_start = tol_start;
    }

    #[inline]
    pub fn set_end(&mut self, end: f64, tol_end: f32) {
        self.end = end;
        self.tol_end = tol_end;
    }

    #[inline]
    pub fn fuse_at_start(&mut self, start: f64, tol_start: f32) {
        if self.start != REAL_FIRST {
            let a = (self.start - self.tol_start as f64).min(start - tol_start as f64);
            let b = (self.start + self.tol_start as f64).min(start + tol_start as f64);
            self.start = (a + b) / 2.0;
            self.tol_start = ((b - a) as f32) / 2.0;
        }
    }

    #[inline]
    pub fn cut_at_start(&mut self, start: f64, tol_start: f32) {
        if self.start != REAL_FIRST {
            let a = (self.start - self.tol_start as f64).max(start - tol_start as f64);
            let b = (self.start + self.tol_start as f64).max(start + tol_start as f64);
            self.start = (a + b) / 2.0;
            self.tol_start = ((b - a) as f32) / 2.0;
        }
    }

    #[inline]
    pub fn fuse_at_end(&mut self, end: f64, tol_end: f32) {
        if self.end != REAL_LAST {
            let a = (self.end - self.tol_end as f64).max(end - tol_end as f64);
            let b = (self.end + self.tol_end as f64).max(end + tol_end as f64);
            self.end = (a + b) / 2.0;
            self.tol_end = ((b - a) as f32) / 2.0;
        }
    }

    #[inline]
    pub fn cut_at_end(&mut self, end: f64, tol_end: f32) {
        if self.end != REAL_LAST {
            let a = (self.end - self.tol_end as f64).min(end - tol_end as f64);
            let b = (self.end + self.tol_end as f64).min(end + tol_end as f64);
            self.end = (a + b) / 2.0;
            self.tol_end = ((b - a) as f32) / 2.0;
        }
    }

    #[inline]
    pub fn is_probably_empty(&self) -> bool {
        are_fused(self.start, self.tol_start, self.end, self.tol_end)
    }

    pub fn position(&self, other: &Interval) -> IntrvPosition {
        let my_s_min = self.start - self.tol_start as f64;
        let my_s_max = self.start + self.tol_start as f64;
        let my_e_min = self.end - self.tol_end as f64;
        let my_e_max = self.end + self.tol_end as f64;
        let ot_s_min = other.start - other.tol_start as f64;
        let ot_s_max = other.start + other.tol_start as f64;
        let ot_e_min = other.end - other.tol_end as f64;
        let ot_e_max = other.end + other.tol_end as f64;

        if my_s_max < ot_s_min {
            if my_e_max < ot_s_min {
                IntrvPosition::Before
            } else if ot_s_max >= my_e_min {
                IntrvPosition::JustBefore
            } else if my_e_max < ot_e_min {
                IntrvPosition::OverlappingAtStart
            } else if ot_e_max >= my_e_min {
                IntrvPosition::JustEnclosingAtEnd
            } else {
                IntrvPosition::Enclosing
            }
        } else if ot_s_max >= my_s_min {
            if my_e_max < ot_e_min {
                IntrvPosition::JustOverlappingAtStart
            } else if ot_e_max >= my_e_min {
                IntrvPosition::Similar
            } else {
                IntrvPosition::JustEnclosingAtStart
            }
        } else if my_s_max < ot_e_min {
            if my_e_max < ot_e_min {
                IntrvPosition::Inside
            } else if ot_e_max >= my_e_min {
                IntrvPosition::JustOverlappingAtEnd
            } else {
                IntrvPosition::OverlappingAtEnd
            }
        } else if ot_e_max >= my_s_min {
            IntrvPosition::JustAfter
        } else {
            IntrvPosition::After
        }
    }
}

/// `Intrv_Intervals`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Intervals {
    pub items: Vec<Interval>,
}

impl Intervals {
    pub fn new() -> Self {
        Self { items: Vec::new() }
    }

    pub fn from_interval(int: Interval) -> Self {
        Self { items: vec![int] }
    }

    #[inline]
    pub fn nb_intervals(&self) -> usize {
        self.items.len()
    }

    /// 1-based lookup matching OCCT `Value(Index)`.
    #[inline]
    pub fn value(&self, index_1based: usize) -> &Interval {
        &self.items[index_1based - 1]
    }

    pub fn subtract_interval(&mut self, tool: &Interval) {
        let mut idx = 0usize;
        while idx < self.items.len() {
            let pos = tool.position(&self.items[idx]);
            match pos {
                IntrvPosition::Before => {
                    break;
                }
                IntrvPosition::JustBefore => {
                    self.items[idx].cut_at_start(tool.end, tool.tol_end);
                    break;
                }
                IntrvPosition::OverlappingAtStart | IntrvPosition::JustOverlappingAtStart => {
                    self.items[idx].set_start(tool.end, tool.tol_end);
                    break;
                }
                IntrvPosition::JustEnclosingAtEnd
                | IntrvPosition::Enclosing
                | IntrvPosition::Similar
                | IntrvPosition::JustEnclosingAtStart => {
                    self.items.remove(idx);
                    continue;
                }
                IntrvPosition::Inside => {
                    let dup = self.items[idx];
                    self.items.insert(idx + 1, dup);
                    self.items[idx].set_end(tool.start, tool.tol_start);
                    self.items[idx + 1].set_start(tool.end, tool.tol_end);
                    break;
                }
                IntrvPosition::JustOverlappingAtEnd | IntrvPosition::OverlappingAtEnd => {
                    self.items[idx].set_end(tool.start, tool.tol_start);
                }
                IntrvPosition::JustAfter => {
                    self.items[idx].cut_at_end(tool.start, tool.tol_start);
                }
                IntrvPosition::After => {}
            }
            idx += 1;
        }
    }

    pub fn subtract(&mut self, tool: &Intervals) {
        for t in &tool.items {
            self.subtract_interval(t);
        }
    }

    pub fn unite_interval(&mut self, tool: &Interval) {
        let mut inserted = false;
        let mut tins = *tool;
        let mut idx = 0usize;
        while idx < self.items.len() {
            let pos = tins.position(&self.items[idx]);
            match pos {
                IntrvPosition::Before => {
                    inserted = true;
                    self.items.insert(idx, tins);
                    break;
                }
                IntrvPosition::JustBefore | IntrvPosition::OverlappingAtStart => {
                    inserted = true;
                    self.items[idx].set_start(tins.start, tins.tol_start);
                    break;
                }
                IntrvPosition::Similar => {
                    let (s, ts, e, te) = self.items[idx].bounds();
                    tins.fuse_at_start(s, ts);
                    tins.fuse_at_end(e, te);
                    self.items.remove(idx);
                    continue;
                }
                IntrvPosition::JustEnclosingAtEnd => {
                    let (_, _, e, te) = self.items[idx].bounds();
                    tins.fuse_at_end(e, te);
                    self.items.remove(idx);
                    continue;
                }
                IntrvPosition::Enclosing => {
                    self.items.remove(idx);
                    continue;
                }
                IntrvPosition::JustOverlappingAtEnd => {
                    let (s, ts, e, te) = self.items[idx].bounds();
                    tins.set_start(s, ts);
                    tins.fuse_at_end(e, te);
                    self.items.remove(idx);
                    continue;
                }
                IntrvPosition::JustOverlappingAtStart => {
                    inserted = true;
                    self.items[idx].fuse_at_start(tins.start, tins.tol_start);
                    break;
                }
                IntrvPosition::JustEnclosingAtStart => {
                    let (s, ts, _, _) = self.items[idx].bounds();
                    tins.fuse_at_start(s, ts);
                    self.items.remove(idx);
                    continue;
                }
                IntrvPosition::Inside => {
                    inserted = true;
                    break;
                }
                IntrvPosition::OverlappingAtEnd | IntrvPosition::JustAfter => {
                    let (s, ts, _, _) = self.items[idx].bounds();
                    tins.set_start(s, ts);
                    self.items.remove(idx);
                    continue;
                }
                IntrvPosition::After => {}
            }
            idx += 1;
        }
        if !inserted {
            self.items.push(tins);
        }
    }

    pub fn unite(&mut self, tool: &Intervals) {
        for t in &tool.items {
            self.unite_interval(t);
        }
    }

    pub fn xunite(&mut self, tool: &Intervals) {
        let mut sub2 = tool.clone();
        sub2.subtract(self);
        self.subtract(tool);
        self.unite(&sub2);
    }

    pub fn intersect(&mut self, tool: &Intervals) {
        let mut xuni = self.clone();
        xuni.xunite(tool);
        self.unite(tool);
        self.subtract(&xuni);
    }
}
