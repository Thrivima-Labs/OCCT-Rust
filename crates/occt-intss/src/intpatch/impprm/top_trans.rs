//! Private copy of occt-classify's TopTrans_CurveTransition port (src/top_trans.rs, verified there): occt-intss does
//! not depend on occt-classify. Follow-up: move it to a crate both can use.
#![allow(dead_code)]
//! TopTrans_CurveTransition (TopTrans_CurveTransition.cxx): the state before and after a crossing point along a
//! curve, from the local geometry (tangent, normal, curvature) of the boundaries met there.
// The nested ifs in match arms follow OCCT's switch statements.
#![allow(clippy::collapsible_match)]

use occt_gp::Dir;
use occt_topo::top_abs::{Orientation, State};

const GREATER: i32 = 1;
const SAME: i32 = 0;
const LOWER: i32 = -1;

/// TopTrans_CurveTransition
#[derive(Clone, Debug)]
pub struct CurveTransition {
    my_tgt: Dir,
    my_norm: Dir,
    my_curv: f64,
    init: bool,
    tgt_first: Dir,
    norm_first: Dir,
    curv_first: f64,
    tran_first: Orientation,
    tgt_last: Dir,
    norm_last: Dir,
    curv_last: f64,
    tran_last: Orientation,
}

impl Default for CurveTransition {
    fn default() -> Self {
        CurveTransition {
            my_tgt: Dir::DZ,
            my_norm: Dir::DZ,
            my_curv: 0.0,
            init: false,
            tgt_first: Dir::DZ,
            norm_first: Dir::DZ,
            curv_first: 0.0,
            tran_first: Orientation::Forward,
            tgt_last: Dir::DZ,
            norm_last: Dir::DZ,
            curv_last: 0.0,
            tran_last: Orientation::Forward,
        }
    }
}

#[inline]
fn reverse_or(o: Orientation) -> Orientation {
    match o {
        Orientation::Forward => Orientation::Reversed,
        Orientation::Reversed => Orientation::Forward,
        x => x,
    }
}

impl CurveTransition {
    /// Reset(Tgt, Norm, Curv)
    pub fn reset_full(&mut self, tgt: Dir, norm: Dir, curv: f64) {
        self.my_tgt = tgt;
        self.my_norm = norm;
        self.my_curv = curv;
        self.init = true;
    }

    /// Reset(Tgt): a straight line.
    pub fn reset(&mut self, tgt: Dir) {
        self.my_tgt = tgt;
        self.my_curv = 0.0;
        self.init = true;
    }

    /// Compare(Tole, T, N, C, St, Or)
    pub fn compare(&mut self, tole: f64, t: &Dir, n: &Dir, c: f64, st: Orientation, or: Orientation) {
        let mut s = st;
        let o = or;
        if s == Orientation::Internal {
            if t.dot(&self.my_tgt) < 0.0 {
                s = reverse_or(o);
            } else {
                s = o;
            }
        }
        if self.init {
            self.init = false;
            self.tgt_first = *t;
            self.norm_first = *n;
            self.curv_first = c;
            self.tran_first = s;
            self.tgt_last = *t;
            self.norm_last = *n;
            self.curv_last = c;
            self.tran_last = s;
            match o {
                Orientation::Reversed => {
                    self.tgt_first.reverse();
                    self.tgt_last.reverse();
                }
                Orientation::Internal => {
                    if self.my_tgt.dot(t) > 0.0 {
                        self.tgt_first.reverse();
                    } else {
                        self.tgt_last.reverse();
                    }
                }
                _ => {}
            }
        } else {
            let mut first_set = false;
            let mut cos_ang_with_t = self.my_tgt.dot(t);
            match o {
                Orientation::Reversed => cos_ang_with_t = -cos_ang_with_t,
                Orientation::Internal => {
                    if cos_ang_with_t > 0.0 {
                        cos_ang_with_t = -cos_ang_with_t;
                    }
                }
                _ => {}
            }
            let cos_ang_with1 = self.my_tgt.dot(&self.tgt_first);
            let set_first = |me: &mut Self| {
                me.tgt_first = *t;
                match o {
                    Orientation::Reversed => me.tgt_first.reverse(),
                    Orientation::Internal => {
                        if me.my_tgt.dot(t) > 0.0 {
                            me.tgt_first.reverse();
                        }
                    }
                    _ => {}
                }
                me.norm_first = *n;
                me.curv_first = c;
                me.tran_first = s;
            };
            match Self::compare_ang(cos_ang_with_t, cos_ang_with1, tole) {
                LOWER => {
                    first_set = true;
                    set_first(self);
                }
                SAME => {
                    if self.is_before(tole, cos_ang_with_t, n, c, &self.norm_first.clone(), self.curv_first) {
                        first_set = true;
                        set_first(self);
                    }
                }
                _ => {}
            }
            if !first_set || o == Orientation::Internal {
                if o == Orientation::Internal {
                    cos_ang_with_t = -cos_ang_with_t;
                }
                let cos_ang_with2 = self.my_tgt.dot(&self.tgt_last);
                let set_last = |me: &mut Self| {
                    me.tgt_last = *t;
                    match o {
                        Orientation::Reversed => me.tgt_last.reverse(),
                        Orientation::Internal => {
                            if me.my_tgt.dot(t) < 0.0 {
                                me.tgt_last.reverse();
                            }
                        }
                        _ => {}
                    }
                    me.norm_last = *n;
                    me.curv_last = c;
                    me.tran_last = s;
                };
                match Self::compare_ang(cos_ang_with_t, cos_ang_with2, tole) {
                    GREATER => set_last(self),
                    SAME => {
                        if self.is_before(tole, cos_ang_with_t, &self.norm_last.clone(), self.curv_last, n, c) {
                            set_last(self);
                        }
                    }
                    _ => {}
                }
            }
        }
    }

    /// StateBefore()
    pub fn state_before(&self) -> State {
        if self.init {
            return State::Unknown;
        }
        match self.tran_first {
            Orientation::Forward | Orientation::External => State::Out,
            Orientation::Reversed | Orientation::Internal => State::In,
        }
    }

    /// StateAfter()
    pub fn state_after(&self) -> State {
        if self.init {
            return State::Unknown;
        }
        match self.tran_last {
            Orientation::Forward | Orientation::Internal => State::In,
            Orientation::Reversed | Orientation::External => State::Out,
        }
    }

    fn is_before(&self, tole: f64, cos_angl: f64, n1: &Dir, c1: f64, n2: &Dir, c2: f64) -> bool {
        let tn1 = self.my_tgt.dot(n1);
        let tn2 = self.my_tgt.dot(n2);
        let mut one_before = false;
        if tn1.abs() <= tole || tn2.abs() <= tole {
            if self.my_curv == 0.0 {
                if c1 < c2 {
                    one_before = true;
                }
                if cos_angl > 0.0 {
                    one_before = !one_before;
                }
            } else {
                let delta_c1 = if c1 == 0.0 || self.my_curv == 0.0 {
                    c1 - self.my_curv
                } else {
                    (c1 - self.my_curv) * n1.dot(&self.my_norm)
                };
                let delta_c2 = if c2 == 0.0 || self.my_curv == 0.0 {
                    c2 - self.my_curv
                } else {
                    (c2 - self.my_curv) * n2.dot(&self.my_norm)
                };
                if delta_c1 < delta_c2 {
                    one_before = true;
                }
                if cos_angl > 0.0 {
                    one_before = !one_before;
                }
            }
        } else if tn1 < 0.0 {
            if tn2 > 0.0 || c1 > c2 {
                one_before = true;
            }
        } else if tn1 > 0.0 && tn2 > 0.0 && c1 < c2 {
            one_before = true;
        }
        one_before
    }

    fn compare_ang(ang1: f64, ang2: f64, tole: f64) -> i32 {
        if ang1 - ang2 > tole {
            GREATER
        } else if ang2 - ang1 > tole {
            LOWER
        } else {
            SAME
        }
    }
}
