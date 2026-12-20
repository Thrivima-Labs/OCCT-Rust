//! Helpers shared by the conic intersectors:
//! - IntCurve_IntConicConic_Tool.hxx/.cxx: `Interval`, `PeriodicInterval`, `Determine_Transition_LC`,
//!   `NormalizeOnCircleDomain`;
//! - IntImpParGen.cxx: `NormalizeOnDomain`, `DeterminePosition`, `DetermineTransition` (both overloads);
//! - IntImpParGen_Tool.cxx: the `Determine_Transition` variant with gp::Resolution thresholds.

use crate::intres2d::{Domain, Position, Situation, Transition, TypeTrans};
use occt_gp::{Pnt2d, Vec2d};
use std::f64::consts::PI;

/// `PIpPI` of IntCurve_IntConicConic_Tool.hxx (M_PI + M_PI).
pub(crate) const PIPPI: f64 = PI + PI;
/// gp::Resolution()
pub(crate) const RESOLUTION: f64 = f64::MIN_POSITIVE;

/// `Interval` of IntCurve_IntConicConic_Tool: a (possibly half-infinite) interval on a line.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Interval {
    pub binf: f64,
    pub bsup: f64,
    pub has_first_bound: bool,
    pub has_last_bound: bool,
    pub is_null: bool,
}

impl Default for Interval {
    fn default() -> Self {
        Interval { binf: 0.0, bsup: 0.0, has_first_bound: false, has_last_bound: false, is_null: true }
    }
}

impl Interval {
    /// Interval(a, b): bounded, sorted.
    pub fn new(a: f64, b: f64) -> Self {
        let (binf, bsup) = if a < b { (a, b) } else { (b, a) };
        Interval { binf, bsup, has_first_bound: true, has_last_bound: true, is_null: false }
    }
    /// Interval(Domain): the domain widened by its tolerances.
    pub fn from_domain(d: &Domain) -> Self {
        let mut i = Interval { is_null: false, ..Default::default() };
        if d.has_first_point() {
            i.has_first_bound = true;
            i.binf = d.fp() - d.ft();
        }
        if d.has_last_point() {
            i.has_last_bound = true;
            i.bsup = d.lp() + d.lt();
        }
        i
    }
    pub fn length(&self) -> f64 {
        if self.is_null {
            -1.0
        } else {
            (self.bsup - self.binf).abs()
        }
    }
    pub fn intersection_with_bounded(&self, inter: &Interval) -> Interval {
        if self.is_null || inter.is_null {
            return Interval::default();
        }
        if !(self.has_first_bound || self.has_last_bound) {
            return Interval::new(inter.binf, inter.bsup);
        }
        let a = if self.has_first_bound {
            if inter.bsup < self.binf {
                return Interval::default();
            }
            if inter.binf < self.binf {
                self.binf
            } else {
                inter.binf
            }
        } else {
            inter.binf
        };
        let b = if self.has_last_bound {
            if inter.binf > self.bsup {
                return Interval::default();
            }
            if inter.bsup > self.bsup {
                self.bsup
            } else {
                inter.bsup
            }
        } else {
            inter.bsup
        };
        Interval::new(a, b)
    }
}

/// `PeriodicInterval` of IntCurve_IntConicConic_Tool: an arc of [0, 2pi) (Bsup may exceed 2pi).
#[derive(Clone, Copy, Debug)]
pub(crate) struct PeriodicInterval {
    pub binf: f64,
    pub bsup: f64,
    pub isnull: bool,
}

impl Default for PeriodicInterval {
    fn default() -> Self {
        PeriodicInterval { binf: 0.0, bsup: 0.0, isnull: true }
    }
}

impl PeriodicInterval {
    pub fn set_null(&mut self) {
        self.isnull = true;
    }
    pub fn is_null(&self) -> bool {
        self.isnull
    }
    pub fn complement(&mut self) {
        if !self.isnull {
            let t = self.binf;
            self.binf = self.bsup;
            self.bsup = t + PIPPI;
            if self.binf > PIPPI {
                self.binf -= PIPPI;
                self.bsup -= PIPPI;
            }
        }
    }
    pub fn length(&self) -> f64 {
        if self.isnull {
            -100.0
        } else {
            (self.bsup - self.binf).abs()
        }
    }
    /// PeriodicInterval(Domain): the raw domain bounds (-1 and 20 stand for missing bounds).
    pub fn from_domain(d: &Domain) -> Self {
        PeriodicInterval {
            binf: if d.has_first_point() { d.fp() } else { -1.0 },
            bsup: if d.has_last_point() { d.lp() } else { 20.0 },
            isnull: false,
        }
    }
    pub fn new(a: f64, b: f64) -> Self {
        let mut p = PeriodicInterval { binf: a, bsup: b, isnull: false };
        if (b - a) < PIPPI {
            p.normalize();
        }
        p
    }
    pub fn set_values(&mut self, a: f64, b: f64) {
        *self = PeriodicInterval::new(a, b);
    }
    pub fn normalize(&mut self) {
        if !self.isnull {
            while self.binf > PIPPI {
                self.binf -= PIPPI;
            }
            while self.binf < 0.0 {
                self.binf += PIPPI;
            }
            while self.bsup < self.binf {
                self.bsup += PIPPI;
            }
            while self.bsup >= (self.binf + PIPPI) {
                self.bsup -= PIPPI;
            }
        }
    }
    /// FirstIntersection(I): note that OCCT shifts the argument in place.
    pub fn first_intersection(&self, pinter: &mut PeriodicInterval) -> PeriodicInterval {
        if pinter.isnull || self.isnull {
            return PeriodicInterval::default();
        }
        if self.length() >= PIPPI {
            return PeriodicInterval::new(pinter.binf, pinter.bsup);
        }
        if pinter.length() >= PIPPI {
            return PeriodicInterval::new(self.binf, self.bsup);
        }
        if pinter.bsup <= self.binf {
            while pinter.binf <= self.binf && pinter.bsup <= self.binf {
                pinter.binf += PIPPI;
                pinter.bsup += PIPPI;
            }
        }
        if pinter.binf >= self.bsup {
            while pinter.binf >= self.bsup && pinter.bsup >= self.bsup {
                pinter.binf -= PIPPI;
                pinter.bsup -= PIPPI;
            }
        }
        if (pinter.bsup < self.binf) || (pinter.binf > self.bsup) {
            return PeriodicInterval::default();
        }
        let a = if pinter.binf > self.binf { pinter.binf } else { self.binf };
        let b = if pinter.bsup < self.bsup { pinter.bsup } else { self.bsup };
        PeriodicInterval::new(a, b)
    }
    pub fn second_intersection(&self, pinter: &PeriodicInterval) -> PeriodicInterval {
        if pinter.isnull || self.isnull || self.length() >= PIPPI || pinter.length() >= PIPPI {
            return PeriodicInterval::default();
        }
        let mut pinf = pinter.binf + PIPPI;
        let mut psup = pinter.bsup + PIPPI;
        if pinf > self.bsup {
            pinf = pinter.binf - PIPPI;
            psup = pinter.bsup - PIPPI;
        }
        if (psup < self.binf) || (pinf > self.bsup) {
            return PeriodicInterval::default();
        }
        let a = if pinf > self.binf { pinf } else { self.binf };
        let b = if psup < self.bsup { psup } else { self.bsup };
        PeriodicInterval::new(a, b)
    }
}

/// `TOLERANCE_ANGULAIRE` of IntCurve_IntConicConic_Tool.cxx and IntImpParGen.cxx.
const TOL_ANG_TOOL: f64 = 0.00000001;

/// Determine_Transition_LC (IntCurve_IntConicConic_Tool.cxx). `Tan1` is normalised in place on a touch, as in
/// OCCT (callers reuse it).
#[allow(clippy::too_many_arguments)]
pub(crate) fn determine_transition_lc(
    pos1: Position,
    tan1: &mut Vec2d,
    norm1: &Vec2d,
    t1: &mut Transition,
    pos2: Position,
    tan2: &mut Vec2d,
    norm2: &Vec2d,
    t2: &mut Transition,
) {
    let sgn = tan1.crossed(tan2);
    let norm = tan1.magnitude() * tan2.magnitude();
    if sgn.abs() <= TOL_ANG_TOOL * norm {
        let opos = tan1.dot(tan2) < 0.0;
        // gp_Vec2d::Normalize throws on a null vector; a touch with a null tangent cannot reach here unless both
        // tangents are null, where OCCT's release build divides by zero. Mirror the division.
        normalize_unchecked(tan1);
        let nrm = Vec2d::new(-tan1.y(), tan1.x());
        let val1 = nrm.dot(norm1);
        let val2 = nrm.dot(norm2);
        if (val1 - val2).abs() <= RESOLUTION {
            t1.set_value_touch(true, pos1, Situation::Unknown, opos);
            t2.set_value_touch(true, pos2, Situation::Unknown, opos);
        } else if val2 > val1 {
            t2.set_value_touch(true, pos2, Situation::Inside, opos);
            t1.set_value_touch(true, pos1, if opos { Situation::Inside } else { Situation::Outside }, opos);
        } else {
            t2.set_value_touch(true, pos2, Situation::Outside, opos);
            t1.set_value_touch(true, pos1, if opos { Situation::Outside } else { Situation::Inside }, opos);
        }
    } else if sgn < 0.0 {
        t1.set_value(false, pos1, TypeTrans::In);
        t2.set_value(false, pos2, TypeTrans::Out);
    } else {
        t1.set_value(false, pos1, TypeTrans::Out);
        t2.set_value(false, pos2, TypeTrans::In);
    }
}

/// gp_Vec2d::Normalize without the null check (`D = Magnitude(); x /= D; y /= D`).
#[inline]
pub(crate) fn normalize_unchecked(v: &mut Vec2d) {
    let d = v.magnitude();
    let (x, y) = (v.x() / d, v.y() / d);
    v.set_coord(x, y);
}

/// NormalizeOnCircleDomain (IntCurve_IntConicConic_Tool.cxx).
pub(crate) fn normalize_on_circle_domain(param: f64, d: &Domain) -> f64 {
    let mut p = param;
    while p < d.fp() {
        p += PIPPI;
    }
    while p > d.lp() {
        p -= PIPPI;
    }
    p
}

/// IntImpParGen::NormalizeOnDomain
pub(crate) fn normalize_on_domain(param: f64, d: &Domain) -> f64 {
    let mut m = param;
    if d.is_closed() {
        let (t, mut periode) = d.equivalent_parameters();
        periode -= t;
        while m < d.fp() && m + periode < d.lp() {
            m += periode;
        }
        while m > d.lp() && m - periode > d.fp() {
            m -= periode;
        }
    }
    m
}

/// IntImpParGen::DeterminePosition
pub(crate) fn determine_position(d: &Domain, pnt: &Pnt2d, param: f64) -> Position {
    let mut pos = Position::Middle;
    if d.has_first_point() && pnt.distance(d.fpt()) <= d.ft() {
        pos = Position::Head;
    }
    if d.has_last_point() && pnt.distance(d.lpt()) <= d.lt() {
        if pos == Position::Head {
            if (param - d.lp()).abs() < (param - d.fp()).abs() {
                pos = Position::End;
            }
        } else {
            pos = Position::End;
        }
    }
    pos
}

/// `DERIVEE_PREMIERE_NULLE` of IntImpParGen.cxx.
const DERIVEE_PREMIERE_NULLE: f64 = 0.000000000001;

/// IntImpParGen::DetermineTransition (with the normals). Tangents may be replaced by the normals, in place.
#[allow(clippy::too_many_arguments)]
pub(crate) fn determine_transition(
    pos1: Position,
    tan1: &mut Vec2d,
    norm1: &Vec2d,
    t1: &mut Transition,
    pos2: Position,
    tan2: &mut Vec2d,
    norm2: &Vec2d,
    t2: &mut Transition,
) {
    let mut courbure1 = true;
    let mut courbure2 = true;
    let mut decide = true;
    t1.set_position(pos1);
    t2.set_position(pos2);
    if tan1.square_magnitude() <= DERIVEE_PREMIERE_NULLE {
        *tan1 = *norm1;
        courbure1 = false;
        if tan1.square_magnitude() <= DERIVEE_PREMIERE_NULLE {
            decide = false;
        }
    }
    if tan2.square_magnitude() <= DERIVEE_PREMIERE_NULLE {
        *tan2 = *norm2;
        courbure2 = false;
        if tan2.square_magnitude() <= DERIVEE_PREMIERE_NULLE {
            decide = false;
        }
    }
    if !decide {
        t1.set_value_undecided(pos1);
        t2.set_value_undecided(pos2);
        return;
    }
    let sgn = tan1.crossed(tan2);
    let norm = tan1.magnitude() * tan2.magnitude();
    if sgn.abs() <= TOL_ANG_TOOL * norm {
        let opos = tan1.dot(tan2) < 0.0;
        if !(courbure1 || courbure2) {
            t1.set_value_touch(true, pos1, Situation::Unknown, opos);
            t2.set_value_touch(true, pos2, Situation::Unknown, opos);
        } else {
            let nrm = Vec2d::new(-tan1.y(), tan1.x());
            let val1 = if !courbure1 { 0.0 } else { nrm.dot(norm1) };
            let val2 = if !courbure2 { 0.0 } else { nrm.dot(norm2) };
            if (val1 - val2).abs() <= TOL_ANG_TOOL {
                t1.set_value_touch(true, pos1, Situation::Unknown, opos);
                t2.set_value_touch(true, pos2, Situation::Unknown, opos);
            } else if val2 > val1 {
                t2.set_value_touch(true, pos2, Situation::Inside, opos);
                t1.set_value_touch(true, pos1, if opos { Situation::Inside } else { Situation::Outside }, opos);
            } else {
                t2.set_value_touch(true, pos2, Situation::Outside, opos);
                t1.set_value_touch(true, pos1, if opos { Situation::Outside } else { Situation::Inside }, opos);
            }
        }
    } else if sgn < 0.0 {
        t1.set_value(false, pos1, TypeTrans::In);
        t2.set_value(false, pos2, TypeTrans::Out);
    } else {
        t1.set_value(false, pos1, TypeTrans::Out);
        t2.set_value(false, pos2, TypeTrans::In);
    }
}

/// IntImpParGen::DetermineTransition without normals: false when undecidable (null tangent or touch).
pub(crate) fn determine_transition_tan(
    pos1: Position,
    tan1: &Vec2d,
    t1: &mut Transition,
    pos2: Position,
    tan2: &Vec2d,
    t2: &mut Transition,
) -> bool {
    t1.set_position(pos1);
    t2.set_position(pos2);
    let m1 = tan1.magnitude();
    if m1 <= DERIVEE_PREMIERE_NULLE {
        return false;
    }
    let m2 = tan2.magnitude();
    if m2 <= DERIVEE_PREMIERE_NULLE {
        return false;
    }
    let sgn = tan1.crossed(tan2);
    let norm = m1 * m2;
    if sgn.abs() <= TOL_ANG_TOOL * norm {
        return false;
    } else if sgn < 0.0 {
        t1.set_value(false, pos1, TypeTrans::In);
        t2.set_value(false, pos2, TypeTrans::Out);
    } else {
        t1.set_value(false, pos1, TypeTrans::Out);
        t2.set_value(false, pos2, TypeTrans::In);
    }
    true
}
