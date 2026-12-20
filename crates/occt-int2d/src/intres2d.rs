//! IntRes2d (ModelingAlgorithms/TKGeomAlgo/IntRes2d): the results of a 2D curve/curve intersection.
//!
//! IntRes2d_Position, IntRes2d_TypeTrans, IntRes2d_Situation, IntRes2d_Transition, IntRes2d_IntersectionPoint,
//! IntRes2d_IntersectionSegment, IntRes2d_Domain and IntRes2d_Intersection (the base class every intersector
//! derives from: its point/segment lists, `Insert`, `Append`, `SetValues`).
//!
//! Accessors that OCCT guards in inline header code (`Transition::IsTangent` on an undecided transition,
//! `Domain::FirstParameter` without a first point, `Intersection::NbPoints` before `Perform`, ...) throw in
//! release OCCT too, so they return `Err` here.

use crate::error::{Error, Result};
use occt_gp::precision;
use occt_gp::Pnt2d;

/// IntRes2d_Position: where an intersection point lies on a curve's domain.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Position {
    Head,
    Middle,
    End,
}

/// IntRes2d_TypeTrans
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TypeTrans {
    In,
    Out,
    Touch,
    Undecided,
}

/// IntRes2d_Situation
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Situation {
    Inside,
    Outside,
    Unknown,
}

/// IntRes2d_Transition: the transition of one curve at an intersection point.
///
/// All five fields are stored even when the accessors hide them, because OCCT's partial `SetValue` overloads
/// leave the others untouched and a later `SetValue` can expose them again.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Transition {
    pub(crate) tangent: bool,
    pub(crate) posit: Position,
    pub(crate) typetra: TypeTrans,
    pub(crate) situat: Situation,
    pub(crate) oppos: bool,
}

impl Default for Transition {
    fn default() -> Self {
        Transition {
            tangent: true,
            posit: Position::Middle,
            typetra: TypeTrans::Undecided,
            situat: Situation::Unknown,
            oppos: false,
        }
    }
}

impl Transition {
    /// IntRes2d_Transition(Tangent, Pos, Type)
    #[inline]
    pub fn new(tangent: bool, pos: Position, typ: TypeTrans) -> Self {
        Transition { tangent, posit: pos, typetra: typ, situat: Situation::Unknown, oppos: false }
    }
    /// IntRes2d_Transition(Tangent, Pos, Situ, Oppos): a Touch transition.
    #[inline]
    pub fn new_touch(tangent: bool, pos: Position, situ: Situation, oppos: bool) -> Self {
        Transition { tangent, posit: pos, typetra: TypeTrans::Touch, situat: situ, oppos }
    }
    /// IntRes2d_Transition(Pos): an undecided transition.
    #[inline]
    pub fn new_undecided(pos: Position) -> Self {
        Transition {
            tangent: true,
            posit: pos,
            typetra: TypeTrans::Undecided,
            situat: Situation::Unknown,
            oppos: false,
        }
    }
    /// SetValue(Tangent, Pos, Type)
    #[inline]
    pub fn set_value(&mut self, tangent: bool, pos: Position, typ: TypeTrans) {
        self.tangent = tangent;
        self.posit = pos;
        self.typetra = typ;
    }
    /// SetValue(Tangent, Pos, Situ, Oppos)
    #[inline]
    pub fn set_value_touch(&mut self, tangent: bool, pos: Position, situ: Situation, oppos: bool) {
        self.tangent = tangent;
        self.posit = pos;
        self.typetra = TypeTrans::Touch;
        self.situat = situ;
        self.oppos = oppos;
    }
    /// SetValue(Pos)
    #[inline]
    pub fn set_value_undecided(&mut self, pos: Position) {
        self.posit = pos;
        self.typetra = TypeTrans::Undecided;
    }
    #[inline]
    pub fn set_position(&mut self, pos: Position) {
        self.posit = pos;
    }
    #[inline]
    pub fn position_on_curve(&self) -> Position {
        self.posit
    }
    #[inline]
    pub fn transition_type(&self) -> TypeTrans {
        self.typetra
    }
    /// IsTangent: Standard_DomainError on an undecided transition.
    #[inline]
    pub fn is_tangent(&self) -> Result<bool> {
        if self.typetra == TypeTrans::Undecided {
            return Err(Error::Domain("IntRes2d_Transition::IsTangent"));
        }
        Ok(self.tangent)
    }
    /// Situation: Standard_DomainError unless the transition is Touch.
    #[inline]
    pub fn situation(&self) -> Result<Situation> {
        if self.typetra != TypeTrans::Touch {
            return Err(Error::Domain("IntRes2d_Transition::Situation"));
        }
        Ok(self.situat)
    }
    /// IsOpposite: Standard_DomainError unless the transition is Touch.
    #[inline]
    pub fn is_opposite(&self) -> Result<bool> {
        if self.typetra != TypeTrans::Touch {
            return Err(Error::Domain("IntRes2d_Transition::IsOpposite"));
        }
        Ok(self.oppos)
    }
}

/// IntRes2d_IntersectionPoint
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntersectionPoint {
    pt: Pnt2d,
    p1: f64,
    p2: f64,
    trans1: Transition,
    trans2: Transition,
}

impl Default for IntersectionPoint {
    fn default() -> Self {
        IntersectionPoint {
            pt: Pnt2d::new(0.0, 0.0),
            p1: precision::REAL_LAST,
            p2: precision::REAL_LAST,
            trans1: Transition::default(),
            trans2: Transition::default(),
        }
    }
}

impl IntersectionPoint {
    /// IntRes2d_IntersectionPoint(P, Uc1, Uc2, Trans1, Trans2, ReversedFlag)
    #[inline]
    pub fn new(p: Pnt2d, uc1: f64, uc2: f64, t1: Transition, t2: Transition, reversed: bool) -> Self {
        if reversed {
            IntersectionPoint { pt: p, p1: uc2, p2: uc1, trans1: t2, trans2: t1 }
        } else {
            IntersectionPoint { pt: p, p1: uc1, p2: uc2, trans1: t1, trans2: t2 }
        }
    }
    /// SetValues(P, Uc1, Uc2, Trans1, Trans2, ReversedFlag)
    #[inline]
    pub fn set_values(&mut self, p: Pnt2d, uc1: f64, uc2: f64, t1: Transition, t2: Transition, reversed: bool) {
        *self = IntersectionPoint::new(p, uc1, uc2, t1, t2, reversed);
    }
    #[inline]
    pub fn value(&self) -> &Pnt2d {
        &self.pt
    }
    #[inline]
    pub fn param_on_first(&self) -> f64 {
        self.p1
    }
    #[inline]
    pub fn param_on_second(&self) -> f64 {
        self.p2
    }
    #[inline]
    pub fn transition_of_first(&self) -> &Transition {
        &self.trans1
    }
    #[inline]
    pub fn transition_of_second(&self) -> &Transition {
        &self.trans2
    }
}

/// IntRes2d_IntersectionSegment
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct IntersectionSegment {
    oppos: bool,
    first: bool,
    last: bool,
    ptfirst: IntersectionPoint,
    ptlast: IntersectionPoint,
}

impl IntersectionSegment {
    /// IntRes2d_IntersectionSegment(P1, P2, Oppos, ReverseFlag)
    #[inline]
    pub fn new(p1: IntersectionPoint, p2: IntersectionPoint, oppos: bool, reverse: bool) -> Self {
        if reverse && oppos {
            IntersectionSegment { oppos, first: true, last: true, ptfirst: p2, ptlast: p1 }
        } else {
            IntersectionSegment { oppos, first: true, last: true, ptfirst: p1, ptlast: p2 }
        }
    }
    /// IntRes2d_IntersectionSegment(P, First, Oppos, ReverseFlag): a half-infinite segment.
    pub fn new_half(p: IntersectionPoint, first: bool, oppos: bool, reverse: bool) -> Self {
        let mut s = IntersectionSegment { oppos, ..Default::default() };
        let as_first = if reverse && oppos { !first } else { first };
        if as_first {
            s.first = true;
            s.ptfirst = p;
        } else {
            s.last = true;
            s.ptlast = p;
        }
        s
    }
    /// IntRes2d_IntersectionSegment(Oppos): an infinite segment.
    #[inline]
    pub fn new_infinite(oppos: bool) -> Self {
        IntersectionSegment { oppos, ..Default::default() }
    }
    #[inline]
    pub fn is_opposite(&self) -> bool {
        self.oppos
    }
    #[inline]
    pub fn has_first_point(&self) -> bool {
        self.first
    }
    #[inline]
    pub fn has_last_point(&self) -> bool {
        self.last
    }
    /// FirstPoint: Standard_DomainError without a first point.
    #[inline]
    pub fn first_point(&self) -> Result<&IntersectionPoint> {
        if !self.first {
            return Err(Error::Domain("IntRes2d_IntersectionSegment::FirstPoint"));
        }
        Ok(&self.ptfirst)
    }
    /// LastPoint: Standard_DomainError without a last point.
    #[inline]
    pub fn last_point(&self) -> Result<&IntersectionPoint> {
        if !self.last {
            return Err(Error::Domain("IntRes2d_IntersectionSegment::LastPoint"));
        }
        Ok(&self.ptlast)
    }
}

#[inline]
fn limit_infinite(v: f64) -> f64 {
    let inf = precision::infinite();
    if v.abs() > inf {
        if v > 0.0 {
            inf
        } else {
            -inf
        }
    } else {
        v
    }
}

/// IntRes2d_Domain: the parameter range of a curve taking part in an intersection, with the end points and
/// their tolerances, and optionally the period of a closed curve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Domain {
    status: i32,
    first_param: f64,
    last_param: f64,
    first_tol: f64,
    last_tol: f64,
    first_point: Pnt2d,
    last_point: Pnt2d,
    periodfirst: f64,
    periodlast: f64,
}

impl Default for Domain {
    fn default() -> Self {
        Domain {
            status: 0,
            first_param: 0.0,
            last_param: 0.0,
            first_tol: 0.0,
            last_tol: 0.0,
            first_point: Pnt2d::new(0.0, 0.0),
            last_point: Pnt2d::new(0.0, 0.0),
            periodfirst: 0.0,
            periodlast: 0.0,
        }
    }
}

impl Domain {
    /// IntRes2d_Domain(Pnt1, Par1, Tol1, Pnt2, Par2, Tol2): a bounded domain.
    pub fn new(pnt1: &Pnt2d, par1: f64, tol1: f64, pnt2: &Pnt2d, par2: f64, tol2: f64) -> Self {
        let mut d = Domain::default();
        d.set_values(pnt1, par1, tol1, pnt2, par2, tol2);
        d
    }
    /// IntRes2d_Domain(Pnt, Par, Tol, First): a half-infinite domain.
    pub fn new_half(pnt: &Pnt2d, par: f64, tol: f64, first: bool) -> Self {
        let mut d = Domain::default();
        d.set_values_half(pnt, par, tol, first);
        d
    }
    /// SetValues(Pnt1, Par1, Tol1, Pnt2, Par2, Tol2)
    pub fn set_values(&mut self, pnt1: &Pnt2d, par1: f64, tol1: f64, pnt2: &Pnt2d, par2: f64, tol2: f64) {
        self.status = 3;
        self.periodfirst = 0.0;
        self.periodlast = 0.0;
        self.first_param = limit_infinite(par1);
        self.first_point = Pnt2d::new(limit_infinite(pnt1.x()), limit_infinite(pnt1.y()));
        self.first_tol = tol1;
        self.last_param = limit_infinite(par2);
        self.last_point = Pnt2d::new(limit_infinite(pnt2.x()), limit_infinite(pnt2.y()));
        self.last_tol = tol2;
    }
    /// SetValues(): an infinite domain.
    pub fn set_values_infinite(&mut self) {
        self.status = 0;
        self.periodfirst = 0.0;
        self.periodlast = 0.0;
    }
    /// SetValues(Pnt, Par, Tol, First)
    pub fn set_values_half(&mut self, pnt: &Pnt2d, par: f64, tol: f64, first: bool) {
        self.periodfirst = 0.0;
        self.periodlast = 0.0;
        if first {
            self.status = 1;
            self.first_param = limit_infinite(par);
            self.first_point = Pnt2d::new(limit_infinite(pnt.x()), limit_infinite(pnt.y()));
            self.first_tol = tol;
        } else {
            self.status = 2;
            self.last_param = limit_infinite(par);
            self.last_point = Pnt2d::new(limit_infinite(pnt.x()), limit_infinite(pnt.y()));
            self.last_tol = tol;
        }
    }
    /// SetEquivalentParameters: Standard_DomainError unless the domain is bounded.
    pub fn set_equivalent_parameters(&mut self, p_first: f64, p_last: f64) -> Result<()> {
        if (self.status & 3) != 3 {
            return Err(Error::Domain("IntRes2d_Domain::SetEquivalentParameters"));
        }
        self.status |= 4;
        self.periodfirst = p_first;
        self.periodlast = p_last;
        Ok(())
    }
    #[inline]
    pub fn has_first_point(&self) -> bool {
        (self.status & 1) != 0
    }
    #[inline]
    pub fn has_last_point(&self) -> bool {
        (self.status & 2) != 0
    }
    #[inline]
    pub fn is_closed(&self) -> bool {
        (self.status & 4) != 0
    }
    #[inline]
    pub fn first_parameter(&self) -> Result<f64> {
        if !self.has_first_point() {
            return Err(Error::Domain("IntRes2d_Domain::FirstParameter"));
        }
        Ok(self.first_param)
    }
    #[inline]
    pub fn first_point(&self) -> Result<&Pnt2d> {
        if !self.has_first_point() {
            return Err(Error::Domain("IntRes2d_Domain::FirstPoint"));
        }
        Ok(&self.first_point)
    }
    #[inline]
    pub fn first_tolerance(&self) -> Result<f64> {
        if !self.has_first_point() {
            return Err(Error::Domain("IntRes2d_Domain::FirstTolerance"));
        }
        Ok(self.first_tol)
    }
    #[inline]
    pub fn last_parameter(&self) -> Result<f64> {
        if !self.has_last_point() {
            return Err(Error::Domain("IntRes2d_Domain::LastParameter"));
        }
        Ok(self.last_param)
    }
    #[inline]
    pub fn last_point(&self) -> Result<&Pnt2d> {
        if !self.has_last_point() {
            return Err(Error::Domain("IntRes2d_Domain::LastPoint"));
        }
        Ok(&self.last_point)
    }
    #[inline]
    pub fn last_tolerance(&self) -> Result<f64> {
        if !self.has_last_point() {
            return Err(Error::Domain("IntRes2d_Domain::LastTolerance"));
        }
        Ok(self.last_tol)
    }
    /// EquivalentParameters(zero, zeroplusperiod)
    #[inline]
    pub fn equivalent_parameters(&self) -> (f64, f64) {
        (self.periodfirst, self.periodlast)
    }

    // Unchecked accessors for code paths where OCCT reads the fields after testing HasFirst/LastPoint (or where
    // the domain is bounded by construction).
    #[inline]
    pub(crate) fn fp(&self) -> f64 {
        self.first_param
    }
    #[inline]
    pub(crate) fn lp(&self) -> f64 {
        self.last_param
    }
    #[inline]
    pub(crate) fn ft(&self) -> f64 {
        self.first_tol
    }
    #[inline]
    pub(crate) fn lt(&self) -> f64 {
        self.last_tol
    }
    #[inline]
    pub(crate) fn fpt(&self) -> &Pnt2d {
        &self.first_point
    }
    #[inline]
    pub(crate) fn lpt(&self) -> &Pnt2d {
        &self.last_point
    }
}

/// `PARAMEQUAL` of IntRes2d_Intersection.cxx.
#[inline]
fn param_equal(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-8
}

fn transition_equal(t1: &Transition, t2: &Transition) -> bool {
    if t1.posit == t2.posit && t1.typetra == t2.typetra {
        if t1.typetra == TypeTrans::Touch {
            // IsTangent/Situation/IsOpposite cannot throw on a Touch transition.
            return t1.tangent == t2.tangent && t1.situat == t2.situat && t1.oppos == t2.oppos;
        }
        return true;
    }
    false
}

#[allow(clippy::too_many_arguments)]
fn internal_verify_position(
    t1: &mut Transition,
    t2: &mut Transition,
    p_on_first: f64,
    p_on_second: f64,
    first1: f64,
    last1: f64,
    first2: f64,
    last2: f64,
) {
    if t1.posit != Position::Middle
        && !(param_equal(p_on_first, first1) || param_equal(p_on_first, last1))
        && p_on_first > first1
        && p_on_first < last1
    {
        t1.posit = Position::Middle;
    }
    if t2.posit != Position::Middle
        && !(param_equal(p_on_second, first2) || param_equal(p_on_second, last2))
        && p_on_second > first2
        && p_on_second < last2
    {
        t2.posit = Position::Middle;
    }
}

/// IntRes2d_Intersection: the points and segments found by an intersector.
#[derive(Clone, Debug, Default)]
pub struct Intersection {
    pub(crate) lpnt: Vec<IntersectionPoint>,
    pub(crate) lseg: Vec<IntersectionSegment>,
    pub(crate) done: bool,
    pub(crate) reverse: bool,
}

impl Intersection {
    #[inline]
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// IsEmpty: StdFail_NotDone before a successful Perform.
    pub fn is_empty(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone);
        }
        Ok(self.lpnt.is_empty() && self.lseg.is_empty())
    }
    pub fn nb_points(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone);
        }
        Ok(self.lpnt.len() as i32)
    }
    /// Point(N), 1-based.
    pub fn point(&self, n: i32) -> Result<&IntersectionPoint> {
        if !self.done {
            return Err(Error::NotDone);
        }
        self.lpnt.get((n as usize).wrapping_sub(1)).ok_or(Error::Domain("IntRes2d_Intersection::Point"))
    }
    pub fn nb_segments(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone);
        }
        Ok(self.lseg.len() as i32)
    }
    /// Segment(N), 1-based.
    pub fn segment(&self, n: i32) -> Result<&IntersectionSegment> {
        if !self.done {
            return Err(Error::NotDone);
        }
        self.lseg.get((n as usize).wrapping_sub(1)).ok_or(Error::Domain("IntRes2d_Intersection::Segment"))
    }
    /// The points (valid when done).
    #[inline]
    pub fn points(&self) -> &[IntersectionPoint] {
        &self.lpnt
    }
    /// The segments (valid when done).
    #[inline]
    pub fn segments(&self) -> &[IntersectionSegment] {
        &self.lseg
    }
    #[inline]
    pub fn set_reversed_parameters(&mut self, flag: bool) {
        self.reverse = flag;
    }
    #[inline]
    pub fn reversed_parameters(&self) -> bool {
        self.reverse
    }
    /// ResetFields: clears the lists if a previous Perform was done.
    #[inline]
    pub fn reset_fields(&mut self) {
        if self.done {
            self.lseg.clear();
            self.lpnt.clear();
            self.done = false;
        }
    }
    #[inline]
    pub(crate) fn append_segment(&mut self, s: IntersectionSegment) {
        self.lseg.push(s);
    }
    #[inline]
    pub(crate) fn append_point(&mut self, p: IntersectionPoint) {
        self.lpnt.push(p);
    }

    /// Insert: keeps the points sorted on the first parameter and drops exact duplicates.
    pub fn insert(&mut self, pnt: IntersectionPoint) {
        let n = self.lpnt.len();
        if n == 0 {
            self.lpnt.push(pnt);
            return;
        }
        let u = pnt.p1;
        let mut i = 1usize;
        let mut b = n + 1;
        while i <= n {
            let pi = &self.lpnt[i - 1];
            let ui = pi.p1;
            if ui >= u {
                b = i;
                i = n;
            }
            if param_equal(ui, u)
                && param_equal(pnt.p2, pi.p2)
                && transition_equal(&pnt.trans1, &pi.trans1)
                && transition_equal(&pnt.trans2, &pi.trans2)
            {
                b = 0;
                i = n;
            }
            i += 1;
        }
        if b > n {
            self.lpnt.push(pnt);
        } else if b > 0 {
            self.lpnt.insert(b - 1, pnt);
        }
    }

    /// SetValues(Other): copies the other's results if it is done.
    pub fn set_values(&mut self, other: &Intersection) {
        if other.done {
            self.lseg.clear();
            self.lpnt.clear();
            self.lpnt.extend_from_slice(&other.lpnt);
            self.lseg.extend_from_slice(&other.lseg);
            self.done = true;
        } else {
            self.done = false;
        }
    }

    /// Append(Other, FirstParam1, LastParam1, FirstParam2, LastParam2): merges a sub-intersection, fixing the
    /// positions and joining segments that touch end to end.
    pub fn append_inter(
        &mut self,
        other: &Intersection,
        first_param1: f64,
        last_param1: f64,
        first_param2: f64,
        last_param2: f64,
    ) -> Result<()> {
        if !other.done {
            self.done = false;
            return Ok(());
        }
        for p in &other.lpnt {
            let (mut t1, mut t2) = (p.trans1, p.trans2);
            internal_verify_position(
                &mut t1, &mut t2, p.p1, p.p2, first_param1, last_param1, first_param2, last_param2,
            );
            self.insert(IntersectionPoint::new(p.pt, p.p1, p.p2, t1, t2, false));
        }
        let (mut sm_p1_first, mut sm_p1_second, mut sm_p2_first, mut sm_p2_second) = (0.0, 0.0, 0.0, 0.0);
        for seg in &other.lseg {
            // FirstPoint/LastPoint throw explicitly (not a *_Raise_if), so an infinite segment fails here as in OCCT.
            let p1 = seg.first_point()?;
            let (p1f, p1s) = (p1.p1, p1.p2);
            let (mut p1t1, mut p1t2) = (p1.trans1, p1.trans2);
            let p1pt = p1.pt;
            internal_verify_position(
                &mut p1t1, &mut p1t2, p1f, p1s, first_param1, last_param1, first_param2, last_param2,
            );
            let p2 = seg.last_point()?;
            let (p2f, p2s) = (p2.p1, p2.p2);
            let (mut p2t1, mut p2t2) = (p2.trans1, p2.trans2);
            let p2pt = p2.pt;
            let opposite = seg.oppos;
            internal_verify_position(
                &mut p2t1, &mut p2t2, p2f, p2s, first_param1, last_param1, first_param2, last_param2,
            );
            let mut not_yet_modified = true;
            let an = self.lseg.len();
            let mut j = 0;
            while j < an && not_yet_modified {
                let an_p1 = *self.lseg[j].first_point()?;
                let an_p2 = *self.lseg[j].last_point()?;
                let (an1f, an1s) = (an_p1.p1, an_p1.p2);
                let (an2f, an2s) = (an_p2.p1, an_p2.p2);
                if opposite == self.lseg[j].oppos {
                    // The rebuilt segment copies whole points, so P1/P2 here are the *original* points of
                    // Other's segment (not the position-corrected ones), as in OCCT.
                    let p1c = *p1;
                    let p2c = *p2;
                    if param_equal(p1f, an2f) && param_equal(p1s, an2s) {
                        not_yet_modified = false;
                        self.lseg[j] = IntersectionSegment::new(an_p1, p2c, opposite, false);
                        sm_p1_first = an1f;
                        sm_p1_second = an1s;
                        sm_p2_first = p2f;
                        sm_p2_second = p2s;
                    } else if param_equal(p2f, an1f) && param_equal(p2s, an1s) {
                        not_yet_modified = false;
                        self.lseg[j] = IntersectionSegment::new(p1c, an_p2, opposite, false);
                        sm_p1_first = p1f;
                        sm_p1_second = p1s;
                        sm_p2_first = an2f;
                        sm_p2_second = an2s;
                    }
                    // AnP1/AnP2 are references into lseg(j) in OCCT: after a change above they see the new
                    // segment's end points (the parameters were copied to doubles before).
                    let an_p1 = self.lseg[j].ptfirst;
                    let an_p2 = self.lseg[j].ptlast;
                    if param_equal(p1f, an1f) && param_equal(p1s, an1s) {
                        not_yet_modified = false;
                        self.lseg[j] = IntersectionSegment::new(an_p2, p2c, opposite, false);
                        sm_p1_first = p2f;
                        sm_p1_second = p2s;
                        sm_p2_first = an2f;
                        sm_p2_second = an2s;
                    } else if param_equal(p2f, an2f) && param_equal(p2s, an2s) {
                        not_yet_modified = false;
                        self.lseg[j] = IntersectionSegment::new(p1c, an_p1, opposite, false);
                        sm_p1_first = p1f;
                        sm_p1_second = p1s;
                        sm_p2_first = an1f;
                        sm_p2_second = an1s;
                    }
                }
                j += 1;
            }
            if not_yet_modified {
                self.lseg.push(IntersectionSegment::new(
                    IntersectionPoint::new(p1pt, p1f, p1s, p1t1, p1t2, false),
                    IntersectionPoint::new(p2pt, p2f, p2s, p2t1, p2t2, false),
                    opposite,
                    false,
                ));
            } else {
                self.lpnt.retain(|p| {
                    let (pf, ps) = (p.p1, p.p2);
                    !(((pf >= sm_p1_first && pf <= sm_p2_first) || (pf <= sm_p1_first && pf >= sm_p2_first))
                        && ((ps >= sm_p1_second && ps <= sm_p2_second)
                            || (ps <= sm_p1_second && ps >= sm_p2_second)))
                });
            }
        }
        self.done = true;
        Ok(())
    }
}
