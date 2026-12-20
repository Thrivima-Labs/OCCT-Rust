//! Port of IntPatch_TheIWLineOfTheIWalking (IntWalk_IWLine as instantiated by IntPatch_TheIWalking:
//! IntPatch_TheIWLineOfTheIWalking.hxx and _0.cxx): one line built by the implicit/parametric walk, with its
//! end statuses, the path points it starts and stops on, its passing points and one tangent vector.

use crate::intsurf::path_point::PathPoint;
use crate::intsurf::{LineOn2S, PntOn2S};
use crate::{Error, Result};
use occt_gp::Vec3;

/// IntPatch_TheIWLineOfTheIWalking.
#[derive(Clone, Debug)]
pub struct IWLine {
    line: LineOn2S,
    couple: Vec<(i32, i32)>,
    closed: bool,
    has_first: bool,
    has_last: bool,
    first_index: i32,
    last_index: i32,
    the_first_point: PathPoint,
    the_last_point: PathPoint,
    indextg: i32,
    vcttg: Vec3,
    istgtbeg: bool,
    istgtend: bool,
}

impl Default for IWLine {
    fn default() -> Self {
        IWLine::new()
    }
}

impl IWLine {
    pub fn new() -> IWLine {
        IWLine {
            line: LineOn2S::new(),
            couple: Vec::new(),
            closed: false,
            has_first: false,
            has_last: false,
            first_index: -1,
            last_index: -1,
            the_first_point: PathPoint::default(),
            the_last_point: PathPoint::default(),
            indextg: -1,
            vcttg: Vec3::default(),
            istgtbeg: false,
            istgtend: false,
        }
    }
    /// Reverse: the points, and the line indices of the passing couples.
    pub fn reverse(&mut self) {
        self.line.reverse();
        let n = self.line.nb_points();
        for c in &mut self.couple {
            *c = (n - c.0 + 1, c.1);
        }
    }
    /// Cut(Index): drops the points from Index on.
    pub fn cut(&mut self, index: i32) {
        let _lost = self.line.split(index);
    }
    pub fn add_point(&mut self, p: &PntOn2S) {
        self.line.add(p);
    }
    /// AddStatusFirst(Closed, HasFirst)
    pub fn add_status_first(&mut self, closed: bool, has_first: bool) {
        self.closed = closed;
        self.has_first = has_first;
    }
    /// AddStatusFirst(Closed, HasFirst, Index, P)
    pub fn add_status_first_pt(&mut self, closed: bool, has_first: bool, index: i32, p: &PathPoint) {
        self.closed = closed;
        self.has_first = has_first;
        self.first_index = index;
        self.the_first_point = p.clone();
    }
    pub fn add_status_first_last(&mut self, closed: bool, has_first: bool, has_last: bool) {
        self.closed = closed;
        self.has_first = has_first;
        self.has_last = has_last;
    }
    pub fn add_status_last(&mut self, has_last: bool) {
        self.has_last = has_last;
    }
    /// AddStatusLast(HasLast, Index, P)
    pub fn add_status_last_pt(&mut self, has_last: bool, index: i32, p: &PathPoint) {
        self.has_last = has_last;
        self.last_index = index;
        self.the_last_point = p.clone();
    }
    /// AddIndexPassing(Index): the passing point Index is met at the next point of the line.
    pub fn add_index_passing(&mut self, index: i32) {
        self.couple.push((self.line.nb_points() + 1, index));
    }
    pub fn set_tangent_vector(&mut self, v: &Vec3, index: i32) {
        self.indextg = index;
        self.vcttg = *v;
    }
    pub fn set_tangency_at_begining(&mut self, is_tangent: bool) {
        self.istgtbeg = is_tangent;
    }
    pub fn set_tangency_at_end(&mut self, is_tangent: bool) {
        self.istgtend = is_tangent;
    }
    pub fn nb_points(&self) -> i32 {
        self.line.nb_points()
    }
    pub fn value(&self, index: i32) -> &PntOn2S {
        self.line.value(index)
    }
    pub fn line(&self) -> &LineOn2S {
        &self.line
    }
    pub fn line_mut(&mut self) -> &mut LineOn2S {
        &mut self.line
    }
    /// The line, taken out (the WLine of ImpPrm shares OCCT's handle; the walk is not read again).
    pub fn take_line(&mut self) -> LineOn2S {
        std::mem::take(&mut self.line)
    }
    pub fn is_closed(&self) -> bool {
        self.closed
    }
    pub fn has_first_point(&self) -> bool {
        self.has_first
    }
    pub fn has_last_point(&self) -> bool {
        self.has_last
    }
    /// FirstPoint: DomainError without a first point.
    pub fn first_point(&self) -> Result<&PathPoint> {
        if !self.has_first {
            return Err(Error::Domain("IntPatch_TheIWLineOfTheIWalking::FirstPoint"));
        }
        Ok(&self.the_first_point)
    }
    pub fn first_point_index(&self) -> Result<i32> {
        if !self.has_first {
            return Err(Error::Domain("IntPatch_TheIWLineOfTheIWalking::FirstPointIndex"));
        }
        Ok(self.first_index)
    }
    pub fn last_point(&self) -> Result<&PathPoint> {
        if !self.has_last {
            return Err(Error::Domain("IntPatch_TheIWLineOfTheIWalking::LastPoint"));
        }
        Ok(&self.the_last_point)
    }
    pub fn last_point_index(&self) -> Result<i32> {
        if !self.has_last {
            return Err(Error::Domain("IntPatch_TheIWLineOfTheIWalking::LastPointIndex"));
        }
        Ok(self.last_index)
    }
    pub fn nb_passing_point(&self) -> i32 {
        self.couple.len() as i32
    }
    /// PassingPoint(Index) -> (IndexLine, IndexPnts), 1-based.
    pub fn passing_point(&self, index: i32) -> (i32, i32) {
        self.couple[(index - 1) as usize]
    }
    /// TangentVector(Index) -> (vector, index)
    pub fn tangent_vector(&self) -> (Vec3, i32) {
        (self.vcttg, self.indextg)
    }
    pub fn is_tangent_at_begining(&self) -> bool {
        self.istgtbeg
    }
    pub fn is_tangent_at_end(&self) -> bool {
        self.istgtend
    }
}
