//! Port of IntPatch_RLine.hxx/.lxx/.cxx: an intersection line lying on a restriction arc of one (or both)
//! surfaces, with an optional polygon (an owned LineOn2S; OCCT's handle may be null) and its vertices.

use crate::adaptor::HCurve2d;
use crate::intpatch::line::{deref_base, IType, LineBase, LineTrans};
use crate::intpatch::point::{same_arc, Point};
use crate::intsurf::{LineOn2S, PntOn2S};
use crate::{Error, Result};
use occt_gp::precision::REAL_LAST;
use occt_gp::{Pnt, Pnt2d};

/// IntPatch_RLine.
#[derive(Clone, Debug)]
pub struct RLine {
    pub(crate) base: LineBase,
    arc_on_s1: Option<HCurve2d>,
    arc_on_s2: Option<HCurve2d>,
    on_s1: bool,
    on_s2: bool,
    param_inf1: f64,
    param_sup1: f64,
    param_inf2: f64,
    param_sup2: f64,
    curv: Option<LineOn2S>,
    fipt: bool,
    lapt: bool,
    indf: i32,
    indl: i32,
    svtx: Vec<Point>,
}
deref_base!(RLine);

const NO_POLYGON: Error = Error::Domain("IntPatch_RLine: no polygon");

impl RLine {
    /// The three IntPatch_RLine constructors.
    pub fn new(tang: bool, trans: LineTrans) -> RLine {
        RLine {
            base: LineBase::new(IType::Restriction, tang, trans),
            arc_on_s1: None,
            arc_on_s2: None,
            on_s1: false,
            on_s2: false,
            param_inf1: 0.0,
            param_sup1: 0.0,
            param_inf2: 0.0,
            param_sup2: 0.0,
            curv: None,
            fipt: false,
            lapt: false,
            indf: 0,
            indl: 0,
            svtx: Vec::new(),
        }
    }
    /// AddVertex(Pnt, theIsPrepend)
    pub fn add_vertex(&mut self, pnt: &Point, prepend: bool) {
        if prepend {
            self.svtx.insert(0, pnt.clone());
        } else {
            self.svtx.push(pnt.clone());
        }
    }
    pub fn replace(&mut self, index: i32, pnt: &Point) {
        self.svtx[(index - 1) as usize] = pnt.clone();
    }
    #[inline]
    pub fn set_first_point(&mut self, ind_first: i32) {
        self.fipt = true;
        self.indf = ind_first;
    }
    #[inline]
    pub fn set_last_point(&mut self, ind_last: i32) {
        self.lapt = true;
        self.indl = ind_last;
    }
    /// Add(L): sets the polygon.
    pub fn add(&mut self, l: LineOn2S) {
        self.curv = Some(l);
    }
    /// SetCurve(theNewCurve)
    pub fn set_curve(&mut self, l: Option<LineOn2S>) {
        self.curv = l;
    }
    #[inline]
    pub fn is_arc_on_s1(&self) -> bool {
        self.on_s1
    }
    #[inline]
    pub fn is_arc_on_s2(&self) -> bool {
        self.on_s2
    }
    pub fn set_arc_on_s1(&mut self, a: Option<HCurve2d>) {
        self.arc_on_s1 = a;
        self.on_s1 = true;
    }
    pub fn set_arc_on_s2(&mut self, a: Option<HCurve2d>) {
        self.arc_on_s2 = a;
        self.on_s2 = true;
    }
    pub fn arc_on_s1(&self) -> Option<&HCurve2d> {
        self.arc_on_s1.as_ref()
    }
    pub fn arc_on_s2(&self) -> Option<&HCurve2d> {
        self.arc_on_s2.as_ref()
    }
    /// The stored ParamInf/ParamSup fields (OCCT never sets them: SetParamOnS1/S2 are declared, not defined).
    pub fn raw_params(&self) -> [f64; 4] {
        [self.param_inf1, self.param_sup1, self.param_inf2, self.param_sup2]
    }
    /// ParamOnS1(p1, p2): the range of the vertices' parameters on the line when on an arc of S1, else (0, 0).
    pub fn param_on_s1(&self) -> (f64, f64) {
        self.param_range(self.on_s1)
    }
    pub fn param_on_s2(&self) -> (f64, f64) {
        self.param_range(self.on_s2)
    }
    fn param_range(&self, on: bool) -> (f64, f64) {
        if on {
            let mut a = REAL_LAST;
            let mut b = -a;
            for v in self.svtx.iter().rev() {
                let p = v.parameter_on_line();
                if p < a {
                    a = p;
                }
                if p > b {
                    b = p;
                }
            }
            (a, b)
        } else {
            (0.0, 0.0)
        }
    }
    #[inline]
    pub fn has_first_point(&self) -> bool {
        self.fipt
    }
    #[inline]
    pub fn has_last_point(&self) -> bool {
        self.lapt
    }
    pub fn first_point(&self) -> Result<&Point> {
        if !self.fipt {
            return Err(Error::Domain("IntPatch_RLine::FirstPoint"));
        }
        Ok(self.vertex(self.indf))
    }
    pub fn last_point(&self) -> Result<&Point> {
        if !self.lapt {
            return Err(Error::Domain("IntPatch_RLine::LastPoint"));
        }
        Ok(self.vertex(self.indl))
    }
    pub fn first_last_indices(&self) -> (i32, i32) {
        (self.indf, self.indl)
    }
    #[inline]
    pub fn nb_vertex(&self) -> i32 {
        self.svtx.len() as i32
    }
    #[inline]
    pub fn vertex(&self, index: i32) -> &Point {
        &self.svtx[(index - 1) as usize]
    }
    #[inline]
    pub fn vertex_mut(&mut self, index: i32) -> &mut Point {
        &mut self.svtx[(index - 1) as usize]
    }
    pub fn vertices(&self) -> &[Point] {
        &self.svtx
    }
    /// RemoveVertex(theIndex): OutOfRange outside 1..NbVertex.
    pub fn remove_vertex(&mut self, index: i32) -> Result<()> {
        if index < 1 || index > self.nb_vertex() {
            return Err(Error::OutOfRange("Cannot delete not existing vertex"));
        }
        self.svtx.remove((index - 1) as usize);
        Ok(())
    }
    /// ClearVertexes()
    pub fn clear_vertexes(&mut self) {
        self.svtx.clear();
    }
    #[inline]
    pub fn has_polygon(&self) -> bool {
        self.curv.is_some()
    }
    /// NbPnts: DomainError without a polygon.
    pub fn nb_pnts(&self) -> Result<i32> {
        Ok(self.curv.as_ref().ok_or(NO_POLYGON)?.nb_points())
    }
    /// Point(Index): DomainError without a polygon.
    pub fn point(&self, index: i32) -> Result<&PntOn2S> {
        Ok(self.curv.as_ref().ok_or(NO_POLYGON)?.value(index))
    }
    /// SetPoint(Index, Pnt): replaces a point of the polygon by the vertex's PntOn2S.
    pub fn set_point(&mut self, index: i32, pnt: &Point) -> Result<()> {
        self.curv.as_mut().ok_or(NO_POLYGON)?.set_value(index, pnt.pnt_on_2s());
        Ok(())
    }
    /// Curve(): the polygon (OCCT's possibly null handle).
    pub fn curve(&self) -> Option<&LineOn2S> {
        self.curv.as_ref()
    }
    pub fn curve_mut(&mut self) -> Option<&mut LineOn2S> {
        self.curv.as_mut()
    }
    /// IsOutSurf1Box (OCCT dereferences the null handle without a polygon: DomainError here).
    pub fn is_out_surf1_box(&mut self, p: &Pnt2d) -> Result<bool> {
        Ok(self.curv.as_mut().ok_or(NO_POLYGON)?.is_out_surf1_box(p))
    }
    pub fn is_out_surf2_box(&mut self, p: &Pnt2d) -> Result<bool> {
        Ok(self.curv.as_mut().ok_or(NO_POLYGON)?.is_out_surf2_box(p))
    }
    pub fn is_out_box(&mut self, p: &Pnt) -> Result<bool> {
        Ok(self.curv.as_mut().ok_or(NO_POLYGON)?.is_out_box(p))
    }

    fn v(&self, i: i32) -> &Point {
        &self.svtx[(i - 1) as usize]
    }
    fn remove(&mut self, i: i32) {
        self.svtx.remove((i - 1) as usize);
    }
    fn sort(&mut self, nbvtx: i32) {
        loop {
            let mut sort_is_ok = true;
            for i in 2..=nbvtx {
                if self.v(i - 1).parameter_on_line() > self.v(i).parameter_on_line() {
                    sort_is_ok = false;
                    self.svtx.swap((i - 2) as usize, (i - 1) as usize);
                }
            }
            if sort_is_ok {
                break;
            }
        }
    }

    /// ComputeVertexParameters(Tol) (Tol is unused): removes duplicate vertices (exact equality of parameters),
    /// sorts the vertices and sets the first and last points to 1 and NbVertex.
    pub fn compute_vertex_parameters(&mut self, _tol: f64) {
        let mut nbvtx = self.nb_vertex();
        for on_first in [true, false] {
            loop {
                let mut a_point_deleted = false;
                let mut i = 1;
                while i <= nbvtx && !a_point_deleted {
                    let vi = self.v(i);
                    let (vi_on, vi_other) =
                        if on_first { (vi.is_on_dom_s1(), vi.is_on_dom_s2()) } else { (vi.is_on_dom_s2(), vi.is_on_dom_s1()) };
                    if vi_on && !vi_other {
                        let mut j = 1;
                        while j <= nbvtx && !a_point_deleted {
                            if i != j {
                                let vi = self.v(i);
                                let vj = self.v(j);
                                let (vj_on, vj_other) = if on_first {
                                    (vj.is_on_dom_s1(), vj.is_on_dom_s2())
                                } else {
                                    (vj.is_on_dom_s2(), vj.is_on_dom_s1())
                                };
                                if vj_on
                                    && !vj_other
                                    && vi.parameter_on_line() == vj.parameter_on_line()
                                    && same_arc(vi.arc(on_first), vj.arc(on_first))
                                    && vi.raw_side(on_first).4 == vj.raw_side(on_first).4
                                {
                                    self.remove(j);
                                    nbvtx -= 1;
                                    if self.lapt && self.indl >= j {
                                        self.indl -= 1;
                                    }
                                    if self.fipt && self.indf >= j {
                                        self.indf -= 1;
                                    }
                                    a_point_deleted = true;
                                }
                            }
                            j += 1;
                        }
                    }
                    i += 1;
                }
                if !a_point_deleted {
                    break;
                }
            }
        }

        nbvtx = self.nb_vertex();
        self.sort(nbvtx);

        loop {
            let mut a_point_deleted = false;
            let mut i = 1;
            while i <= nbvtx && !a_point_deleted {
                let mut j = 1;
                while j <= nbvtx && !a_point_deleted {
                    if i != j {
                        let vtx = self.v(i);
                        let vtxm1 = self.v(j);
                        let mut kill = false;
                        let mut killm1 = false;
                        if vtxm1.parameter_on_line() == vtx.parameter_on_line() {
                            let mut restrdiff = false;
                            let prm = |p: &Point, f: bool| p.raw_side(f).4;
                            if vtxm1.is_on_dom_s1() && vtx.is_on_dom_s1() {
                                if same_arc(vtxm1.arc(true), vtx.arc(true)) {
                                    if prm(vtx, true) == prm(vtxm1, true) {
                                        if vtxm1.is_on_dom_s2() {
                                            if !vtx.is_on_dom_s2() || (same_arc(vtxm1.arc(false), vtx.arc(false))
                                                && prm(vtx, false) == prm(vtxm1, false)) {
                                                kill = true;
                                            }
                                        } else if vtx.is_on_dom_s2() {
                                            killm1 = true;
                                        }
                                    }
                                } else {
                                    restrdiff = true;
                                }
                            }
                            if !restrdiff && !(kill || killm1) {
                                if vtxm1.is_on_dom_s2() && vtx.is_on_dom_s2() {
                                    if same_arc(vtxm1.arc(false), vtx.arc(false)) {
                                        if prm(vtx, false) == prm(vtxm1, false) {
                                            if vtxm1.is_on_dom_s1() {
                                                if !vtx.is_on_dom_s1() || (same_arc(vtxm1.arc(true), vtx.arc(true))
                                                    && prm(vtx, true) == prm(vtxm1, true)) {
                                                    kill = true;
                                                }
                                            } else if vtx.is_on_dom_s1() {
                                                killm1 = true;
                                            }
                                        }
                                    } else {
                                        restrdiff = true;
                                    }
                                }
                            }
                            if !restrdiff {
                                if kill {
                                    a_point_deleted = true;
                                    self.remove(i);
                                    nbvtx -= 1;
                                } else if killm1 {
                                    a_point_deleted = true;
                                    self.remove(j);
                                    nbvtx -= 1;
                                }
                            }
                        }
                    }
                    j += 1;
                }
                i += 1;
            }
            if !a_point_deleted {
                break;
            }
        }

        loop {
            let mut sort_is_ok = true;
            let mut i = 2;
            while i <= nbvtx && sort_is_ok {
                let pim1 = self.v(i - 1);
                let pii = self.v(i);
                if pim1.parameter_on_line() == pii.parameter_on_line() {
                    if !pii.is_on_dom_s1() && !pii.is_on_dom_s2() {
                        sort_is_ok = false;
                        self.remove(i);
                        nbvtx -= 1;
                    } else if !pim1.is_on_dom_s1() && !pim1.is_on_dom_s2() {
                        sort_is_ok = false;
                        self.remove(i - 1);
                        nbvtx -= 1;
                    }
                }
                i += 1;
            }
            if sort_is_ok {
                break;
            }
        }

        nbvtx = self.nb_vertex();
        self.sort(nbvtx);
        self.set_first_point(1);
        self.set_last_point(nbvtx);
    }
}
