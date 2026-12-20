//! Port of IntPatch_GLine.hxx/.lxx/.cxx: an intersection line that is a conic (line, circle, ellipse, parabola,
//! hyperbola), with its vertices.

use crate::intpatch::line::{deref_base, IType, LineBase, LineTrans};
use crate::intpatch::point::{same_arc, Point};
use crate::{Error, Result};
use occt_gp::precision::{self, REAL_FIRST, REAL_LAST};
use occt_gp::{Ax2, Circ, Elips, Hypr, Lin, Parab, Pln};
use std::f64::consts::PI;

/// Precision::PConfusion() * 1000.0 (OCCT's local constant, 1e-6).
const PRECISION_P_CONFUSION: f64 = precision::p_confusion() * 1000.0;

/// IntPatch_GLine.
#[derive(Clone, Debug)]
pub struct GLine {
    pub(crate) base: LineBase,
    pos: Ax2,
    par1: f64,
    par2: f64,
    fipt: bool,
    lapt: bool,
    indf: i32,
    indl: i32,
    svtx: Vec<Point>,
}
deref_base!(GLine);

impl GLine {
    fn make(typ: IType, tang: bool, trans: LineTrans, pos: Ax2, par1: f64, par2: f64) -> GLine {
        GLine {
            base: LineBase::new(typ, tang, trans),
            pos,
            par1,
            par2,
            fipt: false,
            lapt: false,
            indf: 0,
            indl: 0,
            svtx: Vec::new(),
        }
    }
    /// IntPatch_GLine(gp_Lin, Tang, ...): the position is gp_Pln(L.Location(), L.Direction()).Position().Ax2().
    pub fn from_lin(l: &Lin, tang: bool, trans: LineTrans) -> Result<GLine> {
        let pos = Pln::from_pnt_dir(*l.location(), *l.direction()).position().ax2()?;
        Ok(GLine::make(IType::Lin, tang, trans, pos, 0.0, 0.0))
    }
    pub fn from_circ(c: &Circ, tang: bool, trans: LineTrans) -> GLine {
        GLine::make(IType::Circle, tang, trans, *c.position(), c.radius(), 0.0)
    }
    pub fn from_elips(e: &Elips, tang: bool, trans: LineTrans) -> GLine {
        GLine::make(IType::Ellipse, tang, trans, *e.position(), e.major_radius(), e.minor_radius())
    }
    pub fn from_parab(p: &Parab, tang: bool, trans: LineTrans) -> GLine {
        GLine::make(IType::Parabola, tang, trans, *p.position(), p.focal(), 0.0)
    }
    pub fn from_hypr(h: &Hypr, tang: bool, trans: LineTrans) -> GLine {
        GLine::make(IType::Hyperbola, tang, trans, *h.position(), h.major_radius(), h.minor_radius())
    }

    /// The stored placement and parameters (pos, par1, par2).
    pub fn raw_geometry(&self) -> (&Ax2, f64, f64) {
        (&self.pos, self.par1, self.par2)
    }

    /// Line(): DomainError unless the line is a Lin.
    pub fn line(&self) -> Result<Lin> {
        if self.base.typ != IType::Lin {
            return Err(Error::Domain("IntPatch_GLine::Line"));
        }
        Ok(Lin::new(*self.pos.axis()))
    }
    pub fn circle(&self) -> Result<Circ> {
        if self.base.typ != IType::Circle {
            return Err(Error::Domain("IntPatch_GLine::Circle"));
        }
        Ok(Circ::new(self.pos, self.par1)?)
    }
    pub fn ellipse(&self) -> Result<Elips> {
        if self.base.typ != IType::Ellipse {
            return Err(Error::Domain("IntPatch_GLine::Ellipse"));
        }
        Ok(Elips::new(self.pos, self.par1, self.par2)?)
    }
    pub fn parabola(&self) -> Result<Parab> {
        if self.base.typ != IType::Parabola {
            return Err(Error::Domain("IntPatch_GLine::Parabola"));
        }
        Ok(Parab::new(self.pos, self.par1)?)
    }
    pub fn hyperbola(&self) -> Result<Hypr> {
        if self.base.typ != IType::Hyperbola {
            return Err(Error::Domain("IntPatch_GLine::Hyperbola"));
        }
        Ok(Hypr::new(self.pos, self.par1, self.par2)?)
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
            return Err(Error::Domain("IntPatch_GLine::FirstPoint"));
        }
        Ok(self.vertex(self.indf))
    }
    pub fn last_point(&self) -> Result<&Point> {
        if !self.lapt {
            return Err(Error::Domain("IntPatch_GLine::LastPoint"));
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

    /// Replace(Index, Pnt): OCCT appends the point and ignores Index (the replacement is commented out).
    pub fn replace(&mut self, _index: i32, pnt: &Point) {
        self.svtx.push(pnt.clone());
    }

    /// AddVertex(Pnt): on a closed conic with both end vertices the parameter is brought into [first, last]
    /// (the point is dropped if it stays more than 1e-6 below first); on other conics with both ends, points
    /// outside are dropped.
    pub fn add_vertex(&mut self, pnt: &Point) {
        if self.nb_vertex() != 0 {
            let pf = if self.fipt { self.svtx[(self.indf - 1) as usize].parameter_on_line() } else { 0.0 };
            let pl = if self.lapt { self.svtx[(self.indl - 1) as usize].parameter_on_line() } else { 0.0 };
            let mut par = pnt.parameter_on_line();
            if self.base.typ == IType::Circle || self.base.typ == IType::Ellipse {
                if self.fipt && self.lapt {
                    while par < pf {
                        par += PI + PI;
                    }
                    while par > pl {
                        par -= PI + PI;
                    }
                    if par < pf {
                        if (pf - par) > PRECISION_P_CONFUSION {
                            return;
                        }
                    }
                    let mut par_modif = pnt.clone();
                    par_modif.set_parameter(par);
                    self.svtx.push(par_modif);
                    return;
                }
            } else if self.fipt && self.lapt {
                if pl < par || par < pf {
                    return;
                }
            }
        }
        self.svtx.push(pnt.clone());
    }

    fn remove(&mut self, i: i32) {
        self.svtx.remove((i - 1) as usize);
    }
    fn exchange(&mut self, i: i32, j: i32) {
        self.svtx.swap((i - 1) as usize, (j - 1) as usize);
    }
    fn v(&self, i: i32) -> &Point {
        &self.svtx[(i - 1) as usize]
    }

    /// ComputeVertexParameters(Tol) (Tol is unused, as in OCCT): filters vertices on the same restriction,
    /// sorts them along the line, removes duplicates and moves seam vertices of circles and ellipses by 2*PI.
    pub fn compute_vertex_parameters(&mut self, _tol: f64) {
        let mut sort_is_ok;
        let mut a_point_deleted;
        let mut sort_again = true;
        let param_min_on_line = if self.fipt { self.v(self.indf).parameter_on_line() } else { -100000.0 };
        let param_max_on_line = if self.lapt { self.v(self.indl).parameter_on_line() } else { 100000.0 };

        let mut nbvtx = self.nb_vertex();

        // Vertices off the domains with the parameter of a vertex on a domain go.
        loop {
            a_point_deleted = false;
            let mut i = 1;
            while i <= nbvtx && !a_point_deleted {
                let vi_on = self.v(i).is_on_dom_s1() || self.v(i).is_on_dom_s2();
                if vi_on {
                    let mut j = 1;
                    while j <= nbvtx && !a_point_deleted {
                        if i != j {
                            let vj = self.v(j);
                            if !vj.is_on_dom_s1() && !vj.is_on_dom_s2() {
                                if (self.v(i).parameter_on_line() - vj.parameter_on_line()).abs() <= PRECISION_P_CONFUSION {
                                    self.remove(j);
                                    nbvtx -= 1;
                                    if self.lapt && self.indl > j {
                                        self.indl -= 1;
                                    }
                                    if self.fipt && self.indf > j {
                                        self.indf -= 1;
                                    }
                                    a_point_deleted = true;
                                }
                            }
                        }
                        j += 1;
                    }
                }
                i += 1;
            }
            if !(a_point_deleted && nbvtx > 2) {
                break;
            }
        }

        // Two vertices on the same arc of one surface only, at the same arc parameter.
        for on_first in [true, false] {
            loop {
                a_point_deleted = false;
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
                                if vj_on && !vj_other {
                                    let (pi, pj) = if on_first {
                                        (vi.parameter_on_arc1().unwrap(), vj.parameter_on_arc1().unwrap())
                                    } else {
                                        (vi.parameter_on_arc2().unwrap(), vj.parameter_on_arc2().unwrap())
                                    };
                                    if (pi - pj).abs() <= PRECISION_P_CONFUSION && same_arc(vi.arc(on_first), vj.arc(on_first)) {
                                        // OCCT tests IsVertexOnS1 for both surfaces (quirk kept).
                                        let k = if vi.is_vertex_on_s1() { j } else { i };
                                        self.remove(k);
                                        nbvtx -= 1;
                                        if self.lapt && self.indl > k {
                                            self.indl -= 1;
                                        }
                                        if self.fipt && self.indf > k {
                                            self.indf -= 1;
                                        }
                                        a_point_deleted = true;
                                    }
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

        // Sort and remove superfluous vertices.
        let mut u1min = REAL_LAST;
        let mut u1max = REAL_FIRST;
        let mut u2min = REAL_LAST;
        let mut u2max = REAL_FIRST;
        let mut to_break = false;
        loop {
            nbvtx = self.nb_vertex();
            if sort_again {
                loop {
                    sort_is_ok = true;
                    for i in 2..=nbvtx {
                        if self.v(i - 1).parameter_on_line() > self.v(i).parameter_on_line() {
                            sort_is_ok = false;
                            self.exchange(i - 1, i);
                            if self.fipt {
                                if self.indf == i {
                                    self.indf = i - 1;
                                } else if self.indf == i - 1 {
                                    self.indf = i;
                                }
                            }
                            if self.lapt {
                                if self.indl == i {
                                    self.indl = i - 1;
                                } else if self.indl == i - 1 {
                                    self.indl = i;
                                }
                            }
                        }
                    }
                    if sort_is_ok {
                        break;
                    }
                }
            }
            if to_break {
                break;
            }
            sort_again = false;
            sort_is_ok = true;
            let mut i = 2;
            while i <= nbvtx && sort_is_ok {
                let mut j = 1;
                while j <= nbvtx && sort_is_ok {
                    if i != j {
                        let vtx = self.v(i);
                        let vtxm1 = self.v(j);
                        let mut kill = false;
                        let mut killm1 = false;
                        if (vtxm1.parameter_on_line() - vtx.parameter_on_line()).abs() < PRECISION_P_CONFUSION {
                            if vtxm1.is_on_dom_s1() && vtx.is_on_dom_s1() {
                                if same_arc(vtxm1.arc(true), vtx.arc(true)) {
                                    if vtxm1.is_on_dom_s2() {
                                        if !vtx.is_on_dom_s2() {
                                            kill = true;
                                        } else if same_arc(vtxm1.arc(false), vtx.arc(false)) {
                                            if vtxm1.is_vertex_on_s2() {
                                                kill = true;
                                            } else {
                                                killm1 = true;
                                            }
                                        }
                                    } else if vtx.is_on_dom_s2() {
                                        killm1 = true;
                                    }
                                }
                            } else if !vtxm1.is_on_dom_s2() && !vtx.is_on_dom_s2() {
                                if vtxm1.is_on_dom_s1() && !vtx.is_on_dom_s1() {
                                    kill = true;
                                } else if vtx.is_on_dom_s1() && !vtxm1.is_on_dom_s1() {
                                    killm1 = true;
                                }
                            }

                            if !(kill || killm1) {
                                if vtxm1.is_on_dom_s2() && vtx.is_on_dom_s2() {
                                    if same_arc(vtxm1.arc(false), vtx.arc(false)) {
                                        if vtxm1.is_on_dom_s1() {
                                            if !vtx.is_on_dom_s1() {
                                                kill = true;
                                            } else if same_arc(vtxm1.arc(true), vtx.arc(true)) {
                                                if vtxm1.is_vertex_on_s1() {
                                                    kill = true;
                                                } else {
                                                    killm1 = true;
                                                }
                                            }
                                        } else if vtx.is_on_dom_s1() {
                                            killm1 = true;
                                        }
                                    }
                                } else if !vtxm1.is_on_dom_s1() && !vtx.is_on_dom_s1() {
                                    if vtxm1.is_on_dom_s2() && !vtx.is_on_dom_s2() {
                                        kill = true;
                                    } else if vtx.is_on_dom_s2() && !vtxm1.is_on_dom_s2() {
                                        killm1 = true;
                                    }
                                }
                            }

                            if kill {
                                sort_is_ok = false;
                                if self.lapt {
                                    if self.indl > i {
                                        self.indl -= 1;
                                    } else if self.indl == i {
                                        self.indl = j;
                                    }
                                }
                                if self.fipt {
                                    if self.indf > i {
                                        self.indf -= 1;
                                    } else if self.indf == i {
                                        self.indf = j;
                                    }
                                }
                                self.remove(i);
                                nbvtx -= 1;
                            } else if killm1 {
                                sort_is_ok = false;
                                if self.lapt {
                                    if self.indl > j {
                                        self.indl -= 1;
                                    } else if self.indl == j {
                                        self.indl = i - 1;
                                    }
                                }
                                if self.fipt {
                                    if self.indf > j {
                                        self.indf -= 1;
                                    } else if self.indf == j {
                                        self.indf = i - 1;
                                    }
                                }
                                self.remove(j);
                                nbvtx -= 1;
                            } else if self.base.typ == IType::Circle || self.base.typ == IType::Ellipse {
                                // Two points with the same parameter that cannot be merged: on a seam, move one
                                // of them by 2*PI if their UV points differ.
                                let ponline = vtx.parameter_on_line();
                                let mut new_param = ponline;
                                let pi_pi = PI + PI;
                                let is2pi = (ponline - pi_pi).abs() <= PRECISION_P_CONFUSION;
                                if nbvtx > 2 && !is2pi {
                                    j += 1;
                                    continue;
                                }
                                if is2pi {
                                    new_param = 0.0;
                                } else if ponline.abs() <= PRECISION_P_CONFUSION {
                                    new_param = pi_pi;
                                } else {
                                    new_param -= pi_pi;
                                }
                                let (u1a, v1a, u2a, v2a) = vtxm1.parameters();
                                let (u1b, v1b, u2b, v2b) = vtx.parameters();
                                let mut flag = 0;
                                if (u1a - u1b).abs() <= PRECISION_P_CONFUSION {
                                    flag |= 1;
                                }
                                if (v1a - v1b).abs() <= PRECISION_P_CONFUSION {
                                    flag |= 2;
                                }
                                if (u2a - u2b).abs() <= PRECISION_P_CONFUSION {
                                    flag |= 4;
                                }
                                if (v2a - v2b).abs() <= PRECISION_P_CONFUSION {
                                    flag |= 8;
                                }
                                let test_on1 = flag == 14;
                                let test_on2 = flag == 11;

                                // Which of the two gets the new parameter: true for VTX (index i).
                                let mut set_on: Option<bool> = None;
                                if test_on1 {
                                    let u1_a = if u1a < u1b { u1a } else { u1b };
                                    let u1_b = if u1a < u1b { u1b } else { u1a };
                                    if u1min == REAL_LAST {
                                        u1min = u1_a;
                                        u1max = u1_b;
                                    } else {
                                        if (u1_a - u1min).abs() > PRECISION_P_CONFUSION {
                                            to_break = true;
                                        }
                                        if (u1_b - u1max).abs() > PRECISION_P_CONFUSION {
                                            to_break = true;
                                        }
                                    }
                                    if new_param >= param_min_on_line && new_param <= param_max_on_line {
                                        sort_again = true;
                                        sort_is_ok = false;
                                        set_on = Some(if new_param > ponline { u1a < u1b } else { u1a > u1b });
                                    }
                                }
                                if let Some(on_vtx) = set_on.take() {
                                    let k = if on_vtx { i } else { j };
                                    self.vertex_mut(k).set_parameter(new_param);
                                }
                                if test_on2 {
                                    let u2_a = if u2a < u2b { u2a } else { u2b };
                                    let u2_b = if u2a < u2b { u2b } else { u2a };
                                    if u2min == REAL_LAST {
                                        u2min = u2_a;
                                        u2max = u2_b;
                                    } else {
                                        if (u2_a - u2min).abs() > PRECISION_P_CONFUSION {
                                            to_break = true;
                                        }
                                        if (u2_b - u2max).abs() > PRECISION_P_CONFUSION {
                                            to_break = true;
                                        }
                                    }
                                    if new_param >= param_min_on_line && new_param <= param_max_on_line {
                                        sort_again = true;
                                        sort_is_ok = false;
                                        let on_vtx = if new_param > ponline { u2a < u2b } else { u2a > u2b };
                                        let k = if on_vtx { i } else { j };
                                        self.vertex_mut(k).set_parameter(new_param);
                                    }
                                }
                            }
                        }
                    }
                    j += 1;
                }
                i += 1;
            }
            if sort_is_ok {
                break;
            }
        }

        // First and last points recomputed.
        nbvtx = self.nb_vertex();
        if nbvtx != 0 {
            loop {
                sort_is_ok = true;
                for i in 2..=nbvtx {
                    if self.v(i - 1).parameter_on_line() > self.v(i).parameter_on_line() {
                        sort_is_ok = false;
                        self.exchange(i - 1, i);
                    }
                }
                if sort_is_ok {
                    break;
                }
            }
            self.indl = nbvtx;
            self.indf = 1;
        }
    }
}
