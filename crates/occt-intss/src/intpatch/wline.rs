//! Port of IntPatch_WLine.hxx/.lxx/.cxx: a walking intersection line, a polyline of points on both surfaces
//! (an owned LineOn2S; OCCT shares it through a handle) with its vertices, periods and arcs.

use crate::adaptor::HCurve2d;
use crate::intpatch::line::{deref_base, IType, LineBase, LineTrans};
use crate::intpatch::point::{same_arc, Point};
use crate::intsurf::{LineOn2S, PntOn2S};
use crate::{Error, Result};
use occt_gp::precision;
use occt_gp::{Pnt, Pnt2d};

/// IntPatch_WLine::IntPatch_WLType: which algorithm made the line.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum WLType {
    Unknown = 0,
    ImpImp = 1,
    ImpPrm = 2,
    PrmPrm = 3,
}

/// IntPatch_WLine.
#[derive(Clone, Debug)]
pub struct WLine {
    pub(crate) base: LineBase,
    curv: LineOn2S,
    fipt: bool,
    lapt: bool,
    indf: i32,
    indl: i32,
    svtx: Vec<Point>,
    u1period: f64,
    v1period: f64,
    u2period: f64,
    v2period: f64,
    has_arc_on_s1: bool,
    arc_on_s1: Option<HCurve2d>,
    has_arc_on_s2: bool,
    arc_on_s2: Option<HCurve2d>,
    is_purger_allowed: bool,
    creation_way: WLType,
}
deref_base!(WLine);

/// RecadreMemePeriode (the parameter version): shifts each parameter by its period until it is within 0.8
/// period of the reference.
#[allow(clippy::too_many_arguments)]
fn recadre_meme_periode(
    u1: &mut f64,
    v1: &mut f64,
    u2: &mut f64,
    v2: &mut f64,
    anu1: f64,
    anv1: f64,
    anu2: f64,
    anv2: f64,
    u1period: f64,
    v1period: f64,
    u2period: f64,
    v2period: f64,
) {
    if u1period != 0.0 {
        while anu1 - *u1 > 0.8 * u1period {
            *u1 += u1period;
        }
        while *u1 - anu1 > 0.8 * u1period {
            *u1 -= u1period;
        }
    }
    if u2period != 0.0 {
        while anu2 - *u2 > 0.8 * u2period {
            *u2 += u2period;
        }
        while *u2 - anu2 > 0.8 * u2period {
            *u2 -= u2period;
        }
    }
    if v1period != 0.0 {
        while anv1 - *v1 > 0.8 * v1period {
            *v1 += v1period;
        }
        while *v1 - anv1 > 0.8 * v1period {
            *v1 -= v1period;
        }
    }
    if v2period != 0.0 {
        while anv2 - *v2 > 0.8 * v2period {
            *v2 += v2period;
        }
        while *v2 - anv2 > 0.8 * v2period {
            *v2 -= v2period;
        }
    }
}

/// RecadreMemePeriode (the PntOn2S version).
fn recadre_pnt(pon2s: &mut PntOn2S, refp: &PntOn2S, up1: f64, vp1: f64, up2: f64, vp2: f64) {
    let (mut u1, mut v1, mut u2, mut v2) = pon2s.parameters();
    let (pu1, pv1, pu2, pv2) = refp.parameters();
    recadre_meme_periode(&mut u1, &mut v1, &mut u2, &mut v2, pu1, pv1, pu2, pv2, up1, vp1, up2, vp2);
    pon2s.set_params(u1, v1, u2, v2);
}

#[inline]
fn compare_vertex_and_point(v: &Pnt, p: &Pnt, tol: f64) -> bool {
    let sq_dist = v.square_distance(p);
    let sq_tol = tol * tol;
    sq_dist <= sq_tol
}

/// SameVtxRst: both points on the same arcs at the same arc parameters (or both off each domain).
pub fn same_vtx_rst(vtx1: &Point, vtx2: &Point) -> bool {
    for f in [true, false] {
        let on1 = if f { vtx1.is_on_dom_s1() } else { vtx1.is_on_dom_s2() };
        let on2 = if f { vtx2.is_on_dom_s1() } else { vtx2.is_on_dom_s2() };
        if on1 {
            if !on2 || !same_arc(vtx1.arc(f), vtx2.arc(f)) || vtx1.raw_side(f).4 != vtx2.raw_side(f).4 {
                return false;
            }
        } else if on2 {
            return false;
        }
    }
    true
}

fn compare_vertices_on_surf(vtx1: &Point, vtx2: &Point, on_first: bool) -> bool {
    let ((u1, v1), (u2, v2)) = if on_first {
        (vtx1.parameters_on_s1(), vtx2.parameters_on_s1())
    } else {
        (vtx1.parameters_on_s2(), vtx2.parameters_on_s2())
    };
    let tol_u = precision::p_confusion();
    let tol_v = precision::p_confusion();
    (u1 - u2).abs() <= tol_u && (v1 - v2).abs() <= tol_v
}

impl WLine {
    /// The three IntPatch_WLine constructors.
    pub fn new(line: LineOn2S, tang: bool, trans: LineTrans) -> WLine {
        WLine {
            base: LineBase::new(IType::Walking, tang, trans),
            curv: line,
            fipt: false,
            lapt: false,
            indf: 0,
            indl: 0,
            svtx: Vec::new(),
            u1period: 0.0,
            v1period: 0.0,
            u2period: 0.0,
            v2period: 0.0,
            has_arc_on_s1: false,
            arc_on_s1: None,
            has_arc_on_s2: false,
            arc_on_s2: None,
            is_purger_allowed: true,
            creation_way: WLType::Unknown,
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
    /// SetPoint(Index, Pnt): replaces a point of the line by the vertex's PntOn2S.
    pub fn set_point(&mut self, index: i32, pnt: &Point) {
        self.curv.set_value(index, pnt.pnt_on_2s());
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
    #[inline]
    pub fn nb_pnts(&self) -> i32 {
        self.curv.nb_points()
    }
    #[inline]
    pub fn point(&self, index: i32) -> &PntOn2S {
        self.curv.value(index)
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
            return Err(Error::Domain("IntPatch_WLine::FirstPoint"));
        }
        Ok(self.vertex(self.indf))
    }
    pub fn last_point(&self) -> Result<&Point> {
        if !self.lapt {
            return Err(Error::Domain("IntPatch_WLine::LastPoint"));
        }
        Ok(self.vertex(self.indl))
    }
    /// FirstPoint(Indfirst): the vertex and its index.
    pub fn first_point_index(&self) -> Result<(&Point, i32)> {
        Ok((self.first_point()?, self.indf))
    }
    /// LastPoint(Indlast): the vertex and its index.
    pub fn last_point_index(&self) -> Result<(&Point, i32)> {
        Ok((self.last_point()?, self.indl))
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
    /// ChangeVertex(Index)
    #[inline]
    pub fn vertex_mut(&mut self, index: i32) -> &mut Point {
        &mut self.svtx[(index - 1) as usize]
    }
    pub fn vertices(&self) -> &[Point] {
        &self.svtx
    }
    /// Curve(): the line of points.
    pub fn curve(&self) -> &LineOn2S {
        &self.curv
    }
    pub fn curve_mut(&mut self) -> &mut LineOn2S {
        &mut self.curv
    }
    /// Replaces the line of points (OCCT code that rebuilds a line's curve handle).
    pub fn set_curve(&mut self, l: LineOn2S) {
        self.curv = l;
    }
    pub fn is_out_surf1_box(&mut self, p: &Pnt2d) -> bool {
        self.curv.is_out_surf1_box(p)
    }
    pub fn is_out_surf2_box(&mut self, p: &Pnt2d) -> bool {
        self.curv.is_out_surf2_box(p)
    }
    pub fn is_out_box(&mut self, p: &Pnt) -> bool {
        self.curv.is_out_box(p)
    }
    pub fn set_period(&mut self, pu1: f64, pv1: f64, pu2: f64, pv2: f64) {
        self.u1period = pu1;
        self.v1period = pv1;
        self.u2period = pu2;
        self.v2period = pv2;
    }
    pub fn u1_period(&self) -> f64 {
        self.u1period
    }
    pub fn v1_period(&self) -> f64 {
        self.v1period
    }
    pub fn u2_period(&self) -> f64 {
        self.u2period
    }
    pub fn v2_period(&self) -> f64 {
        self.v2period
    }
    pub fn set_arc_on_s1(&mut self, a: Option<HCurve2d>) {
        self.has_arc_on_s1 = true;
        self.arc_on_s1 = a;
    }
    pub fn has_arc_on_s1(&self) -> bool {
        self.has_arc_on_s1
    }
    pub fn get_arc_on_s1(&self) -> Option<&HCurve2d> {
        self.arc_on_s1.as_ref()
    }
    pub fn set_arc_on_s2(&mut self, a: Option<HCurve2d>) {
        self.has_arc_on_s2 = true;
        self.arc_on_s2 = a;
    }
    pub fn has_arc_on_s2(&self) -> bool {
        self.has_arc_on_s2
    }
    pub fn get_arc_on_s2(&self) -> Option<&HCurve2d> {
        self.arc_on_s2.as_ref()
    }
    /// ClearVertexes()
    pub fn clear_vertexes(&mut self) {
        self.svtx.clear();
    }
    /// RemoveVertex(theIndex): OutOfRange outside 1..NbVertex.
    pub fn remove_vertex(&mut self, index: i32) -> Result<()> {
        if index < 1 || index > self.nb_vertex() {
            return Err(Error::OutOfRange("Cannot delete not existing vertex"));
        }
        self.svtx.remove((index - 1) as usize);
        Ok(())
    }
    /// InsertVertexBefore(theIndex, thePnt): appends past the end. Like OCCT, an index below 1 is clamped only
    /// for the append test and then used as given (OCCT's InsertBefore(theIndex) on such an index is undefined;
    /// the port inserts at the front).
    pub fn insert_vertex_before(&mut self, index: i32, pnt: &Point) {
        let nb = self.nb_vertex();
        let an_index = index.max(1);
        if an_index > nb {
            self.svtx.push(pnt.clone());
        } else {
            self.svtx.insert((an_index - 1) as usize, pnt.clone());
        }
    }
    pub fn enable_purging(&mut self, is_enabled: bool) {
        self.is_purger_allowed = is_enabled;
    }
    pub fn is_purging_allowed(&self) -> bool {
        self.is_purger_allowed
    }
    pub fn get_creating_way(&self) -> WLType {
        self.creation_way
    }
    pub fn set_creating_way_info(&mut self, algo: WLType) {
        self.creation_way = algo;
    }

    fn v(&self, i: i32) -> &Point {
        &self.svtx[(i - 1) as usize]
    }
    fn vm(&mut self, i: i32) -> &mut Point {
        &mut self.svtx[(i - 1) as usize]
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
    fn periods(&self) -> (f64, f64, f64, f64) {
        (self.u1period, self.v1period, self.u2period, self.v2period)
    }

    /// ComputeVertexParameters(RTol): duplicates seam vertices onto the other restrictions, filters vertices,
    /// inserts each vertex into the line of points (replacing a point within the vertex tolerance or inserting
    /// a new one), and adds first and last vertices when missing.
    ///
    /// OutOfRange where OCCT would read past the line (a vertex parameter beyond NbPnts + 1 when the line has
    /// fewer points): OCCT's release build reads out of bounds there.
    pub fn compute_vertex_parameters(&mut self, rtol: f64) -> Result<()> {
        let mut tol = rtol;
        let mut nbvtx;

        // Seam edges: duplicate the points lying on different restrictions.
        loop {
            nbvtx = self.nb_vertex();
            let mut encoreunefois = false;
            let mut i = 1;
            while i <= nbvtx && !encoreunefois {
                let mut j = 1;
                while j <= nbvtx && !encoreunefois {
                    if i != j {
                        let vi = self.v(i);
                        let vj = self.v(j);
                        if vi.parameter_on_line() != vj.parameter_on_line() {
                            let d = vi.value().distance(vj.value());
                            let toli = vi.tolerance();
                            let tolj = vj.tolerance();
                            let maxtol = toli.max(tolj);
                            if d < maxtol || compare_vertices_on_surf(vi, vj, true) || compare_vertices_on_surf(vi, vj, false)
                            {
                                let newtoli = toli.max(tolj + d * 1.01);
                                let newtolj = tolj.max(toli + d * 1.01);
                                for on_first in [true, false] {
                                    let vi = self.v(i);
                                    let vj = self.v(j);
                                    let (vi_on, vj_on) = if on_first {
                                        (vi.is_on_dom_s1(), vj.is_on_dom_s1())
                                    } else {
                                        (vi.is_on_dom_s2(), vj.is_on_dom_s2())
                                    };
                                    let mut acreer = false;
                                    if vi_on {
                                        if vj_on {
                                            if !same_arc(vj.arc(on_first), vi.arc(on_first)) {
                                                acreer = true;
                                            }
                                        } else {
                                            acreer = true;
                                        }
                                    }
                                    if acreer {
                                        let mut vtx = vj.clone();
                                        vtx.set_arc_from(on_first, vi)?;
                                        let mut k = 1;
                                        while !encoreunefois && k <= nbvtx {
                                            if same_vtx_rst(self.v(k), &vtx) {
                                                encoreunefois = true;
                                            }
                                            k += 1;
                                        }
                                        if !encoreunefois {
                                            self.vm(i).set_tolerance(newtoli);
                                            self.vm(j).set_tolerance(newtolj);
                                            vtx.set_tolerance(newtolj);
                                            self.svtx.push(vtx);
                                            encoreunefois = true;
                                        } else {
                                            encoreunefois = false;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    j += 1;
                }
                i += 1;
            }
            if !encoreunefois {
                break;
            }
        }

        for on_first in [true, false] {
            loop {
                let mut a_point_deleted = false;
                let mut i = 1;
                while i <= nbvtx && !a_point_deleted {
                    let vi = self.v(i);
                    if on_first && vi.tolerance() > tol {
                        tol = vi.tolerance();
                    }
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
        let mut nbponline = self.nb_pnts();
        self.sort(nbvtx);

        // Coincident points of the line go.
        let dmini = precision::square_confusion();
        let mut i = 2;
        while i <= nbponline && nbponline > 2 {
            let d = self.curv.value(i - 1).value().square_distance(self.curv.value(i).value());
            if d < dmini {
                self.curv.remove_point(i);
                nbponline -= 1;
                for j in 1..=nbvtx {
                    let indicevertex = self.v(j).parameter_on_line();
                    if indicevertex >= i as f64 {
                        self.vm(j).set_parameter(indicevertex - 1.0);
                    }
                }
                i -= 1;
            }
            i += 1;
        }

        let (up1, vp1, up2, vp2) = self.periods();
        let oor = Error::OutOfRange("IntPatch_WLine::ComputeVertexParameters: vertex parameter past the line");
        for i in 1..=nbvtx {
            let p = *self.v(i).value();
            let v_tol = self.v(i).tolerance();
            let indicevertex = self.v(i).parameter_on_line();
            let indicevertexonline = indicevertex as i32;
            if indicevertexonline < 1 {
                if nbponline < 1 {
                    return Err(oor);
                }
                if compare_vertex_and_point(&p, self.curv.value(1).value(), v_tol) {
                    let mut pon2s = *self.v(i).pnt_on_2s();
                    recadre_pnt(&mut pon2s, self.curv.value(1), up1, vp1, up2, vp2);
                    if self.creation_way == WLType::ImpImp {
                        self.curv.set_point(1, pon2s.value());
                        let (mu1, mv1, mu2, mv2) = self.curv.value(1).parameters();
                        self.vm(i).set_parameter(1.0);
                        self.vm(i).set_parameters(mu1, mv1, mu2, mv2);
                    } else {
                        self.curv.set_value(1, &pon2s);
                    }
                    self.vm(i).set_parameter(1.0);
                } else {
                    let mut pon2s = *self.v(i).pnt_on_2s();
                    recadre_pnt(&mut pon2s, self.curv.value(1), up1, vp1, up2, vp2);
                    self.curv.insert_before(1, &pon2s);
                    self.vm(i).set_parameter(1.0);
                    nbponline += 1;
                    for j in 1..=nbvtx {
                        // OCCT tests j != 1 where j != i is meant (quirk kept).
                        if j != 1 {
                            let t = self.v(j).parameter_on_line();
                            if t > 1.0 {
                                self.vm(j).set_parameter(t + 1.0);
                            }
                        }
                    }
                }
            } else {
                let mut substitution = false;
                if indicevertexonline > nbponline {
                    return Err(oor);
                }
                let (mut mu1, mut mv1, mut mu2, mut mv2) = self.curv.value(indicevertexonline).parameters();
                let mut k = indicevertexonline + 1;
                while k >= indicevertexonline - 1 {
                    if k > 0 && k <= nbponline {
                        if compare_vertex_and_point(&p, self.curv.value(k).value(), v_tol) {
                            let mut pon2s = *self.v(i).pnt_on_2s();
                            recadre_pnt(&mut pon2s, self.curv.value(k), up1, vp1, up2, vp2);
                            if self.creation_way == WLType::ImpImp {
                                self.curv.set_point(k, pon2s.value());
                                self.curv.set_uv(k, true, mu1, mv1);
                                self.curv.set_uv(k, false, mu2, mv2);
                            } else {
                                self.curv.set_value(k, &pon2s);
                                (mu1, mv1, mu2, mv2) = pon2s.parameters();
                            }
                            self.vm(i).set_parameter(k as f64);
                            self.vm(i).set_parameters(mu1, mv1, mu2, mv2);
                            substitution = true;
                        }
                    }
                    k -= 1;
                }
                // Remove duplicating points.
                if substitution {
                    let mut ind_point = 2;
                    while ind_point <= nbponline && nbponline > 1 {
                        let d = self.curv.value(ind_point - 1).value().square_distance(self.curv.value(ind_point).value());
                        if d < dmini {
                            self.curv.remove_point(ind_point);
                            nbponline -= 1;
                            for j in 1..=nbvtx {
                                let indicevertex = self.v(j).parameter_on_line();
                                if indicevertex >= ind_point as f64 {
                                    self.vm(j).set_parameter(indicevertex - 1.0);
                                }
                            }
                            ind_point -= 1;
                        }
                        ind_point += 1;
                    }
                }
                if !substitution {
                    let mut pon2s = *self.v(i).pnt_on_2s();
                    if indicevertexonline >= nbponline {
                        recadre_pnt(&mut pon2s, self.curv.value(nbponline), up1, vp1, up2, vp2);
                        self.curv.add(&pon2s);
                    } else {
                        recadre_pnt(&mut pon2s, self.curv.value(indicevertexonline + 1), up1, vp1, up2, vp2);
                        self.curv.insert_before(indicevertexonline + 1, &pon2s);
                    }
                    self.vm(i).set_parameter((indicevertexonline + 1) as f64);
                    nbponline += 1;
                    for j in 1..=nbvtx {
                        if j != i {
                            let t = self.v(j).parameter_on_line();
                            if t > indicevertexonline as f64 {
                                self.vm(j).set_parameter(t + 1.0);
                            }
                        }
                    }
                }
            }
        }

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
                            if vtxm1.is_on_dom_s1() && vtx.is_on_dom_s1() {
                                if same_arc(vtxm1.arc(true), vtx.arc(true)) {
                                    if vtxm1.is_on_dom_s2() {
                                        if !vtx.is_on_dom_s2() || (same_arc(vtxm1.arc(false), vtx.arc(false))) {
                                            kill = true;
                                        }
                                    } else if vtx.is_on_dom_s2() {
                                        killm1 = true;
                                    }
                                }
                            }
                            if !(kill || killm1) {
                                if vtxm1.is_on_dom_s2() && vtx.is_on_dom_s2() {
                                    if same_arc(vtxm1.arc(false), vtx.arc(false)) {
                                        if vtxm1.is_on_dom_s1() {
                                            if !vtx.is_on_dom_s1() || (same_arc(vtxm1.arc(true), vtx.arc(true))) {
                                                kill = true;
                                            }
                                        } else if vtx.is_on_dom_s1() {
                                            killm1 = true;
                                        }
                                    }
                                }
                            }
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

        // First and last vertices of the line, added when missing.
        let mut b_first = false;
        let mut b_last = false;
        nbponline = self.nb_pnts();
        if nbponline < 1 {
            return Err(oor);
        }
        for i in 1..=nbvtx {
            let pol = self.v(i).parameter_on_line();
            if pol == 1.0 {
                b_first = true;
                self.fipt = true;
                self.indf = i;
            }
            if pol == nbponline as f64 {
                b_last = true;
                self.lapt = true;
                self.indl = i;
            }
        }
        if !b_first {
            let vtx = self.end_vertex(1, nbvtx, tol);
            self.svtx.insert(0, vtx);
            nbvtx += 1;
            self.fipt = true;
            self.indf = 1;
        }
        if !b_last {
            let vtx = self.end_vertex(nbponline, nbvtx, tol);
            self.svtx.push(vtx);
            nbvtx += 1;
            self.lapt = true;
            self.indl = nbvtx;
        }

        // Points on the same restriction with the same transition at neighbouring parameters: the
        // intermediate one goes.
        nbvtx = self.nb_vertex();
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
                                let (pi, pj) = (vi.parameter_on_line(), vj.parameter_on_line());
                                if vj_on
                                    && !vj_other
                                    && (pi == pj + 1.0 || pi == pj - 1.0)
                                    && same_arc(vi.arc(on_first), vj.arc(on_first))
                                    && vi.raw_side(on_first).2.transition_type() == vj.raw_side(on_first).2.transition_type()
                                    && pj != 1.0
                                    && pj != self.nb_pnts() as f64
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
            nbvtx = self.nb_vertex();
        }

        self.sort(nbvtx);
        Ok(())
    }

    /// The vertex added at an end of the line (index 1 or NbPnts) by ComputeVertexParameters: a copy of the first
    /// vertex within Precision::Confusion() of that point, else a new point of tolerance `tol`, with the line
    /// point's parameters.
    fn end_vertex(&self, ind: i32, nbvtx: i32, tol: f64) -> Point {
        let (pu1, pv1, pu2, pv2) = self.curv.value(ind).parameters();
        let mut vtxfound = false;
        let mut vtx = Point::new();
        let mut i = 1;
        while !vtxfound && i <= nbvtx {
            let v = self.v(i);
            if compare_vertex_and_point(v.value(), self.curv.value(ind).value(), precision::confusion()) {
                vtx = v.clone();
                vtx.set_parameters(pu1, pv1, pu2, pv2);
                vtxfound = true;
            }
            i += 1;
        }
        if !vtxfound {
            vtx.set_value_tol(self.curv.value(ind).value(), tol, false);
            vtx.set_parameters(pu1, pv1, pu2, pv2);
        }
        vtx.set_parameter(ind as f64);
        vtx
    }
}
