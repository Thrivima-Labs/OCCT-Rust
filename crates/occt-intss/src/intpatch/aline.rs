//! Port of IntPatch_ALine.hxx/.lxx/.cxx: an analytic intersection line (an IntAna_Curve of a cylinder or cone
//! with a quadric), with its vertices.

use crate::intpatch::line::{deref_base, IType, LineBase, LineTrans};
use crate::intpatch::point::{same_arc, Point};
use crate::{Error, Result};
use occt_gp::{Pnt, Vec3};
use occt_intana::Curve as AnaCurve;
use std::f64::consts::PI;

/// OCCT's PCONFUSION macro in IntPatch_ALine.cxx.
const PCONFUSION: f64 = 0.00001;

/// IntPatch_ALine.
#[derive(Clone, Debug)]
pub struct ALine {
    pub(crate) base: LineBase,
    curv: AnaCurve,
    fipt: bool,
    lapt: bool,
    indf: i32,
    indl: i32,
    svtx: Vec<Point>,
}
deref_base!(ALine);

impl ALine {
    /// The three IntPatch_ALine constructors.
    pub fn new(c: &AnaCurve, tang: bool, trans: LineTrans) -> ALine {
        ALine {
            base: LineBase::new(IType::Analytic, tang, trans),
            curv: *c,
            fipt: false,
            lapt: false,
            indf: 0,
            indl: 0,
            svtx: Vec::new(),
        }
    }
    /// Curve()
    pub fn curve(&self) -> &AnaCurve {
        &self.curv
    }
    pub fn add_vertex(&mut self, pnt: &Point) {
        self.svtx.push(pnt.clone());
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
    /// FirstParameter(IsIncluded): (first, included); DomainError when the curve's domain is not set.
    pub fn first_parameter(&self) -> Result<(f64, bool)> {
        let (first, _) = self.curv.domain()?;
        Ok((first, !self.curv.is_first_open()))
    }
    pub fn last_parameter(&self) -> Result<(f64, bool)> {
        let (_, last) = self.curv.domain()?;
        Ok((last, !self.curv.is_last_open()))
    }
    /// Value(U): DomainError outside the domain.
    pub fn value(&self, u: f64) -> Result<Pnt> {
        Ok(self.curv.value(u)?)
    }
    /// D1(U, P, Du): the point and, when OCCT returns true, the derivative.
    pub fn d1(&self, u: f64) -> Result<(Pnt, Option<Vec3>)> {
        Ok(self.curv.d1u(u)?)
    }
    /// FindParameter(P, theParams)
    pub fn find_parameter(&self, p: &Pnt) -> Result<Vec<f64>> {
        Ok(self.curv.find_parameter(p)?)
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
            return Err(Error::Domain("IntPatch_ALine::FirstPoint"));
        }
        Ok(self.vertex(self.indf))
    }
    pub fn last_point(&self) -> Result<&Point> {
        if !self.lapt {
            return Err(Error::Domain("IntPatch_ALine::LastPoint"));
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
    /// ChangeVertex(Index)
    #[inline]
    pub fn vertex_mut(&mut self, index: i32) -> &mut Point {
        &mut self.svtx[(index - 1) as usize]
    }
    pub fn vertices(&self) -> &[Point] {
        &self.svtx
    }

    fn v(&self, i: i32) -> &Point {
        &self.svtx[(i - 1) as usize]
    }
    fn remove(&mut self, i: i32) {
        self.svtx.remove((i - 1) as usize);
    }
    fn exchange(&mut self, i: i32, j: i32) {
        self.svtx.swap((i - 1) as usize, (j - 1) as usize);
    }
    fn sort_with_indices(&mut self, nbvtx: i32) {
        loop {
            let mut sort_is_ok = true;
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

    /// ComputeVertexParameters(Tol): adds the 2*PI copies of vertices, sorts, filters vertices on the same
    /// restriction, closes periodic lines, drops end vertices off the domains and merges vertices of equal
    /// parameter.
    pub fn compute_vertex_parameters(&mut self, tol: f64) -> Result<()> {
        let mut sort_again = true;
        let (param_min_on_line, open_first) = self.first_parameter()?;
        let (param_max_on_line, open_last) = self.last_parameter()?;

        let mut nbvtx = self.nb_vertex();
        // A vertex must have all its representations (tangency point at the start of a line of 2 * 2PI).
        for i in 1..=nbvtx {
            let p = self.v(i).parameter_on_line();
            let mut pmpimpi = p - PI - PI;
            if pmpimpi >= param_min_on_line {
                let p1 = self.value(pmpimpi)?;
                let d1 = p1.distance(self.v(i).value());
                if d1 < tol {
                    let mut ovtx = self.v(i).clone();
                    ovtx.set_parameter(pmpimpi);
                    self.svtx.push(ovtx);
                }
            }
            pmpimpi = p + PI + PI;
            if pmpimpi <= param_max_on_line {
                let p1 = self.value(pmpimpi)?;
                let d1 = p1.distance(self.v(i).value());
                if d1 < tol {
                    let mut ovtx = self.v(i).clone();
                    ovtx.set_parameter(pmpimpi);
                    self.svtx.push(ovtx);
                }
            }
        }

        // Lazily computed average 3D speed (chord length / parameter span) of this ALine.
        // Used to bound the 3D distance of OCCT's parameter-only `PCONFUSION` vertex merge:
        // on a regular stretch `|p1 - p2| < PCONFUSION` implies `d3 ~ PCONFUSION * avg_speed`,
        // whereas near an IntAna_Curve turning point (`|dP/dp| -> inf`) two distinct boundary
        // crossings millimetres/microns apart in 3D can still lie within `PCONFUSION` in parameter.
        let mut avg_speed_cache: Option<f64> = None;
        let mut max_merge_dist = |a: &Point, b: &Point, curv: &AnaCurve| -> f64 {
            let base = a.tolerance() + b.tolerance() + tol;
            let span = param_max_on_line - param_min_on_line;
            if !span.is_finite() || span <= 1e-12 {
                return f64::INFINITY;
            }
            let avg_speed = *avg_speed_cache.get_or_insert_with(|| {
                const N: usize = 64;
                let mut len = 0.0;
                let mut prev: Option<Pnt> = None;
                for k in 0..N {
                    let t = param_min_on_line + span * (k as f64) / ((N - 1) as f64);
                    if let Ok(p) = curv.value(t) {
                        if let Some(q) = prev {
                            len += q.distance(&p);
                        }
                        prev = Some(p);
                    }
                }
                len / span
            });
            base.max(2.0 * PCONFUSION * avg_speed)
        };
        nbvtx = self.nb_vertex();
        if nbvtx <= 0 {
            return Ok(());
        }
        self.sort_with_indices(nbvtx);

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
                                if vj_on && !vj_other {
                                    let (pi, pj) = if on_first {
                                        (vi.parameter_on_arc1()?, vj.parameter_on_arc1()?)
                                    } else {
                                        (vi.parameter_on_arc2()?, vj.parameter_on_arc2()?)
                                    };
                                    if (pi - pj).abs() <= PCONFUSION
                                        && (vi.parameter_on_line() - vj.parameter_on_line()).abs() <= PCONFUSION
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
        loop {
            nbvtx = self.nb_vertex();
            if sort_again {
                self.sort_with_indices(nbvtx);
            }
            sort_again = false;
            let mut sort_is_ok = true;
            let mut i = 2;
            while i <= nbvtx && sort_is_ok {
                let mut j = 1;
                while j < i && sort_is_ok {
                    let vtx = self.v(i);
                    let vtxm1 = self.v(j);
                    let mut kill = false;
                    let mut killm1 = false;
                    if (vtxm1.parameter_on_line() - vtx.parameter_on_line()).abs() < PCONFUSION {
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
                                        if !vtx.is_on_dom_s1() || (same_arc(vtxm1.arc(true), vtx.arc(true))) {
                                            kill = true;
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

        // Periodic lines. (OCCT's else branch tests the opposite of its own condition and never acts.)
        if !open_first && !open_last {
            nbvtx = self.nb_vertex();
            let p0 = self.v(1).parameter_on_line();
            let pn = self.v(nbvtx).parameter_on_line();
            if p0 == param_min_on_line && pn != param_max_on_line {
                let pnp = self.value(param_max_on_line)?;
                let d = pnp.distance(self.v(1).value());
                if d <= tol {
                    let mut ovtx = self.v(1).clone();
                    ovtx.set_parameter(param_max_on_line);
                    self.svtx.push(ovtx);
                }
            }
        }

        // Should the first and the last vertices go?
        nbvtx = self.nb_vertex();
        if nbvtx > 1 {
            let v0 = self.v(1);
            if !v0.is_on_dom_s1() && !v0.is_on_dom_s2() {
                self.remove(1);
                nbvtx -= 1;
                if self.lapt {
                    self.indl -= 1;
                }
            }
        }
        if nbvtx > 1 {
            let vn = self.v(nbvtx);
            if !vn.is_on_dom_s1() && !vn.is_on_dom_s2() {
                self.remove(nbvtx);
                if self.lapt {
                    self.indl -= 1;
                }
            }
        }

        // Two vertices of the same parameter: share the restriction data and the 3D point.
        nbvtx = self.nb_vertex();
        loop {
            let mut sort_is_ok = true;
            for i in 2..=nbvtx {
                let iu = (i - 1) as usize;
                let (head, tail) = self.svtx.split_at_mut(iu);
                let vtxm1 = &mut head[iu - 1];
                let vtx = &mut tail[0];
                if (vtx.parameter_on_line() - vtxm1.parameter_on_line()).abs() < PCONFUSION
                    && vtx.value().distance(vtxm1.value()) <= max_merge_dist(vtx, vtxm1, &self.curv)
                {
                    if vtx.is_on_dom_s1() && !vtxm1.is_on_dom_s1() {
                        vtxm1.set_arc_from(true, vtx)?;
                    } else if vtxm1.is_on_dom_s1() && !vtx.is_on_dom_s1() {
                        vtx.set_arc_from(true, vtxm1)?;
                    }
                    if vtx.is_vertex_on_s1() && !vtxm1.is_vertex_on_s1() {
                        vtxm1.set_vertex(true, vtx.vertex_on_s1()?.cloned());
                        vtxm1.set_arc_from(true, vtx)?;
                    } else if vtxm1.is_vertex_on_s1() && !vtx.is_vertex_on_s1() {
                        vtx.set_vertex(true, vtxm1.vertex_on_s1()?.cloned());
                        vtx.set_arc_from(true, vtxm1)?;
                    }
                    if vtx.is_on_dom_s2() && !vtxm1.is_on_dom_s2() {
                        vtxm1.set_arc_from(false, vtx)?;
                    } else if vtxm1.is_on_dom_s2() && !vtx.is_on_dom_s2() {
                        vtx.set_arc_from(false, vtxm1)?;
                    }
                    if vtx.is_vertex_on_s2() && !vtxm1.is_vertex_on_s2() {
                        vtxm1.set_vertex(false, vtx.vertex_on_s2()?.cloned());
                        vtxm1.set_arc_from(false, vtx)?;
                    } else if vtxm1.is_vertex_on_s2() && !vtx.is_vertex_on_s2() {
                        vtx.set_vertex(false, vtxm1.vertex_on_s2()?.cloned());
                        vtx.set_arc_from(false, vtxm1)?;
                    }
                    if vtx.value().square_distance(vtxm1.value()) > 1e-12 {
                        let copy_vtx = vtxm1.clone();
                        vtxm1.set_parameter(vtx.parameter_on_line());
                        vtxm1.set_value_tol(vtx.value(), vtx.tolerance(), vtx.is_tangency_point());
                        let (u1, v1, u2, v2) = vtx.parameters();
                        vtxm1.set_parameters(u1, v1, u2, v2);
                        if copy_vtx.is_on_dom_s1() {
                            vtxm1.set_arc_from(true, &copy_vtx)?;
                        }
                        if copy_vtx.is_on_dom_s2() {
                            vtxm1.set_arc_from(false, &copy_vtx)?;
                        }
                        if copy_vtx.is_vertex_on_s1() {
                            vtxm1.set_vertex(true, copy_vtx.vertex_on_s1()?.cloned());
                            vtxm1.set_arc_from(true, &copy_vtx)?;
                        }
                        if copy_vtx.is_vertex_on_s2() {
                            vtxm1.set_vertex(false, copy_vtx.vertex_on_s2()?.cloned());
                            vtxm1.set_arc_from(false, &copy_vtx)?;
                        }
                        sort_is_ok = false;
                    }
                }
            }
            if sort_is_ok {
                break;
            }
        }
        Ok(())
    }
}
