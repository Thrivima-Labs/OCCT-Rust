//! Port of IntStart_SearchOnBoundaries.gxx as instantiated by IntPatch: IntPatch_TheSOnBounds (TheArc =
//! Adaptor2d_Curve2d, TheVertex = Adaptor3d_HVertex, TheSOBTool = IntPatch_HInterTool, TheFunction =
//! IntPatch_ArcFunction, TheTopolTool = Adaptor3d_TopolTool), with IntPatch_ThePathPointOfTheSOnBounds and
//! IntPatch_TheSegmentOfTheSOnBounds.
//!
//! For each restriction arc it finds the points where the arc's image on the surface meets the quadric
//! (|F| <= tolerance, F = ArcFunction) and the parameter intervals where the image lies on the quadric.
//!
//! Private helpers (follow-ups for shared crates):
//! - `cs_inter`: IntCurveSurface_HInter::Perform for an Adaptor3d_CurveOnSurface that is a conic against a
//!   GeomAdaptor_Surface on a plane, cylinder, cone or sphere: the IntAna branches of IntCurveSurface_Inter.pxx
//!   (PerformBounds, PerformConicSurf{Line,Circle,Ellipse,Parabola,Hyperbola}, AppendIntAna) and
//!   IntCurveSurface_InterUtils.pxx (ProcessIntAna, ComputeAppendPoint, ComputeTransitions,
//!   ComputeParamsOnQuadric), widened from occt-classify's line-only copy. The polyhedral branches are not
//!   reachable from here (no torus, no near-flat cone) and give NotImplemented.
//! - `all_roots`: math_FunctionSample and math_FunctionAllRoots with their state numbers.
//!
//! TreatLC and IsRegularity read the TopoDS_Edge behind the domain; Adaptor3d_TopolTool has none, so they return
//! at once (1 and false), as in OCCT for this domain.

use super::all_roots::{FunctionAllRoots, FunctionSample};
use crate::adaptor::hsurface_tool::real_to_int_x86;
use crate::adaptor::topol_tool::TopolTool;
use crate::adaptor::{HCurve2d, HVertexHandle};
use crate::intpatch::arc_function::ArcFunction;
use crate::intpatch::hinter_tool;
use crate::{Error, Result};
use occt_geom::{CurveType, SurfaceType};
use occt_gp::{precision, Pnt};
use occt_math::function::{Function, FunctionWithDerivative};
use occt_math::BrentMinimum;
use std::sync::Arc;

/// IntPatch_ThePathPointOfTheSOnBounds
#[derive(Clone, Debug)]
pub struct PathPoint {
    pub point: Pnt,
    pub tol: f64,
    pub isnew: bool,
    pub vtx: Option<HVertexHandle>,
    pub arc: HCurve2d,
    pub param: f64,
}

impl PathPoint {
    /// (P, Tol, V, A, Parameter): a point on a vertex.
    pub fn on_vertex(p: Pnt, tol: f64, v: HVertexHandle, a: HCurve2d, param: f64) -> PathPoint {
        PathPoint { point: p, tol, isnew: false, vtx: Some(v), arc: a, param }
    }
    /// (P, Tol, A, Parameter): a new point. OCCT's SetValue keeps the old vertex handle; it is unreadable then.
    pub fn new_point(p: Pnt, tol: f64, a: HCurve2d, param: f64) -> PathPoint {
        PathPoint { point: p, tol, isnew: true, vtx: None, arc: a, param }
    }
    pub fn value(&self) -> &Pnt {
        &self.point
    }
    pub fn tolerance(&self) -> f64 {
        self.tol
    }
    pub fn is_new(&self) -> bool {
        self.isnew
    }
    /// Vertex(): DomainError on a new point.
    pub fn vertex(&self) -> Result<&HVertexHandle> {
        if self.isnew {
            return Err(Error::Domain("IntPatch_ThePathPointOfTheSOnBounds::Vertex"));
        }
        self.vtx.as_ref().ok_or(Error::Domain("IntPatch_ThePathPointOfTheSOnBounds::Vertex"))
    }
    pub fn arc(&self) -> &HCurve2d {
        &self.arc
    }
    pub fn parameter(&self) -> f64 {
        self.param
    }
}

/// IntPatch_TheSegmentOfTheSOnBounds
#[derive(Clone, Debug)]
pub struct Segment {
    pub arc: HCurve2d,
    pub first: Option<PathPoint>,
    pub last: Option<PathPoint>,
}

impl Segment {
    fn new(arc: &HCurve2d) -> Segment {
        Segment { arc: arc.clone(), first: None, last: None }
    }
    pub fn curve(&self) -> &HCurve2d {
        &self.arc
    }
    pub fn has_first_point(&self) -> bool {
        self.first.is_some()
    }
    pub fn has_last_point(&self) -> bool {
        self.last.is_some()
    }
    pub fn first_point(&self) -> Result<&PathPoint> {
        self.first.as_ref().ok_or(Error::Domain("IntPatch_TheSegmentOfTheSOnBounds::FirstPoint"))
    }
    pub fn last_point(&self) -> Result<&PathPoint> {
        self.last.as_ref().ok_or(Error::Domain("IntPatch_TheSegmentOfTheSOnBounds::LastPoint"))
    }
    /// SetLimitPoint(V, First)
    pub fn set_limit_point(&mut self, v: &PathPoint, first: bool) {
        if first {
            self.first = Some(v.clone());
        } else {
            self.last = Some(v.clone());
        }
    }
}

/// IntPatch_TheSOnBounds
#[derive(Clone, Debug, Default)]
pub struct SearchOnBoundaries {
    done: bool,
    all: bool,
    spnt: Vec<PathPoint>,
    sseg: Vec<Segment>,
}

/// RealToInt: clamped to the int range; a NaN converts to INT_MIN on x86.
fn real_to_int(x: f64) -> i32 {
    if x < i32::MIN as f64 {
        i32::MIN
    } else if x > i32::MAX as f64 {
        i32::MAX
    } else {
        real_to_int_x86(x)
    }
}

fn check(func: &mut ArcFunction) -> Result<()> {
    match func.take_error() {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

/// MinFunction: F(t)^2 for math_BrentMinimum.
struct MinFunction<'f, 'a> {
    func: &'f mut ArcFunction<'a>,
}

impl Function for MinFunction<'_, '_> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        if !self.func.value(x, f) {
            return false;
        }
        *f *= *f;
        true
    }
    fn get_state_number(&mut self) -> i32 {
        0
    }
}

fn valpoint(func: &ArcFunction, i: i32) -> Result<Pnt> {
    // OCCT reads the sequence unchecked (No_Exception); an index outside it is undefined behaviour there.
    func.valpoint(i)
}

fn find_vertex(a: &HCurve2d, domain: &mut TopolTool, func: &mut ArcFunction, pnt: &mut Vec<PathPoint>, toler: f64) -> Result<()> {
    domain.initialize_arc(a)?;
    domain.init_vertex_iterator();
    while domain.more_vertex() {
        let vtx = domain.vertex()?;
        let param = hinter_tool::parameter(&vtx, a)?;
        let mut valf = 0.0;
        func.value(param, &mut valf);
        check(func)?;
        if valf.abs() <= toler {
            let itemp = func.get_state_number();
            pnt.push(PathPoint::on_vertex(valpoint(func, itemp)?, toler, vtx, a.clone(), param));
        }
        domain.next_vertex();
    }
    Ok(())
}

fn is_degenerated_quadric(q: &crate::intsurf::quadric::Quadric) -> Result<bool> {
    if q.type_quadric() == SurfaceType::Cone {
        let a = q.cone()?.semi_angle().abs();
        if !(0.02..=1.55).contains(&a) {
            return Ok(true);
        }
    }
    Ok(false)
}

#[derive(Clone, Copy, Debug)]
struct SolInfo {
    index: usize,
    value: f64,
}

#[allow(clippy::too_many_arguments)]
fn bounded_arc(
    a: &HCurve2d,
    domain: &mut TopolTool,
    pdeb: f64,
    pfin: f64,
    func: &mut ArcFunction,
    pnt: &mut Vec<PathPoint>,
    seg: &mut Vec<Segment>,
    tol_boundary: f64,
    tol_tangency: f64,
    recheck_on_regularity: bool,
) -> Result<bool> {
    let mut nbi = 0usize;
    let mut nbp = 0usize;
    let (mut pardeb, mut parfin) = (0.0, 0.0);
    let mut eps_x = 1.0e-10;
    let mut nb_echant = func.nb_samples()?;
    if nb_echant < 100 {
        nb_echant = 100;
    }
    let mut n_tol_tangency = tol_tangency;
    if (pfin - pdeb) < (tol_tangency * 10.0) {
        n_tol_tangency = (pfin - pdeb) * 0.1;
    }
    if eps_x > (n_tol_tangency + n_tol_tangency) {
        eps_x = n_tol_tangency * 0.1;
    }

    // Rejection: bound F on [Pdeb, Pfin] from 6 samples and their slopes.
    let mut rejection = true;
    let mut minr = f64::MAX;
    let mut maxr = -minr;
    let mut maxdr = -minr;
    let mut dur = (pfin - pdeb) * 0.2;
    let mut ur = pdeb;
    for _ in 1..=6 {
        let (mut f, mut d) = (0.0, 0.0);
        if func.values(ur, &mut f, &mut d) {
            if d < 0.0 {
                d = -d;
            }
            d *= dur + dur;
            if d > maxdr {
                maxdr = d;
            }
            let lminr = f - d;
            let lmaxr = f + d;
            if lminr < minr {
                minr = lminr;
            }
            if lmaxr > maxr {
                maxr = lmaxr;
            }
            if minr < 0.0 && maxr > 0.0 {
                rejection = false;
                break;
            }
        }
        check(func)?;
        ur += dur;
    }
    if rejection {
        dur = 0.001 + maxdr + (maxr - minr) * 0.1;
        minr -= dur;
        maxr += dur;
        if minr < 0.0 && maxr > 0.0 {
            rejection = false;
        }
    }
    let mut arcsol = false;
    if rejection {
        return Ok(arcsol);
    }

    let quadric = *func.quadric();
    let type_quad = quadric.type_quadric();
    let mut type_con_s = CurveType::OtherCurve;
    let mut int_cs: Option<Vec<cs_inter::CSPoint>> = None;
    let mut is_int_cs_done = false;
    let mut p_sol: Option<FunctionAllRoots> = None;
    let echant = FunctionSample::new(pdeb, pfin, nb_echant);

    let mut aelargir = true;
    let mut maxdist = tol_boundary + tol_tangency;
    let mut i = 1;
    while i <= nb_echant && aelargir {
        let u = echant.get_parameter(i);
        let mut dist = 0.0;
        if func.value(u, &mut dist) && (dist > maxdist || -dist > maxdist) {
            aelargir = false;
        }
        check(func)?;
        i += 1;
    }
    if !(aelargir && maxdist < 0.01) {
        maxdist = tol_boundary;
    }

    if type_quad != SurfaceType::OtherSurface {
        let surf = func.surface().ok_or(Error::Failure("IntPatch_ArcFunction: no surface"))?;
        let cons = occt_brepadaptor::curve_on_surface::CurveOnSurface::new((**a).clone(), surf.clone())?;
        type_con_s = cons.get_type();
        let conic = matches!(
            type_con_s,
            CurveType::Line | CurveType::Circle | CurveType::Ellipse | CurveType::Parabola | CurveType::Hyperbola
        );
        if conic
            && type_quad != SurfaceType::Torus
            && !cs_inter::is_degenerated_curve(&cons)?
            && !is_degenerated_quadric(&quadric)?
        {
            let gahsurf = cs_inter::quadric_surface(&quadric)?;
            let pts = cs_inter::perform(&cons, &gahsurf)?;
            nbp = pts.len();
            int_cs = Some(pts);
            is_int_cs_done = true;
        }
        if nbp == 0 && nbi == 0 {
            is_int_cs_done = false;
        }
    }

    if !is_int_cs_done {
        let sol = FunctionAllRoots::new(func, &echant, eps_x, maxdist, maxdist);
        check(func)?;
        if !sol.is_done() {
            return Err(Error::Failure("IntStart_SearchOnBoundaries: math_FunctionAllRoots"));
        }
        nbp = sol.nb_points();
        p_sol = Some(sol);
    }

    // RecheckOnRegularity needs IsRegularity, false without an edge: the branch is never taken here.
    let _ = recheck_on_regularity && nbp > 0 && is_regularity(domain);

    if nbp > 0 {
        let mut a_si: Vec<SolInfo> = (1..=nbp)
            .map(|k| SolInfo {
                index: k,
                value: if is_int_cs_done {
                    int_cs.as_ref().unwrap()[k - 1].w
                } else {
                    p_sol.as_ref().unwrap().get_point(k)
                },
            })
            .collect();
        // std::sort on operator<; for up to 16 entries it is an insertion sort, which is stable like this one.
        a_si.sort_by(|x, y| x.value.partial_cmp(&y.value).unwrap_or(std::cmp::Ordering::Equal));
        let ip = treat_lc(domain);
        if ip != 0 {
            for i in 0..nbp - 1 {
                let mut parap1 = a_si[i + 1].value;
                let mut para = a_si[i].value;
                let mut param = (para + parap1) * 0.5;
                let (mut yf, mut ym, mut yl) = (0.0, 0.0, 0.0);
                let okm = func.value(param, &mut ym);
                check(func)?;
                if okm && ym.abs() < maxdist {
                    let sm = 1f64.copysign(ym);
                    let mut a_tang = func.value(para, &mut yf) && func.value(parap1, &mut yl);
                    check(func)?;
                    if a_tang {
                        a_tang = a_tang && yf.abs() < maxdist && yl.abs() < maxdist;
                    }
                    if a_tang && is_int_cs_done && type_con_s == CurveType::Line {
                        let sf = 1f64.copysign(yf);
                        let sl = 1f64.copysign(yl);
                        a_tang = a_tang && (sm == sf) && (sm == sl);
                    }
                    if a_tang {
                        let mut a_tol = tol_boundary * 1000.0;
                        if a_tol > 0.001 {
                            a_tol = 0.001;
                        }
                        parap1 = if parap1.abs() < 1.0e9 { parap1 } else if parap1 >= 0.0 { 1.0e9 } else { -1.0e9 };
                        para = if para.abs() < 1.0e9 { para } else if para >= 0.0 { 1.0e9 } else { -1.0e9 };
                        let a_nb_nodes = real_to_int(((parap1 - para) / a_tol).ceil());
                        let mut a_val = f64::MAX;
                        let mut a_val_max = 0.0;
                        let a_delta = (parap1 - para) / (a_nb_nodes as f64 + 1.0);
                        // `ii <= aNbNodes + 1` in int: for aNbNodes = INT_MAX (RealToInt of a huge node count, as on
                        // an arc whose bounds came from ComputeBoundsfromInfinite) the sum overflows to INT_MIN and
                        // OCCT's loop does not run. Signed overflow is UB; the release build wraps.
                        let last = a_nb_nodes.wrapping_add(1);
                        let mut ii: i32 = 0;
                        while ii <= last {
                            let a_cur_par = if ii < last { para + ii as f64 * a_delta } else { parap1 };
                            let mut a_cur_val = 0.0;
                            if func.value(a_cur_par, &mut a_cur_val) {
                                let an_abs_val = a_cur_val.abs();
                                if an_abs_val < a_val {
                                    a_val = an_abs_val;
                                    param = a_cur_par;
                                }
                                if an_abs_val > a_val_max {
                                    a_val_max = an_abs_val;
                                }
                            }
                            check(func)?;
                            ii += 1;
                        }
                        if is_int_cs_done && a_nb_nodes > 1 {
                            a_tang = (param - para).abs() > eps_x
                                && (parap1 - param).abs() > eps_x
                                && 0.01 * a_val_max <= a_val;
                        }
                        if a_tang {
                            a_si[i].value = pdeb - 1.0;
                            a_si[i + 1].value = param;
                        }
                    }
                }
            }
            for i in 0..nbp {
                let mut para = a_si[i].value;
                if (para - pdeb) < eps_x || (pfin - para) < eps_x {
                    continue;
                }
                let mut dist = 0.0;
                let ok = func.value(para, &mut dist);
                check(func)?;
                if !ok {
                    continue;
                }
                dist = dist.abs();
                let mut an_indx = -1;
                let a_param = a_si[i].value;
                if dist < maxdist
                    && !is_int_cs_done
                    && ((a_param - pdeb).abs() <= precision::p_confusion()
                        || (a_param - pfin).abs() <= precision::p_confusion())
                {
                    an_indx = p_sol.as_ref().unwrap().get_point_state(a_si[i].index);
                }
                let mut a_pnt = if an_indx < 0 { *func.last_computed_point() } else { valpoint(func, an_indx)? };
                if dist > 0.1 * precision::confusion() {
                    let a_f_par = if i == 0 { pdeb } else { (para + a_si[i - 1].value) / 2.0 };
                    let a_l_par = if i == nbp - 1 { pfin } else { (para + a_si[i + 1].value) / 2.0 };
                    let mut a_min = BrentMinimum::new(precision::confusion(), 100, 1.0e-12);
                    a_min.perform(&mut MinFunction { func: &mut *func }, a_f_par, para, a_l_par);
                    check(func)?;
                    if a_min.is_done() {
                        para = a_min.location()?;
                        let p2d = a.value(para)?;
                        let s = func.surface().ok_or(Error::Failure("IntPatch_ArcFunction: no surface"))?;
                        a_pnt = s.value(p2d.x(), p2d.y())?;
                    }
                }
                point_process(&a_pnt, para, a, domain, pnt, tol_boundary)?;
            }
        }
    }

    if !is_int_cs_done {
        nbi = p_sol.as_ref().unwrap().nb_intervals();
    }
    if !recheck_on_regularity && nbp > 0 {
        nbi = 0;
    }
    for i in 1..=nbi {
        // IntCurveSurface_HInter never appends a segment (AppendSegment is empty), so only math_FunctionAllRoots
        // intervals reach this loop.
        let sol = p_sol.as_ref().ok_or(Error::Failure("IntStart_SearchOnBoundaries: segment without roots"))?;
        let mut newseg = Segment::new(a);
        (pardeb, parfin) = sol.get_interval(i);
        let (ideb, ifin) = sol.get_interval_state(i);
        let ptdeb = valpoint(func, ideb)?;
        let ptfin = valpoint(func, ifin)?;
        let ranged = point_process(&ptdeb, pardeb, a, domain, pnt, tol_boundary)?;
        newseg.set_limit_point(&pnt[ranged - 1], true);
        let rangef = point_process(&ptfin, parfin, a, domain, pnt, tol_boundary)?;
        newseg.set_limit_point(&pnt[rangef - 1], false);
        seg.push(newseg);
    }
    if nbi == 1 && (pardeb - pdeb).abs() < precision::p_confusion() && (parfin - pfin).abs() < precision::p_confusion() {
        arcsol = true;
    }
    Ok(arcsol)
}

/// ComputeBoundsfromInfinite: finite bounds for an infinite arc from the linear behaviour of F.
fn compute_bounds_from_infinite(func: &mut ArcFunction) -> Result<(f64, f64)> {
    let (pdeb, pfin);
    let mut u0 = 0.0;
    let du = 0.001;
    let (mut dist0, mut dist1) = (0.0, 0.0);
    func.value(u0, &mut dist0);
    func.value(u0 + du, &mut dist1);
    check(func)?;
    let mut d_dist = dist1 - dist0;
    if d_dist != 0.0 {
        u0 -= du * dist0 / d_dist;
        let mut umin = u0 - 1e5;
        func.value(umin, &mut dist0);
        func.value(umin + du, &mut dist1);
        check(func)?;
        d_dist = dist1 - dist0;
        if d_dist != 0.0 {
            umin -= du * dist0 / d_dist;
        } else {
            umin -= 10.0;
        }
        let mut umax = u0 + 1e8;
        func.value(umax, &mut dist0);
        func.value(umax + du, &mut dist1);
        check(func)?;
        d_dist = dist1 - dist0;
        if d_dist != 0.0 {
            umax -= du * dist0 / d_dist;
        } else {
            umax += 10.0;
        }
        if umin > u0 {
            umin = u0 - 10.0;
        }
        if umax < u0 {
            umax = u0 + 10.0;
        }
        pfin = umax + 10. * (umax - umin);
        pdeb = umin - 10. * (umax - umin);
    } else {
        pdeb = 1e10;
        pfin = -1e10;
    }
    Ok((pdeb, pfin))
}

/// PointProcess: the index (1-based) in `pnt` of the point at `para` on `a`, added if new.
fn point_process(pt: &Pnt, para: f64, a: &HCurve2d, domain: &mut TopolTool, pnt: &mut Vec<PathPoint>, tol: f64) -> Result<usize> {
    let nbsol = pnt.len();
    domain.initialize_arc(a)?;
    domain.init_vertex_iterator();
    let mut found = false;
    let mut goon = domain.more_vertex();
    let mut range = 0;
    while goon {
        let vtx = domain.vertex()?;
        let dist = (para - hinter_tool::parameter(&vtx, a)?).abs();
        let toler = hinter_tool::tolerance(&vtx, a);
        if dist <= toler {
            let mut k = 1;
            let mut fnd = k > nbsol;
            while !fnd {
                let ptsol = &pnt[k - 1];
                if !ptsol.is_new()
                    && domain.identical(ptsol.vertex()?, &vtx)
                    && Arc::ptr_eq(ptsol.arc(), a)
                    && (ptsol.parameter() - para).abs() <= toler
                {
                    fnd = true;
                } else {
                    k += 1;
                    fnd = k > nbsol;
                }
            }
            if k <= nbsol {
                range = k;
            } else {
                pnt.push(PathPoint::on_vertex(*pt, tol, vtx, a.clone(), para));
                range = pnt.len();
            }
            found = true;
            goon = false;
        } else {
            domain.next_vertex();
            goon = domain.more_vertex();
        }
    }
    if !found {
        let mut found_internal = false;
        for (k, ptsol) in pnt.iter().enumerate() {
            if !Arc::ptr_eq(ptsol.arc(), a) || !ptsol.is_new() {
                continue;
            }
            if (ptsol.parameter() - para).abs() <= precision::p_confusion() {
                found_internal = true;
                range = k + 1;
            }
        }
        if !found_internal {
            let mut tol2 = tol * 1000.0;
            if tol2 > 0.005 {
                tol2 = 0.005;
            }
            pnt.push(PathPoint::new_point(*pt, tol2, a.clone(), para));
            range = pnt.len();
        }
    }
    Ok(range)
}

/// IsRegularity: BRep_Tool::HasContinuity of the domain's edge; false without one.
fn is_regularity(domain: &TopolTool) -> bool {
    if domain.edge().is_none() {
        return false;
    }
    // An edge-backed TopolTool (BRepTopAdaptor_TopolTool) is not part of this port.
    false
}

/// TreatLC: returns 1 at once without an edge (the line/cone special case needs the TopoDS_Edge).
fn treat_lc(domain: &TopolTool) -> i32 {
    let _ = domain.edge();
    1
}

impl SearchOnBoundaries {
    pub fn new() -> Self {
        Self::default()
    }

    /// Perform(Func, Domain, TolBoundary, TolTangency, RecheckOnRegularity)
    pub fn perform(
        &mut self,
        func: &mut ArcFunction,
        domain: &mut TopolTool,
        tol_boundary: f64,
        tol_tangency: f64,
        recheck_on_regularity: bool,
    ) -> Result<()> {
        self.done = false;
        self.spnt.clear();
        self.sseg.clear();
        domain.init();
        self.all = domain.more();
        while domain.more() {
            let a = domain.value()?;
            // HasBeenSeen is always false for IntPatch_HInterTool: the "known points" branch is dead.
            func.set_arc(&a);
            find_vertex(&a, domain, func, &mut self.spnt, tol_boundary)?;
            let (mut pdeb, mut pfin) = hinter_tool::bounds(&a);
            if precision::is_negative_infinite(pdeb) || precision::is_positive_infinite(pfin) {
                (pdeb, pfin) = compute_bounds_from_infinite(func)?;
            }
            let arcsol = bounded_arc(
                &a,
                domain,
                pdeb,
                pfin,
                func,
                &mut self.spnt,
                &mut self.sseg,
                tol_boundary,
                tol_tangency,
                recheck_on_regularity,
            )?;
            self.all = self.all && arcsol;
            domain.next();
        }
        self.done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    /// AllArcSolution: NotDone before Perform.
    pub fn all_arc_solution(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("IntStart_SearchOnBoundaries::AllArcSolution"));
        }
        Ok(self.all)
    }
    pub fn nb_points(&self) -> usize {
        self.spnt.len()
    }
    /// Point(Index), 1-based.
    pub fn point(&self, index: usize) -> Result<&PathPoint> {
        if index < 1 {
            return Err(Error::OutOfRange("IntStart_SearchOnBoundaries::Point"));
        }
        self.spnt.get(index - 1).ok_or(Error::OutOfRange("IntStart_SearchOnBoundaries::Point"))
    }
    pub fn points(&self) -> &[PathPoint] {
        &self.spnt
    }
    pub fn nb_segments(&self) -> usize {
        self.sseg.len()
    }
    /// Segment(Index), 1-based.
    pub fn segment(&self, index: usize) -> Result<&Segment> {
        if index < 1 {
            return Err(Error::OutOfRange("IntStart_SearchOnBoundaries::Segment"));
        }
        self.sseg.get(index - 1).ok_or(Error::OutOfRange("IntStart_SearchOnBoundaries::Segment"))
    }
    pub fn segments(&self) -> &[Segment] {
        &self.sseg
    }
}

/// IntCurveSurface_HInter for a conic Adaptor3d_CurveOnSurface against an elementary quadric. See the module header.
mod cs_inter {
    use crate::intsurf::quadric::Quadric;
    use crate::{Error, Result};
    use occt_brepadaptor::curve_on_surface::CurveOnSurface;
    use occt_brepadaptor::SurfaceAdaptor;
    use occt_geom::{CurveType, GeomAdaptorSurface, Surface as GSurface, SurfaceType};
    use occt_geom::elementary::{ConicalSurface, CylindricalSurface, Plane, SphericalSurface};
    use occt_gp::{elclib, elslib, precision, Pnt, Vec3};
    use occt_intana::{IntConicQuad, Quadric as AnaQuadric};
    use std::f64::consts::PI;
    use std::sync::Arc;

    const THE_TOLTANGENCY: f64 = 0.00000001;
    const THE_TOLERANCE_ANGULAIRE: f64 = 1.0e-12;
    const THE_TOLERANCE: f64 = 0.00000001;

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub enum TransitionOnCurve {
        Tangent,
        In,
        Out,
    }

    /// IntCurveSurface_IntersectionPoint (the point is kept for fidelity; SearchOnBoundaries reads W only)
    #[allow(dead_code)]
    #[derive(Clone, Copy, Debug)]
    pub struct CSPoint {
        pub p: Pnt,
        pub u: f64,
        pub v: f64,
        pub w: f64,
        pub trans: TransitionOnCurve,
    }

    /// IsDegenerated(Adaptor3d_CurveOnSurface): a circle of radius <= Confusion.
    pub fn is_degenerated_curve(c: &CurveOnSurface) -> Result<bool> {
        if c.get_type() == CurveType::Circle && c.circle()?.radius() <= precision::confusion() {
            return Ok(true);
        }
        Ok(false)
    }

    /// new GeomAdaptor_Surface(new Geom_<quadric>(aQuadric.<quadric>())) (no torus here).
    pub fn quadric_surface(q: &Quadric) -> Result<SurfaceAdaptor> {
        let g = match q.type_quadric() {
            SurfaceType::Plane => GSurface::Plane(Plane::from_pln(&q.plane())),
            SurfaceType::Cylinder => GSurface::Cylinder(CylindricalSurface::from_cylinder(&q.cylinder()?)),
            SurfaceType::Cone => GSurface::Cone(ConicalSurface::from_cone(&q.cone()?)),
            SurfaceType::Sphere => GSurface::Sphere(SphericalSurface::from_sphere(&q.sphere()?)),
            _ => return Err(Error::NotImplemented("IntCurveSurface_HInter on a torus quadric")),
        };
        Ok(SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&Arc::new(g))?))
    }

    /// IntCurveSurface_Intersection::Append(Point)
    fn append(points: &mut Vec<CSPoint>, p: CSPoint) {
        let eq = |a: f64, b: f64| (a - b).abs() < 1e-8;
        for q in points.iter() {
            if eq(p.u, q.u) && eq(p.v, q.v) && eq(p.w, q.w) && p.trans == q.trans {
                return;
            }
        }
        points.push(p);
    }

    /// Perform(curve, surface): the points (no segments: AppendSegment is empty). Always done.
    pub fn perform(c: &CurveOnSurface, s: &SurfaceAdaptor) -> Result<Vec<CSPoint>> {
        let mut points = Vec::new();
        // DecomposeSurfaceIntervals: an elementary surface is one C2 interval; ClampUVParameters only feeds the
        // polyhedral path.
        let st = s.get_type()?;
        let ana = match c.get_type() {
            CurveType::Line => {
                let l = c.line()?;
                match st {
                    SurfaceType::Plane => IntConicQuad::lin_pln(&l, &s.plane()?, THE_TOLERANCE_ANGULAIRE, 0.0, 0.0),
                    SurfaceType::Cylinder => IntConicQuad::lin_quadric(&l, &AnaQuadric::from_cylinder(&s.cylinder()?)),
                    SurfaceType::Sphere => IntConicQuad::lin_quadric(&l, &AnaQuadric::from_sphere(&s.sphere()?)),
                    SurfaceType::Cone => {
                        let correction = 1.0e5 * precision::angular();
                        let cn = s.cone()?;
                        if cn.semi_angle().abs() < PI / 2.0 - correction {
                            IntConicQuad::lin_quadric(&l, &AnaQuadric::from_cone(&cn))
                        } else {
                            return Err(Error::NotImplemented("IntCurveSurface_HInter: polyhedral path"));
                        }
                    }
                    _ => return Err(Error::NotImplemented("IntCurveSurface_HInter: polyhedral path")),
                }
            }
            CurveType::Circle => {
                let k = c.circle()?;
                match st {
                    SurfaceType::Plane => IntConicQuad::circ_pln(&k, &s.plane()?, THE_TOLERANCE_ANGULAIRE, THE_TOLERANCE),
                    SurfaceType::Cylinder => IntConicQuad::circ_quadric(&k, &AnaQuadric::from_cylinder(&s.cylinder()?)),
                    SurfaceType::Cone => IntConicQuad::circ_quadric(&k, &AnaQuadric::from_cone(&s.cone()?)),
                    SurfaceType::Sphere => IntConicQuad::circ_quadric(&k, &AnaQuadric::from_sphere(&s.sphere()?)),
                    _ => return Err(Error::NotImplemented("IntCurveSurface_HInter: polygon path")),
                }
            }
            CurveType::Ellipse => {
                let e = c.ellipse()?;
                match st {
                    SurfaceType::Plane => IntConicQuad::elips_pln(&e, &s.plane()?, THE_TOLERANCE_ANGULAIRE, THE_TOLERANCE),
                    SurfaceType::Cylinder => IntConicQuad::elips_quadric(&e, &AnaQuadric::from_cylinder(&s.cylinder()?)),
                    SurfaceType::Cone => IntConicQuad::elips_quadric(&e, &AnaQuadric::from_cone(&s.cone()?)),
                    SurfaceType::Sphere => IntConicQuad::elips_quadric(&e, &AnaQuadric::from_sphere(&s.sphere()?)),
                    _ => return Err(Error::NotImplemented("IntCurveSurface_HInter: polygon path")),
                }
            }
            CurveType::Parabola => {
                let p = c.parabola()?;
                match st {
                    SurfaceType::Plane => IntConicQuad::parab_pln(&p, &s.plane()?, THE_TOLERANCE_ANGULAIRE),
                    SurfaceType::Cylinder => IntConicQuad::parab_quadric(&p, &AnaQuadric::from_cylinder(&s.cylinder()?)),
                    SurfaceType::Cone => IntConicQuad::parab_quadric(&p, &AnaQuadric::from_cone(&s.cone()?)),
                    SurfaceType::Sphere => IntConicQuad::parab_quadric(&p, &AnaQuadric::from_sphere(&s.sphere()?)),
                    _ => return Err(Error::NotImplemented("IntCurveSurface_HInter: polyhedral path")),
                }
            }
            CurveType::Hyperbola => {
                let h = c.hyperbola()?;
                match st {
                    SurfaceType::Plane => IntConicQuad::hypr_pln(&h, &s.plane()?, THE_TOLERANCE_ANGULAIRE),
                    SurfaceType::Cylinder => IntConicQuad::hypr_quadric(&h, &AnaQuadric::from_cylinder(&s.cylinder()?)),
                    SurfaceType::Cone => IntConicQuad::hypr_quadric(&h, &AnaQuadric::from_cone(&s.cone()?)),
                    SurfaceType::Sphere => IntConicQuad::hypr_quadric(&h, &AnaQuadric::from_sphere(&s.sphere()?)),
                    _ => return Err(Error::NotImplemented("IntCurveSurface_HInter: polyhedral path")),
                }
            }
            _ => return Err(Error::NotImplemented("IntCurveSurface_HInter: curve/quadric exact path")),
        };
        // AppendIntAna / ProcessIntAna
        if !ana.is_done() {
            return Ok(points);
        }
        if ana.is_in_quadric()? || ana.is_parallel()? {
            return Ok(points);
        }
        let mut found = Vec::new();
        for i in 1..=ana.nb_points()? {
            let p = *ana.point(i)?;
            let w = ana.param_on_conic(i)?;
            let (u, v) = params_on_quadric(s, st, &p)?;
            if let Some(pt) = compute_append_point(c, w, s, st, u, v)? {
                found.push(pt);
            }
        }
        for p in found {
            append(&mut points, p);
        }
        Ok(points)
    }

    /// ComputeParamsOnQuadric
    fn params_on_quadric(s: &SurfaceAdaptor, st: SurfaceType, p: &Pnt) -> Result<(f64, f64)> {
        Ok(match st {
            SurfaceType::Plane => elslib::parameters_pln(&s.plane()?, p),
            SurfaceType::Cylinder => elslib::parameters_cylinder(&s.cylinder()?, p),
            SurfaceType::Cone => elslib::parameters_cone(&s.cone()?, p),
            SurfaceType::Sphere => elslib::parameters_sphere(&s.sphere()?, p),
            _ => (0.0, 0.0),
        })
    }

    /// ComputeAppendPoint
    fn compute_append_point(c: &CurveOnSurface, lw: f64, s: &SurfaceAdaptor, st: SurfaceType, su: f64, sv: f64) -> Result<Option<CSPoint>> {
        let w0 = c.first_parameter();
        let w1 = c.last_parameter();
        let u0 = s.first_u_parameter();
        let u1 = s.last_u_parameter();
        let v0 = s.first_v_parameter();
        let v1 = s.last_v_parameter();
        let (mut w, mut u, mut v) = (lw, su, sv);
        let ct = c.get_type();
        if c.is_periodic()? || ct == CurveType::Circle || ct == CurveType::Ellipse {
            w = elclib::in_period(w, w0, w0 + c.period()?);
        }
        if (w0 - w) >= THE_TOLTANGENCY || (w - w1) >= THE_TOLTANGENCY {
            return Ok(None);
        }
        if s.is_u_periodic()? || st == SurfaceType::Cylinder || st == SurfaceType::Cone || st == SurfaceType::Sphere {
            u = elclib::in_period(u, u0, u0 + s.u_period()?);
        }
        if s.is_v_periodic()? {
            v = elclib::in_period(v, v0, v0 + s.v_period()?);
        }
        if (u0 - u) >= THE_TOLTANGENCY || (u - u1) >= THE_TOLTANGENCY {
            return Ok(None);
        }
        if (v0 - v) >= THE_TOLTANGENCY || (v - v1) >= THE_TOLTANGENCY {
            return Ok(None);
        }
        let trans = compute_transitions(c, w, s, u, v)?;
        let p = c.value(w)?;
        Ok(Some(CSPoint { p, u, v, w, trans }))
    }

    fn scale_direction(v: &mut Vec3) -> bool {
        let scale = v.x().abs().max(v.y().abs()).max(v.z().abs());
        if scale == 0.0 {
            return false;
        }
        *v = Vec3::new(v.x() / scale, v.y() / scale, v.z() / scale);
        true
    }

    /// ComputeTransitions
    fn compute_transitions(c: &CurveOnSurface, w: f64, s: &SurfaceAdaptor, u: f64, v: f64) -> Result<TransitionOnCurve> {
        let sd = s.d1(u, v)?;
        let (mut d1u, mut d1v) = (sd.d1u, sd.d1v);
        if !scale_direction(&mut d1u) || !scale_direction(&mut d1v) {
            return Ok(TransitionOnCurve::Tangent);
        }
        let mut nsurf = d1u.crossed(&d1v);
        let mut dc = c.d1(w)?.d1;
        if scale_direction(&mut nsurf) && scale_direction(&mut dc) {
            let dot = nsurf.dot(&dc);
            let sq_tol = THE_TOLERANCE_ANGULAIRE * THE_TOLERANCE_ANGULAIRE * nsurf.square_magnitude() * dc.square_magnitude();
            if dot * dot > sq_tol {
                Ok(if dot < 0.0 { TransitionOnCurve::In } else { TransitionOnCurve::Out })
            } else {
                Ok(TransitionOnCurve::Tangent)
            }
        } else {
            Ok(TransitionOnCurve::Tangent)
        }
    }
}
