//! Port of `Contap_ThePathPointOfTheSearch`, `Contap_TheSegmentOfTheSearch`,
//! `Contap_TheSearch` (`IntStart_SearchOnBoundaries.gxx`), and
//! `Contap_TheSearchInside` (`IntStart_SearchInside.gxx`).

use crate::contap::{hcont_tool, ArcFunction, SurfFunction};
use crate::{Error, Result};
use occt_gp::precision;
use occt_gp::{Pnt, Pnt2d, Vec2d};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::adaptor::{HCurve2d, HVertexHandle, Surface};
use occt_intss::intsurf::interior_point::InteriorPoint;
use occt_math::function::{Function, FunctionSet, FunctionWithDerivative};
use occt_math::{BrentMinimum as Brent, FunctionSetRoot, Vector};
use occt_topo::top_abs::State;

/// `Contap_ThePathPointOfTheSearch`.
#[derive(Clone, Debug)]
pub struct PathPointOfSearch {
    pub point: Pnt,
    pub tol: f64,
    pub isnew: bool,
    pub vtx: Option<HVertexHandle>,
    pub arc: HCurve2d,
    pub param: f64,
}

impl PathPointOfSearch {
    pub fn on_vertex(p: Pnt, tol: f64, v: HVertexHandle, a: HCurve2d, param: f64) -> Self {
        Self { point: p, tol, isnew: false, vtx: Some(v), arc: a, param }
    }
    pub fn new_point(p: Pnt, tol: f64, a: HCurve2d, param: f64) -> Self {
        Self { point: p, tol, isnew: true, vtx: None, arc: a, param }
    }
    #[inline] pub fn value(&self) -> Pnt { self.point }
    #[inline] pub fn tolerance(&self) -> f64 { self.tol }
    #[inline] pub fn is_new(&self) -> bool { self.isnew }
    #[inline] pub fn vertex(&self) -> Result<&HVertexHandle> {
        if self.isnew { return Err(Error::DomainError("Contap_ThePathPointOfTheSearch::Vertex")); }
        self.vtx.as_ref().ok_or(Error::DomainError("Contap_ThePathPointOfTheSearch::Vertex"))
    }
    #[inline] pub fn arc(&self) -> &HCurve2d { &self.arc }
    #[inline] pub fn parameter(&self) -> f64 { self.param }
}

/// `Contap_TheSegmentOfTheSearch`.
#[derive(Clone, Debug)]
pub struct SegmentOfSearch {
    arc: HCurve2d,
    hasfp: bool,
    thefp: Option<PathPointOfSearch>,
    haslp: bool,
    thelp: Option<PathPointOfSearch>,
}

impl SegmentOfSearch {
    pub fn new(arc: HCurve2d) -> Self {
        Self { arc, hasfp: false, thefp: None, haslp: false, thelp: None }
    }
    pub fn set_limit_point(&mut self, v: PathPointOfSearch, first: bool) {
        if first {
            self.hasfp = true;
            self.thefp = Some(v);
        } else {
            self.haslp = true;
            self.thelp = Some(v);
        }
    }
    #[inline] pub fn curve(&self) -> &HCurve2d { &self.arc }
    #[inline] pub fn has_first_point(&self) -> bool { self.hasfp }
    #[inline] pub fn first_point(&self) -> Result<&PathPointOfSearch> {
        self.thefp.as_ref().ok_or(Error::DomainError("SegmentOfSearch::FirstPoint"))
    }
    #[inline] pub fn has_last_point(&self) -> bool { self.haslp }
    #[inline] pub fn last_point(&self) -> Result<&PathPointOfSearch> {
        self.thelp.as_ref().ok_or(Error::DomainError("SegmentOfSearch::LastPoint"))
    }
}

fn find_all_roots_on_arc(
    func: &mut ArcFunction,
    u0: f64,
    u1: f64,
    nb_samples: usize,
    eps_x: f64,
    eps_f: f64,
    eps_nul: f64,
) -> (Vec<(f64, i32)>, Vec<(f64, i32, f64, i32)>) {
    let n = nb_samples.max(2);
    let mut vals = Vec::with_capacity(n + 1);
    let mut states = Vec::with_capacity(n + 1);
    let mut params = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let u = if i == 0 {
            u0
        } else if i == n {
            u1
        } else {
            ((n - i) as f64 * u0 + i as f64 * u1) / n as f64
        };
        let mut f = f64::NAN;
        let _ = func.value(u, &mut f);
        let st = func.get_state_number();
        params.push(u);
        vals.push(f);
        states.push(st);
    }

    let mut roots: Vec<(f64, i32)> = Vec::new();
    let mut segs: Vec<(f64, i32, f64, i32)> = Vec::new();

    let mut i = 0usize;
    while i < n {
        if vals[i].abs() <= eps_nul && vals[i + 1].abs() <= eps_nul {
            let start_i = i;
            let mut end_i = i + 1;
            while end_i < n && vals[end_i + 1].abs() <= eps_nul {
                end_i += 1;
            }
            let u_s = params[start_i];
            let s_s = states[start_i];
            let u_e = params[end_i];
            let s_e = states[end_i];
            let u_mid = 0.5 * (u_s + u_e);
            let mut fm = f64::NAN;
            if func.value(u_mid, &mut fm) && fm.abs() <= eps_nul {
                segs.push((u_s, s_s, u_e, s_e));
                i = end_i;
                continue;
            }
        }
        i += 1;
    }

    for i in 0..n {
        let (ua, fa) = (params[i], vals[i]);
        let (ub, fb) = (params[i + 1], vals[i + 1]);
        if !fa.is_finite() || !fb.is_finite() {
            continue;
        }
        if fa.abs() <= eps_f.min(1.0e-12)
            && !roots.iter().any(|&(ru, _)| (ru - ua).abs() <= eps_x)
            && !segs.iter().any(|&(us, _, ue, _)| ua >= us - eps_x && ua <= ue + eps_x)
        {
            let mut dummy = 0.0;
            let _ = func.value(ua, &mut dummy);
            let st = func.get_state_number();
            roots.push((ua, st));
            continue;
        }
        if (fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0) {
            let (mut lo, mut hi, mut flo) = (ua, ub, fa);
            let mut u = 0.5 * (lo + hi);
            let root_tol = eps_f.min(1.0e-12);
            for _ in 0..60 {
                let (mut fval, mut dval) = (0.0, 0.0);
                if !func.values(u, &mut fval, &mut dval) {
                    break;
                }
                if fval.abs() <= root_tol || (hi - lo).abs() <= eps_x {
                    break;
                }
                if (fval < 0.0) == (flo < 0.0) {
                    lo = u;
                    flo = fval;
                } else {
                    hi = u;
                }
                u = if dval.abs() > 1e-18 {
                    let cand = u - fval / dval;
                    if cand > lo && cand < hi { cand } else { 0.5 * (lo + hi) }
                } else {
                    0.5 * (lo + hi)
                };
            }
            let mut dummy = 0.0;
            let _ = func.value(u, &mut dummy);
            let st = func.get_state_number();
            if !roots.iter().any(|&(ru, _)| (ru - u).abs() <= eps_x)
                && !segs.iter().any(|&(us, _, ue, _)| u >= us - eps_x && u <= ue + eps_x)
            {
                roots.push((u, st));
            }
        } else if i + 2 <= n && vals[i + 2].is_finite() {
            let fc = vals[i + 2];
            if (fb.abs() < fa.abs() && fb.abs() <= fc.abs()) && fb.abs() < 1e-2 {
                struct AbsFn<'b, 'c> {
                    inner: &'b mut ArcFunction<'c>,
                }
                impl<'b, 'c> Function for AbsFn<'b, 'c> {
                    fn value(&mut self, x: f64, f: &mut f64) -> bool {
                        let mut v = 0.0;
                        if self.inner.value(x, &mut v) {
                            *f = v.abs();
                            true
                        } else {
                            false
                        }
                    }
                }
                let mut af = AbsFn { inner: func };
                let mut brent = Brent::new(eps_x, 100, 0.0);
                brent.perform(&mut af, ua, ub, params[i + 2]);
                if brent.is_done() {
                    if let Ok(minv) = brent.minimum() {
                        if minv.abs() <= eps_f {
                            if let Ok(u) = brent.location() {
                                let mut dummy = 0.0;
                                let _ = func.value(u, &mut dummy);
                                let st = func.get_state_number();
                                if !roots.iter().any(|&(ru, _)| (ru - u).abs() <= eps_x)
                                    && !segs.iter().any(|&(us, _, ue, _)| u >= us - eps_x && u <= ue + eps_x)
                                {
                                    roots.push((u, st));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    if n > 0 && vals[n].is_finite() && vals[n].abs() <= eps_f {
        let u = params[n];
        if !roots.iter().any(|&(ru, _)| (ru - u).abs() <= eps_x)
            && !segs.iter().any(|&(us, _, ue, _)| u >= us - eps_x && u <= ue + eps_x)
        {
            let mut dummy = 0.0;
            let _ = func.value(u, &mut dummy);
            let st = func.get_state_number();
            roots.push((u, st));
        }
    }
    (roots, segs)
}

/// `Contap_TheSearch`.
#[derive(Clone, Debug, Default)]
pub struct Search {
    done: bool,
    all: bool,
    spnt: Vec<PathPointOfSearch>,
    sseg: Vec<SegmentOfSearch>,
}

impl Search {
    pub fn new() -> Self { Self::default() }
    #[inline] pub fn is_done(&self) -> bool { self.done }
    #[inline] pub fn all_solution(&self) -> bool { self.all }
    #[inline] pub fn nb_points(&self) -> usize { self.spnt.len() }
    #[inline] pub fn point(&self, index_1based: usize) -> &PathPointOfSearch { &self.spnt[index_1based - 1] }
    #[inline] pub fn nb_segments(&self) -> usize { self.sseg.len() }
    #[inline] pub fn segment(&self, index_1based: usize) -> &SegmentOfSearch { &self.sseg[index_1based - 1] }

    pub fn perform(
        &mut self,
        func: &mut ArcFunction,
        domain: &mut TopolTool,
        tol_boundary: f64,
        tol_tangency: f64,
        _recheck_on_regularity: bool,
    ) -> Result<()> {
        self.done = false;
        self.all = true;
        self.spnt.clear();
        self.sseg.clear();
        func.reset_points();

        domain.init();
        while domain.more() {
            let arc = domain.value().map_err(|_| Error::DomainError("Search::Value"))?.clone();
            let (mut p_deb, mut p_fin) = hcont_tool::bounds(&arc);
            if p_deb > p_fin {
                std::mem::swap(&mut p_deb, &mut p_fin);
            }
            if !p_deb.is_finite() || !p_fin.is_finite() || (p_fin - p_deb) <= precision::p_confusion() {
                domain.next();
                continue;
            }
            func.set_arc(arc.clone());

            let mut vtx_list: Vec<(f64, f64, HVertexHandle)> = Vec::new();
            let _ = domain.initialize_arc(&arc);
            domain.init_vertex_iterator();
            while domain.more_vertex() {
                let vtx = domain.vertex().map_err(|_| Error::DomainError("Search::Vertex"))?.clone();
                let p = vtx.parameter(&arc).map_err(|_| Error::DomainError("Search::Parameter"))?;
                let tol = vtx.resolution();
                vtx_list.push((p, tol, vtx));
                domain.next_vertex();
            }

            let eps_x = 1.0e-9 * (p_fin - p_deb).max(1.0);
            let nb_samp = func.nb_samples().max(10) * 2;
            let (roots, segs) = find_all_roots_on_arc(
                func,
                p_deb,
                p_fin,
                nb_samp,
                eps_x,
                tol_tangency,
                tol_boundary,
            );

            let full_arc = segs.len() == 1
                && (segs[0].0 - p_deb).abs() <= eps_x * 10.0
                && (segs[0].2 - p_fin).abs() <= eps_x * 10.0;
            if !full_arc {
                self.all = false;
            }

            for (us, ss, ue, se) in segs {
                let mut seg = SegmentOfSearch::new(arc.clone());
                let ps = func.valpoint(ss as usize);
                let pe = func.valpoint(se as usize);
                let pp_s = match vtx_list.iter().find(|(vp, vt, _)| (vp - us).abs() <= vt.max(eps_x * 10.0)) {
                    Some((vp, vt, v)) => PathPointOfSearch::on_vertex(ps, *vt, v.clone(), arc.clone(), *vp),
                    None => PathPointOfSearch::new_point(ps, tol_boundary, arc.clone(), us),
                };
                let pp_e = match vtx_list.iter().find(|(vp, vt, _)| (vp - ue).abs() <= vt.max(eps_x * 10.0)) {
                    Some((vp, vt, v)) => PathPointOfSearch::on_vertex(pe, *vt, v.clone(), arc.clone(), *vp),
                    None => PathPointOfSearch::new_point(pe, tol_boundary, arc.clone(), ue),
                };
                seg.set_limit_point(pp_s, true);
                seg.set_limit_point(pp_e, false);
                self.sseg.push(seg);
            }

            for (ur, sr) in roots {
                let pr = func.valpoint(sr as usize);
                let pp = match vtx_list.iter().find(|(vp, vt, _)| (vp - ur).abs() <= vt.max(eps_x * 10.0)) {
                    Some((vp, vt, v)) => PathPointOfSearch::on_vertex(pr, *vt, v.clone(), arc.clone(), *vp),
                    None => PathPointOfSearch::new_point(pr, tol_boundary, arc.clone(), ur),
                };
                self.spnt.push(pp);
            }

            for (vp, vt, vtx) in &vtx_list {
                let mut fv = 0.0;
                if func.value(*vp, &mut fv) && fv.abs() <= tol_tangency {
                    let already = self.spnt.iter().any(|p| {
                        !p.is_new()
                            && std::sync::Arc::ptr_eq(p.arc(), &arc)
                            && (p.parameter() - vp).abs() <= vt.max(eps_x * 10.0)
                    }) || self.sseg.iter().any(|s| {
                        std::sync::Arc::ptr_eq(s.curve(), &arc)
                            && s.first_point().is_ok_and(|fp| (fp.parameter() - vp).abs() <= vt.max(eps_x * 10.0))
                    });
                    if !already {
                        self.spnt.push(PathPointOfSearch::on_vertex(
                            func.last_computed_point(),
                            *vt,
                            vtx.clone(),
                            arc.clone(),
                            *vp,
                        ));
                    }
                }
            }

            domain.next();
        }
        self.done = true;
        Ok(())
    }
}

/// `Contap_TheSearchInside`.
#[derive(Clone, Debug, Default)]
pub struct SearchInside {
    done: bool,
    list: Vec<InteriorPoint>,
}

impl SearchInside {
    pub fn new() -> Self { Self::default() }
    #[inline] pub fn is_done(&self) -> bool { self.done }
    #[inline] pub fn nb_points(&self) -> usize { self.list.len() }
    #[inline] pub fn value(&self, index_1based: usize) -> &InteriorPoint { &self.list[index_1based - 1] }

    pub fn perform<'a>(
        &mut self,
        func: &mut SurfFunction<'a>,
        ps: &'a Surface,
        t: &mut TopolTool,
        epsilon: f64,
    ) -> Result<()> {
        self.done = false;
        self.list.clear();

        let umin = ps.first_u_parameter();
        let vmin = ps.first_v_parameter();
        let umax = ps.last_u_parameter();
        let vmax = ps.last_v_parameter();
        let mut binf = Vector::new(1, 2);
        let mut bsup = Vector::new(1, 2);
        let mut uvap = Vector::new(1, 2);
        let mut toler = Vector::new(1, 2);
        binf[1] = umin;
        binf[2] = vmin;
        bsup[1] = umax;
        bsup[2] = vmax;

        let nbsample_u = t.nb_samples_u().unwrap_or(10).max(2);
        let nbsample_v = t.nb_samples_v().unwrap_or(10).max(2);
        let nbsample = t.nb_samples().unwrap_or(0);
        let du = (bsup[1] - binf[1]) / (nbsample_u as f64 * 0.5);
        let dv = (bsup[2] - binf[2]) / (nbsample_v as f64 * 0.5);
        let toler1 = ps.u_resolution(precision::confusion())?;
        let toler2 = ps.v_resolution(precision::confusion())?;
        toler[1] = toler1;
        toler[2] = toler2;
        let maxtol = toler1.max(toler2) * 1000.0;
        let maxtol = maxtol.min(du * 0.001).min(dv * 0.001);

        func.set_surface(ps);
        let tol_func = func.tolerance();
        let mut rsnld = FunctionSetRoot::new(func, 30);
        let mut f_val = Vector::new(1, 1);

        let total_pts = nbsample + 12;
        let a_du = (umax - umin) * 0.01;
        let a_dv = (vmax - vmin) * 0.01;

        for i in 1..=total_pts {
            let p2d = if i <= nbsample {
                t.sample_point(i).map_err(|_| Error::DomainError("SearchInside::SamplePoint"))?.0
            } else {
                match i - nbsample {
                    1 => Pnt2d::new(umin + a_du, vmin + a_dv),
                    2 => Pnt2d::new(umin + a_du, vmax - a_dv),
                    3 => Pnt2d::new(umax - a_du, vmin + a_dv),
                    4 => Pnt2d::new(umax - a_du, vmax - a_dv),
                    5 => Pnt2d::new(umin + a_du, 0.5 * (vmin + vmax)),
                    6 => Pnt2d::new(umax - a_du, 0.5 * (vmin + vmax)),
                    7 => Pnt2d::new(0.5 * (umin + umax), vmin + a_dv),
                    8 => Pnt2d::new(0.5 * (umin + umax), vmax - a_dv),
                    9 => Pnt2d::new(umin + 0.25 * (umax - umin), vmin + 0.25 * (vmax - vmin)),
                    10 => Pnt2d::new(umin + 0.75 * (umax - umin), vmin + 0.25 * (vmax - vmin)),
                    11 => Pnt2d::new(umin + 0.25 * (umax - umin), vmin + 0.75 * (vmax - vmin)),
                    _ => Pnt2d::new(umin + 0.75 * (umax - umin), vmin + 0.75 * (vmax - vmin)),
                }
            };
            uvap[1] = p2d.x();
            uvap[2] = p2d.y();
            rsnld.set_tolerance(&toler);
            rsnld.perform_bounded(func, &uvap, &binf, &bsup, false);
            if rsnld.is_done() {
                let Ok(sol_ref) = rsnld.root() else { continue };
                let sol = sol_ref.clone();
                let (u, v) = (sol[1], sol[2]);
                if func.value(&sol, &mut f_val) && f_val[1].abs() <= tol_func {
                    if !func.is_tangent().unwrap_or(true) {
                        let st = t.classify(&Pnt2d::new(u, v), epsilon, true);
                        if st == State::In {
                            let psol = func.point();
                            let d3 = func.direction_3d()?;
                            let d2 = func.direction_2d()?;
                            let ip = InteriorPoint::new(psol, u, v, d3, Vec2d::new(d2.x(), d2.y()));
                            let mut dup = false;
                            for existing in &self.list {
                                let (eu, ev) = existing.parameters();
                                if (eu - u).abs() <= maxtol && (ev - v).abs() <= maxtol {
                                    dup = true;
                                    break;
                                }
                            }
                            if !dup {
                                self.list.push(ip);
                            }
                        }
                    }
                }
            }
        }
        self.done = true;
        Ok(())
    }
}
