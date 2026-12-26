// Port of OCCT 8.0.2 TKShHealing/ShapeConstruct/ShapeConstruct_ProjectCurveOnSurface.{hxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! `ShapeConstruct_ProjectCurveOnSurface`: the curve in a surface's parameter plane of a curve that lies on it.
//!
//! The curve is sampled (by its knots, where it has them), the samples are placed on the surface one from the
//! next, straightened out over seams and singular points, and interpolated at the curve's own parameters. A curve
//! that is a straight line in the plane, or runs along the surface's border, is recognised first.

use std::sync::Arc;

use occt_approx::interpolate::Geom2dApiInterpolate;
use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{BSplineCurve, Curve, GeomAdaptorCurve, GeomCurve, GeomSurface, HCurve, HSurface, Surface, TrimmedCurve};
use occt_gp::{elclib, precision, Ax2d, Dir2d, Lin2d, Pnt, Pnt2d, Vec2d};
use occt_int2d::{Domain, IntConicConic};
use occt_projapprox::geom_proj_lib;
use occt_projapprox::projected_curve::ProjectedCurve;
use occt_shapeanalysis::shape_analysis::{adjust_to_period, ShapeAnalysisCurve, ShapeAnalysisSurface};
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status};

/// `THE_NCONTROL`: the least number of samples.
const NCONTROL: usize = 23;
/// `gp::Resolution()`.
const RESOLUTION: f64 = f64::MIN_POSITIVE;

/// `ShapeConstruct_ProjectCurveOnSurface`.
#[derive(Clone)]
pub struct ProjectCurveOnSurface {
    sas: Option<ShapeAnalysisSurface>,
    preci: f64,
    status: i32,
    /// `myAdjustOverDegen`
    adjust_over_degen: i32,
    /// `myCache`: the ends of the curve before on this surface, so the next curve starts where that one ended.
    cache: Vec<(Pnt, Pnt2d)>,
}

impl Default for ProjectCurveOnSurface {
    fn default() -> Self {
        Self { sas: None, preci: precision::confusion(), status: encode_status(Status::Ok), adjust_over_degen: 1, cache: Vec::new() }
    }
}

/// The samples of a curve: in space, their parameters, in the plane.
struct Samples {
    p3: Vec<Pnt>,
    t: Vec<f64>,
    p2: Vec<Pnt2d>,
}

/// What `isAnIsoparametric` finds.
struct Iso {
    /// the whole curve runs along a border of the surface
    along: bool,
    /// ... with the border's own parameters
    same_param: bool,
    type_u: bool,
    first: Option<Pnt2d>,
    last: Option<Pnt2d>,
    curve: Option<HCurve>,
    t1: f64,
    t2: f64,
    params: Vec<f64>,
}

/// `gp_Pnt2d::Coord(i)` / `SetCoord(i, v)` with 1 for U, 2 for V.
fn at(p: &Pnt2d, i: usize) -> f64 {
    if i == 1 { p.x() } else { p.y() }
}
fn put(p: &mut Pnt2d, i: usize, v: f64) {
    if i == 1 { p.set_x(v) } else { p.set_y(v) }
}

/// `SurfaceProjectorWithCache`: the corners a clamped B-spline surface passes through, with their parameters.
fn corners(surf: &HSurface) -> Vec<(Pnt, Pnt2d)> {
    let Surface::BSpline(b) = &**surf else { return Vec::new() };
    let (ku, kv, mu, mv) = (b.u_knots(), b.v_knots(), b.u_multiplicities(), b.v_multiplicities());
    let (nu, nv, du, dv) = (b.nb_u_poles(), b.nb_v_poles(), b.u_degree(), b.v_degree());
    let mut out = Vec::new();
    for (v_end, iv) in [(false, 0), (true, nv - 1)] {
        for (u_end, iu) in [(false, 0), (true, nu - 1)] {
            let (ju, jv) = (if u_end { ku.len() - 1 } else { 0 }, if v_end { kv.len() - 1 } else { 0 });
            if mu[ju] > du && mv[jv] > dv {
                if let Ok(p) = b.pole(iu + 1, iv + 1) {
                    out.push((p, Pnt2d::new(ku[ju], kv[jv])));
                }
            }
        }
    }
    out
}

/// The surface analysis with the corner table in front of it.
struct Projector<'a> {
    sas: &'a mut ShapeAnalysisSurface,
    corners: Vec<(Pnt, Pnt2d)>,
}

impl Projector<'_> {
    fn corner(&self, p: &Pnt, tol2: f64) -> Option<Pnt2d> {
        self.corners.iter().find(|(c, _)| c.square_distance(p) < tol2).map(|c| c.1)
    }
    fn value_of_uv(&mut self, p: &Pnt, tol: f64, tol2: f64) -> Pnt2d {
        match self.corner(p, tol2) {
            Some(uv) => self.sas.next_value_of_uv(uv, *p, tol, tol),
            None => self.sas.value_of_uv(*p, tol),
        }
    }
    fn next_value_of_uv(&mut self, hint: Pnt2d, p: &Pnt, tol: f64, tol2: f64, step: f64) -> Pnt2d {
        match self.corner(p, tol2) {
            Some(uv) => self.sas.next_value_of_uv(uv, *p, tol, tol),
            None => self.sas.next_value_of_uv(hint, *p, tol, step),
        }
    }
}

/// `extractBSplineCurve`
fn bspline_of(c: &HCurve) -> Option<&BSplineCurve> {
    match &**c {
        Curve::BSpline(b) => Some(b),
        Curve::Trimmed(t) => bspline_of(t.basis_curve()),
        _ => None,
    }
}

/// `adjustSecondToFirstPoint`
fn adjust_second_to_first(first: &Pnt2d, second: &mut Pnt2d, surf: &HSurface) {
    if let (true, Ok(p)) = (surf.is_u_periodic(), surf.u_period()) {
        second.set_x(elclib::in_period(second.x(), first.x() - p / 2.0, first.x() + p / 2.0));
    }
    if let (true, Ok(p)) = (surf.is_v_periodic(), surf.v_period()) {
        second.set_y(elclib::in_period(second.y(), first.y() - p / 2.0, first.y() + p / 2.0));
    }
}

/// `fixPeriodicityTroubles`: brings the first two and last two points of a curve onto one turn. True when they
/// jumped.
fn fix_periodicity_troubles(p: &mut [Pnt2d; 4], idx: usize, period: f64, saved: Option<(usize, f64)>) -> bool {
    let pconf = precision::p_confusion();
    let (mut lo, mut hi) = (0.0, period);
    let (saved_point, saved_param) = saved.unwrap_or((0, 0.5 * period));
    if saved.is_some() {
        while lo > saved_param {
            lo -= period;
            hi -= period;
        }
        while hi < saved_param {
            lo += period;
            hi += period;
        }
    }
    let on_iso = hi - saved_param < pconf || saved_param - lo < pconf;
    for q in p.iter_mut() {
        let mut v = at(q, idx);
        v += adjust_to_period(v, lo, hi);
        if on_iso {
            if hi - v < pconf || v - lo < pconf {
                v = saved_param;
            }
        } else {
            if hi - v < pconf {
                v = hi;
            }
            if v - lo < pconf {
                v = lo;
            }
        }
        put(q, idx, v);
    }
    let (mut jump, mut before, mut sum) = (false, 0.0, 1.0);
    for i in 0..3 {
        let d = at(&p[i + 1], idx) - at(&p[i], idx);
        if d < -pconf {
            sum *= -1.0;
        }
        if d * before < -pconf {
            jump = true;
        }
        before = d;
    }
    if !jump {
        return false;
    }
    let s = if sum > 0.0 { 1.0 } else { -1.0 };
    for i in (1..=saved_point).rev() {
        if s * at(&p[i], idx) > s * at(&p[i - 1], idx) {
            let v = at(&p[i - 1], idx) + s * period;
            put(&mut p[i - 1], idx, v);
        }
    }
    for i in saved_point..3 {
        if s * at(&p[i], idx) < s * at(&p[i + 1], idx) {
            let v = at(&p[i + 1], idx) - s * period;
            put(&mut p[i + 1], idx, v);
        }
    }
    true
}

/// `isBSplineCurveInvalid`: the curve runs over 1500 times faster in one knot span than in another.
fn is_unevenly_parameterized(c: &HCurve, first: f64, last: f64) -> bool {
    let Some(b) = bspline_of(c) else { return false };
    let Ok(gac) = GeomAdaptorCurve::new(c) else { return false };
    let knots = b.knots();
    let mut idx = knots.iter().position(|k| *k > first).unwrap_or(knots.len());
    let (mut from, mut slowest) = (first, f64::INFINITY);
    let mut speeds: Vec<f64> = Vec::new();
    while idx < knots.len() && from < last {
        let to = last.min(knots[idx]);
        let mut n = NCONTROL;
        if idx > 0 {
            let ratio = (to - from) / (knots[idx] - knots[idx - 1]);
            if ratio < 1e-2 {
                n = ((ratio / 1e-2 * n as f64) as usize).max(2);
            }
        }
        let step = (to - from) / (n - 1) as f64;
        let Ok(mut p) = gac.d0(from) else { return false };
        let mut length = 0.0;
        for i in 1..n {
            let Ok(q) = gac.d0(from + step * i as f64) else { return false };
            let d = q.distance(&p);
            length += d;
            p = q;
            slowest = slowest.min(d / step);
        }
        let speed: f64 = length / (to - from);
        if speed.abs() > RESOLUTION {
            speeds.push(speed);
        }
        from = to;
        idx += 1;
    }
    let (max, min) = (speeds.iter().copied().fold(0.0, f64::max), speeds.iter().copied().fold(f64::INFINITY, f64::min));
    !speeds.is_empty() && max / min > 1500.0 && slowest > precision::confusion()
}

impl ProjectCurveOnSurface {
    pub fn new() -> Self {
        Self::default()
    }

    /// `Init(Geom_Surface, preci)`: nothing is kept from the surface before.
    pub fn init_surface(&mut self, surf: HSurface, preci: f64) {
        self.sas = Some(ShapeAnalysisSurface::new(surf));
        self.cache.clear();
        self.preci = preci;
        self.status = encode_status(Status::Ok);
    }

    /// `Init(ShapeAnalysis_Surface, preci)`: on the surface of the curve before, that curve's ends are kept, and
    /// this one starts from them. The edges of one wire then follow each other over a seam.
    pub fn init_analysis(&mut self, sas: &ShapeAnalysisSurface, preci: f64) {
        if !self.sas.as_ref().is_some_and(|s| Arc::ptr_eq(s.surface(), sas.surface())) {
            self.sas = Some(sas.clone());
            self.cache.clear();
        }
        self.preci = preci;
        self.status = encode_status(Status::Ok);
    }

    /// Forgets the curve before.
    pub fn forget(&mut self) {
        self.sas = None;
        self.cache.clear();
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.preci = preci;
    }

    /// `AdjustOverDegenMode()`
    pub fn set_adjust_over_degen_mode(&mut self, mode: i32) {
        self.adjust_over_degen = mode;
    }

    pub fn status(&self, st: Status) -> bool {
        decode_status(self.status, st)
    }

    /// `ShapeConstruct_ProjectCurveOnSurface::Perform`. The tolerances are those of the vertices at the ends; below
    /// zero, Precision::Confusion().
    pub fn perform(&mut self, c3d: &HCurve, first: f64, last: f64, tol_first: f64, tol_last: f64) -> Option<HCurve2d> {
        self.perform_impl(c3d, first, last, tol_first, tol_last, false)
    }

    /// Like [`perform`](Self::perform), but adaptively refines the 2D B-spline pcurve when the
    /// initial uniform-sample interpolation deviates from `c3d` on the surface by more than
    /// `self.preci` (e.g. near sphere poles, cone apices, or sharp UV bends).
    pub fn perform_refined(
        &mut self,
        c3d: &HCurve,
        first: f64,
        last: f64,
        tol_first: f64,
        tol_last: f64,
    ) -> Option<HCurve2d> {
        self.perform_impl(c3d, first, last, tol_first, tol_last, true)
    }

    fn perform_impl(
        &mut self,
        c3d: &HCurve,
        first: f64,
        last: f64,
        tol_first: f64,
        tol_last: f64,
        adaptive_refine: bool,
    ) -> Option<HCurve2d> {
        self.status = encode_status(Status::Ok);
        let Some(mut sas) = self.sas.take() else {
            self.status |= encode_status(Status::Fail1);
            return None;
        };
        let bounded = matches!(&**c3d, Curve::BSpline(_) | Curve::Bezier(_) | Curve::Trimmed(_));
        let trimmed = if bounded {
            Some(c3d.clone())
        } else {
            TrimmedCurve::new(c3d.clone(), first, last, true, true).ok().map(|t| Arc::new(Curve::Trimmed(t)))
        };
        let c2d = trimmed.and_then(|c| self.project_analytic(&c, sas.surface()));
        if c2d.is_some() {
            self.sas = Some(sas);
            self.status |= encode_status(Status::Done1);
            return c2d;
        }
        if is_unevenly_parameterized(c3d, first, last) {
            self.sas = Some(sas);
            let c2d = self.perform_by_proj_lib(c3d, first, last);
            if c2d.is_some() {
                return c2d;
            }
            sas = self.sas.take()?;
        }
        let c2d = self.by_samples(&mut sas, c3d, first, last, tol_first, tol_last, adaptive_refine);
        self.sas = Some(sas);
        self.status |= encode_status(if c2d.is_some() { Status::Done2 } else { Status::Fail1 });
        c2d
    }

    fn by_samples(
        &mut self,
        sas: &mut ShapeAnalysisSurface,
        c3d: &HCurve,
        first: f64,
        last: f64,
        tol_first: f64,
        tol_last: f64,
        adaptive_refine: bool,
    ) -> Option<HCurve2d> {
        // generateCurvePoints
        let mut n = NCONTROL;
        if let Some(b) = bspline_of(c3d) {
            let used = b.knots().windows(2).filter(|k| k[1] > first && k[0] < last).count();
            while n < used * (b.degree() as usize + 1) {
                n += NCONTROL - 1;
            }
        }
        let step = (last - first) / (n - 1) as f64;
        let t: Vec<f64> =
            (0..n).map(|i| if i == 0 { first } else if i == n - 1 { last } else { first + i as f64 * step }).collect();
        let p3 = t.iter().map(|t| c3d.d0(*t)).collect::<occt_geom::Result<Vec<Pnt>>>().ok()?;
        let mut s = Samples { p3, t, p2: vec![Pnt2d::new(0.0, 0.0); n] };
        if let Some(straight) = self.approx_pcurve(sas, c3d, tol_first, tol_last, &mut s) {
            return Some(straight);
        }
        let initial = interpolate(&s, self.preci)?;
        if adaptive_refine {
            Some(self.refine_pcurve(sas, c3d, &mut s, initial))
        } else {
            Some(initial)
        }
    }

    /// Adaptively refines `s` and re-interpolates the 2D pcurve whenever the initial
    /// uniform-sample interpolation deviates from `c3d` on the surface by more than
    /// `self.preci` (e.g. circles or intersection curves passing close to a sphere pole
    /// or cone apex where `U(t)` turns sharply over a tiny parameter interval).
    /// Smooth curves whose initial 23-point spline already meets `self.preci` are returned
    /// untouched for exact bit-identity.
    fn refine_pcurve(
        &mut self,
        sas: &mut ShapeAnalysisSurface,
        c3d: &HCurve,
        s: &mut Samples,
        initial: HCurve2d,
    ) -> HCurve2d {
        let surf = sas.surface().clone();
        // Self-intersecting (spindle/horn) tori have two (u, v) sheets sharing the same 3D points;
        // analytic `torus_parameters` only returns one branch, so re-projecting inserted samples
        // would jump sheets. Keep the initial pcurve from `approx_pcurve` intact.
        if let Surface::Torus(tor) = &*surf {
            if tor.major_radius() <= tor.minor_radius() + precision::confusion() {
                return initial;
            }
        }
        let tol_target = self.preci.max(1.0e-7);
        let total_dt = (s.t.last().copied().unwrap_or(0.0) - s.t.first().copied().unwrap_or(0.0)).abs();
        if total_dt <= precision::p_confusion() {
            return initial;
        }

        let eval_span_err = |c2d: &HCurve2d, t0: f64, t1: f64, fracs: &[f64]| -> f64 {
            let mut m = 0.0_f64;
            for &f in fracs {
                let tm = t0 + (t1 - t0) * f;
                if let (Ok(uv), Ok(p3)) = (c2d.d0(tm), c3d.d0(tm)) {
                    if let Ok(ps) = surf.d0(uv.x(), uv.y()) {
                        m = m.max(ps.distance(&p3));
                    }
                }
            }
            m
        };

        let mut best_c2d = initial;
        let mut best_err = 0.0_f64;
        for i in 0..s.t.len().saturating_sub(1) {
            best_err = best_err.max(eval_span_err(&best_c2d, s.t[i], s.t[i + 1], &[0.25, 0.5, 0.75]));
        }
        if best_err <= tol_target {
            return best_c2d;
        }

        let is_analytic = matches!(
            &*surf,
            Surface::Sphere(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Torus(_)
        );
        let (uf, ul, vf, vl) = surf.bounds();
        let u_period = if surf.is_u_periodic() {
            surf.u_period().unwrap_or(ul - uf)
        } else if sas.is_u_closed(self.preci) {
            ul - uf
        } else {
            0.0
        };
        let v_period = if surf.is_v_periodic() {
            surf.v_period().unwrap_or(vl - vf)
        } else if sas.is_v_closed(self.preci) {
            vl - vf
        } else {
            0.0
        };

        let mut cur_c2d = best_c2d.clone();
        const MAX_ROUNDS: usize = 16;
        const MAX_SAMPLES: usize = 513;

        for round in 0..MAX_ROUNDS {
            if s.t.len() >= MAX_SAMPLES {
                break;
            }
            let fracs: &[f64] = if round == 0 { &[0.25, 0.5, 0.75] } else { &[0.5] };
            let mut new_t = Vec::with_capacity(s.t.len() * 2);
            let mut new_p3 = Vec::with_capacity(s.p3.len() * 2);
            let mut new_p2 = Vec::with_capacity(s.p2.len() * 2);
            let mut inserted = 0usize;

            for i in 0..s.t.len() - 1 {
                new_t.push(s.t[i]);
                new_p3.push(s.p3[i]);
                new_p2.push(s.p2[i]);

                let dt = (s.t[i + 1] - s.t[i]).abs();
                if dt <= 1.0e-11 * total_dt || s.t.len() + inserted >= MAX_SAMPLES {
                    continue;
                }
                let span_err = eval_span_err(&cur_c2d, s.t[i], s.t[i + 1], fracs);
                let du_big = u_period > 0.0 && (s.p2[i + 1].x() - s.p2[i].x()).abs() > 0.35;
                if span_err <= tol_target && !(round < 4 && du_big) {
                    continue;
                }

                let tm = 0.5 * (s.t[i] + s.t[i + 1]);
                let Ok(p3m) = c3d.d0(tm) else { continue };
                let hint = Pnt2d::new(
                    0.5 * (s.p2[i].x() + s.p2[i + 1].x()),
                    0.5 * (s.p2[i].y() + s.p2[i + 1].y()),
                );
                let uv = if is_analytic {
                    sas.value_of_uv(p3m, self.preci)
                } else {
                    sas.next_value_of_uv(hint, p3m, self.preci, precision::confusion())
                };
                let surf_dist = surf
                    .d0(uv.x(), uv.y())
                    .map(|q| q.distance(&p3m))
                    .unwrap_or(f64::INFINITY);
                if span_err <= 2.0 * surf_dist + 0.5 * tol_target && !(round < 4 && du_big) {
                    continue;
                }
                new_t.push(tm);
                new_p3.push(p3m);
                new_p2.push(uv);
                inserted += 1;
            }
            new_t.push(*s.t.last().unwrap());
            new_p3.push(*s.p3.last().unwrap());
            new_p2.push(*s.p2.last().unwrap());

            if inserted == 0 {
                break;
            }

            // Re-unwrap periodic coordinates continuously from s.p2[0] so inserted points
            // near a pole follow the true continuous branch.
            let m = new_p2.len();
            for k in 1..m {
                let is_deg_end = (k == m - 1) && sas.is_degenerated_pnt(new_p3[k], precision::confusion());
                let (prev_u, prev_v) = (new_p2[k - 1].x(), new_p2[k - 1].y());
                let (cur_u, cur_v) = (new_p2[k].x(), new_p2[k].y());
                if u_period > 0.0 {
                    let nu = if is_deg_end {
                        prev_u
                    } else {
                        elclib::in_period(cur_u, prev_u - 0.5 * u_period, prev_u + 0.5 * u_period)
                    };
                    new_p2[k].set_x(nu);
                }
                if v_period > 0.0 {
                    let nv = if is_deg_end {
                        prev_v
                    } else {
                        elclib::in_period(cur_v, prev_v - 0.5 * v_period, prev_v + 0.5 * v_period)
                    };
                    new_p2[k].set_y(nv);
                }
            }

            s.t = new_t;
            s.p3 = new_p3;
            s.p2 = new_p2;

            let Some(cand) = interpolate(s, self.preci) else {
                break;
            };
            let mut cand_err = 0.0_f64;
            for i in 0..s.t.len().saturating_sub(1) {
                cand_err = cand_err.max(eval_span_err(&cand, s.t[i], s.t[i + 1], &[0.5]));
            }
            cur_c2d = cand.clone();
            if cand_err < best_err {
                best_err = cand_err;
                best_c2d = cand;
            }
            if best_err <= tol_target {
                break;
            }
        }

        // Refresh end-point cache if refinement changed the final unwrapped UV turn.
        self.fill_cache(s, false);
        best_c2d
    }

    /// `getLine`: the curve is a straight line in the plane, run through evenly. Also tells whether the ends must
    /// be placed again, and whether the first came from the curve before.
    fn line(&self, sas: &mut ShapeAnalysisSurface, s: &mut Samples) -> (Option<HCurve2d>, bool, bool) {
        let n = s.p3.len();
        let surf = sas.surface().clone();
        let ends = [0, 1, n - 2, n - 1];
        let mut uv = [Pnt2d::new(0.0, 0.0); 4];
        let (mut tol, mut tol2) = (self.preci, self.preci * self.preci);
        if tol2 > 1.0 {
            tol = precision::confusion();
            tol2 = tol * tol;
        }
        tol2 = tol2.max(precision::square_confusion());
        let old_tol2 = tol2;
        let (mut saved, mut from_cache, mut recompute) = (None::<(usize, Pnt2d)>, false, false);
        let mut proj = Projector { corners: corners(&surf), sas };
        let place = |i: usize, tol2: &mut f64, proj: &mut Projector, saved: &mut Option<(usize, Pnt2d)>| {
            let p = &s.p3[ends[i]];
            let hit = self.cache.iter().find(|c| c.0.square_distance(p) < *tol2);
            let q = match hit {
                Some((_, near)) => {
                    let q = proj.next_value_of_uv(*near, p, tol, *tol2, tol);
                    *saved = Some((i, *near));
                    q
                }
                None => proj.value_of_uv(p, tol, *tol2),
            };
            *tol2 = tol2.max(proj.sas.gap() * proj.sas.gap());
            (q, hit.is_some())
        };
        for i in [0, 3] {
            let hit;
            (uv[i], hit) = place(i, &mut tol2, &mut proj, &mut saved);
            from_cache |= i == 0 && hit;
        }
        let (u_per, v_per) = (surf.is_u_periodic(), surf.is_v_periodic());
        if u_per || v_per {
            for i in [1, 2] {
                uv[i] = place(i, &mut tol2, &mut proj, &mut saved).0;
            }
            if let (true, Ok(p)) = (u_per, surf.u_period()) {
                recompute = fix_periodicity_troubles(&mut uv, 1, p, saved.map(|s| (s.0, s.1.x())));
            }
            if let (true, Ok(p)) = (v_per, surf.v_period()) {
                recompute = fix_periodicity_troubles(&mut uv, 2, p, saved.map(|s| (s.0, s.1.y())));
            }
        }
        if recompute && matches!(&*surf, Surface::Sphere(_)) {
            return (None, recompute, from_cache);
        }
        s.p2[0] = uv[0];
        s.p2[n - 1] = uv[3];
        let no = (None, recompute, from_cache);
        let mut tol2 = old_tol2;
        let (t0, dt) = (s.t[0], s.t[n - 1] - s.t[0]);
        if dt.abs() < precision::p_confusion() {
            return no;
        }
        let (du, dv) = (uv[3].x() - uv[0].x(), uv[3].y() - uv[0].y());
        let on_line = |i: usize| (uv[0].x() + du / dt * (s.t[i] - t0), uv[0].y() + dv / dt * (s.t[i] - t0));
        let mut by_normal = surf.is_cnu(1).unwrap_or(false) && surf.is_cnv(1).unwrap_or(false);
        if by_normal {
            for i in 0..n {
                let (u, v) = on_line(i);
                let Ok(d) = surf.d1(u, v) else { return no };
                let normal = d.d1u.crossed(&d.d1v);
                if normal.square_magnitude() < precision::square_confusion() {
                    by_normal = false;
                    break;
                }
                // the sample's distance from the normal there
                let off = occt_gp::Vec3::from_points(&d.p, &s.p3[i]);
                if off.crossed(&normal).magnitude() / normal.magnitude() > tol {
                    return no;
                }
            }
        }
        if !by_normal {
            let Ok(p) = surf.d0(uv[0].x(), uv[0].y()) else { return no };
            let d0 = p.square_distance(&s.p3[0]);
            tol2 = tol2.max(tol2 * 2.0 * d0);
            for i in 1..n - 1 {
                let (u, v) = on_line(i);
                let Ok(p) = surf.d0(u, v) else { return no };
                if (d0 - p.square_distance(&s.p3[i])).abs() > tol2 {
                    return no;
                }
            }
        }
        let length = (du * du + dv * dv).sqrt();
        let c = if (length - dt).abs() <= precision::p_confusion() {
            let (x, y) = (du / length, dv / length);
            Dir2d::new(x, y)
                .ok()
                .map(|d| Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(uv[0].x() - t0 * x, uv[0].y() - t0 * y), d)))
        } else {
            BSplineCurve2d::new(vec![uv[0], uv[3]], vec![t0, s.t[n - 1]], vec![2, 2], 1, false).ok().map(Curve2d::BSpline)
        };
        (c.map(Arc::new), recompute, from_cache)
    }

    fn fill_cache(&mut self, s: &Samples, backwards: bool) {
        let n = s.p3.len();
        let (a, b) = ((s.p3[0], s.p2[0]), (s.p3[n - 1], s.p2[n - 1]));
        self.cache = if backwards { vec![a, b] } else { vec![b, a] };
    }

    /// `approxPCurve`: places the samples in the plane. Some where the curve is a straight line there.
    fn approx_pcurve(
        &mut self,
        sas: &mut ShapeAnalysisSurface,
        c3d: &HCurve,
        tol_first: f64,
        tol_last: f64,
        s: &mut Samples,
    ) -> Option<HCurve2d> {
        let (n, preci) = (s.p3.len(), self.preci);
        // the curve before met this one's end, not its start: go through it from there
        let backwards = self.cache.first().is_some_and(|c| {
            c.0.distance(&s.p3[0]) > c.0.distance(&s.p3[n - 1]) && c.0.distance(&s.p3[n - 1]) < precision::confusion()
        });
        let (line, recompute, line_from_cache) = self.line(sas, s);
        if line.is_some() {
            self.fill_cache(s, backwards);
            return line;
        }
        let surf = sas.surface().clone();
        let analytic = !matches!(&*surf, Surface::Bezier(_) | Surface::BSpline(_));
        let is_bspline = matches!(&*surf, Surface::BSpline(_));
        let is_sphere = matches!(&*surf, Surface::Sphere(_));
        let (uf, ul, vf, vl) = surf.bounds();
        let mut iso = self.isoparametric(sas, s);
        let (mut iso_value, mut par1, mut par2) = (0.0, 0.0, 0.0);
        if iso.along {
            let (along, across) = if iso.type_u { (2, 1) } else { (1, 2) };
            let (mut a, mut b) = (iso.first?, iso.last?);
            iso_value = at(&a, across);
            (par1, par2) = (at(&a, along), at(&b, along));
            let (closed, lo, hi) =
                if iso.type_u { (sas.is_v_closed(preci), vf, vl) } else { (sas.is_u_closed(preci), uf, ul) };
            if !iso.same_param && !analytic {
                let nearer = |t: f64| if (t - lo).abs() < (t - hi).abs() { lo } else { hi };
                let (t_in, t_out) = (iso.params[1], iso.params[n - 2]);
                if closed && (par1 == lo || par1 == hi) {
                    par1 = nearer(t_in);
                    put(&mut a, along, par1);
                }
                if closed && (par2 == lo || par2 == hi) {
                    par2 = nearer(t_out);
                    put(&mut b, along, par2);
                }
                if !closed && (t_in - par1).abs() > (t_in - par2).abs() && (t_out - par2).abs() > (t_out - par1).abs() {
                    std::mem::swap(&mut a, &mut b);
                    iso_value = at(&a, across);
                    (par1, par2) = (at(&a, along), at(&b, along));
                }
            }
            (iso.first, iso.last) = (Some(a), Some(b));
        }

        let (up, vp) = (ul - uf, vl - vf);
        let mut gap = preci;
        let (mut from_cache, mut saved) = (false, Pnt2d::new(0.0, 0.0));
        let (mut resolve_u, mut resolve_v) = (false, false);
        let mut p2d = Pnt2d::new(0.0, 0.0);
        let mut prev: Option<(Pnt, Pnt2d)> = None;
        for ii in 0..n {
            let i = if backwards { n - 1 - ii } else { ii };
            let p3d = s.p3[i];
            let (is_first, is_last) = (i == 0, i == n - 1);
            if iso.along && (iso.same_param || !analytic) {
                let t = if iso.same_param {
                    if par2 > par1 { s.t[i] } else { iso.t1 + iso.t2 - s.t[i] }
                } else if is_first {
                    par1
                } else if is_last {
                    par2
                } else {
                    iso.params[i]
                };
                p2d = if iso.type_u { Pnt2d::new(iso_value, t) } else { Pnt2d::new(t, iso_value) };
            } else if let (true, Some(q)) = (is_first, iso.first) {
                p2d = q;
            } else if let (true, Some(q)) = (is_last, iso.last) {
                p2d = q;
            } else if !iso.along && (is_first || is_last) {
                if !recompute {
                    p2d = s.p2[i];
                    gap = sas.gap();
                    if is_first {
                        from_cache = line_from_cache;
                        saved = p2d;
                    }
                    continue;
                }
                match self.cache.iter().find(|c| c.0.square_distance(&p3d) < preci * preci) {
                    Some((_, near)) => {
                        p2d = sas.next_value_of_uv(*near, p3d, preci, precision::confusion() + gap);
                        if is_first {
                            from_cache = true;
                            saved = *near;
                        }
                    }
                    None => p2d = sas.value_of_uv(p3d, preci),
                }
                gap = sas.gap();
            } else {
                p2d = sas.next_value_of_uv(p2d, p3d, preci, precision::confusion() + 1000.0 * gap);
                gap = sas.gap();
            }
            s.p2[i] = p2d;
            if let (true, Some((q3, q2))) = (n > NCONTROL && ii > 1 && ii < n - 1 && is_bspline, prev) {
                if q3.distance(&p3d) < preci && sas.nb_singularities(preci) > 0 {
                    resolve_u |= (p2d.x() - q2.x()).abs() > 0.95 * up && !sas.is_u_closed(preci);
                    resolve_v |= (p2d.y() - q2.y()).abs() > 0.95 * vp && !sas.is_v_closed(preci);
                }
            }
            prev = Some((p3d, p2d));
            if ii > 0 {
                // guess the next one straight on
                let q = s.p2[if backwards { i + 1 } else { i - 1 }];
                p2d = Pnt2d::new(2.0 * p2d.x() - q.x(), 2.0 * p2d.y() - q.y());
            }
        }

        if !iso.same_param {
            sas.project_degenerated_seq(&s.p3, &mut s.p2, preci, true);
            sas.project_degenerated_seq(&s.p3, &mut s.p2, preci, false);
        }
        // ends in a singular point
        let tol_of = |t: f64| if t < 0.0 { precision::confusion() } else { t };
        let (pf, pl) = (s.p3[0], s.p3[n - 1]);
        let mut i = 1;
        while let Some((tol, p, on_iso, _, _, _, u_iso)) = sas.singularity(i) {
            if tol <= precision::confusion() {
                if pf.distance(&p) <= tol_of(tol_first) {
                    self.correct_extremity(sas, c3d, s, true, &on_iso, u_iso);
                }
                if pl.distance(&p) <= tol_of(tol_last) {
                    self.correct_extremity(sas, c3d, s, false, &on_iso, u_iso);
                }
            }
            i += 1;
        }

        let saved = from_cache.then_some(saved);
        if sas.is_u_closed(preci) || resolve_u {
            self.straighten(sas, c3d, s, 1, (uf, ul), surf.is_u_periodic(), saved);
        }
        if sas.is_v_closed(preci) || resolve_v || is_sphere {
            self.straighten(sas, c3d, s, 2, (vf, vl), surf.is_v_periodic(), saved);
        }
        if sas.is_v_closed(preci) || is_sphere {
            for i in 1..s.p2.len() {
                if (s.p2[i].y() - s.p2[i - 1].y()).abs() > vp / 2.0 {
                    // the one nearest to a bound goes onto it
                    let mut best = (i - 1, vf, (s.p2[i - 1].y() - vf).abs());
                    for (k, bound) in [(i - 1, vl), (i, vf), (i, vl)] {
                        let d = (s.p2[k].y() - bound).abs();
                        if d < best.2 {
                            best = (k, bound, d);
                        }
                    }
                    s.p2[best.0].set_y(best.1);
                }
            }
        }
        if self.adjust_over_degen != -1 {
            if sas.is_u_closed(preci) {
                self.over_singularity(sas, s, 1, (uf, ul));
            } else if sas.is_v_closed(preci) {
                self.over_singularity(sas, s, 2, (vf, vl));
            }
        }
        self.fill_cache(s, backwards);
        None
    }

    /// The part of `approxPCurve` for a direction the surface closes in: no two samples further than half a turn
    /// apart, the first (without a curve before) and the middle of the curve between the bounds.
    #[allow(clippy::too_many_arguments)]
    fn straighten(
        &self,
        sas: &mut ShapeAnalysisSurface,
        c3d: &HCurve,
        s: &mut Samples,
        k: usize,
        (lo, hi): (f64, f64),
        periodic: bool,
        saved: Option<Pnt2d>,
    ) {
        let period = hi - lo;
        let tol = precision::confusion() * period;
        let mut x = at(&s.p2[0], k);
        match saved {
            None => {
                while x < lo {
                    x += period;
                }
                while x > hi {
                    x -= period;
                }
            }
            Some(saved) if periodic => {
                let (mut a, mut b) = (lo, hi);
                while a > at(&saved, k) {
                    a -= period;
                    b -= period;
                }
                while b < at(&saved, k) {
                    a += period;
                    b += period;
                }
                x += adjust_to_period(x, a, b);
            }
            Some(_) => {}
        }
        put(&mut s.p2[0], k, x);
        let (mut min, mut max, mut prev, mut adjust) = (x, x, x, false);
        let mut i = 1;
        while i < s.p2.len() {
            let mut cur = at(&s.p2[i], k);
            if (cur - prev).abs() > period / 2.0 {
                self.insert_or_adjust(sas, c3d, s, k, period, tol, &mut adjust, &mut cur, prev, &mut i);
            }
            prev = cur;
            if min > cur {
                min = cur;
            } else if max < cur {
                max = cur;
            }
            i += 1;
        }
        if saved.is_none() {
            let mid = 0.5 * (min + max);
            let shift = if mid > hi {
                -period
            } else if mid < lo {
                period
            } else {
                0.0
            };
            if shift != 0.0 {
                for p in &mut s.p2 {
                    let v = at(p, k) + shift;
                    put(p, k, v);
                }
            }
        }
    }

    /// `insertAdditionalPointOrAdjust`: two samples stand more than half a turn apart. Either the second belongs on
    /// the first's turn, or the curve really goes that far, and a sample between them shows it.
    #[allow(clippy::too_many_arguments)]
    fn insert_or_adjust(
        &self,
        sas: &mut ShapeAnalysisSurface,
        c3d: &HCurve,
        s: &mut Samples,
        k: usize,
        period: f64,
        tol: f64,
        adjust: &mut bool,
        cur: &mut f64,
        prev: f64,
        i: &mut usize,
    ) {
        let half = period / 2.0;
        let corrected = elclib::in_period(*cur, prev - half, prev + half);
        if !*adjust {
            let (mut from, mut to) = (s.t[*i - 1], s.t[*i]);
            let mut t = (from + to) / 2.0;
            let mut place = |t: f64| c3d.d0(t).ok().map(|p| (p, sas.value_of_uv(p, self.preci)));
            let Some(mut mid) = place(t) else {
                *adjust = true;
                put(&mut s.p2[*i], k, corrected);
                *cur = corrected;
                return;
            };
            let x = elclib::in_period(at(&mid.1, k), prev - half, prev + half);
            let (lo, hi) = (prev.min(corrected), prev.max(corrected));
            if hi - lo <= tol || (lo <= x && x <= hi) {
                *adjust = true;
            } else {
                let mut found = true;
                loop {
                    let x = at(&mid.1, k);
                    let far_from_prev = (x - prev).abs() >= half - tol;
                    if !far_from_prev && (*cur - x).abs() < half - tol {
                        break;
                    }
                    if t - from <= precision::p_confusion() || to - t <= precision::p_confusion() {
                        found = false;
                        break;
                    }
                    if far_from_prev {
                        to = (from + to) / 2.0;
                    } else {
                        from = (from + to) / 2.0;
                    }
                    t = (from + to) / 2.0;
                    let Some(m) = place(t) else {
                        found = false;
                        break;
                    };
                    mid = m;
                }
                if found {
                    s.p3.insert(*i, mid.0);
                    s.t.insert(*i, t);
                    s.p2.insert(*i, mid.1);
                    *i += 1;
                } else {
                    *adjust = true;
                }
            }
        }
        if *adjust {
            *cur = corrected;
            put(&mut s.p2[*i], k, corrected);
        }
    }

    /// The `myAdjustOverDegen` part of `approxPCurve`: a curve through a singular point changes turns by half a
    /// period there; the side that touches a bound goes onto the asked one.
    fn over_singularity(&mut self, sas: &mut ShapeAnalysisSurface, s: &mut Samples, k: usize, (lo, hi): (f64, f64)) {
        if sas.nb_singularities(self.preci) <= 0 {
            return;
        }
        let period = hi - lo;
        let (mut prev, mut on, mut prev_on, mut start) = (0.0, false, false, true);
        let mut ind = None;
        for i in 0..s.p2.len() {
            let x = at(&s.p2[i], k);
            if sas.is_degenerated_pnt(s.p3[i], precision::confusion()) {
                continue;
            }
            on = ((x - 0.5 * (hi + lo)).abs() - period / 2.0).abs() <= precision::p_confusion();
            if !start && ((x - prev).abs() - period / 2.0).abs() <= 0.01 * period {
                ind = Some(i);
                break;
            }
            (start, prev, prev_on) = (false, x, on);
        }
        let Some(ind) = ind else { return };
        let onto = if self.adjust_over_degen != 0 { lo } else { hi };
        let d = period / 2.0 + precision::p_confusion();
        let mut bring = |p: &mut Pnt2d| {
            let mut x = at(p, k);
            while x < onto - d {
                x += period;
            }
            while x > onto + d {
                x -= period;
            }
            put(p, k, x);
        };
        if prev_on {
            put(&mut s.p2[ind - 1], k, onto);
            s.p2[..ind - 1].iter_mut().for_each(&mut bring);
        } else if on {
            put(&mut s.p2[ind], k, onto);
            s.p2[ind + 1..].iter_mut().for_each(&mut bring);
        }
        self.status |= encode_status(Status::Done4);
    }

    /// `correctExtremity`: the curve ends in a singular point, where one of the parameters is anything: take the
    /// one it comes in with.
    fn correct_extremity(
        &self,
        sas: &mut ShapeAnalysisSurface,
        c3d: &HCurve,
        s: &mut Samples,
        is_first: bool,
        on_iso: &Pnt2d,
        u_iso: bool,
    ) {
        let n = s.p2.len();
        let k = if u_iso { 2 } else { 1 };
        let (e, second_at, first_at) = if is_first { (0, 1, 2) } else { (n - 1, n - 2, n - 3) };
        let end = s.p2[e];
        let (mut first, mut second) = (s.p2[first_at], s.p2[second_at]);
        let (finish_t, mut second_t) = (s.t[e], s.t[second_at]);
        let (singular, finish) = (at(on_iso, 3 - k), at(&end, 3 - k));
        let there = at(&second, 3 - k);
        if (singular > finish && there > finish) || (singular < finish && there < finish) {
            return;
        }
        if (at(&end, k) - at(&second, k)).abs() <= 2.0 * (at(&second, k) - at(&first, k)).abs() {
            return;
        }
        let across = |p: &Pnt2d| if u_iso { Pnt2d::new(finish, p.y()) } else { Pnt2d::new(p.x(), finish) };
        let iso_line = Lin2d::from_ax2d(Ax2d::new(end, if u_iso { Dir2d::DY } else { Dir2d::DX }));
        let surf = sas.surface().clone();
        let periodic = if u_iso { surf.is_v_periodic() } else { surf.is_u_periodic() };
        let mut result = across(&second);
        while (at(&second, 3 - k) - finish).abs() > 2.0 * precision::p_confusion() {
            let v = Vec2d::new(second.x() - first.x(), second.y() - first.y());
            if v.square_magnitude() <= 1e-32 {
                break;
            }
            let Ok(d) = Dir2d::new(v.x(), v.y()) else { break };
            let whole = Domain::default();
            let mut cut = IntConicConic::new();
            let met = cut.perform_lin_lin(&iso_line, &whole, &Lin2d::from_ax2d(Ax2d::new(first, d)), &whole, 1e-10, 1e-10).is_ok()
                && cut.is_done()
                && !cut.is_empty().unwrap_or(true);
            result = match met.then(|| cut.point(1).ok().map(|p| *p.value())).flatten() {
                Some(p) => p,
                None => across(&second),
            };
            let before = first;
            first = second;
            let first_t = second_t;
            second_t = (first_t + finish_t) / 2.0;
            if (second_t - first_t).abs() <= 2.0 * precision::p_confusion() {
                break;
            }
            let Ok(p) = c3d.d0(second_t) else { break };
            second = sas.next_value_of_uv(first, p, self.preci, precision::confusion());
            if periodic {
                adjust_second_to_first(&first, &mut second, &surf);
            }
            if (at(&second, k) - at(&first, k)).abs() > 2.0 * (at(&first, k) - at(&before, k)).abs() {
                break;
            }
        }
        s.p2[e] = result;
    }

    /// `isAnIsoparametric`: whether the curve, or an end of it, lies on a border of the surface.
    fn isoparametric(&self, sas: &mut ShapeAnalysisSurface, s: &Samples) -> Iso {
        let prec = precision::confusion();
        let n = s.p3.len();
        let mut out = Iso {
            along: false,
            same_param: false,
            type_u: false,
            first: None,
            last: None,
            curve: None,
            t1: 0.0,
            t2: 0.0,
            params: vec![0.0; n],
        };
        let surf = sas.surface().clone();
        let (u1, u2, v1, v2) =
            if matches!(&*surf, Surface::RectangularTrimmed(_)) { surf.bounds() } else { sas.bounds() };
        let is_sphere = matches!(&*surf, Surface::Sphere(_));
        let sac = ShapeAnalysisCurve::new();
        let range = |c: &HCurve| {
            let (a, b) = (c.first_parameter(), c.last_parameter());
            (if precision::is_infinite(a) { -1000.0 } else { a }, if precision::is_infinite(b) { 1000.0 } else { b })
        };
        let mut min2 = 4.0 * prec * prec;
        let mut end_d2 = [min2; 2];
        // (how the ends lie: 1, 2 on the border's ends, 3 between; their parameters on it)
        let (mut how, mut par, mut iso_value) = ([0; 2], [0.0; 2], 0.0);
        for (is_u, value) in [(true, u1), (true, u2), (false, v1), (false, v2)] {
            if precision::is_infinite(value) {
                continue;
            }
            let Some(c) = (if is_u { sas.u_iso(value) } else { sas.v_iso(value) }) else { continue };
            let bbox = *match (is_u, value == if is_u { u1 } else { v1 }) {
                (true, true) => sas.box_uf(),
                (true, false) => sas.box_ul(),
                (false, true) => sas.box_vf(),
                (false, false) => sas.box_vl(),
            };
            let (tt1, tt2) = if is_u { (v1, v2) } else { (u1, u2) };
            let (Ok(e1), Ok(e2), Ok(em)) = (c.d0(tt1), c.d0(tt2), c.d0((tt1 + tt2) / 2.0)) else { continue };
            if e1.is_equal(&e2, prec) && e1.is_equal(&em, prec) {
                continue;
            }
            let (mut at1, mut at2) = (false, false);
            let (mut d2, mut tp, mut mp) = ([0.0; 2], [0.0; 2], [0; 2]);
            for i in 0..2 {
                let p = &s.p3[if i == 0 { 0 } else { n - 1 }];
                d2[i] = p.square_distance(&e1);
                if d2[i] <= prec * prec && !at1 {
                    (mp[i], tp[i], at1) = (1, tt1, true);
                    continue;
                }
                d2[i] = p.square_distance(&e2);
                if d2[i] <= prec * prec && !at2 {
                    (mp[i], tp[i], at2) = (2, tt2, true);
                    continue;
                }
                if (is_sphere && !is_u) || bbox.is_out_pnt(p) {
                    continue;
                }
                let (cf, cl) = range(&c);
                let (d, _, t) = sac.project_range(&c, p, prec, cf, cl, true);
                d2[i] = d * d;
                if d <= prec && t >= cf && t <= cl {
                    (mp[i], tp[i]) = (3, t);
                }
            }
            if mp[0] > 0 && mp[1] > 0 && (tp[0] - tp[1]).abs() < precision::p_confusion() {
                continue;
            }
            let uv = |t: f64| if is_u { Pnt2d::new(value, t) } else { Pnt2d::new(t, value) };
            for (i, end) in [&mut out.first, &mut out.last].into_iter().enumerate() {
                if mp[i] > 0 && (end.is_none() || d2[i] < end_d2[i]) {
                    *end = Some(uv(tp[i]));
                    end_d2[i] = d2[i];
                }
            }
            if mp[0] == 0 || mp[1] == 0 || min2 <= d2[0] + d2[1] {
                continue;
            }
            min2 = d2[0] + d2[1];
            (how, par, iso_value) = (mp, tp, value);
            (out.type_u, out.curve, out.t1, out.t2) = (is_u, Some(c), tt1, tt2);
        }
        let Some(c) = out.curve.clone().filter(|_| how[0] > 0 && how[1] > 0) else { return out };
        let uv = |t: f64| if out.type_u { Pnt2d::new(iso_value, t) } else { Pnt2d::new(t, iso_value) };
        (out.first, out.last) = (Some(uv(par[0])), Some(uv(par[1])));
        if how[0] != 3 && how[1] != 3 {
            out.same_param = (1..n - 1).all(|i| {
                let t = if par[1] > par[0] { s.t[i] } else { out.t1 + out.t2 - s.t[i] };
                c.d0(t).is_ok_and(|p| s.p3[i].is_equal(&p, prec))
            });
        }
        out.along = out.same_param;
        if !out.along {
            let (cf, cl) = range(&c);
            let mut prev = par[0];
            out.along = (1..n - 1).all(|i| {
                let (d, _, t) = sac.next_project_range(prev, &c, &s.p3[i], prec, cf, cl, false);
                (prev, out.params[i]) = (t, t);
                d <= prec && t >= cf && t <= cl
            });
        }
        out
    }

    /// `ShapeConstruct_ProjectCurveOnSurface::PerformByProjLib`.
    pub fn perform_by_proj_lib(&mut self, c3d: &HCurve, first: f64, last: f64) -> Option<HCurve2d> {
        let sas = self.sas.as_ref()?;
        let s_adapt = SurfaceAdaptor::Geom(sas.adaptor3d().clone());
        let Ok(mut gac) = GeomAdaptorCurve::new(c3d) else {
            return None;
        };
        let _ = gac.load_with_bounds(c3d, first, last);
        let c_adapt = CurveAdaptor::Geom(gac);
        let proj = ProjectedCurve::with_default_tolerance(&s_adapt, &c_adapt).ok()?;
        if !proj.is_done() {
            self.status = encode_status(Status::Fail2);
            return None;
        }
        let c2d = proj.make_curve().ok()?;
        self.status = encode_status(Status::Done1);
        Some(c2d)
    }

    fn project_analytic(&self, c3d: &HCurve, surf: &HSurface) -> Option<HCurve2d> {
        let plane = match surf.as_ref() {
            Surface::Plane(p) => Some(*p),
            Surface::RectangularTrimmed(rts) => match rts.basis_surface().as_ref() {
                Surface::Plane(p) => Some(*p),
                _ => None,
            },
            Surface::Offset(os) => match os.basis_surface().as_ref() {
                Surface::Plane(p) => Some(*p),
                _ => None,
            },
            _ => None,
        }?;

        let pos = plane.position();
        let proj_c = geom_proj_lib::project_on_plane(c3d, pos, pos.direction(), true)
            .ok()
            .flatten()?;
        let sas = ShapeAnalysisSurface::new(surf.clone());
        let s_adapt = SurfaceAdaptor::Geom(sas.adaptor3d().clone());
        let gac = GeomAdaptorCurve::new(&proj_c).ok()?;
        let c_adapt = CurveAdaptor::Geom(gac);
        let proj = ProjectedCurve::with_default_tolerance(&s_adapt, &c_adapt).ok()?;
        if !proj.is_done() {
            return None;
        }
        let res = proj.make_curve().ok()?;
        if let Curve2d::Trimmed(tc) = res.as_ref() {
            return Some(tc.basis_curve().clone());
        }
        Some(res)
    }
}

/// `interpolatePCurve`: through the samples, at their parameters. Samples that fall together in the plane
/// (`checkPoints2d`) are left out.
fn interpolate(s: &Samples, preci: f64) -> Option<HCurve2d> {
    let n = s.p2.len();
    let mut tol = preci / (100 * n) as f64;
    let (mut keep, mut last_kept, mut min2) = (vec![true; n], 0, f64::MAX);
    for i in 1..n {
        let d2 = s.p2[last_kept].square_distance(&s.p2[i]);
        if d2 < RESOLUTION {
            // of two that fall together the last sample stays
            keep[if i == n - 1 { last_kept } else { i }] = false;
        } else {
            min2 = min2.min(d2);
            last_kept = i;
        }
    }
    if min2 < f64::MAX {
        tol = 0.9 * min2.sqrt();
    }
    let mut p2 = s.p2.clone();
    if keep.iter().filter(|k| **k).count() < 2 {
        // a curve of the least length
        (keep[0], keep[n - 1]) = (true, true);
        p2[n - 1] = Pnt2d::new(p2[n - 1].x() + tol, p2[n - 1].y() + tol);
    }
    let (points, params): (Vec<Pnt2d>, Vec<f64>) = (0..n).filter(|i| keep[*i]).map(|i| (p2[i], s.t[i])).unzip();
    let mut through = Geom2dApiInterpolate::with_parameters(&points, &params, false, tol).ok()?;
    through.perform().ok()?;
    if !through.is_done() {
        return None;
    }
    Some(Arc::new(Curve2d::BSpline(through.curve().ok()?.clone())))
}
