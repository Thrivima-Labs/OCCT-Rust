//! BRepTopAdaptor_FClass2d (polygonal classification of UV points with a BRepClass_FaceClassifier fallback near the
//! boundary) and CSLib_Class2d (the polygon test).

use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorCurve2d, WireExplorer};
use occt_geom::SurfaceType;
use occt_gp::{elclib, precision, Lin2d, Pnt2d, Vec2d};
use occt_int2d::curve_tool::CurveTool;
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{Orientation, ShapeEnum, State};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::{Edge, Face, Wire};

use std::cell::OnceCell;
use std::rc::Rc;

use crate::brep_class::{CachedFace, FaceClassifier};
use crate::util::{dir2d_nc, BRepAdaptorSurface, REAL_LAST};
use crate::{Error, Result};

/// CSLib_Class2d::Result
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Class2dResult {
    Inside = 1,
    Outside = -1,
    Uncertain = 0,
}

#[inline]
fn to_normalized(u: f64, umin: f64, urange: f64) -> f64 {
    const MIN_RANGE: f64 = 1e-10;
    if urange > MIN_RANGE {
        (u - umin) / urange
    } else {
        u
    }
}

/// CSLib_Class2d
#[derive(Clone, Debug, Default)]
pub struct CSLibClass2d {
    x: Vec<f64>,
    y: Vec<f64>,
    count: usize,
    tol_u: f64,
    tol_v: f64,
    umin: f64,
    vmin: f64,
    umax: f64,
    vmax: f64,
}

impl CSLibClass2d {
    /// CSLib_Class2d(Pnts2d, TolU, TolV, UMin, VMin, UMax, VMax)
    pub fn new(pnts: &[Pnt2d], tol_u: f64, tol_v: f64, umin: f64, vmin: f64, umax: f64, vmax: f64) -> Self {
        let mut c = CSLibClass2d { umin, vmin, umax, vmax, ..Default::default() };
        if umax <= umin || vmax <= vmin || pnts.len() < 3 {
            c.count = 0;
            return c;
        }
        c.count = pnts.len();
        c.tol_u = tol_u;
        c.tol_v = tol_v;
        let du = umax - umin;
        let dv = vmax - vmin;
        c.x = Vec::with_capacity(c.count + 1);
        c.y = Vec::with_capacity(c.count + 1);
        for p in pnts {
            c.x.push(to_normalized(p.x(), umin, du));
            c.y.push(to_normalized(p.y(), vmin, dv));
        }
        c.x.push(c.x[0]);
        c.y.push(c.y[0]);
        const MIN_RANGE: f64 = 1e-10;
        if du > MIN_RANGE {
            c.tol_u /= du;
        }
        if dv > MIN_RANGE {
            c.tol_v /= dv;
        }
        c
    }

    /// SiDans(P)
    pub fn si_dans(&self, p: &Pnt2d) -> Class2dResult {
        if self.count == 0 {
            return Class2dResult::Uncertain;
        }
        let (mut x, mut y) = (p.x(), p.y());
        let tu = self.tol_u * (self.umax - self.umin);
        let tv = self.tol_v * (self.vmax - self.vmin);
        if x < (self.umin - tu) || x > (self.umax + tu) || y < (self.vmin - tv) || y > (self.vmax + tv) {
            return Class2dResult::Outside;
        }
        x = to_normalized(x, self.umin, self.umax - self.umin);
        y = to_normalized(y, self.vmin, self.vmax - self.vmin);
        let r = self.si_dans_ou_on(x, y);
        if r == Class2dResult::Uncertain {
            return r;
        }
        if self.tol_u > 0.0 || self.tol_v > 0.0 {
            let inside = r == Class2dResult::Inside;
            if inside != self.si_dans_raw(x - self.tol_u, y - self.tol_v)
                || inside != self.si_dans_raw(x + self.tol_u, y - self.tol_v)
                || inside != self.si_dans_raw(x - self.tol_u, y + self.tol_v)
                || inside != self.si_dans_raw(x + self.tol_u, y + self.tol_v)
            {
                return Class2dResult::Uncertain;
            }
        }
        r
    }

    /// SiDans_OnMode(P, Tol)
    pub fn si_dans_on_mode(&self, p: &Pnt2d, tol: f64) -> Class2dResult {
        if self.count == 0 {
            return Class2dResult::Uncertain;
        }
        let (mut x, mut y) = (p.x(), p.y());
        if x < (self.umin - tol) || x > (self.umax + tol) || y < (self.vmin - tol) || y > (self.vmax + tol) {
            return Class2dResult::Outside;
        }
        x = to_normalized(x, self.umin, self.umax - self.umin);
        y = to_normalized(y, self.vmin, self.vmax - self.vmin);
        let r = self.si_dans_ou_on(x, y);
        if tol > 0.0 {
            let inside = r == Class2dResult::Inside;
            if inside != self.si_dans_raw(x - tol, y - tol)
                || inside != self.si_dans_raw(x + tol, y - tol)
                || inside != self.si_dans_raw(x - tol, y + tol)
                || inside != self.si_dans_raw(x + tol, y + tol)
            {
                return Class2dResult::Uncertain;
            }
        }
        r
    }

    fn si_dans_raw(&self, px: f64, py: f64) -> bool {
        let mut n = 0;
        let mut pdx = self.x[0] - px;
        let mut pdy = self.y[0] - py;
        let mut pneg = pdy < 0.0;
        for k in 1..=self.count {
            let cdx = self.x[k] - px;
            let cdy = self.y[k] - py;
            let cneg = cdy < 0.0;
            if cneg != pneg {
                if pdx > 0.0 && cdx > 0.0 {
                    n += 1;
                } else if pdx > 0.0 || cdx > 0.0 {
                    let xi = pdx - pdy * (cdx - pdx) / (cdy - pdy);
                    if xi > 0.0 {
                        n += 1;
                    }
                }
                pneg = cneg;
            }
            pdx = cdx;
            pdy = cdy;
        }
        n & 1 != 0
    }

    fn si_dans_ou_on(&self, px: f64, py: f64) -> Class2dResult {
        let mut n = 0;
        let mut pdx = self.x[0] - px;
        let mut pdy = self.y[0] - py;
        let mut pneg = pdy < 0.0;
        for k in 1..=self.count {
            let cdx = self.x[k] - px;
            let cdy = self.y[k] - py;
            if cdx < self.tol_u && cdx > -self.tol_u && cdy < self.tol_v && cdy > -self.tol_v {
                return Class2dResult::Uncertain;
            }
            let edx = self.x[k] - self.x[k - 1];
            if (self.x[k - 1] - px) * cdx < 0.0 && edx.abs() > precision::p_confusion() {
                let iy = self.y[k] - (self.y[k] - self.y[k - 1]) / edx * cdx;
                let d = iy - py;
                if d >= -self.tol_v && d <= self.tol_v {
                    return Class2dResult::Uncertain;
                }
            }
            let cneg = cdy < 0.0;
            if cneg != pneg {
                if pdx > 0.0 && cdx > 0.0 {
                    n += 1;
                } else if pdx > 0.0 || cdx > 0.0 {
                    let xi = pdx - pdy * (cdx - pdx) / (cdy - pdy);
                    if xi > 0.0 {
                        n += 1;
                    }
                }
                pneg = cneg;
            }
            pdx = cdx;
            pdy = cdy;
        }
        if n & 1 != 0 {
            Class2dResult::Inside
        } else {
            Class2dResult::Outside
        }
    }
}

#[inline]
fn safe_increment(v: f64, dir: f64, inc: f64) -> f64 {
    let n = v + inc;
    if n == v {
        next_after(v, dir)
    } else {
        n
    }
}

/// std::nextafter
fn next_after(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x == y {
        return y;
    }
    if x == 0.0 {
        let t = f64::from_bits(1);
        return if y > 0.0 { t } else { -t };
    }
    let b = x.to_bits();
    let up = (y > x) == (x > 0.0);
    f64::from_bits(if up { b + 1 } else { b - 1 })
}

fn is_degenerated(c: &BRepAdaptorCurve, start: f64, end: f64) -> Result<bool> {
    let step = (end - start) * 0.1;
    if !(step > 0.0 && step.is_finite() && start.is_finite() && end.is_finite()) {
        return Ok(true);
    }
    let p0 = c.d0(start)?;
    let mut u = start;
    let mut steps = 0usize;
    while u < end && steps < 128 {
        steps += 1;
        let p = c.d0(u)?;
        if p0.square_distance(&p) > precision::confusion() {
            return Ok(false);
        }
        u = safe_increment(u, end, step);
    }
    Ok(true)
}

/// The fleche of the middle of the last three points (dU, dV).
fn fleche(a: &Pnt2d, m: &Pnt2d, b: &Pnt2d) -> (f64, f64) {
    let v = Vec2d::from_points(a, b);
    let lin = Lin2d::new(*a, dir2d_nc(v.x(), v.y()));
    let ul = elclib::parameter_lin2d(&lin, m);
    let pp = elclib::value_lin2d(ul, &lin);
    ((pp.x() - m.x()).abs(), (pp.y() - m.y()).abs())
}

/// Adaptive chordal-deflection discretization of a 2D pcurve (replacement for GCPnts_QuasiUniformDeflection).
fn discretize_curve2d_deflection(c2: &BRepAdaptorCurve2d, pf: f64, pl: f64, defl: f64) -> Result<Vec<(f64, Pnt2d)>> {
    use occt_geom::CurveType;

    let p_start = c2.value(pf)?;
    let p_end = c2.value(pl)?;
    if c2.get_type() == CurveType::Line || (pl - pf).abs() <= 1e-12 {
        return Ok(vec![(pf, p_start), (pl, p_end)]);
    }

    let n_init = (CurveTool(c2).nb_samples_all()? as usize).clamp(4, 32);
    let mut out: Vec<(f64, Pnt2d)> = Vec::with_capacity(n_init * 2 + 1);
    out.push((pf, p_start));

    const MAX_DEPTH: usize = 9;
    const MAX_PTS: usize = 2048;

    #[allow(clippy::too_many_arguments)]
    fn subdivide(
        c2: &BRepAdaptorCurve2d,
        ta: f64,
        pa: Pnt2d,
        tb: f64,
        pb: Pnt2d,
        defl: f64,
        depth: usize,
        out: &mut Vec<(f64, Pnt2d)>,
    ) -> Result<()> {
        if depth >= MAX_DEPTH || out.len() >= MAX_PTS || (tb - ta).abs() <= 1e-13 {
            out.push((tb, pb));
            return Ok(());
        }
        let tm = 0.5 * (ta + tb);
        let pm = c2.value(tm)?;
        let abx = pb.x() - pa.x();
        let aby = pb.y() - pa.y();
        let ab_len2 = abx * abx + aby * aby;
        let needs_split = if ab_len2 <= 1e-24 {
            pm.square_distance(&pa) > defl * defl
        } else {
            let amx = pm.x() - pa.x();
            let amy = pm.y() - pa.y();
            let cross = amx * aby - amy * abx;
            let perp2 = (cross * cross) / ab_len2;
            if perp2 > defl * defl {
                true
            } else {
                // Also split if midpoint folds outside the chord projection.
                let dot = amx * abx + amy * aby;
                dot < 0.0 || dot > ab_len2
            }
        };
        if needs_split {
            subdivide(c2, ta, pa, tm, pm, defl, depth + 1, out)?;
            subdivide(c2, tm, pm, tb, pb, defl, depth + 1, out)?;
        } else {
            out.push((tb, pb));
        }
        Ok(())
    }

    let mut prev_t = pf;
    let mut prev_p = p_start;
    for k in 1..=n_init {
        let cur_t = if k == n_init {
            pl
        } else {
            pf + (pl - pf) * (k as f64 / n_init as f64)
        };
        let cur_p = if k == n_init { p_end } else { c2.value(cur_t)? };
        subdivide(c2, prev_t, prev_p, cur_t, cur_p, defl, 0, &mut out)?;
        prev_t = cur_t;
        prev_p = cur_p;
    }
    Ok(out)
}

/// The polygon area (OCCT's index walk: pairs (1, n-1), (2, 1), (3, 2), ...) and perimeter; fills `pclass`.
fn area_per(seq: &[Pnt2d], pclass: &mut Vec<Pnt2d>) -> (f64, f64) {
    let n = seq.len();
    pclass.clear();
    pclass.resize(n, Pnt2d::default());
    let mut im1 = n - 1;
    let mut im0 = 1;
    pclass[im1 - 1] = seq[im1 - 1];
    pclass[n - 1] = seq[n - 1];
    let mut square = 0.0;
    let mut per = 0.0;
    #[allow(clippy::explicit_counter_loop)]
    for ii in 1..n {
        if im1 >= n {
            im1 = 1;
        }
        pclass[ii - 1] = seq[ii - 1];
        let (a, b) = (pclass[im0 - 1], pclass[im1 - 1]);
        square += (a.x() - b.x()) * (a.y() + b.y()) * 0.5;
        per += (a.xy() - b.xy()).modulus();
        im0 += 1;
        im1 += 1;
    }
    (square, per)
}

/// BRepTopAdaptor_FClass2d
pub struct FClass2d {
    tab_class: Vec<CSLibClass2d>,
    tab_orien: Vec<i32>,
    toluv: f64,
    face: Face,
    u1: f64,
    v1: f64,
    u2: f64,
    v2: f64,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    is_uper: bool,
    is_vper: bool,
    uperiod: f64,
    vperiod: f64,
    cached_face: OnceCell<Rc<CachedFace>>,
}

impl FClass2d {
    /// BRepTopAdaptor_FClass2d(F, TolUV)
    pub fn new(face: &Face, toluv: f64) -> Result<FClass2d> {
        let surf = BRepAdaptorSurface::new(face, false)?;
        let is_uper = surf.is_u_periodic();
        let is_vper = surf.is_v_periodic();
        let uperiod = if is_uper { surf.u_period()? } else { 0.0 };
        let vperiod = if is_vper { surf.v_period()? } else { 0.0 };
        let mut me = FClass2d {
            tab_class: Vec::new(),
            tab_orien: Vec::new(),
            toluv,
            face: face.oriented(Orientation::Forward),
            u1: 0.0,
            v1: 0.0,
            u2: 0.0,
            v2: 0.0,
            umin: 0.0,
            umax: -0.0,
            vmin: 0.0,
            vmax: -0.0,
            is_uper,
            is_vper,
            uperiod,
            vperiod,
            cached_face: OnceCell::new(),
        };
        let f = me.face.clone();
        let mut nb_e;
        const EPS: f64 = 1.0e-10;
        let mut bad_wire = false;
        let mut fex = Explorer::find(&f, ShapeEnum::Wire);
        while fex.more() && !bad_wire {
            let wire = Wire::from_shape_unchecked(fex.current().clone());
            let mut nbpnts = 0usize;
            let mut seq: Vec<Pnt2d> = Vec::new();
            let mut firstpoint = 1;
            let (mut fu, mut fv) = (0.0f64, 0.0f64);
            let mut not_empty = false;
            let mut nb_edges = 0;
            let mut ex = Explorer::find(&wire, ShapeEnum::Edge);
            while ex.more() {
                nb_edges += 1;
                ex.next();
            }
            nb_e = nb_edges;
            let mut ancien = occt_gp::Pnt::new(0.0, 0.0, 0.0);
            let mut ancien_init = false;
            let mut wex = WireExplorer::with_face(&wire, &f)?;
            while wex.more() {
                nb_edges -= 1;
                let edge: Edge = wex.current().clone();
                let or = edge.orientation();
                if or == Orientation::Forward || or == Orientation::Reversed {
                    let (pc, pf, pl, _) = bt::curve_on_surface(&edge, &f);
                    if pc.is_none() {
                        // OCCT returns from the constructor here, with the tables built so far.
                        return Ok(me);
                    }
                    if (pl - pf).abs() < 1.0e-9 {
                        wex.next()?;
                        continue;
                    }
                    let mut degenerated = bt::degenerated(&edge) || bt::is_closed_on_face(&edge, &f);
                    let (va, vb) = top_exp::vertices(&edge, false);
                    if va.is_null() || vb.is_null() {
                        degenerated = true;
                    }
                    let c2 = BRepAdaptorCurve2d::new(&edge, &f)?;
                    let c3 = BRepAdaptorCurve::on_face(&edge, &f)?;
                    if !degenerated {
                        degenerated = is_degenerated(&c3, pf, pl)?;
                    }
                    let mut nbs = CurveTool(&c2).nb_samples_all()?;
                    if nbs > 2 {
                        nbs *= 4;
                    }
                    let mut du = (pl - pf) / (nbs - 1) as f64;
                    let mut u;
                    if or == Orientation::Forward {
                        u = pf;
                    } else {
                        u = pl;
                        du = -du;
                    }
                    if firstpoint == 2 {
                        u += du;
                    }
                    let avant = nbpnts;
                    for _e in firstpoint..=nbs {
                        let p2d = c2.value(u)?;
                        if p2d.x() < me.umin {
                            me.umin = p2d.x();
                        }
                        if p2d.x() > me.umax {
                            me.umax = p2d.x();
                        }
                        if p2d.y() < me.vmin {
                            me.vmin = p2d.y();
                        }
                        if p2d.y() > me.vmax {
                            me.vmax = p2d.y();
                        }
                        let mut dist = 1e20;
                        let mut p3d = occt_gp::Pnt::default();
                        if !degenerated {
                            p3d = c3.d0(u)?;
                            if nbpnts > 1 && ancien_init {
                                dist = p3d.distance(&ancien);
                            }
                        }
                        let mut real = true;
                        if dist < precision::confusion() {
                            let mid = c3.d0(u - du / 2.0)?;
                            if p3d.distance(&mid) < precision::confusion() {
                                real = false;
                            }
                        }
                        if real {
                            if !degenerated {
                                ancien = p3d;
                                ancien_init = true;
                            }
                            nbpnts += 1;
                            seq.push(p2d);
                        }
                        u += du;
                        let ii = nbpnts;
                        if ii > avant + 4 && seq[ii - 3].square_distance(&seq[ii - 1]) != 0.0 {
                            let (du_, dv_) = fleche(&seq[ii - 3], &seq[ii - 2], &seq[ii - 1]);
                            if du_ > fu {
                                fu = du_;
                            }
                            if dv_ > fv {
                                fv = dv_;
                            }
                        }
                    }
                    if firstpoint == 1 {
                        firstpoint = 2;
                    }
                    not_empty = true;
                }
                wex.next()?;
            }
            if nb_edges != 0 {
                let pclass = [Pnt2d::new(0.0, 0.0), Pnt2d::new(0.0, 0.0)];
                me.tab_class.push(CSLibClass2d::new(&pclass, fu, fv, me.umin, me.vmin, me.umax, me.vmax));
                bad_wire = true;
                me.tab_orien.push(-1);
            } else if not_empty {
                if nbpnts > 3 {
                    let mut pclass = Vec::new();
                    let (mut square, mut per) = area_per(&seq, &mut pclass);
                    let exp_thick = (2.0 * square.abs() / per).max(1e-7);
                    let defl = fu.max(fv);
                    let discr_defl = (defl * 0.1).min(exp_thick * 10.0);
                    if defl > exp_thick && discr_defl > 1e-7 {
                        // Re-discretise thin wires adaptively by chordal deflection.
                        let mut ref_seq: Vec<Pnt2d> = Vec::new();
                        let mut ref_fu = 0.0f64;
                        let mut ref_fv = 0.0f64;
                        let mut ref_first = true;
                        let mut ref_ancien = occt_gp::Pnt::new(0.0, 0.0, 0.0);
                        let mut ref_ancien_init = false;
                        let mut rwex = WireExplorer::with_face(&wire, &f)?;
                        while rwex.more() {
                            let edge: Edge = rwex.current().clone();
                            let or = edge.orientation();
                            if or == Orientation::Forward || or == Orientation::Reversed {
                                let (pc, pf, pl, _) = bt::curve_on_surface(&edge, &f);
                                if pc.is_some() && (pl - pf).abs() >= 1.0e-9 {
                                    let mut degenerated =
                                        bt::degenerated(&edge) || bt::is_closed_on_face(&edge, &f);
                                    let (va, vb) = top_exp::vertices(&edge, false);
                                    if va.is_null() || vb.is_null() {
                                        degenerated = true;
                                    }
                                    let c2 = BRepAdaptorCurve2d::new(&edge, &f)?;
                                    let c3 = BRepAdaptorCurve::on_face(&edge, &f)?;
                                    if !degenerated {
                                        degenerated = is_degenerated(&c3, pf, pl)?;
                                    }
                                    let mut samples = discretize_curve2d_deflection(&c2, pf, pl, discr_defl)?;
                                    if or == Orientation::Reversed {
                                        samples.reverse();
                                    }
                                    let start_idx = if ref_first { 0 } else { 1 };
                                    let avant = ref_seq.len();
                                    for idx in start_idx..samples.len() {
                                        let (u, p2d) = samples[idx];
                                        if p2d.x() < me.umin {
                                            me.umin = p2d.x();
                                        }
                                        if p2d.x() > me.umax {
                                            me.umax = p2d.x();
                                        }
                                        if p2d.y() < me.vmin {
                                            me.vmin = p2d.y();
                                        }
                                        if p2d.y() > me.vmax {
                                            me.vmax = p2d.y();
                                        }
                                        let mut dist = 1e20;
                                        let mut p3d = occt_gp::Pnt::default();
                                        if !degenerated {
                                            p3d = c3.d0(u)?;
                                            if ref_seq.len() > 1 && ref_ancien_init {
                                                dist = p3d.distance(&ref_ancien);
                                            }
                                        }
                                        let mut real = true;
                                        if dist < precision::confusion() && idx > 0 {
                                            let mid_u = 0.5 * (u + samples[idx - 1].0);
                                            let mid = c3.d0(mid_u)?;
                                            if p3d.distance(&mid) < precision::confusion() {
                                                real = false;
                                            }
                                        }
                                        if real {
                                            if !degenerated {
                                                ref_ancien = p3d;
                                                ref_ancien_init = true;
                                            }
                                            ref_seq.push(p2d);
                                        }
                                        let ii = ref_seq.len();
                                        if ii > avant + 4
                                            && ref_seq[ii - 3].square_distance(&ref_seq[ii - 1]) != 0.0
                                        {
                                            let (du_, dv_) =
                                                fleche(&ref_seq[ii - 3], &ref_seq[ii - 2], &ref_seq[ii - 1]);
                                            if du_ > ref_fu {
                                                ref_fu = du_;
                                            }
                                            if dv_ > ref_fv {
                                                ref_fv = dv_;
                                            }
                                        }
                                    }
                                    ref_first = false;
                                }
                            }
                            rwex.next()?;
                        }
                        if ref_seq.len() > 3 {
                            let (rsq, rper) = area_per(&ref_seq, &mut pclass);
                            square = rsq;
                            per = rper;
                            fu = ref_fu;
                            fv = ref_fv;
                        }
                    }
                    let _ = per;
                    if nb_e == 1 && fu < EPS && fv < EPS && square.abs() < EPS {
                        me.tab_orien.push(1);
                    } else {
                        me.tab_orien.push(if square < 0.0 { 1 } else { 0 });
                    }
                    if fu < toluv {
                        fu = toluv;
                    }
                    if fv < toluv {
                        fv = toluv;
                    }
                    me.tab_class.push(CSLibClass2d::new(&pclass, fu, fv, me.umin, me.vmin, me.umax, me.vmax));
                } else {
                    bad_wire = true;
                    me.tab_orien.push(-1);
                    // OCCT reads SeqPnt2d(1) and (2) with range checks off (No_Standard_OutOfRange): undefined
                    // behaviour for a wire of fewer than two points, reported here as an error.
                    if seq.len() < 2 {
                        return Err(Error::OutOfRange("NCollection_Sequence::Value"));
                    }
                    let x = [seq[0], seq[1]];
                    me.tab_class.push(CSLibClass2d::new(&x, fu, fv, me.umin, me.vmin, me.umax, me.vmax));
                }
            }
            fex.next();
        }
        if !me.tab_class.is_empty() {
            if bad_wire {
                me.tab_orien[0] = -1;
            }
            let t = surf.get_type();
            if matches!(t, SurfaceType::Cone | SurfaceType::Cylinder | SurfaceType::Torus | SurfaceType::Sphere | SurfaceType::SurfaceOfRevolution) {
                me.u1 = 0.0;
                me.u2 = 2.0 * std::f64::consts::PI;
            } else {
                me.u1 = 0.0;
                me.u2 = 0.0;
            }
            if t == SurfaceType::Torus {
                me.v1 = 0.0;
                me.v2 = 2.0 * std::f64::consts::PI;
            } else {
                me.v1 = 0.0;
                me.v2 = 0.0;
            }
        }
        Ok(me)
    }

    /// (Umin, Umax, Vmin, Vmax) of the sampled boundary.
    pub fn bounds(&self) -> (f64, f64, f64, f64) {
        (self.umin, self.umax, self.vmin, self.vmax)
    }
    /// TabOrien
    pub fn orientations(&self) -> &[i32] {
        &self.tab_orien
    }
    pub fn classes(&self) -> &[CSLibClass2d] {
        &self.tab_class
    }

    /// PerformInfinitePoint()
    pub fn perform_infinite_point(&self) -> Result<State> {
        if self.umax == -REAL_LAST || self.vmax == -REAL_LAST || self.umin == REAL_LAST || self.vmin == REAL_LAST {
            return Ok(State::In);
        }
        let p = Pnt2d::new(self.umin - (self.umax - self.umin), self.vmin - (self.vmax - self.vmin));
        self.perform(&p, false)
    }

    /// Perform(Puv, RecadreOnPeriodic)
    pub fn perform(&self, puv: &Pnt2d, recadre: bool) -> Result<State> {
        self.run(puv, recadre, None)
    }

    /// TestOnRestriction(Puv, Tol, RecadreOnPeriodic)
    pub fn test_on_restriction(&self, puv: &Pnt2d, tol: f64, recadre: bool) -> Result<State> {
        self.run(puv, recadre, Some(tol))
    }

    fn classify_with_cache(&self, p: &Pnt2d, tol: f64) -> Result<State> {
        let cf = match self.cached_face.get() {
            Some(c) => c,
            None => {
                let built = Rc::new(CachedFace::build(&self.face, false)?);
                let _ = self.cached_face.set(built);
                self.cached_face.get().expect("just initialized")
            }
        };
        let mut fc = FaceClassifier::new();
        fc.perform_with_cache(cf, p, tol, false, 0.1)?;
        Ok(fc.state())
    }

    fn run(&self, puv: &Pnt2d, recadre: bool, on_tol: Option<f64>) -> Result<State> {
        let n = self.tab_class.len();
        if n == 0 {
            return Ok(State::In);
        }
        let (mut u, mut v) = (puv.x(), puv.y());
        let (mut uu, mut vv) = (u, v);
        let is_uper = self.is_uper;
        let is_vper = self.is_vper;
        let uperiod = self.uperiod;
        let vperiod = self.vperiod;
        let mut status;
        let (mut urecadre, mut vrecadre) = (false, false);
        if recadre {
            if is_uper && uperiod > 0.0 && uperiod.is_finite() && uu.is_finite() && self.umin.is_finite() {
                if uu < self.umin {
                    if self.umin - uu > 16.0 * uperiod {
                        uu += ((self.umin - uu) / uperiod).floor() * uperiod;
                    }
                    for _ in 0..32 {
                        if uu >= self.umin {
                            break;
                        }
                        uu += uperiod;
                    }
                } else {
                    if uu - self.umin > 16.0 * uperiod {
                        uu -= ((uu - self.umin) / uperiod).floor() * uperiod;
                    }
                    for _ in 0..32 {
                        if uu < self.umin {
                            break;
                        }
                        uu -= uperiod;
                    }
                    uu += uperiod;
                }
            }
            if is_vper && vperiod > 0.0 && vperiod.is_finite() && vv.is_finite() && self.vmin.is_finite() {
                if vv < self.vmin {
                    if self.vmin - vv > 16.0 * vperiod {
                        vv += ((self.vmin - vv) / vperiod).floor() * vperiod;
                    }
                    for _ in 0..32 {
                        if vv >= self.vmin {
                            break;
                        }
                        vv += vperiod;
                    }
                } else {
                    if vv - self.vmin > 16.0 * vperiod {
                        vv -= ((vv - self.vmin) / vperiod).floor() * vperiod;
                    }
                    for _ in 0..32 {
                        if vv < self.vmin {
                            break;
                        }
                        vv -= vperiod;
                    }
                    vv += vperiod;
                }
            }
        }
        let mut reframe_steps = 0usize;
        loop {
            reframe_steps += 1;
            if reframe_steps > 10_000 {
                return Ok(State::Out);
            }
            let mut dedans = 1;
            let p = Pnt2d::new(u, v);
            if self.tab_orien[0] != -1 {
                for k in 0..n {
                    let cur = match on_tol {
                        None => self.tab_class[k].si_dans(&p),
                        Some(t) => self.tab_class[k].si_dans_on_mode(&p, t),
                    };
                    match cur {
                        Class2dResult::Inside => {
                            if self.tab_orien[k] == 0 {
                                dedans = -1;
                                break;
                            }
                        }
                        Class2dResult::Outside => {
                            if self.tab_orien[k] == 1 {
                                dedans = -1;
                                break;
                            }
                        }
                        Class2dResult::Uncertain => {
                            dedans = 0;
                            break;
                        }
                    }
                }
                status = match dedans {
                    0 => match on_tol {
                        None => {
                            let t = if self.toluv > 4.0 { 4.0 } else { self.toluv };
                            self.classify_with_cache(&p, t)?
                        }
                        Some(_) => State::On,
                    },
                    1 => State::In,
                    _ => State::Out,
                };
            } else {
                status = self.classify_with_cache(&p, on_tol.unwrap_or(self.toluv))?;
            }
            if !recadre || (!is_uper && !is_vper) {
                return Ok(status);
            }
            if status == State::In || status == State::On {
                return Ok(status);
            }
            if !urecadre {
                u = uu;
                urecadre = true;
            } else if is_uper {
                u += uperiod;
            }
            if u > self.umax || !is_uper {
                if !vrecadre {
                    v = vv;
                    vrecadre = true;
                } else if is_vper {
                    v += vperiod;
                }
                u = uu;
                if v > self.vmax || !is_vper {
                    return Ok(status);
                }
            }
        }
    }
}
