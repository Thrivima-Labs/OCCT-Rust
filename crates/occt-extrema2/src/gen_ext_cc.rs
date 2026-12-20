//! Extrema_GGenExtCC on 3D curves (Extrema_ECC) with Extrema_GlobOptFuncCCC2: the global minimum distance between
//! two curves of any kind by math_GlobOptMin over every pair of C2 (or C1) intervals, with OCCT 8's interval
//! rebalancing by curve length, Lipschitz constant estimate, duplicate filter and parallel-curve detection.
//!
//! NCollection_CellFilter is replaced by a scan over the stored points that applies the same test: a point is
//! inspected when its cell index (OCCT's truncated, INT_MAX-wrapped index) lies in the box's index range on both
//! axes, and found when its square distance is under the tolerance.

use occt_extrema::curve_tool::CurveTool;
use occt_extrema::{ExtPC, POnCurv};
use occt_geom::{CurveType, Shape};
use occt_gp::{precision, Pnt, XY};
use occt_math::{Matrix, MultipleVarFunction, MultipleVarFunctionWithGradient, MultipleVarFunctionWithHessian, Vector};
use std::f64::consts::SQRT_2;

use crate::curve::Curve3;
use crate::gcpnts;
use crate::glob_opt_min::{FuncKind, GlobOptMin};
use crate::{Error, Result};

/// A point/curve projector: square distance from a point to its nearest extremum (Extrema_GGenExtCC_ProjPOnC).
pub type Projector<'s> = Box<dyn FnMut(&[f64; 3]) -> Result<f64> + 's>;

/// What Extrema_GGenExtCC and Extrema_GlobOptFuncCCC2 need from a curve, in 2D or 3D: the adaptor queries,
/// GCPnts_AbscissaPoint::Length and the point/curve projector of the parallel check. Points and vectors are
/// `[f64; 3]` with `DIM` coordinates used (the third is unused in 2D, so sums keep OCCT's 2D term order).
pub trait CcCurve {
    const DIM: usize;
    fn cc_first(&self) -> f64;
    fn cc_last(&self) -> f64;
    fn cc_type(&self) -> CurveType;
    fn cc_nb_intervals(&self, s: Shape) -> Result<i32>;
    fn cc_intervals(&self, s: Shape) -> Result<Vec<f64>>;
    fn cc_resolution(&self, r: f64) -> f64;
    fn cc_is_closed(&self) -> Result<bool>;
    /// GCPnts_AbscissaPoint::Length(C)
    fn cc_length(&self) -> Result<f64>;
    fn cc_d0(&self, u: f64) -> Result<[f64; 3]>;
    fn cc_d1(&self, u: f64) -> Result<([f64; 3], [f64; 3])>;
    fn cc_d2(&self, u: f64) -> Result<([f64; 3], [f64; 3], [f64; 3])>;
    /// An Extrema_ExtPC(2d) initialised on [lo, hi] with TolF 1e-10; each call projects a point and returns
    /// Extrema_GGenExtCC_ProjPOnC's smallest square distance.
    fn cc_projector<'s>(&'s self, lo: f64, hi: f64) -> Result<Projector<'s>>;
    /// 1 when building the projector runs occt-extrema's extra SearchOfTolerance (see GenExtCC::extra_tol_searches).
    fn cc_extra_tol_search(&self) -> u32 {
        0
    }
}

#[inline]
fn p3(p: Pnt) -> [f64; 3] {
    [p.x(), p.y(), p.z()]
}
#[inline]
fn v3(v: occt_gp::Vec3) -> [f64; 3] {
    [v.x(), v.y(), v.z()]
}

impl<T: Curve3 + ?Sized> CcCurve for T {
    const DIM: usize = 3;
    fn cc_first(&self) -> f64 {
        self.first_parameter()
    }
    fn cc_last(&self) -> f64 {
        self.last_parameter()
    }
    fn cc_type(&self) -> CurveType {
        self.get_type()
    }
    fn cc_nb_intervals(&self, s: Shape) -> Result<i32> {
        Ok(self.nb_intervals(s)?)
    }
    fn cc_intervals(&self, s: Shape) -> Result<Vec<f64>> {
        Ok(self.intervals(s)?)
    }
    fn cc_resolution(&self, r: f64) -> f64 {
        self.resolution(r)
    }
    fn cc_is_closed(&self) -> Result<bool> {
        Ok(self.is_closed()?)
    }
    fn cc_length(&self) -> Result<f64> {
        gcpnts::length(self)
    }
    fn cc_d0(&self, u: f64) -> Result<[f64; 3]> {
        Ok(p3(self.value(u)?))
    }
    fn cc_d1(&self, u: f64) -> Result<([f64; 3], [f64; 3])> {
        let (p, d) = self.d1(u)?;
        Ok((p3(p), v3(d)))
    }
    fn cc_d2(&self, u: f64) -> Result<([f64; 3], [f64; 3], [f64; 3])> {
        let (p, d, d2) = self.d2(u)?;
        Ok((p3(p), v3(d), v3(d2)))
    }
    fn cc_projector<'s>(&'s self, lo: f64, hi: f64) -> Result<Projector<'s>> {
        let mut e = ExtPC::initialized(self, lo, hi, 1.0e-10)?;
        Ok(Box::new(move |p: &[f64; 3]| proj_p_on_c(&Pnt::new(p[0], p[1], p[2]), &mut e)))
    }
    fn cc_extra_tol_search(&self) -> u32 {
        matches!(
            self.get_type(),
            CurveType::BezierCurve | CurveType::BSplineCurve | CurveType::OffsetCurve | CurveType::OtherCurve
        ) as u32
    }
}

/// gp_Pnt(2d)::Distance / SquareDistance in OCCT's order.
#[inline]
pub(crate) fn sq_dist<const D: usize>(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let mut s = 0.0;
    for k in 0..D {
        let d = a[k] - b[k];
        s += d * d;
    }
    s
}

/// Extrema_GlobOptFuncCCC2 on two curves (3D or 2D): the distance, its gradient and Hessian in (u, v). Out of the
/// curves' parameter ranges every call returns `false` and leaves its outputs as they were (as OCCT does).
pub struct GlobOptFuncCC<'a, C1: CcCurve + ?Sized, C2: CcCurve + ?Sized> {
    c1: &'a C1,
    c2: &'a C2,
    pub err: Option<Error>,
}

impl<'a, C1: CcCurve + ?Sized, C2: CcCurve + ?Sized> GlobOptFuncCC<'a, C1, C2> {
    pub fn new(c1: &'a C1, c2: &'a C2) -> Self {
        GlobOptFuncCC { c1, c2, err: None }
    }
    #[inline]
    fn outside(&self, u: f64, v: f64) -> bool {
        u < self.c1.cc_first() || u > self.c1.cc_last() || v < self.c2.cc_first() || v > self.c2.cc_last()
    }
    fn keep<T>(&mut self, r: Result<T>) -> Option<T> {
        match r {
            Ok(v) => Some(v),
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e);
                }
                None
            }
        }
    }
    fn hessian(&mut self, x: &Vector, h: &mut Matrix) -> bool {
        if self.outside(x[1], x[2]) {
            return false;
        }
        let Some((a0, a1, a2)) = self.keep(self.c1.cc_d2(x[1])) else { return false };
        let Some((b0, b1, b2)) = self.keep(self.c2.cc_d2(x[2])) else { return false };
        let n = C1::DIM;
        let d = [b0[0] - a0[0], b0[1] - a0[1], b0[2] - a0[2]];
        let mut h11 = a1[0] * a1[0];
        for k in 1..n {
            h11 += a1[k] * a1[k];
        }
        for k in 0..n {
            h11 -= d[k] * a2[k];
        }
        let mut h12 = -b1[0] * a1[0];
        for k in 1..n {
            h12 -= b1[k] * a1[k];
        }
        let mut h22 = b1[0] * b1[0];
        for k in 1..n {
            h22 += b1[k] * b1[k];
        }
        for k in 0..n {
            h22 += d[k] * b2[k];
        }
        h[(1, 1)] = h11;
        h[(1, 2)] = h12;
        h[(2, 1)] = h12;
        h[(2, 2)] = h22;
        h.multiply(2.);
        true
    }
}

impl<C1: CcCurve + ?Sized, C2: CcCurve + ?Sized> MultipleVarFunction for GlobOptFuncCC<'_, C1, C2> {
    fn nb_variables(&self) -> i32 {
        2
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        let (u, v) = (x[1], x[2]);
        if self.outside(u, v) {
            return false;
        }
        let Some(p2) = self.keep(self.c2.cc_d0(v)) else { return false };
        let Some(p1) = self.keep(self.c1.cc_d0(u)) else { return false };
        *f = if C1::DIM == 3 { sq_dist::<3>(&p2, &p1) } else { sq_dist::<2>(&p2, &p1) }.sqrt();
        true
    }
}

impl<C1: CcCurve + ?Sized, C2: CcCurve + ?Sized> MultipleVarFunctionWithGradient for GlobOptFuncCC<'_, C1, C2> {
    fn gradient(&mut self, x: &Vector, g: &mut Vector) -> bool {
        if self.outside(x[1], x[2]) {
            return false;
        }
        let Some((a0, a1)) = self.keep(self.c1.cc_d1(x[1])) else { return false };
        let Some((b0, b1)) = self.keep(self.c2.cc_d1(x[2])) else { return false };
        let n = C1::DIM;
        let d = [b0[0] - a0[0], b0[1] - a0[1], b0[2] - a0[2]];
        let mut g1 = -d[0] * a1[0];
        for k in 1..n {
            g1 -= d[k] * a1[k];
        }
        let mut g2 = d[0] * b1[0];
        for k in 1..n {
            g2 += d[k] * b1[k];
        }
        g[1] = g1;
        g[2] = g2;
        g.multiply(2.);
        true
    }
    fn values(&mut self, x: &Vector, f: &mut f64, g: &mut Vector) -> bool {
        self.value(x, f) && self.gradient(x, g)
    }
}

impl<C1: CcCurve + ?Sized, C2: CcCurve + ?Sized> MultipleVarFunctionWithHessian for GlobOptFuncCC<'_, C1, C2> {
    fn values_hessian(&mut self, x: &Vector, f: &mut f64, g: &mut Vector, h: &mut Matrix) -> bool {
        let hessian = self.hessian(x, h);
        self.value(x, f) && self.gradient(x, g) && hessian
    }
}

/// Extrema_GGenExtCC_ChangeIntervals: splits the longest intervals (or the single one evenly) up to `nb` intervals.
pub(crate) fn change_intervals(ints: &mut Vec<f64>, nb: i32) {
    let nb_ints = ints.len() as i32 - 1;
    let mut nb_add = nb - nb_ints;
    let mut new = vec![0.0; nb as usize + 1];
    let mut nb_last = ints.len();
    if nb_ints == 1 {
        new[0] = ints[0];
        new[nb as usize] = *ints.last().expect("bounds");
        let dt = (ints[ints.len() - 1] - ints[0]) / nb as f64;
        let mut t = ints[0] + dt;
        for i in 2..=nb as usize {
            new[i - 1] = t;
            t += dt;
        }
        *ints = new;
        return;
    }
    new[..nb_last].copy_from_slice(&ints[..nb_last]);
    while nb_add > 0 {
        let mut lmax = -1.;
        let mut imax = 0usize;
        for i in 1..nb_last {
            let l = new[i] - new[i - 1];
            if l > lmax {
                lmax = l;
                imax = i;
            }
        }
        // imax is OCCT's aMaxInd (1-based): the interval [new[imax-1], new[imax]].
        let t = (new[imax] + new[imax - 1]) / 2.;
        let mut i = nb_last;
        while i > imax {
            new[i] = new[i - 1];
            i -= 1;
        }
        nb_last += 1;
        nb_add -= 1;
        new[imax] = t;
    }
    *ints = new;
}

/// NCollection_CellFilter::Cell index of one coordinate.
#[inline]
pub(crate) fn cell_index(coord: f64, size: f64) -> i32 {
    let v = coord / size;
    let w = if v > (i32::MAX - 1) as f64 {
        v % (i32::MAX as f64)
    } else if v < (i32::MIN + 1) as f64 {
        v % (i32::MIN as f64)
    } else {
        v
    };
    w as i32
}

/// The 2D cell filter of Extrema_GGenExtCC with its PointsInspector (square distance under `tol`²).
pub(crate) struct PointFilter {
    size: f64,
    tol2: f64,
    pts: Vec<(XY, [i32; 2])>,
}

impl PointFilter {
    pub(crate) fn new(size: f64) -> Self {
        PointFilter { size, tol2: size * size, pts: Vec::new() }
    }
    pub(crate) fn reset(&mut self) {
        self.pts.clear();
    }
    /// Inspect(p - size, p + size) then Add(p) when nothing was found; true when added.
    pub(crate) fn add_if_new(&mut self, p: XY) -> bool {
        let s = self.size;
        let lo = [cell_index(p.x + -s, s), cell_index(p.y + -s, s)];
        let hi = [cell_index(p.x + s, s), cell_index(p.y + s, s)];
        let found = self.pts.iter().any(|(q, c)| {
            c[0] >= lo[0] && c[0] <= hi[0] && c[1] >= lo[1] && c[1] <= hi[1] && {
                let d = p - *q;
                d.x * d.x + d.y * d.y < self.tol2
            }
        });
        if !found {
            self.pts.push((p, [cell_index(p.x, s), cell_index(p.y, s)]));
        }
        !found
    }
}

/// Extrema_GGenExtCC_comp
#[inline]
pub(crate) fn comp(a: &XY, b: &XY) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    if a.x < b.x || (a.x == b.x && a.y < b.y) {
        Less
    } else if b.x < a.x || (a.x == b.x && b.y < a.y) {
        Greater
    } else {
        Equal
    }
}

/// Extrema_GGenExtCC_ProjPOnC
fn proj_p_on_c<C: CurveTool + ?Sized>(p: &Pnt, e: &mut ExtPC<'_, C>) -> Result<f64> {
    let mut d = f64::MAX;
    e.perform(p)?;
    if e.is_done() && e.nb_ext()? != 0 {
        for i in 1..=e.nb_ext()? {
            let di = e.square_distance(i)?;
            if di < d {
                d = di;
            }
        }
    }
    Ok(d)
}

/// Extrema_ECC (Extrema_GGenExtCC on Adaptor3d_Curve).
pub struct GenExtCC<'a, C1: CcCurve + ?Sized, C2: CcCurve + ?Sized> {
    c1: &'a C1,
    c2: &'a C2,
    is_find_single_solution: bool,
    parallel: bool,
    curve_min_tol: f64,
    low: [f64; 2],
    upp: [f64; 2],
    points1: Vec<f64>,
    points2: Vec<f64>,
    done: bool,
    /// Number of occt-extrema ExtPC objects built on a free-form curve by the parallel check. Each one runs
    /// FuncExtPC::SearchOfTolerance once more than OCCT (11 extra D1 evaluations; results are unchanged).
    pub extra_tol_searches: u32,
}

impl<'a, C1: CcCurve + ?Sized, C2: CcCurve + ?Sized> GenExtCC<'a, C1, C2> {
    /// Extrema_GGenExtCC(C1, C2, Uinf, Usup, Vinf, Vsup)
    pub fn new(c1: &'a C1, c2: &'a C2, uinf: f64, usup: f64, vinf: f64, vsup: f64) -> Self {
        GenExtCC {
            c1,
            c2,
            is_find_single_solution: false,
            parallel: false,
            curve_min_tol: precision::p_confusion(),
            low: [uinf, vinf],
            upp: [usup, vsup],
            points1: Vec::new(),
            points2: Vec::new(),
            done: false,
            extra_tol_searches: 0,
        }
    }
    pub fn set_tolerance(&mut self, tol: f64) {
        self.curve_min_tol = tol;
    }
    pub fn set_single_solution_flag(&mut self, f: bool) {
        self.is_find_single_solution = f;
    }

    pub fn perform(&mut self) -> Result<()> {
        self.done = false;
        self.parallel = false;
        let (c1, c2) = (self.c1, self.c2);
        let mut cont = Shape::C2;
        let mut nb_inter = [c1.cc_nb_intervals(cont)?, c2.cc_nb_intervals(cont)?];
        if nb_inter[0] * nb_inter[1] > 100 {
            cont = Shape::C1;
            nb_inter = [c1.cc_nb_intervals(cont)?, c2.cc_nb_intervals(cont)?];
        }
        let mut l = [0.0f64; 2];
        let mut indmax: i32 = -1;
        let mut indmin: i32 = -1;
        let mult = 20.;
        if !(precision::is_infinite(c1.cc_first())
            || precision::is_infinite(c1.cc_last())
            || precision::is_infinite(c2.cc_first())
            || precision::is_infinite(c2.cc_last()))
        {
            l[0] = c1.cc_length()?;
            l[1] = c2.cc_length()?;
            if l[0] / nb_inter[0] as f64 > mult * l[1] / nb_inter[1] as f64 {
                indmax = 0;
                indmin = 1;
            } else if l[1] / nb_inter[1] as f64 > mult * l[0] / nb_inter[0] as f64 {
                indmax = 1;
                indmin = 0;
            }
        }
        let mut nb_int_opt = 0i32;
        if indmax >= 0 {
            let (imax, imin) = (indmax as usize, indmin as usize);
            nb_int_opt = ((l[imax] * nb_inter[imin] as f64 / l[imin] / (mult / 4.)) as i32).wrapping_add(1);
            if nb_int_opt > 100 || nb_int_opt < nb_inter[imax] {
                indmax = -1;
            } else if nb_int_opt * nb_inter[imin] > 100 {
                nb_int_opt = 100 / nb_inter[imin];
                if nb_int_opt < nb_inter[imax] {
                    indmax = -1;
                }
            }
        }
        let mut ints = [c1.cc_intervals(cont)?, c2.cc_intervals(cont)?];
        if indmax >= 0 {
            let k = indmax as usize;
            change_intervals(&mut ints[k], nb_int_opt);
            nb_inter[k] = ints[k].len() as i32 - 1;
        }
        if c1.cc_is_closed()? && nb_inter[0] == 1 {
            change_intervals(&mut ints[0], 3);
            nb_inter[0] = ints[0].len() as i32 - 1;
        }
        if c2.cc_is_closed()? && nb_inter[1] == 1 {
            change_intervals(&mut ints[1], 3);
            nb_inter[1] = ints[1].len() as i32 - 1;
        }

        let max_lc = 10000.;
        let mut lc = 100.0;
        let max_der1 = 1.0 / c1.cc_resolution(1.0);
        let max_der2 = 1.0 / c2.cc_resolution(1.0);
        let mut max_der = max_der1.max_std(max_der2) * SQRT_2;
        if lc > max_der {
            lc = max_der;
        }
        let mut locked = false;
        let cr = 0.001;
        if max_der1 / max_der < cr || max_der2 / max_der < cr {
            locked = true;
        }
        if max_der > max_lc {
            lc = max_lc;
            locked = true;
        }
        if c1.cc_type() == CurveType::Line {
            max_der = 1.0 / c2.cc_resolution(1.0);
            if lc > max_der {
                locked = true;
                lc = max_der;
            }
        }
        if c2.cc_type() == CurveType::Line {
            max_der = 1.0 / c1.cc_resolution(1.0);
            if lc > max_der {
                locked = true;
                lc = max_der;
            }
        }
        let mut func = GlobOptFuncCC::new(c1, c2);
        if lc < max_lc || max_der > max_lc {
            let mut t = Vector::new(1, 2);
            let mut g = Vector::new(1, 2);
            let mut f = 0.0;
            let mut max_g = 0.0f64;
            let (n1, n2) = (21, 21);
            let dt1 = (c1.cc_last() - c1.cc_first()) / (n1 - 1) as f64;
            let dt2 = (c2.cc_last() - c2.cc_first()) / (n2 - 1) as f64;
            let mut t1 = c1.cc_first();
            for _ in 1..=n1 {
                t[1] = t1;
                let mut t2 = c2.cc_first();
                for _ in 1..=n2 {
                    t[2] = t2;
                    func.values(&t, &mut f, &mut g);
                    let m = g[1] * g[1] + g[2] * g[2];
                    max_g = max_g.max_std(m);
                    t2 += dt2;
                }
                t1 += dt1;
            }
            if let Some(e) = func.err.take() {
                return Err(e);
            }
            max_g = max_g.sqrt();
            if max_g > max_der {
                lc = max_g.min_std(max_lc);
                locked = true;
            }
            if max_g > 100. * max_lc {
                lc = 100. * max_lc;
                locked = true;
            } else if max_g < 0.1 * max_der {
                locked = true;
            }
        }

        let lo = Vector::from_slice(1, &self.low);
        let hi = Vector::from_slice(1, &self.upp);
        let mut finder = GlobOptMin::new(&mut func, FuncKind::Hessian, &lo, &hi, lc, 1.0e-2, 1.0e-7);
        finder.set_lip_const_state(locked);
        finder.set_continuity(if cont == Shape::C2 { 2 } else { 1 });
        let disc_tol = 1.0e-2;
        let value_tol = 1.0e-2;
        let same_tol = self.curve_min_tol / disc_tol;
        finder.set_tol(disc_tol, same_tol);
        finder.set_functional_minimal_value(0.0);
        let cell_size = ((ints[0][ints[0].len() - 1] - ints[0][0]).max_std(ints[1][ints[1].len() - 1] - ints[1][0])
            * precision::p_confusion()
            / (2.0 * SQRT_2))
            .max_std(precision::p_confusion());
        let mut filter = PointFilter::new(cell_size);
        let mut pnts: Vec<XY> = Vec::new();
        let mut first = Vector::new(1, 2);
        let mut second = Vector::new(1, 2);
        let mut af = f64::MAX;
        for i in 0..nb_inter[0] as usize {
            for j in 0..nb_inter[1] as usize {
                first[1] = ints[0][i];
                first[2] = ints[1][j];
                second[1] = ints[0][i + 1];
                second[2] = ints[1][j + 1];
                finder.set_local_params(&first, &second);
                finder.perform(&mut func, self.is_find_single_solution);
                if let Some(e) = func.err.take() {
                    return Err(e);
                }
                let cur = finder.get_f();
                if cur >= af + same_tol * value_tol {
                    continue;
                }
                if cur > af - same_tol * value_tol {
                    if cur < af {
                        af = cur;
                    }
                } else {
                    af = cur;
                    filter.reset();
                    pnts.clear();
                }
                for k in 1..=finder.nb_extrema() {
                    let sol = finder.point(k);
                    let p = XY::new(sol[1], sol[2]);
                    if filter.add_if_new(p) {
                        pnts.push(p);
                    }
                }
            }
        }
        let nb_sol = pnts.len();
        if nb_sol == 0 {
            self.done = false;
            return Ok(());
        }
        self.done = true;
        if nb_sol == 1 {
            self.points1.push(pnts[0].x);
            self.points2.push(pnts[0].y);
            return Ok(());
        }
        pnts.sort_by(comp);
        let mut solutions: Vec<usize> = Vec::new();
        let mut save = true;
        let mut dirs_coinside = true;
        let mut different = false;
        let mut is_parallel = true;
        let mut val = 0.0;
        let mut vec = Vector::with_value(1, 2, 0.0);
        for idx in 0..nb_sol - 1 {
            let cur = pnts[idx];
            let next = pnts[idx + 1];
            vec[1] = (cur.x + next.x) * 0.5;
            vec[2] = (cur.y + next.y) * 0.5;
            func.value(&vec, &mut val);
            if (val - af).abs() < precision::confusion() {
                if save {
                    solutions.push(idx);
                    save = false;
                }
            } else {
                is_parallel = false;
                solutions.push(idx);
                save = true;
            }
            if !different && next.x > cur.x {
                if next.y > cur.y {
                    different = true;
                    dirs_coinside = true;
                } else if next.y < cur.y {
                    different = true;
                    dirs_coinside = false;
                }
            }
        }
        if let Some(e) = func.err.take() {
            return Err(e);
        }
        solutions.push(nb_sol - 1);
        if !different {
            is_parallel = false;
        }
        if is_parallel {
            let at1 = [self.low[0], self.upp[0]];
            let at2 = if dirs_coinside { [self.low[1], self.upp[1]] } else { [self.upp[1], self.low[1]] };
            self.extra_tol_searches += c1.cc_extra_tol_search() + c2.cc_extra_tol_search();
            let mut e1 = c1.cc_projector(self.low[0], self.upp[0])?;
            let mut e2 = c2.cc_projector(self.low[1], self.upp[1])?;
            let mut it = 0;
            while is_parallel && it < 2 {
                let d1 = e2(&c1.cc_d0(at1[it])?)?;
                let d2 = e1(&c2.cc_d0(at2[it])?)?;
                is_parallel = (d1.min_std(d2) - af * af).abs() < precision::confusion();
                it += 1;
            }
        }
        if is_parallel {
            self.points1.push(pnts[0].x);
            self.points2.push(pnts[0].y);
            self.parallel = true;
        } else {
            for s in solutions {
                self.points1.push(pnts[s].x);
                self.points2.push(pnts[s].y);
            }
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_parallel(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GGenExtCC::IsParallel"));
        }
        Ok(self.parallel)
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GGenExtCC::NbExt"));
        }
        Ok(self.points1.len() as i32)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_GGenExtCC::SquareDistance"));
        }
        let i = (n - 1) as usize;
        let (a, b) = (self.c1.cc_d0(self.points1[i])?, self.c2.cc_d0(self.points2[i])?);
        Ok(if C1::DIM == 3 { sq_dist::<3>(&a, &b) } else { sq_dist::<2>(&a, &b) })
    }
    /// The parameters (u, v) of solution `n`.
    pub fn parameters(&self, n: i32) -> Result<(f64, f64)> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_GGenExtCC::Points"));
        }
        let i = (n - 1) as usize;
        Ok((self.points1[i], self.points2[i]))
    }
}

impl<'a, C1: Curve3 + ?Sized, C2: Curve3 + ?Sized> GenExtCC<'a, C1, C2> {
    pub fn points(&self, n: i32) -> Result<(POnCurv, POnCurv)> {
        let (u, v) = self.parameters(n)?;
        Ok((POnCurv::new(u, self.c1.value(u)?), POnCurv::new(v, self.c2.value(v)?)))
    }
}

/// std::min / std::max (the second argument wins only when strictly better).
pub(crate) trait StdMinMax {
    fn min_std(self, b: f64) -> f64;
    fn max_std(self, b: f64) -> f64;
}
impl StdMinMax for f64 {
    #[inline]
    fn min_std(self, b: f64) -> f64 {
        if b < self {
            b
        } else {
            self
        }
    }
    #[inline]
    fn max_std(self, b: f64) -> f64 {
        if self < b {
            b
        } else {
            self
        }
    }
}
