//! GCPnts_TangentialDeflection: points such that both the angle between consecutive chords and the chord
#![allow(clippy::manual_clamp)]
//! deflection stay under bounds; plus GCPnts_DistFunction(2d) and its EstimDefl (math_BrentMinimum, math_PSO).

use occt_geom::{CurveType, Shape};
use occt_gp::{gp, precision, Dir, Lin, Pnt, Vec3, XYZ};
use occt_math::{BrentMinimum, Function, MultipleVarFunction, Vector};

use super::curve::GcCurve;
use super::pso::pso_perform;
use crate::{Error, Result};

#[allow(clippy::excessive_precision)]
const US3: f64 = 0.3333333333333333333333333333;

fn estim_angl(p1: &Pnt, pm: &Pnt, p2: &Pnt) -> f64 {
    let v1 = Vec3::from_points(p1, pm);
    let v2 = Vec3::from_points(pm, p2);
    let l = v1.magnitude() * v2.magnitude();
    if l > gp::resolution() {
        v1.cross_magnitude(&v2) / l
    } else {
        0.
    }
}

/// getIntervalIdx: `intervs` is 1-based (index 0 unused).
fn interval_idx(param: f64, intervs: &[f64], prev: usize) -> usize {
    let upper = intervs.len() - 1;
    let mut idx = prev;
    while idx < upper {
        if param >= intervs[idx] && param <= intervs[idx + 1] {
            break;
        }
        idx += 1;
    }
    idx
}

/// GCPnts_DistFunction / GCPnts_DistFunction2d: minus the squared distance from C(u) to the chord line.
struct DistFn<'a, C: GcCurve + ?Sized> {
    c: &'a C,
    u1: f64,
    u2: f64,
    lin: Lin,
    err: Option<Error>,
}

impl<'a, C: GcCurve + ?Sized> DistFn<'a, C> {
    fn new(c: &'a C, u1: f64, u2: f64) -> Result<Self> {
        let p1 = c.d0(u1)?;
        let mut p2 = c.d0(u2)?;
        if !(p1.square_distance(&p2) > gp::resolution()) {
            p2 = c.d0(u1 + 0.01 * (u2 - u1))?;
        }
        let d = Dir::from_xyz(p2.0 - p1.0)?;
        Ok(DistFn { c, u1, u2, lin: Lin::from_pnt_dir(p1, d), err: None })
    }
}

impl<C: GcCurve + ?Sized> Function for DistFn<'_, C> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        if x < self.u1 || x > self.u2 {
            return false;
        }
        match self.c.d0(x) {
            Ok(p) => {
                *f = -self.lin.square_distance(&p);
                true
            }
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e);
                }
                false
            }
        }
    }
}
impl<C: GcCurve + ?Sized> MultipleVarFunction for DistFn<'_, C> {
    fn nb_variables(&self) -> i32 {
        1
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        Function::value(self, x[1], f)
    }
}

/// GCPnts_TangentialDeflection.
#[derive(Clone, Debug, Default)]
pub struct TangentialDeflection {
    angular_deflection: f64,
    curvature_deflection: f64,
    u_tol: f64,
    min_nb_pnts: i32,
    min_len: f64,
    last_u: f64,
    first_u: f64,
    params: Vec<f64>,
    points: Vec<Pnt>,
    /// EstimDefl runs that fell back to math_PSO (not an OCCT accessor).
    pub pso_runs: i32,
}

impl TangentialDeflection {
    /// GCPnts_TangentialDeflection(C, U1, U2, AngularDeflection, CurvatureDeflection, MinimumOfPoints, UTol,
    /// MinLen). OCCT's "Zero Deflection" check is a Raise_if (compiled out in release): not reproduced either.
    pub fn new<C: GcCurve + ?Sized>(
        c: &C,
        first: f64,
        last: f64,
        angular_deflection: f64,
        curvature_deflection: f64,
        min_points: i32,
        u_tol: f64,
        min_len: f64,
    ) -> Result<Self> {
        let mut s = Self::default();
        if first < last {
            s.first_u = first;
            s.last_u = last;
        } else {
            s.last_u = first;
            s.first_u = last;
        }
        s.u_tol = u_tol;
        s.angular_deflection = angular_deflection;
        s.curvature_deflection = curvature_deflection;
        s.min_nb_pnts = min_points.max(2);
        s.min_len = min_len.max(precision::confusion());
        match c.get_type() {
            CurveType::Line => s.perform_linear(c)?,
            CurveType::Circle => s.perform_circular(c)?,
            CurveType::BSplineCurve => {
                if c.bspline_facts()?.nb_poles == 2 {
                    s.perform_linear(c)?
                } else {
                    s.perform_curve(c)?
                }
            }
            CurveType::BezierCurve => {
                if c.bezier_facts()?.nb_poles == 2 {
                    s.perform_linear(c)?
                } else {
                    s.perform_curve(c)?
                }
            }
            _ => s.perform_curve(c)?,
        }
        Ok(s)
    }
    /// The same on the curve's whole range.
    pub fn new_all<C: GcCurve + ?Sized>(
        c: &C,
        angular_deflection: f64,
        curvature_deflection: f64,
        min_points: i32,
        u_tol: f64,
        min_len: f64,
    ) -> Result<Self> {
        Self::new(c, c.first_parameter(), c.last_parameter(), angular_deflection, curvature_deflection, min_points, u_tol, min_len)
    }

    pub fn nb_points(&self) -> i32 {
        self.params.len() as i32
    }
    pub fn parameter(&self, i: i32) -> f64 {
        self.params[(i - 1) as usize]
    }
    pub fn value(&self, i: i32) -> Pnt {
        self.points[(i - 1) as usize]
    }
    pub fn parameters(&self) -> &[f64] {
        &self.params
    }
    pub fn points(&self) -> &[Pnt] {
        &self.points
    }

    /// ArcAngularStep.
    pub fn arc_angular_step(radius: f64, linear_deflection: f64, angular_deflection: f64, min_length: f64) -> f64 {
        let prec = precision::confusion();
        let mut du = 0.0;
        let mut min_size_ang = 0.0;
        if radius > prec {
            du = cmax(1.0 - (linear_deflection / radius), 0.0);
            if min_length > prec {
                min_size_ang = cmin(min_length / radius, std::f64::consts::FRAC_PI_2);
            }
        }
        du = 2.0 * du.acos();
        cmax(cmin(du, angular_deflection), min_size_ang)
    }

    /// AddPoint(P, Param, IsReplace): the index of the (inserted or found) point.
    pub fn add_point(&mut self, p: &Pnt, param: f64, is_replace: bool) -> i32 {
        let tol = precision::p_confusion();
        let mut index = -1i32;
        let nb = self.params.len();
        let mut i = 1;
        while index == -1 && i <= nb {
            let dist = self.params[i - 1] - param;
            if dist.abs() <= tol {
                index = i as i32;
                if is_replace {
                    self.points[i - 1] = *p;
                    self.params[i - 1] = param;
                }
            } else if dist > tol {
                self.points.insert(i - 1, *p);
                self.params.insert(i - 1, param);
                index = i as i32;
            }
            i += 1;
        }
        if index == -1 {
            self.points.push(*p);
            self.params.push(param);
            index = self.params.len() as i32;
        }
        index
    }

    fn evaluate_du<C: GcCurve + ?Sized>(&self, c: &C, u: f64, p: &mut Pnt, du: &mut f64, not_done: &mut bool) -> Result<()> {
        let (pp, t, n) = c.d2(u)?;
        *p = pp;
        let lt = t.magnitude();
        let ltol = precision::confusion();
        if lt > ltol && n.magnitude() > ltol {
            let lc = n.cross_magnitude(&t);
            let ln = lc / lt;
            if ln > ltol {
                *du = (8.0 * cmax(self.curvature_deflection, self.min_len) / ln).sqrt();
                *not_done = false;
            }
        }
        Ok(())
    }

    fn perform_linear<C: GcCurve + ?Sized>(&mut self, c: &C) -> Result<()> {
        let p = c.d0(self.first_u)?;
        self.params.push(self.first_u);
        self.points.push(p);
        if self.min_nb_pnts > 2 {
            let du = (self.last_u - self.first_u) / self.min_nb_pnts as f64;
            let mut u = self.first_u + du;
            for _ in 2..self.min_nb_pnts {
                let p = c.d0(u)?;
                self.params.push(u);
                self.points.push(p);
                u += du;
            }
        }
        let p = c.d0(self.last_u)?;
        self.params.push(self.last_u);
        self.points.push(p);
        Ok(())
    }

    fn perform_circular<C: GcCurve + ?Sized>(&mut self, c: &C) -> Result<()> {
        let r = c.circle_radius()?;
        let mut du = Self::arc_angular_step(r, self.curvature_deflection, self.angular_deflection, self.min_len);
        let diff = self.last_u - self.first_u;
        let mut nb = cmin((diff / du).ceil(), 1.0e+6) as i32;
        nb = nb.max(self.min_nb_pnts - 1);
        du = diff / nb as f64;
        let mut u = self.first_u;
        for _ in 1..=nb {
            let p = c.d0(u)?;
            self.params.push(u);
            self.points.push(p);
            u += du;
        }
        let p = c.d0(self.last_u)?;
        self.params.push(self.last_u);
        self.points.push(p);
        Ok(())
    }

    fn perform_curve<C: GcCurve + ?Sized>(&mut self, c: &C) -> Result<()> {
        let mut u1 = self.first_u;
        let ltol = precision::confusion();
        let mut atol = 1.0e-2 * self.angular_deflection;
        if atol > 1.0e-2 {
            atol = 1.0e-2;
        } else if atol < 1.0e-7 {
            atol = 1.0e-7;
        }
        let last_point = c.d0(self.last_u)?;
        let mut not_done = true;
        let mut dusave = (self.last_u - self.first_u) * US3;
        let mut du = dusave;
        let mut current = Pnt::default();
        self.evaluate_du(c, u1, &mut current, &mut du, &mut not_done)?;
        self.params.push(u1);
        self.points.push(current);

        let nb_interv = c.nb_intervals(Shape::CN)?;
        let mut intervs = vec![0.0];
        intervs.extend(c.intervals(Shape::CN)?);
        let mut middle;
        let mut v1: XYZ;
        let mut v2: XYZ;
        let mut l1: f64;
        let mut l2: f64;
        let mut middle_u: f64;

        if not_done || du > 5. * dusave {
            v1 = last_point.0 - current.0;
            l1 = v1.modulus();
            if l1 > ltol {
                let mut is_line = true;
                let mut nb_points = if self.min_nb_pnts > 3 { self.min_nb_pnts } else { 3 };
                match c.get_type() {
                    CurveType::BSplineCurve => nb_points = (c.bspline_facts()?.degree + 1).max(nb_points),
                    CurveType::BezierCurve => nb_points = (c.bezier_facts()?.degree + 1).max(nb_points),
                    _ => {}
                }
                let mut param = 0.;
                let mut i = 1usize;
                while i <= nb_interv as usize && is_line {
                    if intervs[i + 1] < self.first_u || intervs[i] > self.last_u {
                        i += 1;
                        continue;
                    }
                    if intervs[i] < self.first_u && intervs[i + 1] > self.first_u {
                        intervs[i] = self.first_u;
                    }
                    if intervs[i] < self.last_u && intervs[i + 1] > self.last_u {
                        intervs[i + 1] = self.last_u;
                    }
                    let delta = (intervs[i + 1] - intervs[i]) / nb_points as f64;
                    let mut j = 1;
                    while j <= nb_points && is_line {
                        param = intervs[i] + j as f64 * delta;
                        middle = c.d0(param)?;
                        v2 = middle.0 - current.0;
                        l2 = v2.modulus();
                        if l2 > ltol {
                            let cm = v2.cross_magnitude(v1);
                            let angle = cm / (l1 * l2);
                            is_line = angle < atol && cm / l1 <= self.curvature_deflection;
                        }
                        j += 1;
                    }
                    i += 1;
                }
                if is_line {
                    self.params.clear();
                    self.points.clear();
                    return self.perform_linear(c);
                } else {
                    let mut mp = Pnt::default();
                    self.evaluate_du(c, param, &mut mp, &mut du, &mut not_done)?;
                }
            } else {
                du = (self.last_u - self.first_u) / 2.1;
                middle_u = self.first_u + du;
                middle = c.d0(middle_u)?;
                v1 = middle.0 - current.0;
                l1 = v1.modulus();
                if l1 < ltol {
                    self.params.push(self.last_u);
                    self.points.push(last_point);
                    return Ok(());
                }
            }
        }

        if du > dusave {
            du = dusave;
        } else {
            dusave = du;
        }
        if du < self.u_tol {
            du = self.last_u - self.first_u;
            if du < self.u_tol {
                self.params.push(self.last_u);
                self.points.push(last_point);
                return Ok(());
            }
        }

        let mut more_points = true;
        let mut u2 = self.first_u;
        let angle_max = self.angular_deflection * 0.5;
        let mut idx = [1usize, 1usize];
        let mut need_check = false;
        let mut prev_point = *self.points.last().unwrap();

        while more_points {
            idx[0] = interval_idx(u1, &intervs, idx[0]);
            u2 += du;
            if u2 >= self.last_u {
                u2 = self.last_u;
                current = last_point;
                du = u2 - u1;
                dusave = du;
            } else {
                current = c.d0(u2)?;
            }
            let mut coef;
            let mut acoef;
            let mut fcoef;
            let mut too_large = false;
            let mut correction = true;
            let mut too_small = false;
            loop {
                if need_check {
                    idx[1] = interval_idx(u2, &intervs, idx[0]);
                    if idx[1] > idx[0] {
                        let w = intervs[idx[0] + 1] - intervs[idx[0]];
                        if du > w * US3 {
                            du = w * US3;
                            u2 = u1 + du;
                            if u2 > self.last_u {
                                u2 = self.last_u;
                            }
                            current = c.d0(u2)?;
                        }
                    }
                }
                middle_u = (u1 + u2) * 0.5;
                middle = c.d0(middle_u)?;
                v1 = current.0 - prev_point.0;
                v2 = middle.0 - prev_point.0;
                l1 = v1.modulus();
                fcoef = if l1 > self.min_len { v1.cross_magnitude(v2) / (l1 * self.curvature_deflection) } else { 0.0 };
                v1 = current.0 - middle.0;
                l1 = v1.modulus();
                l2 = v2.modulus();
                if l1 > self.min_len && l2 > self.min_len {
                    let angg = v1.cross_magnitude(v2) / (l1 * l2);
                    acoef = angg / angle_max;
                } else {
                    acoef = 0.0;
                }
                coef = cmax(acoef, fcoef);
                if need_check && coef < 0.55 {
                    need_check = false;
                    du = dusave;
                    u2 = u1 + du;
                    if u2 > self.last_u {
                        u2 = self.last_u;
                    }
                    current = c.d0(u2)?;
                    continue;
                }
                if coef <= 1.0 {
                    if (self.last_u - u2).abs() < self.u_tol {
                        self.params.push(self.last_u);
                        self.points.push(last_point);
                        more_points = false;
                        correction = false;
                    } else if coef >= 0.55 || too_large {
                        self.params.push(u2);
                        self.points.push(current);
                        prev_point = current;
                        correction = false;
                        need_check = true;
                    } else if too_small {
                        correction = false;
                        prev_point = current;
                    } else {
                        too_small = true;
                        du += cmin((u2 - u1) * (1. - coef), du * US3);
                        u2 = u1 + du;
                        if u2 > self.last_u {
                            u2 = self.last_u;
                        }
                        current = c.d0(u2)?;
                    }
                } else if coef >= 1.5 {
                    if !prev_point.is_equal(self.points.last().unwrap(), precision::confusion()) {
                        self.params.push(u1);
                        self.points.push(prev_point);
                    }
                    u2 = middle_u;
                    du = u2 - u1;
                    current = middle;
                } else {
                    du *= 0.9;
                    u2 = u1 + du;
                    current = c.d0(u2)?;
                    too_large = true;
                }
                if !correction {
                    break;
                }
            }
            du = u2 - u1;
            if more_points {
                if u1 > self.first_u {
                    if fcoef > acoef {
                        self.evaluate_du(c, u2, &mut current, &mut du, &mut not_done)?;
                        if not_done {
                            du += (du - dusave) * (du / dusave);
                            if du > 1.5 * dusave {
                                du = 1.5 * dusave;
                            }
                            if du < 0.75 * dusave {
                                du = 0.75 * dusave;
                            }
                        }
                    } else {
                        du += (du - dusave) * (du / dusave);
                        if du > 1.5 * dusave {
                            du = 1.5 * dusave;
                        }
                        if du < 0.75 * dusave {
                            du = 0.75 * dusave;
                        }
                    }
                }
                if du < self.u_tol {
                    du = self.last_u - u2;
                    if du < self.u_tol {
                        self.params.push(self.last_u);
                        self.points.push(last_point);
                        more_points = false;
                    } else if du * US3 > self.u_tol {
                        du *= US3;
                    }
                }
                u1 = u2;
                dusave = du;
            }
        }
        // Readjustment of the second to last point.
        let i = self.points.len() as i32 - 1;
        if i >= 2 {
            let mu = self.params[(i - 2) as usize];
            let mu = (self.last_u + mu) * 0.5;
            let mp = c.d0(mu)?;
            self.params[(i - 1) as usize] = mu;
            self.points[(i - 1) as usize] = mp;
        }
        // Midpoints until the minimum number of points.
        let mut nbp = self.points.len() as i32;
        while nbp < self.min_nb_pnts {
            let mut i = 2;
            while i <= nbp {
                let mu = (self.params[(i - 2) as usize] + self.params[(i - 1) as usize]) * 0.5;
                let mp = c.d0(mu)?;
                self.params.insert((i - 1) as usize, mu);
                self.points.insert((i - 1) as usize, mp);
                nbp += 1;
                i += 2;
            }
        }
        // Additional check of the intervals.
        let min_len2 = self.min_len * self.min_len;
        let max_nbp = 10 * nbp;
        let mut i = 1i32;
        while i < nbp {
            let a = self.params[(i - 1) as usize];
            let b = self.params[i as usize];
            if b - a <= self.u_tol {
                i += 1;
                continue;
            }
            let (dmax, umax) = self.estim_defl(c, a, b)?;
            let p1 = self.points[(i - 1) as usize];
            let p2 = self.points[i as usize];
            let mp = c.d0(umax)?;
            let amax = estim_angl(&p1, &mp, &p2);
            if (dmax > self.curvature_deflection || amax > angle_max)
                && umax - a > self.u_tol
                && b - umax > self.u_tol
                && p1.square_distance(&mp) > min_len2
                && p2.square_distance(&mp) > min_len2
            {
                self.params.insert(i as usize, umax);
                self.points.insert(i as usize, mp);
                nbp += 1;
                i -= 1;
                if nbp > max_nbp {
                    break;
                }
            }
            i += 1;
        }
        Ok(())
    }

    /// EstimDefl: the largest distance from the curve to the chord on [u1, u2], and where.
    fn estim_defl<C: GcCurve + ?Sized>(&mut self, c: &C, u1: f64, u2: f64) -> Result<(f64, f64)> {
        let du = self.last_u - self.first_u;
        let mut f = DistFn::new(c, u1, u2)?;
        let nb_iter = 100;
        let rel_tol = cmax(1.0e-3, 2. * self.u_tol / (u1.abs() + u2.abs()));
        let mut opt = BrentMinimum::new(rel_tol, nb_iter, self.u_tol);
        opt.perform(&mut f, u1, (u1 + u2) / 2., u2);
        if let Some(e) = f.err.take() {
            return Err(e);
        }
        if opt.is_done() {
            return Ok(((-opt.minimum()?).sqrt(), opt.location()?));
        }
        self.pso_runs += 1;
        let step = cmax(0.1 * du, 100. * self.u_tol);
        let nb_particles = 8.max(real_to_int(32. * (u2 - u1) / du));
        let (value, t) = pso_perform(&mut f, &[u1], &[u2], &[step], nb_particles as usize, 100);
        if let Some(e) = f.err.take() {
            return Err(e);
        }
        let t1 = t[0];
        opt.perform(&mut f, cmax(t1 - step, u1), t1, cmin(t1 + step, u2));
        if let Some(e) = f.err.take() {
            return Err(e);
        }
        if opt.is_done() {
            return Ok(((-opt.minimum()?).sqrt(), opt.location()?));
        }
        Ok(((-value).sqrt(), t1))
    }
}

/// std::max(a, b): `a < b ? b : a`.
#[inline]
pub(crate) fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}
/// std::min(a, b): `b < a ? b : a`.
#[inline]
pub(crate) fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// RealToInt: truncation, clamped to the int range.
#[inline]
fn real_to_int(x: f64) -> i32 {
    if x < i32::MIN as f64 {
        i32::MIN
    } else if x > i32::MAX as f64 {
        i32::MAX
    } else {
        x as i32
    }
}
