//! IntWalk_PWalking.cxx, the helpers around the walk: IsTangentExtCheck and SQDistPointSurface (statics),
//! DistanceMinimizeByGradient, DistanceMinimizeByExtrema, HandleSingleSingularPoint, SeekPointOnBoundary,
//! PutToBoundary (with the statics IsParallel and AdjustToDomain) and SeekAdditionalPoints.

use super::{smax, PWalking};
use crate::adaptor::Surface;
use crate::intimp::{eval, ConstIsoparametric, Int2S};
use crate::intsurf::{LineOn2S, PntOn2S};
use crate::intwalk::pwalking_extrema::locate_sq_distance;
use crate::Result;
use occt_geom::SurfaceType;
use occt_gp::{precision, Pnt, Vec3};
use occt_math::poly::epsilon;

/// SQDistPointSurface(thePnt, theSurf, theU0, theV0): the square distance by Extrema_GenLocateExtPS, RealLast()
/// when it fails.
fn sq_dist_point_surface(p: &Pnt, s: &Surface, u0: f64, v0: f64) -> Result<f64> {
    Ok(locate_sq_distance(s, p, u0, v0)?.unwrap_or(f64::MAX))
}

/// IsTangentExtCheck: are the surfaces tangent at the point, also checked by projecting points one step away on
/// each surface onto the other.
#[allow(clippy::too_many_arguments)]
pub(super) fn is_tangent_ext_check(
    s1: &Surface,
    s2: &Surface,
    u10: f64,
    v10: f64,
    u20: f64,
    v20: f64,
    toler: f64,
    arr_step: &[f64; 4],
) -> Result<bool> {
    {
        let r1 = eval::d1(s1, u10, v10)?;
        let r2 = eval::d1(s2, u20, v20)?;
        let n1 = r1.d1u.crossed(&r1.d1v);
        let n2 = r2.d1u.crossed(&r2.d1v);
        let dp = n1.dot(&n2);
        let sq1 = n1.square_magnitude();
        let sq2 = n2.square_magnitude();
        if sq1 < precision::REAL_SMALL || sq2 < precision::REAL_SMALL {
            return Ok(true);
        }
        if dp * dp < 0.9998 * sq1 * sq2 {
            // cos(N1, N2) < 0.9999
            return Ok(false);
        }
    }
    let sq_toler = 4.0 * toler * toler;
    let par_us1 = [u10 + arr_step[0], u10 - arr_step[0], u10, u10];
    let par_vs1 = [v10, v10, v10 + arr_step[1], v10 - arr_step[1]];
    let par_us2 = [u20 + arr_step[2], u20 - arr_step[2], u20, u20];
    let par_vs2 = [v20, v20, v20 + arr_step[3], v20 - arr_step[3]];
    for i in 0..4 {
        let p = eval::value(s1, par_us1[i], par_vs1[i])?;
        if sq_dist_point_surface(&p, s2, u20, v20)? > sq_toler {
            return Ok(false);
        }
    }
    for i in 0..4 {
        let p = eval::value(s2, par_us2[i], par_vs2[i])?;
        if sq_dist_point_surface(&p, s1, u10, v10)? > sq_toler {
            return Ok(false);
        }
    }
    Ok(true)
}

/// IsParallel(theLine, theCheckSurf1, theToler): (U-parallel, V-parallel) from up to 23 sampled points; lines of
/// fewer than 3 points count as parallel both ways.
fn is_parallel(line: &LineOn2S, check_surf1: bool, toler: f64) -> (bool, bool) {
    let nb_points_max = 23;
    let nb_line_pnts = line.nb_points();
    let mut nb_points = nb_line_pnts;
    if nb_points > nb_points_max {
        nb_points = nb_points_max;
    } else if nb_points < 3 {
        return (true, true);
    }
    let step = line.nb_points() as f64 / nb_points as f64;
    let mut n_point = 1.0f64;
    let (mut umin, mut umax, mut vmin, mut vmax) = (f64::MAX, -f64::MAX, f64::MAX, -f64::MAX);
    for _ in 1..=nb_points {
        // Fix a possible "out of parameter" case.
        if n_point > nb_line_pnts as f64 {
            n_point = nb_line_pnts as f64;
        }
        let p = line.value(n_point as i32);
        let (u, v) = if check_surf1 { p.parameters_on_s1() } else { p.parameters_on_s2() };
        if u < umin {
            umin = u;
        }
        if u > umax {
            umax = u;
        }
        if v < vmin {
            vmin = v;
        }
        if v > vmax {
            vmax = v;
        }
        n_point += step;
    }
    let is_v_parallel = (umax - umin) < toler;
    let is_u_parallel = (vmax - vmin) < toler;
    (is_u_parallel, is_v_parallel)
}

/// AdjustToDomain: clamps the parameters out of [low, upp] by more than PConfusion; true when one was changed.
fn adjust_to_domain(param: &mut [f64], low: &[f64], upp: &[f64]) -> bool {
    let mut ret = false;
    for i in 0..param.len() {
        if (param[i] - low[i]) < -precision::p_confusion() {
            param[i] = low[i];
            ret = true;
        }
        if (param[i] - upp[i]) > precision::p_confusion() {
            param[i] = upp[i];
            ret = true;
        }
    }
    ret
}

/// The (u1, v1) / (u2, v2) bounds of the two surfaces.
fn borders(s1: &Surface, s2: &Surface) -> ([f64; 4], [f64; 4]) {
    (
        [s1.first_u_parameter(), s1.first_v_parameter(), s2.first_u_parameter(), s2.first_v_parameter()],
        [s1.last_u_parameter(), s1.last_v_parameter(), s2.last_u_parameter(), s2.last_v_parameter()],
    )
}

impl PWalking<'_> {
    /// DistanceMinimizeByGradient(theASurf1, theASurf2, theInit, theStep0): moves `init` (u1, v1, u2, v2) down
    /// the gradient of the square distance between the surface points. Only for Bezier / B-spline pairs
    /// (returns true at once otherwise). True when the square distance falls under 1e-14.
    pub fn distance_minimize_by_gradient(
        &self,
        s1: &Surface,
        s2: &Surface,
        init: &mut [f64; 4],
        step0: Option<&[f64; 4]>,
    ) -> Result<bool> {
        let nb_iter_max = 60;
        let tol = 1.0e-14;
        let tol_nul = 1.0 / precision::infinite();
        let min_add_val_u1 = smax(epsilon(init[0]), tol_nul);
        let min_add_val_v1 = smax(epsilon(init[1]), tol_nul);
        let min_add_val_u2 = smax(epsilon(init[2]), tol_nul);
        let min_add_val_v2 = smax(epsilon(init[3]), tol_nul);
        let free_form = |t: SurfaceType| t == SurfaceType::BezierSurface || t == SurfaceType::BSplineSurface;
        if !free_form(s1.get_type()?) {
            return Ok(true);
        }
        if !free_form(s2.get_type()?) {
            return Ok(true);
        }
        let mut status = false;
        let r1 = eval::d1(s1, init[0], init[1])?;
        let r2 = eval::d1(s2, init[2], init[3])?;
        let mut sq_dist_prev = r1.p.square_distance(&r2.p);
        let p12 = Vec3::from_points(&r1.p, &r2.p);
        let mut grad_fu = -p12.dot(&r1.d1u);
        let mut grad_fv = -p12.dot(&r1.d1v);
        let mut grad_fuu = p12.dot(&r2.d1u);
        let mut grad_fvv = p12.dot(&r2.d1v);
        let mut st = match step0 {
            Some(s) => *s,
            None => [1.0e-6; 4],
        };
        let mut nb_iter = nb_iter_max;
        loop {
            let mut an_add = grad_fu * st[0];
            let par_u1 = init[0] - smax(an_add.abs(), min_add_val_u1).copysign(an_add);
            an_add = grad_fv * st[1];
            let par_v1 = init[1] - smax(an_add.abs(), min_add_val_v1).copysign(an_add);
            an_add = grad_fuu * st[2];
            let par_u2 = init[2] - smax(an_add.abs(), min_add_val_u2).copysign(an_add);
            an_add = grad_fvv * st[3];
            let par_v2 = init[3] - smax(an_add.abs(), min_add_val_v2).copysign(an_add);
            let q1 = eval::d1(s1, par_u1, par_v1)?;
            let q2 = eval::d1(s2, par_u2, par_v2)?;
            let sq_dist = q1.p.square_distance(&q2.p);
            if sq_dist < sq_dist_prev {
                sq_dist_prev = sq_dist;
                *init = [par_u1, par_v1, par_u2, par_v2];
                status = sq_dist_prev < tol;
                for s in st.iter_mut() {
                    *s *= 1.2;
                }
            } else {
                nb_iter -= 1;
                if nb_iter < 0 {
                    break;
                }
                let q1 = eval::d1(s1, init[0], init[1])?;
                let q2 = eval::d1(s2, init[2], init[3])?;
                let pt12 = Vec3::from_points(&q1.p, &q2.p);
                grad_fu = -pt12.dot(&q1.d1u);
                grad_fv = -pt12.dot(&q1.d1v);
                grad_fuu = pt12.dot(&q2.d1u);
                grad_fvv = pt12.dot(&q2.d1v);
                st = match step0 {
                    Some(s) => *s,
                    None => [1.0e-6; 4],
                };
            }
        }
        Ok(status)
    }

    /// DistanceMinimizeByExtrema(theASurf, theP0, theU0, theV0, theStep0): Newton steps on the foot of `p0` on
    /// the surface from (u0, v0), at most 10; (u0, v0) is the best point found. True when the square distance
    /// falls under 1e-14.
    pub fn distance_minimize_by_extrema(
        &self,
        s: &Surface,
        p0: &Pnt,
        u0: &mut f64,
        v0: &mut f64,
        step0: Option<&[f64; 2]>,
    ) -> Result<bool> {
        let tol = 1.0e-14;
        let mut sq_dist_prev = f64::MAX;
        let mut u = *u0;
        let mut v = *v0;
        let st = match step0 {
            Some(s) => *s,
            None => [1.0, 1.0],
        };
        let mut nb_iter = 10;
        loop {
            let d = eval::d2(s, u, v)?;
            let vec = Vec3::from_points(p0, &d.p);
            let sq_dist = vec.square_magnitude();
            if sq_dist >= sq_dist_prev {
                break;
            }
            sq_dist_prev = sq_dist;
            *u0 = u;
            *v0 = v;
            nb_iter -= 1;
            if sq_dist_prev < tol {
                break;
            }
            let f1 = d.d1u.dot(&vec);
            let f2 = d.d1v.dot(&vec);
            let df1u = d.d2u.dot(&vec) + d.d1u.dot(&d.d1u);
            let df1v = d.d2u.dot(&d.d1v);
            let df2u = df1v;
            let df2v = d.d2v.dot(&vec) + d.d1v.dot(&d.d1v);
            let det = df1u * df2v - df1v * df2u;
            u -= st[0] * (df2v * f1 - df1v * f2) / det;
            v += st[1] * (df2u * f1 - df1u * f2) / det;
            if nb_iter <= 0 {
                break;
            }
        }
        Ok(sq_dist_prev < tol)
    }

    /// HandleSingleSingularPoint(theASurf1, theASurf2, the3DTol, thePnt): for a parameter of `pnt` on a bound,
    /// solves with that iso locked and a tolerance `tol3d`, then snaps the solution onto the bounds it is
    /// within `tol3d` of (in 3D). True when the result is in the domain; `pnt` holds the last solution tried.
    pub fn handle_single_singular_point(
        &self,
        s1: &Surface,
        s2: &Surface,
        tol3d: f64,
        pnt: &mut [f64; 4],
    ) -> Result<bool> {
        let (low, upp) = borders(s1, s2);
        let locked = [
            ConstIsoparametric::UIsoparametricOnCaro1,
            ConstIsoparametric::VIsoparametricOnCaro1,
            ConstIsoparametric::UIsoparametricOnCaro2,
            ConstIsoparametric::VIsoparametricOnCaro2,
        ];
        // A new intersector with the new tolerance.
        let mut an_int = Int2S::new(s1, s2, tol3d)?;
        let mut rsnld = an_int.new_solver();
        for i in 0..4 {
            if (pnt[i] - low[i]).abs() < precision::p_confusion() || (pnt[i] - upp[i]).abs() < precision::p_confusion() {
                an_int.perform_iso(pnt, &mut rsnld, locked[i])?;
                if !an_int.is_done() {
                    continue;
                }
                if an_int.is_empty() {
                    continue;
                }
                let (a, b, c, d) = an_int.point()?.parameters();
                let mut pars = [a, b, c, d];
                let surfs = [s1, s2];
                let tol2 = tol3d * tol3d;
                for k in 0..2 {
                    let iu = 2 * k;
                    let iv = iu + 1;
                    let r = eval::d1(surfs[k], pars[iu], pars[iv])?;
                    let p_int = r.p;
                    let mut a_mod = r.d1u.magnitude();
                    if a_mod > precision::confusion() {
                        let tol_u = tol3d / a_mod;
                        if (low[iu] - pars[iu]).abs() < tol_u {
                            let p = eval::value(surfs[k], low[iu], pars[iv])?;
                            if p_int.square_distance(&p) < tol2 {
                                pars[iu] = low[iu];
                            }
                        } else if (upp[iu] - pars[iu]).abs() < tol_u {
                            let p = eval::value(surfs[k], upp[iu], pars[iv])?;
                            if p_int.square_distance(&p) < tol2 {
                                pars[iu] = upp[iu];
                            }
                        }
                    }
                    a_mod = r.d1v.magnitude();
                    if a_mod > precision::confusion() {
                        let tol_v = tol3d / a_mod;
                        if (low[iv] - pars[iv]).abs() < tol_v {
                            let p = eval::value(surfs[k], pars[iu], low[iv])?;
                            if p_int.square_distance(&p) < tol2 {
                                pars[iv] = low[iv];
                            }
                        } else if (upp[iv] - pars[iv]).abs() < tol_v {
                            let p = eval::value(surfs[k], pars[iu], upp[iv])?;
                            if p_int.square_distance(&p) < tol2 {
                                pars[iv] = upp[iv];
                            }
                        }
                    }
                }
                *pnt = pars;
                let mut is_in_domain = true;
                for j in 0..4 {
                    if !is_in_domain {
                        break;
                    }
                    if (pnt[j] - low[j] + precision::p_confusion()) * (pnt[j] - upp[j] - precision::p_confusion()) > 0.0 {
                        is_in_domain = false;
                    }
                }
                if is_in_domain {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// SeekPointOnBoundary(theASurf1, theASurf2, theU1, theV1, theU2, theV2, isTheFirst): finds the
    /// intersection point near (u1, v1, u2, v2) on the boundary and inserts it at the start (or end) of the
    /// line, removing the points that would make a hairpin. True when inserted.
    #[allow(clippy::too_many_arguments)]
    pub fn seek_point_on_boundary(
        &mut self,
        s1: &Surface,
        s2: &Surface,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        is_the_first: bool,
    ) -> Result<bool> {
        let is_ok = false;
        let (low, upp) = borders(s1, s2);
        // Tune the solution tolerance to the size of the objects.
        let res1 = smax(
            precision::p_confusion() / s1.u_resolution(1.0)?,
            precision::p_confusion() / s1.v_resolution(1.0)?,
        );
        let res2 = smax(
            precision::p_confusion() / s2.u_resolution(1.0)?,
            precision::p_confusion() / s2.v_resolution(1.0)?,
        );
        let a_3d_tol = smax(res1, res2);
        let a_tol = smax(precision::confusion(), a_3d_tol);

        let mut pnt = [u1, v1, u2, v2];
        let mut singular_pnt = pnt;
        let mut nb_iter = 20;
        let mut status;
        loop {
            nb_iter -= 1;
            status = self.distance_minimize_by_gradient(s1, s2, &mut pnt, None)?;
            if status && !adjust_to_domain(&mut pnt[..], &low, &upp) {
                break;
            }
            let p2 = eval::value(s2, pnt[2], pnt[3])?;
            let (mut a, mut b) = (pnt[0], pnt[1]);
            status = self.distance_minimize_by_extrema(s1, &p2, &mut a, &mut b, None)?;
            pnt[0] = a;
            pnt[1] = b;
            if status && !adjust_to_domain(&mut pnt[0..2], &low[0..2], &upp[0..2]) {
                break;
            }
            let p1 = eval::value(s1, pnt[0], pnt[1])?;
            let (mut a, mut b) = (pnt[2], pnt[3]);
            status = self.distance_minimize_by_extrema(s2, &p1, &mut a, &mut b, None)?;
            pnt[2] = a;
            pnt[3] = b;
            if status && !adjust_to_domain(&mut pnt[2..4], &low[2..4], &upp[2..4]) {
                break;
            }
            if !(!status && nb_iter > 0) {
                break;
            }
        }

        // Single singular points.
        let singular_status = self.handle_single_singular_point(s1, s2, a_tol, &mut singular_pnt)?;
        if singular_status {
            pnt = singular_pnt;
        }
        if !status && !singular_status {
            return Ok(is_ok);
        }
        let mut ap1 = eval::value(s1, pnt[0], pnt[1])?;
        let mut ap2 = eval::value(s2, pnt[2], pnt[3])?;
        let p_int = Pnt::from_xyz(0.5 * (ap1.xyz() + ap2.xyz()));
        let sq_dist = p_int.square_distance(&ap1);
        if sq_dist > a_tol * a_tol {
            return Ok(is_ok);
        }
        // A true intersection point.
        let mut an_ip = PntOn2S::default();
        an_ip.set_value(&p_int, pnt[0], pnt[1], pnt[2], pnt[3]);

        // Insert it only if the walking line does not then make a hairpin bend (a loop), skipping almost
        // coincident points to measure the turn and removing "middle" points in favour of the boundary point.
        if is_the_first {
            while self.line.nb_points() > 1 {
                let nb_pnts = self.line.nb_points();
                let mut p_ind = 1;
                while p_ind <= nb_pnts {
                    ap1 = *self.line.value(p_ind).value();
                    if ap1.square_distance(&p_int) > precision::square_confusion() {
                        break;
                    }
                    p_ind += 1;
                }
                p_ind += 1;
                while p_ind <= nb_pnts {
                    ap2 = *self.line.value(p_ind).value();
                    if ap1.square_distance(&ap2) > precision::square_confusion() {
                        break;
                    }
                    p_ind += 1;
                }
                if p_ind > nb_pnts {
                    return Ok(is_ok);
                }
                let dir01 = ap1.xyz() - p_int.xyz();
                let dir12 = ap2.xyz() - ap1.xyz();
                if dir01.dot(dir12) > 0.0 {
                    break;
                }
                self.remove_a_point(1);
            }
            ap1 = *self.line.value(1).value();
            if ap1.square_distance(&p_int) <= precision::square_confusion() {
                self.remove_a_point(1);
            }
            self.line.insert_before(1, &an_ip);
            Ok(true)
        } else {
            while self.line.nb_points() > 1 {
                let nb_pnts = self.line.nb_points();
                let mut p_prev = Pnt::default();
                let mut p_curr = Pnt::default();
                let mut p_ind = nb_pnts;
                while p_ind > 0 {
                    p_curr = *self.line.value(p_ind).value();
                    if p_curr.square_distance(&p_int) > precision::square_confusion() {
                        break;
                    }
                    p_ind -= 1;
                }
                p_ind -= 1;
                while p_ind > 0 {
                    p_prev = *self.line.value(p_ind).value();
                    if p_curr.square_distance(&p_prev) > precision::square_confusion() {
                        break;
                    }
                    p_ind -= 1;
                }
                if p_ind < 1 {
                    return Ok(is_ok);
                }
                let dir_pc = p_curr.xyz() - p_prev.xyz();
                let dir_cn = p_int.xyz() - p_curr.xyz();
                if dir_pc.dot(dir_cn) > 0.0 {
                    break;
                }
                self.remove_a_point(nb_pnts);
            }
            let nb_pnts = self.line.nb_points();
            ap1 = *self.line.value(nb_pnts).value();
            if ap1.square_distance(&p_int) <= precision::square_confusion() {
                self.remove_a_point(nb_pnts);
            }
            self.line.add(&an_ip);
            Ok(true)
        }
    }

    /// PutToBoundary(theASurf1, theASurf2): moves the line's ends that are within 1/1000 of the smallest range
    /// of a bound onto it (SeekPointOnBoundary), unless the line runs parallel to that bound.
    pub fn put_to_boundary(&mut self, s1: &Surface, s2: &Surface) -> Result<bool> {
        let tol_min = precision::confusion();
        let mut has_been_added = false;
        let u1b_first = s1.first_u_parameter();
        let u1b_last = s1.last_u_parameter();
        let u2b_first = s2.first_u_parameter();
        let u2b_last = s2.last_u_parameter();
        let v1b_first = s1.first_v_parameter();
        let v1b_last = s1.last_v_parameter();
        let v2b_first = s2.first_v_parameter();
        let v2b_last = s2.last_v_parameter();
        let smin = super::smin;
        let mut tol = 1.0;
        tol = smin(tol, u1b_last - u1b_first);
        tol = smin(tol, u2b_last - u2b_first);
        tol = smin(tol, v1b_last - v1b_first);
        tol = smin(tol, v2b_last - v2b_first) * 1.0e-3;
        if tol <= 2.0 * tol_min {
            return Ok(has_been_added);
        }
        let (is_u1_parallel, is_v1_parallel) = is_parallel(&self.line, true, tol);
        let (is_u2_parallel, is_v2_parallel) = is_parallel(&self.line, false, tol);

        // Moves `x` onto `first` or `last` when it is strictly between tol_min and tol from it.
        let snap = |x: &mut f64, first: f64, last: f64, need: &mut bool| {
            let delta = *x - first;
            if tol_min < delta && delta < tol {
                *x = first;
                *need = true;
            } else {
                let delta = last - *x;
                if tol_min < delta && delta < tol {
                    *x = last;
                    *need = true;
                }
            }
        };
        for is_first in [true, false] {
            let mut is_need_adding = false;
            let idx = if is_first { 1 } else { self.line.nb_points() };
            let (mut u1, mut v1, mut u2, mut v2) = self.line.value(idx).parameters();
            if !is_v1_parallel {
                snap(&mut u1, u1b_first, u1b_last, &mut is_need_adding);
            }
            if !is_v2_parallel {
                snap(&mut u2, u2b_first, u2b_last, &mut is_need_adding);
            }
            if !is_u1_parallel {
                snap(&mut v1, v1b_first, v1b_last, &mut is_need_adding);
            }
            if !is_u2_parallel {
                snap(&mut v2, v2b_first, v2b_last, &mut is_need_adding);
            }
            if is_need_adding {
                has_been_added = self.seek_point_on_boundary(s1, s2, u1, v1, u2, v2, is_first)?;
            }
        }
        Ok(has_been_added)
    }

    /// SeekAdditionalPoints(theASurf1, theASurf2, theMinNbPoints): inserts exact intersection points between
    /// neighbours until the line has `min_nb_points` points (or no more can be found). True when one was added
    /// (or the line already had more than `min_nb_points`).
    pub fn seek_additional_points(&mut self, s1: &Surface, s2: &Surface, min_nb_points: i32) -> Result<bool> {
        let tol = 1.0e-14;
        let mut nb_points = self.line.nb_points();
        if nb_points > min_nb_points {
            return Ok(true);
        }
        let u1b_first = s1.first_u_parameter();
        let u1b_last = s1.last_u_parameter();
        let u2b_first = s2.first_u_parameter();
        let u2b_last = s2.last_u_parameter();
        let v1b_first = s1.first_v_parameter();
        let v1b_last = s1.last_v_parameter();
        let v2b_first = s2.first_v_parameter();
        let v2b_last = s2.last_v_parameter();
        let mut is_precise = false;
        let mut pnt = [0.0f64; 4];
        let mut nb_points_prev = 0;
        while nb_points < min_nb_points && nb_points != nb_points_prev {
            nb_points_prev = nb_points;
            let mut fp = 1;
            let mut lp;
            while fp < nb_points {
                lp = fp + 1;
                let (u1f, v1f, u2f, v2f) = self.line.value(fp).parameters();
                let (u1l, v1l, u2l, v2l) = self.line.value(lp).parameters();
                pnt[0] = 0.5 * (u1f + u1l);
                if pnt[0] < u1b_first {
                    pnt[0] = u1b_first;
                }
                if pnt[0] > u1b_last {
                    pnt[0] = u1b_last;
                }
                pnt[1] = 0.5 * (v1f + v1l);
                if pnt[1] < v1b_first {
                    pnt[1] = v1b_first;
                }
                if pnt[1] > v1b_last {
                    pnt[1] = v1b_last;
                }
                pnt[2] = 0.5 * (u2f + u2l);
                if pnt[2] < u2b_first {
                    pnt[2] = u2b_first;
                }
                if pnt[2] > u2b_last {
                    pnt[2] = u2b_last;
                }
                pnt[3] = 0.5 * (v2f + v2l);
                if pnt[3] < v2b_first {
                    pnt[3] = v2b_first;
                }
                if pnt[3] > v2b_last {
                    pnt[3] = v2b_last;
                }
                let mut status;
                let mut nb_iter = 5;
                loop {
                    status = self.distance_minimize_by_gradient(s1, s2, &mut pnt, None)?;
                    if status {
                        break;
                    }
                    let p2 = eval::value(s2, pnt[2], pnt[3])?;
                    let (mut a, mut b) = (pnt[0], pnt[1]);
                    status = self.distance_minimize_by_extrema(s1, &p2, &mut a, &mut b, None)?;
                    pnt[0] = a;
                    pnt[1] = b;
                    if status {
                        break;
                    }
                    let p1 = eval::value(s1, pnt[0], pnt[1])?;
                    let (mut a, mut b) = (pnt[2], pnt[3]);
                    status = self.distance_minimize_by_extrema(s2, &p1, &mut a, &mut b, None)?;
                    pnt[2] = a;
                    pnt[3] = b;
                    if status {
                        break;
                    }
                    nb_iter -= 1;
                    if nb_iter <= 0 {
                        break;
                    }
                }
                if status {
                    let ap1 = eval::value(s1, pnt[0], pnt[1])?;
                    let ap2 = eval::value(s2, pnt[2], pnt[3])?;
                    let p_int = Pnt::from_xyz(0.5 * (ap1.xyz() + ap2.xyz()));
                    let sq_dist1 = p_int.square_distance(&ap1);
                    let sq_dist2 = p_int.square_distance(&ap2);
                    if sq_dist1 < tol && sq_dist2 < tol {
                        let mut an_ip = PntOn2S::default();
                        an_ip.set_value(&p_int, pnt[0], pnt[1], pnt[2], pnt[3]);
                        self.line.insert_before(lp, &an_ip);
                        is_precise = true;
                        nb_points += 1;
                        if nb_points >= min_nb_points {
                            break;
                        }
                    } else {
                        lp -= 1;
                    }
                }
                fp = lp + 1;
            }
        }
        Ok(is_precise)
    }
}
