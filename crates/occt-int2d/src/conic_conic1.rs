//! IntCurve_IntConicConic_1.cxx: the closed-form intersections line/line, line/circle, circle/circle and
//! line/ellipse, with their geometric helpers (CircleCircleGeometricIntersection, LineCircleGeometric...,
//! LineLineGeometricIntersection, ProjectOn..., DomainIntersection, FindPositionLL, computeIntPoint,
//! CheckLLCoincidence, SegmentToPoint) and the private Extrema_ExtElC2d(Lin2d, Elips2d) it calls.

use crate::conic_conic::IntConicConic;
use crate::error::Result;
use crate::intres2d::{
    Domain, IntersectionPoint, IntersectionSegment, Position, Situation, Transition, TypeTrans,
};
use crate::tool::{
    determine_position, determine_transition_lc, normalize_on_circle_domain, Interval, PeriodicInterval, PIPPI,
    RESOLUTION,
};
use occt_gp::elclib;
use occt_gp::precision;
use occt_gp::{Circ2d, Dir2d, Elips2d, Lin2d, Pnt2d, Trsf2d, Vec2d, XY};
use occt_math::poly::epsilon;
use std::f64::consts::PI;

/// `TOLERANCE_ANGULAIRE` of IntCurve_IntConicConic_1.cxx.
const TOLERANCE_ANGULAIRE: f64 = 1.0e-15;
const PI_SUR_2: f64 = 0.5 * PI;

#[allow(clippy::too_many_arguments)]
fn project_on_c2_and_intersect_with_c2_domain(
    circle1: &Circ2d,
    circle2: &Circ2d,
    c1_domain_and_res: &PeriodicInterval,
    domain_c2: &PeriodicInterval,
    solution_c1: &mut [PeriodicInterval; 4],
    solution_c2: &mut [PeriodicInterval; 4],
    nb_sol_total: &mut usize,
    ident_circles: bool,
) {
    if c1_domain_and_res.is_null() {
        return;
    }
    let mut c2inf = elclib::circle_parameter_2d(
        circle2.axis(),
        &elclib::circle_value_2d(c1_domain_and_res.binf, circle1.axis(), circle1.radius()),
    );
    let mut c2sup = elclib::circle_parameter_2d(
        circle2.axis(),
        &elclib::circle_value_2d(c1_domain_and_res.bsup, circle1.axis(), circle1.radius()),
    );
    let mut c2inter = PeriodicInterval::new(c2inf, c2sup);
    if !ident_circles {
        if c2inter.length() > PI {
            c2inter.complement();
        }
    } else {
        if c2sup <= c2inf {
            c2sup += PIPPI;
        }
        if c2inf >= PIPPI {
            c2sup -= PIPPI;
            c2inf -= PIPPI;
        }
        c2inter.binf = c2inf;
        c2inter.bsup = c2sup;
        c2inter.bsup = c2inf + c1_domain_and_res.bsup - c1_domain_and_res.binf;
    }
    for i in 0..2 {
        let r = if i == 0 {
            domain_c2.first_intersection(&mut c2inter)
        } else {
            domain_c2.second_intersection(&c2inter)
        };
        if !r.is_null() {
            let c1inf = elclib::circle_parameter_2d(
                circle1.axis(),
                &elclib::circle_value_2d(r.binf, circle2.axis(), circle2.radius()),
            );
            let c1sup = elclib::circle_parameter_2d(
                circle1.axis(),
                &elclib::circle_value_2d(r.bsup, circle2.axis(), circle2.radius()),
            );
            let s = &mut solution_c1[*nb_sol_total];
            *s = PeriodicInterval::new(c1inf, c1sup);
            if !ident_circles {
                if s.length() > PI {
                    s.complement();
                }
            } else {
                if s.bsup <= s.binf {
                    s.bsup += PIPPI;
                }
                if s.binf >= PIPPI {
                    s.binf -= PIPPI;
                    s.bsup -= PIPPI;
                }
            }
            solution_c2[*nb_sol_total] = r;
            *nb_sol_total += 1;
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn circle_circle_geometric_intersection(
    c1: &Circ2d,
    c2: &Circ2d,
    tol: f64,
    tol_tang: f64,
    c1_res1: &mut PeriodicInterval,
    c1_res2: &mut PeriodicInterval,
    nbsol: &mut i32,
) -> Result<()> {
    let (mut c1_binf1, mut c1_bsup1);
    let (mut c1_binf2, mut c1_bsup2) = (0.0, 0.0);
    let d_o1o2 = c1.location().distance(c2.location());
    let r1 = c1.radius();
    let r2 = c2.radius();
    let abs_r1_m_r2 = (r1 - r2).abs();
    if d_o1o2 > (r1 + r2 + tol) {
        if d_o1o2 > (r1 + r2 + tol_tang) {
            *nbsol = 0;
            return Ok(());
        } else {
            c1_binf1 = 0.0;
            c1_bsup1 = 0.0;
            *nbsol = 1;
        }
    } else if d_o1o2 <= tol && abs_r1_m_r2 <= tol {
        *nbsol = 3;
        return Ok(());
    } else {
        let r1p_r2 = r1 + r2;
        let r1p_tol = r1 + tol;
        let r1m_tol = r1 - tol;
        let r2r2 = r2 * r2;
        let r1p_tol2 = r1p_tol * r1p_tol;
        let r1m_tol2 = r1m_tol * r1m_tol;
        let d2 = d_o1o2 * d_o1o2;
        let mut d_alpha1;
        if d_o1o2 > r1p_r2 - tol {
            let dx = (r1p_tol2 + d2 - r2r2) / (d_o1o2 + d_o1o2);
            let mut dy = r1p_tol2 - dx * dx;
            dy = if dy >= 0.0 { dy.sqrt() } else { 0.0 };
            d_alpha1 = dy.atan2(dx);
            c1_binf1 = -d_alpha1;
            c1_bsup1 = d_alpha1;
            *nbsol = 1;
        } else if d_o1o2 > abs_r1_m_r2 - tol {
            let mut dx = (r1p_tol2 + d2 - r2r2) / (d_o1o2 + d_o1o2);
            let mut dy = r1p_tol2 - dx * dx;
            dy = if dy >= 0.0 { dy.sqrt() } else { 0.0 };
            d_alpha1 = dy.atan2(dx);
            c1_binf1 = -d_alpha1;
            c1_bsup2 = d_alpha1;
            dx = (r1m_tol2 + d2 - r2r2) / (d_o1o2 + d_o1o2);
            dy = r1m_tol2 - dx * dx;
            dy = if dy >= 0.0 { dy.sqrt() } else { 0.0 };
            d_alpha1 = dy.atan2(dx);
            c1_binf2 = d_alpha1;
            c1_bsup1 = -d_alpha1;
            *nbsol = 2;
            if dy == 0.0 {
                c1_bsup1 = c1_bsup2;
                *nbsol = 1;
            } else {
                if c1_binf1 > c1_bsup1 {
                    std::mem::swap(&mut c1_binf1, &mut c1_bsup1);
                }
                if c1_binf2 > c1_bsup2 {
                    std::mem::swap(&mut c1_binf2, &mut c1_bsup2);
                }
                if ((c1_binf1 <= c1_bsup2) && (c1_binf1 >= c1_binf2))
                    || ((c1_bsup1 <= c1_bsup2) && (c1_bsup1 >= c1_binf2))
                {
                    if c1_binf1 > c1_binf2 {
                        c1_binf1 = c1_binf2;
                    }
                    if c1_binf1 > c1_bsup2 {
                        c1_binf1 = c1_bsup2;
                    }
                    if c1_bsup1 < c1_binf2 {
                        c1_bsup1 = c1_binf2;
                    }
                    if c1_bsup1 < c1_bsup2 {
                        c1_bsup1 = c1_bsup2;
                    }
                    *nbsol = 1;
                }
            }
        } else if (d_o1o2 > abs_r1_m_r2 - tol_tang) && (abs_r1_m_r2 - tol_tang) > 0.0 {
            c1_binf1 = 0.0;
            c1_bsup1 = 0.0;
            *nbsol = 1;
        } else {
            *nbsol = 0;
            return Ok(());
        }
    }
    let axe1 = Vec2d::from_dir(c1.x_axis().direction());
    let axe_o1o2 = Vec2d::from_points(c1.location(), c2.location());
    let mut d_angle1 = if axe_o1o2.magnitude() <= RESOLUTION {
        axe1.angle(&Vec2d::from_dir(c2.x_axis().direction()))?
    } else {
        axe1.angle(&axe_o1o2)?
    };
    if !c1.is_direct() {
        d_angle1 = -d_angle1;
    }
    c1_binf1 += d_angle1;
    c1_bsup1 += d_angle1;
    c1_res1.set_values(c1_binf1, c1_bsup1);
    if c1_res1.length() > PI {
        c1_res1.complement();
    }
    if *nbsol == 2 {
        c1_binf2 += d_angle1;
        c1_bsup2 += d_angle1;
        c1_res2.set_values(c1_binf2, c1_bsup2);
        if c1_res2.length() > PI {
            c1_res2.complement();
        }
    } else {
        c1_res2.set_null();
    }
    Ok(())
}

/// The line part of ProjectOnLAndIntersectWithLDomain (circle and ellipse variants): `value` maps a conic
/// parameter to a point.
#[allow(clippy::too_many_arguments)]
fn project_on_l_and_intersect_with_l_domain(
    value: &dyn Fn(f64) -> Pnt2d,
    line: &Lin2d,
    c_domain_and_res: &PeriodicInterval,
    l_domain: &Interval,
    conic_solution: &mut [PeriodicInterval; 4],
    line_solution: &mut [Interval; 4],
    nb_sol_total: &mut usize,
    ref_line_domain: &Domain,
) {
    if c_domain_and_res.is_null() {
        return;
    }
    let mut linf = elclib::parameter_lin2d(line, &value(c_domain_and_res.binf));
    let mut lsup = elclib::parameter_lin2d(line, &value(c_domain_and_res.bsup));
    let linter = Interval::new(linf, lsup);
    let mut l_inter_and_domain = l_domain.intersection_with_bounded(&linter);
    if !l_inter_and_domain.is_null {
        let dom_linf =
            if ref_line_domain.has_first_point() { ref_line_domain.fp() } else { -precision::infinite() };
        let dom_lsup =
            if ref_line_domain.has_last_point() { ref_line_domain.lp() } else { precision::infinite() };
        linf = l_inter_and_domain.binf;
        lsup = l_inter_and_domain.bsup;
        if linf < dom_linf {
            linf = dom_linf;
        }
        if lsup < dom_linf {
            lsup = dom_linf;
        }
        if linf > dom_lsup {
            linf = dom_lsup;
        }
        if lsup > dom_lsup {
            lsup = dom_lsup;
        }
        l_inter_and_domain.binf = linf;
        l_inter_and_domain.bsup = lsup;
        let cinf = c_domain_and_res.binf;
        let csup = c_domain_and_res.bsup;
        let s = &mut conic_solution[*nb_sol_total];
        *s = PeriodicInterval::new(cinf, csup);
        if s.length() > PI {
            s.complement();
        }
        line_solution[*nb_sol_total] = l_inter_and_domain;
        *nb_sol_total += 1;
    }
}

#[allow(clippy::too_many_arguments)]
fn line_circle_geometric_intersection(
    line: &Lin2d,
    circle: &Circ2d,
    tol: f64,
    tol_tang: f64,
    cint1: &mut PeriodicInterval,
    cint2: &mut PeriodicInterval,
    nbsol: &mut i32,
) {
    let d_o1o2 = line.distance(circle.location());
    let r = circle.radius();
    let rm_tol = r - tol;
    let (mut binf1, mut bsup1);
    let (mut binf2, mut bsup2) = (0.0, 0.0);
    if d_o1o2 > (r + tol) {
        if d_o1o2 > (r + tol_tang) {
            *nbsol = 0;
            return;
        } else {
            binf1 = 0.0;
            bsup1 = 0.0;
            *nbsol = 1;
        }
    } else {
        let mut b2sol = false;
        if r > d_o1o2 + tol_tang {
            let a_tol2 = tol * tol;
            let a_x2 = 4.0 * (r * r - d_o1o2 * d_o1o2);
            if a_x2 > a_tol2 {
                b2sol = !b2sol;
            }
        }
        let mut d_alpha1;
        if d_o1o2 > rm_tol && !b2sol {
            let dx = d_o1o2;
            let mut dy = 0.0f64;
            dy = if dy >= 0.0 { dy.sqrt() } else { 0.0 };
            d_alpha1 = dy.atan2(dx);
            binf1 = -d_alpha1;
            bsup1 = d_alpha1;
            *nbsol = 1;
        } else {
            let dx = d_o1o2;
            let mut dy = r * r - dx * dx;
            dy = if dy >= 0.0 { dy.sqrt() } else { 0.0 };
            d_alpha1 = dy.atan2(dx);
            binf1 = -d_alpha1;
            bsup2 = d_alpha1;
            dy = r * r - dx * dx;
            dy = if dy >= 0.0 { dy.sqrt() } else { 0.0 };
            d_alpha1 = dy.atan2(dx);
            binf2 = d_alpha1;
            bsup1 = -d_alpha1;
            if (d_alpha1 * r) < tol.max(tol_tang) {
                bsup1 = bsup2;
                *nbsol = 1;
            } else {
                *nbsol = 2;
            }
        }
    }
    let mut d_angle1 = circle.x_axis().direction().angle(line.direction());
    let (a, b, c) = line.coefficients();
    let d = a * circle.location().x() + b * circle.location().y() + c;
    if d > 0.0 {
        d_angle1 += PI_SUR_2;
    } else {
        d_angle1 -= PI_SUR_2;
    }
    if d_angle1 < 0.0 {
        d_angle1 += PIPPI;
    } else if d_angle1 > PIPPI {
        d_angle1 -= PIPPI;
    }
    binf1 += d_angle1;
    bsup1 += d_angle1;
    if !circle.is_direct() {
        std::mem::swap(&mut binf1, &mut bsup1);
        binf1 = -binf1;
        bsup1 = -bsup1;
    }
    cint1.set_values(binf1, bsup1);
    if cint1.length() > PI {
        cint1.complement();
    }
    if *nbsol == 2 {
        binf2 += d_angle1;
        bsup2 += d_angle1;
        if !circle.is_direct() {
            std::mem::swap(&mut binf2, &mut bsup2);
            binf2 = -binf2;
            bsup2 = -bsup2;
        }
        cint2.set_values(binf2, bsup2);
        if cint2.length() > PI {
            cint2.complement();
        }
    } else if cint1.bsup > PIPPI && cint1.binf < PIPPI {
        *nbsol = 2;
        binf2 = cint1.binf;
        bsup2 = PIPPI;
        binf1 = 0.0;
        cint1.set_values(binf1, cint1.bsup - PIPPI);
        if cint1.length() > PI {
            cint1.complement();
        }
        cint2.set_values(binf2, bsup2);
        if cint2.length() > PI {
            cint2.complement();
        }
    }
}

/// DomainIntersection: returns (Res1inf, Res1sup, PosInf, PosSup); an empty result is Res1inf > Res1sup.
fn domain_intersection(
    domain: &Domain,
    u1inf: f64,
    u1sup: f64,
    pos_inf: &mut Position,
    pos_sup: &mut Position,
) -> (f64, f64) {
    let mut res1inf;
    let mut res1sup;
    if domain.has_first_point() {
        if u1sup < (domain.fp() - domain.ft()) {
            return (1.0, -1.0);
        }
        if u1inf > (domain.fp() + domain.ft()) {
            res1inf = u1inf;
            *pos_inf = Position::Middle;
        } else {
            res1inf = domain.fp();
            *pos_inf = Position::Head;
        }
    } else {
        res1inf = u1inf;
        *pos_inf = Position::Middle;
    }
    if domain.has_last_point() {
        if u1inf > (domain.lp() + domain.lt()) {
            return (1.0, -1.0);
        }
        if u1sup < (domain.lp() - domain.lt()) {
            res1sup = u1sup;
            *pos_sup = Position::Middle;
        } else {
            res1sup = domain.lp();
            *pos_sup = Position::End;
        }
    } else {
        res1sup = u1sup;
        *pos_sup = Position::Middle;
    }
    if res1inf > res1sup {
        if *pos_sup == Position::Middle {
            res1sup = res1inf;
        } else {
            res1inf = res1sup;
        }
    }
    (res1inf, res1sup)
}

/// LineLineGeometricIntersection: (U1, U2, SinDemiAngle, nbsol).
fn line_line_geometric_intersection(
    l1: &Lin2d,
    l2: &Lin2d,
    tol: f64,
    u1: &mut f64,
    u2: &mut f64,
    sin_demi_angle: &mut f64,
) -> i32 {
    let u1x = l1.direction().x();
    let u1y = l1.direction().y();
    let u2x = l2.direction().x();
    let u2y = l2.direction().y();
    let uo21x = l2.location().x() - l1.location().x();
    let uo21y = l2.location().y() - l1.location().y();
    let mut d = u1y * u2x - u1x * u2y;
    if d.abs() < TOLERANCE_ANGULAIRE {
        d = u1y * uo21x - u1x * uo21y;
        if d.abs() <= tol {
            2
        } else {
            0
        }
    } else {
        *u1 = (uo21y * u2x - uo21x * u2y) / d;
        *u2 = (uo21y * u1x - uo21x * u1y) / d;
        if d < 0.0 {
            d = -d;
        }
        if d > 1.0 {
            d = 1.0;
        }
        *sin_demi_angle = occt_libm::sin(0.5 * d.asin());
        1
    }
}

/// FindPositionLL: snaps Param to a domain end within its tolerance.
fn find_position_ll(param: &mut f64, domain: &Domain) -> Position {
    let mut a_d_par = precision::infinite();
    let mut a_pos = Position::Middle;
    let mut a_res_par = *param;
    if domain.has_first_point() {
        a_d_par = (*param - domain.fp()).abs();
        if a_d_par <= domain.ft() {
            a_res_par = domain.fp();
            a_pos = Position::Head;
        }
    }
    if domain.has_last_point() {
        let a_d2 = (*param - domain.lp()).abs();
        if a_d2 <= domain.lt() && (a_pos == Position::Middle || a_d2 < a_d_par) {
            a_res_par = domain.lp();
            a_pos = Position::End;
        }
    }
    *param = a_res_par;
    a_pos
}

#[inline]
fn get_domain_parameters(d: &Domain) -> (f64, f64, f64, f64) {
    (
        if d.has_first_point() { d.fp() } else { -precision::infinite() },
        if d.has_last_point() { d.lp() } else { precision::infinite() },
        if d.has_first_point() { d.ft() } else { 0.0 },
        if d.has_last_point() { d.lt() } else { 0.0 },
    )
}

#[allow(clippy::too_many_arguments)]
fn compute_int_point(
    cur_domain: &Domain,
    domain_other: &Domain,
    cur_lin: &Lin2d,
    other_lin: &Lin2d,
    cos_t1t2: f64,
    par_cur: f64,
    par_other: f64,
    res_inf: f64,
    res_sup: &mut f64,
    num: i32,
    cur_trans: TypeTrans,
    new_point: &mut IntersectionPoint,
) -> bool {
    if (*res_sup - par_cur).abs() > (res_inf - par_cur).abs() {
        *res_sup = res_inf;
    }
    let mut a_res2 = par_other + (*res_sup - par_cur) * cos_t1t2;
    let (a_first2, a_last2, a_tol21, a_tol22) = get_domain_parameters(domain_other);
    if a_res2 < a_first2 - a_tol21 || a_res2 > a_last2 + a_tol22 {
        return false;
    }
    let mut a_t1 = Transition::default();
    let mut a_t2 = Transition::default();
    let a_pos1a = find_position_ll(res_sup, cur_domain);
    let a_pos2a = find_position_ll(&mut a_res2, domain_other);
    let other_trans = match cur_trans {
        TypeTrans::Out => TypeTrans::In,
        TypeTrans::In => TypeTrans::Out,
        _ => TypeTrans::Undecided,
    };
    if cur_trans != TypeTrans::Undecided {
        a_t1.set_value(false, a_pos1a, cur_trans);
        a_t2.set_value(false, a_pos2a, other_trans);
    } else {
        let opp = cos_t1t2 < 0.0;
        a_t1.set_value_touch(false, a_pos1a, Situation::Unknown, opp);
        a_t2.set_value_touch(false, a_pos2a, Situation::Unknown, opp);
    }
    let mut a_res_u1 = par_cur;
    let mut a_res_u2 = par_other;
    let (a_first1, a_last1, a_tol11, a_tol12) = get_domain_parameters(cur_domain);
    let is_inside1 = par_cur >= a_first1 && par_cur <= a_last1;
    let is_inside2 = par_other >= a_first2 && par_other <= a_last2;
    if !is_inside1 || !is_inside2 {
        if is_inside1 {
            let pt1 = elclib::value_lin2d(a_res2, other_lin);
            a_res_u2 = a_res2;
            let a_par1 = elclib::parameter_lin2d(cur_lin, &pt1);
            a_res_u1 = if a_par1 >= a_first1 && a_par1 <= a_last1 { a_par1 } else { *res_sup };
        } else if is_inside2 {
            let a_pt1 = elclib::value_lin2d(*res_sup, cur_lin);
            a_res_u1 = *res_sup;
            let a_par2 = elclib::parameter_lin2d(other_lin, &a_pt1);
            a_res_u2 = if a_par2 >= a_first2 && a_par2 <= a_last2 { a_par2 } else { a_res2 };
        } else {
            if par_cur < a_first1 - a_tol11
                || par_cur > a_last1 + a_tol12
                || par_other < a_first2 - a_tol21
                || par_other > a_last2 + a_tol22
            {
                return false;
            }
            a_res_u1 = *res_sup;
            a_res_u2 = a_res2;
        }
    }
    let xy = elclib::value_lin2d(a_res_u1, cur_lin).xy().added(elclib::value_lin2d(a_res_u2, other_lin).xy());
    let a_pres = Pnt2d(xy.multiplied(0.5));
    if num == 1 {
        new_point.set_values(a_pres, a_res_u1, a_res_u2, a_t1, a_t2, false);
    } else {
        new_point.set_values(a_pres, a_res_u2, a_res_u1, a_t2, a_t1, false);
    }
    true
}

fn check_ll_coincidence(l1: &Lin2d, l2: &Lin2d, d1: &Domain, d2: &Domain, tol: f64) -> bool {
    let is_first1 = d1.has_first_point() && l2.distance(d1.fpt()) < tol;
    let is_last1 = d1.has_last_point() && l2.distance(d1.lpt()) < tol;
    if is_first1 && is_last1 {
        return true;
    }
    let is_first2 = d2.has_first_point() && l1.distance(d2.fpt()) < tol;
    let is_last2 = d2.has_last_point() && l1.distance(d2.lpt()) < tol;
    is_first2 && is_last2
}

fn segment_to_point(
    pa: &IntersectionPoint,
    t1a: &Transition,
    t2a: &Transition,
    pb: &IntersectionPoint,
    t1b: &Transition,
    t2b: &Transition,
) -> IntersectionPoint {
    if t1b.position_on_curve() == Position::Middle && t2b.position_on_curve() == Position::Middle {
        return *pa;
    }
    if t1a.position_on_curve() == Position::Middle && t2a.position_on_curve() == Position::Middle {
        return *pb;
    }
    let mut t1 = *t1a;
    let mut t2 = *t2a;
    let mut u1 = pa.param_on_first();
    let mut u2 = pa.param_on_second();
    if t1.position_on_curve() == Position::Middle {
        t1.set_position(t1b.position_on_curve());
        u1 = pb.param_on_first();
    }
    if t2.position_on_curve() == Position::Middle {
        t2.set_position(t2b.position_on_curve());
        u2 = pb.param_on_second();
    }
    IntersectionPoint::new(*pa.value(), u1, u2, t1, t2, false)
}

/// Sets T1/T2 from the sign of the tangents' cross product (the block repeated through Perform(Lin, Lin)).
#[inline]
fn set_ll_trans(
    prod_vect_tan: f64,
    is_opposite: bool,
    t1: &mut Transition,
    pos1: Position,
    t2: &mut Transition,
    pos2: Position,
) {
    if prod_vect_tan >= TOLERANCE_ANGULAIRE {
        t1.set_value(false, pos1, TypeTrans::Out);
        t2.set_value(false, pos2, TypeTrans::In);
    } else if prod_vect_tan <= -TOLERANCE_ANGULAIRE {
        t1.set_value(false, pos1, TypeTrans::In);
        t2.set_value(false, pos2, TypeTrans::Out);
    } else {
        t1.set_value_touch(false, pos1, Situation::Unknown, is_opposite);
        t2.set_value_touch(false, pos2, Situation::Unknown, is_opposite);
    }
}

/// Extrema_ExtElC2d(gp_Lin2d, gp_Elips2d): the two extrema between a line and an ellipse
/// (returns [(SquareDistance, ParamOnEllipse); 2]).
fn ext_lin_elips(c1: &Lin2d, c2: &Elips2d) -> [(f64, f64); 2] {
    let d = *c1.direction();
    let x2 = *c2.x_axis().direction();
    let y2 = *c2.y_axis().direction();
    let dx = d.dot(&x2);
    let dy = d.dot(&y2);
    let (r1, r2) = (c2.major_radius(), c2.minor_radius());
    let o1 = *c1.location();
    let mut teta = [0.0f64; 2];
    if dy.abs() <= precision::REAL_EPSILON {
        teta[0] = PI / 2.0;
    } else {
        teta[0] = (-dx * r2 / (dy * r1)).atan();
    }
    teta[1] = teta[0] + PI;
    if teta[0] < 0.0 {
        teta[0] += 2.0 * PI;
    }
    let mut out = [(0.0, 0.0); 2];
    for k in 0..2 {
        let p2 = elclib::value_elips2d(teta[k], c2);
        let u1 = Vec2d::from_points(&o1, &p2).dot(&Vec2d::from_dir(&d));
        let p1 = elclib::value_lin2d(u1, c1);
        out[k] = (p1.square_distance(&p2), teta[k]);
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn line_ellipse_geometric_intersection(
    line: &Lin2d,
    ellipse: &Elips2d,
    tol_tang: f64,
    eint1: &mut PeriodicInterval,
    eint2: &mut PeriodicInterval,
    nbsol: &mut i32,
) -> Result<()> {
    let an_el_axis = ellipse.axis();
    let mut a_tr = Trsf2d::new();
    a_tr.set_transformation_to(&an_el_axis.x_axis());
    let a_t_ellipse = ellipse.transformed(&a_tr);
    let a_t_line = line.transformed(&a_tr);
    let a_dy = a_t_line.position().direction().y();
    let is_vert = a_dy.abs() > 1.0 - 2.0 * epsilon(1.0);
    let a = a_t_ellipse.major_radius();
    let b = a_t_ellipse.minor_radius();
    let a2 = a * a;
    let b2 = b * b;
    let mut eps0 = 1.0e-12;
    if b / a < 1.0e-5 {
        eps0 = 1.0e-6;
    }
    let (an_a, mut a_b, mut a_c) = a_t_line.coefficients();
    if is_vert {
        a_c += a_b * a_t_line.position().location().y();
        a_b = 0.0;
    }
    let (x1, y1, x2, y2);
    if a_b.abs() > eps0 {
        let m = -an_a / a_b;
        let m2 = m * m;
        let c = -a_c / a_b;
        let c2 = c * c;
        let mut d = a2 * m2 + b2 - c2;
        if d < 0.0 {
            let ext = ext_lin_elips(&a_t_line, &a_t_ellipse);
            let mut imin = 0usize;
            let mut dmin = precision::REAL_LAST;
            for (i, e) in ext.iter().enumerate() {
                if e.0 < dmin {
                    dmin = e.0;
                    imin = i + 1;
                }
            }
            if imin > 0 && dmin <= tol_tang * tol_tang {
                *nbsol = 1;
                let pe1 = ext[imin - 1].1;
                eint1.set_values(pe1, pe1);
            } else {
                *nbsol = 0;
            }
            return Ok(());
        }
        d = d.sqrt();
        let n = a2 * m2 + b2;
        let k = a * b * d / n;
        let l = -a2 * m * c / n;
        x1 = l + k;
        y1 = m * x1 + c;
        x2 = l - k;
        y2 = m * x2 + c;
        *nbsol = 2;
    } else {
        x1 = -a_c / an_a;
        if x1.abs() > a + tol_tang {
            *nbsol = 0;
            return Ok(());
        } else if x1.abs() >= a - epsilon(1.0 + a) {
            *nbsol = 1;
            y1 = 0.0;
            x2 = 0.0;
            y2 = 0.0;
        } else {
            y1 = b * (1.0 - x1 * x1 / a2).sqrt();
            x2 = x1;
            y2 = -y1;
            *nbsol = 2;
        }
    }
    let a_p1 = Pnt2d::new(x1, y1);
    let a_p2 = Pnt2d::new(x2, y2);
    let mut pe1 = elclib::parameter_elips2d(&a_t_ellipse, &a_p1)?;
    if *nbsol > 1 {
        let mut pe2 = elclib::parameter_elips2d(&a_t_ellipse, &a_p2)?;
        if pe2 < pe1 {
            std::mem::swap(&mut pe1, &mut pe2);
        }
        eint2.set_values(pe2, pe2);
    }
    eint1.set_values(pe1, pe1);
    Ok(())
}

impl IntConicConic {
    /// Perform(Circ2d, Domain, Circ2d, Domain, TolConf, Tol)
    pub fn perform_circ_circ(
        &mut self,
        circle1: &Circ2d,
        domain_circ1: &Domain,
        circle2_in: &Circ2d,
        domain_circ2_in: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        let mut circle2 = *circle2_in;
        let mut domain_circ2 = *domain_circ2_in;
        let mut indirect_circles = false;
        if circle1.is_direct() != circle2_in.is_direct() {
            indirect_circles = true;
            circle2 = circle2_in.reversed();
            domain_circ2.set_values(
                domain_circ2_in.last_point()?,
                PIPPI - domain_circ2_in.last_parameter()?,
                domain_circ2_in.last_tolerance()?,
                domain_circ2_in.first_point()?,
                PIPPI - domain_circ2_in.first_parameter()?,
                domain_circ2_in.first_tolerance()?,
            );
            domain_circ2.set_equivalent_parameters(0.0, PIPPI)?;
        }
        self.base.reset_fields();
        let mut nbsol = 0;
        let mut c1_int1 = PeriodicInterval::default();
        let mut c1_int2 = PeriodicInterval::default();
        circle_circle_geometric_intersection(
            circle1,
            &circle2,
            tol_conf,
            tol,
            &mut c1_int1,
            &mut c1_int2,
            &mut nbsol,
        )?;
        self.base.done = true;
        if nbsol == 0 {
            return Ok(());
        }
        let mut c1_domain = PeriodicInterval::from_domain(domain_circ1);
        let mut deltat = c1_domain.bsup - c1_domain.binf;
        if deltat >= PIPPI {
            deltat = next_after_toward_zero(PIPPI);
        }
        while c1_domain.binf >= PIPPI {
            c1_domain.binf -= PIPPI;
        }
        while c1_domain.binf < 0.0 {
            c1_domain.binf += PIPPI;
        }
        c1_domain.bsup = c1_domain.binf + deltat;
        let mut c2_domain = PeriodicInterval::from_domain(&domain_circ2);
        deltat = c2_domain.bsup - c2_domain.binf;
        if deltat >= PIPPI {
            deltat = next_after_toward_zero(PIPPI);
        }
        while c2_domain.binf >= PIPPI {
            c2_domain.binf -= PIPPI;
        }
        while c2_domain.binf < 0.0 {
            c2_domain.binf += PIPPI;
        }
        c2_domain.bsup = c2_domain.binf + deltat;
        let mut ident_circles = false;
        if nbsol > 2 {
            c1_int1.set_values(0.0, PIPPI);
            c1_int2.set_null();
            ident_circles = true;
        }
        let mut nb_sol_total = 0usize;
        let mut sol_c1 = [PeriodicInterval::default(); 4];
        let mut sol_c2 = [PeriodicInterval::default(); 4];
        let mut ints = vec![&mut c1_int1];
        if nbsol == 2 {
            ints.push(&mut c1_int2);
        }
        for ci in ints {
            let r = c1_domain.first_intersection(ci);
            project_on_c2_and_intersect_with_c2_domain(
                circle1,
                &circle2,
                &r,
                &c2_domain,
                &mut sol_c1,
                &mut sol_c2,
                &mut nb_sol_total,
                ident_circles,
            );
            let r = c1_domain.second_intersection(ci);
            project_on_c2_and_intersect_with_c2_domain(
                circle1,
                &circle2,
                &r,
                &c2_domain,
                &mut sol_c1,
                &mut sol_c2,
                &mut nb_sol_total,
                ident_circles,
            );
        }
        let r1 = circle1.radius();
        let r2 = circle2.radius();
        let mut tol2 = tol + tol;
        if tol < 1e-10 {
            tol2 = 1e-10;
        }
        for i in 0..nb_sol_total {
            if (r1 * sol_c1[i].length()) <= tol2 && (r2 * sol_c2[i].length()) <= tol2 {
                let t = (sol_c1[i].binf + sol_c1[i].bsup) * 0.5;
                sol_c1[i].binf = t;
                sol_c1[i].bsup = t;
                let t = (sol_c2[i].binf + sol_c2[i].bsup) * 0.5;
                sol_c2[i].binf = t;
                sol_c2[i].bsup = t;
            }
        }
        let axis2c1 = *circle1.axis();
        let axis2c2 = *circle2.axis();
        let mut t1a = Transition::default();
        let mut t1b = Transition::default();
        let mut t2a = Transition::default();
        let mut t2b = Transition::default();
        let is_opposite =
            circle1.location().square_distance(circle2.location()) > (r1 * r1 + r2 * r2);
        let (d1f, d1l) = (domain_circ1.first_parameter()?, domain_circ1.last_parameter()?);
        let (d2f, d2l) = (domain_circ2.first_parameter()?, domain_circ2.last_parameter()?);
        for i in 0..nb_sol_total {
            let mut c2inf = if is_opposite { sol_c2[i].bsup } else { sol_c2[i].binf };
            let mut c2sup = if is_opposite { sol_c2[i].binf } else { sol_c2[i].bsup };
            let c1tinf = sol_c1[i].binf;
            let c2tinf = c2inf;
            let mut c1inf = normalize_on_circle_domain(c1tinf, domain_circ1);
            c2inf = normalize_on_circle_domain(c2tinf, &domain_circ2);
            let mut is_out_of_range = false;
            if c1inf < d1f {
                if c1tinf < d1f {
                    c1inf = d1f;
                    is_out_of_range = true;
                } else {
                    c1inf = c1tinf;
                }
            }
            if c1inf > d1l {
                if c1tinf > d1l {
                    c1inf = d1l;
                    is_out_of_range = true;
                } else {
                    c1inf = c1tinf;
                }
            }
            if c2inf < d2f {
                if c2tinf < d2f {
                    c2inf = d2f;
                    is_out_of_range = true;
                } else {
                    c2inf = c2tinf;
                }
            }
            if c2inf > d2l {
                if c2tinf > d2l {
                    c2inf = d2l;
                    is_out_of_range = true;
                } else {
                    c2inf = c2tinf;
                }
            }
            if is_out_of_range {
                let (a_p1, _, _) = elclib::circle_d2_2d(c1inf, &axis2c1, r1);
                let (a_p2, _, _) = elclib::circle_d2_2d(c2inf, &axis2c2, r2);
                if a_p1.square_distance(&a_p2) > tol2 * tol2 {
                    continue;
                }
            }
            let (p1a, mut tan1, norm1) = elclib::circle_d2_2d(c1inf, &axis2c1, r1);
            let (p2a, mut tan2, norm2) = elclib::circle_d2_2d(c2inf, &axis2c2, r2);
            let has_seg = (sol_c1[i].length() > 0.0) || (sol_c2[i].length() > 0.0);
            if indirect_circles {
                tan2.reverse();
                let pos1a = determine_position(domain_circ1, &p1a, c1inf);
                let pos2a = determine_position(domain_circ2_in, &p2a, PIPPI - c2inf);
                determine_transition_lc(pos1a, &mut tan1, &norm1, &mut t1a, pos2a, &mut tan2, &norm2, &mut t2a);
                let new_point1 = IntersectionPoint::new(p1a, c1inf, PIPPI - c2inf, t1a, t2a, false);
                if has_seg {
                    let mut c1sup = normalize_on_circle_domain(sol_c1[i].bsup, domain_circ1);
                    if c1sup < c1inf {
                        c1sup += PIPPI;
                    }
                    c2sup = normalize_on_circle_domain(c2sup, &domain_circ2);
                    let (p1b, mut tan1, norm1) = elclib::circle_d2_2d(c1sup, &axis2c1, r1);
                    let (p2b, mut tan2, norm2) = elclib::circle_d2_2d(c2sup, &axis2c2, r2);
                    tan2.reverse();
                    let pos1b = determine_position(domain_circ1, &p1b, c1sup);
                    let pos2b = determine_position(domain_circ2_in, &p2b, PIPPI - c2sup);
                    determine_transition_lc(
                        pos1b, &mut tan1, &norm1, &mut t1b, pos2b, &mut tan2, &norm2, &mut t2b,
                    );
                    if is_opposite {
                        if nbsol != 3 && c2inf < c2sup {
                            c2inf += PIPPI;
                        }
                    } else if nbsol != 3 && c2sup < c2inf {
                        c2sup += PIPPI;
                    }
                    let _ = c2inf;
                    let new_point2 = IntersectionPoint::new(p1b, c1sup, PIPPI - c2sup, t1b, t2b, false);
                    self.base.append_segment(IntersectionSegment::new(new_point1, new_point2, !is_opposite, false));
                } else {
                    self.base.append_point(new_point1);
                }
            } else {
                let pos1a = determine_position(domain_circ1, &p1a, c1inf);
                let pos2a = determine_position(&domain_circ2, &p2a, c2inf);
                determine_transition_lc(pos1a, &mut tan1, &norm1, &mut t1a, pos2a, &mut tan2, &norm2, &mut t2a);
                let new_point1 = IntersectionPoint::new(p1a, c1inf, c2inf, t1a, t2a, false);
                if has_seg {
                    let mut c1sup = normalize_on_circle_domain(sol_c1[i].bsup, domain_circ1);
                    if c1sup < c1inf {
                        c1sup += PIPPI;
                    }
                    c2sup = normalize_on_circle_domain(c2sup, &domain_circ2);
                    let (p1b, mut tan1, norm1) = elclib::circle_d2_2d(c1sup, &axis2c1, r1);
                    let (p2b, mut tan2, norm2) = elclib::circle_d2_2d(c2sup, &axis2c2, r2);
                    let pos1b = determine_position(domain_circ1, &p1b, c1sup);
                    let pos2b = determine_position(&domain_circ2, &p2b, c2sup);
                    determine_transition_lc(
                        pos1b, &mut tan1, &norm1, &mut t1b, pos2b, &mut tan2, &norm2, &mut t2b,
                    );
                    if is_opposite {
                        if c2inf < c2sup {
                            c2inf += PIPPI;
                        }
                    } else if c2sup < c2inf {
                        c2sup += PIPPI;
                    }
                    let _ = c2inf;
                    let new_point2 = IntersectionPoint::new(p1b, c1sup, c2sup, t1b, t2b, false);
                    self.base.append_segment(IntersectionSegment::new(new_point1, new_point2, is_opposite, false));
                } else {
                    self.base.append_point(new_point1);
                }
            }
        }
        Ok(())
    }

    /// Perform(Lin2d, Domain, Lin2d, Domain, TolConf, Tol)
    pub fn perform_lin_lin(
        &mut self,
        l1: &Lin2d,
        domain1: &Domain,
        l2: &Lin2d,
        domain2: &Domain,
        _tol_conf: f64,
        tol_r: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let (mut u1, mut u2) = (0.0, 0.0);
        let mut pt_seg1 = IntersectionPoint::default();
        let mut pt_seg2 = IntersectionPoint::default();
        let mut a_half_sin = 0.0;
        let mut tol = tol_r;
        if tol < precision::p_confusion() {
            tol = precision::p_confusion();
        }
        let mut nbsol = line_line_geometric_intersection(l1, l2, tol, &mut u1, &mut u2, &mut a_half_sin);
        let tan1 = Vec2d::from_dir(l1.direction());
        let tan2 = Vec2d::from_dir(l2.direction());
        let a_cos_t1t2 = tan1.dot(&tan2);
        let is_opposite = a_cos_t1t2 < 0.0;
        self.base.done = true;
        if nbsol == 1 && check_ll_coincidence(l1, l2, domain1, domain2, tol) {
            nbsol = 2;
        }
        if nbsol == 1 {
            let mut pos1a = Position::Middle;
            let mut pos1b = Position::Middle;
            let mut pos2a = Position::Middle;
            let mut pos2b = Position::Middle;
            let d = 0.5 * tol / a_half_sin;
            let mut u1inf = u1 - d;
            let mut u1sup = u1 + d;
            let u1m_u2 = u1 - u2;
            let u1p_u2 = u1 + u2;
            if domain1.has_first_point() && l2.distance(domain1.fpt()) < domain1.ft() {
                if u1inf > domain1.fp() {
                    u1inf = domain1.fp();
                }
                if u1sup < domain1.fp() {
                    u1sup = domain1.fp();
                }
            }
            if domain1.has_last_point() && l2.distance(domain1.lpt()) < domain1.lt() {
                if u1inf > domain1.lp() {
                    u1inf = domain1.lp();
                }
                if u1sup < domain1.lp() {
                    u1sup = domain1.lp();
                }
            }
            if domain2.has_first_point() && l1.distance(domain2.fpt()) < domain2.ft() {
                let p = elclib::parameter_lin2d(l1, domain2.fpt());
                if u1inf > p {
                    u1inf = p;
                }
                if u1sup < p {
                    u1sup = p;
                }
            }
            if domain2.has_last_point() && l1.distance(domain2.lpt()) < domain2.lt() {
                let p = elclib::parameter_lin2d(l1, domain2.lpt());
                if u1inf > p {
                    u1inf = p;
                }
                if u1sup < p {
                    u1sup = p;
                }
            }
            let (mut res1inf, mut res1sup) = domain_intersection(domain1, u1inf, u1sup, &mut pos1a, &mut pos1b);
            if (res1sup - res1inf) < 0.0 {
                // empty
            } else {
                let prod_vect_tan = tan1.crossed(&tan2);
                let long_mini_seg = tol;
                if ((res1sup - res1inf) <= long_mini_seg) || ((pos1a == pos1b) && (pos1a != Position::Middle)) {
                    let cur_trans = if prod_vect_tan >= TOLERANCE_ANGULAIRE {
                        TypeTrans::Out
                    } else if prod_vect_tan <= -TOLERANCE_ANGULAIRE {
                        TypeTrans::In
                    } else {
                        TypeTrans::Undecided
                    };
                    let mut np = IntersectionPoint::default();
                    if compute_int_point(
                        domain1, domain2, l1, l2, a_cos_t1t2, u1, u2, res1inf, &mut res1sup, 1, cur_trans, &mut np,
                    ) {
                        self.base.append_point(np);
                    }
                } else {
                    let (u2inf, u2sup) = if is_opposite {
                        (u1p_u2 - res1sup, u1p_u2 - res1inf)
                    } else {
                        (res1inf - u1m_u2, res1sup - u1m_u2)
                    };
                    let (mut res2inf, mut res2sup) =
                        domain_intersection(domain2, u2inf, u2sup, &mut pos2a, &mut pos2b);
                    let r2_len = res2sup - res2inf;
                    if r2_len < 0.0 {
                        // empty
                    } else if (r2_len > long_mini_seg) || ((pos2a == pos2b) && (pos2a != Position::Middle)) {
                        if is_opposite {
                            res1inf = u1p_u2 - res2sup;
                            res1sup = u1p_u2 - res2inf;
                            std::mem::swap(&mut res2inf, &mut res2sup);
                            std::mem::swap(&mut pos2a, &mut pos2b);
                        } else {
                            res1inf = u1m_u2 + res2inf;
                            res1sup = u1m_u2 + res2sup;
                        }
                        pos1a = find_position_ll(&mut res1inf, domain1);
                        pos1b = find_position_ll(&mut res1sup, domain1);
                        let mut t1a = Transition::default();
                        let mut t2a = Transition::default();
                        let mut t1b = Transition::default();
                        let mut t2b = Transition::default();
                        set_ll_trans(prod_vect_tan, is_opposite, &mut t1a, pos1a, &mut t2a, pos2a);
                        let mut result_is_a_point = false;
                        if ((res1sup - res1inf) <= long_mini_seg) || ((res2sup - res2inf).abs() <= long_mini_seg) {
                            result_is_a_point = true;
                        } else {
                            if pos1a == Position::Head && pos1b != Position::End && u1 < res1inf {
                                result_is_a_point = true;
                                u1 = res1inf;
                                u2 = res2inf;
                            }
                            if pos1b == Position::End && pos1a != Position::Head && u1 > res1sup {
                                result_is_a_point = true;
                                u1 = res1sup;
                                u2 = res2sup;
                            }
                            if pos2a == Position::Head {
                                if pos2b != Position::End && u2 < res2inf {
                                    result_is_a_point = true;
                                    u2 = res2inf;
                                    u1 = res1inf;
                                }
                            } else if pos2a == Position::End && pos2b != Position::Head && u2 > res2inf {
                                result_is_a_point = true;
                                u2 = res2inf;
                                u1 = res1inf;
                            }
                            if pos2b == Position::Head {
                                if pos2a != Position::End && u2 < res2sup {
                                    result_is_a_point = true;
                                    u2 = res2sup;
                                    u1 = res1sup;
                                }
                            } else if pos2b == Position::End && pos2a != Position::Head && u2 > res2sup {
                                result_is_a_point = true;
                                u2 = res2sup;
                                u1 = res1sup;
                            }
                        }
                        if (!result_is_a_point) && (pos1a != Position::Middle || pos2a != Position::Middle) {
                            set_ll_trans(prod_vect_tan, is_opposite, &mut t1b, pos1b, &mut t2b, pos2b);
                            let ptdebut;
                            if pos1a == Position::Middle {
                                let t3 = if is_opposite {
                                    if pos2a == Position::Head {
                                        res2sup
                                    } else {
                                        res2inf
                                    }
                                } else if pos2a == Position::Head {
                                    res2inf
                                } else {
                                    res2sup
                                };
                                ptdebut = elclib::value_lin2d(t3, l2);
                                res1inf = elclib::parameter_lin2d(l1, &ptdebut);
                            } else {
                                let t4 = if pos1a == Position::Head { res1inf } else { res1sup };
                                ptdebut = elclib::value_lin2d(t4, l1);
                                res2inf = elclib::parameter_lin2d(l2, &ptdebut);
                            }
                            pt_seg1.set_values(ptdebut, res1inf, res2inf, t1a, t2a, false);
                            if pos1b != Position::Middle || pos2b != Position::Middle {
                                let ptfin;
                                if pos1b == Position::Middle {
                                    ptfin = elclib::value_lin2d(res2sup, l2);
                                    res1sup = elclib::parameter_lin2d(l1, &ptfin);
                                } else {
                                    ptfin = elclib::value_lin2d(res1sup, l1);
                                    res2sup = elclib::parameter_lin2d(l2, &ptfin);
                                }
                                pt_seg2.set_values(ptfin, res1sup, res2sup, t1b, t2b, false);
                                self.base.append_segment(IntersectionSegment::new(pt_seg1, pt_seg2, is_opposite, false));
                            } else {
                                pos1b = find_position_ll(&mut u1, domain1);
                                pos2b = find_position_ll(&mut u2, domain2);
                                set_ll_trans(prod_vect_tan, is_opposite, &mut t1b, pos1b, &mut t2b, pos2b);
                                pt_seg2.set_values(elclib::value_lin2d(u2, l2), u1, u2, t1b, t2b, false);
                                if ((res1inf - u1).abs() > long_mini_seg) && ((res2inf - u2).abs() > long_mini_seg) {
                                    self.base.append_segment(IntersectionSegment::new(
                                        pt_seg1, pt_seg2, is_opposite, false,
                                    ));
                                } else {
                                    self.base.append_point(segment_to_point(&pt_seg1, &t1a, &t2a, &pt_seg2, &t1b, &t2b));
                                }
                            }
                        } else {
                            if pos1b == Position::Middle {
                                pos1b = pos1a;
                            }
                            if pos2b == Position::Middle {
                                pos2b = pos2a;
                            }
                            if result_is_a_point {
                                if pos1b != Position::Middle || pos2b != Position::Middle {
                                    let ptfin;
                                    if pos1b == Position::Middle {
                                        let t2 = if is_opposite {
                                            if pos2b == Position::Head {
                                                res2sup
                                            } else {
                                                res2inf
                                            }
                                        } else if pos2b == Position::Head {
                                            res2inf
                                        } else {
                                            res2sup
                                        };
                                        ptfin = elclib::value_lin2d(t2, l2);
                                        res1sup = elclib::parameter_lin2d(l1, &ptfin);
                                        pos1b = find_position_ll(&mut res1sup, domain1);
                                    } else {
                                        let t1 = if pos1b == Position::Head { res1inf } else { res1sup };
                                        ptfin = elclib::value_lin2d(t1, l1);
                                        res2sup = elclib::parameter_lin2d(l2, &ptfin);
                                        pos2b = find_position_ll(&mut res2sup, domain2);
                                    }
                                    set_ll_trans(prod_vect_tan, is_opposite, &mut t1b, pos1b, &mut t2b, pos2b);
                                    pt_seg2.set_values(ptfin, res1sup, res2sup, t1b, t2b, false);
                                    self.base.append_point(pt_seg2);
                                } else {
                                    pos1b = find_position_ll(&mut u1, domain1);
                                    pos2b = find_position_ll(&mut u2, domain2);
                                    set_ll_trans(prod_vect_tan, is_opposite, &mut t1b, pos1b, &mut t2b, pos2b);
                                    pt_seg1.set_values(elclib::value_lin2d(u2, l2), u1, u2, t1b, t2b, false);
                                    self.base.append_point(pt_seg1);
                                }
                            } else {
                                pt_seg1.set_values(elclib::value_lin2d(u2, l2), u1, u2, t1a, t2a, false);
                                if pos1b != Position::Middle || pos2b != Position::Middle {
                                    set_ll_trans(prod_vect_tan, is_opposite, &mut t1b, pos1b, &mut t2b, pos2b);
                                    let ptfin;
                                    if pos1b == Position::Middle {
                                        ptfin = elclib::value_lin2d(res2sup, l2);
                                        res1sup = elclib::parameter_lin2d(l1, &ptfin);
                                    } else {
                                        ptfin = elclib::value_lin2d(res1sup, l1);
                                        res2sup = elclib::parameter_lin2d(l2, &ptfin);
                                    }
                                    pt_seg2.set_values(ptfin, res1sup, res2sup, t1b, t2b, false);
                                    if ((u1 - res1sup).abs() > long_mini_seg) || ((u2 - res2sup).abs() > long_mini_seg) {
                                        self.base.append_segment(IntersectionSegment::new(
                                            pt_seg1, pt_seg2, is_opposite, false,
                                        ));
                                    } else {
                                        self.base.append_point(segment_to_point(
                                            &pt_seg1, &t1a, &t2a, &pt_seg2, &t1b, &t2b,
                                        ));
                                    }
                                } else {
                                    self.base.append_point(pt_seg1);
                                }
                            }
                        }
                    } else {
                        let cur_trans = if prod_vect_tan >= TOLERANCE_ANGULAIRE {
                            TypeTrans::In
                        } else if prod_vect_tan <= -TOLERANCE_ANGULAIRE {
                            TypeTrans::Out
                        } else {
                            TypeTrans::Undecided
                        };
                        let mut np = IntersectionPoint::default();
                        if compute_int_point(
                            domain2, domain1, l2, l1, a_cos_t1t2, u2, u1, res2inf, &mut res2sup, 2, cur_trans,
                            &mut np,
                        ) {
                            self.base.append_point(np);
                        }
                    }
                }
            }
        } else if nbsol == 2 {
            self.lin_lin_coincident(l1, domain1, l2, domain2, tol, is_opposite)?;
        }
        Ok(())
    }

    fn lin_lin_coincident(
        &mut self,
        l1: &Lin2d,
        domain1: &Domain,
        l2: &Lin2d,
        domain2: &Domain,
        tol: f64,
        is_opposite: bool,
    ) -> Result<()> {
        let mut res_has_first = 0;
        let mut res_has_last = 0;
        let (mut param_start, mut param_end) = (0.0, 0.0);
        // ParamStart2 / ParamEnd2 are uninitialised in OCCT when only one side is bounded; they are only read
        // when the matching side has a point, where they are set.
        let (mut param_start2, mut param_end2) = (0.0, 0.0);
        let org2_sur_l1 = elclib::parameter_lin2d(l1, l2.location());
        if domain1.has_first_point() {
            res_has_first = 1;
        }
        if domain1.has_last_point() {
            res_has_last = 1;
        }
        if is_opposite {
            if domain2.has_last_point() {
                res_has_first += 2;
            }
            if domain2.has_first_point() {
                res_has_last += 2;
            }
        } else {
            if domain2.has_last_point() {
                res_has_last += 2;
            }
            if domain2.has_first_point() {
                res_has_first += 2;
            }
        }
        if res_has_first == 0 && res_has_last == 0 {
            self.base.append_segment(IntersectionSegment::new_infinite(is_opposite));
            return Ok(());
        }
        match res_has_first {
            1 => {
                param_start = domain1.first_parameter()?;
                param_start2 = if is_opposite { org2_sur_l1 - param_start } else { param_start - org2_sur_l1 };
            }
            2 => {
                if is_opposite {
                    param_start2 = domain2.last_parameter()?;
                    param_start = org2_sur_l1 - param_start2;
                } else {
                    param_start2 = domain2.first_parameter()?;
                    param_start = org2_sur_l1 + param_start2;
                }
            }
            3 => {
                if is_opposite {
                    param_start2 = domain2.last_parameter()?;
                    param_start = org2_sur_l1 - param_start2;
                    if param_start < domain1.first_parameter()? {
                        param_start = domain1.first_parameter()?;
                        param_start2 = org2_sur_l1 - param_start;
                    }
                } else {
                    param_start2 = domain2.first_parameter()?;
                    param_start = org2_sur_l1 + param_start2;
                    if param_start < domain1.first_parameter()? {
                        param_start = domain1.first_parameter()?;
                        param_start2 = param_start - org2_sur_l1;
                    }
                }
            }
            _ => {}
        }
        match res_has_last {
            1 => {
                param_end = domain1.last_parameter()?;
                param_end2 = if is_opposite { org2_sur_l1 - param_end } else { param_end - org2_sur_l1 };
            }
            2 => {
                if is_opposite {
                    param_end2 = domain2.first_parameter()?;
                    param_end = org2_sur_l1 - param_end2;
                } else {
                    param_end2 = domain2.last_parameter()?;
                    param_end = org2_sur_l1 + param_end2;
                }
            }
            3 => {
                if is_opposite {
                    param_end2 = domain2.first_parameter()?;
                    param_end = org2_sur_l1 - param_end2;
                    if param_end > domain1.last_parameter()? {
                        param_end = domain1.last_parameter()?;
                        param_end2 = org2_sur_l1 - param_end;
                    }
                } else {
                    param_end2 = domain2.last_parameter()?;
                    param_end = org2_sur_l1 + param_end2;
                    if param_end > domain1.last_parameter()? {
                        param_end = domain1.last_parameter()?;
                        param_end2 = param_end - org2_sur_l1;
                    }
                }
            }
            _ => {}
        }
        let mut tinf = Transition::default();
        let mut tsup = Transition::default();
        if res_has_first != 0 {
            if res_has_last != 0 {
                if param_end >= (param_start - tol) {
                    let pos1 = find_position_ll(&mut param_start, domain1);
                    let pos2 = find_position_ll(&mut param_start2, domain2);
                    tinf.set_value_touch(true, pos1, Situation::Unknown, is_opposite);
                    tsup.set_value_touch(true, pos2, Situation::Unknown, is_opposite);
                    let p1 = IntersectionPoint::new(
                        elclib::value_lin2d(param_start, l1),
                        param_start,
                        param_start2,
                        tinf,
                        tsup,
                        false,
                    );
                    if param_end > (param_start + tol) {
                        let pos1 = find_position_ll(&mut param_end, domain1);
                        let pos2 = find_position_ll(&mut param_end2, domain2);
                        tinf.set_value_touch(true, pos1, Situation::Unknown, is_opposite);
                        tsup.set_value_touch(true, pos2, Situation::Unknown, is_opposite);
                        let p2 = IntersectionPoint::new(
                            elclib::value_lin2d(param_end, l1),
                            param_end,
                            param_end2,
                            tinf,
                            tsup,
                            false,
                        );
                        self.base.append_segment(IntersectionSegment::new(p1, p2, is_opposite, false));
                    } else {
                        self.base.append_point(p1);
                    }
                }
            } else {
                let pos1 = find_position_ll(&mut param_start, domain1);
                let pos2 = find_position_ll(&mut param_start2, domain2);
                tinf.set_value_touch(true, pos1, Situation::Unknown, is_opposite);
                tsup.set_value_touch(true, pos2, Situation::Unknown, is_opposite);
                let p = IntersectionPoint::new(
                    elclib::value_lin2d(param_start, l1),
                    param_start,
                    param_start2,
                    tinf,
                    tsup,
                    false,
                );
                self.base.append_segment(IntersectionSegment::new_half(p, true, is_opposite, false));
            }
        } else {
            let pos1 = find_position_ll(&mut param_end, domain1);
            let pos2 = find_position_ll(&mut param_end2, domain2);
            tinf.set_value_touch(true, pos1, Situation::Unknown, is_opposite);
            tsup.set_value_touch(true, pos2, Situation::Unknown, is_opposite);
            let p2 =
                IntersectionPoint::new(elclib::value_lin2d(param_end, l1), param_end, param_end2, tinf, tsup, false);
            self.base.append_segment(IntersectionSegment::new_half(p2, false, is_opposite, false));
        }
        Ok(())
    }

    /// Perform(Lin2d, Domain, Circ2d, Domain, TolConf, Tol)
    pub fn perform_lin_circ(
        &mut self,
        line: &Lin2d,
        lig_domain: &Domain,
        circle: &Circ2d,
        circ_domain: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        let rev = self.base.reversed_parameters();
        self.base.reset_fields();
        self.base.set_reversed_parameters(rev);
        let mut nbsol = 0;
        let mut cint1 = PeriodicInterval::default();
        let mut cint2 = PeriodicInterval::default();
        line_circle_geometric_intersection(line, circle, tol_conf, tol, &mut cint1, &mut cint2, &mut nbsol);
        self.base.done = true;
        if nbsol == 0 {
            return Ok(());
        }
        let r = circle.radius();
        let value = |u: f64| elclib::circle_value_2d(u, circle.axis(), r);
        let d2 = |u: f64| elclib::circle_d2_2d(u, circle.axis(), r);
        let d1 = |u: f64| elclib::circle_d1_2d(u, circle.axis(), r);
        self.line_conic_common(
            line, lig_domain, circ_domain, r, &value, &d1, &d2, tol_conf, tol, nbsol, cint1, cint2, false,
        )
    }

    /// Perform(Lin2d, Domain, Elips2d, Domain, TolConf, Tol)
    pub fn perform_lin_elips(
        &mut self,
        l: &Lin2d,
        dl: &Domain,
        e: &Elips2d,
        de: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        let rev = self.base.reversed_parameters();
        self.base.reset_fields();
        self.base.set_reversed_parameters(rev);
        let mut nbsol = 0;
        let mut eint1 = PeriodicInterval::default();
        let mut eint2 = PeriodicInterval::default();
        line_ellipse_geometric_intersection(l, e, tol, &mut eint1, &mut eint2, &mut nbsol)?;
        self.base.done = true;
        if nbsol == 0 {
            return Ok(());
        }
        let (ra, rb) = (e.major_radius(), e.minor_radius());
        let ax = *e.axis();
        let value = |u: f64| elclib::value_elips2d(u, e);
        let d2 = |u: f64| elclib::ellipse_d2_2d(u, &ax, ra, rb);
        let d1 = |u: f64| elclib::ellipse_d1_2d(u, &ax, ra, rb);
        self.line_conic_common(l, dl, de, rb, &value, &d1, &d2, tol_conf, tol, nbsol, eint1, eint2, true)
    }

    /// The part of Perform(Lin, Circ) and Perform(Lin, Elips) after the geometric intersection; `r` is the
    /// radius (the minor radius for the ellipse). `ellipse` reproduces the ellipse variant's differences: its
    /// end-point evaluation uses `Binf` for the second end, and `Esup = DL.LastParameter()` at the domain end.
    #[allow(clippy::too_many_arguments)]
    fn line_conic_common(
        &mut self,
        line: &Lin2d,
        lig_domain: &Domain,
        c_dom: &Domain,
        r: f64,
        value: &dyn Fn(f64) -> Pnt2d,
        d1: &dyn Fn(f64) -> (Pnt2d, Vec2d),
        d2: &dyn Fn(f64) -> (Pnt2d, Vec2d, Vec2d),
        tol_conf: f64,
        tol: f64,
        mut nbsol: i32,
        mut cint1: PeriodicInterval,
        cint2: PeriodicInterval,
        ellipse: bool,
    ) -> Result<()> {
        if nbsol == 2 && cint2.bsup == cint1.binf + PIPPI {
            let first_bound = c_dom.first_parameter()?;
            let last_bound = c_dom.last_parameter()?;
            let first_tol = c_dom.first_tolerance()?;
            let last_tol = c_dom.last_tolerance()?;
            if cint1.binf == 0.0 && first_bound - first_tol > cint1.bsup {
                nbsol = 1;
                cint1.set_values(cint2.binf, cint2.bsup);
            } else if cint2.bsup == PIPPI && last_bound + last_tol < cint2.binf {
                nbsol = 1;
            }
        }
        let mut cdomain = PeriodicInterval::from_domain(c_dom);
        let mut deltat = cdomain.bsup - cdomain.binf;
        while cdomain.binf >= PIPPI {
            cdomain.binf -= PIPPI;
        }
        while cdomain.binf < 0.0 {
            cdomain.binf += PIPPI;
        }
        cdomain.bsup = cdomain.binf + deltat;
        let mut binf_modif = cdomain.binf;
        let mut bsup_modif = cdomain.bsup;
        binf_modif -= c_dom.first_tolerance()? / r;
        bsup_modif += c_dom.last_tolerance()? / r;
        deltat = bsup_modif - binf_modif;
        if deltat <= PIPPI {
            cdomain.binf = binf_modif;
            cdomain.bsup = bsup_modif;
        } else {
            let mut t = PIPPI - deltat;
            t *= 0.5;
            cdomain.binf = binf_modif + t;
            cdomain.bsup = bsup_modif - t;
        }
        deltat = cdomain.bsup - cdomain.binf;
        while cdomain.binf >= PIPPI {
            cdomain.binf -= PIPPI;
        }
        while cdomain.binf < 0.0 {
            cdomain.binf += PIPPI;
        }
        cdomain.bsup = cdomain.binf + deltat;
        let ldomain = Interval::from_domain(lig_domain);
        let mut nb_sol_total = 0usize;
        let mut sol_c = [PeriodicInterval::default(); 4];
        let mut sol_l = [Interval::default(); 4];
        let mut ints = vec![cint1];
        if nbsol == 2 {
            ints.push(cint2);
        }
        for mut ci in ints {
            let r1 = cdomain.first_intersection(&mut ci);
            project_on_l_and_intersect_with_l_domain(
                value, line, &r1, &ldomain, &mut sol_c, &mut sol_l, &mut nb_sol_total, lig_domain,
            );
            let r2 = cdomain.second_intersection(&ci);
            project_on_l_and_intersect_with_l_domain(
                value, line, &r2, &ldomain, &mut sol_c, &mut sol_l, &mut nb_sol_total, lig_domain,
            );
        }
        let mut max_tol = tol_conf;
        if max_tol < tol {
            max_tol = tol;
        }
        if max_tol < 1.0e-10 {
            max_tol = 1.0e-10;
        }
        for i in 0..nb_sol_total {
            if (r * sol_c[i].length()) < max_tol && sol_l[i].length() < max_tol {
                let t = (sol_c[i].binf + sol_c[i].bsup) * 0.5;
                sol_c[i].binf = t;
                sol_c[i].bsup = t;
                let t = (sol_l[i].binf + sol_l[i].bsup) * 0.5;
                sol_l[i].binf = t;
                sol_l[i].bsup = t;
            }
        }
        if nb_sol_total == 0 {
            return Ok(());
        }
        let line_axis = *line.position();
        let norm2 = Vec2d::new(0.0, 0.0);
        let mut t1a = Transition::default();
        let mut t2a = Transition::default();
        let mut t1b = Transition::default();
        let mut t2b = Transition::default();
        let (_, tan1) = d1(sol_c[0].binf);
        let (_, tan2) = elclib::line_d1_2d(sol_l[0].binf, &line_axis);
        let is_opposite = tan1.dot(&tan2) < 0.0;
        let rev = self.base.reversed_parameters();
        let (q1, q2) = (c_dom.first_parameter()?, c_dom.last_parameter()?);
        for i in 0..nb_sol_total {
            let mut p1 = sol_c[i].binf;
            let mut p2 = sol_c[i].bsup;
            if p1 > q2 {
                loop {
                    p1 -= PIPPI;
                    p2 -= PIPPI;
                    if p1 <= q2 {
                        break;
                    }
                }
            } else if p2 < q1 {
                loop {
                    p1 += PIPPI;
                    p2 += PIPPI;
                    if p2 >= q1 {
                        break;
                    }
                }
            }
            if p1 < q1 && p2 > q1 {
                p1 = q1;
            }
            if p1 < q2 && p2 > q2 {
                p2 = q2;
            }
            sol_c[i].binf = p1;
            sol_c[i].bsup = p2;
            let mut linf = if is_opposite { sol_l[i].bsup } else { sol_l[i].binf };
            let mut lsup = if is_opposite { sol_l[i].binf } else { sol_l[i].bsup };
            if linf > lsup {
                let t = sol_c[i].binf;
                sol_c[i].binf = sol_c[i].bsup;
                sol_c[i].bsup = t;
                std::mem::swap(&mut linf, &mut lsup);
            }
            let (mut p1a, mut tan1, mut norm1) = d2(sol_c[i].binf);
            let (mut p2a, mut tan2) = elclib::line_d1_2d(linf, &line_axis);
            let mut pos1a = determine_position(c_dom, &p1a, sol_c[i].binf);
            let mut pos2a = determine_position(lig_domain, &p2a, linf);
            let mut n2 = norm2;
            determine_transition_lc(pos1a, &mut tan1, &norm1, &mut t1a, pos2a, &mut tan2, &n2, &mut t2a);
            let cinf;
            if pos1a == Position::End || pos1a == Position::Head {
                let (cpar, cpt) = if pos1a == Position::End {
                    (c_dom.last_parameter()?, *c_dom.last_point()?)
                } else {
                    (c_dom.first_parameter()?, *c_dom.first_point()?)
                };
                cinf = cpar;
                p1a = cpt;
                linf = elclib::parameter_lin2d(line, &p1a);
                (p1a, tan1, norm1) = d2(cinf);
                (p2a, tan2) = elclib::line_d1_2d(linf, &line_axis);
                pos1a = determine_position(c_dom, &p1a, cinf);
                pos2a = determine_position(lig_domain, &p2a, linf);
                n2 = norm2;
                determine_transition_lc(pos1a, &mut tan1, &norm1, &mut t1a, pos2a, &mut tan2, &n2, &mut t2a);
            } else {
                cinf = normalize_on_circle_domain(sol_c[i].binf, c_dom);
            }
            let new_point1 = IntersectionPoint::new(p1a, linf, cinf, t2a, t1a, rev);
            if (sol_l[i].length() + sol_c[i].length()) > 0.0 {
                // The ellipse variant evaluates the second end at Binf (OCCT quirk), the circle one at Bsup.
                let (mut p1b, mut tan1, mut norm1) =
                    d2(if ellipse { sol_c[i].binf } else { sol_c[i].bsup });
                let (mut p2b, mut tan2) = elclib::line_d1_2d(lsup, &line_axis);
                let mut pos1b = determine_position(c_dom, &p1b, sol_c[i].bsup);
                let mut pos2b = determine_position(lig_domain, &p2b, lsup);
                let mut n2 = norm2;
                determine_transition_lc(pos1b, &mut tan1, &norm1, &mut t1b, pos2b, &mut tan2, &n2, &mut t2b);
                let csup;
                if pos1b == Position::End || pos1b == Position::Head {
                    let (cpar, cpt) = if pos1b == Position::End {
                        // The ellipse variant reads DL.LastParameter() here (OCCT quirk).
                        (
                            if ellipse { lig_domain.last_parameter()? } else { c_dom.last_parameter()? },
                            *c_dom.last_point()?,
                        )
                    } else {
                        (c_dom.first_parameter()?, *c_dom.first_point()?)
                    };
                    csup = cpar;
                    p1b = cpt;
                    lsup = elclib::parameter_lin2d(line, &p1b);
                    (p1b, tan1, norm1) = d2(csup);
                    (p2b, tan2) = elclib::line_d1_2d(lsup, &line_axis);
                    pos1b = determine_position(c_dom, &p1b, csup);
                    pos2b = determine_position(lig_domain, &p2b, lsup);
                    n2 = norm2;
                    determine_transition_lc(pos1b, &mut tan1, &norm1, &mut t1b, pos2b, &mut tan2, &n2, &mut t2b);
                } else {
                    csup = normalize_on_circle_domain(sol_c[i].bsup, c_dom);
                }
                let new_point2 = IntersectionPoint::new(p1b, lsup, csup, t2b, t1b, rev);
                if (((csup - cinf).abs() * r > max_tol) && ((lsup - linf).abs() > max_tol))
                    || (t1a.transition_type() != t2a.transition_type())
                {
                    self.base.append_segment(IntersectionSegment::new(new_point1, new_point2, is_opposite, rev));
                } else {
                    if pos1a != Position::Middle || pos2a != Position::Middle {
                        self.base.insert(new_point1);
                    }
                    if pos1b != Position::Middle || pos2b != Position::Middle {
                        self.base.insert(new_point2);
                    }
                }
            } else {
                self.base.insert(new_point1);
            }
        }
        Ok(())
    }
}

/// std::nextafter(x, 0.0) for a positive finite x.
#[inline]
fn next_after_toward_zero(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

#[allow(dead_code)]
fn _unused(_: XY, _: Dir2d) {}
