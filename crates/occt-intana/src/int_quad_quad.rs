//! IntAna_IntQuadQuad (IntAna_IntQuadQuad.hxx/.lxx/.cxx): the general intersection of a cylinder or a cone with a
//! quadric, as a set of [`Curve`] branches on the cylinder/cone, with the links between branch ends (only the cone
//! case computes them, as in OCCT).
//!
//! Also holds the file's local classes TrigonometricRoots, MyTrigonometricFunction and AddSpecialPoints.

use crate::curve::Curve;
use crate::error::{Error, Result};
use crate::quadric::Quadric;
use crate::util::sin_cos;
use occt_gp::precision::{self, REAL_EPSILON};
use occt_gp::{elslib, Cone, Cylinder, Pnt};
use occt_math::TrigonometricFunctionRoots;
use std::f64::consts::PI;

const PI_P_PI: f64 = PI + PI;

/// AddSpecialPoints (cylinder instantiation, the only one used): widens [theta1, theta2] so that it covers the
/// angles of the quadric's special points lying on the cylinder.
fn add_special_points(quad: &Quadric, cyl: &Cylinder, theta1: &mut f64, theta2: &mut f64) {
    let period = PI + PI;
    let lsp = quad.special_points();
    if lsp.is_empty() {
        return;
    }
    let mut max_delta = 0.0f64;
    for pt in lsp {
        let (u, v) = elslib::parameters_cylinder(cyl, pt);
        let proj = elslib::value_cylinder(u, v, cyl);
        if pt.square_distance(&proj) > precision::square_confusion() {
            continue;
        }
        let mut delta1 = std_min(u - *theta1, 0.0);
        let mut delta2 = std_max(u - *theta2, 0.0);
        if delta1 < -PI {
            delta1 = 0.0;
        }
        if delta2 > PI {
            delta2 = 0.0;
        }
        let delta = std_max(-delta1, delta2);
        max_delta = std_max(max_delta, delta);
    }
    if max_delta != 0.0 {
        *theta1 -= max_delta;
        *theta2 += max_delta;
        if (*theta2 - *theta1) > period {
            *theta2 = *theta1 + period;
        }
    }
}

#[inline]
fn std_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}
#[inline]
fn std_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// TrigonometricRoots: math_TrigonometricFunctionRoots on [Binf, Bsup], roots brought into [0, 2PI], checked
/// (|f| <= 1e-8, else not done) and sorted.
struct TrigonometricRoots {
    roots: [f64; 4],
    done: bool,
    /// Uninitialised in OCCT when the roots are infinite (never read then); 0 here.
    nb_roots: i32,
    infinite_roots: bool,
}

impl TrigonometricRoots {
    fn new(cc: f64, sc: f64, c: f64, s: f64, cte: f64, binf: f64, bsup: f64) -> TrigonometricRoots {
        let mut t = TrigonometricRoots { roots: [0.0; 4], done: false, nb_roots: 0, infinite_roots: false };
        let mtfr = TrigonometricFunctionRoots::new(cc, sc, c, s, cte, binf, bsup);
        if !mtfr.is_done() {
            return t;
        }
        t.done = true;
        if mtfr.infinite_roots() {
            t.infinite_roots = true;
            return t;
        }
        t.nb_roots = mtfr.nb_solutions().unwrap_or(0).clamp(0, 4);
        for i in 0..t.nb_roots as usize {
            t.roots[i] = mtfr.value(i as i32 + 1).unwrap_or(0.0);
            if t.roots[i] < 0. {
                t.roots[i] += PI_P_PI;
            }
            if t.roots[i] > PI_P_PI {
                t.roots[i] -= PI_P_PI;
            }
        }
        let sv_nb_roots = t.nb_roots as usize;
        for i in 0..sv_nb_roots {
            let (si, co) = sin_cos(t.roots[i]);
            let y = co * (cc * co + (sc + sc) * si + c) + s * si + cte;
            if y.abs() > 1e-8 {
                t.done = false;
                return t;
            }
        }
        loop {
            let mut triee = true;
            for i in 1..sv_nb_roots {
                let j = i - 1;
                if t.roots[i] < t.roots[j] {
                    triee = false;
                    t.roots.swap(i, j);
                }
            }
            if triee {
                break;
            }
        }
        t.infinite_roots = false;
        if t.nb_roots == 0
            && (cc.abs() + sc.abs() + c.abs() + s.abs()) < 1e-10
            && cte.abs() < 1e-10
        {
            t.infinite_roots = true;
        }
        t
    }
    fn is_a_root(&self, u: f64) -> bool {
        let eps = REAL_EPSILON;
        for i in 0..self.nb_roots as usize {
            if (u - self.roots[i]).abs() <= eps {
                return true;
            }
            if (u - self.roots[i] - PI_P_PI).abs() <= eps {
                return true;
            }
        }
        false
    }
    /// Value(n), 1-based; callers stay within NbRoots.
    #[inline]
    fn value(&self, n: i32) -> f64 {
        self.roots[(n - 1) as usize]
    }
}

/// MyTrigonometricFunction: CC cos^2 + SS sin^2 + 2 (sin (SC cos + S) + cos C) + Cte.
struct MyTrigonometricFunction {
    cc: f64,
    ss: f64,
    sc: f64,
    s: f64,
    c: f64,
    cte: f64,
}

impl MyTrigonometricFunction {
    fn new(cc: f64, ss: f64, sc: f64, c: f64, s: f64, cte: f64) -> Self {
        MyTrigonometricFunction { cc, ss, sc, s, c, cte }
    }
    fn value(&self, u: f64) -> f64 {
        let (sinus, cosinus) = sin_cos(u);
        self.cc * cosinus * cosinus
            + self.ss * sinus * sinus
            + 2.0 * (sinus * (self.sc * cosinus + self.s) + cosinus * self.c)
            + self.cte
    }
}

/// IntAna_IntQuadQuad
#[derive(Clone, Debug, PartialEq)]
pub struct IntQuadQuad {
    done: bool,
    identical: bool,
    nb_curves: i32,
    nbpoints: i32,
    the_curve: Vec<Curve>,
    previouscurve: Vec<i32>,
    nextcurve: Vec<i32>,
    the_points: [Pnt; 2],
    eps: f64,
    eps_coeff_poly_null: f64,
}

impl Default for IntQuadQuad {
    fn default() -> Self {
        IntQuadQuad {
            done: false,
            identical: false,
            nb_curves: 0,
            nbpoints: 0,
            the_curve: vec![Curve::default(); 12],
            previouscurve: vec![0; 12],
            nextcurve: vec![0; 12],
            the_points: [Pnt::new(0., 0., 0.); 2],
            eps: 0.00000001,
            eps_coeff_poly_null: 0.00000001,
        }
    }
}

const UN_SEUL_Z_PAR_THETA: bool = false;
const DEUX_Z_PAR_THETA: bool = true;
const Z_POSITIF: bool = true;
const Z_INDIFFERENT: bool = true;
const Z_NEGATIF: bool = false;

impl IntQuadQuad {
    /// IntAna_IntQuadQuad(gp_Cylinder, IntAna_Quadric, Tol)
    pub fn cylinder(cyl: &Cylinder, quad: &Quadric, tol: f64) -> IntQuadQuad {
        let mut s = IntQuadQuad::default();
        s.perform_cylinder(cyl, quad, tol);
        s
    }
    /// IntAna_IntQuadQuad(gp_Cone, IntAna_Quadric, Tol)
    pub fn cone(cone: &Cone, quad: &Quadric, tol: f64) -> IntQuadQuad {
        let mut s = IntQuadQuad::default();
        s.perform_cone(cone, quad, tol);
        s
    }

    /// The curve slot `k` (TheCurve[k]); grows past OCCT's 12 slots instead of overrunning them.
    fn slot(&mut self, k: i32) -> &mut Curve {
        let k = k as usize;
        if k >= self.the_curve.len() {
            self.the_curve.resize(k + 1, Curve::default());
        }
        &mut self.the_curve[k]
    }

    /// Perform(gp_Cylinder, IntAna_Quadric, Tol): the tolerance is not used.
    pub fn perform_cylinder(&mut self, cyl: &Cylinder, quad: &Quadric, _tol: f64) {
        self.done = true;
        self.identical = false;
        self.nb_curves = 0;
        self.nbpoints = 0;
        self.previouscurve.iter_mut().for_each(|v| *v = 0);
        self.nextcurve.iter_mut().for_each(|v| *v = 0);
        let r_cyl = cyl.radius();
        let real_eps = REAL_EPSILON;
        let q = quad.new_coefficients(cyl.position());
        let [qxx, qyy, qzz, qxy, qxz, qyz, qx, qy, qz, q1] = q;
        let eps = self.eps;
        if qzz.abs() < self.eps_coeff_poly_null {
            self.done = false;
            return;
        }
        let r2 = r_cyl * r_cyl;
        let c_1 = qz * qz - qzz * q1;
        let c_ss = r2 * (qyz * qyz - qyy * qzz);
        let c_cc = r2 * (qxz * qxz - qxx * qzz);
        let c_s = r_cyl * (qyz * qz - qy * qzz);
        let c_c = r_cyl * (qxz * qz - qx * qzz);
        let c_sc = r2 * (qxz * qyz - qxy * qzz);
        let mtf = MyTrigonometricFunction::new(c_cc, c_ss, c_sc, c_c, c_s, c_1);
        let pol_dis = TrigonometricRoots::new(c_cc - c_ss, c_sc, c_c + c_c, c_s + c_s, c_1 + c_ss, 0., PI_P_PI);
        if !pol_dis.done {
            self.done = false;
            return;
        }
        let full = |s: &mut Self| {
            s.slot(0).set_cylinder_quad_values(cyl, q, eps, 0.0, PI_P_PI, UN_SEUL_Z_PAR_THETA, Z_POSITIF);
            s.slot(1).set_cylinder_quad_values(cyl, q, eps, 0.0, PI_P_PI, UN_SEUL_Z_PAR_THETA, Z_NEGATIF);
            s.nb_curves = 2;
        };
        if pol_dis.infinite_roots {
            full(self);
            return;
        }
        let nbsol_dis = pol_dis.nb_roots;
        if nbsol_dis == 0 {
            if mtf.value(PI) >= -real_eps {
                full(self);
            } else {
                self.nb_curves = 0;
            }
        } else if nbsol_dis == 1 {
            if mtf.value(pol_dis.value(1) + PI) >= -real_eps {
                full(self);
            } else {
                self.nb_curves = 0;
            }
        } else {
            let mut un_pt_tg = false;
            self.nb_curves = 0;
            if nbsol_dis == 2 {
                for i in 1..=nbsol_dis {
                    let mut theta1 = pol_dis.value(i);
                    let theta2 = if i < nbsol_dis { pol_dis.value(i + 1) } else { pol_dis.value(1) + PI_P_PI };
                    if (theta2 - theta1).abs() <= real_eps {
                        un_pt_tg = true;
                        let mut autrepar = theta1 - 0.1;
                        if autrepar < 0. {
                            autrepar = theta1 + 0.1;
                        }
                        let qwet = mtf.value(autrepar);
                        if qwet >= 0. {
                            let mut a_param = theta1 + PI_P_PI;
                            add_special_points(quad, cyl, &mut theta1, &mut a_param);
                            let k = self.nb_curves;
                            self.slot(k).set_cylinder_quad_values(
                                cyl, q, eps, theta1, a_param, UN_SEUL_Z_PAR_THETA, Z_POSITIF,
                            );
                            self.nb_curves += 1;
                            let k = self.nb_curves;
                            self.slot(k).set_cylinder_quad_values(
                                cyl, q, eps, theta1, a_param, UN_SEUL_Z_PAR_THETA, Z_NEGATIF,
                            );
                            self.nb_curves += 1;
                        }
                    }
                }
            }
            let mut i = 1;
            while !un_pt_tg && i <= nbsol_dis {
                let mut theta1 = pol_dis.value(i);
                let mut theta2 = if i < nbsol_dis { pol_dis.value(i + 1) } else { pol_dis.value(1) + PI_P_PI };
                if (theta2 - theta1).abs() > 1e-12 {
                    let qwet = mtf.value(0.5 * (theta1 + theta2))
                        + mtf.value(0.4 * theta1 + 0.6 * theta2)
                        + mtf.value(0.6 * theta1 + 0.4 * theta2);
                    if qwet >= 0. {
                        let theta3 =
                            if (i + 1) < nbsol_dis { pol_dis.value(i + 2) } else { pol_dis.value(1) + PI_P_PI };
                        // Tested on the unwidened theta2: both branches widen first thing.
                        let close = (theta3 - theta2) < 5.0e-8;
                        add_special_points(quad, cyl, &mut theta1, &mut theta2);
                        if close {
                            let k = self.nb_curves;
                            self.slot(k).set_cylinder_quad_values(
                                cyl, q, eps, theta1, theta2, UN_SEUL_Z_PAR_THETA, Z_POSITIF,
                            );
                            self.nb_curves += 1;
                            let k = self.nb_curves;
                            self.slot(k).set_cylinder_quad_values(
                                cyl, q, eps, theta1, theta2, UN_SEUL_Z_PAR_THETA, Z_NEGATIF,
                            );
                            self.nb_curves += 1;
                        } else {
                            let k = self.nb_curves;
                            self.slot(k).set_cylinder_quad_values(
                                cyl, q, eps, theta1, theta2, DEUX_Z_PAR_THETA, Z_INDIFFERENT,
                            );
                            self.nb_curves += 1;
                        }
                    }
                }
                i += 1;
            }
        }
    }

    /// Perform(gp_Cone, IntAna_Quadric, Tol): the tolerance is not used. A curve evaluation outside its domain
    /// while linking the branches (an OCCT Standard_DomainError) is the `Err`.
    pub fn try_perform_cone(&mut self, cone: &Cone, quad: &Quadric, _tol: f64) -> Result<()> {
        self.done = true;
        self.identical = false;
        self.nb_curves = 0;
        self.nbpoints = 0;
        self.previouscurve.iter_mut().for_each(|v| *v = 0);
        self.nextcurve.iter_mut().for_each(|v| *v = 0);
        let mut t_ax3 = *cone.position();
        t_ax3.set_location(cone.apex());
        let q = quad.new_coefficients(&t_ax3);
        let [qxx, qyy, qzz, qxy, qxz, qyz, qx, qy, qz, q1] = q;
        let eps = self.eps;
        let tg_angle = 1. / cone.semi_angle().tan();
        let z2cc = qxx;
        let z2ss = qyy;
        let z2cte = qzz * tg_angle * tg_angle;
        let z2sc = qxy;
        let z2c = tg_angle * qxz;
        let z2s = tg_angle * qyz;
        let pol_z2 = TrigonometricRoots::new(z2cc - z2ss, z2sc, z2c + z2c, z2s + z2s, z2cte + z2ss, 0., PI_P_PI);
        if !pol_z2.done {
            self.done = !self.done;
            return Ok(());
        }
        let nbsol_z2 = pol_z2.nb_roots;
        let z1cte = 2. * tg_angle * qz;
        let z1ss = 0.;
        let z1cc = 0.;
        let z1s = qy;
        let z1c = qx;
        let z1sc = 0.;
        let pol_z1 = TrigonometricRoots::new(z1cc - z1ss, z1sc, z1c + z1c, z1s + z1s, z1cte + z1ss, 0., PI_P_PI);
        if !pol_z1.done {
            self.done = !self.done;
            return Ok(());
        }
        let mtfz1 = MyTrigonometricFunction::new(z1cc, z1ss, z1sc, z1c, z1s, z1cte);
        let nbsol1 = pol_z1.nb_roots;
        if pol_z2.infinite_roots {
            if !pol_z1.infinite_roots {
                if nbsol1 == 0 {
                    self.slot(0).set_cone_quad_values(cone, q, eps, 0., PI_P_PI, UN_SEUL_Z_PAR_THETA, Z_POSITIF);
                    self.nb_curves = 1;
                }
            } else if q1.abs() <= self.eps {
                self.done = !self.done;
                return Ok(());
            }
            return Ok(());
        }
        let c_1 = tg_angle * tg_angle * (qz * qz - qzz * q1);
        let c_ss = qy * qy - qyy * q1;
        let c_cc = qx * qx - qxx * q1;
        let c_s = tg_angle * (qy * qz - qyz * q1);
        let c_c = tg_angle * (qx * qz - qxz * q1);
        let c_sc = qx * qy - qxy * q1;
        let pol = TrigonometricRoots::new(c_cc - c_ss, c_sc, c_c + c_c, c_s + c_s, c_1 + c_ss, 0., PI_P_PI);
        if !pol.done {
            self.done = !self.done;
            return Ok(());
        }
        let mut nbsol = pol.nb_roots;
        let mtf = MyTrigonometricFunction::new(c_cc, c_ss, c_sc, c_c, c_s, c_1);
        if pol.infinite_roots {
            self.slot(0).set_cone_quad_values(cone, q, eps, 0., PI_P_PI, UN_SEUL_Z_PAR_THETA, Z_POSITIF);
            self.slot(1).set_cone_quad_values(cone, q, eps, 0., PI_P_PI, UN_SEUL_Z_PAR_THETA, Z_NEGATIF);
            self.nb_curves = 2;
            return Ok(());
        }
        if nbsol == 0 && mtf.value(PI) < 0. {
            return Ok(());
        }
        let mut discriminant_constant_positif = false;
        if nbsol == 0 {
            nbsol = 1;
            discriminant_constant_positif = true;
        }
        // Two branches over [lo, hi]: Z_NEGATIF then Z_POSITIF, with the open ends where Z2 vanishes.
        let pair = |s: &mut Self, lo: f64, hi: f64| {
            let k = s.nb_curves;
            s.slot(k).set_cone_quad_values(cone, q, eps, lo, hi, UN_SEUL_Z_PAR_THETA, Z_NEGATIF);
            s.nb_curves += 1;
            let k = s.nb_curves;
            s.slot(k).set_cone_quad_values(cone, q, eps, lo, hi, UN_SEUL_Z_PAR_THETA, Z_POSITIF);
            if pol_z2.is_a_root(lo) {
                if mtfz1.value(lo) < 0. {
                    s.slot(k).set_is_first_open(true);
                } else {
                    s.slot(k - 1).set_is_first_open(true);
                }
            }
            if pol_z2.is_a_root(hi) {
                if mtfz1.value(hi) < 0. {
                    s.slot(k).set_is_last_open(true);
                } else {
                    s.slot(k - 1).set_is_last_open(true);
                }
            }
            s.nb_curves += 1;
        };
        for i in 1..=nbsol {
            let (theta1, theta2) = if discriminant_constant_positif {
                (0., PI_P_PI - self.eps)
            } else {
                (pol.value(i), if i < nbsol { pol.value(i + 1) } else { pol.value(1) + PI_P_PI })
            };
            if (theta2 - theta1).abs() <= self.eps {
                self.done = false;
                return Ok(());
            }
            let qwet = mtf.value(0.5 * (theta1 + theta2))
                + mtf.value(0.4 * theta1 + 0.6 * theta2)
                + mtf.value(0.6 * theta1 + 0.4 * theta2);
            if qwet < 0. {
                continue;
            }
            let mut racines_z2_dans = false;
            let mut i2 = 1;
            while i2 <= nbsol_z2 && !racines_z2_dans {
                let mut r = pol_z2.value(i2);
                if r > theta1 && r < theta2 {
                    racines_z2_dans = true;
                } else {
                    r += PI_P_PI;
                    if r > theta1 && r < theta2 {
                        racines_z2_dans = true;
                    }
                }
                i2 += 1;
            }
            if !racines_z2_dans {
                let k = self.nb_curves;
                self.slot(k).set_cone_quad_values(cone, q, eps, theta1, theta2, UN_SEUL_Z_PAR_THETA, Z_POSITIF);
                self.nb_curves += 1;
                let k = self.nb_curves;
                self.slot(k).set_cone_quad_values(cone, q, eps, theta1, theta2, UN_SEUL_Z_PAR_THETA, Z_NEGATIF);
                self.nb_curves += 1;
            } else {
                let mut new_min = theta1;
                let new_max = theta2;
                let mut no_changes = true;
                for i2 in 1..=(nbsol_z2 + nbsol_z2) {
                    let to = if i2 > nbsol_z2 { pol_z2.value(i2 - nbsol_z2) + PI_P_PI } else { pol_z2.value(i2) };
                    if to < new_max && to > new_min {
                        no_changes = false;
                        // Unlike `pair`, the end at `to` (a root of Z2) is always open.
                        let k = self.nb_curves;
                        self.slot(k).set_cone_quad_values(cone, q, eps, new_min, to, UN_SEUL_Z_PAR_THETA, Z_NEGATIF);
                        self.nb_curves += 1;
                        let k = self.nb_curves;
                        self.slot(k).set_cone_quad_values(cone, q, eps, new_min, to, UN_SEUL_Z_PAR_THETA, Z_POSITIF);
                        if pol_z2.is_a_root(new_min) {
                            if mtfz1.value(new_min) < 0. {
                                self.slot(k).set_is_first_open(true);
                            } else {
                                self.slot(k - 1).set_is_first_open(true);
                            }
                        }
                        if mtfz1.value(to) < 0. {
                            self.slot(k).set_is_last_open(true);
                        } else {
                            self.slot(k - 1).set_is_last_open(true);
                        }
                        self.nb_curves += 1;
                        new_min = to;
                    }
                }
                if no_changes {
                    pair(self, theta1, theta2);
                } else {
                    pair(self, new_min, theta2);
                }
            }
        }
        self.internal_set_next_and_previous()
    }

    /// Perform(gp_Cone, IntAna_Quadric, Tol), ignoring the (unexpected) Standard_DomainError of
    /// InternalSetNextAndPrevious.
    pub fn perform_cone(&mut self, cone: &Cone, quad: &Quadric, tol: f64) {
        let _ = self.try_perform_cone(cone, quad, tol);
    }

    /// InternalSetNextAndPrevious: links curve ends that meet (same parameter within 1e-7 and same point within
    /// 1e-10). The inner loop stops at c2 == c1, as OCCT's condition `(c2 < NbCurves) && (c2 != c1)` does.
    fn internal_set_next_and_previous(&mut self) -> Result<()> {
        let eps = 0.0000001;
        let eps_distance = 0.0000000001;
        let n = self.nb_curves.max(0) as usize;
        if self.nextcurve.len() < n {
            self.nextcurve.resize(n, 0);
            self.previouscurve.resize(n, 0);
        }
        for c1 in 0..n {
            self.nextcurve[c1] = 0;
            self.previouscurve[c1] = 0;
        }
        for c1 in 0..n {
            let (d_inf_c1, d_sup_c1) = self.the_curve[c1].domain()?;
            let mut c2 = 0;
            while c2 < n && c2 != c1 {
                let not_last_open_c2 = !self.the_curve[c2].is_last_open();
                let not_first_open_c2 = !self.the_curve[c2].is_first_open();
                let (d_inf_c2, d_sup_c2) = self.the_curve[c2].domain()?;
                let cv1 = self.the_curve[c1];
                let cv2 = self.the_curve[c2];
                if !cv1.is_first_open() {
                    if not_last_open_c2
                        && (d_inf_c1 - d_sup_c2).abs() <= eps
                        && cv1.value(d_inf_c1)?.distance(&cv2.value(d_sup_c2)?) < eps_distance
                    {
                        self.previouscurve[c1] = c2 as i32 + 1;
                        self.nextcurve[c2] = c1 as i32 + 1;
                    }
                    if not_first_open_c2
                        && (d_inf_c1 - d_inf_c2).abs() <= eps
                        && cv1.value(d_inf_c1)?.distance(&cv2.value(d_inf_c2)?) < eps_distance
                    {
                        self.previouscurve[c1] = -(c2 as i32 + 1);
                        self.previouscurve[c2] = -(c1 as i32 + 1);
                    }
                }
                if !cv1.is_last_open() {
                    if not_last_open_c2
                        && (d_sup_c1 - d_sup_c2).abs() <= eps
                        && cv1.value(d_sup_c1)?.distance(&cv2.value(d_sup_c2)?) < eps_distance
                    {
                        self.nextcurve[c1] = -(c2 as i32 + 1);
                        self.nextcurve[c2] = -(c1 as i32 + 1);
                    }
                    if not_first_open_c2
                        && (d_sup_c1 - d_inf_c2).abs() <= eps
                        && cv1.value(d_sup_c1)?.distance(&cv2.value(d_inf_c2)?) < eps_distance
                    {
                        self.nextcurve[c1] = c2 as i32 + 1;
                        self.previouscurve[c2] = c1 as i32 + 1;
                    }
                }
                c2 += 1;
            }
        }
        Ok(())
    }

    /// IsDone()
    #[inline]
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// IdenticalElements(): StdFail_NotDone when not done.
    #[inline]
    pub fn identical_elements(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone);
        }
        Ok(self.identical)
    }
    #[inline]
    fn check(&self) -> Result<()> {
        if !self.done {
            return Err(Error::NotDone);
        }
        if self.identical {
            return Err(Error::Domain);
        }
        Ok(())
    }
    /// NbCurve()
    #[inline]
    pub fn nb_curve(&self) -> Result<i32> {
        self.check()?;
        Ok(self.nb_curves)
    }
    /// NbPnt(): always 0 in OCCT 8.0.2.
    #[inline]
    pub fn nb_pnt(&self) -> Result<i32> {
        self.check()?;
        Ok(self.nbpoints)
    }
    /// Curve(i), 1-based.
    pub fn curve(&self, i: i32) -> Result<&Curve> {
        self.check()?;
        if i <= 0 || i > self.nb_curves {
            return Err(Error::OutOfRange);
        }
        Ok(&self.the_curve[(i - 1) as usize])
    }
    /// Point(i), 1-based.
    pub fn point(&self, i: i32) -> Result<&Pnt> {
        self.check()?;
        if i <= 0 || i > self.nbpoints {
            return Err(Error::OutOfRange);
        }
        Ok(&self.the_points[(i - 1) as usize])
    }
    /// HasPreviousCurve(I)
    pub fn has_previous_curve(&self, i: i32) -> Result<bool> {
        self.check()?;
        if i > self.nb_curves || i <= 0 {
            return Err(Error::OutOfRange);
        }
        Ok(self.previouscurve[(i - 1) as usize] != 0)
    }
    /// HasNextCurve(I)
    pub fn has_next_curve(&self, i: i32) -> Result<bool> {
        self.check()?;
        if i > self.nb_curves || i <= 0 {
            return Err(Error::OutOfRange);
        }
        Ok(self.nextcurve[(i - 1) as usize] != 0)
    }
    /// PreviousCurve(I) -> (curve, opposite)
    pub fn previous_curve(&self, i: i32) -> Result<(i32, bool)> {
        if self.has_previous_curve(i)? {
            let p = self.previouscurve[(i - 1) as usize];
            if p > 0 {
                Ok((p, false))
            } else {
                Ok((-p, true))
            }
        } else {
            Err(Error::Domain)
        }
    }
    /// NextCurve(I) -> (curve, opposite)
    pub fn next_curve(&self, i: i32) -> Result<(i32, bool)> {
        if self.has_next_curve(i)? {
            let n = self.nextcurve[(i - 1) as usize];
            Ok((n.abs(), n < 0))
        } else {
            Err(Error::Domain)
        }
    }
}
