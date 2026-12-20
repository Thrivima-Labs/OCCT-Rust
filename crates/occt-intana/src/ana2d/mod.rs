//! IntAna2d: analytic intersection of 2D lines, circles and conics (IntAna2d_AnaIntersection.hxx/.lxx/.cxx and
//! IntAna2d_AnaIntersection_1.cxx .. _8.cxx; IntAna2d_Conic, IntAna2d_IntPoint, IntAna2d_Outils).
//!
//! | OCCT file | Perform |
//! |---|---|
//! | _1 | line / line |
//! | _2 | circle / circle |
//! | _3 | line / circle |
//! | _4 | line / conic |
//! | _5 | circle / conic |
//! | _6 | ellipse / conic |
//! | _7 | parabola / conic |
//! | _8 | hyperbola / conic |

mod conic;
mod int_point;
pub(crate) mod outils;

pub use conic::Conic;
pub use int_point::IntPoint;
pub use outils::MyDirectPolynomialRoots;

use crate::error::{Error, Result};
use crate::util::{epsilon, sin_cos};
use occt_gp::elclib;
use occt_gp::precision::REAL_EPSILON;
use occt_gp::{Ax2d, Circ2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt2d, Vec2d};
use occt_math::trig::TrigonometricFunctionRoots;
use outils::{coord_ancien_repere, traitement_points_confondus};
use std::f64::consts::PI;

/// IntAna2d_AnaIntersection
#[derive(Clone, Copy, Debug)]
pub struct AnaIntersection {
    done: bool,
    para: bool,
    iden: bool,
    empt: bool,
    nbp: i32,
    lpnt: [IntPoint; 4],
}

impl Default for AnaIntersection {
    /// IntAna2d_AnaIntersection(): not done.
    fn default() -> Self {
        AnaIntersection { done: false, para: false, iden: false, empt: true, nbp: 0, lpnt: [IntPoint::default(); 4] }
    }
}

macro_rules! ctor {
    ($name:ident, $perform:ident, $a:ty, $b:ty) => {
        /// The constructor calling the Perform of the same name.
        pub fn $name(a: &$a, b: &$b) -> AnaIntersection {
            let mut s = AnaIntersection::default();
            s.$perform(a, b);
            s
        }
    };
}

impl AnaIntersection {
    ctor!(lin_lin, perform_lin_lin, Lin2d, Lin2d);
    ctor!(circ_circ, perform_circ_circ, Circ2d, Circ2d);
    ctor!(lin_circ, perform_lin_circ, Lin2d, Circ2d);
    ctor!(lin_conic, perform_lin_conic, Lin2d, Conic);
    ctor!(circ_conic, perform_circ_conic, Circ2d, Conic);
    ctor!(elips_conic, perform_elips_conic, Elips2d, Conic);
    ctor!(parab_conic, perform_parab_conic, Parab2d, Conic);
    ctor!(hypr_conic, perform_hypr_conic, Hypr2d, Conic);

    /// IsDone()
    #[inline]
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// IsEmpty(): StdFail_NotDone when not done.
    #[inline]
    pub fn is_empty(&self) -> Result<bool> {
        self.check()?;
        Ok(self.nbp == 0 && !self.iden)
    }
    /// IdenticalElements()
    #[inline]
    pub fn identical_elements(&self) -> Result<bool> {
        self.check()?;
        Ok(self.iden)
    }
    /// ParallelElements()
    #[inline]
    pub fn parallel_elements(&self) -> Result<bool> {
        self.check()?;
        Ok(self.para)
    }
    /// NbPoints()
    #[inline]
    pub fn nb_points(&self) -> Result<i32> {
        self.check()?;
        Ok(self.nbp)
    }
    /// Point(N), 1-based: StdFail_NotDone / Standard_OutOfRange.
    #[inline]
    pub fn point(&self, n: i32) -> Result<&IntPoint> {
        self.check()?;
        if n <= 0 || n > self.nbp {
            return Err(Error::OutOfRange);
        }
        Ok(&self.lpnt[(n - 1) as usize])
    }
    /// The points found (no check).
    #[inline]
    pub fn points(&self) -> &[IntPoint] {
        &self.lpnt[..self.nbp.clamp(0, 4) as usize]
    }
    #[inline]
    fn check(&self) -> Result<()> {
        if !self.done {
            return Err(Error::NotDone);
        }
        Ok(())
    }

    /// Perform(gp_Lin2d, gp_Lin2d) (IntAna2d_AnaIntersection_1.cxx)
    pub fn perform_lin_lin(&mut self, l1: &Lin2d, l2: &Lin2d) {
        self.done = false;
        let (a1, b1, c1) = l1.coefficients();
        let (a2, b2, c2) = l2.coefficients();
        let det = a1.abs().max_c(a2.abs().max_c(b1.abs().max_c(b2.abs())));
        let (al1, be1, ga1, al2, be2, ga2);
        if a1.abs() == det {
            (al1, be1, ga1, al2, be2, ga2) = (a1, b1, c1, a2, b2, c2);
        } else if b1.abs() == det {
            (al1, be1, ga1, al2, be2, ga2) = (b1, a1, c1, b2, a2, c2);
        } else if a2.abs() == det {
            (al1, be1, ga1, al2, be2, ga2) = (a2, b2, c2, a1, b1, c1);
        } else {
            (al1, be1, ga1, al2, be2, ga2) = (b2, a2, c2, b1, a1, c1);
        }
        let rap = al2 / al1;
        let denom = be2 - rap * be1;
        if denom.abs() <= REAL_EPSILON {
            self.para = true;
            self.nbp = 0;
            if (ga2 - rap * ga1).abs() <= REAL_EPSILON {
                self.iden = true;
                self.empt = false;
            } else {
                self.iden = false;
                self.empt = true;
            }
        } else {
            self.para = false;
            self.iden = false;
            self.empt = false;
            self.nbp = 1;
            let mut xs = (be1 * ga2 / al1 - be2 * ga1 / al1) / denom;
            let mut ys = (rap * ga1 - ga2) / denom;
            if (a1.abs() != det && b1.abs() == det) || (a1.abs() != det && b1.abs() != det && a2.abs() != det) {
                std::mem::swap(&mut xs, &mut ys);
            }
            let la = if a1.abs() >= b1.abs() { (ys - l1.location().y()) / a1 } else { (l1.location().x() - xs) / b1 };
            let mu = if a2.abs() >= b2.abs() { (ys - l2.location().y()) / a2 } else { (l2.location().x() - xs) / b2 };
            self.lpnt[0].set_value(xs, ys, la, mu);
        }
        self.done = true;
    }

    /// Perform(gp_Circ2d, gp_Circ2d) (IntAna2d_AnaIntersection_2.cxx). gp_Vec2d::Angle throws even in release
    /// OCCT; that exception is the `Err`.
    pub fn try_perform_circ_circ(&mut self, c1: &Circ2d, c2: &Circ2d) -> Result<()> {
        self.done = false;
        let d = c1.location().distance(c2.location());
        let r1 = c1.radius();
        let r2 = c2.radius();
        let sum = r1 + r2;
        let dif = (r1 - r2).abs();
        if d <= REAL_EPSILON {
            self.para = true;
            self.nbp = 0;
            if dif <= REAL_EPSILON {
                self.empt = false;
                self.iden = true;
            } else {
                self.empt = true;
                self.iden = false;
            }
        } else if (d - sum) > epsilon(sum) {
            self.empt = true;
            self.para = false;
            self.iden = false;
            self.nbp = 0;
        } else if (d - sum).abs() <= epsilon(sum) {
            self.empt = false;
            self.para = false;
            self.iden = false;
            self.nbp = 1;
            let ax = Vec2d::from_points(c1.location(), c2.location());
            let ox1 = Vec2d::from_dir(c1.x_axis().direction());
            let ox2 = Vec2d::from_dir(c2.x_axis().direction());
            let xs = (c1.location().x() * r2 + c2.location().x() * r1) / sum;
            let ys = (c1.location().y() * r2 + c2.location().y() * r1) / sum;
            let mut ang1 = ox1.angle(&ax)?;
            let ang2 = ox2.angle(&ax)? + PI;
            if ang1 < 0. {
                ang1 += 2. * PI;
            }
            self.lpnt[0].set_value(xs, ys, ang1, ang2);
        } else if (sum - d) > epsilon(sum) && (d - dif) > epsilon(d + dif) {
            self.empt = false;
            self.para = false;
            self.iden = false;
            self.nbp = 2;
            let ax = Vec2d::from_points(c1.location(), c2.location());
            let ox1 = Vec2d::from_dir(c1.x_axis().direction());
            let ox2 = Vec2d::from_dir(c2.x_axis().direction());
            let ref1 = ox1.angle(&ax)?;
            let ref2 = ox2.angle(&ax)?;
            let mut l1 = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
            if r1 * r1 - l1 * l1 < 0. {
                l1 = if l1 > 0. { r1 } else { -r1 };
            }
            let h = (r1 * r1 - l1 * l1).sqrt();
            let (c1x, c1y) = (c1.location().x(), c1.location().y());
            let xs1 = c1x + l1 * ax.x() / d - h * ax.y() / d;
            let ys1 = c1y + l1 * ax.y() / d + h * ax.x() / d;
            let xs2 = c1x + l1 * ax.x() / d + h * ax.y() / d;
            let ys2 = c1y + l1 * ax.y() / d - h * ax.x() / d;
            let sint1 = h / r1;
            let cost1 = l1 / r1;
            let sint2 = h / r2;
            let cost2 = (l1 - d) / r2;
            let ang = |cost: f64, sint: f64| {
                if cost.abs() <= 0.707 {
                    cost.acos()
                } else {
                    let a = sint.asin();
                    if cost < 0.0 {
                        PI - a
                    } else {
                        a
                    }
                }
            };
            let ang1 = ang(cost1, sint1);
            let ang2 = ang(cost2, sint2);
            let wrap = |a: f64| {
                if a < 0. {
                    2. * PI + a
                } else if a >= 2. * PI {
                    a - 2. * PI
                } else {
                    a
                }
            };
            let ang11 = wrap(ref1 + ang1);
            let ang21 = wrap(ref2 + ang2);
            let ang12 = wrap(ref1 - ang1);
            let ang22 = wrap(ref2 - ang2);
            self.lpnt[0].set_value(xs1, ys1, ang11, ang21);
            self.lpnt[1].set_value(xs2, ys2, ang12, ang22);
        } else if (d - dif).abs() <= epsilon(sum) {
            self.empt = false;
            self.para = false;
            self.iden = false;
            self.nbp = 1;
            let mut ax = Vec2d::from_points(c1.location(), c2.location());
            if c1.radius() < c2.radius() {
                ax.reverse();
            }
            let ox1 = Vec2d::from_dir(c1.x_axis().direction());
            let ox2 = Vec2d::from_dir(c2.x_axis().direction());
            let mut ang1 = ox1.angle(&ax)?;
            let mut ang2 = ox2.angle(&ax)?;
            if ang1 < 0. {
                ang1 += 2. * PI;
            }
            if ang2 < 0. {
                ang2 += 2. * PI;
            }
            let xs = (c1.location().x() * r2 - c2.location().x() * r1) / (r2 - r1);
            let ys = (c1.location().y() * r2 - c2.location().y() * r1) / (r2 - r1);
            self.lpnt[0].set_value(xs, ys, ang1, ang2);
        } else {
            self.empt = true;
            self.para = false;
            self.iden = false;
            self.nbp = 0;
        }
        self.done = true;
        Ok(())
    }

    /// Perform(gp_Circ2d, gp_Circ2d), ignoring the (practically unreachable) gp_Vec2d::Angle exception: the result
    /// is then left not done.
    pub fn perform_circ_circ(&mut self, c1: &Circ2d, c2: &Circ2d) {
        let _ = self.try_perform_circ_circ(c1, c2);
    }

    /// Perform(gp_Lin2d, gp_Circ2d) (IntAna2d_AnaIntersection_3.cxx)
    pub fn perform_lin_circ(&mut self, l: &Lin2d, c: &Circ2d) {
        self.done = false;
        self.iden = false;
        self.para = false;
        let (a, b, c0) = l.coefficients();
        let d = a * c.location().x() + b * c.location().y() + c0;
        if d.abs() - c.radius() > epsilon(c.radius()) {
            self.empt = true;
            self.nbp = 0;
        } else {
            self.empt = false;
            if (d.abs() - c.radius()).abs() <= epsilon(c.radius()) {
                self.nbp = 1;
                let xs = c.location().x() - d * a;
                let ys = c.location().y() - d * b;
                let p = Pnt2d::new(xs, ys);
                let u = elclib::parameter_lin2d(l, &p);
                let ang = elclib::parameter_circ2d(c, &p);
                self.lpnt[0].set_value(xs, ys, u, ang);
            } else {
                self.nbp = 2;
                let h = (c.radius() * c.radius() - d * d).sqrt();
                let xs1 = c.location().x() - d * a - h * b;
                let ys1 = c.location().y() - d * b + h * a;
                let xs2 = c.location().x() - d * a + h * b;
                let ys2 = c.location().y() - d * b - h * a;
                let p1 = Pnt2d::new(xs1, ys1);
                let p2 = Pnt2d::new(xs2, ys2);
                let u1 = elclib::parameter_lin2d(l, &p1);
                let u2 = elclib::parameter_lin2d(l, &p2);
                let ang1 = elclib::parameter_circ2d(c, &p1);
                let ang2 = elclib::parameter_circ2d(c, &p2);
                self.lpnt[0].set_value(xs1, ys1, u1, ang1);
                self.lpnt[1].set_value(xs2, ys2, u2, ang2);
            }
        }
        self.done = true;
    }

    /// Perform(gp_Lin2d, IntAna2d_Conic) (IntAna2d_AnaIntersection_4.cxx)
    pub fn perform_lin_conic(&mut self, l: &Lin2d, conic: &Conic) {
        self.done = false;
        self.nbp = 0;
        self.para = false;
        self.iden = false;
        let (a, b, c, d, e, f) = conic.coefficients();
        let (dr_a, dr_b, _dr_c) = l.coefficients();
        let x0 = l.location().x();
        let y0 = l.location().y();
        let px0 = f + x0 * (d + d + a * x0 + 2.0 * c * y0) + y0 * (e + e + b * y0);
        let px1 = 2.0 * (e * dr_a - d * dr_b + x0 * (c * dr_a - a * dr_b) + y0 * (b * dr_a - c * dr_b));
        let px2 = dr_a * (b * dr_a - 2.0 * c * dr_b) + a * (dr_b * dr_b);
        let sol = MyDirectPolynomialRoots::quadratic(px2, px1, px0);
        if !sol.is_done() {
            self.done = false;
            return;
        }
        if sol.infinite_roots() {
            self.iden = true;
            self.done = true;
            return;
        }
        self.nbp = sol.nb_solutions();
        for i in 1..=self.nbp {
            let s = sol.value(i);
            let tx = x0 - s * dr_b;
            let ty = y0 + s * dr_a;
            self.lpnt[(i - 1) as usize].set_value_implicit(tx, ty, s);
        }
        traitement_points_confondus(&mut self.nbp, &mut self.lpnt);
        self.done = true;
    }

    /// The trigonometric cases (circle and ellipse against a conic): the conic in the curve's frame, then
    /// math_TrigonometricFunctionRoots on [0, 2PI].
    #[allow(clippy::too_many_arguments)]
    fn perform_trig(&mut self, is_direct: bool, axe_rep: &Ax2d, conic: &Conic, rmaj: f64, rmin: f64, circle: bool) {
        self.done = false;
        self.nbp = 0;
        self.para = false;
        self.empt = false;
        self.iden = false;
        let (a, b, c, d, e, f) = conic.new_coefficients(axe_rep);
        let (pss, pcc, p2sc, pc, ps, pcte);
        if circle {
            let radius_p2 = rmaj * rmaj;
            pss = b * radius_p2;
            pcc = a * radius_p2 - pss;
            p2sc = c * radius_p2;
            pc = 2.0 * d * rmaj;
            ps = 2.0 * e * rmaj;
            pcte = f + pss;
        } else {
            pss = b * rmin * rmin;
            pcc = a * rmaj * rmaj - pss;
            p2sc = c * rmaj * rmin;
            pc = 2.0 * d * rmaj;
            ps = 2.0 * e * rmin;
            pcte = f + pss;
        }
        let sol = TrigonometricFunctionRoots::new(pcc, p2sc, pc, ps, pcte, 0.0, 2.0 * PI);
        if !sol.is_done() {
            self.done = false;
            return;
        }
        if sol.infinite_roots() {
            self.iden = true;
            self.done = true;
            return;
        }
        self.nbp = sol.nb_solutions().unwrap_or(0);
        for i in 1..=self.nbp {
            let mut s = sol.value(i).unwrap_or(0.0);
            let (sn, cs) = sin_cos(s);
            let mut tx = rmaj * cs;
            let mut ty = if circle { rmaj * sn } else { rmin * sn };
            coord_ancien_repere(&mut tx, &mut ty, axe_rep);
            if !is_direct {
                s = PI + PI - s;
            }
            self.lpnt[(i - 1) as usize].set_value_implicit(tx, ty, s);
        }
        traitement_points_confondus(&mut self.nbp, &mut self.lpnt);
        self.done = true;
    }

    /// Perform(gp_Circ2d, IntAna2d_Conic) (IntAna2d_AnaIntersection_5.cxx)
    pub fn perform_circ_conic(&mut self, circle: &Circ2d, conic: &Conic) {
        let r = circle.radius();
        self.perform_trig(circle.is_direct(), &circle.x_axis(), conic, r, r, true);
    }

    /// Perform(gp_Elips2d, IntAna2d_Conic) (IntAna2d_AnaIntersection_6.cxx)
    pub fn perform_elips_conic(&mut self, elips: &Elips2d, conic: &Conic) {
        self.perform_trig(elips.is_direct(), &elips.x_axis(), conic, elips.major_radius(), elips.minor_radius(), false);
    }

    /// Perform(gp_Parab2d, IntAna2d_Conic) (IntAna2d_AnaIntersection_7.cxx)
    pub fn perform_parab_conic(&mut self, p: &Parab2d, conic: &Conic) {
        let p_is_direct = p.is_direct();
        let un_sur_2p = 0.5 / p.parameter();
        let axe_rep = p.mirror_axis();
        self.done = false;
        self.nbp = 0;
        self.para = false;
        self.empt = false;
        self.iden = false;
        let (a, b, c, d, e, f) = conic.new_coefficients(&axe_rep);
        let px0 = f;
        let px1 = e + e;
        let px2 = b + un_sur_2p * (d + d);
        let px3 = (c + c) * un_sur_2p;
        let px4 = a * (un_sur_2p * un_sur_2p);
        let sol = MyDirectPolynomialRoots::quartic(px4, px3, px2, px1, px0);
        if !sol.is_done() {
            self.done = false;
        } else {
            if sol.infinite_roots() {
                self.iden = true;
                self.done = true;
            }
            self.nbp = sol.nb_solutions();
            for i in 1..=self.nbp {
                let mut s = sol.value(i);
                let mut tx = un_sur_2p * s * s;
                let mut ty = s;
                coord_ancien_repere(&mut tx, &mut ty, &axe_rep);
                if !p_is_direct {
                    s = -s;
                }
                self.lpnt[(i - 1) as usize].set_value_implicit(tx, ty, s);
            }
            traitement_points_confondus(&mut self.nbp, &mut self.lpnt);
        }
        self.done = true;
    }

    /// Perform(gp_Hypr2d, IntAna2d_Conic) (IntAna2d_AnaIntersection_8.cxx)
    pub fn perform_hypr_conic(&mut self, h: &Hypr2d, conic: &Conic) {
        let h_is_direct = h.is_direct();
        let minor_radius = h.minor_radius();
        let major_radius = h.major_radius();
        self.done = false;
        self.nbp = 0;
        self.para = false;
        self.iden = false;
        self.empt = false;
        let axe_rep = h.x_axis();
        let (a, b, c, d, e, f) = conic.new_coefficients(&axe_rep);
        let a_major_radius_p2 = a * major_radius * major_radius;
        let b_minor_radius_p2 = b * minor_radius * minor_radius;
        let c_2_major_minor_radius = c * 2.0 * major_radius * minor_radius;
        let px0 = a_major_radius_p2 - c_2_major_minor_radius + b_minor_radius_p2;
        let px1 = 4.0 * (d * major_radius - e * minor_radius);
        let px2 = 2.0 * (a_major_radius_p2 + 2.0 * f - b_minor_radius_p2);
        let px3 = 4.0 * (d * major_radius + e * minor_radius);
        let px4 = a_major_radius_p2 + c_2_major_minor_radius + b_minor_radius_p2;
        let sol = MyDirectPolynomialRoots::quartic(px4, px3, px2, px1, px0);
        if !sol.is_done() {
            self.done = false;
            return;
        }
        if sol.infinite_roots() {
            self.iden = true;
            self.done = true;
            return;
        }
        self.nbp = sol.nb_solutions();
        let mut nb_sol_valides = 0;
        for i in 1..=self.nbp {
            let mut s = sol.value(i);
            if s > REAL_EPSILON {
                let mut tx = 0.5 * major_radius * (s + 1. / s);
                let mut ty = 0.5 * minor_radius * (s - 1. / s);
                nb_sol_valides += 1;
                coord_ancien_repere(&mut tx, &mut ty, &axe_rep);
                s = s.ln();
                if !h_is_direct {
                    s = -s;
                }
                self.lpnt[nb_sol_valides - 1].set_value_implicit(tx, ty, s);
            }
        }
        self.nbp = nb_sol_valides as i32;
        traitement_points_confondus(&mut self.nbp, &mut self.lpnt);
        self.done = true;
    }
}

/// std::max as a method, for the nested maxima of IntAna2d_AnaIntersection_1.cxx.
trait MaxC {
    fn max_c(self, o: f64) -> f64;
}
impl MaxC for f64 {
    #[inline]
    fn max_c(self, o: f64) -> f64 {
        outils::cmax(self, o)
    }
}
