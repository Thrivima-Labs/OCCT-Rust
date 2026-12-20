//! IntAna_IntConicQuad (IntAna_IntConicQuad.hxx/.lxx/.cxx): a line or a conic against an implicit quadric
//! (substitution gives a polynomial in the curve parameter, or a trigonometric one for circles and ellipses), and
//! the plane cases with tolerances (line/plane, circle/plane through a plane/plane intersection).
//!
//! The ellipse/parabola/hyperbola - plane overloads ignore their tolerances and go through the implicit
//! IntAna_Quadric(gp_Pln) conversion, as in OCCT.

use crate::ana2d::AnaIntersection;
use crate::error::{Error, Result};
use crate::quad_quad_geo::{QuadQuadGeo, ResultType};
use crate::quadric::Quadric;
use crate::util::dir2d;
use occt_gp::precision::REAL_EPSILON;
use occt_gp::{
    elclib, Ax22d, Ax2d, Ax3, Circ, Circ2d, Elips, Hypr, Lin, Lin2d, Parab, Pln, Pnt, Pnt2d, Vec3, DX2D,
};
use occt_math::poly::DirectPolynomialRoots;
use occt_math::trig::TrigonometricFunctionRoots;
use std::f64::consts::PI;

const PI_P_PI: f64 = PI + PI;

/// IntAna_IntConicQuad
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntConicQuad {
    done: bool,
    parallel: bool,
    inquadric: bool,
    nbpts: i32,
    pnts: [Pnt; 4],
    paramonc: [f64; 4],
}

impl Default for IntConicQuad {
    /// IntAna_IntConicQuad(): not done.
    fn default() -> Self {
        IntConicQuad { done: false, parallel: false, inquadric: false, nbpts: 0, pnts: [Pnt::default(); 4], paramonc: [0.0; 4] }
    }
}

impl IntConicQuad {
    /// IntAna_IntConicQuad(gp_Lin, IntAna_Quadric)
    pub fn lin_quadric(l: &Lin, q: &Quadric) -> Self {
        let mut s = Self::default();
        s.perform_lin_quadric(l, q);
        s
    }
    /// IntAna_IntConicQuad(gp_Circ, IntAna_Quadric)
    pub fn circ_quadric(c: &Circ, q: &Quadric) -> Self {
        let mut s = Self::default();
        s.perform_circ_quadric(c, q);
        s
    }
    /// IntAna_IntConicQuad(gp_Elips, IntAna_Quadric)
    pub fn elips_quadric(e: &Elips, q: &Quadric) -> Self {
        let mut s = Self::default();
        s.perform_elips_quadric(e, q);
        s
    }
    /// IntAna_IntConicQuad(gp_Parab, IntAna_Quadric)
    pub fn parab_quadric(p: &Parab, q: &Quadric) -> Self {
        let mut s = Self::default();
        s.perform_parab_quadric(p, q);
        s
    }
    /// IntAna_IntConicQuad(gp_Hypr, IntAna_Quadric)
    pub fn hypr_quadric(h: &Hypr, q: &Quadric) -> Self {
        let mut s = Self::default();
        s.perform_hypr_quadric(h, q);
        s
    }
    /// IntAna_IntConicQuad(gp_Lin, gp_Pln, Tolang, Tol = 0, Len = 0)
    pub fn lin_pln(l: &Lin, p: &Pln, tolang: f64, tol: f64, len: f64) -> Self {
        let mut s = Self::default();
        s.perform_lin_pln(l, p, tolang, tol, len);
        s
    }
    /// IntAna_IntConicQuad(gp_Circ, gp_Pln, Tolang, Tol)
    pub fn circ_pln(c: &Circ, p: &Pln, tolang: f64, tol: f64) -> Self {
        let mut s = Self::default();
        s.perform_circ_pln(c, p, tolang, tol);
        s
    }
    /// IntAna_IntConicQuad(gp_Elips, gp_Pln, Tolang, Tol): the tolerances are ignored.
    pub fn elips_pln(e: &Elips, p: &Pln, _tolang: f64, _tol: f64) -> Self {
        Self::elips_quadric(e, &Quadric::from_pln(p))
    }
    /// IntAna_IntConicQuad(gp_Parab, gp_Pln, Tolang): the tolerance is ignored.
    pub fn parab_pln(pb: &Parab, p: &Pln, _tolang: f64) -> Self {
        Self::parab_quadric(pb, &Quadric::from_pln(p))
    }
    /// IntAna_IntConicQuad(gp_Hypr, gp_Pln, Tolang): the tolerance is ignored.
    pub fn hypr_pln(h: &Hypr, p: &Pln, _tolang: f64) -> Self {
        Self::hypr_quadric(h, &Quadric::from_pln(p))
    }

    /// IsDone()
    #[inline]
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// IsInQuadric(): StdFail_NotDone when not done.
    #[inline]
    pub fn is_in_quadric(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone);
        }
        Ok(self.inquadric)
    }
    /// IsParallel(): StdFail_NotDone when not done.
    #[inline]
    pub fn is_parallel(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone);
        }
        Ok(self.parallel)
    }
    #[inline]
    fn check_points(&self) -> Result<()> {
        if !self.done {
            return Err(Error::NotDone);
        }
        if self.parallel || self.inquadric {
            return Err(Error::Domain);
        }
        Ok(())
    }
    /// NbPoints(): StdFail_NotDone, or Standard_DomainError when parallel or in the quadric.
    #[inline]
    pub fn nb_points(&self) -> Result<i32> {
        self.check_points()?;
        Ok(self.nbpts)
    }
    /// Point(N), 1-based.
    #[inline]
    pub fn point(&self, i: i32) -> Result<&Pnt> {
        self.check_points()?;
        if i > self.nbpts || i <= 0 {
            return Err(Error::OutOfRange);
        }
        Ok(&self.pnts[(i - 1) as usize])
    }
    /// ParamOnConic(N), 1-based.
    #[inline]
    pub fn param_on_conic(&self, i: i32) -> Result<f64> {
        self.check_points()?;
        if i > self.nbpts || i <= 0 {
            return Err(Error::OutOfRange);
        }
        Ok(self.paramonc[(i - 1) as usize])
    }
    /// The first point without checks (OCCT code that "necessarily has 1 point" reads pnts[0] directly).
    #[inline]
    pub(crate) fn point1(&self) -> Pnt {
        self.pnts[0]
    }
    #[inline]
    pub(crate) fn param1(&self) -> f64 {
        self.paramonc[0]
    }
    #[inline]
    pub(crate) fn parallel_raw(&self) -> bool {
        self.parallel
    }

    /// Perform(gp_Lin, IntAna_Quadric): a quadratic in the line parameter.
    pub fn perform_lin_quadric(&mut self, l: &Lin, quad: &Quadric) {
        self.done = false;
        self.inquadric = false;
        self.parallel = false;
        self.nbpts = 0;
        let (lx, ly, lz) = l.direction().coord();
        let (lx0, ly0, lz0) = l.location().coord();
        let [qxx, qyy, qzz, qxy, qxz, qyz, qx, qy, qz, qcte] = quad.coefficients();

        let a0 = qcte
            + qxx * lx0 * lx0
            + qyy * ly0 * ly0
            + qzz * lz0 * lz0
            + 2.0 * (lx0 * (qx + qxy * ly0 + qxz * lz0) + ly0 * (qy + qyz * lz0) + qz * lz0);
        let a1 = 2.0
            * (lx * (qx + qxx * lx0 + qxy * ly0 + qxz * lz0)
                + ly * (qy + qxy * lx0 + qyy * ly0 + qyz * lz0)
                + lz * (qz + qxz * lx0 + qyz * ly0 + qzz * lz0));
        let a2 =
            qxx * lx * lx + qyy * ly * ly + qzz * lz * lz + 2.0 * (lx * (qxy * ly + qxz * lz) + qyz * ly * lz);

        let pol = DirectPolynomialRoots::quadratic(a2, a1, a0);
        if pol.is_done() {
            self.done = true;
            if pol.infinite_roots() {
                self.inquadric = true;
            } else {
                self.nbpts = pol.nb_solutions();
                for (i, &t) in pol.roots().iter().enumerate() {
                    self.paramonc[i] = t;
                    self.pnts[i] = Pnt::new(lx0 + lx * t, ly0 + ly * t, lz0 + lz * t);
                }
            }
        }
    }

    /// The circle and ellipse cases: the quadric in the conic's frame, a trigonometric equation on [0, 2PI].
    fn perform_trig(&mut self, quad: &Quadric, pos: &occt_gp::Ax2, r: f64, rmin: f64, circle: bool) {
        self.done = false;
        self.inquadric = false;
        self.parallel = false;
        let [qxx, qyy, _qzz, qxy, _qxz, _qyz, qx, qy, _qz, qcte] = quad.new_coefficients(&Ax3::from_ax2(pos));
        let (p_cos_cos, p_sin_sin, p_sin, p_cos, p_cos_sin, p_cte);
        if circle {
            let rr = r * r;
            p_cos_cos = rr * qxx;
            p_sin_sin = rr * qyy;
            p_sin = r * qy;
            p_cos = r * qx;
            p_cos_sin = rr * qxy;
            p_cte = qcte;
        } else {
            p_cos_cos = r * r * qxx;
            p_sin_sin = rmin * rmin * qyy;
            p_sin = rmin * qy;
            p_cos = r * qx;
            p_cos_sin = r * rmin * qxy;
            p_cte = qcte;
        }
        let pol = TrigonometricFunctionRoots::new(
            p_cos_cos - p_sin_sin,
            p_cos_sin,
            p_cos + p_cos,
            p_sin + p_sin,
            p_cte + p_sin_sin,
            0.0,
            PI_P_PI,
        );
        if pol.is_done() {
            self.done = true;
            if pol.infinite_roots() {
                self.inquadric = true;
            } else {
                self.nbpts = pol.nb_solutions().unwrap_or(0);
                for i in 1..=self.nbpts {
                    let t = pol.value(i).unwrap_or(0.0);
                    self.paramonc[(i - 1) as usize] = t;
                    self.pnts[(i - 1) as usize] = if circle {
                        elclib::circle_value(t, pos, r)
                    } else {
                        elclib::ellipse_value(t, pos, r, rmin)
                    };
                }
            }
        }
    }

    /// Perform(gp_Circ, IntAna_Quadric)
    pub fn perform_circ_quadric(&mut self, c: &Circ, quad: &Quadric) {
        self.perform_trig(quad, c.position(), c.radius(), c.radius(), true);
    }

    /// Perform(gp_Elips, IntAna_Quadric)
    pub fn perform_elips_quadric(&mut self, e: &Elips, quad: &Quadric) {
        self.perform_trig(quad, e.position(), e.major_radius(), e.minor_radius(), false);
    }

    /// Perform(gp_Parab, IntAna_Quadric): a quartic in y with x = y^2 / (2p).
    pub fn perform_parab_quadric(&mut self, p: &Parab, quad: &Quadric) {
        self.done = false;
        self.inquadric = false;
        self.parallel = false;
        let [qxx, qyy, _qzz, qxy, _qxz, _qyz, qx, qy, _qz, qcte] =
            quad.new_coefficients(&Ax3::from_ax2(p.position()));
        let f = p.focal();
        let un_sur_2p = 0.25 / f;
        let a4 = qxx * un_sur_2p * un_sur_2p;
        let a3 = (qxy + qxy) * un_sur_2p;
        let a2 = qyy + (qx + qx) * un_sur_2p;
        let a1 = qy + qy;
        let a0 = qcte;
        let pol = DirectPolynomialRoots::quartic(a4, a3, a2, a1, a0);
        if pol.is_done() {
            self.done = true;
            if pol.infinite_roots() {
                self.inquadric = true;
            } else {
                self.nbpts = pol.nb_solutions();
                for (i, &t) in pol.roots().iter().enumerate() {
                    self.paramonc[i] = t;
                    self.pnts[i] = elclib::parabola_value(t, p.position(), f);
                }
            }
        }
    }

    /// Perform(gp_Hypr, IntAna_Quadric): a quartic in exp(t); roots below RealEpsilon are dropped.
    pub fn perform_hypr_quadric(&mut self, h: &Hypr, quad: &Quadric) {
        self.done = false;
        self.inquadric = false;
        self.parallel = false;
        let [qxx, qyy, _qzz, qxy, _qxz, _qyz, qx, qy, _qz, qcte] =
            quad.new_coefficients(&Ax3::from_ax2(h.position()));
        let r = h.major_radius();
        let rm = h.minor_radius();
        let rr_ = r * r;
        let rmrm = rm * rm;
        let rrm = r * rm;
        let a4 = rr_ * qxx + rrm * (qxy + qxy) + rmrm * qyy;
        let a3 = 4.0 * (r * qx + rm * qy);
        let a2 = 2.0 * ((qcte + qcte) + qxx * rr_ - qyy * rmrm);
        let a1 = 4.0 * (r * qx - rm * qy);
        let a0 = qxx * rr_ - rrm * (qxy + qxy) + qyy * rmrm;
        let pol = DirectPolynomialRoots::quartic(a4, a3, a2, a1, a0);
        if pol.is_done() {
            self.done = true;
            if pol.infinite_roots() {
                self.inquadric = true;
            } else {
                let mut good = 0usize;
                for &t in pol.roots() {
                    if t >= REAL_EPSILON {
                        let lnt = t.ln();
                        self.paramonc[good] = lnt;
                        self.pnts[good] = elclib::hyperbola_value(lnt, h.position(), r, rm);
                        good += 1;
                    }
                }
                self.nbpts = good as i32;
            }
        }
    }

    /// Perform(gp_Lin, gp_Pln, Tolang, Tol, Len). Parallel when |cos| of the angle to the plane normal is below
    /// Tolang (and, with a length, both ends of the segment within Tol of the plane).
    pub fn perform_lin_pln(&mut self, l: &Lin, p: &Pln, tolang: f64, tol: f64, len: f64) {
        self.done = false;
        let (a, b, c, d) = p.coefficients();
        let orig = *l.location();
        let (al, bl, cl) = l.direction().coord();
        let direc = a * al + b * bl + c * cl;
        let dis = a * orig.x() + b * orig.y() + c * orig.z() + d;
        self.parallel = false;
        if direc.abs() < tolang {
            self.parallel = true;
            if len != 0.0 && direc != 0.0 {
                let ap1 = Pnt::new(orig.x() - dis * a, orig.y() - dis * b, orig.z() - dis * c);
                let ap2 = Pnt::new(ap1.x() + len * al, ap1.y() + len * bl, ap1.z() + len * cl);
                if p.distance(&ap2) > tol {
                    self.parallel = false;
                }
            }
        }
        if self.parallel {
            self.inquadric = dis.abs() < tolang;
        } else {
            self.parallel = false;
            self.inquadric = false;
            self.nbpts = 1;
            self.paramonc[0] = -dis / direc;
            self.pnts[0] = Pnt::new(
                orig.x() + self.paramonc[0] * al,
                orig.y() + self.paramonc[0] * bl,
                orig.z() + self.paramonc[0] * cl,
            );
        }
        self.done = true;
    }

    /// Perform(gp_Circ, gp_Pln, Tolang, Tol): plane of the circle against the plane, then the line of
    /// intersection against the circle in 2D.
    pub fn perform_circ_pln(&mut self, c: &Circ, p: &Pln, tolang: f64, tol: f64) {
        self.done = false;
        let plconic = Pln::new(Ax3::from_ax2(c.position()));
        let int_p = QuadQuadGeo::pln_pln(&plconic, p, tolang, tol);
        if !int_p.is_done() {
            return;
        }
        match int_p.typeres {
            ResultType::Empty => {
                self.parallel = true;
                let distmax = p.distance(c.location()) + c.radius() * tolang;
                self.inquadric = distmax < tol;
                self.done = true;
            }
            ResultType::Same => {
                self.inquadric = true;
                self.done = true;
            }
            _ => {
                self.inquadric = false;
                self.parallel = false;
                let Ok(ligsol) = int_p.line(1) else { return };
                let v0 = Vec3::from_points(plconic.location(), ligsol.location());
                let axex = Vec3(plconic.position().x_direction().xyz());
                let axey = Vec3(plconic.position().y_direction().xyz());
                let ldir = Vec3(ligsol.direction().xyz());
                let orig = Pnt2d::new(axex.dot(&v0), axey.dot(&v0));
                let dire = dir2d(axex.dot(&ldir), axey.dot(&ldir));
                let ligs = Lin2d::new(orig, dire);
                let ax2d_bid = Ax2d::new(Pnt2d::new(0.0, 0.0), DX2D);
                let cir = Circ2d::from_parts_unchecked(Ax22d::from_ax2d(&ax2d_bid, true), c.radius());
                let int2d = AnaIntersection::lin_circ(&ligs, &cir);
                if !int2d.is_done() {
                    return;
                }
                self.nbpts = int2d.points().len() as i32;
                let loc = *plconic.location();
                for (i, ip) in int2d.points().iter().enumerate() {
                    let x = ip.value().x();
                    let y = ip.value().y();
                    self.pnts[i] = Pnt::new(
                        loc.x() + x * axex.x() + y * axey.x(),
                        loc.y() + x * axex.y() + y * axey.y(),
                        loc.z() + x * axex.z() + y * axey.z(),
                    );
                    self.paramonc[i] = ip.param_on_second().unwrap_or(0.0);
                }
                self.done = true;
            }
        }
    }
}
