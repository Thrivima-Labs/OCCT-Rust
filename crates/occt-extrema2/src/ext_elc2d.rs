//! Extrema_ExtElC2d (Extrema_ExtElC2d.cxx): extrema between two 2D elementary curves. Line/line (parallel or the
//! intersection), line against a circle, ellipse, hyperbola or parabola (the point where the conic's tangent is
//! parallel to the line), circle/circle (the four points on the line of centres, or "parallel" when concentric),
//! circle against an ellipse, hyperbola or parabola (Extrema_ExtPElC2d from the circle's centre, then onto the
//! circle).

use occt_gp::{elclib, precision, Circ2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt2d, Vec2d};
use std::f64::consts::PI;

use crate::extrema2d::{ExtPElC2d, POnCurv2d};
use crate::{Error, Result};

const REAL_EPSILON: f64 = f64::EPSILON;

/// Extrema_ExtElC2d
#[derive(Clone, Debug)]
pub struct ExtElC2d {
    done: bool,
    is_par: bool,
    nb: usize,
    sq: [f64; 8],
    pts: [(POnCurv2d, POnCurv2d); 8],
}

impl Default for ExtElC2d {
    fn default() -> Self {
        ExtElC2d {
            done: false,
            is_par: false,
            nb: 0,
            sq: [f64::MAX; 8],
            pts: [(POnCurv2d::default(), POnCurv2d::default()); 8],
        }
    }
}

impl ExtElC2d {
    fn push(&mut self, sq: f64, p1: POnCurv2d, p2: POnCurv2d) {
        self.sq[self.nb] = sq;
        self.pts[self.nb] = (p1, p2);
        self.nb += 1;
    }

    /// Extrema_ExtElC2d(gp_Lin2d, gp_Lin2d, Tol)
    pub fn lin_lin(c1: &Lin2d, c2: &Lin2d) -> Result<Self> {
        let mut r = ExtElC2d::default();
        let d1 = Vec2d::from_dir(c1.direction());
        let d2 = Vec2d::from_dir(c2.direction());
        if d1.is_parallel(&d2, precision::angular())? {
            r.is_par = true;
            r.sq[0] = c2.square_distance(c1.location());
            r.nb = 1;
        } else {
            let p1p2 = Vec2d::from_points(c1.location(), c2.location());
            let delim = 1.0 / d1.crossed(&d2);
            let par1 = p1p2.crossed(&d2) * delim;
            let par2 = -d1.crossed(&p1p2) * delim;
            let p1 = elclib::value_lin2d(par1, c1);
            let p2 = elclib::value_lin2d(par2, c2);
            r.push(0.0, POnCurv2d::new(par1, p1), POnCurv2d::new(par2, p2));
        }
        r.done = true;
        Ok(r)
    }

    /// The shared tail of the line/circle and line/ellipse constructors.
    fn lin_conic_two(&mut self, c1: &Lin2d, teta: [f64; 2], value: impl Fn(f64) -> Pnt2d) {
        let d = Vec2d::from_dir(c1.direction());
        let o1 = *c1.location();
        for t in teta {
            let p2 = value(t);
            let u1 = Vec2d::from_points(&o1, &p2).dot(&d);
            let p1 = elclib::value_lin2d(u1, c1);
            self.push(p1.square_distance(&p2), POnCurv2d::new(u1, p1), POnCurv2d::new(t, p2));
        }
        self.done = true;
    }

    /// Extrema_ExtElC2d(gp_Lin2d, gp_Circ2d, Tol)
    pub fn lin_circ(c1: &Lin2d, c2: &Circ2d) -> Self {
        let mut r = ExtElC2d::default();
        let d = c1.direction();
        let x2 = *c2.x_axis().direction();
        let y2 = *c2.y_axis().direction();
        let dx = d.dot(&x2);
        let dy = d.dot(&y2);
        let mut teta = [0.0; 2];
        if dy.abs() <= REAL_EPSILON {
            teta[0] = PI / 2.0;
        } else {
            teta[0] = (-dx / dy).atan();
        }
        teta[1] = teta[0] + PI;
        if teta[0] < 0.0 {
            teta[0] += 2.0 * PI;
        }
        r.lin_conic_two(c1, teta, |t| elclib::value_circ2d(t, c2));
        r
    }

    /// Extrema_ExtElC2d(gp_Lin2d, gp_Elips2d)
    pub fn lin_elips(c1: &Lin2d, c2: &Elips2d) -> Self {
        let mut r = ExtElC2d::default();
        let d = c1.direction();
        let x2 = *c2.x_axis().direction();
        let y2 = *c2.y_axis().direction();
        let dx = d.dot(&x2);
        let dy = d.dot(&y2);
        let (r1, r2) = (c2.major_radius(), c2.minor_radius());
        let mut teta = [0.0; 2];
        if dy.abs() <= REAL_EPSILON {
            teta[0] = PI / 2.0;
        } else {
            teta[0] = (-dx * r2 / (dy * r1)).atan();
        }
        teta[1] = teta[0] + PI;
        if teta[0] < 0.0 {
            teta[0] += 2.0 * PI;
        }
        r.lin_conic_two(c1, teta, |t| elclib::value_elips2d(t, c2));
        r
    }

    /// Extrema_ExtElC2d(gp_Lin2d, gp_Hypr2d)
    pub fn lin_hypr(c1: &Lin2d, c2: &Hypr2d) -> Self {
        let mut r = ExtElC2d::default();
        let d = c1.direction();
        let x2 = *c2.x_axis().direction();
        let y2 = *c2.y_axis().direction();
        let dx = d.dot(&x2);
        let dy = d.dot(&y2);
        let (rr, r_) = (c2.major_radius(), c2.minor_radius());
        let mut u2 = 0.0;
        if dy.abs() < REAL_EPSILON {
            return r;
        }
        if (rr - r_ * dx / dy).abs() < REAL_EPSILON {
            return r;
        }
        let v2 = (rr + r_ * dx / dy) / (rr - r_ * dx / dy);
        if v2 > 0.0 {
            u2 = v2.sqrt().ln();
        }
        let p2 = elclib::value_hypr2d(u2, c2);
        let u1 = Vec2d::from_points(c1.location(), &p2).dot(&Vec2d::from_dir(d));
        let p1 = elclib::value_lin2d(u1, c1);
        r.push(p1.square_distance(&p2), POnCurv2d::new(u1, p1), POnCurv2d::new(u2, p2));
        r.done = true;
        r
    }

    /// Extrema_ExtElC2d(gp_Lin2d, gp_Parab2d)
    pub fn lin_parab(c1: &Lin2d, c2: &Parab2d) -> Self {
        let mut r = ExtElC2d::default();
        let d = c1.direction();
        let x2 = *c2.mirror_axis().direction();
        let y2 = *c2.axis().y_axis().direction();
        let dx = d.dot(&x2);
        let dy = d.dot(&y2);
        let p = c2.parameter();
        if dy.abs() < REAL_EPSILON {
            return r;
        }
        let u2 = dx * p / dy;
        let p2 = elclib::value_parab2d(u2, c2);
        let u1 = Vec2d::from_points(c1.location(), &p2).dot(&Vec2d::from_dir(d));
        let p1 = elclib::value_lin2d(u1, c1);
        r.push(p1.square_distance(&p2), POnCurv2d::new(u1, p1), POnCurv2d::new(u2, p2));
        r.done = true;
        r
    }

    /// Extrema_ExtElC2d(gp_Circ2d, gp_Circ2d)
    pub fn circ_circ(c1: &Circ2d, c2: &Circ2d) -> Self {
        let mut r = ExtElC2d { done: true, ..Default::default() };
        let o1 = *c1.location();
        let o2 = *c2.location();
        let do1o2 = Vec2d::from_points(&o1, &o2);
        let sqd = do1o2.square_magnitude();
        if sqd < precision::square_confusion() {
            r.is_par = true;
            r.nb = 1;
            let dr = c1.radius() - c2.radius();
            r.sq[0] = dr * dr;
            return r;
        }
        let (r1, r2) = (c1.radius(), c2.radius());
        let o1o2 = do1o2.divided(sqd.sqrt());
        let p1 = [o1.translated(&(r1 * o1o2)), o1.translated(&(-r1 * o1o2))];
        let us1 = [elclib::parameter_circ2d(c1, &p1[0]), elclib::parameter_circ2d(c1, &p1[1])];
        let p2 = [o2.translated(&(r2 * o1o2)), o2.translated(&(-r2 * o1o2))];
        let us2 = [elclib::parameter_circ2d(c2, &p2[0]), elclib::parameter_circ2d(c2, &p2[1])];
        for no in 0..2 {
            for kk in 0..2 {
                r.push(p2[kk].square_distance(&p1[no]), POnCurv2d::new(us1[no], p1[no]), POnCurv2d::new(us2[kk], p2[kk]));
            }
        }
        r
    }

    /// The circle against a conic: the conic's extrema from the circle's centre, then each onto the circle.
    fn circ_conic(c1: &Circ2d, ext: &ExtPElC2d) -> Result<Self> {
        let mut r = ExtElC2d::default();
        if ext.is_done() {
            for i in 1..=ext.nb_ext()? {
                let mut ec = ExtPElC2d::new();
                ec.perform_circ(&ext.point(i)?.value(), c1, precision::confusion(), 0.0, 2.0 * PI)?;
                if ec.is_done() {
                    for j in 1..=ec.nb_ext()? {
                        r.push(ec.square_distance(j)?, ec.point(j)?, ext.point(i)?);
                    }
                }
                r.done = true;
            }
        }
        Ok(r)
    }

    /// Extrema_ExtElC2d(gp_Circ2d, gp_Elips2d)
    pub fn circ_elips(c1: &Circ2d, c2: &Elips2d) -> Result<Self> {
        let mut e = ExtPElC2d::new();
        e.perform_elips(c1.location(), c2, precision::confusion(), 0.0, 2.0 * PI)?;
        Self::circ_conic(c1, &e)
    }

    /// Extrema_ExtElC2d(gp_Circ2d, gp_Hypr2d)
    pub fn circ_hypr(c1: &Circ2d, c2: &Hypr2d) -> Result<Self> {
        let mut e = ExtPElC2d::new();
        e.perform_hypr(c1.location(), c2, precision::confusion(), -f64::MAX, f64::MAX)?;
        Self::circ_conic(c1, &e)
    }

    /// Extrema_ExtElC2d(gp_Circ2d, gp_Parab2d)
    pub fn circ_parab(c1: &Circ2d, c2: &Parab2d) -> Result<Self> {
        let mut e = ExtPElC2d::new();
        e.perform_parab(c1.location(), c2, precision::confusion(), -f64::MAX, f64::MAX)?;
        Self::circ_conic(c1, &e)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_parallel(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtElC2d::IsParallel"));
        }
        Ok(self.is_par)
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtElC2d::NbExt"));
        }
        Ok(self.nb as i32)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtElC2d::SquareDistance"));
        }
        Ok(self.sq[(n - 1) as usize])
    }
    pub fn points(&self, n: i32) -> Result<(POnCurv2d, POnCurv2d)> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtElC2d::Points"));
        }
        Ok(self.pts[(n - 1) as usize])
    }
}
