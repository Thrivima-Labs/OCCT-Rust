//! The implicit and parametric views of a conic used by the implicit/parametric intersector:
//! IntCurve_IConicTool (implicit equation, its gradient and the inverse parametrisation), IntCurve_PConic,
//! IntCurve_PConicTool and IntCurve_ProjectOnPConicTool.

use crate::error::Result;
use occt_gp::elclib;
use occt_gp::{Ax22d, Circ2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt2d, Trsf2d, Vec2d};
use std::f64::consts::PI;

/// The conic kinds (GeomAbs_CurveType restricted to conics).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ConicType {
    Line,
    Circle,
    Ellipse,
    Hyperbola,
    Parabola,
}

/// gp::OX2d()
#[inline]
fn ox2d() -> occt_gp::Ax2d {
    occt_gp::Ax2d::new(Pnt2d::new(0.0, 0.0), occt_gp::Dir2d::new(1.0, 0.0).unwrap())
}

/// IntCurve_IConicTool: a conic as an implicit curve F(x, y) = 0.
#[derive(Clone, Copy, Debug)]
pub struct IConicTool {
    prm1: f64,
    prm2: f64,
    prm3: f64,
    axis: Ax22d,
    abs_to_object: Trsf2d,
    typ: ConicType,
}

impl IConicTool {
    pub fn from_lin(line: &Lin2d) -> Self {
        let (a, b, c) = line.coefficients();
        IConicTool {
            prm1: a,
            prm2: b,
            prm3: c,
            axis: Ax22d::from_ax2d(line.position(), true),
            abs_to_object: Trsf2d::new(),
            typ: ConicType::Line,
        }
    }
    pub fn from_elips(e: &Elips2d) -> Self {
        let a = e.major_radius();
        let b = e.minor_radius();
        let axis = *e.axis();
        let mut t = Trsf2d::new();
        t.set_transformation(&ox2d(), &axis.x_axis());
        IConicTool { prm1: a, prm2: b, prm3: (a * a - b * b).sqrt(), axis, abs_to_object: t, typ: ConicType::Ellipse }
    }
    pub fn from_circ(c: &Circ2d) -> Self {
        let axis = *c.axis();
        let mut t = Trsf2d::new();
        t.set_transformation(&ox2d(), &axis.x_axis());
        IConicTool {
            prm1: c.radius(),
            prm2: axis.location().x(),
            prm3: axis.location().y(),
            axis,
            abs_to_object: t,
            typ: ConicType::Circle,
        }
    }
    pub fn from_parab(p: &Parab2d) -> Self {
        let f = p.focal();
        let axis = *p.axis();
        let mut t = Trsf2d::new();
        t.set_transformation(&ox2d(), &axis.x_axis());
        IConicTool { prm1: f, prm2: 4.0 * f, prm3: 0.0, axis, abs_to_object: t, typ: ConicType::Parabola }
    }
    pub fn from_hypr(h: &Hypr2d) -> Self {
        let axis = *h.axis();
        let mut t = Trsf2d::new();
        t.set_transformation(&ox2d(), &axis.x_axis());
        IConicTool {
            prm1: h.major_radius(),
            prm2: h.minor_radius(),
            prm3: 0.0,
            axis,
            abs_to_object: t,
            typ: ConicType::Hyperbola,
        }
    }
    #[inline]
    pub fn conic_type(&self) -> ConicType {
        self.typ
    }

    pub fn value(&self, x: f64) -> Pnt2d {
        match self.typ {
            ConicType::Line => elclib::line_value_2d(x, &self.axis.x_axis()),
            ConicType::Ellipse => elclib::ellipse_value_2d(x, &self.axis, self.prm1, self.prm2),
            ConicType::Circle => elclib::circle_value_2d(x, &self.axis, self.prm1),
            ConicType::Parabola => elclib::parabola_value_2d(x, &self.axis, self.prm1),
            ConicType::Hyperbola => elclib::hyperbola_value_2d(x, &self.axis, self.prm1, self.prm2),
        }
    }
    pub fn d1(&self, x: f64) -> (Pnt2d, Vec2d) {
        match self.typ {
            ConicType::Line => elclib::line_d1_2d(x, &self.axis.x_axis()),
            ConicType::Ellipse => elclib::ellipse_d1_2d(x, &self.axis, self.prm1, self.prm2),
            ConicType::Circle => elclib::circle_d1_2d(x, &self.axis, self.prm1),
            ConicType::Parabola => elclib::parabola_d1_2d(x, &self.axis, self.prm1),
            ConicType::Hyperbola => elclib::hyperbola_d1_2d(x, &self.axis, self.prm1, self.prm2),
        }
    }
    pub fn d2(&self, x: f64) -> (Pnt2d, Vec2d, Vec2d) {
        match self.typ {
            ConicType::Line => {
                let (p, t) = elclib::line_d1_2d(x, &self.axis.x_axis());
                (p, t, Vec2d::new(0.0, 0.0))
            }
            ConicType::Ellipse => elclib::ellipse_d2_2d(x, &self.axis, self.prm1, self.prm2),
            ConicType::Circle => elclib::circle_d2_2d(x, &self.axis, self.prm1),
            ConicType::Parabola => elclib::parabola_d2_2d(x, &self.axis, self.prm1),
            ConicType::Hyperbola => elclib::hyperbola_d2_2d(x, &self.axis, self.prm1, self.prm2),
        }
    }
    /// Distance: the (signed, approximate) implicit value at a point.
    pub fn distance(&self, p: &Pnt2d) -> f64 {
        match self.typ {
            ConicType::Line => self.prm1 * p.x() + self.prm2 * p.y() + self.prm3,
            ConicType::Ellipse => {
                let q = p.transformed(&self.abs_to_object);
                let x = q.x();
                let y = q.y() * (self.prm1 / self.prm2);
                (x * x + y * y).sqrt() - self.prm1
            }
            ConicType::Circle => {
                let dx = self.prm2 - p.x();
                let dy = self.prm3 - p.y();
                (dx * dx + dy * dy).sqrt() - self.prm1
            }
            ConicType::Parabola => {
                let q = p.transformed(&self.abs_to_object);
                q.y() * q.y() - self.prm2 * q.x()
            }
            ConicType::Hyperbola => {
                let q = p.transformed(&self.abs_to_object);
                let aa = self.prm1 * self.prm1;
                let bb = self.prm2 * self.prm2;
                if q.x() > 0.0 {
                    (q.x() * q.x()) / aa - (q.y() * q.y()) / bb - 1.0
                } else {
                    (-q.x() * q.x()) / aa - (q.y() * q.y()) / bb - 1.0
                }
            }
        }
    }
    /// `Object_To_Abs` = Abs_To_Object.Inverted(), recomputed at each use as in OCCT.
    #[inline]
    fn object_to_abs(&self) -> Trsf2d {
        self.abs_to_object.inverted().expect("rigid transformation")
    }
    pub fn grad_distance(&self, p: &Pnt2d) -> Vec2d {
        match self.typ {
            ConicType::Line => Vec2d::new(self.prm1, self.prm2),
            ConicType::Circle => {
                let q = p.transformed(&self.abs_to_object);
                let (mut gx, mut gy) = (0.0, 0.0);
                let (x, y) = (q.x(), q.y());
                let temp1 = (y * y + x * x).sqrt();
                if temp1 != 0.0 {
                    gx = x / temp1;
                    gy = y / temp1;
                }
                Vec2d::new(gx, gy).transformed(&self.object_to_abs())
            }
            ConicType::Ellipse => {
                let q = p.transformed(&self.abs_to_object);
                let (mut gx, mut gy) = (0.0, 0.0);
                let x = q.x();
                let y = q.y() * (self.prm1 / self.prm2);
                let temp1 = (y * y + x * x).sqrt();
                if temp1 != 0.0 {
                    gx = x / temp1;
                    gy = (y * (self.prm1 / self.prm2)) / temp1;
                }
                Vec2d::new(gx, gy).transformed(&self.object_to_abs())
            }
            ConicType::Parabola => {
                let q = p.transformed(&self.abs_to_object);
                Vec2d::new(-self.prm2, q.y() + q.y()).transformed(&self.object_to_abs())
            }
            ConicType::Hyperbola => {
                let q = p.transformed(&self.abs_to_object);
                let aa = self.prm1 * self.prm1;
                let bb = self.prm2 * self.prm2;
                Vec2d::new(2.0 * q.x().abs() / aa, -2.0 * q.y() / bb).transformed(&self.object_to_abs())
            }
        }
    }
    /// FindParameter: the parameter of the point of the conic nearest (in the conic's own sense) to P.
    pub fn find_parameter(&self, p: &Pnt2d) -> Result<f64> {
        Ok(match self.typ {
            ConicType::Line => elclib::line_parameter_2d(&self.axis.x_axis(), p),
            ConicType::Circle => {
                let mut prm = elclib::circle_parameter_2d(&self.axis, p);
                if prm < 0.0 {
                    prm += PI + PI;
                }
                prm
            }
            ConicType::Ellipse => {
                let mut prm = elclib::ellipse_parameter_2d(&self.axis, self.prm1, self.prm2, p)?;
                if prm < 0.0 {
                    prm += PI + PI;
                }
                prm
            }
            ConicType::Parabola => elclib::parabola_parameter_2d(&self.axis, p),
            ConicType::Hyperbola => elclib::hyperbola_parameter_2d(&self.axis, self.prm1, self.prm2, p),
        })
    }
}

/// IntCurve_PConic: a conic as a parametric curve, with the sampling density used to find roots on it.
#[derive(Clone, Copy, Debug)]
pub struct PConic {
    axe: Ax22d,
    prm1: f64,
    prm2: f64,
    eps_x: f64,
    accuracy: i32,
    typ: ConicType,
}

impl PConic {
    pub fn from_elips(e: &Elips2d) -> Self {
        PConic {
            axe: *e.axis(),
            prm1: e.major_radius(),
            prm2: e.minor_radius(),
            eps_x: 0.00000001,
            accuracy: 20,
            typ: ConicType::Ellipse,
        }
    }
    pub fn from_hypr(h: &Hypr2d) -> Self {
        PConic {
            axe: *h.axis(),
            prm1: h.major_radius(),
            prm2: h.minor_radius(),
            eps_x: 0.00000001,
            accuracy: 50,
            typ: ConicType::Hyperbola,
        }
    }
    pub fn from_circ(c: &Circ2d) -> Self {
        PConic { axe: *c.axis(), prm1: c.radius(), prm2: 0.0, eps_x: 0.00000001, accuracy: 20, typ: ConicType::Circle }
    }
    pub fn from_parab(p: &Parab2d) -> Self {
        PConic {
            axe: *p.axis(),
            prm1: p.focal(),
            prm2: 0.0,
            eps_x: 0.00000001,
            accuracy: 20,
            typ: ConicType::Parabola,
        }
    }
    pub fn from_lin(l: &Lin2d) -> Self {
        PConic {
            axe: Ax22d::from_ax2d(l.position(), true),
            prm1: 0.0,
            prm2: 0.0,
            eps_x: 0.00000001,
            accuracy: 20,
            typ: ConicType::Line,
        }
    }
    pub fn set_eps_x(&mut self, e: f64) {
        self.eps_x = e;
    }
    pub fn set_accuracy(&mut self, n: i32) {
        self.accuracy = n;
    }
    #[inline]
    pub fn conic_type(&self) -> ConicType {
        self.typ
    }
}

/// The operations the implicit/parametric intersector needs from the parametric curve: the curve tool
/// (IntCurve_PConicTool / Geom2dInt_Geom2dCurveTool) and the projection tool (IntCurve_ProjectOnPConicTool /
/// Geom2dInt_TheProjPCurOfGInter).
pub trait ParCurve {
    fn value(&self, u: f64) -> Result<Pnt2d>;
    fn d1(&self, u: f64) -> Result<(Pnt2d, Vec2d)>;
    /// D2 writes the normal only for curved kinds (PConicTool::D2 leaves it untouched for a line).
    fn d2(&self, u: f64, norm: &mut Vec2d) -> Result<(Pnt2d, Vec2d)>;
    fn eps_x(&self) -> f64;
    fn nb_samples(&self, u0: f64, u1: f64) -> Result<i32>;
    /// ProjectOnPCurveTool::FindParameter(C, P, Tol)
    fn find_parameter(&self, p: &Pnt2d, tol: f64) -> Result<f64>;
    /// ProjectOnPCurveTool::FindParameter(C, P, LowParameter, HighParameter, Tol)
    fn find_parameter_in(&self, p: &Pnt2d, lo: f64, hi: f64, tol: f64) -> Result<f64>;
}

impl PConic {
    fn raw_parameter(&self, p: &Pnt2d) -> Result<f64> {
        Ok(match self.typ {
            ConicType::Line => elclib::line_parameter_2d(&self.axe.x_axis(), p),
            ConicType::Circle => {
                let mut prm = elclib::circle_parameter_2d(&self.axe, p);
                if prm < 0.0 {
                    prm += PI + PI;
                }
                prm
            }
            ConicType::Ellipse => {
                let mut prm = elclib::ellipse_parameter_2d(&self.axe, self.prm1, self.prm2, p)?;
                if prm < 0.0 {
                    prm += PI + PI;
                }
                prm
            }
            ConicType::Parabola => elclib::parabola_parameter_2d(&self.axe, p),
            ConicType::Hyperbola => elclib::hyperbola_parameter_2d(&self.axe, self.prm1, self.prm2, p),
        })
    }
}

impl ParCurve for PConic {
    fn value(&self, x: f64) -> Result<Pnt2d> {
        Ok(match self.typ {
            ConicType::Line => elclib::line_value_2d(x, &self.axe.x_axis()),
            ConicType::Circle => elclib::circle_value_2d(x, &self.axe, self.prm1),
            ConicType::Ellipse => elclib::ellipse_value_2d(x, &self.axe, self.prm1, self.prm2),
            ConicType::Parabola => elclib::parabola_value_2d(x, &self.axe, self.prm1),
            ConicType::Hyperbola => elclib::hyperbola_value_2d(x, &self.axe, self.prm1, self.prm2),
        })
    }
    fn d1(&self, u: f64) -> Result<(Pnt2d, Vec2d)> {
        Ok(match self.typ {
            ConicType::Line => elclib::line_d1_2d(u, &self.axe.x_axis()),
            ConicType::Circle => elclib::circle_d1_2d(u, &self.axe, self.prm1),
            ConicType::Ellipse => elclib::ellipse_d1_2d(u, &self.axe, self.prm1, self.prm2),
            ConicType::Parabola => elclib::parabola_d1_2d(u, &self.axe, self.prm1),
            ConicType::Hyperbola => elclib::hyperbola_d1_2d(u, &self.axe, self.prm1, self.prm2),
        })
    }
    fn d2(&self, u: f64, norm: &mut Vec2d) -> Result<(Pnt2d, Vec2d)> {
        let (p, t, n) = match self.typ {
            ConicType::Line => return Ok(elclib::line_d1_2d(u, &self.axe.x_axis())),
            ConicType::Circle => elclib::circle_d2_2d(u, &self.axe, self.prm1),
            ConicType::Ellipse => elclib::ellipse_d2_2d(u, &self.axe, self.prm1, self.prm2),
            ConicType::Parabola => elclib::parabola_d2_2d(u, &self.axe, self.prm1),
            ConicType::Hyperbola => elclib::hyperbola_d2_2d(u, &self.axe, self.prm1, self.prm2),
        };
        *norm = n;
        Ok((p, t))
    }
    fn eps_x(&self) -> f64 {
        self.eps_x
    }
    fn nb_samples(&self, _u0: f64, _u1: f64) -> Result<i32> {
        Ok(self.accuracy)
    }
    fn find_parameter(&self, p: &Pnt2d, _tol: f64) -> Result<f64> {
        self.raw_parameter(p)
    }
    fn find_parameter_in(&self, p: &Pnt2d, lo: f64, hi: f64, _tol: f64) -> Result<f64> {
        let (pinf, psup) = if lo > hi { (hi, lo) } else { (lo, hi) };
        let prm = self.raw_parameter(p)?;
        if pinf != psup {
            if prm < pinf {
                return Ok(pinf);
            }
            if prm > psup {
                return Ok(psup);
            }
        }
        Ok(prm)
    }
}
