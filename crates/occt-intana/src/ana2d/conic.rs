//! IntAna2d_Conic (IntAna2d_Conic.hxx/.cxx): a 2D conic in implicit form
//! A x^2 + B y^2 + 2 C x y + 2 D x + 2 E y + F = 0.

use occt_gp::{Ax2d, Circ2d, Elips2d, Hypr2d, Lin2d, Parab2d, XY};

/// IntAna2d_Conic
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Conic {
    a: f64,
    b: f64,
    c: f64,
    d: f64,
    e: f64,
    f: f64,
}

impl Conic {
    /// IntAna2d_Conic(gp_Lin2d): 2 D x + 2 E y + F with (D, E, F/2) the line's coefficients.
    pub fn from_lin(l: &Lin2d) -> Conic {
        let (d, e, f) = l.coefficients();
        Conic { a: 0.0, b: 0.0, c: 0.0, d, e, f: 2.0 * f }
    }
    fn from6(k: [f64; 6]) -> Conic {
        Conic { a: k[0], b: k[1], c: k[2], d: k[3], e: k[4], f: k[5] }
    }
    /// IntAna2d_Conic(gp_Circ2d)
    pub fn from_circ(c: &Circ2d) -> Conic {
        Self::from6(c.coefficients())
    }
    /// IntAna2d_Conic(gp_Elips2d)
    pub fn from_elips(e: &Elips2d) -> Conic {
        Self::from6(e.coefficients())
    }
    /// IntAna2d_Conic(gp_Parab2d)
    pub fn from_parab(p: &Parab2d) -> Conic {
        Self::from6(p.coefficients())
    }
    /// IntAna2d_Conic(gp_Hypr2d)
    pub fn from_hypr(h: &Hypr2d) -> Conic {
        Self::from6(h.coefficients())
    }
    /// Builds a conic from its six coefficients (A, B, C, D, E, F).
    pub fn from_coefficients(a: f64, b: f64, c: f64, d: f64, e: f64, f: f64) -> Conic {
        Conic { a, b, c, d, e, f }
    }
    /// Coefficients(A, B, C, D, E, F)
    #[inline]
    pub fn coefficients(&self) -> (f64, f64, f64, f64, f64, f64) {
        (self.a, self.b, self.c, self.d, self.e, self.f)
    }
    /// Value(X, Y)
    pub fn value(&self, x: f64, y: f64) -> f64 {
        let (a, b, c, d, e, f) = self.coefficients();
        a * x * x + b * y * y + 2. * c * x * y + 2. * d * x + 2. * e * y + f
    }
    /// Grad(X, Y)
    pub fn grad(&self, x: f64, y: f64) -> XY {
        let (a, b, c, d, e, _) = self.coefficients();
        XY::new(2. * a * x + 2. * c * y + 2. * d, 2. * b * y + 2. * c * x + 2. * e)
    }
    /// ValAndGrad(X, Y, Val, Grd)
    pub fn val_and_grad(&self, x: f64, y: f64) -> (f64, XY) {
        let (la, lb, lc, ld, le, lf) = self.coefficients();
        let g = XY::new(2. * la * x + 2. * lc * y + 2. * ld, 2. * lb * y + 2. * lc * x + 2. * le);
        let v = la * x * x + lb * y * y + 2. * lc * x * y + 2. * ld * x + 2. * le * y + lf;
        (v, g)
    }
    /// NewCoefficients(A..F, Axis): the coefficients of the same conic in the frame of `axis` (X along its
    /// direction, Y to the left).
    pub fn new_coefficients(&self, axis: &Ax2d) -> (f64, f64, f64, f64, f64, f64) {
        let (a, b, c, d, e, f) = self.coefficients();
        let (t11, t21) = axis.direction().coord();
        let (t13, t23) = axis.location().coord();
        let t22 = t11;
        let t12 = -t21;
        let a1 = t11 * (a * t11 + 2. * c * t21) + b * t21 * t21;
        let b1 = t12 * (a * t12 + 2. * c * t22) + b * t22 * t22;
        let c1 = t12 * (a * t11 + c * t21) + t22 * (c * t11 + b * t21);
        let d1 = t11 * (d + a * t13) + t21 * (e + c * t13) + t23 * (c * t11 + b * t21);
        let e1 = t12 * (d + a * t13) + t22 * (e + c * t13) + t23 * (c * t12 + b * t22);
        let f1 = f + t13 * (2.0 * d + a * t13) + t23 * (2.0 * e + 2.0 * c * t13 + b * t23);
        (a1, b1, c1, d1, e1, f1)
    }
}
