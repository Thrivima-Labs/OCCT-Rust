//! IntAna_Quadric (IntAna_Quadric.hxx/.cxx): a quadric in implicit form
//! CXX x^2 + CYY y^2 + CZZ z^2 + 2 (CXY xy + CXZ xz + CYZ yz) + 2 (CX x + CY y + CZ z) + CCte = 0,
//! plus its special points (cone apex, sphere poles) for IntAna_IntQuadQuad.

use crate::util::sin_alone;
use occt_gp::{elslib, Ax3, Cone, Cylinder, Pln, Pnt, Sphere, Trsf};
use std::f64::consts::FRAC_PI_2;

/// IntAna_Quadric
#[derive(Clone, Debug, PartialEq)]
pub struct Quadric {
    cxx: f64,
    cyy: f64,
    czz: f64,
    cxy: f64,
    cxz: f64,
    cyz: f64,
    cx: f64,
    cy: f64,
    cz: f64,
    ccte: f64,
    special_points: Vec<Pnt>,
}

impl Default for Quadric {
    /// IntAna_Quadric(): the empty quadric 1 = 0.
    fn default() -> Self {
        Quadric {
            cxx: 0.0,
            cyy: 0.0,
            czz: 0.0,
            cxy: 0.0,
            cxz: 0.0,
            cyz: 0.0,
            cx: 0.0,
            cy: 0.0,
            cz: 0.0,
            ccte: 1.0,
            special_points: Vec::new(),
        }
    }
}

impl From<&Pln> for Quadric {
    fn from(p: &Pln) -> Self {
        Quadric::from_pln(p)
    }
}

impl Quadric {
    /// IntAna_Quadric(gp_Pln)
    pub fn from_pln(p: &Pln) -> Quadric {
        let mut q = Quadric::default();
        q.set_pln(p);
        q
    }
    /// IntAna_Quadric(gp_Cylinder)
    pub fn from_cylinder(c: &Cylinder) -> Quadric {
        let mut q = Quadric::default();
        q.set_cylinder(c);
        q
    }
    /// IntAna_Quadric(gp_Cone)
    pub fn from_cone(c: &Cone) -> Quadric {
        let mut q = Quadric::default();
        q.set_cone(c);
        q
    }
    /// IntAna_Quadric(gp_Sphere)
    pub fn from_sphere(s: &Sphere) -> Quadric {
        let mut q = Quadric::default();
        q.set_sphere(s);
        q
    }
    /// Builds a quadric from its ten coefficients, without special points.
    #[allow(clippy::too_many_arguments)]
    pub fn from_coefficients(
        cxx: f64,
        cyy: f64,
        czz: f64,
        cxy: f64,
        cxz: f64,
        cyz: f64,
        cx: f64,
        cy: f64,
        cz: f64,
        ccte: f64,
    ) -> Quadric {
        Quadric { cxx, cyy, czz, cxy, cxz, cyz, cx, cy, cz, ccte, special_points: Vec::new() }
    }
    fn set10(&mut self, k: [f64; 10]) {
        [self.cxx, self.cyy, self.czz, self.cxy, self.cxz, self.cyz, self.cx, self.cy, self.cz, self.ccte] = k;
    }
    /// SetQuadric(gp_Pln): A x + B y + C z + D read as 2 (CX x + CY y + CZ z) + CCte.
    pub fn set_pln(&mut self, p: &Pln) {
        let (a, b, c, d) = p.coefficients();
        self.cx = a * 0.5;
        self.cy = b * 0.5;
        self.cz = c * 0.5;
        self.ccte = d;
        self.cxx = 0.0;
        self.cyy = 0.0;
        self.czz = 0.0;
        self.cxy = 0.0;
        self.cxz = 0.0;
        self.cyz = 0.0;
    }
    /// SetQuadric(gp_Cylinder)
    pub fn set_cylinder(&mut self, c: &Cylinder) {
        self.set10(c.coefficients());
    }
    /// SetQuadric(gp_Cone): also appends the apex to the special points.
    pub fn set_cone(&mut self, c: &Cone) {
        self.set10(c.coefficients());
        let v = -c.ref_radius() / sin_alone(c.semi_angle());
        self.special_points.push(elslib::value_cone(0.0, v, c));
    }
    /// SetQuadric(gp_Sphere): also appends the two poles to the special points.
    pub fn set_sphere(&mut self, s: &Sphere) {
        self.set10(s.coefficients());
        self.special_points.push(elslib::value_sphere(0.0, -FRAC_PI_2, s));
        self.special_points.push(elslib::value_sphere(0.0, FRAC_PI_2, s));
    }
    /// Coefficients(): (CXX, CYY, CZZ, CXY, CXZ, CYZ, CX, CY, CZ, CCte).
    #[inline]
    pub fn coefficients(&self) -> [f64; 10] {
        [self.cxx, self.cyy, self.czz, self.cxy, self.cxz, self.cyz, self.cx, self.cy, self.cz, self.ccte]
    }
    /// SpecialPoints()
    #[inline]
    pub fn special_points(&self) -> &[Pnt] {
        &self.special_points
    }
    /// NewCoefficients(..., Axis): the coefficients `k` (in Coefficients() order) expressed in the frame `axis`.
    pub fn new_coefficients_of(k: [f64; 10], axis: &Ax3) -> [f64; 10] {
        let [cxx_, cyy_, czz_, cxy_, cxz_, cyz_, cx_, cy_, cz_, ccte_] = k;
        let mut trans = Trsf::default();
        trans.set_transformation_to(axis);
        // gp_Trsf::Invert cannot fail on a frame change (scale 1).
        let _ = trans.invert();
        let v = |r: i32, c: i32| trans.value(r, c).unwrap_or(0.0);
        let (t11, t12, t13, t14) = (v(1, 1), v(1, 2), v(1, 3), v(1, 4));
        let (t21, t22, t23, t24) = (v(2, 1), v(2, 2), v(2, 3), v(2, 4));
        let (t31, t32, t33, t34) = (v(3, 1), v(3, 2), v(3, 3), v(3, 4));

        let t11_p2 = t11 * t11;
        let t21_p2 = t21 * t21;
        let t31_p2 = t31 * t31;
        let t12_p2 = t12 * t12;
        let t22_p2 = t22 * t22;
        let t32_p2 = t32 * t32;
        let t13_p2 = t13 * t13;
        let t23_p2 = t23 * t23;
        let t33_p2 = t33 * t33;
        let t14_p2 = t14 * t14;
        let t24_p2 = t24 * t24;
        let t34_p2 = t34 * t34;

        let ccte = ccte_
            + t14_p2 * cxx_
            + t24_p2 * cyy_
            + t34_p2 * czz_
            + 2.0 * (t14 * (cx_ + t24 * cxy_ + t34 * cxz_) + t24 * (cy_ + t34 * cyz_) + t34 * cz_);

        let cxx = t11_p2 * cxx_
            + t21_p2 * cyy_
            + t31_p2 * czz_
            + 2.0 * (t11 * (t21 * cxy_ + t31 * cxz_) + t21 * t31 * cyz_);

        let cyy = t12_p2 * cxx_
            + t22_p2 * cyy_
            + t32_p2 * czz_
            + 2.0 * (t12 * (t22 * cxy_ + t32 * cxz_) + t22 * t32 * cyz_);

        let czz = t13_p2 * cxx_
            + t33_p2 * czz_
            + t23_p2 * cyy_
            + 2.0 * (t13 * (t23 * cxy_ + t33 * cxz_) + t23 * t33 * cyz_);

        let cz = t13 * cx_
            + t13 * (t14 * cxx_ + t24 * cxy_ + t34 * cxz_)
            + t14 * (t23 * cxy_ + t33 * cxz_)
            + t23 * (cy_ + t24 * cyy_ + t34 * cyz_)
            + t33 * (t24 * cyz_ + cz_ + t34 * czz_);

        let cx = t11 * (cx_ + t14 * cxx_ + t24 * cxy_ + t34 * cxz_)
            + t14 * (t21 * cxy_ + t31 * cxz_)
            + t21 * (cy_ + t24 * cyy_ + t34 * cyz_)
            + t31 * (t24 * cyz_ + cz_ + t34 * czz_);

        let cxy = t11 * (t12 * cxx_ + t22 * cxy_ + t32 * cxz_)
            + t12 * (t21 * cxy_ + t31 * cxz_)
            + t21 * (t22 * cyy_ + t32 * cyz_)
            + t31 * (t22 * cyz_ + t32 * czz_);

        let cxz = t11 * (t13 * cxx_ + t23 * cxy_ + t33 * cxz_)
            + t13 * (t21 * cxy_ + t31 * cxz_)
            + t21 * (t23 * cyy_ + t33 * cyz_)
            + t31 * (t23 * cyz_ + t33 * czz_);

        let cy = t12 * (cx_ + t14 * cxx_ + t24 * cxy_ + t34 * cxz_)
            + t14 * (t22 * cxy_ + t32 * cxz_)
            + t22 * (cy_ + t24 * cyy_ + t34 * cyz_)
            + t32 * (cz_ + t24 * cyz_ + t34 * czz_);

        let cyz = t12 * (t13 * cxx_ + t23 * cxy_ + t33 * cxz_)
            + t13 * (t22 * cxy_ + t32 * cxz_)
            + t22 * (t23 * cyy_ + t33 * cyz_)
            + t32 * (t23 * cyz_ + t33 * czz_);

        [cxx, cyy, czz, cxy, cxz, cyz, cx, cy, cz, ccte]
    }
    /// NewCoefficients(..., Axis) applied to this quadric's own coefficients (how every OCCT caller uses it).
    #[inline]
    pub fn new_coefficients(&self, axis: &Ax3) -> [f64; 10] {
        Self::new_coefficients_of(self.coefficients(), axis)
    }
}
