//! IntAna_Curve (IntAna_Curve.hxx/.cxx): one branch of the intersection of a cylinder or a cone with a quadric,
//! parametrised by the angle `theta` on the cylinder/cone. For each theta the height on the surface is a root of
//! A(theta) z^2 + B(theta) z + C(theta) = 0; a "two curves" branch runs theta forward over the domain then back,
//! taking the other root.

use crate::error::{Error, Result};
use crate::util::{epsilon, sin_alone, sin_cos};
use occt_gp::precision::{self, REAL_LAST};
use occt_gp::{elslib, Ax3, Cone, Cylinder, Pnt, Vec3};
use std::f64::consts::PI;

/// GeomAbs_SurfaceType, restricted to the values IntAna_Curve uses.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum QuadricType {
    Cylinder,
    Cone,
    /// Never set by IntAna; kept for InternalValue's switch.
    #[allow(dead_code)]
    Sphere,
    Other,
}

/// IntAna_Curve
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Curve {
    z0_cte: f64,
    z0_sin: f64,
    z0_cos: f64,
    z0_sin_sin: f64,
    z0_cos_cos: f64,
    z0_cos_sin: f64,
    z1_cte: f64,
    z1_sin: f64,
    z1_cos: f64,
    z1_sin_sin: f64,
    z1_cos_cos: f64,
    z1_cos_sin: f64,
    z2_cte: f64,
    z2_sin: f64,
    z2_cos: f64,
    z2_sin_sin: f64,
    z2_cos_cos: f64,
    z2_cos_sin: f64,
    two_curves: bool,
    take_z_positive: bool,
    tolerance: f64,
    domain_inf: f64,
    domain_sup: f64,
    restricted_inf: bool,
    restricted_sup: bool,
    firstbounded: bool,
    lastbounded: bool,
    typequadric: QuadricType,
    r_cyl: f64,
    angle: f64,
    ax3: Ax3,
    first_parameter: f64,
    last_parameter: f64,
}

impl Default for Curve {
    fn default() -> Self {
        Curve {
            z0_cte: 0.0,
            z0_sin: 0.0,
            z0_cos: 0.0,
            z0_sin_sin: 0.0,
            z0_cos_cos: 0.0,
            z0_cos_sin: 0.0,
            z1_cte: 0.0,
            z1_sin: 0.0,
            z1_cos: 0.0,
            z1_sin_sin: 0.0,
            z1_cos_cos: 0.0,
            z1_cos_sin: 0.0,
            z2_cte: 0.0,
            z2_sin: 0.0,
            z2_cos: 0.0,
            z2_sin_sin: 0.0,
            z2_cos_cos: 0.0,
            z2_cos_sin: 0.0,
            two_curves: false,
            take_z_positive: false,
            tolerance: 0.0,
            domain_inf: 0.0,
            domain_sup: 0.0,
            restricted_inf: false,
            restricted_sup: false,
            firstbounded: false,
            lastbounded: false,
            typequadric: QuadricType::Other,
            r_cyl: 0.0,
            angle: 0.0,
            ax3: Ax3::default(),
            first_parameter: 0.0,
            last_parameter: 0.0,
        }
    }
}

/// The outputs of InternalUVValue.
#[derive(Clone, Copy, Debug, Default)]
struct Uv {
    param1: f64,
    param2: f64,
    a: f64,
    #[allow(dead_code)]
    b: f64,
    #[allow(dead_code)]
    c: f64,
    signe_sqrt_dis: f64,
}

impl Curve {
    /// SetConeQuadValues: the quadric coefficients are given in the frame of the cone's apex.
    #[allow(clippy::too_many_arguments)]
    pub fn set_cone_quad_values(
        &mut self,
        cone: &Cone,
        q: [f64; 10],
        tol: f64,
        dom_inf: f64,
        dom_sup: f64,
        twocurves: bool,
        takezpositive: bool,
    ) {
        let [qxx, qyy, qzz, qxy, qxz, qyz, qx, qy, qz, q1] = q;
        self.ax3 = *cone.position();
        self.r_cyl = cone.ref_radius();
        self.angle = cone.semi_angle();
        let un_sur_tg_angle = 1.0 / cone.semi_angle().tan();
        self.typequadric = QuadricType::Cone;
        self.two_curves = twocurves;
        self.take_z_positive = takezpositive;
        self.z0_cte = q1;
        self.z0_sin = 0.0;
        self.z0_cos = 0.0;
        self.z0_cos_cos = 0.0;
        self.z0_sin_sin = 0.0;
        self.z0_cos_sin = 0.0;
        self.z1_cte = 2.0 * un_sur_tg_angle * qz;
        self.z1_sin = qy + qy;
        self.z1_cos = qx + qx;
        self.z1_cos_cos = 0.0;
        self.z1_sin_sin = 0.0;
        self.z1_cos_sin = 0.0;
        self.z2_cte = qzz * un_sur_tg_angle * un_sur_tg_angle;
        self.z2_sin = (un_sur_tg_angle + un_sur_tg_angle) * qyz;
        self.z2_cos = (un_sur_tg_angle + un_sur_tg_angle) * qxz;
        self.z2_cos_cos = qxx;
        self.z2_sin_sin = qyy;
        self.z2_cos_sin = qxy;
        self.set_domain_fields(tol, dom_inf, dom_sup);
    }

    /// SetCylinderQuadValues: the quadric coefficients are given in the cylinder's frame.
    #[allow(clippy::too_many_arguments)]
    pub fn set_cylinder_quad_values(
        &mut self,
        cyl: &Cylinder,
        q: [f64; 10],
        tol: f64,
        dom_inf: f64,
        dom_sup: f64,
        twocurves: bool,
        takezpositive: bool,
    ) {
        let [qxx, qyy, qzz, qxy, qxz, qyz, qx, qy, qz, q1] = q;
        self.ax3 = *cyl.position();
        self.r_cyl = cyl.radius();
        self.typequadric = QuadricType::Cylinder;
        self.two_curves = twocurves;
        self.take_z_positive = takezpositive;
        let r = self.r_cyl;
        let rcylmul2 = r + r;
        self.z0_cte = q1;
        self.z0_sin = rcylmul2 * qy;
        self.z0_cos = rcylmul2 * qx;
        self.z0_cos_cos = qxx * r * r;
        self.z0_sin_sin = qyy * r * r;
        self.z0_cos_sin = r * r * qxy;
        self.z1_cte = qz + qz;
        self.z1_sin = rcylmul2 * qyz;
        self.z1_cos = rcylmul2 * qxz;
        self.z1_cos_cos = 0.0;
        self.z1_sin_sin = 0.0;
        self.z1_cos_sin = 0.0;
        self.z2_cte = qzz;
        self.z2_sin = 0.0;
        self.z2_cos = 0.0;
        self.z2_cos_cos = 0.0;
        self.z2_sin_sin = 0.0;
        self.z2_cos_sin = 0.0;
        self.set_domain_fields(tol, dom_inf, dom_sup);
    }

    fn set_domain_fields(&mut self, tol: f64, dom_inf: f64, dom_sup: f64) {
        self.tolerance = tol;
        self.domain_inf = dom_inf;
        self.domain_sup = dom_sup;
        self.restricted_inf = true;
        self.restricted_sup = true;
        self.firstbounded = false;
        self.lastbounded = false;
        self.first_parameter = self.domain_inf;
        self.last_parameter =
            if self.two_curves { self.domain_sup + self.domain_sup - self.domain_inf } else { self.domain_sup };
    }

    /// IsOpen()
    #[inline]
    pub fn is_open(&self) -> bool {
        self.restricted_inf && self.restricted_sup
    }
    /// Domain(): Standard_DomainError unless both ends are restricted.
    pub fn domain(&self) -> Result<(f64, f64)> {
        if self.restricted_inf && self.restricted_sup {
            Ok((self.first_parameter, self.last_parameter))
        } else {
            Err(Error::Domain)
        }
    }
    /// IsConstant(): always false.
    #[inline]
    pub fn is_constant(&self) -> bool {
        false
    }
    /// IsFirstOpen()
    #[inline]
    pub fn is_first_open(&self) -> bool {
        self.firstbounded
    }
    /// IsLastOpen()
    #[inline]
    pub fn is_last_open(&self) -> bool {
        self.lastbounded
    }
    /// SetIsFirstOpen()
    #[inline]
    pub fn set_is_first_open(&mut self, flag: bool) {
        self.firstbounded = flag;
    }
    /// SetIsLastOpen()
    #[inline]
    pub fn set_is_last_open(&mut self, flag: bool) {
        self.lastbounded = flag;
    }
    /// SetDomain(): Standard_DomainError when theLast <= theFirst.
    pub fn set_domain(&mut self, first: f64, last: f64) -> Result<()> {
        if last <= first {
            return Err(Error::Domain);
        }
        self.first_parameter = first;
        self.last_parameter = last;
        Ok(())
    }
    /// The raw fields, for comparison with OCCT: (Z0.., Z1.., Z2.. in declaration order, Tolerance, DomainInf,
    /// DomainSup, RCyl, Angle, first parameter, last parameter).
    pub fn coefficients(&self) -> [f64; 25] {
        [
            self.z0_cte,
            self.z0_sin,
            self.z0_cos,
            self.z0_sin_sin,
            self.z0_cos_cos,
            self.z0_cos_sin,
            self.z1_cte,
            self.z1_sin,
            self.z1_cos,
            self.z1_sin_sin,
            self.z1_cos_cos,
            self.z1_cos_sin,
            self.z2_cte,
            self.z2_sin,
            self.z2_cos,
            self.z2_sin_sin,
            self.z2_cos_cos,
            self.z2_cos_sin,
            self.tolerance,
            self.domain_inf,
            self.domain_sup,
            self.r_cyl,
            self.angle,
            self.first_parameter,
            self.last_parameter,
        ]
    }
    /// The flags (TwoCurves, TakeZPositive).
    #[inline]
    pub fn flags(&self) -> (bool, bool) {
        (self.two_curves, self.take_z_positive)
    }

    /// InternalUVValue: (U, V) on the cylinder/cone at `theta`, with A, B, C of the quadratic in V.
    /// Standard_DomainError outside the domain.
    fn internal_uv_value(&self, theta: f64, signe_sqrt_dis_in: f64) -> Result<Uv> {
        let rel_tolp = 1.0 + epsilon(1.0);
        let rel_tolm = 1.0 - epsilon(1.0);
        let d_t = 100.0 * epsilon(self.domain_sup + self.domain_sup - self.domain_inf);
        let mut th = theta;
        let mut second_solution = false;
        if (th < self.domain_inf * rel_tolm)
            || ((th > self.domain_sup * rel_tolp) && !self.two_curves)
            || (th > (self.domain_sup + self.domain_sup - self.domain_inf) * rel_tolp)
        {
            return Err(Error::Domain);
        }
        if (th - self.domain_sup).abs() < d_t {
            th = self.domain_sup;
        } else if th > self.domain_sup {
            th = self.domain_sup + self.domain_sup - th;
            second_solution = true;
        }
        let param1 = th;
        if !self.two_curves {
            second_solution = self.take_z_positive;
        }
        let (sint, cost) = sin_cos(th);
        let (sin2t, cos2t) = sin_cos(th + th);
        let a = self.z2_cte
            + sint * (self.z2_sin + sint * self.z2_sin_sin)
            + cost * (self.z2_cos + cost * self.z2_cos_cos)
            + self.z2_cos_sin * sin2t;
        // OCCT's (Z2CosSin * Z2CosSin), kept.
        let d_a = cost * self.z2_sin - sint * self.z2_cos
            + sin2t * (self.z2_sin_sin - self.z2_cos_cos)
            + cos2t * (self.z2_cos_sin * self.z2_cos_sin);
        let b = self.z1_cte
            + sint * (self.z1_sin + sint * self.z1_sin_sin)
            + cost * (self.z1_cos + cost * self.z1_cos_cos)
            + self.z1_cos_sin * sin2t;
        let d_b = self.z1_sin * cost - self.z1_cos * sint
            + sin2t * (self.z1_sin_sin - self.z1_cos_cos)
            + cos2t * (self.z1_cos_sin + self.z1_cos_sin);
        let c = self.z0_cte
            + sint * (self.z0_sin + sint * self.z0_sin_sin)
            + cost * (self.z0_cos + cost * self.z0_cos_cos)
            + self.z0_cos_sin * sin2t;
        let d_c = self.z0_sin * cost - self.z0_cos * sint
            + sin2t * (self.z0_sin_sin - self.z0_cos_cos)
            + cos2t * (self.z0_cos_sin + self.z0_cos_sin);
        let mut discriminant = b * b - 4.0 * a * c;
        let tol_d = 2.0 * d_t * (b * d_b - 2.0 * (a * d_c + c * d_a)).abs();
        if discriminant < tol_d {
            discriminant = 0.0;
        }
        let mut signe_sqrt_dis = signe_sqrt_dis_in;
        let param2 = if a.abs() <= precision::p_confusion() {
            if b.abs() <= precision::p_confusion() {
                0.0
            } else {
                -c / b
            }
        } else {
            signe_sqrt_dis = if second_solution { discriminant.sqrt() } else { -discriminant.sqrt() };
            (-b + signe_sqrt_dis) / (a + a)
        };
        Ok(Uv { param1, param2, a, b, c, signe_sqrt_dis })
    }

    /// Value(theta): Standard_DomainError outside the domain.
    pub fn value(&self, theta: f64) -> Result<Pnt> {
        let uv = self.internal_uv_value(theta, 0.0)?;
        Ok(self.internal_value(uv.param1, uv.param2))
    }

    /// D1u(theta): the point, and a forward (or backward, at the end) difference derivative; `None` for the
    /// derivative where OCCT returns false (A or the discriminant near 0).
    pub fn d1u(&self, theta: f64) -> Result<(Pnt, Option<Vec3>)> {
        // SigneSqrtDis is uninitialised in OCCT when |A| <= PConfusion; |A| < 1e-7 then short-circuits the test.
        let uv = self.internal_uv_value(theta, 0.0)?;
        let pt = self.value(theta)?;
        if uv.a.abs() < 1.0e-7 || uv.signe_sqrt_dis.abs() < 1.0e-10 {
            return Ok((pt, None));
        }
        let mut dtheta = (self.domain_sup - self.domain_inf) * 1.0e-6;
        let mut theta2 = theta + dtheta;
        if (theta2 < self.domain_inf)
            || ((theta2 > self.domain_sup) && !self.two_curves)
            || (theta2 > (self.domain_sup + self.domain_sup - self.domain_inf + 1.0e-14))
        {
            dtheta = -dtheta;
            theta2 = theta + dtheta;
        }
        let p2 = self.value(theta2)?;
        dtheta = 1.0 / dtheta;
        let v = Vec3::from_xyz(occt_gp::XYZ::new(
            (p2.x() - pt.x()) * dtheta,
            (p2.y() - pt.y()) * dtheta,
            (p2.z() - pt.z()) * dtheta,
        ));
        Ok((pt, Some(v)))
    }

    /// FindParameter(P): the parameters of the curve at which it passes through P (domain ends, the angle of P
    /// and its mirror on a two-curves branch).
    pub fn find_parameter(&self, the_p: &Pnt) -> Result<Vec<f64>> {
        let pi_p_pi = PI + PI;
        let eps_ang = 1.0e-8;
        let internal_precision = 1.0e-8;
        let sq_tol_precision = precision::square_confusion();
        let mut params = Vec::new();
        let mut theta = match self.typequadric {
            QuadricType::Cylinder => elslib::cylinder_parameters(&self.ax3, self.r_cyl, the_p).0,
            QuadricType::Cone => elslib::cone_parameters(&self.ax3, self.r_cyl, self.angle, the_p).0,
            _ => return Ok(params),
        };
        if !self.firstbounded && (self.domain_inf > theta) && ((self.domain_inf - theta) <= eps_ang) {
            theta = self.domain_inf;
        } else if !self.lastbounded && (theta > self.domain_sup) && ((theta - self.domain_sup) <= eps_ang) {
            theta = self.domain_sup;
        }
        if theta < self.domain_inf {
            theta += pi_p_pi;
        } else if theta > self.domain_sup {
            theta -= pi_p_pi;
        }
        let mut a_params = [
            self.domain_inf,
            self.domain_sup,
            theta,
            if self.two_curves { self.domain_sup + self.domain_sup - theta } else { REAL_LAST },
            if self.two_curves { self.domain_sup + self.domain_sup - self.domain_inf } else { REAL_LAST },
        ];
        // std::sort on the first four only (OCCT's bound), with operator<.
        insertion_sort(&mut a_params[..4]);
        for i in 0..a_params.len() {
            if a_params[i] > self.last_parameter {
                break;
            }
            if a_params[i] < self.first_parameter {
                continue;
            }
            if i != 0 && (a_params[i] - a_params[i - 1]) < precision::p_confusion() {
                continue;
            }
            let uv = self.internal_uv_value(a_params[i], 0.0)?;
            let p = self.internal_value(uv.param1, uv.param2);
            let sq_tol = if a_params[i] == theta
                || (self.two_curves && a_params[i] == self.domain_sup + self.domain_sup - theta)
            {
                internal_precision
            } else {
                sq_tol_precision
            };
            if p.square_distance(the_p) < sq_tol {
                params.push(a_params[i]);
            }
        }
        Ok(params)
    }

    /// InternalValue(U, V): the point of the cylinder/cone; V is clamped to +-1e5.
    pub fn internal_value(&self, u: f64, v_in: f64) -> Pnt {
        let v = v_in.clamp(-100000.0, 100000.0);
        match self.typequadric {
            QuadricType::Cone => {
                elslib::cone_value(u, (v - self.r_cyl) / sin_alone(self.angle), &self.ax3, self.r_cyl, self.angle)
            }
            QuadricType::Cylinder => elslib::cylinder_value(u, v, &self.ax3, self.r_cyl),
            QuadricType::Sphere => elslib::sphere_value(u, v, &self.ax3, self.r_cyl),
            QuadricType::Other => Pnt::new(0.0, 0.0, 0.0),
        }
    }
}

/// Sorts 4 values ascending with `<`, the order std::sort gives for distinct values; NaN-free input assumed
/// (a NaN theta makes std::sort's result implementation-defined).
fn insertion_sort(a: &mut [f64]) {
    for i in 1..a.len() {
        let mut j = i;
        while j > 0 && a[j] < a[j - 1] {
            a.swap(j, j - 1);
            j -= 1;
        }
    }
}
