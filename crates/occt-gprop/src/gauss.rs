//! BRepGProp_Gauss (ModelingAlgorithms/TKTopAlgo/BRepGProp/BRepGProp_Gauss.cxx): Gauss integration of the surface
//! (Sinert) and volume (Vinert) properties of a face, with the four Compute variants:
//!
//! - natural restriction, fixed order (`compute_natural`);
//! - bounded by the domain's pcurves, fixed order, surface (`compute_sinert_domain`) and volume
//!   (`compute_vinert_domain`);
//! - adaptive with an error estimate (`compute_adaptive`), natural or bounded.
//!
//! The volume integrals are taken by the divergence theorem, relative to a point (`by_point`, coefficients: the
//! point minus the location) or to a plane (coefficients a, b, c, d of the plane through the location).
//! Infinite bounds switch the additions and products to OCCT's AddInf / MultInf, as checkBounds does.

use occt_gp::{precision, Mat, Pnt, Vec3, XYZ};
use occt_math::integration::{gauss_points, gauss_points_max, gauss_weights};
use occt_math::vector::Vector;

use crate::domain::Domain;
use crate::face::GFace;
use crate::Result;

const EPS_PARAM: f64 = 1.0e-12;
const EPS_DIM: f64 = 1.0e-30;
const ERROR_ALGEBR_RATIO: f64 = 2.0 / 3.0;
const SUBS_POWER: i32 = 32;

#[inline]
fn gpm() -> i32 {
    gauss_points_max()
}
#[inline]
fn sm() -> i32 {
    SUBS_POWER * gpm() + 1
}

fn add_inf(a: f64, b: f64) -> f64 {
    use precision::{infinite, is_negative_infinite as neg, is_positive_infinite as pos};
    if pos(a) {
        return if neg(b) { 0.0 } else { infinite() };
    }
    if pos(b) {
        return if neg(a) { 0.0 } else { infinite() };
    }
    if neg(a) {
        return if pos(b) { 0.0 } else { -infinite() };
    }
    if neg(b) {
        return if pos(a) { 0.0 } else { -infinite() };
    }
    a + b
}

fn mult_inf(a: f64, b: f64) -> f64 {
    use precision::{infinite, is_negative_infinite as neg, is_positive_infinite as pos};
    if a == 0.0 || b == 0.0 {
        return 0.0;
    }
    if pos(a) {
        return if b < 0.0 { -infinite() } else { infinite() };
    }
    if pos(b) {
        return if a < 0.0 { -infinite() } else { infinite() };
    }
    if neg(a) {
        return if b < 0.0 { infinite() } else { -infinite() };
    }
    if neg(b) {
        return if a < 0.0 { infinite() } else { -infinite() };
    }
    a * b
}

/// BRepGProp_Gauss::Inertia
#[derive(Clone, Copy, Debug, Default)]
pub struct Inertia {
    pub mass: f64,
    pub ix: f64,
    pub iy: f64,
    pub iz: f64,
    pub ixx: f64,
    pub iyy: f64,
    pub izz: f64,
    pub ixy: f64,
    pub ixz: f64,
    pub iyz: f64,
}

/// BRepGProp_GaussType
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GaussType {
    Sinert,
    Vinert,
}

/// The result of a Compute: mass, centre of mass (relative to the location, or absolute for some by-point
/// cases exactly as OCCT's convert writes it) and matrix of inertia.
#[derive(Clone, Copy, Debug, Default)]
pub struct GaussResult {
    pub mass: f64,
    pub g: Pnt,
    pub inertia: Mat,
}

/// BRepGProp_Gauss
pub struct Gauss {
    typ: GaussType,
    inf: bool,
}

impl Gauss {
    pub fn new(typ: GaussType) -> Gauss {
        Gauss { typ, inf: false }
    }

    #[inline(always)]
    fn add(&self, a: f64, b: f64) -> f64 {
        if self.inf {
            add_inf(a, b)
        } else {
            a + b
        }
    }
    #[inline(always)]
    fn mult(&self, a: f64, b: f64) -> f64 {
        if self.inf {
            mult_inf(a, b)
        } else {
            a * b
        }
    }

    /// checkBounds
    fn check_bounds(&mut self, u1: f64, u2: f64, v1: f64, v2: f64) {
        use precision::is_infinite;
        if is_infinite(u1) || is_infinite(u2) || is_infinite(v1) || is_infinite(v2) {
            self.inf = true;
        }
    }

    /// MaxSubs(N, Coeff)
    pub fn max_subs(n: i32, coeff: i32) -> i32 {
        if i32::MAX / coeff < n {
            i32::MAX
        } else {
            n * coeff + 1
        }
    }

    /// computeVInertiaOfElementaryPart
    #[inline]
    fn v_elementary(
        p: &Pnt,
        n: &Vec3,
        l: &Pnt,
        w: f64,
        c: &[f64],
        by_point: bool,
        o: &mut Inertia,
    ) {
        let mut x = p.x() - l.x();
        let mut y = p.y() - l.y();
        let mut z = p.z() - l.z();
        let xn = n.x() * w;
        let yn = n.y() * w;
        let zn = n.z() * w;
        if by_point {
            let mut dv = x * xn + y * yn + z * zn;
            o.mass += dv / 3.0;
            o.ix += 0.25 * x * dv;
            o.iy += 0.25 * y * dv;
            o.iz += 0.25 * z * dv;
            x -= c[0];
            y -= c[1];
            z -= c[2];
            dv *= 0.2;
            o.ixy -= x * y * dv;
            o.iyz -= y * z * dv;
            o.ixz -= x * z * dv;
            x *= x;
            y *= y;
            z *= z;
            o.ixx += (y + z) * dv;
            o.iyy += (x + z) * dv;
            o.izz += (x + y) * dv;
        } else {
            let s = xn * c[0] + yn * c[1] + zn * c[2];
            let d1 = c[0] * x + c[1] * y + c[2] * z - c[3];
            let mut d2 = d1 * d1;
            let d3 = d1 * d2 / 3.0;
            let dv = s * d1;
            o.mass += dv;
            o.ix += (x - (c[0] * d1 * 0.5)) * dv;
            o.iy += (y - (c[1] * d1 * 0.5)) * dv;
            o.iz += (z - (c[2] * d1 * 0.5)) * dv;
            let px = x - c[0] * d1;
            let py = y - c[1] * d1;
            let pz = z - c[2] * d1;
            x = px * px * d1 + px * c[0] * d2 + c[0] * c[0] * d3;
            y = py * py * d1 + py * c[1] * d2 + c[1] * c[1] * d3;
            z = pz * pz * d1 + pz * c[2] * d2 + c[2] * c[2] * d3;
            o.ixx += (y + z) * s;
            o.iyy += (x + z) * s;
            o.izz += (x + y) * s;
            d2 *= 0.5;
            x = (py * pz * d1) + (py * c[2] * d2) + (pz * c[1] * d2) + (c[1] * c[2] * d3);
            y = (px * pz * d1) + (pz * c[0] * d2) + (px * c[2] * d2) + (c[0] * c[2] * d3);
            z = (px * py * d1) + (px * c[1] * d2) + (py * c[0] * d2) + (c[0] * c[1] * d3);
            o.ixy -= z * s;
            o.iyz -= x * s;
            o.ixz -= y * s;
        }
    }

    /// computeSInertiaOfElementaryPart
    #[inline]
    fn s_elementary(&self, p: &Pnt, n: &Vec3, l: &Pnt, w: f64, o: &mut Inertia) {
        let ds = self.mult(n.magnitude(), w);
        let x = self.add(p.x(), -l.x());
        let y = self.add(p.y(), -l.y());
        let z = self.add(p.z(), -l.z());
        o.mass = self.add(o.mass, ds);
        let xds = self.mult(x, ds);
        let yds = self.mult(y, ds);
        let zds = self.mult(z, ds);
        o.ix = self.add(o.ix, xds);
        o.iy = self.add(o.iy, yds);
        o.iz = self.add(o.iz, zds);
        o.ixy = self.add(o.ixy, self.mult(x, yds));
        o.iyz = self.add(o.iyz, self.mult(y, zds));
        o.ixz = self.add(o.ixz, self.mult(x, zds));
        let xxds = self.mult(x, xds);
        let yyds = self.mult(y, yds);
        let zzds = self.mult(z, zds);
        o.ixx = self.add(o.ixx, self.add(yyds, zzds));
        o.iyy = self.add(o.iyy, self.add(xxds, zzds));
        o.izz = self.add(o.izz, self.add(xxds, yyds));
    }

    /// addAndRestoreInertia
    #[inline]
    fn add_inertia(&self, i: &Inertia, o: &mut Inertia) {
        o.mass = self.add(o.mass, i.mass);
        o.ix = self.add(o.ix, i.ix);
        o.iy = self.add(o.iy, i.iy);
        o.iz = self.add(o.iz, i.iz);
        o.ixx = self.add(o.ixx, i.ixx);
        o.iyy = self.add(o.iyy, i.iyy);
        o.izz = self.add(o.izz, i.izz);
        o.ixy = self.add(o.ixy, i.ixy);
        o.ixz = self.add(o.ixz, i.ixz);
        o.iyz = self.add(o.iyz, i.iyz);
    }

    /// multAndRestoreInertia
    #[inline]
    fn mult_inertia(&self, v: f64, o: &mut Inertia) {
        o.mass = self.mult(o.mass, v);
        o.ix = self.mult(o.ix, v);
        o.iy = self.mult(o.iy, v);
        o.iz = self.mult(o.iz, v);
        o.ixx = self.mult(o.ixx, v);
        o.iyy = self.mult(o.iyy, v);
        o.izz = self.mult(o.izz, v);
        o.ixy = self.mult(o.ixy, v);
        o.ixz = self.mult(o.ixz, v);
        o.iyz = self.mult(o.iyz, v);
    }

    /// convert (Sinert): the matrix holds -Ixy, -Ixz, -Iyz off the diagonal.
    fn convert_s(i: &Inertia) -> GaussResult {
        let mut r = GaussResult::default();
        if i.mass.abs() >= EPS_DIM {
            let inv = 1.0 / i.mass;
            r.g = Pnt::new(i.ix * inv, i.iy * inv, i.iz * inv);
            r.mass = i.mass;
        } else {
            r.mass = 0.0;
            r.g = Pnt::new(0.0, 0.0, 0.0);
        }
        r.inertia = Mat::from_cols(
            XYZ::new(i.ixx, -i.ixy, -i.ixz),
            XYZ::new(-i.ixy, i.iyy, -i.iyz),
            XYZ::new(-i.ixz, -i.iyz, i.izz),
        );
        r
    }

    /// convert (Vinert): by point the centre is offset by the coefficients; the products of inertia are already
    /// negated.
    fn convert_v(i: &Inertia, c: &[f64], by_point: bool) -> GaussResult {
        let mut r = Self::convert_s(i);
        if i.mass.abs() >= EPS_DIM {
            let inv = 1.0 / i.mass;
            if by_point {
                r.g = Pnt::new(c[0] + i.ix * inv, c[1] + i.iy * inv, c[2] + i.iz * inv);
            } else {
                r.g = Pnt::new(i.ix * inv, i.iy * inv, i.iz * inv);
            }
            r.mass = i.mass;
        } else {
            r.mass = 0.0;
            r.g = Pnt::new(0.0, 0.0, 0.0);
        }
        r.inertia = Mat::from_cols(
            XYZ::new(i.ixx, i.ixy, i.ixz),
            XYZ::new(i.ixy, i.iyy, i.iyz),
            XYZ::new(i.ixz, i.iyz, i.izz),
        );
        r
    }

    fn convert(&self, i: &Inertia, c: &[f64], by_point: bool) -> GaussResult {
        match self.typ {
            GaussType::Vinert => Self::convert_v(i, c, by_point),
            GaussType::Sinert => Self::convert_s(i),
        }
    }

    /// Compute(Surface, Location, Coeff, IsByPoint, ...): natural restriction, fixed orders.
    pub fn compute_natural(
        &mut self,
        s: &GFace,
        loc: &Pnt,
        c: &[f64],
        by_point: bool,
    ) -> Result<GaussResult> {
        let (lu, uu, lv, uv) = s.bounds();
        self.check_bounds(lu, uu, lv, uv);
        let uorder = s.u_integration_order().min(gpm());
        let vorder = s.v_integration_order().min(gpm());
        let mut gpu = Vector::new(1, uorder);
        let mut gwu = Vector::new(1, uorder);
        let mut gpv = Vector::new(1, vorder);
        let mut gwv = Vector::new(1, vorder);
        gauss_points(uorder, &mut gpu);
        gauss_weights(uorder, &mut gwu);
        gauss_points(vorder, &mut gpv);
        gauss_weights(vorder, &mut gwv);
        let um = 0.5 * self.add(uu, lu);
        let vm = 0.5 * self.add(uv, lv);
        let ur = 0.5 * self.add(uu, -lu);
        let mut vr = 0.5 * self.add(uv, -lv);
        let mut inertia = Inertia::default();
        for j in 1..=vorder {
            let mut part = Inertia::default();
            let v = self.add(vm, self.mult(vr, gpv[j]));
            for i in 1..=uorder {
                let w = gwu[i];
                let u = self.add(um, self.mult(ur, gpu[i]));
                let (p, n) = s.normal(u, v)?;
                match self.typ {
                    GaussType::Vinert => Self::v_elementary(&p, &n, loc, w, c, by_point, &mut part),
                    GaussType::Sinert => self.s_elementary(&p, &n, loc, w, &mut part),
                }
            }
            self.mult_inertia(gwv[j], &mut part);
            self.add_inertia(&part, &mut inertia);
        }
        vr = self.mult(vr, ur);
        inertia.ixx = self.mult(vr, inertia.ixx);
        inertia.iyy = self.mult(vr, inertia.iyy);
        inertia.izz = self.mult(vr, inertia.izz);
        inertia.ixy = self.mult(vr, inertia.ixy);
        inertia.ixz = self.mult(vr, inertia.ixz);
        inertia.iyz = self.mult(vr, inertia.iyz);
        let mut r = self.convert(&inertia, c, by_point);
        r.mass *= vr;
        Ok(r)
    }

    /// Compute(Surface, Domain, Location, ...) for Sinert: fixed orders along the boundary.
    pub fn compute_sinert_domain(
        &mut self,
        s: &mut GFace,
        d: &mut Domain,
        loc: &Pnt,
    ) -> Result<GaussResult> {
        let (u1, u2b, v1, v2) = s.bounds();
        let mut u2 = u2b;
        self.check_bounds(u1, u2, v1, v2);
        let nbu = s.u_integration_order().min(gpm());
        let nbv = s.v_integration_order().min(gpm());
        let nbg = nbu.max(nbv);
        let mut spv = Vector::new(1, nbg);
        let mut swv = Vector::new(1, nbg);
        gauss_points(nbg, &mut spv);
        gauss_weights(nbg, &mut swv);
        let mut inertia = Inertia::default();
        while d.more() {
            if !s.load_edge(&d.value()) {
                // OCCT returns without converting: the outputs keep their previous values.
                return Ok(GaussResult {
                    mass: f64::NAN,
                    ..Default::default()
                });
            }
            let nbc = s.integration_order().min(gpm()).max(nbg);
            let mut cp = Vector::new(1, nbc);
            let mut cw = Vector::new(1, nbc);
            gauss_points(nbc, &mut cp);
            gauss_weights(nbc, &mut cw);
            let l1 = s.first_parameter();
            let l2 = s.last_parameter();
            let lm = 0.5 * (l2 + l1);
            let lr = 0.5 * (l2 - l1);
            let mut ci = Inertia::default();
            for i in 1..=nbc {
                let l = lm + lr * cp[i];
                let (puv, vuv) = s.d12d(l)?;
                let v = puv.y();
                u2 = puv.x();
                let dul = vuv.y() * cw[i];
                let um = 0.5 * (u2 + u1);
                let ur = 0.5 * (u2 - u1);
                let mut li = Inertia::default();
                for j in 1..=nbg {
                    let u = self.add(um, self.mult(ur, spv[j]));
                    let w = dul * swv[j];
                    let (p, n) = s.normal(u, v)?;
                    self.s_elementary(&p, &n, loc, w, &mut li);
                }
                self.mult_inertia(ur, &mut li);
                self.add_inertia(&li, &mut ci);
            }
            self.mult_inertia(lr, &mut ci);
            self.add_inertia(&ci, &mut inertia);
            d.next();
        }
        let _ = u2;
        Ok(Self::convert_s(&inertia))
    }

    /// Compute(Surface, Domain, Location, Coeff, IsByPoint, ...) for Vinert: fixed orders along the boundary.
    pub fn compute_vinert_domain(
        &mut self,
        s: &mut GFace,
        d: &mut Domain,
        loc: &Pnt,
        c: &[f64],
        by_point: bool,
    ) -> Result<GaussResult> {
        let (u1, u2b, v1, v2) = s.bounds();
        self.check_bounds(u1, u2b, v1, v2);
        let u2max = u2b;
        let mut inertia = Inertia::default();
        while d.more() {
            if !s.load_edge(&d.value()) {
                return Ok(GaussResult {
                    mass: f64::NAN,
                    ..Default::default()
                });
            }
            let vnb = s.v_integration_order();
            let nbg = s.integration_order().max(vnb).min(gpm());
            let mut gp = Vector::new(1, nbg);
            let mut gw = Vector::new(1, nbg);
            gauss_points(nbg, &mut gp);
            gauss_weights(nbg, &mut gw);
            let l1 = s.first_parameter();
            let l2 = s.last_parameter();
            let lm = 0.5 * (l2 + l1);
            let lr = 0.5 * (l2 - l1);
            let mut ci = Inertia::default();
            for i in 1..=nbg {
                let l = lm + lr * gp[i];
                let (puv, vuv) = s.d12d(l)?;
                // u2 = min(max(u1, u2), _u2) (OCC104)
                let mut u2 = puv.x();
                u2 = dmin(dmax(u1, u2), u2max);
                let v = dmin(dmax(puv.y(), v1), v2);
                let dul = vuv.y() * gw[i];
                let um = 0.5 * (u2 + u1);
                let ur = 0.5 * (u2 - u1);
                let mut li = Inertia::default();
                for j in 1..=nbg {
                    let u = um + ur * gp[j];
                    let w = dul * gw[j];
                    let (p, n) = s.normal(u, v)?;
                    Self::v_elementary(&p, &n, loc, w, c, by_point, &mut li);
                }
                self.mult_inertia(ur, &mut li);
                self.add_inertia(&li, &mut ci);
            }
            self.mult_inertia(lr, &mut ci);
            self.add_inertia(&ci, &mut inertia);
            d.next();
        }
        Ok(Self::convert_v(&inertia, c, by_point))
    }

    /// Compute(Surface, Domain, Location, Eps, Coeff, IsByPoint, ...): the adaptive integration. Returns the
    /// result and the error estimate (relative, or `|Eps|` when Eps >= 0.001; Precision::Infinite when an edge has
    /// no pcurve, with the result left at NaN).
    #[allow(clippy::too_many_arguments)]
    pub fn compute_adaptive(
        &mut self,
        surf: &mut GFace,
        dom: &mut Domain,
        loc: &Pnt,
        the_eps: f64,
        c: &[f64],
        by_point: bool,
    ) -> Result<(GaussResult, f64)> {
        let is_error_calculation = 0.0 > the_eps || the_eps < 0.001;
        let is_verify_computation = 0.0 < the_eps && the_eps < 0.001;
        let an_epsilon = the_eps.abs();
        let mut inertia = Inertia::default();
        let smv = sm();
        let mut inertia_l = vec![Inertia::default(); smv as usize];
        let mut inertia_u = vec![Inertia::default(); smv as usize];
        let nb_gauss_point = real_to_int((ERROR_ALGEBR_RATIO * gpm() as f64).ceil());
        let mut lgp = [Vector::new(1, gpm()), Vector::new(1, nb_gauss_point)];
        let mut lgw = [Vector::new(1, gpm()), Vector::new(1, nb_gauss_point)];
        let mut ugp = [Vector::new(1, gpm()), Vector::new(1, nb_gauss_point)];
        let mut ugw = [Vector::new(1, gpm()), Vector::new(1, nb_gauss_point)];
        let mut l1v = Vector::new(1, smv);
        let mut l2v = Vector::new(1, smv);
        let mut u1v = Vector::new(1, smv);
        let mut u2v = Vector::new(1, smv);
        let mut err_l = Vector::with_value(1, smv, 0.0);
        let mut err_u = Vector::with_value(1, smv, 0.0);
        let mut scale_u = Vector::with_value(1, smv, 0.0);
        let mut err_ul = Some(Vector::with_value(1, smv, 0.0));

        let (bu1, bu2, bv1, bv2) = surf.bounds();
        self.check_bounds(bu1, bu2, bv1, bv2);
        let num_subs = SUBS_POWER;
        let is_natural = surf.face().nb_children() == 0;

        let (mut cix, mut ciy, mut ciz, mut cixy, mut cixz, mut ciyz);
        let mut cdim = [0.0f64; 2];
        let mut cixx = [0.0f64; 2];
        let mut ciyy = [0.0f64; 2];
        let mut cizz = [0.0f64; 2];
        let u1 = bu1;
        let (mut u2, mut l1, mut l2, mut lm, mut lr, mut l, mut v);
        let mut dul;
        let mut nb_lgp = [0i32; 2];
        let mut lrange = [0i32; 2];
        let mut nb_ugp = [0i32; 2];
        let mut urange = [0i32; 2];
        let mut error_u;
        let mut error_l;
        let mut error_l_max = 0.0f64;
        let mut eps = 0.0f64;
        let mut eps_l = 0.0f64;
        let mut eps_u = 0.0f64;

        let ig_l_end: usize = if is_error_calculation { 2 } else { 1 };
        nb_ugp[0] = surf.s_int_order(an_epsilon);
        nb_ugp[1] = real_to_int((ERROR_ALGEBR_RATIO * nb_ugp[0] as f64).ceil());
        gauss_points(nb_ugp[0], &mut ugp[0]);
        gauss_weights(nb_ugp[0], &mut ugw[0]);
        gauss_points(nb_ugp[1], &mut ugp[1]);
        gauss_weights(nb_ugp[1], &mut ugw[1]);
        let nb_usubs = surf.su_int_subs();
        let mut uknots = vec![0.0; (nb_usubs + 1) as usize];
        surf.u_knots(&mut uknots);

        while is_natural || dom.more() {
            if is_natural {
                nb_lgp[0] = (2 * nb_ugp[0]).min(gpm());
            } else {
                if !surf.load_edge(&dom.value()) {
                    return Ok((
                        GaussResult {
                            mass: f64::NAN,
                            ..Default::default()
                        },
                        precision::infinite(),
                    ));
                }
                nb_lgp[0] = surf.l_int_order(an_epsilon)?;
            }
            nb_lgp[1] = real_to_int((ERROR_ALGEBR_RATIO * nb_lgp[0] as f64).ceil());
            gauss_points(nb_lgp[0], &mut lgp[0]);
            gauss_weights(nb_lgp[0], &mut lgw[0]);
            gauss_points(nb_lgp[1], &mut lgp[1]);
            gauss_weights(nb_lgp[1], &mut lgw[1]);
            let nb_lsubs = if is_natural {
                surf.sv_int_subs()
            } else {
                surf.l_int_subs()
            };
            let mut lknots = vec![0.0; (nb_lsubs + 1) as usize];
            if is_natural {
                surf.v_knots(&mut lknots);
                l1 = bv1;
                l2 = bv2;
            } else {
                surf.l_knots(&mut lknots);
                l1 = surf.first_parameter();
                l2 = surf.last_parameter();
            }
            error_l = 0.0;
            let mut kl_end = 1usize;
            let mut jl: i32 = 0;
            if (l2 - l1).abs() > EPS_PARAM {
                let il_sub_end = fill_interval_bounds(
                    l1,
                    l2,
                    &lknots,
                    num_subs,
                    &mut inertia_l,
                    &mut l1v,
                    &mut l2v,
                    &mut err_l,
                    &mut err_ul,
                );
                let lmax_subs = Self::max_subs(il_sub_end, 32).min(smv);
                init_mass(0.0, 1, lmax_subs, &mut inertia_l);
                init_vec(&mut err_l, 0.0, 1, lmax_subs);
                if let Some(e) = &mut err_ul {
                    init_vec(e, 0.0, 1, lmax_subs);
                }
                loop {
                    // do .. while: L
                    let il;
                    jl += 1;
                    if jl > il_sub_end {
                        il = argmax(&err_l, jl - 1);
                        lrange[0] = il;
                        lrange[1] = jl;
                        l1v[jl] = (l1v[il] + l2v[il]) * 0.5;
                        l2v[jl] = l2v[il];
                        l2v[il] = l1v[jl];
                    } else {
                        lrange[0] = jl;
                    }
                    if jl == lmax_subs || (l2v[jl] - l1v[jl]).abs() < EPS_PARAM {
                        if kl_end == 1 {
                            inertia_l[(jl - 1) as usize] = Inertia::default();
                            err_l[jl] = 0.0;
                        } else {
                            jl -= 1;
                            eps_l = error_l;
                            eps = eps_l / 0.9;
                            break;
                        }
                    } else {
                        for &ils in lrange.iter().take(kl_end) {
                            lm = 0.5 * (l2v[ils] + l1v[ils]);
                            lr = 0.5 * (l2v[ils] - l1v[ils]);
                            cix = 0.0;
                            ciy = 0.0;
                            ciz = 0.0;
                            cixy = 0.0;
                            cixz = 0.0;
                            ciyz = 0.0;
                            if let Some(e) = &mut err_ul {
                                e[ils] = 0.0;
                            }
                            for igl in 0..ig_l_end {
                                cdim[igl] = 0.0;
                                cixx[igl] = 0.0;
                                ciyy[igl] = 0.0;
                                cizz[igl] = 0.0;
                                for il_ in 1..=nb_lgp[igl] {
                                    l = lm + lr * lgp[igl][il_];
                                    if is_natural {
                                        v = l;
                                        u2 = bu2;
                                        dul = lgw[igl][il_];
                                    } else {
                                        let (puv, vuv) = surf.d12d(l)?;
                                        dul = vuv.y() * lgw[igl][il_];
                                        if dul.abs() < EPS_PARAM {
                                            continue;
                                        }
                                        v = puv.y();
                                        u2 = puv.x();
                                        if v < bv1 {
                                            v = bv1;
                                        } else if v > bv2 {
                                            v = bv2;
                                        }
                                        if u2 < bu1 {
                                            u2 = bu1;
                                        } else if u2 > bu2 {
                                            u2 = bu2;
                                        }
                                    }
                                    let mut ku_end = 1usize;
                                    let mut ju: i32 = 0;
                                    if (u2 - u1).abs() < EPS_PARAM {
                                        continue;
                                    }
                                    let mut dummy: Option<Vector> = None;
                                    let iu_sub_end = fill_interval_bounds(
                                        u1,
                                        u2,
                                        &uknots,
                                        num_subs,
                                        &mut inertia_u,
                                        &mut u1v,
                                        &mut u2v,
                                        &mut err_u,
                                        &mut dummy,
                                    );
                                    let umax_subs = Self::max_subs(iu_sub_end, 32).min(smv);
                                    if umax_subs > scale_u.upper() {
                                        scale_u = Vector::with_value(1, umax_subs, 0.0);
                                    }
                                    init_mass(0.0, 1, umax_subs, &mut inertia_u);
                                    init_vec(&mut err_u, 0.0, 1, umax_subs);
                                    init_vec(&mut scale_u, 0.0, 1, umax_subs);
                                    error_u = 0.0;
                                    loop {
                                        // do .. while: U
                                        let iu;
                                        ju += 1;
                                        if ju > iu_sub_end {
                                            iu = argmax(&err_u, ju - 1);
                                            urange[0] = iu;
                                            urange[1] = ju;
                                            u1v[ju] = (u1v[iu] + u2v[iu]) * 0.5;
                                            u2v[ju] = u2v[iu];
                                            u2v[iu] = u1v[ju];
                                        } else {
                                            urange[0] = ju;
                                        }
                                        if ju == umax_subs || (u2v[ju] - u1v[ju]).abs() < EPS_PARAM
                                        {
                                            if ku_end == 1 {
                                                err_u[ju] = 0.0;
                                                scale_u[ju] = 0.0;
                                                inertia_u[(ju - 1) as usize] = Inertia::default();
                                            } else {
                                                ju -= 1;
                                                break;
                                            }
                                        } else {
                                            for &ius in urange.iter().take(ku_end) {
                                                let mut local = [Inertia::default(); 2];
                                                let mut local_l1 = 0.0f64;
                                                let length = if is_verify_computation {
                                                    ig_l_end
                                                } else {
                                                    ig_l_end - igl
                                                };
                                                let um = 0.5 * (u2v[ius] + u1v[ius]);
                                                let ur = 0.5 * (u2v[ius] - u1v[ius]);
                                                for igu in 0..length {
                                                    for iu_ in 1..=nb_ugp[igu] {
                                                        let w = ugw[igu][iu_];
                                                        let u = um + ur * ugp[igu][iu_];
                                                        let (p, n) = surf.normal(u, v)?;
                                                        if self.typ == GaussType::Vinert {
                                                            let prev_mass = local[igu].mass;
                                                            Self::v_elementary(
                                                                &p,
                                                                &n,
                                                                loc,
                                                                w,
                                                                c,
                                                                by_point,
                                                                &mut local[igu],
                                                            );
                                                            if igu == 0 {
                                                                local_l1 +=
                                                                    (local[0].mass - prev_mass)
                                                                        .abs();
                                                            }
                                                        } else if igu > 0 {
                                                            local[igu].mass += w * n.magnitude();
                                                        } else {
                                                            let prev_mass = local[0].mass;
                                                            self.s_elementary(
                                                                &p,
                                                                &n,
                                                                loc,
                                                                w,
                                                                &mut local[igu],
                                                            );
                                                            local_l1 +=
                                                                (local[0].mass - prev_mass).abs();
                                                        }
                                                    }
                                                }
                                                let ui = &mut inertia_u[(ius - 1) as usize];
                                                let m = |a: f64, b: f64| {
                                                    if self.inf {
                                                        mult_inf(a, b)
                                                    } else {
                                                        a * b
                                                    }
                                                };
                                                ui.mass = m(local[0].mass, ur);
                                                scale_u[ius] = m(local_l1, ur.abs());
                                                if self.typ == GaussType::Vinert {
                                                    ui.ixx = m(local[0].ixx, ur);
                                                    ui.iyy = m(local[0].iyy, ur);
                                                    ui.izz = m(local[0].izz, ur);
                                                }
                                                if length == 2 {
                                                    let dmass =
                                                        (local[1].mass - local[0].mass).abs();
                                                    err_u[ius] = m(dmass, ur);
                                                }
                                                if igl > 0 {
                                                    continue;
                                                }
                                                if self.typ == GaussType::Vinert {
                                                    local[1].ixx =
                                                        (local[1].ixx - local[0].ixx).abs();
                                                    local[1].iyy =
                                                        (local[1].iyy - local[0].iyy).abs();
                                                    local[1].izz =
                                                        (local[1].izz - local[0].izz).abs();
                                                    ui.ix = m(local[0].ix, ur);
                                                    ui.iy = m(local[0].iy, ur);
                                                    ui.iz = m(local[0].iz, ur);
                                                    ui.ixy = m(local[0].ixy, ur);
                                                    ui.ixz = m(local[0].ixz, ur);
                                                    ui.iyz = m(local[0].iyz, ur);
                                                } else {
                                                    ui.ix = m(local[0].ix, ur);
                                                    ui.iy = m(local[0].iy, ur);
                                                    ui.iz = m(local[0].iz, ur);
                                                    ui.ixx = m(local[0].ixx, ur);
                                                    ui.iyy = m(local[0].iyy, ur);
                                                    ui.izz = m(local[0].izz, ur);
                                                    ui.ixy = m(local[0].ixy, ur);
                                                    ui.ixz = m(local[0].ixz, ur);
                                                    ui.iyz = m(local[0].iyz, ur);
                                                }
                                            }
                                        }
                                        if ju == iu_sub_end {
                                            ku_end = 2;
                                        }
                                        if ku_end == 2 {
                                            let mut sum_err_u = 0.0;
                                            let mut u_scale = 0.0;
                                            for i in 1..=ju {
                                                sum_err_u += err_u[i];
                                                u_scale += scale_u[i];
                                            }
                                            error_u = sum_err_u;
                                            if is_verify_computation {
                                                let noise_floor = 1.0e-12 * u_scale;
                                                let target = if eps > 0.0 {
                                                    let scale = (dul * lr).abs();
                                                    if scale > EPS_DIM {
                                                        0.1 * eps
                                                            / (scale
                                                                * (nb_lgp[0].max(1) as f64)
                                                                * (il_sub_end.max(1) as f64))
                                                    } else {
                                                        0.1 * an_epsilon * u_scale
                                                    }
                                                } else {
                                                    0.1 * an_epsilon * u_scale
                                                };
                                                eps_u = target.max(noise_floor).max(EPS_DIM);
                                            } else {
                                                eps_u = 0.0;
                                            }
                                        }
                                        if !((error_u > eps_u && is_verify_computation)
                                            || ku_end == 1)
                                        {
                                            break;
                                        }
                                    }
                                    for i in 1..=ju {
                                        let iu = inertia_u[(i - 1) as usize];
                                        cdim[igl] = self.add(cdim[igl], self.mult(iu.mass, dul));
                                        cixx[igl] = self.add(cixx[igl], self.mult(iu.ixx, dul));
                                        ciyy[igl] = self.add(ciyy[igl], self.mult(iu.iyy, dul));
                                        cizz[igl] = self.add(cizz[igl], self.mult(iu.izz, dul));
                                    }
                                    if igl > 0 {
                                        continue;
                                    }
                                    if let Some(e) = &mut err_ul {
                                        e[ils] = self.add(e[ils], self.mult(error_u, dul.abs()));
                                    }
                                    for i in 1..=ju {
                                        let iu = inertia_u[(i - 1) as usize];
                                        cix = self.add(cix, self.mult(iu.ix, dul));
                                        ciy = self.add(ciy, self.mult(iu.iy, dul));
                                        ciz = self.add(ciz, self.mult(iu.iz, dul));
                                        cixy = self.add(cixy, self.mult(iu.ixy, dul));
                                        cixz = self.add(cixz, self.mult(iu.ixz, dul));
                                        ciyz = self.add(ciyz, self.mult(iu.iyz, dul));
                                    }
                                }
                            }
                            let ml = |a: f64, b: f64| if self.inf { mult_inf(a, b) } else { a * b };
                            let al = |a: f64, b: f64| if self.inf { add_inf(a, b) } else { a + b };
                            let li = &mut inertia_l[(ils - 1) as usize];
                            li.mass = ml(cdim[0], lr);
                            li.ixx = ml(cixx[0], lr);
                            li.iyy = ml(ciyy[0], lr);
                            li.izz = ml(cizz[0], lr);
                            if ig_l_end == 2 {
                                let sub_dim = (cdim[1] - cdim[0]).abs();
                                let eul = ml(err_ul.as_ref().map_or(0.0, |e| e[ils]), lr.abs());
                                if self.typ == GaussType::Vinert {
                                    error_u = eul;
                                    cixx[1] = (cixx[1] - cixx[0]).abs();
                                    ciyy[1] = (ciyy[1] - ciyy[0]).abs();
                                    cizz[1] = (cizz[1] - cizz[0]).abs();
                                    err_l[ils] = al(ml(sub_dim, lr.abs()), error_u);
                                } else {
                                    err_l[ils] = al(ml(sub_dim, lr.abs()), eul);
                                }
                            }
                            li.ix = ml(cix, lr);
                            li.iy = ml(ciy, lr);
                            li.iz = ml(ciz, lr);
                            li.ixy = ml(cixy, lr);
                            li.ixz = ml(cixz, lr);
                            li.iyz = ml(ciyz, lr);
                        }
                    }
                    if jl == il_sub_end {
                        kl_end = 2;
                        let mut ddim = 0.0;
                        for i in 1..=jl {
                            ddim += inertia_l[(i - 1) as usize].mass;
                        }
                        ddim = (ddim * an_epsilon).abs();
                        if ddim > eps {
                            eps = ddim;
                            eps_l = 0.9 * eps;
                        }
                    }
                    if kl_end == 2 {
                        error_l = err_l[argmax(&err_l, jl)];
                    }
                    if !((error_l - eps_l > 0.0 && is_verify_computation) || kl_end == 1) {
                        break;
                    }
                }
                for i in 1..=jl {
                    let li = inertia_l[(i - 1) as usize];
                    self.add_inertia(&li, &mut inertia);
                }
                error_l_max = dmax(error_l_max, error_l);
            }
            if is_natural {
                break;
            }
            dom.next();
        }
        let r = self.convert(&inertia, c, by_point);
        let e = if ig_l_end == 2 {
            if r.mass != 0.0 {
                error_l_max / r.mass.abs()
            } else {
                0.0
            }
        } else {
            an_epsilon
        };
        Ok((r, e))
    }
}

#[inline]
fn real_to_int(x: f64) -> i32 {
    x as i32
}
#[inline]
fn dmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}
#[inline]
fn dmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

#[inline]
fn argmax(v: &Vector, n: i32) -> i32 {
    let mut best_i = 1;
    let mut best_v = v[1];
    for i in 2..=n {
        let val = v[i];
        if val > best_v {
            best_v = val;
            best_i = i;
        }
    }
    best_i
}

/// BRepGProp_Gauss::Init(Vec, Value, First, Last): the whole vector when First == Last.
fn init_vec(v: &mut Vector, value: f64, first: i32, last: i32) {
    if last - first == 0 {
        v.init(value);
    } else {
        for i in first..=last {
            v[i] = value;
        }
    }
}

/// BRepGProp_Gauss::InitMass
fn init_mass(value: f64, first: i32, last: i32, a: &mut [Inertia]) {
    let (f, l) = if last - first == 0 {
        (1, a.len() as i32)
    } else {
        (first, last)
    };
    for i in f..=l {
        a[(i - 1) as usize].mass = value;
    }
}

/// BRepGProp_Gauss::FillIntervalBounds: the sub-intervals of [A, B] split at the knots inside; reallocates the
/// work arrays when they are too short (as OCCT does). Returns the number of intervals.
#[allow(clippy::too_many_arguments)]
fn fill_interval_bounds(
    a: f64,
    b: f64,
    knots: &[f64],
    num_subs: i32,
    inerts: &mut Vec<Inertia>,
    p1: &mut Vector,
    p2: &mut Vector,
    err: &mut Vector,
    common_err: &mut Option<Vector>,
) -> i32 {
    let upper = knots.len() as i32;
    let size = upper.max(Gauss::max_subs(upper - 1, num_subs));
    if size - 1 > p1.upper() {
        *inerts = vec![Inertia::default(); size as usize];
        *p1 = Vector::new(1, size);
        *p2 = Vector::new(1, size);
        *err = Vector::with_value(1, size, 0.0);
        if common_err.is_some() {
            *common_err = Some(Vector::with_value(1, size, 0.0));
        }
    }
    let (mut j, mut k) = (1, 1);
    p1[j] = a;
    j += 1;
    for &kn in knots {
        if a < kn {
            if kn < b {
                p1[j] = kn;
                j += 1;
                p2[k] = kn;
                k += 1;
            } else {
                break;
            }
        }
    }
    p2[k] = b;
    k
}
