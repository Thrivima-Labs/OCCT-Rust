//! ElSLib: evaluation, derivatives and parameters of points on elementary surfaces (plane, cylinder, cone, sphere,
//! torus), ported from TKMath/ElSLib/ElSLib.hxx, ElSLib.lxx, ElSLib.cxx.
//!
//! OCCT's static methods become free functions with OCCT's names (`cylinder_value`, `cone_d2`, `sphere_parameters`,
//! `torus_dn`, ...). Output arguments become return values: D1 returns (P, Vu, Vv), D2 a [`SurfD2`], D3 a
//! [`SurfD3`], Parameters a (U, V) pair. The convenience overloads on surface types (`ElSLib::Value(U, V, gp_Cone)`)
//! are `value_cone`, `d1_sphere`, `parameters_torus`, .... ElSLib.cxx defines `No_Exception`: nothing raises.

use crate::ax3::Ax3;
use crate::elclib::{cos_alone, normalize_angle, sin_alone, sin_cos};
use crate::precision;
use crate::trsf::Trsf;
use crate::xyz::{Dir, Pnt, Vec3, XYZ};
use std::f64::consts::FRAC_PI_2;

const RESOLUTION: f64 = precision::REAL_SMALL;

/// Second-order derivatives of a surface point (ElSLib::D2 outputs).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SurfD2 {
    pub p: Pnt,
    pub vu: Vec3,
    pub vv: Vec3,
    pub vuu: Vec3,
    pub vvv: Vec3,
    pub vuv: Vec3,
}

/// Third-order derivatives of a surface point (ElSLib::D3 outputs).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SurfD3 {
    pub p: Pnt,
    pub vu: Vec3,
    pub vv: Vec3,
    pub vuu: Vec3,
    pub vvv: Vec3,
    pub vuv: Vec3,
    pub vuuu: Vec3,
    pub vvvv: Vec3,
    pub vuuv: Vec3,
    pub vuvv: Vec3,
}

#[inline]
fn frame(pos: &Ax3) -> (XYZ, XYZ, XYZ, XYZ) {
    (
        pos.x_direction().xyz(),
        pos.y_direction().xyz(),
        pos.direction().xyz(),
        pos.location().xyz(),
    )
}

/// a1 X + a2 Y + a3 Z + P, coordinate by coordinate in OCCT's order.
#[inline]
fn comb4(a1: f64, x: XYZ, a2: f64, y: XYZ, a3: f64, z: XYZ, p: XYZ) -> XYZ {
    XYZ::new(
        a1 * x.x + a2 * y.x + a3 * z.x + p.x,
        a1 * x.y + a2 * y.y + a3 * z.y + p.y,
        a1 * x.z + a2 * y.z + a3 * z.z + p.z,
    )
}
/// a1 X + a2 Y
#[inline]
fn comb2(a1: f64, x: XYZ, a2: f64, y: XYZ) -> XYZ {
    XYZ::new(
        a1 * x.x + a2 * y.x,
        a1 * x.y + a2 * y.y,
        a1 * x.z + a2 * y.z,
    )
}
/// a1 X + a2 Y + a3 Z
#[inline]
fn comb3(a1: f64, x: XYZ, a2: f64, y: XYZ, a3: f64, z: XYZ) -> XYZ {
    XYZ::new(
        a1 * x.x + a2 * y.x + a3 * z.x,
        a1 * x.y + a2 * y.y + a3 * z.y,
        a1 * x.z + a2 * y.z + a3 * z.z,
    )
}
/// -a1 X - a2 Y + a3 Z
#[inline]
fn comb_mm_p(a1: f64, x: XYZ, a2: f64, y: XYZ, a3: f64, z: XYZ) -> XYZ {
    XYZ::new(
        -a1 * x.x - a2 * y.x + a3 * z.x,
        -a1 * x.y - a2 * y.y + a3 * z.y,
        -a1 * x.z - a2 * y.z + a3 * z.z,
    )
}
/// a1 X - a2 Y
#[inline]
fn diff2(a1: f64, x: XYZ, a2: f64, y: XYZ) -> XYZ {
    XYZ::new(
        a1 * x.x - a2 * y.x,
        a1 * x.y - a2 * y.y,
        a1 * x.z - a2 * y.z,
    )
}
#[inline]
fn clamp_eps(a: &mut f64, eps: f64) {
    if a.abs() <= eps {
        *a = 0.;
    }
}
#[inline]
fn torus_eps(major_radius: f64, minor_radius: f64) -> f64 {
    10. * (minor_radius + major_radius) * precision::REAL_EPSILON
}
const ZERO: Vec3 = Vec3::new(0., 0., 0.);

// ---------------------------------------------------------------------------------------------------- values (D0)

/// ElSLib::PlaneValue (= PlaneD0)
#[inline]
pub fn plane_value(u: f64, v: f64, pos: &Ax3) -> Pnt {
    let (x, y, _, p) = frame(pos);
    Pnt::new(
        u * x.x + v * y.x + p.x,
        u * x.y + v * y.y + p.y,
        u * x.z + v * y.z + p.z,
    )
}

/// ElSLib::ConeValue (= ConeD0)
#[inline]
pub fn cone_value(u: f64, v: f64, pos: &Ax3, radius: f64, s_angle: f64) -> Pnt {
    let (sin_s_angle, cos_s_angle) = sin_cos(s_angle);
    let (sin_u, cos_u) = sin_cos(u);
    let (x, y, z, p) = frame(pos);
    let r = radius + v * sin_s_angle;
    let a3 = v * cos_s_angle;
    let a1 = r * cos_u;
    let a2 = r * sin_u;
    Pnt(comb4(a1, x, a2, y, a3, z, p))
}

/// ElSLib::CylinderValue (= CylinderD0)
#[inline]
pub fn cylinder_value(u: f64, v: f64, pos: &Ax3, radius: f64) -> Pnt {
    let (sin_u, cos_u) = sin_cos(u);
    let (x, y, z, p) = frame(pos);
    let a1 = radius * cos_u;
    let a2 = radius * sin_u;
    Pnt(comb4(a1, x, a2, y, v, z, p))
}

/// ElSLib::SphereValue (= SphereD0)
#[inline]
pub fn sphere_value(u: f64, v: f64, pos: &Ax3, radius: f64) -> Pnt {
    let (sin_v, cos_v) = sin_cos(v);
    let (sin_u, cos_u) = sin_cos(u);
    let (x, y, z, p) = frame(pos);
    let r = radius * cos_v;
    let a3 = radius * sin_v;
    let a1 = r * cos_u;
    let a2 = r * sin_u;
    Pnt(comb4(a1, x, a2, y, a3, z, p))
}

/// ElSLib::TorusValue (= TorusD0; coefficients below 10 (R + r) eps are snapped to 0, as in OCCT).
#[inline]
pub fn torus_value(u: f64, v: f64, pos: &Ax3, major_radius: f64, minor_radius: f64) -> Pnt {
    let (sin_v, cos_v) = sin_cos(v);
    let (sin_u, cos_u) = sin_cos(u);
    let (x, y, z, p) = frame(pos);
    let r = major_radius + minor_radius * cos_v;
    let mut a3 = minor_radius * sin_v;
    let mut a1 = r * cos_u;
    let mut a2 = r * sin_u;
    let eps = torus_eps(major_radius, minor_radius);
    clamp_eps(&mut a1, eps);
    clamp_eps(&mut a2, eps);
    clamp_eps(&mut a3, eps);
    Pnt(comb4(a1, x, a2, y, a3, z, p))
}

/// ElSLib::PlaneD0
#[inline]
pub fn plane_d0(u: f64, v: f64, pos: &Ax3) -> Pnt {
    plane_value(u, v, pos)
}
/// ElSLib::ConeD0
#[inline]
pub fn cone_d0(u: f64, v: f64, pos: &Ax3, radius: f64, s_angle: f64) -> Pnt {
    cone_value(u, v, pos, radius, s_angle)
}
/// ElSLib::CylinderD0
#[inline]
pub fn cylinder_d0(u: f64, v: f64, pos: &Ax3, radius: f64) -> Pnt {
    cylinder_value(u, v, pos, radius)
}
/// ElSLib::SphereD0
#[inline]
pub fn sphere_d0(u: f64, v: f64, pos: &Ax3, radius: f64) -> Pnt {
    sphere_value(u, v, pos, radius)
}
/// ElSLib::TorusD0
#[inline]
pub fn torus_d0(u: f64, v: f64, pos: &Ax3, major_radius: f64, minor_radius: f64) -> Pnt {
    torus_value(u, v, pos, major_radius, minor_radius)
}

// ---------------------------------------------------------------------------------------------------- DN

/// ElSLib::PlaneDN
#[inline]
pub fn plane_dn(_u: f64, _v: f64, pos: &Ax3, nu: i32, nv: i32) -> Vec3 {
    if nu == 0 && nv == 1 {
        Vec3::from_dir(pos.y_direction())
    } else if nu == 1 && nv == 0 {
        Vec3::from_dir(pos.x_direction())
    } else {
        ZERO
    }
}

/// ElSLib::ConeDN (Nu = Nv = 0 returns the point, as OCCT does).
pub fn cone_dn(u: f64, v: f64, pos: &Ax3, radius: f64, s_angle: f64, nu: i32, nv: i32) -> Vec3 {
    let mut xdir = pos.x_direction().xyz();
    let mut ydir = pos.y_direction().xyz();
    let um = u + nu as f64 * FRAC_PI_2;
    let (sin_um, cos_um) = sin_cos(um);
    xdir.multiply(cos_um);
    ydir.multiply(sin_um);
    xdir += ydir;
    if nv == 0 {
        xdir.multiply(radius + v * sin_alone(s_angle));
        if nu == 0 {
            xdir += pos.location().xyz();
        }
        Vec3(xdir)
    } else if nv == 1 {
        // sin(SAngle) alone in the Nv = 0 branch, sincos(SAngle) here, as in the OCCT binary.
        let (sin_a, cos_a) = sin_cos(s_angle);
        xdir.multiply(sin_a);
        if nu == 0 {
            xdir += pos.direction().xyz() * cos_a;
        }
        Vec3(xdir)
    } else {
        ZERO
    }
}

/// ElSLib::CylinderDN
pub fn cylinder_dn(u: f64, _v: f64, pos: &Ax3, radius: f64, nu: i32, nv: i32) -> Vec3 {
    let (sin_u, cos_u) = sin_cos(u);
    if nu + nv < 1 || nu < 0 || nv < 0 {
        return Vec3::default();
    }
    if nv == 0 {
        let rcos = radius * cos_u;
        let rsin = radius * sin_u;
        let mut xdir = pos.x_direction().xyz();
        let mut ydir = pos.y_direction().xyz();
        if (nu + 6) % 4 == 0 {
            xdir.multiply(-rcos);
            ydir.multiply(-rsin);
        } else if (nu + 5) % 4 == 0 {
            xdir.multiply(rsin);
            ydir.multiply(-rcos);
        } else if (nu + 3) % 4 == 0 {
            xdir.multiply(-rsin);
            ydir.multiply(rcos);
        } else if nu % 4 == 0 {
            xdir.multiply(rcos);
            ydir.multiply(rsin);
        }
        xdir += ydir;
        Vec3(xdir)
    } else if nv == 1 && nu == 0 {
        Vec3::from_dir(pos.direction())
    } else {
        ZERO
    }
}

#[inline]
fn is_odd(n: i32) -> bool {
    n % 2 == 1
}
#[inline]
fn is_even(n: i32) -> bool {
    n % 2 == 0
}

/// ElSLib::SphereDN
pub fn sphere_dn(u: f64, v: f64, pos: &Ax3, radius: f64, nu: i32, nv: i32) -> Vec3 {
    let (sin_u, cos_u) = sin_cos(u);
    let (sin_v, cos_v) = sin_cos(v);
    if nu + nv < 1 || nu < 0 || nv < 0 {
        return Vec3::default();
    }
    let rcos_v = radius * cos_v;
    let (xd, yd, zd, _) = frame(pos);
    let mut r;
    if nu == 0 {
        let rsin_v = radius * sin_v;
        let (a1, a2, a3) = if is_odd(nv) {
            (-rsin_v * cos_u, -rsin_v * sin_u, rcos_v)
        } else {
            (-rcos_v * cos_u, -rcos_v * sin_u, -rsin_v)
        };
        r = comb3(a1, xd, a2, yd, a3, zd);
        if (nv + 2) % 4 != 0 && (nv + 3) % 4 != 0 {
            r = r.reversed();
        }
    } else if nv == 0 {
        let (a1, a2) = if is_odd(nu) {
            (-rcos_v * sin_u, rcos_v * cos_u)
        } else {
            (rcos_v * cos_u, rcos_v * sin_u)
        };
        r = comb2(a1, xd, a2, yd);
        if (nu + 2) % 4 == 0 || (nu + 1) % 4 == 0 {
            r = r.reversed();
        }
    } else {
        let rsin_v = radius * sin_v;
        let (a1, a2) = if is_odd(nu) {
            (-sin_u, cos_u)
        } else {
            (-cos_u, -sin_u)
        };
        let a3 = if is_odd(nv) { -rsin_v } else { -rcos_v };
        r = XYZ::new(
            (a1 * xd.x + a2 * yd.x) * a3,
            (a1 * xd.y + a2 * yd.y) * a3,
            (a1 * xd.z + a2 * yd.z) * a3,
        );
        let u23 = (nu + 2) % 4 == 0 || (nu + 3) % 4 == 0;
        let v23 = (nv + 2) % 4 == 0 || (nv + 3) % 4 == 0;
        if (!u23 && v23) || (u23 && !v23) {
            r = r.reversed();
        }
    }
    Vec3(r)
}

/// ElSLib::TorusDN
pub fn torus_dn(
    u: f64,
    v: f64,
    pos: &Ax3,
    major_radius: f64,
    minor_radius: f64,
    nu: i32,
    nv: i32,
) -> Vec3 {
    if nu + nv < 1 || nu < 0 || nv < 0 {
        return Vec3::default();
    }
    // sincos(U); cos(V) and sin(V) stay separate calls in every branch, as in the OCCT binary.
    let (sin_u, cos_u) = sin_cos(u);
    let (xd, yd, zd, _) = frame(pos);
    let eps = torus_eps(major_radius, minor_radius);
    let mut r = XYZ::new(0., 0., 0.);
    if nv == 0 {
        let rr = major_radius + minor_radius * cos_alone(v);
        let (mut a1, mut a2) = if is_odd(nu) {
            (-rr * sin_u, rr * cos_u)
        } else {
            (-rr * cos_u, -rr * sin_u)
        };
        clamp_eps(&mut a1, eps);
        clamp_eps(&mut a2, eps);
        r = comb2(a1, xd, a2, yd);
        if (nu + 2) % 4 != 0 && (nu + 3) % 4 != 0 {
            r = r.reversed();
        }
    } else if nu == 0 {
        let rcos_v = minor_radius * cos_alone(v);
        let rsin_v = minor_radius * sin_alone(v);
        let (mut a1, mut a2, mut a3) = if is_odd(nv) {
            (-rsin_v * cos_u, -rsin_v * sin_u, rcos_v)
        } else {
            (-rcos_v * cos_u, -rcos_v * sin_u, -rsin_v)
        };
        clamp_eps(&mut a1, eps);
        clamp_eps(&mut a2, eps);
        clamp_eps(&mut a3, eps);
        r = comb3(a1, xd, a2, yd, a3, zd);
        if (nv + 2) % 4 != 0 && (nv + 3) % 4 != 0 {
            r = r.reversed();
        }
    } else if is_odd(nu) && is_odd(nv) {
        let rsin_v = minor_radius * sin_alone(v);
        let mut a1 = rsin_v * sin_u;
        let mut a2 = -rsin_v * cos_u;
        clamp_eps(&mut a1, eps);
        clamp_eps(&mut a2, eps);
        r = comb2(a1, xd, a2, yd);
    } else if is_even(nu) && is_even(nv) {
        let rcos_v = minor_radius * cos_alone(v);
        let mut a1 = rcos_v * cos_u;
        let mut a2 = rcos_v * sin_u;
        clamp_eps(&mut a1, eps);
        clamp_eps(&mut a2, eps);
        r = comb2(a1, xd, a2, yd);
    } else if is_even(nv) && is_odd(nu) {
        let rcos_v = minor_radius * cos_alone(v);
        let mut a1 = rcos_v * sin_u;
        let mut a2 = -rcos_v * cos_u;
        clamp_eps(&mut a1, eps);
        clamp_eps(&mut a2, eps);
        r = comb2(a1, xd, a2, yd);
        if (nv + nu + 3) % 4 == 0 {
            r = r.reversed();
        }
    } else if is_odd(nv) && is_even(nu) {
        let rsin_v = minor_radius * sin_alone(v);
        let mut a1 = rsin_v * cos_u;
        let mut a2 = rsin_v * sin_u;
        clamp_eps(&mut a1, eps);
        clamp_eps(&mut a2, eps);
        r = comb2(a1, xd, a2, yd);
        if (nu + nv + 3) % 4 == 0 {
            r = r.reversed();
        }
    }
    Vec3(r)
}

// ---------------------------------------------------------------------------------------------------- D1

/// ElSLib::PlaneD1 -> (P, Vu, Vv)
#[inline]
pub fn plane_d1(u: f64, v: f64, pos: &Ax3) -> (Pnt, Vec3, Vec3) {
    let (x, y, _, _) = frame(pos);
    (plane_value(u, v, pos), Vec3(x), Vec3(y))
}

/// ElSLib::ConeD1 -> (P, Vu, Vv)
#[inline]
pub fn cone_d1(u: f64, v: f64, pos: &Ax3, radius: f64, s_angle: f64) -> (Pnt, Vec3, Vec3) {
    let (sin_u, cos_u) = sin_cos(u);
    let (sin_a, cos_a) = sin_cos(s_angle);
    let (x, y, z, p) = frame(pos);
    let r = radius + v * sin_a;
    let a3 = v * cos_a;
    let a1 = r * cos_u;
    let a2 = r * sin_u;
    let r1 = sin_a * cos_u;
    let r2 = sin_a * sin_u;
    (
        Pnt(comb4(a1, x, a2, y, a3, z, p)),
        Vec3(comb2(-a2, x, a1, y)),
        Vec3(comb3(r1, x, r2, y, cos_a, z)),
    )
}

/// ElSLib::CylinderD1 -> (P, Vu, Vv)
#[inline]
pub fn cylinder_d1(u: f64, v: f64, pos: &Ax3, radius: f64) -> (Pnt, Vec3, Vec3) {
    let (sin_u, cos_u) = sin_cos(u);
    let (x, y, z, p) = frame(pos);
    let a1 = radius * cos_u;
    let a2 = radius * sin_u;
    (
        Pnt(comb4(a1, x, a2, y, v, z, p)),
        Vec3(comb2(-a2, x, a1, y)),
        Vec3(z),
    )
}

/// ElSLib::SphereD1 -> (P, Vu, Vv)
#[inline]
pub fn sphere_d1(u: f64, v: f64, pos: &Ax3, radius: f64) -> (Pnt, Vec3, Vec3) {
    let (sin_u, cos_u) = sin_cos(u);
    let (sin_v, cos_v) = sin_cos(v);
    let (x, y, z, p) = frame(pos);
    let r1 = radius * cos_v;
    let r2 = radius * sin_v;
    let a1 = r1 * cos_u;
    let a2 = r1 * sin_u;
    let a3 = r2 * cos_u;
    let a4 = r2 * sin_u;
    (
        Pnt(comb4(a1, x, a2, y, r2, z, p)),
        Vec3(comb2(-a2, x, a1, y)),
        Vec3(comb_mm_p(a3, x, a4, y, r1, z)),
    )
}

/// ElSLib::TorusD1 -> (P, Vu, Vv)
#[inline]
pub fn torus_d1(
    u: f64,
    v: f64,
    pos: &Ax3,
    major_radius: f64,
    minor_radius: f64,
) -> (Pnt, Vec3, Vec3) {
    let (sin_u, cos_u) = sin_cos(u);
    let (sin_v, cos_v) = sin_cos(v);
    let (x, y, z, p) = frame(pos);
    let r1 = minor_radius * cos_v;
    let r2 = minor_radius * sin_v;
    let r = major_radius + r1;
    let mut a1 = r * cos_u;
    let mut a2 = r * sin_u;
    let mut a3 = r2 * cos_u;
    let mut a4 = r2 * sin_u;
    let eps = torus_eps(major_radius, minor_radius);
    clamp_eps(&mut a1, eps);
    clamp_eps(&mut a2, eps);
    clamp_eps(&mut a3, eps);
    clamp_eps(&mut a4, eps);
    (
        Pnt(comb4(a1, x, a2, y, r2, z, p)),
        Vec3(comb2(-a2, x, a1, y)),
        Vec3(comb_mm_p(a3, x, a4, y, r1, z)),
    )
}

// ---------------------------------------------------------------------------------------------------- D2

/// ElSLib::ConeD2
pub fn cone_d2(u: f64, v: f64, pos: &Ax3, radius: f64, s_angle: f64) -> SurfD2 {
    let (sin_u, cos_u) = sin_cos(u);
    let (sin_a, cos_a) = sin_cos(s_angle);
    let (x, y, z, p) = frame(pos);
    let r = radius + v * sin_a;
    let a3 = v * cos_a;
    let a1 = r * cos_u;
    let a2 = r * sin_u;
    let r1 = sin_a * cos_u;
    let r2 = sin_a * sin_u;
    let som1 = comb2(a1, x, a2, y);
    SurfD2 {
        p: Pnt(XYZ::new(
            som1.x + a3 * z.x + p.x,
            som1.y + a3 * z.y + p.y,
            som1.z + a3 * z.z + p.z,
        )),
        vu: Vec3(comb2(-a2, x, a1, y)),
        vv: Vec3(comb3(r1, x, r2, y, cos_a, z)),
        vuu: Vec3(som1.reversed()),
        vvv: ZERO,
        vuv: Vec3(comb2(-r2, x, r1, y)),
    }
}

/// ElSLib::CylinderD2
pub fn cylinder_d2(u: f64, v: f64, pos: &Ax3, radius: f64) -> SurfD2 {
    let (sin_u, cos_u) = sin_cos(u);
    let (x, y, z, p) = frame(pos);
    let a1 = radius * cos_u;
    let a2 = radius * sin_u;
    let som1 = comb2(a1, x, a2, y);
    SurfD2 {
        p: Pnt(XYZ::new(
            som1.x + v * z.x + p.x,
            som1.y + v * z.y + p.y,
            som1.z + v * z.z + p.z,
        )),
        vu: Vec3(comb2(-a2, x, a1, y)),
        vv: Vec3(z),
        vuu: Vec3(som1.reversed()),
        vvv: ZERO,
        vuv: ZERO,
    }
}

/// Shared tail of SphereD2/TorusD2/SphereD3/TorusD3: P, Vu, Vv, Vuu, Vuv from the coefficients.
#[inline]
#[allow(clippy::too_many_arguments)]
fn spherical_d2(
    x: XYZ,
    y: XYZ,
    z: XYZ,
    p: XYZ,
    a1: f64,
    a2: f64,
    a3: f64,
    a4: f64,
    r1: f64,
    r2: f64,
) -> (SurfD2, XYZ, XYZ) {
    let som1 = comb2(a1, x, a2, y);
    let r2z = XYZ::new(r2 * z.x, r2 * z.y, r2 * z.z);
    let d = SurfD2 {
        p: Pnt(XYZ::new(
            som1.x + r2z.x + p.x,
            som1.y + r2z.y + p.y,
            som1.z + r2z.z + p.z,
        )),
        vu: Vec3(comb2(-a2, x, a1, y)),
        vv: Vec3(comb_mm_p(a3, x, a4, y, r1, z)),
        vuu: Vec3(som1.reversed()),
        vvv: ZERO,
        vuv: Vec3(diff2(a4, x, a3, y)),
    };
    (d, som1, r2z)
}

/// ElSLib::SphereD2
pub fn sphere_d2(u: f64, v: f64, pos: &Ax3, radius: f64) -> SurfD2 {
    let (sin_u, cos_u) = sin_cos(u);
    let (sin_v, cos_v) = sin_cos(v);
    let (x, y, z, p) = frame(pos);
    let r1 = radius * cos_v;
    let r2 = radius * sin_v;
    let a1 = r1 * cos_u;
    let a2 = r1 * sin_u;
    let a3 = r2 * cos_u;
    let a4 = r2 * sin_u;
    let (mut d, som1, r2z) = spherical_d2(x, y, z, p, a1, a2, a3, a4, r1, r2);
    d.vvv = Vec3(XYZ::new(-som1.x - r2z.x, -som1.y - r2z.y, -som1.z - r2z.z));
    d
}

/// The snapped coefficients (A1..A6, R1, R2) of TorusD2/TorusD3.
#[inline]
fn torus_coefs(u: f64, v: f64, major_radius: f64, minor_radius: f64) -> [f64; 8] {
    let (sin_u, cos_u) = sin_cos(u);
    let (sin_v, cos_v) = sin_cos(v);
    let r1 = minor_radius * cos_v;
    let r2 = minor_radius * sin_v;
    let r = major_radius + r1;
    let mut a = [
        r * cos_u,
        r * sin_u,
        r2 * cos_u,
        r2 * sin_u,
        r1 * cos_u,
        r1 * sin_u,
    ];
    let eps = torus_eps(major_radius, minor_radius);
    for ai in &mut a {
        clamp_eps(ai, eps);
    }
    [a[0], a[1], a[2], a[3], a[4], a[5], r1, r2]
}

/// -a5 X - a6 Y - R2Z
#[inline]
fn torus_vvv(a5: f64, x: XYZ, a6: f64, y: XYZ, r2z: XYZ) -> XYZ {
    XYZ::new(
        -a5 * x.x - a6 * y.x - r2z.x,
        -a5 * x.y - a6 * y.y - r2z.y,
        -a5 * x.z - a6 * y.z - r2z.z,
    )
}

/// ElSLib::TorusD2
pub fn torus_d2(u: f64, v: f64, pos: &Ax3, major_radius: f64, minor_radius: f64) -> SurfD2 {
    let (x, y, z, p) = frame(pos);
    let [a1, a2, a3, a4, a5, a6, r1, r2] = torus_coefs(u, v, major_radius, minor_radius);
    let (mut d, _, r2z) = spherical_d2(x, y, z, p, a1, a2, a3, a4, r1, r2);
    d.vvv = Vec3(torus_vvv(a5, x, a6, y, r2z));
    d
}

// ---------------------------------------------------------------------------------------------------- D3

/// ElSLib::ConeD3
pub fn cone_d3(u: f64, v: f64, pos: &Ax3, radius: f64, s_angle: f64) -> SurfD3 {
    let (sin_u, cos_u) = sin_cos(u);
    let (sin_a, cos_a) = sin_cos(s_angle);
    let (x, y, z, p) = frame(pos);
    let r = radius + v * sin_a;
    let a3 = v * cos_a;
    let a1 = r * cos_u;
    let a2 = r * sin_u;
    let r1 = sin_a * cos_u;
    let r2 = sin_a * sin_u;
    let som1 = comb2(a1, x, a2, y);
    let som2 = comb2(r1, x, r2, y);
    let dif1 = diff2(a2, x, a1, y);
    SurfD3 {
        p: Pnt(XYZ::new(
            som1.x + a3 * z.x + p.x,
            som1.y + a3 * z.y + p.y,
            som1.z + a3 * z.z + p.z,
        )),
        vu: Vec3(dif1.reversed()),
        vv: Vec3(XYZ::new(
            som2.x + cos_a * z.x,
            som2.y + cos_a * z.y,
            som2.z + cos_a * z.z,
        )),
        vuu: Vec3(som1.reversed()),
        vvv: ZERO,
        vuv: Vec3(comb2(-r2, x, r1, y)),
        vuuu: Vec3(dif1),
        vvvv: ZERO,
        vuuv: Vec3(som2.reversed()),
        vuvv: ZERO,
    }
}

/// ElSLib::CylinderD3
pub fn cylinder_d3(u: f64, v: f64, pos: &Ax3, radius: f64) -> SurfD3 {
    let (sin_u, cos_u) = sin_cos(u);
    let (x, y, z, p) = frame(pos);
    let a1 = radius * cos_u;
    let a2 = radius * sin_u;
    let som1 = comb2(a1, x, a2, y);
    let dif1 = diff2(a2, x, a1, y);
    SurfD3 {
        p: Pnt(XYZ::new(
            som1.x + v * z.x + p.x,
            som1.y + v * z.y + p.y,
            som1.z + v * z.z + p.z,
        )),
        vu: Vec3(dif1.reversed()),
        vv: Vec3(z),
        vuu: Vec3(som1.reversed()),
        vvv: ZERO,
        vuv: ZERO,
        vuuu: Vec3(dif1),
        vvvv: ZERO,
        vuuv: ZERO,
        vuvv: ZERO,
    }
}

/// The common part of SphereD3 and TorusD3.
#[inline]
#[allow(clippy::too_many_arguments)]
fn spherical_d3(
    x: XYZ,
    y: XYZ,
    z: XYZ,
    p: XYZ,
    a1: f64,
    a2: f64,
    a3: f64,
    a4: f64,
    r1: f64,
    r2: f64,
) -> (SurfD3, XYZ, XYZ, XYZ) {
    let som1 = comb2(a1, x, a2, y);
    let som3 = comb2(a3, x, a4, y);
    let dif1 = diff2(a2, x, a1, y);
    let r1z = XYZ::new(r1 * z.x, r1 * z.y, r1 * z.z);
    let r2z = XYZ::new(r2 * z.x, r2 * z.y, r2 * z.z);
    let d = SurfD3 {
        p: Pnt(XYZ::new(
            som1.x + r2z.x + p.x,
            som1.y + r2z.y + p.y,
            som1.z + r2z.z + p.z,
        )),
        vu: Vec3(dif1.reversed()),
        vv: Vec3(XYZ::new(-som3.x + r1z.x, -som3.y + r1z.y, -som3.z + r1z.z)),
        vuu: Vec3(som1.reversed()),
        vvv: ZERO,
        vuv: Vec3(diff2(a4, x, a3, y)),
        vuuu: Vec3(dif1),
        vvvv: Vec3(XYZ::new(som3.x - r1z.x, som3.y - r1z.y, som3.z - r1z.z)),
        vuuv: Vec3(som3),
        vuvv: ZERO,
    };
    (d, som1, r2z, dif1)
}

/// ElSLib::SphereD3
pub fn sphere_d3(u: f64, v: f64, pos: &Ax3, radius: f64) -> SurfD3 {
    let (sin_u, cos_u) = sin_cos(u);
    let (sin_v, cos_v) = sin_cos(v);
    let (x, y, z, p) = frame(pos);
    let r1 = radius * cos_v;
    let r2 = radius * sin_v;
    let a1 = r1 * cos_u;
    let a2 = r1 * sin_u;
    let a3 = r2 * cos_u;
    let a4 = r2 * sin_u;
    let (mut d, som1, r2z, dif1) = spherical_d3(x, y, z, p, a1, a2, a3, a4, r1, r2);
    d.vvv = Vec3(XYZ::new(-som1.x - r2z.x, -som1.y - r2z.y, -som1.z - r2z.z));
    d.vuvv = Vec3(dif1);
    d
}

/// ElSLib::TorusD3
pub fn torus_d3(u: f64, v: f64, pos: &Ax3, major_radius: f64, minor_radius: f64) -> SurfD3 {
    let (x, y, z, p) = frame(pos);
    let [a1, a2, a3, a4, a5, a6, r1, r2] = torus_coefs(u, v, major_radius, minor_radius);
    let (mut d, _, r2z, _) = spherical_d3(x, y, z, p, a1, a2, a3, a4, r1, r2);
    d.vvv = Vec3(torus_vvv(a5, x, a6, y, r2z));
    d.vuvv = Vec3(diff2(a6, x, a5, y));
    d
}

// ---------------------------------------------------------------------------------------------------- parameters

/// P in the local coordinates of `pos` (gp_Trsf::SetTransformation(Pos) then P.Transformed).
#[inline]
fn local(pos: &Ax3, p: &Pnt) -> Pnt {
    let mut t = Trsf::new();
    t.set_transformation_to(pos);
    p.transformed(&t)
}

/// ElSLib::PlaneParameters -> (U, V)
#[inline]
pub fn plane_parameters(pos: &Ax3, p: &Pnt) -> (f64, f64) {
    let l = local(pos, p);
    (l.x(), l.y())
}

/// ElSLib::CylinderParameters -> (U in [0, 2PI], V)
#[inline]
pub fn cylinder_parameters(pos: &Ax3, _radius: f64, p: &Pnt) -> (f64, f64) {
    let l = local(pos, p);
    let mut u = l.y().atan2(l.x());
    normalize_angle(&mut u);
    (u, l.z())
}

/// ElSLib::ConeParameters -> (U in [0, 2PI], V)
pub fn cone_parameters(pos: &Ax3, radius: f64, s_angle: f64, p: &Pnt) -> (f64, f64) {
    let l = local(pos, p);
    let (sin_a, cos_a) = sin_cos(s_angle);
    let mut u = if l.x().abs() < RESOLUTION && l.y().abs() < RESOLUTION {
        0.0
    } else if -radius > l.z() * s_angle.tan() {
        (-l.y()).atan2(-l.x())
    } else {
        l.y().atan2(l.x())
    };
    normalize_angle(&mut u);
    let (sin_u, cos_u) = sin_cos(u);
    let v = sin_a * (l.x() * cos_u + l.y() * sin_u - radius) + cos_a * l.z();
    (u, v)
}

/// ElSLib::SphereParameters -> (U in [0, 2PI], V in [-PI/2, PI/2])
pub fn sphere_parameters(pos: &Ax3, _radius: f64, p: &Pnt) -> (f64, f64) {
    let (x, y, z) = local(pos, p).coord();
    let l = (x * x + y * y).sqrt();
    if l < RESOLUTION {
        let v = if z > 0. { FRAC_PI_2 } else { -FRAC_PI_2 };
        (0., v)
    } else {
        let v = (z / l).atan();
        let mut u = y.atan2(x);
        normalize_angle(&mut u);
        (u, v)
    }
}

/// ElSLib::TorusParameters -> (U, V in [0, 2PI])
pub fn torus_parameters(pos: &Ax3, major_radius: f64, minor_radius: f64, p: &Pnt) -> (f64, f64) {
    let (x, y, z) = local(pos, p).coord();
    let mut u = y.atan2(x);
    if major_radius < minor_radius {
        let (sinu, cosu) = sin_cos(u);
        let z2 = z * z;
        let min_r2 = minor_radius * minor_radius;
        let rcos_u = major_radius * cosu;
        let rsin_u = major_radius * sinu;
        let xm = x - rcos_u;
        let ym = y - rsin_u;
        let xp = x + rcos_u;
        let yp = y + rsin_u;
        let d1 = xm * xm + ym * ym + z2 - min_r2;
        let d2 = xp * xp + yp * yp + z2 - min_r2;
        if d2.abs() < d1.abs() {
            u += std::f64::consts::PI;
        }
    }
    normalize_angle(&mut u);
    let (sinu, cosu) = sin_cos(u);
    let dx = Dir::new_nc(cosu, sinu, 0.);
    let dpv = XYZ::new(x - major_radius * cosu, y - major_radius * sinu, z);
    let mut v = if dpv.modulus() <= RESOLUTION {
        0.
    } else {
        let dp = Dir::new_nc(dpv.x, dpv.y, dpv.z);
        dx.angle_with_ref(&dp, &dx.crossed_nc(&Dir::DZ))
    };
    normalize_angle(&mut v);
    (u, v)
}

// ---------------------------------------------------------------------------------------------------- iso curves

use crate::ax2::Ax2;
use crate::{Circ, Cone, Cylinder, Lin, Pln, Sphere, Torus};

/// gp_Ax3::Ax2() without the construction check (ElSLib.cxx is built with No_Exception).
#[inline]
fn ax3_ax2(a: &Ax3) -> Ax2 {
    let mut zz = *a.direction();
    if !a.direct() {
        zz.reverse();
    }
    Ax2::new_nc(*a.location(), zz, *a.x_direction())
}

/// gp_Circ(A2, R) without the negative-radius check.
#[inline]
fn circ_nc(pos: Ax2, radius: f64) -> Circ {
    Circ { pos, radius }
}

/// gp_Vec -> gp_Dir conversion (normalises, no null check).
#[inline]
fn vdir(v: &Vec3) -> Dir {
    Dir::new_nc(v.0.x, v.0.y, v.0.z)
}

/// ElSLib::PlaneUIso: the line V -> P(U, V).
pub fn plane_u_iso(pos: &Ax3, u: f64) -> Lin {
    let mut l = Lin::from_pnt_dir(*pos.location(), *pos.y_direction());
    let mut ve = Vec3::from_dir(pos.x_direction());
    ve.multiply(u);
    l.translate(&ve);
    l
}

/// ElSLib::CylinderUIso
pub fn cylinder_u_iso(pos: &Ax3, radius: f64, u: f64) -> Lin {
    let (p, _du, dv) = cylinder_d1(u, 0., pos, radius);
    Lin::from_pnt_dir(p, vdir(&dv))
}

/// ElSLib::ConeUIso
pub fn cone_u_iso(pos: &Ax3, radius: f64, s_angle: f64, u: f64) -> Lin {
    let (p, _du, dv) = cone_d1(u, 0., pos, radius, s_angle);
    Lin::from_pnt_dir(p, vdir(&dv))
}

/// The meridian plane axes of SphereUIso / TorusUIso: (Loc, cx ^ dz, cx) with cx = cos(U) X + sin(U) Y.
#[inline]
fn meridian(pos: &Ax3, u: f64) -> (Ax2, Dir) {
    let (sin_u, cos_u) = sin_cos(u);
    let dx = Vec3::from_dir(pos.x_direction());
    let dy = Vec3::from_dir(pos.y_direction());
    let dz = *pos.direction();
    let cx = vdir(&(cos_u * dx + sin_u * dy));
    (Ax2::new_nc(*pos.location(), cx.crossed_nc(&dz), cx), cx)
}

/// ElSLib::SphereUIso: the meridian circle at U.
pub fn sphere_u_iso(pos: &Ax3, radius: f64, u: f64) -> Circ {
    let (axes, _) = meridian(pos, u);
    circ_nc(axes, radius)
}

/// ElSLib::TorusUIso: the meridian circle at U.
pub fn torus_u_iso(pos: &Ax3, major_radius: f64, minor_radius: f64, u: f64) -> Circ {
    let (mut axes, cx) = meridian(pos, u);
    let mut ve = Vec3::from_dir(&cx);
    ve.multiply(major_radius);
    axes.translate(&ve);
    circ_nc(axes, minor_radius)
}

/// ElSLib::PlaneVIso: the line U -> P(U, V).
pub fn plane_v_iso(pos: &Ax3, v: f64) -> Lin {
    let mut l = Lin::from_pnt_dir(*pos.location(), *pos.x_direction());
    let mut ve = Vec3::from_dir(pos.y_direction());
    ve.multiply(v);
    l.translate(&ve);
    l
}

/// ElSLib::CylinderVIso
pub fn cylinder_v_iso(pos: &Ax3, radius: f64, v: f64) -> Circ {
    let mut axes = ax3_ax2(pos);
    let mut ve = Vec3::from_dir(pos.direction());
    ve.multiply(v);
    axes.translate(&ve);
    circ_nc(axes, radius)
}

/// ElSLib::ConeVIso (a negative section radius flips X and Y).
pub fn cone_v_iso(pos: &Ax3, radius: f64, s_angle: f64, v: f64) -> Circ {
    let (sin_s_angle, cos_s_angle) = sin_cos(s_angle);
    let mut axes = *pos;
    let mut ve = Vec3::from_dir(pos.direction());
    ve.multiply(v * cos_s_angle);
    axes.translate(&ve);
    let mut r = radius + v * sin_s_angle;
    if r < 0. {
        axes.x_reverse();
        axes.y_reverse();
        r = -r;
    }
    circ_nc(ax3_ax2(&axes), r)
}

/// ElSLib::SphereVIso (a negative parallel radius reverses the axis).
pub fn sphere_v_iso(pos: &Ax3, radius: f64, v: f64) -> Circ {
    let (sin_v, cos_v) = sin_cos(v);
    let mut axes = ax3_ax2(pos);
    let mut ve = Vec3::from_dir(pos.direction());
    ve.multiply(radius * sin_v);
    axes.translate(&ve);
    let mut r = radius * cos_v;
    if r < 0. {
        let d = axes.direction().reversed();
        // -Direction is perpendicular to XDirection, so gp_Ax2::SetDirection cannot fail here.
        let _ = axes.set_direction(&d);
        r = -r;
    }
    circ_nc(axes, r)
}

/// ElSLib::TorusVIso. Pos goes through gp_Ax3(Pos.Ax2()), which makes it right-handed first.
pub fn torus_v_iso(pos: &Ax3, major_radius: f64, minor_radius: f64, v: f64) -> Circ {
    let (sin_v, cos_v) = sin_cos(v);
    let mut axes = Ax3::from_ax2(&ax3_ax2(pos));
    let mut ve = Vec3::from_dir(pos.direction());
    ve.multiply(minor_radius * sin_v);
    axes.translate(&ve);
    let mut r = major_radius + minor_radius * cos_v;
    if r < 0. {
        axes.x_reverse();
        axes.y_reverse();
        r = -r;
    }
    circ_nc(ax3_ax2(&axes), r)
}

// ---------------------------------------------------------------------------------------------------- surface-type overloads
// ElSLib.lxx: thin wrappers passing the surface's position and radii (gp_Cone passes RefRadius and SemiAngle).

/// ElSLib::Value(U, V, gp_Pln)
#[inline]
pub fn value_pln(u: f64, v: f64, pl: &Pln) -> Pnt {
    plane_value(u, v, pl.position())
}
/// ElSLib::Value(U, V, gp_Cone)
#[inline]
pub fn value_cone(u: f64, v: f64, c: &Cone) -> Pnt {
    cone_value(u, v, c.position(), c.ref_radius(), c.semi_angle())
}
/// ElSLib::Value(U, V, gp_Cylinder)
#[inline]
pub fn value_cylinder(u: f64, v: f64, c: &Cylinder) -> Pnt {
    cylinder_value(u, v, c.position(), c.radius())
}
/// ElSLib::Value(U, V, gp_Sphere)
#[inline]
pub fn value_sphere(u: f64, v: f64, s: &Sphere) -> Pnt {
    sphere_value(u, v, s.position(), s.radius())
}
/// ElSLib::Value(U, V, gp_Torus)
#[inline]
pub fn value_torus(u: f64, v: f64, t: &Torus) -> Pnt {
    torus_value(u, v, t.position(), t.major_radius(), t.minor_radius())
}
/// ElSLib::D0(U, V, gp_Pln)
#[inline]
pub fn d0_pln(u: f64, v: f64, pl: &Pln) -> Pnt {
    plane_d0(u, v, pl.position())
}
/// ElSLib::D0(U, V, gp_Cone)
#[inline]
pub fn d0_cone(u: f64, v: f64, c: &Cone) -> Pnt {
    cone_d0(u, v, c.position(), c.ref_radius(), c.semi_angle())
}
/// ElSLib::D0(U, V, gp_Cylinder)
#[inline]
pub fn d0_cylinder(u: f64, v: f64, c: &Cylinder) -> Pnt {
    cylinder_d0(u, v, c.position(), c.radius())
}
/// ElSLib::D0(U, V, gp_Sphere)
#[inline]
pub fn d0_sphere(u: f64, v: f64, s: &Sphere) -> Pnt {
    sphere_d0(u, v, s.position(), s.radius())
}
/// ElSLib::D0(U, V, gp_Torus)
#[inline]
pub fn d0_torus(u: f64, v: f64, t: &Torus) -> Pnt {
    torus_d0(u, v, t.position(), t.major_radius(), t.minor_radius())
}
/// ElSLib::D1(U, V, gp_Pln)
#[inline]
pub fn d1_pln(u: f64, v: f64, pl: &Pln) -> (Pnt, Vec3, Vec3) {
    plane_d1(u, v, pl.position())
}
/// ElSLib::D1(U, V, gp_Cone)
#[inline]
pub fn d1_cone(u: f64, v: f64, c: &Cone) -> (Pnt, Vec3, Vec3) {
    cone_d1(u, v, c.position(), c.ref_radius(), c.semi_angle())
}
/// ElSLib::D1(U, V, gp_Cylinder)
#[inline]
pub fn d1_cylinder(u: f64, v: f64, c: &Cylinder) -> (Pnt, Vec3, Vec3) {
    cylinder_d1(u, v, c.position(), c.radius())
}
/// ElSLib::D1(U, V, gp_Sphere)
#[inline]
pub fn d1_sphere(u: f64, v: f64, s: &Sphere) -> (Pnt, Vec3, Vec3) {
    sphere_d1(u, v, s.position(), s.radius())
}
/// ElSLib::D1(U, V, gp_Torus)
#[inline]
pub fn d1_torus(u: f64, v: f64, t: &Torus) -> (Pnt, Vec3, Vec3) {
    torus_d1(u, v, t.position(), t.major_radius(), t.minor_radius())
}
/// ElSLib::D2(U, V, gp_Cone)
#[inline]
pub fn d2_cone(u: f64, v: f64, c: &Cone) -> SurfD2 {
    cone_d2(u, v, c.position(), c.ref_radius(), c.semi_angle())
}
/// ElSLib::D2(U, V, gp_Cylinder)
#[inline]
pub fn d2_cylinder(u: f64, v: f64, c: &Cylinder) -> SurfD2 {
    cylinder_d2(u, v, c.position(), c.radius())
}
/// ElSLib::D2(U, V, gp_Sphere)
#[inline]
pub fn d2_sphere(u: f64, v: f64, s: &Sphere) -> SurfD2 {
    sphere_d2(u, v, s.position(), s.radius())
}
/// ElSLib::D2(U, V, gp_Torus)
#[inline]
pub fn d2_torus(u: f64, v: f64, t: &Torus) -> SurfD2 {
    torus_d2(u, v, t.position(), t.major_radius(), t.minor_radius())
}
/// ElSLib::D3(U, V, gp_Cone)
#[inline]
pub fn d3_cone(u: f64, v: f64, c: &Cone) -> SurfD3 {
    cone_d3(u, v, c.position(), c.ref_radius(), c.semi_angle())
}
/// ElSLib::D3(U, V, gp_Cylinder)
#[inline]
pub fn d3_cylinder(u: f64, v: f64, c: &Cylinder) -> SurfD3 {
    cylinder_d3(u, v, c.position(), c.radius())
}
/// ElSLib::D3(U, V, gp_Sphere)
#[inline]
pub fn d3_sphere(u: f64, v: f64, s: &Sphere) -> SurfD3 {
    sphere_d3(u, v, s.position(), s.radius())
}
/// ElSLib::D3(U, V, gp_Torus)
#[inline]
pub fn d3_torus(u: f64, v: f64, t: &Torus) -> SurfD3 {
    torus_d3(u, v, t.position(), t.major_radius(), t.minor_radius())
}
/// ElSLib::DN(U, V, gp_Pln, Nu, Nv)
#[inline]
pub fn dn_pln(u: f64, v: f64, pl: &Pln, nu: i32, nv: i32) -> Vec3 {
    plane_dn(u, v, pl.position(), nu, nv)
}
/// ElSLib::DN(U, V, gp_Cone, Nu, Nv)
#[inline]
pub fn dn_cone(u: f64, v: f64, c: &Cone, nu: i32, nv: i32) -> Vec3 {
    cone_dn(u, v, c.position(), c.ref_radius(), c.semi_angle(), nu, nv)
}
/// ElSLib::DN(U, V, gp_Cylinder, Nu, Nv)
#[inline]
pub fn dn_cylinder(u: f64, v: f64, c: &Cylinder, nu: i32, nv: i32) -> Vec3 {
    cylinder_dn(u, v, c.position(), c.radius(), nu, nv)
}
/// ElSLib::DN(U, V, gp_Sphere, Nu, Nv)
#[inline]
pub fn dn_sphere(u: f64, v: f64, s: &Sphere, nu: i32, nv: i32) -> Vec3 {
    sphere_dn(u, v, s.position(), s.radius(), nu, nv)
}
/// ElSLib::DN(U, V, gp_Torus, Nu, Nv)
#[inline]
pub fn dn_torus(u: f64, v: f64, t: &Torus, nu: i32, nv: i32) -> Vec3 {
    torus_dn(
        u,
        v,
        t.position(),
        t.major_radius(),
        t.minor_radius(),
        nu,
        nv,
    )
}
/// ElSLib::Parameters(gp_Pln, P) -> (U, V)
#[inline]
pub fn parameters_pln(pl: &Pln, p: &Pnt) -> (f64, f64) {
    plane_parameters(pl.position(), p)
}
/// ElSLib::Parameters(gp_Cylinder, P) -> (U, V)
#[inline]
pub fn parameters_cylinder(c: &Cylinder, p: &Pnt) -> (f64, f64) {
    cylinder_parameters(c.position(), c.radius(), p)
}
/// ElSLib::Parameters(gp_Cone, P) -> (U, V)
#[inline]
pub fn parameters_cone(c: &Cone, p: &Pnt) -> (f64, f64) {
    cone_parameters(c.position(), c.ref_radius(), c.semi_angle(), p)
}
/// ElSLib::Parameters(gp_Sphere, P) -> (U, V)
#[inline]
pub fn parameters_sphere(s: &Sphere, p: &Pnt) -> (f64, f64) {
    sphere_parameters(s.position(), s.radius(), p)
}
/// ElSLib::Parameters(gp_Torus, P) -> (U, V)
#[inline]
pub fn parameters_torus(t: &Torus, p: &Pnt) -> (f64, f64) {
    torus_parameters(t.position(), t.major_radius(), t.minor_radius(), p)
}
