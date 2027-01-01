//! ElCLib: evaluation, derivatives and parameters of points on lines and conics, 3D and 2D (ported from
//! TKMath/ElCLib/ElCLib.hxx, ElCLib.lxx, ElCLib.cxx).
//!
//! OCCT's overloaded static methods become free functions: the axis-based ones keep OCCT's names
//! (`circle_value`, `ellipse_d2`, `hyperbola_parameter`, ...), 2D ones end in `_2d`. OCCT's output arguments become
//! return values (`circle_d2` returns `(P, V1, V2)`). The convenience overloads on curve types (`ElCLib::Value(U,
//! gp_Circ)`) are `value_circ`, `d1_elips`, `parameter_hypr`, ...; `To3d` is `to3d_pnt`, `to3d_vec`, `to3d_ax2`, ...
//!
//! ElCLib.cxx is library code built with `No_Exception`: nothing here raises, degenerate inputs give what OCCT's
//! release build computes.

use crate::ax1::Ax1;
use crate::ax2::Ax2;
use crate::precision;
use crate::xyz::{Dir, Pnt, Vec3, XYZ};
use std::f64::consts::PI;

const PIPI: f64 = PI + PI;
const NEGATIVE_RESOLUTION: f64 = -precision::REAL_EPSILON;
const RESOLUTION: f64 = precision::REAL_SMALL;

#[cfg(all(target_os = "linux", target_env = "gnu"))]
extern "C" {
    fn sincos(x: f64, sin: *mut f64, cos: *mut f64);
}

/// glibc `sincos(x)` -> (sin x, cos x) on Linux glibc, and `f64::sin_cos` elsewhere.
///
/// GCC merges `sin(x)` and `cos(x)` of the same argument into one `sincos` call (at -O2, glibc targets), and glibc's
/// `sincos` differs from its `sin`/`cos` by 1 ulp for about 0.13% of arguments (measured on glibc 2.35: 6,949 sin and
/// 6,847 cos differences in 10^7 uniform draws on [-100, 100]). Rust has no `sincos`, so wherever the OCCT 8.0.2
/// binary calls `sincos` (checked function by function in the disassembly of libTKMath) the port calls it too on
/// Linux glibc, while macOS/Windows/musl fall back to `f64::sin_cos` so `occt-gp` links natively on all desktop OSes.
///
/// No benchmark motivates this `unsafe`: it is the only way to call the same C function OCCT's binary calls, which
/// is what bit-identical results need. Sound: `sincos` is a pure libm function that writes exactly two f64 through
/// the two pointers, which point to live, aligned, exclusively borrowed locals.
#[inline]
pub fn sin_cos(x: f64) -> (f64, f64) {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        let mut s = 0.0;
        let mut c = 0.0;
        // SAFETY: see above.
        unsafe { sincos(x, &mut s, &mut c) };
        (s, c)
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    {
        x.sin_cos()
    }
}

/// `sin(x)` as a lone libm `sin` call, where OCCT's binary calls `sin` (not `sincos`). LLVM merges `sin(x)` and
/// `cos(x)` of one argument into `sincos` when both land in one function after inlining (seen in the test binary),
/// which would change the result for ~0.13% of arguments; `black_box` makes the two arguments distinct values.
#[inline]
pub(crate) fn sin_alone(x: f64) -> f64 {
    std::hint::black_box(x).sin()
}

/// `cos(x)` as a lone libm `cos` call (see [`sin_alone`]).
#[inline]
pub(crate) fn cos_alone(x: f64) -> f64 {
    std::hint::black_box(x).cos()
}

/// ElCLib.cxx / ElSLib.cxx `normalizeAngle`: into [0, 2PI] (with OCCT's tolerances at both ends).
#[inline]
pub(crate) fn normalize_angle(a: &mut f64) {
    while *a < NEGATIVE_RESOLUTION {
        *a += PIPI;
    }
    while *a > PIPI * (1.0 + RESOLUTION) {
        *a -= PIPI;
    }
    if *a < 0. {
        *a = 0.;
    }
}

/// Standard_Real `Epsilon(x)`: distance from x to the next double away from zero (nextafter towards +-DBL_MAX).
#[inline]
pub(crate) fn epsilon(v: f64) -> f64 {
    if v >= 0.0 {
        let n = if v == f64::MAX {
            v
        } else if v == f64::INFINITY {
            f64::MAX
        } else {
            v.next_up()
        };
        n - v
    } else {
        let n = if v == -f64::MAX {
            v
        } else if v == f64::NEG_INFINITY {
            -f64::MAX
        } else {
            v.next_down()
        };
        v - n
    }
}

/// glibc's `asinh` (sysdeps/ieee754/dbl-64/s_asinh.c, fdlibm). Rust's `f64::asinh` is computed differently, so the
/// port reproduces the C library function OCCT calls, on top of `ln`/`ln_1p`/`sqrt`, which do call glibc.
pub(crate) fn asinh(x: f64) -> f64 {
    // fdlibm's ln2 = 6.93147180559945286227e-01, the same double as LN_2.
    const LN2: f64 = std::f64::consts::LN_2;
    const HUGE: f64 = 1.0e300;
    let hx = (x.to_bits() >> 32) as u32;
    let ix = hx & 0x7fff_ffff;
    if ix < 0x3e30_0000 {
        // |x| < 2**-28
        if HUGE + x > 1.0 {
            return x;
        }
    }
    let w = if ix > 0x41b0_0000 {
        // |x| > 2**28
        if ix >= 0x7ff0_0000 {
            return x + x;
        }
        x.abs().ln() + LN2
    } else {
        let xa = x.abs();
        if ix > 0x4000_0000 {
            // 2**28 > |x| > 2.0
            (2.0 * xa + 1.0 / ((xa * xa + 1.0).sqrt() + xa)).ln()
        } else {
            // 2.0 > |x| > 2**-28
            let t = xa * xa;
            (xa + t / (1.0 + (1.0 + t).sqrt())).ln_1p()
        }
    };
    w.copysign(x)
}

/// ElCLib::InPeriod: U brought into [UFirst, UFirst + period).
pub fn in_period(u: f64, u_first: f64, u_last: f64) -> f64 {
    if precision::is_infinite(u)
        || precision::is_infinite(u_first)
        || precision::is_infinite(u_last)
    {
        return u;
    }
    let period = u_last - u_first;
    if period < epsilon(u_last) {
        return u;
    }
    u_first.max(u + period * ((u_first - u) / period).ceil())
}

/// ElCLib::AdjustPeriodic: adjusts U1, U2 into the period [UFirst, ULast] so that U1 < U2 (returns (U1, U2)).
pub fn adjust_periodic(u_first: f64, u_last: f64, preci: f64, u1: f64, u2: f64) -> (f64, f64) {
    if precision::is_infinite(u_first) || precision::is_infinite(u_last) {
        return (u_first, u_last);
    }
    let period = u_last - u_first;
    if period < epsilon(u_last) {
        return (u_first, u_last);
    }
    let mut u1 = u1;
    let mut u2 = u2;
    u1 -= ((u1 - u_first) / period).floor() * period;
    if u_last - u1 < preci {
        u1 -= period;
    }
    u2 -= ((u2 - u1) / period).floor() * period;
    if u2 - u1 < preci {
        u2 += period;
    }
    (u1, u2)
}

#[inline]
fn lf2(a1: f64, x1: XYZ, a2: f64, x2: XYZ) -> XYZ {
    let mut r = XYZ::default();
    r.set_linear_form_a2(a1, x1, a2, x2);
    r
}
#[inline]
fn lf2p(a1: f64, x1: XYZ, a2: f64, x2: XYZ, x3: XYZ) -> XYZ {
    let mut r = XYZ::default();
    r.set_linear_form_a2_xyz3(a1, x1, a2, x2, x3);
    r
}
#[inline]
fn lf1p(a1: f64, x1: XYZ, x2: XYZ) -> XYZ {
    let mut r = XYZ::default();
    r.set_linear_form_a1_xyz2(a1, x1, x2);
    r
}

// ---------------------------------------------------------------------------------------------------- 3D values

/// ElCLib::LineValue
#[inline]
pub fn line_value(u: f64, pos: &Ax1) -> Pnt {
    let z = pos.direction().xyz();
    let p = pos.location().xyz();
    Pnt::new(u * z.x + p.x, u * z.y + p.y, u * z.z + p.z)
}

#[inline]
fn conic_point(a1: f64, a2: f64, pos: &Ax2) -> Pnt {
    let x = pos.x_direction().xyz();
    let y = pos.y_direction().xyz();
    let p = pos.location().xyz();
    Pnt::new(
        a1 * x.x + a2 * y.x + p.x,
        a1 * x.y + a2 * y.y + p.y,
        a1 * x.z + a2 * y.z + p.z,
    )
}

/// ElCLib::CircleValue
#[inline]
pub fn circle_value(u: f64, pos: &Ax2, radius: f64) -> Pnt {
    let (sn, cs) = sin_cos(u);
    conic_point(radius * cs, radius * sn, pos)
}

/// ElCLib::EllipseValue
#[inline]
pub fn ellipse_value(u: f64, pos: &Ax2, major_radius: f64, minor_radius: f64) -> Pnt {
    let (sn, cs) = sin_cos(u);
    conic_point(major_radius * cs, minor_radius * sn, pos)
}

/// ElCLib::HyperbolaValue
#[inline]
pub fn hyperbola_value(u: f64, pos: &Ax2, major_radius: f64, minor_radius: f64) -> Pnt {
    conic_point(major_radius * u.cosh(), minor_radius * u.sinh(), pos)
}

/// ElCLib::ParabolaValue (a null focal gives the line along X).
pub fn parabola_value(u: f64, pos: &Ax2, focal: f64) -> Pnt {
    let x = pos.x_direction().xyz();
    let p = pos.location().xyz();
    if focal.abs() <= RESOLUTION {
        return Pnt::new(u * x.x + p.x, u * x.y + p.y, u * x.z + p.z);
    }
    let y = pos.y_direction().xyz();
    let a1 = u * u / (4.0 * focal);
    Pnt::new(
        a1 * x.x + u * y.x + p.x,
        a1 * x.y + u * y.y + p.y,
        a1 * x.z + u * y.z + p.z,
    )
}

// ---------------------------------------------------------------------------------------------------- 3D D1

/// ElCLib::LineD1 -> (P, V1)
#[inline]
pub fn line_d1(u: f64, pos: &Ax1) -> (Pnt, Vec3) {
    let c = pos.direction().xyz();
    (Pnt(lf1p(u, c, pos.location().xyz())), Vec3(c))
}

/// ElCLib::CircleD1 -> (P, V1)
#[inline]
pub fn circle_d1(u: f64, pos: &Ax2, radius: f64) -> (Pnt, Vec3) {
    let (sn, cs) = sin_cos(u);
    let xc = radius * cs;
    let yc = radius * sn;
    let c1 = pos.x_direction().xyz();
    let c2 = pos.y_direction().xyz();
    (
        Pnt(lf2p(xc, c1, yc, c2, pos.location().xyz())),
        Vec3(lf2(-yc, c1, xc, c2)),
    )
}

/// ElCLib::EllipseD1 -> (P, V1)
#[inline]
pub fn ellipse_d1(u: f64, pos: &Ax2, major_radius: f64, minor_radius: f64) -> (Pnt, Vec3) {
    let (yc, xc) = sin_cos(u);
    let c1 = pos.x_direction().xyz();
    let c2 = pos.y_direction().xyz();
    (
        Pnt(lf2p(
            xc * major_radius,
            c1,
            yc * minor_radius,
            c2,
            pos.location().xyz(),
        )),
        Vec3(lf2(-yc * major_radius, c1, xc * minor_radius, c2)),
    )
}

/// ElCLib::HyperbolaD1 -> (P, V1)
#[inline]
pub fn hyperbola_d1(u: f64, pos: &Ax2, major_radius: f64, minor_radius: f64) -> (Pnt, Vec3) {
    let xc = u.cosh();
    let yc = u.sinh();
    let c1 = pos.x_direction().xyz();
    let c2 = pos.y_direction().xyz();
    (
        Pnt(lf2p(
            xc * major_radius,
            c1,
            yc * minor_radius,
            c2,
            pos.location().xyz(),
        )),
        Vec3(lf2(yc * major_radius, c1, xc * minor_radius, c2)),
    )
}

/// ElCLib::ParabolaD1 -> (P, V1)
pub fn parabola_d1(u: f64, pos: &Ax2, focal: f64) -> (Pnt, Vec3) {
    let mut c1 = pos.x_direction().xyz();
    if focal.abs() <= RESOLUTION {
        let v1 = Vec3(c1);
        c1.multiply(u);
        c1 += pos.location().xyz();
        (Pnt(c1), v1)
    } else {
        let c2 = pos.y_direction().xyz();
        let v1 = Vec3(lf1p(u / (2.0 * focal), c1, c2));
        let p = Pnt(lf2p(
            (u * u) / (4.0 * focal),
            c1,
            u,
            c2,
            pos.location().xyz(),
        ));
        (p, v1)
    }
}

// ---------------------------------------------------------------------------------------------------- 3D D2

/// ElCLib::CircleD2 -> (P, V1, V2)
#[inline]
pub fn circle_d2(u: f64, pos: &Ax2, radius: f64) -> (Pnt, Vec3, Vec3) {
    let (sn, cs) = sin_cos(u);
    let xc = radius * cs;
    let yc = radius * sn;
    let c1 = pos.x_direction().xyz();
    let c2 = pos.y_direction().xyz();
    (
        Pnt(lf2p(xc, c1, yc, c2, pos.location().xyz())),
        Vec3(lf2(-yc, c1, xc, c2)),
        Vec3(lf2(-xc, c1, -yc, c2)),
    )
}

/// ElCLib::EllipseD2 -> (P, V1, V2)
#[inline]
pub fn ellipse_d2(u: f64, pos: &Ax2, major_radius: f64, minor_radius: f64) -> (Pnt, Vec3, Vec3) {
    let (yc, xc) = sin_cos(u);
    let c1 = pos.x_direction().xyz();
    let c2 = pos.y_direction().xyz();
    (
        Pnt(lf2p(
            xc * major_radius,
            c1,
            yc * minor_radius,
            c2,
            pos.location().xyz(),
        )),
        Vec3(lf2(-yc * major_radius, c1, xc * minor_radius, c2)),
        Vec3(lf2(-xc * major_radius, c1, -yc * minor_radius, c2)),
    )
}

/// ElCLib::HyperbolaD2 -> (P, V1, V2)
#[inline]
pub fn hyperbola_d2(u: f64, pos: &Ax2, major_radius: f64, minor_radius: f64) -> (Pnt, Vec3, Vec3) {
    let xc = u.cosh();
    let yc = u.sinh();
    let c1 = pos.x_direction().xyz();
    let c2 = pos.y_direction().xyz();
    let mut c0 = lf2(xc * major_radius, c1, yc * minor_radius, c2);
    let v2 = Vec3(c0);
    c0 += pos.location().xyz();
    (
        Pnt(c0),
        Vec3(lf2(yc * major_radius, c1, xc * minor_radius, c2)),
        v2,
    )
}

/// ElCLib::ParabolaD2 -> (P, V1, V2)
pub fn parabola_d2(u: f64, pos: &Ax2, focal: f64) -> (Pnt, Vec3, Vec3) {
    let mut c1 = pos.x_direction().xyz();
    if focal.abs() <= RESOLUTION {
        let v1 = Vec3(c1);
        c1.multiply(u);
        c1 += pos.location().xyz();
        (Pnt(c1), v1, Vec3::new(0.0, 0.0, 0.0))
    } else {
        let c2 = pos.y_direction().xyz();
        let p = Pnt(lf2p(
            (u * u) / (4.0 * focal),
            c1,
            u,
            c2,
            pos.location().xyz(),
        ));
        let v1 = Vec3(lf1p(u / (2.0 * focal), c1, c2));
        c1.multiply(1.0 / (2.0 * focal));
        (p, v1, Vec3(c1))
    }
}

// ---------------------------------------------------------------------------------------------------- 3D D3

/// ElCLib::CircleD3 -> (P, V1, V2, V3)
#[inline]
pub fn circle_d3(u: f64, pos: &Ax2, radius: f64) -> (Pnt, Vec3, Vec3, Vec3) {
    let (sn, cs) = sin_cos(u);
    let xc = radius * cs;
    let yc = radius * sn;
    let c1 = pos.x_direction().xyz();
    let c2 = pos.y_direction().xyz();
    (
        Pnt(lf2p(xc, c1, yc, c2, pos.location().xyz())),
        Vec3(lf2(-yc, c1, xc, c2)),
        Vec3(lf2(-xc, c1, -yc, c2)),
        Vec3(lf2(yc, c1, -xc, c2)),
    )
}

/// ElCLib::EllipseD3 -> (P, V1, V2, V3)
#[inline]
pub fn ellipse_d3(
    u: f64,
    pos: &Ax2,
    major_radius: f64,
    minor_radius: f64,
) -> (Pnt, Vec3, Vec3, Vec3) {
    let (yc, xc) = sin_cos(u);
    let c1 = pos.x_direction().xyz();
    let c2 = pos.y_direction().xyz();
    (
        Pnt(lf2p(
            xc * major_radius,
            c1,
            yc * minor_radius,
            c2,
            pos.location().xyz(),
        )),
        Vec3(lf2(-yc * major_radius, c1, xc * minor_radius, c2)),
        Vec3(lf2(-xc * major_radius, c1, -yc * minor_radius, c2)),
        Vec3(lf2(yc * major_radius, c1, -xc * minor_radius, c2)),
    )
}

/// ElCLib::HyperbolaD3 -> (P, V1, V2, V3)
#[inline]
pub fn hyperbola_d3(
    u: f64,
    pos: &Ax2,
    major_radius: f64,
    minor_radius: f64,
) -> (Pnt, Vec3, Vec3, Vec3) {
    let (p, v1, v2) = hyperbola_d2(u, pos, major_radius, minor_radius);
    (p, v1, v2, v1)
}

// ---------------------------------------------------------------------------------------------------- 3D DN

/// ElCLib::LineDN
#[inline]
pub fn line_dn(_u: f64, pos: &Ax1, n: i32) -> Vec3 {
    if n == 1 {
        return Vec3::from_dir(pos.direction());
    }
    Vec3::new(0., 0., 0.)
}

/// The (Xc, Yc) multipliers of CircleDN / EllipseDN (N <= 0 gives zeros, as in OCCT).
#[inline]
fn trig_dn(u: f64, n: i32, rx: f64, ry: f64) -> (f64, f64) {
    if n == 1 {
        (rx * -sin_alone(u), ry * cos_alone(u))
    } else if (n + 2) % 4 == 0 {
        (rx * -cos_alone(u), ry * -sin_alone(u))
    } else if (n + 1) % 4 == 0 {
        (rx * sin_alone(u), ry * -cos_alone(u))
    } else if n % 4 == 0 {
        (rx * cos_alone(u), ry * sin_alone(u))
    } else if (n - 1) % 4 == 0 {
        // The one branch GCC compiled with sincos.
        let (sn, cs) = sin_cos(u);
        (rx * -sn, ry * cs)
    } else {
        (0., 0.)
    }
}

#[inline]
fn hyp_dn(u: f64, n: i32, rx: f64, ry: f64) -> (f64, f64) {
    // OCCT's IsOdd is `n % 2 == 1`: a negative odd N is neither odd nor even and gives the zero vector.
    if n % 2 == 1 {
        (rx * u.sinh(), ry * u.cosh())
    } else if n % 2 == 0 {
        (rx * u.cosh(), ry * u.sinh())
    } else {
        (0., 0.)
    }
}

/// ElCLib::CircleDN
#[inline]
pub fn circle_dn(u: f64, pos: &Ax2, radius: f64, n: i32) -> Vec3 {
    let (xc, yc) = trig_dn(u, n, radius, radius);
    Vec3(lf2(
        xc,
        pos.x_direction().xyz(),
        yc,
        pos.y_direction().xyz(),
    ))
}

/// ElCLib::EllipseDN
#[inline]
pub fn ellipse_dn(u: f64, pos: &Ax2, major_radius: f64, minor_radius: f64, n: i32) -> Vec3 {
    let (xc, yc) = trig_dn(u, n, major_radius, minor_radius);
    Vec3(lf2(
        xc,
        pos.x_direction().xyz(),
        yc,
        pos.y_direction().xyz(),
    ))
}

/// ElCLib::HyperbolaDN
#[inline]
pub fn hyperbola_dn(u: f64, pos: &Ax2, major_radius: f64, minor_radius: f64, n: i32) -> Vec3 {
    let (xc, yc) = hyp_dn(u, n, major_radius, minor_radius);
    Vec3(lf2(
        xc,
        pos.x_direction().xyz(),
        yc,
        pos.y_direction().xyz(),
    ))
}

/// ElCLib::ParabolaDN
pub fn parabola_dn(u: f64, pos: &Ax2, focal: f64, n: i32) -> Vec3 {
    if n > 2 || n <= 0 {
        return Vec3::new(0., 0., 0.);
    }
    let mut c1 = pos.x_direction().xyz();
    if n == 1 {
        if focal.abs() <= RESOLUTION {
            return Vec3(c1);
        }
        return Vec3(lf1p(u / (2.0 * focal), c1, pos.y_direction().xyz()));
    }
    if focal.abs() <= RESOLUTION {
        return Vec3::new(0.0, 0.0, 0.0);
    }
    c1.multiply(1.0 / (2.0 * focal));
    Vec3(c1)
}

// ---------------------------------------------------------------------------------------------------- 3D parameters

/// ElCLib::LineParameter
#[inline]
pub fn line_parameter(pos: &Ax1, p: &Pnt) -> f64 {
    (p.xyz() - pos.location().xyz()).dot(pos.direction().xyz())
}

/// ElCLib::CircleParameter, in [0, 2PI].
pub fn circle_parameter(pos: &Ax2, p: &Pnt) -> f64 {
    let v = Vec3::from_points(pos.location(), p);
    if v.square_magnitude() < RESOLUTION {
        return 0.0;
    }
    let dir = pos.direction().xyz();
    let vproj = dir.cross_crossed(v.xyz(), dir);
    if vproj.square_modulus() < RESOLUTION {
        return 0.0;
    }
    let vp = Dir::new_nc(vproj.x, vproj.y, vproj.z);
    let mut teta = pos.x_direction().angle_with_ref(&vp, pos.direction());
    normalize_angle(&mut teta);
    teta
}

/// ElCLib::EllipseParameter, in [0, 2PI].
pub fn ellipse_parameter(pos: &Ax2, major_radius: f64, minor_radius: f64, p: &Pnt) -> f64 {
    let op = p.xyz() - pos.location().xyz();
    let xaxis = pos.x_direction().xyz();
    let mut yaxis = pos.y_direction().xyz();
    let ny = op.dot(yaxis);
    let nx = op.dot(xaxis);
    if nx.abs() <= RESOLUTION && ny.abs() <= RESOLUTION {
        return 0.0;
    }
    yaxis.multiply(ny * (major_radius / minor_radius));
    let mut om = xaxis.multiplied(nx);
    om += yaxis;
    // gp_Vec::AngleWithRef converts its three vectors to gp_Dir (no null check in the release build).
    let d = pos.direction().xyz();
    let mut teta = Dir::new_nc(xaxis.x, xaxis.y, xaxis.z)
        .angle_with_ref(&Dir::new_nc(om.x, om.y, om.z), &Dir::new_nc(d.x, d.y, d.z));
    normalize_angle(&mut teta);
    teta
}

/// ElCLib::HyperbolaParameter (the major radius is unused, as in OCCT).
#[inline]
pub fn hyperbola_parameter(pos: &Ax2, _major_radius: f64, minor_radius: f64, p: &Pnt) -> f64 {
    let sht =
        Vec3::from_points(pos.location(), p).dot(&Vec3::from_dir(pos.y_direction())) / minor_radius;
    asinh(sht)
}

/// ElCLib::ParabolaParameter
#[inline]
pub fn parabola_parameter(pos: &Ax2, p: &Pnt) -> f64 {
    Vec3::from_points(pos.location(), p).dot(&Vec3::from_dir(pos.y_direction()))
}

// ---------------------------------------------------------------------------------------------------- curve-type overloads
// ElCLib.lxx: thin wrappers passing the curve's position and radii.

use crate::{Circ, Elips, Hypr, Lin, Parab};

/// ElCLib::Value(U, gp_Lin)
#[inline]
pub fn value_lin(u: f64, l: &Lin) -> Pnt {
    line_value(u, l.position())
}
/// ElCLib::Value(U, gp_Circ)
#[inline]
pub fn value_circ(u: f64, c: &Circ) -> Pnt {
    circle_value(u, c.position(), c.radius())
}
/// ElCLib::Value(U, gp_Elips)
#[inline]
pub fn value_elips(u: f64, e: &Elips) -> Pnt {
    ellipse_value(u, e.position(), e.major_radius(), e.minor_radius())
}
/// ElCLib::Value(U, gp_Hypr)
#[inline]
pub fn value_hypr(u: f64, h: &Hypr) -> Pnt {
    hyperbola_value(u, h.position(), h.major_radius(), h.minor_radius())
}
/// ElCLib::Value(U, gp_Parab)
#[inline]
pub fn value_parab(u: f64, p: &Parab) -> Pnt {
    parabola_value(u, p.position(), p.focal())
}
/// ElCLib::D1(U, gp_Lin)
#[inline]
pub fn d1_lin(u: f64, l: &Lin) -> (Pnt, Vec3) {
    line_d1(u, l.position())
}
/// ElCLib::D1(U, gp_Circ)
#[inline]
pub fn d1_circ(u: f64, c: &Circ) -> (Pnt, Vec3) {
    circle_d1(u, c.position(), c.radius())
}
/// ElCLib::D1(U, gp_Elips)
#[inline]
pub fn d1_elips(u: f64, e: &Elips) -> (Pnt, Vec3) {
    ellipse_d1(u, e.position(), e.major_radius(), e.minor_radius())
}
/// ElCLib::D1(U, gp_Hypr)
#[inline]
pub fn d1_hypr(u: f64, h: &Hypr) -> (Pnt, Vec3) {
    hyperbola_d1(u, h.position(), h.major_radius(), h.minor_radius())
}
/// ElCLib::D1(U, gp_Parab)
#[inline]
pub fn d1_parab(u: f64, p: &Parab) -> (Pnt, Vec3) {
    parabola_d1(u, p.position(), p.focal())
}
/// ElCLib::D2(U, gp_Circ)
#[inline]
pub fn d2_circ(u: f64, c: &Circ) -> (Pnt, Vec3, Vec3) {
    circle_d2(u, c.position(), c.radius())
}
/// ElCLib::D2(U, gp_Elips)
#[inline]
pub fn d2_elips(u: f64, e: &Elips) -> (Pnt, Vec3, Vec3) {
    ellipse_d2(u, e.position(), e.major_radius(), e.minor_radius())
}
/// ElCLib::D2(U, gp_Hypr)
#[inline]
pub fn d2_hypr(u: f64, h: &Hypr) -> (Pnt, Vec3, Vec3) {
    hyperbola_d2(u, h.position(), h.major_radius(), h.minor_radius())
}
/// ElCLib::D2(U, gp_Parab)
#[inline]
pub fn d2_parab(u: f64, p: &Parab) -> (Pnt, Vec3, Vec3) {
    parabola_d2(u, p.position(), p.focal())
}
/// ElCLib::D3(U, gp_Circ)
#[inline]
pub fn d3_circ(u: f64, c: &Circ) -> (Pnt, Vec3, Vec3, Vec3) {
    circle_d3(u, c.position(), c.radius())
}
/// ElCLib::D3(U, gp_Elips)
#[inline]
pub fn d3_elips(u: f64, e: &Elips) -> (Pnt, Vec3, Vec3, Vec3) {
    ellipse_d3(u, e.position(), e.major_radius(), e.minor_radius())
}
/// ElCLib::D3(U, gp_Hypr)
#[inline]
pub fn d3_hypr(u: f64, h: &Hypr) -> (Pnt, Vec3, Vec3, Vec3) {
    hyperbola_d3(u, h.position(), h.major_radius(), h.minor_radius())
}
/// ElCLib::DN(U, gp_Lin, N)
#[inline]
pub fn dn_lin(u: f64, l: &Lin, n: i32) -> Vec3 {
    line_dn(u, l.position(), n)
}
/// ElCLib::DN(U, gp_Circ, N)
#[inline]
pub fn dn_circ(u: f64, c: &Circ, n: i32) -> Vec3 {
    circle_dn(u, c.position(), c.radius(), n)
}
/// ElCLib::DN(U, gp_Elips, N)
#[inline]
pub fn dn_elips(u: f64, e: &Elips, n: i32) -> Vec3 {
    ellipse_dn(u, e.position(), e.major_radius(), e.minor_radius(), n)
}
/// ElCLib::DN(U, gp_Hypr, N)
#[inline]
pub fn dn_hypr(u: f64, h: &Hypr, n: i32) -> Vec3 {
    hyperbola_dn(u, h.position(), h.major_radius(), h.minor_radius(), n)
}
/// ElCLib::DN(U, gp_Parab, N)
#[inline]
pub fn dn_parab(u: f64, p: &Parab, n: i32) -> Vec3 {
    parabola_dn(u, p.position(), p.focal(), n)
}
/// ElCLib::Parameter(gp_Lin, P)
#[inline]
pub fn parameter_lin(l: &Lin, p: &Pnt) -> f64 {
    line_parameter(l.position(), p)
}
/// ElCLib::Parameter(gp_Circ, P)
#[inline]
pub fn parameter_circ(c: &Circ, p: &Pnt) -> f64 {
    circle_parameter(c.position(), p)
}
/// ElCLib::Parameter(gp_Elips, P)
#[inline]
pub fn parameter_elips(e: &Elips, p: &Pnt) -> f64 {
    ellipse_parameter(e.position(), e.major_radius(), e.minor_radius(), p)
}
/// ElCLib::Parameter(gp_Hypr, P)
#[inline]
pub fn parameter_hypr(h: &Hypr, p: &Pnt) -> f64 {
    hyperbola_parameter(h.position(), h.major_radius(), h.minor_radius(), p)
}
/// ElCLib::Parameter(gp_Parab, P)
#[inline]
pub fn parameter_parab(prb: &Parab, p: &Pnt) -> f64 {
    parabola_parameter(prb.position(), p)
}

// ---------------------------------------------------------------------------------------------------- 2D
// The gp_Ax2d / gp_Ax22d overloads, suffixed `_2d`. Their operation order differs from the 3D ones in places
// (D2 builds V2 first and reverses it, D3 reverses V1), as in ElCLib.cxx.

use crate::{Ax22d, Ax2d, Circ2d, Dir2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt2d, Vec2d, XY};

#[inline]
fn lf2_2d(a1: f64, x1: XY, a2: f64, x2: XY) -> XY {
    let mut r = XY::default();
    r.set_linear_form_a2(a1, x1, a2, x2);
    r
}
#[inline]
fn lf2p_2d(a1: f64, x1: XY, a2: f64, x2: XY, x3: XY) -> XY {
    let mut r = XY::default();
    r.set_linear_form_a2_xy3(a1, x1, a2, x2, x3);
    r
}
#[inline]
fn lf1p_2d(a1: f64, x1: XY, x2: XY) -> XY {
    let mut r = XY::default();
    r.set_linear_form_a1_xy2(a1, x1, x2);
    r
}
#[inline]
fn frame_2d(pos: &Ax22d) -> (XY, XY, XY) {
    (
        pos.x_direction().xy(),
        pos.y_direction().xy(),
        pos.location().xy(),
    )
}
#[inline]
fn conic_point_2d(a1: f64, a2: f64, pos: &Ax22d) -> Pnt2d {
    let (x, y, p) = frame_2d(pos);
    Pnt2d::new(a1 * x.x + a2 * y.x + p.x, a1 * x.y + a2 * y.y + p.y)
}

/// ElCLib::LineValue(U, gp_Ax2d)
#[inline]
pub fn line_value_2d(u: f64, pos: &Ax2d) -> Pnt2d {
    let z = pos.direction().xy();
    let p = pos.location().xy();
    Pnt2d::new(u * z.x + p.x, u * z.y + p.y)
}
/// ElCLib::CircleValue(U, gp_Ax22d, R)
#[inline]
pub fn circle_value_2d(u: f64, pos: &Ax22d, radius: f64) -> Pnt2d {
    let (sn, cs) = sin_cos(u);
    conic_point_2d(radius * cs, radius * sn, pos)
}
/// ElCLib::EllipseValue(U, gp_Ax22d, Maj, Min)
#[inline]
pub fn ellipse_value_2d(u: f64, pos: &Ax22d, major_radius: f64, minor_radius: f64) -> Pnt2d {
    let (sn, cs) = sin_cos(u);
    conic_point_2d(major_radius * cs, minor_radius * sn, pos)
}
/// ElCLib::HyperbolaValue(U, gp_Ax22d, Maj, Min)
#[inline]
pub fn hyperbola_value_2d(u: f64, pos: &Ax22d, major_radius: f64, minor_radius: f64) -> Pnt2d {
    conic_point_2d(major_radius * u.cosh(), minor_radius * u.sinh(), pos)
}
/// ElCLib::ParabolaValue(U, gp_Ax22d, Focal)
pub fn parabola_value_2d(u: f64, pos: &Ax22d, focal: f64) -> Pnt2d {
    let (x, y, p) = frame_2d(pos);
    if focal.abs() <= RESOLUTION {
        return Pnt2d::new(u * x.x + p.x, u * x.y + p.y);
    }
    let a1 = u * u / (4.0 * focal);
    Pnt2d::new(a1 * x.x + u * y.x + p.x, a1 * x.y + u * y.y + p.y)
}

/// ElCLib::LineD1(U, gp_Ax2d) -> (P, V1)
#[inline]
pub fn line_d1_2d(u: f64, pos: &Ax2d) -> (Pnt2d, Vec2d) {
    let c = pos.direction().xy();
    (Pnt2d(lf1p_2d(u, c, pos.location().xy())), Vec2d(c))
}
/// ElCLib::CircleD1(U, gp_Ax22d, R) -> (P, V1)
#[inline]
pub fn circle_d1_2d(u: f64, pos: &Ax22d, radius: f64) -> (Pnt2d, Vec2d) {
    let (sn, cs) = sin_cos(u);
    let (xc, yc) = (radius * cs, radius * sn);
    let (x, y, p) = frame_2d(pos);
    (
        Pnt2d(lf2p_2d(xc, x, yc, y, p)),
        Vec2d(lf2_2d(-yc, x, xc, y)),
    )
}
/// ElCLib::EllipseD1(U, gp_Ax22d, Maj, Min) -> (P, V1)
#[inline]
pub fn ellipse_d1_2d(u: f64, pos: &Ax22d, major_radius: f64, minor_radius: f64) -> (Pnt2d, Vec2d) {
    let (yc, xc) = sin_cos(u);
    let (x, y, p) = frame_2d(pos);
    (
        Pnt2d(lf2p_2d(xc * major_radius, x, yc * minor_radius, y, p)),
        Vec2d(lf2_2d(-yc * major_radius, x, xc * minor_radius, y)),
    )
}
/// ElCLib::HyperbolaD1(U, gp_Ax22d, Maj, Min) -> (P, V1)
#[inline]
pub fn hyperbola_d1_2d(
    u: f64,
    pos: &Ax22d,
    major_radius: f64,
    minor_radius: f64,
) -> (Pnt2d, Vec2d) {
    let (xc, yc) = (u.cosh(), u.sinh());
    let (x, y, p) = frame_2d(pos);
    (
        Pnt2d(lf2p_2d(xc * major_radius, x, yc * minor_radius, y, p)),
        Vec2d(lf2_2d(yc * major_radius, x, xc * minor_radius, y)),
    )
}
/// ElCLib::ParabolaD1(U, gp_Ax22d, Focal) -> (P, V1)
pub fn parabola_d1_2d(u: f64, pos: &Ax22d, focal: f64) -> (Pnt2d, Vec2d) {
    let (x, y, p) = frame_2d(pos);
    if focal.abs() <= RESOLUTION {
        (Pnt2d(lf1p_2d(u, x, p)), Vec2d(x))
    } else {
        let v1 = lf1p_2d(u / (2.0 * focal), x, y);
        (
            Pnt2d(lf2p_2d((u * u) / (4.0 * focal), x, u, y, p)),
            Vec2d(v1),
        )
    }
}

/// ElCLib::CircleD2(U, gp_Ax22d, R) -> (P, V1, V2)
#[inline]
pub fn circle_d2_2d(u: f64, pos: &Ax22d, radius: f64) -> (Pnt2d, Vec2d, Vec2d) {
    let (x, y, p) = frame_2d(pos);
    let (sn, cs) = sin_cos(u);
    let (xc, yc) = (radius * cs, radius * sn);
    let mut vxy = lf2_2d(xc, x, yc, y);
    let v2 = Vec2d(vxy.reversed());
    vxy += p;
    (Pnt2d(vxy), Vec2d(lf2_2d(-yc, x, xc, y)), v2)
}
/// ElCLib::EllipseD2(U, gp_Ax22d, Maj, Min) -> (P, V1, V2)
#[inline]
pub fn ellipse_d2_2d(
    u: f64,
    pos: &Ax22d,
    major_radius: f64,
    minor_radius: f64,
) -> (Pnt2d, Vec2d, Vec2d) {
    let (x, y, p) = frame_2d(pos);
    let (yc, xc) = sin_cos(u);
    let mut vxy = lf2_2d(xc * major_radius, x, yc * minor_radius, y);
    let v2 = Vec2d(vxy.reversed());
    vxy += p;
    (
        Pnt2d(vxy),
        Vec2d(lf2_2d(-yc * major_radius, x, xc * minor_radius, y)),
        v2,
    )
}
/// ElCLib::HyperbolaD2(U, gp_Ax22d, Maj, Min) -> (P, V1, V2)
#[inline]
pub fn hyperbola_d2_2d(
    u: f64,
    pos: &Ax22d,
    major_radius: f64,
    minor_radius: f64,
) -> (Pnt2d, Vec2d, Vec2d) {
    let (x, y, p) = frame_2d(pos);
    let (xc, yc) = (u.cosh(), u.sinh());
    let mut vxy = lf2_2d(xc * major_radius, x, yc * minor_radius, y);
    let v2 = Vec2d(vxy);
    vxy += p;
    (
        Pnt2d(vxy),
        Vec2d(lf2_2d(yc * major_radius, x, xc * minor_radius, y)),
        v2,
    )
}
/// ElCLib::ParabolaD2(U, gp_Ax22d, Focal) -> (P, V1, V2)
pub fn parabola_d2_2d(u: f64, pos: &Ax22d, focal: f64) -> (Pnt2d, Vec2d, Vec2d) {
    let (x, y, p) = frame_2d(pos);
    if focal.abs() <= RESOLUTION {
        (Pnt2d(lf1p_2d(u, x, p)), Vec2d(x), Vec2d::new(0.0, 0.0))
    } else {
        let v2 = x.multiplied(1.0 / (2.0 * focal));
        let v1 = lf1p_2d(u, v2, y);
        let mut vxy = lf2_2d(u * u / (4.0 * focal), x, u, y);
        vxy += p;
        (Pnt2d(vxy), Vec2d(v1), Vec2d(v2))
    }
}

/// ElCLib::CircleD3(U, gp_Ax22d, R) -> (P, V1, V2, V3)
#[inline]
pub fn circle_d3_2d(u: f64, pos: &Ax22d, radius: f64) -> (Pnt2d, Vec2d, Vec2d, Vec2d) {
    let (p, v1, v2) = circle_d2_2d(u, pos, radius);
    (p, v1, v2, Vec2d(v1.0.reversed()))
}
/// ElCLib::EllipseD3(U, gp_Ax22d, Maj, Min) -> (P, V1, V2, V3)
#[inline]
pub fn ellipse_d3_2d(
    u: f64,
    pos: &Ax22d,
    major_radius: f64,
    minor_radius: f64,
) -> (Pnt2d, Vec2d, Vec2d, Vec2d) {
    let (p, v1, v2) = ellipse_d2_2d(u, pos, major_radius, minor_radius);
    (p, v1, v2, Vec2d(v1.0.reversed()))
}
/// ElCLib::HyperbolaD3(U, gp_Ax22d, Maj, Min) -> (P, V1, V2, V3): V3 = V1, as in OCCT.
#[inline]
pub fn hyperbola_d3_2d(
    u: f64,
    pos: &Ax22d,
    major_radius: f64,
    minor_radius: f64,
) -> (Pnt2d, Vec2d, Vec2d, Vec2d) {
    let (p, v1, v2) = hyperbola_d2_2d(u, pos, major_radius, minor_radius);
    (p, v1, v2, v1)
}

/// ElCLib::LineDN(U, gp_Ax2d, N)
#[inline]
pub fn line_dn_2d(_u: f64, pos: &Ax2d, n: i32) -> Vec2d {
    if n == 1 {
        return Vec2d::from_dir(pos.direction());
    }
    Vec2d::new(0.0, 0.0)
}
/// ElCLib::CircleDN(U, gp_Ax22d, R, N)
#[inline]
pub fn circle_dn_2d(u: f64, pos: &Ax22d, radius: f64, n: i32) -> Vec2d {
    let (xc, yc) = trig_dn(u, n, radius, radius);
    Vec2d(lf2_2d(
        xc,
        pos.x_direction().xy(),
        yc,
        pos.y_direction().xy(),
    ))
}
/// ElCLib::EllipseDN(U, gp_Ax22d, Maj, Min, N)
#[inline]
pub fn ellipse_dn_2d(u: f64, pos: &Ax22d, major_radius: f64, minor_radius: f64, n: i32) -> Vec2d {
    let (xc, yc) = trig_dn(u, n, major_radius, minor_radius);
    Vec2d(lf2_2d(
        xc,
        pos.x_direction().xy(),
        yc,
        pos.y_direction().xy(),
    ))
}
/// ElCLib::HyperbolaDN(U, gp_Ax22d, Maj, Min, N)
#[inline]
pub fn hyperbola_dn_2d(u: f64, pos: &Ax22d, major_radius: f64, minor_radius: f64, n: i32) -> Vec2d {
    let (xc, yc) = hyp_dn(u, n, major_radius, minor_radius);
    Vec2d(lf2_2d(
        xc,
        pos.x_direction().xy(),
        yc,
        pos.y_direction().xy(),
    ))
}
/// ElCLib::ParabolaDN(U, gp_Ax22d, Focal, N)
pub fn parabola_dn_2d(u: f64, pos: &Ax22d, focal: f64, n: i32) -> Vec2d {
    if n > 2 || n <= 0 {
        return Vec2d::new(0.0, 0.0);
    }
    let mut x = pos.x_direction().xy();
    if n == 1 {
        if focal.abs() <= RESOLUTION {
            return Vec2d(x);
        }
        return Vec2d(lf1p_2d(u / (2.0 * focal), x, pos.y_direction().xy()));
    }
    if focal.abs() <= RESOLUTION {
        return Vec2d::new(0.0, 0.0);
    }
    x.multiply(1.0 / (2.0 * focal));
    Vec2d(x)
}

/// ElCLib::LineParameter(gp_Ax2d, P)
#[inline]
pub fn line_parameter_2d(l: &Ax2d, p: &Pnt2d) -> f64 {
    let mut c = p.xy();
    c.subtract(l.location().xy());
    c.dot(l.direction().xy())
}
/// ElCLib::CircleParameter(gp_Ax22d, P), in [0, 2PI].
pub fn circle_parameter_2d(pos: &Ax22d, p: &Pnt2d) -> f64 {
    // gp_Vec2d -> gp_Dir2d conversion: normalises, no null check in the library build.
    let v = Vec2d::from_points(pos.location(), p);
    let mut teta = pos.x_direction().angle(&Dir2d::new_nc(v.x(), v.y()));
    teta = if pos.x_direction().crossed(pos.y_direction()) >= 0.0 {
        teta
    } else {
        -teta
    };
    normalize_angle(&mut teta);
    teta
}
/// ElCLib::EllipseParameter(gp_Ax22d, Maj, Min, P), in [0, 2PI]. Err when P is the centre (gp_Vec2d::Angle throws
/// on a null vector even in the release build).
pub fn ellipse_parameter_2d(
    pos: &Ax22d,
    major_radius: f64,
    minor_radius: f64,
    p: &Pnt2d,
) -> crate::Result<f64> {
    let mut op = p.xy();
    op.subtract(pos.location().xy());
    let xaxis = pos.x_direction().xy();
    let mut yaxis = pos.y_direction().xy();
    let mut om = xaxis.multiplied(op.dot(xaxis));
    yaxis.multiply(op.dot(yaxis) * (major_radius / minor_radius));
    om += yaxis;
    let mut teta = Vec2d(xaxis).angle(&Vec2d(om))?;
    teta = if pos.x_direction().crossed(pos.y_direction()) >= 0.0 {
        teta
    } else {
        -teta
    };
    normalize_angle(&mut teta);
    Ok(teta)
}
/// ElCLib::HyperbolaParameter(gp_Ax22d, Maj, Min, P) (the major radius is unused, as in OCCT).
#[inline]
pub fn hyperbola_parameter_2d(
    pos: &Ax22d,
    _major_radius: f64,
    minor_radius: f64,
    p: &Pnt2d,
) -> f64 {
    let v = Vec2d(pos.y_direction().xy());
    asinh(Vec2d::from_points(pos.location(), p).dot(&v) / minor_radius)
}
/// ElCLib::ParabolaParameter(gp_Ax22d, P)
#[inline]
pub fn parabola_parameter_2d(pos: &Ax22d, p: &Pnt2d) -> f64 {
    let directrix = Vec2d(pos.y_direction().xy());
    Vec2d::from_points(pos.location(), p).dot(&directrix)
}

// ---------------------------------------------------------------------------------------------------- To3d

/// ElCLib::To3d(gp_Ax2, gp_Pnt2d): the point of the plane of Pos.
#[inline]
pub fn to3d_pnt(pos: &Ax2, p: &Pnt2d) -> Pnt {
    Pnt(lf2p(
        p.x(),
        pos.x_direction().xyz(),
        p.y(),
        pos.y_direction().xyz(),
        pos.location().xyz(),
    ))
}
/// ElCLib::To3d(gp_Ax2, gp_Vec2d)
#[inline]
pub fn to3d_vec(pos: &Ax2, v: &Vec2d) -> Vec3 {
    let mut vx = pos.x_direction().xyz();
    let mut vy = pos.y_direction().xyz();
    vx.multiply(v.x());
    vy.multiply(v.y());
    vx += vy;
    Vec3(vx)
}
/// ElCLib::To3d(gp_Ax2, gp_Dir2d) (gp_Dir of the sum, normalised without a null check).
#[inline]
pub fn to3d_dir(pos: &Ax2, v: &Dir2d) -> Dir {
    let mut vx = pos.x_direction().xyz();
    let mut vy = pos.y_direction().xyz();
    vx.multiply(v.x());
    vy.multiply(v.y());
    vx += vy;
    Dir::new_nc(vx.x, vx.y, vx.z)
}
/// ElCLib::To3d(gp_Ax2, gp_Ax2d)
pub fn to3d_ax1(pos: &Ax2, a: &Ax2d) -> Ax1 {
    let p = to3d_pnt(pos, a.location());
    // gp_Dir -> gp_Vec -> gp_Dir: the second conversion normalises again.
    let v = to3d_dir(pos, a.direction()).xyz();
    Ax1::new(p, Dir::new_nc(v.x, v.y, v.z))
}
/// ElCLib::To3d(gp_Ax2, gp_Ax22d)
pub fn to3d_ax2(pos: &Ax2, a: &Ax22d) -> Ax2 {
    let p = to3d_pnt(pos, a.location());
    let vx = Vec3(to3d_dir(pos, a.x_direction()).xyz());
    let vy = Vec3(to3d_dir(pos, a.y_direction()).xyz());
    let n = vx.crossed(&vy);
    Ax2::new_nc(
        p,
        Dir::new_nc(n.0.x, n.0.y, n.0.z),
        Dir::new_nc(vx.0.x, vx.0.y, vx.0.z),
    )
}
/// ElCLib::To3d(gp_Ax2, gp_Lin2d)
#[inline]
pub fn to3d_lin(pos: &Ax2, l: &Lin2d) -> Lin {
    Lin::new(to3d_ax1(pos, l.position()))
}
/// ElCLib::To3d(gp_Ax2, gp_Circ2d)
#[inline]
pub fn to3d_circ(pos: &Ax2, c: &Circ2d) -> Circ {
    Circ {
        pos: to3d_ax2(pos, c.axis()),
        radius: c.radius(),
    }
}
/// ElCLib::To3d(gp_Ax2, gp_Elips2d)
#[inline]
pub fn to3d_elips(pos: &Ax2, e: &Elips2d) -> Elips {
    Elips {
        pos: to3d_ax2(pos, e.axis()),
        major_radius: e.major_radius(),
        minor_radius: e.minor_radius(),
    }
}
/// ElCLib::To3d(gp_Ax2, gp_Hypr2d)
#[inline]
pub fn to3d_hypr(pos: &Ax2, h: &Hypr2d) -> Hypr {
    Hypr {
        pos: to3d_ax2(pos, h.axis()),
        major_radius: h.major_radius(),
        minor_radius: h.minor_radius(),
    }
}
/// ElCLib::To3d(gp_Ax2, gp_Parab2d)
#[inline]
pub fn to3d_parab(pos: &Ax2, prb: &Parab2d) -> Parab {
    Parab {
        pos: to3d_ax2(pos, prb.axis()),
        focal_length: prb.focal(),
    }
}

// ---------------------------------------------------------------------------------------------------- 2D curve-type overloads

/// ElCLib::Value(U, gp_Lin2d)
#[inline]
pub fn value_lin2d(u: f64, l: &Lin2d) -> Pnt2d {
    line_value_2d(u, l.position())
}
/// ElCLib::Value(U, gp_Circ2d)
#[inline]
pub fn value_circ2d(u: f64, c: &Circ2d) -> Pnt2d {
    circle_value_2d(u, c.axis(), c.radius())
}
/// ElCLib::Value(U, gp_Elips2d)
#[inline]
pub fn value_elips2d(u: f64, e: &Elips2d) -> Pnt2d {
    ellipse_value_2d(u, e.axis(), e.major_radius(), e.minor_radius())
}
/// ElCLib::Value(U, gp_Hypr2d)
#[inline]
pub fn value_hypr2d(u: f64, h: &Hypr2d) -> Pnt2d {
    hyperbola_value_2d(u, h.axis(), h.major_radius(), h.minor_radius())
}
/// ElCLib::Value(U, gp_Parab2d)
#[inline]
pub fn value_parab2d(u: f64, p: &Parab2d) -> Pnt2d {
    parabola_value_2d(u, p.axis(), p.focal())
}
/// ElCLib::D1(U, gp_Lin2d)
#[inline]
pub fn d1_lin2d(u: f64, l: &Lin2d) -> (Pnt2d, Vec2d) {
    line_d1_2d(u, l.position())
}
/// ElCLib::D1(U, gp_Circ2d)
#[inline]
pub fn d1_circ2d(u: f64, c: &Circ2d) -> (Pnt2d, Vec2d) {
    circle_d1_2d(u, c.axis(), c.radius())
}
/// ElCLib::D1(U, gp_Elips2d)
#[inline]
pub fn d1_elips2d(u: f64, e: &Elips2d) -> (Pnt2d, Vec2d) {
    ellipse_d1_2d(u, e.axis(), e.major_radius(), e.minor_radius())
}
/// ElCLib::D1(U, gp_Hypr2d)
#[inline]
pub fn d1_hypr2d(u: f64, h: &Hypr2d) -> (Pnt2d, Vec2d) {
    hyperbola_d1_2d(u, h.axis(), h.major_radius(), h.minor_radius())
}
/// ElCLib::D1(U, gp_Parab2d)
#[inline]
pub fn d1_parab2d(u: f64, p: &Parab2d) -> (Pnt2d, Vec2d) {
    parabola_d1_2d(u, p.axis(), p.focal())
}
/// ElCLib::D2(U, gp_Circ2d)
#[inline]
pub fn d2_circ2d(u: f64, c: &Circ2d) -> (Pnt2d, Vec2d, Vec2d) {
    circle_d2_2d(u, c.axis(), c.radius())
}
/// ElCLib::D2(U, gp_Elips2d)
#[inline]
pub fn d2_elips2d(u: f64, e: &Elips2d) -> (Pnt2d, Vec2d, Vec2d) {
    ellipse_d2_2d(u, e.axis(), e.major_radius(), e.minor_radius())
}
/// ElCLib::D2(U, gp_Hypr2d)
#[inline]
pub fn d2_hypr2d(u: f64, h: &Hypr2d) -> (Pnt2d, Vec2d, Vec2d) {
    hyperbola_d2_2d(u, h.axis(), h.major_radius(), h.minor_radius())
}
/// ElCLib::D2(U, gp_Parab2d)
#[inline]
pub fn d2_parab2d(u: f64, p: &Parab2d) -> (Pnt2d, Vec2d, Vec2d) {
    parabola_d2_2d(u, p.axis(), p.focal())
}
/// ElCLib::D3(U, gp_Circ2d)
#[inline]
pub fn d3_circ2d(u: f64, c: &Circ2d) -> (Pnt2d, Vec2d, Vec2d, Vec2d) {
    circle_d3_2d(u, c.axis(), c.radius())
}
/// ElCLib::D3(U, gp_Elips2d)
#[inline]
pub fn d3_elips2d(u: f64, e: &Elips2d) -> (Pnt2d, Vec2d, Vec2d, Vec2d) {
    ellipse_d3_2d(u, e.axis(), e.major_radius(), e.minor_radius())
}
/// ElCLib::D3(U, gp_Hypr2d)
#[inline]
pub fn d3_hypr2d(u: f64, h: &Hypr2d) -> (Pnt2d, Vec2d, Vec2d, Vec2d) {
    hyperbola_d3_2d(u, h.axis(), h.major_radius(), h.minor_radius())
}
/// ElCLib::DN(U, gp_Lin2d, N)
#[inline]
pub fn dn_lin2d(u: f64, l: &Lin2d, n: i32) -> Vec2d {
    line_dn_2d(u, l.position(), n)
}
/// ElCLib::DN(U, gp_Circ2d, N)
#[inline]
pub fn dn_circ2d(u: f64, c: &Circ2d, n: i32) -> Vec2d {
    circle_dn_2d(u, c.axis(), c.radius(), n)
}
/// ElCLib::DN(U, gp_Elips2d, N)
#[inline]
pub fn dn_elips2d(u: f64, e: &Elips2d, n: i32) -> Vec2d {
    ellipse_dn_2d(u, e.axis(), e.major_radius(), e.minor_radius(), n)
}
/// ElCLib::DN(U, gp_Hypr2d, N)
#[inline]
pub fn dn_hypr2d(u: f64, h: &Hypr2d, n: i32) -> Vec2d {
    hyperbola_dn_2d(u, h.axis(), h.major_radius(), h.minor_radius(), n)
}
/// ElCLib::DN(U, gp_Parab2d, N)
#[inline]
pub fn dn_parab2d(u: f64, p: &Parab2d, n: i32) -> Vec2d {
    parabola_dn_2d(u, p.axis(), p.focal(), n)
}
/// ElCLib::Parameter(gp_Lin2d, P)
#[inline]
pub fn parameter_lin2d(l: &Lin2d, p: &Pnt2d) -> f64 {
    line_parameter_2d(l.position(), p)
}
/// ElCLib::Parameter(gp_Circ2d, P)
#[inline]
pub fn parameter_circ2d(c: &Circ2d, p: &Pnt2d) -> f64 {
    circle_parameter_2d(c.axis(), p)
}
/// ElCLib::Parameter(gp_Elips2d, P) (Err when P is the centre)
#[inline]
pub fn parameter_elips2d(e: &Elips2d, p: &Pnt2d) -> crate::Result<f64> {
    ellipse_parameter_2d(e.axis(), e.major_radius(), e.minor_radius(), p)
}
/// ElCLib::Parameter(gp_Hypr2d, P)
#[inline]
pub fn parameter_hypr2d(h: &Hypr2d, p: &Pnt2d) -> f64 {
    hyperbola_parameter_2d(h.axis(), h.major_radius(), h.minor_radius(), p)
}
/// ElCLib::Parameter(gp_Parab2d, P)
#[inline]
pub fn parameter_parab2d(prb: &Parab2d, p: &Pnt2d) -> f64 {
    parabola_parameter_2d(prb.axis(), p)
}
