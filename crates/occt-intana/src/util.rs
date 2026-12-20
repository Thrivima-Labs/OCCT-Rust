//! Release-build (`No_Exception`) forms of the gp constructors IntAna uses.
//!
//! OCCT's TKGeomBase is compiled with `-DNo_Exception`, so the `Standard_ConstructionError_Raise_if` checks in gp's
//! inline constructors (gp_Dir of a null vector, gp_Ax2 of parallel directions, ...) are compiled out where IntAna
//! calls them: a null vector divides by zero and gives NaN instead of throwing. occt-gp returns `Err` there (the
//! checked semantics), so these helpers redo the same arithmetic without the check. Each one mirrors the inline
//! code of gp_Dir.hxx / gp_Dir2d.hxx / gp_Ax2.hxx / gp_Ax3.hxx / gp_Lin.hxx of OCCT 8.0.2 operation for operation.

use occt_gp::precision::REAL_SMALL as RESOLUTION;
use occt_gp::{Ax2, Ax3, Dir, Dir2d, Lin, Pnt, Vec3, XY, XYZ};

/// Standard_Real `Epsilon(x)`.
#[inline]
pub(crate) fn epsilon(v: f64) -> f64 {
    occt_math::poly::epsilon(v)
}

/// gp_Dir's normalisation: keep coordinates whose square modulus is within gp::Resolution() of 1, else divide by
/// the modulus (no null check: release build).
#[inline]
pub(crate) fn unit(c: XYZ) -> XYZ {
    let sq = c.x * c.x + c.y * c.y + c.z * c.z;
    if sq >= (1.0 - RESOLUTION) && sq <= (1.0 + RESOLUTION) {
        return c;
    }
    let d = sq.sqrt();
    XYZ::new(c.x / d, c.y / d, c.z / d)
}

/// gp_Dir::Cross / CrossCross renormalisation (`coord.Divide(sqrt(aSqMod))`).
#[inline]
fn renorm(c: XYZ) -> XYZ {
    let sq = c.square_modulus();
    if sq >= (1.0 - RESOLUTION) && sq <= (1.0 + RESOLUTION) {
        return c;
    }
    c.divided(sq.sqrt())
}

/// gp_Dir(X, Y, Z) / gp_Dir(gp_XYZ) / gp_Dir(gp_Vec), release build.
#[inline]
pub(crate) fn dir(c: XYZ) -> Dir {
    Dir::from_xyz_unchecked(unit(c))
}

/// gp_Dir(gp_Vec)
#[inline]
pub(crate) fn dir_v(v: Vec3) -> Dir {
    dir(v.0)
}

/// gp_Dir::Crossed, release build.
#[inline]
pub(crate) fn crossed(a: &Dir, b: &Dir) -> Dir {
    Dir::from_xyz_unchecked(renorm(a.xyz().crossed(b.xyz())))
}

/// gp_Dir::CrossCrossed: a ^ (v1 ^ v2), release build.
#[inline]
pub(crate) fn cross_crossed(a: &Dir, v1: &Dir, v2: &Dir) -> Dir {
    let mut c = a.xyz();
    c.cross_cross(v1.xyz(), v2.xyz());
    Dir::from_xyz_unchecked(renorm(c))
}

/// gp_Ax2(P, N, Vx), release build.
#[inline]
pub(crate) fn ax2(p: Pnt, n: Dir, vx: Dir) -> Ax2 {
    let vxdir = cross_crossed(&n, &vx, &n);
    let vydir = crossed(&n, &vxdir);
    Ax2::from_parts_unchecked(p, n, vxdir, vydir)
}

/// gp_Ax3(P, N, Vx), release build.
#[inline]
pub(crate) fn ax3(p: Pnt, n: Dir, vx: Dir) -> Ax3 {
    let vxdir = cross_crossed(&n, &vx, &n);
    let vydir = crossed(&n, &vxdir);
    Ax3::from_parts_unchecked(p, n, vxdir, vydir)
}

/// gp_Dir2d(X, Y), release build.
#[inline]
pub(crate) fn dir2d(x: f64, y: f64) -> Dir2d {
    let sq = x * x + y * y;
    if sq >= (1.0 - RESOLUTION) && sq <= (1.0 + RESOLUTION) {
        return Dir2d::from_xy_unchecked(XY::new(x, y));
    }
    let d = sq.sqrt();
    Dir2d::from_xy_unchecked(XY::new(x / d, y / d))
}

/// gp_Vec::Angle, release build: `gp_Dir(coord).Angle(gp_Dir(other))`.
#[inline]
pub(crate) fn vec_angle(a: &Vec3, b: &Vec3) -> f64 {
    dir_v(*a).angle(&dir_v(*b))
}

/// gp_Lin::Normal(P), release build.
#[inline]
pub(crate) fn lin_normal(l: &Lin, p: &Pnt) -> Lin {
    let loc = l.location();
    let v = dir(XYZ::new(p.x() - loc.x(), p.y() - loc.y(), p.z() - loc.z()));
    let d = *l.direction();
    let v = cross_crossed(&d, &v, &d);
    Lin::from_pnt_dir(*p, v)
}

/// `sin(x)` as a lone libm call where OCCT's binary calls `sin` (keeps LLVM from merging it with a `cos` of the same
/// argument into `sincos`, which differs from glibc's `sin` by 1 ulp on ~0.13% of arguments).
#[inline]
pub(crate) fn sin_alone(x: f64) -> f64 {
    std::hint::black_box(x).sin()
}

/// glibc `sincos(x)` -> (sin x, cos x), where OCCT's binary calls `sincos`.
#[inline]
pub(crate) fn sin_cos(x: f64) -> (f64, f64) {
    occt_gp::sin_cos(x)
}
