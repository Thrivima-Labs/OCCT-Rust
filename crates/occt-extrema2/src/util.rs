//! OCCT's unchecked gp_Dir construction (what library code built with `No_Exception` computes).

use occt_gp::{Dir, Dir2d, XY, XYZ};

/// gp_Dir(X, Y, Z) / SetCoord without the zero-norm check.
#[inline]
pub(crate) fn dir_nc(x: f64, y: f64, z: f64) -> Dir {
    let sq = x * x + y * y + z * z;
    let r = occt_gp::gp::resolution();
    if sq >= (1.0 - r) && sq <= (1.0 + r) {
        return Dir::from_xyz_unchecked(XYZ::new(x, y, z));
    }
    let d = sq.sqrt();
    Dir::from_xyz_unchecked(XYZ::new(x / d, y / d, z / d))
}

/// gp_Dir2d(X, Y) without the zero-norm check.
#[inline]
pub(crate) fn dir2d_nc(x: f64, y: f64) -> Dir2d {
    let sq = x * x + y * y;
    let r = occt_gp::gp::resolution();
    if sq >= (1.0 - r) && sq <= (1.0 + r) {
        return Dir2d::from_xy_unchecked(XY::new(x, y));
    }
    let d = sq.sqrt();
    Dir2d::from_xy_unchecked(XY::new(x / d, y / d))
}
