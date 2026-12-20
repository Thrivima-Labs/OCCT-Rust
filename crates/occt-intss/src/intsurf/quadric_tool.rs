//! Port of IntSurf_QuadricTool.hxx/.lxx/.cxx: the implicit-function tool over an IntSurf_Quadric.

use super::quadric::Quadric;
use crate::Result;
use occt_geom::SurfaceType;
use occt_gp::{Pnt, Vec3};

/// IntSurf_QuadricTool::Value
#[inline]
pub fn value(quad: &Quadric, x: f64, y: f64, z: f64) -> f64 {
    quad.distance(&Pnt::new(x, y, z))
}

/// IntSurf_QuadricTool::Gradient
#[inline]
pub fn gradient(quad: &Quadric, x: f64, y: f64, z: f64) -> Vec3 {
    quad.gradient(&Pnt::new(x, y, z))
}

/// IntSurf_QuadricTool::ValueAndGradient -> (Val, Grad)
#[inline]
pub fn value_and_gradient(quad: &Quadric, x: f64, y: f64, z: f64) -> (f64, Vec3) {
    quad.val_and_grad(&Pnt::new(x, y, z))
}

/// IntSurf_QuadricTool::Tolerance: 2e-6 * radius for a sphere or a cylinder, 1e-6 otherwise. Err when the
/// radius is negative (the gp_Sphere / gp_Cylinder rebuilt from the quadric throws).
pub fn tolerance(quad: &Quadric) -> Result<f64> {
    Ok(match quad.type_quadric() {
        SurfaceType::Sphere => 2.0e-6 * quad.sphere()?.radius(),
        SurfaceType::Cylinder => 2.0e-6 * quad.cylinder()?.radius(),
        _ => 1e-6,
    })
}
