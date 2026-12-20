//! Port of `ShapeBuild.{hxx,cxx}`, `ShapeBuild_Vertex`, `ShapeBuild_Edge`, and `ShapeBuild_ReShape`.

use std::sync::Arc;

use occt_geom::{Plane, Surface};
use occt_gp::Ax3;

pub mod edge;
pub mod reshape;
pub mod vertex;

pub use edge::ShapeBuildEdge;
pub use reshape::ShapeBuildReShape;
pub use vertex::ShapeBuildVertex;

/// `ShapeBuild::PlaneXOY`: returns the standard XY plane (`z = 0`).
pub fn plane_xoy() -> Arc<Surface> {
    Arc::new(Surface::Plane(Plane::new(Ax3::default())))
}
