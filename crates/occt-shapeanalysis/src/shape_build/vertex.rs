//! Port of `ShapeBuild_Vertex.{hxx,cxx}`.

use std::ops::Sub;
use occt_gp::{Pnt, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Vertex};

/// `ShapeBuild_Vertex`: combines two vertices into a single vertex whose position and tolerance
/// cover both input tolerance spheres.
#[derive(Clone, Copy, Debug, Default)]
pub struct ShapeBuildVertex;

impl ShapeBuildVertex {
    pub fn new() -> Self {
        Self
    }

    pub fn combine_vertex(&self, v1: &Vertex, v2: &Vertex, tol_factor: f64) -> Vertex {
        self.combine_vertex_pnt(bt::pnt(v1), bt::pnt(v2), bt::tolerance_vertex(v1), bt::tolerance_vertex(v2), tol_factor)
    }

    pub fn combine_vertex_pnt(&self, pnt1: Pnt, pnt2: Pnt, tol1: f64, tol2: f64, tol_factor: f64) -> Vertex {
        let v = Vec3::from_xyz(pnt2.xyz().sub(pnt1.xyz()));
        let dist = v.magnitude();

        let (pos, tol) = if dist + tol2 <= tol1 {
            (pnt1, tol1)
        } else if dist + tol1 <= tol2 {
            (pnt2, tol2)
        } else {
            let tol = 0.5 * (dist + tol1 + tol2);
            let s = if dist > 0.0 { (tol2 - tol1) / dist } else { 0.0 };
            let xyz = pnt1.xyz().multiplied(1.0 - s).added(pnt2.xyz().multiplied(1.0 + s)).multiplied(0.5);
            (Pnt::from_xyz(xyz), tol)
        };

        Builder.make_vertex(&pos, tol_factor * tol)
    }
}
