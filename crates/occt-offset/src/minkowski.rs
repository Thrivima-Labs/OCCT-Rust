//! Exact Minkowski sum of two convex solids bounded by planes, circular cylinders and spheres.
//!
//! OCCT has no Minkowski sum; this is an occt-rs feature, proved against closed forms in
//! `tests/minkowski.rs` (Steiner's formula, zonotope volumes and areas, a convex-hull cross-check).
//!
//! Every boundary feature of such a solid is `core ⊕ (ball of radius r)` restricted to a set of
//! outward normals, its Gauss image:
//! - a planar face: a polygon core, radius 0, one normal;
//! - a cylinder patch with straight rulings, or a sharp line edge: a segment core (the axis or the
//!   edge), radius r or 0, an arc of a great circle;
//! - a sphere patch, or a sharp vertex: a point core (the centre or the vertex), radius r or 0, a
//!   spherical polygon.
//!
//! The faces of `A ⊕ B` in a direction `n` are the sums of the faces of `A` and `B` in that
//! direction, so the boundary of the sum is the overlay of the two Gauss maps on the unit sphere
//! ([`overlay`]). Each overlay cell gives one feature of the sum, `core_a ⊕ core_b` grown by
//! `r_a + r_b`: a region gives a sphere patch (or a sharp vertex), an arc a cylinder patch (or a
//! sharp edge), a vertex a planar polygon. All of it is fixed by one point and one radius per
//! overlay region ([`build`]), so neighbouring faces share their edges exactly.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

mod build;
mod input;
mod overlay;
mod vec3;

use std::fmt;

use occt_topo::Shape;

/// Why [`minkowski_sum`] refused or failed.
#[derive(Debug, Clone, PartialEq)]
pub enum MinkowskiError {
    /// An input is not a convex solid (a concave edge, a face whose plane cuts the solid, a cylinder
    /// or sphere seen from inside).
    NonConvex(String),
    /// A face whose surface is not a plane, a circular cylinder with straight rulings or a sphere
    /// patch bounded by great circles.
    UnsupportedFace(String),
    /// A sharp edge that is not a straight line (its core would be neither a point nor a segment).
    UnsupportedEdge(String),
    /// Round faces meeting at one corner disagree on the core point or the radius.
    InconsistentCores(String),
    /// A case the construction does not cover yet.
    NotImplemented(String),
    /// The input is not one closed shell, or building the result failed.
    Construction(String),
}

impl fmt::Display for MinkowskiError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            MinkowskiError::NonConvex(s) => write!(f, "not convex: {s}"),
            MinkowskiError::UnsupportedFace(s) => write!(f, "unsupported face: {s}"),
            MinkowskiError::UnsupportedEdge(s) => write!(f, "unsupported edge: {s}"),
            MinkowskiError::InconsistentCores(s) => write!(f, "no single core: {s}"),
            MinkowskiError::NotImplemented(s) => write!(f, "not implemented: {s}"),
            MinkowskiError::Construction(s) => write!(f, "construction failed: {s}"),
        }
    }
}

impl std::error::Error for MinkowskiError {}

/// Result of [`minkowski_sum`].
pub type MinkowskiResult<T> = std::result::Result<T, MinkowskiError>;

/// The exact Minkowski sum `a ⊕ b` of two convex solids.
///
/// Every face of either input must be a plane, a circular-cylinder patch bounded by two rulings
/// and two cross-section circles, or a sphere patch bounded by great circles; every sharp edge
/// must be a straight line, and the round faces meeting at one corner must share one core point
/// and radius. The result is one solid of planes, cylinders and spheres with exact line and
/// circle edges, faces shared along edges, and as many faces as the sum truly has (coplanar and
/// cosurface neighbours are one face).
///
/// Refused: non-convex inputs ([`MinkowskiError::NonConvex`]), other surfaces such as cones, tori
/// or B-splines ([`MinkowskiError::UnsupportedFace`]), curved sharp edges
/// ([`MinkowskiError::UnsupportedEdge`]), corners without one core
/// ([`MinkowskiError::InconsistentCores`]). A cylinder closed round its axis (a capsule's) has a
/// whole great circle of normals; it is supported where the other solid's Gauss arcs cross that
/// circle, and [`MinkowskiError::NotImplemented`] where nothing does (a capsule plus a ball, or
/// two parallel capsules), as the result would need a seamed cylinder.
pub fn minkowski_sum(a: &Shape, b: &Shape) -> MinkowskiResult<Shape> {
    let ba = input::analyse(a, "first solid")?;
    let bb = input::analyse(b, "second solid")?;
    let size = ba.size + bb.size;
    let tol = ba.tol.max(bb.tol).max(1e-12 * size);
    // The overlay snaps directions closer than this; its positional effect is `ang * size`.
    let ang = (tol / size).clamp(1e-12, 1e-8);
    if ba.arcs.is_empty() && bb.arcs.is_empty() {
        return build::ball_sum(&ba, &bb);
    }
    let ov = overlay::Overlay::new(&ba, &bb, ang, tol)?;
    build::solid(&ov, tol, size)
}
