// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A round along an edge between two walls that ends under a flat top, where the walls' other
//! edges were rounded before with one smaller radius.
//!
//! The ball of the wider round can't follow the crease between the earlier rounds. It would stop
//! at the top and leave a flat, creased step beside each of them. The earlier rounds go around the
//! wider one instead, as they do when the edges are rounded in the other order: a quarter of a
//! torus, which touches the top, both earlier rounds and the wider round. OCCT leaves the step.

use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_geom::{Circle, Curve, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt, Vec3};
use occt_prim::MakeRevol;
use occt_topo::Shape;

use crate::error::{Error, Result};

/// A narrower turn than this can't be told from the ball.
const NARROWEST: f64 = 1e-5;

/// Whether the earlier rounds, cylinders given by a point, a direction and a radius, all have one
/// radius that is smaller than `r` and touch the walls beside the edge along `up` as well as the
/// top. `walls` are a point on both and their normals; `side` is -1 where the rounds are convex.
pub(crate) fn earlier_radius(
    rounds: &[(Pnt, Vec3, f64, bool)],
    walls: (&Pnt, [&Vec3; 2]),
    (up, top): (&Vec3, &Vec3),
    side: f64,
    r: f64,
) -> Option<f64> {
    let first = rounds.first()?.2;
    let touches = |(p, along, radius, _): &(Pnt, Vec3, f64, bool), n: &Vec3| {
        n.dot(along).abs() < 1e-9 && (Vec3::from_points(walls.0, p).dot(n) - side * radius).abs() < 1e-6
    };
    let fits = r - first > NARROWEST
        && up.crossed(top).magnitude() < 1e-9
        && rounds.iter().all(|c| (c.2 - first).abs() < 1e-7 && c.1.dot(up).abs() < 1e-9)
        && walls.1.iter().all(|n| rounds.iter().any(|c| touches(c, n)));
    fits.then_some(first)
}

/// The solid of revolution that the finished corner follows: a rod of radius `r` along `up` from
/// `below` under `ball`, the centre of the ball that touches the top, its end at the top rounded
/// with `small`. `seam` is a direction across the rod.
pub(crate) fn pin(ball: &Pnt, up: &Vec3, seam: &Vec3, below: f64, r: f64, small: f64) -> Result<Shape> {
    let (up, out) = (up.normalized()?, seam.normalized()?);
    let at = |x: f64, z: f64| ball.translated(&out.scaled(x)).translated(&up.scaled(z));
    let wide = r - small;
    let corners = [at(0., -below), at(r, -below), at(r, wide), at(wide, r), at(0., r)];
    let line = |a: usize, b: usize| Ok::<_, Error>(MakeEdge::from_points(&corners[a], &corners[b])?.edge()?.clone());
    // From straight out to straight up.
    let axes = Ax2::new(at(wide, wide), Dir::from_vec(out.crossed(&up))?, Dir::from_vec(out)?)?;
    let arc = Arc::new(Curve::Circle(Circle::new(axes, small)?));
    let arc = MakeEdge::curve_params(&arc, 0., std::f64::consts::FRAC_PI_2)?.edge()?.clone();
    let mut wire = MakeWire::new();
    for e in [line(0, 1)?, line(1, 2)?, arc, line(3, 4)?, line(4, 0)?] {
        wire.add_edge(&e)?;
    }
    let plane = Plane::new(Ax3::new(*ball, *axes.direction(), Dir::from_vec(out)?)?);
    let face = MakeFace::surface_wire(&Arc::new(Surface::Plane(plane)), wire.wire()?, true)?.face_result()?.clone();
    let turned = MakeRevol::full(face.as_shape(), &Ax1::new(*ball, Dir::from_vec(up)?), true)
        .map_err(|e| Error::Message(e.to_string()))?;
    Ok(turned.shape().clone())
}
