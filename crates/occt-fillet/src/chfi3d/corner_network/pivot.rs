// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Edges at whose rounded corner the ball turns on the spot.
//!
//! Where two walls go over into each other in a cylinder of the ball's own radius, the ball that
//! comes along the edge under the first wall fits the corner exactly: it touches the cylinder along
//! a whole arc and goes on under the second wall without moving. The round along the corner's edge
//! is then a piece of the ball itself, a triangle of great circles between the point where the ball
//! rests on the floor and the arc. OCCT refuses such a radius.

use std::sync::Arc;

use occt_geom::geom2d::{Curve2d, HCurve2d};
use occt_geom::{Circle, Curve, GeomCurve, HCurve, HSurface, SphericalSurface, Surface};
use occt_gp::{Ax2, Ax3};
use occt_topo::{Face, Vertex};

use super::body::Body;
use super::canal::Path;
use super::fit::*;
use super::{crossing, curve_on, Build, Passage, Pieces, Round, RoundEnd, MAX_EDGE_TOL, TOL};
use crate::error::{Error, Result};

/// An edge at which the ball turns on the spot.
#[derive(Clone, Copy, Debug)]
pub(super) struct Pivot {
    pub edge: usize,
    /// The face the rounds beside it share with it.
    pub floor: usize,
    /// The corner's cylinder.
    pub corner: usize,
    /// At the edge's start and end: the edge of the round there, and the smooth one between that
    /// round's wall and the corner.
    pub beside: [(usize, usize); 2],
}

/// What such an edge becomes on the faces beside it.
pub(super) struct Turned {
    pub pivot: Pivot,
    /// Along the corner's cylinder, the way of the old edge.
    pub arc: occt_topo::Edge,
    pub face: Face,
}

fn lost() -> Error {
    Error::NotDone("the rounds beside a corner of the ball's radius do not meet in one ball")
}

impl Pivot {
    /// `e` as such an edge, when a ball of radius `r` rolls along all of `edges`.
    pub(super) fn of(body: &Body, e: usize, edges: &[(usize, f64)], r: f64) -> Option<Pivot> {
        let be = &body.edges[e];
        let [(f, _), (g, _)] = be.faces[..] else {
            return None;
        };
        let fits = |f: usize| -> bool {
            let s = &body.supports[f];
            let Surface::Cylinder(c) = s.surf.as_ref() else {
                return false;
            };
            if (c.radius() - r).abs() > TOL {
                return false;
            }
            let axis = c.position().axis();
            let (o, z) = (from_pnt(axis.location()), from_dir(axis.direction()));
            let mid = be.curve.d0(0.5 * (be.range[0] + be.range[1]));
            let ball = mid.ok().and_then(|p| {
                let (u, v) = s.project(from_pnt(&p))?;
                Some(s.offset(u, v, r)?.c)
            });
            // The ball is at the axis, not at the far side of the wall.
            ball.is_some_and(|c| norm(cross(sub(c, o), z)) < 10.0 * TOL)
        };
        let (floor, corner) = match (fits(f), fits(g)) {
            (true, false) => (g, f),
            (false, true) => (f, g),
            _ => return None,
        };
        let mut beside = [(0, 0); 2];
        for (end, b) in beside.iter_mut().enumerate() {
            let v = be.vertex[end].as_shape().tshape_addr();
            let here: Vec<usize> = body.edges_at(v).iter().copied().filter(|&o| o != e).collect();
            let &[p, q] = &here[..] else { return None };
            let rolled = |o: usize| edges.iter().any(|&(w, s)| w == o && (s - r).abs() < 1e-12 * r);
            let (next, side) = match (rolled(p), rolled(q)) {
                (true, false) => (p, q),
                (false, true) => (q, p),
                _ => return None,
            };
            let (next_, side_) = (&body.edges[next], &body.edges[side]);
            let wall = next_.faces.iter().map(|x| x.0).find(|&w| w != floor)?;
            let smooth = body.turn(side).is_some_and(|t| t.abs() < 1e-3);
            if !next_.has_face(floor) || !side_.has_face(corner) || !side_.has_face(wall) || !smooth {
                return None;
            }
            *b = (next, side);
        }
        Some(Pivot { edge: e, floor, corner, beside })
    }

    /// Ends the rounds beside it where their balls reach the corner. `at` are their numbers and ends.
    pub(super) fn reach(
        &self,
        body: &Body,
        rounds: &[Round],
        paths: &mut [Path],
        at: [(usize, usize); 2],
    ) -> Result<Passage> {
        let mut a = [0.0; 2];
        for (i, &(k, end)) in at.iter().enumerate() {
            let side = &body.edges[self.beside[i].1];
            let v = body.edges[self.edge].vertex[i].as_shape().tshape_addr();
            let wall = rounds[k].faces.iter().position(|&f| f != self.floor).ok_or_else(lost)?;
            let from = side.range[side.end_at(v).ok_or_else(lost)?];
            let path = &mut paths[k];
            a[i] = crossing(path, wall, side, from, path.at_vertex[end])?.0;
            path.reach(a[i])?;
            path.at_vertex[end] = a[i];
        }
        Ok(Passage {
            from: (at[0].0, at[0].1, a[0]),
            to: (at[1].0, at[1].1, a[1]),
            over: Vec::new(),
        })
    }
}

impl Build<'_> {
    /// The ball's own face at the corner, between the ends of the rounds beside it.
    pub(super) fn turn_on_the_spot(&mut self, pivot: &Pivot, met: &Passage) -> Result<()> {
        let body = self.body;
        let r = self.rounds[met.from.0].r;
        let at = [met.from, met.to];
        let balls = [self.paths[at[0].0].at(at[0].2)?, self.paths[at[1].0].at(at[1].2)?];
        let c = balls[0].c;
        let walls = at.map(|(k, _, _)| usize::from(self.rounds[k].faces[0] == pivot.floor));
        let foot = balls[0].p[1 - walls[0]];
        if dist(balls[1].c, c).max(dist(balls[1].p[1 - walls[1]], foot)) > MAX_EDGE_TOL {
            return Err(lost());
        }
        let tips = [balls[0].p[walls[0]], balls[1].p[walls[1]]];
        let foot_at = self.vertex(foot);
        let tips_at = tips.map(|p| self.vertex(p));

        // The arc on the corner's cylinder goes the way of its old edge.
        let corner = &body.supports[pivot.corner];
        let spoke = |p: V3| mul(sub(p, c), 1.0 / r);
        let old = &body.edges[pivot.edge];
        let mid = from_pnt(&old.curve.d0(0.5 * (old.range[0] + old.range[1]))?);
        let Surface::Cylinder(cylinder) = corner.surf.as_ref() else {
            return Err(lost());
        };
        let axis = from_dir(cylinder.position().axis().direction());
        let flat = |p: V3| unit(sub(sub(p, c), mul(axis, dot(sub(p, c), axis)))).ok_or_else(lost);
        let (x, m) = (spoke(tips[0]), flat(mid)?);
        // From the one wall over the old edge to the other.
        let z = unit(cross(x, m)).ok_or_else(lost)?;
        let end = spoke(tips[1]);
        let whole = dot(cross(x, end), z).atan2(dot(x, end)).rem_euclid(std::f64::consts::TAU);
        let circle: HCurve = Arc::new(Curve::Circle(Circle::new(Ax2::new(pnt(c), dir(z)?, dir(x)?)?, r)?));
        let m = from_pnt(&circle.d0(0.5 * whole)?);
        let m = spoke(m);
        let near = {
            let p = self.old_uv(pivot.edge, pivot.corner, 0.5 * (old.range[0] + old.range[1]))?;
            let (u, v) = corner.project(add(c, mul(m, r))).ok_or_else(lost)?;
            let (du, _) = super::branch(&corner.surf, (u, v), p);
            u + du
        };
        let on_corner = curve_on(corner, &circle, (0.0, whole), |t| {
            let p = from_pnt(&circle.d0(t)?);
            let (u, v) = corner.project(p).ok_or_else(lost)?;
            let turns = ((near - u) / std::f64::consts::TAU).round();
            Ok((u + turns * std::f64::consts::TAU, v))
        })?;

        // The ball's frame: its poles off to the sides of the middle, its seam behind.
        let thin = || Error::NotImplemented("a corner's faces nearly fold up around its ball");
        let down = spoke(foot);
        let middle = unit(add(down, m)).ok_or_else(thin)?;
        let pole = unit(sub(m, down)).ok_or_else(thin)?;
        let pos = Ax3::new(pnt(c), dir(pole)?, dir(mul(middle, -1.0))?)?;
        let (fx, fy) = (from_dir(pos.x_direction()), from_dir(pos.y_direction()));
        let ball: HSurface = Arc::new(Surface::Sphere(SphericalSurface::new(pos, r)?));
        let uv = |p: V3| {
            let d = spoke(p);
            (
                dot(d, fy).atan2(dot(d, fx)).rem_euclid(std::f64::consts::TAU),
                dot(d, pole).clamp(-1.0, 1.0).asin(),
            )
        };
        let on_ball = |curve: &HCurve, (p0, p1): (f64, f64)| -> Result<HCurve2d> {
            let (f, _) = fit(
                (p0.min(p1), p0.max(p1)),
                (8, 1024),
                (1e-10, 1e-8),
                |t| {
                    let q = uv(from_pnt(&curve.d0(t)?));
                    Ok(vec![q.0, q.1])
                },
                |a, b| r * (a[0] - b[0]).abs().max((a[1] - b[1]).abs()),
            )?;
            Ok(Arc::new(Curve2d::BSpline(f.curve2(|p| (p[0], p[1]))?)))
        };
        let on = [(&ball, on_ball(&circle, (0.0, whole))?), (&corner.surf, on_corner)];
        let arc = self.edge(circle.clone(), (0.0, whole), (&tips_at[0], &tips_at[1]), &on)?;

        // From the foot up the first round's end, over the arc and down the second one's.
        let mut chain: Pieces = Vec::with_capacity(3);
        for (i, &(k, end, a)) in at.iter().enumerate() {
            let vs = if walls[i] == 1 { [&foot_at, &tips_at[i]] } else { [&tips_at[i], &foot_at] };
            let (curve, p0, p1) = self.surfs[k].section(a)?;
            let pc = on_ball(&curve, (p0, p1))?;
            let (e, fwd) = self.section(k, a, vs, &[(&ball, pc)])?;
            self.ends[k][end] = RoundEnd {
                a: [a; 2],
                v: vs.map(|v| Some(v.clone())),
                cut: vec![(e.clone(), fwd)],
                ..Default::default()
            };
            let up = fwd == (walls[i] == 1);
            chain.push((e, up == (i == 0)));
            if i == 0 {
                chain.push((arc.clone(), true));
            }
            let side = pivot.beside[i].1;
            let v: &Vertex = &body.edges[pivot.edge].vertex[i];
            let end = body.edges[side].end_at(v.as_shape().tshape_addr()).ok_or_else(lost)?;
            self.trim(side, end, &tips_at[i])?;
        }
        // The ball is outside the part: its face looks to the centre.
        let face = self.face_on(&ball, chain, !pos.direct())?;
        self.turned.push(Turned { pivot: *pivot, arc, face });
        Ok(())
    }
}
