// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Rounds that swallow a face. Where the edges to round go once round a narrow face and the smooth
//! edges at its other side are nearer than the ball's contacts would be, the ball never rests on
//! that face: it rolls on the faces beyond it, all the way round, and the face is no more. A lid's
//! lower edge does this when the lid hardly overhangs a post with a round under it.
//!
//! The faces beyond change at other places than those at the edges' own side, so the ball is
//! followed from the one pair of faces to the next until it is back where it started.

use occt_geom::GeomCurve;

use super::body::{Body, Spot};
use super::canal::{Path, Station};
use super::fit::*;
use super::{crossing, uneven, Over, Passage, Round};
use crate::error::{Error, Result};

/// A ring of rounds, one for each pair of faces the ball rolls on.
pub(super) struct Ring {
    pub rounds: Vec<Round>,
    pub paths: Vec<Path>,
    pub passages: Vec<Passage>,
    /// The swallowed face and its edges.
    pub gone: (usize, Vec<usize>),
}

/// The face at one side of all of `edges`, which follow each other in line round it, when its other
/// edges are all smooth.
fn narrow_face(body: &Body, edges: &[usize], spots: &[Spot]) -> Option<usize> {
    if !spots.iter().all(|s| matches!(s, Spot::Joint { .. })) {
        return None;
    }
    let shared = |f: &usize| edges.iter().all(|&e| body.edges[e].has_face(*f));
    let f = body.edges[edges[0]]
        .faces
        .iter()
        .map(|x| x.0)
        .find(shared)?;
    let mut others = inner(body, edges, f).peekable();
    others.peek()?;
    let smooth =
        |o: usize| body.edges[o].faces.len() == 2 && body.turn(o).is_some_and(|t| t.abs() < 1e-3);
    others.all(smooth).then_some(f)
}

/// The edges of `f` that are not among `edges`.
fn inner<'a>(body: &'a Body, edges: &'a [usize], f: usize) -> impl Iterator<Item = usize> + 'a {
    let all = 0..body.edges.len();
    all.filter(move |o| body.edges[*o].has_face(f) && !edges.contains(o))
}

/// The face beyond `f` over the edge nearest to `p`, that edge, and how far `p` is past it.
fn beyond(body: &Body, edges: &[usize], f: usize, p: V3) -> Option<(usize, usize, f64)> {
    let n = {
        let s = &body.supports[f];
        let (u, v) = s.project(p)?;
        s.normal(u, v)?
    };
    let near = |o: usize| -> Option<(f64, usize, f64)> {
        let o_ = &body.edges[o];
        let t = o_.beside(p).ok()?;
        let d = o_.curve.d1(t).ok()?;
        let to = sub(p, from_pnt(&d.p));
        let on = o_.faces.iter().find(|x| x.0 == f)?.1;
        let sign = if on == occt_topo::Orientation::Forward {
            -1.0
        } else {
            1.0
        };
        // The face lies to the left of its edge, seen from outside.
        let out = unit(cross(n, mul(from_vec(&d.d1), sign)))?;
        Some((norm(to), o, dot(to, out)))
    };
    let (_, o, past) = inner(body, edges, f)
        .filter_map(near)
        .min_by(|a, b| a.0.total_cmp(&b.0))?;
    let g = body.edges[o].faces.iter().map(|x| x.0).find(|&g| g != f)?;
    Some((g, o, past))
}

/// The face the rounds along `edges` swallow, if they do: half way along every edge the ball's
/// contact is past the face's other side.
pub(super) fn swallowed(body: &Body, edges: &[usize], spots: &[Spot], r: f64) -> Option<usize> {
    let f = narrow_face(body, edges, spots)?;
    let past = |&e: &usize| -> Option<bool> {
        let be = &body.edges[e];
        let g = be.faces.iter().map(|x| x.0).find(|&g| g != f)?;
        let sup = [f, g].map(|f| body.supports[f].clone());
        let path =
            Path::along_edge(sup, r, &be.curve, (be.range[0], be.range[1]), [false; 2]).ok()?;
        Some(beyond(body, edges, f, path.at(0.0).ok()?.p[0])?.2 > super::TOL)
    };
    edges.iter().all(|e| past(e) == Some(true)).then_some(f)
}

/// Follow the ball round the swallowed face `f`.
pub(super) fn ring(body: &Body, edges: &[usize], f: usize, r: f64) -> Result<Ring> {
    let other = |e: usize, f: usize| {
        let g = body.edges[e].faces.iter().map(|x| x.0).find(|&g| g != f);
        g.ok_or_else(uneven)
    };
    let addr = |e: usize, end: usize| body.edges[e].vertex[end].as_shape().tshape_addr();
    let sup = |f: [usize; 2]| f.map(|f| body.supports[f].clone());
    let round = |e: usize, o: usize, faces: [usize; 2], ball: &Station| -> Result<Round> {
        let mut q = Round::along(body, e, r);
        q.faces = faces;
        q.beside = [o, e];
        for s in 0..2 {
            q.near[s] = body.edges[q.beside[s]].beside(ball.p[s])?;
        }
        Ok(q)
    };
    // The way there: the ball on the face itself, to see which one is beyond.
    let e0 = edges[0];
    let (be, own) = (&body.edges[e0], other(e0, f)?);
    let range = (be.range[0], be.range[1]);
    let on = Path::along_edge(sup([f, own]), r, &be.curve, range, [false; 2])?.at(0.0)?;
    let (first, o0, _) = beyond(body, edges, f, on.p[0]).ok_or_else(uneven)?;
    let start = Path::along_edge(sup([first, own]), r, &be.curve, range, [false; 2])?;
    let ball = start.at(0.0)?;
    let mut rounds = vec![round(e0, o0, [first, own], &ball)?];
    let mut paths = vec![start];
    let mut passages: Vec<Passage> = Vec::new();
    // Where the ball is, along which edge and towards which of its ends, and next to which of the
    // face's other edges.
    let (mut e, mut ahead, mut o) = (e0, 1, o0);
    // The edge between the faces at one side that the contact there came over last.
    let mut came: Option<usize> = None;
    loop {
        let i = rounds.len() - 1;
        if i > 4 * body.edges.len() {
            return Err(uneven());
        }
        let faces = rounds[i].faces;
        let from = if i == 0 { 0.0 } else { paths[i].range().0 };
        let ball = paths[i].at(from)?;
        // At the edge's own side: the next edge in line, and the one between the faces there.
        let v = addr(e, ahead);
        let next = edges
            .iter()
            .copied()
            .find(|&n| n != e && body.edges[n].end_at(v).is_some());
        let next = next.ok_or_else(uneven)?;
        let side = body
            .between(v, faces[1], other(next, f)?)
            .ok_or_else(uneven)?;
        // At the other: the face's next edge there.
        let inner_next = |o: usize| -> Option<(usize, usize, usize)> {
            let mut found = None;
            for end in 0..2 {
                let w = addr(o, end);
                let n =
                    inner(body, edges, f).find(|&n| n != o && body.edges[n].end_at(w).is_some());
                let n = n?;
                let over = body.between(w, faces[0], other(n, f).ok()?)?;
                let p = from_pnt(&occt_topo::brep::tool::pnt(&body.edges[o].vertex[end]));
                let way = dot(sub(p, ball.p[0]), ball.t);
                let better = match came {
                    Some(c) => over != c,
                    None => way > 0.0,
                };
                if better && found.is_none() {
                    found = Some((n, over, w));
                }
            }
            found
        };
        let far = inner_next(o).ok_or_else(uneven)?;
        // Which contact comes to its edge first. The ball may not get far past it: go there in steps.
        let mut hit = |s: usize, over: usize, v: usize| -> Option<f64> {
            let o = &body.edges[over];
            let path = &mut paths[i];
            let ahead = |path: &Path, a: f64| -> Option<(f64, f64)> {
                let ball = path.at(a).ok()?;
                let t = o.beside(ball.p[s]).ok()?;
                let to = sub(from_pnt(&o.curve.d0(t).ok()?), ball.p[s]);
                Some((dot(to, ball.t), t))
            };
            let end = from_pnt(&o.curve.d0(o.range[o.end_at(v)?]).ok()?);
            let far = from + 3.0 * (dist(end, ball.p[s]) + r);
            let (mut a, mut left) = (from, ahead(path, from)?.0);
            while a < far && left > 0.0 {
                let step = (0.5 * left).clamp(1e-3 * r, r);
                path.extend(from, a + step);
                a += step;
                left = ahead(path, a)?.0;
            }
            let t = ahead(path, a)?.1;
            let a = crossing(path, s, o, t, a).ok()?.0;
            (a > from + 10.0 * super::TOL).then_some(a)
        };
        let (a, b) = (hit(1, side, v), hit(0, far.1, far.2));
        let at = match (a, b) {
            (Some(a), Some(b)) => a.min(b),
            (Some(a), None) | (None, Some(a)) => a,
            (None, None) => return Err(uneven()),
        };
        let here = |h: Option<f64>| h.is_some_and(|h| h - at < 10.0 * super::TOL);
        let crossed = [here(b), here(a)];
        paths[i].reach(at)?;
        paths[i].at_vertex[1] = at;
        let ball = paths[i].at(at)?;
        let mut over = Vec::new();
        let mut to = faces;
        if crossed[1] {
            over.push((side, 1, Over::End(v)));
            to[1] = other(next, f)?;
            ahead = 1 - body.edges[next].end_at(v).ok_or_else(uneven)?;
            e = next;
        }
        if crossed[0] {
            over.push((far.1, 0, Over::End(far.2)));
            to[0] = other(far.0, f)?;
            (o, came) = (far.0, Some(far.1));
        }
        let pass = |to: (usize, usize, f64)| Passage {
            from: (i, 1, at),
            to,
            over: over.clone(),
        };
        // Back where it started?
        if to == rounds[0].faces && e == e0 && i > 0 {
            let b = paths[0].passing(ball.c).ok_or_else(uneven)?;
            if b < 0.0 {
                paths[0].reach(b)?;
                paths[0].at_vertex[0] = b;
                passages.push(pass((0, 0, b)));
                break;
            }
        }
        let path = Path::from_ball(sup(to), r, &ball, crossed, 1.0)?;
        rounds.push(round(e, o, to, &ball)?);
        paths.push(path);
        passages.push(pass((i + 1, 0, 0.0)));
    }
    // Every face beyond has to be come by, or part of the face would be left.
    let gone: Vec<usize> = edges.iter().copied().chain(inner(body, edges, f)).collect();
    for o in inner(body, edges, f) {
        let g = other(o, f)?;
        if !rounds.iter().any(|q| q.faces[0] == g && q.beside[0] == o) {
            return Err(Error::NotImplemented(
                "a round swallows part of the face beside its edge",
            ));
        }
    }
    for e in edges {
        if !rounds.iter().any(|q| q.e == Some(*e)) {
            return Err(uneven());
        }
    }
    Ok(Ring {
        rounds,
        paths,
        passages,
        gone: (f, gone),
    })
}
