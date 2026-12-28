// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Concave rounds of one radius that meet at sharp corners, built together.
//!
//! OCCT builds each round's surface on its own spine and then ends the surfaces against each other
//! at the vertices (`ChFi3d_Builder::PerformOneCorner`, `PerformTwoCornerbyInter`,
//! `PerformThreeCorner`). This does the same for a connected group of concave edges: every round is
//! the canal surface of its ball ([`canal`]), every end is solved for on the surfaces that meet
//! there ([`cuts`]), and the faces around are retrimmed along the contact and crossing curves. No
//! Boolean operation takes part: two rounds that cross over a corner touch their common face, and so
//! each other, along the way, and a cut through surfaces that touch is what Booleans do worst.
//!
//! Edges that follow each other in line are gone along by one ball. Where it passes from one face to
//! the next, over a smooth edge between them, its two contacts seldom cross over at the same place:
//! the round then changes over in between, on the new face at one side and still on the old one at
//! the other (`ChFi3d_Builder::PerformSetOfSurf` splits its `SurfData` there likewise). Convex edges
//! are rounded as the concave ones they are of the part's outside.
//!
//! What is built is checked before it is handed on, and an unsure result is an error: each curve
//! against the surfaces it lies on, the loops of every changed face against crossing one another and
//! swallowing a hole, and the rounds' surfaces against lying anywhere but in the open.

use std::collections::HashMap;
use std::sync::Arc;

use occt_bnd::BndBox;
use occt_bop::bopalgo::Section;
use occt_bopds::PaveFiller;
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::geom2d::{BSplineCurve2d, Circle2d, Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{Curve, GeomCurve, GeomSurface, HCurve, HSurface, SphericalSurface, Surface};
use occt_gp::{Ax22d, Ax3, Dir2d, Pnt2d, Vec3};
use occt_topo::brep::tool as brep_tool;
use occt_topo::brep::Continuity;
use occt_topo::top_abs::State;
use occt_topo::topods::{edge as to_edge, Iterator as TIterator};
use occt_topo::{
    top_exp, Builder as BRepBuilder, Edge, Face, IndexedMapOfShape, Location, Orientation, Shape,
    ShapeEnum, Vertex,
};

mod body;
mod canal;
mod cuts;
mod fit;
mod pivot;
mod swallow;

use self::body::{Body, BodyEdge, Spot};
use self::canal::{natural, Path, RoundSurface, Station, Support};
use self::cuts::{rest_on, two_cut, wall_cut, Arm};
use self::fit::*;
use self::pivot::{Pivot, Turned};
use self::swallow::Ring;
use crate::error::{Error, Result};

const TOL: f64 = 1e-7;
/// The largest distance allowed between a new edge and a surface it lies on.
const MAX_EDGE_TOL: f64 = 1e-6;
/// How far a round is carried on past a corner before it is cut there, in radii.
const CARRY_ON: [f64; 3] = [1.5, 4.0, 12.0];

/// A connected group of edges the network builds.
pub(crate) struct Network {
    /// Which of the edges asked about.
    pub edges: Vec<usize>,
    /// The other steps can build it too, should the network turn it down: the faces at its corners
    /// are all planes, or it has no corners.
    pub optional: bool,
    /// Its edges are convex.
    pub convex: bool,
}

/// What the network made of a solid.
pub(crate) struct Rounded {
    pub solid: Shape,
    /// The round faces of each edge, in the order asked for.
    pub blends: Vec<Vec<Shape>>,
    /// The faces around the balls at vertices.
    pub patches: Vec<(Shape, Shape)>,
    /// Old face and new; an old one comes once for each of the faces it has fallen into.
    pub modified: Vec<(Shape, Shape)>,
    /// The face a ring of rounds has swallowed.
    pub gone: Option<Shape>,
}

#[derive(Clone)]
struct Round {
    /// Index in the body; `None` for the stretch between two edges in line on which the ball has
    /// passed to the next face at one side only.
    e: Option<usize>,
    /// The edge next to it on each face: its own, or for a stretch between two edges that one of
    /// them that is on the face.
    beside: [usize; 2],
    /// Where on that edge, as its parameter.
    near: [f64; 2],
    /// For a stretch between two edges, the side at which the ball is on the next one's face.
    ahead: Option<usize>,
    /// The vertices at its ends.
    at: [usize; 2],
    faces: [usize; 2],
    r: f64,
}

impl Round {
    /// The round along an edge between two faces.
    fn along(body: &Body, e: usize, r: f64) -> Round {
        let be = &body.edges[e];
        Round {
            e: Some(e),
            beside: [e; 2],
            near: [0.5 * (be.range[0] + be.range[1]); 2],
            ahead: None,
            at: be.vertex.each_ref().map(|v| v.as_shape().tshape_addr()),
            faces: [be.faces[0].0, be.faces[1].0],
            r,
        }
    }
}

/// Where the ball goes over from one round (its index, which end, the arc length there) into the
/// next, and the edges it crosses there, each with the side of the first round it is on.
#[derive(Clone)]
struct Passage {
    from: (usize, usize, f64),
    to: (usize, usize, f64),
    over: Vec<(usize, usize, Over)>,
}

/// Where a contact goes over an edge.
#[derive(Clone, Copy)]
enum Over {
    /// Next to the edge's end at this vertex, which is cut off there.
    End(usize),
    /// At this parameter, away from its ends.
    At(f64),
}

/// The connected groups of `wanted` (concave edges, or `convex` ones, each with the constant radius
/// of its round) that have a sharp corner in them and only ends the network builds, and those
/// without corners that do not all go round one flat face. `others` are edges that something else is
/// done to: a group touching one of them is left alone. So are convex corners between planes.
///
/// A group left alone goes on to tool solids that are fused on. Those meet along planes between
/// planar faces; at a corner of curved faces they do not, so such a group is an error.
pub(crate) fn networks(
    solid: &Shape,
    wanted: &[(Shape, f64)],
    others: &[Shape],
    convex: bool,
) -> Result<Vec<Network>> {
    if solid.shape_type() != ShapeEnum::Solid {
        return Ok(Vec::new());
    }
    // As they are built: convex edges are the concave ones of the solid turned inside out.
    let turned = convex.then(|| solid.reversed());
    let Some(body) = Body::read(turned.as_ref().unwrap_or(solid)) else {
        return Ok(Vec::new());
    };
    let idx: Vec<Option<usize>> = wanted.iter().map(|(e, _)| body.index_of(e)).collect();
    let ends = |e: usize| {
        body.edges[e]
            .vertex
            .each_ref()
            .map(|v| v.as_shape().tshape_addr())
    };
    let taken: Vec<usize> = others
        .iter()
        .filter_map(|e| body.index_of(e))
        .flat_map(ends)
        .collect();
    let mut left: Vec<usize> = (0..wanted.len()).filter(|&k| idx[k].is_some()).collect();
    let mut out = Vec::new();
    while let Some(first) = left.pop() {
        let mut group = vec![first];
        let mut verts: Vec<usize> = Vec::new();
        let mut k = 0;
        while k < group.len() {
            for v in ends(idx[group[k]].expect("filtered")) {
                if verts.contains(&v) {
                    continue;
                }
                verts.push(v);
                left.retain(|&j| {
                    let joins = ends(idx[j].expect("filtered")).contains(&v);
                    if joins {
                        group.push(j);
                    }
                    !joins
                });
            }
            k += 1;
        }
        group.sort_unstable();
        let r = wanted[first].1;
        let rounds: Vec<usize> = group.iter().map(|&j| idx[j].expect("filtered")).collect();
        let alike = group.iter().all(|&j| (wanted[j].1 - r).abs() <= 1e-12 * r);
        let plain = rounds
            .iter()
            .all(|&e| body.edges[e].faces.len() == 2 && body.turn(e).is_some_and(|t| t < -1e-3))
            // Rounds of several radii are for the other steps where they meet between planes.
            && (alike || verts.iter().any(|&v| body.curved_corner(v, &rounds)))
            && !verts.iter().any(|v| taken.contains(v));
        let spots: Option<Vec<Spot>> = if plain {
            verts.iter().map(|&v| body.spot(v, &rounds)).collect()
        } else {
            None
        };
        // Rounds along lines and arcs of one flat face are for the steps that build them whole, from
        // planes, cylinders and tori.
        let ruled = rounds.iter().all(|&e| {
            let c = body.edges[e].curve.as_ref();
            matches!(c, Curve::Line(_) | Curve::Circle(_))
        });
        let flat = |f: usize| {
            matches!(body.supports[f].surf.as_ref(), Surface::Plane(_))
                && rounds.iter().all(|&e| body.edges[e].has_face(f))
        };
        match spots {
            Some(spots) if !spots.iter().any(Spot::is_corner) => {
                // Unless they go aside, or swallow it: those steps' tools end where it does.
                let aside = goes_aside(&body, &rounds, r)
                    || swallow::swallowed(&body, &rounds, &spots, r).is_some();
                if aside || !ruled || !body.edges[rounds[0]].faces.iter().any(|f| flat(f.0)) {
                    out.push(Network {
                        edges: group,
                        optional: !aside,
                        convex,
                    });
                }
            }
            Some(spots) => {
                let planar = rounds
                    .iter()
                    .flat_map(|&e| &body.edges[e].faces)
                    .all(|&(f, _)| matches!(body.supports[f].surf.as_ref(), Surface::Plane(_)));
                // Between planes the steps below round convex corners exactly, and those in a niche whose
                // walls stand upright on the face the rounds share.
                let axis = |f: usize| match body.supports[f].surf.as_ref() {
                    Surface::Plane(p) => Some(Vec3::from_dir(p.position().direction())),
                    _ => None,
                };
                let niche = |s: &Spot| match s {
                    Spot::Two { common, crease, .. } => {
                        let floor = axis(*common);
                        body.turn(*crease).is_some_and(|t| t < 0.0)
                            && body.edges[*crease].faces.iter().all(|&(f, _)| {
                                floor.zip(axis(f)).is_some_and(|(n, m)| n.dot(&m).abs() < 1e-9)
                            })
                    }
                    _ => false,
                };
                let inner = spots.iter().any(niche);
                if !(planar && (convex || inner)) {
                    out.push(Network {
                        edges: group,
                        optional: planar || convex,
                        convex,
                    });
                }
            }
            _ if convex => {}
            None if verts.iter().any(|&v| body.curved_corner(v, &rounds)) => {
                return Err(Error::NotImplemented(
                    "rounds meet at a corner of curved faces of a kind that is not built",
                ));
            }
            _ => {}
        }
    }
    Ok(out)
}

/// Round the edges of one network (see [`networks`]). Convex edges are concave ones of the part's
/// outside, which is the same solid turned inside out.
pub(crate) fn round_network(
    solid: &Shape,
    wanted: &[(Shape, f64)],
    convex: bool,
) -> Result<Rounded> {
    if !convex {
        return round_concave(solid, wanted);
    }
    let out = round_concave(&solid.reversed(), wanted)?;
    let back = |v: Vec<(Shape, Shape)>| -> Vec<(Shape, Shape)> {
        v.into_iter().map(|(a, b)| (a, b.reversed())).collect()
    };
    Ok(Rounded {
        solid: out.solid.reversed(),
        blends: out
            .blends
            .iter()
            .map(|b| b.iter().map(Shape::reversed).collect())
            .collect(),
        patches: back(out.patches),
        modified: out
            .modified
            .into_iter()
            .map(|(a, b)| (a.reversed(), b.reversed()))
            .collect(),
        gone: out.gone.map(|f| f.reversed()),
    })
}

fn round_concave(solid: &Shape, wanted: &[(Shape, f64)]) -> Result<Rounded> {
    let gone = || Error::NoSuchObject("edge not found in input solid");
    let mut body = Body::read(solid).ok_or_else(gone)?;
    let reach = 4.0 * wanted.iter().map(|w| w.1).fold(0.0, f64::max);
    for s in &mut body.supports {
        s.carry_on(reach)?;
    }
    let mut rounds = Vec::with_capacity(wanted.len());
    for (e, r) in wanted {
        if !r.is_finite() || *r <= 1e-6 {
            return Err(Error::Domain("fillet radius must be positive"));
        }
        let e = body.index_of(e).ok_or_else(gone)?;
        if body.edges[e].faces.len() != 2 {
            return Err(gone());
        }
        rounds.push(Round::along(&body, e, *r));
    }
    let asked: Vec<usize> = rounds.iter().map(|q| q.beside[0]).collect();
    // Edges at which the ball stays where it is have no path.
    let all: Vec<(usize, f64)> = rounds.iter().map(|q| (q.beside[0], q.r)).collect();
    let pivots: Vec<Pivot> = all.iter().filter_map(|&(e, r)| Pivot::of(&body, e, &all, r)).collect();
    rounds.retain(|q| !pivots.iter().any(|p| p.edge == q.beside[0]));
    let idx: Vec<usize> = rounds.iter().map(|q| q.beside[0]).collect();
    let mut spots: Vec<(Vertex, Spot)> = Vec::new();
    for p in &pivots {
        let ends = &body.edges[p.edge].vertex;
        let round = |i: usize| -> Option<(usize, usize)> {
            let k = idx.iter().position(|&e| e == p.beside[i].0)?;
            Some((k, body.edges[idx[k]].end_at(ends[i].as_shape().tshape_addr())?))
        };
        let (Some(a), Some(b)) = (round(0), round(1)) else {
            return Err(uneven());
        };
        spots.push((ends[0].clone(), Spot::Pivot { rounds: [a, b], pivot: *p }));
    }
    let turns = |v: &Vertex| {
        let mut ends = pivots.iter().flat_map(|p| &body.edges[p.edge].vertex);
        ends.any(|w| w.as_shape().is_same(v.as_shape()))
    };
    for q in &rounds {
        for v in &body.edges[q.beside[0]].vertex {
            if turns(v) {
                continue;
            }
            if !spots
                .iter()
                .any(|(w, _)| w.as_shape().is_same(v.as_shape()))
            {
                let s =
                    body.spot(v.as_shape().tshape_addr(), &idx)
                        .ok_or(Error::NotImplemented(
                            "rounds end at a corner of a kind that is not built",
                        ))?;
                spots.push((v.clone(), s));
            }
        }
    }
    let mut paths = Vec::with_capacity(rounds.len());
    for q in &rounds {
        let be = &body.edges[q.beside[0]];
        let sup = q.faces.map(|f| body.supports[f].clone());
        let k = paths.len();
        let fades = [0, 1].map(|end| {
            let here = |s: &Spot| matches!(s, Spot::Fade { rounds, .. } if rounds.contains(&(k, end)));
            spots.iter().any(|s| here(&s.1))
        });
        paths.push(Path::along_edge(
            sup,
            q.r,
            &be.curve,
            (be.range[0], be.range[1]),
            fades,
        )?);
    }
    let kinds: Vec<Spot> = spots.iter().map(|s| s.1.clone()).collect();
    if let Some(f) = swallow::swallowed(&body, &idx, &kinds, rounds[0].r) {
        if rounds.iter().any(|q| q.r != rounds[0].r) {
            return Err(Error::NotImplemented(
                "rounds of different radii swallow a face",
            ));
        }
        let ring = swallow::ring(&body, &idx, f, rounds[0].r)?;
        return Build::of_ring(solid, &body, &spots, ring, idx)?.run();
    }
    let mut last = None;
    for k in CARRY_ON {
        match Build::new(solid, &body, &rounds, asked.clone(), &spots, &paths, k).and_then(Build::run) {
            Ok(out) => return Ok(out),
            Err(e) => last = Some(e),
        }
    }
    Err(last.expect("tried at least once"))
}

/// One end of a round: where its two contacts stop, and its edges there from contact 0 to contact 1.
#[derive(Clone, Default)]
struct RoundEnd {
    a: [f64; 2],
    v: [Option<Vertex>; 2],
    cut: Pieces,
    /// Where a seam of the face meets the contact, on this side of its end.
    seam: [Option<SeamHit>; 2],
}

/// A contact line that goes over a seam next to a corner: from the seam to the corner it runs on
/// the other branch of the face's parameters.
#[derive(Clone)]
struct SeamHit {
    a: f64,
    v: Vertex,
    /// From the seam's branch along the rest of the contact to the one towards the corner.
    shift: (f64, f64),
    /// The corner, and the rounded edge that meets this one there on the face.
    corner: usize,
    beside: usize,
}

struct Insert {
    face: usize,
    vertex: usize,
    beside: usize,
    pieces: Pieces,
}

/// A contact line's edges, in the order of `a`: the part between the seams next to its corners, if
/// any, and the parts towards the corners.
struct Contact {
    before: Option<Edge>,
    main: Edge,
    after: Option<Edge>,
}

impl Contact {
    fn all(&self) -> impl DoubleEndedIterator<Item = &Edge> {
        self.before
            .iter()
            .chain(std::iter::once(&self.main))
            .chain(self.after.iter())
    }
}

/// Edges in the order they are gone along, and whether each is gone along forward.
type Pieces = Vec<(Edge, bool)>;

fn backward(p: &Pieces) -> Pieces {
    p.iter().rev().map(|(e, f)| (e.clone(), !f)).collect()
}

struct Build<'b> {
    bb: BRepBuilder,
    solid: &'b Shape,
    body: &'b Body,
    rounds: Vec<Round>,
    spots: &'b [(Vertex, Spot)],
    /// How the ball goes over from round to round, by the spots.
    passages: Vec<Vec<Passage>>,
    /// And away from them, where it goes on to the face beside a round's own and back.
    asides: Vec<Passage>,
    /// The part of each edge's round that ends where the edge does.
    last: Vec<usize>,
    paths: Vec<Path>,
    surfs: Vec<RoundSurface>,
    ends: Vec<[RoundEnd; 2]>,
    /// Edges that go into a face's loop at a vertex next to the body edge named, from there on.
    inserts: Vec<Insert>,
    /// New ends of edges that are not rounded: vertex and parameter, `None` past the curve's end.
    trims: HashMap<usize, Ends>,
    /// Where contacts cross such edges elsewhere. Between the first and the second, the third and
    /// the fourth and so on there is no edge left.
    splits: HashMap<usize, Vec<(f64, Vertex)>>,
    patches: Vec<(Shape, Face)>,
    /// The edges at which a ball has turned on the spot.
    turned: Vec<Turned>,
    /// The rounded edges, in the order asked for.
    asked: Vec<usize>,
    /// The face the rounds have swallowed and its edges.
    gone: Option<(usize, Vec<usize>)>,
}

type Ends = [Option<(Option<f64>, Vertex)>; 2];

fn line2(p: (f64, f64), d: (f64, f64)) -> Result<HCurve2d> {
    Ok(Arc::new(Curve2d::Line(Line2d::from_pnt_dir(
        Pnt2d::new(p.0, p.1),
        Dir2d::new(d.0, d.1)?,
    ))))
}

/// Shift by whole periods that brings `uv` nearest to `to`.
fn branch(s: &Surface, uv: (f64, f64), to: (f64, f64)) -> (f64, f64) {
    let (u0, u1, v0, v1) = s.bounds();
    let k = |per: bool, p: f64, a: f64, b: f64| if per { ((b - a) / p).round() * p } else { 0.0 };
    (
        k(s.is_u_periodic(), u1 - u0, uv.0, to.0),
        k(s.is_v_periodic(), v1 - v0, uv.1, to.1),
    )
}

/// The nearest place to `q` on a curve, from the parameter `t` on, and its distance; `None` when
/// that is past the curve's end.
fn foot(c: &Curve, mut t: f64, q: V3) -> Result<Option<(f64, f64)>> {
    let off = || Error::NotDone("a corner's curve does not reach the edge next to it");
    let (lo, hi) = (c.first_parameter(), c.last_parameter());
    let per = c.is_periodic();
    for _ in 0..40 {
        let d = c.d2(t)?;
        let (e, d1) = (sub(q, from_pnt(&d.p)), from_vec(&d.d1));
        let g = dot(d1, d1);
        if g <= 0.0 {
            return Err(off());
        }
        let den = g - dot(e, from_vec(&d.d2));
        let step = dot(e, d1) / if den > 0.2 * g { den } else { g };
        t += step;
        if !per && (t < lo - 1e-9 || t > hi + 1e-9) {
            return Ok(None);
        }
        if step.abs() * g.sqrt() < 1e-13 * (1.0 + norm(q)) {
            break;
        }
    }
    Ok(Some((t, dist(from_pnt(&c.d0(t)?), q))))
}

fn uneven() -> Error {
    Error::NotImplemented("two rounds in line do not go over into each other at a corner")
}

/// The arc length, near `a`, at which a round's contact with its support `side` crosses the edge
/// `over` of that face, and the edge's parameter there, near `t`.
fn crossing(
    path: &mut Path,
    side: usize,
    over: &BodyEdge,
    mut t: f64,
    mut a: f64,
) -> Result<(f64, f64)> {
    // Where the path bends more sharply than the ball its contact runs far on a short way.
    let scale = path.r.min(path.sharpest_bend());
    let h = 1e-4 * scale;
    for _ in 0..60 {
        path.extend(a - 2.0 * h, a + 2.0 * h);
        let (lo, hi) = path.range();
        a = a.clamp(lo, hi);
        let p = path.at(a)?.p[side];
        // The contact's speed; its error only slows the steps down.
        let (b, c) = ((a - h).max(lo), (a + h).min(hi));
        let dp = mul(sub(path.at(c)?.p[side], path.at(b)?.p[side]), 1.0 / (c - b));
        let d = over.curve.d1(t)?;
        let (e, ct) = (sub(from_pnt(&d.p), p), from_vec(&d.d1));
        let (pp, pc, cc) = (dot(dp, dp), dot(dp, ct), dot(ct, ct));
        let det = pp * cc - pc * pc;
        if det <= 1e-10 * pp * cc {
            return Err(uneven());
        }
        let da = (dot(e, dp) * cc - dot(e, ct) * pc) / det;
        let dt = (dot(e, dp) * pc - dot(e, ct) * pp) / det;
        a += da.clamp(-scale, scale);
        t += dt;
        if da.abs() + dt.abs() * cc.sqrt() < 1e-11 * (1.0 + norm(p)) {
            let off = dist(path.at(a)?.p[side], from_pnt(&over.curve.d0(t)?));
            let near = (2.0 * brep_tool::tolerance_edge(&over.edge)).max(MAX_EDGE_TOL);
            return if off <= near {
                Ok((a, t))
            } else {
                Err(uneven())
            };
        }
    }
    Err(uneven())
}

/// How the ball goes over from one round into the next where their edges follow each other in line
/// at `v`. `others` are the edges that end there, each on the faces at one side. Between the places
/// where the two contacts cross them the ball rests on the next face at one side only: that stretch
/// is a round of its own, added to `rounds` and `paths`.
fn go_over(
    body: &Body,
    rounds: &mut Vec<Round>,
    paths: &mut Vec<Path>,
    v: &Vertex,
    [(ka, ea), (kb, eb)]: [(usize, usize); 2],
    others: &[usize],
) -> Result<Vec<Passage>> {
    let v = v.as_shape().tshape_addr();
    let (fa, fb) = (rounds[ka].faces, rounds[kb].faces);
    // The side of the next round that goes on where side `s` of this one ends, and the edge between.
    let mut on: [Option<(usize, Option<usize>)>; 2] = [None; 2];
    for &o in others {
        let has = |f: usize| body.edges[o].has_face(f);
        let s = (0..2)
            .find(|&s| has(fa[s]) && !has(fa[1 - s]))
            .ok_or_else(uneven)?;
        let t = (0..2)
            .find(|&t| {
                has(fb[t])
                    && !has(fb[1 - t])
                    && (fa[s] == fb[t]) == (body.edges[o].faces.len() == 1)
            })
            .ok_or_else(uneven)?;
        if on[s].replace((t, Some(o))).is_some() {
            return Err(uneven());
        }
    }
    for s in 0..2 {
        if on[s].is_none() {
            on[s] = Some((
                fb.iter().position(|&f| f == fa[s]).ok_or_else(uneven)?,
                None,
            ));
        }
    }
    let [Some((t0, o0)), Some((t1, o1))] = on else {
        return Err(uneven());
    };
    if t0 == t1 {
        return Err(uneven());
    }
    let (ts, os) = ([t0, t1], [o0, o1]);
    let at = paths[ka].at_vertex[ea];
    let way = if ea == 1 { 1.0 } else { -1.0 };
    let mut hits: Vec<(f64, usize, usize)> = Vec::new();
    for (s, o) in os.iter().enumerate() {
        if let Some(o) = *o {
            let end = body.edges[o].end_at(v).ok_or_else(uneven)?;
            let o_ = &body.edges[o];
            hits.push((crossing(&mut paths[ka], s, o_, o_.range[end], at)?.0, s, o));
        }
    }
    hits.sort_by(|p, q| (way * p.0).total_cmp(&(way * q.0)));
    let over = |h: &[(f64, usize, usize)]| -> Vec<_> {
        h.iter().map(|&(_, s, o)| (o, s, Over::End(v))).collect()
    };
    // Where the next round's ball is the one that rests at `s`.
    let arrive = |paths: &mut Vec<Path>, s: &Station| -> Result<f64> {
        let a = paths[kb].passing(s.c).ok_or_else(uneven)?;
        paths[kb].reach(a)?;
        // The edges need only be in line as far as they are known; their rounds have to be.
        if norm(cross(paths[kb].at(a)?.t, s.t)) > 1e-5 {
            return Err(uneven());
        }
        paths[kb].at_vertex[eb] = a;
        Ok(a)
    };
    let a = hits.first().map_or(at, |h| h.0);
    let ball = paths[ka].at(a)?;
    paths[ka].reach(a)?;
    paths[ka].at_vertex[ea] = a;
    let at_once = match hits[..] {
        [p, q, ..] => way * (q.0 - p.0) <= 0.0 || paths[ka].apart(p.0, q.0)? < 10.0 * TOL,
        _ => true,
    };
    if at_once {
        let b = arrive(paths, &ball)?;
        return Ok(vec![Passage {
            from: (ka, ea, a),
            to: (kb, eb, b),
            over: over(&hits),
        }]);
    }
    let (_, ahead, _) = hits[0];
    let behind = 1 - ahead;
    let mut q = rounds[ka].clone();
    let mut sup = paths[ka].sup.clone();
    q.e = None;
    q.ahead = Some(ahead);
    q.at = [v; 2];
    q.faces[ahead] = fb[ts[ahead]];
    q.beside[ahead] = rounds[kb].beside[ts[ahead]];
    for s in 0..2 {
        q.near[s] = body.edges[q.beside[s]].beside(ball.p[s])?;
    }
    sup[ahead] = paths[kb].sup[ts[ahead]].clone();
    let mut path = Path::from_ball(sup, paths[ka].r, &ball, [ahead == 0, ahead == 1], way)?;
    let o = &body.edges[hits[1].2];
    let end = o.end_at(v).ok_or_else(uneven)?;
    let far = way * (hits[1].0 - hits[0].0);
    let len = crossing(&mut path, behind, o, o.range[end], far)?.0;
    if len <= 0.0 || path.apart(0.0, len)? < 10.0 * TOL {
        return Err(uneven());
    }
    path.cut_to(len)?;
    let b = arrive(paths, &path.at(len)?)?;
    let k = rounds.len();
    rounds.push(q);
    paths.push(path);
    Ok(vec![
        Passage {
            from: (ka, ea, a),
            to: (k, 0, 0.0),
            over: over(&hits[..1]),
        },
        Passage {
            from: (k, 1, len),
            to: (kb, eb, b),
            over: over(&hits[1..]),
        },
    ])
}

/// A stretch of a round on which its contact at `side` lies past the smooth edge `over` of its
/// face, on the next one: from and to where, each as an arc length and the edge's parameter, or
/// `None` where that is before the round's start or after its end.
struct Stray {
    side: usize,
    over: usize,
    ends: [Option<(f64, f64)>; 2],
}

/// How far a round goes at least before a contact of its is on the next face, by its two ends: where
/// the first of them crosses an edge between the round's faces and those of the rounds in line with
/// it, or else at its edge's vertices.
fn way_along(body: &Body, k: usize, q: &Round, path: &Path, spots: &[(Vertex, Spot)]) -> [f64; 2] {
    let mut way = path.at_vertex;
    let mut path = path.clone();
    for (v, s) in spots {
        let Spot::Joint { rounds, others } = s else {
            continue;
        };
        let v = v.as_shape().tshape_addr();
        for &(_, end) in rounds.iter().filter(|r| r.0 == k) {
            let from = path.at_vertex[end];
            let hits = others.iter().filter_map(|&o| {
                let o = &body.edges[o];
                let side = (0..2).find(|&s| o.has_face(q.faces[s]) && !o.has_face(q.faces[1 - s]));
                let t = o.range[o.end_at(v)?];
                Some(crossing(&mut path, side?, o, t, from).ok()?.0)
            });
            way[end] = if end == 0 {
                hits.reduce(f64::max).unwrap_or(from)
            } else {
                hits.reduce(f64::min).unwrap_or(from)
            };
        }
    }
    way
}

/// Where a round's contacts leave its faces sideways and come back between `a0` and `a1`, in the
/// order of `a`.
fn strays(body: &Body, q: &Round, path: &Path, [a0, a1]: [f64; 2]) -> Result<Vec<Stray>> {
    let Some(own) = q.e else {
        return Ok(Vec::new());
    };
    let own_ends = body.edges[own]
        .vertex
        .each_ref()
        .map(|v| v.as_shape().tshape_addr());
    let n = (2 * path.stations().len()).clamp(64, 1024);
    let at = |i: usize| a0 + (a1 - a0) * i as f64 / n as f64;
    let balls = (0..=n)
        .map(|i| path.at(at(i)))
        .collect::<Result<Vec<_>>>()?;
    let mut out = Vec::new();
    for side in 0..2 {
        let face = q.faces[side];
        for (oi, o) in body.edges.iter().enumerate() {
            let [(f, _), (g, _)] = o.faces[..] else {
                continue;
            };
            if (f != face && g != face)
                || own_ends.iter().any(|&v| o.end_at(v).is_some())
                || !body.turn(oi).is_some_and(|t| t.abs() < 1e-3)
            {
                continue;
            }
            let turned = o.faces.iter().find(|x| x.0 == face).map(|x| x.1);
            let sign = if turned == Some(Orientation::Forward) {
                1.0
            } else {
                -1.0
            };
            const M: usize = 64;
            let par = |j: usize| o.range[0] + (o.range[1] - o.range[0]) * j as f64 / M as f64;
            let marks = (0..=M)
                .map(|j| Ok(from_pnt(&o.curve.d0(par(j))?)))
                .collect::<Result<Vec<V3>>>()?;
            let gap = marks
                .windows(2)
                .map(|w| dist(w[0], w[1]))
                .fold(0.0, f64::max);
            // How far the contact is from the edge, less than nothing past it, and by what point.
            let off = |s: &Station| -> Option<(f64, f64)> {
                let p = s.p[side];
                let (j, d) = (0..=M)
                    .map(|j| (j, dist(marks[j], p)))
                    .min_by(|x, y| x.1.total_cmp(&y.1))?;
                if d > gap + path.r {
                    return None;
                }
                let (t, _) = foot(&o.curve, par(j), p).ok()??;
                if t < o.range[0] || t > o.range[1] {
                    return None;
                }
                let c = o.curve.d1(t).ok()?;
                let normal = path.sup[side].normal(s.x[2 * side], s.x[2 * side + 1])?;
                let inward = unit(cross(normal, mul(from_vec(&c.d1), sign)))?;
                Some((dot(sub(p, from_pnt(&c.p)), inward), t))
            };
            let seen: Vec<Option<(f64, f64)>> = balls.iter().map(&off).collect();
            // Each with whether the contact leaves the face there.
            let mut roots: Vec<(f64, f64, bool)> = Vec::new();
            // The root between an arc length where the contact is inside and one where it is past.
            let root = |mut on: f64, mut past: f64| -> Option<(f64, f64, bool)> {
                let leaves = on < past;
                for _ in 0..60 {
                    let m = 0.5 * (on + past);
                    if off(&path.at(m).ok()?)?.0 >= 0.0 {
                        on = m;
                    } else {
                        past = m;
                    }
                }
                Some((on, off(&path.at(on).ok()?)?.1, leaves))
            };
            for i in 0..n {
                let (Some(x), Some(y)) = (seen[i], seen[i + 1]) else {
                    continue;
                };
                let step = 2.0 * dist(balls[i].p[side], balls[i + 1].p[side]);
                if (x.0 >= 0.0) != (y.0 >= 0.0) {
                    if x.0.abs().max(y.0.abs()) < step {
                        let (on, past) = if x.0 >= 0.0 { (i, i + 1) } else { (i + 1, i) };
                        roots.extend(root(at(on), at(past)));
                    }
                    continue;
                }
                // Past it and back between two of the balls looked at?
                let Some(z) = (i > 0).then(|| seen[i - 1]).flatten() else {
                    continue;
                };
                if x.0 >= 0.0 && x.0 < step && x.0 <= y.0 && x.0 <= z.0 {
                    let (mut lo, mut hi) = (at(i - 1), at(i + 1));
                    let depth = |a: f64| -> Option<f64> { Some(off(&path.at(a).ok()?)?.0) };
                    for _ in 0..40 {
                        let (l, h) = (lo + 0.382 * (hi - lo), hi - 0.382 * (hi - lo));
                        let (Some(dl), Some(dh)) = (depth(l), depth(h)) else {
                            break;
                        };
                        if dl < dh {
                            hi = h;
                        } else {
                            lo = l;
                        }
                    }
                    let m = 0.5 * (lo + hi);
                    if depth(m).is_some_and(|d| d < 0.0) {
                        roots.extend(root(at(i - 1), m));
                        roots.extend(root(at(i + 1), m));
                    }
                }
            }
            roots.sort_by(|x, y| x.0.total_cmp(&y.0));
            let mut from = None;
            for (i, &(a, t, leaves)) in roots.iter().enumerate() {
                let here = Some((a, t));
                if leaves {
                    from = here;
                    if i + 1 < roots.len() {
                        continue;
                    }
                }
                let ends = if leaves { [here, None] } else { [from, here] };
                if a - from.map_or(a0, |f| f.0) > 10.0 * TOL || leaves && a1 - a > 10.0 * TOL {
                    out.push(Stray {
                        side,
                        over: oi,
                        ends,
                    });
                }
            }
        }
    }
    let from = |s: &Stray| s.ends[0].map_or(a0, |e| e.0);
    let to = |s: &Stray| s.ends[1].map_or(a1, |e| e.0);
    out.sort_by(|x, y| from(x).total_cmp(&from(y)));
    if out.windows(2).any(|w| from(&w[1]) <= to(&w[0])) {
        return Err(Error::NotImplemented(
            "a round leaves its faces sideways at two edges at once",
        ));
    }
    Ok(out)
}

/// Whether a ball rolling along one of the edges goes on, past a smooth edge that does not end where
/// its own does, to the face beside one of its own and comes back.
fn goes_aside(body: &Body, edges: &[usize], r: f64) -> bool {
    let marks = |e: usize| -> Option<Vec<V3>> {
        let e = &body.edges[e];
        (0..=16)
            .map(|i| e.range[0] + (e.range[1] - e.range[0]) * i as f64 / 16.0)
            .map(|t| Some(from_pnt(&e.curve.d0(t).ok()?)))
            .collect()
    };
    // Most rounds have no such edge near them, which takes no ball to see.
    let near = |e: usize| -> bool {
        let Some(own) = marks(e) else { return false };
        let pace = |m: &[V3]| m.windows(2).map(|w| dist(w[0], w[1])).fold(0.0, f64::max);
        body.edges.iter().enumerate().any(|(oi, o)| {
            let beside = body.edges[e].faces.iter().any(|f| o.has_face(f.0));
            beside
                && oi != e
                && o.faces.len() == 2
                && body.turn(oi).is_some_and(|t| t.abs() < 1e-3)
                && marks(oi).is_some_and(|m| {
                    let far = 4.0 * r + pace(&own) + pace(&m);
                    m.iter().any(|p| own.iter().any(|q| dist(*p, *q) < far))
                })
        })
    };
    edges.iter().any(|&e| {
        if !near(e) {
            return false;
        }
        let be = &body.edges[e];
        let q = Round::along(body, e, r);
        let sup = q.faces.map(|f| body.supports[f].clone());
        let Ok(path) = Path::along_edge(sup, r, &be.curve, (be.range[0], be.range[1]), [false; 2])
        else {
            return false;
        };
        // Where the next face only carries this one's surface on, nothing is different there.
        let elsewhere = |s: &Stray| -> Option<bool> {
            let [a0, a1] = path.at_vertex;
            let [from, to] = s.ends.map(|e| e.map(|e| e.0));
            let mid = path
                .at(0.5 * (from.unwrap_or(a0) + to.unwrap_or(a1)))
                .ok()?;
            let g = body.edges[s.over].faces.iter().map(|x| x.0);
            let g = g.into_iter().find(|&g| g != q.faces[s.side])?;
            let g = &body.supports[g];
            let (u, v) = g.project(mid.p[s.side])?;
            Some(dist(g.d1(u, v)?.0, mid.p[s.side]) > TOL)
        };
        strays(body, &q, &path, path.at_vertex)
            .is_ok_and(|s| s.iter().any(|s| elsewhere(s).unwrap_or(true)))
    })
}

/// Part a round where its ball goes on to the face beside one of its own and comes back: each
/// stretch, and what follows it, is a round of its own, added to `rounds` and `paths`. Gives the
/// round's last part, the first being the round itself, and how the ball goes over from part to
/// part.
fn go_aside(
    body: &Body,
    rounds: &mut Vec<Round>,
    paths: &mut Vec<Path>,
    k: usize,
    spots: &[(Vertex, Spot)],
) -> Result<(usize, Vec<Passage>)> {
    let way = way_along(body, k, &rounds[k], &paths[k], spots);
    paths[k].extend(way[0], way[1]);
    let found = strays(body, &rounds[k], &paths[k], way)?;
    if found.is_empty() {
        return Ok((k, Vec::new()));
    }
    // What the edge's faces alone would give, to its ends or as far past them as it goes.
    let (whole, own) = (paths[k].clone(), rounds[k].clone());
    let ([a0, a1], (lo, hi)) = (whole.at_vertex, whole.range());
    let mut parts: Vec<(Round, Path)> = Vec::new();
    let mut over: Vec<Passage> = Vec::new();
    let index = |i: usize| if i == 0 { k } else { rounds.len() + i - 1 };
    // Where the ball comes back to the edge's own faces, on `whole`.
    let mut back = Some((a0, lo));
    for st in &found {
        let (side, o) = (st.side, &body.edges[st.over]);
        let mut whole = whole.clone();
        let mut q = own.clone();
        let mut sup = whole.sup.clone();
        let g = o.faces.iter().map(|x| x.0).find(|&g| g != q.faces[side]);
        q.faces[side] = g.ok_or_else(uneven)?;
        q.beside[side] = st.over;
        sup[side] = body.supports[q.faces[side]].clone();
        // Where it leaves them.
        let mut from = None;
        if let Some((a, t)) = st.ends[0] {
            let (a, t) = crossing(&mut whole, side, o, t, a)?;
            let (b, lo) = back.take().ok_or_else(uneven)?;
            let mut part = whole.clone();
            part.keep((lo, a), [b, a])?;
            let i = parts.len();
            parts.push((own.clone(), part));
            over.push(Passage {
                from: (index(i), 1, a),
                to: (index(i + 1), 0, 0.0),
                over: vec![(st.over, side, Over::At(t))],
            });
            from = Some(a);
        }
        // The stretch, its arc length nothing where it leaves them or else where it comes back.
        let to = match st.ends[1] {
            Some((b, u)) if from.is_none() => Some(crossing(&mut whole, side, o, u, b)?),
            to => to,
        };
        let zero = from.or(to.map(|t| t.0)).ok_or_else(uneven)?;
        let mut path = Path::from_ball(sup, q.r, &whole.at(zero)?, [side == 0, side == 1], 1.0)?;
        let to = match to {
            Some((b, u)) if from.is_some() => Some(crossing(&mut path, side, o, u, b - zero)?),
            to => to.map(|t| (0.0, t.1)),
        };
        let ends = [
            from.map_or(a0 - zero, |_| 0.0),
            to.map_or(a1 - zero, |t| t.0),
        ];
        path.extend(ends[0], ends[1]);
        if ends[1] <= ends[0] || path.apart(ends[0], ends[1])? < 10.0 * TOL {
            return Err(uneven());
        }
        path.keep((ends[0], ends[1]), ends)?;
        let i = parts.len();
        if let Some((len, u)) = to {
            let b = whole.passing(path.at(len)?.c).ok_or_else(uneven)?;
            back = Some((b, b));
            over.push(Passage {
                from: (index(i), 1, len),
                to: (index(i + 1), 0, b),
                over: vec![(st.over, side, Over::At(u))],
            });
        }
        parts.push((q, path));
    }
    if let Some((b, lo)) = back {
        let mut part = whole;
        part.extend(lo, hi);
        part.keep((lo, hi), [b, a1])?;
        parts.push((own, part));
    }
    for (q, path) in &mut parts {
        let mid = path.at(0.5 * (path.at_vertex[0] + path.at_vertex[1]))?;
        for s in 0..2 {
            q.near[s] = body.edges[q.beside[s]].beside(mid.p[s])?;
        }
    }
    let last = index(parts.len() - 1);
    let mut parts = parts.into_iter();
    (rounds[k], paths[k]) = parts.next().ok_or_else(uneven)?;
    for (q, path) in parts {
        rounds.push(q);
        paths.push(path);
    }
    Ok((last, over))
}

/// The surface of round `k`, its path ending where the ball goes over into the next one. It may have
/// been followed further, to see where, on to where it folds.
fn up_to_passages<'p>(
    k: usize,
    path: &mut Path,
    passages: impl Iterator<Item = &'p Passage>,
) -> Result<RoundSurface> {
    let (mut lo, mut hi) = path.range();
    for q in passages {
        for (_, end, a) in [q.from, q.to].into_iter().filter(|e| e.0 == k) {
            if end == 0 {
                lo = a;
            } else {
                hi = a;
            }
        }
    }
    if (lo, hi) != path.range() {
        path.keep((lo, hi), path.at_vertex)?;
    }
    RoundSurface::of(path)
}

impl<'b> Build<'b> {
    fn new(
        solid: &'b Shape,
        body: &'b Body,
        rounds: &'b [Round],
        asked: Vec<usize>,
        spots: &'b [(Vertex, Spot)],
        paths: &[Path],
        carry: f64,
    ) -> Result<Build<'b>> {
        let mut on = vec![[false; 2]; rounds.len()];
        for (_, s) in spots {
            if s.carries_on() {
                let ends: &[(usize, usize)] = match s {
                    Spot::End { round, .. } => std::slice::from_ref(round),
                    Spot::Two { rounds, .. } => rounds,
                    _ => &[],
                };
                for &(k, end) in ends {
                    on[k][end] = true;
                }
            }
        }
        let mut paths = paths.to_vec();
        let mut surfs = Vec::with_capacity(paths.len());
        for (p, on) in paths.iter_mut().zip(on) {
            let [a0, a1] = p.at_vertex;
            let x = carry * p.r;
            p.extend(
                if on[0] { a0 - x } else { a0 },
                if on[1] { a1 + x } else { a1 },
            );
        }
        let edges = rounds.len();
        let mut rounds = rounds.to_vec();
        let mut last = Vec::with_capacity(edges);
        let mut asides = Vec::new();
        for k in 0..edges {
            let (l, over) = go_aside(body, &mut rounds, &mut paths, k, spots)?;
            last.push(l);
            asides.extend(over);
        }
        let part = |(k, end): (usize, usize)| (if end == 1 { last[k] } else { k }, end);
        let mut passages = vec![Vec::new(); spots.len()];
        for ((v, s), p) in spots.iter().zip(&mut passages) {
            let ends: &[(usize, usize)] = match s {
                Spot::Joint { rounds: at, others } => {
                    *p = go_over(body, &mut rounds, &mut paths, v, at.map(part), others)?;
                    continue;
                }
                Spot::Pivot { rounds: at, pivot } => {
                    *p = vec![pivot.reach(body, &rounds, &mut paths, at.map(part))?];
                    continue;
                }
                Spot::End { round, .. } => std::slice::from_ref(round),
                Spot::Fade { rounds, .. } => rounds,
                Spot::Two { rounds, .. } => rounds,
                Spot::Three { rounds, .. } => rounds,
            };
            if ends.iter().any(|&r| {
                let q = &rounds[part(r).0];
                q.e != Some(q.beside[0]) || q.beside[0] != q.beside[1]
            }) {
                return Err(Error::NotImplemented(
                    "a round ends on the face beside its own",
                ));
            }
        }
        for (k, p) in paths.iter_mut().enumerate() {
            surfs.push(up_to_passages(
                k,
                p,
                passages.iter().flatten().chain(&asides),
            )?);
        }
        Ok(Build {
            bb: BRepBuilder,
            solid,
            body,
            rounds,
            spots,
            passages,
            asides,
            last,
            ends: vec![Default::default(); paths.len()],
            paths,
            surfs,
            inserts: Vec::new(),
            trims: HashMap::new(),
            splits: HashMap::new(),
            patches: Vec::new(),
            turned: Vec::new(),
            asked,
            gone: None,
        })
    }

    /// An edge along `curve` over `[t0, t1]` with its curves on surfaces, their distance measured.
    fn edge(
        &self,
        curve: HCurve,
        (t0, t1): (f64, f64),
        (v0, v1): (&Vertex, &Vertex),
        on: &[(&HSurface, HCurve2d)],
    ) -> Result<Edge> {
        let mut tol = 0.0_f64;
        for (s, c2) in on {
            tol = tol.max(apart(&curve, (t0, t1), s, c2)?);
        }
        if tol > MAX_EDGE_TOL {
            return Err(Error::Message(format!(
                "NotDone: a corner's edge lies {tol:.1e} off its face, which is not close enough"
            )));
        }
        let tol = (1.1 * tol).max(TOL);
        let bb = &self.bb;
        let e = bb.make_edge(Some(curve.clone()), tol);
        bb.range(&e, t0, t1, false)?;
        for (s, c2) in on {
            bb.update_edge_pcurve(&e, Some(c2.clone()), Some(s), &Location::default(), tol)?;
        }
        bb.range(&e, t0, t1, false)?;
        for (v, t, o) in [
            (v0, t0, Orientation::Forward),
            (v1, t1, Orientation::Reversed),
        ] {
            let d = curve.d0(t)?.distance(&brep_tool::pnt(v));
            if d > 2.0 * MAX_EDGE_TOL {
                return Err(Error::NotDone(
                    "the edges of a corner do not meet in a point",
                ));
            }
            let need = (1.1 * d).max(tol);
            if need > brep_tool::tolerance_vertex(v) {
                bb.update_vertex_tol(v, need)?;
            }
            bb.add(e.as_shape(), &v.as_shape().oriented(o))?;
        }
        bb.same_parameter(&e, true)?;
        bb.same_range(&e, true)?;
        Ok(e)
    }

    fn vertex(&self, p: V3) -> Vertex {
        self.bb.make_vertex(&pnt(p), TOL)
    }

    /// Where the old edge `e` lies on face `f`, at its parameter `t`.
    fn old_uv(&self, e: usize, f: usize, t: f64) -> Result<(f64, f64)> {
        let face = self.body.faces[f].oriented(Orientation::Forward);
        let (pc, _, _, _) = brep_tool::curve_on_surface(&self.body.edges[e].edge, &face);
        let p = pc
            .ok_or(Error::Construction("an edge has no curve on its face"))?
            .d0(t)?;
        Ok((p.x(), p.y()))
    }

    /// End an edge that is not rounded at `v`, a point of its curve.
    fn trim(&mut self, e: usize, end: usize, v: &Vertex) -> Result<()> {
        let be = &self.body.edges[e];
        let q = from_pnt(&brep_tool::pnt(v));
        let t = match foot(&be.curve, be.range[end], q)? {
            None => None,
            Some((t, d)) => {
                if d > (2.0 * brep_tool::tolerance_edge(&be.edge)).max(MAX_EDGE_TOL) {
                    return Err(Error::NotDone(
                        "a corner's curve does not reach the edge next to it",
                    ));
                }
                if 1.1 * d > brep_tool::tolerance_vertex(v) {
                    self.bb.update_vertex_tol(v, 1.1 * d)?;
                }
                Some(t)
            }
        };
        self.trims.entry(e).or_default()[end] = Some((t, v.clone()));
        Ok(())
    }

    /// `(a, t)` of a round seen from its common face, as a curve on its surface.
    fn on_round(&self, k: usize, flip: bool, f: &Fitted, ia: usize, it: usize) -> Result<HCurve2d> {
        let s = &self.surfs[k];
        let c = f.curve2(|p| s.uv(p[ia], if flip { 1.0 - p[it] } else { p[it] }))?;
        Ok(Arc::new(Curve2d::BSpline(c)))
    }

    /// Components 5 and 6 as a curve on a face, on the branch of `to`.
    fn on_face(&self, face: usize, f: &Fitted, to: (f64, f64)) -> Result<HCurve2d> {
        let p = &f.poles[0];
        let (du, dv) = branch(&self.body.supports[face].surf, (p[5], p[6]), to);
        Ok(Arc::new(Curve2d::BSpline(
            f.curve2(|p| (p[5] + du, p[6] + dv))?,
        )))
    }

    /// The rounds of a ring that swallows the face at one side of its edges `asked`.
    fn of_ring(
        solid: &'b Shape,
        body: &'b Body,
        spots: &'b [(Vertex, Spot)],
        ring: Ring,
        asked: Vec<usize>,
    ) -> Result<Build<'b>> {
        let Ring {
            rounds,
            mut paths,
            passages,
            gone,
        } = ring;
        let mut surfs = Vec::with_capacity(paths.len());
        for (k, p) in paths.iter_mut().enumerate() {
            surfs.push(up_to_passages(k, p, passages.iter())?);
        }
        Ok(Build {
            bb: BRepBuilder,
            solid,
            body,
            last: (0..rounds.len()).collect(),
            rounds,
            spots,
            passages: vec![Vec::new(); spots.len()],
            asides: passages,
            ends: vec![Default::default(); paths.len()],
            paths,
            surfs,
            inserts: Vec::new(),
            trims: HashMap::new(),
            splits: HashMap::new(),
            patches: Vec::new(),
            turned: Vec::new(),
            asked,
            gone: Some(gone),
        })
    }

    fn run(mut self) -> Result<Rounded> {
        let spots = self.spots;
        let last = self.last.clone();
        let at = |(k, end): (usize, usize)| (if end == 1 { last[k] } else { k }, end);
        for p in self.asides.clone() {
            self.pass(&p)?;
        }
        for (i, (v, s)) in spots.iter().enumerate() {
            match s {
                Spot::End { round, sides, wall } => {
                    self.end_on_wall(v, at(*round), *sides, *wall)?
                }
                Spot::Fade { rounds, sides } => {
                    let rounds: Vec<_> = rounds.iter().map(|&r| at(r)).collect();
                    self.fade_out(v, &rounds, sides)?
                }
                Spot::Two {
                    rounds,
                    common,
                    crease,
                    seam,
                } => {
                    let rounds = rounds.map(at);
                    self.two(v, rounds, *common, *crease)?;
                    if let Some(s) = *seam {
                        self.meet_seam(v, s, &rounds)?;
                    }
                }
                Spot::Three { rounds, seam } => {
                    let rounds = rounds.map(at);
                    self.three(v, rounds)?;
                    if let Some(s) = *seam {
                        self.meet_seam(v, s, &rounds)?;
                    }
                }
                Spot::Pivot { pivot, .. } => {
                    for p in std::mem::take(&mut self.passages[i]) {
                        self.turn_on_the_spot(pivot, &p)?;
                    }
                }
                Spot::Joint { .. } => {
                    for p in std::mem::take(&mut self.passages[i]) {
                        self.pass(&p)?;
                    }
                }
            }
        }
        self.assemble()
    }

    fn end_on_wall(
        &mut self,
        v: &Vertex,
        (k, end): (usize, usize),
        sides: [usize; 2],
        wall: usize,
    ) -> Result<()> {
        let body = self.body;
        let w = &body.supports[wall];
        let f = wall_cut(&self.paths[k], &self.surfs[k], end, w)?;
        let (p, q) = (&f.poles[0], &f.poles[f.poles.len() - 1]);
        let vs = [
            self.vertex([p[0], p[1], p[2]]),
            self.vertex([q[0], q[1], q[2]]),
        ];
        let addr = v.as_shape().tshape_addr();
        let old = body.edges[sides[0]]
            .end_at(addr)
            .ok_or(Error::NotDone("a corner's edge is not at it"))?;
        let near = self.old_uv(sides[0], wall, body.edges[sides[0]].range[old])?;
        let e = self.edge(
            Arc::new(Curve::BSpline(f.curve3(0)?)),
            (0.0, 1.0),
            (&vs[0], &vs[1]),
            &[
                (&self.surfs[k].surf, self.on_round(k, false, &f, 3, 4)?),
                (&w.surf, self.on_face(wall, &f, near)?),
            ],
        )?;
        let a = [p[3], q[3]];
        self.inserts.push(Insert {
            face: wall,
            vertex: addr,
            beside: sides[0],
            pieces: vec![(e.clone(), true)],
        });
        for (side, v) in sides.into_iter().zip(&vs) {
            let end = body.edges[side]
                .end_at(addr)
                .ok_or(Error::NotDone("a corner's edge is not at it"))?;
            self.trim(side, end, v)?;
        }
        self.ends[k][end] = RoundEnd {
            a,
            v: vs.map(Some),
            cut: vec![(e, true)],
            ..Default::default()
        };
        Ok(())
    }

    /// Rounds end in the point where their contacts and the edges `sides` come together.
    fn fade_out(&mut self, v: &Vertex, rounds: &[(usize, usize)], sides: &[usize]) -> Result<()> {
        let balls = rounds
            .iter()
            .map(|&(k, end)| self.paths[k].at(self.paths[k].at_vertex[end]))
            .collect::<Result<Vec<_>>>()?;
        if balls.iter().any(|b| dist(b.p[0], balls[0].p[0]) > TOL) {
            return Err(Error::NotDone("rounds that fade out do not end in one point"));
        }
        let here = self.vertex(balls[0].p[0]);
        let addr = v.as_shape().tshape_addr();
        for &side in sides {
            let end = self.body.edges[side].end_at(addr);
            let end = end.ok_or(Error::NotDone("a corner's edge is not at it"))?;
            self.trim(side, end, &here)?;
        }
        for (&(k, end), ball) in rounds.iter().zip(&balls) {
            // The section there is the point, but not on the round's surface.
            let surf = &self.surfs[k];
            let (p, q) = (surf.uv(ball.a, 0.0), surf.uv(ball.a, 1.0));
            let d = (q.0 - p.0, q.1 - p.1);
            let bb = &self.bb;
            let e = bb.make_edge(None, TOL);
            bb.degenerated(&e, true)?;
            let (pc, s, at) = (line2(p, d)?, Some(&surf.surf), Location::default());
            bb.update_edge_pcurve(&e, Some(pc), s, &at, TOL)?;
            bb.range(&e, 0.0, d.0.hypot(d.1), false)?;
            for way in [Orientation::Forward, Orientation::Reversed] {
                bb.add(e.as_shape(), &here.as_shape().oriented(way))?;
            }
            self.ends[k][end] = RoundEnd {
                a: [ball.a; 2],
                v: [Some(here.clone()), Some(here.clone())],
                cut: vec![(e, true)],
                ..Default::default()
            };
        }
        Ok(())
    }

    fn two(
        &mut self,
        v: &Vertex,
        at: [(usize, usize); 2],
        common: usize,
        crease: usize,
    ) -> Result<()> {
        let body = self.body;
        let flip = at.map(|(k, _)| self.rounds[k].faces[1] == common);
        let far = [0, 1].map(|i| self.rounds[at[i].0].faces[if flip[i] { 0 } else { 1 }]);
        let arm = |i: usize| Arm {
            path: &self.paths[at[i].0],
            surf: &self.surfs[at[i].0],
            flip: flip[i],
            end: at[i].1,
        };
        let cut = two_cut(
            arm(0),
            arm(1),
            &body.supports[far[0]],
            &body.supports[far[1]],
            body.turn(crease).is_some_and(|t| t < 0.0),
        )?;
        let (l, o) = if cut.swapped { (1, 0) } else { (0, 1) };
        let (kl, ko) = (at[l].0, at[o].0);
        let h = self.vertex(cut.h);
        let f1 = self.vertex(cut.f1);
        let k2 = if cut.beyond.is_some() {
            self.vertex(cut.k2)
        } else {
            f1.clone()
        };
        let g = self.edge(
            Arc::new(Curve::BSpline(cut.crossing.curve3(0)?)),
            (0.0, 1.0),
            (&h, &f1),
            &[
                (
                    &self.surfs[kl].surf,
                    self.on_round(kl, flip[l], &cut.crossing, 3, 6)?,
                ),
                (
                    &self.surfs[ko].surf,
                    self.on_round(ko, flip[o], &cut.crossing, 4, 5)?,
                ),
            ],
        )?;
        let addr = v.as_shape().tshape_addr();
        let end = body.edges[crease]
            .end_at(addr)
            .ok_or(Error::NotDone("a corner's edge is not at it"))?;
        let mut other = vec![(g.clone(), true)];
        if let Some(b) = &cut.beyond {
            let near = self.old_uv(crease, far[l], body.edges[crease].range[end])?;
            let e = self.edge(
                Arc::new(Curve::BSpline(b.curve3(0)?)),
                (0.0, 1.0),
                (&f1, &k2),
                &[
                    (&self.surfs[ko].surf, self.on_round(ko, flip[o], b, 3, 4)?),
                    (&body.supports[far[l]].surf, self.on_face(far[l], b, near)?),
                ],
            )?;
            other.push((e.clone(), true));
            self.inserts.push(Insert {
                face: far[l],
                vertex: addr,
                beside: self.rounds[kl].beside[0],
                pieces: vec![(e, true)],
            });
        }
        self.trim(crease, end, &k2)?;
        for (i, a, last, cut) in [
            (l, cut.lead_a, f1, vec![(g, true)]),
            (o, cut.other_a, k2, other),
        ] {
            let mut e = RoundEnd {
                a,
                v: [Some(h.clone()), Some(last)],
                cut,
                ..Default::default()
            };
            if flip[i] {
                e.a.reverse();
                e.v.reverse();
                e.cut = backward(&e.cut);
            }
            self.ends[at[i].0][at[i].1] = e;
        }
        Ok(())
    }

    /// A round's section at `a` as an edge from its contact 0 to its contact 1.
    fn section(
        &self,
        k: usize,
        a: f64,
        vs: [&Vertex; 2],
        more: &[(&HSurface, HCurve2d)],
    ) -> Result<(Edge, bool)> {
        let s = &self.surfs[k];
        let (c, p0, p1) = s.section(a)?;
        let (u, v) = s.uv(a, 0.0);
        let along_v = s.uv(a, 1.0).1 != v;
        let pc = if along_v {
            line2((u, 0.0), (0.0, 1.0))?
        } else {
            line2((0.0, v), (1.0, 0.0))?
        };
        let mut on = vec![(&s.surf, pc)];
        on.extend(more.iter().map(|(s, c)| (*s, c.clone())));
        let fwd = p0 < p1;
        let e = if fwd {
            self.edge(c, (p0, p1), (vs[0], vs[1]), &on)?
        } else {
            self.edge(c, (p1, p0), (vs[1], vs[0]), &on)?
        };
        Ok((e, fwd))
    }

    fn three(&mut self, v: &Vertex, at: [(usize, usize); 3]) -> Result<()> {
        let body = self.body;
        let r = self.rounds[at[0].0].r;
        let mut faces: Vec<usize> = Vec::new();
        for (k, _) in at {
            for f in self.rounds[k].faces {
                if !faces.contains(&f) {
                    faces.push(f);
                }
            }
        }
        let mut c0: Option<V3> = None;
        let mut a = [0.0; 3];
        for (i, &(k, end)) in at.iter().enumerate() {
            let third = faces.iter().find(|f| !self.rounds[k].faces.contains(f));
            let third = *third.ok_or(Error::NotDone(
                "three rounds of a corner do not share three faces",
            ))?;
            let (ai, c) = rest_on(&self.paths[k], end, &body.supports[third])?;
            a[i] = ai;
            if dist(*c0.get_or_insert(c), c) > TOL {
                return Err(Error::NotDone(
                    "the rounds of a corner do not meet in one ball",
                ));
            }
        }
        let c = c0.expect("three rounds");
        // The ball's contacts, one on each face.
        let mut tips: Vec<(usize, Vertex, V3)> = Vec::new();
        for (i, &(k, _)) in at.iter().enumerate() {
            let s = self.paths[k].at(a[i])?;
            for (side, f) in self.rounds[k].faces.into_iter().enumerate() {
                match tips.iter().find(|t| t.0 == f) {
                    Some(t) if dist(t.2, s.p[side]) > TOL => {
                        return Err(Error::NotDone(
                            "the rounds of a corner do not meet in one ball",
                        ));
                    }
                    Some(_) => {}
                    None => tips.push((f, self.vertex(s.p[side]), s.p[side])),
                }
            }
        }
        let tip = |f: usize| {
            tips.iter()
                .find(|t| t.0 == f)
                .map(|t| &t.1)
                .expect("one for each face")
        };
        // The patch's frame: its middle opposite the seam, its poles off to the sides.
        let thin = || Error::NotImplemented("the faces of a corner nearly fold up around its ball");
        let e: Vec<V3> = tips.iter().map(|t| mul(sub(t.2, c), 1.0 / r)).collect();
        let m = unit(add(add(e[0], e[1]), e[2])).ok_or_else(thin)?;
        if e.iter().any(|&q| dot(q, m) < 0.15) || dot(cross(e[0], e[1]), e[2]).abs() < 1e-3 {
            return Err(thin());
        }
        let z = unit(cross(m, e[0])).ok_or_else(thin)?;
        let pos = Ax3::new(pnt(c), dir(z)?, dir(mul(m, -1.0))?)?;
        let (x, y) = (from_dir(pos.x_direction()), from_dir(pos.y_direction()));
        let ball: HSurface = Arc::new(Surface::Sphere(SphericalSurface::new(pos, r)?));
        let uv = |p: V3| {
            let d = mul(sub(p, c), 1.0 / r);
            (
                dot(d, y).atan2(dot(d, x)).rem_euclid(std::f64::consts::TAU),
                dot(d, z).clamp(-1.0, 1.0).asin(),
            )
        };
        let mut arcs: Vec<(usize, usize, Edge, bool)> = Vec::new();
        for (i, &(k, end)) in at.iter().enumerate() {
            let [f0, f1] = self.rounds[k].faces;
            let (curve, p0, p1) = self.surfs[k].section(a[i])?;
            let (fit, _) = fit(
                (p0.min(p1), p0.max(p1)),
                (8, 1024),
                (1e-10, 1e-8),
                |t| {
                    let q = uv(from_pnt(&curve.d0(t)?));
                    Ok(vec![q.0, q.1])
                },
                |a, b| r * (a[0] - b[0]).abs().max((a[1] - b[1]).abs()),
            )?;
            let pc: HCurve2d = Arc::new(Curve2d::BSpline(fit.curve2(|p| (p[0], p[1]))?));
            let (e, fwd) = self.section(k, a[i], [tip(f0), tip(f1)], &[(&ball, pc)])?;
            arcs.push((f0, f1, e.clone(), fwd));
            self.ends[k][end] = RoundEnd {
                a: [a[i]; 2],
                v: [Some(tip(f0).clone()), Some(tip(f1).clone())],
                cut: vec![(e, fwd)],
                ..Default::default()
            };
        }
        // Chain the arcs into a loop, on the ball's surface with its inside on the left.
        let mut chain: Pieces = Vec::with_capacity(3);
        let start = arcs[0].0;
        let mut now = start;
        while let Some(i) = arcs.iter().position(|q| q.0 == now || q.1 == now) {
            let (f0, f1, e, fwd) = arcs.swap_remove(i);
            chain.push((e, if f0 == now { fwd } else { !fwd }));
            now = if f0 == now { f1 } else { f0 };
        }
        if now != start || chain.len() != 3 {
            return Err(Error::NotDone(
                "the rounds of a corner do not close around its ball",
            ));
        }
        let out = |s: &Surface, u: f64, v: f64| -> Result<f64> {
            let d = s.d1(u, v)?;
            Ok(dot(
                cross(from_vec(&d.d1u), from_vec(&d.d1v)),
                sub(c, from_pnt(&d.p)),
            ))
        };
        let (um, vm) = uv(add(c, mul(m, r)));
        let toward = out(&ball, um, vm)? > 0.0;
        let face = self.face_on(&ball, chain, toward)?;
        self.patches.push((v.as_shape().clone(), face));
        Ok(())
    }

    /// End a seam of a corner's face on the one of the two contact lines there that it now meets.
    fn meet_seam(&mut self, v: &Vertex, seam: usize, at: &[(usize, usize)]) -> Result<()> {
        let missed = || Error::NotImplemented("a seam at a corner does not meet the rounds there");
        let body = self.body;
        let addr = v.as_shape().tshape_addr();
        let be = &body.edges[seam];
        let (face, end) = (be.faces[0].0, be.end_at(addr).ok_or_else(missed)?);
        let on: Vec<(usize, usize, usize)> = at
            .iter()
            .filter_map(|&(k, e)| {
                Some((k, e, self.rounds[k].faces.iter().position(|&f| f == face)?))
            })
            .collect();
        for (i, &(k, e, side)) in on.iter().enumerate() {
            // The contact line against the seam, both in space.
            let corner = self.ends[k][e].a[side];
            let (mut a, mut t) = (corner, be.range[end]);
            let mut gap = f64::INFINITY;
            for _ in 0..40 {
                let Some((p, pa, _)) = self.surfs[k].d1(a, side as f64) else {
                    break;
                };
                let d = be.curve.d1(t)?;
                let (c, ct) = (sub(p, from_pnt(&d.p)), from_vec(&d.d1));
                gap = norm(c);
                let m = [[dot(pa, pa), -dot(pa, ct)], [-dot(pa, ct), dot(ct, ct)]];
                let Some(s) = solve(m, [-dot(c, pa), dot(c, ct)]) else {
                    break;
                };
                a += s[0];
                t += s[1];
                if s[0].abs() * norm(pa) + s[1].abs() * norm(ct) < 1e-12 {
                    break;
                }
            }
            if gap > MAX_EDGE_TOL {
                continue;
            }
            let away = if e == 0 { a - corner } else { corner - a };
            if away.abs() <= MAX_EDGE_TOL {
                let w = self.ends[k][e].v[side].clone().ok_or_else(missed)?;
                return self.trim(seam, end, &w);
            }
            if away < 0.0 {
                continue;
            }
            let beside = on
                .get(1 - i)
                .filter(|_| on.len() == 2)
                .ok_or_else(missed)?
                .0;
            // The seam's two branches there; the contact goes on along that of its own old edge.
            let f = body.faces[face].oriented(Orientation::Forward);
            let uv = |o: Orientation| -> Result<(f64, f64)> {
                let (pc, _, _, _) = brep_tool::curve_on_surface(&be.edge.oriented(o), &f);
                let p = pc.ok_or_else(missed)?.d0(be.range[end])?;
                Ok((p.x(), p.y()))
            };
            let both = [uv(Orientation::Forward)?, uv(Orientation::Reversed)?];
            let own = &body.edges[self.rounds[k].beside[0]];
            let here = self.old_uv(
                self.rounds[k].beside[0],
                face,
                own.range[own.end_at(addr).ok_or_else(missed)?],
            )?;
            let off = |p: (f64, f64)| (p.0 - here.0).hypot(p.1 - here.1);
            let (this, that) = if off(both[0]) < off(both[1]) {
                (both[0], both[1])
            } else {
                (both[1], both[0])
            };
            let (p, _, _) = self.surfs[k].d1(a, side as f64).ok_or_else(missed)?;
            let w = self.vertex(p);
            self.trim(seam, end, &w)?;
            self.ends[k][e].seam[side] = Some(SeamHit {
                a,
                v: w,
                shift: (that.0 - this.0, that.1 - this.1),
                corner: addr,
                beside: self.rounds[beside].beside[0],
            });
            return Ok(());
        }
        Err(missed())
    }

    /// One round ends where the ball goes over into the next.
    fn pass(&mut self, p: &Passage) -> Result<()> {
        let body = self.body;
        let ((ka, ea, aa), (kb, eb, ab)) = (p.from, p.to);
        let (sa, sb) = (self.paths[ka].at(aa)?, self.paths[kb].at(ab)?);
        let cross_over = dist(sa.p[0], sb.p[0]) > dist(sa.p[0], sb.p[1]);
        let pb = if cross_over { [sb.p[1], sb.p[0]] } else { sb.p };
        if dist(sa.c, sb.c)
            .max(dist(sa.p[0], pb[0]))
            .max(dist(sa.p[1], pb[1]))
            > MAX_EDGE_TOL
        {
            return Err(uneven());
        }
        let vs = sa.p.map(|p| self.vertex(p));
        // The section on the second round's surface, by the first one's parameter.
        let (curve, p0, p1) = self.surfs[ka].section(sa.a)?;
        let sfb = &self.surfs[kb];
        let near = |t: f64| {
            let s = (t - p0) / (p1 - p0);
            if cross_over {
                1.0 - s
            } else {
                s
            }
        };
        let (f, _) = fit(
            (p0.min(p1), p0.max(p1)),
            (4, 1024),
            (1e-10, 1e-8),
            |t| {
                let q = from_pnt(&curve.d0(t)?);
                let mut s = near(t);
                for _ in 0..30 {
                    let (p, _, ps) = sfb.d1(sb.a, s).ok_or_else(uneven)?;
                    let step = dot(sub(q, p), ps) / dot(ps, ps);
                    s += step;
                    if step.abs() < 1e-14 {
                        break;
                    }
                }
                Ok(vec![s])
            },
            |a, b| section_len(sfb, sb.a) * (a[0] - b[0]).abs(),
        )?;
        let pc: HCurve2d = Arc::new(Curve2d::BSpline(f.curve2(|p| sfb.uv(sb.a, p[0]))?));
        let (e, fwd) = self.section(ka, sa.a, [&vs[0], &vs[1]], &[(&sfb.surf, pc)])?;
        self.ends[ka][ea] = RoundEnd {
            a: [sa.a; 2],
            v: vs.clone().map(Some),
            cut: vec![(e.clone(), fwd)],
            ..Default::default()
        };
        let mut b = RoundEnd {
            a: [sb.a; 2],
            v: vs.clone().map(Some),
            cut: vec![(e, fwd)],
            ..Default::default()
        };
        if cross_over {
            b.v.reverse();
            b.cut = backward(&b.cut);
        }
        self.ends[kb][eb] = b;
        for &(o, side, at) in &p.over {
            let v = match at {
                Over::End(v) => v,
                Over::At(t) => {
                    let d = dist(from_pnt(&body.edges[o].curve.d0(t)?), sa.p[side]);
                    if 1.1 * d > brep_tool::tolerance_vertex(&vs[side]) {
                        self.bb.update_vertex_tol(&vs[side], 1.1 * d)?;
                    }
                    self.splits
                        .entry(o)
                        .or_default()
                        .push((t, vs[side].clone()));
                    continue;
                }
            };
            let end = body.edges[o].end_at(v).ok_or_else(uneven)?;
            self.trim(o, end, &vs[side])?;
        }
        Ok(())
    }

    /// A face on `surf` inside one loop; `out` when `Su x Sv` points out of the part. The loop may
    /// be given either way round.
    fn face_on(&self, surf: &HSurface, chain: Pieces, out: bool) -> Result<Face> {
        let bb = &self.bb;
        let f = bb.make_face(Some(surf.clone()), TOL);
        let mut poly: Loop = Vec::new();
        for (e, fwd) in &chain {
            poly.extend(uv_samples(e, *fwd, &f, 24)?.0);
        }
        let chain = if turning(&poly) < 0.0 {
            backward(&chain)
        } else {
            chain
        };
        let w = bb.make_wire();
        for (e, fwd) in &chain {
            bb.add(w.as_shape(), oriented(e, *fwd).as_shape())?;
        }
        w.as_shape().set_closed(true);
        bb.add(f.as_shape(), w.as_shape())?;
        occt_prim::builder::update_face(&f);
        Ok(f.oriented(if out {
            Orientation::Forward
        } else {
            Orientation::Reversed
        }))
    }

    /// The edges along which round `k` touches its support `side`.
    fn contact(&self, k: usize, side: usize) -> Result<Contact> {
        let ends = &self.ends[k];
        let (hit0, hit1) = (&ends[0].seam[side], &ends[1].seam[side]);
        let v = |i: usize| {
            ends[i].v[side]
                .as_ref()
                .ok_or(Error::NotDone("a round has an open end"))
        };
        let (a0, a1) = (ends[0].a[side], ends[1].a[side]);
        let from = hit0
            .as_ref()
            .map_or(Ok((a0, v(0)?)), |h| Ok::<_, Error>((h.a, &h.v)))?;
        let to = hit1
            .as_ref()
            .map_or(Ok((a1, v(1)?)), |h| Ok::<_, Error>((h.a, &h.v)))?;
        let none = (0.0, 0.0);
        Ok(Contact {
            before: match hit0 {
                Some(h) => Some(self.contact_part(k, side, (a0, v(0)?), from, h.shift)?),
                None => None,
            },
            main: self.contact_part(k, side, from, to, none)?,
            after: match hit1 {
                Some(h) => Some(self.contact_part(k, side, to, (a1, v(1)?), h.shift)?),
                None => None,
            },
        })
    }

    fn contact_part(
        &self,
        k: usize,
        side: usize,
        from: (f64, &Vertex),
        to: (f64, &Vertex),
        shift: (f64, f64),
    ) -> Result<Edge> {
        let (q, path, surf) = (&self.rounds[k], &self.paths[k], &self.surfs[k]);
        let a = [from.0, to.0];
        // Round a sharp bend the contact runs far on a short way of the ball.
        if a[1] <= a[0] || a[1] - a[0] < 10.0 * TOL && path.apart(a[0], a[1])? < 10.0 * TOL {
            return Err(Error::RadiusTooBig(
                "the rounds of neighbouring corners run into each other",
            ));
        }
        let sup = &self.body.supports[q.faces[side]];
        let (curve, w_of) = surf.contact(side as f64)?;
        let w = (w_of(a[0]), w_of(a[1]));
        let a_of = |t: f64| a[0] + (a[1] - a[0]) * (t - w.0) / (w.1 - w.0);
        let (u, v) = surf.uv(0.0, side as f64);
        let along_v = surf.uv(1.0, side as f64).1 != v;
        let on_round = if along_v {
            line2((u, 0.0), (0.0, 1.0))?
        } else {
            line2((0.0, v), (1.0, 0.0))?
        };
        let near = self.old_uv(q.beside[side], q.faces[side], q.near[side])?;
        let s = path.at(0.5 * (path.at_vertex[0] + path.at_vertex[1]))?;
        let (du, dv) = branch(&sup.surf, (s.x[2 * side], s.x[2 * side + 1]), near);
        let (du, dv) = (du + shift.0, dv + shift.1);
        let on_sup = curve_on(sup, &curve, w, |t| {
            let s = path.at(a_of(t))?;
            Ok((s.x[2 * side] + du, s.x[2 * side + 1] + dv))
        })?;
        self.edge(
            curve,
            w,
            (from.1, to.1),
            &[(&surf.surf, on_round), (&sup.surf, on_sup)],
        )
    }

    /// What is left of an edge that is not rounded, piece by piece.
    fn trimmed(&self, e: usize) -> Result<Vec<Edge>> {
        let ends = self.trims.get(&e).cloned().unwrap_or_default();
        let Some(cuts) = self.splits.get(&e) else {
            return Ok(vec![self.piece(e, &ends)?]);
        };
        let mut cuts = cuts.clone();
        cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
        let [first, last] = ends;
        let cut = |c: (f64, Vertex)| Some((Some(c.0), c.1));
        let mut at = vec![first];
        at.extend(cuts.into_iter().map(cut));
        at.push(last);
        at.chunks(2)
            .map(|p| self.piece(e, &[p[0].clone(), p[1].clone()]))
            .collect()
    }

    /// An edge that is not rounded, with its new ends.
    fn piece(&self, e: usize, ends: &Ends) -> Result<Edge> {
        let be = &self.body.edges[e];
        let mut t = be.range;
        let mut v = be.vertex.clone();
        for i in 0..2 {
            if let Some((ti, vi)) = &ends[i] {
                v[i] = vi.clone();
                match ti {
                    Some(ti) => t[i] = *ti,
                    None => return self.carried_on(e, v),
                }
            }
        }
        if t[1] - t[0] < 1e-9 || be.curve.d0(t[0])?.distance(&be.curve.d0(t[1])?) < 10.0 * TOL {
            return Err(Error::RadiusTooBig(
                "a corner's rounds use up the edge next to them",
            ));
        }
        let old_tol = brep_tool::tolerance_edge(&be.edge);
        let mut tol = old_tol;
        let mut on: Vec<(HSurface, Vec<HCurve2d>)> = Vec::new();
        for &(f, _) in &be.faces {
            let sup = &self.body.supports[f];
            let face = self.body.faces[f].oriented(Orientation::Forward);
            let mut cs = Vec::new();
            let turns: &[Orientation] = if brep_tool::is_closed_on_face(&be.edge, &face) {
                &[Orientation::Forward, Orientation::Reversed]
            } else {
                &[Orientation::Forward]
            };
            for &o in turns {
                let (pc, p0, p1, _) = brep_tool::curve_on_surface(&be.edge.oriented(o), &face);
                let pc = pc.ok_or(Error::Construction("an edge has no curve on its face"))?;
                if (p0 - be.range[0]).abs() + (p1 - be.range[1]).abs() > 1e-9 {
                    return Err(Error::NotImplemented(
                        "an edge next to a corner has curves of different ranges",
                    ));
                }
                let within = pc.is_periodic()
                    || (t[0] >= pc.first_parameter() - 1e-9 && t[1] <= pc.last_parameter() + 1e-9);
                let pc = if within {
                    pc
                } else {
                    let near = pc.d0(0.5 * (be.range[0] + be.range[1]))?;
                    let far =
                        || Error::NotDone("an edge next to a corner does not go on along its face");
                    let mid = sup
                        .project(from_pnt(&be.curve.d0(0.5 * (be.range[0] + be.range[1]))?))
                        .ok_or_else(far)?;
                    let k = branch(&sup.surf, mid, (near.x(), near.y()));
                    let c = &be.curve;
                    curve_on(sup, c, (t[0], t[1]), |w| {
                        let q = sup.project(from_pnt(&c.d0(w)?)).ok_or_else(far)?;
                        let k2 = branch(
                            &sup.surf,
                            (q.0 + k.0, q.1 + k.1),
                            (mid.0 + k.0, mid.1 + k.1),
                        );
                        Ok((q.0 + k.0 + k2.0, q.1 + k.1 + k2.1))
                    })?
                };
                tol = tol.max(1.1 * apart(&be.curve, (t[0], t[1]), &sup.surf, &pc)?);
                cs.push(pc);
            }
            on.push((sup.surf.clone(), cs));
        }
        if tol > (1.5 * old_tol).max(MAX_EDGE_TOL) {
            return Err(Error::NotDone(
                "an edge next to a corner does not go on along its faces",
            ));
        }
        let bb = &self.bb;
        let here = Location::default();
        let e = bb.make_edge(Some(be.curve.clone()), tol);
        bb.range(&e, t[0], t[1], false)?;
        for (s, cs) in on {
            match &cs[..] {
                [c] => bb.update_edge_pcurve(&e, Some(c.clone()), Some(&s), &here, tol)?,
                _ => bb.update_edge_pcurves(
                    &e,
                    Some(cs[0].clone()),
                    Some(cs[1].clone()),
                    Some(&s),
                    &here,
                    tol,
                )?,
            }
        }
        bb.range(&e, t[0], t[1], false)?;
        for i in 0..2 {
            if ends[i].is_some() && brep_tool::tolerance_vertex(&v[i]) < tol {
                bb.update_vertex_tol(&v[i], tol)?;
            }
            let o = if i == 0 {
                Orientation::Forward
            } else {
                Orientation::Reversed
            };
            bb.add(e.as_shape(), &v[i].as_shape().oriented(o))?;
        }
        bb.same_parameter(&e, true)?;
        bb.same_range(&e, true)?;
        Ok(e)
    }

    /// An edge whose curve ends before its new vertices: its faces' intersection, followed anew.
    fn carried_on(&self, e: usize, v: [Vertex; 2]) -> Result<Edge> {
        let be = &self.body.edges[e];
        let far = || {
            Error::NotImplemented("an edge next to a corner cannot be carried on along its faces")
        };
        let [(f, _), (g, _)] = be.faces[..] else {
            return Err(far());
        };
        let sup = [f, g].map(|f| self.body.supports[f].clone());
        let mut path = Path::along_edge(
            sup.clone(),
            0.0,
            &be.curve,
            (be.range[0], be.range[1]),
            [false; 2],
        )
        .map_err(|_| far())?;
        let ends = v.each_ref().map(|v| from_pnt(&brep_tool::pnt(v)));
        let (s0, s1) = (path.at(path.at_vertex[0])?, path.at(path.at_vertex[1])?);
        let past = |s: &canal::Station, q: V3| 1.5 * dist(s.c, q) + TOL;
        path.extend(s0.a - past(&s0, ends[0]), s1.a + past(&s1, ends[1]));
        let (Some(a0), Some(a1)) = (path.passing(ends[0]), path.passing(ends[1])) else {
            return Err(far());
        };
        if a1 - a0 < 10.0 * TOL {
            return Err(Error::RadiusTooBig(
                "a corner's rounds use up the edge next to them",
            ));
        }
        let mid = path.at(0.5 * (s0.a + s1.a))?;
        let t = foot(&be.curve, 0.5 * (be.range[0] + be.range[1]), mid.c)?
            .ok_or_else(far)?
            .0;
        let to = [self.old_uv(e, f, t)?, self.old_uv(e, g, t)?];
        let k = [0, 1].map(|i| branch(&sup[i].surf, (mid.x[2 * i], mid.x[2 * i + 1]), to[i]));
        let (c, _) = fit(
            (a0, a1),
            (8, 1024),
            (1e-9, 1e-7),
            |a| {
                let s = path.at(a)?;
                let (x, c) = (s.x, s.c);
                Ok(vec![
                    c[0],
                    c[1],
                    c[2],
                    x[0] + k[0].0,
                    x[1] + k[0].1,
                    x[2] + k[1].0,
                    x[3] + k[1].1,
                ])
            },
            |a, b| {
                let on = |i: usize, p: &[f64]| {
                    sup[i]
                        .d1(p[3 + 2 * i] - k[i].0, p[4 + 2 * i] - k[i].1)
                        .map(|d| d.0)
                };
                let mut d = dist([a[0], a[1], a[2]], [b[0], b[1], b[2]]);
                for i in 0..2 {
                    d = d.max(
                        on(i, a)
                            .zip(on(i, b))
                            .map_or(f64::INFINITY, |(p, q)| dist(p, q)),
                    );
                }
                d
            },
        )?;
        let pc = |i: usize| -> Result<HCurve2d> {
            Ok(Arc::new(Curve2d::BSpline(
                c.curve2(|p| (p[3 + 2 * i], p[4 + 2 * i]))?,
            )))
        };
        self.edge(
            Arc::new(Curve::BSpline(c.curve3(0)?)),
            (a0, a1),
            (&v[0], &v[1]),
            &[(&sup[0].surf, pc(0)?), (&sup[1].surf, pc(1)?)],
        )
    }

    fn assemble(self) -> Result<Rounded> {
        let (body, bb) = (self.body, &self.bb);
        let mut contacts = Vec::with_capacity(self.rounds.len());
        for k in 0..self.rounds.len() {
            contacts.push([self.contact(k, 0)?, self.contact(k, 1)?]);
        }
        // The part of a contact between a seam and a corner follows the other contact there.
        let mut inserts: Vec<Insert> = Vec::new();
        for (k, c) in contacts.iter().enumerate() {
            for (side, c) in c.iter().enumerate() {
                for (e, part) in [&c.before, &c.after].into_iter().enumerate() {
                    if let (Some(part), Some(h)) = (part, &self.ends[k][e].seam[side]) {
                        inserts.push(Insert {
                            face: self.rounds[k].faces[side],
                            vertex: h.corner,
                            beside: h.beside,
                            pieces: vec![(part.clone(), e == 0)],
                        });
                    }
                }
            }
        }
        // On a stretch between two edges the contacts go in next to the edge each is beside: at one
        // side the edge the ball comes from, at the other the one it goes to.
        for (q, c) in self.rounds.iter().zip(&contacts) {
            let Some(ahead) = q.ahead else { continue };
            for (side, c) in c.iter().enumerate() {
                inserts.push(Insert {
                    face: q.faces[side],
                    vertex: q.at[0],
                    beside: q.beside[side],
                    pieces: vec![(c.main.clone(), side != ahead)],
                });
            }
        }
        let mut trimmed: HashMap<usize, Vec<Edge>> = HashMap::new();
        for &e in self.trims.keys().chain(self.splits.keys()) {
            trimmed.insert(e, self.trimmed(e)?);
        }

        let mut blends = Vec::with_capacity(self.rounds.len());
        for (k, [c0, c1]) in contacts.iter().enumerate() {
            let surf = &self.surfs[k];
            let mut chain: Pieces = c0.all().map(|e| (e.clone(), true)).collect();
            chain.extend(self.ends[k][1].cut.iter().cloned());
            chain.extend(c1.all().rev().map(|e| (e.clone(), false)));
            chain.extend(backward(&self.ends[k][0].cut));
            let path = &self.paths[k];
            let s = path.at(0.5 * (path.at_vertex[0] + path.at_vertex[1]))?;
            let (p, pa, ps) = surf
                .d1(s.a, 0.5)
                .ok_or(Error::NotDone("a corner's round has no surface"))?;
            let toward = (dot(cross(pa, ps), sub(s.c, p)) > 0.0) == surf.direct();
            blends.push(self.face_on(&surf.surf, chain, toward)?);
        }

        let mut touched: Vec<usize> = Vec::new();
        let rounded = self.rounds.iter().filter_map(|q| q.e);
        let cut = self.trims.keys().chain(self.splits.keys()).copied();
        let (lost, gone) = match &self.gone {
            Some((f, edges)) => (Some(*f), &edges[..]),
            None => (None, &[][..]),
        };
        for e in rounded.chain(cut).chain(gone.iter().copied()) {
            touched.extend(body.edges[e].faces.iter().map(|f| f.0));
        }
        touched.sort_unstable();
        touched.dedup();
        touched.retain(|&f| Some(f) != lost);
        let mut used = 0;
        let mut modified = Vec::with_capacity(touched.len());
        for &fi in &touched {
            let old = body.faces[fi].oriented(Orientation::Forward);
            let nf = bb.make_face(
                Some(body.supports[fi].surf.clone()),
                brep_tool::tolerance_face(&old),
            );
            // A face whose edge is parted may fall apart: its loops are put together anew.
            let parted = |e: &usize| body.edges[*e].has_face(fi);
            let mut loose = (lost.is_some() || self.splits.keys().any(parted)).then(Vec::new);
            let mut it = TIterator::new(old.as_shape(), true, true);
            while it.more() {
                let wire = it.value().clone();
                it.next();
                if wire.shape_type() != ShapeEnum::Wire {
                    bb.add(nf.as_shape(), &wire)?;
                    continue;
                }
                let w = bb.make_wire();
                let turned = loose.is_some() && wire.orientation() == Orientation::Reversed;
                for e in wire_edges(&wire)? {
                    let fwd = e.orientation() == Orientation::Forward;
                    let Some(ei) = body.index_of(e.as_shape()) else {
                        bb.add(w.as_shape(), e.as_shape())?;
                        continue;
                    };
                    if gone.contains(&ei) {
                        continue;
                    }
                    if let Some(t) = self.turned.iter().find(|t| t.pivot.edge == ei) {
                        // Nothing is left of it on the floor.
                        if fi == t.pivot.corner {
                            bb.add(w.as_shape(), &t.arc.as_shape().oriented(e.orientation()))?;
                        }
                        continue;
                    }
                    // A rounded edge's contacts here, part by part.
                    let parts = self.rounds.iter().zip(&contacts);
                    let parts = parts.filter(|(q, _)| q.e == Some(ei));
                    let mut new: Vec<Edge> = parts
                        .filter_map(|(q, c)| {
                            let side = q.faces.iter().position(|&f| f == fi)?;
                            Some(c[side].main.clone())
                        })
                        .collect();
                    if new.is_empty() {
                        new = trimmed.get(&ei).cloned().unwrap_or_else(|| vec![e.clone()]);
                    }
                    if !fwd {
                        new.reverse();
                    }
                    // What goes in next to the edge, before its start or after its end.
                    let mut around = [Pieces::new(), Pieces::new()];
                    for (i, end) in [usize::from(!fwd), usize::from(fwd)]
                        .into_iter()
                        .enumerate()
                    {
                        let v = body.edges[ei].vertex[end].as_shape().tshape_addr();
                        let here = |q: &&Insert| q.face == fi && q.vertex == v && q.beside == ei;
                        if loose.is_some() {
                            continue;
                        }
                        for q in self.inserts.iter().chain(&inserts).filter(here) {
                            used += 1;
                            around[i].extend(if i == 0 {
                                backward(&q.pieces)
                            } else {
                                q.pieces.clone()
                            });
                        }
                    }
                    let [before, after] = around;
                    for (p, fwd) in before {
                        bb.add(w.as_shape(), oriented(&p, fwd).as_shape())?;
                    }
                    for p in new {
                        bb.add(w.as_shape(), &p.as_shape().oriented(e.orientation()))?;
                    }
                    for (p, fwd) in after {
                        bb.add(w.as_shape(), oriented(&p, fwd).as_shape())?;
                    }
                }
                if let Some(l) = &mut loose {
                    let w = if turned {
                        w.as_shape().reversed()
                    } else {
                        w.as_shape().clone()
                    };
                    let mut it = TIterator::new(&w, true, true);
                    while it.more() {
                        l.push(to_edge(it.value())?);
                        it.next();
                    }
                    continue;
                }
                w.as_shape().set_closed(wire.closed());
                bb.add(nf.as_shape(), &w.as_shape().oriented(wire.orientation()))?;
            }
            let way = body.faces[fi].orientation();
            let Some(mut loose) = loose else {
                occt_prim::builder::update_face(&nf);
                check_loops(&nf, &old)?;
                modified.push((fi, nf.oriented(way)));
                continue;
            };
            // The contacts that no edge of the face stands for.
            if self.inserts.iter().any(|q| q.face == fi) {
                return Err(Error::NotImplemented(
                    "a round goes on to a face beside its own next to a corner",
                ));
            }
            used += inserts.iter().filter(|q| q.face == fi).count();
            for (k, q) in self.rounds.iter().enumerate() {
                let stands = |s: usize| lost.is_none() && q.e == Some(q.beside[s]);
                for side in (0..2).filter(|&s| q.faces[s] == fi && !stands(s)) {
                    let fwd = self.runs_as_its_face(k, side)? == (way == Orientation::Forward);
                    loose.extend(contacts[k][side].all().map(|c| oriented(c, fwd)));
                }
            }
            for f in self.faces_from(&nf, loose)? {
                modified.push((fi, f.oriented(way)));
            }
        }
        if used != self.inserts.len() + inserts.len() {
            return Err(Error::NotDone(
                "a corner's edge has no place in the faces around it",
            ));
        }
        for f in blends.iter().chain(self.patches.iter().map(|p| &p.1)).chain(self.turned.iter().map(|t| &t.face)) {
            check_loops(
                &f.oriented(Orientation::Forward),
                &f.oriented(Orientation::Forward),
            )?;
        }
        for (k, c) in contacts.iter().enumerate() {
            for (side, c) in c.iter().enumerate() {
                let on = modified
                    .iter()
                    .filter(|m| m.0 == self.rounds[k].faces[side]);
                for (_, f) in on {
                    let mut held = IndexedMapOfShape::new();
                    top_exp::map_shapes(f.as_shape(), ShapeEnum::Edge, &mut held);
                    for c in c.all().filter(|c| held.contains(c.as_shape())) {
                        bb.continuity_faces(c, &blends[k], f, Continuity::G1)?;
                    }
                }
            }
        }

        self.check_in_the_open(&blends)?;

        // The solid again, shell by shell, the new faces in the shell of the faces they join.
        let new_solid = bb.make_solid();
        let mut placed = vec![false; blends.len() + self.patches.len() + self.turned.len()];
        let mut shells = TIterator::new(self.solid, false, true);
        while shells.more() {
            let sh = shells.value().clone();
            shells.next();
            if sh.shape_type() != ShapeEnum::Shell {
                bb.add(new_solid.as_shape(), &sh)?;
                continue;
            }
            let turned = (sh.orientation() == Orientation::Reversed)
                != (self.solid.orientation() == Orientation::Reversed);
            let shell = bb.make_shell();
            let mut held: Vec<usize> = Vec::new();
            let mut faces = TIterator::new(&sh, false, true);
            while faces.more() {
                let f = faces.value().clone();
                faces.next();
                let fi = body.face_of(&f);
                held.extend(fi);
                let mut kept = true;
                for (_, nf) in modified.iter().filter(|m| Some(m.0) == fi) {
                    bb.add(shell.as_shape(), &nf.as_shape().oriented(f.orientation()))?;
                    kept = false;
                }
                if kept && (fi.is_none() || fi != lost) {
                    bb.add(shell.as_shape(), &f)?;
                }
            }
            for (i, f) in blends
                .iter()
                .chain(self.patches.iter().map(|p| &p.1))
                .chain(self.turned.iter().map(|t| &t.face))
                .enumerate()
            {
                let by = match i.checked_sub(blends.len()) {
                    None => i,
                    Some(p) if p >= self.patches.len() => {
                        let next = self.turned[p - self.patches.len()].pivot.beside[0].0;
                        self.rounds.iter().position(|q| q.e == Some(next)).expect("rounds beside it")
                    }
                    Some(p) => {
                        let v = &self.patches[p].0;
                        let at = |q: &Round| q.at.contains(&v.tshape_addr());
                        self.rounds.iter().position(at).expect("a patch has rounds")
                    }
                };
                if !placed[i] && held.contains(&self.rounds[by].faces[0]) {
                    placed[i] = true;
                    let f = if turned {
                        f.as_shape().reversed()
                    } else {
                        f.as_shape().clone()
                    };
                    bb.add(shell.as_shape(), &f)?;
                }
            }
            shell.as_shape().set_closed(sh.closed());
            bb.add(
                new_solid.as_shape(),
                &shell.as_shape().oriented(sh.orientation()),
            )?;
        }
        if placed.contains(&false) {
            return Err(Error::NotDone("a corner's round belongs to no shell"));
        }
        Ok(Rounded {
            solid: new_solid.as_shape().oriented(self.solid.orientation()),
            patches: self
                .patches
                .iter()
                .map(|(v, f)| (v.clone(), f.as_shape().clone()))
                .chain(self.rounds.iter().zip(&blends).filter_map(|(q, f)| {
                    let v = self.spots.iter().map(|s| s.0.as_shape());
                    let v = v.into_iter().find(|v| v.tshape_addr() == q.at[0])?;
                    q.e.is_none().then(|| (v.clone(), f.as_shape().clone()))
                }))
                .collect(),
            blends: self
                .asked
                .iter()
                .map(|own| {
                    let parts = self
                        .rounds
                        .iter()
                        .zip(&blends)
                        .filter(|(q, _)| q.e == Some(*own));
                    let turned = self.turned.iter().filter(|t| t.pivot.edge == *own).map(|t| &t.face);
                    parts.map(|(_, f)| f).chain(turned).map(|f| f.as_shape().clone()).collect()
                })
                .collect(),
            modified: modified
                .into_iter()
                .map(|(fi, nf)| (body.faces[fi].as_shape().clone(), nf.into_shape()))
                .collect(),
            gone: lost.map(|f| body.faces[f].as_shape().clone()),
        })
    }

    /// Boxes that hold the round `k` between them, one for each short length of it.
    fn boxes_along(&self, k: usize) -> Result<Vec<BndBox>> {
        const N: usize = 32;
        const M: usize = 4;
        let (ends, surf) = (&self.ends[k], &self.surfs[k]);
        let of = |i: usize| i as f64 / M as f64;
        // From the cut at one end to that at the other, as in the face's own parameters.
        let at = |e: usize, s: f64| ends[e].a[0] + s * (ends[e].a[1] - ends[e].a[0]);
        let mut out = Vec::with_capacity(N);
        for i in 0..N {
            let mut b = BndBox::default();
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for j in 0..=M {
                for s in (0..=M).map(of) {
                    let x = (i as f64 + of(j)) / N as f64;
                    let a = (1.0 - x) * at(0, s) + x * at(1, s);
                    let (p, _, _) = surf
                        .d1(a, s)
                        .ok_or(Error::NotDone("a corner's round has no surface"))?;
                    b.update_point(p[0], p[1], p[2]);
                    for c in 0..3 {
                        lo[c] = lo[c].min(p[c]);
                        hi[c] = hi[c].max(p[c]);
                    }
                }
            }
            // What bulges out between the points looked at; the cuts at the ends are not straight.
            let cut = if i == 0 || i == N - 1 { 1.0 } else { 0.1 };
            b.enlarge(cut * dist(lo, hi) + TOL);
            out.push(b);
        }
        Ok(out)
    }

    /// Whether the face goes along a contact of its the way the arc length does, seen from outside
    /// the part: what is left of the face lies on its left, away from the other contact.
    fn runs_as_its_face(&self, k: usize, side: usize) -> Result<bool> {
        let path = &self.paths[k];
        let s = path.at(0.5 * (path.at_vertex[0] + path.at_vertex[1]))?;
        let n = path.sup[side]
            .normal(s.x[2 * side], s.x[2 * side + 1])
            .ok_or(Error::NotDone("a corner's round has no surface"))?;
        Ok(dot(cross(n, s.t), sub(s.p[side], s.p[1 - side])) > 0.0)
    }

    /// The faces on the surface of `bare` that edges in any order bound, each gone along in its
    /// orientation.
    fn faces_from(&self, bare: &Face, mut left: Vec<Edge>) -> Result<Vec<Face>> {
        let bb = &self.bb;
        let open = || Error::NotDone("the edges around a corner do not close on their face");
        let (Some(s), _) = brep_tool::surface(bare) else {
            return Err(Error::Construction("a face has no surface"));
        };
        let gap = |p: (f64, f64), q: (f64, f64)| gap_on(&s, p, q);
        // Each edge with the vertices it goes between and its ends on the surface.
        type Step = (Edge, [Vertex; 2], [(f64, f64); 2]);
        let mut steps: Vec<Step> = Vec::with_capacity(left.len());
        for e in left.drain(..) {
            let (a, b) = top_exp::vertices(&e, true);
            let (pts, end) = uv_samples(&e, e.orientation() == Orientation::Forward, bare, 1)?;
            steps.push((e, [a, b], [pts[0], end]));
        }
        let meets = |v: &Vertex, p: (f64, f64), w: &Vertex, q: (f64, f64)| {
            let d = gap(p, q);
            let near = d <= 2.0 * brep_tool::tolerance_vertex(v) + 10.0 * TOL;
            (near && v.as_shape().is_same(w.as_shape())).then_some(d)
        };
        let mut rings: Vec<(Face, Loop)> = Vec::new();
        while let Some(first) = steps.pop() {
            let w = bb.make_wire();
            bb.add(w.as_shape(), first.0.as_shape())?;
            let (mut v, mut p) = (first.1[1].clone(), first.2[1]);
            while meets(&v, p, &first.1[0], first.2[0]).is_none() {
                let next = steps
                    .iter()
                    .enumerate()
                    .filter_map(|(i, n)| Some((i, meets(&v, p, &n.1[0], n.2[0])?)))
                    .min_by(|x, y| x.1.total_cmp(&y.1))
                    .ok_or_else(open)?;
                let n = steps.swap_remove(next.0);
                bb.add(w.as_shape(), n.0.as_shape())?;
                (v, p) = (n.1[1].clone(), n.2[1]);
            }
            w.as_shape().set_closed(true);
            let f = bb.make_face(Some(s.clone()), brep_tool::tolerance_face(bare));
            bb.add(f.as_shape(), w.as_shape())?;
            let ring = uncrossed(&f)?.0.swap_remove(0);
            rings.push((f, ring));
        }
        let (outer, holes): (Vec<_>, Vec<_>) = rings.into_iter().partition(|r| turning(&r.1) > 0.0);
        for (h, ring) in &holes {
            let (f, _) = outer
                .iter()
                .filter(|o| inside(&o.1, ring[0]))
                .min_by(|x, y| turning(&x.1).total_cmp(&turning(&y.1)))
                .ok_or_else(open)?;
            let mut it = TIterator::new(h.as_shape(), true, true);
            while it.more() {
                bb.add(f.as_shape(), it.value())?;
                it.next();
            }
        }
        for (f, _) in &outer {
            occt_prim::builder::update_face(f);
            uncrossed(f)?;
        }
        Ok(outer.into_iter().map(|o| o.0).collect())
    }

    /// The rounds lie in the open: no other part of the solid, nor another round, is in their way.
    /// Contacts with the faces a round rests on or ends at are settled by [`check_loops`].
    ///
    /// Faces whose boxes stay clear of a round's need no more. Against the others the round's face
    /// is intersected, and points of it are classified, for what lies wholly to one side of it.
    fn check_in_the_open(&self, blends: &[Face]) -> Result<()> {
        let hit = || Error::RadiusTooBig("a corner's round runs into another part of the solid");
        let body = self.body;
        let boxed = |f: &Face| -> Result<BndBox> {
            let mut b = BndBox::default();
            occt_bnd::brep_bnd_lib::add(f.as_shape(), &mut b, false)
                .map_err(|_| Error::NotDone("a face of the solid has no bounds"))?;
            Ok(b)
        };
        let boxes = body.faces.iter().map(boxed).collect::<Result<Vec<_>>>()?;
        // Every new face with what it may touch: its rounds' supports and the faces at their ends.
        let at = |k: usize| self.rounds[k].at;
        let mut new: Vec<(&Face, BndBox, Vec<usize>, Vec<usize>)> = Vec::new();
        for (k, f) in blends.iter().enumerate() {
            let mut own = self.rounds[k].faces.to_vec();
            // The parts of one round go on where its other parts' faces begin.
            let parts = self
                .rounds
                .iter()
                .filter(|q| q.e.is_some() && q.e == self.rounds[k].e);
            own.extend(parts.flat_map(|q| q.faces));
            own.extend(at(k).into_iter().flat_map(|v| body.faces_at(v)));
            // A ring goes over from face to face away from its edges' ends.
            if let Some((f, _)) = &self.gone {
                own.push(*f);
                for p in &self.asides {
                    if p.from.0 == k || p.to.0 == k {
                        own.extend(self.rounds[p.from.0].faces);
                        own.extend(self.rounds[p.to.0].faces);
                    }
                }
            }
            new.push((f, boxed(f)?, own, at(k).to_vec()));
        }
        for (v, f) in &self.patches {
            let v = v.tshape_addr();
            new.push((f, boxed(f)?, body.faces_at(v).collect(), vec![v]));
        }
        for t in &self.turned {
            let ends = body.edges[t.pivot.edge].vertex.each_ref().map(|v| v.as_shape().tshape_addr());
            let own = ends.iter().flat_map(|&v| body.faces_at(v)).collect();
            new.push((&t.face, boxed(&t.face)?, own, ends.to_vec()));
        }
        let meets = |f: &Face, others: &[&Face]| -> Result<bool> {
            let all = self.bb.make_compound();
            for g in others {
                self.bb.add(all.as_shape(), g.as_shape())?;
            }
            let unsure = || {
                Error::NotDone("a corner's round could not be checked against the faces near it")
            };
            let args = vec![f.as_shape().clone(), all.into_shape()];
            // The faces belong to the caller's solid: leave their tolerances be.
            let mut filler = PaveFiller::new();
            filler.set_arguments(args.clone());
            filler.set_non_destructive(true);
            filler.perform();
            if filler.has_errors() {
                return Err(unsure());
            }
            let mut cut = Section::new();
            cut.set_arguments(args);
            cut.set_non_destructive(true);
            cut.set_to_fill_history(false);
            cut.perform_with_filler(filler);
            if cut.has_errors() || cut.shape().is_null() {
                return Err(unsure());
            }
            let mut m = IndexedMapOfShape::new();
            top_exp::map_shapes(cut.shape(), ShapeEnum::Vertex, &mut m);
            Ok(m.extent() > 0)
        };
        let mut clf: Option<SolidClassifier> = None;
        for (k, (f, bx, own, ends)) in new.iter().enumerate() {
            let mut near: Vec<usize> = (0..body.faces.len())
                .filter(|i| !own.contains(i) && !boxes[*i].is_out(bx))
                .collect();
            if !near.is_empty() && k < blends.len() {
                // The box of a long thin round is mostly empty: a row of small ones is not.
                let row = self.boxes_along(k)?;
                near.retain(|&i| row.iter().any(|b| !boxes[i].is_out(b)));
            }
            let near: Vec<&Face> = near.into_iter().map(|i| &body.faces[i]).collect();
            if !near.is_empty() {
                if meets(f, &near)? {
                    return Err(hit());
                }
                if let Some(ends) = self.ends.get(k) {
                    let clf = match &mut clf {
                        Some(c) => c,
                        None => clf.insert(SolidClassifier::new(self.solid).map_err(|_| hit())?),
                    };
                    for i in 0..8 {
                        for s in [0.3, 0.5, 0.7] {
                            let a = |e: usize| ends[e].a[0] + s * (ends[e].a[1] - ends[e].a[0]);
                            let a = a(0) + (i as f64 + 0.5) / 8.0 * (a(1) - a(0));
                            let (p, _, _) = self.surfs[k].d1(a, s).ok_or_else(hit)?;
                            clf.perform(&pnt(p), TOL).map_err(|_| hit())?;
                            if clf.rejected() || clf.state() == State::In {
                                return Err(hit());
                            }
                        }
                    }
                }
            }
            let beside: Vec<&Face> = new[k + 1..]
                .iter()
                .filter(|(_, b, o, e)| {
                    !b.is_out(bx)
                        && !e.iter().any(|v| ends.contains(v))
                        && !own[..2].iter().any(|f| o[..2].contains(f))
                })
                .map(|q| q.0)
                .collect();
            if !beside.is_empty() && meets(f, &beside)? {
                return Err(Error::RadiusTooBig(
                    "two rounds next to corners run into each other",
                ));
            }
        }
        Ok(())
    }
}

fn oriented(e: &Edge, fwd: bool) -> Edge {
    e.oriented(if fwd {
        Orientation::Forward
    } else {
        Orientation::Reversed
    })
}

/// The length of a round's section at `a`.
fn section_len(s: &RoundSurface, a: f64) -> f64 {
    s.d1(a, 0.5).map_or(f64::INFINITY, |d| norm(d.2))
}

/// The largest distance between an edge's curve and its curve on a surface, off the usual nodes.
/// A face's edges stay where its surface is defined: a ball may be carried past the end of a
/// spline (`Support::carry_on`), the face may not.
fn apart(c: &Curve, (t0, t1): (f64, f64), s: &Surface, c2: &Curve2d) -> Result<f64> {
    const N: usize = 40;
    let mut d = 0.0_f64;
    let (u, v) = natural(s);
    for k in 0..=N + 1 {
        let x = match k {
            0 => 0.0,
            k if k > N => 1.0,
            k => (k as f64 - 0.37) / N as f64,
        };
        let t = t0 + x * (t1 - t0);
        let uv = c2.d0(t)?;
        if uv.x() < u.0 || uv.x() > u.1 || uv.y() < v.0 || uv.y() > v.1 {
            return Err(Error::NotImplemented(
                "a round runs past the end of a face's surface",
            ));
        }
        d = d.max(c.d0(t)?.distance(&s.d0(uv.x(), uv.y())?));
    }
    if d.is_finite() {
        Ok(d)
    } else {
        Err(Error::NotDone("a corner's curve could not be evaluated"))
    }
}

/// The curve on a support's surface of an edge along `c`, `uv` giving its points there: the line
/// or circle it is, or else a fit.
fn curve_on(
    sup: &Support,
    c: &Curve,
    (t0, t1): (f64, f64),
    uv: impl Fn(f64) -> Result<(f64, f64)>,
) -> Result<HCurve2d> {
    if let (Surface::Plane(pl), Curve::Circle(k)) = (sup.surf.as_ref(), c) {
        let pos = pl.position();
        let (o, x, y) = (
            from_pnt(pos.location()),
            from_dir(pos.x_direction()),
            from_dir(pos.y_direction()),
        );
        let kp = k.position();
        let q = sub(from_pnt(kp.location()), o);
        let flat = |d: V3| Dir2d::new(dot(d, x), dot(d, y));
        let ax = Ax22d::new(
            Pnt2d::new(dot(q, x), dot(q, y)),
            flat(from_dir(kp.x_direction()))?,
            flat(from_dir(kp.y_direction()))?,
        );
        let c2: HCurve2d = Arc::new(Curve2d::Circle(Circle2d::from_ax22d(ax, k.radius())?));
        if apart(c, (t0, t1), &sup.surf, &c2)? < 1e-9 {
            return Ok(c2);
        }
    }
    let (p0, p1) = (uv(t0)?, uv(t1)?);
    let k = ((p1.0 - p0.0) / (t1 - t0), (p1.1 - p0.1) / (t1 - t0));
    let straight: HCurve2d = if (k.0.hypot(k.1) - 1.0).abs() < 1e-10 {
        line2((p0.0 - k.0 * t0, p0.1 - k.1 * t0), k)?
    } else {
        let ends = vec![Pnt2d::new(p0.0, p0.1), Pnt2d::new(p1.0, p1.1)];
        Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
            ends,
            vec![t0, t1],
            vec![2, 2],
            1,
            false,
        )?))
    };
    if apart(c, (t0, t1), &sup.surf, &straight)? < 1e-9 {
        return Ok(straight);
    }
    let (f, _) = fit(
        (t0, t1),
        (8, 1024),
        (1e-9, 1e-7),
        |t| uv(t).map(|p| vec![p.0, p.1]),
        |a, b| match (sup.d1(a[0], a[1]), sup.d1(b[0], b[1])) {
            (Some(p), Some(q)) => dist(p.0, q.0),
            _ => f64::INFINITY,
        },
    )?;
    Ok(Arc::new(Curve2d::BSpline(f.curve2(|p| (p[0], p[1]))?)))
}

/// A wire's edges as listed.
fn wire_edges(w: &Shape) -> Result<Vec<Edge>> {
    let mut edges = Vec::new();
    let mut it = TIterator::new(&w.oriented(Orientation::Forward), true, true);
    while it.more() {
        edges.push(to_edge(it.value())?);
        it.next();
    }
    Ok(edges)
}

/// Points of an edge's curve on a face in the direction it is gone along, the last one apart.
#[allow(clippy::type_complexity)]
fn uv_samples(e: &Edge, fwd: bool, f: &Face, n: usize) -> Result<(Vec<(f64, f64)>, (f64, f64))> {
    let (pc, t0, t1, _) = brep_tool::curve_on_surface(&oriented(e, fwd), f);
    let pc = pc.ok_or(Error::Construction("an edge has no curve on its face"))?;
    let n = if matches!(pc.as_ref(), Curve2d::Line(_)) {
        1
    } else {
        n
    };
    let (a, b) = if fwd { (t0, t1) } else { (t1, t0) };
    let mut pts = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let p = pc.d0(a + (b - a) * i as f64 / n as f64)?;
        pts.push((p.x(), p.y()));
    }
    let last = pts.pop().expect("n + 1 points");
    Ok((pts, last))
}

type Loop = Vec<(f64, f64)>;

/// The distance on a surface between two points near each other (nothing along u at a pole).
fn gap_on(s: &Surface, p: (f64, f64), q: (f64, f64)) -> f64 {
    match s.d1(0.5 * (p.0 + q.0), 0.5 * (p.1 + q.1)) {
        Ok(d) => ((p.0 - q.0) * norm(from_vec(&d.d1u))).hypot((p.1 - q.1) * norm(from_vec(&d.d1v))),
        Err(_) => f64::INFINITY,
    }
}

/// The wires of a face as polygons, checked to close.
fn loops(f: &Face, n: usize) -> Result<Vec<Loop>> {
    let (Some(s), _) = brep_tool::surface(f) else {
        return Err(Error::Construction("a face has no surface"));
    };
    let open = || Error::NotDone("the edges around a corner do not close on their face");
    let gap = |p: (f64, f64), q: (f64, f64)| gap_on(&s, p, q);
    let mut out = Vec::new();
    let mut it = TIterator::new(f.as_shape(), true, true);
    while it.more() {
        let w = it.value().clone();
        it.next();
        if w.shape_type() != ShapeEnum::Wire {
            continue;
        }
        // A wire need not list its edges in the order they follow each other.
        let mut left = Vec::new();
        for e in wire_edges(&w)? {
            let fwd = e.orientation() == Orientation::Forward;
            let (from, to) = top_exp::vertices(&e, true);
            left.push((uv_samples(&e, fwd, f, n)?, from, to));
        }
        let mut poly: Loop = Vec::new();
        let mut now: Option<((f64, f64), Vertex)> = None;
        let mut first: Option<(f64, f64)> = None;
        while !left.is_empty() {
            let i = match &now {
                None => 0,
                Some((p, v)) => {
                    let off = |k: usize| {
                        if left[k].1.as_shape().is_same(v.as_shape()) {
                            gap(*p, left[k].0 .0[0])
                        } else {
                            f64::INFINITY
                        }
                    };
                    // Where a side of the surface is one point, only the parameters tell the edges
                    // apart that meet there.
                    let aside = |k: usize| {
                        let q = left[k].0 .0[0];
                        (p.0 - q.0).hypot(p.1 - q.1)
                    };
                    let k = (0..left.len())
                        .min_by(|&a, &b| {
                            let (x, y) = (off(a), off(b));
                            if x.max(y) <= TOL {
                                aside(a).total_cmp(&aside(b))
                            } else {
                                x.total_cmp(&y)
                            }
                        })
                        .expect("not empty");
                    if off(k) > 2.0 * brep_tool::tolerance_vertex(v) + 10.0 * TOL {
                        return Err(open());
                    }
                    k
                }
            };
            let ((pts, end), _, to) = left.remove(i);
            first.get_or_insert(pts[0]);
            poly.extend(pts);
            now = Some((end, to));
        }
        if let (Some(a), Some((b, v))) = (first, now) {
            if gap(b, a) > 2.0 * brep_tool::tolerance_vertex(&v) + 10.0 * TOL {
                return Err(open());
            }
        }
        out.push(poly);
    }
    Ok(out)
}

/// Whether any two of the loops' chords cross away from a point they share.
fn crossed(loops: &[Loop]) -> bool {
    let chords: Vec<((f64, f64), (f64, f64))> = loops
        .iter()
        .flat_map(|l| (0..l.len()).map(move |i| (l[i], l[(i + 1) % l.len()])))
        .collect();
    let side = |a: (f64, f64), b: (f64, f64), p: (f64, f64)| {
        (b.0 - a.0) * (p.1 - a.1) - (b.1 - a.1) * (p.0 - a.0)
    };
    let mut order: Vec<usize> = (0..chords.len()).collect();
    let (lo, hi) = (
        |i: usize| chords[i].0 .0.min(chords[i].1 .0),
        |i: usize| chords[i].0 .0.max(chords[i].1 .0),
    );
    order.sort_by(|&i, &j| lo(i).total_cmp(&lo(j)));
    for (n, &i) in order.iter().enumerate() {
        let (a, b) = chords[i];
        for &j in &order[n + 1..] {
            if lo(j) > hi(i) {
                break;
            }
            let (c, d) = chords[j];
            if a.1.max(b.1) < c.1.min(d.1) || c.1.max(d.1) < a.1.min(b.1) {
                continue;
            }
            let (s1, s2, s3, s4) = (side(a, b, c), side(a, b, d), side(c, d, a), side(c, d, b));
            let eps = 1e-9 * (b.0 - a.0).hypot(b.1 - a.1) * (d.0 - c.0).hypot(d.1 - c.1);
            if s1.abs().min(s2.abs()).min(s3.abs()).min(s4.abs()) > eps
                && (s1 > 0.0) != (s2 > 0.0)
                && (s3 > 0.0) != (s4 > 0.0)
            {
                return true;
            }
        }
    }
    false
}

fn inside(l: &Loop, p: (f64, f64)) -> bool {
    let mut c = false;
    for i in 0..l.len() {
        let (a, b) = (l[i], l[(i + 1) % l.len()]);
        if (a.1 > p.1) != (b.1 > p.1) && p.0 < a.0 + (p.1 - a.1) / (b.1 - a.1) * (b.0 - a.0) {
            c = !c;
        }
    }
    c
}

/// Twice a loop's area, positive when it runs anticlockwise.
fn turning(l: &Loop) -> f64 {
    (0..l.len())
        .map(|i| (l[i], l[(i + 1) % l.len()]))
        .map(|(p, q)| p.0 * q.1 - q.0 * p.1)
        .sum()
}

/// A face's loops, which close and do not cross, and into how many chords each edge is cut there.
fn uncrossed(f: &Face) -> Result<(Vec<Loop>, usize)> {
    let mut n = 24;
    loop {
        let l = loops(f, n)?;
        if !crossed(&l) {
            return Ok((l, n));
        }
        if n > 200 {
            return Err(Error::RadiusTooBig("a corner's round leaves its face"));
        }
        // Chords may cross where the curves only pass close by.
        n *= 4;
    }
}

/// A changed face's loops close, do not cross, and lie in and out of each other as they did.
fn check_loops(new: &Face, old: &Face) -> Result<()> {
    let (after, n) = uncrossed(new)?;
    if new.as_shape().is_same(old.as_shape()) {
        return Ok(());
    }
    let before = loops(old, n)?;
    if after
        .iter()
        .zip(&before)
        .any(|(a, b)| (turning(a) > 0.0) != (turning(b) > 0.0))
    {
        return Err(Error::RadiusTooBig("a corner's round uses up its face"));
    }
    for (i, l) in after.iter().enumerate() {
        // A loop that kept its place, seen from each that did not.
        if l != &before[i] || l.is_empty() {
            continue;
        }
        for (j, m) in after.iter().enumerate() {
            if m != &before[j] && inside(m, l[0]) != inside(&before[j], l[0]) {
                return Err(Error::RadiusTooBig(
                    "a corner's round covers a hole or an island of its face",
                ));
            }
        }
    }
    Ok(())
}
