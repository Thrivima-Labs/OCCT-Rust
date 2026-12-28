// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! The solid as the corner network reads it: faces with their outward side, edges with their
//! faces, and what kind of place each vertex is where rounded edges end.

use std::collections::HashMap;

use occt_geom::{GeomCurve, HCurve, Surface};
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{
    top_exp, Edge, Explorer, Face, IndexedMapOfShape, Orientation, Shape, ShapeEnum, Vertex,
};

use super::canal::Support;
use super::fit::*;
use super::pivot::Pivot;
use crate::chfi3d::rolling_ball::project_pnt_on_surface;
use crate::error::Result;

pub(super) struct BodyEdge {
    /// Forward.
    pub edge: Edge,
    pub curve: HCurve,
    pub range: [f64; 2],
    pub vertex: [Vertex; 2],
    /// The faces it bounds, each with the edge's orientation there; a seam has its face once.
    pub faces: Vec<(usize, Orientation)>,
}

impl BodyEdge {
    pub(super) fn end_at(&self, v: usize) -> Option<usize> {
        self.vertex
            .iter()
            .position(|w| w.as_shape().tshape_addr() == v)
    }
    pub(super) fn has_face(&self, f: usize) -> bool {
        self.faces.iter().any(|&(g, _)| g == f)
    }
    /// About where on it the edge is nearest to `p`.
    pub(super) fn beside(&self, p: V3) -> Result<f64> {
        const N: usize = 64;
        let mut best = (f64::INFINITY, self.range[0]);
        for i in 0..=N {
            let t = self.range[0] + (self.range[1] - self.range[0]) * i as f64 / N as f64;
            let d = dist(from_pnt(&self.curve.d0(t)?), p);
            if d < best.0 {
                best = (d, t);
            }
        }
        Ok(best.1)
    }
    /// The unit tangent at an end, pointing into the edge.
    fn leaving(&self, end: usize) -> Option<V3> {
        let d = self.curve.d1(self.range[end]).ok()?;
        Some(mul(
            unit(from_vec(&d.d1))?,
            if end == 0 { 1.0 } else { -1.0 },
        ))
    }
}

pub(super) struct Body {
    /// With their orientation in the solid.
    pub faces: Vec<Face>,
    pub supports: Vec<Support>,
    pub edges: Vec<BodyEdge>,
    edge_index: IndexedMapOfShape,
    /// Edges at each vertex (by the vertex's TShape).
    at_vertex: HashMap<usize, Vec<usize>>,
}

/// What a vertex is to the rounded edges that end there. A `(round, end)` names a round's end.
#[derive(Clone, Debug)]
pub(super) enum Spot {
    /// One round runs into a third face; `sides` are that face's edges with the round's supports.
    End {
        round: (usize, usize),
        sides: [usize; 2],
        wall: usize,
    },
    /// Rounds end in a point: their supports and the faces they end at are tangent there, as where
    /// the rounds of two walls at a floor, meeting in a mitre, run out on the floor, or where the
    /// creases of two crossing pipes of one radius meet. `sides` are the other edges that end there.
    Fade {
        rounds: Vec<(usize, usize)>,
        sides: Vec<usize>,
    },
    /// Two rounds share the face `common`, and a convex edge runs off between their other faces
    /// (ChFi3d_Builder::PerformTwoCornerbyInter). `seam` is one of `common` that ends there.
    Two {
        rounds: [(usize, usize); 2],
        common: usize,
        crease: usize,
        seam: Option<usize>,
    },
    /// Three rounds around one ball. `seam` is one of their faces' that ends there.
    Three {
        rounds: [(usize, usize); 3],
        seam: Option<usize>,
    },
    /// Two edges in line: one round goes over into the other. `others` are the edges that end there.
    Joint {
        rounds: [(usize, usize); 2],
        others: Vec<usize>,
    },
    /// Two rounds on both sides of an edge at which their ball turns on the spot: the rounds at the
    /// edge's start and end.
    Pivot {
        rounds: [(usize, usize); 2],
        pivot: Pivot,
    },
}

impl Spot {
    pub(super) fn is_corner(&self) -> bool {
        matches!(self, Spot::Two { .. } | Spot::Three { .. })
    }
    /// The round has to be carried on past this end.
    pub(super) fn carries_on(&self) -> bool {
        matches!(self, Spot::Two { .. } | Spot::End { .. })
    }
}

impl Body {
    /// `None` when the solid is not all plain edges on located faces.
    pub(super) fn read(solid: &Shape) -> Option<Body> {
        let mut faces = Vec::new();
        let mut supports = Vec::new();
        let mut seen = IndexedMapOfShape::new();
        let mut edge_index = IndexedMapOfShape::new();
        let mut edges: Vec<BodyEdge> = Vec::new();
        let mut at_vertex: HashMap<usize, Vec<usize>> = HashMap::new();
        let mut ex = Explorer::find(solid, ShapeEnum::Face);
        while ex.more() {
            let f = to_face(ex.current()).ok()?;
            ex.next();
            if seen.find_index(f.as_shape()) != 0 {
                continue;
            }
            seen.add(f.as_shape());
            let sign = match f.orientation() {
                Orientation::Forward => 1.0,
                Orientation::Reversed => -1.0,
                _ => return None,
            };
            let (Some(surf), loc) = brep_tool::surface(&f) else {
                return None;
            };
            if !loc.is_identity() {
                return None;
            }
            let fi = faces.len();
            supports.push(Support::new(f.clone(), surf, sign));
            let mut ee = Explorer::find(f.as_shape(), ShapeEnum::Edge);
            while ee.more() {
                let e = to_edge(ee.current()).ok()?;
                ee.next();
                if brep_tool::degenerated(&e) {
                    continue;
                }
                let o = e.orientation();
                let mut k = edge_index.find_index(e.as_shape());
                if k == 0 {
                    let fwd = e.oriented(Orientation::Forward);
                    let (Some(curve), loc, u0, u1) = brep_tool::curve(&fwd) else {
                        return None;
                    };
                    let (v0, v1) = top_exp::vertices(&fwd, true);
                    if !loc.is_identity() || v0.as_shape().is_null() || v1.as_shape().is_null() {
                        return None;
                    }
                    edge_index.add(e.as_shape());
                    k = edge_index.extent();
                    for v in [&v0, &v1] {
                        let at = at_vertex.entry(v.as_shape().tshape_addr()).or_default();
                        if !at.contains(&(k - 1)) {
                            at.push(k - 1);
                        }
                    }
                    edges.push(BodyEdge {
                        edge: fwd,
                        curve,
                        range: [u0, u1],
                        vertex: [v0, v1],
                        faces: Vec::new(),
                    });
                }
                let be = &mut edges[k - 1];
                if !be.has_face(fi) {
                    be.faces.push((fi, o));
                }
            }
            faces.push(f);
        }
        Some(Body {
            faces,
            supports,
            edges,
            edge_index,
            at_vertex,
        })
    }

    pub(super) fn index_of(&self, e: &Shape) -> Option<usize> {
        self.edge_index.find_index(e).checked_sub(1)
    }

    pub(super) fn face_of(&self, f: &Shape) -> Option<usize> {
        self.faces.iter().position(|g| g.as_shape().is_same(f))
    }

    /// The edges at a vertex.
    pub(super) fn edges_at(&self, v: usize) -> &[usize] {
        self.at_vertex.get(&v).map_or(&[][..], Vec::as_slice)
    }

    /// The faces around a vertex.
    pub(super) fn faces_at(&self, v: usize) -> impl Iterator<Item = usize> + '_ {
        let at = self.at_vertex.get(&v).map_or(&[][..], Vec::as_slice);
        at.iter()
            .flat_map(|&e| self.edges[e].faces.iter().map(|f| f.0))
    }

    /// The edge between two faces that ends at the vertex `v`.
    pub(super) fn between(&self, v: usize, f: usize, g: usize) -> Option<usize> {
        self.edges
            .iter()
            .position(|e| f != g && e.end_at(v).is_some() && e.has_face(f) && e.has_face(g))
    }

    /// The sine of the turn from one face to the other across an edge: positive when the edge is
    /// convex, negative when concave.
    pub(super) fn turn(&self, e: usize) -> Option<f64> {
        let be = &self.edges[e];
        let [(f, of), (g, _)] = be.faces[..] else {
            return None;
        };
        let t = 0.5 * (be.range[0] + be.range[1]);
        let d = be.curve.d1(t).ok()?;
        let n = |f: usize| {
            let s = &self.supports[f];
            let (u, v) =
                project_pnt_on_surface(&s.surf, Some(&s.face), Some(&be.edge), Some(t), &d.p)?;
            s.normal(u, v)
        };
        let tan = mul(
            unit(from_vec(&d.d1))?,
            if of == Orientation::Forward {
                1.0
            } else {
                -1.0
            },
        );
        Some(dot(cross(n(f)?, n(g)?), tan))
    }

    /// Whether `faces` have one normal at the vertex.
    fn fades(&self, faces: &[usize], v: &Vertex) -> bool {
        let p = from_pnt(&brep_tool::pnt(v));
        let normal = |f: usize| {
            let (u, v) = self.supports[f].project(p)?;
            self.supports[f].normal(u, v)
        };
        let Some(all) = faces.iter().map(|&f| normal(f)).collect::<Option<Vec<_>>>() else {
            return false;
        };
        all.iter().all(|&n| dist(n, all[0]) < 1e-4)
    }

    /// Whether two of the edges meet at the vertex at an angle and one of the faces of such edges is
    /// curved.
    pub(super) fn curved_corner(&self, v: usize, edges: &[usize]) -> bool {
        let here: Vec<&BodyEdge> = self
            .at_vertex
            .get(&v)
            .map_or(&[][..], Vec::as_slice)
            .iter()
            .filter(|e| edges.contains(e))
            .map(|&e| &self.edges[e])
            .collect();
        let away = |e: &BodyEdge| e.end_at(v).and_then(|end| e.leaving(end));
        let angled = here.iter().enumerate().any(|(i, a)| {
            here[i + 1..].iter().any(|b| match (away(a), away(b)) {
                (Some(p), Some(q)) => norm(add(p, q)) > 1e-3,
                _ => true,
            })
        });
        let plane = |f: usize| matches!(self.supports[f].surf.as_ref(), Surface::Plane(_));
        angled && here.iter().flat_map(|e| &e.faces).any(|&(f, _)| !plane(f))
    }

    /// What the vertex is to the rounds (`rounds[k]` the edge of round `k`); `None` for a place the
    /// network does not build.
    pub(super) fn spot(&self, v: usize, rounds: &[usize]) -> Option<Spot> {
        let at = self.at_vertex.get(&v)?;
        let mut here: Vec<(usize, usize)> = Vec::new();
        let mut others: Vec<usize> = Vec::new();
        for &e in at {
            let be = &self.edges[e];
            if be.vertex[0].as_shape().is_same(be.vertex[1].as_shape()) {
                return None;
            }
            match rounds.iter().position(|&r| r == e) {
                Some(k) => here.push((k, be.end_at(v)?)),
                None => others.push(e),
            }
        }
        let edge = |k: usize| &self.edges[rounds[k]];
        let common = |a: &BodyEdge, b: &BodyEdge| -> Option<usize> {
            let mut c = a.faces.iter().map(|f| f.0).filter(|&f| b.has_face(f));
            let f = c.next()?;
            c.next().is_none().then_some(f)
        };
        // The one face of an edge both of whose sides are on it.
        let seam_of = |e: usize| match self.edges[e].faces[..] {
            [(f, _)] => Some(f),
            _ => None,
        };
        // Where several rounds end in one point it takes no more than that all faces there are tangent.
        if let &[(k, end), _, ..] = &here[..] {
            let faces: Vec<usize> = at.iter().flat_map(|&e| &self.edges[e].faces).map(|f| f.0).collect();
            let creases = here.iter().all(|&(k, _)| edge(k).faces.len() == 2);
            // Along an edge whose faces are tangent all the way there is no crease to end.
            let plain = others.iter().all(|&e| self.edges[e].faces.len() == 2);
            if creases && plain && self.fades(&faces, &edge(k).vertex[end]) {
                return Some(Spot::Fade { rounds: here, sides: others });
            }
        }
        match (&here[..], others.len()) {
            (&[(k, end)], 2) => {
                let e = edge(k);
                let [(f0, _), (f1, _)] = e.faces[..] else {
                    return None;
                };
                let mut sides = [others[0], others[1]];
                if !self.edges[sides[0]].has_face(f0) {
                    sides.swap(0, 1);
                }
                let wall = common(&self.edges[sides[0]], &self.edges[sides[1]])?;
                let ok = self.edges[sides[0]].has_face(f0)
                    && self.edges[sides[1]].has_face(f1)
                    && wall != f0
                    && wall != f1;
                let round = (k, end);
                ok.then(|| {
                    if self.fades(&[f0, f1, wall], &e.vertex[end]) {
                        Spot::Fade { rounds: vec![round], sides: sides.to_vec() }
                    } else {
                        Spot::End { round, sides, wall }
                    }
                })
            }
            (&[a, b], _) => {
                let (da, db) = (edge(a.0).leaving(a.1)?, edge(b.0).leaving(b.1)?);
                // An intersection curve's direction is not known better than this at its ends.
                if norm(add(da, db)) < 1e-4 {
                    return Some(Spot::Joint {
                        rounds: [a, b],
                        others,
                    });
                }
                let common = common(edge(a.0), edge(b.0))?;
                let seam = others
                    .iter()
                    .position(|&e| seam_of(e) == Some(common))
                    .map(|i| others.remove(i));
                let &[crease_index] = &others[..] else {
                    return None;
                };
                let crease = &self.edges[crease_index];
                let ok = crease.faces.len() == 2
                    && !crease.has_face(common)
                    && crease
                        .faces
                        .iter()
                        .all(|&(f, _)| edge(a.0).has_face(f) || edge(b.0).has_face(f))
                    && self.turn(crease_index)?.abs() > 1e-3;
                ok.then_some(Spot::Two {
                    rounds: [a, b],
                    common,
                    crease: crease_index,
                    seam,
                })
            }
            (&[a, b, c], 0 | 1) => {
                let f = [
                    common(edge(a.0), edge(b.0))?,
                    common(edge(b.0), edge(c.0))?,
                    common(edge(c.0), edge(a.0))?,
                ];
                let seam = others.first().copied();
                let ok = f[0] != f[1]
                    && f[1] != f[2]
                    && f[2] != f[0]
                    && seam.is_none_or(|e| seam_of(e).is_some_and(|g| f.contains(&g)));
                ok.then_some(Spot::Three {
                    rounds: [a, b, c],
                    seam,
                })
            }
            _ => None,
        }
    }
}
