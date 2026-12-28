// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Rounds that run over an earlier, narrower round across their way.
//!
//! Where an edge was rounded before and the chain now to be rounded runs on over that round's end
//! with a wider ball, the ball cannot follow the round: it stands still over it, touching the faces
//! on both sides, and leaves a piece of the old round standing. The two orders of rounding should
//! give one part. So the earlier round is taken back to its sharp edge, the wider rounds are made,
//! and the earlier one is made again: it now runs on along the crease of the wider ones until it
//! dies out where they meet flush.

use occt_bop::brepalgoapi::Defeaturing;
use occt_geom::{GeomCurve, GeomSurface, Surface};
use occt_gp::Pnt;
use occt_shapeupgrade::UnifySameDomain;
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{top_exp, Edge, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, Shape, ShapeEnum};

use crate::chfi3d::chain::expand_fillet_chains;
use crate::chfi3d::general_builder::shape_volume;
use crate::chfi3d::rolling_ball::{project_pnt_on_curve_range, project_pnt_on_surface};
use crate::chfi3d::solid_builder::{build_without_placements, FilletEdgeSpec, FilletHistory};
use crate::chfi3d::spline_blends::history_by_place;
use crate::error::{Error, Result};

/// A round across the way, with the faces at its two sides.
struct Across {
    face: Shape,
    r: f64,
    sides: [Shape; 2],
}

fn no(why: &'static str) -> Error {
    Error::NotImplemented(why)
}

type Around = IndexedDataMapOfShapeListOfShape;

fn faces_around(s: &Shape) -> Around {
    let mut m = Around::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut m);
    m
}

/// The radius of the ball that may have made a face.
fn ball_of(face: &Shape) -> Option<f64> {
    match brep_tool::surface(&to_face(face).ok()?).0?.as_ref() {
        Surface::Cylinder(c) => Some(c.radius()),
        Surface::Torus(t) => Some(t.minor_radius()),
        _ => None,
    }
}

fn ends(e: &Edge) -> [Shape; 2] {
    let (a, b) = top_exp::vertices(e, false);
    [a.as_shape().clone(), b.as_shape().clone()]
}

/// The narrower round that `edge` runs over from side to side, both its neighbours in `chain`.
fn across(around: &Around, chain: &[FilletEdgeSpec], spec: &FilletEdgeSpec) -> Option<Across> {
    let [f, g] = &around.seek(spec.edge.as_shape())?[..] else { return None };
    let in_chain = |e: &Shape| chain.iter().any(|s| s.edge.as_shape().is_same(e));
    [(f, g), (g, f)].into_iter().find_map(|(face, wall)| {
        let r = ball_of(face).filter(|&r| r < spec.r1)?;
        let side = |v: &Shape| -> Option<Shape> {
            let mut beside = None;
            for i in 1..=around.extent() {
                let e = around.find_key(i);
                if e.is_same(spec.edge.as_shape()) || !ends(&to_edge(e).ok()?).iter().any(|w| w.is_same(v)) {
                    continue;
                }
                let on = around.find_from_index(i);
                if in_chain(e) {
                    if !on.iter().any(|x| x.is_same(wall)) {
                        return None;
                    }
                } else if on.iter().any(|x| x.is_same(face)) {
                    beside = on.iter().find(|x| !x.is_same(face)).cloned();
                }
            }
            beside
        };
        let [a, b] = ends(&spec.edge);
        let sides = [side(&a)?, side(&b)?];
        (!sides[0].is_same(&sides[1])).then(|| Across { face: face.clone(), r, sides })
    })
}

/// The faces of `solid` on whose surface the whole of the face `f` lies.
fn on_its_surface(solid: &Shape, f: &Shape) -> Vec<Shape> {
    let mut edges = IndexedMapOfShape::new();
    top_exp::map_shapes(f, ShapeEnum::Edge, &mut edges);
    let mut marks: Vec<Pnt> = vec![];
    for i in 1..=edges.extent() {
        let Ok(e) = to_edge(edges.find_key(i)) else { continue };
        if let Ok((Some(c), a, b)) = brep_tool::curve_transformed(&e) {
            marks.extend([0.2, 0.5, 0.9].iter().filter_map(|k| c.d0(a + k * (b - a)).ok()));
        }
    }
    let holds = |g: &Shape| {
        let Some(s) = to_face(g).ok().and_then(|g| brep_tool::surface(&g).0) else { return false };
        let off = |p: &Pnt| {
            let (u, v) = project_pnt_on_surface(&s, None, None, None, p)?;
            Some(s.d0(u, v).ok()?.distance(p))
        };
        marks.iter().all(|p| off(p).is_some_and(|d| d < 1e-6))
    };
    let mut faces = IndexedMapOfShape::new();
    top_exp::map_shapes(solid, ShapeEnum::Face, &mut faces);
    (1..=faces.extent()).map(|i| faces.find_key(i)).filter(|g| !marks.is_empty() && holds(g)).cloned().collect()
}

fn middle(e: &Edge) -> Option<Pnt> {
    let (c, t, u) = brep_tool::curve_transformed(e).ok()?;
    c?.d0(0.5 * (t + u)).ok()
}

fn passes(e: &Edge, p: &Pnt) -> bool {
    let Ok((Some(c), t, u)) = brep_tool::curve_transformed(e) else { return false };
    project_pnt_on_curve_range(c.as_ref(), t, u, p).is_some_and(|(_, d)| d < 1e-6)
}

/// The edges between two faces.
fn between(solid: &Shape, a: &[Shape], b: &[Shape]) -> Vec<Edge> {
    let around = faces_around(solid);
    let has = |on: &[Shape], fs: &[Shape]| on.iter().any(|x| fs.iter().any(|f| f.is_same(x)));
    let all = (1..=around.extent()).filter(|&i| {
        let on = around.find_from_index(i);
        has(on, a) && has(on, b)
    });
    all.filter_map(|i| to_edge(around.find_key(i)).ok()).collect()
}

/// Makes the rounds of `specs` before the narrower ones they run over.
pub(crate) fn with_earlier_rounds_last(
    input: &Shape,
    specs: &[FilletEdgeSpec],
    build: impl Fn(&Shape, &[FilletEdgeSpec]) -> Result<(Shape, FilletHistory)>,
) -> Result<(Shape, FilletHistory)> {
    if specs.iter().any(|s| s.variable || s.section.is_some()) {
        return Err(no("rounds of another kind over an earlier one"));
    }
    build_without_placements(input, specs, |input, specs| {
        let around = faces_around(input);
        let mut found: Vec<Across> = vec![];
        for s in specs {
            if let Some(a) = across(&around, specs, s) {
                if !found.iter().any(|f| f.face.is_same(&a.face)) {
                    found.push(a);
                }
            }
        }
        if found.is_empty() {
            return Err(no("no earlier round across the way"));
        }
        let mut back = Defeaturing::new();
        back.set_shape(input.clone());
        back.add_faces_to_remove(found.iter().map(|f| f.face.clone()));
        back.track_history(true);
        back.build();
        if back.has_errors() || back.shape().is_null() {
            return Err(Error::NotDone("an earlier round could not be taken back"));
        }
        // It comes in pieces, cut along the faces of the removed round carried on.
        let mut old = IndexedMapOfShape::new();
        top_exp::map_shapes(input, ShapeEnum::Edge, &mut old);
        let old: Vec<Edge> = (1..=old.extent()).filter_map(|i| to_edge(old.find_key(i)).ok()).collect();
        let mut join = UnifySameDomain::from_shape(back.shape().clone(), true, true, false);
        let mut pieces = IndexedMapOfShape::new();
        top_exp::map_shapes(back.shape(), ShapeEnum::Edge, &mut pieces);
        for i in 1..=pieces.extent() {
            let e = to_edge(pieces.find_key(i))?;
            if middle(&e).is_some_and(|m| old.iter().any(|o| passes(o, &m))) {
                join.keep_shape(e.as_shape());
            }
        }
        join.build();
        let sharp = join.shape().clone();
        let joined = join.history().ok_or(Error::Construction("faces joined without a history"))?;
        let mut held = IndexedMapOfShape::new();
        top_exp::map_shapes_all(&sharp, &mut held, false, true);
        let now = |s: &Shape| -> Vec<Shape> {
            let new = back.modified(s);
            let first = if new.is_empty() { vec![s.clone()] } else { new.to_vec() };
            let mut out: Vec<Shape> = vec![];
            for f in &first {
                let mut own = if held.contains(f) { vec![f.clone()] } else { joined.modified(f).to_vec() };
                if own.is_empty() {
                    // A face of which only edges were joined is made anew, which the history leaves out.
                    own = on_its_surface(&sharp, f);
                }
                for f in own {
                    if !out.iter().any(|o| o.is_same(&f)) {
                        out.push(f);
                    }
                }
            }
            out
        };
        let gone = || Error::NotDone("an earlier round could not be taken back");
        // The chain without its way over the rounds, which are no more.
        let mut wide = vec![];
        for s in specs {
            let on = around.seek(s.edge.as_shape()).ok_or_else(gone)?;
            if on.iter().any(|f| found.iter().any(|a| a.face.is_same(f))) {
                continue;
            }
            // An edge that was carried on is known by its faces, and by its middle.
            let [f, g] = &on[..] else { return Err(gone()) };
            let middle = middle(&s.edge).ok_or_else(gone)?;
            let mut new = between(&sharp, &now(f), &now(g));
            new.retain(|e| passes(e, &middle));
            let [new] = &new[..] else { return Err(gone()) };
            wide.push(FilletEdgeSpec { edge: new.clone(), ..s.clone() });
        }
        let sides: Vec<[Vec<Shape>; 2]> = found.iter().map(|f| f.sides.each_ref().map(&now)).collect();
        // A face only shaped like a round is part of the design: rounding the sharp solid has to give
        // the part back as it came.
        let mut again = vec![];
        for (f, [a, b]) in found.iter().zip(&sides) {
            let edges = between(&sharp, a, b);
            if edges.is_empty() {
                return Err(gone());
            }
            let like = |edge| FilletEdgeSpec { edge, r1: f.r, r2: f.r, ..specs[0].clone() };
            again.extend(edges.into_iter().map(like));
        }
        let (before, _) = build(&sharp, &expand_fillet_chains(&sharp, &again)?)?;
        let (was, is) = (shape_volume(input), shape_volume(&before));
        if was <= 0.0 || (was - is).abs() > 1e-9 * was {
            return Err(no("a face shaped like a round that is none"));
        }
        let (mut solid, history) = build(&sharp, &expand_fillet_chains(&sharp, &wide)?)?;
        let after = |history: &FilletHistory, solid: &Shape, faces: &[Shape]| -> Vec<Shape> {
            let mut held = IndexedMapOfShape::new();
            top_exp::map_shapes(solid, ShapeEnum::Face, &mut held);
            let to = |f: &Shape| if held.contains(f) { vec![f.clone()] } else { history.get_modified(f).to_vec() };
            faces.iter().flat_map(to).collect()
        };
        let mut sides: Vec<[Vec<Shape>; 2]> =
            sides.iter().map(|s| s.each_ref().map(|f| after(&history, &solid, f))).collect();
        for i in 0..found.len() {
            let like = &specs[0];
            let again: Vec<FilletEdgeSpec> = between(&solid, &sides[i][0], &sides[i][1])
                .into_iter()
                .map(|edge| FilletEdgeSpec { edge, r1: found[i].r, r2: found[i].r, ..like.clone() })
                .collect();
            if again.is_empty() {
                return Err(Error::NotDone("an earlier round has no edge after the wider ones"));
            }
            let (next, history) = build(&solid, &expand_fillet_chains(&solid, &again)?)?;
            for s in &mut sides {
                *s = s.each_ref().map(|f| after(&history, &next, f));
            }
            solid = next;
        }
        let edges: Vec<&Edge> = specs.iter().map(|s| &s.edge).collect();
        let history = history_by_place(input, &edges, &solid)?;
        Ok((solid, history))
    })
}
