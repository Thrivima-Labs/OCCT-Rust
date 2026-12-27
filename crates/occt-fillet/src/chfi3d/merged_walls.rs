// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Joining a flat wall that is in pieces where a blend runs into it.
//!
//! Boxes fused side by side leave their flush sides as faces of their own, with an edge between them that
//! can end where an edge to be blended does. The blend's end then lies on two or three faces in one plane,
//! and the corner has more edges than it has. Such faces are one face before the blend is built.

use occt_brepbuilder2::modifier::Copy;
use occt_geom::Surface;
use occt_gp::Vec3;
use occt_shapeupgrade::UnifySameDomain;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{Edge, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, Orientation, Shape, ShapeEnum};

use crate::chfi3d::solid_builder::{build_without_placements, FilletHistory, OnSubShapes};
use crate::chfi3d::sphere_grid::of_the_old;
use crate::error::{Error, Result};

/// The plane of a face as its outward normal and the distance from the origin.
fn plane(face: &Shape) -> Option<(Vec3, f64)> {
    let face = to_face(face).ok()?;
    let (Some(s), at) = brep_tool::surface(&face) else { return None };
    let Surface::Plane(p) = s.as_ref() else { return None };
    if !at.is_identity() {
        return None;
    }
    let sign = if p.position().direct() == (face.orientation() == Orientation::Forward) { 1. } else { -1. };
    let n = Vec3::from_dir(p.position().direction()).scaled(sign);
    let o = p.location();
    Some((n, n.x() * o.x() + n.y() * o.y() + n.z() * o.z()))
}

fn flush(a: &Shape, b: &Shape) -> bool {
    let (Some((n, d)), Some((m, e))) = (plane(a), plane(b)) else { return false };
    n.crossed(&m).magnitude() < 1e-9 && n.dot(&m) > 0. && (d - e).abs() < 1e-7
}

/// Runs `build` on the input with the flush pieces of the walls that the edges of `specs` end at joined.
pub(crate) fn with_merged_walls<S: OnSubShapes>(
    input: &Shape,
    specs: &[S],
    edges: impl Fn(&S) -> Edge,
    build: impl Fn(&Shape, &[S]) -> Result<(Shape, FilletHistory)>,
) -> Result<(Shape, FilletHistory)> {
    build_without_placements(input, specs, |input, specs| {
        let chosen: Vec<Edge> = specs.iter().map(&edges).collect();
        let mut faces = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut faces);
        let seam_between = |i: usize| match &faces.find_from_index(i)[..] {
            [a, b] if !a.is_same(b) && flush(a, b) => Some([a.clone(), b.clone()]),
            _ => None,
        };
        let ends: Vec<Shape> = chosen
            .iter()
            .flat_map(|e| {
                let (a, b) = top_exp::vertices(e, false);
                [a.as_shape().clone(), b.as_shape().clone()]
            })
            .collect();
        let mut walls: Vec<Shape> = vec![];
        for i in 1..=faces.extent() {
            let Ok(e) = to_edge(faces.find_key(i)) else { continue };
            let (a, b) = top_exp::vertices(&e, false);
            if ends.iter().any(|v| v.is_same(a.as_shape()) || v.is_same(b.as_shape())) {
                walls.extend(seam_between(i).into_iter().flatten());
            }
        }
        if walls.is_empty() {
            return Err(Error::NotImplemented("no wall in pieces where a blend ends"));
        }
        // Joined on a copy of its own, as the edges that stay get their curve on the joined wall.
        let copier = Copy::new(input, true).map_err(|e| Error::Message(e.to_string()))?;
        let copied = |s: &Shape| copier.modified_shape(s).map_err(|e| Error::Message(e.to_string()));
        let own = copier.shape().map_err(|e| Error::Message(e.to_string()))?.clone();
        let mut join = UnifySameDomain::from_shape(own, false, true, false);
        join.set_safe_input_mode(false);
        let of_walls = |s: &Shape| walls.iter().any(|w| w.is_same(s));
        for i in 1..=faces.extent() {
            if !seam_between(i).is_some_and(|f| f.iter().all(of_walls)) {
                join.keep_shape(&copied(faces.find_key(i))?);
            }
        }
        join.build();
        let joined = join.shape().clone();
        let history = join.history().ok_or(Error::Construction("walls joined without a history"))?;
        let mut all = IndexedMapOfShape::new();
        top_exp::map_shapes_all(input, &mut all, false, true);
        let mut now = IndexedMapOfShape::new();
        top_exp::map_shapes_all(&joined, &mut now, false, true);
        let mut pairs: Vec<(Shape, Shape)> = vec![];
        for i in 1..=all.extent() {
            let old = all.find_key(i);
            if matches!(old.shape_type(), ShapeEnum::Edge | ShapeEnum::Face) {
                let own = copied(old)?;
                let new = if now.contains(&own) { Some(own) } else { history.modified(&own).first().cloned() };
                pairs.extend(new.map(|new| (old.clone(), new)));
            }
        }
        let copy = |s: &Shape| {
            let found = pairs.iter().find(|(old, _)| old.is_same(s));
            Ok(found.map_or(s.clone(), |(_, new)| new.oriented(s.orientation())))
        };
        let specs = specs.iter().map(|s| s.on(&copy)).collect::<Result<Vec<_>>>()?;
        if specs.iter().any(|s| !now.contains(edges(s).as_shape())) {
            return Err(Error::NoSuchObject("an edge to blend was lost with the walls"));
        }
        let (result, found) = build(&joined, &specs)?;
        Ok((result.clone(), of_the_old(&pairs, &result, found)))
    })
}
