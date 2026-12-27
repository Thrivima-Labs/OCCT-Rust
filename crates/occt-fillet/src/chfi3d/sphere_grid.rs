// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Turning a sphere's grid away from an edge that is to be blended.
//!
//! Where a sphere has its poles and its seam is a matter of how it was made, not of its shape. But an edge
//! that passes a pole or ends on the seam is hard to blend: beside the pole its curve in the sphere's
//! coordinates runs wild, and the blend has to cut the seam or swallow the pole. So a face on a sphere is
//! given a sphere of its own whose poles and seam lie as far from the face's edges as they can.

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_brepbuilder::MakeFace;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d};
use occt_geom::{Curve, GeomCurve, HSurface, SphericalSurface, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Pnt2d, Vec3};
use occt_inttools::Context;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{Builder as BRepBuilder, Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, Orientation, Shape, ShapeEnum, Vertex};

use crate::chfi3d::rim_loop::{edges_of, hermite, plane_normal, same, to_solid_like, with_edges};
use crate::chfi3d::solid_builder::{build_without_placements, FilletHistory, OnSubShapes};
use crate::error::{Error, Result};

const TOL: f64 = 1e-7;
/// How far, as an angle, a curve in the sphere's coordinates may stray from its edge.
const FIT: f64 = 1e-9;

fn no(why: &'static str) -> Error {
    Error::NotImplemented(why)
}

/// Runs `build` on the input with the grids of its spheres turned away from the edges of `specs`.
pub(crate) fn with_turned_grids<S: OnSubShapes>(
    input: &Shape,
    specs: &[S],
    edges: impl Fn(&S) -> Edge,
    build: impl Fn(&Shape, &[S]) -> Result<(Shape, FilletHistory)>,
) -> Result<(Shape, FilletHistory)> {
    build_without_placements(input, specs, |input, specs| {
        let chosen: Vec<Edge> = specs.iter().map(&edges).collect();
        let turned = turn(input, &chosen)?;
        let copy = |s: &Shape| {
            let found = turned.pairs.iter().find(|(old, _)| old.is_same(s));
            Ok(found.map_or(s.clone(), |(_, new)| new.oriented(s.orientation())))
        };
        let specs = specs.iter().map(|s| s.on(&copy)).collect::<Result<Vec<_>>>()?;
        let (result, mut found) = build(&turned.shape, &specs)?;
        found = of_the_old(&turned.pairs, &result, found);
        Ok((result, found))
    })
}

/// The history of a blend on a shape in which the first of each pair was replaced by the second before,
/// told of the shape as it was.
pub(crate) fn of_the_old(pairs: &[(Shape, Shape)], result: &Shape, mut found: FilletHistory) -> FilletHistory {
    let mut kept = IndexedMapOfShape::new();
    top_exp::map_shapes_all(result, &mut kept, false, true);
    // Two old edges or faces can have become one.
    let mut history = FilletHistory::default();
    for (old, new) in pairs {
        let (own, key) = (FilletHistory::key(old), FilletHistory::key(new));
        if let Some(list) = found.generated.get(&key) {
            history.generated.insert(own.clone(), list.clone());
        }
        if let Some(list) = found.modified.get(&key) {
            history.modified.insert(own.clone(), list.clone());
        } else if kept.contains(new) {
            history.modified.insert(own.clone(), vec![new.clone()]);
        }
        if found.deleted.contains(&key) {
            history.deleted.insert(own);
        }
    }
    for (_, new) in pairs {
        let key = FilletHistory::key(new);
        found.generated.remove(&key);
        found.modified.remove(&key);
        found.deleted.remove(&key);
    }
    found.generated.extend(history.generated);
    found.modified.extend(history.modified);
    found.deleted.extend(history.deleted);
    found
}

struct Turned {
    shape: Shape,
    /// The edges and faces that were made anew, each with its old one.
    pairs: Vec<(Shape, Shape)>,
}

fn turn(input: &Shape, chosen: &[Edge]) -> Result<Turned> {
    let mut faces: Vec<Face> = vec![];
    let mut x = Explorer::find(input, ShapeEnum::Face);
    while x.more() {
        faces.push(to_face(x.current())?);
        x.next();
    }
    let mut new_edges: Vec<Renewed> = vec![];
    let mut around = Around { chosen, faces: IndexedDataMapOfShapeListOfShape::new(), edges: IndexedDataMapOfShapeListOfShape::new() };
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut around.faces);
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Vertex, ShapeEnum::Edge, &mut around.edges);
    // A boolean leaves a sphere in pieces where its seam crosses the face; they become one again.
    let mut spheres: Vec<(Vec<Face>, Face)> = vec![];
    for face in &faces {
        let is_new = !spheres.iter().any(|(old, _)| old.iter().any(|o| o.as_shape().is_same(face.as_shape())));
        if is_new && edges_of(face.as_shape()).iter().any(|e| chosen.iter().any(|c| same(c, e))) {
            let pieces = pieces_of(face, &faces);
            if let Some(new) = turn_face(&pieces, &around, &mut new_edges)? {
                spheres.push((pieces, new));
            }
        }
    }
    if spheres.is_empty() {
        return Err(no("no sphere whose grid could be turned away from the edges"));
    }
    let replace: Vec<(Edge, Vec<Edge>)> = new_edges.iter().map(|r| (r.old.clone(), if r.second { vec![] } else { vec![r.new.clone()] })).collect();
    let mut changed: Vec<(Face, Face)> = vec![];
    let mut gone: Vec<Face> = vec![];
    for face in &faces {
        let turned = spheres.iter().find(|(old, _)| old.iter().any(|o| o.as_shape().is_same(face.as_shape())));
        if turned.is_some_and(|(old, _)| !old[0].as_shape().is_same(face.as_shape())) {
            gone.push(face.clone());
            continue;
        }
        let now = turned.map_or(face, |(_, new)| new);
        // Two turned spheres can share an edge.
        if edges_of(now.as_shape()).iter().any(|e| new_edges.iter().any(|r| same(&r.old, e))) {
            changed.push((face.clone(), with_edges(now, &replace)?));
        } else if turned.is_some() {
            changed.push((face.clone(), now.clone()));
        }
    }
    let shape = to_solid_like(input, &changed, &faces[0], &[], &gone)?;
    for (old, _) in &spheres {
        let now = changed.iter().find(|(o, _)| o.as_shape().is_same(old[0].as_shape())).map(|(_, n)| n.clone());
        for (piece, now) in old[1..].iter().zip(now.into_iter().cycle()) {
            changed.push((piece.clone(), now));
        }
    }
    let edges = new_edges.iter().map(|r| (r.old.as_shape().clone(), r.new.as_shape().clone()));
    let pairs = edges.chain(changed.iter().map(|(o, n)| (o.as_shape().clone(), n.as_shape().clone()))).collect();
    Ok(Turned { shape, pairs })
}

/// An edge made anew.
struct Renewed {
    old: Edge,
    /// Turned as it runs along the old one.
    new: Edge,
    /// Whether it is also the edge before the old one, which it stands for in a wire.
    second: bool,
}

/// What lies around the edges to blend.
struct Around<'a> {
    chosen: &'a [Edge],
    /// The faces of each edge and the edges of each vertex.
    faces: IndexedDataMapOfShapeListOfShape,
    edges: IndexedDataMapOfShapeListOfShape,
}

impl Around<'_> {
    /// The circle that `f` goes on along from `e`, where nothing but `gone` keeps the two apart: its
    /// parameters from the start of `e` to the end of `f`, as `e` runs.
    fn one_arc(&self, e: &Edge, f: &Edge, gone: &[Edge]) -> Option<f64> {
        if [e, f].iter().any(|x| self.chosen.iter().any(|c| same(c, x))) || same(e, f) {
            return None;
        }
        let v = top_exp::last_vertex(e, true);
        let others = self.edges.find_from_index(self.edges.find_index(v.as_shape()));
        if others.iter().any(|o| ![e, f].iter().any(|x| x.as_shape().is_same(o)) && !gone.iter().any(|g| g.as_shape().is_same(o))) {
            return None;
        }
        let far = |x: &Edge| self.faces.find_from_index(self.faces.find_index(x.as_shape()));
        // Beside the sphere both have the same plane, where an edge needs no curve of its own.
        let plane = |s: &Shape| to_face(s).is_ok_and(|s| plane_normal(&s).is_some());
        if !far(e).iter().any(|a| plane(a) && far(f).iter().any(|b| b.is_same(a))) || far(e).len() != 2 || far(f).len() != 2 {
            return None;
        }
        let ((Some(c), at, a, b), (Some(d), to, p, q)) = (brep_tool::curve(e), brep_tool::curve(f)) else { return None };
        let (Curve::Circle(c), Curve::Circle(d)) = (c.as_ref(), d.as_ref()) else { return None };
        let square = |k: &occt_geom::Circle| Vec3::from_dir(&k.position().direction());
        let apart = c.position().location().distance(&d.position().location()) + (c.radius() - d.radius()).abs() + c.radius() * square(c).crossed(&square(d)).magnitude();
        let whole = b - a + q - p;
        (at.is_identity() && to.is_identity() && apart < 1e-9 * (1. + c.radius()) && whole < TAU - 1e-3).then_some(q - p)
    }
}

/// The sphere a face lies on, by its centre and radius.
fn sphere_of(face: &Face) -> Option<(Pnt, f64)> {
    match brep_tool::surface(face) {
        (Some(s), at) if at.is_identity() => match s.as_ref() {
            Surface::Sphere(s) => Some((s.position().location().clone(), s.radius())),
            _ => None,
        },
        _ => None,
    }
}

/// The face, and those that go on from it across an edge on the same side of the same sphere.
fn pieces_of(face: &Face, faces: &[Face]) -> Vec<Face> {
    let mut pieces = vec![face.clone()];
    let Some((centre, radius)) = sphere_of(face) else { return pieces };
    let mut at = 0;
    while at < pieces.len() {
        let edges = edges_of(pieces[at].as_shape());
        for f in faces {
            let alike = sphere_of(f).is_some_and(|(c, r)| c.distance(&centre) < 1e-9 && (r - radius).abs() < 1e-9)
                && f.as_shape().orientation() == face.as_shape().orientation();
            if alike
                && !pieces.iter().any(|p| p.as_shape().is_same(f.as_shape()))
                && edges_of(f.as_shape()).iter().any(|e| !brep_tool::degenerated(e) && edges.iter().any(|o| same(o, e)))
            {
                pieces.push(f.clone());
            }
        }
        at += 1;
    }
    pieces
}

/// The faces, pieces of one sphere, as one face on a sphere of its own, or `None` where they lie on no
/// sphere or no grid is good enough. An edge gets a copy in `edges` that knows the new sphere too; the
/// face still has the old ones.
fn turn_face(pieces: &[Face], around: &Around, edges: &mut Vec<Renewed>) -> Result<Option<Face>> {
    let face = &pieces[0];
    let (Some(old), at) = brep_tool::surface(face) else { return Ok(None) };
    let Surface::Sphere(sphere) = old.as_ref() else { return Ok(None) };
    if !at.is_identity() {
        return Ok(None);
    }
    let (centre, radius) = (sphere.position().location(), sphere.radius());

    // The loops without the seam, the poles' edges and what parts the pieces.
    let all: Vec<Edge> = pieces.iter().flat_map(|f| edges_of(f.as_shape())).collect();
    let real = |e: &Edge| !brep_tool::degenerated(e) && all.iter().filter(|o| same(o, e)).count() == 1;
    let bound: Vec<Edge> = all.iter().filter(|e| real(e)).cloned().collect();
    let dropped: Vec<Edge> = all.iter().filter(|e| !real(e)).cloned().collect();
    if bound.is_empty() || bound.iter().any(|e| !matches!(e.as_shape().orientation(), Orientation::Forward | Orientation::Reversed)) {
        return Ok(None);
    }
    let mut outline: Vec<Vec3> = vec![];
    for e in &bound {
        let (Some(c), at, a, b) = brep_tool::curve(e) else { return Ok(None) };
        if !at.is_identity() {
            return Ok(None);
        }
        for i in 0..=24 {
            outline.push(Vec3::from_points(&centre, &c.d0(a + (b - a) * i as f64 / 24.)?).normalized()?);
        }
    }

    let Some((frame, whole)) = best_grid(pieces, &centre, radius, &outline)? else { return Ok(None) };
    let surface: HSurface = Arc::new(Surface::Sphere(SphericalSurface::new(frame.clone(), radius)?));
    let b = BRepBuilder;
    // The whole sphere with its seam and poles, or a bare face where they lie outside it.
    let new = if whole { MakeFace::surface(&surface, TOL)?.face_result()?.clone() } else { b.make_face(Some(surface), TOL) };
    let new = to_face(&new.as_shape().oriented(Orientation::Forward))?;
    for ring in rings(&bound)? {
        let wire = b.make_wire();
        for own in renew(&ring, around, &dropped, edges)? {
            b.update_edge_pcurve_face(&own, Some(on_grid(&own, &frame)?), &new, brep_tool::tolerance_edge(&own))?;
            b.add(wire.as_shape(), own.as_shape())?;
        }
        wire.as_shape().set_closed(true);
        b.add(new.as_shape(), wire.as_shape())?;
    }
    Ok(Some(to_face(&new.as_shape().oriented(face.as_shape().orientation()))?))
}

/// The ring's edges made anew, as they run in it, with those that only a seam kept apart as one.
fn renew(ring: &[Edge], around: &Around, gone: &[Edge], edges: &mut Vec<Renewed>) -> Result<Vec<Edge>> {
    let b = BRepBuilder;
    let n = ring.len();
    let known = |edges: &[Renewed], e: &Edge| edges.iter().position(|r| same(&r.old, e));
    let mut joins: Vec<Option<f64>> = (0..n).map(|i| if n > 1 { around.one_arc(&ring[i], &ring[(i + 1) % n], gone) } else { None }).collect();
    if joins.iter().all(|j| j.is_some()) {
        joins[n - 1] = None;
    }
    // From an edge that nothing leads on to.
    let first = (0..n).find(|&i| joins[(i + n - 1) % n].is_none()).unwrap_or(0);
    let mut out: Vec<Edge> = vec![];
    let mut i = 0;
    while i < n {
        let at = (first + i) % n;
        let e = &ring[at];
        let mut last = i;
        let mut more = 0.;
        while let Some(m) = joins[(first + last) % n] {
            more += m;
            last += 1;
        }
        let run: Vec<&Edge> = (i..=last).map(|k| &ring[(first + k) % n]).collect();
        i = last + 1;
        if run.iter().all(|e| known(edges, e).is_none()) {
            let (_, _, t0, t1) = brep_tool::curve(e);
            let forward = e.as_shape().orientation() == Orientation::Forward;
            let own = to_edge(&e.as_shape().empty_copied().oriented(Orientation::Forward))?;
            let (start, stop) = (top_exp::first_vertex(e, true), top_exp::last_vertex(run[run.len() - 1], true));
            let (range, ends) = if forward { ([t0, t1 + more], [start, stop]) } else { ([t0 - more, t1], [stop, start]) };
            if run.len() > 1 {
                // Without the old edge's curves on the plane beside it, which may end where it did.
                let (Some(c), ..) = brep_tool::curve(e) else { return Err(no("an edge without a curve")) };
                let own = b.make_edge(Some(c), brep_tool::tolerance_edge(e));
                b.range(&own, range[0], range[1], false)?;
                add_ends(&own, &ends)?;
                push(edges, &run, &own, forward)?;
            } else {
                add_ends(&own, &ends)?;
                push(edges, &run, &own, forward)?;
            }
        }
        for e in run {
            let at = known(edges, e).ok_or(no("a sphere's edges that do not match its neighbour's"))?;
            if !edges[at].second {
                out.push(to_edge(&edges[at].new.as_shape().composed(e.as_shape().orientation()))?);
            }
        }
    }
    Ok(out)
}

fn add_ends(edge: &Edge, ends: &[Vertex; 2]) -> Result<()> {
    for (v, o) in ends.iter().zip([Orientation::Forward, Orientation::Reversed]) {
        BRepBuilder.add(edge.as_shape(), &v.as_shape().oriented(o))?;
    }
    Ok(())
}

/// Keeps `own` for the edges of the run; it runs along the first of them, `forward` in the ring.
fn push(edges: &mut Vec<Renewed>, run: &[&Edge], own: &Edge, forward: bool) -> Result<()> {
    for (k, e) in run.iter().enumerate() {
        let along = (e.as_shape().orientation() == Orientation::Forward) == forward;
        let new = to_edge(&own.as_shape().oriented(if along { Orientation::Forward } else { Orientation::Reversed }))?;
        edges.push(Renewed { old: (*e).clone(), new, second: k > 0 });
    }
    Ok(())
}

/// The frame whose poles and seam lie farthest from the outline, all in the face or all outside it, and
/// whether they lie in it. `None` where the old grid is as good, or none is good enough.
fn best_grid(pieces: &[Face], centre: &Pnt, radius: f64, outline: &[Vec3]) -> Result<Option<(Ax3, bool)>> {
    const AXES: usize = 200;
    const TURNS: usize = 24;
    let clear = |v: &Vec3| outline.iter().map(|o| o.dot(v)).fold(f64::NEG_INFINITY, f64::max).clamp(-1., 1.).acos();
    let seam = |z: &Vec3, x: &Vec3| -> Vec<Vec3> { (0..=24).map(|i| (-FRAC_PI_2 + PI * i as f64 / 24.).sin_cos()).map(|(s, c)| z.scaled(s).added(&x.scaled(c))).collect() };
    let mut found: Vec<(f64, Vec3, Vec3)> = vec![];
    for i in 0..AXES {
        // Evenly over half the sphere.
        let (h, a) = ((i as f64 + 0.5) / AXES as f64, i as f64 * PI * (3. - 5f64.sqrt()));
        let z = Vec3::new((1. - h * h).sqrt() * a.cos(), (1. - h * h).sqrt() * a.sin(), h);
        let far = clear(&z).min(clear(&z.reversed()));
        if far < 0.05 {
            continue;
        }
        let aside = if z.x().abs() < 0.7 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 1., 0.) };
        let x0 = z.crossed(&aside).normalized()?;
        let y0 = z.crossed(&x0);
        for k in 0..TURNS {
            let (s, c) = (TAU * k as f64 / TURNS as f64).sin_cos();
            let x = x0.scaled(c).added(&y0.scaled(s));
            found.push((seam(&z, &x).iter().map(clear).fold(far, f64::min), z, x));
        }
    }
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut ctx = Context::new();
    for (far, z, x) in found.iter().take(100) {
        if *far < 0.05 {
            break;
        }
        let mut inside = 0;
        let grid = seam(z, x);
        for v in &grid {
            let p = centre.translated(&v.scaled(radius));
            for face in pieces {
                if ctx.is_valid_point_for_face(&p, face, TOL).map_err(|e| Error::Message(e.to_string()))? {
                    inside += 1;
                    break;
                }
            }
        }
        if inside == 0 || inside == grid.len() {
            let axes = Ax2::new(*centre, Dir::from_vec(*z)?, Dir::from_vec(*x)?)?;
            return Ok(Some((Ax3::from_ax2(&axes), inside > 0)));
        }
    }
    Ok(None)
}

/// The edges as closed rings, each edge followed by one that starts where it ends.
fn rings(edges: &[Edge]) -> Result<Vec<Vec<Edge>>> {
    let starts = |e: &Edge| top_exp::first_vertex(e, true);
    let meets = |a: &Vertex, b: &Vertex| a.as_shape().is_same(b.as_shape());
    let mut rest = edges.to_vec();
    let mut out = vec![];
    while let Some(first) = rest.pop() {
        let mut ring = vec![first];
        loop {
            let end = top_exp::last_vertex(&ring[ring.len() - 1], true);
            if meets(&end, &starts(&ring[0])) {
                break;
            }
            let next: Vec<usize> = (0..rest.len()).filter(|&i| meets(&end, &starts(&rest[i]))).collect();
            match next[..] {
                [i] => ring.push(rest.swap_remove(i)),
                _ => return Err(no("the edges of a sphere's face make no single ring")),
            }
        }
        out.push(ring);
    }
    Ok(out)
}

/// An edge in the coordinates of a sphere with the given frame, with the edge's own parameter.
pub(crate) fn on_grid(edge: &Edge, frame: &Ax3) -> Result<Arc<Curve2d>> {
    let (Some(curve), _, t0, t1) = brep_tool::curve(edge) else { return Err(no("an edge without a curve")) };
    let (x, y, z) = (Vec3::from_dir(&frame.x_direction()), Vec3::from_dir(&frame.y_direction()), Vec3::from_dir(&frame.direction()));
    let at = |t: f64| -> Result<([f64; 2], [f64; 2])> {
        let d = curve.d1(t)?;
        let p = Vec3::from_points(&frame.location(), &d.p);
        let ([a, b, c], [da, db, dc]) = ([p.dot(&x), p.dot(&y), p.dot(&z)], [d.d1.dot(&x), d.d1.dot(&y), d.d1.dot(&z)]);
        let (flat, r2) = (a.hypot(b), p.dot(&p));
        let u = b.atan2(a).rem_euclid(TAU);
        let v = c.atan2(flat);
        let d_flat = (a * da + b * db) / flat;
        Ok(([u, v], [(a * db - b * da) / (flat * flat), (flat * dc - c * d_flat) / r2]))
    };
    let mut breaks: Vec<f64> = vec![t0];
    if let Curve::BSpline(c) = curve.as_ref() {
        breaks.extend(c.knots().iter().filter(|&&k| k > t0 + 1e-9 && k < t1 - 1e-9));
    }
    breaks.push(t1);
    loop {
        let on = breaks.iter().map(|&t| at(t)).collect::<Result<Vec<_>>>()?;
        let mut finer = vec![t0];
        for (w, e) in breaks.windows(2).zip(on.windows(2)) {
            let h = w[1] - w[0];
            // The cubic between them against the edge.
            let stray = [0.25, 0.5, 0.75].iter().try_fold(0.0_f64, |worst, &f: &f64| -> Result<f64> {
                let (p, _) = at(w[0] + f * h)?;
                let g = 1. - f;
                let off = |k: usize| {
                    let ((p0, d0), (p1, d1)) = (e[0], e[1]);
                    let q = g * g * (1. + 2. * f) * p0[k] + f * f * (3. - 2. * f) * p1[k] + h * f * g * (g * d0[k] - f * d1[k]);
                    (q - p[k]).abs()
                };
                Ok(worst.max(off(0) * p[1].cos()).max(off(1)))
            })?;
            // Beside a pole the angle turns within a stretch too short for the samples to notice.
            if stray > FIT || (e[1].0[0] - e[0].0[0]).abs() > 0.35 {
                finer.push(0.5 * (w[0] + w[1]));
            }
            finer.push(w[1]);
        }
        if finer.len() == breaks.len() {
            let (p, d): (Vec<_>, Vec<_>) = on.into_iter().unzip();
            let (poles, mults) = hermite(&breaks, &p, &d);
            let poles = poles.iter().map(|q| Pnt2d::new(q[0], q[1])).collect();
            return Ok(Arc::new(Curve2d::BSpline(BSplineCurve2d::new(poles, breaks, mults, 3, false)?)));
        }
        if finer.len() > 4096 {
            return Err(no("an edge too rough to follow on its sphere"));
        }
        breaks = finer;
    }
}
