// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Blends along an arc between two faces that are both turned into themselves about the arc's axis: a
//! plane and a sphere, or two spheres.
//!
//! The blend is then one plane section turned about that axis: a round is a piece of a torus, and any
//! other section a surface of revolution. At its ends it runs on until the planes of the faces beside it
//! cut it, which is an angle for each point of the section. So all of it is known in closed form, and
//! the faces are put together without a boolean operation.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_blend::chfids::ChamfMethod;
use occt_check::Analyzer;
use occt_geom::{BSplineCurve, Circle, Curve, GeomCurve, GeomSurface, HCurve, HSurface, Surface, SurfaceOfRevolution, ToroidalSurface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt, Vec3};
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::face as to_face;
use occt_topo::{Builder as BRepBuilder, Edge, Face, IndexedDataMapOfShapeListOfShape, Orientation, Shape, ShapeEnum, Vertex};

use crate::chfi3d::rim_loop::{curve2, curve3, edges_of, plane_normal, same, to_solid_like, volume, with_edges, NewEdge};
use crate::chfi3d::solid_builder::{ChamferEdgeSpec, FilletEdgeSpec, FilletHistory};
use crate::chfi3d::sphere_grid::{on_grid, with_turned_grids};
use crate::chfi3d::blend_section::BlendSection;
use crate::error::{Error, Result};

const TOL: f64 = 1e-7;
/// Steps along a blend's end.
const STEPS: usize = 48;

fn no(why: &'static str) -> Error {
    Error::NotImplemented(why)
}

/// A point or a direction in a plane through the axis: along the axis, and away from it.
type P2 = [f64; 2];

fn dot(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn plus(a: P2, b: P2, k: f64) -> P2 {
    [a[0] + k * b[0], a[1] + k * b[1]]
}

/// A face in the plane through the axis.
#[derive(Clone, Copy)]
enum Profile {
    /// Square to the axis, with its normal out of the solid.
    Line { x: f64, out: f64 },
    /// About a point of the axis; `out` is 1 where the solid is inside.
    Circle { x: f64, radius: f64, out: f64 },
}

impl Profile {
    /// How far out of the solid a point is, and which way is out there.
    fn above(&self, p: P2) -> (f64, P2) {
        match *self {
            Profile::Line { x, out } => (out * (p[0] - x), [out, 0.]),
            Profile::Circle { x, radius, out } => {
                let v = [p[0] - x, p[1]];
                let far = dot(v, v).sqrt();
                (out * (far - radius), [out * v[0] / far, out * v[1] / far])
            }
        }
    }

    /// The point at the distance `d`, as the crow flies, from the point `e` of it, on the side of `w`.
    fn away(&self, e: P2, w: P2, d: f64) -> Result<P2> {
        match *self {
            Profile::Line { .. } => Ok(plus(e, w, d)),
            Profile::Circle { x, radius, .. } => {
                let half = d / (2. * radius);
                if half >= 0.5 {
                    return Err(Error::RadiusTooBig("a setback as large as its sphere"));
                }
                let turn = 2. * half.asin();
                let v = [e[0] - x, e[1]];
                let turned = |a: f64| [x + v[0] * a.cos() - v[1] * a.sin(), v[0] * a.sin() + v[1] * a.cos()];
                let (p, q) = (turned(turn), turned(-turn));
                Ok(if dot(sub(p, e), w) > 0. { p } else { q })
            }
        }
    }
}

/// What is asked for, with the first length on the first face.
#[derive(Clone, Copy)]
enum Ask {
    Round(f64),
    Chamfer(f64, f64),
    /// The setbacks and the weight of the conic's corner, or none for the weight of a round.
    Conic(f64, f64, Option<f64>),
}

/// The blend's section: a rational curve of degree 1 or 2, from the first face to the second.
struct Section {
    poles: Vec<P2>,
    weight: f64,
    /// A round's centre and radius.
    round: Option<(P2, f64)>,
}

impl Section {
    fn new(ask: Ask, faces: &[Profile; 2], e: P2, into: &[P2; 2], convex: bool) -> Result<Section> {
        let out = [faces[0].above(e).1, faces[1].above(e).1];
        let (contacts, round) = match ask {
            Ask::Round(r) => {
                // The ball's centre: `h` above both faces.
                let h = if convex { -r } else { r };
                let mut c = plus(e, plus(out[0], out[1], 1.), h / (1. + dot(out[0], out[1])));
                let mut settled = false;
                for _ in 0..60 {
                    let ((a, n), (b, m)) = (faces[0].above(c), faces[1].above(c));
                    let (ra, rb, det) = (h - a, h - b, n[0] * m[1] - n[1] * m[0]);
                    if det.abs() < 1e-9 {
                        return Err(Error::RadiusTooBig("no ball of this radius touches both faces"));
                    }
                    let step = [(ra * m[1] - rb * n[1]) / det, (n[0] * rb - m[0] * ra) / det];
                    c = plus(c, step, 1.);
                    if dot(step, step).sqrt() < 1e-13 * (1. + dot(c, c).sqrt()) {
                        settled = true;
                        break;
                    }
                }
                if !settled || !c.iter().all(|x| x.is_finite()) {
                    return Err(Error::RadiusTooBig("no ball of this radius touches both faces"));
                }
                ([0, 1].map(|i| plus(c, faces[i].above(c).1, -h)), Some((c, r)))
            }
            Ask::Chamfer(a, b) | Ask::Conic(a, b, _) => ([faces[0].away(e, into[0], a)?, faces[1].away(e, into[1], b)?], None),
        };
        if (0..2).any(|i| dot(sub(contacts[i], e), into[i]) <= 1e-9 || contacts[i][1] <= 1e-6) {
            return Err(Error::RadiusTooBig("the blend does not reach both faces"));
        }
        if let Ask::Chamfer(..) = ask {
            return Ok(Section { poles: contacts.to_vec(), weight: 1., round });
        }
        // Where the faces' tangents at the contacts meet.
        let n = [faces[0].above(contacts[0]).1, faces[1].above(contacts[1]).1];
        let d = [dot(n[0], contacts[0]), dot(n[1], contacts[1])];
        let det = n[0][0] * n[1][1] - n[0][1] * n[1][0];
        if det.abs() < 1e-6 {
            return Err(no("a blend of two faces that are smooth at its contacts"));
        }
        let corner = [(d[0] * n[1][1] - d[1] * n[0][1]) / det, (n[0][0] * d[1] - n[1][0] * d[0]) / det];
        // A round turns by the angle between the normals; its weight is the cosine of half of it.
        let round_weight = ((1. + dot(n[0], n[1])) / 2.).sqrt();
        let weight = match ask {
            Ask::Conic(_, _, Some(w)) => w,
            _ => round_weight,
        };
        Ok(Section { poles: vec![contacts[0], corner, contacts[1]], weight, round })
    }

    /// The point at `t` in 0..1 and its derivative.
    fn at(&self, t: f64) -> (P2, P2) {
        let (p, u) = (&self.poles, 1. - t);
        if p.len() == 2 {
            return (plus([u * p[0][0], u * p[0][1]], p[1], t), sub(p[1], p[0]));
        }
        if let Some((c, r)) = self.round {
            let [a, b] = self.angles();
            let (s, k) = (a + t * (b - a)).sin_cos();
            return ([c[0] + r * s, c[1] + r * k], [r * k * (b - a), -r * s * (b - a)]);
        }
        let w = 2. * self.weight;
        let den = u * u + w * t * u + t * t;
        let d_den = -2. * u + w * (u - t) + 2. * t;
        let part = |k: usize| {
            let n = u * u * p[0][k] + w * t * u * p[1][k] + t * t * p[2][k];
            let d = -2. * u * p[0][k] + w * (u - t) * p[1][k] + 2. * t * p[2][k];
            (n / den, (d * den - n * d_den) / (den * den))
        };
        let ((x, dx), (y, dy)) = (part(0), part(1));
        ([x, y], [dx, dy])
    }

    /// Where a round starts and ends on its circle, as the angle from the radius out of the axis.
    fn angles(&self) -> [f64; 2] {
        let Some((c, _)) = self.round else { return [0., 1.] };
        let at = |p: P2| (p[0] - c[0]).atan2(p[1] - c[1]);
        let (a, b) = (at(self.poles[0]), at(self.poles[2]));
        let turn = b - a;
        [a, a + turn - TAU * (turn / TAU).round()]
    }

    /// The surface: the angle about the axis, and the angle on the round or `t`.
    fn surface(&self, frame: &Frame) -> Result<HSurface> {
        if let Some((c, r)) = self.round {
            if c[1] <= r + 1e-6 {
                return Err(Error::RadiusTooBig("a round that reaches its own axis"));
            }
            let axes = Ax3::from_ax2(&Ax2::new(frame.point([c[0], 0.], 0.), Dir::from_vec(frame.n)?, Dir::from_vec(frame.x)?)?);
            return Ok(Arc::new(Surface::Torus(ToroidalSurface::new(axes, c[1], r)?)));
        }
        let poles: Vec<Pnt> = self.poles.iter().map(|p| frame.point(*p, 0.)).collect();
        let degree = poles.len() - 1;
        let mults = vec![degree as i32 + 1; 2];
        let curve = if degree == 1 {
            BSplineCurve::new(poles, vec![0., 1.], mults, 1, false)?
        } else {
            BSplineCurve::new_rational(poles, vec![1., self.weight, 1.], vec![0., 1.], mults, 2, false, false)?
        };
        let axis = Ax1::new(frame.centre, Dir::from_vec(frame.n)?);
        Ok(Arc::new(Surface::Revolution(SurfaceOfRevolution::new(Curve::BSpline(curve), &axis))))
    }
}

/// The arc's axis `n` through its centre, and the direction of the angle 0.
#[derive(Clone, Copy)]
struct Frame {
    centre: Pnt,
    n: Vec3,
    x: Vec3,
    y: Vec3,
}

impl Frame {
    fn point(&self, p: P2, angle: f64) -> Pnt {
        let (s, c) = angle.sin_cos();
        self.centre.translated(&self.n.scaled(p[0])).translated(&self.x.scaled(p[1] * c)).translated(&self.y.scaled(p[1] * s))
    }

    /// The plane coordinates and the angle, in 0..2π.
    fn of(&self, p: &Pnt) -> (P2, f64) {
        let v = Vec3::from_points(&self.centre, p);
        let (a, b) = (v.dot(&self.x), v.dot(&self.y));
        ([v.dot(&self.n), a.hypot(b)], b.atan2(a).rem_euclid(TAU))
    }

    fn profile(&self, face: &Face) -> Result<Profile> {
        let (Some(s), at) = brep_tool::surface(face) else { return Err(no("a face without a surface")) };
        if !at.is_identity() {
            return Err(no("a placed face"));
        }
        let turned = if face.as_shape().orientation() == Orientation::Reversed { -1. } else { 1. };
        match s.as_ref() {
            Surface::Plane(p) => {
                let normal = plane_normal(face).ok_or(no("a face without a plane"))?;
                let out = normal.dot(&self.n);
                if out.abs() < 1. - 1e-13 {
                    return Err(no("a plane that is not square to the arc's axis"));
                }
                Ok(Profile::Line { x: self.of(&p.position().location()).0[0], out: out.signum() })
            }
            Surface::Sphere(s) => {
                let ([x, off], _) = self.of(&s.position().location());
                if off > 1e-9 * (1. + s.radius()) {
                    return Err(no("a sphere whose centre is off the arc's axis"));
                }
                let handed = Vec3::from_dir(&s.position().x_direction()).crossed(&Vec3::from_dir(&s.position().y_direction())).dot(&Vec3::from_dir(&s.position().direction()));
                Ok(Profile::Circle { x, radius: s.radius(), out: turned * handed.signum() })
            }
            _ => Err(no("a face that is neither a plane nor a sphere")),
        }
    }
}

/// One end of the arc: the vertex, the face beside it and that face's edges on the two blended faces.
struct End {
    vertex: Vertex,
    beside: Face,
    edges: [Edge; 2],
    /// The angle about the axis at each step of the section, and its derivative.
    cut: Vec<[f64; 2]>,
    corners: [Vertex; 2],
    cap: NewEdge,
}

fn at_vertex(e: &Edge, v: &Vertex) -> bool {
    [top_exp::first_vertex(e, false), top_exp::last_vertex(e, false)].iter().any(|w| w.as_shape().is_same(v.as_shape()))
}

/// Where on its curve, which may go on past the edge, the point `p` lies.
fn parameter(edge: &Edge, near: f64, p: &Pnt) -> Result<f64> {
    let (Some(c), at, ..) = brep_tool::curve(edge) else { return Err(no("an edge without a curve")) };
    if !at.is_identity() || !matches!(c.as_ref(), Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)) {
        return Err(no("an edge beside the blend that does not go on past its end"));
    }
    let mut t = near;
    for _ in 0..50 {
        let d = c.d1(t)?;
        let step = Vec3::from_points(&d.p, p).dot(&d.d1) / d.d1.dot(&d.d1);
        t += step;
        if step.abs() < 1e-14 * (1. + t.abs()) {
            break;
        }
    }
    if c.d0(t)?.distance(p) > 1e-7 {
        return Err(no("the blend's corner is not on the edge beside it"));
    }
    Ok(t)
}

fn build(input: &Shape, edges: &[&Edge], ask: impl Fn(&Face, &Face) -> Result<Ask>) -> Result<(Shape, FilletHistory)> {
    let was = volume(input);
    if !(was > 0.) {
        return Err(no("a solid turned inside out"));
    }
    let mut around = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut around);
    let faces_of = |e: &Edge| -> Result<[Face; 2]> {
        let at = around.find_index(e.as_shape());
        if at == 0 {
            return Err(no("an edge that is not of the solid"));
        }
        let mut found: Vec<Face> = vec![];
        for f in around.find_from_index(at).iter() {
            if !found.iter().any(|o| o.as_shape().is_same(f)) {
                found.push(to_face(f)?);
            }
        }
        <[Face; 2]>::try_from(found).map_err(|_| no("an edge without two faces"))
    };
    let faces = faces_of(edges[0])?;
    let [on1, on2] = &faces;

    // The arc, from its axis, whatever pieces it is in.
    let circle = |e: &Edge| match brep_tool::curve(e) {
        (Some(c), at, a, b) if at.is_identity() => match c.as_ref() {
            Curve::Circle(k) => Ok((k.clone(), a, b)),
            _ => Err(no("an edge that is no arc")),
        },
        _ => Err(no("an edge that is no arc")),
    };
    let (first, a, b) = circle(edges[0])?;
    let (centre, n) = (first.position().location(), Vec3::from_dir(&first.position().direction()));
    // The angle 0 lies across from the arc.
    let mut middle = Vec3::from_points(&centre, &first.d0(0.5 * (a + b))?);
    let mut frame = Frame { centre: *centre, n, x: middle, y: middle };
    let mut span = [0.0_f64; 2];
    let mut ends: [Option<Vertex>; 2] = [None, None];
    for round in 0..2 {
        frame.x = middle.reversed().normalized()?;
        frame.y = n.crossed(&frame.x).normalized()?;
        let mut pieces = vec![];
        for e in edges {
            let (k, a, b) = circle(e)?;
            let m = Vec3::from_dir(&k.position().direction());
            if k.position().location().distance(&centre) > 1e-7 || (k.radius() - first.radius()).abs() > 1e-7 || m.crossed(&n).magnitude() > 1e-9 {
                return Err(no("edges that are not one arc"));
            }
            let own = faces_of(e)?;
            if !own.iter().all(|f| faces.iter().any(|g| g.as_shape().is_same(f.as_shape()))) {
                return Err(no("an arc between more than two faces"));
            }
            let mid = frame.of(&k.d0(0.5 * (a + b))?).1;
            let along = m.dot(&n) > 0.;
            let (v, w) = (top_exp::first_vertex(e, false), top_exp::last_vertex(e, false));
            let (v, w) = if along { (v, w) } else { (w, v) };
            pieces.push((mid - 0.5 * (b - a), mid + 0.5 * (b - a), v, w));
        }
        pieces.sort_by(|p, q| p.0.total_cmp(&q.0));
        if pieces.windows(2).any(|p| (p[0].1 - p[1].0).abs() > 1e-6 || !p[0].3.as_shape().is_same(p[1].2.as_shape())) {
            return Err(no("an arc in pieces that do not meet"));
        }
        let (start, stop) = (&pieces[0], &pieces[pieces.len() - 1]);
        span = [start.0, stop.1];
        ends = [Some(start.2.clone()), Some(stop.3.clone())];
        if round == 0 {
            let (s, c) = (0.5 * (span[0] + span[1])).sin_cos();
            middle = frame.x.scaled(c).added(&frame.y.scaled(s));
        }
    }
    if span[1] - span[0] > TAU - 1e-3 {
        return Err(no("a whole circle"));
    }
    let [Some(v0), Some(v1)] = ends else { return Err(no("an arc without ends")) };
    let e = [0., first.radius()];

    // The faces about the edge.
    let profiles = [frame.profile(on1)?, frame.profile(on2)?];
    if profiles.iter().any(|p| p.above(e).0.abs() > 1e-7) {
        return Err(no("an arc that is not on its faces"));
    }
    let out = [profiles[0].above(e).1, profiles[1].above(e).1];
    // The way into a face, from the edge as it is turned in it.
    let mut into = [[0.; 2]; 2];
    for (i, face) in faces.iter().enumerate() {
        let own = edges_of(face.as_shape()).into_iter().find(|o| same(o, edges[0])).ok_or(no("a face without its edge"))?;
        let along = if own.as_shape().orientation() == Orientation::Reversed { -1. } else { 1. };
        // About the axis `x` grows along `n`, the angle along the arc, and `s` away from the axis: with
        // the normal (x, s) and the arc's direction, the way in is their cross product.
        into[i] = [out[i][1] * along, -out[i][0] * along];
    }
    let convex = dot(into[0], out[1]) < 0.;
    if dot(out[0], out[1]).abs() > 1. - 1e-6 {
        return Err(no("an edge between two smooth faces"));
    }
    let section = Section::new(ask(on1, on2)?, &profiles, e, &into, convex)?;
    let contacts = [section.at(0.).0, section.at(1.).0];
    let surface = section.surface(&frame)?;
    let b = BRepBuilder;
    let bare = b.make_face(Some(surface.clone()), TOL);
    let [g0, g1] = section.angles();

    // The two ends.
    let mut made = vec![];
    for (which, v) in [v0, v1].into_iter().enumerate() {
        let mut beside: Option<Face> = None;
        for i in 1..=around.extent() {
            if at_vertex(&Edge::from_shape_unchecked(around.find_key(i).clone()), &v) {
                for f in around.find_from_index(i).iter() {
                    if f.is_same(on1.as_shape()) || f.is_same(on2.as_shape()) || beside.as_ref().is_some_and(|o| o.as_shape().is_same(f)) {
                        continue;
                    }
                    if beside.is_some() {
                        return Err(no("an arc that ends at more than three faces"));
                    }
                    beside = Some(to_face(f)?);
                }
            }
        }
        let beside = beside.ok_or(no("an arc that ends at no other face"))?;
        let normal = plane_normal(&beside).ok_or(no("an arc that ends at a face that is not plane"))?;
        let (Some(plane), _) = brep_tool::surface(&beside) else { return Err(no("a face without a surface")) };
        let level = Vec3::from_points(&centre, &plane.d0(0., 0.)?).dot(&normal);
        let edge_on = |face: &Face| -> Result<Edge> {
            let own = edges_of(beside.as_shape());
            let found: Vec<Edge> = edges_of(face.as_shape()).into_iter().filter(|e| at_vertex(e, &v) && own.iter().any(|o| same(o, e))).collect();
            match &found[..] {
                [one] => Ok(one.clone()),
                _ => Err(no("an arc whose end has no single edge on each side")),
            }
        };
        let pair = [edge_on(on1)?, edge_on(on2)?];

        // (x, s) turned by the angle lies on the plane: s (A cos + B sin) = level - x C.
        let (ca, cb, cc) = (normal.dot(&frame.x), normal.dot(&frame.y), normal.dot(&n));
        let (size, phase) = (ca.hypot(cb), cb.atan2(ca));
        if size < 1e-9 {
            return Err(no("an end face square to the arc's axis"));
        }
        let mut near = span[which];
        let mut cut = vec![];
        let mut start = true;
        for i in 0..=STEPS {
            let (p, d) = section.at(i as f64 / STEPS as f64);
            let k = (level - p[0] * cc) / (p[1] * size);
            if k.abs() > 1. - 1e-9 {
                return Err(Error::RadiusTooBig("the blend never reaches the face at its end"));
            }
            let turn = k.acos();
            // Of the two places the one that the edge's end leads to.
            let best = [phase + turn, phase - turn].into_iter().map(|a| a - TAU * ((a - near) / TAU).round()).min_by(|a, b| (a - near).abs().total_cmp(&(b - near).abs())).unwrap_or(near);
            if (best - near).abs() > if start { 1. } else { 0.3 } {
                return Err(no("the blend's end jumps"));
            }
            start = false;
            near = best;
            let along = size * (best - phase).cos();
            let across = -size * (best - phase).sin();
            if across.abs() < 1e-9 * size {
                return Err(no("the blend only touches the face at its end"));
            }
            cut.push([best, -(d[0] * cc + d[1] * along) / (p[1] * across)]);
        }
        let steps: Vec<f64> = (0..=STEPS).map(|i| i as f64 / STEPS as f64).collect();
        let (mut points, mut speeds, mut on, mut on_speed) = (vec![], vec![], vec![], vec![]);
        for (t, [angle, turn]) in steps.iter().zip(&cut) {
            let (p, d) = section.at(*t);
            let (s, c) = angle.sin_cos();
            let (radial, around) = (frame.x.scaled(c).added(&frame.y.scaled(s)), frame.y.scaled(c).subtracted(&frame.x.scaled(s)));
            points.push(frame.point(p, *angle));
            speeds.push(n.scaled(d[0]).added(&radial.scaled(d[1])).added(&around.scaled(p[1] * turn)));
            on.push([*angle, g0 + t * (g1 - g0)]);
            on_speed.push([*turn, g1 - g0]);
        }
        let corners = [b.make_vertex(&points[0], TOL), b.make_vertex(&points[STEPS], TOL)];
        let cap = NewEdge::new(curve3(&steps, &points, &speeds)?, [0., 1.], [&corners[0], &corners[1]])?;
        cap.lies_on(&bare, curve2(&steps, &on, &on_speed)?)?;
        cap.settle(&[&bare, &beside])?;
        made.push(End { vertex: v, beside, edges: pair, cut, corners, cap });
    }
    let (start, stop) = (&made[0], &made[1]);
    if start.cut.iter().zip(&stop.cut).any(|(a, b)| b[0] - a[0] <= 1e-9) {
        return Err(Error::RadiusTooBig("the blend uses up its edge"));
    }

    // The rails.
    let on_surface = |e: &NewEdge, face: &Face| -> Result<()> {
        if let (Some(s), _) = brep_tool::surface(face) {
            if let Surface::Sphere(s) = s.as_ref() {
                e.lies_on(face, on_grid(&e.edge, &s.position())?)?;
            }
        }
        Ok(())
    };
    let mut rails = vec![];
    for i in 0..2 {
        let axes = Ax2::new(frame.point([contacts[i][0], 0.], 0.), Dir::from_vec(n)?, Dir::from_vec(frame.x)?)?;
        let arc: HCurve = Arc::new(Curve::Circle(Circle::new(axes, contacts[i][1])?));
        let step = i * STEPS;
        let rail = NewEdge::new(arc, [start.cut[step][0], stop.cut[step][0]], [&start.corners[i], &stop.corners[i]])?;
        let g = [g0, g1][i];
        let line = occt_geom::geom2d::Line2d::from_pnt_dir(occt_gp::Pnt2d::new(0., g), occt_gp::Dir2d::new(1., 0.)?);
        rail.lies_on(&bare, Arc::new(occt_geom::geom2d::Curve2d::Line(line)))?;
        on_surface(&rail, &faces[i])?;
        rail.settle(&[&bare, &faces[i]])?;
        rails.push(rail);
    }

    // The edges beside the ends, cut back or carried on to the new corners.
    let mut trims: Vec<(Edge, [f64; 2], [Vertex; 2], usize)> = vec![];
    for end in &made {
        for i in 0..2 {
            let old = &end.edges[i];
            let (_, _, t0, t1) = brep_tool::curve(old);
            let known = trims.iter().position(|(o, ..)| same(o, old));
            let at = known.unwrap_or_else(|| {
                trims.push((old.clone(), [t0, t1], [top_exp::first_vertex(old, false), top_exp::last_vertex(old, false)], i));
                trims.len() - 1
            });
            let side = usize::from(!top_exp::first_vertex(old, false).as_shape().is_same(end.vertex.as_shape()));
            let t = parameter(old, [t0, t1][side], &brep_tool::pnt(&end.corners[i]))?;
            trims[at].1[side] = t;
            trims[at].2[side] = end.corners[i].clone();
        }
    }
    let mut short: Vec<(Edge, Edge)> = vec![];
    for (old, range, ends, i) in &trims {
        if range[1] - range[0] <= 1e-7 {
            return Err(Error::RadiusTooBig("the blend uses up an edge beside it"));
        }
        let (Some(c), ..) = brep_tool::curve(old) else { return Err(no("an edge without a curve")) };
        let new = NewEdge::new(c, *range, [&ends[0], &ends[1]])?;
        for f in faces_of(old)? {
            on_surface(&new, &f)?;
        }
        new.settle(&[&faces[*i]])?;
        b.update_edge_tol(&new.edge, brep_tool::tolerance_edge(old).max(brep_tool::tolerance_edge(&new.edge)))?;
        short.push((old.clone(), new.edge));
    }

    // Nothing else of the two faces may lie where the blend takes its place.
    for (i, face) in faces.iter().enumerate() {
        let reach = dot(sub(contacts[i], e), into[i]);
        for other in edges_of(face.as_shape()) {
            if edges.iter().any(|o| same(o, &other)) || trims.iter().any(|(o, ..)| same(o, &other)) || brep_tool::degenerated(&other) {
                continue;
            }
            let (Some(c), at, t0, t1) = brep_tool::curve(&other) else { continue };
            if !at.is_identity() {
                return Err(no("a placed edge"));
            }
            for k in 0..=32 {
                let (p, angle) = frame.of(&c.d0(t0 + (t1 - t0) * k as f64 / 32.)?);
                let far = dot(sub(p, e), into[i]);
                let step = i * STEPS;
                if (-1e-6..reach + 1e-6).contains(&far) && dot(sub(p, e), sub(p, e)).sqrt() < 2. * reach + 1e-6 && angle > start.cut[step][0].min(span[0]) && angle < stop.cut[step][0].max(span[1]) {
                    return Err(Error::RadiusTooBig("the blend runs into another edge of its face"));
                }
            }
        }
    }

    // The blend's own face: round it, the angle on the first rail and then the section.
    let wire = b.make_wire();
    let mut ring = vec![(&rails[0].edge, true), (&stop.cap.edge, true), (&rails[1].edge, false), (&start.cap.edge, false)];
    if g1 < g0 {
        ring.reverse();
        ring.iter_mut().for_each(|(_, f)| *f = !*f);
    }
    for (e, forward) in ring {
        b.add(wire.as_shape(), &e.as_shape().oriented(if forward { Orientation::Forward } else { Orientation::Reversed }))?;
    }
    wire.as_shape().set_closed(true);
    let middle = surface.d1(PI, 0.5 * (g0 + g1))?;
    let wanted = plus(out[0], out[1], 1.);
    let up = middle.d1u.crossed(&middle.d1v).dot(&n.scaled(wanted[0]).subtracted(&frame.x.scaled(wanted[1])));
    b.add(bare.as_shape(), wire.as_shape())?;
    let blend = to_face(&bare.as_shape().oriented(if up > 0. { Orientation::Forward } else { Orientation::Reversed }))?;

    // The other faces with their new edges.
    let mut history = FilletHistory::default();
    let mut changed: Vec<(Face, Face)> = vec![];
    let mut touched: Vec<&Face> = vec![on1, on2];
    for end in &made {
        if !touched.iter().any(|f| f.as_shape().is_same(end.beside.as_shape())) {
            touched.push(&end.beside);
        }
    }
    for (old, _) in &short {
        for f in around.find_from_index(around.find_index(old.as_shape())).iter() {
            if !touched.iter().any(|t| t.as_shape().is_same(f)) {
                return Err(no("an edge beside the blend with a face of its own"));
            }
        }
    }
    for face in touched {
        let mut replace: Vec<(Edge, Vec<Edge>)> = short.iter().map(|(o, n)| (o.clone(), vec![n.clone()])).collect();
        if let Some(i) = faces.iter().position(|f| f.as_shape().is_same(face.as_shape())) {
            for (k, e) in edges.iter().enumerate() {
                let (c, ..) = circle(e)?;
                let along = Vec3::from_dir(&c.position().direction()).dot(&n) > 0.;
                let rail = rails[i].edge.as_shape().oriented(if along { Orientation::Forward } else { Orientation::Reversed });
                replace.push(((*e).clone(), if k == 0 { vec![Edge::from_shape_unchecked(rail)] } else { vec![] }));
            }
        } else {
            for end in made.iter().filter(|end| end.beside.as_shape().is_same(face.as_shape())) {
                // Along the face's wire the cap runs from the edge that comes in to the one that goes out.
                let own = edges_of(face.as_shape()).into_iter().find(|o| same(o, &end.edges[0])).ok_or(no("a face without its edge"))?;
                let comes_in = top_exp::last_vertex(&own, true).as_shape().is_same(end.vertex.as_shape());
                let way = if comes_in { Orientation::Forward } else { Orientation::Reversed };
                let cap = Edge::from_shape_unchecked(end.cap.edge.as_shape().oriented(way.compose(own.as_shape().orientation())));
                if let Some((_, by)) = replace.iter_mut().find(|(o, _)| same(o, &end.edges[0])) {
                    if comes_in { by.push(cap) } else { by.insert(0, cap) }
                }
            }
        }
        changed.push((face.clone(), with_edges(face, &replace)?));
    }
    let solid = to_solid_like(input, &changed, on1, &[blend.clone()], &[])?;
    let is = volume(&solid);
    if !(is > 0.) || (is < was) != convex {
        return Err(Error::NotDone("the turned blend is on the wrong side"));
    }
    if !Analyzer::new(&solid, true).and_then(|a| a.is_valid(&solid)).map_err(|e| Error::Message(e.to_string()))? {
        return Err(Error::NotDone("the turned blend is not valid"));
    }
    for e in edges {
        history.record_generated(e.as_shape(), blend.as_shape().clone());
    }
    for (old, new) in &changed {
        history.record_modified(old.as_shape(), new.as_shape().clone());
    }
    Ok((solid, history))
}

/// A quick look before a sphere is searched for a better grid.
fn all_arcs<'a>(mut edges: impl Iterator<Item = &'a Edge>) -> Result<()> {
    let arc = |e: &Edge| brep_tool::curve(e).0.is_some_and(|c| matches!(c.as_ref(), Curve::Circle(_)));
    if edges.all(arc) { Ok(()) } else { Err(no("an edge along an arc")) }
}

pub(crate) fn fillet_turned(input: &Shape, specs: &[FilletEdgeSpec]) -> Result<(Shape, FilletHistory)> {
    let first = &specs[0];
    if specs.iter().any(|s| s.variable || s.r1 != first.r1 || s.r2 != first.r1 || s.section.is_some() != first.section.is_some()) {
        return Err(no("rounds of one radius"));
    }
    if first.section.is_some() && specs.len() > 1 {
        return Err(no("a section along an arc in one piece"));
    }
    all_arcs(specs.iter().map(|s| &s.edge))?;
    with_turned_grids(input, specs, |s| s.edge.clone(), |input, specs| {
        let edges: Vec<&Edge> = specs.iter().map(|s| &s.edge).collect();
        build(input, &edges, |one, _| {
            let Some(s) = &specs[0].section else { return Ok(Ask::Round(specs[0].r1)) };
            let weight = match s.section {
                BlendSection::Conic { rho } => Some(rho / (1. - rho)),
                BlendSection::Elliptic => None,
                _ => return Err(no("a section that is no conic")),
            };
            let on_first = match &s.ref_face {
                _ if s.d1 == s.d2 => true,
                Some(f) => f.as_shape().is_same(one.as_shape()),
                None => return Err(no("an uneven section that names no face")),
            };
            Ok(if on_first { Ask::Conic(s.d1, s.d2, weight) } else { Ask::Conic(s.d2, s.d1, weight) })
        })
    })
}

pub(crate) fn chamfer_turned(input: &Shape, specs: &[ChamferEdgeSpec]) -> Result<(Shape, FilletHistory)> {
    let sizes = |s: &ChamferEdgeSpec| match s.method {
        ChamfMethod::Sym => Ok((s.d1, s.d1)),
        ChamfMethod::TwoDist => Ok((s.d1, s.d2)),
        ChamfMethod::DistAngle => Err(no("a chamfer by an angle")),
    };
    for s in specs {
        if s.law.is_some() || sizes(s)? != sizes(&specs[0])? {
            return Err(no("chamfers of one size"));
        }
    }
    all_arcs(specs.iter().map(|s| &s.edge))?;
    with_turned_grids(input, specs, |s| s.edge.clone(), |input, specs| {
        let edges: Vec<&Edge> = specs.iter().map(|s| &s.edge).collect();
        build(input, &edges, |one, _| {
            let (a, b) = sizes(&specs[0])?;
            match &specs[0].ref_face {
                _ if a == b => Ok(Ask::Chamfer(a, b)),
                Some(f) if f.as_shape().is_same(one.as_shape()) => Ok(Ask::Chamfer(a, b)),
                Some(_) => Ok(Ask::Chamfer(b, a)),
                None => Err(no("an uneven chamfer that names no face")),
            }
        })
    })
}
