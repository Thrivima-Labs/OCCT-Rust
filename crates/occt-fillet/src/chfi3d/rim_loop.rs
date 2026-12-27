// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Rounds and chamfers on the rim of a flat face whose walls go straight down from it, whatever curves
//! the rim is made of.
//!
//! Such a blend is a plane problem: at the depth `b` its outline is the rim moved sideways by `a(b)`. So
//! two runs that meet at a sharp corner are mitred where their moved curves cross, depth by depth, and a
//! run that ends at a wall without a blend is cut by that wall where the moved curve crosses the wall's
//! own. The faces are put together from these curves without a boolean operation, which would have to
//! find where the blend and the wall touch along a whole edge.

use std::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use occt_blend::chfids::ChamfMethod;
use occt_check::Analyzer;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, Line2d};
use occt_geom::{BSplineCurve, BSplineSurface, Curve, GeomCurve, GeomSurface, HCurve, Surface};
use occt_gp::{Dir2d, Pnt, Pnt2d, Trsf, Trsf2d, Vec2d, Vec3};
use occt_gprop::brep_gprop;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{Builder as BRepBuilder, Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, Orientation, Shape, ShapeEnum, Vertex};

use crate::chfi3d::blend_section::CornerStyle;
use crate::chfi3d::rolling_ball::project_pnt_on_surface;
use crate::chfi3d::solid_builder::{build_without_placements, ChamferEdgeSpec, FilletEdgeSpec, FilletHistory};
use crate::error::{Error, Result};

const TOL: f64 = 1e-7;
/// How far the fitted curves may stray from what they stand for.
const FIT: f64 = 2e-8;
/// Steps along a corner's curve.
const STEPS: usize = 48;

fn no(why: &'static str) -> Error {
    Error::NotImplemented(why)
}

/// The blend's section: `up` along the flat face, `down` along the wall.
#[derive(Clone, Copy)]
struct Section {
    up: f64,
    down: f64,
    round: bool,
}

impl Section {
    /// How far in from the wall and how deep under the flat face the section is at `v`, from the wall
    /// (0) to the flat face (1), and both derivatives.
    fn at(&self, v: f64) -> [f64; 4] {
        if !self.round {
            return [self.up * v, self.down * (1. - v), self.up, -self.down];
        }
        // The quarter circle as the rational curve the surface has.
        let w = 2. * FRAC_1_SQRT_2;
        let den = (1. - v).powi(2) + w * v * (1. - v) + v * v;
        let d_den = -2. * (1. - v) + w * (1. - 2. * v) + 2. * v;
        let part = |n: f64, dn: f64| (n / den, (dn * den - n * d_den) / (den * den));
        let ((a, da), (b, db)) = (part(v * v, 2. * v), part((1. - v).powi(2), -2. * (1. - v)));
        [self.up * a, self.down * b, self.up * da, self.down * db]
    }
}

/// One edge of the rim, in the order and the sense in which the rim is gone round.
struct Run {
    edge: Edge,
    wall: Face,
    curve: HCurve,
    /// Whether the curve runs against the edge's own.
    against: bool,
    /// The curve on the wall, in the wall's coordinates.
    on_wall: Arc<Curve2d>,
    /// The parameters where the run starts and ends.
    ends: [f64; 2],
    /// 1 where the parameter grows along the run, else -1.
    sense: f64,
    blend: bool,
    normal: Vec3,
}

impl Run {
    /// The curve moved in by `a`, and its derivatives by the parameter and by `a`.
    fn moved(&self, t: f64, a: f64) -> Result<(Pnt, Vec3, Vec3)> {
        let d = self.curve.d2(t)?;
        let speed = d.d1.magnitude();
        if speed < 1e-12 {
            return Err(no("a rim edge comes to a stop"));
        }
        let side = self.normal.crossed(&d.d1).scaled(self.sense / speed);
        let bend = self.normal.crossed(&d.d2).scaled(self.sense / speed).subtracted(&side.scaled(d.d1.dot(&d.d2) / (speed * speed)));
        Ok((d.p.translated(&side.scaled(a)), d.d1.added(&bend.scaled(a)), side))
    }
}

/// A corner of the rim: where the run that ends there and the one that starts there are cut.
struct Corner {
    /// For each step of the section, the parameters on both runs and their derivatives.
    cut: Vec<[f64; 4]>,
    points: Vec<Pnt>,
    speeds: Vec<Vec3>,
}

fn corner(from: &Run, to: &Run, s: &Section) -> Result<Corner> {
    let (t0, u0) = (from.ends[1], to.ends[0]);
    let (dir_from, dir_to) = (from.moved(t0, 0.)?.1.scaled(from.sense).normalized()?, to.moved(u0, 0.)?.1.scaled(to.sense).normalized()?);
    let smooth = dir_from.dot(&dir_to) > 0. && dir_from.crossed(&dir_to).magnitude() < 1e-6;
    if smooth && !(from.blend && to.blend) {
        return Err(no("a blend that ends where its wall runs on smoothly"));
    }
    let x = dir_from;
    let y = from.normal.crossed(&x);
    let (mut t, mut u) = (t0, u0);
    let mut c = Corner { cut: vec![], points: vec![], speeds: vec![] };
    for i in 0..=STEPS {
        let [a, b, da, db] = s.at(i as f64 / STEPS as f64);
        let (af, at) = (if from.blend { a } else { 0. }, if to.blend { a } else { 0. });
        let (mut dt, mut du) = (0., 0.);
        if !smooth {
            let mut found = false;
            for _ in 0..30 {
                let ((p, pt, pa), (q, qu, qa)) = (from.moved(t, af)?, to.moved(u, at)?);
                let gap = Vec3::from_points(&p, &q);
                let det = pt.dot(&x) * -qu.dot(&y) + qu.dot(&x) * pt.dot(&y);
                if det.abs() < 1e-9 * pt.magnitude() * qu.magnitude() {
                    return Err(no("two runs of a rim that only touch at their corner"));
                }
                let solve = |r: &Vec3| ((r.dot(&x) * -qu.dot(&y) + qu.dot(&x) * r.dot(&y)) / det, (pt.dot(&x) * r.dot(&y) - pt.dot(&y) * r.dot(&x)) / det);
                if gap.magnitude() < 1e-12 * (1. + p.xyz().modulus()) {
                    let rate = |on: bool| if on { da } else { 0. };
                    (dt, du) = solve(&qa.scaled(rate(to.blend)).subtracted(&pa.scaled(rate(from.blend))));
                    found = true;
                    break;
                }
                let (step_t, step_u) = solve(&gap);
                t += step_t;
                u += step_u;
            }
            if !found {
                return Err(no("the runs of a rim do not meet past their corner"));
            }
        }
        let run = if from.blend { from } else { to };
        let (p, pt, pa) = if from.blend { run.moved(t, a)? } else { run.moved(u, a)? };
        c.points.push(p.translated(&from.normal.scaled(-b)));
        c.speeds.push(pt.scaled(if from.blend { dt } else { du }).added(&pa.scaled(da)).subtracted(&from.normal.scaled(db)));
        c.cut.push([t, u, dt, du]);
    }
    Ok(c)
}

/// The poles, and the multiplicities of the knots `x`, of the cubic through `p` with the derivatives `d`.
pub(crate) fn hermite<const N: usize>(x: &[f64], p: &[[f64; N]], d: &[[f64; N]]) -> (Vec<[f64; N]>, Vec<i32>) {
    let n = x.len() - 1;
    let toward = |i: usize, h: f64| std::array::from_fn(|k| p[i][k] + d[i][k] * h / 3.);
    let mut poles = vec![p[0]];
    for i in 0..n {
        let h = x[i + 1] - x[i];
        poles.extend([toward(i, h), toward(i + 1, -h)]);
    }
    poles.push(p[n]);
    let mut mults = vec![2; n + 1];
    (mults[0], mults[n]) = (4, 4);
    (poles, mults)
}

fn array(p: &Pnt) -> [f64; 3] {
    [p.x(), p.y(), p.z()]
}

fn vector(v: &Vec3) -> [f64; 3] {
    [v.x(), v.y(), v.z()]
}

pub(crate) fn curve3(x: &[f64], p: &[Pnt], d: &[Vec3]) -> Result<HCurve> {
    let (poles, mults) = hermite(x, &p.iter().map(array).collect::<Vec<_>>(), &d.iter().map(vector).collect::<Vec<_>>());
    let poles = poles.iter().map(|q| Pnt::new(q[0], q[1], q[2])).collect();
    Ok(Arc::new(Curve::BSpline(BSplineCurve::new(poles, x.to_vec(), mults, 3, false)?)))
}

pub(crate) fn curve2(x: &[f64], p: &[[f64; 2]], d: &[[f64; 2]]) -> Result<Arc<Curve2d>> {
    let (poles, mults) = hermite(x, p, d);
    let poles = poles.iter().map(|q| Pnt2d::new(q[0], q[1])).collect();
    Ok(Arc::new(Curve2d::BSpline(BSplineCurve2d::new(poles, x.to_vec(), mults, 3, false)?)))
}

fn line2(x: [f64; 2], p: [f64; 2], q: [f64; 2]) -> Result<Arc<Curve2d>> {
    let poles = vec![Pnt2d::new(p[0], p[1]), Pnt2d::new(q[0], q[1])];
    Ok(Arc::new(Curve2d::BSpline(BSplineCurve2d::new(poles, x.to_vec(), vec![2, 2], 1, false)?)))
}

/// Whether the moved curve turns back where the rim goes on, so that the blend would fold over.
fn folds(rim: &[f64; 3], top: &[f64; 3]) -> bool {
    let dot = |a: &[f64; 3], b: &[f64; 3]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    dot(rim, top) <= 1e-6 * dot(rim, rim)
}

/// The blend's surface along a run between two parameters, and its edge on the flat face.
fn blend_surface(run: &Run, s: &Section, range: [f64; 2]) -> Result<(BSplineSurface, HCurve)> {
    // The curve is smooth between its knots only.
    let mut breaks = vec![range[0]];
    let mut base = run.curve.clone();
    while let Curve::Trimmed(c) = base.as_ref() {
        let inner = c.basis_curve().clone();
        base = inner;
    }
    if let Curve::BSpline(c) = base.as_ref() {
        let knots = c.knots();
        let (first, last) = (knots[0], knots[knots.len() - 1]);
        let turns = if c.is_periodic() { -1..=1 } else { 0..=0 };
        for k in turns {
            breaks.extend(knots.iter().map(|x| x + k as f64 * (last - first)).filter(|&x| x > range[0] + 1e-9 && x < range[1] - 1e-9));
        }
        breaks.sort_by(f64::total_cmp);
        breaks.dedup_by(|a, b| *a - *b < 1e-9);
    }
    breaks.push(range[1]);
    let mut x = breaks;
    loop {
        let row = |a: f64| -> Result<(Vec<[f64; 3]>, Vec<[f64; 3]>)> {
            let at = x.iter().map(|&t| run.moved(t, a)).collect::<Result<Vec<_>>>()?;
            Ok((at.iter().map(|m| array(&m.0)).collect(), at.iter().map(|m| vector(&m.1)).collect()))
        };
        let ((rim, d_rim), (top, d_top)) = (row(0.)?, row(s.up)?);
        if d_rim.iter().zip(&d_top).any(|(a, b)| folds(a, b)) {
            return Err(Error::RadiusTooBig("the blend is larger than the rim's own bend"));
        }
        let ((rim, mults), (top, _)) = (hermite(&x, &rim, &d_rim), hermite(&x, &top, &d_top));
        let point = |p: &[f64; 3], down: f64| Pnt::new(p[0], p[1], p[2]).translated(&run.normal.scaled(-down));
        let edge = BSplineCurve::new(top.iter().map(|p| point(p, 0.)).collect(), x.clone(), mults.clone(), 3, false)?;
        let foot = BSplineCurve::new(rim.iter().map(|p| point(p, 0.)).collect(), x.clone(), mults.clone(), 3, false)?;
        // Halve the pieces that stray.
        let mut finer = vec![x[0]];
        for w in x.windows(2) {
            let mut off = 0.0_f64;
            for f in [0.25, 0.5, 0.75] {
                let t = w[0] + f * (w[1] - w[0]);
                let (low, high) = (run.moved(t, 0.)?, run.moved(t, s.up)?);
                if folds(&vector(&low.1), &vector(&high.1)) {
                    return Err(Error::RadiusTooBig("the blend is larger than the rim's own bend"));
                }
                off = off.max(edge.d0(t)?.distance(&high.0)).max(foot.d0(t)?.distance(&low.0));
            }
            if off > FIT {
                finer.push(0.5 * (w[0] + w[1]));
            }
            finer.push(w[1]);
        }
        if finer.len() > x.len() {
            if finer.len() > 4096 {
                return Err(no("a rim edge too rough to follow"));
            }
            x = finer;
            continue;
        }
        let (mut poles, mut weights) = (vec![], vec![]);
        for (r, t) in rim.iter().zip(&top) {
            poles.push(point(r, s.down));
            weights.push(1.);
            if s.round {
                poles.push(point(r, 0.));
                weights.push(FRAC_1_SQRT_2);
            }
            poles.push(point(t, 0.));
            weights.push(1.);
        }
        let deg = if s.round { 2 } else { 1 };
        let m = [deg + 1; 2];
        let surface = if s.round {
            BSplineSurface::new_rational(&poles, &weights, 3, &x, &[0., 1.], &mults, &m, 3, deg, false, false)?
        } else {
            BSplineSurface::new(&poles, 2, &x, &[0., 1.], &mults, &m, 3, deg, false, false)?
        };
        return Ok((surface, Arc::new(Curve::BSpline(edge))));
    }
}

pub(crate) fn plane_normal(face: &Face) -> Option<Vec3> {
    let (surface, at) = brep_tool::surface(face);
    let Surface::Plane(plane) = surface?.as_ref().clone() else { return None };
    if !at.is_identity() {
        return None;
    }
    let position = plane.position();
    let up = Vec3::from_dir(position.x_direction()).crossed(&Vec3::from_dir(position.y_direction()));
    Some(if face.as_shape().orientation() == Orientation::Reversed { up.reversed() } else { up })
}

/// The edges of a shape, as they are turned in it.
pub(crate) fn edges_of(s: &Shape) -> Vec<Edge> {
    let mut x = Explorer::find(s, ShapeEnum::Edge);
    let mut out = vec![];
    while x.more() {
        out.push(Edge::from_shape_unchecked(x.current().clone()));
        x.next();
    }
    out
}

pub(crate) fn same(a: &Edge, b: &Edge) -> bool {
    a.as_shape().is_same(b.as_shape())
}

pub(crate) fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false).map_or(f64::NAN, |g| g.mass())
}

/// An edge under construction with its curves on faces, whose tolerance is what they need.
pub(crate) struct NewEdge {
    pub(crate) edge: Edge,
}

impl NewEdge {
    pub(crate) fn new(curve: HCurve, range: [f64; 2], ends: [&Vertex; 2]) -> Result<NewEdge> {
        let b = BRepBuilder;
        let edge = b.make_edge(Some(curve), TOL);
        b.range(&edge, range[0], range[1], false)?;
        NewEdge { edge }.with_ends(ends)
    }

    /// The same edge between other parameters, which may lie past its ends.
    pub(crate) fn cut(edge: &Edge, range: [f64; 2], ends: [&Vertex; 2]) -> Result<NewEdge> {
        let copy = to_edge(&edge.as_shape().empty_copied().oriented(Orientation::Forward))?;
        BRepBuilder.range(&copy, range[0], range[1], false)?;
        NewEdge { edge: copy }.with_ends(ends)
    }

    pub(crate) fn with_ends(self, ends: [&Vertex; 2]) -> Result<NewEdge> {
        for (v, o) in ends.iter().zip([Orientation::Forward, Orientation::Reversed]) {
            BRepBuilder.add(self.edge.as_shape(), &v.as_shape().oriented(o))?;
        }
        Ok(self)
    }

    pub(crate) fn lies_on(&self, face: &Face, curve: Arc<Curve2d>) -> Result<()> {
        Ok(BRepBuilder.update_edge_pcurve_face(&self.edge, Some(curve), face, TOL)?)
    }

    /// Settles the tolerances against the faces the edge bounds.
    pub(crate) fn settle(&self, faces: &[&Face]) -> Result<()> {
        let b = BRepBuilder;
        b.same_parameter(&self.edge, true)?;
        b.same_range(&self.edge, true)?;
        let (Some(c), at, t0, t1) = brep_tool::curve(&self.edge) else { return Err(no("an edge without a curve")) };
        if !at.is_identity() {
            return Err(no("a placed edge"));
        }
        let mut off = 0.0_f64;
        for face in faces {
            let (Some(on), _) = brep_tool::surface(face) else { return Err(no("a face without a surface")) };
            let (Some(pc), ..) = brep_tool::curve_on_surface(&self.edge, face) else { return Err(no("an edge without a curve on its face")) };
            for i in 0..=64 {
                let t = t0 + (t1 - t0) * i as f64 / 64.;
                let uv = pc.d0(t)?;
                off = off.max(on.d0(uv.x(), uv.y())?.distance(&c.d0(t)?));
            }
        }
        if off > 1e-6 {
            return Err(no("an edge of the blend leaves its face"));
        }
        b.update_edge_tol(&self.edge, TOL.max(1.2 * off))?;
        for (v, t) in [(top_exp::first_vertex(&self.edge, false), t0), (top_exp::last_vertex(&self.edge, false), t1)] {
            let gap = brep_tool::pnt(&v).distance(&c.d0(t)?);
            if gap > 1e-6 {
                return Err(no("an edge of the blend misses its corner"));
            }
            b.update_vertex_tol(&v, TOL.max(1.2 * off).max(1.2 * gap))?;
        }
        Ok(())
    }
}

/// The face with some of its edges replaced by others that run the same way.
pub(crate) fn with_edges(face: &Face, replace: &[(Edge, Vec<Edge>)]) -> Result<Face> {
    let b = BRepBuilder;
    let new = to_face(&face.as_shape().empty_copied())?;
    let mut x = Explorer::find(face.as_shape(), ShapeEnum::Wire);
    while x.more() {
        let wire = b.make_wire();
        for e in edges_of(x.current()) {
            match replace.iter().find(|(old, _)| same(old, &e)) {
                None => b.add(wire.as_shape(), e.as_shape())?,
                Some((_, by)) => {
                    for n in by {
                        b.add(wire.as_shape(), &n.as_shape().composed(e.as_shape().orientation()))?;
                    }
                }
            }
        }
        wire.as_shape().set_closed(true);
        b.add(new.as_shape(), wire.as_shape())?;
        x.next();
    }
    Ok(new)
}

/// The rim of a flat face that holds all of `edges`, each of its edges with its wall.
fn find_rim(solid: &Shape, edges: &[&Edge]) -> Result<(Face, Vec<Run>)> {
    let mut faces = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(solid, ShapeEnum::Edge, ShapeEnum::Face, &mut faces);
    let around = |e: &Edge| -> Result<Vec<Face>> {
        match faces.find_index(e.as_shape()) {
            0 => Err(no("an edge that is not of the solid")),
            i => Ok(faces.find_from_index(i).iter().map(to_face).collect::<std::result::Result<Vec<_>, _>>()?),
        }
    };
    for flat in around(edges[0])? {
        let Some(normal) = plane_normal(&flat) else { continue };
        let mut x = Explorer::find(flat.as_shape(), ShapeEnum::Wire);
        while x.more() {
            let rim = edges_of(x.current());
            x.next();
            if rim.len() < 2 || !edges.iter().all(|e| rim.iter().any(|r| same(r, e))) {
                continue;
            }
            let mut runs: Vec<Run> = vec![];
            for e in in_order(rim)? {
                let near = around(&e)?;
                let [a, b] = near.as_slice() else { return Err(no("a rim edge without two faces")) };
                let wall = if a.as_shape().is_same(flat.as_shape()) { b } else { a };
                let (Some(curve), at, t0, t1) = brep_tool::curve(&e) else { return Err(no("a rim edge without a curve")) };
                if !at.is_identity() || wall.as_shape().is_same(flat.as_shape()) {
                    return Err(no("a rim edge that is placed or has one face"));
                }
                let forward = e.as_shape().orientation() == Orientation::Forward;
                let ends = if forward { [t0, t1] } else { [t1, t0] };
                let (Some(on_wall), ..) = brep_tool::curve_on_surface(&e, wall) else { return Err(no("a wall that does not know its rim")) };
                let own = ends;
                let (curve, on_wall, ends) = profile(wall, &e, &normal, &on_wall, ends)?.unwrap_or((curve, on_wall, ends));
                runs.push(Run {
                    blend: edges.iter().any(|s| same(s, &e)),
                    wall: wall.clone(),
                    curve,
                    against: (ends[1] > ends[0]) != (own[1] > own[0]),
                    on_wall,
                    ends,
                    sense: (ends[1] - ends[0]).signum(),
                    edge: e,
                    normal,
                });
            }
            return Ok((flat, runs));
        }
    }
    Err(no("the edges are not of one flat face's rim"))
}

/// The wall's own profile in the rim's plane, for a wall that is an extrusion. An edge that a boolean left
/// there is only near it, and does not go on past its ends.
fn profile(wall: &Face, edge: &Edge, normal: &Vec3, on_wall: &Curve2d, ends: [f64; 2]) -> Result<Option<(HCurve, Arc<Curve2d>, [f64; 2])>> {
    let (Some(surface), at) = brep_tool::surface(wall) else { return Ok(None) };
    let Surface::LinearExtrusion(e) = surface.as_ref() else { return Ok(None) };
    let rise = Vec3::from_dir(e.direction()).dot(normal);
    if !at.is_identity() || rise.abs() < 1. - 1e-12 {
        return Ok(None);
    }
    let (Some(old), ..) = brep_tool::curve(edge) else { return Ok(None) };
    let [a, z] = [on_wall.d0(ends[0])?, on_wall.d0(ends[1])?];
    let level = brep_tool::pnt(&top_exp::first_vertex(edge, false));
    let v = a.y() + Vec3::from_points(&surface.d0(a.x(), a.y())?, &level).dot(normal) / rise;
    let curve = surface.v_iso(v)?;
    let near = TOL.max(brep_tool::tolerance_edge(edge)).min(1e-6);
    for k in 0..=16 {
        let t = ends[0] + (ends[1] - ends[0]) * k as f64 / 16.;
        if curve.d0(on_wall.d0(t)?.x())?.distance(&old.d0(t)?) > near {
            return Ok(None);
        }
    }
    // The rest of a run may go on past the old edge, so the line has no ends.
    let level = Line2d::from_pnt_dir(Pnt2d::new(0., v), Dir2d::new(1., 0.)?);
    Ok(Some((Arc::new(curve), Arc::new(Curve2d::Line(level)), [a.x(), z.x()])))
}

/// The edges of a closed wire one after the other.
fn in_order(mut rest: Vec<Edge>) -> Result<Vec<Edge>> {
    let mut out = vec![rest.remove(0)];
    while !rest.is_empty() {
        let end = top_exp::last_vertex(&out[out.len() - 1], true);
        let next = rest.iter().position(|e| top_exp::first_vertex(e, true).as_shape().is_same(end.as_shape()));
        out.push(rest.remove(next.ok_or(no("a rim that is not one loop"))?));
    }
    Ok(out)
}

/// The edge that goes down from a corner between the two walls.
fn upright(from: &Run, to: &Run) -> Result<Edge> {
    let v = top_exp::last_vertex(&from.edge, true);
    let at_v = |e: &Edge| [top_exp::first_vertex(e, false), top_exp::last_vertex(e, false)].iter().any(|w| w.as_shape().is_same(v.as_shape()));
    let theirs = edges_of(to.wall.as_shape());
    edges_of(from.wall.as_shape())
        .into_iter()
        .find(|e| !same(e, &from.edge) && !same(e, &to.edge) && at_v(e) && theirs.iter().any(|o| same(o, e)))
        .ok_or(no("a corner of the rim without an edge going down"))
}

fn blend_rim(input: &Shape, edges: &[&Edge], s: Section) -> Result<(Shape, FilletHistory)> {
    if !(s.up > 1e-6 && s.down > 1e-6 && s.up.is_finite() && s.down.is_finite()) {
        return Err(Error::Domain("a blend's size must be positive"));
    }
    let (flat, runs) = find_rim(input, edges)?;
    let n = runs.len();
    let normal = runs[0].normal;
    let b = BRepBuilder;
    let after = |i: usize| (i + 1) % n;
    let before = |i: usize| (i + n - 1) % n;
    let cut_at = |i: usize| runs[before(i)].blend || runs[i].blend;

    // How a wall's own coordinates change on the way down to the blend.
    let mut shifts = vec![[0.; 2]; n];
    for i in 0..n {
        if !cut_at(i) && !cut_at(after(i)) {
            continue;
        }
        let r = &runs[i];
        let top = brep_tool::pnt(&top_exp::first_vertex(&r.edge, false));
        let (Some(on), at) = brep_tool::surface(&r.wall) else { return Err(no("a wall without a surface")) };
        let pc = &r.on_wall;
        if !at.is_identity() {
            return Err(no("a placed wall"));
        }
        let at = |f: f64| r.ends[0] + f * (r.ends[1] - r.ends[0]);
        let (p, uv) = (r.curve.d0(at(0.5))?.translated(&normal.scaled(-s.down)), pc.d0(at(0.5))?);
        let (u, v) = project_pnt_on_surface(on.as_ref(), Some(&r.wall), None, None, &p).ok_or(no("a wall that does not go down"))?;
        let mut shift = [u - uv.x(), v - uv.y()];
        if let Some(period) = on.is_u_periodic().then(|| on.u_period()).transpose()? {
            shift[0] -= period * (shift[0] / period).round();
        }
        let near = TOL.max(brep_tool::tolerance_edge(&r.edge)).min(1e-6);
        for k in 0..=16 {
            for depth in [0.5, 1.] {
                let (t, uv) = (at(k as f64 / 16.), pc.d0(at(k as f64 / 16.))?);
                let p = r.curve.d0(t)?.translated(&normal.scaled(-s.down * depth));
                if on.d0(uv.x() + shift[0] * depth, uv.y() + shift[1] * depth)?.distance(&p) > near {
                    return Err(no("a wall that does not go straight down"));
                }
            }
        }
        // Nothing else of the wall may lie as high as the blend.
        let start = upright(&runs[before(i)], r)?;
        let end = upright(r, &runs[after(i)])?;
        for e in edges_of(r.wall.as_shape()) {
            if [&r.edge, &start, &end].iter().any(|o| same(o, &e)) {
                continue;
            }
            let (Some(c), _, t0, t1) = brep_tool::curve(&e) else { continue };
            for k in 0..=32 {
                let depth = Vec3::from_points(&c.d0(t0 + (t1 - t0) * k as f64 / 32.)?, &top).dot(&normal);
                if depth < s.down + 1e-6 {
                    return Err(Error::RadiusTooBig("the blend reaches past the end of its wall"));
                }
            }
        }
        shifts[i] = shift;
    }

    // The corners, and the uprights cut back to the blend's depth.
    struct Cut {
        corner: Corner,
        low: Vertex,
        high: Vertex,
        old: Edge,
        short: Edge,
        seam: NewEdge,
    }
    let steps: Vec<f64> = (0..=STEPS).map(|i| i as f64 / STEPS as f64).collect();
    let mut cuts: Vec<Option<Cut>> = vec![];
    for i in 0..n {
        if !cut_at(i) {
            cuts.push(None);
            continue;
        }
        let (from, to) = (&runs[before(i)], &runs[i]);
        let c = corner(from, to, &s)?;
        let (low, high) = (b.make_vertex(&c.points[0], TOL), b.make_vertex(&c.points[STEPS], TOL));
        let old = upright(from, to)?;
        let (Some(line), at, t0, t1) = brep_tool::curve(&old) else { return Err(no("an upright without a curve")) };
        let at_top = |t: f64| Ok::<_, Error>(line.d0(t)?.distance(&brep_tool::pnt(&top_exp::first_vertex(&to.edge, true))) < 1e-5);
        let top_first = at_top(t0)?;
        let along = line.d1(if top_first { t0 } else { t1 })?.d1;
        if !at.is_identity() || !(top_first || at_top(t1)?) || along.crossed(&normal).magnitude() > 1e-9 * along.magnitude() {
            return Err(no("a corner of the rim whose edge does not go straight down"));
        }
        let step = s.down / along.magnitude();
        let (v0, v1) = (top_exp::first_vertex(&old, false), top_exp::last_vertex(&old, false));
        let short = if top_first { NewEdge::cut(&old, [t0 + step, t1], [&low, &v1])? } else { NewEdge::cut(&old, [t0, t1 - step], [&v0, &low])? };
        short.settle(&[&from.wall, &to.wall])?;
        let seam = NewEdge::new(curve3(&steps, &c.points, &c.speeds)?, [0., 1.], [&low, &high])?;
        cuts.push(Some(Cut { corner: c, low, high, old, short: short.edge, seam }));
    }
    let cut = |i: usize| cuts[i].as_ref().ok_or(no("a corner that is not cut"));

    // Each wall below the blend, each blend, and what is left of the flat face.
    let mut history = FilletHistory::default();
    let mut faces: Vec<(Face, Face)> = vec![];
    let mut blends: Vec<Option<Face>> = vec![None; n];
    let mut on_flat: Vec<(Edge, Vec<Edge>)> = vec![];
    for i in 0..n {
        let r = &runs[i];
        let (starts, stops) = (cuts[i].as_ref(), cuts[after(i)].as_ref());
        if starts.is_none() && stops.is_none() {
            continue;
        }
        let forward = r.sense > 0.;
        let instead = |e: &Edge| to_edge(&e.as_shape().oriented(if r.against { Orientation::Reversed } else { Orientation::Forward })).map_err(Error::from);
        let pair = |a: f64, b: f64| if forward { [a, b] } else { [b, a] };
        let turned = |e: &Edge, o: Orientation| to_edge(&e.as_shape().oriented(o)).map_err(Error::from);
        let mut old_new: Vec<(Edge, Vec<Edge>)> = [starts, stops].into_iter().flatten().map(|c| (c.old.clone(), vec![c.short.clone()])).collect();
        if r.blend {
            let (c0, c1) = (cut(i)?, cut(after(i))?);
            for (a, z) in c0.corner.cut.iter().zip(&c1.corner.cut) {
                if (z[0] - a[1]) * r.sense <= 1e-9 {
                    return Err(Error::RadiusTooBig("the blend uses up an edge of the rim"));
                }
            }
            let reach = c0.corner.cut.iter().map(|c| c[1]).chain(c1.corner.cut.iter().map(|c| c[0])).chain(r.ends);
            let range = [reach.clone().fold(f64::INFINITY, f64::min), reach.fold(f64::NEG_INFINITY, f64::max)];
            let (surface, top) = blend_surface(r, &s, range)?;
            let face = b.make_face(Some(Arc::new(Surface::BSpline(surface))), TOL);

            // The rail on the wall: the rim, lower.
            let mut down = Trsf::IDENTITY;
            down.set_translation(&normal.scaled(-s.down));
            let low = Arc::new(r.curve.transformed(&down)?);
            let ends = if forward { [&c0.low, &c1.low] } else { [&c1.low, &c0.low] };
            let foot = NewEdge::new(low, pair(r.ends[0], r.ends[1]), ends)?;
            let pc = &r.on_wall;
            let mut shift = Trsf2d::default();
            shift.set_translation(&Vec2d::new(shifts[i][0], shifts[i][1]));
            foot.lies_on(&r.wall, Arc::new(pc.transformed(&shift)?))?;
            foot.lies_on(&face, line2(range, [range[0], 0.], [range[1], 0.])?)?;
            foot.settle(&[&r.wall, &face])?;

            // The rail on the flat face.
            let (t0, t1) = (c0.corner.cut[STEPS][1], c1.corner.cut[STEPS][0]);
            let ends = if forward { [&c0.high, &c1.high] } else { [&c1.high, &c0.high] };
            let head = NewEdge::new(top, pair(t0, t1), ends)?;
            head.lies_on(&face, line2(range, [range[0], 1.], [range[1], 1.])?)?;
            head.settle(&[&flat, &face])?;

            for (c, own) in [(c0, 1), (c1, 0)] {
                let on: Vec<[f64; 2]> = c.corner.cut.iter().zip(&steps).map(|(c, v)| [c[own], *v]).collect();
                let speed: Vec<[f64; 2]> = c.corner.cut.iter().map(|c| [c[own + 2], 1.]).collect();
                c.seam.lies_on(&face, curve2(&steps, &on, &speed)?)?;
            }
            let wire = b.make_wire();
            let along = if forward { Orientation::Forward } else { Orientation::Reversed };
            for (e, o) in [(&foot.edge, along), (&c1.seam.edge, Orientation::Forward), (&head.edge, along.reverse()), (&c0.seam.edge, Orientation::Reversed)] {
                b.add(wire.as_shape(), turned(e, o)?.as_shape())?;
            }
            wire.as_shape().set_closed(true);
            // The surface's own normal leaves the solid where the parameter grows along the run.
            let face = to_face(&face.as_shape().oriented(along))?;
            b.add(face.as_shape(), wire.as_shape())?;
            history.record_generated(r.edge.as_shape(), face.as_shape().clone());
            old_new.push((r.edge.clone(), vec![instead(&foot.edge)?]));
            on_flat.push((r.edge.clone(), vec![instead(&head.edge)?]));
            blends[i] = Some(face);
        } else {
            // The wall runs up to the rim between the blends' cuts, or past its old ends to them.
            let pc = &r.on_wall;
            let (mut ends, mut vertices) = (r.ends, [top_exp::first_vertex(&r.edge, true), top_exp::last_vertex(&r.edge, true)]);
            for (k, c) in [(0, starts), (1, stops)] {
                let Some(c) = c else { continue };
                ends[k] = c.corner.cut[STEPS][1 - k];
                vertices[k] = c.high.clone();
                let (mut on, mut speed) = (vec![], vec![]);
                for (cut, v) in c.corner.cut.iter().zip(&steps) {
                    let [_, depth, _, d_depth] = s.at(*v);
                    let d = pc.d1(cut[1 - k])?;
                    on.push([d.p.x() + shifts[i][0] * depth / s.down, d.p.y() + shifts[i][1] * depth / s.down]);
                    speed.push([d.d1.x() * cut[3 - k] + shifts[i][0] * d_depth / s.down, d.d1.y() * cut[3 - k] + shifts[i][1] * d_depth / s.down]);
                }
                c.seam.lies_on(&r.wall, curve2(&steps, &on, &speed)?)?;
            }
            if (ends[1] - ends[0]) * r.sense <= 1e-9 {
                return Err(Error::RadiusTooBig("the blends use up an edge of the rim"));
            }
            let [v0, v1] = &vertices;
            let rest = NewEdge::new(r.curve.clone(), pair(ends[0], ends[1]), if forward { [v0, v1] } else { [v1, v0] })?;
            rest.lies_on(&r.wall, r.on_wall.clone())?;
            rest.settle(&[&r.wall, &flat])?;
            on_flat.push((r.edge.clone(), vec![instead(&rest.edge)?]));
            // In the wall the rim runs the other way round; there the seams go up at the run's end
            // and down at its start, so against the rim's own sense they go the same way as it.
            let mut by = vec![instead(&rest.edge)?];
            for (c, up) in [(starts, false), (stops, true)] {
                if let Some(c) = c {
                    let in_wall = if up { Orientation::Forward } else { Orientation::Reversed };
                    let rim_in_wall = if forward != r.against { Orientation::Reversed } else { Orientation::Forward };
                    by.push(turned(&c.seam.edge, in_wall.compose(rim_in_wall))?);
                }
            }
            old_new.push((r.edge.clone(), by));
        }
        // A wall can carry several runs of the rim.
        match faces.iter_mut().find(|(old, _)| old.as_shape().is_same(r.wall.as_shape())) {
            Some(_) => return Err(no("a wall with two edges of the rim")),
            None => faces.push((r.wall.clone(), with_edges(&r.wall, &old_new)?)),
        }
    }
    for (i, c) in cuts.iter().enumerate() {
        let Some(c) = c else { continue };
        let side = |i: usize| blends[i].as_ref().unwrap_or(&runs[i].wall);
        c.seam.settle(&[side(before(i)), side(i)])?;
    }
    faces.push((flat.clone(), with_edges(&flat, &on_flat)?));

    // The solid with the new faces in the old ones' places.
    let blends: Vec<Face> = blends.into_iter().flatten().collect();
    let solid = to_solid_like(input, &faces, &flat, &blends, &[])?;
    let (was, is) = (volume(input), volume(&solid));
    if !(is > 0. && is < was) {
        return Err(Error::NotDone("the rim's blend did not remove material"));
    }
    let valid = Analyzer::new(&solid, true).and_then(|a| a.is_valid(&solid)).map_err(|e| Error::Message(e.to_string()))?;
    if !valid {
        return Err(Error::NotDone("the rim's blend is not valid"));
    }
    for (old, new) in &faces {
        history.record_modified(old.as_shape(), new.as_shape().clone());
    }
    Ok((solid, history))
}

/// `input` with faces replaced, and `more` added to the shell that holds `beside`.
pub(crate) fn to_solid_like(input: &Shape, replace: &[(Face, Face)], beside: &Face, more: &[Face], gone: &[Face]) -> Result<Shape> {
    let b = BRepBuilder;
    let solid = b.make_solid();
    let mut solids = Explorer::find(input, ShapeEnum::Solid);
    let one = solids.current().clone();
    solids.next();
    if solids.more() {
        return Err(no("more than one solid"));
    }
    let mut x = Explorer::find(&one, ShapeEnum::Shell);
    while x.more() {
        let shell = b.make_shell();
        let mut f = Explorer::find(x.current(), ShapeEnum::Face);
        while f.more() {
            if gone.iter().any(|g| g.as_shape().is_same(f.current())) {
                f.next();
                continue;
            }
            let new = replace.iter().find(|(old, _)| old.as_shape().is_same(f.current()));
            b.add(shell.as_shape(), new.map_or(f.current(), |(_, n)| n.as_shape()))?;
            if beside.as_shape().is_same(f.current()) {
                for m in more {
                    b.add(shell.as_shape(), m.as_shape())?;
                }
            }
            f.next();
        }
        shell.as_shape().set_closed(true);
        b.add(solid.as_shape(), shell.as_shape())?;
        x.next();
    }
    Ok(solid.as_shape().clone())
}

pub(crate) fn fillet_rim(input: &Shape, specs: &[FilletEdgeSpec]) -> Result<(Shape, FilletHistory)> {
    let r = specs[0].r1;
    if specs.iter().any(|s| s.variable || s.section.is_some() || s.corner != CornerStyle::Miter || s.r1 != r || s.r2 != r) {
        return Err(no("rounds of one radius with mitred corners"));
    }
    build_without_placements(input, specs, |input, specs| {
        blend_rim(input, &specs.iter().map(|s| &s.edge).collect::<Vec<_>>(), Section { up: r, down: r, round: true })
    })
}

pub(crate) fn chamfer_rim(input: &Shape, specs: &[ChamferEdgeSpec]) -> Result<(Shape, FilletHistory)> {
    build_without_placements(input, specs, |input, specs| {
        let edges: Vec<&Edge> = specs.iter().map(|s| &s.edge).collect();
        let (flat, _) = find_rim(input, &edges)?;
        let mut size: Option<(f64, f64)> = None;
        for s in specs {
            let other = match s.method {
                ChamfMethod::Sym => s.d1,
                ChamfMethod::TwoDist => s.d2,
                ChamfMethod::DistAngle => s.d1 * s.angle.tan(),
            };
            let on_flat = match &s.ref_face {
                _ if s.d1 == other => true,
                Some(f) => f.as_shape().is_same(flat.as_shape()),
                None => return Err(no("an uneven chamfer that names no face")),
            };
            let this = if on_flat { (s.d1, other) } else { (other, s.d1) };
            if s.law.is_some() || size.is_some_and(|o| o != this) {
                return Err(no("chamfers of one size"));
            }
            size = Some(this);
        }
        let (up, down) = size.ok_or(no("no edges"))?;
        blend_rim(input, &edges, Section { up, down, round: false })
    })
}
