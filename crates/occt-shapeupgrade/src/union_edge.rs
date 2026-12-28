//! One edge in place of a chain of edges that run on along one curve, and the check that a merge changed nothing.
//!
//! OCCT's `ShapeUpgrade_UnifySameDomain::MergeSubSeq` and `UnionPCurves` build the merged edge and its curves on the
//! adjacent faces and trust them. Here every curve is held against the edges it replaces before it is used, at the
//! place where those edges stand (a chain can carry a location: the end face of an extrusion is its start face,
//! moved), and a chain that cannot be replaced to within its tolerance stays as it is.

use std::collections::HashMap;
use std::sync::Arc;

use occt_bop::shape_ext::ShapeKey;
use occt_bspl::bsplclib::reparametrize;
use occt_convert::geom2d_convert::curve_to_bspline_curve as curve2d_to_bspline;
use occt_convert::geom_convert::{curve_to_bspline_curve, CompCurveToBSplineCurve};
use occt_convert::ParameterisationType;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d, Line2d, TrimmedCurve2d};
use occt_geom::{Curve, GeomCurve, GeomSurface, HCurve, HSurface, Line, TrimmedCurve};
use occt_gp::{precision, Ax1, Ax2d, Dir, Dir2d, Pnt, Pnt2d, Vec2d, Vec3};
use occt_gprop::brep_gprop;
use occt_shapefix::ShapeFixEdge;
use occt_topo::brep::{tool, CurveRepresentation};
use occt_topo::{top_exp, Builder, Edge, Face, Orientation, Shape, ShapeEnum};

const TAU: f64 = std::f64::consts::TAU;
/// Places at which a curve is held against the ones it replaces, per piece.
const CHECKS: usize = 12;

/// One edge of the chain where it stands: its curve runs from `a` to `b` (`a > b` on an edge the chain takes
/// backwards).
struct Piece {
    curve: HCurve,
    a: f64,
    b: f64,
}

impl Piece {
    fn at(&self, s: f64) -> Option<Pnt> {
        self.curve.d0(self.a + (self.b - self.a) * s).ok()
    }
}

fn travel(e: &Edge, first: f64, last: f64) -> (f64, f64) {
    if e.orientation() == Orientation::Reversed {
        (last, first)
    } else {
        (first, last)
    }
}

fn piece(e: &Edge) -> Option<Piece> {
    let (c, f, l) = tool::curve_transformed(e).ok()?;
    let mut curve = c?;
    while let Curve::Trimmed(t) = curve.as_ref() {
        curve = t.basis_curve().clone();
    }
    let (a, b) = travel(e, f, l);
    Some(Piece { curve, a, b })
}

/// The merged edge, forward along the chain, with a curve on every adjacent face that needs one; nothing when the
/// chain is not one curve to within its own tolerance.
pub(crate) fn union_edge(chain: &[Edge], faces: &[Face], lin_tol: f64, concat_bsplines: bool) -> Option<Edge> {
    let (first, last) = (chain.first()?, chain.last()?);
    if chain.len() < 2 {
        return None;
    }
    let v_first = top_exp::first_vertex(first, true);
    let v_last = top_exp::last_vertex(last, true);
    let closed = v_first.is_same(&v_last);
    let tol = chain.iter().map(tool::tolerance_edge).fold(lin_tol, f64::max);
    let pieces: Vec<Piece> = chain.iter().map(piece).collect::<Option<_>>()?;
    let (curve, joints) = joined_curve(&pieces, closed, lin_tol, concat_bsplines)?;

    for (p, t) in pieces.iter().zip(joints.windows(2)) {
        for k in 0..=CHECKS {
            let s = k as f64 / CHECKS as f64;
            if p.at(s)?.distance(&curve.d0(t[0] + (t[1] - t[0]) * s).ok()?) > tol {
                return None;
            }
        }
    }
    let (t0, t1) = (joints[0], *joints.last()?);
    for (v, t) in [(&v_first, t0), (&v_last, t1)] {
        if tool::pnt(v).distance(&curve.d0(t).ok()?) > tool::tolerance_vertex(v).max(tol) {
            return None;
        }
    }

    let bb = Builder;
    let edge = bb.make_edge(Some(curve.clone()), tol);
    bb.range(&edge, t0, t1, false).ok()?;
    bb.add(edge.as_shape(), v_first.oriented(Orientation::Forward).as_shape()).ok()?;
    bb.add(edge.as_shape(), v_last.oriented(Orientation::Reversed).as_shape()).ok()?;

    for face in faces {
        let fwd = face.oriented(Orientation::Forward);
        let (surf, _) = tool::surface(&fwd);
        // a plane's curves are read off the curves in space
        if tool::is_plane(surf.as_ref()) {
            continue;
        }
        let pcurve = |other_side: bool| union_pcurve(chain, other_side, &fwd, &curve, &joints, tol);
        if chain.iter().any(|e| tool::is_closed_on_face(e, &fwd)) {
            bb.update_edge_pcurves_face(&edge, Some(pcurve(false)?), Some(pcurve(true)?), &fwd, tol).ok()?;
        } else {
            bb.update_edge_pcurve_face(&edge, Some(pcurve(false)?), &fwd, tol).ok()?;
        }
        bb.range_face(&edge, &fwd, t0, t1).ok()?;
    }
    edge.as_shape().set_closed(closed);
    Some(edge)
}

/// The one curve the pieces lie on, with its parameter at each of their ends.
fn joined_curve(pieces: &[Piece], closed: bool, lin_tol: f64, concat_bsplines: bool) -> Option<(HCurve, Vec<f64>)> {
    let head = &pieces[0];
    match head.curve.as_ref() {
        Curve::Line(_) => {
            let (p0, p1) = (head.at(0.0)?, pieces.last()?.at(1.0)?);
            let run = Vec3::from_points(&p0, &p1);
            if run.magnitude() <= lin_tol {
                return None;
            }
            let dir = Dir::from_vec(run).ok()?;
            let along = |p: Pnt| Vec3::from_points(&p0, &p).dot(&Vec3::from_dir(&dir));
            let mut joints = vec![0.0];
            for p in pieces {
                joints.push(along(p.at(1.0)?));
            }
            rising(&joints)?;
            Some((Arc::new(Curve::Line(Line::from_pnt_dir(p0, dir))), joints))
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let mut conic = (*head.curve).clone();
            let mut start = head.a;
            if head.a > head.b {
                start = conic.reversed_parameter(head.a);
                conic.reverse();
            }
            start = start.rem_euclid(TAU);
            let mut joints = vec![start];
            for p in pieces {
                joints.push(joints.last()? + (p.b - p.a).abs());
            }
            let turn = joints.last()? - start;
            if turn > TAU * (1.0 + 1e-12) + lin_tol.min(1e-7) {
                return None;
            }
            if closed {
                *joints.last_mut()? = start + TAU;
                // a whole circle starts at its vertex
                if let Curve::Circle(c) = &conic {
                    let axis = Ax1::new(*c.location(), *c.position().direction());
                    conic.rotate(&axis, start).ok()?;
                    joints.iter_mut().for_each(|t| *t -= start);
                }
            }
            rising(&joints)?;
            Some((Arc::new(conic), joints))
        }
        Curve::BSpline(_) | Curve::Bezier(_) if concat_bsplines => {
            let mut whole = CompCurveToBSplineCurve::new(ParameterisationType::RationalC1);
            let mut joints = Vec::new();
            for p in pieces {
                let part = TrimmedCurve::new(p.curve.clone(), p.a.min(p.b), p.a.max(p.b), true, false).ok()?;
                let mut part = curve_to_bspline_curve(&Curve::Trimmed(part), ParameterisationType::RationalC1).ok()?;
                if p.a > p.b {
                    part.reverse();
                }
                if !whole.add(&Curve::BSpline(part), lin_tol, true, true, 0).ok()? {
                    return None;
                }
                let so_far = whole.bspline_curve()?;
                if joints.is_empty() {
                    joints.push(so_far.first_parameter());
                }
                joints.push(so_far.last_parameter());
            }
            rising(&joints)?;
            Some((Arc::new(Curve::BSpline(whole.bspline_curve()?.clone())), joints))
        }
        _ => None,
    }
}

fn rising(joints: &[f64]) -> Option<()> {
    joints.windows(2).all(|t| t[1] - t[0] > precision::p_confusion()).then_some(())
}

/// The merged edge's curve on a face, from the chain's own curves there: `other_side` for the second curve of a seam.
fn union_pcurve(
    chain: &[Edge],
    other_side: bool,
    face: &Face,
    curve: &HCurve,
    joints: &[f64],
    tol: f64,
) -> Option<HCurve2d> {
    let mut parts: Vec<(HCurve2d, f64, f64)> = Vec::new();
    for e in chain {
        let on_side = if other_side { e.reversed() } else { e.clone() };
        let (c, f, l, _) = tool::curve_on_surface(&on_side, face);
        let mut c = c?;
        while let Curve2d::Trimmed(t) = c.as_ref() {
            c = t.basis_curve().clone();
        }
        let (a, b) = travel(e, f, l);
        parts.push((c, a, b));
    }
    let start = parts[0].0.d0(parts[0].1).ok()?;
    let end = parts.last().and_then(|(c, _, b)| c.d0(*b).ok())?;
    let (t0, t1) = (joints[0], *joints.last()?);

    // the same place on the surface, not a period away, wherever a piece begins
    let follows = |c: &HCurve2d| -> bool {
        parts.iter().zip(joints).all(|((p, a, _), &t)| match (p.d0(*a), c.d0(t)) {
            (Ok(p), Ok(q)) => (p.x() - q.x()).abs() < 0.1 * TAU && (p.y() - q.y()).abs() < 0.1 * TAU || p.distance(&q) < 1e-3,
            _ => false,
        })
    };
    let fits = |c: HCurve2d| (follows(&c) && lies_on(&c, face, curve, t0, t1, chain.len(), tol)).then_some(c);
    straight(start, end, t0, t1)
        .and_then(fits)
        .or_else(|| concatenated(&parts, joints).and_then(fits))
        .or_else(|| projected(face, curve, t0, t1, start).and_then(fits))
}

/// Whether a curve on a face keeps to a curve in space, parameter for parameter.
fn lies_on(c: &HCurve2d, face: &Face, curve: &HCurve, t0: f64, t1: f64, pieces: usize, tol: f64) -> bool {
    let (Some(surf), loc) = tool::surface(face) else { return false };
    let n = CHECKS * pieces;
    (0..=n).all(|k| {
        let t = t0 + (t1 - t0) * k as f64 / n as f64;
        let on_face = c.d0(t).ok().and_then(|q| surf.d0(q.x(), q.y()).ok()).map(|p| p.transformed(loc.transformation()));
        matches!((on_face, curve.d0(t)), (Some(p), Ok(q)) if p.distance(&q) <= tol)
    })
}

/// The straight run from `p` at `t0` to `q` at `t1`.
fn straight(p: Pnt2d, q: Pnt2d, t0: f64, t1: f64) -> Option<HCurve2d> {
    let (du, dv) = ((q.x() - p.x()) / (t1 - t0), (q.y() - p.y()) / (t1 - t0));
    let speed = du.hypot(dv);
    if speed * (t1 - t0) <= precision::p_confusion() {
        return None;
    }
    if (speed - 1.0).abs() * (t1 - t0) < 1e-11 {
        let start = Pnt2d::new(p.x() - du * t0, p.y() - dv * t0);
        return Some(Arc::new(Curve2d::Line(Line2d::from_pnt_dir(start, Dir2d::new(du, dv).ok()?))));
    }
    let run = BSplineCurve2d::new(vec![p, q], vec![t0, t1], vec![2, 2], 1, false).ok()?;
    Some(Arc::new(Curve2d::BSpline(run)))
}

/// The pieces' curves as one B-spline, each over its own part of the merged edge's range.
fn concatenated(parts: &[(HCurve2d, f64, f64)], joints: &[f64]) -> Option<HCurve2d> {
    let mut splines = Vec::new();
    for ((c, a, b), t) in parts.iter().zip(joints.windows(2)) {
        let trimmed = TrimmedCurve2d::new(c.clone(), a.min(*b), a.max(*b), true, false).ok()?;
        let mut s = curve2d_to_bspline(&Curve2d::Trimmed(trimmed), ParameterisationType::RationalC1).ok()?;
        if a > b {
            s.reverse();
        }
        let mut knots = s.knots().to_vec();
        reparametrize(t[0], t[1], &mut knots);
        s.set_knots(&knots).ok()?;
        splines.push(s);
    }
    let degree = splines.iter().map(|s| s.degree()).max()?;
    let (mut poles, mut weights, mut knots, mut mults) = (Vec::<Pnt2d>::new(), Vec::<f64>::new(), Vec::new(), Vec::new());
    for s in &mut splines {
        s.increase_degree(degree).ok()?;
        let (p, w, k, m) = (s.poles(), s.weights(), s.knots(), s.multiplicities());
        if poles.is_empty() {
            (poles, weights, knots, mults) = (p, w, k.to_vec(), m.to_vec());
            continue;
        }
        let scale = weights.last()? / w[0];
        poles.extend(&p[1..]);
        weights.extend(w[1..].iter().map(|x| x * scale));
        *mults.last_mut()? = degree;
        knots.extend(&k[1..]);
        mults.extend(&m[1..]);
    }
    let whole = BSplineCurve2d::new_rational(poles, weights, knots, mults, degree, false).ok()?;
    Some(Arc::new(Curve2d::BSpline(whole)))
}

/// The curve in space projected onto the face's surface, on the turn of the surface that starts near `near`.
fn projected(face: &Face, curve: &HCurve, t0: f64, t1: f64, near: Pnt2d) -> Option<HCurve2d> {
    let (surf, loc) = tool::surface(face);
    let surf = surf?;
    let local: HCurve = if loc.is_identity() {
        curve.clone()
    } else {
        Arc::new(curve.transformed(loc.inverted().transformation()).ok()?)
    };
    let mut fix = ShapeFixEdge::new();
    fix.projector_mut().init_surface(surf.clone(), precision::confusion());
    let mut c = (*fix.projector_mut().perform(&local, t0, t1, -1.0, -1.0)?).clone();
    let at = c.d0(t0).ok()?;
    let turns = |x: f64, x0: f64, period: Option<f64>| period.map_or(0.0, |p| ((x0 - x) / p).round() * p);
    let (up, vp) = (periodic(&surf, true), periodic(&surf, false));
    let (du, dv) = (turns(at.x(), near.x(), up), turns(at.y(), near.y(), vp));
    if du != 0.0 || dv != 0.0 {
        c.translate(&Vec2d::new(du, dv)).ok()?;
    }
    Some(Arc::new(c))
}

fn periodic(s: &HSurface, u: bool) -> Option<f64> {
    match (u, s.is_u_periodic(), s.is_v_periodic()) {
        (true, true, _) => s.u_period().ok(),
        (false, _, true) => s.v_period().ok(),
        _ => None,
    }
}

/// Gives `edge` a curve on `face` (one of several faces of one surface merged into it), checked against its curve in
/// space. False when it has none and none could be made to within its tolerance.
pub(crate) fn give_pcurve(edge: &Edge, face: &Face) -> bool {
    if tool::degenerated(edge) || tool::curve_on_surface(edge, face).0.is_some() {
        return true;
    }
    let Ok((Some(curve), f, l)) = tool::curve_transformed(edge) else { return false };
    let (Some(surf), loc) = tool::surface(face) else { return false };
    let back = loc.inverted();
    let mut place = occt_shapeanalysis::shape_analysis::ShapeAnalysisSurface::new(surf.clone());
    let mut uv = |t: f64| -> Option<Pnt2d> {
        Some(place.value_of_uv(curve.d0(t).ok()?.transformed(back.transformation()), precision::confusion()))
    };
    let (Some(p), Some(m), Some(mut q)) = (uv(f), uv(0.5 * (f + l)), uv(l)) else { return false };
    // the end on the same turn as the way there: through the middle, by less than half a turn each time
    let onto = |x: f64, from: f64, period: Option<f64>| period.map_or(x, |t| x - ((x - from) / t).round() * t);
    let (up, vp) = (periodic(&surf, true), periodic(&surf, false));
    let m = Pnt2d::new(onto(m.x(), p.x(), up), onto(m.y(), p.y(), vp));
    q = Pnt2d::new(onto(q.x(), m.x(), up), onto(q.y(), m.y(), vp));
    let tol = tool::tolerance_edge(edge).max(precision::confusion());
    let fits = |c: HCurve2d| lies_on(&c, face, &curve, f, l, 2, tol).then_some(c);
    let made = straight(p, q, f, l)
        .and_then(fits)
        .or_else(|| carried_over(edge, p, f).into_iter().find_map(fits))
        .or_else(|| projected(face, &curve, f, l, p).and_then(fits));
    let Some(c) = made else {
        return false;
    };
    let bb = Builder;
    bb.update_edge_pcurve_face(edge, Some(c), face, tol).is_ok() && bb.range_face(edge, face, f, l).is_ok()
}

/// The curves the edge has on other surfaces, put with their start (at `f`) to `p`, as they are and mirrored: on two
/// cylinders, cones or spheres that are the same one but for where their parameters start and which way they run,
/// one of these is exactly the edge's curve on the other. (A curve projected anew is only as close as its points
/// make it, which can be just more than the edge's tolerance.) To be checked by the caller.
fn carried_over(edge: &Edge, p: Pnt2d, f: f64) -> Vec<HCurve2d> {
    let own: Vec<HCurve2d> = edge.as_shape().tshape().and_then(|t| {
        let data = t.edge_data()?;
        let on = data.curves.iter().filter_map(|c| match c {
            CurveRepresentation::CurveOnSurface { pcurve, .. } => Some(pcurve.clone()),
            _ => None,
        });
        Some(on.collect())
    }).unwrap_or_default();
    let mut out = Vec::new();
    for c in own {
        for (across_u, across_v) in [(false, false), (true, false), (false, true), (true, true)] {
            let mut c = (*c).clone();
            let mirrored = |c: &mut Curve2d, yes: bool, axis: Dir2d| {
                !yes || c.mirror_ax2d(&Ax2d::new(Pnt2d::new(0.0, 0.0), axis)).is_ok()
            };
            if !mirrored(&mut c, across_u, Dir2d::DY) || !mirrored(&mut c, across_v, Dir2d::DX) {
                continue;
            }
            let Ok(at) = c.d0(f) else { continue };
            if c.translate(&Vec2d::new(p.x() - at.x(), p.y() - at.y())).is_ok() {
                out.push(Arc::new(c));
            }
        }
    }
    out
}

/// The curves of `wires` on `face`, each brought by whole periods onto the turn where the one before it ended, and
/// each wire onto the turn of the widest. Faces cut from one cylinder may lie on different turns of it, and a wire
/// through their curves as they stand does not close. `None` when they all stand right, or when an edge runs along
/// the seam (it has two curves, and which one is meant is not told by where the wire came from).
pub(crate) fn onto_one_turn(wires: &[Shape], face: &Face) -> Option<Vec<(Edge, HCurve2d, f64, f64)>> {
    let surf = tool::surface(face).0?;
    let periods = [periodic(&surf, true), periodic(&surf, false)];
    if periods == [None, None] {
        return None;
    }
    let turns = |x: [f64; 2], to: [f64; 2]| {
        [0, 1].map(|k| periods[k].map_or(0.0, |p| ((to[k] - x[k]) / p).round() * p))
    };
    let mut walked = Vec::new();
    for w in wires {
        let mut at: Option<[f64; 2]> = None;
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        let mut edges = Vec::new();
        for e in crate::children(w).iter().filter_map(crate::as_edge) {
            if tool::is_closed_on_face(&e, face) {
                return None;
            }
            let (Some(c), f, l, _) = tool::curve_on_surface(&e, face) else { return None };
            let uv = |t: f64| c.d0(t).ok().map(|p| [p.x(), p.y()]);
            let ends = if e.orientation() == Orientation::Reversed { [l, f] } else { [f, l] };
            let by = turns(uv(ends[0])?, at.unwrap_or(uv(ends[0])?));
            for i in 0..=8 {
                let q = uv(f + (l - f) * f64::from(i) / 8.0)?;
                for k in 0..2 {
                    (lo[k], hi[k]) = (lo[k].min(q[k] + by[k]), hi[k].max(q[k] + by[k]));
                }
            }
            at = uv(ends[1]).map(|q| [q[0] + by[0], q[1] + by[1]]);
            edges.push((e, c, f, l, by));
        }
        walked.push((edges, lo, hi));
    }
    let width = |(_, lo, hi): &(Vec<_>, [f64; 2], [f64; 2])| (hi[0] - lo[0]) * (hi[1] - lo[1]);
    let widest = walked.iter().max_by(|a, b| width(a).total_cmp(&width(b)))?;
    let middle = |lo: [f64; 2], hi: [f64; 2]| [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
    let to = middle(widest.1, widest.2);
    let mut any = false;
    let mut out = Vec::new();
    for (edges, lo, hi) in walked {
        let all = turns(middle(lo, hi), to);
        for (e, c, f, l, by) in edges {
            let by = [by[0] + all[0], by[1] + all[1]];
            let mut c = c;
            if by != [0.0, 0.0] {
                any = true;
                let mut moved = (*c).clone();
                moved.translate(&Vec2d::new(by[0], by[1])).ok()?;
                c = Arc::new(moved);
            }
            out.push((e, c, f, l));
        }
    }
    any.then_some(out)
}

/// Whether `after` covers what `before` did, the same side out: the same area, and no flux through the two together
/// with one of them turned round (they bound nothing between them, so a solid keeps its volume). To within what the
/// edges' tolerances leave open; faces that cannot be measured are not the same.
///
/// The two are measured together because the flux through an open set of faces depends on where it is taken from, and
/// `brep_gprop` takes it from the mean of the vertices, which a merge moves.
pub(crate) fn same_cover(before: &[Shape], after: &[Shape]) -> bool {
    if before.is_empty() && after.is_empty() {
        return true;
    }
    let compound = |faces: &mut dyn Iterator<Item = Shape>| -> Option<Shape> {
        let all = Builder.make_compound();
        for f in faces {
            Builder.add(all.as_shape(), &f).ok()?;
        }
        Some(all.as_shape().clone())
    };
    let measured = || -> Option<(f64, f64, f64)> {
        let old = compound(&mut before.iter().cloned())?;
        let new = compound(&mut after.iter().cloned())?;
        let both = compound(&mut before.iter().cloned().chain(after.iter().map(Shape::reversed)))?;
        let area = |s: &Shape| Some(brep_gprop::surface_properties_eps(s, 1e-8, false).ok()?.0.mass());
        let between = brep_gprop::volume_properties_eps(&both, 1e-8, false, false).ok()?.0.mass();
        Some((area(&old)?, area(&new)?, between))
    };
    let Some((old, new, between)) = measured() else { return false };
    let (open, reach) = open_and_reach(before.iter().chain(after));
    let slack = open + 1e-7 * old.abs();
    (old - new).abs() <= slack && between.abs() <= slack * reach
}

/// The area the edges' tolerances leave open, and how far across the faces are.
fn open_and_reach<'a>(faces: impl Iterator<Item = &'a Shape>) -> (f64, f64) {
    let mut open = 0.0;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for f in faces {
        let mut ex = top_exp::Explorer::new(f, ShapeEnum::Edge, ShapeEnum::Shape);
        while ex.more() {
            if let Some(e) = crate::as_edge(ex.current()) {
                if let Ok((Some(c), a, b)) = tool::curve_transformed(&e) {
                    let at: Vec<Pnt> = (0..=8).filter_map(|k| c.d0(a + (b - a) * k as f64 / 8.0).ok()).collect();
                    open += tool::tolerance_edge(&e) * at.windows(2).map(|p| p[0].distance(&p[1])).sum::<f64>();
                    for p in &at {
                        for (k, x) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
                            (lo[k], hi[k]) = (lo[k].min(x), hi[k].max(x));
                        }
                    }
                }
            }
            ex.next();
        }
    }
    let reach = (0..3).map(|k| (hi[k] - lo[k]).max(0.0).powi(2)).sum::<f64>().sqrt();
    (open, if reach.is_finite() { reach } else { 0.0 })
}

/// The faces of one shape that the other does not have, each way round.
pub(crate) fn changed_faces(before: &Shape, after: &Shape) -> (Vec<Shape>, Vec<Shape>) {
    let list = |s: &Shape| {
        let mut v = Vec::new();
        let mut ex = top_exp::Explorer::new(s, ShapeEnum::Face, ShapeEnum::Shape);
        while ex.more() {
            v.push(ex.current().clone());
            ex.next();
        }
        v
    };
    let key = |f: &Shape| (ShapeKey(f.clone()), f.orientation() == Orientation::Reversed);
    let (old, new) = (list(before), list(after));
    let mut kept: HashMap<_, usize> = HashMap::new();
    for f in &old {
        *kept.entry(key(f)).or_default() += 1;
    }
    let mut take = |f: &Shape| match kept.get_mut(&key(f)) {
        Some(n) if *n > 0 => {
            *n -= 1;
            true
        }
        _ => false,
    };
    let added: Vec<Shape> = new.into_iter().filter(|f| !take(f)).collect();
    let gone = old.into_iter().filter(|f| take(f)).collect();
    (gone, added)
}
