//! Booleans of flat-faced solids that graze each other. Not in OCCT.
//!
//! Where a face of one solid lies at a tiny angle to a face of the other, they are within tolerance of each other
//! over a long stretch beside the line they cross in: 0.2 mm at 1e-6 rad and a tolerance of 1e-7. The pave filler
//! asks of each pair of vertices, edges and faces whether it is within tolerance, and there the answers contradict
//! each other: a vertex swallows the whole stretch (by millimetres), or a face is lost.
//!
//! Here nothing is decided by a tolerance. All of the topology follows from three kinds of signs, each worked out
//! once and kept: the side of a plane a vertex is on, the order of two crossings along the line two planes share, and
//! which way that line runs. So the faces fit together whatever the angle is. Planes that are the same within
//! tolerance are told apart by moving the second solid's by an infinitesimal, in or out as the operation needs it.
//! Only then are parts too small to keep (within tolerance of a point or a segment) collapsed.
//!
//! The outcome is checked (volumes that add up, a closed shell, `BRepCheck`), and `None` sends the caller to the
//! pave filler.

use std::collections::{HashMap, HashSet};

use occt_brepbuilder::{MakeEdge, MakeVertex};
use occt_check::Analyzer;
use occt_geom::{Curve, HSurface, Surface};
use occt_gp::{precision, Pnt};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::top_loc::Location;
use occt_topo::{Builder, Edge, Face, Orientation, Shape, ShapeEnum, Vertex};

use crate::bopalgo::Operation;
use crate::history::History;
use crate::shape_ext::ShapeKey;

type V3 = [f64; 3];

/// The sine of the angle under which an edge grazes a face.
const GRAZING: f64 = 2e-3;

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn mul(a: V3, s: f64) -> V3 {
    a.map(|x| x * s)
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn xyz(p: Pnt) -> V3 {
    [p.x(), p.y(), p.z()]
}

struct Corner {
    p: V3,
    shape: Vertex,
    faces: Vec<usize>,
}

struct Side {
    v: [usize; 2],
    shape: Edge,
    faces: Vec<usize>,
}

struct Flat {
    /// Out of the solid.
    n: V3,
    o: V3,
    /// Does the surface's own normal point out of the solid?
    along: bool,
    surface: HSurface,
    place: Location,
    shape: Face,
    /// The boundary, the face on its left as seen from outside: edge, and whether it runs from its first vertex.
    rim: Vec<(usize, bool)>,
    lo: V3,
    hi: V3,
}

struct Solid {
    shape: Shape,
    corners: Vec<Corner>,
    sides: Vec<Side>,
    flats: Vec<Flat>,
}

impl Solid {
    /// The one solid of `s`, if all its faces are flat, all its edges straight, and nothing else is in `s`.
    fn read(s: &Shape) -> Option<Solid> {
        if s.is_null() {
            return None;
        }
        let mut solids = Explorer::find(s, ShapeEnum::Solid);
        if !solids.more() {
            return None;
        }
        let solid = solids.current().clone();
        solids.next();
        if solids.more() || Explorer::new(s, ShapeEnum::Vertex, ShapeEnum::Solid).more() {
            return None;
        }
        let mut found = Vec::new();
        let mut faces = Explorer::find(&solid, ShapeEnum::Face);
        while faces.more() {
            let f = Face::from_shape_unchecked(faces.current().clone());
            faces.next();
            let (surface, place) = bt::surface(&f);
            match surface {
                Some(s) if matches!(*s, Surface::Plane(_)) => found.push((f, s, place)),
                _ => return None,
            }
        }
        let mut me = Solid { shape: solid, corners: vec![], sides: vec![], flats: vec![] };
        let mut corner_at: HashMap<ShapeKey, usize> = HashMap::new();
        let mut side_at: HashMap<ShapeKey, usize> = HashMap::new();
        for (f, surface, place) in found {
            let i = me.flats.len();
            let Surface::Plane(plane) = &*surface else { return None };
            let at = |u: f64, v: f64| {
                let a = plane.position();
                let p = add(xyz(*a.location()), add(mul(dir(a.x_direction()), u), mul(dir(a.y_direction()), v)));
                let p = Pnt::new(p[0], p[1], p[2]);
                xyz(if place.is_identity() { p } else { p.transformed(place.transformation()) })
            };
            let o = at(0., 0.);
            let n = cross(sub(at(1., 0.), o), sub(at(0., 1.), o));
            let n = mul(n, 1. / norm(n));
            let along = match f.as_shape().orientation() {
                Orientation::Forward => true,
                Orientation::Reversed => false,
                _ => return None,
            };
            let mut rim = Vec::new();
            let mut edges = Explorer::find(f.as_shape(), ShapeEnum::Edge);
            while edges.more() {
                let e = Edge::from_shape_unchecked(edges.current().clone());
                edges.next();
                let first = match e.as_shape().orientation() {
                    Orientation::Forward => true,
                    Orientation::Reversed => false,
                    _ => return None,
                };
                let k = match side_at.get(&ShapeKey(e.as_shape().clone())) {
                    Some(&k) => k,
                    None => {
                        if !matches!(bt::curve(&e).0.as_deref(), Some(Curve::Line(_))) {
                            return None;
                        }
                        let (v1, v2) = top_exp::vertices(&e, false);
                        let mut v = [0; 2];
                        for (to, x) in v.iter_mut().zip([v1, v2]) {
                            if x.as_shape().is_null() {
                                return None;
                            }
                            *to = *corner_at.entry(ShapeKey(x.as_shape().clone())).or_insert_with(|| {
                                me.corners.push(Corner { p: xyz(bt::pnt(&x)), shape: x, faces: vec![] });
                                me.corners.len() - 1
                            });
                        }
                        if v[0] == v[1] {
                            return None;
                        }
                        side_at.insert(ShapeKey(e.as_shape().clone()), me.sides.len());
                        me.sides.push(Side { v, shape: e, faces: vec![] });
                        me.sides.len() - 1
                    }
                };
                me.sides[k].faces.push(i);
                rim.push((k, first));
            }
            if rim.len() < 3 {
                return None;
            }
            let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
            for &(e, _) in &rim {
                for v in me.sides[e].v {
                    let c = &mut me.corners[v];
                    if !c.faces.contains(&i) {
                        c.faces.push(i);
                    }
                    for k in 0..3 {
                        lo[k] = lo[k].min(c.p[k]);
                        hi[k] = hi[k].max(c.p[k]);
                    }
                    if dot(n, sub(c.p, o)).abs() > 1e-6 {
                        return None;
                    }
                }
            }
            let n = if along { n } else { mul(n, -1.) };
            me.flats.push(Flat { n, o, along, surface, place, shape: f, rim, lo, hi });
        }
        // Every edge between two faces that run along it in opposite directions.
        let mut runs = vec![[0u32; 2]; me.sides.len()];
        for f in &me.flats {
            for &(e, first) in &f.rim {
                runs[e][first as usize] += 1;
            }
        }
        (runs.iter().all(|r| *r == [1, 1]) && me.sides.iter().all(|s| s.faces.len() == 2) && me.volume() > 0.).then_some(me)
    }

    fn off(&self, f: usize, p: V3) -> f64 {
        dot(self.flats[f].n, sub(p, self.flats[f].o))
    }

    /// The boundary of a face as pairs of points.
    fn runs(&self, f: usize) -> impl Iterator<Item = [V3; 2]> + '_ {
        self.flats[f].rim.iter().map(|&(e, first)| {
            let [a, b] = self.sides[e].v.map(|v| self.corners[v].p);
            if first { [a, b] } else { [b, a] }
        })
    }

    fn volume(&self) -> f64 {
        let o = self.corners[0].p;
        (0..self.flats.len()).map(|f| cone(o, self.corners[self.sides[self.flats[f].rim[0].0].v[0]].p, self.runs(f)).0).sum()
    }

    fn area(&self) -> f64 {
        (0..self.flats.len())
            .map(|f| norm(cone(self.flats[f].o, self.corners[self.sides[self.flats[f].rim[0].0].v[0]].p, self.runs(f)).1))
            .sum()
    }

    /// The faces that `p` is on, or nearly.
    fn near_planes(&self, p: V3, tol: f64) -> Vec<usize> {
        let gap = 10. * tol;
        let near = |f: &usize| {
            let x = &self.flats[*f];
            self.off(*f, p).abs() < gap && (0..3).all(|k| x.lo[k] - gap < p[k] && p[k] < x.hi[k] + gap)
        };
        (0..self.flats.len()).filter(near).collect()
    }

    /// A point close to `p` that is well outside the planes of these faces, or well inside where it says so.
    fn beside(&self, p: V3, sides: &[(usize, bool)]) -> Option<V3> {
        let short = self.sides.iter().map(|s| norm(sub(self.corners[s.v[0]].p, self.corners[s.v[1]].p))).fold(f64::MAX, f64::min);
        let step = (1e-3 * short).min(1e-3);
        // One of each plane, and then the shortest way to the right side of all: a sum of their normals.
        let mut of: Vec<(V3, f64)> = Vec::new();
        for &(f, out) in sides {
            let n = self.flats[f].n;
            let by = (if out { step } else { -step }) - self.off(f, p);
            match of.iter().find(|x| dot(x.0, n).abs() > 1. - 1e-6) {
                Some(x) if (x.1 * dot(x.0, n)) * by > 0. => {}
                Some(_) => return None,
                None => of.push((n, by)),
            }
        }
        if !of.is_empty() && step < 100. * precision::confusion() {
            return None;
        }
        Some(add(p, shift(&of)?))
    }

    /// Is `p` inside? By the angle the faces are seen under; none where it is too near to the boundary to tell.
    fn holds(&self, p: V3) -> Option<bool> {
        let mut angle = 0.;
        for f in 0..self.flats.len() {
            let apex = sub(self.corners[self.sides[self.flats[f].rim[0].0].v[0]].p, p);
            for [a, b] in self.runs(f) {
                let (a, b) = (sub(a, p), sub(b, p));
                let (x, y, z) = (norm(apex), norm(a), norm(b));
                let up = dot(apex, cross(a, b));
                let down = x * y * z + dot(apex, a) * z + dot(a, b) * x + dot(b, apex) * y;
                angle += 2. * up.atan2(down);
            }
        }
        let turns = angle / (4. * std::f64::consts::PI);
        ((turns - turns.round()).abs() < 1e-6).then_some(turns.round() != 0.)
    }
}

fn dir(d: &occt_gp::Dir) -> V3 {
    [d.x(), d.y(), d.z()]
}

/// The shortest way that goes `by` along each of up to three directions.
fn shift(of: &[(V3, f64)]) -> Option<V3> {
    let k = of.len();
    if k > 3 {
        return None;
    }
    let mut m = [[0.; 4]; 3];
    for i in 0..k {
        for j in 0..k {
            m[i][j] = dot(of[i].0, of[j].0);
        }
        m[i][3] = of[i].1;
    }
    // A Gram matrix: no pivoting needed.
    for i in 0..k {
        if m[i][i] < 1e-6 {
            return None;
        }
        for r in (0..k).filter(|&r| r != i) {
            let t = m[r][i] / m[i][i];
            for c in 0..4 {
                m[r][c] -= t * m[i][c];
            }
        }
    }
    Some((0..k).fold([0.; 3], |q, i| add(q, mul(of[i].0, m[i][3] / m[i][i]))))
}

/// The volume between the point `o` and the flat polygon with these `runs` (one of its points is `r`), and its area
/// as a vector.
fn cone(o: V3, r: V3, runs: impl Iterator<Item = [V3; 2]>) -> (f64, V3) {
    let mut area = [0.; 3];
    for [a, b] in runs {
        area = add(area, cross(sub(a, r), sub(b, r)));
    }
    let area = mul(area, 0.5);
    (dot(sub(r, o), area) / 3., area)
}

/// The pairs of boxes less than `gap` apart.
fn near(a: &[(V3, V3)], b: &[(V3, V3)], gap: f64) -> Vec<(usize, usize)> {
    let order = |s: &[(V3, V3)]| {
        let mut o: Vec<usize> = (0..s.len()).collect();
        o.sort_by(|&i, &j| s[i].0[0].total_cmp(&s[j].0[0]));
        o
    };
    let (oa, ob) = (order(a), order(b));
    let widest = b.iter().map(|x| x.1[0] - x.0[0]).fold(0., f64::max);
    let mut from = 0;
    let mut out = Vec::new();
    for i in oa {
        let (lo, hi) = a[i];
        while from < ob.len() && b[ob[from]].0[0] < lo[0] - gap - widest {
            from += 1;
        }
        for &j in &ob[from..] {
            let (l, h) = b[j];
            if l[0] > hi[0] + gap {
                break;
            }
            if (0..3).all(|k| l[k] <= hi[k] + gap && lo[k] <= h[k] + gap) {
                out.push((i, j));
            }
        }
    }
    out
}

/// Does an edge of `a` run by a face of `b` under a tiny angle, so close that it is within tolerance for a long way?
fn grazes(a: &Solid, b: &Solid, tol: f64) -> bool {
    let sides: Vec<_> = a
        .sides
        .iter()
        .map(|s| {
            let [p, q] = s.v.map(|v| a.corners[v].p);
            ([0, 1, 2].map(|k| p[k].min(q[k])), [0, 1, 2].map(|k| p[k].max(q[k])))
        })
        .collect();
    let flats: Vec<_> = b.flats.iter().map(|f| (f.lo, f.hi)).collect();
    let by = 100. * tol;
    near(&sides, &flats, by).into_iter().any(|(e, f)| {
        let [p, q] = a.sides[e].v.map(|v| a.corners[v].p);
        let (d0, d1) = (b.off(f, p), b.off(f, q));
        (d1 - d0).abs() < GRAZING * norm(sub(q, p)) && d0.min(d1) < by && d0.max(d1) > -by && (d1 - d0).abs() > 0.1 * tol
    })
}

/// A vertex of the result: a corner of either solid, or where an edge of one crosses a face of the other.
#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Debug)]
enum Node {
    A(usize),
    B(usize),
    /// Edge of `a`, face of `b`.
    AonB(usize, usize),
    /// Edge of `b`, face of `a`.
    BonA(usize, usize),
}

/// Where a face of each cross: from one node to the other, along the product of their normals.
struct Seam {
    fa: usize,
    fb: usize,
    from: Node,
    to: Node,
}

/// A crossing along a line: where, what, whether it goes in, and how far off rounding may put it: far, where the line
/// and the face are nearly parallel.
type Hit<T> = (f64, T, bool, f64);

/// Sorts crossings along a line so that they go in and out by turns, beginning with `first`. What lies closer
/// together than rounding can tell is put in the order that does.
fn by_turns<T: Copy>(hits: &mut [Hit<T>], first: bool) -> bool {
    hits.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut want = first;
    for i in 0..hits.len() {
        if hits[i].2 != want {
            let Some(j) = (i + 1..hits.len()).find(|&j| hits[j].2 == want && hits[j].0 - hits[i].0 < 1e-6_f64.max(hits[i].3 + hits[j].3)) else {
                return false;
            };
            hits.swap(i, j);
        }
        want = !want;
    }
    true
}

struct Pair<'a> {
    a: &'a Solid,
    b: &'a Solid,
    op: Operation,
    tol: f64,
    /// What rounding may be off by.
    fine: f64,
    /// Faces in one plane within tolerance: 1 when both look the same way, -1 when they face each other, 0 for others.
    same: HashMap<(usize, usize), i8>,
    /// The side of the edges of `a` and `b` on each other.
    twist: HashMap<(usize, usize), bool>,
    at: HashMap<Node, V3>,
}

impl Pair<'_> {
    /// Are the faces in one plane?
    fn same(&mut self, fa: usize, fb: usize) -> i8 {
        if let Some(&s) = self.same.get(&(fa, fb)) {
            return s;
        }
        let (a, b, tol) = (self.a, self.b, self.tol);
        let c = dot(a.flats[fa].n, b.flats[fb].n);
        let flat = |s: &Solid, f: usize, t: &Solid, g: usize| {
            s.flats[f].rim.iter().all(|&(e, _)| s.sides[e].v.iter().all(|&v| t.off(g, s.corners[v].p).abs() <= tol))
        };
        let s = if c.abs() > 1. - 1e-6 && flat(a, fa, b, fb) && flat(b, fb, a, fa) { c.signum() as i8 } else { 0 };
        self.same.insert((fa, fb), s);
        s
    }

    /// Which way the planes of `b` move that are the same as one of `a`: 1 out of `b`, -1 into it. Faces that look
    /// the same way: `b` holds a little more, so that a cut goes through and leaves no skin. Faces that touch from
    /// both sides: together for a union, so that the wall between goes, and apart for the others.
    fn moved(&self, same: i8) -> i8 {
        if same > 0 || self.op == Operation::Fuse { 1 } else { -1 }
    }

    /// Is the corner of `a` outside the face of `b`?
    fn a_out(&mut self, v: usize, fb: usize) -> bool {
        let a = self.a;
        for &f in &a.corners[v].faces {
            let s = self.same(f, fb);
            if s != 0 {
                return self.moved(s) < 0;
            }
        }
        let d = self.b.off(fb, a.corners[v].p);
        if d.abs() > self.fine { d > 0. } else { self.moved(self.facing(&a.corners[v].faces, fb)) < 0 }
    }

    /// -1 if one of these faces of `a` looks the other way than `fb`, 1 if none does.
    fn facing(&self, faces: &[usize], fb: usize) -> i8 {
        if faces.iter().any(|&f| dot(self.a.flats[f].n, self.b.flats[fb].n) < -0.999) { -1 } else { 1 }
    }

    /// Where the point or line these faces of `b` meet in goes as each moves the way it does beside `faces` of `a`.
    fn moves(&self, of_b: &[usize], faces: &[usize]) -> V3 {
        let by: Vec<(V3, f64)> = of_b.iter().map(|&g| (self.b.flats[g].n, self.moved(self.facing(faces, g)) as f64)).collect();
        shift(&by).unwrap_or_else(|| by.iter().fold([0.; 3], |s, x| add(s, mul(x.0, x.1))))
    }

    fn b_out(&mut self, v: usize, fa: usize) -> bool {
        let b = self.b;
        for &f in &b.corners[v].faces {
            let s = self.same(fa, f);
            if s != 0 {
                return self.moved(s) * s > 0;
            }
        }
        let d = self.a.off(fa, b.corners[v].p);
        if d.abs() > self.fine { d > 0. } else { dot(self.moves(&b.corners[v].faces, &[fa]), self.a.flats[fa].n) > 0. }
    }

    /// How far along the edge `p` rounding may move where it crosses a plane square to `n`.
    fn loose(&self, p: [V3; 2], n: V3) -> f64 {
        let way = sub(p[1], p[0]);
        self.fine * norm(way) / dot(way, n).abs().max(f64::MIN_POSITIVE)
    }

    /// Where the edges of face `fa` cross the plane of `fb`, along `l`, going in and out of `fa` by turns.
    fn a_hits(&mut self, fa: usize, fb: usize, l: V3) -> Option<Vec<Hit<usize>>> {
        let a = self.a;
        let mut hits = Vec::new();
        for &(e, first) in &a.flats[fa].rim {
            let v = a.sides[e].v;
            let out = v.map(|v| self.a_out(v, fb));
            if out[0] == out[1] {
                continue;
            }
            let x = crossing(v.map(|v| a.corners[v].p), v.map(|v| self.b.off(fb, a.corners[v].p)), out)?;
            self.at.insert(Node::AonB(e, fb), x);
            // Along l = nP x nQ the other face's inside is on the left; the edge has this face on its left.
            hits.push((dot(x, l), e, if first { !out[0] } else { !out[1] }, self.loose(v.map(|v| a.corners[v].p), self.b.flats[fb].n)));
        }
        by_turns(&mut hits, true).then_some(hits)
    }

    fn b_hits(&mut self, fa: usize, fb: usize, l: V3) -> Option<Vec<Hit<usize>>> {
        let b = self.b;
        let mut hits = Vec::new();
        for &(e, first) in &b.flats[fb].rim {
            let v = b.sides[e].v;
            let out = v.map(|v| self.b_out(v, fa));
            if out[0] == out[1] {
                continue;
            }
            let x = crossing(v.map(|v| b.corners[v].p), v.map(|v| self.a.off(fa, b.corners[v].p)), out)?;
            self.at.insert(Node::BonA(e, fa), x);
            hits.push((dot(x, l), e, if first { out[0] } else { out[1] }, self.loose(v.map(|v| b.corners[v].p), self.a.flats[fa].n)));
        }
        by_turns(&mut hits, true).then_some(hits)
    }

    /// Along the line the faces share, does the edge of `a` cross it before the edge of `b` does?
    fn a_first(&mut self, ea: usize, eb: usize, fa: usize, fb: usize, l: V3) -> bool {
        let (a, b) = (self.a, self.b);
        for &f in a.sides[ea].faces.iter().filter(|&&f| f != fa) {
            for &g in b.sides[eb].faces.iter().filter(|&&g| g != fb) {
                let s = self.same(f, g);
                if s != 0 {
                    return self.moved(s) as f64 * dot(b.flats[g].n, l) > 0.;
                }
            }
        }
        let (va, vb) = (a.sides[ea].v, b.sides[eb].v);
        let known = self.twist.get(&(ea, eb)).copied();
        let twist = known.unwrap_or_else(|| {
            let (pa, pb) = (va.map(|v| a.corners[v].p), vb.map(|v| b.corners[v].p));
            // From the closest ends: there the product loses least.
            let apart = [0, 1, 2, 3].map(|k| sub(pb[k / 2], pa[k % 2]));
            let short = apart.into_iter().min_by(|x, y| dot(*x, *x).total_cmp(&dot(*y, *y))).unwrap();
            let up = cross(sub(pa[1], pa[0]), sub(pb[1], pb[0]));
            let d = dot(up, short);
            if d.abs() > self.fine * norm(up) { d > 0. } else { dot(up, self.moves(&b.sides[eb].faces, &a.sides[ea].faces)) > 0. }
        });
        self.twist.insert((ea, eb), twist);
        // The order times (dA x dB).l is the twist, and that product is -(dA.nQ)(dB.nP).
        !(twist ^ self.a_out(va[1], fb) ^ self.b_out(vb[1], fa))
    }

    fn seams(&mut self) -> Option<Vec<Seam>> {
        let boxes = |s: &Solid| s.flats.iter().map(|f| (f.lo, f.hi)).collect::<Vec<_>>();
        let mut out = Vec::new();
        for (fa, fb) in near(&boxes(self.a), &boxes(self.b), 2. * self.tol) {
            if self.same(fa, fb) != 0 {
                continue;
            }
            let l = cross(self.a.flats[fa].n, self.b.flats[fb].n);
            let long = norm(l);
            if long < 1e-14 {
                continue;
            }
            let l = mul(l, 1. / long);
            let ha = self.a_hits(fa, fb, l)?;
            let hb = self.b_hits(fa, fb, l)?;
            for x in ha.as_chunks::<2>().0 {
                for y in hb.as_chunks::<2>().0 {
                    let (a0, a1, b0, b1) = (x[0].1, x[1].1, y[0].1, y[1].1);
                    if !self.a_first(a0, b1, fa, fb, l) || self.a_first(a1, b0, fa, fb, l) {
                        continue;
                    }
                    let from = if self.a_first(a0, b0, fa, fb, l) { Node::BonA(b0, fa) } else { Node::AonB(a0, fb) };
                    let to = if self.a_first(a1, b1, fa, fb, l) { Node::AonB(a1, fb) } else { Node::BonA(b1, fa) };
                    out.push(Seam { fa, fb, from, to });
                }
            }
        }
        Some(out)
    }
}

/// The point between `p[0]` and `p[1]` on the plane they are `d` off. `out` may say otherwise than `d` for a point
/// that is on the plane but for rounding.
fn crossing(p: [V3; 2], d: [f64; 2], out: [bool; 2]) -> Option<V3> {
    let d = [0, 1].map(|k| if out[k] { d[k].max(0.) } else { -(-d[k]).max(0.) });
    let whole = d[0] - d[1];
    if whole == 0. {
        return None;
    }
    let t = d[0] / whole;
    // From the nearer end.
    let way = sub(p[1], p[0]);
    Some(if t < 0.5 { add(p[0], mul(way, t)) } else { sub(p[1], mul(way, 1. - t)) })
}

/// The edges of a solid cut at the other's faces: their nodes in order, and which parts are inside the other.
struct Parts {
    chain: Vec<Vec<Node>>,
    inside: Vec<Vec<bool>>,
    /// Nodes that belong where another one is: neighbours whose places are the wrong way round but for rounding.
    alike: Vec<[Node; 2]>,
}

/// `cuts[e]` are the crossings of edge `e` with the other solid's faces; `inside` tells if a corner is in that solid.
fn parts(
    s: &Solid,
    node: fn(usize) -> Node,
    cuts: &mut [Vec<Hit<Node>>],
    mut inside: impl FnMut(usize) -> Option<bool>,
) -> Option<Parts> {
    let mut state: Vec<Option<bool>> = vec![None; s.corners.len()];
    let say = |v: usize, inside: bool, state: &mut Vec<Option<bool>>| *state[v].get_or_insert(inside) == inside;
    // Crossings too close together to tell their order may go in first or out first. Then the ends decide.
    let mut open = Vec::new();
    for (e, hits) in cuts.iter().enumerate().filter(|x| !x.1.is_empty()) {
        match [false, true].map(|first| by_turns(&mut hits.clone(), first)) {
            [false, false] => return None,
            [true, true] => open.push(e),
            [_, first] => {
                let last = first ^ (hits.len() % 2 == 1);
                if !say(s.sides[e].v[0], !first, &mut state) || !say(s.sides[e].v[1], !last, &mut state) {
                    return None;
                }
            }
        }
    }
    open.extend((0..cuts.len()).filter(|&e| cuts[e].is_empty()));
    // The others are where their neighbours are; a part of the solid that has none is asked for once.
    loop {
        loop {
            let before = open.len();
            for e in std::mem::take(&mut open) {
                let [v0, v1] = s.sides[e].v;
                let odd = cuts[e].len() % 2 == 1;
                let known = match (state[v0], state[v1]) {
                    (Some(x), _) => x,
                    (None, Some(x)) => x ^ odd,
                    _ => {
                        open.push(e);
                        continue;
                    }
                };
                if !say(v0, known, &mut state) || !say(v1, known ^ odd, &mut state) {
                    return None;
                }
            }
            if open.len() == before || open.is_empty() {
                break;
            }
        }
        if state.iter().all(Option::is_some) {
            break;
        }
        let (v, x) = (0..state.len()).filter(|&v| state[v].is_none()).find_map(|v| Some((v, inside(v)?)))?;
        state[v] = Some(x);
    }
    let mut chain = Vec::with_capacity(cuts.len());
    let mut alike = Vec::new();
    for (hits, side) in cuts.iter_mut().zip(&s.sides) {
        if !by_turns(hits, !state[side.v[0]]?) {
            return None;
        }
        let nodes: Vec<Node> = [node(side.v[0])].into_iter().chain(hits.iter().map(|h| h.1)).chain([node(side.v[1])]).collect();
        let long = norm(sub(s.corners[side.v[1]].p, s.corners[side.v[0]].p));
        // Neighbours the wrong way round: the place that is known better holds for both.
        let mut places: Vec<(f64, f64, usize)> = [(0., 0.)].into_iter().chain(hits.iter().map(|h| (h.0, h.3))).chain([(long, 0.)]).enumerate().map(|(k, h)| (h.0, h.1, k)).collect();
        for _ in 0..places.len() {
            for k in 1..places.len() {
                let (x, y) = (places[k - 1], places[k]);
                if x.0 > y.0 {
                    if x.1 > y.1 { places[k - 1] = y } else { places[k] = x }
                }
            }
        }
        alike.extend(places.iter().enumerate().filter(|(k, h)| h.2 != *k).map(|(k, h)| [nodes[k], nodes[h.2]]));
        chain.push(nodes);
    }
    let inside = s
        .sides
        .iter()
        .enumerate()
        .map(|(e, side)| {
            let first = state[side.v[0]].unwrap();
            (0..=cuts[e].len()).map(|k| first ^ (k % 2 == 1)).collect()
        })
        .collect();
    Some(Parts { chain, inside, alike })
}

/// A face of the result: a part of a face of `a` or `b`, on the left of its loops as seen from outside.
#[derive(Clone)]
struct Piece {
    of_b: bool,
    face: usize,
    /// Turned inside out: a wall the tool leaves in the block.
    turned: bool,
    n: V3,
    runs: Vec<[Node; 2]>,
}

/// The faces of the solids that the operation keeps.
fn pieces(p: &Pair, op: Operation, seams: &[Seam], pa: &Parts, pb: &Parts) -> Vec<Piece> {
    let mut out = Vec::new();
    for of_b in [false, true] {
        let (s, parts) = if of_b { (p.b, pb) } else { (p.a, pa) };
        let keep = op == Operation::Common || (of_b && op == Operation::Cut);
        let turned = of_b && op == Operation::Cut;
        // Each seam runs opposite ways round the two faces it lies on.
        let along = of_b != (op == Operation::Common);
        for (i, f) in s.flats.iter().enumerate() {
            let mut runs = Vec::new();
            for &(e, first) in &f.rim {
                for (w, inside) in parts.chain[e].windows(2).zip(&parts.inside[e]) {
                    if *inside == keep {
                        runs.push(if first != turned { [w[0], w[1]] } else { [w[1], w[0]] });
                    }
                }
            }
            for x in seams.iter().filter(|x| if of_b { x.fb == i } else { x.fa == i }) {
                runs.push(if along { [x.from, x.to] } else { [x.to, x.from] });
            }
            if !runs.is_empty() {
                out.push(Piece { of_b, face: i, turned, n: if turned { mul(f.n, -1.) } else { f.n }, runs });
            }
        }
    }
    out
}

fn volume(pieces: &[Piece], at: &HashMap<Node, V3>, o: V3) -> f64 {
    pieces.iter().map(|p| cone(o, at[&p.runs[0][0]], p.runs.iter().map(|r| r.map(|n| at[&n]))).0).sum()
}

/// The loops of `runs`. Where they meet at a node each keeps to its left, so that none crosses itself.
fn loops(runs: &[Run], at: &[V3], n: V3) -> Option<Vec<Ring>> {
    let mut from: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, r) in runs.iter().enumerate() {
        from.entry(r.0[0]).or_default().push(i);
    }
    let mut used = vec![false; runs.len()];
    let mut out = Vec::new();
    for start in 0..runs.len() {
        if used[start] {
            continue;
        }
        let mut ring = Vec::new();
        let mut i = start;
        loop {
            used[i] = true;
            ring.push((runs[i].0[0], runs[i].1));
            let here = runs[i].0[1];
            let back = sub(at[runs[i].0[0]], at[here]);
            let turn = |j: usize| {
                let d = sub(at[runs[j].0[1]], at[here]);
                // Clockwise from where it came.
                let t = -dot(n, cross(back, d)).atan2(dot(back, d));
                if t <= 1e-12 { t + std::f64::consts::TAU } else { t }
            };
            let next = from.get(&here)?.iter().copied().filter(|&j| !used[j] || j == start);
            i = next.min_by(|&x, &y| turn(x).total_cmp(&turn(y)))?;
            if i == start {
                break;
            }
        }
        out.push(ring);
    }
    Some(out)
}

/// A way from one node to another, and which of the edges between them it goes along: once nodes are joined, faces that
/// have nothing to do with each other may meet there.
type Run = ([usize; 2], usize);

/// Nodes in order, each with the edge to the next.
type Ring = Vec<(usize, usize)>;

fn key((r, edge): Run) -> Run {
    (if r[0] < r[1] { r } else { [r[1], r[0]] }, edge)
}

/// The faces once their nodes are joined that are the same point within tolerance.
struct Skin {
    at: Vec<V3>,
    /// How far the nodes joined here are from it.
    wide: Vec<f64>,
    of: HashMap<Node, usize>,
    /// The single node a point stands for, if it is but one.
    only: Vec<Option<Node>>,
    /// Loops, with the piece each belongs to.
    loops: Vec<(usize, Ring)>,
}

impl Skin {
    /// `tol` joins points, as `alike` does, and loops no wider than `narrow` go.
    fn new(pieces: &[Piece], at: &HashMap<Node, V3>, alike: &[[Node; 2]], tol: f64, narrow: f64) -> Option<Skin> {
        let mut nodes: Vec<Node> = pieces.iter().flat_map(|p| p.runs.iter().flatten().copied()).collect();
        nodes.sort();
        nodes.dedup();
        let points: Vec<(V3, V3)> = nodes.iter().map(|n| (at[n], at[n])).collect();
        let mut parent: Vec<usize> = (0..nodes.len()).collect();
        fn root(p: &mut [usize], mut i: usize) -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        }
        let close = near(&points, &points, 2. * tol).into_iter().filter(|&(i, j)| i < j && norm(sub(points[i].0, points[j].0)) <= 2. * tol);
        let alike = alike.iter().filter_map(|[m, n]| Some((nodes.binary_search(m).ok()?, nodes.binary_search(n).ok()?)));
        for (i, j) in close.chain(alike) {
            let (x, y) = (root(&mut parent, i), root(&mut parent, j));
            parent[x.max(y)] = x.min(y);
        }
        let mut groups: Vec<Vec<usize>> = Vec::new();
        let mut group: HashMap<usize, usize> = HashMap::new();
        let mut of = HashMap::new();
        for i in 0..nodes.len() {
            let r = root(&mut parent, i);
            let g = *group.entry(r).or_insert_with(|| {
                groups.push(vec![]);
                groups.len() - 1
            });
            groups[g].push(i);
            of.insert(nodes[i], g);
        }
        let mut me = Skin { at: vec![], wide: vec![], of, only: vec![], loops: vec![] };
        for g in &groups {
            let c = mul(g.iter().fold([0.; 3], |c, &i| add(c, points[i].0)), 1. / g.len() as f64);
            let wide = g.iter().map(|&i| norm(sub(points[i].0, c))).fold(0., f64::max);
            if wide > 5. * tol {
                return None;
            }
            let c = if g.len() == 1 { points[g[0]].0 } else { c };
            me.at.push(c);
            me.wide.push(wide);
            me.only.push((g.len() == 1).then_some(nodes[g[0]]));
        }
        let mut known: HashMap<[Node; 2], usize> = HashMap::new();
        let mut runs: Vec<Vec<Run>> = Vec::with_capacity(pieces.len());
        for p in pieces {
            let mut of = Vec::with_capacity(p.runs.len());
            for r in &p.runs {
                let next = known.len();
                let edge = *known.entry([r[0].min(r[1]), r[0].max(r[1])]).or_insert(next);
                of.push((r.map(|n| me.of[&n]), edge));
            }
            of.retain(|(r, _)| r[0] != r[1]);
            runs.push(of);
        }
        me.meet(&mut runs, narrow)?;
        cancel(&mut runs);
        for (i, (p, runs)) in pieces.iter().zip(&runs).enumerate() {
            let rings = loops(runs, &me.at, p.n)?;
            me.loops.extend(rings.iter().flat_map(|l| simple(l)).map(|l| (i, l)));
        }
        Some(me)
    }

    /// Takes every edge through the nodes that lie on it within `tol`. A strip no wider than that then has the same
    /// edges on both sides, there and back, and the faces beside it meet each other.
    fn meet(&self, runs: &mut [Vec<Run>], tol: f64) -> Option<()> {
        for _ in 0..20 {
            let mut edges: Vec<[usize; 2]> = runs.iter().flatten().map(|&r| key(r).0).collect();
            edges.sort();
            edges.dedup();
            let mut nodes: Vec<usize> = edges.iter().flatten().copied().collect();
            nodes.sort();
            nodes.dedup();
            let boxes: Vec<(V3, V3)> = edges
                .iter()
                .map(|e| {
                    let [p, q] = e.map(|x| self.at[x]);
                    ([0, 1, 2].map(|k| p[k].min(q[k])), [0, 1, 2].map(|k| p[k].max(q[k])))
                })
                .collect();
            let points: Vec<(V3, V3)> = nodes.iter().map(|&x| (self.at[x], self.at[x])).collect();
            let mut on: HashMap<[usize; 2], Vec<(f64, usize)>> = HashMap::new();
            for (e, x) in near(&boxes, &points, tol) {
                let (e, x) = (edges[e], nodes[x]);
                if e.contains(&x) {
                    continue;
                }
                let [p, q] = e.map(|x| self.at[x]);
                let long = norm(sub(q, p));
                let way = mul(sub(q, p), 1. / long);
                let to = sub(self.at[x], p);
                let t = dot(to, way);
                if t > 0. && t < long && norm(cross(to, way)) <= tol {
                    on.entry(e).or_default().push((t, x));
                }
            }
            if on.is_empty() {
                return Some(());
            }
            on.values_mut().for_each(|x| x.sort_by(|a, b| a.0.total_cmp(&b.0)));
            for of in runs.iter_mut() {
                let mut out = Vec::with_capacity(of.len());
                for &([u, v], edge) in of.iter() {
                    let mut way = vec![u];
                    let on = on.get(&[u.min(v), u.max(v)]).map(Vec::as_slice).unwrap_or_default();
                    if u < v {
                        way.extend(on.iter().map(|x| x.1));
                    } else {
                        way.extend(on.iter().rev().map(|x| x.1));
                    }
                    way.push(v);
                    out.extend(way.windows(2).map(|w| ([w[0], w[1]], edge)));
                }
                *of = out;
            }
        }
        None
    }

    fn runs(ring: &[(usize, usize)]) -> impl Iterator<Item = Run> + '_ {
        (0..ring.len()).map(|i| ([ring[i].0, ring[(i + 1) % ring.len()].0], ring[i].1))
    }

    /// Has every edge one loop on each side?
    fn closed(&self) -> bool {
        let mut seen = HashSet::new();
        self.loops.iter().all(|l| Skin::runs(&l.1).all(|r| seen.insert(r))) && seen.iter().all(|&(r, edge)| seen.contains(&([r[1], r[0]], edge)))
    }

    fn cone(&self, ring: &[(usize, usize)], o: V3) -> (f64, V3) {
        cone(o, self.at[ring[0].0], Skin::runs(ring).map(|r| r.0.map(|i| self.at[i])))
    }

    /// Does the loop, in the plane square to `n`, go round `p`?
    fn round(&self, ring: &[(usize, usize)], p: V3, n: V3) -> bool {
        let turn: f64 = Skin::runs(ring)
            .map(|(r, _)| {
                let (a, b) = (sub(self.at[r[0]], p), sub(self.at[r[1]], p));
                dot(n, cross(a, b)).atan2(dot(a, b))
            })
            .sum();
        turn.abs() > std::f64::consts::PI
    }
}

/// A loop that comes by a node more than once, as the loops it is made of.
fn simple(ring: &[(usize, usize)]) -> Vec<Ring> {
    let mut out = Vec::new();
    let mut way = Ring::new();
    for &x in ring {
        if let Some(i) = way.iter().position(|y| y.0 == x.0) {
            out.push(way.split_off(i));
        }
        way.push(x);
    }
    out.push(way);
    out
}

/// Takes out runs there and back again within a face, and numbers the edges left between the same two nodes from 0.
/// The faces on the far sides of two edges that go this way then share one.
fn cancel(runs: &mut [Vec<Run>]) {
    let mut same: HashMap<Run, Run> = HashMap::new();
    let root = |same: &HashMap<Run, Run>, mut r: Run| {
        while let Some(&s) = same.get(&r) {
            r = s;
        }
        r
    };
    for of in runs.iter_mut() {
        let mut gone = vec![false; of.len()];
        // One edge there and back first, then two.
        for one in [true, false] {
            let mut open: HashMap<Run, Vec<usize>> = HashMap::new();
            for (i, &(r, edge)) in of.iter().enumerate().filter(|(i, _)| !gone[*i]).collect::<Vec<_>>() {
                let edge = if one { edge } else { 0 };
                match open.get_mut(&([r[1], r[0]], edge)).and_then(Vec::pop) {
                    Some(j) => {
                        (gone[i], gone[j]) = (true, true);
                        let (x, y) = (root(&same, key(of[i])), root(&same, key(of[j])));
                        if x != y {
                            same.insert(x, y);
                        }
                    }
                    None => open.entry((r, edge)).or_default().push(i),
                }
            }
        }
        let mut gone = gone.into_iter();
        of.retain(|_| !gone.next().unwrap());
    }
    let mut number: HashMap<Run, usize> = HashMap::new();
    let mut count: HashMap<[usize; 2], usize> = HashMap::new();
    for r in runs.iter_mut().flatten() {
        let of = root(&same, key(*r));
        r.1 = *number.entry(of).or_insert_with(|| {
            let n = count.entry(of.0).or_default();
            *n += 1;
            *n - 1
        });
    }
}

/// The union, intersection or difference of two flat-faced solids, where an edge of one grazes a face of the other.
/// `None` for all others, and where the outcome does not check.
pub(crate) fn grazing_boolean(a: &Shape, b: &Shape, op: Operation) -> Option<(Shape, History)> {
    let (a, b, op) = match op {
        Operation::Common | Operation::Fuse | Operation::Cut => (a, b, op),
        Operation::Cut21 => (b, a, Operation::Cut),
        _ => return None,
    };
    let tol = precision::confusion();
    let (a, b) = (Solid::read(a)?, Solid::read(b)?);
    if !grazes(&a, &b, tol) && !grazes(&b, &a, tol) {
        return None;
    }
    let reach = a.corners.iter().chain(&b.corners).flat_map(|c| c.p).fold(1., |m: f64, x| m.max(x.abs()));
    let fine = 100. * f64::EPSILON * reach;
    let mut pair = Pair { a: &a, b: &b, op, tol, fine, same: HashMap::new(), twist: HashMap::new(), at: HashMap::new() };
    let seams = pair.seams()?;
    let mut cuts_a: Vec<Vec<Hit<Node>>> = vec![vec![]; a.sides.len()];
    let mut cuts_b: Vec<Vec<Hit<Node>>> = vec![vec![]; b.sides.len()];
    let mut seen = HashSet::new();
    for n in seams.iter().flat_map(|s| [s.from, s.to]) {
        if !seen.insert(n) {
            continue;
        }
        let x = pair.at[&n];
        match n {
            Node::AonB(e, f) => {
                let v = a.sides[e].v;
                let p = v.map(|v| a.corners[v].p);
                let goes_in = pair.a_out(v[0], f);
                cuts_a[e].push((dot(sub(x, p[0]), sub(p[1], p[0])) / norm(sub(p[1], p[0])), n, goes_in, pair.loose(p, b.flats[f].n)));
            }
            Node::BonA(e, f) => {
                let v = b.sides[e].v;
                let p = v.map(|v| b.corners[v].p);
                let goes_in = pair.b_out(v[0], f);
                cuts_b[e].push((dot(sub(x, p[0]), sub(p[1], p[0])) / norm(sub(p[1], p[0])), n, goes_in, pair.loose(p, a.flats[f].n)));
            }
            _ => {}
        }
    }
    let pa = parts(&a, Node::A, &mut cuts_a, |v| {
        let sides = b.near_planes(a.corners[v].p, tol).into_iter().map(|f| (f, pair.a_out(v, f))).collect::<Vec<_>>();
        b.holds(b.beside(a.corners[v].p, &sides)?)
    })?;
    let pb = parts(&b, Node::B, &mut cuts_b, |v| {
        let sides = a.near_planes(b.corners[v].p, tol).into_iter().map(|f| (f, pair.b_out(v, f))).collect::<Vec<_>>();
        a.holds(a.beside(b.corners[v].p, &sides)?)
    })?;
    pair.at.extend(a.corners.iter().enumerate().map(|(i, c)| (Node::A(i), c.p)));
    pair.at.extend(b.corners.iter().enumerate().map(|(i, c)| (Node::B(i), c.p)));

    let mut alike: Vec<[Node; 2]> = [&pa.alike, &pb.alike].into_iter().flatten().copied().collect();
    for &[n, there] in &alike {
        pair.at.insert(n, pair.at[&there]);
    }

    // The three volumes add up only if each face was cut the same way from both sides.
    let o = a.corners[0].p;
    let kept = pieces(&pair, op, &seams, &pa, &pb);
    let v = |op| volume(&pieces(&pair, op, &seams, &pa, &pb), &pair.at, o);
    let (va, vb, common) = (a.volume(), b.volume(), v(Operation::Common));
    let slack = 2. * tol * (a.area() + b.area()) + 1e-9 * (va + vb);
    if (v(Operation::Cut) + common - va).abs() > slack || (v(Operation::Fuse) + common - va - vb).abs() > slack {
        return None;
    }

    alike.extend(seams.iter().filter(|s| dot(sub(pair.at[&s.to], pair.at[&s.from]), cross(a.flats[s.fa].n, b.flats[s.fb].n)) < 0.).map(|s| [s.from, s.to]));

    // A strip narrower than the tolerances of the edges on both sides of it may be no valid face: then it goes too.
    [0., tol, 2. * tol, 4. * tol].into_iter().find_map(|narrow| {
        let skin = Skin::new(&kept, &pair.at, &alike, tol, narrow)?;
        let held: f64 = skin.loops.iter().map(|l| skin.cone(&l.1, o).0).sum();
        if !skin.closed() || (held - v(op)).abs() > slack {
            return None;
        }
        let made = Made::new(&pair, &kept, &skin, &pa, &pb)?;
        if !Analyzer::new(&made.shape, false).ok()?.is_valid_shape().ok()? {
            return None;
        }
        let history = made.history(&pair, &kept, &skin, &seams, &pa, &pb);
        Some((made.shape, history))
    })
}

struct Made {
    shape: Shape,
    vertices: HashMap<usize, Vertex>,
    /// Each edge, and whether it runs from the first node of the key to the second.
    edges: HashMap<Run, (Edge, bool)>,
    faces: Vec<(usize, Shape)>,
}

impl Made {
    fn new(p: &Pair, pieces: &[Piece], skin: &Skin, pa: &Parts, pb: &Parts) -> Option<Made> {
        let tol = p.tol;

        // Shells: loops joined by edges, and by the face they are holes of. One that is thinner than the tolerance
        // all over is no solid.
        let faces = Made::faces(pieces, skin)?;
        let mut shell: Vec<usize> = (0..faces.len()).collect();
        fn root(p: &[usize], mut i: usize) -> usize {
            while p[i] != i {
                i = p[i];
            }
            i
        }
        let mut beside: HashMap<Run, usize> = HashMap::new();
        for (i, f) in faces.iter().enumerate() {
            for r in f.1.iter().flat_map(|&l| Skin::runs(&skin.loops[l].1)) {
                if let Some(j) = beside.insert(key(r), i) {
                    let (x, y) = (root(&shell, i), root(&shell, j));
                    shell[x.max(y)] = x.min(y);
                }
            }
        }
        let mut shells: Vec<(f64, Vec<usize>)> = Vec::new();
        for s in 0..faces.len() {
            if root(&shell, s) != s {
                continue;
            }
            let of: Vec<usize> = (s..faces.len()).filter(|&i| root(&shell, i) == s).collect();
            let o = skin.at[skin.loops[faces[s].1[0]].1[0].0];
            let (mut v, mut area) = (0., 0.);
            for &i in &of {
                let sum = faces[i].1.iter().map(|&l| skin.cone(&skin.loops[l].1, o)).fold((0., [0.; 3]), |x, y| (x.0 + y.0, add(x.1, y.1)));
                v += sum.0;
                area += norm(sum.1);
            }
            if v.abs() > 0.5 * tol * area {
                shells.push((v, of));
            }
        }

        let used: HashSet<usize> = shells.iter().flat_map(|s| s.1.iter().copied()).collect();
        let mut planes: HashMap<Run, f64> = HashMap::new();
        for &i in &used {
            let q = &pieces[faces[i].0];
            let f = &(if q.of_b { p.b } else { p.a }).flats[q.face];
            for r in faces[i].1.iter().flat_map(|&l| Skin::runs(&skin.loops[l].1)) {
                let off = r.0.map(|x| dot(f.n, sub(skin.at[x], f.o)).abs());
                let e = planes.entry(key(r)).or_insert(tol);
                *e = e.max(1.001 * off[0].max(off[1]));
            }
        }
        let mut wide: HashMap<usize, f64> = HashMap::new();
        for ((r, _), t) in &planes {
            for x in r {
                let w = wide.entry(*x).or_insert(skin.wide[*x].max(tol));
                *w = w.max(*t);
            }
        }

        let mut vertices: HashMap<usize, Vertex> = HashMap::new();
        for (&x, &w) in &wide {
            let own = match skin.only[x] {
                Some(Node::A(i)) => Some(&p.a.corners[i].shape),
                Some(Node::B(i)) => Some(&p.b.corners[i].shape),
                _ => None,
            };
            let v = match own {
                Some(v) if bt::tolerance_vertex(v) >= w => Vertex::from_shape_unchecked(v.as_shape().oriented(Orientation::Forward)),
                _ => {
                    let q = skin.at[x];
                    let v = MakeVertex::new(&Pnt::new(q[0], q[1], q[2]));
                    Builder.update_vertex_tol(&v, w).ok()?;
                    v
                }
            };
            vertices.insert(x, v);
        }

        // An edge that is left whole stays the edge it was.
        let mut edges: HashMap<Run, (Edge, bool)> = HashMap::new();
        for (s, parts) in [(p.a, pa), (p.b, pb)] {
            for (side, chain) in s.sides.iter().zip(&parts.chain) {
                let &[u, v] = chain.as_slice() else { continue };
                let (Some(&x), Some(&y)) = (skin.of.get(&u), skin.of.get(&v)) else { continue };
                let k = key(([x, y], 0));
                let same = |x: usize, v: usize| vertices.get(&x).is_some_and(|w| w.as_shape().is_same(s.corners[v].shape.as_shape()));
                if x != y && planes.contains_key(&k) && same(x, side.v[0]) && same(y, side.v[1]) && bt::tolerance_edge(&side.shape) >= planes[&k] {
                    edges.entry(k).or_insert_with(|| (side.shape.oriented(Orientation::Forward), x < y));
                }
            }
        }
        for (&k, &t) in &planes {
            if edges.contains_key(&k) {
                continue;
            }
            let e = MakeEdge::from_vertices(&vertices[&k.0[0]], &vertices[&k.0[1]]).ok()?.edge().ok()?.clone();
            if t > tol {
                Builder.update_edge_tol(&e, t).ok()?;
            }
            edges.insert(k, (e, true));
        }

        let mut shapes: HashMap<usize, Shape> = HashMap::new();
        for &i in &used {
            let q = &pieces[faces[i].0];
            let s = if q.of_b { p.b } else { p.a };
            let f = &s.flats[q.face];
            let runs: Vec<Run> = faces[i].1.iter().flat_map(|&l| Skin::runs(&skin.loops[l].1)).collect();
            let whole = runs.len() == f.rim.len()
                && f.rim.iter().all(|&(e, _)| runs.iter().any(|r| edges[&key(*r)].0.as_shape().is_same(s.sides[e].shape.as_shape())));
            let along = f.along != q.turned;
            let made = if whole {
                f.shape.as_shape().clone()
            } else {
                let made = Builder.make_face_loc(Some(f.surface.clone()), &f.place, tol);
                for &l in &faces[i].1 {
                    let wire = Builder.make_wire();
                    for r in Skin::runs(&skin.loops[l].1) {
                        let (e, up) = &edges[&key(r)];
                        let runs_up = r.0[0] < r.0[1];
                        let o = if (runs_up == *up) == along { Orientation::Forward } else { Orientation::Reversed };
                        Builder.add(wire.as_shape(), &e.as_shape().oriented(o)).ok()?;
                    }
                    wire.as_shape().set_closed(true);
                    Builder.add(made.as_shape(), wire.as_shape()).ok()?;
                }
                made.into_shape()
            };
            shapes.insert(i, made.oriented(if along { Orientation::Forward } else { Orientation::Reversed }));
        }

        // Each shell that is not the outside of a solid is a hole in the smallest one round it.
        let nodes = |of: &[usize]| of.iter().map(|&i| skin.at[skin.loops[faces[i].1[0]].1[0].0]).collect::<Vec<_>>();
        let mut holes: HashMap<usize, Vec<usize>> = HashMap::new();
        for h in (0..shells.len()).filter(|&h| shells[h].0 < 0.) {
            let outers: Vec<usize> = (0..shells.len()).filter(|&s| shells[s].0 > -shells[h].0).collect();
            let of = match outers.as_slice() {
                [] => return None,
                &[one] => one,
                _ => {
                    let round = |s: usize| {
                        let mut angle = 0.;
                        let p = nodes(&shells[h].1)[0];
                        for &i in &shells[s].1 {
                            for (r, _) in faces[i].1.iter().flat_map(|&l| Skin::runs(&skin.loops[l].1)) {
                                let c = sub(skin.at[skin.loops[faces[i].1[0]].1[0].0], p);
                                let (a, b) = (sub(skin.at[r[0]], p), sub(skin.at[r[1]], p));
                                let (x, y, z) = (norm(c), norm(a), norm(b));
                                angle += 2. * dot(c, cross(a, b)).atan2(x * y * z + dot(c, a) * z + dot(a, b) * x + dot(b, c) * y);
                            }
                        }
                        angle.abs() > std::f64::consts::TAU
                    };
                    outers.into_iter().filter(|&s| round(s)).min_by(|&s, &t| shells[s].0.total_cmp(&shells[t].0))?
                }
            };
            holes.entry(of).or_default().push(h);
        }
        let all = Builder.make_compound();
        for s in (0..shells.len()).filter(|&s| shells[s].0 > 0.) {
            let solid = Builder.make_solid();
            for &k in [s].iter().chain(holes.get(&s).into_iter().flatten()) {
                let shell = Builder.make_shell();
                for i in &shells[k].1 {
                    Builder.add(shell.as_shape(), &shapes[i]).ok()?;
                }
                shell.as_shape().set_closed(true);
                Builder.add(solid.as_shape(), shell.as_shape()).ok()?;
            }
            Builder.add(all.as_shape(), solid.as_shape()).ok()?;
        }
        let mut made: Vec<(usize, Shape)> = shapes.into_iter().map(|(i, s)| (faces[i].0, s)).collect();
        made.sort_by_key(|f| f.0);
        Some(Made { shape: all.into_shape(), vertices, edges, faces: made })
    }

    fn between(&self, u: usize, v: usize) -> impl Iterator<Item = &(Edge, bool)> {
        (0..).map_while(move |k| self.edges.get(&key(([u, v], k))))
    }

    /// The faces: the piece each belongs to and its loops, the outer one first.
    fn faces(pieces: &[Piece], skin: &Skin) -> Option<Vec<(usize, Vec<usize>)>> {
        let mut of: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, l) in skin.loops.iter().enumerate() {
            of.entry(l.0).or_default().push(i);
        }
        let mut out = Vec::new();
        for (i, p) in pieces.iter().enumerate() {
            let Some(rings) = of.get(&i) else { continue };
            let area = |l: usize| dot(p.n, skin.cone(&skin.loops[l].1, skin.at[0]).1);
            let (mut outer, holes): (Vec<usize>, Vec<usize>) = rings.iter().partition(|&&l| area(l) > 0.);
            outer.sort_by(|&x, &y| area(x).total_cmp(&area(y)));
            let mut faces: Vec<(usize, Vec<usize>)> = outer.iter().map(|&l| (i, vec![l])).collect();
            for h in holes {
                let of = if faces.len() == 1 {
                    0
                } else {
                    // Of a node no outer loop goes through.
                    faces.iter().position(|f| {
                        let ring = &skin.loops[f.1[0]].1;
                        area(f.1[0]) > -area(h)
                            && skin.loops[h].1.iter().find(|x| ring.iter().all(|y| y.0 != x.0)).is_some_and(|x| skin.round(ring, skin.at[x.0], p.n))
                    })?
                };
                faces.get_mut(of)?.1.push(h);
            }
            out.extend(faces);
        }
        Some(out)
    }

    fn history(&self, p: &Pair, pieces: &[Piece], skin: &Skin, seams: &[Seam], pa: &Parts, pb: &Parts) -> History {
        let mut h = History::new();
        let turned = |s: &Shape, like: &Shape, same: bool| {
            s.oriented(if same { like.orientation() } else { like.reversed().orientation() })
        };
        for of_b in [false, true] {
            let (s, parts) = if of_b { (p.b, pb) } else { (p.a, pa) };
            for (i, f) in s.flats.iter().enumerate() {
                let old = f.shape.as_shape();
                let mut now: Vec<&Shape> =
                    self.faces.iter().filter(|x| pieces[x.0].of_b == of_b && pieces[x.0].face == i).map(|x| &x.1).collect();
                // A face in one plane with one of the other solid lives on in that.
                if now.is_empty() {
                    let one_plane = |g: usize| p.same.get(&if of_b { (g, i) } else { (i, g) }).is_some_and(|&s| s != 0);
                    now.extend(self.faces.iter().filter(|x| pieces[x.0].of_b != of_b && one_plane(pieces[x.0].face)).map(|x| &x.1));
                }
                if now.is_empty() {
                    h.remove(old);
                }
                for x in now.into_iter().filter(|x| !x.is_same(old)) {
                    h.add_modified(old, &x.oriented(old.orientation()));
                }
                for x in seams.iter().filter(|x| if of_b { x.fb == i } else { x.fa == i }) {
                    if let (Some(&u), Some(&v)) = (skin.of.get(&x.from), skin.of.get(&x.to)) {
                        for (e, _) in self.between(u, v) {
                            h.add_generated(old, e.as_shape());
                        }
                    }
                }
            }
            for (side, chain) in s.sides.iter().zip(&parts.chain) {
                let old = side.shape.as_shape();
                let mut left = false;
                for w in chain.windows(2) {
                    let (Some(&u), Some(&v)) = (skin.of.get(&w[0]), skin.of.get(&w[1])) else { continue };
                    for (e, up) in self.between(u, v) {
                        left = true;
                        if !e.as_shape().is_same(old) {
                            h.add_modified(old, &turned(e.as_shape(), old, (u < v) == *up));
                        }
                    }
                }
                for n in &chain[1..chain.len() - 1] {
                    if let Some(v) = skin.of.get(n).and_then(|x| self.vertices.get(x)) {
                        h.add_generated(old, v.as_shape());
                    }
                }
                if !left {
                    h.remove(old);
                }
            }
            for (i, c) in s.corners.iter().enumerate() {
                let old = c.shape.as_shape();
                match skin.of.get(&if of_b { Node::B(i) } else { Node::A(i) }).and_then(|x| self.vertices.get(x)) {
                    Some(v) if v.as_shape().is_same(old) => {}
                    Some(v) => h.add_modified(old, &v.as_shape().oriented(old.orientation())),
                    None => h.remove(old),
                }
            }
            let mut solids = Explorer::find(&self.shape, ShapeEnum::Solid);
            if !solids.more() || (of_b && p.op == Operation::Cut) {
                h.remove(&s.shape);
            } else {
                while solids.more() {
                    h.add_modified(&s.shape, solids.current());
                    solids.next();
                }
            }
        }
        h
    }
}
