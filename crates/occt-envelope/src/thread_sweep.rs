//! The solid a stretch of worm thread passes through, seen from the gear it turns in mesh with.
//!
//! The worm, the gear and the frame are [`crate::hob_taper`]'s. The thread here is the tool itself:
//! the box `x₀ ≤ x ≤ x₁`, `−h ≤ u ≤ h'`, `|ξ| ≤ w − u tan φ` in the coordinates it is made in, with
//! its two ends, its root and tip cones and its two flanks for faces. The thread's point `(x, u, ξ)`
//! stands at `t` at the angle `θ = (x − ξ)/l + t` about the worm's axis.
//!
//! # What bounds the sweep
//!
//! A face can bound it where its normal is square to the velocity, an edge where some normal
//! between its two faces' is, and at the first and the last pose the parts of the faces that move
//! inward and outward. The velocity seen from the gear does not depend on `t` at a point `(x, r, θ)`
//! that stands still, so each face has one function `g(x, r, θ)` for all times (its normal velocity;
//! the ends' is `±(a + r cos θ)/N`, of one sign where the axes are farther apart than the thread's
//! tip reaches) and a contact `θ = Θ(x, u)` in closed form on each of two branches.
//!
//! On a contact `t = Θ(x, u) − (x − ξ)/l`, and `t` is monotone along x (`Θ_x` is never `1/l`:
//! proved for the thread at hand by ranges over pieces of the face, halved until each tells). So
//! the curves on a contact at the first and at the last pose are graphs over the face's cross
//! coordinate, none of them closed, and every place where the pieces change neighbours is one of
//! three: a corner of the thread at the first or last pose; a contact passing a corner; a contact
//! passing an edge at the first or last pose. (Two contacts meeting on an edge would be a fourth,
//! and are refused.) The last two kinds are the zeros of the faces' `g` along the edges at the two
//! poses and at the corners over time, functions of one variable, and ranges of these and of their
//! slopes prove that the places found are all there are.
//!
//! # The raw boundary
//!
//! These places are the nodes. The arcs between them are the corners' paths, the edges at the two
//! poses, the contacts along the edges and the contacts at the poses; each lies between exactly two
//! sheets, told by the signs of `g` in its middle, or inside or outside the sweep's own boundary and
//! on none. The arcs of a sheet close into loops round its pieces, each a polygon with curved sides
//! in the sheet's own two coordinates. Chords cut the polygons into quadrilaterals and triangles,
//! each a Coons map of its sides (a triangle's has one side a point). Nothing is approximated, and
//! the boundary closes since every arc has its two sheets; an arc or a node that has not is refused.

use crate::bounds::{zeros, Jet};
use crate::hob::{Doubts, Shell};
use crate::hob_taper::{Mesh, TaperedWorm, D};
use crate::motion::{norm, sub, V3};
use crate::patch::{Patch, RawShell, Side};
use crate::thread::{Reach, Thread};
use std::collections::{BTreeMap, HashMap};
use std::f64::consts::PI;
use std::sync::Arc as Rc;

/// A worm's thread, cut off at the planes `x = x0` and `x = x1`, turning in mesh with a gear over
/// `[t0, t1]`, and the solid it passes through seen from the gear.
#[derive(Clone, Debug)]
pub struct ThreadSweep {
    pub worm: TaperedWorm,
    /// The gear turns once per `teeth` turns of the worm.
    pub teeth: usize,
    pub t0: f64,
    pub t1: f64,
}

/// `(x, u, ξ, t)`.
type P4 = [f64; 4];

/// The thread's faces.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Face {
    /// The end planes, at `x0` and `x1`.
    End(usize),
    /// The root cone (0) and the tip cone (1).
    Cone(usize),
    /// The flanks at `ξ = −half` (0) and `ξ = +half` (1).
    Flank(usize),
}

/// The thread's edges: along x (by its cone and its flank), along u (by its end and its flank),
/// and along ξ (by its end and its cone).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Edge {
    X(usize, usize),
    U(usize, usize),
    Xi(usize, usize),
}

/// A corner: its end, its cone and its flank.
type Corner = (usize, usize, usize);

/// A contact of a face on one of its two branches, `m` whole turns on.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct Contact {
    face: Face,
    b: usize,
    m: i32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Node {
    /// A corner at the first (0) or last (1) pose.
    CornerPose(Corner, usize),
    /// A contact passing a corner.
    CornerContact(Corner, Contact),
    /// A contact passing an edge at a pose, the so-manieth such place along the edge.
    EdgeContact(Edge, Contact, usize, usize),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Sheet {
    Contact(Contact),
    Edge(Edge),
    Pose(Face, usize),
}

/// The curve between two nodes.
#[derive(Clone, Copy, Debug)]
enum Curve {
    /// Straight in `(x, u, ξ, t)`: a corner's path, an edge at a pose, a chord of a sheet that is
    /// not a contact's.
    Line(P4, P4),
    /// A contact along an edge, its coordinate from one value to another.
    OnEdge(Edge, Contact, [f64; 2]),
    /// A contact at a pose over its face's cross coordinate (`u` or `ξ`); `x` at the two ends.
    AtPose(Contact, usize, [f64; 2], [f64; 2]),
    /// A chord of a contact's sheet, straight in the face's coordinates.
    Chord(Contact, [f64; 2], [f64; 2]),
}

struct Arc {
    nodes: [Node; 2],
    curve: Curve,
    sheets: [Sheet; 2],
}

/// The thread in mesh over its range.
struct Turn {
    m: Mesh,
    x: [f64; 2],
    u: [f64; 2],
    t: [f64; 2],
}

const S: [f64; 2] = [-1.0, 1.0];

fn mix(a: P4, b: P4, f: f64) -> P4 {
    [0, 1, 2, 3].map(|i| a[i] + f * (b[i] - a[i]))
}

/// The zero of a monotone function between `a` and `b`, if it has one there.
fn root(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> Option<f64> {
    let (mut a, mut b) = (a, b);
    let (fa, fb) = (f(a), f(b));
    if fa * fb > 0.0 {
        return None;
    }
    for _ in 0..200 {
        let c = 0.5 * (a + b);
        if c <= a.min(b) || c >= a.max(b) {
            break;
        }
        if f(c) * fa > 0.0 {
            a = c;
        } else {
            b = c;
        }
    }
    Some(0.5 * (a + b))
}

impl Turn {
    /// `ξ` on flank `s` at `u`.
    fn xi(&self, s: usize, u: f64) -> f64 {
        S[s] * (self.m.half - u * self.m.tan)
    }

    /// The faces' normal velocity at a place.
    fn g(&self, face: Face, q: P4) -> f64 {
        let m = &self.m;
        let r = m.r0 + m.kappa * q[0] + q[1];
        let th = (q[0] - q[2]) / m.l + q[3];
        match face {
            Face::End(e) => S[e] * (m.a + r * th.cos()) / m.n,
            Face::Cone(e) => -S[e] * (m.kappa * m.a + (q[0] + m.kappa * r) * th.cos()) / m.n,
            Face::Flank(s) => m.g_flank(S[s], q[0], r, th),
        }
    }

    /// A contact's angle at `(x, u)` with its slopes in both.
    fn angle(&self, c: Contact, x: f64, u: f64) -> (f64, f64, f64) {
        let m = &self.m;
        let r = m.r0 + m.kappa * x + u;
        let turns = 2.0 * PI * c.m as f64;
        match c.face {
            Face::Flank(s) => {
                let (th, dx, dr) = m.flank(S[s], S[c.b], x, r);
                (th + turns, dx + m.kappa * dr, dr)
            }
            _ => {
                let e = x + m.kappa * r;
                let th = S[c.b] * (-m.kappa * m.a / e).acos();
                let k = -m.kappa * m.a / (e * e * th.sin());
                (th + turns, k * (1.0 + m.kappa * m.kappa), k * m.kappa)
            }
        }
    }

    /// The point of a contact's face at `(x, c)`, `c` its cross coordinate, at the time it is in
    /// contact; with the slopes of `(x, u, ξ, t)` in `x` and in `c`.
    fn on_contact(&self, k: Contact, x: f64, c: f64) -> (P4, P4, P4) {
        let l = self.m.l;
        match k.face {
            Face::Flank(s) => {
                let (xi, dxi) = (self.xi(s, c), -S[s] * self.m.tan);
                let (th, tx, tu) = self.angle(k, x, c);
                (
                    [x, c, xi, th - (x - xi) / l],
                    [1.0, 0.0, 0.0, tx - 1.0 / l],
                    [0.0, 1.0, dxi, tu + dxi / l],
                )
            }
            Face::Cone(e) | Face::End(e) => {
                let (th, tx, _) = self.angle(k, x, self.u[e]);
                (
                    [x, self.u[e], c, th - (x - c) / l],
                    [1.0, 0.0, 0.0, tx - 1.0 / l],
                    [0.0, 0.0, 1.0, 1.0 / l],
                )
            }
        }
    }

    /// The point of an edge at its coordinate `a`, at `t = 0`, and its slope.
    fn on_edge(&self, e: Edge, a: f64) -> (P4, P4) {
        match e {
            Edge::X(c, s) => (
                [a, self.u[c], self.xi(s, self.u[c]), 0.0],
                [1.0, 0.0, 0.0, 0.0],
            ),
            Edge::U(x, s) => (
                [self.x[x], a, self.xi(s, a), 0.0],
                [0.0, 1.0, -S[s] * self.m.tan, 0.0],
            ),
            Edge::Xi(x, c) => ([self.x[x], self.u[c], a, 0.0], [0.0, 0.0, 1.0, 0.0]),
        }
    }

    /// An edge's coordinate at its two corners.
    fn span(&self, e: Edge) -> [f64; 2] {
        match e {
            Edge::X(..) => self.x,
            Edge::U(..) => self.u,
            Edge::Xi(_, c) => [self.xi(0, self.u[c]), self.xi(1, self.u[c])],
        }
    }

    /// The time a contact passes an edge's point `a`.
    fn time_on_edge(&self, e: Edge, k: Contact, a: f64) -> f64 {
        let (q, _) = self.on_edge(e, a);
        self.angle(k, q[0], q[1]).0 - (q[0] - q[2]) / self.m.l
    }

    /// The `x` at which a contact stands at time `t` on its face's line `c`, near `x`.
    fn solve_x(&self, k: Contact, t: f64, c: f64, mut x: f64) -> f64 {
        for _ in 0..30 {
            let (q, dx, _) = self.on_contact(k, x, c);
            let step = (q[3] - t) / dx[3];
            x -= step;
            if step.abs() <= 4e-16 * x.abs() {
                break;
            }
        }
        x
    }

    fn corner(&self, c: Corner, t: f64) -> P4 {
        [self.x[c.0], self.u[c.1], self.xi(c.2, self.u[c.1]), t]
    }

    /// A curve's point at `f ∈ [0, 1]`, and its slope.
    fn curve(&self, c: &Curve, f: f64) -> (P4, P4) {
        match *c {
            Curve::Line(a, b) => (mix(a, b, f), [0, 1, 2, 3].map(|i| b[i] - a[i])),
            Curve::OnEdge(e, k, [a0, a1]) => {
                let (mut q, mut d) = self.on_edge(e, a0 + f * (a1 - a0));
                let (th, tx, tu) = self.angle(k, q[0], q[1]);
                q[3] = th - (q[0] - q[2]) / self.m.l;
                d[3] = tx * d[0] + tu * d[1] - (d[0] - d[2]) / self.m.l;
                (q, d.map(|v| v * (a1 - a0)))
            }
            Curve::AtPose(k, p, [c0, c1], [x0, x1]) => {
                let c = c0 + f * (c1 - c0);
                let x = self.solve_x(k, self.t[p], c, x0 + f * (x1 - x0));
                let (mut q, dx, dc) = self.on_contact(k, x, c);
                q[3] = self.t[p];
                let slope = -dc[3] / dx[3];
                (
                    q,
                    [0, 1, 2, 3].map(|i| {
                        if i == 3 {
                            0.0
                        } else {
                            (dc[i] + slope * dx[i]) * (c1 - c0)
                        }
                    }),
                )
            }
            Curve::Chord(k, a, b) => {
                let (q, dx, dc) =
                    self.on_contact(k, a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]));
                (
                    q,
                    [0, 1, 2, 3].map(|i| dx[i] * (b[0] - a[0]) + dc[i] * (b[1] - a[1])),
                )
            }
        }
    }

    /// The point on the gear, with its derivatives along two directions of `(x, u, ξ, t)`.
    fn place(&self, q: P4, da: P4, db: P4) -> (V3, V3, V3) {
        let m = &self.m;
        let x: D = [q[0], da[0], db[0]];
        let r: D = [
            m.r0 + m.kappa * q[0] + q[1],
            m.kappa * da[0] + da[1],
            m.kappa * db[0] + db[1],
        ];
        let th: D = [
            (q[0] - q[2]) / m.l + q[3],
            (da[0] - da[2]) / m.l + da[3],
            (db[0] - db[2]) / m.l + db[3],
        ];
        m.place(0.0, x, r, th, [q[2], da[2], db[2]])
    }

    fn point(&self, q: P4) -> V3 {
        self.place(q, [0.0; 4], [0.0; 4]).0
    }

    /// A sheet's point at its two coordinates, with the slopes of `(x, u, ξ, t)` in both.
    fn sheet(&self, sheet: Sheet, a: f64, b: f64) -> (P4, P4, P4) {
        let still = [0.0, 0.0, 0.0, 1.0];
        match sheet {
            Sheet::Contact(k) => self.on_contact(k, a, b),
            Sheet::Edge(e) => {
                let (mut q, d) = self.on_edge(e, a);
                q[3] = b;
                (q, d, still)
            }
            Sheet::Pose(face, p) => {
                let t = self.t[p];
                match face {
                    Face::End(e) => (
                        [self.x[e], a, b, t],
                        [0.0, 1.0, 0.0, 0.0],
                        [0.0, 0.0, 1.0, 0.0],
                    ),
                    Face::Cone(e) => (
                        [a, self.u[e], b, t],
                        [1.0, 0.0, 0.0, 0.0],
                        [0.0, 0.0, 1.0, 0.0],
                    ),
                    Face::Flank(s) => (
                        [a, b, self.xi(s, b), t],
                        [1.0, 0.0, 0.0, 0.0],
                        [0.0, 1.0, -S[s] * self.m.tan, 0.0],
                    ),
                }
            }
        }
    }
}

/// Which two of `(x, u, ξ, t)` a sheet is drawn in.
fn axes(sheet: Sheet) -> [usize; 2] {
    match sheet {
        Sheet::Contact(Contact { face, .. }) | Sheet::Pose(face, _) => match face {
            Face::End(_) => [1, 2],
            Face::Cone(_) => [0, 2],
            Face::Flank(_) => [0, 1],
        },
        Sheet::Edge(Edge::X(..)) => [0, 3],
        Sheet::Edge(Edge::U(..)) => [1, 3],
        Sheet::Edge(Edge::Xi(..)) => [2, 3],
    }
}

/// An edge's two faces.
fn faces(e: Edge) -> [Face; 2] {
    match e {
        Edge::X(c, s) => [Face::Cone(c), Face::Flank(s)],
        Edge::U(x, s) => [Face::End(x), Face::Flank(s)],
        Edge::Xi(x, c) => [Face::End(x), Face::Cone(c)],
    }
}

/// An edge's two corners, in the order of its coordinate.
fn corners(e: Edge) -> [Corner; 2] {
    match e {
        Edge::X(c, s) => [(0, c, s), (1, c, s)],
        Edge::U(x, s) => [(x, 0, s), (x, 1, s)],
        Edge::Xi(x, c) => [(x, c, 0), (x, c, 1)],
    }
}

/// Which of `(x, u, ξ)` an edge runs along.
fn axis_of(e: Edge) -> usize {
    match e {
        Edge::X(..) => 0,
        Edge::U(..) => 1,
        Edge::Xi(..) => 2,
    }
}

fn all_corners() -> impl Iterator<Item = Corner> {
    (0..8).map(|i| (i & 1, i >> 1 & 1, i >> 2))
}

fn all_edges() -> Vec<Edge> {
    let two = [(0, 0), (0, 1), (1, 0), (1, 1)];
    two.iter()
        .map(|&(a, b)| Edge::X(a, b))
        .chain(two.iter().map(|&(a, b)| Edge::U(a, b)))
        .chain(two.iter().map(|&(a, b)| Edge::Xi(a, b)))
        .collect()
}

/// The nodes and arcs of the raw boundary.
struct Graph {
    at: BTreeMap<Node, P4>,
    arcs: Vec<Arc>,
}

impl Turn {
    fn new(sweep: &ThreadSweep) -> Result<Turn, String> {
        let w = &sweep.worm;
        if sweep.teeth == 0 {
            return Err("a gear needs teeth".into());
        }
        let m = Mesh::new(w, sweep.teeth as f64, 0.5 * (w.x0 + w.x1));
        if m.l == 0.0 || w.x0 >= w.x1 || w.below + w.above <= 0.0 || sweep.t0 >= sweep.t1 {
            return Err("the thread needs a length, a height, a lead and a turn".into());
        }
        let ends = [w.r_pitch + m.kappa * w.x0, w.r_pitch + m.kappa * w.x1];
        if ends[0].min(ends[1]) <= w.below {
            return Err("the thread's root reaches the worm's axis".into());
        }
        for u in [-w.below, w.above] {
            let half = w.half_width - u * m.tan;
            if half <= 0.0 || half >= PI * m.l.abs() {
                return Err(
                    "the thread's width leaves no gap between its turns, or none at all".into(),
                );
            }
        }
        if m.a.abs() <= ends[0].max(ends[1]) + w.above {
            return Err("the gear's axis passes the thread nearer than its tip: its ends move both ways at once".into());
        }
        let turn = Turn {
            m,
            x: [w.x0, w.x1],
            u: [-w.below, w.above],
            t: [sweep.t0, sweep.t1],
        };
        turn.regular()?;
        Ok(turn)
    }

    /// What the construction rests on, each proved over the whole of the faces: the contacts exist
    /// there, their two branches apart; `t` is monotone along the thread on them; a cone's and a
    /// flank's never pass each other on the edge between them.
    fn regular(&self) -> Result<(), String> {
        let m = &self.m;
        for c in 0..2 {
            if !m.cone_apart(self.x, self.u[c]) {
                return Err("a cone's contact with the gear begins or ends on the thread".into());
            }
            for b in 0..2 {
                // the slope of the contact's angle falls with |x + κ r|, so the ends tell
                let k = Contact {
                    face: Face::Cone(c),
                    b,
                    m: 0,
                };
                if self
                    .x
                    .iter()
                    .any(|&x| self.on_contact(k, x, 0.0).1[3] * m.l > -1e-3)
                {
                    return Err("a cone's contact stands still along the thread".into());
                }
                let meet = |x: Jet| {
                    m.flank_on_cone_range(
                        S[b],
                        x,
                        Jet::from(m.r0 + self.u[c]) + Jet::from(m.kappa) * x,
                    )
                };
                if zeros(&meet, self.x[0], self.x[1]).is_none_or(|z| !z.is_empty()) {
                    return Err(
                        "a cone's and a flank's contacts pass each other on an edge of the thread"
                            .into(),
                    );
                }
            }
        }
        for s in S {
            if !m.flank_apart(s, self.x, self.u) {
                return Err("a flank's two contacts with the gear meet on the thread".into());
            }
            if !S.iter().all(|&k| m.flank_passes(s, k, self.x, self.u)) {
                return Err("a flank's contact stands still along the thread".into());
            }
        }
        Ok(())
    }

    /// `N g` of a face (up to its sign) at a place, as ranges; an end's keeps its sign.
    fn g_range(&self, face: Face, q: [Jet; 4]) -> Jet {
        let m = &self.m;
        let r = Jet::from(m.r0) + Jet::from(m.kappa) * q[0] + q[1];
        let th = (q[0] - q[2]) / m.l.into() + q[3];
        match face {
            Face::End(_) => 1.0.into(),
            Face::Cone(_) => m.cone_range(q[0], r, th),
            Face::Flank(s) => m.flank_range(S[s], q[0], r, th),
        }
    }

    /// Proves that `at` holds every place where a contact passes an edge at a pose or a corner on
    /// its way: these are the zeros of the faces' `g` along the edge at that time, and at the
    /// corner over time. (With `t` monotone along the thread, a contact at a pose has its ends on
    /// edges, so nothing is left out elsewhere either.)
    fn complete(&self, at: &BTreeMap<Node, P4>) -> Result<(), String> {
        let check = |g: &dyn Fn(Jet) -> Jet, span: [f64; 2], mut known: Vec<f64>| {
            known.sort_by(f64::total_cmp);
            match zeros(g, span[0], span[1]) {
                Some(z) if z.len() == known.len() && z.iter().zip(&known).all(|(z, a)| z[0] - 1e-9 <= *a && *a <= z[1] + 1e-9) => Ok(()),
                Some(z) => Err(format!("{} places where a contact passes an edge or a corner of the thread, {} expected", known.len(), z.len())),
                None => Err("a contact only just touches an edge or a corner of the thread".to_string()),
            }
        };
        for e in all_edges() {
            let i = axis_of(e);
            let along = |a: Jet| -> [Jet; 3] {
                let u = |c: usize| Jet::from(self.u[c]);
                let xi = |s: usize, u: Jet| {
                    Jet::from(S[s]) * (Jet::from(self.m.half) - u * self.m.tan.into())
                };
                match e {
                    Edge::X(c, s) => [a, u(c), xi(s, u(c))],
                    Edge::U(x, s) => [self.x[x].into(), a, xi(s, a)],
                    Edge::Xi(x, c) => [self.x[x].into(), u(c), a],
                }
            };
            for face in faces(e) {
                for p in 0..2 {
                    let known = at.iter().filter(|(n, _)| matches!(n, Node::EdgeContact(e1, k, p1, _) if *e1 == e && k.face == face && *p1 == p));
                    let g = |a: Jet| {
                        let [x, u, xi] = along(a);
                        self.g_range(face, [x, u, xi, self.t[p].into()])
                    };
                    check(&g, self.span(e), known.map(|(_, q)| q[i]).collect())?;
                }
            }
        }
        for c in all_corners() {
            let [x, u, xi, _] = self.corner(c, 0.0).map(Jet::from);
            for face in [Face::Cone(c.1), Face::Flank(c.2)] {
                let known = at.iter().filter(
                    |(n, _)| matches!(n, Node::CornerContact(c1, k) if *c1 == c && k.face == face),
                );
                check(
                    &|t| self.g_range(face, [x, u, xi, t]),
                    self.t,
                    known.map(|(_, q)| q[3]).collect(),
                )?;
            }
        }
        Ok(())
    }

    /// Every contact with some part between the two poses.
    fn contacts(&self) -> Vec<Contact> {
        let mut out = Vec::new();
        for face in [Face::Cone(0), Face::Cone(1), Face::Flank(0), Face::Flank(1)] {
            for b in 0..2 {
                // t is monotone along x, and turns little across: a turn more either way than the
                // corners tell should hold them all (`complete` proves it; one with no part between
                // the poses gets no nodes)
                let k = Contact { face, b, m: 0 };
                let cross = match face {
                    Face::Cone(c) => [self.xi(0, self.u[c]), self.xi(1, self.u[c])],
                    _ => self.u,
                };
                let ts = [(0, 0), (0, 1), (1, 0), (1, 1)]
                    .map(|(i, j)| self.on_contact(k, self.x[i], cross[j]).0[3]);
                let (lo, hi) = ts.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &t| {
                    (a.0.min(t), a.1.max(t))
                });
                let first = ((self.t[0] - hi) / (2.0 * PI)).floor() as i32 - 1;
                let last = ((self.t[1] - lo) / (2.0 * PI)).ceil() as i32 + 1;
                out.extend((first..=last).map(|m| Contact { face, b, m }));
            }
        }
        out
    }

    fn graph(&self) -> Result<Graph, String> {
        let mut at: BTreeMap<Node, P4> = BTreeMap::new();
        let mut arcs: Vec<Arc> = Vec::new();
        let contacts = self.contacts();
        let close = 1e-7;
        for c in all_corners() {
            for p in 0..2 {
                at.insert(Node::CornerPose(c, p), self.corner(c, self.t[p]));
            }
        }
        // the contacts along the edges
        for e in all_edges() {
            let [a0, a1] = self.span(e);
            for &k in contacts.iter().filter(|k| faces(e).contains(&k.face)) {
                let time = |a: f64| self.time_on_edge(e, k, a);
                let mut ends: Vec<(f64, Node)> = Vec::new();
                for (a, c) in [(a0, corners(e)[0]), (a1, corners(e)[1])] {
                    let t = time(a);
                    if self.t.iter().any(|&p| (t - p).abs() < close) {
                        return Err(
                            "a contact passes a corner of the thread at its first or last pose"
                                .into(),
                        );
                    }
                    if self.t[0] < t && t < self.t[1] {
                        ends.push((a, Node::CornerContact(c, k)));
                    }
                }
                // between the places where the contact turns back in time it passes a pose once
                let slope = |a: f64| {
                    self.curve(&Curve::OnEdge(e, k, [a0, a1]), (a - a0) / (a1 - a0))
                        .1[3]
                };
                let step = |i: usize| a0 + (a1 - a0) * i as f64 / 64.0;
                let mut turns = vec![a0];
                turns.extend(
                    (0..64)
                        .filter(|&i| slope(step(i)) * slope(step(i + 1)) < 0.0)
                        .filter_map(|i| root(&slope, step(i), step(i + 1))),
                );
                turns.push(a1);
                for p in 0..2 {
                    if turns.iter().any(|&a| (time(a) - self.t[p]).abs() < close) {
                        return Err("a contact only just reaches an edge of the thread at its first or last pose".into());
                    }
                    let found = turns
                        .windows(2)
                        .filter_map(|w| root(&|a| time(a) - self.t[p], w[0], w[1]));
                    ends.extend(
                        found
                            .enumerate()
                            .map(|(i, a)| (a, Node::EdgeContact(e, k, p, i))),
                    );
                }
                ends.sort_by(|p, q| p.0.total_cmp(&q.0));
                for &(a, n) in &ends {
                    let mut q = self.on_edge(e, a).0;
                    q[3] = match n {
                        Node::EdgeContact(_, _, p, _) => self.t[p],
                        _ => time(a),
                    };
                    at.insert(n, q);
                }
                for w in ends.windows(2) {
                    let t = time(0.5 * (w[0].0 + w[1].0));
                    if w[1].0 - w[0].0 < close {
                        return Err(
                            "two of the places where the sweep's sheets change fall together"
                                .into(),
                        );
                    }
                    if self.t[0] < t && t < self.t[1] {
                        arcs.push(Arc {
                            nodes: [w[0].1, w[1].1],
                            curve: Curve::OnEdge(e, k, [w[0].0, w[1].0]),
                            sheets: [Sheet::Contact(k), Sheet::Edge(e)],
                        });
                    }
                }
            }
        }
        self.complete(&at)?;
        // the contacts at the poses
        for &k in &contacts {
            for p in 0..2 {
                let c = axes(Sheet::Contact(k))[1];
                let mut ends: Vec<(Node, P4)> =
                    at.iter().filter(|(n, _)| matches!(n, Node::EdgeContact(_, k1, p1, _) if *k1 == k && *p1 == p)).map(|(n, q)| (*n, *q)).collect();
                ends.sort_by(|p, q| p.1[c].total_cmp(&q.1[c]));
                // a graph over the cross coordinate, on the face where its x is
                for w in ends.windows(2) {
                    let (a, b) = (w[0].1, w[1].1);
                    if b[c] - a[c] < close {
                        return Err(
                            "two of the places where the sweep's sheets change fall together"
                                .into(),
                        );
                    }
                    let x = self.solve_x(k, self.t[p], 0.5 * (a[c] + b[c]), 0.5 * (a[0] + b[0]));
                    if self.x[0] < x && x < self.x[1] {
                        arcs.push(Arc {
                            nodes: [w[0].0, w[1].0],
                            curve: Curve::AtPose(k, p, [a[c], b[c]], [a[0], b[0]]),
                            sheets: [Sheet::Contact(k), Sheet::Pose(k.face, p)],
                        });
                    }
                }
            }
        }
        // the edges at the poses, and the corners' paths: which sheets they lie between is told
        // by the faces' velocities in the middle of each stretch
        let mut stretch = |along: Vec<(f64, Node, P4)>,
                           among: &dyn Fn(P4) -> Vec<Sheet>|
         -> Result<(), String> {
            let mut along = along;
            along.sort_by(|p, q| p.0.total_cmp(&q.0));
            for w in along.windows(2) {
                if w[1].0 - w[0].0 < close {
                    return Err(
                        "two of the places where the sweep's sheets change fall together".into(),
                    );
                }
                let sheets = among(mix(w[0].2, w[1].2, 0.5));
                match sheets[..] {
                    [] => {}
                    [a, b] => arcs.push(Arc {
                        nodes: [w[0].1, w[1].1],
                        curve: Curve::Line(w[0].2, w[1].2),
                        sheets: [a, b],
                    }),
                    _ => return Err(format!("{} sheets meet along one curve", sheets.len())),
                }
            }
            Ok(())
        };
        for e in all_edges() {
            let free = axis_of(e);
            for p in 0..2 {
                let nodes = at
                    .iter()
                    .filter(|(n, _)| match n {
                        Node::CornerPose(c, p1) => *p1 == p && corners(e).contains(c),
                        Node::EdgeContact(e1, _, p1, _) => *e1 == e && *p1 == p,
                        _ => false,
                    })
                    .map(|(n, q)| (q[free], *n, *q))
                    .collect();
                stretch(nodes, &|q| {
                    let g = faces(e).map(|f| self.g(f, q));
                    let mut on: Vec<Sheet> = (0..2)
                        .filter(|&i| g[i] * S[p] > 0.0)
                        .map(|i| Sheet::Pose(faces(e)[i], p))
                        .collect();
                    if g[0] * g[1] < 0.0 {
                        on.push(Sheet::Edge(e));
                    }
                    on
                })?;
            }
        }
        for c in all_corners() {
            let nodes = at
                .iter()
                .filter(|(n, _)| matches!(n, Node::CornerPose(c1, _) | Node::CornerContact(c1, _) if *c1 == c))
                .map(|(n, q)| (q[3], *n, *q))
                .collect();
            stretch(nodes, &|q| {
                [Edge::X(c.1, c.2), Edge::U(c.0, c.2), Edge::Xi(c.0, c.1)]
                    .into_iter()
                    .filter(|&e| {
                        let [f, h] = faces(e);
                        self.g(f, q) * self.g(h, q) < 0.0
                    })
                    .map(Sheet::Edge)
                    .collect()
            })?;
        }
        Ok(Graph { at, arcs })
    }
}

/// A side of a polygon: its arc, and whether it runs the arc's own way.
type Run = (usize, bool);

/// A quadrilateral or triangle of a sheet, by its sides: along `v = 0` and `v = 1` (from `u = 0`),
/// `u = 0` (none for a triangle, a point) and `u = 1` (from `v = 0`).
struct Cell {
    turn: Rc<Turn>,
    sheet: Sheet,
    axes: [usize; 2],
    sides: [(Curve, bool); 4],
    /// The point the side `u = 0` is, for a triangle.
    apex: Option<[f64; 2]>,
    /// The corners' coordinates: `(0,0)`, `(1,0)`, `(0,1)`, `(1,1)`.
    corner: [[f64; 2]; 4],
}

impl Cell {
    fn new(turn: &Rc<Turn>, sheet: Sheet, sides: [(Curve, bool); 4], apex: bool) -> Cell {
        let mut c = Cell {
            turn: turn.clone(),
            sheet,
            axes: axes(sheet),
            sides,
            apex: None,
            corner: [[0.0; 2]; 4],
        };
        c.corner = [
            c.side(0, 0.0).0,
            c.side(0, 1.0).0,
            c.side(1, 0.0).0,
            c.side(1, 1.0).0,
        ];
        c.apex = apex.then_some(c.corner[0]);
        c
    }

    /// Side `i` at `f`, in the sheet's coordinates, with its slope.
    fn side(&self, i: usize, f: f64) -> ([f64; 2], [f64; 2]) {
        if let (2, Some(p)) = (i, self.apex) {
            return (p, [0.0; 2]);
        }
        let (curve, ahead) = &self.sides[i];
        let (q, d) = self.turn.curve(curve, if *ahead { f } else { 1.0 - f });
        let sign = if *ahead { 1.0 } else { -1.0 };
        (self.axes.map(|k| q[k]), self.axes.map(|k| sign * d[k]))
    }

    /// The Coons map of the sides, with its derivatives.
    fn coons(&self, u: f64, v: f64) -> ([f64; 2], [f64; 2], [f64; 2]) {
        let (b, db) = self.side(0, u);
        let (t, dt) = self.side(1, u);
        let (l, dl) = self.side(2, v);
        let (r, dr) = self.side(3, v);
        let c = &self.corner;
        let mut out = ([0.0; 2], [0.0; 2], [0.0; 2]);
        for i in 0..2 {
            let (c00, c10, c01, c11) = (c[0][i], c[1][i], c[2][i], c[3][i]);
            out.0[i] = (1.0 - v) * b[i] + v * t[i] + (1.0 - u) * l[i] + u * r[i]
                - ((1.0 - v) * ((1.0 - u) * c00 + u * c10) + v * ((1.0 - u) * c01 + u * c11));
            out.1[i] = (1.0 - v) * db[i] + v * dt[i] - l[i] + r[i]
                - ((1.0 - v) * (c10 - c00) + v * (c11 - c01));
            out.2[i] = t[i] - b[i] + (1.0 - u) * dl[i] + u * dr[i]
                - ((1.0 - u) * (c01 - c00) + u * (c11 - c10));
        }
        out
    }

    /// Whether the map keeps one orientation, looked at on a grid (its corner at a point aside).
    fn upright(&self) -> bool {
        const N: usize = 16;
        let mut sign = 0.0;
        (0..=N).all(|i| {
            (0..=N).all(|j| {
                let u = if self.apex.is_some() {
                    (i as f64 + 0.05) / (N as f64 + 0.05)
                } else {
                    i as f64 / N as f64
                };
                let (_, pu, pv) = self.coons(u, j as f64 / N as f64);
                let d = (pu[0] * pv[1] - pu[1] * pv[0]) / if self.apex.is_some() { u } else { 1.0 };
                if sign == 0.0 {
                    sign = d;
                }
                d * sign > 1e-3 * sign * sign
            })
        })
    }
}

impl Patch for Cell {
    fn eval(&self, u: f64, v: f64) -> V3 {
        let ([a, b], _, _) = self.coons(u, v);
        self.turn.point(self.turn.sheet(self.sheet, a, b).0)
    }
    fn domain(&self) -> [f64; 4] {
        [0.0, 1.0, 0.0, 1.0]
    }
    fn derivs(&self, u: f64, v: f64) -> Option<(V3, V3)> {
        let ([a, b], pu, pv) = self.coons(u, v);
        let (q, da, db) = self.turn.sheet(self.sheet, a, b);
        let along = |p: [f64; 2]| [0, 1, 2, 3].map(|i| da[i] * p[0] + db[i] * p[1]);
        let (_, xu, xv) = self.turn.place(q, along(pu), along(pv));
        Some((xu, xv))
    }
}

/// Cuts one sheet's polygons into cells, adding its chords to the arcs.
struct Cutter<'a> {
    turn: &'a Rc<Turn>,
    sheet: Sheet,
    curves: &'a mut Vec<Curve>,
}

impl Cutter<'_> {
    /// A side's points in the sheet's coordinates, `n` steps from its start.
    fn trace(&self, r: Run, n: usize) -> Vec<[f64; 2]> {
        let ax = axes(self.sheet);
        (0..=n)
            .map(|i| {
                let f = i as f64 / n as f64;
                let q = self
                    .turn
                    .curve(&self.curves[r.0], if r.1 { f } else { 1.0 - f })
                    .0;
                ax.map(|k| q[k])
            })
            .collect()
    }

    fn start(&self, r: Run) -> [f64; 2] {
        self.trace(r, 1)[0]
    }

    /// The angle in space at `p` between two directions of the sheet's coordinates.
    fn angle(&self, p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
        let (q, da, db) = self.turn.sheet(self.sheet, p[0], p[1]);
        let along = |d: [f64; 2]| [0, 1, 2, 3].map(|i| da[i] * d[0] + db[i] * d[1]);
        let (_, x, y) = self.turn.place(q, along(a), along(b));
        norm(crate::motion::cross(x, y)).atan2(crate::motion::dot(x, y))
    }

    fn cell(&self, poly: &[Run], first: usize) -> Option<Cell> {
        let n = poly.len();
        let side = |i: usize, along: bool| {
            let (c, ahead) = poly[(first + i) % n];
            (self.curves[c], ahead == along)
        };
        // round the polygon: bottom, right, top and left; a triangle's apex is its first corner
        let c = if n == 4 {
            Cell::new(
                self.turn,
                self.sheet,
                [side(0, true), side(2, false), side(3, false), side(1, true)],
                false,
            )
        } else {
            Cell::new(
                self.turn,
                self.sheet,
                [side(0, true), side(2, false), side(0, true), side(1, true)],
                true,
            )
        };
        c.upright().then_some(c)
    }

    fn cut(&mut self, poly: Vec<Run>, out: &mut Vec<(Cell, Vec<Run>)>) -> Result<(), String> {
        let n = poly.len();
        if n < 3 {
            return Err("a piece of a sheet has only two sides".into());
        }
        if n == 4 {
            if let Some(c) = self.cell(&poly, 0) {
                out.push((c, poly));
                return Ok(());
            }
        }
        let steps = 24;
        let sides: Vec<Vec<[f64; 2]>> = poly.iter().map(|&r| self.trace(r, steps)).collect();
        // the corner's angle between its two sides, by the sides' own first steps
        let dir = |a: [f64; 2], b: [f64; 2]| [b[0] - a[0], b[1] - a[1]];
        if n == 3 {
            // the point is best where the sides close in on each other anyway
            let angle = |i: usize| {
                self.angle(
                    sides[i][0],
                    dir(sides[i][0], sides[i][1]),
                    dir(sides[i][0], sides[(i + 2) % 3][steps - 1]),
                )
            };
            let mut order = [0, 1, 2];
            order.sort_by(|&i, &j| angle(i).total_cmp(&angle(j)));
            for first in order {
                if let Some(c) = self.cell(&poly, first) {
                    out.push((c, (0..3).map(|i| poly[(first + i) % 3]).collect()));
                    return Ok(());
                }
            }
            return Err("a three-sided piece of a sheet folds over".into());
        }
        let outline: Vec<[f64; 2]> = sides
            .iter()
            .flat_map(|s| s[..steps].iter().copied())
            .collect();
        let within = |p: [f64; 2]| {
            let mut odd = false;
            for (i, a) in outline.iter().enumerate() {
                let b = outline[(i + 1) % outline.len()];
                if (a[1] > p[1]) != (b[1] > p[1])
                    && p[0] < a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
                {
                    odd = !odd;
                }
            }
            odd
        };
        let mut best: Option<(f64, usize, usize)> = None;
        for i in 0..n {
            for j in i + 2..n {
                if i == 0 && j == n - 1 {
                    continue;
                }
                let (a, b) = (sides[i][0], sides[j][0]);
                if !(1..64).all(|k| {
                    within([
                        a[0] + (b[0] - a[0]) * k as f64 / 64.0,
                        a[1] + (b[1] - a[1]) * k as f64 / 64.0,
                    ])
                }) {
                    continue;
                }
                let at = |i: usize, d: [f64; 2]| {
                    let (p, back) = (sides[i][0], sides[(i + n - 1) % n][steps - 1]);
                    self.angle(p, d, dir(p, sides[i][1]))
                        .min(self.angle(p, d, dir(p, back)))
                };
                let score = at(i, dir(a, b)).min(at(j, dir(b, a)));
                if best.is_none_or(|s| score > s.0) {
                    best = Some((score, i, j));
                }
            }
        }
        let Some((_, i, j)) = best else {
            return Err("a piece of a sheet cannot be cut by chords".into());
        };
        let (a, b) = (self.start(poly[i]), self.start(poly[j]));
        self.curves.push(match self.sheet {
            Sheet::Contact(k) => Curve::Chord(k, a, b),
            s => Curve::Line(
                self.turn.sheet(s, a[0], a[1]).0,
                self.turn.sheet(s, b[0], b[1]).0,
            ),
        });
        let chord = self.curves.len() - 1;
        let mut near = poly[i..j].to_vec();
        near.push((chord, false));
        let mut far = poly[j..].to_vec();
        far.extend_from_slice(&poly[..i]);
        far.push((chord, true));
        self.cut(near, out)?;
        self.cut(far, out)
    }
}

/// The raw boundary of a thread's sweep, with its membership test, mesh grids, and the count of
/// points that test could not settle.
pub fn raw_shell(
    sweep: &ThreadSweep,
) -> Result<(RawShell<'static>, Vec<(usize, usize)>, Doubts), String> {
    let turn = Rc::new(Turn::new(sweep)?);
    let graph = turn.graph()?;
    let debug = std::env::var("ENVELOPE_DEBUG").is_ok();
    let mut of: BTreeMap<Sheet, BTreeMap<Node, Vec<Run>>> = BTreeMap::new();
    for (i, arc) in graph.arcs.iter().enumerate() {
        for s in arc.sheets {
            let nodes = of.entry(s).or_default();
            nodes.entry(arc.nodes[0]).or_default().push((i, true));
            nodes.entry(arc.nodes[1]).or_default().push((i, false));
        }
    }
    let mut curves: Vec<Curve> = graph.arcs.iter().map(|a| a.curve).collect();
    let mut cells: Vec<(Cell, Vec<Run>)> = Vec::new();
    for (&sheet, nodes) in &of {
        if let Some((n, runs)) = nodes.iter().find(|(_, r)| r.len() != 2) {
            return Err(format!(
                "{} sides of a sheet meet at one place ({sheet:?}, {n:?})",
                runs.len()
            ));
        }
        let mut left: Vec<usize> = nodes
            .values()
            .flatten()
            .filter(|r| r.1)
            .map(|r| r.0)
            .collect();
        while let Some(&first) = left.first() {
            let mut loop_ = vec![(first, true)];
            left.retain(|&i| i != first);
            let mut end = graph.arcs[first].nodes[1];
            while end != graph.arcs[first].nodes[0] {
                let last = loop_[loop_.len() - 1].0;
                let Some(&next) = nodes[&end].iter().find(|r| r.0 != last) else {
                    return Err("a sheet's sides do not close".into());
                };
                loop_.push(next);
                left.retain(|&i| i != next.0);
                end = graph.arcs[next.0].nodes[next.1 as usize];
            }
            if debug {
                eprintln!("{sheet:?}: {} sides", loop_.len());
                for r in &loop_ {
                    let a = &graph.arcs[r.0];
                    eprintln!(
                        "    {:?} {:.4?}",
                        a.nodes[1 - r.1 as usize],
                        graph.at[&a.nodes[1 - r.1 as usize]]
                    );
                }
            }
            Cutter {
                turn: &turn,
                sheet,
                curves: &mut curves,
            }
            .cut(loop_, &mut cells)?;
        }
    }
    // the arcs' lengths, and how finely each is to be meshed: alike across a cell
    let points: Vec<Vec<V3>> = curves
        .iter()
        .map(|c| {
            (0..=32)
                .map(|i| turn.point(turn.curve(c, i as f64 / 32.0).0))
                .collect()
        })
        .collect();
    let mut bx = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for p in points.iter().flatten() {
        for i in 0..3 {
            bx[0][i] = bx[0][i].min(p[i]);
            bx[1][i] = bx[1][i].max(p[i]);
        }
    }
    let size = norm(sub(bx[1], bx[0]));
    let mut class: Vec<usize> = (0..curves.len()).collect();
    fn find(class: &mut [usize], mut i: usize) -> usize {
        while class[i] != i {
            class[i] = class[class[i]];
            i = class[i];
        }
        i
    }
    // which sides of a cell face each other: a quadrilateral's bottom and top, right and left; a
    // triangle's two sides at its point
    for (_, runs) in &cells {
        for (i, j) in if runs.len() == 4 {
            vec![(0, 2), (1, 3)]
        } else {
            vec![(0, 2)]
        } {
            let (a, b) = (find(&mut class, runs[i].0), find(&mut class, runs[j].0));
            class[a.max(b)] = a.min(b);
        }
    }
    let unit = size / 100.0;
    let mut steps: HashMap<usize, usize> = HashMap::new();
    for (i, p) in points.iter().enumerate() {
        let len: f64 = p.windows(2).map(|w| norm(sub(w[1], w[0]))).sum();
        let c = find(&mut class, i);
        let n = steps.entry(c).or_insert(8);
        *n = (*n).max(((len / unit).ceil() as usize).min(64));
    }
    if debug {
        eprintln!(
            "{} nodes, {} arcs, {} sheets, {} cells, size {size}",
            graph.at.len(),
            graph.arcs.len(),
            of.len(),
            cells.len()
        );
    }
    let mut sh = Shell::default();
    let mut collapsed = Vec::new();
    let mut seen: HashMap<usize, (usize, Side, bool)> = HashMap::new();
    for (cell, runs) in cells {
        // (side, run, whether the run's way is the side's own)
        let sides: Vec<(Side, Run, bool)> = if runs.len() == 4 {
            vec![
                (Side::V0, runs[0], true),
                (Side::U1, runs[1], true),
                (Side::V1, runs[2], false),
                (Side::U0, runs[3], false),
            ]
        } else {
            vec![
                (Side::V0, runs[0], true),
                (Side::U1, runs[1], true),
                (Side::V1, runs[2], false),
            ]
        };
        let n = [0, 1].map(|i| steps[&find(&mut class, runs[i].0)]);
        let id = sh.add(Box::new(cell), (n[0], n[1]));
        if runs.len() == 3 {
            collapsed.push((id, Side::U0));
        }
        for (side, (arc, ahead), own) in sides {
            let way = ahead == own;
            match seen.remove(&arc) {
                None => {
                    seen.insert(arc, (id, side, way));
                }
                Some((other, s, w)) => sh.glue(other, s, id, side, w != way),
            }
        }
    }
    if !seen.is_empty() {
        return Err(format!(
            "{} sides of the raw boundary have no neighbour",
            seen.len()
        ));
    }
    let w = &sweep.worm;
    let thread = Thread {
        ay: w.axis_y,
        az: w.axis_z,
        n: sweep.teeth as f64,
        l: w.lead_per_radian,
        r0: w.r_pitch,
        kappa: turn.m.kappa,
        below: w.below,
        above: w.above,
        half: w.half_width,
        tan: turn.m.tan,
        ends: Some([w.x0, w.x1]),
    };
    let doubts = Doubts::default();
    let (count, [t0, t1]) = (doubts.clone(), turn.t);
    let inside = move |x: V3| match thread.reaches(t0, t1, x) {
        Reach::At(_, f) => f,
        Reach::Never => 1.0,
        Reach::Unsure => count.unsure(),
    };
    let shell = RawShell {
        patches: sh.patches,
        glue: sh.glue,
        inside: Box::new(inside),
        size,
        free: Vec::new(),
        collapsed,
        work_sd: None,
        embedded: 0..0,
    };
    Ok((shell, sh.grids, doubts))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{sweep_thread, sweep_thread_report};
    use occt_gprop::brep_gprop::{surface_properties_eps, volume_properties_eps};

    fn public() -> ThreadSweep {
        ThreadSweep {
            worm: TaperedWorm {
                axis_y: 30.0,
                axis_z: 6.0,
                lead_per_radian: 1.0,
                r_pitch: 6.0,
                taper_angle: 5f64.to_radians(),
                below: 2.5,
                above: 2.5,
                half_width: 0.5 * PI,
                flank_angle: 20f64.to_radians(),
                x0: 30.0,
                x1: 40.0,
            },
            teeth: 30,
            t0: 0.0,
            t1: 2.0 * PI,
        }
    }

    /// The shapes the tests go round: the public one, a cylinder's thread, a cone narrowing the
    /// other way, half a turn and two turns.
    fn shapes() -> Vec<ThreadSweep> {
        let mut out = vec![public(); 5];
        out[1].worm.taper_angle = 0.0;
        out[2].worm.taper_angle = -3f64.to_radians();
        out[2].worm.r_pitch = 10.0;
        out[3].t1 = PI;
        out[4].t1 = 4.0 * PI;
        out
    }

    /// Every side of every cell is glued to one other or is a point; glued sides are one curve;
    /// the cells' slopes are their differences'.
    #[test]
    fn the_raw_boundary_closes() {
        for sweep in shapes() {
            let (raw, _, _) = raw_shell(&sweep).unwrap();
            let at = |p: usize, side: Side, f: f64| match side {
                Side::U0 => raw.patches[p].eval(0.0, f),
                Side::U1 => raw.patches[p].eval(1.0, f),
                Side::V0 => raw.patches[p].eval(f, 0.0),
                Side::V1 => raw.patches[p].eval(f, 1.0),
            };
            let mut seen: HashMap<(usize, Side), usize> = HashMap::new();
            for g in &raw.glue {
                for f in [0.0, 0.13, 0.5, 0.77, 1.0] {
                    let (a, b) = (
                        at(g.pa, g.a, f),
                        at(g.pb, g.b, if g.flip { 1.0 - f } else { f }),
                    );
                    assert!(norm(sub(a, b)) < 1e-12 * raw.size, "{a:?} {b:?}");
                }
                *seen.entry((g.pa, g.a)).or_default() += 1;
                *seen.entry((g.pb, g.b)).or_default() += 1;
            }
            for &(p, side) in &raw.collapsed {
                assert!(norm(sub(at(p, side, 0.0), at(p, side, 0.8))) < 1e-13 * raw.size);
                *seen.entry((p, side)).or_default() += 1;
            }
            assert_eq!(seen.len(), 4 * raw.patches.len());
            assert!(seen.values().all(|&n| n == 1));
            for p in &raw.patches {
                let (u, v, e) = (0.37, 0.61, 1e-5);
                let (pu, pv) = p.derivs(u, v).unwrap();
                for i in 0..3 {
                    let du = (p.eval(u + e, v)[i] - p.eval(u - e, v)[i]) / (2.0 * e);
                    let dv = (p.eval(u, v + e)[i] - p.eval(u, v - e)[i]) / (2.0 * e);
                    assert!(
                        (du - pu[i]).abs() < 1e-6 && (dv - pv[i]).abs() < 1e-6,
                        "{du} {} {dv} {}",
                        pu[i],
                        pv[i]
                    );
                }
            }
        }
    }

    /// Points of the swept solid's boundary found with the membership test alone, by bisection
    /// between a point in it and one outside. Each is on some of the thread's faces at the one time
    /// the thread touches it, and their normal velocities there are what the sheets are chosen by:
    /// zero on one face, of both signs on an edge or at a corner, and at the first and last pose
    /// not all outward and not all inward.
    #[test]
    fn the_conditions_hold_where_the_membership_finds_the_boundary() {
        let mut kinds = [0; 4];
        for sweep in shapes() {
            let turn = Turn::new(&sweep).unwrap();
            let w = &sweep.worm;
            let thread = Thread {
                ay: w.axis_y,
                az: w.axis_z,
                n: turn.m.n,
                l: turn.m.l,
                r0: w.r_pitch,
                kappa: turn.m.kappa,
                below: w.below,
                above: w.above,
                half: w.half_width,
                tan: turn.m.tan,
                ends: Some([w.x0, w.x1]),
            };
            let when = |x: V3| match thread.reaches(sweep.t0, sweep.t1, x) {
                Reach::At(t, _) => Some(t),
                _ => None,
            };
            let mut state = 9_u64;
            let mut random = || {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                (state >> 11) as f64 / (1u64 << 53) as f64
            };
            let mut found = 0;
            while found < 100 {
                // a point of the thread at some time, and a direction out of it
                let u = -w.below + (w.below + w.above) * random();
                let q = [
                    w.x0 + (w.x1 - w.x0) * random(),
                    u,
                    (2.0 * random() - 1.0) * turn.xi(1, u),
                    sweep.t0 + (sweep.t1 - sweep.t0) * random(),
                ];
                let mut a = turn.point(q);
                let d = [random() - 0.5, random() - 0.5, random() - 0.5];
                let mut b = [0, 1, 2].map(|i| a[i] + 200.0 * d[i] / norm(d));
                for _ in 0..60 {
                    let c = [0, 1, 2].map(|i| 0.5 * (a[i] + b[i]));
                    // (stop above the membership's own resolution)
                    if norm(sub(a, b)) < 1e-10 {
                        break;
                    }
                    if when(c).is_some() {
                        a = c;
                    } else {
                        b = c;
                    }
                }
                let t = when(a).unwrap();
                // where on the thread it is then
                let (sn, cs) = (t / turn.m.n).sin_cos();
                let p = [a[0] * cs - a[1] * sn, a[0] * sn + a[1] * cs, a[2]];
                let (y, z) = (p[1] - w.axis_y, p[2] - w.axis_z);
                let u = y.hypot(z) - w.r_pitch - turn.m.kappa * p[0];
                let l = turn.m.l;
                let xi = p[0] + l * t - l * z.atan2(y);
                let xi = xi - 2.0 * PI * l * (xi / (2.0 * PI * l)).round();
                let near = 1e-8;
                let mut on: Vec<Face> = Vec::new();
                for e in 0..2 {
                    if (p[0] - turn.x[e]).abs() < near {
                        on.push(Face::End(e));
                    }
                    if (u - turn.u[e]).abs() < near {
                        on.push(Face::Cone(e));
                    }
                    if (xi - turn.xi(e, u)).abs() < near {
                        on.push(Face::Flank(e));
                    }
                }
                assert!(!on.is_empty(), "{a:?} is inside the thread at {t}");
                let g: Vec<f64> = on.iter().map(|&f| turn.g(f, [p[0], u, xi, t])).collect();
                let (lo, hi) = g.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |s, &v| {
                    (s.0.min(v), s.1.max(v))
                });
                let slack = 1e-3;
                let holds = if t - sweep.t0 < 1e-7 {
                    kinds[3] += 1;
                    lo < slack
                } else if sweep.t1 - t < 1e-7 {
                    kinds[3] += 1;
                    hi > -slack
                } else {
                    kinds[on.len() - 1] += 1;
                    lo < slack && hi > -slack
                };
                assert!(holds, "{on:?} with {g:?} at t {t}");
                found += 1;
            }
        }
        assert!(kinds[0] > 50 && kinds[1] > 50 && kinds[3] > 20, "{kinds:?}");
    }

    fn volume_and_area(s: &occt_topo::Shape) -> (f64, f64) {
        (
            volume_properties_eps(s, 1e-9, false, false)
                .unwrap()
                .0
                .mass(),
            surface_properties_eps(s, 1e-9, false).unwrap().0.mass(),
        )
    }

    /// The proofs agree with dense samples over all kinds of worms: what they pass no sample
    /// contradicts, and what they refuse some sample comes near to.
    #[test]
    fn the_proofs_agree_with_samples() {
        let mut state = 5_u64;
        let mut random = |a: f64, b: f64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            a + (b - a) * (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut seen = [[0; 2]; 3];
        for _ in 0..300 {
            let mut w = public().worm;
            w.axis_y = random(12.0, 60.0);
            w.lead_per_radian = random(0.3, 3.0) * if random(0.0, 1.0) < 0.3 { -1.0 } else { 1.0 };
            w.taper_angle = random(-12.0, 12.0).to_radians();
            w.r_pitch = random(6.0, 12.0) - 35.0 * w.taper_angle.tan();
            w.flank_angle = random(5.0, 35.0).to_radians();
            let teeth = random(10.0, 60.0).round();
            let m = Mesh::new(&w, teeth, 35.0);
            let turn = Turn {
                m,
                x: [30.0, 40.0],
                u: [-2.5, 2.5],
                t: [0.0, 1.0],
            };
            const N: usize = 120;
            let grid = |i: usize, r: [f64; 2]| r[0] + (r[1] - r[0]) * i as f64 / N as f64;
            for s in 0..2 {
                // the least gap between the contacts, and the largest l ∂t/∂x, over the samples
                let mut gap = f64::INFINITY;
                let mut slope = [f64::NEG_INFINITY; 2];
                for (i, j) in (0..=N).flat_map(|i| (0..=N).map(move |j| (i, j))) {
                    let (x, u) = (grid(i, turn.x), grid(j, turn.u));
                    let r = turn.m.r0 + turn.m.kappa * x + u;
                    let q = turn.m.flank(S[s], 1.0, x, r).0 - turn.m.flank(S[s], -1.0, x, r).0;
                    // cos of half the angle between them
                    gap = gap.min(if q.is_nan() {
                        0.0
                    } else {
                        1.0 - (0.5 * q).cos().abs()
                    });
                    for b in 0..2 {
                        let v = turn
                            .on_contact(
                                Contact {
                                    face: Face::Flank(s),
                                    b,
                                    m: 0,
                                },
                                x,
                                u,
                            )
                            .1[3]
                            * turn.m.l;
                        slope[b] = slope[b].max(if v.is_nan() { f64::INFINITY } else { v });
                    }
                }
                let apart = turn.m.flank_apart(S[s], turn.x, turn.u);
                assert!(
                    if apart { gap > 0.99e-4 } else { gap < 2e-3 },
                    "{gap} {w:?} {teeth}"
                );
                seen[0][apart as usize] += 1;
                for b in 0..2 {
                    let passes = apart && turn.m.flank_passes(S[s], S[b], turn.x, turn.u);
                    if apart {
                        assert!(
                            if passes {
                                slope[b] < -0.99e-3
                            } else {
                                slope[b] > -0.05
                            },
                            "{slope:?} {w:?} {teeth}"
                        );
                        seen[1][passes as usize] += 1;
                    }
                }
            }
            // either flank's velocity on a cone's contact, by its zeros and by the samples' signs
            for (c, b) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                if !turn.m.cone_apart(turn.x, turn.u[c]) {
                    continue;
                }
                let k = Contact {
                    face: Face::Cone(c),
                    b,
                    m: 0,
                };
                let r = |x: f64| turn.m.r0 + turn.m.kappa * x + turn.u[c];
                let at = |x: f64, s: usize| {
                    turn.m.g_flank(S[s], x, r(x), turn.angle(k, x, turn.u[c]).0) * S[s] * teeth
                };
                let range = |x: Jet| {
                    turn.m.flank_on_cone_range(
                        S[b],
                        x,
                        Jet::from(turn.m.r0 + turn.u[c]) + Jet::from(turn.m.kappa) * x,
                    )
                };
                let zeros = zeros(&range, 30.0, 40.0).unwrap();
                let mut changes = 0;
                for i in 0..=N {
                    let x = grid(i, turn.x);
                    let v = range(x.into()).v;
                    for s in 0..2 {
                        assert!(
                            v.lo - 1e-9 < at(x, s) && at(x, s) < v.hi + 1e-9,
                            "{v:?} {}",
                            at(x, s)
                        );
                    }
                    changes += (i > 0 && at(x, 0) * at(grid(i - 1, turn.x), 0) < 0.0) as usize;
                }
                assert_eq!(zeros.len(), changes);
                seen[2][zeros.is_empty() as usize] += 1;
            }
        }
        // (a contact standing still comes only next to a fold: one in some two thousand of these)
        assert!(
            [seen[0][0], seen[0][1], seen[1][1], seen[2][0], seen[2][1]]
                .iter()
                .all(|&n| n >= 10),
            "{seen:?}"
        );
    }

    /// A place left out of the graph is noticed.
    #[test]
    fn a_missing_node_is_noticed() {
        let turn = Turn::new(&public()).unwrap();
        let at = turn.graph().unwrap().at;
        turn.complete(&at).unwrap();
        for n in at.keys().filter(|n| !matches!(n, Node::CornerPose(..))) {
            let mut less = at.clone();
            less.remove(n);
            assert!(
                turn.complete(&less).unwrap_err().contains("expected"),
                "{n:?}"
            );
        }
    }

    /// The volumes are those of `∫ ρ |angles covered| dρ dz` over what the thread's points reach, an
    /// integral that knows no envelopes, split where its structure changes: 4167.161042 for the
    /// public thread and 2599.2340257 for the straight one (5e-9 and 1e-10 apart). The public area is
    /// the one another kernel publishes, to the digits it gives.
    #[test]
    fn the_volumes_match_an_integral_without_envelopes() {
        let (v, a) = volume_and_area(&sweep_thread(&public()).unwrap());
        assert!((v / 4167.161042 - 1.0).abs() < 1e-8, "{v}");
        assert!((a - 3530.255919).abs() < 2e-6, "{a}");
        let mut straight = public();
        straight.worm.taper_angle = 0.0;
        let (v, _) = volume_and_area(&sweep_thread(&straight).unwrap());
        assert!((v / 2599.2340257 - 1.0).abs() < 1e-9, "{v}");
    }

    /// Two crossings of these end on a glue where the sheets touch so closely that the solutions
    /// accurate enough to continue from lie farther than a twentieth of the patch away. (The volumes
    /// by the same integral.)
    #[test]
    fn crossings_that_end_in_a_long_touch_are_placed() {
        let mut short = public();
        short.worm.x1 = 36.0;
        let mut steep = public();
        steep.worm.taper_angle = 8f64.to_radians();
        steep.worm.r_pitch = 4.0;
        for (sweep, volume) in [(short, 2721.948994), (steep, 4128.837417)] {
            let (v, _) = volume_and_area(&sweep_thread(&sweep).unwrap());
            assert!((v / volume - 1.0).abs() < 1e-8, "{v} for {volume}");
        }
    }

    #[test]
    fn what_the_construction_cannot_hold_is_refused() {
        let says = |change: &dyn Fn(&mut ThreadSweep)| {
            let mut sweep = public();
            change(&mut sweep);
            sweep_thread_report(&sweep)
                .map(|_| ())
                .unwrap_err()
                .to_string()
        };
        assert!(says(&|s| s.t1 = s.t0).contains("a turn"));
        assert!(says(&|s| s.worm.above = 9.0).contains("no gap between its turns"));
        assert!(says(&|s| s.worm.below = 9.0).contains("reaches the worm's axis"));
        assert!(says(&|s| s.worm.axis_y = 10.0).contains("nearer than its tip"));
        assert!(says(&|s| s.teeth = 40).contains("two contacts with the gear meet"));
    }
}
