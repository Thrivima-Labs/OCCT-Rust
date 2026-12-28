//! Tangent-paired ("developable") loft between two planar convex sections.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! Not a port: OCCT 8.0.2 has no such operation. `BRepOffsetAPI_ThruSections` (ported in
//! [`crate::api::ThruSections`]) makes both wires carry the same number of edges
//! (`BRepFill_CompatibleWires`) and rules edge `i` of one wire to edge `i` of the other, so a corner
//! of one section never faces a whole side of the other. That is not how a sheet-metal transition
//! (square to round, square to octagon) is made: there every point of one section is joined to the
//! point(s) of the other that share a supporting plane with it, and the result is the convex hull of
//! the two sections.
//!
//! # Method
//!
//! Both sections are planar convex closed curves made of lines and circular arcs, or one of them is a
//! single point. The supporting planes that touch both sections form a one-parameter family. It is
//! parametrised by `θ`, the angle (in the first section's plane) of the outward normal of the first
//! section at its contact point; when the planes are parallel this is also the outward normal angle of
//! the second section. Every feature of a section owns an interval of `θ`: a line one value, a corner
//! the interval between its two edges, an arc a continuous range. The breakpoints of both sections are
//! merged; each interval between breakpoints then pairs one feature of each section and gives one face:
//!
//! | first \ second | line              | corner            | arc                          |
//! |----------------|-------------------|-------------------|------------------------------|
//! | line           | planar trapezoid  | planar triangle   | planar triangle (one point)  |
//! | corner         | planar triangle   | no face (a line)  | cone piece (apex = corner)   |
//! | arc            | planar triangle   | cone piece        | ruled arc-to-arc             |
//!
//! All geometry is exact: planes; cone pieces as rational ruled B-spline surfaces of degree (2, 1)
//! between a point and a rational quadratic arc (a Geom cone when the apex lies on the arc's axis);
//! arc-to-arc as a Geom cone or cylinder when the circles are coaxial, else as the rational ruled
//! B-spline surface between the two arcs (both carry the same knots and weights, so the surface is
//! exactly the union of the segments joining equal-normal points). Arc edges are Geom circles on
//! analytic faces and exact rational B-spline arcs on B-spline faces; rulings are Geom lines. Every
//! edge carries exact pcurves on both of its faces, and neighbouring faces share their edges, so no
//! sewing is needed. A B-spline piece wider than 90 degrees is split into one face per rational span
//! (separated by tangent rulings): one face would be just as exact, but GProp (OCCT's and the port's)
//! integrates a B-spline face, and a planar face bounded by a multi-span B-spline, with one Gauss rule
//! across the double knots and would misreport mass properties by up to 1e-3. A cone piece carries a
//! degenerate edge at its apex, as OCCT's lofts to a vertex do.
//!
//! The sections are normalised first: collinear consecutive lines and co-circular consecutive arcs are
//! merged, the walk is made counter-clockwise, and the caps are rebuilt from the new edges (an arc is
//! split where the other section's breakpoints fall on it; a full circle's start vertex is dropped).
//!
//! Non-parallel planes are supported when each section lies strictly on one side of the other's plane
//! (otherwise a cap is not a face of the hull): the second section's breakpoints are then found from
//! the planes through its tangent lines that touch the first section, and points of an arc paired with
//! a corner from the tangent planes through the corner (closed form for circles). The surface joining
//! two arcs in non-parallel planes is a general developable surface, neither a cone nor rational:
//! that case returns `NotImplemented`.

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_brepadaptor::brep::BRepAdaptorCurve;
use occt_brepadaptor::wire_explorer::WireExplorer;
use occt_brepbuilder2::brep_lib::regularity::encode_regularity;
use occt_geom::geom2d::{BSplineCurve2d, Circle2d, Curve2d, HCurve2d, Line2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Circle, ConicalSurface, Curve, CurveType, CylindricalSurface,
    HCurve, HSurface, Line, Plane, Surface,
};
use occt_gp::precision::confusion;
use occt_gp::{Ax1, Ax2, Ax2d, Ax3, Dir, Dir2d, Pnt, Pnt2d};
use occt_topo::brep::tool;
use occt_topo::top_abs::Orientation;
use occt_topo::top_exp;
use occt_topo::topods::{Builder, Edge, Face, Shape, Vertex, Wire};

use crate::{Error, Result};

/// The kind of section feature on one side of a lateral face.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SectionFeature {
    /// A straight edge.
    Edge,
    /// A corner (or the point section).
    Vertex,
    /// A circular arc (or part of one).
    Arc,
}

/// A lateral face of the loft with the features it joins, in the order the sections were added.
#[derive(Clone, Debug)]
pub struct LateralFace {
    pub face: Face,
    pub first: SectionFeature,
    pub second: SectionFeature,
}

#[derive(Clone)]
enum SectionInput {
    Wire(Wire),
    Point(Pnt),
}

/// Tangent-paired loft between two planar convex sections (see the module documentation).
///
/// ```ignore
/// let mut loft = DevelopableLoft::new(true);
/// loft.add_wire(&square);
/// loft.add_wire(&circle);
/// loft.build()?;
/// let solid = loft.shape();
/// ```
pub struct DevelopableLoft {
    is_solid: bool,
    sections: Vec<SectionInput>,
    shape: Shape,
    first: Shape,
    last: Shape,
    lateral: Vec<LateralFace>,
    done: bool,
}

impl DevelopableLoft {
    /// A loft that builds a closed solid with planar caps when `is_solid`, else the open shell of
    /// lateral faces (as `ThruSections`).
    pub fn new(is_solid: bool) -> Self {
        Self {
            is_solid,
            sections: Vec::new(),
            shape: Shape::default(),
            first: Shape::default(),
            last: Shape::default(),
            lateral: Vec::new(),
            done: false,
        }
    }

    /// Adds a closed planar convex wire of lines and circular arcs.
    pub fn add_wire(&mut self, w: &Wire) {
        self.sections.push(SectionInput::Wire(w.clone()));
        self.done = false;
    }

    /// Adds a point section (the loft degenerates to a pyramid or a cone).
    pub fn add_vertex(&mut self, v: &Vertex) {
        self.sections.push(SectionInput::Point(tool::pnt(v)));
        self.done = false;
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    /// The solid (or the lateral shell).
    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    /// The cap on the first section (null for a point section or a shell).
    pub fn first_shape(&self) -> &Shape {
        &self.first
    }

    /// The cap on the last section (null for a point section or a shell).
    pub fn last_shape(&self) -> &Shape {
        &self.last
    }

    /// The lateral faces in walk order.
    pub fn lateral_faces(&self) -> &[LateralFace] {
        &self.lateral
    }

    /// Builds the loft. Refusals (unsupported input) are `Err(NotImplemented)` or
    /// `Err(Construction)` with the reason.
    pub fn build(&mut self) -> Result<()> {
        self.done = false;
        self.shape = Shape::default();
        self.first = Shape::default();
        self.last = Shape::default();
        self.lateral.clear();
        if self.sections.len() != 2 {
            // Two bands would split the middle section's arcs at different points; a common
            // refinement of all sections is not implemented.
            return Err(Error::NotImplemented(
                "DevelopableLoft: exactly two sections are supported",
            ));
        }
        let (s1, s2) = (self.sections[0].clone(), self.sections[1].clone());
        let (a_in, b_in, swapped) = match (&s1, &s2) {
            (SectionInput::Point(_), SectionInput::Point(_)) => {
                return Err(Error::Construction("DevelopableLoft: two point sections"))
            }
            (SectionInput::Point(_), _) => (s2, s1, true),
            _ => (s1, s2, false),
        };
        let SectionInput::Wire(wa) = a_in else {
            unreachable!()
        };
        let out = build_loft(&wa, &b_in, self.is_solid)?;
        let swap_kind = |l: LateralFace| {
            if swapped {
                LateralFace {
                    face: l.face,
                    first: l.second,
                    second: l.first,
                }
            } else {
                l
            }
        };
        self.lateral = out.lateral.into_iter().map(swap_kind).collect();
        let (cap_a, cap_b) = (out.cap_a, out.cap_b);
        if swapped {
            self.first = cap_b;
            self.last = cap_a;
        } else {
            self.first = cap_a;
            self.last = cap_b;
        }
        self.shape = out.shape;
        self.done = true;
        Ok(())
    }
}

// ---------------------------------------------------------------- small vector algebra

type V3 = [f64; 3];

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn mul(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: V3) -> V3 {
    let n = norm(a);
    if n > 0.0 {
        mul(a, 1.0 / n)
    } else {
        a
    }
}
fn v3(p: &Pnt) -> V3 {
    [p.x(), p.y(), p.z()]
}
fn pnt(v: V3) -> Pnt {
    Pnt::new(v[0], v[1], v[2])
}
fn gdir(v: V3) -> Result<Dir> {
    Ok(Dir::new(v[0], v[1], v[2])?)
}

/// A right-handed frame of a section plane; `θ` angles are measured from `x` towards `y`.
#[derive(Clone, Copy, Debug)]
struct Frame {
    o: V3,
    x: V3,
    y: V3,
    n: V3,
}

impl Frame {
    /// A frame with a deterministic `x` (the global axis least aligned with `n`, projected).
    fn new(o: V3, n: V3) -> Frame {
        let n = unit(n);
        let a = [n[0].abs(), n[1].abs(), n[2].abs()];
        let e = if a[0] <= a[1] && a[0] <= a[2] {
            [1.0, 0.0, 0.0]
        } else if a[1] <= a[2] {
            [0.0, 1.0, 0.0]
        } else {
            [0.0, 0.0, 1.0]
        };
        let x = unit(sub(e, mul(n, dot(e, n))));
        Frame {
            o,
            x,
            y: cross(n, x),
            n,
        }
    }
    fn with_x(o: V3, n: V3, x: V3) -> Frame {
        let n = unit(n);
        let x = unit(sub(x, mul(n, dot(x, n))));
        Frame {
            o,
            x,
            y: cross(n, x),
            n,
        }
    }
    fn radial(&self, phi: f64) -> V3 {
        add(mul(self.x, occt_libm::cos(phi)), mul(self.y, occt_libm::sin(phi)))
    }
    /// The counter-clockwise tangent at angle `phi`.
    fn tangent(&self, phi: f64) -> V3 {
        add(mul(self.x, -occt_libm::sin(phi)), mul(self.y, occt_libm::cos(phi)))
    }
    fn angle(&self, v: V3) -> f64 {
        dot(v, self.y).atan2(dot(v, self.x))
    }
    fn uv(&self, p: V3) -> (f64, f64) {
        let d = sub(p, self.o);
        (dot(d, self.x), dot(d, self.y))
    }
    fn ax3(&self) -> Result<Ax3> {
        Ok(Ax3::new(pnt(self.o), gdir(self.n)?, gdir(self.x)?)?)
    }
}

// ---------------------------------------------------------------- section extraction

/// One edge of an input wire in walk order, before the section is oriented.
#[derive(Clone, Copy, Debug)]
struct RawPiece {
    start: V3,
    end: V3,
    /// Centre, radius, unit axis and the swept angle about that axis in walk direction.
    arc: Option<(V3, f64, V3, f64)>,
}

fn raw_pieces(w: &Wire, tol: f64) -> Result<Vec<RawPiece>> {
    let mut out = Vec::new();
    let mut ex = WireExplorer::new(w)?;
    while ex.more() {
        let e = ex.current().clone();
        ex.next()?;
        if tool::degenerated(&e) {
            continue;
        }
        let ad = BRepAdaptorCurve::new(&e)?;
        let (f, l) = (ad.first_parameter(), ad.last_parameter());
        let rev = e.orientation() == Orientation::Reversed;
        let (vf, vl) = top_exp::vertices(&e, true);
        let (start, end) = if vf.as_shape().is_null() || vl.as_shape().is_null() {
            let (pf, pl) = (v3(&ad.d0(f)?), v3(&ad.d0(l)?));
            if rev {
                (pl, pf)
            } else {
                (pf, pl)
            }
        } else {
            (v3(&tool::pnt(&vf)), v3(&tool::pnt(&vl)))
        };
        match ad.get_type() {
            CurveType::Line => {
                if norm(sub(end, start)) > tol {
                    out.push(RawPiece {
                        start,
                        end,
                        arc: None,
                    });
                }
            }
            CurveType::Circle => {
                let c = ad.circle()?;
                let d = c.axis().direction();
                let axis = [d.x(), d.y(), d.z()];
                let sweep = if rev { f - l } else { l - f };
                out.push(RawPiece {
                    start,
                    end,
                    arc: Some((v3(c.location()), c.radius(), axis, sweep)),
                });
            }
            _ => {
                return Err(Error::NotImplemented(
                    "DevelopableLoft: only lines and circular arcs are supported in a section \
                     (the equal-normal pairing of other curves is not rational)",
                ))
            }
        }
    }
    if out.is_empty() {
        return Err(Error::Construction("DevelopableLoft: empty section"));
    }
    for i in 0..out.len() {
        let j = (i + 1) % out.len();
        if norm(sub(out[i].end, out[j].start)) > tol.max(1e-6) {
            return Err(Error::Construction(
                "DevelopableLoft: the section wire is not closed",
            ));
        }
    }
    Ok(out)
}

/// The plane of a section: an origin and a unit normal (orientation not yet chosen).
fn section_plane(raw: &[RawPiece], tol: f64) -> Result<(V3, V3)> {
    let pts: Vec<V3> = raw.iter().map(|r| r.start).collect();
    let mut o = [0.0; 3];
    for p in &pts {
        o = add(o, *p);
    }
    o = mul(o, 1.0 / pts.len() as f64);
    let n = if let Some((c, _, axis, _)) = raw.iter().find_map(|r| r.arc) {
        if pts.len() == 1 {
            o = c;
        }
        axis
    } else {
        let mut nw = [0.0; 3];
        for i in 0..pts.len() {
            nw = add(nw, cross(pts[i], pts[(i + 1) % pts.len()]));
        }
        if norm(nw) <= tol * tol {
            return Err(Error::Construction(
                "DevelopableLoft: degenerate (collinear) section",
            ));
        }
        unit(nw)
    };
    for r in raw {
        if dot(sub(r.start, o), n).abs() > tol {
            return Err(Error::NotImplemented(
                "DevelopableLoft: the section is not planar",
            ));
        }
        if let Some((c, _, axis, _)) = r.arc {
            if dot(sub(c, o), n).abs() > tol || norm(cross(axis, n)) > 1e-9 {
                return Err(Error::NotImplemented(
                    "DevelopableLoft: the section is not planar (an arc leaves its plane)",
                ));
            }
        }
    }
    Ok((o, n))
}

/// The range of the signed distance `(x - o)·n` over a raw piece.
fn piece_distance_range(r: &RawPiece, o: V3, n: V3) -> (f64, f64) {
    let ds = dot(sub(r.start, o), n);
    let de = dot(sub(r.end, o), n);
    let (mut lo, mut hi) = (ds.min(de), ds.max(de));
    if let Some((c, rad, axis, sweep)) = r.arc {
        let fr = Frame::with_x(c, axis, sub(r.start, c));
        let g0 = dot(sub(c, o), n);
        let (gx, gy) = (dot(fr.x, n), dot(fr.y, n));
        let amp = gx.hypot(gy);
        let base = gy.atan2(gx);
        let (a, b) = if sweep >= 0.0 {
            (0.0, sweep)
        } else {
            (sweep, 0.0)
        };
        for (t, v) in [(base, g0 + rad * amp), (base + PI, g0 - rad * amp)] {
            if (t - a).rem_euclid(TAU) <= b - a {
                lo = lo.min(v);
                hi = hi.max(v);
            }
        }
    }
    (lo, hi)
}

fn distance_range(raw: &[RawPiece], o: V3, n: V3) -> (f64, f64) {
    raw.iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), r| {
            let (a, b) = piece_distance_range(r, o, n);
            (lo.min(a), hi.max(b))
        })
}

#[derive(Clone, Copy, Debug)]
struct ArcGeom {
    c: V3,
    r: f64,
    /// Start angle in the section frame and the (positive, counter-clockwise) sweep.
    a0: f64,
    sweep: f64,
}

/// A feature from junction `i` (`start`) to junction `i + 1` (`end`).
#[derive(Clone, Copy, Debug)]
struct Feat {
    start: V3,
    end: V3,
    arc: Option<ArcGeom>,
}

impl Feat {
    fn tangent_start(&self, fr: &Frame) -> V3 {
        match self.arc {
            Some(a) => fr.tangent(a.a0),
            None => unit(sub(self.end, self.start)),
        }
    }
    fn tangent_end(&self, fr: &Frame) -> V3 {
        match self.arc {
            Some(a) => fr.tangent(a.a0 + a.sweep),
            None => unit(sub(self.end, self.start)),
        }
    }
    /// Outward normal angle at the start and the end (convex, counter-clockwise walk).
    fn theta_start(&self, fr: &Frame) -> f64 {
        match self.arc {
            Some(a) => a.a0,
            None => fr.angle(cross(self.tangent_start(fr), fr.n)),
        }
    }
}

fn signed_turn(t1: V3, t2: V3, n: V3) -> f64 {
    dot(n, cross(t1, t2)).atan2(dot(t1, t2))
}

/// Orients the walk counter-clockwise about `fr.n`, checks convexity and merges collinear lines and
/// co-circular arcs (so that a section's features are maximal).
fn make_feats(raw: &[RawPiece], fr: &Frame, tol: f64, tol_ang: f64) -> Result<Vec<Feat>> {
    let mut feats: Vec<Feat> = raw
        .iter()
        .map(|r| match r.arc {
            None => Feat {
                start: r.start,
                end: r.end,
                arc: None,
            },
            Some((c, rad, axis, sweep)) => {
                let s = if dot(axis, fr.n) >= 0.0 {
                    sweep
                } else {
                    -sweep
                };
                Feat {
                    start: r.start,
                    end: r.end,
                    arc: Some(ArcGeom {
                        c,
                        r: rad,
                        a0: fr.angle(sub(r.start, c)),
                        sweep: s,
                    }),
                }
            }
        })
        .collect();
    let turning = |fs: &[Feat]| -> f64 {
        let mut t = 0.0;
        for i in 0..fs.len() {
            if let Some(a) = fs[i].arc {
                t += a.sweep;
            }
            let j = (i + 1) % fs.len();
            let (t1, t2) = (
                end_tangent_signed(&fs[i], fr),
                start_tangent_signed(&fs[j], fr),
            );
            t += signed_turn(t1, t2, fr.n);
        }
        t
    };
    let total = turning(&feats);
    if (total + TAU).abs() < 1e-6 {
        feats.reverse();
        for f in &mut feats {
            std::mem::swap(&mut f.start, &mut f.end);
            if let Some(a) = &mut f.arc {
                a.a0 += a.sweep;
                a.sweep = -a.sweep;
            }
        }
    } else if (total - TAU).abs() >= 1e-6 {
        return Err(Error::NotImplemented(
            "DevelopableLoft: the section is not a convex closed curve (its tangent turns more \
             than once)",
        ));
    }
    for f in &mut feats {
        if let Some(a) = f.arc {
            if a.sweep <= 0.0 {
                return Err(Error::NotImplemented(
                    "DevelopableLoft: the section is not convex (an arc bends outwards)",
                ));
            }
            if a.sweep <= tol_ang {
                f.arc = None;
            }
        }
    }
    for i in 0..feats.len() {
        let j = (i + 1) % feats.len();
        let turn = signed_turn(feats[i].tangent_end(fr), feats[j].tangent_start(fr), fr.n);
        if turn < -tol_ang {
            return Err(Error::NotImplemented(
                "DevelopableLoft: the section is not convex (a reflex corner)",
            ));
        }
        if turn > PI - tol_ang {
            return Err(Error::NotImplemented(
                "DevelopableLoft: the section has a cusp",
            ));
        }
    }
    // Merge G1 continuations of the same line or circle.
    let mut changed = true;
    while changed && feats.len() > 1 {
        changed = false;
        for i in 0..feats.len() {
            let j = (i + 1) % feats.len();
            let turn = signed_turn(feats[i].tangent_end(fr), feats[j].tangent_start(fr), fr.n);
            if turn.abs() > tol_ang {
                continue;
            }
            let merged = match (feats[i].arc, feats[j].arc) {
                (None, None) => Some(Feat {
                    start: feats[i].start,
                    end: feats[j].end,
                    arc: None,
                }),
                (Some(a), Some(b)) if norm(sub(a.c, b.c)) <= tol && (a.r - b.r).abs() <= tol => {
                    Some(Feat {
                        start: feats[i].start,
                        end: feats[j].end,
                        arc: Some(ArcGeom {
                            sweep: a.sweep + b.sweep,
                            ..a
                        }),
                    })
                }
                _ => None,
            };
            if let Some(m) = merged {
                feats[i] = m;
                feats.remove(j);
                changed = true;
                break;
            }
        }
    }
    if feats.len() == 1 && feats[0].arc.is_none() {
        return Err(Error::Construction("DevelopableLoft: degenerate section"));
    }
    Ok(feats)
}

fn start_tangent_signed(f: &Feat, fr: &Frame) -> V3 {
    match f.arc {
        Some(a) if a.sweep < 0.0 => mul(fr.tangent(a.a0), -1.0),
        _ => f.tangent_start(fr),
    }
}
fn end_tangent_signed(f: &Feat, fr: &Frame) -> V3 {
    match f.arc {
        Some(a) if a.sweep < 0.0 => mul(fr.tangent(a.a0 + a.sweep), -1.0),
        _ => f.tangent_end(fr),
    }
}

// ---------------------------------------------------------------- θ items

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ItemKind {
    Line(usize),
    Corner(usize),
    Arc(usize),
    Apex,
}

/// A feature with its interval of the shared parameter `θ` (unwrapped, increasing).
#[derive(Clone, Copy, Debug)]
struct Item {
    kind: ItemKind,
    lo: f64,
    hi: f64,
}

struct Section {
    fr: Frame,
    feats: Vec<Feat>,
    items: Vec<Item>,
    apex: Option<V3>,
    /// `θ` is this section's own outward normal angle (the first section, or parallel planes).
    own: bool,
    interior: V3,
}

impl Section {
    fn junction(&self, j: usize) -> V3 {
        self.feats[j % self.feats.len()].start
    }
    fn arc(&self, i: usize) -> ArcGeom {
        self.feats[i].arc.expect("arc feature")
    }
    fn is_full_circle(&self) -> bool {
        self.feats.len() == 1 && self.feats[0].arc.is_some()
    }
}

/// Items of a section whose `θ` is its own outward normal angle.
fn own_items(feats: &[Feat], fr: &Frame, tol_ang: f64) -> Vec<Item> {
    let n = feats.len();
    let mut items = Vec::new();
    let mut cur = feats[0].theta_start(fr);
    for i in 0..n {
        match feats[i].arc {
            Some(a) => {
                items.push(Item {
                    kind: ItemKind::Arc(i),
                    lo: cur,
                    hi: cur + a.sweep,
                });
                cur += a.sweep;
            }
            None => items.push(Item {
                kind: ItemKind::Line(i),
                lo: cur,
                hi: cur,
            }),
        }
        let j = (i + 1) % n;
        let turn = signed_turn(feats[i].tangent_end(fr), feats[j].tangent_start(fr), fr.n);
        if turn > tol_ang {
            items.push(Item {
                kind: ItemKind::Corner(j),
                lo: cur,
                hi: cur + turn,
            });
            cur += turn;
        }
    }
    items
}

fn interior_point(feats: &[Feat], fr: &Frame) -> V3 {
    let mut s = [0.0; 3];
    let mut k = 0.0;
    for f in feats {
        s = add(s, f.start);
        let mid = match f.arc {
            Some(a) => add(a.c, mul(fr.radial(a.a0 + 0.5 * a.sweep), a.r)),
            None => mul(add(f.start, f.end), 0.5),
        };
        s = add(s, mid);
        k += 2.0;
    }
    mul(s, 1.0 / k)
}

/// The point of an arc (angle range `[a0, a0 + sweep]` in frame `fr`) that maximises
/// `((x - p)·m) / ((x - p)·nt)`: the contact of the plane through the line `(p, nt × m)` that
/// supports the arc with `nt` on its positive side. Closed form: the stationary points solve
/// `P cos t + Q sin t + R = 0`. Returns `(angle, value)`, endpoints included.
fn arc_ratio_max(a: &ArcGeom, fr: &Frame, p: V3, m: V3, nt: V3) -> (f64, f64) {
    let cp = sub(a.c, p);
    let (a0c, au, av) = (dot(cp, m), dot(fr.x, m), dot(fr.y, m));
    let (b0, bu, bv) = (dot(cp, nt), dot(fr.x, nt), dot(fr.y, nt));
    let f = |t: f64| {
        let (s, c) = occt_libm::sin_cos(t);
        (a0c + a.r * (au * c + av * s)) / (b0 + a.r * (bu * c + bv * s))
    };
    let mut best = (a.a0, f(a.a0));
    let e = a.a0 + a.sweep;
    if f(e) > best.1 {
        best = (e, f(e));
    }
    let pp = b0 * av - a0c * bv;
    let qq = a0c * bu - b0 * au;
    let rr = a.r * (av * bu - au * bv);
    let rho = pp.hypot(qq);
    if rho > 0.0 {
        let base = qq.atan2(pp);
        let d = (-rr / rho).clamp(-1.0, 1.0).acos();
        for t in [base + d, base - d] {
            let t = a.a0 + (t - a.a0).rem_euclid(TAU);
            if t <= e {
                let v = f(t);
                if v > best.1 {
                    best = (t, v);
                }
            }
        }
    }
    best
}

/// The contact on section `s` of the plane through the line `(p, nt × m)` supporting `s`, with `nt`
/// pointing from the line's plane towards `s`.
fn support_contact(s: &Section, p: V3, m: V3, nt: V3) -> V3 {
    let ratio = |x: V3| dot(sub(x, p), m) / dot(sub(x, p), nt);
    let mut best = (s.feats[0].start, ratio(s.feats[0].start));
    for f in &s.feats {
        let v = ratio(f.start);
        if v > best.1 {
            best = (f.start, v);
        }
        if let Some(a) = f.arc {
            let (t, v) = arc_ratio_max(&a, &s.fr, p, m, nt);
            if v > best.1 {
                best = (add(a.c, mul(s.fr.radial(t), a.r)), v);
            }
        }
    }
    best.0
}

/// Items of the second section in non-parallel planes: `θ` of the plane through each tangent line of
/// `b` that supports `a`, measured in `a`'s frame.
fn supported_items(a: &Section, b_feats: &[Feat], fr: &Frame, tol_ang: f64) -> Result<Vec<Item>> {
    let nt = mul(fr.n, -1.0);
    let theta_of_line = |q: V3, d: V3| -> f64 {
        let m = cross(d, fr.n);
        let x = support_contact(a, q, m, nt);
        let mut nrm = cross(d, sub(x, q));
        if dot(nrm, m) < 0.0 {
            nrm = mul(nrm, -1.0);
        }
        a.fr.angle(nrm)
    };
    let n = b_feats.len();
    let ends: Vec<(f64, f64)> = b_feats
        .iter()
        .map(|f| match f.arc {
            Some(g) => (
                theta_of_line(f.start, fr.tangent(g.a0)),
                theta_of_line(f.end, fr.tangent(g.a0 + g.sweep)),
            ),
            None => {
                let t = theta_of_line(f.start, unit(sub(f.end, f.start)));
                (t, t)
            }
        })
        .collect();
    let mut items = Vec::new();
    let mut cur = ends[0].0;
    for i in 0..n {
        match b_feats[i].arc {
            Some(_) => {
                let w = if n == 1 {
                    TAU
                } else {
                    (ends[i].1 - ends[i].0).rem_euclid(TAU)
                };
                items.push(Item {
                    kind: ItemKind::Arc(i),
                    lo: cur,
                    hi: cur + w,
                });
                cur += w;
            }
            None => items.push(Item {
                kind: ItemKind::Line(i),
                lo: cur,
                hi: cur,
            }),
        }
        let j = (i + 1) % n;
        let turn = signed_turn(
            b_feats[i].tangent_end(fr),
            b_feats[j].tangent_start(fr),
            fr.n,
        );
        if turn > tol_ang && n > 1 {
            let w = (ends[j].0 - ends[i].1).rem_euclid(TAU);
            if w > tol_ang {
                items.push(Item {
                    kind: ItemKind::Corner(j),
                    lo: cur,
                    hi: cur + w,
                });
                cur += w;
            }
        }
    }
    if (cur - ends[0].0 - TAU).abs() > 1e-7 {
        return Err(Error::Failure(
            "DevelopableLoft: the supporting planes of the two sections do not turn once",
        ));
    }
    Ok(items)
}

// ---------------------------------------------------------------- topology building

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum PtKey {
    Junction(usize),
    /// An interior point of an arc item at a breakpoint.
    ArcPt(usize, usize),
    /// An inner span end of the B-spline arc over interval `k`.
    Span(usize, usize),
    Apex,
}

/// A point of a section at a breakpoint: identity, position and (on arcs) its own angle.
#[derive(Clone, Copy, Debug)]
struct SPt {
    key: PtKey,
    p: V3,
    phi: f64,
}

/// The geometry of an edge this module built (used for its pcurves on planes).
#[derive(Clone, Debug)]
enum Geo {
    Line {
        p0: V3,
        d: V3,
    },
    Circle {
        fr: Frame,
        r: f64,
    },
    Bs {
        poles: Vec<V3>,
        weights: Vec<f64>,
        knots: Vec<f64>,
        mults: Vec<i32>,
    },
}

#[derive(Clone)]
struct ERec {
    edge: Edge,
    geo: Geo,
}

struct Ruling {
    rec: ERec,
    len: f64,
}

/// A rational quadratic B-spline arc on `fr` (centre `fr.o`) from `phi0` sweeping `sweep`, with
/// knots starting at `knot0`; the end poles are the given points (they lie on the circle).
struct ArcBs {
    poles: Vec<V3>,
    weights: Vec<f64>,
    knots: Vec<f64>,
    mults: Vec<i32>,
}

fn arc_bspline(fr: &Frame, r: f64, phi0: f64, sweep: f64, knot0: f64, ps: V3, pe: V3) -> ArcBs {
    let n = ((sweep / FRAC_PI_2) - 1e-9).ceil().max(1.0) as usize;
    let d = sweep / n as f64;
    let w = occt_libm::cos(0.5 * d);
    let mut poles = Vec::with_capacity(2 * n + 1);
    let mut weights = Vec::with_capacity(2 * n + 1);
    for j in 0..n {
        let pj = if j == 0 {
            ps
        } else {
            add(fr.o, mul(fr.radial(phi0 + j as f64 * d), r))
        };
        poles.push(pj);
        weights.push(1.0);
        poles.push(add(
            fr.o,
            mul(fr.radial(phi0 + (j as f64 + 0.5) * d), r / w),
        ));
        weights.push(w);
    }
    poles.push(pe);
    weights.push(1.0);
    let knots = (0..=n).map(|j| knot0 + j as f64 * d).collect();
    let mut mults = vec![2; n + 1];
    mults[0] = 3;
    mults[n] = 3;
    ArcBs {
        poles,
        weights,
        knots,
        mults,
    }
}

struct Builder3 {
    b: Builder,
    tol: f64,
    verts: HashMap<(u8, PtKey), Vertex>,
    rulings: HashMap<(PtKey, PtKey), Ruling>,
    c_in: V3,
}

fn line2d(p: (f64, f64), d: (f64, f64)) -> Result<HCurve2d> {
    Ok(Arc::new(Curve2d::Line(Line2d::from_pnt_dir(
        Pnt2d::new(p.0, p.1),
        Dir2d::new(d.0, d.1)?,
    ))))
}

fn seg2d(u: f64, len: f64) -> Result<HCurve2d> {
    Ok(Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
        vec![Pnt2d::new(u, 0.0), Pnt2d::new(u, 1.0)],
        vec![0.0, len],
        vec![2, 2],
        1,
        false,
    )?)))
}

/// The exact pcurve of an edge on a plane with frame `pf`.
fn plane_pcurve(g: &Geo, pf: &Frame) -> Result<HCurve2d> {
    match g {
        Geo::Line { p0, d } => line2d(pf.uv(*p0), (dot(*d, pf.x), dot(*d, pf.y))),
        Geo::Circle { fr, r } => {
            let (cx, cy) = pf.uv(fr.o);
            let ax = Ax2d::new(
                Pnt2d::new(cx, cy),
                Dir2d::new(dot(fr.x, pf.x), dot(fr.x, pf.y))?,
            );
            Ok(Arc::new(Curve2d::Circle(Circle2d::new(
                &ax,
                *r,
                dot(fr.n, pf.n) > 0.0,
            )?)))
        }
        Geo::Bs {
            poles,
            weights,
            knots,
            mults,
        } => {
            let p2: Vec<Pnt2d> = poles
                .iter()
                .map(|p| {
                    let (u, v) = pf.uv(*p);
                    Pnt2d::new(u, v)
                })
                .collect();
            Ok(Arc::new(Curve2d::BSpline(BSplineCurve2d::new_rational(
                p2,
                weights.clone(),
                knots.clone(),
                mults.clone(),
                2,
                false,
            )?)))
        }
    }
}

impl Builder3 {
    fn vertex(&mut self, side: u8, sp: &SPt) -> Vertex {
        let (b, tol) = (&self.b, self.tol);
        self.verts
            .entry((side, sp.key))
            .or_insert_with(|| b.make_vertex(&pnt(sp.p), tol))
            .clone()
    }

    fn edge(&self, c: HCurve, v1: &Vertex, v2: &Vertex, p1: f64, p2: f64) -> Result<Edge> {
        let e = self.b.make_edge(Some(c), self.tol);
        self.b
            .add(e.as_shape(), v1.oriented(Orientation::Forward).as_shape())?;
        self.b
            .add(e.as_shape(), v2.oriented(Orientation::Reversed).as_shape())?;
        self.b.range(&e, p1, p2, false)?;
        Ok(e)
    }

    fn line_edge(&mut self, side: u8, a: &SPt, bpt: &SPt) -> Result<(ERec, f64)> {
        let (va, vb) = (self.vertex(side, a), self.vertex(side, bpt));
        self.line_between(a.p, bpt.p, &va, &vb)
    }

    fn line_between(&self, p0: V3, p1: V3, va: &Vertex, vb: &Vertex) -> Result<(ERec, f64)> {
        let len = norm(sub(p1, p0));
        let d = unit(sub(p1, p0));
        let c: HCurve = Arc::new(Curve::Line(Line::new(Ax1::new(pnt(p0), gdir(d)?))));
        let edge = self.edge(c, va, vb, 0.0, len)?;
        Ok((
            ERec {
                edge,
                geo: Geo::Line { p0, d },
            },
            len,
        ))
    }

    /// The ruling from a point of the first section to a point of the second (shared by key).
    fn ruling(&mut self, a: &SPt, bpt: &SPt) -> Result<(ERec, f64)> {
        if let Some(r) = self.rulings.get(&(a.key, bpt.key)) {
            return Ok((r.rec.clone(), r.len));
        }
        let va = self.vertex(0, a);
        let vb = self.vertex(1, bpt);
        let (rec, len) = self.line_between(a.p, bpt.p, &va, &vb)?;
        self.rulings.insert(
            (a.key, bpt.key),
            Ruling {
                rec: rec.clone(),
                len,
            },
        );
        Ok((rec, len))
    }

    fn circle_edge(
        &mut self,
        side: u8,
        fr: Frame,
        r: f64,
        s: &SPt,
        e: &SPt,
        phi0: f64,
        phi1: f64,
    ) -> Result<ERec> {
        let (vs, ve) = (self.vertex(side, s), self.vertex(side, e));
        let ax = Ax2::new(pnt(fr.o), gdir(fr.n)?, gdir(fr.x)?)?;
        let c: HCurve = Arc::new(Curve::Circle(Circle::new(ax, r)?));
        let edge = self.edge(c, &vs, &ve, phi0, phi1)?;
        Ok(ERec {
            edge,
            geo: Geo::Circle { fr, r },
        })
    }

    /// The arc as one exact rational quadratic edge per span; the inner span ends are new vertices.
    fn bs_edges(&mut self, side: u8, a: &ArcBs, s: &SPt, e: &SPt, k: usize) -> Result<Vec<ERec>> {
        let n = a.knots.len() - 1;
        let mut out = Vec::with_capacity(n);
        for j in 0..n {
            let ends = |jj: usize| -> SPt {
                if jj == 0 {
                    *s
                } else if jj == n {
                    *e
                } else {
                    SPt {
                        key: PtKey::Span(k, jj),
                        p: a.poles[2 * jj],
                        phi: f64::NAN,
                    }
                }
            };
            let (vs, ve) = (self.vertex(side, &ends(j)), self.vertex(side, &ends(j + 1)));
            let poles = a.poles[2 * j..2 * j + 3].to_vec();
            let weights = a.weights[2 * j..2 * j + 3].to_vec();
            let knots = vec![a.knots[j], a.knots[j + 1]];
            let c: HCurve = Arc::new(Curve::BSpline(BSplineCurve::new_rational(
                poles.iter().map(|p| pnt(*p)).collect(),
                weights.clone(),
                knots.clone(),
                vec![3, 3],
                2,
                false,
                false,
            )?));
            let edge = self.edge(c, &vs, &ve, knots[0], knots[1])?;
            out.push(ERec {
                edge,
                geo: Geo::Bs {
                    poles,
                    weights,
                    knots,
                    mults: vec![3, 3],
                },
            });
        }
        Ok(out)
    }

    fn degenerate_edge(&mut self, side: u8, apex: &SPt) -> Result<Edge> {
        let v = self.vertex(side, apex);
        let e = self.b.make_edge_empty();
        self.b.degenerated(&e, true)?;
        self.b
            .add(e.as_shape(), v.oriented(Orientation::Forward).as_shape())?;
        self.b
            .add(e.as_shape(), v.oriented(Orientation::Reversed).as_shape())?;
        Ok(e)
    }

    /// A planar face bounded by `edges` (already in a closed walk) through `pts` (the same walk).
    fn planar_face(&self, edges: &[(ERec, bool)], pts: &[V3]) -> Result<Face> {
        let mut nw = [0.0; 3];
        let mut cen = [0.0; 3];
        for i in 0..pts.len() {
            nw = add(nw, cross(pts[i], pts[(i + 1) % pts.len()]));
            cen = add(cen, pts[i]);
        }
        cen = mul(cen, 1.0 / pts.len() as f64);
        let pf = Frame::with_x(pts[0], nw, sub(pts[1], pts[0]));
        let surf: HSurface = Arc::new(Surface::Plane(Plane::new(pf.ax3()?)));
        let face = self.b.make_face(Some(surf), self.tol);
        let wire = self.b.make_wire();
        for (rec, fwd) in edges {
            let pc = plane_pcurve(&rec.geo, &pf)?;
            self.b
                .update_edge_pcurve_face(&rec.edge, Some(pc), &face, self.tol)?;
            let o = if *fwd {
                Orientation::Forward
            } else {
                Orientation::Reversed
            };
            self.b
                .add(wire.as_shape(), rec.edge.oriented(o).as_shape())?;
        }
        wire.as_shape().set_closed(true);
        self.b.add(face.as_shape(), wire.as_shape())?;
        Ok(self.orient(face, dot(pf.n, sub(cen, self.c_in))))
    }

    fn orient(&self, face: Face, outward: f64) -> Face {
        if outward >= 0.0 {
            face
        } else {
            face.oriented(Orientation::Reversed)
        }
    }
}

/// The pieces of a ruled lateral face: the row edges at the first (`v` low) and second (`v` high)
/// section, the two rulings, and the pcurve recipe.
struct RuledPieces {
    row_a: RowEdge,
    row_b: RowEdge,
    left: (ERec, f64),
    right: (ERec, f64),
    seam: bool,
    surf: HSurface,
    /// `v` of the first and second rows; rulings run from the first row at parameter 0.
    va: f64,
    vb: f64,
    /// B-spline surface (rulings need a `v = s / len` pcurve) or analytic (`v = va + s`).
    bspline: bool,
    u0: f64,
    u1: f64,
}

enum RowEdge {
    /// One edge per rational span, in walk order (GProp integrates a planar face's pcurve with one
    /// Gauss rule over its whole range, so a multi-span arc on a cap would measure wrongly, in OCCT too).
    Curves(Vec<ERec>),
    Degenerate(Edge),
}

impl Builder3 {
    fn ruled_face(&self, p: &RuledPieces, outward: f64) -> Result<Face> {
        let face = self.b.make_face(Some(p.surf.clone()), self.tol);
        let t = self.tol;
        let row_pc = |v: f64| line2d((0.0, v), (1.0, 0.0));
        let row = |re: &RowEdge, v: f64| -> Result<Vec<Edge>> {
            match re {
                RowEdge::Curves(rs) => {
                    for r in rs {
                        self.b
                            .update_edge_pcurve_face(&r.edge, Some(row_pc(v)?), &face, t)?;
                    }
                    Ok(rs.iter().map(|r| r.edge.clone()).collect())
                }
                RowEdge::Degenerate(e) => {
                    self.b
                        .update_edge_pcurve_face(e, Some(row_pc(v)?), &face, t)?;
                    self.b.range_face(e, &face, p.u0, p.u1)?;
                    Ok(vec![e.clone()])
                }
            }
        };
        let ea = row(&p.row_a, p.va)?;
        let eb = row(&p.row_b, p.vb)?;
        let rul_pc = |u: f64, len: f64| -> Result<HCurve2d> {
            if p.bspline {
                seg2d(u, len)
            } else {
                line2d((u, p.va), (0.0, 1.0))
            }
        };
        if p.seam {
            let pr = rul_pc(p.u1, p.right.1)?;
            let pl = rul_pc(p.u0, p.left.1)?;
            self.b
                .update_edge_pcurves_face(&p.right.0.edge, Some(pr), Some(pl), &face, t)?;
        } else {
            self.b.update_edge_pcurve_face(
                &p.right.0.edge,
                Some(rul_pc(p.u1, p.right.1)?),
                &face,
                t,
            )?;
            self.b.update_edge_pcurve_face(
                &p.left.0.edge,
                Some(rul_pc(p.u0, p.left.1)?),
                &face,
                t,
            )?;
        }
        let wire = self.b.make_wire();
        for e in &ea {
            self.b
                .add(wire.as_shape(), e.oriented(Orientation::Forward).as_shape())?;
        }
        self.b.add(
            wire.as_shape(),
            p.right.0.edge.oriented(Orientation::Forward).as_shape(),
        )?;
        for e in eb.iter().rev() {
            self.b.add(
                wire.as_shape(),
                e.oriented(Orientation::Reversed).as_shape(),
            )?;
        }
        self.b.add(
            wire.as_shape(),
            p.left.0.edge.oriented(Orientation::Reversed).as_shape(),
        )?;
        wire.as_shape().set_closed(true);
        self.b.add(face.as_shape(), wire.as_shape())?;
        Ok(self.orient(face, outward))
    }
}

/// A row of a B-spline ruled piece: an arc, or the apex of a cone piece.
enum Row {
    Arc { arc: ArcBs, s: SPt, e: SPt },
    Apex(SPt),
}

/// `(Su × Sv)·(P - c_in)` at `(u, v)`: positive when the natural normal points out of the hull.
fn outward_of(surf: &HSurface, u: f64, v: f64, c_in: V3) -> Result<f64> {
    use occt_geom::GeomSurface;
    let d = surf.d1(u, v)?;
    let n = cross(
        [d.d1u.x(), d.d1u.y(), d.d1u.z()],
        [d.d1v.x(), d.d1v.y(), d.d1v.z()],
    );
    Ok(dot(n, sub(v3(&d.p), c_in)))
}

impl Builder3 {
    fn analytic_face(&self, p: &RuledPieces) -> Result<Face> {
        let outward = outward_of(&p.surf, 0.5 * (p.u0 + p.u1), 0.5 * (p.va + p.vb), self.c_in)?;
        self.ruled_face(p, outward)
    }

    /// One face per rational span (at most 90 degrees) of a B-spline ruled piece, separated by
    /// tangent rulings. A single face over several spans would be exact too, but GProp (OCCT's and
    /// the port's) integrates a B-spline face with one fixed Gauss rule across its double knots and
    /// would misreport its area and volume by up to 1e-3.
    fn bspline_spans(
        &mut self,
        cap: &mut [Vec<ERec>; 2],
        lateral: &mut Vec<LateralFace>,
        k: usize,
        ra: &Row,
        rb: &Row,
        kinds: (SectionFeature, SectionFeature),
    ) -> Result<()> {
        let src = match (ra, rb) {
            (Row::Arc { arc, .. }, _) | (_, Row::Arc { arc, .. }) => arc,
            _ => unreachable!("a ruled piece has an arc"),
        };
        let knots = src.knots.clone();
        let n = knots.len() - 1;
        let end = |r: &Row, j: usize| -> SPt {
            match r {
                Row::Apex(p) => *p,
                Row::Arc { arc, s, e } => {
                    if j == 0 {
                        *s
                    } else if j == n {
                        *e
                    } else {
                        SPt {
                            key: PtKey::Span(k, j),
                            p: arc.poles[2 * j],
                            phi: f64::NAN,
                        }
                    }
                }
            }
        };
        let span = |r: &Row, j: usize| -> ArcBs {
            let poles = match r {
                Row::Arc { arc, .. } => arc.poles[2 * j..2 * j + 3].to_vec(),
                Row::Apex(p) => vec![p.p; 3],
            };
            ArcBs {
                poles,
                weights: src.weights[2 * j..2 * j + 3].to_vec(),
                knots: vec![knots[j], knots[j + 1]],
                mults: vec![3, 3],
            }
        };
        for j in 0..n {
            let (a0, a1, b0, b1) = (end(ra, j), end(ra, j + 1), end(rb, j), end(rb, j + 1));
            let (sa, sb) = (span(ra, j), span(rb, j));
            let mut row = |r: &Row, side: u8, sp: &ArcBs, p0: &SPt, p1: &SPt| -> Result<RowEdge> {
                Ok(match r {
                    Row::Arc { .. } => {
                        let es = self.bs_edges(side, sp, p0, p1, k)?;
                        cap[side as usize].extend(es.iter().cloned());
                        RowEdge::Curves(es)
                    }
                    Row::Apex(p) => RowEdge::Degenerate(self.degenerate_edge(side, p)?),
                })
            };
            let row_a = row(ra, 0, &sa, &a0, &a1)?;
            let row_b = row(rb, 1, &sb, &b0, &b1)?;
            let surf = ruled_bspline(&sa, &sb)?;
            let pieces = RuledPieces {
                row_a,
                row_b,
                left: self.ruling(&a0, &b0)?,
                right: self.ruling(&a1, &b1)?,
                seam: false,
                surf,
                va: 0.0,
                vb: 1.0,
                bspline: true,
                u0: knots[j],
                u1: knots[j + 1],
            };
            let outward = outward_of(
                &pieces.surf,
                0.5 * (knots[j] + knots[j + 1]),
                0.5,
                self.c_in,
            )?;
            let face = self.ruled_face(&pieces, outward)?;
            lateral.push(LateralFace {
                face,
                first: kinds.0,
                second: kinds.1,
            });
        }
        Ok(())
    }
}

// ---------------------------------------------------------------- the loft

struct LoftOut {
    shape: Shape,
    cap_a: Shape,
    cap_b: Shape,
    lateral: Vec<LateralFace>,
}

fn build_loft(wa: &Wire, b_in: &SectionInput, is_solid: bool) -> Result<LoftOut> {
    let tol = confusion();
    let raw_a = raw_pieces(wa, tol)?;
    let (oa, na0) = section_plane(&raw_a, tol)?;
    let raw_b = match b_in {
        SectionInput::Wire(w) => Some(raw_pieces(w, tol)?),
        SectionInput::Point(_) => None,
    };
    let apex = match b_in {
        SectionInput::Point(p) => Some(v3(p)),
        SectionInput::Wire(_) => None,
    };

    // Scale of the problem, for the angular tolerance.
    let mut pts: Vec<V3> = raw_a.iter().map(|r| r.start).collect();
    if let Some(rb) = &raw_b {
        pts.extend(rb.iter().map(|r| r.start));
    }
    for r in raw_a.iter().chain(raw_b.iter().flatten()) {
        if let Some((c, rad, _, _)) = r.arc {
            pts.push(add(c, [rad, rad, rad]));
            pts.push(sub(c, [rad, rad, rad]));
        }
    }
    pts.extend(apex);
    let mut diam: f64 = 0.0;
    for p in &pts {
        for q in &pts {
            diam = diam.max(norm(sub(*p, *q)));
        }
    }
    let tol_ang = (tol / diam.max(1.0)).clamp(1e-13, 1e-8);

    // Orient the planes: the first section's normal towards the second, the second's away from the first.
    let (na, nb, ob, parallel) = match (&raw_b, apex) {
        (_, Some(ap)) => {
            let d = dot(sub(ap, oa), na0);
            if d.abs() <= tol {
                return Err(Error::Construction(
                    "DevelopableLoft: the point section lies in the plane of the other section",
                ));
            }
            let na = if d > 0.0 { na0 } else { mul(na0, -1.0) };
            (na, na, ap, true)
        }
        (Some(rb), None) => {
            let (ob, nb0) = section_plane(rb, tol)?;
            let (lo, hi) = distance_range(rb, oa, na0);
            let na = if lo > tol {
                na0
            } else if hi < -tol {
                mul(na0, -1.0)
            } else {
                return Err(Error::NotImplemented(
                    "DevelopableLoft: the second section crosses or touches the plane of the first \
                     (a cap would not be a face of the hull)",
                ));
            };
            // Parallel when the tilt moves no point of the sections by more than the tolerance.
            let parallel = norm(cross(na0, nb0)) * diam.max(1.0) <= tol;
            if parallel {
                (na, na, ob, true)
            } else {
                let (lo, hi) = distance_range(&raw_a, ob, nb0);
                let nb = if hi < -tol {
                    nb0
                } else if lo > tol {
                    mul(nb0, -1.0)
                } else {
                    return Err(Error::NotImplemented(
                        "DevelopableLoft: the first section crosses or touches the plane of the \
                         second (a cap would not be a face of the hull)",
                    ));
                };
                (na, nb, ob, false)
            }
        }
        (None, None) => unreachable!(),
    };

    let fra = Frame::new(oa, na);
    let feats_a = make_feats(&raw_a, &fra, tol, tol_ang)?;
    let items_a = own_items(&feats_a, &fra, tol_ang);
    let sec_a = Section {
        fr: fra,
        interior: interior_point(&feats_a, &fra),
        feats: feats_a,
        items: items_a,
        apex: None,
        own: true,
    };
    let sec_b = match (&raw_b, apex) {
        (_, Some(ap)) => Section {
            fr: Frame::with_x(ap, na, fra.x),
            feats: Vec::new(),
            items: vec![Item {
                kind: ItemKind::Apex,
                lo: sec_a.items[0].lo,
                hi: sec_a.items[0].lo + TAU,
            }],
            apex: Some(ap),
            own: true,
            interior: ap,
        },
        (Some(rb), None) => {
            let frb = if parallel {
                Frame::with_x(ob, nb, fra.x)
            } else {
                Frame::new(ob, nb)
            };
            let feats_b = make_feats(rb, &frb, tol, tol_ang)?;
            let items_b = if parallel {
                own_items(&feats_b, &frb, tol_ang)
            } else {
                supported_items(&sec_a, &feats_b, &frb, tol_ang)?
            };
            Section {
                fr: frb,
                interior: interior_point(&feats_b, &frb),
                feats: feats_b,
                items: items_b,
                apex: None,
                own: parallel,
            }
        }
        (None, None) => unreachable!(),
    };

    let c_in = mul(add(sec_a.interior, sec_b.interior), 0.5);
    let walk = Walk {
        a: &sec_a,
        b: &sec_b,
        tol_ang,
        parallel,
    };
    walk.run(tol, c_in, is_solid)
}

struct Walk<'a> {
    a: &'a Section,
    b: &'a Section,
    tol_ang: f64,
    parallel: bool,
}

/// The pairing at one interval between breakpoints.
#[derive(Clone, Copy)]
struct Interval {
    ia: Item,
    ib: Item,
}

impl Walk<'_> {
    fn snap(&self) -> f64 {
        2.0 * self.tol_ang
    }

    fn breakpoints(&self) -> Vec<f64> {
        let theta_ref = self.a.items[0].lo;
        let norm_t = |t: f64| theta_ref + (t - theta_ref).rem_euclid(TAU);
        let mut raw = Vec::new();
        for (s, items) in [(self.a, &self.a.items), (self.b, &self.b.items)] {
            if s.is_full_circle() || s.apex.is_some() {
                continue;
            }
            raw.extend(items.iter().map(|it| norm_t(it.lo)));
        }
        raw.sort_by(|x, y| x.partial_cmp(y).expect("finite angles"));
        let mut out: Vec<f64> = Vec::new();
        for t in raw {
            match out.last() {
                Some(&l) if t - l <= self.tol_ang => {}
                _ => out.push(t),
            }
        }
        if out.len() > 1 && out[0] + TAU - out[out.len() - 1] <= self.tol_ang {
            out.pop();
        }
        if out.is_empty() {
            out.push(theta_ref);
        }
        out
    }

    fn line_at(&self, s: &Section, t: f64) -> Option<usize> {
        s.items.iter().find_map(|it| match it.kind {
            ItemKind::Line(i) => {
                let d = (t - it.lo).rem_euclid(TAU);
                (d.min(TAU - d) <= self.snap()).then_some(i)
            }
            _ => None,
        })
    }

    fn item_over(&self, s: &Section, t0: f64, t1: f64) -> Result<Item> {
        let mid = 0.5 * (t0 + t1);
        s.items
            .iter()
            .find(|it| it.hi > it.lo && (mid - it.lo).rem_euclid(TAU) < it.hi - it.lo)
            .copied()
            .ok_or(Error::Failure(
                "DevelopableLoft: no feature covers an interval",
            ))
    }

    /// The point of item `it` of section `s` at `t`; `at_end` when `t` closes an interval of `it`.
    /// `anchor` is the first section's contact at `t` (needed in non-parallel planes).
    fn eval(
        &self,
        s: &Section,
        it: &Item,
        t: f64,
        at_end: bool,
        k: usize,
        item_idx: usize,
        anchor: V3,
    ) -> SPt {
        match it.kind {
            ItemKind::Apex => SPt {
                key: PtKey::Apex,
                p: s.apex.expect("apex"),
                phi: f64::NAN,
            },
            ItemKind::Corner(j) | ItemKind::Line(j) => SPt {
                key: PtKey::Junction(j % s.feats.len()),
                p: s.junction(j),
                phi: f64::NAN,
            },
            ItemKind::Arc(i) => {
                let a = s.arc(i);
                let w = it.hi - it.lo;
                let snap = self.snap();
                let mut d = (t - it.lo).rem_euclid(TAU);
                if d > w + snap {
                    d -= TAU;
                }
                if at_end && d <= snap && w >= TAU - snap {
                    d = w;
                }
                let n = s.feats.len();
                if d.abs() <= snap {
                    return SPt {
                        key: PtKey::Junction(i),
                        p: s.junction(i),
                        phi: a.a0,
                    };
                }
                if (d - w).abs() <= snap {
                    return SPt {
                        key: PtKey::Junction((i + 1) % n),
                        p: s.junction(i + 1),
                        phi: a.a0 + a.sweep,
                    };
                }
                let phi = if s.own {
                    a.a0 + d
                } else {
                    // The plane through the first section's tangent line at `t` touching this arc.
                    let m = self.a.fr.radial(t);
                    let (phi, _) = arc_ratio_max(&a, &s.fr, anchor, m, self.a.fr.n);
                    phi
                };
                SPt {
                    key: PtKey::ArcPt(item_idx, k),
                    p: add(a.c, mul(s.fr.radial(phi), a.r)),
                    phi,
                }
            }
        }
    }

    fn item_index(s: &Section, it: &Item) -> usize {
        s.items
            .iter()
            .position(|x| x.kind == it.kind && x.lo == it.lo)
            .unwrap_or(0)
    }

    fn run(&self, tol: f64, c_in: V3, is_solid: bool) -> Result<LoftOut> {
        let bps = self.breakpoints();
        let kk = bps.len();
        let tk = |k: usize| if k < kk { bps[k] } else { bps[k - kk] + TAU };
        let mut ivals = Vec::with_capacity(kk);
        for k in 0..kk {
            ivals.push(Interval {
                ia: self.item_over(self.a, tk(k), tk(k + 1))?,
                ib: self.item_over(self.b, tk(k), tk(k + 1))?,
            });
        }
        // Points at each breakpoint: (first-minus, first-plus, second-minus, second-plus).
        let mut am = Vec::with_capacity(kk);
        let mut ap = Vec::with_capacity(kk);
        let mut bm = Vec::with_capacity(kk);
        let mut bp = Vec::with_capacity(kk);
        for k in 0..kk {
            let t = tk(k);
            let prev = ivals[(k + kk - 1) % kk];
            let cur = ivals[k];
            let a_minus = self.eval(
                self.a,
                &prev.ia,
                t,
                true,
                k,
                Self::item_index(self.a, &prev.ia),
                [0.0; 3],
            );
            let a_plus = self.eval(
                self.a,
                &cur.ia,
                t,
                false,
                k,
                Self::item_index(self.a, &cur.ia),
                [0.0; 3],
            );
            let b_minus = self.eval(
                self.b,
                &prev.ib,
                t,
                true,
                k,
                Self::item_index(self.b, &prev.ib),
                a_minus.p,
            );
            let b_plus = self.eval(
                self.b,
                &cur.ib,
                t,
                false,
                k,
                Self::item_index(self.b, &cur.ib),
                a_plus.p,
            );
            for (s, la, m, p) in [
                (self.a, self.line_at(self.a, t), &a_minus, &a_plus),
                (self.b, self.line_at(self.b, t), &b_minus, &b_plus),
            ] {
                if s.apex.is_some() {
                    continue;
                }
                let n = s.feats.len();
                match la {
                    Some(i) => {
                        if m.key != PtKey::Junction(i) || p.key != PtKey::Junction((i + 1) % n) {
                            return Err(Error::Failure(
                                "DevelopableLoft: inconsistent pairing at a straight edge",
                            ));
                        }
                    }
                    None => {
                        if m.key != p.key {
                            return Err(Error::Failure(
                                "DevelopableLoft: inconsistent pairing at a breakpoint",
                            ));
                        }
                    }
                }
            }
            am.push(a_minus);
            ap.push(a_plus);
            bm.push(b_minus);
            bp.push(b_plus);
        }

        let mut bld = Builder3 {
            b: Builder,
            tol,
            verts: HashMap::new(),
            rulings: HashMap::new(),
            c_in,
        };
        let mut cap: [Vec<ERec>; 2] = [Vec::new(), Vec::new()];
        let mut lateral = Vec::new();

        for k in 0..kk {
            let t = tk(k);
            // The face at the breakpoint (a straight edge on one side or both).
            let la = self.line_at(self.a, t);
            let lb = if self.b.apex.is_some() {
                None
            } else {
                self.line_at(self.b, t)
            };
            if la.is_some() || lb.is_some() {
                let mut edges = Vec::new();
                let mut pts = vec![am[k].p];
                if la.is_some() {
                    let (e, _) = bld.line_edge(0, &am[k], &ap[k])?;
                    cap[0].push(e.clone());
                    edges.push((e, true));
                    pts.push(ap[k].p);
                }
                let (rp, _) = bld.ruling(&ap[k], &bp[k])?;
                edges.push((rp, true));
                pts.push(bp[k].p);
                if lb.is_some() {
                    let (e, _) = bld.line_edge(1, &bm[k], &bp[k])?;
                    cap[1].push(e.clone());
                    edges.push((e, false));
                    pts.push(bm[k].p);
                }
                let (rm, _) = bld.ruling(&am[k], &bm[k])?;
                edges.push((rm, false));
                let face = bld.planar_face(&edges, &pts)?;
                let fa = if la.is_some() {
                    SectionFeature::Edge
                } else {
                    point_feature(self.a, &ap[k])
                };
                let fb = if lb.is_some() {
                    SectionFeature::Edge
                } else {
                    point_feature(self.b, &bp[k])
                };
                lateral.push(LateralFace {
                    face,
                    first: fa,
                    second: fb,
                });
            }

            // The face over the interval (k, k + 1).
            let iv = ivals[k];
            let k1 = (k + 1) % kk;
            let (sa0, sa1, sb0, sb1) = (ap[k], am[k1], bp[k], bm[k1]);
            let dtheta = tk(k + 1) - t;
            let a_arc = matches!(iv.ia.kind, ItemKind::Arc(_));
            let b_arc = matches!(iv.ib.kind, ItemKind::Arc(_));
            if !a_arc && !b_arc {
                continue;
            }
            if a_arc && b_arc && !self.parallel {
                return Err(Error::NotImplemented(
                    "DevelopableLoft: two arcs facing each other in non-parallel planes (the joining \
                     developable is neither a cone nor rational)",
                ));
            }
            let seam = sa0.key == sa1.key && sb0.key == sb1.key;
            let sub_phi = |s: &Section, p0: &SPt, p1: &SPt| -> Result<(f64, f64)> {
                let phi0 = p0.phi;
                let phi1 = if s.own {
                    phi0 + dtheta
                } else {
                    let mut x = phi0 + (p1.phi - phi0).rem_euclid(TAU);
                    if x - phi0 <= self.snap() && seam {
                        x += TAU;
                    }
                    x
                };
                if !(phi1 > phi0) {
                    return Err(Error::Failure("DevelopableLoft: empty sub-arc"));
                }
                Ok((phi0, phi1))
            };
            if a_arc && b_arc {
                // Arc to arc, parallel planes: equal outward normals.
                let ItemKind::Arc(ia) = iv.ia.kind else {
                    unreachable!()
                };
                let ItemKind::Arc(ib) = iv.ib.kind else {
                    unreachable!()
                };
                let (ga, gb) = (self.a.arc(ia), self.b.arc(ib));
                let (pa0, pa1) = sub_phi(self.a, &sa0, &sa1)?;
                let (pb0, _) = sub_phi(self.b, &sb0, &sb1)?;
                let sweep = pa1 - pa0;
                let fa = Frame {
                    o: ga.c,
                    ..self.a.fr
                };
                let fb = Frame {
                    o: gb.c,
                    ..self.a.fr
                };
                let h = dot(sub(gb.c, ga.c), self.a.fr.n);
                let kinds = (SectionFeature::Arc, SectionFeature::Arc);
                if norm(cross(sub(gb.c, ga.c), self.a.fr.n)) <= tol {
                    // Coaxial: a Geom cylinder or cone, u the common angle, v the generatrix length.
                    let (surf, len): (HSurface, f64) = if (ga.r - gb.r).abs() <= tol {
                        (
                            Arc::new(Surface::Cylinder(CylindricalSurface::new(fa.ax3()?, ga.r)?)),
                            h,
                        )
                    } else {
                        let ang = (gb.r - ga.r).atan2(h);
                        let cone = ConicalSurface::new(fa.ax3()?, ang, ga.r)?;
                        (Arc::new(Surface::Cone(cone)), (gb.r - ga.r).hypot(h))
                    };
                    let ea = bld.circle_edge(0, fa, ga.r, &sa0, &sa1, pa0, pa1)?;
                    let eb = bld.circle_edge(1, fb, gb.r, &sb0, &sb1, pa0, pa1)?;
                    cap[0].push(ea.clone());
                    cap[1].push(eb.clone());
                    let pieces = RuledPieces {
                        row_a: RowEdge::Curves(vec![ea]),
                        row_b: RowEdge::Curves(vec![eb]),
                        left: bld.ruling(&sa0, &sb0)?,
                        right: bld.ruling(&sa1, &sb1)?,
                        seam,
                        surf,
                        va: 0.0,
                        vb: len,
                        bspline: false,
                        u0: pa0,
                        u1: pa1,
                    };
                    let face = bld.analytic_face(&pieces)?;
                    lateral.push(LateralFace {
                        face,
                        first: kinds.0,
                        second: kinds.1,
                    });
                } else {
                    let ra = Row::Arc {
                        arc: arc_bspline(&fa, ga.r, pa0, sweep, pa0, sa0.p, sa1.p),
                        s: sa0,
                        e: sa1,
                    };
                    let rb = Row::Arc {
                        arc: arc_bspline(&fb, gb.r, pb0, sweep, pa0, sb0.p, sb1.p),
                        s: sb0,
                        e: sb1,
                    };
                    bld.bspline_spans(&mut cap, &mut lateral, k, &ra, &rb, kinds)?;
                }
            } else {
                // A cone piece: the apex is a corner (or the point section) of one side.
                let arc_is_a = a_arc;
                let (s, it, p0, p1, side) = if arc_is_a {
                    (self.a, iv.ia, sa0, sa1, 0u8)
                } else {
                    (self.b, iv.ib, sb0, sb1, 1u8)
                };
                let apex = if arc_is_a { sb0 } else { sa0 };
                let ItemKind::Arc(ia) = it.kind else {
                    unreachable!()
                };
                let g = s.arc(ia);
                let (ph0, ph1) = sub_phi(s, &p0, &p1)?;
                let fs = Frame { o: g.c, ..s.fr };
                let to_apex = sub(apex.p, g.c);
                let kinds = if arc_is_a {
                    (SectionFeature::Arc, SectionFeature::Vertex)
                } else {
                    (SectionFeature::Vertex, SectionFeature::Arc)
                };
                if norm(cross(to_apex, s.fr.n)) <= tol {
                    // Apex on the arc's axis: a Geom cone, u the arc's own angle, v the generatrix
                    // length (from the arc towards the apex on the first section, the reverse on the
                    // second, so that v grows from the first section to the second).
                    let h = dot(to_apex, s.fr.n).abs();
                    let len = g.r.hypot(h);
                    let ang = if arc_is_a {
                        (-g.r).atan2(h)
                    } else {
                        g.r.atan2(h)
                    };
                    let surf: HSurface =
                        Arc::new(Surface::Cone(ConicalSurface::new(fs.ax3()?, ang, g.r)?));
                    let arc_rec = bld.circle_edge(side, fs, g.r, &p0, &p1, ph0, ph1)?;
                    cap[side as usize].push(arc_rec.clone());
                    let deg = bld.degenerate_edge(1 - side, &apex)?;
                    let (row_a, row_b, va, vb) = if arc_is_a {
                        (
                            RowEdge::Curves(vec![arc_rec]),
                            RowEdge::Degenerate(deg),
                            0.0,
                            len,
                        )
                    } else {
                        (
                            RowEdge::Degenerate(deg),
                            RowEdge::Curves(vec![arc_rec]),
                            -len,
                            0.0,
                        )
                    };
                    let pieces = RuledPieces {
                        row_a,
                        row_b,
                        left: bld.ruling(&sa0, &sb0)?,
                        right: bld.ruling(&sa1, &sb1)?,
                        seam,
                        surf,
                        va,
                        vb,
                        bspline: false,
                        u0: ph0,
                        u1: ph1,
                    };
                    let face = bld.analytic_face(&pieces)?;
                    lateral.push(LateralFace {
                        face,
                        first: kinds.0,
                        second: kinds.1,
                    });
                } else {
                    let arc = Row::Arc {
                        arc: arc_bspline(&fs, g.r, ph0, ph1 - ph0, ph0, p0.p, p1.p),
                        s: p0,
                        e: p1,
                    };
                    let tip = Row::Apex(apex);
                    let (ra, rb) = if arc_is_a { (&arc, &tip) } else { (&tip, &arc) };
                    bld.bspline_spans(&mut cap, &mut lateral, k, ra, rb, kinds)?;
                }
            }
        }

        // Shell, caps and solid.
        let b = Builder;
        let shell = b.make_shell();
        for l in &lateral {
            b.add(shell.as_shape(), l.face.as_shape())?;
        }
        let mut caps = [Shape::default(), Shape::default()];
        if is_solid {
            for (side, s) in [(0usize, self.a), (1usize, self.b)] {
                if s.apex.is_some() {
                    continue;
                }
                let mut pts = Vec::new();
                let edges: Vec<(ERec, bool)> =
                    cap[side].iter().map(|e| (e.clone(), true)).collect();
                let pf = Frame::with_x(s.fr.o, s.fr.n, s.fr.x);
                let surf: HSurface = Arc::new(Surface::Plane(Plane::new(pf.ax3()?)));
                let face = b.make_face(Some(surf), tol);
                let wire = b.make_wire();
                for (rec, _) in &edges {
                    let pc = plane_pcurve(&rec.geo, &pf)?;
                    b.update_edge_pcurve_face(&rec.edge, Some(pc), &face, tol)?;
                    b.add(
                        wire.as_shape(),
                        rec.edge.oriented(Orientation::Forward).as_shape(),
                    )?;
                    let (v1, _) = top_exp::vertices(&rec.edge, false);
                    pts.push(v3(&tool::pnt(&v1)));
                }
                wire.as_shape().set_closed(true);
                b.add(face.as_shape(), wire.as_shape())?;
                // The walk is counter-clockwise about the frame normal, which points into the solid
                // on the first section and out of it on the second.
                let face = bld.orient(face, dot(pf.n, sub(s.interior, c_in)));
                b.add(shell.as_shape(), face.as_shape())?;
                caps[side] = face.as_shape().clone();
            }
        }
        let shape = if is_solid {
            shell.as_shape().set_closed(true);
            let solid = b.make_solid();
            b.add(solid.as_shape(), shell.as_shape())?;
            solid.as_shape().set_closed(true);
            solid.into_shape()
        } else {
            shell.into_shape()
        };
        // G1 rulings (a triangle meeting a cone piece) are marked as such, as ThruSections does.
        let _ = encode_regularity(&shape, 1.0e-2);
        let [cap_a, cap_b] = caps;
        Ok(LoftOut {
            shape,
            cap_a,
            cap_b,
            lateral,
        })
    }
}

/// What a straight edge faces at a breakpoint: a corner, or a point of an arc (inside it, or at a
/// tangent junction such as the start of a full circle).
fn point_feature(s: &Section, p: &SPt) -> SectionFeature {
    match p.key {
        PtKey::Junction(j) if !s.items.iter().any(|it| it.kind == ItemKind::Corner(j)) => {
            SectionFeature::Arc
        }
        PtKey::ArcPt(..) | PtKey::Span(..) => SectionFeature::Arc,
        PtKey::Junction(_) | PtKey::Apex => SectionFeature::Vertex,
    }
}

/// The ruled surface `(1 - v) A(u) + v B(u)` between two rational rows with equal knots and weights:
/// exact, because the weights do not depend on `v`.
fn ruled_bspline(a: &ArcBs, b: &ArcBs) -> Result<HSurface> {
    let n = a.poles.len();
    let mut poles = Vec::with_capacity(2 * n);
    let mut weights = Vec::with_capacity(2 * n);
    for i in 0..n {
        poles.push(pnt(a.poles[i]));
        poles.push(pnt(b.poles[i]));
        weights.push(a.weights[i]);
        weights.push(a.weights[i]);
    }
    let s = BSplineSurface::new_rational(
        &poles,
        &weights,
        2,
        &a.knots,
        &[0.0, 1.0],
        &a.mults,
        &[2, 2],
        2,
        1,
        false,
        false,
    )?;
    Ok(Arc::new(Surface::BSpline(s)))
}
