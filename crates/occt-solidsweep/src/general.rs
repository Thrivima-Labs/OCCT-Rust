//! The swept solid of a general rigid motion: one whose twist changes as it runs (a ball turned
//! while its axis slides, a mill carried along a spline with the frame that follows it).
//!
//! There are no orbit coordinates, so nothing is exact by construction. At each instant `t` the
//! motion has a twist `(ω(t), v(t))`, and the characteristic curves of that instant are those of
//! the steady screw with the same twist ([`frame_of_twist`]): they are traced on the tool by the
//! same code as for steady motions (`contact.rs`), exact to machine precision at any point. The
//! envelope is the one-parameter family of these curves, each carried to its place `pose(t)`:
//!
//! - every *sheet* (a run of a characteristic curve on one face between the edges it ends on,
//!   joined across the face's own seams and poles; or a sharp edge between a leading and a trailing
//!   face) is followed through the motion. Its section at `t` is sampled at equal steps of its own
//!   arc length (each sample an exact point), and the sheet is the tensor-product cubic through the
//!   sections at the time nodes. Closed curves are cut in two at the point furthest along a fixed
//!   body direction, so every sheet is an open patch;
//! - the time nodes and the samples along each section are refined until the surface is within
//!   `1e-7` of the tool's size of the exact envelope, measured *across* it (along the tool's
//!   normal, to which the envelope is tangent along its characteristic) at the midpoints between
//!   samples and between time nodes; the arrangement of the curves (which sheets there are, and
//!   the edges they end on) must stay the same from start to end, or the motion is refused;
//! - the trailing faces at the start and the leading faces at the end close it (split along their
//!   characteristic curves as for a steady motion), and it is sewn.
//!
//! The certificate is the volume, as on the steady routes: the motion sweeps
//! `vol(tool) + ∫ F(t) dt`, `F(t) = ∫ (n̂·V)₊ dA` the rate at which the tool's leading side moves
//! into space, exactly when every point of space is entered once (no fold, no second pass). `F`
//! is computed independently of the surfaces: the velocity field `V = ω × x + v` has no
//! divergence, so `V = ∇ × A` with `A = ½ v × x + ⅓((ω·x) x − |x|² ω)`, and the flux through the
//! leading region is the circulation of `A` round its boundary, which is exactly the set of
//! sections at that instant, each taken with the leading region on its left. The time integral
//! is Simpson's rule over the refined nodes. (Refinement halves the intervals whose midpoint
//! is off; when two rounds running fail to halve the worst error, the error sits just under the
//! tolerance all along and each halving pushes the next interval over, so the run of intervals
//! within half the tolerance round each bad one is halved with it.)
//!
//! Faces that slide within themselves:
//! - a flat face the motion keeps in its own plane throughout (a box's top carried along a path
//!   in that plane without turning, or turning about the plane's normal) has no characteristic
//!   curve. What it sweeps is a region of its plane, bounded by the edges the rest of the sweep
//!   leaves free there: the caps' edges at the start and the end, and the ends of the sheets,
//!   which are the paths of the points where the face's boundary turns from trailing to leading.
//!   Such faces must all be square to one direction `n` (the motion is then planar, `ω ∥ n`,
//!   `v ⊥ n`), and the flux is taken with the potential `A = ψ n`, square to their planes, so their
//!   edges, which bound the leading side too, add nothing to it;
//! - a curved face the motion keeps on its own surface throughout: a cylinder about the line a
//!   screw turns about and slides along, whatever its rise (a [`occt_motion::VariableScrew`]'s growing lead),
//!   or a cone, sphere or torus about the line of a motion that only turns. It is recognised
//!   exactly, from the surface's own data and the motion's [`RigidMotion::fixed_axis`], never
//!   from samples alone. Like a flat one it has no characteristic curve and its edges sweep no
//!   sheet; what it sweeps is a region of its surface bounded by the edges the rest leaves free
//!   there, built in the surface's parameters with the angle unwound and cut into faces less
//!   than a turn wide ([`crate::band`]); a region whose turns overlap is refused. In the flux it
//!   carries no normal velocity and adds nothing, but the stretches of its edges where a leading
//!   face meets it bound the leading region too, and no potential is square to a curved surface:
//!   their circulation is integrated on the exact edges and added;
//! - a face that lies along the motion at an end of the range only (a box's side where the path
//!   starts along it, or where a following frame stops turning at an inflection, which
//!   [`RigidMotion::breaks`] makes an end) is taken as it is just inside the range, where its
//!   contact function is `±δ` times that of the twist's rate of change: split by that frame's
//!   characteristic curves (the limit of its curves from inside) when it has any, otherwise
//!   classed whole by its sign. Anywhere else such an instant changes the arrangement, and is
//!   refused.

use crate::contact::{boundary_roots, contact_g, contact_gn, trace_face, ContactCurve};
use crate::envelope::{on_an_edge, pieces, sew_solid, Piece, Split};
use crate::error::{cons, Result, SweepError};
use crate::motion::{frame_of_twist, Frame};
use crate::tool::{uv_d1, uv_on, Tool};
use crate::v3::*;
use occt_approx::interpolate::Interpolator;
use occt_brepbuilder::MakeFace;
use occt_geom::{BSplineCurve, BSplineSurface, GeomCurve, GeomSurface, HSurface, Surface};
use occt_gp::Pnt;
use occt_motion::{Pose, RigidMotion, Twist};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Location, Shape, ShapeEnum};
use std::sync::Arc as Rc;

/// How close the sheets are fitted, of the tool's size (as the steady routes' fitted curves).
const FIT: f64 = 1e-7;
/// Time intervals to start from, and the most the refinement may reach.
const START_INTERVALS: usize = 8;
/// How far (as the sine of the angle between the sheet's normal and the envelope's) a sheet's
/// normal must point each way before the sheet counts as turned over: well above the fit's own
/// slant, well below any real fold.
pub(crate) const FOLD: f64 = 1e-3;
const MAX_INTERVALS: usize = 1024;
/// Samples along a section to start from (half steps), and the most.
const START_SAMPLES: usize = 16;
const MAX_SAMPLES: usize = 1024;

fn debug() -> bool {
    std::env::var_os("OCCT_SWEEP_DEBUG").is_some()
}

/// Where a sheet ends at every instant.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum EndKey {
    /// On a tool edge (a characteristic curve ending there, or a silhouette range ending at a
    /// characteristic curve on its edge).
    Edge(usize),
    /// At an end vertex of a tool edge (the edge index and which end).
    Vertex(usize, u8),
    /// The two cut points of a closed curve.
    Cut,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Char { face: usize, ends: [EndKey; 2] },
    Edge { edge: usize, ends: [EndKey; 2] },
}

/// One exact sample along a characteristic chain.
#[derive(Clone, Copy, Debug)]
struct Dense {
    part: usize,
    s: f64,
    p: V3,
    len: f64,
}

/// What a chain is made of: a traced piece, or a seam the characteristic curve runs along.
#[derive(Clone, Copy, Debug)]
enum Part {
    Piece(usize),
    Seam(usize),
}

/// A part with its parameter range and where its ends lie (edge, parameter, point).
#[derive(Clone, Copy, Debug)]
struct Item {
    face: usize,
    kind: Part,
    sa: f64,
    sb: f64,
    ends: [Option<(usize, f64, V3)>; 2],
}

/// A run of characteristic pieces on one face, joined across the face's seams and poles.
struct Chain {
    face: usize,
    /// (item index, reversed)
    parts: Vec<(usize, bool)>,
    closed: bool,
    dense: Vec<Dense>,
    total: f64,
}

/// A sheet's section at one instant, before sampling.
enum Source {
    /// Arc length `l0 .. l1` of chain `chain` (wrapping round a closed chain).
    Chain { chain: usize, l0: f64, l1: f64 },
    /// A silhouette range `a .. b` of a sharp edge (parameters unwrapped round a closed edge),
    /// `front` the face beside it that leads.
    Edge {
        edge: usize,
        a: f64,
        b: f64,
        front: usize,
    },
}

/// The characteristic arrangement at one instant.
struct Analysis {
    t: f64,
    pose: Pose,
    /// The twist in the tool's own frame.
    tw: Twist,
    fr: Frame,
    curves: Vec<ContactCurve>,
    pieces: Vec<Piece>,
    items: Vec<Item>,
    chains: Vec<Chain>,
    sources: Vec<(Key, Source)>,
    /// Faces that slide within themselves at this end instant only, classed as they are just
    /// inside the motion's range: the sign of the leading side (see [`Ctx`]).
    class: Vec<Option<f64>>,
    /// Faces that slide within themselves at this end instant only but are split just inside
    /// it: split by the characteristic curves of the twist's rate (see [`end_rate`]).
    over: Vec<Option<Frame>>,
}

/// What every instant of one sweep shares.
struct Ctx {
    /// Flat faces the motion keeps in their own planes throughout (all square to one direction,
    /// `plane_n`): they sweep planar regions, bounded by the sheets' ends and the caps' edges.
    flat: Vec<bool>,
    plane_n: Option<V3>,
    /// Curved faces the motion keeps on their own surfaces (a cylinder about the line a screw
    /// turns about and slides along; see [`crate::band`]), known exactly from the surface and the
    /// motion's [`RigidMotion::fixed_axis`]: they sweep regions of those surfaces.
    round: Vec<Option<crate::band::Elem>>,
    t0: f64,
    t1: f64,
}

impl Ctx {
    /// Whether the motion keeps face `fi` within its own surface throughout.
    fn kept(&self, fi: usize) -> bool {
        self.flat[fi] || self.round[fi].is_some()
    }
}

/// A sampled section: exact points (tool frame) at `ŝ = i / (2m)`, `i = 0 ..= 2m`, with the unit
/// normals of the envelope there.
struct Sampled {
    pts: Vec<V3>,
    nrm: Vec<V3>,
}

fn piece_uv(tl: &Tool, fr: &Frame, curves: &[ContactCurve], pc: &Piece, s: f64) -> V2 {
    let c = &curves[pc.curve];
    let f = &tl.faces[pc.face];
    let span = c.span();
    let (s2, extra) = if c.closed && s > span {
        (s - span, c.wrap)
    } else {
        (s, [0.0, 0.0])
    };
    add2(add2(c.eval(f, fr, s2.min(span)), extra), pc.shift)
}

/// The exact characteristic point beside a seam the curve runs along (to within the tracer's
/// tolerance): solved across the seam from its point at `s`.
fn seam_char_uv(tl: &Tool, fr: &Frame, ei: usize, s: f64) -> V2 {
    let g = &tl.edges[ei];
    let f = &tl.faces[g.sides[0].0];
    let (uv0, duv) = uv_d1(&g.sides[0].1, s);
    let l = norm2(duv).max(1e-300);
    let across = [-duv[1] / l, duv[0] / l];
    let span = (f.ub[1] - f.ub[0]).abs().max((f.ub[3] - f.ub[2]).abs());
    // the curve is within the tracer's tolerance of the seam: a solution further off in space
    // is another branch (at a pole every meridian is near in parameters)
    match crate::contact::solve_along(f, fr, uv0, across, 1e-3 * span) {
        Some(uv)
            if norm(sub(f.point(uv[0], uv[1]), f.point(uv0[0], uv0[1]))) <= 1e-5 * tl.scale =>
        {
            uv
        }
        _ => uv0,
    }
}

/// The instant's pose, body twist and steady frame.
fn instant(m: &dyn RigidMotion, t: f64, scale: f64) -> Result<(Pose, Twist, Frame)> {
    let pose = m.pose(t);
    let tw = m.twist(t).in_body(&pose);
    let fr = frame_of_twist(tw.w, tw.v, scale)?;
    Ok((pose, tw, fr))
}

fn edge_vertex_shared_sharply(tl: &Tool, ei: usize) -> bool {
    // whether the closing vertex of a closed edge is also on another edge that is not smooth
    let e = &tl.edges[ei].edge;
    let v = occt_topo::top_exp::first_vertex(e, false);
    tl.edges.iter().enumerate().any(|(k, g)| {
        k != ei
            && !g.smooth
            && !g.degenerate
            && [
                occt_topo::top_exp::first_vertex(&g.edge, false),
                occt_topo::top_exp::last_vertex(&g.edge, false),
            ]
            .iter()
            .any(|w| w.as_shape().is_same(v.as_shape()))
    })
}

fn edge_closed(tl: &Tool, ei: usize) -> bool {
    let g = &tl.edges[ei];
    norm(sub(g.point(g.t0), g.point(g.t1))) <= 1e-9 * tl.scale
}

fn edge_at(tl: &Tool, ei: usize, a: f64) -> V3 {
    let g = &tl.edges[ei];
    let (lo, hi) = (g.t0.min(g.t1), g.t0.max(g.t1));
    let a = if edge_closed(tl, ei) && (a < lo || a > hi) {
        lo + (a - lo).rem_euclid(hi - lo)
    } else {
        a
    };
    g.point(a)
}

fn analyse(tl: &Tool, m: &dyn RigidMotion, t: f64, ctx: &Ctx) -> Result<Analysis> {
    let scale = tl.scale;
    let (pose, tw, fr) = instant(m, t, scale)?;
    let mut curves = Vec::new();
    let mut class: Vec<Option<f64>> = vec![None; tl.faces.len()];
    let mut over: Vec<Option<Frame>> = vec![None; tl.faces.len()];
    for (fi, cl) in class.iter_mut().enumerate() {
        let inert = crate::contact::inert(tl, &fr, fi);
        if ctx.kept(fi) {
            if !inert {
                return Err(SweepError::Envelope(format!(
                    "at t = {t} a face of the tool stops sliding within itself; the general route does not sweep such motions yet"
                )));
            }
            continue;
        }
        if inert {
            if let Some(fr1) = end_rate(tl, m, t, &pose, fi, ctx) {
                let roots = boundary_roots(tl, &fr1, fi);
                let traced = trace_face(tl, &fr1, fi, &roots);
                if !traced.is_empty() {
                    curves.extend(traced.into_iter().map(|mut c| {
                        c.own = Some(fr1);
                        c
                    }));
                    over[fi] = Some(fr1);
                    continue;
                }
            }
            *cl = Some(end_class(tl, m, t, &pose, fi, ctx)?);
            continue;
        }
        let roots = boundary_roots(tl, &fr, fi);
        curves.extend(trace_face(tl, &fr, fi, &roots));
    }
    let pcs: Vec<Piece> = pieces(tl, &fr, &curves)?
        .into_iter()
        .filter(|pc| !on_an_edge(tl, &fr, &curves, pc))
        .collect();
    // the parts chains are made of: the pieces, and the seams the characteristic curve runs
    // along at this instant (a meridian of a ball turned onto the seam: the tracer leaves it to
    // the edge)
    let mut items: Vec<Item> = pcs
        .iter()
        .enumerate()
        .map(|(i, pc)| Item {
            face: pc.face,
            kind: Part::Piece(i),
            sa: pc.sa,
            sb: pc.sb,
            ends: pc.ends,
        })
        .collect();
    for (ei, g) in tl.edges.iter().enumerate() {
        if g.degenerate || g.sides.len() != 1 {
            continue;
        }
        let fi = g.sides[0].0;
        if !bt::is_closed_on_face(&g.edge, &tl.faces[fi].face)
            || !crate::contact::contact_edge(tl, &fr, ei)
        {
            continue;
        }
        let (lo, hi) = (g.t0.min(g.t1), g.t0.max(g.t1));
        // an end at a pole joins across it (the seam's own edge stands for it); an end where the
        // seam meets an ordinary edge of the face (a cylinder's rim) ends there, as a traced
        // piece would
        let end_on = |x: f64| -> (usize, f64, V3) {
            let p = g.point(x);
            let near = |q: V3| norm(sub(q, p)) <= 1e-9 * scale;
            let at_pole = tl
                .edges
                .iter()
                .any(|h| h.degenerate && h.sides.iter().any(|s| s.0 == fi) && near(h.point(h.t0)));
            if !at_pole {
                for (k, h) in tl.edges.iter().enumerate() {
                    if k == ei || h.degenerate || !h.sides.iter().any(|s| s.0 == fi) {
                        continue;
                    }
                    for y in [h.t0, h.t1] {
                        if near(h.point(y)) {
                            return (k, y, p);
                        }
                    }
                }
            }
            (ei, x, p)
        };
        items.push(Item {
            face: fi,
            kind: Part::Seam(ei),
            sa: lo,
            sb: hi,
            ends: [Some(end_on(lo)), Some(end_on(hi))],
        });
    }
    let item_at = |it: &Item, s: f64| -> (V2, V3) {
        match it.kind {
            Part::Piece(i) => {
                let uv = piece_uv(tl, &fr, &curves, &pcs[i], s);
                (uv, tl.faces[it.face].point(uv[0], uv[1]))
            }
            Part::Seam(ei) => {
                let uv = seam_char_uv(tl, &fr, ei, s);
                (uv, tl.faces[it.face].point(uv[0], uv[1]))
            }
        }
    };
    // ends that join: on a seam of the part's own face, or on a pole (degenerate edge)
    let joinable = |it: &Item, end: usize| -> bool {
        match it.ends[end] {
            Some((e, _, _)) => {
                let g = &tl.edges[e];
                g.degenerate || bt::is_closed_on_face(&g.edge, &tl.faces[it.face].face)
            }
            None => false,
        }
    };
    let end_point = |it: &Item, end: usize| -> (V3, V3) {
        // the end and the direction out of the part there
        let s = if end == 0 { it.sa } else { it.sb };
        let h = 1e-4 * (it.sb - it.sa);
        let s_in = if end == 0 { s + h } else { s - h };
        let (pa, pb) = (item_at(it, s).1, item_at(it, s_in).1);
        (pa, unit(sub(pa, pb)))
    };
    // chains
    let n = items.len();
    let mut used = vec![false; n];
    let mut chains: Vec<Chain> = Vec::new();
    // the partner of each part's end: (part, end)
    let mut partner: Vec<[Option<(usize, usize)>; 2]> = vec![[None, None]; n];
    for i in 0..n {
        for ei in 0..2 {
            if partner[i][ei].is_some() || !joinable(&items[i], ei) {
                continue;
            }
            let (p, d) = end_point(&items[i], ei);
            let mut best: Option<(f64, usize, usize)> = None;
            for (j, pj) in partner.iter().enumerate() {
                for (ej, pje) in pj.iter().enumerate() {
                    if (i, ei) == (j, ej)
                        || items[j].face != items[i].face
                        || pje.is_some()
                        || !joinable(&items[j], ej)
                    {
                        continue;
                    }
                    let (q, dq) = end_point(&items[j], ej);
                    // the same point, the curve running on through it
                    if norm(sub(p, q)) > 1e-6 * scale || dot(d, dq) > -0.5 {
                        continue;
                    }
                    let score = norm(sub(p, q)) / scale + (1.0 + dot(d, dq));
                    if best.is_none_or(|b| score < b.0) {
                        best = Some((score, j, ej));
                    }
                }
            }
            if let Some((_, j, ej)) = best {
                partner[i][ei] = Some((j, ej));
                partner[j][ej] = Some((i, ei));
            }
        }
    }
    for start in 0..n {
        if used[start] {
            continue;
        }
        // walk back to an end of the chain (or round a loop)
        let (mut cur, mut entry) = (start, 0usize);
        loop {
            match partner[cur][entry] {
                Some((j, ej)) if j != start => {
                    cur = j;
                    entry = 1 - ej;
                }
                _ => break,
            }
        }
        // `cur` is entered at `entry`: walk forward
        let mut parts = Vec::new();
        let (mut p, mut en) = (cur, entry);
        let mut closed = false;
        loop {
            used[p] = true;
            // entering at end 0 runs the part forward
            parts.push((p, en == 1));
            let out = 1 - en;
            match partner[p][out] {
                Some((j, ej)) => {
                    if used[j] {
                        closed = j == parts[0].0;
                        break;
                    }
                    p = j;
                    en = ej;
                }
                None => break,
            }
        }
        if !closed && items[parts[0].0].ends == [None, None] {
            // a closed curve crossing no seam: one piece, closed on itself
            if let Part::Piece(i) = items[parts[0].0].kind {
                closed = curves[pcs[i].curve].closed;
            }
        }
        // a seam on its own between poles (no piece runs on from it) is the edge's business;
        // one from rim to rim (a cylinder's generator on its seam) is a whole characteristic
        // curve
        if parts.len() == 1
            && matches!(items[parts[0].0].kind, Part::Seam(_))
            && (joinable(&items[parts[0].0], 0) || joinable(&items[parts[0].0], 1))
        {
            continue;
        }
        chains.push(Chain {
            face: items[parts[0].0].face,
            parts,
            closed,
            dense: Vec::new(),
            total: 0.0,
        });
    }
    // dense exact samples along each chain, with arc length (chords with Richardson's
    // correction over pairs of steps: exact to O(h⁴))
    for ch in &mut chains {
        let mut dense: Vec<Dense> = Vec::new();
        for (k, &(pi, rev)) in ch.parts.iter().enumerate() {
            let it = &items[pi];
            // the steps: a piece's vertices (the curve is smooth only between them, and its
            // spans can be of any length, down to the hair between a boundary root and the
            // first grid crossing) with each span halved; a seam's even steps
            let mut ss: Vec<f64> = match it.kind {
                Part::Piece(_) => {
                    let mut v = vec![it.sa];
                    let mut x = it.sa.floor() + 1.0;
                    while x < it.sb - 1e-9 {
                        if x > it.sa + 1e-9 {
                            v.push(x);
                        }
                        x += 1.0;
                    }
                    v.push(it.sb);
                    let mut h = Vec::with_capacity(2 * v.len());
                    for w in v.windows(2) {
                        h.push(w[0]);
                        h.push(0.5 * (w[0] + w[1]));
                    }
                    h.push(it.sb);
                    h
                }
                Part::Seam(_) => (0..=128)
                    .map(|j| it.sa + (it.sb - it.sa) * j as f64 / 128.0)
                    .collect(),
            };
            if rev {
                ss.reverse();
            }
            for (j, &s) in ss.iter().enumerate() {
                if j == 0 && k > 0 {
                    continue;
                }
                dense.push(Dense {
                    part: k,
                    s,
                    p: item_at(it, s).1,
                    len: 0.0,
                });
            }
        }
        // a closed chain: its last sample is its first
        let mut i = 0;
        while i + 2 < dense.len() {
            let (a, m, b) = (dense[i].p, dense[i + 1].p, dense[i + 2].p);
            let (h1, h2) = (norm(sub(m, a)), norm(sub(b, m)));
            let l = ((4.0 * (h1 + h2) - norm(sub(b, a))) / 3.0).max(h1.max(h2));
            dense[i + 1].len = dense[i].len + l * h1 / (h1 + h2).max(1e-300);
            dense[i + 2].len = dense[i].len + l;
            i += 2;
        }
        if dense.len().is_multiple_of(2) {
            return Err(SweepError::Construction(
                "a characteristic chain was sampled unevenly".into(),
            ));
        }
        ch.total = dense[dense.len() - 1].len;
        ch.dense = dense;
    }
    for ch in &chains {
        if !ch.closed {
            let first = &items[ch.parts[0].0];
            let last = &items[ch.parts[ch.parts.len() - 1].0];
            let e0 = if ch.parts[0].1 {
                first.ends[1]
            } else {
                first.ends[0]
            };
            let e1 = if ch.parts[ch.parts.len() - 1].1 {
                last.ends[0]
            } else {
                last.ends[1]
            };
            if e0.is_none() || e1.is_none() {
                return Err(SweepError::Envelope(format!(
                    "at t = {t} characteristic curves cross inside a face (a saddle); the general route does not sweep that yet"
                )));
            }
        }
    }
    if debug() {
        for (i, pc) in items.iter().enumerate() {
            eprintln!(
                "general t {t}: part {i} {:?} face {} s {}..{} ends {:?} partner {:?}",
                pc.kind,
                pc.face,
                pc.sa,
                pc.sb,
                pc.ends.map(|e| e.map(|x| (x.0, x.2))),
                partner[i]
            );
        }
        for ch in &chains {
            eprintln!(
                "general t {t}: chain face {} closed {} parts {:?} length {}",
                ch.face, ch.closed, ch.parts, ch.total
            );
        }
    }
    let mut a = Analysis {
        t,
        pose,
        tw,
        fr,
        curves,
        pieces: pcs,
        items,
        chains,
        sources: Vec::new(),
        class,
        over,
    };
    a.sources = sources(tl, &a, ctx)?;
    Ok(a)
}

/// The class of face `fi`, which slides within itself at `t`: only at an end of the range, where
/// the motion turns a face into its own plane (a box carried round an arc, whose sides lie along
/// the path where it starts and ends) is that allowed. There the face's contact function
/// vanishes, and just inside the range it is `±δ` times that of the twist's rate of change
/// (`ξ(t₀ + δ) = ξ(t₀) + δ ξ̇(t₀)`, in the tool's frame): the face must lie wholly on one side of
/// it, with no characteristic curve, and is classed by its sign.
/// The frame of the twist's rate at an end instant, turned to point into the range: just inside
/// the end, a face that slides within itself at the end has the contact function `±δ` times that
/// frame's, so its characteristic curves there are the limit of the face's curves from inside.
/// `None` away from the ends, or where the rate does not move the face off itself either.
fn end_rate(
    tl: &Tool,
    m: &dyn RigidMotion,
    t: f64,
    pose: &Pose,
    fi: usize,
    ctx: &Ctx,
) -> Option<Frame> {
    let inward = if t == ctx.t0 {
        1.0
    } else if t == ctx.t1 {
        -1.0
    } else {
        return None;
    };
    let d = m.twist_d1(t).in_body(pose);
    let fr1 = frame_of_twist(mul(d.w, inward), mul(d.v, inward), tl.scale).ok()?;
    if crate::contact::inert(tl, &fr1, fi) {
        return None;
    }
    Some(fr1)
}

fn end_class(
    tl: &Tool,
    m: &dyn RigidMotion,
    t: f64,
    pose: &Pose,
    fi: usize,
    ctx: &Ctx,
) -> Result<f64> {
    let refuse = || {
        SweepError::Envelope(format!(
            "at t = {t} a face of the tool slides within itself; the general route sweeps such faces only where they do so throughout, or at an end of the motion with all of the face on one side"
        ))
    };
    let inward = if t == ctx.t0 {
        1.0
    } else if t == ctx.t1 {
        -1.0
    } else {
        return Err(refuse());
    };
    let d = m.twist_d1(t).in_body(pose);
    let fr1 = frame_of_twist(mul(d.w, inward), mul(d.v, inward), tl.scale).map_err(|_| refuse())?;
    if crate::contact::inert(tl, &fr1, fi)
        || !boundary_roots(tl, &fr1, fi).is_empty()
        || !trace_face(tl, &fr1, fi, &[]).is_empty()
    {
        return Err(refuse());
    }
    let f = &tl.faces[fi];
    let mut sign = 0.0;
    for uv in crate::occlusion::interior_points(&f.face, 3)? {
        let g = contact_gn(f, &fr1, uv[0], uv[1]);
        if !g.is_finite() || g == 0.0 || (sign != 0.0 && g.signum() != sign) {
            return Err(refuse());
        }
        sign = g.signum();
    }
    if sign == 0.0 {
        return Err(refuse());
    }
    Ok(sign)
}

fn chain_end(a: &Analysis, ch: &Chain, end: usize) -> Option<(usize, f64, V3)> {
    let (pi, rev) = if end == 0 {
        ch.parts[0]
    } else {
        ch.parts[ch.parts.len() - 1]
    };
    let it = &a.items[pi];
    let k = if (end == 0) != rev { 0 } else { 1 };
    it.ends[k]
}

/// The sheets at an instant: open chains whole, closed chains in two halves (cut where they reach
/// furthest along `cut_dir`, set later; here the closed ones get a placeholder cut at 0), and the
/// silhouette ranges of sharp edges.
fn sources(tl: &Tool, a: &Analysis, ctx: &Ctx) -> Result<Vec<(Key, Source)>> {
    let mut out = Vec::new();
    for (ci, ch) in a.chains.iter().enumerate() {
        if ch.closed {
            out.push((
                Key::Char {
                    face: ch.face,
                    ends: [EndKey::Cut, EndKey::Cut],
                },
                Source::Chain {
                    chain: ci,
                    l0: 0.0,
                    l1: 0.5 * ch.total,
                },
            ));
            out.push((
                Key::Char {
                    face: ch.face,
                    ends: [EndKey::Cut, EndKey::Cut],
                },
                Source::Chain {
                    chain: ci,
                    l0: 0.5 * ch.total,
                    l1: ch.total,
                },
            ));
            continue;
        }
        let e0 = chain_end(a, ch, 0).map(|e| e.0).unwrap_or(usize::MAX);
        let e1 = chain_end(a, ch, 1).map(|e| e.0).unwrap_or(usize::MAX);
        let mut ends = [EndKey::Edge(e0), EndKey::Edge(e1)];
        ends.sort();
        out.push((
            Key::Char {
                face: ch.face,
                ends,
            },
            Source::Chain {
                chain: ci,
                l0: 0.0,
                l1: ch.total,
            },
        ));
    }
    // silhouette ranges of sharp edges: between a leading and a trailing face
    for (ei, g) in tl.edges.iter().enumerate() {
        // an edge of a face kept in its own plane moves in that plane: it bounds the face's
        // swept region, it is no sheet
        if g.degenerate || g.smooth || g.sides.len() != 2 || g.sides.iter().any(|s| ctx.kept(s.0)) {
            continue;
        }
        let (lo, hi) = (g.t0.min(g.t1), g.t0.max(g.t1));
        let closed = edge_closed(tl, ei);
        // cuts: where chains end on the edge
        let mut cuts: Vec<f64> = Vec::new();
        for ch in &a.chains {
            if ch.closed {
                continue;
            }
            for end in 0..2 {
                if let Some((e, p, _)) = chain_end(a, ch, end) {
                    if e == ei {
                        cuts.push(p);
                    }
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup_by(|x, y| (*x - *y).abs() <= 1e-12 * (hi - lo));
        let mut bounds = vec![(lo, EndKey::Vertex(ei, 0))];
        for c in &cuts {
            if *c > lo + 1e-12 * (hi - lo) && *c < hi - 1e-12 * (hi - lo) {
                bounds.push((*c, EndKey::Edge(ei)));
            }
        }
        bounds.push((hi, EndKey::Vertex(ei, 1)));
        // a side along which `g ≡ 0` (its characteristic set runs along the edge) leads or
        // trails as `g` does just inside it: the sign of `g`'s derivative into the face
        let on_side: Vec<bool> = g
            .sides
            .iter()
            .map(|(fi, _)| crate::contact::contact_side(tl, a.frame_of(*fi), ei, *fi))
            .collect();
        let lead = |k: usize, t: f64| -> f64 {
            let (fi, pc) = (g.sides[k].0, &g.sides[k].1);
            if let Some(s) = a.class[fi] {
                return s;
            }
            let f = &tl.faces[fi];
            let fr = a.frame_of(fi);
            let uv = uv_on(pc, t);
            if !on_side[k] {
                return contact_gn(f, fr, uv[0], uv[1]);
            }
            let h = 1e-6 * (hi - lo);
            let tan = sub2(uv_on(pc, (t + h).min(hi)), uv_on(pc, (t - h).max(lo)));
            let perp = [-tan[1], tan[0]];
            let (_, dg, _) = crate::contact::contact_g(f, fr, uv[0], uv[1]);
            let [u0, u1, v0, v1] = f.ub;
            let step = 1e-6 * (u1 - u0).abs().max((v1 - v0).abs()) / norm2(perp).max(1e-300);
            let inward = if f.inside(uv[0] + step * perp[0], uv[1] + step * perp[1]) {
                1.0
            } else {
                -1.0
            };
            inward * (dg[0] * perp[0] + dg[1] * perp[1])
        };
        let mut ranges: Vec<(f64, EndKey, f64, EndKey, usize)> = Vec::new();
        for w in bounds.windows(2) {
            let mid = 0.5 * (w[0].0 + w[1].0);
            let (fa, fb) = (&g.sides[0].0, &g.sides[1].0);
            let (ga, gb) = (lead(0, mid), lead(1, mid));
            if ga.is_nan() || gb.is_nan() {
                return Err(SweepError::Construction(
                    "the contact function is undefined on a sharp edge".into(),
                ));
            }
            if (ga > 0.0) != (gb > 0.0) {
                let front = if ga > 0.0 { *fa } else { *fb };
                ranges.push((w[0].0, w[0].1, w[1].0, w[1].1, front));
            }
        }
        // round a closed edge whose closing vertex is no corner, the last range runs on into the
        // first
        if closed && ranges.len() >= 2 && !edge_vertex_shared_sharply(tl, ei) {
            let first = ranges[0];
            let last = ranges[ranges.len() - 1];
            if matches!(first.1, EndKey::Vertex(_, 0))
                && matches!(last.3, EndKey::Vertex(_, 1))
                && first.4 == last.4
            {
                ranges.pop();
                ranges[0] = (last.0 - (hi - lo), last.1, first.2, first.3, first.4);
            }
        }
        if closed && ranges.len() == 1 && !edge_vertex_shared_sharply(tl, ei) {
            // a closed edge cut once (or not at all) whose range starts and ends at its closing
            // vertex: no cut there
            let r = ranges[0];
            if matches!(r.1, EndKey::Vertex(_, 0)) && matches!(r.3, EndKey::Vertex(_, 1)) {
                return Err(SweepError::Envelope(
                    "a whole closed sharp edge parts the leading side from the trailing; the general route does not sweep that yet".into(),
                ));
            }
        }
        for (a0, k0, a1, k1, front) in ranges {
            let mut ends = [k0, k1];
            ends.sort();
            out.push((
                Key::Edge { edge: ei, ends },
                Source::Edge {
                    edge: ei,
                    a: a0,
                    b: a1,
                    front,
                },
            ));
        }
    }
    Ok(out)
}

impl Analysis {
    /// The frame whose characteristic curves split face `fi` at this instant.
    fn frame_of(&self, fi: usize) -> &Frame {
        self.over[fi].as_ref().unwrap_or(&self.fr)
    }

    /// The exact point of chain `ci` at arc length `l` (wrapping round a closed chain): its uv,
    /// point, and the face's unit outward normal there.
    fn chain_point(&self, tl: &Tool, ci: usize, l: f64) -> (V2, V3, V3) {
        let ch = &self.chains[ci];
        let l = if ch.closed {
            l.rem_euclid(ch.total)
        } else {
            l.clamp(0.0, ch.total)
        };
        let d = &ch.dense;
        // pair (2k, 2k+1, 2k+2) holding l
        let np = (d.len() - 1) / 2;
        let mut k = d.partition_point(|x| x.len <= l).saturating_sub(1) / 2;
        k = k.min(np - 1);
        let (a, m, b) = (&d[2 * k], &d[2 * k + 1], &d[2 * k + 2]);
        // the arc length over the pair as a quadratic in the curve's own parameter (evenly
        // spaced in the pair, so well conditioned however short the pair), solved for `l`
        let s = {
            let (x0, x1, x2) = (a.len, m.len, b.len);
            let c1 = 4.0 * x1 - 3.0 * x0 - x2;
            let c2 = 2.0 * x2 + 2.0 * x0 - 4.0 * x1;
            let len = |w: f64| x0 + w * (c1 + w * c2);
            let target = l.clamp(x0.min(x2), x0.max(x2));
            let w = if (x2 - x0).abs() <= 1e-15 * tl.scale {
                0.5
            } else {
                // Newton from the linear guess, kept in the pair by bisection
                let (mut lo, mut hi) = (0.0f64, 1.0f64);
                let mut w = (target - x0) / (x2 - x0);
                for _ in 0..60 {
                    let r = len(w) - target;
                    if r < 0.0 {
                        lo = w;
                    } else {
                        hi = w;
                    }
                    let dl = c1 + 2.0 * c2 * w;
                    let mut wn = if dl > 0.0 {
                        w - r / dl
                    } else {
                        0.5 * (lo + hi)
                    };
                    if !(wn > lo && wn < hi) {
                        wn = 0.5 * (lo + hi);
                    }
                    if (wn - w).abs() <= 1e-16 {
                        w = wn;
                        break;
                    }
                    w = wn;
                }
                w
            };
            a.s + (b.s - a.s) * w
        };
        // the pair's middle is always inside one part (its ends may be shared with the next)
        let (pi, _) = ch.parts[m.part];
        let f = &tl.faces[ch.face];
        let (uv, p) = match self.items[pi].kind {
            Part::Piece(i) => {
                let uv = piece_uv(tl, &self.fr, &self.curves, &self.pieces[i], s);
                (uv, f.point(uv[0], uv[1]))
            }
            Part::Seam(ei) => {
                let uv = seam_char_uv(tl, &self.fr, ei, s);
                (uv, f.point(uv[0], uv[1]))
            }
        };
        (uv, p, unit(f.normal(uv[0], uv[1])))
    }

    fn source_ends(&self, tl: &Tool, si: usize) -> (V3, V3, V3) {
        match &self.sources[si].1 {
            Source::Chain { chain, l0, l1 } => (
                self.chain_point(tl, *chain, *l0).1,
                self.chain_point(tl, *chain, 0.5 * (l0 + l1)).1,
                self.chain_point(tl, *chain, *l1).1,
            ),
            Source::Edge { edge, a, b, .. } => (
                edge_at(tl, *edge, *a),
                edge_at(tl, *edge, 0.5 * (a + b)),
                edge_at(tl, *edge, *b),
            ),
        }
    }

    /// Samples at `ŝ = i / (2m)` along source `si` (reversed when `rev`).
    fn sample(&self, tl: &Tool, si: usize, m: usize, rev: bool) -> Sampled {
        let n = 2 * m;
        let mut pts = Vec::with_capacity(n + 1);
        let mut nrm = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let w = if rev {
                1.0 - i as f64 / n as f64
            } else {
                i as f64 / n as f64
            };
            match &self.sources[si].1 {
                Source::Chain { chain, l0, l1 } => {
                    let (_, p, nn) = self.chain_point(tl, *chain, l0 + (l1 - l0) * w);
                    pts.push(p);
                    nrm.push(nn);
                }
                Source::Edge { edge, a, b, .. } => {
                    let x = a + (b - a) * w;
                    let p = edge_at(tl, *edge, x);
                    let h = 1e-6 * (b - a).abs().max(1e-300);
                    let tg = sub(edge_at(tl, *edge, x + h), edge_at(tl, *edge, x - h));
                    let vel = self.tw.velocity(p);
                    pts.push(p);
                    nrm.push(unit(cross(tg, vel)));
                }
            }
        }
        Sampled { pts, nrm }
    }

    /// +1 when the leading region is on the left of source `si` run forward (seen from outside),
    /// −1 when on its right.
    fn sign(&self, tl: &Tool, si: usize) -> Result<f64> {
        match &self.sources[si].1 {
            Source::Chain { chain, l0, l1 } => {
                let ch = &self.chains[*chain];
                let f = &tl.faces[ch.face];
                let lm = 0.5 * (l0 + l1);
                let h = 1e-4 * (l1 - l0);
                let (uv, p, n) = self.chain_point(tl, *chain, lm);
                let tg = sub(
                    self.chain_point(tl, *chain, lm + h).1,
                    self.chain_point(tl, *chain, lm - h).1,
                );
                let (_, dg, _) = contact_g(f, self.frame_of(ch.face), uv[0], uv[1]);
                let (_, su, sv) = f.d1(uv[0], uv[1]);
                // the surface gradient of g: J (JᵀJ)⁻¹ ∇g
                let (e, ff, gg) = (dot(su, su), dot(su, sv), dot(sv, sv));
                let det = e * gg - ff * ff;
                let a = (gg * dg[0] - ff * dg[1]) / det;
                let b = (e * dg[1] - ff * dg[0]) / det;
                let grad = add(mul(su, a), mul(sv, b));
                let left = cross(n, tg);
                let s = dot(left, grad);
                let _ = p;
                if !s.is_finite() || s == 0.0 {
                    return Err(SweepError::Construction(
                        "the side a characteristic curve leads on could not be told".into(),
                    ));
                }
                Ok(s.signum())
            }
            Source::Edge { edge, a, b, front } => {
                let g = &tl.edges[*edge];
                let pc = &g
                    .sides
                    .iter()
                    .find(|(fi, _)| fi == front)
                    .ok_or_else(|| SweepError::Construction("silhouette edge".into()))?
                    .1;
                let f = &tl.faces[*front];
                let am = 0.5 * (a + b);
                let (lo, hi) = (g.t0.min(g.t1), g.t0.max(g.t1));
                let am = if am < lo || am > hi {
                    lo + (am - lo).rem_euclid(hi - lo)
                } else {
                    am
                };
                let (uv, duv) = uv_d1(pc, am);
                let (_, su, sv) = f.d1(uv[0], uv[1]);
                let tg = add(mul(su, duv[0]), mul(sv, duv[1]));
                let n = unit(f.normal(uv[0], uv[1]));
                let lu = norm2(duv).max(1e-300);
                let nuv = [-duv[1] / lu, duv[0] / lu];
                let span = (f.ub[1] - f.ub[0]).abs().max((f.ub[3] - f.ub[2]).abs());
                let eps = 1e-5 * span;
                let plus = add2(uv, mul2(nuv, eps));
                let minus = add2(uv, mul2(nuv, -eps));
                let (ip, im) = (f.inside(plus[0], plus[1]), f.inside(minus[0], minus[1]));
                let side = match (ip, im) {
                    (true, false) => 1.0,
                    (false, true) => -1.0,
                    _ => return Err(SweepError::Construction(
                        "the side of a silhouette edge its leading face lies on could not be told"
                            .into(),
                    )),
                };
                let din = mul(add(mul(su, nuv[0]), mul(sv, nuv[1])), side);
                let s = dot(cross(n, tg), din);
                if !s.is_finite() || s == 0.0 {
                    return Err(SweepError::Construction(
                        "the side of a silhouette edge its leading face lies on could not be told"
                            .into(),
                    ));
                }
                Ok(s.signum())
            }
        }
    }
}

/// The circulation of `A` (the vector potential of the instant's velocity field, about `c0`)
/// along a sampled section, by Simpson's rule on the interpolating cubic's Gauss points.
///
/// When faces slide within their own planes throughout (all square to `plane_n`, the motion
/// planar: `ω ∥ n`, `v ⊥ n`), the leading region is bounded also by stretches of their edges, which
/// are no sections. The potential is then taken as `A = ψ n`, `ψ = −(ω·n)|q⊥|²/2 − (v × n)·q`
/// (`∇ψ × n = ω × q + v`): it is square to those planes, so the stretches add nothing.
fn circulation(tw: &Twist, c0: V3, pts: &[V3], plane_n: Option<V3>) -> Result<f64> {
    let pot = |p: V3| potential(tw, c0, plane_n, p);
    let n = pts.len() - 1;
    let par: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
    let c = interp3(pts, &par)?;
    // Gauss–Legendre, 4 points per sample step
    let gx = [
        -0.861_136_311_594_052_6,
        -0.339_981_043_584_856_3,
        0.339_981_043_584_856_3,
        0.861_136_311_594_052_6,
    ];
    let gw = [
        0.347_854_845_137_453_9,
        0.652_145_154_862_546_1,
        0.652_145_154_862_546_1,
        0.347_854_845_137_453_9,
    ];
    let mut sum = 0.0;
    for i in 0..n {
        let (a, b) = (par[i], par[i + 1]);
        for k in 0..4 {
            let x = 0.5 * (a + b) + 0.5 * (b - a) * gx[k];
            let d = c.d1(x).map_err(cons("section"))?;
            let p = from_pnt(&d.p);
            sum += 0.5 * (b - a) * gw[k] * dot(pot(p), from_vec(&d.d1));
        }
    }
    Ok(sum)
}

/// Intervals whose error is above this fraction of the tolerance are halved along with those
/// above it (see the refinement in [`general_solid`]).
const REFINE_ALONG: f64 = 0.5;

/// The vector potential `A` of the instant's velocity field at `p` (see [`circulation`]).
fn potential(tw: &Twist, c0: V3, plane_n: Option<V3>, p: V3) -> V3 {
    let w = tw.w;
    let v = add(tw.v, cross(tw.w, c0));
    let q = sub(p, c0);
    match plane_n {
        Some(n) => {
            let qp = sub(q, mul(n, dot(q, n)));
            let psi = -0.5 * dot(w, n) * dot(qp, qp) - dot(cross(v, n), q);
            mul(n, psi)
        }
        None => add(
            mul(cross(v, q), 0.5),
            mul(sub(mul(q, dot(w, q)), mul(w, dot(q, q))), 1.0 / 3.0),
        ),
    }
}

/// The circulation of `A` along the stretches of edges where a leading face meets a face kept
/// on its curved surface ([`Ctx::round`]). Those stretches bound the leading region too but are
/// no sections (the edge moves within the kept surface: it sweeps no sheet), and no potential
/// is square to a curved surface as `A = ψ n` is to a plane, so they are integrated here, each
/// taken with the leading face on its left (about the face's outward normal), on the exact edge
/// (its parameter curve on the leading face) by Gauss–Legendre. The kept face itself carries no
/// normal velocity and adds nothing.
fn kept_edges_circulation(tl: &Tool, a: &Analysis, c0: V3, ctx: &Ctx) -> Result<f64> {
    const GX: [f64; 4] = [
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const GW: [f64; 4] = [
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    let mut sum = 0.0;
    for g in &tl.edges {
        if g.degenerate || g.sides.len() != 2 {
            continue;
        }
        let (r0, r1) = (
            ctx.round[g.sides[0].0].is_some(),
            ctx.round[g.sides[1].0].is_some(),
        );
        if r0 == r1 {
            continue;
        }
        let (fi, pc) = if r0 {
            (g.sides[1].0, &g.sides[1].1)
        } else {
            (g.sides[0].0, &g.sides[0].1)
        };
        if ctx.flat[fi] {
            continue;
        }
        let f = &tl.faces[fi];
        let lead = |t: f64| -> f64 {
            if let Some(s) = a.class[fi] {
                return s;
            }
            let uv = uv_on(pc, t);
            contact_gn(f, a.frame_of(fi), uv[0], uv[1])
        };
        let (lo, hi) = (g.t0.min(g.t1), g.t0.max(g.t1));
        // the stretches where the face leads: between the sign changes, solved by bisection
        let n = 64;
        let ts: Vec<f64> = (0..=n)
            .map(|i| lo + (hi - lo) * i as f64 / n as f64)
            .collect();
        let gs: Vec<f64> = ts.iter().map(|&t| lead(t)).collect();
        if gs.iter().any(|x| x.is_nan()) {
            return Err(SweepError::Construction(
                "the contact function is undefined on an edge of a kept face".into(),
            ));
        }
        let mut cuts = vec![lo];
        for i in 0..n {
            if (gs[i] > 0.0) != (gs[i + 1] > 0.0) {
                let (mut x, mut y, gx) = (ts[i], ts[i + 1], gs[i] > 0.0);
                for _ in 0..80 {
                    let m = 0.5 * (x + y);
                    if (lead(m) > 0.0) == gx {
                        x = m;
                    } else {
                        y = m;
                    }
                }
                cuts.push(0.5 * (x + y));
            }
        }
        cuts.push(hi);
        let eps = 1e-6 * ((f.ub[1] - f.ub[0]).abs() + (f.ub[3] - f.ub[2]).abs());
        for w in cuts.windows(2) {
            let (ta, tb) = (w[0], w[1]);
            if tb <= ta || lead(0.5 * (ta + tb)) <= 0.0 {
                continue;
            }
            // the leading face on the left of the edge's direction
            let tm = 0.5 * (ta + tb);
            let (uv, duv) = uv_d1(pc, tm);
            let (_, su, sv) = f.d1(uv[0], uv[1]);
            let dl = add(mul(su, duv[0]), mul(sv, duv[1]));
            let left = [-duv[1], duv[0]];
            let ln = norm2(left);
            let side = if f.inside(uv[0] + eps * left[0] / ln, uv[1] + eps * left[1] / ln) {
                1.0
            } else {
                -1.0
            };
            let d_in = mul(add(mul(su, left[0]), mul(sv, left[1])), side);
            let sigma = dot(cross(f.normal(uv[0], uv[1]), dl), d_in).signum();
            // A · dp over [ta, tb]
            let panels = 16;
            let h = (tb - ta) / panels as f64;
            let mut acc = 0.0;
            for i in 0..panels {
                let c = ta + h * (i as f64 + 0.5);
                for k in 0..4 {
                    for sgn in [-1.0, 1.0] {
                        let t = c + sgn * 0.5 * h * GX[k];
                        let (uv, duv) = uv_d1(pc, t);
                        let (p, su, sv) = f.d1(uv[0], uv[1]);
                        let dp = add(mul(su, duv[0]), mul(sv, duv[1]));
                        acc += GW[k] * dot(potential(&a.tw, c0, ctx.plane_n, p), dp);
                    }
                }
            }
            sum += sigma * 0.5 * h * acc;
        }
    }
    Ok(sum)
}

fn interp3(pts: &[V3], par: &[f64]) -> Result<BSplineCurve> {
    let r = Interpolator::<3>::with_parameters(pts, par, false, 1e-15)
        .ok()
        .and_then(|mut it| {
            it.perform().ok()?;
            it.result().cloned()
        })
        .ok_or_else(|| SweepError::Construction("a sheet's section".into()))?;
    BSplineCurve::new(
        r.poles.iter().map(|p| Pnt::new(p[0], p[1], p[2])).collect(),
        r.knots.clone(),
        r.mults.clone(),
        r.degree,
        false,
    )
    .map_err(cons("a sheet's section"))
}

/// The tensor-product cubic through `rows[j][i]` (row `j` at `ts[j]`, point `i` at `i / n`):
/// `u` along the sections, `v` in time.
fn sheet_surface(rows: &[Vec<V3>], ts: &[f64]) -> Result<BSplineSurface> {
    let n = rows[0].len() - 1;
    let par: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
    let mut row_poles: Vec<Vec<V3>> = Vec::with_capacity(rows.len());
    let mut uk: Option<(Vec<f64>, Vec<i32>, i32)> = None;
    for r in rows {
        let res = Interpolator::<3>::with_parameters(r, &par, false, 1e-15)
            .ok()
            .and_then(|mut it| {
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| SweepError::Construction("a sheet's section".into()))?;
        match &uk {
            None => uk = Some((res.knots.clone(), res.mults.clone(), res.degree)),
            Some((k, m, d)) => {
                if *k != res.knots || *m != res.mults || *d != res.degree {
                    return Err(SweepError::Construction(
                        "a sheet's sections were interpolated on different knots".into(),
                    ));
                }
            }
        }
        row_poles.push(res.poles);
    }
    let (uknots, umults, udeg) = uk.unwrap();
    let nu = row_poles[0].len();
    let mut cols: Vec<Vec<V3>> = Vec::with_capacity(nu);
    let mut vk: Option<(Vec<f64>, Vec<i32>, i32)> = None;
    for i in 0..nu {
        let col: Vec<V3> = row_poles.iter().map(|r| r[i]).collect();
        let res = Interpolator::<3>::with_parameters(&col, ts, false, 1e-15)
            .ok()
            .and_then(|mut it| {
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| SweepError::Construction("a sheet across time".into()))?;
        if vk.is_none() {
            vk = Some((res.knots.clone(), res.mults.clone(), res.degree));
        }
        cols.push(res.poles);
    }
    let (vknots, vmults, vdeg) = vk.unwrap();
    let nv = cols[0].len();
    let mut poles = Vec::with_capacity(nu * nv);
    for col in &cols {
        for p in col {
            poles.push(Pnt::new(p[0], p[1], p[2]));
        }
    }
    BSplineSurface::new(
        &poles, nv, &uknots, &vknots, &umults, &vmults, udeg, vdeg, false, false,
    )
    .map_err(cons("a sheet"))
}

/// One sheet followed through the motion: the source index at each section, and whether it is
/// run backwards there.
#[derive(Clone)]
struct Track {
    key: Key,
    at: Vec<(usize, bool)>,
    /// Half-steps along it.
    m: usize,
    sign: f64,
}

/// A closed chain's cut: the point furthest along `dir` (refined between the dense samples).
fn closed_cut(tl: &Tool, a: &Analysis, ci: usize, dir: V3) -> Result<f64> {
    let ch = &a.chains[ci];
    let d = &ch.dense;
    let mut best = 0usize;
    for i in 0..d.len() - 1 {
        if dot(d[i].p, dir) > dot(d[best].p, dir) {
            best = i;
        }
    }
    // golden section on the exact curve over the neighbouring steps
    // the furthest sample's neighbours bracket the furthest point (the samples crowd where a
    // piece runs into a pole, so no fixed width would do)
    let last = d.len() - 1; // the sample that closes the chain onto its first
    let lo = if best == 0 {
        d[last - 1].len - ch.total
    } else {
        d[best - 1].len
    };
    let hi = d[best + 1].len;
    let (mut lo, mut hi) = (lo, hi);
    let gr = 0.618_033_988_749_894_9;
    let f = |l: f64| dot(a.chain_point(tl, ci, l).1, dir);
    for _ in 0..80 {
        let x = hi - gr * (hi - lo);
        let y = lo + gr * (hi - lo);
        if f(x) > f(y) {
            hi = y;
        } else {
            lo = x;
        }
    }
    let l = 0.5 * (lo + hi);
    // the furthest point must stand out, or the cut is not steady from instant to instant
    let spread = f(l) - f(l + 0.25 * ch.total).max(f(l - 0.25 * ch.total));
    if spread <= 1e-3 * tl.scale {
        return Err(SweepError::Envelope(
            "a closed characteristic curve has no point that stays furthest along any one direction; the general route cannot cut it steadily".into(),
        ));
    }
    Ok(l)
}

/// The instants of `stops` ([`RigidMotion::stops`]: the motion stops turning there) at which
/// the sweep of `tl` must be cut: those where a face that does not keep to its own plane
/// throughout (see [`Ctx`]) slides within itself, as a flat side lying along the path does. Such
/// a face changes from trailing to leading there, which the general route sweeps only at an end
/// of its range; a tool with no such face (a mill whose sides are round) is swept through the
/// stop in one piece.
pub(crate) fn stops_to_cut(
    tl: &Tool,
    m: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    stops: &[f64],
) -> Result<Vec<f64>> {
    if stops.is_empty() {
        return Ok(Vec::new());
    }
    let ctx = flat_faces(tl, m, t0, t1)?;
    let mut out = Vec::new();
    for &t in stops {
        let (_, _, fr) = instant(m, t, tl.scale)?;
        if (0..tl.faces.len()).any(|fi| !ctx.kept(fi) && crate::contact::inert(tl, &fr, fi)) {
            out.push(t);
        }
    }
    Ok(out)
}

/// The faces the motion keeps in their own planes from start to end (sliding within themselves
/// at the start, the middle and the end; every node checks it again): they must be flat and
/// square to one direction.
fn flat_faces(tl: &Tool, m: &dyn RigidMotion, t0: f64, t1: f64) -> Result<Ctx> {
    let frs: Vec<Frame> = [t0, 0.5 * (t0 + t1), t1]
        .iter()
        .map(|&t| instant(m, t, tl.scale).map(|x| x.2))
        .collect::<Result<_>>()?;
    let mut flat: Vec<bool> = (0..tl.faces.len())
        .map(|fi| frs.iter().all(|fr| crate::contact::inert(tl, fr, fi)))
        .collect();
    // curved faces kept on their surfaces, known from the surface and the motion's fixed line
    let mut round: Vec<Option<crate::band::Elem>> = vec![None; tl.faces.len()];
    if let Some(fa) = m.fixed_axis() {
        for (fi, f) in tl.faces.iter().enumerate() {
            if !flat[fi] {
                continue;
            }
            if let Some(el) = crate::band::Elem::of_face(&f.face) {
                if el.kept_by(&fa.axis, fa.slides, tl.scale) {
                    round[fi] = Some(el);
                    flat[fi] = false;
                }
            }
        }
    }
    let mut plane_n: Option<V3> = None;
    for (fi, _) in flat.iter().enumerate().filter(|x| *x.1) {
        let f = &tl.faces[fi];
        let pts = crate::occlusion::interior_points(&f.face, 3)?;
        let n0 = unit(f.normal(pts[0][0], pts[0][1]));
        let p0 = f.point(pts[0][0], pts[0][1]);
        let [u0, u1, v0, v1] = f.ub;
        for i in 0..=4 {
            for j in 0..=4 {
                let (u, v) = (
                    u0 + (u1 - u0) * i as f64 / 4.0,
                    v0 + (v1 - v0) * j as f64 / 4.0,
                );
                let (p, n) = (f.point(u, v), unit(f.normal(u, v)));
                if norm(sub(n, n0)) > 1e-10 || dot(sub(p, p0), n0).abs() > 1e-9 * tl.scale {
                    return Err(SweepError::Envelope(
                        "a face of the tool that slides within itself throughout the motion is neither flat nor a surface the motion is known to keep (a cylinder about the line a screw turns about); such faces are not swept yet".into(),
                    ));
                }
            }
        }
        match plane_n {
            None => plane_n = Some(n0),
            Some(n) => {
                if norm(cross(n, n0)) > 1e-10 {
                    return Err(SweepError::Envelope(
                        "faces of the tool slide within planes that are not parallel; the general route does not sweep such motions yet".into(),
                    ));
                }
            }
        }
    }
    Ok(Ctx {
        flat,
        plane_n,
        round,
        t0,
        t1,
    })
}

/// The planar regions the flat faces of `ctx` sweep: each bounded by the free edges the other
/// faces leave in its plane (the caps' edges at the start and the end, and the sheets' ends,
/// which are the paths of the points where the face's boundary changes from trailing to
/// leading). Loops inside others are holes.
fn swept_kept_faces(
    tl: &Tool,
    ctx: &Ctx,
    pose0: &Pose,
    faces: &[Shape],
    tol: f64,
) -> Result<(Vec<Shape>, f64)> {
    let scale = tl.scale;
    // the planes, in the world, at the start (the motion keeps them)
    let mut planes: Vec<(V3, V3)> = Vec::new();
    for (fi, _) in ctx.flat.iter().enumerate().filter(|x| *x.1) {
        let f = &tl.faces[fi];
        let uv = crate::occlusion::interior_points(&f.face, 1)?[0];
        let p = pose0.apply(f.point(uv[0], uv[1]));
        let n = pose0.rotate(unit(f.normal(uv[0], uv[1])));
        if !planes
            .iter()
            .any(|(q, m)| norm(cross(*m, n)) <= 1e-10 && dot(sub(p, *q), *m).abs() <= 1e-9 * scale)
        {
            planes.push((p, n));
        }
    }
    // the curved surfaces, in the world (the motion keeps them), each once, with the kept face's
    // orientation against the surface's own normal
    let mut elems: Vec<(crate::band::Elem, f64)> = Vec::new();
    for (fi, el) in ctx.round.iter().enumerate() {
        let Some(el) = el else { continue };
        let f = &tl.faces[fi];
        let w = el.transformed(&pose0.trsf());
        let pts: Vec<V3> = crate::occlusion::interior_points(&f.face, 3)?
            .iter()
            .map(|uv| pose0.apply(f.point(uv[0], uv[1])))
            .collect();
        if !elems
            .iter()
            .any(|(e, _)| pts.iter().all(|p| e.holds(*p, 1e-9 * scale)))
        {
            elems.push((w, f.sign()));
        }
    }
    regions_on(faces, &planes, &elems, tol, FIT * scale, scale)
}

/// The planar faces that close `faces`: the edges they leave free (after sewing them with `tol`)
/// must all lie in `planes`, each plane's forming the loops of its regions.
pub(crate) fn regions_in_planes(
    faces: &[Shape],
    planes: &[(V3, V3)],
    tol: f64,
    scale: f64,
) -> Result<Vec<Shape>> {
    regions_on(faces, planes, &[], tol, FIT * scale, scale).map(|r| r.0)
}

/// [`regions_in_planes`] with the kept curved surfaces `elems` too (each with the orientation
/// its faces take against the surface's own normal): the free edges on each bound its region
/// there ([`crate::band::band_faces`]). Also the largest tolerance those regions took.
fn regions_on(
    faces: &[Shape],
    planes: &[(V3, V3)],
    elems: &[(crate::band::Elem, f64)],
    tol: f64,
    fit_tol: f64,
    scale: f64,
) -> Result<(Vec<Shape>, f64)> {
    let mut sewing = occt_sewing::Sewing::new(tol, true, true, true, false);
    for f in faces {
        sewing.add(f).map_err(cons("sewing"))?;
    }
    sewing.perform().map_err(cons("sewing"))?;
    let mut free: Vec<occt_topo::Edge> = Vec::new();
    for i in 1..=sewing.nb_free_edges() {
        let e = sewing.free_edge(i).map_err(cons("free edge"))?;
        if !bt::degenerated(&e) {
            free.push(e);
        }
    }
    let on = |e: &occt_topo::Edge, (q, n): (V3, V3)| -> bool {
        let Ok((Some(c), a, b)) = bt::curve_transformed(e) else {
            return false;
        };
        (0..=8).all(|k| {
            let x = a + (b - a) * k as f64 / 8.0;
            c.d0(x)
                .map(|p| dot(sub(from_pnt(&p), q), n).abs() <= tol)
                .unwrap_or(false)
        })
    };
    let mut used = vec![false; free.len()];
    let mut out = Vec::new();
    for &(q, n) in planes {
        let mut edges: Vec<Shape> = Vec::new();
        for (k, e) in free.iter().enumerate() {
            if !used[k] && on(e, (q, n)) {
                used[k] = true;
                edges.push(e.as_shape().clone());
            }
        }
        if edges.is_empty() {
            return Err(SweepError::Construction(
                "a planar region left no boundary in its plane".into(),
            ));
        }
        let wires =
            occt_shapeanalysis::shape_analysis::free_bounds::FreeBounds::connect_edges_to_wires(
                &mut edges, tol, false,
            );
        out.extend(planar_regions(q, n, &wires, scale)?);
    }
    let mut band_tol: f64 = 0.0;
    for (el, sign) in elems {
        let on_it = |e: &occt_topo::Edge| -> bool {
            let Ok((Some(c), a, b)) = bt::curve_transformed(e) else {
                return false;
            };
            (0..=8).all(|k| {
                let x = a + (b - a) * k as f64 / 8.0;
                c.d0(x)
                    .map(|p| el.holds(from_pnt(&p), tol))
                    .unwrap_or(false)
            })
        };
        let mut edges: Vec<occt_topo::Edge> = Vec::new();
        for (k, e) in free.iter().enumerate() {
            if !used[k] && on_it(e) {
                used[k] = true;
                edges.push(e.clone());
            }
        }
        if edges.is_empty() {
            return Err(SweepError::Construction(
                "a face's sweep on its surface left no boundary there".into(),
            ));
        }
        let (fs, t) = crate::band::band_faces(el, *sign, &edges, fit_tol, scale)?;
        band_tol = band_tol.max(t);
        out.extend(fs);
    }
    if used.iter().any(|u| !u) {
        return Err(SweepError::Envelope(
            "the envelope did not close: edges are left free outside the planes of its planar regions"
                .into(),
        ));
    }
    Ok((out, band_tol))
}

/// Faces of the plane through `q` square to `n` bounded by `wires`: a loop inside an odd number
/// of others is a hole of the smallest that holds it.
pub(crate) fn planar_regions(q: V3, n: V3, wires: &[Shape], scale: f64) -> Result<Vec<Shape>> {
    use occt_classify::brep_class::FaceClassifier;
    use occt_topo::State;
    let xd = {
        let a = if n[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        unit(cross(n, a))
    };
    let ax = occt_gp::Ax3::new(
        pnt(q),
        occt_gp::Dir::new(n[0], n[1], n[2]).map_err(cons("plane"))?,
        occt_gp::Dir::new(xd[0], xd[1], xd[2]).map_err(cons("plane"))?,
    )
    .map_err(cons("plane"))?;
    let pl: HSurface = Rc::new(Surface::Plane(occt_geom::Plane::new(ax)));
    let mut loops: Vec<(occt_topo::Wire, occt_topo::Face, f64, V3)> = Vec::new();
    for w in wires {
        let w = occt_topo::Wire::from_shape_unchecked(w.clone());
        if !bt::is_closed(w.as_shape()) {
            return Err(SweepError::Envelope(
                "the boundary a face sweeps in its plane does not close".into(),
            ));
        }
        let f = MakeFace::surface_wire(&pl, &w, true)
            .map_err(cons("swept flat face"))?
            .face_result()
            .map_err(cons("swept flat face"))?
            .clone();
        let a = occt_gprop::surface_properties_eps(f.as_shape(), 1e-9, false)
            .map_err(cons("swept flat face area"))?
            .0
            .mass()
            .abs();
        let v = occt_topo::top_exp::first_vertex(
            &occt_topo::Edge::from_shape_unchecked(
                Explorer::find(w.as_shape(), ShapeEnum::Edge)
                    .current()
                    .clone(),
            ),
            false,
        );
        loops.push((w, f, a, from_pnt(&bt::pnt(&v))));
    }
    // a vertex of loop i against the region of loop j
    let inside = |i: usize, j: usize| -> Result<bool> {
        let (_, fj, _, _) = &loops[j];
        let p = loops[i].3;
        let mut c = FaceClassifier::new();
        c.perform_3d(fj, &pnt(p), 1e-7 * scale, false, 0.0)
            .map_err(cons("classifier"))?;
        Ok(c.state() == State::In)
    };
    let nl = loops.len();
    let mut holders: Vec<Vec<usize>> = vec![Vec::new(); nl];
    for i in 0..nl {
        for j in 0..nl {
            if i != j && loops[j].2 > loops[i].2 && inside(i, j)? {
                holders[i].push(j);
            }
        }
    }
    let mut out = Vec::new();
    for i in 0..nl {
        if holders[i].len() % 2 == 1 {
            continue;
        }
        let mut mf =
            MakeFace::surface_wire(&pl, &loops[i].0, true).map_err(cons("swept flat face"))?;
        let a_outer = loops[i].2;
        let mut a_now = a_outer;
        for k in 0..nl {
            if holders[k].len() != holders[i].len() + 1 {
                continue;
            }
            // the smallest holder of k must be i
            let smallest = holders[k]
                .iter()
                .copied()
                .min_by(|x, y| loops[*x].2.total_cmp(&loops[*y].2));
            if smallest != Some(i) {
                continue;
            }
            // added the way that takes area away
            let try_with = |w: &occt_topo::Wire| -> Result<(MakeFace, f64)> {
                let mut m2 = mf.clone();
                m2.add(w).map_err(cons("swept flat face"))?;
                let f = m2.face_result().map_err(cons("swept flat face"))?.clone();
                let a = occt_gprop::surface_properties_eps(f.as_shape(), 1e-9, false)
                    .map_err(cons("swept flat face area"))?
                    .0
                    .mass();
                Ok((m2, a))
            };
            let (m2, a) = try_with(&loops[k].0)?;
            if a < a_now && a > 0.0 {
                mf = m2;
                a_now = a;
            } else {
                let r = occt_topo::Wire::from_shape_unchecked(loops[k].0.as_shape().reversed());
                let (m3, a3) = try_with(&r)?;
                if !(a3 < a_now && a3 > 0.0) {
                    return Err(SweepError::Construction(
                        "a hole of a swept flat face takes no area away".into(),
                    ));
                }
                mf = m3;
                a_now = a3;
            }
        }
        out.push(
            mf.face_result()
                .map_err(cons("swept flat face"))?
                .as_shape()
                .clone(),
        );
    }
    Ok(out)
}

/// The swept solid of `tool` (as `tl`, of volume `tool_volume`) under the general motion `m`
/// from `t0` to `t1`: [`general_cells`] with the one cell.
pub(crate) fn general_solid(
    tl: &Tool,
    m: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    tool_volume: f64,
) -> Result<Shape> {
    let mut out = general_cells(&[tl], m, t0, t1, &[tool_volume])?;
    Ok(out.swap_remove(0))
}

/// One cell's part of a general sweep: its tool, its fitting tolerance, the point its fluxes are
/// taken about, the faces the motion keeps, the cut directions of its closed chains, its sections
/// by time and its sheets' sample counts.
struct CellRun<'a> {
    tl: &'a Tool,
    tol: f64,
    c0: V3,
    ctx: Ctx,
    cut_dirs: Vec<(V3, V3)>,
    secs: Vec<Analysis>,
    ms: Vec<usize>,
}

/// The centroid of a chain's dense points.
fn chain_centroid(ch: &Chain) -> V3 {
    let mut c = [0.0; 3];
    for d in &ch.dense {
        c = add(c, d.p);
    }
    mul(c, 1.0 / ch.dense.len() as f64)
}

/// A cell's setup: the probes at the start, the middle and the end fix how many closed chains
/// it has and the directions their halves are cut along.
fn cell_run<'a>(tl: &'a Tool, m: &dyn RigidMotion, t0: f64, t1: f64) -> Result<CellRun<'a>> {
    let scale = tl.scale;
    let tol = FIT * scale;
    let pts = tl.samples(12);
    let c0 = {
        let mut c = [0.0; 3];
        for p in &pts {
            c = add(c, *p);
        }
        mul(c, 1.0 / pts.len() as f64)
    };
    let ctx = flat_faces(tl, m, t0, t1)?;
    // the closed chains' cut directions, from the start, the middle and the end
    let probe: Vec<Analysis> = [t0, 0.5 * (t0 + t1), t1]
        .iter()
        .map(|&t| analyse(tl, m, t, &ctx))
        .collect::<Result<_>>()?;
    let n_closed = probe[0].chains.iter().filter(|c| c.closed).count();
    if probe
        .iter()
        .any(|a| a.chains.iter().filter(|c| c.closed).count() != n_closed)
    {
        return Err(SweepError::Envelope(
            "the characteristic curves change their arrangement during the motion; the general route does not sweep such motions yet".into(),
        ));
    }
    // each closed chain of the start, matched through the probes by its centroid: the axis of
    // largest spread of all its samples
    let mut cut_dirs: Vec<(V3, V3)> = Vec::new(); // (centroid at start, direction)
    for ch in probe[0].chains.iter().filter(|c| c.closed) {
        let c_start = chain_centroid(ch);
        let mut all: Vec<V3> = ch.dense.iter().map(|d| d.p).collect();
        for a in &probe[1..] {
            let near = a
                .chains
                .iter()
                .filter(|c| c.closed && c.face == ch.face)
                .min_by(|x, y| {
                    norm(sub(chain_centroid(x), c_start))
                        .total_cmp(&norm(sub(chain_centroid(y), c_start)))
                })
                .ok_or_else(|| {
                    SweepError::Envelope(
                        "a closed characteristic curve disappears during the motion".into(),
                    )
                })?;
            all.extend(near.dense.iter().map(|d| d.p));
        }
        let mut mean = [0.0; 3];
        for p in &all {
            mean = add(mean, *p);
        }
        mean = mul(mean, 1.0 / all.len() as f64);
        let mut cov = [[0.0; 3]; 3];
        for p in &all {
            let q = sub(*p, mean);
            for i in 0..3 {
                for j in 0..3 {
                    cov[i][j] += q[i] * q[j];
                }
            }
        }
        // power iteration for the top axis
        let mut e = [0.577, 0.578, 0.579];
        for _ in 0..200 {
            let ne = [dot(cov[0], e), dot(cov[1], e), dot(cov[2], e)];
            e = unit(ne);
        }
        cut_dirs.push((c_start, e));
    }
    Ok(CellRun {
        tl,
        tol,
        c0,
        ctx,
        cut_dirs,
        secs: Vec::new(),
        ms: Vec::new(),
    })
}

/// Place each closed chain's halves at its cut.
fn set_cuts(tl: &Tool, cut_dirs: &[(V3, V3)], a: &mut Analysis) -> Result<()> {
    let closed: Vec<usize> = (0..a.chains.len())
        .filter(|&i| a.chains[i].closed)
        .collect();
    for ci in closed {
        let c = chain_centroid(&a.chains[ci]);
        let dir = cut_dirs
            .iter()
            .min_by(|x, y| norm(sub(x.0, c)).total_cmp(&norm(sub(y.0, c))))
            .map(|x| x.1)
            .ok_or_else(|| {
                SweepError::Envelope(
                    "a closed characteristic curve appears during the motion".into(),
                )
            })?;
        let l = closed_cut(tl, a, ci, dir)?;
        let total = a.chains[ci].total;
        let mut k = 0;
        for (_, s) in a.sources.iter_mut() {
            if let Source::Chain { chain, l0, l1 } = s {
                if *chain == ci {
                    *l0 = l + 0.5 * total * k as f64;
                    *l1 = *l0 + 0.5 * total;
                    k += 1;
                }
            }
        }
    }
    Ok(())
}

/// The cell's section at `t`, kept by time.
fn section_at(cr: &mut CellRun, m: &dyn RigidMotion, t: f64) -> Result<usize> {
    if let Some(i) = cr.secs.iter().position(|a| a.t == t) {
        return Ok(i);
    }
    let mut a = analyse(cr.tl, m, t, &cr.ctx)?;
    set_cuts(cr.tl, &cr.cut_dirs, &mut a)?;
    cr.secs.push(a);
    Ok(cr.secs.len() - 1)
}

/// What a cell's converged run hands to the assembly.
struct CellSheets {
    tracks: Vec<Track>,
    surfaces: Vec<BSplineSurface>,
    idx: Vec<usize>,
    worst: f64,
    swept: f64,
}

/// The general sweep of the cells of one tool (closed solids sharing faces, each of which meets
/// every path of the motion once) over shared time nodes: the nodes are refined wherever any
/// cell's sheets need it, so that a sheet swept by an edge two cells share (a cut circle) is the
/// same in both and is built once, one face in both cells' shells. One cell is the plain general
/// sweep, through the same code with the same nodes. Each cell's solid is certified on its own
/// (flux against volume, the tool held throughout); their union is the caller's.
pub(crate) fn general_cells(
    cells: &[&Tool],
    m: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    tool_volumes: &[f64],
) -> Result<Vec<Shape>> {
    let (runs, mut done, _) = fit_cells(cells, m, t0, t1, true)?;
    if runs.len() == 1 {
        let solid = one_cell_solid(&runs[0], done.swap_remove(0), t0, t1, tool_volumes[0])?;
        return Ok(vec![solid]);
    }
    cells_solids(&runs, done, t0, t1, tool_volumes)
}

/// Fitted sheets and metadata for a single cell, without rejecting folding sheets (for `fold.rs`).
pub(crate) struct RawCell<'a> {
    r: CellRun<'a>,
    cs: CellSheets,
    pub(crate) facing: Vec<(f64, f64)>,
}

impl<'a> RawCell<'a> {
    pub(crate) fn surfaces(&self) -> &[BSplineSurface] {
        &self.cs.surfaces
    }

    pub(crate) fn sheet_face_idx(&self, k: usize) -> Option<usize> {
        match self.cs.tracks[k].key {
            Key::Char { face, .. } => Some(face),
            Key::Edge { .. } => None,
        }
    }

    pub(crate) fn worst(&self) -> f64 {
        self.cs.worst
    }

    pub(crate) fn tol(&self) -> f64 {
        self.r.tol
    }

    pub(crate) fn start_pose(&self) -> Pose {
        self.r.secs[self.cs.idx[0]].pose
    }

    pub(crate) fn end_pose(&self) -> Pose {
        self.r.secs[*self.cs.idx.last().unwrap()].pose
    }

    pub(crate) fn has_kept(&self) -> bool {
        (0..self.r.tl.faces.len()).any(|fi| self.r.ctx.kept(fi))
    }

    pub(crate) fn kept_faces(&self, curved: &[Shape], tol: f64) -> Result<(Vec<Shape>, f64)> {
        let s0 = &self.r.secs[self.cs.idx[0]];
        swept_kept_faces(self.r.tl, &self.r.ctx, &s0.pose, curved, tol)
    }

    pub(crate) fn check_contains_tool(&self, solid: &Shape) -> Result<()> {
        contains_the_tool_throughout(self.r.tl, solid, &self.r.secs, &self.cs.idx)
    }

    /// The normal start (`at_start = true`) or end (`at_start = false`) cap faces, tagged with
    /// their tool face index, moved to the end's world pose.
    pub(crate) fn caps_at(&self, at_start: bool) -> Result<(Vec<(Shape, usize)>, f64)> {
        let tl = self.r.tl;
        let sec = if at_start {
            &self.r.secs[self.cs.idx[0]]
        } else {
            &self.r.secs[*self.cs.idx.last().unwrap()]
        };
        let sp = crate::envelope::split_tool_over(tl, &sec.fr, true, &sec.over)?;
        let mut raw = if at_start { sp.trailing } else { sp.leading };
        for (fi, fg) in tl.faces.iter().enumerate() {
            let take = if at_start {
                sec.class[fi].is_some_and(|c| c < 0.0)
            } else {
                sec.class[fi].is_some_and(|c| c > 0.0)
            };
            if take {
                raw.push((fg.face.clone(), fi));
            }
        }
        let loc = Location::new(&sec.pose.trsf());
        let out = raw
            .into_iter()
            .map(|(f, fi)| (f.as_shape().moved(&loc), fi))
            .collect();
        Ok((out, sp.max_tol))
    }

    pub(crate) fn finish_unfolded(self, t0: f64, t1: f64, tool_volume: f64) -> Result<Shape> {
        one_cell_solid(&self.r, self.cs, t0, t1, tool_volume)
    }
}

pub(crate) fn fit_raw_cell<'a>(
    tl: &'a Tool,
    m: &dyn RigidMotion,
    t0: f64,
    t1: f64,
) -> Result<RawCell<'a>> {
    let (mut runs, mut done, mut facings) = fit_cells(&[tl], m, t0, t1, false)?;
    Ok(RawCell {
        r: runs.swap_remove(0),
        cs: done.swap_remove(0),
        facing: facings.swap_remove(0),
    })
}

type FittedCells<'a> = (Vec<CellRun<'a>>, Vec<CellSheets>, Vec<Vec<(f64, f64)>>);

fn fit_cells<'a>(
    cells: &[&'a Tool],
    m: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    reject_fold: bool,
) -> Result<FittedCells<'a>> {
    let mut runs: Vec<CellRun> = cells
        .iter()
        .map(|tl| cell_run(tl, m, t0, t1))
        .collect::<Result<_>>()?;
    // the finest tolerance of the cells: the one the refinement in time aims at
    let tol_min = runs.iter().map(|r| r.tol).fold(f64::INFINITY, f64::min);
    let mut nodes: Vec<f64> = (0..=START_INTERVALS)
        .map(|i| {
            if i == START_INTERVALS {
                t1
            } else {
                t0 + (t1 - t0) * i as f64 / START_INTERVALS as f64
            }
        })
        .collect();
    // the worst error of the last round refined in time, and how many rounds running have failed
    // to halve it (the refinement creeping, see below)
    let mut last_worst = f64::INFINITY;
    let mut creeping = 0usize;
    loop {
        // every node and midpoint, in time order
        let mut times: Vec<f64> = Vec::new();
        for w in nodes.windows(2) {
            times.push(w[0]);
            times.push(0.5 * (w[0] + w[1]));
        }
        times.push(t1);
        let idxs: Vec<Vec<usize>> = runs
            .iter_mut()
            .map(|r| {
                times
                    .iter()
                    .map(|&t| section_at(r, m, t))
                    .collect::<Result<Vec<usize>>>()
            })
            .collect::<Result<_>>()?;
        // follow the sheets from the start: the same keys at every instant, matched by their
        // middles, each run the way its neighbour in time runs
        let mut all_tracks: Vec<Vec<Track>> = Vec::with_capacity(runs.len());
        for (r, idx) in runs.iter_mut().zip(&idxs) {
            let (tl, secs) = (r.tl, &r.secs);
            let first = &secs[idx[0]];
            let mut tracks: Vec<Track> = first
                .sources
                .iter()
                .enumerate()
                .map(|(si, (k, _))| Track {
                    key: *k,
                    at: vec![(si, false)],
                    m: START_SAMPLES,
                    sign: 0.0,
                })
                .collect();
            for w in idx.windows(2) {
                let (pa, pb) = (&secs[w[0]], &secs[w[1]]);
                let mut keys_a: Vec<Key> = pa.sources.iter().map(|s| s.0).collect();
                let mut keys_b: Vec<Key> = pb.sources.iter().map(|s| s.0).collect();
                keys_a.sort();
                keys_b.sort();
                if keys_a != keys_b {
                    if debug() {
                        eprintln!(
                            "general: arrangement at {} {keys_a:?}\n  at {} {keys_b:?}",
                            pa.t, pb.t
                        );
                    }
                    return Err(SweepError::Envelope(format!(
                        "the characteristic curves change their arrangement between t = {} and t = {}; the general route does not sweep such motions yet",
                        pa.t, pb.t
                    )));
                }
                let mut taken = vec![false; pb.sources.len()];
                for tr in tracks.iter_mut() {
                    let (sa, ra) = *tr.at.last().unwrap();
                    let (a0, am, a1) = pa.source_ends(tl, sa);
                    let (a0, a1) = if ra { (a1, a0) } else { (a0, a1) };
                    let mut best: Option<(f64, usize)> = None;
                    for (sb, (kb, _)) in pb.sources.iter().enumerate() {
                        if taken[sb] || *kb != tr.key {
                            continue;
                        }
                        let (_, bm, _) = pb.source_ends(tl, sb);
                        let d = norm(sub(bm, am));
                        if best.is_none_or(|b| d < b.0) {
                            best = Some((d, sb));
                        }
                    }
                    let (_, sb) =
                        best.ok_or_else(|| SweepError::Construction("sheet match".into()))?;
                    taken[sb] = true;
                    let (b0, _, b1) = pb.source_ends(tl, sb);
                    let rev = norm(sub(b0, a0)) + norm(sub(b1, a1))
                        > norm(sub(b0, a1)) + norm(sub(b1, a0));
                    tr.at.push((sb, rev));
                }
            }
            if r.ms.len() != tracks.len() {
                r.ms = vec![START_SAMPLES; tracks.len()];
            }
            for (k, tr) in tracks.iter_mut().enumerate() {
                tr.m = r.ms[k];
                // the leading side, the same all along
                let mut sg = 0.0;
                for (j, &(si, rev)) in tr.at.iter().enumerate() {
                    let s = r.secs[idx[j]].sign(tl, si)? * if rev { -1.0 } else { 1.0 };
                    if sg == 0.0 {
                        sg = s;
                    } else if s != sg {
                        return Err(SweepError::Envelope(
                            "a sheet changes the side it leads on during the motion".into(),
                        ));
                    }
                }
                tr.sign = sg;
            }
            all_tracks.push(tracks);
        }
        // sample, fit and measure
        let mut bad_interval = vec![false; nodes.len() - 1];
        // the largest error at each interval's midpoint row, over the sheets of every cell
        let mut interval_err = vec![0.0f64; nodes.len() - 1];
        let mut worst = 0.0f64;
        let mut cell_worst_s: Vec<Vec<f64>> = Vec::with_capacity(runs.len());
        let mut cell_surfaces: Vec<Vec<BSplineSurface>> = Vec::with_capacity(runs.len());
        let mut cell_flux: Vec<Vec<f64>> = Vec::with_capacity(runs.len());
        let mut cell_facing: Vec<Vec<(f64, f64)>> = Vec::with_capacity(runs.len());
        let mut cell_worst: Vec<f64> = Vec::with_capacity(runs.len());
        for ((r, idx), tracks) in runs.iter().zip(&idxs).zip(&all_tracks) {
            let (tl, secs, tol) = (r.tl, &r.secs, r.tol);
            let mut worst_s: Vec<f64> = vec![0.0; tracks.len()];
            let mut surfaces: Vec<BSplineSurface> = Vec::new();
            let mut flux: Vec<f64> = vec![0.0; idx.len()];
            let mut worst_c = 0.0f64;
            let mut facing: Vec<(f64, f64)> =
                vec![(f64::INFINITY, f64::NEG_INFINITY); tracks.len()];
            for (k, tr) in tracks.iter().enumerate() {
                let samples: Vec<Sampled> = tr
                    .at
                    .iter()
                    .enumerate()
                    .map(|(j, &(si, rev))| secs[idx[j]].sample(tl, si, tr.m, rev))
                    .collect();
                for (j, s) in samples.iter().enumerate() {
                    flux[j] +=
                        tr.sign * circulation(&secs[idx[j]].tw, r.c0, &s.pts, r.ctx.plane_n)?;
                }
                // the sheet through the nodes (even entries of idx), even samples
                let rows: Vec<Vec<V3>> = (0..idx.len())
                    .step_by(2)
                    .map(|j| {
                        let pose = &secs[idx[j]].pose;
                        samples[j]
                            .pts
                            .iter()
                            .step_by(2)
                            .map(|p| pose.apply(*p))
                            .collect()
                    })
                    .collect();
                let surf = sheet_surface(&rows, &nodes)?;
                // across the sheet, at the odd samples of the nodes and at every sample of the
                // midpoints
                let n = 2 * tr.m;
                for (j, s) in samples.iter().enumerate() {
                    let sec = &secs[idx[j]];
                    let step = if j % 2 == 0 { 2 } else { 1 };
                    let start = if j % 2 == 0 { 1 } else { 0 };
                    let mut e_row = 0.0f64;
                    for i in (start..=n).step_by(step) {
                        let q = surf
                            .d0(i as f64 / n as f64, sec.t)
                            .map_err(cons("a sheet"))?;
                        let ex = sec.pose.apply(s.pts[i]);
                        let nn = sec.pose.rotate(s.nrm[i]);
                        // the sheet's own normal against the envelope's, at every sample: a
                        // sheet that turns over (the motion bending tighter than the tool, the
                        // envelope folding back through itself) changes the sign
                        if j % 2 == 0 {
                            let d = surf
                                .d1(i as f64 / n as f64, sec.t)
                                .map_err(cons("a sheet"))?;
                            let (su, st) = (from_vec(&d.d1u), from_vec(&d.d1v));
                            let den = norm(su) * norm(st);
                            if den > 0.0 {
                                let c = dot(cross(su, st), nn) / den;
                                facing[k].0 = facing[k].0.min(c);
                                facing[k].1 = facing[k].1.max(c);
                            }
                        }
                        let e = dot(sub(from_pnt(&q), ex), nn).abs();
                        let e = if e.is_finite() { e } else { f64::INFINITY };
                        e_row = e_row.max(e);
                    }
                    worst = worst.max(e_row);
                    worst_c = worst_c.max(e_row);
                    if e_row > tol && debug() {
                        eprintln!(
                            "  off: sheet {k} {:?} at t {} (row {j}) by {e_row:.2e}",
                            tr.key, sec.t
                        );
                    }
                    if j % 2 == 1 {
                        interval_err[j / 2] = interval_err[j / 2].max(e_row);
                    }
                    if e_row > tol {
                        if j % 2 == 0 {
                            worst_s[k] = worst_s[k].max(e_row);
                        } else {
                            bad_interval[j / 2] = true;
                        }
                    }
                }
                surfaces.push(surf);
            }
            if debug() {
                eprintln!(
                    "general: {} intervals, samples {:?}, worst {worst_c:.2e} (tol {tol:.1e}), {} intervals off",
                    nodes.len() - 1,
                    tracks.iter().map(|t| t.m).collect::<Vec<_>>(),
                    bad_interval.iter().filter(|b| **b).count()
                );
            }
            cell_worst_s.push(worst_s);
            cell_surfaces.push(surfaces);
            cell_flux.push(flux);
            cell_facing.push(facing);
            cell_worst.push(worst_c);
        }
        let s_bad: Vec<Vec<usize>> = runs
            .iter()
            .zip(&cell_worst_s)
            .map(|(r, ws)| (0..ws.len()).filter(|&k| ws[k] > r.tol).collect())
            .collect();
        let any_s_bad = s_bad.iter().any(|b| !b.is_empty());
        let t_bad = bad_interval.iter().any(|b| *b);
        if any_s_bad || t_bad {
            for (r, bad) in runs.iter_mut().zip(&s_bad) {
                for &k in bad {
                    r.ms[k] *= 2;
                    if r.ms[k] > MAX_SAMPLES {
                        return Err(SweepError::Accuracy(format!(
                            "a sheet of the general sweep could not be fitted within {FIT:.0e} of the tool's size along its sections"
                        )));
                    }
                }
            }
            if t_bad && !any_s_bad {
                // halving an interval takes its error down sixteenfold, but the interpolating
                // sheet's error on the intervals next to it grows with the change of step. Where
                // the error sits just under the tolerance all along, that pushes the next interval
                // over: the refinement creeps one interval a round, each round failing to halve
                // the worst error. After two such rounds the run of intervals within a factor of
                // the tolerance round each bad one is halved with it.
                creeping = if worst > 0.5 * last_worst {
                    creeping + 1
                } else {
                    0
                };
                last_worst = worst;
                let mut split = bad_interval.clone();
                let near = |i: usize| interval_err[i] > REFINE_ALONG * tol_min;
                let bad_at: Vec<usize> = (0..split.len())
                    .filter(|&i| bad_interval[i] && creeping >= 2)
                    .collect();
                for i in bad_at {
                    let mut k = i;
                    while k > 0 && near(k - 1) && !split[k - 1] {
                        k -= 1;
                        split[k] = true;
                    }
                    let mut k = i;
                    while k + 1 < split.len() && near(k + 1) && !split[k + 1] {
                        k += 1;
                        split[k] = true;
                    }
                }
                let mut nn = Vec::with_capacity(2 * nodes.len());
                for (i, w) in nodes.windows(2).enumerate() {
                    nn.push(w[0]);
                    if split[i] {
                        nn.push(0.5 * (w[0] + w[1]));
                    }
                }
                nn.push(t1);
                if nn.len() - 1 > MAX_INTERVALS {
                    return Err(SweepError::Accuracy(format!(
                        "a sheet of the general sweep could not be fitted within {FIT:.0e} of the tool's size in time"
                    )));
                }
                nodes = nn;
            }
            continue;
        }
        // a sheet that turns over: its points are passed through again by the tool, and the
        // envelope must be trimmed where it crosses itself, which this route does not do
        if reject_fold {
            for (tracks, facing) in all_tracks.iter().zip(&cell_facing) {
                if let Some(k) =
                    (0..tracks.len()).find(|&k| facing[k].0 < -FOLD && facing[k].1 > FOLD)
                {
                    return Err(SweepError::Envelope(format!(
                        "a sheet of the envelope ({:?}) folds back through itself: the motion bends tighter than the tool there; the general route does not trim self-crossing sheets yet",
                        tracks[k].key
                    )));
                }
            }
        }
        crate::timing::mark("general: sheets");
        let mut done: Vec<CellSheets> = Vec::with_capacity(runs.len());
        for (((((r, idx), tracks), surfaces), mut flux), worst_c) in runs
            .iter()
            .zip(idxs)
            .zip(all_tracks)
            .zip(cell_surfaces)
            .zip(cell_flux)
            .zip(cell_worst)
        {
            // the edges between leading faces and faces kept on curved surfaces
            if r.ctx.round.iter().any(|x| x.is_some()) {
                for (j, &si) in idx.iter().enumerate() {
                    flux[j] += kept_edges_circulation(r.tl, &r.secs[si], r.c0, &r.ctx)?;
                }
            }
            crate::timing::mark("general: kept edges");
            // the swept volume: Simpson over each interval
            let mut swept = 0.0;
            for i in 0..nodes.len() - 1 {
                let h = nodes[i + 1] - nodes[i];
                swept += h / 6.0 * (flux[2 * i] + 4.0 * flux[2 * i + 1] + flux[2 * i + 2]);
            }
            done.push(CellSheets {
                tracks,
                surfaces,
                idx,
                worst: worst_c,
                swept: swept.abs(),
            });
        }
        return Ok((runs, done, cell_facing));
    }
}

/// A cell's caps: the tool's trailing side at the start and its leading side at the end, placed
/// there (faces sliding within themselves at an end go whole to the side they are on just inside
/// the range), with the largest tolerance of the split.
fn caps(r: &CellRun, cs: &CellSheets) -> Result<(Vec<Shape>, f64)> {
    let tl = r.tl;
    let (s0, s1) = (&r.secs[cs.idx[0]], &r.secs[cs.idx[cs.idx.len() - 1]]);
    let Split {
        mut trailing,
        max_tol: tol0,
        ..
    } = crate::envelope::split_tool_over(tl, &s0.fr, true, &s0.over)?;
    let Split {
        mut leading,
        max_tol: tol1,
        ..
    } = crate::envelope::split_tool_over(tl, &s1.fr, true, &s1.over)?;
    for (fi, fg) in tl.faces.iter().enumerate() {
        if s0.class[fi].is_some_and(|c| c < 0.0) {
            trailing.push((fg.face.clone(), fi));
        }
        if s1.class[fi].is_some_and(|c| c > 0.0) {
            leading.push((fg.face.clone(), fi));
        }
    }
    let loc0 = Location::new(&s0.pose.trsf());
    let loc1 = Location::new(&s1.pose.trsf());
    let mut faces: Vec<Shape> = Vec::new();
    for (f, _) in &trailing {
        faces.push(f.as_shape().moved(&loc0));
    }
    for (f, _) in &leading {
        faces.push(f.as_shape().moved(&loc1));
    }
    Ok((faces, tol0.max(tol1)))
}

/// A sheet's face over its whole parameter range.
fn sheet_face(s: BSplineSurface, t0: f64, t1: f64) -> Result<Shape> {
    let hs: HSurface = Rc::new(Surface::BSpline(s));
    let mf = MakeFace::surface_bounds(&hs, 0.0, 1.0, t0, t1, 1e-9).map_err(cons("sheet face"))?;
    Ok(mf
        .face_result()
        .map_err(cons("sheet face"))?
        .as_shape()
        .clone())
}

/// The swept solid's volume against the tool's and the flux (Simpson over the nodes).
fn certify_volume(solid: &Shape, expect: f64, n_sheets: usize) -> Result<()> {
    let v = occt_gprop::volume_properties_eps(solid, 1e-9, false, false)
        .map_err(cons("volume"))?
        .0
        .mass();
    if debug() {
        eprintln!(
            "general: volume {v} expected {expect} ({:.2e}), {} sheets",
            (v - expect).abs() / expect.abs(),
            n_sheets
        );
    }
    if v.is_nan() || (v - expect).abs() > 1e-6 * expect.abs() {
        return Err(SweepError::Envelope(format!(
            "the envelope does not bound the swept volume (it has {v:.9}, the motion sweeps {expect:.9}): some point is passed through twice, or the envelope folds through itself"
        )));
    }
    Ok(())
}

/// One cell's caps and sheets, sewn, and certified.
fn one_cell_solid(
    r: &CellRun,
    cs: CellSheets,
    t0: f64,
    t1: f64,
    tool_volume: f64,
) -> Result<Shape> {
    let tl = r.tl;
    let scale = tl.scale;
    let (mut faces, cap_tol) = caps(r, &cs)?;
    let n_sheets = cs.tracks.len();
    for s in cs.surfaces {
        faces.push(sheet_face(s, t0, t1)?);
    }
    let mut max_tol = cap_tol.max(2.0 * cs.worst).max(r.tol);
    let s0 = &r.secs[cs.idx[0]];
    if (0..tl.faces.len()).any(|fi| r.ctx.kept(fi)) {
        let (kept, t) = swept_kept_faces(
            tl,
            &r.ctx,
            &s0.pose,
            &faces,
            (10.0 * max_tol).max(1e-6 * scale),
        )?;
        faces.extend(kept);
        max_tol = max_tol.max(t);
        crate::timing::mark("general: kept faces' regions");
    }
    let solid = sew_solid(&faces, max_tol, scale)?;
    certify_volume(&solid, tool_volume + cs.swept, n_sheets)?;
    crate::timing::mark("general: sewn, volume");
    contains_the_tool_throughout(tl, &solid, &r.secs, &cs.idx)?;
    crate::timing::mark("general: holds the tool");
    Ok(solid)
}

/// The cells' solids, sharing the faces of the sheets two cells sweep along an edge they share
/// (and those faces' edges). Each such sheet is built once: the cells' fits of it agree within
/// their tolerances, or the sweep is refused. Every other face of every cell is sewn in one
/// manifold pass: along a shared sheet's edge a face of one cell meets a face of the other there,
/// so these faces close up by themselves (into the boundary of the cells' union before any
/// trimming). The shared sheets are then faces on that pass's own edges, so that a cell's shell
/// is its sewn faces and the shared sheets, and an edge where two cells and a shared sheet meet
/// is one edge in both shells. (Sewing all faces at once in non-manifold mode does not do this
/// reliably: it leaves some of the edges three faces meet at unmerged, depending on the order of
/// the faces.)
fn cells_solids(
    runs: &[CellRun],
    done: Vec<CellSheets>,
    t0: f64,
    t1: f64,
    tool_volumes: &[f64],
) -> Result<Vec<Shape>> {
    let scale = runs.iter().map(|r| r.tl.scale).fold(0.0f64, f64::max);
    // the faces sewn together, and the shared sheets, apart
    let mut faces: Vec<Shape> = Vec::new();
    let mut shared_faces: Vec<Shape> = Vec::new();
    // each cell's faces: Ok(index into faces) or Err(index into shared_faces)
    let mut own: Vec<Vec<std::result::Result<usize, usize>>> = vec![Vec::new(); runs.len()];
    let mut max_tol = 0.0f64;
    // the sheets along edges of a cell, built so far: (cell, sheet, index into shared_faces)
    let mut along: Vec<(usize, usize, usize)> = Vec::new();
    // which of those another cell has used
    let mut used_twice: Vec<bool> = Vec::new();
    for (c, (r, cs)) in runs.iter().zip(&done).enumerate() {
        if (0..r.tl.faces.len()).any(|fi| r.ctx.kept(fi)) {
            return Err(SweepError::Envelope(
                "a cell with faces the motion keeps in their own surfaces; the cells' sweep does not take those yet".into(),
            ));
        }
        let (cf, cap_tol) = caps(r, cs)?;
        max_tol = max_tol.max(cap_tol).max(2.0 * cs.worst).max(r.tol);
        for f in cf {
            own[c].push(Ok(faces.len()));
            faces.push(f);
        }
        for (k, tr) in cs.tracks.iter().enumerate() {
            let surf = &cs.surfaces[k];
            let edge = match tr.key {
                Key::Edge { edge, .. } => Some(&r.tl.edges[edge].edge),
                _ => None,
            };
            // a sheet swept by an edge of an earlier cell: the same sheet, built there
            let mut shared = None;
            if let Some(e) = edge {
                for (n, &(c2, k2, si)) in along.iter().enumerate() {
                    let Key::Edge { edge: e2, .. } = done[c2].tracks[k2].key else {
                        continue;
                    };
                    if c2 == c || !runs[c2].tl.edges[e2].edge.as_shape().is_same(e.as_shape()) {
                        continue;
                    }
                    let off = sheets_apart(surf, &done[c2].surfaces[k2], t0, t1)?;
                    if off > 2.0 * r.tol.max(runs[c2].tol) {
                        return Err(SweepError::Envelope(format!(
                            "two cells' sheets along the edge they share stand {off:.2e} apart"
                        )));
                    }
                    if used_twice[n] {
                        return Err(SweepError::Envelope(
                            "an edge shared by more than two cells; the cells' sweep takes two cells to an edge".into(),
                        ));
                    }
                    used_twice[n] = true;
                    shared = Some(si);
                    break;
                }
            }
            if let Some(si) = shared {
                own[c].push(Err(si));
                continue;
            }
            let face = sheet_face(surf.clone(), t0, t1)?;
            if edge.is_some() {
                // kept apart until it is known whether another cell shares it
                along.push((c, k, shared_faces.len()));
                used_twice.push(false);
                own[c].push(Err(shared_faces.len()));
                shared_faces.push(face);
            } else {
                own[c].push(Ok(faces.len()));
                faces.push(face);
            }
        }
    }
    // a sheet along an edge no other cell has is an ordinary face of its cell
    let mut moved: Vec<Option<usize>> = vec![None; shared_faces.len()];
    for (n, &(_, _, si)) in along.iter().enumerate() {
        if !used_twice[n] {
            moved[si] = Some(faces.len());
            faces.push(shared_faces[si].clone());
        }
    }
    for list in own.iter_mut() {
        for x in list.iter_mut() {
            if let Err(si) = *x {
                if let Some(fi) = moved[si] {
                    *x = Ok(fi);
                }
            }
        }
    }
    let sew_tol = (10.0 * max_tol).max(1e-6 * scale);
    let mut sewing = occt_sewing::Sewing::new(sew_tol, true, true, true, false);
    for f in &faces {
        sewing.add(f).map_err(cons("sewing"))?;
    }
    sewing.perform().map_err(cons("sewing"))?;
    let sewn: Vec<Shape> = faces.iter().map(|f| sewing.modified(f)).collect();
    let mut on_shared: Vec<Option<Shape>> = vec![None; shared_faces.len()];
    for (si, f) in shared_faces.iter().enumerate() {
        if moved[si].is_none() {
            on_shared[si] = Some(face_on_edges(f, &sewn, sew_tol)?);
        }
    }
    if debug() {
        eprintln!(
            "cells: {} faces sewn, {} sheets shared, cells {:?}",
            faces.len(),
            on_shared.iter().filter(|f| f.is_some()).count(),
            own
        );
    }
    let b = occt_topo::Builder;
    let mut out = Vec::with_capacity(runs.len());
    for (c, (r, cs)) in runs.iter().zip(&done).enumerate() {
        let cell_faces: Vec<Shape> = own[c]
            .iter()
            .map(|x| match *x {
                Ok(fi) => sewn[fi].clone(),
                Err(si) => on_shared[si].clone().expect("a shared sheet's face"),
            })
            .collect();
        let oriented = orient_alike(&cell_faces)?;
        let shell = b.make_shell();
        for f in &oriented {
            b.add(shell.as_shape(), f).map_err(cons("shell"))?;
        }
        check_shell(shell.as_shape())?;
        let ms = occt_brepbuilder::MakeSolid::from_shells(&[shell]).map_err(cons("solid"))?;
        let solid = crate::profile::outward(ms.solid().clone().into_shape());
        certify_volume(&solid, tool_volumes[c] + cs.swept, cs.tracks.len())?;
        contains_the_tool_throughout(r.tl, &solid, &r.secs, &cs.idx)?;
        out.push(solid);
    }
    crate::timing::mark("general: cells sewn, certified");
    Ok(out)
}

/// The face `f` (a sheet over its whole parameter rectangle, whose edges' parameter curves are
/// straight) rebuilt on the edges of the sewn faces `sewn` that lie along its own: each of its
/// edges is matched to the sewn edge with the same ends whose points stand within `tol` of it,
/// and given a parameter curve on `f`'s surface (the straight one, carried to the sewn edge's
/// range), checked against the edge's points. An edge with no such match is refused.
fn face_on_edges(f: &Shape, sewn: &[Shape], tol: f64) -> Result<Shape> {
    use occt_geom::geom2d::{Curve2d, GeomCurve2d};
    let ff = f.oriented(occt_topo::Orientation::Forward);
    let face = occt_topo::Face::from_shape_unchecked(ff.clone());
    let (surf, loc) = bt::surface(&face);
    let surf = surf.ok_or_else(|| SweepError::Construction("a sheet face's surface".into()))?;
    let trsf = loc.transformation();
    let b = occt_topo::Builder;
    // the sewn edges, once each
    let mut map = occt_topo::IndexedMapOfShape::new();
    for s in sewn {
        let mut ex = Explorer::find(s, ShapeEnum::Edge);
        while ex.more() {
            map.add(ex.current());
            ex.next();
        }
    }
    let point = |e: &occt_topo::Edge, t: f64| -> Result<V3> {
        let (c, l, _, _) = bt::curve(e);
        let c = c.ok_or_else(|| SweepError::Construction("an edge's curve".into()))?;
        Ok(from_pnt(
            &c.d0(t)
                .map_err(cons("an edge"))?
                .transformed(l.transformation()),
        ))
    };
    let nf = b.make_face_loc(Some(surf.clone()), &loc, bt::tolerance_face(&face));
    let mut wx = Explorer::find(&ff, ShapeEnum::Wire);
    while wx.more() {
        let wire = b.make_wire();
        let mut ex = occt_topo::topods::Iterator::new(wx.current(), true, true);
        while ex.more() {
            let e = occt_topo::Edge::from_shape_unchecked(ex.value().clone());
            if bt::degenerated(&e) {
                // its parameter curve is on the surface already
                b.add(wire.as_shape(), e.as_shape()).map_err(cons("wire"))?;
                ex.next();
                continue;
            }
            let (c2, a, bb, _) = bt::curve_on_surface(&e, &face);
            let c2 = c2.ok_or_else(|| SweepError::Construction("a sheet edge's curve".into()))?;
            let (pa, pm, pb) = (
                c2.d0(a).map_err(cons("a sheet edge"))?,
                c2.d0(0.5 * (a + bb)).map_err(cons("a sheet edge"))?,
                c2.d0(bb).map_err(cons("a sheet edge"))?,
            );
            let mid = occt_gp::Pnt2d::new(0.5 * (pa.x() + pb.x()), 0.5 * (pa.y() + pb.y()));
            if mid.distance(&pm) > 1e-12 * (1.0 + pa.distance(&pb)) {
                return Err(SweepError::Construction(
                    "a shared sheet's edge whose parameter curve is not straight".into(),
                ));
            }
            // the sheet edge as the image of its straight parameter line, `l` in [0, 1] from
            // its curve's first point to its last (whichever way the face uses it)
            let uv_at = |l: f64| {
                [
                    pa.x() + (pb.x() - pa.x()) * l,
                    pa.y() + (pb.y() - pa.y()) * l,
                ]
            };
            let on_line = |l: f64| -> Result<(V3, V3)> {
                let [u, v] = uv_at(l);
                let d = surf.d1(u, v).map_err(cons("a shared sheet's edge"))?;
                let dl = add(
                    mul(from_vec(&d.d1u), pb.x() - pa.x()),
                    mul(from_vec(&d.d1v), pb.y() - pa.y()),
                );
                let q = from_pnt(&d.p.transformed(trsf));
                let dl = from_vec(&occt_gp::Vec3::new(dl[0], dl[1], dl[2]).transformed(trsf));
                Ok((q, dl))
            };
            // the nearest point of the line's image to `p`: the nearest of a coarse sampling,
            // then Newton; its `l` and distance
            let project = |p: V3| -> Result<(f64, f64)> {
                let mut l = 0.0;
                let mut best = f64::INFINITY;
                for i in 0..=64 {
                    let li = i as f64 / 64.0;
                    let d = norm(sub(on_line(li)?.0, p));
                    if d < best {
                        best = d;
                        l = li;
                    }
                }
                for _ in 0..50 {
                    let (q, dl) = on_line(l)?;
                    let den = dot(dl, dl);
                    if den <= 0.0 {
                        break;
                    }
                    let step = dot(sub(p, q), dl) / den;
                    l = (l + step).clamp(0.0, 1.0);
                    if step.abs() < 1e-15 {
                        break;
                    }
                }
                Ok((l, norm(sub(on_line(l)?.0, p))))
            };
            // the sewn edges along it: ends and middle within `tol`, by their ends' `l`
            let mut pieces: Vec<(f64, f64, occt_topo::Edge)> = Vec::new();
            for i in 1..=map.extent() {
                let s = occt_topo::Edge::from_shape_unchecked(map.find_key(i).clone());
                if bt::degenerated(&s) {
                    continue;
                }
                let (_, _, ta, tb) = bt::curve(&s);
                let (la, da) = project(point(&s, ta)?)?;
                if da > tol {
                    continue;
                }
                let (lb, db) = project(point(&s, tb)?)?;
                let (lm, dm) = project(point(&s, 0.5 * (ta + tb))?)?;
                if db > tol || dm > tol || (lm - la) * (lb - lm) <= 0.0 {
                    continue;
                }
                pieces.push((la, lb, s));
            }
            pieces.sort_by(|x, y| x.0.min(x.1).total_cmp(&y.0.min(y.1)));
            // they cover the edge once, end to end
            let mut reach = 0.0f64;
            for (la, lb, _) in &pieces {
                let (lo, hi) = (la.min(*lb), la.max(*lb));
                if (lo - reach).abs() > 1e-6 {
                    return Err(SweepError::Envelope(
                        "a shared sheet's edge is not covered once by the cells' sewn edges".into(),
                    ));
                }
                reach = hi;
            }
            if pieces.is_empty() || (reach - 1.0).abs() > 1e-6 {
                return Err(SweepError::Envelope(
                    "a shared sheet's edge meets no sewn edges of the cells end to end".into(),
                ));
            }
            for (la, lb, s) in &pieces {
                let (_, _, sa_t, sb_t) = bt::curve(s);
                let c2 = piece_pcurve(s, *la, *lb, sa_t, sb_t, &uv_at, &on_line, &surf, trsf, tol)?;
                let dev = c2.1;
                let line: occt_geom::geom2d::HCurve2d = Rc::new(Curve2d::BSpline(c2.0));
                b.update_edge_pcurve(s, Some(line), Some(&surf), &loc, dev)
                    .map_err(cons("a shared sheet's edge"))?;
            }
            // in the wire the way `e` is used in the sheet face: along `l` when `e` is forward
            let forward = e.orientation() != occt_topo::Orientation::Reversed;
            let order: Vec<usize> = if forward {
                (0..pieces.len()).collect()
            } else {
                (0..pieces.len()).rev().collect()
            };
            for k in order {
                let (la, lb, s) = &pieces[k];
                let along = lb > la;
                let o = if along == forward {
                    occt_topo::Orientation::Forward
                } else {
                    occt_topo::Orientation::Reversed
                };
                b.add(wire.as_shape(), &s.as_shape().oriented(o))
                    .map_err(cons("wire"))?;
            }
            ex.next();
        }
        b.add(nf.as_shape(), wire.as_shape())
            .map_err(cons("face"))?;
        wx.next();
    }
    Ok(if f.orientation() == occt_topo::Orientation::Reversed {
        nf.as_shape().reversed()
    } else {
        nf.as_shape().clone()
    })
}

/// The parameter curve, on the sheet's surface, of the sewn edge `s` (over its range `[sa, sb]`)
/// lying along the sheet edge's straight parameter line between `la` (at `s`'s first end) and
/// `lb`: each point of `s` found on the line (Newton from the even split of `[la, lb]`), and a
/// curve fitted through them by `s`'s own parameter, to within `tol` in space at the midpoints;
/// with the deviation reached.
#[allow(clippy::too_many_arguments)]
fn piece_pcurve(
    s: &occt_topo::Edge,
    la: f64,
    lb: f64,
    sa: f64,
    sb: f64,
    uv_at: &dyn Fn(f64) -> [f64; 2],
    on_line: &dyn Fn(f64) -> Result<(V3, V3)>,
    surf: &HSurface,
    trsf: &occt_gp::Trsf,
    tol: f64,
) -> Result<(occt_geom::geom2d::BSplineCurve2d, f64)> {
    use occt_geom::geom2d::{BSplineCurve2d, GeomCurve2d};
    let point = |t: f64| -> Result<V3> {
        let (c, l, _, _) = bt::curve(s);
        let c = c.ok_or_else(|| SweepError::Construction("an edge's curve".into()))?;
        Ok(from_pnt(
            &c.d0(t)
                .map_err(cons("an edge"))?
                .transformed(l.transformation()),
        ))
    };
    let (lo, hi) = (la.min(lb), la.max(lb));
    let mut n = 8usize;
    loop {
        let ps: Vec<f64> = (0..=n)
            .map(|i| sa + (sb - sa) * i as f64 / n as f64)
            .collect();
        let mut uv: Vec<[f64; 2]> = Vec::with_capacity(n + 1);
        for (i, &pp) in ps.iter().enumerate() {
            let mut l = la + (lb - la) * i as f64 / n as f64;
            if i > 0 && i < n {
                let target = point(pp)?;
                for _ in 0..50 {
                    let (q, dl) = on_line(l)?;
                    let den = dot(dl, dl);
                    if den <= 0.0 {
                        break;
                    }
                    let step = dot(sub(target, q), dl) / den;
                    l = (l + step).clamp(lo, hi);
                    if step.abs() < 1e-15 {
                        break;
                    }
                }
            }
            uv.push(uv_at(l));
        }
        let r = Interpolator::<2>::with_parameters(&uv, &ps, false, 1e-15)
            .ok()
            .and_then(|mut it| {
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| {
                SweepError::Construction("a shared sheet edge's parameter curve".into())
            })?;
        let c2 = BSplineCurve2d::new(
            r.poles
                .iter()
                .map(|p| occt_gp::Pnt2d::new(p[0], p[1]))
                .collect(),
            r.knots.clone(),
            r.mults.clone(),
            r.degree,
            false,
        )
        .map_err(cons("a shared sheet's edge"))?;
        let mut dev = 0.0f64;
        for i in 0..=2 * n {
            let t = sa + (sb - sa) * i as f64 / (2 * n) as f64;
            let w = c2.d0(t).map_err(cons("a shared sheet's edge"))?;
            let q = surf
                .d0(w.x(), w.y())
                .map_err(cons("a shared sheet's edge"))?;
            dev = dev.max(norm(sub(from_pnt(&q.transformed(trsf)), point(t)?)));
        }
        if dev.is_finite() && dev <= tol {
            return Ok((c2, dev));
        }
        if n >= 4096 || dev.is_nan() {
            return Err(SweepError::Envelope(format!(
                "a shared sheet does not lie on the cells' edge along it ({dev:.2e} off)"
            )));
        }
        n *= 2;
    }
}

/// The faces of one closed shell turned to agree with the first (a cap, as the tool has it):
/// across every edge two faces use it in opposite senses. A face reached both ways with
/// different turns (the faces do not make an orientable shell) is refused. A face shared with
/// another cell may end up turned in one shell only; it is the same face either way.
fn orient_alike(faces: &[Shape]) -> Result<Vec<Shape>> {
    let n = faces.len();
    // each face's edges with the sense it uses them in, as given
    let mut map = occt_topo::IndexedMapOfShape::new();
    let mut uses: Vec<Vec<(usize, i32)>> = vec![Vec::new(); n];
    for (i, f) in faces.iter().enumerate() {
        let mut ex = Explorer::find(f, ShapeEnum::Edge);
        while ex.more() {
            let e = ex.current();
            let sgn = match e.orientation() {
                occt_topo::Orientation::Forward => 1,
                occt_topo::Orientation::Reversed => -1,
                _ => 0,
            };
            let mut k = map.find_index(e);
            if k == 0 {
                map.add(e);
                k = map.extent();
            }
            uses[i].push((k, sgn));
            ex.next();
        }
    }
    let mut by_edge: Vec<Vec<(usize, i32)>> = vec![Vec::new(); map.extent() + 1];
    for (i, u) in uses.iter().enumerate() {
        for &(k, sgn) in u {
            by_edge[k].push((i, sgn));
        }
    }
    let mut turn: Vec<i32> = vec![0; n];
    if n > 0 {
        turn[0] = 1;
    }
    let mut queue = vec![0usize];
    while let Some(i) = queue.pop() {
        for &(k, sgn) in &uses[i] {
            for &(j, sj) in &by_edge[k] {
                if j == i || sgn == 0 || sj == 0 {
                    continue;
                }
                // face j must use the edge against face i's sense
                let want = -(sgn * turn[i]) * sj;
                if turn[j] == 0 {
                    turn[j] = want;
                    queue.push(j);
                } else if turn[j] != want {
                    return Err(SweepError::Envelope(
                        "a cell's faces do not make an orientable shell".into(),
                    ));
                }
            }
        }
    }
    if turn.contains(&0) {
        return Err(SweepError::Envelope(
            "a cell's faces do not make one connected shell".into(),
        ));
    }
    Ok(faces
        .iter()
        .zip(&turn)
        .map(|(f, &t)| if t > 0 { f.clone() } else { f.reversed() })
        .collect())
}

/// The largest distance between two fits of one sheet (over `u` in `[0, 1]`, either way round,
/// and `t` in `[t0, t1]`), at a grid of points.
fn sheets_apart(a: &BSplineSurface, b: &BSplineSurface, t0: f64, t1: f64) -> Result<f64> {
    let n = 16;
    let (mut same, mut flip) = (0.0f64, 0.0f64);
    for i in 0..=n {
        let u = i as f64 / n as f64;
        for j in 0..=n {
            let t = t0 + (t1 - t0) * j as f64 / n as f64;
            let p = from_pnt(&a.d0(u, t).map_err(cons("a sheet"))?);
            let q = from_pnt(&b.d0(u, t).map_err(cons("a sheet"))?);
            let qf = from_pnt(&b.d0(1.0 - u, t).map_err(cons("a sheet"))?);
            same = same.max(norm(sub(p, q)));
            flip = flip.max(norm(sub(p, qf)));
        }
    }
    Ok(same.min(flip))
}

/// A cell's shell is closed and its faces agree along every edge: each edge bounds two of its
/// faces (or one twice, as a seam), used once each way.
fn check_shell(shell: &Shape) -> Result<()> {
    let mut map = occt_topo::IndexedMapOfShape::new();
    let mut uses: Vec<(u32, i32)> = Vec::new();
    let mut fx = Explorer::find(shell, ShapeEnum::Face);
    while fx.more() {
        let face = fx.current();
        let mut ex = Explorer::find(face, ShapeEnum::Edge);
        while ex.more() {
            let e = ex.current();
            let k = map.find_index(e);
            let k = if k == 0 {
                map.add(e);
                uses.push((0, 0));
                uses.len()
            } else {
                k
            };
            let sgn = match e.orientation() {
                occt_topo::Orientation::Forward => 1,
                occt_topo::Orientation::Reversed => -1,
                _ => 0,
            };
            uses[k - 1].0 += 1;
            uses[k - 1].1 += sgn;
            ex.next();
        }
        fx.next();
    }
    for (i, &(n, s)) in uses.iter().enumerate() {
        let e = occt_topo::Edge::from_shape_unchecked(map.find_key(i + 1).clone());
        if bt::degenerated(&e) {
            continue;
        }
        if n != 2 || s != 0 {
            let (va, vb) = (
                occt_topo::top_exp::first_vertex(&e, false),
                occt_topo::top_exp::last_vertex(&e, false),
            );
            let (pa, pb) = (bt::pnt(&va), bt::pnt(&vb));
            return Err(SweepError::Envelope(format!(
                "a cell's shell does not close (an edge bounds {n} of its faces, orientations summing to {s}; from ({:.4}, {:.4}, {:.4}) to ({:.4}, {:.4}, {:.4}))",
                pa.x(), pa.y(), pa.z(), pb.x(), pb.y(), pb.z()
            )));
        }
    }
    Ok(())
}

/// The swept solid holds the tool at every instant: points a little inside the tool's faces,
/// carried to the node instants, must be inside the result. The volume certificate cannot see a
/// sweep that passes over its own earlier part (the sheets then wind twice round the region
/// passed twice, and a solid's volume counts the region twice too); a point classifier counts
/// crossings, so it finds that region outside and this check refuses it.
fn contains_the_tool_throughout(
    tl: &Tool,
    solid: &Shape,
    secs: &[Analysis],
    idx: &[usize],
) -> Result<()> {
    use occt_classify::brep_class3d::SolidClassifier;
    use occt_topo::State;
    let scale = tl.scale;
    let eps = 1e-4 * scale;
    let mut tc = SolidClassifier::new(&tl.shape).map_err(cons("classifier"))?;
    let mut rc = SolidClassifier::new(solid).map_err(cons("classifier"))?;
    let mut pts: Vec<V3> = Vec::new();
    for f in &tl.faces {
        for uv in crate::occlusion::interior_points(&f.face, 4)? {
            let q = sub(
                f.point(uv[0], uv[1]),
                mul(unit(f.normal(uv[0], uv[1])), eps),
            );
            tc.perform(&Pnt::new(q[0], q[1], q[2]), 1e-9 * scale)
                .map_err(cons("classifier"))?;
            if tc.state() == State::In {
                pts.push(q);
            }
        }
    }
    // every node instant (the nodes are where the sheets are exact), at most 33 of them evenly
    let nodes: Vec<usize> = idx.iter().step_by(2).copied().collect();
    let every = nodes.len().div_ceil(33).max(1);
    let mut checked = 0usize;
    for (k, &si) in nodes.iter().enumerate() {
        if k % every != 0 && k != nodes.len() - 1 {
            continue;
        }
        let pose = &secs[si].pose;
        for q in &pts {
            let x = pose.apply(*q);
            rc.perform(&Pnt::new(x[0], x[1], x[2]), 1e-9 * scale)
                .map_err(cons("classifier"))?;
            if rc.state() != State::In {
                return Err(SweepError::Envelope(format!(
                    "the general sweep leaves out a point the tool passes through at t = {} (the motion passes over its own earlier part, or the envelope folds)",
                    secs[si].t
                )));
            }
            checked += 1;
        }
    }
    if debug() {
        eprintln!("general: the result holds the tool at {checked} carried points");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_geom::{BezierCurve, Curve, HCurve};
    use occt_gp::{Ax2, Dir};
    use occt_motion::{PathMotion, PathOrientation};

    fn vol(s: &Shape) -> f64 {
        occt_gprop::volume_properties_eps(s, 1e-10, false, false)
            .unwrap()
            .0
            .mass()
    }

    fn faces_of(s: &Shape) -> Vec<Shape> {
        let mut out = Vec::new();
        let mut ex = Explorer::find(s, ShapeEnum::Face);
        while ex.more() {
            out.push(ex.current().clone());
            ex.next();
        }
        out
    }

    /// The upright ring (radii 1.5 and 0.5, axis y through (0, 0, 0.5)) split by the plane
    /// x = 0 into its front and back halves, which share the two cut discs.
    fn ring_cells() -> Vec<Shape> {
        let ring = occt_prim::api::MakeOneAxis::torus_axes(
            Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.5), Dir::new(0.0, 1.0, 0.0).unwrap()),
            1.5,
            0.5,
        )
        .solid()
        .unwrap()
        .into_shape();
        let bx = occt_prim::api::MakeBox::from_corners(
            &Pnt::new(0.0, -10.0, -10.0),
            &Pnt::new(10.0, 10.0, 10.0),
        )
        .solid()
        .unwrap()
        .into_shape();
        let cut = faces_of(&bx)
            .into_iter()
            .find(|f| {
                let mut ex = Explorer::find(f, ShapeEnum::Vertex);
                let mut all = true;
                while ex.more() {
                    let v = occt_topo::Vertex::from_shape_unchecked(ex.current().clone());
                    all &= bt::pnt(&v).x().abs() < 1e-12;
                    ex.next();
                }
                all
            })
            .unwrap();
        let mut sp = occt_bop::SplitterApi::new();
        sp.set_arguments(vec![ring]);
        sp.set_tools(vec![cut]);
        sp.build();
        assert!(sp.is_done() && !sp.has_errors());
        let mut out = Vec::new();
        let mut ex = Explorer::find(sp.shape(), ShapeEnum::Solid);
        while ex.more() {
            out.push(ex.current().clone());
            ex.next();
        }
        assert_eq!(out.len(), 2);
        out
    }

    fn s_motion() -> PathMotion {
        let poles = [(0.0, 0.0), (10.0, 0.0), (20.0, 20.0), (30.0, 20.0)]
            .iter()
            .map(|&(x, y)| Pnt::new(x, y, 0.0))
            .collect();
        let curve: HCurve = Rc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()));
        PathMotion::new(
            curve,
            PathOrientation::Follow {
                up: Dir::new(0.0, 0.0, 1.0).unwrap(),
            },
        )
    }

    /// The ring's halves along the S, swept as two cells over shared nodes: each certified on its
    /// own, each as large as when swept alone, and the sheets of the two cut circles one face in
    /// both shells.
    #[test]
    fn two_cells_of_a_ring_share_their_cut_sheets() {
        let cells = ring_cells();
        let tools: Vec<Tool> = cells.iter().map(|c| Tool::new(c).unwrap()).collect();
        let vols: Vec<f64> = cells.iter().map(vol).collect();
        let m = s_motion();
        let refs: Vec<&Tool> = tools.iter().collect();
        let both = general_cells(&refs, &m, 0.0, 1.0, &vols).unwrap_or_else(|e| panic!("{e}"));
        for (k, tl) in tools.iter().enumerate() {
            let alone = general_solid(tl, &m, 0.0, 1.0, vols[k]).unwrap();
            let (a, b) = (vol(&both[k]), vol(&alone));
            eprintln!(
                "cell {k}: {a} with the other, {b} alone ({:.1e})",
                (a - b).abs() / b
            );
            assert!((a - b).abs() <= 1e-8 * b);
            assert!(crate::valid::check(&both[k], "a cell").is_ok());
        }
        let (fa, fb) = (faces_of(&both[0]), faces_of(&both[1]));
        let shared = fa
            .iter()
            .filter(|f| fb.iter().any(|g| g.is_same(f)))
            .count();
        assert_eq!(shared, 2, "the two cut circles' sheets, one face each");
    }
}
