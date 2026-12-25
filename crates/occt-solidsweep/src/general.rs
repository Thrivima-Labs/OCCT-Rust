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
const FOLD: f64 = 1e-3;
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
/// from `t0` to `t1`.
pub(crate) fn general_solid(
    tl: &Tool,
    m: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    tool_volume: f64,
) -> Result<Shape> {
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
    let centroid = |ch: &Chain| -> V3 {
        let mut c = [0.0; 3];
        for d in &ch.dense {
            c = add(c, d.p);
        }
        mul(c, 1.0 / ch.dense.len() as f64)
    };
    let mut cut_dirs: Vec<(V3, V3)> = Vec::new(); // (centroid at start, direction)
    for ch in probe[0].chains.iter().filter(|c| c.closed) {
        let c_start = centroid(ch);
        let mut all: Vec<V3> = ch.dense.iter().map(|d| d.p).collect();
        for a in &probe[1..] {
            let near = a
                .chains
                .iter()
                .filter(|c| c.closed && c.face == ch.face)
                .min_by(|x, y| {
                    norm(sub(centroid(x), c_start)).total_cmp(&norm(sub(centroid(y), c_start)))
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
    let set_cuts = |a: &mut Analysis| -> Result<()> {
        // place each closed chain's halves at its cut
        let closed: Vec<usize> = (0..a.chains.len())
            .filter(|&i| a.chains[i].closed)
            .collect();
        for ci in closed {
            let c = centroid(&a.chains[ci]);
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
    };

    // sections at the nodes and the midpoints, kept by time
    let mut secs: Vec<Analysis> = Vec::new();
    let get = |t: f64, secs: &mut Vec<Analysis>| -> Result<usize> {
        if let Some(i) = secs.iter().position(|a| a.t == t) {
            return Ok(i);
        }
        let mut a = analyse(tl, m, t, &ctx)?;
        set_cuts(&mut a)?;
        secs.push(a);
        Ok(secs.len() - 1)
    };
    let mut nodes: Vec<f64> = (0..=START_INTERVALS)
        .map(|i| {
            if i == START_INTERVALS {
                t1
            } else {
                t0 + (t1 - t0) * i as f64 / START_INTERVALS as f64
            }
        })
        .collect();
    let mut ms: Vec<usize> = Vec::new();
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
        let idx: Vec<usize> = times
            .iter()
            .map(|&t| get(t, &mut secs))
            .collect::<Result<_>>()?;
        // follow the sheets from the start: the same keys at every instant, matched by their
        // middles, each run the way its neighbour in time runs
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
                let (_, sb) = best.ok_or_else(|| SweepError::Construction("sheet match".into()))?;
                taken[sb] = true;
                let (b0, _, b1) = pb.source_ends(tl, sb);
                let rev =
                    norm(sub(b0, a0)) + norm(sub(b1, a1)) > norm(sub(b0, a1)) + norm(sub(b1, a0));
                tr.at.push((sb, rev));
            }
        }
        if ms.len() != tracks.len() {
            ms = vec![START_SAMPLES; tracks.len()];
        }
        for (k, tr) in tracks.iter_mut().enumerate() {
            tr.m = ms[k];
            // the leading side, the same all along
            let mut sg = 0.0;
            for (j, &(si, rev)) in tr.at.iter().enumerate() {
                let s = secs[idx[j]].sign(tl, si)? * if rev { -1.0 } else { 1.0 };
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
        // sample, fit and measure
        let mut worst_s: Vec<f64> = vec![0.0; tracks.len()];
        let mut bad_interval = vec![false; nodes.len() - 1];
        // the largest error at each interval's midpoint row, over the sheets
        let mut interval_err = vec![0.0f64; nodes.len() - 1];
        let mut surfaces: Vec<BSplineSurface> = Vec::new();
        let mut flux: Vec<f64> = vec![0.0; idx.len()];
        let mut worst = 0.0f64;
        let mut facing: Vec<(f64, f64)> = vec![(f64::INFINITY, f64::NEG_INFINITY); tracks.len()];
        for (k, tr) in tracks.iter().enumerate() {
            let samples: Vec<Sampled> = tr
                .at
                .iter()
                .enumerate()
                .map(|(j, &(si, rev))| secs[idx[j]].sample(tl, si, tr.m, rev))
                .collect();
            for (j, s) in samples.iter().enumerate() {
                flux[j] += tr.sign * circulation(&secs[idx[j]].tw, c0, &s.pts, ctx.plane_n)?;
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
                    // the sheet's own normal against the envelope's, at every sample: a sheet
                    // that turns over (the motion bending tighter than the tool, the envelope
                    // folding back through itself) changes the sign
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
                "general: {} intervals, samples {:?}, worst {worst:.2e} (tol {tol:.1e}), {} intervals off",
                nodes.len() - 1,
                tracks.iter().map(|t| t.m).collect::<Vec<_>>(),
                bad_interval.iter().filter(|b| **b).count()
            );
        }
        let s_bad: Vec<usize> = (0..tracks.len()).filter(|&k| worst_s[k] > tol).collect();
        let t_bad = bad_interval.iter().any(|b| *b);
        if !s_bad.is_empty() || t_bad {
            for &k in &s_bad {
                ms[k] *= 2;
                if ms[k] > MAX_SAMPLES {
                    return Err(SweepError::Accuracy(format!(
                        "a sheet of the general sweep could not be fitted within {FIT:.0e} of the tool's size along its sections"
                    )));
                }
            }
            if t_bad && s_bad.is_empty() {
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
                let near = |i: usize| interval_err[i] > REFINE_ALONG * tol;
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
        if let Some(k) = (0..tracks.len()).find(|&k| facing[k].0 < -FOLD && facing[k].1 > FOLD) {
            return Err(SweepError::Envelope(format!(
                "a sheet of the envelope ({:?}) folds back through itself: the motion bends tighter than the tool there; the general route does not trim self-crossing sheets yet",
                tracks[k].key
            )));
        }
        crate::timing::mark("general: sheets");
        // the edges between leading faces and faces kept on curved surfaces
        if ctx.round.iter().any(|r| r.is_some()) {
            for (j, &si) in idx.iter().enumerate() {
                flux[j] += kept_edges_circulation(tl, &secs[si], c0, &ctx)?;
            }
        }
        crate::timing::mark("general: kept edges");
        // the swept volume: Simpson over each interval
        let mut swept = 0.0;
        for i in 0..nodes.len() - 1 {
            let h = nodes[i + 1] - nodes[i];
            swept += h / 6.0 * (flux[2 * i] + 4.0 * flux[2 * i + 1] + flux[2 * i + 2]);
        }
        let swept = swept.abs();

        // caps and sheets, sewn
        // (faces sliding within themselves there are left out of the split: those that do so
        // throughout sweep planar regions, those that do so at that end alone go whole to the
        // side they are on just inside the range)
        let (s0, s1) = (&secs[idx[0]], &secs[idx[idx.len() - 1]]);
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
        for s in surfaces {
            let hs: HSurface = Rc::new(Surface::BSpline(s));
            let mf = MakeFace::surface_bounds(&hs, 0.0, 1.0, t0, t1, 1e-9)
                .map_err(cons("sheet face"))?;
            faces.push(
                mf.face_result()
                    .map_err(cons("sheet face"))?
                    .as_shape()
                    .clone(),
            );
        }
        let max_tol = tol0.max(tol1).max(2.0 * worst).max(tol);
        let mut max_tol = max_tol;
        if (0..tl.faces.len()).any(|fi| ctx.kept(fi)) {
            let (kept, t) = swept_kept_faces(
                tl,
                &ctx,
                &s0.pose,
                &faces,
                (10.0 * max_tol).max(1e-6 * scale),
            )?;
            faces.extend(kept);
            max_tol = max_tol.max(t);
            crate::timing::mark("general: kept faces' regions");
        }
        let solid = sew_solid(&faces, max_tol, scale)?;
        let v = occt_gprop::volume_properties_eps(&solid, 1e-9, false, false)
            .map_err(cons("volume"))?
            .0
            .mass();
        let expect = tool_volume + swept;
        if debug() {
            eprintln!(
                "general: volume {v} expected {expect} ({:.2e}), {} sheets",
                (v - expect).abs() / expect.abs(),
                tracks.len()
            );
        }
        if v.is_nan() || (v - expect).abs() > 1e-6 * expect.abs() {
            return Err(SweepError::Envelope(format!(
                "the envelope does not bound the swept volume (it has {v:.9}, the motion sweeps {expect:.9}): some point is passed through twice, or the envelope folds through itself"
            )));
        }
        crate::timing::mark("general: sewn, volume");
        contains_the_tool_throughout(tl, &solid, &secs, &idx)?;
        crate::timing::mark("general: holds the tool");
        return Ok(solid);
    }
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
