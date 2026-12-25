//! The layered sweep: the swept solid when some path of the motion meets the tool more than once.
//!
//! In orbit coordinates the motion is a slide in `s` (exactly so for a slide, for a screw in
//! global helical coordinates, and for a turn within the branch of angles the tool and its sweep
//! occupy). The path through `q` meets the tool in intervals `[aᵢ, bᵢ]`, and the motion from `t0`
//! to `t1` sweeps their union shifted: `S(q) = ⋃ [aᵢ + t0, bᵢ + t1]`, consecutive intervals whose
//! gap is at most `L = t1 − t0` merging into one *group*. The boundary of the swept solid along
//! that path is the group starts (entries at `t0`) and the group ends (exits at `t1`).
//!
//! The structure — how many crossings, on which faces, grouped how — is constant on each cell of
//! the planar arrangement of the shadows of the tool's edges and characteristic curves (every
//! crossing solved on the exact curves) and of the *meet curves* (`meet`), where a gap between two
//! intervals equals `L`: the tool's start place's trailing face meets its end place's leading
//! face there (the tips of the lens a ring slid by less than its hole's width keeps). The meet
//! curves are found where a gap less `L` changes sign between probes along an arc (a meet ends on
//! a contour or an edge of its faces, so on an arc; arcs are probed only near where the two faces'
//! boxes, one carried by the motion, meet), and followed exactly. So the solid is assembled arc
//! by arc:
//!
//! - Each arc is probed on both sides by the exact path–tool intersection. Across an arc the
//!   crossings differ at most by the pair the arc's contour folds in or out; the crossings on
//!   both sides are matched, and the groups on both sides compared.
//! - Where a crossing is a group start on one side and not on the other, the arc lifted onto that
//!   crossing's face (the curve where the face meets the paths over the arc, solved by Newton on
//!   the exact surface) is a boundary of the starting sheet: the tool's trailing faces are split
//!   along these curves, and each piece is kept at `t0` when a probe of an interior point finds it
//!   is a group start. Likewise group ends on the leading faces, kept at `t1`.
//! - Over the arc the two sides' sets differ by their symmetric difference: a few spans of the
//!   path, each bounded by two of the sheets (shifted by `t0` or `t1`). Each span sweeps a wall,
//!   the exact orbit surface over the lower curve (an extrusion, a revolution or a helicoid of its
//!   B-spline) trimmed by the upper curve. Over a meet curve the span has no length, so there is
//!   no wall; its casts are the meet's own points on its two faces, one kept at `t0` and one at
//!   `t1`, a single edge of the solid.
//!
//! The pieces are sewn into one closed shell. The solid is then certified two ways, and refused if
//! either fails: by volume, the solid's volume against the flux `Σ ±∫ (s + shift) |n · V| dA`
//! of the kept sheets (the divergence theorem in orbit coordinates, integrated on the tool's own
//! faces by Green's theorem on their parameter domains, so independent of the walls and the
//! sewing); and by paths, the solid's crossings with a grid of paths against the exact `S(q)`.
//! A gap equal to `L` left inside a cell (a meet curve closed on itself, or one no arc's probes
//! see) is refused: by the tracer for a closed loop, otherwise by the certificates. A closed meet
//! curve comes from a tool with a cavity slid by less than the cavity's width (a hollow ball, a
//! closed hollow box): the paths cross the shell in two intervals whose gap equals `L` along a
//! loop between the outer and inner silhouettes, touching neither. Open tools (rings, tubes,
//! cups slid any way) meet along curves that end on contours or edges.

/// A point of a curve on the tool: its face and parameters when it lies on a face, and the point.
type Lifted = (Option<(usize, V2)>, V3);
use crate::contact::ContactCurve;
use crate::envelope::{motion_trsf, sew_solid, split_tool};
use crate::error::{cons, Result, SweepError};
use crate::motion::Frame;
use crate::orbits::{groups, Hit, Orbits};
use crate::shadow::{Arc, Cand, Shadow, VERTEX_TOL};
use crate::sheetcurve::SheetCurve;
use crate::tool::{FaceGeom, Tool};
use crate::v3::*;
use occt_approx::interpolate::Interpolator;
use occt_bop::bopalgo::Splitter;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeVertex, MakeWire};
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{BSplineCurve, Curve, GeomCurve, GeomSurface, HCurve};
use occt_gp::{Ax2d, Dir2d, Pnt2d};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Builder, Edge, Face, Location, Orientation, Shape, ShapeEnum, Vertex};
use std::sync::Arc as Rc;

/// A sheet of the tool along an arc: the crossing of the paths over the arc with the tool.
#[derive(Clone, Copy, Debug)]
enum Sheet {
    /// A contour over the arc (the limit of a pair of crossings it folds in or out): the arc's
    /// own candidate (`src` 0) or one whose shadow coincides with it (`src` k, its alias k − 1).
    Contour { src: usize },
    /// A crossing on `face`, continuous across the arc; `uv` is a seed for its lift.
    Face { face: usize, uv: V2 },
}

/// One end of a span of a path: a sheet at the start (`t0`) or end (`t1`) placement.
#[derive(Clone, Copy, Debug)]
struct End {
    sheet: Sheet,
    t: f64,
}

/// A wall over an arc between two ends.
struct WallPiece {
    arc: usize,
    lo: End,
    hi: End,
}

/// A boundary of the start (or end) sheets on a face: the arc lifted onto the face.
struct Cast {
    arc: usize,
    face: usize,
    /// The face parameters of the crossing probed beside the arc's middle, `τ`.
    uv: V2,
    tau: f64,
    start: bool,
}

/// The analysis of one arc.
#[derive(Default)]
struct Plan {
    walls: Vec<WallPiece>,
    casts: Vec<Cast>,
    multi: bool,
}

/// The middle of an arc, its unit left normal, and a probe distance closer to it than any other
/// candidate comes.
fn arc_probe(sh: &Shadow, arc: &Arc) -> Option<(V2, V2, V2, f64)> {
    let scale = sh.tool.scale;
    let sm = 0.5 * (arc.s0 + arc.s1);
    let h = 1e-6 * (arc.s1 - arc.s0);
    let pm = sh.eval(arc.cand, sm);
    let tg = sub2(sh.eval(arc.cand, sm + h), sh.eval(arc.cand, sm - h));
    let l = norm2(tg);
    if l.is_nan() || l <= 0.0 {
        return None;
    }
    let tu = mul2(tg, 1.0 / l);
    let nl = [-tu[1], tu[0]];
    let (alo, ahi) = (arc.s0.min(arc.s1), arc.s0.max(arc.s1));
    let mut clear = f64::INFINITY;
    for (c, poly) in sh.polys.iter().enumerate() {
        for k in 0..poly.len() - 1 {
            let (q0, q1) = (poly[k], poly[k + 1]);
            if c == arc.cand && q0.0.max(q1.0) >= alo && q0.0.min(q1.0) <= ahi {
                continue;
            }
            let d = sub2(q1.1, q0.1);
            let l2 = dot2(d, d);
            let w = if l2 > 0.0 {
                (dot2(sub2(pm, q0.1), d) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            clear = clear.min(dist2(pm, lerp2(q0.1, q1.1, w)));
        }
    }
    let delta = (2e-6 * scale).min(0.25 * clear).max(1e-9 * scale);
    Some((pm, tu, nl, delta))
}

/// Match the crossings on the two sides of an arc. Across an arc the crossings differ only by
/// pairs the arc's contours fold in or out (consecutive crossings close together on one side,
/// absent on the other; several when contours' shadows coincide). Matched by dynamic programming
/// over the two ordered lists: a crossing matched with one on the other side, or a consecutive
/// pair left out. Returns each side's ids: `Some(k)` for the `k`-th matched sheet, `None` for a
/// crossing of a fold pair.
#[allow(clippy::type_complexity)]
fn match_sides(l: &[Hit], r: &[Hit]) -> Option<(Vec<Option<usize>>, Vec<Option<usize>>)> {
    let (n, m) = (l.len(), r.len());
    let inf = f64::INFINITY;
    let mut dp = vec![vec![inf; m + 1]; n + 1];
    // 0 match, 1 pair out of l, 2 pair out of r
    let mut how = vec![vec![0u8; m + 1]; n + 1];
    dp[0][0] = 0.0;
    for i in 0..=n {
        for k in 0..=m {
            if i == 0 && k == 0 {
                continue;
            }
            let mut best = (inf, 0u8);
            if i >= 1 && k >= 1 {
                let c = dp[i - 1][k - 1] + norm(sub(l[i - 1].p, r[k - 1].p));
                if c < best.0 {
                    best = (c, 0);
                }
            }
            if i >= 2 {
                let c = dp[i - 2][k] + norm(sub(l[i - 2].p, l[i - 1].p));
                if c < best.0 {
                    best = (c, 1);
                }
            }
            if k >= 2 {
                let c = dp[i][k - 2] + norm(sub(r[k - 2].p, r[k - 1].p));
                if c < best.0 {
                    best = (c, 2);
                }
            }
            dp[i][k] = best.0;
            how[i][k] = best.1;
        }
    }
    if !dp[n][m].is_finite() {
        return None;
    }
    let (mut il, mut ir) = (vec![None; n], vec![None; m]);
    let (mut i, mut k) = (n, m);
    let mut pairs = Vec::new();
    while i > 0 || k > 0 {
        match how[i][k] {
            0 => {
                pairs.push((i - 1, k - 1));
                i -= 1;
                k -= 1;
            }
            1 => i -= 2,
            _ => k -= 2,
        }
    }
    pairs.reverse();
    for (id, (a, b)) in pairs.into_iter().enumerate() {
        il[a] = Some(id);
        ir[b] = Some(id);
    }
    Some((il, ir))
}

/// What an end of a group is: a matched sheet, or a crossing of a fold pair (with its point, to
/// find its contour).
#[derive(Clone, Copy, Debug)]
enum Key {
    Sheet(usize),
    Fold(V3),
}

impl Key {
    fn same(&self, o: &Key) -> bool {
        matches!((self, o), (Key::Sheet(a), Key::Sheet(b)) if a == b)
    }
}

fn key(h: &[Hit], ids: &[Option<usize>], i: usize) -> Key {
    match ids[i] {
        Some(k) => Key::Sheet(k),
        // the crossing's own point: it converges onto its contour (a face made of paths has two
        // contours, the edges where the paths along it enter and leave it)
        None => Key::Fold(h[i].p),
    }
}

/// The group ends of one side as `(value, sheet id, is start)`.
fn side_ends(
    h: &[Hit],
    ids: &[Option<usize>],
    len: f64,
    t0: f64,
    t1: f64,
) -> Vec<(f64, Key, bool)> {
    let mut out = Vec::new();
    for (a, b) in groups(h, len) {
        out.push((h[a].s + t0, key(h, ids, a), true));
        out.push((h[b].s + t1, key(h, ids, b), false));
    }
    out
}

fn analyse(
    sh: &Shadow,
    curves: &[ContactCurve],
    ob: &mut Orbits,
    ai: usize,
    arc: &Arc,
    t0: f64,
    t1: f64,
) -> Result<Plan> {
    let mut plan = Plan::default();
    if let Cand::Line { .. } = sh.cands[arc.cand] {
        return Ok(plan);
    }
    let Some((pm, tu, nl, delta)) = arc_probe(sh, arc) else {
        return Ok(plan);
    };
    let off = mul2(tu, 0.3 * delta);
    let hl = ob.hits_near(add2(pm, mul2(nl, delta)), off)?;
    let hr = ob.hits_near(sub2(pm, mul2(nl, delta)), off)?;
    if hl.len() > 2 || hr.len() > 2 {
        plan.multi = true;
    }
    if hl.is_empty() && hr.is_empty() {
        return Ok(plan);
    }
    let (il, ir) = match_sides(&hl, &hr).ok_or_else(|| {
        SweepError::Envelope(
            "two folds of the tool's outline coincide along a path of the motion".into(),
        )
    })?;
    let len = t1 - t0;
    let el = side_ends(&hl, &il, len, t0, t1);
    let er = side_ends(&hr, &ir, len, t0, t1);
    if std::env::var_os("OCCT_SWEEP_DEBUG_ARCS").is_some() {
        eprintln!(
            "arc {ai} {:?} {:.4}..{:.4} at {pm:?}: left {:?} right {:?}",
            sh.cands[arc.cand],
            arc.s0,
            arc.s1,
            hl.iter()
                .map(|h| (h.face, (h.s * 1e4).round() / 1e4))
                .collect::<Vec<_>>(),
            hr.iter()
                .map(|h| (h.face, (h.s * 1e4).round() / 1e4))
                .collect::<Vec<_>>()
        );
    }
    // the sheet behind each key
    let contour_src = |p: V3| -> Result<usize> {
        // the contour (the arc's own candidate, or one whose shadow coincides with it) nearest
        // the fold pair
        let sm = 0.5 * (arc.s0 + arc.s1);
        let mut best = (f64::INFINITY, 0usize);
        for k in 0..contour_sources(sh, ai).len() {
            let c = contour_point(sh, curves, ai, k, sm)?;
            let d = norm(sub(c, p));
            if d < best.0 {
                best = (d, k);
            }
        }
        Ok(best.1)
    };
    let sheet_of = |key: Key| -> Result<Sheet> {
        Ok(match key {
            Key::Fold(p) => Sheet::Contour {
                src: contour_src(p)?,
            },
            Key::Sheet(id) => {
                let k = il.iter().position(|&x| x == Some(id)).expect("matched id");
                Sheet::Face {
                    face: hl[k].face,
                    uv: hl[k].uv,
                }
            }
        })
    };
    // over a meet curve the two sides' sets are the same but for a span of no length, where the
    // start and end places meet: no wall
    let meet_arc = matches!(sh.cands[arc.cand], Cand::Meet { .. });
    // symmetric difference of the two sides' sets, by a sweep over their ends; an end both
    // sides share (the same sheet, start or end) cancels
    let mut ev: Vec<(f64, Key, bool, bool)> = Vec::new(); // value, key, start, left
    ev.extend(el.iter().map(|&(v, k, st)| (v, k, st, true)));
    ev.extend(er.iter().map(|&(v, k, st)| (v, k, st, false)));
    ev.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut in_l, mut in_r) = (false, false);
    let mut open: Option<(Key, bool, bool)> = None;
    for &(_, k, st, left) in &ev {
        if left {
            in_l = st;
        } else {
            in_r = st;
        }
        let x = in_l != in_r;
        match (x, open) {
            (true, None) => open = Some((k, st, left)),
            (false, Some((ok, ost, oleft))) => {
                open = None;
                if (ok.same(&k) && ost == st && oleft != left) || meet_arc {
                    continue;
                }
                plan.walls.push(WallPiece {
                    arc: ai,
                    lo: End {
                        sheet: sheet_of(ok)?,
                        t: if ost { t0 } else { t1 },
                    },
                    hi: End {
                        sheet: sheet_of(k)?,
                        t: if st { t0 } else { t1 },
                    },
                });
            }
            (true, Some(_)) => open = Some((k, st, left)),
            (false, None) => {}
        }
    }
    // a crossing that is a group end on one side only: its sheet is cut along the arc
    let role = |e: &[(f64, Key, bool)], id: usize| e.iter().any(|x| x.1.same(&Key::Sheet(id)));
    let nmatched = il.iter().filter(|x| x.is_some()).count();
    for id in 0..nmatched {
        let (a, b) = (role(&el, id), role(&er, id));
        if a != b {
            let k = il.iter().position(|&x| x == Some(id)).expect("matched id");
            plan.casts.push(Cast {
                arc: ai,
                face: hl[k].face,
                uv: hl[k].uv,
                tau: 0.5 * (arc.s0 + arc.s1),
                start: k % 2 == 0,
            });
        }
    }
    Ok(plan)
}

/// Probes along each arc on both sides, this far off it (of the tool's size), and how many.
const MEET_PROBE: f64 = 1e-6;
const MEET_PROBES: usize = 24;

/// The curves where the tool's start and end places meet ([`crate::meet`]): found where the gap
/// between two consecutive intervals of a path, less the motion's length, changes sign between
/// neighbouring probes along an arc (bisected to the crossing, whose exit and next entry seed the
/// curve), then followed to their ends. A meet curve that reaches no arc (a closed loop inside a
/// cell) is not found here; the path grid certifying the solid refuses it.
fn find_meets(sh: &Shadow, ob: &mut Orbits, len: f64) -> Result<Vec<crate::meet::MeetCurve>> {
    let tl = sh.tool;
    let scale = tl.scale;
    let fr = sh.fr;
    let map = crate::meet::Rigid::of_trsf(&motion_trsf(&fr, len));
    let delta = MEET_PROBE * scale;
    let gaps = |h: &[Hit]| -> Vec<f64> {
        (1..h.len() / 2)
            .map(|i| h[2 * i].s - h[2 * i - 1].s - len)
            .collect()
    };
    // A meet's point on its trailing face `fa` is in that face's box and in the image of the
    // leading face `fb`'s box, its point on `fb` in `fb`'s box and in the preimage of `fa`'s; its
    // ends are on contours or edges of those faces at those points. So only arcs of such faces
    // that come near those boxes are probed, and none when no two boxes meet (the tool's start
    // and end places apart).
    let inv = map.inverse();
    let fbox: Vec<Option<[f64; 6]>> = tl
        .faces
        .iter()
        .map(|f| {
            let mut b = occt_bnd::bnd_box::BndBox::new();
            occt_bnd::brep_bnd_lib::add(f.face.as_shape(), &mut b, false)
                .ok()
                .and_then(|_| b.get().ok())
                .map(|(x0, y0, z0, x1, y1, z1)| {
                    let g = 1e-6 * scale;
                    [x0 - g, y0 - g, z0 - g, x1 + g, y1 + g, z1 + g]
                })
        })
        .collect();
    let meet_box = |a: [f64; 6], b: [f64; 6]| -> Option<[f64; 6]> {
        let c = [
            a[0].max(b[0]),
            a[1].max(b[1]),
            a[2].max(b[2]),
            a[3].min(b[3]),
            a[4].min(b[4]),
            a[5].min(b[5]),
        ];
        (c[0] <= c[3] && c[1] <= c[4] && c[2] <= c[5]).then_some(c)
    };
    let mut near: Vec<Vec<[f64; 6]>> = vec![Vec::new(); tl.faces.len()];
    for (fa, ba) in fbox.iter().enumerate() {
        for (fb, bb) in fbox.iter().enumerate() {
            let (Some(ba), Some(bb)) = (ba, bb) else {
                // a face without a box: every arc of it may hold an end
                near[fa].push([
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                ]);
                continue;
            };
            if let Some(ia) = meet_box(*ba, map.box_image(*bb)) {
                near[fa].push(ia);
            }
            if let Some(ib) = meet_box(*bb, inv.box_image(*ba)) {
                near[fb].push(ib);
            }
        }
    }
    if near.iter().all(|n| n.is_empty()) {
        return Ok(Vec::new());
    }
    let off_box = |x: V3, b: &[f64; 6]| -> f64 {
        let mut d2 = 0.0;
        for a in 0..3 {
            let e = (b[a] - x[a]).max(x[a] - b[3 + a]).max(0.0);
            d2 += e * e;
        }
        d2.sqrt()
    };
    let mut out: Vec<crate::meet::MeetCurve> = Vec::new();
    let (mut dbg_probes, mut dbg_cross, mut dbg_bis) = (0, 0, 0);
    for arc in &sh.all_arcs {
        let faces: Vec<usize> = match sh.cands[arc.cand] {
            Cand::Line { .. } | Cand::Meet { .. } => continue,
            Cand::Contact { curve, .. } => vec![sh.curves[curve].face],
            Cand::Edge { edge, .. } => tl.edges[edge].sides.iter().map(|(f, _)| *f).collect(),
        };
        if faces.iter().all(|&f| near[f].is_empty()) {
            continue;
        }
        // the arc's points at the probes, and the longest chord between them: the arc comes
        // within that of a box if any of its points does
        let pts: Vec<V3> = (0..=MEET_PROBES)
            .map(|k| {
                let s = arc.s0 + (arc.s1 - arc.s0) * k as f64 / MEET_PROBES as f64;
                cand_point(sh, &sh.curves, &sh.cands[arc.cand], s)
            })
            .collect::<Result<_>>()?;
        let chord = pts
            .windows(2)
            .map(|w| norm(sub(w[1], w[0])))
            .fold(0.0, f64::max);
        let close = faces.iter().any(|&f| {
            near[f]
                .iter()
                .any(|b| pts.iter().any(|&x| off_box(x, b) <= chord + 1e-6 * scale))
        });
        if !close {
            continue;
        }
        let (r0, r1) = sh.cands[arc.cand].range();
        let (rl, rh) = (r0.min(r1), r0.max(r1));
        let ht = 1e-6 * (arc.s1 - arc.s0).abs();
        for side in [1.0, -1.0] {
            let mut probes: Vec<(V2, Option<Vec<Hit>>)> = Vec::with_capacity(MEET_PROBES);
            for k in 0..MEET_PROBES {
                let s = arc.s0 + (arc.s1 - arc.s0) * (k as f64 + 0.5) / MEET_PROBES as f64;
                let pm = sh.eval(arc.cand, s);
                let tg = sub2(
                    sh.eval(arc.cand, (s + ht).clamp(rl, rh)),
                    sh.eval(arc.cand, (s - ht).clamp(rl, rh)),
                );
                let l = norm2(tg);
                if l.is_nan() || l <= 0.0 {
                    probes.push((pm, None));
                    continue;
                }
                let q = add2(pm, mul2([-tg[1] / l, tg[0] / l], side * delta));
                dbg_probes += 1;
                probes.push((q, ob.hits(q)?));
            }
            for w in probes.windows(2) {
                let ((qa, Some(ha)), (qb, Some(hb))) = (&w[0], &w[1]) else {
                    continue;
                };
                if ha.len() != hb.len() || ha.len() < 4 {
                    continue;
                }
                let (ga, gb) = (gaps(ha), gaps(hb));
                for i in 0..ga.len() {
                    if ga[i].signum() == gb[i].signum() {
                        continue;
                    }
                    dbg_cross += 1;
                    // bisect along the segment between the probes
                    let (mut lo, mut hi, mut glo) = (0.0, 1.0, ga[i]);
                    let mut at: Option<Vec<Hit>> = None;
                    for _ in 0..60 {
                        let m = 0.5 * (lo + hi);
                        dbg_bis += 1;
                        let Some(hm) = ob.hits(lerp2(*qa, *qb, m))? else {
                            break;
                        };
                        if hm.len() != ha.len() {
                            break;
                        }
                        let gm = gaps(&hm)[i];
                        if gm.signum() == glo.signum() {
                            lo = m;
                            glo = gm;
                        } else {
                            hi = m;
                        }
                        at = Some(hm);
                    }
                    let _ = (lo, hi);
                    let Some(h) = at else {
                        continue;
                    };
                    let (entry, exit) = (&h[2 * i + 2], &h[2 * i + 1]);
                    let seed = [entry.uv[0], entry.uv[1], exit.uv[0], exit.uv[1]];
                    // already traced: the entry on a known curve's start points
                    let known = out.iter().any(|m| {
                        m.fa == entry.face
                            && m.fb == exit.face
                            && m.nodes.windows(2).any(|nw| {
                                let pa = tl.faces[m.fa].point(nw[0][0], nw[0][1]);
                                let pb = tl.faces[m.fa].point(nw[1][0], nw[1][1]);
                                let d = sub(pb, pa);
                                let l2 = dot(d, d);
                                let wv = if l2 > 0.0 {
                                    (dot(sub(entry.p, pa), d) / l2).clamp(0.0, 1.0)
                                } else {
                                    0.0
                                };
                                norm(sub(entry.p, add(pa, mul(d, wv)))) <= 1e-4 * scale
                            })
                    });
                    if known {
                        continue;
                    }
                    if let Some(m) =
                        crate::meet::trace(tl, &fr, sh.sref, map, entry.face, exit.face, seed)?
                    {
                        out.push(m);
                    }
                }
            }
        }
    }
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        eprintln!(
            "meets: {} probes, {} crossings, {} bisect hits",
            dbg_probes, dbg_cross, dbg_bis
        );
    }
    Ok(out)
}

/// The 3D point of a candidate at its parameter.
fn cand_point(sh: &Shadow, curves: &[ContactCurve], c: &Cand, t: f64) -> Result<V3> {
    let tl = sh.tool;
    match *c {
        Cand::Contact { curve, .. } => {
            let cc = &curves[curve];
            let f = &tl.faces[cc.face];
            let uv = cc.eval(f, &sh.fr, t);
            Ok(f.point(uv[0], uv[1]))
        }
        Cand::Edge { edge, .. } => Ok(tl.edges[edge].point(t)),
        Cand::Line { .. } => Err(SweepError::Construction(
            "a side of the window has no contour".into(),
        )),
        Cand::Meet { .. } => Err(SweepError::Construction(
            "where the tool's start and end places meet is no contour".into(),
        )),
    }
}

/// The contours over an arc: its own candidate over the arc's range, the arcs of other candidates
/// over the same piece of shadow, and the candidates whose shadows coincide with its own.
fn contour_sources(sh: &Shadow, ai: usize) -> Vec<(Cand, f64, f64)> {
    let arc = &sh.all_arcs[ai];
    let mut out = Vec::new();
    // each arc over this piece of shadow, with the candidates dropped as coinciding with its own
    // (a face made of paths has several edges over one shadow: the arc of one of them can stand
    // for an edge whose own candidate was dropped as an alias of another arc's)
    for b in std::iter::once(arc).chain(&sh.arc_aliases[ai]) {
        out.push((sh.cands[b.cand].clone(), b.s0, b.s1));
        let (a0, a1) = sh.cands[b.cand].range();
        for c in &sh.aliases[b.cand] {
            let (c0, c1) = c.range();
            let at = |s: f64| c0 + (c1 - c0) * (s - a0) / (a1 - a0);
            out.push((c.clone(), at(b.s0), at(b.s1)));
        }
    }
    out
}

/// The point of contour `src` over arc `ai` at the arc's parameter `t`: the arc's own candidate,
/// or the point of another contour with the same shadow (found by Newton along it, from the
/// proportional parameter either way round; it projects with non-zero speed).
fn contour_point(
    sh: &Shadow,
    curves: &[ContactCurve],
    ai: usize,
    src: usize,
    t: f64,
) -> Result<V3> {
    let arc = &sh.all_arcs[ai];
    if src == 0 {
        return cand_point(sh, curves, &sh.cands[arc.cand], t);
    }
    let srcs = contour_sources(sh, ai);
    let (al, b0, b1) = &srcs[src];
    let (b0, b1) = (*b0, *b1);
    let q = sh.eval(arc.cand, t);
    let proj =
        |x: f64| -> Result<V2> { Ok(sh.fr.project(cand_point(sh, curves, al, x)?, sh.sref).0) };
    // which way round the other contour runs: the nearer of the two proportional guesses, or
    // on an arc whose ends are one point of the shadow (a closed contour, where near its ends
    // both guesses are near), as decided inside the arc
    let w = (t - arc.s0) / (arc.s1 - arc.s0);
    let (g1, g2) = (b0 + (b1 - b0) * w, b1 + (b0 - b1) * w);
    let looped =
        dist2(sh.eval(arc.cand, arc.s0), sh.eval(arc.cand, arc.s1)) <= VERTEX_TOL * sh.tool.scale;
    let mut same = dist2(proj(g2)?, q) - dist2(proj(g1)?, q);
    if looped {
        same = 0.0;
        for wk in [0.3, 0.7] {
            let qk = sh.eval(arc.cand, arc.s0 + (arc.s1 - arc.s0) * wk);
            same += dist2(proj(b1 + (b0 - b1) * wk)?, qk) - dist2(proj(b0 + (b1 - b0) * wk)?, qk);
        }
    }
    let guess = if same >= 0.0 { g1 } else { g2 };
    // Contours that coincide at proportional parameters (the two ends of a box about a turn's
    // axis through its middle) are met there exactly. Newton is not needed, and where the
    // shadow runs back on itself (its speed zero at the end of an arc) it would settle only to
    // the square root of the precision and leave the samples too rough to fit.
    let pg = cand_point(sh, curves, al, guess)?;
    if dist2(sh.fr.project(pg, sh.sref).0, q) <= 1e-13 * sh.tool.scale {
        return Ok(pg);
    }
    let mut x = guess;
    let (lo, hi) = (b0.min(b1), b0.max(b1));
    let h = 1e-7 * (hi - lo);
    for _ in 0..60 {
        let p = proj(x)?;
        let (xa, xb) = ((x - h).max(lo), (x + h).min(hi));
        let d = mul2(sub2(proj(xb)?, proj(xa)?), 1.0 / (xb - xa));
        let den = dot2(d, d);
        if den.is_nan() || den <= 0.0 {
            break;
        }
        let step = dot2(sub2(p, q), d) / den;
        x = (x - step).clamp(lo, hi);
        if step.abs() <= 1e-15 * (hi - lo) {
            break;
        }
    }
    let mut p = cand_point(sh, curves, al, x)?;
    if dist2(sh.fr.project(p, sh.sref).0, q) > 1e-9 * sh.tool.scale {
        // Newton strayed (a contour parameterized unevenly against the arc's, round a closed
        // shadow where its two ends meet): every point of the contour on `q`, the one nearest
        // the proportional guess
        let d = |x: f64| -> f64 { proj(x).map_or(f64::INFINITY, |r| dist2(r, q)) };
        let m = 128;
        let hs = (hi - lo) / m as f64;
        let ds: Vec<f64> = (0..=m).map(|i| d(lo + hs * i as f64)).collect();
        let g = 0.5 * (5f64.sqrt() - 1.0);
        let mut best: Option<f64> = None;
        for i in 0..=m {
            if (i > 0 && ds[i] > ds[i - 1]) || (i < m && ds[i] > ds[i + 1]) {
                continue;
            }
            let (mut l, mut h) = (
                (lo + hs * (i as f64 - 1.0)).max(lo),
                (lo + hs * (i as f64 + 1.0)).min(hi),
            );
            for _ in 0..200 {
                let (xa, xb) = (h - g * (h - l), l + g * (h - l));
                if d(xa) < d(xb) {
                    h = xb;
                } else {
                    l = xa;
                }
            }
            let xm = 0.5 * (l + h);
            if d(xm) <= 1e-9 * sh.tool.scale
                && best.is_none_or(|bx| (xm - guess).abs() < (bx - guess).abs())
            {
                best = Some(xm);
            }
        }
        if let Some(bx) = best {
            p = cand_point(sh, curves, al, bx)?;
        }
    }
    if dist2(sh.fr.project(p, sh.sref).0, q) > 1e-9 * sh.tool.scale {
        return Err(SweepError::Envelope(
            "a contour whose shadow coincides with another could not be followed".into(),
        ));
    }
    Ok(p)
}

/// The exact point of a sheet over an arc at the arc's parameters `taus` (sorted), with its
/// face parameters: the contour itself, or the face's crossing solved by continuation from the
/// middle outwards.
fn lifted(
    sh: &Shadow,
    curves: &[ContactCurve],
    ai: usize,
    sheet: Sheet,
    taus: &[f64],
) -> Result<Vec<Lifted>> {
    let arc = &sh.all_arcs[ai];
    match sheet {
        Sheet::Contour { src } => taus
            .iter()
            .map(|&t| Ok((None, contour_point(sh, curves, ai, src, t)?)))
            .collect(),
        Sheet::Face { face, uv } => {
            let sc = SheetCurve::trace(sh, arc, face, uv, 0.5 * (arc.s0 + arc.s1))?;
            taus.iter()
                .map(|&t| sc.at_tau(sh, t).map(|(uv, p)| (Some((face, uv)), p)))
                .collect()
        }
    }
}

/// Derivatives of a curve and its pcurve by its parameter at its two ends.
type EndTangents = ((V2, V3), (V2, V3));

/// A curve fitted through exact points: its 3D B-spline, the pcurve on its face when it has one,
/// and the curve's parameter at each sample.
struct Fit {
    c3: BSplineCurve,
    c2: Option<BSplineCurve2d>,
    /// Parameters of the samples `taus[2k]`.
    par: Vec<f64>,
    taus: Vec<f64>,
    pts: Vec<V3>,
    err: f64,
}

/// Fit a cubic spline in arc length through `2n + 1` exact samples of `eval` over `[a, b]`,
/// clamped to tangents from one-sided differences, checked at the midpoints (3D curve, and the
/// face along the pcurve) to `tol`; `n` doubles until it holds.
fn fit(
    eval: &dyn Fn(&[f64]) -> Result<Vec<Lifted>>,
    face: Option<&FaceGeom>,
    a: f64,
    b: f64,
    tol: f64,
    n0: usize,
    ends: Option<EndTangents>,
) -> Result<Fit> {
    let mut n = n0.max(4);
    loop {
        let d = 1e-5 * (b - a);
        let grid: Vec<f64> = (1..2 * n)
            .map(|k| a + (b - a) * k as f64 / (2 * n) as f64)
            .collect();
        let mut taus: Vec<f64> = vec![a];
        if ends.is_none() {
            taus.extend([a + d, a + 2.0 * d]);
        }
        taus.extend(&grid);
        if ends.is_none() {
            taus.extend([b - 2.0 * d, b - d]);
        }
        taus.push(b);
        let all = eval(&taus)?;
        let m = all.len();
        let uv_of = |k: usize| all[k].0.map(|x| x.1);
        let tangent = |i0: usize, i1: usize, i2: usize, h: f64| -> (Option<V2>, V3) {
            let p = mul(
                add(
                    add(mul(all[i0].1, -3.0), mul(all[i1].1, 4.0)),
                    mul(all[i2].1, -1.0),
                ),
                1.0 / (2.0 * h),
            );
            let uv = match (uv_of(i0), uv_of(i1), uv_of(i2)) {
                (Some(x), Some(y), Some(z)) => Some([
                    (-3.0 * x[0] + 4.0 * y[0] - z[0]) / (2.0 * h),
                    (-3.0 * x[1] + 4.0 * y[1] - z[1]) / (2.0 * h),
                ]),
                _ => None,
            };
            (uv, p)
        };
        let ((ta2, ta3), (tb2, tb3)) = match ends {
            Some(((ua, pa), (ub, pb))) => ((Some(ua), pa), (Some(ub), pb)),
            None => {
                // where the curve stops at the end (its speed in the arc's parameter zero: an
                // alias that runs on past the fold of the arc's own contour), the three-point
                // derivative is noise of either sign; the way in is then the chord to the next
                // sample, `p(a + d) − p(a)` being `p″d²/2` there
                let mean = norm(sub(all[m - 1].1, all[0].1)) / (b - a);
                let robust = |t: (Option<V2>, V3), i0: usize, i1: usize, h: f64| {
                    if norm(t.1) > 1e-4 * mean {
                        return t;
                    }
                    let p = mul(sub(all[i1].1, all[i0].1), 1.0 / h);
                    let uv = match (uv_of(i0), uv_of(i1)) {
                        (Some(x), Some(y)) => Some([(y[0] - x[0]) / h, (y[1] - x[1]) / h]),
                        _ => None,
                    };
                    (uv, p)
                };
                (
                    robust(tangent(0, 1, 2, d), 0, 1, d),
                    robust(tangent(m - 1, m - 2, m - 3, -d), m - 1, m - 2, -d),
                )
            }
        };
        // the samples proper: a, grid, b
        let skip = if ends.is_none() { 3 } else { 1 };
        let mut idx = vec![0usize];
        idx.extend(skip..skip + grid.len());
        idx.push(m - 1);
        let ss: Vec<f64> = idx.iter().map(|&k| taus[k]).collect();
        let p_all: Vec<V3> = idx.iter().map(|&k| all[k].1).collect();
        let uv_all: Vec<Option<V2>> = idx.iter().map(|&k| uv_of(k)).collect();
        let mut par = vec![0.0; n + 1];
        let mut mid = vec![0.0; n];
        for k in 0..n {
            let (pa, pmid, pb) = (p_all[2 * k], p_all[2 * k + 1], p_all[2 * k + 2]);
            let l1 = norm(sub(pb, pa));
            let (h1, h2) = (norm(sub(pmid, pa)), norm(sub(pb, pmid)));
            let l = ((4.0 * (h1 + h2) - l1) / 3.0).max(1e-14 * tol);
            par[k + 1] = par[k] + l;
            mid[k] = par[k] + l * h1 / (h1 + h2).max(1e-300);
        }
        let len = par[n];
        if len.is_nan() || len <= 0.0 {
            return Err(SweepError::Construction(
                "a lifted curve has no length".into(),
            ));
        }
        let parn: Vec<f64> = par.iter().map(|p| p / len).collect();
        let ps: Vec<V3> = (0..=n).map(|k| p_all[2 * k]).collect();
        let s3 = norm(ta3).max(1e-300);
        let e3 = norm(tb3).max(1e-300);
        let r3 = Interpolator::<3>::with_parameters(&ps, &parn, false, 1e-14 * tol)
            .ok()
            .and_then(|mut it| {
                it.load_ends(mul(ta3, len / s3), mul(tb3, len / e3), false)
                    .ok()?;
                it.perform().ok()?;
                it.result().cloned()
            });
        let r2 = match (face, uv_all.iter().all(|x| x.is_some()), ta2, tb2) {
            (Some(_), true, Some(t2a), Some(t2b)) => {
                let uvs: Vec<V2> = (0..=n).map(|k| uv_all[2 * k].expect("uv")).collect();
                Interpolator::<2>::with_parameters(&uvs, &parn, false, 1e-14)
                    .ok()
                    .and_then(|mut it| {
                        it.load_ends(mul2(t2a, len / s3), mul2(t2b, len / e3), false)
                            .ok()?;
                        it.perform().ok()?;
                        it.result().cloned()
                    })
            }
            _ => None,
        };
        if let Some(r3) = r3 {
            let k3: Vec<f64> = r3.knots.iter().map(|k| k * len).collect();
            let c3 = BSplineCurve::new(
                r3.poles.iter().map(|p| pnt(*p)).collect(),
                k3,
                r3.mults.clone(),
                r3.degree,
                false,
            )
            .map_err(cons("lifted curve"))?;
            let c2 = match &r2 {
                Some(r2) => Some(
                    BSplineCurve2d::new(
                        r2.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
                        r2.knots.iter().map(|k| k * len).collect(),
                        r2.mults.clone(),
                        r2.degree,
                        false,
                    )
                    .map_err(cons("lifted pcurve"))?,
                ),
                None => None,
            };
            let mut err = 0.0f64;
            for k in 0..n {
                let pm = p_all[2 * k + 1];
                let q3 = from_pnt(&c3.value(mid[k]).map_err(cons("lifted curve"))?);
                err = err.max(norm(sub(q3, pm)));
                if let (Some(c2), Some(f)) = (&c2, face) {
                    let q2 = c2.value(mid[k]).map_err(cons("lifted pcurve"))?;
                    err = err.max(norm(sub(f.point(q2.x(), q2.y()), pm)));
                }
            }
            let pcurve_ok = face.is_none() || c2.is_some();
            if std::env::var_os("OCCT_SWEEP_DEBUG_FIT").is_some() {
                eprintln!("  fit n {n} err {err:.2e} pcurve {pcurve_ok} range {a}..{b}");
            }
            if err <= tol && pcurve_ok {
                return Ok(Fit {
                    c3,
                    c2,
                    par,
                    taus: ss,
                    pts: p_all,
                    err,
                });
            }
        }
        if n >= 2048 {
            return Err(SweepError::Accuracy(
                "a curve of the layered sweep could not be fitted within 1e-7 of the tool's size"
                    .into(),
            ));
        }
        n *= 2;
    }
}

/// `p` carried by the motion to time `t`.
fn moved(fr: &Frame, t: f64, p: V3) -> V3 {
    from_pnt(&pnt(p).transformed(&motion_trsf(fr, t)))
}

/// A wall over `arc` between the ends `lo` and `hi`: the orbit surface over one of the two curves
/// (the *base*: a contour when either end is one, as a contour is followed exactly by the arc's
/// own parameter), trimmed by the other.
///
/// The other curve is fitted by its own parametrization: the arc's parameter for a contour, and
/// for a face's sheet its length (a sheet may run into a fold of its face at an end of the arc,
/// where it moves like `√τ` in the arc's parameter). Its pcurve on the wall is solved point by
/// point: the base's parameter of the point on the same path, and the span along the path.
#[allow(clippy::too_many_arguments)]
fn wall(
    sh: &Shadow,
    curves: &[ContactCurve],
    arc: &Arc,
    seed_tau: f64,
    w: &WallPiece,
    t_lo: f64,
    t_hi: f64,
    tol: f64,
) -> Result<Option<Shape>> {
    let fr = sh.fr;
    let scale = sh.tool.scale;
    let sref = sh.sref;
    let (a, b) = (arc.s0.min(arc.s1), arc.s0.max(arc.s1));
    let base_is_lo =
        matches!(w.lo.sheet, Sheet::Contour { .. }) || !matches!(w.hi.sheet, Sheet::Contour { .. });
    let (base, other) = if base_is_lo {
        ((w.lo.sheet, t_lo), (w.hi.sheet, t_hi))
    } else {
        ((w.hi.sheet, t_hi), (w.lo.sheet, t_lo))
    };
    // the base, by the arc's parameter
    let ev_base = |ts: &[f64]| -> Result<Vec<Lifted>> {
        Ok(lifted(sh, curves, w.arc, base.0, ts)?
            .into_iter()
            .map(|(_, p)| (None, moved(&fr, base.1, p)))
            .collect())
    };
    let f_b = fit(&ev_base, None, a, b, tol, 8, None)?;
    // the other curve, with the arc's parameter of each sample
    let sc = match other.0 {
        Sheet::Face { face, uv } => Some(SheetCurve::trace(sh, arc, face, uv, seed_tau)?),
        Sheet::Contour { .. } => None,
    };
    let taus_seen = std::cell::RefCell::new(Vec::<(f64, f64)>::new());
    let ev_other = |ws: &[f64]| -> Result<Vec<Lifted>> {
        match &sc {
            Some(sc) => ws
                .iter()
                .map(|&x| {
                    let (_, p, tau) = sc.at(sh, x)?;
                    taus_seen.borrow_mut().push((x, tau));
                    Ok((None, moved(&fr, other.1, p)))
                })
                .collect(),
            None => {
                taus_seen.borrow_mut().extend(ws.iter().map(|&x| (x, x)));
                Ok(lifted(sh, curves, w.arc, other.0, ws)?
                    .into_iter()
                    .map(|(_, p)| (None, moved(&fr, other.1, p)))
                    .collect())
            }
        }
    };
    let f_o = match &sc {
        Some(sc) => fit(
            &ev_other,
            None,
            0.0,
            sc.length(),
            tol,
            8,
            Some(moved_ends(&fr, other.1, sc.end_tangents(sh)?)),
        )?,
        None => fit(&ev_other, None, a, b, tol, 8, None)?,
    };
    // the arc's parameter of each of the other curve's samples
    let tau_of = |x: f64| -> f64 {
        taus_seen
            .borrow()
            .iter()
            .find(|e| e.0 == x)
            .map_or(f64::NAN, |e| e.1)
    };
    // the span along the path from `pl` up to `ph`
    let span = |pl: V3, ph: V3| -> f64 {
        match fr {
            Frame::Linear { d, .. } => dot(sub(ph, pl), d) / dot(d, d),
            _ => {
                let sl = fr.project(pl, sref).1;
                let mut sh_ = fr.project(ph, sl).1;
                // (a span is never negative: one a hair below zero, where the two curves meet,
                // is zero within the fit, not a whole turn less)
                if let Frame::Axial { .. } = fr {
                    if sh_ < sl - 1e-6 {
                        sh_ += 2.0 * std::f64::consts::PI;
                    }
                }
                sh_ - sl
            }
        }
    };
    // the base's parameter at an arc parameter (between its samples), then on the same path as
    // `p` exactly: nearest in the shadow
    let nb = f_b.par.len() - 1;
    let base_tau: Vec<f64> = (0..=nb).map(|k| f_b.taus[2 * k]).collect();
    let base_c3 = &f_b.c3;
    let pcurve_point = |tau: f64, p: V3| -> Result<V2> {
        let k = base_tau.partition_point(|t| *t <= tau).clamp(1, nb) - 1;
        let (lo, hi) = (f_b.par[k.saturating_sub(1)], f_b.par[(k + 2).min(nb)]);
        let q = fr.project(p, sref).0;
        let d = |u: f64| -> f64 {
            match base_c3.value(u) {
                Ok(x) => dist2(fr.project(from_pnt(&x), sref).0, q),
                Err(_) => f64::INFINITY,
            }
        };
        let (mut l, mut h) = (lo, hi);
        let g = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..100 {
            let (x, y) = (h - g * (h - l), l + g * (h - l));
            if d(x) < d(y) {
                h = y;
            } else {
                l = x;
            }
        }
        let u = 0.5 * (l + h);
        let pb = from_pnt(&base_c3.value(u).map_err(cons("wall"))?);
        let v = if base_is_lo {
            span(pb, p)
        } else {
            -span(p, pb)
        };
        Ok([u, v])
    };
    let no = f_o.par.len() - 1;
    let mut uv2: Vec<V2> = Vec::with_capacity(no + 1);
    for k in 0..=no {
        let x = f_o.taus[2 * k];
        uv2.push(pcurve_point(tau_of(x), f_o.pts[2 * k])?);
    }
    // the ends are on the arc's ends, where the base's parameter is its own end
    let (u0, u1) = (f_b.par[0], f_b.par[nb]);
    let end_span = |pb: V3, po: V3| {
        if base_is_lo {
            span(pb, po)
        } else {
            -span(po, pb)
        }
    };
    uv2[0] = [u0, end_span(f_b.pts[0], f_o.pts[0])];
    uv2[no] = [
        u1,
        end_span(f_b.pts[f_b.pts.len() - 1], f_o.pts[f_o.pts.len() - 1]),
    ];
    let speed = norm(fr.velocity(f_b.pts[f_b.pts.len() / 2])).max(1e-300);
    let (vmin, vmax) = uv2
        .iter()
        .fold((0.0f64, 0.0f64), |m, x| (m.0.min(x[1]), m.1.max(x[1])));
    if (vmax - vmin) * speed <= 1e-9 * scale {
        return Ok(None);
    }
    let wrong_side = if base_is_lo { -vmin } else { vmax };
    if wrong_side * speed > 1e-7 * scale {
        if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
            for (k, p) in uv2.iter().enumerate() {
                eprintln!("  pcurve {k}: {p:?} tau {}", tau_of(f_o.taus[2 * k]));
            }
        }
        return Err(SweepError::Envelope(
            "two sheets of the layered sweep cross over an arc of the arrangement".into(),
        ));
    }
    for p in &mut uv2 {
        p[1] = if base_is_lo {
            p[1].max(0.0)
        } else {
            p[1].min(0.0)
        };
    }
    let (v_lo, v_hi) = if base_is_lo { (0.0, vmax) } else { (vmin, 0.0) };
    let (surf, terr) = crate::envelope::wall_surface(&fr, base_c3, v_lo, v_hi)?;
    if terr.is_some_and(|e| e > 1e-13) {
        return Err(SweepError::Accuracy(
            "the motion's rotation could not be represented exactly enough".into(),
        ));
    }
    // pcurve of the other curve on the wall, in the other curve's parameter: interpolated through
    // the points solved at the other curve's samples, and refined where it strays (the span can
    // change fast where the two curves meet, faster than the curves themselves): each stretch
    // whose midpoint is off the other curve by more than the tolerance gets its midpoint solved
    // and added, until every midpoint is within it
    let leno = f_o.par[no];
    let mut par_n: Vec<f64> = f_o.par.clone();
    let mut tau_n: Vec<f64> = (0..=no).map(|k| tau_of(f_o.taus[2 * k])).collect();
    let mut uv_n: Vec<V2> = uv2.clone();
    let mut err;
    let mut rounds = 0;
    let c2 = loop {
        let paro: Vec<f64> = par_n.iter().map(|p| p / leno).collect();
        let r2 = Interpolator::<2>::with_parameters(&uv_n, &paro, false, 1e-14)
            .ok()
            .and_then(|mut it| {
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| SweepError::Construction("a wall's pcurve".into()))?;
        let c2 = BSplineCurve2d::new(
            r2.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
            r2.knots.iter().map(|k| k * leno).collect(),
            r2.mults.clone(),
            r2.degree,
            false,
        )
        .map_err(cons("wall pcurve"))?;
        // checked at the midpoints between the nodes: against the other curve, and against the
        // wall's own point for it (solved as at the nodes). Only the second is the pcurve's
        // error, and only it is refined: the first also holds the two fits' own errors, which
        // no pcurve can remove (refining on it would split forever where they add up)
        err = f_b.err.max(f_o.err);
        let mut bad = Vec::new();
        for k in 0..par_n.len() - 1 {
            let wm = 0.5 * (par_n[k] + par_n[k + 1]);
            let tm = 0.5 * (tau_n[k] + tau_n[k + 1]);
            let q2 = c2.value(wm).map_err(cons("wall pcurve"))?;
            let on = from_pnt(&surf.d0(q2.x(), q2.y()).map_err(cons("wall"))?);
            let pm = from_pnt(&f_o.c3.value(wm).map_err(cons("wall"))?);
            err = err.max(norm(sub(on, pm)));
            let mut q = pcurve_point(tm, pm)?;
            q[1] = if base_is_lo {
                q[1].max(0.0)
            } else {
                q[1].min(0.0)
            };
            let onq = from_pnt(&surf.d0(q[0], q[1]).map_err(cons("wall"))?);
            // (and only where the solved point is nearer the other curve than the pcurve is:
            // a solve that lands elsewhere is no refinement)
            if norm(sub(on, onq)) > tol && norm(sub(onq, pm)) < norm(sub(on, pm)) {
                bad.push((k, wm, tm, q));
            }
        }
        rounds += 1;
        if bad.is_empty() || rounds > 12 {
            break c2;
        }
        for &(k, wm, tm, q) in bad.iter().rev() {
            par_n.insert(k + 1, wm);
            tau_n.insert(k + 1, tm);
            uv_n.insert(k + 1, q);
        }
    };
    if err > 10.0 * tol {
        return Err(SweepError::Accuracy(format!(
            "a wall of the layered sweep is {err:.1e} off its trimming curve"
        )));
    }
    let etol = (2.0 * err).max(tol);
    let bld = Builder;
    let (d0, d1) = (uv2[0][1], uv2[no][1]);
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        eprintln!(
            "  wall corners: base {:?} .. {:?}, other {:?} .. {:?} (spans {d0:.3e} {d1:.3e}, base lo {base_is_lo})",
            f_b.pts[0],
            f_b.pts[f_b.pts.len() - 1],
            f_o.pts[0],
            f_o.pts[f_o.pts.len() - 1]
        );
    }
    let pv = |p: V3| -> Vertex { MakeVertex::new(&pnt(p)) };
    let vb0 = pv(f_b.pts[0]);
    let vb1 = pv(f_b.pts[f_b.pts.len() - 1]);
    let vo0 = if d0.abs() * speed <= 1e-9 * scale {
        vb0.clone()
    } else {
        pv(f_o.pts[0])
    };
    let vo1 = if d1.abs() * speed <= 1e-9 * scale {
        vb1.clone()
    } else {
        pv(f_o.pts[f_o.pts.len() - 1])
    };
    let line2 = |p: [f64; 2], d: [f64; 2]| -> Result<HCurve2d> {
        Ok(Rc::new(Curve2d::Line(Line2d::new(Ax2d::new(
            Pnt2d::new(p[0], p[1]),
            Dir2d::new(d[0], d[1]).map_err(cons("pcurve"))?,
        )))))
    };
    let mk = |c: HCurve, va: &Vertex, vb: &Vertex, a: f64, b: f64, c2: HCurve2d| -> Result<Edge> {
        let me = MakeEdge::curve_vertices_params(&c, va, vb, a, b).map_err(|e| {
            if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
                eprintln!(
                    "wall edge {a}..{b}: {:?} vs {:?}, {:?} vs {:?}",
                    c.d0(a).ok(),
                    bt::pnt(va),
                    c.d0(b).ok(),
                    bt::pnt(vb)
                );
            }
            cons("wall edge")(e)
        })?;
        let e = me
            .edge()
            .map_err(|e| {
                if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
                    eprintln!(
                        "wall edge {a}..{b} ({:?}..{:?}): {:?} vs {:?}, {:?} vs {:?}",
                        c.first_parameter(),
                        c.last_parameter(),
                        c.d0(a).ok(),
                        bt::pnt(va),
                        c.d0(b).ok(),
                        bt::pnt(vb)
                    );
                }
                cons("wall edge")(e)
            })?
            .clone();
        bld.update_edge_pcurve(&e, Some(c2), Some(&surf), &Location::default(), etol)
            .map_err(cons("wall pcurve"))?;
        bld.update_edge_tol(&e, etol).map_err(cons("wall edge"))?;
        Ok(e)
    };
    let base_e = mk(
        Rc::new(Curve::BSpline(f_b.c3.clone())),
        &vb0,
        &vb1,
        u0,
        u1,
        line2([0.0, 0.0], [1.0, 0.0])?,
    )?;
    let other_e = mk(
        Rc::new(Curve::BSpline(f_o.c3.clone())),
        &vo0,
        &vo1,
        0.0_f64.max(f_o.par[0]),
        leno,
        Rc::new(Curve2d::BSpline(c2)),
    )?;
    // a side along the path at `u` from the base (v = 0) to the other curve (v = d), or none
    let side = |u: f64, d: f64, vb: &Vertex, vo: &Vertex| -> Result<Option<Edge>> {
        if vo.as_shape().is_same(vb.as_shape()) {
            return Ok(None);
        }
        let iso: HCurve = Rc::new(surf.u_iso(u).map_err(cons("wall side"))?);
        let (va, vz, pa, pz) = if d > 0.0 {
            (vb, vo, 0.0, d)
        } else {
            (vo, vb, d, 0.0)
        };
        Ok(Some(mk(iso, va, vz, pa, pz, line2([u, 0.0], [0.0, 1.0])?)?))
    };
    let s0 = side(u0, d0, &vb0, &vo0)?;
    let s1 = side(u1, d1, &vb1, &vo1)?;
    // counter-clockwise in (u, v): the lower curve forwards, up the side at u1, the upper curve
    // backwards, down the side at u0
    let (lower, upper) = if base_is_lo {
        (&base_e, &other_e)
    } else {
        (&other_e, &base_e)
    };
    let mut edges: Vec<Shape> = vec![lower.as_shape().clone()];
    if let Some(e) = &s1 {
        edges.push(e.as_shape().clone());
    }
    edges.push(upper.as_shape().oriented(Orientation::Reversed));
    if let Some(e) = &s0 {
        edges.push(e.as_shape().oriented(Orientation::Reversed));
    }
    let mut mw = MakeWire::new();
    for e in &edges {
        mw.add_edge(&Edge::from_shape_unchecked(e.clone()))
            .map_err(cons("wall wire"))?;
    }
    let wire = mw.wire().map_err(cons("wall wire"))?.clone();
    let mf = MakeFace::surface_wire(&surf, &wire, true).map_err(cons("wall face"))?;
    let face = mf.face_result().map_err(cons("wall face"))?.clone();
    Ok(Some(face.as_shape().clone()))
}

/// End derivatives of a curve carried by the motion to time `t` (the pcurve's part unchanged).
fn moved_ends(fr: &Frame, t: f64, e: EndTangents) -> EndTangents {
    let o = moved(fr, t, [0.0; 3]);
    let mv = |v: V3| sub(moved(fr, t, v), o);
    ((e.0 .0, mv(e.0 .1)), (e.1 .0, mv(e.1 .1)))
}

/// `∫∫ F du dv` over a face, by Green's theorem on its boundary pcurves (`G = ∫ F du` from the
/// face's lowest `u`): Gauss–Legendre on every edge, and inside `G`.
fn face_integral(face: &Face, f: &dyn Fn(f64, f64) -> f64) -> Result<f64> {
    const X: [f64; 8] = [
        -0.960_289_856_497_536_3,
        -0.796_666_477_413_626_7,
        -0.525_532_409_916_329,
        -0.183_434_642_495_649_8,
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const W: [f64; 8] = [
        0.101_228_536_290_376_26,
        0.222_381_034_453_374_47,
        0.313_706_645_877_887_3,
        0.362_683_783_378_362,
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_47,
        0.101_228_536_290_376_26,
    ];
    let (umin, umax, _, _) =
        occt_bnd::brep_bnd_lib::uv_bounds(face).map_err(cons("face bounds"))?;
    let ur = (umax - umin).max(1e-300);
    let g = |u: f64, v: f64| -> f64 {
        let m = (((u - umin).abs() / ur) * 12.0).ceil().max(1.0) as usize;
        let h = (u - umin) / m as f64;
        let mut s = 0.0;
        for i in 0..m {
            let c = umin + h * (i as f64 + 0.5);
            for k in 0..8 {
                s += W[k] * f(c + 0.5 * h * X[k], v);
            }
        }
        s * 0.5 * h
    };
    let mut total = 0.0;
    let mut ex = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        if !bt::degenerated(&e) {
            let (c2, a, b, _) = bt::curve_on_surface(&e, face);
            let c2 = c2.ok_or_else(|| SweepError::Construction("an edge has no pcurve".into()))?;
            let (a, b) = if e.as_shape().orientation() == Orientation::Reversed {
                (b, a)
            } else {
                (a, b)
            };
            // panels: two per knot span of a spline pcurve (the integrand is only piecewise
            // smooth across its knots), else 24
            let (lo, hi) = (a.min(b), a.max(b));
            let mut cuts: Vec<f64> = vec![lo];
            let spline = match &*c2 {
                Curve2d::BSpline(bs) => Some(bs),
                Curve2d::Trimmed(tc) => match &**tc.basis_curve() {
                    Curve2d::BSpline(bs) => Some(bs),
                    _ => None,
                },
                _ => None,
            };
            if let Some(bs) = spline {
                cuts.extend(bs.knots().iter().copied().filter(|k| *k > lo && *k < hi));
            }
            cuts.push(hi);
            let mut pts: Vec<f64> = Vec::new();
            if cuts.len() == 2 {
                pts.extend((0..=24).map(|i| lo + (hi - lo) * i as f64 / 24.0));
            } else {
                for w in cuts.windows(2) {
                    pts.extend([w[0], 0.5 * (w[0] + w[1])]);
                }
                pts.push(hi);
            }
            let sign = if b < a { -1.0 } else { 1.0 };
            for w in pts.windows(2) {
                let h = w[1] - w[0];
                let c = 0.5 * (w[0] + w[1]);
                for k in 0..8 {
                    let t = c + 0.5 * h * X[k];
                    let (p, d) = crate::tool::uv_d1(&c2, t);
                    total += sign * W[k] * g(p[0], p[1]) * d[1] * 0.5 * h;
                }
            }
        }
        ex.next();
    }
    Ok(total)
}

/// The swept solid by layers, or `None` when no path meets the tool more than once (the
/// envelope's single-interval route applies then, and its refusal stands).
pub(crate) fn layered_solid(
    tl: &Tool,
    fr: &Frame,
    t0: f64,
    t1: f64,
    window: [f64; 4],
) -> Result<Option<Shape>> {
    let r = layered_solid_traced(tl, fr, t0, t1, window);
    match &r {
        Err(e) if !e.to_string().contains(CLOSED_MEET) => {
            // a build that failed may have missed a meet curve closed inside a cell (which the
            // tracer, starting from arcs, cannot reach): say so when there is one
            if closed_meet_inside_a_cell(tl, fr, window, t1 - t0).unwrap_or(false) {
                return Err(SweepError::Envelope(format!(
                    "{CLOSED_MEET}, touching no contour or edge (a tool with a cavity slid by less than the cavity's width), which the layered sweep does not take yet"
                )));
            }
            r
        }
        _ => r,
    }
}

/// The start of the reason a sweep whose start and end places meet along a closed curve is
/// refused with.
pub(crate) const CLOSED_MEET: &str = "the tool's start and end places meet along a closed curve";

/// Whether the tool's start and end places meet along a curve that lies inside a cell of the
/// arrangement, apart from every meet curve the tracer found. Inside a cell the gaps between a
/// path's crossings with the tool change smoothly; a meet curve is where one of them, less the
/// motion's length, changes sign. From a grid of paths, each path with a gap is followed in one
/// direction until the gap's sign changes or the path's crossings change (it reaches an arc of
/// the cell): a sign change first, crossed by no traced meet curve, is a meet curve the tracer
/// did not reach. Every path inside a closed meet loop finds it so, whichever way it goes. A loop
/// smaller than the grid can be missed: the build is refused then too, with its own reason.
fn closed_meet_inside_a_cell(tl: &Tool, fr: &Frame, window: [f64; 4], len: f64) -> Result<bool> {
    let sh = crate::shadow::build_arrangement(tl, *fr, window)?;
    let mut ob = Orbits::new(tl, *fr, sh.sref)?.with_contours(&sh.curves);
    let meets = find_meets(&sh, &mut ob, len)?;
    let gaps = |h: &[Hit]| -> Vec<f64> {
        (1..h.len() / 2)
            .map(|i| h[2 * i].s - h[2 * i - 1].s - len)
            .collect()
    };
    let tol = 1e-7 * tl.scale;
    let faces_of = |h: &[Hit]| -> Vec<usize> { h.iter().map(|x| x.face).collect() };
    let crossed = |a: V2, b: V2| -> bool {
        meets.iter().any(|m| {
            m.qs.windows(2).any(|w| {
                let (r, s2) = (sub2(b, a), sub2(w[1], w[0]));
                let den = cross2(r, s2);
                if den == 0.0 {
                    return false;
                }
                let d = sub2(w[0], a);
                let (t, u) = (cross2(d, s2) / den, cross2(d, r) / den);
                (-1e-9..=1.0 + 1e-9).contains(&t) && (-1e-9..=1.0 + 1e-9).contains(&u)
            })
        })
    };
    let n = 24;
    let (wx, wy) = (window[1] - window[0], window[3] - window[2]);
    let step = 1.0 / 512.0;
    for i in 1..n {
        for j in 1..n {
            let q = [
                window[0] + wx * i as f64 / n as f64,
                window[2] + wy * j as f64 / n as f64,
            ];
            let Some(h0) = ob.hits(q)? else { continue };
            let g0 = gaps(&h0);
            if g0.iter().all(|g| g.abs() <= tol) || g0.is_empty() {
                continue;
            }
            let f0 = faces_of(&h0);
            // along +x of the window: the first change of the crossings or of a gap's sign
            let mut k = 1;
            loop {
                let qk = [q[0] + wx * step * k as f64, q[1]];
                if qk[0] > window[1] {
                    break;
                }
                let Some(hk) = ob.hits(qk)? else { break };
                if faces_of(&hk) != f0 {
                    break;
                }
                let gk = gaps(&hk);
                if gk
                    .iter()
                    .zip(&g0)
                    .any(|(a, b)| a.abs() > tol && b.abs() > tol && (a > &0.0) != (b > &0.0))
                {
                    if !crossed(q, qk) {
                        return Ok(true);
                    }
                    break;
                }
                k += 1;
            }
        }
    }
    Ok(false)
}

/// [`layered_solid`] as traced, before a failure is explained.
fn layered_solid_traced(
    tl: &Tool,
    fr: &Frame,
    t0: f64,
    t1: f64,
    window: [f64; 4],
) -> Result<Option<Shape>> {
    let scale = tl.scale;
    let tol = 1e-7 * scale;
    let sh = crate::shadow::build_arrangement(tl, *fr, window)?;
    let sref = sh.sref;
    let mut ob = Orbits::new(tl, *fr, sref)?.with_contours(&sh.curves);
    let len = t1 - t0;
    crate::timing::mark("layered: arrangement");
    // the curves where the start and end places meet, arcs of the arrangement too
    let meets = find_meets(&sh, &mut ob, len)?;
    let sh = if meets.is_empty() {
        sh
    } else {
        if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
            for m in &meets {
                eprintln!(
                    "meet: faces {} {} nodes {} from {:?} to {:?}",
                    m.fa,
                    m.fb,
                    m.nodes.len(),
                    m.qs[0],
                    m.qs[m.qs.len() - 1]
                );
            }
        }
        let sh = crate::shadow::build_arrangement_meets(tl, *fr, window, meets)?;
        ob = Orbits::new(tl, *fr, sref)?.with_contours(&sh.curves);
        crate::timing::mark("layered: meets");
        sh
    };
    // 1. the orbit test and the plan, arc by arc
    let mut plans = Vec::with_capacity(sh.all_arcs.len());
    let mut multi = false;
    for (ai, arc) in sh.all_arcs.iter().enumerate() {
        let p = analyse(&sh, &sh.curves, &mut ob, ai, arc, t0, t1)?;
        multi |= p.multi;
        plans.push(p);
    }
    if !multi {
        return Ok(None);
    }
    let curves = &sh.curves;
    let split = split_tool(tl, fr, true)?;
    let mut max_tol = split.max_tol;
    crate::timing::mark("layered: plans");
    // 2. cast curves, as edges on their faces
    let mut casts: Vec<Vec<(Edge, bool)>> = vec![Vec::new(); tl.faces.len()];
    let bld = Builder;
    for c in plans.iter().flat_map(|p| p.casts.iter()) {
        let arc = &sh.all_arcs[c.arc];
        if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
            eprintln!(
                "cast: arc {:?} {}..{} face {} start {}",
                sh.cands[arc.cand], arc.s0, arc.s1, c.face, c.start
            );
        }
        let (a, b) = (arc.s0.min(arc.s1), arc.s0.max(arc.s1));
        let f = &tl.faces[c.face];
        if let Cand::Meet { curve, .. } = sh.cands[arc.cand] {
            // the cast is the meet curve's own point on the face: the start's on its trailing
            // face, the end's on its leading face
            let m = &sh.meets[curve];
            let on_a = c.start && c.face == m.fa;
            if !on_a && (c.start || c.face != m.fb) {
                return Err(SweepError::Envelope(
                    "a group changes across a meet curve at a crossing that is not one of its own"
                        .into(),
                ));
            }
            let ev = |ws: &[f64]| -> Result<Vec<Lifted>> {
                Ok(ws
                    .iter()
                    .map(|&w| {
                        let (y, pa) = m.point(tl, fr, sref, w);
                        if on_a {
                            (Some((c.face, [y[0], y[1]])), pa)
                        } else {
                            let uv = [y[2], y[3]];
                            (Some((c.face, uv)), f.point(uv[0], uv[1]))
                        }
                    })
                    .collect())
            };
            let ft = fit(&ev, Some(f), a, b, tol, 8, None)?;
            let c3: HCurve = Rc::new(Curve::BSpline(ft.c3.clone()));
            let len3 = ft.par[ft.par.len() - 1];
            let me = MakeEdge::curve_params(&c3, 0.0, len3).map_err(cons("cast edge"))?;
            let e = me.edge().map_err(cons("cast edge"))?.clone();
            let etol = (2.0 * ft.err).max(tol);
            max_tol = max_tol.max(etol);
            if let Some(c2) = ft.c2 {
                bld.update_edge_pcurve_face(&e, Some(Rc::new(Curve2d::BSpline(c2))), &f.face, etol)
                    .map_err(cons("cast pcurve"))?;
            }
            bld.update_edge_tol(&e, etol).map_err(cons("cast edge"))?;
            casts[c.face].push((e, c.start));
            continue;
        }
        let sc = SheetCurve::trace(&sh, arc, c.face, c.uv, c.tau)?;
        let ev = |ws: &[f64]| -> Result<Vec<Lifted>> {
            ws.iter()
                .map(|&w| sc.at(&sh, w).map(|(uv, p, _)| (Some((c.face, uv)), p)))
                .collect()
        };
        let ft = fit(
            &ev,
            Some(f),
            0.0,
            sc.length(),
            tol,
            8,
            Some(sc.end_tangents(&sh)?),
        )?;
        let _ = (a, b);
        let c3: HCurve = Rc::new(Curve::BSpline(ft.c3.clone()));
        let len3 = ft.par[ft.par.len() - 1];
        let me = MakeEdge::curve_params(&c3, 0.0, len3).map_err(cons("cast edge"))?;
        let e = me.edge().map_err(cons("cast edge"))?.clone();
        let etol = (2.0 * ft.err).max(tol);
        max_tol = max_tol.max(etol);
        if let Some(c2) = ft.c2 {
            bld.update_edge_pcurve_face(&e, Some(Rc::new(Curve2d::BSpline(c2))), &f.face, etol)
                .map_err(cons("cast pcurve"))?;
        }
        bld.update_edge_tol(&e, etol).map_err(cons("cast edge"))?;
        casts[c.face].push((e, c.start));
        let _ = &ft.taus;
    }
    crate::timing::mark("layered: casts");
    // 3. sheets: pieces split along the casts, kept where a probe finds a group end
    let speed_tol = 1e-6 * scale;
    let mut faces: Vec<Shape> = Vec::new();
    let mut flux = 0.0;
    // a constant added to `s` that makes `s + shift` positive on every sheet (it cancels: every
    // path has as many group starts as ends)
    let s_shift = {
        let mut lo = f64::INFINITY;
        for p in tl.samples(16) {
            lo = lo.min(fr.project(p, sref).1);
        }
        -(lo + t0.min(t1)) + 1.0
    };
    for (pieces, start) in [(&split.trailing, true), (&split.leading, false)] {
        for (fi, face_casts) in casts.iter().enumerate() {
            let mine: Vec<&Face> = pieces
                .iter()
                .filter(|(_, k)| *k == fi)
                .map(|(f, _)| f)
                .collect();
            if mine.is_empty() {
                continue;
            }
            let tools: Vec<Shape> = face_casts
                .iter()
                .filter(|(_, st)| *st == start)
                .map(|(e, _)| e.as_shape().clone())
                .collect();
            let parts: Vec<Face> = if tools.is_empty() {
                mine.iter().map(|f| (*f).clone()).collect()
            } else {
                let mut sp = Splitter::new();
                sp.set_arguments(mine.iter().map(|f| f.as_shape().clone()).collect());
                sp.set_tools(tools);
                sp.perform();
                if sp.has_errors() {
                    return Err(SweepError::Construction(
                        "a face of the tool could not be split along the sheets' boundaries".into(),
                    ));
                }
                let mut out = Vec::new();
                let mut ex = Explorer::find(sp.shape(), ShapeEnum::Face);
                while ex.more() {
                    out.push(Face::from_shape_unchecked(ex.current().clone()));
                    ex.next();
                }
                out
            };
            let fg = &tl.faces[fi];
            for part in parts {
                // a group end? three interior probes must agree
                let mut votes = Vec::new();
                // the three points of a dozen where the paths cross the face most steeply (a
                // path that grazes the face, near its contour, is met unreliably)
                let mut cand: Vec<(f64, V2)> = crate::occlusion::interior_points(&part, 12)
                    .or_else(|_| crate::occlusion::interior_points(&part, 3))?
                    .into_iter()
                    .map(|uv| {
                        let (p, su, sv) = fg.d1(uv[0], uv[1]);
                        let n = cross(su, sv);
                        let v = fr.velocity(p);
                        let c = dot(n, v).abs() / (norm(n) * norm(v)).max(1e-300);
                        (c, uv)
                    })
                    .collect();
                cand.sort_by(|a, b| b.0.total_cmp(&a.0));
                for &(_, uv) in cand.iter().take(3) {
                    let x = fg.point(uv[0], uv[1]);
                    let (q, s) = fr.project(x, sref);
                    let h = ob.hits_near(q, [1e-9 * scale, 0.7e-9 * scale])?;
                    let Some(i) = (0..h.len())
                        .min_by(|&i, &j| (h[i].s - s).abs().total_cmp(&(h[j].s - s).abs()))
                    else {
                        return Err(SweepError::Envelope(
                            "a probe of a sheet found no crossing of its own path".into(),
                        ));
                    };
                    if norm(sub(h[i].p, x)) > speed_tol {
                        if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
                            eprintln!(
                                "probe missed: face {fi} x {x:?} q {q:?} s {s}: {:?}",
                                h.iter().map(|h| (h.face, h.s, h.p)).collect::<Vec<_>>()
                            );
                        }
                        return Err(SweepError::Envelope(
                            "a probe of a sheet missed its own crossing".into(),
                        ));
                    }
                    let g = groups(&h, len);
                    votes.push(g.iter().any(|&(a, b)| if start { a == i } else { b == i }));
                }
                if votes.iter().any(|v| *v != votes[0]) {
                    return Err(SweepError::Envelope(
                        "a piece of a sheet is a group boundary in part only (a gap between two intervals equals the motion's length inside it)".into(),
                    ));
                }
                if !votes[0] {
                    continue;
                }
                let t = if start { t0 } else { t1 };
                // (`n · V` keeps one sign on a piece, which lies between contours: integrated
                // signed, the integrand stays smooth across the contours outside the piece that
                // the inner integral of Green's theorem runs over)
                let fl = face_integral(&part, &|u, v| {
                    let (p, su, sv) = fg.d1(u, v);
                    let n = cross(su, sv);
                    (fr.project(p, sref).1 + t + s_shift) * dot(n, fr.velocity(p))
                })?;
                flux += if start { -fl.abs() } else { fl.abs() };
                let loc = Location::new(&motion_trsf(fr, t));
                faces.push(part.as_shape().moved(&loc));
            }
        }
    }
    crate::timing::mark("layered: sheets");
    // 4. walls
    for p in &plans {
        for w in &p.walls {
            let arc = &sh.all_arcs[w.arc];
            if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
                eprintln!(
                    "wall: arc {:?} {}..{} lo {:?} hi {:?}",
                    sh.cands[arc.cand], arc.s0, arc.s1, w.lo, w.hi
                );
            }
            // An arc whose two ends are one point of the shadow (a contour's loop from a point
            // where it crosses itself) has its wall's two sides on one path; where they overlap
            // they are one edge between the wall and itself. Two walls, over the arc's halves,
            // make that edge one the sewing joins between two faces.
            let mid = 0.5 * (arc.s0 + arc.s1);
            let looped = dist2(sh.eval(arc.cand, arc.s0), sh.eval(arc.cand, arc.s1))
                <= VERTEX_TOL * sh.tool.scale;
            let halves = if looped {
                vec![Arc { s1: mid, ..*arc }, Arc { s0: mid, ..*arc }]
            } else {
                vec![*arc]
            };
            for half in &halves {
                if let Some(f) = wall(&sh, curves, half, mid, w, w.lo.t, w.hi.t, tol)? {
                    faces.push(f);
                }
            }
        }
    }
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        eprintln!(
            "layered: {} arcs, {} casts, {} walls, {} faces",
            sh.all_arcs.len(),
            plans.iter().map(|p| p.casts.len()).sum::<usize>(),
            plans.iter().map(|p| p.walls.len()).sum::<usize>(),
            faces.len()
        );
    }
    crate::timing::mark("layered: walls");
    // 5. sew and certify
    let solid = sew_solid(&faces, max_tol, scale)?;
    crate::timing::mark("layered: sewn");
    let v = crate::volume::volume(&solid, fr, 1e-9)?;
    let expect = flux;
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        eprintln!(
            "layered: volume {v} flux {expect} ({:.2e})",
            (v - expect).abs() / expect.abs()
        );
    }
    if v.is_nan() || (v - expect).abs() > 1e-6 * expect.abs() {
        return Err(SweepError::Envelope(format!(
            "the layered sweep does not bound the volume its sheets sweep (it has {v:.9}, its sheets {expect:.9})"
        )));
    }
    crate::timing::mark("layered: volume certified");
    certify_paths(&solid, fr, sref, t0, t1, &sh)?;
    crate::timing::mark("layered: paths certified");
    Ok(Some(solid))
}

/// The solid's crossings with a grid of paths over the shadow against the exact `S(q)`.
/// Whether the path through `q` crosses the swept solid (`ob_r`) where the exact sweep of the
/// tool (`ob`) does: `Ok(false)` when it grazes either and says nothing.
#[allow(clippy::too_many_arguments)]
fn path_agrees(
    ob: &mut Orbits,
    ob_r: &mut Orbits,
    fr: &Frame,
    q: V2,
    sref: f64,
    t0: f64,
    t1: f64,
    scale: f64,
) -> Result<bool> {
    let (Some(h), Some(hr)) = (ob.hits(q)?, ob_r.hits(q)?) else {
        return Ok(false);
    };
    let mut want = Vec::new();
    for (a, z) in groups(&h, t1 - t0) {
        want.push(h[a].s + t0);
        want.push(h[z].s + t1);
    }
    let got: Vec<f64> = hr.iter().map(|x| x.s).collect();
    let speed = norm(fr.velocity(fr.lift(q, sref))).max(1e-300);
    let ok = want.len() == got.len()
        && want.iter().zip(&got).all(|(w, g)| {
            let mut d = w - g;
            if fr.is_axial() {
                d -= 2.0 * std::f64::consts::PI * (d / (2.0 * std::f64::consts::PI)).round();
            }
            d.abs() * speed <= 1e-6 * scale
        });
    if !ok {
        return Err(SweepError::Envelope(format!(
            "the layered sweep disagrees with the exact sweep along a path ({} crossings, the motion makes {})",
            got.len(),
            want.len()
        )));
    }
    Ok(true)
}

/// Runs the certifying paths are met in, each with its own copy of the tool and the solid: a
/// fixed number, so that neither the work nor the answer depends on the machine's cores.
const PATH_RUNS: usize = 3;

fn certify_paths(
    solid: &Shape,
    fr: &Frame,
    sref: f64,
    t0: f64,
    t1: f64,
    sh: &Shadow,
) -> Result<()> {
    let scale = sh.tool.scale;
    let sref_r = if fr.is_axial() {
        sref + 0.5 * (t0 + t1)
    } else {
        sref
    };
    // the shadow's box, from the arcs
    let mut b = [
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ];
    for poly in &sh.polys {
        for (_, q) in poly {
            b[0] = b[0].min(q[0]);
            b[1] = b[1].max(q[0]);
            b[2] = b[2].min(q[1]);
            b[3] = b[3].max(q[1]);
        }
    }
    let n = 17;
    let (ja, jb) = (0.381966011250105, 0.267949192431123);
    let mut qs: Vec<V2> = Vec::with_capacity(n * n);
    for i in 0..n {
        for j in 0..n {
            qs.push([
                b[0] + (b[1] - b[0]) * ((i as f64 + ja) / n as f64),
                b[2] + (b[3] - b[2]) * ((j as f64 + jb) / n as f64),
            ]);
        }
    }
    // the paths are independent: each run meets them with its own intersectors (the results
    // come back in order, so the first disagreement reported is the same on any number of cores)
    // (the tools hold caches no two threads may share: each run of paths builds its own from the
    // shapes; there are PATH_RUNS runs whatever the number of cores, so the work and the answer
    // are the same on any machine, the setup not growing with the cores)
    let tool_shape = sh.tool.shape.clone();
    let curves = &sh.curves;
    let fr_c = *fr;
    let runs = PATH_RUNS;
    let mut chunks: Vec<Vec<V2>> = qs
        .chunks(qs.len().div_ceil(runs))
        .map(|c| c.to_vec())
        .collect();
    let per_run: Vec<Result<Vec<bool>>> = occt_parallel::map_mut(
        true,
        true,
        &mut chunks,
        &mut (),
        || (),
        |_, _, run| -> Result<Vec<bool>> {
            let (tool, res) = (Tool::new(&tool_shape)?, Tool::new(solid)?);
            let mut ob = Orbits::new(&tool, fr_c, sref)?.with_contours(curves);
            let mut ob_r = Orbits::new(&res, fr_c, sref_r)?;
            run.iter()
                .map(|q| path_agrees(&mut ob, &mut ob_r, &fr_c, *q, sref, t0, t1, scale))
                .collect()
        },
    );
    let mut out: Vec<Result<bool>> = Vec::new();
    for r in per_run {
        match r {
            Ok(v) => out.extend(v.into_iter().map(Ok)),
            Err(e) => out.push(Err(e)),
        }
    }
    let mut checked = 0;
    for r in out {
        if r? {
            checked += 1;
        }
    }
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        eprintln!("layered: {checked} paths agree");
    }
    Ok(())
}
