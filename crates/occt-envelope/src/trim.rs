//! Trimming the raw boundary: on every patch, the regions whose points bound the swept solid.
//!
//! The trimming curves are global: every crossing curve of [`crate::ssi`] (seen by each of its
//! two patches through one pre-image, or twice by a patch crossing itself) and every glue
//! between patch sides (seen by both sides). On each patch's parameter rectangle the curves it
//! sees are cut where they cross each other and where crossing curves end on sides; the cuts of
//! a curve from all the patches that see it are merged, so that the pieces of a curve are the
//! same everywhere and become one shared edge of the solid. Whether a point of the raw boundary
//! bounds the swept solid changes only across those curves, so every piece is classified as in
//! [`crate::planar`]: a point just to its left and one just to its right (in the parameter
//! plane) are mapped onto the patch and tested — a point bounds the solid iff, stepped a hair
//! along the normal each way, exactly one side is swept. The pieces with a bounding region on
//! one side only are kept, oriented with that region on their left, and chained into the loops
//! of the patch's trimmed faces. The side of the normal the solid lies on is recorded, so each
//! face is oriented outward.

use crate::motion::{norm, sub, V3};
use crate::patch::{normal, Side};
use crate::ssi::Traced;
use std::f64::consts::PI;

pub type P2 = [f64; 2];

/// A global trimming curve.
#[derive(Clone, Copy, Debug)]
pub enum GKind {
    /// Traced crossing curve `c`, by its parameter (chord length) over `[0, len]`.
    Pre { c: usize },
    /// Glue `g`, by the fraction `t ∈ [0, 1]` along its first side (`g.a` of `g.pa`, in the
    /// side's own direction: v for U sides, u for V sides).
    Glue { g: usize },
    /// A parameter line of `patch` (u = `at` for axis 0, v = `at` for axis 1), by the fraction
    /// along it, that splits the patch's trimmed faces where it runs through them: so that no
    /// face holds both pre-images of a crossing of its patch with itself (see
    /// [`crate::assemble`]). Seen by its patch alone, once, and used both ways.
    Iso { patch: usize, axis: usize, at: f64 },
    /// A collapsed side of `patch` (one point in space), by the fraction along the side. Seen by
    /// its patch alone; a face along it has a degenerate edge there.
    Collapsed { patch: usize, side: Side },
}

#[derive(Clone, Copy, Debug)]
pub struct GCurve {
    pub kind: GKind,
    pub len: f64,
    pub closed: bool,
}

/// A curve as a patch sees it: global curve `g`, through its pre-image or glue side `side`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LCurve {
    pub g: usize,
    pub side: usize,
}

/// An edge of a trimmed face's loop: a piece of global curve `g` seen through `side`, in the
/// loop's direction from `sa` to `sb` (global parameters).
#[derive(Clone, Copy, Debug)]
pub struct DEdge {
    pub g: usize,
    pub side: usize,
    pub sa: f64,
    pub sb: f64,
}

/// A trimmed face of a patch: its outer loop, its holes, and whether the solid's outward normal
/// is the patch's own (`Pu × Pv`).
#[derive(Clone, Debug)]
pub struct DFace {
    pub patch: usize,
    pub outer: Vec<DEdge>,
    pub holes: Vec<Vec<DEdge>>,
    pub same_sense: bool,
}

/// The trimmed boundary: global curves, their merged cuts (sorted; ends included for open
/// curves; in `[0, len)` for closed ones), and the faces.
pub struct Trimmed {
    pub curves: Vec<GCurve>,
    pub cuts: Vec<Vec<f64>>,
    pub faces: Vec<DFace>,
}

pub struct Ctx<'a> {
    pub shell: &'a crate::patch::RawShell<'a>,
    pub curves: &'a [Traced],
    pub g: Vec<GCurve>,
}

fn side_point(d: [f64; 4], s: Side, f: f64) -> P2 {
    match s {
        Side::U0 => [d[0], d[2] + f * (d[3] - d[2])],
        Side::U1 => [d[1], d[2] + f * (d[3] - d[2])],
        Side::V0 => [d[0] + f * (d[1] - d[0]), d[2]],
        Side::V1 => [d[0] + f * (d[1] - d[0]), d[3]],
    }
}

impl<'a> Ctx<'a> {
    pub fn new(shell: &'a crate::patch::RawShell<'a>, curves: &'a [Traced]) -> Ctx<'a> {
        let mut g: Vec<GCurve> =
            curves.iter().enumerate().map(|(c, t)| GCurve { kind: GKind::Pre { c }, len: t.length(), closed: t.closed }).collect();
        for gi in 0..shell.glue.len() {
            g.push(GCurve { kind: GKind::Glue { g: gi }, len: 1.0, closed: false });
        }
        for &(patch, side) in &shell.collapsed {
            g.push(GCurve { kind: GKind::Collapsed { patch, side }, len: 1.0, closed: false });
        }
        Ctx { shell, curves, g }
    }

    /// Adds a splitting parameter line (see [`GKind::Iso`]).
    pub fn add_iso(&mut self, patch: usize, axis: usize, at: f64) {
        self.g.push(GCurve { kind: GKind::Iso { patch, axis, at }, len: 1.0, closed: false });
    }

    /// The patch a local curve lies on.
    pub fn patch_of(&self, lc: LCurve) -> usize {
        match self.g[lc.g].kind {
            GKind::Pre { c } => {
                if lc.side == 0 {
                    self.curves[c].pa
                } else {
                    self.curves[c].pb
                }
            }
            GKind::Glue { g } => {
                let gl = &self.shell.glue[g];
                if lc.side == 0 {
                    gl.pa
                } else {
                    gl.pb
                }
            }
            GKind::Iso { patch, .. } | GKind::Collapsed { patch, .. } => {
                if lc.side == 0 {
                    patch
                } else {
                    usize::MAX
                }
            }
        }
    }

    /// The (u, v) of a local curve at global parameter `s`.
    pub fn uv(&self, lc: LCurve, s: f64) -> P2 {
        match self.g[lc.g].kind {
            GKind::Pre { c } => {
                let q = self.curves[c].eval(self.shell, s);
                [q[2 * lc.side], q[2 * lc.side + 1]]
            }
            GKind::Glue { g } => {
                let gl = &self.shell.glue[g];
                if lc.side == 0 {
                    side_point(self.shell.patches[gl.pa].domain(), gl.a, s)
                } else {
                    let f = if gl.flip { 1.0 - s } else { s };
                    side_point(self.shell.patches[gl.pb].domain(), gl.b, f)
                }
            }
            GKind::Iso { patch, axis, at } => {
                let d = self.shell.patches[patch].domain();
                if axis == 0 {
                    [at, d[2] + s * (d[3] - d[2])]
                } else {
                    [d[0] + s * (d[1] - d[0]), at]
                }
            }
            GKind::Collapsed { patch, side } => side_point(self.shell.patches[patch].domain(), side, s),
        }
    }

    /// Both views' (u, v) at global parameter `s` (one evaluation of a crossing curve).
    pub fn uv_both(&self, g: usize, s: f64) -> (P2, P2) {
        match self.g[g].kind {
            GKind::Pre { c } => {
                let q = self.curves[c].eval(self.shell, s);
                ([q[0], q[1]], [q[2], q[3]])
            }
            GKind::Glue { .. } => (self.uv(LCurve { g, side: 0 }, s), self.uv(LCurve { g, side: 1 }, s)),
            GKind::Iso { .. } | GKind::Collapsed { .. } => {
                let p = self.uv(LCurve { g, side: 0 }, s);
                (p, p)
            }
        }
    }

    fn d1(&self, lc: LCurve, s: f64) -> P2 {
        let c = &self.g[lc.g];
        let h = 1e-5 * c.len.max(1e-9);
        let (a, b) = if c.closed { (s - h, s + h) } else { ((s - h).max(0.0), (s + h).min(c.len)) };
        let p1 = self.uv(lc, b);
        let p0 = self.uv(lc, a);
        [(p1[0] - p0[0]) / (b - a), (p1[1] - p0[1]) / (b - a)]
    }

    /// The direction of a curve at `s` in its patch's parameters (not normalised): the guide's
    /// tangent for a crossing (see [`Traced::guide_tangent`]), the difference quotient otherwise.
    fn dir(&self, lc: LCurve, s: f64) -> P2 {
        match self.g[lc.g].kind {
            GKind::Pre { c } => {
                let t = self.curves[c].guide_tangent(s);
                [t[2 * lc.side], t[2 * lc.side + 1]]
            }
            _ => self.d1(lc, s),
        }
    }

    pub fn edge_uv(&self, e: &DEdge, w: f64) -> P2 {
        self.uv(LCurve { g: e.g, side: e.side }, e.sa + (e.sb - e.sa) * w)
    }

    /// The local curves patch `k` sees.
    fn local(&self, k: usize) -> Vec<LCurve> {
        let mut v = Vec::new();
        for gi in 0..self.g.len() {
            for side in 0..2 {
                let lc = LCurve { g: gi, side };
                if self.patch_of(lc) == k {
                    v.push(lc);
                }
            }
        }
        v
    }
}

/// Whether the raw boundary at (u, v) of patch `k` bounds the swept solid, and if so whether
/// the solid lies behind the patch's normal (outward normal = `Pu × Pv`).
fn kept(ctx: &Ctx, k: usize, uv: P2, eps: f64) -> Option<bool> {
    let p = &*ctx.shell.patches[k];
    let d = p.domain();
    if uv[0] < d[0] || uv[0] > d[1] || uv[1] < d[2] || uv[1] > d[3] {
        return None;
    }
    let x = p.eval(uv[0], uv[1]);
    let n = normal(p, uv[0], uv[1]);
    let plus = (ctx.shell.inside)([x[0] + eps * n[0], x[1] + eps * n[1], x[2] + eps * n[2]]) < 0.0;
    let minus = (ctx.shell.inside)([x[0] - eps * n[0], x[1] - eps * n[1], x[2] - eps * n[2]]) < 0.0;
    match (plus, minus) {
        (false, true) => Some(true),
        (true, false) => Some(false),
        _ => None,
    }
}

/// The distance from `y` to the patch near its point `uv0`: the foot of the perpendicular by
/// Gauss–Newton, then the offset along the normal there. None if the foot is not found.
fn sheet_distance(p: &dyn crate::patch::Patch, uv0: P2, y: crate::motion::V3) -> Option<f64> {
    use crate::motion::dot;
    let mut uv = uv0;
    for _ in 0..30 {
        let (pu, pv) = crate::patch::derivs(p, uv[0], uv[1]);
        let r = sub(y, p.eval(uv[0], uv[1]));
        let (a, b, c) = (dot(pu, pu), dot(pu, pv), dot(pv, pv));
        let (ru, rv) = (dot(pu, r), dot(pv, r));
        let det = a * c - b * b;
        // a singular foot (or NaN) gives no distance
        if det.is_nan() || det <= 0.0 {
            return None;
        }
        let du = (c * ru - b * rv) / det;
        let dv = (a * rv - b * ru) / det;
        uv = [uv[0] + du, uv[1] + dv];
        let moved = (du * du * a + 2.0 * du * dv * b + dv * dv * c).max(0.0).sqrt();
        if moved <= 1e-15 * (1.0 + norm(y)) {
            let n = normal(p, uv[0], uv[1]);
            return (norm(n) > 0.0).then(|| dot(sub(y, p.eval(uv[0], uv[1])), n).abs());
        }
    }
    None
}

/// Trims the whole raw boundary.
pub fn trim_all(ctx: &Ctx) -> Result<Trimmed, String> {
    let shell = ctx.shell;
    // the raw boundary must be closed: every side glued exactly once, or declared free
    let mut count = std::collections::HashMap::new();
    for gl in &shell.glue {
        *count.entry((gl.pa, gl.a)).or_insert(0) += 1;
        *count.entry((gl.pb, gl.b)).or_insert(0) += 1;
    }
    for &(k, sd) in shell.free.iter().chain(&shell.collapsed) {
        *count.entry((k, sd)).or_insert(0) += 1;
    }
    for k in 0..shell.patches.len() {
        for sd in [Side::U0, Side::U1, Side::V0, Side::V1] {
            if count.get(&(k, sd)).copied().unwrap_or(0) != 1 {
                return Err(format!("side {sd:?} of patch {k} is not glued exactly once"));
            }
        }
    }
    let mut cuts: Vec<Vec<f64>> = ctx.g.iter().map(|c| if c.closed { vec![] } else { vec![0.0, c.len] }).collect();
    // where a curve, as one patch sees it, may change from bounding to not: where a crossing or
    // a side's curve crosses or ends on it (not where a splitting line does)
    let mut bnds: Vec<Vec<(usize, f64)>> = vec![Vec::new(); ctx.g.len()];
    let mut events: Vec<Crossing> = Vec::new();
    for k in 0..shell.patches.len() {
        cut_patch(ctx, k, &mut cuts, &mut bnds, &mut events)?;
    }
    // merge the cuts each patch found
    for (gi, cs) in cuts.iter_mut().enumerate() {
        let c = &ctx.g[gi];
        let tol = match c.kind {
            GKind::Pre { .. } => 1e-8,
            GKind::Glue { .. } | GKind::Iso { .. } | GKind::Collapsed { .. } => 1e-9,
        };
        if c.closed {
            for x in cs.iter_mut() {
                *x = x.rem_euclid(c.len);
            }
        }
        cs.sort_by(|a, b| a.total_cmp(b));
        let mut merged: Vec<f64> = Vec::new();
        for &x in cs.iter() {
            if merged.last().is_some_and(|&m| x - m <= tol) {
                continue;
            }
            merged.push(x);
        }
        if c.closed && merged.len() > 1 && merged[0] + c.len - merged.last().unwrap() <= tol {
            merged.pop();
        }
        if !c.closed {
            // the ends stay exact
            merged[0] = 0.0;
            let n = merged.len();
            if n >= 2 && c.len - merged[n - 2] <= tol {
                merged.remove(n - 2);
            }
            *merged.last_mut().unwrap() = c.len;
        }
        *cs = merged;
    }
    let mut runs: Vec<Run> = Vec::new();
    for k in 0..shell.patches.len() {
        runs.extend(classify_runs(ctx, k, &cuts, &bnds)?);
    }
    inherit_verdicts(ctx, &bnds, &mut runs)?;
    let mut faces = Vec::new();
    for k in 0..shell.patches.len() {
        faces.extend(trim_patch(ctx, k, &runs, &events)?);
    }
    Ok(Trimmed { curves: ctx.g.clone(), cuts, faces })
}

/// The cuts patch `k` makes on the curves it sees.
fn cut_patch(ctx: &Ctx, k: usize, cuts: &mut [Vec<f64>], bnds: &mut [Vec<(usize, f64)>], events: &mut Vec<Crossing>) -> Result<(), String> {
    let d = ctx.shell.patches[k].domain();
    let sc = [d[1] - d[0], d[3] - d[2]];
    let norm2 = |p: P2| [(p[0] - d[0]) / sc[0], (p[1] - d[2]) / sc[1]];
    let lcs = ctx.local(k);
    let pres: Vec<LCurve> = lcs.iter().copied().filter(|lc| matches!(ctx.g[lc.g].kind, GKind::Pre { .. })).collect();
    // the patch's sides: glues and collapsed sides
    let glues: Vec<LCurve> =
        lcs.iter().copied().filter(|lc| matches!(ctx.g[lc.g].kind, GKind::Glue { .. } | GKind::Collapsed { .. })).collect();
    let isos: Vec<LCurve> = lcs.iter().copied().filter(|lc| matches!(ctx.g[lc.g].kind, GKind::Iso { .. })).collect();
    // a splitting line ends on the patch's sides, and is cut where a crossing curve ends on it
    // (it is laid through the tips of crossings, where their pre-images meet)
    for il in &isos {
        let GKind::Iso { axis, at, .. } = ctx.g[il.g].kind else { unreachable!() };
        for gl in &glues {
            let a = norm2(ctx.uv(*gl, 0.0));
            let b = norm2(ctx.uv(*gl, 1.0));
            for end in [0.0, 1.0] {
                let p = norm2(ctx.uv(*il, end));
                let e = [b[0] - a[0], b[1] - a[1]];
                let w = [p[0] - a[0], p[1] - a[1]];
                let t = (w[0] * e[0] + w[1] * e[1]) / (e[0] * e[0] + e[1] * e[1]);
                let dist = (w[0] - e[0] * t).hypot(w[1] - e[1] * t);
                if dist <= 1e-9 && (-1e-9..=1.0 + 1e-9).contains(&t) {
                    cuts[gl.g].push(t.clamp(0.0, 1.0));
                }
            }
        }
        let n_at = if axis == 0 { (at - d[0]) / sc[0] } else { (at - d[2]) / sc[1] };
        for lc in &pres {
            let c = &ctx.g[lc.g];
            if c.closed {
                continue;
            }
            for s_end in [0.0, c.len] {
                let p = norm2(ctx.uv(*lc, s_end));
                if (p[axis] - n_at).abs() <= 1e-9 && (1e-9..=1.0 - 1e-9).contains(&p[1 - axis]) {
                    cuts[il.g].push(p[1 - axis]);
                    bnds[il.g].push((il.side, p[1 - axis]));
                }
            }
        }
    }
    // crossing curves' ends on the sides cut the glues there
    let side_tol = 1e-9;
    for (i, lc) in pres.iter().enumerate() {
        let c = &ctx.g[lc.g];
        if c.closed {
            continue;
        }
        for &s in &[0.0, c.len] {
            let p = norm2(ctx.uv(*lc, s));
            let mut on = false;
            for gl in &glues {
                let a = norm2(ctx.uv(*gl, 0.0));
                let b = norm2(ctx.uv(*gl, 1.0));
                let e = [b[0] - a[0], b[1] - a[1]];
                let w = [p[0] - a[0], p[1] - a[1]];
                let t = (w[0] * e[0] + w[1] * e[1]) / (e[0] * e[0] + e[1] * e[1]);
                let dist = (w[0] - e[0] * t).hypot(w[1] - e[1] * t);
                if dist <= side_tol && (-side_tol..=1.0 + side_tol).contains(&t) {
                    cuts[gl.g].push(t.clamp(0.0, 1.0));
                    bnds[gl.g].push((gl.side, t.clamp(0.0, 1.0)));
                    on = true;
                }
            }
            if !on {
                // inside the patch a crossing may only end where another of its pre-images ends
                // too (a fold's tip, where the two pre-images of one crossing meet)
                let twin = pres.iter().enumerate().any(|(j, o)| {
                    let oc = &ctx.g[o.g];
                    !oc.closed
                        && [0.0, oc.len].iter().any(|&so| {
                            (j != i || so != s) && {
                                let q = norm2(ctx.uv(*o, so));
                                (q[0] - p[0]).hypot(q[1] - p[1]) <= 1e-9
                            }
                        })
                });
                // or where it runs off a side that is glued to nothing (outside the solid, so
                // nothing kept reaches it)
                let at_free = (0..2).any(|side| {
                    let v = LCurve { g: lc.g, side };
                    let pk = ctx.patch_of(v);
                    let uv = ctx.uv(v, s);
                    let d = ctx.shell.patches[pk].domain();
                    let n = [(uv[0] - d[0]) / (d[1] - d[0]), (uv[1] - d[2]) / (d[3] - d[2])];
                    [(Side::U0, n[0]), (Side::U1, 1.0 - n[0]), (Side::V0, n[1]), (Side::V1, 1.0 - n[1])]
                        .iter()
                        .any(|&(sd, gap)| gap.abs() <= side_tol && ctx.shell.free.contains(&(pk, sd)))
                });
                if !twin && !at_free {
                    return Err(format!("a crossing curve on patch {k} ends inside it (curve {} side {} at {:?})", lc.g, lc.side, ctx.uv(*lc, s)));
                }
            }
        }
    }
    // crossings among the pre-images: polylines of the traced points, refined by Newton
    let pres: Vec<LCurve> = pres.iter().chain(isos.iter()).copied().collect();
    let polys: Vec<Vec<(f64, P2)>> = pres
        .iter()
        .map(|lc| {
            let GKind::Pre { c } = ctx.g[lc.g].kind else {
                // a splitting line: straight in the parameter plane
                return (0..=64).map(|j| j as f64 / 64.0).map(|f| (f, norm2(ctx.uv(*lc, f)))).collect();
            };
            let t = &ctx.curves[c];
            let side = lc.side;
            let mut v: Vec<(f64, P2)> = t.q.iter().zip(&t.arc).map(|(q, &s)| (s, norm2([q[2 * side], q[2 * side + 1]]))).collect();
            if t.closed {
                let q = t.q[0];
                v.push((t.length(), norm2([q[2 * side], q[2 * side + 1]])));
            }
            v
        })
        .collect();
    let cell = 0.01;
    let mut grid: std::collections::HashMap<(i64, i64), Vec<(usize, usize)>> = std::collections::HashMap::new();
    for (ci, pl) in polys.iter().enumerate() {
        for j in 0..pl.len().saturating_sub(1) {
            let (a, b) = (pl[j].1, pl[j + 1].1);
            for gx in ((a[0].min(b[0]) / cell).floor() as i64)..=((a[0].max(b[0]) / cell).floor() as i64) {
                for gy in ((a[1].min(b[1]) / cell).floor() as i64)..=((a[1].max(b[1]) / cell).floor() as i64) {
                    grid.entry((gx, gy)).or_default().push((ci, j));
                }
            }
        }
    }
    let mut seen = std::collections::HashSet::new();
    for list in grid.values() {
        for x in 0..list.len() {
            for y in x + 1..list.len() {
                let (ca, ja) = list[x];
                let (cb, jb) = list[y];
                let (la, lb) = (pres[ca], pres[cb]);
                let (gca, gcb) = (&ctx.g[la.g], &ctx.g[lb.g]);
                if ca == cb && (ja as isize - jb as isize).abs() <= 1 {
                    continue;
                }
                if ca == cb && gca.closed && (ja == 0 || jb == 0) && (ja.max(jb) == polys[ca].len() - 2) {
                    continue;
                }
                let key = if (ca, ja) < (cb, jb) { (ca, ja, cb, jb) } else { (cb, jb, ca, ja) };
                if !seen.insert(key) {
                    continue;
                }
                let (a0, a1) = (polys[ca][ja], polys[ca][ja + 1]);
                let (b0, b1) = (polys[cb][jb], polys[cb][jb + 1]);
                let da = [a1.1[0] - a0.1[0], a1.1[1] - a0.1[1]];
                let db = [b1.1[0] - b0.1[0], b1.1[1] - b0.1[1]];
                let den = da[0] * db[1] - da[1] * db[0];
                if den.abs() < 1e-300 {
                    continue;
                }
                let w = [b0.1[0] - a0.1[0], b0.1[1] - a0.1[1]];
                let u = (w[0] * db[1] - w[1] * db[0]) / den;
                let v = (w[0] * da[1] - w[1] * da[0]) / den;
                if !(-1e-9..=1.0 + 1e-9).contains(&u) || !(-1e-9..=1.0 + 1e-9).contains(&v) {
                    continue;
                }
                let mut sa = a0.0 + (a1.0 - a0.0) * u;
                let mut sb = b0.0 + (b1.0 - b0.0) * v;
                // Newton on the exact pre-images
                let mut ok = false;
                // next to a cuspidal edge a crossing curve's parameters are known only along
                // the direction the patch keeps (across it they are fixed to about √ε, while the
                // point in space is fixed to rounding): failing the parameters' test, the
                // crossing is where the two points meet in space
                let pat = &*ctx.shell.patches[k];
                let mut best = (f64::INFINITY, sa, sb);
                for _ in 0..30 {
                    let pa = norm2(ctx.uv(la, sa));
                    let pb = norm2(ctx.uv(lb, sb));
                    let f = [pa[0] - pb[0], pa[1] - pb[1]];
                    if f[0].hypot(f[1]) < 1e-12 {
                        ok = true;
                        break;
                    }
                    let (ua, ub) = (ctx.uv(la, sa), ctx.uv(lb, sb));
                    let gap = norm(sub(pat.eval(ua[0], ua[1]), pat.eval(ub[0], ub[1])));
                    if gap < best.0 {
                        best = (gap, sa, sb);
                    }
                    let ta = ctx.d1(la, sa);
                    let tb = ctx.d1(lb, sb);
                    let ta = [ta[0] / sc[0], ta[1] / sc[1]];
                    let tb = [tb[0] / sc[0], tb[1] / sc[1]];
                    let det = -ta[0] * tb[1] + ta[1] * tb[0];
                    if det.abs() < 1e-300 {
                        break;
                    }
                    // ta·dsa − tb·dsb = −f
                    let dsa = (-f[0] * -tb[1] - -tb[0] * -f[1]) / det;
                    let dsb = (ta[0] * -f[1] - ta[1] * -f[0]) / det;
                    sa += dsa;
                    sb += dsb;
                }
                if !ok && best.0 <= 1e-12 * ctx.shell.size {
                    (ok, sa, sb) = (true, best.1, best.2);
                }
                if !ok {
                    continue;
                }
                let inr = |c: &GCurve, s: f64| c.closed || (s > 1e-9 * c.len && s < c.len * (1.0 - 1e-9));
                if !inr(gca, sa) || !inr(gcb, sb) {
                    continue;
                }
                let wrap = |c: &GCurve, s: f64| if c.closed { s.rem_euclid(c.len) } else { s };
                if std::env::var("ENVELOPE_DEBUG").is_ok() {
                    eprintln!("pre-image crossing on patch {k}: {:?}/{} at {sa:.6e} with {:?}/{} at {sb:.6e}, uv {:?}", gca.kind, la.side, gcb.kind, lb.side, ctx.uv(la, sa));
                }
                cuts[la.g].push(wrap(gca, sa));
                cuts[lb.g].push(wrap(gcb, sb));
                events.push(Crossing { patch: k, a: (la, wrap(gca, sa)), b: (lb, wrap(gcb, sb)) });
                let iso = |c: &GCurve| matches!(c.kind, GKind::Iso { .. });
                if !iso(gcb) {
                    bnds[la.g].push((la.side, wrap(gca, sa)));
                }
                if !iso(gca) {
                    bnds[lb.g].push((lb.side, wrap(gcb, sb)));
                }
            }
        }
    }
    Ok(())
}

/// The trimmed faces of patch `k`, from the merged cuts.
/// Whether the end of one kept piece and the start of another, `gap` apart in the patch's
/// normalised parameters, are one vertex of a trimmed face. They are when they are the same
/// cut of the patch's curves (the cuts meet to `VERTEX_GAP`), or when one recorded crossing made
/// them: next to a cuspidal edge the crossing's two parameter points differ by up to
/// `EVENT_GAP` (fixed only to about √ε across the edge), and the event, not their nearness,
/// makes them one; the gap is then only a check that the event is this one. Pieces farther
/// apart than `VERTEX_GAP` with no event between them are never joined. The vertex's tolerance
/// covers the gap as measured in space on the fitted surface ([`crate::assemble`]).
fn one_vertex(gap: f64, shared_event: impl FnOnce() -> bool) -> bool {
    gap < VERTEX_GAP || (gap < EVENT_GAP && shared_event())
}

/// Ends of kept pieces nearer than this (normalised parameters) are one cut.
const VERTEX_GAP: f64 = 1e-7;
/// The widest gap a recorded crossing may leave between the pieces it ends (normalised
/// parameters): 2.5 times the 4.3e-7 measured on the reversed tumble, with room to spare.
const EVENT_GAP: f64 = 1e-5;

/// Two curves crossing on a patch, at these parameters: one vertex of the patch's trimmed faces.
/// Next to a cuspidal edge the crossing's two parameter points can differ visibly (across the
/// edge the parameters are fixed only to about √ε while the point in space is fixed to rounding),
/// so the pieces meeting there are joined by the event, not by their parameters' closeness.
#[derive(Clone, Copy, Debug)]
struct Crossing {
    patch: usize,
    a: (LCurve, f64),
    b: (LCurve, f64),
}

/// A run of a trimming curve as patch `k` sees it: the pieces of curve `lc` from `a` to `b`
/// between two of its classification boundaries (where another curve crosses or ends on it),
/// classified once, and the verdict: `(1 | -1, sense)` kept with the solid on the run's left or
/// right, `(3, sense)` a splitting line through a kept face, `(0, _)` not kept; `None` where no
/// probe off the run settles it.
#[derive(Clone, Debug)]
pub(crate) struct Run {
    pub patch: usize,
    pub lc: LCurve,
    pub a: f64,
    pub b: f64,
    pub pieces: Vec<(f64, f64)>,
    pub verdict: Option<(i32, bool)>,
}

/// Verdicts carried along a crossing through its regular joins.
///
/// The side of a crossing that its sheets keep is constant along the crossing between events: a
/// third sheet through it, a cuspidal edge (where a crossing ends at a swallowtail's tip) or a
/// boundary. The membership function is continuous, and away from those events the solid next
/// to the crossing is the same union of the four wedges the two sheets make all along it. So one
/// conditioned probe anywhere on such an arc classifies the whole arc, and the arc is built here
/// from the trace's own events: runs end where another curve crosses or ends on them (the trim's
/// classification boundaries), and where the crossing leaves a patch across a glue the SSI
/// recorded which curve it goes on as ([`crate::ssi::Join`]). A run takes the verdict of the run
/// it joins only through a regular join: exactly one curve goes on there, no other curve crosses
/// either run at the node, and both sheets are regular there and cross transversally. Verdicts
/// never pass through a swallowtail's tip (a crossing's degenerate end has no join). Runs joined
/// that are both classified by probes must agree, or the sweep is refused.
fn inherit_verdicts(ctx: &Ctx, bnds: &[Vec<(usize, f64)>], runs: &mut [Run]) -> Result<(), String> {
    use crate::motion::{cross, dot, scale};
    let dbg = std::env::var("ENVELOPE_DEBUG").is_ok();
    // the global curve of each traced one
    let mut gof = vec![usize::MAX; ctx.curves.len()];
    for (gi, c) in ctx.g.iter().enumerate() {
        if let GKind::Pre { c } = c.kind {
            gof[c] = gi;
        }
    }
    // the runs that reach an end of their (open) crossing: (traced curve, end, side) -> run
    let mut at_end: std::collections::HashMap<(usize, usize, usize), usize> = std::collections::HashMap::new();
    for (ri, r) in runs.iter().enumerate() {
        let GKind::Pre { c } = ctx.g[r.lc.g].kind else { continue };
        let gc = &ctx.g[r.lc.g];
        if gc.closed {
            continue;
        }
        let tolc = 1e-8 * gc.len.max(1.0);
        if r.a.min(r.b) <= tolc {
            at_end.insert((c, 0, r.lc.side), ri);
        }
        if r.a.max(r.b) >= gc.len - tolc {
            at_end.insert((c, 1, r.lc.side), ri);
        }
    }
    // the node of a run at a curve's end, as its patch sees it, in space: the curve's unit
    // tangent (its own direction), its left in the sheet's tangent plane, and the patch's normal
    let frame = |lc: LCurve, end: usize| -> Option<(V3, V3, V3)> {
        let gc = &ctx.g[lc.g];
        let s = if end == 0 { 0.0 } else { gc.len };
        let k = ctx.patch_of(lc);
        let p = &*ctx.shell.patches[k];
        let d = p.domain();
        let sc = [d[1] - d[0], d[3] - d[2]];
        let uv = ctx.uv(lc, s);
        let t = ctx.dir(lc, s);
        let tn = [t[0] / sc[0], t[1] / sc[1]];
        let l = [-tn[1] * sc[0], tn[0] * sc[1]];
        let (pu, pv) = crate::patch::derivs(p, uv[0], uv[1]);
        let n = cross(pu, pv);
        if norm(n) <= 1e-9 * norm(pu) * norm(pv) {
            return None;
        }
        let tt = [pu[0] * t[0] + pv[0] * t[1], pu[1] * t[0] + pv[1] * t[1], pu[2] * t[0] + pv[2] * t[1]];
        let ll = [pu[0] * l[0] + pv[0] * l[1], pu[1] * l[0] + pv[1] * l[1], pu[2] * l[0] + pv[2] * l[1]];
        let tu = scale(tt, 1.0 / norm(tt));
        let lp = sub(ll, scale(tu, dot(ll, tu)));
        Some((tu, lp, n))
    };
    // a crossing recorded on the run at the curve's end: the node is an event
    let crossed = |lc: LCurve, end: usize| {
        let gc = &ctx.g[lc.g];
        let tolc = 1e-8 * gc.len.max(1.0);
        let s = if end == 0 { 0.0 } else { gc.len };
        bnds[lc.g].iter().any(|&(side, y)| side == lc.side && (y - s).abs() <= tolc)
    };
    // edges: (run, run, dir factor, sense flipped)
    let mut edges: Vec<(usize, usize, i32, bool)> = Vec::new();
    for (c, tc) in ctx.curves.iter().enumerate() {
        for end in 0..2 {
            let js: Vec<_> = tc.joins.iter().filter(|j| j.end == end).collect();
            let [j] = js[..] else { continue };
            if j.curve < c {
                continue; // once per join
            }
            // both sheets regular at the node and crossing there
            let node = |cc: usize, e: usize| -> Option<(V3, V3)> {
                let t = &ctx.curves[cc];
                let q = if e == 0 { t.q[0] } else { *t.q.last().unwrap() };
                let nrm = |k: usize, uv: [f64; 2]| -> Option<V3> {
                    let p = &*ctx.shell.patches[k];
                    let (pu, pv) = crate::patch::derivs(p, uv[0], uv[1]);
                    let n = cross(pu, pv);
                    let l = norm(n);
                    (l > 1e-9 * norm(pu) * norm(pv)).then(|| scale(n, 1.0 / l))
                };
                Some((nrm(t.pa, [q[0], q[1]])?, nrm(t.pb, [q[2], q[3]])?))
            };
            let regular = [(c, end), (j.curve, j.other_end)]
                .iter()
                .all(|&(cc, e)| node(cc, e).is_some_and(|(na, nb)| norm(cross(na, nb)) > 1e-9));
            if !regular {
                if dbg {
                    eprintln!("join of curve {c} end {end} and curve {} end {}: not regular", j.curve, j.other_end);
                }
                continue;
            }
            for side in 0..2 {
                let lc = LCurve { g: gof[c], side };
                let lc2 = LCurve { g: gof[j.curve], side: side ^ usize::from(j.swap) };
                let (Some(&r1), Some(&r2)) = (at_end.get(&(c, end, side)), at_end.get(&(j.curve, j.other_end, lc2.side))) else {
                    continue;
                };
                if crossed(lc, end) || crossed(lc2, j.other_end) {
                    if dbg {
                        eprintln!("join of curve {c} end {end} side {side}: another curve crosses at the node");
                    }
                    continue;
                }
                let (Some((t1, l1, n1)), Some((t2, l2, n2))) = (frame(lc, end), frame(lc2, j.other_end)) else { continue };
                // one smooth curve through the node: the two curves' own directions agree when
                // one ends there and the other starts, and are opposite when both end or start
                let sense = if end == j.other_end { -1.0 } else { 1.0 };
                let (along, lefts, normals) = (sense * dot(t1, t2), dot(l1, l2) / (norm(l1) * norm(l2)), dot(n1, n2) / (norm(n1) * norm(n2)));
                if along < 0.9 || lefts.abs() < 1e-6 || normals.abs() < 1e-6 {
                    if dbg {
                        eprintln!("join of curve {c} end {end} side {side}: frames do not match (tangents {along:.3}, lefts {lefts:.3}, normals {normals:.3})");
                    }
                    continue;
                }
                edges.push((r1, r2, if lefts > 0.0 { 1 } else { -1 }, normals < 0.0));
            }
        }
    }
    let map = |v: (i32, bool), dir: i32, flip: bool| if v.0 == 1 || v.0 == -1 { (v.0 * dir, v.1 ^ flip) } else { v };
    let same = |a: (i32, bool), b: (i32, bool)| a.0 == b.0 && (a.0 == 0 || a.1 == b.1);
    loop {
        let mut changed = false;
        for &(r1, r2, dir, flip) in &edges {
            match (runs[r1].verdict, runs[r2].verdict) {
                (Some(a), Some(b)) => {
                    if !same(map(a, dir, flip), b) {
                        return Err(format!(
                            "a crossing classifies differently on either side of a regular join (patch {} {a:?}, patch {} {b:?})",
                            runs[r1].patch, runs[r2].patch
                        ));
                    }
                }
                (Some(a), None) => {
                    runs[r2].verdict = Some(map(a, dir, flip));
                    changed = true;
                }
                (None, Some(b)) => {
                    runs[r1].verdict = Some(map(b, dir, flip));
                    changed = true;
                }
                (None, None) => {}
            }
            if dbg && changed {
                eprintln!("run on patch {} and run on patch {} joined: {:?} / {:?}", runs[r1].patch, runs[r2].patch, runs[r1].verdict, runs[r2].verdict);
            }
        }
        if !changed {
            break;
        }
    }
    if dbg {
        for r in runs.iter().filter(|r| r.verdict.is_none()) {
            eprintln!("undecided run on patch {}: {:?} side {} {}..{}", r.patch, ctx.g[r.lc.g].kind, r.lc.side, r.a, r.b);
        }
    }
    Ok(())
}

/// Classifies every run of the curves on patch `k` by probes off it (see `trim_patch`).
fn classify_runs(ctx: &Ctx, k: usize, cuts: &[Vec<f64>], bnds: &[Vec<(usize, f64)>]) -> Result<Vec<Run>, String> {
    let d = ctx.shell.patches[k].domain();
    let sc = [d[1] - d[0], d[3] - d[2]];
    let norm2 = |p: P2| [(p[0] - d[0]) / sc[0], (p[1] - d[2]) / sc[1]];
    let lcs = ctx.local(k);
    let mut out: Vec<Run> = Vec::new();
    // classify the pieces: the step off the piece (in the parameter plane) must stay clear of
    // other curves, and the step along the normal must stay well short of the crossing's other
    // sheet, which is only the in-plane step times the sine of their angle away (measured at
    // each sample, see below)
    let eps = 1e-10 * ctx.shell.size;
    for lc in &lcs {
        let c = &ctx.g[lc.g];
        let ks = &cuts[lc.g];
        let is_iso = matches!(c.kind, GKind::Iso { .. });
        // a collapsed side is one point in space: the normal step off it tells nothing, and it
        // belongs to the boundary exactly where the kept pieces beside it run into it (below)
        if matches!(c.kind, GKind::Collapsed { .. }) {
            continue;
        }
        let mut bounds = Vec::new();
        if c.closed {
            if ks.is_empty() {
                bounds.push((0.0, c.len));
            } else {
                for i in 0..ks.len() {
                    bounds.push((ks[i], if i + 1 < ks.len() { ks[i + 1] } else { ks[0] + c.len }));
                }
            }
        } else {
            for w in ks.windows(2) {
                bounds.push((w[0], w[1]));
            }
        }
        // pieces between classification boundaries form runs, each classified once along its
        // whole length (a piece cut only by a splitting line or by the other view of its curve
        // can lie wholly where classification is ill-conditioned, next to a swallowtail's tip)
        let tolc = 1e-8 * c.len.max(1.0);
        let is_bound = |x: f64| {
            bnds[lc.g].iter().any(|&(side, y)| {
                side == lc.side && {
                    let d = (x - y).abs();
                    d <= tolc || (c.closed && (d - c.len).abs() <= tolc)
                }
            })
        };
        let n = bounds.len();
        let starts: Vec<bool> = (0..n).map(|i| (i == 0 && !c.closed) || is_bound(bounds[i].0)).collect();
        let first = if c.closed { starts.iter().position(|&b| b).unwrap_or(0) } else { 0 };
        let mut runs: Vec<(f64, f64, Vec<usize>)> = Vec::new();
        for j in 0..n {
            let i = (first + j) % n;
            if j == 0 || starts[i] {
                runs.push((bounds[i].0, bounds[i].1, vec![i]));
            } else {
                let r = runs.last_mut().unwrap();
                r.1 = bounds[i].1 + if bounds[i].1 < r.1 { c.len } else { 0.0 };
                r.2.push(i);
            }
        }
        for (a, b, pieces) in runs {
            let len = {
                let p0 = norm2(ctx.uv(*lc, a));
                let p1 = norm2(ctx.uv(*lc, 0.5 * (a + b)));
                let p2 = norm2(ctx.uv(*lc, b));
                (p1[0] - p0[0]).hypot(p1[1] - p0[1]) + (p2[0] - p1[0]).hypot(p2[1] - p1[1])
            };
            let delta = (1e-5f64).min(1e-3 * len).max(1e-9);
            let mut verdicts = Vec::new();
            // every sample's verdict at every step, for the finest step that settles the
            // whole piece alike (below)
            // (each verdict asked for once: a sample's verdict at each step is kept)
            let mut by_step: Vec<[Option<Option<(i32, bool)>>; 4]> = Vec::new();
            let mut samples: Vec<Box<dyn Fn(f64) -> Option<(i32, bool)> + '_>> = Vec::new();
            for &f in &[0.5, 0.25, 0.75] {
                let s = a + (b - a) * f;
                let p = ctx.uv(*lc, s);
                let t = ctx.d1(*lc, s);
                let tn = [t[0] / sc[0], t[1] / sc[1]];
                let l = tn[0].hypot(tn[1]);
                if l < 1e-300 {
                    continue;
                }
                let nl = [-tn[1] / l, tn[0] / l];
                // the other sheet of a crossing: at a grazing angle it passes within the normal
                // step of the in-plane one, and the step must stay well short of it
                let partner = match ctx.g[lc.g].kind {
                    GKind::Pre { c } => {
                        let q = ctx.curves[c].eval(ctx.shell, s);
                        let tc = &ctx.curves[c];
                        Some(if lc.side == 0 { (tc.pb, [q[2], q[3]]) } else { (tc.pa, [q[0], q[1]]) })
                    }
                    _ => None,
                };
                let verdict = move |delta: f64| {
                    let left = [p[0] + delta * nl[0] * sc[0], p[1] + delta * nl[1] * sc[1]];
                    let right = [p[0] - delta * nl[0] * sc[0], p[1] - delta * nl[1] * sc[1]];
                    // a crossing's point off the patch (the curve running along a side, as from
                    // a corner where sheets start together, and its interpolation bulging past
                    // it) tells nothing about the piece
                    let on = |q: P2| q[0] >= d[0] && q[0] <= d[1] && q[1] >= d[2] && q[1] <= d[3];
                    if partner.is_some() && !on(p) {
                        return None;
                    }
                    // both probes, and their steps along the normal, outside the workpiece:
                    // neither side bounds the solid
                    if let Some(wsd) = &ctx.shell.work_sd {
                        let pk = &*ctx.shell.patches[k];
                        let clear = |q: P2| on(q) && wsd(pk.eval(q[0], q[1])) > 2.0 * eps;
                        if clear(left) && clear(right) {
                            return Some((0, false));
                        }
                    }
                    let mut eps = eps;
                    if let Some((pp, puv)) = partner {
                        let sheet = &*ctx.shell.patches[pp];
                        for probe in [left, right] {
                            let y = ctx.shell.patches[k].eval(probe[0], probe[1]);
                            match sheet_distance(sheet, puv, y) {
                                Some(dist) => eps = eps.min(0.25 * dist),
                                None => return None,
                            }
                        }
                        // the membership test cannot resolve a smaller step
                        if eps < 1e-13 * ctx.shell.size {
                            return None;
                        }
                    }
                    Some(match (kept(ctx, k, left, eps), kept(ctx, k, right, eps)) {
                        (Some(sl), None) => (1, sl),
                        (None, Some(sr)) => (-1, sr),
                        (Some(sl), Some(sr)) if sl != sr => (2, sl),
                        (Some(sl), Some(_)) if is_iso => (3, sl),
                        _ => (0, false),
                    })
                };
                // a verdict that changes with the step is ill-conditioned there (next to a
                // degenerate end the other sheet is within the normal step of the in-plane
                // one): such a sample is left out, and the others decide
                // where the other sheet is nearly tangent to this one (next to a corner where
                // the two are pinched or born together, or across a sheet only a sliver wide)
                // the smallest steps may not be told from it: then the steps that can, up to 64
                // times the first (still well short of the piece's length, and each checked
                // against the other sheet), decide, if at least two do and all agree; steps that
                // disagree leave the sample out
                let mut cache: [Option<Option<(i32, bool)>>; 4] = [None; 4];
                let mut at = |mi: usize| *cache[mi].get_or_insert_with(|| verdict([1.0, 4.0, 16.0, 64.0][mi] * delta));
                let found = {
                    let mut vs = Vec::new();
                    for (mi, m) in [1.0, 4.0, 16.0, 64.0].into_iter().enumerate() {
                        if let Some(v) = at(mi) {
                            vs.push(v);
                        }
                        // the first two steps decide when both are told apart, as before
                        if m == 4.0 && vs.len() == 2 {
                            break;
                        }
                    }
                    (vs.len() >= 2 && vs.iter().all(|v| *v == vs[0])).then(|| vs[0])
                };
                if std::env::var("ENVELOPE_DEBUG").is_ok() && found.is_none() {
                    eprintln!("  unclassified on patch {k}: {:?} side {} s {s} of {a}..{b}: {:?}", ctx.g[lc.g].kind, lc.side, [0, 1, 2, 3].map(&mut at));
                }
                by_step.push(cache);
                samples.push(Box::new(verdict));
                if let Some(v) = found {
                    verdicts.push(v);
                }
            }
            // the finest step at which all three samples are told apart and agree settles the
            // piece: a longer step may reach past a third sheet running close beside the curve
            // (two near-parallel sheets crossing a workpiece's face a hair apart), where it
            // disagrees with the finer steps and the samples' own rule leaves them out
            if by_step.len() == 3 {
                let mut get = |si: usize, mi: usize| *by_step[si][mi].get_or_insert_with(|| samples[si]([1.0, 4.0, 16.0, 64.0][mi] * delta));
                if let Some(v) = (0..4).find_map(|m| {
                    let v = get(0, m)?;
                    (1..3).all(|si| get(si, m) == Some(v)).then_some(v)
                }) {
                    verdicts = vec![v];
                }
            }
            let pieces: Vec<(f64, f64)> = pieces.iter().map(|&i| bounds[i]).collect();
            if verdicts.is_empty() {
                out.push(Run { patch: k, lc: *lc, a, b, pieces, verdict: None });
                continue;
            }
            if verdicts.iter().any(|v| v.0 != verdicts[0].0 || (v.0 != 0 && v.1 != verdicts[0].1)) {
                if std::env::var("ENVELOPE_DEBUG").is_ok() {
                    eprintln!("piece of {:?} side {} from {a} to {b} (cuts {:?})", ctx.g[lc.g], lc.side, ks);
                    for &f in &[0.0, 0.25, 0.5, 0.75, 1.0] {
                        eprintln!("   f {f}: uv {:?}", ctx.uv(*lc, a + (b - a) * f));
                    }
                }
                return Err(format!(
                    "a piece of a trimming curve on patch {k} classifies differently along its length ({verdicts:?})"
                ));
            }
            out.push(Run { patch: k, lc: *lc, a, b, pieces, verdict: Some(verdicts[0]) });
        }
    }
    Ok(out)
}

/// The trimmed faces of patch `k` from its runs' verdicts.
fn trim_patch(ctx: &Ctx, k: usize, runs: &[Run], events: &[Crossing]) -> Result<Vec<DFace>, String> {
    let d = ctx.shell.patches[k].domain();
    let sc = [d[1] - d[0], d[3] - d[2]];
    let norm2 = |p: P2| [(p[0] - d[0]) / sc[0], (p[1] - d[2]) / sc[1]];
    let lcs = ctx.local(k);
    struct Sub {
        lc: LCurve,
        sa: f64,
        sb: f64,
        sense: bool,
    }
    let mut kept_subs: Vec<Sub> = Vec::new();
    for run in runs.iter().filter(|r| r.patch == k) {
        let lc = &run.lc;
        let is_iso = matches!(ctx.g[lc.g].kind, GKind::Iso { .. });
        let Some(verdict) = run.verdict else {
            return Err(format!("a piece of a trimming curve on patch {k} cannot be classified anywhere along its length"));
        };
        {
            for &(a, b) in &run.pieces {
                match verdict {
                    (1 | -1, _) if is_iso => {
                        return Err(format!("a splitting line on patch {k} runs along the trimmed boundary"));
                    }
                    (1, s) => kept_subs.push(Sub { lc: *lc, sa: a, sb: b, sense: s }),
                    (-1, s) => kept_subs.push(Sub { lc: *lc, sa: b, sb: a, sense: s }),
                    (2, _) => {
                        return Err(format!("the solid changes sides across a trimming curve on patch {k}"));
                    }
                    // a splitting line through a trimmed face: an edge between its two parts
                    (3, s) => {
                        kept_subs.push(Sub { lc: *lc, sa: a, sb: b, sense: s });
                        kept_subs.push(Sub { lc: *lc, sa: b, sb: a, sense: s });
                    }
                    _ => {}
                }
            }
        }
    }
    // collapsed sides: kept, the way round that joins them, where kept pieces end at one end
    // of a stretch of the side and others start at the other (the stretches split where kept
    // pieces end on the side: a crossing run into a sheet's birth point ends anywhere along it)
    let close = |a: P2, b: P2| (a[0] - b[0]).hypot(a[1] - b[1]) < 1e-7;
    for lc in &lcs {
        if !matches!(ctx.g[lc.g].kind, GKind::Collapsed { .. }) {
            continue;
        }
        let len = ctx.g[lc.g].len;
        let (e0, e1) = (norm2(ctx.uv(*lc, 0.0)), norm2(ctx.uv(*lc, len)));
        let side_len = (e1[0] - e0[0]).hypot(e1[1] - e0[1]);
        if side_len <= 0.0 {
            continue;
        }
        // the parameter along the side of a point on it, if it is
        let along = |q: P2| {
            let w = ((q[0] - e0[0]) * (e1[0] - e0[0]) + (q[1] - e0[1]) * (e1[1] - e0[1])) / (side_len * side_len);
            let foot = [e0[0] + w * (e1[0] - e0[0]), e0[1] + w * (e1[1] - e0[1])];
            (close(foot, q) && (-1e-9..=1.0 + 1e-9).contains(&w)).then(|| w.clamp(0.0, 1.0) * len)
        };
        let mut splits = vec![0.0, len];
        for sub in &kept_subs {
            for x in [sub.sa, sub.sb] {
                if let Some(sp) = along(norm2(ctx.uv(sub.lc, x))) {
                    splits.push(sp);
                }
            }
        }
        splits.sort_by(|a, b| a.total_cmp(b));
        splits.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * len.max(1e-300));
        // added stretches join the kept pieces too: repeat until nothing more joins
        let mut used = vec![false; splits.len() - 1];
        loop {
            let mut grew = false;
            for w in 0..splits.len() - 1 {
                if used[w] {
                    continue;
                }
                let (sa, sb) = (splits[w], splits[w + 1]);
                let (pa, pb) = (norm2(ctx.uv(*lc, sa)), norm2(ctx.uv(*lc, sb)));
                let ends_at = |e: P2| kept_subs.iter().find(|s| close(norm2(ctx.uv(s.lc, s.sb)), e)).map(|s| s.sense);
                let starts_at = |e: P2| kept_subs.iter().any(|s| close(norm2(ctx.uv(s.lc, s.sa)), e));
                let add = if let (Some(sense), true) = (ends_at(pa), starts_at(pb)) {
                    Some(Sub { lc: *lc, sa, sb, sense })
                } else if let (Some(sense), true) = (ends_at(pb), starts_at(pa)) {
                    Some(Sub { lc: *lc, sa: sb, sb: sa, sense })
                } else {
                    None
                };
                if let Some(sub) = add {
                    kept_subs.push(sub);
                    used[w] = true;
                    grew = true;
                }
            }
            if !grew {
                break;
            }
        }
    }
    // chain into loops
    let ends: Vec<(P2, P2)> = kept_subs.iter().map(|s| (norm2(ctx.uv(s.lc, s.sa)), norm2(ctx.uv(s.lc, s.sb)))).collect();
    let dist = |a: P2, b: P2| (a[0] - b[0]).hypot(a[1] - b[1]);
    // the crossing events on this patch: an end of one sub and the start of another are one
    // vertex when they are near in the parameters or one crossing made them (next to a cusp)
    let at = |e: &(LCurve, f64), lc: LCurve, s: f64| {
        let c = &ctx.g[lc.g];
        let t = 1e-8 * c.len.max(1.0);
        let d = (e.1 - s).abs();
        e.0 == lc && (d <= t || (c.closed && (d - c.len).abs() <= t))
    };
    let crossing = |l1: LCurve, s1: f64, l2: LCurve, s2: f64| {
        events.iter().filter(|x| x.patch == k).any(|x| (at(&x.a, l1, s1) && at(&x.b, l2, s2)) || (at(&x.b, l1, s1) && at(&x.a, l2, s2)))
    };
    let meet = |i: usize, j: usize| {
        let (si, sj) = (&kept_subs[i], &kept_subs[j]);
        one_vertex(dist(ends[i].1, ends[j].0), || crossing(si.lc, si.sb, sj.lc, sj.sa))
    };
    let dir_at = |s: &Sub, at_start: bool| -> P2 {
        let t = ctx.dir(s.lc, if at_start { s.sa } else { s.sb });
        let t = [t[0] / sc[0], t[1] / sc[1]];
        if s.sb > s.sa { t } else { [-t[0], -t[1]] }
    };
    let mut used = vec![false; kept_subs.len()];
    let mut loops: Vec<(Vec<DEdge>, bool)> = Vec::new();
    for start in 0..kept_subs.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let mut lp = vec![start];
        let mut cur = start;
        loop {
            let e = ends[cur].1;
            if meet(cur, start) {
                break;
            }
            let cands: Vec<usize> = (0..kept_subs.len()).filter(|&j| !used[j] && meet(cur, j)).collect();
            let next = match cands.len() {
                0 => {
                    if std::env::var("ENVELOPE_DEBUG").is_ok() {
                        for (j, s) in kept_subs.iter().enumerate() {
                            eprintln!("  sub {j} {:?} side {} {} -> {} sense {} ends {:?} used {}", ctx.g[s.lc.g].kind, s.lc.side, s.sa, s.sb, s.sense, ends[j], used[j]);
                        }
                        eprintln!("  stuck at {e:?} in loop {lp:?}");
                    }
                    return Err(format!("a trimmed face's boundary on patch {k} does not close"));
                }
                1 => cands[0],
                _ => {
                    let din = dir_at(&kept_subs[cur], false);
                    let back = [-din[0], -din[1]];
                    let ang = |j: usize| {
                        let t = dir_at(&kept_subs[j], true);
                        let a = (t[0] * back[1] - t[1] * back[0]).atan2(back[0] * t[0] + back[1] * t[1]);
                        if a <= 0.0 { a + 2.0 * PI } else { a }
                    };
                    *cands.iter().min_by(|&&x, &&y| ang(x).total_cmp(&ang(y))).unwrap()
                }
            };
            used[next] = true;
            lp.push(next);
            cur = next;
            if lp.len() > kept_subs.len() {
                return Err("a trimmed loop does not close".into());
            }
        }
        let sense = kept_subs[lp[0]].sense;
        if lp.iter().any(|&j| kept_subs[j].sense != sense) {
            return Err(format!("a trimmed face on patch {k} faces both ways"));
        }
        let edges: Vec<DEdge> = lp
            .iter()
            .map(|&j| DEdge { g: kept_subs[j].lc.g, side: kept_subs[j].lc.side, sa: kept_subs[j].sa, sb: kept_subs[j].sb })
            .collect();
        loops.push((edges, sense));
    }
    // outer loops and holes, by signed area in the normalised plane
    let poly = |lp: &[DEdge]| -> Vec<P2> {
        let mut v = Vec::new();
        for e in lp {
            for j in 0..24 {
                v.push(norm2(ctx.edge_uv(e, j as f64 / 24.0)));
            }
        }
        v
    };
    let area = |p: &[P2]| -> f64 {
        let mut a = 0.0;
        for i in 0..p.len() {
            let (x, y) = (p[i], p[(i + 1) % p.len()]);
            a += x[0] * y[1] - x[1] * y[0];
        }
        0.5 * a
    };
    let polys: Vec<Vec<P2>> = loops.iter().map(|l| poly(&l.0)).collect();
    let areas: Vec<f64> = polys.iter().map(|p| area(p)).collect();
    let inside_poly = |p: &[P2], x: P2| {
        let mut c = false;
        for i in 0..p.len() {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            if (a[1] > x[1]) != (b[1] > x[1]) && x[0] < a[0] + (x[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) {
                c = !c;
            }
        }
        c
    };
    let mut faces: Vec<DFace> = Vec::new();
    let mut owner = vec![usize::MAX; loops.len()];
    let outers: Vec<usize> = (0..loops.len()).filter(|&i| areas[i] > 0.0).collect();
    for &o in &outers {
        owner[o] = faces.len();
        faces.push(DFace { patch: k, outer: loops[o].0.clone(), holes: vec![], same_sense: loops[o].1 });
    }
    for i in 0..loops.len() {
        if areas[i] > 0.0 {
            continue;
        }
        // the smallest outer loop containing it
        let x = polys[i][0];
        let host = outers
            .iter()
            .filter(|&&o| inside_poly(&polys[o], x))
            .min_by(|&&a, &&b| areas[a].total_cmp(&areas[b]))
            .copied()
            .ok_or_else(|| format!("a hole on patch {k} lies in no trimmed face"))?;
        if loops[i].1 != loops[host].1 {
            return Err(format!("a hole on patch {k} faces the other way from its face"));
        }
        faces[owner[host]].holes.push(loops[i].0.clone());
    }
    Ok(faces)
}

/// Debugging aid: an SVG of patch `k`'s parameter rectangle with the crossing curves' pre-images
/// and a grid of the bounding test (green: bounds, normal outward; blue: bounds, normal inward;
/// grey: inside the solid).
pub fn debug_svg(ctx: &Ctx, k: usize, n: usize, zoom: bool) -> String {
    let mut d = ctx.shell.patches[k].domain();
    if zoom {
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        for c in ctx.curves {
            for side in 0..2 {
                if (if side == 0 { c.pa } else { c.pb }) != k {
                    continue;
                }
                for q in &c.q {
                    for i in 0..2 {
                        lo[i] = lo[i].min(q[2 * side + i]);
                        hi[i] = hi[i].max(q[2 * side + i]);
                    }
                }
            }
        }
        if lo[0].is_finite() {
            let m = [(hi[0] - lo[0]).max(1e-6) * 0.15, (hi[1] - lo[1]).max(1e-6) * 0.15];
            d = [lo[0] - m[0], hi[0] + m[0], lo[1] - m[1], hi[1] + m[1]];
        }
    }
    let w = 800.0;
    let px = |u: f64, v: f64| ((u - d[0]) / (d[1] - d[0]) * w, w - (v - d[2]) / (d[3] - d[2]) * w);
    let mut s = format!("<svg xmlns='http://www.w3.org/2000/svg' width='{w}' height='{w}'><rect width='{w}' height='{w}' fill='white' stroke='black'/>\n");
    let eps = 1e-7 * ctx.shell.size;
    for i in 0..n {
        for j in 0..n {
            let u = d[0] + (d[1] - d[0]) * (i as f64 + 0.5) / n as f64;
            let v = d[2] + (d[3] - d[2]) * (j as f64 + 0.5) / n as f64;
            let c = match kept(ctx, k, [u, v], eps) {
                Some(true) => "green",
                Some(false) => "blue",
                None => "#ccc",
            };
            let (x, y) = px(u, v);
            s += &format!("<circle cx='{x:.1}' cy='{y:.1}' r='2' fill='{c}'/>\n");
        }
    }
    for (ci, c) in ctx.curves.iter().enumerate() {
        for side in 0..2 {
            let p = if side == 0 { c.pa } else { c.pb };
            if p != k {
                continue;
            }
            let mut pts = String::new();
            for q in &c.q {
                let (x, y) = px(q[2 * side], q[2 * side + 1]);
                pts += &format!("{x:.1},{y:.1} ");
            }
            let col = if side == 0 { "red" } else { "orange" };
            s += &format!("<polyline points='{pts}' fill='none' stroke='{col}' stroke-width='1.5'/>\n");
            let (x, y) = px(c.q[0][2 * side], c.q[0][2 * side + 1]);
            s += &format!("<text x='{x:.1}' y='{y:.1}' font-size='12'>c{ci}({}-{})</text>\n", c.pa, c.pb);
        }
    }
    s += "</svg>\n";
    s
}

/// Debugging: compares, on an n×n grid of every patch, the trimmed faces (even-odd over their
/// loops) with the membership oracle, and reports the area where they disagree.
pub fn debug_check_faces(ctx: &Ctx, tr: &Trimmed, n: usize) {
    for k in 0..ctx.shell.patches.len() {
        let p = &*ctx.shell.patches[k];
        let d = p.domain();
        let loops: Vec<Vec<P2>> = tr
            .faces
            .iter()
            .filter(|f| f.patch == k)
            .flat_map(|f| std::iter::once(&f.outer).chain(f.holes.iter()))
            .map(|lp| {
                let mut v = Vec::new();
                for e in lp {
                    for j in 0..1024 {
                        v.push(ctx.edge_uv(e, j as f64 / 1024.0));
                    }
                }
                v
            })
            .collect();
        let near = |uv: P2| {
            loops
                .iter()
                .flatten()
                .map(|p| ((p[0] - uv[0]) / (d[1] - d[0])).hypot((p[1] - uv[1]) / (d[3] - d[2])))
                .fold(f64::INFINITY, f64::min)
        };
        let (du, dv) = ((d[1] - d[0]) / n as f64, (d[3] - d[2]) / n as f64);
        let eps = 1e-9 * ctx.shell.size;
        let (mut extra, mut missing, mut shown) = (0.0, 0.0, 0);
        for i in 0..n {
            for j in 0..n {
                let uv = [d[0] + (i as f64 + 0.5) * du, d[2] + (j as f64 + 0.5) * dv];
                let mut inside = false;
                for lp in &loops {
                    for a in 0..lp.len() {
                        let (p0, p1) = (lp[a], lp[(a + 1) % lp.len()]);
                        if (p0[1] > uv[1]) != (p1[1] > uv[1]) && uv[0] < p0[0] + (uv[1] - p0[1]) / (p1[1] - p0[1]) * (p1[0] - p0[0]) {
                            inside = !inside;
                        }
                    }
                }
                let k_ = kept(ctx, k, uv, eps).is_some();
                if inside != k_ {
                    let (pu, pv) = crate::patch::derivs(p, uv[0], uv[1]);
                    let c = crate::motion::cross(pu, pv);
                    let a = crate::motion::norm(c) * du * dv;
                    if inside {
                        extra += a;
                    } else {
                        missing += a;
                    }
                    if shown < 12 {
                        eprintln!("   patch {k}: face says {inside}, oracle {k_} at {uv:?} ({:.1e} from the nearest loop point)", near(uv));
                        shown += 1;
                    }
                }
            }
        }
        eprintln!("check patch {k}: area in faces but not kept {extra:.3e}, kept but not in faces {missing:.3e}");
    }
}
