//! Graph charts for the faces that meet at a swallowtail's tip.
//!
//! An offset sheet `σ + k·r·n` folds along a cuspidal edge where `r` equals a principal radius
//! of the spine surface, and two cuspidal edges and a self-crossing of the sheet meet at a
//! swallowtail's tip. What bounds the swept solid near the tip is the sheet outside the
//! swallowtail: two faces, split by a parameter line through the tip ([`crate::assemble`]), that
//! meet each other along the self-crossing (a crease) and along the split line (smoothly). In
//! the sheet's own parameters `(u, v)` the tip is a singular point (`Pu × Pv = 0`), and every
//! face that has it for a corner is singular there: a reader inverting points of the face's
//! edges onto its surface lands, near the tip, a rounding along the kernel of the parameters'
//! derivative from where it should, or on the crossing's other pre-image, and the integrals
//! round the face's loops break.
//!
//! The two faces together are, near the tip, a graph over the sheet's tangent plane there: the
//! sheet's normal is its spine surface's and is smooth through the tip, the outer sheet projects
//! one to one onto the plane, and the crossing and the split line project onto one curve through
//! the tip, tangent on both sides to one line, the crossing on one side of the tip and the split
//! line on the other. So each face is given its own regular chart: `(s, w)` with `s` the
//! position along that line and `w` the position across it less the curve's own, `w = y − Y(s)`,
//! so that the curve is `w = 0` and each face lies wholly on one side of it, its surface fitted
//! over the box of its loops' projection, which takes in no point beyond the crossing (where the
//! sheet folds) and no point of the other face. The graph is `C¹` (its curvature grows without
//! bound at the tip: the height above the plane goes as the distance to the power 4/3) and the
//! fit's knots are graded towards the tip ([`crate::fit::fit_surface_graded`]).
//!
//! A point of the chart is found on the sheet by Newton's method in `(u, v)`, kept on the
//! face's side of the split line, from the nearest of a table of seeds that excludes the sheet
//! beyond its fold (where the projection turns over, the sign of its Jacobian changes).
//!
//! Where the patch gives its cusp function in closed form ([`Patch::cusp`]: the canal's sheets
//! and the wedges round their conical points) each face gets the cusp-aligned chart [`Shear`]
//! instead: the patch's own parameters sheared so that the cuspidal edge through the tip is
//! `b = 0`. The sheet is analytic there (the graph's `dist^{4/3}` is gone), so a face is fitted
//! on a few breakpoints (on the forward crossed tumble 8 × 8 spans where the graph charts took
//! up to 98 × 152), and it is evaluated without a Newton inversion. Its parametrisation stays
//! singular on `b = 0`, which bounds the face's box and touches the face at the tip alone, and
//! the box crosses neither the split line nor the edge (but for the tip's own rounding: the
//! crossing's end is placed to 1e-6), so no point of it is a second pre-image of the face's
//! points.

//!
//! Faces over a place where a sheet's parametrisation is pinched ([`Patch::pinches`]: next to a
//! near-singular point of the spine's swept surface the sheet's normal turns through a large
//! angle within a hundredth of the parameter box) get the chart [`Stretch`]: each parameter
//! stretched by `asinh` round the place, on the scale of the pinch. The sheet's normal there is
//! `N/|N|` with `N ≈ N0 + J·Δ`, a function of `Δ` on the scale `|N0|/|J|`, and once both
//! parameters are stretched it depends on them through `tanh`-like and ratio terms with bounded
//! derivatives everywhere, so a face is fitted on breakpoints spread evenly in the chart instead
//! of the thousands a tensor grid of the patch's own parameters needs round one point.

use crate::fit::{basis, find_span, fit_curve, flat, CurveFit};
use crate::motion::{cross, dot, norm, scale, sub, unit, V3};
use crate::patch::{derivs, Patch, Pinch, RawShell};
use crate::ssi::Traced;
use crate::trim::P2;
use std::collections::HashMap;

/// A swallowtail's tip on a patch: the end `end` (0 first, 1 last) of self-crossing `curve`
/// where its two pre-images meet, at `uv`, split by the parameter line through it along
/// `axis` (u = const for 0, v = const for 1).
#[derive(Clone, Copy, Debug)]
pub struct Tip {
    pub patch: usize,
    pub uv: P2,
    pub curve: usize,
    pub end: usize,
    pub axis: usize,
}

/// The cell around a tip that its graph faces fill: `uv ± (hu, hv)`, cut off the rest of the
/// patch by parameter lines.
#[derive(Clone, Copy, Debug)]
pub struct Cell {
    pub tip: Tip,
    pub hu: f64,
    pub hv: f64,
}

impl Cell {
    pub fn contains(&self, uv: P2, slack: f64) -> bool {
        (uv[0] - self.tip.uv[0]).abs() <= self.hu * (1.0 + slack) && (uv[1] - self.tip.uv[1]).abs() <= self.hv * (1.0 + slack)
    }
}

/// The cell around `tip`: as large as a fiftieth of the patch's parameter ranges, halved until
/// it lies well inside the patch, the sheet's normal turns less than 25° across it (so that the
/// sheet is a graph over the tip's tangent plane with room to spare) and no other tip is near.
pub fn cell_for(p: &dyn Patch, crossing: &Traced, tip: Tip, others: &[Tip]) -> Result<Cell, String> {
    let d = p.domain();
    let n0 = p.normal_line(tip.uv[0], tip.uv[1]).ok_or("the sheet has no normal at a swallowtail's tip")?;
    let (mut hu, mut hv) = (0.02 * (d[1] - d[0]), 0.02 * (d[3] - d[2]));
    'shrink: for _ in 0..16 {
        // (three cells clear of the patch's sides: the faces' boxes in their charts reach past
        // the cell)
        let inside = tip.uv[0] - 3.0 * hu > d[0]
            && tip.uv[0] + 3.0 * hu < d[1]
            && tip.uv[1] - 3.0 * hv > d[2]
            && tip.uv[1] + 3.0 * hv < d[3];
        let near = others
            .iter()
            .any(|o| o.patch == tip.patch && (o.uv[0] - tip.uv[0]).abs() < 3.0 * hu && (o.uv[1] - tip.uv[1]).abs() < 3.0 * hv && (o.uv[0] != tip.uv[0] || o.uv[1] != tip.uv[1]));
        // the crossing leaves the cell, on both its pre-images, before it ends
        let n = crossing.q.len();
        let leaves = (0..n).any(|i| {
            let q = crossing.q[if tip.end == 0 { i } else { n - 1 - i }];
            (0..2).all(|side| (q[2 * side] - tip.uv[0]).abs() > 1.2 * hu || (q[2 * side + 1] - tip.uv[1]).abs() > 1.2 * hv)
        });
        if !inside || near || !leaves {
            if std::env::var("ENVELOPE_DEBUG").is_ok() {
                eprintln!("tip cell on patch {} at {:?} (domain {d:?}) ±{hu:.3e} × ±{hv:.3e}: inside {inside} near {near} leaves {leaves}", tip.patch, tip.uv);
            }
            hu *= 0.5;
            hv *= 0.5;
            continue;
        }
        for i in 0..=16 {
            for j in 0..=16 {
                let u = tip.uv[0] + 3.0 * hu * (i as f64 / 8.0 - 1.0);
                let v = tip.uv[1] + 3.0 * hv * (j as f64 / 8.0 - 1.0);
                let Some(n) = p.normal_line(u, v) else { return Err("the sheet has no normal near a swallowtail's tip".into()) };
                if dot(n, n0).abs() < 25f64.to_radians().cos() {
                    if std::env::var("ENVELOPE_DEBUG").is_ok() {
                        eprintln!("tip cell on patch {} ±{hu:.3e} × ±{hv:.3e}: the normal turns {:.1}° at ({u}, {v})", tip.patch, dot(n, n0).abs().acos().to_degrees());
                    }
                    hu *= 0.5;
                    hv *= 0.5;
                    continue 'shrink;
                }
            }
        }
        return Ok(Cell { tip, hu, hv });
    }
    Err("no cell round a swallowtail's tip is small enough to be a graph".into())
}

/// A face's chart round a pinched place of its patch (see the module's comment): the
/// parameters `(u, v) = P0 + sd·sinh(a)·d + se·sinh(b)·e` in the pinch's own directions, each
/// stretched on its scale (along a valley `sd` is large and the stretch nearly linear). Analytic
/// and one to one on the whole plane, orientation kept (`det[d e] > 0`).
#[derive(Clone, Copy, Debug)]
pub struct Stretch {
    pub p: Pinch,
    /// whether the pinch lies in the face's box (else only near it, and the face is fitted
    /// both ways, the chart kept if it takes fewer poles)
    pub inside: bool,
}

impl Stretch {
    /// The chart of a face over `bx` (its box in the patch's parameters) on patch `p`: of the
    /// pinches within half the box's size of it, the sharpest (smallest `se`). A pinch outside
    /// the box still bends the sheet over it (its derivatives fall off as the distance), so a
    /// face near one is offered the chart too.
    pub fn for_face(p: &dyn Patch, bx: [f64; 4]) -> Option<Stretch> {
        let (wu, wv) = (bx[1] - bx[0], bx[3] - bx[2]);
        p.pinches()
            .into_iter()
            .filter(|q| q.u0 >= bx[0] - 0.5 * wu && q.u0 <= bx[1] + 0.5 * wu && q.v0 >= bx[2] - 0.5 * wv && q.v0 <= bx[3] + 0.5 * wv)
            .min_by(|x, y| x.se.total_cmp(&y.se))
            .map(|p| Stretch { p, inside: p.u0 >= bx[0] && p.u0 <= bx[1] && p.v0 >= bx[2] && p.v0 <= bx[3] })
    }

    pub fn from_uv(&self, uv: P2) -> P2 {
        let q = &self.p;
        let (du, dv) = (uv[0] - q.u0, uv[1] - q.v0);
        // [d e] is a rotation (orthonormal, det 1): its inverse is its transpose
        let (sd, se) = (du * q.d[0] + dv * q.d[1], du * q.e[0] + dv * q.e[1]);
        [(sd / q.sd).asinh(), (se / q.se).asinh()]
    }

    pub fn to_uv(&self, ab: P2) -> P2 {
        let q = &self.p;
        let (sd, se) = (q.sd * ab[0].sinh(), q.se * ab[1].sinh());
        [q.u0 + sd * q.d[0] + se * q.e[0], q.v0 + sd * q.d[1] + se * q.e[1]]
    }

    pub fn eval(&self, p: &dyn Patch, a: f64, b: f64) -> V3 {
        let uv = self.to_uv([a, b]);
        p.eval(uv[0], uv[1])
    }
}

/// The regular chart of one face at a tip (see the module's comment).
pub struct Graph {
    pub patch: usize,
    t: V3,
    e1: V3,
    e2: V3,
    /// Y on [ylo, 0] and on [0, yhi] (fits, and their flat knots)
    yneg: CurveFit<1>,
    ypos: CurveFit<1>,
    fneg: Vec<f64>,
    fpos: Vec<f64>,
    pub ylo: f64,
    pub yhi: f64,
    /// the range Y follows the curves over; beyond, it goes on along its tangent
    clo: f64,
    ihi: f64,
    /// the face's side of the split line: coordinate `axis` on side `sign` of `at`; the half
    /// of the split line that bounds the faces runs from the tip's other coordinate `free0`
    /// towards `dir`, and across it the sheet goes on into the other face, a strip `over` wide
    /// of which the chart may use (its edge points stand a rounding off the line)
    axis: usize,
    at: f64,
    sign: f64,
    free0: f64,
    dir: f64,
    over: f64,
    /// the side of w = 0 the face lies on (±1)
    wside: f64,
    /// where in the patch's parameters the chart may look: the patch's rectangle and, past its
    /// sides, as far as its smooth continuation is asked to go (the face is inside the cell,
    /// but its box's corners may map a little past a side the cell is near)
    room: [f64; 4],
    seeds: Vec<(P2, P2)>,
    bucket: HashMap<(i64, i64), Vec<u32>>,
    bs: f64,
    size: f64,
}

/// The kernel and range of a tip: the crossing's 3D point at arc `x` from the tip.
fn crossing_point(shell: &RawShell, c: &Traced, end: usize, x: f64) -> V3 {
    let len = c.length();
    let s = if end == 0 { x } else { len - x };
    let q = c.eval(shell, s.clamp(0.0, len));
    shell.patches[c.pa].eval(q[0], q[1])
}

impl Graph {
    /// The chart of the face of `cell` on side `sign` (±1) of its split line.
    /// `face`: points of the face's own loops in the patch's parameters. A face next to a
    /// swallowtail can be a sliver far narrower than its cell (its crossing hugs the cuspidal
    /// edge), so a probe placed by the cell's size may miss it: the chart's orientation and side
    /// are taken from the face itself where it is given.
    pub fn new(shell: &RawShell, curves: &[Traced], cell: &Cell, sign: f64, face: &[P2]) -> Result<Graph, String> {
        let tip = cell.tip;
        let p = &*shell.patches[tip.patch];
        let size = shell.size;
        let c = &curves[tip.curve];
        let t = p.eval(tip.uv[0], tip.uv[1]);
        let n = p.normal_line(tip.uv[0], tip.uv[1]).ok_or("the sheet has no normal at a swallowtail's tip")?;
        let perp = |x: V3| sub(x, scale(n, dot(x, n)));
        let at = tip.uv[tip.axis];
        // the split line through the tip, as a function of its free parameter
        let iso = |x: f64| -> V3 {
            if tip.axis == 0 {
                p.eval(at, x)
            } else {
                p.eval(x, at)
            }
        };
        let free0 = tip.uv[1 - tip.axis];
        let hfree = if tip.axis == 0 { cell.hv } else { cell.hu };
        // the direction of the crossing at the tip, and the split line's half that continues it
        let xc = {
            let mut x = 1e-3 * c.length();
            let mut d = perp(sub(crossing_point(shell, c, tip.end, x), t));
            while norm(d) > 1e-3 * hfree.max(1e-12) * size && x > 1e-9 * c.length() {
                x *= 0.5;
                d = perp(sub(crossing_point(shell, c, tip.end, x), t));
            }
            unit(d)
        };
        let h0 = 1e-3 * hfree;
        let dir = if dot(perp(sub(iso(free0 + h0), t)), xc) < dot(perp(sub(iso(free0 - h0), t)), xc) { 1.0 } else { -1.0 };
        let e1 = unit(perp(sub(iso(free0 + dir * h0), t)));
        let along = dot(e1, xc);
        if along > -0.98 {
            return Err(format!(
                "the self-crossing and the split line at a swallowtail's tip are not one curve through it (cos {along:.3})"
            ));
        }
        let mut e2 = unit(cross(n, e1));
        // the chart keeps the face's orientation: at a point of the face next to the split line
        let inner = match face.iter().max_by(|a, b| (a[tip.axis] - at).abs().total_cmp(&(b[tip.axis] - at).abs())) {
            Some(&uv) if (uv[tip.axis] - at) * sign > 0.0 => uv,
            _ => {
                let mut uv = tip.uv;
                uv[tip.axis] += sign * 0.3 * if tip.axis == 0 { cell.hu } else { cell.hv };
                uv[1 - tip.axis] += dir * 0.5 * hfree;
                uv
            }
        };
        let det_at = |e2: V3, uv: P2| {
            let (pu, pv) = derivs(p, uv[0], uv[1]);
            dot(e1, pu) * dot(e2, pv) - dot(e1, pv) * dot(e2, pu)
        };
        if det_at(e2, inner) < 0.0 {
            e2 = scale(e2, -1.0);
        }
        // the extent of the cell's projection along e1, with room
        let (mut smin, mut smax) = (0.0f64, 0.0f64);
        for i in 0..=24 {
            for j in 0..=24 {
                let mut uv = tip.uv;
                uv[0] += cell.hu * (i as f64 / 12.0 - 1.0);
                uv[1] += cell.hv * (j as f64 / 12.0 - 1.0);
                let s = dot(e1, sub(p.eval(uv[0], uv[1]), t));
                smin = smin.min(s);
                smax = smax.max(s);
            }
        }
        let span = smax - smin;
        let (ylo, yhi) = (smin - 0.25 * span, smax + 0.25 * span);
        // the crossing (s < 0) and the split line (s > 0), sampled until they pass the range;
        // s must run monotonically along each
        let mut cs: Vec<(f64, f64)> = vec![(0.0, 0.0)];
        let len = c.length();
        let mut x = 0.0;
        let dx = 1e-3 * len;
        // (where the crossing ends or turns back before the range does, Y goes on smoothly past
        // its last point: only along the face's own edges must it be the curve's)
        let outside = |x: f64, slack: f64| {
            let q = c.eval(shell, if tip.end == 0 { x } else { len - x });
            (0..2).all(|side| !cell.contains([q[2 * side], q[2 * side + 1]], slack))
        };
        let mut left = false;
        // (followed as far as it can bound the cell's faces: a little past the cell)
        while cs.last().unwrap().1 > ylo && !(left && outside(x, 0.25)) {
            x += dx;
            if x > len {
                break;
            }
            let s = dot(e1, sub(crossing_point(shell, c, tip.end, x), t));
            if s >= cs.last().unwrap().1 {
                break;
            }
            cs.push((x, s));
            left |= outside(x, 0.0);
        }
        if !left {
            return Err(format!(
                "the self-crossing at a swallowtail's tip ends or turns back inside its cell (to s = {:.3e} of {smin:.3e}, at {:.3e} of its length {len:.3e})",
                cs.last().unwrap().1,
                cs.last().unwrap().0
            ));
        }
        let fd = p.domain();
        let (flo, fhi) = if tip.axis == 0 { (fd[2], fd[3]) } else { (fd[0], fd[1]) };
        let mut is: Vec<(f64, f64)> = vec![(free0, 0.0)];
        let df = 1e-3 * (fhi - flo);
        while is.last().unwrap().1 < yhi && (is.last().unwrap().0 - free0).abs() <= 1.25 * hfree {
            let f = is.last().unwrap().0 + dir * df;
            if f < flo || f > fhi {
                break;
            }
            let s = dot(e1, sub(iso(f), t));
            if s <= is.last().unwrap().1 {
                break;
            }
            is.push((f, s));
        }
        let iso_out = {
            let f = is.last().unwrap().0;
            (f - free0).abs() > hfree
        };
        if !iso_out {
            return Err("the split line at a swallowtail's tip turns back inside its cell".into());
        }
        let (clo, ihi) = (cs.last().unwrap().1, is.last().unwrap().1);
        if std::env::var("ENVELOPE_CHART").is_ok() {
            eprintln!(
                "chart: s range [{smin:.3e}, {smax:.3e}], crossing to {clo:.3e} ({} samples, x {:.3e} of {len:.3e}), split line to {ihi:.3e} ({} samples)",
                cs.len(),
                cs.last().unwrap().0,
                is.len()
            );
        }
        // y at s on either, by bisection between the samples
        let y_of = |samples: &[(f64, f64)], point: &dyn Fn(f64) -> V3, s: f64| -> f64 {
            let k = samples.windows(2).position(|w| (w[0].1 - s) * (w[1].1 - s) <= 0.0).unwrap_or(samples.len() - 2);
            let (mut a, mut b) = (samples[k].0, samples[k + 1].0);
            let sa = samples[k].1;
            for _ in 0..80 {
                let m = 0.5 * (a + b);
                let sm = dot(e1, sub(point(m), t));
                if (sm - s) * (sa - s) > 0.0 {
                    a = m;
                } else {
                    b = m;
                }
            }
            dot(e2, sub(point(0.5 * (a + b)), t))
        };
        let cpt = |x: f64| crossing_point(shell, c, tip.end, x);
        // (Y need only be smooth: the crossing is known to the rounding over the sheets' angle,
        // and the face's edge along it is wherever the crossing is, a little off w = 0)
        let tol = 1e-11 * size;
        let yneg = fit_curve::<1>(&|s| [y_of(&cs, &cpt, s)], clo, 0.0, tol, 4).map_err(|e| format!("crossing at a tip: {}", e.0))?;
        let ypos = fit_curve::<1>(&|s| [y_of(&is, &iso, s)], 0.0, ihi, tol, 4).map_err(|e| format!("split line at a tip: {}", e.0))?;
        let (ylo, yhi) = (clo - span, ihi + span);
        let mut g = Graph {
            patch: tip.patch,
            t,
            e1,
            e2,
            fneg: flat(&yneg.knots, &yneg.mults),
            fpos: flat(&ypos.knots, &ypos.mults),
            yneg,
            ypos,
            ylo,
            yhi,
            clo,
            ihi,
            axis: tip.axis,
            at,
            sign,
            free0,
            dir,
            over: 1e-3 * if tip.axis == 0 { cell.hu } else { cell.hv },
            wside: 1.0,
            room: [fd[0] - cell.hu, fd[1] + cell.hu, fd[2] - cell.hv, fd[3] + cell.hv],
            seeds: Vec::new(),
            bucket: HashMap::new(),
            bs: 1.0,
            size,
        };
        // the face's side of the crossing: where its loop goes farthest from w = 0
        let probe = face.iter().filter_map(|uv| g.to_chart(p.eval(uv[0], uv[1]))).map(|c| c[1]).max_by(|a, b| a.abs().total_cmp(&b.abs()));
        g.wside = match probe.filter(|w| w.abs() > 1e-12 * size).or_else(|| g.to_chart(p.eval(inner[0], inner[1])).map(|c| c[1])) {
            Some(w) if w != 0.0 => w.signum(),
            _ => return Err("a point next to a tip's split line is not on either side of the crossing".into()),
        };
        // seeds: the face's side of the split line, three cells wide, where the projection keeps
        // the face's orientation (not the sheet beyond its fold)
        let m = 96;
        for i in 0..=m {
            for j in 0..=m {
                let mut uv = tip.uv;
                uv[tip.axis] += sign * 3.0 * if tip.axis == 0 { cell.hu } else { cell.hv } * i as f64 / m as f64;
                uv[1 - tip.axis] += 3.0 * hfree * (2.0 * j as f64 / m as f64 - 1.0);
                if uv[0] < g.room[0] || uv[0] > g.room[1] || uv[1] < g.room[2] || uv[1] > g.room[3] || det_at(e2, uv) <= 0.0 {
                    continue;
                }
                let x = p.eval(uv[0], uv[1]);
                if let Some(sw) = g.to_chart(x) {
                    g.seeds.push((sw, uv));
                }
            }
        }
        if g.seeds.is_empty() {
            return Err("no seeds for a tip's chart".into());
        }
        g.bs = span / 48.0;
        for (k, (sw, _)) in g.seeds.iter().enumerate() {
            let key = ((sw[0] / g.bs).floor() as i64, (sw[1] / g.bs).floor() as i64);
            g.bucket.entry(key).or_default().push(k as u32);
        }
        Ok(g)
    }

    fn y(&self, s: f64) -> Option<(f64, f64)> {
        if !(self.ylo..=self.yhi).contains(&s) {
            return None;
        }
        if s < self.clo || s > self.ihi {
            // on along its tangent: the chart needs Y only C¹ (a second derivative estimated at
            // the curve's last points would be as noisy as those points)
            let e = if s < self.clo { self.clo } else { self.ihi };
            let (y0, d0) = self.y_in(e);
            return Some((y0 + d0 * (s - e), d0));
        }
        Some(self.y_in(s))
    }

    fn y_in(&self, s: f64) -> (f64, f64) {
        let (f, u) = if s < 0.0 { (&self.yneg, &self.fneg) } else { (&self.ypos, &self.fpos) };
        // the value and the first derivative (The NURBS Book, A2.3, to first order)
        let p = f.degree;
        let sp = find_span(u, p, s);
        let mut b = [0.0; 16];
        basis(u, p, sp, s, &mut b);
        let mut y = 0.0;
        for k in 0..=p {
            y += b[k] * f.poles[sp - p + k][0];
        }
        // derivative: degree p-1 basis against the poles' differences
        let mut bl = [0.0; 16];
        basis(u, p - 1, sp, s, &mut bl);
        let mut dy = 0.0;
        for k in 1..=p {
            let i = sp - p + k;
            let den = u[i + p] - u[i];
            if den > 0.0 {
                dy += bl[k - 1] * p as f64 * (f.poles[i][0] - f.poles[i - 1][0]) / den;
            }
        }
        (y, dy)
    }

    /// The chart's coordinates of a point near the face.
    pub fn to_chart(&self, x: V3) -> Option<P2> {
        let d = sub(x, self.t);
        let s = dot(self.e1, d);
        Some([s, dot(self.e2, d) - self.y(s)?.0])
    }

    /// The point of the sheet at chart coordinates `(s, w)`.
    pub fn eval(&self, p: &dyn Patch, s: f64, w: f64) -> Option<V3> {
        // the nearest seeds, ring by ring
        let (ki, kj) = ((s / self.bs).floor() as i64, (w / self.bs).floor() as i64);
        let mut cands: Vec<(f64, usize)> = Vec::new();
        for r in 0..48i64 {
            for di in -r..=r {
                for dj in -r..=r {
                    if di.abs() != r && dj.abs() != r {
                        continue;
                    }
                    if let Some(list) = self.bucket.get(&(ki + di, kj + dj)) {
                        for &k in list {
                            let sw = self.seeds[k as usize].0;
                            cands.push(((sw[0] - s).hypot(sw[1] - w), k as usize));
                        }
                    }
                }
            }
            if cands.len() >= 4 {
                break;
            }
        }
        cands.sort_by(|a, b| a.0.total_cmp(&b.0));
        for &(_, k) in cands.iter().take(6) {
            if let Some(x) = self.newton(p, self.seeds[k].1, [s, w]) {
                return Some(x);
            }
        }
        // a hair beyond the crossing, where the face's box goes the crossing's own rounding past
        // it and the sheet, next to the tip, has already folded: the chart goes on along its
        // tangent across w = 0 (that sliver is no part of the face)
        let hair = 1e-9 * self.size;
        if w * self.wside < 0.0 && w.abs() <= hair {
            let a = self.eval(p, s, 0.0)?;
            let b = self.eval(p, s, self.wside * hair)?;
            let k = w / (self.wside * hair);
            return Some([a[0] + k * (b[0] - a[0]), a[1] + k * (b[1] - a[1]), a[2] + k * (b[2] - a[2])]);
        }
        if std::env::var("ENVELOPE_CHART").is_ok() {
            eprintln!("chart eval failed at ({s:e}, {w:e}), wside {}, {} candidates", self.wside, cands.len());
        }
        None
    }

    fn newton(&self, p: &dyn Patch, mut uv: P2, target: P2) -> Option<V3> {
        let keep = |mut uv: P2| {
            uv[0] = uv[0].clamp(self.room[0], self.room[1]);
            uv[1] = uv[1].clamp(self.room[2], self.room[3]);
            let off = (uv[self.axis] - self.at) * self.sign;
            if off < 0.0 && !(off > -self.over && (uv[1 - self.axis] - self.free0) * self.dir > 0.0) {
                uv[self.axis] = self.at;
            }
            uv
        };
        let resid = |uv: P2| -> Option<(V3, P2)> {
            let x = p.eval(uv[0], uv[1]);
            let c = self.to_chart(x)?;
            Some((x, [c[0] - target[0], c[1] - target[1]]))
        };
        let (mut x, mut f) = resid(uv)?;
        let goal = 1e-15 * self.size;
        for _ in 0..200 {
            let r = f[0].hypot(f[1]);
            if r <= goal {
                return Some(x);
            }
            let (pu, pv) = derivs(p, uv[0], uv[1]);
            let s = dot(self.e1, sub(x, self.t));
            let yp = self.y(s)?.1;
            let a = [dot(self.e1, pu), dot(self.e1, pv)];
            let b = [dot(self.e2, pu) - yp * a[0], dot(self.e2, pv) - yp * a[1]];
            let det = a[0] * b[1] - a[1] * b[0];
            let mut step = if det.abs() > 1e-300 {
                [-(b[1] * f[0] - a[1] * f[1]) / det, -(-b[0] * f[0] + a[0] * f[1]) / det]
            } else {
                // along the gradient of |f|²
                let g = [a[0] * f[0] + b[0] * f[1], a[1] * f[0] + b[1] * f[1]];
                let gg = g[0] * g[0] + g[1] * g[1];
                if gg == 0.0 {
                    break;
                }
                [-g[0] * r * r / gg, -g[1] * r * r / gg]
            };
            // steps halved until the residual falls
            let mut moved = false;
            for _ in 0..60 {
                let nuv = keep([uv[0] + step[0], uv[1] + step[1]]);
                if let Some((nx, nf)) = resid(nuv) {
                    if nf[0].hypot(nf[1]) < r {
                        uv = nuv;
                        x = nx;
                        f = nf;
                        moved = true;
                        break;
                    }
                }
                step = [0.5 * step[0], 0.5 * step[1]];
            }
            if !moved {
                break;
            }
        }
        if std::env::var("ENVELOPE_CHART").is_ok() {
            eprintln!("chart newton: target {target:?} from uv {uv:?} residual {:.2e}", f[0].hypot(f[1]));
        }
        // settled as near as rounding lets it. Next to the tip, where the parameters' derivative
        // is nearly singular, that may be some ten thousand roundings of the point off the target:
        // the rest is a step in the sheet's tangent plane (its error is the residual squared
        // times the curvature, which grows next to the tip only as the distance to it to the
        // power -2/3)
        let r = f[0].hypot(f[1]);
        if r > 1e-9 * self.size {
            return None;
        }
        let s = dot(self.e1, sub(x, self.t));
        let yp = self.y(s)?.1;
        let nx = p.normal_line(uv[0], uv[1])?;
        let nt = cross(self.e1, self.e2);
        let (a, b) = (-f[0], -f[1] - yp * f[0]);
        let inplane = [a * self.e1[0] + b * self.e2[0], a * self.e1[1] + b * self.e2[1], a * self.e1[2] + b * self.e2[2]];
        let den = dot(nx, nt);
        if den.abs() < 0.5 {
            return None;
        }
        let c = -dot(nx, inplane) / den;
        Some([x[0] + inplane[0] + c * nt[0], x[1] + inplane[1] + c * nt[1], x[2] + inplane[2] + c * nt[2]])
    }
}

/// The cusp-aligned chart of one face at a tip: `(a, b) ↦ uv` with `uv[axis] = sa·a` (the split
/// line is `a = sa·at`) and `uv[1 − axis] = g(sa·a) + sb·b`, `g` the sheet's cuspidal edge (`D = 0`,
/// [`Patch::cusp`]) through the tip, solved exactly at every `a`.
///
/// The sheet is analytic in `(a, b)`: unlike the graph chart, whose height grows as the distance
/// to the tip to the power 4/3 and whose fits need knots graded thousands deep to tighten, this
/// one is fitted on a few breakpoints. Its parametrisation is singular on `b = 0` only (the
/// cuspidal edge, where `Pu × Pv = 0`), which bounds the face's box and touches the face at the
/// tip alone; `b ≥ 0` keeps the box on the face's side of the edge, and the split line keeps the
/// crossing's other pre-image out of it. Points are evaluated directly, and edges map into the
/// chart from the patch's parameters without inverting anything in space. The signs keep the
/// face on `b ≥ 0` and the patch's orientation.
pub struct Shear {
    pub patch: usize,
    axis: usize,
    sa: f64,
    sb: f64,
    tip: P2,
    slope: f64,
    h: f64,
    room: [f64; 4],
    cache: std::sync::Mutex<HashMap<u64, Option<f64>>>,
}

impl Shear {
    /// The chart of the face of `cell` whose loops pass through `face` (points in the patch's
    /// parameters).
    pub fn new(shell: &RawShell, cell: &Cell, face: &[P2]) -> Result<Shear, String> {
        let tip = cell.tip;
        let p = &*shell.patches[tip.patch];
        if p.cusp(tip.uv[0], tip.uv[1]).is_none() {
            return Err("the sheet at a swallowtail's tip has no closed-form cusp function to place its cuspidal edge by".into());
        }
        let axis = tip.axis;
        let (ha, h) = if axis == 0 { (cell.hu, cell.hv) } else { (cell.hv, cell.hu) };
        let fd = p.domain();
        let mut sh = Shear {
            patch: tip.patch,
            axis,
            sa: 1.0,
            sb: 1.0,
            tip: tip.uv,
            slope: 0.0,
            h,
            room: [fd[0] - cell.hu, fd[1] + cell.hu, fd[2] - cell.hv, fd[3] + cell.hv],
            cache: std::sync::Mutex::new(HashMap::new()),
        };
        // the edge's slope at the tip, from D's gradient: it must cross the split line
        let (ea, ey) = (1e-6 * ha, 1e-6 * h);
        let (a0, y0) = (tip.uv[axis], tip.uv[1 - axis]);
        let d = |a: f64, y: f64| sh.d(p, sh.uv_of(a, y)).ok_or("the sheet's cusp function cannot be evaluated next to a swallowtail's tip");
        let da = (d(a0 + ea, y0)? - d(a0 - ea, y0)?) / (2.0 * ea);
        let dy = (d(a0, y0 + ey)? - d(a0, y0 - ey)?) / (2.0 * ey);
        // (in the cell's proportions: the edge runs at most four cells across per cell along)
        if dy.is_nan() || da.is_nan() || dy.abs() * h <= 0.25 * da.abs() * ha {
            return Err(format!("the cuspidal edge at a swallowtail's tip runs along its split line (D_a {da:.3e}, D_y {dy:.3e})"));
        }
        sh.slope = -da / dy;
        // the face's side of the edge: where its loops go farthest from it
        let off: Vec<f64> = face.iter().map(|uv| sh.g(p, uv[axis]).map(|g| uv[1 - axis] - g)).collect::<Option<_>>().ok_or("the cuspidal edge cannot be placed along a face at a swallowtail's tip")?;
        let far = off.iter().copied().max_by(|a, b| a.abs().total_cmp(&b.abs())).unwrap_or(0.0);
        if far == 0.0 {
            return Err("a face at a swallowtail's tip lies on its cuspidal edge".into());
        }
        sh.sb = far.signum();
        // ∂(a, b)/∂(u, v) has determinant sa·sb for axis 0 and −sa·sb for axis 1
        sh.sa = if axis == 0 { sh.sb } else { -sh.sb };
        // the tip itself may sit a rounding of the crossing's end off the edge
        if let Some(worst) = off.iter().map(|o| o * sh.sb).filter(|o| *o < -1e-6 * h).reduce(f64::min) {
            return Err(format!("a face at a swallowtail's tip crosses its cuspidal edge (by {worst:.3e}, the cell {h:.3e})"));
        }
        Ok(sh)
    }

    fn uv_of(&self, a: f64, y: f64) -> P2 {
        if self.axis == 0 {
            [a, y]
        } else {
            [y, a]
        }
    }

    fn d(&self, p: &dyn Patch, uv: P2) -> Option<f64> {
        p.cusp(uv[0], uv[1])
    }

    /// The cuspidal edge's other coordinate at `a`: the root of `D(a, ·)` nearest the edge's
    /// tangent line at the tip, bracketed outwards from there and closed by regula falsi
    /// (Illinois) to the rounding. The result depends on `a` alone.
    fn g(&self, p: &dyn Patch, a: f64) -> Option<f64> {
        if let Some(y) = self.cache.lock().ok()?.get(&a.to_bits()) {
            return *y;
        }
        let y = self.solve_g(p, a);
        self.cache.lock().ok()?.insert(a.to_bits(), y);
        y
    }

    fn solve_g(&self, p: &dyn Patch, a: f64) -> Option<f64> {
        let f = |y: f64| self.d(p, self.uv_of(a, y));
        let y0 = self.tip[1 - self.axis] + self.slope * (a - self.tip[self.axis]);
        let f0 = f(y0)?;
        if f0 == 0.0 {
            return Some(y0);
        }
        let mut step = 1e-6 * self.h;
        let (mut lo, mut flo, mut hi, mut fhi) = loop {
            if step > 3.0 * self.h {
                return None;
            }
            let ym = y0 - step;
            let fm = f(ym)?;
            if fm * f0 <= 0.0 {
                break (ym, fm, y0, f0);
            }
            let yp = y0 + step;
            let fp = f(yp)?;
            if fp * f0 <= 0.0 {
                break (y0, f0, yp, fp);
            }
            step *= 2.0;
        };
        let mut side = 0i32;
        for _ in 0..200 {
            if flo == 0.0 {
                return Some(lo);
            }
            if fhi == 0.0 {
                return Some(hi);
            }
            if hi - lo <= 4.0 * f64::EPSILON * lo.abs().max(hi.abs()).max(self.h) {
                break;
            }
            let mut y = (lo * fhi - hi * flo) / (fhi - flo);
            if !(y > lo && y < hi) {
                y = 0.5 * (lo + hi);
            }
            let fy = f(y)?;
            if fy * flo > 0.0 {
                lo = y;
                flo = fy;
                if side == -1 {
                    fhi *= 0.5;
                }
                side = -1;
            } else {
                hi = y;
                fhi = fy;
                if side == 1 {
                    flo *= 0.5;
                }
                side = 1;
            }
        }
        Some(if flo.abs() <= fhi.abs() { lo } else { hi })
    }

    /// The chart's coordinates of a point of the patch.
    pub fn from_uv(&self, p: &dyn Patch, uv: P2) -> Option<P2> {
        let x = uv[self.axis];
        Some([self.sa * x, self.sb * (uv[1 - self.axis] - self.g(p, x)?)])
    }

    /// The patch's parameters at chart coordinates `(a, b)`.
    pub fn to_uv(&self, p: &dyn Patch, a: f64, b: f64) -> Option<P2> {
        let x = self.sa * a;
        let uv = self.uv_of(x, self.g(p, x)? + self.sb * b);
        (uv[0] >= self.room[0] && uv[0] <= self.room[1] && uv[1] >= self.room[2] && uv[1] <= self.room[3]).then_some(uv)
    }

    /// The point of the sheet at chart coordinates `(a, b)`.
    pub fn eval(&self, p: &dyn Patch, a: f64, b: f64) -> Option<V3> {
        let uv = self.to_uv(p, a, b)?;
        Some(p.eval(uv[0], uv[1]))
    }

    /// Whether the cusp function keeps one sign over the chart's box away from `b = 0` (no
    /// second cuspidal edge in it), sampled on a grid.
    pub fn box_is_regular(&self, p: &dyn Patch, b: [f64; 4]) -> bool {
        let mut sign = 0.0;
        for i in 0..=16 {
            for j in 1..=16 {
                let (a, w) = (b[0] + (b[1] - b[0]) * i as f64 / 16.0, b[2].max(0.0) + (b[3] - b[2].max(0.0)) * j as f64 / 16.0);
                if w <= 1e-3 * b[3] {
                    continue;
                }
                let Some(uv) = self.to_uv(p, a, w) else { return false };
                let Some(d) = self.d(p, uv) else { return false };
                if d == 0.0 || (sign != 0.0 && d.signum() != sign) {
                    return false;
                }
                sign = d.signum();
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fit::fit_surface_local;

    /// The swallowtail's normal form `(u, v) ↦ (u, −4v³ − 2uv, 3v⁴ + uv²)`: `Pu × Pv` is
    /// `(12v² + 2u)(−v², −v, −1)`, so the cuspidal edge is `u = −6v²`; the self-crossing's
    /// pre-images are `(−2v², ±v)`, tangent at the tip `(0, 0)` to the line `u = 0`.
    struct Swallowtail;

    impl Patch for Swallowtail {
        fn eval(&self, u: f64, v: f64) -> V3 {
            [u, -4.0 * v * v * v - 2.0 * u * v, 3.0 * v * v * v * v + u * v * v]
        }
        fn domain(&self) -> [f64; 4] {
            [-1.0, 1.0, -1.0, 1.0]
        }
        fn cusp(&self, u: f64, v: f64) -> Option<f64> {
            Some(-(12.0 * v * v + 2.0 * u) * (v * v * v * v + v * v + 1.0).sqrt())
        }
    }

    fn shell() -> RawShell<'static> {
        RawShell { patches: vec![Box::new(Swallowtail)], glue: vec![], inside: Box::new(|_| 1.0), size: 1.0, free: vec![], collapsed: vec![], work_sd: None, embedded: 0..0 }
    }

    /// The face on `v ≥ 0` outside the swallowtail: from the tip along the crossing's pre-image
    /// to `v = h`, then round the cell's corner and back along the split line `v = 0`.
    fn face(h: f64) -> Vec<P2> {
        let mut f: Vec<P2> = (0..=16).map(|k| h * k as f64 / 16.0).map(|v| [-2.0 * v * v, v]).collect();
        f.extend((0..=16).map(|k| [-2.0 * h * h + (h + 2.0 * h * h) * k as f64 / 16.0, h]));
        f.extend((0..=16).map(|k| [h, h - h * k as f64 / 16.0]));
        f.extend((0..=16).map(|k| [h - h * k as f64 / 16.0, 0.0]));
        f
    }

    #[test]
    fn a_cusp_aligned_chart_follows_the_cuspidal_edge_and_is_fitted_on_few_spans() {
        let sh = shell();
        let h = 0.1;
        let cell = Cell { tip: Tip { patch: 0, uv: [0.0, 0.0], curve: 0, end: 0, axis: 1 }, hu: h, hv: h };
        let f = face(h);
        let c = Shear::new(&sh, &cell, &f).unwrap();
        let p = &*sh.patches[0];
        for k in 0..=20 {
            let v = h * (k as f64 / 10.0 - 1.0);
            let g = c.g(p, v).unwrap();
            assert!((g + 6.0 * v * v).abs() <= 1e-15, "edge at v = {v}: {g} against {}", -6.0 * v * v);
        }
        // the face lies on b ≥ 0, touching b = 0 at the tip alone, and the chart round-trips
        for uv in &f {
            let ab = c.from_uv(p, *uv).unwrap();
            assert!(ab[1] >= -1e-15, "{uv:?} at b = {}", ab[1]);
            assert!(ab[1] >= 3.9 * uv[1] * uv[1] - 1e-15, "{uv:?} at b = {}", ab[1]);
            let back = c.to_uv(p, ab[0], ab[1]).unwrap();
            assert!((back[0] - uv[0]).abs() <= 1e-15 && (back[1] - uv[1]).abs() <= 1e-15);
        }
        // it keeps the patch's orientation
        let (a0, b0) = (c.from_uv(p, [0.05, 0.05]).unwrap(), [1e-7, 0.0]);
        let (au, av) = (c.from_uv(p, [0.05 + b0[0], 0.05]).unwrap(), c.from_uv(p, [0.05, 0.05 + b0[0]]).unwrap());
        let det = (au[0] - a0[0]) * (av[1] - a0[1]) - (au[1] - a0[1]) * (av[0] - a0[0]);
        assert!(det > 0.0, "orientation {det:e}");
        let mut bx = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        for uv in &f {
            let ab = c.from_uv(p, *uv).unwrap();
            bx = [bx[0].min(ab[0]), bx[1].max(ab[0]), bx[2].min(ab[1]), bx[3].max(ab[1])];
        }
        assert!(c.box_is_regular(p, bx));
        // the sheet over the chart is a polynomial: a few spans fit it to the rounding, where a
        // graph over the tangent plane goes as the distance to the power 4/3 at the tip
        let fit = fit_surface_local(&|a, b| c.eval(p, a, b).unwrap(), (bx[0], bx[1]), (bx[2], bx[3]), 1e-13).unwrap();
        assert!(fit.uknots.len() <= 17 && fit.vknots.len() <= 17, "{} x {} spans", fit.uknots.len() - 1, fit.vknots.len() - 1);
    }

    #[test]
    fn a_split_line_along_the_cuspidal_edge_gets_no_cusp_aligned_chart() {
        // split by u = 0, nearly along the crossing and the edge: the faces either side are
        // slivers, and the edge cannot be a graph over the line's normal
        let sh = shell();
        let h = 0.1;
        let cell = Cell { tip: Tip { patch: 0, uv: [0.0, 0.0], curve: 0, end: 0, axis: 0 }, hu: h, hv: h };
        assert!(Shear::new(&sh, &cell, &face(h)).is_err());
    }

    #[test]
    fn a_stretched_chart_round_trips_keeps_orientation_and_fits_a_pinch_on_few_spans() {
        // a sheet whose normal turns across a tilted valley on the scale se = 2e-4
        let ang = 0.15f64;
        let d = [ang.cos(), ang.sin()];
        let e = [-ang.sin(), ang.cos()];
        let se = 2e-4;
        let p = Pinch { u0: 0.3, v0: 0.4, d, e, sd: 0.8, se };
        let st = Stretch { p, inside: true };
        for &(u, v) in &[(0.3, 0.4), (0.0, 0.0), (1.0, 0.8), (0.31, 0.399)] {
            let ab = st.from_uv([u, v]);
            let back = st.to_uv(ab);
            assert!((back[0] - u).abs() <= 1e-14 && (back[1] - v).abs() <= 1e-14, "{u},{v} -> {back:?}");
        }
        // positive Jacobian determinant (orientation preserved)
        let a0 = st.from_uv([0.5, 0.5]);
        let h = 1e-7;
        let au = st.from_uv([0.5 + h, 0.5]);
        let av = st.from_uv([0.5, 0.5 + h]);
        let det = (au[0] - a0[0]) * (av[1] - a0[1]) - (au[1] - a0[1]) * (av[0] - a0[0]);
        assert!(det > 0.0, "orientation {det:e}");
        // a sharp tanh transition across the valley is smooth in the stretched chart
        struct Pinched {
            u0: f64,
            v0: f64,
            e: [f64; 2],
            se: f64,
        }
        impl Patch for Pinched {
            fn eval(&self, u: f64, v: f64) -> V3 {
                let s = ((u - self.u0) * self.e[0] + (v - self.v0) * self.e[1]) / self.se;
                [u, v, s / (1.0 + s * s).sqrt()]
            }
            fn domain(&self) -> [f64; 4] {
                [0.0, 1.0, 0.0, 1.0]
            }
        }
        let pat = Pinched { u0: p.u0, v0: p.v0, e, se };
        let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let mut bx = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        for c in corners {
            let ab = st.from_uv(c);
            bx = [bx[0].min(ab[0]), bx[1].max(ab[0]), bx[2].min(ab[1]), bx[3].max(ab[1])];
        }
        let fit = fit_surface_local(&|a, b| st.eval(&pat, a, b), (bx[0], bx[1]), (bx[2], bx[3]), 1e-9).unwrap();
        assert!(fit.uknots.len() <= 16 && fit.vknots.len() <= 128, "{} x {} spans", fit.uknots.len() - 1, fit.vknots.len() - 1);
    }
}
