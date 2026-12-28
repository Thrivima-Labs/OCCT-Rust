//! The volume of the union of two solids by slices, as a check independent of the Boolean
//! operations: `∫ area(h) dh`, the area of the union's section at each height `h` taken as a
//! boundary integral `½∮(X dY − Y dX)` over the parts of each solid's section boundary outside
//! the other solid's section.
//!
//! A face's section at `h` is the level set `z(u, v) = h` of its surface's height `z` over its
//! parameters, inside the face. Its arcs start and end on the face's edges, at the exact roots of
//! the edge curve's height; loops inside the face are found from a grid and from the face's
//! critical points of height (a loop in the face encloses one, or a hole). Each arc is walked
//! (steps along the level set's tangent, each point put back on it by Newton's method) only to
//! learn its shape: the arc is then cut into pieces over which it is a graph `w(s)` of one
//! parameter `s` (`u` or `v`, whichever it moves along faster, so that `|dw/ds| ≤ 2`), and the
//! integral over each piece is taken by Gauss–Kronrod (7 and 15 points) in `s`, with `w` solved by
//! Newton at every node, pieces halved until the two rules agree.
//!
//! Where an arc of one solid's section crosses an arc of the other's, the crossing is found from
//! the polylines and solved exactly (Newton in both arcs' graph parameters). Arcs ending at the
//! same point of an edge both solids have (the solids share it) meet there and do not cross. A
//! piece between crossings is kept when it lies outside the other solid's section: the winding
//! number of that section's polylines (exact points, chords far below the clearance asked) about
//! two points of the piece, which must agree and stand clear of the other section, or the check is
//! refused. Faces both solids have (the same face in both) bound neither's part of the union.
//!
//! In height, the range is split at every height where a section changes its kind: the heights
//! of the vertices, the extreme heights along the edges and the critical heights of the faces,
//! and the heights at which the number of crossings changes (bisected). Across each interval the
//! area is smooth inside and has at most square-root ends, which the cubic substitution
//! `h = a + (b − a)(3s² − 2s³)` makes smooth (while keeping polynomials polynomial):
//! Gauss–Kronrod (7 and 15 points) in `s`, intervals halved until the two rules agree to the
//! share of the error asked. The error stated is the sum of the two rules' differences, in height
//! and (integrated) across the sections.
//!
//! As a self-check the same sections give each solid's own volume; both are reported.

use crate::error::{Result, SweepError};
use crate::tool::{uv_on, FaceGeom, Tool};
use crate::v3::*;
use occt_geom::geom2d::HCurve2d;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Edge, ShapeEnum};

/// Gauss–Kronrod 7–15 nodes on [-1, 1] (non-negative half) and weights.
#[allow(clippy::excessive_precision)]
const XGK: [f64; 8] = [
    0.991_455_371_120_812_639_206_854_697_526_329,
    0.949_107_912_342_758_524_526_189_684_047_851,
    0.864_864_423_359_769_072_789_712_788_640_926,
    0.741_531_185_599_394_439_863_864_773_280_788,
    0.586_087_235_467_691_130_294_144_845_693_013,
    0.405_845_151_377_397_166_906_606_412_076_961,
    0.207_784_955_007_898_467_600_689_403_773_245,
    0.0,
];
#[allow(clippy::excessive_precision)]
const WGK: [f64; 8] = [
    0.022_935_322_010_529_224_963_732_008_058_970,
    0.063_092_092_629_978_553_290_700_663_189_204,
    0.104_790_010_322_250_183_839_876_322_541_518,
    0.140_653_259_715_525_918_745_189_590_510_238,
    0.169_004_726_639_267_902_826_583_426_598_550,
    0.190_350_578_064_785_409_913_256_402_421_014,
    0.204_432_940_075_298_892_414_161_999_234_649,
    0.209_482_141_084_727_828_012_999_174_891_714,
];
/// Gauss 7 weights at XGK[1], XGK[3], XGK[5], XGK[7].
#[allow(clippy::excessive_precision)]
const WG: [f64; 4] = [
    0.129_484_966_168_869_693_270_611_432_679_082,
    0.279_705_391_489_276_667_901_467_771_423_780,
    0.381_830_050_505_118_944_950_369_775_488_975,
    0.417_959_183_673_469_387_755_102_040_816_327,
];

/// Gauss–Kronrod 7–15 of `f` over `[a, b]`: the Kronrod value and `|K15 − G7|`.
fn gk15(a: f64, b: f64, f: &mut dyn FnMut(f64) -> Result<f64>) -> Result<(f64, f64)> {
    let c = 0.5 * (a + b);
    let r = 0.5 * (b - a);
    let fc = f(c)?;
    let mut k = WGK[7] * fc;
    let mut g = WG[3] * fc;
    for i in 0..7 {
        let x = r * XGK[i];
        let s = f(c - x)? + f(c + x)?;
        k += WGK[i] * s;
        if i % 2 == 1 {
            g += WG[i / 2] * s;
        }
    }
    Ok((k * r, ((k - g) * r).abs()))
}

/// What the slices give.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SliceVolume {
    /// the union's volume
    pub union: f64,
    /// each solid's own volume, from the same sections
    pub own: [f64; 2],
    /// the stated error of `union` (and of each of `own`): the rules' differences, summed
    pub error: f64,
    /// sections taken
    pub sections: usize,
    /// height intervals the range was split into
    pub intervals: usize,
}

/// A face's edge occurrence: the edge (index into the tool's edges) and its parameter curve on
/// the face (a seam edge occurs twice, once with each of its curves).
struct Use {
    edge: usize,
    pc: HCurve2d,
    rev: bool,
}

/// Whether a face of one solid is shared with the other solid.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Shared {
    /// Not present in the other solid.
    No,
    /// Same face, opposite outward normals: interior wall between the solids (keep 0 copies).
    Opposite,
    /// Same face, same outward normal: coincident exterior boundary (keep 1 copy, from body 0).
    Same,
}

/// One solid prepared for slicing.
struct Body {
    tl: Tool,
    /// per face: how it relates to the other solid
    shared: Vec<Shared>,
    /// per face: its edge occurrences
    uses: Vec<Vec<Use>>,
    /// per face: its interior critical points of height (parameters)
    crit: Vec<Vec<[f64; 2]>>,
    /// per edge: the parameters splitting it where its height is extreme (its ends included),
    /// so that each piece meets a height once at most
    mono: Vec<Vec<f64>>,
}

/// One piece of a section arc over which the arc is a graph: `w(s)` with `s` the parameter
/// `axis` (0: u, 1: v) running from `s0` to `s1` (either way, the section's boundary direction),
/// starting values from `guide` (walked points, in order).
#[derive(Clone)]
struct Graph {
    body: usize,
    face: usize,
    axis: usize,
    s0: f64,
    s1: f64,
    guide: Vec<[f64; 2]>,
    /// the walked arc it is a piece of (the index of the arc's first piece), pieces of one arc
    /// in order
    arc: usize,
    /// the piece's ends are ends of its arc (on an edge), as opposed to cuts between pieces
    end0: bool,
    end1: bool,
}

/// Plane frame: `dir` the height direction, `e1`, `e2` across, `o` an origin near the solids.
struct Frame {
    dir: V3,
    e1: V3,
    e2: V3,
    o: V3,
}

impl Frame {
    fn xy(&self, p: V3) -> [f64; 2] {
        let q = sub(p, self.o);
        [dot(q, self.e1), dot(q, self.e2)]
    }
}

struct Ctx<'a> {
    bodies: [&'a Body; 2],
    fr: Frame,
    scale: f64,
}

fn refuse(s: impl Into<String>) -> SweepError {
    SweepError::Accuracy(format!("slice check: {}", s.into()))
}

impl Ctx<'_> {
    fn face(&self, b: usize, f: usize) -> &FaceGeom {
        &self.bodies[b].tl.faces[f]
    }

    /// Height minus `h`, and its gradient in the parameters.
    fn level(&self, fg: &FaceGeom, uv: [f64; 2], h: f64) -> (f64, [f64; 2]) {
        let (p, su, sv) = fg.d1(uv[0], uv[1]);
        (
            dot(p, self.fr.dir) - h,
            [dot(su, self.fr.dir), dot(sv, self.fr.dir)],
        )
    }

    /// `uv` put on the level set by Newton's method along the gradient.
    fn onto(&self, fg: &FaceGeom, mut uv: [f64; 2], h: f64) -> Option<[f64; 2]> {
        for _ in 0..60 {
            let (f, g) = self.level(fg, uv, h);
            let gg = g[0] * g[0] + g[1] * g[1];
            if !f.is_finite() || gg <= 0.0 {
                return None;
            }
            let d = [-f * g[0] / gg, -f * g[1] / gg];
            uv = add2(uv, d);
            if f.abs() <= 1e-14 * self.scale {
                return Some(uv);
            }
        }
        let (f, _) = self.level(fg, uv, h);
        (f.abs() <= 1e-12 * self.scale).then_some(uv)
    }

    /// `w` with `level(s, w) = 0` (the graph's other parameter), by Newton from `w0`.
    fn solve_w(&self, fg: &FaceGeom, axis: usize, s: f64, w0: f64, h: f64) -> Option<f64> {
        let mut w = w0;
        let at = |w: f64| if axis == 0 { [s, w] } else { [w, s] };
        for _ in 0..60 {
            let (f, g) = self.level(fg, at(w), h);
            let gw = g[1 - axis];
            if !f.is_finite() || gw == 0.0 {
                return None;
            }
            let d = -f / gw;
            w += d;
            if f.abs() <= 1e-14 * self.scale && d.abs() <= 1e-15 * (1.0 + w.abs()) {
                return Some(w);
            }
            if f.abs() <= 1e-14 * self.scale {
                return Some(w);
            }
        }
        let (f, _) = self.level(fg, at(w), h);
        (f.abs() <= 1e-12 * self.scale).then_some(w)
    }

    /// The level set's tangent in the parameters, turned so that it runs the way the section's
    /// boundary does (counter-clockwise seen from `dir`: along `dir × n`, `n` outward), and the
    /// 3D speed along it.
    fn tangent(&self, fg: &FaceGeom, uv: [f64; 2], h: f64) -> ([f64; 2], f64) {
        let (_, g) = self.level(fg, uv, h);
        let (_, su, sv) = fg.d1(uv[0], uv[1]);
        let mut t = [-g[1], g[0]];
        let t3 = add(mul(su, t[0]), mul(sv, t[1]));
        let n = fg.normal(uv[0], uv[1]);
        if dot(t3, cross(self.fr.dir, n)) < 0.0 {
            t = [-t[0], -t[1]];
        }
        (t, norm(t3))
    }

    /// A graph piece's point at `s` (parameters), `w` started from its guide.
    fn graph_uv(&self, g: &Graph, s: f64, h: f64) -> Result<[f64; 2]> {
        let fg = self.face(g.body, g.face);
        let a = g.axis;
        // the guide points bracketing s (monotone along axis `a`)
        let gd = &g.guide;
        let asc = g.s1 >= g.s0;
        let idx = gd.partition_point(|p| if asc { p[a] < s } else { p[a] > s });
        let k = if idx == 0 {
            0
        } else if idx >= gd.len() {
            gd.len() - 2
        } else {
            idx - 1
        };
        let (p, q) = (gd[k], gd[k + 1]);
        let t = if q[a] != p[a] {
            ((s - p[a]) / (q[a] - p[a])).clamp(0.0, 1.0)
        } else {
            0.5
        };
        let w0 = p[1 - a] + (q[1 - a] - p[1 - a]) * t;
        let w = self
            .solve_w(fg, a, s, w0, h)
            .ok_or_else(|| refuse("a section point could not be solved"))?;
        Ok(if a == 0 { [s, w] } else { [w, s] })
    }

    /// The graph piece's plane point and its derivative in `s`.
    fn graph_xy(&self, g: &Graph, s: f64, h: f64) -> Result<([f64; 2], [f64; 2])> {
        let fg = self.face(g.body, g.face);
        let uv = self.graph_uv(g, s, h)?;
        let (p, su, sv) = fg.d1(uv[0], uv[1]);
        let (_, gr) = self.level(fg, uv, h);
        let a = g.axis;
        let (ss, sw) = if a == 0 { (su, sv) } else { (sv, su) };
        let dw = -gr[a] / gr[1 - a];
        let dp = add(ss, mul(sw, dw));
        Ok((self.fr.xy(p), [dot(dp, self.fr.e1), dot(dp, self.fr.e2)]))
    }

    /// `½∫(X dY − Y dX)` over the graph piece from `a` to `b` (in `s`), adaptive: the value and
    /// the rules' difference.
    fn graph_integral(&self, g: &Graph, a: f64, b: f64, h: f64, target: f64) -> Result<(f64, f64)> {
        let mut stack = vec![(a, b, 0usize)];
        let (mut sum, mut err) = (0.0, 0.0);
        let len = (b - a).abs().max(1e-300);
        while let Some((x0, x1, depth)) = stack.pop() {
            let mut f = |s: f64| -> Result<f64> {
                let (p, d) = self.graph_xy(g, s, h)?;
                Ok(0.5 * (p[0] * d[1] - p[1] * d[0]))
            };
            let (v, e) = gk15(x0, x1, &mut f)?;
            let share = target * (x1 - x0).abs() / len;
            if e <= share || e <= 1e-15 * self.scale * self.scale {
                sum += v;
                err += e;
            } else if depth >= 30 {
                if std::env::var_os("OCCT_SLICE_DEBUG").is_some() {
                    eprintln!(
                        "slice: no convergence h {h} face {} axis {} [{x0}, {x1}] of [{a}, {b}] v {v} e {e} share {share}; guide {:?}",
                        g.face, g.axis, g.guide
                    );
                }
                return Err(refuse("a section arc's integral does not converge"));
            } else {
                let m = 0.5 * (x0 + x1);
                stack.push((x0, m, depth + 1));
                stack.push((m, x1, depth + 1));
            }
        }
        Ok((sum, err))
    }
}

impl Body {
    fn new(shape: &occt_topo::Shape, other: &occt_topo::Shape, dir: V3) -> Result<Body> {
        let tl = Tool::new(shape)?;
        let mut omap = occt_topo::IndexedMapOfShape::new();
        occt_topo::top_exp::map_shapes(other, ShapeEnum::Face, &mut omap);
        let shared = tl
            .faces
            .iter()
            .map(|f| {
                let k = omap.find_index(f.face.as_shape());
                if k == 0 {
                    Shared::No
                } else if omap.find_key(k).orientation() == f.face.as_shape().orientation() {
                    Shared::Same
                } else {
                    Shared::Opposite
                }
            })
            .collect();
        let mut emap = occt_topo::IndexedMapOfShape::new();
        for e in &tl.edges {
            emap.add(e.edge.as_shape());
        }
        let mut uses = Vec::with_capacity(tl.faces.len());
        for fg in &tl.faces {
            let mut list = Vec::new();
            let fwd = occt_topo::Face::from_shape_unchecked(
                fg.face.as_shape().oriented(occt_topo::Orientation::Forward),
            );
            let mut ex = Explorer::find(fwd.as_shape(), ShapeEnum::Edge);
            while ex.more() {
                let e = Edge::from_shape_unchecked(ex.current().clone());
                let k = emap.find_index(e.as_shape());
                if k > 0 && !tl.edges[k - 1].degenerate {
                    let (pc, _, _, _) = bt::curve_on_surface(&e, &fwd);
                    if let Some(pc) = pc {
                        let rev = e.as_shape().orientation() == occt_topo::Orientation::Reversed;
                        list.push(Use {
                            edge: k - 1,
                            pc,
                            rev,
                        });
                    }
                }
                ex.next();
            }
            uses.push(list);
        }
        let mut crit = Vec::with_capacity(tl.faces.len());
        for fg in &tl.faces {
            crit.push(critical_points(fg, dir, tl.scale));
        }
        let mono = tl
            .edges
            .iter()
            .map(|e| {
                let mut ts = vec![e.t0];
                if !e.degenerate {
                    let d = |t: f64| dot(e.d1(t).1, dir);
                    ts.extend(roots(e.t0, e.t1, 512, &d));
                }
                ts.push(e.t1);
                ts
            })
            .collect();
        Ok(Body {
            tl,
            shared,
            uses,
            crit,
            mono,
        })
    }
}

/// The face's interior points where the height has a critical point (`∇z ⟂` the surface), from
/// a grid by Newton's method on the gradient, deduplicated.
fn critical_points(fg: &FaceGeom, dir: V3, scale: f64) -> Vec<[f64; 2]> {
    let [u0, u1, v0, v1] = fg.ub;
    let n = 16;
    let mut out: Vec<[f64; 2]> = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            let mut uv = [
                u0 + (u1 - u0) * (i as f64 + 0.5) / (n as f64 + 1.0),
                v0 + (v1 - v0) * (j as f64 + 0.5) / (n as f64 + 1.0),
            ];
            let mut ok = false;
            for _ in 0..40 {
                let d = fg.d2(uv[0], uv[1]);
                let g = [dot(d.su, dir), dot(d.sv, dir)];
                let hm = [
                    [dot(d.suu, dir), dot(d.suv, dir)],
                    [dot(d.suv, dir), dot(d.svv, dir)],
                ];
                let det = hm[0][0] * hm[1][1] - hm[0][1] * hm[1][0];
                if !det.is_finite() || det.abs() < 1e-300 {
                    break;
                }
                let du = (hm[1][1] * g[0] - hm[0][1] * g[1]) / det;
                let dv = (-hm[1][0] * g[0] + hm[0][0] * g[1]) / det;
                uv = [uv[0] - du, uv[1] - dv];
                let speed = norm(d.su).max(norm(d.sv)).max(1e-300);
                if (g[0].abs() + g[1].abs()) <= 1e-13 * speed {
                    ok = true;
                    break;
                }
            }
            if !ok || uv[0] < u0 || uv[0] > u1 || uv[1] < v0 || uv[1] > v1 {
                continue;
            }
            if !fg.inside(uv[0], uv[1]) {
                continue;
            }
            let p = fg.point(uv[0], uv[1]);
            if out
                .iter()
                .any(|q| norm(sub(fg.point(q[0], q[1]), p)) <= 1e-9 * scale)
            {
                continue;
            }
            out.push(uv);
        }
    }
    out
}

/// Roots of `g` on `[a, b]`: sign changes on a sampling of `n` steps, each closed by bisection
/// with secant steps.
fn roots(a: f64, b: f64, n: usize, g: &dyn Fn(f64) -> f64) -> Vec<f64> {
    let mut out = Vec::new();
    let mut x0 = a;
    let mut f0 = g(a);
    for i in 1..=n {
        let x1 = a + (b - a) * i as f64 / n as f64;
        let f1 = g(x1);
        if f0 == 0.0 {
            out.push(x0);
        } else if f0 * f1 < 0.0 {
            let (mut lo, mut hi, mut flo) = (x0, x1, f0);
            for _ in 0..200 {
                let m = 0.5 * (lo + hi);
                let fm = g(m);
                if fm == 0.0 {
                    lo = m;
                    hi = m;
                    break;
                }
                if fm * flo < 0.0 {
                    hi = m;
                } else {
                    lo = m;
                    flo = fm;
                }
                if hi - lo <= 4.0 * f64::EPSILON * (1.0 + m.abs()) {
                    break;
                }
            }
            out.push(0.5 * (lo + hi));
        }
        x0 = x1;
        f0 = f1;
    }
    if f0 == 0.0 {
        out.push(b);
    }
    out
}

/// The heights at which a section can change its kind: vertices, extreme heights along edges,
/// critical heights of faces.
fn critical_heights(b: &Body, dir: V3) -> Vec<f64> {
    let mut hs = Vec::new();
    for (ei, e) in b.tl.edges.iter().enumerate() {
        if e.degenerate {
            continue;
        }
        for &t in &b.mono[ei] {
            hs.push(dot(e.point(t), dir));
        }
    }
    for (fi, cs) in b.crit.iter().enumerate() {
        for c in cs {
            hs.push(dot(b.tl.faces[fi].point(c[0], c[1]), dir));
        }
    }
    hs
}

/// A tiny bridge closing the surface-fit gap at a B-rep edge between an exiting face arc and an
/// entering face arc of the same body at the same edge parameter `t`.
struct Bridge {
    p0: [f64; 2],
    p1: [f64; 2],
    /// Whether either face meeting at this edge is shared with the other body.
    any_shared: bool,
}

/// One solid's section arcs at `h`, as graph pieces, together with any tiny edge-gap bridges
/// needed to close its 2D section loop.
fn body_section(cx: &Ctx, bi: usize, h: f64) -> Result<(Vec<Graph>, Vec<Bridge>)> {
    let b = cx.bodies[bi];
    let mut out = Vec::new();
    // (edge_index, t, face_index, entering, xy)
    let mut hits: Vec<(usize, f64, usize, bool, [f64; 2])> = Vec::new();
    for fi in 0..b.tl.faces.len() {
        face_section(cx, bi, fi, h, &mut out, &mut hits)?;
    }
    let mut bridges = Vec::new();
    let mut used = vec![false; hits.len()];
    for i in 0..hits.len() {
        if used[i] || hits[i].3 {
            continue;
        }
        // exit hit i: find matching entry hit on the same edge at the same parameter t
        let (ei, ti, fi, _, p0) = hits[i];
        let span = (b.tl.edges[ei].t1 - b.tl.edges[ei].t0).abs().max(1.0);
        let mut best: Option<(f64, usize)> = None;
        for j in 0..hits.len() {
            if used[j] || !hits[j].3 || hits[j].0 != ei {
                continue;
            }
            let dt = (hits[j].1 - ti).abs();
            if dt <= 1e-2 * span && best.is_none_or(|b| dt < b.0) {
                best = Some((dt, j));
            }
        }
        if let Some((_, j)) = best {
            used[i] = true;
            used[j] = true;
            let p1 = hits[j].4;
            if dist2(p0, p1) > 1e-14 * cx.scale {
                let any_shared =
                    b.shared[fi] != Shared::No || b.shared[hits[j].2] != Shared::No;
                bridges.push(Bridge {
                    p0,
                    p1,
                    any_shared,
                });
            }
        }
    }
    Ok((out, bridges))
}

/// A walked arc: its points (parameters), in the boundary's direction, closed or from edge to
/// edge.
struct Walked {
    pts: Vec<[f64; 2]>,
    closed: bool,
}

fn face_section(
    cx: &Ctx,
    bi: usize,
    fi: usize,
    h: f64,
    out: &mut Vec<Graph>,
    hits: &mut Vec<(usize, f64, usize, bool, [f64; 2])>,
) -> Result<()> {
    let b = cx.bodies[bi];
    let fg = &b.tl.faces[fi];
    let dir = cx.fr.dir;
    let [u0, u1, v0, v1] = fg.ub;
    let uvs = (u1 - u0).abs().max((v1 - v0).abs());
    // edge points: (uv, entering)
    let mut ends: Vec<([f64; 2], bool)> = Vec::new();
    for us in &b.uses[fi] {
        let g = |t: f64| {
            let uv = uv_on(&us.pc, t);
            dot(fg.point(uv[0], uv[1]), dir) - h
        };
        let mut ts = Vec::new();
        for w in b.mono[us.edge].windows(2) {
            ts.extend(roots(w[0], w[1], 4, &g));
        }
        for t in ts {
            let uv = uv_on(&us.pc, t);
            let (tg, _) = cx.tangent(fg, uv, h);
            let tn = norm2(tg);
            if tn <= 0.0 || !tn.is_finite() {
                return Err(refuse("a section meets an edge where its tangent vanishes"));
            }
            let mut enter = None;
            for f in [1e-6, 1e-7, 1e-8, 3e-9] {
                let step = f * uvs / tn;
                let fwd = add2(uv, mul2(tg, step));
                let bwd = sub2(uv, mul2(tg, step));
                let (fi_in, bi_in) = (in_face(fg, fwd), in_face(fg, bwd));
                if fi_in != bi_in {
                    enter = Some(fi_in);
                    break;
                }
            }
            if enter.is_none() {
                let (_, mut et) = crate::tool::uv_d1(&us.pc, t);
                if us.rev {
                    et = [-et[0], -et[1]];
                }
                let etn = norm2(et);
                let c = cross2(et, tg);
                if etn > 0.0 && c.abs() > 1e-12 * etn * tn {
                    enter = Some(c > 0.0);
                }
            }
            let Some(fi_in) = enter else {
                // runs along the edge or just touches it: only at a critical height
                return Err(refuse("a section runs along an edge"));
            };
            let xy = cx.fr.xy(fg.point(uv[0], uv[1]));
            hits.push((us.edge, t, fi, fi_in, xy));
            ends.push((uv, fi_in));
        }
    }
    if std::env::var_os("OCCT_SLICE_DEBUG").is_some() {
        eprintln!(
            "slice: body {bi} face {fi} h {h}: ub {:?}, {} uses, ends {:?}",
            fg.ub,
            b.uses[fi].len(),
            ends
        );
    }
    let mut walked: Vec<Walked> = Vec::new();
    let mut used = vec![false; ends.len()];
    for k in 0..ends.len() {
        if !ends[k].1 {
            continue;
        }
        used[k] = true;
        let w = walk(cx, fg, ends[k].0, h, uvs, Some((&ends, &mut used)))?;
        walked.push(w);
    }
    if used.iter().any(|u| !u) {
        return Err(refuse("a section leaves a face where no arc of it enters"));
    }
    // loops inside the face: seeds from a grid and from the critical points
    let mut seeds: Vec<[f64; 2]> = Vec::new();
    let n = 20;
    let at = |i: usize, j: usize| {
        [
            u0 + (u1 - u0) * i as f64 / n as f64,
            v0 + (v1 - v0) * j as f64 / n as f64,
        ]
    };
    let lv = |uv: [f64; 2]| dot(fg.point(uv[0], uv[1]), dir) - h;
    let mut grid = vec![0.0; (n + 1) * (n + 1)];
    for i in 0..=n {
        for j in 0..=n {
            grid[i * (n + 1) + j] = lv(at(i, j));
        }
    }
    for i in 0..=n {
        for j in 0..=n {
            let p = at(i, j);
            let fp = grid[i * (n + 1) + j];
            for (ni, nj) in [(i + 1, j), (i, j + 1)] {
                if ni > n || nj > n {
                    continue;
                }
                let fq = grid[ni * (n + 1) + nj];
                if fp * fq < 0.0 {
                    let q = at(ni, nj);
                    let t = roots(0.0, 1.0, 1, &|t| lv(lerp2(p, q, t)));
                    if let Some(&t) = t.first() {
                        seeds.push(lerp2(p, q, t));
                    }
                }
            }
        }
    }
    for c in &b.crit[fi] {
        let fc = lv(*c);
        for d in [[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]] {
            let far = [
                c[0] + d[0] * (u1 - u0).abs(),
                c[1] + d[1] * (v1 - v0).abs(),
            ];
            if fc == 0.0 {
                continue;
            }
            // the first change of sign going out from the critical point, on steps growing
            // geometrically from 1e-12 of the range (the loop round it can be very small)
            let g = |t: f64| lv(lerp2(*c, far, t));
            let mut t0 = 0.0;
            let mut t1 = 1e-12;
            while t1 <= 1.0 {
                if g(t1) * fc < 0.0 {
                    if let Some(&t) = roots(t0, t1, 1, &g).first() {
                        seeds.push(lerp2(*c, far, t));
                    }
                    break;
                }
                t0 = t1;
                t1 *= 1.5;
            }
        }
    }
    for s in seeds {
        if !in_face(fg, s) {
            continue;
        }
        let Some(s) = cx.onto(fg, s, h) else {
            continue;
        };
        let near = walked.iter().any(|w| {
            w.pts
                .windows(2)
                .any(|p| seg_dist2(s, p[0], p[1]) <= 1e-3 * uvs)
        });
        if near {
            continue;
        }
        if std::env::var_os("OCCT_SLICE_DEBUG").is_some() {
            eprintln!("slice: loop seed {s:?}, walked {}", walked.len());
        }
        let w = walk(cx, fg, s, h, uvs, None)?;
        if !w.closed {
            return Err(refuse("a section arc found inside a face reaches its edge"));
        }
        walked.push(w);
    }
    for w in walked {
        graphs_of(cx, bi, fi, &w, h, out)?;
    }
    Ok(())
}

/// Whether `uv` lies in the face: within its parameter bounds (the face's classifier takes a
/// periodic surface's parameters modulo the period) and in its domain.
fn in_face(fg: &FaceGeom, uv: [f64; 2]) -> bool {
    let [u0, u1, v0, v1] = fg.ub;
    let m = 1e-12 * ((u1 - u0).abs() + (v1 - v0).abs());
    uv[0] >= u0 - m && uv[0] <= u1 + m && uv[1] >= v0 - m && uv[1] <= v1 + m && fg.inside(uv[0], uv[1])
}

/// Distance from `p` to the segment `ab` (2D).
fn seg_dist2(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let ab = sub2(b, a);
    let l2 = dot2(ab, ab);
    let t = if l2 > 0.0 {
        (dot2(sub2(p, a), ab) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    dist2(p, lerp2(a, b, t))
}

/// Walks the level set from `start` the boundary's way: to an exit point among `ends` (marked
/// used), or round to `start` again when `ends` is `None` (a loop).
type EndList<'a> = (&'a [([f64; 2], bool)], &'a mut [bool]);

fn walk(
    cx: &Ctx,
    fg: &FaceGeom,
    start: [f64; 2],
    h: f64,
    uvs: f64,
    mut ends: Option<EndList<'_>>,
) -> Result<Walked> {
    let lmax = cx.scale / 40.0;
    let mut pts = vec![start];
    let mut cur = start;
    let (mut t, mut sp) = cx.tangent(fg, cur, h);
    let mut step = 0.25 * lmax;
    let mut travelled = 0.0;
    for _ in 0..200_000 {
        let tn = norm2(t);
        if !(tn > 0.0 && sp > 0.0) {
            return Err(refuse("a section's tangent vanishes inside a face"));
        }
        // a step of `step` in space, and of at most 1/64 of the parameter range (near a pole
        // a small step in space is a large one in the parameters)
        let mut duv = mul2(t, step / sp);
        let cap = norm2(duv) / (uvs / 64.0);
        if cap > 1.0 {
            duv = mul2(duv, 1.0 / cap);
        }
        let Some(next) = cx.onto(fg, add2(cur, duv), h) else {
            step *= 0.5;
            if step < 1e-12 * cx.scale {
                return Err(refuse("a section could not be followed"));
            }
            continue;
        };
        let (t2, sp2) = cx.tangent(fg, next, h);
        // turn per step in space at most 0.05 rad, so chords stay within 3e-4 of their length
        let cosang = dot2(t, t2) / (norm2(t) * norm2(t2));
        let len3 = norm(sub(fg.point(next[0], next[1]), fg.point(cur[0], cur[1])));
        if cosang < occt_libm::cos(0.05f64) || len3 > 1.5 * step || norm2(sub2(next, cur)) > 1.5 * norm2(duv) {
            step *= 0.5;
            if step < 1e-12 * cx.scale {
                return Err(refuse("a section turns too sharply to follow"));
            }
            continue;
        }
        // an exit passed between the two points (the arc can leave and come back between
        // them, a little way across the edge): it lies by the chord, within its sagitta
        if let Some((ends, used)) = ends.as_mut() {
            let chord = dist2(cur, next);
            let dir2 = sub2(next, cur);
            let near = ends.iter().enumerate().find(|(k, (uv, enter))| {
                !*enter
                    && !used[*k]
                    && dot2(sub2(*uv, cur), dir2) > 0.0
                    && seg_dist2(*uv, cur, next) <= 0.02 * chord + 1e-9 * uvs
            });
            if let Some((k, _)) = near {
                used[k] = true;
                pts.push(ends[k].0);
                return Ok(Walked { pts, closed: false });
            }
        }
        if !in_face(fg, next) {
            let Some((ends, used)) = ends.as_mut() else {
                if std::env::var_os("OCCT_SLICE_DEBUG").is_some() {
                    eprintln!("slice: loop leaves at {cur:?} -> {next:?} after {} points", pts.len());
                }
                return Err(refuse("a loop inside a face reaches its edge"));
            };
            // where it leaves, between `cur` and `next`, by bisection along the level set
            let (mut lo, mut hi) = (cur, next);
            for _ in 0..60 {
                let Some(m) = cx.onto(fg, lerp2(lo, hi, 0.5), h) else {
                    break;
                };
                if in_face(fg, m) {
                    lo = m;
                } else {
                    hi = m;
                }
                if dist2(lo, hi) <= 1e-13 * uvs {
                    break;
                }
            }
            // the nearest unused exit to it
            let mut best: Option<(f64, usize)> = None;
            for (k, (uv, enter)) in ends.iter().enumerate() {
                if *enter || used[k] {
                    continue;
                }
                let d = seg_dist2(*uv, lo, hi);
                if best.is_none_or(|b| d < b.0) {
                    best = Some((d, k));
                }
            }
            let Some((d, k)) = best else {
                return Err(refuse("a section arc leaves a face at no exit"));
            };
            if d > 1e-6 * uvs {
                return Err(refuse("a section arc leaves a face away from its exits"));
            }
            used[k] = true;
            pts.push(ends[k].0);
            return Ok(Walked { pts, closed: false });
        }
        // for a loop: back at the start, which passed between the last two points (in space:
        // the start lies by the segment, within its sagitta (a turn of 0.05 at most: 0.6%
        // of its length), before `next` and after `cur`)
        if ends.is_none() && travelled > 4.0 * step {
            let (pc, pn, ps) = (
                fg.point(cur[0], cur[1]),
                fg.point(next[0], next[1]),
                fg.point(start[0], start[1]),
            );
            let seg = sub(pn, pc);
            let l2 = dot(seg, seg);
            let f = if l2 > 0.0 { dot(sub(ps, pc), seg) / l2 } else { -1.0 };
            if (0.0..=1.0).contains(&f) && norm(sub(ps, add(pc, mul(seg, f)))) <= 0.02 * len3.max(1e-300)
            {
                pts.push(start);
                return Ok(Walked { pts, closed: true });
            }
        }
        travelled += len3;
        pts.push(next);
        cur = next;
        t = t2;
        sp = sp2;
        if cosang > occt_libm::cos(0.0125f64) {
            step = (step * 1.5).min(lmax);
        }
    }
    Err(refuse("a section arc does not end"))
}

/// Cuts a walked arc into graph pieces.
fn graphs_of(cx: &Ctx, bi: usize, fi: usize, w: &Walked, h: f64, out: &mut Vec<Graph>) -> Result<()> {
    let fg = cx.face(bi, fi);
    let n = w.pts.len();
    if n < 2 {
        return Err(refuse("a section arc of one point"));
    }
    let tans: Vec<[f64; 2]> = w.pts.iter().map(|p| cx.tangent(fg, *p, h).0).collect();
    let mut axis = if tans[0][0].abs() >= tans[0][1].abs() { 0 } else { 1 };
    let mut start = 0usize;
    let arc = out.len();
    for (k, &t) in tans.iter().enumerate().take(n).skip(1) {
        let other = 1 - axis;
        let switch = t[other].abs() > 2.0 * t[axis].abs();
        if switch || k == n - 1 {
            // the piece from start to k (a switch point is shared by both pieces)
            let guide: Vec<[f64; 2]> = w.pts[start..=k].to_vec();
            let (s0, s1) = (guide[0][axis], guide[guide.len() - 1][axis]);
            // monotone along the axis
            let mono = guide
                .windows(2)
                .all(|p| (p[1][axis] - p[0][axis]) * (s1 - s0) >= 0.0);
            if !mono || s0 == s1 {
                return Err(refuse("a section arc is not a graph over its pieces"));
            }
            out.push(Graph {
                body: bi,
                face: fi,
                axis,
                s0,
                s1,
                guide,
                arc,
                end0: start == 0 && !w.closed,
                end1: k == n - 1 && !w.closed,
            });
            start = k;
            if switch {
                axis = other;
            }
        }
    }
    Ok(())
}

/// A crossing between body 0 and body 1: either graph `ga` crossing graph `gb`, or one body's
/// graph crossing a tiny sewn-edge gap bridge of the other body (`ga` or `gb` is `None`).
struct Crossing {
    ga: Option<usize>,
    sa: f64,
    gb: Option<usize>,
    sb: f64,
    p: [f64; 2],
}

/// A graph piece's plane polyline with bounding boxes (overall and per chunk of 8 segments) for
/// fast pruning in crossing detection and winding-number queries.
struct Poly {
    pts: Vec<(f64, [f64; 2])>,
    bbox: [f64; 4],
    max_len: f64,
    /// `(start_seg, end_seg, bbox, max_len)`
    chunks: Vec<(usize, usize, [f64; 4], f64)>,
}

fn poly_of(cx: &Ctx, g: &Graph) -> Poly {
    let fg = cx.face(g.body, g.face);
    let mut pts = Vec::with_capacity(g.guide.len());
    for p in &g.guide {
        pts.push((p[g.axis], cx.fr.xy(fg.point(p[0], p[1]))));
    }
    let mut bbox = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    let mut max_len = 0.0f64;
    let nseg = pts.len().saturating_sub(1);
    let mut chunks = Vec::with_capacity(nseg.div_ceil(8));
    let mut s = 0;
    while s < nseg {
        let e = (s + 8).min(nseg);
        let mut cb = [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        let mut cl = 0.0f64;
        for k in s..e {
            let (p0, p1) = (pts[k].1, pts[k + 1].1);
            for p in [p0, p1] {
                cb[0] = cb[0].min(p[0]);
                cb[1] = cb[1].min(p[1]);
                cb[2] = cb[2].max(p[0]);
                cb[3] = cb[3].max(p[1]);
            }
            cl = cl.max(dist2(p0, p1));
        }
        bbox[0] = bbox[0].min(cb[0]);
        bbox[1] = bbox[1].min(cb[1]);
        bbox[2] = bbox[2].max(cb[2]);
        bbox[3] = bbox[3].max(cb[3]);
        max_len = max_len.max(cl);
        chunks.push((s, e, cb, cl));
        s = e;
    }
    Poly {
        pts,
        bbox,
        max_len,
        chunks,
    }
}

fn bbox_meet(x: [f64; 4], y: [f64; 4], m: f64) -> bool {
    x[0] <= y[2] + m && y[0] <= x[2] + m && x[1] <= y[3] + m && y[1] <= x[3] + m
}

fn point_to_bbox_dist(p: [f64; 2], b: [f64; 4]) -> f64 {
    let dx = (b[0] - p[0]).max(0.0).max(p[0] - b[2]);
    let dy = (b[1] - p[1]).max(0.0).max(p[1] - b[3]);
    dx.hypot(dy)
}

/// Minimum distance between two 2D segments `p0..p1` and `q0..q1`.
fn seg_seg_dist(p0: [f64; 2], p1: [f64; 2], q0: [f64; 2], q1: [f64; 2]) -> f64 {
    if seg_x(p0, p1, q0, q1).is_some() {
        return 0.0;
    }
    seg_dist2(p0, q0, q1)
        .min(seg_dist2(p1, q0, q1))
        .min(seg_dist2(q0, p0, p1))
        .min(seg_dist2(q1, p0, p1))
}

/// Segment intersection parameters (2D), when they cross.
fn seg_x(p0: [f64; 2], p1: [f64; 2], q0: [f64; 2], q1: [f64; 2]) -> Option<(f64, f64)> {
    let r = sub2(p1, p0);
    let s = sub2(q1, q0);
    let den = cross2(r, s);
    if den == 0.0 {
        return None;
    }
    let qp = sub2(q0, p0);
    let t = cross2(qp, s) / den;
    let u = cross2(qp, r) / den;
    let m = 1e-9;
    (t >= -m && t <= 1.0 + m && u >= -m && u <= 1.0 + m).then_some((t, u))
}

/// Exact winding number of the closed curves made of `gs`/`polys` + `bridges` about `p`, and
/// the least distances from `p` to non-shared and shared faces of that body. Any segment closer
/// to `p` than `0.3` times its length is subdivided adaptively on the exact graph until `p`
/// stands clear of its chord.
fn winding_exact(
    cx: &Ctx,
    other_body: usize,
    gs: &[Graph],
    polys: &[Poly],
    bridges: &[Bridge],
    p: [f64; 2],
    h: f64,
) -> Result<(f64, f64, f64)> {
    let mut ang = 0.0;
    let mut d_ext = f64::INFINITY;
    let mut d_shr = f64::INFINITY;
    for (g, pl) in gs.iter().zip(polys.iter()) {
        let is_shr = cx.bodies[other_body].shared[g.face] != Shared::No;
        let dmin = if is_shr { &mut d_shr } else { &mut d_ext };
        let db = point_to_bbox_dist(p, pl.bbox);
        if db > 0.3 * pl.max_len {
            for w in pl.pts.windows(2) {
                let a = sub2(w[0].1, p);
                let b = sub2(w[1].1, p);
                ang += cross2(a, b).atan2(dot2(a, b));
                *dmin = dmin.min(seg_dist2(p, w[0].1, w[1].1));
            }
            continue;
        }
        for &(s0, s1, cb, cl) in &pl.chunks {
            if point_to_bbox_dist(p, cb) > 0.3 * cl {
                for k in s0..s1 {
                    let a = sub2(pl.pts[k].1, p);
                    let b = sub2(pl.pts[k + 1].1, p);
                    ang += cross2(a, b).atan2(dot2(a, b));
                    *dmin = dmin.min(seg_dist2(p, pl.pts[k].1, pl.pts[k + 1].1));
                }
                continue;
            }
            for k in s0..s1 {
                let (sa, pa) = pl.pts[k];
                let (sb, pb) = pl.pts[k + 1];
                let (da, dd) = winding_seg(cx, g, sa, pa, sb, pb, p, h, 0)?;
                ang += da;
                *dmin = dmin.min(dd);
            }
        }
    }
    for br in bridges {
        let a = sub2(br.p0, p);
        let b = sub2(br.p1, p);
        ang += cross2(a, b).atan2(dot2(a, b));
        let d = seg_dist2(p, br.p0, br.p1);
        if br.any_shared {
            d_shr = d_shr.min(d);
        } else {
            d_ext = d_ext.min(d);
        }
    }
    Ok((ang / (2.0 * std::f64::consts::PI), d_ext, d_shr))
}

#[allow(clippy::too_many_arguments)]
fn winding_seg(
    cx: &Ctx,
    g: &Graph,
    sa: f64,
    pa: [f64; 2],
    sb: f64,
    pb: [f64; 2],
    p: [f64; 2],
    h: f64,
    depth: usize,
) -> Result<(f64, f64)> {
    let len = dist2(pa, pb);
    let d = seg_dist2(p, pa, pb);
    if d > 0.3 * len || depth >= 28 || len <= 1e-14 * cx.scale {
        let a = sub2(pa, p);
        let b = sub2(pb, p);
        return Ok((cross2(a, b).atan2(dot2(a, b)), d));
    }
    let sm = 0.5 * (sa + sb);
    let (pm, _) = cx.graph_xy(g, sm, h)?;
    let (a1, d1) = winding_seg(cx, g, sa, pa, sm, pm, p, h, depth + 1)?;
    let (a2, d2) = winding_seg(cx, g, sm, pm, sb, pb, p, h, depth + 1)?;
    Ok((a1 + a2, d1.min(d2)))
}

fn at_arc_end(g: &Graph, s: f64) -> bool {
    let span = (g.s1 - g.s0).abs();
    (g.end0 && (s - g.s0).abs() <= 1e-9 * span) || (g.end1 && (s - g.s1).abs() <= 1e-9 * span)
}

/// Recursively finds all crossings between a segment of `ga[i]` and a segment of `gb[j]`.
/// Subdivides whenever the two segments come within `0.25 * (la + lb)` without a provably unique
/// transversal crossing (Rolle's theorem on the tangent turns), so even very shallow crossings
/// near a tangency height are all found.
#[allow(clippy::too_many_arguments)]
fn search_pair(
    cx: &Ctx,
    ga: &Graph,
    gb: &Graph,
    i: usize,
    j: usize,
    sa0: f64,
    pa0: [f64; 2],
    sa1: f64,
    pa1: [f64; 2],
    sag_a: f64,
    sb0: f64,
    pb0: [f64; 2],
    sb1: f64,
    pb1: [f64; 2],
    sag_b: f64,
    da: usize,
    db: usize,
    h: f64,
    budget: usize,
    xs: &mut Vec<Crossing>,
) -> Result<()> {
    let tiny = 1e-9 * cx.scale;
    let la = dist2(pa0, pa1);
    let lb = dist2(pb0, pb1);
    let d = seg_seg_dist(pa0, pa1, pb0, pb1);
    let margin = sag_a + sag_b + 1e-11 * cx.scale;
    if d > margin {
        return Ok(());
    }
    let mut record = |sa: f64, sb: f64, p: [f64; 2]| -> Result<bool> {
        // two arcs ending at one point of an edge both solids have meet there
        if at_arc_end(ga, sa) && at_arc_end(gb, sb) {
            return Ok(true);
        }
        if xs.iter().any(|x| {
            let d = dist2(x.p, p);
            if d <= tiny {
                return true;
            }
            if x.ga == Some(i) && x.gb == Some(j) && d <= 1e-6 * cx.scale {
                if let (Ok((ma, _)), Ok((mb, _))) = (
                    cx.graph_xy(ga, 0.5 * (x.sa + sa), h),
                    cx.graph_xy(gb, 0.5 * (x.sb + sb), h),
                ) {
                    return dist2(ma, mb) <= 1e-10 * cx.scale;
                }
            }
            false
        }) {
            return Ok(false);
        }
        xs.push(Crossing {
            ga: Some(i),
            sa,
            gb: Some(j),
            sb,
            p,
        });
        Ok(false)
    };
    let in_seg = |s: f64, s0: f64, s1: f64| {
        let (lo, hi) = (s0.min(s1), s0.max(s1));
        let m = 1e-6 * (hi - lo);
        s >= lo - m && s <= hi + m
    };
    if let Some((ta, tb)) = seg_x(pa0, pa1, pb0, pb1) {
        let sa_est = sa0 + (sa1 - sa0) * ta;
        let sb_est = sb0 + (sb1 - sb0) * tb;
        if let Some((sa, sb, p)) = solve_crossing(cx, ga, gb, sa_est, sb_est, h)? {
            let shared_end = record(sa, sb, p)?;
            if in_seg(sa, sa0, sa1) && in_seg(sb, sb0, sb1) {
                let (_, ta_v) = cx.graph_xy(ga, sa, h)?;
                let (_, tb_v) = cx.graph_xy(gb, sb, h)?;
                let na = norm2(ta_v);
                let nb = norm2(tb_v);
                if na > 0.0 && nb > 0.0 {
                    let sin_ang = (cross2(ta_v, tb_v) / (na * nb)).abs();
                    let turn_a = 0.08 / (1u64 << da.min(20)) as f64;
                    let turn_b = 0.08 / (1u64 << db.min(20)) as f64;
                    if sin_ang > 2.5 * (turn_a + turn_b) {
                        return Ok(());
                    }
                }
                if shared_end && la.max(lb) <= 1e-4 * cx.scale {
                    return Ok(());
                }
            }
        }
    }
    if budget == 0 || da + db >= 14 || la.max(lb) <= 1e-10 * cx.scale {
        if d <= 1e-8 * cx.scale {
            let sa_est = 0.5 * (sa0 + sa1);
            let sb_est = 0.5 * (sb0 + sb1);
            if let Some((sa, sb, p)) = solve_crossing(cx, ga, gb, sa_est, sb_est, h)? {
                let _ = record(sa, sb, p)?;
            }
        }
        return Ok(());
    }
    let b1 = (budget - 1) / 2;
    let b2 = (budget - 1) - b1;
    if la >= lb {
        let sm = 0.5 * (sa0 + sa1);
        let (pm, _) = cx.graph_xy(ga, sm, h)?;
        let dev = dist2(pm, lerp2(pa0, pa1, 0.5));
        let csag = (0.75 * dev).min(0.5 * sag_a).max(1e-13 * cx.scale);
        search_pair(
            cx, ga, gb, i, j, sa0, pa0, sm, pm, csag, sb0, pb0, sb1, pb1, sag_b, da + 1, db, h,
            b1, xs,
        )?;
        search_pair(
            cx, ga, gb, i, j, sm, pm, sa1, pa1, csag, sb0, pb0, sb1, pb1, sag_b, da + 1, db, h,
            b2, xs,
        )?;
    } else {
        let sm = 0.5 * (sb0 + sb1);
        let (pm, _) = cx.graph_xy(gb, sm, h)?;
        let dev = dist2(pm, lerp2(pb0, pb1, 0.5));
        let csag = (0.75 * dev).min(0.5 * sag_b).max(1e-13 * cx.scale);
        search_pair(
            cx, ga, gb, i, j, sa0, pa0, sa1, pa1, sag_a, sb0, pb0, sm, pm, csag, da, db + 1, h,
            b1, xs,
        )?;
        search_pair(
            cx, ga, gb, i, j, sa0, pa0, sa1, pa1, sag_a, sm, pm, sb1, pb1, csag, da, db + 1, h,
            b2, xs,
        )?;
    }
    Ok(())
}

/// Intersects a graph piece `g` with a tiny straight sewn-edge bridge `q0..q1` of the other body.
/// Returns `(s, p)` when `g` genuinely crosses `q0..q1` away from `g`'s own arc ends.
fn solve_bridge_crossing(
    cx: &Ctx,
    g: &Graph,
    pl: &Poly,
    q0: [f64; 2],
    q1: [f64; 2],
    h: f64,
) -> Result<Option<(f64, [f64; 2])>> {
    let qb = [
        q0[0].min(q1[0]),
        q0[1].min(q1[1]),
        q0[0].max(q1[0]),
        q0[1].max(q1[1]),
    ];
    let qlen = dist2(q0, q1);
    let end_tol = 1e-8 * cx.scale;
    if (g.end0 && seg_dist2(pl.pts[0].1, q0, q1) <= end_tol)
        || (g.end1 && seg_dist2(pl.pts[pl.pts.len() - 1].1, q0, q1) <= end_tol)
    {
        return Ok(None);
    }
    let pad = 0.25 * pl.max_len + qlen + 1e-9 * cx.scale;
    if !bbox_meet(pl.bbox, qb, pad) {
        return Ok(None);
    }
    let dir = sub2(q1, q0);
    let d2 = dot2(dir, dir);
    if d2 <= 0.0 || !d2.is_finite() {
        return Ok(None);
    }
    for w in pl.pts.windows(2) {
        let (s0, p0) = w[0];
        let (s1, p1) = w[1];
        let seg_len = dist2(p0, p1);
        if seg_seg_dist(p0, p1, q0, q1) > 0.25 * seg_len + qlen + 1e-9 * cx.scale {
            continue;
        }
        // signed distance of p(s) to line q0..q1: cross2(p(s) - q0, dir)
        let f = |s: f64| -> Option<(f64, f64, [f64; 2])> {
            let (p, dp) = cx.graph_xy(g, s, h).ok()?;
            Some((cross2(sub2(p, q0), dir), cross2(dp, dir), p))
        };
        let mut s = if let Some((ta, _)) = seg_x(p0, p1, q0, q1) {
            s0 + (s1 - s0) * ta
        } else {
            // project q0 onto p0..p1 for a starting guess
            let ab = sub2(p1, p0);
            let l2 = dot2(ab, ab);
            let t = if l2 > 0.0 {
                (dot2(sub2(q0, p0), ab) / l2).clamp(0.0, 1.0)
            } else {
                0.5
            };
            s0 + (s1 - s0) * t
        };
        let (lo, hi) = (s0.min(s1), s0.max(s1));
        for _ in 0..25 {
            let Some((val, dval, p)) = f(s) else {
                break;
            };
            if val.abs() <= 1e-13 * cx.scale * qlen.max(1e-15) {
                let u = dot2(sub2(p, q0), dir) / d2;
                if u > 0.0 && u < 1.0 && !at_arc_end(g, s) {
                    return Ok(Some((s, p)));
                }
                break;
            }
            if dval == 0.0 || !dval.is_finite() {
                break;
            }
            let step = -val / dval;
            s = (s + step).clamp(lo, hi);
            if step.abs() <= 1e-14 * (1.0 + s.abs()) {
                let Some((v2, _, p2)) = f(s) else {
                    break;
                };
                let u = dot2(sub2(p2, q0), dir) / d2;
                if v2.abs() <= 1e-11 * cx.scale * qlen.max(1e-15)
                    && u > 0.0
                    && u < 1.0
                    && !at_arc_end(g, s)
                {
                    return Ok(Some((s, p2)));
                }
                break;
            }
        }
    }
    Ok(None)
}

/// The union's section area at `h`, each solid's own, the integrals' stated error, and the
/// number of crossings.
fn section_areas(cx: &Ctx, h: f64, target: f64) -> Result<([f64; 3], f64, usize)> {
    if std::env::var_os("OCCT_SLICE_TIME").is_some() {
        eprintln!("section_areas h={h:.6} start");
    }
    let t0 = std::time::Instant::now();
    let (ga, bra) = body_section(cx, 0, h)?;
    let (gb, brb) = body_section(cx, 1, h)?;
    let pa: Vec<Poly> = ga.iter().map(|g| poly_of(cx, g)).collect();
    let pb: Vec<Poly> = gb.iter().map(|g| poly_of(cx, g)).collect();
    let t1 = t0.elapsed();
    let tiny = 1e-9 * cx.scale;
    // crossings between non-shared faces
    let mut xs: Vec<Crossing> = Vec::new();
    for (i, ppa) in pa.iter().enumerate() {
        for (j, ppb) in pb.iter().enumerate() {
            // a face both solids have meets the other's faces only on its edges
            if cx.bodies[0].shared[ga[i].face] != Shared::No
                || cx.bodies[1].shared[gb[j].face] != Shared::No
            {
                continue;
            }
            let pad = 0.25 * (ppa.max_len + ppb.max_len) + tiny;
            if !bbox_meet(ppa.bbox, ppb.bbox, pad) {
                continue;
            }
            for &(sa0, sa1, ba, la) in &ppa.chunks {
                for &(sb0, sb1, bb, lb) in &ppb.chunks {
                    let cpad = 0.25 * (la + lb) + tiny;
                    if !bbox_meet(ba, bb, cpad) {
                        continue;
                    }
                    for ka in sa0..sa1 {
                        let (ua0, pa0) = ppa.pts[ka];
                        let (ua1, pa1) = ppa.pts[ka + 1];
                        for kb in sb0..sb1 {
                            let (ub0, pb0) = ppb.pts[kb];
                            let (ub1, pb1) = ppb.pts[kb + 1];
                            let sa_init = 0.04 * dist2(pa0, pa1);
                            let sb_init = 0.04 * dist2(pb0, pb1);
                            search_pair(
                                cx, &ga[i], &gb[j], i, j, ua0, pa0, ua1, pa1, sa_init, ub0, pb0,
                                ub1, pb1, sb_init, 0, 0, h, 32, &mut xs,
                            )?;
                        }
                    }
                }
            }
        }
    }
    // crossings through tiny sewn-edge gaps (bridges) of the other body
    for (i, ppa) in pa.iter().enumerate() {
        if cx.bodies[0].shared[ga[i].face] != Shared::No {
            continue;
        }
        for br in &brb {
            if br.any_shared {
                continue;
            }
            if let Some((sa, p)) = solve_bridge_crossing(cx, &ga[i], ppa, br.p0, br.p1, h)? {
                let dup = 2.0 * dist2(br.p0, br.p1) + tiny;
                if !xs.iter().any(|x| dist2(x.p, p) <= dup) {
                    xs.push(Crossing {
                        ga: Some(i),
                        sa,
                        gb: None,
                        sb: 0.0,
                        p,
                    });
                }
            }
        }
    }
    for (j, ppb) in pb.iter().enumerate() {
        if cx.bodies[1].shared[gb[j].face] != Shared::No {
            continue;
        }
        for br in &bra {
            if br.any_shared {
                continue;
            }
            if let Some((sb, p)) = solve_bridge_crossing(cx, &gb[j], ppb, br.p0, br.p1, h)? {
                let dup = 2.0 * dist2(br.p0, br.p1) + tiny;
                if !xs.iter().any(|x| dist2(x.p, p) <= dup) {
                    xs.push(Crossing {
                        ga: None,
                        sa: 0.0,
                        gb: Some(j),
                        sb,
                        p,
                    });
                }
            }
        }
    }
    if xs.len() % 2 == 1 && std::env::var_os("OCCT_SLICE_DEBUG2").is_some() {
        for x in &xs {
            eprintln!("odd x: A {:?} {} B {:?} {} at {:?}", x.ga, x.sa, x.gb, x.sb, x.p);
        }
    }
    let t2 = t0.elapsed();
    let clear_ext = 1e-13 * cx.scale;
    let clear_shr = 2e-8 * cx.scale;
    let mut areas = [0.0; 3];
    let mut err = 0.0;
    let mut flips = 0usize;
    // Endpoints `(p_start, p_end)` of every kept piece of the union boundary, to verify that the
    // union boundary closes topologically (every end meets a start 1-to-1).
    let mut kept_ends: Vec<([f64; 2], [f64; 2])> = Vec::new();
    let n_graphs = (ga.len() + gb.len()).max(1) as f64;
    for (body, (gs, my_br, other_gs, others, other_br)) in [
        (&ga, &bra, &gb, &pb, &brb),
        (&gb, &brb, &ga, &pa, &bra),
    ]
    .into_iter()
    .enumerate()
    {
        let other_body = 1 - body;
        for g in gs.iter() {
            let (v, e) = cx.graph_integral(g, g.s0, g.s1, h, target / n_graphs)?;
            areas[1 + body] += v;
            err += e;
        }
        for br in my_br {
            areas[1 + body] += 0.5 * cross2(br.p0, br.p1);
        }
        // each walked arc cut ONLY at its crossings into spans (internal graph-axis switches do
        // not split a span); each span is classified by its winding probes, preferring probes
        // clear of shared faces.
        let mut k = 0;
        while k < gs.len() {
            let arc = gs[k].arc;
            let mut spans: Vec<Vec<(usize, f64, f64)>> = vec![Vec::new()];
            while k < gs.len() && gs[k].arc == arc {
                let g = &gs[k];
                let mut cuts: Vec<f64> = xs
                    .iter()
                    .filter(|x| if body == 0 { x.ga == Some(k) } else { x.gb == Some(k) })
                    .map(|x| if body == 0 { x.sa } else { x.sb })
                    .collect();
                cuts.push(g.s0);
                cuts.push(g.s1);
                cuts.sort_by(|a, b| a.total_cmp(b));
                if g.s1 < g.s0 {
                    cuts.reverse();
                }
                for (i, w) in cuts.windows(2).enumerate() {
                    if i > 0 && !spans.last().unwrap().is_empty() {
                        spans.push(Vec::new());
                    }
                    if w[0] != w[1] {
                        spans.last_mut().unwrap().push((k, w[0], w[1]));
                    }
                }
                k += 1;
            }
            spans.retain(|sp| !sp.is_empty());
            if spans.is_empty() {
                continue;
            }
            let face_id = gs[spans[0][0].0].face;
            match cx.bodies[body].shared[face_id] {
                Shared::Opposite => continue,
                Shared::Same => {
                    if body == 1 {
                        continue;
                    }
                    for sp in &spans {
                        let (p0, _) = cx.graph_xy(&gs[sp[0].0], sp[0].1, h)?;
                        let last = sp.last().unwrap();
                        let (p1, _) = cx.graph_xy(&gs[last.0], last.2, h)?;
                        for &(gi, a, b) in sp {
                            let (v, e) = cx.graph_integral(&gs[gi], a, b, h, target / n_graphs)?;
                            areas[0] += v;
                            err += e;
                        }
                        kept_ends.push((p0, p1));
                    }
                    continue;
                }
                Shared::No => {}
            }
            // classify each span; if clear probes inside a single graph piece disagree, bisect
            // the winding flip there and re-classify
            type Span = Vec<(usize, f64, f64)>;
            let mut work: Vec<(Span, usize)> =
                spans.into_iter().rev().map(|sp| (sp, 0)).collect();
            let mut classified: Vec<(Span, Option<bool>)> = Vec::new();
            while let Some((sp, depth)) = work.pop() {
                // (piece_idx_in_sp, s, inside)
                let mut strict: Vec<(usize, f64, bool)> = Vec::new();
                let mut all: Vec<(usize, f64, bool)> = Vec::new();
                let mut all_on_shared = true;
                for (pi, &(gi, a, b)) in sp.iter().enumerate() {
                    for f in [0.15, 0.35, 0.65, 0.85] {
                        let s = a + (b - a) * f;
                        let (p, _) = cx.graph_xy(&gs[gi], s, h)?;
                        let (wn, d_ext, d_shr) =
                            winding_exact(cx, other_body, other_gs, others, other_br, p, h)?;
                        if d_shr >= clear_shr {
                            all_on_shared = false;
                        }
                        if d_ext < clear_ext || d_shr < clear_ext {
                            continue;
                        }
                        if (wn - wn.round()).abs() > 1e-4 {
                            return Err(refuse("a winding number is not whole"));
                        }
                        let inside = wn.round() != 0.0;
                        if d_shr >= clear_shr {
                            strict.push((pi, s, inside));
                        }
                        all.push((pi, s, inside));
                    }
                }
                if all_on_shared && strict.is_empty() {
                    // The entire span lies within fit tolerance of a shared face already handled
                    // by Shared::Same / Shared::Opposite (e.g. a sheet meeting a shared cut sheet
                    // tangentially); drop it so the boundary is not double-counted (verified by
                    // the topological loop-closure check).
                    classified.push((sp, Some(true)));
                    continue;
                }
                let chosen = if !strict.is_empty() { &strict } else { &all };
                if chosen.is_empty() {
                    let (pa0, _) = cx.graph_xy(&gs[sp[0].0], sp[0].1, h)?;
                    let last = sp.last().unwrap();
                    let (pa1, _) = cx.graph_xy(&gs[last.0], last.2, h)?;
                    if dist2(pa0, pa1) <= 1e-6 * cx.scale {
                        classified.push((sp, None));
                    } else {
                        classified.push((sp, Some(body == 1)));
                    }
                    continue;
                }
                let first = chosen[0].2;
                if let Some(pair) = chosen.windows(2).find(|w| w[0].2 != w[1].2) {
                    if depth >= 6 {
                        return Err(refuse("two probes of one section arc disagree"));
                    }
                    // split `sp` where the winding number flips between pair[0] and pair[1]
                    let (pi0, s0, in0) = pair[0];
                    let (pi1, s1, _) = pair[1];
                    let (split_pi, lo_init, hi_init) = if pi0 == pi1 {
                        (pi0, s0, s1)
                    } else {
                        // check the switch vertex between pi0 and pi1 to pick the piece holding the flip
                        let mut found = (pi0, s0, sp[pi0].2);
                        for pm in pi0..pi1 {
                            let (gi, _, b) = sp[pm];
                            let (p, _) = cx.graph_xy(&gs[gi], b, h)?;
                            let (wn, _, _) =
                                winding_exact(cx, other_body, other_gs, others, other_br, p, h)?;
                            if (wn.round() != 0.0) != in0 {
                                found = (pm, if pm == pi0 { s0 } else { sp[pm].1 }, b);
                                break;
                            }
                            if pm + 1 == pi1 {
                                found = (pi1, sp[pi1].1, s1);
                            }
                        }
                        found
                    };
                    let gi = sp[split_pi].0;
                    let (mut lo, mut hi) = (lo_init, hi_init);
                    for _ in 0..50 {
                        let m = 0.5 * (lo + hi);
                        let (p, _) = cx.graph_xy(&gs[gi], m, h)?;
                        let (wn, _, _) =
                            winding_exact(cx, other_body, other_gs, others, other_br, p, h)?;
                        if (wn.round() != 0.0) == in0 {
                            lo = m;
                        } else {
                            hi = m;
                        }
                    }
                    let sm = 0.5 * (lo + hi);
                    let mut left = sp[..split_pi].to_vec();
                    if sp[split_pi].1 != sm {
                        left.push((gi, sp[split_pi].1, sm));
                    }
                    let mut right = Vec::new();
                    if sm != sp[split_pi].2 {
                        right.push((gi, sm, sp[split_pi].2));
                    }
                    right.extend_from_slice(&sp[split_pi + 1..]);
                    if !right.is_empty() {
                        work.push((right, depth + 1));
                    }
                    if !left.is_empty() {
                        work.push((left, depth + 1));
                    }
                    continue;
                }
                classified.push((sp, Some(first)));
            }
            let fallback_in = classified.iter().find_map(|c| c.1);
            let mut prev_in: Option<bool> = None;
            for (sp, verdict) in classified {
                let Some(inside) = verdict.or(prev_in).or(fallback_in) else {
                    return Err(refuse(
                        "a section arc stands too close to the other section to classify",
                    ));
                };
                if let Some(p_in) = prev_in {
                    if p_in != inside {
                        flips += 1;
                    }
                }
                prev_in = Some(inside);
                if !inside {
                    let (p0, _) = cx.graph_xy(&gs[sp[0].0], sp[0].1, h)?;
                    let last = sp.last().unwrap();
                    let (p1, _) = cx.graph_xy(&gs[last.0], last.2, h)?;
                    for &(gi, a, b) in &sp {
                        let (v, e) = cx.graph_integral(&gs[gi], a, b, h, target / n_graphs)?;
                        areas[0] += v;
                        err += e;
                    }
                    kept_ends.push((p0, p1));
                }
            }
        }
    }
    // Topological loop closure check: every kept span's end must match a unique kept span's start.
    let mut used_start = vec![false; kept_ends.len()];
    let mut max_gap = 0.0f64;
    for &(_, p1) in &kept_ends {
        let mut best: Option<(f64, usize)> = None;
        for (j, &(p0, _)) in kept_ends.iter().enumerate() {
            if used_start[j] {
                continue;
            }
            let d = dist2(p1, p0);
            if best.is_none_or(|b| d < b.0) {
                best = Some((d, j));
            }
        }
        if let Some((d, j)) = best {
            used_start[j] = true;
            max_gap = max_gap.max(d);
        }
    }
    if max_gap > 1e-4 * cx.scale {
        if std::env::var_os("OCCT_SLICE_DEBUG").is_some() {
            eprintln!("slice: open union loop at h {h}: max_gap {max_gap:.2e} ({} spans)", kept_ends.len());
            for (i, &(p0, p1)) in kept_ends.iter().enumerate() {
                eprintln!("  span {i}: {p0:?} -> {p1:?} (len {:.2e})", dist2(p0, p1));
            }
        }
        return Err(refuse(format!(
            "the union's section boundary at height {h} does not close (gap {max_gap:.2e})"
        )));
    }
    if std::env::var_os("OCCT_SLICE_TIME").is_some() {
        eprintln!(
            "section_areas h={h:.6}: body={:.1}ms x={:.1}ms ({} xs) cls+int={:.1}ms flips={flips} max_gap={max_gap:.1e}",
            t1.as_secs_f64() * 1e3,
            (t2 - t1).as_secs_f64() * 1e3,
            xs.len(),
            (t0.elapsed() - t2).as_secs_f64() * 1e3,
        );
    }
    Ok((areas, err, flips))
}

/// Damped Newton on the two graph parameters from a polyline crossing; None when it leaves either
/// piece's range or does not converge.
fn solve_crossing(
    cx: &Ctx,
    ga: &Graph,
    gb: &Graph,
    mut sa: f64,
    mut sb: f64,
    h: f64,
) -> Result<Option<(f64, f64, [f64; 2])>> {
    let within = |g: &Graph, s: f64, m: f64| {
        let (lo, hi) = (g.s0.min(g.s1), g.s0.max(g.s1));
        let m = m * (hi - lo);
        s >= lo - m && s <= hi + m
    };
    let clamp = |g: &Graph, s: f64| s.clamp(g.s0.min(g.s1), g.s0.max(g.s1));
    sa = clamp(ga, sa);
    sb = clamp(gb, sb);
    let Ok((mut pa, mut da)) = cx.graph_xy(ga, sa, h) else {
        return Ok(None);
    };
    let Ok((mut pb, mut db)) = cx.graph_xy(gb, sb, h) else {
        return Ok(None);
    };
    for _ in 0..25 {
        let r = sub2(pa, pb);
        let nr = norm2(r);
        // da·δa − db·δb = −r
        let det = -da[0] * db[1] + db[0] * da[1];
        if det == 0.0 || !det.is_finite() {
            return Ok(None);
        }
        let x = (-r[0] * -db[1] - -db[0] * -r[1]) / det;
        let y = (da[0] * -r[1] - -r[0] * da[1]) / det;
        let small = |d: f64, g: &Graph| d.abs() <= 1e-13 * (1.0 + g.s0.abs().max(g.s1.abs()));
        if nr <= 1e-14 * cx.scale && small(x, ga) && small(y, gb) {
            if !within(ga, sa, 1e-11) || !within(gb, sb, 1e-11) {
                return Ok(None);
            }
            let (ca, cb) = (clamp(ga, sa), clamp(gb, sb));
            let Ok((pa, _)) = cx.graph_xy(ga, ca, h) else {
                return Ok(None);
            };
            let Ok((pb, _)) = cx.graph_xy(gb, cb, h) else {
                return Ok(None);
            };
            if dist2(pa, pb) > 1e-10 * cx.scale {
                return Ok(None);
            }
            return Ok(Some((ca, cb, pa)));
        }
        // damped step: halve if the step leaves the surface domain or increases |r|
        let mut alpha = 1.0;
        let mut moved = false;
        for _ in 0..8 {
            let nsa = sa + alpha * x;
            let nsb = sb + alpha * y;
            if within(ga, nsa, 0.5) && within(gb, nsb, 0.5) {
                if let (Ok((npa, nda)), Ok((npb, ndb))) =
                    (cx.graph_xy(ga, nsa, h), cx.graph_xy(gb, nsb, h))
                {
                    let nnr = norm2(sub2(npa, npb));
                    if nnr < nr || (alpha == 1.0 && nnr <= 1e-12 * cx.scale) {
                        sa = nsa;
                        sb = nsb;
                        pa = npa;
                        da = nda;
                        pb = npb;
                        db = ndb;
                        moved = true;
                        break;
                    }
                }
            }
            alpha *= 0.5;
        }
        if !moved {
            break;
        }
    }
    let nr = norm2(sub2(pa, pb));
    if nr <= 1e-11 * cx.scale && within(ga, sa, 1e-10) && within(gb, sb, 1e-10) {
        let (ca, cb) = (clamp(ga, sa), clamp(gb, sb));
        let Ok((pa, _)) = cx.graph_xy(ga, ca, h) else {
            return Ok(None);
        };
        let Ok((pb, _)) = cx.graph_xy(gb, cb, h) else {
            return Ok(None);
        };
        if dist2(pa, pb) <= 1e-10 * cx.scale {
            return Ok(Some((ca, cb, pa)));
        }
    }
    Ok(None)
}

/// The volume of the union of the solids `a` and `b` (faces both have bound neither's part of
/// it) by slices across `dir`, each solid's own volume from the same sections, and the stated
/// error, aiming at `target` overall.
pub(crate) fn union_by_slices(
    a: &occt_topo::Shape,
    b: &occt_topo::Shape,
    dir: V3,
    target: f64,
) -> Result<SliceVolume> {
    let dir = unit(dir);
    let ba = Body::new(a, b, dir)?;
    let bb = Body::new(b, a, dir)?;
    let scale = ba.tl.scale.max(bb.tl.scale);
    let e1 = unit(perpendicular(dir));
    let e2 = cross(dir, e1);
    let (lo_a, hi_a) = ba.tl.extent_along(dir);
    let (lo_b, hi_b) = bb.tl.extent_along(dir);
    // an origin in the middle of the solids, for small products in the boundary integral
    let mut o = [0.0; 3];
    let pts = ba.tl.samples(4);
    for p in &pts {
        o = add(o, *p);
    }
    o = mul(o, 1.0 / pts.len() as f64);
    let cx = Ctx {
        bodies: [&ba, &bb],
        fr: Frame { dir, e1, e2, o },
        scale,
    };
    let (lo, hi) = (lo_a.min(lo_b), hi_a.max(hi_b));
    let mut hs = critical_heights(&ba, dir);
    hs.extend(critical_heights(&bb, dir));
    hs.push(lo);
    hs.push(hi);
    hs.sort_by(|x, y| x.total_cmp(y));
    let merge = 1e-9 * scale;
    let mut breaks: Vec<f64> = Vec::new();
    for h in hs {
        if h < lo - merge || h > hi + merge {
            continue;
        }
        if breaks.last().is_none_or(|l| h - l > merge) {
            breaks.push(h);
        }
    }
    if std::env::var_os("OCCT_SLICE_DEBUG").is_some() {
        eprintln!(
            "slice: prep done, lo {lo} hi {hi}, {} breaks: {:?}",
            breaks.len(),
            breaks
        );
    }
    let total = hi - lo;
    let mut stack: Vec<(f64, f64, usize)> = breaks.windows(2).map(|w| (w[0], w[1], 0)).collect();
    stack.reverse();
    let mut out = SliceVolume {
        union: 0.0,
        own: [0.0; 2],
        error: 0.0,
        sections: 0,
        intervals: 0,
    };
    // the share of the target for the sections' own integrals (per unit height)
    let inner_target = 0.1 * target / total.max(1e-300);
    while let Some((x0, x1, depth)) = stack.pop() {
        // the cubic substitution h = x0 + (x1 − x0)(3s² − 2s³) over s in [0, 1]
        let mut vals: Vec<(f64, [f64; 3], f64, usize)> = Vec::new();
        let mut failed_h: Option<f64> = None;
        let mut f = |s: f64| -> Result<f64> {
            let h = x0 + (x1 - x0) * s * s * (3.0 - 2.0 * s);
            let jac = (x1 - x0) * 6.0 * s * (1.0 - s);
            match section_areas(&cx, h, inner_target) {
                Ok((ar, e, nx)) => {
                    vals.push((s, ar, e * jac, nx));
                    Ok(ar[0] * jac)
                }
                Err(err) => {
                    failed_h = Some(h);
                    Err(err)
                }
            }
        };
        let (vu, eu) = match gk15(0.0, 1.0, &mut f) {
            Ok(v) => v,
            Err(err) => {
                out.sections += vals.len() + 1;
                if let Some(hf) = failed_h {
                    if std::env::var_os("OCCT_SLICE_DEBUG").is_some() {
                        eprintln!("slice: split on err [{x0}, {x1}] at {hf} depth {depth}: {err}");
                    }
                    if depth < 40 && hf > x0 + merge && hf < x1 - merge {
                        stack.push((hf, x1, depth + 1));
                        stack.push((x0, hf, depth + 1));
                        continue;
                    }
                }
                return Err(err);
            }
        };
        out.sections += vals.len();
        vals.sort_by(|x, y| x.0.total_cmp(&y.0));
        let share = target * (x1 - x0) / total;
        if eu > 0.5 * share {
            // if the crossing count changes cleanly once inside (a tangency), bisect straight to
            // it; if it fluctuates multiple times (e.g. B-spline fit ripples), halve at the
            // midpoint instead of creeping through each ripple one by one.
            let n_changes = vals.windows(2).filter(|w| w[0].3 != w[1].3).count();
            let changes = (n_changes == 1 && x1 - x0 > 4.0 * merge)
                .then(|| vals.windows(2).find(|w| w[0].3 != w[1].3))
                .flatten();
            if let Some(w) = changes {
                if depth >= 60 {
                    return Err(refuse("the number of crossings changes too often"));
                }
                let (mut s0, mut s1, n0) = (w[0].0, w[1].0, w[0].3);
                let hof = |s: f64| x0 + (x1 - x0) * s * s * (3.0 - 2.0 * s);
                while hof(s1) - hof(s0) > merge {
                    let m = 0.5 * (s0 + s1);
                    out.sections += 1;
                    if let Ok((_, _, nx)) = section_areas(&cx, hof(m), inner_target) {
                        if nx == n0 {
                            s0 = m;
                        } else {
                            s1 = m;
                        }
                        continue;
                    }
                    // `m` landed inside a tangency's narrow failure band: narrow from the quarters
                    let mut narrowed = false;
                    for q in [0.75 * s0 + 0.25 * s1, 0.25 * s0 + 0.75 * s1] {
                        out.sections += 1;
                        if let Ok((_, _, nx)) = section_areas(&cx, hof(q), inner_target) {
                            if nx == n0 {
                                s0 = q;
                            } else {
                                s1 = q;
                            }
                            narrowed = true;
                            break;
                        }
                    }
                    if !narrowed {
                        break;
                    }
                }
                let hm = 0.5 * (hof(s0) + hof(s1));
                stack.push((hm, x1, depth + 1));
                stack.push((x0, hm, depth + 1));
                continue;
            }
            if depth < 40 {
                if std::env::var_os("OCCT_SLICE_DEBUG").is_some() {
                    eprintln!(
                        "slice: halve [{x0}, {x1}] depth {depth} eu {eu:.2e} share {share:.2e}"
                    );
                }
                let m = 0.5 * (x0 + x1);
                stack.push((m, x1, depth + 1));
                stack.push((x0, m, depth + 1));
                continue;
            }
            return Err(refuse("the integral in height does not converge"));
        }
        // the solids' own volumes with the same rule, and the sections' own errors
        let (own, inner) = reweigh(&vals, x0, x1);
        out.union += vu;
        out.own[0] += own[0];
        out.own[1] += own[1];
        out.error += eu + inner;
        out.intervals += 1;
        if std::env::var_os("OCCT_SLICE_PROGRESS").is_some() {
            eprintln!(
                "slice: ok [{x0:.6}, {x1:.6}] depth {depth} nx {} vu {vu:.6} eu {eu:.1e} inner {inner:.1e} secs {}",
                vals[0].3, out.sections
            );
        }
    }
    Ok(out)
}

/// The Kronrod rule over the stored samples (sorted by `s`) for each solid's own area, and the
/// sections' own errors integrated with the same weights.
fn reweigh(vals: &[(f64, [f64; 3], f64, usize)], x0: f64, x1: f64) -> ([f64; 2], f64) {
    // the 15 nodes of gk15 on [0, 1], ascending, with their weights
    let mut nodes: Vec<(f64, f64)> = Vec::with_capacity(15);
    for i in 0..7 {
        nodes.push((0.5 - 0.5 * XGK[i], 0.5 * WGK[i]));
    }
    nodes.push((0.5, 0.5 * WGK[7]));
    for i in (0..7).rev() {
        nodes.push((0.5 + 0.5 * XGK[i], 0.5 * WGK[i]));
    }
    let mut own = [0.0; 2];
    let mut inner = 0.0;
    for (k, (s, w)) in nodes.iter().enumerate() {
        let v = &vals[k];
        debug_assert!((v.0 - s).abs() < 1e-12);
        let jac = (x1 - x0) * 6.0 * s * (1.0 - s);
        own[0] += w * v.1[1] * jac;
        own[1] += w * v.1[2] * jac;
        inner += w * v.2;
    }
    (own, inner)
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_gp::Pnt;

    fn sphere(c: [f64; 3], r: f64) -> occt_topo::Shape {
        occt_prim::api::MakeOneAxis::sphere_center(Pnt::new(c[0], c[1], c[2]), r)
            .solid()
            .unwrap()
            .into_shape()
    }

    /// Two overlapping balls: the union is two balls less the lens they share, in closed form,
    /// sliced across a direction askew to their axes (the sections cross the seams, and the
    /// balls' tops are critical points inside the faces).
    #[test]
    fn two_balls_by_slices() {
        let (r, d) = (1.0, 1.3);
        let a = sphere([0.0, 0.0, 0.0], r);
        let b = sphere([d * 0.8, d * 0.6, 0.0], r);
        let ball = 4.0 / 3.0 * std::f64::consts::PI * r.powi(3);
        let lens = std::f64::consts::PI * (4.0 * r + d) * (2.0 * r - d).powi(2) / 12.0;
        let exact = 2.0 * ball - lens;
        let target = 1e-9;
        let t = std::time::Instant::now();
        let sv = union_by_slices(&a, &b, [0.3, 0.5, 0.8], target).unwrap_or_else(|e| panic!("{e}"));
        eprintln!(
            "union {} exact {exact} ({:.1e}), own {:?} ball {ball}, error {:.1e}, {} sections, {} intervals, {:.2} s",
            sv.union,
            sv.union - exact,
            sv.own,
            sv.error,
            sv.sections,
            sv.intervals,
            t.elapsed().as_secs_f64()
        );
        assert!(sv.error <= target);
        assert!((sv.union - exact).abs() <= sv.error.max(1e-12));
        for o in sv.own {
            assert!((o - ball).abs() <= sv.error.max(1e-12));
        }
    }
}
