//! The swept solid from the trimmed raw boundary: B-spline surfaces and curves fitted to the
//! exact geometry, and the topology built directly from the global trimming curves, so that
//! every piece of a curve is one edge shared by the two faces it bounds (no sewing).
//!
//! Each trimmed face gets its own handle on its patch's fitted surface, so pcurves of different
//! faces never mix; an edge a face uses twice (a seam, or a patch meeting itself along its
//! self-crossing) carries two pcurves on that face, the first for its forward use. Edge
//! tolerances are measured: the largest distance between the edge's 3D curve and its pcurves
//! mapped through the fitted surfaces.

use crate::brep::{bspline_curve, pnt};
use crate::fit::{fit_curve_capped, fit_surface, CurveFit, SurfaceFit};
use crate::motion::{cross, norm, scale, sub, V3};
use crate::patch::RawShell;
use crate::ssi::{trace_all, Traced};
use crate::trim::{trim_all, Ctx, DEdge, LCurve, Trimmed};
use crate::EnvelopeError;
use occt_brepbuilder::{MakeEdge, MakeSolid};
use occt_brepbuilder2::brep_lib::orient_closed_solid;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, HCurve2d};
use occt_geom::{BSplineSurface, HSurface, Surface};
use occt_gp::Pnt2d;
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Edge, Face, Location, Orientation, Shape, Vertex};
use std::collections::HashMap;
use std::sync::Arc;

/// What a 3D envelope construction measured about itself.
#[derive(Clone, Debug, Default)]
pub struct Report {
    /// crossing curves of the raw boundary
    pub crossing_curves: usize,
    /// faces of the solid
    pub faces: usize,
    /// largest deviation of a fitted surface from its exact patch
    pub max_surface_error: f64,
    /// largest deviation of a fitted 3D curve from its exact curve
    pub max_curve_error: f64,
    /// largest edge tolerance (3D curve against pcurves on the fitted surfaces)
    pub max_edge_tolerance: f64,
}

fn approx(e: crate::fit::FitError) -> EnvelopeError {
    EnvelopeError::Approximation(e.0)
}

fn kernel<E: std::fmt::Display>(what: &'static str) -> impl Fn(E) -> EnvelopeError {
    move |e| EnvelopeError::Kernel(format!("{what}: {e}"))
}

fn surface_of(f: &SurfaceFit) -> Result<HSurface, EnvelopeError> {
    let poles: Vec<occt_gp::Pnt> = f.poles.iter().map(|p| pnt(*p)).collect();
    let s = BSplineSurface::new(
        &poles,
        f.nv,
        &f.uknots,
        &f.vknots,
        &f.umults,
        &f.vmults,
        f.degree as i32,
        f.degree as i32,
        false,
        false,
    )
    .map_err(kernel("B-spline surface"))?;
    Ok(Arc::new(Surface::BSpline(s)))
}

fn pcurve_of(f: &CurveFit<2>) -> Result<HCurve2d, EnvelopeError> {
    let poles: Vec<Pnt2d> = f.poles.iter().map(|q| Pnt2d::new(q[0], q[1])).collect();
    let c = BSplineCurve2d::new(poles, f.knots.clone(), f.mults.clone(), f.degree as i32, false).map_err(kernel("pcurve"))?;
    Ok(Arc::new(Curve2d::BSpline(c)))
}

/// A bound on the patch's first derivatives (sampled with a margin): how far in space a step
/// in its parameters can move.
fn patch_speed(p: &dyn crate::patch::Patch) -> f64 {
    let d = p.domain();
    let mut m: f64 = 0.0;
    for i in 0..=16 {
        for j in 0..=16 {
            let u = d[0] + (d[1] - d[0]) * i as f64 / 16.0;
            let v = d[2] + (d[3] - d[2]) * j as f64 / 16.0;
            let (pu, pv) = crate::patch::derivs(p, u, v);
            m = m.max(norm(pu)).max(norm(pv));
        }
    }
    2.0 * m.max(1e-300)
}

/// The parameter lines that split trimmed faces so that no face holds both pre-images of one of
/// its patch's crossings with itself.
///
/// A face whose surface passes twice through a point of its own boundary is a valid B-rep, but
/// whoever finds the face's (u, v) from points in space (a STEP reader, a mass-properties tool
/// that inverts edges onto surfaces) may land on the wrong pre-image, and the integrals over the
/// face then break. Each face's surface is fitted over its own parameter box (`build`), so a
/// line that separates the two pre-images in the parameter plane makes the faces on either side
/// see one each. At a swallowtail's tip the pre-images meet, and the line runs through the tip;
/// else it runs through the middle of the gap between them. A self-crossing no parameter line
/// separates is left whole: its faces are still exact, only harder to read back.
fn split_lines(shell: &RawShell, curves: &[Traced]) -> Vec<(usize, usize, f64)> {
    let mut out: Vec<(usize, usize, f64)> = Vec::new();
    for c in curves {
        if c.pa != c.pb || c.closed {
            continue;
        }
        let d = shell.patches[c.pa].domain();
        let sc = [d[1] - d[0], d[3] - d[2]];
        let nz = |q: &[f64; 4], side: usize| [(q[2 * side] - d[0]) / sc[0], (q[2 * side + 1] - d[2]) / sc[1]];
        let ends = [c.q[0], *c.q.last().unwrap()];
        let tip = ends.iter().find(|q| {
            let (a, b) = (nz(q, 0), nz(q, 1));
            (a[0] - b[0]).hypot(a[1] - b[1]) < 1e-6
        });
        for axis in 0..2 {
            let r = |side: usize| {
                let xs = c.q.iter().map(|q| nz(q, side)[axis]);
                (xs.clone().fold(f64::INFINITY, f64::min), xs.fold(f64::NEG_INFINITY, f64::max))
            };
            let (a, b) = (r(0), r(1));
            let at = match tip {
                Some(q) => {
                    let t = 0.5 * (nz(q, 0)[axis] + nz(q, 1)[axis]);
                    let sep = 1e-9;
                    if (a.1 <= t + sep && b.0 >= t - sep) || (b.1 <= t + sep && a.0 >= t - sep) {
                        Some(t)
                    } else {
                        None
                    }
                }
                None if a.1 < b.0 => Some(0.5 * (a.1 + b.0)),
                None if b.1 < a.0 => Some(0.5 * (b.1 + a.0)),
                None => None,
            };
            if let Some(t) = at {
                // a line on the patch's own side adds nothing
                if t > 1e-6 && t < 1.0 - 1e-6 {
                    let at = d[2 * axis] + t * sc[axis];
                    if !out.iter().any(|&(p, ax, x)| p == c.pa && ax == axis && (x - at).abs() <= 1e-6 * sc[axis]) {
                        out.push((c.pa, axis, at));
                    }
                }
                break;
            }
        }
    }
    out
}

/// Builds the solid bounded by the trimmed raw boundary.
pub fn solid_from_raw(shell: &RawShell, grids: &[(usize, usize)]) -> Result<(Shape, Report), EnvelopeError> {
    let t0 = std::time::Instant::now();
    let timing = std::env::var("ENVELOPE_DEBUG").is_ok();
    let mesh = crate::patch::mesh(shell, grids).map_err(EnvelopeError::Topology)?;
    if timing {
        eprintln!("time: mesh {:.2?}", t0.elapsed());
    }
    let curves: Vec<Traced> = trace_all(shell, &mesh).map_err(EnvelopeError::Topology)?;
    if timing {
        eprintln!("time: traced {:.2?}", t0.elapsed());
    }
    let mut ctx = Ctx::new(shell, &curves);
    for (patch, axis, at) in split_lines(shell, &curves) {
        if timing {
            eprintln!("split line: patch {patch} axis {axis} at {at}");
        }
        ctx.add_iso(patch, axis, at);
    }
    let mut report = Report { crossing_curves: curves.len(), ..Default::default() };
    if std::env::var("ENVELOPE_DEBUG").is_ok() {
        for (i, c) in curves.iter().enumerate() {
            eprintln!(
                "curve {i}: patches {}-{} closed {} points {} length {:.3e} from {:?} to {:?}",
                c.pa,
                c.pb,
                c.closed,
                c.q.len(),
                c.length(),
                c.q[0],
                c.q.last().unwrap()
            );
        }
    }
    if std::env::var("ENVELOPE_DEBUG").is_ok() {
        for (i, c) in curves.iter().enumerate() {
            let mut worst: (f64, f64) = (0.0, 0.0);
            for j in 0..=4000 {
                let sp = c.length() * j as f64 / 4000.0;
                let q = c.eval(shell, sp);
                let r = norm(sub(shell.patches[c.pa].eval(q[0], q[1]), shell.patches[c.pb].eval(q[2], q[3])));
                if r > worst.0 {
                    worst = (r, sp);
                }
            }
            let nsoft = c.soft.iter().filter(|x| **x).count();
            if worst.0 > 1e-6 {
                for (j, q) in c.q.iter().enumerate() {
                    let r = norm(sub(shell.patches[c.pa].eval(q[0], q[1]), shell.patches[c.pb].eval(q[2], q[3])));
                    eprintln!("   pt {j} s {:.6e} soft {} res {r:.2e} q {q:?}", c.arc[j], c.soft[j]);
                }
            }
            eprintln!("curve {i}: worst residual {:.2e} at s {:.4e} of {:.4e}; {nsoft} soft points", worst.0, worst.1, c.length());
        }
    }
    if let Ok(dir) = std::env::var("ENVELOPE_DUMP") {
        for k in 0..shell.patches.len() {
            let _ = std::fs::write(format!("{dir}/patch{k}.svg"), crate::trim::debug_svg(&ctx, k, 60, false));
            let _ = std::fs::write(format!("{dir}/zoom{k}.svg"), crate::trim::debug_svg(&ctx, k, 60, true));
        }
    }
    let tr = trim_all(&ctx).map_err(EnvelopeError::Topology)?;
    if let Ok(n) = std::env::var("ENVELOPE_CHECK") {
        crate::trim::debug_check_faces(&ctx, &tr, n.parse().unwrap_or(200));
    }
    if timing {
        eprintln!("time: trimmed {:.2?}", t0.elapsed());
    }
    if tr.faces.is_empty() {
        return Err(EnvelopeError::Topology("nothing of the raw boundary bounds the swept solid".into()));
    }
    let solid = build(&ctx, &tr, &mut report)?;
    if timing {
        eprintln!("time: built {:.2?}", t0.elapsed());
    }
    Ok((solid, report))
}

struct EdgeRec {
    edge: Edge,
    c3: CurveFit<3>,
    /// the pcurves of the curve's two views
    pcs: [CurveFit<2>; 2],
    /// (face, forward use, pcurve fit)
    uses: Vec<(usize, bool, CurveFit<2>)>,
}

/// Vertices shared by position.
struct VertexPool {
    pts: Vec<(V3, Vertex, f64)>,
    tol: f64,
}

impl VertexPool {
    fn get(&mut self, x: V3) -> Vertex {
        for (p, v, spread) in &mut self.pts {
            let d = norm(sub(*p, x));
            if d <= self.tol {
                *spread = spread.max(d);
                return v.clone();
            }
        }
        let v = Builder.make_vertex(&pnt(x), 1e-7);
        self.pts.push((x, v.clone(), 0.0));
        v
    }
}

/// Fits a trimming curve to `tol`; where the curve is only known less well (next to a
/// degenerate end, where the crossing is ill-conditioned and its samples carry noise of order
/// the evaluation precision over the conditioning) the tolerance is relaxed step by step, at
/// most 64-fold. The error reached is measured and becomes the edge's tolerance.
fn fit_escalating<const D: usize>(f: &dyn Fn(f64) -> [f64; D], tol: f64) -> Result<CurveFit<D>, crate::fit::FitError> {
    let mut last = None;
    for (mult, spans) in [(1.0, 512), (4.0, 512), (16.0, 1024), (64.0, 4096)] {
        match fit_curve_capped::<D>(f, 0.0, 1.0, tol * mult, 4, spans) {
            Ok(c) => return Ok(c),
            Err(e) => last = Some(e),
        }
    }
    Err(last.unwrap())
}

fn dump(f: &dyn Fn(f64) -> V3) {
    let mut out = String::new();
    for i in 0..=4000 {
        let w = i as f64 / 4000.0;
        let p = f(w);
        out += &format!("{w} {} {} {}\n", p[0], p[1], p[2]);
    }
    let _ = std::fs::write("/data/occt-bench/a5-scratch/fitfail.txt", out);
}

fn build(ctx: &Ctx, tr: &Trimmed, report: &mut Report) -> Result<Shape, EnvelopeError> {
    let shell = ctx.shell;
    let size = shell.size;
    let tol = crate::FIT_TOLERANCE * size;
    // trimming curves are placed to EDGE_TOLERANCE: where two sheets cross at a small angle
    // their crossing is only defined that well, and a trim displaced by δ along nearly
    // coincident sheets changes the solid by O(δ²)
    let etol = crate::EDGE_TOLERANCE * size;
    let np = shell.patches.len();
    let _ = np;
    let mut fits: Vec<Option<SurfaceFit>> = vec![None; tr.faces.len()];
    let speeds: Vec<f64> = shell.patches.iter().map(|p| patch_speed(&**p)).collect();
    for (fi, f) in tr.faces.iter().enumerate() {
        let k = f.patch;
        {
            let p = &*shell.patches[k];
            // the face's own box in the parameter plane, a little wider where the patch goes on
            // (the edges' pcurves stand their tolerance off the exact pre-images)
            let pd = p.domain();
            let mut d = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
            for lp in std::iter::once(&f.outer).chain(f.holes.iter()) {
                for e in lp {
                    for j in 0..=32 {
                        let uv = ctx.edge_uv(e, j as f64 / 32.0);
                        d = [d[0].min(uv[0]), d[1].max(uv[0]), d[2].min(uv[1]), d[3].max(uv[1])];
                    }
                }
            }
            let (mu, mv) = (1e-3 * (pd[1] - pd[0]), 1e-3 * (pd[3] - pd[2]));
            let d = [(d[0] - mu).max(pd[0]), (d[1] + mu).min(pd[1]), (d[2] - mv).max(pd[2]), (d[3] + mv).min(pd[3])];
            let ev = |u: f64, v: f64| p.eval(u, v);
            let fit = fit_surface(&ev, (d[0], d[1]), (d[2], d[3]), tol, (8, 8)).map_err(approx)?;
            report.max_surface_error = report.max_surface_error.max(fit.error);
            if std::env::var("ENVELOPE_CHECK").is_ok() {
                // the whole patch's area, exact and fitted, and the worst distance on a dense grid
                let n = 600;
                let (du, dv) = ((d[1] - d[0]) / n as f64, (d[3] - d[2]) / n as f64);
                let (mut ae, mut af, mut worst) = (0.0, 0.0, 0.0f64);
                for i in 0..n {
                    for j in 0..n {
                        let (u, v) = (d[0] + (i as f64 + 0.5) * du, d[2] + (j as f64 + 0.5) * dv);
                        let (h, g) = (1e-6 * (d[1] - d[0]), 1e-6 * (d[3] - d[2]));
                        let area = |e: &dyn Fn(f64, f64) -> V3| {
                            let pu = scale(sub(e(u + h, v), e(u - h, v)), 0.5 / h);
                            let pv = scale(sub(e(u, v + g), e(u, v - g)), 0.5 / g);
                            norm(cross(pu, pv)) * du * dv
                        };
                        ae += area(&ev);
                        af += area(&|a, b| fit.eval(a, b));
                        worst = worst.max(norm(sub(ev(u, v), fit.eval(u, v))));
                    }
                }
                eprintln!("surface {k}: {}x{} spans, exact area {ae:.9} fitted {af:.9}, worst distance {worst:.2e}", fit.uknots.len() - 1, fit.vknots.len() - 1);
            }
            fits[fi] = Some(fit);
        }
    }
    let tb = std::time::Instant::now();
    let dbg = std::env::var("ENVELOPE_DEBUG").is_ok();
    if dbg {
        eprintln!("surfaces fitted");
    }
    // the piece of global curve g an edge runs on: its index and natural range
    let piece = |e: &DEdge| -> Result<(usize, f64, f64), EnvelopeError> {
        let c = &tr.curves[e.g];
        let cs = &tr.cuts[e.g];
        let lo = e.sa.min(e.sb);
        if c.closed && cs.is_empty() {
            return Ok((0, 0.0, c.len));
        }
        let i = cs
            .iter()
            .position(|&x| (x - lo).abs() <= 1e-12 * c.len.max(1.0))
            .ok_or_else(|| EnvelopeError::Topology("a trimmed edge starts at no cut of its curve".into()))?;
        let hi = if i + 1 < cs.len() { cs[i + 1] } else { cs[0] + c.len };
        Ok((i, cs[i], hi))
    };
    let mut pool = VertexPool { pts: Vec::new(), tol: 1e-6 * size };
    let mut edges: HashMap<(usize, usize), EdgeRec> = HashMap::new();
    let mut faces: Vec<(Face, HSurface, bool)> = Vec::new();
    for (fi, df) in tr.faces.iter().enumerate() {
        let fit = fits[fi].as_ref().unwrap();
        let surf = surface_of(fit)?;
        let face = Builder.make_face(Some(surf.clone()), 1e-7);
        for lp in std::iter::once(&df.outer).chain(df.holes.iter()) {
            let wire = Builder.make_wire();
            for e in lp {
                let (i, lo, hi) = piece(e)?;
                let forward = e.sb > e.sa;
                let key = (e.g, i);
                if let std::collections::hash_map::Entry::Vacant(slot) = edges.entry(key) {
                    // one fit of the 3D curve and both views' pcurves together (one evaluation of
                    // the exact curve per sample), the pcurves weighted by their patches' speeds
                    // so that one tolerance bounds every component's error in space
                    let l0 = LCurve { g: e.g, side: 0 };
                    let l1 = LCurve { g: e.g, side: 1 };
                    let (p0, p1) = (ctx.patch_of(l0), ctx.patch_of(l1));
                    // a splitting line is seen by its patch alone
                    let p1 = if p1 == usize::MAX { p0 } else { p1 };
                    let (w0, w1) = (speeds[p0], speeds[p1]);
                    let joint = |w: f64| -> [f64; 7] {
                        let s = lo + (hi - lo) * w;
                        let (a, b) = ctx.uv_both(e.g, s);
                        let x = shell.patches[p0].eval(a[0], a[1]);
                        [x[0], x[1], x[2], a[0] * w0, a[1] * w0, b[0] * w1, b[1] * w1]
                    };
                    let tf = std::time::Instant::now();
                    let jf = fit_escalating::<7>(&joint, etol);
                    if std::env::var("ENVELOPE_DEBUG").is_ok() {
                        eprintln!(
                            "edge fit: curve {:?} piece {lo:.4}..{hi:.4}: {:.2?}, {:?}",
                            tr.curves[e.g].kind,
                            tf.elapsed(),
                            jf.as_ref().map(|c| (c.knots.len() - 1, c.error, c.knots.windows(2).map(|w| w[1] - w[0]).fold(f64::INFINITY, f64::min) / (hi - lo)))
                        );
                    }
                    if std::env::var("ENVELOPE_CHECK").is_ok() {
                        if let Ok(c) = &jf {
                            let mut worst: (f64, f64) = (0.0, 0.0);
                            for k in 0..c.knots.len() - 1 {
                                for j in 0..40 {
                                    let w = c.knots[k] + (c.knots[k + 1] - c.knots[k]) * (j as f64 + 0.5) / 40.0;
                                    let (x, y) = (c.eval(w), joint(w));
                                    let e = (0..7).map(|i| (x[i] - y[i]).powi(2)).sum::<f64>().sqrt();
                                    if e > worst.0 {
                                        worst = (e, w);
                                    }
                                }
                            }
                            eprintln!("   dense check: worst {:.2e} at {:.6} (fit says {:.2e})", worst.0, worst.1, c.error);
                        }
                    }
                    let jf = jf.map_err(|er| {
                        if std::env::var("ENVELOPE_DEBUG").is_ok() {
                            eprintln!("fit failed: curve {:?} piece {lo}..{hi}: {}", tr.curves[e.g], er.0);
                            dump(&|w| {
                                let j = joint(w);
                                [j[0], j[1], j[2]]
                            });
                        }
                        approx(er)
                    })?;
                    let part = |off: usize, wgt: f64| CurveFit::<2> {
                        degree: jf.degree,
                        knots: jf.knots.clone(),
                        mults: jf.mults.clone(),
                        poles: jf.poles.iter().map(|q| [q[off] / wgt, q[off + 1] / wgt]).collect(),
                        error: jf.error / wgt,
                    };
                    let c3 = CurveFit::<3> {
                        degree: jf.degree,
                        knots: jf.knots.clone(),
                        mults: jf.mults.clone(),
                        poles: jf.poles.iter().map(|q| [q[0], q[1], q[2]]).collect(),
                        error: jf.error,
                    };
                    report.max_curve_error = report.max_curve_error.max(c3.error);
                    let v1 = pool.get(c3.eval(0.0));
                    let v2 = if tr.curves[e.g].closed && tr.cuts[e.g].len() <= 1 { v1.clone() } else { pool.get(c3.eval(1.0)) };
                    let curve = bspline_curve(&c3)?;
                    let edge = MakeEdge::curve_vertices_params(&curve, &v1, &v2, 0.0, 1.0)
                        .map_err(kernel("edge"))?
                        .edge()
                        .map_err(kernel("edge"))?
                        .clone();
                    slot.insert(EdgeRec { edge, c3, pcs: [part(3, w0), part(5, w1)], uses: Vec::new() });
                }
                let rec = edges.get_mut(&key).unwrap();
                let pc = rec.pcs[e.side].clone();
                rec.uses.push((fi, forward, pc));
                let o = if forward { Orientation::Forward } else { Orientation::Reversed };
                Builder.add(wire.as_shape(), &rec.edge.as_shape().oriented(o)).map_err(kernel("wire"))?;
            }
            wire.set_closed(true);
            Builder.add(face.as_shape(), wire.as_shape()).map_err(kernel("face"))?;
        }
        faces.push((face, surf, df.same_sense));
    }
    if dbg {
        eprintln!("faces built {:.2?}", tb.elapsed());
    }
    // pcurves and measured tolerances
    let mut vtol: HashMap<usize, f64> = HashMap::new();
    for rec in edges.values() {
        if rec.uses.len() != 2 {
            return Err(EnvelopeError::Topology(format!(
                "a trimming edge bounds {} faces, not two: the trimmed boundary is not closed",
                rec.uses.len()
            )));
        }
        let mut dev: f64 = 0.0;
        for (fi, _, pc) in &rec.uses {
            let fit = fits[*fi].as_ref().unwrap();
            for j in 0..=32 {
                let w = j as f64 / 32.0;
                let uv = pc.eval(w);
                dev = dev.max(norm(sub(fit.eval(uv[0], uv[1]), rec.c3.eval(w))));
            }
        }
        let etol_e = (1.5 * dev).max(1e-7);
        report.max_edge_tolerance = report.max_edge_tolerance.max(etol_e);
        let (f0, fw0, pc0) = &rec.uses[0];
        let (f1, fw1, pc1) = &rec.uses[1];
        if f0 == f1 {
            if fw0 == fw1 {
                return Err(EnvelopeError::Topology("a face runs along one of its edges twice the same way".into()));
            }
            let (cf, cr) = if *fw0 { (pc0, pc1) } else { (pc1, pc0) };
            Builder
                .update_edge_pcurves(
                    &rec.edge,
                    Some(pcurve_of(cf)?),
                    Some(pcurve_of(cr)?),
                    Some(&faces[*f0].1),
                    &Location::default(),
                    etol_e,
                )
                .map_err(kernel("seam pcurves"))?;
        } else {
            for (fi, _, pc) in &rec.uses {
                Builder
                    .update_edge_pcurve(&rec.edge, Some(pcurve_of(pc)?), Some(&faces[*fi].1), &Location::default(), etol_e)
                    .map_err(kernel("pcurve"))?;
            }
        }
        Builder.update_edge_tol(&rec.edge, etol_e).map_err(kernel("edge tolerance"))?;
        let (va, vb) = occt_topo::top_exp::vertices(&rec.edge, false);
        for v in [va, vb] {
            let id = v.as_shape().tshape_addr();
            let t = vtol.entry(id).or_insert(0.0);
            *t = t.max(etol_e);
        }
    }
    for (_, v, spread) in &pool.pts {
        let t = vtol.get(&v.as_shape().tshape_addr()).copied().unwrap_or(1e-7).max(1.5 * spread).max(1e-7);
        Builder.update_vertex_tol(v, t).map_err(kernel("vertex tolerance"))?;
    }
    if dbg {
        eprintln!("pcurves set {:.2?}", tb.elapsed());
    }
    let shell_s = Builder.make_shell();
    for (face, _, same) in &faces {
        let f = if *same { face.as_shape().clone() } else { face.as_shape().reversed() };
        Builder.add(shell_s.as_shape(), &f).map_err(kernel("shell"))?;
    }
    report.faces = faces.len();
    if !bt::is_closed(shell_s.as_shape()) {
        return Err(EnvelopeError::Topology("the trimmed faces do not close up".into()));
    }
    shell_s.set_closed(true);
    let mut solid = MakeSolid::from_shells(std::slice::from_ref(&shell_s)).map_err(kernel("solid"))?.solid().clone();
    if dbg {
        eprintln!("solid made {:.2?}", tb.elapsed());
    }
    let _ = orient_closed_solid(&mut solid);
    if dbg {
        eprintln!("solid oriented {:.2?}", tb.elapsed());
    }
    Ok(solid.as_shape().clone())
}
