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
use crate::motion::{norm, sub, V3};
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

/// Builds the solid bounded by the trimmed raw boundary.
pub fn solid_from_raw(shell: &RawShell, grids: &[(usize, usize)]) -> Result<(Shape, Report), EnvelopeError> {
    let mesh = crate::patch::mesh(shell, grids).map_err(EnvelopeError::Topology)?;
    let curves: Vec<Traced> = trace_all(shell, &mesh).map_err(EnvelopeError::Topology)?;
    let ctx = Ctx::new(shell, &curves);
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
    if let Ok(dir) = std::env::var("ENVELOPE_DUMP") {
        for k in 0..shell.patches.len() {
            let _ = std::fs::write(format!("{dir}/patch{k}.svg"), crate::trim::debug_svg(&ctx, k, 60, false));
            let _ = std::fs::write(format!("{dir}/zoom{k}.svg"), crate::trim::debug_svg(&ctx, k, 60, true));
        }
    }
    let tr = trim_all(&ctx).map_err(EnvelopeError::Topology)?;
    if tr.faces.is_empty() {
        return Err(EnvelopeError::Topology("nothing of the raw boundary bounds the swept solid".into()));
    }
    let solid = build(&ctx, &tr, &mut report)?;
    Ok((solid, report))
}

struct EdgeRec {
    edge: Edge,
    c3: CurveFit<3>,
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
    let mut fits: Vec<Option<SurfaceFit>> = vec![None; np];
    let mut speeds = vec![0.0; np];
    for f in &tr.faces {
        let k = f.patch;
        if fits[k].is_none() {
            let p = &*shell.patches[k];
            let d = p.domain();
            let ev = |u: f64, v: f64| p.eval(u, v);
            let fit = fit_surface(&ev, (d[0], d[1]), (d[2], d[3]), tol, (8, 8)).map_err(approx)?;
            report.max_surface_error = report.max_surface_error.max(fit.error);
            fits[k] = Some(fit);
            speeds[k] = patch_speed(p);
        }
    }
    // a 3D point of a global curve, through its first view
    let point3 = |g: usize, s: f64| -> V3 {
        let lc = LCurve { g, side: 0 };
        let uv = ctx.uv(lc, s);
        shell.patches[ctx.patch_of(lc)].eval(uv[0], uv[1])
    };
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
        let k = df.patch;
        let fit = fits[k].as_ref().unwrap();
        let surf = surface_of(fit)?;
        let face = Builder.make_face(Some(surf.clone()), 1e-7);
        for lp in std::iter::once(&df.outer).chain(df.holes.iter()) {
            let wire = Builder.make_wire();
            for e in lp {
                let (i, lo, hi) = piece(e)?;
                let forward = e.sb > e.sa;
                let key = (e.g, i);
                if let std::collections::hash_map::Entry::Vacant(slot) = edges.entry(key) {
                    let f3 = |w: f64| point3(e.g, lo + (hi - lo) * w);
                    let c3 = fit_escalating::<3>(&f3, etol).map_err(|er| {
                        if std::env::var("ENVELOPE_DEBUG").is_ok() {
                            eprintln!("3D fit failed: curve {:?} piece {lo}..{hi}: {}", tr.curves[e.g], er.0);
                            dump(&f3);
                        }
                        approx(er)
                    })?;
                    report.max_curve_error = report.max_curve_error.max(c3.error);
                    let v1 = pool.get(c3.eval(0.0));
                    let v2 = if tr.curves[e.g].closed && tr.cuts[e.g].len() <= 1 { v1.clone() } else { pool.get(c3.eval(1.0)) };
                    let curve = bspline_curve(&c3)?;
                    let edge = MakeEdge::curve_vertices_params(&curve, &v1, &v2, 0.0, 1.0)
                        .map_err(kernel("edge"))?
                        .edge()
                        .map_err(kernel("edge"))?
                        .clone();
                    slot.insert(EdgeRec { edge, c3, uses: Vec::new() });
                }
                let lc = LCurve { g: e.g, side: e.side };
                let f2 = |w: f64| ctx.uv(lc, lo + (hi - lo) * w);
                let pc = fit_escalating::<2>(&f2, etol / speeds[k]).map_err(|er| {
                    if std::env::var("ENVELOPE_DEBUG").is_ok() {
                        eprintln!("pcurve fit failed: curve {:?} side {} piece {lo}..{hi}: {}", tr.curves[e.g], e.side, er.0);
                        dump(&|w| {
                            let p = f2(w);
                            [p[0], p[1], 0.0]
                        });
                    }
                    approx(er)
                })?;
                let rec = edges.get_mut(&key).unwrap();
                rec.uses.push((fi, forward, pc));
                let o = if forward { Orientation::Forward } else { Orientation::Reversed };
                Builder.add(wire.as_shape(), &rec.edge.as_shape().oriented(o)).map_err(kernel("wire"))?;
            }
            wire.set_closed(true);
            Builder.add(face.as_shape(), wire.as_shape()).map_err(kernel("face"))?;
        }
        faces.push((face, surf, df.same_sense));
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
            let fit = fits[tr.faces[*fi].patch].as_ref().unwrap();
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
    let _ = orient_closed_solid(&mut solid);
    Ok(solid.as_shape().clone())
}
