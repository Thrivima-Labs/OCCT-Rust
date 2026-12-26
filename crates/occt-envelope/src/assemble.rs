//! The swept solid from the trimmed raw boundary: B-spline surfaces and curves fitted to the
//! exact geometry, and the topology built directly from the global trimming curves, so that
//! every piece of a curve is one edge shared by the two faces it bounds (no sewing).
//!
//! Each trimmed face gets its own handle on its patch's fitted surface, so pcurves of different
//! faces never mix; an edge a face uses twice (a seam, or a patch meeting itself along its
//! self-crossing) carries two pcurves on that face, the first for its forward use. Edge
//! tolerances are measured: the largest distance between the edge's 3D curve and its pcurves
//! mapped through the fitted surfaces.
//!
//! Each connected part of the faces (through the edges they share) is its own shell: a closed
//! motion can sweep a hollow body, an outer boundary round voids. The parts' roles come from
//! classifying them against one another (`hollow_solid`), and every shell of the result is
//! certified connected through shared edges before it is returned.

use crate::brep::{bspline_curve, pnt};
use crate::fit::{fit_curve_capped, fit_curve_metric, fit_surface_graded, fit_surface_local, fit_surface_local_on, graded_knots, CurveFit, Region, SurfaceFit};
use crate::motion::{norm, sub, V3};
use crate::patch::RawShell;
use crate::ssi::{trace_all, Traced};
use crate::trim::{trim_all, Ctx, DEdge, DFace, LCurve, Trimmed, P2};
use crate::chart::{cell_for, Cell, Graph, Shear, Stretch, Tip};
use crate::EnvelopeError;
use occt_brepbuilder::{MakeEdge, MakeSolid};
use occt_brepbuilder2::brep_lib::orient_closed_solid;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, HCurve2d};
use occt_geom::{BSplineSurface, HSurface, Surface};
use occt_gp::Pnt2d;
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Edge, Face, Location, Orientation, Shape, Shell, Solid, Vertex};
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
fn split_lines(shell: &RawShell, curves: &[Traced]) -> (Vec<(usize, usize, f64)>, Vec<Tip>) {
    let mut out: Vec<(usize, usize, f64)> = Vec::new();
    let mut tips: Vec<Tip> = Vec::new();
    for (ci, c) in curves.iter().enumerate() {
        if c.pa != c.pb || c.closed {
            continue;
        }
        let d = shell.patches[c.pa].domain();
        let sc = [d[1] - d[0], d[3] - d[2]];
        let nz = |q: &[f64; 4], side: usize| [(q[2 * side] - d[0]) / sc[0], (q[2 * side + 1] - d[2]) / sc[1]];
        let ends = [c.q[0], *c.q.last().unwrap()];
        let tip_ends: Vec<usize> = (0..2)
            .filter(|&e| {
                let (a, b) = (nz(&ends[e], 0), nz(&ends[e], 1));
                (a[0] - b[0]).hypot(a[1] - b[1]) < 1e-6
            })
            .collect();
        let mut add_line = |axis: usize, t: f64, tip_end: Option<usize>| {
            // a line on the patch's own side adds nothing
            if t > 1e-6 && t < 1.0 - 1e-6 {
                let at = d[2 * axis] + t * sc[axis];
                if !out.iter().any(|&(p, ax, x)| p == c.pa && ax == axis && (x - at).abs() <= 1e-6 * sc[axis]) {
                    out.push((c.pa, axis, at));
                }
                if let Some(end) = tip_end {
                    let q = &ends[end];
                    let mut uv = [0.5 * (q[0] + q[2]), 0.5 * (q[1] + q[3])];
                    uv[axis] = at;
                    tips.push(Tip { patch: c.pa, uv, curve: ci, end, axis });
                }
            }
        };
        let r = |side: usize, axis: usize| {
            let xs = c.q.iter().map(|q| nz(q, side)[axis]);
            (xs.clone().fold(f64::INFINITY, f64::min), xs.fold(f64::NEG_INFINITY, f64::max))
        };
        if tip_ends.is_empty() {
            for axis in [0, 1] {
                let (a, b) = (r(0, axis), r(1, axis));
                let at = if a.1 < b.0 {
                    Some(0.5 * (a.1 + b.0))
                } else if b.1 < a.0 {
                    Some(0.5 * (b.1 + a.0))
                } else {
                    None
                };
                if let Some(t) = at {
                    add_line(axis, t, None);
                    break;
                }
                if axis == 1 && std::env::var("ENVELOPE_DEBUG").is_ok() {
                    eprintln!("no splitting line for self-crossing on patch {} from {:?} to {:?} (tip false)", c.pa, c.q[0], c.q.last().unwrap());
                }
            }
            continue;
        }
        // at a tip, the line most across the crossing first: one nearly along it leaves a sliver
        // between them (a face 1e-6 across, which meshers refuse), and the cuspidal edge, tangent
        // to the crossing at the tip, must cross the line for the tip's faces to have
        // cusp-aligned charts (crate::chart::Shear). A self-crossing that joins two tips (a
        // swallowtail lens inside one patch) has no single global separating line: each tip gets
        // the line through it that separates the two pre-images locally as they leave the tip.
        let extent = |axis: usize, side: usize| {
            let xs = c.q.iter().map(|q| nz(q, side)[axis]);
            xs.clone().fold(f64::NEG_INFINITY, f64::max) - xs.fold(f64::INFINITY, f64::min)
        };
        for end in tip_ends.iter().copied() {
            let q = &ends[end];
            // global separation first (for a single-tip curve, keeps the two pre-images wholly
            // on opposite sides of the line)
            let order = if extent(1, 0).min(extent(1, 1)) > extent(0, 0).min(extent(0, 1)) { [1, 0] } else { [0, 1] };
            let mut placed = false;
            if tip_ends.len() == 1 {
                for axis in order {
                    let (a, b) = (r(0, axis), r(1, axis));
                    let t = 0.5 * (nz(q, 0)[axis] + nz(q, 1)[axis]);
                    let sep = 1e-9;
                    if (a.1 <= t + sep && b.0 >= t - sep) || (b.1 <= t + sep && a.0 >= t - sep) {
                        add_line(axis, t, Some(end));
                        placed = true;
                        break;
                    }
                }
            }
            if !placed {
                // local separation at this tip: the two pre-images leave the tip in opposite
                // directions along the cuspidal edge, so the line across that direction separates
                // them on either side of the tip
                let n = c.q.len();
                let mut probe = None;
                for i in 1..n {
                    let qi = &c.q[if end == 0 { i } else { n - 1 - i }];
                    let (p0, p1) = (nz(qi, 0), nz(qi, 1));
                    let sep = (p0[0] - p1[0]).hypot(p0[1] - p1[1]);
                    if sep >= 1e-4 {
                        probe = Some([p0[0] - p1[0], p0[1] - p1[1]]);
                        break;
                    }
                }
                if let Some(delta) = probe {
                    let local_order = if delta[1].abs() > delta[0].abs() { [1, 0] } else { [0, 1] };
                    for axis in local_order {
                        let t = 0.5 * (nz(q, 0)[axis] + nz(q, 1)[axis]);
                        // verify the two pre-images stay on opposite sides of `t` near the tip
                        let mut seen = false;
                        let mut ok = true;
                        for i in 1..n {
                            let qi = &c.q[if end == 0 { i } else { n - 1 - i }];
                            let (p0, p1) = (nz(qi, 0), nz(qi, 1));
                            let d0 = (p0[0] - nz(q, 0)[0]).hypot(p0[1] - nz(q, 0)[1]);
                            let d1 = (p1[0] - nz(q, 1)[0]).hypot(p1[1] - nz(q, 1)[1]);
                            if d0.max(d1) > 0.02 {
                                break;
                            }
                            if d0.min(d1) > 1e-5 {
                                seen = true;
                                if (p0[axis] - t) * (p1[axis] - t) >= 0.0 {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                        if seen && ok {
                            add_line(axis, t, Some(end));
                            placed = true;
                            break;
                        }
                    }
                }
            }
            if !placed && std::env::var("ENVELOPE_DEBUG").is_ok() {
                eprintln!("no splitting line for self-crossing on patch {} end {end} from {:?} to {:?} (tip true)", c.pa, c.q[0], c.q.last().unwrap());
            }
        }
    }
    (out, tips)
}

/// A tip face's chart: cusp-aligned where the sheet's cusp function is known in closed form
/// ([`crate::patch::Patch::cusp`]), else a graph over the tip's tangent plane.
pub(crate) enum Chart {
    Graph(Box<Graph>),
    Shear(Shear),
    /// not at a tip: a face over a pinched place of its patch
    Stretch(Stretch),
}

/// The charts of the faces at the tips: the two faces of each tip's cell that have the tip for a
/// corner, one on each side of its split line.
fn tip_charts(ctx: &Ctx, tr: &Trimmed, cells: &[Cell], boxes: &FaceBoxes) -> Result<Vec<Option<Chart>>, EnvelopeError> {
    let mut charts: Vec<Option<Chart>> = (0..tr.faces.len()).map(|_| None).collect();
    for cell in cells {
        let tip = cell.tip;
        let d = ctx.shell.patches[tip.patch].domain();
        let sc = [d[1] - d[0], d[3] - d[2]];
        let mut found = 0;
        for (fi, f) in tr.faces.iter().enumerate() {
            if f.patch != tip.patch {
                continue;
            }
            let touches = std::iter::once(&f.outer).chain(f.holes.iter()).flatten().any(|e| {
                [0.0, 1.0].iter().any(|&w| {
                    let uv = ctx.edge_uv(e, w);
                    ((uv[0] - tip.uv[0]) / sc[0]).hypot((uv[1] - tip.uv[1]) / sc[1]) < 1e-7
                })
            });
            if !touches {
                continue;
            }
            let b = boxes.face(ctx, fi, f);
            // what the face's chart relies on is verified out to three cells round the tip
            // ([`cell_for`]: the sheet's normal within 25° of the tip's, no other tip, clear of
            // the patch's sides), so that is the bound a tip face must keep. A face may pass the
            // cell's own lines by a little: a crossing's points next to the cuspidal edge are
            // fixed across it only to about √ε, 1.3e-3 of the cell on the reversed tumble.
            if !cell.contains([b[0], b[2]], 2.0) || !cell.contains([b[1], b[3]], 2.0) {
                if std::env::var("ENVELOPE_DEBUG").is_ok() {
                    for (gi, g) in tr.faces.iter().enumerate().filter(|(_, g)| g.patch == tip.patch) {
                        let edges: Vec<String> = g.outer.iter().map(|e| format!("{:?}[{:.4},{:.4}]", ctx.g[e.g].kind, e.sa, e.sb)).collect();
                        eprintln!("  face {gi}: box {:?} edges {}", boxes.face(ctx, gi, g), edges.join(" "));
                    }
                }
                return Err(EnvelopeError::Topology(format!(
                    "a face at a swallowtail's tip on patch {} reaches out of the region verified round the tip (three cells) (its box {b:.4?}, the cell ±{:.3e} × ±{:.3e} round {:.4?})",
                    tip.patch, cell.hu, cell.hv, tip.uv
                )));
            }
            let mid = 0.5 * (b[2 * tip.axis] + b[2 * tip.axis + 1]);
            let sign = if mid > tip.uv[tip.axis] { 1.0 } else { -1.0 };
            let face: Vec<P2> = std::iter::once(&f.outer).chain(f.holes.iter()).flatten().flat_map(|e| (0..=16).map(move |j| ctx.edge_uv(e, j as f64 / 16.0))).collect();
            charts[fi] = Some(match Shear::new(ctx.shell, cell, &face) {
                Ok(sh) => Chart::Shear(sh),
                Err(e) => {
                    if std::env::var("ENVELOPE_DEBUG").is_ok() {
                        eprintln!("tip face {fi}: no cusp-aligned chart ({e}); a graph chart");
                    }
                    Chart::Graph(Box::new(Graph::new(ctx.shell, ctx.curves, cell, sign, &face).map_err(EnvelopeError::Topology)?))
                }
            });
            found += 1;
        }
        if found != 0 && found != 2 {
            return Err(EnvelopeError::Topology(format!("{found} faces meet at a swallowtail's tip, not zero or two")));
        }
    }
    Ok(charts)
}

/// Builds the solid bounded by the trimmed raw boundary.
pub fn solid_from_raw(shell: &RawShell, grids: &[(usize, usize)]) -> Result<(Shape, Report), EnvelopeError> {
    solid_from_raw_opts(shell, grids, false)
}

/// [`solid_from_raw`] for a Boolean of two envelopes, whose result may consist of several
/// disjoint solids (each possibly with voids), returned as a compound when more than one.
pub fn solid_from_raw_boolean(shell: &RawShell, grids: &[(usize, usize)]) -> Result<(Shape, Report), EnvelopeError> {
    solid_from_raw_opts(shell, grids, true)
}

fn solid_from_raw_opts(shell: &RawShell, grids: &[(usize, usize)], allow_disconnected: bool) -> Result<(Shape, Report), EnvelopeError> {
    let t0 = std::time::Instant::now();
    let timing = std::env::var("ENVELOPE_DEBUG").is_ok() || std::env::var("ENVELOPE_TIMING").is_ok();
    let mesh = crate::patch::mesh(shell, grids).map_err(EnvelopeError::Topology)?;
    if timing {
        eprintln!("time: mesh {:.2?}", t0.elapsed());
    }
    let curves: Vec<Traced> = trace_all(shell, &mesh).map_err(EnvelopeError::Topology)?;
    if timing {
        eprintln!("time: traced {:.2?}", t0.elapsed());
    }
    let mut ctx = Ctx::new(shell, &curves);
    let (lines, tips) = split_lines(shell, &curves);
    for (patch, axis, at) in lines {
        if timing {
            eprintln!("split line: patch {patch} axis {axis} at {at}");
        }
        ctx.add_iso(patch, axis, at);
    }
    // a cell round each swallowtail's tip, cut off the rest of its patch, for the faces there to
    // be given graph charts (crate::chart)
    let mut cells: Vec<Cell> = Vec::new();
    if timing {
        for t in &tips {
            let c = &curves[t.curve];
            eprintln!("tip {t:?}: curve {} on patches {}-{}, {} points, from {:?} to {:?}", t.curve, c.pa, c.pb, c.q.len(), c.q[0], c.q[c.q.len() - 1]);
        }
    }
    for tip in &tips {
        let cell = cell_for(&*shell.patches[tip.patch], &curves[tip.curve], *tip, &tips).map_err(EnvelopeError::Topology)?;
        if timing {
            eprintln!("tip cell: {cell:?}");
        }
        for (axis, at) in [(0, tip.uv[0] - cell.hu), (0, tip.uv[0] + cell.hu), (1, tip.uv[1] - cell.hv), (1, tip.uv[1] + cell.hv)] {
            ctx.add_iso(tip.patch, axis, at);
        }
        cells.push(cell);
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
    let boxes = FaceBoxes::default();
    let mut charts = tip_charts(&ctx, &tr, &cells, &boxes)?;
    // the other faces over a pinched place of their patch
    for (fi, f) in tr.faces.iter().enumerate() {
        if charts[fi].is_none() {
            charts[fi] = Stretch::for_face(&*shell.patches[f.patch], boxes.face(&ctx, fi, f)).map(Chart::Stretch);
        }
    }
    let solid = build(&ctx, &tr, &mut charts, &boxes, &mut report, allow_disconnected)?;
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

/// [`fit_escalating`] with the error measured by `metric`.
fn fit_escalating_metric<const D: usize>(
    f: &dyn Fn(f64) -> [f64; D],
    tol: f64,
    metric: &dyn Fn(&[f64; D], &[f64; D]) -> f64,
) -> Result<CurveFit<D>, crate::fit::FitError> {
    let mut last = None;
    for (mult, spans) in [(1.0, 512), (4.0, 512), (16.0, 1024), (64.0, 4096)] {
        match fit_curve_metric::<D>(f, 0.0, 1.0, tol * mult, 4, spans, metric) {
            Ok(c) => return Ok(c),
            Err(e) => last = Some(e),
        }
    }
    Err(last.unwrap())
}


/// The face's box in its patch's parameter plane: the exact extent of its loops' pre-images,
/// widened only by the pcurves' own rounding.
///
/// The box is the fitted surface's whole domain, and anything in it beyond the face is still
/// surface a reader may land on: where a loop runs along a self-crossing of its sheet (the
/// trimming curve of a swallowtail) the crossing's other pre-image comes up to the face's own
/// at the swallowtail's tip, on the far side of the line split through the tip. A margin of any
/// size there takes in the other pre-image, and a reader inverting the edge's points onto the
/// surface finds two exact answers and may take either (the harness then integrates round a
/// loop that jumps between them). So no margin beyond the pcurves' tolerance: the extremes are
/// found on a dense sampling of each edge and refined to rounding by golden-section search.
fn face_box(ctx: &Ctx, f: &DFace) -> [f64; 4] {
    let pd = ctx.shell.patches[f.patch].domain();
    let d = loops_box(ctx, f, &|uv| uv);
    let (mu, mv) = (1e-8 * (pd[1] - pd[0]), 1e-8 * (pd[3] - pd[2]));
    [(d[0] - mu).max(pd[0]), (d[1] + mu).min(pd[1]), (d[2] - mv).max(pd[2]), (d[3] + mv).min(pd[3])]
}

/// A face's loops as polylines in its patch's parameters, sampled as [`loops_box`] samples them.
fn face_region(ctx: &Ctx, f: &DFace) -> Region {
    const N: usize = 256;
    let loops = std::iter::once(&f.outer)
        .chain(f.holes.iter())
        .map(|lp| lp.iter().flat_map(|e| (0..N).map(move |j| ctx.edge_uv(e, j as f64 / N as f64))).collect())
        .collect();
    Region { loops }
}

/// The box of a face's loops seen through `map` (its patch's parameters to a chart's).
/// Each face's box, computed once (the tip charts ask for some again).
#[derive(Default)]
struct FaceBoxes {
    faces: std::cell::RefCell<std::collections::HashMap<usize, [f64; 4]>>,
}

impl FaceBoxes {
    fn face(&self, ctx: &Ctx, fi: usize, f: &DFace) -> [f64; 4] {
        if let Some(b) = self.faces.borrow().get(&fi) {
            return *b;
        }
        let b = face_box(ctx, f);
        self.faces.borrow_mut().insert(fi, b);
        b
    }
}

fn loops_box(ctx: &Ctx, f: &DFace, map: &dyn Fn(P2) -> P2) -> [f64; 4] {
    let mut d = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
    const N: usize = 256;
    for lp in std::iter::once(&f.outer).chain(f.holes.iter()) {
        for e in lp {
            let at = |w: f64| map(ctx.edge_uv(e, w));
            let uv: Vec<P2> = (0..=N).map(|j| at(j as f64 / N as f64)).collect();
            for k in 0..2 {
                for (j, q) in uv.iter().enumerate() {
                    d[2 * k] = d[2 * k].min(q[k]);
                    d[2 * k + 1] = d[2 * k + 1].max(q[k]);
                    if j == 0 || j == N {
                        continue;
                    }
                    for sign in [-1.0, 1.0] {
                        // a local extreme of sign·coordinate among the samples: refine it
                        let g = |w: f64| sign * at(w)[k];
                        let (gm, g0, gp) = (sign * uv[j - 1][k], sign * q[k], sign * uv[j + 1][k]);
                        if !(g0 >= gm && g0 >= gp) {
                            continue;
                        }
                        let (mut a, mut b) = ((j - 1) as f64 / N as f64, (j + 1) as f64 / N as f64);
                        let r = 0.5 * (5f64.sqrt() - 1.0);
                        let (mut x1, mut x2) = (b - r * (b - a), a + r * (b - a));
                        let (mut f1, mut f2) = (g(x1), g(x2));
                        for _ in 0..60 {
                            if f1 > f2 {
                                b = x2;
                                x2 = x1;
                                f2 = f1;
                                x1 = b - r * (b - a);
                                f1 = g(x1);
                            } else {
                                a = x1;
                                x1 = x2;
                                f1 = f2;
                                x2 = a + r * (b - a);
                                f2 = g(x2);
                            }
                        }
                        let best = sign * f1.max(f2);
                        d[2 * k] = d[2 * k].min(best);
                        d[2 * k + 1] = d[2 * k + 1].max(best);
                    }
                }
            }
        }
    }
    d
}

#[cfg(test)]
thread_local! {
    /// Tests only: fit k times tighter on this thread, for convergence studies (how the solid
    /// moves as the tolerances shrink). A build never depends on anything but its arguments.
    pub(crate) static FIT_SCALE: std::cell::Cell<f64> = const { std::cell::Cell::new(1.0) };
}

fn fit_scale() -> f64 {
    #[cfg(test)]
    {
        FIT_SCALE.with(|k| k.get()).max(1.0)
    }
    #[cfg(not(test))]
    {
        1.0
    }
}

fn build(
    ctx: &Ctx,
    tr: &Trimmed,
    charts: &mut [Option<Chart>],
    boxes: &FaceBoxes,
    report: &mut Report,
    allow_disconnected: bool,
) -> Result<Shape, EnvelopeError> {
    let shell = ctx.shell;
    let size = shell.size;
    let scale = fit_scale();
    let tol = crate::FIT_TOLERANCE * size / scale;
    // trimming curves are placed to EDGE_TOLERANCE: where two sheets cross at a small angle
    // their crossing is only defined that well, and a trim displaced by δ along nearly
    // coincident sheets changes the solid by O(δ²)
    let etol = crate::EDGE_TOLERANCE * size / scale;
    let np = shell.patches.len();
    let _ = np;
    let mut fits: Vec<Option<SurfaceFit>> = vec![None; tr.faces.len()];
    for (fi, f) in tr.faces.iter().enumerate() {
        let k = f.patch;
        {
            let p = &*shell.patches[k];
            let d = boxes.face(ctx, fi, f);
            let ev = |u: f64, v: f64| p.eval(u, v);
            let fit = if let Some(Chart::Stretch(st)) = &charts[fi] {
                // held to the tolerance only where the face is, as below
                let map = |uv: P2| st.from_uv(uv);
                let b = loops_box(ctx, f, &map);
                let region = face_region(ctx, f);
                let region = Region { loops: region.loops.iter().map(|lp| lp.iter().map(|&q| st.from_uv(q)).collect()).collect() };
                let sev = |a: f64, w: f64| st.eval(p, a, w);
                let fit = fit_surface_local_on(&sev, (b[0], b[1]), (b[2], b[3]), tol, Some(&region)).map_err(approx)?;
                if std::env::var("ENVELOPE_DEBUG").is_ok() {
                    eprintln!("face {fi} over a pinch of patch {k} ({st:?}): chart box {b:?}");
                }
                let plain = if st.inside { None } else { fit_surface_local_on(&ev, (d[0], d[1]), (d[2], d[3]), tol, Some(&face_region(ctx, f))).ok() };
                let poles = |f: &SurfaceFit| f.uknots.len() * f.vknots.len();
                match plain {
                    Some(pl) if poles(&pl) <= poles(&fit) => {
                        charts[fi] = None;
                        pl
                    }
                    _ => fit,
                }
            } else if let Some(Chart::Shear(sh)) = &charts[fi] {
                // a face at a swallowtail's tip, over its cusp-aligned chart: analytic there, so
                // the same local fit as any face (no grading towards the tip)
                let map = |uv: P2| sh.from_uv(p, uv).unwrap_or([f64::NAN; 2]);
                let b = loops_box(ctx, f, &map);
                if !b.iter().all(|x| x.is_finite()) || !sh.box_is_regular(p, b) {
                    return Err(EnvelopeError::Topology(format!("a face at a swallowtail's tip leaves its cusp-aligned chart ({b:?})")));
                }
                let sev = |a: f64, w: f64| sh.eval(p, a, w).unwrap_or([f64::NAN; 3]);
                let tf = std::time::Instant::now();
                let fit = fit_surface_local(&sev, (b[0], b[1]), (b[2], b[3]), tol).map_err(|e| EnvelopeError::Approximation(format!("a face at a swallowtail's tip: {}", e.0)))?;
                if std::env::var("ENVELOPE_DEBUG").is_ok() {
                    eprintln!("tip face {fi}: cusp-aligned box {b:?}, {}x{} spans, error {:.2e}, {:.2?}", fit.uknots.len() - 1, fit.vknots.len() - 1, fit.error, tf.elapsed());
                }
                fit
            } else if let Some(Chart::Graph(g)) = &charts[fi] {
                // a face at a swallowtail's tip, over its graph chart; the tip is (0, 0)
                let map = |uv: P2| g.to_chart(p.eval(uv[0], uv[1])).unwrap_or([f64::NAN; 2]);
                let b = loops_box(ctx, f, &map);
                if !(b[0] >= g.ylo && b[1] <= g.yhi && b.iter().all(|x| x.is_finite())) {
                    return Err(EnvelopeError::Topology(format!("a face at a swallowtail's tip leaves its chart ({b:?})")));
                }
                let gev = |s: f64, w: f64| g.eval(p, s, w).unwrap_or([f64::NAN; 3]);
                // the grading only starts the fit off: the checks split the spans next to the
                // tip as deep as the tolerance needs (grading deeper from the start costs spans
                // across the whole face for nothing)
                let uk = graded_knots(b[0], b[1], 8, 0.0, 1e-4);
                // (graded towards the box's side along the crossing, where the tip is)
                let vk = graded_knots(b[2], b[3], 8, if b[2].abs() < b[3].abs() { b[2] } else { b[3] }, 1e-4);
                let tf = std::time::Instant::now();
                let fit = fit_surface_graded(&gev, uk, vk, tol).map_err(|e| {
                    if std::env::var("ENVELOPE_DEBUG").is_ok() {
                        let nan: Vec<_> = (0..=40).flat_map(|i| (0..=40).map(move |j| (i, j))).filter_map(|(i, j)| {
                            let (s, w) = (b[0] + (b[1] - b[0]) * i as f64 / 40.0, b[2] + (b[3] - b[2]) * j as f64 / 40.0);
                            gev(s, w)[0].is_nan().then_some((i, j))
                        }).collect();
                        eprintln!("tip face {fi} on patch {k}: chart box {b:?}; unevaluable at {} of 41x41 grid points, e.g. {:?}", nan.len(), &nan[..nan.len().min(12)]);
                    }
                    EnvelopeError::Approximation(format!("a face at a swallowtail's tip: {}", e.0))
                })?;
                if std::env::var("ENVELOPE_DEBUG").is_ok() {
                    eprintln!("tip face {fi}: chart box {b:?}, {}x{} spans, error {:.2e}, {:.2?}", fit.uknots.len() - 1, fit.vknots.len() - 1, fit.error, tf.elapsed());
                }
                fit
            } else {
                // breakpoints where the face needs them: a uniform grid refined by doubling paid
                // for one hard place (next to a conical point, say) across the whole face, and the
                // forward crossed tumble's STEP file was 31 MB for 68 faces
                // held to the tolerance only where the face is (its box may hold a pinched
                // corner of the sheet that the trimming cut away)
                let region = face_region(ctx, &tr.faces[fi]);
                fit_surface_local_on(&ev, (d[0], d[1]), (d[2], d[3]), tol, Some(&region)).map_err(approx)?
            };
            if std::env::var("ENVELOPE_DEBUG").is_ok() {
                let kind = match &charts[fi] {
                    Some(Chart::Stretch(_)) => " (stretched chart)",
                    Some(_) => " (tip chart)",
                    None => "",
                };
                eprintln!("face {fi} on patch {k}{kind}: {} x {} spans", fit.uknots.len() - 1, fit.vknots.len() - 1);
            }
            report.max_surface_error = report.max_surface_error.max(fit.error);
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
    // ends that are one vertex meet to the curves' accuracy (the widest merge measured on the
    // bench's tumbles is 2e-11 of the size); a coarser pool would fold a short piece between
    // two near cuts into one vertex
    let mut pool = VertexPool { pts: Vec::new(), tol: 1e-8 * size };
    let mut edges: HashMap<(usize, usize), EdgeRec> = HashMap::new();
    let mut degenerate: HashMap<(usize, usize), Edge> = HashMap::new();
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
                if let crate::trim::GKind::Collapsed { patch, .. } = tr.curves[e.g].kind {
                    // a side that is one point: a degenerate edge, with its pcurve on this face
                    // alone (no other face sees a collapsed side)
                    if charts[fi].is_some() {
                        return Err(EnvelopeError::Topology("a face over its own chart (at a swallowtail's tip or a pinch) runs along a collapsed side".into()));
                    }
                    if degenerate.contains_key(&key) {
                        return Err(EnvelopeError::Topology("a collapsed side bounds two faces".into()));
                    }
                    let lc = LCurve { g: e.g, side: 0 };
                    let at = |w: f64| ctx.uv(lc, lo + (hi - lo) * w);
                    let mid = at(0.5);
                    let v = pool.get(shell.patches[patch].eval(mid[0], mid[1]));
                    let pc = fit_escalating::<2>(&at, 0.5 * etol).map_err(approx)?;
                    let edge = Builder.make_edge(None, 1e-7);
                    Builder.add(edge.as_shape(), &v.as_shape().oriented(Orientation::Forward)).map_err(kernel("degenerate edge"))?;
                    Builder.add(edge.as_shape(), &v.as_shape().oriented(Orientation::Reversed)).map_err(kernel("degenerate edge"))?;
                    Builder.update_edge_pcurve(&edge, Some(pcurve_of(&pc)?), Some(&surf), &Location::default(), 1e-7).map_err(kernel("degenerate edge"))?;
                    Builder.degenerated(&edge, true).map_err(kernel("degenerate edge"))?;
                    Builder.range(&edge, 0.0, 1.0, false).map_err(kernel("degenerate edge"))?;
                    let o = if forward { Orientation::Forward } else { Orientation::Reversed };
                    Builder.add(wire.as_shape(), &edge.as_shape().oriented(o)).map_err(kernel("wire"))?;
                    degenerate.insert(key, edge);
                    continue;
                }
                if let std::collections::hash_map::Entry::Vacant(slot) = edges.entry(key) {
                    // the 3D curve, and each view's pcurve with its error measured in space on its
                    // patch (next to a degenerate end the crossing's parameters are known to
                    // rounding in space only: far less along the direction the patch's
                    // derivative nearly loses)
                    let l0 = LCurve { g: e.g, side: 0 };
                    let l1 = LCurve { g: e.g, side: 1 };
                    let (p0, p1) = (ctx.patch_of(l0), ctx.patch_of(l1));
                    // a splitting line is seen by its patch alone
                    let p1 = if p1 == usize::MAX { p0 } else { p1 };
                    let views = |w: f64| ctx.uv_both(e.g, lo + (hi - lo) * w);
                    let space = |w: f64| -> V3 {
                        let a = views(w).0;
                        shell.patches[p0].eval(a[0], a[1])
                    };
                    let tf = std::time::Instant::now();
                    let c3 = fit_escalating::<3>(&space, etol).map_err(|er| {
                        if std::env::var("ENVELOPE_DEBUG").is_ok() {
                            eprintln!("fit failed: curve {:?} piece {lo}..{hi}: {}", tr.curves[e.g], er.0);
                        }
                        approx(er)
                    })?;
                    let pcurve = |side: usize, pk: usize| -> Result<CurveFit<2>, EnvelopeError> {
                        let pat = &*shell.patches[pk];
                        let f = |w: f64| -> [f64; 2] {
                            let v = views(w);
                            if side == 0 {
                                v.0
                            } else {
                                v.1
                            }
                        };
                        let metric = |x: &[f64; 2], y: &[f64; 2]| norm(sub(pat.eval(x[0], x[1]), pat.eval(y[0], y[1])));
                        fit_escalating_metric(&f, etol, &metric).map_err(|er| {
                            if std::env::var("ENVELOPE_DEBUG").is_ok() {
                                eprintln!("pcurve fit failed: curve {:?} side {side} piece {lo}..{hi}: {}", tr.curves[e.g], er.0);
                            }
                            approx(er)
                        })
                    };
                    let pcs = [pcurve(0, p0)?, pcurve(1, p1)?];
                    if std::env::var("ENVELOPE_DEBUG").is_ok() {
                        eprintln!(
                            "edge fit: curve {:?} piece {lo:.4}..{hi:.4}: {:.2?}, spans {} / {} / {}, error {:.2e}",
                            tr.curves[e.g].kind,
                            tf.elapsed(),
                            c3.knots.len() - 1,
                            pcs[0].knots.len() - 1,
                            pcs[1].knots.len() - 1,
                            c3.error
                        );
                    }
                    report.max_curve_error = report.max_curve_error.max(c3.error);
                    let v1 = pool.get(c3.eval(0.0));
                    let v2 = if tr.curves[e.g].closed && tr.cuts[e.g].len() <= 1 { v1.clone() } else { pool.get(c3.eval(1.0)) };
                    let curve = bspline_curve(&c3)?;
                    let made = MakeEdge::curve_vertices_params(&curve, &v1, &v2, 0.0, 1.0);
                    if made.as_ref().map_or(true, |m| m.edge().is_err()) && std::env::var("ENVELOPE_DEBUG").is_ok() {
                        eprintln!(
                            "edge not made: curve {:?} piece {lo}..{hi} from {:?} to {:?}, same vertex {}",
                            tr.curves[e.g],
                            c3.eval(0.0),
                            c3.eval(1.0),
                            v1.is_same(&v2)
                        );
                    }
                    let edge = made
                        .map_err(kernel("edge"))?
                        .edge()
                        .map_err(kernel("edge"))?
                        .clone();
                    slot.insert(EdgeRec { edge, c3, pcs, uses: Vec::new() });
                }
                let rec = edges.get_mut(&key).unwrap();
                let pc = if let Some(Chart::Stretch(st)) = &charts[fi] {
                    let p = &*shell.patches[df.patch];
                    let lc = LCurve { g: e.g, side: e.side };
                    let at = |w: f64| -> [f64; 2] { st.from_uv(ctx.uv(lc, lo + (hi - lo) * w)) };
                    let metric = |x: &[f64; 2], y: &[f64; 2]| norm(sub(st.eval(p, x[0], x[1]), st.eval(p, y[0], y[1])));
                    fit_escalating_metric(&at, etol, &metric).map_err(approx)?
                } else if let Some(Chart::Shear(sh)) = &charts[fi] {
                    let p = &*shell.patches[df.patch];
                    let lc = LCurve { g: e.g, side: e.side };
                    let at = |w: f64| -> [f64; 2] { sh.from_uv(p, ctx.uv(lc, lo + (hi - lo) * w)).unwrap_or([f64::NAN; 2]) };
                    let metric = |x: &[f64; 2], y: &[f64; 2]| {
                        let (a, b) = (sh.eval(p, x[0], x[1]), sh.eval(p, y[0], y[1]));
                        a.zip(b).map_or(f64::INFINITY, |(a, b)| norm(sub(a, b)))
                    };
                    fit_escalating_metric(&at, etol, &metric).map_err(approx)?
                } else if let Some(Chart::Graph(g)) = &charts[fi] {
                    // the edge seen through the face's chart
                    let p = &*shell.patches[df.patch];
                    let lc = LCurve { g: e.g, side: e.side };
                    let at = |w: f64| -> [f64; 2] {
                        let uv = ctx.uv(lc, lo + (hi - lo) * w);
                        g.to_chart(p.eval(uv[0], uv[1])).unwrap_or([f64::NAN; 2])
                    };
                    fit_escalating::<2>(&at, 0.5 * etol).map_err(approx)?
                } else {
                    rec.pcs[e.side].clone()
                };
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
        if std::env::var("ENVELOPE_DEBUG").is_ok() && dev > 1e-9 * size {
            for (fi, _, pc) in &rec.uses {
                let fit = fits[*fi].as_ref().unwrap();
                let mut worst = (0.0, 0.0, [0.0; 2]);
                for j in 0..=256 {
                    let w = j as f64 / 256.0;
                    let uv = pc.eval(w);
                    let e = norm(sub(fit.eval(uv[0], uv[1]), rec.c3.eval(w)));
                    if e > worst.0 {
                        worst = (e, w, uv);
                    }
                }
                let b = [fit.uknots[0], *fit.uknots.last().unwrap(), fit.vknots[0], *fit.vknots.last().unwrap()];
                eprintln!(
                    "edge deviation on face {fi} (patch {}, chart {}): {:.2e} at w {} uv {:?}, box {b:?}, pcurve error {:.2e}, curve error {:.2e}",
                    tr.faces[*fi].patch,
                    charts[*fi].is_some(),
                    worst.0,
                    worst.1,
                    worst.2,
                    pc.error,
                    rec.c3.error
                );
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
        for (w, v) in [(0.0, va), (1.0, vb)] {
            // the vertex holds every face's view of the edge's end: a pcurve's end on the
            // fitted surface, which at a vertex a recorded crossing joined (next to a cuspidal
            // edge) can lie the joined pieces' gap from the other pieces' ends
            let p = bt::pnt(&v);
            let x = [p.x(), p.y(), p.z()];
            let mut gap: f64 = 0.0;
            for (fi, _, pc) in &rec.uses {
                let uv = pc.eval(w);
                gap = gap.max(norm(sub(fits[*fi].as_ref().unwrap().eval(uv[0], uv[1]), x)));
            }
            let id = v.as_shape().tshape_addr();
            let t = vtol.entry(id).or_insert(0.0);
            *t = t.max(etol_e).max(1.5 * gap);
        }
    }
    if std::env::var("ENVELOPE_DEBUG").is_ok() {
        let worst = pool.pts.iter().map(|x| x.2).fold(0.0, f64::max);
        eprintln!("vertices: {}, widest merge {worst:.2e} ({:.2e} of the size)", pool.pts.len(), worst / size);
    }
    for (_, v, spread) in &pool.pts {
        let t = vtol.get(&v.as_shape().tshape_addr()).copied().unwrap_or(1e-7).max(1.5 * spread).max(1e-7);
        Builder.update_vertex_tol(v, t).map_err(kernel("vertex tolerance"))?;
    }
    if dbg {
        eprintln!("pcurves set {:.2?}", tb.elapsed());
    }
    // one shell per connected part of the faces (through the edges they share): the swept set
    // of a closed motion can be a thick hollow body, an outer boundary round voids, and each
    // boundary is its own shell
    let mut part: Vec<usize> = (0..faces.len()).collect();
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    for rec in edges.values() {
        let (a, b) = (root(&mut part, rec.uses[0].0), root(&mut part, rec.uses[1].0));
        part[a] = b;
    }
    let mut parts: Vec<Vec<usize>> = Vec::new();
    let mut slot: HashMap<usize, usize> = HashMap::new();
    for fi in 0..faces.len() {
        let r = root(&mut part, fi);
        let k = *slot.entry(r).or_insert_with(|| {
            parts.push(Vec::new());
            parts.len() - 1
        });
        parts[k].push(fi);
    }
    report.faces = faces.len();
    let mut shells: Vec<Shell> = Vec::new();
    for fs in &parts {
        let shell_s = Builder.make_shell();
        for &fi in fs {
            let (face, _, same) = &faces[fi];
            let f = if *same { face.as_shape().clone() } else { face.as_shape().reversed() };
            Builder.add(shell_s.as_shape(), &f).map_err(kernel("shell"))?;
        }
        if !bt::is_closed(shell_s.as_shape()) {
            return Err(EnvelopeError::Topology("the trimmed faces do not close up".into()));
        }
        shell_s.set_closed(true);
        shells.push(shell_s);
    }
    if dbg {
        eprintln!("boundary in {} connected parts of {:?} faces", parts.len(), parts.iter().map(Vec::len).collect::<Vec<_>>());
    }
    let shape = if shells.len() == 1 {
        let mut solid = MakeSolid::from_shells(&shells).map_err(kernel("solid"))?.solid().clone();
        let _ = orient_closed_solid(&mut solid);
        solid.as_shape().clone()
    } else {
        shells_to_shape(&shells, size, allow_disconnected)?
    };
    if dbg {
        eprintln!("solid made {:.2?}", tb.elapsed());
    }
    shells_connected(&shape)?;
    Ok(shape)
}

/// The solid (or compound of solids, when `allow_disconnected`) bounded by several closed
/// shells, each one connected part of the boundary.
///
/// Each shell is classified against the infinite point and against a point of every other shell,
/// giving the nesting depth of every shell. Even-depth shells are outer boundaries of solids;
/// odd-depth shells are voids of the shell that immediately encloses them. When
/// `!allow_disconnected` (a single sweep of a connected tool under a continuous motion), the
/// result must be one connected solid (exactly one outer shell, no shell inside a void). The
/// faces are oriented by one rule for the whole boundary, so either every shell's orientation
/// matches its nesting parity or every one is reversed; a mix is refused.
fn shells_to_shape(shells: &[Shell], size: f64, allow_disconnected: bool) -> Result<Shape, EnvelopeError> {
    use occt_classify::brep_class3d::SolidClassifier;
    use occt_topo::top_abs::State;
    use occt_topo::{Explorer, ShapeEnum};
    let fail = |e: String| EnvelopeError::Topology(e);
    let mut cls = Vec::new();
    // whether the infinite point is inside each shell as oriented
    let mut inf_in = Vec::new();
    for sh in shells {
        let one = MakeSolid::from_shells(std::slice::from_ref(sh)).map_err(kernel("solid"))?.solid().clone();
        let mut c = SolidClassifier::new(one.as_shape()).map_err(|e| fail(format!("classifier: {e}")))?;
        c.perform_infinite_point().map_err(|e| fail(format!("classifier: {e}")))?;
        inf_in.push(match c.state() {
            State::In => true,
            State::Out => false,
            _ => return Err(fail("a part of the swept boundary cannot be classified".into())),
        });
        cls.push(c);
    }
    // a point of each shell, and whether it lies in the bounded region of each other shell
    let pts: Vec<occt_gp::Pnt> = shells
        .iter()
        .map(|sh| {
            let ex = Explorer::find(sh.as_shape(), ShapeEnum::Vertex);
            bt::pnt(&Vertex::from_shape_unchecked(ex.current().clone()))
        })
        .collect();
    let n = shells.len();
    let mut inside = vec![vec![false; n]; n];
    for i in 0..n {
        for j in 0..n {
            if i == j {
                continue;
            }
            cls[i].perform(&pts[j], 1e-9 * size).map_err(|e| fail(format!("classifier: {e}")))?;
            inside[i][j] = match cls[i].state() {
                State::In => !inf_in[i],
                State::Out => inf_in[i],
                _ => return Err(fail("two parts of the swept boundary touch".into())),
            };
        }
    }
    let depth: Vec<usize> = (0..n).map(|i| (0..n).filter(|&j| j != i && inside[j][i]).count()).collect();
    let outer: Vec<usize> = (0..n).filter(|&i| depth[i].is_multiple_of(2)).collect();
    if outer.is_empty() {
        return Err(fail("no outermost shell in the swept boundary".into()));
    }
    if !allow_disconnected {
        let [o] = outer[..] else {
            return Err(fail(format!("the swept boundary falls into {n} parts and none holds the others: the swept set would not be connected")));
        };
        if (0..n).any(|i| i != o && depth[i] != 1) {
            return Err(fail("a part of the swept boundary lies inside a void: the swept set would not be connected".into()));
        }
    }
    // an even-depth (outer) shell must not hold the infinite point, an odd-depth (void) must
    let flip = inf_in[outer[0]] != (depth[outer[0]] % 2 == 1);
    if (0..n).any(|i| (inf_in[i] != (depth[i] % 2 == 1)) != flip) {
        return Err(fail("the parts of the swept boundary face inconsistent ways".into()));
    }
    let mut solids: Vec<Solid> = Vec::new();
    for &o in &outer {
        let mut ordered: Vec<Shell> = vec![shells[o].clone()];
        ordered.extend((0..n).filter(|&v| depth[v] == depth[o] + 1 && inside[o][v]).map(|v| shells[v].clone()));
        if flip {
            for sh in &mut ordered {
                *sh = sh.reversed();
            }
        }
        solids.push(MakeSolid::from_shells(&ordered).map_err(kernel("solid"))?.solid().clone());
    }
    if solids.len() == 1 {
        Ok(solids[0].as_shape().clone())
    } else {
        let comp = Builder.make_compound();
        for s in &solids {
            Builder.add(comp.as_shape(), s.as_shape()).map_err(kernel("compound"))?;
        }
        Ok(comp.as_shape().clone())
    }
}

/// The certificate that each shell of the result is connected: its faces reach one another
/// through edges they share as one topological edge (the same TShape), not merely edges that
/// meet in space.
fn shells_connected(s: &Shape) -> Result<(), EnvelopeError> {
    use occt_topo::{Explorer, ShapeEnum};
    let mut shells = Explorer::find(s, ShapeEnum::Shell);
    while shells.more() {
        let sh = shells.current().clone();
        shells.next();
        let mut faces = Vec::new();
        let mut fx = Explorer::find(&sh, ShapeEnum::Face);
        while fx.more() {
            faces.push(fx.current().clone());
            fx.next();
        }
        let mut part: Vec<usize> = (0..faces.len()).collect();
        fn root(p: &mut [usize], mut i: usize) -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        }
        let mut by_edge: HashMap<usize, usize> = HashMap::new();
        for (fi, f) in faces.iter().enumerate() {
            let mut ex = Explorer::find(f, ShapeEnum::Edge);
            while ex.more() {
                let id = ex.current().tshape_addr();
                ex.next();
                if let Some(&g) = by_edge.get(&id) {
                    let (a, b) = (root(&mut part, fi), root(&mut part, g));
                    part[a] = b;
                } else {
                    by_edge.insert(id, fi);
                }
            }
        }
        let r0 = root(&mut part, 0);
        if (0..faces.len()).any(|i| root(&mut part, i) != r0) {
            return Err(EnvelopeError::Topology("a shell of the swept solid is not connected".into()));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_prim::api::MakeBox;
    use occt_topo::{Explorer, ShapeEnum};

    /// The certificate refuses a shell whose faces fall into parts that share no edge (two
    /// boxes' faces in one shell), and passes each box's own shell.
    #[test]
    fn a_shell_whose_faces_share_no_edge_with_the_rest_is_refused() {
        let a = MakeBox::new(1.0, 1.0, 1.0).solid().unwrap().into_shape();
        let b = MakeBox::from_pnt(&occt_gp::Pnt::new(3.0, 0.0, 0.0), 1.0, 1.0, 1.0).solid().unwrap().into_shape();
        assert!(shells_connected(&a).is_ok());
        let sh = Builder.make_shell();
        for s in [&a, &b] {
            let mut ex = Explorer::find(s, ShapeEnum::Face);
            while ex.more() {
                Builder.add(sh.as_shape(), ex.current()).unwrap();
                ex.next();
            }
        }
        assert!(shells_connected(sh.as_shape()).is_err());
    }
}
