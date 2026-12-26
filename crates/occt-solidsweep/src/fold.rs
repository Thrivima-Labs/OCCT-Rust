//! Trimming folding envelope sheets and splitting self-crossing motions for general sweeps.
//!
//! When a smooth rigid motion bends tighter than the tool (an inner envelope sheet's normal turns
//! over, forming a swallowtail) or carries the tool back across an earlier part of its own sweep:
//! 1. [`find_self_crossing_splits`] cuts the motion range `[t0, t1]` between each self-crossing so
//!    no piece sweeps over itself.
//! 2. [`sweep_folding_piece`] sweeps a single non-self-crossing piece: unfolded sheets are kept
//!    whole; a sheet that folds is split at its fold minimum `t_min`, its unfolded wings are
//!    trimmed along the exact 4D surface–surface swallowtail crease `S_L ∩ S_R` and along any
//!    transverse intersection `C_hit` with the start/end tool pose, affected end-cap faces are
//!    rebuilt on those exact cut edges, kept planar faces are reconstructed from the free boundary,
//!    and the solid is sewn, validated, and checked to contain the tool throughout.
//! 3. [`sweep_split_and_unite`] sweeps every piece, unites them, and certifies every union against
//!    independent slice quadrature ([`crate::slice::union_by_slices`]) to `< 1e-6` relative.

use crate::error::{cons, Result, SweepError};
use crate::general::{fit_raw_cell, RawCell, FOLD};
use crate::tool::{FaceGeom, Tool};
use crate::union::{
    correct_ss, eval_ss, fit_ss, null4, project_on_edge, project_on_face, trace_ss_guarded,
    union_cells, SSCurve, Y4,
};
use crate::v3::*;
use occt_approx::Interpolator;
use occt_bop::BuilderFace;
use occt_bopds::boptools::AlgoTools;
use occt_brepbuilder::MakeFace;
use occt_classify::brep_class3d::SolidClassifier;
use occt_classify::fclass2d::FClass2d;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{BSplineSurface, Curve, GeomCurve, GeomSurface, HCurve, HSurface, Surface};
use occt_gp::Pnt2d;
use occt_motion::RigidMotion;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{first_vertex, last_vertex, Explorer};
use occt_topo::{
    Builder, Edge, Face, IndexedMapOfShape, Location, Orientation, Shape, ShapeEnum, State, Vertex,
};
use std::sync::Arc;

/// Signed sheet progress `dot(st_perp, v_world) / |v_world|^2`: strictly positive on the unfolded
/// envelope, zero along the fold cusp ridge, strictly negative on the reversed swallowtail.
fn sheet_progress(s: &BSplineSurface, m: &dyn RigidMotion, u: f64, t: f64) -> f64 {
    let Ok(d1) = s.d1(u, t) else {
        return 0.0;
    };
    let p = from_pnt(&d1.p);
    let su = from_vec(&d1.d1u);
    let st = from_vec(&d1.d1v);
    let su2 = dot(su, su);
    let st_perp = if su2 > 1e-30 {
        sub(st, mul(su, dot(st, su) / su2))
    } else {
        st
    };
    let v = m.point_d1(p, t);
    let v2 = dot(v, v);
    if v2 <= 1e-30 {
        return 0.0;
    }
    dot(st_perp, v) / v2
}

/// Find split times inside `(t0, t1)` where the carried tool passes back near an earlier pose
/// (a looping or self-crossing path), returning sorted times so no piece crosses itself.
pub(crate) fn find_self_crossing_splits(
    tl: &Tool,
    m: &dyn RigidMotion,
    t0: f64,
    t1: f64,
) -> Vec<f64> {
    let pts = tl.samples(6);
    if pts.is_empty() {
        return Vec::new();
    }
    let mut center = [0.0; 3];
    for p in &pts {
        center = add(center, *p);
    }
    center = mul(center, 1.0 / pts.len() as f64);
    let rad = pts
        .iter()
        .map(|p| norm(sub(*p, center)))
        .fold(0.0f64, f64::max);
    if rad <= 0.0 {
        return Vec::new();
    }
    let mut splits = Vec::new();
    find_splits_rec(center, rad, m, t0, t1, 0, &mut splits);
    splits.sort_by(f64::total_cmp);
    splits.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * (t1 - t0));
    splits
}

fn find_splits_rec(
    center: V3,
    rad: f64,
    m: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    depth: usize,
    out: &mut Vec<f64>,
) {
    if depth >= 4 || t1 - t0 <= 1e-6 {
        return;
    }
    let n = 128usize;
    let ts: Vec<f64> = (0..=n)
        .map(|i| t0 + (t1 - t0) * i as f64 / n as f64)
        .collect();
    let cs: Vec<V3> = ts.iter().map(|&t| m.pose(t).apply(center)).collect();
    // Look for the closest non-local pair (i, j) where the path bows out away from c[i] & c[j]
    // and then returns within 2 * rad.
    let mut best: Option<(f64, usize, usize)> = None;
    for i in 0..=n {
        for j in (i + 4)..=n {
            let d = norm(sub(cs[j], cs[i]));
            if d >= 2.0 * rad {
                continue;
            }
            // Must bow out significantly between i and j (not just adjacent poses on a slow curve)
            let max_bow = (i + 1..j)
                .map(|k| norm(sub(cs[k], cs[i])).min(norm(sub(cs[k], cs[j]))))
                .fold(0.0f64, f64::max);
            if max_bow > d + 0.5 * rad && best.is_none_or(|b| d < b.0) {
                best = Some((d, i, j));
            }
        }
    }
    let Some((_, i, j)) = best else {
        return;
    };
    // Refine the closest-approach pair (ta, tb) around (ts[i], ts[j]) so the midpoint is exact.
    let (mut ta, mut tb) = (ts[i], ts[j]);
    let mut step = (t1 - t0) / n as f64;
    for _ in 0..24 {
        let mut cur_d = norm(sub(m.pose(tb).apply(center), m.pose(ta).apply(center)));
        let mut improved = false;
        for da in [-step, 0.0, step] {
            for db in [-step, 0.0, step] {
                let na = (ta + da).clamp(t0, tb - 1e-9);
                let nb = (tb + db).clamp(ta + 1e-9, t1);
                let nd = norm(sub(m.pose(nb).apply(center), m.pose(na).apply(center)));
                if nd < cur_d {
                    cur_d = nd;
                    ta = na;
                    tb = nb;
                    improved = true;
                }
            }
        }
        if !improved {
            step *= 0.5;
        }
    }
    let tm = 0.5 * (ta + tb);
    out.push(tm);
    find_splits_rec(center, rad, m, t0, tm, depth + 1, out);
    find_splits_rec(center, rad, m, tm, t1, depth + 1, out);
}

fn sheet_face_range(s: &BSplineSurface, t0: f64, t1: f64) -> Result<Face> {
    let hs: HSurface = Arc::new(Surface::BSpline(s.clone()));
    let mf = MakeFace::surface_bounds(&hs, 0.0, 1.0, t0, t1, 1e-9).map_err(cons("sheet face"))?;
    Ok(mf.face_result().map_err(cons("sheet face"))?.clone())
}

fn face_edge_list(face: &Face) -> (Tool, Vec<Edge>) {
    let tl = Tool::new(face.as_shape()).unwrap();
    let edges = tl.edges.iter().map(|e| e.edge.clone()).collect();
    (tl, edges)
}

/// Find the 2D UV coordinate of a point `p` lying on a boundary edge of `f` (at parameter `t` of
/// `e_fwd`), or on an existing vertex `v` of `f`.
fn edge_uv_on_face(e: &Edge, f: &Face, t: f64) -> Option<[f64; 2]> {
    let f_fwd = Face::from_shape_unchecked(f.as_shape().oriented(Orientation::Forward));
    let (pc_opt, _, _, _) = bt::curve_on_surface(e, &f_fwd);
    let c2 = pc_opt?;
    let p = c2.value(t).ok()?;
    Some([p.x(), p.y()])
}

/// Build an edge from a fitted `SSCurve`, attaching pcurves to `fa` and `fb` and splitting any
/// boundary edges of `fa` / `fb` where its endpoints land.
struct CutEdge {
    edge: Edge,
    p1: V3,
    tol: f64,
}

/// Resolve an endpoint `p` against a shared pool of vertices, snapping within `v_snap`.
fn get_or_make_vertex(verts: &mut Vec<(V3, Vertex)>, p: V3, v_snap: f64, tol: &mut f64) -> Vertex {
    let mut best: Option<(f64, Vertex)> = None;
    for (vp, v) in verts.iter() {
        let d = norm(sub(*vp, p));
        if d <= v_snap && best.as_ref().is_none_or(|b| d < b.0) {
            best = Some((d, v.clone()));
        }
    }
    if let Some((d, v)) = best {
        *tol = (*tol).max(2.0 * d);
        v
    } else {
        let v: Vertex = occt_brepbuilder::MakeVertex::new(&pnt(p));
        verts.push((p, v.clone()));
        v
    }
}

/// Find boundary UV on `fg` if vertex `v` lies on any boundary edge of `tl_face` (within `v_snap`),
/// recording edge cuts in `cuts`.
fn snap_vertex_to_face_boundary(
    tl_face: &Tool,
    v: &Vertex,
    hint_uv: [f64; 2],
    v_snap: f64,
    cuts: &mut [Vec<(f64, Vertex)>],
    tol: &mut f64,
) -> Option<[f64; 2]> {
    let vp = from_pnt(&bt::pnt(v));
    let f = &tl_face.faces[0].face;
    // Check existing boundary vertices first
    let mut best_v: Option<(f64, [f64; 2])> = None;
    for eg in &tl_face.edges {
        if eg.degenerate {
            continue;
        }
        let mut e_fwd = eg.edge.clone();
        e_fwd.set_orientation(Orientation::Forward);
        let va = first_vertex(&e_fwd, false);
        let vz = last_vertex(&e_fwd, false);
        let (ta, tb) = bt::range(&e_fwd);
        for (vv, t) in [(&va, ta), (&vz, tb)] {
            if vv.as_shape().is_same(v.as_shape()) || norm(sub(from_pnt(&bt::pnt(vv)), vp)) <= v_snap
            {
                if let Some(uv) = edge_uv_on_face(&e_fwd, f, t) {
                    let d = (uv[0] - hint_uv[0]).hypot(uv[1] - hint_uv[1]);
                    if best_v.is_none_or(|b| d < b.0) {
                        best_v = Some((d, uv));
                    }
                }
            }
        }
    }
    // Also check interior of boundary edges
    let mut best_e: Option<(f64, [f64; 2])> = None;
    for (ei, eg) in tl_face.edges.iter().enumerate() {
        if eg.degenerate {
            continue;
        }
        let (t, d) = project_on_edge(tl_face, ei, vp);
        let span = (eg.t1 - eg.t0).abs();
        if d <= v_snap && t > eg.t0 + 1e-6 * span && t < eg.t1 - 1e-6 * span {
            cuts[ei].push((t, v.clone()));
            *tol = (*tol).max(2.0 * d);
            let mut e_fwd = eg.edge.clone();
            e_fwd.set_orientation(Orientation::Forward);
            if let Some(uv) = edge_uv_on_face(&e_fwd, f, t) {
                let du = (uv[0] - hint_uv[0]).hypot(uv[1] - hint_uv[1]);
                if best_e.is_none_or(|b| du < b.0) {
                    best_e = Some((du, uv));
                }
            }
        }
    }
    best_e.or(best_v).map(|b| b.1)
}

/// Split a face `tl_face` using recorded boundary cuts `cuts` and interior cut edges `inner_edges`,
/// returning all non-degenerate sub-faces (each with `tl_face.faces[0].face`'s orientation).
fn split_face_with_cuts(
    tl_face: &Tool,
    cuts: &[Vec<(f64, Vertex)>],
    inner_edges: &[Edge],
    scale: f64,
) -> Result<Vec<Face>> {
    let fg = &tl_face.faces[0];
    let mut emap = IndexedMapOfShape::new();
    for eg in &tl_face.edges {
        emap.add(eg.edge.as_shape());
    }
    let mut sub_edges: Vec<Vec<Edge>> = Vec::with_capacity(tl_face.edges.len());
    for (ei, eg) in tl_face.edges.iter().enumerate() {
        let mut list = cuts[ei].clone();
        if list.is_empty() || eg.degenerate {
            sub_edges.push(vec![eg.edge.clone()]);
            continue;
        }
        list.sort_by(|a, b| a.0.total_cmp(&b.0));
        list.dedup_by(|a, b| (a.0 - b.0).abs() <= 1e-9 * (eg.t1 - eg.t0).abs());
        let mut fwd = eg.edge.clone();
        fwd.set_orientation(Orientation::Forward);
        let va = first_vertex(&fwd, false);
        let vz = last_vertex(&fwd, false);
        let (ta, tb) = bt::range(&fwd);
        let mut pts: Vec<(f64, Option<Vertex>)> = vec![(ta, Some(va))];
        pts.extend(list.into_iter().map(|(t, v)| (t, Some(v))));
        pts.push((tb, Some(vz)));
        let mut subs = Vec::new();
        for w in pts.windows(2) {
            subs.push(
                AlgoTools::make_split_edge(&fwd, w[0].1.as_ref(), w[0].0, w[1].1.as_ref(), w[1].0)
                    .map_err(cons("split fold boundary edge"))?,
            );
        }
        sub_edges.push(subs);
    }

    let ff = Face::from_shape_unchecked(fg.face.as_shape().oriented(Orientation::Forward));
    let mut shapes: Vec<Shape> = Vec::new();
    let mut ex = Explorer::find(ff.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        let k = emap.find_index(e.as_shape());
        if k > 0 {
            for s in &sub_edges[k - 1] {
                shapes.push(s.as_shape().oriented(e.as_shape().orientation()));
            }
        }
        ex.next();
    }
    for e in inner_edges {
        shapes.push(e.as_shape().oriented(Orientation::Forward));
        shapes.push(e.as_shape().oriented(Orientation::Reversed));
    }
    let mut bf = BuilderFace::new();
    bf.set_face(&ff);
    bf.set_shapes(shapes);
    bf.perform();
    if bf.has_errors() || bf.areas().is_empty() {
        return Err(SweepError::Construction(
            "could not split a folding sheet or end-cap face".into(),
        ));
    }
    let mut out = Vec::new();
    for s in bf.areas() {
        let area = occt_gprop::surface_properties_eps(s, 1e-6, false)
            .map(|r| r.0.mass().abs())
            .unwrap_or(0.0);
        if area <= 1e-10 * scale * scale {
            continue;
        }
        out.push(Face::from_shape_unchecked(
            s.oriented(fg.face.as_shape().orientation()),
        ));
    }
    Ok(out)
}

/// Sample interior UV points of a sub-face `f`.
fn subface_interior_uvs(f: &Face) -> Result<Vec<[f64; 2]>> {
    let fcls = FClass2d::new(f, 1e-9).map_err(cons("face classifier"))?;
    let (u0, u1, v0, v1) = occt_bnd::brep_bnd_lib::uv_bounds(f).map_err(cons("face bounds"))?;
    let mut out = Vec::new();
    for n in [7usize, 17, 35] {
        for i in 0..n {
            let u = u0 + (u1 - u0) * (i as f64 + 0.5) / n as f64;
            for j in 0..n {
                let v = v0 + (v1 - v0) * (j as f64 + 0.5) / n as f64;
                if matches!(fcls.perform(&Pnt2d::new(u, v), true), Ok(State::In)) {
                    out.push([u, v]);
                }
            }
        }
        if out.len() >= 6 {
            break;
        }
    }
    Ok(out)
}

/// Attach a 2D pcurve to an existing 3D edge `e` on `target_face` by projecting its 3D curve onto
/// `target_fg` and interpolating a BSplineCurve2d (unwrapping periodic U if needed).
fn attach_projected_pcurve(
    e: &Edge,
    target_fg: &FaceGeom,
    scale: f64,
    tol: &mut f64,
) -> Result<()> {
    let mut e_fwd = e.clone();
    e_fwd.set_orientation(Orientation::Forward);
    let (c3_opt, loc, t0, t1) = bt::curve(&e_fwd);
    let tr = loc.transformation();
    let c3 = c3_opt.ok_or_else(|| SweepError::Construction("edge has no 3D curve".into()))?;
    let [u0, u1, _, _] = target_fg.ub;
    let u_period = if (u1 - u0 - 2.0 * std::f64::consts::PI).abs() < 1e-6 {
        Some(2.0 * std::f64::consts::PI)
    } else {
        None
    };

    let mut n = 32usize;
    let target_tol = 1e-6 * scale;
    let f_fwd = Face::from_shape_unchecked(target_fg.face.as_shape().oriented(Orientation::Forward));
    let bld = Builder;
    for _ in 0..5 {
        let ts: Vec<f64> = (0..=n)
            .map(|i| t0 + (t1 - t0) * i as f64 / n as f64)
            .collect();
        let mut uvs: Vec<[f64; 2]> = Vec::with_capacity(n + 1);
        for &t in &ts {
            let p = from_pnt(&c3.value(t).map_err(cons("3D edge eval"))?.transformed(tr));
            let (mut uv, d) = project_on_face(target_fg, p)
                .ok_or_else(|| SweepError::Construction("project edge on cap face".into()))?;
            if d > 1e-3 * scale {
                return Err(SweepError::Accuracy(
                    "projected characteristic edge lies off end-cap face".into(),
                ));
            }
            if let Some(per) = u_period {
                if let Some(&prev) = uvs.last() {
                    while uv[0] - prev[0] > 0.5 * per {
                        uv[0] -= per;
                    }
                    while uv[0] - prev[0] < -0.5 * per {
                        uv[0] += per;
                    }
                }
            }
            uvs.push(uv);
        }
        if let Some(per) = u_period {
            let umin = uvs.iter().map(|q| q[0]).fold(f64::INFINITY, f64::min);
            let umax = uvs.iter().map(|q| q[0]).fold(f64::NEG_INFINITY, f64::max);
            let shift = if umax < u0 + 1e-6 {
                per
            } else if umin > u1 - 1e-6 {
                -per
            } else if umin < u0 - 1e-6 && umax + per <= u1 + 1e-6 {
                per
            } else {
                0.0
            };
            if shift != 0.0 {
                for q in &mut uvs {
                    q[0] += shift;
                }
            }
        }
        let r = Interpolator::<2>::with_parameters(&uvs, &ts, false, 1e-15)
            .ok()
            .and_then(|mut it| {
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| SweepError::Construction("projected 2D pcurve".into()))?;
        let c2 = BSplineCurve2d::new(
            r.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
            r.knots.clone(),
            r.mults.clone(),
            r.degree,
            false,
        )
        .map_err(cons("projected 2D pcurve"))?;
        let mut err = 0.0f64;
        for i in 0..n {
            let tm = 0.5 * (ts[i] + ts[i + 1]);
            let p3 = from_pnt(&c3.value(tm).map_err(cons("3D edge eval"))?.transformed(tr));
            let q2 = c2.value(tm).map_err(cons("2D pcurve eval"))?;
            let q3 = target_fg.point(q2.x(), q2.y());
            err = err.max(norm(sub(p3, q3)));
        }
        if err <= target_tol || n >= 256 {
            let etol = (2.0 * err).max(1e-7 * scale);
            *tol = (*tol).max(etol);
            let hc2: HCurve2d = Arc::new(Curve2d::BSpline(c2));
            bld.update_edge_pcurve_face(&e_fwd, Some(hc2), &f_fwd, etol)
                .map_err(cons("attach pcurve"))?;
            bld.range_face(&e_fwd, &f_fwd, t0, t1)
                .map_err(cons("attach pcurve range"))?;
            return Ok(());
        }
        n *= 2;
    }
    Ok(())
}

/// Build the swallowtail self-intersection edge parameterized by `tau = t_R - t_L`, which is
/// C-infinity analytic all the way into the fold apex `(u_crit, t_min)` (whereas 3D arc length
/// has a `sqrt(s)` singularity in `t_L, t_R` at the apex).
#[allow(clippy::too_many_arguments)]
fn build_swallow_edge(
    tl_a: &Tool,
    tl_b: &Tool,
    c: &SSCurve,
    scale: f64,
    v_snap: f64,
    verts: &mut Vec<(V3, Vertex)>,
    cuts_a: &mut [Vec<(f64, Vertex)>],
    cuts_b: &mut [Vec<(f64, Vertex)>],
) -> Result<CutEdge> {
    let ga = &tl_a.faces[0];
    let gb = &tl_b.faces[0];
    let y0 = c.nodes[0];
    let y1 = *c.nodes.last().unwrap();
    let p0 = ga.point(y0[0], y0[1]);
    let p1 = ga.point(y1[0], y1[1]);
    let mut etol = 1e-7 * scale;
    let v0 = get_or_make_vertex(verts, p0, v_snap, &mut etol);
    let v1 = get_or_make_vertex(verts, p1, v_snap, &mut etol);
    let _ = snap_vertex_to_face_boundary(tl_a, &v0, [y0[0], y0[1]], v_snap, cuts_a, &mut etol);
    let _ = snap_vertex_to_face_boundary(tl_b, &v0, [y0[2], y0[3]], v_snap, cuts_b, &mut etol);
    let _ = snap_vertex_to_face_boundary(tl_a, &v1, [y1[0], y1[1]], v_snap, cuts_a, &mut etol);
    let _ = snap_vertex_to_face_boundary(tl_b, &v1, [y1[2], y1[3]], v_snap, cuts_b, &mut etol);

    let tol = 1e-7 * scale;
    // Resample uniformly in tau = t_R - t_L by continuation from y1 (away from the apex) down to
    // tau = 0, so every point is an exact root of S_L == S_R on the unfolded wings.
    let tau_max = (y1[3] - y1[1]).max(1e-12);
    let mut n_seg = 16usize;
    let mut fitted = None;
    for _round in 0..5 {
        let mut pts: Vec<Y4> = vec![[0.0; 4]; n_seg + 1];
        pts[0] = y0;
        pts[n_seg] = y1;
        let mut ok_all = true;
        for k in (1..n_seg).rev() {
            let tk = tau_max * k as f64 / n_seg as f64;
            let guess = if k + 2 <= n_seg {
                [
                    2.0 * pts[k + 1][0] - pts[k + 2][0],
                    2.0 * pts[k + 1][1] - pts[k + 2][1],
                    2.0 * pts[k + 1][2] - pts[k + 2][2],
                    2.0 * pts[k + 1][3] - pts[k + 2][3],
                ]
            } else {
                let w = k as f64 / n_seg as f64;
                let w2 = w * w;
                [
                    y0[0] + w2 * (y1[0] - y0[0]),
                    y0[1] + w * (y1[1] - y0[1]),
                    y0[2] + w2 * (y1[2] - y0[2]),
                    y0[3] + w * (y1[3] - y0[3]),
                ]
            };
            let extra = |y: Y4| ((y[3] - y[1]) - tk, [0.0, -1.0, 0.0, 1.0]);
            if let Some(yk) = correct_ss(ga, gb, guess, &extra, 1e-13 * scale) {
                pts[k] = yk;
            } else {
                ok_all = false;
                break;
            }
        }
        if !ok_all {
            n_seg *= 2;
            continue;
        }
        let tau: Vec<f64> = (0..=n_seg)
            .map(|k| tau_max * k as f64 / n_seg as f64)
            .collect();
        let len = tau_max;
        let p3: Vec<V3> = pts.iter().map(|y| ga.point(y[0], y[1])).collect();
        let uva: Vec<[f64; 2]> = pts.iter().map(|y| [y[0], y[1]]).collect();
        let uvb: Vec<[f64; 2]> = pts.iter().map(|y| [y[2], y[3]]).collect();
        // Exact tangents at tau = 0 (apex: du/dtau = 0, dp/dtau = 0) and tau = tau_max.
        let (_, j1, _, au1, av1) = eval_ss(ga, gb, y1);
        let n1 = null4(&j1);
        let nd = n1[3] - n1[1];
        let (end_a, end_b, end_3) = if nd.abs() > 1e-18 {
            let s1 = 1.0 / nd;
            let ea = [n1[0] * s1, n1[1] * s1];
            let eb = [n1[2] * s1, n1[3] * s1];
            let e3 = add(mul(au1, ea[0]), mul(av1, ea[1]));
            (Some(ea), Some(eb), Some(e3))
        } else {
            (None, None, None)
        };
        let dt_a0 = (pts[1][1] - pts[0][1]) / tau[1];
        let dt_b0 = (pts[1][3] - pts[0][3]) / tau[1];
        let r3 = Interpolator::<3>::with_parameters(&p3, &tau, false, 1e-15)
            .ok()
            .and_then(|mut it| {
                if let Some(e3) = end_3 {
                    let _ = it.load_ends([0.0; 3], e3, false);
                }
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| SweepError::Construction("3D swallowtail spline".into()))?;
        let ra = Interpolator::<2>::with_parameters(&uva, &tau, false, 1e-15)
            .ok()
            .and_then(|mut it| {
                if let Some(ea) = end_a {
                    let _ = it.load_ends([0.0, dt_a0], ea, false);
                }
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| SweepError::Construction("2D swallowtail spline L".into()))?;
        let rb = Interpolator::<2>::with_parameters(&uvb, &tau, false, 1e-15)
            .ok()
            .and_then(|mut it| {
                if let Some(eb) = end_b {
                    let _ = it.load_ends([0.0, dt_b0], eb, false);
                }
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| SweepError::Construction("2D swallowtail spline R".into()))?;
        let c3 = occt_geom::BSplineCurve::new(
            r3.poles.iter().map(|p| pnt(*p)).collect(),
            r3.knots.clone(),
            r3.mults.clone(),
            r3.degree,
            false,
        )
        .map_err(cons("swallowtail 3D curve"))?;
        let c2_a = BSplineCurve2d::new(
            ra.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
            ra.knots.clone(),
            ra.mults.clone(),
            ra.degree,
            false,
        )
        .map_err(cons("swallowtail pcurve L"))?;
        let c2_b = BSplineCurve2d::new(
            rb.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
            rb.knots.clone(),
            rb.mults.clone(),
            rb.degree,
            false,
        )
        .map_err(cons("swallowtail pcurve R"))?;
        let mut err = 0.0f64;
        for k in 0..n_seg {
            let tm = 0.5 * (tau[k] + tau[k + 1]);
            let q3 = from_pnt(&c3.value(tm).map_err(cons("swallowtail 3D"))?);
            let q2a = c2_a.value(tm).map_err(cons("swallowtail 2D L"))?;
            let q2b = c2_b.value(tm).map_err(cons("swallowtail 2D R"))?;
            let qa = ga.point(q2a.x(), q2a.y());
            let qb = gb.point(q2b.x(), q2b.y());
            let e = norm(sub(q3, qa)).max(norm(sub(q3, qb)));
            err = err.max(e);
        }
        if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
            eprintln!("  fit_swallow: n_seg={n_seg} err={err:.2e} tol={tol:.2e}");
        }
        if err.is_finite() && err <= tol {
            fitted = Some((c3, c2_a, c2_b, len, err));
            break;
        }
        n_seg *= 2;
    }
    let (c3, c2_a, c2_b, len, err) = fitted.ok_or_else(|| {
        SweepError::Accuracy("could not fit swallowtail intersection curve within tolerance".into())
    })?;
    etol = etol.max(2.0 * err);
    let hc3: HCurve = Arc::new(Curve::BSpline(c3));
    let hc2a: HCurve2d = Arc::new(Curve2d::BSpline(c2_a));
    let hc2b: HCurve2d = Arc::new(Curve2d::BSpline(c2_b));
    let me = occt_brepbuilder::MakeEdge::curve_vertices_params(&hc3, &v0, &v1, 0.0, len)
        .map_err(cons("swallowtail edge"))?;
    let e = me.edge().map_err(cons("swallowtail edge"))?.clone();
    let bld = Builder;
    bld.update_edge_tol(&e, etol)
        .map_err(cons("swallowtail edge tol"))?;
    let fa_fwd = Face::from_shape_unchecked(ga.face.as_shape().oriented(Orientation::Forward));
    let fb_fwd = Face::from_shape_unchecked(gb.face.as_shape().oriented(Orientation::Forward));
    bld.update_edge_pcurve_face(&e, Some(hc2a), &fa_fwd, etol)
        .map_err(cons("swallowtail pcurve L"))?;
    bld.range_face(&e, &fa_fwd, 0.0, len)
        .map_err(cons("swallowtail pcurve L"))?;
    bld.update_edge_pcurve_face(&e, Some(hc2b), &fb_fwd, etol)
        .map_err(cons("swallowtail pcurve R"))?;
    bld.range_face(&e, &fb_fwd, 0.0, len)
        .map_err(cons("swallowtail pcurve R"))?;
    Ok(CutEdge {
        edge: e,
        p1,
        tol: etol,
    })
}

/// Build an edge from a traced `SSCurve` between `tl_a` (face 0) and `tl_b` (face 0), snapping
/// endpoints to `verts` and pinning pcurve endpoints to any boundary edges of `tl_a` / `tl_b`.
#[allow(clippy::too_many_arguments)]
fn build_ss_edge(
    tl_a: &Tool,
    tl_b: &Tool,
    c: &SSCurve,
    scale: f64,
    v_snap: f64,
    verts: &mut Vec<(V3, Vertex)>,
    cuts_a: &mut [Vec<(f64, Vertex)>],
    cuts_b: &mut [Vec<(f64, Vertex)>],
) -> Result<CutEdge> {
    let ga = &tl_a.faces[0];
    let gb = &tl_b.faces[0];
    let y0 = c.nodes[0];
    let y1 = *c.nodes.last().unwrap();
    let p0 = ga.point(y0[0], y0[1]);
    let p1 = ga.point(y1[0], y1[1]);
    let mut etol = 1e-7 * scale;
    let v0 = get_or_make_vertex(verts, p0, v_snap, &mut etol);
    let v1 = if c.closed {
        v0.clone()
    } else {
        get_or_make_vertex(verts, p1, v_snap, &mut etol)
    };
    let uva0 = snap_vertex_to_face_boundary(tl_a, &v0, [y0[0], y0[1]], v_snap, cuts_a, &mut etol);
    let uvb0 = snap_vertex_to_face_boundary(tl_b, &v0, [y0[2], y0[3]], v_snap, cuts_b, &mut etol);
    let uva1 = snap_vertex_to_face_boundary(tl_a, &v1, [y1[0], y1[1]], v_snap, cuts_a, &mut etol);
    let uvb1 = snap_vertex_to_face_boundary(tl_b, &v1, [y1[2], y1[3]], v_snap, cuts_b, &mut etol);
    let fit = fit_ss(ga, gb, c, scale, [uva0, uva1], [uvb0, uvb1])?;
    etol = etol.max(2.0 * fit.err);

    let hc3: HCurve = Arc::new(Curve::BSpline(fit.c3));
    let hc2a: HCurve2d = Arc::new(Curve2d::BSpline(fit.c2_a));
    let hc2b: HCurve2d = Arc::new(Curve2d::BSpline(fit.c2_b));
    let me = occt_brepbuilder::MakeEdge::curve_vertices_params(&hc3, &v0, &v1, 0.0, fit.len)
        .map_err(cons("fold intersection edge"))?;
    let e = me.edge().map_err(cons("fold intersection edge"))?.clone();
    let bld = Builder;
    bld.update_edge_tol(&e, etol)
        .map_err(cons("fold edge tol"))?;
    let fa_fwd = Face::from_shape_unchecked(ga.face.as_shape().oriented(Orientation::Forward));
    let fb_fwd = Face::from_shape_unchecked(gb.face.as_shape().oriented(Orientation::Forward));
    bld.update_edge_pcurve_face(&e, Some(hc2a), &fa_fwd, etol)
        .map_err(cons("fold pcurve A"))?;
    bld.range_face(&e, &fa_fwd, 0.0, fit.len)
        .map_err(cons("fold pcurve A"))?;
    bld.update_edge_pcurve_face(&e, Some(hc2b), &fb_fwd, etol)
        .map_err(cons("fold pcurve B"))?;
    bld.range_face(&e, &fb_fwd, 0.0, fit.len)
        .map_err(cons("fold pcurve B"))?;
    Ok(CutEdge {
        edge: e,
        p1,
        tol: etol,
    })
}

/// Extract the boundary edge of `face` lying along constant parameter `t_const` (within `tol_t`),
/// if any, returning it along with its endpoints.
fn edges_at_t(face: &Face, t_const: f64, tol_t: f64) -> Vec<Edge> {
    let f_fwd = Face::from_shape_unchecked(face.as_shape().oriented(Orientation::Forward));
    let mut out = Vec::new();
    let mut ex = Explorer::find(f_fwd.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        let (pc_opt, pf, pl, _) = bt::curve_on_surface(&e, &f_fwd);
        if let Some(c2) = pc_opt {
            let mut ok = true;
            for k in 0..=4 {
                let s = pf + (pl - pf) * k as f64 / 4.0;
                if let Ok(uv) = c2.value(s) {
                    if (uv.y() - t_const).abs() > tol_t {
                        ok = false;
                        break;
                    }
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                out.push(e);
            }
        }
        ex.next();
    }
    out
}

/// Sweep a single non-self-crossing motion interval `[t0, t1]`, trimming any folding inner sheets
/// along exact swallowtail self-intersections and end-pose intersections.
pub(crate) fn sweep_folding_piece(
    tool: &Shape,
    tl: &Tool,
    motion: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    tool_volume: f64,
) -> Result<Shape> {
    let raw: RawCell<'_> = fit_raw_cell(tl, motion, t0, t1)?;
    let any_fold = raw.facing.iter().any(|&(lo, hi)| lo < -FOLD && hi > FOLD);
    if !any_fold {
        return raw.finish_unfolded(t0, t1, tool_volume);
    }

    let debug = std::env::var_os("OCCT_SWEEP_DEBUG").is_some();
    let scale = tl.scale;
    let dt = t1 - t0;
    let v_snap = 1e-4 * scale;

    // World-space start and end tool poses.
    let k0 = tool.moved(&Location::new(&raw.start_pose().trsf()));
    let k1 = tool.moved(&Location::new(&raw.end_pose().trsf()));
    let tl0 = Tool::new(&k0)?;
    let tl1 = Tool::new(&k1)?;
    let mut cls0 = SolidClassifier::new(&k0).map_err(cons("classifier K0"))?;
    let mut cls1 = SolidClassifier::new(&k1).map_err(cons("classifier K1"))?;

    // Shared vertex pool across all trimmed sheets and end caps.
    let mut verts: Vec<(V3, Vertex)> = Vec::new();
    for sh in [&k0, &k1] {
        let mut vx = Explorer::find(sh, ShapeEnum::Vertex);
        while vx.more() {
            let v = Vertex::from_shape_unchecked(vx.current().clone());
            let p = from_pnt(&bt::pnt(&v));
            if !verts.iter().any(|(_, ev)| ev.as_shape().is_same(v.as_shape())) {
                verts.push((p, v));
            }
            vx.next();
        }
    }

    // Per-end (0 = start K0, 1 = end K1) per-face: cut edges on K_end's face `fi` (C_hit curves)
    // and kept sheet boundary edges touching `t = t0` or `t = t1` on `fi`.
    let n_faces = tl.faces.len();
    let mut cap_hits: [Vec<Vec<Edge>>; 2] = [vec![Vec::new(); n_faces], vec![Vec::new(); n_faces]];
    let mut cap_char_edges: [Vec<Vec<Edge>>; 2] =
        [vec![Vec::new(); n_faces], vec![Vec::new(); n_faces]];
    type FaceEdgeCuts = Vec<Vec<(f64, Vertex)>>;
    let mut cap_cuts_bdy: [Vec<FaceEdgeCuts>; 2] = [
        tl0.faces
            .iter()
            .map(|fg| {
                let tf = Tool::new(fg.face.as_shape()).unwrap();
                vec![Vec::new(); tf.edges.len()]
            })
            .collect(),
        tl1.faces
            .iter()
            .map(|fg| {
                let tf = Tool::new(fg.face.as_shape()).unwrap();
                vec![Vec::new(); tf.edges.len()]
            })
            .collect(),
    ];
    let tl_k_faces: [Vec<Tool>; 2] = [
        tl0.faces
            .iter()
            .map(|fg| Tool::new(fg.face.as_shape()))
            .collect::<Result<_>>()?,
        tl1.faces
            .iter()
            .map(|fg| Tool::new(fg.face.as_shape()))
            .collect::<Result<_>>()?,
    ];

    let mut curved_faces: Vec<Shape> = Vec::new();
    let mut max_tol = raw.tol().max(2.0 * raw.worst());

    // Process every fitted envelope sheet.
    for (k, surf) in raw.surfaces().iter().enumerate() {
        let fi_opt = raw.sheet_face_idx(k);
        let (flo, fhi) = raw.facing[k];
        if !(flo < -FOLD && fhi > FOLD) {
            let f = sheet_face_range(surf, t0, t1)?;
            if let Some(fi) = fi_opt {
                for e in edges_at_t(&f, t0, 1e-6 * dt) {
                    cap_char_edges[0][fi].push(e);
                }
                for e in edges_at_t(&f, t1, 1e-6 * dt) {
                    cap_char_edges[1][fi].push(e);
                }
            }
            curved_faces.push(f.as_shape().clone());
            continue;
        }

        let fi = fi_opt.ok_or_else(|| {
            SweepError::Envelope("a silhouette-edge sheet folds back through itself".into())
        })?;

        // Scan sheet_progress on a 33 x 65 grid to locate t_min and classify partial vs full fold.
        let (nu, nt) = (32usize, 64usize);
        let mut min_prog = f64::INFINITY;
        let mut t_min_coarse = 0.5 * (t0 + t1);
        for j in 0..=nt {
            let t = t0 + dt * j as f64 / nt as f64;
            for i in 0..=nu {
                let u = i as f64 / nu as f64;
                let p = sheet_progress(surf, motion, u, t);
                if p < min_prog {
                    min_prog = p;
                    t_min_coarse = t;
                }
            }
        }
        // Refine t_min by golden section minimizing min_u sheet_progress(u, t).
        let min_u_prog = |t: f64| -> f64 {
            (0..=nu)
                .map(|i| sheet_progress(surf, motion, i as f64 / nu as f64, t))
                .fold(f64::INFINITY, f64::min)
        };
        let mut ga = (t_min_coarse - dt / nt as f64).max(t0);
        let mut gb = (t_min_coarse + dt / nt as f64).min(t1);
        let phi = 0.5 * (5.0f64.sqrt() - 1.0);
        let mut c1 = gb - phi * (gb - ga);
        let mut c2 = ga + phi * (gb - ga);
        let mut f1 = min_u_prog(c1);
        let mut f2 = min_u_prog(c2);
        for _ in 0..45 {
            if f1 < f2 {
                gb = c2;
                c2 = c1;
                f2 = f1;
                c1 = gb - phi * (gb - ga);
                f1 = min_u_prog(c1);
            } else {
                ga = c1;
                c1 = c2;
                f1 = f2;
                c2 = ga + phi * (gb - ga);
                f2 = min_u_prog(c2);
            }
        }
        let mut t_min = 0.5 * (ga + gb);
        let prog_at_tmin: Vec<f64> = (0..=nu)
            .map(|i| sheet_progress(surf, motion, i as f64 / nu as f64, t_min))
            .collect();
        let min_at_tmin = prog_at_tmin.iter().copied().fold(f64::INFINITY, f64::min);
        let max_at_tmin = prog_at_tmin
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);

        if debug {
            eprintln!(
                "fold: sheet {k} (face {fi}) t_min={t_min:.6} prog@tmin=[{min_at_tmin:.4}, {max_at_tmin:.4}] prog@t0=[{:.4},{:.4}] prog@t1=[{:.4},{:.4}]",
                sheet_progress(surf, motion, 0.0, t0),
                sheet_progress(surf, motion, 1.0, t0),
                sheet_progress(surf, motion, 0.0, t1),
                sheet_progress(surf, motion, 1.0, t1),
            );
        }

        if max_at_tmin <= 1e-4 {
            // Wholly folded across u at t_min (e.g., inner cylinder sheet).
            let p_t0 = (0..=nu)
                .map(|i| sheet_progress(surf, motion, i as f64 / nu as f64, t0))
                .fold(f64::INFINITY, f64::min);
            let p_t1 = (0..=nu)
                .map(|i| sheet_progress(surf, motion, i as f64 / nu as f64, t1))
                .fold(f64::INFINITY, f64::min);
            if p_t0 <= 0.0 && p_t1 <= 0.0 {
                // Wholly reversed on [t0, t1]: buried inside K0 U K1, drop it.
                continue;
            }
            if p_t0 > 0.0 && p_t1 <= 0.0 {
                // Unfolded from t0 until entering K1.
                let f_sh = sheet_face_range(surf, t0, t1)?;
                let (tl_sh, _) = face_edge_list(&f_sh);
                let mut cuts_sh = vec![Vec::new(); tl_sh.edges.len()];
                let seed = find_sheet_cap_seed(
                    &tl_sh.faces[0],
                    &tl_k_faces[1][fi].faces[0],
                    &mut cls1,
                    surf,
                    motion,
                    t0,
                    t1,
                    scale,
                )?;
                let c_hit = trace_ss_guarded(
                    &tl_sh.faces[0],
                    &tl_k_faces[1][fi].faces[0],
                    0,
                    fi,
                    seed,
                    scale,
                    &|uv| sheet_progress(surf, motion, uv[0], uv[1]) > 0.0,
                    &|_| true,
                )?
                .ok_or_else(|| SweepError::Envelope("could not trace fold-to-end-cap curve".into()))?;
                if debug {
                    eprintln!(
                        "  sheet {k} x K1 F{fi}: {} nodes, len {:.4}",
                        c_hit.nodes.len(),
                        c_hit.total_len()
                    );
                }
                let ce = build_ss_edge(
                    &tl_sh,
                    &tl_k_faces[1][fi],
                    &c_hit,
                    scale,
                    v_snap,
                    &mut verts,
                    &mut cuts_sh,
                    &mut cap_cuts_bdy[1][fi],
                )?;
                max_tol = max_tol.max(ce.tol);
                cap_hits[1][fi].push(ce.edge.clone());
                let subs = split_face_with_cuts(&tl_sh, &cuts_sh, &[ce.edge], scale)?;
                let kept = pick_sheet_subface(
                    &subs,
                    surf,
                    motion,
                    &mut cls0,
                    &mut cls1,
                    scale,
                    Some((t0, true)),
                )?;
                for e in edges_at_t(&kept, t0, 1e-6 * dt) {
                    cap_char_edges[0][fi].push(e);
                }
                curved_faces.push(kept.as_shape().clone());
            } else if p_t1 > 0.0 && p_t0 <= 0.0 {
                // Unfolded from t1 backward until entering K0.
                let f_sh = sheet_face_range(surf, t0, t1)?;
                let (tl_sh, _) = face_edge_list(&f_sh);
                let mut cuts_sh = vec![Vec::new(); tl_sh.edges.len()];
                let seed = find_sheet_cap_seed(
                    &tl_sh.faces[0],
                    &tl_k_faces[0][fi].faces[0],
                    &mut cls0,
                    surf,
                    motion,
                    t0,
                    t1,
                    scale,
                )?;
                let c_hit = trace_ss_guarded(
                    &tl_sh.faces[0],
                    &tl_k_faces[0][fi].faces[0],
                    0,
                    fi,
                    seed,
                    scale,
                    &|uv| sheet_progress(surf, motion, uv[0], uv[1]) > 0.0,
                    &|_| true,
                )?
                .ok_or_else(|| SweepError::Envelope("could not trace fold-to-start-cap curve".into()))?;
                if debug {
                    eprintln!(
                        "  sheet {k} x K0 F{fi}: {} nodes, len {:.4}",
                        c_hit.nodes.len(),
                        c_hit.total_len()
                    );
                }
                let ce = build_ss_edge(
                    &tl_sh,
                    &tl_k_faces[0][fi],
                    &c_hit,
                    scale,
                    v_snap,
                    &mut verts,
                    &mut cuts_sh,
                    &mut cap_cuts_bdy[0][fi],
                )?;
                max_tol = max_tol.max(ce.tol);
                cap_hits[0][fi].push(ce.edge.clone());
                let subs = split_face_with_cuts(&tl_sh, &cuts_sh, &[ce.edge], scale)?;
                let kept = pick_sheet_subface(
                    &subs,
                    surf,
                    motion,
                    &mut cls0,
                    &mut cls1,
                    scale,
                    Some((t1, false)),
                )?;
                for e in edges_at_t(&kept, t1, 1e-6 * dt) {
                    cap_char_edges[1][fi].push(e);
                }
                curved_faces.push(kept.as_shape().clone());
            } else {
                return Err(SweepError::Envelope(
                    "a wholly-folding sheet is unfolded at both ends; not handled yet".into(),
                ));
            }
            continue;
        }

        // Partially folded across u at t_min (e.g., inner torus sheet):
        // Alternately refine (u_crit, t_min) on the fitted B-spline surface itself so (u_crit, t_min)
        // is the exact swallowtail apex where prog(u_crit, t_min) == 0 and d(prog)/dt == 0.
        let fold_up = sheet_progress(surf, motion, 1.0, t_min) < 0.0;
        for _ in 0..3 {
            let (mut ua, mut ub) = if fold_up { (0.0, 1.0) } else { (1.0, 0.0) };
            for _ in 0..60 {
                let um = 0.5 * (ua + ub);
                if sheet_progress(surf, motion, um, t_min) > 0.0 {
                    ua = um;
                } else {
                    ub = um;
                }
            }
            let u_tmp = 0.5 * (ua + ub);
            let mut ta = (t_min - 0.02 * dt).max(t0);
            let mut tb = (t_min + 0.02 * dt).min(t1);
            let mut x1 = tb - phi * (tb - ta);
            let mut x2 = ta + phi * (tb - ta);
            let mut v1 = sheet_progress(surf, motion, u_tmp, x1);
            let mut v2 = sheet_progress(surf, motion, u_tmp, x2);
            for _ in 0..50 {
                if v1 < v2 {
                    tb = x2;
                    x2 = x1;
                    v2 = v1;
                    x1 = tb - phi * (tb - ta);
                    v1 = sheet_progress(surf, motion, u_tmp, x1);
                } else {
                    ta = x1;
                    x1 = x2;
                    v1 = v2;
                    x2 = ta + phi * (tb - ta);
                    v2 = sheet_progress(surf, motion, u_tmp, x2);
                }
            }
            t_min = 0.5 * (ta + tb);
        }
        // Final u_crit at refined t_min
        let (mut ua, mut ub) = if fold_up { (0.0, 1.0) } else { (1.0, 0.0) };
        for _ in 0..60 {
            let um = 0.5 * (ua + ub);
            if sheet_progress(surf, motion, um, t_min) > 0.0 {
                ua = um;
            } else {
                ub = um;
            }
        }
        let u_crit = 0.5 * (ua + ub);
        let f_l = sheet_face_range(surf, t0, t_min)?;
        let f_r = sheet_face_range(surf, t_min, t1)?;
        let (tl_l, _) = face_edge_list(&f_l);
        let (tl_r, _) = face_edge_list(&f_r);
        let mut cuts_l = vec![Vec::new(); tl_l.edges.len()];
        let mut cuts_r = vec![Vec::new(); tl_r.edges.len()];
        let mut inner_l: Vec<Edge> = Vec::new();
        let mut inner_r: Vec<Edge> = Vec::new();

        // Seed C_swallow = S_L ∩ S_R just past u_crit into the folded side.
        let seed_sw = find_swallow_seed(
            &tl_l.faces[0],
            &tl_r.faces[0],
            surf,
            motion,
            u_crit,
            fold_up,
            t0,
            t_min,
            t1,
            scale,
        )?;
        let t_eps = 1e-6 * dt;
        let mut c_sw = trace_ss_guarded(
            &tl_l.faces[0],
            &tl_r.faces[0],
            0,
            0,
            seed_sw,
            scale,
            &|uv| uv[1] < t_min - t_eps && sheet_progress(surf, motion, uv[0], uv[1]) > 0.0,
            &|uv| uv[1] > t_min + t_eps && sheet_progress(surf, motion, uv[0], uv[1]) > 0.0,
        )?
        .ok_or_else(|| SweepError::Envelope("could not trace swallowtail self-intersection".into()))?;

        // Orient c_sw so node 0 is the apex end (nearest to (u_crit, t_min)) and snap node 0 to exact apex.
        let apex: Y4 = [u_crit, t_min, u_crit, t_min];
        let p_apex = tl_l.faces[0].point(u_crit, t_min);
        let d_start = norm(sub(
            tl_l.faces[0].point(c_sw.nodes[0][0], c_sw.nodes[0][1]),
            p_apex,
        ));
        let d_end = norm(sub(
            tl_l.faces[0].point(c_sw.nodes.last().unwrap()[0], c_sw.nodes.last().unwrap()[1]),
            p_apex,
        ));
        if d_end < d_start {
            c_sw.nodes.reverse();
        }
        // Replace or prepend exact apex node
        if norm(sub(
            tl_l.faces[0].point(c_sw.nodes[0][0], c_sw.nodes[0][1]),
            p_apex,
        )) <= 1e-7 * scale
        {
            c_sw.nodes[0] = apex;
        } else {
            c_sw.nodes.insert(0, apex);
        }
        // Recompute arc_len
        c_sw.arc_len = vec![0.0];
        for w in c_sw.nodes.windows(2) {
            let d = norm(sub(
                tl_l.faces[0].point(w[0][0], w[0][1]),
                tl_l.faces[0].point(w[1][0], w[1][1]),
            ));
            c_sw.arc_len.push(*c_sw.arc_len.last().unwrap() + d);
        }

        let y_top = *c_sw.nodes.last().unwrap();
        if debug {
            eprintln!(
                "  sheet {k} swallowtail: {} nodes, len {:.5}, u_crit={u_crit:.6} y_top={y_top:?}",
                c_sw.nodes.len(),
                c_sw.total_len()
            );
        }
        let ce_sw = build_swallow_edge(
            &tl_l,
            &tl_r,
            &c_sw,
            scale,
            v_snap,
            &mut verts,
            &mut cuts_l,
            &mut cuts_r,
        )?;
        max_tol = max_tol.max(ce_sw.tol);
        inner_l.push(ce_sw.edge.clone());
        inner_r.push(ce_sw.edge.clone());

        // Check if C_swallow ended on t_R = t1 (hits K1) or t_L = t0 (hits K0).
        let hit_k1 = (y_top[3] - t1).abs() <= 1e-4 * dt;
        let hit_k0 = (y_top[1] - t0).abs() <= 1e-4 * dt;
        if hit_k1 {
            // S_L meets K1's face `fi` from y_top ([u_L, t_L]) up to the folded u boundary.
            let p_join = ce_sw.p1;
            let (uv_k1_join, _) = project_on_face(&tl_k_faces[1][fi].faces[0], p_join)
                .ok_or_else(|| SweepError::Construction("project swallowtail join on K1".into()))?;
            let u_join = y_top[0];
            let seed_hit = find_sheet_cap_seed_u(
                &tl_l.faces[0],
                &tl_k_faces[1][fi].faces[0],
                &mut cls1,
                surf,
                motion,
                t0,
                t_min,
                u_join,
                if fold_up { 1.0 } else { 0.0 },
                scale,
            )?;
            let mut c_hit = trace_ss_guarded(
                &tl_l.faces[0],
                &tl_k_faces[1][fi].faces[0],
                0,
                fi,
                seed_hit,
                scale,
                &|uv| {
                    let u_ok = if fold_up {
                        uv[0] >= u_join - 1e-6
                    } else {
                        uv[0] <= u_join + 1e-6
                    };
                    u_ok && sheet_progress(surf, motion, uv[0], uv[1]) > 0.0
                },
                &|_| true,
            )?
            .ok_or_else(|| SweepError::Envelope("could not trace partial-fold C_hit on K1".into()))?;
            // Orient c_hit so node 0 is at p_join, and snap node 0 to exact [u_L, t_L, uv_k1_join].
            let d0 = norm(sub(
                tl_l.faces[0].point(c_hit.nodes[0][0], c_hit.nodes[0][1]),
                p_join,
            ));
            let d1 = norm(sub(
                tl_l.faces[0].point(
                    c_hit.nodes.last().unwrap()[0],
                    c_hit.nodes.last().unwrap()[1],
                ),
                p_join,
            ));
            if d1 < d0 {
                c_hit.nodes.reverse();
            }
            let exact_join: Y4 = [y_top[0], y_top[1], uv_k1_join[0], uv_k1_join[1]];
            if norm(sub(
                tl_l.faces[0].point(c_hit.nodes[0][0], c_hit.nodes[0][1]),
                p_join,
            )) <= 1e-4 * scale
            {
                c_hit.nodes[0] = exact_join;
            } else {
                c_hit.nodes.insert(0, exact_join);
            }
            c_hit.arc_len = vec![0.0];
            for w in c_hit.nodes.windows(2) {
                let d = norm(sub(
                    tl_l.faces[0].point(w[0][0], w[0][1]),
                    tl_l.faces[0].point(w[1][0], w[1][1]),
                ));
                c_hit.arc_len.push(*c_hit.arc_len.last().unwrap() + d);
            }
            if debug {
                eprintln!(
                    "  sheet {k} L x K1 F{fi}: {} nodes, len {:.5}",
                    c_hit.nodes.len(),
                    c_hit.total_len()
                );
            }
            let ce_hit = build_ss_edge(
                &tl_l,
                &tl_k_faces[1][fi],
                &c_hit,
                scale,
                v_snap,
                &mut verts,
                &mut cuts_l,
                &mut cap_cuts_bdy[1][fi],
            )?;
            max_tol = max_tol.max(ce_hit.tol);
            inner_l.push(ce_hit.edge.clone());
            cap_hits[1][fi].push(ce_hit.edge);
        } else if hit_k0 {
            // Mirror: S_R meets K0's face `fi` from y_top ([u_R, t_R]) up to the folded u boundary.
            let p_join = ce_sw.p1;
            let (uv_k0_join, _) = project_on_face(&tl_k_faces[0][fi].faces[0], p_join)
                .ok_or_else(|| SweepError::Construction("project swallowtail join on K0".into()))?;
            let u_join = y_top[2];
            let seed_hit = find_sheet_cap_seed_u(
                &tl_r.faces[0],
                &tl_k_faces[0][fi].faces[0],
                &mut cls0,
                surf,
                motion,
                t_min,
                t1,
                u_join,
                if fold_up { 1.0 } else { 0.0 },
                scale,
            )?;
            let mut c_hit = trace_ss_guarded(
                &tl_r.faces[0],
                &tl_k_faces[0][fi].faces[0],
                0,
                fi,
                seed_hit,
                scale,
                &|uv| {
                    let u_ok = if fold_up {
                        uv[0] >= u_join - 1e-6
                    } else {
                        uv[0] <= u_join + 1e-6
                    };
                    u_ok && sheet_progress(surf, motion, uv[0], uv[1]) > 0.0
                },
                &|_| true,
            )?
            .ok_or_else(|| SweepError::Envelope("could not trace partial-fold C_hit on K0".into()))?;
            let d0 = norm(sub(
                tl_r.faces[0].point(c_hit.nodes[0][0], c_hit.nodes[0][1]),
                p_join,
            ));
            let d1 = norm(sub(
                tl_r.faces[0].point(
                    c_hit.nodes.last().unwrap()[0],
                    c_hit.nodes.last().unwrap()[1],
                ),
                p_join,
            ));
            if d1 < d0 {
                c_hit.nodes.reverse();
            }
            let exact_join: Y4 = [y_top[2], y_top[3], uv_k0_join[0], uv_k0_join[1]];
            if norm(sub(
                tl_r.faces[0].point(c_hit.nodes[0][0], c_hit.nodes[0][1]),
                p_join,
            )) <= 1e-4 * scale
            {
                c_hit.nodes[0] = exact_join;
            } else {
                c_hit.nodes.insert(0, exact_join);
            }
            c_hit.arc_len = vec![0.0];
            for w in c_hit.nodes.windows(2) {
                let d = norm(sub(
                    tl_r.faces[0].point(w[0][0], w[0][1]),
                    tl_r.faces[0].point(w[1][0], w[1][1]),
                ));
                c_hit.arc_len.push(*c_hit.arc_len.last().unwrap() + d);
            }
            if debug {
                eprintln!(
                    "  sheet {k} R x K0 F{fi}: {} nodes, len {:.5}",
                    c_hit.nodes.len(),
                    c_hit.total_len()
                );
            }
            let ce_hit = build_ss_edge(
                &tl_r,
                &tl_k_faces[0][fi],
                &c_hit,
                scale,
                v_snap,
                &mut verts,
                &mut cuts_r,
                &mut cap_cuts_bdy[0][fi],
            )?;
            max_tol = max_tol.max(ce_hit.tol);
            inner_r.push(ce_hit.edge.clone());
            cap_hits[0][fi].push(ce_hit.edge);
        }

        // Split S_L and S_R and keep their unfolded, exterior sub-faces.
        let subs_l = split_face_with_cuts(&tl_l, &cuts_l, &inner_l, scale)?;
        let subs_r = split_face_with_cuts(&tl_r, &cuts_r, &inner_r, scale)?;
        let kept_l = pick_sheet_subface(&subs_l, surf, motion, &mut cls0, &mut cls1, scale, None)?;
        let kept_r = pick_sheet_subface(&subs_r, surf, motion, &mut cls0, &mut cls1, scale, None)?;

        for e in edges_at_t(&kept_l, t0, 1e-6 * dt) {
            cap_char_edges[0][fi].push(e);
        }
        for e in edges_at_t(&kept_r, t1, 1e-6 * dt) {
            cap_char_edges[1][fi].push(e);
        }
        curved_faces.push(kept_l.as_shape().clone());
        curved_faces.push(kept_r.as_shape().clone());
    }

    // Build start (end = 0) and end (end = 1) caps.
    for end in 0..2 {
        let (default_caps, cap_tol) = raw.caps_at(end == 0)?;
        max_tol = max_tol.max(cap_tol);
        let t_end = if end == 0 { t0 } else { t1 };
        let sign_dir = if end == 0 { -1.0 } else { 1.0 };
        for fi in 0..n_faces {
            if cap_hits[end][fi].is_empty() {
                for (f, ffi) in &default_caps {
                    if *ffi == fi {
                        curved_faces.push(f.clone());
                    }
                }
                continue;
            }
            // Rebuild K_end's face `fi` using its boundary edges + kept characteristic edges at
            // `t_end` + its `C_hit` edges.
            let tf = &tl_k_faces[end][fi];
            let fg = &tf.faces[0];
            let mut inner_edges: Vec<Edge> = cap_hits[end][fi].clone();
            for ch_e in &cap_char_edges[end][fi] {
                let mut e_fwd = ch_e.clone();
                e_fwd.set_orientation(Orientation::Forward);
                let (c3_opt, loc, ta, tb) = bt::curve(&e_fwd);
                let c3 = c3_opt
                    .ok_or_else(|| SweepError::Construction("char edge has no 3D curve".into()))?;
                let tr = loc.transformation();
                let c3_world: HCurve = if loc.is_identity() {
                    c3
                } else {
                    Arc::new(c3.transformed(tr).map_err(cons("transform char curve"))?)
                };
                let va_p = from_pnt(&bt::pnt(&first_vertex(&e_fwd, false)));
                let vb_p = from_pnt(&bt::pnt(&last_vertex(&e_fwd, false)));
                let va = get_or_make_vertex(&mut verts, va_p, v_snap, &mut max_tol);
                let vb = get_or_make_vertex(&mut verts, vb_p, v_snap, &mut max_tol);
                let _ = snap_vertex_to_face_boundary(
                    tf,
                    &va,
                    [0.0, 0.0],
                    v_snap,
                    &mut cap_cuts_bdy[end][fi],
                    &mut max_tol,
                );
                let _ = snap_vertex_to_face_boundary(
                    tf,
                    &vb,
                    [0.0, 0.0],
                    v_snap,
                    &mut cap_cuts_bdy[end][fi],
                    &mut max_tol,
                );
                let e_cap = occt_brepbuilder::MakeEdge::curve_vertices_params(
                    &c3_world, &va, &vb, ta, tb,
                )
                .map_err(cons("cap char edge"))?
                .edge()
                .map_err(cons("cap char edge"))?
                .clone();
                attach_projected_pcurve(&e_cap, fg, scale, &mut max_tol)?;
                inner_edges.push(e_cap);
            }
            let subs = split_face_with_cuts(tf, &cap_cuts_bdy[end][fi], &inner_edges, scale)?;
            let mut kept_any = false;
            for sf in subs {
                let uvs = subface_interior_uvs(&sf)?;
                let mut score = 0.0f64;
                let mut cnt = 0usize;
                for uv in &uvs {
                    let p = fg.point(uv[0], uv[1]);
                    let n = unit(fg.normal(uv[0], uv[1]));
                    let v = motion.point_d1(p, t_end);
                    let vn = norm(v);
                    if vn > 1e-12 {
                        score += sign_dir * dot(n, v) / vn;
                        cnt += 1;
                    }
                }
                if cnt > 0 {
                    let avg = score / cnt as f64;
                    if debug {
                        let area = occt_gprop::surface_properties_eps(sf.as_shape(), 1e-6, false)
                            .map(|r| r.0.mass())
                            .unwrap_or(0.0);
                        eprintln!("  cap end={end} F{fi} subface area={area:.4} score={avg:+.4}");
                    }
                    if avg > 0.0 {
                        curved_faces.push(sf.as_shape().clone());
                        kept_any = true;
                    }
                }
            }
            if !kept_any {
                return Err(SweepError::Construction(format!(
                    "could not pick end-cap subface for F{fi}"
                )));
            }
        }
    }

    // Reconstruct flat/kept faces from free boundary edges, sew, validate, and verify tool containment.
    if raw.has_kept() {
        let (kept, kt) = raw.kept_faces(&curved_faces, (10.0 * max_tol).max(1e-6 * scale))?;
        curved_faces.extend(kept);
        max_tol = max_tol.max(kt);
    }
    let solid = crate::envelope::sew_solid(&curved_faces, max_tol, scale)?;
    crate::tolerance::honest(&solid)?;
    crate::valid::check(&solid, "a trimmed folding sweep piece")?;
    raw.check_contains_tool(&solid)?;
    Ok(solid)
}

/// Pick the unique unfolded, exterior sub-face from splitting a folding sheet.
fn pick_sheet_subface(
    subs: &[Face],
    surf: &BSplineSurface,
    motion: &dyn RigidMotion,
    cls0: &mut SolidClassifier,
    cls1: &mut SolidClassifier,
    scale: f64,
    prefer_t: Option<(f64, bool)>,
) -> Result<Face> {
    let mut best: Option<(f64, Face)> = None;
    for sf in subs {
        let uvs = subface_interior_uvs(sf)?;
        if uvs.is_empty() {
            continue;
        }
        let mut n_unfold_out = 0usize;
        let mut n_bad = 0usize;
        for uv in &uvs {
            let prog = sheet_progress(surf, motion, uv[0], uv[1]);
            if prog <= 0.0 {
                n_bad += 1;
                continue;
            }
            let Ok(p) = surf.d0(uv[0], uv[1]) else {
                continue;
            };
            cls0.perform(&p, 1e-6 * scale).map_err(cons("cls0"))?;
            cls1.perform(&p, 1e-6 * scale).map_err(cons("cls1"))?;
            if cls0.state() == State::Out && cls1.state() == State::Out {
                n_unfold_out += 1;
            } else if cls0.state() == State::In || cls1.state() == State::In {
                n_bad += 1;
            }
        }
        let mut score = n_unfold_out as f64 - 10.0 * n_bad as f64;
        if let Some((t_pref, _)) = prefer_t {
            let avg_t = uvs.iter().map(|uv| uv[1]).sum::<f64>() / uvs.len() as f64;
            score -= 0.01 * (avg_t - t_pref).abs();
        }
        if n_unfold_out > 0 && best.as_ref().is_none_or(|b| score > b.0) {
            best = Some((score, sf.clone()));
        }
    }
    best.map(|b| b.1).ok_or_else(|| {
        SweepError::Construction("could not identify the unfolded sub-face of a folding sheet".into())
    })
}

/// Find a seed `Y4` where an unfolded sheet `fg_sh` crosses an end-cap face `fg_cap`.
#[allow(clippy::too_many_arguments)]
fn find_sheet_cap_seed(
    fg_sh: &FaceGeom,
    fg_cap: &FaceGeom,
    cls_cap: &mut SolidClassifier,
    surf: &BSplineSurface,
    motion: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    scale: f64,
) -> Result<Y4> {
    find_sheet_cap_seed_u(fg_sh, fg_cap, cls_cap, surf, motion, t0, t1, 0.0, 1.0, scale)
}

#[allow(clippy::too_many_arguments)]
fn find_sheet_cap_seed_u(
    fg_sh: &FaceGeom,
    fg_cap: &FaceGeom,
    cls_cap: &mut SolidClassifier,
    surf: &BSplineSurface,
    motion: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    u_a: f64,
    u_b: f64,
    scale: f64,
) -> Result<Y4> {
    let u_lo = u_a.min(u_b);
    let u_hi = u_a.max(u_b);
    let u_mids = [
        u_lo + 0.5 * (u_hi - u_lo),
        u_lo + 0.3 * (u_hi - u_lo),
        u_lo + 0.7 * (u_hi - u_lo),
        u_lo + 0.15 * (u_hi - u_lo),
        u_lo + 0.85 * (u_hi - u_lo),
    ];
    let nt = 64usize;
    for &u in &u_mids {
        let mut prev: Option<(f64, State)> = None;
        for j in 0..=nt {
            let t = t0 + (t1 - t0) * j as f64 / nt as f64;
            if sheet_progress(surf, motion, u, t) <= 0.0 {
                prev = None;
                continue;
            }
            let p = fg_sh.point(u, t);
            cls_cap
                .perform(&pnt(p), 1e-7 * scale)
                .map_err(cons("cap classifier"))?;
            let st = cls_cap.state();
            if let Some((pt, pst)) = prev {
                if matches!(pst, State::In | State::Out)
                    && matches!(st, State::In | State::Out)
                    && pst != st
                {
                    // Bisect in t to the crossing
                    let (mut a, mut b) = (pt, t);
                    for _ in 0..32 {
                        let m = 0.5 * (a + b);
                        let pm = fg_sh.point(u, m);
                        cls_cap
                            .perform(&pnt(pm), 1e-8 * scale)
                            .map_err(cons("cap classifier"))?;
                        if cls_cap.state() == pst {
                            a = m;
                        } else {
                            b = m;
                        }
                    }
                    let tm = 0.5 * (a + b);
                    let pm = fg_sh.point(u, tm);
                    if let Some((uv_c, d)) = project_on_face(fg_cap, pm) {
                        if d < 1e-2 * scale {
                            return Ok([u, tm, uv_c[0], uv_c[1]]);
                        }
                    }
                }
            }
            prev = Some((t, st));
        }
    }
    Err(SweepError::Envelope(
        "could not seed the intersection between a folding sheet and an end cap".into(),
    ))
}

/// Find a seed `Y4` for the swallowtail self-intersection `S_L(u_L, t_L) == S_R(u_R, t_R)` just
/// past `u_crit` into the folded side, with both wings strictly unfolded (`sheet_progress > 0`).
#[allow(clippy::too_many_arguments)]
fn find_swallow_seed(
    fg_l: &FaceGeom,
    fg_r: &FaceGeom,
    surf: &BSplineSurface,
    motion: &dyn RigidMotion,
    u_crit: f64,
    fold_up: bool,
    t0: f64,
    t_min: f64,
    t1: f64,
    scale: f64,
) -> Result<Y4> {
    let dir = if fold_up { 1.0 } else { -1.0 };
    let max_du = if fold_up { 1.0 - u_crit } else { u_crit };
    let dt = t1 - t0;
    for frac in [0.05, 0.02, 0.1, 0.2, 0.01, 0.35] {
        let u_s = u_crit + dir * frac * max_du;
        // Find cusp times t_cl < t_min and t_cr > t_min where sheet_progress(u_s, t) == 0.
        let mut t_cl = t0;
        let mut found_l = false;
        let ns = 48usize;
        for i in 1..=ns {
            let t = t_min - (t_min - t0) * i as f64 / ns as f64;
            if sheet_progress(surf, motion, u_s, t) > 0.0 {
                // bisect between previous (<=0) and t (>0)
                let (mut hi, mut lo) = (t_min - (t_min - t0) * (i - 1) as f64 / ns as f64, t);
                for _ in 0..30 {
                    let m = 0.5 * (lo + hi);
                    if sheet_progress(surf, motion, u_s, m) > 0.0 {
                        lo = m;
                    } else {
                        hi = m;
                    }
                }
                t_cl = lo;
                found_l = true;
                break;
            }
        }
        let mut t_cr = t1;
        let mut found_r = false;
        for i in 1..=ns {
            let t = t_min + (t1 - t_min) * i as f64 / ns as f64;
            if sheet_progress(surf, motion, u_s, t) > 0.0 {
                let (mut lo, mut hi) = (t_min + (t1 - t_min) * (i - 1) as f64 / ns as f64, t);
                for _ in 0..30 {
                    let m = 0.5 * (lo + hi);
                    if sheet_progress(surf, motion, u_s, m) > 0.0 {
                        hi = m;
                    } else {
                        lo = m;
                    }
                }
                t_cr = hi;
                found_r = true;
                break;
            }
        }
        if !found_l || !found_r {
            continue;
        }
        // Scan a 24 x 24 grid on [t0, t_cl] x [t_cr, t1] for closest pair at u = u_s.
        let ng = 24usize;
        let mut best = (f64::INFINITY, t_cl, t_cr);
        let l_span = (t_cl - t0).min(0.25 * dt);
        let r_span = (t1 - t_cr).min(0.25 * dt);
        for i in 0..=ng {
            let tl = t_cl - l_span * i as f64 / ng as f64;
            let pl = fg_l.point(u_s, tl);
            for j in 0..=ng {
                let tr = t_cr + r_span * j as f64 / ng as f64;
                let pr = fg_r.point(u_s, tr);
                let d = norm(sub(pl, pr));
                if d < best.0 {
                    best = (d, tl, tr);
                }
            }
        }
        // Polish with 4D Newton fixing u_L = u_s.
        let y0: Y4 = [u_s, best.1, u_s, best.2];
        let hold_u = |y: Y4| (y[0] - u_s, [1.0, 0.0, 0.0, 0.0]);
        if let Some(y) = correct_ss(fg_l, fg_r, y0, &hold_u, 1e-11 * scale) {
            if y[1] < t_min - 1e-6 * dt
                && y[3] > t_min + 1e-6 * dt
                && y[1] >= t0
                && y[3] <= t1
                && sheet_progress(surf, motion, y[0], y[1]) > 0.0
                && sheet_progress(surf, motion, y[2], y[3]) > 0.0
            {
                let (_, j, _, _, _) = eval_ss(fg_l, fg_r, y);
                let n = null4(&j);
                if n.iter().map(|x| x * x).sum::<f64>() > 1e-24 {
                    return Ok(y);
                }
            }
        }
    }
    Err(SweepError::Envelope(
        "could not seed the swallowtail self-intersection of a folding sheet".into(),
    ))
}

/// Determine a clean slicing direction orthogonal to a planar motion (or the motion's rotation
/// axis / perpendicular to its path plane) for certifying unions via [`crate::slice`].
fn pick_slice_dir(tl: &Tool, m: &dyn RigidMotion, t0: f64, t1: f64) -> V3 {
    // 1. If the motion rotates about a fixed direction, use that.
    let mut best_w = [0.0; 3];
    let mut best_wn = 0.0;
    for k in 0..16 {
        let t = t0 + (t1 - t0) * (k as f64 + 0.5) / 16.0;
        let w = m.twist(t).w;
        let wn = norm(w);
        if wn > best_wn {
            best_wn = wn;
            best_w = w;
        }
    }
    if best_wn > 1e-10 {
        return unit(best_w);
    }
    // 2. For a planar translation, use the plane normal from v(t) x a(t).
    let p0 = tl.samples(2).first().copied().unwrap_or([0.0; 3]);
    let mut best_n = [0.0, 0.0, 1.0];
    let mut best_nn = 0.0;
    for k in 0..16 {
        let t = t0 + (t1 - t0) * (k as f64 + 0.5) / 16.0;
        let q = m.pose(t).apply(p0);
        let v = m.point_d1(q, t);
        let a = m.point_d2(q, t);
        let n = cross(v, a);
        let nn = norm(n);
        if nn > best_nn {
            best_nn = nn;
            best_n = n;
        }
    }
    if best_nn > 1e-12 {
        return unit(best_n);
    }
    [0.0, 0.0, 1.0]
}

/// Unite two valid closed swept pieces `a` and `b`, certifying the result independently against
/// slice quadrature ([`crate::slice::union_by_slices`]) to `< 1e-6` relative.
fn unite_and_certify(a: &Shape, b: &Shape, slice_dir: V3) -> Result<Shape> {
    let debug = std::env::var_os("OCCT_SWEEP_DEBUG").is_some();
    let va = occt_gprop::volume_properties_eps(a, 1e-9, false, false)
        .map_err(cons("piece volume"))?
        .0
        .mass()
        .abs();
    let vb = occt_gprop::volume_properties_eps(b, 1e-9, false, false)
        .map_err(cons("piece volume"))?
        .0
        .mass()
        .abs();
    let target = 1e-7 * (va + vb);
    let sv = crate::slice::union_by_slices(a, b, slice_dir, target)?;
    if (sv.own[0] - va).abs() > 1e-6 * va || (sv.own[1] - vb).abs() > 1e-6 * vb {
        return Err(SweepError::Accuracy(format!(
            "slice self-check disagreed with piece volumes ({:.9}, {:.9} vs {va:.9}, {vb:.9})",
            sv.own[0], sv.own[1]
        )));
    }
    // Try standard BOP Fuse first; certify against independent slice quadrature.
    let mut op = occt_bop::Fuse::new(a.clone(), b.clone());
    op.build();
    if op.is_done() && !op.has_errors() {
        let out = op.shape().clone();
        if crate::tolerance::honest(&out).is_ok()
            && crate::valid::check(&out, "the union of swept pieces").is_ok()
        {
            let vu = occt_gprop::volume_properties_eps(&out, 1e-9, false, false)
                .map_err(cons("union volume"))?
                .0
                .mass()
                .abs();
            if debug {
                eprintln!(
                    "fold unite (Fuse): solid vol {vu:.9} vs slices {:.9} ({:.2e}), slice err {:.2e}",
                    sv.union,
                    (vu - sv.union).abs() / sv.union,
                    sv.error
                );
            }
            if (vu - sv.union).abs() <= 1e-6 * sv.union {
                return Ok(out);
            }
        }
    }
    // Fallback: unite by face selection (already certifies against slice quadrature).
    union_cells(a, b, slice_dir)
}

/// Split a smooth self-crossing or folding motion `[t0, t1]` into non-self-crossing pieces,
/// sweep each piece (trimming any folds), unite them, and certify every union by slices.
pub(crate) fn sweep_split_and_unite(
    tool: &Shape,
    tl: &Tool,
    motion: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    tool_volume: f64,
) -> Result<Option<Shape>> {
    let splits = find_self_crossing_splits(tl, motion, t0, t1);
    let mut knots = vec![t0];
    knots.extend(splits);
    knots.push(t1);

    let mut pieces = Vec::with_capacity(knots.len() - 1);
    for w in knots.windows(2) {
        let p = sweep_folding_piece(tool, tl, motion, w[0], w[1], tool_volume)?;
        pieces.push(p);
    }
    if pieces.len() == 1 {
        return Ok(Some(pieces.pop().unwrap()));
    }
    let slice_dir = pick_slice_dir(tl, motion, t0, t1);
    let mut acc = pieces.remove(0);
    for p in pieces {
        acc = unite_and_certify(&acc, &p, slice_dir)?;
    }
    Ok(Some(acc))
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_geom::BezierCurve;
    use occt_gp::{Ax2, Dir, Pnt};
    use occt_motion::{PathMotion, PathOrientation};
    use occt_prim::api::{MakeBox, MakeOneAxis};

    fn bull_nose_mill(r_outer: f64, r_fillet: f64) -> Shape {
        let c = Pnt::new(0.0, 0.0, -1.5);
        let drum = MakeOneAxis::cylinder_axes(
            Ax2::from_pnt_dir(c, Dir::new(0.0, 0.0, 1.0).unwrap()),
            r_outer,
            6.5,
        )
        .solid()
        .unwrap()
        .into_shape();
        let mut rim = Vec::new();
        let mut ex = Explorer::find(&drum, ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            let (c3, loc, t0, t1) = bt::curve(&e);
            if let Some(curve) = c3 {
                let m = curve
                    .value(0.5 * (t0 + t1))
                    .unwrap()
                    .transformed(loc.transformation());
                if (m.z() - c.z()).abs() < 1e-6
                    && (m.x().hypot(m.y()) - r_outer).abs() < 1e-6
                    && !rim.iter().any(|r: &Edge| r.as_shape().is_same(e.as_shape()))
                {
                    rim.push(e);
                }
            }
            ex.next();
        }
        assert_eq!(rim.len(), 1);
        let mut f = occt_fillet::MakeFillet::new(drum);
        f.add_radius(r_fillet, &rim[0]);
        f.build();
        f.shape().unwrap().clone()
    }

    #[test]
    fn bull_nose_looping_spline_sweep_and_cut() {
        let poles: Vec<Pnt> = [(0.0, 0.0), (30.0, 20.0), (-10.0, 20.0), (20.0, 0.0)]
            .iter()
            .map(|&(x, y)| Pnt::new(x, y, 0.0))
            .collect();
        let curve: HCurve = Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()));
        let motion = PathMotion::new(curve, PathOrientation::Fixed);
        let mill = bull_nose_mill(2.0, 0.5);
        let block = MakeBox::from_corners(
            &Pnt::new(-10.0, -10.0, -8.0),
            &Pnt::new(30.0, 25.0, 0.0),
        )
        .solid()
        .unwrap()
        .into_shape();

        let t = std::time::Instant::now();
        let cut = crate::sweep_cut_general(&block, &mill, &motion, 0.0, 1.0)
            .unwrap_or_else(|e| panic!("{e}"));
        let v = occt_gprop::volume_properties_eps(&cut, 1e-9, false, false)
            .unwrap()
            .0
            .mass();
        let a = occt_gprop::surface_properties_eps(&cut, 1e-9, false)
            .unwrap()
            .0
            .mass();
        eprintln!(
            "bull_nose_looping_spline_sweep_and_cut: vol={v:.9} area={a:.9} in {:.2} s",
            t.elapsed().as_secs_f64()
        );
        assert!(crate::valid::check(&cut, "cut looping block").is_ok());
        assert!((v - 10956.986450650).abs() < 1e-3);
        assert!((a - 4101.937167067).abs() < 1e-3);
    }

    #[test]
    fn bull_nose_looping_spline_unfolded_and_varied() {
        // 1. Smaller mill (r = 1.4 < min_rho = 1.792): pure self-crossing, no folding.
        let poles1: Vec<Pnt> = [(0.0, 0.0), (30.0, 20.0), (-10.0, 20.0), (20.0, 0.0)]
            .iter()
            .map(|&(x, y)| Pnt::new(x, y, 0.0))
            .collect();
        let curve1: HCurve = Arc::new(Curve::Bezier(BezierCurve::new(poles1).unwrap()));
        let m1 = PathMotion::new(curve1, PathOrientation::Fixed);
        let mill1 = bull_nose_mill(1.4, 0.3);
        let s1 = crate::sweep_solid_general(&mill1, &m1, 0.0, 1.0)
            .unwrap_or_else(|e| panic!("unfolded loop: {e}"));
        assert!(crate::valid::check(&s1, "unfolded loop sweep").is_ok());

        // 2. Varied folding loop (r = 2.1, fillet = 0.55 on 1.1x curve).
        let poles2: Vec<Pnt> = [(0.0, 0.0), (33.0, 22.0), (-11.0, 22.0), (22.0, 0.0)]
            .iter()
            .map(|&(x, y)| Pnt::new(x, y, 0.0))
            .collect();
        let curve2: HCurve = Arc::new(Curve::Bezier(BezierCurve::new(poles2).unwrap()));
        let m2 = PathMotion::new(curve2, PathOrientation::Fixed);
        let mill2 = bull_nose_mill(2.1, 0.55);
        let s2 = crate::sweep_solid_general(&mill2, &m2, 0.0, 1.0)
            .unwrap_or_else(|e| panic!("varied folding loop: {e}"));
        assert!(crate::valid::check(&s2, "varied folding loop sweep").is_ok());
    }
}
