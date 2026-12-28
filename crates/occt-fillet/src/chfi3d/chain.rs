// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Tangent-chain propagation for fillets and chamfers (OCCT `ChFiDS_Spine` / `ChFi3d_Builder::Add`).

use std::f64::consts::PI;

use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{GeomCurve, GeomSurface, Surface};
use occt_gp::{Pnt, Pnt2d, Vec3};
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{
    top_exp, Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, Orientation, Shape, ShapeEnum,
    Vertex,
};

use crate::chfi3d::solid_builder::{ChamferEdgeSpec, FilletEdgeSpec, RadiusLaw};
use crate::error::{Error, Result};

/// Default tangent-chain kink limit (5 degrees = π/36 rad).
pub(crate) const DEFAULT_CHAIN_ANGLE: f64 = PI / 36.0;
/// Strict tangency limit for non-circular (conic / G2) blend sections.
pub(crate) const STRICT_CHAIN_ANGLE: f64 = 1e-3;

/// Without the edges that have one face on both sides, as the seam of a cylinder: there is nothing to round
/// or bevel, and OCCT's `ChFi3d_Builder` makes no contour of them. If there are no others they are kept.
pub(crate) fn without_seams<S>(shape: &Shape, specs: Vec<S>, edge: impl Fn(&S) -> &Edge) -> Vec<S> {
    let mut faces = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(shape, ShapeEnum::Edge, ShapeEnum::Face, &mut faces);
    let seam = |e: &Edge| match faces.find_index(e.as_shape()) {
        0 => false,
        i => {
            let on = faces.find_from_index(i);
            on.iter().all(|f| f.is_same(&on[0])) && to_face(&on[0]).is_ok_and(|f| brep_tool::is_closed_on_face(e, &f))
        }
    };
    let seams: Vec<bool> = specs.iter().map(|s| seam(edge(s))).collect();
    if seams.iter().all(|&s| s) {
        return specs;
    }
    specs.into_iter().zip(seams).filter(|(_, s)| !s).map(|(s, _)| s).collect()
}

fn face_outward_normal_at_edge(face: &Face, edge: &Edge, t: f64) -> Option<Vec3> {
    let (Some(surf), loc) = brep_tool::surface(face) else {
        return None;
    };
    let tr = loc.transformation();
    let flip = (face.orientation() == Orientation::Reversed) ^ tr.is_negative();
    let mut n = match surf.as_ref() {
        Surface::Plane(pln) => {
            let mut d = *pln.axis().direction();
            d.transform(tr);
            Vec3::from_dir(&d)
        }
        _ => {
            let (Some(pc), _, _, _) = brep_tool::curve_on_surface(edge, face) else {
                return None;
            };
            let uv: Pnt2d = pc.value(t).ok()?;
            let d1 = surf.d1(uv.x(), uv.y()).ok()?;
            let mut cross = d1.d1u.crossed(&d1.d1v);
            if cross.square_magnitude() <= 1e-24 {
                return None;
            }
            cross.transform(tr);
            cross.normalized().ok()?
        }
    };
    if flip {
        n.reverse();
    }
    Some(n)
}

fn edge_orientation_in_face(face: &Face, edge: &Edge) -> Option<Orientation> {
    let mut ex = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let cur = ex.current();
        if cur.is_same(edge.as_shape()) {
            return Some(cur.orientation());
        }
        ex.next();
    }
    None
}

/// Returns `Some(true)` for a convex sharp edge, `Some(false)` for a concave sharp edge,
/// or `None` if the edge is free, non-manifold, a seam, or smooth (tangential).
fn edge_convexity(edge: &Edge, faces: &[Face]) -> Option<bool> {
    if faces.len() != 2 || faces[0].as_shape().is_same(faces[1].as_shape()) {
        return None;
    }
    let (Some(c3), t0, t1) = brep_tool::curve_transformed(edge).ok()? else {
        return None;
    };
    let tm = 0.5 * (t0 + t1);
    let na = face_outward_normal_at_edge(&faces[0], edge, tm)?;
    let nb = face_outward_normal_at_edge(&faces[1], edge, tm)?;
    let cross = na.crossed(&nb);
    if cross.magnitude() < 1e-4 && na.dot(&nb) > 0.0 {
        return None;
    }
    let d1 = c3.d1(tm).ok()?;
    let mut tang = d1.d1.normalized().ok()?;
    if edge_orientation_in_face(&faces[0], edge)? == Orientation::Reversed {
        tang.reverse();
    }
    let signed = cross.dot(&tang);
    if signed.abs() < 1e-5 {
        return None;
    }
    Some(signed > 0.0)
}

/// Endpoint topology and unit tangents for an open (or closed) edge.
/// `v_start` corresponds to parameter `t0` with unit tangent `t_start` leaving `v_start` into the edge.
/// `v_end` corresponds to parameter `t1` with unit tangent `t_end` arriving at `v_end` along the edge.
fn edge_endpoints_and_tangents(edge: &Edge) -> Option<(Vertex, Vec3, Vertex, Vec3)> {
    let (mut v0, mut v1) = top_exp::vertices(edge, false);
    if v0.as_shape().is_null() || v1.as_shape().is_null() {
        return None;
    }
    let (Some(c3), t0, t1) = brep_tool::curve_transformed(edge).ok()? else {
        return None;
    };
    let p0: Pnt = c3.d0(t0).ok()?;
    let pv0 = brep_tool::pnt(&v0);
    let pv1 = brep_tool::pnt(&v1);
    if pv0.distance(&p0) > pv1.distance(&p0) {
        std::mem::swap(&mut v0, &mut v1);
    }
    let d_start = c3.d1(t0).ok()?.d1.normalized().ok()?;
    let d_end = c3.d1(t1).ok()?.d1.normalized().ok()?;
    Some((v0, d_start, v1, d_end))
}

struct ChainTopology {
    ef: IndexedDataMapOfShapeListOfShape,
    ve: IndexedDataMapOfShapeListOfShape,
}

impl ChainTopology {
    fn new(input: &Shape) -> Self {
        let mut ef = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
        let mut ve = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(input, ShapeEnum::Vertex, ShapeEnum::Edge, &mut ve);
        Self { ef, ve }
    }

    fn distinct_faces(&self, edge: &Edge) -> Vec<Face> {
        let idx = self.ef.find_index(edge.as_shape());
        if idx == 0 {
            return Vec::new();
        }
        let mut out: Vec<Face> = Vec::new();
        for s in self.ef.find_from_index(idx) {
            if let Ok(f) = to_face(s) {
                if !out.iter().any(|o| o.as_shape().is_same(f.as_shape())) {
                    out.push(f);
                }
            }
        }
        out
    }

    fn distinct_edges_at(&self, vertex: &Vertex) -> Vec<Edge> {
        let idx = self.ve.find_index(vertex.as_shape());
        if idx == 0 {
            return Vec::new();
        }
        let mut out: Vec<Edge> = Vec::new();
        for s in self.ve.find_from_index(idx) {
            if let Ok(e) = to_edge(s) {
                if !brep_tool::degenerated(&e)
                    && !out.iter().any(|o| o.as_shape().is_same(e.as_shape()))
                {
                    out.push(e);
                }
            }
        }
        out
    }

    /// Walk one direction from `(cur_v, t_arriving)` collecting tangent-connected edges
    /// of the same convexity `conv0`, skipping any edge in `blocked`.
    fn walk_direction(
        &self,
        mut cur_v: Vertex,
        mut t_arriving: Vec3,
        stop_v: &Vertex,
        conv0: bool,
        cos_limit: f64,
        blocked: &mut Vec<Edge>,
    ) -> (Vec<Edge>, bool) {
        let mut chain = Vec::new();
        let mut closed = false;
        loop {
            let mut best: Option<(f64, Edge, Vertex, Vec3)> = None;
            for cand in self.distinct_edges_at(&cur_v) {
                if blocked.iter().any(|b| b.as_shape().is_same(cand.as_shape())) {
                    continue;
                }
                let faces = self.distinct_faces(&cand);
                if edge_convexity(&cand, &faces) != Some(conv0) {
                    continue;
                }
                let Some((cv0, ct_start, cv1, ct_end)) = edge_endpoints_and_tangents(&cand) else {
                    continue;
                };
                if cv0.as_shape().is_same(cv1.as_shape()) {
                    continue;
                }
                let (t_out, next_v, t_arr_next) = if cv0.as_shape().is_same(cur_v.as_shape()) {
                    (ct_start, cv1, ct_end)
                } else if cv1.as_shape().is_same(cur_v.as_shape()) {
                    (ct_end.reversed(), cv0, ct_start.reversed())
                } else {
                    continue;
                };
                let c = t_arriving.dot(&t_out);
                if c >= cos_limit && best.as_ref().is_none_or(|(bc, _, _, _)| c > *bc) {
                    best = Some((c, cand, next_v, t_arr_next));
                }
            }
            let Some((_, next_e, next_v, t_arr_next)) = best else {
                break;
            };
            blocked.push(next_e.clone());
            chain.push(next_e);
            if next_v.as_shape().is_same(stop_v.as_shape()) {
                closed = true;
                break;
            }
            cur_v = next_v;
            t_arriving = t_arr_next;
        }
        (chain, closed)
    }

    /// Expand a single seed edge into its full tangent chain `(edges_in_order, is_closed)`.
    fn expand_seed(
        &self,
        seed: &Edge,
        max_angle: f64,
        blocked: &mut Vec<Edge>,
    ) -> (Vec<Edge>, bool) {
        let Some((v_start, t_start, v_end, t_end)) = edge_endpoints_and_tangents(seed) else {
            return (vec![seed.clone()], false);
        };
        if v_start.as_shape().is_same(v_end.as_shape()) {
            return (vec![seed.clone()], true);
        }
        let faces = self.distinct_faces(seed);
        let Some(conv0) = edge_convexity(seed, &faces) else {
            return (vec![seed.clone()], false);
        };
        let cos_limit = occt_libm::cos(max_angle) - 1e-12;

        let (fwd, closed) =
            self.walk_direction(v_end.clone(), t_end, &v_start, conv0, cos_limit, blocked);
        if closed {
            let mut out = Vec::with_capacity(1 + fwd.len());
            out.push(seed.clone());
            out.extend(fwd);
            return (out, true);
        }
        let (mut bwd, closed_bwd) = self.walk_direction(
            v_start,
            t_start.reversed(),
            &v_end,
            conv0,
            cos_limit,
            blocked,
        );
        bwd.reverse();
        let mut out = Vec::with_capacity(bwd.len() + 1 + fwd.len());
        out.extend(bwd);
        out.push(seed.clone());
        out.extend(fwd);
        (out, closed_bwd)
    }

    /// Propagate a chamfer's `ref_face` across a chain of consecutive edges.
    fn propagate_ref_face(&self, edges: &[Edge], seed_idx: usize, seed_face: &Face) -> Vec<Face> {
        let mut out: Vec<Option<Face>> = vec![None; edges.len()];
        out[seed_idx] = Some(seed_face.clone());

        let step_face = |cur_e: &Edge, cur_f: &Face, next_e: &Edge| -> Face {
            let next_faces = self.distinct_faces(next_e);
            if next_faces.is_empty() {
                return cur_f.clone();
            }
            if let Some(same) = next_faces
                .iter()
                .find(|f| f.as_shape().is_same(cur_f.as_shape()))
            {
                return same.clone();
            }
            // Pick the adjacent face whose outward normal at the shared vertex best matches cur_f's.
            let (Some((v0, _, v1, _)), Some((nv0, _, nv1, _))) = (
                edge_endpoints_and_tangents(cur_e),
                edge_endpoints_and_tangents(next_e),
            ) else {
                return next_faces[0].clone();
            };
            let (_, t0, t1) = brep_tool::curve_transformed(cur_e)
                .ok()
                .unwrap_or((None, 0.0, 1.0));
            let (_, nt0, nt1) = brep_tool::curve_transformed(next_e)
                .ok()
                .unwrap_or((None, 0.0, 1.0));
            let (cur_t, next_t) = if v1.as_shape().is_same(nv0.as_shape()) {
                (t1, nt0)
            } else if v1.as_shape().is_same(nv1.as_shape()) {
                (t1, nt1)
            } else if v0.as_shape().is_same(nv0.as_shape()) {
                (t0, nt0)
            } else {
                (t0, nt1)
            };
            let Some(n_cur) = face_outward_normal_at_edge(cur_f, cur_e, cur_t) else {
                return next_faces[0].clone();
            };
            next_faces
                .iter()
                .max_by(|a, b| {
                    let da = face_outward_normal_at_edge(a, next_e, next_t)
                        .map(|n| n.dot(&n_cur))
                        .unwrap_or(-2.0);
                    let db = face_outward_normal_at_edge(b, next_e, next_t)
                        .map(|n| n.dot(&n_cur))
                        .unwrap_or(-2.0);
                    da.total_cmp(&db)
                })
                .cloned()
                .unwrap_or_else(|| next_faces[0].clone())
        };

        for i in (seed_idx + 1)..edges.len() {
            let prev_f = out[i - 1].as_ref().unwrap();
            out[i] = Some(step_face(&edges[i - 1], prev_f, &edges[i]));
        }
        for i in (0..seed_idx).rev() {
            let next_f = out[i + 1].as_ref().unwrap();
            out[i] = Some(step_face(&edges[i + 1], next_f, &edges[i]));
        }
        out.into_iter().map(|f| f.unwrap()).collect()
    }
}

/// Expand each fillet edge spec along its tangent chain.
pub(crate) fn expand_fillet_chains(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<Vec<FilletEdgeSpec>> {
    let topo = ChainTopology::new(input);
    // Block all explicitly named edges up front so a seed's chain never steals another spec's edge.
    let mut blocked: Vec<Edge> = specs.iter().map(|s| s.edge.clone()).collect();
    let mut out: Vec<FilletEdgeSpec> = Vec::with_capacity(specs.len());

    for sp in specs {
        let max_angle = if sp.section.is_some() {
            STRICT_CHAIN_ANGLE
        } else {
            DEFAULT_CHAIN_ANGLE
        };
        let (chain, is_closed) = topo.expand_seed(&sp.edge, max_angle, &mut blocked);
        if sp.variable && (sp.r1 - sp.r2).abs() > 1e-12 {
            if is_closed && sp.law == RadiusLaw::Linear {
                return Err(Error::Domain(
                    "linear variable-radius fillet on a closed chain requires equal end radii",
                ));
            }
            // For an open linear variable-radius chain of 2+ tangent edges (e.g., an intersection
            // curve split across a seam/midpoint), distribute [r1, r2] linearly by arc length!
            if !is_closed && chain.len() >= 2 && sp.law == RadiusLaw::Linear {
                let edge_len = |e: &Edge| -> f64 {
                    let Ok((Some(c3), t0, t1)) = brep_tool::curve_transformed(e) else {
                        return 1.0;
                    };
                    let n = 32usize;
                    let mut len = 0.0;
                    let Ok(mut prev) = c3.d0(t0) else { return 1.0 };
                    for i in 1..=n {
                        let t = t0 + (t1 - t0) * (i as f64 / n as f64);
                        if let Ok(cur) = c3.d0(t) {
                            len += prev.distance(&cur);
                            prev = cur;
                        }
                    }
                    len.max(1e-6)
                };
                // Determine each edge's walk orientation along `chain[0] -> ... -> chain[m-1]`.
                let endpoints: Vec<Option<(Vertex, Vertex)>> = chain
                    .iter()
                    .map(|e| edge_endpoints_and_tangents(e).map(|(v0, _, v1, _)| (v0, v1)))
                    .collect();
                if endpoints.iter().all(|ep| ep.is_some()) {
                    let mut rev_flags = vec![false; chain.len()];
                    let (a0, a1) = endpoints[0].as_ref().unwrap();
                    let (b0, b1) = endpoints[1].as_ref().unwrap();
                    let mut cur_v = if a1.as_shape().is_same(b0.as_shape())
                        || a1.as_shape().is_same(b1.as_shape())
                    {
                        rev_flags[0] = false;
                        a1.clone()
                    } else {
                        rev_flags[0] = true;
                        a0.clone()
                    };
                    let mut ok_walk = true;
                    for k in 1..chain.len() {
                        let (e0, e1) = endpoints[k].as_ref().unwrap();
                        if e0.as_shape().is_same(cur_v.as_shape()) {
                            rev_flags[k] = false;
                            cur_v = e1.clone();
                        } else if e1.as_shape().is_same(cur_v.as_shape()) {
                            rev_flags[k] = true;
                            cur_v = e0.clone();
                        } else {
                            ok_walk = false;
                            break;
                        }
                    }
                    if ok_walk {
                        let lens: Vec<f64> = chain.iter().map(edge_len).collect();
                        let total: f64 = lens.iter().sum();
                        let mut cum = 0.0;
                        for (k, e) in chain.into_iter().enumerate() {
                            let ra = sp.r1 + (sp.r2 - sp.r1) * (cum / total);
                            cum += lens[k];
                            let rb = sp.r1 + (sp.r2 - sp.r1) * (cum / total);
                            let (r1_k, r2_k) = if rev_flags[k] { (rb, ra) } else { (ra, rb) };
                            out.push(FilletEdgeSpec {
                                edge: e,
                                r1: r1_k,
                                r2: r2_k,
                                ..sp.clone()
                            });
                        }
                        continue;
                    }
                }
            }
            // Keep single-edge variable fillet spec unchanged.
            out.push(sp.clone());
            continue;
        }
        for e in chain {
            out.push(FilletEdgeSpec {
                edge: e,
                ..sp.clone()
            });
        }
    }
    Ok(out)
}

/// Expand each chamfer edge spec along its tangent chain.
pub(crate) fn expand_chamfer_chains(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Vec<ChamferEdgeSpec> {
    let topo = ChainTopology::new(input);
    let mut blocked: Vec<Edge> = specs.iter().map(|s| s.edge.clone()).collect();
    let mut out: Vec<ChamferEdgeSpec> = Vec::with_capacity(specs.len());

    for sp in specs {
        let (chain, _) = topo.expand_seed(&sp.edge, DEFAULT_CHAIN_ANGLE, &mut blocked);
        if let Some(ref rf) = sp.ref_face {
            let seed_idx = chain
                .iter()
                .position(|e| e.as_shape().is_same(sp.edge.as_shape()))
                .unwrap_or(0);
            let faces = topo.propagate_ref_face(&chain, seed_idx, rf);
            for (e, f) in chain.into_iter().zip(faces) {
                out.push(ChamferEdgeSpec {
                    edge: e,
                    ref_face: Some(f),
                    ..sp.clone()
                });
            }
        } else {
            for e in chain {
                out.push(ChamferEdgeSpec {
                    edge: e,
                    ..sp.clone()
                });
            }
        }
    }
    out
}
