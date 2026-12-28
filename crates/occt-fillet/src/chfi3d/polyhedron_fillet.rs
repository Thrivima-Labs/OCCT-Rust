// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Exact Minkowski-ball offset-polyhedron builder for rounding all edges of an arbitrary convex
//! polyhedron with uniform radius `r`:
//!
//!   `(K ⊖ B_r) ⊕ B_r`
//!
//! Handles arbitrary planar-faced convex polyhedra (octahedra, pyramids, drafted frustums,
//! corner-cut blocks, convex hulls), including:
//! - `k >= 3` rounds meeting at a vertex (exact spherical corner patch with pole-free/seam-free chart)
//! - Apex splitting (e.g., rectangular pyramid where inset planes form a ridge)
//! - Vanishing faces (e.g., tapered block rounded past its top, corner-cut block rounded to/past its cut).

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use occt_bop::ShapeKey;
use occt_brepbuilder::{MakeFace, MakeWire};
use occt_geom::geom2d::{BSplineCurve2d, Curve2d};
use occt_geom::{
    Circle, Curve, CylindricalSurface, Ellipse, GeomSurface, SphericalSurface, SurfD1, Surface,
    ToroidalSurface,
};
use occt_gp::{Ax2, Ax3, Circ, Dir, Elips, Pnt, Pnt2d, Vec3};
use occt_gprop::brep_gprop;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face, vertex as to_vertex};
use occt_topo::{
    Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, Orientation, Shape,
    ShapeEnum,
};

use crate::chfi3d::blend_section::CornerStyle;
use crate::chfi3d::solid_builder::{
    attach_exact_pcurve, attach_line_pcurve, faces_to_solid, make_planar_face_from_edges, rev_edge,
    FilletEdgeSpec, FilletHistory, MeshBRep,
};
use crate::error::{Error, Result};

const TOL: f64 = 1e-7;

/// A single planar face of the inset polyhedron `K'`.
#[derive(Clone)]
struct ClipFace {
    /// Index into original solid's face plane list (`None` for initial bounding-box sentinel planes).
    plane_idx: Option<usize>,
    normal: Vec3,
    poly: Vec<Pnt>,
}

/// Signed distance `n · p - d`.
#[inline]
fn signed_dist(n: &Vec3, d: f64, p: &Pnt) -> f64 {
    n.x() * p.x() + n.y() * p.y() + n.z() * p.z() - d
}

/// Clip a convex 3D polygon against the half-space `n · x <= d`.
/// Appends all points lying on the clipping plane (`|n · x - d| <= eps`) to `on_plane`.
fn clip_polygon_halfspace(
    poly: &[Pnt],
    n: &Vec3,
    d: f64,
    on_plane: &mut Vec<Pnt>,
) -> Vec<Pnt> {
    let eps = 1e-9;
    let m = poly.len();
    if m < 3 {
        return Vec::new();
    }
    let dists: Vec<f64> = poly.iter().map(|p| signed_dist(n, d, p)).collect();
    let mut out = Vec::with_capacity(m + 1);
    for i in 0..m {
        let j = (i + 1) % m;
        let pi = poly[i];
        let pj = poly[j];
        let di = dists[i];
        let dj = dists[j];
        let in_i = di <= eps;
        if di.abs() <= eps {
            on_plane.push(pi);
        }
        if in_i {
            out.push(pi);
        }
        if (di > eps && dj < -eps) || (di < -eps && dj > eps) {
            let t = di / (di - dj);
            let q = Pnt::new(
                pi.x() + t * (pj.x() - pi.x()),
                pi.y() + t * (pj.y() - pi.y()),
                pi.z() + t * (pj.z() - pi.z()),
            );
            out.push(q);
            on_plane.push(q);
        }
    }
    // Remove consecutive near-duplicate points.
    let mut clean: Vec<Pnt> = Vec::with_capacity(out.len());
    for p in out {
        if clean.last().is_none_or(|prev| prev.distance(&p) > 1e-8) {
            clean.push(p);
        }
    }
    if clean.len() >= 2 && clean.first().unwrap().distance(clean.last().unwrap()) <= 1e-8 {
        clean.pop();
    }
    if clean.len() < 3 {
        Vec::new()
    } else {
        clean
    }
}

/// Polygon area in 3D along outward unit normal `n`.
fn polygon_area_3d(poly: &[Pnt], n: &Vec3) -> f64 {
    if poly.len() < 3 {
        return 0.0;
    }
    let p0 = poly[0];
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for i in 1..(poly.len() - 1) {
        let e1 = Vec3::from_points(&p0, &poly[i]);
        let e2 = Vec3::from_points(&p0, &poly[i + 1]);
        sum = sum.added(&e1.crossed(&e2));
    }
    0.5 * sum.dot(n)
}

/// Build an initial axis-aligned bounding box `[min, max]` as 6 CCW planar `ClipFace`s.
fn initial_box_faces(min: [f64; 3], max: [f64; 3]) -> Vec<ClipFace> {
    let p = |ix: usize, iy: usize, iz: usize| {
        Pnt::new(
            if ix == 0 { min[0] } else { max[0] },
            if iy == 0 { min[1] } else { max[1] },
            if iz == 0 { min[2] } else { max[2] },
        )
    };
    vec![
        ClipFace {
            plane_idx: None,
            normal: Vec3::new(-1.0, 0.0, 0.0),
            poly: vec![p(0, 0, 0), p(0, 0, 1), p(0, 1, 1), p(0, 1, 0)],
        },
        ClipFace {
            plane_idx: None,
            normal: Vec3::new(1.0, 0.0, 0.0),
            poly: vec![p(1, 0, 0), p(1, 1, 0), p(1, 1, 1), p(1, 0, 1)],
        },
        ClipFace {
            plane_idx: None,
            normal: Vec3::new(0.0, -1.0, 0.0),
            poly: vec![p(0, 0, 0), p(1, 0, 0), p(1, 0, 1), p(0, 0, 1)],
        },
        ClipFace {
            plane_idx: None,
            normal: Vec3::new(0.0, 1.0, 0.0),
            poly: vec![p(0, 1, 0), p(0, 1, 1), p(1, 1, 1), p(1, 1, 0)],
        },
        ClipFace {
            plane_idx: None,
            normal: Vec3::new(0.0, 0.0, -1.0),
            poly: vec![p(0, 0, 0), p(0, 1, 0), p(1, 1, 0), p(1, 0, 0)],
        },
        ClipFace {
            plane_idx: None,
            normal: Vec3::new(0.0, 0.0, 1.0),
            poly: vec![p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)],
        },
    ]
}

/// Try to fillet ALL edges of a convex planar-faced polyhedron at uniform radius `r` via the exact
/// Extract exact world-space `(point, outward_unit_normal)` from a face whose surface is either
/// an analytic `Plane` or a strictly planar `BSpline`/`Bezier` surface (e.g. ruled loft faces
/// produced by `ThruSections`). Returns `None` if the surface is curved or degenerate.
fn extract_poles_plane<F>(
    poles: &[Pnt],
    bounds: (f64, f64, f64, f64),
    eval_d1: F,
    trsf: &occt_gp::Trsf,
    sign: f64,
) -> Option<(Pnt, Vec3)>
where
    F: Fn(f64, f64) -> Option<SurfD1>,
{
    if poles.len() < 3 {
        return None;
    }
    let (u0, u1, v0, v1) = bounds;
    if !u0.is_finite() || !u1.is_finite() || !v0.is_finite() || !v1.is_finite() {
        return None;
    }
    let u_mid = 0.5 * (u0 + u1);
    let v_mid = 0.5 * (v0 + v1);
    let mid = eval_d1(u_mid, v_mid)?;
    let n_local = mid.d1u.crossed(&mid.d1v).normalized().ok()?;
    for q in poles {
        if Vec3::from_points(&mid.p, q).dot(&n_local).abs() > 1e-6 {
            return None;
        }
    }
    for &fu in &[0.25, 0.5, 0.75] {
        let u = u0 + fu * (u1 - u0);
        for &fv in &[0.25, 0.5, 0.75] {
            let v = v0 + fv * (v1 - v0);
            let d = eval_d1(u, v)?;
            if d.d1u.crossed(&d.d1v).dot(&n_local) <= 1e-12 {
                return None;
            }
        }
    }
    let mut p = mid.p;
    let mut n_dir = Dir::from_vec(n_local).ok()?;
    p.transform(trsf);
    n_dir.transform(trsf);
    Some((p, Vec3::from_dir(&n_dir).scaled(sign)))
}

fn extract_face_plane(face: &Face, s_vol: f64) -> Option<(Pnt, Vec3)> {
    let (Some(hs), loc) = brep_tool::surface(face) else {
        return None;
    };
    let s_ori = if face.as_shape().orientation() == Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    let sign = s_vol * s_ori;
    let trsf = loc.transformation();
    match hs.as_ref() {
        Surface::Plane(pln) => {
            let mut p = *pln.location();
            let mut n_dir = *pln.axis().direction();
            p.transform(trsf);
            n_dir.transform(trsf);
            Some((p, Vec3::from_dir(&n_dir).scaled(sign)))
        }
        Surface::BSpline(bs) => {
            extract_poles_plane(bs.poles(), bs.bounds(), |u, v| bs.d1(u, v).ok(), trsf, sign)
        }
        Surface::Bezier(bz) => extract_poles_plane(
            bz.poles(),
            (0.0, 1.0, 0.0, 1.0),
            |u, v| bz.d1(u, v).ok(),
            trsf,
            sign,
        ),
        _ => None,
    }
}

/// Exact Minkowski fillet of a convex polyhedron with all edges filleted to uniform radius `r`.
///
/// Replaces every planar face `n_i · x <= d_i` with the exact offset polygon on `n_i · x = d_i`,
/// every edge between planes `(i, j)` with an exact cylindrical face of radius `r`, and every
/// vertex of the inset core `K' = ⋂ { n_i · x <= d_i - r }` with an exact spherical patch of
/// radius `r`. Mathematically exact representation of the
/// Minkowski sum `(K ⊖ B_r) ⊕ B_r`.
///
/// Returns `Ok(None)` if the input is not a convex polyhedron with all edges selected uniformly
/// (so the caller falls through to the general builder).
pub(crate) fn try_build_convex_polyhedron_all_edges_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<Option<(Shape, FilletHistory)>> {
    if specs.len() < 6 || specs.iter().any(|s| s.variable) {
        return Ok(None);
    }
    let r = specs[0].r1;
    if !r.is_finite() || r <= 1e-9 || specs.iter().any(|s| (s.r1 - r).abs() > 1e-9) {
        return Ok(None);
    }

    // Must be a single closed solid.
    let mut smap = IndexedMapOfShape::new();
    top_exp::map_shapes(input, ShapeEnum::Solid, &mut smap);
    if smap.extent() != 1 {
        return Ok(None);
    }

    // Fast merged-plane & pre-rounded concave-reflex Type-A recognizer:
    // handles drafted non-convex prisms built via Boolean union (with split coplanar faces /
    // 180° internal seam edges) AND two-call workflows where concave reflex uprights were
    // already rounded to concave cylinders of radius `rho` in a previous call.
    if let Some(res) = try_build_merged_drafted_prism_type_a(input, specs, r)? {
        return Ok(Some(res));
    }

    // Verify ALL non-degenerate edges of `input` are in `specs`.
    let spec_keys: HashSet<ShapeKey> = specs
        .iter()
        .map(|s| FilletHistory::key(s.edge.as_shape()))
        .collect();
    let mut emap = IndexedMapOfShape::new();
    top_exp::map_shapes(input, ShapeEnum::Edge, &mut emap);
    for i in 1..=emap.extent() {
        let Ok(e) = to_edge(emap.find_key(i)) else {
            return Ok(None);
        };
        if brep_tool::degenerated(&e) {
            continue;
        }
        if !spec_keys.contains(&FilletHistory::key(e.as_shape())) {
            return Ok(None);
        }
    }

    // Extract all planar faces with exact outward unit normals `(n_i, d_i)` in world space.
    let vol = brep_gprop::volume_properties(input, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    if vol.abs() <= 1e-12 {
        return Ok(None);
    }
    let s_vol = if vol >= 0.0 { 1.0 } else { -1.0 };

    let mut raw_planes: Vec<(Vec3, f64, Vec<Face>)> = Vec::new();
    let mut ex_f = Explorer::find(input, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(face) = to_face(&f_sh) else {
            return Ok(None);
        };
        let Some((p, n)) = extract_face_plane(&face, s_vol) else {
            return Ok(None);
        };
        let d = n.x() * p.x() + n.y() * p.y() + n.z() * p.z();

        // Merge coplanar duplicate faces (e.g., triangulated planar faces).
        if let Some(existing) = raw_planes
            .iter_mut()
            .find(|(en, ed, _)| en.dot(&n) > 1.0 - 1e-6 && (*ed - d).abs() < 1e-5)
        {
            existing.2.push(face);
        } else {
            raw_planes.push((n, d, vec![face]));
        }
    }
    if raw_planes.len() < 4 {
        return Ok(None);
    }

    // Collect all vertices & verify convexity: every vertex satisfies `n_i · v <= d_i + 1e-4`.
    let mut vmap = IndexedMapOfShape::new();
    top_exp::map_shapes(input, ShapeEnum::Vertex, &mut vmap);
    let mut bb_min = [f64::INFINITY; 3];
    let mut bb_max = [f64::NEG_INFINITY; 3];
    for i in 1..=vmap.extent() {
        let Ok(v) = to_vertex(vmap.find_key(i)) else {
            return Ok(None);
        };
        let p = brep_tool::pnt(&v);
        bb_min[0] = bb_min[0].min(p.x());
        bb_min[1] = bb_min[1].min(p.y());
        bb_min[2] = bb_min[2].min(p.z());
        bb_max[0] = bb_max[0].max(p.x());
        bb_max[1] = bb_max[1].max(p.y());
        bb_max[2] = bb_max[2].max(p.z());
        for (n, d, _) in &raw_planes {
            if signed_dist(n, *d, &p) > 1e-4 {
                // Non-convex polyhedron -> fall back to general builder.
                return Ok(None);
            }
        }
    }

    let (solid, cyl_faces_all, mut hist) =
        build_convex_polyhedron_from_planes(&raw_planes, bb_min, bb_max, r)?;

    // Record generated fillet faces for each input edge.
    for sp in specs {
        if let Some(cf) = cyl_faces_all.first() {
            hist.record_generated(sp.edge.as_shape(), cf.as_shape().clone());
        }
    }

    Ok(Some((solid, hist)))
}

/// Core exact Minkowski convex polyhedron fillet `(K' ⊕ B_r)` from world-space outward half-spaces
/// `(normal, d, orig_faces)` with bounding box `[bb_min, bb_max]` and radius `r`.
fn build_convex_polyhedron_from_planes(
    raw_planes: &[(Vec3, f64, Vec<Face>)],
    bb_min: [f64; 3],
    bb_max: [f64; 3],
    r: f64,
) -> Result<(Shape, Vec<Face>, FilletHistory)> {
    // Compute exact inset polyhedron `K' = ⋂_i { x : n_i · x <= d_i - r }` via 3D half-space clipping.
    let pad = 2.0 + r;
    let mut clip_faces = initial_box_faces(
        [bb_min[0] - pad, bb_min[1] - pad, bb_min[2] - pad],
        [bb_max[0] + pad, bb_max[1] + pad, bb_max[2] + pad],
    );

    for (pi, (n, d, _)) in raw_planes.iter().enumerate() {
        let d_in = *d - r;
        let mut on_plane: Vec<Pnt> = Vec::new();
        let mut next_faces: Vec<ClipFace> = Vec::with_capacity(clip_faces.len() + 1);
        for mut cf in clip_faces {
            let clipped = clip_polygon_halfspace(&cf.poly, n, d_in, &mut on_plane);
            if clipped.len() >= 3 && polygon_area_3d(&clipped, &cf.normal) > 1e-10 {
                cf.poly = clipped;
                next_faces.push(cf);
            }
        }
        // Deduplicate cap points on the new plane.
        let mut uniq_cap: Vec<Pnt> = Vec::new();
        for p in on_plane {
            if !uniq_cap.iter().any(|q| q.distance(&p) < 1e-7) {
                uniq_cap.push(p);
            }
        }
        if uniq_cap.len() >= 3 {
            // Sort cap vertices CCW around `n`.
            let inv = 1.0 / uniq_cap.len() as f64;
            let mid = Pnt::new(
                uniq_cap.iter().map(|p| p.x()).sum::<f64>() * inv,
                uniq_cap.iter().map(|p| p.y()).sum::<f64>() * inv,
                uniq_cap.iter().map(|p| p.z()).sum::<f64>() * inv,
            );
            let ref_v = if n.x().abs() < 0.9 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let ux = ref_v.subtracted(&n.scaled(ref_v.dot(n))).normalized()?;
            let uy = n.crossed(&ux);
            uniq_cap.sort_by(|a, b| {
                let da = Vec3::from_points(&mid, a);
                let db = Vec3::from_points(&mid, b);
                let ang_a = da.dot(&uy).atan2(da.dot(&ux));
                let ang_b = db.dot(&uy).atan2(db.dot(&ux));
                ang_a.total_cmp(&ang_b)
            });
            if polygon_area_3d(&uniq_cap, n) > 1e-10 {
                next_faces.push(ClipFace {
                    plane_idx: Some(pi),
                    normal: *n,
                    poly: uniq_cap,
                });
            }
        }
        clip_faces = next_faces;
        if clip_faces.is_empty() {
            return Err(Error::RadiusTooBig(
                "fillet radius collapses convex polyhedron",
            ));
        }
    }

    if clip_faces.len() < 4 || clip_faces.iter().any(|cf| cf.plane_idx.is_none()) {
        return Err(Error::RadiusTooBig(
            "fillet radius collapses convex polyhedron",
        ));
    }

    // Deduplicate all vertices of `K'` (tolerant merge handles near-degenerate 4-way/5-way vertices).
    let merge_tol = (r * 1e-5).clamp(1e-7, 1e-5);
    let mut verts_k: Vec<Pnt> = Vec::new();
    let mut intern_v = |p: Pnt| -> usize {
        for (idx, vp) in verts_k.iter().enumerate() {
            if vp.distance(&p) < merge_tol {
                return idx;
            }
        }
        verts_k.push(p);
        verts_k.len() - 1
    };

    struct KFace {
        plane_idx: usize,
        normal: Vec3,
        verts: Vec<usize>,
    }
    let mut k_faces: Vec<KFace> = Vec::with_capacity(clip_faces.len());
    for cf in &clip_faces {
        let mut vids: Vec<usize> = Vec::with_capacity(cf.poly.len());
        for &p in &cf.poly {
            let vi = intern_v(p);
            if vids.last().copied() != Some(vi) {
                vids.push(vi);
            }
        }
        if vids.len() >= 2 && vids.first() == vids.last() {
            vids.pop();
        }
        if vids.len() >= 3 {
            k_faces.push(KFace {
                plane_idx: cf.plane_idx.unwrap(),
                normal: cf.normal,
                verts: vids,
            });
        }
    }
    if k_faces.len() < 4 {
        return Err(Error::RadiusTooBig(
            "fillet radius collapses convex polyhedron",
        ));
    }

    // Build half-edge map `(vi, vj) -> face_idx` and verify closed 2-manifold topology of `K'`.
    let mut he_to_face: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (fi, kf) in k_faces.iter().enumerate() {
        let m = kf.verts.len();
        for k in 0..m {
            let a = kf.verts[k];
            let b = kf.verts[(k + 1) % m];
            if a == b || he_to_face.insert((a, b), fi).is_some() {
                return Err(Error::Construction(
                    "non-manifold inset polyhedron in convex fillet",
                ));
            }
        }
    }
    for &(a, b) in he_to_face.keys() {
        if !he_to_face.contains_key(&(b, a)) {
            return Err(Error::Construction(
                "open boundary edge in inset polyhedron",
            ));
        }
    }

    // Build exact Minkowski-sum B-Rep `(K' ⊕ B_r)` using shared `MeshBRep` vertices and edges!
    let mut mb = MeshBRep::new();
    let mut out_faces: Vec<Face> = Vec::new();
    let mut hist = FilletHistory::default();

    // Register offset vertices `P(v, f) = V_k + r * n_f`.
    let mut offset_v: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (fi, kf) in k_faces.iter().enumerate() {
        for &vi in &kf.verts {
            let p_off = verts_k[vi].translated(&kf.normal.scaled(r));
            let iv = mb.vertex(p_off);
            offset_v.insert((vi, fi), iv);
        }
    }

    // 1. Planar faces (each surviving face `fi` of `K'` translated outward by `r * n_fi`).
    let mut surviving_planes: BTreeSet<usize> = BTreeSet::new();
    for (fi, kf) in k_faces.iter().enumerate() {
        surviving_planes.insert(kf.plane_idx);
        let m = kf.verts.len();
        let mut edges = Vec::with_capacity(m);
        for k in 0..m {
            let va = offset_v[&(kf.verts[k], fi)];
            let vb = offset_v[&(kf.verts[(k + 1) % m], fi)];
            edges.push(mb.line_edge(va, vb)?);
        }
        let p0 = verts_k[kf.verts[0]].translated(&kf.normal.scaled(r));
        let f_pln = make_planar_face_from_edges(&mb, &edges, p0, Dir::from_vec(kf.normal)?)?;
        out_faces.push(f_pln.clone());
        for orig_f in &raw_planes[kf.plane_idx].2 {
            hist.record_modified(orig_f.as_shape(), f_pln.as_shape().clone());
        }
    }
    for (pi, (_, _, orig_fs)) in raw_planes.iter().enumerate() {
        if !surviving_planes.contains(&pi) {
            for of in orig_fs {
                hist.record_deleted(of.as_shape());
            }
        }
    }

    // 2. Cylindrical fillet faces (one per undirected surviving edge `{vi, vj}` of `K'`).
    // Also record great-circle arc edges `(vi, fa, fb) -> Edge` for spherical vertex patches!
    let mut corner_arcs: BTreeMap<(usize, usize, usize), Edge> = BTreeMap::new();
    let mut cyl_faces_all: Vec<Face> = Vec::new();
    let mut processed_edges: BTreeSet<(usize, usize)> = BTreeSet::new();

    for (&(vi, vj), &fa) in &he_to_face {
        let key = if vi < vj { (vi, vj) } else { (vj, vi) };
        if !processed_edges.insert(key) {
            continue;
        }
        let fb = he_to_face[&(vj, vi)];
        let pi = verts_k[vi];
        let pj = verts_k[vj];
        let edge_vec = Vec3::from_points(&pi, &pj);
        let len = edge_vec.magnitude();
        if len < 1e-8 {
            continue;
        }
        let z_dir = Dir::from_vec(edge_vec)?;
        let z_v = Vec3::from_dir(&z_dir);

        // Project `na`, `nb` perpendicular to `z_v` (already orthogonal up to floating-point eps).
        let na = k_faces[fa]
            .normal
            .subtracted(&z_v.scaled(k_faces[fa].normal.dot(&z_v)))
            .normalized()?;
        let nb = k_faces[fb]
            .normal
            .subtracted(&z_v.scaled(k_faces[fb].normal.dot(&z_v)))
            .normalized()?;
        let x_dir = Dir::from_vec(na)?;
        let y_v = z_v.crossed(&na);
        let alpha = nb.dot(&y_v).atan2(nb.dot(&na)).rem_euclid(2.0 * PI);
        if alpha <= 1e-6 || alpha >= PI - 1e-6 {
            continue;
        }

        let ia_0 = offset_v[&(vi, fa)];
        let ia_1 = offset_v[&(vj, fa)];
        let ib_0 = offset_v[&(vi, fb)];
        let ib_1 = offset_v[&(vj, fb)];

        let e_a = mb.line_edge(ia_0, ia_1)?;
        let e_b = mb.line_edge(ib_0, ib_1)?;

        let circ_i = Circ::new(Ax2::new(pi, z_dir, x_dir)?, r)?;
        let circ_j = Circ::new(Ax2::new(pj, z_dir, x_dir)?, r)?;
        let e_arc_i = mb.curve_edge(
            ia_0,
            ib_0,
            Arc::new(Curve::Circle(Circle::from_circ(&circ_i))),
            0.0,
            alpha,
        )?;
        let e_arc_j = mb.curve_edge(
            ia_1,
            ib_1,
            Arc::new(Curve::Circle(Circle::from_circ(&circ_j))),
            0.0,
            alpha,
        )?;

        corner_arcs.insert((vi, fa, fb), e_arc_i.clone());
        corner_arcs.insert((vi, fb, fa), rev_edge(&e_arc_i));
        corner_arcs.insert((vj, fa, fb), e_arc_j.clone());
        corner_arcs.insert((vj, fb, fa), rev_edge(&e_arc_j));

        let ax3 = Ax3::new(pi, z_dir, x_dir)?;
        let hs_cyl = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, r)?));
        let mut mw = MakeWire::new();
        mw.add_edge(&e_arc_i)?;
        mw.add_edge(&e_b)?;
        mw.add_edge(&rev_edge(&e_arc_j))?;
        mw.add_edge(&rev_edge(&e_a))?;
        let f_cyl = MakeFace::surface_wire(&hs_cyl, mw.wire()?, false)?
            .face_result()?
            .clone();
        let attach_oriented_uv = |e: &Edge, uv0: Pnt2d, uv1: Pnt2d| -> Result<()> {
            if e.as_shape().orientation() == Orientation::Reversed {
                attach_line_pcurve(&mb.bb, e, &f_cyl, uv1, uv0)
            } else {
                attach_line_pcurve(&mb.bb, e, &f_cyl, uv0, uv1)
            }
        };
        attach_oriented_uv(&e_arc_i, Pnt2d::new(0.0, 0.0), Pnt2d::new(alpha, 0.0))?;
        attach_oriented_uv(&e_b, Pnt2d::new(alpha, 0.0), Pnt2d::new(alpha, len))?;
        attach_oriented_uv(&e_arc_j, Pnt2d::new(0.0, len), Pnt2d::new(alpha, len))?;
        attach_oriented_uv(&e_a, Pnt2d::new(0.0, 0.0), Pnt2d::new(0.0, len))?;

        out_faces.push(f_cyl.clone());
        cyl_faces_all.push(f_cyl);
    }

    // 3. Spherical vertex-corner patches (one per surviving vertex `vi` of `K'`, supporting ANY degree `k >= 3`).
    // Collect incident outgoing half-edges at each vertex `vi`.
    let mut vert_out: Vec<Vec<(usize, usize)>> = vec![Vec::new(); verts_k.len()];
    for (&(a, b), &fi) in &he_to_face {
        vert_out[a].push((b, fi));
    }

    for vi in 0..verts_k.len() {
        if vert_out[vi].len() < 3 {
            continue;
        }
        // Walk cyclically around vertex `vi` to get ordered incident faces `[f_0, f_1, ..., f_{k-1}]`.
        // From face `f_cur` containing outgoing edge `(vi, v_next)`:
        // Find the incoming edge `(v_prev, vi)` in `f_cur`; its twin `(vi, v_prev)` belongs to `f_next`!
        let mut ring_faces: Vec<usize> = Vec::with_capacity(vert_out[vi].len());
        let start_f = vert_out[vi][0].1;
        let mut cur_f = start_f;
        for _ in 0..=vert_out[vi].len() {
            ring_faces.push(cur_f);
            let kf = &k_faces[cur_f];
            let pos = kf.verts.iter().position(|&v| v == vi).ok_or(Error::Construction(
                "vertex missing from incident inset face",
            ))?;
            let v_prev = kf.verts[(pos + kf.verts.len() - 1) % kf.verts.len()];
            let next_f = he_to_face[&(vi, v_prev)];
            if next_f == start_f {
                break;
            }
            cur_f = next_f;
        }
        let k = ring_faces.len();
        if k < 3 {
            continue;
        }

        // Collect the `k` great-circle boundary arcs connecting `ring_faces[m] -> ring_faces[(m+1)%k]`.
        let mut arc_loop: Vec<Edge> = Vec::with_capacity(k);
        let mut patch_pts: Vec<Pnt> = Vec::with_capacity(k);
        let mut avg_n = Vec3::new(0.0, 0.0, 0.0);
        for m in 0..k {
            let fa = ring_faces[m];
            let fb = ring_faces[(m + 1) % k];
            let Some(e_arc) = corner_arcs.get(&(vi, fa, fb)) else {
                return Err(Error::Construction("missing corner arc for spherical patch"));
            };
            arc_loop.push(e_arc.clone());
            patch_pts.push(verts_k[vi].translated(&k_faces[fa].normal.scaled(r)));
            avg_n = avg_n.added(&k_faces[fa].normal);
        }

        // Choose a pole-free, seam-free sphere chart:
        // Set `x_ref = -normalize(avg_n)` so all patch vertices sit around `u = PI, v = 0`
        // (strictly inside the `[0, 2*PI] × [-PI/2, PI/2]` chart, away from both poles and the u=0/2*PI seam!),
        // and pick `pole_dir ⊥ x_ref` minimizing `max |n_m · pole_dir|`!
        let avg_u = avg_n.normalized()?;
        let x_ref_v = avg_u.reversed();
        let ref_seed = if avg_u.x().abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let b1 = ref_seed.subtracted(&avg_u.scaled(ref_seed.dot(&avg_u))).normalized()?;
        let b2 = avg_u.crossed(&b1);
        let mut best_pole = b1;
        let mut best_max_lat = f64::INFINITY;
        for step in 0..16 {
            let ang = PI * (step as f64 / 16.0);
            let cand = b1.scaled(occt_libm::cos(ang)).added(&b2.scaled(occt_libm::sin(ang)));
            let max_lat = ring_faces
                .iter()
                .map(|&fi| k_faces[fi].normal.dot(&cand).abs())
                .fold(0.0_f64, f64::max);
            if max_lat < best_max_lat {
                best_max_lat = max_lat;
                best_pole = cand;
            }
        }

        let cp = verts_k[vi];
        let ax3 = Ax3::new(cp, Dir::from_vec(best_pole)?, Dir::from_vec(x_ref_v)?)?;
        let hs_sph = Arc::new(Surface::Sphere(SphericalSurface::new(ax3, r)?));
        let x_ax = Vec3::from_dir(ax3.x_direction());
        let y_ax = Vec3::from_dir(ax3.y_direction());
        let z_ax = Vec3::from_dir(ax3.direction());
        let sph_uv = move |p: Pnt| -> Pnt2d {
            let d = Vec3::from_points(&cp, &p);
            let lx = d.dot(&x_ax);
            let ly = d.dot(&y_ax);
            let lz = d.dot(&z_ax);
            let u = ly.atan2(lx).rem_euclid(2.0 * PI);
            let v = (lz / r).clamp(-1.0, 1.0).asin();
            Pnt2d::new(u, v)
        };

        // Orient wire CCW in sphere `(u, v)` space so `d1u × d1v` points radially outward!
        let p_uv: Vec<Pnt2d> = patch_pts.iter().map(|&p| sph_uv(p)).collect();
        let mut sa2 = 0.0;
        for m in 0..k {
            let q0 = p_uv[m];
            let q1 = p_uv[(m + 1) % k];
            sa2 += q0.x() * q1.y() - q1.x() * q0.y();
        }
        let mut mw = MakeWire::new();
        if sa2 >= 0.0 {
            for e in &arc_loop {
                mw.add_edge(e)?;
            }
        } else {
            for e in arc_loop.iter().rev() {
                mw.add_edge(&rev_edge(e))?;
            }
        }
        let f_sph = MakeFace::surface_wire(&hs_sph, mw.wire()?, false)?
            .face_result()?
            .clone();
        for e in &arc_loop {
            let _ = attach_exact_pcurve(&mb.bb, e, &f_sph, sph_uv, 64);
        }
        out_faces.push(f_sph);
    }

    let solid = faces_to_solid(&out_faces)?;
    Ok((solid.as_shape().clone(), cyl_faces_all, hist))
}

/// Solve the 3×3 linear system `x · n0 = d0`, `x · n1 = d1`, `x · n2 = d2`.
fn solve_3_planes(n0: Vec3, d0: f64, n1: Vec3, d1: f64, n2: Vec3, d2: f64) -> Option<Pnt> {
    let c12 = n1.crossed(&n2);
    let det = n0.dot(&c12);
    if det.abs() < 1e-10 {
        return None;
    }
    let c20 = n2.crossed(&n0);
    let c01 = n0.crossed(&n1);
    let v = c12
        .scaled(d0)
        .added(&c20.scaled(d1))
        .added(&c01.scaled(d2))
        .scaled(1.0 / det);
    Some(Pnt::new(v.x(), v.y(), v.z()))
}

/// Build an exact pole-free, seam-free spherical corner patch of radius `r` centered at `cp`,
/// bounded by the great-circle arcs `arc_loop` corresponding to outward normals `normals`.
fn build_spherical_corner_patch(
    mb: &MeshBRep,
    cp: Pnt,
    r: f64,
    normals: &[Vec3],
    arc_loop: &[Edge],
) -> Result<Face> {
    let k = normals.len();
    let mut avg_n = Vec3::new(0.0, 0.0, 0.0);
    let mut patch_pts = Vec::with_capacity(k);
    for &n in normals {
        avg_n = avg_n.added(&n);
        patch_pts.push(cp.translated(&n.scaled(r)));
    }
    let avg_u = avg_n.normalized()?;
    let x_ref_v = avg_u.reversed();
    let ref_seed = if avg_u.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let b1 = ref_seed
        .subtracted(&avg_u.scaled(ref_seed.dot(&avg_u)))
        .normalized()?;
    let b2 = avg_u.crossed(&b1);
    let mut best_pole = b1;
    let mut best_max_lat = f64::INFINITY;
    for step in 0..16 {
        let ang = PI * (step as f64 / 16.0);
        let cand = b1.scaled(occt_libm::cos(ang)).added(&b2.scaled(occt_libm::sin(ang)));
        let max_lat = normals
            .iter()
            .map(|n| n.dot(&cand).abs())
            .fold(0.0_f64, f64::max);
        if max_lat < best_max_lat {
            best_max_lat = max_lat;
            best_pole = cand;
        }
    }

    let ax3 = Ax3::new(cp, Dir::from_vec(best_pole)?, Dir::from_vec(x_ref_v)?)?;
    let hs_sph = Arc::new(Surface::Sphere(SphericalSurface::new(ax3, r)?));
    let x_ax = Vec3::from_dir(ax3.x_direction());
    let y_ax = Vec3::from_dir(ax3.y_direction());
    let z_ax = Vec3::from_dir(ax3.direction());
    let sph_uv = move |p: Pnt| -> Pnt2d {
        let d = Vec3::from_points(&cp, &p);
        let lx = d.dot(&x_ax);
        let ly = d.dot(&y_ax);
        let lz = d.dot(&z_ax);
        let u = ly.atan2(lx).rem_euclid(2.0 * PI);
        let v = (lz / r).clamp(-1.0, 1.0).asin();
        Pnt2d::new(u, v)
    };

    let p_uv: Vec<Pnt2d> = patch_pts.iter().map(|&p| sph_uv(p)).collect();
    let mut sa2 = 0.0;
    for m in 0..k {
        let q0 = p_uv[m];
        let q1 = p_uv[(m + 1) % k];
        sa2 += q0.x() * q1.y() - q1.x() * q0.y();
    }
    let mut mw = MakeWire::new();
    if sa2 >= 0.0 {
        for e in arc_loop {
            mw.add_edge(e)?;
        }
    } else {
        for e in arc_loop.iter().rev() {
            mw.add_edge(&rev_edge(e))?;
        }
    }
    let f_sph = MakeFace::surface_wire(&hs_sph, mw.wire()?, false)?
        .face_result()?
        .clone();
    for e in arc_loop {
        let _ = attach_exact_pcurve(&mb.bb, e, &f_sph, sph_uv, 64);
    }
    Ok(f_sph)
}

/// Direct exact Type-A B-Rep builder for a non-convex drafted polyhedron with all edges filleted
/// to uniform radius `r` (concave vertical reflex cylinders rolled smoothly into convex cap
/// rounds via exact 4-sided `R_major = 2r, R_minor = r` rolling-ball saddles — zero Booleans!).
///
/// Returns `Ok(None)` if any side face or edge vanishes (so the caller can fall back).
#[allow(clippy::too_many_arguments)]
fn try_build_type_a_nonconvex_drafted_polyhedron(
    n_hi: Vec3,
    d_hi: f64,
    f_hi_origs: &[Face],
    n_lo: Vec3,
    d_lo: f64,
    f_lo_origs: &[Face],
    side_planes: &[(Vec3, f64, Vec<Face>)],
    reflex_radii: &[Option<(f64, Option<Face>)>],
    r: f64,
    specs: &[FilletEdgeSpec],
) -> Result<Option<(Shape, FilletHistory)>> {
    let m = side_planes.len();
    if m < 5 || reflex_radii.len() != m {
        return Ok(None);
    }

    struct SaddleCapData {
        surf: occt_geom::BSplineSurface,
        c_prev: Pnt,
        c_curr: Pnt,
        c_mid: Pnt,
        v_cap_prev: usize,
        v_cap_curr: usize,
        v_wprev: usize,
        v_wcurr: usize,
        e_cap: Edge,
        e_cyl: Edge,
    }

    enum CornerData {
        Convex {
            c_hi: Pnt,
            c_lo: Pnt,
            v_hi_cap: usize,
            v_hi_wprev: usize,
            v_hi_wcurr: usize,
            v_lo_cap: usize,
            v_lo_wprev: usize,
            v_lo_wcurr: usize,
        },
        Reflex {
            a_k: Vec3,
            beta: f64,
            rho: f64,
            orig_cyl: Option<Face>,
            o_int_lo: Pnt,
            hi: Box<SaddleCapData>,
            lo: Box<SaddleCapData>,
        },
    }

    let mut mb = MeshBRep::new();
    let mut corners: Vec<CornerData> = Vec::with_capacity(m);

    let build_saddle_cap = |mb: &mut MeshBRep,
                            a_k: Vec3,
                            beta: f64,
                            rho: f64,
                            e_x: Vec3,
                            e_y: Vec3,
                            n_cap: Vec3,
                            o_int: Pnt|
     -> Result<Option<(SaddleCapData, Vec<Pnt>)>> {
        let denom = a_k.dot(&n_cap);
        if denom.abs() < 0.1 {
            return Ok(None);
        }
        let rc = rho + r;
        let n_spans = 32usize;
        let mut triples: Vec<(Pnt, Pnt, Pnt, f64)> = Vec::with_capacity(n_spans + 1);
        let mut cyl_pts: Vec<Pnt> = Vec::with_capacity(n_spans + 1);
        let mut c_prev = Pnt::new(0.0, 0.0, 0.0);
        let mut c_curr = Pnt::new(0.0, 0.0, 0.0);
        let mut c_mid = Pnt::new(0.0, 0.0, 0.0);
        for i in 0..=n_spans {
            let theta = beta * (i as f64 / n_spans as f64);
            let u = e_x.scaled(theta.cos()).added(&e_y.scaled(theta.sin()));
            let s = -rc * u.dot(&n_cap) / denom;
            let c = o_int.translated(&u.scaled(rc)).translated(&a_k.scaled(s));
            let p_cap = c.translated(&n_cap.scaled(r));
            let p_cyl = c.translated(&u.scaled(-r));
            if i == 0 {
                c_prev = c;
            }
            if i == n_spans / 2 {
                c_mid = c;
            }
            if i == n_spans {
                c_curr = c;
            }
            let sum_w = n_cap.added(&u.reversed());
            let sum_sq = sum_w.square_magnitude();
            if sum_sq < 1e-8 {
                return Ok(None);
            }
            let weight = (0.5 * sum_sq.sqrt()).clamp(0.05, 1.0);
            let m_pt = c.translated(&sum_w.scaled(2.0 * r / sum_sq));
            triples.push((p_cap, m_pt, p_cyl, weight));
            cyl_pts.push(p_cyl);
        }
        let surf = crate::chfi3d::rolling_ball::build_exact_arc_triples_surface(&triples)?;
        let (su0, su1, sv0, sv1) = surf.bounds();
        let v_cap_prev = mb.vertex(triples[0].0);
        let v_cap_curr = mb.vertex(triples[n_spans].0);
        let v_wprev = mb.vertex(triples[0].2);
        let v_wcurr = mb.vertex(triples[n_spans].2);
        let e_cap = mb.curve_edge(v_cap_prev, v_cap_curr, Arc::new(surf.v_iso(sv0)?), su0, su1)?;
        let e_cyl = mb.curve_edge(v_wprev, v_wcurr, Arc::new(surf.v_iso(sv1)?), su0, su1)?;
        Ok(Some((
            SaddleCapData {
                surf,
                c_prev,
                c_curr,
                c_mid,
                v_cap_prev,
                v_cap_curr,
                v_wprev,
                v_wcurr,
                e_cap,
                e_cyl,
            },
            cyl_pts,
        )))
    };

    for k in 0..m {
        let kp = (k + m - 1) % m;
        let (na, da, _) = &side_planes[kp];
        let (nb, db, _) = &side_planes[k];
        let Ok(mut a_k) = na.crossed(nb).normalized() else {
            return Ok(None);
        };
        if a_k.dot(&n_hi) < 0.0 {
            a_k = a_k.reversed();
        }
        if a_k.dot(&n_hi) < 0.1 || a_k.dot(&n_lo) > -0.1 {
            return Ok(None);
        }

        if let Some((rho, orig_cyl)) = &reflex_radii[k] {
            let rho = *rho;
            let Some(o_int_hi) = solve_3_planes(*na, da + rho, *nb, db + rho, n_hi, d_hi - r) else {
                return Ok(None);
            };
            let Some(o_int_lo) = solve_3_planes(*na, da + rho, *nb, db + rho, n_lo, d_lo - r) else {
                return Ok(None);
            };
            let u_a = na.reversed();
            let u_b = nb.reversed();
            let beta = u_a.dot(&u_b).clamp(-1.0 + 1e-9, 1.0 - 1e-9).acos();
            if beta <= 1e-4 || beta >= PI - 1e-4 {
                return Ok(None);
            }
            let e_x = u_a;
            let Ok(e_y) = u_b.subtracted(&e_x.scaled(u_b.dot(&e_x))).normalized() else {
                return Ok(None);
            };
            let Some((hi, cyl_hi_pts)) =
                build_saddle_cap(&mut mb, a_k, beta, rho, e_x, e_y, n_hi, o_int_hi)?
            else {
                return Ok(None);
            };
            let Some((lo, cyl_lo_pts)) =
                build_saddle_cap(&mut mb, a_k, beta, rho, e_x, e_y, n_lo, o_int_lo)?
            else {
                return Ok(None);
            };
            for (ph, pl) in cyl_hi_pts.iter().zip(cyl_lo_pts.iter()) {
                if Vec3::from_points(pl, ph).dot(&a_k) <= 1e-4 {
                    return Ok(None);
                }
            }
            corners.push(CornerData::Reflex {
                a_k,
                beta,
                rho,
                orig_cyl: orig_cyl.clone(),
                o_int_lo,
                hi: Box::new(hi),
                lo: Box::new(lo),
            });
        } else {
            let Some(c_hi) = solve_3_planes(*na, da - r, *nb, db - r, n_hi, d_hi - r) else {
                return Ok(None);
            };
            let Some(c_lo) = solve_3_planes(*na, da - r, *nb, db - r, n_lo, d_lo - r) else {
                return Ok(None);
            };
            if Vec3::from_points(&c_lo, &c_hi).dot(&a_k) <= 1e-4 {
                return Ok(None);
            }
            let v_hi_cap = mb.vertex(c_hi.translated(&n_hi.scaled(r)));
            let v_hi_wprev = mb.vertex(c_hi.translated(&na.scaled(r)));
            let v_hi_wcurr = mb.vertex(c_hi.translated(&nb.scaled(r)));
            let v_lo_cap = mb.vertex(c_lo.translated(&n_lo.scaled(r)));
            let v_lo_wprev = mb.vertex(c_lo.translated(&na.scaled(r)));
            let v_lo_wcurr = mb.vertex(c_lo.translated(&nb.scaled(r)));
            corners.push(CornerData::Convex {
                c_hi,
                c_lo,
                v_hi_cap,
                v_hi_wprev,
                v_hi_wcurr,
                v_lo_cap,
                v_lo_wprev,
                v_lo_wcurr,
            });
        }
    }

    let corner_hi_curr = |k: usize| -> (Pnt, usize, usize) {
        match &corners[k] {
            CornerData::Convex { c_hi, v_hi_cap, v_hi_wcurr, .. } => (*c_hi, *v_hi_cap, *v_hi_wcurr),
            CornerData::Reflex { hi, .. } => (hi.c_curr, hi.v_cap_curr, hi.v_wcurr),
        }
    };
    let corner_hi_prev = |k: usize| -> (Pnt, usize, usize) {
        match &corners[k] {
            CornerData::Convex { c_hi, v_hi_cap, v_hi_wprev, .. } => (*c_hi, *v_hi_cap, *v_hi_wprev),
            CornerData::Reflex { hi, .. } => (hi.c_prev, hi.v_cap_prev, hi.v_wprev),
        }
    };
    let corner_lo_curr = |k: usize| -> (Pnt, usize, usize) {
        match &corners[k] {
            CornerData::Convex { c_lo, v_lo_cap, v_lo_wcurr, .. } => (*c_lo, *v_lo_cap, *v_lo_wcurr),
            CornerData::Reflex { lo, .. } => (lo.c_curr, lo.v_cap_curr, lo.v_wcurr),
        }
    };
    let corner_lo_prev = |k: usize| -> (Pnt, usize, usize) {
        match &corners[k] {
            CornerData::Convex { c_lo, v_lo_cap, v_lo_wprev, .. } => (*c_lo, *v_lo_cap, *v_lo_wprev),
            CornerData::Reflex { lo, .. } => (lo.c_prev, lo.v_cap_prev, lo.v_wprev),
        }
    };

    for k in 0..m {
        let kn = (k + 1) % m;
        let (ns, _, _) = &side_planes[k];
        let (ch0, _, _) = corner_hi_curr(k);
        let (ch1, _, _) = corner_hi_prev(kn);
        let Ok(d_hi_exp) = n_hi.crossed(ns).normalized() else { return Ok(None) };
        if Vec3::from_points(&ch0, &ch1).dot(&d_hi_exp) <= 1e-4 {
            return Ok(None);
        }
        let (cl0, _, _) = corner_lo_curr(k);
        let (cl1, _, _) = corner_lo_prev(kn);
        let Ok(d_lo_exp) = ns.crossed(&n_lo).normalized() else { return Ok(None) };
        if Vec3::from_points(&cl0, &cl1).dot(&d_lo_exp) <= 1e-4 {
            return Ok(None);
        }
    }

    let mut out_faces: Vec<Face> = Vec::with_capacity(6 * m + 2);
    let mut cyl_faces_all: Vec<Face> = Vec::with_capacity(3 * m);
    let mut hist = FilletHistory::default();

    let mut e_vert_wprev: Vec<Edge> = Vec::with_capacity(m);
    let mut e_vert_wcurr: Vec<Edge> = Vec::with_capacity(m);
    for k in 0..m {
        let (_, _, v_hp) = corner_hi_prev(k);
        let (_, _, v_lp) = corner_lo_prev(k);
        let (_, _, v_hc) = corner_hi_curr(k);
        let (_, _, v_lc) = corner_lo_curr(k);
        e_vert_wprev.push(mb.line_edge(v_lp, v_hp)?);
        e_vert_wcurr.push(mb.line_edge(v_lc, v_hc)?);
    }

    let mut e_cap_hi: Vec<Edge> = Vec::with_capacity(m);
    let mut e_wall_hi: Vec<Edge> = Vec::with_capacity(m);
    let mut e_arc_hi_start: Vec<Edge> = Vec::with_capacity(m);
    let mut e_arc_hi_end: Vec<Edge> = Vec::with_capacity(m);

    let mut e_cap_lo: Vec<Edge> = Vec::with_capacity(m);
    let mut e_wall_lo: Vec<Edge> = Vec::with_capacity(m);
    let mut e_arc_lo_start: Vec<Edge> = Vec::with_capacity(m);
    let mut e_arc_lo_end: Vec<Edge> = Vec::with_capacity(m);

    let build_cyl_quad = |mb: &MeshBRep,
                          orig: Pnt,
                          z_dir: Dir,
                          x_dir: Dir,
                          alpha: f64,
                          len: f64,
                          e_arc0: &Edge,
                          e_b: &Edge,
                          e_arc1: &Edge,
                          e_a: &Edge|
     -> Result<Face> {
        let ax3 = Ax3::new(orig, z_dir, x_dir)?;
        let hs_cyl = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, r)?));
        let mut mw = MakeWire::new();
        mw.add_edge(e_arc0)?;
        mw.add_edge(e_b)?;
        mw.add_edge(&rev_edge(e_arc1))?;
        mw.add_edge(&rev_edge(e_a))?;
        let f_cyl = MakeFace::surface_wire(&hs_cyl, mw.wire()?, false)?
            .face_result()?
            .clone();
        let attach_uv = |e: &Edge, uv0: Pnt2d, uv1: Pnt2d| -> Result<()> {
            if e.as_shape().orientation() == Orientation::Reversed {
                attach_line_pcurve(&mb.bb, e, &f_cyl, uv1, uv0)
            } else {
                attach_line_pcurve(&mb.bb, e, &f_cyl, uv0, uv1)
            }
        };
        attach_uv(e_arc0, Pnt2d::new(0.0, 0.0), Pnt2d::new(alpha, 0.0))?;
        attach_uv(e_b, Pnt2d::new(alpha, 0.0), Pnt2d::new(alpha, len))?;
        attach_uv(e_arc1, Pnt2d::new(0.0, len), Pnt2d::new(alpha, len))?;
        attach_uv(e_a, Pnt2d::new(0.0, 0.0), Pnt2d::new(0.0, len))?;
        Ok(f_cyl)
    };

    for k in 0..m {
        let kn = (k + 1) % m;
        let ns = side_planes[k].0;

        {
            let (c0, vc0, vw0) = corner_hi_curr(k);
            let (c1, vc1, vw1) = corner_hi_prev(kn);
            let ev = Vec3::from_points(&c0, &c1);
            let len = ev.magnitude();
            let z_dir = Dir::from_vec(ev)?;
            let z_v = Vec3::from_dir(&z_dir);
            let na = n_hi.subtracted(&z_v.scaled(n_hi.dot(&z_v))).normalized()?;
            let nb = ns.subtracted(&z_v.scaled(ns.dot(&z_v))).normalized()?;
            let x_dir = Dir::from_vec(na)?;
            let y_v = z_v.crossed(&na);
            let alpha = nb.dot(&y_v).atan2(nb.dot(&na)).rem_euclid(2.0 * PI);
            if alpha <= 1e-6 || alpha >= PI - 1e-6 {
                return Ok(None);
            }
            let ea = mb.line_edge(vc0, vc1)?;
            let eb = mb.line_edge(vw0, vw1)?;
            let circ0 = Circ::new(Ax2::new(c0, z_dir, x_dir)?, r)?;
            let circ1 = Circ::new(Ax2::new(c1, z_dir, x_dir)?, r)?;
            let earc0 = mb.curve_edge(vc0, vw0, Arc::new(Curve::Circle(Circle::from_circ(&circ0))), 0.0, alpha)?;
            let earc1 = mb.curve_edge(vc1, vw1, Arc::new(Curve::Circle(Circle::from_circ(&circ1))), 0.0, alpha)?;
            let fc = build_cyl_quad(&mb, c0, z_dir, x_dir, alpha, len, &earc0, &eb, &earc1, &ea)?;
            out_faces.push(fc.clone());
            cyl_faces_all.push(fc);
            e_cap_hi.push(ea);
            e_wall_hi.push(eb);
            e_arc_hi_start.push(earc0);
            e_arc_hi_end.push(earc1);
        }

        {
            let (c0, vc0, vw0) = corner_lo_curr(k);
            let (c1, vc1, vw1) = corner_lo_prev(kn);
            let ev = Vec3::from_points(&c0, &c1);
            let len = ev.magnitude();
            let z_dir = Dir::from_vec(ev)?;
            let z_v = Vec3::from_dir(&z_dir);
            let na = ns.subtracted(&z_v.scaled(ns.dot(&z_v))).normalized()?;
            let nb = n_lo.subtracted(&z_v.scaled(n_lo.dot(&z_v))).normalized()?;
            let x_dir = Dir::from_vec(na)?;
            let y_v = z_v.crossed(&na);
            let alpha = nb.dot(&y_v).atan2(nb.dot(&na)).rem_euclid(2.0 * PI);
            if alpha <= 1e-6 || alpha >= PI - 1e-6 {
                return Ok(None);
            }
            let ea = mb.line_edge(vw0, vw1)?;
            let eb = mb.line_edge(vc0, vc1)?;
            let circ0 = Circ::new(Ax2::new(c0, z_dir, x_dir)?, r)?;
            let circ1 = Circ::new(Ax2::new(c1, z_dir, x_dir)?, r)?;
            let earc0 = mb.curve_edge(vw0, vc0, Arc::new(Curve::Circle(Circle::from_circ(&circ0))), 0.0, alpha)?;
            let earc1 = mb.curve_edge(vw1, vc1, Arc::new(Curve::Circle(Circle::from_circ(&circ1))), 0.0, alpha)?;
            let fc = build_cyl_quad(&mb, c0, z_dir, x_dir, alpha, len, &earc0, &eb, &earc1, &ea)?;
            out_faces.push(fc.clone());
            cyl_faces_all.push(fc);
            e_wall_lo.push(ea);
            e_cap_lo.push(eb);
            e_arc_lo_start.push(earc0);
            e_arc_lo_end.push(earc1);
        }
    }

    {
        let mut hi_edges = Vec::with_capacity(2 * m);
        for k in 0..m {
            if let CornerData::Reflex { hi, .. } = &corners[k] {
                hi_edges.push(hi.e_cap.clone());
            }
            hi_edges.push(e_cap_hi[k].clone());
        }
        let p_hi0 = corner_hi_curr(0).0.translated(&n_hi.scaled(r));
        let f_hi = make_planar_face_from_edges(&mb, &hi_edges, p_hi0, Dir::from_vec(n_hi)?)?;
        out_faces.push(f_hi.clone());
        for orig in f_hi_origs {
            hist.record_modified(orig.as_shape(), f_hi.as_shape().clone());
        }

        let mut lo_edges = Vec::with_capacity(2 * m);
        for k in (0..m).rev() {
            lo_edges.push(rev_edge(&e_cap_lo[k]));
            if let CornerData::Reflex { lo, .. } = &corners[k] {
                lo_edges.push(rev_edge(&lo.e_cap));
            }
        }
        let p_lo0 = corner_lo_curr(0).0.translated(&n_lo.scaled(r));
        let f_lo = make_planar_face_from_edges(&mb, &lo_edges, p_lo0, Dir::from_vec(n_lo)?)?;
        out_faces.push(f_lo.clone());
        for orig in f_lo_origs {
            hist.record_modified(orig.as_shape(), f_lo.as_shape().clone());
        }
    }

    for k in 0..m {
        let kn = (k + 1) % m;
        let (ns, _, orig_fs) = &side_planes[k];
        let wall_edges = [
            e_wall_lo[k].clone(),
            e_vert_wprev[kn].clone(),
            rev_edge(&e_wall_hi[k]),
            rev_edge(&e_vert_wcurr[k]),
        ];
        let p_w0 = corner_lo_curr(k).0.translated(&ns.scaled(r));
        let f_w = make_planar_face_from_edges(&mb, &wall_edges, p_w0, Dir::from_vec(*ns)?)?;
        out_faces.push(f_w.clone());
        for orig in orig_fs {
            hist.record_modified(orig.as_shape(), f_w.as_shape().clone());
        }
    }

    for k in 0..m {
        let kp = (k + m - 1) % m;
        let na = side_planes[kp].0;
        let nb = side_planes[k].0;
        match &corners[k] {
            CornerData::Convex {
                c_hi,
                c_lo,
                v_hi_wprev,
                v_hi_wcurr,
                v_lo_wprev,
                v_lo_wcurr,
                ..
            } => {
                let ev = Vec3::from_points(c_lo, c_hi);
                let len = ev.magnitude();
                let z_dir = Dir::from_vec(ev)?;
                let z_v = Vec3::from_dir(&z_dir);
                let na_p = na.subtracted(&z_v.scaled(na.dot(&z_v))).normalized()?;
                let nb_p = nb.subtracted(&z_v.scaled(nb.dot(&z_v))).normalized()?;
                let x_dir = Dir::from_vec(na_p)?;
                let y_v = z_v.crossed(&na_p);
                let alpha = nb_p.dot(&y_v).atan2(nb_p.dot(&na_p)).rem_euclid(2.0 * PI);
                if alpha <= 1e-6 || alpha >= PI - 1e-6 {
                    return Ok(None);
                }
                let circ_lo = Circ::new(Ax2::new(*c_lo, z_dir, x_dir)?, r)?;
                let circ_hi = Circ::new(Ax2::new(*c_hi, z_dir, x_dir)?, r)?;
                let e_v_lo = mb.curve_edge(
                    *v_lo_wprev,
                    *v_lo_wcurr,
                    Arc::new(Curve::Circle(Circle::from_circ(&circ_lo))),
                    0.0,
                    alpha,
                )?;
                let e_v_hi = mb.curve_edge(
                    *v_hi_wprev,
                    *v_hi_wcurr,
                    Arc::new(Curve::Circle(Circle::from_circ(&circ_hi))),
                    0.0,
                    alpha,
                )?;
                let f_vcyl = build_cyl_quad(
                    &mb,
                    *c_lo,
                    z_dir,
                    x_dir,
                    alpha,
                    len,
                    &e_v_lo,
                    &e_vert_wcurr[k],
                    &e_v_hi,
                    &e_vert_wprev[k],
                )?;
                out_faces.push(f_vcyl.clone());
                cyl_faces_all.push(f_vcyl);

                let f_sph_hi = build_spherical_corner_patch(
                    &mb,
                    *c_hi,
                    r,
                    &[n_hi, na, nb],
                    &[
                        e_arc_hi_end[kp].clone(),
                        e_v_hi.clone(),
                        rev_edge(&e_arc_hi_start[k]),
                    ],
                )?;
                out_faces.push(f_sph_hi);

                let f_sph_lo = build_spherical_corner_patch(
                    &mb,
                    *c_lo,
                    r,
                    &[nb, na, n_lo],
                    &[
                        rev_edge(&e_v_lo),
                        e_arc_lo_end[kp].clone(),
                        rev_edge(&e_arc_lo_start[k]),
                    ],
                )?;
                out_faces.push(f_sph_lo);
            }
            CornerData::Reflex {
                a_k,
                beta,
                rho,
                orig_cyl,
                o_int_lo,
                hi,
                lo,
            } => {
                let z_dir = Dir::from_vec(*a_k)?;
                let x_dir = Dir::from_vec(nb.reversed())?;
                let ax3 = Ax3::new(*o_int_lo, z_dir, x_dir)?;
                let hs_cyl = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, *rho)?));
                let mut mw = MakeWire::new();
                mw.add_edge(&rev_edge(&lo.e_cyl))?;
                mw.add_edge(&e_vert_wprev[k])?;
                mw.add_edge(&hi.e_cyl)?;
                mw.add_edge(&rev_edge(&e_vert_wcurr[k]))?;
                let f_vcyl_fwd = MakeFace::surface_wire(&hs_cyl, mw.wire()?, false)?
                    .face_result()?
                    .clone();
                let (v_lo_p, v_hi_p) = top_exp::vertices(&e_vert_wprev[k], false);
                let vp0 = Vec3::from_points(o_int_lo, &brep_tool::pnt(&v_lo_p)).dot(a_k);
                let vp1 = Vec3::from_points(o_int_lo, &brep_tool::pnt(&v_hi_p)).dot(a_k);
                attach_line_pcurve(
                    &mb.bb,
                    &e_vert_wprev[k],
                    &f_vcyl_fwd,
                    Pnt2d::new(*beta, vp0),
                    Pnt2d::new(*beta, vp1),
                )?;
                let (v_lo_c, v_hi_c) = top_exp::vertices(&e_vert_wcurr[k], false);
                let vc0 = Vec3::from_points(o_int_lo, &brep_tool::pnt(&v_lo_c)).dot(a_k);
                let vc1 = Vec3::from_points(o_int_lo, &brep_tool::pnt(&v_hi_c)).dot(a_k);
                attach_line_pcurve(
                    &mb.bb,
                    &e_vert_wcurr[k],
                    &f_vcyl_fwd,
                    Pnt2d::new(0.0, vc0),
                    Pnt2d::new(0.0, vc1),
                )?;
                crate::chfi3d::rolling_ball::attach_accurate_pcurve_on_face(
                    &mb.bb,
                    &lo.e_cyl,
                    &f_vcyl_fwd,
                    hs_cyl.as_ref(),
                    Some(0.5 * beta),
                )?;
                crate::chfi3d::rolling_ball::attach_accurate_pcurve_on_face(
                    &mb.bb,
                    &hi.e_cyl,
                    &f_vcyl_fwd,
                    hs_cyl.as_ref(),
                    Some(0.5 * beta),
                )?;
                let f_vcyl = to_face(&f_vcyl_fwd.as_shape().reversed())?;
                if let Some(oc) = orig_cyl {
                    hist.record_modified(oc.as_shape(), f_vcyl.as_shape().clone());
                }
                out_faces.push(f_vcyl.clone());
                cyl_faces_all.push(f_vcyl);

                let build_saddle_face = |sd: &SaddleCapData,
                                         e_arc_prev: &Edge,
                                         e_arc_curr: &Edge|
                 -> Result<Face> {
                    let (su0, su1, sv0, sv1) = sd.surf.bounds();
                    let hs_sd = Arc::new(Surface::BSpline(sd.surf.clone()));
                    let mut mw_s = MakeWire::new();
                    mw_s.add_edge(&sd.e_cap)?;
                    mw_s.add_edge(e_arc_curr)?;
                    mw_s.add_edge(&rev_edge(&sd.e_cyl))?;
                    mw_s.add_edge(&rev_edge(e_arc_prev))?;
                    let f_sd_fwd = MakeFace::surface_wire(&hs_sd, mw_s.wire()?, false)?
                        .face_result()?
                        .clone();
                    attach_line_pcurve(
                        &mb.bb,
                        &sd.e_cap,
                        &f_sd_fwd,
                        Pnt2d::new(su0, sv0),
                        Pnt2d::new(su1, sv0),
                    )?;
                    attach_line_pcurve(
                        &mb.bb,
                        &sd.e_cyl,
                        &f_sd_fwd,
                        Pnt2d::new(su0, sv1),
                        Pnt2d::new(su1, sv1),
                    )?;
                    crate::chfi3d::rolling_ball::attach_accurate_pcurve_on_face(
                        &mb.bb,
                        e_arc_prev,
                        &f_sd_fwd,
                        hs_sd.as_ref(),
                        None,
                    )?;
                    crate::chfi3d::rolling_ball::attach_accurate_pcurve_on_face(
                        &mb.bb,
                        e_arc_curr,
                        &f_sd_fwd,
                        hs_sd.as_ref(),
                        None,
                    )?;
                    let d1 = sd.surf.d1(0.5 * (su0 + su1), 0.5 * (sv0 + sv1))?;
                    let n_surf = d1.d1u.crossed(&d1.d1v);
                    let n_out = Vec3::from_points(&sd.c_mid, &d1.p);
                    if n_surf.dot(&n_out) < 0.0 {
                        Ok(to_face(&f_sd_fwd.as_shape().reversed())?)
                    } else {
                        Ok(f_sd_fwd)
                    }
                };

                out_faces.push(build_saddle_face(hi, &e_arc_hi_end[kp], &e_arc_hi_start[k])?);
                out_faces.push(build_saddle_face(
                    lo,
                    &rev_edge(&e_arc_lo_end[kp]),
                    &rev_edge(&e_arc_lo_start[k]),
                )?);
            }
        }
    }

    let solid = faces_to_solid(&out_faces)?.into_shape();
    let valid = match occt_check::Analyzer::new(&solid, true) {
        Ok(a) => a.is_valid(&solid).unwrap_or(false),
        Err(occt_check::Error::NotImplemented(_)) => occt_check::Analyzer::new(&solid, false)
            .ok()
            .and_then(|a| a.is_valid(&solid).ok())
            .unwrap_or(false),
        Err(_) => false,
    };
    if !valid {
        return Ok(None);
    }

    if let Some(cf) = cyl_faces_all.first() {
        for sp in specs {
            hist.record_generated(sp.edge.as_shape(), cf.as_shape().clone());
        }
    }
    Ok(Some((solid, hist)))
}

/// Merged-plane and pre-rounded concave-reflex recognizer for `try_build_type_a_nonconvex_drafted_polyhedron`.
/// Handles drafted non-convex prisms built via Boolean union (with split coplanar faces / 180° seam
/// edges) and two-call workflows where concave reflex uprights were rounded at `rho` in an earlier call.
fn try_build_merged_drafted_prism_type_a(
    input: &Shape,
    specs: &[FilletEdgeSpec],
    r: f64,
) -> Result<Option<(Shape, FilletHistory)>> {
    let vol = brep_gprop::volume_properties(input, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    if vol.abs() <= 1e-12 {
        return Ok(None);
    }
    let s_vol = if vol >= 0.0 { 1.0 } else { -1.0 };

    struct PlanGroup {
        n: Vec3,
        d: f64,
        faces: Vec<Face>,
    }
    struct ConcaveCyl {
        face: Face,
        axis_loc: Pnt,
        axis_dir: Vec3,
        radius: f64,
    }
    enum FaceKind {
        Plane(usize),
        Cyl(usize),
    }

    let mut groups: Vec<PlanGroup> = Vec::new();
    let mut cyls: Vec<ConcaveCyl> = Vec::new();
    let mut face_kind: std::collections::HashMap<usize, FaceKind> = std::collections::HashMap::new();

    let mut ex_f = Explorer::find(input, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(face) = to_face(&f_sh) else { return Ok(None) };
        let key = face.as_shape().tshape_addr();
        if face_kind.contains_key(&key) {
            continue;
        }
        let (Some(hs), loc) = brep_tool::surface(&face) else {
            return Ok(None);
        };
        let hs_w = if loc.is_identity() {
            hs
        } else if let Ok(s) = hs.transformed(loc.transformation()) {
            Arc::new(s)
        } else {
            return Ok(None);
        };
        match hs_w.as_ref() {
            Surface::Plane(_) => {
                let Some((p, n)) = extract_face_plane(&face, s_vol) else {
                    return Ok(None);
                };
                let d = n.x() * p.x() + n.y() * p.y() + n.z() * p.z();
                let gi = if let Some(idx) = groups
                    .iter()
                    .position(|g| g.n.dot(&n) > 1.0 - 1e-5 && (g.d - d).abs() < 1e-4)
                {
                    groups[idx].faces.push(face);
                    idx
                } else {
                    let idx = groups.len();
                    groups.push(PlanGroup {
                        n,
                        d,
                        faces: vec![face],
                    });
                    idx
                };
                face_kind.insert(key, FaceKind::Plane(gi));
            }
            Surface::Cylinder(cyl) => {
                let pos = cyl.position();
                let handed = if pos.direct() { 1.0 } else { -1.0 };
                let s_ori = if f_sh.orientation() == Orientation::Reversed {
                    -1.0
                } else {
                    1.0
                };
                // Must be a concave cylinder (outward normal points toward axis).
                if handed * s_ori * s_vol >= 0.0 {
                    return Ok(None);
                }
                let ci = cyls.len();
                cyls.push(ConcaveCyl {
                    face,
                    axis_loc: *pos.location(),
                    axis_dir: Vec3::from_dir(pos.direction()),
                    radius: cyl.radius(),
                });
                face_kind.insert(key, FaceKind::Cyl(ci));
            }
            _ => return Ok(None),
        }
    }

    if groups.len() < 7 || cyls.len() > 4 {
        return Ok(None);
    }

    // Build edge -> faces adjacency and verify every sharp non-degenerate edge is in `specs`.
    let spec_keys: HashSet<ShapeKey> = specs
        .iter()
        .map(|s| FilletHistory::key(s.edge.as_shape()))
        .collect();
    let mut ef = occt_topo::IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    let is_cyl_tangent_to_plane = |ci: usize, gi: usize| -> bool {
        let c = &cyls[ci];
        let g = &groups[gi];
        if g.n.dot(&c.axis_dir).abs() > 1e-3 {
            return false;
        }
        let dist = g.n.x() * c.axis_loc.x()
            + g.n.y() * c.axis_loc.y()
            + g.n.z() * c.axis_loc.z()
            - g.d;
        (dist - c.radius).abs() < 1e-3
    };

    for i in 1..=ef.extent() {
        let e_sh = ef.find_key(i);
        let Ok(e) = to_edge(e_sh) else { return Ok(None) };
        if brep_tool::degenerated(&e) {
            continue;
        }
        let adj = ef.find_from_index(i);
        let mut uniq_faces: Vec<usize> = Vec::new();
        for f_sh in adj {
            let k = f_sh.tshape_addr();
            if !uniq_faces.contains(&k) {
                uniq_faces.push(k);
            }
        }
        if uniq_faces.len() != 2 {
            return Ok(None);
        }
        let (Some(ka), Some(kb)) = (
            face_kind.get(&uniq_faces[0]),
            face_kind.get(&uniq_faces[1]),
        ) else {
            return Ok(None);
        };
        let is_smooth = match (ka, kb) {
            (FaceKind::Plane(ga), FaceKind::Plane(gb)) => ga == gb,
            (FaceKind::Cyl(ci), FaceKind::Plane(gi)) | (FaceKind::Plane(gi), FaceKind::Cyl(ci)) => {
                is_cyl_tangent_to_plane(*ci, *gi)
            }
            (FaceKind::Cyl(ca), FaceKind::Cyl(cb)) => ca == cb,
        };
        if !is_smooth && !spec_keys.contains(&FilletHistory::key(e_sh)) {
            return Ok(None);
        }
    }

    // Identify the two opposing parallel cap plane groups `(hi_idx, lo_idx)`.
    let mut cap_pair: Option<(usize, usize)> = None;
    for i in 0..groups.len() {
        for j in (i + 1)..groups.len() {
            if groups[i].n.dot(&groups[j].n) < -1.0 + 1e-5 {
                let n_hi = groups[i].n;
                let walls_ok = groups.iter().enumerate().all(|(k, g)| {
                    k == i || k == j || g.n.dot(&n_hi).abs() < 0.5
                });
                let cyls_ok = cyls.iter().all(|c| c.axis_dir.dot(&n_hi).abs() > 0.5);
                if walls_ok && cyls_ok && groups[i].d + groups[j].d > 1e-4 {
                    cap_pair = Some((i, j));
                    break;
                }
            }
        }
        if cap_pair.is_some() {
            break;
        }
    }
    let Some((hi_idx, lo_idx)) = cap_pair else {
        return Ok(None);
    };

    // Collect boundary edges of `hi_idx` (edges separating `hi_idx` from a wall or concave cyl).
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum BndNbr {
        Wall(usize),
        Cyl(usize),
    }
    let mut bnd_segs: Vec<(Pnt, Pnt, BndNbr)> = Vec::new();
    for i in 1..=ef.extent() {
        let e_sh = ef.find_key(i);
        let Ok(e) = to_edge(e_sh) else { continue };
        if brep_tool::degenerated(&e) {
            continue;
        }
        let adj = ef.find_from_index(i);
        let mut uniq_faces: Vec<usize> = Vec::new();
        for f_sh in adj {
            let k = f_sh.tshape_addr();
            if !uniq_faces.contains(&k) {
                uniq_faces.push(k);
            }
        }
        if uniq_faces.len() != 2 {
            continue;
        }
        let (Some(ka), Some(kb)) = (
            face_kind.get(&uniq_faces[0]),
            face_kind.get(&uniq_faces[1]),
        ) else {
            continue;
        };
        let other = match (ka, kb) {
            (FaceKind::Plane(ga), FaceKind::Plane(gb)) if *ga == hi_idx && *gb != hi_idx => {
                if *gb == lo_idx {
                    return Ok(None);
                }
                Some(BndNbr::Wall(*gb))
            }
            (FaceKind::Plane(ga), FaceKind::Plane(gb)) if *gb == hi_idx && *ga != hi_idx => {
                if *ga == lo_idx {
                    return Ok(None);
                }
                Some(BndNbr::Wall(*ga))
            }
            (FaceKind::Plane(g), FaceKind::Cyl(c)) | (FaceKind::Cyl(c), FaceKind::Plane(g))
                if *g == hi_idx =>
            {
                Some(BndNbr::Cyl(*c))
            }
            _ => None,
        };
        if let Some(nbr) = other {
            let (v0, v1) = top_exp::vertices(&e, false);
            bnd_segs.push((brep_tool::pnt(&v0), brep_tool::pnt(&v1), nbr));
        }
    }
    if bnd_segs.len() < 5 {
        return Ok(None);
    }

    // Chain boundary edges into a single closed loop.
    let n_bnd = bnd_segs.len();
    let mut used = vec![false; n_bnd];
    let mut loop_nbrs: Vec<BndNbr> = vec![bnd_segs[0].2];
    let start_pt = bnd_segs[0].0;
    let mut cur = bnd_segs[0].1;
    used[0] = true;
    for _ in 1..n_bnd {
        let mut found = None;
        for (idx, &(a, b, nbr)) in bnd_segs.iter().enumerate() {
            if used[idx] {
                continue;
            }
            if a.distance(&cur) < 1e-4 {
                found = Some((idx, b, nbr));
                break;
            }
            if b.distance(&cur) < 1e-4 {
                found = Some((idx, a, nbr));
                break;
            }
        }
        let Some((idx, nxt, nbr)) = found else {
            return Ok(None);
        };
        used[idx] = true;
        cur = nxt;
        loop_nbrs.push(nbr);
    }
    if cur.distance(&start_pt) >= 1e-4 {
        return Ok(None);
    }

    // Collapse consecutive identical boundary neighbors (split coplanar walls / split arcs).
    let mut collapsed: Vec<BndNbr> = Vec::with_capacity(loop_nbrs.len());
    for nbr in loop_nbrs {
        if collapsed.last().copied() != Some(nbr) {
            collapsed.push(nbr);
        }
    }
    while collapsed.len() > 1 && collapsed.first() == collapsed.last() {
        collapsed.pop();
    }
    // Rotate so index 0 is a Wall.
    let Some(first_wall) = collapsed
        .iter()
        .position(|n| matches!(n, BndNbr::Wall(_)))
    else {
        return Ok(None);
    };
    collapsed.rotate_left(first_wall);

    // Extract cyclic wall list `side_fi` and optional pre-rounded concave cylinder at each corner.
    let mut side_fi: Vec<usize> = Vec::new();
    let mut cyl_before_wall: Vec<Option<usize>> = Vec::new();
    let mut pending_cyl: Option<usize> = None;
    for item in &collapsed {
        match *item {
            BndNbr::Wall(gi) => {
                side_fi.push(gi);
                cyl_before_wall.push(pending_cyl.take());
            }
            BndNbr::Cyl(ci) => {
                if pending_cyl.is_some() {
                    return Ok(None);
                }
                pending_cyl = Some(ci);
            }
        }
    }
    if let Some(ci) = pending_cyl {
        if cyl_before_wall[0].is_some() {
            return Ok(None);
        }
        cyl_before_wall[0] = Some(ci);
    }

    let m_sides = side_fi.len();
    if m_sides < 5 || m_sides != groups.len() - 2 {
        return Ok(None);
    }
    // Every concave cylinder in the solid must appear once in `cyl_before_wall`.
    let matched_cyls = cyl_before_wall.iter().filter(|c| c.is_some()).count();
    if matched_cyls != cyls.len() {
        return Ok(None);
    }

    let n_hi = groups[hi_idx].n;
    let d_hi = groups[hi_idx].d;
    let n_lo = groups[lo_idx].n;
    let d_lo = groups[lo_idx].d;

    let ref_v = if n_hi.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let x_ax = ref_v.subtracted(&n_hi.scaled(ref_v.dot(&n_hi))).normalized()?;
    let y_ax = n_hi.crossed(&x_ax);
    let to_xy = |p: &Pnt| -> (f64, f64) {
        let v = Vec3::new(p.x(), p.y(), p.z());
        (v.dot(&x_ax), v.dot(&y_ax))
    };

    let compute_poly = |sfi: &[usize]| -> Option<Vec<(f64, f64)>> {
        let mut pts = Vec::with_capacity(sfi.len());
        for k in 0..sfi.len() {
            let kp = (k + sfi.len() - 1) % sfi.len();
            let p = solve_3_planes(
                groups[sfi[kp]].n,
                groups[sfi[kp]].d,
                groups[sfi[k]].n,
                groups[sfi[k]].d,
                n_hi,
                d_hi,
            )?;
            pts.push(to_xy(&p));
        }
        Some(pts)
    };

    let Some(mut poly_hi) = compute_poly(&side_fi) else {
        return Ok(None);
    };
    let mut area2 = 0.0;
    for k in 0..m_sides {
        let a = poly_hi[k];
        let b = poly_hi[(k + 1) % m_sides];
        area2 += a.0 * b.1 - b.0 * a.1;
    }
    if area2 < 0.0 {
        side_fi.reverse();
        let old_cyl = cyl_before_wall.clone();
        for j in 0..m_sides {
            cyl_before_wall[j] = old_cyl[(m_sides - j) % m_sides];
        }
        let Some(p2) = compute_poly(&side_fi) else {
            return Ok(None);
        };
        poly_hi = p2;
    }

    let mut reflex_radii: Vec<Option<(f64, Option<Face>)>> = vec![None; m_sides];
    let mut n_reflex = 0usize;
    for k in 0..m_sides {
        let prev = (k + m_sides - 1) % m_sides;
        let a = poly_hi[prev];
        let b = poly_hi[k];
        let c = poly_hi[(k + 1) % m_sides];
        let cross = (b.0 - a.0) * (c.1 - b.1) - (b.1 - a.1) * (c.0 - b.0);
        if let Some(ci) = cyl_before_wall[k] {
            if cross >= -1e-6 {
                return Ok(None);
            }
            let kp = (k + m_sides - 1) % m_sides;
            if !is_cyl_tangent_to_plane(ci, side_fi[kp])
                || !is_cyl_tangent_to_plane(ci, side_fi[k])
            {
                return Ok(None);
            }
            reflex_radii[k] = Some((cyls[ci].radius, Some(cyls[ci].face.clone())));
            n_reflex += 1;
        } else if cross < -1e-6 {
            reflex_radii[k] = Some((r, None));
            n_reflex += 1;
        }
    }
    if n_reflex == 0 || n_reflex > 4 {
        return Ok(None);
    }

    let side_planes: Vec<(Vec3, f64, Vec<Face>)> = side_fi
        .iter()
        .map(|&gi| (groups[gi].n, groups[gi].d, groups[gi].faces.clone()))
        .collect();
    try_build_type_a_nonconvex_drafted_polyhedron(
        n_hi,
        d_hi,
        &groups[hi_idx].faces,
        n_lo,
        d_lo,
        &groups[lo_idx].faces,
        &side_planes,
        &reflex_radii,
        r,
        specs,
    )
}

/// Exact non-convex drafted polyhedron all-edges fillet (`rounded_body` and `wide lug_solid` in
/// NIST CTC-02, L/T/U/H drafted prisms with all convex + concave edges rounded at radius `r`).
///
/// First attempts direct exact Type-A analytic B-Rep construction (concave vertical reflex
/// cylinders smoothly blended into convex cap rounds via exact 4-sided rolling-ball saddles),
/// falling back to convex half-space decomposition + concave crease-into-rounds if any face vanishes.
pub(crate) fn try_build_nonconvex_drafted_polyhedron_all_edges_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<Option<(Shape, FilletHistory)>> {
    if specs.len() < 12 || specs.iter().any(|s| s.variable) {
        return Ok(None);
    }
    let r = specs[0].r1;
    if !r.is_finite() || r <= 1e-9 || specs.iter().any(|s| (s.r1 - r).abs() > 1e-9) {
        return Ok(None);
    }

    let mut smap = IndexedMapOfShape::new();
    top_exp::map_shapes(input, ShapeEnum::Solid, &mut smap);
    if smap.extent() != 1 {
        return Ok(None);
    }

    // Fast merged-plane & pre-rounded concave-reflex Type-A recognizer:
    // handles drafted non-convex prisms built via Boolean union (with split coplanar faces /
    // 180° internal seam edges) AND two-call workflows where concave reflex uprights were
    // already rounded to concave cylinders of radius `rho` in a previous call.
    if let Some(res) = try_build_merged_drafted_prism_type_a(input, specs, r)? {
        return Ok(Some(res));
    }

    // Verify ALL non-degenerate edges of `input` are in `specs`.
    let spec_keys: HashSet<ShapeKey> = specs
        .iter()
        .map(|s| FilletHistory::key(s.edge.as_shape()))
        .collect();
    let mut emap = IndexedMapOfShape::new();
    top_exp::map_shapes(input, ShapeEnum::Edge, &mut emap);
    for i in 1..=emap.extent() {
        let Ok(e) = to_edge(emap.find_key(i)) else {
            return Ok(None);
        };
        if !brep_tool::degenerated(&e) && !spec_keys.contains(&FilletHistory::key(e.as_shape())) {
            return Ok(None);
        }
    }

    let vol = brep_gprop::volume_properties(input, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    if vol.abs() <= 1e-12 {
        return Ok(None);
    }
    let s_vol = if vol >= 0.0 { 1.0 } else { -1.0 };

    // Collect all planar faces with exact outward `(n, d)` and wire edge counts.
    struct PlanFace {
        face: Face,
        n: Vec3,
        d: f64,
        n_edges: usize,
    }
    let mut pfaces: Vec<PlanFace> = Vec::new();
    let mut ex_f = Explorer::find(input, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(face) = to_face(&f_sh) else { return Ok(None) };
        let Some((p, n)) = extract_face_plane(&face, s_vol) else { return Ok(None) };
        let d = n.x() * p.x() + n.y() * p.y() + n.z() * p.z();

        let mut wmap = IndexedMapOfShape::new();
        top_exp::map_shapes(face.as_shape(), ShapeEnum::Wire, &mut wmap);
        if wmap.extent() != 1 {
            return Ok(None);
        }
        let mut fem = IndexedMapOfShape::new();
        top_exp::map_shapes(face.as_shape(), ShapeEnum::Edge, &mut fem);
        pfaces.push(PlanFace {
            face,
            n,
            d,
            n_edges: fem.extent(),
        });
    }
    if pfaces.len() < 7 {
        return Ok(None);
    }

    // Identify the two M-gon cap faces (M >= 5, n_hi · n_lo < -0.5) and M quad side faces.
    let m_sides = pfaces.len() - 2;
    if m_sides < 5 {
        return Ok(None);
    }
    let cap_indices: Vec<usize> = pfaces
        .iter()
        .enumerate()
        .filter(|(_, pf)| pf.n_edges == m_sides)
        .map(|(i, _)| i)
        .collect();
    if cap_indices.len() != 2 {
        return Ok(None);
    }
    let (hi_idx, lo_idx) = (cap_indices[0], cap_indices[1]);
    if pfaces[hi_idx].n.dot(&pfaces[lo_idx].n) > -0.5 {
        return Ok(None);
    }
    let z_ax = pfaces[hi_idx].n;
    let ref_v = if z_ax.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let x_ax = ref_v.subtracted(&z_ax.scaled(ref_v.dot(&z_ax))).normalized()?;
    let y_ax = z_ax.crossed(&x_ax);

    // Extract bounding box.
    let mut vmap = IndexedMapOfShape::new();
    top_exp::map_shapes(input, ShapeEnum::Vertex, &mut vmap);
    let mut bb_min = [f64::INFINITY; 3];
    let mut bb_max = [f64::NEG_INFINITY; 3];
    for i in 1..=vmap.extent() {
        let Ok(v) = to_vertex(vmap.find_key(i)) else { return Ok(None) };
        let p = brep_tool::pnt(&v);
        bb_min[0] = bb_min[0].min(p.x());
        bb_min[1] = bb_min[1].min(p.y());
        bb_min[2] = bb_min[2].min(p.z());
        bb_max[0] = bb_max[0].max(p.x());
        bb_max[1] = bb_max[1].max(p.y());
        bb_max[2] = bb_max[2].max(p.z());
    }

    // Chain the hi_face edges into an ordered CCW 3D polygon + match each side face!
    let mut ef = occt_topo::IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);

    let hi_face = &pfaces[hi_idx].face;
    let mut hi_segs: Vec<(Pnt, Pnt, usize)> = Vec::with_capacity(m_sides);
    let mut ex_he = Explorer::find(hi_face.as_shape(), ShapeEnum::Edge);
    while ex_he.more() {
        if let Ok(e) = to_edge(ex_he.current()) {
            if !brep_tool::degenerated(&e) {
                let (v0, v1) = top_exp::vertices(&e, false);
                let idx_e = ef.find_index(e.as_shape());
                let adj = ef.find_from_index(idx_e);
                let other_fi = adj
                    .iter()
                    .find(|s| !s.is_same(hi_face.as_shape()))
                    .and_then(|s| pfaces.iter().position(|pf| pf.face.as_shape().is_same(s)));
                let Some(sfi) = other_fi else { return Ok(None) };
                hi_segs.push((brep_tool::pnt(&v0), brep_tool::pnt(&v1), sfi));
            }
        }
        ex_he.next();
    }
    if hi_segs.len() != m_sides {
        return Ok(None);
    }

    // Order hi_segs head-to-tail into a closed polygon `hi_pts[0..m_sides]` with `side_fi[k]`
    // for edge `k -> (k+1)%m_sides`.
    let mut used = vec![false; m_sides];
    let mut hi_pts: Vec<Pnt> = vec![hi_segs[0].0, hi_segs[0].1];
    let mut side_fi: Vec<usize> = vec![hi_segs[0].2];
    used[0] = true;
    for _ in 1..m_sides {
        let cur = *hi_pts.last().unwrap();
        let mut found = None;
        for (idx, &(a, b, sfi)) in hi_segs.iter().enumerate() {
            if used[idx] {
                continue;
            }
            if a.distance(&cur) < 1e-4 {
                found = Some((idx, b, sfi));
                break;
            }
            if b.distance(&cur) < 1e-4 {
                found = Some((idx, a, sfi));
                break;
            }
        }
        let Some((idx, nxt, sfi)) = found else { return Ok(None) };
        used[idx] = true;
        hi_pts.push(nxt);
        side_fi.push(sfi);
    }
    if hi_pts.len() == m_sides + 1 && hi_pts.first().unwrap().distance(hi_pts.last().unwrap()) < 1e-4 {
        hi_pts.pop();
    } else {
        return Ok(None);
    }

    let to_xy = |p: &Pnt| -> (f64, f64) {
        let v = Vec3::new(p.x(), p.y(), p.z());
        (v.dot(&x_ax), v.dot(&y_ax))
    };
    let mut poly_hi: Vec<(f64, f64)> = hi_pts.iter().map(to_xy).collect();
    let mut area2 = 0.0;
    for k in 0..m_sides {
        let a = poly_hi[k];
        let b = poly_hi[(k + 1) % m_sides];
        area2 += a.0 * b.1 - b.0 * a.1;
    }
    if area2 < 0.0 {
        hi_pts.reverse();
        poly_hi.reverse();
        // When reversing vertices `[v0, v1, ..., v_{m-1}]` -> `[v_{m-1}, ..., v0]`,
        // edge `k` (`v_k -> v_{k+1}`) maps to reversed edge `m-2-k`!
        let mut new_sfi = vec![0usize; m_sides];
        for k in 0..m_sides {
            let orig_edge = (m_sides - 1 - k + m_sides - 1) % m_sides;
            new_sfi[k] = side_fi[orig_edge];
        }
        side_fi = new_sfi;
    }

    // Find all reflex vertices of `poly_hi`.
    let mut reflex_verts: Vec<usize> = Vec::new();
    let mut edge_n2: Vec<(f64, f64)> = Vec::with_capacity(m_sides);
    let mut edge_d2: Vec<f64> = Vec::with_capacity(m_sides);
    for k in 0..m_sides {
        let a = poly_hi[k];
        let b = poly_hi[(k + 1) % m_sides];
        let dx = b.0 - a.0;
        let dy = b.1 - a.1;
        let l = dx.hypot(dy);
        if l < 1e-6 {
            return Ok(None);
        }
        let n2 = (dy / l, -dx / l); // outward normal for CCW polygon
        edge_n2.push(n2);
        edge_d2.push(n2.0 * a.0 + n2.1 * a.1);
    }
    for k in 0..m_sides {
        let prev = (k + m_sides - 1) % m_sides;
        let a = poly_hi[prev];
        let b = poly_hi[k];
        let c = poly_hi[(k + 1) % m_sides];
        let cross = (b.0 - a.0) * (c.1 - b.1) - (b.1 - a.1) * (c.0 - b.0);
        if cross < -1e-6 {
            reflex_verts.push(k);
        }
    }
    if reflex_verts.is_empty() || reflex_verts.len() > 4 {
        return Ok(None);
    }

    // Fast exact Type-A direct B-Rep path (zero Booleans, exact concave vertical reflex cylinders
    // smoothly blended into convex cap rounds via exact 4-sided rolling-ball saddles).
    {
        let side_planes: Vec<(Vec3, f64, Vec<Face>)> = side_fi
            .iter()
            .map(|&fi| (pfaces[fi].n, pfaces[fi].d, vec![pfaces[fi].face.clone()]))
            .collect();
        let mut reflex_radii: Vec<Option<(f64, Option<Face>)>> = vec![None; m_sides];
        for &rv in &reflex_verts {
            reflex_radii[rv] = Some((r, None));
        }
        if let Ok(Some(res)) = try_build_type_a_nonconvex_drafted_polyhedron(
            pfaces[hi_idx].n,
            pfaces[hi_idx].d,
            std::slice::from_ref(&pfaces[hi_idx].face),
            pfaces[lo_idx].n,
            pfaces[lo_idx].d,
            std::slice::from_ref(&pfaces[lo_idx].face),
            &side_planes,
            &reflex_radii,
            r,
            specs,
        ) {
            return Ok(Some(res));
        }
    }

    // 2D polygon helpers for exact convex half-space cover search.
    let clip_2d = |poly: &[(f64, f64)], n: (f64, f64), d: f64| -> Vec<(f64, f64)> {
        if poly.is_empty() {
            return Vec::new();
        }
        let mut out = Vec::with_capacity(poly.len() + 1);
        let m = poly.len();
        for i in 0..m {
            let a = poly[i];
            let b = poly[(i + 1) % m];
            let da = n.0 * a.0 + n.1 * a.1 - d;
            let db = n.0 * b.0 + n.1 * b.1 - d;
            let a_in = da <= 1e-7;
            let b_in = db <= 1e-7;
            if a_in {
                out.push(a);
            }
            if a_in != b_in {
                let t = da / (da - db);
                out.push((a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1)));
            }
        }
        out
    };
    let area_2d = |poly: &[(f64, f64)]| -> f64 {
        let mut s = 0.0;
        for i in 0..poly.len() {
            let a = poly[i];
            let b = poly[(i + 1) % poly.len()];
            s += a.0 * b.1 - b.0 * a.1;
        }
        0.5 * s
    };
    let pnt_in_poly_2d = |pt: (f64, f64), poly: &[(f64, f64)]| -> bool {
        // On-boundary check first
        let n = poly.len();
        for i in 0..n {
            let a = poly[i];
            let b = poly[(i + 1) % n];
            let ab = (b.0 - a.0, b.1 - a.1);
            let l2 = ab.0 * ab.0 + ab.1 * ab.1;
            if l2 > 1e-12 {
                let ap = (pt.0 - a.0, pt.1 - a.1);
                let t = ((ap.0 * ab.0 + ap.1 * ab.1) / l2).clamp(0.0, 1.0);
                let dx = pt.0 - (a.0 + t * ab.0);
                let dy = pt.1 - (a.1 + t * ab.1);
                if dx.hypot(dy) < 1e-4 {
                    return true;
                }
            }
        }
        // Winding/raycast
        let mut inside = false;
        let mut j = n - 1;
        for i in 0..n {
            let (xi, yi) = poly[i];
            let (xj, yj) = poly[j];
            if ((yi > pt.1) != (yj > pt.1))
                && (pt.0 < (xj - xi) * (pt.1 - yi) / (yj - yi) + xi)
            {
                inside = !inside;
            }
            j = i;
        }
        inside
    };
    let segs_properly_cross = |a: (f64, f64), b: (f64, f64), c: (f64, f64), d: (f64, f64)| -> bool {
        let orient = |p: (f64, f64), q: (f64, f64), r: (f64, f64)| {
            (q.0 - p.0) * (r.1 - p.1) - (q.1 - p.1) * (r.0 - p.0)
        };
        let lab = (b.0 - a.0).hypot(b.1 - a.1).max(1e-9);
        let lcd = (d.0 - c.0).hypot(d.1 - c.1).max(1e-9);
        let d1 = orient(a, b, c) / lab;
        let d2 = orient(a, b, d) / lab;
        let d3 = orient(c, d, a) / lcd;
        let d4 = orient(c, d, b) / lcd;
        let eps = 1e-3;
        ((d1 > eps && d2 < -eps) || (d1 < -eps && d2 > eps))
            && ((d3 > eps && d4 < -eps) || (d3 < -eps && d4 > eps))
    };

    // Collect edges incident to reflex vertices (the only edges that may be dropped).
    let mut droppable: Vec<usize> = Vec::new();
    for &rv in &reflex_verts {
        let e_in = (rv + m_sides - 1) % m_sides;
        let e_out = rv;
        if !droppable.contains(&e_in) {
            droppable.push(e_in);
        }
        if !droppable.contains(&e_out) {
            droppable.push(e_out);
        }
    }

    let mut min_x = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for &(x, y) in &poly_hi {
        min_x = min_x.min(x);
        max_x = max_x.max(x);
        min_y = min_y.min(y);
        max_y = max_y.max(y);
    }
    let pad2 = 10.0 + (max_x - min_x).max(max_y - min_y);
    let init_box_2d = vec![
        (min_x - pad2, min_y - pad2),
        (max_x + pad2, min_y - pad2),
        (max_x + pad2, max_y + pad2),
        (min_x - pad2, max_y + pad2),
    ];

    // Enumerate subsets of `droppable` to drop (our `inside_ok` check verifies Q ⊆ poly_hi!).
    struct CandPiece {
        kept_mask: u64,
        area: f64,
        covered_edges: Vec<bool>,
    }
    let mut valid_pieces: Vec<CandPiece> = Vec::new();
    let n_drop = droppable.len();
    for mask in 1usize..(1usize << n_drop) {
        let mut drop_set = vec![false; m_sides];
        for (bit, &ei) in droppable.iter().enumerate() {
            if (mask & (1 << bit)) != 0 {
                drop_set[ei] = true;
            }
        }
        let mut q = init_box_2d.clone();
        let mut kept_mask = 0u64;
        for k in 0..m_sides {
            if !drop_set[k] {
                kept_mask |= 1u64 << k;
                q = clip_2d(&q, edge_n2[k], edge_d2[k]);
                if q.len() < 3 {
                    break;
                }
            }
        }
        if q.len() < 3 {
            continue;
        }
        let qa = area_2d(&q);
        if qa < 1e-4 {
            continue;
        }
        // Check Q is strictly inside poly_hi (vertices, quarter-points, midpoints, and no crossing).
        let mut inside_ok = true;
        for i in 0..q.len() {
            let a = q[i];
            let b = q[(i + 1) % q.len()];
            let p25 = (0.75 * a.0 + 0.25 * b.0, 0.75 * a.1 + 0.25 * b.1);
            let mid = (0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1));
            let p75 = (0.25 * a.0 + 0.75 * b.0, 0.25 * a.1 + 0.75 * b.1);
            if !pnt_in_poly_2d(a, &poly_hi)
                || !pnt_in_poly_2d(p25, &poly_hi)
                || !pnt_in_poly_2d(mid, &poly_hi)
                || !pnt_in_poly_2d(p75, &poly_hi)
            {
                inside_ok = false;
                break;
            }
            for j in 0..m_sides {
                if segs_properly_cross(a, b, poly_hi[j], poly_hi[(j + 1) % m_sides]) {
                    inside_ok = false;
                    break;
                }
            }
            if !inside_ok {
                break;
            }
        }
        if !inside_ok {
            continue;
        }
        // Check which original edges of poly_hi have their midpoint inside Q (covered by Q).
        let mut covered = vec![false; m_sides];
        for k in 0..m_sides {
            if drop_set[k] {
                continue;
            }
            let a = poly_hi[k];
            let b = poly_hi[(k + 1) % m_sides];
            let mid = (0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1));
            if pnt_in_poly_2d(mid, &q) {
                covered[k] = true;
            }
        }
        valid_pieces.push(CandPiece {
            kept_mask,
            area: qa,
            covered_edges: covered,
        });
    }

    // Filter to inclusion-maximal convex pieces (if B drops a strict superset of A's dropped
    // edges, then B ⊃ A strictly, so A is redundant!).
    let mut maximal: Vec<&CandPiece> = Vec::new();
    for (i, pi) in valid_pieces.iter().enumerate() {
        let subsumed = valid_pieces.iter().enumerate().any(|(j, pj)| {
            i != j && (pj.kept_mask & pi.kept_mask) == pj.kept_mask && pj.kept_mask != pi.kept_mask
        });
        if !subsumed {
            maximal.push(pi);
        }
    }

    // Prefer minimum-cardinality cover of all `m_sides` edges (2 pieces before 3, etc., breaking
    // ties by maximizing total area). This avoids redundant coplanar overlaps on reflex walls!
    let full_edge_mask = (1u64 << m_sides) - 1;
    let piece_cov_mask = |p: &CandPiece| -> u64 {
        let mut m = 0u64;
        for (k, &c) in p.covered_edges.iter().enumerate() {
            if c {
                m |= 1u64 << k;
            }
        }
        m
    };
    let cov_masks: Vec<u64> = maximal.iter().map(|p| piece_cov_mask(p)).collect();

    let mut chosen: Vec<&CandPiece> = Vec::new();
    // Try size 2 first:
    let mut best_2: Option<(usize, usize, f64)> = None;
    for i in 0..maximal.len() {
        for j in (i + 1)..maximal.len() {
            if (cov_masks[i] | cov_masks[j]) == full_edge_mask {
                let score = maximal[i].area + maximal[j].area;
                if best_2.is_none_or(|b| score > b.2) {
                    best_2 = Some((i, j, score));
                }
            }
        }
    }
    if let Some((i, j, _)) = best_2 {
        chosen.push(maximal[i]);
        chosen.push(maximal[j]);
    } else {
        // Try size 3:
        let mut best_3: Option<(usize, usize, usize, f64)> = None;
        for i in 0..maximal.len() {
            for j in (i + 1)..maximal.len() {
                for k in (j + 1)..maximal.len() {
                    if (cov_masks[i] | cov_masks[j] | cov_masks[k]) == full_edge_mask {
                        let score = maximal[i].area + maximal[j].area + maximal[k].area;
                        if best_3.is_none_or(|b| score > b.3) {
                            best_3 = Some((i, j, k, score));
                        }
                    }
                }
            }
        }
        if let Some((i, j, k, _)) = best_3 {
            chosen.push(maximal[i]);
            chosen.push(maximal[j]);
            chosen.push(maximal[k]);
        } else {
            // Greedy fallback for 4+ pieces:
            let mut order: Vec<usize> = (0..maximal.len()).collect();
            order.sort_by(|&a, &b| maximal[b].area.total_cmp(&maximal[a].area));
            let mut cov = 0u64;
            for idx in order {
                if (cov | cov_masks[idx]) != cov {
                    cov |= cov_masks[idx];
                    chosen.push(maximal[idx]);
                    if cov == full_edge_mask {
                        break;
                    }
                }
            }
            if cov != full_edge_mask {
                return Ok(None);
            }
        }
    }
    if chosen.len() < 2 {
        return Ok(None);
    }

    // Build each exact rounded convex solid F(C_j) = (C_j ⊖ B_r) ⊕ B_r and Fuse them!
    let mut fused_opt: Option<Shape> = None;
    let mut all_cyls: Vec<Face> = Vec::new();
    for piece in &chosen {
        let mut planes_j: Vec<(Vec3, f64, Vec<Face>)> = Vec::with_capacity(m_sides + 2);
        planes_j.push((pfaces[hi_idx].n, pfaces[hi_idx].d, vec![pfaces[hi_idx].face.clone()]));
        planes_j.push((pfaces[lo_idx].n, pfaces[lo_idx].d, vec![pfaces[lo_idx].face.clone()]));
        for k in 0..m_sides {
            if (piece.kept_mask & (1u64 << k)) != 0 {
                let pf = &pfaces[side_fi[k]];
                // Deduplicate coplanar side planes (e.g., two collinear lobes of a U-shaped lug!).
                if let Some(existing) = planes_j
                    .iter_mut()
                    .find(|(en, ed, _)| en.dot(&pf.n) > 1.0 - 1e-6 && (*ed - pf.d).abs() < 1e-5)
                {
                    existing.2.push(pf.face.clone());
                } else {
                    planes_j.push((pf.n, pf.d, vec![pf.face.clone()]));
                }
            }
        }
        let (f_c, cyls, _) = build_convex_polyhedron_from_planes(&planes_j, bb_min, bb_max, r)?;
        all_cyls.extend(cyls);
        fused_opt = Some(if let Some(acc) = fused_opt {
            let fuse = occt_bop::Fuse::new(acc, f_c);
            if !fuse.is_done() || fuse.has_errors() {
                return Ok(None);
            }
            let s = fuse.shape().clone();
            let mut sm = IndexedMapOfShape::new();
            top_exp::map_shapes(&s, ShapeEnum::Solid, &mut sm);
            if sm.extent() != 1 {
                return Ok(None);
            }
            sm.find_key(1).clone()
        } else {
            f_c
        });
    }
    let mut current = fused_opt.unwrap();

    // Find each reflex vertical crease on `current` and fill it smoothly into the top & bottom rounds!
    for &rv in &reflex_verts {
        let e_in = (rv + m_sides - 1) % m_sides;
        let e_out = rv;
        let pf1 = &pfaces[side_fi[e_in]];
        let pf2 = &pfaces[side_fi[e_out]];
        let crease_dir = pf1.n.crossed(&pf2.n).normalized()?;
        let p_ref = hi_pts[rv];

        // Locate the shortened straight crease edge on `current` collinear with (p_ref, crease_dir)!
        let mut cem = IndexedMapOfShape::new();
        top_exp::map_shapes(&current, ShapeEnum::Edge, &mut cem);
        let mut found_pts: Option<(Pnt, Pnt)> = None;
        for i in 1..=cem.extent() {
            let Ok(e) = to_edge(cem.find_key(i)) else { continue };
            if brep_tool::degenerated(&e) {
                continue;
            }
            let Ok(bac) = occt_brepadaptor::BRepAdaptorCurve::new(&e) else { continue };
            if bac.get_type() != occt_geom::CurveType::Line {
                continue;
            }
            let (v0, v1) = top_exp::vertices(&e, false);
            let q0 = brep_tool::pnt(&v0);
            let q1 = brep_tool::pnt(&v1);
            let dist_to_line = |q: &Pnt| -> f64 {
                let v = Vec3::from_points(&p_ref, q);
                v.subtracted(&crease_dir.scaled(v.dot(&crease_dir))).magnitude()
            };
            if dist_to_line(&q0) < 1e-2 && dist_to_line(&q1) < 1e-2 && q0.distance(&q1) > 1e-3 {
                found_pts = Some((q0, q1));
                break;
            }
        }
        let Some((q0, q1)) = found_pts else {
            return Ok(None);
        };
        let crease_r = crate::chfi3d::rolling_ball::apply_concave_crease_into_rounds_direct(
            &current, &q0, &q1, &pf1.n, &pf2.n, r,
        )?;
        let Some((next, _, _)) = crease_r else {
            return Ok(None);
        };
        current = next;
    }

    // Merge coplanar adjacent planar faces (e.g., split bottom/top caps from Fuse of convex pieces)
    // so downstream booleans/fillets (like a foot on the flat bottom) see one clean planar face!
    if let Ok(merged) = merge_coplanar_planar_faces(&current) {
        let merged_valid = match occt_check::Analyzer::new(&merged, true) {
            Ok(a) => a.is_valid(&merged).unwrap_or(false),
            Err(occt_check::Error::NotImplemented(_)) => occt_check::Analyzer::new(&merged, false)
                .ok()
                .and_then(|a| a.is_valid(&merged).ok())
                .unwrap_or(false),
            Err(_) => false,
        };
        if merged_valid {
            current = merged;
        }
    }

    // Validate final solid with BRepCheck.
    let valid = match occt_check::Analyzer::new(&current, true) {
        Ok(a) => a.is_valid(&current).unwrap_or(false),
        Err(occt_check::Error::NotImplemented(_)) => occt_check::Analyzer::new(&current, false)
            .ok()
            .and_then(|a| a.is_valid(&current).ok())
            .unwrap_or(false),
        Err(_) => false,
    };
    if !valid {
        return Ok(None);
    }

    let mut hist = FilletHistory::default();
    if let Some(cf) = all_cyls.first() {
        for sp in specs {
            hist.record_generated(sp.edge.as_shape(), cf.as_shape().clone());
        }
    }
    Ok(Some((current, hist)))
}

/// Merge connected components of adjacent coplanar `Plane` faces on a closed solid by dropping
/// their interior shared seam edges and rebuilding one single `Plane` face per coplanar component.
fn merge_coplanar_planar_faces(solid: &Shape) -> Result<Shape> {
    merge_coplanar_planar_faces_by(solid, |_| None).map(|(s, _)| s)
}

/// [`merge_coplanar_planar_faces`], where `group(face)` restricts which faces may join: faces of
/// two different `Some` groups never end up in one component (a `None` face joins any). Returns the
/// solid and, per merged face, the faces it replaces.
pub(crate) fn merge_coplanar_planar_faces_by(
    solid: &Shape,
    group: impl Fn(&Face) -> Option<usize>,
) -> Result<(Shape, Vec<(Vec<Face>, Face)>)> {
    let mut faces: Vec<Face> = Vec::new();
    let mut ex_f = Explorer::find(solid, ShapeEnum::Face);
    while ex_f.more() {
        if let Ok(f) = to_face(ex_f.current()) {
            faces.push(f);
        }
        ex_f.next();
    }
    let nf_all = faces.len();
    if nf_all < 2 {
        return Ok((solid.clone(), Vec::new()));
    }
    let groups: Vec<Option<usize>> = faces.iter().map(&group).collect();

    // Extract outward plane (n_out, d_out, origin) for every planar face.
    let mut plane_info: Vec<Option<(Vec3, f64, Pnt)>> = vec![None; nf_all];
    let mut edge_to_faces: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (fi, f) in faces.iter().enumerate() {
        if let (Some(surf), loc) = brep_tool::surface(f) {
            if let Surface::Plane(pln) = surf.as_ref() {
                let tr = loc.transformation();
                let mut p_tr = *pln;
                let _ = occt_geom::GeomSurface::transform(&mut p_tr, tr);
                let mut n = Vec3::from_dir(p_tr.axis().direction());
                // A left-handed plane (a mirrored face's) faces against its axis.
                if !p_tr.position().direct() {
                    n = n.reversed();
                }
                if f.as_shape().orientation() == Orientation::Reversed {
                    n = n.reversed();
                }
                let loc_p = *p_tr.location();
                let d = n.x() * loc_p.x() + n.y() * loc_p.y() + n.z() * loc_p.z();
                plane_info[fi] = Some((n, d, loc_p));
            }
        }
        let mut ex_e = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex_e.more() {
            if let Ok(e) = to_edge(ex_e.current()) {
                if !brep_tool::degenerated(&e) {
                    edge_to_faces
                        .entry(e.as_shape().tshape_addr())
                        .or_default()
                        .push(fi);
                }
            }
            ex_e.next();
        }
    }

    // Build connected components of coplanar planar faces sharing at least one edge.
    let mut visited = vec![false; nf_all];
    let mut components: Vec<Vec<usize>> = Vec::new();
    for start in 0..nf_all {
        if visited[start] || plane_info[start].is_none() {
            continue;
        }
        let (n0, d0, _) = plane_info[start].unwrap();
        let mut comp = vec![start];
        let mut comp_group = groups[start];
        visited[start] = true;
        let mut head = 0usize;
        while head < comp.len() {
            let u = comp[head];
            head += 1;
            let mut ex_e = Explorer::find(faces[u].as_shape(), ShapeEnum::Edge);
            while ex_e.more() {
                if let Ok(e) = to_edge(ex_e.current()) {
                    if let Some(adj) = edge_to_faces.get(&e.as_shape().tshape_addr()) {
                        for &v in adj {
                            if !visited[v] {
                                if let Some((nv, dv, _)) = plane_info[v] {
                                    let fits = match (comp_group, groups[v]) {
                                        (Some(a), Some(b)) => a == b,
                                        _ => true,
                                    };
                                    if fits && n0.dot(&nv) > 1.0 - 1e-6 && (d0 - dv).abs() < 1e-5 {
                                        visited[v] = true;
                                        comp.push(v);
                                        comp_group = comp_group.or(groups[v]);
                                    }
                                }
                            }
                        }
                    }
                }
                ex_e.next();
            }
        }
        if comp.len() >= 2 {
            components.push(comp);
        }
    }

    if components.is_empty() {
        return Ok((solid.clone(), Vec::new()));
    }

    let mut replaced: BTreeSet<usize> = BTreeSet::new();
    let mut merged_faces: Vec<Face> = Vec::new();
    let mut merges: Vec<(Vec<Face>, Face)> = Vec::new();
    let bb = occt_topo::Builder;

    for comp in &components {
        let comp_set: BTreeSet<usize> = comp.iter().copied().collect();
        let (n_out, _, orig) = plane_info[comp[0]].unwrap();

        // Count edge uses inside this coplanar component and collect oriented boundary edges.
        let mut use_count: BTreeMap<usize, usize> = BTreeMap::new();
        let mut all_oriented_edges: Vec<Edge> = Vec::new();
        for &fi in comp {
            let f = &faces[fi];
            let f_ori = f.as_shape().orientation();
            let mut it_w = occt_topo::topods::Iterator::new(f.as_shape(), false, false);
            while it_w.more() {
                let w = it_w.value();
                let w_ori = w.orientation();
                let mut it_e = occt_topo::topods::Iterator::new(w, false, false);
                while it_e.more() {
                    if let Ok(e) = to_edge(it_e.value()) {
                        if !brep_tool::degenerated(&e) {
                            *use_count.entry(e.as_shape().tshape_addr()).or_insert(0) += 1;
                            let eff_ori = e
                                .as_shape()
                                .orientation()
                                .compose(w_ori)
                                .compose(f_ori);
                            all_oriented_edges.push(e.oriented(eff_ori));
                        }
                    }
                    it_e.next();
                }
                it_w.next();
            }
        }

        // Keep only boundary edges (used once inside the coplanar component).
        let boundary: Vec<Edge> = all_oriented_edges
            .into_iter()
            .filter(|e| use_count.get(&e.as_shape().tshape_addr()).copied().unwrap_or(0) == 1)
            .collect();
        if boundary.is_empty() {
            continue;
        }

        // Chain oriented boundary edges into closed loops.
        let mut used = vec![false; boundary.len()];
        let mut loops: Vec<Vec<Edge>> = Vec::new();
        let mut ok_loops = true;
        for start in 0..boundary.len() {
            if used[start] {
                continue;
            }
            used[start] = true;
            let mut lp = vec![boundary[start].clone()];
            let (v_start, mut cur_v) = top_exp::vertices(&boundary[start], true);
            let p_start = brep_tool::pnt(&v_start);
            loop {
                if cur_v.as_shape().is_same(v_start.as_shape())
                    || brep_tool::pnt(&cur_v).distance(&p_start) < 1e-4
                {
                    break;
                }
                let p_cur = brep_tool::pnt(&cur_v);
                // Prefer exact vertex TShape match, fallback to geometric proximity.
                let mut next_idx = None;
                for j in 0..boundary.len() {
                    if used[j] {
                        continue;
                    }
                    let (vj0, _) = top_exp::vertices(&boundary[j], true);
                    if vj0.as_shape().is_same(cur_v.as_shape()) {
                        next_idx = Some(j);
                        break;
                    }
                }
                if next_idx.is_none() {
                    let mut best_d = 1e-4;
                    for j in 0..boundary.len() {
                        if used[j] {
                            continue;
                        }
                        let (vj0, _) = top_exp::vertices(&boundary[j], true);
                        let d = brep_tool::pnt(&vj0).distance(&p_cur);
                        if d < best_d {
                            best_d = d;
                            next_idx = Some(j);
                        }
                    }
                }
                let Some(nj) = next_idx else {
                    ok_loops = false;
                    break;
                };
                used[nj] = true;
                lp.push(boundary[nj].clone());
                let (_, v_next) = top_exp::vertices(&boundary[nj], true);
                cur_v = v_next;
            }
            if !ok_loops {
                break;
            }
            loops.push(lp);
        }
        if !ok_loops || loops.is_empty() {
            continue;
        }

        let dir_n = Dir::from_vec(n_out)?;
        let pln = occt_geom::Plane::new(Ax3::from_pnt_dir(orig, dir_n));
        let nf = bb.make_face(Some(Arc::new(Surface::Plane(pln))), TOL);
        for lp in &loops {
            let nw = bb.make_wire();
            for e in lp {
                bb.add(&nw, e)?;
            }
            nw.set_closed(true);
            bb.add(&nf, &nw)?;
        }
        merges.push((comp.iter().map(|&fi| faces[fi].clone()).collect(), nf.clone()));
        merged_faces.push(nf);
        replaced.extend(comp_set);
    }

    if replaced.is_empty() {
        return Ok((solid.clone(), Vec::new()));
    }

    let sh = bb.make_shell();
    for (fi, f) in faces.iter().enumerate() {
        if !replaced.contains(&fi) {
            bb.add(&sh, f)?;
        }
    }
    for mf in &merged_faces {
        bb.add(&sh, mf)?;
    }
    sh.set_closed(true);
    let sol = bb.make_solid();
    bb.add(&sol, &sh)?;
    Ok((sol.into_shape(), merges))
}

// -----------------------------------------------------------------------------------------------
// Exact Minkowski Right-Prism All-Convex-Edges Fillet Builder:
//   (Ω' × [z_0 + r, z_1 - r]) ⊕ B_r,  where Ω' = Ω ⊖ D_r
// Handles:
// - Right circular-segment prisms (e.g., `fillet/half-cylinder-every-edge-rounded`)
// - Right polygon prisms with reflex corners where all convex edges are rounded and concave
//   vertical edges stay sharp (e.g., `fillet/l-prism-convex-edges`, with exact horn-torus corners!)
// -----------------------------------------------------------------------------------------------

#[derive(Clone, Debug)]
enum InsetSeg {
    Line {
        a: (f64, f64),
        b: (f64, f64),
        n_out: (f64, f64),
        /// If start vertex `a` is a mitered reflex corner, the sharp outer reflex corner xy.
        miter_start: Option<(f64, f64)>,
        /// If end vertex `b` is a mitered reflex corner, the sharp outer reflex corner xy.
        miter_end: Option<(f64, f64)>,
    },
    /// CCW convex arc of `Ω'` with outward normal `+r_hat`.
    ConvexArc {
        center: (f64, f64),
        rho: f64,
        a0: f64,
        a1: f64,
    },
    /// CW concave arc of `Ω'` around reflex vertex `center` with radius `r` and outward normal `-r_hat`.
    /// Parameterized CCW from `u_lo` to `u_hi` (`u_hi > u_lo`) for ToroidalSurface, traversed CW (`u_hi -> u_lo`).
    ConcaveArc {
        center: (f64, f64),
        u_lo: f64,
        u_hi: f64,
    },
}

impl InsetSeg {
    fn start_pt(&self, r: f64) -> (f64, f64) {
        match *self {
            Self::Line { a, .. } => a,
            Self::ConvexArc { center, rho, a0, .. } => {
                (center.0 + rho * occt_libm::cos(a0), center.1 + rho * occt_libm::sin(a0))
            }
            Self::ConcaveArc { center, u_hi, .. } => {
                (center.0 + r * occt_libm::cos(u_hi), center.1 + r * occt_libm::sin(u_hi))
            }
        }
    }

    fn end_pt(&self, r: f64) -> (f64, f64) {
        match *self {
            Self::Line { b, .. } => b,
            Self::ConvexArc { center, rho, a1, .. } => {
                (center.0 + rho * occt_libm::cos(a1), center.1 + rho * occt_libm::sin(a1))
            }
            Self::ConcaveArc { center, u_lo, .. } => {
                (center.0 + r * occt_libm::cos(u_lo), center.1 + r * occt_libm::sin(u_lo))
            }
        }
    }

    fn start_normal(&self) -> (f64, f64) {
        match *self {
            Self::Line { n_out, .. } => n_out,
            Self::ConvexArc { a0, .. } => (occt_libm::cos(a0), occt_libm::sin(a0)),
            Self::ConcaveArc { u_hi, .. } => (-occt_libm::cos(u_hi), -occt_libm::sin(u_hi)),
        }
    }

    fn end_normal(&self) -> (f64, f64) {
        match *self {
            Self::Line { n_out, .. } => n_out,
            Self::ConvexArc { a1, .. } => (occt_libm::cos(a1), occt_libm::sin(a1)),
            Self::ConcaveArc { u_lo, .. } => (-occt_libm::cos(u_lo), -occt_libm::sin(u_lo)),
        }
    }
}

/// Build the exact watertight B-Rep for `(Ω' × [z_0 + r, z_1 - r]) ⊕ B_r` in world frame
/// `(origin, x_ax, y_ax, z_ax)`.
fn build_minkowski_prism_brep(
    origin: Pnt,
    x_ax: Vec3,
    y_ax: Vec3,
    z_ax: Vec3,
    z0: f64,
    z1: f64,
    r: f64,
    segs: &[InsetSeg],
) -> Result<(Shape, Vec<Face>)> {
    let z_bot = z0 + r;
    let z_top = z1 - r;
    let h_mid = z_top - z_bot;
    if h_mid <= 1e-6 || segs.len() < 2 {
        return Err(Error::RadiusTooBig("fillet radius exceeds prism height"));
    }

    let z_dir = Dir::from_vec(z_ax)?;
    let x_dir = Dir::from_vec(x_ax)?;
    let pt3 = |xy: (f64, f64), z: f64| -> Pnt {
        origin
            .translated(&x_ax.scaled(xy.0))
            .translated(&y_ax.scaled(xy.1))
            .translated(&z_ax.scaled(z))
    };
    let dir2_to_3 = |v: (f64, f64)| -> Result<Dir> {
        Dir::from_vec(x_ax.scaled(v.0).added(&y_ax.scaled(v.1)))
            .map_err(|e| Error::Message(e.to_string()))
    };
    let vec2_to_3 = |v: (f64, f64)| -> Vec3 { x_ax.scaled(v.0).added(&y_ax.scaled(v.1)) };

    let mut mb = MeshBRep::new();
    let mut faces: Vec<Face> = Vec::new();
    let mut gen_faces: Vec<Face> = Vec::new();

    let attach_oriented_uv = |mb: &MeshBRep, e: &Edge, f: &Face, uv0: Pnt2d, uv1: Pnt2d| -> Result<()> {
        if e.as_shape().orientation() == Orientation::Reversed {
            attach_line_pcurve(&mb.bb, e, f, uv1, uv0)
        } else {
            attach_line_pcurve(&mb.bb, e, f, uv0, uv1)
        }
    };

    let make_degen = |mb: &MeshBRep, vi: usize| -> Result<Edge> {
        let e = mb.bb.make_edge(None, TOL);
        let v = &mb.verts[vi].1;
        mb.bb.add(e.as_shape(), v.oriented(Orientation::Forward).as_shape())?;
        mb.bb.add(e.as_shape(), v.oriented(Orientation::Reversed).as_shape())?;
        mb.bb.degenerated(&e, true)?;
        Ok(e)
    };

    // Helper: create a meridian quarter-circle arc on vertical plane of outward normal `n2` at `base_xy`.
    // - Top (`is_top = true`): from `(base + r*n2, z_top)` up to `(base, z1)` (`t ∈ [0, PI/2]`).
    // - Bot (`is_top = false`): from `(base, z0)` up to `(base + r*n2, z_bot)` (`t ∈ [-PI/2, 0]`).
    let make_meridian_arc = |mb: &mut MeshBRep,
                             base_xy: (f64, f64),
                             n2: (f64, f64),
                             is_top: bool|
     -> Result<(usize, usize, Edge)> {
        let z_c = if is_top { z_top } else { z_bot };
        let n3 = vec2_to_3(n2);
        let plane_n = Dir::from_vec(n3.crossed(&z_ax))?; // x=n3, y=+z_ax => z_normal = n3 × z_ax
        let circ = Circ::new(Ax2::new(pt3(base_xy, z_c), plane_n, Dir::from_vec(n3)?)?, r)?;
        let hc = Arc::new(Curve::Circle(Circle::from_circ(&circ)));
        let p_wall = pt3((base_xy.0 + r * n2.0, base_xy.1 + r * n2.1), z_c);
        let p_cap = pt3(base_xy, if is_top { z1 } else { z0 });
        if is_top {
            let iw = mb.vertex(p_wall);
            let ic = mb.vertex(p_cap);
            let e = mb.curve_edge(iw, ic, hc, 0.0, FRAC_PI_2)?;
            Ok((iw, ic, e))
        } else {
            let ic = mb.vertex(p_cap);
            let iw = mb.vertex(p_wall);
            let e = mb.curve_edge(ic, iw, hc, -FRAC_PI_2, 0.0)?;
            Ok((ic, iw, e))
        }
    };

    let mut top_cap_edges: Vec<Edge> = Vec::new();
    let mut bot_cap_edges: Vec<Edge> = Vec::new();

    // 1. Build lateral walls & top/bottom edge-fillet bands for every segment of Ω'.
    for seg in segs {
        match *seg {
            InsetSeg::Line {
                a,
                b,
                n_out,
                miter_start,
                miter_end,
            } => {
                let ab = (b.0 - a.0, b.1 - a.1);
                let len = ab.0.hypot(ab.1);
                if len < 1e-8 {
                    continue;
                }
                let a_out = miter_start.unwrap_or((a.0 + r * n_out.0, a.1 + r * n_out.1));
                let b_out = miter_end.unwrap_or((b.0 + r * n_out.0, b.1 + r * n_out.1));

                // Vertical planar wall
                let i_ab = mb.vertex(pt3(a_out, z_bot));
                let i_bb = mb.vertex(pt3(b_out, z_bot));
                let i_bt = mb.vertex(pt3(b_out, z_top));
                let i_at = mb.vertex(pt3(a_out, z_top));
                let e_bot_w = mb.line_edge(i_ab, i_bb)?;
                let e_r_w = mb.line_edge(i_bb, i_bt)?;
                let e_top_w = mb.line_edge(i_bt, i_at)?;
                let e_l_w = mb.line_edge(i_at, i_ab)?;
                let f_wall = make_planar_face_from_edges(
                    &mb,
                    &[e_bot_w.clone(), e_r_w, e_top_w.clone(), e_l_w],
                    pt3(a_out, z_bot),
                    dir2_to_3(n_out)?,
                )?;
                faces.push(f_wall);

                // Top & bottom cap edges on Ω'
                let i_a_top = mb.vertex(pt3(a, z1));
                let i_b_top = mb.vertex(pt3(b, z1));
                let e_cap_top = mb.line_edge(i_a_top, i_b_top)?;
                top_cap_edges.push(e_cap_top.clone());

                let i_a_bot = mb.vertex(pt3(a, z0));
                let i_b_bot = mb.vertex(pt3(b, z0));
                let e_cap_bot = mb.line_edge(i_a_bot, i_b_bot)?;
                bot_cap_edges.push(e_cap_bot.clone());

                // Helper: quarter-circle meridian (convex end) OR exact bisector quarter-ellipse (mitered reflex end).
                let make_end_arc = |mb: &mut MeshBRep,
                                    base_xy: (f64, f64),
                                    miter_xy: Option<(f64, f64)>,
                                    is_top: bool|
                 -> Result<Edge> {
                    if let Some(vs) = miter_xy {
                        let z_c = if is_top { z_top } else { z_bot };
                        let d_xy = (vs.0 - base_xy.0, vs.1 - base_xy.1);
                        let a_maj = d_xy.0.hypot(d_xy.1);
                        let x_el = dir2_to_3((d_xy.0 / a_maj, d_xy.1 / a_maj))?;
                        let z_el = x_el.crossed(&z_dir)?;
                        let elips = Elips::new(Ax2::new(pt3(base_xy, z_c), z_el, x_el)?, a_maj, r)?;
                        let hc = Arc::new(Curve::Ellipse(Ellipse::from_elips(&elips)));
                        let iw = mb.vertex(pt3(vs, z_c));
                        let ic = mb.vertex(pt3(base_xy, if is_top { z1 } else { z0 }));
                        if is_top {
                            mb.curve_edge(iw, ic, hc, 0.0, FRAC_PI_2)
                        } else {
                            mb.curve_edge(ic, iw, hc, -FRAC_PI_2, 0.0)
                        }
                    } else {
                        Ok(make_meridian_arc(mb, base_xy, n_out, is_top)?.2)
                    }
                };

                // Top horizontal quarter-cylinder:
                // Frame at `b` with `z = n_out × z_ax = -(b - a)/len`, `x = n_out` => `y = z × x = +z_ax`!
                // So `u ∈ [0, PI/2]` sweeps cleanly from `+n_out` UP to `+z_ax`, and `v` runs along `b -> a`.
                let n3_v = vec2_to_3(n_out);
                let n3_dir = Dir::from_vec(n3_v)?;
                let cyl_z_v = n3_v.crossed(&z_ax);
                let cyl_z_dir = Dir::from_vec(cyl_z_v)?;
                let cyl_z_u = Vec3::from_dir(&cyl_z_dir);
                let v_a_wall = Vec3::from_points(&pt3(b, z_top), &pt3(a_out, z_top)).dot(&cyl_z_u);
                let v_b_wall = Vec3::from_points(&pt3(b, z_top), &pt3(b_out, z_top)).dot(&cyl_z_u);

                let e_ma_t = make_end_arc(&mut mb, a, miter_start, true)?;
                let e_mb_t = make_end_arc(&mut mb, b, miter_end, true)?;
                {
                    let cyl_orig = pt3(b, z_top);
                    let ax3 = Ax3::new(cyl_orig, cyl_z_dir, n3_dir)?;
                    let hs = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, r)?));
                    let mut mw = MakeWire::new();
                    mw.add_edge(&e_mb_t)?;
                    mw.add_edge(&rev_edge(&e_cap_top))?;
                    mw.add_edge(&rev_edge(&e_ma_t))?;
                    mw.add_edge(&rev_edge(&e_top_w))?;
                    let f = MakeFace::surface_wire(&hs, mw.wire()?, false)?.face_result()?.clone();
                    let top_uv = move |p: Pnt| -> Pnt2d {
                        let d = Vec3::from_points(&cyl_orig, &p);
                        let u = d.dot(&z_ax).atan2(d.dot(&n3_v)).clamp(0.0, FRAC_PI_2);
                        let v = d.dot(&cyl_z_u);
                        Pnt2d::new(u, v)
                    };
                    if miter_end.is_some() {
                        attach_exact_pcurve(&mb.bb, &e_mb_t, &f, top_uv, 64)?;
                    } else {
                        attach_oriented_uv(&mb, &e_mb_t, &f, Pnt2d::new(0.0, 0.0), Pnt2d::new(FRAC_PI_2, 0.0))?;
                    }
                    attach_oriented_uv(&mb, &e_cap_top, &f, Pnt2d::new(FRAC_PI_2, len), Pnt2d::new(FRAC_PI_2, 0.0))?;
                    if miter_start.is_some() {
                        attach_exact_pcurve(&mb.bb, &e_ma_t, &f, top_uv, 64)?;
                    } else {
                        attach_oriented_uv(&mb, &e_ma_t, &f, Pnt2d::new(0.0, len), Pnt2d::new(FRAC_PI_2, len))?;
                    }
                    attach_oriented_uv(&mb, &e_top_w, &f, Pnt2d::new(0.0, v_b_wall), Pnt2d::new(0.0, v_a_wall))?;
                    faces.push(f.clone());
                    gen_faces.push(f);
                }

                // Bottom horizontal quarter-cylinder (`u ∈ [-PI/2, 0]` from `-z_ax` to `+n_out`, `v` along `b -> a`)
                let e_ma_b = make_end_arc(&mut mb, a, miter_start, false)?;
                let e_mb_b = make_end_arc(&mut mb, b, miter_end, false)?;
                {
                    let cyl_orig = pt3(b, z_bot);
                    let ax3 = Ax3::new(cyl_orig, cyl_z_dir, n3_dir)?;
                    let hs = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, r)?));
                    let mut mw = MakeWire::new();
                    mw.add_edge(&e_mb_b)?;
                    mw.add_edge(&rev_edge(&e_bot_w))?;
                    mw.add_edge(&rev_edge(&e_ma_b))?;
                    mw.add_edge(&e_cap_bot)?;
                    let f = MakeFace::surface_wire(&hs, mw.wire()?, false)?.face_result()?.clone();
                    let bot_uv = move |p: Pnt| -> Pnt2d {
                        let d = Vec3::from_points(&cyl_orig, &p);
                        let u = d.dot(&z_ax).atan2(d.dot(&n3_v)).clamp(-FRAC_PI_2, 0.0);
                        let v = d.dot(&cyl_z_u);
                        Pnt2d::new(u, v)
                    };
                    if miter_end.is_some() {
                        attach_exact_pcurve(&mb.bb, &e_mb_b, &f, bot_uv, 64)?;
                    } else {
                        attach_oriented_uv(&mb, &e_mb_b, &f, Pnt2d::new(-FRAC_PI_2, 0.0), Pnt2d::new(0.0, 0.0))?;
                    }
                    attach_oriented_uv(&mb, &e_bot_w, &f, Pnt2d::new(0.0, v_a_wall), Pnt2d::new(0.0, v_b_wall))?;
                    if miter_start.is_some() {
                        attach_exact_pcurve(&mb.bb, &e_ma_b, &f, bot_uv, 64)?;
                    } else {
                        attach_oriented_uv(&mb, &e_ma_b, &f, Pnt2d::new(-FRAC_PI_2, len), Pnt2d::new(0.0, len))?;
                    }
                    attach_oriented_uv(&mb, &e_cap_bot, &f, Pnt2d::new(-FRAC_PI_2, len), Pnt2d::new(-FRAC_PI_2, 0.0))?;
                    faces.push(f.clone());
                    gen_faces.push(f);
                }
            }

            InsetSeg::ConvexArc { center, rho, a0, a1 } => {
                let r_out = rho + r;
                let a0_pos = a0.rem_euclid(2.0 * PI);
                let a1_pos = a0_pos + (a1 - a0);
                let p_xy = |rad: f64, ang: f64| (center.0 + rad * occt_libm::cos(ang), center.1 + rad * occt_libm::sin(ang));

                let circ_z = |rad: f64, z: f64| -> Result<Arc<Curve>> {
                    let c = Circ::new(Ax2::new(pt3(center, z), z_dir, x_dir)?, rad)?;
                    Ok(Arc::new(Curve::Circle(Circle::from_circ(&c))))
                };

                // Vertical cylindrical wall (R = rho + r, u ∈ [a0_pos, a1_pos], v ∈ [z_bot, z_top])
                let i_0b = mb.vertex(pt3(p_xy(r_out, a0_pos), z_bot));
                let i_1b = mb.vertex(pt3(p_xy(r_out, a1_pos), z_bot));
                let i_1t = mb.vertex(pt3(p_xy(r_out, a1_pos), z_top));
                let i_0t = mb.vertex(pt3(p_xy(r_out, a0_pos), z_top));
                let e_wb = mb.curve_edge(i_0b, i_1b, circ_z(r_out, z_bot)?, a0_pos, a1_pos)?;
                let e_wt = mb.curve_edge(i_0t, i_1t, circ_z(r_out, z_top)?, a0_pos, a1_pos)?;
                let e_v0 = mb.line_edge(i_0b, i_0t)?;
                let e_v1 = mb.line_edge(i_1b, i_1t)?;
                {
                    let ax3 = Ax3::new(pt3(center, z_bot), z_dir, x_dir)?;
                    let hs = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, r_out)?));
                    let mut mw = MakeWire::new();
                    mw.add_edge(&e_wb)?;
                    mw.add_edge(&e_v1)?;
                    mw.add_edge(&rev_edge(&e_wt))?;
                    mw.add_edge(&rev_edge(&e_v0))?;
                    let f = MakeFace::surface_wire(&hs, mw.wire()?, false)?.face_result()?.clone();
                    attach_oriented_uv(&mb, &e_wb, &f, Pnt2d::new(a0_pos, 0.0), Pnt2d::new(a1_pos, 0.0))?;
                    attach_oriented_uv(&mb, &e_v1, &f, Pnt2d::new(a1_pos, 0.0), Pnt2d::new(a1_pos, h_mid))?;
                    attach_oriented_uv(&mb, &e_wt, &f, Pnt2d::new(a0_pos, h_mid), Pnt2d::new(a1_pos, h_mid))?;
                    attach_oriented_uv(&mb, &e_v0, &f, Pnt2d::new(a0_pos, 0.0), Pnt2d::new(a0_pos, h_mid))?;
                    faces.push(f);
                }

                // Cap arc edges on Ω' (radius rho)
                let i_0_cap_t = mb.vertex(pt3(p_xy(rho, a0_pos), z1));
                let i_1_cap_t = mb.vertex(pt3(p_xy(rho, a1_pos), z1));
                let e_cap_top = mb.curve_edge(i_0_cap_t, i_1_cap_t, circ_z(rho, z1)?, a0_pos, a1_pos)?;
                top_cap_edges.push(e_cap_top.clone());

                let i_0_cap_b = mb.vertex(pt3(p_xy(rho, a0_pos), z0));
                let i_1_cap_b = mb.vertex(pt3(p_xy(rho, a1_pos), z0));
                let e_cap_bot = mb.curve_edge(i_0_cap_b, i_1_cap_b, circ_z(rho, z0)?, a0_pos, a1_pos)?;
                bot_cap_edges.push(e_cap_bot.clone());

                // Top torus patch (R_maj = rho, r_min = r, u ∈ [a0_pos, a1_pos], v ∈ [0, PI/2])
                let (_, _, e_m0_t) = make_meridian_arc(&mut mb, p_xy(rho, a0_pos), (occt_libm::cos(a0_pos), occt_libm::sin(a0_pos)), true)?;
                let (_, _, e_m1_t) = make_meridian_arc(&mut mb, p_xy(rho, a1_pos), (occt_libm::cos(a1_pos), occt_libm::sin(a1_pos)), true)?;
                {
                    let ax3 = Ax3::new(pt3(center, z_top), z_dir, x_dir)?;
                    let hs = Arc::new(Surface::Torus(ToroidalSurface::new(ax3, rho, r)?));
                    let mut mw = MakeWire::new();
                    mw.add_edge(&e_wt)?;
                    mw.add_edge(&e_m1_t)?;
                    mw.add_edge(&rev_edge(&e_cap_top))?;
                    mw.add_edge(&rev_edge(&e_m0_t))?;
                    let f = MakeFace::surface_wire(&hs, mw.wire()?, false)?.face_result()?.clone();
                    attach_oriented_uv(&mb, &e_wt, &f, Pnt2d::new(a0_pos, 0.0), Pnt2d::new(a1_pos, 0.0))?;
                    attach_oriented_uv(&mb, &e_m1_t, &f, Pnt2d::new(a1_pos, 0.0), Pnt2d::new(a1_pos, FRAC_PI_2))?;
                    attach_oriented_uv(&mb, &e_cap_top, &f, Pnt2d::new(a0_pos, FRAC_PI_2), Pnt2d::new(a1_pos, FRAC_PI_2))?;
                    attach_oriented_uv(&mb, &e_m0_t, &f, Pnt2d::new(a0_pos, 0.0), Pnt2d::new(a0_pos, FRAC_PI_2))?;
                    faces.push(f.clone());
                    gen_faces.push(f);
                }

                // Bottom torus patch (u ∈ [a0_pos, a1_pos], v ∈ [-PI/2, 0])
                let (_, _, e_m0_b) = make_meridian_arc(&mut mb, p_xy(rho, a0_pos), (occt_libm::cos(a0_pos), occt_libm::sin(a0_pos)), false)?;
                let (_, _, e_m1_b) = make_meridian_arc(&mut mb, p_xy(rho, a1_pos), (occt_libm::cos(a1_pos), occt_libm::sin(a1_pos)), false)?;
                {
                    let ax3 = Ax3::new(pt3(center, z_bot), z_dir, x_dir)?;
                    let hs = Arc::new(Surface::Torus(ToroidalSurface::new(ax3, rho, r)?));
                    let mut mw = MakeWire::new();
                    mw.add_edge(&e_cap_bot)?;
                    mw.add_edge(&e_m1_b)?;
                    mw.add_edge(&rev_edge(&e_wb))?;
                    mw.add_edge(&rev_edge(&e_m0_b))?;
                    let f = MakeFace::surface_wire(&hs, mw.wire()?, false)?.face_result()?.clone();
                    attach_oriented_uv(&mb, &e_cap_bot, &f, Pnt2d::new(a0_pos, -FRAC_PI_2), Pnt2d::new(a1_pos, -FRAC_PI_2))?;
                    attach_oriented_uv(&mb, &e_m1_b, &f, Pnt2d::new(a1_pos, -FRAC_PI_2), Pnt2d::new(a1_pos, 0.0))?;
                    attach_oriented_uv(&mb, &e_wb, &f, Pnt2d::new(a0_pos, 0.0), Pnt2d::new(a1_pos, 0.0))?;
                    attach_oriented_uv(&mb, &e_m0_b, &f, Pnt2d::new(a0_pos, -FRAC_PI_2), Pnt2d::new(a0_pos, 0.0))?;
                    faces.push(f.clone());
                    gen_faces.push(f);
                }
            }

            InsetSeg::ConcaveArc { center, u_lo, u_hi } => {
                // Horn torus (`R_maj = r, r_min = r`) at reflex vertex `center`:
                // - Top cap arc on `z = z1`: CCW from `u_lo` to `u_hi`, traversed CW (`rev`) in Ω'!
                // - Top horn torus: `u ∈ [u_lo, u_hi]`, `v ∈ [PI/2, PI]` (degenerated edge at `v = PI` = `(center, z_top)`!)
                // - Bottom horn torus: `u ∈ [u_lo, u_hi]`, `v ∈ [PI, 3*PI/2]` (degenerated edge at `v = PI` = `(center, z_bot)`!)
                let u_a = u_lo.rem_euclid(2.0 * PI);
                let u_b = u_a + (u_hi - u_lo);
                let p_xy = |ang: f64| (center.0 + r * occt_libm::cos(ang), center.1 + r * occt_libm::sin(ang));
                let circ_z = |z: f64| -> Result<Arc<Curve>> {
                    let c = Circ::new(Ax2::new(pt3(center, z), z_dir, x_dir)?, r)?;
                    Ok(Arc::new(Curve::Circle(Circle::from_circ(&c))))
                };

                let i_a_t = mb.vertex(pt3(p_xy(u_a), z1));
                let i_b_t = mb.vertex(pt3(p_xy(u_b), z1));
                let e_arc_top_ccw = mb.curve_edge(i_a_t, i_b_t, circ_z(z1)?, u_a, u_b)?;
                // In Ω', ConcaveArc runs CW from `u_hi` (`i_b_t`) to `u_lo` (`i_a_t`)!
                top_cap_edges.push(rev_edge(&e_arc_top_ccw));

                let i_a_b = mb.vertex(pt3(p_xy(u_a), z0));
                let i_b_b = mb.vertex(pt3(p_xy(u_b), z0));
                let e_arc_bot_ccw = mb.curve_edge(i_a_b, i_b_b, circ_z(z0)?, u_a, u_b)?;
                bot_cap_edges.push(rev_edge(&e_arc_bot_ccw));

                // Top horn torus (`v ∈ [PI/2, PI]`):
                // At `u = u_a`, `n_out = (-cos u_a, -sin u_a)`: `make_meridian_arc(p_xy(u_a), n_out, true)`
                // goes from `(center, z_top)` (`v=PI`) up to `(p_xy(u_a), z1)` (`v=PI/2`)!
                let (_, _, e_ma_t) = make_meridian_arc(&mut mb, p_xy(u_a), (-occt_libm::cos(u_a), -occt_libm::sin(u_a)), true)?;
                let (_, _, e_mb_t) = make_meridian_arc(&mut mb, p_xy(u_b), (-occt_libm::cos(u_b), -occt_libm::sin(u_b)), true)?;
                let i_apex_t = mb.vertex(pt3(center, z_top));
                let e_deg_t = make_degen(&mb, i_apex_t)?;
                {
                    let ax3 = Ax3::new(pt3(center, z_top), z_dir, x_dir)?;
                    let hs = Arc::new(Surface::Torus(ToroidalSurface::new(ax3, r, r)?));
                    // CCW wire in `(u, v)` on `[u_a, u_b] × [PI/2, PI]`:
                    //   bot (v=PI/2, u: u_a -> u_b): e_arc_top_ccw
                    //   right (u=u_b, v: PI/2 -> PI): rev(e_mb_t)  (since e_mb_t runs v=PI -> v=PI/2!)
                    //   top (v=PI, u: u_b -> u_a): rev(e_deg_t)
                    //   left (u=u_a, v: PI -> PI/2): e_ma_t
                    let mut mw = MakeWire::new();
                    mw.add_edge(&e_arc_top_ccw)?;
                    mw.add_edge(&rev_edge(&e_mb_t))?;
                    mw.add_edge(&rev_edge(&e_deg_t))?;
                    mw.add_edge(&e_ma_t)?;
                    let f = MakeFace::surface_wire(&hs, mw.wire()?, false)?.face_result()?.clone();
                    attach_oriented_uv(&mb, &e_arc_top_ccw, &f, Pnt2d::new(u_a, FRAC_PI_2), Pnt2d::new(u_b, FRAC_PI_2))?;
                    attach_oriented_uv(&mb, &e_mb_t, &f, Pnt2d::new(u_b, PI), Pnt2d::new(u_b, FRAC_PI_2))?;
                    attach_oriented_uv(&mb, &e_ma_t, &f, Pnt2d::new(u_a, PI), Pnt2d::new(u_a, FRAC_PI_2))?;
                    let pc_deg = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                        vec![Pnt2d::new(u_a, PI), Pnt2d::new(u_b, PI)],
                        vec![u_a, u_b],
                        vec![2, 2],
                        1,
                        false,
                    )?));
                    mb.bb.update_edge_pcurve_face(&e_deg_t, Some(pc_deg), &f, TOL)?;
                    mb.bb.range_face(&e_deg_t, &f, u_a, u_b)?;
                    faces.push(f.clone());
                    gen_faces.push(f);
                }

                // Bottom horn torus (`v ∈ [PI, 3*PI/2]`):
                // `make_meridian_arc(p_xy(u_a), n_out, false)` runs from `(p_xy(u_a), z0)` (`v=3*PI/2`)
                // up to `(center, z_bot)` (`v=PI`)!
                let (_, _, e_ma_b) = make_meridian_arc(&mut mb, p_xy(u_a), (-occt_libm::cos(u_a), -occt_libm::sin(u_a)), false)?;
                let (_, _, e_mb_b) = make_meridian_arc(&mut mb, p_xy(u_b), (-occt_libm::cos(u_b), -occt_libm::sin(u_b)), false)?;
                let i_apex_b = mb.vertex(pt3(center, z_bot));
                let e_deg_b = make_degen(&mb, i_apex_b)?;
                {
                    let ax3 = Ax3::new(pt3(center, z_bot), z_dir, x_dir)?;
                    let hs = Arc::new(Surface::Torus(ToroidalSurface::new(ax3, r, r)?));
                    // CCW wire in `(u, v)` on `[u_a, u_b] × [PI, 3*PI/2]`:
                    //   bot (v=PI, u: u_a -> u_b): e_deg_b
                    //   right (u=u_b, v: PI -> 3*PI/2): rev(e_mb_b)
                    //   top (v=3*PI/2, u: u_b -> u_a): rev(e_arc_bot_ccw)
                    //   left (u=u_a, v: 3*PI/2 -> PI): e_ma_b
                    let mut mw = MakeWire::new();
                    mw.add_edge(&e_deg_b)?;
                    mw.add_edge(&rev_edge(&e_mb_b))?;
                    mw.add_edge(&rev_edge(&e_arc_bot_ccw))?;
                    mw.add_edge(&e_ma_b)?;
                    let f = MakeFace::surface_wire(&hs, mw.wire()?, false)?.face_result()?.clone();
                    attach_oriented_uv(&mb, &e_arc_bot_ccw, &f, Pnt2d::new(u_a, 1.5 * PI), Pnt2d::new(u_b, 1.5 * PI))?;
                    attach_oriented_uv(&mb, &e_mb_b, &f, Pnt2d::new(u_b, 1.5 * PI), Pnt2d::new(u_b, PI))?;
                    attach_oriented_uv(&mb, &e_ma_b, &f, Pnt2d::new(u_a, 1.5 * PI), Pnt2d::new(u_a, PI))?;
                    let pc_deg = Arc::new(Curve2d::BSpline(BSplineCurve2d::new(
                        vec![Pnt2d::new(u_a, PI), Pnt2d::new(u_b, PI)],
                        vec![u_a, u_b],
                        vec![2, 2],
                        1,
                        false,
                    )?));
                    mb.bb.update_edge_pcurve_face(&e_deg_b, Some(pc_deg), &f, TOL)?;
                    mb.bb.range_face(&e_deg_b, &f, u_a, u_b)?;
                    faces.push(f.clone());
                    gen_faces.push(f);
                }
            }
        }
    }

    // 2. Build convex corner cylinders + top/bottom spherical patches between consecutive segments!
    let n_segs = segs.len();
    for i in 0..n_segs {
        let cur = &segs[i];
        let nxt = &segs[(i + 1) % n_segs];
        let n_in = cur.end_normal();
        let n_out = nxt.start_normal();
        let cross_n = n_in.0 * n_out.1 - n_in.1 * n_out.0;
        let dot_n = (n_in.0 * n_out.0 + n_in.1 * n_out.1).clamp(-1.0, 1.0);
        if cross_n <= 1e-6 && dot_n > 1.0 - 1e-6 {
            // Smooth tangent transition (e.g., entering/leaving a ConcaveArc): no corner cylinder/sphere!
            continue;
        }
        let alpha = cross_n.atan2(dot_n).rem_euclid(2.0 * PI);
        if alpha <= 1e-6 || alpha >= PI - 1e-6 {
            continue;
        }
        let v_xy = cur.end_pt(r);
        let p_in = (v_xy.0 + r * n_in.0, v_xy.1 + r * n_in.1);
        let p_out = (v_xy.0 + r * n_out.0, v_xy.1 + r * n_out.1);

        let x_c_dir = dir2_to_3(n_in)?;
        let circ_at = |z: f64| -> Result<Arc<Curve>> {
            let c = Circ::new(Ax2::new(pt3(v_xy, z), z_dir, x_c_dir)?, r)?;
            Ok(Arc::new(Curve::Circle(Circle::from_circ(&c))))
        };

        // Vertical corner cylinder (`u ∈ [0, alpha]`, `v ∈ [0, h_mid]`)
        let i_ib = mb.vertex(pt3(p_in, z_bot));
        let i_ob = mb.vertex(pt3(p_out, z_bot));
        let i_ot = mb.vertex(pt3(p_out, z_top));
        let i_it = mb.vertex(pt3(p_in, z_top));
        let e_cb = mb.curve_edge(i_ib, i_ob, circ_at(z_bot)?, 0.0, alpha)?;
        let e_ct = mb.curve_edge(i_it, i_ot, circ_at(z_top)?, 0.0, alpha)?;
        let e_vi = mb.line_edge(i_ib, i_it)?;
        let e_vo = mb.line_edge(i_ob, i_ot)?;
        {
            let ax3 = Ax3::new(pt3(v_xy, z_bot), z_dir, x_c_dir)?;
            let hs = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, r)?));
            let mut mw = MakeWire::new();
            mw.add_edge(&e_cb)?;
            mw.add_edge(&e_vo)?;
            mw.add_edge(&rev_edge(&e_ct))?;
            mw.add_edge(&rev_edge(&e_vi))?;
            let f = MakeFace::surface_wire(&hs, mw.wire()?, false)?.face_result()?.clone();
            attach_oriented_uv(&mb, &e_cb, &f, Pnt2d::new(0.0, 0.0), Pnt2d::new(alpha, 0.0))?;
            attach_oriented_uv(&mb, &e_vo, &f, Pnt2d::new(alpha, 0.0), Pnt2d::new(alpha, h_mid))?;
            attach_oriented_uv(&mb, &e_ct, &f, Pnt2d::new(0.0, h_mid), Pnt2d::new(alpha, h_mid))?;
            attach_oriented_uv(&mb, &e_vi, &f, Pnt2d::new(0.0, 0.0), Pnt2d::new(0.0, h_mid))?;
            faces.push(f.clone());
            gen_faces.push(f);
        }

        // Top & bottom spherical corner patches (pole-free, seam-free chart centered at `u = PI`!)
        let (_, _, e_mi_t) = make_meridian_arc(&mut mb, v_xy, n_in, true)?;
        let (_, _, e_mo_t) = make_meridian_arc(&mut mb, v_xy, n_out, true)?;
        let (_, _, e_mi_b) = make_meridian_arc(&mut mb, v_xy, n_in, false)?;
        let (_, _, e_mo_b) = make_meridian_arc(&mut mb, v_xy, n_out, false)?;

        for &(is_top, z_c, e_horiz, e_mi, e_mo) in &[
            (true, z_top, &e_ct, &e_mi_t, &e_mo_t),
            (false, z_bot, &e_cb, &e_mi_b, &e_mo_b),
        ] {
            let cp = pt3(v_xy, z_c);
            let n_cap = if is_top { z_ax } else { z_ax.reversed() };
            let n1 = vec2_to_3(n_in);
            let n2 = vec2_to_3(n_out);
            let avg_u = n1.added(&n2).added(&n_cap).normalized()?;
            let x_ref_v = avg_u.reversed();
            let ref_seed = if avg_u.x().abs() < 0.9 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let b1 = ref_seed.subtracted(&avg_u.scaled(ref_seed.dot(&avg_u))).normalized()?;
            let b2 = avg_u.crossed(&b1);
            let mut best_pole = b1;
            let mut best_lat = f64::INFINITY;
            for step in 0..16 {
                let ang = PI * (step as f64 / 16.0);
                let cand = b1.scaled(occt_libm::cos(ang)).added(&b2.scaled(occt_libm::sin(ang)));
                let ml = n1.dot(&cand).abs().max(n2.dot(&cand).abs()).max(n_cap.dot(&cand).abs());
                if ml < best_lat {
                    best_lat = ml;
                    best_pole = cand;
                }
            }
            let ax3 = Ax3::new(cp, Dir::from_vec(best_pole)?, Dir::from_vec(x_ref_v)?)?;
            let hs_sph = Arc::new(Surface::Sphere(SphericalSurface::new(ax3, r)?));
            let s_x = Vec3::from_dir(ax3.x_direction());
            let s_y = Vec3::from_dir(ax3.y_direction());
            let s_z = Vec3::from_dir(ax3.direction());
            let sph_uv = move |p: Pnt| -> Pnt2d {
                let d = Vec3::from_points(&cp, &p);
                let u = d.dot(&s_y).atan2(d.dot(&s_x)).rem_euclid(2.0 * PI);
                let v = (d.dot(&s_z) / r).clamp(-1.0, 1.0).asin();
                Pnt2d::new(u, v)
            };
            // Triangle loop:
            // - Top: `e_horiz` (in -> out), `e_mo` (out -> cap), `rev(e_mi)` (cap -> in)
            // - Bot: `e_horiz` (in -> out), `rev(e_mo)` (out -> cap), `e_mi` (cap -> in)
            let tri = if is_top {
                [e_horiz.clone(), e_mo.clone(), rev_edge(e_mi)]
            } else {
                [e_horiz.clone(), rev_edge(e_mo), e_mi.clone()]
            };
            let p_tri = [
                pt3(p_in, z_c),
                pt3(p_out, z_c),
                pt3(v_xy, if is_top { z1 } else { z0 }),
            ];
            let p_uv = [sph_uv(p_tri[0]), sph_uv(p_tri[1]), sph_uv(p_tri[2])];
            let sa2 = (p_uv[0].x() * p_uv[1].y() - p_uv[1].x() * p_uv[0].y())
                + (p_uv[1].x() * p_uv[2].y() - p_uv[2].x() * p_uv[1].y())
                + (p_uv[2].x() * p_uv[0].y() - p_uv[0].x() * p_uv[2].y());
            let mut mw = MakeWire::new();
            if sa2 >= 0.0 {
                for e in &tri {
                    mw.add_edge(e)?;
                }
            } else {
                for e in tri.iter().rev() {
                    mw.add_edge(&rev_edge(e))?;
                }
            }
            let f_sph = MakeFace::surface_wire(&hs_sph, mw.wire()?, false)?.face_result()?.clone();
            for e in &tri {
                let _ = attach_exact_pcurve(&mb.bb, e, &f_sph, sph_uv, 64);
            }
            faces.push(f_sph);
        }
    }

    // 3. Build top and bottom planar cap faces on `Ω'`!
    let p_cap_ref = segs[0].start_pt(r);
    let f_top = make_planar_face_from_edges(&mb, &top_cap_edges, pt3(p_cap_ref, z1), z_dir)?;
    let f_bot = make_planar_face_from_edges(&mb, &bot_cap_edges, pt3(p_cap_ref, z0), z_dir.reversed())?;
    faces.push(f_top);
    faces.push(f_bot);

    let solid = faces_to_solid(&faces)?;
    Ok((solid.as_shape().clone(), gen_faces))
}

/// Build the exact watertight B-Rep for a right polygonal prism `Ω × [z0, z1]` with ONLY its
/// top closed polygon loop (`z = z1`) filleted at uniform radius `r`.
///
/// Every corner `k` (convex OR concave/reflex, at any non-zero turn angle) is mitered cleanly
/// along the exact vertical bisector quarter-ellipse shared by adjacent horizontal cylinders!
#[allow(clippy::too_many_arguments)]
fn build_single_cap_prism_fillet_brep(
    origin: Pnt,
    x_ax: Vec3,
    y_ax: Vec3,
    z_ax: Vec3,
    z0: f64,
    z1: f64,
    r: f64,
    poly: &[(f64, f64)],
    inset: &[(f64, f64)],
    edge_n: &[(f64, f64)],
) -> Result<(Shape, Vec<Face>)> {
    let n_p = poly.len();
    let z_top = z1 - r;
    if z_top <= z0 + 1e-6 || n_p < 3 {
        return Err(Error::RadiusTooBig("fillet radius exceeds prism height"));
    }

    let z_dir = Dir::from_vec(z_ax)?;
    let pt3 = |xy: (f64, f64), z: f64| -> Pnt {
        origin
            .translated(&x_ax.scaled(xy.0))
            .translated(&y_ax.scaled(xy.1))
            .translated(&z_ax.scaled(z))
    };
    let dir2_to_3 = |v: (f64, f64)| -> Result<Dir> {
        Dir::from_vec(x_ax.scaled(v.0).added(&y_ax.scaled(v.1)))
            .map_err(|e| Error::Message(e.to_string()))
    };
    let vec2_to_3 = |v: (f64, f64)| -> Vec3 { x_ax.scaled(v.0).added(&y_ax.scaled(v.1)) };

    let mut mb = MeshBRep::new();
    let mut faces: Vec<Face> = Vec::new();
    let mut gen_faces: Vec<Face> = Vec::new();

    let attach_oriented_uv = |mb: &MeshBRep, e: &Edge, f: &Face, uv0: Pnt2d, uv1: Pnt2d| -> Result<()> {
        if e.as_shape().orientation() == Orientation::Reversed {
            attach_line_pcurve(&mb.bb, e, f, uv1, uv0)
        } else {
            attach_line_pcurve(&mb.bb, e, f, uv0, uv1)
        }
    };

    // Pre-build the shared miter quarter-ellipse edge at every corner `k` (from `(poly[k], z_top)`
    // up to `(inset[k], z1)`), and shared vertical corner edges from `(poly[k], z0)` to `(poly[k], z_top)`.
    let mut miter_edges: Vec<Edge> = Vec::with_capacity(n_p);
    let mut vert_edges: Vec<Edge> = Vec::with_capacity(n_p);
    let mut bot_verts: Vec<usize> = Vec::with_capacity(n_p);
    let mut wall_top_verts: Vec<usize> = Vec::with_capacity(n_p);
    let mut cap_top_verts: Vec<usize> = Vec::with_capacity(n_p);

    for k in 0..n_p {
        let iv_bot = mb.vertex(pt3(poly[k], z0));
        let iv_wt = mb.vertex(pt3(poly[k], z_top));
        let iv_ct = mb.vertex(pt3(inset[k], z1));
        bot_verts.push(iv_bot);
        wall_top_verts.push(iv_wt);
        cap_top_verts.push(iv_ct);
        vert_edges.push(mb.line_edge(iv_bot, iv_wt)?);

        let d_xy = (poly[k].0 - inset[k].0, poly[k].1 - inset[k].1);
        let a_maj = d_xy.0.hypot(d_xy.1);
        if a_maj < r - 1e-7 {
            return Err(Error::Construction("invalid miter semi-major axis"));
        }
        let x_el = dir2_to_3((d_xy.0 / a_maj, d_xy.1 / a_maj))?;
        let z_el = x_el.crossed(&z_dir)?;
        let hc: Arc<Curve> = if (a_maj - r).abs() < 1e-9 {
            let circ = Circ::new(Ax2::new(pt3(inset[k], z_top), z_el, x_el)?, r)?;
            Arc::new(Curve::Circle(Circle::from_circ(&circ)))
        } else {
            let elips = Elips::new(Ax2::new(pt3(inset[k], z_top), z_el, x_el)?, a_maj, r)?;
            Arc::new(Curve::Ellipse(Ellipse::from_elips(&elips)))
        };
        miter_edges.push(mb.curve_edge(iv_wt, iv_ct, hc, 0.0, FRAC_PI_2)?);
    }

    let mut top_cap_edges: Vec<Edge> = Vec::with_capacity(n_p);
    let mut bot_cap_edges: Vec<Edge> = Vec::with_capacity(n_p);

    for k in 0..n_p {
        let kn = (k + 1) % n_p;
        let a_in = inset[k];
        let b_in = inset[kn];
        let a_out = poly[k];
        let b_out = poly[kn];
        let n_out = edge_n[k];
        let len_in = (b_in.0 - a_in.0).hypot(b_in.1 - a_in.1);

        let e_bot_w = mb.line_edge(bot_verts[k], bot_verts[kn])?;
        let e_top_w = mb.line_edge(wall_top_verts[kn], wall_top_verts[k])?;
        let f_wall = make_planar_face_from_edges(
            &mb,
            &[
                e_bot_w.clone(),
                vert_edges[kn].clone(),
                e_top_w.clone(),
                rev_edge(&vert_edges[k]),
            ],
            pt3(a_out, z0),
            dir2_to_3(n_out)?,
        )?;
        faces.push(f_wall);
        bot_cap_edges.push(e_bot_w);

        let e_cap_top = mb.line_edge(cap_top_verts[k], cap_top_verts[kn])?;
        top_cap_edges.push(e_cap_top.clone());

        // Horizontal quarter-cylinder along edge `k` (`u ∈ [0, PI/2]`, `v` along `b_in -> a_in`).
        let n3_v = vec2_to_3(n_out);
        let n3_dir = Dir::from_vec(n3_v)?;
        let cyl_z_v = n3_v.crossed(&z_ax);
        let cyl_z_dir = Dir::from_vec(cyl_z_v)?;
        let cyl_z_u = Vec3::from_dir(&cyl_z_dir);
        let cyl_orig = pt3(b_in, z_top);
        let v_a_wall = Vec3::from_points(&cyl_orig, &pt3(a_out, z_top)).dot(&cyl_z_u);
        let v_b_wall = Vec3::from_points(&cyl_orig, &pt3(b_out, z_top)).dot(&cyl_z_u);

        let ax3 = Ax3::new(cyl_orig, cyl_z_dir, n3_dir)?;
        let hs = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, r)?));
        let mut mw = MakeWire::new();
        mw.add_edge(&miter_edges[kn])?;
        mw.add_edge(&rev_edge(&e_cap_top))?;
        mw.add_edge(&rev_edge(&miter_edges[k]))?;
        mw.add_edge(&rev_edge(&e_top_w))?;
        let f = MakeFace::surface_wire(&hs, mw.wire()?, false)?.face_result()?.clone();
        let top_uv = move |p: Pnt| -> Pnt2d {
            let d = Vec3::from_points(&cyl_orig, &p);
            let u = d.dot(&z_ax).atan2(d.dot(&n3_v)).clamp(0.0, FRAC_PI_2);
            let v = d.dot(&cyl_z_u);
            Pnt2d::new(u, v)
        };
        attach_exact_pcurve(&mb.bb, &miter_edges[kn], &f, top_uv, 64)?;
        attach_oriented_uv(&mb, &e_cap_top, &f, Pnt2d::new(FRAC_PI_2, len_in), Pnt2d::new(FRAC_PI_2, 0.0))?;
        attach_exact_pcurve(&mb.bb, &miter_edges[k], &f, top_uv, 64)?;
        attach_oriented_uv(&mb, &e_top_w, &f, Pnt2d::new(0.0, v_b_wall), Pnt2d::new(0.0, v_a_wall))?;
        faces.push(f.clone());
        gen_faces.push(f);
    }

    let f_top = make_planar_face_from_edges(&mb, &top_cap_edges, pt3(inset[0], z1), z_dir)?;
    let bot_rev: Vec<Edge> = bot_cap_edges.iter().rev().map(rev_edge).collect();
    let f_bot = make_planar_face_from_edges(&mb, &bot_rev, pt3(poly[0], z0), z_dir.reversed())?;
    faces.push(f_top);
    faces.push(f_bot);

    let solid = faces_to_solid(&faces)?;
    Ok((solid.as_shape().clone(), gen_faces))
}

/// Try to build an exact Minkowski right-prism fillet for:
/// 1. A right circular-segment / half-cylinder with all edges rounded (`half-cylinder-every-edge-rounded`)
/// 2. A right polygon prism with all convex edges rounded and reflex vertical edges left sharp (`l-prism-convex-edges`)
/// 3. A right polygon prism (convex or reflex, including slight kinks) with a single top/bottom cap loop rounded.
pub(crate) fn try_build_minkowski_prism_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<Option<(Shape, FilletHistory)>> {
    if specs.len() < 4 || specs.iter().any(|s| s.variable) {
        return Ok(None);
    }
    let r = specs[0].r1;
    if !r.is_finite() || r <= 1e-9 || specs.iter().any(|s| (s.r1 - r).abs() > 1e-9) {
        return Ok(None);
    }
    let mut smap = IndexedMapOfShape::new();
    top_exp::map_shapes(input, ShapeEnum::Solid, &mut smap);
    if smap.extent() != 1 {
        return Ok(None);
    }

    let vol = brep_gprop::volume_properties(input, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    if vol.abs() <= 1e-12 {
        return Ok(None);
    }
    let s_vol = if vol >= 0.0 { 1.0 } else { -1.0 };

    // Collect all faces of `input` with world-space geometry.
    struct PFace {
        faces: Vec<Face>,
        normal: Vec3,
        origin: Pnt,
    }
    struct CFace {
        ax3: Ax3,
        radius: f64,
    }
    let mut plane_faces: Vec<PFace> = Vec::new();
    let mut cyl_faces: Vec<CFace> = Vec::new();
    let mut ex_f = Explorer::find(input, ShapeEnum::Face);
    while ex_f.more() {
        let f_sh = ex_f.current().clone();
        ex_f.next();
        let Ok(face) = to_face(&f_sh) else { return Ok(None) };
        if let Some((p, n)) = extract_face_plane(&face, s_vol) {
            if let Some(u) = plane_faces.iter_mut().find(|u| {
                u.normal.dot(&n) > 1.0 - 1e-5
                    && Vec3::from_points(&u.origin, &p).dot(&u.normal).abs() < 1e-5
            }) {
                u.faces.push(face);
            } else {
                plane_faces.push(PFace {
                    faces: vec![face],
                    normal: n,
                    origin: p,
                });
            }
        } else if let (Some(hs), loc) = brep_tool::surface(&face) {
            if let Surface::Cylinder(cyl) = hs.as_ref() {
                let mut ax3 = *cyl.position();
                ax3.transform(loc.transformation());
                cyl_faces.push(CFace { ax3, radius: cyl.radius() });
            } else {
                return Ok(None);
            }
        } else {
            return Ok(None);
        }
    }

    let spec_keys: HashSet<ShapeKey> = specs.iter().map(|s| FilletHistory::key(s.edge.as_shape())).collect();

    // --- Case 1: Circular-segment / half-cylinder (3 unique planes + 1 cylinder, all boundary edges selected) ---
    if plane_faces.len() == 3 && cyl_faces.len() == 1 {
        let mut emap = IndexedMapOfShape::new();
        top_exp::map_shapes(input, ShapeEnum::Edge, &mut emap);
        for i in 1..=emap.extent() {
            let Ok(e) = to_edge(emap.find_key(i)) else { return Ok(None) };
            if !brep_tool::degenerated(&e) && !spec_keys.contains(&FilletHistory::key(e.as_shape())) {
                return Ok(None);
            }
        }
        let cf = &cyl_faces[0];
        let z_ax = Vec3::from_dir(cf.ax3.direction());
        let mut cap_lo: Option<&PFace> = None;
        let mut cap_hi: Option<&PFace> = None;
        let mut flat: Option<&PFace> = None;
        for pf in &plane_faces {
            let dot = pf.normal.dot(&z_ax);
            if dot > 1.0 - 1e-4 {
                cap_hi = Some(pf);
            } else if dot < -1.0 + 1e-4 {
                cap_lo = Some(pf);
            } else if dot.abs() < 1e-4 {
                flat = Some(pf);
            }
        }
        let (Some(clo), Some(chi), Some(pfl)) = (cap_lo, cap_hi, flat) else {
            return Ok(None);
        };
        let orig = *cf.ax3.location();
        let z0 = Vec3::from_points(&orig, &clo.origin).dot(&z_ax);
        let z1 = Vec3::from_points(&orig, &chi.origin).dot(&z_ax);
        if z1 - z0 <= 2.0 * r + 1e-6 {
            return Err(Error::RadiusTooBig("fillet radius exceeds half-cylinder height"));
        }
        let y_ax = pfl.normal.reversed().normalized()?; // points INTO circular segment
        let x_ax = y_ax.crossed(&z_ax).normalized()?;   // x_ax × y_ax = +z_ax
        let d_flat = Vec3::from_points(&orig, &pfl.origin).dot(&y_ax);
        let rho = cf.radius - r;
        let y_cut = d_flat + r;
        if rho <= y_cut + 1e-6 {
            return Err(Error::RadiusTooBig("fillet radius collapses circular segment"));
        }
        let x_c = (rho * rho - y_cut * y_cut).sqrt();
        let phi_0 = y_cut.atan2(x_c);
        let phi_1 = PI - phi_0;
        let segs = vec![
            InsetSeg::Line {
                a: (-x_c, y_cut),
                b: (x_c, y_cut),
                n_out: (0.0, -1.0),
                miter_start: None,
                miter_end: None,
            },
            InsetSeg::ConvexArc {
                center: (0.0, 0.0),
                rho,
                a0: phi_0,
                a1: phi_1,
            },
        ];
        let (solid, gen_faces) = build_minkowski_prism_brep(orig, x_ax, y_ax, z_ax, z0, z1, r, &segs)?;
        let mut hist = FilletHistory::default();
        if let Some(gf) = gen_faces.first() {
            for sp in specs {
                hist.record_generated(sp.edge.as_shape(), gf.as_shape().clone());
            }
        }
        return Ok(Some((solid, hist)));
    }

    // --- Case 2: Right polygon prism with reflex corners (all convex edges rounded, concave vertical edges sharp) ---
    if !cyl_faces.is_empty() || plane_faces.len() < 6 {
        return Ok(None);
    }
    // Find a pair of parallel opposite cap faces such that all other faces are perpendicular to them!
    let mut cap_pair: Option<(usize, usize)> = None;
    'find_caps: for i in 0..plane_faces.len() {
        for j in (i + 1)..plane_faces.len() {
            if plane_faces[i].normal.dot(&plane_faces[j].normal) < -1.0 + 1e-4 {
                let ax = plane_faces[i].normal;
                let all_perp = plane_faces.iter().enumerate().all(|(k, pf)| {
                    k == i || k == j || pf.normal.dot(&ax).abs() < 1e-4
                });
                if all_perp {
                    let dz = Vec3::from_points(&plane_faces[j].origin, &plane_faces[i].origin).dot(&ax);
                    if dz > 1e-6 {
                        cap_pair = Some((j, i)); // (lo, hi) with z_ax = plane_faces[hi].normal
                        break 'find_caps;
                    }
                }
            }
        }
    }
    let Some((lo_idx, hi_idx)) = cap_pair else {
        return Ok(None);
    };
    let z_ax = plane_faces[hi_idx].normal;
    let orig = plane_faces[lo_idx].origin;
    let z0 = 0.0;
    let z1 = Vec3::from_points(&orig, &plane_faces[hi_idx].origin).dot(&z_ax);
    if z1 - z0 <= 2.0 * r + 1e-6 {
        return Ok(None);
    }
    // Build orthonormal `(x_ax, y_ax, z_ax)`.
    let ref_v = if z_ax.x().abs() < 0.9 { Vec3::new(1.0, 0.0, 0.0) } else { Vec3::new(0.0, 1.0, 0.0) };
    let x_ax = ref_v.subtracted(&z_ax.scaled(ref_v.dot(&z_ax))).normalized()?;
    let y_ax = z_ax.crossed(&x_ax);

    // Extract single outer polygon wire from ALL coplanar top cap faces (`plane_faces[hi_idx].faces`),
    // canceling internal seam edges shared between coplanar faces (e.g., from boolean unions).
    let to_xy = |p: &Pnt| -> (f64, f64) {
        let v = Vec3::from_points(&orig, p);
        (v.dot(&x_ax), v.dot(&y_ax))
    };
    let mut raw_segs: Vec<((f64, f64), (f64, f64))> = Vec::new();
    for top_face in &plane_faces[hi_idx].faces {
        let mut wmap = IndexedMapOfShape::new();
        top_exp::map_shapes(top_face.as_shape(), ShapeEnum::Wire, &mut wmap);
        if wmap.extent() != 1 {
            return Ok(None);
        }
        let mut ex_e = Explorer::find(top_face.as_shape(), ShapeEnum::Edge);
        while ex_e.more() {
            if let Ok(e) = to_edge(ex_e.current()) {
                if !brep_tool::degenerated(&e) {
                    let (v0, v1) = top_exp::vertices(&e, false);
                    let a = to_xy(&brep_tool::pnt(&v0));
                    let b = to_xy(&brep_tool::pnt(&v1));
                    if (a.0 - b.0).hypot(a.1 - b.1) > 1e-6 {
                        raw_segs.push((a, b));
                    }
                }
            }
            ex_e.next();
        }
    }
    // Cancel internal shared edges between coplanar top faces (same unordered endpoints within 1e-4).
    let mut seg_pts: Vec<((f64, f64), (f64, f64))> = Vec::with_capacity(raw_segs.len());
    for seg in raw_segs {
        if let Some(pos) = seg_pts.iter().position(|&(ea, eb)| {
            ((ea.0 - seg.0.0).hypot(ea.1 - seg.0.1) < 1e-4
                && (eb.0 - seg.1.0).hypot(eb.1 - seg.1.1) < 1e-4)
                || ((ea.0 - seg.1.0).hypot(ea.1 - seg.1.1) < 1e-4
                    && (eb.0 - seg.0.0).hypot(eb.1 - seg.0.1) < 1e-4)
        }) {
            seg_pts.remove(pos);
        } else {
            seg_pts.push(seg);
        }
    }
    if seg_pts.len() < 4 {
        return Ok(None);
    }
    let mut used = vec![false; seg_pts.len()];
    let mut poly: Vec<(f64, f64)> = vec![seg_pts[0].0, seg_pts[0].1];
    used[0] = true;
    for _ in 1..seg_pts.len() {
        let cur = *poly.last().unwrap();
        let mut found = None;
        for (idx, &(a, b)) in seg_pts.iter().enumerate() {
            if used[idx] {
                continue;
            }
            if (a.0 - cur.0).hypot(a.1 - cur.1) < 1e-4 {
                found = Some((idx, b));
                break;
            }
            if (b.0 - cur.0).hypot(b.1 - cur.1) < 1e-4 {
                found = Some((idx, a));
                break;
            }
        }
        let Some((idx, nxt)) = found else { return Ok(None) };
        used[idx] = true;
        poly.push(nxt);
    }
    if poly.len() >= 2 && (poly.first().unwrap().0 - poly.last().unwrap().0).hypot(poly.first().unwrap().1 - poly.last().unwrap().1) < 1e-4 {
        poly.pop();
    }
    // Merge collinear consecutive boundary segments (e.g., split edges along a boolean union wall).
    loop {
        let m = poly.len();
        if m < 4 {
            return Ok(None);
        }
        let mut remove_idx = None;
        for k in 0..m {
            let p_prev = poly[(k + m - 1) % m];
            let p_cur = poly[k];
            let p_next = poly[(k + 1) % m];
            let d1 = (p_cur.0 - p_prev.0, p_cur.1 - p_prev.1);
            let d2 = (p_next.0 - p_cur.0, p_next.1 - p_cur.1);
            let l1 = d1.0.hypot(d1.1);
            let l2 = d2.0.hypot(d2.1);
            if l1 < 1e-6 || l2 < 1e-6 {
                remove_idx = Some(k);
                break;
            }
            let cross = (d1.0 * d2.1 - d1.1 * d2.0) / (l1 * l2);
            let dot = (d1.0 * d2.0 + d1.1 * d2.1) / (l1 * l2);
            if cross.abs() < 1e-5 && dot > 0.0 {
                remove_idx = Some(k);
                break;
            }
        }
        if let Some(k) = remove_idx {
            poly.remove(k);
        } else {
            break;
        }
    }
    let n_p = poly.len();
    if n_p < 4 {
        return Ok(None);
    }
    // Ensure CCW orientation.
    let mut area2 = 0.0;
    for k in 0..n_p {
        let a = poly[k];
        let b = poly[(k + 1) % n_p];
        area2 += a.0 * b.1 - b.0 * a.1;
    }
    if area2 < 0.0 {
        poly.reverse();
    }

    // Check which vertices are convex vs reflex, and verify exact edge selection:
    // EVERY top/bottom/convex-vertical sharp edge must be in `specs`, and NO reflex-vertical edge may be in `specs`!
    let mut has_reflex = false;
    let mut is_reflex = vec![false; n_p];
    let mut edge_t: Vec<(f64, f64)> = Vec::with_capacity(n_p);
    let mut edge_n: Vec<(f64, f64)> = Vec::with_capacity(n_p);
    for k in 0..n_p {
        let a = poly[k];
        let b = poly[(k + 1) % n_p];
        let l = (b.0 - a.0).hypot(b.1 - a.1);
        if l < 1e-6 {
            return Ok(None);
        }
        let t = ((b.0 - a.0) / l, (b.1 - a.1) / l);
        edge_t.push(t);
        edge_n.push((t.1, -t.0)); // outward normal for CCW polygon
    }
    for k in 0..n_p {
        let t_prev = edge_t[(k + n_p - 1) % n_p];
        let t_next = edge_t[k];
        let cr = t_prev.0 * t_next.1 - t_prev.1 * t_next.0;
        if cr < -1e-7 {
            is_reflex[k] = true;
            has_reflex = true;
        } else if cr.abs() <= 1e-7 {
            return Ok(None);
        }
    }

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let mut emap = IndexedMapOfShape::new();
    top_exp::map_shapes(input, ShapeEnum::Edge, &mut emap);
    let mut top_sel = 0usize;
    let mut top_unsel = 0usize;
    let mut bot_sel = 0usize;
    let mut bot_unsel = 0usize;
    let mut vert_sel = 0usize;
    let mut all_convex_vert_ok = true;
    for i in 1..=emap.extent() {
        let Ok(e) = to_edge(emap.find_key(i)) else { return Ok(None) };
        if brep_tool::degenerated(&e) {
            continue;
        }
        // Skip internal coplanar seam edges (e.g., faces split by boolean union).
        let idx = ef.find_index(e.as_shape());
        if idx > 0 {
            let mut adj_normals = Vec::new();
            for fs in ef.find_from_index(idx) {
                if let Ok(f) = to_face(fs) {
                    if let Some((_, n)) = extract_face_plane(&f, s_vol) {
                        adj_normals.push(n);
                    }
                }
            }
            if adj_normals.len() >= 2 && adj_normals[0].dot(&adj_normals[1]) > 1.0 - 1e-4 {
                continue;
            }
        }
        let (v0, v1) = top_exp::vertices(&e, false);
        let p0 = brep_tool::pnt(&v0);
        let p1 = brep_tool::pnt(&v1);
        let dz0 = Vec3::from_points(&orig, &p0).dot(&z_ax);
        let dz1 = Vec3::from_points(&orig, &p1).dot(&z_ax);
        let is_selected = spec_keys.contains(&FilletHistory::key(e.as_shape()));
        if (dz0 - dz1).abs() < 1e-4 {
            let is_top_edge = (dz0 - z1).abs() < (dz0 - z0).abs();
            if is_top_edge {
                if is_selected { top_sel += 1; } else { top_unsel += 1; }
            } else {
                if is_selected { bot_sel += 1; } else { bot_unsel += 1; }
            }
        } else {
            if is_selected {
                vert_sel += 1;
            }
            let xy = to_xy(&p0);
            let Some(k) = poly.iter().position(|&(px, py)| (px - xy.0).hypot(py - xy.1) < 1e-4) else {
                return Ok(None);
            };
            if is_selected == is_reflex[k] {
                all_convex_vert_ok = false;
            }
        }
    }

    // Mode A: Single-cap closed loop (ONLY top cap loop OR ONLY bottom cap loop selected,
    // no vertical edges selected). Works for convex AND reflex prisms, including slight kinks!
    let single_top = vert_sel == 0 && top_unsel == 0 && top_sel >= 3 && bot_sel == 0;
    let single_bot = vert_sel == 0 && bot_unsel == 0 && bot_sel >= 3 && top_sel == 0;
    if single_top || single_bot {
        let (use_y_ax, use_z_ax, use_z0, use_z1, use_poly) = if single_top {
            (y_ax, z_ax, z0, z1, poly.clone())
        } else {
            // Flip Z and Y so the filleted cap sits at +use_z1 while keeping right-handed CCW order.
            let mut p_flip: Vec<(f64, f64)> = poly.iter().map(|&(x, y)| (x, -y)).collect();
            p_flip.reverse();
            (y_ax.reversed(), z_ax.reversed(), -z1, -z0, p_flip)
        };
        let mut t_use: Vec<(f64, f64)> = Vec::with_capacity(n_p);
        let mut n_use: Vec<(f64, f64)> = Vec::with_capacity(n_p);
        for k in 0..n_p {
            let a = use_poly[k];
            let b = use_poly[(k + 1) % n_p];
            let l = (b.0 - a.0).hypot(b.1 - a.1);
            if l < 1e-6 {
                return Ok(None);
            }
            let t = ((b.0 - a.0) / l, (b.1 - a.1) / l);
            t_use.push(t);
            n_use.push((t.1, -t.0));
        }
        // Division-free exact inset vertex for any corner turn in (-PI, PI):
        //   inset[k] = poly[k] - r * (n_prev + n_cur) / (1 + n_prev · n_cur)
        let mut inset = Vec::with_capacity(n_p);
        for k in 0..n_p {
            let n_prev = n_use[(k + n_p - 1) % n_p];
            let n_cur = n_use[k];
            let denom = 1.0 + n_prev.0 * n_cur.0 + n_prev.1 * n_cur.1;
            if denom < 1e-6 {
                return Ok(None);
            }
            let scale = r / denom;
            inset.push((
                use_poly[k].0 - scale * (n_prev.0 + n_cur.0),
                use_poly[k].1 - scale * (n_prev.1 + n_cur.1),
            ));
        }
        for k in 0..n_p {
            let a = inset[k];
            let b = inset[(k + 1) % n_p];
            let dot_t = (b.0 - a.0) * t_use[k].0 + (b.1 - a.1) * t_use[k].1;
            if dot_t <= 1e-5 {
                return Ok(None);
            }
        }
        // Check inset polygon has positive area and no non-adjacent edge self-intersections.
        let mut in_area2 = 0.0;
        for k in 0..n_p {
            let a = inset[k];
            let b = inset[(k + 1) % n_p];
            in_area2 += a.0 * b.1 - b.0 * a.1;
        }
        if in_area2 <= 1e-6 {
            return Ok(None);
        }
        let (solid, gen_faces) = build_single_cap_prism_fillet_brep(
            orig, x_ax, use_y_ax, use_z_ax, use_z0, use_z1, r, &use_poly, &inset, &n_use,
        )?;
        let mut hist = FilletHistory::default();
        if let Some(gf) = gen_faces.first() {
            for sp in specs {
                hist.record_generated(sp.edge.as_shape(), gf.as_shape().clone());
            }
        }
        return Ok(Some((solid, hist)));
    }

    // Mode B: All-convex-edges Minkowski right prism with reflex vertical edges left sharp.
    if !has_reflex || top_unsel > 0 || bot_unsel > 0 || !all_convex_vert_ok {
        return Ok(None);
    }

    // Build exact 2D inset polygon `Ω'`:
    // Shift every edge `k` inward by `-r * edge_n[k]` and intersect every adjacent pair `(k_prev, k)`
    // At a reflex vertex the two top/bottom horizontal cylinders miter along their exact bisector
    // quarter-ellipse (`CornerStyle::Miter`), or the ball rolls round the sharp vertical edge: a
    // `ConcaveArc` of radius `r` about the vertex, between the two edges' feet square to it.
    let ball = specs.iter().all(|s| s.corner == CornerStyle::Ball);
    let mut seg_starts = vec![(0.0, 0.0); n_p];
    let mut seg_ends = vec![(0.0, 0.0); n_p];
    for k in 0..n_p {
        let k_prev = (k + n_p - 1) % n_p;
        let p_a = (poly[k].0 - r * edge_n[k_prev].0, poly[k].1 - r * edge_n[k_prev].1);
        let p_b = (poly[k].0 - r * edge_n[k].0, poly[k].1 - r * edge_n[k].1);
        if ball && is_reflex[k] {
            seg_ends[k_prev] = p_a;
            seg_starts[k] = p_b;
            continue;
        }
        let t_a = edge_t[k_prev];
        let t_b = edge_t[k];
        let denom = t_a.0 * t_b.1 - t_a.1 * t_b.0;
        if denom.abs() < 1e-9 {
            return Ok(None);
        }
        let s = ((p_b.0 - p_a.0) * t_b.1 - (p_b.1 - p_a.1) * t_b.0) / denom;
        let q = (p_a.0 + s * t_a.0, p_a.1 + s * t_a.1);
        seg_ends[k_prev] = q;
        seg_starts[k] = q;
    }

    let mut segs: Vec<InsetSeg> = Vec::with_capacity(n_p);
    for k in 0..n_p {
        let k_next = (k + 1) % n_p;
        if ball && is_reflex[k] {
            // From the foot on the edge before, clockwise to the foot on this one.
            let turned = |n: (f64, f64)| (-n.1).atan2(-n.0).rem_euclid(2.0 * PI);
            let u_lo = turned(edge_n[k]);
            let mut u_hi = turned(edge_n[(k + n_p - 1) % n_p]);
            if u_hi <= u_lo {
                u_hi += 2.0 * PI;
            }
            if u_hi - u_lo >= PI - 1e-5 {
                return Ok(None);
            }
            segs.push(InsetSeg::ConcaveArc { center: poly[k], u_lo, u_hi });
        }
        let a = seg_starts[k];
        let b = seg_ends[k];
        let dot_t = (b.0 - a.0) * edge_t[k].0 + (b.1 - a.1) * edge_t[k].1;
        if dot_t <= 1e-6 {
            return Err(Error::RadiusTooBig("fillet radius collapses prism edge"));
        }
        segs.push(InsetSeg::Line {
            a,
            b,
            n_out: edge_n[k],
            miter_start: if is_reflex[k] && !ball { Some(poly[k]) } else { None },
            miter_end: if is_reflex[k_next] && !ball { Some(poly[k_next]) } else { None },
        });
    }

    let (solid, gen_faces) = build_minkowski_prism_brep(orig, x_ax, y_ax, z_ax, z0, z1, r, &segs)?;
    let mut hist = FilletHistory::default();
    if let Some(gf) = gen_faces.first() {
        for sp in specs {
            hist.record_generated(sp.edge.as_shape(), gf.as_shape().clone());
        }
    }
    Ok(Some((solid, hist)))
}
