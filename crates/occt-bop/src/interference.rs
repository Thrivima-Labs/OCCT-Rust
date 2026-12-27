//! Solid interference (`solid_interference`) and boundary normal queries (`boundary_normals`).
//!
//! Native `OCCT-Rust` query entry points built directly on `occt-bop`, `occt-extrema2`,
//! `occt-classify`, `occt-brepbuilder2`, and `occt-gprop`.

use crate::{Common, Error, Result};
use occt_bnd::{BndBox, brep_bnd_lib};
use occt_brepadaptor::brep::BRepAdaptorSurface;
use occt_brepadaptor::surface::SurfaceAdaptor;
use occt_brepbuilder::{MakeFace, MakeVertex};
use occt_brepbuilder2::brep_lib::regularity::SLProps;
use occt_classify::brep_class3d::SolidClassifier;
use occt_extrema2::brep_extrema::{DistShapeShape, SupportType};
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag, GenExtPS};
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{GeomCurve, GeomSurface, Plane, Surface};
use occt_gp::{Dir, Pnt, Vec3 as GpVec, elslib};
use occt_gprop::brep_gprop;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::{Edge, Explorer, Face, Orientation, Shape, ShapeEnum, State, Vertex};
use std::sync::Arc;

/// Result of querying how two solids meet.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolidInterference {
    /// Volume of `a ∩ b` in mm³ (`0.0` when disjoint or touching without overlap).
    pub volume: f64,
    /// Minimum Euclidean distance between `a` and `b` in mm (`0.0` when touching or overlapping).
    pub gap: f64,
}

fn has_solid(s: &Shape) -> bool {
    Explorer::find(s, ShapeEnum::Solid).more()
}

fn shape_bbox(s: &Shape) -> Option<[f64; 6]> {
    let mut b = BndBox::new();
    if brep_bnd_lib::add(s, &mut b, false).is_err() || b.is_void() || b.is_whole() {
        return None;
    }
    let (x0, y0, z0, x1, y1, z1) = b.get().ok()?;
    if x0.is_finite()
        && y0.is_finite()
        && z0.is_finite()
        && x1.is_finite()
        && y1.is_finite()
        && z1.is_finite()
    {
        Some([x0, y0, z0, x1, y1, z1])
    } else {
        None
    }
}

fn bboxes_overlap(a: [f64; 6], b: [f64; 6], pad: f64) -> bool {
    a[0] <= b[3] + pad
        && b[0] <= a[3] + pad
        && a[1] <= b[4] + pad
        && b[1] <= a[4] + pad
        && a[2] <= b[5] + pad
        && b[2] <= a[5] + pad
}

fn any_vertex_inside_solid(outer: &Shape, inner: &Shape, tol: f64) -> bool {
    let mut sex = Explorer::find(outer, ShapeEnum::Solid);
    while sex.more() {
        let solid = sex.current().clone();
        sex.next();
        let Ok(mut cls) = SolidClassifier::new(&solid) else {
            continue;
        };
        let mut vex = Explorer::find(inner, ShapeEnum::Vertex);
        while vex.more() {
            let v = Vertex::from_shape_unchecked(vex.current().clone());
            vex.next();
            let p = bt::pnt(&v);
            if cls.perform(&p, tol).is_ok() && cls.state() == State::In {
                return true;
            }
        }
    }
    false
}

/// Computes how two solids meet: their shared intersection volume and minimum separating gap.
///
/// - Overlapping (or nested) solids return `volume > 0.0, gap = 0.0`.
/// - Touching solids (boundary contact only) return `volume = 0.0, gap = 0.0`.
/// - Disjoint solids return `volume = 0.0, gap = exact distance > 0.0`.
pub fn solid_interference(a: &Shape, b: &Shape) -> Result<SolidInterference> {
    if !has_solid(a) || !has_solid(b) {
        return Ok(SolidInterference {
            volume: 0.0,
            gap: 0.0,
        });
    }

    let dss = DistShapeShape::new(a, b, ExtFlag::Min, ExtAlgo::Grad, 1)
        .map_err(|_| Error::Failed("solid_interference: distance computation failed"))?;
    if !dss.is_done() {
        return Err(Error::Failed("solid_interference: distance not done"));
    }
    let mut gap = dss
        .value()
        .map_err(|_| Error::Failed("solid_interference: distance value unavailable"))?;

    // DistShapeShape only runs SolidClassifier containment when top-level ShapeEnum is
    // Solid/CompSolid; handle Compound-wrapped solids explicitly when bounding boxes overlap.
    if gap > 1e-9 {
        let maybe_nested = match (shape_bbox(a), shape_bbox(b)) {
            (Some(ba), Some(bb)) => bboxes_overlap(ba, bb, 1e-6),
            _ => true,
        };
        if maybe_nested
            && (any_vertex_inside_solid(a, b, 1e-7) || any_vertex_inside_solid(b, a, 1e-7))
        {
            gap = 0.0;
        }
    }

    if gap > 1e-9 {
        return Ok(SolidInterference { volume: 0.0, gap });
    }

    let common = Common::new(a.clone(), b.clone());
    if !common.is_done() {
        return Err(Error::Failed("solid_interference: common boolean failed"));
    }
    let inter = common.shape();
    if !has_solid(inter) {
        return Ok(SolidInterference {
            volume: 0.0,
            gap: 0.0,
        });
    }
    let (props, _) = brep_gprop::volume_properties_full(inter, 1e-9, false)
        .map_err(|_| Error::Failed("solid_interference: volume integration failed"))?;
    let volume = props.mass().max(0.0);
    Ok(SolidInterference { volume, gap: 0.0 })
}

fn face_uv_from_dist(face: &Face, dist: &DistShapeShape) -> Option<(f64, f64)> {
    if !dist.is_done() || dist.nb_solution() < 1 {
        return None;
    }
    match dist.support_type_shape1(1).ok()? {
        SupportType::IsInFace => dist.par_on_face_s1(1).ok(),
        SupportType::IsOnEdge => {
            let sup = dist.support_on_shape1(1).ok()?;
            let edge = Edge::from_shape_unchecked(sup);
            let t = dist.par_on_edge_s1(1).ok()?;
            let (Some(pc), _, _, _) = bt::curve_on_surface(&edge, face) else {
                return None;
            };
            let uv = pc.value(t).ok()?;
            Some((uv.x(), uv.y()))
        }
        SupportType::IsVertex => {
            let sup = dist.support_on_shape1(1).ok()?;
            let vtx = Vertex::from_shape_unchecked(sup);
            let mut ex = Explorer::find(face.as_shape(), ShapeEnum::Edge);
            while ex.more() {
                let edge = Edge::from_shape_unchecked(ex.current().clone());
                ex.next();
                if bt::degenerated(&edge) {
                    continue;
                }
                let vf = top_exp::first_vertex(&edge, false);
                let vl = top_exp::last_vertex(&edge, false);
                let (u0, u1) = bt::range(&edge);
                let param = if vf.as_shape().is_same(vtx.as_shape()) {
                    Some(u0)
                } else if vl.as_shape().is_same(vtx.as_shape()) {
                    Some(u1)
                } else {
                    None
                };
                if let Some(t) = param {
                    if let (Some(pc), _, _, _) = bt::curve_on_surface(&edge, face) {
                        if let Ok(uv) = pc.value(t) {
                            return Some((uv.x(), uv.y()));
                        }
                    }
                }
            }
            None
        }
    }
}

fn project_uv_on_face(face: &Face, p: Pnt) -> Option<(f64, f64)> {
    let bas = BRepAdaptorSurface::new(face, true).ok()?;
    let sa = SurfaceAdaptor::Transformed(Box::new((*bas).clone()));
    let ext = GenExtPS::with_surface(&p, &sa, 32, 32, 1e-9, 1e-9, ExtFlag::Min, ExtAlgo::Grad).ok()?;
    if !ext.is_done() {
        return None;
    }
    let nb = ext.nb_ext().ok()?;
    if nb < 1 {
        return None;
    }
    let mut best = (f64::INFINITY, 0.0, 0.0);
    for i in 1..=nb {
        if let (Ok(d2), Ok(ps)) = (ext.square_distance(i), ext.point(i)) {
            if d2 < best.0 {
                let (u, v) = ps.parameter();
                best = (d2, u, v);
            }
        }
    }
    best.0.is_finite().then_some((best.1, best.2))
}

fn face_outward_normal_at(
    face: &Face,
    p: Pnt,
    uv_hint: Option<(f64, f64)>,
    tol: f64,
) -> Option<[f64; 3]> {
    let (Some(surf), loc) = bt::surface(face) else {
        return None;
    };
    let tr = loc.transformation();
    let pt_local = match tr.inverted() {
        Ok(inv) => p.transformed(&inv),
        Err(_) => p,
    };
    let flip = (face.orientation() == Orientation::Reversed) ^ tr.is_negative();

    let mut n = match surf.as_ref() {
        Surface::Plane(pl) => *pl.axis().direction(),
        Surface::Sphere(sp) => {
            let v = GpVec::from_points(sp.location(), &pt_local);
            let mut d = Dir::from_xyz(v.xyz()).ok()?;
            if !sp.position().direct() {
                d = d.reversed();
            }
            d
        }
        Surface::Cone(cn) => {
            if pt_local.distance(&cn.apex()) <= tol {
                return None;
            }
            let cone = cn.cone().ok()?;
            let (u, v) = elslib::parameters_cone(&cone, &pt_local);
            let props = SLProps::new(&surf, u, v, 1, 1e-9).ok()?;
            props.normal()?
        }
        Surface::Torus(tor) => {
            if (tor.major_radius() - tor.minor_radius()).abs() <= tol
                && pt_local.distance(tor.location()) <= tol
            {
                return None;
            }
            let torus = tor.torus().ok()?;
            let (u, v) = elslib::parameters_torus(&torus, &pt_local);
            let props = SLProps::new(&surf, u, v, 1, 1e-9).ok()?;
            props.normal()?
        }
        Surface::Cylinder(cy) => {
            let (u, v) = elslib::parameters_cylinder(&cy.cylinder(), &pt_local);
            let props = SLProps::new(&surf, u, v, 1, 1e-9).ok()?;
            props.normal()?
        }
        _ => {
            let (u, v) = uv_hint
                .filter(|&(u, v)| {
                    surf.value(u, v)
                        .is_ok_and(|q| q.distance(&pt_local) <= tol * 10.0)
                })
                .or_else(|| project_uv_on_face(face, p))?;
            let props = SLProps::new(&surf, u, v, 1, 1e-9).ok()?;
            if let Some(d) = props.normal() {
                d
            } else {
                let props2 = SLProps::new(&surf, u, v, 2, 1e-9).ok()?;
                props2.normal()?
            }
        }
    };

    n = n.transformed(tr);
    if flip {
        n = n.reversed();
    }
    Some([n.x(), n.y(), n.z()])
}

/// Computes the outward unit normal of a solid at each boundary point.
///
/// - Returns `Some([nx, ny, nz])` where the boundary has a unique outward tangent plane,
///   including at smooth (G1) seams between faces and at sphere poles.
/// - Returns `None` where the point is farther than `tol` from the boundary, at a sharp crease
///   or vertex where adjacent face normals disagree, or at a geometric singularity (cone apex,
///   horn torus pinch point).
pub fn boundary_normals(s: &Shape, points: &[Pnt], tol: f64) -> Result<Vec<Option<[f64; 3]>>> {
    let mut faces: Vec<(Face, Option<[f64; 6]>)> = Vec::new();
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let f = Face::from_shape_unchecked(ex.current().clone());
        ex.next();
        if !faces.iter().any(|(o, _)| o.as_shape().is_same(f.as_shape())) {
            let bb = shape_bbox(f.as_shape());
            faces.push((f, bb));
        }
    }

    let pad = tol.max(1e-6) + 1e-4;
    let mut out = Vec::with_capacity(points.len());
    for &p in points {
        let v = MakeVertex::new(&p).into_shape();
        let mut near: Vec<(&Face, Option<(f64, f64)>)> = Vec::new();
        for (f, bb_opt) in &faces {
            if let Some(bb) = *bb_opt {
                if p.x() < bb[0] - pad
                    || p.x() > bb[3] + pad
                    || p.y() < bb[1] - pad
                    || p.y() > bb[4] + pad
                    || p.z() < bb[2] - pad
                    || p.z() > bb[5] + pad
                {
                    continue;
                }
            }
            if let Ok(dist) = DistShapeShape::new(f.as_shape(), &v, ExtFlag::Min, ExtAlgo::Grad, 1)
            {
                if let Ok(d) = dist.value() {
                    if d <= tol {
                        let uv_hint = face_uv_from_dist(f, &dist);
                        near.push((f, uv_hint));
                    }
                }
            }
        }

        if near.is_empty() {
            out.push(None);
            continue;
        }

        let mut normals: Vec<[f64; 3]> = Vec::with_capacity(near.len());
        let mut singular = false;
        for &(f, uv_hint) in &near {
            if let Some(n) = face_outward_normal_at(f, p, uv_hint, tol) {
                normals.push(n);
            } else {
                singular = true;
                break;
            }
        }
        if singular || normals.is_empty() {
            out.push(None);
            continue;
        }

        if normals.len() == 1 {
            out.push(Some(normals[0]));
            continue;
        }

        // Multiple faces meet at `p`: smooth (G1) seam if all outward normals agree,
        // otherwise a crease (`None`).
        const COS_SMOOTH: f64 = 1.0 - 1e-6; // ~1.4e-3 rad (~0.08 deg)
        let n0 = normals[0];
        let smooth = normals[1..].iter().all(|n| {
            let dot = n0[0] * n[0] + n0[1] * n[1] + n0[2] * n[2];
            dot >= COS_SMOOTH
        });
        if !smooth {
            out.push(None);
            continue;
        }

        let mut sum = [0.0f64; 3];
        for n in &normals {
            sum[0] += n[0];
            sum[1] += n[1];
            sum[2] += n[2];
        }
        let len = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt();
        if len <= 1e-15 {
            out.push(None);
        } else {
            out.push(Some([sum[0] / len, sum[1] / len, sum[2] / len]));
        }
    }
    Ok(out)
}

/// Convenience wrapper for querying the outward unit normal at a single boundary point.
pub fn boundary_normal(s: &Shape, p: Pnt, tol: f64) -> Result<Option<[f64; 3]>> {
    Ok(boundary_normals(s, &[p], tol)?.into_iter().next().flatten())
}

/// Computes the 2D cross-sectional area of a solid cut by the plane through `origin`
/// perpendicular to `normal`, in mm².
pub fn section_area(s: &Shape, origin: Pnt, normal: Dir) -> Result<f64> {
    if !has_solid(s) {
        return Ok(0.0);
    }
    let Some(bb) = shape_bbox(s) else {
        return Ok(0.0);
    };
    let cx = 0.5 * (bb[0] + bb[3]);
    let cy = 0.5 * (bb[1] + bb[4]);
    let cz = 0.5 * (bb[2] + bb[5]);
    let diag = ((bb[3] - bb[0]).powi(2) + (bb[4] - bb[1]).powi(2) + (bb[5] - bb[2]).powi(2))
        .sqrt()
        .max(1.0);
    let half = diag * 1.5;

    // Project bounding-box center onto the plane so the bounded plane face always covers `s`.
    let signed_dist = (cx - origin.x()) * normal.x()
        + (cy - origin.y()) * normal.y()
        + (cz - origin.z()) * normal.z();
    if signed_dist.abs() > diag * 0.6 + 1e-4 {
        return Ok(0.0);
    }
    let proj_center = Pnt::new(
        cx - signed_dist * normal.x(),
        cy - signed_dist * normal.y(),
        cz - signed_dist * normal.z(),
    );
    let plane = Arc::new(Surface::Plane(Plane::from_pnt_dir(proj_center, normal)));
    let plane_face = MakeFace::surface_bounds(&plane, -half, half, -half, half, 1e-7)
        .map_err(|_| Error::Failed("section_area: could not build section plane face"))?
        .face_result()
        .map_err(|_| Error::Failed("section_area: plane face result missing"))?
        .clone();

    let common = Common::new(plane_face.into_shape(), s.clone());
    if !common.is_done() {
        return Err(Error::Failed("section_area: common with plane failed"));
    }
    let cut = common.shape();
    if !Explorer::find(cut, ShapeEnum::Face).more() {
        return Ok(0.0);
    }
    let (props, _) = brep_gprop::surface_properties_full(cut, 1e-9, false)
        .map_err(|_| Error::Failed("section_area: area integration failed"))?;
    Ok(props.mass().max(0.0))
}

fn face_interior_chi(f: &Face) -> i64 {
    let mut wires: Vec<Shape> = Vec::new();
    let mut wex = Explorer::new(f.as_shape(), ShapeEnum::Wire, ShapeEnum::Edge);
    while wex.more() {
        wires.push(wex.current().clone());
        wex.next();
    }
    let nw = wires.len() as i64;
    if nw == 0 {
        return match bt::surface(f) {
            (Some(surf), _) => match surf.as_ref() {
                Surface::Sphere(_) => 2,
                Surface::Torus(_) => 0,
                _ => 2,
            },
            _ => 2,
        };
    }
    if nw == 1 {
        return 1;
    }

    // Multiple wires: account for inter-wire tangencies (shared vertices/edges between distinct
    // wires of the same face). Each vertex shared by k distinct wires contributes +(k - 1) to
    // chi_c(int(F)), and each edge shared by k distinct wires contributes -(k - 1).
    let mut vert_wire_deg: Vec<(Shape, i64)> = Vec::new();
    let mut edge_wire_deg: Vec<(Shape, i64)> = Vec::new();
    for w in &wires {
        let mut w_verts: Vec<Shape> = Vec::new();
        let mut w_edges: Vec<Shape> = Vec::new();
        let mut eex = Explorer::find(w, ShapeEnum::Edge);
        while eex.more() {
            let e = Edge::from_shape_unchecked(eex.current().clone());
            eex.next();
            if bt::degenerated(&e) {
                continue;
            }
            if !w_edges.iter().any(|o| o.is_same(e.as_shape())) {
                w_edges.push(e.as_shape().clone());
            }
            let mut vex = Explorer::find(e.as_shape(), ShapeEnum::Vertex);
            while vex.more() {
                let v = vex.current().clone();
                vex.next();
                if !w_verts.iter().any(|o| o.is_same(&v)) {
                    w_verts.push(v);
                }
            }
        }
        for v in w_verts {
            if let Some((_, c)) = vert_wire_deg.iter_mut().find(|(o, _)| o.is_same(&v)) {
                *c += 1;
            } else {
                vert_wire_deg.push((v, 1));
            }
        }
        for e in w_edges {
            if let Some((_, c)) = edge_wire_deg.iter_mut().find(|(o, _)| o.is_same(&e)) {
                *c += 1;
            } else {
                edge_wire_deg.push((e, 1));
            }
        }
    }
    let delta_v: i64 = vert_wire_deg.iter().map(|(_, c)| *c - 1).sum();
    let delta_e: i64 = edge_wire_deg.iter().map(|(_, c)| *c - 1).sum();
    (2 - nw) + delta_v - delta_e
}

fn orthonormal_frame(axis: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let ref_v = if axis[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u_raw = [
        axis[1] * ref_v[2] - axis[2] * ref_v[1],
        axis[2] * ref_v[0] - axis[0] * ref_v[2],
        axis[0] * ref_v[1] - axis[1] * ref_v[0],
    ];
    let ul = (u_raw[0] * u_raw[0] + u_raw[1] * u_raw[1] + u_raw[2] * u_raw[2]).sqrt();
    let u = [u_raw[0] / ul, u_raw[1] / ul, u_raw[2] / ul];
    let v = [
        axis[1] * u[2] - axis[2] * u[1],
        axis[2] * u[0] - axis[0] * u[2],
        axis[0] * u[1] - axis[1] * u[0],
    ];
    (u, v)
}

fn project_point_onto_face_surface(face: &Face, p: Pnt) -> Option<Pnt> {
    let (Some(surf), loc) = bt::surface(face) else {
        return None;
    };
    let tr = loc.transformation();
    let pt_local = match tr.inverted() {
        Ok(inv) => p.transformed(&inv),
        Err(_) => p,
    };
    let q_local = match surf.as_ref() {
        Surface::Plane(pl) => {
            let o = pl.location();
            let n = pl.axis().direction();
            let d = (pt_local.x() - o.x()) * n.x()
                + (pt_local.y() - o.y()) * n.y()
                + (pt_local.z() - o.z()) * n.z();
            Pnt::new(
                pt_local.x() - d * n.x(),
                pt_local.y() - d * n.y(),
                pt_local.z() - d * n.z(),
            )
        }
        Surface::Cylinder(cy) => {
            let (u, v) = elslib::parameters_cylinder(&cy.cylinder(), &pt_local);
            surf.value(u, v).ok()?
        }
        Surface::Sphere(sp) => {
            let c = sp.location();
            let v = GpVec::from_points(c, &pt_local);
            let len = v.magnitude();
            if len <= 1e-15 {
                return None;
            }
            let r = sp.radius();
            Pnt::new(
                c.x() + r * v.x() / len,
                c.y() + r * v.y() / len,
                c.z() + r * v.z() / len,
            )
        }
        Surface::Cone(cn) => {
            let cone = cn.cone().ok()?;
            let (u, v) = elslib::parameters_cone(&cone, &pt_local);
            surf.value(u, v).ok()?
        }
        Surface::Torus(tor) => {
            let torus = tor.torus().ok()?;
            let (u, v) = elslib::parameters_torus(&torus, &pt_local);
            surf.value(u, v).ok()?
        }
        _ => {
            let (u, v) = project_uv_on_face(face, p)?;
            surf.value(u, v).ok()?
        }
    };
    Some(q_local.transformed(tr))
}

/// Pairs `(id, angle, is_plus)` items in cyclic CCW order around a 2D plane so each `+` item is
/// matched with the immediately following `-` item.
fn cyclic_plus_minus_pairs(items: &[(usize, f64, bool)]) -> Vec<(usize, usize)> {
    let mut sorted = items.to_vec();
    sorted.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| b.2.cmp(&a.2)));
    let mut rem: Vec<(usize, bool)> = sorted.into_iter().map(|(id, _, p)| (id, p)).collect();
    let mut pairs = Vec::with_capacity(rem.len() / 2);
    while rem.len() >= 2 {
        let found = (0..rem.len()).find(|&i| rem[i].1 && !rem[(i + 1) % rem.len()].1);
        let Some(idx) = found else {
            break;
        };
        let next = (idx + 1) % rem.len();
        pairs.push((rem[idx].0, rem[next].0));
        if next > idx {
            rem.remove(next);
            rem.remove(idx);
        } else {
            rem.remove(idx);
            rem.remove(next);
        }
    }
    pairs
}

fn edge_step_point(e: &Edge, from_start: bool) -> Option<Pnt> {
    let (Some(c3d), u0, u1) = bt::curve_transformed(e).ok()? else {
        return None;
    };
    let forward = e.orientation() != Orientation::Reversed;
    let at_u0 = from_start == forward;
    let du = (u1 - u0) * 1e-3;
    let u = if at_u0 { u0 + du } else { u1 - du };
    c3d.value(u).ok()
}

/// Computes the Euler characteristic `chi(S_shell)` of a single closed shell (including any
/// internal non-manifold pinch edges/vertices and inter-wire tangencies) via 2-manifold
/// unpinching `chi(S) = chi(partial M) / 2 - (V(M) - V(S)) + (E(M) - E(S))`.
fn shell_euler_characteristic(shell: &Shape) -> i64 {
    let mut faces: Vec<Face> = Vec::new();
    let mut fex = Explorer::find(shell, ShapeEnum::Face);
    while fex.more() {
        let f = Face::from_shape_unchecked(fex.current().clone());
        fex.next();
        if !faces.iter().any(|o| o.as_shape().is_same(f.as_shape())) {
            faces.push(f);
        }
    }
    if faces.is_empty() {
        return 0;
    }

    let mut edges: Vec<Edge> = Vec::new();
    let mut verts: Vec<Vertex> = Vec::new();
    // Per-edge list of face uses: (face_idx, wire_idx_in_face, accumulated-oriented edge).
    let mut edge_uses: Vec<Vec<(usize, usize, Edge)>> = Vec::new();
    let mut face_chi: i64 = 0;

    for (fi, f) in faces.iter().enumerate() {
        face_chi += face_interior_chi(f);
        let mut wi = 0usize;
        let mut wex = Explorer::new(f.as_shape(), ShapeEnum::Wire, ShapeEnum::Edge);
        while wex.more() {
            let w = wex.current().clone();
            wex.next();
            let mut eex = Explorer::find(&w, ShapeEnum::Edge);
            while eex.more() {
                let e = Edge::from_shape_unchecked(eex.current().clone());
                eex.next();
                if bt::degenerated(&e) {
                    continue;
                }
                let ei = if let Some(idx) = edges.iter().position(|o| o.as_shape().is_same(e.as_shape())) {
                    idx
                } else {
                    let idx = edges.len();
                    edges.push(e.clone());
                    edge_uses.push(Vec::new());
                    let mut vex = Explorer::find(e.as_shape(), ShapeEnum::Vertex);
                    while vex.more() {
                        let v = Vertex::from_shape_unchecked(vex.current().clone());
                        vex.next();
                        if !verts.iter().any(|o| o.as_shape().is_same(v.as_shape())) {
                            verts.push(v);
                        }
                    }
                    idx
                };
                edge_uses[ei].push((fi, wi, e));
            }
            wi += 1;
        }
    }

    // Step 1: Unpinch non-manifold edges (valence > 2) into manifold wedge copies.
    let mut next_copy_id: usize = 0;
    // Per edge use: assigned manifold copy id.
    let mut use_copy_ids: Vec<Vec<usize>> = Vec::with_capacity(edges.len());

    for (ei, uses) in edge_uses.iter().enumerate() {
        if uses.len() <= 2 {
            let cid = next_copy_id;
            next_copy_id += 1;
            use_copy_ids.push(vec![cid; uses.len()]);
            continue;
        }
        let mut assigned = vec![usize::MAX; uses.len()];
        let paired = (|| -> Option<Vec<(usize, usize)>> {
            let (Some(c3d), u0, u1) = bt::curve_transformed(&edges[ei]).ok()? else {
                return None;
            };
            let u_mid = 0.5 * (u0 + u1);
            let d1 = c3d.d1(u_mid).ok()?;
            let t_mag = d1.d1.magnitude();
            if t_mag <= 1e-15 {
                return None;
            }
            let p_mid = d1.p;
            let t_ref = [d1.d1.x() / t_mag, d1.d1.y() / t_mag, d1.d1.z() / t_mag];
            let (u_ax, v_ax) = orthonormal_frame(t_ref);
            let len_est = c3d
                .value(u0)
                .ok()
                .zip(c3d.value(u1).ok())
                .map(|(a, b)| a.distance(&b))
                .unwrap_or(1.0);
            let delta = (len_est * 1e-3).clamp(1e-5, 1e-2);

            let mut items = Vec::with_capacity(uses.len());
            for (ui, &(fi, _, ref e_acc)) in uses.iter().enumerate() {
                let is_plus = e_acc.orientation() == Orientation::Reversed;
                let n = face_outward_normal_at(&faces[fi], p_mid, None, 1e-6)?;
                // In-face direction perpendicular to t_ref:
                // Forward (is_plus = false): N × T_ref; Reversed (is_plus = true): T_ref × N.
                let b_raw = if is_plus {
                    [
                        t_ref[1] * n[2] - t_ref[2] * n[1],
                        t_ref[2] * n[0] - t_ref[0] * n[2],
                        t_ref[0] * n[1] - t_ref[1] * n[0],
                    ]
                } else {
                    [
                        n[1] * t_ref[2] - n[2] * t_ref[1],
                        n[2] * t_ref[0] - n[0] * t_ref[2],
                        n[0] * t_ref[1] - n[1] * t_ref[0],
                    ]
                };
                let bl = (b_raw[0] * b_raw[0] + b_raw[1] * b_raw[1] + b_raw[2] * b_raw[2]).sqrt();
                if bl <= 1e-15 {
                    return None;
                }
                let probe = Pnt::new(
                    p_mid.x() + delta * b_raw[0] / bl,
                    p_mid.y() + delta * b_raw[1] / bl,
                    p_mid.z() + delta * b_raw[2] / bl,
                );
                let q = project_point_onto_face_surface(&faces[fi], probe).unwrap_or(probe);
                let d = [q.x() - p_mid.x(), q.y() - p_mid.y(), q.z() - p_mid.z()];
                let du = d[0] * u_ax[0] + d[1] * u_ax[1] + d[2] * u_ax[2];
                let dv = d[0] * v_ax[0] + d[1] * v_ax[1] + d[2] * v_ax[2];
                items.push((ui, dv.atan2(du), is_plus));
            }
            Some(cyclic_plus_minus_pairs(&items))
        })();

        if let Some(pairs) = paired {
            for (ua, ub) in pairs {
                let cid = next_copy_id;
                next_copy_id += 1;
                assigned[ua] = cid;
                assigned[ub] = cid;
            }
        }
        // Fallback for any unassigned uses: pair remaining by index.
        let mut leftover: Vec<usize> = (0..uses.len()).filter(|&i| assigned[i] == usize::MAX).collect();
        for chunk in leftover.chunks_mut(2) {
            let cid = next_copy_id;
            next_copy_id += 1;
            for &ui in chunk.iter() {
                assigned[ui] = cid;
            }
        }
        use_copy_ids.push(assigned);
    }

    let e_m = next_copy_id as i64;

    // Step 2: Count local 3D solid wedges m(v) around each vertex v in the unpinched boundary.
    // Record per-vertex half-edges: (face_idx, wire_idx, copy_id, e_acc, is_outgoing).
    let mut v_half_edges: Vec<Vec<(usize, usize, usize, Edge, bool)>> = vec![Vec::new(); verts.len()];

    for (ei, uses) in edge_uses.iter().enumerate() {
        for (ui, &(fi, wi, ref e_acc)) in uses.iter().enumerate() {
            let cid = use_copy_ids[ei][ui];
            let vf = top_exp::first_vertex(e_acc, true);
            let vl = top_exp::last_vertex(e_acc, true);
            if !vf.as_shape().is_null() {
                if let Some(vi) = verts.iter().position(|o| o.as_shape().is_same(vf.as_shape())) {
                    v_half_edges[vi].push((fi, wi, cid, e_acc.clone(), true));
                }
            }
            if !vl.as_shape().is_null() {
                if let Some(vi) = verts.iter().position(|o| o.as_shape().is_same(vl.as_shape())) {
                    v_half_edges[vi].push((fi, wi, cid, e_acc.clone(), false));
                }
            }
        }
    }

    fn uf_find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    fn uf_union(p: &mut [usize], a: usize, b: usize) {
        let ra = uf_find(p, a);
        let rb = uf_find(p, b);
        if ra != rb {
            p[ra] = rb;
        }
    }

    let mut v_m: i64 = 0;
    for vi in 0..verts.len() {
        let hes = &v_half_edges[vi];
        let mut local_cids: Vec<usize> = Vec::new();
        for &(_, _, cid, _, _) in hes {
            if !local_cids.contains(&cid) {
                local_cids.push(cid);
            }
        }
        if local_cids.len() <= 1 {
            v_m += 1;
            continue;
        }
        let mut parent: Vec<usize> = (0..local_cids.len()).collect();
        let cid_pos = |c: usize| local_cids.iter().position(|&x| x == c).unwrap();

        // Group half-edges at `vi` by face index.
        let mut by_face: Vec<(usize, Vec<usize>)> = Vec::new();
        for (hi, &(fi, _, _, _, _)) in hes.iter().enumerate() {
            if let Some((_, list)) = by_face.iter_mut().find(|(f, _)| *f == fi) {
                list.push(hi);
            } else {
                by_face.push((fi, vec![hi]));
            }
        }

        let p_v = bt::pnt(&verts[vi]);
        for (fi, hlist) in by_face {
            let first_wi = hes[hlist[0]].1;
            let single_wire = hlist.iter().all(|&hi| hes[hi].1 == first_wi);
            if single_wire || hlist.len() <= 2 {
                // Single wire of `fi` at `vi` (including seam edges on periodic surfaces):
                // all half-edges belong to the same local face interior around `vi`.
                let a = cid_pos(hes[hlist[0]].2);
                for &hi in &hlist[1..] {
                    uf_union(&mut parent, a, cid_pos(hes[hi].2));
                }
                continue;
            }
            // Multiple distinct wires of face `fi` touch at `vi`: pair outgoing/incoming
            // non-seam half-edges in cyclic CCW order around the face outward normal at `p_v`.
            let paired = (|| -> Option<Vec<(usize, usize)>> {
                let n = face_outward_normal_at(&faces[fi], p_v, None, 1e-6)?;
                let (u_ax, v_ax) = orthonormal_frame(n);
                let mut items = Vec::with_capacity(hlist.len());
                for &hi in &hlist {
                    let (_, _, cid, ref e_acc, is_out) = hes[hi];
                    if bt::is_closed_on_face(e_acc, &faces[fi]) {
                        continue;
                    }
                    let q = edge_step_point(e_acc, is_out)?;
                    let d = [q.x() - p_v.x(), q.y() - p_v.y(), q.z() - p_v.z()];
                    let du = d[0] * u_ax[0] + d[1] * u_ax[1] + d[2] * u_ax[2];
                    let dv = d[0] * v_ax[0] + d[1] * v_ax[1] + d[2] * v_ax[2];
                    items.push((cid, dv.atan2(du), is_out));
                }
                if items.len() < 2 {
                    return None;
                }
                Some(cyclic_plus_minus_pairs(&items))
            })();
            if let Some(pairs) = paired {
                for (ca, cb) in pairs {
                    uf_union(&mut parent, cid_pos(ca), cid_pos(cb));
                }
            } else {
                let a = cid_pos(hes[hlist[0]].2);
                for &hi in &hlist[1..] {
                    uf_union(&mut parent, a, cid_pos(hes[hi].2));
                }
            }
        }

        let mut roots = std::collections::HashSet::new();
        for i in 0..local_cids.len() {
            roots.insert(uf_find(&mut parent, i));
        }
        v_m += roots.len() as i64;
    }

    let chi_bdry_m = v_m - e_m + face_chi;
    let chi_m = chi_bdry_m / 2;
    let chi_glue_internal = (v_m - verts.len() as i64) - (e_m - edges.len() as i64);
    chi_m - chi_glue_internal
}

/// Computes the Betti numbers `[b0, b1, b2]` of a solid set:
/// - `b0`: number of connected components (touching solids count as one component)
/// - `b1`: number of tunnels (1-cycles)
/// - `b2`: number of enclosed voids (2-cycles / internal cavity shells)
pub fn betti_numbers(s: &Shape) -> Result<[u64; 3]> {
    let mut solids: Vec<(Shape, Option<[f64; 6]>)> = Vec::new();
    let mut sex = Explorer::find(s, ShapeEnum::Solid);
    while sex.more() {
        let sol = sex.current().clone();
        sex.next();
        if !solids.iter().any(|(o, _)| o.is_same(&sol)) {
            let bb = shape_bbox(&sol);
            solids.push((sol, bb));
        }
    }
    let n = solids.len();
    if n == 0 {
        return Ok([0, 0, 0]);
    }

    let mut chi_solids: i64 = 0;
    let mut b2: u64 = 0;
    for (sol, _) in &solids {
        let mut shells: Vec<Shape> = Vec::new();
        let mut shex = Explorer::find(sol, ShapeEnum::Shell);
        while shex.more() {
            let sh = shex.current().clone();
            shex.next();
            if !shells.iter().any(|o| o.is_same(&sh)) {
                shells.push(sh);
            }
        }
        if shells.len() > 1 {
            b2 += (shells.len() - 1) as u64;
        }
        for sh in &shells {
            chi_solids += shell_euler_characteristic(sh);
        }
    }

    if n == 1 {
        let b0 = 1u64;
        let b1 = (b0 as i64 + b2 as i64 - chi_solids).max(0) as u64;
        return Ok([b0, b1, b2]);
    }

    // Multiple solids: compute connected components `b0` and the inter-solid gluing Euler
    // characteristic (both topological sharing across solids and geometric-only contacts).
    let mut vert_solids: Vec<(Shape, Vec<usize>)> = Vec::new();
    let mut edge_solids: Vec<(Shape, Vec<usize>)> = Vec::new();
    let mut face_solids: Vec<(Face, Vec<usize>)> = Vec::new();
    for (si, (sol, _)) in solids.iter().enumerate() {
        let mut fex = Explorer::find(sol, ShapeEnum::Face);
        while fex.more() {
            let f = Face::from_shape_unchecked(fex.current().clone());
            fex.next();
            if let Some((_, list)) = face_solids.iter_mut().find(|(o, _)| o.as_shape().is_same(f.as_shape())) {
                if !list.contains(&si) {
                    list.push(si);
                }
            } else {
                face_solids.push((f, vec![si]));
            }
        }
        let mut eex = Explorer::find(sol, ShapeEnum::Edge);
        while eex.more() {
            let e = Edge::from_shape_unchecked(eex.current().clone());
            eex.next();
            if bt::degenerated(&e) {
                continue;
            }
            if let Some((_, list)) = edge_solids.iter_mut().find(|(o, _)| o.is_same(e.as_shape())) {
                if !list.contains(&si) {
                    list.push(si);
                }
            } else {
                edge_solids.push((e.as_shape().clone(), vec![si]));
            }
            let mut vex = Explorer::find(e.as_shape(), ShapeEnum::Vertex);
            while vex.more() {
                let v = vex.current().clone();
                vex.next();
                if let Some((_, list)) = vert_solids.iter_mut().find(|(o, _)| o.is_same(&v)) {
                    if !list.contains(&si) {
                        list.push(si);
                    }
                } else {
                    vert_solids.push((v, vec![si]));
                }
            }
        }
    }

    let mut topo_touch = vec![vec![false; n]; n];
    let mut mark_pairs = |list: &[usize]| {
        for a in 0..list.len() {
            for b in (a + 1)..list.len() {
                let (i, j) = (list[a], list[b]);
                topo_touch[i][j] = true;
                topo_touch[j][i] = true;
            }
        }
    };
    let mut dv_inter: i64 = 0;
    for (_, list) in &vert_solids {
        if list.len() > 1 {
            dv_inter += list.len() as i64 - 1;
            mark_pairs(list);
        }
    }
    let mut de_inter: i64 = 0;
    for (_, list) in &edge_solids {
        if list.len() > 1 {
            de_inter += list.len() as i64 - 1;
            mark_pairs(list);
        }
    }
    let mut df_inter: i64 = 0;
    for (f, list) in &face_solids {
        if list.len() > 1 {
            df_inter += (list.len() as i64 - 1) * face_interior_chi(f);
            mark_pairs(list);
        }
    }
    let chi_topo_inter = dv_inter - de_inter + df_inter;

    // Union-Find for connected components across solids (touching solids merge into one component).
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut chi_geom_inter: i64 = 0;
    for i in 0..n {
        for j in (i + 1)..n {
            if topo_touch[i][j] {
                let ri = find(&mut parent, i);
                let rj = find(&mut parent, j);
                if ri != rj {
                    parent[ri] = rj;
                }
                continue;
            }
            let maybe_touch = match (solids[i].1, solids[j].1) {
                (Some(ba), Some(bb)) => bboxes_overlap(ba, bb, 1e-5),
                _ => true,
            };
            if !maybe_touch {
                continue;
            }
            if let Ok(dss) =
                DistShapeShape::new(&solids[i].0, &solids[j].0, ExtFlag::Min, ExtAlgo::Grad, 1)
            {
                if dss.is_done() && dss.value().is_ok_and(|d| d <= 1e-6) {
                    chi_geom_inter += 1;
                    let ri = find(&mut parent, i);
                    let rj = find(&mut parent, j);
                    if ri != rj {
                        parent[ri] = rj;
                    }
                }
            }
        }
    }
    let mut roots = std::collections::HashSet::new();
    for i in 0..n {
        roots.insert(find(&mut parent, i));
    }
    let b0 = roots.len() as u64;
    let chi_total = chi_solids - (chi_topo_inter + chi_geom_inter);
    let b1 = (b0 as i64 + b2 as i64 - chi_total).max(0) as u64;

    Ok([b0, b1, b2])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cut, Fuse};
    use occt_gp::{Ax2, Dir, Pnt};
    use occt_prim::api::{MakeBox, MakeOneAxis};
    use std::f64::consts::PI;

    #[test]
    fn interference_overlap_touch_nested_and_gap() {
        let b1 = MakeBox::new(4.0, 3.0, 2.0).solid().unwrap().into_shape();
        let b2 = MakeBox::from_axes(
            Ax2::new(Pnt::new(2.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
            4.0, 3.0, 2.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let m = solid_interference(&b1, &b2).unwrap();
        assert_eq!(m.gap, 0.0);
        assert!((m.volume - 12.0).abs() < 1e-6, "got vol {}", m.volume);

        // Touching face-to-face.
        let b3 = MakeBox::from_axes(
            Ax2::new(Pnt::new(4.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
            3.0, 3.0, 2.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let m_touch = solid_interference(&b1, &b3).unwrap();
        assert_eq!(m_touch.volume, 0.0);
        assert_eq!(m_touch.gap, 0.0);

        // Tiny gap 1e-6 mm.
        let b4 = MakeBox::from_axes(
            Ax2::new(Pnt::new(4.0 + 1e-6, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
            3.0, 3.0, 2.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let m_gap = solid_interference(&b1, &b4).unwrap();
        assert_eq!(m_gap.volume, 0.0);
        assert!((m_gap.gap - 1e-6).abs() < 1e-9, "got gap {}", m_gap.gap);

        // Sphere nested completely inside a box.
        let outer = MakeBox::new(6.0, 6.0, 6.0).solid().unwrap().into_shape();
        let inner = MakeOneAxis::sphere_axes(
            Ax2::new(Pnt::new(3.0, 3.0, 3.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
            1.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let m_nested = solid_interference(&outer, &inner).unwrap();
        assert_eq!(m_nested.gap, 0.0);
        assert!((m_nested.volume - 4.0 / 3.0 * PI).abs() < 1e-5, "got vol {}", m_nested.volume);
    }

    #[test]
    fn boundary_normals_faces_creases_poles_and_apex() {
        let b = MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().into_shape();
        let pts = [
            Pnt::new(5.0, 10.0, 30.0),  // top face -> [0, 0, 1]
            Pnt::new(0.0, 0.0, 15.0),   // edge crease -> None
            Pnt::new(0.0, 0.0, 0.0),    // corner vertex -> None
            Pnt::new(5.0, 10.0, 15.0),  // interior (off boundary) -> None
        ];
        let res = boundary_normals(&b, &pts, 1e-6).unwrap();
        assert!((res[0].unwrap()[2] - 1.0).abs() < 1e-9);
        assert!(res[1].is_none());
        assert!(res[2].is_none());
        assert!(res[3].is_none());

        // Sphere north pole has a well-defined tangent plane [0, 0, 1].
        let sp = MakeOneAxis::sphere(5.0).solid().unwrap().into_shape();
        let n_pole = boundary_normal(&sp, Pnt::new(0.0, 0.0, 5.0), 1e-6).unwrap();
        assert!((n_pole.unwrap()[2] - 1.0).abs() < 1e-9);

        // Cone apex has no normal -> None.
        let cone = MakeOneAxis::cone(4.0, 0.0, 8.0).unwrap().solid().unwrap().into_shape();
        assert!(boundary_normal(&cone, Pnt::new(0.0, 0.0, 8.0), 1e-6).unwrap().is_none());
    }

    #[test]
    fn betti_and_section_area_basic() {
        let b = MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().into_shape();
        assert_eq!(betti_numbers(&b).unwrap(), [1, 0, 0]);

        let tor = MakeOneAxis::torus(10.0, 2.0).solid().unwrap().into_shape();
        assert_eq!(betti_numbers(&tor).unwrap(), [1, 1, 0]);

        // Box with through-hole -> [1, 1, 0].
        let cyl = MakeOneAxis::cylinder_axes(
            Ax2::new(Pnt::new(5.0, 10.0, -1.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
            2.0,
            32.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let drilled = Cut::new(b.clone(), cyl).shape().clone();
        assert_eq!(betti_numbers(&drilled).unwrap(), [1, 1, 0]);

        // Box with internal cavity -> [1, 0, 1].
        let cavity = MakeOneAxis::sphere_axes(
            Ax2::new(Pnt::new(5.0, 10.0, 15.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
            2.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let hollow = Cut::new(b.clone(), cavity).shape().clone();
        assert_eq!(betti_numbers(&hollow).unwrap(), [1, 0, 1]);

        // Two disjoint boxes -> [2, 0, 0].
        let b2 = MakeBox::from_axes(
            Ax2::new(Pnt::new(20.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
            5.0, 5.0, 5.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let two = Fuse::new(b.clone(), b2).shape().clone();
        assert_eq!(betti_numbers(&two).unwrap(), [2, 0, 0]);

        // Section area of 10x20x30 box at z=15 -> 200.0; of drilled box -> 200 - pi*4.
        let a_box = section_area(&b, Pnt::new(0.0, 0.0, 15.0), Dir::new(0.0, 0.0, 1.0).unwrap()).unwrap();
        assert!((a_box - 200.0).abs() < 1e-6, "got area {a_box}");
        let a_drill = section_area(&drilled, Pnt::new(0.0, 0.0, 15.0), Dir::new(0.0, 0.0, 1.0).unwrap()).unwrap();
        assert!((a_drill - (200.0 - 4.0 * PI)).abs() < 1e-5, "got area {a_drill}");
    }

    #[test]
    fn betti_non_manifold_flush_bore_and_void_touching_skin() {
        // Flush bore tangent to top face:
        // union is a single ball-like solid [1, 0, 0] with multi-wire vertex tangencies;
        // difference has a non-manifold pinch edge along the top tangency line and still [1, 1, 0].
        let block = MakeBox::new(8.0, 6.0, 5.0).solid().unwrap().into_shape();
        let bore = MakeOneAxis::cylinder_axes(
            Ax2::new(
                Pnt::new(-1.0, 3.0, 3.5),
                Dir::new(1.0, 0.0, 0.0).unwrap(),
                Dir::new(0.0, 1.0, 0.0).unwrap(),
            )
            .unwrap(),
            1.5,
            10.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let u = Fuse::new(block.clone(), bore.clone()).shape().clone();
        let d = Cut::new(block, bore).shape().clone();
        assert_eq!(betti_numbers(&u).unwrap(), [1, 0, 0]);
        assert_eq!(betti_numbers(&d).unwrap(), [1, 1, 0]);

        // 10x10x8 prism minus cylinder of radius 5 height 8 touching all four sides:
        // four corner solids joined in a 4-cycle along 4 vertical edges -> [1, 1, 0].
        let bx = MakeBox::new(10.0, 10.0, 8.0).solid().unwrap().into_shape();
        let cy = MakeOneAxis::cylinder_axes(
            Ax2::new(
                Pnt::new(5.0, 5.0, 0.0),
                Dir::new(0.0, 0.0, 1.0).unwrap(),
                Dir::new(1.0, 0.0, 0.0).unwrap(),
            )
            .unwrap(),
            5.0,
            8.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let ring = Cut::new(bx, cy).shape().clone();
        assert_eq!(betti_numbers(&ring).unwrap(), [1, 1, 0]);

        // Cube of 10 minus ball of radius 5 touching all 6 faces -> [1, 0, 1].
        let cube = MakeBox::new(10.0, 10.0, 10.0).solid().unwrap().into_shape();
        let ball = MakeOneAxis::sphere_axes(
            Ax2::new(
                Pnt::new(5.0, 5.0, 5.0),
                Dir::new(0.0, 0.0, 1.0).unwrap(),
                Dir::new(1.0, 0.0, 0.0).unwrap(),
            )
            .unwrap(),
            5.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let v_ball = Cut::new(cube.clone(), ball).shape().clone();
        assert_eq!(betti_numbers(&v_ball).unwrap(), [1, 0, 1]);

        // Cube of 10 minus internal rod touching x=0 along a line -> [1, 0, 1].
        let rod = MakeOneAxis::cylinder_axes(
            Ax2::new(
                Pnt::new(2.0, 2.0, 5.0),
                Dir::new(0.0, 1.0, 0.0).unwrap(),
                Dir::new(1.0, 0.0, 0.0).unwrap(),
            )
            .unwrap(),
            2.0,
            6.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let v_rod = Cut::new(cube, rod).shape().clone();
        assert_eq!(betti_numbers(&v_rod).unwrap(), [1, 0, 1]);
    }
}
