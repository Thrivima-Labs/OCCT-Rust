// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Exact analytical axisymmetric solid-of-revolution chamfer builder.
//!
//! Handles any closed solid whose faces are coaxial surfaces of revolution
//! (`Plane`, `Cylinder`, `Cone`, `Sphere`) around a common axis `Ax1(O, Z)`,
//! with symmetric, two-distance, or distance-angle chamfers on full circular rims
//! (both convex and concave), measuring spherical distances as exact straight-line
//! chords in the meridional plane (`delta_phi = 2 * asin(d / (2 * R))`).

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_blend::chfids::ChamfMethod;
use occt_brepadaptor::BRepAdaptorCurve;
use occt_brepbuilder::{MakeEdge, MakeSolid};
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, HCurve2d, Line2d};
use occt_geom::{
    Circle, ConicalSurface, Curve, CurveType, CylindricalSurface, HCurve,
    GeomCurve, HSurface, Line, Plane, SphericalSurface, Surface, SurfaceOfRevolution,
};
use occt_gp::{Ax2, Ax3, Circ, Dir, Dir2d, Pln, Pnt, Pnt2d, Vec3};
use occt_gprop::brep_gprop;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::top_loc::Location;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{
    Builder as BRepBuilder, Edge, Explorer, Face, IndexedMapOfShape, Orientation, Shape,
    ShapeEnum, Vertex,
};

use crate::chfi3d::solid_builder::{ChamferEdgeSpec, FilletHistory};
use crate::error::{Error, Result};

const TOL: f64 = 1e-7;

#[derive(Clone, Copy, Debug)]
struct RZ {
    r: f64,
    z: f64,
}

impl RZ {
    fn new(r: f64, z: f64) -> Self {
        Self { r, z }
    }
    fn dist(self, other: Self) -> f64 {
        (self.r - other.r).hypot(self.z - other.z)
    }
}

#[derive(Clone, Debug)]
enum MeridianKind {
    Line,
    SphereArc {
        z_center: f64,
        radius: f64,
        phi_start: f64,
        phi_end: f64,
    },
}

#[derive(Clone, Debug)]
struct MeridianSeg {
    start: RZ,
    end: RZ,
    kind: MeridianKind,
    orig_face: Option<Face>,
    generated_from_edge: Option<Edge>,
}

fn shape_volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .map(|p| p.mass())
        .unwrap_or(0.0)
}

fn make_2d_line(p1: Pnt2d, p2: Pnt2d, t1: f64, t2: f64) -> Result<HCurve2d> {
    let dt = t2 - t1;
    let dx = p2.x() - p1.x();
    let dy = p2.y() - p1.y();
    let len2d = dx.hypot(dy);
    if len2d < 1e-15 || dt.abs() < 1e-15 {
        return Err(Error::Construction("degenerate 2D line pcurve in axisym chamfer"));
    }
    if ((len2d / dt.abs()) - 1.0).abs() < 1e-11 && dt > 0.0 {
        let dir2d = Dir2d::new(dx, dy)?;
        let origin = Pnt2d::new(p1.x() - t1 * dir2d.x(), p1.y() - t1 * dir2d.y());
        Ok(Arc::new(Curve2d::Line(Line2d::from_pnt_dir(origin, dir2d))))
    } else {
        let bs = BSplineCurve2d::new(vec![p1, p2], vec![t1, t2], vec![2, 2], 1, false)?;
        Ok(Arc::new(Curve2d::BSpline(bs)))
    }
}

fn face_surface_world(f: &Face) -> Option<HSurface> {
    let (hs, loc) = brep_tool::surface(f);
    let hs = hs?;
    if loc.is_identity() {
        Some(hs)
    } else {
        hs.transformed(loc.transformation()).ok().map(Arc::new)
    }
}

/// Extract all non-degenerate, non-seam boundary edges of a face (along with all face vertices).
fn face_boundary_circles(
    f: &Face,
    origin: &Pnt,
    z_vec: &Vec3,
    z_dir: &Dir,
) -> Option<(Vec<RZ>, Vec<(Pnt, f64)>)> {
    let mut edge_counts: Vec<(Edge, usize)> = Vec::new();
    let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        if let Ok(e) = to_edge(ex.current()) {
            if !brep_tool::degenerated(&e) {
                if let Some(entry) = edge_counts
                    .iter_mut()
                    .find(|(ee, _)| ee.as_shape().is_same(e.as_shape()))
                {
                    entry.1 += 1;
                } else {
                    edge_counts.push((e, 1));
                }
            }
        }
        ex.next();
    }

    let mut circles = Vec::new();
    for (e, count) in edge_counts {
        if count >= 2 {
            // Seam edge on closed surface of revolution
            continue;
        }
        let bac = BRepAdaptorCurve::new(&e).ok()?;
        if bac.get_type() != CurveType::Circle {
            return None;
        }
        let span = (bac.last_parameter() - bac.first_parameter()).abs();
        if (span - TAU).abs() > 1e-4 {
            return None;
        }
        let c = bac.circle().ok()?;
        if c.axis().direction().dot(z_dir).abs() < 1.0 - 1e-5 {
            return None;
        }
        let dv = Vec3::from_points(origin, c.location());
        let z = dv.dot(z_vec);
        let perp = dv.subtracted(&z_vec.scaled(z));
        if perp.magnitude() > 1e-4 {
            return None;
        }
        circles.push(RZ::new(c.radius(), z));
    }

    let mut vmap = IndexedMapOfShape::new();
    top_exp::map_shapes(f.as_shape(), ShapeEnum::Vertex, &mut vmap);
    let mut verts = Vec::with_capacity(vmap.extent());
    for i in 1..=vmap.extent() {
        if let Ok(v) = occt_topo::topods::vertex(vmap.find_key(i)) {
            verts.push((brep_tool::pnt(&v), brep_tool::tolerance_vertex(&v)));
        }
    }
    Some((circles, verts))
}

/// The sign of an elementary surface's parametric normal (∂S/∂u × ∂S/∂v) against the normal its
/// frame's main direction gives: a left-handed frame (as a revolution may build) turns it over.
fn handedness(pos: &Ax3) -> f64 {
    if pos.direct() {
        1.0
    } else {
        -1.0
    }
}

/// The straight meridian of a surface of revolution: its basis curve when that is a line (through
/// trims) lying in one plane with the axis. `MakeRevol` keeps such a surface as a
/// `SurfaceOfRevolution` where the line is within `Precision::Confusion` of parallel to the axis
/// without being on it (OCCT's `GeomAdaptor_SurfaceOfRevolution::GetType`): a needle-thin cone.
fn straight_meridian(rev: &SurfaceOfRevolution) -> Option<Line> {
    let mut c = rev.basis_curve().as_ref();
    while let Curve::Trimmed(t) = c {
        c = t.basis_curve().as_ref();
    }
    let Curve::Line(l) = c else { return None };
    let a = Vec3::from_dir(rev.direction());
    let d = Vec3::from_dir(l.position().direction());
    let w = Vec3::from_points(rev.location(), l.position().location());
    let n = a.crossed(&d);
    // Coplanar with the axis (or parallel to it).
    if n.magnitude() > 1e-12 && w.dot(&n.normalized().ok()?).abs() > 1e-7 {
        return None;
    }
    Some(*l)
}

/// The unit radial direction of the half-plane a straight meridian lies in.
fn meridian_radial(rev: &SurfaceOfRevolution) -> Option<Vec3> {
    let a = Vec3::from_dir(rev.direction());
    let radial = |p: &Pnt| {
        let dv = Vec3::from_points(rev.location(), p);
        dv.subtracted(&a.scaled(dv.dot(&a)))
    };
    let basis = rev.basis_curve();
    let (f, last) = (basis.first_parameter(), basis.last_parameter());
    let mut best: Option<Vec3> = None;
    for t in [f, 0.5 * (f + last), last] {
        if !t.is_finite() {
            continue;
        }
        let r = radial(&basis.value(t).ok()?);
        if best.as_ref().is_none_or(|b| r.magnitude() > b.magnitude()) {
            best = Some(r);
        }
    }
    best?.normalized().ok()
}

/// Evaluate the outward unit normal `(nr, nz)` of a face `f` at a 3D point `p_test` lying in the
/// `x_dir` meridian half-plane (`phi = 0`).
fn face_outward_normal_rz(
    _f: &Face,
    surf: &HSurface,
    ori_in_solid: Orientation,
    vol_sign: f64,
    p_test: &Pnt,
    x_vec: &Vec3,
    z_vec: &Vec3,
) -> Option<(f64, f64)> {
    let n_geom = match surf.as_ref() {
        Surface::Plane(pl) => {
            Vec3::from_dir(pl.position().direction()).scaled(handedness(pl.position()))
        }
        Surface::Cylinder(cyl) => {
            let loc = cyl.position().location();
            let ax = Vec3::from_dir(cyl.position().direction());
            let dv = Vec3::from_points(loc, p_test);
            let rad = dv.subtracted(&ax.scaled(dv.dot(&ax)));
            rad.normalized().ok()?.scaled(handedness(cyl.position()))
        }
        Surface::Cone(cone) => {
            let pos = cone.position();
            let ax = Vec3::from_dir(pos.direction());
            let dv = Vec3::from_points(pos.location(), p_test);
            let z_l = dv.dot(&ax);
            let rad = dv.subtracted(&ax.scaled(z_l));
            let r_hat = rad.normalized().ok()?;
            let ang = cone.semi_angle();
            // dS/du x dS/dv points along cos(ang) * r_hat - sin(ang) * ax
            r_hat
                .scaled(occt_libm::cos(ang))
                .subtracted(&ax.scaled(occt_libm::sin(ang)))
                .scaled(handedness(pos))
        }
        Surface::Sphere(sph) => {
            let dv = Vec3::from_points(sph.position().location(), p_test);
            dv.normalized().ok()?.scaled(handedness(sph.position()))
        }
        Surface::Revolution(rev) => {
            // S(u, v) = rotation by u about the axis a of the line's point at v: at p_test,
            // dS/du = a × (p − O) = ρ (a × r̂) and dS/dv = (d·a) a + (d·r̂₀) r̂, so
            // dS/du × dS/dv = ρ ((d·a) r̂ − (d·r̂₀) a).
            let l = straight_meridian(rev)?;
            let a = Vec3::from_dir(rev.direction());
            let d = Vec3::from_dir(l.position().direction());
            let r0 = meridian_radial(rev)?;
            let dv = Vec3::from_points(rev.location(), p_test);
            let r_hat = dv.subtracted(&a.scaled(dv.dot(&a))).normalized().ok()?;
            r_hat.scaled(d.dot(&a)).subtracted(&a.scaled(d.dot(&r0))).normalized().ok()?
        }
        _ => return None,
    };
    let s_ori = if ori_in_solid == Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    let n_out = n_geom.scaled(s_ori * vol_sign);
    Some((n_out.dot(x_vec), n_out.dot(z_vec)))
}

/// Compute contact point at exact straight-line distance `d` along `seg` starting from its endpoint
/// (`at_end = true` means stepping backwards from `seg.end` toward `seg.start`;
/// `at_end = false` means stepping forwards from `seg.start` toward `seg.end`).
/// Where a chamfer distance `d` (a chord, in the meridian plane) from the corner reaches along
/// `seg`: the point, its latitude on a sphere, and whether it reaches the segment's far end (within
/// the confusion tolerance), so the chamfer consumes the whole face.
fn step_chord_along_segment(seg: &MeridianSeg, at_end: bool, d: f64) -> Result<(RZ, f64, bool)> {
    if !d.is_finite() || d <= 1e-9 {
        return Err(Error::Domain("chamfer distance must be positive"));
    }
    match seg.kind {
        MeridianKind::Line => {
            let (p0, p1) = if at_end {
                (seg.end, seg.start)
            } else {
                (seg.start, seg.end)
            };
            let len = p0.dist(p1);
            if (d - len).abs() <= TOL {
                return Ok((p1, 0.0, true));
            }
            if d > len {
                return Err(Error::RadiusTooBig("chamfer distance exceeds face extent"));
            }
            let t = d / len;
            let p = RZ::new(p0.r + t * (p1.r - p0.r), p0.z + t * (p1.z - p0.z));
            Ok((p, 0.0, false))
        }
        MeridianKind::SphereArc {
            z_center,
            radius,
            phi_start,
            phi_end,
        } => {
            let (far, phi_far) = if at_end {
                (seg.start, phi_start)
            } else {
                (seg.end, phi_end)
            };
            let near = if at_end { seg.end } else { seg.start };
            // The chord to the far end, against which a distance that consumes the face is told.
            if (d - near.dist(far)).abs() <= TOL {
                return Ok((far, phi_far, true));
            }
            if d >= 2.0 * radius {
                return Err(Error::RadiusTooBig("chamfer distance exceeds sphere diameter"));
            }
            let delta = 2.0 * (d / (2.0 * radius)).asin();
            let span = (phi_end - phi_start).abs();
            if delta >= span {
                return Err(Error::RadiusTooBig("chamfer distance exceeds spherical face extent"));
            }
            let dir_sign = if phi_end >= phi_start { 1.0 } else { -1.0 };
            let phi_new = if at_end {
                phi_end - dir_sign * delta
            } else {
                phi_start + dir_sign * delta
            };
            let p = RZ::new(radius * occt_libm::cos(phi_new), z_center + radius * occt_libm::sin(phi_new));
            Ok((p, phi_new, false))
        }
    }
}

/// Unit tangent vector in `(r, z)` pointing from the junction into `seg`.
fn tangent_into_segment(seg: &MeridianSeg, at_end: bool) -> Result<(f64, f64)> {
    match seg.kind {
        MeridianKind::Line => {
            let (p0, p1) = if at_end {
                (seg.end, seg.start)
            } else {
                (seg.start, seg.end)
            };
            let len = p0.dist(p1);
            if len < 1e-12 {
                return Err(Error::Construction("degenerate meridian segment"));
            }
            Ok(((p1.r - p0.r) / len, (p1.z - p0.z) / len))
        }
        MeridianKind::SphereArc {
            phi_start,
            phi_end,
            ..
        } => {
            let dir_sign = if phi_end >= phi_start { 1.0 } else { -1.0 };
            let (phi, s) = if at_end {
                (phi_end, -dir_sign)
            } else {
                (phi_start, dir_sign)
            };
            let (sin_phi, cos_phi) = occt_libm::sin_cos(phi);
            Ok((-s * sin_phi, s * cos_phi))
        }
    }
}

/// Solve `DistAngle` chamfer: given point `p_ref` on the reference segment at distance `d1` from
/// junction `p_e`, shoot a ray from `p_ref` making angle `angle` with the reference segment's
/// direction toward `p_e` (bending toward the other segment) and intersect with `other_seg`.
fn intersect_bevel_with_segment(
    p_e: RZ,
    p_ref: RZ,
    ref_seg: &MeridianSeg,
    ref_at_end: bool,
    other_seg: &MeridianSeg,
    other_at_end: bool,
    angle: f64,
) -> Result<(RZ, f64, bool)> {
    if !angle.is_finite() || angle <= 0.0 || angle >= PI {
        return Err(Error::Domain("chamfer angle out of range"));
    }
    let t_ref_into = tangent_into_segment(ref_seg, ref_at_end)?;
    let t_ref_to_e = (-t_ref_into.0, -t_ref_into.1);
    let t_other = tangent_into_segment(other_seg, other_at_end)?;
    // Determine which 90-degree rotation of t_ref_to_e points toward t_other
    let cross = t_ref_to_e.0 * t_other.1 - t_ref_to_e.1 * t_other.0;
    let rot_sign = if cross >= 0.0 { 1.0 } else { -1.0 };
    let perp = (-rot_sign * t_ref_to_e.1, rot_sign * t_ref_to_e.0);
    let (sin_a, cos_a) = occt_libm::sin_cos(angle);
    let ray = (
        t_ref_to_e.0 * cos_a + perp.0 * sin_a,
        t_ref_to_e.1 * cos_a + perp.1 * sin_a,
    );

    match other_seg.kind {
        MeridianKind::Line => {
            let (q0, q1) = if other_at_end {
                (other_seg.end, other_seg.start)
            } else {
                (other_seg.start, other_seg.end)
            };
            let dv = (q1.r - q0.r, q1.z - q0.z);
            let det = ray.0 * (-dv.1) - ray.1 * (-dv.0);
            if det.abs() < 1e-12 {
                return Err(Error::Construction("chamfer bevel parallel to adjacent face"));
            }
            let rhs = (q0.r - p_ref.r, q0.z - p_ref.z);
            let s = (rhs.0 * (-dv.1) - rhs.1 * (-dv.0)) / det;
            let u = (ray.0 * rhs.1 - ray.1 * rhs.0) / det;
            let len = dv.0.hypot(dv.1);
            if s <= TOL || u * len <= TOL || (u - 1.0) * len > TOL {
                return Err(Error::RadiusTooBig("dist-angle chamfer exceeds adjacent face"));
            }
            let _ = p_e;
            if ((1.0 - u) * len).abs() <= TOL {
                // The bevel meets the adjacent face's far end: that face is consumed.
                return Ok((q1, 0.0, true));
            }
            let p = RZ::new(q0.r + u * dv.0, q0.z + u * dv.1);
            Ok((p, 0.0, false))
        }
        MeridianKind::SphereArc {
            z_center,
            radius,
            phi_start,
            phi_end,
        } => {
            let ox = p_ref.r;
            let oz = p_ref.z - z_center;
            let b = 2.0 * (ox * ray.0 + oz * ray.1);
            let c = ox * ox + oz * oz - radius * radius;
            let disc = b * b - 4.0 * c;
            if disc < 0.0 {
                return Err(Error::RadiusTooBig("dist-angle chamfer misses spherical face"));
            }
            let sq = disc.sqrt();
            let lo = phi_start.min(phi_end);
            let hi = phi_start.max(phi_end);
            // The arc's far end from the corner: a bevel that meets the sphere there consumes it.
            let (far, phi_far) = if other_at_end {
                (other_seg.start, phi_start)
            } else {
                (other_seg.end, phi_end)
            };
            let mut best: Option<(f64, RZ, f64)> = None;
            for &s in &[0.5 * (-b - sq), 0.5 * (-b + sq)] {
                if s <= TOL {
                    continue;
                }
                let rr = p_ref.r + s * ray.0;
                let zz = p_ref.z + s * ray.1;
                if rr < -TOL {
                    continue;
                }
                let phi = (zz - z_center).atan2(rr.max(0.0));
                let ang_tol = TOL / radius;
                let phi_near = if other_at_end { phi_end } else { phi_start };
                if phi >= lo - ang_tol && phi <= hi + ang_tol && (phi - phi_near).abs() > ang_tol {
                    if best.is_none() || s < best.unwrap().0 {
                        best = Some((s, RZ::new(rr.max(0.0), zz), phi));
                    }
                }
            }
            let Some((_, p, phi)) = best else {
                return Err(Error::RadiusTooBig(
                    "dist-angle chamfer exceeds spherical face extent",
                ));
            };
            if p.dist(far) <= TOL {
                return Ok((far, phi_far, true));
            }
            Ok((p, phi, false))
        }
    }
}

/// Attempt exact axisymmetric circular-rim chamfer on a solid of revolution.
/// Returns `Ok(None)` if the input solid is not a pure coaxial solid of revolution.
pub(crate) fn try_build_axisymmetric_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Result<Option<(Shape, FilletHistory)>> {
    if specs.is_empty() {
        return Ok(None);
    }

    // 1. Check all requested edges are full circles sharing a common revolution axis.
    let mut axis_origin: Option<Pnt> = None;
    let mut axis_dir: Option<Dir> = None;
    let mut spec_rzs: Vec<RZ> = Vec::with_capacity(specs.len());

    for sp in specs {
        let Ok(bac) = BRepAdaptorCurve::new(&sp.edge) else {
            return Ok(None);
        };
        if bac.get_type() != CurveType::Circle {
            return Ok(None);
        }
        let span = (bac.last_parameter() - bac.first_parameter()).abs();
        if (span - TAU).abs() > 1e-4 {
            return Ok(None);
        }
        let c = bac.circle()?;
        let c_dir = *c.axis().direction();
        let c_loc = *c.location();
        if let (Some(o), Some(z)) = (axis_origin, axis_dir) {
            if c_dir.dot(&z).abs() < 1.0 - 1e-5 {
                return Ok(None);
            }
            let zv = Vec3::from_dir(&z);
            let dv = Vec3::from_points(&o, &c_loc);
            let perp = dv.subtracted(&zv.scaled(dv.dot(&zv)));
            if perp.magnitude() > 1e-4 {
                return Ok(None);
            }
            spec_rzs.push(RZ::new(c.radius(), dv.dot(&zv)));
        } else {
            axis_origin = Some(c_loc);
            axis_dir = Some(c_dir);
            spec_rzs.push(RZ::new(c.radius(), 0.0));
        }
    }

    let origin = axis_origin.unwrap();
    let z_dir = axis_dir.unwrap();
    let z_vec = Vec3::from_dir(&z_dir);
    // Pick deterministic X direction perpendicular to Z
    let ref_v = if z_vec.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let x_vec = ref_v.subtracted(&z_vec.scaled(ref_v.dot(&z_vec))).normalized()?;
    let x_dir = Dir::from_vec(x_vec)?;
    let y_vec = z_vec.crossed(&x_vec);
    let y_dir = Dir::from_vec(y_vec)?;

    // Require at least one spherical or conical face so simple cylinders stay on their fast path
    // (or handle all coaxial solids of revolution cleanly, including spheres/cones/cylinders/planes).
    let vol_sign = if shape_volume(input) >= 0.0 { 1.0 } else { -1.0 };

    // 2. Extract every face of the input solid as an exact 2D meridian segment.
    let mut raw_segs: Vec<MeridianSeg> = Vec::new();
    let mut seen_faces = IndexedMapOfShape::new();
    let mut ex_f = Explorer::find(input, ShapeEnum::Face);
    while ex_f.more() {
        let f_shape = ex_f.current().clone();
        ex_f.next();
        if seen_faces.find_index(&f_shape) != 0 {
            continue;
        }
        seen_faces.add(&f_shape);
        let ori_in_solid = f_shape.orientation();
        let Ok(face) = to_face(&f_shape) else {
            return Ok(None);
        };
        let Some(surf) = face_surface_world(&face) else {
            return Ok(None);
        };
        let Some((circles, verts)) = face_boundary_circles(&face, &origin, &z_vec, &z_dir) else {
            return Ok(None);
        };

        let seg = match surf.as_ref() {
            Surface::Plane(pl) => {
                if pl.position().direction().dot(&z_dir).abs() < 1.0 - 1e-5 {
                    return Ok(None);
                }
                let z0 = Vec3::from_points(&origin, pl.position().location()).dot(&z_vec);
                let (r_lo, r_hi) = match circles.len() {
                    1 => (0.0, circles[0].r),
                    2 => (circles[0].r.min(circles[1].r), circles[0].r.max(circles[1].r)),
                    _ => return Ok(None),
                };
                let p_mid = origin
                    .translated(&x_vec.scaled(0.5 * (r_lo + r_hi)))
                    .translated(&z_vec.scaled(z0));
                let Some((_, nz)) = face_outward_normal_rz(
                    &face,
                    &surf,
                    ori_in_solid,
                    vol_sign,
                    &p_mid,
                    &x_vec,
                    &z_vec,
                ) else {
                    return Ok(None);
                };
                // Outward normal is (dz, -dr). So nz < 0 => dr > 0; nz > 0 => dr < 0.
                let (a, b) = if nz < 0.0 {
                    (RZ::new(r_lo, z0), RZ::new(r_hi, z0))
                } else {
                    (RZ::new(r_hi, z0), RZ::new(r_lo, z0))
                };
                MeridianSeg {
                    start: a,
                    end: b,
                    kind: MeridianKind::Line,
                    orig_face: Some(face),
                    generated_from_edge: None,
                }
            }
            Surface::Cylinder(cyl) => {
                if cyl.position().direction().dot(&z_dir).abs() < 1.0 - 1e-5 {
                    return Ok(None);
                }
                let dv = Vec3::from_points(&origin, cyl.position().location());
                let perp = dv.subtracted(&z_vec.scaled(dv.dot(&z_vec)));
                if perp.magnitude() > 1e-4 || circles.len() != 2 {
                    return Ok(None);
                }
                let r = cyl.radius();
                let z_lo = circles[0].z.min(circles[1].z);
                let z_hi = circles[0].z.max(circles[1].z);
                let p_mid = origin
                    .translated(&x_vec.scaled(r))
                    .translated(&z_vec.scaled(0.5 * (z_lo + z_hi)));
                let Some((nr, _)) = face_outward_normal_rz(
                    &face,
                    &surf,
                    ori_in_solid,
                    vol_sign,
                    &p_mid,
                    &x_vec,
                    &z_vec,
                ) else {
                    return Ok(None);
                };
                // Outward normal is (dz, -dr). So nr > 0 => dz > 0; nr < 0 => dz < 0.
                let (a, b) = if nr > 0.0 {
                    (RZ::new(r, z_lo), RZ::new(r, z_hi))
                } else {
                    (RZ::new(r, z_hi), RZ::new(r, z_lo))
                };
                MeridianSeg {
                    start: a,
                    end: b,
                    kind: MeridianKind::Line,
                    orig_face: Some(face),
                    generated_from_edge: None,
                }
            }
            Surface::Cone(cone) => {
                if cone.position().direction().dot(&z_dir).abs() < 1.0 - 1e-5 {
                    return Ok(None);
                }
                let dv = Vec3::from_points(&origin, cone.position().location());
                let perp = dv.subtracted(&z_vec.scaled(dv.dot(&z_vec)));
                if perp.magnitude() > 1e-4 {
                    return Ok(None);
                }
                let (p_a, p_b) = match circles.len() {
                    1 => {
                        let apex_p = cone.apex();
                        let z_ap = Vec3::from_points(&origin, &apex_p).dot(&z_vec);
                        (RZ::new(0.0, z_ap), circles[0])
                    }
                    2 => (circles[0], circles[1]),
                    _ => return Ok(None),
                };
                let p_mid = origin
                    .translated(&x_vec.scaled(0.5 * (p_a.r + p_b.r)))
                    .translated(&z_vec.scaled(0.5 * (p_a.z + p_b.z)));
                let Some((nr, nz)) = face_outward_normal_rz(
                    &face,
                    &surf,
                    ori_in_solid,
                    vol_sign,
                    &p_mid,
                    &x_vec,
                    &z_vec,
                ) else {
                    return Ok(None);
                };
                let cross_dot = (p_b.z - p_a.z) * nr - (p_b.r - p_a.r) * nz;
                let (a, b) = if cross_dot >= 0.0 {
                    (p_a, p_b)
                } else {
                    (p_b, p_a)
                };
                MeridianSeg {
                    start: a,
                    end: b,
                    kind: MeridianKind::Line,
                    orig_face: Some(face),
                    generated_from_edge: None,
                }
            }
            Surface::Revolution(rev) => {
                let Some(l) = straight_meridian(rev) else {
                    return Ok(None);
                };
                if rev.direction().dot(&z_dir).abs() < 1.0 - 1e-5 {
                    return Ok(None);
                }
                let dv = Vec3::from_points(&origin, rev.location());
                let perp = dv.subtracted(&z_vec.scaled(dv.dot(&z_vec)));
                if perp.magnitude() > 1e-4 {
                    return Ok(None);
                }
                let (p_a, p_b) = match circles.len() {
                    1 => {
                        // The other end is where the line meets the axis.
                        let Some(r0) = meridian_radial(rev) else {
                            return Ok(None);
                        };
                        let l0 = l.position().location();
                        let d = Vec3::from_dir(l.position().direction());
                        let w = Vec3::from_points(&origin, l0);
                        let (rw, rd) = (w.dot(&r0), d.dot(&r0));
                        if rd.abs() < 1e-15 {
                            return Ok(None);
                        }
                        let t = -rw / rd;
                        (RZ::new(0.0, w.dot(&z_vec) + t * d.dot(&z_vec)), circles[0])
                    }
                    2 => (circles[0], circles[1]),
                    _ => return Ok(None),
                };
                let p_mid = origin
                    .translated(&x_vec.scaled(0.5 * (p_a.r + p_b.r)))
                    .translated(&z_vec.scaled(0.5 * (p_a.z + p_b.z)));
                let Some((nr, nz)) = face_outward_normal_rz(
                    &face,
                    &surf,
                    ori_in_solid,
                    vol_sign,
                    &p_mid,
                    &x_vec,
                    &z_vec,
                ) else {
                    return Ok(None);
                };
                let cross_dot = (p_b.z - p_a.z) * nr - (p_b.r - p_a.r) * nz;
                let (a, b) = if cross_dot >= 0.0 {
                    (p_a, p_b)
                } else {
                    (p_b, p_a)
                };
                MeridianSeg {
                    start: a,
                    end: b,
                    kind: MeridianKind::Line,
                    orig_face: Some(face),
                    generated_from_edge: None,
                }
            }
            Surface::Sphere(sph) => {
                let dv = Vec3::from_points(&origin, sph.position().location());
                let z_c = dv.dot(&z_vec);
                let perp = dv.subtracted(&z_vec.scaled(z_c));
                if perp.magnitude() > 1e-4 {
                    return Ok(None);
                }
                let r_s = sph.radius();
                let (phi_a, phi_b) = match circles.len() {
                    1 => {
                        let c0 = circles[0];
                        let phi_c = (c0.z - z_c).atan2(c0.r);
                        // Detect which pole (+pi/2 or -pi/2) belongs to this spherical face
                        // A cap bounded by one circle reaches one pole: the face's vertex farthest
                        // from the circle's plane, which must lie on the axis at that pole. Judged
                        // by position, not by a fixed distance, so a cap however small or narrow
                        // is read the same way.
                        let pole = verts
                            .iter()
                            .map(|(vp, vtol)| {
                                let dv = Vec3::from_points(&origin, vp);
                                let zv = dv.dot(&z_vec);
                                let rv = dv.subtracted(&z_vec.scaled(zv)).magnitude();
                                (zv, rv, vtol.max(TOL))
                            })
                            .max_by(|a, b| {
                                (a.0 - c0.z)
                                    .abs()
                                    .partial_cmp(&(b.0 - c0.z).abs())
                                    .unwrap_or(std::cmp::Ordering::Equal)
                            });
                        let Some((z_pole, r_pole, ptol)) = pole else {
                            return Ok(None);
                        };
                        let at = |z: f64| (z_pole - z).abs() <= ptol && r_pole <= ptol;
                        let phi_pole = if at(z_c + r_s) {
                            FRAC_PI_2
                        } else if at(z_c - r_s) {
                            -FRAC_PI_2
                        } else {
                            return Ok(None);
                        };
                        (phi_c.min(phi_pole), phi_c.max(phi_pole))
                    }
                    2 => {
                        let p1 = (circles[0].z - z_c).atan2(circles[0].r);
                        let p2 = (circles[1].z - z_c).atan2(circles[1].r);
                        (p1.min(p2), p1.max(p2))
                    }
                    _ => return Ok(None),
                };
                let phi_mid = 0.5 * (phi_a + phi_b);
                let (sin_mid, cos_mid) = occt_libm::sin_cos(phi_mid);
                let p_mid = origin
                    .translated(&x_vec.scaled(r_s * cos_mid))
                    .translated(&z_vec.scaled(z_c + r_s * sin_mid));
                let Some((nr, nz)) = face_outward_normal_rz(
                    &face,
                    &surf,
                    ori_in_solid,
                    vol_sign,
                    &p_mid,
                    &x_vec,
                    &z_vec,
                ) else {
                    return Ok(None);
                };
                let outward_dot = nr * cos_mid + nz * sin_mid;
                let (ps, pe) = if outward_dot >= 0.0 {
                    (phi_a, phi_b)
                } else {
                    (phi_b, phi_a)
                };
                let (sin_ps, cos_ps) = occt_libm::sin_cos(ps);
                let start = RZ::new((r_s * cos_ps).max(0.0), z_c + r_s * sin_ps);
                let (sin_pe, cos_pe) = occt_libm::sin_cos(pe);
                let end = RZ::new((r_s * cos_pe).max(0.0), z_c + r_s * sin_pe);
                MeridianSeg {
                    start,
                    end,
                    kind: MeridianKind::SphereArc {
                        z_center: z_c,
                        radius: r_s,
                        phi_start: ps,
                        phi_end: pe,
                    },
                    orig_face: Some(face),
                    generated_from_edge: None,
                }
            }
            _ => return Ok(None),
        };
        raw_segs.push(seg);
    }

    if raw_segs.len() < 2 {
        return Ok(None);
    }

    // 3. Order segments into a single connected meridian chain (closed loop or axis-to-axis chain).
    //    Segments are joined nearest end to nearest start; the largest gap allowed scales with the
    //    meridian's extent (and is never under the confusion tolerance), so a solid a ten-thousandth
    //    the size, or one with ends a few millionths apart, chains the same way.
    let extent = raw_segs
        .iter()
        .flat_map(|s| [s.start, s.end])
        .fold(0.0_f64, |m, p| m.max(p.r.abs()).max(p.z.abs()));
    let link_tol = (1e-4 * extent).max(TOL);
    let n = raw_segs.len();
    let start_idx = raw_segs.iter().position(|s| s.start.r <= TOL).unwrap_or(0);
    let mut chain = Vec::with_capacity(n);
    let mut used = vec![false; n];
    chain.push(raw_segs[start_idx].clone());
    used[start_idx] = true;

    while chain.len() < n {
        let cur_end = chain.last().unwrap().end;
        let next = (0..n)
            .filter(|&i| !used[i])
            .min_by(|&a, &b| {
                raw_segs[a]
                    .start
                    .dist(cur_end)
                    .partial_cmp(&raw_segs[b].start.dist(cur_end))
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
        let Some(ni) = next else {
            return Ok(None);
        };
        if raw_segs[ni].start.dist(cur_end) > link_tol {
            return Ok(None);
        }
        used[ni] = true;
        chain.push(raw_segs[ni].clone());
    }

    let is_loop = chain.last().unwrap().end.dist(chain[0].start) < link_tol;
    let is_axis_open = chain[0].start.r <= TOL && chain.last().unwrap().end.r <= TOL;
    if !is_loop && !is_axis_open {
        return Ok(None);
    }

    // 4. Apply each requested chamfer spec at its matching meridian corner.
    for (sp, &sp_rz) in specs.iter().zip(spec_rzs.iter()) {
        // Find index `i` such that `chain[i].end ≈ sp_rz` and `chain[next].start ≈ sp_rz`
        let m = chain.len();
        let mut found_corner: Option<(usize, usize)> = None;
        let mut best_d = link_tol;
        for i in 0..m {
            let next_i = if i + 1 < m {
                i + 1
            } else if is_loop {
                0
            } else {
                continue;
            };
            let d = chain[i].end.dist(sp_rz).max(chain[next_i].start.dist(sp_rz));
            if d < best_d {
                best_d = d;
                found_corner = Some((i, next_i));
            }
        }
        let Some((i_prev, i_next)) = found_corner else {
            return Err(Error::NotDone("chamfer rim vertex not found in meridian chain"));
        };

        // Match ref_face to prev or next segment
        let ref_is_next = sp.ref_face.as_ref().is_some_and(|rf| {
            let matches_next = chain[i_next]
                .orig_face
                .as_ref()
                .is_some_and(|f| f.as_shape().is_same(rf.as_shape()));
            let matches_prev = chain[i_prev]
                .orig_face
                .as_ref()
                .is_some_and(|f| f.as_shape().is_same(rf.as_shape()));
            matches_next && !matches_prev
        });

        let ((p_prev, phi_prev, gone_prev), (p_next, phi_next, gone_next)) = match sp.method {
            ChamfMethod::Sym => (
                step_chord_along_segment(&chain[i_prev], true, sp.d1)?,
                step_chord_along_segment(&chain[i_next], false, sp.d1)?,
            ),
            ChamfMethod::TwoDist => {
                let (d_prev, d_next) = if ref_is_next {
                    (sp.d2, sp.d1)
                } else {
                    (sp.d1, sp.d2)
                };
                (
                    step_chord_along_segment(&chain[i_prev], true, d_prev)?,
                    step_chord_along_segment(&chain[i_next], false, d_next)?,
                )
            }
            ChamfMethod::DistAngle => {
                let p_e = chain[i_prev].end;
                if ref_is_next {
                    let next = step_chord_along_segment(&chain[i_next], false, sp.d1)?;
                    let prev = intersect_bevel_with_segment(
                        p_e,
                        next.0,
                        &chain[i_next],
                        false,
                        &chain[i_prev],
                        true,
                        sp.angle,
                    )?;
                    (prev, next)
                } else {
                    let prev = step_chord_along_segment(&chain[i_prev], true, sp.d1)?;
                    let next = intersect_bevel_with_segment(
                        p_e,
                        prev.0,
                        &chain[i_prev],
                        true,
                        &chain[i_next],
                        false,
                        sp.angle,
                    )?;
                    (prev, next)
                }
            }
        };

        // Trim prev and next segments
        chain[i_prev].end = p_prev;
        if let MeridianKind::SphereArc { ref mut phi_end, .. } = chain[i_prev].kind {
            *phi_end = phi_prev;
        }
        chain[i_next].start = p_next;
        if let MeridianKind::SphereArc { ref mut phi_start, .. } = chain[i_next].kind {
            *phi_start = phi_next;
        }

        // Insert exact bevel segment between p_prev and p_next
        let bevel = MeridianSeg {
            start: p_prev,
            end: p_next,
            kind: MeridianKind::Line,
            orig_face: None,
            generated_from_edge: Some(sp.edge.clone()),
        };
        let (at_prev, at_next) = if i_next == 0 {
            chain.push(bevel);
            (i_prev, 0)
        } else {
            chain.insert(i_next, bevel);
            (i_prev, i_next + 1)
        };
        // A face the chamfer reaches across in full is gone: the bevel runs from (or to) the
        // corner beyond it. Removed from the higher index down so the other stays put.
        let mut gone: Vec<usize> = [(gone_prev, at_prev), (gone_next, at_next)]
            .into_iter()
            .filter_map(|(g, i)| g.then_some(i))
            .collect();
        gone.sort_unstable_by(|a, b| b.cmp(a));
        for i in gone {
            chain.remove(i);
        }
        if chain.len() < 2 {
            return Err(Error::RadiusTooBig("chamfer consumes the whole meridian"));
        }
    }

    // 5. Revolve the updated 2D meridian chain 360 degrees around Ax1(origin, z_dir)
    //    to construct an exact watertight analytic B-Rep solid!
    let bb = BRepBuilder;
    let id = Location::default();
    let nb_segs = chain.len();
    let nb_verts = if is_loop { nb_segs } else { nb_segs + 1 };

    let mut seam_verts: Vec<Vertex> = Vec::with_capacity(nb_verts);
    let mut lat_circles: Vec<Option<Edge>> = Vec::with_capacity(nb_verts);

    for j in 0..nb_verts {
        let rz = if j < nb_segs {
            chain[j].start
        } else {
            chain[nb_segs - 1].end
        };
        let p3 = origin
            .translated(&x_vec.scaled(rz.r))
            .translated(&z_vec.scaled(rz.z));
        let v = bb.make_vertex(&p3, TOL);
        let circ_opt = if rz.r > TOL {
            let c_pt = origin.translated(&z_vec.scaled(rz.z));
            let ax2 = Ax2::new(c_pt, z_dir, x_dir)?;
            let circ = Circ::new(ax2, rz.r)?;
            let hc: HCurve = Arc::new(Curve::Circle(Circle::from_circ(&circ)));
            let mk = MakeEdge::curve_vertices_params(&hc, &v, &v, 0.0, TAU)?;
            Some(mk.edge()?.clone())
        } else {
            None
        };
        seam_verts.push(v);
        lat_circles.push(circ_opt);
    }

    let mut faces: Vec<Face> = Vec::with_capacity(nb_segs);
    let mut hist = FilletHistory::default();

    let make_degen_edge = |v: &Vertex, surf: &HSurface, v_const: f64| -> Result<Edge> {
        let e = bb.make_edge(None, TOL);
        bb.add(e.as_shape(), v.oriented(Orientation::Forward).as_shape())?;
        bb.add(e.as_shape(), v.oriented(Orientation::Reversed).as_shape())?;
        bb.degenerated(&e, true)?;
        bb.range(&e, 0.0, TAU, false)?;
        let pc = make_2d_line(Pnt2d::new(0.0, v_const), Pnt2d::new(TAU, v_const), 0.0, TAU)?;
        bb.update_edge_pcurve(&e, Some(pc), Some(surf), &id, TOL)?;
        bb.same_parameter(&e, true)?;
        bb.same_range(&e, true)?;
        Ok(e)
    };

    for (idx, seg) in chain.iter().enumerate() {
        let ja = idx;
        let jb = if idx + 1 < nb_verts { idx + 1 } else { 0 };
        let a = seg.start;
        let b = seg.end;

        let face = match seg.kind {
            MeridianKind::Line => {
                let dr = b.r - a.r;
                let dz = b.z - a.z;
                if dz.abs() < 1e-8 {
                    // Horizontal planar disk or annulus at z = a.z
                    let z0 = 0.5 * (a.z + b.z);
                    let c_pt = origin.translated(&z_vec.scaled(z0));
                    // Outward normal is (0, -sign(dr)): dr > 0 => -Z, dr < 0 => +Z
                    let n_dir = if dr > 0.0 { z_dir.reversed() } else { z_dir };
                    let pln = Pln::from_pnt_dir(c_pt, n_dir);
                    let hs: HSurface = Arc::new(Surface::Plane(Plane::from_pln(&pln)));

                    let (r_min, r_max, e_min, e_max) = if a.r <= b.r {
                        (a.r, b.r, lat_circles[ja].as_ref(), lat_circles[jb].as_ref())
                    } else {
                        (b.r, a.r, lat_circles[jb].as_ref(), lat_circles[ja].as_ref())
                    };
                    let e_outer = e_max.ok_or(Error::Construction("missing outer circle on plane"))?;
                    // e_outer is CCW around +Z; on Plane(n_dir = +Z) it is Forward, on -Z it is Reversed
                    let outer_ori = if dr < 0.0 {
                        Orientation::Forward
                    } else {
                        Orientation::Reversed
                    };
                    let w_out = bb.make_wire();
                    bb.add(w_out.as_shape(), e_outer.oriented(outer_ori).as_shape())?;
                    w_out.as_shape().set_closed(true);

                    let f = bb.make_face(Some(hs.clone()), TOL);
                    bb.add(f.as_shape(), w_out.as_shape())?;
                    if r_min > TOL {
                        if let Some(e_inner) = e_min {
                            let inner_ori = if dr < 0.0 {
                                Orientation::Reversed
                            } else {
                                Orientation::Forward
                            };
                            let w_in = bb.make_wire();
                            bb.add(w_in.as_shape(), e_inner.oriented(inner_ori).as_shape())?;
                            w_in.as_shape().set_closed(true);
                            bb.add(f.as_shape(), w_in.as_shape())?;
                        }
                    }
                    // Attach exact planar circle pcurves
                    let attach_pln_circ = |e: &Edge, rad: f64| -> Result<()> {
                        let px = Vec3::from_dir(pln.x_axis().direction());
                        let py = Vec3::from_dir(pln.y_axis().direction());
                        let dx_2d = Dir2d::new(x_vec.dot(&px), x_vec.dot(&py))?;
                        let dy_2d = Dir2d::new(y_vec.dot(&px), y_vec.dot(&py))?;
                        let sense = dx_2d.x() * dy_2d.y() - dx_2d.y() * dy_2d.x() >= 0.0;
                        let ax2d = occt_gp::Ax2d::new(Pnt2d::new(0.0, 0.0), dx_2d);
                        let c2d: HCurve2d = Arc::new(Curve2d::Circle(
                            occt_geom::geom2d::Circle2d::new(&ax2d, rad, sense)?,
                        ));
                        bb.update_edge_pcurve(e, Some(c2d), Some(&hs), &id, TOL)?;
                        bb.same_parameter(e, true)?;
                        bb.same_range(e, true)?;
                        Ok(())
                    };
                    attach_pln_circ(e_outer, r_max)?;
                    if r_min > TOL {
                        if let Some(e_inner) = e_min {
                            attach_pln_circ(e_inner, r_min)?;
                        }
                    }
                    f
                } else if dr.abs() < 1e-8 {
                    // Vertical Cylinder wall at r = a.r
                    let r = 0.5 * (a.r + b.r);
                    let (j_lo, j_hi, z_lo, z_hi, flip) = if a.z < b.z {
                        (ja, jb, a.z, b.z, false)
                    } else {
                        (jb, ja, b.z, a.z, true)
                    };
                    let ax3 = Ax3::new(origin, z_dir, x_dir)?;
                    let hs: HSurface = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, r)?));
                    let e_lo = lat_circles[j_lo].as_ref().unwrap();
                    let e_hi = lat_circles[j_hi].as_ref().unwrap();
                    let p_lo = brep_tool::pnt(&seam_verts[j_lo]);
                    let line: HCurve = Arc::new(Curve::Line(Line::from_pnt_dir(p_lo, z_dir)));
                    let e_seam = MakeEdge::curve_vertices_params(
                        &line,
                        &seam_verts[j_lo],
                        &seam_verts[j_hi],
                        0.0,
                        z_hi - z_lo,
                    )?
                    .edge()?
                    .clone();

                    let pc_lo = make_2d_line(Pnt2d::new(0.0, z_lo), Pnt2d::new(TAU, z_lo), 0.0, TAU)?;
                    let pc_hi = make_2d_line(Pnt2d::new(0.0, z_hi), Pnt2d::new(TAU, z_hi), 0.0, TAU)?;
                    let pc_sf = make_2d_line(
                        Pnt2d::new(TAU, z_lo),
                        Pnt2d::new(TAU, z_hi),
                        0.0,
                        z_hi - z_lo,
                    )?;
                    let pc_sr = make_2d_line(
                        Pnt2d::new(0.0, z_lo),
                        Pnt2d::new(0.0, z_hi),
                        0.0,
                        z_hi - z_lo,
                    )?;
                    bb.update_edge_pcurve(e_lo, Some(pc_lo), Some(&hs), &id, TOL)?;
                    bb.update_edge_pcurve(e_hi, Some(pc_hi), Some(&hs), &id, TOL)?;
                    bb.update_edge_pcurves(&e_seam, Some(pc_sf), Some(pc_sr), Some(&hs), &id, TOL)?;
                    bb.same_parameter(&e_seam, true)?;
                    bb.same_range(&e_seam, true)?;

                    let w = bb.make_wire();
                    bb.add(w.as_shape(), e_lo.oriented(Orientation::Forward).as_shape())?;
                    bb.add(w.as_shape(), e_seam.oriented(Orientation::Forward).as_shape())?;
                    bb.add(w.as_shape(), e_hi.oriented(Orientation::Reversed).as_shape())?;
                    bb.add(w.as_shape(), e_seam.oriented(Orientation::Reversed).as_shape())?;
                    w.as_shape().set_closed(true);

                    let f = bb.make_face(Some(hs), TOL);
                    bb.add(f.as_shape(), w.as_shape())?;
                    if flip { f.reversed() } else { f }
                } else {
                    // Slanted ConicalSurface (frustum or closed cone to apex)
                    let (j_lo, j_hi, p_lo_rz, p_hi_rz, flip) = if a.z < b.z {
                        (ja, jb, a, b, false)
                    } else {
                        (jb, ja, b, a, true)
                    };
                    let d_r = p_hi_rz.r - p_lo_rz.r;
                    let d_z = p_hi_rz.z - p_lo_rz.z;
                    let slant = d_r.hypot(d_z);
                    let semi_angle = d_r.atan2(d_z);
                    let base_pt = origin.translated(&z_vec.scaled(p_lo_rz.z));
                    let ax3 = Ax3::new(base_pt, z_dir, x_dir)?;
                    let hs: HSurface = Arc::new(Surface::Cone(ConicalSurface::new(
                        ax3,
                        semi_angle,
                        p_lo_rz.r.max(0.0),
                    )?));

                    let e_lo = if let Some(ref e) = lat_circles[j_lo] {
                        let pc = make_2d_line(Pnt2d::new(0.0, 0.0), Pnt2d::new(TAU, 0.0), 0.0, TAU)?;
                        bb.update_edge_pcurve(e, Some(pc), Some(&hs), &id, TOL)?;
                        e.clone()
                    } else {
                        make_degen_edge(&seam_verts[j_lo], &hs, 0.0)?
                    };
                    let e_hi = if let Some(ref e) = lat_circles[j_hi] {
                        let pc =
                            make_2d_line(Pnt2d::new(0.0, slant), Pnt2d::new(TAU, slant), 0.0, TAU)?;
                        bb.update_edge_pcurve(e, Some(pc), Some(&hs), &id, TOL)?;
                        e.clone()
                    } else {
                        make_degen_edge(&seam_verts[j_hi], &hs, slant)?
                    };

                    let p_lo_3 = brep_tool::pnt(&seam_verts[j_lo]);
                    let p_hi_3 = brep_tool::pnt(&seam_verts[j_hi]);
                    let seam_dir = Dir::from_vec(Vec3::from_points(&p_lo_3, &p_hi_3))?;
                    let line: HCurve = Arc::new(Curve::Line(Line::from_pnt_dir(p_lo_3, seam_dir)));
                    let e_seam = MakeEdge::curve_vertices_params(
                        &line,
                        &seam_verts[j_lo],
                        &seam_verts[j_hi],
                        0.0,
                        slant,
                    )?
                    .edge()?
                    .clone();
                    let pc_sf = make_2d_line(Pnt2d::new(TAU, 0.0), Pnt2d::new(TAU, slant), 0.0, slant)?;
                    let pc_sr = make_2d_line(Pnt2d::new(0.0, 0.0), Pnt2d::new(0.0, slant), 0.0, slant)?;
                    bb.update_edge_pcurves(&e_seam, Some(pc_sf), Some(pc_sr), Some(&hs), &id, TOL)?;
                    bb.same_parameter(&e_seam, true)?;
                    bb.same_range(&e_seam, true)?;

                    let w = bb.make_wire();
                    bb.add(w.as_shape(), e_lo.oriented(Orientation::Forward).as_shape())?;
                    bb.add(w.as_shape(), e_seam.oriented(Orientation::Forward).as_shape())?;
                    bb.add(w.as_shape(), e_hi.oriented(Orientation::Reversed).as_shape())?;
                    bb.add(w.as_shape(), e_seam.oriented(Orientation::Reversed).as_shape())?;
                    w.as_shape().set_closed(true);

                    let f = bb.make_face(Some(hs), TOL);
                    bb.add(f.as_shape(), w.as_shape())?;
                    if flip { f.reversed() } else { f }
                }
            }
            MeridianKind::SphereArc {
                z_center,
                radius,
                phi_start,
                phi_end,
            } => {
                let (j_lo, j_hi, phi_lo, phi_hi, flip) = if phi_start < phi_end {
                    (ja, jb, phi_start, phi_end, false)
                } else {
                    (jb, ja, phi_end, phi_start, true)
                };
                let c_sph = origin.translated(&z_vec.scaled(z_center));
                let ax3 = Ax3::new(c_sph, z_dir, x_dir)?;
                let hs: HSurface =
                    Arc::new(Surface::Sphere(SphericalSurface::new(ax3, radius)?));

                let e_lo = if lat_circles[j_lo].is_some() {
                    let e = lat_circles[j_lo].as_ref().unwrap();
                    let pc =
                        make_2d_line(Pnt2d::new(0.0, phi_lo), Pnt2d::new(TAU, phi_lo), 0.0, TAU)?;
                    bb.update_edge_pcurve(e, Some(pc), Some(&hs), &id, TOL)?;
                    e.clone()
                } else {
                    make_degen_edge(&seam_verts[j_lo], &hs, -FRAC_PI_2)?
                };
                let e_hi = if lat_circles[j_hi].is_some() {
                    let e = lat_circles[j_hi].as_ref().unwrap();
                    let pc =
                        make_2d_line(Pnt2d::new(0.0, phi_hi), Pnt2d::new(TAU, phi_hi), 0.0, TAU)?;
                    bb.update_edge_pcurve(e, Some(pc), Some(&hs), &id, TOL)?;
                    e.clone()
                } else {
                    make_degen_edge(&seam_verts[j_hi], &hs, FRAC_PI_2)?
                };

                // Meridian seam arc in the XZ plane: normal = -y_dir, X = x_dir -> cos(phi)*x + sin(phi)*z!
                let seam_ax2 = Ax2::new(c_sph, y_dir.reversed(), x_dir)?;
                let seam_circ: HCurve =
                    Arc::new(Curve::Circle(Circle::from_circ(&Circ::new(seam_ax2, radius)?)));
                let e_seam = MakeEdge::curve_vertices_params(
                    &seam_circ,
                    &seam_verts[j_lo],
                    &seam_verts[j_hi],
                    phi_lo,
                    phi_hi,
                )?
                .edge()?
                .clone();
                // MakeEdge brings a circle's parameters into [0, 2π), so a seam below the equator
                // runs over (φ_lo + 2π, φ_hi + 2π): its pcurves follow the edge's own range.
                let (t_lo, t_hi) = brep_tool::range(&e_seam);
                let pc_sf =
                    make_2d_line(Pnt2d::new(TAU, phi_lo), Pnt2d::new(TAU, phi_hi), t_lo, t_hi)?;
                let pc_sr =
                    make_2d_line(Pnt2d::new(0.0, phi_lo), Pnt2d::new(0.0, phi_hi), t_lo, t_hi)?;
                bb.update_edge_pcurves(&e_seam, Some(pc_sf), Some(pc_sr), Some(&hs), &id, TOL)?;
                bb.same_parameter(&e_seam, true)?;
                bb.same_range(&e_seam, true)?;

                let w = bb.make_wire();
                bb.add(w.as_shape(), e_lo.oriented(Orientation::Forward).as_shape())?;
                bb.add(w.as_shape(), e_seam.oriented(Orientation::Forward).as_shape())?;
                bb.add(w.as_shape(), e_hi.oriented(Orientation::Reversed).as_shape())?;
                bb.add(w.as_shape(), e_seam.oriented(Orientation::Reversed).as_shape())?;
                w.as_shape().set_closed(true);

                let f = bb.make_face(Some(hs), TOL);
                bb.add(f.as_shape(), w.as_shape())?;
                if flip { f.reversed() } else { f }
            }
        };

        if let Some(ref orig_f) = seg.orig_face {
            hist.record_modified(orig_f.as_shape(), face.as_shape().clone());
        }
        if let Some(ref gen_e) = seg.generated_from_edge {
            hist.record_generated(gen_e.as_shape(), face.as_shape().clone());
        }
        faces.push(face);
    }

    let sh = bb.make_shell();
    for f in &faces {
        bb.add(sh.as_shape(), f.as_shape())?;
    }
    sh.as_shape().set_closed(true);
    let mut solid = MakeSolid::from_shells(&[sh])?.solid().clone().into_shape();
    if shape_volume(&solid) < 0.0 {
        solid = solid.reversed();
    }
    // Any positive volume is a solid: a sector a ten-thousandth the size, or a needle of a
    // millionth of a radian, holds far less than any fixed threshold.
    let volume = shape_volume(&solid);
    if volume.is_nan() || volume <= 0.0 {
        return Err(Error::NotDone("axisymmetric chamfer produced degenerate solid"));
    }

    Ok(Some((solid, hist)))
}
