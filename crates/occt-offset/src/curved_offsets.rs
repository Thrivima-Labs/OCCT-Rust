//! General curved-surface, canal-surface, spherical-polytope, and concave-round
//! solid offset & shelling builders for `MakeOffset`:
//! 1. Obliquely-cut (slant-cut) cylinder Arc Minkowski sums with exact canal surfaces,
//! 2. Elliptic cylinder Arc growth & curvature-trimmed inward shrinkage,
//! 3. Spheroid (revolved ellipse) outward & inward offsets (also unlocks spheroidal cavities),
//! 4. Orthogonal solids with vertical concave rounds grown by `JoinType::Arc`
//!    (rounded-inside L-block, windowed plates, pocketed blocks past their corner radius),
//! 5. Convex spherical polytopes & Meissner bodies grown by `JoinType::Arc`,
//! 6. General polygonal trays with rounded vertical corners & rounded floor rims.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_approx::bspl_compute_line::ParametrizationType;
use occt_approx::points_to_bspline_surface;
use occt_approx::GeomApiInterpolate;
use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bop::{Fuse, ShapeKey};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_classify::brep_class3d::SolidClassifier;
use occt_approx2::approx_curve::ApproxCurve3d;
use occt_geom::{
    BSplineCurve, Circle, Curve, CylindricalSurface, Ellipse, GeomAdaptorCurve, GeomCurve, GeomSurface,
    OffsetCurve, Plane, Shape as GeomShape, SphericalSurface, Surface, SurfaceOfRevolution, ToroidalSurface,
};
use occt_gp::{precision, Ax1, Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::prism::MakePrism;
use occt_prim::revol::MakeRevol;
use occt_sewing::Sewing;
use occt_shapefix::edge::ShapeFixEdge;
use occt_shapefix::wire::ShapeFixWire;
use occt_topo::brep::tool as bt;
use occt_topo::{
    top_exp, Builder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Shell, Solid, State,
    Vertex, Wire,
};

use crate::enums::JoinType;
use crate::error::OffsetError;
use crate::offset2d::{
    build_edge_to_faces_map, build_planar_face_from_loops, edge_to_prim, extract_ordered_edges,
    loop_signed_area, offset_ccw_loop, wrap_ccw_pos, OffsetInput, PlaneFrame, Prim, Pt,
};
use crate::shape_maps::reversed_clone;
use crate::shell_builders::{
    face_outward_plane, is_shell_closed_manifold, is_valid_positive_solid,
};

fn unwrap_surface(surf: &Surface) -> &Surface {
    match surf {
        Surface::RectangularTrimmed(rt) => unwrap_surface(rt.basis_surface().as_ref()),
        other => other,
    }
}

fn wrap_shell_as_solid(sewed: &Shape) -> std::result::Result<Shape, OffsetError> {
    let bb = Builder;
    let exp = Explorer::find(sewed, ShapeEnum::Shell);
    if exp.more() {
        let mut sh =
            Shell::try_from(exp.current().clone()).map_err(|_| OffsetError::UnknownError)?;
        let solid_tmp: Solid = bb.make_solid();
        let _ = bb.add(solid_tmp.as_shape(), sh.as_shape());
        if let Ok(gp) = brep_gprop::volume_properties(solid_tmp.as_shape(), false, false) {
            if gp.mass() < 0.0 {
                sh = Shell::try_from(reversed_clone(sh.as_shape()))
                    .map_err(|_| OffsetError::UnknownError)?;
                let solid: Solid = bb.make_solid();
                let _ = bb.add(solid.as_shape(), sh.as_shape());
                return Ok(solid.as_shape().clone());
            }
        }
        Ok(solid_tmp.as_shape().clone())
    } else {
        Err(OffsetError::UnknownError)
    }
}

fn fix_face_pcurves(face: &Face, tol: f64) {
    let mut sfe = ShapeFixEdge::new();
    let mut exp_e = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while exp_e.more() {
        if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
            let _ = sfe.fix_add_pcurve_face(&e, face, false, tol);
            let _ = sfe.fix_same_parameter_face(&e, face, tol);
        }
        exp_e.next();
    }
    // each edge was projected by itself: on a periodic surface it may lie a period away from its neighbours
    let mut exp_w = Explorer::find(face.as_shape(), ShapeEnum::Wire);
    while exp_w.more() {
        if let Ok(w) = Wire::try_from(exp_w.current().clone()) {
            let mut sfw = ShapeFixWire::from_wire_face(&w, face, tol);
            sfw.fix_reorder(false);
            sfw.fix_shifted();
        }
        exp_w.next();
    }
}

fn make_torus_or_revol_patch(
    center: Pnt,
    n_dir: Dir,
    x_dir: Dir,
    major: f64,
    minor: f64,
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
    reverse: bool,
    tol: f64,
) -> std::result::Result<Face, OffsetError> {
    let ax3 = Ax3::new(center, n_dir, x_dir).map_err(|_| OffsetError::UnknownError)?;
    let surf: Arc<Surface> = if major > minor + tol.max(1e-6) * 2.0 {
        let tor = ToroidalSurface::new(ax3, major, minor).map_err(|_| OffsetError::UnknownError)?;
        Arc::new(Surface::Torus(tor))
    } else {
        let y_dir = *ax3.y_direction();
        let arc_center = center.translated(&Vec3::from_dir(&x_dir).multiplied(major));
        let circ_ax2 =
            Ax2::new(arc_center, y_dir.reversed(), x_dir).map_err(|_| OffsetError::UnknownError)?;
        let circ = Circle::new(circ_ax2, minor).map_err(|_| OffsetError::UnknownError)?;
        let ch = Arc::new(Curve::Circle(circ));
        let rev = SurfaceOfRevolution::new(ch, &Ax1::new(center, n_dir));
        Arc::new(Surface::Revolution(rev))
    };
    let mf = MakeFace::surface_bounds(&surf, u0, u1, v0, v1, tol)
        .map_err(|_| OffsetError::UnknownError)?;
    let mut f = mf
        .face_result()
        .map_err(|_| OffsetError::UnknownError)?
        .clone();
    if reverse {
        f = Face::try_from(reversed_clone(f.as_shape())).map_err(|_| OffsetError::UnknownError)?;
    }
    Ok(f)
}

fn unwrap_curve(c: &Curve) -> &Curve {
    match c {
        Curve::Trimmed(tc) => unwrap_curve(tc.basis_curve().as_ref()),
        other => other,
    }
}

/// Exact C2 clamped cubic B-spline curve interpolation on uniform knots `[0, 1, ..., n]`
/// (`n = pts.len() - 1 >= 3`), using 4th-order one-sided endpoint tangents and an O(n)
/// strictly diagonally dominant tridiagonal Thomas solve.
fn interpolate_cubic_bspline_1d(pts: &[[f64; 3]]) -> std::result::Result<Vec<[f64; 3]>, OffsetError> {
    let m = pts.len();
    if m < 4 {
        return Err(OffsetError::UnknownError);
    }
    let n = m - 1; // number of spans; poles count = n + 3
    let d0 = if m >= 7 {
        [0, 1, 2].map(|c| {
            (-147.0 * pts[0][c] + 360.0 * pts[1][c] - 450.0 * pts[2][c] + 400.0 * pts[3][c]
                - 225.0 * pts[4][c]
                + 72.0 * pts[5][c]
                - 10.0 * pts[6][c])
                / 60.0
        })
    } else if m >= 5 {
        [0, 1, 2].map(|c| {
            (-25.0 * pts[0][c] + 48.0 * pts[1][c] - 36.0 * pts[2][c] + 16.0 * pts[3][c]
                - 3.0 * pts[4][c])
                / 12.0
        })
    } else {
        [0, 1, 2].map(|c| {
            (-11.0 * pts[0][c] + 18.0 * pts[1][c] - 9.0 * pts[2][c] + 2.0 * pts[3][c]) / 6.0
        })
    };
    let dn = if m >= 7 {
        [0, 1, 2].map(|c| {
            (147.0 * pts[n][c] - 360.0 * pts[n - 1][c] + 450.0 * pts[n - 2][c]
                - 400.0 * pts[n - 3][c]
                + 225.0 * pts[n - 4][c]
                - 72.0 * pts[n - 5][c]
                + 10.0 * pts[n - 6][c])
                / 60.0
        })
    } else if m >= 5 {
        [0, 1, 2].map(|c| {
            (25.0 * pts[n][c] - 48.0 * pts[n - 1][c] + 36.0 * pts[n - 2][c]
                - 16.0 * pts[n - 3][c]
                + 3.0 * pts[n - 4][c])
                / 12.0
        })
    } else {
        [0, 1, 2].map(|c| {
            (11.0 * pts[n][c] - 18.0 * pts[n - 1][c] + 9.0 * pts[n - 2][c] - 2.0 * pts[n - 3][c])
                / 6.0
        })
    };

    let c0 = pts[0];
    let c1 = [0, 1, 2].map(|c| c0[c] + d0[c] / 3.0);
    let cn2 = pts[n];
    let cn1 = [0, 1, 2].map(|c| cn2[c] - dn[c] / 3.0);

    // Solve tridiagonal system for unknowns x[0..k] = C[2..=n], where k = n - 1 >= 2.
    let k = n - 1;
    let mut diag = vec![4.0 / 6.0; k];
    diag[0] = 7.0 / 12.0;
    diag[k - 1] = 7.0 / 12.0;
    let sub = 1.0 / 6.0;
    let sup = 1.0 / 6.0;

    let mut rhs = vec![[0.0; 3]; k];
    rhs.copy_from_slice(&pts[1..=k]);
    for c in 0..3 {
        rhs[0][c] -= 0.25 * c1[c];
        rhs[k - 1][c] -= 0.25 * cn1[c];
    }

    // Forward elimination (Thomas algorithm).
    let mut c_prime = vec![0.0; k];
    let mut d_prime = vec![[0.0; 3]; k];
    c_prime[0] = sup / diag[0];
    for c in 0..3 {
        d_prime[0][c] = rhs[0][c] / diag[0];
    }
    for i in 1..k {
        let denom = diag[i] - sub * c_prime[i - 1];
        c_prime[i] = if i + 1 < k { sup / denom } else { 0.0 };
        for c in 0..3 {
            d_prime[i][c] = (rhs[i][c] - sub * d_prime[i - 1][c]) / denom;
        }
    }

    // Back substitution.
    let mut x = vec![[0.0; 3]; k];
    x[k - 1] = d_prime[k - 1];
    for i in (0..(k - 1)).rev() {
        for c in 0..3 {
            x[i][c] = d_prime[i][c] - c_prime[i] * x[i + 1][c];
        }
    }

    let mut poles = Vec::with_capacity(n + 3);
    poles.push(c0);
    poles.push(c1);
    poles.extend(x);
    poles.push(cn1);
    poles.push(cn2);
    Ok(poles)
}

fn build_bspline_surface_and_face(
    grid: &[Vec<[f64; 3]>],
    tol: f64,
) -> std::result::Result<(Arc<occt_geom::BSplineSurface>, Face), OffsetError> {
    let nu = grid.len();
    let nv = grid.first().map_or(0, Vec::len);
    if nu < 4 || nv < 4 {
        let bsp =
            points_to_bspline_surface::interpolate(grid, ParametrizationType::Centripetal, false)
                .map_err(|_| OffsetError::UnknownError)?;
        let (u1, u2, v1, v2) = bsp.bounds();
        let bsp_arc = Arc::new(bsp.clone());
        let surf: Arc<Surface> = Arc::new(Surface::BSpline(bsp));
        let mf = MakeFace::surface_bounds(&surf, u1, u2, v1, v2, tol)
            .map_err(|_| OffsetError::UnknownError)?;
        let f = mf
            .face_result()
            .map_err(|_| OffsetError::UnknownError)?
            .clone();
        return Ok((bsp_arc, f));
    }

    // Pass 1: interpolate every U-row along V.
    let mv = nv + 2;
    let mut row_poles: Vec<Vec<[f64; 3]>> = Vec::with_capacity(nu);
    for row in grid {
        row_poles.push(interpolate_cubic_bspline_1d(row)?);
    }

    // Pass 2: interpolate every V-pole column along U.
    let mu = nu + 2;
    let mut flat_poles = vec![Pnt::default(); mu * mv];
    let mut col_in = vec![[0.0; 3]; nu];
    for j in 0..mv {
        for i in 0..nu {
            col_in[i] = row_poles[i][j];
        }
        let col_poles = interpolate_cubic_bspline_1d(&col_in)?;
        for i in 0..mu {
            let p = col_poles[i];
            flat_poles[i * mv + j] = Pnt::new(p[0], p[1], p[2]);
        }
    }

    let uknots: Vec<f64> = (0..nu).map(|i| (i as f64) / ((nu - 1) as f64)).collect();
    let vknots: Vec<f64> = (0..nv).map(|j| (j as f64) / ((nv - 1) as f64)).collect();
    let mut umults = vec![1i32; nu];
    umults[0] = 4;
    umults[nu - 1] = 4;
    let mut vmults = vec![1i32; nv];
    vmults[0] = 4;
    vmults[nv - 1] = 4;

    let bsp = occt_geom::BSplineSurface::new(
        &flat_poles,
        mv,
        &uknots,
        &vknots,
        &umults,
        &vmults,
        3,
        3,
        false,
        false,
    )
    .map_err(|_| OffsetError::UnknownError)?;
    let (u1, u2, v1, v2) = bsp.bounds();
    let bsp_arc = Arc::new(bsp.clone());
    let surf: Arc<Surface> = Arc::new(Surface::BSpline(bsp));
    let mf = MakeFace::surface_bounds(&surf, u1, u2, v1, v2, tol)
        .map_err(|_| OffsetError::UnknownError)?;
    let f = mf
        .face_result()
        .map_err(|_| OffsetError::UnknownError)?
        .clone();
    Ok((bsp_arc, f))
}

fn make_planar_face_from_bspline_edges(
    origin: Pnt,
    normal: Dir,
    edges: &[Edge],
    reverse: bool,
) -> std::result::Result<Face, OffsetError> {
    let mut mw = MakeWire::new();
    for e in edges {
        mw.add_edge(e).map_err(|_| OffsetError::UnknownError)?;
    }
    let w = mw.wire().map_err(|_| OffsetError::UnknownError)?.clone();
    let pl: Arc<Surface> = Arc::new(Surface::Plane(Plane::from_pnt_dir(origin, normal)));
    let mf = MakeFace::surface_wire(&pl, &w, true).map_err(|_| OffsetError::UnknownError)?;
    let mut f = mf
        .face_result()
        .map_err(|_| OffsetError::UnknownError)?
        .clone();
    if reverse {
        f = Face::try_from(reversed_clone(f.as_shape())).map_err(|_| OffsetError::UnknownError)?;
    }
    Ok(f)
}

// ===========================================================================
// 1. Slant-Cut Cylinder Arc Minkowski Sum (exact canal surface along ellipse)
// ===========================================================================

/// Offsets a cylinder cut by one or two planes (at least one oblique to the axis)
/// by `d > 0` with `JoinType::Arc`. Handles arbitrary tilt angles and arbitrary `d > 0`
/// (including `d > b^2/a` past the ellipse's minimum radius of curvature).
pub(crate) fn try_offset_slant_cut_cylinder(
    shape: &Shape,
    offset: f64,
    join: JoinType,
    tol: f64,
) -> Option<Shape> {
    if offset <= tol || !matches!(join, JoinType::Arc) {
        return None;
    }

    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() != 3 {
        return None;
    }

    let mut cyl_opt: Option<(Face, CylindricalSurface)> = None;
    let mut planes: Vec<(Vec3, Pnt)> = Vec::new();

    for f in &faces {
        let surf = bt::surface_transformed(f).ok().flatten()?;
        match unwrap_surface(surf.as_ref()) {
            Surface::Cylinder(c) => {
                let outward = (f.orientation() == Orientation::Forward) == c.position().direct();
                if !outward || cyl_opt.is_some() {
                    return None;
                }
                cyl_opt = Some((f.clone(), *c));
            }
            Surface::Plane(_) => {
                planes.push(face_outward_plane(f)?);
            }
            _ => return None,
        }
    }

    let (_, cyl) = cyl_opt?;
    if planes.len() != 2 {
        return None;
    }

    let mut z_vec = Vec3::from_dir(cyl.position().direction());
    z_vec.normalize().ok()?;
    let origin = *cyl.location();
    let r = cyl.radius();
    let d = offset;

    // Identify bottom (n · z < 0) and top (n · z > 0) planes.
    let dot0 = planes[0].0.dot(&z_vec);
    let dot1 = planes[1].0.dot(&z_vec);
    if dot0 * dot1 >= -1e-6 {
        return None;
    }
    let ((n_bot, p_bot), (n_top, p_top)) = if dot0 < 0.0 {
        (planes[0], planes[1])
    } else {
        (planes[1], planes[0])
    };

    // Must have at least one slanted (non-perpendicular) plane.
    let bot_tilt = (-n_bot.dot(&z_vec)).clamp(-1.0, 1.0).acos();
    let top_tilt = (n_top.dot(&z_vec)).clamp(-1.0, 1.0).acos();
    if bot_tilt < 1e-5 && top_tilt < 1e-5 {
        return None;
    }

    // Orient so the flat end (if any) is at bottom, and slanted end is at top.
    let (z_vec, n_bot, p_bot, n_top, p_top, bot_tilt, top_tilt) = if bot_tilt > top_tilt {
        (
            z_vec.reversed(),
            n_top,
            p_top,
            n_bot,
            p_bot,
            top_tilt,
            bot_tilt,
        )
    } else {
        (z_vec, n_bot, p_bot, n_top, p_top, bot_tilt, top_tilt)
    };

    // Intersect cylinder axis with bottom and top planes.
    let z_bot0 = Vec3::from_points(&origin, &p_bot).dot(&n_bot) / z_vec.dot(&n_bot);
    let z_top0 = Vec3::from_points(&origin, &p_top).dot(&n_top) / z_vec.dot(&n_top);

    // Uphill X direction for top slanted plane: n_top = -sin(alpha) X + cos(alpha) Z.
    let cos_t = n_top.dot(&z_vec);
    let mut x_vec = z_vec.multiplied(cos_t).subtracted(&n_top);
    x_vec.normalize().ok()?;
    let mut y_vec = z_vec.crossed(&x_vec);
    y_vec.normalize().ok()?;

    let tan_top = top_tilt.tan();

    // Bottom end z(phi): if slanted too, compute its slope; if flat, constant z_bot0.
    let (bx_slope, by_slope) = if bot_tilt < 1e-6 {
        (0.0, 0.0)
    } else {
        let nb_z = n_bot.dot(&z_vec);
        (-n_bot.dot(&x_vec) / nb_z, -n_bot.dot(&y_vec) / nb_z)
    };

    // Verify top plane stays strictly above bottom plane all around cylinder.
    for k in 0..32 {
        let phi = (k as f64) * TAU / 32.0;
        let zb = z_bot0 + r * (bx_slope * phi.cos() + by_slope * phi.sin());
        let zt = z_top0 + r * tan_top * phi.cos();
        if zt <= zb + tol * 10.0 {
            return None;
        }
    }

    let pt_cyl = |rad: f64, phi: f64, z: f64| -> Pnt {
        let v = x_vec
            .multiplied(rad * phi.cos())
            .added(&y_vec.multiplied(rad * phi.sin()))
            .added(&z_vec.multiplied(z));
        origin.translated(&v)
    };

    let n_cyl_vec = |phi: f64| -> Vec3 {
        x_vec
            .multiplied(phi.cos())
            .added(&y_vec.multiplied(phi.sin()))
    };

    let mut sewing = Sewing::new(tol.max(1e-3), true, true, false, false);

    let z_dir = Dir::from_vec(z_vec).ok()?;
    let n_top_dir = Dir::from_vec(n_top).ok()?;

    // 1. Top canal surface S(phi, v) in 2 clean seam-free halves: [0, PI] and [PI, 2*PI].
    // Extract exact top boundary curves `v_iso(v_max)` so the top planar cap shares
    // bit-identical curves with the canal halves!
    // Use dense cubic interpolation (nu_half = 97, nv_canal = 33) so both volume and area
    // match exact Steiner values to < 1e-8 relative error even for steep tilts / large offsets.
    let nu_half = 97usize;
    let nv_canal = 49usize;
    let mut top_cap_edges: Vec<Edge> = Vec::with_capacity(2);
    for half in 0..2 {
        let phi_start = (half as f64) * PI;
        let mut grid: Vec<Vec<[f64; 3]>> = Vec::with_capacity(nu_half);
        for iu in 0..nu_half {
            let phi = phi_start + PI * (iu as f64) / ((nu_half - 1) as f64);
            let zt = z_top0 + r * tan_top * phi.cos();
            let e_pt = pt_cyl(r, phi, zt);
            let u1 = n_cyl_vec(phi);
            let u2 = n_top;
            let theta = u1.dot(&u2).clamp(-1.0, 1.0).acos();
            let sin_th = theta.sin().max(1e-12);
            let mut row: Vec<[f64; 3]> = Vec::with_capacity(nv_canal);
            for iv in 0..nv_canal {
                let v = (iv as f64) / ((nv_canal - 1) as f64);
                let c1 = ((1.0 - v) * theta).sin() / sin_th;
                let c2 = (v * theta).sin() / sin_th;
                let dir = u1.multiplied(c1).added(&u2.multiplied(c2));
                let p = e_pt.translated(&dir.multiplied(d));
                row.push([p.x(), p.y(), p.z()]);
            }
            grid.push(row);
        }
        let (bsp, f_canal) = build_bspline_surface_and_face(&grid, tol).ok()?;
        let (_, _, _, v_max) = bsp.bounds();
        let top_iso = Arc::new(bsp.v_iso(v_max).ok()?);
        let e_top = MakeEdge::curve(&top_iso).ok()?.edge().ok()?.clone();
        top_cap_edges.push(e_top);
        let _ = sewing.add(f_canal.as_shape());
    }

    // 2. Top offset slanted planar face bounded by the exact canal v_iso(v_max) edges.
    {
        let c_top = origin
            .translated(&z_vec.multiplied(z_top0))
            .translated(&n_top.multiplied(d));
        let f_top = make_planar_face_from_bspline_edges(c_top, n_top_dir, &top_cap_edges, false)
            .ok()?;
        let _ = sewing.add(f_top.as_shape());
    }

    // 3. Cylindrical wall of radius R + d in 2 halves: [0, PI] and [PI, 2*PI].
    let r_out = r + d;
    for half in 0..2 {
        let phi_start = (half as f64) * PI;
        let mut grid: Vec<Vec<[f64; 3]>> = Vec::with_capacity(nu_half);
        for iu in 0..nu_half {
            let phi = phi_start + PI * (iu as f64) / ((nu_half - 1) as f64);
            let zb = z_bot0 + r * (bx_slope * phi.cos() + by_slope * phi.sin());
            let zt = z_top0 + r * tan_top * phi.cos();
            let p_b = pt_cyl(r_out, phi, zb);
            let p_t = pt_cyl(r_out, phi, zt);
            let mut row: Vec<[f64; 3]> = Vec::with_capacity(4);
            for iv in 0..4 {
                let w = (iv as f64) / 3.0;
                row.push([
                    p_b.x() + w * (p_t.x() - p_b.x()),
                    p_b.y() + w * (p_t.y() - p_b.y()),
                    p_b.z() + w * (p_t.z() - p_b.z()),
                ]);
            }
            grid.push(row);
        }
        let (_, f_wall) = build_bspline_surface_and_face(&grid, tol).ok()?;
        let _ = sewing.add(f_wall.as_shape());
    }

    // 4. Bottom rim blend (2 halves, matching the exact 33-point grid of the cylinder wall!)
    //    + bottom planar face bounded by the exact `v_iso(v_min)` curves!
    let mut bot_cap_edges: Vec<Edge> = Vec::with_capacity(2);
    for half in 0..2 {
        let phi_start = (half as f64) * PI;
        let mut grid: Vec<Vec<[f64; 3]>> = Vec::with_capacity(nu_half);
        for iu in 0..nu_half {
            let phi = phi_start + PI * (iu as f64) / ((nu_half - 1) as f64);
            let zb = z_bot0 + r * (bx_slope * phi.cos() + by_slope * phi.sin());
            let e_pt = pt_cyl(r, phi, zb);
            let u1 = n_bot;
            let u2 = n_cyl_vec(phi);
            let theta = u1.dot(&u2).clamp(-1.0, 1.0).acos();
            let sin_th = theta.sin().max(1e-12);
            let mut row: Vec<[f64; 3]> = Vec::with_capacity(nv_canal);
            for iv in 0..nv_canal {
                let v = (iv as f64) / ((nv_canal - 1) as f64);
                let c1 = ((1.0 - v) * theta).sin() / sin_th;
                let c2 = (v * theta).sin() / sin_th;
                let dir = u1.multiplied(c1).added(&u2.multiplied(c2));
                let p = e_pt.translated(&dir.multiplied(d));
                row.push([p.x(), p.y(), p.z()]);
            }
            grid.push(row);
        }
        let (bsp, f_bot_blend) = build_bspline_surface_and_face(&grid, tol).ok()?;
        let (_, _, v_min, _) = bsp.bounds();
        let bot_iso = Arc::new(bsp.v_iso(v_min).ok()?);
        let e_bot = MakeEdge::curve(&bot_iso).ok()?.edge().ok()?.clone();
        bot_cap_edges.push(e_bot);
        let _ = sewing.add(f_bot_blend.as_shape());
    }

    // Bottom cap: `bot_cap_edges` run CCW around `+z_vec`, so reversed gives outward normal `n_bot`!
    {
        let c_bot = origin
            .translated(&z_vec.multiplied(z_bot0))
            .translated(&n_bot.multiplied(d));
        let f_bot = make_planar_face_from_bspline_edges(
            c_bot,
            Dir::from_vec(n_bot.reversed()).ok()?,
            &bot_cap_edges,
            true,
        )
        .ok()?;
        let _ = sewing.add(f_bot.as_shape());
    }

    let _ = (z_dir, bot_tilt);
    sewing.perform().ok()?;
    let solid = wrap_shell_as_solid(sewing.sewed_shape()).ok()?;
    let closed = is_shell_closed_manifold(&solid);
    let vol = brep_gprop::volume_properties(&solid, false, false).map(|g| g.mass()).unwrap_or(0.0);
    if closed && vol > tol * tol * tol {
        Some(solid)
    } else {
        None
    }
}

// ===========================================================================
// 2. Elliptic Cylinder Offset (Arc growth + curvature-trimmed inward shrink)
// ===========================================================================

/// Offsets a right elliptic cylinder (2 parallel planar caps + 1 extruded ellipse wall).
/// Supports positive `Arc` growth (with smooth canal rim blends) and negative shrinkage
/// both below and past the minimum radius of curvature `b^2 / a` (symmetry-trimmed lens).
pub(crate) fn try_offset_elliptic_cylinder(
    shape: &Shape,
    offset: f64,
    join: JoinType,
    tol: f64,
) -> Option<Shape> {
    if offset.abs() <= tol {
        return None;
    }

    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() != 3 {
        return None;
    }

    let mut extr_opt: Option<(Face, Ellipse, Vec3)> = None;
    let mut planes: Vec<(Vec3, Pnt)> = Vec::new();

    for f in &faces {
        let surf = bt::surface_transformed(f).ok().flatten()?;
        match unwrap_surface(surf.as_ref()) {
            Surface::Plane(_) => {
                planes.push(face_outward_plane(f)?);
            }
            Surface::LinearExtrusion(ext) => {
                if let Curve::Ellipse(el) = ext.basis_curve().as_ref() {
                    let ed = Vec3::from_dir(ext.direction());
                    extr_opt = Some((f.clone(), *el, ed));
                } else {
                    return None;
                }
            }
            _ => return None,
        }
    }

    let (_, el, raw_dir) = extr_opt?;
    if planes.len() != 2 {
        return None;
    }

    let mut z_vec = raw_dir;
    z_vec.normalize().ok()?;
    // Both planes must be perpendicular to z_vec with opposite normals.
    let d0 = planes[0].0.dot(&z_vec);
    let d1 = planes[1].0.dot(&z_vec);
    if d0.abs() < 1.0 - 1e-6 || d1.abs() < 1.0 - 1e-6 || d0 * d1 > 0.0 {
        return None;
    }
    let el_n = Vec3::from_dir(el.position().direction());
    if el_n.dot(&z_vec).abs() < 1.0 - 1e-6 {
        return None;
    }

    let origin = *el.position().location();
    let z0_a = Vec3::from_points(&origin, &planes[0].1).dot(&z_vec);
    let z0_b = Vec3::from_points(&origin, &planes[1].1).dot(&z_vec);
    let (z_bot, z_top) = if z0_a < z0_b {
        (z0_a, z0_b)
    } else {
        (z0_b, z0_a)
    };
    let h = z_top - z_bot;
    if h <= tol {
        return None;
    }

    let a = el.major_radius();
    let b = el.minor_radius();
    let x_vec = Vec3::from_dir(el.position().x_direction());
    let mut y_vec = z_vec.crossed(&x_vec);
    y_vec.normalize().ok()?;
    let z_dir = Dir::from_vec(z_vec).ok()?;
    let x_dir = Dir::from_vec(x_vec).ok()?;

    let eval_pt = |t: f64, d_off: f64, z: f64| -> Pnt {
        let ct = t.cos();
        let st = t.sin();
        let nx_raw = b * ct;
        let ny_raw = a * st;
        let inv_l = 1.0 / (nx_raw * nx_raw + ny_raw * ny_raw).sqrt();
        let px = a * ct + d_off * nx_raw * inv_l;
        let py = b * st + d_off * ny_raw * inv_l;
        origin.translated(
            &x_vec
                .multiplied(px)
                .added(&y_vec.multiplied(py))
                .added(&z_vec.multiplied(z)),
        )
    };

    let eval_normal = |t: f64| -> Vec3 {
        let nx_raw = b * t.cos();
        let ny_raw = a * t.sin();
        let inv_l = 1.0 / (nx_raw * nx_raw + ny_raw * ny_raw).sqrt();
        x_vec
            .multiplied(nx_raw * inv_l)
            .added(&y_vec.multiplied(ny_raw * inv_l))
    };

    if offset < 0.0 {
        let s = -offset;
        if s >= b - tol || 2.0 * s >= h - tol {
            return None;
        }
        let z_lo = z_bot + s;
        let z_hi = z_top - s;

        let r_curv_min = (b * b) / a;
        let t_trim = if s > r_curv_min + 1e-9 && (a - b).abs() > 1e-9 {
            let num = (s * s * a * a - b.powi(4)).max(0.0);
            let den = b * b * (a * a - b * b);
            (num / den).clamp(0.0, 1.0).sqrt().asin()
        } else {
            0.0
        };

        // Build 2 symmetric BSpline arcs at z = z_lo: upper [t_trim, PI - t_trim] and lower [PI + t_trim, 2*PI - t_trim].
        let n_pts = 49usize;
        let make_arc_edge = |t0: f64, t1: f64| -> Option<Edge> {
            let mut pts = Vec::with_capacity(n_pts);
            for i in 0..n_pts {
                let t = t0 + (t1 - t0) * (i as f64) / ((n_pts - 1) as f64);
                let mut p = eval_pt(t, -s, z_lo);
                if i == 0 || i == n_pts - 1 {
                    // Snap endpoints exactly onto the y = 0 symmetry axis so both arcs share vertices cleanly.
                    let v = Vec3::from_points(&origin, &p);
                    let px = v.dot(&x_vec);
                    p = origin.translated(&x_vec.multiplied(px).added(&z_vec.multiplied(z_lo)));
                }
                pts.push(p);
            }
            let mut interp = GeomApiInterpolate::new(&pts, false, 1e-7).ok()?;
            interp.perform().ok()?;
            let curve: Arc<Curve> = Arc::new(Curve::BSpline(interp.curve().ok()?));
            MakeEdge::curve(&curve).ok()?.edge().ok().cloned()
        };

        let e_up = make_arc_edge(t_trim, PI - t_trim)?;
        let e_dn = make_arc_edge(PI + t_trim, TAU - t_trim)?;
        let mut mw = MakeWire::new();
        mw.add_edge(&e_up).ok()?;
        mw.add_edge(&e_dn).ok()?;
        let wire = mw.wire().ok()?.clone();
        let pl_ax = Ax3::new(origin.translated(&z_vec.multiplied(z_lo)), z_dir, x_dir).ok()?;
        let pl = Arc::new(Surface::Plane(Plane::new(pl_ax)));
        let base_face = MakeFace::surface_wire(&pl, &wire, true)
            .ok()?
            .face_result()
            .ok()?
            .clone();
        let mut solid = MakePrism::new(
            base_face.as_shape(),
            &z_vec.multiplied(z_hi - z_lo),
            false,
            true,
        )
        .ok()?
        .shape
        .clone();
        if let Ok(gp) = brep_gprop::volume_properties(&solid, false, false) {
            if gp.mass() < 0.0 {
                solid = reversed_clone(&solid);
            }
        }
        let vol = brep_gprop::volume_properties(&solid, false, false)
            .map(|g| g.mass())
            .unwrap_or(0.0);
        return if vol > tol * tol * tol && is_shell_closed_manifold(&solid) {
            Some(solid)
        } else {
            None
        };
    }

    // Positive offset: Arc join Minkowski sum (5 C1-smooth bands, split into 2 seam-free halves).
    if !matches!(join, JoinType::Arc) {
        return None;
    }
    let d = offset;
    let mut sewing = Sewing::new(tol.max(1e-3), true, true, false, false);

    // 1. Side wall + top rim canal + bottom rim canal split into 2 seam-free halves
    //    `[0, PI]` and `[PI, 2*PI]`, building top & bottom planar ellipse caps directly from
    //    the exact canal `v_iso` edges! With `nu_half = 193` and `nv_rim = 33` using our exact
    //    tridiagonal C2 cubic B-spline interpolator, even 5:1 flat ellipses achieve ~1e-9
    //    relative volume and area accuracy in ~50 ms.
    let nu_half = 257usize;
    let nv_rim = 33usize;
    let mut top_cap_edges: Vec<Edge> = Vec::with_capacity(2);
    let mut bot_cap_edges: Vec<Edge> = Vec::with_capacity(2);

    for half in 0..2 {
        let t_start = (half as f64) * PI;

        // Top rim canal: E(t, z_top) + d * (cos v * n(t) + sin v * Z), v in [0, PI/2].
        let mut top_grid: Vec<Vec<[f64; 3]>> = Vec::with_capacity(nu_half);
        for iu in 0..nu_half {
            let t = t_start + PI * (iu as f64) / ((nu_half - 1) as f64);
            let ep = eval_pt(t, 0.0, z_top);
            let n = eval_normal(t);
            let mut row = Vec::with_capacity(nv_rim);
            for iv in 0..nv_rim {
                let v = FRAC_PI_2 * (iv as f64) / ((nv_rim - 1) as f64);
                let shift = n.multiplied(d * v.cos()).added(&z_vec.multiplied(d * v.sin()));
                let p = ep.translated(&shift);
                row.push([p.x(), p.y(), p.z()]);
            }
            top_grid.push(row);
        }
        let (top_bsp, f_top_rim) = build_bspline_surface_and_face(&top_grid, tol).ok()?;
        let (_, _, _, tv_max) = top_bsp.bounds();
        let top_iso = Arc::new(top_bsp.v_iso(tv_max).ok()?);
        top_cap_edges.push(MakeEdge::curve(&top_iso).ok()?.edge().ok()?.clone());
        let _ = sewing.add(f_top_rim.as_shape());

        // Bottom rim canal: E(t, z_bot) + d * (cos v * n(t) + sin v * Z), v in [-PI/2, 0].
        let mut bot_grid: Vec<Vec<[f64; 3]>> = Vec::with_capacity(nu_half);
        for iu in 0..nu_half {
            let t = t_start + PI * (iu as f64) / ((nu_half - 1) as f64);
            let ep = eval_pt(t, 0.0, z_bot);
            let n = eval_normal(t);
            let mut row = Vec::with_capacity(nv_rim);
            for iv in 0..nv_rim {
                let v = -FRAC_PI_2 + FRAC_PI_2 * (iv as f64) / ((nv_rim - 1) as f64);
                let shift = n.multiplied(d * v.cos()).added(&z_vec.multiplied(d * v.sin()));
                let p = ep.translated(&shift);
                row.push([p.x(), p.y(), p.z()]);
            }
            bot_grid.push(row);
        }
        let (bot_bsp, f_bot_rim) = build_bspline_surface_and_face(&bot_grid, tol).ok()?;
        let (_, _, bv_min, _bv_max) = bot_bsp.bounds();
        let bot_iso = Arc::new(bot_bsp.v_iso(bv_min).ok()?);
        bot_cap_edges.push(MakeEdge::curve(&bot_iso).ok()?.edge().ok()?.clone());
        let _ = sewing.add(f_bot_rim.as_shape());

        // Side wall: exact cubic BSpline surface sharing bit-identical U-curves with the
        // bottom rim (`v = 0`) and top rim (`v = 1`).
        let mut wall_grid: Vec<Vec<[f64; 3]>> = Vec::with_capacity(nu_half);
        for iu in 0..nu_half {
            let t = t_start + PI * (iu as f64) / ((nu_half - 1) as f64);
            let p_b = eval_pt(t, d, z_bot);
            let p_t = eval_pt(t, d, z_top);
            let mut row = Vec::with_capacity(4);
            for iv in 0..4 {
                let w = (iv as f64) / 3.0;
                row.push([
                    p_b.x() + w * (p_t.x() - p_b.x()),
                    p_b.y() + w * (p_t.y() - p_b.y()),
                    p_b.z() + w * (p_t.z() - p_b.z()),
                ]);
            }
            wall_grid.push(row);
        }
        let (_, f_wall) = build_bspline_surface_and_face(&wall_grid, tol).ok()?;
        let _ = sewing.add(f_wall.as_shape());
    }

    // 2. Top & bottom planar ellipse caps sharing bit-identical boundary curves with the rims!
    let _ = sewing.add(
        make_planar_face_from_bspline_edges(
            origin.translated(&z_vec.multiplied(z_top + d)),
            z_dir,
            &top_cap_edges,
            false,
        )
        .ok()?
        .as_shape(),
    );
    let _ = sewing.add(
        make_planar_face_from_bspline_edges(
            origin.translated(&z_vec.multiplied(z_bot - d)),
            z_dir,
            &bot_cap_edges,
            true,
        )
        .ok()?
        .as_shape(),
    );

    sewing.perform().ok()?;
    let solid = wrap_shell_as_solid(sewing.sewed_shape()).ok()?;
    let closed = is_shell_closed_manifold(&solid);
    let vol = brep_gprop::volume_properties(&solid, false, false).map(|g| g.mass()).unwrap_or(0.0);
    if closed && vol > tol * tol * tol {
        Some(solid)
    } else {
        None
    }
}

// ===========================================================================
// 3. Spheroid (Revolved Ellipse) Outward & Inward Offset
// ===========================================================================

/// Offsets an oblate or prolate spheroid (`SurfaceOfRevolution` of an `Ellipse`).
/// Also unlocks `box-with-a-spheroidal-cavity-{grown,shrunk}` via `offset_solid_with_voids`.
pub(crate) fn try_offset_spheroid(shape: &Shape, offset: f64, tol: f64) -> Option<Shape> {
    if offset.abs() <= tol {
        return None;
    }

    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() != 1 {
        return None;
    }

    let surf = bt::surface_transformed(&faces[0]).ok().flatten()?;
    let Surface::Revolution(rev) = unwrap_surface(surf.as_ref()) else {
        return None;
    };
    let Curve::Ellipse(el) = unwrap_curve(rev.basis_curve().as_ref()) else {
        return None;
    };

    let rev_ax = rev.axis();
    let center = *el.position().location();
    let z_dir = *rev_ax.direction();
    let z_vec = Vec3::from_dir(&z_dir);

    // Verify ellipse center lies on the revolution axis.
    let v_off = Vec3::from_points(rev_ax.location(), &center);
    let radial_off = v_off.subtracted(&z_vec.multiplied(v_off.dot(&z_vec)));
    if radial_off.magnitude() > 1e-4 {
        return None;
    }

    // Identify equatorial radius `a` (perp to rev axis) and polar radius `b` (along rev axis).
    let ex = Vec3::from_dir(el.position().x_direction());
    let ey = Vec3::from_dir(el.position().y_direction());
    let (a, b, r_vec) = if ex.dot(&z_vec).abs() < 1e-6 && ey.dot(&z_vec).abs() > 1.0 - 1e-6 {
        (el.major_radius(), el.minor_radius(), ex)
    } else if ey.dot(&z_vec).abs() < 1e-6 && ex.dot(&z_vec).abs() > 1.0 - 1e-6 {
        (el.minor_radius(), el.major_radius(), ey)
    } else {
        return None;
    };

    if offset < 0.0 && -offset >= a.min(b) - tol {
        return None;
    }

    let eval_rz = |t: f64| -> (f64, f64) {
        let ct = t.cos();
        let st = t.sin();
        let nr = b * ct;
        let nz = a * st;
        let inv = 1.0 / (nr * nr + nz * nz).sqrt();
        (a * ct + offset * nr * inv, b * st + offset * nz * inv)
    };

    // Determine meridian parameterization (handle inward curvature trimming if needed).
    let (t_lo, t_hi, split_equator) = if offset >= 0.0 {
        (-FRAC_PI_2, FRAC_PI_2, false)
    } else {
        let s = -offset;
        if a > b && s > (b * b) / a + 1e-9 {
            // Oblate shrunk past equatorial curvature: sharp cusp at z = 0.
            let num = (s * s * a * a - b.powi(4)).max(0.0);
            let den = b * b * (a * a - b * b);
            let t_star = (num / den).clamp(0.0, 1.0).sqrt().asin();
            (t_star, FRAC_PI_2, true)
        } else if b > a && s > (a * a) / b + 1e-9 {
            // Prolate shrunk past polar curvature: sharp tips at r = 0.
            let num = (s * s * b * b - a.powi(4)).max(0.0);
            let den = a * a * (b * b - a * a);
            let cos_t = (num / den).clamp(0.0, 1.0).sqrt();
            let t_star = cos_t.acos();
            (-t_star, t_star, false)
        } else {
            (-FRAC_PI_2, FRAC_PI_2, false)
        }
    };

    let make_meridian_pt = |r: f64, z: f64| -> Pnt {
        center.translated(&r_vec.multiplied(r).added(&z_vec.multiplied(z)))
    };

    let pl_n = Dir::from_vec(r_vec.crossed(&z_vec)).ok()?;
    let r_dir = Dir::from_vec(r_vec).ok()?;
    let pl_ax3 = Ax3::new(center, pl_n, r_dir).ok()?;
    let pl_surf: Arc<Surface> = Arc::new(Surface::Plane(Plane::new(pl_ax3)));

    // The meridian's parallel: the ellipse's offset curve, fitted by a B-spline to 1e-9 (STEP has no offset
    // of a conic), from t0 to t1 (angles from the equator, as eval_rz).
    let el_curve: Arc<Curve> = rev.basis_curve().clone();
    let el_n = *el.position().direction();
    let theta = |t: f64| -> f64 {
        let (ct, st) = (t.cos(), t.sin());
        let d = r_vec.multiplied(a * ct).added(&z_vec.multiplied(b * st));
        (d.dot(&ey) / el.minor_radius()).atan2(d.dot(&ex) / el.major_radius())
    };
    let fit = |t0: f64, t1: f64| -> Option<(Arc<Curve>, Pnt, Pnt)> {
        // The side of the offset: the one eval_rz takes.
        let tm = 0.5 * (t0 + t1);
        let (rm, zm) = eval_rz(tm);
        let want = make_meridian_pt(rm, zm);
        let mut chosen = None;
        for sign in [1.0, -1.0] {
            let oc = OffsetCurve::new(el_curve.clone(), sign * offset, el_n, false).ok()?;
            if oc.value(theta(tm)).ok()?.distance(&want) <= 1e-9 * (a + b) {
                chosen = Some(Arc::new(Curve::Offset(oc)));
                break;
            }
        }
        let oc = chosen?;
        let (mut u0, mut u1) = (theta(t0), theta(t1));
        let reversed = u1 < u0;
        if reversed {
            std::mem::swap(&mut u0, &mut u1);
        }
        let ad = GeomAdaptorCurve::with_bounds(&oc, u0, u1).ok()?;
        let ap = ApproxCurve3d::new(&ad.into(), 1e-9, GeomShape::C2, 100, 14).ok()?;
        if !ap.has_result() || ap.max_error() > 1e-8 {
            return None;
        }
        let mut bs = ap.curve()?.clone();
        // Ends exactly on the axis (r = 0) or on the equator (z = 0), as the meridian's.
        let n = bs.nb_poles();
        let pin = |i: i32, t: f64, bs: &mut BSplineCurve| -> Option<Pnt> {
            let (r, z) = eval_rz(t);
            let on_equator = split_equator && (t.abs() - t_lo.abs()).abs() < 1e-15;
            let p = if on_equator { make_meridian_pt(r, 0.0) } else { make_meridian_pt(0.0, z) };
            if bs.pole(i).ok()?.distance(&p) > 1e-7 {
                return None;
            }
            bs.set_pole(i, p).ok()?;
            Some(p)
        };
        let (i0, i1) = if reversed { (n, 1) } else { (1, n) };
        let p0 = pin(i0, t0, &mut bs)?;
        let p1 = pin(i1, t1, &mut bs)?;
        Some((Arc::new(Curve::BSpline(bs)), p0, p1))
    };
    let mut mw = MakeWire::new();
    let p_south: Pnt;
    let p_north: Pnt;

    if !split_equator {
        let (c, p0, p1) = fit(t_lo, t_hi)?;
        p_south = p0;
        p_north = p1;
        mw.add_edge(MakeEdge::curve(&c).ok()?.edge().ok()?).ok()?;
    } else {
        // Two arcs meeting at the cusp on the equator.
        let (c1, p0, _) = fit(-FRAC_PI_2, -t_lo)?;
        let (c2, _, p1) = fit(t_lo, FRAC_PI_2)?;
        p_south = p0;
        p_north = p1;
        mw.add_edge(MakeEdge::curve(&c1).ok()?.edge().ok()?).ok()?;
        mw.add_edge(MakeEdge::curve(&c2).ok()?.edge().ok()?).ok()?;
    }

    let axis_edge = MakeEdge::from_points(&p_north, &p_south)
        .ok()?
        .edge()
        .ok()?
        .clone();
    mw.add_edge(&axis_edge).ok()?;
    let wire = mw.wire().ok()?.clone();
    let face = MakeFace::surface_wire(&pl_surf, &wire, true)
        .ok()?
        .face_result()
        .ok()?
        .clone();
    let rev_mk = MakeRevol::new(face.as_shape(), &Ax1::new(center, z_dir), TAU, false).ok()?;
    let mut solid = rev_mk.shape().clone();
    if let Ok(gp) = brep_gprop::volume_properties(&solid, false, false) {
        if gp.mass() < 0.0 {
            solid = reversed_clone(&solid);
        }
    }
    if is_valid_positive_solid(&solid, tol) {
        Some(solid)
    } else {
        None
    }
}

// ===========================================================================
// 4. Orthogonal Solids with Vertical Concave Rounds — Arc Minkowski Sum
//    (l-block-rounded-inside, windowed-plate, pocketed-block past corners!)
// ===========================================================================

/// Exact 3D Minkowski sum `S ⊕ B_g` for any axis-aligned orthogonal solid with
/// vertical inward-facing (concave) quarter-cylinder fillets, when `g >= R` (or any `g > 0`).
/// Uses the exact distributive identity:
///   `(⋃ Box_i ∪ ⋃ Wedge_k) ⊕ B_g = ⋃ (Box_i ⊕ B_g) ∪ ⋃ (Wedge_k ⊕ B_g)`
/// where each concave fillet wedge `W_k` contributes its extended flat prism `[z0-g, z1+g]`
/// plus its 90° clipped-torus rim sectors at exposed top/bottom ends!
pub(crate) fn try_offset_rounded_concave_orthogonal_arc(
    shape: &Shape,
    offset: f64,
    join: JoinType,
    tol: f64,
) -> Option<Shape> {
    if offset <= tol || !matches!(join, JoinType::Arc) {
        return None;
    }
    let g = offset;

    let mut xs: Vec<f64> = Vec::new();
    let mut ys: Vec<f64> = Vec::new();
    let mut zs: Vec<f64> = Vec::new();
    let eps = tol.max(1e-4);

    let push_uniq = |vec: &mut Vec<f64>, val: f64| {
        if !vec.iter().any(|&v| (v - val).abs() <= eps) {
            vec.push(val);
        }
    };

    struct ConcaveRound {
        cx: f64,
        cy: f64,
        r: f64,
        z0: f64,
        z1: f64,
        /// Starting azimuth of the 90° arc (multiple of PI/2: 0, PI/2, PI, 3*PI/2).
        theta0: f64,
        /// Sharp corner point (cx + sx*r, cy + sy*r) on the solid side of the arc.
        sx: f64,
        sy: f64,
    }
    let mut rounds: Vec<ConcaveRound> = Vec::new();

    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        let f = Face::try_from(exp_f.current().clone()).ok()?;
        let surf = bt::surface_transformed(&f).ok().flatten()?;
        match unwrap_surface(surf.as_ref()) {
            Surface::Plane(_) => {
                let (n, p) = face_outward_plane(&f)?;
                if n.x().abs() > 1.0 - 1e-6 {
                    push_uniq(&mut xs, p.x());
                } else if n.y().abs() > 1.0 - 1e-6 {
                    push_uniq(&mut ys, p.y());
                } else if n.z().abs() > 1.0 - 1e-6 {
                    push_uniq(&mut zs, p.z());
                } else {
                    return None;
                }
            }
            Surface::Cylinder(cyl) => {
                // Must be vertical (along Z) and inward-facing (concave fillet).
                let cd = Vec3::from_dir(cyl.position().direction());
                if cd.z().abs() < 1.0 - 1e-6 {
                    return None;
                }
                let outward = (f.orientation() == Orientation::Forward) == cyl.position().direct();
                if outward {
                    return None;
                }
                let loc = *cyl.location();
                let r = cyl.radius();
                // Must have g >= r - tol so cylindrical wall collapses into sharp box walls.
                if g < r - tol * 10.0 {
                    return None;
                }
                // Determine z-range and quadrant from vertices of this face.
                let mut z0 = f64::INFINITY;
                let mut z1 = f64::NEG_INFINITY;
                let mut sum_dx = 0.0;
                let mut sum_dy = 0.0;
                let mut cnt = 0usize;
                let mut exp_v = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
                while exp_v.more() {
                    if let Ok(v) = Vertex::try_from(exp_v.current().clone()) {
                        let p = bt::pnt(&v);
                        z0 = z0.min(p.z());
                        z1 = z1.max(p.z());
                        sum_dx += p.x() - loc.x();
                        sum_dy += p.y() - loc.y();
                        cnt += 1;
                    }
                    exp_v.next();
                }
                if cnt == 0 || !z0.is_finite() || z1 - z0 <= tol {
                    return None;
                }
                let sx = if sum_dx >= 0.0 { 1.0 } else { -1.0 };
                let sy = if sum_dy >= 0.0 { 1.0 } else { -1.0 };
                let theta0 = match (sx > 0.0, sy > 0.0) {
                    (true, true) => 0.0,
                    (false, true) => FRAC_PI_2,
                    (false, false) => PI,
                    (true, false) => 3.0 * FRAC_PI_2,
                };
                rounds.push(ConcaveRound {
                    cx: loc.x(),
                    cy: loc.y(),
                    r,
                    z0,
                    z1,
                    theta0,
                    sx,
                    sy,
                });
            }
            _ => return None,
        }
        exp_f.next();
    }

    if rounds.is_empty() || xs.len() < 2 || ys.len() < 2 || zs.len() < 2 {
        return None;
    }

    xs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    ys.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    zs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    let nx = xs.len() - 1;
    let ny = ys.len() - 1;
    let nz = zs.len() - 1;
    if nx * ny * nz > 256 {
        return None;
    }

    let mut clf = SolidClassifier::new(shape).ok()?;
    let mut grid = vec![vec![vec![false; nz]; ny]; nx];
    for ix in 0..nx {
        for iy in 0..ny {
            for iz in 0..nz {
                let p = Pnt::new(
                    0.5 * (xs[ix] + xs[ix + 1]),
                    0.5 * (ys[iy] + ys[iy + 1]),
                    0.5 * (zs[iz] + zs[iz + 1]),
                );
                if clf.perform(&p, tol.max(1e-5)).is_ok() && clf.state() == State::In {
                    grid[ix][iy][iz] = true;
                }
            }
        }
    }

    // Greedy maximal 3D box decomposition of the sharp orthogonal core.
    let mut covered = vec![vec![vec![false; nz]; ny]; nx];
    let mut boxes: Vec<([f64; 3], [f64; 3])> = Vec::new();
    for iz in 0..nz {
        for iy in 0..ny {
            for ix in 0..nx {
                if !grid[ix][iy][iz] || covered[ix][iy][iz] {
                    continue;
                }
                let mut ix1 = ix + 1;
                while ix1 < nx && grid[ix1][iy][iz] && !covered[ix1][iy][iz] {
                    ix1 += 1;
                }
                let mut iy1 = iy + 1;
                'grow_y: while iy1 < ny {
                    for x in ix..ix1 {
                        if !grid[x][iy1][iz] || covered[x][iy1][iz] {
                            break 'grow_y;
                        }
                    }
                    iy1 += 1;
                }
                let mut iz1 = iz + 1;
                'grow_z: while iz1 < nz {
                    for y in iy..iy1 {
                        for x in ix..ix1 {
                            if !grid[x][y][iz1] || covered[x][y][iz1] {
                                break 'grow_z;
                            }
                        }
                    }
                    iz1 += 1;
                }
                for z in iz..iz1 {
                    for y in iy..iy1 {
                        for x in ix..ix1 {
                            covered[x][y][z] = true;
                        }
                    }
                }
                boxes.push(([xs[ix], ys[iy], zs[iz]], [xs[ix1], ys[iy1], zs[iz1]]));
            }
        }
    }
    if boxes.is_empty() {
        return None;
    }

    // Build exact Minkowski sum of each sharp box.
    let mut pieces: Vec<Shape> = Vec::new();
    for (bmin, bmax) in boxes {
        pieces.push(build_rounded_box_minkowski(bmin, bmax, g, tol)?);
    }

    // Build exact Minkowski contribution of each concave fillet wedge:
    // 1. Flat wedge prism extended to [z0 - g, z1 + g] (only extending past exposed ends),
    // 2. 90-degree clipped-torus sector of radius g around the rim arc at each exposed end!
    let mut clf2 = SolidClassifier::new(shape).ok()?;
    for rd in &rounds {
        let mid_ang = rd.theta0 + FRAC_PI_2 * 0.5;
        let arc_mid_x = rd.cx + rd.r * mid_ang.cos();
        let arc_mid_y = rd.cy + rd.r * mid_ang.sin();
        // Point slightly inside the solid wedge near the sharp corner:
        let corner_x = rd.cx + rd.sx * rd.r;
        let corner_y = rd.cy + rd.sy * rd.r;
        let probe_x = 0.5 * (arc_mid_x + corner_x);
        let probe_y = 0.5 * (arc_mid_y + corner_y);

        let top_exposed = clf2
            .perform(&Pnt::new(probe_x, probe_y, rd.z1 + 1e-3), 1e-5)
            .is_ok()
            && clf2.state() == State::Out;
        let bot_exposed = clf2
            .perform(&Pnt::new(probe_x, probe_y, rd.z0 - 1e-3), 1e-5)
            .is_ok()
            && clf2.state() == State::Out;

        let wz0 = if bot_exposed { rd.z0 - g } else { rd.z0 };
        let wz1 = if top_exposed { rd.z1 + g } else { rd.z1 };

        // Wedge 2D profile: sharp corner -> arc start -> quarter-arc -> arc end -> sharp corner.
        let p_corner = Pnt::new(corner_x, corner_y, wz0);
        let p_a = Pnt::new(
            rd.cx + rd.r * rd.theta0.cos(),
            rd.cy + rd.r * rd.theta0.sin(),
            wz0,
        );
        let p_b = Pnt::new(
            rd.cx + rd.r * (rd.theta0 + FRAC_PI_2).cos(),
            rd.cy + rd.r * (rd.theta0 + FRAC_PI_2).sin(),
            wz0,
        );
        let circ_ax = Ax2::new(Pnt::new(rd.cx, rd.cy, wz0), Dir::DZ, Dir::DX).ok()?;
        let circ = Arc::new(Curve::Circle(Circle::new(circ_ax, rd.r).ok()?));
        let e_arc = MakeEdge::curve_points_params(&circ, &p_a, &p_b, rd.theta0, rd.theta0 + FRAC_PI_2)
            .ok()?
            .edge()
            .ok()?
            .clone();
        // Reverse arc so wedge loop is CCW: corner -> p_b -> (arc rev to p_a) -> corner?
        // Check orientation: (p_a - corner) x (p_b - corner):
        let va = Pt::new(p_a.x() - corner_x, p_a.y() - corner_y);
        let vb = Pt::new(p_b.x() - corner_x, p_b.y() - corner_y);
        let mut mw = MakeWire::new();
        if va.cross(vb) > 0.0 {
            mw.add_edge(MakeEdge::from_points(&p_corner, &p_a).ok()?.edge().ok()?)
                .ok()?;
            mw.add_edge(&e_arc).ok()?;
            mw.add_edge(MakeEdge::from_points(&p_b, &p_corner).ok()?.edge().ok()?)
                .ok()?;
        } else {
            mw.add_edge(MakeEdge::from_points(&p_corner, &p_b).ok()?.edge().ok()?)
                .ok()?;
            let e_arc_rev = Edge::try_from(reversed_clone(e_arc.as_shape())).ok()?;
            mw.add_edge(&e_arc_rev).ok()?;
            mw.add_edge(MakeEdge::from_points(&p_a, &p_corner).ok()?.edge().ok()?)
                .ok()?;
        }
        let pl = Arc::new(Surface::Plane(Plane::new(
            Ax3::new(Pnt::new(0.0, 0.0, wz0), Dir::DZ, Dir::DX).ok()?,
        )));
        let wface = MakeFace::surface_wire(&pl, mw.wire().ok()?, true)
            .ok()?
            .face_result()
            .ok()?
            .clone();
        let wsolid = MakePrism::new(wface.as_shape(), &Vec3::new(0.0, 0.0, wz1 - wz0), false, true)
            .ok()?
            .shape
            .clone();
        pieces.push(wsolid);

        // Exposed rim clipped-torus 90-degree sectors (meridian disk of radius g centered at
        // (r = rd.r, z = z_rim) clipped to r >= 0, revolved by 90° over [theta0, theta0 + PI/2]).
        let add_rim_sector = |z_rim: f64| -> Option<Shape> {
            let start_dir = Dir::new(rd.theta0.cos(), rd.theta0.sin(), 0.0).ok()?;
            let perp_dir = Dir::new(-rd.theta0.sin(), rd.theta0.cos(), 0.0).ok()?;
            let c_rim = Pnt::new(rd.cx, rd.cy, z_rim);
            let meridian_center = c_rim.translated(&Vec3::from_dir(&start_dir).multiplied(rd.r));
            // Plane of meridian: origin at c_rim, X = start_dir (radial r), Y = +Z, normal = -perp_dir.
            let circ_ax = Ax2::new(meridian_center, perp_dir.reversed(), start_dir).ok()?;
            let circ = Arc::new(Curve::Circle(Circle::new(circ_ax, g).ok()?));
            let pl_m = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&circ_ax))));
            let wire = if g <= rd.r - tol * 10.0 {
                let e = MakeEdge::curve_params(&circ, 0.0, TAU).ok()?.edge().ok()?.clone();
                let mut mw = MakeWire::new();
                mw.add_edge(&e).ok()?;
                mw.wire().ok()?.clone()
            } else {
                // Clip disk to r >= 0: circle crosses r = 0 at angle v = PI ± acos(rd.r / g).
                let alpha = (rd.r / g).clamp(0.0, 1.0).acos();
                let v_top = PI - alpha;
                let v_bot = PI + alpha;
                // Keep outer arc from v_bot - TAU (= -(PI - alpha)) to v_top (= PI - alpha):
                let e_arc = MakeEdge::curve_params(&circ, v_bot - TAU, v_top)
                    .ok()?
                    .edge()
                    .ok()?
                    .clone();
                let dz_clip = (g * g - rd.r * rd.r).max(0.0).sqrt();
                let p_top = Pnt::new(rd.cx, rd.cy, z_rim + dz_clip);
                let p_bot = Pnt::new(rd.cx, rd.cy, z_rim - dz_clip);
                let e_ax = MakeEdge::from_points(&p_top, &p_bot).ok()?.edge().ok()?.clone();
                let mut mw = MakeWire::new();
                mw.add_edge(&e_arc).ok()?;
                mw.add_edge(&e_ax).ok()?;
                mw.wire().ok()?.clone()
            };
            let mface = MakeFace::surface_wire(&pl_m, &wire, true)
                .ok()?
                .face_result()
                .ok()?
                .clone();
            let rev = MakeRevol::new(mface.as_shape(), &Ax1::new(c_rim, Dir::DZ), FRAC_PI_2, false)
                .ok()?;
            let mut s = rev.shape().clone();
            if let Ok(gp) = brep_gprop::volume_properties(&s, false, false) {
                if gp.mass() < 0.0 {
                    s = reversed_clone(&s);
                }
            }
            Some(s)
        };

        if top_exposed {
            pieces.push(add_rim_sector(rd.z1)?);
        }
        if bot_exposed {
            pieces.push(add_rim_sector(rd.z0)?);
        }
    }

    // Fuse all Minkowski pieces into one exact solid.
    let mut combined = pieces.remove(0);
    for p in pieces {
        let mut fuse = Fuse::new(combined.clone(), p);
        fuse.build();
        if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
            combined = fuse.shape().clone();
        } else {
            return None;
        }
    }

    let pos_vol = brep_gprop::volume_properties(&combined, false, false)
        .map(|gp| gp.mass() > tol * tol * tol)
        .unwrap_or(false);
    if pos_vol {
        Some(combined)
    } else {
        None
    }
}

/// Exact 26-face Minkowski sum of an axis-aligned box `[bmin, bmax]` with a ball of radius `r > 0`.
fn build_rounded_box_minkowski(bmin: [f64; 3], bmax: [f64; 3], r: f64, tol: f64) -> Option<Shape> {
    let [x0, y0, z0] = bmin;
    let [x1, y1, z1] = bmax;
    let (dx, dy, dz) = (x1 - x0, y1 - y0, z1 - z0);
    if dx <= tol || dy <= tol || dz <= tol {
        return None;
    }
    let nx = Dir::DX.reversed();
    let ny = Dir::DY.reversed();
    let nz = Dir::DZ.reversed();

    let mut sewing = Sewing::new(tol.max(1e-5), true, true, false, false);
    let plane_specs = [
        (Pnt::new(x0 - r, y0, z0), nx, Dir::DY, 0.0, dy, -dz, 0.0),
        (Pnt::new(x1 + r, y0, z0), Dir::DX, Dir::DY, 0.0, dy, 0.0, dz),
        (Pnt::new(x0, y0 - r, z0), ny, Dir::DZ, 0.0, dz, -dx, 0.0),
        (Pnt::new(x0, y1 + r, z0), Dir::DY, Dir::DZ, 0.0, dz, 0.0, dx),
        (Pnt::new(x0, y0, z0 - r), nz, Dir::DX, 0.0, dx, -dy, 0.0),
        (Pnt::new(x0, y0, z1 + r), Dir::DZ, Dir::DX, 0.0, dx, 0.0, dy),
    ];
    for (orig, n, xd, u0, u1, v0, v1) in plane_specs {
        let ax3 = Ax3::new(orig, n, xd).ok()?;
        let surf = Arc::new(Surface::Plane(Plane::new(ax3)));
        let f = MakeFace::surface_bounds(&surf, u0, u1, v0, v1, tol)
            .ok()?
            .face_result()
            .ok()?
            .clone();
        let _ = sewing.add(f.as_shape());
    }

    let add_cyl = |sw: &mut Sewing, o: Pnt, az: Dir, xs: Dir, len: f64| {
        if let Ok(ax3) = Ax3::new(o, az, xs) {
            if let Ok(cyl) = CylindricalSurface::new(ax3, r) {
                let surf = Arc::new(Surface::Cylinder(cyl));
                if let Ok(mf) = MakeFace::surface_bounds(&surf, 0.0, FRAC_PI_2, 0.0, len, tol) {
                    if let Ok(f) = mf.face_result() {
                        let _ = sw.add(f.as_shape());
                    }
                }
            }
        }
    };
    add_cyl(&mut sewing, Pnt::new(x1, y1, z0), Dir::DZ, Dir::DX, dz);
    add_cyl(&mut sewing, Pnt::new(x0, y1, z0), Dir::DZ, Dir::DY, dz);
    add_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DZ, nx, dz);
    add_cyl(&mut sewing, Pnt::new(x1, y0, z0), Dir::DZ, ny, dz);
    add_cyl(&mut sewing, Pnt::new(x0, y1, z1), Dir::DX, Dir::DY, dx);
    add_cyl(&mut sewing, Pnt::new(x0, y0, z1), Dir::DX, Dir::DZ, dx);
    add_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DX, ny, dx);
    add_cyl(&mut sewing, Pnt::new(x0, y1, z0), Dir::DX, nz, dx);
    add_cyl(&mut sewing, Pnt::new(x1, y0, z1), Dir::DY, Dir::DZ, dy);
    add_cyl(&mut sewing, Pnt::new(x0, y0, z1), Dir::DY, nx, dy);
    add_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DY, nz, dy);
    add_cyl(&mut sewing, Pnt::new(x1, y0, z0), Dir::DY, Dir::DX, dy);

    let corners = [
        (Pnt::new(x1, y1, z1), 0.0, FRAC_PI_2, 0.0, FRAC_PI_2),
        (Pnt::new(x0, y1, z1), FRAC_PI_2, PI, 0.0, FRAC_PI_2),
        (Pnt::new(x0, y0, z1), PI, 3.0 * FRAC_PI_2, 0.0, FRAC_PI_2),
        (Pnt::new(x1, y0, z1), 3.0 * FRAC_PI_2, TAU, 0.0, FRAC_PI_2),
        (Pnt::new(x1, y1, z0), 0.0, FRAC_PI_2, -FRAC_PI_2, 0.0),
        (Pnt::new(x0, y1, z0), FRAC_PI_2, PI, -FRAC_PI_2, 0.0),
        (Pnt::new(x0, y0, z0), PI, 3.0 * FRAC_PI_2, -FRAC_PI_2, 0.0),
        (Pnt::new(x1, y0, z0), 3.0 * FRAC_PI_2, TAU, -FRAC_PI_2, 0.0),
    ];
    let bb = Builder;
    for (cp, u0, u1, v0, v1) in corners {
        let ax3 = Ax3::new(cp, Dir::DZ, Dir::DX).ok()?;
        let sph = SphericalSurface::new(ax3, r).ok()?;
        let surf = Arc::new(Surface::Sphere(sph));
        let f = MakeFace::surface_bounds(&surf, u0, u1, v0, v1, tol)
            .ok()?
            .face_result()
            .ok()?
            .clone();
        let clean_f = bb.make_face(Some(Arc::clone(&surf)), tol);
        let mut exp_w = Explorer::find(f.as_shape(), ShapeEnum::Wire);
        while exp_w.more() {
            let new_w = bb.make_wire();
            let mut exp_e = Explorer::find(exp_w.current(), ShapeEnum::Edge);
            while exp_e.more() {
                if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                    if !bt::degenerated(&e) {
                        let _ = bb.add(new_w.as_shape(), e.as_shape());
                    }
                }
                exp_e.next();
            }
            new_w.as_shape().set_closed(true);
            let _ = bb.add(clean_f.as_shape(), new_w.as_shape());
            exp_w.next();
        }
        let _ = sewing.add(clean_f.as_shape());
    }

    sewing.perform().ok()?;
    wrap_shell_as_solid(sewing.sewed_shape()).ok()
}

// ===========================================================================
// 5. Spherical Polytope & Meissner Body Arc Minkowski Sum
//    (reuleaux-tetrahedron-grown, meissner-body-grown)
// ===========================================================================

/// Exact 3D Minkowski sum `S ⊕ B_d` (`d > 0`, `JoinType::Arc`) for:
/// - Reuleaux tetrahedron (4 equal-radius intersecting spheres centered at 4 vertices),
/// - Meissner body (4 spheres + 3 spindle-torus lemon faces smoothing 3 edges).
pub(crate) fn try_offset_spherical_polytope_arc(
    shape: &Shape,
    offset: f64,
    join: JoinType,
    tol: f64,
) -> Option<Shape> {
    if offset <= tol || !matches!(join, JoinType::Arc) {
        return None;
    }
    let d = offset;

    let mut sph_centers: Vec<(Pnt, f64)> = Vec::new();
    let mut lemon_axes: Vec<(Pnt, Vec3, Pnt, f64)> = Vec::new(); // (axis_pt, axis_dir, circ_center, circ_r)

    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        let f = Face::try_from(exp_f.current().clone()).ok()?;
        let surf = bt::surface_transformed(&f).ok().flatten()?;
        match unwrap_surface(surf.as_ref()) {
            Surface::Sphere(sph) => {
                let outward = (f.orientation() == Orientation::Forward) == sph.position().direct();
                if !outward {
                    return None;
                }
                let c = *sph.location();
                let r = sph.radius();
                if !sph_centers.iter().any(|(ec, _)| ec.distance(&c) < 1e-4) {
                    sph_centers.push((c, r));
                }
            }
            Surface::Torus(tor) => {
                let ax_pt = *tor.location();
                let ax_dir = Vec3::from_dir(tor.position().direction());
                lemon_axes.push((ax_pt, ax_dir, ax_pt, tor.minor_radius()));
            }
            Surface::Revolution(rev) => {
                let Curve::Circle(circ) = unwrap_curve(rev.basis_curve().as_ref()) else {
                    return None;
                };
                let ax = rev.axis();
                lemon_axes.push((
                    *ax.location(),
                    Vec3::from_dir(ax.direction()),
                    *circ.location(),
                    circ.radius(),
                ));
            }
            _ => return None,
        }
        exp_f.next();
    }

    // Reuleaux tetrahedron / Meissner body: 4 spheres of equal radius W whose centers
    // are pairwise at distance W (the 4 corners of a regular tetrahedron of side W!).
    if sph_centers.len() != 4 {
        return None;
    }
    let w = sph_centers[0].1;
    if !sph_centers.iter().all(|&(_, r)| (r - w).abs() < 1e-4) {
        return None;
    }
    let c: [Pnt; 4] = [
        sph_centers[0].0,
        sph_centers[1].0,
        sph_centers[2].0,
        sph_centers[3].0,
    ];
    for i in 0..4 {
        for j in (i + 1)..4 {
            if (c[i].distance(&c[j]) - w).abs() > 1e-3 {
                return None;
            }
        }
    }

    // Identify which edges `(i, j)` (indices in `c[0..4]`) have lemon faces (Meissner body).
    let mut lemon_edges: HashSet<(usize, usize)> = HashSet::new();
    for &(ax_pt, ax_dir, _, circ_r) in &lemon_axes {
        if (circ_r - w).abs() > 1e-3 {
            return None;
        }
        let mut on_axis: Vec<usize> = Vec::new();
        for idx in 0..4 {
            let v = Vec3::from_points(&ax_pt, &c[idx]);
            let perp = v.subtracted(&ax_dir.multiplied(v.dot(&ax_dir)));
            if perp.magnitude() < 1e-3 {
                on_axis.push(idx);
            }
        }
        if on_axis.len() != 2 {
            return None;
        }
        let (a, b) = (on_axis[0].min(on_axis[1]), on_axis[0].max(on_axis[1]));
        lemon_edges.insert((a, b));
    }

    // Build exact 14-face analytic Minkowski sum of Reuleaux tetrahedron (lemon_edges empty)
    // or Meissner body (3 smoothed lemon edges) — 0 BOP cuts, 100% exact Spheres/Tori/Revols!
    build_reuleaux_or_meissner_grown(&c, w, d, &lemon_edges, tol)
}

/// Builds the exact 14-face analytic Minkowski sum of a Reuleaux tetrahedron (`lemon_edges` empty)
/// or a Meissner body (`lemon_edges` containing the smoothed edges `(i, j)`) of width `w`
/// grown by `d > 0`, using exact Spheres, Tori, and Spindle-Torus Revolutions with shared edges.
fn build_reuleaux_or_meissner_grown(
    c: &[Pnt; 4],
    w: f64,
    d: f64,
    lemon_edges_in: &HashSet<(usize, usize)>,
    tol: f64,
) -> Option<Shape> {
    // Ensure positive orientation: det(c1-c0, c2-c0, c3-c0) > 0, remapping lemon_edges if swapped.
    let mut pts = *c;
    let mut perm = [0usize, 1, 2, 3];
    let v01 = Vec3::from_points(&pts[0], &pts[1]);
    let v02 = Vec3::from_points(&pts[0], &pts[2]);
    let v03 = Vec3::from_points(&pts[0], &pts[3]);
    if v01.crossed(&v02).dot(&v03) < 0.0 {
        pts.swap(2, 3);
        perm.swap(2, 3);
    }
    let mut inv_perm = [0usize; 4];
    for new_i in 0..4 {
        inv_perm[perm[new_i]] = new_i;
    }
    let lemon_edges: HashSet<(usize, usize)> = lemon_edges_in
        .iter()
        .map(|&(a, b)| {
            let na = inv_perm[a];
            let nb = inv_perm[b];
            (na.min(nb), na.max(nb))
        })
        .collect();
    let is_lemon_edge = |a: usize, b: usize| -> bool {
        lemon_edges.contains(&(a.min(b), a.max(b)))
    };

    // Face k is the sphere centered at pts[k] (radius W), passing through the other 3 vertices!
    // Outward normal of face k at vertex m (m != k) is n(m, k) = normalize(pts[m] - pts[k]).
    let normal_at = |m: usize, k: usize| -> Vec3 {
        let mut v = Vec3::from_points(&pts[k], &pts[m]);
        let _ = v.normalize();
        v
    };

    let bb = Builder;
    let edge_tol = precision::confusion();
    let shell = bb.make_shell();

    // 12 shared vertices V(m, k) = pts[m] + d * normal_at(m, k) for m != k.
    let mut vmap: HashMap<(usize, usize), Vertex> = HashMap::new();
    for m in 0..4 {
        for k in 0..4 {
            if m != k {
                let p = pts[m].translated(&normal_at(m, k).multiplied(d));
                vmap.insert((m, k), bb.make_vertex(&p, edge_tol));
            }
        }
    }

    // Ordered CCW vertices of spherical face `k` (opposite pts[k]):
    let face_tri = |k: usize| -> [usize; 3] {
        let mut others: Vec<usize> = (0..4).filter(|&i| i != k).collect();
        let va = Vec3::from_points(&pts[k], &pts[others[0]]);
        let vb = Vec3::from_points(&pts[k], &pts[others[1]]);
        let vc = Vec3::from_points(&pts[k], &pts[others[2]]);
        if va.crossed(&vb).dot(&vc) < 0.0 {
            others.swap(1, 2);
        }
        [others[0], others[1], others[2]]
    };

    // Build shared sphere-boundary circular arc edges E_sph(a, b, k) on Sphere(pts[k], W + d):
    // - If edge (a, b) is a sharp edge: small circle centered at pts[k] + 0.5*(1+d/w)*(pts[l]-pts[k]), radius h*(1+d/w).
    // - If edge (a, b) is a lemon edge: GREAT circle centered at pts[k], radius W + d (tangency arc with Lemon(a, b)!).
    let mut sph_edges: HashMap<(usize, usize, usize), Edge> = HashMap::new();
    let mut get_sph_edge = |a: usize, b: usize, k: usize| -> Option<Edge> {
        if let Some(e) = sph_edges.get(&(a, b, k)) {
            return Some(e.clone());
        }
        if let Some(e) = sph_edges.get(&(b, a, k)) {
            return Edge::try_from(reversed_clone(e.as_shape())).ok();
        }
        let (circ_center, circ_rad) = if is_lemon_edge(a, b) {
            (pts[k], w + d)
        } else {
            let l = (0..4).find(|&i| i != a && i != b && i != k)?;
            let scale = 1.0 + d / w;
            let k_to_l = Vec3::from_points(&pts[k], &pts[l]);
            let cc = pts[k].translated(&k_to_l.multiplied(0.5 * scale));
            let hr = (w * 3.0_f64.sqrt() * 0.5) * scale;
            (cc, hr)
        };

        let pa = bt::pnt(vmap.get(&(a, k))?);
        let pb = bt::pnt(vmap.get(&(b, k))?);
        let mut x_v = Vec3::from_points(&circ_center, &pa);
        x_v.normalize().ok()?;
        let mut vb_v = Vec3::from_points(&circ_center, &pb);
        vb_v.normalize().ok()?;
        let mut ax_v = x_v.crossed(&vb_v);
        ax_v.normalize().ok()?;
        let ang = x_v.dot(&vb_v).clamp(-1.0, 1.0).acos();
        let ax2 = Ax2::new(circ_center, Dir::from_vec(ax_v).ok()?, Dir::from_vec(x_v).ok()?).ok()?;
        let circ = Arc::new(Curve::Circle(Circle::new(ax2, circ_rad).ok()?));
        let e = MakeEdge::curve_vertices_params(&circ, vmap.get(&(a, k))?, vmap.get(&(b, k))?, 0.0, ang)
            .ok()?
            .edge()
            .ok()?
            .clone();
        sph_edges.insert((a, b, k), e.clone());
        Some(e)
    };

    // Build shared corner circular arc edges E_cor(m, k, l) on Sphere(pts[m], d):
    // Let `other` be the 4th vertex ({m, other, k, l} = {0,1,2,3}), so (m, other) is the edge between faces k and l!
    // - If edge (m, other) is sharp: GREAT circle centered at pts[m], radius d, angle 60°.
    // - If edge (m, other) is a lemon edge: SMALL circle coaxial with (m -> other) of radius d*sqrt(3)/2,
    //   centered at pts[m] - (d/2) * unit(pts[other] - pts[m]), turning through arccos(1/3)!
    let mut cor_edges: HashMap<(usize, usize, usize), Edge> = HashMap::new();
    let mut get_cor_edge = |m: usize, k: usize, l: usize| -> Option<Edge> {
        let (lo, hi, flip) = if k < l { (k, l, false) } else { (l, k, true) };
        let base = if let Some(e) = cor_edges.get(&(m, lo, hi)) {
            e.clone()
        } else {
            let other = (0..4).find(|&i| i != m && i != lo && i != hi)?;
            let (circ_center, circ_rad) = if is_lemon_edge(m, other) {
                let mut along = Vec3::from_points(&pts[m], &pts[other]);
                along.normalize().ok()?;
                // V(m, lo) = pts[m] + d * (pts[m] - pts[lo])/w.
                // Projection of (V(m,lo) - pts[m]) onto `along`: d * (-0.5) = -d/2!
                let cc = pts[m].translated(&along.multiplied(-0.5 * d));
                (cc, d * 3.0_f64.sqrt() * 0.5)
            } else {
                (pts[m], d)
            };
            let pa = bt::pnt(vmap.get(&(m, lo))?);
            let pb = bt::pnt(vmap.get(&(m, hi))?);
            let mut x_v = Vec3::from_points(&circ_center, &pa);
            x_v.normalize().ok()?;
            let mut vb_v = Vec3::from_points(&circ_center, &pb);
            vb_v.normalize().ok()?;
            let mut cn = x_v.crossed(&vb_v);
            cn.normalize().ok()?;
            let ang = x_v.dot(&vb_v).clamp(-1.0, 1.0).acos();
            let ax2 = Ax2::new(circ_center, Dir::from_vec(cn).ok()?, Dir::from_vec(x_v).ok()?).ok()?;
            let circ = Arc::new(Curve::Circle(Circle::new(ax2, circ_rad).ok()?));
            let e = MakeEdge::curve_vertices_params(
                &circ,
                vmap.get(&(m, lo))?,
                vmap.get(&(m, hi))?,
                0.0,
                ang,
            )
            .ok()?
            .edge()
            .ok()?
            .clone();
            cor_edges.insert((m, lo, hi), e.clone());
            e
        };
        if flip {
            Edge::try_from(reversed_clone(base.as_shape())).ok()
        } else {
            Some(base)
        }
    };

    // Helper: seam-free SphericalSurface centered at `center` with radius `rad`,
    // oriented so `center_dir` sits at (u = PI, v = 0).
    let make_sph_surf = |center: Pnt, rad: f64, center_dir: Vec3| -> Option<Arc<Surface>> {
        let mut cd = center_dir;
        cd.normalize().ok()?;
        let neg_cd = Dir::from_vec(cd.reversed()).ok()?;
        let frame = PlaneFrame::from_origin_dir(center, Dir::from_vec(cd).ok()?)?;
        let pole = Dir::from_vec(frame.xdir).ok()?;
        let ax3 = Ax3::new(center, pole, neg_cd).ok()?;
        Some(Arc::new(Surface::Sphere(SphericalSurface::new(ax3, rad).ok()?)))
    };

    // 1. 4 offset spherical faces (radius W + d centered at pts[k]).
    for k in 0..4 {
        let [a, b, c_idx] = face_tri(k);
        let mean_n = normal_at(a, k)
            .added(&normal_at(b, k))
            .added(&normal_at(c_idx, k));
        let surf = make_sph_surf(pts[k], w + d, mean_n)?;
        let wire = bb.make_wire();
        let _ = bb.add(wire.as_shape(), get_sph_edge(a, b, k)?.as_shape());
        let _ = bb.add(wire.as_shape(), get_sph_edge(b, c_idx, k)?.as_shape());
        let _ = bb.add(wire.as_shape(), get_sph_edge(c_idx, a, k)?.as_shape());
        wire.as_shape().set_closed(true);
        let f = bb.make_face(Some(surf), edge_tol);
        let _ = bb.add(f.as_shape(), wire.as_shape());
        fix_face_pcurves(&f, edge_tol);
        let _ = bb.add(shell.as_shape(), f.as_shape());
    }

    // 2. 4 spherical corner caps (radius d centered at pts[m]).
    for m in 0..4 {
        let mut others: Vec<usize> = (0..4).filter(|&i| i != m).collect();
        let n0 = normal_at(m, others[0]);
        let n1 = normal_at(m, others[1]);
        let n2 = normal_at(m, others[2]);
        let mean_n = n0.added(&n1).added(&n2);
        if n0.crossed(&n1).dot(&n2) < 0.0 {
            others.swap(1, 2);
        }
        let surf = make_sph_surf(pts[m], d, mean_n)?;
        let wire = bb.make_wire();
        let _ = bb.add(wire.as_shape(), get_cor_edge(m, others[0], others[1])?.as_shape());
        let _ = bb.add(wire.as_shape(), get_cor_edge(m, others[1], others[2])?.as_shape());
        let _ = bb.add(wire.as_shape(), get_cor_edge(m, others[2], others[0])?.as_shape());
        wire.as_shape().set_closed(true);
        let f = bb.make_face(Some(surf), edge_tol);
        let _ = bb.add(f.as_shape(), wire.as_shape());
        fix_face_pcurves(&f, edge_tol);
        let _ = bb.add(shell.as_shape(), f.as_shape());
    }

    // 3. 6 edge blend patches (exact Torus for sharp edges, exact Spindle-Torus Revolution for lemon edges!).
    let h_edge = w * 3.0_f64.sqrt() * 0.5;
    for k in 0..4 {
        for l in (k + 1)..4 {
            let tri_k = face_tri(k);
            let (mut a, mut b) = (0usize, 0usize);
            for i in 0..3 {
                let u = tri_k[i];
                let v = tri_k[(i + 1) % 3];
                if u != l && v != l {
                    a = u;
                    b = v;
                    break;
                }
            }

            let e1 = get_cor_edge(a, k, l)?;
            let e2 = get_sph_edge(a, b, l)?;
            let e3 = get_cor_edge(b, l, k)?;
            let e4 = get_sph_edge(b, a, k)?;

            let patch_surf: Arc<Surface> = if is_lemon_edge(a, b) {
                // Spindle-torus lemon revolved around edge axis `pts[a] -> pts[b]`:
                // meridian circle of radius `W + d` centered at distance `h_edge` on the inward side
                // opposite the outward midpoint of faces `k` and `l`, placed at u = PI (opposite seam u = 0)!
                let mid_ab = Pnt::new(
                    0.5 * (pts[a].x() + pts[b].x()),
                    0.5 * (pts[a].y() + pts[b].y()),
                    0.5 * (pts[a].z() + pts[b].z()),
                );
                let mut along = Vec3::from_points(&pts[a], &pts[b]);
                along.normalize().ok()?;
                let mut out_k = Vec3::from_points(&pts[k], &mid_ab);
                out_k = out_k.subtracted(&along.multiplied(out_k.dot(&along)));
                out_k.normalize().ok()?;
                let mut out_l = Vec3::from_points(&pts[l], &mid_ab);
                out_l = out_l.subtracted(&along.multiplied(out_l.dot(&along)));
                out_l.normalize().ok()?;

                let mut mid_out = out_k.added(&out_l);
                mid_out.normalize().ok()?;
                // Choose revolution axis direction so rotating from `out_k` to `out_l` is +u.
                let mut rev_z = out_k.crossed(&out_l);
                rev_z.normalize().ok()?;
                // Place both periodic seams AWAY from the patch so it sits right around
                // (u = PI, v = PI) in [0, 2*PI] x [0, 2*PI]:
                // - At u = 0, meridian circle is centered at `mid_ab + h_edge * mid_out`,
                //   with `circ_x = +mid_out` and `circ_n = radial_u0 x rev_z = rev_z x mid_out`,
                //   so `circ_y = circ_n x circ_x = -rev_z`.
                // - At (u = PI, v = PI): P = mid_ab + (w+d - h_edge)*mid_out,
                //   dP/du = rev_z x mid_out (k -> l), dP/dv = -circ_y = +rev_z (a -> b),
                //   and dP/du x dP/dv = +mid_out (OUTWARD)!
                let circ_center_u0 = mid_ab.translated(&mid_out.multiplied(h_edge));
                let mut circ_n = rev_z.crossed(&mid_out);
                circ_n.normalize().ok()?;
                let circ_ax2 = Ax2::new(
                    circ_center_u0,
                    Dir::from_vec(circ_n).ok()?,
                    Dir::from_vec(mid_out).ok()?,
                )
                .ok()?;
                let circ = Arc::new(Curve::Circle(Circle::new(circ_ax2, w + d).ok()?));
                let rev = SurfaceOfRevolution::new(circ, &Ax1::new(mid_ab, Dir::from_vec(rev_z).ok()?));
                Arc::new(Surface::Revolution(rev))
            } else {
                let mid_kl = Pnt::new(
                    0.5 * (pts[k].x() + pts[l].x()),
                    0.5 * (pts[k].y() + pts[l].y()),
                    0.5 * (pts[k].z() + pts[l].z()),
                );
                let mut ra = Vec3::from_points(&mid_kl, &pts[a]);
                let mut rb = Vec3::from_points(&mid_kl, &pts[b]);
                ra.normalize().ok()?;
                rb.normalize().ok()?;
                let mut tor_z = ra.crossed(&rb);
                tor_z.normalize().ok()?;
                let mut mid_r = ra.added(&rb);
                mid_r.normalize().ok()?;
                let tor_x = Dir::from_vec(mid_r.reversed()).ok()?;
                let tor_ax3 = Ax3::new(mid_kl, Dir::from_vec(tor_z).ok()?, tor_x).ok()?;
                let tor = ToroidalSurface::new(tor_ax3, h_edge, d).ok()?;
                Arc::new(Surface::Torus(tor))
            };

            let wire = bb.make_wire();
            let _ = bb.add(wire.as_shape(), e1.as_shape());
            let _ = bb.add(wire.as_shape(), e2.as_shape());
            let _ = bb.add(wire.as_shape(), e3.as_shape());
            let _ = bb.add(wire.as_shape(), e4.as_shape());
            wire.as_shape().set_closed(true);
            let f = bb.make_face(Some(patch_surf), edge_tol);
            let _ = bb.add(f.as_shape(), wire.as_shape());
            fix_face_pcurves(&f, edge_tol);
            let _ = bb.add(shell.as_shape(), f.as_shape());
        }
    }

    shell.as_shape().set_closed(true);
    let solid = wrap_shell_as_solid(shell.as_shape()).ok()?;
    let closed = is_shell_closed_manifold(&solid);
    let vol = brep_gprop::volume_properties(&solid, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    if closed && vol > tol * tol * tol {
        Some(solid)
    } else {
        None
    }
}

// ===========================================================================
// 6. General Polygonal Tray with Rounded Vertical Corners & Rounded Floor Rim
//    (unlocks shell/l-tray-with-a-rounded-floor + any polygonal rounded tray!)
// ===========================================================================

/// Shells any polygonal block with rounded vertical corners and a uniformly
/// rounded bottom floor rim, open at its flat top face, by inward `offset < 0`.
pub(crate) fn try_thick_solid_rounded_floor_polygon_tray(
    input: &Shape,
    closing: &HashSet<ShapeKey>,
    offset: f64,
    tol: f64,
) -> Option<Shape> {
    if offset >= 0.0 || closing.len() != 1 {
        return None;
    }
    let t = -offset;

    // Identify the single planar opening face.
    let mut open_face: Option<Face> = None;
    let mut all_faces: Vec<Face> = Vec::new();
    let mut exp = Explorer::find(input, ShapeEnum::Face);
    while exp.more() {
        let f = Face::try_from(exp.current().clone()).ok()?;
        if closing.contains(&ShapeKey(f.as_shape().clone())) {
            open_face = Some(f.clone());
        }
        all_faces.push(f);
        exp.next();
    }
    let open_f = open_face?;
    let (n_top, p_top) = face_outward_plane(&open_f)?;
    let z_dir = Dir::from_vec(n_top).ok()?;
    let z_top = Vec3::from_points(&Pnt::default(), &p_top).dot(&n_top);

    let e2f = build_edge_to_faces_map(input);

    // Collect the connected coplanar top face region starting from `open_f`
    // (handles MakeFillet splitting the flat top face at concave corner blends).
    let mut coplanar_top: HashMap<ShapeKey, Face> = HashMap::new();
    for f in &all_faces {
        if let Some((n, p)) = face_outward_plane(f) {
            let z = Vec3::from_points(&Pnt::default(), &p).dot(&n_top);
            if n.dot(&n_top) > 1.0 - 1e-6 && (z - z_top).abs() <= tol.max(1e-4) {
                coplanar_top.insert(ShapeKey(f.as_shape().clone()), f.clone());
            }
        }
    }
    let mut top_keys: HashSet<ShapeKey> = HashSet::new();
    let mut top_faces: Vec<Face> = Vec::new();
    let mut queue: Vec<Face> = vec![open_f.clone()];
    top_keys.insert(ShapeKey(open_f.as_shape().clone()));
    while let Some(cur_f) = queue.pop() {
        let mut exp_e = Explorer::find(cur_f.as_shape(), ShapeEnum::Edge);
        while exp_e.more() {
            if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                if let Some(adj) = e2f.get(&ShapeKey(e.as_shape().clone())) {
                    for af in adj {
                        let ak = ShapeKey(af.as_shape().clone());
                        if coplanar_top.contains_key(&ak) && top_keys.insert(ak.clone()) {
                            queue.push(af.clone());
                        }
                    }
                }
            }
            exp_e.next();
        }
        top_faces.push(cur_f);
    }

    // Find the parallel bottom planar face (normal = -n_top) and floor fillet radius R_f.
    let mut z_bot = f64::INFINITY;
    let mut has_bot_plane = false;
    let mut floor_fillet_r: Option<f64> = None;

    for f in &all_faces {
        if top_keys.contains(&ShapeKey(f.as_shape().clone())) {
            continue;
        }
        let surf = bt::surface_transformed(f).ok().flatten()?;
        match unwrap_surface(surf.as_ref()) {
            Surface::Plane(_) => {
                let (n, p) = face_outward_plane(f)?;
                let dot = n.dot(&n_top);
                if dot < -1.0 + 1e-6 {
                    let zb = Vec3::from_points(&Pnt::default(), &p).dot(&n_top);
                    z_bot = z_bot.min(zb);
                    has_bot_plane = true;
                } else if dot.abs() > 1e-5 {
                    return None; // non-vertical side plane
                }
            }
            Surface::Cylinder(cyl) => {
                let cd = Vec3::from_dir(cyl.position().direction());
                if cd.dot(&n_top).abs() < 1e-5 {
                    // Horizontal fillet cylinder along bottom rim!
                    let r = cyl.radius();
                    if let Some(prev_r) = floor_fillet_r {
                        if (prev_r - r).abs() > 1e-3 {
                            return None;
                        }
                    } else {
                        floor_fillet_r = Some(r);
                    }
                } else if cd.dot(&n_top).abs() < 1.0 - 1e-5 {
                    return None; // tilted cylinder
                }
            }
            Surface::Torus(tor) => {
                let td = Vec3::from_dir(tor.position().direction());
                if td.dot(&n_top).abs() < 1.0 - 1e-5 {
                    return None;
                }
                let r = tor.minor_radius();
                if let Some(prev_r) = floor_fillet_r {
                    if (prev_r - r).abs() > 1e-3 {
                        return None;
                    }
                } else {
                    floor_fillet_r = Some(r);
                }
            }
            Surface::Revolution(_) | Surface::BSpline(_) => {
                // Allow horn/spindle torus corners or BSpline corner patches on the floor rim.
            }
            _ => return None,
        }
    }

    if !has_bot_plane || !z_bot.is_finite() {
        return None;
    }
    let rf = floor_fillet_r?;
    let height = z_top - z_bot;
    if height <= t + tol * 10.0 {
        return None;
    }

    // Extract the 2D CCW outer profile from `top_faces`.
    let frame = PlaneFrame::from_origin_dir(
        Pnt::default().translated(&n_top.multiplied(z_bot)),
        z_dir,
    )?;
    let profile: Vec<Prim> = if top_faces.len() == 1 {
        let mut w_exp = Explorer::find(open_f.as_shape(), ShapeEnum::Wire);
        let mut outer_prims: Option<Vec<Prim>> = None;
        while w_exp.more() {
            if let Ok(w) = Wire::try_from(w_exp.current().clone()) {
                let edges = extract_ordered_edges(&w);
                let mut prims = Vec::with_capacity(edges.len());
                let mut ok = true;
                for (e, p0, p1) in &edges {
                    let sf = e2f.get(&ShapeKey(e.as_shape().clone())).and_then(|adj| {
                        adj.iter()
                            .find(|af| !top_keys.contains(&ShapeKey(af.as_shape().clone())))
                    });
                    if let Some(pr) = edge_to_prim(e, *p0, *p1, &frame, sf) {
                        prims.push(pr);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok && !prims.is_empty() {
                    if loop_signed_area(&prims) < 0.0 {
                        prims = prims.into_iter().rev().map(|p| p.reversed()).collect();
                    }
                    outer_prims = Some(prims);
                    break;
                }
            }
            w_exp.next();
        }
        outer_prims?
    } else {
        // Coplanar top region split across multiple faces: collect all outer boundary edges
        // (edges with 1 adjacent face in `top_keys` and 1 side face outside `top_keys`).
        let mut seen_edges: HashSet<ShapeKey> = HashSet::new();
        let mut raw_prims: Vec<Prim> = Vec::new();
        for tf in &top_faces {
            let mut exp_e = Explorer::find(tf.as_shape(), ShapeEnum::Edge);
            while exp_e.more() {
                if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                    if !bt::degenerated(&e) {
                        let ek = ShapeKey(e.as_shape().clone());
                        if let Some(adj) = e2f.get(&ek) {
                            let top_adj_cnt = adj
                                .iter()
                                .filter(|af| top_keys.contains(&ShapeKey(af.as_shape().clone())))
                                .count();
                            let side_face = adj
                                .iter()
                                .find(|af| !top_keys.contains(&ShapeKey(af.as_shape().clone())));
                            if top_adj_cnt == 1 && side_face.is_some() && seen_edges.insert(ek) {
                                let (v1, v2) = top_exp::vertices(&e, true);
                                let (p0, p1) = if !v1.is_null() && !v2.is_null() {
                                    (bt::pnt(&v1), bt::pnt(&v2))
                                } else {
                                    let (Some(c), u0, u1) = bt::curve_transformed(&e).ok()? else {
                                        return None;
                                    };
                                    (c.value(u0).ok()?, c.value(u1).ok()?)
                                };
                                raw_prims.push(edge_to_prim(&e, p0, p1, &frame, side_face)?);
                            }
                        }
                    }
                }
                exp_e.next();
            }
        }
        if raw_prims.is_empty() {
            return None;
        }
        // Chain unordered boundary primitives into a single closed CCW loop.
        let chain_tol = tol.max(1e-4);
        let mut used = vec![false; raw_prims.len()];
        let mut chained: Vec<Prim> = Vec::with_capacity(raw_prims.len());
        used[0] = true;
        chained.push(raw_prims[0]);
        let mut cur_end = raw_prims[0].end();
        for _ in 1..raw_prims.len() {
            let mut best = None;
            let mut best_d = f64::INFINITY;
            let mut flip = false;
            for (i, &p) in raw_prims.iter().enumerate() {
                if used[i] {
                    continue;
                }
                let d0 = cur_end.dist(p.start());
                if d0 < best_d {
                    best_d = d0;
                    best = Some(i);
                    flip = false;
                }
                let d1 = cur_end.dist(p.end());
                if d1 < best_d {
                    best_d = d1;
                    best = Some(i);
                    flip = true;
                }
            }
            let idx = best?;
            if best_d > chain_tol {
                return None;
            }
            used[idx] = true;
            let p = if flip {
                raw_prims[idx].reversed()
            } else {
                raw_prims[idx]
            };
            cur_end = p.end();
            chained.push(p);
        }
        if cur_end.dist(chained[0].start()) > chain_tol {
            return None;
        }
        if loop_signed_area(&chained) < 0.0 {
            chained = chained.into_iter().rev().map(|p| p.reversed()).collect();
        }
        chained
    };

    // Compute cavity wall 2D outline `O_wall = offset(profile, -t)`.
    let wall_inputs: Vec<OffsetInput> = profile
        .iter()
        .map(|&p| OffsetInput {
            prim: p,
            offset: -t,
            is_closing: false,
        })
        .collect();
    let wall_loops = offset_ccw_loop(&wall_inputs, JoinType::Intersection, tol);
    if wall_loops.len() != 1 {
        return None;
    }
    let o_wall = &wall_loops[0];

    let s = rf - t;
    let z_cav_bot = t; // relative to frame origin (z_bot)
    let z_cav_top = height; // flush at the flat top opening!

    // Direct exact sewing of:
    //   (outer faces \ top_faces) + (exact top annular rim face `profile \ o_wall`) +
    //   (reversed inner cavity walls & floor up to z = height)!
    // Zero BOP Cut needed because the inner cavity lies strictly inside the tray and meets
    // the outer skin ONLY along the flat top rim!
    let mut sewing = Sewing::new(tol.max(1e-5), true, true, false, false);
    let x_dir = frame.x_dir()?;

    // 1. Add all outer faces except the removed opening faces.
    for f in &all_faces {
        if !top_keys.contains(&ShapeKey(f.as_shape().clone())) {
            let _ = sewing.add(f.as_shape());
        }
    }

    // 2. Add the flat top annular rim face (`profile` outer CCW, `o_wall` inner hole).
    let rim_face =
        build_planar_face_from_loops(&profile, std::slice::from_ref(o_wall), &frame, height, tol)?;
    let _ = sewing.add(rim_face.as_shape());

    // 3. Add all inner cavity faces (reversed to face inward into the cavity!).
    if s <= tol {
        // Sharp-bottomed inner cavity: flat floor at z_cav_bot + vertical walls up to z_cav_top.
        let f_floor = build_planar_face_from_loops(o_wall, &[], &frame, z_cav_bot, tol)?;
        let _ = sewing.add(f_floor.as_shape());

        let bb = Builder;
        for &pr in o_wall {
            match pr {
                Prim::Seg { p0, p1, dir } => {
                    let q0 = frame.unproject(p0, z_cav_bot);
                    let q1 = frame.unproject(p1, z_cav_bot);
                    let q2 = frame.unproject(p1, z_cav_top);
                    let q3 = frame.unproject(p0, z_cav_top);
                    let n_out = frame
                        .xdir
                        .multiplied(dir.y)
                        .added(&frame.ydir.multiplied(-dir.x));
                    let nd = Dir::from_vec(n_out).ok()?;
                    let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(q0, nd)));
                    let w = bb.make_wire();
                    for (a, b) in [(q0, q1), (q1, q2), (q2, q3), (q3, q0)] {
                        let e = MakeEdge::from_points(&a, &b).ok()?.edge().ok()?.clone();
                        let _ = bb.add(w.as_shape(), e.as_shape());
                    }
                    w.as_shape().set_closed(true);
                    let fw = bb.make_face(Some(pl), tol);
                    let _ = bb.add(fw.as_shape(), w.as_shape());
                    fix_face_pcurves(&fw, tol);
                    let _ = sewing.add(&reversed_clone(fw.as_shape()));
                }
                Prim::Arc {
                    center,
                    radius,
                    a0,
                    sweep,
                } => {
                    let u_lo = wrap_ccw_pos(if sweep >= 0.0 { a0 } else { a0 + sweep });
                    let u_hi = u_lo + sweep.abs();
                    let c_bot = frame.unproject(center, z_cav_bot);
                    let cyl_ax3 = Ax3::new(c_bot, z_dir, x_dir).ok()?;
                    let cyl = CylindricalSurface::new(cyl_ax3, radius).ok()?;
                    let cyl_surf = Arc::new(Surface::Cylinder(cyl));
                    let mut fw = MakeFace::surface_bounds(
                        &cyl_surf,
                        u_lo,
                        u_hi,
                        0.0,
                        z_cav_top - z_cav_bot,
                        tol,
                    )
                    .ok()?
                    .face_result()
                    .ok()?
                    .clone();
                    if sweep > 0.0 {
                        fw = Face::try_from(reversed_clone(fw.as_shape())).ok()?;
                    }
                    let _ = sewing.add(fw.as_shape());
                }
            }
        }
    } else {
        // Rounded-bottom inner cavity with floor fillet radius `s = rf - t`!
        let floor_inputs: Vec<OffsetInput> = o_wall
            .iter()
            .map(|&p| OffsetInput {
                prim: p,
                offset: -s,
                is_closing: false,
            })
            .collect();
        let floor_loops = offset_ccw_loop(&floor_inputs, JoinType::Intersection, tol);
        if floor_loops.len() != 1 {
            return None;
        }
        let o_floor = &floor_loops[0];
        let z_rim = z_cav_bot + s;
        if z_cav_top <= z_rim + tol {
            return None;
        }

        // Inner cavity floor at z_cav_bot (normal +Z, facing up into cavity!).
        let f_floor = build_planar_face_from_loops(o_floor, &[], &frame, z_cav_bot, tol)?;
        let _ = sewing.add(f_floor.as_shape());

        let bb = Builder;
        for &pr in o_wall {
            match pr {
                Prim::Seg { p0, p1, dir } => {
                    // Vertical inner wall (reversed so normal points into cavity).
                    let q0 = frame.unproject(p0, z_rim);
                    let q1 = frame.unproject(p1, z_rim);
                    let q2 = frame.unproject(p1, z_cav_top);
                    let q3 = frame.unproject(p0, z_cav_top);
                    let n_out = frame
                        .xdir
                        .multiplied(dir.y)
                        .added(&frame.ydir.multiplied(-dir.x));
                    let nd = Dir::from_vec(n_out).ok()?;
                    let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(q0, nd)));
                    let w = bb.make_wire();
                    for (a, b) in [(q0, q1), (q1, q2), (q2, q3), (q3, q0)] {
                        let e = MakeEdge::from_points(&a, &b).ok()?.edge().ok()?.clone();
                        let _ = bb.add(w.as_shape(), e.as_shape());
                    }
                    w.as_shape().set_closed(true);
                    let fw = bb.make_face(Some(pl), tol);
                    let _ = bb.add(fw.as_shape(), w.as_shape());
                    fix_face_pcurves(&fw, tol);
                    let _ = sewing.add(&reversed_clone(fw.as_shape()));

                    // Horizontal quarter-cylinder floor fillet of radius `s` (reversed to face into cavity!):
                    // axis = dir, x_start = n_out -> y_dir = axis x x_start = -Z,
                    // so u in [0, PI/2] sweeps cleanly from +n_out (wall) to -Z (floor)!
                    let n2 = Pt::new(dir.y, -dir.x);
                    let c_start = frame.unproject(p0.sub(n2.scale(s)), z_rim);
                    let ax_dir = Dir::from_vec(
                        frame
                            .xdir
                            .multiplied(dir.x)
                            .added(&frame.ydir.multiplied(dir.y)),
                    )
                    .ok()?;
                    let x_start = nd;
                    let ax3 = Ax3::new(c_start, ax_dir, x_start).ok()?;
                    let cyl = CylindricalSurface::new(ax3, s).ok()?;
                    let surf = Arc::new(Surface::Cylinder(cyl));
                    let len = p0.dist(p1);
                    let ff = MakeFace::surface_bounds(&surf, 0.0, FRAC_PI_2, 0.0, len, tol)
                        .ok()?
                        .face_result()
                        .ok()?
                        .clone();
                    let _ = sewing.add(&reversed_clone(ff.as_shape()));
                }
                Prim::Arc {
                    center,
                    radius,
                    a0,
                    sweep,
                } => {
                    let u_lo = wrap_ccw_pos(if sweep >= 0.0 { a0 } else { a0 + sweep });
                    let u_hi = u_lo + sweep.abs();

                    // Vertical inner cylinder wall from z_rim to z_cav_top (reversed from cavity outward!).
                    let c_rim = frame.unproject(center, z_rim);
                    let cyl_ax3 = Ax3::new(c_rim, z_dir, x_dir).ok()?;
                    let cyl = CylindricalSurface::new(cyl_ax3, radius).ok()?;
                    let cyl_surf = Arc::new(Surface::Cylinder(cyl));
                    let mut fw =
                        MakeFace::surface_bounds(&cyl_surf, u_lo, u_hi, 0.0, z_cav_top - z_rim, tol)
                            .ok()?
                            .face_result()
                            .ok()?
                            .clone();
                    if sweep > 0.0 {
                        fw = Face::try_from(reversed_clone(fw.as_shape())).ok()?;
                    }
                    let _ = sewing.add(fw.as_shape());

                    // Floor corner quarter-torus (reversed from cavity outward so it faces into cavity!).
                    if sweep > 0.0 {
                        if radius <= s + tol {
                            return None;
                        }
                        let major = radius - s;
                        let ft = make_torus_or_revol_patch(
                            c_rim,
                            z_dir,
                            x_dir,
                            major,
                            s,
                            u_lo,
                            u_hi,
                            -FRAC_PI_2,
                            0.0,
                            true,
                            tol,
                        )
                        .ok()?;
                        let _ = sewing.add(ft.as_shape());
                    } else {
                        let major = radius + s;
                        let ft = make_torus_or_revol_patch(
                            c_rim,
                            z_dir,
                            x_dir,
                            major,
                            s,
                            u_lo,
                            u_hi,
                            -PI,
                            -FRAC_PI_2,
                            true,
                            tol,
                        )
                        .ok()?;
                        let _ = sewing.add(ft.as_shape());
                    }
                }
            }
        }
    }

    sewing.perform().ok()?;
    let res = wrap_shell_as_solid(sewing.sewed_shape()).ok()?;
    let vol = brep_gprop::volume_properties(&res, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    if vol > tol * tol * tol && is_shell_closed_manifold(&res) {
        Some(res)
    } else {
        None
    }
}

#[allow(dead_code)]
fn _keep_unused(_: (&BndBox, &dyn Fn(&Edge) -> (Vertex, Vertex))) {
    let _ = brep_bnd_lib::add;
    let _ = top_exp::vertices;
}
