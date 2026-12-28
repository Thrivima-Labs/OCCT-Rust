//! Port of `BRepOffset.hxx` / `BRepOffset.cxx`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::sync::Arc;

use occt_geom::{
    ConicalSurface, CylindricalSurface, GeomSurface, HSurface, OffsetSurface, Plane,
    RectangularTrimmedSurface, SphericalSurface, Surface, ToroidalSurface,
};
use occt_gp::{precision, Ax1, Pnt, Vec3, XYZ};
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Edge, Explorer, Face, ShapeEnum};

use crate::enums::OffsetStatus;
use crate::error::Result;

/// Port of `BRepOffset::Surface`.
///
/// Computes the offset surface of `surf` at signed distance `offset`.
/// Returns `(result_surface, status)`. For analytic surfaces where possible,
/// returns the exact analytic surface; otherwise falls back to
/// `Geom_OffsetSurface`.
pub fn surface(surf: &HSurface, offset: f64, allow_c0: bool) -> Result<(HSurface, OffsetStatus)> {
    let tol = precision::confusion();
    let mut status = OffsetStatus::Good;
    let mut result: Option<HSurface> = None;

    match surf.as_ref() {
        Surface::Plane(p) => {
            let x = Vec3::from_dir(p.position().x_direction());
            let y = Vec3::from_dir(p.position().y_direction());
            let mut t = x.crossed(&y);
            t.multiply(offset);
            let mut ax = *p.position();
            let loc = ax.location().translated(&t);
            ax.set_location(loc);
            result = Some(Arc::new(Surface::Plane(Plane::new(ax))));
        }
        Surface::Cylinder(c) => {
            let mut radius = c.radius();
            let mut axis = *c.position();
            if axis.direct() {
                radius += offset;
            } else {
                radius -= offset;
            }
            if radius >= tol {
                result = Some(Arc::new(Surface::Cylinder(CylindricalSurface::new(
                    axis, radius,
                )?)));
            } else if radius <= -tol {
                let ax1 = Ax1::new(*axis.location(), *axis.direction());
                axis.rotate(&ax1, std::f64::consts::PI);
                result = Some(Arc::new(Surface::Cylinder(CylindricalSurface::new(
                    axis,
                    radius.abs(),
                )?)));
                status = OffsetStatus::Reversed;
            } else {
                status = OffsetStatus::Degenerated;
            }
        }
        Surface::Cone(c) => {
            let mut alpha = c.semi_angle();
            let (sin_alpha, cos_alpha) = occt_libm::sin_cos(alpha);
            let mut radius = c.ref_radius() + offset * cos_alpha;
            let mut axis = *c.position();
            if radius >= 0.0 {
                let mut z = Vec3::from_dir(axis.direction());
                z.multiply(-offset * sin_alpha);
                axis.translate(&z);
            } else {
                radius = -radius;
                let mut z = Vec3::from_dir(axis.direction());
                z.multiply(-offset * sin_alpha);
                axis.translate(&z);
                let ax1 = Ax1::new(*axis.location(), *axis.direction());
                axis.rotate(&ax1, std::f64::consts::PI);
                alpha = -alpha;
            }
            result = Some(Arc::new(Surface::Cone(ConicalSurface::new(
                axis, alpha, radius,
            )?)));
        }
        Surface::Sphere(s) => {
            let mut radius = s.radius();
            let mut axis = *s.position();
            if axis.direct() {
                radius += offset;
            } else {
                radius -= offset;
            }
            if radius >= tol {
                result = Some(Arc::new(Surface::Sphere(SphericalSurface::new(
                    axis, radius,
                )?)));
            } else if radius <= -tol {
                let ax1 = Ax1::new(*axis.location(), *axis.direction());
                axis.rotate(&ax1, std::f64::consts::PI);
                axis.z_reverse();
                result = Some(Arc::new(Surface::Sphere(SphericalSurface::new(
                    axis, -radius,
                )?)));
                status = OffsetStatus::Reversed;
            } else {
                status = OffsetStatus::Degenerated;
            }
        }
        Surface::Torus(s) => {
            let major_radius = s.major_radius();
            let mut minor_radius = s.minor_radius();
            let axis = *s.position();
            if minor_radius < major_radius {
                if axis.direct() {
                    minor_radius += offset;
                } else {
                    minor_radius -= offset;
                }
                if minor_radius >= tol {
                    result = Some(Arc::new(Surface::Torus(ToroidalSurface::new(
                        axis,
                        major_radius,
                        minor_radius,
                    )?)));
                } else if minor_radius <= -tol {
                    status = OffsetStatus::Reversed;
                } else {
                    status = OffsetStatus::Degenerated;
                }
            }
        }
        Surface::RectangularTrimmed(s) => {
            let (u1, u2, v1, v2) = s.bounds();
            let (off, st) = surface(s.basis_surface(), offset, allow_c0)?;
            status = st;
            result = Some(Arc::new(Surface::RectangularTrimmed(
                RectangularTrimmedSurface::with_bounds(off, u1, u2, v1, v2)?,
            )));
        }
        Surface::Revolution(_)
        | Surface::LinearExtrusion(_)
        | Surface::BSpline(_)
        | Surface::Offset(_)
        | Surface::Bezier(_) => {}
    }

    let out = match result {
        Some(s) => s,
        None => Arc::new(Surface::Offset(OffsetSurface::new(
            Arc::clone(surf),
            offset,
            allow_c0,
        )?)),
    };
    Ok((out, status))
}

/// Port of `BRepOffset::CollapseSingularities`.
///
/// For a BSpline surface, checks each of the 4 parametric boundary rows/columns
/// and collapses near-singular sides to their center of gravity.
pub fn collapse_singularities(surf: &HSurface, face: &Face, the_precision: f64) -> HSurface {
    let bspline = match surf.as_ref() {
        Surface::BSpline(bs) => bs,
        _ => return Arc::clone(surf),
    };

    let mut degen_pnt: Vec<Pnt> = Vec::new();
    let mut degen_tol: Vec<f64> = Vec::new();
    let mut exp = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        if let Ok(edge) = Edge::try_from(exp.current().clone()) {
            if bt::degenerated(&edge) {
                let (v1, v2) = top_exp::vertices(&edge, false);
                if !v1.is_null() && !v2.is_null() && v1.is_same(&v2) {
                    degen_pnt.push(bt::pnt(&v1));
                    degen_tol.push(bt::tolerance_vertex(&v1));
                }
            }
        }
        exp.next();
    }

    let nb_u = bspline.nb_u_poles();
    let nb_v = bspline.nb_v_poles();
    let mut copy: Option<occt_geom::BSplineSurface> = None;

    // sides: {U=0, V=0, U=1, V=1} using 1-based OCCT pole indices
    let row_start = [1i32, 1, nb_u, 1];
    let col_start = [1i32, 1, 1, nb_v];
    let row_step = [0i32, 1, 0, 1];
    let col_step = [1i32, 0, 1, 0];
    let nb_steps = [nb_v, nb_u, nb_v, nb_u];
    let gp_res = occt_gp::gp::resolution();

    for i_side in 0..4 {
        let mut sum = XYZ::default();
        let n = nb_steps[i_side];
        for i_pole in 0..n {
            let r = row_start[i_side] + i_pole * row_step[i_side];
            let c = col_start[i_side] + i_pole * col_step[i_side];
            if let Ok(p) = bspline.pole(r, c) {
                sum += p.xyz();
            }
        }
        let center = Pnt::from_xyz(sum.divided(n as f64));

        let mut is_collapsed = true;
        let mut is_singular = true;
        let mut is_degen = vec![true; degen_pnt.len()];

        for i_pole in 0..n {
            let r = row_start[i_side] + i_pole * row_step[i_side];
            let c = col_start[i_side] + i_pole * col_step[i_side];
            if let Ok(pole) = bspline.pole(r, c) {
                let dist_cg = center.distance(&pole);
                if dist_cg > gp_res {
                    is_collapsed = false;
                }
                if dist_cg > the_precision {
                    is_singular = false;
                }
                for d in 0..is_degen.len() {
                    if is_degen[d] && degen_pnt[d].distance(&pole) >= degen_tol[d] {
                        is_degen[d] = false;
                    }
                }
            }
        }

        if is_collapsed {
            continue;
        }

        if !is_singular {
            let mut nb_fit = 0;
            let mut idx = 0;
            for flag in &is_degen {
                if *flag {
                    degen_pnt.remove(idx);
                    degen_tol.remove(idx);
                    nb_fit += 1;
                } else {
                    idx += 1;
                }
            }
            is_singular = nb_fit == 1;
        }

        if is_singular {
            let cpy = copy.get_or_insert_with(|| bspline.clone());
            for i_pole in 0..n {
                let r = row_start[i_side] + i_pole * row_step[i_side];
                let c = col_start[i_side] + i_pole * col_step[i_side];
                cpy.set_pole(r, c, center);
            }
        }
    }

    match copy {
        Some(c) => Arc::new(Surface::BSpline(c)),
        None => Arc::clone(surf),
    }
}
