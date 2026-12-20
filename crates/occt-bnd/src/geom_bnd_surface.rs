//! GeomBndLib surfaces (ModelingData/TKGeomBase/GeomBndLib, OCCT 8.0.2), which BndLib_AddSurface::Add / AddOptimal
//! delegate to: GeomBndLib_Surface's dispatch and the elementary evaluators Plane, Cylinder, Cone, Sphere, Torus
//! (Box and BoxOptimal, which is Box for all but the torus).
//!
//! Not ported (they return `Error::Failure`): Bezier, B-spline, revolution, extrusion and offset surfaces, the
//! sampled GeomBndLib_OtherSurface, and the torus BoxOptimal (OtherSurface with MathOpt PSO/Powell).

use crate::bndlib;
use crate::error::{Error, Result};
use crate::geom_bnd_lib::circle_arc_box;
use crate::BndBox;
use occt_geom::{BezierSurface, GeomAdaptorSurface, SurfaceType};
use occt_gp::precision::{angular, confusion, is_infinite, is_negative_infinite as neg_inf, is_positive_infinite as pos_inf, p_confusion, REAL_EPSILON};
use occt_gp::{elclib, elslib, Circ, Cone, Cylinder, Dir, Pln, Pnt, Sphere, Vec3};
use std::f64::consts::PI;

fn geom_err(_: occt_geom::Error) -> Error {
    Error::Failure("GeomBndLib: geometry evaluation failed")
}

fn open_min(d: &Dir, b: &mut BndBox) {
    if d.is_parallel(&Dir::DX, angular()) {
        if d.x() > 0. { b.open_x_min() } else { b.open_x_max() }
    } else if d.is_parallel(&Dir::DY, angular()) {
        if d.y() > 0. { b.open_y_min() } else { b.open_y_max() }
    } else if d.is_parallel(&Dir::DZ, angular()) {
        if d.z() > 0. { b.open_z_min() } else { b.open_z_max() }
    } else {
        b.open_x_min();
        b.open_y_min();
        b.open_z_min();
    }
}
fn open_max(d: &Dir, b: &mut BndBox) {
    if d.is_parallel(&Dir::DX, angular()) {
        if d.x() > 0. { b.open_x_max() } else { b.open_x_min() }
    } else if d.is_parallel(&Dir::DY, angular()) {
        if d.y() > 0. { b.open_y_max() } else { b.open_y_min() }
    } else if d.is_parallel(&Dir::DZ, angular()) {
        if d.z() > 0. { b.open_z_max() } else { b.open_z_min() }
    } else {
        b.open_x_max();
        b.open_y_max();
        b.open_z_max();
    }
}
fn open_min_max(d: &Dir, b: &mut BndBox) {
    if d.is_parallel(&Dir::DX, angular()) {
        b.open_x_max();
        b.open_x_min();
    } else if d.is_parallel(&Dir::DY, angular()) {
        b.open_y_max();
        b.open_y_min();
    } else if d.is_parallel(&Dir::DZ, angular()) {
        b.open_z_max();
        b.open_z_min();
    } else {
        b.open_x_min();
        b.open_y_min();
        b.open_z_min();
        b.open_x_max();
        b.open_y_max();
        b.open_z_max();
    }
}

// ------------------------------------------------------------------------------------------- plane

fn plane_bary_center(pl: &Pln, umin: f64, umax: f64, vmin: f64, vmax: f64) -> Pnt {
    let (u1i, u2i, v1i, v2i) = (is_infinite(umin), is_infinite(umax), is_infinite(vmin), is_infinite(vmax));
    let u = if u1i && u2i {
        0.
    } else if u1i {
        umax - 10.
    } else if u2i {
        umin + 10.
    } else {
        (umin + umax) / 2.
    };
    let v = if v1i && v2i {
        0.
    } else if v1i {
        vmax - 10.
    } else if v2i {
        vmin + 10.
    } else {
        (vmin + vmax) / 2.
    };
    elslib::value_pln(u, v, pl)
}

/// GeomBndLib_Plane::Box(U1, U2, V1, V2, Tol).
pub fn plane_box(pl: &Pln, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64) -> BndBox {
    let mut b = BndBox::new();
    if is_infinite(vmin) || is_infinite(vmax) || is_infinite(umin) || is_infinite(umax) {
        // TreatInfinitePlane
        let n = pl.axis().direction();
        let loc = plane_bary_center(pl, umin, umax, vmin, vmax);
        if n.is_parallel(&Dir::DX, REAL_EPSILON) {
            b.add_pnt(&loc);
            b.open_y_min();
            b.open_y_max();
            b.open_z_min();
            b.open_z_max();
        } else if n.is_parallel(&Dir::DY, REAL_EPSILON) {
            b.add_pnt(&loc);
            b.open_x_min();
            b.open_x_max();
            b.open_z_min();
            b.open_z_max();
        } else if n.is_parallel(&Dir::DZ, REAL_EPSILON) {
            b.add_pnt(&loc);
            b.open_x_min();
            b.open_x_max();
            b.open_y_min();
            b.open_y_max();
        } else {
            b.set_whole();
            return b;
        }
        b.enlarge(tol);
        return b;
    }
    b.add_pnt(&elslib::value_pln(umin, vmin, pl));
    b.add_pnt(&elslib::value_pln(umin, vmax, pl));
    b.add_pnt(&elslib::value_pln(umax, vmin, pl));
    b.add_pnt(&elslib::value_pln(umax, vmax, pl));
    b.enlarge(tol);
    b
}

// ------------------------------------------------------------------------------------------- cylinder, cone

/// The V-range skeleton shared by GeomBndLib_Cylinder::Box and GeomBndLib_Cone::Box.
fn axial_box(d: &Dir, vmin: f64, vmax: f64, tol: f64, name: &'static str, at0: impl Fn(&mut BndBox), mut comp: impl FnMut(f64, f64, &mut BndBox)) -> Result<BndBox> {
    let mut b = BndBox::new();
    if neg_inf(vmin) {
        if neg_inf(vmax) {
            return Err(Error::Failure(name));
        } else if pos_inf(vmax) {
            at0(&mut b);
            open_min_max(d, &mut b);
        } else {
            comp(0., vmax, &mut b);
            open_min(d, &mut b);
        }
    } else if pos_inf(vmin) {
        if neg_inf(vmax) {
            at0(&mut b);
            open_min_max(d, &mut b);
        } else if pos_inf(vmax) {
            return Err(Error::Failure(name));
        } else {
            comp(0., vmax, &mut b);
            open_max(d, &mut b);
        }
    } else if neg_inf(vmax) {
        comp(vmin, 0., &mut b);
        open_min(d, &mut b);
    } else if pos_inf(vmax) {
        comp(vmin, 0., &mut b);
        open_max(d, &mut b);
    } else {
        comp(vmin, vmax, &mut b);
    }
    b.enlarge(tol);
    Ok(b)
}

/// GeomBndLib_Cylinder::Box(U1, U2, V1, V2, Tol).
pub fn cylinder_box(cyl: &Cylinder, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64) -> Result<BndBox> {
    let pos = *cyl.position();
    let r = cyl.radius();
    let d = *cyl.axis().direction();
    axial_box(
        &d,
        vmin,
        vmax,
        tol,
        "GeomBndLib_Cylinder::Box - bad parameter",
        |b| b.add(&circle_arc_box(&elslib::cylinder_v_iso(&pos, r, 0.), umin, umax, 0.)),
        |v1, v2, b| {
            let c = elslib::cylinder_v_iso(&pos, r, v1);
            b.add(&circle_arc_box(&c, umin, umax, 0.));
            let mut t = Vec3::from_dir(&d);
            t.multiply(v2 - v1);
            let c = Circ::new(c.position().translated(&t), c.radius()).expect("a translated circle keeps its radius");
            b.add(&circle_arc_box(&c, umin, umax, 0.));
        },
    )
}

fn cone_iso(b: &mut BndBox, c: &Circ, umin: f64, umax: f64) {
    if c.radius() > confusion() {
        b.add(&circle_arc_box(c, umin, umax, 0.));
    } else {
        b.add_pnt(c.location());
    }
}

/// GeomBndLib_Cone::Box(U1, U2, V1, V2, Tol).
pub fn cone_box(cone: &Cone, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64) -> Result<BndBox> {
    let pos = *cone.position();
    let (r, ang) = (cone.ref_radius(), cone.semi_angle());
    let d = *cone.axis().direction();
    axial_box(
        &d,
        vmin,
        vmax,
        tol,
        "GeomBndLib_Cone::Box - bad parameter",
        |b| cone_iso(b, &elslib::cone_v_iso(&pos, r, ang, 0.), umin, umax),
        |v1, v2, b| {
            cone_iso(b, &elslib::cone_v_iso(&pos, r, ang, v1), umin, umax);
            cone_iso(b, &elslib::cone_v_iso(&pos, r, ang, v2), umin, umax);
        },
    )
}

// ------------------------------------------------------------------------------------------- sphere

fn sphere_full(s: &Sphere, tol: f64) -> BndBox {
    let mut b = BndBox::new();
    let p = s.location();
    let r = s.radius();
    b.update(p.x() - r, p.y() - r, p.z() - r, p.x() + r, p.y() + r, p.z() + r);
    b.enlarge(tol);
    b
}

fn compute_sphere(s: &Sphere, umin: f64, umax: f64, vmin: f64, vmax: f64, b: &mut BndBox) {
    let p = *s.location();
    let r = s.radius();
    let (xmin, xmax, ymin, ymax, zmin, zmax) = (p.x() - r, p.x() + r, p.y() - r, p.y() + r, p.z() - r, p.z() + r);
    let uper = 2. * PI - p_confusion();
    let vper = PI - p_confusion();
    if umax - umin >= uper && vmax - vmin >= vper {
        b.update(xmin, ymin, zmin, xmax, ymax, zmax);
        return;
    }
    let u_end = umin + 2. * PI;
    let pos = *s.position();
    let ext = [
        Pnt::new(xmin, p.y(), p.z()),
        Pnt::new(xmax, p.y(), p.z()),
        Pnt::new(p.x(), ymin, p.z()),
        Pnt::new(p.x(), ymax, p.z()),
        Pnt::new(p.x(), p.y(), zmin),
        Pnt::new(p.x(), p.y(), zmax),
    ];
    for pe in &ext {
        let (u, v) = elslib::sphere_parameters(&pos, r, pe);
        let u = elclib::in_period(u, umin, u_end);
        if u >= umin && u <= umax && v >= vmin && v <= vmax {
            b.add_pnt(pe);
        }
    }
    b.add(&circle_arc_box(&elslib::sphere_u_iso(&pos, r, umin), vmin, vmax, 0.));
    b.add(&circle_arc_box(&elslib::sphere_u_iso(&pos, r, umax), vmin, vmax, 0.));
    b.add(&circle_arc_box(&elslib::sphere_v_iso(&pos, r, vmin), umin, umax, 0.));
    b.add(&circle_arc_box(&elslib::sphere_v_iso(&pos, r, vmax), umin, umax, 0.));
}

/// GeomBndLib_Sphere::Box(U1, U2, V1, V2, Tol).
pub fn sphere_box(s: &Sphere, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64) -> BndBox {
    if umin.abs() < angular() && (umax - 2. * PI).abs() < angular() && (vmin + PI / 2.).abs() < angular() && (vmax - PI / 2.).abs() < angular() {
        return sphere_full(s, tol);
    }
    let mut b = BndBox::new();
    compute_sphere(s, umin, umax, vmin, vmax, &mut b);
    b.enlarge(tol);
    b
}

// ------------------------------------------------------------------------------------------- bezier surface

/// Exact homogeneous de Casteljau trimming of a 1D Bezier curve `[wx, wy, wz, w]`
/// from `[0, 1]` to `[t1, t2]` (`0 <= t1 <= t2 <= 1`).
fn trim_bezier_1d(pts: &mut [[f64; 4]], t1: f64, t2: f64) {
    let n = pts.len();
    if n <= 1 {
        return;
    }
    if t2 < 1.0 {
        let s = 1.0 - t2;
        let mut left = vec![[0.0; 4]; n];
        left[0] = pts[0];
        for r in 1..n {
            for i in 0..(n - r) {
                for c in 0..4 {
                    pts[i][c] = s * pts[i][c] + t2 * pts[i + 1][c];
                }
            }
            left[r] = pts[0];
        }
        pts.copy_from_slice(&left);
    }
    if t1 > 0.0 && t2 > 0.0 {
        let alpha = (t1 / t2).clamp(0.0, 1.0);
        let s = 1.0 - alpha;
        let mut right = vec![[0.0; 4]; n];
        right[n - 1] = pts[n - 1];
        for r in 1..n {
            for i in 0..(n - r) {
                for c in 0..4 {
                    pts[i][c] = s * pts[i][c] + alpha * pts[i + 1][c];
                }
            }
            right[n - 1 - r] = pts[n - 1 - r];
        }
        pts.copy_from_slice(&right);
    }
}

/// GeomBndLib_BezierSurface::Box(U1, U2, V1, V2, Tol): strictly conservative bounding box computed from the
/// exact control net convex hull of the de Casteljau-trimmed sub-patch on `[umin, umax] x [vmin, vmax]`.
pub fn bezier_surface_box(bz: &BezierSurface, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64) -> Result<BndBox> {
    let (u0, u1) = if umin <= umax { (umin, umax) } else { (umax, umin) };
    let (v0, v1) = if vmin <= vmax { (vmin, vmax) } else { (vmax, vmin) };
    let t_u1 = u0.clamp(0.0, 1.0);
    let t_u2 = u1.clamp(0.0, 1.0);
    let t_v1 = v0.clamp(0.0, 1.0);
    let t_v2 = v1.clamp(0.0, 1.0);

    let mut b = BndBox::new();
    let full_u = t_u1 <= p_confusion() && (1.0 - t_u2) <= p_confusion();
    let full_v = t_v1 <= p_confusion() && (1.0 - t_v2) <= p_confusion();
    if full_u && full_v {
        for p in bz.poles() {
            b.add_pnt(p);
        }
        b.enlarge(tol);
        return Ok(b);
    }

    let nb_u = bz.nb_u_poles() as usize;
    let nb_v = bz.nb_v_poles() as usize;
    let rational = bz.is_u_rational() || bz.is_v_rational();
    let poles = bz.poles();
    let weights = bz.weights();
    let mut grid = Vec::with_capacity(nb_u * nb_v);
    for idx in 0..(nb_u * nb_v) {
        let p = poles[idx];
        let w = if rational { weights[idx] } else { 1.0 };
        grid.push([p.x() * w, p.y() * w, p.z() * w, w]);
    }

    if !full_v {
        for i in 0..nb_u {
            let row = &mut grid[i * nb_v..(i + 1) * nb_v];
            trim_bezier_1d(row, t_v1, t_v2);
        }
    }
    if !full_u {
        let mut col = vec![[0.0; 4]; nb_u];
        for j in 0..nb_v {
            for i in 0..nb_u {
                col[i] = grid[i * nb_v + j];
            }
            trim_bezier_1d(&mut col, t_u1, t_u2);
            for i in 0..nb_u {
                grid[i * nb_v + j] = col[i];
            }
        }
    }

    for hp in &grid {
        let w = hp[3];
        if w.abs() <= occt_gp::gp::resolution() {
            return Err(Error::Failure("GeomBndLib_BezierSurface::Box - degenerate rational weight"));
        }
        let inv_w = 1.0 / w;
        b.add_pnt(&Pnt::new(hp[0] * inv_w, hp[1] * inv_w, hp[2] * inv_w));
    }
    b.enlarge(tol);
    Ok(b)
}

// ------------------------------------------------------------------------------------------- dispatch

/// GeomBndLib_Surface(adaptor).Box(U1, U2, V1, V2, Tol).
pub fn surface_box(s: &GeomAdaptorSurface, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64) -> Result<BndBox> {
    match s.get_type() {
        SurfaceType::Plane => Ok(plane_box(&s.plane().map_err(geom_err)?, umin, umax, vmin, vmax, tol)),
        SurfaceType::Cylinder => cylinder_box(&s.cylinder().map_err(geom_err)?, umin, umax, vmin, vmax, tol),
        SurfaceType::Cone => cone_box(&s.cone().map_err(geom_err)?, umin, umax, vmin, vmax, tol),
        SurfaceType::Sphere => Ok(sphere_box(&s.sphere().map_err(geom_err)?, umin, umax, vmin, vmax, tol)),
        SurfaceType::Torus => {
            let mut b = BndBox::new();
            bndlib::add_torus_range(&s.torus().map_err(geom_err)?, umin, umax, vmin, vmax, tol, &mut b)?;
            Ok(b)
        }
        SurfaceType::BezierSurface => bezier_surface_box(s.bezier().map_err(geom_err)?, umin, umax, vmin, vmax, tol),
        _ => Err(Error::Failure("GeomBndLib: free-form, swept, offset and other surfaces are not ported")),
    }
}

/// GeomBndLib_Surface(adaptor).BoxOptimal(U1, U2, V1, V2, Tol) (plane, cylinder, cone, sphere: = Box).
pub fn surface_box_optimal(s: &GeomAdaptorSurface, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64) -> Result<BndBox> {
    match s.get_type() {
        SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere => surface_box(s, umin, umax, vmin, vmax, tol),
        _ => Err(Error::Failure("GeomBndLib: BoxOptimal of this surface (OtherSurface, MathOpt PSO/Powell) is not ported")),
    }
}

/// BndLib_AddSurface::Add(S, UMin, UMax, VMin, VMax, Tol, B).
pub fn add_surface_range(s: &GeomAdaptorSurface, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    let r = surface_box(s, umin, umax, vmin, vmax, tol)?;
    b.add(&r);
    Ok(())
}
/// BndLib_AddSurface::Add(S, Tol, B).
pub fn add_surface(s: &GeomAdaptorSurface, tol: f64, b: &mut BndBox) -> Result<()> {
    add_surface_range(s, s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter(), tol, b)
}
/// BndLib_AddSurface::AddOptimal(S, UMin, UMax, VMin, VMax, Tol, B).
pub fn add_surface_optimal_range(s: &GeomAdaptorSurface, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    let r = surface_box_optimal(s, umin, umax, vmin, vmax, tol)?;
    b.add(&r);
    Ok(())
}
/// BndLib_AddSurface::AddOptimal(S, Tol, B).
pub fn add_surface_optimal(s: &GeomAdaptorSurface, tol: f64, b: &mut BndBox) -> Result<()> {
    add_surface_optimal_range(s, s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter(), tol, b)
}
