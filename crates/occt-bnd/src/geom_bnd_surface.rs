//! GeomBndLib surfaces (ModelingData/TKGeomBase/GeomBndLib, OCCT 8.0.2), which BndLib_AddSurface::Add / AddOptimal
//! delegate to: GeomBndLib_Surface's dispatch and the elementary evaluators Plane, Cylinder, Cone, Sphere, Torus
//! (Box and BoxOptimal, which is Box for all but the torus).
//!
//! Not ported (they return `Error::Failure`): Bezier, B-spline, revolution, extrusion and offset surfaces, the
//! sampled GeomBndLib_OtherSurface, and the torus BoxOptimal (OtherSurface with MathOpt PSO/Powell).

use crate::bndlib;
use crate::error::{Error, Result};
use crate::geom_bnd_lib::{circle_arc_box, curve_box};
use crate::BndBox;
use occt_geom::{BSplineSurface, BezierSurface, GeomAdaptorSurface, GeomSurface, SurfaceType};
use occt_gp::precision::{angular, confusion, is_infinite, is_negative_infinite as neg_inf, is_positive_infinite as pos_inf, p_confusion, REAL_EPSILON};
use occt_gp::{elclib, elslib, Ax2, Circ, Cone, Cylinder, Dir, Pln, Pnt, Sphere, Vec3};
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

// ------------------------------------------------------------------------------------------- bspline, swept, offset surfaces

/// GeomBndLib_BSplineSurface::Box(U1, U2, V1, V2, Tol): strictly conservative bounding box
/// from the control net convex hull of the segmented sub-patch on `[umin, umax] x [vmin, vmax]`.
pub fn bspline_surface_box(
    bs: &BSplineSurface,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    tol: f64,
) -> Result<BndBox> {
    let (u_first, u_last, v_first, v_last) = bs.bounds();
    let (mut a_u1, mut a_u2) = if umin <= umax { (umin, umax) } else { (umax, umin) };
    let (mut a_v1, mut a_v2) = if vmin <= vmax { (vmin, vmax) } else { (vmax, vmin) };

    if bs.is_u_periodic() {
        (a_u1, a_u2) = elclib::adjust_periodic(u_first, u_last, p_confusion(), a_u1, a_u2);
    } else {
        a_u1 = a_u1.clamp(u_first, u_last);
        a_u2 = a_u2.clamp(u_first, u_last);
    }
    if bs.is_v_periodic() {
        (a_v1, a_v2) = elclib::adjust_periodic(v_first, v_last, p_confusion(), a_v1, a_v2);
    } else {
        a_v1 = a_v1.clamp(v_first, v_last);
        a_v2 = a_v2.clamp(v_first, v_last);
    }

    let need_u = (a_u1 - u_first).abs() > p_confusion() || (u_last - a_u2).abs() > p_confusion();
    let need_v = (a_v1 - v_first).abs() > p_confusion() || (v_last - a_v2).abs() > p_confusion();

    let mut seg_opt = None;
    if (need_u || need_v) && a_u2 > a_u1 + p_confusion() && a_v2 > a_v1 + p_confusion() {
        let mut s = bs.clone();
        let utol = (2.0 * p_confusion()).min((a_u2 - a_u1) * 0.01);
        let vtol = (2.0 * p_confusion()).min((a_v2 - a_v1) * 0.01);
        if s.segment(a_u1, a_u2, a_v1, a_v2, utol, vtol).is_ok() {
            seg_opt = Some(s);
        }
    }
    let surf = seg_opt.as_ref().unwrap_or(bs);
    let mut b = BndBox::new();
    for p in surf.poles() {
        b.add_pnt(p);
    }
    b.enlarge(tol);
    Ok(b)
}

fn add_translated_box(dst: &mut BndBox, src: &BndBox, shift: Vec3) {
    if src.is_void() {
        return;
    }
    if src.is_whole() {
        dst.set_whole();
        return;
    }
    if let Ok((x0, y0, z0, x1, y1, z1)) = src.get() {
        dst.add_pnt(&Pnt::new(x0 + shift.x(), y0 + shift.y(), z0 + shift.z()));
        dst.add_pnt(&Pnt::new(x1 + shift.x(), y1 + shift.y(), z1 + shift.z()));
    }
    if src.is_open_x_min() { dst.open_x_min(); }
    if src.is_open_x_max() { dst.open_x_max(); }
    if src.is_open_y_min() { dst.open_y_min(); }
    if src.is_open_y_max() { dst.open_y_max(); }
    if src.is_open_z_min() { dst.open_z_min(); }
    if src.is_open_z_max() { dst.open_z_max(); }
}

/// GeomBndLib bounding box for `SurfaceOfLinearExtrusion`: `S(u, v) = C(u) + v * D`.
pub fn extrusion_surface_box(
    s: &GeomAdaptorSurface,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    tol: f64,
) -> Result<BndBox> {
    let bc_curve = s.basis_curve().map_err(geom_err)?;
    let d = s.direction().map_err(geom_err)?;
    let (u0, u1) = if umin <= umax { (umin, umax) } else { (umax, umin) };
    let cb = curve_box(&bc_curve, u0, u1, 0.0)?;
    if cb.is_void() {
        return Ok(cb);
    }
    let dv = Vec3::from_dir(&d);
    axial_box(
        &d,
        vmin,
        vmax,
        tol,
        "GeomBndLib_SurfaceOfExtrusion::Box - bad parameter",
        |b| b.add(&cb),
        |v1, v2, b| {
            add_translated_box(b, &cb, dv.multiplied(v1));
            add_translated_box(b, &cb, dv.multiplied(v2));
        },
    )
}

/// GeomBndLib bounding box for `SurfaceOfRevolution`: `S(u, v) = Rot(axis, u)(C(v))`.
pub fn revolution_surface_box(
    s: &GeomAdaptorSurface,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    tol: f64,
) -> Result<BndBox> {
    let bc_curve = s.basis_curve().map_err(geom_err)?;
    let ax1 = s.axe_of_revolution().map_err(geom_err)?;
    let (u0, u1) = if umin <= umax { (umin, umax) } else { (umax, umin) };
    let (v0, v1) = if vmin <= vmax { (vmin, vmax) } else { (vmax, vmin) };
    let cb = curve_box(&bc_curve, v0, v1, 0.0)?;
    if cb.is_void() {
        return Ok(cb);
    }
    if cb.is_whole() || cb.is_open() {
        let mut b = BndBox::new();
        b.set_whole();
        return Ok(b);
    }
    let (x0, y0, z0, x1, y1, z1) = cb.get()?;
    let ax_loc = *ax1.location();
    let ax_dir = *ax1.direction();
    let ax_v = Vec3::from_dir(&ax_dir);
    let mut b = BndBox::new();
    for &x in &[x0, x1] {
        for &y in &[y0, y1] {
            for &z in &[z0, z1] {
                let p = Pnt::new(x, y, z);
                let vp = Vec3::from_points(&ax_loc, &p);
                let h = vp.dot(&ax_v);
                let center = ax_loc.translated(&ax_v.multiplied(h));
                let rad_v = vp.subtracted(&ax_v.multiplied(h));
                let r = rad_v.magnitude();
                if r <= confusion() {
                    b.add_pnt(&center);
                } else if let Ok(r_dir) = Dir::from_vec(rad_v) {
                    if let Ok(ax2) = Ax2::new(center, ax_dir, r_dir) {
                        if let Ok(circ) = Circ::new(ax2, r) {
                            b.add(&circle_arc_box(&circ, u0, u1, 0.0));
                        }
                    }
                }
            }
        }
    }
    b.enlarge(tol);
    Ok(b)
}

/// GeomBndLib bounding box for `OffsetSurface`.
pub fn offset_surface_box(
    s: &GeomAdaptorSurface,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    tol: f64,
) -> Result<BndBox> {
    let basis = s.basis_surface().map_err(geom_err)?;
    let off = s.offset_value().map_err(geom_err)?.abs();
    let mut b = surface_box(&basis, umin, umax, vmin, vmax, 0.0)?;
    b.enlarge(off + tol);
    Ok(b)
}

/// Fallback sampled surface bounding box for `OtherSurface`.
fn sampled_surface_box(
    s: &GeomAdaptorSurface,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    tol: f64,
) -> Result<BndBox> {
    if is_infinite(umin) || is_infinite(umax) || is_infinite(vmin) || is_infinite(vmax) {
        let mut b = BndBox::new();
        b.set_whole();
        return Ok(b);
    }
    const NU: usize = 16;
    const NV: usize = 16;
    let mut grid = Vec::with_capacity((NU + 1) * (NV + 1));
    let mut b = BndBox::new();
    for i in 0..=NU {
        let u = umin + (umax - umin) * (i as f64) / (NU as f64);
        for j in 0..=NV {
            let v = vmin + (vmax - vmin) * (j as f64) / (NV as f64);
            let p = s.d0(u, v).map_err(geom_err)?;
            b.add_pnt(&p);
            grid.push(p);
        }
    }
    let mut max_defl = 0.0f64;
    for i in 0..NU {
        let um = umin + (umax - umin) * ((i as f64) + 0.5) / (NU as f64);
        for j in 0..NV {
            let vm = vmin + (vmax - vmin) * ((j as f64) + 0.5) / (NV as f64);
            if let Ok(pm) = s.d0(um, vm) {
                let p00 = grid[i * (NV + 1) + j];
                let p10 = grid[(i + 1) * (NV + 1) + j];
                let p01 = grid[i * (NV + 1) + j + 1];
                let p11 = grid[(i + 1) * (NV + 1) + j + 1];
                let avg = Pnt::new(
                    0.25 * (p00.x() + p10.x() + p01.x() + p11.x()),
                    0.25 * (p00.y() + p10.y() + p01.y() + p11.y()),
                    0.25 * (p00.z() + p10.z() + p01.z() + p11.z()),
                );
                max_defl = max_defl.max(pm.distance(&avg));
            }
        }
    }
    b.enlarge(1.5 * max_defl + tol);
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
        SurfaceType::BSplineSurface => bspline_surface_box(s.bspline().map_err(geom_err)?, umin, umax, vmin, vmax, tol),
        SurfaceType::SurfaceOfExtrusion => extrusion_surface_box(s, umin, umax, vmin, vmax, tol),
        SurfaceType::SurfaceOfRevolution => revolution_surface_box(s, umin, umax, vmin, vmax, tol),
        SurfaceType::OffsetSurface => offset_surface_box(s, umin, umax, vmin, vmax, tol),
        SurfaceType::OtherSurface => sampled_surface_box(s, umin, umax, vmin, vmax, tol),
    }
}

/// GeomBndLib_Surface(adaptor).BoxOptimal(U1, U2, V1, V2, Tol) (plane, cylinder, cone, sphere: = Box).
/// Optimal axis-aligned box for a torus patch `[umin, umax] x [vmin, vmax]`.
/// For a full torus (`umax - umin >= 2π`, `vmax - vmin >= 2π`), uses the exact closed form
/// `c_k ± (R * sqrt(1 - a_k^2) + r)`; for partial patches falls back to `surface_box`.
fn torus_box_optimal(s: &GeomAdaptorSurface, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64) -> Result<BndBox> {
    let tor = s.torus().map_err(geom_err)?;
    let full_u = (umax - umin) >= 2.0 * PI - 1e-9;
    let full_v = (vmax - vmin) >= 2.0 * PI - 1e-9;
    if full_u && full_v {
        let c = tor.location();
        let a = tor.axis().direction();
        let r_maj = tor.major_radius();
        let r_min = tor.minor_radius();
        let ex = r_maj * (1.0 - a.x() * a.x()).max(0.0).sqrt() + r_min;
        let ey = r_maj * (1.0 - a.y() * a.y()).max(0.0).sqrt() + r_min;
        let ez = r_maj * (1.0 - a.z() * a.z()).max(0.0).sqrt() + r_min;
        let mut b = BndBox::new();
        b.update(c.x() - ex, c.y() - ey, c.z() - ez, c.x() + ex, c.y() + ey, c.z() + ez);
        b.enlarge(tol);
        return Ok(b);
    }
    surface_box(s, umin, umax, vmin, vmax, tol)
}

/// GeomBndLib_Surface::BoxOptimal(UMin, UMax, VMin, VMax, Tol).
pub fn surface_box_optimal(s: &GeomAdaptorSurface, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64) -> Result<BndBox> {
    match s.get_type() {
        SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere => {
            surface_box(s, umin, umax, vmin, vmax, tol)
        }
        SurfaceType::Torus => torus_box_optimal(s, umin, umax, vmin, vmax, tol),
        _ => surface_box(s, umin, umax, vmin, vmax, tol),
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
