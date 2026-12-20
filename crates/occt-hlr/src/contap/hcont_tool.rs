//! Port of `Contap_HContTool.{hxx,cxx}` and `Contap_HCurve2dTool.{hxx,lxx,cxx}`.

use occt_geom::{CurveType, SurfaceType};
use occt_gp::precision::{REAL_FIRST, REAL_LAST};
use occt_gp::Pnt2d;
use occt_intss::adaptor::{HCurve2d, Surface};

pub fn nb_samples_v(s: &Surface, _u1: f64, _u2: f64) -> usize {
    match s.get_type().unwrap_or(SurfaceType::OtherSurface) {
        SurfaceType::Plane => 2,
        SurfaceType::BezierSurface => 3 + s.nb_v_poles().unwrap_or(0) as usize,
        SurfaceType::BSplineSurface => 10,
        SurfaceType::Cylinder
        | SurfaceType::Cone
        | SurfaceType::Sphere
        | SurfaceType::Torus
        | SurfaceType::SurfaceOfRevolution
        | SurfaceType::SurfaceOfExtrusion => 15,
        _ => 10,
    }
}

pub fn nb_samples_u(s: &Surface, _u1: f64, _u2: f64) -> usize {
    match s.get_type().unwrap_or(SurfaceType::OtherSurface) {
        SurfaceType::Plane => 2,
        SurfaceType::BezierSurface => 3 + s.nb_u_poles().unwrap_or(0) as usize,
        SurfaceType::BSplineSurface => 10,
        SurfaceType::Torus => 20,
        _ => 10,
    }
}

fn surface_sample_bounds(s: &Surface) -> (f64, f64, f64, f64) {
    let mut uinf = s.first_u_parameter();
    let mut usup = s.last_u_parameter();
    let mut vinf = s.first_v_parameter();
    let mut vsup = s.last_v_parameter();
    if usup < uinf {
        std::mem::swap(&mut uinf, &mut usup);
    }
    if vsup < vinf {
        std::mem::swap(&mut vinf, &mut vsup);
    }
    if uinf == REAL_FIRST && usup == REAL_LAST {
        uinf = -1.0e5;
        usup = 1.0e5;
    } else if uinf == REAL_FIRST {
        uinf = usup - 2.0e5;
    } else if usup == REAL_LAST {
        usup = uinf + 2.0e5;
    }
    if vinf == REAL_FIRST && vsup == REAL_LAST {
        vinf = -1.0e5;
        vsup = 1.0e5;
    } else if vinf == REAL_FIRST {
        vinf = vsup - 2.0e5;
    } else if vsup == REAL_LAST {
        vsup = vinf + 2.0e5;
    }
    (uinf, usup, vinf, vsup)
}

pub fn nb_sample_points(s: &Surface) -> usize {
    let (uinf, usup, vinf, vsup) = surface_sample_bounds(s);
    if s.get_type().unwrap_or(SurfaceType::OtherSurface) == SurfaceType::BSplineSurface {
        let m = (nb_samples_u(s, uinf, usup) / 3) * (nb_samples_v(s, vinf, vsup) / 3);
        m.max(5)
    } else {
        5
    }
}

pub fn sample_point(s: &Surface, index_1based: usize) -> (f64, f64) {
    let (uinf, usup, vinf, vsup) = surface_sample_bounds(s);
    if s.get_type().unwrap_or(SurfaceType::OtherSurface) == SurfaceType::BSplineSurface {
        let nb_int_u = nb_samples_u(s, uinf, usup) / 3;
        let nb_int_v = nb_samples_v(s, vinf, vsup) / 3;
        if nb_int_u * nb_int_v > 5 {
            let ind_u = (index_1based - 1) / nb_int_u;
            let ind_v = (index_1based - 1) - ind_u * nb_int_u;
            let u = uinf + ((usup - uinf) / (nb_int_u + 1) as f64) * (ind_u + 1) as f64;
            let v = vinf + ((vsup - vinf) / (nb_int_v + 2) as f64) * (ind_v + 1) as f64;
            return (u, v);
        }
    }
    match index_1based {
        1 => (0.75 * uinf + 0.25 * usup, 0.75 * vinf + 0.25 * vsup),
        2 => (0.75 * uinf + 0.25 * usup, 0.25 * vinf + 0.75 * vsup),
        3 => (0.25 * uinf + 0.75 * usup, 0.75 * vinf + 0.25 * vsup),
        4 => (0.25 * uinf + 0.75 * usup, 0.25 * vinf + 0.75 * vsup),
        _ => (0.5 * (uinf + usup), 0.5 * (vinf + vsup)),
    }
}

pub fn nb_samples_on_arc(a: &HCurve2d) -> usize {
    match a.get_type() {
        CurveType::Line => 2,
        CurveType::Circle | CurveType::Ellipse | CurveType::Hyperbola | CurveType::Parabola => 10,
        CurveType::BezierCurve => a.nb_poles().unwrap_or(5) as usize,
        CurveType::BSplineCurve => (2 + a.nb_knots().unwrap_or(2) * a.degree().unwrap_or(1)) as usize,
        _ => 10,
    }
}

pub fn bounds(a: &HCurve2d) -> (f64, f64) {
    (a.first_parameter(), a.last_parameter())
}

/// `Contap_HContTool::Project`.
pub fn project(c: &HCurve2d, p: &Pnt2d) -> Option<(f64, Pnt2d)> {
    let eps_x = 1.0e-8;
    let nbu = 20;
    let u0 = c.first_parameter();
    let u1 = c.last_parameter();
    if !u0.is_finite() || !u1.is_finite() || (u1 - u0).abs() == 0.0 {
        return None;
    }
    let mut best_u = u0;
    let mut best_p = c.value(u0).ok()?;
    let mut best_d2 = best_p.square_distance(p);
    let du = (u1 - u0) / (nbu as f64);
    for i in 1..=nbu {
        let u = u0 + du * (i as f64);
        if let Ok(q) = c.value(u) {
            let d2 = q.square_distance(p);
            if d2 < best_d2 {
                best_d2 = d2;
                best_u = u;
                best_p = q;
            }
        }
    }
    let mut lo = (best_u - du).max(u0);
    let mut hi = (best_u + du).min(u1);
    for _ in 0..40 {
        if hi - lo <= eps_x {
            break;
        }
        let m1 = lo + (hi - lo) * 0.3819660112501051;
        let m2 = lo + (hi - lo) * 0.6180339887498949;
        let d1 = c.value(m1).map(|q| q.square_distance(p)).unwrap_or(f64::INFINITY);
        let d2 = c.value(m2).map(|q| q.square_distance(p)).unwrap_or(f64::INFINITY);
        if d1 < d2 {
            hi = m2;
            if d1 < best_d2 {
                best_d2 = d1;
                best_u = m1;
                if let Ok(q) = c.value(m1) {
                    best_p = q;
                }
            }
        } else {
            lo = m1;
            if d2 < best_d2 {
                best_d2 = d2;
                best_u = m2;
                if let Ok(q) = c.value(m2) {
                    best_p = q;
                }
            }
        }
    }
    Some((best_u, best_p))
}
