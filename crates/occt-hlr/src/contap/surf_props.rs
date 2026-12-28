//! Port of `Contap_SurfProps.{hxx,cxx}`.

use crate::Result;
use occt_geom::SurfaceType;
use occt_gp::elslib;
use occt_gp::precision::REAL_EPSILON;
use occt_gp::{Pnt, Vec3};
use occt_intss::adaptor::Surface;

/// `Contap_SurfProps::Normale`.
pub fn normale(s: &Surface, u: f64, v: f64) -> Result<(Pnt, Vec3)> {
    match s.get_type()? {
        SurfaceType::Plane => {
            let pl = s.plane()?;
            let mut norm = Vec3::from_dir(pl.axis().direction());
            let p = elslib::plane_value(u, v, pl.position());
            if !pl.direct() {
                norm.reverse();
            }
            Ok((p, norm))
        }
        SurfaceType::Sphere => {
            let sp = s.sphere()?;
            let p = elslib::sphere_value(u, v, sp.position(), sp.radius());
            let mut norm = Vec3::from_points(sp.location(), &p);
            if sp.direct() {
                norm.divide(sp.radius());
            } else {
                norm.divide(-sp.radius());
            }
            Ok((p, norm))
        }
        SurfaceType::Cylinder => {
            let cy = s.cylinder()?;
            let p = elslib::cylinder_value(u, v, cy.position(), cy.radius());
            let xax = cy.x_axis();
            let yax = cy.y_axis();
            let (sin_u, cos_u) = occt_libm::sin_cos(u);
            let mut norm = Vec3::from_dir(xax.direction())
                .multiplied(cos_u)
                .added(&Vec3::from_dir(yax.direction()).multiplied(sin_u));
            if !cy.direct() {
                norm.reverse();
            }
            Ok((p, norm))
        }
        SurfaceType::Cone => {
            let co = s.cone()?;
            let p = elslib::cone_value(u, v, co.position(), co.ref_radius(), co.semi_angle());
            let angle = co.semi_angle();
            let (sina, cosa) = occt_libm::sin_cos(angle);
            let rad = co.ref_radius();
            if (v * sina + rad).abs() <= 1e-12 {
                return Ok((p, Vec3::new(0.0, 0.0, 0.0)));
            }
            let zcoef = if rad + v * sina < 0.0 { sina } else { -sina };
            let xax = co.x_axis();
            let yax = co.y_axis();
            let (sin_u, cos_u) = occt_libm::sin_cos(u);
            let mut norm = Vec3::from_dir(co.axis().direction())
                .multiplied(zcoef)
                .added(&Vec3::from_dir(xax.direction()).multiplied(cosa * cos_u))
                .added(&Vec3::from_dir(yax.direction()).multiplied(cosa * sin_u));
            if !co.direct() {
                norm.reverse();
            }
            Ok((p, norm))
        }
        _ => {
            let d = s.d1(u, v)?;
            Ok((d.p, d.d1u.crossed(&d.d1v)))
        }
    }
}

/// `Contap_SurfProps::DerivAndNorm`.
pub fn deriv_and_norm(s: &Surface, u: f64, v: f64) -> Result<(Pnt, Vec3, Vec3, Vec3)> {
    match s.get_type()? {
        SurfaceType::Plane => {
            let pl = s.plane()?;
            let mut norm = Vec3::from_dir(pl.axis().direction());
            let (p, d1u, d1v) = elslib::plane_d1(u, v, pl.position());
            if !pl.direct() {
                norm.reverse();
            }
            Ok((p, d1u, d1v, norm))
        }
        SurfaceType::Sphere => {
            let sp = s.sphere()?;
            let (p, d1u, d1v) = elslib::sphere_d1(u, v, sp.position(), sp.radius());
            let mut norm = Vec3::from_points(sp.location(), &p);
            if sp.direct() {
                norm.divide(sp.radius());
            } else {
                norm.divide(-sp.radius());
            }
            Ok((p, d1u, d1v, norm))
        }
        SurfaceType::Cylinder => {
            let cy = s.cylinder()?;
            let (p, d1u, d1v) = elslib::cylinder_d1(u, v, cy.position(), cy.radius());
            let xax = cy.x_axis();
            let yax = cy.y_axis();
            let (sin_u, cos_u) = occt_libm::sin_cos(u);
            let mut norm = Vec3::from_dir(xax.direction())
                .multiplied(cos_u)
                .added(&Vec3::from_dir(yax.direction()).multiplied(sin_u));
            if !cy.direct() {
                norm.reverse();
            }
            Ok((p, d1u, d1v, norm))
        }
        SurfaceType::Cone => {
            let co = s.cone()?;
            let (p, d1u, d1v) = elslib::cone_d1(u, v, co.position(), co.ref_radius(), co.semi_angle());
            let angle = co.semi_angle();
            let (sina, cosa) = occt_libm::sin_cos(angle);
            let rad = co.ref_radius();
            let mut vcalc = v;
            if (v * sina + rad).abs() <= REAL_EPSILON {
                let vfi = s.first_v_parameter();
                vcalc = if vfi < -rad / sina { v - 1.0 } else { v + 1.0 };
            }
            let zcoef = if rad + vcalc * sina < 0.0 { sina } else { -sina };
            let xax = co.x_axis();
            let yax = co.y_axis();
            let (sin_u, cos_u) = occt_libm::sin_cos(u);
            let mut norm = Vec3::from_dir(co.axis().direction())
                .multiplied(zcoef)
                .added(&Vec3::from_dir(xax.direction()).multiplied(cosa * cos_u))
                .added(&Vec3::from_dir(yax.direction()).multiplied(cosa * sin_u));
            if !co.direct() {
                norm.reverse();
            }
            Ok((p, d1u, d1v, norm))
        }
        _ => {
            let d = s.d1(u, v)?;
            let norm = d.d1u.crossed(&d.d1v);
            Ok((d.p, d.d1u, d.d1v, norm))
        }
    }
}

/// `Contap_SurfProps::NormAndDn`.
pub fn norm_and_dn(s: &Surface, u: f64, v: f64) -> Result<(Pnt, Vec3, Vec3, Vec3)> {
    match s.get_type()? {
        SurfaceType::Plane => {
            let pl = s.plane()?;
            let p = elslib::plane_value(u, v, pl.position());
            let mut norm = Vec3::from_dir(pl.axis().direction());
            if !pl.direct() {
                norm.reverse();
            }
            Ok((p, norm, Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0)))
        }
        SurfaceType::Sphere => {
            let sp = s.sphere()?;
            let (p, mut dnu, mut dnv) = elslib::sphere_d1(u, v, sp.position(), sp.radius());
            let mut norm = Vec3::from_points(sp.location(), &p);
            let rad = if sp.direct() { sp.radius() } else { -sp.radius() };
            norm.divide(rad);
            dnu.divide(rad);
            dnv.divide(rad);
            Ok((p, norm, dnu, dnv))
        }
        SurfaceType::Cylinder => {
            let cy = s.cylinder()?;
            let p = elslib::cylinder_value(u, v, cy.position(), cy.radius());
            let xax = cy.x_axis();
            let yax = cy.y_axis();
            let xdir = Vec3::from_dir(xax.direction());
            let ydir = Vec3::from_dir(yax.direction());
            let (sin_u, cos_u) = occt_libm::sin_cos(u);
            let mut norm = xdir.multiplied(cos_u).added(&ydir.multiplied(sin_u));
            let mut dnu = xdir.multiplied(-sin_u).added(&ydir.multiplied(cos_u));
            if !cy.direct() {
                norm.reverse();
                dnu.reverse();
            }
            Ok((p, norm, dnu, Vec3::new(0.0, 0.0, 0.0)))
        }
        SurfaceType::Cone => {
            let co = s.cone()?;
            let p = elslib::cone_value(u, v, co.position(), co.ref_radius(), co.semi_angle());
            let angle = co.semi_angle();
            let (sina, cosa) = occt_libm::sin_cos(angle);
            let rad = co.ref_radius();
            let mut vcalc = v;
            if (v * sina + rad).abs() <= REAL_EPSILON {
                let vfi = s.first_v_parameter();
                vcalc = if vfi < -rad / sina { v - 1.0 } else { v + 1.0 };
            }
            let zcoef = if rad + vcalc * sina < 0.0 { sina } else { -sina };
            let xax = co.x_axis();
            let yax = co.y_axis();
            let xdir = Vec3::from_dir(xax.direction());
            let ydir = Vec3::from_dir(yax.direction());
            let (sin_u, cos_u) = occt_libm::sin_cos(u);
            let mut norm = Vec3::from_dir(co.axis().direction())
                .multiplied(zcoef)
                .added(&xdir.multiplied(cosa * cos_u))
                .added(&ydir.multiplied(cosa * sin_u));
            let mut dnu = xdir.multiplied(-cosa * sin_u).added(&ydir.multiplied(cosa * cos_u));
            if !co.direct() {
                norm.reverse();
                dnu.reverse();
            }
            Ok((p, norm, dnu, Vec3::new(0.0, 0.0, 0.0)))
        }
        _ => {
            let d = s.d2(u, v)?;
            let norm = d.d1u.crossed(&d.d1v);
            let dnu = d.d2u.crossed(&d.d1v).added(&d.d1u.crossed(&d.d2uv));
            let dnv = d.d2uv.crossed(&d.d1v).added(&d.d1u.crossed(&d.d2v));
            Ok((d.p, norm, dnu, dnv))
        }
    }
}
