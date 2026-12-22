//! ProjLib_ComputeApprox (ModelingData/TKGeomBase/ProjLib/ProjLib_ComputeApprox.cxx): the 2D curve of a 3D curve
//! lying on a plane, cylinder, cone, sphere or torus, approximated by Approx_FitAndDivide2d on the analytic
//! inversion (ElSLib::Parameters) with seam handling; B-spline and Bezier curves on planes get their poles
//! projected. Also ProjLib::IsAnaSurf.

use std::sync::Arc;

use occt_approx::app_par_curves::Constraint;
use occt_brepadaptor::SurfaceAdaptor;
use occt_brepbuilder2::gcpnts::AbscissaPoint;
use occt_bspl::bsplclib;
use occt_convert::comp_bezier::CompBezierCurves2dToBSplineCurve2d;
use occt_geom::geom2d::{BSplineCurve2d, BezierCurve2d, GeomCurve2d};
use occt_geom::{CurveType, SurfaceType};
use occt_gp::{elclib, elslib, precision, Ax2d, Ax3, Cone, Cylinder, Dir2d, Lin, Pln, Pnt, Pnt2d, Sphere, Torus, Trsf, Vec2d, Vec3};

use crate::app_cont::{cmax, AppContFunction};
use crate::compute_cline::ComputeCLine;
use crate::curve::Curve3d;
use crate::{Error, Result};

use std::f64::consts::{FRAC_PI_4, PI};

/// The PlaneProjector of ProjLib_ComputeApprox.cxx.
pub(crate) struct PlaneProjector {
    ox: f64,
    oy: f64,
    oz: f64,
    dxx: f64,
    dxy: f64,
    dxz: f64,
    dyx: f64,
    dyy: f64,
    dyz: f64,
}

impl PlaneProjector {
    pub(crate) fn new(pos: &Ax3) -> Self {
        let l = pos.location();
        let x = pos.x_direction();
        let y = pos.y_direction();
        PlaneProjector { ox: l.x(), oy: l.y(), oz: l.z(), dxx: x.x(), dxy: x.y(), dxz: x.z(), dyx: y.x(), dyy: y.y(), dyz: y.z() }
    }
    #[inline]
    pub(crate) fn project(&self, p: &Pnt) -> Pnt2d {
        let dx = p.x() - self.ox;
        let dy = p.y() - self.oy;
        let dz = p.z() - self.oz;
        Pnt2d::new(dx * self.dxx + dy * self.dxy + dz * self.dxz, dx * self.dyx + dy * self.dyy + dz * self.dyz)
    }
}

/// ProjLib::IsAnaSurf
pub fn is_ana_surf(s: &SurfaceAdaptor) -> Result<bool> {
    Ok(matches!(
        s.get_type()?,
        SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere | SurfaceType::Torus
    ))
}

/// ElSLib::Parameters on the surface's elementary form (the switch of Function_Value and of Perform).
fn el_parameters(s: &SurfaceAdaptor, stype: SurfaceType, p: &Pnt) -> Result<(f64, f64)> {
    Ok(match stype {
        SurfaceType::Plane => elslib::plane_parameters(s.plane()?.position(), p),
        SurfaceType::Cylinder => {
            let c = s.cylinder()?;
            elslib::cylinder_parameters(c.position(), c.radius(), p)
        }
        SurfaceType::Cone => {
            let c = s.cone()?;
            elslib::cone_parameters(c.position(), c.ref_radius(), c.semi_angle(), p)
        }
        SurfaceType::Sphere => {
            let c = s.sphere()?;
            elslib::sphere_parameters(c.position(), c.radius(), p)
        }
        SurfaceType::Torus => {
            let c = s.torus()?;
            elslib::torus_parameters(c.position(), c.major_radius(), c.minor_radius(), p)
        }
        _ => return Err(Error::NoSuchObject("ProjLib_ComputeApprox::Value")),
    })
}

#[inline]
fn is_equal(check: f64, with: f64, toler: f64) -> bool {
    (check - with).abs() < toler
}

/// Function_ComputeStep
fn function_compute_step<C: Curve3d + ?Sized>(c: &C, r: f64) -> Result<f64> {
    let step0 = 0.1;
    let w1 = c.c_first();
    let w2 = c.c_last();
    let l = AbscissaPoint::length_all(c, None)?;
    let mut nbp = (l / (r * FRAC_PI_4)) as i32 + 1;
    nbp = nbp.max(3);
    let mut step = (w2 - w1) / (nbp - 1) as f64;
    if step > step0 {
        step = step0;
        nbp = ((w2 - w1) / step) as i32 + 1;
        nbp = nbp.max(3);
        step = (w2 - w1) / (nbp - 1) as f64;
    }
    Ok(step)
}

/// The bounds and seam flags of ProjLib_Function (Function_SetUVBounds).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct UVBounds {
    pub u1: f64,
    pub u2: f64,
    pub v1: f64,
    pub v2: f64,
    pub ucouture: bool,
    pub vcouture: bool,
}

/// Function_SetUVBounds
fn function_set_uv_bounds<C: Curve3d + ?Sized>(c: &C, s: &SurfaceAdaptor, b: &mut UVBounds) -> Result<()> {
    let mut w1 = c.c_first();
    let mut w2 = c.c_last();
    let mut w = 0.5 * (w1 + w2);
    let mut p1 = c.value(w1)?;
    let mut p2 = c.value(w2)?;
    let mut p = c.value(w)?;
    let two_pi = 2.0 * PI;

    match s.get_type()? {
        SurfaceType::Cone => {
            let tol = occt_bspl::epsilon(1.0);
            let ptol = precision::p_confusion();
            let cone = s.cone()?;
            b.vcouture = false;
            let cone_apex = cone.apex();
            if cone_apex.xyz().is_equal(&p1.xyz(), tol) {
                w1 += ptol;
                p1 = c.value(w1)?;
            }
            if cone_apex.xyz().is_equal(&p2.xyz(), tol) {
                w2 -= ptol;
                p2 = c.value(w2)?;
            }
            if cone_apex.xyz().is_equal(&p.xyz(), tol) {
                w += ptol;
                p = c.value(w)?;
            }
            let cp = |q: &Pnt| elslib::cone_parameters(cone.position(), cone.ref_radius(), cone.semi_angle(), q);
            match c.c_type() {
                CurveType::Parabola | CurveType::Hyperbola | CurveType::Ellipse => {
                    let (uu1, _) = cp(&p1);
                    let (uu2, _) = cp(&p2);
                    let (uu, _) = cp(&p);
                    b.u1 = uu1.min(uu2);
                    b.u2 = cmax(uu1, uu2);
                    if (uu1 < uu && uu < uu2) && !c.c_is_closed()? {
                        b.ucouture = false;
                    } else {
                        b.ucouture = true;
                        b.u2 = b.u1 + 2.0 * PI;
                    }
                }
                _ => {
                    let (mut uu1, _) = cp(&p1);
                    let (ul, _) = cp(&p2);
                    let an_ax1 = cone.axis();
                    let a_lin = Lin::new(*an_ax1);
                    let r = (a_lin.distance(&p1) + a_lin.distance(&p2) + a_lin.distance(&p)) / 3.0;
                    let mut delta = 0.0;
                    let mut dmax = 0.0f64;
                    let mut pmin = w1;
                    let mut pmax = w1;
                    b.u1 = uu1;
                    b.u2 = uu1;
                    let uf = uu1;
                    let step = if c.c_type() == CurveType::Line {
                        let nbp = 3;
                        (w2 - w1) / (nbp - 1) as f64
                    } else {
                        function_compute_step(c, r)?
                    };
                    let isclandper = !c.c_is_closed()? && !c.c_is_periodic()?;
                    let mut is_first = true;
                    let mut par = w1 + step;
                    while par <= w2 {
                        if !isclandper {
                            par += step;
                        }
                        p = c.value(par)?;
                        let (mut u, _) = cp(&p);
                        u += delta;
                        let mut d = u - uu1;
                        if d > PI {
                            if ((is_equal(u, two_pi, 1.0e-10) && (0. ..=PI).contains(&uu1))
                                && (is_equal(u, ul, 1.0e-10) && !is_equal(uf, 0., 1.0e-10)))
                                && isclandper
                            {
                                u = 0.0;
                            } else if is_first {
                                uu1 = two_pi;
                            } else if par + step >= w2 {
                                u = 0.0;
                            } else {
                                delta -= two_pi;
                            }
                            u += delta;
                            d = u - uu1;
                        } else if d < -PI {
                            if ((is_equal(u, 0., 1.0e-10) && (uu1 >= PI && uu1 <= two_pi))
                                && (is_equal(u, ul, 1.0e-10) && !is_equal(uf, two_pi, 1.0e-10)))
                                && isclandper
                            {
                                u = two_pi;
                            } else if is_first {
                                uu1 = 0.0;
                            } else if par + step >= w2 {
                                u = two_pi;
                            } else {
                                delta += two_pi;
                            }
                            u += delta;
                            d = u - uu1;
                        }
                        dmax = cmax(dmax, d.abs());
                        if u < b.u1 {
                            b.u1 = u;
                            pmin = par;
                        }
                        if u > b.u2 {
                            b.u2 = u;
                            pmax = par;
                        }
                        uu1 = u;
                        is_first = false;
                        par += step;
                    }
                    if (pmin - w1).abs() > precision::p_confusion() && (pmin - w2).abs() > precision::p_confusion() {
                        b.u1 -= dmax * 0.5;
                    }
                    if (pmax - w1).abs() > precision::p_confusion() && (pmax - w2).abs() > precision::p_confusion() {
                        b.u2 += dmax * 0.5;
                    }
                    if (b.u1 >= 0. && b.u1 <= two_pi) && (b.u2 >= 0. && b.u2 <= two_pi) {
                        b.ucouture = false;
                    } else {
                        let u = (b.u1 + b.u2) / 2.;
                        b.u1 = u - PI;
                        b.u2 = u + PI;
                        b.ucouture = true;
                    }
                }
            }
        }
        SurfaceType::Cylinder => {
            let cyl = s.cylinder()?;
            b.vcouture = false;
            let cp = |q: &Pnt| elslib::cylinder_parameters(cyl.position(), cyl.radius(), q);
            if c.c_type() == CurveType::Ellipse {
                let (uu1, _) = cp(&p1);
                let (uu2, _) = cp(&p2);
                let (mut u, _) = cp(&p);
                b.u1 = uu1.min(uu2);
                b.u2 = cmax(uu1, uu2);
                if !c.c_is_closed()? {
                    if b.u1 < u && u < b.u2 {
                        u = (b.u1 + b.u2) / 2.;
                        b.u1 = u - PI;
                        b.u2 = u + PI;
                    } else {
                        u = (b.u1 + b.u2) / 2.;
                        if b.u1 < u {
                            b.u1 = u - 2. * PI;
                            b.u2 = u;
                        } else {
                            b.u1 = u;
                            b.u2 = u + 2. * PI;
                        }
                    }
                    b.ucouture = true;
                } else {
                    let d = c.deriv1(w1)?;
                    // OCCT evaluates the surface at (U1, U2) here.
                    let sd = s.d1(uu1, uu2)?;
                    let du = d.d1.dot(&sd.d1u);
                    b.ucouture = true;
                    if du > 0. {
                        b.u2 = b.u1 + 2. * PI;
                    } else {
                        b.u2 = b.u1;
                        b.u1 -= 2. * PI;
                    }
                }
            } else {
                let (mut uu1, _) = cp(&p1);
                let r = cyl.radius();
                let mut delta = 0.0;
                let eps = PI;
                let mut dmax = 0.0f64;
                let step = function_compute_step(c, r)?;
                b.u1 = uu1;
                b.u2 = uu1;
                let mut pmin = w1;
                let mut pmax = w1;
                let plim = w2 + 0.1 * step;
                let mut par = w1 + step;
                while par <= plim {
                    p = c.value(par)?;
                    let (mut u, _) = cp(&p);
                    u += delta;
                    let mut d = u - uu1;
                    if d > eps {
                        u -= delta;
                        delta -= 2. * PI;
                        u += delta;
                        d = u - uu1;
                    } else if d < -eps {
                        u -= delta;
                        delta += 2. * PI;
                        u += delta;
                        d = u - uu1;
                    }
                    dmax = cmax(dmax, d.abs());
                    if u < b.u1 {
                        b.u1 = u;
                        pmin = par;
                    }
                    if u > b.u2 {
                        b.u2 = u;
                        pmax = par;
                    }
                    uu1 = u;
                    par += step;
                }
                if (pmin - w1).abs() > precision::p_confusion() && (pmin - w2).abs() > precision::p_confusion() {
                    b.u1 -= dmax * 0.5;
                }
                if (pmax - w1).abs() > precision::p_confusion() && (pmax - w2).abs() > precision::p_confusion() {
                    b.u2 += dmax * 0.5;
                }
                if (b.u1 >= 0. && b.u1 <= two_pi) && (b.u2 >= 0. && b.u2 <= two_pi) {
                    b.ucouture = false;
                } else {
                    let u = (b.u1 + b.u2) / 2.;
                    b.u1 = u - PI;
                    b.u2 = u + PI;
                    b.ucouture = true;
                }
            }
        }
        SurfaceType::Sphere => {
            b.vcouture = false;
            let sp = s.sphere()?;
            let spp = |q: &Pnt| elslib::sphere_parameters(sp.position(), sp.radius(), q);
            if c.c_type() == CurveType::Circle {
                b.ucouture = true;
                let mut nb_solutions = 0;
                let tol = 1.0e-10;
                let mut trsf = Trsf::default();
                let mut circle = c.circle()?;
                trsf.set_transformation_to(sp.position());
                circle = circle.transformed(&trsf);
                let r = sp.radius();
                let plane = Pln::new(Ax3::from_ax2(circle.position()));
                let (a, bb, cc, d) = plane.coefficients();
                let _ = bb;
                if cc.abs() < tol {
                    if a.abs() > tol && (d / a) < 0. {
                        if (r - (d / a).abs()) > tol {
                            nb_solutions = 2;
                        } else if (r - (d / a).abs()).abs() < tol {
                            nb_solutions = 1;
                        } else {
                            nb_solutions = 0;
                        }
                    }
                } else {
                    let mut delta = r * r * (a * a + cc * cc) - d * d;
                    delta *= cc * cc;
                    if delta.abs() < tol * tol {
                        if a * d > 0. {
                            nb_solutions = 1;
                        }
                    } else if delta > 0. {
                        delta = delta.sqrt();
                        let mut xx = -a * d + delta;
                        if xx > tol {
                            nb_solutions += 1;
                        }
                        xx = -a * d - delta;
                        if xx > tol {
                            nb_solutions += 1;
                        }
                    }
                }
                let (mut uu1, _) = spp(&p1);
                let eps = 10. * occt_bspl::epsilon(1.0);
                let dt = cmax(precision::p_confusion(), 0.01 * (w2 - w1));
                if uu1.abs() < eps {
                    let pd = c.value(w1 + dt)?;
                    let (ud, _) = spp(&pd);
                    if (uu1 - ud).abs() > PI {
                        uu1 = 2. * PI;
                    }
                } else if (2. * PI - uu1).abs() < eps {
                    let pd = c.value(w1 + dt)?;
                    let (ud, _) = spp(&pd);
                    if (uu1 - ud).abs() > PI {
                        uu1 = 0.;
                    }
                }
                let (mut uu2, _) = spp(&p2);
                if uu2.abs() < eps {
                    let pd = c.value(w2 - dt)?;
                    let (ud, _) = spp(&pd);
                    if (uu2 - ud).abs() > PI {
                        uu2 = 2. * PI;
                    }
                } else if (2. * PI - uu2).abs() < eps {
                    let pd = c.value(w2 - dt)?;
                    let (ud, _) = spp(&pd);
                    if (uu2 - ud).abs() > PI {
                        uu2 = 0.;
                    }
                }
                let _ = uu2;
                let _uu = spp(&p).0;
                p2 = c.value(w1 + PI / 8.)?;
                let (uu2, _) = spp(&p2);
                if nb_solutions == 1 {
                    if (uu1 - uu2).abs() > PI {
                        if uu1 > PI {
                            b.u1 = uu1;
                            b.u2 = uu1 + 2. * PI;
                        } else {
                            b.u2 = uu1;
                            b.u1 = uu1 - 2. * PI;
                        }
                    } else if uu1 > uu2 {
                        b.u2 = uu1;
                        b.u1 = uu1 - 2. * PI;
                    } else {
                        b.u1 = uu1;
                        b.u2 = uu1 + 2. * PI;
                    }
                } else {
                    let center = circle.location();
                    let (u, _) = elslib::sphere_parameters(&Ax3::from_ax2(&occt_gp::gp::XOY), 1.0, center);
                    b.u1 = u - PI;
                    b.u2 = u + PI;
                }
                if cc == 0. || ((d / cc).abs() - r).abs() > 1.0e-10 {
                    b.vcouture = false;
                } else {
                    b.vcouture = true;
                    b.ucouture = true;
                    if d / cc < 0. {
                        b.v1 = -PI / 2.;
                        b.v2 = 3. * PI / 2.;
                    } else {
                        b.v1 = -3. * PI / 2.;
                        b.v2 = PI / 2.;
                    }
                    let pp = p1.transformed(&trsf);
                    if (pp.x() * pp.x() + pp.y() * pp.y() + pp.z() * pp.z() - r * r).abs() < tol {
                        let center = circle.location();
                        let (u, _) = elslib::sphere_parameters(&Ax3::from_ax2(&occt_gp::gp::XOY), 1.0, center);
                        b.u1 = u - PI;
                        b.u2 = u + PI;
                        b.vcouture = false;
                    }
                }
                b.v1 = -1.0e100;
                b.v2 = 1.0e100;
            } else {
                let (mut uu1, _) = spp(&p1);
                let r = sp.radius();
                let mut delta = 0.0;
                let eps = PI;
                let mut dmax = 0.0f64;
                let step = function_compute_step(c, r)?;
                b.u1 = uu1;
                b.u2 = uu1;
                let mut pmin = w1;
                let mut pmax = w1;
                let plim = w2 + 0.1 * step;
                let mut par = w1 + step;
                while par <= plim {
                    p = c.value(par)?;
                    let (mut u, _) = spp(&p);
                    u += delta;
                    let mut d = u - uu1;
                    if d > eps {
                        u -= delta;
                        delta -= 2. * PI;
                        u += delta;
                        d = u - uu1;
                    } else if d < -eps {
                        u -= delta;
                        delta += 2. * PI;
                        u += delta;
                        d = u - uu1;
                    }
                    dmax = cmax(dmax, d.abs());
                    if u < b.u1 {
                        b.u1 = u;
                        pmin = par;
                    }
                    if u > b.u2 {
                        b.u2 = u;
                        pmax = par;
                    }
                    uu1 = u;
                    par += step;
                }
                if (pmin - w1).abs() > precision::p_confusion() && (pmin - w2).abs() > precision::p_confusion() {
                    b.u1 -= dmax * 0.5;
                }
                if (pmax - w1).abs() > precision::p_confusion() && (pmax - w2).abs() > precision::p_confusion() {
                    b.u2 += dmax * 0.5;
                }
                if (b.u1 >= 0. && b.u1 <= two_pi) && (b.u2 >= 0. && b.u2 <= two_pi) {
                    b.u1 = 0.;
                    b.u2 = 2. * PI;
                    b.ucouture = false;
                } else {
                    let u = (b.u1 + b.u2) / 2.;
                    b.u1 = u - PI;
                    b.u2 = u + PI;
                    b.ucouture = true;
                }
                b.vcouture = false;
            }
        }
        SurfaceType::Torus => {
            let tr = s.torus()?;
            let tp = |q: &Pnt| elslib::torus_parameters(tr.position(), tr.major_radius(), tr.minor_radius(), q);
            let (mut uu1, mut vv1) = tp(&p1);
            let r = tr.minor_radius();
            let mut delta_u = 0.0;
            let mut delta_v = 0.0;
            let eps = PI;
            let mut dmax_u = 0.0f64;
            let mut dmax_v = 0.0f64;
            let step = function_compute_step(c, r)?;
            b.u1 = uu1;
            b.u2 = uu1;
            b.v1 = vv1;
            b.v2 = vv1;
            let (mut pmin_u, mut pmax_u, mut pmin_v, mut pmax_v) = (w1, w1, w1, w1);
            let plim = w2 + 0.1 * step;
            let mut par = w1 + step;
            while par <= plim {
                p = c.value(par)?;
                let (mut u, mut v) = tp(&p);
                u += delta_u;
                v += delta_v;
                let mut du = u - uu1;
                let mut dv = v - vv1;
                if du > eps {
                    u -= delta_u;
                    delta_u -= 2. * PI;
                    u += delta_u;
                    du = u - uu1;
                } else if du < -eps {
                    u -= delta_u;
                    delta_u += 2. * PI;
                    u += delta_u;
                    du = u - uu1;
                }
                if dv > eps {
                    v -= delta_v;
                    delta_v -= 2. * PI;
                    v += delta_v;
                    dv = v - vv1;
                } else if dv < -eps {
                    v -= delta_v;
                    delta_v += 2. * PI;
                    v += delta_v;
                    dv = v - vv1;
                }
                dmax_u = cmax(dmax_u, du.abs());
                dmax_v = cmax(dmax_v, dv.abs());
                if u < b.u1 {
                    b.u1 = u;
                    pmin_u = par;
                }
                if u > b.u2 {
                    b.u2 = u;
                    pmax_u = par;
                }
                if v < b.v1 {
                    b.v1 = v;
                    pmin_v = par;
                }
                if v > b.v2 {
                    b.v2 = v;
                    pmax_v = par;
                }
                uu1 = u;
                vv1 = v;
                par += step;
            }
            let pc = precision::p_confusion();
            if (pmin_u - w1).abs() > pc && (pmin_u - w2).abs() > pc {
                b.u1 -= dmax_u * 0.5;
            }
            if (pmax_u - w1).abs() > pc && (pmax_u - w2).abs() > pc {
                b.u2 += dmax_u * 0.5;
            }
            if (pmin_v - w1).abs() > pc && (pmin_v - w2).abs() > pc {
                b.v1 -= dmax_v * 0.5;
            }
            if (pmax_v - w1).abs() > pc && (pmax_v - w2).abs() > pc {
                b.v2 += dmax_v * 0.5;
            }
            if (b.u1 >= 0. && b.u1 <= two_pi) && (b.u2 >= 0. && b.u2 <= two_pi) {
                b.u1 = 0.;
                b.u2 = 2. * PI;
                b.ucouture = false;
            } else {
                let u = (b.u1 + b.u2) / 2.;
                b.u1 = u - PI;
                b.u2 = u + PI;
                b.ucouture = true;
            }
            if (b.v1 >= 0. && b.v1 <= two_pi) && (b.v2 >= 0. && b.v2 <= two_pi) {
                b.vcouture = false;
            } else {
                let v = (b.v1 + b.v2) / 2.;
                b.v1 = v - PI;
                b.v2 = v + PI;
                b.vcouture = true;
            }
        }
        _ => {
            b.ucouture = false;
            b.vcouture = false;
        }
    }
    let _ = (w, p);
    Ok(())
}

/// Cached elementary surface geometry for `ProjLibFunction` (avoids re-extracting/transforming per sample).
#[derive(Clone, Copy)]
enum ElSurf {
    Plane(Pln),
    Cylinder(Cylinder),
    Cone(Cone),
    Sphere(Sphere),
    Torus(Torus),
    Other,
}

impl ElSurf {
    fn extract(s: &SurfaceAdaptor, stype: SurfaceType) -> Result<Self> {
        Ok(match stype {
            SurfaceType::Plane => ElSurf::Plane(s.plane()?),
            SurfaceType::Cylinder => ElSurf::Cylinder(s.cylinder()?),
            SurfaceType::Cone => ElSurf::Cone(s.cone()?),
            SurfaceType::Sphere => ElSurf::Sphere(s.sphere()?),
            SurfaceType::Torus => ElSurf::Torus(s.torus()?),
            _ => ElSurf::Other,
        })
    }

    #[inline(always)]
    fn parameters(&self, p: &Pnt) -> Result<(f64, f64)> {
        Ok(match self {
            ElSurf::Plane(pl) => elslib::plane_parameters(pl.position(), p),
            ElSurf::Cylinder(c) => elslib::cylinder_parameters(c.position(), c.radius(), p),
            ElSurf::Cone(c) => elslib::cone_parameters(c.position(), c.ref_radius(), c.semi_angle(), p),
            ElSurf::Sphere(c) => elslib::sphere_parameters(c.position(), c.radius(), p),
            ElSurf::Torus(c) => elslib::torus_parameters(c.position(), c.major_radius(), c.minor_radius(), p),
            ElSurf::Other => return Err(Error::NoSuchObject("ProjLib_ComputeApprox::Value")),
        })
    }
}

/// ProjLib_Function (the AppCont_Function of ProjLib_ComputeApprox).
pub(crate) struct ProjLibFunction<'a, C: Curve3d + ?Sized> {
    curve: &'a C,
    surface: &'a SurfaceAdaptor,
    stype: SurfaceType,
    el_surf: ElSurf,
    is_periodic: [bool; 2],
    period: [f64; 2],
    pub b: UVBounds,
}

impl<'a, C: Curve3d + ?Sized> ProjLibFunction<'a, C> {
    pub(crate) fn new(c: &'a C, s: &'a SurfaceAdaptor) -> Result<Self> {
        let mut b = UVBounds::default();
        function_set_uv_bounds(c, s, &mut b)?;
        let is_periodic = [s.is_u_periodic()?, s.is_v_periodic()?];
        let period = [
            if is_periodic[0] { s.u_period()? } else { 0.0 },
            if is_periodic[1] { s.v_period()? } else { 0.0 },
        ];
        let stype = s.get_type()?;
        let el_surf = ElSurf::extract(s, stype)?;
        Ok(ProjLibFunction { curve: c, surface: s, stype, el_surf, is_periodic, period, b })
    }
    #[inline]
    pub(crate) fn value2d(&self, t: f64) -> Result<Pnt2d> {
        let b = &self.b;
        let p3d = self.curve.value(t)?;
        let (mut ss, mut tv) = self.el_surf.parameters(&p3d)?;
        if b.ucouture && (ss < b.u1 || ss > b.u2) {
            ss = elclib::in_period(ss, b.u1, b.u2);
        }
        if b.vcouture {
            if self.stype == SurfaceType::Sphere {
                if (ss - b.u1).abs() > PI {
                    tv = PI - tv;
                    ss += PI;
                }
                if ss > b.u1 || ss < b.u2 {
                    ss = elclib::in_period(ss, b.u1, b.u2);
                }
            }
            if tv < b.v1 || tv > b.v2 {
                tv = elclib::in_period(tv, b.v1, b.v2);
            }
        }
        Ok(Pnt2d::new(ss, tv))
    }
}

impl<C: Curve3d + ?Sized> AppContFunction for ProjLibFunction<'_, C> {
    fn nb_pnt(&self) -> i32 {
        0
    }
    fn nb_pnt2d(&self) -> i32 {
        1
    }
    fn first_parameter(&self) -> f64 {
        self.curve.c_first()
    }
    fn last_parameter(&self) -> f64 {
        self.curve.c_last()
    }
    fn value(&self, t: f64, p2d: &mut [Pnt2d], _p: &mut [Pnt]) -> Result<bool> {
        p2d[0] = self.value2d(t)?;
        Ok(true)
    }
    fn d1(&self, t: f64, v2d: &mut [Vec2d], _v: &mut [Vec3]) -> Result<bool> {
        // Function_D1
        let p = self.value2d(t)?;
        let (ok, d) = match self.stype {
            SurfaceType::Plane | SurfaceType::Cone | SurfaceType::Cylinder | SurfaceType::Sphere | SurfaceType::Torus => {
                let cd = self.curve.deriv1(t)?;
                let sd = self.surface.d1(p.x(), p.y())?;
                let mut du = cd.d1.dot(&sd.d1u);
                let mut dv = cd.d1.dot(&sd.d1v);
                let nu = sd.d1u.square_magnitude();
                let nv = sd.d1v.square_magnitude();
                if nu < occt_bspl::epsilon(1.0) || nv < occt_bspl::epsilon(1.0) {
                    // OCCT returns false with D left as constructed (the caller's aVec2d: zero).
                    (false, Vec2d::default())
                } else {
                    du /= nu;
                    dv /= nv;
                    (true, Vec2d::new(du, dv))
                }
            }
            _ => (false, Vec2d::default()),
        };
        v2d[0] = d;
        Ok(ok)
    }
    fn period_information(&self, dim_idx: i32) -> (bool, f64) {
        (self.is_periodic[(dim_idx - 1) as usize], self.period[(dim_idx - 1) as usize])
    }
}

/// ComputeTolU / ComputeTolV
pub(crate) fn compute_tol_u(s: &SurfaceAdaptor, tol: f64) -> Result<f64> {
    let mut a = s.u_resolution(tol)?;
    if s.is_u_periodic()? {
        a = a.min(0.01 * s.u_period()?);
    }
    Ok(a)
}
pub(crate) fn compute_tol_v(s: &SurfaceAdaptor, tol: f64) -> Result<f64> {
    let mut a = s.v_resolution(tol)?;
    if s.is_v_periodic()? {
        a = a.min(0.01 * s.v_period()?);
    }
    Ok(a)
}

/// What ProjLib_ComputeApprox did, for the tests (not OCCT interface).
#[derive(Clone, Debug, Default)]
pub struct ComputeApproxTrace {
    /// Approx_FitAndDivide2d ran (false: the plane pole projections).
    pub approximated: bool,
    pub all_approximated: bool,
    pub nb_curves: i32,
    /// Degree of each Bezier piece, and its parameter range.
    pub degrees: Vec<i32>,
    pub params: Vec<(f64, f64)>,
    pub nb_lsq: i32,
    pub ucouture: bool,
    pub vcouture: bool,
    pub uv: [f64; 4],
}

/// ProjLib_ComputeApprox.
#[derive(Clone, Debug)]
pub struct ComputeApprox {
    bspline: Option<BSplineCurve2d>,
    bezier: Option<BezierCurve2d>,
    tolerance: f64,
    deg_min: i32,
    deg_max: i32,
    max_segments: i32,
    bnd_pnt: Constraint,
    pub trace: ComputeApproxTrace,
}

impl Default for ComputeApprox {
    fn default() -> Self {
        ComputeApprox {
            bspline: None,
            bezier: None,
            tolerance: precision::p_approximation(),
            deg_min: -1,
            deg_max: -1,
            max_segments: -1,
            bnd_pnt: Constraint::TangencyPoint,
            trace: ComputeApproxTrace::default(),
        }
    }
}

impl ComputeApprox {
    /// ProjLib_ComputeApprox(C, S, Tol)
    pub fn new<C: Curve3d + ?Sized>(c: &C, s: &SurfaceAdaptor, tol: f64) -> Result<Self> {
        let mut a = ComputeApprox { tolerance: cmax(tol, precision::p_approximation()), ..Default::default() };
        a.perform(c, s)?;
        Ok(a)
    }

    pub fn set_tolerance(&mut self, t: f64) {
        self.tolerance = t;
    }
    pub fn set_degree(&mut self, dmin: i32, dmax: i32) {
        self.deg_min = dmin;
        self.deg_max = dmax;
    }
    pub fn set_max_segments(&mut self, n: i32) {
        self.max_segments = n;
    }
    pub fn set_bnd_pnt(&mut self, c: Constraint) {
        self.bnd_pnt = c;
    }
    pub fn bspline(&self) -> Option<&BSplineCurve2d> {
        self.bspline.as_ref()
    }
    pub fn bezier(&self) -> Option<&BezierCurve2d> {
        self.bezier.as_ref()
    }
    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }

    /// Perform(C, S)
    pub fn perform<C: Curve3d + ?Sized>(&mut self, c: &C, s: &SurfaceAdaptor) -> Result<()> {
        let ctype = c.c_type();
        let stype = s.get_type()?;
        let surf_is_anal = is_ana_surf(s)?;
        let curv_is_anal = !matches!(
            ctype,
            CurveType::BSplineCurve | CurveType::BezierCurve | CurveType::OffsetCurve | CurveType::OtherCurve
        );
        let mut simplecase = surf_is_anal && curv_is_anal;
        if ctype == CurveType::BSplineCurve || ctype == CurveType::BezierCurve {
            let mut nb_knots = 1;
            if ctype == CurveType::BSplineCurve {
                nb_knots = c.c_nb_knots()?;
            }
            simplecase = simplecase && c.c_degree()? <= 2 && nb_knots <= 2;
        }

        if ctype == CurveType::BSplineCurve && stype == SurfaceType::Plane {
            let bs = c.bspline()?;
            let proj = PlaneProjector::new(s.plane()?.position());
            let poles: Vec<Pnt2d> = bs.poles().iter().map(|p| proj.project(p)).collect();
            let knots = bs.knots().to_vec();
            let mults = bs.multiplicities().to_vec();
            self.bspline = Some(if bs.is_rational() {
                BSplineCurve2d::new_rational(poles, bs.weights().to_vec(), knots, mults, bs.degree(), occt_geom::GeomCurve::is_periodic(&bs))?
            } else {
                BSplineCurve2d::new(poles, knots, mults, bs.degree(), occt_geom::GeomCurve::is_periodic(&bs))?
            });
            return Ok(());
        }
        if ctype == CurveType::BezierCurve && stype == SurfaceType::Plane {
            let bz = c.bezier()?;
            let proj = PlaneProjector::new(s.plane()?.position());
            let poles: Vec<Pnt2d> = bz.poles().iter().map(|p| proj.project(p)).collect();
            self.bezier = Some(if bz.is_rational() {
                BezierCurve2d::new_rational(poles, &bz.weights())?
            } else {
                BezierCurve2d::new(poles)?
            });
            return Ok(());
        }

        let f = ProjLibFunction::new(c, s)?;
        self.trace.approximated = true;
        self.trace.ucouture = f.b.ucouture;
        self.trace.vcouture = f.b.vcouture;
        self.trace.uv = [f.b.u1, f.b.u2, f.b.v1, f.b.v2];

        let mut deg1 = 5;
        let mut deg2 = if simplecase { 8 } else { 10 };
        if self.deg_min > 0 {
            deg1 = self.deg_min;
        }
        if self.deg_max > 0 {
            deg2 = self.deg_max;
        }
        let mut max_segments = 1000;
        if self.max_segments > 0 {
            max_segments = self.max_segments;
        }
        let mut first_c = Constraint::TangencyPoint;
        let mut last_c = Constraint::TangencyPoint;
        if self.bnd_pnt != Constraint::TangencyPoint {
            first_c = self.bnd_pnt;
            last_c = self.bnd_pnt;
        }
        let tol_u = compute_tol_u(s, self.tolerance)?;
        let tol_v = compute_tol_v(s, self.tolerance)?;
        let tol2d = cmax((tol_u * tol_u + tol_v * tol_v).sqrt(), precision::p_confusion());

        let mut fit = ComputeCLine::new(deg1, deg2, self.tolerance, tol2d, true, first_c, last_c);
        fit.set_max_segments(max_segments);
        if simplecase {
            fit.set_hang_checking(false);
        }
        fit.perform(&f)?;
        self.trace.all_approximated = fit.is_all_approximated();
        self.trace.nb_curves = fit.nb_multi_curves();
        self.trace.nb_lsq = fit.nb_lsq;
        for i in 1..=fit.nb_multi_curves() {
            self.trace.degrees.push(fit.value(i).degree());
            self.trace.params.push(fit.parameters(i));
        }

        let mut new_tol2d = 0.0;
        if fit.is_all_approximated() {
            let nb_curves = fit.nb_multi_curves();
            let mut conv = CompBezierCurves2dToBSplineCurve2d::new(1.0e-4);
            for i in 1..=nb_curves {
                let (_, t2) = fit.error(i);
                new_tol2d = cmax(new_tol2d, t2);
                let mc = fit.value(i);
                let poles: Vec<Pnt2d> = mc.curve2(1).iter().map(|p| Pnt2d::new(p[0], p[1])).collect();
                conv.add_curve(&poles);
            }
            conv.perform()?;
            let nb_poles = conv.nb_poles();
            let nb_knots = conv.nb_knots();
            if nb_poles <= 0 || nb_poles > 100000 {
                return Ok(());
            }
            if nb_knots <= 0 || nb_knots > 100000 {
                return Ok(());
            }
            let mut new_knots = conv.knots().to_vec();
            bsplclib::reparametrize(c.c_first(), c.c_last(), &mut new_knots);
            let nk = new_knots.len();
            new_knots[nk - 1] = c.c_last();
            let mut bs = BSplineCurve2d::new(conv.poles().to_vec(), new_knots, conv.mults().to_vec(), conv.degree(), false)?;
            if first_c == Constraint::PassPoint || last_c == Constraint::PassPoint {
                let deg = bs.degree();
                let mut ok = true;
                let smooth_tol = cmax(precision::confusion(), new_tol2d);
                for ij in 2..nb_knots {
                    ok = ok && bs.remove_knot(ij, deg - 1, smooth_tol)?;
                }
            }
            self.bspline = Some(bs);
        } else {
            let nb_curves = fit.nb_multi_curves();
            if nb_curves != 0 {
                let (_, t2) = fit.error(nb_curves);
                new_tol2d = t2;
            }
        }

        self.tolerance *= new_tol2d / tol2d;

        // Return curve home.
        let ufirst = f.first_parameter();
        let ulast = f.last_parameter();
        let umid = (ufirst + ulast) / 2.;
        let p3d = c.value(umid)?;
        let (u, mut v) = el_parameters(s, stype, &p3d)?;
        let mut to_mirror = false;
        let mut du = 0.;
        let mut dv = 0.;
        if f.b.vcouture {
            if stype == SurfaceType::Sphere && (u - f.b.u1).abs() > PI {
                to_mirror = true;
                dv = -PI;
                v = PI - v;
            }
            let new_v = elclib::in_period(v, f.b.v1, f.b.v2);
            let number = ((new_v - v) / (f.b.v2 - f.b.v1)).floor() as i32;
            dv -= number as f64 * (f.b.v2 - f.b.v1);
        }
        if f.b.ucouture || (f.b.vcouture && stype == SurfaceType::Sphere) {
            let p2d = f.value2d(umid)?;
            du = u - p2d.x();
            du = if du < 0. { du - precision::p_confusion() } else { du + precision::p_confusion() };
            let nb_per = (du / PI).trunc();
            let number = nb_per as i32;
            du = number as f64 * PI;
        }
        if let Some(bs) = self.bspline.as_mut() {
            if du != 0. || dv != 0. {
                bs.translate(&Vec2d::new(du, dv))?;
            }
            if to_mirror {
                let axe = Ax2d::new(Pnt2d::new(0., 0.), Dir2d::new(1.0, 0.0)?);
                bs.mirror_ax2d(&axe)?;
            }
        }
        Ok(())
    }
}

/// The result as a Geom2d curve handle (Bezier or B-spline), for callers that need one.
pub fn result_curve(a: &ComputeApprox) -> Option<occt_geom::geom2d::HCurve2d> {
    if let Some(b) = &a.bspline {
        return Some(Arc::new(occt_geom::geom2d::Curve2d::BSpline(b.clone())));
    }
    a.bezier.as_ref().map(|b| Arc::new(occt_geom::geom2d::Curve2d::Bezier(b.clone())))
}

#[allow(dead_code)]
fn _unused(_: &dyn GeomCurve2d) {}
