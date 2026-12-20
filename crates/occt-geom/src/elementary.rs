//! Geom_ElementarySurface and its subclasses Geom_Plane, Geom_CylindricalSurface, Geom_ConicalSurface,
//! Geom_SphericalSurface, Geom_ToroidalSurface (the matching .cxx files). Evaluation goes through ElSLib.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_gp::{
    elslib, gp, precision, Ax1, Ax2d, Ax3, Cone, Cylinder, Dir, GTrsf2d, Pln, Pnt, Sphere, Torus, Trsf, Trsf2d,
    Vec3, DX2D, ORIGIN2D,
};

use crate::{Circle, Curve, Error, GeomSurface, Line, Result, Shape, SurfD1, SurfD2, SurfD3, TrimmedCurve};

/// The accessors every Geom_ElementarySurface has.
macro_rules! elementary_common {
    ($t:ty) => {
        impl $t {
            /// Geom_ElementarySurface::Position.
            pub fn position(&self) -> &Ax3 {
                &self.pos
            }
            pub fn set_position(&mut self, a3: Ax3) {
                self.pos = a3;
            }
            /// Geom_ElementarySurface::Axis.
            pub fn axis(&self) -> &Ax1 {
                self.pos.axis()
            }
            /// Geom_ElementarySurface::SetAxis.
            pub fn set_axis(&mut self, a1: &Ax1) -> Result<()> {
                Ok(self.pos.set_axis(a1)?)
            }
            pub fn location(&self) -> &Pnt {
                self.pos.location()
            }
            pub fn set_location(&mut self, p: Pnt) {
                self.pos.set_location(p);
            }
        }
    };
}

macro_rules! elementary_trait_common {
    () => {
        fn continuity(&self) -> Shape {
            Shape::CN
        }
        fn is_cnu(&self, _n: i32) -> Result<bool> {
            Ok(true)
        }
        fn is_cnv(&self, _n: i32) -> Result<bool> {
            Ok(true)
        }
    };
}

#[inline(always)]
fn zero() -> Vec3 {
    Vec3::new(0.0, 0.0, 0.0)
}

#[inline(always)]
fn check_dn(nu: i32, nv: i32) -> Result<()> {
    if nu + nv < 1 || nu < 0 || nv < 0 {
        return Err(Error::UndefinedDerivative);
    }
    Ok(())
}

/// Scale of V on the surfaces of revolution: an affinity of ratio |s| along the U axis (Ox2d).
fn v_affinity(t: &Trsf) -> GTrsf2d {
    let mut t2 = GTrsf2d::new();
    let axis = Ax2d::new(ORIGIN2D, DX2D);
    t2.set_affinity(&axis, t.scale_factor().abs());
    t2
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom_Plane.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plane {
    pos: Ax3,
}
elementary_common!(Plane);

impl Plane {
    pub fn new(a3: Ax3) -> Plane {
        Plane { pos: a3 }
    }
    pub fn from_pln(pl: &Pln) -> Plane {
        Plane { pos: *pl.position() }
    }
    /// Geom_Plane(P, V): through gp_Pln(P, V).
    pub fn from_pnt_dir(p: Pnt, v: Dir) -> Plane {
        Plane { pos: *Pln::from_pnt_dir(p, v).position() }
    }
    /// Geom_Plane(A, B, C, D): through gp_Pln(A, B, C, D).
    pub fn from_coefficients(a: f64, b: f64, c: f64, d: f64) -> Result<Plane> {
        Ok(Plane { pos: *Pln::from_coefficients(a, b, c, d)?.position() })
    }
    pub fn set_pln(&mut self, pl: &Pln) {
        self.pos = *pl.position();
    }
    pub fn pln(&self) -> Pln {
        Pln::new(self.pos)
    }
    /// Geom_Plane::Coefficients.
    pub fn coefficients(&self) -> (f64, f64, f64, f64) {
        Pln::new(self.pos).coefficients()
    }
}

impl GeomSurface for Plane {
    #[inline]
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        Ok(elslib::plane_value(u, v, &self.pos))
    }
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let (p, d1u, d1v) = elslib::plane_d1(u, v, &self.pos);
        Ok(SurfD1 { p, d1u, d1v })
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        let (p, d1u, d1v) = elslib::plane_d1(u, v, &self.pos);
        Ok(SurfD2 { p, d1u, d1v, d2u: zero(), d2v: zero(), d2uv: zero() })
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        let (p, d1u, d1v) = elslib::plane_d1(u, v, &self.pos);
        Ok(SurfD3 {
            p,
            d1u,
            d1v,
            d2u: zero(),
            d2v: zero(),
            d2uv: zero(),
            d3u: zero(),
            d3v: zero(),
            d3uuv: zero(),
            d3uvv: zero(),
        })
    }
    fn dn(&self, _u: f64, _v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        check_dn(nu, nv)?;
        if nu == 0 && nv == 1 {
            Ok(Vec3::from_dir(self.pos.y_direction()))
        } else if nu == 1 && nv == 0 {
            Ok(Vec3::from_dir(self.pos.x_direction()))
        } else {
            Ok(zero())
        }
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        let inf = precision::infinite();
        (-inf, inf, -inf, inf)
    }
    fn is_u_closed(&self) -> bool {
        false
    }
    fn is_v_closed(&self) -> bool {
        false
    }
    fn is_u_periodic(&self) -> bool {
        false
    }
    fn is_v_periodic(&self) -> bool {
        false
    }
    fn u_iso(&self, u: f64) -> Result<Curve> {
        Ok(Curve::Line(Line::from_lin(&elslib::plane_u_iso(&self.pos, u))))
    }
    fn v_iso(&self, v: f64) -> Result<Curve> {
        Ok(Curve::Line(Line::from_lin(&elslib::plane_v_iso(&self.pos, v))))
    }
    fn u_reverse(&mut self) {
        self.pos.x_reverse();
    }
    fn v_reverse(&mut self) {
        self.pos.y_reverse();
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        -u
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        -v
    }
    fn transform_parameters(&self, u: &mut f64, v: &mut f64, t: &Trsf) {
        if !precision::is_infinite(*u) {
            *u *= t.scale_factor().abs();
        }
        if !precision::is_infinite(*v) {
            *v *= t.scale_factor().abs();
        }
    }
    fn parametric_transformation(&self, t: &Trsf) -> GTrsf2d {
        let mut t2 = Trsf2d::new();
        t2.set_scale(&ORIGIN2D, t.scale_factor().abs());
        let mut g = GTrsf2d::new();
        g.set_trsf2d(&t2);
        g
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.pos.transform(t);
        Ok(())
    }
    elementary_trait_common!();
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom_CylindricalSurface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CylindricalSurface {
    pos: Ax3,
    radius: f64,
}
elementary_common!(CylindricalSurface);

impl CylindricalSurface {
    /// Standard_ConstructionError when R < 0.
    pub fn new(a3: Ax3, r: f64) -> Result<CylindricalSurface> {
        if r < 0.0 {
            return Err(Error::Construction("Geom_CylindricalSurface"));
        }
        Ok(CylindricalSurface { pos: a3, radius: r })
    }
    pub fn from_cylinder(c: &Cylinder) -> CylindricalSurface {
        CylindricalSurface { pos: *c.position(), radius: c.radius() }
    }
    pub fn radius(&self) -> f64 {
        self.radius
    }
    pub fn set_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("Geom_CylindricalSurface::SetRadius"));
        }
        self.radius = r;
        Ok(())
    }
    pub fn set_cylinder(&mut self, c: &Cylinder) {
        self.radius = c.radius();
        self.pos = *c.position();
    }
    pub fn cylinder(&self) -> Cylinder {
        Cylinder::new(self.pos, self.radius).expect("radius >= 0")
    }
}

impl GeomSurface for CylindricalSurface {
    #[inline]
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        Ok(elslib::cylinder_d0(u, v, &self.pos, self.radius))
    }
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let (p, d1u, d1v) = elslib::cylinder_d1(u, v, &self.pos, self.radius);
        Ok(SurfD1 { p, d1u, d1v })
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        Ok(elslib::cylinder_d2(u, v, &self.pos, self.radius).into())
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        Ok(elslib::cylinder_d3(u, v, &self.pos, self.radius).into())
    }
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        check_dn(nu, nv)?;
        if nv > 1 {
            Ok(zero())
        } else {
            Ok(elslib::cylinder_dn(u, v, &self.pos, self.radius, nu, nv))
        }
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        let inf = precision::infinite();
        (0.0, 2.0 * PI, -inf, inf)
    }
    fn is_u_closed(&self) -> bool {
        true
    }
    fn is_v_closed(&self) -> bool {
        false
    }
    fn is_u_periodic(&self) -> bool {
        true
    }
    fn is_v_periodic(&self) -> bool {
        false
    }
    fn u_iso(&self, u: f64) -> Result<Curve> {
        Ok(Curve::Line(Line::from_lin(&elslib::cylinder_u_iso(&self.pos, self.radius, u))))
    }
    fn v_iso(&self, v: f64) -> Result<Curve> {
        Ok(Curve::Circle(Circle::from_circ(&elslib::cylinder_v_iso(&self.pos, self.radius, v))))
    }
    fn u_reverse(&mut self) {
        self.pos.y_reverse();
    }
    fn v_reverse(&mut self) {
        self.pos.z_reverse();
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        2. * PI - u
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        -v
    }
    fn transform_parameters(&self, _u: &mut f64, v: &mut f64, t: &Trsf) {
        if !precision::is_infinite(*v) {
            *v *= t.scale_factor().abs();
        }
    }
    fn parametric_transformation(&self, t: &Trsf) -> GTrsf2d {
        v_affinity(t)
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.radius *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    elementary_trait_common!();
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom_ConicalSurface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ConicalSurface {
    pos: Ax3,
    radius: f64,
    semi_angle: f64,
}
elementary_common!(ConicalSurface);

impl ConicalSurface {
    /// Geom_ConicalSurface(A3, Ang, R): Standard_ConstructionError when R < 0 or |Ang| is not in
    /// (Resolution, pi/2 - Resolution).
    pub fn new(a3: Ax3, ang: f64, r: f64) -> Result<ConicalSurface> {
        if r < 0.0 || ang.abs() <= gp::resolution() || ang.abs() >= PI / 2.0 - gp::resolution() {
            return Err(Error::Construction("Geom_ConicalSurface"));
        }
        Ok(ConicalSurface { pos: a3, radius: r, semi_angle: ang })
    }
    pub fn from_cone(c: &Cone) -> ConicalSurface {
        ConicalSurface { pos: *c.position(), radius: c.ref_radius(), semi_angle: c.semi_angle() }
    }
    pub fn ref_radius(&self) -> f64 {
        self.radius
    }
    pub fn semi_angle(&self) -> f64 {
        self.semi_angle
    }
    pub fn set_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("Geom_ConicalSurface::SetRadius"));
        }
        self.radius = r;
        Ok(())
    }
    pub fn set_semi_angle(&mut self, ang: f64) -> Result<()> {
        if ang.abs() <= gp::resolution() || ang.abs() >= PI / 2.0 - gp::resolution() {
            return Err(Error::Construction("Geom_ConicalSurface::SetSemiAngle"));
        }
        self.semi_angle = ang;
        Ok(())
    }
    pub fn set_cone(&mut self, c: &Cone) {
        self.radius = c.ref_radius();
        self.semi_angle = c.semi_angle();
        self.pos = *c.position();
    }
    pub fn cone(&self) -> Result<Cone> {
        Ok(Cone::new(self.pos, self.semi_angle, self.radius)?)
    }
    /// Geom_ConicalSurface::Apex.
    pub fn apex(&self) -> Pnt {
        let mut coord = self.pos.direction().xyz();
        coord.multiply(-self.radius / self.semi_angle.tan());
        coord += self.pos.location().xyz();
        Pnt(coord)
    }
}

impl GeomSurface for ConicalSurface {
    #[inline]
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        Ok(elslib::cone_value(u, v, &self.pos, self.radius, self.semi_angle))
    }
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let (p, d1u, d1v) = elslib::cone_d1(u, v, &self.pos, self.radius, self.semi_angle);
        Ok(SurfD1 { p, d1u, d1v })
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        Ok(elslib::cone_d2(u, v, &self.pos, self.radius, self.semi_angle).into())
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        Ok(elslib::cone_d3(u, v, &self.pos, self.radius, self.semi_angle).into())
    }
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        check_dn(nu, nv)?;
        if nv > 1 {
            Ok(zero())
        } else {
            Ok(elslib::cone_dn(u, v, &self.pos, self.radius, self.semi_angle, nu, nv))
        }
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        let inf = precision::infinite();
        (0.0, 2.0 * PI, -inf, inf)
    }
    fn is_u_closed(&self) -> bool {
        true
    }
    fn is_v_closed(&self) -> bool {
        false
    }
    fn is_u_periodic(&self) -> bool {
        true
    }
    fn is_v_periodic(&self) -> bool {
        false
    }
    fn u_iso(&self, u: f64) -> Result<Curve> {
        Ok(Curve::Line(Line::from_lin(&elslib::cone_u_iso(&self.pos, self.radius, self.semi_angle, u))))
    }
    fn v_iso(&self, v: f64) -> Result<Curve> {
        Ok(Curve::Circle(Circle::from_circ(&elslib::cone_v_iso(&self.pos, self.radius, self.semi_angle, v))))
    }
    fn u_reverse(&mut self) {
        self.pos.y_reverse();
    }
    /// Geom_ConicalSurface::VReverse: also flips the semi-angle.
    fn v_reverse(&mut self) {
        self.semi_angle = -self.semi_angle;
        self.pos.z_reverse();
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        2. * PI - u
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        -v
    }
    fn transform_parameters(&self, _u: &mut f64, v: &mut f64, t: &Trsf) {
        if !precision::is_infinite(*v) {
            *v *= t.scale_factor().abs();
        }
    }
    fn parametric_transformation(&self, t: &Trsf) -> GTrsf2d {
        v_affinity(t)
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.radius *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    elementary_trait_common!();
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom_SphericalSurface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SphericalSurface {
    pos: Ax3,
    radius: f64,
}
elementary_common!(SphericalSurface);

impl SphericalSurface {
    /// Standard_ConstructionError when R < 0.
    pub fn new(a3: Ax3, r: f64) -> Result<SphericalSurface> {
        if r < 0.0 {
            return Err(Error::Construction("Geom_SphericalSurface"));
        }
        Ok(SphericalSurface { pos: a3, radius: r })
    }
    pub fn from_sphere(s: &Sphere) -> SphericalSurface {
        SphericalSurface { pos: *s.position(), radius: s.radius() }
    }
    pub fn radius(&self) -> f64 {
        self.radius
    }
    pub fn set_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 {
            return Err(Error::Construction("Geom_SphericalSurface::SetRadius"));
        }
        self.radius = r;
        Ok(())
    }
    pub fn set_sphere(&mut self, s: &Sphere) {
        self.radius = s.radius();
        self.pos = *s.position();
    }
    pub fn sphere(&self) -> Sphere {
        Sphere::new(self.pos, self.radius).expect("radius >= 0")
    }
    pub fn area(&self) -> f64 {
        4.0 * PI * self.radius * self.radius
    }
    pub fn volume(&self) -> f64 {
        (4.0 * PI * self.radius * self.radius * self.radius) / 3.0
    }
}

impl GeomSurface for SphericalSurface {
    #[inline]
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        Ok(elslib::sphere_d0(u, v, &self.pos, self.radius))
    }
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let (p, d1u, d1v) = elslib::sphere_d1(u, v, &self.pos, self.radius);
        Ok(SurfD1 { p, d1u, d1v })
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        Ok(elslib::sphere_d2(u, v, &self.pos, self.radius).into())
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        Ok(elslib::sphere_d3(u, v, &self.pos, self.radius).into())
    }
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        check_dn(nu, nv)?;
        Ok(elslib::sphere_dn(u, v, &self.pos, self.radius, nu, nv))
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        (0.0, PI * 2.0, -PI / 2.0, PI / 2.0)
    }
    fn is_u_closed(&self) -> bool {
        true
    }
    fn is_v_closed(&self) -> bool {
        false
    }
    fn is_u_periodic(&self) -> bool {
        true
    }
    fn is_v_periodic(&self) -> bool {
        false
    }
    /// The meridian half circle, a Geom_TrimmedCurve on [-pi/2, pi/2].
    fn u_iso(&self, u: f64) -> Result<Curve> {
        let gc = Curve::Circle(Circle::from_circ(&elslib::sphere_u_iso(&self.pos, self.radius, u)));
        Ok(Curve::Trimmed(TrimmedCurve::new(Arc::new(gc), -PI / 2., PI / 2., true, true)?))
    }
    fn v_iso(&self, v: f64) -> Result<Curve> {
        Ok(Curve::Circle(Circle::from_circ(&elslib::sphere_v_iso(&self.pos, self.radius, v))))
    }
    fn u_reverse(&mut self) {
        self.pos.y_reverse();
    }
    fn v_reverse(&mut self) {
        self.pos.z_reverse();
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        2. * PI - u
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        -v
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.radius *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    elementary_trait_common!();
}

// ---------------------------------------------------------------------------------------------------------------

/// Geom_ToroidalSurface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ToroidalSurface {
    pos: Ax3,
    major_radius: f64,
    minor_radius: f64,
}
elementary_common!(ToroidalSurface);

impl ToroidalSurface {
    /// Standard_ConstructionError when a radius is negative.
    pub fn new(a3: Ax3, major_radius: f64, minor_radius: f64) -> Result<ToroidalSurface> {
        if minor_radius < 0.0 || major_radius < 0.0 {
            return Err(Error::Construction("Geom_ToroidalSurface"));
        }
        Ok(ToroidalSurface { pos: a3, major_radius, minor_radius })
    }
    pub fn from_torus(t: &Torus) -> ToroidalSurface {
        ToroidalSurface { pos: *t.position(), major_radius: t.major_radius(), minor_radius: t.minor_radius() }
    }
    pub fn major_radius(&self) -> f64 {
        self.major_radius
    }
    pub fn minor_radius(&self) -> f64 {
        self.minor_radius
    }
    pub fn set_major_radius(&mut self, r: f64) -> Result<()> {
        if r - self.minor_radius <= gp::resolution() {
            return Err(Error::Construction("Geom_ToroidalSurface::SetMajorRadius"));
        }
        self.major_radius = r;
        Ok(())
    }
    pub fn set_minor_radius(&mut self, r: f64) -> Result<()> {
        if r < 0.0 || self.major_radius - r <= gp::resolution() {
            return Err(Error::Construction("Geom_ToroidalSurface::SetMinorRadius"));
        }
        self.minor_radius = r;
        Ok(())
    }
    pub fn set_torus(&mut self, t: &Torus) {
        self.minor_radius = t.minor_radius();
        self.major_radius = t.major_radius();
        self.pos = *t.position();
    }
    pub fn torus(&self) -> Result<Torus> {
        Ok(Torus::new(self.pos, self.major_radius, self.minor_radius)?)
    }
    pub fn area(&self) -> f64 {
        4.0 * PI * PI * self.minor_radius * self.major_radius
    }
    pub fn volume(&self) -> f64 {
        (PI * self.minor_radius * self.minor_radius) * (2.0 * PI * self.major_radius)
    }
}

impl GeomSurface for ToroidalSurface {
    #[inline]
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        Ok(elslib::torus_d0(u, v, &self.pos, self.major_radius, self.minor_radius))
    }
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let (p, d1u, d1v) = elslib::torus_d1(u, v, &self.pos, self.major_radius, self.minor_radius);
        Ok(SurfD1 { p, d1u, d1v })
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        Ok(elslib::torus_d2(u, v, &self.pos, self.major_radius, self.minor_radius).into())
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        Ok(elslib::torus_d3(u, v, &self.pos, self.major_radius, self.minor_radius).into())
    }
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        check_dn(nu, nv)?;
        Ok(elslib::torus_dn(u, v, &self.pos, self.major_radius, self.minor_radius, nu, nv))
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        (0.0, 2.0 * PI, 0.0, 2.0 * PI)
    }
    fn is_u_closed(&self) -> bool {
        true
    }
    fn is_v_closed(&self) -> bool {
        true
    }
    fn is_u_periodic(&self) -> bool {
        true
    }
    fn is_v_periodic(&self) -> bool {
        true
    }
    fn u_iso(&self, u: f64) -> Result<Curve> {
        Ok(Curve::Circle(Circle::from_circ(&elslib::torus_u_iso(&self.pos, self.major_radius, self.minor_radius, u))))
    }
    fn v_iso(&self, v: f64) -> Result<Curve> {
        Ok(Curve::Circle(Circle::from_circ(&elslib::torus_v_iso(&self.pos, self.major_radius, self.minor_radius, v))))
    }
    fn u_reverse(&mut self) {
        self.pos.y_reverse();
    }
    fn v_reverse(&mut self) {
        self.pos.z_reverse();
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        2. * PI - u
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        2. * PI - v
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.major_radius *= t.scale_factor().abs();
        self.minor_radius *= t.scale_factor().abs();
        self.pos.transform(t);
        Ok(())
    }
    elementary_trait_common!();
}
