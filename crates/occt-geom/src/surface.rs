//! Geom_Surface: the abstract surface (Geom_Surface.hxx/.cxx) as a trait implemented by every concrete surface,
//! and [`Surface`], the closed enum of OCCT's surface kinds (see docs/occt-geom.md for the design).

use std::sync::Arc;

use occt_gp::{Ax1, Ax2, GTrsf2d, Pnt, Trsf, Vec3};

use crate::{
    BSplineSurface, BezierSurface, ConicalSurface, Curve, CylindricalSurface, Error, OffsetSurface, Plane,
    RectangularTrimmedSurface, Result, Shape, SphericalSurface, SurfD1, SurfD2, SurfD3, SurfaceOfLinearExtrusion,
    SurfaceOfRevolution, ToroidalSurface,
};

/// The virtual interface of Geom_Surface.
pub trait GeomSurface {
    fn d0(&self, u: f64, v: f64) -> Result<Pnt>;
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1>;
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2>;
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3>;
    /// Geom_Surface::EvalDN (`nu + nv >= 1`, both >= 0, else Geom_UndefinedDerivative).
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3>;
    /// (U1, U2, V1, V2).
    fn bounds(&self) -> (f64, f64, f64, f64);
    fn is_u_closed(&self) -> bool;
    fn is_v_closed(&self) -> bool;
    fn is_u_periodic(&self) -> bool;
    fn is_v_periodic(&self) -> bool;
    /// Geom_Surface::UPeriod (Standard_NoSuchObject when not U-periodic; compiled out of release OCCT).
    fn u_period(&self) -> Result<f64> {
        if !self.is_u_periodic() {
            return Err(Error::NoSuchObject("Geom_Surface::UPeriod"));
        }
        let (u1, u2, _, _) = self.bounds();
        Ok(u2 - u1)
    }
    fn v_period(&self) -> Result<f64> {
        if !self.is_v_periodic() {
            return Err(Error::NoSuchObject("Geom_Surface::VPeriod"));
        }
        let (_, _, v1, v2) = self.bounds();
        Ok(v2 - v1)
    }
    fn u_iso(&self, u: f64) -> Result<Curve>;
    fn v_iso(&self, v: f64) -> Result<Curve>;
    fn continuity(&self) -> Shape;
    fn is_cnu(&self, n: i32) -> Result<bool>;
    fn is_cnv(&self, n: i32) -> Result<bool>;
    fn u_reverse(&mut self);
    fn v_reverse(&mut self);
    fn u_reversed_parameter(&self, u: f64) -> f64;
    fn v_reversed_parameter(&self, v: f64) -> f64;
    /// Geom_Surface::TransformParameters (default: unchanged).
    fn transform_parameters(&self, _u: &mut f64, _v: &mut f64, _t: &Trsf) {}
    /// Geom_Surface::ParametricTransformation (default: identity).
    fn parametric_transformation(&self, _t: &Trsf) -> GTrsf2d {
        GTrsf2d::new()
    }
    fn transform(&mut self, t: &Trsf) -> Result<()>;

    fn mirror(&mut self, p: &Pnt) -> Result<()> {
        let mut t = Trsf::default();
        t.set_mirror(p);
        self.transform(&t)
    }
    fn mirror_ax1(&mut self, a1: &Ax1) -> Result<()> {
        let mut t = Trsf::default();
        t.set_mirror_ax1(a1);
        self.transform(&t)
    }
    fn mirror_ax2(&mut self, a2: &Ax2) -> Result<()> {
        let mut t = Trsf::default();
        t.set_mirror_ax2(a2);
        self.transform(&t)
    }
    fn rotate(&mut self, a1: &Ax1, ang: f64) -> Result<()> {
        let mut t = Trsf::default();
        t.set_rotation(a1, ang);
        self.transform(&t)
    }
    fn scale(&mut self, p: &Pnt, s: f64) -> Result<()> {
        let mut t = Trsf::default();
        t.set_scale(p, s)?;
        self.transform(&t)
    }
    fn translate(&mut self, v: &Vec3) -> Result<()> {
        let mut t = Trsf::default();
        t.set_translation(v);
        self.transform(&t)
    }
    /// Geom_Surface::Value.
    #[inline]
    fn value(&self, u: f64, v: f64) -> Result<Pnt> {
        self.d0(u, v)
    }
}

/// A Geom surface of any kind.
#[derive(Clone, Debug)]
pub enum Surface {
    Plane(Plane),
    Cylinder(CylindricalSurface),
    Cone(ConicalSurface),
    Sphere(SphericalSurface),
    Torus(ToroidalSurface),
    Bezier(BezierSurface),
    BSpline(BSplineSurface),
    RectangularTrimmed(RectangularTrimmedSurface),
    Offset(OffsetSurface),
    LinearExtrusion(SurfaceOfLinearExtrusion),
    Revolution(SurfaceOfRevolution),
}

/// `Handle(Geom_Surface)`.
pub type HSurface = Arc<Surface>;

macro_rules! dispatch {
    ($s:expr, $c:ident => $e:expr) => {
        match $s {
            Surface::Plane($c) => $e,
            Surface::Cylinder($c) => $e,
            Surface::Cone($c) => $e,
            Surface::Sphere($c) => $e,
            Surface::Torus($c) => $e,
            Surface::Bezier($c) => $e,
            Surface::BSpline($c) => $e,
            Surface::RectangularTrimmed($c) => $e,
            Surface::Offset($c) => $e,
            Surface::LinearExtrusion($c) => $e,
            Surface::Revolution($c) => $e,
        }
    };
}

impl GeomSurface for Surface {
    #[inline]
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        dispatch!(self, s => s.d0(u, v))
    }
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        dispatch!(self, s => s.d1(u, v))
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        dispatch!(self, s => s.d2(u, v))
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        dispatch!(self, s => s.d3(u, v))
    }
    #[inline]
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        dispatch!(self, s => s.dn(u, v, nu, nv))
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        dispatch!(self, s => s.bounds())
    }
    fn is_u_closed(&self) -> bool {
        dispatch!(self, s => s.is_u_closed())
    }
    fn is_v_closed(&self) -> bool {
        dispatch!(self, s => s.is_v_closed())
    }
    fn is_u_periodic(&self) -> bool {
        dispatch!(self, s => s.is_u_periodic())
    }
    fn is_v_periodic(&self) -> bool {
        dispatch!(self, s => s.is_v_periodic())
    }
    fn u_period(&self) -> Result<f64> {
        dispatch!(self, s => s.u_period())
    }
    fn v_period(&self) -> Result<f64> {
        dispatch!(self, s => s.v_period())
    }
    fn u_iso(&self, u: f64) -> Result<Curve> {
        dispatch!(self, s => s.u_iso(u))
    }
    fn v_iso(&self, v: f64) -> Result<Curve> {
        dispatch!(self, s => s.v_iso(v))
    }
    fn continuity(&self) -> Shape {
        dispatch!(self, s => s.continuity())
    }
    fn is_cnu(&self, n: i32) -> Result<bool> {
        dispatch!(self, s => s.is_cnu(n))
    }
    fn is_cnv(&self, n: i32) -> Result<bool> {
        dispatch!(self, s => s.is_cnv(n))
    }
    fn u_reverse(&mut self) {
        dispatch!(self, s => s.u_reverse())
    }
    fn v_reverse(&mut self) {
        dispatch!(self, s => s.v_reverse())
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        dispatch!(self, s => s.u_reversed_parameter(u))
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        dispatch!(self, s => s.v_reversed_parameter(v))
    }
    fn transform_parameters(&self, u: &mut f64, v: &mut f64, t: &Trsf) {
        dispatch!(self, s => s.transform_parameters(u, v, t))
    }
    fn parametric_transformation(&self, t: &Trsf) -> GTrsf2d {
        dispatch!(self, s => s.parametric_transformation(t))
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        dispatch!(self, s => s.transform(t))
    }
}

impl Surface {
    pub fn u_reversed(&self) -> Surface {
        let mut s = self.clone();
        s.u_reverse();
        s
    }
    pub fn v_reversed(&self) -> Surface {
        let mut s = self.clone();
        s.v_reverse();
        s
    }
    pub fn transformed(&self, t: &Trsf) -> Result<Surface> {
        let mut s = self.clone();
        s.transform(t)?;
        Ok(s)
    }
    pub fn type_name(&self) -> &'static str {
        match self {
            Surface::Plane(_) => "Geom_Plane",
            Surface::Cylinder(_) => "Geom_CylindricalSurface",
            Surface::Cone(_) => "Geom_ConicalSurface",
            Surface::Sphere(_) => "Geom_SphericalSurface",
            Surface::Torus(_) => "Geom_ToroidalSurface",
            Surface::Bezier(_) => "Geom_BezierSurface",
            Surface::BSpline(_) => "Geom_BSplineSurface",
            Surface::RectangularTrimmed(_) => "Geom_RectangularTrimmedSurface",
            Surface::Offset(_) => "Geom_OffsetSurface",
            Surface::LinearExtrusion(_) => "Geom_SurfaceOfLinearExtrusion",
            Surface::Revolution(_) => "Geom_SurfaceOfRevolution",
        }
    }
}

macro_rules! from_kind {
    ($($v:ident($t:ty)),*) => {$(
        impl From<$t> for Surface {
            #[inline]
            fn from(s: $t) -> Surface {
                Surface::$v(s)
            }
        }
    )*};
}
from_kind!(
    Plane(Plane),
    Cylinder(CylindricalSurface),
    Cone(ConicalSurface),
    Sphere(SphericalSurface),
    Torus(ToroidalSurface),
    Bezier(BezierSurface),
    BSpline(BSplineSurface),
    RectangularTrimmed(RectangularTrimmedSurface),
    Offset(OffsetSurface),
    LinearExtrusion(SurfaceOfLinearExtrusion),
    Revolution(SurfaceOfRevolution)
);
