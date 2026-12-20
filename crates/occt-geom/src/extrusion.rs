//! Geom_SurfaceOfLinearExtrusion (Geom_SurfaceOfLinearExtrusion.cxx, Geom_ExtrusionUtils.pxx, Geom_SweptSurface.cxx).
//!
//! P(U, V) = C(U) + V * Direction. OCCT 8's optional `EvalRepresentation` descriptor (a user-set alternative
//! geometry) is not ported: it is null unless set explicitly.

use std::sync::Arc;

use occt_gp::{precision, Ax2d, Dir, GTrsf2d, Pnt, Trsf, Vec3, XYZ, DX2D, DY2D, ORIGIN2D};

use crate::{Curve, Error, GeomCurve, GeomSurface, Line, Result, Shape, SurfD1, SurfD2, SurfD3};

/// Geom_SurfaceOfLinearExtrusion.
#[derive(Clone, Debug)]
pub struct SurfaceOfLinearExtrusion {
    basis: Arc<Curve>,
    direction: Dir,
    smooth: Shape,
}

#[inline(always)]
fn zero() -> Vec3 {
    Vec3::new(0.0, 0.0, 0.0)
}

/// Geom_ExtrusionUtils::CalculateD0.
#[inline(always)]
fn ext_d0(c: &Pnt, v: f64, dir: XYZ) -> Pnt {
    Pnt(c.xyz() + v * dir)
}

impl SurfaceOfLinearExtrusion {
    /// Geom_SurfaceOfLinearExtrusion(C, V). OCCT copies `C`; the basis is shared here (copy on write).
    pub fn new(c: impl Into<Arc<Curve>>, v: Dir) -> SurfaceOfLinearExtrusion {
        let basis = c.into();
        let smooth = basis.continuity();
        SurfaceOfLinearExtrusion { basis, direction: v, smooth }
    }
    /// Geom_SweptSurface::BasisCurve.
    pub fn basis_curve(&self) -> &Arc<Curve> {
        &self.basis
    }
    /// Geom_SweptSurface::Direction.
    pub fn direction(&self) -> &Dir {
        &self.direction
    }
    pub fn set_direction(&mut self, v: Dir) {
        self.direction = v;
    }
    pub fn set_basis_curve(&mut self, c: impl Into<Arc<Curve>>) {
        let c = c.into();
        self.smooth = c.continuity();
        self.basis = c;
    }
}

impl GeomSurface for SurfaceOfLinearExtrusion {
    #[inline]
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        let c = self.basis.d0(u)?;
        Ok(ext_d0(&c, v, self.direction.xyz()))
    }
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let c = self.basis.d1(u)?;
        let dir = self.direction.xyz();
        Ok(SurfD1 { p: ext_d0(&c.p, v, dir), d1u: c.d1, d1v: Vec3(dir) })
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        let c = self.basis.d2(u)?;
        let dir = self.direction.xyz();
        Ok(SurfD2 { p: ext_d0(&c.p, v, dir), d1u: c.d1, d1v: Vec3(dir), d2u: c.d2, d2v: zero(), d2uv: zero() })
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        let c = self.basis.d3(u)?;
        let dir = self.direction.xyz();
        Ok(SurfD3 {
            p: ext_d0(&c.p, v, dir),
            d1u: c.d1,
            d1v: Vec3(dir),
            d2u: c.d2,
            d2v: zero(),
            d2uv: zero(),
            d3u: c.d3,
            d3v: zero(),
            d3uuv: zero(),
            d3uvv: zero(),
        })
    }
    fn dn(&self, u: f64, _v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        if nu + nv < 1 || nu < 0 || nv < 0 {
            return Err(Error::UndefinedDerivative);
        }
        if nv == 0 {
            self.basis.dn(u, nu)
        } else if nu == 0 && nv == 1 {
            Ok(Vec3(self.direction.xyz()))
        } else {
            Ok(zero())
        }
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        let inf = precision::infinite();
        (self.basis.first_parameter(), self.basis.last_parameter(), -inf, inf)
    }
    fn is_u_closed(&self) -> bool {
        self.basis.is_closed()
    }
    fn is_v_closed(&self) -> bool {
        false
    }
    fn is_u_periodic(&self) -> bool {
        self.basis.is_periodic()
    }
    fn is_v_periodic(&self) -> bool {
        false
    }
    /// A Geom_Line through C(U) along the direction.
    fn u_iso(&self, u: f64) -> Result<Curve> {
        Ok(Curve::Line(Line::from_pnt_dir(self.basis.d0(u)?, self.direction)))
    }
    /// The basis curve translated by V * Direction.
    fn v_iso(&self, v: f64) -> Result<Curve> {
        let mut vdir = Vec3::from_dir(&self.direction);
        vdir.multiply(v);
        let mut c = (*self.basis).clone();
        c.translate(&vdir)?;
        Ok(c)
    }
    /// Geom_SweptSurface::Continuity: the basis curve's continuity at construction.
    fn continuity(&self) -> Shape {
        self.smooth
    }
    /// Standard_RangeError when N < 0 (compiled out of release OCCT).
    fn is_cnu(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::Range("Geom_SurfaceOfLinearExtrusion::IsCNu"));
        }
        self.basis.is_cn(n)
    }
    fn is_cnv(&self, _n: i32) -> Result<bool> {
        Ok(true)
    }
    fn u_reverse(&mut self) {
        Arc::make_mut(&mut self.basis).reverse();
    }
    fn v_reverse(&mut self) {
        self.direction.reverse();
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        self.basis.reversed_parameter(u)
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        -v
    }
    fn transform_parameters(&self, u: &mut f64, v: &mut f64, t: &Trsf) {
        *u = self.basis.transformed_parameter(*u, t);
        if !precision::is_infinite(*v) {
            *v *= t.scale_factor().abs();
        }
    }
    fn parametric_transformation(&self, t: &Trsf) -> GTrsf2d {
        let mut tv = GTrsf2d::new();
        tv.set_affinity(&Ax2d::new(ORIGIN2D, DX2D), t.scale_factor().abs());
        let mut tu = GTrsf2d::new();
        tu.set_affinity(&Ax2d::new(ORIGIN2D, DY2D), self.basis.parametric_transformation(t));
        // TU * TV: the product of two affinities is never singular, Multiply cannot fail.
        tu.multiplied(&tv).unwrap_or(tu)
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.direction.transform(t);
        Arc::make_mut(&mut self.basis).transform(t)
    }
}
