//! Geom_SurfaceOfRevolution (Geom_SurfaceOfRevolution.cxx, Geom_RevolutionUtils.pxx, Geom_SweptSurface.cxx).
//!
//! P(U, V) = C(V) rotated by U around the axis. The rotation is a gp_Trsf (gp_Mat::SetRotation, which OCCT's
//! binary computes with glibc `sincos`; occt-gp reproduces that). The optional EvalRepresentation is not ported.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_gp::{gp, Ax1, Ax2, Ax2d, Dir, GTrsf2d, Lin, Pnt, Trsf, Vec3, XYZ, DX2D, ORIGIN2D};

use crate::{Circle, Curve, Error, GeomCurve, GeomSurface, Result, Shape, SurfD1, SurfD2, SurfD3};

/// Geom_SurfaceOfRevolution.
#[derive(Clone, Debug)]
pub struct SurfaceOfRevolution {
    basis: Arc<Curve>,
    direction: Dir,
    loc: Pnt,
    smooth: Shape,
}

#[inline(always)]
fn rotation(axis: &Ax1, u: f64) -> Trsf {
    let mut t = Trsf::default();
    t.set_rotation(axis, u);
    t
}

#[inline(always)]
fn tr(v: XYZ, t: &Trsf) -> Vec3 {
    let mut v = Vec3(v);
    v.transform(t);
    v
}

/// D1U before rotation: Dir ^ CQ, zeroed when its square magnitude is below Precision::SquareConfusion.
#[inline(always)]
fn d1u_local(dir: XYZ, cq: XYZ) -> XYZ {
    let d = dir.crossed(cq);
    if d.square_modulus() < occt_gp::precision::square_confusion() {
        XYZ::new(0.0, 0.0, 0.0)
    } else {
        d
    }
}

impl SurfaceOfRevolution {
    /// Geom_SurfaceOfRevolution(C, A1). OCCT copies `C`; the basis is shared here (copy on write).
    pub fn new(c: impl Into<Arc<Curve>>, a1: &Ax1) -> SurfaceOfRevolution {
        let basis = c.into();
        let smooth = basis.continuity();
        SurfaceOfRevolution { basis, direction: *a1.direction(), loc: *a1.location(), smooth }
    }
    pub fn basis_curve(&self) -> &Arc<Curve> {
        &self.basis
    }
    pub fn direction(&self) -> &Dir {
        &self.direction
    }
    pub fn location(&self) -> &Pnt {
        &self.loc
    }
    /// Geom_SurfaceOfRevolution::Axis.
    pub fn axis(&self) -> Ax1 {
        Ax1::new(self.loc, self.direction)
    }
    pub fn set_axis(&mut self, a1: &Ax1) {
        self.direction = *a1.direction();
        self.loc = *a1.location();
    }
    pub fn set_direction(&mut self, v: Dir) {
        self.direction = v;
    }
    pub fn set_location(&mut self, p: Pnt) {
        self.loc = p;
    }
    pub fn set_basis_curve(&mut self, c: impl Into<Arc<Curve>>) {
        let c = c.into();
        self.smooth = c.continuity();
        self.basis = c;
    }
    /// Geom_SurfaceOfRevolution::ReferencePlane: Standard_NotImplemented in OCCT.
    pub fn reference_plane(&self) -> Result<Ax2> {
        Err(Error::NotImplemented("Geom_SurfaceOfRevolution::ReferencePlane"))
    }
}

impl GeomSurface for SurfaceOfRevolution {
    #[inline]
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        let mut p = self.basis.d0(v)?;
        p.transform(&rotation(&self.axis(), u));
        Ok(p)
    }
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let c = self.basis.d1(v)?;
        let axis = self.axis();
        let cq = c.p.xyz() - self.loc.xyz();
        let d1u = d1u_local(self.direction.xyz(), cq);
        let r = rotation(&axis, u);
        let mut p = c.p;
        p.transform(&r);
        Ok(SurfD1 { p, d1u: tr(d1u, &r), d1v: tr(c.d1.xyz(), &r) })
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        let c = self.basis.d2(v)?;
        let axis = self.axis();
        let cq = c.p.xyz() - self.loc.xyz();
        let dir = self.direction.xyz();
        let d1u = d1u_local(dir, cq);
        let d2u = dir.dot(cq) * dir - cq;
        let d2uv = dir.crossed(c.d1.xyz());
        let r = rotation(&axis, u);
        let mut p = c.p;
        p.transform(&r);
        Ok(SurfD2 {
            p,
            d1u: tr(d1u, &r),
            d1v: tr(c.d1.xyz(), &r),
            d2u: tr(d2u, &r),
            d2v: tr(c.d2.xyz(), &r),
            d2uv: tr(d2uv, &r),
        })
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        let c = self.basis.d3(v)?;
        let axis = self.axis();
        let cq = c.p.xyz() - self.loc.xyz();
        let dir = self.direction.xyz();
        let d1u = d1u_local(dir, cq);
        let d2u = dir.dot(cq) * dir - cq;
        let d2uv = dir.crossed(c.d1.xyz());
        let d3u = -d1u;
        let d3uuv = dir.dot(c.d1.xyz()) * dir - c.d1.xyz();
        let d3uvv = dir.crossed(c.d2.xyz());
        let r = rotation(&axis, u);
        let mut p = c.p;
        p.transform(&r);
        Ok(SurfD3 {
            p,
            d1u: tr(d1u, &r),
            d1v: tr(c.d1.xyz(), &r),
            d2u: tr(d2u, &r),
            d2v: tr(c.d2.xyz(), &r),
            d2uv: tr(d2uv, &r),
            d3u: tr(d3u, &r),
            d3v: tr(c.d3.xyz(), &r),
            d3uuv: tr(d3uuv, &r),
            d3uvv: tr(d3uvv, &r),
        })
    }
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        if nu + nv < 1 || nu < 0 || nv < 0 {
            return Err(Error::UndefinedDerivative);
        }
        let c = if nu == 0 {
            self.basis.dn(v, nv)?.xyz()
        } else if nv == 0 {
            self.basis.d0(v)?.xyz() - self.loc.xyz()
        } else {
            self.basis.dn(v, nv)?.xyz()
        };
        // Geom_RevolutionUtils::CalculateDN
        let r = rotation(&self.axis(), u);
        let res = if nu == 0 {
            c
        } else {
            let dir = self.direction.xyz();
            match nu % 4 {
                1 => dir.crossed(c),
                2 => dir.dot(c) * dir - c,
                3 => dir.crossed(c) * (-1.0),
                _ => c - dir.dot(c) * dir,
            }
        };
        Ok(tr(res, &r))
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        (0.0, 2.0 * PI, self.basis.first_parameter(), self.basis.last_parameter())
    }
    fn is_u_closed(&self) -> bool {
        true
    }
    fn is_v_closed(&self) -> bool {
        self.basis.is_closed()
    }
    fn is_u_periodic(&self) -> bool {
        true
    }
    fn is_v_periodic(&self) -> bool {
        self.basis.is_periodic()
    }
    /// The basis curve rotated by U.
    fn u_iso(&self, u: f64) -> Result<Curve> {
        let mut c = (*self.basis).clone();
        c.rotate(&self.axis(), u)?;
        Ok(c)
    }
    /// The parallel circle through C(V).
    fn v_iso(&self, v: f64) -> Result<Curve> {
        let pc = self.basis.d0(v)?;
        let l1 = Lin::new(Ax1::new(self.loc, self.direction));
        let rad = l1.distance(&pc);
        let rep;
        if rad > gp::resolution() {
            let mut p = pc.xyz();
            let mut c = XYZ::default();
            c.set_linear_form_a1_xyz2((p - self.loc.xyz()).dot(self.direction.xyz()), self.direction.xyz(), self.loc.xyz());
            p -= c;
            if p.modulus() > gp::resolution() {
                let d = Dir::from_xyz(p.normalized()?)?;
                rep = Ax2::new(Pnt(c), self.direction, d)?;
            } else {
                rep = Ax2::from_pnt_dir(Pnt(c), self.direction);
            }
        } else {
            rep = Ax2::from_pnt_dir(pc, self.direction);
        }
        Ok(Curve::Circle(Circle::new(rep, rad)?))
    }
    fn continuity(&self) -> Shape {
        self.smooth
    }
    fn is_cnu(&self, _n: i32) -> Result<bool> {
        Ok(true)
    }
    /// Standard_RangeError when N < 0 (compiled out of release OCCT).
    fn is_cnv(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::Range("Geom_SurfaceOfRevolution::IsCNv"));
        }
        self.basis.is_cn(n)
    }
    fn u_reverse(&mut self) {
        self.direction.reverse();
    }
    fn v_reverse(&mut self) {
        Arc::make_mut(&mut self.basis).reverse();
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        2. * PI - u
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        self.basis.reversed_parameter(v)
    }
    fn transform_parameters(&self, _u: &mut f64, v: &mut f64, t: &Trsf) {
        *v = self.basis.transformed_parameter(*v, t);
    }
    fn parametric_transformation(&self, t: &Trsf) -> GTrsf2d {
        let mut t2 = GTrsf2d::new();
        t2.set_affinity(&Ax2d::new(ORIGIN2D, DX2D), self.basis.parametric_transformation(t));
        t2
    }
    /// Moves the axis and the basis; a transformation with a negative determinant also reverses U.
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.loc.transform(t);
        self.direction.transform(t);
        Arc::make_mut(&mut self.basis).transform(t)?;
        if t.scale_factor() * t.h_vectorial_part().determinant() < 0. {
            self.u_reverse();
        }
        Ok(())
    }
}
