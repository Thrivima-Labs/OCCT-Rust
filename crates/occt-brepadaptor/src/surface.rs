//! Adaptor3d_Surface as a closed enum, GeomAdaptor_TransformedSurface, GeomAdaptor_SurfaceOfLinearExtrusion and
//! GeomAdaptor_SurfaceOfRevolution.
//!
//! Port of GeomAdaptor_TransformedSurface.cxx, GeomAdaptor_SurfaceOfLinearExtrusion.cxx,
//! GeomAdaptor_SurfaceOfRevolution.cxx (TKG3d) and the extrusion/revolution branches of GeomAdaptor_Surface's
//! evaluators (Geom_ExtrusionUtils.pxx / Geom_RevolutionUtils.pxx on an Adaptor3d_Curve basis).

use std::cell::OnceCell;
use std::f64::consts::PI;
use std::sync::Arc;

use crate::curve::CurveAdaptor;
use crate::error::{Error, Result};
use occt_geom::{
    BSplineSurface, BezierSurface, ConicalSurface, CurveType, CylindricalSurface, GeomAdaptorSurface,
    HSurface, Plane, Shape, SphericalSurface, SurfD1, SurfD2, SurfD3, Surface, SurfaceType, ToroidalSurface,
};
use occt_gp::{
    elclib, precision, Ax1, Ax3, Cone, Cylinder, Dir, Lin, Pln, Pnt, Sphere, Torus, Trsf, TrsfForm, Vec3, XYZ,
};

// ------------------------------------------------------------------------------------------ transformed

/// GeomAdaptor_TransformedSurface: a GeomAdaptor_Surface evaluated in its own frame, then moved by a transformation
/// (the base of BRepAdaptor_Surface).
#[derive(Clone, Debug, Default)]
pub struct TransformedSurface {
    surf: GeomAdaptorSurface,
    trsf: Trsf,
    transformed: OnceCell<GeomAdaptorSurface>,
}

impl TransformedSurface {
    /// GeomAdaptor_TransformedSurface(S, Trsf).
    pub fn new(s: &HSurface, trsf: &Trsf) -> Result<TransformedSurface> {
        Ok(TransformedSurface { surf: GeomAdaptorSurface::new(s)?, trsf: *trsf, transformed: OnceCell::new() })
    }
    /// GeomAdaptor_TransformedSurface(S, UFirst, ULast, VFirst, VLast, Trsf, TolU, TolV).
    #[allow(clippy::too_many_arguments)]
    pub fn with_bounds(
        s: &HSurface,
        u1: f64,
        u2: f64,
        v1: f64,
        v2: f64,
        trsf: &Trsf,
        tol_u: f64,
        tol_v: f64,
    ) -> Result<TransformedSurface> {
        Ok(TransformedSurface {
            surf: GeomAdaptorSurface::with_bounds(s, u1, u2, v1, v2, tol_u, tol_v)?,
            trsf: *trsf,
            transformed: OnceCell::new(),
        })
    }
    /// Load(S, Trsf).
    pub fn load(&mut self, s: &HSurface, trsf: &Trsf) -> Result<()> {
        self.surf.load(s)?;
        self.trsf = *trsf;
        self.transformed = OnceCell::new();
        Ok(())
    }
    /// Load(S, UFirst, ULast, VFirst, VLast, Trsf, TolU, TolV).
    #[allow(clippy::too_many_arguments)]
    pub fn load_with_bounds(
        &mut self,
        s: &HSurface,
        u1: f64,
        u2: f64,
        v1: f64,
        v2: f64,
        trsf: &Trsf,
        tol_u: f64,
        tol_v: f64,
    ) -> Result<()> {
        self.surf.load_with_bounds(s, u1, u2, v1, v2, tol_u, tol_v)?;
        self.trsf = *trsf;
        self.transformed = OnceCell::new();
        Ok(())
    }
    /// SetTrsf.
    pub fn set_trsf(&mut self, trsf: &Trsf) {
        self.trsf = *trsf;
        self.transformed = OnceCell::new();
    }
    pub fn has_trsf(&self) -> bool {
        self.trsf.form() != TrsfForm::Identity
    }
    pub fn trsf(&self) -> &Trsf {
        &self.trsf
    }
    /// Surface() / AdaptorSurfaceOriginal(): the untransformed adaptor.
    pub fn surface(&self) -> &GeomAdaptorSurface {
        &self.surf
    }
    /// GeomSurface() / GeomSurfaceOriginal().
    pub fn geom_surface(&self) -> Option<&HSurface> {
        self.surf.surface()
    }
    /// GeomSurfaceTransformed().
    pub fn geom_surface_transformed(&self) -> Result<Option<&HSurface>> {
        Ok(self.transformed_adaptor()?.surface())
    }
    /// AdaptorSurfaceTransformed().
    pub fn adaptor_surface_transformed(&self) -> Result<&GeomAdaptorSurface> {
        self.transformed_adaptor()
    }

    /// transformedAdaptor(): the untransformed adaptor when the transformation is the identity, else an adaptor of
    /// the transformed surface built on first use (initTransformedCache).
    fn transformed_adaptor(&self) -> Result<&GeomAdaptorSurface> {
        if self.trsf.form() == TrsfForm::Identity {
            return Ok(&self.surf);
        }
        if let Some(a) = self.transformed.get() {
            return Ok(a);
        }
        let a = self.init_transformed_cache()?;
        Ok(self.transformed.get_or_init(|| a))
    }

    fn init_transformed_cache(&self) -> Result<GeomAdaptorSurface> {
        let Some(s0) = self.surf.surface() else {
            return Ok(GeomAdaptorSurface::default());
        };
        let t = &self.trsf;
        let s: HSurface = match self.surf.get_type() {
            SurfaceType::Plane => Arc::new(Surface::Plane(Plane::from_pln(&self.surf.plane()?.transformed(t)))),
            SurfaceType::Cylinder => {
                Arc::new(Surface::Cylinder(CylindricalSurface::from_cylinder(&self.surf.cylinder()?.transformed(t))))
            }
            SurfaceType::Cone => Arc::new(Surface::Cone(ConicalSurface::from_cone(&self.surf.cone()?.transformed(t)))),
            SurfaceType::Sphere => {
                Arc::new(Surface::Sphere(SphericalSurface::from_sphere(&self.surf.sphere()?.transformed(t))))
            }
            SurfaceType::Torus => Arc::new(Surface::Torus(ToroidalSurface::from_torus(&self.surf.torus()?.transformed(t)))),
            _ => Arc::new(s0.transformed(t)?),
        };
        Ok(GeomAdaptorSurface::with_bounds(
            &s,
            self.surf.first_u_parameter(),
            self.surf.last_u_parameter(),
            self.surf.first_v_parameter(),
            self.surf.last_v_parameter(),
            self.surf.tolerance_u(),
            self.surf.tolerance_v(),
        )?)
    }

    // Delegations to the untransformed adaptor (bounds, continuity, closure, resolutions, type, degrees) and to the
    // transformed one (gp objects, B-spline/Bezier data, swept/offset accessors), as in the OCCT header.
    pub fn first_u_parameter(&self) -> f64 {
        self.surf.first_u_parameter()
    }
    pub fn last_u_parameter(&self) -> f64 {
        self.surf.last_u_parameter()
    }
    pub fn first_v_parameter(&self) -> f64 {
        self.surf.first_v_parameter()
    }
    pub fn last_v_parameter(&self) -> f64 {
        self.surf.last_v_parameter()
    }
    pub fn tolerance_u(&self) -> f64 {
        self.surf.tolerance_u()
    }
    pub fn tolerance_v(&self) -> f64 {
        self.surf.tolerance_v()
    }
    pub fn get_type(&self) -> SurfaceType {
        self.surf.get_type()
    }
    pub fn u_continuity(&self) -> Result<Shape> {
        Ok(self.surf.u_continuity()?)
    }
    pub fn v_continuity(&self) -> Result<Shape> {
        Ok(self.surf.v_continuity()?)
    }
    pub fn nb_u_intervals(&self, s: Shape) -> Result<i32> {
        Ok(self.surf.nb_u_intervals(s)?)
    }
    pub fn nb_v_intervals(&self, s: Shape) -> Result<i32> {
        Ok(self.surf.nb_v_intervals(s)?)
    }
    pub fn u_intervals(&self, s: Shape) -> Result<Vec<f64>> {
        Ok(self.surf.u_intervals(s)?)
    }
    pub fn v_intervals(&self, s: Shape) -> Result<Vec<f64>> {
        Ok(self.surf.v_intervals(s)?)
    }
    /// UTrim / VTrim trim the transformed adaptor (results are plain GeomAdaptor_Surfaces).
    pub fn u_trim(&self, first: f64, last: f64, tol: f64) -> Result<GeomAdaptorSurface> {
        Ok(self.transformed_adaptor()?.u_trim(first, last, tol)?)
    }
    pub fn v_trim(&self, first: f64, last: f64, tol: f64) -> Result<GeomAdaptorSurface> {
        Ok(self.transformed_adaptor()?.v_trim(first, last, tol)?)
    }
    pub fn is_u_closed(&self) -> bool {
        self.surf.is_u_closed()
    }
    pub fn is_v_closed(&self) -> bool {
        self.surf.is_v_closed()
    }
    pub fn is_u_periodic(&self) -> bool {
        self.surf.is_u_periodic()
    }
    pub fn is_v_periodic(&self) -> bool {
        self.surf.is_v_periodic()
    }
    pub fn u_period(&self) -> Result<f64> {
        Ok(self.surf.u_period()?)
    }
    pub fn v_period(&self) -> Result<f64> {
        Ok(self.surf.v_period()?)
    }
    pub fn u_resolution(&self, r3d: f64) -> f64 {
        self.surf.u_resolution(r3d)
    }
    pub fn v_resolution(&self, r3d: f64) -> f64 {
        self.surf.v_resolution(r3d)
    }
    pub fn plane(&self) -> Result<Pln> {
        Ok(self.transformed_adaptor()?.plane()?)
    }
    pub fn cylinder(&self) -> Result<Cylinder> {
        Ok(self.transformed_adaptor()?.cylinder()?)
    }
    pub fn cone(&self) -> Result<Cone> {
        Ok(self.transformed_adaptor()?.cone()?)
    }
    pub fn sphere(&self) -> Result<Sphere> {
        Ok(self.transformed_adaptor()?.sphere()?)
    }
    pub fn torus(&self) -> Result<Torus> {
        Ok(self.transformed_adaptor()?.torus()?)
    }
    pub fn bspline(&self) -> Result<&BSplineSurface> {
        Ok(self.transformed_adaptor()?.bspline()?)
    }
    pub fn bezier(&self) -> Result<&BezierSurface> {
        Ok(self.transformed_adaptor()?.bezier()?)
    }
    pub fn axe_of_revolution(&self) -> Result<Ax1> {
        Ok(self.transformed_adaptor()?.axe_of_revolution()?)
    }
    pub fn direction(&self) -> Result<Dir> {
        Ok(self.transformed_adaptor()?.direction()?)
    }
    pub fn offset_value(&self) -> Result<f64> {
        Ok(self.transformed_adaptor()?.offset_value()?)
    }

    pub fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        let p = self.surf.d0(u, v)?;
        if self.trsf.form() == TrsfForm::Identity {
            return Ok(p);
        }
        Ok(p.transformed(&self.trsf))
    }
    pub fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let mut r = self.surf.d1(u, v)?;
        if self.trsf.form() == TrsfForm::Identity {
            return Ok(r);
        }
        let t = &self.trsf;
        r.p.transform(t);
        r.d1u.transform(t);
        r.d1v.transform(t);
        Ok(r)
    }
    /// The point of [`d1`](Self::d1), to the last bit.
    pub fn d1_point(&self, u: f64, v: f64) -> Result<Pnt> {
        let mut p = self.surf.d1_point(u, v)?;
        if self.trsf.form() != TrsfForm::Identity {
            p.transform(&self.trsf);
        }
        Ok(p)
    }
    pub fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        let mut r = self.surf.d2(u, v)?;
        if self.trsf.form() == TrsfForm::Identity {
            return Ok(r);
        }
        let t = &self.trsf;
        r.p.transform(t);
        r.d1u.transform(t);
        r.d1v.transform(t);
        r.d2u.transform(t);
        r.d2v.transform(t);
        r.d2uv.transform(t);
        Ok(r)
    }
    pub fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        let mut r = self.surf.d3(u, v)?;
        if self.trsf.form() == TrsfForm::Identity {
            return Ok(r);
        }
        let t = &self.trsf;
        r.p.transform(t);
        r.d1u.transform(t);
        r.d1v.transform(t);
        r.d2u.transform(t);
        r.d2v.transform(t);
        r.d2uv.transform(t);
        r.d3u.transform(t);
        r.d3v.transform(t);
        r.d3uuv.transform(t);
        r.d3uvv.transform(t);
        Ok(r)
    }
    pub fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        let r = self.surf.dn(u, v, nu, nv)?;
        if self.trsf.form() == TrsfForm::Identity {
            return Ok(r);
        }
        Ok(r.transformed(&self.trsf))
    }
}

// ------------------------------------------------------------------------------------------ swept utilities

#[inline(always)]
fn zero() -> Vec3 {
    Vec3::new(0.0, 0.0, 0.0)
}

#[inline(always)]
fn rotation(axis: &Ax1, u: f64) -> Trsf {
    let mut t = Trsf::default();
    t.set_rotation(axis, u);
    t
}

#[inline(always)]
fn rotated(v: XYZ, t: &Trsf) -> Vec3 {
    let mut v = Vec3(v);
    v.transform(t);
    v
}

/// Geom_RevolutionUtils's D1U before rotation: Dir ^ CQ, zeroed below Precision::SquareConfusion.
#[inline(always)]
fn rev_d1u(dir: XYZ, cq: XYZ) -> XYZ {
    let d = dir.crossed(cq);
    if d.square_modulus() < precision::square_confusion() {
        XYZ::new(0.0, 0.0, 0.0)
    } else {
        d
    }
}

/// GeomAdaptor_Surface's bound snapping with the default bounds (0) and tolerances (0) the swept adaptors keep:
/// only an exact zero is replaced (by +0).
#[inline(always)]
fn snap0(x: f64) -> f64 {
    if x.abs() <= 0.0 {
        0.0
    } else {
        x
    }
}

// ------------------------------------------------------------------------------------------ extrusion

/// GeomAdaptor_SurfaceOfLinearExtrusion: a basis curve adaptor swept along a direction.
#[derive(Clone, Debug)]
pub struct SurfaceOfLinearExtrusionAdaptor {
    basis: CurveAdaptor,
    direction: Dir,
}

impl SurfaceOfLinearExtrusionAdaptor {
    /// GeomAdaptor_SurfaceOfLinearExtrusion(C, V).
    pub fn new(basis: CurveAdaptor, direction: Dir) -> SurfaceOfLinearExtrusionAdaptor {
        SurfaceOfLinearExtrusionAdaptor { basis, direction }
    }
    pub fn first_u_parameter(&self) -> f64 {
        self.basis.first_parameter()
    }
    pub fn last_u_parameter(&self) -> f64 {
        self.basis.last_parameter()
    }
    pub fn first_v_parameter(&self) -> f64 {
        f64::MIN
    }
    pub fn last_v_parameter(&self) -> f64 {
        f64::MAX
    }
    pub fn direction(&self) -> Dir {
        self.direction
    }
    pub fn basis_curve(&self) -> &CurveAdaptor {
        &self.basis
    }

    /// GetType: Plane or Cylinder when the basis is a suitably placed line or conic.
    pub fn get_type(&self) -> Result<SurfaceType> {
        let ang = precision::angular();
        match self.basis.get_type() {
            CurveType::Line => {
                let d = *self.basis.line()?.direction();
                if !self.direction.is_parallel(&d, ang) {
                    return Ok(SurfaceType::Plane);
                }
            }
            CurveType::Circle => {
                let d = *self.basis.circle()?.axis().direction();
                if self.direction.is_parallel(&d, ang) {
                    return Ok(SurfaceType::Cylinder);
                } else if self.direction.is_normal(&d, ang) {
                    return Ok(SurfaceType::Plane);
                }
            }
            CurveType::Ellipse => {
                let d = *self.basis.ellipse()?.axis().direction();
                if self.direction.is_normal(&d, ang) {
                    return Ok(SurfaceType::Plane);
                }
            }
            CurveType::Parabola => {
                let d = *self.basis.parabola()?.axis().direction();
                if self.direction.is_normal(&d, ang) {
                    return Ok(SurfaceType::Plane);
                }
            }
            CurveType::Hyperbola => {
                let d = *self.basis.hyperbola()?.axis().direction();
                if self.direction.is_normal(&d, ang) {
                    return Ok(SurfaceType::Plane);
                }
            }
            _ => {}
        }
        Ok(SurfaceType::SurfaceOfExtrusion)
    }

    /// Plane(): the plane through the first point where the basis tangent is not along the direction.
    pub fn plane(&self) -> Result<Pln> {
        if self.get_type()? != SurfaceType::Plane {
            return Err(Error::NoSuchObject("GeomAdaptor_SurfaceOfLinearExtrusion::Plane"));
        }
        let mut u_first = self.basis.first_parameter();
        let mut u_last = self.basis.last_parameter();
        if precision::is_negative_infinite(u_first) && precision::is_positive_infinite(u_last) {
            u_first = -100.;
            u_last = 100.;
        } else if precision::is_negative_infinite(u_first) {
            u_first = u_last - 200.;
        } else if precision::is_positive_infinite(u_last) {
            u_last = u_first + 200.;
        }
        let deltau = (u_last - u_first) / 20.;
        let mut p = Pnt::default();
        let mut d1u = Vec3::default();
        let mut new_z = Vec3::default();
        for i in 1..=21 {
            let prm = u_first + (i - 1) as f64 * deltau;
            let r = self.basis.d1(prm)?;
            p = r.p;
            d1u = r.d1;
            new_z = d1u.normalized()?.crossed(&Vec3::from_dir(&self.direction));
            if new_z.magnitude() > 1.0e-12 {
                break;
            }
        }
        let mut ax3 = Ax3::new(p, Dir::from_vec(new_z)?, Dir::from_vec(d1u)?)?;
        if self.direction.dot(ax3.y_direction()) < 0. {
            ax3.y_reverse();
        }
        Ok(Pln::new(ax3))
    }

    /// Cylinder().
    pub fn cylinder(&self) -> Result<Cylinder> {
        if self.get_type()? != SurfaceType::Cylinder {
            return Err(Error::NoSuchObject("GeomAdaptor_SurfaceOfLinearExtrusion::Cylinder"));
        }
        let c = self.basis.circle()?;
        let mut ax3 = Ax3::from_ax2(c.position());
        if self.direction.dot(c.axis().direction()) < 0. {
            ax3.z_reverse();
        }
        Ok(Cylinder::new(ax3, c.radius())?)
    }

    pub fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        let c = self.basis.d0(u)?;
        Ok(Pnt(c.xyz() + v * self.direction.xyz()))
    }
    pub fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let (u, v) = (snap0(u), snap0(v));
        let c = self.basis.d1(u)?;
        let d = self.direction.xyz();
        Ok(SurfD1 { p: Pnt(c.p.xyz() + v * d), d1u: c.d1, d1v: Vec3(d) })
    }
    pub fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        let (u, v) = (snap0(u), snap0(v));
        let c = self.basis.d2(u)?;
        let d = self.direction.xyz();
        Ok(SurfD2 { p: Pnt(c.p.xyz() + v * d), d1u: c.d1, d1v: Vec3(d), d2u: c.d2, d2v: zero(), d2uv: zero() })
    }
    pub fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        let (u, v) = (snap0(u), snap0(v));
        let c = self.basis.d3(u)?;
        let d = self.direction.xyz();
        Ok(SurfD3 {
            p: Pnt(c.p.xyz() + v * d),
            d1u: c.d1,
            d1v: Vec3(d),
            d2u: c.d2,
            d2v: zero(),
            d2uv: zero(),
            d3u: c.d3,
            d3v: zero(),
            d3uuv: zero(),
            d3uvv: zero(),
        })
    }
    pub fn dn(&self, u: f64, _v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        let u = snap0(u);
        Ok(if nv == 0 {
            self.basis.dn(u, nu)?
        } else if nu == 0 && nv == 1 {
            Vec3(self.direction.xyz())
        } else {
            zero()
        })
    }
}

// ------------------------------------------------------------------------------------------ revolution

/// GeomAdaptor_SurfaceOfRevolution: a basis curve adaptor revolved about an axis.
#[derive(Clone, Debug)]
pub struct SurfaceOfRevolutionAdaptor {
    basis: CurveAdaptor,
    axis: Ax1,
    axe_rev: Ax3,
}

impl SurfaceOfRevolutionAdaptor {
    /// GeomAdaptor_SurfaceOfRevolution(C, V): Load(C) then Load(V), which builds the reference frame myAxeRev.
    pub fn new(basis: CurveAdaptor, axis: &Ax1) -> Result<SurfaceOfRevolutionAdaptor> {
        let mut s = SurfaceOfRevolutionAdaptor { basis, axis: *axis, axe_rev: Ax3::default() };
        s.load_axis(axis)?;
        Ok(s)
    }

    /// Load(gp_Ax1).
    fn load_axis(&mut self, v: &Ax1) -> Result<()> {
        self.axis = *v;
        let mut o = *self.axis.location();
        let mut oz = *self.axis.direction();
        let mut yrev = false;
        if self.basis.get_type() == CurveType::Line && self.basis.line()?.direction().dot(&oz) < 0. {
            yrev = true;
            oz.reverse();
        }
        let p;
        let q;
        if self.basis.get_type() == CurveType::Circle {
            p = *self.basis.circle()?.location();
            q = p;
        } else {
            let first = self.basis.first_parameter();
            p = self.d0(0., 0.)?;
            if self.get_type()? == SurfaceType::Cone {
                if Lin::new(self.axis).distance(&p) <= precision::confusion() {
                    q = elclib::line_value(1., self.basis.line()?.position());
                } else {
                    q = p;
                }
            } else if precision::is_infinite(first) {
                q = p;
            } else {
                q = self.d0(0., first)?;
            }
        }
        let dz = *self.axis.direction();
        let op = Vec3::from_points(&o, &p);
        o.set_xyz(o.xyz() + (op.dot(&Vec3::from_dir(&dz))) * dz.xyz());
        let ox = if Lin::new(self.axis).distance(&q) > precision::confusion() {
            Dir::from_xyz(q.xyz() - o.xyz())?
        } else {
            let first = self.basis.first_parameter();
            let last = self.basis.last_parameter();
            let mut ratio = 1;
            let mut pp;
            loop {
                pp = self.basis.d0(first + (last - first) / ratio as f64)?;
                let dist = Lin::new(self.axis).distance(&pp);
                ratio += 1;
                if !(dist < precision::confusion() && ratio < 100) {
                    break;
                }
            }
            if ratio >= 100 {
                return Err(Error::Construction("Adaptor3d_SurfaceOfRevolution : Axe and meridian are confused"));
            }
            // (Oz ^ gp_Vec(PP - O)) ^ Oz: gp_Dir ^ gp_Dir, the vector made a gp_Dir first, each cross normalised.
            oz.crossed(&Dir::from_xyz(pp.xyz() - o.xyz())?)?.crossed(&oz)?
        };
        self.axe_rev = Ax3::new(o, oz, ox)?;
        if yrev {
            self.axe_rev.y_reverse();
        } else if self.basis.get_type() == CurveType::Circle {
            let dc = *self.basis.circle()?.axis().direction();
            if ox.crossed(&oz)?.dot(&dc) < 0. {
                self.axe_rev.z_reverse();
            }
        }
        Ok(())
    }

    pub fn axe_of_revolution(&self) -> Ax1 {
        self.axis
    }
    /// Axis(): the reference frame myAxeRev.
    pub fn axis(&self) -> &Ax3 {
        &self.axe_rev
    }
    pub fn basis_curve(&self) -> &CurveAdaptor {
        &self.basis
    }
    pub fn first_u_parameter(&self) -> f64 {
        0.
    }
    pub fn last_u_parameter(&self) -> f64 {
        2. * PI
    }
    pub fn first_v_parameter(&self) -> f64 {
        self.basis.first_parameter()
    }
    pub fn last_v_parameter(&self) -> f64 {
        self.basis.last_parameter()
    }

    /// GetType: Cylinder, Plane, Cone, Sphere or Torus when the meridian is a suitably placed line or circle.
    pub fn get_type(&self) -> Result<SurfaceType> {
        let tol_conf = precision::confusion();
        let tol_ang = precision::angular();
        let tol_cone_semi_ang = precision::confusion();
        match self.basis.get_type() {
            CurveType::Line => {
                let axe = *self.basis.line()?.position();
                if self.axis.is_parallel(&axe, tol_ang) {
                    let p = self.d0(0., 0.)?;
                    let r = Vec3::from_points(self.axe_rev.location(), &p).dot(&Vec3::from_dir(self.axe_rev.x_direction()));
                    if r > tol_conf {
                        return Ok(SurfaceType::Cylinder);
                    }
                } else if self.axis.is_normal(&axe, tol_ang) {
                    return Ok(SurfaceType::Plane);
                } else {
                    let uf = self.basis.first_parameter();
                    let ul = self.basis.last_parameter();
                    let istrim = !precision::is_infinite(uf) && !precision::is_infinite(ul);
                    if istrim {
                        let pf = self.basis.d0(uf)?;
                        let pl = self.basis.d0(ul)?;
                        let len = pf.distance(&pl);
                        let vlin = Vec3::from_points(&pf, &pl);
                        let vaxe = Vec3::from_dir(self.axis.direction());
                        let projlen = vaxe.dot(&vlin).abs();
                        if (len - projlen) <= tol_conf {
                            let p = self.d0(0., 0.)?;
                            let r = Vec3::from_points(self.axe_rev.location(), &p)
                                .dot(&Vec3::from_dir(self.axe_rev.x_direction()));
                            if r > tol_conf {
                                return Ok(SurfaceType::Cylinder);
                            }
                        } else if projlen <= tol_conf {
                            return Ok(SurfaceType::Plane);
                        }
                    }
                    let v = Vec3::from_points(self.axis.location(), self.basis.line()?.location());
                    let w = Vec3::from_dir(axe.direction());
                    let axis_dir = Vec3::from_dir(self.axis.direction());
                    let proj = w.dot(&axis_dir).abs();
                    if v.dot_cross(&axis_dir, &w).abs() <= tol_conf
                        && (proj >= tol_cone_semi_ang && proj <= 1. - tol_cone_semi_ang)
                    {
                        return Ok(SurfaceType::Cone);
                    }
                }
            }
            CurveType::Circle => {
                let a_lin = Lin::new(self.axis);
                let c = self.basis.circle()?;
                let a_lc = *c.location();
                let a_r = c.radius();
                if !c.position().is_coplanar_ax1(&self.axis, tol_conf, tol_ang) {
                    return Ok(SurfaceType::SurfaceOfRevolution);
                } else if a_lin.distance(&a_lc) <= tol_conf {
                    return Ok(SurfaceType::Sphere);
                } else {
                    let major_radius = a_lin.distance(&a_lc);
                    if major_radius > a_r {
                        return Ok(SurfaceType::Torus);
                    }
                }
            }
            _ => {}
        }
        Ok(SurfaceType::SurfaceOfRevolution)
    }

    pub fn plane(&self) -> Result<Pln> {
        if self.get_type()? != SurfaceType::Plane {
            return Err(Error::NoSuchObject("GeomAdaptor_SurfaceOfRevolution:Plane"));
        }
        let mut axe = self.axe_rev;
        let a_pon_curve = self.d0(0., 0.)?;
        let a_dot = (a_pon_curve.xyz() - self.axis.location().xyz()).dot(self.axis.direction().xyz());
        let p = Pnt(self.axis.location().xyz() + a_dot * self.axis.direction().xyz());
        axe.set_location(p);
        if axe.x_direction().dot(self.basis.line()?.direction()) >= -precision::confusion() {
            axe.x_reverse();
        }
        Ok(Pln::new(axe))
    }
    pub fn cylinder(&self) -> Result<Cylinder> {
        if self.get_type()? != SurfaceType::Cylinder {
            return Err(Error::NoSuchObject("GeomAdaptor_SurfaceOfRevolution::Cylinder"));
        }
        let p = self.d0(0., 0.)?;
        let r = Vec3::from_points(self.axe_rev.location(), &p).dot(&Vec3::from_dir(self.axe_rev.x_direction()));
        Ok(Cylinder::new(self.axe_rev, r)?)
    }
    pub fn cone(&self) -> Result<Cone> {
        if self.get_type()? != SurfaceType::Cone {
            return Err(Error::NoSuchObject("GeomAdaptor_SurfaceOfRevolution:Cone"));
        }
        let axe = self.axe_rev;
        let ldir = *self.basis.line()?.direction();
        let mut angle = axe.direction().angle(&ldir);
        let p0 = self.d0(0., 0.)?;
        let r = axe.location().distance(&p0);
        if r >= precision::confusion() {
            let o = *axe.location();
            let mut op0 = Vec3::from_points(&o, &p0);
            let mut t = op0.dot(&Vec3::from_dir(axe.x_direction()));
            t /= ldir.dot(axe.x_direction());
            op0 += Vec3::from_dir(&ldir) * (-t);
            if op0.dot(&Vec3::from_dir(axe.direction())) > 0. {
                angle = -angle;
            }
        }
        Ok(Cone::new(axe, angle, r)?)
    }
    pub fn sphere(&self) -> Result<Sphere> {
        if self.get_type()? != SurfaceType::Sphere {
            return Err(Error::NoSuchObject("GeomAdaptor_SurfaceOfRevolution:Sphere"));
        }
        let c = self.basis.circle()?;
        let mut axe = self.axe_rev;
        axe.set_location(*c.location());
        Ok(Sphere::new(axe, c.radius())?)
    }
    pub fn torus(&self) -> Result<Torus> {
        if self.get_type()? != SurfaceType::Torus {
            return Err(Error::NoSuchObject("GeomAdaptor_SurfaceOfRevolution:Torus"));
        }
        let c = self.basis.circle()?;
        let major_radius = Lin::new(self.axis).distance(c.location());
        Ok(Torus::new(self.axe_rev, major_radius, c.radius())?)
    }

    pub fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        let mut p = self.basis.d0(v)?;
        p.transform(&rotation(&self.axis, u));
        Ok(p)
    }
    pub fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let (u, v) = (snap0(u), snap0(v));
        let axis = &self.axis;
        let c = self.basis.d1(v)?;
        let cq = c.p.xyz() - axis.location().xyz();
        let d1u = rev_d1u(axis.direction().xyz(), cq);
        let r = rotation(axis, u);
        let mut p = c.p;
        p.transform(&r);
        Ok(SurfD1 { p, d1u: rotated(d1u, &r), d1v: rotated(c.d1.xyz(), &r) })
    }
    pub fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        let (u, v) = (snap0(u), snap0(v));
        let axis = &self.axis;
        let c = self.basis.d2(v)?;
        let cq = c.p.xyz() - axis.location().xyz();
        let dir = axis.direction().xyz();
        let d1u = rev_d1u(dir, cq);
        let d2u = dir.dot(cq) * dir - cq;
        let d2uv = dir.crossed(c.d1.xyz());
        let r = rotation(axis, u);
        let mut p = c.p;
        p.transform(&r);
        Ok(SurfD2 {
            p,
            d1u: rotated(d1u, &r),
            d1v: rotated(c.d1.xyz(), &r),
            d2u: rotated(d2u, &r),
            d2v: rotated(c.d2.xyz(), &r),
            d2uv: rotated(d2uv, &r),
        })
    }
    pub fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        let (u, v) = (snap0(u), snap0(v));
        let axis = &self.axis;
        let c = self.basis.d3(v)?;
        let cq = c.p.xyz() - axis.location().xyz();
        let dir = axis.direction().xyz();
        let d1u = rev_d1u(dir, cq);
        let d2u = dir.dot(cq) * dir - cq;
        let d2uv = dir.crossed(c.d1.xyz());
        let d3u = -d1u;
        let d3uuv = dir.dot(c.d1.xyz()) * dir - c.d1.xyz();
        let d3uvv = dir.crossed(c.d2.xyz());
        let r = rotation(axis, u);
        let mut p = c.p;
        p.transform(&r);
        Ok(SurfD3 {
            p,
            d1u: rotated(d1u, &r),
            d1v: rotated(c.d1.xyz(), &r),
            d2u: rotated(d2u, &r),
            d2v: rotated(c.d2.xyz(), &r),
            d2uv: rotated(d2uv, &r),
            d3u: rotated(d3u, &r),
            d3v: rotated(c.d3.xyz(), &r),
            d3uuv: rotated(d3uuv, &r),
            d3uvv: rotated(d3uvv, &r),
        })
    }
    pub fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        let (u, v) = (snap0(u), snap0(v));
        let axis = &self.axis;
        let c = if nu == 0 {
            self.basis.dn(v, nv)?.xyz()
        } else if nv == 0 {
            self.basis.d0(v)?.xyz() - axis.location().xyz()
        } else {
            self.basis.dn(v, nv)?.xyz()
        };
        let r = rotation(axis, u);
        let res = if nu == 0 {
            c
        } else {
            let dir = axis.direction().xyz();
            match nu % 4 {
                1 => dir.crossed(c),
                2 => dir.dot(c) * dir - c,
                3 => dir.crossed(c) * (-1.0),
                _ => c - dir.dot(c) * dir,
            }
        };
        Ok(rotated(res, &r))
    }
}

// ------------------------------------------------------------------------------------------ the enum

/// An Adaptor3d_Surface.
#[derive(Clone, Debug)]
pub enum SurfaceAdaptor {
    /// GeomAdaptor_Surface.
    Geom(GeomAdaptorSurface),
    /// GeomAdaptor_TransformedSurface (and BRepAdaptor_Surface, which is one).
    Transformed(Box<TransformedSurface>),
    /// GeomAdaptor_SurfaceOfLinearExtrusion.
    Extrusion(Box<SurfaceOfLinearExtrusionAdaptor>),
    /// GeomAdaptor_SurfaceOfRevolution.
    Revolution(Box<SurfaceOfRevolutionAdaptor>),
}

impl From<GeomAdaptorSurface> for SurfaceAdaptor {
    fn from(s: GeomAdaptorSurface) -> Self {
        SurfaceAdaptor::Geom(s)
    }
}
impl From<TransformedSurface> for SurfaceAdaptor {
    fn from(s: TransformedSurface) -> Self {
        SurfaceAdaptor::Transformed(Box::new(s))
    }
}

const NSO_EXT: Error = Error::NoSuchObject("GeomAdaptor_SurfaceOfLinearExtrusion");
const NSO_REV: Error = Error::NoSuchObject("GeomAdaptor_SurfaceOfRevolution");

impl SurfaceAdaptor {
    pub fn first_u_parameter(&self) -> f64 {
        match self {
            SurfaceAdaptor::Geom(s) => s.first_u_parameter(),
            SurfaceAdaptor::Transformed(s) => s.surf.first_u_parameter(),
            SurfaceAdaptor::Extrusion(s) => s.first_u_parameter(),
            SurfaceAdaptor::Revolution(s) => s.first_u_parameter(),
        }
    }
    pub fn last_u_parameter(&self) -> f64 {
        match self {
            SurfaceAdaptor::Geom(s) => s.last_u_parameter(),
            SurfaceAdaptor::Transformed(s) => s.surf.last_u_parameter(),
            SurfaceAdaptor::Extrusion(s) => s.last_u_parameter(),
            SurfaceAdaptor::Revolution(s) => s.last_u_parameter(),
        }
    }
    pub fn first_v_parameter(&self) -> f64 {
        match self {
            SurfaceAdaptor::Geom(s) => s.first_v_parameter(),
            SurfaceAdaptor::Transformed(s) => s.surf.first_v_parameter(),
            SurfaceAdaptor::Extrusion(s) => s.first_v_parameter(),
            SurfaceAdaptor::Revolution(s) => s.first_v_parameter(),
        }
    }
    pub fn last_v_parameter(&self) -> f64 {
        match self {
            SurfaceAdaptor::Geom(s) => s.last_v_parameter(),
            SurfaceAdaptor::Transformed(s) => s.surf.last_v_parameter(),
            SurfaceAdaptor::Extrusion(s) => s.last_v_parameter(),
            SurfaceAdaptor::Revolution(s) => s.last_v_parameter(),
        }
    }
    pub fn u_continuity(&self) -> Result<Shape> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.u_continuity()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.u_continuity()?),
            SurfaceAdaptor::Extrusion(s) => s.basis.continuity(),
            SurfaceAdaptor::Revolution(_) => Ok(Shape::CN),
        }
    }
    pub fn v_continuity(&self) -> Result<Shape> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.v_continuity()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.v_continuity()?),
            SurfaceAdaptor::Extrusion(_) => Ok(Shape::CN),
            SurfaceAdaptor::Revolution(s) => s.basis.continuity(),
        }
    }
    pub fn nb_u_intervals(&self, sh: Shape) -> Result<i32> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.nb_u_intervals(sh)?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.nb_u_intervals(sh)?),
            SurfaceAdaptor::Extrusion(s) => s.basis.nb_intervals(sh),
            SurfaceAdaptor::Revolution(_) => Ok(1),
        }
    }
    pub fn nb_v_intervals(&self, sh: Shape) -> Result<i32> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.nb_v_intervals(sh)?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.nb_v_intervals(sh)?),
            SurfaceAdaptor::Extrusion(_) => Ok(1),
            SurfaceAdaptor::Revolution(s) => s.basis.nb_intervals(sh),
        }
    }
    pub fn u_intervals(&self, sh: Shape) -> Result<Vec<f64>> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.u_intervals(sh)?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.u_intervals(sh)?),
            SurfaceAdaptor::Extrusion(s) => s.basis.intervals(sh),
            SurfaceAdaptor::Revolution(_) => Ok(vec![0., 2. * PI]),
        }
    }
    pub fn v_intervals(&self, sh: Shape) -> Result<Vec<f64>> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.v_intervals(sh)?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.v_intervals(sh)?),
            SurfaceAdaptor::Extrusion(s) => Ok(vec![s.first_v_parameter(), s.last_v_parameter()]),
            SurfaceAdaptor::Revolution(s) => s.basis.intervals(sh),
        }
    }
    /// UTrim. A transformed surface trims its transformed adaptor (the result is a plain GeomAdaptor_Surface).
    pub fn u_trim(&self, first: f64, last: f64, tol: f64) -> Result<SurfaceAdaptor> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(SurfaceAdaptor::Geom(s.u_trim(first, last, tol)?)),
            SurfaceAdaptor::Transformed(s) => Ok(SurfaceAdaptor::Geom(s.transformed_adaptor()?.u_trim(first, last, tol)?)),
            SurfaceAdaptor::Extrusion(s) => Ok(SurfaceAdaptor::Extrusion(Box::new(SurfaceOfLinearExtrusionAdaptor::new(
                s.basis.clone(),
                s.direction,
            )))),
            SurfaceAdaptor::Revolution(s) => {
                // Standard_OutOfRange_Raise_if: compiled out in release OCCT.
                Ok(SurfaceAdaptor::Revolution(Box::new(SurfaceOfRevolutionAdaptor::new(s.basis.clone(), &s.axis)?)))
            }
        }
    }
    /// VTrim. The extrusion adaptor trims its basis curve here (OCCT's VTrim/UTrim are swapped for extrusions).
    pub fn v_trim(&self, first: f64, last: f64, tol: f64) -> Result<SurfaceAdaptor> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(SurfaceAdaptor::Geom(s.v_trim(first, last, tol)?)),
            SurfaceAdaptor::Transformed(s) => Ok(SurfaceAdaptor::Geom(s.transformed_adaptor()?.v_trim(first, last, tol)?)),
            SurfaceAdaptor::Extrusion(s) => Ok(SurfaceAdaptor::Extrusion(Box::new(SurfaceOfLinearExtrusionAdaptor::new(
                s.basis.trim(first, last, tol)?,
                s.direction,
            )))),
            SurfaceAdaptor::Revolution(s) => Ok(SurfaceAdaptor::Revolution(Box::new(SurfaceOfRevolutionAdaptor::new(
                s.basis.trim(first, last, tol)?,
                &s.axis,
            )?))),
        }
    }
    pub fn is_u_closed(&self) -> Result<bool> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.is_u_closed()),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.is_u_closed()),
            SurfaceAdaptor::Extrusion(s) => s.basis.is_closed(),
            SurfaceAdaptor::Revolution(_) => Ok(true),
        }
    }
    pub fn is_v_closed(&self) -> Result<bool> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.is_v_closed()),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.is_v_closed()),
            SurfaceAdaptor::Extrusion(_) => Ok(false),
            SurfaceAdaptor::Revolution(s) => s.basis.is_closed(),
        }
    }
    pub fn is_u_periodic(&self) -> Result<bool> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.is_u_periodic()),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.is_u_periodic()),
            SurfaceAdaptor::Extrusion(s) => s.basis.is_periodic(),
            SurfaceAdaptor::Revolution(_) => Ok(true),
        }
    }
    pub fn is_v_periodic(&self) -> Result<bool> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.is_v_periodic()),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.is_v_periodic()),
            SurfaceAdaptor::Extrusion(_) => Ok(false),
            SurfaceAdaptor::Revolution(s) => s.basis.is_periodic(),
        }
    }
    pub fn u_period(&self) -> Result<f64> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.u_period()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.u_period()?),
            SurfaceAdaptor::Extrusion(s) => s.basis.period(),
            SurfaceAdaptor::Revolution(_) => Ok(2. * PI),
        }
    }
    pub fn v_period(&self) -> Result<f64> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.v_period()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.v_period()?),
            SurfaceAdaptor::Extrusion(_) => Err(Error::Domain("GeomAdaptor_SurfaceOfLinearExtrusion::VPeriod")),
            SurfaceAdaptor::Revolution(s) => s.basis.period(),
        }
    }
    pub fn u_resolution(&self, r3d: f64) -> Result<f64> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.u_resolution(r3d)),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.u_resolution(r3d)),
            SurfaceAdaptor::Extrusion(s) => s.basis.resolution(r3d),
            SurfaceAdaptor::Revolution(_) => Ok(precision::parametric(r3d)),
        }
    }
    pub fn v_resolution(&self, r3d: f64) -> Result<f64> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.v_resolution(r3d)),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.v_resolution(r3d)),
            SurfaceAdaptor::Extrusion(_) => Ok(r3d),
            SurfaceAdaptor::Revolution(s) => s.basis.resolution(r3d),
        }
    }
    pub fn get_type(&self) -> Result<SurfaceType> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.get_type()),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.get_type()),
            SurfaceAdaptor::Extrusion(s) => s.get_type(),
            SurfaceAdaptor::Revolution(s) => s.get_type(),
        }
    }
    /// The type GeomAdaptor_Surface's evaluators switch on (mySurfaceType): SurfaceOfExtrusion/Revolution for the
    /// swept adaptors whatever GetType() recognises.
    pub fn eval_type(&self) -> SurfaceType {
        match self {
            SurfaceAdaptor::Geom(s) => s.get_type(),
            SurfaceAdaptor::Transformed(s) => s.surf.get_type(),
            SurfaceAdaptor::Extrusion(_) => SurfaceType::SurfaceOfExtrusion,
            SurfaceAdaptor::Revolution(_) => SurfaceType::SurfaceOfRevolution,
        }
    }
    pub fn plane(&self) -> Result<Pln> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.plane()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.transformed_adaptor()?.plane()?),
            SurfaceAdaptor::Extrusion(s) => s.plane(),
            SurfaceAdaptor::Revolution(s) => s.plane(),
        }
    }
    pub fn cylinder(&self) -> Result<Cylinder> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.cylinder()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.transformed_adaptor()?.cylinder()?),
            SurfaceAdaptor::Extrusion(s) => s.cylinder(),
            SurfaceAdaptor::Revolution(s) => s.cylinder(),
        }
    }
    pub fn cone(&self) -> Result<Cone> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.cone()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.transformed_adaptor()?.cone()?),
            SurfaceAdaptor::Extrusion(_) => Err(NSO_EXT),
            SurfaceAdaptor::Revolution(s) => s.cone(),
        }
    }
    pub fn sphere(&self) -> Result<Sphere> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.sphere()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.transformed_adaptor()?.sphere()?),
            SurfaceAdaptor::Extrusion(_) => Err(NSO_EXT),
            SurfaceAdaptor::Revolution(s) => s.sphere(),
        }
    }
    pub fn torus(&self) -> Result<Torus> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.torus()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.transformed_adaptor()?.torus()?),
            SurfaceAdaptor::Extrusion(_) => Err(NSO_EXT),
            SurfaceAdaptor::Revolution(s) => s.torus(),
        }
    }
    pub fn u_degree(&self) -> Result<i32> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.u_degree()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.u_degree()?),
            SurfaceAdaptor::Extrusion(s) => s.basis.degree(),
            SurfaceAdaptor::Revolution(_) => Err(NSO_REV),
        }
    }
    pub fn v_degree(&self) -> Result<i32> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.v_degree()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.v_degree()?),
            SurfaceAdaptor::Extrusion(_) => Err(NSO_EXT),
            SurfaceAdaptor::Revolution(s) => s.basis.degree(),
        }
    }
    pub fn nb_u_poles(&self) -> Result<i32> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.nb_u_poles()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.nb_u_poles()?),
            SurfaceAdaptor::Extrusion(s) => s.basis.nb_poles(),
            SurfaceAdaptor::Revolution(_) => Err(NSO_REV),
        }
    }
    pub fn nb_v_poles(&self) -> Result<i32> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.nb_v_poles()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.nb_v_poles()?),
            SurfaceAdaptor::Extrusion(_) => Err(NSO_EXT),
            SurfaceAdaptor::Revolution(s) => s.basis.nb_poles(),
        }
    }
    pub fn is_u_rational(&self) -> Result<bool> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.is_u_rational()),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.is_u_rational()),
            SurfaceAdaptor::Extrusion(_) => Err(NSO_EXT),
            SurfaceAdaptor::Revolution(_) => Err(NSO_REV),
        }
    }
    pub fn is_v_rational(&self) -> Result<bool> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.is_v_rational()),
            SurfaceAdaptor::Transformed(s) => Ok(s.surf.is_v_rational()),
            SurfaceAdaptor::Extrusion(_) => Err(NSO_EXT),
            SurfaceAdaptor::Revolution(_) => Err(NSO_REV),
        }
    }
    pub fn bezier(&self) -> Result<&BezierSurface> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.bezier()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.transformed_adaptor()?.bezier()?),
            SurfaceAdaptor::Extrusion(_) => Err(NSO_EXT),
            SurfaceAdaptor::Revolution(_) => Err(NSO_REV),
        }
    }
    pub fn bspline(&self) -> Result<&BSplineSurface> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.bspline()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.transformed_adaptor()?.bspline()?),
            SurfaceAdaptor::Extrusion(_) => Err(NSO_EXT),
            SurfaceAdaptor::Revolution(_) => Err(NSO_REV),
        }
    }
    pub fn axe_of_revolution(&self) -> Result<Ax1> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.axe_of_revolution()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.transformed_adaptor()?.axe_of_revolution()?),
            SurfaceAdaptor::Extrusion(_) => Err(NSO_EXT),
            SurfaceAdaptor::Revolution(s) => Ok(s.axis),
        }
    }
    pub fn direction(&self) -> Result<Dir> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.direction()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.transformed_adaptor()?.direction()?),
            SurfaceAdaptor::Extrusion(s) => Ok(s.direction),
            SurfaceAdaptor::Revolution(_) => Err(Error::NoSuchObject("Adaptor3d_Surface::Direction")),
        }
    }
    pub fn basis_curve(&self) -> Result<CurveAdaptor> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(CurveAdaptor::Geom(s.basis_curve()?)),
            SurfaceAdaptor::Transformed(s) => Ok(CurveAdaptor::Geom(s.transformed_adaptor()?.basis_curve()?)),
            SurfaceAdaptor::Extrusion(s) => Ok(s.basis.clone()),
            SurfaceAdaptor::Revolution(s) => Ok(s.basis.clone()),
        }
    }
    pub fn basis_surface(&self) -> Result<SurfaceAdaptor> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(SurfaceAdaptor::Geom(s.basis_surface()?)),
            SurfaceAdaptor::Transformed(s) => Ok(SurfaceAdaptor::Geom(s.transformed_adaptor()?.basis_surface()?)),
            _ => Err(Error::NoSuchObject("Adaptor3d_Surface::BasisSurface")),
        }
    }
    pub fn offset_value(&self) -> Result<f64> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.offset_value()?),
            SurfaceAdaptor::Transformed(s) => Ok(s.transformed_adaptor()?.offset_value()?),
            _ => Err(Error::NoSuchObject("Adaptor3d_Surface::OffsetValue")),
        }
    }

    #[inline]
    pub fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.d0(u, v)?),
            SurfaceAdaptor::Transformed(s) => s.d0(u, v),
            SurfaceAdaptor::Extrusion(s) => s.d0(u, v),
            SurfaceAdaptor::Revolution(s) => s.d0(u, v),
        }
    }
    #[inline]
    pub fn value(&self, u: f64, v: f64) -> Result<Pnt> {
        self.d0(u, v)
    }
    #[inline]
    pub fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.d1(u, v)?),
            SurfaceAdaptor::Transformed(s) => s.d1(u, v),
            SurfaceAdaptor::Extrusion(s) => s.d1(u, v),
            SurfaceAdaptor::Revolution(s) => s.d1(u, v),
        }
    }
    /// The point of [`d1`](Self::d1), to the last bit. Cheaper when the tangents are not needed.
    #[inline]
    pub fn d1_point(&self, u: f64, v: f64) -> Result<Pnt> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.d1_point(u, v)?),
            SurfaceAdaptor::Transformed(s) => s.d1_point(u, v),
            SurfaceAdaptor::Extrusion(s) => Ok(s.d1(u, v)?.p),
            SurfaceAdaptor::Revolution(s) => Ok(s.d1(u, v)?.p),
        }
    }
    #[inline]
    pub fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.d2(u, v)?),
            SurfaceAdaptor::Transformed(s) => s.d2(u, v),
            SurfaceAdaptor::Extrusion(s) => s.d2(u, v),
            SurfaceAdaptor::Revolution(s) => s.d2(u, v),
        }
    }
    #[inline]
    pub fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.d3(u, v)?),
            SurfaceAdaptor::Transformed(s) => s.d3(u, v),
            SurfaceAdaptor::Extrusion(s) => s.d3(u, v),
            SurfaceAdaptor::Revolution(s) => s.d3(u, v),
        }
    }
    pub fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        match self {
            SurfaceAdaptor::Geom(s) => Ok(s.dn(u, v, nu, nv)?),
            SurfaceAdaptor::Transformed(s) => s.dn(u, v, nu, nv),
            SurfaceAdaptor::Extrusion(s) => s.dn(u, v, nu, nv),
            SurfaceAdaptor::Revolution(s) => s.dn(u, v, nu, nv),
        }
    }
}

