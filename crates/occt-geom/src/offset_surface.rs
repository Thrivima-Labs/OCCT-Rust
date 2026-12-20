//! Geom_OffsetSurface (Geom_OffsetSurface.cxx, Geom_OffsetSurfaceUtils.pxx; CSLib normals in a private module).
//!
//! P(U, V) = S(U, V) + Offset * N(U, V). As in OCCT 8, setting the basis or the offset stores the equivalent
//! surface ([`OffsetSurface::surface`]: a plane, cylinder, cone, sphere or torus, or the basis when the offset is
//! 0) as the evaluation representation, and evaluation, iso curves and TransformParameters go through it.
//! Reverse and Transform clear it (OCCT does not recompute it), so a transformed copy evaluates through the
//! generic offset formulas.
//!
//! Not ported: the Geom_OsculatingSurface branch (B-spline/Bezier bases with a degenerate boundary; the generic
//! singular-point handling is used instead) and the AdvApprox approximation of UIso/VIso when there is no
//! equivalent surface and the basis is not an extrusion (those return Error::NotImplemented).

mod cslib;
pub(crate) mod eval;

use std::sync::Arc;

use occt_gp::{gp, precision, sin_cos, GTrsf2d, Pnt, Trsf, Vec3};

use crate::{
    Curve, Error, GeomCurve, GeomSurface, Result, Shape, SurfD1, SurfD2, SurfD3, Surface,
};
use crate::{ConicalSurface, CylindricalSurface, RectangularTrimmedSurface, SphericalSurface, ToroidalSurface};

/// Geom_OffsetSurface.
#[derive(Clone, Debug)]
pub struct OffsetSurface {
    basis: Arc<Surface>,
    offset_value: f64,
    basis_continuity: Shape,
    /// The Full evaluation representation (GeomEval_RepSurfaceDesc::Full), when set.
    rep: Option<Arc<Surface>>,
    /// OCCT would build a Geom_OsculatingSurface with a degenerate boundary (B-spline/Bezier basis): singular
    /// points then go through it, which is not ported (evaluation there returns Error::NotImplemented).
    osculating: bool,
}

/// Geom_OsculatingSurface::isQPunctual: the iso at `param` has |D1| <= tol_max at 11 samples (TolMin = 0).
fn is_q_punctual(s: &Surface, param: f64, iso_v: bool, tol_min: f64, tol_max: f64) -> Result<bool> {
    let (u1, u2, v1, v2) = s.bounds();
    let mut along = true;
    let mut d1_norm_max: f64 = 0.;
    if iso_v {
        let step = (u2 - u1) / 10.;
        let mut t = u1;
        while t <= u2 {
            let d = s.d1(t, param)?;
            d1_norm_max = d1_norm_max.max(d.d1u.magnitude());
            t += step;
        }
    } else {
        let step = (v2 - v1) / 10.;
        let mut t = v1;
        while t <= v2 {
            let d = s.d1(param, t)?;
            d1_norm_max = d1_norm_max.max(d.d1v.magnitude());
            t += step;
        }
    }
    if d1_norm_max > tol_max || d1_norm_max < tol_min {
        along = false;
    }
    Ok(along)
}

/// Whether Geom_OsculatingSurface::Init finds a degenerate boundary to build osculating surfaces along.
fn has_osculating_boundary(s: &Surface) -> Result<bool> {
    if !matches!(s, Surface::BSpline(_) | Surface::Bezier(_)) {
        return Ok(false);
    }
    let tol = precision::confusion();
    let (u1, u2, v1, v2) = s.bounds();
    let a0 = is_q_punctual(s, v1, true, 0., tol)?;
    let a1 = is_q_punctual(s, v2, true, 0., tol)?;
    let a2 = is_q_punctual(s, u1, false, 0., tol)?;
    let a3 = is_q_punctual(s, u2, false, 0., tol)?;
    let along_u = a0 || a1;
    let along_v = a2 || a3;
    Ok((along_u || along_v) && !(along_u && along_v))
}

/// MyAngularToleranceForG1 = Precision::Angular().
const ANGULAR_TOLERANCE_FOR_G1: f64 = precision::angular();

fn is_elementary(s: &Surface) -> bool {
    matches!(s, Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_))
}

impl OffsetSurface {
    /// Geom_OffsetSurface(S, Offset, isNotCheckC0 = false).
    pub fn new(s: Arc<Surface>, offset: f64, is_not_check_c0: bool) -> Result<OffsetSurface> {
        let mut o = OffsetSurface {
            basis: s.clone(),
            offset_value: offset,
            basis_continuity: Shape::C0,
            rep: None,
            osculating: false,
        };
        o.set_basis_surface(s, is_not_check_c0)?;
        Ok(o)
    }

    /// Geom_OffsetSurface::SetBasisSurface: unwraps trimmed and offset bases (offsets add up), checks the
    /// continuity (Standard_ConstructionError "Offset with no C1 Surface" for a C0 basis that is not G1), and
    /// stores the equivalent surface.
    pub fn set_basis_surface(&mut self, s: Arc<Surface>, is_not_check_c0: bool) -> Result<()> {
        self.rep = None;
        let (uf, ul, vf, vl) = s.bounds();
        let mut checking = s;
        let mut is_trimmed = false;
        loop {
            if let Surface::RectangularTrimmed(t) = &*checking {
                checking = t.basis_surface().clone();
                is_trimmed = true;
            }
            if let Surface::Offset(o) = &*checking {
                self.offset_value += o.offset_value;
                checking = o.basis.clone();
            }
            if !matches!(&*checking, Surface::RectangularTrimmed(_) | Surface::Offset(_)) {
                break;
            }
        }
        self.basis_continuity = checking.continuity();
        let mut is_c0 = !is_not_check_c0 && self.basis_continuity == Shape::C0;
        if is_c0 {
            let mut curve: Option<Arc<Curve>> = match &*checking {
                Surface::Revolution(r) => Some(r.basis_curve().clone()),
                Surface::LinearExtrusion(e) => Some(e.basis_curve().clone()),
                _ => None,
            };
            if let Some(c) = &mut curve {
                loop {
                    let next = match &**c {
                        Curve::Trimmed(t) => t.basis_curve().clone(),
                        Curve::Offset(o) => o.basis_curve().clone(),
                        _ => break,
                    };
                    *c = next;
                }
            }
            let u_iso_par = (uf + ul) / 2.0;
            let v_iso_par = (vf + vl) / 2.0;
            let curv1: Arc<Curve> = match curve {
                Some(c) => c,
                None => Arc::new(checking.u_iso(u_iso_par)?),
            };
            let curv2 = checking.v_iso(v_iso_par)?;
            let is_ug1 = match &*curv1 {
                Curve::BSpline(bc) => bc.is_g1(vf, vl, ANGULAR_TOLERANCE_FOR_G1)?,
                _ => true,
            };
            let is_vg1 = match &curv2 {
                Curve::BSpline(bc) => bc.is_g1(uf, ul, ANGULAR_TOLERANCE_FOR_G1)?,
                _ => true,
            };
            if is_ug1 && is_vg1 {
                self.basis_continuity = Shape::G1;
                is_c0 = false;
            }
            if is_c0 {
                return Err(Error::Construction("Offset with no C1 Surface"));
            }
        }
        let checking_for_osc = checking.clone();
        self.basis = if is_trimmed {
            Arc::new(Surface::RectangularTrimmed(RectangularTrimmedSurface::with_bounds(checking, uf, ul, vf, vl)?))
        } else {
            checking
        };
        self.rep = self.surface()?.map(Arc::new);
        self.osculating = has_osculating_boundary(&checking_for_osc)?;
        Ok(())
    }

    /// Geom_OffsetSurface::SetOffsetValue.
    pub fn set_offset_value(&mut self, d: f64) -> Result<()> {
        self.rep = None;
        self.offset_value = d;
        self.rep = self.surface()?.map(Arc::new);
        Ok(())
    }

    pub fn basis_surface(&self) -> &Arc<Surface> {
        &self.basis
    }
    pub fn offset(&self) -> f64 {
        self.offset_value
    }
    /// Geom_OffsetSurface::GetBasisSurfContinuity.
    pub fn basis_surface_continuity(&self) -> Shape {
        self.basis_continuity
    }
    /// The equivalent surface currently used for evaluation (OCCT's Full EvalRepresentation), if any.
    pub fn eval_representation(&self) -> Option<&Arc<Surface>> {
        self.rep.as_ref()
    }

    /// Geom_OffsetSurface::Surface: the equivalent elementary surface (trimmed like the basis), the basis itself
    /// when the offset is 0, or None when there is none (other basis types, or a radius that collapses).
    pub fn surface(&self) -> Result<Option<Surface>> {
        if self.offset_value == 0.0 {
            return Ok(Some((*self.basis).clone()));
        }
        let tol = precision::confusion();
        let off = self.offset_value;
        let (base, trim) = match &*self.basis {
            Surface::RectangularTrimmed(t) => (&**t.basis_surface(), Some(t.bounds())),
            b => (b, None),
        };
        let result: Option<Surface> = match base {
            Surface::Plane(p) => {
                let mut t = Vec3::from_dir(p.position().direction());
                t.multiply(off);
                let mut q = *p;
                q.translate(&t)?;
                Some(Surface::Plane(q))
            }
            Surface::Cylinder(c) => {
                let mut axis = *c.position();
                let sign = if axis.direct() { 1.0 } else { -1.0 };
                let radius = c.radius() + sign * off;
                if radius >= tol {
                    Some(CylindricalSurface::new(axis, radius)?.into())
                } else if radius <= -tol {
                    axis.x_reverse();
                    Some(CylindricalSurface::new(axis, -radius)?.into())
                } else {
                    None
                }
            }
            Surface::Cone(c) => {
                let mut axis = *c.position();
                let sign = if axis.direct() { 1.0 } else { -1.0 };
                let alpha = c.semi_angle();
                // OCCT's binary computes std::cos/std::sin of the same angle with one sincos call.
                let (s, co) = sin_cos(alpha);
                let radius = c.ref_radius() + sign * off * co;
                if radius >= 0. {
                    let mut z = Vec3::from_dir(axis.direction());
                    z.multiply(-sign * off * s);
                    axis.translate(&z);
                    Some(ConicalSurface::new(axis, alpha, radius)?.into())
                } else {
                    None
                }
            }
            Surface::Sphere(sp) => {
                let mut axis = *sp.position();
                let sign = if axis.direct() { 1.0 } else { -1.0 };
                let radius = sp.radius() + sign * off;
                if radius >= tol {
                    Some(SphericalSurface::new(axis, radius)?.into())
                } else if radius <= -tol {
                    axis.x_reverse();
                    axis.z_reverse();
                    Some(SphericalSurface::new(axis, -radius)?.into())
                } else {
                    None
                }
            }
            Surface::Torus(to) => {
                let major = to.major_radius();
                let mut axis = *to.position();
                let sign = if axis.direct() { 1.0 } else { -1.0 };
                let minor = to.minor_radius() + sign * off;
                if minor >= tol && minor <= major {
                    Some(ToroidalSurface::new(axis, major, minor)?.into())
                } else if minor <= -tol && -minor <= major {
                    axis.x_reverse();
                    Some(ToroidalSurface::new(axis, major, -minor)?.into())
                } else {
                    None
                }
            }
            _ => None,
        };
        Ok(match (trim, result) {
            (Some((u1, u2, v1, v2)), Some(r)) => {
                Some(Surface::RectangularTrimmed(RectangularTrimmedSurface::with_bounds(r, u1, u2, v1, v2)?))
            }
            (_, r) => r,
        })
    }

    /// True when OCCT would hold an osculating surface for a degenerate boundary of the basis (its evaluation at
    /// singular points is not ported and returns Error::NotImplemented).
    pub fn has_osculating_surface(&self) -> bool {
        self.osculating
    }
}

impl GeomSurface for OffsetSurface {
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        if let Some(r) = &self.rep {
            return r.d0(u, v);
        }
        eval::evaluate_d0(u, v, &self.basis, self.offset_value, self.osculating)?.ok_or(Error::UndefinedValue)
    }
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        if let Some(r) = &self.rep {
            return r.d1(u, v);
        }
        eval::evaluate_d1(u, v, &self.basis, self.offset_value, self.osculating)?.ok_or(Error::UndefinedDerivative)
    }
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        if let Some(r) = &self.rep {
            return r.d2(u, v);
        }
        eval::evaluate_d2(u, v, &self.basis, self.offset_value, self.osculating)?.ok_or(Error::UndefinedDerivative)
    }
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        if let Some(r) = &self.rep {
            return r.d3(u, v);
        }
        eval::evaluate_d3(u, v, &self.basis, self.offset_value, self.osculating)?.ok_or(Error::UndefinedDerivative)
    }
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        if nu + nv < 1 || nu < 0 || nv < 0 {
            return Err(Error::UndefinedDerivative);
        }
        if let Some(r) = &self.rep {
            return r.dn(u, v, nu, nv);
        }
        eval::evaluate_dn(u, v, nu, nv, &self.basis, self.offset_value, self.osculating)?.ok_or(Error::UndefinedDerivative)
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        self.basis.bounds()
    }
    fn is_u_closed(&self) -> bool {
        match &*self.basis {
            Surface::RectangularTrimmed(st) => match &**st.basis_surface() {
                s if is_elementary(s) => self.basis.is_u_closed(),
                Surface::LinearExtrusion(e) => {
                    if matches!(&**e.basis_curve(), Curve::Circle(_) | Curve::Ellipse(_)) {
                        self.basis.is_u_closed()
                    } else {
                        false
                    }
                }
                Surface::Revolution(_) => self.basis.is_u_closed(),
                _ => false,
            },
            s if is_elementary(s) => self.basis.is_u_closed(),
            Surface::LinearExtrusion(e) => matches!(&**e.basis_curve(), Curve::Circle(_) | Curve::Ellipse(_)),
            Surface::Revolution(_) => true,
            _ => false,
        }
    }
    fn is_v_closed(&self) -> bool {
        match &*self.basis {
            Surface::RectangularTrimmed(st) if is_elementary(st.basis_surface()) => self.basis.is_v_closed(),
            Surface::RectangularTrimmed(_) => false,
            s if is_elementary(s) => self.basis.is_v_closed(),
            _ => false,
        }
    }
    fn is_u_periodic(&self) -> bool {
        self.basis.is_u_periodic()
    }
    fn is_v_periodic(&self) -> bool {
        self.basis.is_v_periodic()
    }
    fn u_period(&self) -> Result<f64> {
        self.basis.u_period()
    }
    fn v_period(&self) -> Result<f64> {
        self.basis.v_period()
    }
    /// Through the equivalent surface; for an extrusion basis, its line translated along the offset normal at
    /// (U, 0); otherwise OCCT approximates the iso by a B-spline (AdvApprox, not ported: Error::NotImplemented).
    fn u_iso(&self, uu: f64) -> Result<Curve> {
        if let Some(r) = &self.rep {
            return r.u_iso(uu);
        }
        // OCCT first wraps the basis in a GeomAdaptor_Surface, whose GeomAdaptor_Curve of a swept basis curve
        // raises Standard_ConstructionError when that curve's range is inverted (First > Last).
        let (u1, u2, v1, v2) = self.basis.bounds();
        let base = match &*self.basis {
            Surface::RectangularTrimmed(t) => &**t.basis_surface(),
            b => b,
        };
        match base {
            Surface::LinearExtrusion(_) if u1 > u2 => return Err(Error::Construction("GeomAdaptor_Curve")),
            Surface::Revolution(_) if v1 > v2 => return Err(Error::Construction("GeomAdaptor_Curve")),
            _ => {}
        }
        let is_extrusion = matches!(base, Surface::LinearExtrusion(_));
        if is_extrusion {
            let mut l = self.basis.u_iso(uu)?;
            let d = self.basis.d1(uu, 0.)?;
            let mut dir = d.d1u.crossed(&d.d1v);
            if dir.square_magnitude() < gp::resolution() {
                return Ok(l);
            }
            dir.normalize()?;
            dir.multiply(self.offset_value);
            l.translate(&dir)?;
            return Ok(l);
        }
        Err(Error::NotImplemented("Geom_OffsetSurface::UIso (AdvApprox approximation)"))
    }
    fn v_iso(&self, vv: f64) -> Result<Curve> {
        if let Some(r) = &self.rep {
            return r.v_iso(vv);
        }
        Err(Error::NotImplemented("Geom_OffsetSurface::VIso (AdvApprox approximation)"))
    }
    fn continuity(&self) -> Shape {
        match self.basis_continuity {
            Shape::C2 => Shape::C1,
            Shape::C3 => Shape::C2,
            Shape::CN => Shape::CN,
            _ => Shape::C0,
        }
    }
    /// Standard_RangeError when N < 0 (compiled out of release OCCT).
    fn is_cnu(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::Range("Geom_OffsetSurface::IsCNu"));
        }
        self.basis.is_cnu(n + 1)
    }
    fn is_cnv(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::Range("Geom_OffsetSurface::IsCNv"));
        }
        self.basis.is_cnv(n + 1)
    }
    fn u_reverse(&mut self) {
        self.rep = None;
        Arc::make_mut(&mut self.basis).u_reverse();
        self.offset_value = -self.offset_value;
    }
    fn v_reverse(&mut self) {
        self.rep = None;
        Arc::make_mut(&mut self.basis).v_reverse();
        self.offset_value = -self.offset_value;
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        self.basis.u_reversed_parameter(u)
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        self.basis.v_reversed_parameter(v)
    }
    /// The basis's TransformParameters, then (OCCT 8 quirk) the equivalent surface's as well when it is set.
    fn transform_parameters(&self, u: &mut f64, v: &mut f64, t: &Trsf) {
        self.basis.transform_parameters(u, v, t);
        if let Some(r) = &self.rep {
            r.transform_parameters(u, v, t);
        }
    }
    fn parametric_transformation(&self, t: &Trsf) -> GTrsf2d {
        self.basis.parametric_transformation(t)
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        self.rep = None;
        Arc::make_mut(&mut self.basis).transform(t)?;
        self.offset_value *= t.scale_factor();
        Ok(())
    }
}
