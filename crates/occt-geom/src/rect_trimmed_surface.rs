//! Geom_RectangularTrimmedSurface (Geom_RectangularTrimmedSurface.cxx).

use std::sync::Arc;

use occt_gp::{elclib, precision, GTrsf2d, Pnt, Trsf, Vec3};

use crate::util::remainder;
use crate::{
    Curve, Error, GeomSurface, OffsetSurface, Result, Shape, SurfD1, SurfD2, SurfD3, Surface, TrimmedCurve,
};

/// Geom_RectangularTrimmedSurface: a basis surface limited in U and/or V. Evaluation is the basis surface's.
#[derive(Clone, Debug)]
pub struct RectangularTrimmedSurface {
    basis: Arc<Surface>,
    utrim1: f64,
    vtrim1: f64,
    utrim2: f64,
    vtrim2: f64,
    isutrimmed: bool,
    isvtrimmed: bool,
}

/// OCCT's "kill trimmed basis" step: a trimmed basis is replaced by its own basis.
fn untrimmed(s: Arc<Surface>) -> (Arc<Surface>, Option<RectangularTrimmedSurface>) {
    match &*s {
        Surface::RectangularTrimmed(t) => (t.basis.clone(), Some(t.clone())),
        _ => (s, None),
    }
}

impl RectangularTrimmedSurface {
    /// Geom_RectangularTrimmedSurface(S, U1, U2, V1, V2, USense = true, VSense = true).
    pub fn new(s: Arc<Surface>, u1: f64, u2: f64, v1: f64, v2: f64, usense: bool, vsense: bool) -> Result<Self> {
        let (mut basis, _) = untrimmed(s);
        // An offset basis is rebuilt as the offset of the trimmed basis of the offset.
        if let Surface::Offset(o) = &*basis {
            let s2 = RectangularTrimmedSurface::new(o.basis_surface().clone(), u1, u2, v1, v2, usense, vsense)?;
            basis = Arc::new(Surface::Offset(OffsetSurface::new(Arc::new(Surface::RectangularTrimmed(s2)), o.offset(), true)?));
        }
        let mut r = RectangularTrimmedSurface {
            basis,
            utrim1: u1,
            vtrim1: v1,
            utrim2: u2,
            vtrim2: v2,
            isutrimmed: true,
            isvtrimmed: true,
        };
        r.set_trim_uv(u1, u2, v1, v2, true, true, usense, vsense)?;
        Ok(r)
    }

    /// Geom_RectangularTrimmedSurface(S, U1, U2, V1, V2) with both senses true.
    pub fn with_bounds(s: impl Into<Arc<Surface>>, u1: f64, u2: f64, v1: f64, v2: f64) -> Result<Self> {
        Self::new(s.into(), u1, u2, v1, v2, true, true)
    }

    /// Geom_RectangularTrimmedSurface(S, Param1, Param2, UTrim, Sense): trimmed in one direction.
    pub fn new_one_direction(s: Arc<Surface>, param1: f64, param2: f64, utrim: bool, sense: bool) -> Result<Self> {
        let (mut basis, t) = untrimmed(s);
        if let Surface::Offset(o) = &*basis {
            let s2 = RectangularTrimmedSurface::new_one_direction(o.basis_surface().clone(), param1, param2, utrim, sense)?;
            basis = Arc::new(Surface::Offset(OffsetSurface::new(Arc::new(Surface::RectangularTrimmed(s2)), o.offset(), true)?));
        }
        let mut r = RectangularTrimmedSurface {
            basis,
            utrim1: 0.0,
            vtrim1: 0.0,
            utrim2: 0.0,
            vtrim2: 0.0,
            isutrimmed: false,
            isvtrimmed: false,
        };
        if let Some(t) = t {
            if utrim && t.isvtrimmed {
                r.set_trim(param1, param2, t.vtrim1, t.vtrim2, sense, true)?;
                return Ok(r);
            } else if !utrim && t.isutrimmed {
                r.set_trim(t.utrim1, t.utrim2, param1, param2, true, sense)?;
                return Ok(r);
            }
        }
        r.set_trim_one(param1, param2, utrim, sense)?;
        Ok(r)
    }

    /// Geom_RectangularTrimmedSurface::SetTrim(U1, U2, V1, V2, USense, VSense).
    pub fn set_trim(&mut self, u1: f64, u2: f64, v1: f64, v2: f64, usense: bool, vsense: bool) -> Result<()> {
        self.set_trim_uv(u1, u2, v1, v2, true, true, usense, vsense)
    }

    /// Geom_RectangularTrimmedSurface::SetTrim(Param1, Param2, UTrim, Sense).
    pub fn set_trim_one(&mut self, param1: f64, param2: f64, utrim: bool, sense: bool) -> Result<()> {
        if utrim {
            if self.isvtrimmed {
                self.set_trim_uv(param1, param2, self.vtrim1, self.vtrim2, true, true, sense, true)
            } else {
                self.set_trim_uv(param1, param2, 0., 0., true, false, sense, true)
            }
        } else if self.isutrimmed {
            self.set_trim_uv(self.utrim1, self.utrim2, param1, param2, true, true, true, sense)
        } else {
            self.set_trim_uv(0., 0., param1, param2, false, true, true, sense)
        }
    }

    /// The private 8-argument SetTrim.
    #[allow(clippy::too_many_arguments)]
    fn set_trim_uv(
        &mut self,
        u1: f64,
        u2: f64,
        v1: f64,
        v2: f64,
        utrim: bool,
        vtrim: bool,
        usense: bool,
        vsense: bool,
    ) -> Result<()> {
        let mut usame = true;
        let mut vsame = true;
        let (udeb, ufin, vdeb, vfin) = self.basis.bounds();
        self.isutrimmed = utrim;
        if !utrim {
            self.utrim1 = udeb;
            self.utrim2 = ufin;
        } else {
            if u1 == u2 {
                return Err(Error::Construction("Geom_RectangularTrimmedSurface::U1==U2"));
            }
            if self.basis.is_u_periodic() {
                usame = usense;
                let preci = ((u2 - u1).abs() / 2.0).min(precision::p_confusion());
                (self.utrim1, self.utrim2) = elclib::adjust_periodic(udeb, ufin, preci, u1, u2);
            } else {
                if u1 < u2 {
                    usame = usense;
                    self.utrim1 = u1;
                    self.utrim2 = u2;
                } else {
                    usame = !usense;
                    self.utrim1 = u2;
                    self.utrim2 = u1;
                }
                if (udeb - self.utrim1 > precision::p_confusion()) || (self.utrim2 - ufin > precision::p_confusion()) {
                    return Err(Error::Construction("Geom_RectangularTrimmedSurface::U parameters out of range"));
                }
            }
        }
        self.isvtrimmed = vtrim;
        if !vtrim {
            self.vtrim1 = vdeb;
            self.vtrim2 = vfin;
        } else {
            if v1 == v2 {
                return Err(Error::Construction("Geom_RectangularTrimmedSurface::V1==V2"));
            }
            if self.basis.is_v_periodic() {
                vsame = vsense;
                let preci = ((v2 - v1).abs() / 2.0).min(precision::p_confusion());
                (self.vtrim1, self.vtrim2) = elclib::adjust_periodic(vdeb, vfin, preci, v1, v2);
            } else {
                if v1 < v2 {
                    vsame = vsense;
                    self.vtrim1 = v1;
                    self.vtrim2 = v2;
                } else {
                    vsame = !vsense;
                    self.vtrim1 = v2;
                    self.vtrim2 = v1;
                }
                if (vdeb - self.vtrim1 > precision::p_confusion()) || (self.vtrim2 - vfin > precision::p_confusion()) {
                    return Err(Error::Construction("Geom_RectangularTrimmedSurface::V parameters out of range"));
                }
            }
        }
        if !usame {
            self.u_reverse();
        }
        if !vsame {
            self.v_reverse();
        }
        Ok(())
    }

    /// Geom_RectangularTrimmedSurface::BasisSurface.
    pub fn basis_surface(&self) -> &Arc<Surface> {
        &self.basis
    }
    pub fn is_u_trimmed(&self) -> bool {
        self.isutrimmed
    }
    pub fn is_v_trimmed(&self) -> bool {
        self.isvtrimmed
    }

    fn whole_periods(len: f64, period: f64) -> bool {
        len > precision::p_confusion() && remainder(len, period).abs() <= precision::p_confusion()
    }
}

impl GeomSurface for RectangularTrimmedSurface {
    #[inline]
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        self.basis.d0(u, v)
    }
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        self.basis.d1(u, v)
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        self.basis.d2(u, v)
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        self.basis.d3(u, v)
    }
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        if nu + nv < 1 || nu < 0 || nv < 0 {
            return Err(Error::UndefinedDerivative);
        }
        self.basis.dn(u, v, nu, nv)
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        (self.utrim1, self.utrim2, self.vtrim1, self.vtrim2)
    }
    fn is_u_closed(&self) -> bool {
        if !self.isutrimmed {
            return self.basis.is_u_closed();
        }
        if self.basis.is_u_periodic() {
            let period = self.basis.u_period().unwrap_or(0.0);
            if Self::whole_periods(self.utrim2 - self.utrim1, period) {
                return true;
            }
        }
        false
    }
    fn is_v_closed(&self) -> bool {
        if !self.isvtrimmed {
            return self.basis.is_v_closed();
        }
        if self.basis.is_v_periodic() {
            let period = self.basis.v_period().unwrap_or(0.0);
            if Self::whole_periods(self.vtrim2 - self.vtrim1, period) {
                return true;
            }
        }
        false
    }
    fn is_u_periodic(&self) -> bool {
        if !self.basis.is_u_periodic() {
            return false;
        }
        if !self.isutrimmed {
            return true;
        }
        Self::whole_periods(self.utrim2 - self.utrim1, self.basis.u_period().unwrap_or(0.0))
    }
    fn is_v_periodic(&self) -> bool {
        if !self.basis.is_v_periodic() {
            return false;
        }
        if !self.isvtrimmed {
            return true;
        }
        Self::whole_periods(self.vtrim2 - self.vtrim1, self.basis.v_period().unwrap_or(0.0))
    }
    /// Geom_RectangularTrimmedSurface::UPeriod: the basis surface's.
    fn u_period(&self) -> Result<f64> {
        self.basis.u_period()
    }
    fn v_period(&self) -> Result<f64> {
        self.basis.v_period()
    }
    /// The basis U iso, trimmed to [vtrim1, vtrim2] when V is trimmed.
    fn u_iso(&self, u: f64) -> Result<Curve> {
        let c = self.basis.u_iso(u)?;
        if self.isvtrimmed {
            Ok(Curve::Trimmed(TrimmedCurve::new(Arc::new(c), self.vtrim1, self.vtrim2, true, true)?))
        } else {
            Ok(c)
        }
    }
    fn v_iso(&self, v: f64) -> Result<Curve> {
        let c = self.basis.v_iso(v)?;
        if self.isutrimmed {
            Ok(Curve::Trimmed(TrimmedCurve::new(Arc::new(c), self.utrim1, self.utrim2, true, true)?))
        } else {
            Ok(c)
        }
    }
    fn continuity(&self) -> Shape {
        self.basis.continuity()
    }
    fn is_cnu(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::Range("Geom_RectangularTrimmedSurface::IsCNu"));
        }
        self.basis.is_cnu(n)
    }
    fn is_cnv(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::Range("Geom_RectangularTrimmedSurface::IsCNv"));
        }
        self.basis.is_cnv(n)
    }
    fn u_reverse(&mut self) {
        let u1 = self.basis.u_reversed_parameter(self.utrim2);
        let u2 = self.basis.u_reversed_parameter(self.utrim1);
        Arc::make_mut(&mut self.basis).u_reverse();
        let _ = self.set_trim_uv(u1, u2, self.vtrim1, self.vtrim2, self.isutrimmed, self.isvtrimmed, true, true);
    }
    fn v_reverse(&mut self) {
        let v1 = self.basis.v_reversed_parameter(self.vtrim2);
        let v2 = self.basis.v_reversed_parameter(self.vtrim1);
        Arc::make_mut(&mut self.basis).v_reverse();
        let _ = self.set_trim_uv(self.utrim1, self.utrim2, v1, v2, self.isutrimmed, self.isvtrimmed, true, true);
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        self.basis.u_reversed_parameter(u)
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        self.basis.v_reversed_parameter(v)
    }
    fn transform_parameters(&self, u: &mut f64, v: &mut f64, t: &Trsf) {
        self.basis.transform_parameters(u, v, t)
    }
    fn parametric_transformation(&self, t: &Trsf) -> GTrsf2d {
        self.basis.parametric_transformation(t)
    }
    /// Transforms the basis and maps the trim parameters through its TransformParameters (no SetTrim).
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        Arc::make_mut(&mut self.basis).transform(t)?;
        let (mut u1, mut v1, mut u2, mut v2) = (self.utrim1, self.vtrim1, self.utrim2, self.vtrim2);
        self.basis.transform_parameters(&mut u1, &mut v1, t);
        self.basis.transform_parameters(&mut u2, &mut v2, t);
        (self.utrim1, self.vtrim1, self.utrim2, self.vtrim2) = (u1, v1, u2, v2);
        Ok(())
    }
}
