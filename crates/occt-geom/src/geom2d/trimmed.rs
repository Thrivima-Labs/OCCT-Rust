//! Geom2d_TrimmedCurve2d (Geom2d_TrimmedCurve2d.cxx).

use std::sync::Arc;

use occt_gp::{elclib, precision, Pnt2d, Trsf2d, Vec2d};

use crate::util::remainder;
use crate::geom2d::{Curve2d, GeomCurve2d};
use crate::{Curve2dD1, Curve2dD2, Curve2dD3, Error, Result, Shape};

/// Geom2d_TrimmedCurve2d: a basis curve limited to `[u1, u2]`. Evaluation is the basis curve's (OCCT 8 does not check
/// the parameter against the trim).
#[derive(Clone, Debug)]
pub struct TrimmedCurve2d {
    basis: Arc<Curve2d>,
    u_trim1: f64,
    u_trim2: f64,
}

impl TrimmedCurve2d {
    /// Geom2d_TrimmedCurve2d(C, U1, U2, Sense = true, theAdjustPeriodic = true).
    ///
    /// A trimmed basis is replaced by its own basis (OCCT "kills trimmed basis curves"). OCCT copies the basis
    /// (`C->Copy()`); here the basis is shared immutably and copied on write.
    pub fn new(c: Arc<Curve2d>, u1: f64, u2: f64, sense: bool, adjust_periodic: bool) -> Result<TrimmedCurve2d> {
        let basis = match &*c {
            Curve2d::Trimmed(t) => t.basis.clone(),
            _ => c,
        };
        let mut tc = TrimmedCurve2d { basis, u_trim1: u1, u_trim2: u2 };
        tc.set_trim(u1, u2, sense, adjust_periodic)?;
        Ok(tc)
    }

    /// Like [`TrimmedCurve2d::new`] with OCCT's defaults (`Sense = true`, `theAdjustPeriodic = true`).
    pub fn with_defaults(c: impl Into<Arc<Curve2d>>, u1: f64, u2: f64) -> Result<TrimmedCurve2d> {
        Self::new(c.into(), u1, u2, true, true)
    }

    /// Geom2d_TrimmedCurve::SetTrim.
    pub fn set_trim(&mut self, u1: f64, u2: f64, sense: bool, adjust_periodic: bool) -> Result<()> {
        let same_sense;
        if !u1.is_finite() || !u2.is_finite() {
            return Err(Error::Construction("Geom2d_TrimmedCurve::non-finite parameters"));
        }
        if u1 == u2 {
            return Err(Error::Construction("Geom2d_TrimmedCurve::U1 == U2"));
        }
        let udeb = self.basis.first_parameter();
        let ufin = self.basis.last_parameter();
        if self.basis.is_periodic() {
            same_sense = sense;
            self.u_trim1 = u1;
            self.u_trim2 = u2;
            if adjust_periodic {
                let preci = ((self.u_trim2 - self.u_trim1).abs() / 2.0).min(precision::p_confusion());
                (self.u_trim1, self.u_trim2) = elclib::adjust_periodic(udeb, ufin, preci, self.u_trim1, self.u_trim2);
            }
        } else {
            if u1 < u2 {
                same_sense = sense;
                self.u_trim1 = u1;
                self.u_trim2 = u2;
            } else {
                same_sense = !sense;
                self.u_trim1 = u2;
                self.u_trim2 = u1;
            }
            if (udeb - self.u_trim1 > precision::p_confusion()) || (self.u_trim2 - ufin > precision::p_confusion()) {
                return Err(Error::Construction("Geom2d_TrimmedCurve::parameters out of range"));
            }
        }
        if !same_sense {
            self.reverse();
        }
        Ok(())
    }

    /// Geom2d_TrimmedCurve::BasisCurve.
    pub fn basis_curve(&self) -> &Arc<Curve2d> {
        &self.basis
    }
    /// Geom2d_TrimmedCurve::StartPoint.
    pub fn start_point(&self) -> Result<Pnt2d> {
        self.basis.d0(self.u_trim1)
    }
    /// Geom2d_TrimmedCurve::EndPoint.
    pub fn end_point(&self) -> Result<Pnt2d> {
        self.basis.d0(self.u_trim2)
    }

    fn full_period(&self) -> bool {
        if self.basis.is_periodic() {
            let period = self.basis.period().unwrap_or(0.0);
            let length = self.u_trim2 - self.u_trim1;
            if length > precision::p_confusion() && remainder(length, period).abs() <= precision::p_confusion() {
                return true;
            }
        }
        false
    }
}

impl GeomCurve2d for TrimmedCurve2d {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt2d> {
        self.basis.d0(u)
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<Curve2dD1> {
        self.basis.d1(u)
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<Curve2dD2> {
        self.basis.d2(u)
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<Curve2dD3> {
        self.basis.d3(u)
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec2d> {
        self.basis.dn(u, n)
    }
    fn first_parameter(&self) -> f64 {
        self.u_trim1
    }
    fn last_parameter(&self) -> f64 {
        self.u_trim2
    }
    /// Closed when it spans whole periods of a periodic basis, or when its ends meet within
    /// Precision::Computational (squared distance).
    fn is_closed(&self) -> bool {
        if self.full_period() {
            return true;
        }
        match (self.start_point(), self.end_point()) {
            (Ok(a), Ok(b)) => a.square_distance(&b) <= precision::computational(),
            _ => false,
        }
    }
    fn is_periodic(&self) -> bool {
        self.full_period()
    }
    /// Geom2d_TrimmedCurve::Period: the basis curve's period.
    fn period(&self) -> Result<f64> {
        self.basis.period()
    }
    fn continuity(&self) -> Shape {
        self.basis.continuity()
    }
    /// Standard_RangeError when N < 0 (compiled out of release OCCT).
    fn is_cn(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::Range("Geom2d_TrimmedCurve::IsCN"));
        }
        self.basis.is_cn(n)
    }
    fn reversed_parameter(&self, u: f64) -> f64 {
        self.basis.reversed_parameter(u)
    }
    fn transformed_parameter(&self, u: f64, t: &Trsf2d) -> f64 {
        self.basis.transformed_parameter(u, t)
    }
    fn parametric_transformation(&self, t: &Trsf2d) -> f64 {
        self.basis.parametric_transformation(t)
    }
    fn reverse(&mut self) {
        let u1 = self.basis.reversed_parameter(self.u_trim2);
        let u2 = self.basis.reversed_parameter(self.u_trim1);
        Arc::make_mut(&mut self.basis).reverse();
        // SetTrim(U1, U2, true, false) on reversed parameters of a valid trim cannot fail.
        let _ = self.set_trim(u1, u2, true, false);
    }
    fn transform(&mut self, t: &Trsf2d) -> Result<()> {
        Arc::make_mut(&mut self.basis).transform(t)?;
        let u1 = self.basis.transformed_parameter(self.u_trim1, t);
        let u2 = self.basis.transformed_parameter(self.u_trim2, t);
        self.set_trim(u1, u2, true, false)
    }
}
