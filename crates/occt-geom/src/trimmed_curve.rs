//! Geom_TrimmedCurve (Geom_TrimmedCurve.cxx).

use std::sync::Arc;

use occt_gp::{elclib, precision, Pnt, Trsf, Vec3};

use crate::util::remainder;
use crate::{Curve, CurveD1, CurveD2, CurveD3, Error, GeomCurve, Result, Shape};

/// Geom_TrimmedCurve: a basis curve limited to `[u1, u2]`. Evaluation is the basis curve's (OCCT 8 does not check
/// the parameter against the trim).
#[derive(Clone, Debug)]
pub struct TrimmedCurve {
    basis: Arc<Curve>,
    u_trim1: f64,
    u_trim2: f64,
}

impl TrimmedCurve {
    /// Geom_TrimmedCurve(C, U1, U2, Sense = true, theAdjustPeriodic = true).
    ///
    /// A trimmed basis is replaced by its own basis (OCCT "kills trimmed basis curves"). OCCT copies the basis
    /// (`C->Copy()`); here the basis is shared immutably and copied on write.
    pub fn new(c: Arc<Curve>, u1: f64, u2: f64, sense: bool, adjust_periodic: bool) -> Result<TrimmedCurve> {
        let basis = match &*c {
            Curve::Trimmed(t) => t.basis.clone(),
            _ => c,
        };
        let mut tc = TrimmedCurve { basis, u_trim1: u1, u_trim2: u2 };
        tc.set_trim(u1, u2, sense, adjust_periodic)?;
        Ok(tc)
    }

    /// Like [`TrimmedCurve::new`] with OCCT's defaults (`Sense = true`, `theAdjustPeriodic = true`).
    pub fn with_defaults(c: impl Into<Arc<Curve>>, u1: f64, u2: f64) -> Result<TrimmedCurve> {
        Self::new(c.into(), u1, u2, true, true)
    }

    /// Geom_TrimmedCurve::SetTrim.
    pub fn set_trim(&mut self, u1: f64, u2: f64, sense: bool, adjust_periodic: bool) -> Result<()> {
        let same_sense;
        if !u1.is_finite() || !u2.is_finite() {
            return Err(Error::Construction("Geom_TrimmedCurve::non-finite parameters"));
        }
        if u1 == u2 {
            return Err(Error::Construction("Geom_TrimmedCurve::U1 == U2"));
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
                return Err(Error::Construction("Geom_TrimmedCurve::parameters out of range"));
            }
        }
        if !same_sense {
            self.try_reverse()?;
        }
        Ok(())
    }

    /// Geom_TrimmedCurve::Reverse. The final SetTrim re-checks the range, and that can fail: a non-clamped B-spline
    /// whose end multiplicities differ has a reversed parameter range that is not the mirror of its range, so the
    /// reversed trims can fall outside it (Standard_ConstructionError in OCCT).
    pub fn try_reverse(&mut self) -> Result<()> {
        let u1 = self.basis.reversed_parameter(self.u_trim2);
        let u2 = self.basis.reversed_parameter(self.u_trim1);
        Arc::make_mut(&mut self.basis).reverse();
        self.set_trim(u1, u2, true, false)
    }

    /// Geom_TrimmedCurve::BasisCurve.
    pub fn basis_curve(&self) -> &Arc<Curve> {
        &self.basis
    }
    /// Geom_TrimmedCurve::StartPoint.
    pub fn start_point(&self) -> Result<Pnt> {
        self.basis.d0(self.u_trim1)
    }
    /// Geom_TrimmedCurve::EndPoint.
    pub fn end_point(&self) -> Result<Pnt> {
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

impl GeomCurve for TrimmedCurve {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt> {
        self.basis.d0(u)
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<CurveD1> {
        self.basis.d1(u)
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<CurveD2> {
        self.basis.d2(u)
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<CurveD3> {
        self.basis.d3(u)
    }
    #[inline]
    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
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
    /// Geom_TrimmedCurve::Period: the basis curve's period.
    fn period(&self) -> Result<f64> {
        self.basis.period()
    }
    fn continuity(&self) -> Shape {
        self.basis.continuity()
    }
    /// Standard_RangeError when N < 0 (compiled out of release OCCT).
    fn is_cn(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::Range("Geom_TrimmedCurve::IsCN"));
        }
        self.basis.is_cn(n)
    }
    fn reversed_parameter(&self, u: f64) -> f64 {
        self.basis.reversed_parameter(u)
    }
    fn transformed_parameter(&self, u: f64, t: &Trsf) -> f64 {
        self.basis.transformed_parameter(u, t)
    }
    fn parametric_transformation(&self, t: &Trsf) -> f64 {
        self.basis.parametric_transformation(t)
    }
    /// Infallible form of [`TrimmedCurve::try_reverse`]: when OCCT would raise, the basis is left reversed and the
    /// trims unchanged (OCCT's state after the exception).
    fn reverse(&mut self) {
        let _ = self.try_reverse();
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        Arc::make_mut(&mut self.basis).transform(t)?;
        let u1 = self.basis.transformed_parameter(self.u_trim1, t);
        let u2 = self.basis.transformed_parameter(self.u_trim2, t);
        self.set_trim(u1, u2, true, false)
    }
}
