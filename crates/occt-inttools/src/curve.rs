//! Port of `IntTools_Curve.{hxx,cxx}` (OCCT 8.0.2).

use occt_geom::geom2d::HCurve2d;
use occt_geom::{Curve, CurveType, GeomAdaptorCurve, GeomCurve, HCurve};
use occt_gp::Pnt;

use crate::error::{Error, Result};

/// Container of one 3D curve, two 2D curves and two tolerance values.
#[derive(Debug, Clone, Default)]
pub struct Curve3d {
    my_3d_curve: Option<HCurve>,
    my_2d_curve1: Option<HCurve2d>,
    my_2d_curve2: Option<HCurve2d>,
    my_tolerance: f64,
    my_tangential_tolerance: f64,
}

fn is_bounded_curve(c: &Curve) -> bool {
    matches!(c, Curve::Bezier(_) | Curve::BSpline(_) | Curve::Trimmed(_))
}

impl Curve3d {
    pub fn empty() -> Self {
        Self::default()
    }

    pub fn new(
        curve3d: Option<HCurve>,
        curve2d1: Option<HCurve2d>,
        curve2d2: Option<HCurve2d>,
        tolerance: f64,
        tangential_tolerance: f64,
    ) -> Self {
        Self {
            my_3d_curve: curve3d,
            my_2d_curve1: curve2d1,
            my_2d_curve2: curve2d2,
            my_tolerance: tolerance,
            my_tangential_tolerance: tangential_tolerance,
        }
    }

    #[inline]
    pub fn set_curves(
        &mut self,
        curve3d: Option<HCurve>,
        curve2d1: Option<HCurve2d>,
        curve2d2: Option<HCurve2d>,
    ) {
        self.my_3d_curve = curve3d;
        self.my_2d_curve1 = curve2d1;
        self.my_2d_curve2 = curve2d2;
    }

    #[inline]
    pub fn set_curve(&mut self, c: Option<HCurve>) {
        self.my_3d_curve = c;
    }

    #[inline]
    pub fn set_first_curve2d(&mut self, c: Option<HCurve2d>) {
        self.my_2d_curve1 = c;
    }

    #[inline]
    pub fn set_second_curve2d(&mut self, c: Option<HCurve2d>) {
        self.my_2d_curve2 = c;
    }

    #[inline]
    pub fn set_tolerance(&mut self, tol: f64) {
        self.my_tolerance = tol;
    }

    #[inline]
    pub fn set_tangential_tolerance(&mut self, tol: f64) {
        self.my_tangential_tolerance = tol;
    }

    #[inline]
    pub fn curve(&self) -> Option<&HCurve> {
        self.my_3d_curve.as_ref()
    }

    #[inline]
    pub fn first_curve2d(&self) -> Option<&HCurve2d> {
        self.my_2d_curve1.as_ref()
    }

    #[inline]
    pub fn second_curve2d(&self) -> Option<&HCurve2d> {
        self.my_2d_curve2.as_ref()
    }

    #[inline]
    pub fn tolerance(&self) -> f64 {
        self.my_tolerance
    }

    #[inline]
    pub fn tangential_tolerance(&self) -> f64 {
        self.my_tangential_tolerance
    }

    pub fn has_bounds(&self) -> bool {
        self.my_3d_curve.as_ref().is_some_and(|c| is_bounded_curve(c))
    }

    pub fn bounds(&self) -> Result<Option<(f64, f64, Pnt, Pnt)>> {
        if !self.has_bounds() {
            return Ok(None);
        }
        let c = self.my_3d_curve.as_ref().ok_or(Error::NoSuchObject("IntTools_Curve: null"))?;
        let first = c.first_parameter();
        let last = c.last_parameter();
        let p_first = c.d0(first)?;
        let p_last = c.d0(last)?;
        Ok(Some((first, last, p_first, p_last)))
    }

    /// Faithful port of `IntTools_Curve::D0`.
    /// Note OCCT quirk: uses `||` instead of `&&` when checking parameter bounds.
    pub fn d0(&self, par: f64) -> Result<Option<Pnt>> {
        let c = self.my_3d_curve.as_ref().ok_or(Error::NoSuchObject("IntTools_Curve: null"))?;
        let b_inside = par >= c.first_parameter() || par <= c.last_parameter();
        if b_inside {
            Ok(Some(c.d0(par)?))
        } else {
            Ok(None)
        }
    }

    pub fn curve_type(&self) -> Result<CurveType> {
        let c = self.my_3d_curve.as_ref().ok_or(Error::NoSuchObject("IntTools_Curve: null"))?;
        let gac = GeomAdaptorCurve::new(c)?;
        Ok(gac.get_type())
    }
}
