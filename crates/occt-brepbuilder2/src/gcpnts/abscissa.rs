//! CPnts_AbscissaPoint (with CPnts_MyGaussFunction and CPnts_MyRootFunction) and GCPnts_AbscissaPoint: curve
//! length by Gauss integration of |C'(u)| and the parameter at a given arc length by math_FunctionRoot.
//!
//! OCCT keeps a `void*` to the curve inside CPnts_AbscissaPoint; here the curve is passed to `init` and `perform`.
//! An evaluation failure (an exception unwinding through math in OCCT) is recorded by the function and returned
//! as `Err` once the solver returns.

use occt_geom::{CurveType, Shape};
use occt_gp::precision;
use occt_math::{Function, FunctionRoot, FunctionWithDerivative, GaussSingleIntegration};

use super::curve::GcCurve;
use crate::{Error, Result};

/// CPnts_MyGaussFunction on f3d / f2d: |C'(x)|.
pub(crate) struct SpeedFn<'a, C: GcCurve + ?Sized> {
    pub c: &'a C,
    pub err: Option<Error>,
}

impl<C: GcCurve + ?Sized> Function for SpeedFn<'_, C> {
    #[inline]
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        match self.c.d1(x) {
            Ok((_, v)) => {
                *f = v.magnitude();
                true
            }
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e);
                }
                false
            }
        }
    }
}

/// `order(C)` of CPnts_AbscissaPoint.cxx (the Gauss order by curve type).
pub(crate) fn order<C: GcCurve + ?Sized>(c: &C) -> Result<i32> {
    Ok(match c.get_type() {
        CurveType::Line => 2,
        CurveType::Parabola => 5,
        CurveType::BezierCurve => {
            let d = if C::IS_3D { c.degree()? } else { c.bezier_facts()?.degree };
            24.min(2 * d)
        }
        CurveType::BSplineCurve => {
            let n = if C::IS_3D { c.nb_poles()? } else { c.bspline_facts()?.nb_poles };
            24.min(2 * n - 1)
        }
        _ => 10,
    })
}

fn integrate<C: GcCurve + ?Sized>(c: &C, u1: f64, u2: f64, order: i32, tol: Option<f64>) -> Result<(bool, f64)> {
    let mut f = SpeedFn { c, err: None };
    let g = match tol {
        None => GaussSingleIntegration::new(&mut f, u1, u2, order),
        Some(t) => GaussSingleIntegration::with_tolerance(&mut f, u1, u2, order, t),
    };
    if let Some(e) = f.err {
        return Err(e);
    }
    Ok((g.is_done(), if g.is_done() { g.value()? } else { 0.0 }))
}

/// CPnts_MyRootFunction: F(X) = length(X0, X) - L, F'(X) = |C'(X)|.
struct RootFn<'a, C: GcCurve + ?Sized> {
    c: &'a C,
    order: i32,
    x0: f64,
    l: f64,
    tol: f64,
    err: Option<Error>,
}

impl<C: GcCurve + ?Sized> RootFn<'_, C> {
    fn length(&mut self, x: f64) -> Option<f64> {
        let tol = if self.tol <= 0.0 { None } else { Some(self.tol) };
        match integrate(self.c, self.x0, x, self.order, tol) {
            Ok((true, v)) => Some(v),
            Ok((false, _)) => None,
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e);
                }
                None
            }
        }
    }
    fn speed(&mut self, x: f64, df: &mut f64) -> bool {
        let mut f = SpeedFn { c: self.c, err: None };
        let ok = f.value(x, df);
        if let Some(e) = f.err {
            if self.err.is_none() {
                self.err = Some(e);
            }
        }
        ok
    }
}

impl<C: GcCurve + ?Sized> Function for RootFn<'_, C> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        match self.length(x) {
            Some(v) => {
                *f = v - self.l;
                true
            }
            None => false,
        }
    }
}
impl<C: GcCurve + ?Sized> FunctionWithDerivative for RootFn<'_, C> {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        self.speed(x, d)
    }
    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        match self.length(x) {
            Some(v) => {
                *f = v - self.l;
                self.speed(x, d)
            }
            None => false,
        }
    }
}

/// CPnts_AbscissaPoint.
#[derive(Clone, Debug, Default)]
pub struct CPntsAbscissaPoint {
    done: bool,
    l: f64,
    param: f64,
    umin: f64,
    umax: f64,
    order: i32,
    /// math_FunctionRoot iterations of the last Perform (not an OCCT accessor; compared with OCCT's in the tests).
    pub nb_iterations: i32,
}

impl CPntsAbscissaPoint {
    /// CPnts_AbscissaPoint::Length(C, U1, U2[, Tol]).
    pub fn length<C: GcCurve + ?Sized>(c: &C, u1: f64, u2: f64, tol: Option<f64>) -> Result<f64> {
        let (done, v) = integrate(c, u1, u2, order(c)?, tol)?;
        if !done {
            return Err(Error::Construction("CPnts_AbscissaPoint::Length"));
        }
        Ok(v.abs())
    }

    /// CPnts_AbscissaPoint(C, Abscissa, U0, Resolution) (the 3D form calls Init(C, Resolution), the 2D one Init(C)).
    pub fn new<C: GcCurve + ?Sized>(c: &C, abscissa: f64, u0: f64, resolution: f64) -> Result<Self> {
        let mut s = Self::default();
        if C::IS_3D {
            s.init_tol(c, resolution)?;
        } else {
            s.init(c)?;
        }
        s.perform(c, abscissa, u0, resolution)?;
        Ok(s)
    }
    /// CPnts_AbscissaPoint(C, Abscissa, U0, Ui, Resolution).
    pub fn with_guess<C: GcCurve + ?Sized>(c: &C, abscissa: f64, u0: f64, ui: f64, resolution: f64) -> Result<Self> {
        let mut s = Self::default();
        s.init(c)?;
        s.perform_guess(c, abscissa, u0, ui, resolution)?;
        Ok(s)
    }

    /// Init(C)
    pub fn init<C: GcCurve + ?Sized>(&mut self, c: &C) -> Result<()> {
        self.init_range(c, c.first_parameter(), c.last_parameter(), None)
    }
    /// Init(C, Tol)
    pub fn init_tol<C: GcCurve + ?Sized>(&mut self, c: &C, tol: f64) -> Result<()> {
        self.init_range(c, c.first_parameter(), c.last_parameter(), Some(tol))
    }
    /// Init(C, U1, U2[, Tol])
    pub fn init_range<C: GcCurve + ?Sized>(&mut self, c: &C, u1: f64, u2: f64, tol: Option<f64>) -> Result<()> {
        self.order = order(c)?;
        self.l = Self::length(c, u1, u2, tol)?;
        self.umin = u1.min(u2);
        self.umax = u1.max(u2);
        let du = self.umax - self.umin;
        self.umin -= du;
        self.umax += du;
        Ok(())
    }

    /// Perform(Abscissa, U0, Resolution)
    pub fn perform<C: GcCurve + ?Sized>(&mut self, c: &C, abscissa: f64, u0: f64, resolution: f64) -> Result<()> {
        if self.l < precision::confusion() {
            self.done = true;
            self.param = u0;
            Ok(())
        } else {
            let ui = u0 + (abscissa / self.l) * (self.umax - self.umin) / 3.;
            self.perform_guess(c, abscissa, u0, ui, resolution)
        }
    }
    /// Perform(Abscissa, U0, Ui, Resolution)
    pub fn perform_guess<C: GcCurve + ?Sized>(&mut self, c: &C, abscissa: f64, u0: f64, ui: f64, resolution: f64) -> Result<()> {
        self.solve(c, abscissa, u0, ui, resolution, -1.0)
    }
    /// AdvPerform(Abscissa, U0, Ui, Resolution): the root function integrates with tolerance Resolution / 10.
    pub fn adv_perform<C: GcCurve + ?Sized>(&mut self, c: &C, abscissa: f64, u0: f64, ui: f64, resolution: f64) -> Result<()> {
        self.solve(c, abscissa, u0, ui, resolution, resolution / 10.)
    }
    fn solve<C: GcCurve + ?Sized>(&mut self, c: &C, abscissa: f64, u0: f64, ui: f64, resolution: f64, tol: f64) -> Result<()> {
        self.nb_iterations = 0;
        if self.l < precision::confusion() {
            self.done = true;
            self.param = u0;
            return Ok(());
        }
        self.done = false;
        let mut f = RootFn { c, order: self.order, x0: u0, l: abscissa, tol, err: None };
        let sol = FunctionRoot::new_bounded(&mut f, ui, resolution, self.umin, self.umax, 100);
        if let Some(e) = f.err {
            return Err(e);
        }
        if sol.is_done() {
            self.done = true;
            self.param = sol.root()?;
            self.nb_iterations = sol.nb_iterations()?;
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    /// Parameter(): OCCT's check is a Raise_if (compiled out in release); the port keeps it.
    pub fn parameter(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("CPnts_AbscissaPoint::Parameter"));
        }
        Ok(self.param)
    }
    pub fn set_parameter(&mut self, p: f64) {
        self.param = p;
        self.done = true;
    }
}

/// GCPnts_AbscissaType.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum AbsType {
    LengthParametrized,
    Parametrized,
    AbsComposite,
}

/// computeType of GCPnts_AbscissaPoint.cxx: the type and the length ratio when length-parametrized.
fn compute_type<C: GcCurve + ?Sized>(c: &C, ratio: &mut f64) -> Result<AbsType> {
    if c.nb_intervals(Shape::CN)? > 1 {
        return Ok(AbsType::AbsComposite);
    }
    Ok(match c.get_type() {
        CurveType::Line => {
            *ratio = 1.0;
            AbsType::LengthParametrized
        }
        CurveType::Circle => {
            *ratio = c.circle_radius()?;
            AbsType::LengthParametrized
        }
        CurveType::BezierCurve => {
            let b = c.bezier_facts()?;
            if b.nb_poles == 2 && !b.rational {
                *ratio = c.bezier_dn(0.0, 1)?.magnitude();
                AbsType::LengthParametrized
            } else {
                AbsType::Parametrized
            }
        }
        CurveType::BSplineCurve => {
            let b = c.bspline_facts()?;
            if b.nb_poles == 2 && !b.rational {
                *ratio = c.bspline_dn(b.first_parameter, 1)?.magnitude();
                AbsType::LengthParametrized
            } else {
                AbsType::Parametrized
            }
        }
        _ => AbsType::Parametrized,
    })
}

/// BSplCLib::Hunt on a 1-based array.
#[inline]
pub(crate) fn hunt(a: &[f64], x: f64) -> i32 {
    occt_bspl::bsplclib::hunt(a, x)
}

/// `Compute` of GCPnts_AbscissaPoint.cxx.
fn compute<C: GcCurve + ?Sized>(
    comp: &mut CPntsAbscissaPoint,
    c: &C,
    abscis: &mut f64,
    u0: &mut f64,
    ui: &mut f64,
    eps: f64,
) -> Result<()> {
    if abscis.abs() <= precision::confusion() {
        comp.set_parameter(*u0);
        return Ok(());
    }
    let mut ratio = 1.0;
    match compute_type(c, &mut ratio)? {
        AbsType::LengthParametrized => {
            comp.set_parameter(*u0 + *abscis / ratio);
            Ok(())
        }
        AbsType::Parametrized => {
            comp.init(c)?;
            comp.perform_guess(c, *abscis, *u0, *ui, eps)
        }
        AbsType::AbsComposite => {
            let nb = c.nb_intervals(Shape::CN)?;
            let ti = c.intervals(Shape::CN)?;
            let t = |i: i32| ti[(i - 1) as usize];
            let mut sign = 1.0;
            let mut index = hunt(&ti, *u0);
            let mut dir = 1;
            if *abscis < 0. {
                dir = 0;
                *abscis = -*abscis;
                sign = -1.0;
            }
            while index >= 1 && index <= nb {
                let l = CPntsAbscissaPoint::length(c, *u0, t(index + dir), None)?;
                if (l - *abscis).abs() <= precision::confusion() {
                    comp.set_parameter(t(index + dir));
                    return Ok(());
                }
                if l > *abscis {
                    if *ui < t(index) || *ui > t(index + 1) {
                        *ui = (*abscis / l) * (t(index + 1) - *u0);
                        if dir != 0 {
                            *ui += *u0;
                        } else {
                            *ui = *u0 - *ui;
                        }
                    }
                    comp.init_range(c, t(index), t(index + 1), None)?;
                    return comp.perform_guess(c, sign * *abscis, *u0, *ui, eps);
                } else {
                    *u0 = t(index + dir);
                    *abscis -= l;
                }
                if dir != 0 {
                    index += 1;
                } else {
                    index -= 1;
                }
            }
            *ui = *u0 + 0.1;
            comp.init_range(c, *u0, *u0 + 0.2, None)?;
            comp.perform_guess(c, sign * *abscis, *u0, *ui, eps)
        }
    }
}

/// `AdvCompute` of GCPnts_AbscissaPoint.cxx.
fn adv_compute<C: GcCurve + ?Sized>(
    comp: &mut CPntsAbscissaPoint,
    c: &C,
    abscis: &mut f64,
    u0: &mut f64,
    ui: &mut f64,
    eps: f64,
) -> Result<()> {
    let mut ratio = 1.0;
    match compute_type(c, &mut ratio)? {
        AbsType::LengthParametrized => {
            comp.set_parameter(*u0 + *abscis / ratio);
            Ok(())
        }
        AbsType::Parametrized => {
            comp.init_tol(c, eps)?;
            comp.adv_perform(c, *abscis, *u0, *ui, eps)
        }
        AbsType::AbsComposite => {
            let nb = c.nb_intervals(Shape::CN)?;
            let ti = c.intervals(Shape::CN)?;
            let t = |i: i32| ti[(i - 1) as usize];
            let mut sign = 1.0;
            let mut index = hunt(&ti, *u0);
            let mut dir = 1;
            if *abscis < 0. {
                dir = 0;
                *abscis = -*abscis;
                sign = -1.0;
            }
            if index == 0 && dir > 0 {
                let l = CPntsAbscissaPoint::length(c, *u0, t(index + dir), Some(eps))?;
                if (l - *abscis).abs() <= eps {
                    comp.set_parameter(t(index + dir));
                    return Ok(());
                }
                if l > *abscis {
                    if *ui > t(index + 1) {
                        *ui = (*abscis / l) * (t(index + 1) - *u0);
                        *ui += *u0;
                    }
                    comp.init_range(c, *u0, t(index + 1), Some(eps))?;
                    return comp.adv_perform(c, sign * *abscis, *u0, *ui, eps);
                } else {
                    *u0 = t(index + dir);
                    *abscis -= l;
                }
                index += 1;
            }
            while index >= 1 && index <= nb {
                let l = CPntsAbscissaPoint::length(c, *u0, t(index + dir), Some(eps))?;
                if (l - *abscis).abs() <= precision::p_confusion() {
                    comp.set_parameter(t(index + dir));
                    return Ok(());
                }
                if l > *abscis {
                    if *ui < t(index) || *ui > t(index + 1) {
                        *ui = (*abscis / l) * (t(index + 1) - *u0);
                        if dir != 0 {
                            *ui += *u0;
                        } else {
                            *ui = *u0 - *ui;
                        }
                    }
                    comp.init_range(c, t(index), t(index + 1), Some(eps))?;
                    return comp.adv_perform(c, sign * *abscis, *u0, *ui, eps);
                } else {
                    *u0 = t(index + dir);
                    *abscis -= l;
                }
                if dir != 0 {
                    index += 1;
                } else {
                    index -= 1;
                }
            }
            let non_periodic = !c.is_periodic()?;
            *ui = *u0 + sign * 0.1;
            let mut u1 = *u0 + sign * 0.2;
            if non_periodic {
                if sign > 0. {
                    *ui = ui.min(c.last_parameter());
                    u1 = u1.min(c.last_parameter());
                } else {
                    *ui = ui.max(c.first_parameter());
                    u1 = u1.max(c.first_parameter());
                }
            }
            comp.init_range(c, *u0, u1, Some(eps))?;
            comp.adv_perform(c, sign * *abscis, *u0, *ui, eps)
        }
    }
}

/// GCPnts_AbscissaPoint.
#[derive(Clone, Debug, Default)]
pub struct AbscissaPoint {
    pub computer: CPntsAbscissaPoint,
}

impl AbscissaPoint {
    /// GCPnts_AbscissaPoint::Length(C, U1, U2[, Tol]).
    pub fn length<C: GcCurve + ?Sized>(c: &C, u1: f64, u2: f64, tol: Option<f64>) -> Result<f64> {
        let mut ratio = 1.0;
        match compute_type(c, &mut ratio)? {
            AbsType::LengthParametrized => Ok((u2 - u1).abs() * ratio),
            AbsType::Parametrized => CPntsAbscissaPoint::length(c, u1, u2, tol),
            AbsType::AbsComposite => {
                let nb = c.nb_intervals(Shape::CN)?;
                let ti = c.intervals(Shape::CN)?;
                let uu1 = u1.min(u2);
                let uu2 = u1.max(u2);
                let mut l = 0.0;
                for i in 0..nb as usize {
                    if ti[i] > uu2 {
                        break;
                    }
                    if ti[i + 1] < uu1 {
                        continue;
                    }
                    l += CPntsAbscissaPoint::length(c, ti[i].max(uu1), ti[i + 1].min(uu2), tol)?;
                }
                Ok(l)
            }
        }
    }
    /// GCPnts_AbscissaPoint::Length(C[, Tol]) on the curve's whole range.
    pub fn length_all<C: GcCurve + ?Sized>(c: &C, tol: Option<f64>) -> Result<f64> {
        Self::length(c, c.first_parameter(), c.last_parameter(), tol)
    }

    /// GCPnts_AbscissaPoint(C, Abscissa, U0).
    pub fn new<C: GcCurve + ?Sized>(c: &C, abscissa: f64, u0: f64) -> Result<Self> {
        let l = Self::length_all(c, None)?;
        if l < precision::confusion() {
            return Err(Error::Construction("GCPnts_AbscissaPoint"));
        }
        let mut s = Self::default();
        let mut abscis = abscissa;
        let mut uu0 = u0;
        let mut uui = u0 + (abscis / l) * (c.last_parameter() - c.first_parameter());
        let eps = c.resolution(precision::confusion())?;
        compute(&mut s.computer, c, &mut abscis, &mut uu0, &mut uui, eps)?;
        Ok(s)
    }
    /// GCPnts_AbscissaPoint(Tol, C, Abscissa, U0).
    pub fn new_tol<C: GcCurve + ?Sized>(tol: f64, c: &C, abscissa: f64, u0: f64) -> Result<Self> {
        let l = Self::length_all(c, Some(tol))?;
        let mut s = Self::default();
        let mut abscis = abscissa;
        let mut uu0 = u0;
        let mut uui = if l >= precision::confusion() {
            u0 + (abscis / l) * (c.last_parameter() - c.first_parameter())
        } else {
            u0
        };
        adv_compute(&mut s.computer, c, &mut abscis, &mut uu0, &mut uui, tol)?;
        Ok(s)
    }
    /// GCPnts_AbscissaPoint(C, Abscissa, U0, Ui).
    pub fn with_guess<C: GcCurve + ?Sized>(c: &C, abscissa: f64, u0: f64, ui: f64) -> Result<Self> {
        let mut s = Self::default();
        let (mut a, mut u, mut g) = (abscissa, u0, ui);
        let eps = c.resolution(precision::confusion())?;
        compute(&mut s.computer, c, &mut a, &mut u, &mut g, eps)?;
        Ok(s)
    }
    /// GCPnts_AbscissaPoint(C, Abscissa, U0, Ui, Tol).
    pub fn with_guess_tol<C: GcCurve + ?Sized>(c: &C, abscissa: f64, u0: f64, ui: f64, tol: f64) -> Result<Self> {
        let mut s = Self::default();
        let (mut a, mut u, mut g) = (abscissa, u0, ui);
        adv_compute(&mut s.computer, c, &mut a, &mut u, &mut g, tol)?;
        Ok(s)
    }
    pub fn is_done(&self) -> bool {
        self.computer.is_done()
    }
    pub fn parameter(&self) -> Result<f64> {
        self.computer.parameter()
    }
}
