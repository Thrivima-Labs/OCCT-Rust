//! Geom2dAdaptor_Curve (ModelingData/TKG2d/Geom2dAdaptor/Geom2dAdaptor_Curve.hxx/.cxx, with the offset evaluation of
//! Geom2d/Geom2d_OffsetCurveUtils.pxx) and Geom2dAdaptor::MakeCurve (Geom2dAdaptor.cxx): a Geom2d curve seen
//! through the Adaptor2d_Curve2d interface, restricted to `[First, Last]`, with OCCT 8's evaluation paths:
//!
//! - lines and conics evaluate the gp value (`gp_Lin2d`, `gp_Circ2d`, ...) with ElCLib;
//! - Bezier curves through a BSplCLib_Cache built on the first evaluation (one span, never rebuilt until the curve
//!   is reloaded);
//! - B-spline curves through a BSplCLib_Cache of the current span, rebuilt when the parameter leaves it, except at
//!   exactly `First` / `Last`, which evaluate locally (`LocalD0..LocalDN` on the knots around the end);
//! - offset curves by Geom2d_OffsetCurveUtils on an adaptor of the basis curve loaded on the same `[First, Last]`
//!   (so the basis evaluates through its own cache, and AdjustDerivative steps relative to those bounds).
//!
//! It mirrors [`crate::GeomAdaptorCurve`] (same cache / `RefCell` design: `Send`, not `Sync`; `Clone` is
//! ShallowCopy). Differences of the 2D class that are kept: the offset basis adaptor is loaded on the outer bounds
//! (not the basis's own), NbIntervals / Intervals of an offset curve are the basis adaptor's (no filtering), Bezier()
//! and BSpline() return a null handle (`None`) instead of throwing, NbSamples exists, and there is no OffsetCurve()
//! member (here [`Geom2dAdaptorCurve::offset_curve`] is a convenience returning `None` likewise).
//!
//! Not ported: OCCT 8's EvalRep hooks (Geom2dEval_RepCurveDesc; null unless a caller sets an evaluation
//! representation, which the Geom2d port has not), so the cache/offset paths always run.
//!
//! Errors: OCCT's explicit throws become `Err` under the same conditions (Load's First > Last + Confusion,
//! Continuity / NbIntervals / Intervals / Degree / NbPoles / NbKnots, the offset evaluation failures, the Geom2d
//! evaluator throws). The accessors Line .. Parabola check the type with `Standard_NoSuchObject_Raise_if`, compiled
//! out of release OCCT, where `std::get` then throws `std::bad_variant_access`: here `Err(NoSuchObject)`.

use std::cell::{Cell, RefCell};
use std::sync::Arc;

use occt_bspl::bsplclib as bsc;
use occt_bspl::cache::CurveCache;
use occt_gp::{elclib, gp, precision, Circ2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt2d, Vec2d};

use crate::adaptor::{bspl_intervals, CurveType};
use crate::geom2d::bspline::{pnt, vec2};
use crate::geom2d::offset::{calc_d0, calc_d1, calc_d2, calc_d3};
use crate::geom2d::{
    BSplineCurve2d, BezierCurve2d, Circle2d, Curve2d, Ellipse2d, GeomCurve2d, HCurve2d, Hyperbola2d, Line2d,
    OffsetCurve2d, Parabola2d, TrimmedCurve2d,
};
use crate::{Curve2dD1, Curve2dD2, Curve2dD3, Error, Result, Shape};

/// PosTol of Geom2dAdaptor_Curve.cxx.
const POS_TOL: f64 = precision::p_confusion() / 2.0;

type Cache = RefCell<Option<Box<CurveCache<2>>>>;

#[derive(Debug)]
struct BSplineSlot {
    last_slot: Cell<usize>,
    fallback: Cache,
}

impl BSplineSlot {
    #[inline]
    fn new() -> Self {
        Self { last_slot: Cell::new(usize::MAX), fallback: RefCell::new(None) }
    }
    #[inline]
    fn reset(&self) {
        self.last_slot.set(usize::MAX);
        *self.fallback.borrow_mut() = None;
    }
}

/// Geom2dAdaptor_Curve::OffsetData.
#[derive(Debug)]
struct OffsetData {
    basis: Box<Geom2dAdaptorCurve>,
    offset: f64,
}

/// Geom2dAdaptor_Curve::CurveDataVariant.
#[derive(Debug)]
enum CurveData {
    None,
    Line(Lin2d),
    Circle(Circ2d),
    Ellipse(Elips2d),
    Hyperbola(Hypr2d),
    Parabola(Parab2d),
    Offset(OffsetData),
    Bezier(Cache),
    BSpline(BSplineSlot),
}

/// Geom2dAdaptor_Curve.
#[derive(Debug)]
pub struct Geom2dAdaptorCurve {
    curve: Option<HCurve2d>,
    type_curve: CurveType,
    first: f64,
    last: f64,
    data: CurveData,
}

const _: () = {
    const fn assert_send<T: Send>() {}
    assert_send::<Geom2dAdaptorCurve>();
};

impl Default for Geom2dAdaptorCurve {
    /// Geom2dAdaptor_Curve(): no curve, OtherCurve, [0, 0].
    fn default() -> Self {
        Geom2dAdaptorCurve { curve: None, type_curve: CurveType::OtherCurve, first: 0.0, last: 0.0, data: CurveData::None }
    }
}

impl Clone for Geom2dAdaptorCurve {
    /// Geom2dAdaptor_Curve::ShallowCopy: the geometry is shared, caches start empty, the offset basis adaptor is
    /// shallow-copied too.
    fn clone(&self) -> Self {
        let data = match &self.data {
            CurveData::None => CurveData::None,
            CurveData::Line(l) => CurveData::Line(*l),
            CurveData::Circle(c) => CurveData::Circle(*c),
            CurveData::Ellipse(e) => CurveData::Ellipse(*e),
            CurveData::Hyperbola(h) => CurveData::Hyperbola(*h),
            CurveData::Parabola(p) => CurveData::Parabola(*p),
            CurveData::Offset(o) => CurveData::Offset(OffsetData { basis: o.basis.clone(), offset: o.offset }),
            CurveData::Bezier(_) => CurveData::Bezier(RefCell::new(None)),
            CurveData::BSpline(_) => CurveData::BSpline(BSplineSlot::new()),
        };
        Geom2dAdaptorCurve { curve: self.curve.clone(), type_curve: self.type_curve, first: self.first, last: self.last, data }
    }
}

impl Geom2dAdaptorCurve {
    /// Geom2dAdaptor_Curve(C): Load(C).
    pub fn new(c: &HCurve2d) -> Result<Geom2dAdaptorCurve> {
        let mut a = Geom2dAdaptorCurve::default();
        a.load(c)?;
        Ok(a)
    }

    /// Geom2dAdaptor_Curve(C, UFirst, ULast): Load(C, UFirst, ULast).
    pub fn with_bounds(c: &HCurve2d, u_first: f64, u_last: f64) -> Result<Geom2dAdaptorCurve> {
        let mut a = Geom2dAdaptorCurve { first: u_first, last: u_last, ..Default::default() };
        a.load_with_bounds(c, u_first, u_last)?;
        Ok(a)
    }

    /// Geom2dAdaptor_Curve::Reset.
    pub fn reset(&mut self) {
        self.type_curve = CurveType::OtherCurve;
        self.curve = None;
        self.data = CurveData::None;
        self.first = 0.0;
        self.last = 0.0;
    }

    /// Geom2dAdaptor_Curve::Load(C): the curve's own bounds.
    pub fn load(&mut self, c: &HCurve2d) -> Result<()> {
        self.load_impl(c, c.first_parameter(), c.last_parameter())
    }

    /// Geom2dAdaptor_Curve::Load(C, UFirst, ULast): Standard_ConstructionError when UFirst > ULast + Confusion.
    pub fn load_with_bounds(&mut self, c: &HCurve2d, u_first: f64, u_last: f64) -> Result<()> {
        if u_first > u_last + precision::confusion() {
            return Err(Error::Construction("Geom2dAdaptor_Curve::Load"));
        }
        self.load_impl(c, u_first, u_last)
    }

    /// Geom2dAdaptor_Curve::load. Reloading the same curve (the same `Arc`) only changes the bounds and drops the
    /// span cache; a trimmed curve is replaced by its basis (recursively) through Load(basis, UFirst, ULast). After
    /// an error the adaptor is in an unspecified state, as in OCCT.
    fn load_impl(&mut self, c: &HCurve2d, u_first: f64, u_last: f64) -> Result<()> {
        self.first = u_first;
        self.last = u_last;
        let same = matches!(&self.curve, Some(cur) if Arc::ptr_eq(cur, c));
        if !same {
            self.curve = Some(c.clone());
            self.data = CurveData::None;
            match &**c {
                Curve2d::Trimmed(t) => {
                    let b = t.basis_curve().clone();
                    self.load_with_bounds(&b, u_first, u_last)?;
                }
                Curve2d::Circle(ci) => {
                    self.type_curve = CurveType::Circle;
                    self.data = CurveData::Circle(ci.circ2d());
                }
                Curve2d::Line(l) => {
                    self.type_curve = CurveType::Line;
                    self.data = CurveData::Line(l.lin2d());
                }
                Curve2d::Ellipse(e) => {
                    self.type_curve = CurveType::Ellipse;
                    self.data = CurveData::Ellipse(e.elips2d());
                }
                Curve2d::Parabola(p) => {
                    self.type_curve = CurveType::Parabola;
                    self.data = CurveData::Parabola(p.parab2d());
                }
                Curve2d::Hyperbola(h) => {
                    self.type_curve = CurveType::Hyperbola;
                    self.data = CurveData::Hyperbola(h.hypr2d());
                }
                Curve2d::Bezier(_) => {
                    self.type_curve = CurveType::BezierCurve;
                    self.data = CurveData::Bezier(RefCell::new(None));
                }
                Curve2d::BSpline(_) => {
                    self.type_curve = CurveType::BSplineCurve;
                    self.data = CurveData::BSpline(BSplineSlot::new());
                }
                Curve2d::Offset(oc) => {
                    self.type_curve = CurveType::OffsetCurve;
                    // new Geom2dAdaptor_Curve(BasisCurve, UFirst, ULast): Load's check applies.
                    let basis = Geom2dAdaptorCurve::with_bounds(oc.basis_curve(), u_first, u_last)?;
                    self.data = CurveData::Offset(OffsetData { basis: Box::new(basis), offset: oc.offset() });
                }
            }
        } else {
            match &self.data {
                CurveData::BSpline(s) => s.reset(),
                CurveData::Bezier(c) => *c.borrow_mut() = None,
                _ => {}
            }
        }
        Ok(())
    }

    // ------------------------------------------------------------------------------------------- accessors

    /// Geom2dAdaptor_Curve::IsInitialized.
    pub fn is_initialized(&self) -> bool {
        self.curve.is_some()
    }
    /// Geom2dAdaptor_Curve::Curve: the loaded curve (the basis of a trimmed curve).
    pub fn curve(&self) -> Option<&HCurve2d> {
        self.curve.as_ref()
    }
    pub fn first_parameter(&self) -> f64 {
        self.first
    }
    pub fn last_parameter(&self) -> f64 {
        self.last
    }
    pub fn get_type(&self) -> CurveType {
        self.type_curve
    }

    fn geom(&self) -> Result<&Curve2d> {
        self.curve.as_deref().ok_or(Error::NoSuchObject("Geom2dAdaptor_Curve: no curve"))
    }
    fn geom_arc(&self) -> Result<&HCurve2d> {
        self.curve.as_ref().ok_or(Error::NoSuchObject("Geom2dAdaptor_Curve: no curve"))
    }
    fn bspline_ref(&self) -> Option<&BSplineCurve2d> {
        match self.curve.as_deref() {
            Some(Curve2d::BSpline(b)) if self.type_curve == CurveType::BSplineCurve => Some(b),
            _ => None,
        }
    }
    fn bezier_ref(&self) -> Option<&BezierCurve2d> {
        match self.curve.as_deref() {
            Some(Curve2d::Bezier(b)) if self.type_curve == CurveType::BezierCurve => Some(b),
            _ => None,
        }
    }
    fn offset_ref(&self) -> Option<&OffsetCurve2d> {
        match self.curve.as_deref() {
            Some(Curve2d::Offset(o)) if self.type_curve == CurveType::OffsetCurve => Some(o),
            _ => None,
        }
    }

    /// Geom2dAdaptor_Curve::LocalContinuity: C(d - m) with m the largest multiplicity of the knots strictly inside
    /// [U1, U2] (CN between two consecutive knots of a non-periodic curve).
    fn local_continuity(&self, u1: f64, u2: f64) -> Result<Shape> {
        let bs = self.bspline_ref().ok_or(Error::NoSuchObject("Geom2dAdaptor_Curve::LocalContinuity"))?;
        let nb = bs.nb_knots();
        let tk = bs.knots();
        let tm = bs.multiplicities();
        let k = |i: i32| tk[(i - 1) as usize];
        let m = |i: i32| tm[(i - 1) as usize];
        let periodic = bs.is_periodic();
        let (mut index1, new_first) = bsc::locate_parameter_knots(tk, u1, periodic, 1, nb);
        let (mut index2, new_last) = bsc::locate_parameter_knots(tk, u2, periodic, 1, nb);
        if (new_first - k(index1 + 1)).abs() < precision::p_confusion() && index1 < nb {
            index1 += 1;
        }
        if (new_last - k(index2)).abs() < precision::p_confusion() {
            index2 -= 1;
        }
        if periodic && index1 == nb {
            index1 = 1;
        }
        let mut mult_max;
        if index2 - index1 <= 0 && !periodic {
            mult_max = 100;
        } else {
            mult_max = m(index1 + 1);
            for i in index1 + 1..=index2 {
                if m(i) > mult_max {
                    mult_max = m(i);
                }
            }
            mult_max = bs.degree() - mult_max;
        }
        Ok(if mult_max <= 0 {
            Shape::C0
        } else if mult_max == 1 {
            Shape::C1
        } else if mult_max == 2 {
            Shape::C2
        } else if mult_max == 3 {
            Shape::C3
        } else {
            Shape::CN
        })
    }

    /// Geom2dAdaptor_Curve::Continuity.
    pub fn continuity(&self) -> Result<Shape> {
        match self.type_curve {
            CurveType::BSplineCurve => self.local_continuity(self.first, self.last),
            CurveType::OffsetCurve => match self.offset_ref().expect("offset type").basis_curve_continuity() {
                Shape::CN => Ok(Shape::CN),
                Shape::C3 => Ok(Shape::C2),
                Shape::C2 => Ok(Shape::C1),
                Shape::C1 => Ok(Shape::C0),
                Shape::G1 => Ok(Shape::G1),
                Shape::G2 => Ok(Shape::G2),
                Shape::C0 => Err(Error::NoSuchObject("Geom2dAdaptor_Curve::Continuity")),
            },
            CurveType::OtherCurve => Err(Error::NoSuchObject("Geom2dAdaptor_Curve::Continuity")),
            _ => Ok(Shape::CN),
        }
    }

    /// The continuity order BSplCLib::Intervals is asked for (Standard_DomainError for G1/G2).
    fn bspline_cont(s: Shape, degree: i32, who: &'static str) -> Result<i32> {
        match s {
            Shape::C1 => Ok(1),
            Shape::C2 => Ok(2),
            Shape::C3 => Ok(3),
            Shape::CN => Ok(degree),
            _ => Err(Error::Domain(who)),
        }
    }

    /// The basis shape and the basis adaptor (on this adaptor's bounds) of an offset curve's intervals.
    fn offset_basis(&self, s: Shape) -> Result<(Shape, Geom2dAdaptorCurve)> {
        let base_s = match s {
            Shape::G1 | Shape::G2 => return Err(Error::Domain("GeomAdaptor_Curve::NbIntervals")),
            Shape::C0 => Shape::C1,
            Shape::C1 => Shape::C2,
            Shape::C2 => Shape::C3,
            _ => Shape::CN,
        };
        let basis = self.offset_ref().expect("offset type").basis_curve();
        Ok((base_s, Geom2dAdaptorCurve::with_bounds(basis, self.first, self.last)?))
    }

    /// Geom2dAdaptor_Curve::NbIntervals.
    pub fn nb_intervals(&self, s: Shape) -> Result<i32> {
        match self.type_curve {
            CurveType::BSplineCurve => {
                let bs = self.bspline_ref().expect("B-spline type");
                if (!bs.is_periodic() && s <= self.continuity()?) || s == Shape::C0 {
                    return Ok(1);
                }
                let degree = bs.degree();
                let cont = Self::bspline_cont(s, degree, "Geom2dAdaptor_Curve::NbIntervals()")?;
                let eps = self.resolution(precision::confusion()).min(precision::p_confusion());
                let (n, _) = bspl_intervals(bs.knots(), bs.multiplicities(), degree, bs.is_periodic(), cont, self.first, self.last, eps, false)?;
                Ok(n)
            }
            CurveType::OffsetCurve => {
                let (base_s, c) = self.offset_basis(s)?;
                c.nb_intervals(base_s)
            }
            _ => Ok(1),
        }
    }

    /// Geom2dAdaptor_Curve::Intervals: the `NbIntervals(S) + 1` bounds (OCCT fills the caller's array `T`).
    pub fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
        match self.type_curve {
            CurveType::BSplineCurve => {
                let bs = self.bspline_ref().expect("B-spline type");
                if (!bs.is_periodic() && s <= self.continuity()?) || s == Shape::C0 {
                    return Ok(vec![self.first, self.last]);
                }
                let degree = bs.degree();
                let cont = Self::bspline_cont(s, degree, "Geom2dAdaptor_Curve::Intervals()")?;
                let eps = self.resolution(precision::confusion()).min(precision::p_confusion());
                let (_, t) = bspl_intervals(bs.knots(), bs.multiplicities(), degree, bs.is_periodic(), cont, self.first, self.last, eps, true)?;
                Ok(t)
            }
            CurveType::OffsetCurve => {
                let (base_s, c) = self.offset_basis(s)?;
                let n = c.nb_intervals(base_s)?;
                let mut t = c.intervals(base_s)?;
                t[0] = self.first;
                t[n as usize] = self.last;
                Ok(t)
            }
            _ => Ok(vec![self.first, self.last]),
        }
    }

    /// Geom2dAdaptor_Curve::Trim: an adaptor of the same curve on [First, Last] (Load's check applies).
    pub fn trim(&self, first: f64, last: f64, _tol: f64) -> Result<Geom2dAdaptorCurve> {
        Geom2dAdaptorCurve::with_bounds(self.geom_arc()?, first, last)
    }

    /// Geom2dAdaptor_Curve::IsClosed: finite bounds whose points are within Confusion (evaluates through the
    /// adaptor, so it can fail where the evaluation fails).
    pub fn is_closed(&self) -> Result<bool> {
        if !precision::is_positive_infinite(self.last) && !precision::is_negative_infinite(self.first) {
            let pd = self.value(self.first)?;
            let pf = self.value(self.last)?;
            return Ok(pd.distance(&pf) <= precision::confusion());
        }
        Ok(false)
    }

    /// Geom2dAdaptor_Curve::IsPeriodic: the loaded (basis) curve's.
    pub fn is_periodic(&self) -> Result<bool> {
        Ok(self.geom()?.is_periodic())
    }

    /// Geom2dAdaptor_Curve::Period: `Last - First` of the loaded (basis) curve, periodic or not.
    pub fn period(&self) -> Result<f64> {
        let c = self.geom()?;
        Ok(c.last_parameter() - c.first_parameter())
    }

    /// Geom2dAdaptor_Curve::Resolution.
    pub fn resolution(&self, ruv: f64) -> f64 {
        match &self.data {
            CurveData::Line(_) => ruv,
            CurveData::Circle(c) => {
                let r = c.radius();
                if r > ruv / 2. {
                    2.0 * (ruv / (2.0 * r)).asin()
                } else {
                    2.0 * std::f64::consts::PI
                }
            }
            CurveData::Ellipse(e) => ruv / e.major_radius(),
            CurveData::Bezier(_) => self.bezier_ref().expect("Bezier type").resolution(ruv),
            CurveData::BSpline(_) => self.bspline_ref().expect("B-spline type").resolution(ruv),
            _ => precision::parametric(ruv),
        }
    }

    /// Geom2dAdaptor_Curve::Line.
    pub fn line(&self) -> Result<Lin2d> {
        match &self.data {
            CurveData::Line(l) => Ok(*l),
            _ => Err(Error::NoSuchObject("Geom2dAdaptor_Curve::Line() - curve is not a Line")),
        }
    }
    /// Geom2dAdaptor_Curve::Circle.
    pub fn circle(&self) -> Result<Circ2d> {
        match &self.data {
            CurveData::Circle(c) => Ok(*c),
            _ => Err(Error::NoSuchObject("Geom2dAdaptor_Curve::Circle() - curve is not a Circle")),
        }
    }
    /// Geom2dAdaptor_Curve::Ellipse.
    pub fn ellipse(&self) -> Result<Elips2d> {
        match &self.data {
            CurveData::Ellipse(e) => Ok(*e),
            _ => Err(Error::NoSuchObject("Geom2dAdaptor_Curve::Ellipse() - curve is not an Ellipse")),
        }
    }
    /// Geom2dAdaptor_Curve::Hyperbola.
    pub fn hyperbola(&self) -> Result<Hypr2d> {
        match &self.data {
            CurveData::Hyperbola(h) => Ok(*h),
            _ => Err(Error::NoSuchObject("Geom2dAdaptor_Curve::Hyperbola() - curve is not a Hyperbola")),
        }
    }
    /// Geom2dAdaptor_Curve::Parabola.
    pub fn parabola(&self) -> Result<Parab2d> {
        match &self.data {
            CurveData::Parabola(p) => Ok(*p),
            _ => Err(Error::NoSuchObject("Geom2dAdaptor_Curve::Parabola() - curve is not a Parabola")),
        }
    }

    /// Geom2dAdaptor_Curve::Degree (Bezier and B-spline only).
    pub fn degree(&self) -> Result<i32> {
        if let Some(b) = self.bezier_ref() {
            Ok(b.degree())
        } else if let Some(b) = self.bspline_ref() {
            Ok(b.degree())
        } else {
            Err(Error::NoSuchObject("Geom2dAdaptor_Curve::Degree"))
        }
    }
    /// Geom2dAdaptor_Curve::IsRational.
    pub fn is_rational(&self) -> bool {
        if let Some(b) = self.bspline_ref() {
            b.is_rational()
        } else if let Some(b) = self.bezier_ref() {
            b.is_rational()
        } else {
            false
        }
    }
    /// Geom2dAdaptor_Curve::NbPoles (Bezier and B-spline only).
    pub fn nb_poles(&self) -> Result<i32> {
        if let Some(b) = self.bezier_ref() {
            Ok(b.nb_poles())
        } else if let Some(b) = self.bspline_ref() {
            Ok(b.nb_poles())
        } else {
            Err(Error::NoSuchObject("Geom2dAdaptor_Curve::NbPoles"))
        }
    }
    /// Geom2dAdaptor_Curve::NbKnots (B-spline only).
    pub fn nb_knots(&self) -> Result<i32> {
        self.bspline_ref().map(|b| b.nb_knots()).ok_or(Error::NoSuchObject("Geom2dAdaptor_Curve::NbKnots"))
    }
    /// Geom2dAdaptor_Curve::NbSamples: nbPoints of the loaded curve.
    pub fn nb_samples(&self) -> Result<i32> {
        Ok(nb_points(self.geom()?))
    }
    /// Geom2dAdaptor_Curve::Bezier: the loaded curve when it is a Bezier curve (OCCT's down_cast: a null handle,
    /// not an exception, otherwise).
    pub fn bezier(&self) -> Option<&BezierCurve2d> {
        match self.curve.as_deref() {
            Some(Curve2d::Bezier(b)) => Some(b),
            _ => None,
        }
    }
    /// Geom2dAdaptor_Curve::BSpline: the B-spline when the adaptor holds B-spline data (null handle otherwise).
    pub fn bspline(&self) -> Option<&BSplineCurve2d> {
        self.bspline_ref()
    }
    /// The loaded offset curve, if any (Geom2dAdaptor_Curve has no OffsetCurve member; this is
    /// `Handle(Geom2d_OffsetCurve)::DownCast(Curve())`).
    pub fn offset_curve(&self) -> Option<&OffsetCurve2d> {
        match self.curve.as_deref() {
            Some(Curve2d::Offset(o)) => Some(o),
            _ => None,
        }
    }

    // ------------------------------------------------------------------------------------------- evaluation

    /// Geom2dAdaptor_Curve::RebuildCache (Bezier / B-spline).
    fn rebuild_cache(&self, cache: &Cache, u: f64) -> Result<()> {
        let mut slot = cache.borrow_mut();
        if let Some(bz) = self.bezier_ref() {
            let deg = bz.degree();
            let flat = bsc::flat_bezier_knots(deg);
            let c = slot.get_or_insert_with(|| Box::new(CurveCache::new(deg, false, flat, bz.is_rational())));
            c.build_cache(u, flat, bz.poles_xy(), bz.weights_opt())?;
        } else if let Some(bs) = self.bspline_ref() {
            let flat = bs.knot_sequence();
            let c = slot
                .get_or_insert_with(|| Box::new(CurveCache::new(bs.degree(), bs.is_periodic(), flat, bs.is_rational())));
            c.build_cache(u, flat, bs.poles_xy(), bs.weights_opt())?;
        }
        Ok(())
    }

    /// The Bezier cache, built on first use (never checked for validity: one span).
    fn bezier_cache<'a>(&self, cache: &'a Cache, u: f64) -> Result<std::cell::Ref<'a, CurveCache<2>>> {
        if cache.borrow().is_none() {
            self.rebuild_cache(cache, u)?;
        }
        Ok(std::cell::Ref::map(cache.borrow(), |c| &**c.as_ref().expect("cache built")))
    }

    /// The B-spline span cache valid at `u` (rebuilt when `u` leaves the cached span).
    fn bspline_cache<'a>(&self, cache: &'a Cache, u: f64) -> Result<std::cell::Ref<'a, CurveCache<2>>> {
        let valid = matches!(cache.borrow().as_ref(), Some(c) if c.is_cache_valid(u));
        if !valid {
            self.rebuild_cache(cache, u)?;
        }
        Ok(std::cell::Ref::map(cache.borrow(), |c| &**c.as_ref().expect("cache built")))
    }

    #[inline]
    fn with_bspline_cache<R>(&self, slot: &BSplineSlot, u: f64, f: impl FnOnce(&CurveCache<2>) -> R) -> Result<R> {
        let bs = self.bspline_ref().expect("B-spline type");
        if let Some(c) = bs.span_cache(u, &slot.last_slot)? {
            return Ok(f(c));
        }
        Ok(f(&*self.bspline_cache(&slot.fallback, u)?))
    }

    /// Geom2dAdaptor_Curve::IsBoundary: at exactly First or Last of a B-spline, the knot span (start, finish) for
    /// the local evaluation.
    #[inline]
    fn is_boundary(&self, u: f64) -> Option<(i32, i32)> {
        if u != self.first && u != self.last {
            return None;
        }
        let bs = self.bspline_ref()?;
        if u == self.first {
            let (mut s, mut f) = bs.locate_u(self.first, POS_TOL, false);
            if s < 1 {
                s = 1;
            }
            if s >= f {
                f = s + 1;
            }
            Some((s, f))
        } else {
            let (mut s, mut f) = bs.locate_u(self.last, POS_TOL, false);
            if f > bs.nb_knots() {
                f = bs.nb_knots();
            }
            if s >= f {
                s = f - 1;
            }
            Some((s, f))
        }
    }

    /// Geom2dAdaptor_Curve::EvalD0 (Value / D0).
    #[inline]
    pub fn d0(&self, u: f64) -> Result<Pnt2d> {
        match &self.data {
            CurveData::Line(l) => Ok(elclib::value_lin2d(u, l)),
            CurveData::Circle(c) => Ok(elclib::value_circ2d(u, c)),
            CurveData::Ellipse(e) => Ok(elclib::value_elips2d(u, e)),
            CurveData::Hyperbola(h) => Ok(elclib::value_hypr2d(u, h)),
            CurveData::Parabola(p) => Ok(elclib::value_parab2d(u, p)),
            CurveData::Bezier(cache) => Ok(pnt(self.bezier_cache(cache, u)?.d0(u))),
            CurveData::BSpline(cache) => {
                if let Some((s, f)) = self.is_boundary(u) {
                    self.bspline_ref().expect("B-spline type").local_d0(u, s, f)
                } else {
                    Ok(pnt(self.with_bspline_cache(cache, u, |c| c.d0(u))?))
                }
            }
            CurveData::Offset(o) => {
                let b = o.basis.d1(u)?;
                calc_d0(&b.p, &b.d1, o.offset).ok_or(Error::UndefinedValue)
            }
            CurveData::None => self.geom()?.d0(u),
        }
    }

    /// Adaptor2d_Curve2d::Value.
    #[inline]
    pub fn value(&self, u: f64) -> Result<Pnt2d> {
        self.d0(u)
    }

    /// Geom2dAdaptor_Curve::EvalD1.
    #[inline]
    pub fn d1(&self, u: f64) -> Result<Curve2dD1> {
        let (p, d1) = match &self.data {
            CurveData::Line(l) => elclib::d1_lin2d(u, l),
            CurveData::Circle(c) => elclib::d1_circ2d(u, c),
            CurveData::Ellipse(e) => elclib::d1_elips2d(u, e),
            CurveData::Hyperbola(h) => elclib::d1_hypr2d(u, h),
            CurveData::Parabola(p) => elclib::d1_parab2d(u, p),
            CurveData::Bezier(cache) => {
                let (p, v) = self.bezier_cache(cache, u)?.d1(u);
                (pnt(p), vec2(v))
            }
            CurveData::BSpline(cache) => {
                if let Some((s, f)) = self.is_boundary(u) {
                    return self.bspline_ref().expect("B-spline type").local_d1(u, s, f);
                }
                let (p, v) = self.with_bspline_cache(cache, u, |c| c.d1(u))?;
                (pnt(p), vec2(v))
            }
            CurveData::Offset(o) => {
                let b = o.basis.d2(u)?;
                calc_d1(&b.p, &b.d1, &b.d2, o.offset).ok_or(Error::UndefinedDerivative)?
            }
            CurveData::None => return self.geom()?.d1(u),
        };
        Ok(Curve2dD1 { p, d1 })
    }

    /// Geom2dAdaptor_Curve::EvalD2.
    pub fn d2(&self, u: f64) -> Result<Curve2dD2> {
        let zero = Vec2d::new(0., 0.);
        let (p, d1, d2) = match &self.data {
            CurveData::Line(l) => {
                let (p, v) = elclib::d1_lin2d(u, l);
                (p, v, zero)
            }
            CurveData::Circle(c) => elclib::d2_circ2d(u, c),
            CurveData::Ellipse(e) => elclib::d2_elips2d(u, e),
            CurveData::Hyperbola(h) => elclib::d2_hypr2d(u, h),
            CurveData::Parabola(p) => elclib::d2_parab2d(u, p),
            CurveData::Bezier(cache) => {
                let (p, v1, v2) = self.bezier_cache(cache, u)?.d2(u);
                (pnt(p), vec2(v1), vec2(v2))
            }
            CurveData::BSpline(cache) => {
                if let Some((s, f)) = self.is_boundary(u) {
                    return self.bspline_ref().expect("B-spline type").local_d2(u, s, f);
                }
                let (p, v1, v2) = self.with_bspline_cache(cache, u, |c| c.d2(u))?;
                (pnt(p), vec2(v1), vec2(v2))
            }
            CurveData::Offset(o) => {
                let b = o.basis.d3(u)?;
                let mut d = [b.d1, b.d2, b.d3, zero];
                let mut dir_change = false;
                if d[0].square_magnitude() <= gp::resolution() {
                    dir_change = adjust_derivative(&o.basis, 3, u, &mut d)?;
                }
                calc_d2(&b.p, &d[0], &d[1], &d[2], dir_change, o.offset).ok_or(Error::UndefinedDerivative)?
            }
            CurveData::None => return self.geom()?.d2(u),
        };
        Ok(Curve2dD2 { p, d1, d2 })
    }

    /// Geom2dAdaptor_Curve::EvalD3.
    pub fn d3(&self, u: f64) -> Result<Curve2dD3> {
        let zero = Vec2d::new(0., 0.);
        let (p, d1, d2, d3) = match &self.data {
            CurveData::Line(l) => {
                let (p, v) = elclib::d1_lin2d(u, l);
                (p, v, zero, zero)
            }
            CurveData::Circle(c) => elclib::d3_circ2d(u, c),
            CurveData::Ellipse(e) => elclib::d3_elips2d(u, e),
            CurveData::Hyperbola(h) => elclib::d3_hypr2d(u, h),
            CurveData::Parabola(pa) => {
                let (p, v1, v2) = elclib::d2_parab2d(u, pa);
                (p, v1, v2, zero)
            }
            CurveData::Bezier(cache) => {
                let (p, v1, v2, v3) = self.bezier_cache(cache, u)?.d3(u);
                (pnt(p), vec2(v1), vec2(v2), vec2(v3))
            }
            CurveData::BSpline(cache) => {
                if let Some((s, f)) = self.is_boundary(u) {
                    return self.bspline_ref().expect("B-spline type").local_d3(u, s, f);
                }
                let (p, v1, v2, v3) = self.with_bspline_cache(cache, u, |c| c.d3(u))?;
                (pnt(p), vec2(v1), vec2(v2), vec2(v3))
            }
            CurveData::Offset(o) => {
                let b = o.basis.d3(u)?;
                let d4 = o.basis.dn(u, 4)?;
                let mut d = [b.d1, b.d2, b.d3, d4];
                let mut dir_change = false;
                if d[0].square_magnitude() <= gp::resolution() {
                    dir_change = adjust_derivative(&o.basis, 4, u, &mut d)?;
                }
                calc_d3(&b.p, &d[0], &d[1], &d[2], &d[3], dir_change, o.offset).ok_or(Error::UndefinedDerivative)?
            }
            CurveData::None => return self.geom()?.d3(u),
        };
        Ok(Curve2dD3 { p, d1, d2, d3 })
    }

    /// Geom2dAdaptor_Curve::EvalDN. Lines and conics follow ElCLib (no check on N); Bezier and B-spline curves
    /// raise for N < 1 like Geom2d; offset curves use D1 / D2 / the aliased D3 for N = 1..3 and the basis adaptor's
    /// DN otherwise.
    pub fn dn(&self, u: f64, n: i32) -> Result<Vec2d> {
        match &self.data {
            CurveData::Line(l) => Ok(elclib::dn_lin2d(u, l, n)),
            CurveData::Circle(c) => Ok(elclib::dn_circ2d(u, c, n)),
            CurveData::Ellipse(e) => Ok(elclib::dn_elips2d(u, e, n)),
            CurveData::Hyperbola(h) => Ok(elclib::dn_hypr2d(u, h, n)),
            CurveData::Parabola(p) => Ok(elclib::dn_parab2d(u, p, n)),
            CurveData::Bezier(_) => self.geom()?.dn(u, n),
            CurveData::BSpline(_) => {
                if let Some((s, f)) = self.is_boundary(u) {
                    if n < 0 {
                        // Deviation: OCCT's LocalDN has no check and BSplCLib::DN then reads before its local
                        // array (undefined behaviour); refuse like EvalDN does instead.
                        return Err(Error::UndefinedDerivative);
                    }
                    self.bspline_ref().expect("B-spline type").local_dn(u, s, f, n)
                } else {
                    self.geom()?.dn(u, n)
                }
            }
            CurveData::Offset(o) => match n {
                1 => Ok(self.d1(u)?.d1),
                2 => Ok(self.d2(u)?.d2),
                3 => offset_dn3_aliased(o, u),
                _ => o.basis.dn(u, n),
            },
            CurveData::None => self.geom()?.dn(u, n),
        }
    }
}

/// Geom2d_OffsetCurveUtils::EvaluateDN for N = 3 as OCCT 8 writes it: `EvaluateD3(U, ..., aPnt, aDummy, aDummy, DN)`
/// passes one vector as both D1 and D2, so the singularity test, AdjustDerivative (whose last write to it is the
/// derivative it puts in D2) and CalculateD3 all see the basis second derivative where the first belongs. Ported as
/// is: it is what Geom2dAdaptor_Curve::DN(U, 3) returns.
fn offset_dn3_aliased(o: &OffsetData, u: f64) -> Result<Vec2d> {
    let b = o.basis.d3(u)?;
    let d4 = o.basis.dn(u, 4)?;
    let mut d = [b.d2, b.d2, b.d3, d4];
    let mut dir_change = false;
    if d[0].square_magnitude() <= gp::resolution() {
        dir_change = adjust_derivative(&o.basis, 4, u, &mut d)?;
        // D1 and D2 are one vector: its last value is the one stored as D2.
        d[0] = d[1];
    }
    let (_, _, _, d3) = calc_d3(&b.p, &d[0], &d[0], &d[2], &d[3], dir_change, o.offset).ok_or(Error::UndefinedDerivative)?;
    Ok(d3)
}

/// Geom2d_OffsetCurveUtils::AdjustDerivative on the basis adaptor: replaces a vanishing first derivative by the
/// first non-null higher one (up to the third), the next ones shifting down, all reversed when that derivative
/// points against the chord to a nearby point. `d` is (D1, D2, D3, D4); returns the direction-change flag.
fn adjust_derivative(c: &Geom2dAdaptorCurve, max_derivative: usize, u: f64, d: &mut [Vec2d; 4]) -> Result<bool> {
    const MIN_STEP: f64 = 1e-7;
    const MAX_DERIV_ORDER: i32 = 3;
    const DIVISION_FACTOR: f64 = 1.0e-3;
    let tol = gp::resolution();
    let uinf = c.first_parameter();
    let usup = c.last_parameter();
    let du = if usup >= f64::MAX || uinf <= -f64::MAX { 0.0 } else { usup - uinf };
    let delta = (du * DIVISION_FACTOR).max(MIN_STEP);
    let mut index = 1;
    let mut v;
    loop {
        index += 1;
        v = c.dn(u, index)?;
        if !(v.square_magnitude() <= tol && index < MAX_DERIV_ORDER) {
            break;
        }
    }
    let uu = if u - uinf < delta { u + delta } else { u - delta };
    // std::min(theU, u) / std::max(theU, u).
    let p1 = c.d0(if uu < u { uu } else { u })?;
    let p2 = c.d0(if u < uu { uu } else { u })?;
    let v1 = Vec2d::from_points(&p1, &p2);
    let dir_change = v.dot(&v1) < 0.0;
    let sign = if dir_change { -1.0 } else { 1.0 };
    d[0] = v.multiplied(sign);
    for (i, di) in d.iter_mut().enumerate().take(max_derivative).skip(1) {
        *di = c.dn(u, index + i as i32)?.multiplied(sign);
    }
    Ok(dir_change)
}

/// nbPoints of Geom2dAdaptor_Curve.cxx (NbSamples).
fn nb_points(c: &Curve2d) -> i32 {
    let mut nbs = 20;
    match c {
        Curve2d::Line(_) => nbs = 2,
        Curve2d::Bezier(b) => nbs = 3 + b.nb_poles(),
        Curve2d::BSpline(b) => {
            nbs = b.nb_knots();
            nbs *= b.degree();
            if nbs < 2 {
                nbs = 2;
            }
        }
        Curve2d::Offset(o) => return nbs.max(nb_points(o.basis_curve())),
        Curve2d::Trimmed(t) => return nbs.max(nb_points(t.basis_curve())),
        _ => {}
    }
    if nbs > 300 {
        nbs = 300;
    }
    nbs
}

/// Geom2dAdaptor::MakeCurve for a Geom2dAdaptor_Curve: the Geom2d curve the adaptor shows, trimmed to its bounds
/// when they differ from the curve's (a periodic curve, or bounds inside the curve's: Geom2d_TrimmedCurve(C, f, l,
/// true, false); otherwise the bounds clamped to the curve's with the default trimming). Lines and conics become new
/// curves from the gp values; Bezier, B-spline and offset curves are the loaded handle. Standard_DomainError for an
/// OtherCurve adaptor; the trimmed curve's constructor errors pass through.
pub fn make_curve(hc: &Geom2dAdaptorCurve) -> Result<HCurve2d> {
    let c2d: HCurve2d = match hc.get_type() {
        CurveType::Line => Arc::new(Curve2d::Line(Line2d::from_lin2d(&hc.line()?))),
        CurveType::Circle => Arc::new(Curve2d::Circle(Circle2d::from_circ2d(&hc.circle()?))),
        CurveType::Ellipse => Arc::new(Curve2d::Ellipse(Ellipse2d::from_elips2d(&hc.ellipse()?))),
        CurveType::Parabola => Arc::new(Curve2d::Parabola(Parabola2d::from_parab2d(&hc.parabola()?))),
        CurveType::Hyperbola => Arc::new(Curve2d::Hyperbola(Hyperbola2d::from_hypr2d(&hc.hyperbola()?))),
        CurveType::BezierCurve | CurveType::BSplineCurve | CurveType::OffsetCurve => hc.geom_arc()?.clone(),
        _ => return Err(Error::Domain("Geom2dAdaptor::MakeCurve, OtherCurve")),
    };
    let (hf, hl) = (hc.first_parameter(), hc.last_parameter());
    let (cf, cl) = (c2d.first_parameter(), c2d.last_parameter());
    if hf != cf || hl != cl {
        let t = if c2d.is_periodic() || (hf >= cf && hl <= cl) {
            TrimmedCurve2d::new(c2d, hf, hl, true, false)?
        } else {
            // std::max / std::min.
            let tf = if hf < cf { cf } else { hf };
            let tl = if cl < hl { cl } else { hl };
            TrimmedCurve2d::new(c2d, tf, tl, true, true)?
        };
        return Ok(Arc::new(Curve2d::Trimmed(t)));
    }
    Ok(c2d)
}
