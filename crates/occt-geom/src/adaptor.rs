//! GeomAdaptor_Curve (ModelingData/TKG3d/GeomAdaptor/GeomAdaptor_Curve.hxx/.cxx, with the offset evaluation of
//! Geom/Geom_OffsetCurveUtils.pxx and BSplCLib::Intervals from TKMath/BSplCLib/BSplCLib.cxx): a Geom curve seen
//! through the Adaptor3d_Curve interface, restricted to `[First, Last]`, with OCCT 8's evaluation paths:
//!
//! - lines and conics evaluate the gp value (`gp_Lin`, `gp_Circ`, ...) with ElCLib;
//! - Bezier curves through a BSplCLib_Cache built on the first evaluation (one span, never rebuilt until the curve
//!   is reloaded);
//! - B-spline curves through a BSplCLib_Cache of the current span, rebuilt when the parameter leaves it, except at
//!   exactly `First` / `Last`, which evaluate locally (`LocalD0..LocalDN` on the knots around the end);
//! - offset curves by Geom_OffsetCurveUtils on an adaptor of the basis curve (so the basis evaluates through its
//!   own cache too).
//!
//! Interior mutability: OCCT keeps the cache in a `mutable` handle that const evaluators rebuild; an adaptor is a
//! per-thread evaluation object (algorithms copy it with ShallowCopy for each thread). The port keeps `&self`
//! evaluation, like OCCT, with the cache in a `RefCell`: the adaptor is `Send` (it can move to another thread) but
//! not `Sync` (two threads must not share one cache), which is exactly OCCT's contract. `Clone` is ShallowCopy:
//! the copy shares the geometry (`Arc`) and starts with empty caches.
//!
//! Not ported: OCCT 8's EvalRep hooks (GeomEval_RepCurveDesc; null unless a caller sets an evaluation
//! representation on the curve, and the Geom port has none, so the cache/offset paths always run).
//!
//! Errors: OCCT's explicit throws become `Err` under the same conditions (Load's First > Last + Confusion, the
//! Continuity / NbIntervals / Intervals / Degree / NbPoles / NbKnots / Bezier / BSpline / OffsetCurve throws, the
//! offset evaluation failures). The accessors Line .. Parabola check the type with `Standard_NoSuchObject_Raise_if`,
//! which release OCCT compiles out; `std::get` then throws `std::bad_variant_access`, so they fail there too (not with
//! a Standard_Failure): here `Err(NoSuchObject)`.

use std::cell::{Cell, RefCell};
use std::sync::Arc;

use occt_bspl::bsplclib as bsc;
use occt_bspl::cache::CurveCache;
use occt_gp::{elclib, gp, precision, Circ, Dir, Elips, Hypr, Lin, Parab, Pnt, Vec3, XYZ};

use crate::bspline_curve::{pnt, vec3};
use crate::offset_curve::{frexp_exp, scalbn};
use crate::{
    BSplineCurve, BezierCurve, Curve, CurveD1, CurveD2, CurveD3, Error, GeomCurve, HCurve, OffsetCurve, Result,
    Shape,
};

/// GeomAbs_CurveType.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CurveType {
    Line,
    Circle,
    Ellipse,
    Hyperbola,
    Parabola,
    BezierCurve,
    BSplineCurve,
    OffsetCurve,
    OtherCurve,
}

impl CurveType {
    /// The OCCT enum value (GeomAbs_Line = 0 ... GeomAbs_OtherCurve = 8).
    pub fn as_i32(self) -> i32 {
        self as i32
    }
}

/// PosTol of GeomAdaptor_Curve.cxx.
const POS_TOL: f64 = precision::p_confusion() / 2.0;

type Cache = RefCell<Option<Box<CurveCache<3>>>>;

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

/// GeomAdaptor_Curve::OffsetData.
#[derive(Debug)]
struct OffsetData {
    basis: Box<GeomAdaptorCurve>,
    offset: f64,
    direction: Dir,
}

/// GeomAdaptor_Curve::CurveDataVariant.
#[derive(Debug)]
enum CurveData {
    None,
    Line(Lin),
    Circle(Circ),
    Ellipse(Elips),
    Hyperbola(Hypr),
    Parabola(Parab),
    Offset(OffsetData),
    Bezier(Cache),
    BSpline(BSplineSlot),
}

/// GeomAdaptor_Curve.
#[derive(Debug)]
pub struct GeomAdaptorCurve {
    curve: Option<HCurve>,
    type_curve: CurveType,
    first: f64,
    last: f64,
    data: CurveData,
}

const _: () = {
    const fn assert_send<T: Send>() {}
    assert_send::<GeomAdaptorCurve>();
};

impl Default for GeomAdaptorCurve {
    /// GeomAdaptor_Curve(): no curve, OtherCurve, [0, 0].
    fn default() -> Self {
        GeomAdaptorCurve { curve: None, type_curve: CurveType::OtherCurve, first: 0.0, last: 0.0, data: CurveData::None }
    }
}

impl Clone for GeomAdaptorCurve {
    /// GeomAdaptor_Curve::ShallowCopy: the geometry is shared, caches start empty, the offset basis adaptor is
    /// shallow-copied too.
    fn clone(&self) -> Self {
        let data = match &self.data {
            CurveData::None => CurveData::None,
            CurveData::Line(l) => CurveData::Line(*l),
            CurveData::Circle(c) => CurveData::Circle(*c),
            CurveData::Ellipse(e) => CurveData::Ellipse(*e),
            CurveData::Hyperbola(h) => CurveData::Hyperbola(*h),
            CurveData::Parabola(p) => CurveData::Parabola(*p),
            CurveData::Offset(o) => {
                CurveData::Offset(OffsetData { basis: o.basis.clone(), offset: o.offset, direction: o.direction })
            }
            CurveData::Bezier(_) => CurveData::Bezier(RefCell::new(None)),
            CurveData::BSpline(_) => CurveData::BSpline(BSplineSlot::new()),
        };
        GeomAdaptorCurve { curve: self.curve.clone(), type_curve: self.type_curve, first: self.first, last: self.last, data }
    }
}

impl GeomAdaptorCurve {
    /// GeomAdaptor_Curve(C): Load(C).
    pub fn new(c: &HCurve) -> Result<GeomAdaptorCurve> {
        let mut a = GeomAdaptorCurve::default();
        a.load(c)?;
        Ok(a)
    }

    /// GeomAdaptor_Curve(C, UFirst, ULast): Load(C, UFirst, ULast).
    pub fn with_bounds(c: &HCurve, u_first: f64, u_last: f64) -> Result<GeomAdaptorCurve> {
        let mut a = GeomAdaptorCurve::default();
        a.load_with_bounds(c, u_first, u_last)?;
        Ok(a)
    }

    /// GeomAdaptor_Curve::Reset.
    pub fn reset(&mut self) {
        self.type_curve = CurveType::OtherCurve;
        self.curve = None;
        self.data = CurveData::None;
        self.first = 0.0;
        self.last = 0.0;
    }

    /// GeomAdaptor_Curve::Load(C): the curve's own bounds.
    pub fn load(&mut self, c: &HCurve) -> Result<()> {
        self.load_impl(c, c.first_parameter(), c.last_parameter())
    }

    /// GeomAdaptor_Curve::Load(C, UFirst, ULast): Standard_ConstructionError when UFirst > ULast + Confusion.
    pub fn load_with_bounds(&mut self, c: &HCurve, u_first: f64, u_last: f64) -> Result<()> {
        if u_first > u_last + precision::confusion() {
            return Err(Error::Construction("GeomAdaptor_Curve::Load"));
        }
        self.load_impl(c, u_first, u_last)
    }

    /// GeomAdaptor_Curve::load. Reloading the same curve (the same `Arc`) only changes the bounds and drops the
    /// span cache; a trimmed curve is replaced by its basis (recursively) through Load(basis, UFirst, ULast), whose
    /// check fails for a periodic trimmed curve with First > Last + Confusion (kept unadjusted by Geom). After such
    /// an error the adaptor is in an unspecified state, as in OCCT.
    fn load_impl(&mut self, c: &HCurve, u_first: f64, u_last: f64) -> Result<()> {
        self.first = u_first;
        self.last = u_last;
        let same = matches!(&self.curve, Some(cur) if Arc::ptr_eq(cur, c));
        if !same {
            self.curve = Some(c.clone());
            self.data = CurveData::None;
            match &**c {
                Curve::Trimmed(t) => {
                    let b = t.basis_curve().clone();
                    self.load_with_bounds(&b, u_first, u_last)?;
                }
                Curve::Circle(ci) => {
                    self.type_curve = CurveType::Circle;
                    self.data = CurveData::Circle(ci.circ());
                }
                Curve::Line(l) => {
                    self.type_curve = CurveType::Line;
                    self.data = CurveData::Line(l.lin());
                }
                Curve::Ellipse(e) => {
                    self.type_curve = CurveType::Ellipse;
                    // gp_Elips's checks are compiled out of release OCCT; Geom_Ellipse's radii satisfy them.
                    self.data = CurveData::Ellipse(
                        Elips::new(*e.position(), e.major_radius(), e.minor_radius())
                            .expect("Geom_Ellipse radii are valid gp_Elips radii"),
                    );
                }
                Curve::Parabola(p) => {
                    self.type_curve = CurveType::Parabola;
                    self.data = CurveData::Parabola(p.parab());
                }
                Curve::Hyperbola(h) => {
                    self.type_curve = CurveType::Hyperbola;
                    self.data = CurveData::Hyperbola(
                        Hypr::new(*h.position(), h.major_radius(), h.minor_radius())
                            .expect("Geom_Hyperbola radii are valid gp_Hypr radii"),
                    );
                }
                Curve::Bezier(_) => {
                    self.type_curve = CurveType::BezierCurve;
                    self.data = CurveData::Bezier(RefCell::new(None));
                }
                Curve::BSpline(_) => {
                    self.type_curve = CurveType::BSplineCurve;
                    self.data = CurveData::BSpline(BSplineSlot::new());
                }
                Curve::Offset(oc) => {
                    self.type_curve = CurveType::OffsetCurve;
                    let mut basis = GeomAdaptorCurve::default();
                    let b = oc.basis_curve().clone();
                    basis.load(&b)?;
                    self.data = CurveData::Offset(OffsetData {
                        basis: Box::new(basis),
                        offset: oc.offset(),
                        direction: *oc.direction(),
                    });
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

    /// GeomAdaptor_Curve::Curve: the loaded curve (the basis of a trimmed curve).
    pub fn curve(&self) -> Option<&HCurve> {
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

    fn geom(&self) -> Result<&Curve> {
        self.curve.as_deref().ok_or(Error::NoSuchObject("GeomAdaptor_Curve: no curve"))
    }
    fn bspline_ref(&self) -> Option<&BSplineCurve> {
        match self.curve.as_deref() {
            Some(Curve::BSpline(b)) if self.type_curve == CurveType::BSplineCurve => Some(b),
            _ => None,
        }
    }
    fn bezier_ref(&self) -> Option<&BezierCurve> {
        match self.curve.as_deref() {
            Some(Curve::Bezier(b)) if self.type_curve == CurveType::BezierCurve => Some(b),
            _ => None,
        }
    }

    /// GeomAdaptor_Curve::LocalContinuity: C(d - m) with m the largest multiplicity of the knots strictly inside
    /// [U1, U2] (CN between two consecutive knots of a non-periodic curve).
    fn local_continuity(&self, u1: f64, u2: f64) -> Result<Shape> {
        let bs = self.bspline_ref().ok_or(Error::NoSuchObject("GeomAdaptor_Curve::LocalContinuity"))?;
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

    /// GeomAdaptor_Curve::Continuity.
    pub fn continuity(&self) -> Result<Shape> {
        match self.type_curve {
            CurveType::BSplineCurve => self.local_continuity(self.first, self.last),
            CurveType::OffsetCurve => match self.offset_curve()?.basis_curve_continuity() {
                Shape::CN => Ok(Shape::CN),
                Shape::C3 => Ok(Shape::C2),
                Shape::C2 => Ok(Shape::C1),
                Shape::C1 => Ok(Shape::C0),
                Shape::G1 => Ok(Shape::G1),
                Shape::G2 => Ok(Shape::G2),
                Shape::C0 => Err(Error::NoSuchObject("GeomAdaptor_Curve::Continuity")),
            },
            CurveType::OtherCurve => Err(Error::NoSuchObject("GeomAdaptor_Curve::Contunuity")),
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

    /// The basis shape and basis adaptor (restricted to this adaptor's bounds) of an offset curve's intervals.
    fn offset_basis_intervals(&self, s: Shape) -> Result<Vec<f64>> {
        let base_s = match s {
            Shape::G1 | Shape::G2 => return Err(Error::Domain("GeomAdaptor_Curve::NbIntervals")),
            Shape::C0 => Shape::C1,
            Shape::C1 => Shape::C2,
            Shape::C2 => Shape::C3,
            _ => Shape::CN,
        };
        let c = GeomAdaptorCurve::with_bounds(self.offset_curve()?.basis_curve(), self.first, self.last)?;
        let nb_basis = c.nb_intervals(base_s)?;
        let mut inner = Vec::new();
        if nb_basis > 1 {
            let rdf = c.intervals(base_s)?;
            for &x in rdf.iter().take(nb_basis as usize) {
                if x > self.first && x < self.last {
                    inner.push(x);
                }
            }
        }
        Ok(inner)
    }

    /// GeomAdaptor_Curve::NbIntervals.
    pub fn nb_intervals(&self, s: Shape) -> Result<i32> {
        match self.type_curve {
            CurveType::BSplineCurve => {
                let bs = self.bspline_ref().expect("B-spline type");
                if (!bs.is_periodic() && s <= self.continuity()?) || s == Shape::C0 {
                    return Ok(1);
                }
                let degree = bs.degree();
                let cont = Self::bspline_cont(s, degree, "GeomAdaptor_Curve::NbIntervals()")?;
                let eps = self.resolution(precision::confusion()).min(precision::p_confusion());
                let (n, _) = bspl_intervals(bs.knots(), bs.multiplicities(), degree, bs.is_periodic(), cont, self.first, self.last, eps, false)?;
                Ok(n)
            }
            CurveType::OffsetCurve => Ok(1 + self.offset_basis_intervals(s)?.len() as i32),
            _ => Ok(1),
        }
    }

    /// GeomAdaptor_Curve::Intervals: the `NbIntervals(S) + 1` bounds (OCCT fills the caller's array `T`).
    pub fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
        match self.type_curve {
            CurveType::BSplineCurve => {
                let bs = self.bspline_ref().expect("B-spline type");
                if (!bs.is_periodic() && s <= self.continuity()?) || s == Shape::C0 {
                    return Ok(vec![self.first, self.last]);
                }
                let degree = bs.degree();
                let cont = Self::bspline_cont(s, degree, "GeomAdaptor_Curve::Intervals()")?;
                let eps = self.resolution(precision::confusion()).min(precision::p_confusion());
                let (_, t) = bspl_intervals(bs.knots(), bs.multiplicities(), degree, bs.is_periodic(), cont, self.first, self.last, eps, true)?;
                Ok(t)
            }
            CurveType::OffsetCurve => {
                let inner = self.offset_basis_intervals(s)?;
                let mut t = Vec::with_capacity(inner.len() + 2);
                t.push(self.first);
                t.extend(inner);
                t.push(self.last);
                Ok(t)
            }
            _ => Ok(vec![self.first, self.last]),
        }
    }

    /// GeomAdaptor_Curve::Trim: an adaptor of the same curve on [First, Last] (Load's check applies).
    pub fn trim(&self, first: f64, last: f64, _tol: f64) -> Result<GeomAdaptorCurve> {
        GeomAdaptorCurve::with_bounds(self.geom_arc()?, first, last)
    }

    fn geom_arc(&self) -> Result<&HCurve> {
        self.curve.as_ref().ok_or(Error::NoSuchObject("GeomAdaptor_Curve: no curve"))
    }

    /// GeomAdaptor_Curve::IsClosed: finite bounds whose points are within Confusion (evaluates through the
    /// adaptor, so it can fail where the offset evaluation fails).
    pub fn is_closed(&self) -> Result<bool> {
        if !precision::is_positive_infinite(self.last) && !precision::is_negative_infinite(self.first) {
            let pd = self.value(self.first)?;
            let pf = self.value(self.last)?;
            return Ok(pd.distance(&pf) <= precision::confusion());
        }
        Ok(false)
    }

    /// GeomAdaptor_Curve::IsPeriodic: the loaded (basis) curve's.
    pub fn is_periodic(&self) -> Result<bool> {
        Ok(self.geom()?.is_periodic())
    }

    /// GeomAdaptor_Curve::Period: `Last - First` of the loaded (basis) curve, periodic or not.
    pub fn period(&self) -> Result<f64> {
        let c = self.geom()?;
        Ok(c.last_parameter() - c.first_parameter())
    }

    /// GeomAdaptor_Curve::Resolution.
    pub fn resolution(&self, r3d: f64) -> f64 {
        match &self.data {
            CurveData::Line(_) => r3d,
            CurveData::Circle(c) => {
                let r = c.radius();
                if r > r3d / 2. {
                    2.0 * (r3d / (2.0 * r)).asin()
                } else {
                    2.0 * std::f64::consts::PI
                }
            }
            CurveData::Ellipse(e) => r3d / e.major_radius(),
            CurveData::Bezier(_) => self.bezier_ref().expect("Bezier type").resolution(r3d),
            CurveData::BSpline(_) => self.bspline_ref().expect("B-spline type").resolution(r3d),
            _ => precision::parametric(r3d),
        }
    }

    /// GeomAdaptor_Curve::Line.
    pub fn line(&self) -> Result<Lin> {
        match &self.data {
            CurveData::Line(l) => Ok(*l),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Curve::Line() - curve is not a Line")),
        }
    }
    /// GeomAdaptor_Curve::Circle.
    pub fn circle(&self) -> Result<Circ> {
        match &self.data {
            CurveData::Circle(c) => Ok(*c),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Curve::Circle() - curve is not a Circle")),
        }
    }
    /// GeomAdaptor_Curve::Ellipse.
    pub fn ellipse(&self) -> Result<Elips> {
        match &self.data {
            CurveData::Ellipse(e) => Ok(*e),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Curve::Ellipse() - curve is not an Ellipse")),
        }
    }
    /// GeomAdaptor_Curve::Hyperbola.
    pub fn hyperbola(&self) -> Result<Hypr> {
        match &self.data {
            CurveData::Hyperbola(h) => Ok(*h),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Curve::Hyperbola() - curve is not a Hyperbola")),
        }
    }
    /// GeomAdaptor_Curve::Parabola.
    pub fn parabola(&self) -> Result<Parab> {
        match &self.data {
            CurveData::Parabola(p) => Ok(*p),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Curve::Parabola() - curve is not a Parabola")),
        }
    }

    /// GeomAdaptor_Curve::Degree (Bezier and B-spline only).
    pub fn degree(&self) -> Result<i32> {
        if let Some(b) = self.bezier_ref() {
            Ok(b.degree())
        } else if let Some(b) = self.bspline_ref() {
            Ok(b.degree())
        } else {
            Err(Error::NoSuchObject("GeomAdaptor_Curve::Degree"))
        }
    }
    /// GeomAdaptor_Curve::IsRational.
    pub fn is_rational(&self) -> bool {
        if let Some(b) = self.bspline_ref() {
            b.is_rational()
        } else if let Some(b) = self.bezier_ref() {
            b.is_rational()
        } else {
            false
        }
    }
    /// GeomAdaptor_Curve::NbPoles (Bezier and B-spline only).
    pub fn nb_poles(&self) -> Result<i32> {
        if let Some(b) = self.bezier_ref() {
            Ok(b.nb_poles())
        } else if let Some(b) = self.bspline_ref() {
            Ok(b.nb_poles())
        } else {
            Err(Error::NoSuchObject("GeomAdaptor_Curve::NbPoles"))
        }
    }
    /// GeomAdaptor_Curve::NbKnots (B-spline only).
    pub fn nb_knots(&self) -> Result<i32> {
        self.bspline_ref().map(|b| b.nb_knots()).ok_or(Error::NoSuchObject("GeomAdaptor_Curve::NbKnots"))
    }
    /// GeomAdaptor_Curve::Bezier.
    pub fn bezier(&self) -> Result<&BezierCurve> {
        self.bezier_ref().ok_or(Error::NoSuchObject("GeomAdaptor_Curve::Bezier"))
    }
    /// GeomAdaptor_Curve::BSpline.
    pub fn bspline(&self) -> Result<&BSplineCurve> {
        self.bspline_ref().ok_or(Error::NoSuchObject("GeomAdaptor_Curve::BSpline"))
    }
    /// GeomAdaptor_Curve::OffsetCurve.
    pub fn offset_curve(&self) -> Result<&OffsetCurve> {
        match self.curve.as_deref() {
            Some(Curve::Offset(o)) if self.type_curve == CurveType::OffsetCurve => Ok(o),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Curve::OffsetCurve")),
        }
    }

    // ------------------------------------------------------------------------------------------- evaluation

    /// GeomAdaptor_Curve::RebuildCache (Bezier / B-spline).
    fn rebuild_cache(&self, cache: &Cache, u: f64) -> Result<()> {
        let mut slot = cache.borrow_mut();
        if let Some(bz) = self.bezier_ref() {
            let deg = bz.degree();
            let flat = bsc::flat_bezier_knots(deg);
            let c = slot.get_or_insert_with(|| Box::new(CurveCache::new(deg, false, flat, bz.is_rational())));
            c.build_cache(u, flat, bz.poles(), bz.weights_opt())?;
        } else if let Some(bs) = self.bspline_ref() {
            let flat = bs.knot_sequence();
            let c = slot
                .get_or_insert_with(|| Box::new(CurveCache::new(bs.degree(), bs.is_periodic(), flat, bs.is_rational())));
            c.build_cache(u, flat, bs.poles(), bs.weights_opt())?;
        }
        Ok(())
    }

    /// The Bezier cache, built on first use (it is never checked for validity: one span).
    fn bezier_cache<'a>(&self, cache: &'a Cache, u: f64) -> Result<std::cell::Ref<'a, CurveCache<3>>> {
        if cache.borrow().is_none() {
            self.rebuild_cache(cache, u)?;
        }
        Ok(std::cell::Ref::map(cache.borrow(), |c| &**c.as_ref().expect("cache built")))
    }

    /// The B-spline span cache valid at `u` (rebuilt when `u` leaves the cached span).
    fn bspline_cache<'a>(&self, cache: &'a Cache, u: f64) -> Result<std::cell::Ref<'a, CurveCache<3>>> {
        let valid = matches!(cache.borrow().as_ref(), Some(c) if c.is_cache_valid(u));
        if !valid {
            self.rebuild_cache(cache, u)?;
        }
        Ok(std::cell::Ref::map(cache.borrow(), |c| &**c.as_ref().expect("cache built")))
    }

    #[inline]
    fn with_bspline_cache<R>(&self, slot: &BSplineSlot, u: f64, f: impl FnOnce(&CurveCache<3>) -> R) -> Result<R> {
        let bs = self.bspline_ref().expect("B-spline type");
        if let Some(c) = bs.span_cache(u, &slot.last_slot)? {
            return Ok(f(c));
        }
        Ok(f(&*self.bspline_cache(&slot.fallback, u)?))
    }

    /// GeomAdaptor_Curve::IsBoundary: at exactly First or Last of a B-spline, the knot span (start, finish) for the
    /// local evaluation.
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

    /// GeomAdaptor_Curve::EvalD0 (Value / D0).
    pub fn d0(&self, u: f64) -> Result<Pnt> {
        match &self.data {
            CurveData::Line(l) => Ok(elclib::value_lin(u, l)),
            CurveData::Circle(c) => Ok(elclib::value_circ(u, c)),
            CurveData::Ellipse(e) => Ok(elclib::value_elips(u, e)),
            CurveData::Hyperbola(h) => Ok(elclib::value_hypr(u, h)),
            CurveData::Parabola(p) => Ok(elclib::value_parab(u, p)),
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
                let mut p = b.p;
                if !calculate_d0(&mut p, &b.d1, o.direction.xyz(), o.offset) {
                    return Err(Error::UndefinedValue);
                }
                Ok(p)
            }
            CurveData::None => self.geom()?.d0(u),
        }
    }

    /// Adaptor3d_Curve::Value.
    #[inline]
    pub fn value(&self, u: f64) -> Result<Pnt> {
        self.d0(u)
    }

    /// GeomAdaptor_Curve::EvalD1.
    pub fn d1(&self, u: f64) -> Result<CurveD1> {
        let (p, d1) = match &self.data {
            CurveData::Line(l) => elclib::d1_lin(u, l),
            CurveData::Circle(c) => elclib::d1_circ(u, c),
            CurveData::Ellipse(e) => elclib::d1_elips(u, e),
            CurveData::Hyperbola(h) => elclib::d1_hypr(u, h),
            CurveData::Parabola(p) => elclib::d1_parab(u, p),
            CurveData::Bezier(cache) => {
                let (p, v) = self.bezier_cache(cache, u)?.d1(u);
                (pnt(p), vec3(v))
            }
            CurveData::BSpline(cache) => {
                if let Some((s, f)) = self.is_boundary(u) {
                    return self.bspline_ref().expect("B-spline type").local_d1(u, s, f);
                }
                let (p, v) = self.with_bspline_cache(cache, u, |c| c.d1(u))?;
                (pnt(p), vec3(v))
            }
            CurveData::Offset(o) => {
                let b = o.basis.d2(u)?;
                let (mut p, mut d1) = (b.p, b.d1);
                if !calculate_d1(&mut p, &mut d1, &b.d2, o.direction.xyz(), o.offset) {
                    return Err(Error::UndefinedDerivative);
                }
                (p, d1)
            }
            CurveData::None => return self.geom()?.d1(u),
        };
        Ok(CurveD1 { p, d1 })
    }

    /// GeomAdaptor_Curve::EvalD2.
    pub fn d2(&self, u: f64) -> Result<CurveD2> {
        let zero = Vec3::new(0., 0., 0.);
        let (p, d1, d2) = match &self.data {
            CurveData::Line(l) => {
                let (p, v) = elclib::d1_lin(u, l);
                (p, v, zero)
            }
            CurveData::Circle(c) => elclib::d2_circ(u, c),
            CurveData::Ellipse(e) => elclib::d2_elips(u, e),
            CurveData::Hyperbola(h) => elclib::d2_hypr(u, h),
            CurveData::Parabola(p) => elclib::d2_parab(u, p),
            CurveData::Bezier(cache) => {
                let (p, v1, v2) = self.bezier_cache(cache, u)?.d2(u);
                (pnt(p), vec3(v1), vec3(v2))
            }
            CurveData::BSpline(cache) => {
                if let Some((s, f)) = self.is_boundary(u) {
                    return self.bspline_ref().expect("B-spline type").local_d2(u, s, f);
                }
                let (p, v1, v2) = self.with_bspline_cache(cache, u, |c| c.d2(u))?;
                (pnt(p), vec3(v1), vec3(v2))
            }
            CurveData::Offset(o) => {
                let b = o.basis.d3(u)?;
                let (mut p, mut d1, mut d2, mut d3) = (b.p, b.d1, b.d2, b.d3);
                let mut dir_change = false;
                if d1.square_magnitude() <= gp::resolution() {
                    let mut dummy = Vec3::default();
                    dir_change = adjust_derivative(&o.basis, 3, u, &mut d1, &mut d2, &mut d3, &mut dummy)?;
                }
                if !calculate_d2(&mut p, &mut d1, &mut d2, &d3, o.direction.xyz(), o.offset, dir_change) {
                    return Err(Error::UndefinedDerivative);
                }
                (p, d1, d2)
            }
            CurveData::None => return self.geom()?.d2(u),
        };
        Ok(CurveD2 { p, d1, d2 })
    }

    /// GeomAdaptor_Curve::EvalD3.
    pub fn d3(&self, u: f64) -> Result<CurveD3> {
        let zero = Vec3::new(0., 0., 0.);
        let (p, d1, d2, d3) = match &self.data {
            CurveData::Line(l) => {
                let (p, v) = elclib::d1_lin(u, l);
                (p, v, zero, zero)
            }
            CurveData::Circle(c) => elclib::d3_circ(u, c),
            CurveData::Ellipse(e) => elclib::d3_elips(u, e),
            CurveData::Hyperbola(h) => elclib::d3_hypr(u, h),
            CurveData::Parabola(pa) => {
                let (p, v1, v2) = elclib::d2_parab(u, pa);
                (p, v1, v2, zero)
            }
            CurveData::Bezier(cache) => {
                let (p, v1, v2, v3) = self.bezier_cache(cache, u)?.d3(u);
                (pnt(p), vec3(v1), vec3(v2), vec3(v3))
            }
            CurveData::BSpline(cache) => {
                if let Some((s, f)) = self.is_boundary(u) {
                    return self.bspline_ref().expect("B-spline type").local_d3(u, s, f);
                }
                let (p, v1, v2, v3) = self.with_bspline_cache(cache, u, |c| c.d3(u))?;
                (pnt(p), vec3(v1), vec3(v2), vec3(v3))
            }
            CurveData::Offset(o) => {
                let b = o.basis.d3(u)?;
                let mut d4 = o.basis.dn(u, 4)?;
                let (mut p, mut d1, mut d2, mut d3) = (b.p, b.d1, b.d2, b.d3);
                let mut dir_change = false;
                if d1.square_magnitude() <= gp::resolution() {
                    dir_change = adjust_derivative(&o.basis, 4, u, &mut d1, &mut d2, &mut d3, &mut d4)?;
                }
                if !calculate_d3(&mut p, &mut d1, &mut d2, &mut d3, &d4, o.direction.xyz(), o.offset, dir_change) {
                    return Err(Error::UndefinedDerivative);
                }
                (p, d1, d2, d3)
            }
            CurveData::None => return self.geom()?.d3(u),
        };
        Ok(CurveD3 { p, d1, d2, d3 })
    }

    /// GeomAdaptor_Curve::EvalDN. Lines and conics follow ElCLib (no check on N: N <= 0 gives a zero vector or the
    /// conic's formula); Bezier and B-spline curves raise for N < 1 like Geom; offset curves use D1..D3 for
    /// N = 1..3 and the basis adaptor's DN otherwise.
    pub fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        match &self.data {
            CurveData::Line(l) => Ok(elclib::dn_lin(u, l, n)),
            CurveData::Circle(c) => Ok(elclib::dn_circ(u, c, n)),
            CurveData::Ellipse(e) => Ok(elclib::dn_elips(u, e, n)),
            CurveData::Hyperbola(h) => Ok(elclib::dn_hypr(u, h, n)),
            CurveData::Parabola(p) => Ok(elclib::dn_parab(u, p, n)),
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

/// Geom_OffsetCurveUtils::EvaluateDN for N = 3 as OCCT 8 writes it: `EvaluateD3(U, ..., aPnt, aDummy, aDummy, DN)`
/// passes one vector as both D1 and D2. EvaluateD3 stores the basis D1 and then the basis D2 into it, so the
/// singularity test, AdjustDerivative (whose last write to it is the higher derivative it puts in D2) and
/// CalculateD3 all see the second derivative where the first belongs. The third derivative returned is
/// therefore not the offset curve's (and fails where the basis D2 is parallel to the offset direction, e.g. on
/// lines); ported as is, since it is what GeomAdaptor_Curve::DN(U, 3) returns.
fn offset_dn3_aliased(o: &OffsetData, u: f64) -> Result<Vec3> {
    let b = o.basis.d3(u)?;
    let mut p = b.p;
    let mut alias = b.d2;
    let mut d3 = b.d3;
    let mut d4 = o.basis.dn(u, 4)?;
    let mut dir_change = false;
    if alias.square_magnitude() <= gp::resolution() {
        let (mut w1, mut w2) = (alias, alias);
        dir_change = adjust_derivative(&o.basis, 4, u, &mut w1, &mut w2, &mut d3, &mut d4)?;
        alias = w2;
    }
    let (mut a1, mut a2) = (alias, alias);
    if !calculate_d3(&mut p, &mut a1, &mut a2, &mut d3, &d4, o.direction.xyz(), o.offset, dir_change) {
        return Err(Error::UndefinedDerivative);
    }
    Ok(d3)
}

// ---------------------------------------------------------------------------------------------- BSplCLib::Intervals

/// BSplCLib::Intervals: the number of intervals of continuity `continuity` of a B-spline on [first, last], and
/// (when `fill`) their `n + 1` bounds. The fill loops keep OCCT's running index.
#[allow(clippy::too_many_arguments, clippy::explicit_counter_loop)]
pub(crate) fn bspl_intervals(
    knots: &[f64],
    mults: &[i32],
    degree: i32,
    periodic: bool,
    continuity: i32,
    first: f64,
    last: f64,
    tolerance: f64,
    fill: bool,
) -> Result<(i32, Vec<f64>)> {
    let first_index = if periodic { 1 } else { bsc::first_u_knot_index(degree, mults) };
    let last_index = if periodic { knots.len() as i32 } else { bsc::last_u_knot_index(degree, mults) };
    // aNewKnots, 1-based through nk().
    let mut new_knots: Vec<f64> = Vec::with_capacity((last_index - first_index + 1).max(0) as usize);
    for index in first_index..=last_index {
        if mults[(index - 1) as usize] > (degree - continuity) || index == first_index || index == last_index {
            new_knots.push(knots[(index - 1) as usize]);
        }
    }
    let nb_new = new_knots.len() as i32;
    let nk = |i: i32| new_knots[(i - 1) as usize];

    let mut cur_first = first;
    let mut cur_last = last;
    let mut period = 0.0;
    let mut first_period = 0;
    let mut last_period = 0;
    if periodic {
        let lower = knots[0];
        let upper = knots[knots.len() - 1];
        period = upper - lower;
        while cur_first < lower {
            cur_first += period;
            first_period -= 1;
        }
        while cur_last < lower {
            cur_last += period;
            last_period -= 1;
        }
        while cur_first >= upper {
            cur_first -= period;
            first_period += 1;
        }
        while cur_last >= upper {
            cur_last -= period;
            last_period += 1;
        }
    }
    // LocateParameter(Degree, Knots, Mults, U, false, 1, NbNewKnots, ...): the non-periodic distinct-knot overload.
    let (mut index1, _) = bsc::locate_parameter_knots(&new_knots, cur_first, false, 1, nb_new);
    let (mut index2, _) = bsc::locate_parameter_knots(&new_knots, cur_last, false, 1, nb_new);
    if index1 < nb_new && (nk(index1 + 1) - cur_first).abs() < tolerance {
        index1 += 1;
    }
    if nb_new != 0 && (nk(index2) - cur_last).abs() < tolerance {
        index2 -= 1;
    }
    let nb_intervals = index2 - index1 + 1 + (last_period - first_period) * (nb_new - 1);
    if !fill {
        return Ok((nb_intervals, Vec::new()));
    }
    if nb_intervals < 0 {
        // OCCT would resize the array to a negative length (not reached under Load's First <= Last check).
        return Err(Error::Range("BSplCLib::Intervals"));
    }
    let mut t = vec![0.0; nb_intervals as usize + 1];
    // 1-based writes like OCCT's ChangeValue.
    let mut set = |i: i32, v: f64| t[(i - 1) as usize] = v;
    if periodic && last_period != first_period {
        let mut index = 1;
        for i in index1..nb_new {
            set(index, nk(i) + first_period as f64 * period);
            index += 1;
        }
        for period_num in first_period + 1..last_period {
            for i in 1..nb_new {
                set(index, nk(i) + period_num as f64 * period);
                index += 1;
            }
        }
        for i in 1..=index2 {
            set(index, nk(i) + last_period as f64 * period);
            index += 1;
        }
    } else {
        let mut index = 1;
        for i in index1..=index2 {
            set(index, nk(i) + first_period as f64 * period);
            index += 1;
        }
    }
    set(1, first);
    set(nb_intervals + 1, last);
    Ok((nb_intervals, t))
}

// ---------------------------------------------------------------------------------------------- Geom_OffsetCurveUtils
// The Calculate* helpers are private to offset_curve.rs (whose owner keeps them there); these are copies with the
// same operation order, and AdjustDerivative here evaluates the basis through its adaptor, as OCCT's template does
// when instantiated with GeomAdaptor_Curve.

const TOL: f64 = gp::resolution();

/// libstdc++ `std::hypot(x, y, z)` (__hypot3: scale by the largest magnitude).
fn hypot3(x: f64, y: f64, z: f64) -> f64 {
    let (x, y, z) = (x.abs(), y.abs(), z.abs());
    let a = if x < y {
        if y < z {
            z
        } else {
            y
        }
    } else if x < z {
        z
    } else {
        x
    };
    if a != 0.0 {
        a * ((x / a) * (x / a) + (y / a) * (y / a) + (z / a) * (z / a)).sqrt()
    } else {
        0.0
    }
}

/// Geom_OffsetCurveUtils::CalculateD0.
#[inline]
fn calculate_d0(value: &mut Pnt, d1: &Vec3, dir: XYZ, offset: f64) -> bool {
    let mut ndir = d1.xyz().crossed(dir);
    let r = ndir.modulus();
    if r <= TOL {
        return false;
    }
    ndir.multiply(offset / r);
    value.0 += ndir;
    true
}

/// Geom_OffsetCurveUtils::CalculateD1.
#[inline]
fn calculate_d1(value: &mut Pnt, d1: &mut Vec3, d2: &Vec3, dir: XYZ, offset: f64) -> bool {
    let mut ndir = d1.xyz().crossed(dir);
    let mut dndir = d2.xyz().crossed(dir);
    let r2 = ndir.square_modulus();
    let r = r2.sqrt();
    let r3 = r * r2;
    let dr = ndir.dot(dndir);
    if r3 <= TOL {
        if r2 <= TOL {
            return false;
        }
        dndir.multiply(r);
        dndir.subtract(ndir.multiplied(dr / r));
        dndir.multiply(offset / r2);
    } else {
        dndir.multiply(offset / r);
        dndir.subtract(ndir.multiplied(offset * dr / r3));
    }
    ndir.multiply(offset / r);
    value.0 += ndir;
    d1.0 += dndir;
    true
}

/// Geom_OffsetCurveUtils::CalculateD2.
#[inline]
fn calculate_d2(value: &mut Pnt, d1: &mut Vec3, d2: &mut Vec3, d3: &Vec3, dir: XYZ, offset: f64, dir_change: bool) -> bool {
    let mut ndir = d1.xyz().crossed(dir);
    let mut dndir = d2.xyz().crossed(dir);
    let mut d2ndir = d3.xyz().crossed(dir);
    let r2 = ndir.square_modulus();
    let r = r2.sqrt();
    let r3 = r2 * r;
    let mut r4 = r2 * r2;
    let r5 = r3 * r2;
    let dr = ndir.dot(dndir);
    let d2r = ndir.dot(d2ndir) + dndir.dot(dndir);
    if r5 <= TOL {
        if r4 <= TOL {
            return false;
        }
        r4 = r2 * r2;
        d2ndir.subtract(dndir.multiplied(2.0 * dr / r2));
        d2ndir += ndir.multiplied(((3.0 * dr * dr) / r4) - (d2r / r2));
        d2ndir.multiply(offset / r);
        dndir.multiply(r);
        dndir.subtract(ndir.multiplied(dr / r));
        dndir.multiply(offset / r2);
    } else {
        d2ndir.multiply(offset / r);
        d2ndir.subtract(dndir.multiplied(2.0 * offset * dr / r3));
        d2ndir += ndir.multiplied(offset * (((3.0 * dr * dr) / r5) - (d2r / r3)));
        dndir.multiply(offset / r);
        dndir.subtract(ndir.multiplied(offset * dr / r3));
    }
    ndir.multiply(offset / r);
    value.0 += ndir;
    d1.0 += dndir;
    if dir_change {
        d2.reverse();
    }
    d2.0 += d2ndir;
    true
}

/// Geom_OffsetCurveUtils::CalculateD3.
#[allow(clippy::too_many_arguments)]
#[inline]
fn calculate_d3(
    value: &mut Pnt,
    d1: &mut Vec3,
    d2: &mut Vec3,
    d3: &mut Vec3,
    d4: &Vec3,
    dir: XYZ,
    offset: f64,
    dir_change: bool,
) -> bool {
    let mut n = d1.xyz().crossed(dir);
    let mut n1 = d2.xyz().crossed(dir);
    let mut n2 = d3.xyz().crossed(dir);
    let mut n3 = d4.xyz().crossed(dir);
    if hypot3(n.x, n.y, n.z) <= TOL {
        return false;
    }
    let max_c = n.x.abs().max(n.y.abs()).max(n.z.abs());
    if !max_c.is_finite() {
        return false;
    }
    let e = frexp_exp(max_c);
    for v in [&mut n, &mut n1, &mut n2, &mut n3] {
        v.x = scalbn(v.x, -e);
        v.y = scalbn(v.y, -e);
        v.z = scalbn(v.z, -e);
    }
    let r2 = n.square_modulus();
    let r = r2.sqrt();
    let r3 = r2 * r;
    let r5 = r3 * r2;
    let r7 = r5 * r2;
    let dot1 = n.dot(n1);
    let dot2 = n.dot(n2) + n1.dot(n1);
    let dot3 = n.dot(n3) + 3.0 * n1.dot(n2);
    n3.divide(r);
    n3.subtract(n2.multiplied(3.0 * dot1 / r3));
    n3.subtract(n1.multiplied(3.0 * dot2 / r3 - 9.0 * dot1 * dot1 / r5));
    n3 += n.multiplied(9.0 * dot1 * dot2 / r5 - 15.0 * dot1 * dot1 * dot1 / r7 - dot3 / r3);
    n3.multiply(offset);
    n2.divide(r);
    n2.subtract(n1.multiplied(2.0 * dot1 / r3));
    n2 += n.multiplied((3.0 * dot1 * dot1 / r5) - (dot2 / r3));
    n2.multiply(offset);
    n1.multiply(offset / r);
    n1.subtract(n.multiplied(offset * dot1 / r3));
    n.multiply(offset / r);
    value.0 += n;
    d1.0 += n1;
    d2.0 += n2;
    if dir_change {
        d3.reverse();
    }
    d3.0 += n3;
    true
}

/// Geom_OffsetCurveUtils::AdjustDerivative on the basis adaptor: replaces a vanishing first derivative by the first
/// non-null higher one, oriented along the curve. Returns `dir_change`.
fn adjust_derivative(
    c: &GeomAdaptorCurve,
    max_derivative: i32,
    u: f64,
    d1: &mut Vec3,
    d2: &mut Vec3,
    d3: &mut Vec3,
    d4: &mut Vec3,
) -> Result<bool> {
    const MIN_STEP: f64 = 1e-7;
    const MAX_DERIV_ORDER: i32 = 3;
    const DIVISION_FACTOR: f64 = 1.0e-3;
    let uinf = c.first_parameter();
    let usup = c.last_parameter();
    let du = if usup >= f64::MAX || uinf <= -f64::MAX { 0.0 } else { usup - uinf };
    let delta = (du * DIVISION_FACTOR).max(MIN_STEP);
    let mut index = 1;
    let mut v;
    loop {
        index += 1;
        v = c.dn(u, index)?;
        if !(v.square_magnitude() <= TOL && index < MAX_DERIV_ORDER) {
            break;
        }
    }
    let uu = if u - uinf < delta { u + delta } else { u - delta };
    // std::min(theU, u) / std::max(theU, u).
    let p1 = c.d0(if uu < u { uu } else { u })?;
    let p2 = c.d0(if u < uu { uu } else { u })?;
    let v1 = Vec3::from_points(&p1, &p2);
    let dir_change = v.dot(&v1) < 0.0;
    let sign = if dir_change { -1.0 } else { 1.0 };
    *d1 = v * sign;
    for i in 1..max_derivative {
        let dn = c.dn(u, index + i)? * sign;
        match i {
            1 => *d2 = dn,
            2 => *d3 = dn,
            _ => *d4 = dn,
        }
    }
    Ok(dir_change)
}
