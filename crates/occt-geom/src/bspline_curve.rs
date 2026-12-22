//! Geom_BSplineCurve (Geom_BSplineCurve.cxx, Geom_BSplineCurve_1.cxx).
//!
//! Evaluation calls BSplCLib directly, as Geom does in OCCT 8 (no cache: the cache lives in GeomAdaptor_Curve).
//! OCCT 8's optional "evaluation representation" (`SetEvalRepresentation`, GeomEval_RepCurveDesc) is not ported:
//! it is empty unless a caller sets one, and then evaluation is the representation's.
//!
//! Indices that cross the API (poles, knots, multiplicities) are 1-based like OCCT's.

use std::cell::Cell;
use std::sync::OnceLock;

use occt_bspl::bsplclib::{self as bsc, BSplKnotDistribution};
use occt_bspl::cache::{CacheParams, CurveCache};
use occt_bspl::MAX_DEGREE;
use occt_gp::{elclib, gp, precision, Pnt, Trsf, Vec3};

use crate::util::{epsilon, SpanCacheTable};
use crate::{CurveD1, CurveD2, CurveD3, Error, GeomCurve, Result, Shape};

/// Geom_BSplineCurve.
#[derive(Clone, Debug)]
pub struct BSplineCurve {
    poles: Vec<Pnt>,
    /// The weights when rational (OCCT keeps unit weights otherwise and passes `NoWeights` to BSplCLib).
    weights: Option<Vec<f64>>,
    knots: Vec<f64>,
    flat_knots: Vec<f64>,
    mults: Vec<i32>,
    deg: i32,
    periodic: bool,
    knot_set: BSplKnotDistribution,
    smooth: Shape,
    /// myMaxDerivInv, computed on the first Resolution call (OCCT's myMaxDerivInvOk cache).
    max_deriv_inv: OnceLock<f64>,
    /// Shared per-span Taylor polynomial caches built lazily on first evaluation of each span.
    span_caches: SpanCacheTable<Box<CurveCache<3>>>,
}

impl PartialEq for BSplineCurve {
    fn eq(&self, o: &Self) -> bool {
        self.poles == o.poles
            && self.weights == o.weights
            && self.knots == o.knots
            && self.mults == o.mults
            && self.deg == o.deg
            && self.periodic == o.periodic
    }
}

#[inline(always)]
pub(crate) fn pnt(c: [f64; 3]) -> Pnt {
    Pnt::new(c[0], c[1], c[2])
}
#[inline(always)]
pub(crate) fn vec3(c: [f64; 3]) -> Vec3 {
    Vec3::new(c[0], c[1], c[2])
}

/// CheckCurveData (Geom_BSplineCurve.cxx). Explicit throws: they hold in release OCCT.
pub(crate) fn check_curve_data(npoles: usize, knots: &[f64], mults: &[i32], degree: i32, periodic: bool) -> Result<()> {
    if degree < 1 || degree > MAX_DEGREE as i32 {
        return Err(Error::Construction("BSpline curve: invalid degree"));
    }
    if npoles < 2 {
        return Err(Error::Construction("BSpline curve: at least 2 poles required"));
    }
    if knots.len() != mults.len() {
        return Err(Error::Construction("BSpline curve: Knot and Mult array size mismatch"));
    }
    for i in 0..knots.len().saturating_sub(1) {
        if knots[i + 1] - knots[i] <= epsilon(knots[i].abs()) {
            return Err(Error::Construction("BSpline curve: Knots interval values too close"));
        }
    }
    if npoles as i32 != bsc::nb_poles(degree, periodic, mults) {
        return Err(Error::Construction("BSpline curve: # Poles and degree mismatch"));
    }
    Ok(())
}

/// `Rational(Weights)`: are two consecutive weights more than gp::Resolution apart?
pub(crate) fn weights_rational(w: &[f64]) -> bool {
    for i in 0..w.len().saturating_sub(1) {
        if (w[i] - w[i + 1]).abs() > gp::resolution() {
            return true;
        }
    }
    false
}

/// `std::nextafter(x, toward)`.
pub(crate) fn nextafter(x: f64, toward: f64) -> f64 {
    if x.is_nan() || toward.is_nan() {
        return x + toward;
    }
    if x == toward {
        return toward;
    }
    if x < toward {
        x.next_up()
    } else {
        x.next_down()
    }
}

impl BSplineCurve {
    /// Geom_BSplineCurve(Poles, Knots, Mults, Degree, Periodic): a non-rational curve.
    pub fn new(poles: Vec<Pnt>, knots: Vec<f64>, mults: Vec<i32>, degree: i32, periodic: bool) -> Result<BSplineCurve> {
        check_curve_data(poles.len(), &knots, &mults, degree, periodic)?;
        let mut c = BSplineCurve::raw(poles, None, knots, mults, degree, periodic);
        c.update_knots();
        Ok(c)
    }

    /// Geom_BSplineCurve(Poles, Weights, Knots, Mults, Degree, Periodic, CheckRational): rational unless
    /// `check_rational` finds all weights equal (within gp::Resolution).
    pub fn new_rational(
        poles: Vec<Pnt>,
        weights: Vec<f64>,
        knots: Vec<f64>,
        mults: Vec<i32>,
        degree: i32,
        periodic: bool,
        check_rational: bool,
    ) -> Result<BSplineCurve> {
        check_curve_data(poles.len(), &knots, &mults, degree, periodic)?;
        if weights.len() != poles.len() {
            return Err(Error::Construction("Geom_BSplineCurve: Weights and Poles array size mismatch"));
        }
        if weights.iter().any(|&w| w <= gp::resolution()) {
            return Err(Error::Construction("Geom_BSplineCurve: Weights values too small"));
        }
        let rational = if check_rational { weights_rational(&weights) } else { true };
        let mut c = BSplineCurve::raw(poles, if rational { Some(weights) } else { None }, knots, mults, degree, periodic);
        c.update_knots();
        Ok(c)
    }

    fn raw(poles: Vec<Pnt>, weights: Option<Vec<f64>>, knots: Vec<f64>, mults: Vec<i32>, deg: i32, periodic: bool) -> BSplineCurve {
        BSplineCurve {
            poles,
            weights,
            knots,
            flat_knots: Vec::new(),
            mults,
            deg,
            periodic,
            knot_set: BSplKnotDistribution::NonUniform,
            smooth: Shape::C0,
            max_deriv_inv: OnceLock::new(),
            span_caches: SpanCacheTable::new(),
        }
    }

    /// Geom_BSplineCurve::MaxDegree.
    pub fn max_degree() -> i32 {
        MAX_DEGREE as i32
    }

    /// Returns the shared Taylor polynomial cache for the span containing `u` (0-ULP identical to
    /// `CurveCache::build_cache`), using `last_slot` for O(1) same-span hits.
    #[inline]
    pub fn span_cache(&self, u: f64, last_slot: &Cell<usize>) -> Result<Option<&CurveCache<3>>> {
        let prev = last_slot.get();
        if prev != usize::MAX {
            if let Some(slots) = self.span_caches.slots_if_init() {
                if let Some(c) = slots.get(prev).and_then(|s| s.get()) {
                    if c.is_cache_valid(u) {
                        return Ok(Some(c));
                    }
                }
            }
        }
        self.span_cache_slow(u, last_slot)
    }

    fn span_cache_slow(&self, u: f64, last_slot: &Cell<usize>) -> Result<Option<&CurveCache<3>>> {
        let flat = &self.flat_knots;
        let span_min = 1 + self.deg;
        let span_max = flat.len() as i32 - self.deg - 1;
        let nb_slots = (span_max - span_min + 1).max(0) as usize;
        if nb_slots == 0 || nb_slots > 4096 {
            return Ok(None);
        }
        let mut params = CacheParams::new(self.deg, self.periodic, flat);
        let np = params.periodic_normalization(u);
        params.locate_parameter(np, flat);
        let slot = (params.span_index - span_min) as usize;
        if slot >= nb_slots {
            return Ok(None);
        }
        let slots = self.span_caches.slots(nb_slots);
        if let Some(c) = slots[slot].get() {
            last_slot.set(slot);
            return Ok(Some(c));
        }
        let mut c = Box::new(CurveCache::new(self.deg, self.periodic, flat, self.is_rational()));
        c.build_cache(u, flat, &self.poles, self.weights.as_deref())?;
        let _ = slots[slot].set(c);
        last_slot.set(slot);
        Ok(slots[slot].get().map(|b| &**b))
    }

    /// updateKnots: knot distribution, flat knots, continuity.
    fn update_knots(&mut self) {
        self.max_deriv_inv = OnceLock::new();
        self.span_caches.clear();
        let (set, max_knot_mult) = bsc::knot_analysis(self.deg, self.periodic, &self.knots, &self.mults);
        self.knot_set = set;
        if set == BSplKnotDistribution::Uniform && !self.periodic {
            self.flat_knots = self.knots.clone();
        } else {
            let n = bsc::knot_sequence_length(&self.mults, self.deg, self.periodic) as usize;
            self.flat_knots = vec![0.0; n];
            bsc::knot_sequence(&self.knots, &self.mults, self.deg, self.periodic, &mut self.flat_knots);
        }
        self.smooth = if max_knot_mult == 0 {
            Shape::CN
        } else {
            match self.deg - max_knot_mult {
                0 => Shape::C0,
                1 => Shape::C1,
                2 => Shape::C2,
                _ => Shape::C3,
            }
        };
    }

    /// The `Weights()` pointer OCCT passes to BSplCLib (None = NoWeights).
    #[inline(always)]
    pub fn weights_opt(&self) -> Option<&[f64]> {
        self.weights.as_deref()
    }

    /// PeriodicNormalization: brings a parameter of a periodic curve into [First, Last].
    pub fn periodic_normalization(&self, mut p: f64) -> f64 {
        if !self.periodic {
            return p;
        }
        let d = self.deg as usize;
        let first = self.flat_knots[d];
        let last = self.flat_knots[self.flat_knots.len() - 1 - d];
        if p >= first && p <= last {
            return p;
        }
        let period = last - first;
        let nb = ((p - first) / period).floor();
        if nb != 0.0 {
            p -= nb * period;
        }
        if p > last {
            let np = p - period;
            p = if np == p { nextafter(np, first) } else { np };
        } else if p < first {
            let np = p + period;
            p = if np == p { nextafter(np, last) } else { np };
        }
        p
    }

    /// The span and parameter the evaluators use: LocateParameter on the distinct knots, then one step back when
    /// the parameter is below the span's knot.
    #[inline(always)]
    fn span(&self, u: f64) -> (i32, f64) {
        // OCCT normalizes a copy with PeriodicNormalization and then passes the original U to LocateParameter,
        // which overwrites the copy: the normalization has no effect (LocateParameter does its own).
        let (mut idx, newu) = bsc::locate_parameter(self.deg, &self.knots, Some(&self.mults), u, self.periodic, 0);
        if newu < self.knots[(idx - 1) as usize] {
            idx -= 1;
        }
        (idx, newu)
    }

    // ---- accessors

    pub fn degree(&self) -> i32 {
        self.deg
    }
    pub fn is_rational(&self) -> bool {
        self.weights.is_some()
    }
    pub fn nb_poles(&self) -> i32 {
        self.poles.len() as i32
    }
    pub fn nb_knots(&self) -> i32 {
        self.knots.len() as i32
    }
    /// Geom_BSplineCurve::Pole (1-based).
    pub fn pole(&self, index: i32) -> Result<Pnt> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("Geom_BSplineCurve::Pole"));
        }
        Ok(self.poles[(index - 1) as usize])
    }
    pub fn poles(&self) -> &[Pnt] {
        &self.poles
    }
    /// Geom_BSplineCurve::Weight (1-based; 1 when not rational).
    pub fn weight(&self, index: i32) -> Result<f64> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("Geom_BSplineCurve::Weight"));
        }
        Ok(match &self.weights {
            Some(w) => w[(index - 1) as usize],
            None => 1.0,
        })
    }
    /// All weights (ones when not rational).
    pub fn weights(&self) -> Vec<f64> {
        match &self.weights {
            Some(w) => w.clone(),
            None => vec![1.0; self.poles.len()],
        }
    }
    pub fn knot(&self, index: i32) -> Result<f64> {
        if index < 1 || index > self.nb_knots() {
            return Err(Error::OutOfRange("Geom_BSplineCurve::Knot"));
        }
        Ok(self.knots[(index - 1) as usize])
    }
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }
    /// Geom_BSplineCurve::KnotSequence: the flat knots.
    pub fn knot_sequence(&self) -> &[f64] {
        &self.flat_knots
    }
    pub fn multiplicity(&self, index: i32) -> Result<i32> {
        if index < 1 || index > self.mults.len() as i32 {
            return Err(Error::OutOfRange("Geom_BSplineCurve::Multiplicity"));
        }
        Ok(self.mults[(index - 1) as usize])
    }
    pub fn multiplicities(&self) -> &[i32] {
        &self.mults
    }
    pub fn knot_distribution(&self) -> BSplKnotDistribution {
        self.knot_set
    }
    pub fn first_u_knot_index(&self) -> i32 {
        if self.periodic {
            1
        } else {
            bsc::first_u_knot_index(self.deg, &self.mults)
        }
    }
    pub fn last_u_knot_index(&self) -> i32 {
        if self.periodic {
            self.knots.len() as i32
        } else {
            bsc::last_u_knot_index(self.deg, &self.mults)
        }
    }
    /// Geom_BSplineCurve::StartPoint.
    pub fn start_point(&self) -> Pnt {
        if self.mults[0] == self.deg + 1 {
            self.poles[0]
        } else {
            self.value_unchecked(self.first_parameter())
        }
    }
    /// Geom_BSplineCurve::EndPoint.
    pub fn end_point(&self) -> Pnt {
        if self.mults[self.mults.len() - 1] == self.deg + 1 {
            self.poles[self.poles.len() - 1]
        } else {
            self.value_unchecked(self.last_parameter())
        }
    }

    #[inline(always)]
    fn value_unchecked(&self, u: f64) -> Pnt {
        let (idx, nu) = self.span(u);
        pnt(bsc::d0::<Pnt, 3>(nu, idx, self.deg, self.periodic, &self.poles, self.weights_opt(), &self.knots, Some(&self.mults))
            .expect("degree checked at construction"))
    }

    // ---- local evaluation (LocalD0..LocalDN): the span is searched in knots [FromK1, ToK2] only.

    fn local_span(&self, u: f64, from_k1: i32, to_k2: i32) -> Result<(i32, f64)> {
        if from_k1 == to_k2 {
            return Err(Error::Domain("Geom_BSplineCurve::LocalValue"));
        }
        let (index, nu) = bsc::locate_parameter_flat(self.deg, &self.flat_knots, u, self.periodic, from_k1, to_k2);
        Ok((bsc::flat_index(self.deg, index, &self.mults, self.periodic), nu))
    }
    /// Geom_BSplineCurve::LocalD0 (Standard_DomainError when FromK1 == ToK2; compiled out of release OCCT).
    pub fn local_d0(&self, u: f64, from_k1: i32, to_k2: i32) -> Result<Pnt> {
        let (i, nu) = self.local_span(u, from_k1, to_k2)?;
        Ok(pnt(bsc::d0::<Pnt, 3>(nu, i, self.deg, self.periodic, &self.poles, self.weights_opt(), &self.flat_knots, None)?))
    }
    pub fn local_d1(&self, u: f64, from_k1: i32, to_k2: i32) -> Result<CurveD1> {
        let (i, nu) = self.local_span(u, from_k1, to_k2)?;
        let (p, v1) = bsc::d1::<Pnt, 3>(nu, i, self.deg, self.periodic, &self.poles, self.weights_opt(), &self.flat_knots, None)?;
        Ok(CurveD1 { p: pnt(p), d1: vec3(v1) })
    }
    pub fn local_d2(&self, u: f64, from_k1: i32, to_k2: i32) -> Result<CurveD2> {
        let (i, nu) = self.local_span(u, from_k1, to_k2)?;
        let (p, v1, v2) = bsc::d2::<Pnt, 3>(nu, i, self.deg, self.periodic, &self.poles, self.weights_opt(), &self.flat_knots, None)?;
        Ok(CurveD2 { p: pnt(p), d1: vec3(v1), d2: vec3(v2) })
    }
    pub fn local_d3(&self, u: f64, from_k1: i32, to_k2: i32) -> Result<CurveD3> {
        let (i, nu) = self.local_span(u, from_k1, to_k2)?;
        let (p, v1, v2, v3) =
            bsc::d3::<Pnt, 3>(nu, i, self.deg, self.periodic, &self.poles, self.weights_opt(), &self.flat_knots, None)?;
        Ok(CurveD3 { p: pnt(p), d1: vec3(v1), d2: vec3(v2), d3: vec3(v3) })
    }
    pub fn local_dn(&self, u: f64, from_k1: i32, to_k2: i32, n: i32) -> Result<Vec3> {
        let (i, nu) = self.local_span(u, from_k1, to_k2)?;
        Ok(vec3(bsc::dn::<Pnt, 3>(nu, n, i, self.deg, self.periodic, &self.poles, self.weights_opt(), &self.flat_knots, None)?))
    }

    /// Geom_BSplineCurve::LocateU: (I1, I2) with Knots(I1) <= U <= Knots(I2) (flat knots with
    /// `with_knot_repetition`).
    pub fn locate_u(&self, u: f64, parametric_tolerance: f64, with_knot_repetition: bool) -> (i32, i32) {
        let ck: &[f64] = if with_knot_repetition { &self.flat_knots } else { &self.knots };
        let newu = self.periodic_normalization(u);
        let ufirst = ck[0];
        let ulast = ck[ck.len() - 1];
        let ptol = parametric_tolerance.abs();
        let n = ck.len() as i32;
        if (newu - ufirst).abs() <= ptol {
            (1, 1)
        } else if (newu - ulast).abs() <= ptol {
            (n, n)
        } else if newu < ufirst {
            (0, 1)
        } else if newu > ulast {
            (n, n + 1)
        } else {
            let mut i1 = bsc::hunt(ck, newu);
            i1 = i1.min(n).max(1);
            while i1 < n && (ck[i1 as usize] - newu).abs() <= ptol {
                i1 += 1;
            }
            if (ck[(i1 - 1) as usize] - newu).abs() <= ptol {
                (i1, i1)
            } else {
                (i1, i1 + 1)
            }
        }
    }

    /// Geom_BSplineCurve::Resolution: the parametric tolerance matching `tolerance3d`.
    pub fn resolution(&self, tolerance3d: f64) -> f64 {
        let inv = *self.max_deriv_inv.get_or_init(|| {
            if self.periodic {
                let (_nk, np) = bsc::prepare_unperiodize(self.deg, &self.mults);
                let n = self.poles.len();
                let new_poles: Vec<Pnt> = (0..np as usize).map(|ii| self.poles[ii % n]).collect();
                let new_weights: Option<Vec<f64>> =
                    self.weights.as_ref().map(|w| (0..np as usize).map(|ii| w[ii % n]).collect());
                bsc::resolution_poles::<Pnt, 3>(&new_poles, new_weights.as_deref(), &self.flat_knots, self.deg, 1.0)
            } else {
                bsc::resolution_poles::<Pnt, 3>(&self.poles, self.weights_opt(), &self.flat_knots, self.deg, 1.0)
            }
        });
        tolerance3d * inv
    }

    /// Geom_BSplineCurve::IsG1 on [theTf, theTl] with an angular tolerance.
    pub fn is_g1(&self, tf: f64, tl: f64, ang_tol: f64) -> Result<bool> {
        if self.is_cn(1)? {
            return Ok(true);
        }
        let (fp, lp) = (self.first_parameter(), self.last_parameter());
        let periodic = self.periodic;
        // OCCT compares the two differences in long double (x87 80-bit: exact for doubles of close exponents);
        // the error-free two-difference comparison below gives the exact answer.
        let whole_period = periodic && exact_diff_ge(tl, tf, lp, fp);
        let first = if periodic { elclib::in_period(tf, fp, lp) } else { tf };
        let last = if periodic { elclib::in_period(tl, fp, lp) } else { tl };
        let wrapped = periodic && first > last;
        let start = self.first_u_knot_index() + 1;
        let finish = self.last_u_knot_index() - 1;
        for nk in start..=finish {
            let t = self.knots[(nk - 1) as usize];
            let outside = if wrapped { t < first && t > last } else { t < first || t > last };
            if !whole_period && outside {
                continue;
            }
            if self.mults[(nk - 1) as usize] < self.deg {
                continue;
            }
            let a = self.local_d1(t, nk - 1, nk)?;
            let b = self.local_d1(t, nk, nk + 1)?;
            if a.d1.square_magnitude() <= gp::resolution() || b.d1.square_magnitude() <= gp::resolution() {
                return Ok(false);
            }
            if a.d1.angle(&b.d1)?.abs() > ang_tol {
                return Ok(false);
            }
        }
        if !periodic || (!whole_period && !wrapped && first != fp && last != fp && first != lp && last != lp) {
            return Ok(true);
        }
        let a = self.local_d1(fp, self.first_u_knot_index(), self.first_u_knot_index() + 1)?;
        let b = self.local_d1(lp, self.last_u_knot_index() - 1, self.last_u_knot_index())?;
        if a.d1.square_magnitude() <= gp::resolution() || b.d1.square_magnitude() <= gp::resolution() {
            return Ok(false);
        }
        if a.d1.angle(&b.d1)?.abs() > ang_tol {
            return Ok(false);
        }
        Ok(true)
    }

    /// Geom_BSplineCurve::IsEqual.
    pub fn is_equal(&self, other: &BSplineCurve, preci: f64) -> bool {
        if self.knots.is_empty()
            || self.poles.is_empty()
            || self.mults.is_empty()
            || self.deg != other.deg
            || self.is_rational() != other.is_rational()
            || self.knots.len() != other.knots.len()
            || self.poles.len() != other.poles.len()
        {
            return false;
        }
        for (a, b) in self.poles.iter().zip(&other.poles) {
            if (a.x() - b.x()).abs() > preci || (a.y() - b.y()).abs() > preci || (a.z() - b.z()).abs() > preci {
                return false;
            }
        }
        for (a, b) in self.knots.iter().zip(&other.knots) {
            if (a - b).abs() > precision::parametric(preci) {
                return false;
            }
        }
        if self.mults != other.mults {
            return false;
        }
        match (&self.weights, &other.weights) {
            (Some(w), Some(o)) => w.iter().zip(o).all(|(a, b)| (a - b).abs() <= epsilon(*a)),
            _ => true,
        }
    }

    // ---- modification

    /// Geom_BSplineCurve::IncreaseDegree.
    pub fn increase_degree(&mut self, degree: i32) -> Result<()> {
        if degree == self.deg {
            return Ok(());
        }
        if degree < self.deg || degree > MAX_DEGREE as i32 {
            return Err(Error::Construction("BSpline curve: IncreaseDegree: bad degree value"));
        }
        let from_k1 = self.first_u_knot_index();
        let to_k2 = self.last_u_knot_index();
        let step = degree - self.deg;
        let np = self.poles.len() + (step * (to_k2 - from_k1)) as usize;
        let nbknots = bsc::increase_degree_count_knots(self.deg, degree, self.periodic, &self.mults) as usize;
        let mut npoles = vec![Pnt::default(); np];
        let mut nknots = vec![0.0; nbknots];
        let mut nmults = vec![0; nbknots];
        let mut nweights = self.weights.as_ref().map(|_| vec![0.0; np]);
        bsc::increase_degree_poles::<Pnt, 3>(
            self.deg,
            degree,
            self.periodic,
            &self.poles,
            self.weights_opt(),
            &self.knots,
            &self.mults,
            &mut npoles,
            nweights.as_deref_mut(),
            &mut nknots,
            &mut nmults,
        );
        self.deg = degree;
        self.poles = npoles;
        self.weights = nweights;
        self.knots = nknots;
        self.mults = nmults;
        self.update_knots();
        Ok(())
    }

    /// Geom_BSplineCurve::IncreaseMultiplicity(Index, M).
    pub fn increase_multiplicity(&mut self, index: i32, m: i32) -> Result<()> {
        let k = [self.knot(index)?];
        let mm = [m - self.mults[(index - 1) as usize]];
        self.insert_knots(&k, &mm, epsilon(1.), true)
    }
    /// Geom_BSplineCurve::IncreaseMultiplicity(I1, I2, M).
    pub fn increase_multiplicity_range(&mut self, i1: i32, i2: i32, m: i32) -> Result<()> {
        let k: Vec<f64> = (i1..=i2).map(|i| self.knots[(i - 1) as usize]).collect();
        let mm: Vec<i32> = (i1..=i2).map(|i| m - self.mults[(i - 1) as usize]).collect();
        self.insert_knots(&k, &mm, epsilon(1.), true)
    }
    /// Geom_BSplineCurve::IncrementMultiplicity(I1, I2, Step).
    pub fn increment_multiplicity(&mut self, i1: i32, i2: i32, step: i32) -> Result<()> {
        let k: Vec<f64> = (i1..=i2).map(|i| self.knots[(i - 1) as usize]).collect();
        let mm = vec![step; k.len()];
        self.insert_knots(&k, &mm, epsilon(1.), true)
    }
    /// Geom_BSplineCurve::InsertKnot(U, M = 1, ParametricTolerance = 0, Add = true).
    pub fn insert_knot(&mut self, u: f64, m: i32, parametric_tolerance: f64, add: bool) -> Result<()> {
        self.insert_knots(&[u], &[m], parametric_tolerance, add)
    }
    /// Geom_BSplineCurve::InsertKnots(Knots, Mults, Epsilon = 0, Add = false).
    pub fn insert_knots(&mut self, knots: &[f64], mults: &[i32], eps: f64, add: bool) -> Result<()> {
        let Some((nbpoles, nbknots)) =
            bsc::prepare_insert_knots(self.deg, self.periodic, &self.knots, &self.mults, knots, Some(mults), eps, add)
        else {
            return Err(Error::Construction("Geom_BSplineCurve::InsertKnots"));
        };
        if nbpoles as usize == self.poles.len() {
            return Ok(());
        }
        let mut npoles = vec![Pnt::default(); nbpoles as usize];
        let mut nknots = vec![0.0; nbknots as usize];
        let mut nmults = vec![0; nbknots as usize];
        let mut nweights = self.weights.as_ref().map(|_| vec![0.0; nbpoles as usize]);
        bsc::insert_knots_poles::<Pnt, 3>(
            self.deg,
            self.periodic,
            &self.poles,
            self.weights_opt(),
            &self.knots,
            &self.mults,
            knots,
            Some(mults),
            &mut npoles,
            nweights.as_deref_mut(),
            &mut nknots,
            &mut nmults,
            eps,
            add,
        );
        self.weights = nweights;
        self.poles = npoles;
        self.knots = nknots;
        self.mults = nmults;
        self.update_knots();
        Ok(())
    }

    /// Geom_BSplineCurve::RemoveKnot: Ok(false) when the knot cannot be removed within `tolerance`.
    pub fn remove_knot(&mut self, index: i32, m: i32, tolerance: f64) -> Result<bool> {
        if m < 0 {
            return Ok(true);
        }
        let i1 = self.first_u_knot_index();
        let i2 = self.last_u_knot_index();
        if (!self.periodic && (index <= i1 || index >= i2)) || (self.periodic && (index < i1 || index > i2)) {
            return Err(Error::OutOfRange("BSpline curve: RemoveKnot: index out of range"));
        }
        let step = self.mults[(index - 1) as usize] - m;
        if step <= 0 {
            return Ok(true);
        }
        let np = self.poles.len() - step as usize;
        let nk = self.knots.len() - usize::from(m == 0);
        let mut npoles = vec![Pnt::default(); np];
        let mut nknots = vec![0.0; nk];
        let mut nmults = vec![0; nk];
        let mut nweights = self.weights.as_ref().map(|_| vec![0.0; np]);
        if !bsc::remove_knot_poles::<Pnt, 3>(
            index,
            m,
            self.deg,
            self.periodic,
            &self.poles,
            self.weights_opt(),
            &self.knots,
            &self.mults,
            &mut npoles,
            nweights.as_deref_mut(),
            &mut nknots,
            &mut nmults,
            tolerance,
        ) {
            return Ok(false);
        }
        self.weights = nweights;
        self.poles = npoles;
        self.knots = nknots;
        self.mults = nmults;
        self.update_knots();
        Ok(true)
    }

    /// Geom_BSplineCurve::Segment(U1, U2, theTolerance = Precision::PConfusion()).
    pub fn segment(&mut self, u1: f64, u2: f64, tolerance: f64) -> Result<()> {
        if u2 < u1 {
            return Err(Error::Domain("Geom_BSplineCurve::Segment"));
        }
        let mut du = 0.0;
        let mut addu = 0.0;
        let was_periodic = self.periodic;
        if self.periodic {
            let period = self.last_parameter() - self.first_parameter();
            du = u2 - u1;
            if du - period > precision::p_confusion() {
                return Err(Error::Domain("Geom_BSplineCurve::Segment"));
            }
            if du > period {
                du = period;
            }
            addu = du;
        }
        let nk = self.knots.len() as i32;
        let (_, newu1) = bsc::locate_parameter_knots(&self.knots, u1, self.periodic, 1, nk);
        let (_, mut newu2) = bsc::locate_parameter_knots(&self.knots, u2, self.periodic, 1, nk);
        let anu2 = newu2;
        let knots = [newu1.min(newu2), newu1.max(newu2)];
        let mults = [self.deg, self.deg];
        let mut abs_umax = newu1.abs().max(newu2.abs());
        abs_umax = abs_umax.max(self.first_parameter().abs().max(self.last_parameter().abs()));
        let eps = epsilon(abs_umax).max(tolerance);
        self.insert_knots(&knots, &mults, eps, false)?;
        if self.periodic {
            let nk = self.knots.len() as i32;
            let (mut index, u) = bsc::locate_parameter_knots(&self.knots, u1, self.periodic, 1, nk);
            if (self.knots[index as usize] - u).abs() <= eps {
                index += 1;
            }
            self.set_origin(index)?;
            self.set_not_periodic();
            newu2 = newu1 + du;
        }
        let nk = self.knots.len() as i32;
        let (mut index1, u) = bsc::locate_parameter_knots(&self.knots, newu1, self.periodic, 1, nk);
        if (self.knots[index1 as usize] - u).abs() <= eps {
            index1 += 1;
        }
        let (mut index2, u) = bsc::locate_parameter_knots(&self.knots, newu2, self.periodic, 1, nk);
        if (self.knots[index2 as usize] - u).abs() <= eps || index2 == index1 {
            index2 += 1;
        }
        let nbknots = (index2 - index1 + 1) as usize;
        if du > 0.0 {
            du = newu1 - u1;
        }
        let mut nknots: Vec<f64> = (index1..=index2).map(|i| self.knots[(i - 1) as usize] - du).collect();
        let mut nmults: Vec<i32> = (index1..=index2).map(|i| self.mults[(i - 1) as usize]).collect();
        nmults[0] = self.deg + 1;
        nmults[nbknots - 1] = self.deg + 1;
        let mut pindex1 = bsc::pole_index(self.deg, index1, self.periodic, &self.mults);
        let mut pindex2 = bsc::pole_index(self.deg, index2, self.periodic, &self.mults);
        pindex1 += 1;
        pindex2 = (pindex2 + 1).min(self.poles.len() as i32);
        let npoles: Vec<Pnt> = (pindex1..=pindex2).map(|i| self.poles[(i - 1) as usize]).collect();
        let nweights: Option<Vec<f64>> =
            self.weights.as_ref().map(|w| (pindex1..=pindex2).map(|i| w[(i - 1) as usize]).collect());
        if was_periodic {
            nknots[0] = u1;
            if anu2 < u2 {
                nknots[nbknots - 1] = u1 + addu;
            }
        }
        self.knots = nknots;
        self.mults = nmults;
        self.poles = npoles;
        self.weights = nweights;
        self.update_knots();
        Ok(())
    }

    /// Geom_BSplineCurve::SetKnot(Index, K).
    pub fn set_knot(&mut self, index: i32, k: f64) -> Result<()> {
        let n = self.knots.len() as i32;
        if index < 1 || index > n {
            return Err(Error::OutOfRange("BSpline curve: SetKnot: Index and #knots mismatch"));
        }
        let dk = epsilon(k).abs();
        let kv = |i: i32| self.knots[(i - 1) as usize];
        let bad = if index == 1 {
            k >= kv(2) - dk
        } else if index == n {
            k <= kv(n - 1) + dk
        } else {
            k <= kv(index - 1) + dk || k >= kv(index + 1) - dk
        };
        if bad {
            return Err(Error::Construction("BSpline curve: SetKnot: K out of range"));
        }
        if k != kv(index) {
            self.knots[(index - 1) as usize] = k;
            self.update_knots();
        }
        Ok(())
    }
    /// Geom_BSplineCurve::SetKnots.
    pub fn set_knots(&mut self, k: &[f64]) -> Result<()> {
        check_curve_data(self.poles.len(), k, &self.mults, self.deg, self.periodic)?;
        self.knots.copy_from_slice(k);
        self.update_knots();
        Ok(())
    }
    /// Geom_BSplineCurve::SetKnot(Index, K, M).
    pub fn set_knot_mult(&mut self, index: i32, k: f64, m: i32) -> Result<()> {
        self.increase_multiplicity(index, m)?;
        self.set_knot(index, k)
    }

    /// Geom_BSplineCurve::SetPeriodic.
    pub fn set_periodic(&mut self) {
        let first = self.first_u_knot_index();
        let last = self.last_u_knot_index();
        self.knots = self.knots[(first - 1) as usize..last as usize].to_vec();
        let mut cmults = self.mults[(first - 1) as usize..last as usize].to_vec();
        let n = cmults.len();
        let v = self.deg.min(cmults[0].max(cmults[n - 1]));
        cmults[0] = v;
        cmults[n - 1] = v;
        self.mults = cmults;
        let nbp = bsc::nb_poles(self.deg, true, &self.mults) as usize;
        self.poles.resize(nbp, Pnt::default());
        if let Some(w) = &mut self.weights {
            w.resize(nbp, 0.0);
        }
        self.periodic = true;
        self.update_knots();
    }

    /// Geom_BSplineCurve::SetOrigin(Index).
    pub fn set_origin(&mut self, index: i32) -> Result<()> {
        if !self.periodic {
            return Err(Error::NoSuchObject("Geom_BSplineCurve::SetOrigin"));
        }
        let first = self.first_u_knot_index();
        let last = self.last_u_knot_index();
        if index < first || index > last {
            return Err(Error::Domain("Geom_BSplineCurve::SetOrigin"));
        }
        let kv = |i: i32| self.knots[(i - 1) as usize];
        let mv = |i: i32| self.mults[(i - 1) as usize];
        let period = kv(last) - kv(first);
        let mut newknots = Vec::with_capacity(self.knots.len());
        let mut newmults = Vec::with_capacity(self.knots.len());
        for i in index..=last {
            newknots.push(kv(i));
            newmults.push(mv(i));
        }
        for i in first + 1..=index {
            newknots.push(kv(i) + period);
            newmults.push(mv(i));
        }
        let mut pidx = 1;
        for i in first + 1..=index {
            pidx += mv(i);
        }
        let n = self.poles.len();
        let p0 = (pidx - 1) as usize;
        let mut newpoles = Vec::with_capacity(n);
        newpoles.extend_from_slice(&self.poles[p0..]);
        newpoles.extend_from_slice(&self.poles[..p0]);
        if let Some(w) = &self.weights {
            let mut nw = Vec::with_capacity(n);
            nw.extend_from_slice(&w[p0..]);
            nw.extend_from_slice(&w[..p0]);
            self.weights = Some(nw);
        }
        self.poles = newpoles;
        self.knots = newknots;
        self.mults = newmults;
        self.update_knots();
        Ok(())
    }

    /// Geom_BSplineCurve::SetOrigin(U, Tol).
    pub fn set_origin_param(&mut self, u_: f64, tol: f64) -> Result<()> {
        if !self.periodic {
            return Err(Error::NoSuchObject("Geom_BSplineCurve::SetOrigin"));
        }
        let mut uf = self.first_parameter();
        let mut ul = self.last_parameter();
        let mut u = u_;
        let period = ul - uf;
        while tol < (uf - u) {
            u += period;
        }
        while tol > (ul - u) {
            u -= period;
        }
        if (u_ - u).abs() > tol {
            let delta = u_ - u;
            uf += delta;
            ul += delta;
            for k in &mut self.knots {
                *k += delta;
            }
            self.update_knots();
        }
        if (u_ - uf).abs() < tol || (u_ - ul).abs() < tol {
            return Ok(());
        }
        let mut ik = 0;
        let mut delta = f64::MAX;
        for (i, k) in self.knots.iter().enumerate() {
            let dki = k - u_;
            if dki.abs() < delta.abs() {
                ik = i as i32 + 1;
                delta = dki;
            }
        }
        if delta.abs() > tol {
            self.insert_knot(u_, 1, 0.0, true)?;
            if delta < 0. {
                ik += 1;
            }
        }
        self.set_origin(ik)
    }

    /// Geom_BSplineCurve::SetNotPeriodic.
    pub fn set_not_periodic(&mut self) {
        if !self.periodic {
            return;
        }
        let (nbknots, nbpoles) = bsc::prepare_unperiodize(self.deg, &self.mults);
        let mut npoles = vec![Pnt::default(); nbpoles as usize];
        let mut nknots = vec![0.0; nbknots as usize];
        let mut nmults = vec![0; nbknots as usize];
        let mut nweights = self.weights.as_ref().map(|_| vec![0.0; nbpoles as usize]);
        bsc::unperiodize_poles::<Pnt, 3>(
            self.deg,
            &self.mults,
            &self.knots,
            &self.poles,
            self.weights_opt(),
            &mut nmults,
            &mut nknots,
            &mut npoles,
            nweights.as_deref_mut(),
        );
        self.poles = npoles;
        self.weights = nweights;
        self.mults = nmults;
        self.knots = nknots;
        self.periodic = false;
        self.update_knots();
    }

    /// Geom_BSplineCurve::SetPole(Index, P).
    pub fn set_pole(&mut self, index: i32, p: Pnt) -> Result<()> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("BSpline curve: SetPole: index and #pole mismatch"));
        }
        self.poles[(index - 1) as usize] = p;
        self.max_deriv_inv = OnceLock::new();
        self.span_caches.clear();
        Ok(())
    }
    /// Geom_BSplineCurve::SetPole(Index, P, W).
    pub fn set_pole_weight(&mut self, index: i32, p: Pnt, w: f64) -> Result<()> {
        self.set_pole(index, p)?;
        self.set_weight(index, w)
    }
    /// Geom_BSplineCurve::SetWeight.
    pub fn set_weight(&mut self, index: i32, w: f64) -> Result<()> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("BSpline curve: SetWeight: Index and #pole mismatch"));
        }
        if w <= gp::resolution() {
            return Err(Error::Construction("BSpline curve: SetWeight: Weight too small"));
        }
        let was_rational = self.is_rational();
        let rat = was_rational || (w - 1.).abs() > gp::resolution();
        if rat {
            let mut ws = self.weights();
            ws[(index - 1) as usize] = w;
            if was_rational && !weights_rational(&ws) {
                self.weights = None;
            } else {
                self.weights = Some(ws);
            }
        }
        self.max_deriv_inv = OnceLock::new();
        self.span_caches.clear();
        Ok(())
    }
}

/// `(long double)a - (long double)b >= (long double)c - (long double)d`, decided exactly with error-free
/// differences (OCCT's 80-bit differences are exact for the parameters this sees).
fn exact_diff_ge(a: f64, b: f64, c: f64, d: f64) -> bool {
    let (s1, e1) = two_diff(a, b);
    let (s2, e2) = two_diff(c, d);
    if s1 != s2 {
        return s1 > s2;
    }
    e1 >= e2
}

#[inline]
fn two_diff(a: f64, b: f64) -> (f64, f64) {
    let s = a - b;
    let bb = s - a;
    let e = (a - (s - bb)) - (b + bb);
    (s, e)
}

impl GeomCurve for BSplineCurve {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt> {
        let (idx, nu) = self.span(u);
        Ok(pnt(bsc::d0::<Pnt, 3>(nu, idx, self.deg, self.periodic, &self.poles, self.weights_opt(), &self.knots, Some(&self.mults))?))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<CurveD1> {
        let (idx, nu) = self.span(u);
        let (p, v1) =
            bsc::d1::<Pnt, 3>(nu, idx, self.deg, self.periodic, &self.poles, self.weights_opt(), &self.knots, Some(&self.mults))?;
        Ok(CurveD1 { p: pnt(p), d1: vec3(v1) })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<CurveD2> {
        let (idx, nu) = self.span(u);
        let (p, v1, v2) =
            bsc::d2::<Pnt, 3>(nu, idx, self.deg, self.periodic, &self.poles, self.weights_opt(), &self.knots, Some(&self.mults))?;
        Ok(CurveD2 { p: pnt(p), d1: vec3(v1), d2: vec3(v2) })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<CurveD3> {
        let (idx, nu) = self.span(u);
        let (p, v1, v2, v3) =
            bsc::d3::<Pnt, 3>(nu, idx, self.deg, self.periodic, &self.poles, self.weights_opt(), &self.knots, Some(&self.mults))?;
        Ok(CurveD3 { p: pnt(p), d1: vec3(v1), d2: vec3(v2), d3: vec3(v3) })
    }
    /// Geom_BSplineCurve::EvalDN: BSplCLib::DN on the flat knots from span 0, without periodic normalization.
    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        Ok(vec3(bsc::dn::<Pnt, 3>(u, n, 0, self.deg, self.periodic, &self.poles, self.weights_opt(), &self.flat_knots, None)?))
    }
    fn first_parameter(&self) -> f64 {
        self.flat_knots[self.deg as usize]
    }
    fn last_parameter(&self) -> f64 {
        self.flat_knots[self.flat_knots.len() - 1 - self.deg as usize]
    }
    /// Closed when the end points are within Precision::Computational (squared distance), like OCCT.
    fn is_closed(&self) -> bool {
        self.start_point().square_distance(&self.end_point()) <= precision::computational()
    }
    fn is_periodic(&self) -> bool {
        self.periodic
    }
    fn continuity(&self) -> Shape {
        self.smooth
    }
    /// Standard_RangeError when N < 0 (compiled out of release OCCT).
    fn is_cn(&self, n: i32) -> Result<bool> {
        if n < 0 {
            return Err(Error::Range("Geom_BSplineCurve::IsCN"));
        }
        Ok(match self.smooth {
            Shape::CN => true,
            Shape::C0 | Shape::G1 => n <= 0,
            Shape::C1 | Shape::G2 => n <= 1,
            Shape::C2 => n <= 2,
            Shape::C3 => n <= 3 || n <= self.deg - bsc::max_knot_mult(&self.mults, 2, self.mults.len() as i32 - 1),
        })
    }
    fn reversed_parameter(&self, u: f64) -> f64 {
        self.first_parameter() + self.last_parameter() - u
    }
    /// Geom_BSplineCurve::Reverse.
    fn reverse(&mut self) {
        bsc::reverse_knots(&mut self.knots);
        bsc::reverse_mults(&mut self.mults);
        let last = if self.periodic { self.flat_knots.len() as i32 - self.deg - 1 } else { self.poles.len() as i32 };
        bsc::reverse_array(&mut self.poles, last);
        if let Some(w) = &mut self.weights {
            bsc::reverse_array(w, last);
        }
        self.update_knots();
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        for p in &mut self.poles {
            p.transform(t);
        }
        self.max_deriv_inv = OnceLock::new();
        self.span_caches.clear();
        Ok(())
    }
}
