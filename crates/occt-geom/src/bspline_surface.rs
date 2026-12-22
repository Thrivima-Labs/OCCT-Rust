//! Geom_BSplineSurface (Geom_BSplineSurface.cxx, Geom_BSplineSurface_1.cxx).
//!
//! Poles and weights are row-major grids `nb_u_poles x nb_v_poles` (row = U index), OCCT's
//! `Array2(1..NbUPoles, 1..NbVPoles)`; every index in the API keeps OCCT's 1-based value. Evaluation calls
//! occt_bspl::bsplslib directly with the flat knots, as OCCT 8.0.2 does (no cache in the geometry). OCCT 8's
//! optional GeomEval evaluation representation (`SetEvalRepresentation`) is not ported: it is null by default and
//! evaluation always takes the B-spline path.
//!
//! `Resolution` caches its result like OCCT (`myMaxDerivInvOk`) in a `OnceLock`, reset by every modification.

use std::cell::Cell;
use std::sync::OnceLock;

use occt_bspl::bsplclib::{self as cl, BSplKnotDistribution};
use occt_bspl::bsplslib::{self as sl, PatchD1Prep, Surface as SlSurface};
use occt_bspl::cache::CacheParams;
use occt_bspl::scache::SurfaceCache;
use occt_bspl::{epsilon, MAX_DEGREE};
use occt_gp::{gp, precision, Pnt, Trsf, Vec3};

use crate::util::SpanCacheTable;
use crate::{BSplineCurve, Curve, Error, GeomSurface, Result, Shape, SurfD1, SurfD2, SurfD3};

pub(crate) mod surf_util;
use surf_util as su;

/// Geom_BSplineSurface.
#[derive(Clone, Debug)]
pub struct BSplineSurface {
    poles: Vec<Pnt>,
    nb_v: usize,
    /// Always `nb_u x nb_v`; all 1 when the surface is not rational (OCCT's UnitWeights).
    weights: Vec<f64>,
    uknots: Vec<f64>,
    vknots: Vec<f64>,
    uflat: Vec<f64>,
    vflat: Vec<f64>,
    umults: Vec<i32>,
    vmults: Vec<i32>,
    udeg: i32,
    vdeg: i32,
    uperiodic: bool,
    vperiodic: bool,
    urational: bool,
    vrational: bool,
    uknot_set: BSplKnotDistribution,
    vknot_set: BSplKnotDistribution,
    usmooth: Shape,
    vsmooth: Shape,
    max_deriv_inv: OnceLock<(f64, f64)>,
    /// Shared per-patch Taylor polynomial caches built lazily on first evaluation of each (u, v) span.
    patch_caches: SpanCacheTable<Box<SurfaceCache>>,
    /// Shared per-patch prepared D1 data for `local_d1` / `d1` (0-ULP identical to `bsplslib::d1`).
    d1_preps: SpanCacheTable<Box<PatchD1Prep>>,
}

#[allow(clippy::too_many_arguments)]
fn check_surface_data(
    nb_u: usize,
    nb_v: usize,
    uknots: &[f64],
    vknots: &[f64],
    umults: &[i32],
    vmults: &[i32],
    udeg: i32,
    vdeg: i32,
    uper: bool,
    vper: bool,
) -> Result<()> {
    let maxd = MAX_DEGREE as i32;
    if udeg < 1 || udeg > maxd || vdeg < 1 || vdeg > maxd {
        return Err(Error::Construction("Geom_BSplineSurface: invalid degree"));
    }
    if nb_u < 2 || nb_v < 2 {
        return Err(Error::Construction("Geom_BSplineSurface: at least 2 poles required"));
    }
    if uknots.len() != umults.len() || vknots.len() != vmults.len() {
        return Err(Error::Construction("Geom_BSplineSurface: Knot and Mult array size mismatch"));
    }
    for k in uknots.windows(2) {
        if k[1] - k[0] <= epsilon(k[0].abs()) {
            return Err(Error::Construction("Geom_BSplineSurface: UKnots interval values too close"));
        }
    }
    for k in vknots.windows(2) {
        if k[1] - k[0] <= epsilon(k[0].abs()) {
            return Err(Error::Construction("Geom_BSplineSurface: VKnots interval values too close"));
        }
    }
    if nb_u as i32 != cl::nb_poles(udeg, uper, umults) {
        return Err(Error::Construction("Geom_BSplineSurface: # U Poles and degree mismatch"));
    }
    if nb_v as i32 != cl::nb_poles(vdeg, vper, vmults) {
        return Err(Error::Construction("Geom_BSplineSurface: # V Poles and degree mismatch"));
    }
    Ok(())
}

/// updateUKnots / updateVKnots: knot distribution, flat knots and continuity of one direction.
fn update_knots(deg: i32, periodic: bool, knots: &[f64], mults: &[i32]) -> (BSplKnotDistribution, Vec<f64>, Shape) {
    let (set, max_mult) = cl::knot_analysis(deg, periodic, knots, mults);
    let flat = if set == BSplKnotDistribution::Uniform && !periodic {
        knots.to_vec()
    } else {
        let mut f = vec![0.0; cl::knot_sequence_length(mults, deg, periodic) as usize];
        cl::knot_sequence(knots, mults, deg, periodic, &mut f);
        f
    };
    let smooth = if max_mult == 0 {
        Shape::CN
    } else {
        match deg - max_mult {
            0 => Shape::C0,
            1 => Shape::C1,
            2 => Shape::C2,
            _ => Shape::C3,
        }
    };
    (set, flat, smooth)
}

/// Geom_BSplineSurface::IsCNu / IsCNv for one direction.
fn is_cn(smooth: Shape, n: i32, deg: i32, mults: &[i32]) -> Result<bool> {
    if n < 0 {
        return Err(Error::Range("Geom_BSplineSurface::IsCN"));
    }
    Ok(match smooth {
        Shape::CN => true,
        Shape::C0 | Shape::G1 => n <= 0,
        Shape::C1 | Shape::G2 => n <= 1,
        Shape::C2 => n <= 2,
        Shape::C3 => {
            if n <= 3 {
                true
            } else {
                n <= deg - cl::max_knot_mult(mults, 2, mults.len() as i32 - 1)
            }
        }
    })
}

/// One periodic direction of PeriodicNormalization.
fn normalize(flat: &[f64], deg: i32, p: &mut f64, msg: &'static str) -> Result<()> {
    let max_val = flat[flat.len() - 1 - deg as usize];
    let min_val = flat[deg as usize];
    let eps = epsilon(*p).abs();
    let period = max_val - min_val;
    if period <= eps {
        return Err(Error::OutOfRange(msg));
    }
    let is_less = min_val - *p > 0.0;
    let is_greater = *p - max_val > 0.0;
    if is_less || is_greater {
        let dpar = if is_less { max_val - *p } else { min_val - *p };
        let nb_per = (dpar / period).trunc();
        *p += nb_per * period;
    }
    Ok(())
}

/// The poles/weights equality test of Geom_BSplineCurve::IsEqual for two iso curves of one surface (same knots,
/// mults and degree by construction). `rat_*`: the curves' rational flags (Geom_BSplineCurve's own check).
fn iso_equal(p1: &[Pnt], w1: &[f64], r1: bool, p2: &[Pnt], w2: &[f64], r2: bool, preci: f64) -> bool {
    if r1 != r2 || p1.len() != p2.len() {
        return false;
    }
    for (a, b) in p1.iter().zip(p2) {
        if (a.x() - b.x()).abs() > preci || (a.y() - b.y()).abs() > preci || (a.z() - b.z()).abs() > preci {
            return false;
        }
    }
    if !r1 {
        return true;
    }
    for (a, b) in w1.iter().zip(w2) {
        if (a - b).abs() > epsilon(*a) {
            return false;
        }
    }
    true
}

/// The `Rational(Weights)` check of the Geom_BSplineCurve constructor (with CheckRational).
fn curve_rational(w: &[f64]) -> bool {
    w.windows(2).any(|p| (p[0] - p[1]).abs() > gp::resolution())
}

impl BSplineSurface {
    /// Geom_BSplineSurface(Poles, UKnots, VKnots, UMults, VMults, UDegree, VDegree, UPeriodic, VPeriodic):
    /// `poles` is row-major with `nb_v` columns.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        poles: &[Pnt],
        nb_v: usize,
        uknots: &[f64],
        vknots: &[f64],
        umults: &[i32],
        vmults: &[i32],
        udeg: i32,
        vdeg: i32,
        uperiodic: bool,
        vperiodic: bool,
    ) -> Result<BSplineSurface> {
        if nb_v == 0 || !poles.len().is_multiple_of(nb_v) {
            return Err(Error::Dimension("Geom_BSplineSurface: poles grid"));
        }
        let nb_u = poles.len() / nb_v;
        check_surface_data(nb_u, nb_v, uknots, vknots, umults, vmults, udeg, vdeg, uperiodic, vperiodic)?;
        Ok(Self::build(poles.to_vec(), nb_v, vec![1.0; poles.len()], false, false, uknots, vknots, umults, vmults, udeg, vdeg, uperiodic, vperiodic))
    }

    /// Geom_BSplineSurface(Poles, Weights, UKnots, VKnots, UMults, VMults, UDegree, VDegree, UPeriodic, VPeriodic).
    #[allow(clippy::too_many_arguments)]
    pub fn new_rational(
        poles: &[Pnt],
        weights: &[f64],
        nb_v: usize,
        uknots: &[f64],
        vknots: &[f64],
        umults: &[i32],
        vmults: &[i32],
        udeg: i32,
        vdeg: i32,
        uperiodic: bool,
        vperiodic: bool,
    ) -> Result<BSplineSurface> {
        if nb_v == 0 || !poles.len().is_multiple_of(nb_v) {
            return Err(Error::Dimension("Geom_BSplineSurface: poles grid"));
        }
        let nb_u = poles.len() / nb_v;
        if weights.len() != poles.len() {
            return Err(Error::Construction("Geom_BSplineSurface: U Weights and Poles array size mismatch"));
        }
        if weights.iter().any(|&w| w <= gp::resolution()) {
            return Err(Error::Construction("Geom_BSplineSurface: Weights values too small"));
        }
        let (urat, vrat) = su::rational(weights, nb_v);
        check_surface_data(nb_u, nb_v, uknots, vknots, umults, vmults, udeg, vdeg, uperiodic, vperiodic)?;
        let w = if urat || vrat { weights.to_vec() } else { vec![1.0; poles.len()] };
        Ok(Self::build(poles.to_vec(), nb_v, w, urat, vrat, uknots, vknots, umults, vmults, udeg, vdeg, uperiodic, vperiodic))
    }

    #[allow(clippy::too_many_arguments)]
    fn build(
        poles: Vec<Pnt>,
        nb_v: usize,
        weights: Vec<f64>,
        urational: bool,
        vrational: bool,
        uknots: &[f64],
        vknots: &[f64],
        umults: &[i32],
        vmults: &[i32],
        udeg: i32,
        vdeg: i32,
        uperiodic: bool,
        vperiodic: bool,
    ) -> BSplineSurface {
        let mut s = BSplineSurface {
            poles,
            nb_v,
            weights,
            uknots: uknots.to_vec(),
            vknots: vknots.to_vec(),
            uflat: Vec::new(),
            vflat: Vec::new(),
            umults: umults.to_vec(),
            vmults: vmults.to_vec(),
            udeg,
            vdeg,
            uperiodic,
            vperiodic,
            urational,
            vrational,
            uknot_set: BSplKnotDistribution::NonUniform,
            vknot_set: BSplKnotDistribution::NonUniform,
            usmooth: Shape::C0,
            vsmooth: Shape::C0,
            max_deriv_inv: OnceLock::new(),
            patch_caches: SpanCacheTable::new(),
            d1_preps: SpanCacheTable::new(),
        };
        s.update_u_knots();
        s.update_v_knots();
        s
    }

    /// Returns the shared Taylor polynomial cache for the (u, v) patch (0-ULP identical to
    /// `SurfaceCache::build_cache`), using `last_slot` for O(1) same-patch hits.
    #[inline]
    pub fn patch_cache(&self, u: f64, v: f64, last_slot: &Cell<usize>) -> Result<Option<&SurfaceCache>> {
        let prev = last_slot.get();
        if prev != usize::MAX {
            if let Some(slots) = self.patch_caches.slots_if_init() {
                if let Some(c) = slots.get(prev).and_then(|s| s.get()) {
                    if c.is_cache_valid(u, v) {
                        return Ok(Some(c));
                    }
                }
            }
        }
        self.patch_cache_slow(u, v, Some(last_slot))
    }

    /// Returns the shared Taylor polynomial cache for the patch containing `(u, v)` without
    /// a per-caller last-slot hint (used by grid evaluators).
    #[inline]
    pub fn patch_cache_at(&self, u: f64, v: f64) -> Result<Option<&SurfaceCache>> {
        self.patch_cache_slow(u, v, None)
    }

    fn patch_cache_slow(
        &self,
        u: f64,
        v: f64,
        last_slot: Option<&Cell<usize>>,
    ) -> Result<Option<&SurfaceCache>> {
        let uflat = &self.uflat;
        let vflat = &self.vflat;
        let u_min = 1 + self.udeg;
        let u_max = uflat.len() as i32 - self.udeg - 1;
        let v_min = 1 + self.vdeg;
        let v_max = vflat.len() as i32 - self.vdeg - 1;
        let nu = (u_max - u_min + 1).max(0) as usize;
        let nv = (v_max - v_min + 1).max(0) as usize;
        let total = nu.saturating_mul(nv);
        if total == 0 || total > 4096 {
            return Ok(None);
        }
        let mut pu = CacheParams::new(self.udeg, self.uperiodic, uflat);
        let mut pv = CacheParams::new(self.vdeg, self.vperiodic, vflat);
        let adj_u = pu.periodic_normalization(u);
        let adj_v = pv.periodic_normalization(v);
        pu.locate_parameter(adj_u, uflat);
        pv.locate_parameter(adj_v, vflat);
        let iu = (pu.span_index - u_min) as usize;
        let iv = (pv.span_index - v_min) as usize;
        if iu >= nu || iv >= nv {
            return Ok(None);
        }
        let slot = iu * nv + iv;
        let slots = self.patch_caches.slots(total);
        if let Some(c) = slots[slot].get() {
            if let Some(ls) = last_slot {
                ls.set(slot);
            }
            return Ok(Some(c));
        }
        let w = self.weights_opt();
        let mut c = Box::new(SurfaceCache::new(
            self.udeg,
            self.uperiodic,
            uflat,
            self.vdeg,
            self.vperiodic,
            vflat,
            w.is_some(),
        ));
        c.build_cache(u, v, uflat, vflat, &self.poles, self.nb_v, w)?;
        let _ = slots[slot].set(c);
        if let Some(ls) = last_slot {
            ls.set(slot);
        }
        Ok(slots[slot].get().map(|b| &**b))
    }

    fn update_u_knots(&mut self) {
        self.max_deriv_inv = OnceLock::new();
        self.patch_caches.clear();
        self.d1_preps.clear();
        (self.uknot_set, self.uflat, self.usmooth) = update_knots(self.udeg, self.uperiodic, &self.uknots, &self.umults);
    }
    fn update_v_knots(&mut self) {
        self.max_deriv_inv = OnceLock::new();
        self.patch_caches.clear();
        self.d1_preps.clear();
        (self.vknot_set, self.vflat, self.vsmooth) = update_knots(self.vdeg, self.vperiodic, &self.vknots, &self.vmults);
    }
    fn invalidate(&mut self) {
        self.max_deriv_inv = OnceLock::new();
        self.patch_caches.clear();
        self.d1_preps.clear();
    }

    #[inline]
    fn eval_d1_cached(&self, nu: f64, nv: f64, ui: i32, vi: i32) -> Result<SurfD1> {
        let u_min = 1 + self.udeg;
        let u_max = self.uflat.len() as i32 - self.udeg - 1;
        let v_min = 1 + self.vdeg;
        let v_max = self.vflat.len() as i32 - self.vdeg - 1;
        if ui >= u_min && ui <= u_max && vi >= v_min && vi <= v_max {
            let nu_s = (u_max - u_min + 1) as usize;
            let nv_s = (v_max - v_min + 1) as usize;
            let total = nu_s.saturating_mul(nv_s);
            if total > 0 && total <= 4096 {
                let slot = (ui - u_min) as usize * nv_s + (vi - v_min) as usize;
                let slots = self.d1_preps.slots(total);
                if let Some(prep) = slots[slot].get() {
                    return Ok(d1_of(prep.eval_d1(nu, nv)));
                }
                let prep = Box::new(PatchD1Prep::new(ui, vi, &self.sl())?);
                let _ = slots[slot].set(prep);
                if let Some(prep) = slots[slot].get() {
                    return Ok(d1_of(prep.eval_d1(nu, nv)));
                }
            }
        }
        Ok(d1_of(sl::d1(nu, nv, ui, vi, &self.sl())?))
    }
    #[inline]
    fn rat(&self) -> bool {
        self.urational || self.vrational
    }
    /// Geom_BSplineSurface::Weights() (the pointer form): the weights when rational, else none.
    #[inline]
    pub fn weights_opt(&self) -> Option<&[f64]> {
        if self.rat() {
            Some(&self.weights)
        } else {
            None
        }
    }
    #[inline]
    fn sl(&self) -> SlSurface<'_, Pnt> {
        SlSurface {
            poles: &self.poles,
            nb_v: self.nb_v,
            weights: self.weights_opt(),
            uknots: &self.uflat,
            vknots: &self.vflat,
            umults: None,
            vmults: None,
            udegree: self.udeg,
            vdegree: self.vdeg,
            urational: self.urational,
            vrational: self.vrational,
            uperiodic: self.uperiodic,
            vperiodic: self.vperiodic,
        }
    }
    #[inline]
    fn unit_weights(&mut self) {
        self.weights = vec![1.0; self.poles.len()];
    }

    // ---------------------------------------------------------------------------------------- accessors

    pub fn max_degree() -> i32 {
        MAX_DEGREE as i32
    }
    pub fn u_degree(&self) -> i32 {
        self.udeg
    }
    pub fn v_degree(&self) -> i32 {
        self.vdeg
    }
    pub fn nb_u_poles(&self) -> i32 {
        (self.poles.len() / self.nb_v) as i32
    }
    pub fn nb_v_poles(&self) -> i32 {
        self.nb_v as i32
    }
    pub fn nb_u_knots(&self) -> i32 {
        self.uknots.len() as i32
    }
    pub fn nb_v_knots(&self) -> i32 {
        self.vknots.len() as i32
    }
    pub fn is_u_rational(&self) -> bool {
        self.urational
    }
    pub fn is_v_rational(&self) -> bool {
        self.vrational
    }
    pub fn u_knot_distribution(&self) -> BSplKnotDistribution {
        self.uknot_set
    }
    pub fn v_knot_distribution(&self) -> BSplKnotDistribution {
        self.vknot_set
    }
    /// The row-major pole grid.
    pub fn poles(&self) -> &[Pnt] {
        &self.poles
    }
    /// Geom_BSplineSurface::Pole(UIndex, VIndex).
    pub fn pole(&self, ui: i32, vi: i32) -> Result<Pnt> {
        if ui < 1 || ui > self.nb_u_poles() || vi < 1 || vi > self.nb_v_poles() {
            return Err(Error::OutOfRange("Geom_BSplineSurface::Pole"));
        }
        Ok(self.poles[(ui - 1) as usize * self.nb_v + (vi - 1) as usize])
    }
    /// Geom_BSplineSurface::Weight (1 when not rational, without range check, as OCCT).
    pub fn weight(&self, ui: i32, vi: i32) -> Result<f64> {
        if !self.rat() {
            return Ok(1.0);
        }
        if ui < 1 || ui > self.nb_u_poles() || vi < 1 || vi > self.nb_v_poles() {
            return Err(Error::OutOfRange("Geom_BSplineSurface::Weight"));
        }
        Ok(self.weights[(ui - 1) as usize * self.nb_v + (vi - 1) as usize])
    }
    /// The weight grid (all 1 when not rational, as Weights(W)).
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }
    pub fn u_knot(&self, i: i32) -> Result<f64> {
        if i < 1 || i > self.nb_u_knots() {
            return Err(Error::OutOfRange("Geom_BSplineSurface::UKnot"));
        }
        Ok(self.uknots[(i - 1) as usize])
    }
    pub fn v_knot(&self, i: i32) -> Result<f64> {
        if i < 1 || i > self.nb_v_knots() {
            return Err(Error::OutOfRange("Geom_BSplineSurface::VKnot"));
        }
        Ok(self.vknots[(i - 1) as usize])
    }
    pub fn u_knots(&self) -> &[f64] {
        &self.uknots
    }
    pub fn v_knots(&self) -> &[f64] {
        &self.vknots
    }
    pub fn u_knot_sequence(&self) -> &[f64] {
        &self.uflat
    }
    pub fn v_knot_sequence(&self) -> &[f64] {
        &self.vflat
    }
    pub fn u_multiplicity(&self, i: i32) -> Result<i32> {
        if i < 1 || i > self.nb_u_knots() {
            return Err(Error::OutOfRange("Geom_BSplineSurface::UMultiplicity"));
        }
        Ok(self.umults[(i - 1) as usize])
    }
    pub fn v_multiplicity(&self, i: i32) -> Result<i32> {
        if i < 1 || i > self.nb_v_knots() {
            return Err(Error::OutOfRange("Geom_BSplineSurface::VMultiplicity"));
        }
        Ok(self.vmults[(i - 1) as usize])
    }
    pub fn u_multiplicities(&self) -> &[i32] {
        &self.umults
    }
    pub fn v_multiplicities(&self) -> &[i32] {
        &self.vmults
    }
    pub fn first_u_knot_index(&self) -> i32 {
        if self.uperiodic {
            1
        } else {
            cl::first_u_knot_index(self.udeg, &self.umults)
        }
    }
    pub fn first_v_knot_index(&self) -> i32 {
        if self.vperiodic {
            1
        } else {
            cl::first_u_knot_index(self.vdeg, &self.vmults)
        }
    }
    pub fn last_u_knot_index(&self) -> i32 {
        if self.uperiodic {
            self.uknots.len() as i32
        } else {
            cl::last_u_knot_index(self.udeg, &self.umults)
        }
    }
    pub fn last_v_knot_index(&self) -> i32 {
        if self.vperiodic {
            self.vknots.len() as i32
        } else {
            cl::last_u_knot_index(self.vdeg, &self.vmults)
        }
    }

    /// Geom_BSplineSurface::PeriodicNormalization (Standard_OutOfRange when the period is below Epsilon of the
    /// parameter: an explicit throw, so release OCCT raises too).
    pub fn periodic_normalization(&self, u: &mut f64, v: &mut f64) -> Result<()> {
        if self.uperiodic {
            normalize(&self.uflat, self.udeg, u, "Geom_BSplineSurface::PeriodicNormalization: Uparameter is too great number")?;
        }
        if self.vperiodic {
            normalize(&self.vflat, self.vdeg, v, "Geom_BSplineSurface::PeriodicNormalization: Vparameter is too great number")?;
        }
        Ok(())
    }

    /// LocateParameter on the distinct knots + FlatIndex, as EvalD1/EvalD2 do.
    #[inline]
    fn locate_flat(&self, u: f64, v: f64) -> (i32, f64, i32, f64) {
        let (ui, nu) = cl::locate_parameter(self.udeg, &self.uknots, Some(&self.umults), u, self.uperiodic, 0);
        let ui = cl::flat_index(self.udeg, ui, &self.umults, self.uperiodic);
        let (vi, nv) = cl::locate_parameter(self.vdeg, &self.vknots, Some(&self.vmults), v, self.vperiodic, 0);
        let vi = cl::flat_index(self.vdeg, vi, &self.vmults, self.vperiodic);
        (ui, nu, vi, nv)
    }

    /// LocateParameter on the flat knots between FromK1 and ToK2 + FlatIndex, as the Local* evaluators do.
    fn locate_local(&self, u: f64, v: f64, fu1: i32, tu2: i32, fv1: i32, tv2: i32) -> Result<(i32, f64, i32, f64)> {
        if fu1 == tu2 || fv1 == tv2 {
            return Err(Error::Domain("Geom_BSplineSurface::LocalD"));
        }
        let (ui, nu) = cl::locate_parameter_flat(self.udeg, &self.uflat, u, self.uperiodic, fu1, tu2);
        let ui = cl::flat_index(self.udeg, ui, &self.umults, self.uperiodic);
        let (vi, nv) = cl::locate_parameter_flat(self.vdeg, &self.vflat, v, self.vperiodic, fv1, tv2);
        let vi = cl::flat_index(self.vdeg, vi, &self.vmults, self.vperiodic);
        Ok((ui, nu, vi, nv))
    }

    pub fn local_d0(&self, u: f64, v: f64, fu1: i32, tu2: i32, fv1: i32, tv2: i32) -> Result<Pnt> {
        let (ui, nu, vi, nv) = self.locate_local(u, v, fu1, tu2, fv1, tv2)?;
        Ok(Pnt::new_arr(sl::d0(nu, nv, ui, vi, &self.sl())?))
    }
    pub fn local_value(&self, u: f64, v: f64, fu1: i32, tu2: i32, fv1: i32, tv2: i32) -> Result<Pnt> {
        self.local_d0(u, v, fu1, tu2, fv1, tv2)
    }
    pub fn local_d1(&self, u: f64, v: f64, fu1: i32, tu2: i32, fv1: i32, tv2: i32) -> Result<SurfD1> {
        let (ui, nu, vi, nv) = self.locate_local(u, v, fu1, tu2, fv1, tv2)?;
        self.eval_d1_cached(nu, nv, ui, vi)
    }
    pub fn local_d2(&self, u: f64, v: f64, fu1: i32, tu2: i32, fv1: i32, tv2: i32) -> Result<SurfD2> {
        let (ui, nu, vi, nv) = self.locate_local(u, v, fu1, tu2, fv1, tv2)?;
        Ok(d2_of(sl::d2(nu, nv, ui, vi, &self.sl())?))
    }
    pub fn local_d3(&self, u: f64, v: f64, fu1: i32, tu2: i32, fv1: i32, tv2: i32) -> Result<SurfD3> {
        let (ui, nu, vi, nv) = self.locate_local(u, v, fu1, tu2, fv1, tv2)?;
        Ok(d3_of(sl::d3(nu, nv, ui, vi, &self.sl())?))
    }
    #[allow(clippy::too_many_arguments)]
    pub fn local_dn(&self, u: f64, v: f64, fu1: i32, tu2: i32, fv1: i32, tv2: i32, nu_: i32, nv_: i32) -> Result<Vec3> {
        let (ui, nu, vi, nv) = self.locate_local(u, v, fu1, tu2, fv1, tv2)?;
        Ok(Vec3::new_arr(sl::dn(nu, nv, nu_, nv_, ui, vi, &self.sl())?))
    }

    // ---------------------------------------------------------------------------------------- iso curves

    /// The poles, weights and rational flag (Geom_BSplineCurve's check) of the U iso curve.
    pub(crate) fn u_iso_data(&self, u: f64) -> (Vec<Pnt>, Vec<f64>) {
        su::iso(u, true, &self.poles, self.nb_v, self.weights_opt(), &self.uflat, None, self.udeg, self.uperiodic)
    }
    pub(crate) fn v_iso_data(&self, v: f64) -> (Vec<Pnt>, Vec<f64>) {
        su::iso(v, false, &self.poles, self.nb_v, self.weights_opt(), &self.vflat, None, self.vdeg, self.vperiodic)
    }

    /// Geom_BSplineSurface::UIso(U, CheckRational).
    pub fn u_iso_check(&self, u: f64, check_rational: bool) -> Result<Curve> {
        let (cp, cw) = self.u_iso_data(u);
        let c = if self.rat() {
            BSplineCurve::new_rational(cp, cw, self.vknots.clone(), self.vmults.clone(), self.vdeg, self.vperiodic, check_rational)?
        } else {
            BSplineCurve::new(cp, self.vknots.clone(), self.vmults.clone(), self.vdeg, self.vperiodic)?
        };
        Ok(Curve::BSpline(c))
    }
    /// Geom_BSplineSurface::VIso(V, CheckRational).
    pub fn v_iso_check(&self, v: f64, check_rational: bool) -> Result<Curve> {
        let (cp, cw) = self.v_iso_data(v);
        let c = if self.rat() {
            BSplineCurve::new_rational(cp, cw, self.uknots.clone(), self.umults.clone(), self.udeg, self.uperiodic, check_rational)?
        } else {
            BSplineCurve::new(cp, self.uknots.clone(), self.umults.clone(), self.udeg, self.uperiodic)?
        };
        Ok(Curve::BSpline(c))
    }

    // ---------------------------------------------------------------------------------------- locate

    /// Geom_BSplineSurface::LocateU -> (I1, I2).
    pub fn locate_u(&self, u: f64, tol: f64, with_knot_repetition: bool) -> Result<(i32, i32)> {
        let mut nu = u;
        let mut vbid = self.vknots[0];
        self.periodic_normalization(&mut nu, &mut vbid)?;
        let k = if with_knot_repetition { &self.uflat } else { &self.uknots };
        Ok(locate(k, nu, tol, false))
    }
    /// Geom_BSplineSurface::LocateV -> (I1, I2). (LocateV's out-of-range tests include the tolerance; LocateU's
    /// do not: both kept as in OCCT.)
    pub fn locate_v(&self, v: f64, tol: f64, with_knot_repetition: bool) -> Result<(i32, i32)> {
        let mut nv = v;
        let mut ubid = self.uknots[0];
        self.periodic_normalization(&mut ubid, &mut nv)?;
        let k = if with_knot_repetition { &self.vflat } else { &self.vknots };
        Ok(locate(k, nv, tol, true))
    }

    // ---------------------------------------------------------------------------------------- resolution

    /// Geom_BSplineSurface::Resolution -> (UTolerance, VTolerance).
    pub fn resolution(&self, tolerance3d: f64) -> (f64, f64) {
        let (mu, mv) = *self.max_deriv_inv.get_or_init(|| {
            let s = SlSurface {
                poles: &self.poles,
                nb_v: self.nb_v,
                weights: self.weights_opt(),
                uknots: &self.uknots,
                vknots: &self.vknots,
                umults: Some(&self.umults),
                vmults: Some(&self.vmults),
                udegree: self.udeg,
                vdegree: self.vdeg,
                urational: self.urational,
                vrational: self.vrational,
                uperiodic: self.uperiodic,
                vperiodic: self.vperiodic,
            };
            sl::resolution(&s, &self.umults, &self.vmults, 1.)
        });
        (tolerance3d * mu, tolerance3d * mv)
    }

    // ---------------------------------------------------------------------------------------- modification

    /// Geom_BSplineSurface::ExchangeUV.
    pub fn exchange_uv(&mut self) {
        let nb_u = self.poles.len() / self.nb_v;
        let nb_v = self.nb_v;
        let mut np = Vec::with_capacity(self.poles.len());
        let mut nw = Vec::with_capacity(self.poles.len());
        for i in 0..nb_v {
            for j in 0..nb_u {
                np.push(self.poles[j * nb_v + i]);
                nw.push(self.weights[j * nb_v + i]);
            }
        }
        self.poles = np;
        self.nb_v = nb_u;
        if self.rat() {
            self.weights = nw;
        } else {
            self.unit_weights();
        }
        std::mem::swap(&mut self.urational, &mut self.vrational);
        std::mem::swap(&mut self.uperiodic, &mut self.vperiodic);
        std::mem::swap(&mut self.udeg, &mut self.vdeg);
        std::mem::swap(&mut self.uknots, &mut self.vknots);
        std::mem::swap(&mut self.umults, &mut self.vmults);
        self.update_u_knots();
        self.update_v_knots();
    }

    /// Geom_BSplineSurface::IncreaseDegree.
    pub fn increase_degree(&mut self, udeg: i32, vdeg: i32) -> Result<()> {
        if udeg != self.udeg {
            if udeg < self.udeg || udeg > MAX_DEGREE as i32 {
                return Err(Error::Construction("Geom_BSplineSurface::IncreaseDegree: bad U degree value"));
            }
            let (from, to) = (self.first_u_knot_index(), self.last_u_knot_index());
            let step = udeg - self.udeg;
            let nbu = self.nb_u_poles() + step * (to - from);
            let nbk = cl::increase_degree_count_knots(self.udeg, udeg, self.uperiodic, &self.umults) as usize;
            let mut np = vec![Pnt::default(); nbu as usize * self.nb_v];
            let mut nk = vec![0.0; nbk];
            let mut nm = vec![0; nbk];
            let rat = self.rat();
            let mut nw = vec![0.0; if rat { np.len() } else { 0 }];
            // OCCT passes &myWeights here (not Weights()): unit weights when not rational, which take the
            // rational path only when the surface is rational (below), so the result is the same.
            sl::increase_degree(
                true,
                self.udeg,
                udeg,
                self.uperiodic,
                &self.poles,
                self.nb_v,
                if rat { Some(&self.weights) } else { None },
                &self.uknots,
                &self.umults,
                &mut np,
                self.nb_v,
                if rat { Some(&mut nw) } else { None },
                &mut nk,
                &mut nm,
            );
            self.poles = np;
            if rat {
                self.weights = nw;
            } else {
                self.unit_weights();
            }
            self.udeg = udeg;
            self.uknots = nk;
            self.umults = nm;
            self.update_u_knots();
        }
        if vdeg != self.vdeg {
            if vdeg < self.vdeg || vdeg > MAX_DEGREE as i32 {
                return Err(Error::Construction("Geom_BSplineSurface::IncreaseDegree: bad V degree value"));
            }
            let (from, to) = (self.first_v_knot_index(), self.last_v_knot_index());
            let step = vdeg - self.vdeg;
            let nbv = (self.nb_v as i32 + step * (to - from)) as usize;
            let nbk = cl::increase_degree_count_knots(self.vdeg, vdeg, self.vperiodic, &self.vmults) as usize;
            let nbu = self.poles.len() / self.nb_v;
            let mut np = vec![Pnt::default(); nbu * nbv];
            let mut nk = vec![0.0; nbk];
            let mut nm = vec![0; nbk];
            let rat = self.rat();
            let mut nw = vec![0.0; if rat { np.len() } else { 0 }];
            sl::increase_degree(
                false,
                self.vdeg,
                vdeg,
                self.vperiodic,
                &self.poles,
                self.nb_v,
                if rat { Some(&self.weights) } else { None },
                &self.vknots,
                &self.vmults,
                &mut np,
                nbv,
                if rat { Some(&mut nw) } else { None },
                &mut nk,
                &mut nm,
            );
            self.poles = np;
            self.nb_v = nbv;
            if rat {
                self.weights = nw;
            } else {
                self.unit_weights();
            }
            self.vdeg = vdeg;
            self.vknots = nk;
            self.vmults = nm;
            self.update_v_knots();
        }
        Ok(())
    }

    /// Geom_BSplineSurface::InsertUKnots(Knots, Mults, ParametricTolerance = 0, Add = true).
    pub fn insert_u_knots(&mut self, knots: &[f64], mults: &[i32], tol: f64, add: bool) -> Result<()> {
        self.insert_knots(true, knots, mults, tol, add)
    }
    /// Geom_BSplineSurface::InsertVKnots.
    pub fn insert_v_knots(&mut self, knots: &[f64], mults: &[i32], tol: f64, add: bool) -> Result<()> {
        self.insert_knots(false, knots, mults, tol, add)
    }
    /// Geom_BSplineSurface::InsertUKnot(U, M, ParametricTolerance, Add).
    pub fn insert_u_knot(&mut self, u: f64, m: i32, tol: f64, add: bool) -> Result<()> {
        self.insert_knots(true, &[u], &[m], tol, add)
    }
    pub fn insert_v_knot(&mut self, v: f64, m: i32, tol: f64, add: bool) -> Result<()> {
        self.insert_knots(false, &[v], &[m], tol, add)
    }

    fn insert_knots(&mut self, udir: bool, knots: &[f64], mults: &[i32], tol: f64, add: bool) -> Result<()> {
        let (deg, per, kn, mu) =
            if udir { (self.udeg, self.uperiodic, &self.uknots, &self.umults) } else { (self.vdeg, self.vperiodic, &self.vknots, &self.vmults) };
        let Some((nbpoles, nbknots)) = cl::prepare_insert_knots(deg, per, kn, mu, knots, Some(mults), tol, add) else {
            return Err(Error::Construction(if udir { "Geom_BSplineSurface::InsertUKnots" } else { "Geom_BSplineSurface::InsertVKnots" }));
        };
        let nbu = self.poles.len() / self.nb_v;
        let cur = if udir { nbu } else { self.nb_v };
        if nbpoles as usize == cur {
            return Ok(());
        }
        let (nu, nv) = if udir { (nbpoles as usize, self.nb_v) } else { (nbu, nbpoles as usize) };
        let mut np = vec![Pnt::default(); nu * nv];
        let mut nk = vec![0.0; nbknots as usize];
        let mut nm = vec![0; nbknots as usize];
        let rat = self.rat();
        let mut nw = vec![0.0; if rat { np.len() } else { 0 }];
        sl::insert_knots(
            udir,
            deg,
            per,
            &self.poles,
            self.nb_v,
            self.weights_opt(),
            kn,
            mu,
            knots,
            Some(mults),
            &mut np,
            nv,
            if rat { Some(&mut nw) } else { None },
            &mut nk,
            &mut nm,
            tol,
            add,
        );
        self.poles = np;
        self.nb_v = nv;
        if rat {
            self.weights = nw;
        } else {
            self.unit_weights();
        }
        if udir {
            self.uknots = nk;
            self.umults = nm;
            self.update_u_knots();
        } else {
            self.vknots = nk;
            self.vmults = nm;
            self.update_v_knots();
        }
        Ok(())
    }

    /// Geom_BSplineSurface::RemoveUKnot: Ok(false) when the knot cannot be removed within `tolerance`.
    pub fn remove_u_knot(&mut self, index: i32, m: i32, tolerance: f64) -> Result<bool> {
        self.remove_knot(true, index, m, tolerance)
    }
    /// Geom_BSplineSurface::RemoveVKnot.
    pub fn remove_v_knot(&mut self, index: i32, m: i32, tolerance: f64) -> Result<bool> {
        self.remove_knot(false, index, m, tolerance)
    }

    fn remove_knot(&mut self, udir: bool, index: i32, m: i32, tolerance: f64) -> Result<bool> {
        if m < 0 {
            return Ok(true);
        }
        let (i1, i2) = if udir { (self.first_u_knot_index(), self.last_u_knot_index()) } else { (self.first_v_knot_index(), self.last_v_knot_index()) };
        let (deg, per) = if udir { (self.udeg, self.uperiodic) } else { (self.vdeg, self.vperiodic) };
        if !per && (index <= i1 || index >= i2) {
            return Err(Error::OutOfRange("Geom_BSplineSurface::RemoveKnot: invalid Index"));
        } else if per && (index < i1 || index > i2) {
            return Err(Error::OutOfRange("Geom_BSplineSurface::RemoveKnot: invalid Index for periodic case"));
        }
        let (kn, mu) = if udir { (&self.uknots, &self.umults) } else { (&self.vknots, &self.vmults) };
        let step = mu[(index - 1) as usize] - m;
        if step <= 0 {
            return Ok(true);
        }
        let nbu = self.poles.len() / self.nb_v;
        let (nu, nv) = if udir { (nbu - step as usize, self.nb_v) } else { (nbu, self.nb_v - step as usize) };
        let nlen = if m == 0 { kn.len() - 1 } else { kn.len() };
        let mut np = vec![Pnt::default(); nu * nv];
        let mut nk = vec![0.0; nlen];
        let mut nm = vec![0; nlen];
        let rat = self.rat();
        let mut nw = vec![0.0; if rat { np.len() } else { 0 }];
        if !sl::remove_knot(
            udir,
            index,
            m,
            deg,
            per,
            &self.poles,
            self.nb_v,
            self.weights_opt(),
            kn,
            mu,
            &mut np,
            nv,
            if rat { Some(&mut nw) } else { None },
            &mut nk,
            &mut nm,
            tolerance,
        ) {
            return Ok(false);
        }
        self.poles = np;
        self.nb_v = nv;
        if rat {
            self.weights = nw;
        } else {
            self.unit_weights();
        }
        if udir {
            self.uknots = nk;
            self.umults = nm;
            self.update_u_knots();
        } else {
            self.vknots = nk;
            self.vmults = nm;
            self.update_v_knots();
        }
        Ok(true)
    }

    /// Geom_BSplineSurface::IncreaseUMultiplicity(UIndex, M).
    pub fn increase_u_multiplicity(&mut self, ui: i32, m: i32) -> Result<()> {
        let k = self.uknots[(ui - 1) as usize];
        let d = m - self.umults[(ui - 1) as usize];
        self.insert_u_knots(&[k], &[d], epsilon(1.), true)
    }
    /// Geom_BSplineSurface::IncreaseUMultiplicity(FromI1, ToI2, M).
    pub fn increase_u_multiplicity_range(&mut self, from: i32, to: i32, m: i32) -> Result<()> {
        let r = (from - 1) as usize..to as usize;
        let k = self.uknots[r.clone()].to_vec();
        let d: Vec<i32> = self.umults[r].iter().map(|&x| m - x).collect();
        self.insert_u_knots(&k, &d, epsilon(1.), true)
    }
    pub fn increase_v_multiplicity(&mut self, vi: i32, m: i32) -> Result<()> {
        let k = self.vknots[(vi - 1) as usize];
        let d = m - self.vmults[(vi - 1) as usize];
        self.insert_v_knots(&[k], &[d], epsilon(1.), true)
    }
    pub fn increase_v_multiplicity_range(&mut self, from: i32, to: i32, m: i32) -> Result<()> {
        let r = (from - 1) as usize..to as usize;
        let k = self.vknots[r.clone()].to_vec();
        let d: Vec<i32> = self.vmults[r].iter().map(|&x| m - x).collect();
        self.insert_v_knots(&k, &d, epsilon(1.), true)
    }
    /// Geom_BSplineSurface::IncrementUMultiplicity(FromI1, ToI2, Step) (InsertUKnots with Add = true).
    pub fn increment_u_multiplicity(&mut self, from: i32, to: i32, step: i32) -> Result<()> {
        let k = self.uknots[(from - 1) as usize..to as usize].to_vec();
        let d = vec![step; k.len()];
        self.insert_u_knots(&k, &d, epsilon(1.), true)
    }
    pub fn increment_v_multiplicity(&mut self, from: i32, to: i32, step: i32) -> Result<()> {
        let k = self.vknots[(from - 1) as usize..to as usize].to_vec();
        let d = vec![step; k.len()];
        self.insert_v_knots(&k, &d, epsilon(1.), true)
    }

    /// Geom_BSplineSurface::SetUKnot(UIndex, K).
    pub fn set_u_knot(&mut self, i: i32, k: f64) -> Result<()> {
        set_knot(&mut self.uknots, i, k)?;
        self.update_u_knots();
        Ok(())
    }
    /// Geom_BSplineSurface::SetVKnot(VIndex, K).
    pub fn set_v_knot(&mut self, i: i32, k: f64) -> Result<()> {
        set_knot(&mut self.vknots, i, k)?;
        self.update_v_knots();
        Ok(())
    }
    /// Geom_BSplineSurface::SetUKnot(UIndex, K, M).
    pub fn set_u_knot_mult(&mut self, i: i32, k: f64, m: i32) -> Result<()> {
        self.increase_u_multiplicity(i, m)?;
        self.set_u_knot(i, k)
    }
    pub fn set_v_knot_mult(&mut self, i: i32, k: f64, m: i32) -> Result<()> {
        self.increase_v_multiplicity(i, m)?;
        self.set_v_knot(i, k)
    }
    /// Geom_BSplineSurface::SetUKnots(UK) with UK indexed `lower..lower + uk.len() - 1`.
    pub fn set_u_knots(&mut self, lower: i32, uk: &[f64]) -> Result<()> {
        set_knots(&mut self.uknots, lower, uk)?;
        self.update_u_knots();
        Ok(())
    }
    pub fn set_v_knots(&mut self, lower: i32, vk: &[f64]) -> Result<()> {
        set_knots(&mut self.vknots, lower, vk)?;
        self.update_v_knots();
        Ok(())
    }

    /// Geom_BSplineSurface::SetUPeriodic.
    pub fn set_u_periodic(&mut self) {
        let (first, last) = (self.first_u_knot_index() as usize, self.last_u_knot_index() as usize);
        self.uknots = self.uknots[first - 1..last].to_vec();
        let mut cm = self.umults[first - 1..last].to_vec();
        let n = cm.len();
        let v = self.udeg.min(cm[0].max(cm[n - 1]));
        cm[0] = v;
        cm[n - 1] = v;
        self.umults = cm;
        let nbp = cl::nb_poles(self.udeg, true, &self.umults) as usize;
        let nbu = self.poles.len() / self.nb_v;
        // ResizeWithTrim(1, nbp, ...): keeps the first rows, fills new rows with default values.
        let keep = nbu.min(nbp) * self.nb_v;
        self.poles.truncate(keep);
        self.poles.resize(nbp * self.nb_v, Pnt::default());
        if self.rat() {
            self.weights.truncate(keep);
            self.weights.resize(nbp * self.nb_v, 0.0);
        } else {
            self.unit_weights();
        }
        self.uperiodic = true;
        self.update_u_knots();
    }
    /// Geom_BSplineSurface::SetVPeriodic.
    pub fn set_v_periodic(&mut self) {
        let (first, last) = (self.first_v_knot_index() as usize, self.last_v_knot_index() as usize);
        self.vknots = self.vknots[first - 1..last].to_vec();
        let mut cm = self.vmults[first - 1..last].to_vec();
        let n = cm.len();
        let v = self.vdeg.min(cm[0].max(cm[n - 1]));
        cm[0] = v;
        cm[n - 1] = v;
        self.vmults = cm;
        let nbp = cl::nb_poles(self.vdeg, true, &self.vmults) as usize;
        let nbu = self.poles.len() / self.nb_v;
        let keepc = self.nb_v.min(nbp);
        let mut np = vec![Pnt::default(); nbu * nbp];
        let mut nw = vec![0.0; nbu * nbp];
        for i in 0..nbu {
            for j in 0..keepc {
                np[i * nbp + j] = self.poles[i * self.nb_v + j];
                nw[i * nbp + j] = self.weights[i * self.nb_v + j];
            }
        }
        self.poles = np;
        self.nb_v = nbp;
        if self.rat() {
            self.weights = nw;
        } else {
            self.unit_weights();
        }
        self.vperiodic = true;
        self.update_v_knots();
    }

    /// Geom_BSplineSurface::SetUOrigin.
    pub fn set_u_origin(&mut self, index: i32) -> Result<()> {
        if !self.uperiodic {
            return Err(Error::NoSuchObject("Geom_BSplineSurface::SetUOrigin: surface is not U periodic"));
        }
        let (first, last) = (self.first_u_knot_index(), self.last_u_knot_index());
        if index < first || index > last {
            return Err(Error::Domain("Geom_BSplineCurve::SetUOrigin: Index out of range"));
        }
        let (nk, nm, pidx) = origin_knots(&self.uknots, &self.umults, first, last, index);
        let nbu = self.poles.len() / self.nb_v;
        let nb_v = self.nb_v;
        let mut order: Vec<usize> = ((pidx - 1) as usize..nbu).collect();
        order.extend(0..(pidx - 1) as usize);
        let mut np = Vec::with_capacity(self.poles.len());
        let mut nw = Vec::with_capacity(self.poles.len());
        for &i in &order {
            np.extend_from_slice(&self.poles[i * nb_v..(i + 1) * nb_v]);
            nw.extend_from_slice(&self.weights[i * nb_v..(i + 1) * nb_v]);
        }
        self.poles = np;
        if self.rat() {
            self.weights = nw;
        } else {
            self.unit_weights();
        }
        self.uknots = nk;
        self.umults = nm;
        self.update_u_knots();
        Ok(())
    }
    /// Geom_BSplineSurface::SetVOrigin.
    pub fn set_v_origin(&mut self, index: i32) -> Result<()> {
        if !self.vperiodic {
            return Err(Error::NoSuchObject("Geom_BSplineSurface::SetVOrigin: surface is not V periodic"));
        }
        let (first, last) = (self.first_v_knot_index(), self.last_v_knot_index());
        if index < first || index > last {
            return Err(Error::Domain("Geom_BSplineCurve::SetVOrigin: Index out of range"));
        }
        let (nk, nm, pidx) = origin_knots(&self.vknots, &self.vmults, first, last, index);
        let nbu = self.poles.len() / self.nb_v;
        let nb_v = self.nb_v;
        let mut order: Vec<usize> = ((pidx - 1) as usize..nb_v).collect();
        order.extend(0..(pidx - 1) as usize);
        let mut np = Vec::with_capacity(self.poles.len());
        let mut nw = Vec::with_capacity(self.poles.len());
        for i in 0..nbu {
            for &j in &order {
                np.push(self.poles[i * nb_v + j]);
                nw.push(self.weights[i * nb_v + j]);
            }
        }
        self.poles = np;
        if self.rat() {
            self.weights = nw;
        } else {
            self.unit_weights();
        }
        self.vknots = nk;
        self.vmults = nm;
        self.update_v_knots();
        Ok(())
    }

    /// Geom_BSplineSurface::SetUNotPeriodic.
    pub fn set_u_not_periodic(&mut self) {
        if self.uperiodic {
            self.unperiodize(true);
            self.uperiodic = false;
            self.update_u_knots();
        }
    }
    /// Geom_BSplineSurface::SetVNotPeriodic.
    pub fn set_v_not_periodic(&mut self) {
        if self.vperiodic {
            self.unperiodize(false);
            self.vperiodic = false;
            self.update_v_knots();
        }
    }
    fn unperiodize(&mut self, udir: bool) {
        let (deg, kn, mu) = if udir { (self.udeg, &self.uknots, &self.umults) } else { (self.vdeg, &self.vknots, &self.vmults) };
        let (nbk, nbp) = cl::prepare_unperiodize(deg, mu);
        let nbu = self.poles.len() / self.nb_v;
        let (nu, nv) = if udir { (nbp as usize, self.nb_v) } else { (nbu, nbp as usize) };
        let mut np = vec![Pnt::default(); nu * nv];
        let mut nk = vec![0.0; nbk as usize];
        let mut nm = vec![0; nbk as usize];
        let rat = self.rat();
        let mut nw = vec![0.0; if rat { np.len() } else { 0 }];
        sl::unperiodize(udir, deg, mu, kn, &self.poles, self.nb_v, self.weights_opt(), &mut nm, &mut nk, &mut np, nv, if rat { Some(&mut nw) } else { None });
        self.poles = np;
        self.nb_v = nv;
        if rat {
            self.weights = nw;
        } else {
            self.unit_weights();
        }
        if udir {
            self.umults = nm;
            self.uknots = nk;
        } else {
            self.vmults = nm;
            self.vknots = nk;
        }
    }

    /// Geom_BSplineSurface::Segment(U1, U2, V1, V2, theUTolerance, theVTolerance) (OCCT's defaults for the
    /// tolerances are Precision::PConfusion()).
    pub fn segment(&mut self, u1: f64, u2: f64, v1: f64, v2: f64, utol: f64, vtol: f64) -> Result<()> {
        if u2 < u1 || v2 < v1 {
            return Err(Error::Domain("Geom_BSplineSurface::Segment"));
        }
        let eps_u = epsilon(u2.abs().max(u1.abs())).max(utol);
        let eps_v = epsilon(v2.abs().max(v1.abs())).max(vtol);
        self.segment_impl(u1, u2, v1, v2, eps_u, eps_v, true, true)
    }
    /// Geom_BSplineSurface::CheckAndSegment.
    pub fn check_and_segment(&mut self, u1: f64, u2: f64, v1: f64, v2: f64, utol: f64, vtol: f64) -> Result<()> {
        if u2 < u1 || v2 < v1 {
            return Err(Error::Domain("Geom_BSplineSurface::CheckAndSegment"));
        }
        let eps_u = epsilon(u2.abs().max(u1.abs())).max(utol);
        let eps_v = epsilon(v2.abs().max(v1.abs())).max(vtol);
        let su_ = (u1 - self.uknots[0]).abs() > eps_u || (u2 - self.uknots[self.uknots.len() - 1]).abs() > eps_u;
        let sv_ = (v1 - self.vknots[0]).abs() > eps_v || (v2 - self.vknots[self.vknots.len() - 1]).abs() > eps_v;
        self.segment_impl(u1, u2, v1, v2, eps_u, eps_v, su_, sv_)
    }

    #[allow(clippy::too_many_arguments)]
    fn segment_impl(&mut self, u1: f64, u2: f64, v1: f64, v2: f64, eps_u: f64, eps_v: f64, seg_u: bool, seg_v: bool) -> Result<()> {
        let mut delta_u = u2 - u1;
        if self.uperiodic {
            let per = self.uknots[self.uknots.len() - 1] - self.uknots[0];
            if delta_u - per > precision::p_confusion() {
                return Err(Error::Domain("Geom_BSplineSurface::Segment"));
            }
            if delta_u > per {
                delta_u = per;
            }
        }
        let mut delta_v = v2 - v1;
        if self.vperiodic {
            let per = self.vknots[self.vknots.len() - 1] - self.vknots[0];
            if delta_v - per > precision::p_confusion() {
                return Err(Error::Domain("Geom_BSplineSurface::Segment"));
            }
            if delta_v > per {
                delta_v = per;
            }
        }
        let loc_u = |s: &Self, u: f64| cl::locate_parameter_knots(&s.uknots, u, s.uperiodic, 1, s.uknots.len() as i32);
        let loc_v = |s: &Self, v: f64| cl::locate_parameter_knots(&s.vknots, v, s.vperiodic, 1, s.vknots.len() as i32);
        let (_, new_u1) = loc_u(self, u1);
        let (_, new_u2) = loc_u(self, u2);
        if seg_u {
            let k = [new_u1.min(new_u2), new_u1.max(new_u2)];
            self.insert_u_knots(&k, &[self.udeg, self.udeg], eps_u, true)?;
        }
        let (_, new_v1) = loc_v(self, v1);
        let (_, new_v2) = loc_v(self, v2);
        if seg_v {
            let k = [new_v1.min(new_v2), new_v1.max(new_v2)];
            self.insert_v_knots(&k, &[self.vdeg, self.vdeg], eps_v, true)?;
        }
        if self.uperiodic && seg_u {
            let (mut index, u) = loc_u(self, u1);
            if (self.uknots[index as usize] - u).abs() <= eps_u {
                index += 1;
            }
            self.set_u_origin(index)?;
            self.set_u_not_periodic();
        }
        let (mut i1u, u) = loc_u(self, new_u1);
        if (self.uknots[i1u as usize] - u).abs() <= eps_u {
            i1u += 1;
        }
        let (mut i2u, u) = loc_u(self, new_u1 + delta_u);
        if (self.uknots[i2u as usize] - u).abs() <= eps_u || i2u == i1u {
            i2u += 1;
        }
        let mut nuk = self.uknots[(i1u - 1) as usize..i2u as usize].to_vec();
        let mut num = self.umults[(i1u - 1) as usize..i2u as usize].to_vec();
        let _ = &mut nuk;
        if seg_u {
            let n = num.len();
            num[0] = self.udeg + 1;
            num[n - 1] = self.udeg + 1;
        }
        if self.vperiodic && seg_v {
            let (mut index, v) = loc_v(self, v1);
            if (self.vknots[index as usize] - v).abs() <= eps_v {
                index += 1;
            }
            self.set_v_origin(index)?;
            self.set_v_not_periodic();
        }
        let (mut i1v, v) = loc_v(self, new_v1);
        if (self.vknots[i1v as usize] - v).abs() <= eps_v {
            i1v += 1;
        }
        let (mut i2v, v) = loc_v(self, new_v1 + delta_v);
        if (self.vknots[i2v as usize] - v).abs() <= eps_v || i2v == i1v {
            i2v += 1;
        }
        let nvk = self.vknots[(i1v - 1) as usize..i2v as usize].to_vec();
        let mut nvm = self.vmults[(i1v - 1) as usize..i2v as usize].to_vec();
        if seg_v {
            let n = nvm.len();
            nvm[0] = self.vdeg + 1;
            nvm[n - 1] = self.vdeg + 1;
        }
        let nbu = self.poles.len() / self.nb_v;
        let p1u = cl::pole_index(self.udeg, i1u, self.uperiodic, &self.umults) + 1;
        let p2u = (cl::pole_index(self.udeg, i2u, self.uperiodic, &self.umults) + 1).min(nbu as i32);
        let p1v = cl::pole_index(self.vdeg, i1v, self.vperiodic, &self.vmults) + 1;
        let p2v = (cl::pole_index(self.vdeg, i2v, self.vperiodic, &self.vmults) + 1).min(self.nb_v as i32);
        let nv = (p2v - p1v + 1) as usize;
        let mut np = Vec::new();
        let mut nw = Vec::new();
        for i in p1u..=p2u {
            for j in p1v..=p2v {
                let k = (i - 1) as usize * self.nb_v + (j - 1) as usize;
                np.push(self.poles[k]);
                nw.push(self.weights[k]);
            }
        }
        self.poles = np;
        self.nb_v = nv;
        if self.rat() {
            self.weights = nw;
        } else {
            self.unit_weights();
        }
        self.uknots = nuk;
        self.umults = num;
        self.vknots = nvk;
        self.vmults = nvm;
        self.update_u_knots();
        self.update_v_knots();
        Ok(())
    }

    /// Geom_BSplineSurface::SetPole(UIndex, VIndex, P) (no range check in OCCT: out of range panics here).
    pub fn set_pole(&mut self, ui: i32, vi: i32, p: Pnt) {
        self.poles[(ui - 1) as usize * self.nb_v + (vi - 1) as usize] = p;
        self.invalidate();
    }
    /// Geom_BSplineSurface::SetPole(UIndex, VIndex, P, Weight).
    pub fn set_pole_weight(&mut self, ui: i32, vi: i32, p: Pnt, w: f64) -> Result<()> {
        self.set_weight(ui, vi, w)?;
        self.set_pole(ui, vi, p);
        Ok(())
    }
    /// Geom_BSplineSurface::SetPoleCol(VIndex, CPoles) with CPoles indexed from `lower`.
    pub fn set_pole_col(&mut self, vi: i32, lower: i32, cpoles: &[Pnt]) -> Result<()> {
        let nbu = self.nb_u_poles();
        if vi < 1 || vi > self.nb_v_poles() {
            return Err(Error::OutOfRange("Geom_BSplineSurface::SetPoleCol: VIndex out of range"));
        }
        let upper = lower + cpoles.len() as i32 - 1;
        if lower < 1 || lower > nbu || upper < 1 || upper > nbu {
            return Err(Error::Construction("Geom_BSplineSurface::SetPoleCol: invalid array dimension"));
        }
        for (k, p) in cpoles.iter().enumerate() {
            self.poles[(lower as usize - 1 + k) * self.nb_v + (vi - 1) as usize] = *p;
        }
        self.invalidate();
        Ok(())
    }
    /// Geom_BSplineSurface::SetPoleRow(UIndex, CPoles).
    pub fn set_pole_row(&mut self, ui: i32, lower: i32, cpoles: &[Pnt]) -> Result<()> {
        let nbv = self.nb_v_poles();
        if ui < 1 || ui > self.nb_u_poles() {
            return Err(Error::OutOfRange("Geom_BSplineSurface::SetPoleRow: UIndex out of range"));
        }
        let upper = lower + cpoles.len() as i32 - 1;
        if lower < 1 || lower > nbv || upper < 1 || upper > nbv {
            return Err(Error::Construction("Geom_BSplineSurface::SetPoleRow: invalid array dimension"));
        }
        for (k, p) in cpoles.iter().enumerate() {
            self.poles[(ui - 1) as usize * self.nb_v + lower as usize - 1 + k] = *p;
        }
        self.invalidate();
        Ok(())
    }
    /// Geom_BSplineSurface::SetPoleCol(VIndex, CPoles, CPoleWeights).
    pub fn set_pole_col_weights(&mut self, vi: i32, lower: i32, cpoles: &[Pnt], cw: &[f64]) -> Result<()> {
        self.set_pole_col(vi, lower, cpoles)?;
        self.set_weight_col(vi, lower, cw)
    }
    pub fn set_pole_row_weights(&mut self, ui: i32, lower: i32, cpoles: &[Pnt], cw: &[f64]) -> Result<()> {
        self.set_pole_row(ui, lower, cpoles)?;
        self.set_weight_row(ui, lower, cw)
    }

    fn after_weights(&mut self) {
        (self.urational, self.vrational) = su::rational(&self.weights, self.nb_v);
        if !self.rat() {
            self.unit_weights();
        }
        self.invalidate();
    }

    /// Geom_BSplineSurface::SetWeight.
    pub fn set_weight(&mut self, ui: i32, vi: i32, w: f64) -> Result<()> {
        if w <= gp::resolution() {
            return Err(Error::Construction("Geom_BSplineSurface::SetWeight: Weight too small"));
        }
        if ui < 1 || ui > self.nb_u_poles() || vi < 1 || vi > self.nb_v_poles() {
            return Err(Error::OutOfRange("Geom_BSplineSurface::SetWeight: Index and #pole mismatch"));
        }
        self.weights[(ui - 1) as usize * self.nb_v + (vi - 1) as usize] = w;
        self.after_weights();
        Ok(())
    }
    /// Geom_BSplineSurface::SetWeightCol (a weight below Resolution raises after the previous ones were written,
    /// as in OCCT).
    pub fn set_weight_col(&mut self, vi: i32, lower: i32, cw: &[f64]) -> Result<()> {
        let nbu = self.nb_u_poles();
        if vi < 1 || vi > self.nb_v_poles() {
            return Err(Error::OutOfRange("Geom_BSplineSurface::SetWeightCol: Index and #pole mismatch"));
        }
        let upper = lower + cw.len() as i32 - 1;
        if lower < 1 || lower > nbu || upper < 1 || upper > nbu {
            return Err(Error::Construction("Geom_BSplineSurface::SetWeightCol: invalid array dimension"));
        }
        for (k, &w) in cw.iter().enumerate() {
            if w <= gp::resolution() {
                return Err(Error::Construction("Geom_BSplineSurface::SetWeightCol: Weight too small"));
            }
            self.weights[(lower as usize - 1 + k) * self.nb_v + (vi - 1) as usize] = w;
        }
        self.after_weights();
        Ok(())
    }
    /// Geom_BSplineSurface::SetWeightRow.
    pub fn set_weight_row(&mut self, ui: i32, lower: i32, cw: &[f64]) -> Result<()> {
        let nbv = self.nb_v_poles();
        if ui < 1 || ui > self.nb_u_poles() {
            return Err(Error::OutOfRange("Geom_BSplineSurface::SetWeightRow: Index and #pole mismatch"));
        }
        let upper = lower + cw.len() as i32 - 1;
        if lower < 1 || lower > nbv || upper < 1 || upper > nbv {
            return Err(Error::Construction("Geom_BSplineSurface::SetWeightRow: invalid array dimension"));
        }
        for (k, &w) in cw.iter().enumerate() {
            if w <= gp::resolution() {
                return Err(Error::Construction("Geom_BSplineSurface::SetWeightRow: Weight too small"));
            }
            self.weights[(ui - 1) as usize * self.nb_v + lower as usize - 1 + k] = w;
        }
        self.after_weights();
        Ok(())
    }
}

/// SetUKnot / SetVKnot checks and assignment (1-based index).
fn set_knot(knots: &mut [f64], i: i32, k: f64) -> Result<()> {
    let n = knots.len() as i32;
    if i < 1 || i > n {
        return Err(Error::OutOfRange("Geom_BSplineSurface::SetKnot: Index and #knots mismatch"));
    }
    let kv = |j: i32| knots[(j - 1) as usize];
    let d = epsilon(k).abs();
    let bad = if i == 1 {
        k >= kv(2) - d
    } else if i == n {
        k <= kv(n - 1) + d
    } else {
        k <= kv(i - 1) + d || k >= kv(i + 1) - d
    };
    if bad {
        return Err(Error::Construction("Geom_BSplineSurface::SetKnot: K out of range"));
    }
    knots[(i - 1) as usize] = k;
    Ok(())
}

/// SetUKnots / SetVKnots (knot values written in order; a too-close value raises mid-way, as in OCCT).
fn set_knots(knots: &mut [f64], lower: i32, uk: &[f64]) -> Result<()> {
    let n = knots.len() as i32;
    let upper = lower + uk.len() as i32 - 1;
    if lower < 1 || lower > n || upper < 1 || upper > n {
        return Err(Error::OutOfRange("Geom_BSplineSurface::SetKnots: invalid array dimension"));
    }
    let r = gp::resolution();
    if lower > 1 && (uk[0] - knots[(lower - 2) as usize]).abs() <= r {
        return Err(Error::Construction("Geom_BSplineSurface::SetKnots: invalid knot value"));
    }
    if upper < n && (uk[uk.len() - 1] - knots[upper as usize]).abs() <= r {
        return Err(Error::Construction("Geom_BSplineSurface::SetKnots: invalid knot value"));
    }
    let mut k1 = uk[0];
    for (o, &k) in uk.iter().enumerate() {
        knots[(lower - 1) as usize + o] = k;
        if o != 0 {
            if (k - k1).abs() <= r {
                return Err(Error::Construction("Geom_BSplineSurface::SetKnots: invalid knot value"));
            }
            k1 = k;
        }
    }
    Ok(())
}

/// The knots, mults and first pole index of SetUOrigin / SetVOrigin.
fn origin_knots(knots: &[f64], mults: &[i32], first: i32, last: i32, index: i32) -> (Vec<f64>, Vec<i32>, i32) {
    let kv = |i: i32| knots[(i - 1) as usize];
    let mv = |i: i32| mults[(i - 1) as usize];
    let period = kv(last) - kv(first);
    let mut nk = Vec::with_capacity(knots.len());
    let mut nm = Vec::with_capacity(knots.len());
    for i in index..=last {
        nk.push(kv(i));
        nm.push(mv(i));
    }
    for i in first + 1..=index {
        nk.push(kv(i) + period);
        nm.push(mv(i));
    }
    // OCCT sizes the new arrays as the old ones; in the periodic case first = 1, last = n: same length.
    nk.resize(knots.len(), 0.0);
    nm.resize(knots.len(), 0);
    let mut pidx = 1;
    for i in first + 1..=index {
        pidx += mv(i);
    }
    (nk, nm, pidx)
}

/// LocateU / LocateV on `k` (1-based results). `v_tol`: LocateV's variant of the out-of-range tests.
fn locate(k: &[f64], p: f64, tol: f64, v_tol: bool) -> (i32, i32) {
    let n = k.len() as i32;
    let first = k[0];
    let last = k[k.len() - 1];
    let pt = tol.abs();
    let below = if v_tol { p < first - pt } else { p < first };
    let above = if v_tol { p > last + pt } else { p > last };
    if (p - first).abs() <= pt {
        (1, 1)
    } else if (p - last).abs() <= pt {
        (n, n)
    } else if below {
        (0, 1)
    } else if above {
        (n, n + 1)
    } else {
        let mut i1 = cl::hunt(k, p);
        i1 = i1.min(n).max(1);
        while i1 < n && (k[i1 as usize] - p).abs() <= pt {
            i1 += 1;
        }
        if (k[(i1 - 1) as usize] - p).abs() <= pt {
            (i1, i1)
        } else {
            (i1, i1 + 1)
        }
    }
}

trait FromArr {
    fn new_arr(a: [f64; 3]) -> Self;
}
impl FromArr for Pnt {
    #[inline(always)]
    fn new_arr(a: [f64; 3]) -> Self {
        Pnt::new(a[0], a[1], a[2])
    }
}
impl FromArr for Vec3 {
    #[inline(always)]
    fn new_arr(a: [f64; 3]) -> Self {
        Vec3::new(a[0], a[1], a[2])
    }
}

#[inline(always)]
pub(crate) fn d1_of(r: [[f64; 3]; 3]) -> SurfD1 {
    SurfD1 { p: Pnt::new_arr(r[0]), d1u: Vec3::new_arr(r[1]), d1v: Vec3::new_arr(r[2]) }
}
#[inline(always)]
pub(crate) fn d2_of(r: [[f64; 3]; 6]) -> SurfD2 {
    SurfD2 {
        p: Pnt::new_arr(r[0]),
        d1u: Vec3::new_arr(r[1]),
        d1v: Vec3::new_arr(r[2]),
        d2u: Vec3::new_arr(r[3]),
        d2v: Vec3::new_arr(r[4]),
        d2uv: Vec3::new_arr(r[5]),
    }
}
#[inline(always)]
pub(crate) fn d3_of(r: [[f64; 3]; 10]) -> SurfD3 {
    SurfD3 {
        p: Pnt::new_arr(r[0]),
        d1u: Vec3::new_arr(r[1]),
        d1v: Vec3::new_arr(r[2]),
        d2u: Vec3::new_arr(r[3]),
        d2v: Vec3::new_arr(r[4]),
        d2uv: Vec3::new_arr(r[5]),
        d3u: Vec3::new_arr(r[6]),
        d3v: Vec3::new_arr(r[7]),
        d3uuv: Vec3::new_arr(r[8]),
        d3uvv: Vec3::new_arr(r[9]),
    }
}
#[inline(always)]
pub(crate) fn pnt_of(a: [f64; 3]) -> Pnt {
    Pnt::new_arr(a)
}
#[inline(always)]
pub(crate) fn vec_of(a: [f64; 3]) -> Vec3 {
    Vec3::new_arr(a)
}

impl GeomSurface for BSplineSurface {
    /// Geom_BSplineSurface::EvalD0: PeriodicNormalization, then BSplSLib::D0 with flat knots (located there).
    #[inline]
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        let (mut nu, mut nv) = (u, v);
        self.periodic_normalization(&mut nu, &mut nv)?;
        Ok(pnt_of(sl::d0(nu, nv, 0, 0, &self.sl())?))
    }
    /// Geom_BSplineSurface::EvalD1: the span is located on the distinct knots from the raw (u, v), as OCCT.
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let (mut nu, mut nv) = (u, v);
        self.periodic_normalization(&mut nu, &mut nv)?;
        let (ui, nu, vi, nv) = self.locate_flat(u, v);
        self.eval_d1_cached(nu, nv, ui, vi)
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        let (mut nu, mut nv) = (u, v);
        self.periodic_normalization(&mut nu, &mut nv)?;
        let (ui, nu, vi, nv) = self.locate_flat(u, v);
        Ok(d2_of(sl::d2(nu, nv, ui, vi, &self.sl())?))
    }
    /// Geom_BSplineSurface::EvalD3: no PeriodicNormalization in OCCT here.
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        Ok(d3_of(sl::d3(u, v, 0, 0, &self.sl())?))
    }
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        if nu + nv < 1 || nu < 0 || nv < 0 {
            return Err(Error::UndefinedDerivative);
        }
        Ok(vec_of(sl::dn(u, v, nu, nv, 0, 0, &self.sl())?))
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        let (ud, vd) = (self.udeg as usize, self.vdeg as usize);
        (self.uflat[ud], self.uflat[self.uflat.len() - 1 - ud], self.vflat[vd], self.vflat[self.vflat.len() - 1 - vd])
    }
    /// Periodic, or the two boundary iso curves are equal (Geom_BSplineCurve::IsEqual with Confusion).
    fn is_u_closed(&self) -> bool {
        if self.uperiodic {
            return true;
        }
        let (u1, u2, _, _) = self.bounds();
        let (p1, w1) = self.u_iso_data(u1);
        let (p2, w2) = self.u_iso_data(u2);
        let r1 = self.rat() && curve_rational(&w1);
        let r2 = self.rat() && curve_rational(&w2);
        iso_equal(&p1, &w1, r1, &p2, &w2, r2, precision::confusion())
    }
    fn is_v_closed(&self) -> bool {
        if self.vperiodic {
            return true;
        }
        let (_, _, v1, v2) = self.bounds();
        let (p1, w1) = self.v_iso_data(v1);
        let (p2, w2) = self.v_iso_data(v2);
        let r1 = self.rat() && curve_rational(&w1);
        let r2 = self.rat() && curve_rational(&w2);
        iso_equal(&p1, &w1, r1, &p2, &w2, r2, precision::confusion())
    }
    fn is_u_periodic(&self) -> bool {
        self.uperiodic
    }
    fn is_v_periodic(&self) -> bool {
        self.vperiodic
    }
    /// Geom_BSplineSurface::UIso(U): a Geom_BSplineCurve along V.
    fn u_iso(&self, u: f64) -> Result<Curve> {
        self.u_iso_check(u, true)
    }
    fn v_iso(&self, v: f64) -> Result<Curve> {
        self.v_iso_check(v, true)
    }
    fn continuity(&self) -> Shape {
        if self.usmooth < self.vsmooth {
            self.usmooth
        } else {
            self.vsmooth
        }
    }
    /// Standard_RangeError when N < 0 (compiled out of release OCCT).
    fn is_cnu(&self, n: i32) -> Result<bool> {
        is_cn(self.usmooth, n, self.udeg, &self.umults)
    }
    fn is_cnv(&self, n: i32) -> Result<bool> {
        is_cn(self.vsmooth, n, self.vdeg, &self.vmults)
    }
    fn u_reverse(&mut self) {
        cl::reverse_mults(&mut self.umults);
        cl::reverse_knots(&mut self.uknots);
        let last = if self.uperiodic { self.uflat.len() as i32 - self.udeg - 1 } else { self.nb_u_poles() };
        su::reverse(&mut self.poles, self.nb_v, last, true);
        if self.rat() {
            su::reverse(&mut self.weights, self.nb_v, last, true);
        }
        self.update_u_knots();
    }
    fn v_reverse(&mut self) {
        cl::reverse_mults(&mut self.vmults);
        cl::reverse_knots(&mut self.vknots);
        let last = if self.vperiodic { self.vflat.len() as i32 - self.vdeg - 1 } else { self.nb_v as i32 };
        su::reverse(&mut self.poles, self.nb_v, last, false);
        if self.rat() {
            su::reverse(&mut self.weights, self.nb_v, last, false);
        }
        self.update_v_knots();
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        self.uknots[0] + self.uknots[self.uknots.len() - 1] - u
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        self.vknots[0] + self.vknots[self.vknots.len() - 1] - v
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        // OCCT loops column by column; each pole is transformed independently, so the order is irrelevant.
        for p in &mut self.poles {
            p.transform(t);
        }
        self.invalidate();
        Ok(())
    }
}
