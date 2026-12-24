//! Geom2dInt_GInter (IntCurve_IntCurveCurveGen.gxx/.lxx instantiated on Adaptor2d_Curve2d), its conic/curve
//! part Geom2dInt_IntConicCurveOfGInter (IntCurve_UserIntConicCurveGen.gxx) and Geom2dInt_TheIntConicCurveOfGInter
//! (IntCurve_IntConicCurveGen.gxx/.lxx), and Geom2dAPI_InterCurveCurve.
//!
//! The curve/curve case is Geom2dInt_TheIntPCurvePCurveOfGInter (IntCurve_IntPolyPolyGen, in `poly_poly`).
//! The self-intersection entry points (Perform(C, D, ...)) are not ported.

use crate::conic_conic::{closed_copy, IntConicConic};
use crate::curve_tool::CurveTool;
use crate::error::{Error, Result};
use crate::imp_par::ImpParIntersector;
use crate::intres2d::{Domain, Intersection};
use crate::pconic::IConicTool;
use crate::poly_poly::IntPolyPoly;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::{CurveType, Geom2dAdaptorCurve};
use occt_gp::{precision, Circ2d, Elips2d, Hypr2d, Lin2d, Parab2d};
use std::sync::Arc;

/// A conic as GInter dispatches on it.
#[derive(Clone, Copy, Debug)]
pub enum Conic2d {
    Lin(Lin2d),
    Circ(Circ2d),
    Elips(Elips2d),
    Parab(Parab2d),
    Hypr(Hypr2d),
}

impl Conic2d {
    /// The order of the GeomAbs cases (Line, Circle, Ellipse, Parabola, Hyperbola): OCCT always calls
    /// IntCurve_IntConicConic::Perform with the lower kind first, reversing the parameters when that is the second
    /// curve.
    fn rank(&self) -> i32 {
        match self {
            Conic2d::Lin(_) => 0,
            Conic2d::Circ(_) => 1,
            Conic2d::Elips(_) => 2,
            Conic2d::Parab(_) => 3,
            Conic2d::Hypr(_) => 4,
        }
    }
    fn of(c: &CurveTool) -> Result<Option<Conic2d>> {
        Ok(match c.get_type() {
            CurveType::Line => Some(Conic2d::Lin(c.0.line()?)),
            CurveType::Circle => Some(Conic2d::Circ(c.0.circle()?)),
            CurveType::Ellipse => Some(Conic2d::Elips(c.0.ellipse()?)),
            CurveType::Parabola => Some(Conic2d::Parab(c.0.parabola()?)),
            CurveType::Hyperbola => Some(Conic2d::Hypr(c.0.hyperbola()?)),
            _ => None,
        })
    }
    fn itool(&self) -> IConicTool {
        match self {
            Conic2d::Lin(l) => IConicTool::from_lin(l),
            Conic2d::Circ(c) => IConicTool::from_circ(c),
            Conic2d::Elips(e) => IConicTool::from_elips(e),
            Conic2d::Parab(p) => IConicTool::from_parab(p),
            Conic2d::Hypr(h) => IConicTool::from_hypr(h),
        }
    }
}

/// `intconiconi.SetReversedParameters(..); intconiconi.Perform(..)` for any pair, as dispatched by
/// IntCurve_IntCurveCurveGen::InternalPerform and IntCurve_UserIntConicCurveGen::InternalPerform.
pub fn conic_conic(
    c1: &Conic2d,
    d1: &Domain,
    c2: &Conic2d,
    d2: &Domain,
    tol_conf: f64,
    tol: f64,
) -> Result<IntConicConic> {
    let mut ii = IntConicConic::new();
    let (a, da, b, db, rev) = if c2.rank() < c1.rank() { (c2, d2, c1, d1, true) } else { (c1, d1, c2, d2, false) };
    ii.set_reversed_parameters(rev);
    use Conic2d::*;
    match (a, b) {
        (Lin(x), Lin(y)) => ii.perform_lin_lin(x, da, y, db, tol_conf, tol)?,
        (Lin(x), Circ(y)) => ii.perform_lin_circ(x, da, y, db, tol_conf, tol)?,
        (Lin(x), Elips(y)) => ii.perform_lin_elips(x, da, y, db, tol_conf, tol)?,
        (Circ(x), Circ(y)) => ii.perform_circ_circ(x, da, y, db, tol_conf, tol)?,
        (Circ(x), Elips(y)) => ii.perform_circ_elips(x, da, y, db, tol_conf, tol)?,
        (Elips(x), Elips(y)) => ii.perform_elips_elips(x, da, y, db, tol_conf, tol)?,
        (Lin(x), Parab(y)) => ii.perform_lin_parab(x, da, y, db, tol_conf, tol)?,
        (Lin(x), Hypr(y)) => ii.perform_lin_hypr(x, da, y, db, tol_conf, tol)?,
        (Circ(x), Parab(y)) => ii.perform_circ_parab(x, da, y, db, tol_conf, tol)?,
        (Circ(x), Hypr(y)) => ii.perform_circ_hypr(x, da, y, db, tol_conf, tol)?,
        (Elips(x), Parab(y)) => ii.perform_elips_parab(x, da, y, db, tol_conf, tol)?,
        (Elips(x), Hypr(y)) => ii.perform_elips_hypr(x, da, y, db, tol_conf, tol)?,
        (Parab(x), Parab(y)) => ii.perform_parab_parab(x, da, y, db, tol_conf, tol)?,
        (Parab(x), Hypr(y)) => ii.perform_parab_hypr(x, da, y, db, tol_conf, tol)?,
        (Hypr(x), Hypr(y)) => ii.perform_hypr_hypr(x, da, y, db, tol_conf, tol)?,
        _ => unreachable!("pairs are ordered by rank"),
    }
    Ok(ii)
}

/// Exact convex-hull rejection for a line domain against a 2D BSpline or Bezier curve's control poles.
#[inline]
fn line_rejects_poles_xy(
    lin: &Lin2d,
    d1: &Domain,
    poles: &[[f64; 2]],
    d2: &Domain,
    tol_conf: f64,
    tol: f64,
) -> bool {
    if poles.is_empty() || !d2.has_first_point() || !d2.has_last_point() {
        return false;
    }
    let (a, b, c) = lin.coefficients();
    let loc = lin.location();
    let dir = lin.direction();
    let (lx, ly) = (loc.x(), loc.y());
    let (dx, dy) = (dir.x(), dir.y());
    let d1_tol = (if d1.has_first_point() { d1.ft() } else { 0.0 })
        .max(if d1.has_last_point() { d1.lt() } else { 0.0 });
    let d2_tol = d2.ft().max(d2.lt());
    let margin = tol_conf.max(tol).max(d1_tol).max(d2_tol).max(1.0e-7) * 2.0 + 1.0e-6;
    if !margin.is_finite() {
        return false;
    }

    let mut s_min = f64::INFINITY;
    let mut s_max = f64::NEG_INFINITY;
    let mut t_min = f64::INFINITY;
    let mut t_max = f64::NEG_INFINITY;
    for &[px, py] in poles {
        let s = a * px + b * py + c;
        if s < s_min {
            s_min = s;
        }
        if s > s_max {
            s_max = s;
        }
        let t = (px - lx) * dx + (py - ly) * dy;
        if t < t_min {
            t_min = t;
        }
        if t > t_max {
            t_max = t;
        }
    }
    if !(s_min.is_finite() && s_max.is_finite() && t_min.is_finite() && t_max.is_finite()) {
        return false;
    }
    if s_min > margin || s_max < -margin {
        return true;
    }
    if d1.has_first_point() && t_max < d1.fp() - margin {
        return true;
    }
    if d1.has_last_point() && t_min > d1.lp() + margin {
        return true;
    }
    false
}

#[inline]
fn line_rejects_curve(
    lin: &Lin2d,
    d1: &Domain,
    c2: &Geom2dAdaptorCurve,
    d2: &Domain,
    tol_conf: f64,
    tol: f64,
) -> bool {
    let poles = match c2.get_type() {
        CurveType::BSplineCurve => c2.bspline().map(|bs| bs.poles_xy()),
        CurveType::BezierCurve => c2.bezier().map(|bz| bz.poles_xy()),
        _ => None,
    };
    match poles {
        Some(p) => line_rejects_poles_xy(lin, d1, p, d2, tol_conf, tol),
        None => false,
    }
}

/// Geom2dInt_TheIntConicCurveOfGInter::Perform(conic, D1, PCurve, D2, TolConf, Tol): a circle or ellipse gets an
/// equivalent-parameter period on a non-closed domain, then IntImpParGen_Intersector runs with the conic implicit.
pub fn conic_curve_gen(
    conic: &Conic2d,
    d1: &Domain,
    pcurve: &CurveTool,
    d2: &Domain,
    tol_conf: f64,
    tol: f64,
    reversed: bool,
) -> Result<Intersection> {
    if let Conic2d::Lin(lin) = conic {
        if line_rejects_curve(lin, d1, pcurve.0, d2, tol_conf, tol) {
            let mut inter = Intersection::default();
            inter.set_reversed_parameters(reversed);
            inter.done = true;
            return Ok(inter);
        }
    }
    let itool = conic.itool();
    let d = match conic {
        Conic2d::Circ(_) | Conic2d::Elips(_) => closed_copy(d1)?,
        _ => *d1,
    };
    // `myintersection.SetReversedParameters(ReversedParameters())`
    let mut inter = ImpParIntersector::new();
    inter.base.set_reversed_parameters(reversed);
    inter.perform(&itool, &d, pcurve, d2, tol_conf, tol)?;
    Ok(inter.base)
}

/// Geom2dInt_IntConicCurveOfGInter (IntCurve_UserIntConicCurveGen): a conic against an Adaptor2d curve, split on
/// the C1 intervals of the curve.
#[derive(Clone, Debug, Default)]
pub struct IntConicCurve {
    pub(crate) base: Intersection,
    param1inf: f64,
    param1sup: f64,
    param2inf: f64,
    param2sup: f64,
}

impl IntConicCurve {
    pub fn new() -> Self {
        Self::default()
    }

    /// Perform(Conic, D1, C2, D2, TolConf, Tol)
    pub fn perform(
        &mut self,
        conic: &Conic2d,
        d1: &Domain,
        c2: &CurveTool,
        d2: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let nb_inter_c2 = c2.nb_intervals()?;
        if nb_inter_c2 > 1 {
            let d2_first = d2.first_parameter()?;
            let d2_last = d2.last_parameter()?;
            let mut ok = true;
            self.param1inf = if d1.has_first_point() { d1.first_parameter()? } else { -precision::infinite() };
            self.param1sup = if d1.has_last_point() { d1.last_parameter()? } else { precision::infinite() };
            self.param2inf = c2.first_parameter();
            self.param2sup = c2.last_parameter();
            let tab2 = c2.intervals()?;
            let mut num = 1;
            while ok && num <= nb_inter_c2 {
                let (mut pinf, mut psup) = (tab2[num as usize - 1], tab2[num as usize]);
                if pinf > d2_last || psup < d2_first {
                    ok = false;
                } else {
                    if pinf < d2_first {
                        pinf = d2_first;
                    }
                    if psup > d2_last {
                        psup = d2_last;
                    }
                    if psup - pinf > precision::REAL_EPSILON {
                        let mut dn = Domain::default();
                        dn.set_values(
                            &c2.0.value(pinf)?,
                            pinf,
                            d2.first_tolerance()?,
                            &c2.0.value(psup)?,
                            psup,
                            d2.last_tolerance()?,
                        );
                        self.internal_perform(conic, d1, c2, &dn, tol_conf, tol, true)?;
                    }
                }
                num += 1;
            }
        } else {
            self.internal_perform(conic, d1, c2, d2, tol_conf, tol, false)?;
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn internal_perform(
        &mut self,
        conic: &Conic2d,
        d1: &Domain,
        c2: &CurveTool,
        d2: &Domain,
        tol_conf: f64,
        tol: f64,
        composite: bool,
    ) -> Result<()> {
        let r = match Conic2d::of(c2)? {
            Some(k2) => conic_conic(conic, d1, &k2, d2, tol_conf, tol)?.base,
            // UserIntConicCurveGen sets its member's flag to false.
            None => conic_curve_gen(conic, d1, c2, d2, tol_conf, tol, false)?,
        };
        if composite {
            self.base.append_inter(&r, self.param1inf, self.param1sup, self.param2inf, self.param2sup)?;
        } else {
            self.base.set_values(&r);
        }
        Ok(())
    }
}

/// Geom2dInt_GInter
#[derive(Clone, Debug)]
pub struct GInter {
    pub(crate) base: Intersection,
    param1inf: f64,
    param1sup: f64,
    param2inf: f64,
    param2sup: f64,
}

impl Default for GInter {
    fn default() -> Self {
        GInter {
            base: Intersection::default(),
            param1inf: -precision::infinite(),
            param1sup: precision::infinite(),
            param2inf: -precision::infinite(),
            param2sup: precision::infinite(),
        }
    }
}

impl std::ops::Deref for GInter {
    type Target = Intersection;
    fn deref(&self) -> &Intersection {
        &self.base
    }
}

impl GInter {
    pub fn new() -> Self {
        Self::default()
    }

    /// ComputeDomain(C, TolDomain)
    pub fn compute_domain(c: &Geom2dAdaptorCurve, tol_domain: f64) -> Result<Domain> {
        let mut d1 = Domain::default();
        match c.get_type() {
            CurveType::Ellipse | CurveType::Circle => {
                let f = c.first_parameter();
                let l = c.last_parameter();
                let p1 = c.value(f)?;
                let p2 = c.value(l)?;
                d1.set_values(&p1, f, tol_domain, &p2, l, tol_domain);
                d1.set_equivalent_parameters(f, f + std::f64::consts::PI + std::f64::consts::PI)?;
            }
            _ => {
                let pinf = c.first_parameter();
                let psup = c.last_parameter();
                if pinf > -precision::infinite() {
                    if psup < precision::infinite() {
                        d1.set_values(&c.value(pinf)?, pinf, tol_domain, &c.value(psup)?, psup, tol_domain);
                    } else {
                        d1.set_values_half(&c.value(pinf)?, pinf, tol_domain, true);
                    }
                } else if psup < precision::infinite() {
                    d1.set_values_half(&c.value(psup)?, psup, tol_domain, false);
                }
            }
        }
        Ok(d1)
    }

    /// Perform(C1, C2, TolConf, Tol): both domains from the curves' bounds.
    pub fn perform(&mut self, c1: &Geom2dAdaptorCurve, c2: &Geom2dAdaptorCurve, tol_conf: f64, tol: f64) -> Result<()> {
        let tol_domain = if tol_conf > tol { tol_conf } else { tol };
        let d1 = Self::compute_domain(c1, tol_domain)?;
        let d2 = Self::compute_domain(c2, tol_domain)?;
        self.perform_domains(c1, &d1, c2, &d2, tol_conf, tol)
    }

    /// Fast zero-allocation Perform for a straight line `lin` with domain `d1` against `c2` with domain `d2`.
    /// Semantically identical to wrapping `lin` in `Geom2dAdaptorCurve` and calling `perform_domains`.
    pub fn perform_lin_domains(
        &mut self,
        lin: &Lin2d,
        d1: &Domain,
        c2: &Geom2dAdaptorCurve,
        d2: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        self.param1inf = if d1.has_first_point() { d1.first_parameter()? } else { -precision::infinite() };
        self.param1sup = if d1.has_last_point() { d1.last_parameter()? } else { precision::infinite() };
        if line_rejects_curve(lin, d1, c2, d2, tol_conf, tol) {
            self.base.done = true;
            return Ok(());
        }
        let t2 = CurveTool(c2);
        let nbi2 = t2.nb_intervals()?;
        let k1 = Conic2d::Lin(*lin);
        if nbi2 > 1 {
            self.param2inf = t2.first_parameter();
            self.param2sup = t2.last_parameter();
            let tab2 = t2.intervals()?;
            let d2_first = d2.first_parameter()?;
            let d2_last = d2.last_parameter()?;
            let ft = d2.first_tolerance()?;
            let lt = d2.last_tolerance()?;
            for num_c2 in 1..=nbi2 {
                let mut pinf = tab2[num_c2 as usize - 1];
                let mut psup = tab2[num_c2 as usize];
                if pinf < d2_first {
                    pinf = d2_first;
                }
                if psup > d2_last {
                    psup = d2_last;
                }
                if psup - pinf > 1e-10 {
                    let mut dc2 = Domain::default();
                    dc2.set_values(&c2.value(pinf)?, pinf, ft, &c2.value(psup)?, psup, lt);
                    let r = match Conic2d::of(&t2)? {
                        Some(b) => conic_conic(&k1, d1, &b, &dc2, tol_conf, tol)?.base,
                        None => conic_curve_gen(&k1, d1, &t2, &dc2, tol_conf, tol, false)?,
                    };
                    self.base.append_inter(&r, self.param1inf, self.param1sup, self.param2inf, self.param2sup)?;
                }
            }
            Ok(())
        } else {
            self.param2inf = if d2.has_first_point() { d2.first_parameter()? } else { -precision::infinite() };
            self.param2sup = if d2.has_last_point() { d2.last_parameter()? } else { precision::infinite() };
            let r = match Conic2d::of(&t2)? {
                Some(b) => conic_conic(&k1, d1, &b, d2, tol_conf, tol)?.base,
                None => conic_curve_gen(&k1, d1, &t2, d2, tol_conf, tol, false)?,
            };
            self.base.set_values(&r);
            Ok(())
        }
    }

    /// Perform(C, D, TolConf, Tol): the self-intersections of one curve on its domain `d`. A line or
    /// a conic has none; any other curve goes to the polygon / polygon auto intersection.
    pub fn perform_self(&mut self, c: &Geom2dAdaptorCurve, d: &Domain, tol_conf: f64, tol: f64) -> Result<()> {
        self.base.reset_fields();
        match c.get_type() {
            CurveType::Ellipse | CurveType::Circle | CurveType::Parabola | CurveType::Hyperbola | CurveType::Line => {}
            _ => {
                let mut pp = IntPolyPoly::new();
                pp.base.set_reversed_parameters(false);
                pp.perform_self(&CurveTool(c), d, tol_conf, tol)?;
                self.base.set_values(&pp.base);
            }
        }
        self.base.done = true;
        Ok(())
    }

    /// Perform(C, TolConf, Tol): the self-intersections of one curve over the adaptor's whole range. Unlike
    /// ComputeDomain this builds the domain straight from the first and last parameters (no periodic domain),
    /// with the larger of the two tolerances at its ends; a curve infinite both ways is not done.
    pub fn perform_self_whole(&mut self, c: &Geom2dAdaptorCurve, tol_conf: f64, tol: f64) -> Result<()> {
        let tol_domain = if tol < tol_conf { tol_conf } else { tol };
        match c.get_type() {
            CurveType::Ellipse | CurveType::Circle | CurveType::Parabola | CurveType::Hyperbola | CurveType::Line => {
                self.base.reset_fields();
                self.base.done = true;
                return Ok(());
            }
            _ => {}
        }
        let paraminf = c.first_parameter();
        let paramsup = c.last_parameter();
        if precision::is_infinite(paraminf) && precision::is_infinite(paramsup) {
            self.base.done = false;
            return Ok(());
        }
        let mut d1 = Domain::default();
        if paraminf > -precision::infinite() {
            if paramsup < precision::infinite() {
                d1.set_values(&c.value(paraminf)?, paraminf, tol_domain, &c.value(paramsup)?, paramsup, tol_domain);
            } else {
                d1.set_values_half(&c.value(paraminf)?, paraminf, tol_domain, true);
            }
        } else if paramsup < precision::infinite() {
            d1.set_values_half(&c.value(paramsup)?, paramsup, tol_domain, false);
        }
        self.base.reset_fields();
        let mut pp = IntPolyPoly::new();
        pp.base.set_reversed_parameters(false);
        pp.perform_self(&CurveTool(c), &d1, tol_conf, tol)?;
        self.base.set_values(&pp.base);
        self.base.done = true;
        Ok(())
    }

    /// Perform(C1, D1, C2, D2, TolConf, Tol)
    pub fn perform_domains(
        &mut self,
        c1: &Geom2dAdaptorCurve,
        d1: &Domain,
        c2: &Geom2dAdaptorCurve,
        d2: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let (t1, t2) = (CurveTool(c1), CurveTool(c2));
        let nbi1 = t1.nb_intervals()?;
        if nbi1 > 1 {
            self.param1inf = t1.first_parameter();
            self.param1sup = t1.last_parameter();
        } else {
            self.param1inf = if d1.has_first_point() { d1.first_parameter()? } else { -precision::infinite() };
            self.param1sup = if d1.has_last_point() { d1.last_parameter()? } else { precision::infinite() };
        }
        let nbi2 = t2.nb_intervals()?;
        if nbi2 > 1 {
            self.param2inf = t2.first_parameter();
            self.param2sup = t2.last_parameter();
        } else {
            self.param2inf = if d2.has_first_point() { d2.first_parameter()? } else { -precision::infinite() };
            self.param2sup = if d2.has_last_point() { d2.last_parameter()? } else { precision::infinite() };
        }
        if nbi1 > 1 || nbi2 > 1 {
            let tab1 = t1.intervals()?;
            let tab2 = t2.intervals()?;
            self.internal_composite_perform(&t1, d1, 1, nbi1, &tab1, &t2, d2, 1, nbi2, &tab2, tol_conf, tol, true)
        } else {
            self.internal_perform(&t1, d1, &t2, d2, tol_conf, tol, false)
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn internal_perform(
        &mut self,
        c1: &CurveTool,
        d1: &Domain,
        c2: &CurveTool,
        d2: &Domain,
        tol_conf: f64,
        tol: f64,
        composite: bool,
    ) -> Result<()> {
        let k1 = Conic2d::of(c1)?;
        let k2 = Conic2d::of(c2)?;
        let r: Intersection = match (k1, k2) {
            (Some(a), Some(b)) => conic_conic(&a, d1, &b, d2, tol_conf, tol)?.base,
            // GInter's `intconicurv` is Geom2dInt_TheIntConicCurveOfGInter (IntConicCurveGen, no split on the
            // curve's intervals), not the UserIntConicCurveGen class.
            (Some(a), None) => conic_curve_gen(&a, d1, c2, d2, tol_conf, tol, false)?,
            (None, Some(b)) => conic_curve_gen(&b, d2, c1, d1, tol_conf, tol, true)?,
            (None, None) => {
                let mut pp = IntPolyPoly::new();
                pp.base.set_reversed_parameters(false);
                pp.perform(c1, d1, c2, d2, tol_conf, tol)?;
                pp.base
            }
        };
        if composite {
            self.base.append_inter(&r, self.param1inf, self.param1sup, self.param2inf, self.param2sup)?;
        } else {
            self.base.set_values(&r);
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn internal_composite_perform_no_recurs(
        &mut self,
        nb_inter_c1: i32,
        c1: &CurveTool,
        num_inter_c1: i32,
        tab1: &[f64],
        d1: &Domain,
        nb_inter_c2: i32,
        c2: &CurveTool,
        num_inter_c2: i32,
        tab2: &[f64],
        d2: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        if num_inter_c2 > nb_inter_c2 {
            return Ok(());
        }
        let mut dc1 = Domain::default();
        let mut dc2 = Domain::default();
        let mut domain_is_ok = true;
        if nb_inter_c1 > 1 {
            let mut pinf = tab1[num_inter_c1 as usize - 1];
            let mut psup = tab1[num_inter_c1 as usize];
            let u = d1.first_parameter()?;
            if pinf < u {
                pinf = u;
            }
            let u = d1.last_parameter()?;
            if psup > u {
                psup = u;
            }
            if psup - pinf > 1e-10 {
                dc1.set_values(
                    &c1.0.value(pinf)?,
                    pinf,
                    d1.first_tolerance()?,
                    &c1.0.value(psup)?,
                    psup,
                    d1.last_tolerance()?,
                );
            } else {
                domain_is_ok = false;
            }
        } else {
            dc1 = *d1;
        }
        if nb_inter_c2 > 1 {
            let mut pinf = tab2[num_inter_c2 as usize - 1];
            let mut psup = tab2[num_inter_c2 as usize];
            let u = d2.first_parameter()?;
            if pinf < u {
                pinf = u;
            }
            let u = d2.last_parameter()?;
            if psup > u {
                psup = u;
            }
            if psup - pinf > 1e-10 {
                dc2.set_values(
                    &c2.0.value(pinf)?,
                    pinf,
                    d2.first_tolerance()?,
                    &c2.0.value(psup)?,
                    psup,
                    d2.last_tolerance()?,
                );
            } else {
                domain_is_ok = false;
            }
        } else {
            dc2 = *d2;
        }
        if domain_is_ok {
            // OCCT passes (C2, C1) here; with the swapped call in InternalCompositePerform that is the original order.
            self.internal_perform(c2, &dc2, c1, &dc1, tol_conf, tol, true)?;
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn internal_composite_perform(
        &mut self,
        c1: &CurveTool,
        d1: &Domain,
        xnum_c1: i32,
        nb_inter_c1: i32,
        tab1: &[f64],
        c2: &CurveTool,
        d2: &Domain,
        xnum_c2: i32,
        nb_inter_c2: i32,
        tab2: &[f64],
        tol_conf: f64,
        tol: f64,
        recurs_on_c2: bool,
    ) -> Result<()> {
        let mut num_c2 = xnum_c2;
        let num_c1 = xnum_c1;
        if num_c2 > nb_inter_c2 {
            return Ok(());
        }
        if !recurs_on_c2 {
            return self.internal_composite_perform_no_recurs(
                nb_inter_c1, c1, num_c1, tab1, d1, nb_inter_c2, c2, num_c2, tab2, d2, tol_conf, tol,
            );
        }
        // The recursion over the C2 intervals is a loop here.
        loop {
            for i in 1..=nb_inter_c1 {
                self.internal_composite_perform_no_recurs(
                    nb_inter_c2, c2, num_c2, tab2, d2, nb_inter_c1, c1, i, tab1, d1, tol_conf, tol,
                )?;
            }
            if num_c2 < nb_inter_c2 {
                num_c2 += 1;
            } else {
                break;
            }
        }
        let _ = num_c1;
        Ok(())
    }
}

/// Geom2dAPI_InterCurveCurve: the intersections of two Geom2d curves on their bounds.
#[derive(Clone, Debug, Default)]
pub struct InterCurveCurve {
    curve1: Option<HCurve2d>,
    curve2: Option<HCurve2d>,
    intersector: GInter,
    done: bool,
}

impl InterCurveCurve {
    /// Geom2dAPI_InterCurveCurve(C1, C2, Tol)
    pub fn new(c1: &HCurve2d, c2: &HCurve2d, tol: f64) -> Result<Self> {
        let mut me = InterCurveCurve::default();
        me.init(c1, c2, tol)?;
        Ok(me)
    }
    /// Init(C1, C2, Tol)
    pub fn init(&mut self, c1: &HCurve2d, c2: &HCurve2d, tol: f64) -> Result<()> {
        self.curve1 = Some(c1.clone());
        self.curve2 = Some(c2.clone());
        let ac1 = Geom2dAdaptorCurve::new(c1)?;
        let ac2 = Geom2dAdaptorCurve::new(c2)?;
        let mut g = GInter::new();
        g.perform(&ac1, &ac2, tol, tol)?;
        self.done = g.is_done();
        self.intersector = g;
        Ok(())
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_points(&self) -> i32 {
        if self.done {
            self.intersector.points().len() as i32
        } else {
            0
        }
    }
    /// Point(Index), 1-based.
    pub fn point(&self, index: i32) -> Result<occt_gp::Pnt2d> {
        if index < 1 || index > self.nb_points() {
            return Err(Error::OutOfRange("Geom2dAPI_InterCurveCurve::Point"));
        }
        Ok(*self.intersector.points()[index as usize - 1].value())
    }
    pub fn nb_segments(&self) -> i32 {
        if self.done {
            self.intersector.segments().len() as i32
        } else {
            0
        }
    }
    /// The trimming parameters of Segment(Index): (U1, U2) on the first curve, (V1, V2) on the second.
    pub fn segment_parameters(&self, index: i32) -> Result<(f64, f64, f64, f64)> {
        if index < 1 || index > self.nb_segments() {
            return Err(Error::OutOfRange("Geom2dAPI_InterCurveCurve::Segment"));
        }
        let c1 = self.curve1.as_ref().ok_or(Error::Construction("Geom2dAPI_InterCurveCurve::Segment"))?;
        let mut u1 = c1.first_parameter();
        let mut u2 = c1.last_parameter();
        let (mut v1, mut v2) = match &self.curve2 {
            None => (u1, u2),
            Some(c2) => (c2.first_parameter(), c2.last_parameter()),
        };
        let seg = &self.intersector.segments()[index as usize - 1];
        let opp = seg.is_opposite();
        if seg.has_first_point() {
            let p = seg.first_point()?;
            u1 = p.param_on_first();
            if opp {
                v2 = p.param_on_second();
            } else {
                v1 = p.param_on_second();
            }
        }
        if seg.has_last_point() {
            let p = seg.last_point()?;
            u2 = p.param_on_first();
            if opp {
                v1 = p.param_on_second();
            } else {
                v2 = p.param_on_second();
            }
        }
        Ok((u1, u2, v1, v2))
    }
    /// Segment(Index, Curve1, Curve2): the two curves trimmed to the segment.
    pub fn segment(&self, index: i32) -> Result<(HCurve2d, HCurve2d)> {
        let (u1, u2, v1, v2) = self.segment_parameters(index)?;
        let c1 = self.curve1.clone().ok_or(Error::Construction("Geom2dAPI_InterCurveCurve::Segment"))?;
        let c2 = self.curve2.clone().unwrap_or_else(|| c1.clone());
        let t1 = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(c1, u1, u2, true, true)?));
        let t2 = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(c2, v1, v2, true, true)?));
        Ok((t1, t2))
    }
    /// Intersector(): the underlying Geom2dInt_GInter.
    pub fn intersector(&self) -> &GInter {
        &self.intersector
    }
}
