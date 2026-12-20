//! The IntCurve_IntConicConic.cxx pairs with a parabola or a hyperbola: IntAna2d bounds the parametric domain
//! of the parabola / hyperbola (intersections with offset copies, SetBinfBsupFromIntAna2d), then the
//! implicit/parametric intersector runs on that domain.

use crate::conic_conic::{closed_copy, IntConicConic};
use crate::error::Result;
use crate::intres2d::Domain;
use crate::pconic::{IConicTool, PConic};
use occt_gp::{elclib, precision, Circ2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt2d, Vec2d};
use occt_intana::ana2d::{AnaIntersection, Conic};

const PARAM_MAX_ON_PARABOLA: f64 = 100000000.0;
const PARAM_MAX_ON_HYPERBOLA: f64 = 10000.0;
const TOL_EXACT_INTER: f64 = 1.0e-7;

#[inline]
fn bounded_domain(d: &Domain) -> bool {
    d.has_first_point() && d.has_last_point()
}

/// SET_BOUNDED_DOMAIN (with OCCT's comparison of bsup against the *first* parameter kept).
fn set_bounded_domain(
    d: &Domain,
    binf: &mut f64,
    tolinf: &mut f64,
    pntinf: &mut Pnt2d,
    bsup: &mut f64,
    tolsup: &mut f64,
    pntsup: &mut Pnt2d,
) -> Result<bool> {
    if d.has_first_point() && *binf < d.first_parameter()? {
        *pntinf = *d.first_point()?;
        *binf = d.first_parameter()?;
        *tolinf = d.first_tolerance()?;
    }
    if d.has_last_point() && *bsup > d.first_parameter()? {
        *pntsup = *d.last_point()?;
        *bsup = d.last_parameter()?;
        *tolsup = d.last_tolerance()?;
    }
    Ok(*bsup > *binf)
}

/// The curve whose parameter range SetBinfBsupFromIntAna2d widens.
enum Bounded<'a> {
    Parab(&'a Parab2d),
    Hypr(&'a Hypr2d),
}

impl Bounded<'_> {
    fn d1(&self, u: f64) -> (Pnt2d, Vec2d) {
        match self {
            Bounded::Parab(p) => elclib::d1_parab2d(u, p),
            Bounded::Hypr(h) => elclib::d1_hypr2d(u, h),
        }
    }
    fn value(&self, u: f64) -> Pnt2d {
        match self {
            Bounded::Parab(p) => elclib::value_parab2d(u, p),
            Bounded::Hypr(h) => elclib::value_hypr2d(u, h),
        }
    }
}

/// The running bounds of the parametric domain.
struct Bounds {
    binf: f64,
    bsup: f64,
    pntinf: Pnt2d,
    pntsup: Pnt2d,
}

impl Bounds {
    fn new() -> Self {
        Bounds { binf: precision::infinite(), bsup: -precision::infinite(), pntinf: Pnt2d::default(), pntsup: Pnt2d::default() }
    }

    /// SetBinfBsupFromIntAna2d
    fn widen(&mut self, ana: &AnaIntersection, c: &Bounded, maxtol: f64, limite: f64) -> Result<()> {
        if ana.is_done() && !ana.is_empty().map_err(intana_err)? {
            let n = ana.nb_points().map_err(intana_err)?;
            for p in 1..=n {
                let mut param = ana.point(p).map_err(intana_err)?.param_on_first();
                if param.abs() < limite {
                    let (_, v) = c.d1(param);
                    let norme_d1 = v.magnitude();
                    let mut dparam = 100.0 * maxtol / norme_d1;
                    if dparam < 1e-3 {
                        dparam = 1e-3;
                    }
                    param -= dparam;
                    if param < self.binf {
                        self.binf = param;
                        self.pntinf = c.value(param);
                    }
                    param += dparam + dparam;
                    if param > self.bsup {
                        self.bsup = param;
                        self.pntsup = c.value(param);
                    }
                }
            }
        }
        Ok(())
    }
}

fn intana_err(e: occt_intana::Error) -> crate::Error {
    match e {
        occt_intana::Error::NotDone => crate::Error::NotDone,
        occt_intana::Error::Domain => crate::Error::Domain("IntAna2d"),
        occt_intana::Error::OutOfRange => crate::Error::OutOfRange("IntAna2d"),
        occt_intana::Error::Gp(g) => crate::Error::Gp(g),
    }
}

/// (Tol > TolConf ? Tol : TolConf) * 100, at least 1e-6.
fn offset_tol(tol_conf: f64, tol: f64) -> f64 {
    let mut maxtol = if tol > tol_conf { tol } else { tol_conf };
    maxtol *= 100.0;
    if maxtol < 0.000001 {
        maxtol = 0.000001;
    }
    maxtol
}

/// `Offset(maxtol * H.XAxis().Direction())`
fn hypr_offset(h: &Hypr2d, maxtol: f64) -> Vec2d {
    let d = *h.x_axis().direction();
    Vec2d::new(maxtol * d.x(), maxtol * d.y())
}

impl IntConicConic {
    /// The common end of the parabola / hyperbola Performs: clip [binf, bsup] to the parametric domain and run
    /// the intersector.
    #[allow(clippy::too_many_arguments)]
    fn bounded_tail(
        &mut self,
        itool: &IConicTool,
        dimp: &Domain,
        pcurve: &PConic,
        dpar: &Domain,
        b: &mut Bounds,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        if b.binf <= b.bsup {
            if !bounded_domain(dpar) {
                let (mut tolinf, mut tolsup) = (0.0, 0.0);
                if set_bounded_domain(dpar, &mut b.binf, &mut tolinf, &mut b.pntinf, &mut b.bsup, &mut tolsup, &mut b.pntsup)? {
                    let dm = Domain::new(&b.pntinf, b.binf, tolinf, &b.pntsup, b.bsup, tolsup);
                    self.inter.base.set_reversed_parameters(self.base.reversed_parameters());
                    self.inter.perform(itool, dimp, pcurve, &dm, tol_conf, tol)?;
                } else {
                    self.base.done = true;
                    return Ok(());
                }
            } else {
                let (mut ft, mut lt) = (0.0, 0.0);
                if b.binf < dpar.fp() {
                    b.binf = dpar.fp();
                    b.pntinf = *dpar.fpt();
                    ft = dpar.ft();
                    if b.bsup < dpar.fp() {
                        self.base.done = true;
                        return Ok(());
                    }
                }
                if b.bsup > dpar.lp() {
                    b.bsup = dpar.lp();
                    b.pntsup = *dpar.lpt();
                    lt = dpar.lt();
                    if b.binf > dpar.lp() {
                        self.base.done = true;
                        return Ok(());
                    }
                }
                let dm = Domain::new(&b.pntinf, b.binf, ft, &b.pntsup, b.bsup, lt);
                self.inter.base.set_reversed_parameters(self.base.reversed_parameters());
                self.inter.perform(itool, dimp, pcurve, &dm, tol_conf, tol)?;
            }
            self.base.set_values(&self.inter.base);
        } else {
            self.base.done = true;
        }
        Ok(())
    }

    /// Perform(Lin2d, Domain, Parab2d, Domain, TolConf, Tol)
    pub fn perform_lin_parab(
        &mut self,
        l: &Lin2d,
        dl: &Domain,
        p: &Parab2d,
        dp: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let itool = IConicTool::from_lin(l);
        let mut pcurve = PConic::from_parab(p);
        pcurve.set_accuracy(20);
        let rev = self.base.reversed_parameters();
        self.inter.base.set_reversed_parameters(rev);
        let mut b = Bounds::new();
        let mut maxtol = if tol > tol_conf { tol } else { tol_conf };
        if maxtol < 1.0e-7 {
            maxtol = 1.0e-7;
        }
        let mut was_set = false;
        maxtol *= 100.0;
        // OCCT's offset is (maxtol * Dy, maxtol * Dx), not the normal.
        let d = *l.direction();
        let mut offset = Vec2d::new(maxtol * d.y(), maxtol * d.x());
        let lp = l.translated(&offset);
        let ana = AnaIntersection::parab_conic(p, &Conic::from_lin(&lp));
        let bp = Bounded::Parab(p);
        b.widen(&ana, &bp, maxtol, PARAM_MAX_ON_PARABOLA)?;
        offset.reverse();
        let lm = l.translated(&offset);
        let ana = AnaIntersection::parab_conic(p, &Conic::from_lin(&lm));
        b.widen(&ana, &bp, maxtol, PARAM_MAX_ON_PARABOLA)?;
        if b.binf <= b.bsup {
            if !bounded_domain(dp) {
                let (mut tolinf, mut tolsup) = (0.0, 0.0);
                if set_bounded_domain(dp, &mut b.binf, &mut tolinf, &mut b.pntinf, &mut b.bsup, &mut tolsup, &mut b.pntsup)? {
                    let dm = Domain::new(&b.pntinf, b.binf, tolinf, &b.pntsup, b.bsup, tolsup);
                    self.inter.perform(&itool, dl, &pcurve, &dm, tol_conf, tol)?;
                } else {
                    self.base.done = true;
                    return Ok(());
                }
            } else {
                let (mut ft, mut lt) = (0.0, 0.0);
                if b.binf < dp.fp() {
                    b.binf = dp.fp();
                    b.pntinf = *dp.fpt();
                    ft = dp.ft();
                    if b.bsup < dp.fp() {
                        self.base.done = true;
                        return Ok(());
                    }
                }
                if b.bsup > dp.lp() {
                    b.bsup = dp.lp();
                    b.pntsup = *dp.lpt();
                    lt = dp.lt();
                    if b.binf > dp.lp() {
                        self.base.done = true;
                        return Ok(());
                    }
                }
                let dm = Domain::new(&b.pntinf, b.binf, ft, &b.pntsup, b.bsup, lt);
                self.inter.perform(&itool, dl, &pcurve, &dm, TOL_EXACT_INTER, TOL_EXACT_INTER)?;
                self.base.set_values(&self.inter.base);
                was_set = true;
                if self.base.is_done() && self.base.points().is_empty() {
                    self.base.reset_fields();
                    self.inter.perform(&itool, dl, &pcurve, &dm, tol_conf, tol)?;
                    was_set = false;
                }
            }
            if !was_set {
                self.base.set_values(&self.inter.base);
            }
        } else {
            self.base.done = true;
        }
        Ok(())
    }

    /// Perform(Lin2d, Domain, Hypr2d, Domain, TolConf, Tol)
    pub fn perform_lin_hypr(
        &mut self,
        l: &Lin2d,
        dl: &Domain,
        h: &Hypr2d,
        dh: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let itool = IConicTool::from_lin(l);
        let mut pcurve = PConic::from_hypr(h);
        pcurve.set_accuracy(20);
        let mut b = Bounds::new();
        let maxtol = offset_tol(tol_conf, tol);
        let mut offset = hypr_offset(h, maxtol);
        let bh = Bounded::Hypr(h);
        let ana = AnaIntersection::hypr_conic(&h.translated(&offset), &Conic::from_lin(l));
        b.widen(&ana, &bh, maxtol, PARAM_MAX_ON_HYPERBOLA)?;
        offset.reverse();
        let ana = AnaIntersection::hypr_conic(&h.translated(&offset), &Conic::from_lin(l));
        b.widen(&ana, &bh, maxtol, PARAM_MAX_ON_HYPERBOLA)?;
        self.bounded_tail(&itool, dl, &pcurve, dh, &mut b, tol_conf, tol)
    }

    /// Perform(Circ2d, Domain, Parab2d, Domain, TolConf, Tol)
    pub fn perform_circ_parab(
        &mut self,
        c: &Circ2d,
        dc: &Domain,
        p: &Parab2d,
        dp: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let itool = IConicTool::from_circ(c);
        let mut pcurve = PConic::from_parab(p);
        pcurve.set_accuracy(20);
        let d = closed_copy(dc)?;
        let mut b = Bounds::new();
        let maxtol = c.radius() / 10.0;
        let mut cp = *c;
        cp.set_radius(c.radius() + maxtol)?;
        let bp = Bounded::Parab(p);
        let ana = AnaIntersection::parab_conic(p, &Conic::from_circ(&cp));
        b.widen(&ana, &bp, maxtol, PARAM_MAX_ON_PARABOLA)?;
        if c.radius() > maxtol {
            cp.set_radius(c.radius() - maxtol)?;
            let ana = AnaIntersection::parab_conic(p, &Conic::from_circ(&cp));
            b.widen(&ana, &bp, maxtol, PARAM_MAX_ON_PARABOLA)?;
        }
        self.bounded_tail(&itool, &d, &pcurve, dp, &mut b, tol_conf, tol)
    }

    /// Perform(Circ2d, Domain, Hypr2d, Domain, TolConf, Tol)
    pub fn perform_circ_hypr(
        &mut self,
        c: &Circ2d,
        dc: &Domain,
        h: &Hypr2d,
        dh: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let itool = IConicTool::from_circ(c);
        let mut pcurve = PConic::from_hypr(h);
        pcurve.set_accuracy(20);
        let d = closed_copy(dc)?;
        let mut b = Bounds::new();
        let maxtol = c.radius() / 10.0;
        let mut offset = hypr_offset(h, maxtol);
        let bh = Bounded::Hypr(h);
        let ana = AnaIntersection::hypr_conic(&h.translated(&offset), &Conic::from_circ(c));
        b.widen(&ana, &bh, maxtol, PARAM_MAX_ON_HYPERBOLA)?;
        offset.reverse();
        let ana = AnaIntersection::hypr_conic(&h.translated(&offset), &Conic::from_circ(c));
        b.widen(&ana, &bh, maxtol, PARAM_MAX_ON_HYPERBOLA)?;
        self.bounded_tail(&itool, &d, &pcurve, dh, &mut b, tol_conf, tol)
    }

    /// Perform(Parab2d, Domain, Parab2d, Domain, TolConf, Tol)
    pub fn perform_parab_parab(
        &mut self,
        p1: &Parab2d,
        dp1: &Domain,
        p2: &Parab2d,
        dp2: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let itool = IConicTool::from_parab(p1);
        let mut pcurve = PConic::from_parab(p2);
        pcurve.set_accuracy(20);
        let mut b = Bounds::new();
        let maxtol = offset_tol(tol_conf, tol);
        let d = *p2.mirror_axis().direction();
        let mut offset = Vec2d::new(maxtol * d.x(), maxtol * d.y());
        let bp = Bounded::Parab(p2);
        let ana = AnaIntersection::parab_conic(&p2.translated(&offset), &Conic::from_parab(p1));
        b.widen(&ana, &bp, maxtol, PARAM_MAX_ON_PARABOLA)?;
        offset.reverse();
        let ana = AnaIntersection::parab_conic(&p2.translated(&offset), &Conic::from_parab(p1));
        b.widen(&ana, &bp, maxtol, PARAM_MAX_ON_PARABOLA)?;
        self.bounded_tail(&itool, dp1, &pcurve, dp2, &mut b, tol_conf, tol)
    }

    /// Perform(Elips2d, Domain, Parab2d, Domain, TolConf, Tol)
    pub fn perform_elips_parab(
        &mut self,
        e: &Elips2d,
        de: &Domain,
        p: &Parab2d,
        dp: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let itool = IConicTool::from_elips(e);
        let mut pcurve = PConic::from_parab(p);
        pcurve.set_accuracy(20);
        let d = closed_copy(de)?;
        let mut b = Bounds::new();
        let maxtol = e.minor_radius() / 10.0;
        let mut ep = *e;
        ep.set_major_radius(e.major_radius() + maxtol)?;
        ep.set_minor_radius(e.minor_radius() + maxtol)?;
        let bp = Bounded::Parab(p);
        let ana = AnaIntersection::parab_conic(p, &Conic::from_elips(&ep));
        b.widen(&ana, &bp, maxtol, PARAM_MAX_ON_PARABOLA)?;
        if e.minor_radius() > maxtol {
            ep.set_minor_radius(e.minor_radius() - maxtol)?;
            ep.set_major_radius(e.major_radius() - maxtol)?;
            let ana = AnaIntersection::parab_conic(p, &Conic::from_elips(&ep));
            b.widen(&ana, &bp, maxtol, PARAM_MAX_ON_PARABOLA)?;
        }
        self.bounded_tail(&itool, &d, &pcurve, dp, &mut b, tol_conf, tol)
    }

    /// Perform(Parab2d, Domain, Hypr2d, Domain, TolConf, Tol): the hyperbola keeps PConic's default accuracy (50).
    pub fn perform_parab_hypr(
        &mut self,
        p: &Parab2d,
        dp: &Domain,
        h: &Hypr2d,
        dh: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let itool = IConicTool::from_parab(p);
        let pcurve = PConic::from_hypr(h);
        let mut b = Bounds::new();
        let maxtol = offset_tol(tol_conf, tol);
        let mut offset = hypr_offset(h, maxtol);
        let bh = Bounded::Hypr(h);
        let ana = AnaIntersection::hypr_conic(&h.translated(&offset), &Conic::from_parab(p));
        b.widen(&ana, &bh, maxtol, PARAM_MAX_ON_HYPERBOLA)?;
        offset.reverse();
        let ana = AnaIntersection::hypr_conic(&h.translated(&offset), &Conic::from_parab(p));
        b.widen(&ana, &bh, maxtol, PARAM_MAX_ON_HYPERBOLA)?;
        self.bounded_tail(&itool, dp, &pcurve, dh, &mut b, tol_conf, tol)
    }

    /// Perform(Elips2d, Domain, Hypr2d, Domain, TolConf, Tol)
    pub fn perform_elips_hypr(
        &mut self,
        e: &Elips2d,
        de: &Domain,
        h: &Hypr2d,
        dh: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let itool = IConicTool::from_elips(e);
        let mut pcurve = PConic::from_hypr(h);
        pcurve.set_accuracy(20);
        let d = closed_copy(de)?;
        let mut b = Bounds::new();
        let maxtol = e.minor_radius() / 10.0;
        let mut offset = hypr_offset(h, maxtol);
        let bh = Bounded::Hypr(h);
        let ana = AnaIntersection::hypr_conic(&h.translated(&offset), &Conic::from_elips(e));
        b.widen(&ana, &bh, maxtol, PARAM_MAX_ON_HYPERBOLA)?;
        offset.reverse();
        let ana = AnaIntersection::hypr_conic(&h.translated(&offset), &Conic::from_elips(e));
        b.widen(&ana, &bh, maxtol, PARAM_MAX_ON_HYPERBOLA)?;
        self.bounded_tail(&itool, &d, &pcurve, dh, &mut b, tol_conf, tol)
    }

    /// Perform(Hypr2d, Domain, Hypr2d, Domain, TolConf, Tol)
    pub fn perform_hypr_hypr(
        &mut self,
        h1: &Hypr2d,
        dh1: &Domain,
        h2: &Hypr2d,
        dh2: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let itool = IConicTool::from_hypr(h1);
        let mut pcurve = PConic::from_hypr(h2);
        pcurve.set_accuracy(20);
        let mut b = Bounds::new();
        let maxtol = offset_tol(tol_conf, tol);
        let mut offset = hypr_offset(h2, maxtol);
        let bh = Bounded::Hypr(h2);
        let ana = AnaIntersection::hypr_conic(&h2.translated(&offset), &Conic::from_hypr(h1));
        b.widen(&ana, &bh, maxtol, PARAM_MAX_ON_HYPERBOLA)?;
        offset.reverse();
        let ana = AnaIntersection::hypr_conic(&h2.translated(&offset), &Conic::from_hypr(h1));
        b.widen(&ana, &bh, maxtol, PARAM_MAX_ON_HYPERBOLA)?;
        self.bounded_tail(&itool, dh1, &pcurve, dh2, &mut b, tol_conf, tol)
    }
}
