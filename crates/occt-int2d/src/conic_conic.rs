//! IntCurve_IntConicConic (.hxx/.lxx/.cxx): intersection of two 2D conics. Line/line, line/circle,
//! circle/circle and line/ellipse are closed-form (conic_conic1.rs); the other pairs run the implicit/parametric
//! intersector on (IConicTool of the first, PConic of the second), bounding the parametric domain of a
//! parabola or hyperbola first with IntAna2d.

use crate::error::Result;
use crate::imp_par::ImpParIntersector;
use crate::intres2d::{Domain, Intersection};
use crate::pconic::{IConicTool, PConic};
use occt_gp::{Circ2d, Elips2d};
use std::f64::consts::PI;

/// IntCurve_IntConicConic
#[derive(Clone, Debug, Default)]
pub struct IntConicConic {
    pub(crate) base: Intersection,
    /// `Inter`: the implicit/parametric intersector kept between calls, as in OCCT.
    pub(crate) inter: ImpParIntersector,
}

impl std::ops::Deref for IntConicConic {
    type Target = Intersection;
    fn deref(&self) -> &Intersection {
        &self.base
    }
}

impl std::ops::DerefMut for IntConicConic {
    fn deref_mut(&mut self) -> &mut Intersection {
        &mut self.base
    }
}

/// `D.SetEquivalentParameters(D.FirstParameter(), D.FirstParameter() + 2 pi)` on a copy when D is not closed.
pub(crate) fn closed_copy(d: &Domain) -> Result<Domain> {
    let mut c = *d;
    if !d.is_closed() {
        let f = d.first_parameter()?;
        c.set_equivalent_parameters(f, f + PI + PI)?;
    }
    Ok(c)
}

impl IntConicConic {
    pub fn new() -> Self {
        Self::default()
    }

    /// The tail shared by the ImpPar-based Perform overloads: `Inter.Perform(...)` then `SetValues(Inter)`.
    fn run_imp_par(
        &mut self,
        itool: &IConicTool,
        d1: &Domain,
        pcurve: &PConic,
        d2: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.inter.base.set_reversed_parameters(self.base.reversed_parameters());
        self.inter.perform(itool, d1, pcurve, d2, tol_conf, tol)?;
        self.base.set_values(&self.inter.base);
        Ok(())
    }

    /// Perform(Circ2d, Domain, Elips2d, Domain, TolConf, Tol)
    pub fn perform_circ_elips(
        &mut self,
        c: &Circ2d,
        dc: &Domain,
        e: &Elips2d,
        de: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let itool = IConicTool::from_circ(c);
        let mut pcurve = PConic::from_elips(e);
        pcurve.set_accuracy(20);
        let d1 = closed_copy(dc)?;
        let d2 = closed_copy(de)?;
        self.run_imp_par(&itool, &d1, &pcurve, &d2, tol_conf, tol)
    }

    /// Perform(Elips2d, Domain, Elips2d, Domain, TolConf, Tol)
    pub fn perform_elips_elips(
        &mut self,
        e1: &Elips2d,
        de1: &Domain,
        e2: &Elips2d,
        de2: &Domain,
        tol_conf: f64,
        tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        let itool = IConicTool::from_elips(e1);
        let mut pcurve = PConic::from_elips(e2);
        pcurve.set_accuracy(20);
        let d1 = closed_copy(de1)?;
        let d2 = closed_copy(de2)?;
        self.run_imp_par(&itool, &d1, &pcurve, &d2, tol_conf, tol)
    }
}
