//! The Extrema_ExtPC of IsRLineGood: point/conic extrema on a GeomAdaptor_Curve over Geom_Ellipse,
//! Geom_Parabola or Geom_Hyperbola, on the curve's whole parameter range.

use crate::intpatch::gline::GLine;
use crate::intpatch::line::IType;
use crate::Result;
use occt_extrema::ExtPC;
use occt_geom::{Curve, Ellipse, GeomAdaptorCurve, GeomCurve, HCurve, Hyperbola, Parabola};
use std::sync::Arc;
use occt_gp::Pnt;

pub(super) struct ConicExtPC {
    curve: GeomAdaptorCurve,
    uinf: f64,
    usup: f64,
}

impl ConicExtPC {
    /// None for a line or a circle (OCCT then leaves the extrema unused).
    pub(super) fn for_gline(g: &GLine) -> Result<Option<ConicExtPC>> {
        let hc: HCurve = Arc::new(match g.arc_type() {
            IType::Ellipse => Curve::Ellipse(Ellipse::from_elips(&g.ellipse()?)),
            IType::Parabola => Curve::Parabola(Parabola::from_parab(&g.parabola()?)),
            IType::Hyperbola => Curve::Hyperbola(Hyperbola::from_hypr(&g.hyperbola()?)),
            _ => return Ok(None),
        });
        let (uinf, usup) = (hc.first_parameter(), hc.last_parameter());
        let mut curve = GeomAdaptorCurve::new(&hc)?;
        curve.load_with_bounds(&hc, uinf, usup)?;
        Ok(Some(ConicExtPC { curve, uinf, usup }))
    }

    /// Perform(P): the squared distances of the extrema; empty when not done or none.
    pub(super) fn perform(&mut self, p: &Pnt) -> Result<Vec<f64>> {
        let mut e = ExtPC::initialized(&self.curve, self.uinf, self.usup, 1.0e-10).map_err(ext)?;
        e.perform(p).map_err(ext)?;
        if !e.is_done() {
            return Ok(Vec::new());
        }
        let n = e.nb_ext().map_err(ext)?;
        (1..=n).map(|i| e.square_distance(i)).collect::<std::result::Result<Vec<_>, _>>().map_err(ext)
    }
}

/// Extrema errors (none expected on conics) as a bare failure: occt-intss has no Extrema variant.
fn ext(_e: occt_extrema::Error) -> crate::Error {
    crate::Error::Failure("Extrema_ExtPC")
}
