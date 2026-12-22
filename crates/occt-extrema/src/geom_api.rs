//! GeomAPI_ProjectPointOnCurve (ModelingAlgorithms/TKGeomAlgo/GeomAPI): the orthogonal projections of a point on a
//! curve, through Extrema_ExtPC on a GeomAdaptor_Curve, keeping the nearest one.
//!
//! The results are copied out of the extrema (OCCT keeps the Extrema_ExtPC inside; `Extrema()` is not offered).

use occt_geom::{Curve, GeomAdaptorCurve, HCurve};
use occt_gp::{elclib, precision, Pnt};

use crate::ext_pc::ExtPC;
use crate::ext_pelc::ExtPElC;
use crate::{Error, POnCurv, Result};

/// GeomAPI_ProjectPointOnCurve
#[derive(Clone, Debug, Default)]
pub struct ProjectPointOnCurve {
    done: bool,
    index: usize,
    sq_dist: Vec<f64>,
    points: Vec<POnCurv>,
}

impl ProjectPointOnCurve {
    /// GeomAPI_ProjectPointOnCurve(P, Curve) = Init(P, Curve)
    pub fn new(p: &Pnt, curve: &HCurve) -> Result<Self> {
        if let Some(res) = Self::try_fast_elementary(p, curve, None)? {
            return Ok(res);
        }
        let c = GeomAdaptorCurve::new(curve)?;
        Self::run(p, &c)
    }

    /// GeomAPI_ProjectPointOnCurve(P, Curve, Umin, Usup) = Init(P, Curve, Umin, Usup)
    pub fn with_range(p: &Pnt, curve: &HCurve, umin: f64, usup: f64) -> Result<Self> {
        if umin <= usup + precision::confusion() {
            if let Some(res) = Self::try_fast_elementary(p, curve, Some((umin, usup)))? {
                return Ok(res);
            }
        }
        let c = GeomAdaptorCurve::with_bounds(curve, umin, usup)?;
        Self::run(p, &c)
    }

    /// Direct `ExtPElC` path for `Line` and `Circle` (0-ULP identical to `ExtPC::perform`,
    /// avoiding `GeomAdaptorCurve` and `ExtPC` setup).
    fn try_fast_elementary(
        p: &Pnt,
        curve: &HCurve,
        bounds: Option<(f64, f64)>,
    ) -> Result<Option<Self>> {
        let t3d = precision::confusion();
        match &**curve {
            Curve::Line(l) => {
                let (uinf, usup) = bounds.unwrap_or((-precision::infinite(), precision::infinite()));
                let lin = l.lin();
                let mut ext = ExtPElC::new();
                ext.perform_lin(p, &lin, t3d, uinf, usup);
                let mut r = ProjectPointOnCurve::default();
                if ext.is_done() {
                    let tolu = t3d;
                    let mut dist2_min = f64::MAX;
                    for i in 1..=ext.nb_ext()? {
                        let pc = ext.point(i)?;
                        let u = pc.parameter();
                        if u >= uinf - tolu && u <= usup + tolu {
                            let d = ext.square_distance(i)?;
                            r.sq_dist.push(d);
                            r.points.push(pc);
                            if r.index == 0 || d < dist2_min {
                                dist2_min = d;
                                r.index = r.sq_dist.len();
                            }
                        }
                    }
                    r.done = !r.sq_dist.is_empty();
                }
                Ok(Some(r))
            }
            Curve::Circle(c) => {
                let (uinf, usup) = bounds.unwrap_or((0.0, std::f64::consts::TAU));
                let circ = c.circ();
                let mut ext = ExtPElC::new();
                ext.perform_circ(p, &circ, t3d, uinf, usup)?;
                let mut r = ProjectPointOnCurve::default();
                if ext.is_done() {
                    let tolu = t3d / circ.radius().max(t3d);
                    let mut dist2_min = f64::MAX;
                    for i in 1..=ext.nb_ext()? {
                        let pc0 = ext.point(i)?;
                        let u = elclib::in_period(pc0.parameter(), uinf, uinf + std::f64::consts::TAU);
                        if u >= uinf - tolu && u <= usup + tolu {
                            let d = ext.square_distance(i)?;
                            r.sq_dist.push(d);
                            r.points.push(POnCurv::new(u, pc0.value()));
                            if r.index == 0 || d < dist2_min {
                                dist2_min = d;
                                r.index = r.sq_dist.len();
                            }
                        }
                    }
                    r.done = !r.sq_dist.is_empty();
                }
                Ok(Some(r))
            }
            _ => Ok(None),
        }
    }

    fn run(p: &Pnt, c: &GeomAdaptorCurve) -> Result<Self> {
        // myExtPC.Initialize(myC, First, Last) with the default TolF of the default constructor (1e-10).
        let mut ext = ExtPC::initialized(c, c.first_parameter(), c.last_parameter(), 1.0e-10)?;
        ext.perform(p)?;
        let mut r = ProjectPointOnCurve { done: ext.is_done() && ext.nb_ext()? > 0, ..Default::default() };
        if r.done {
            let n = ext.nb_ext()?;
            let mut dist2_min = ext.square_distance(1)?;
            r.index = 1;
            for i in 1..=n {
                let d = ext.square_distance(i)?;
                r.sq_dist.push(d);
                r.points.push(ext.point(i)?);
                if i >= 2 && d < dist2_min {
                    dist2_min = d;
                    r.index = i as usize;
                }
            }
        }
        Ok(r)
    }

    pub fn nb_points(&self) -> i32 {
        if self.done {
            self.sq_dist.len() as i32
        } else {
            0
        }
    }
    fn check(&self, i: i32) -> Result<usize> {
        if i < 1 || i > self.nb_points() {
            return Err(Error::OutOfRange("GeomAPI_ProjectPointOnCurve"));
        }
        Ok(i as usize - 1)
    }
    pub fn point(&self, i: i32) -> Result<Pnt> {
        Ok(self.points[self.check(i)?].value())
    }
    pub fn parameter(&self, i: i32) -> Result<f64> {
        Ok(self.points[self.check(i)?].parameter())
    }
    pub fn distance(&self, i: i32) -> Result<f64> {
        Ok(self.sq_dist[self.check(i)?].sqrt())
    }
    pub fn nearest_point(&self) -> Result<Pnt> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ProjectPointOnCurve::NearestPoint"));
        }
        Ok(self.points[self.index - 1].value())
    }
    pub fn lower_distance_parameter(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ProjectPointOnCurve::LowerDistanceParameter"));
        }
        Ok(self.points[self.index - 1].parameter())
    }
    pub fn lower_distance(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ProjectPointOnCurve::LowerDistance"));
        }
        Ok(self.sq_dist[self.index - 1].sqrt())
    }
}
