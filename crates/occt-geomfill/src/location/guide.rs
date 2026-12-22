//! Port of OCCT 8.0.2 `GeomFill_LocationGuide.{hxx,cxx}`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use occt_approx2::geomlib::tools::fuse_intervals;
use occt_geom::{CurveType, GeomAdaptorCurve, Shape};
use occt_gp::precision::p_confusion;
use occt_gp::{Mat, Pnt, Pnt2d, Vec2d, Vec3};

use crate::location::LocationLaw;
use crate::trihedron::{GuideTrihedronAC, GuideTrihedronPlan, PipeError, TrihedronLaw};
use crate::{Error, Result};

/// Underlying guide trihedron law (either arc-length equivalence or perpendicular-plane).
pub enum GuideTrihedron {
    Ac(Box<GuideTrihedronAC>),
    Plan(Box<GuideTrihedronPlan>),
}

impl GuideTrihedron {
    fn as_law(&self) -> &dyn TrihedronLaw {
        match self {
            GuideTrihedron::Ac(l) => l.as_ref(),
            GuideTrihedron::Plan(l) => l.as_ref(),
        }
    }

    fn as_law_mut(&mut self) -> &mut dyn TrihedronLaw {
        match self {
            GuideTrihedron::Ac(l) => l.as_mut(),
            GuideTrihedron::Plan(l) => l.as_mut(),
        }
    }

    pub fn guide(&self) -> &GeomAdaptorCurve {
        match self {
            GuideTrihedron::Ac(l) => l.guide(),
            GuideTrihedron::Plan(l) => l.guide(),
        }
    }

    pub fn set_origin(&mut self, orig1: f64, orig2: f64) {
        if let GuideTrihedron::Ac(ref mut l) = self {
            l.origine(orig1, orig2);
        }
    }

    fn current_point_on_guide(&self) -> Option<Pnt> {
        match self {
            GuideTrihedron::Ac(l) => Some(l.current_point_on_guide()),
            GuideTrihedron::Plan(l) => l.current_point_on_guide(),
        }
    }
}

/// Port of `GeomFill_LocationGuide`.
///
/// Computes local frames `(M, V)` along a spine curve using an auxiliary guide curve,
/// either by curvilinear abscissa equivalence (`GuideTrihedronAC`) or by intersecting
/// the plane perpendicular to the spine tangent with the guide (`GuideTrihedronPlan`).
pub struct LocationGuide {
    my_law: GuideTrihedron,
    my_curve: Option<GeomAdaptorCurve>,
    my_trimmed: Option<GeomAdaptorCurve>,
    trans: Mat,
    with_trans: bool,
    scale_contact: bool,
    orig_dist: f64,
    my_status: PipeError,
}

impl LocationGuide {
    /// Construct a `LocationGuide` from an already-configured `GuideTrihedron`.
    pub fn new(trihedron: GuideTrihedron) -> Self {
        Self {
            my_law: trihedron,
            my_curve: None,
            my_trimmed: None,
            trans: Mat::new(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0),
            with_trans: false,
            scale_contact: false,
            orig_dist: 1.0,
            my_status: PipeError::PipeOk,
        }
    }

    /// Construct a `LocationGuide` using curvilinear-abscissa guide correspondence.
    pub fn from_guide_ac(guide: &GeomAdaptorCurve, orig1: f64, orig2: f64) -> Result<Self> {
        let mut tri = GuideTrihedronAC::new(guide)?;
        tri.origine(orig1, orig2);
        Ok(Self::new(GuideTrihedron::Ac(Box::new(tri))))
    }

    /// Construct a `LocationGuide` using perpendicular-plane guide intersection.
    pub fn from_guide_plan(guide: &GeomAdaptorCurve) -> Self {
        Self::new(GuideTrihedron::Plan(Box::new(GuideTrihedronPlan::new(guide))))
    }

    /// Enable or disable proportional cross-section scaling (`TypeOfContact::ContactOnBorder`)
    /// so the section border tracks the distance from the spine to the guide curve.
    pub fn set_scale_contact(&mut self, enable: bool) {
        self.scale_contact = enable;
    }

    pub fn guide(&self) -> &GeomAdaptorCurve {
        self.my_law.guide()
    }

    pub fn trihedron(&self) -> &GuideTrihedron {
        &self.my_law
    }

    pub fn trihedron_mut(&mut self) -> &mut GuideTrihedron {
        &mut self.my_law
    }

    fn apply_scale(m: &mut Mat, scale: f64) {
        if (scale - 1.0).abs() > 1.0e-15 {
            if let (Ok(c1), Ok(c2), Ok(c3)) = (m.column(1), m.column(2), m.column(3)) {
                *m = Mat::from_cols(c1.multiplied(scale), c2.multiplied(scale), c3);
            }
        }
    }

    fn scale_at(&mut self, param: f64, p_spine: &Pnt) -> f64 {
        if !self.scale_contact || self.orig_dist <= 1.0e-12 {
            return 1.0;
        }
        let _ = param;
        if let Some(pg) = self.my_law.current_point_on_guide() {
            let d = p_spine.distance(&pg);
            if d > 1.0e-12 {
                return d / self.orig_dist;
            }
        }
        1.0
    }
}

impl LocationLaw for LocationGuide {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool> {
        self.my_curve = Some(c.clone());
        self.my_trimmed = Some(c.clone());
        let ok = self.my_law.as_law_mut().set_curve(c)?;
        self.my_status = self.my_law.as_law().error_status();
        if ok && self.scale_contact {
            let f = c.first_parameter();
            let p0 = c.d0(f)?;
            if self.my_law.as_law_mut().d0(f)?.is_some() {
                if let Some(pg0) = self.my_law.current_point_on_guide() {
                    let d0 = p0.distance(&pg0);
                    if d0 > 1.0e-12 {
                        self.orig_dist = d0;
                    }
                }
            }
        }
        Ok(ok)
    }

    fn get_curve(&self) -> Option<&GeomAdaptorCurve> {
        self.my_curve.as_ref()
    }

    fn set_trsf(&mut self, transfo: &Mat) {
        self.trans = *transfo;
        let mut aux = Mat::new(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
        aux.subtract(transfo);
        self.with_trans = false;
        for ii in 1..=3 {
            for jj in 1..=3 {
                if aux.value(ii, jj).unwrap_or(0.0).abs() > 1.0e-14 {
                    self.with_trans = true;
                    return;
                }
            }
        }
    }

    fn error_status(&self) -> PipeError {
        let st = self.my_law.as_law().error_status();
        if st != PipeError::PipeOk {
            st
        } else {
            self.my_status
        }
    }

    fn d0(&mut self, param: f64) -> Result<Option<(Mat, Vec3)>> {
        let trimmed = self
            .my_trimmed
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_LocationGuide"))?;
        let p = trimmed.d0(param)?;
        let v = Vec3::from_xyz(p.xyz());
        let Some(t0) = self.my_law.as_law_mut().d0(param)? else {
            self.my_status = self.my_law.as_law().error_status();
            return Ok(None);
        };
        let mut m = Mat::from_cols(t0.normal.xyz(), t0.binormal.xyz(), t0.tangent.xyz());
        if self.scale_contact {
            let s = self.scale_at(param, &p);
            Self::apply_scale(&mut m, s);
        }
        if self.with_trans {
            m.multiply(&self.trans);
        }
        Ok(Some((m, v)))
    }

    fn d1(
        &mut self,
        param: f64,
        _poles2d: &mut [Pnt2d],
        _dpoles2d: &mut [Vec2d],
    ) -> Result<Option<(Mat, Vec3, Mat, Vec3)>> {
        let trimmed = self
            .my_trimmed
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_LocationGuide"))?
            .clone();
        let c1 = trimmed.d1(param)?;
        let v = Vec3::from_xyz(c1.p.xyz());
        let dv = c1.d1;
        let Some(t1) = self.my_law.as_law_mut().d1(param)? else {
            self.my_status = self.my_law.as_law().error_status();
            return Ok(None);
        };
        let mut m = Mat::from_cols(t1.normal.xyz(), t1.binormal.xyz(), t1.tangent.xyz());
        let mut dm = Mat::from_cols(t1.dnormal.xyz(), t1.dbinormal.xyz(), t1.dtangent.xyz());
        if self.scale_contact && self.orig_dist > 1.0e-12 {
            let s = self.scale_at(param, &c1.p);
            let (f, l) = (trimmed.first_parameter(), trimmed.last_parameter());
            let h = ((l - f) * 1.0e-6).max(1.0e-8);
            let u_lo = (param - h).max(f);
            let u_hi = (param + h).min(l);
            let ds = if u_hi > u_lo + 1.0e-12 {
                let p_lo = trimmed.d0(u_lo)?;
                let s_lo = if self.my_law.as_law_mut().d0(u_lo)?.is_some() {
                    self.scale_at(u_lo, &p_lo)
                } else {
                    s
                };
                let p_hi = trimmed.d0(u_hi)?;
                let s_hi = if self.my_law.as_law_mut().d0(u_hi)?.is_some() {
                    self.scale_at(u_hi, &p_hi)
                } else {
                    s
                };
                (s_hi - s_lo) / (u_hi - u_lo)
            } else {
                0.0
            };
            // d(s * N)/du = ds * N + s * dN (same for B; T unscaled).
            let c1_dm = t1.normal.xyz().multiplied(ds) + t1.dnormal.xyz().multiplied(s);
            let c2_dm = t1.binormal.xyz().multiplied(ds) + t1.dbinormal.xyz().multiplied(s);
            dm = Mat::from_cols(c1_dm, c2_dm, t1.dtangent.xyz());
            Self::apply_scale(&mut m, s);
        }
        if self.with_trans {
            m.multiply(&self.trans);
            dm.multiply(&self.trans);
        }
        Ok(Some((m, v, dm, dv)))
    }

    fn d2(
        &mut self,
        _param: f64,
        _poles2d: &mut [Pnt2d],
        _dpoles2d: &mut [Vec2d],
        _d2poles2d: &mut [Vec2d],
    ) -> Result<Option<(Mat, Vec3, Mat, Vec3, Mat, Vec3)>> {
        // Matches OCCT `GeomFill_LocationGuide::D2` which returns Standard_False so
        // `SweepApproximation` uses C1 Hermite approximation with exact D0/D1.
        Ok(None)
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let trimmed = self
            .my_trimmed
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_LocationGuide"))?;
        let nb_sec = trimmed.nb_intervals(s)?;
        let nb_law = self.my_law.as_law().nb_intervals(s)?;
        if nb_sec == 1 {
            return Ok(nb_law);
        }
        if nb_law == 1 {
            return Ok(nb_sec);
        }
        let int_c = trimmed.intervals(s)?;
        let mut int_l = vec![0.0; (nb_law + 1) as usize];
        self.my_law.as_law().intervals(&mut int_l, s)?;
        let inter = fuse_intervals(&int_c, &int_l, p_confusion() * 0.99, false);
        Ok(inter.len() as i32 - 1)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        let trimmed = self
            .my_trimmed
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_LocationGuide"))?;
        let nb_sec = trimmed.nb_intervals(s)?;
        let nb_law = self.my_law.as_law().nb_intervals(s)?;
        if nb_sec == 1 {
            self.my_law.as_law().intervals(t, s)?;
            return Ok(());
        }
        if nb_law == 1 {
            let int_c = trimmed.intervals(s)?;
            t[..int_c.len()].copy_from_slice(&int_c);
            return Ok(());
        }
        let int_c = trimmed.intervals(s)?;
        let mut int_l = vec![0.0; (nb_law + 1) as usize];
        self.my_law.as_law().intervals(&mut int_l, s)?;
        let inter = fuse_intervals(&int_c, &int_l, p_confusion() * 0.99, false);
        t[..inter.len()].copy_from_slice(&inter);
        Ok(())
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        self.my_law.as_law_mut().set_interval(first, last)?;
        let c = self
            .my_curve
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_LocationGuide"))?;
        self.my_trimmed = Some(c.trim(first, last, 0.0)?);
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        match self.my_trimmed {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_domain(&self) -> (f64, f64) {
        match self.my_curve {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_maximal_norm(&self) -> f64 {
        1.0
    }

    fn get_average_law(&mut self) -> Result<(Mat, Vec3)> {
        let avg = self.my_law.as_law_mut().get_average_law()?;
        let am = Mat::from_cols(avg.tangent.xyz(), avg.normal.xyz(), avg.binormal.xyz());
        let trimmed = self
            .my_trimmed
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_LocationGuide"))?;
        let mut av = Vec3::default();
        let f = trimmed.first_parameter();
        let l = trimmed.last_parameter();
        let delta = (l - f) / 10.0;
        let mut u = f;
        for _ in 0..=10 {
            av += Vec3::from_xyz(trimmed.d0(u)?.xyz());
            u += delta;
        }
        av.divide(11.0);
        Ok((am, av))
    }

    fn is_translation(&self) -> (bool, f64) {
        if self.scale_contact {
            return (false, 0.0);
        }
        let Some(ref c) = self.my_curve else {
            return (false, 0.0);
        };
        if c.get_type() == CurveType::Line && self.my_law.as_law().is_constant() {
            (true, 0.0)
        } else {
            (false, 0.0)
        }
    }

    fn is_rotation(&self) -> (bool, f64) {
        (false, 0.0)
    }

    fn rotation_centre(&self) -> Result<Pnt> {
        let c = self
            .my_curve
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_LocationGuide"))?;
        Ok(*c.circle()?.location())
    }
}
