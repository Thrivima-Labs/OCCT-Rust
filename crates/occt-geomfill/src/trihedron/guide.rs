//! Port of `GeomFill_GuideTrihedronAC.cxx` and `GeomFill_GuideTrihedronPlan.cxx`.

use occt_approx2::geomlib::tools::fuse_intervals;
use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_extrema2::curve::AdCurve;
use occt_extrema2::int_cs::HInter;
use occt_geom::{CurveType, GeomAdaptorCurve, HSurface, Plane, Shape, Surface};
use occt_gp::elclib::in_period;
use occt_gp::precision::p_confusion;
use occt_gp::{Ax3, Pnt, Pnt2d, Vec3};
use occt_math::roots1d::FunctionRoot;
use occt_projapprox::curvlin::CurvlinFunc;
use std::sync::Arc;

use crate::trihedron::frenet::Frenet;
use crate::trihedron::{PipeError, PlanFunc, TrihedronD0, TrihedronD1, TrihedronD2, TrihedronLaw};
use crate::{Error, Result};

// ---------------------------------------------------------------------------
// GeomFill_GuideTrihedronAC
// ---------------------------------------------------------------------------

/// Port of `GeomFill_GuideTrihedronAC`.
pub struct GuideTrihedronAC {
    my_guide: GeomAdaptorCurve,
    my_trim_g: GeomAdaptorCurve,
    my_guide_ac: CurvlinFunc,
    my_curve: Option<GeomAdaptorCurve>,
    my_trimmed: Option<GeomAdaptorCurve>,
    my_curve_ac: Option<CurvlinFunc>,
    l_guide: f64,
    l: f64,
    u_tol: f64,
    orig1: f64,
    orig2: f64,
    cur_point_on_guide: Pnt,
}

impl GuideTrihedronAC {
    pub fn new(guide: &GeomAdaptorCurve) -> Result<Self> {
        let ca = CurveAdaptor::Geom(guide.clone());
        let guide_ac = CurvlinFunc::from_curve3d(&ca, 1.0e-7)?;
        let l_guide = guide_ac.get_length();
        Ok(Self {
            my_guide: guide.clone(),
            my_trim_g: guide.clone(),
            my_guide_ac: guide_ac,
            my_curve: None,
            my_trimmed: None,
            my_curve_ac: None,
            l_guide,
            l: 0.0,
            u_tol: p_confusion(),
            orig1: 0.0,
            orig2: 1.0,
            cur_point_on_guide: Pnt::new(0.0, 0.0, 0.0),
        })
    }

    pub fn guide(&self) -> &GeomAdaptorCurve {
        &self.my_guide
    }

    pub fn origine(&mut self, or_acr1: f64, or_acr2: f64) {
        self.orig1 = or_acr1;
        self.orig2 = or_acr2;
    }

    pub fn current_point_on_guide(&self) -> Pnt {
        self.cur_point_on_guide
    }
}

impl TrihedronLaw for GuideTrihedronAC {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool> {
        self.my_curve = Some(c.clone());
        self.my_trimmed = Some(c.clone());
        let ca = CurveAdaptor::Geom(c.clone());
        let ac = CurvlinFunc::from_curve3d(&ca, 1.0e-7)?;
        self.l = ac.get_length();
        self.my_curve_ac = Some(ac);
        Ok(true)
    }

    fn copy_box(&self) -> Result<Box<dyn TrihedronLaw>> {
        let mut copy = GuideTrihedronAC::new(&self.my_guide)?;
        if let Some(ref c) = self.my_curve {
            copy.set_curve(c)?;
        }
        copy.origine(self.orig1, self.orig2);
        Ok(Box::new(copy))
    }

    fn d0(&mut self, param: f64) -> Result<Option<TrihedronD0>> {
        let curve_ac = self.my_curve_ac.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
        let s = curve_ac.get_s_parameter(param)?;
        let orig_g = self.orig1 + s * (self.orig2 - self.orig1);
        let tg = self.my_guide_ac.get_u_parameter(&self.my_guide, orig_g, 1)?;
        let r = trimmed.d1(param)?;
        let pg = self.my_trim_g.d0(tg)?;
        self.cur_point_on_guide = pg;
        let n = Vec3::from_points(&r.p, &pg);
        let normal = n.normalized()?;
        let b = r.d1.crossed(&normal);
        let binormal = b.divided(b.magnitude());
        let tangent = normal.crossed(&binormal).normalized()?;
        Ok(Some(TrihedronD0 { tangent, normal, binormal }))
    }

    fn d1(&mut self, param: f64) -> Result<Option<TrihedronD1>> {
        let curve_ac = self.my_curve_ac.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
        let s = curve_ac.get_s_parameter(param)?;
        let orig_g = self.orig1 + s * (self.orig2 - self.orig1);
        let t_g = self.my_guide_ac.get_u_parameter(&self.my_guide, orig_g, 1)?;
        let rc = trimmed.d2(param)?;
        let rg = self.my_trim_g.d1(t_g)?;
        self.cur_point_on_guide = rg.p;
        let mut n = Vec3::from_points(&rc.p, &rg.p);
        let mut norm = n.magnitude();
        if norm < 1.0e-12 {
            norm = 1.0;
        }
        n.divide(norm);
        let dtg = (self.orig2 - self.orig1) * (rc.d1.magnitude() / rg.d1.magnitude()) * (self.l_guide / self.l);
        let dn = rg.d1.multiplied(dtg).subtracted(&rc.d1).divided(norm);

        let normal = n;
        let mut b = rc.d1.crossed(&normal);
        let norm_b = b.magnitude();
        b.divide(norm_b);
        let binormal = b;
        let tangent = normal.crossed(&binormal).normalized()?;
        let dnormal = n.multiplied(-n.dot(&dn)).added(&dn);
        let b_prim = rc.d2.crossed(&normal).added(&rc.d1.crossed(&dnormal));
        let dbinormal = b.multiplied(-b.dot(&b_prim)).added(&b_prim).divided(norm_b);
        let dtangent = normal.crossed(&dbinormal).added(&dnormal.crossed(&binormal));
        Ok(Some(TrihedronD1 { tangent, dtangent, normal, dnormal, binormal, dbinormal }))
    }

    fn d2(&mut self, param: f64) -> Result<Option<TrihedronD2>> {
        let curve_ac = self.my_curve_ac.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
        let s = curve_ac.get_s_parameter(param)?;
        let orig_g = self.orig1 + s * (self.orig2 - self.orig1);
        let t_g = self.my_guide_ac.get_u_parameter(&self.my_guide, orig_g, 1)?;
        let rc = trimmed.d3(param)?;
        let rg = self.my_trim_g.d2(t_g)?;
        self.cur_point_on_guide = rg.p;
        let (to, dto, d2to) = (rc.d1, rc.d2, rc.d3);
        let (tg, dtg) = (rg.d1, rg.d2);

        let nto = to.magnitude();
        let n2to = to.square_magnitude();
        let ntg = tg.magnitude();
        let n2tp = tg.square_magnitude();
        let ratio = self.l_guide / self.l;
        let dtg_dt = (self.orig2 - self.orig1) * (nto / ntg) * ratio;
        let mut n = Vec3::from_points(&rc.p, &rg.p);
        let norm = n.magnitude();
        let mut dn = Vec3::default();
        dn.set_linear_form_a2(dtg_dt, &tg, -1.0, &to);
        let d2tp_dt2 = (self.orig2 - self.orig1)
            * ratio
            * (dto.dot(&to) / (nto * ntg)
                - tg.multiplied(n2to).dot(&dtg) * ratio / (n2tp * n2tp));
        let mut d2n = Vec3::default();
        d2n.set_linear_form_a2_v3(dtg_dt * dtg_dt, &dtg, d2tp_dt2, &tg, &dto.reversed());
        if norm > 1.0e-9 {
            n.divide(norm);
            dn.divide(norm);
            d2n.divide(norm);
        }
        let normal = n;
        let mut tn = to.crossed(&normal);
        let norma = tn.magnitude();
        if norma > 1.0e-9 {
            tn.divide(norma);
        }
        let binormal = tn;
        let tangent = normal.crossed(&binormal);
        let ndn = n.dot(&dn);
        let mut dnormal = Vec3::default();
        dnormal.set_linear_form_a1_v2(-ndn, &n, &dn);
        let mut dtn = Vec3::default();
        dtn.set_linear_form(&dto.crossed(&normal), &to.crossed(&dnormal));
        dtn.divide(norma);
        let tndtn = tn.dot(&dtn);
        let mut dbinormal = Vec3::default();
        dbinormal.set_linear_form_a1_v2(-tndtn, &tn, &dtn);
        let mut dtangent = Vec3::default();
        dtangent.set_linear_form(&normal.crossed(&dbinormal), &dnormal.crossed(&binormal));

        let tn2 = tn.square_magnitude();
        let mut d2normal = Vec3::default();
        d2normal.set_linear_form_a2_v3(
            -2.0 * ndn,
            &dn,
            3.0 * ndn * ndn - (dn.square_magnitude() + n.dot(&d2n)),
            &n,
            &d2n,
        );
        let mut d2tn = Vec3::default();
        d2tn.set_linear_form_a2_v3(
            1.0,
            &d2to.crossed(&normal),
            2.0,
            &dto.crossed(&dnormal),
            &to.crossed(&d2normal),
        );
        d2tn.divide(norma);
        let mut d2binormal = Vec3::default();
        d2binormal.set_linear_form_a2_v3(
            -2.0 * tndtn,
            &dtn,
            3.0 * tndtn * tndtn - (tn2 + tn.dot(&d2tn)),
            &tn,
            &d2tn,
        );
        let mut d2tangent = Vec3::default();
        d2tangent.set_linear_form_a2_v3(
            1.0,
            &d2normal.crossed(&binormal),
            2.0,
            &dnormal.crossed(&dbinormal),
            &normal.crossed(&d2binormal),
        );
        Ok(Some(TrihedronD2 {
            tangent,
            dtangent,
            d2tangent,
            normal,
            dnormal,
            d2normal,
            binormal,
            dbinormal,
            d2binormal,
        }))
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let curve_ac = self.my_curve_ac.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
        let disc_c = curve_ac.intervals(s)?;
        let disc_g = self.my_guide_ac.intervals(s)?;
        let seq = fuse_intervals(&disc_c, &disc_g, p_confusion(), false);
        Ok(seq.len() as i32 - 1)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        let curve_ac = self.my_curve_ac.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
        let my_curve = self.my_curve.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
        let disc_c = curve_ac.intervals(s)?;
        let disc_g = self.my_guide_ac.intervals(s)?;
        let seq = fuse_intervals(&disc_c, &disc_g, p_confusion(), false);
        for (i, &sv) in seq.iter().enumerate() {
            t[i] = curve_ac.get_u_parameter(my_curve, sv, 1)?;
        }
        Ok(())
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        let my_curve = self.my_curve.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
        let curve_ac = self.my_curve_ac.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
        self.my_trimmed = Some(my_curve.trim(first, last, self.u_tol)?);
        let sf = curve_ac.get_s_parameter(first)?;
        let sl = curve_ac.get_s_parameter(last)?;
        let uf = self.my_guide_ac.get_u_parameter(&self.my_guide, self.orig1 + sf * (self.orig2 - self.orig1), 1)?;
        let ul = self.my_guide_ac.get_u_parameter(&self.my_guide, self.orig1 + sl * (self.orig2 - self.orig1), 1)?;
        self.my_trim_g = self.my_guide.trim(uf, ul, self.u_tol)?;
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        match self.my_trimmed {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_average_law(&mut self) -> Result<TrihedronD0> {
        let (f, l) = {
            let c = self.my_curve.as_ref().ok_or(Error::NullObject("GuideTrihedronAC"))?;
            (c.first_parameter(), c.last_parameter())
        };
        let delta = (l - f) / 20.001;
        let mut at = Vec3::new(0.0, 0.0, 0.0);
        let mut an = Vec3::new(0.0, 0.0, 0.0);
        let mut ab = Vec3::new(0.0, 0.0, 0.0);
        for ii in 0..20 {
            if let Some(d0) = self.d0(f + ii as f64 * delta)? {
                at += d0.tangent;
                an += d0.normal;
                ab += d0.binormal;
            }
        }
        at.divide(20.0);
        an.divide(20.0);
        ab.divide(20.0);
        Ok(TrihedronD0 { tangent: at, normal: an, binormal: ab })
    }
}

// ---------------------------------------------------------------------------
// GeomFill_GuideTrihedronPlan
// ---------------------------------------------------------------------------

fn in_good_period(prec: f64, period: f64, current: &mut f64) {
    let diff = *current - prec;
    let nb = (diff / period).trunc() as i32;
    *current -= nb as f64 * period;
    let diff = *current - prec;
    if diff > period / 2.0 {
        *current -= period;
    } else if diff < -period / 2.0 {
        *current += period;
    }
}

/// Port of `GeomFill_GuideTrihedronPlan`.
#[derive(Clone, Debug)]
pub struct GuideTrihedronPlan {
    my_guide: GeomAdaptorCurve,
    my_trim_g: GeomAdaptorCurve,
    my_curve: Option<GeomAdaptorCurve>,
    my_trimmed: Option<GeomAdaptorCurve>,
    my_nb_pts: usize,
    pole: Vec<Pnt2d>,
    frenet: Frenet,
    x_val: f64,
    x_tol: f64,
    inf: f64,
    sup: f64,
    cur_point_on_guide: Option<Pnt>,
    my_status: PipeError,
}

impl GuideTrihedronPlan {
    pub fn new(guide: &GeomAdaptorCurve) -> Self {
        let x_tol = guide.resolution(1.0e-6);
        Self {
            my_guide: guide.clone(),
            my_trim_g: guide.clone(),
            my_curve: None,
            my_trimmed: None,
            my_nb_pts: 20,
            pole: vec![Pnt2d::new(0.0, 0.0); 20],
            frenet: Frenet::new(),
            x_val: 0.0,
            x_tol,
            inf: 0.0,
            sup: 0.0,
            cur_point_on_guide: None,
            my_status: PipeError::PipeOk,
        }
    }

    pub fn guide(&self) -> &GeomAdaptorCurve {
        &self.my_guide
    }

    pub fn current_point_on_guide(&self) -> Option<Pnt> {
        self.cur_point_on_guide
    }

    fn init(&mut self) -> Result<()> {
        self.my_status = PipeError::PipeOk;
        let my_curve = self.my_curve.as_ref().ok_or(Error::NullObject("GuideTrihedronPlan"))?.clone();
        let f = my_curve.first_parameter();
        let l = my_curve.last_parameter();
        self.frenet.set_curve(&my_curve)?;
        let gf = self.my_guide.first_parameter();
        let gl = self.my_guide.last_parameter();
        let mut delta_g = (gl - gf) / 2.0;
        self.inf = gf - delta_g;
        self.sup = gl + delta_g;
        if !self.my_guide.is_periodic()? {
            self.my_trim_g = self.my_guide.trim(gf - delta_g / 100.0, gl + delta_g / 100.0, delta_g * 1.0e-7)?;
        } else {
            self.my_trim_g = self.my_guide.clone();
        }
        delta_g /= 3.0;
        let mut w = 0.0f64;
        for ii in 1..=self.my_nb_pts {
            let t = ((self.my_nb_pts - ii) as f64 * f + (ii - 1) as f64 * l) / (self.my_nb_pts - 1) as f64;
            let p = my_curve.d0(t)?;
            let d0 = self.frenet.d0(t)?.ok_or(Error::Failure("GuideTrihedronPlan: Frenet D0"))?;
            let pln = Plane::new(Ax3::from_ax2(&occt_gp::Ax2::from_pnt_dir(p, occt_gp::Dir::from_vec(d0.tangent)?)));
            let hs: HSurface = Arc::new(Surface::Plane(pln));
            let sa = SurfaceAdaptor::Geom(occt_geom::GeomAdaptorSurface::new(&hs)?);
            let ad_g = AdCurve::new(CurveAdaptor::Geom(self.my_trim_g.clone()))?;
            let inter = HInter::perform(&ad_g, &sa)?;
            if inter.points.is_empty() {
                w = if (gl - w).abs() > (gf - w).abs() { gf } else { gl };
                self.my_status = PipeError::PlaneNotIntersectGuide;
            } else {
                let mut best = &inter.points[0];
                let mut dmin = p.distance(&best.p);
                for pt in &inter.points[1..] {
                    let d = p.distance(&pt.p);
                    if d < dmin {
                        best = pt;
                        dmin = d;
                    }
                }
                w = best.w;
            }
            if ii > 1 {
                let prev_y = self.pole[ii - 2].y();
                let diff = w - prev_y;
                if diff.abs() > delta_g && self.my_guide.is_periodic()? {
                    in_good_period(prev_y, self.my_guide.period()?, &mut w);
                }
            }
            self.pole[ii - 1] = Pnt2d::new(t, w);
        }
        Ok(())
    }

    fn init_x(&mut self, param: f64) -> Result<()> {
        let mut ideb = 0usize;
        let mut ifin = self.pole.len() - 1;
        if param == self.pole[ideb].x() {
            ifin = ideb + 1;
        }
        if param == self.pole[ifin].x() {
            ideb = ifin - 1;
        }
        while ideb + 1 != ifin {
            let idemi = (ideb + ifin) / 2;
            let val = self.pole[idemi].x();
            if val < param {
                ideb = idemi;
            } else if val > param {
                ifin = idemi;
            } else {
                ideb = idemi;
                ifin = ideb + 1;
            }
        }
        let t1 = self.pole[ideb].x();
        let t2 = self.pole[ifin].x();
        let diff = t2 - t1;
        self.x_val = if diff > 1.0e-7 {
            let b = (param - t1) / diff;
            let a = (t2 - param) / diff;
            self.pole[ideb].y() * a + self.pole[ifin].y() * b
        } else {
            (self.pole[ideb].y() + self.pole[ifin].y()) / 2.0
        };
        if self.my_guide.is_periodic()? {
            self.x_val = in_period(
                self.x_val,
                self.my_guide.first_parameter(),
                self.my_guide.last_parameter(),
            );
        }
        Ok(())
    }
}

impl TrihedronLaw for GuideTrihedronPlan {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool> {
        self.my_curve = Some(c.clone());
        self.my_trimmed = Some(c.clone());
        self.init()?;
        Ok(true)
    }

    fn copy_box(&self) -> Result<Box<dyn TrihedronLaw>> {
        let mut copy = GuideTrihedronPlan::new(&self.my_guide);
        if let Some(ref c) = self.my_curve {
            copy.set_curve(c)?;
        }
        Ok(Box::new(copy))
    }

    fn error_status(&self) -> PipeError {
        self.my_status
    }

    fn d0(&mut self, param: f64) -> Result<Option<TrihedronD0>> {
        let my_curve = self.my_curve.as_ref().ok_or(Error::NullObject("GuideTrihedronPlan"))?.clone();
        let p = my_curve.d0(param)?;
        let Some(mut d0) = self.frenet.d0(param)? else {
            return Ok(None);
        };
        self.init_x(param)?;
        let mut e = PlanFunc::new(&p, &d0.tangent, &self.my_guide);
        let root = FunctionRoot::new_bounded(&mut e, self.x_val, self.x_tol, self.inf, self.sup, 50);
        if root.is_done() {
            let res = root.root()?;
            let pprime = self.my_trim_g.d0(res)?;
            self.cur_point_on_guide = Some(pprime);
            d0.normal = Vec3::from_points(&p, &pprime).normalized()?;
            d0.binormal = d0.tangent.crossed(&d0.normal).normalized()?;
            Ok(Some(d0))
        } else {
            self.my_status = PipeError::PlaneNotIntersectGuide;
            Ok(None)
        }
    }

    fn d1(&mut self, param: f64) -> Result<Option<TrihedronD1>> {
        let my_curve = self.my_curve.as_ref().ok_or(Error::NullObject("GuideTrihedronPlan"))?.clone();
        let rc = my_curve.d1(param)?;
        let Some(mut d1) = self.frenet.d1(param)? else {
            return Ok(None);
        };
        self.init_x(param)?;
        let mut e = PlanFunc::new(&rc.p, &d1.tangent, &self.my_guide);
        let root = FunctionRoot::new_bounded(&mut e, self.x_val, self.x_tol, self.inf, self.sup, 50);
        if root.is_done() {
            let res = root.root()?;
            let rg = self.my_trim_g.d1(res)?;
            self.cur_point_on_guide = Some(rg.p);
            let mut n = Vec3::from_points(&rc.p, &rg.p);
            let mut norm = n.magnitude();
            if norm < 1.0e-12 {
                norm = 1.0;
            }
            n.divide(norm);
            d1.normal = n;
            d1.binormal = d1.tangent.crossed(&d1.normal);
            let mut dedx = 0.0;
            if !occt_math::function::FunctionWithDerivative::derivative(&mut e, res, &mut dedx) {
                return Err(Error::Failure("GuideTrihedronPlan: DEDX"));
            }
            let dedt = e.dedt(res, &rc.d1, &d1.dtangent)?;
            let dtg_dt = -dedt / dedx;
            let dn = rg.d1.multiplied(dtg_dt).subtracted(&rc.d1);
            d1.dnormal = n.multiplied(-n.dot(&dn)).added(&dn).divided(norm);
            d1.dbinormal = d1.tangent.crossed(&d1.dnormal).added(&d1.dtangent.crossed(&d1.normal));
            Ok(Some(d1))
        } else {
            self.my_status = PipeError::PlaneNotIntersectGuide;
            Ok(None)
        }
    }

    fn d2(&mut self, param: f64) -> Result<Option<TrihedronD2>> {
        // Faithful OCCT behavior: GuideTrihedronPlan::D2 always returns false after evaluating frenet->D2.
        let _ = self.frenet.d2(param)?;
        Ok(None)
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let tmp_s = match s {
            Shape::C0 => Shape::C1,
            Shape::C1 => Shape::C2,
            Shape::C2 => Shape::C3,
            _ => Shape::CN,
        };
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("GuideTrihedronPlan"))?;
        Ok(c.nb_intervals(tmp_s)?)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        let tmp_s = match s {
            Shape::C0 => Shape::C1,
            Shape::C1 => Shape::C2,
            Shape::C2 => Shape::C3,
            _ => Shape::CN,
        };
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("GuideTrihedronPlan"))?;
        let iv = c.intervals(tmp_s)?;
        t[..iv.len()].copy_from_slice(&iv);
        Ok(())
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("GuideTrihedronPlan"))?;
        self.my_trimmed = Some(c.trim(first, last, occt_gp::precision::confusion())?);
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        match self.my_trimmed {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_average_law(&mut self) -> Result<TrihedronD0> {
        let (f, l) = {
            let c = self.my_curve.as_ref().ok_or(Error::NullObject("GuideTrihedronPlan"))?;
            (c.first_parameter(), c.last_parameter())
        };
        let delta = (l - f) / 20.001;
        let mut at = Vec3::new(0.0, 0.0, 0.0);
        let mut an = Vec3::new(0.0, 0.0, 0.0);
        let mut ab = Vec3::new(0.0, 0.0, 0.0);
        for ii in 0..20 {
            if let Some(d0) = self.d0(f + ii as f64 * delta)? {
                at += d0.tangent;
                an += d0.normal;
                ab += d0.binormal;
            }
        }
        at.divide(20.0);
        an.divide(20.0);
        ab.divide(20.0);
        Ok(TrihedronD0 { tangent: at, normal: an, binormal: ab })
    }

    fn is_constant(&self) -> bool {
        let Some(ref c) = self.my_curve else { return false };
        if c.get_type() == CurveType::Line && self.my_guide.get_type() == CurveType::Line {
            if let (Ok(l1), Ok(l2)) = (c.line(), self.my_guide.line()) {
                let angle = l1.angle(&l2);
                return angle < 1.0e-12 || (2.0 * std::f64::consts::PI - angle) < 1.0e-12;
            }
        }
        false
    }
}
