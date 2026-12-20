//! Port of OCCT 8.0.2 `GeomFill_NSections`.

use occt_brepbuilder2::gcpnts::abscissa::AbscissaPoint;
use occt_bspl::bsplclib;
use occt_convert::conic::ParameterisationType;
use occt_convert::geom_convert::curve_to_bspline_curve;
use occt_geom::{
    BSplineSurface, Circle, Curve, CurveType, GeomAdaptorCurve, GeomAdaptorSurface,
    GeomSurface, HCurve, Shape, TrimmedCurve,
};
use occt_gp::precision::p_confusion;
use occt_gp::{Ax1, Lin, Pnt, Trsf, Vec3, XYZ};
use std::sync::Arc;

use crate::app_blend::{AppBlendApprox, AppSurf};
use crate::profiler::{GeomFillLine, GeomFillSectionGenerator};
use crate::section::SectionLaw;
use crate::{Error, Result};

fn result_eval(surf: &BSplineSurface, v: f64, deriv: i32) -> Result<Vec<f64>> {
    let rational = surf.is_v_rational();
    let gap = if rational { 4usize } else { 3usize };
    let cdeg = surf.v_degree();
    let nb_u = surf.nb_u_poles() as usize;
    let nb_v = surf.nb_v_poles() as usize;
    let cdim = nb_u * gap;
    let fknots = surf.v_knot_sequence();
    let mut spoles = vec![0.0; cdim * nb_v];
    let mut ipole = 0usize;
    for jj in 1..=nb_v as i32 {
        for ii in 1..=nb_u as i32 {
            let p = surf.pole(ii, jj)?;
            spoles[ipole] = p.x();
            spoles[ipole + 1] = p.y();
            spoles[ipole + 2] = p.z();
            if rational {
                let w = surf.weight(ii, jj)?;
                spoles[ipole + 3] = w;
                spoles[ipole] *= w;
                spoles[ipole + 1] *= w;
                spoles[ipole + 2] *= w;
            }
            ipole += gap;
        }
    }
    let mut eval_bs = vec![0.0; cdim * (deriv + 1) as usize];
    bsplclib::eval_extrap(v, false, deriv, [cdeg, cdeg], cdeg, fknots, cdim, &spoles, &mut eval_bs)?;
    let off = deriv as usize * cdim;
    Ok(eval_bs[off..off + cdim].to_vec())
}

/// Port of `GeomFill_NSections`.
#[derive(Clone, Debug)]
pub struct NSections {
    u_first: f64,
    u_last: f64,
    v_first: f64,
    v_last: f64,
    my_sections: Vec<Curve>,
    my_trsfs: Vec<Trsf>,
    my_params: Vec<f64>,
    my_ref_surf: Option<BSplineSurface>,
    my_surface: Option<BSplineSurface>,
}

impl NSections {
    pub fn new(sections: Vec<Curve>) -> Result<Self> {
        Self::with_ref_surf(sections, Vec::new(), Vec::new(), 0.0, 1.0, 0.0, 1.0, None)
    }

    pub fn with_params(sections: Vec<Curve>, params: Vec<f64>) -> Result<Self> {
        Self::with_ref_surf(sections, Vec::new(), params, 0.0, 1.0, 0.0, 1.0, None)
    }

    pub fn with_u_bounds(sections: Vec<Curve>, params: Vec<f64>, uf: f64, ul: f64) -> Result<Self> {
        Self::with_ref_surf(sections, Vec::new(), params, uf, ul, 0.0, 1.0, None)
    }

    pub fn with_bounds(
        sections: Vec<Curve>,
        params: Vec<f64>,
        uf: f64,
        ul: f64,
        vf: f64,
        vl: f64,
    ) -> Result<Self> {
        Self::with_ref_surf(sections, Vec::new(), params, uf, ul, vf, vl, None)
    }

    pub fn with_ref_surf(
        sections: Vec<Curve>,
        trsfs: Vec<Trsf>,
        params: Vec<f64>,
        uf: f64,
        ul: f64,
        vf: f64,
        vl: f64,
        ref_surf: Option<BSplineSurface>,
    ) -> Result<Self> {
        let mut s = Self {
            u_first: uf,
            u_last: ul,
            v_first: vf,
            v_last: vl,
            my_sections: sections,
            my_trsfs: trsfs,
            my_params: params,
            my_ref_surf: ref_surf,
            my_surface: None,
        };
        s.compute_surface()?;
        Ok(s)
    }

    pub fn set_surface(&mut self, ref_surf: BSplineSurface) {
        self.my_ref_surf = Some(ref_surf);
    }

    pub fn compute_surface(&mut self) -> Result<()> {
        let mut bs = if let Some(ref ref_surf) = self.my_ref_surf {
            let mut b = ref_surf.clone();
            let mut ui1 = self.u_first;
            let mut ui2 = self.u_last;
            let (i1, i2) = ref_surf.locate_u(ui1, p_confusion(), false)?;
            if (ui1 - ref_surf.u_knot(i1)?).abs() <= p_confusion() {
                ui1 = ref_surf.u_knot(i1)?;
            }
            if (ui1 - ref_surf.u_knot(i2)?).abs() <= p_confusion() {
                ui1 = ref_surf.u_knot(i2)?;
            }
            let (i1, i2) = ref_surf.locate_u(ui2, p_confusion(), false)?;
            if (ui2 - ref_surf.u_knot(i1)?).abs() <= p_confusion() {
                ui2 = ref_surf.u_knot(i1)?;
            }
            if (ui2 - ref_surf.u_knot(i2)?).abs() <= p_confusion() {
                ui2 = ref_surf.u_knot(i2)?;
            }
            let v0 = ref_surf.v_knot(ref_surf.first_v_knot_index())?;
            let v1 = ref_surf.v_knot(ref_surf.last_v_knot_index())?;
            b.check_and_segment(ui1, ui2, v0, v1, p_confusion(), p_confusion())?;
            b
        } else {
            let my_pres3d = 1.0e-6;
            if self.my_sections.len() <= 1 {
                return Ok(());
            }
            let mut section = GeomFillSectionGenerator::new();
            for curv in &self.my_sections {
                let mut curv_bs = match curv {
                    Curve::BSpline(b) => b.clone(),
                    _ => curve_to_bspline_curve(curv, ParameterisationType::QuasiAngular)?,
                };
                let mut bsk = curv_bs.knots().to_vec();
                bsplclib::reparametrize(self.u_first, self.u_last, &mut bsk);
                curv_bs.set_knots(&bsk)?;
                let hc: HCurve = Arc::new(Curve::BSpline(curv_bs));
                section.add_curve(&hc)?;
            }
            let nb_curves = self.my_sections.len() as i32;
            let known_p = !self.my_params.is_empty();
            if known_p {
                section.set_param(&self.my_params);
            }
            section.perform(p_confusion())?;

            let line = GeomFillLine::new(nb_curves);
            let mut an_approx = AppSurf::with_params(2, 6, my_pres3d, my_pres3d, 0, known_p);
            an_approx.set_continuity(Shape::C1);
            an_approx.perform(&line, &section, true)?;
            let (_, _, _, nb_v, _, _) = an_approx.surf_shape()?;
            BSplineSurface::new_rational(
                an_approx.surf_poles(),
                an_approx.surf_weights(),
                nb_v,
                an_approx.surf_u_knots(),
                an_approx.surf_v_knots(),
                an_approx.surf_u_mults(),
                an_approx.surf_v_mults(),
                an_approx.u_degree(),
                an_approx.v_degree(),
                section.is_periodic(),
                false,
            )?
        };
        if bs.v_degree() < 2 {
            let ud = bs.u_degree();
            bs.increase_degree(ud, 2)?;
        }
        self.my_surface = Some(bs);
        Ok(())
    }
}

impl SectionLaw for NSections {
    fn d0(&mut self, v: f64, poles: &mut [Pnt], weights: &mut [f64]) -> Result<bool> {
        let Some(ref surf) = self.my_surface else {
            return Ok(false);
        };
        let c = surf.v_iso_check(v, false)?;
        let bs = match c {
            Curve::BSpline(b) => b,
            _ => return Ok(false),
        };
        let bp = bs.poles();
        let bw = bs.weights();
        for ii in 0..poles.len() {
            poles[ii] = bp[ii];
            weights[ii] = bw[ii];
        }
        Ok(true)
    }

    fn d1(
        &mut self,
        v: f64,
        poles: &mut [Pnt],
        dpoles: &mut [Vec3],
        weights: &mut [f64],
        dweights: &mut [f64],
    ) -> Result<bool> {
        let Some(surf) = self.my_surface.clone() else {
            return Ok(false);
        };
        if !self.d0(v, poles, weights)? {
            return Ok(false);
        }
        let rational = surf.is_v_rational();
        let gap = if rational { 4usize } else { 3usize };
        let res = if surf.is_v_periodic() {
            let mut s_deper = surf.clone();
            s_deper.set_v_not_periodic();
            result_eval(&s_deper, v, 1)?
        } else {
            result_eval(&surf, v, 1)?
        };
        let eps_w = 10.0 * p_confusion();
        if !rational {
            dweights[..poles.len()].fill(0.0);
        }
        let mut idx = 0usize;
        for ii in 0..poles.len() {
            let mut dv = Vec3::new(res[idx], res[idx + 1], res[idx + 2]);
            if rational {
                let ww = weights[ii];
                if ww < eps_w {
                    return Ok(false);
                }
                dweights[ii] = res[idx + 3];
                dv = Vec3::from_xyz(
                    dv.xyz().subtracted(poles[ii].xyz().multiplied(dweights[ii])).divided(ww),
                );
            }
            dpoles[ii] = dv;
            idx += gap;
        }
        Ok(true)
    }

    fn d2(
        &mut self,
        v: f64,
        poles: &mut [Pnt],
        dpoles: &mut [Vec3],
        d2poles: &mut [Vec3],
        weights: &mut [f64],
        dweights: &mut [f64],
        d2weights: &mut [f64],
    ) -> Result<bool> {
        let Some(surf) = self.my_surface.clone() else {
            return Ok(false);
        };
        if surf.v_degree() < 2 {
            return Ok(false);
        }
        if !self.d1(v, poles, dpoles, weights, dweights)? {
            return Ok(false);
        }
        let rational = surf.is_v_rational();
        let gap = if rational { 4usize } else { 3usize };
        let res = if surf.is_v_periodic() {
            let mut s_deper = surf.clone();
            s_deper.set_v_not_periodic();
            result_eval(&s_deper, v, 2)?
        } else {
            result_eval(&surf, v, 2)?
        };
        let eps_w = 10.0 * p_confusion();
        if !rational {
            d2weights[..poles.len()].fill(0.0);
        }
        let mut idx = 0usize;
        for ii in 0..poles.len() {
            let mut d2v = Vec3::new(res[idx], res[idx + 1], res[idx + 2]);
            if rational {
                let ww = weights[ii];
                if ww < eps_w {
                    return Ok(false);
                }
                d2weights[ii] = res[idx + 3];
                d2v = Vec3::from_xyz(
                    d2v.xyz()
                        .subtracted(poles[ii].xyz().multiplied(d2weights[ii]))
                        .subtracted(dpoles[ii].xyz().multiplied(2.0 * dweights[ii]))
                        .divided(ww),
                );
            }
            d2poles[ii] = d2v;
            idx += gap;
        }
        Ok(true)
    }

    fn bspline_surface(&self) -> Option<BSplineSurface> {
        self.my_surface.clone()
    }

    fn section_shape(&self) -> (usize, usize, i32) {
        match self.my_surface {
            Some(ref s) => (s.nb_u_poles() as usize, s.nb_u_knots() as usize, s.u_degree()),
            None => (0, 0, 0),
        }
    }

    fn knots(&self, tknots: &mut [f64]) {
        if let Some(ref s) = self.my_surface {
            let k = s.u_knots();
            tknots[..k.len()].copy_from_slice(k);
        }
    }

    fn mults(&self, tmults: &mut [i32]) {
        if let Some(ref s) = self.my_surface {
            let m = s.u_multiplicities();
            tmults[..m.len()].copy_from_slice(m);
        }
    }

    fn is_rational(&self) -> bool {
        self.my_surface.as_ref().is_some_and(|s| s.is_u_rational())
    }

    fn is_u_periodic(&self) -> bool {
        self.my_surface.as_ref().is_some_and(|s| s.is_u_periodic())
    }

    fn is_v_periodic(&self) -> bool {
        self.my_surface.as_ref().is_some_and(|s| s.is_v_periodic())
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let Some(ref surf) = self.my_surface else {
            return Ok(0);
        };
        let hs = Arc::new(occt_geom::Surface::BSpline(surf.clone()));
        let gas = GeomAdaptorSurface::new(&hs)?;
        gas.nb_v_intervals(s).map_err(Into::into)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        let Some(ref surf) = self.my_surface else {
            return Ok(());
        };
        let hs = Arc::new(occt_geom::Surface::BSpline(surf.clone()));
        let gas = GeomAdaptorSurface::new(&hs)?;
        let iv = gas.v_intervals(s)?;
        t[..iv.len()].copy_from_slice(&iv);
        Ok(())
    }

    fn set_interval(&mut self, _first: f64, _last: f64) -> Result<()> {
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        (self.v_first, self.v_last)
    }

    fn get_domain(&self) -> (f64, f64) {
        (self.v_first, self.v_last)
    }

    fn get_tolerance(&self, bound_tol: f64, surf_tol: f64, _angle_tol: f64, tol3d: &mut [f64]) {
        tol3d.fill(surf_tol);
        if bound_tol < surf_tol {
            if let Some(first) = tol3d.first_mut() {
                *first = bound_tol;
            }
            if let Some(last) = tol3d.last_mut() {
                *last = bound_tol;
            }
        }
    }

    fn barycentre_of_surf(&self) -> Result<Pnt> {
        let Some(ref surf) = self.my_surface else {
            return Ok(Pnt::new(0.0, 0.0, 0.0));
        };
        let (u0, u1, v0, v1) = surf.bounds();
        let dv = (v1 - v0) / 20.0;
        let du = (u1 - u0) / 20.0;
        let mut sum = XYZ::new(0.0, 0.0, 0.0);
        // Faithful OCCT quirk: U is not reset inside V loop (GeomFill_NSections.cxx:805-813).
        let mut v = v0;
        let mut u = u0;
        for _ in 0..=20 {
            for _ in 0..=20 {
                sum += surf.d0(u, v)?.xyz();
                u += du;
            }
            v += dv;
        }
        sum.divide(21.0 * 21.0);
        Ok(Pnt::from_xyz(sum))
    }

    fn maximal_section(&self) -> Result<f64> {
        let mut lmax = 0.0f64;
        for c in &self.my_sections {
            let ac = GeomAdaptorCurve::new(&Arc::new(c.clone()))?;
            let l = AbscissaPoint::length_all(&ac, None)?;
            if l > lmax {
                lmax = l;
            }
        }
        Ok(lmax)
    }

    fn get_minimal_weight(&self, weights: &mut [f64]) -> Result<()> {
        let Some(ref surf) = self.my_surface else {
            return Ok(());
        };
        if surf.is_u_rational() {
            let nb_u = surf.nb_u_poles();
            let nb_v = surf.nb_v_poles();
            for i in 1..=nb_u {
                let mut m = surf.weight(i, 1)?;
                for j in 2..=nb_v {
                    let w = surf.weight(i, j)?;
                    if m > w {
                        m = w;
                    }
                }
                weights[(i - 1) as usize] = m;
            }
        } else {
            weights.fill(1.0);
        }
        Ok(())
    }

    fn is_constant(&self) -> (bool, f64) {
        if self.my_sections.len() != 2 {
            return (false, 0.0);
        }
        let Ok(ac1) = GeomAdaptorCurve::new(&Arc::new(self.my_sections[0].clone())) else {
            return (false, 0.0);
        };
        let Ok(ac2) = GeomAdaptorCurve::new(&Arc::new(self.my_sections[1].clone())) else {
            return (false, 0.0);
        };
        let ctype = ac1.get_type();
        if ac2.get_type() != ctype {
            return (false, 0.0);
        }
        let tol = 1.0e-7;
        let is_const = match ctype {
            CurveType::Circle => {
                let (Ok(c1), Ok(c2)) = (ac1.circle(), ac2.circle()) else {
                    return (false, 0.0);
                };
                let samedir = c1.axis().is_parallel(c2.axis(), 1.0e-4);
                let samerad = (c1.radius() - c2.radius()).abs() < tol;
                let mut samepos = c1.location().distance(c2.location()) < tol;
                if !samepos {
                    if let Ok(dir) = occt_gp::Dir::from_vec(Vec3::from_points(c1.location(), c2.location())) {
                        samepos = c1.axis().is_parallel(&Ax1::new(*c1.location(), dir), 1.0e-4);
                    }
                }
                samedir && samerad && samepos
            }
            CurveType::Line => {
                let (Ok(l1), Ok(l2)) = (ac1.line(), ac2.line()) else {
                    return (false, 0.0);
                };
                let samedir = l1.direction().is_parallel(l2.direction(), 1.0e-4);
                let (Ok(p11), Ok(p12), Ok(p21), Ok(p22)) = (
                    ac1.d0(ac1.first_parameter()),
                    ac1.d0(ac1.last_parameter()),
                    ac2.d0(ac2.first_parameter()),
                    ac2.d0(ac2.last_parameter()),
                ) else {
                    return (false, 0.0);
                };
                let samelength = (p11.distance(&p12) - p21.distance(&p22)).abs() < tol;
                let samepos = (p11.distance(&p21) < tol && p12.distance(&p22) < tol)
                    || (p12.distance(&p21) < tol && p11.distance(&p22) < tol);
                samedir && samelength && samepos
            }
            _ => false,
        };
        (is_const, 0.0)
    }

    fn constant_section(&self) -> Result<Curve> {
        Ok(self.my_sections[0].clone())
    }

    fn is_conical_law(&self) -> (bool, f64) {
        if self.my_sections.len() != 2 {
            return (false, 0.0);
        }
        let (Ok(ac1), Ok(ac2)) = (
            GeomAdaptorCurve::new(&Arc::new(self.my_sections[0].clone())),
            GeomAdaptorCurve::new(&Arc::new(self.my_sections[1].clone())),
        ) else {
            return (false, 0.0);
        };
        if ac1.get_type() != CurveType::Circle || ac2.get_type() != CurveType::Circle {
            return (false, 0.0);
        }
        let (Ok(mut c1), Ok(mut c2)) = (ac1.circle(), ac2.circle()) else {
            return (false, 0.0);
        };
        if !self.my_trsfs.is_empty() {
            if let Ok(inv1) = self.my_trsfs[0].inverted() {
                c1.transform(&inv1);
            }
            if let Ok(inv2) = self.my_trsfs[1].inverted() {
                c2.transform(&inv2);
            }
        }
        let tol = 1.0e-7;
        if !c1.axis().is_parallel(c2.axis(), 1.0e-4) {
            return (false, 0.0);
        }
        let line1 = Lin::new(*c1.axis());
        if line1.distance(c2.location()) >= tol {
            return (false, 0.0);
        }
        let is_conic = (ac1.first_parameter() - ac2.first_parameter()).abs() <= p_confusion()
            && (ac1.last_parameter() - ac2.last_parameter()).abs() <= p_confusion();
        (is_conic, 0.0)
    }

    fn circl_section(&self, v: f64) -> Result<Curve> {
        let (ok, _) = self.is_conical_law();
        if !ok {
            return Err(Error::NotDone("The Law is not Conical!"));
        }
        let ac1 = GeomAdaptorCurve::new(&Arc::new(self.my_sections[0].clone()))?;
        let ac2 = GeomAdaptorCurve::new(&Arc::new(self.my_sections.last().unwrap().clone()))?;
        let mut c1 = ac1.circle()?;
        let c2 = ac2.circle()?;
        let p1 = self.my_params[0];
        let p2 = *self.my_params.last().unwrap();
        let radius = (c2.radius() - c1.radius()) * (v - p1) / (p2 - p1) + c1.radius();
        c1.set_radius(radius)?;
        let c = Curve::Circle(Circle::from_circ(&c1));
        let pf = ac1.first_parameter();
        let pl = ac1.last_parameter();
        let period = if ac1.is_periodic()? { ac1.period()? } else { 0.0 };
        if period == 0.0 || (pl - pf - period).abs() > p_confusion() {
            Ok(Curve::Trimmed(TrimmedCurve::new(Arc::new(c), pf, pl, true, true)?))
        } else {
            Ok(c)
        }
    }
}
