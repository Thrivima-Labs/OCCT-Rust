//! Port of OCCT 8.0.2 `GeomFill_SectionLaw`, `GeomFill_UniformSection`,
//! `GeomFill_EvolvedSection`, and `GeomFill_NSections`.

pub mod nsections;
pub use nsections::NSections;

use occt_brepbuilder2::gcpnts::abscissa::AbscissaPoint;
use occt_convert::conic::ParameterisationType;
use occt_convert::geom_convert::curve_to_bspline_curve;
use occt_geom::{BSplineCurve, BSplineSurface, Curve, GeomAdaptorCurve, GeomCurve, HCurve, Shape};
use occt_gp::precision::confusion;
use occt_gp::{Pnt, Trsf, Vec3};
use std::sync::Arc;

use crate::law::{LawFunc, LawFunction};
use crate::{Error, Result};

/// Port of `GeomFill_SectionLaw`.
pub trait SectionLaw {
    fn d0(&mut self, param: f64, poles: &mut [Pnt], weights: &mut [f64]) -> Result<bool>;

    fn d1(
        &mut self,
        _param: f64,
        _poles: &mut [Pnt],
        _dpoles: &mut [Vec3],
        _weights: &mut [f64],
        _dweights: &mut [f64],
    ) -> Result<bool> {
        Err(Error::NotImplemented("GeomFill_SectionLaw::d1"))
    }

    fn d2(
        &mut self,
        _param: f64,
        _poles: &mut [Pnt],
        _dpoles: &mut [Vec3],
        _d2poles: &mut [Vec3],
        _weights: &mut [f64],
        _dweights: &mut [f64],
        _d2weights: &mut [f64],
    ) -> Result<bool> {
        Err(Error::NotImplemented("GeomFill_SectionLaw::d2"))
    }

    fn bspline_surface(&self) -> Option<BSplineSurface> {
        None
    }
    /// `(nb_poles, nb_knots, degree)`.
    fn section_shape(&self) -> (usize, usize, i32);
    fn knots(&self, tknots: &mut [f64]);
    fn mults(&self, tmults: &mut [i32]);
    fn is_rational(&self) -> bool;
    fn is_u_periodic(&self) -> bool;
    fn is_v_periodic(&self) -> bool;
    fn nb_intervals(&self, s: Shape) -> Result<i32>;
    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()>;
    fn set_interval(&mut self, first: f64, last: f64) -> Result<()>;
    fn get_interval(&self) -> (f64, f64);
    fn get_domain(&self) -> (f64, f64);
    fn get_tolerance(&self, bound_tol: f64, surf_tol: f64, angle_tol: f64, tol3d: &mut [f64]);
    fn set_tolerance(&mut self, _tol3d: f64, _tol2d: f64) {}
    fn barycentre_of_surf(&self) -> Result<Pnt> {
        Err(Error::NotImplemented("GeomFill_SectionLaw::barycentre_of_surf"))
    }
    fn maximal_section(&self) -> Result<f64>;
    fn get_minimal_weight(&self, _weights: &mut [f64]) -> Result<()> {
        Err(Error::NotImplemented("GeomFill_SectionLaw::get_minimal_weight"))
    }
    fn is_constant(&self) -> (bool, f64) {
        (false, 0.0)
    }
    fn constant_section(&self) -> Result<Curve> {
        Err(Error::Domain("GeomFill_SectionLaw::ConstantSection"))
    }
    fn is_conical_law(&self) -> (bool, f64) {
        (false, 0.0)
    }
    fn circl_section(&self, _param: f64) -> Result<Curve> {
        Err(Error::Domain("GeomFill_SectionLaw::CirclSection"))
    }
}

fn curve_to_section_bspline(c: &Curve) -> Result<BSplineCurve> {
    if let Curve::BSpline(bs) = c {
        return Ok(bs.clone());
    }
    let mut bs = curve_to_bspline_curve(c, ParameterisationType::QuasiAngular)?;
    if bs.is_periodic() {
        let m = bs.degree() / 2 + 1;
        bs.remove_knot(1, m, confusion())?;
    }
    Ok(bs)
}

fn bspline_weights(bs: &BSplineCurve, out: &mut [f64]) {
    let w = bs.weights();
    out[..w.len()].copy_from_slice(&w);
}

/// Port of `GeomFill_UniformSection`.
#[derive(Clone, Debug)]
pub struct UniformSection {
    first: f64,
    last: f64,
    my_section: Curve,
    my_curve: BSplineCurve,
}

impl UniformSection {
    pub fn new(c: &Curve, first_parameter: f64, last_parameter: f64) -> Result<Self> {
        let my_curve = curve_to_section_bspline(c)?;
        Ok(Self {
            first: first_parameter,
            last: last_parameter,
            my_section: c.clone(),
            my_curve,
        })
    }
}

impl SectionLaw for UniformSection {
    fn d0(&mut self, _param: f64, poles: &mut [Pnt], weights: &mut [f64]) -> Result<bool> {
        let p = self.my_curve.poles();
        poles[..p.len()].copy_from_slice(p);
        bspline_weights(&self.my_curve, weights);
        Ok(true)
    }

    fn d1(
        &mut self,
        _param: f64,
        poles: &mut [Pnt],
        dpoles: &mut [Vec3],
        weights: &mut [f64],
        dweights: &mut [f64],
    ) -> Result<bool> {
        let p = self.my_curve.poles();
        poles[..p.len()].copy_from_slice(p);
        bspline_weights(&self.my_curve, weights);
        dpoles[..p.len()].fill(Vec3::default());
        dweights[..p.len()].fill(0.0);
        Ok(true)
    }

    fn d2(
        &mut self,
        _param: f64,
        poles: &mut [Pnt],
        dpoles: &mut [Vec3],
        d2poles: &mut [Vec3],
        weights: &mut [f64],
        dweights: &mut [f64],
        d2weights: &mut [f64],
    ) -> Result<bool> {
        let p = self.my_curve.poles();
        poles[..p.len()].copy_from_slice(p);
        bspline_weights(&self.my_curve, weights);
        dpoles[..p.len()].fill(Vec3::default());
        dweights[..p.len()].fill(0.0);
        d2poles[..p.len()].fill(Vec3::default());
        d2weights[..p.len()].fill(0.0);
        Ok(true)
    }

    fn bspline_surface(&self) -> Option<BSplineSurface> {
        let nb = self.my_curve.nb_poles() as usize;
        let mut poles = Vec::with_capacity(nb * 2);
        for ii in 0..nb {
            let p = self.my_curve.poles()[ii];
            poles.push(p);
            poles.push(p);
        }
        BSplineSurface::new(
            &poles,
            2,
            self.my_curve.knots(),
            &[self.first, self.last],
            self.my_curve.multiplicities(),
            &[2, 2],
            self.my_curve.degree(),
            1,
            self.my_curve.is_periodic(),
            false,
        )
        .ok()
    }

    fn section_shape(&self) -> (usize, usize, i32) {
        (
            self.my_curve.nb_poles() as usize,
            self.my_curve.nb_knots() as usize,
            self.my_curve.degree(),
        )
    }

    fn knots(&self, tknots: &mut [f64]) {
        let k = self.my_curve.knots();
        tknots[..k.len()].copy_from_slice(k);
    }

    fn mults(&self, tmults: &mut [i32]) {
        let m = self.my_curve.multiplicities();
        tmults[..m.len()].copy_from_slice(m);
    }

    fn is_rational(&self) -> bool {
        self.my_curve.is_rational()
    }

    fn is_u_periodic(&self) -> bool {
        self.my_curve.is_periodic()
    }

    fn is_v_periodic(&self) -> bool {
        true
    }

    fn nb_intervals(&self, _s: Shape) -> Result<i32> {
        Ok(1)
    }

    fn intervals(&self, t: &mut [f64], _s: Shape) -> Result<()> {
        let last = t.len() - 1;
        t[0] = self.first;
        t[last] = self.last;
        Ok(())
    }

    fn set_interval(&mut self, _first: f64, _last: f64) -> Result<()> {
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        (self.first, self.last)
    }

    fn get_domain(&self) -> (f64, f64) {
        (self.first, self.last)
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
        let mut u = self.my_section.first_parameter();
        let delta = (self.my_curve.last_parameter() - u) / 20.0;
        let mut sum = occt_gp::XYZ::new(0.0, 0.0, 0.0);
        for _ in 0..=20 {
            let p = self.my_curve.d0(u)?;
            sum += p.xyz();
            u += delta;
        }
        sum.divide(21.0);
        Ok(Pnt::from_xyz(sum))
    }

    fn maximal_section(&self) -> Result<f64> {
        let hc: HCurve = Arc::new(self.my_section.clone());
        let ac = GeomAdaptorCurve::new(&hc)?;
        Ok(AbscissaPoint::length_all(&ac, None)?)
    }

    fn get_minimal_weight(&self, weights: &mut [f64]) -> Result<()> {
        bspline_weights(&self.my_curve, weights);
        Ok(())
    }

    fn is_constant(&self) -> (bool, f64) {
        (true, 0.0)
    }

    fn constant_section(&self) -> Result<Curve> {
        Ok(self.my_section.clone())
    }
}

/// Port of `GeomFill_EvolvedSection`.
#[derive(Clone, Debug)]
pub struct EvolvedSection {
    first: f64,
    last: f64,
    my_section: Curve,
    my_curve: BSplineCurve,
    my_law: LawFunc,
    t_law: LawFunc,
}

impl EvolvedSection {
    pub fn new(c: &Curve, l: &LawFunc) -> Result<Self> {
        let mut lc = l.clone();
        let (first, last) = lc.bounds()?;
        let my_law = lc.trim(first, last, 1.0e-20)?;
        let t_law = my_law.clone();
        let my_curve = curve_to_section_bspline(c)?;
        Ok(Self {
            first,
            last,
            my_section: c.clone(),
            my_curve,
            my_law,
            t_law,
        })
    }
}

impl SectionLaw for EvolvedSection {
    fn d0(&mut self, u: f64, poles: &mut [Pnt], weights: &mut [f64]) -> Result<bool> {
        let val = self.t_law.value(u)?;
        let p = self.my_curve.poles();
        let l = poles.len();
        for ii in 0..l {
            let mut xyz = p[ii].xyz();
            xyz.multiply(val);
            poles[ii] = Pnt::from_xyz(xyz);
        }
        bspline_weights(&self.my_curve, weights);
        Ok(true)
    }

    fn d1(
        &mut self,
        u: f64,
        poles: &mut [Pnt],
        dpoles: &mut [Vec3],
        weights: &mut [f64],
        dweights: &mut [f64],
    ) -> Result<bool> {
        let (val, dval) = self.t_law.d1(u)?;
        let p = self.my_curve.poles();
        let l = poles.len();
        for ii in 0..l {
            let mut xyz = p[ii].xyz();
            dpoles[ii] = Vec3::from_xyz(xyz).multiplied(dval);
            xyz.multiply(val);
            poles[ii] = Pnt::from_xyz(xyz);
        }
        bspline_weights(&self.my_curve, weights);
        dweights[..l].fill(0.0);
        Ok(true)
    }

    fn d2(
        &mut self,
        u: f64,
        poles: &mut [Pnt],
        dpoles: &mut [Vec3],
        d2poles: &mut [Vec3],
        weights: &mut [f64],
        dweights: &mut [f64],
        d2weights: &mut [f64],
    ) -> Result<bool> {
        let (val, dval, d2val) = self.t_law.d2(u)?;
        let p = self.my_curve.poles();
        let l = poles.len();
        for ii in 0..l {
            let mut xyz = p[ii].xyz();
            let base = Vec3::from_xyz(xyz);
            d2poles[ii] = base.multiplied(d2val);
            dpoles[ii] = base.multiplied(dval);
            xyz.multiply(val);
            poles[ii] = Pnt::from_xyz(xyz);
        }
        bspline_weights(&self.my_curve, weights);
        dweights[..l].fill(0.0);
        d2weights[..l].fill(0.0);
        Ok(true)
    }

    fn section_shape(&self) -> (usize, usize, i32) {
        (
            self.my_curve.nb_poles() as usize,
            self.my_curve.nb_knots() as usize,
            self.my_curve.degree(),
        )
    }

    fn knots(&self, tknots: &mut [f64]) {
        let k = self.my_curve.knots();
        tknots[..k.len()].copy_from_slice(k);
    }

    fn mults(&self, tmults: &mut [i32]) {
        let m = self.my_curve.multiplicities();
        tmults[..m.len()].copy_from_slice(m);
    }

    fn is_rational(&self) -> bool {
        self.my_curve.is_rational()
    }

    fn is_u_periodic(&self) -> bool {
        self.my_curve.is_periodic()
    }

    fn is_v_periodic(&self) -> bool {
        let mut lw = self.my_law.clone();
        match (lw.value(self.first), lw.value(self.last)) {
            (Ok(a), Ok(b)) => (a - b).abs() < confusion(),
            _ => false,
        }
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        self.my_law.nb_intervals(s)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        self.my_law.intervals(t, s)
    }

    fn set_interval(&mut self, f: f64, l: f64) -> Result<()> {
        self.t_law = self.my_law.trim(f, l, occt_gp::precision::p_confusion())?;
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        self.t_law.clone().bounds().unwrap_or((self.first, self.last))
    }

    fn get_domain(&self) -> (f64, f64) {
        (self.first, self.last)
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
        let mut u = self.my_section.first_parameter();
        let delta = (self.my_curve.last_parameter() - u) / 20.0;
        let mut sum = occt_gp::XYZ::new(0.0, 0.0, 0.0);
        for _ in 0..=20 {
            let p = self.my_curve.d0(u)?;
            sum += p.xyz();
            u += delta;
        }
        let mut u = self.first;
        let delta = (self.last - self.first) / 20.0;
        let mut b = 0.0;
        let mut lw = self.my_law.clone();
        for _ in 0..=20 {
            b += lw.value(u)?;
            u += delta;
        }
        sum.multiply(b / (21.0 * 21.0));
        Ok(Pnt::from_xyz(sum))
    }

    fn maximal_section(&self) -> Result<f64> {
        let hc: HCurve = Arc::new(self.my_section.clone());
        let ac = GeomAdaptorCurve::new(&hc)?;
        let l = AbscissaPoint::length_all(&ac, None)?;
        let delta = (self.last - self.first) / 20.0;
        let mut max = 0.0f64;
        let mut u = self.first;
        let mut lw = self.my_law.clone();
        for _ in 0..=20 {
            let val = lw.value(u)?;
            if val > max {
                max = val;
            }
            u += delta;
        }
        Ok(l * max)
    }

    fn get_minimal_weight(&self, weights: &mut [f64]) -> Result<()> {
        bspline_weights(&self.my_curve, weights);
        Ok(())
    }

    fn is_constant(&self) -> (bool, f64) {
        (false, 0.0)
    }

    fn constant_section(&self) -> Result<Curve> {
        let (ok, _) = self.is_constant();
        if !ok {
            return Err(Error::NotDone("The Law is not Constant!"));
        }
        let mut lw = self.my_law.clone();
        let scale = (lw.value(self.first)?
            + lw.value((self.first + self.last) / 2.0)?
            + lw.value(self.last)?)
            / 3.0;
        let mut t = Trsf::new();
        t.set_scale(&Pnt::new(0.0, 0.0, 0.0), scale)?;
        let mut c = self.my_section.clone();
        c.transform(&t)?;
        Ok(c)
    }
}
