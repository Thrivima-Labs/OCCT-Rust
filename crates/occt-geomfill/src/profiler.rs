//! Port of `GeomFill_Line.cxx`, `GeomFill_Profiler.cxx`, `GeomFill_Generator.cxx`,
//! and `GeomFill_SectionGenerator.cxx`.

use occt_bspl::bsplclib;
use occt_convert::conic::ParameterisationType;
use occt_convert::geom_convert::curve_to_bspline_curve;
use occt_geom::{BSplineCurve, BSplineSurface, Curve, GeomCurve, HCurve, Shape};
use occt_gp::precision::confusion;
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};

use crate::app_blend::SectionGenerator;
use crate::geom_convert_approx::GeomConvertApproxCurve;
use crate::{Error, Result};

/// Port of `GeomFill_Line`.
#[derive(Clone, Copy, Debug, Default)]
pub struct GeomFillLine {
    nb_points: i32,
}

impl GeomFillLine {
    pub fn new(nb_points: i32) -> Self {
        Self { nb_points }
    }

    pub fn nb_points(&self) -> i32 {
        self.nb_points
    }

    pub fn point(&self, index: i32) -> i32 {
        index
    }
}

fn is_conic(c: &Curve) -> bool {
    let inner = match c {
        Curve::Trimmed(t) => t.basis_curve().as_ref(),
        other => other,
    };
    matches!(
        inner,
        Curve::Circle(_) | Curve::Ellipse(_) | Curve::Hyperbola(_) | Curve::Parabola(_)
    )
}

fn unify_by_inserting_all_knots(curves: &mut [BSplineCurve], ptol: f64) -> Result<()> {
    let mut c0 = curves[0].clone();
    for ci in &curves[1..] {
        let ki = ci.knots().to_vec();
        let mi = ci.multiplicities().to_vec();
        c0.insert_knots(&ki, &mi, ptol, false)?;
    }
    let new_knots = c0.knots().to_vec();
    let new_mults = c0.multiplicities().to_vec();
    curves[0] = c0;
    for ci in &mut curves[1..] {
        ci.insert_knots(&new_knots, &new_mults, ptol, false)?;
    }
    for ci in curves.iter_mut() {
        if ci.is_rational() {
            let np = ci.nb_poles();
            let mut sigma = 0.0;
            for j in 1..=np {
                sigma += ci.weight(j)?;
            }
            sigma /= np as f64;
            for j in 1..=np {
                let w = ci.weight(j)?;
                ci.set_weight(j, w / sigma)?;
            }
        }
    }
    Ok(())
}

fn unify_by_setting_middle_knots(curves: &mut [BSplineCurve]) -> Result<()> {
    let nb_knots = curves[0].nb_knots();
    let u_last = curves[0].knot(curves[0].last_u_knot_index())?;
    let u_first = curves[0].knot(curves[0].first_u_knot_index())?;
    let mut new_knots = vec![0.0; nb_knots as usize];
    new_knots[0] = u_first;
    new_knots[nb_knots as usize - 1] = u_last;
    for j in 2..nb_knots {
        let mut mid = 0.0;
        for c in curves.iter() {
            mid += c.knot(j)?;
        }
        mid /= curves.len() as f64;
        new_knots[(j - 1) as usize] = mid;
    }
    for c in curves.iter_mut() {
        c.set_knots(&new_knots)?;
    }
    Ok(())
}

/// Port of `GeomFill_Profiler`.
#[derive(Clone, Debug)]
pub struct GeomFillProfiler {
    pub(crate) sequence: Vec<BSplineCurve>,
    pub(crate) is_done: bool,
    pub(crate) is_periodic: bool,
}

impl Default for GeomFillProfiler {
    fn default() -> Self {
        Self::new()
    }
}

impl GeomFillProfiler {
    pub fn new() -> Self {
        Self {
            sequence: Vec::new(),
            is_done: false,
            is_periodic: true,
        }
    }

    pub fn add_curve(&mut self, curve: &HCurve) -> Result<()> {
        let mut c: Option<BSplineCurve> = None;
        if is_conic(curve.as_ref()) {
            let appr = GeomConvertApproxCurve::from_curve(curve, confusion(), Shape::C1, 16, 14)?;
            if appr.has_result() {
                c = appr.into_curve();
            }
        }
        let bs = match c {
            Some(bs) => bs,
            None => curve_to_bspline_curve(curve, ParameterisationType::TgtThetaOver2)?,
        };
        if self.is_periodic && !bs.is_periodic() {
            self.is_periodic = false;
        }
        self.sequence.push(bs);
        Ok(())
    }

    pub fn perform(&mut self, ptol: f64) -> Result<()> {
        let mut my_degree = 0i32;
        let mut u_first = 0.0;
        let mut u_last = 0.0;
        let mut ecart_max = 0.0;
        for c in &mut self.sequence {
            let u2 = c.knot(c.last_u_knot_index())?;
            let u1 = c.knot(c.first_u_knot_index())?;
            if !self.is_periodic && c.is_periodic() {
                c.set_not_periodic();
                c.segment(u1, u2, 1.0e-7)?;
            }
            my_degree = my_degree.max(c.degree());
            if (u2 - u1) > ecart_max {
                ecart_max = u2 - u1;
                u_first = u1;
                u_last = u2;
            }
        }
        for c in &mut self.sequence {
            c.increase_degree(my_degree)?;
            let mut knots = c.knots().to_vec();
            bsplclib::reparametrize(u_first, u_last, &mut knots);
            c.set_knots(&knots)?;
        }
        let mut the_curves = self.sequence.clone();
        unify_by_inserting_all_knots(&mut the_curves, ptol)?;
        let nb_knots = the_curves[0].nb_knots();
        let unified = the_curves[1..].iter().all(|c| c.nb_knots() == nb_knots);
        if unified {
            self.sequence = the_curves;
        } else {
            unify_by_setting_middle_knots(&mut self.sequence)?;
        }
        self.is_done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.is_done
    }

    pub fn is_periodic(&self) -> bool {
        self.is_periodic
    }

    pub fn curves(&self) -> &[BSplineCurve] {
        &self.sequence
    }

    pub fn degree(&self) -> Result<i32> {
        if !self.is_done {
            return Err(Error::NotDone("GeomFill_Profiler::Degree"));
        }
        Ok(self.sequence[0].degree())
    }

    pub fn nb_poles(&self) -> Result<i32> {
        if !self.is_done {
            return Err(Error::NotDone("GeomFill_Profiler::NbPoles"));
        }
        Ok(self.sequence[0].nb_poles())
    }

    /// 1-based `index`, matching OCCT.
    pub fn poles(&self, index: i32) -> Result<&[Pnt]> {
        if !self.is_done {
            return Err(Error::NotDone("GeomFill_Profiler::Poles"));
        }
        if index < 1 || index > self.sequence.len() as i32 {
            return Err(Error::Domain("GeomFill_Profiler::Poles"));
        }
        Ok(self.sequence[(index - 1) as usize].poles())
    }

    /// 1-based `index`, matching OCCT.
    pub fn weights(&self, index: i32) -> Result<Vec<f64>> {
        if !self.is_done {
            return Err(Error::NotDone("GeomFill_Profiler::Weights"));
        }
        if index < 1 || index > self.sequence.len() as i32 {
            return Err(Error::Domain("GeomFill_Profiler::Weights"));
        }
        Ok(self.sequence[(index - 1) as usize].weights())
    }

    pub fn nb_knots(&self) -> Result<i32> {
        if !self.is_done {
            return Err(Error::NotDone("GeomFill_Profiler::NbKnots"));
        }
        Ok(self.sequence[0].nb_knots())
    }

    pub fn knots_and_mults(&self) -> Result<(Vec<f64>, Vec<i32>)> {
        if !self.is_done {
            return Err(Error::NotDone("GeomFill_Profiler::KnotsAndMults"));
        }
        Ok((
            self.sequence[0].knots().to_vec(),
            self.sequence[0].multiplicities().to_vec(),
        ))
    }
}

/// Port of `GeomFill_Generator`.
#[derive(Clone, Debug, Default)]
pub struct GeomFillGenerator {
    pub profiler: GeomFillProfiler,
    surface: Option<BSplineSurface>,
}

impl GeomFillGenerator {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_curve(&mut self, curve: &HCurve) -> Result<()> {
        self.profiler.add_curve(curve)
    }

    pub fn perform(&mut self, ptol: f64) -> Result<()> {
        self.profiler.perform(ptol)?;
        let nb_u_poles = self.profiler.nb_poles()? as usize;
        let nb_v_poles = self.profiler.sequence.len();
        let is_u_periodic = self.profiler.is_periodic();
        let (uknots, umults) = self.profiler.knots_and_mults()?;
        let mut vknots = vec![0.0; nb_v_poles];
        let mut vmults = vec![1i32; nb_v_poles];
        vmults[0] = 2;
        vmults[nb_v_poles - 1] = 2;
        let mut poles = vec![Pnt::new(0.0, 0.0, 0.0); nb_u_poles * nb_v_poles];
        let mut weights = vec![1.0; nb_u_poles * nb_v_poles];
        for j in 0..nb_v_poles {
            let cj = &self.profiler.sequence[j];
            let cp = cj.poles();
            let cw = cj.weights();
            vknots[j] = j as f64;
            for i in 0..nb_u_poles {
                poles[i * nb_v_poles + j] = cp[i];
                weights[i * nb_v_poles + j] = cw[i];
            }
        }
        let deg_u = self.profiler.degree()?;
        self.surface = Some(BSplineSurface::new_rational(
            &poles,
            &weights,
            nb_v_poles,
            &uknots,
            &vknots,
            &umults,
            &vmults,
            deg_u,
            1,
            is_u_periodic,
            false,
        )?);
        Ok(())
    }

    pub fn surface(&self) -> Option<&BSplineSurface> {
        self.surface.as_ref()
    }

    pub fn into_surface(self) -> Option<BSplineSurface> {
        self.surface
    }
}

/// Port of `GeomFill_SectionGenerator`.
#[derive(Clone, Debug, Default)]
pub struct GeomFillSectionGenerator {
    pub profiler: GeomFillProfiler,
    params: Vec<f64>,
}

impl GeomFillSectionGenerator {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_curve(&mut self, curve: &HCurve) -> Result<()> {
        self.profiler.add_curve(curve)
    }

    pub fn perform(&mut self, ptol: f64) -> Result<()> {
        self.profiler.perform(ptol)
    }

    pub fn set_param(&mut self, params: &[f64]) {
        self.params = params.to_vec();
    }

    pub fn is_periodic(&self) -> bool {
        self.profiler.is_periodic()
    }
}

impl SectionGenerator for GeomFillSectionGenerator {
    fn get_shape(&self) -> (usize, usize, i32, usize) {
        let c = &self.profiler.sequence[0];
        (c.nb_poles() as usize, c.nb_knots() as usize, c.degree(), 0)
    }

    fn knots(&self, tknots: &mut [f64]) {
        tknots.copy_from_slice(self.profiler.sequence[0].knots());
    }

    fn mults(&self, tmults: &mut [i32]) {
        tmults.copy_from_slice(self.profiler.sequence[0].multiplicities());
    }

    fn section_d1(
        &self,
        p: i32,
        poles: &mut [Pnt],
        _dpoles: &mut [Vec3],
        poles2d: &mut [Pnt2d],
        _dpoles2d: &mut [Vec2d],
        weights: &mut [f64],
        _dweights: &mut [f64],
    ) -> Result<bool> {
        self.section(p, poles, poles2d, weights)?;
        Ok(false)
    }

    fn section(
        &self,
        p: i32,
        poles: &mut [Pnt],
        _poles2d: &mut [Pnt2d],
        weights: &mut [f64],
    ) -> Result<()> {
        let c = &self.profiler.sequence[(p - 1) as usize];
        poles.copy_from_slice(c.poles());
        weights.copy_from_slice(&c.weights());
        Ok(())
    }

    fn parameter(&self, p: i32) -> f64 {
        self.params[(p - 1) as usize]
    }
}
