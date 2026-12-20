//! ProjLib_ProjectOnSurface (ModelingData/TKGeomBase/ProjLib/ProjLib_ProjectOnSurface.cxx):
//! projects a 3D curve onto a surface by approximating the closest Extrema_ExtPS points with
//! Approx_FitAndDivide (`ComputeCLine`).
//!
//! Note: OCCT's `ProjLib_ProjectOnSurface.cxx:202` has a bug (`MC.Curve(1, Poles)` instead of `LocalPoles`,
//! leaving `LocalPoles` uninitialised and overflowing `Poles` when `Deg > NbPoles`). Here we correctly read
//! the i-th segment's poles into `LocalPoles`. Documented in `docs/occt-projapprox.md`.

use std::cell::RefCell;

use occt_approx::app_par_curves::Constraint;
use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_bspl::bsplclib;
use occt_extrema2::ext_ps::ExtPS;
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_geom::BSplineCurve;
use occt_gp::{precision, Pnt, Pnt2d, Vec2d, Vec3};

use crate::app_cont::AppContFunction;
use crate::compute_cline::ComputeCLine;
use crate::{Error, Result};

struct OnSurfaceFunc<'a> {
    curve: &'a CurveAdaptor,
    ext_ps: RefCell<ExtPS>,
}

impl<'a> OnSurfaceFunc<'a> {
    fn new(curve: &'a CurveAdaptor, surface: &SurfaceAdaptor) -> Result<Self> {
        let u = curve.first_parameter();
        let p = curve.value(u)?;
        let tol = precision::p_confusion();
        let ext_ps = ExtPS::new(&p, surface, tol, tol, ExtFlag::MinMax, ExtAlgo::Grad)?;
        Ok(OnSurfaceFunc { curve, ext_ps: RefCell::new(ext_ps) })
    }
}

impl AppContFunction for OnSurfaceFunc<'_> {
    fn nb_pnt(&self) -> i32 {
        1
    }
    fn nb_pnt2d(&self) -> i32 {
        0
    }
    fn first_parameter(&self) -> f64 {
        self.curve.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.curve.last_parameter()
    }
    fn value(&self, t: f64, _p2d: &mut [Pnt2d], p: &mut [Pnt]) -> Result<bool> {
        let pt = self.curve.value(t)?;
        let mut ext = self.ext_ps.borrow_mut();
        ext.perform(&pt)?;
        let mut dist2_min = f64::MAX;
        let mut index = 0i32;
        if ext.is_done() {
            for i in 1..=ext.nb_ext()? {
                let d2 = ext.square_distance(i)?;
                if d2 < dist2_min {
                    index = i;
                    dist2_min = d2;
                }
            }
        }
        p[0] = if index == 0 { Pnt::new(0.0, 0.0, 0.0) } else { ext.point(index)?.value() };
        Ok(true)
    }
    fn d1(&self, _t: f64, _v2d: &mut [Vec2d], _v: &mut [Vec3]) -> Result<bool> {
        Ok(false)
    }
}

/// ProjLib_ProjectOnSurface.
#[derive(Clone, Debug, Default)]
pub struct ProjectOnSurface {
    curve: Option<CurveAdaptor>,
    surface: Option<SurfaceAdaptor>,
    tolerance: f64,
    is_done: bool,
    result: Option<BSplineCurve>,
}

impl ProjectOnSurface {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_surface(s: &SurfaceAdaptor) -> Self {
        ProjectOnSurface { surface: Some(s.clone()), ..Default::default() }
    }

    pub fn load_surface(&mut self, s: &SurfaceAdaptor) {
        self.surface = Some(s.clone());
        self.is_done = false;
    }

    pub fn load_curve(&mut self, c: &CurveAdaptor, tolerance: f64) -> Result<()> {
        self.tolerance = tolerance;
        self.curve = Some(c.clone());
        self.is_done = false;
        let Some(ref surface) = self.surface else { return Ok(()) };

        let f = OnSurfaceFunc::new(c, surface)?;
        let fit = ComputeCLine::with_line(
            &f,
            8,
            8,
            precision::approximation(),
            precision::p_approximation(),
            true,
            Constraint::TangencyPoint,
            Constraint::TangencyPoint,
        )?;
        let nb_curves = fit.nb_multi_curves() as usize;
        if nb_curves == 0 {
            return Ok(());
        }
        let mut max_deg = 0i32;
        for i in 1..=nb_curves as i32 {
            max_deg = max_deg.max(fit.value(i).degree());
        }
        let nb_poles = max_deg as usize * nb_curves + 1;
        let mut poles = vec![Pnt::default(); nb_poles];
        let mut temp_poles = vec![Pnt::default(); max_deg as usize + 1];
        let mut knots = vec![0.0; nb_curves + 1];

        let mut compt = 0usize;
        for i in 1..=nb_curves {
            let (k1, k2) = fit.parameters(i as i32);
            knots[i - 1] = k1;
            knots[i] = k2;
            let mc = fit.value(i as i32);
            // Fixed: OCCT writes into `Poles` instead of `LocalPoles` here (UB).
            let local_poles: Vec<Pnt> = mc.curve3(1).iter().map(|p| Pnt::new(p[0], p[1], p[2])).collect();
            let inc = max_deg - mc.degree();
            if inc > 0 {
                bsplclib::bezier_increase_degree::<Pnt, 3>(max_deg, &local_poles, None, &mut temp_poles, None);
                for j in 0..=max_deg as usize {
                    poles[compt] = temp_poles[j];
                    compt += 1;
                }
            } else {
                for j in 0..=max_deg as usize {
                    poles[compt] = local_poles[j];
                    compt += 1;
                }
            }
            compt -= 1;
        }

        let nb_knots = nb_curves + 1;
        let mut mults = vec![max_deg; nb_knots];
        mults[0] = max_deg + 1;
        mults[nb_knots - 1] = max_deg + 1;
        self.result = Some(BSplineCurve::new(poles, knots, mults, max_deg, false)?);
        self.is_done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.is_done
    }

    pub fn bspline(&self) -> Result<&BSplineCurve> {
        if !self.is_done {
            return Err(Error::NoSuchObject("ProjLib_ProjectOnSurface:BSpline"));
        }
        self.result.as_ref().ok_or(Error::NoSuchObject("ProjLib_ProjectOnSurface:BSpline"))
    }
}
